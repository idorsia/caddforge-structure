"""Recorded drafts, tamper checks and GUI contract tests without a live scheduler."""

from contextlib import closing

import pytest
from caddforge.core import JobStatus
from caddforge.core.execution import load_result_for_job
from caddforge.core.lifecycle import execute_job
from caddforge.core.runtime_context import context_from_job

from cadd_structure.databases import DatabasesConfig, DatabasesWorkflow
from cadd_structure.preparation import gui_actions as actions
from cadd_structure.preparation.config import InspectConfig, PrepareConfig
from cadd_structure.preparation.operations import InspectWorkflow, PrepareWorkflow


def committed(tmp_path, pdb, **kwargs):
    cfg = InspectConfig(
        input_path=pdb,
        run_directory=tmp_path / "inspect",
        registry_path=tmp_path / "jobs.sqlite",
        **kwargs,
    )
    return published(InspectWorkflow(cfg))


def published(workflow):
    job = workflow.prepare_job()
    outcome = execute_job(
        job, workflow.run, context_from_job(job), registry_path=workflow.config.registry_path
    )
    job.status = outcome.status
    result = load_result_for_job(job)
    assert result and result.status == JobStatus.COMPLETED
    return job, result


def test_result_actions_bind_hashes_and_ownership(tmp_path, pdb, monkeypatch):
    monkeypatch.setenv("CADD_STRUCTURE_CCTBX_PYTHON", str(tmp_path / "no-cctbx"))
    job, result = committed(tmp_path, pdb, geometry_checks=["ramachandran"])
    assert actions.reinspect_draft(job, result)["geometry_checks"] == ["ramachandran"]
    draft = actions.prepare_draft(job, result)
    assert "geometry_checks" not in draft
    assert draft.pop("__gui_source_job_ids") == [job.id]
    assert "registry_path" not in draft and "run_directory" not in draft
    assert draft["mode"] == "interactive"
    assert actions.water_scene(job, result, "A:203")["residues"] == ["A:150", "A:203"]
    with pytest.raises(ValueError, match="Unknown"):
        actions.water_scene(job, result, "not-present")
    workflow = PrepareWorkflow(
        PrepareConfig(
            **draft, run_directory=tmp_path / "prepare", registry_path=tmp_path / "jobs.sqlite"
        )
    )
    child = workflow.prepare_job()
    prepared = workflow.run(child)
    child.status = prepared.status
    assert prepared.status == JobStatus.COMPLETED
    assert (
        actions.validate_draft(child, prepared)["expected_sha256"]
        == prepared.metrics["package_sha256"]
    )
    assert actions.derive_draft(child, prepared)["bundle"] == str(
        prepared.paths["prepared_package"]
    )
    old = result.paths["original"]
    result.paths["original"] = pdb
    with pytest.raises(ValueError, match="unowned"):
        actions.prepare_draft(job, result)
    result.paths["original"] = old
    old.write_bytes(b"tampered")
    with pytest.raises(ValueError, match="changed"):
        actions.prepare_draft(job, result)
    prepared.paths["prepared_package"].write_bytes(b"wrong revision")
    with pytest.raises(ValueError, match="changed"):
        actions.derive_draft(child, prepared)


@pytest.mark.parametrize("filename", ["views/contacts.csv", "views/waters.json", "preview.cif"])
def test_workbench_rejects_changed_tables_and_scenes_even_at_same_size(tmp_path, pdb, filename):
    import os

    job, result = committed(tmp_path, pdb)
    assert filename in result.extra["gui_resources"]
    assert "view_index" in actions.indexed(job, result)
    path = result.paths["gui_analysis_manifest"].parent.parent / filename
    data = path.read_bytes()
    stat = path.stat()
    path.write_bytes(bytes([data[0] ^ 1]) + data[1:])
    os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    with pytest.raises(ValueError, match="Changed Workbench"):
        actions.indexed(job, result)
    path.write_bytes(data)
    assert "view_index" in actions.indexed(job, result)
    path.unlink()
    with pytest.raises(ValueError, match="Missing"):
        actions.indexed(job, result)


@pytest.mark.parametrize("predict,campaign", [(False, False), (True, False), (True, True)])
def test_catalog_groups_and_optional_tools(monkeypatch, predict, campaign):
    from cadd_structure import _optional
    from cadd_structure.gui_catalog import catalog_groups
    from cadd_structure.preparation.gui import tools

    monkeypatch.setattr(_optional, "PREDICTION_AVAILABLE", predict)
    monkeypatch.setattr(_optional, "CAMPAIGN_AVAILABLE", campaign)
    groups = catalog_groups()
    assert list(groups) == ["Folding & co-folding", "Structure preparation"]
    specs = tools()
    by_name = {t.tool_id.removeprefix("structure/"): t for t in specs}
    assert len(specs) == len(by_name) == len({t.title for t in specs})
    assert all(t.description.endswith(".") and len(t.description) <= 105 for t in specs)
    folding = {"databases", "colabfold-search", "import-pose", "ligandmpnn"}
    if predict:
        folding.add("predict")
    if campaign:
        folding.add("cofoldia")
    assert {n for n, t in by_name.items() if t.category == "Folding & co-folding"} == folding
    assert ("[cofoldia]" in groups["Folding & co-folding"]["summary"]) == (not campaign)
    assert by_name["ligandmpnn"].title == "LigandMPNN"
    assert by_name["model"].title == "ProMod3"
    assert by_name["colabfold-search"].title == "ColabFold Search"
    featured = groups["Structure preparation"]["featured"]
    assert [t.title for t in specs if t.tool_id in featured] == [
        "PDB Search",
        "PDB Download",
        "Inspect Structure",
        "Prepare Structure",
        "Validate Structure",
        "Align Structures",
    ]
    assert all(t.category == "Structure preparation" for t in specs if t.tool_id in featured)


def test_all_workbench_specs_are_discoverable_and_registered(tmp_path):
    pytest.importorskip("caddforge_gui")
    pytest.importorskip("httpx")
    from caddforge.gui import discover_gui_extensions
    from caddforge_gui.config import GuiConfig
    from caddforge_gui.workbench import Workbench

    ui = [ext for ext in discover_gui_extensions() if ext.plugin_id == "structure"]
    if not ui:
        pytest.skip("Install the Structure wheel to test Workbench discovery")
    assert len(ui) == 1
    assert ui[0].remote_entry is None
    (tab,) = ui[0].nav_items
    assert (tab.path, tab.label, tab.module, tab.icon) == (
        "/structure",
        "Structure",
        "catalog",
        "molecule",
    )
    assert {spec.category for spec in ui[0].tools} == set(ui[0].plugin.catalog_groups)
    config = GuiConfig(
        base_path="/workbench", runs_root=tmp_path, registry_path=tmp_path / "jobs.sqlite"
    )
    workbench = Workbench(config, ui)
    names = set()
    for spec in ui[0].tools:
        descriptor = workbench.descriptor(*spec.tool_id.split("/"))
        names.add(spec.tool_id)
        assert descriptor["tool_id"] == spec.tool_id
        for editor in descriptor["editors"]:
            assert editor["module"].startswith("/workbench/static/ext/structure/")
    assert {
        "structure/inspect",
        "structure/prepare",
        "structure/derive",
        "structure/validate",
    } < names


def test_cofoldia_draft_honors_presets_and_explicit_overrides(tmp_path):
    pytest.importorskip("caddforge_gui")
    from caddforge.gui import discover_gui_extensions
    from caddforge_gui.config import GuiConfig
    from caddforge_gui.workbench import Workbench

    extensions = [e for e in discover_gui_extensions() if e.plugin_id == "structure"]
    if not any(t.tool_id == "structure/cofoldia" for e in extensions for t in e.tools):
        pytest.skip("Requires the installed cofoldia extra")
    from cadd_structure.cofoldia import CofoldiaConfig
    from cadd_structure.cofoldia.presets import PHASE_FIELDS

    config = GuiConfig(runs_root=tmp_path, registry_path=tmp_path / "jobs.sqlite")
    workbench = Workbench(config, extensions)
    defaults = workbench.descriptor("structure", "cofoldia")["defaults"]
    assert "protein_chains" not in defaults and "ligands_path" not in defaults
    assert all(defaults[field]["enabled"] is None for field in PHASE_FIELDS)
    inputs = CofoldiaConfig.example_dict()
    phases = {field: defaults[field] for field in PHASE_FIELDS}
    draft = {**inputs, **phases, "preset": "prediction_only"}
    resolved = CofoldiaConfig.model_validate(draft)
    assert not any(getattr(resolved, field).enabled for field in PHASE_FIELDS)
    explicit = {**inputs["docking"], "enabled": True}
    overridden = CofoldiaConfig.model_validate({**draft, "docking": explicit})
    assert overridden.docking.enabled and not overridden.minimization.enabled


def test_handoff_fields_and_review_match_the_selected_reader(tmp_path):
    from cadd_structure.preparation.config import HandoffConfig
    from cadd_structure.preparation.gui import tools

    spec = next(tool for tool in tools() if tool.tool_id == "structure/handoff")
    fields = [(field, g.step, g.show_when) for g in spec.groups for field in g.fields]
    assert [row for row in fields if row[0] == "converted_receptor"] == [
        ("converted_receptor", "inputs", {"consumer": "docking/unidock"})
    ]
    assert ("gamd", "method", {"consumer": "md/gamd"}) in fields
    bundle = tmp_path / "prepared.zip"
    bundle.touch()
    config = HandoffConfig(
        bundle=bundle,
        expected_sha256="a" * 64,
        consumer="md/gamd",
        gamd={"production_ns": 2, "seed": 0},
    )
    review = spec.review_adapter(config)
    assert review["rows"]["Master seed"] == "0"
    assert review["rows"]["Draft production (ns)"] == 2
    assert "a" * 64 in review["rows"].values()
    assert "does not start dynamics" in review["warnings"][0]
    dry = spec.review_adapter(HandoffConfig(bundle=bundle, consumer="md/openbpmd"))
    assert "never removes waters" in dry["warnings"][0]


def test_authenticated_review_is_job_scoped(tmp_path, pdb):
    pytest.importorskip("caddforge_gui")
    pytest.importorskip("httpx")
    from caddforge.gui import discover_gui_extensions
    from caddforge_gui.app import create_app
    from caddforge_gui.config import GuiConfig
    from fastapi.testclient import TestClient

    if not any(ext.plugin_id == "structure" for ext in discover_gui_extensions()):
        pytest.skip("Install the Structure wheel to test authenticated discovery")
    job, result = committed(tmp_path, pdb)
    app = create_app(
        GuiConfig(
            runs_root=tmp_path,
            registry_path=tmp_path / "jobs.sqlite",
            auth_mode="token",
            auth_token="sample",
        )
    )
    client = TestClient(app)
    url = "/api/v1/ext/structure/review/" + job.id
    assert client.get(url).status_code == 401
    assert client.get("/api/v1/gui/extensions").status_code == 401
    client.headers["Authorization"] = "Bearer sample"
    extensions = client.get("/api/v1/gui/extensions").json()["items"]
    (structure,) = (entry for entry in extensions if entry["plugin_id"] == "structure")
    assert structure["remote_entry"] is None
    assert [item["path"] for item in structure["nav_items"]] == ["/structure"]
    assert structure["nav_items"][0]["show_in_workspace"] is False
    tools = client.get("/api/v1/gui/tools").json()["items"]
    registered = [card["tool_id"] for card in tools if card["tool_id"].startswith("structure/")]
    assert registered[:3] == ["structure/search", "structure/fetch", "structure/inspect"]
    assert len(registered) == len(set(registered))
    assert set(registered) == {
        t.tool_id
        for ext in discover_gui_extensions()
        if ext.plugin_id == "structure"
        for t in ext.tools
    }
    assert client.get(url).json()["report"]["source_sha256"] == result.metrics["source_sha256"]
    response = client.get(url, params={"water_id": "A:201"})
    assert response.status_code == 200 and "_atom_site." in response.json()["mmcif"]
    assert "HOH" in response.json()["focus"] and "GLY" not in response.json()["focus"]
    assert client.get(url, params={"water_id": "../../bad"}).status_code == 422
    site = client.get(url, params={"site_id": "A:150"})
    assert site.status_code == 200 and site.json()["name"] == "ZN"
    assert [p["residue"] for p in site.json()["partners"]] == ["A:203"]
    assert client.get(url, params={"site_id": "A:150", "water_id": "A:203"}).status_code == 422
    assert client.get(url, params={"site_id": "../../bad"}).status_code == 422
    assert client.get(url + "dead").status_code == 404
    result.paths["inspection"].write_text("{}")
    assert client.get(url).status_code == 422
    assert client.get(url, params={"site_id": "A:150"}).status_code == 422


def test_ordinary_residue_and_atom_focus_without_an_issue(pdb, tmp_path, monkeypatch):
    job, result = committed(tmp_path, pdb)
    scene = actions.site_scene(job, result, "A:21")
    assert scene["name"] == "GLY"
    assert "A:22:B" in {p["residue"] for p in scene["partners"]}
    assert actions.site_scene(job, result, "a2")["residue"] == "A:21"
    # On oversized inventories, preserve priority for diagnostic and metal sites.
    from cadd_structure.preparation import review_sites

    monkeypatch.setattr(review_sites, "MAX_ENVIRONMENTS", 2)
    job, result = committed(tmp_path / "smaller", pdb)
    assert actions.site_scene(job, result, "A:150")["name"] == "ZN"
    assert actions.site_scene(job, result, "A:22:B")["name"] == "ALA"
    with pytest.raises(ValueError, match="Unknown"):
        actions.site_scene(job, result, "A:21")


def test_focus_is_bound_to_the_worker_frame_and_exact_atom(pdb, tmp_path):
    from cadd_structure.preparation.package import read_json

    data = pdb.read_text().splitlines()
    idx = next(i for i, line in enumerate(data) if line[12:16].strip() == "CB")
    data[idx] = data[idx][:54] + "  0.00" + data[idx][60:]
    pdb.write_text("\n".join(data) + "\n")
    job, result = committed(tmp_path, pdb)
    recorded = read_json(result.paths["inspection"])
    response = actions.review_data(job, result)
    report = response["report"]
    assert report == recorded
    uid = next(i["ids"][0] for i in report["issues"] if i["code"] == "zero_occupancy")
    assert response["site_review"]["atom_parents"][uid] == "A:22:B"
    scene = actions.site_scene(job, result, uid)
    assert scene["review_sha256"] == recorded["review_sha256"]
    assert scene["residue"] == "A:22:B"
    identity = scene["identity"]
    assert (identity["auth_chain"], identity["number"], identity["insertion"]) == ("A", "22", "B")
    assert "sites" not in identity
    import gemmi

    def inventory(key):
        block = gemmi.cif.read_string(scene[key]).sole_block()
        return list(block.find_values("_atom_site.label_atom_id"))

    assert inventory("atom") == ["CB"]
    assert len(inventory("focus")) == 5 and len(inventory("mmcif")) > 5
    with pytest.raises(ValueError, match="Unknown"):
        actions.site_scene(job, result, "A:204")
    result.paths["model"].write_text("{}")
    with pytest.raises(ValueError, match="changed"):
        actions.site_scene(job, result, uid)


def test_disabled_handoff_lists_the_same_worker_requirements(tmp_path, pdb, execute):
    from cadd_structure.preparation.config import DeriveConfig, HandoffConfig, ValidateConfig
    from cadd_structure.preparation.handoff import HandoffWorkflow
    from cadd_structure.preparation.operations import DeriveWorkflow, ValidateWorkflow
    from cadd_structure.preparation.package import read_json
    from cadd_structure.preparation.runtime import ReviewRequired

    raw = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    config = DeriveConfig(
        purpose="md",
        bundle=raw.paths["prepared_package"],
        run_directory=tmp_path / "derivative",
        registry_path=tmp_path / "db.sqlite",
    )
    workflow = DeriveWorkflow(config)
    job = workflow.prepare_job()
    result = workflow.run(job)
    assert result.status == JobStatus.COMPLETED
    job.status = result.status
    catalog = actions.indexed(job, result)
    assert catalog["disabled_actions"] == ["handoff"]
    assert any("state/link pair" in text for text in catalog["warnings"])
    report = read_json(result.paths["consumer_requirements"])
    assert report["package_sha256"] == result.metrics["package_sha256"]
    assert set(report["readers"]) == {"md/plain-md", "md/minimize", "md/gamd", "md/openbpmd"}
    assert all(v["status"] == "blocked" for v in report["readers"].values())
    assert (
        report["readers"]["md/plain-md"]["reasons"]
        == result.extra["handoff_requirements"]["md/plain-md"]
    )
    views = result.paths["gui_analysis_manifest"].parent
    assert (views / "consumer_requirements.csv").is_file()
    for path in views.glob("*.json"):
        assert set(catalog["warnings"]) <= set(read_json(path)["warnings"])
    checked = execute(ValidateWorkflow, ValidateConfig(bundle=result.paths["prepared_package"]))
    assert read_json(checked.paths["consumer_requirements"]) == report
    assert read_json(checked.paths["validation_report"])["consumer_requirements"] == report
    with pytest.raises(ValueError, match="No supported consumer"):
        actions.handoff_draft(job, result)
    with pytest.raises(ReviewRequired) as rejected:
        execute(
            HandoffWorkflow,
            HandoffConfig(bundle=result.paths["prepared_package"], consumer="md/plain-md"),
        )
    assert str(rejected.value) == " ".join(result.extra["handoff_requirements"]["md/plain-md"])


def test_removed_water_preview_is_historical_and_does_not_restore_neighbors(tmp_path, pdb, execute):
    from caddforge.core.filesystem import file_sha256

    from cadd_structure.preparation.config import DeriveConfig
    from cadd_structure.preparation.operations import DeriveWorkflow
    from cadd_structure.preparation.package import read_json

    parent = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    config = DeriveConfig(
        bundle=parent.paths["prepared_package"],
        purpose="docking",
        water_decisions=[
            {"water_id": uid, "action": "remove", "reason": "dry control", "actor": "reviewer"}
            for uid in ("A:201", "A:202")
        ],
        run_directory=tmp_path / "child",
        registry_path=tmp_path / "registry.sqlite",
    )
    worker = DeriveWorkflow(config)
    job = worker.prepare_job()
    result = worker.run(job)
    job.status = result.status
    assert job.status == JobStatus.COMPLETED
    report = actions.review_data(job, result)
    draft = actions.derive_draft(job, result)
    assert (report["bundle"], report["exposure"], report["purpose"]) == (
        draft["bundle"],
        draft["exposure"],
        draft["purpose"],
    )
    evidence = report["report"]["waters"]
    assert len(evidence["waters"]) == 2 and "A:201" not in evidence["waters"]
    assert evidence["actions"][0]["actor"] == "reviewer"
    assert evidence["historical"]["A:201"]["network_size"] == 2
    scene = actions.water_scene(job, result, "A:201")
    assert scene["historical"] and scene["absent_partners"] == ["A:202"]
    assert scene["evidence_sha256"] == evidence["historical"]["A:201"]["evidence_sha256"]
    assert "a11" in scene["mmcif"] and "a12" not in scene["mmcif"]
    assert "A:201" in scene["residues"] and "A:202" not in scene["residues"]
    assert not actions.water_scene(job, result, "A:203")["historical"]
    assert file_sha256(result.paths["prepared_package"]) == report["package_sha256"]
    assert read_json(result.paths["water_annotations"])["removed"] == ["A:201", "A:202"]
    table = result.paths["gui_analysis_manifest"].parent / "water_decisions.csv"
    assert "dry control" in table.read_text()
    result.paths["prepared_package"].write_bytes(b"stale parent")
    with pytest.raises(ValueError, match="changed"):
        actions.review_data(job, result)


def test_result_view_menu_is_readable_and_large_collections_page_by_entry(tmp_path):
    pytest.importorskip("caddforge_gui")
    from caddforge_gui.indexed_views import selected_view

    from cadd_structure.preparation.runtime import Output
    from cadd_structure.preparation.views import Views

    out = Output(tmp_path / "analysis")
    views = Views(out)
    views.table("probe_paths", ("water",), [("A:1",)], label="Water access to bulk solvent")
    for i in range(65):
        views.table(
            f"compare_{i}",
            ("entry",),
            [(i,)],
            collection="Crystal comparisons",
            label=f"Member {i}",
        )
    with pytest.raises(ValueError, match="Duplicate"):
        views.table("compare_1", ("entry",), [], label="Different title")
    views.finish()
    settings = {"view_index": str(out.paths["gui_analysis_manifest"])}

    def load(view="", offset=0):
        return selected_view(
            settings, out.root, tmp_path / "state", view_id=view, group_id="", group_offset=offset
        )

    menu = load()
    assert menu["views"] == ["Water access to bulk solvent", "Crystal comparisons"]
    assert menu["groups"] == [{"id": "structure", "label": "Structure"}]
    second = load("Crystal comparisons", 50)
    assert second["groups_total"] == 65 and len(second["groups"]) == 15
    assert second["groups"][0] == {"id": "compare_50", "label": "Member 50"}
    assert second["table_path"].endswith("compare_50.csv")


@pytest.mark.parametrize("kind", ["canonical", "docking", "check_only"])
def test_validation_can_reopen_a_portable_review_without_the_producer(tmp_path, pdb, execute, kind):
    from cadd_structure.preparation.config import DeriveConfig, ValidateConfig
    from cadd_structure.preparation.operations import DeriveWorkflow, ValidateWorkflow
    from cadd_structure.preparation.package import read_json

    parent = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    producer = parent
    if kind == "docking":
        producer = execute(
            DeriveWorkflow,
            DeriveConfig(
                bundle=parent.paths["prepared_package"],
                purpose="docking",
                water_decisions=[
                    {"water_id": "A:201", "action": "remove", "reason": "test branch"}
                ],
            ),
        )
    archive = producer.paths["prepared_package"].read_bytes()
    manifest = producer.paths["prepared_manifest"].read_bytes()
    transfer = tmp_path / "portable.zip"
    transfer.write_bytes(archive)
    sha = producer.metrics["package_sha256"]
    if producer != parent:
        producer.root.rename(tmp_path / "unavailable-child")
    parent.root.rename(tmp_path / "unavailable-parent")
    pdb.rename(tmp_path / "unavailable-input")
    cfg = ValidateConfig(
        bundle=transfer,
        expected_sha256=sha,
        retain_for_reuse=kind != "check_only",
        run_directory=tmp_path / "validate-run",
        registry_path=tmp_path / "jobs.sqlite",
    )
    worker = ValidateWorkflow(cfg)
    job = worker.prepare_job()
    result = worker.run(job)
    job.status = result.status
    assert result.status == JobStatus.COMPLETED, result.metrics
    transfer.rename(tmp_path / "offline")
    disabled = actions.indexed(job, result)["disabled_actions"]
    if kind == "check_only":
        assert "prepared_package" not in result.paths and "model" not in result.paths
        assert set(disabled) == {"derive", "microstates", "network", "handoff"}
        with pytest.raises(ValueError, match="retain_for_reuse"):
            actions.derive_draft(job, result)
        return
    assert result.paths["prepared_package"].read_bytes() == archive
    assert result.paths["prepared_manifest"].read_bytes() == manifest
    assert "derive" not in disabled
    assert "network" in disabled and "handoff" in disabled  # no MD projection
    assert ("microstates" in disabled) == (kind != "canonical")
    draft = actions.derive_draft(job, result)
    assert draft.pop("__gui_source_job_ids") == [job.id]
    assert draft["expected_sha256"] == sha
    review = actions.review_data(job, result)
    assert review["bundle"] == draft["bundle"] == str(result.paths["prepared_package"])
    assert review["purpose"] == kind
    assert ("states" in review["report"]) == (kind == "canonical")
    historical = kind == "docking"
    assert actions.water_scene(job, result, "A:201")["historical"] is historical
    if historical:
        assert draft["purpose"] == "docking"
        draft["water_decisions"] = [{"water_id": "A:201", "action": "restore", "reason": "reopen"}]
    else:
        draft["purpose"] = "comparison"
    revision = execute(DeriveWorkflow, DeriveConfig(**draft))
    assert revision.metrics["waters"] == 4
    assert read_json(revision.paths["prepared_manifest"])["parent_sha256"] == sha
    result.paths["water_annotations"].write_bytes(b"{}")
    with pytest.raises(ValueError, match="changed"):
        actions.review_data(job, result)
    result.paths["prepared_package"].write_bytes(b"substitution")
    with pytest.raises(ValueError, match="changed"):
        actions.derive_draft(job, result)


def test_database_editor_shows_only_settings_for_the_requested_action(tmp_path):
    from typing import get_args

    from cadd_structure.preparation.config import Config
    from cadd_structure.preparation.gui import database_review, tools

    (spec,) = (tool for tool in tools() if tool.tool_id == "structure/databases")
    expected = {
        "status": set(),
        "install": {
            "archive_dir",
            "databases",
            "work_dirs",
            "colabfold_env_pack_path",
            "engine_env_cache_dir",
            "dry_run",
            "activate",
            "keep_archives",
            "threads",
            "free_space_reserve_gib",
            "download",
        },
        "index": {"mirror_dir", "build_mmseqs", "activate"},
        "sync": {"dry_run", "build_mmseqs", "activate"},
        "activate": {"snapshot"},
        "prefetch": {"snapshot", "cache_dir", "prefetch", "dry_run"},
    }
    assert set(get_args(DatabasesConfig.model_fields["action"].annotation)) == expected.keys()
    assigned = set()
    for action, options in expected.items():
        visible = [
            key
            for group in spec.groups
            if not group.show_when or group.show_when == {"action": action}
            for key in group.fields
        ]
        assert len(visible) == len(set(visible))
        assert set(visible) == options | {"action", "databases_dir"}
        assigned.update(visible)
    assert assigned == DatabasesConfig.model_fields.keys() - Config.model_fields.keys()

    base = {"databases_dir": tmp_path}
    inventory = database_review(DatabasesConfig(**base))
    assert inventory["rows"]["Operation"] == "status"
    assert "Preview only" not in inventory["rows"]
    preview = database_review(DatabasesConfig(**base, action="sync"))
    assert preview["rows"]["Preview only"] is True and "wwPDB" in preview["rows"]["Scope"]
    assert "Activate after verification" not in preview["rows"]
    live = database_review(DatabasesConfig(**base, action="sync", dry_run=False, activate=False))
    assert live["warnings"] and live["rows"]["Activate after verification"] is False
    offline = database_review(
        DatabasesConfig(
            **base,
            action="prefetch",
            snapshot="a" * 64,
            cache_dir=tmp_path / "cache",
            prefetch=[{"identifier": "1crn"}],
        )
    )
    assert offline["rows"]["Preview only"] is True
    assert offline["rows"]["Cache"] == str(tmp_path / "cache")


def test_network_fields_expose_only_the_selected_rbfe_reader(tmp_path):
    from cadd_structure.preparation.config import RBFE_READERS, HandoffConfig
    from cadd_structure.preparation.gui import tools

    spec = next(t for t in tools() if t.tool_id == "structure/handoff")
    path = tmp_path / "input"
    path.touch()
    for target in (*RBFE_READERS, "fep/openfe-abfe", "docking/unidock", "md/gamd"):
        fields = [
            key
            for g in spec.groups
            if not g.show_when or g.show_when == {"consumer": target}
            for key in g.fields
            if key.startswith("rbfe")
        ]
        if target not in RBFE_READERS:
            assert fields == []
            continue
        assert sorted(fields) == ["rbfe", "rbfe_ligands", "rbfe_network", "rbfe_plan"]
        opts = {
            "bundle": path,
            "consumer": target,
            "expected_sha256": "a" * 64,
            "rbfe_ligands": path,
            "rbfe": {"ligand_sha256": "b" * 64, "frame_review": "Matched shared atoms"},
        }
        planning = spec.review_adapter(HandoffConfig(**opts))
        assert planning["rows"]["Network"] == "Planning inputs only"
        opts.update(rbfe_plan=path, rbfe_network=path)
        opts["rbfe"].update(plan_sha256="c" * 64, network_sha256="d" * 64)
        check = spec.review_adapter(HandoffConfig(**opts))
        assert check["rows"]["Approved network SHA-256"] == "d" * 64
        assert check["rows"]["Pose review"] == "Matched shared atoms"


@pytest.fixture
def search_client(tmp_path):
    pytest.importorskip("caddforge_gui")
    pytest.importorskip("httpx")
    from caddforge.gui import discover_gui_extensions
    from caddforge_gui.app import create_app
    from caddforge_gui.config import GuiConfig
    from fastapi.testclient import TestClient

    if not any(ext.plugin_id == "structure" for ext in discover_gui_extensions()):
        pytest.skip("Install Structure to test Workbench integration")
    app = create_app(
        GuiConfig(
            runs_root=tmp_path,
            registry_path=tmp_path / "jobs.sqlite",
            auth_mode="token",
            auth_token="sample",
        )
    )
    # The fixtures publish jobs synchronously. Starting a scheduler monitor here
    # can race those writes and leave a completed fixture marked as running.
    with closing(TestClient(app)) as client:
        yield client


def test_authenticated_review_pages_verified_search_hits(tmp_path, cif, execute, search_client):
    from caddforge.core.filesystem import file_sha256

    from cadd_structure.databases.coordinates import active
    from cadd_structure.preparation.config import SearchConfig
    from cadd_structure.preparation.search import SearchWorkflow

    db = tmp_path / "db"
    mirror = tmp_path / "mirror"
    mirror.mkdir()
    # 1e10 must remain an accession even though it resembles a number.
    for accession in ("1aaa", "1e10", "1zzx"):
        (mirror / f"{accession}.cif").write_text(cif.read_text().replace("1XAA", accession.upper()))
    execute(DatabasesWorkflow, DatabasesConfig(database_dir=db, mirror_dir=mirror, action="index"))
    cfg = SearchConfig(
        database_dir=db,
        sequence="G",
        run_directory=tmp_path / "search",
        registry_path=tmp_path / "jobs.sqlite",
    )
    job, result = published(SearchWorkflow(cfg))
    client = search_client
    url = f"/api/v1/jobs/{job.id}/analysis?view_id=entries&limit=1"
    assert client.get(url).status_code == 401
    client.headers["Authorization"] = "Bearer sample"
    draft = actions.search_draft(job, result)
    assert draft["offline"] and draft["snapshot"] == active(db)
    review = client.get("/api/v1/ext/structure/review/" + job.id).json()
    assert review["provider"] == "local" and review["database_dir"] == str(db)
    assert review["snapshot"] == draft["snapshot"] and review["returned"] == 3
    assert "results" not in review
    assert not client.get("/api/v1/ext/structure/pdb-searches").json()["items"]
    assert client.post(f"/api/v1/jobs/{job.id}/result-actions/choose").status_code == 422
    response = client.get(url + "&offset=1")
    assert response.status_code == 200, response.text
    page = response.json()
    assert page["offset"] == 1 and page["total"] == 3 and page["view_id"] == "entries", page
    (row,) = page["items"]
    assert row["pdb_id"] == "1e10"
    assert row["best_chain"] and row["identity"] == row["query_coverage"] == 1.0
    assert row["sha256"] == file_sha256(mirror / "1e10.cif")
    assert client.get(url + "&search=1zzx").json()["total"] == 1
    csv_path = result.paths["gui_analysis_manifest"].with_name("entries.csv")
    csv_path.write_bytes(csv_path.read_bytes().replace(b"1e10", b"1e11"))
    assert client.get(url).status_code == 422
    with pytest.raises(ValueError, match="Workbench"):
        actions.search_draft(job, result)


def test_public_search_table_uses_saved_metadata(tmp_path, search_client, monkeypatch):
    from cadd_structure.preparation import search

    hits = (
        b'{"total_count":2,"result_set":[{"identifier":"1R02","score":1},'
        b'{"identifier":"21CI","score":0.83}]}'
    )
    entries = (
        b'{"data":{"entries":[{"rcsb_id":"21CI","struct":{"title":"Orexin receptor"},'
        b'"exptl":[{"method":"X-RAY DIFFRACTION"}],'
        b'"rcsb_entry_info":{"resolution_combined":[3.29]}},'
        b'{"rcsb_id":"1R02","struct":{"title":"Human Orexin-A"},'
        b'"exptl":[{"method":"SOLUTION NMR"}]}]}}'
    )
    responses = {search.SEARCH_API: hits, search.DATA_API: entries}
    monkeypatch.setattr(search, "download", lambda url, *_: (responses.pop(url), {}))
    config = search.SearchConfig(
        provider="rcsb",
        protein_name="Orexin",
        job_name="example-protein-search",
        run_directory=tmp_path / "search",
        registry_path=tmp_path / "jobs.sqlite",
    )
    job, result = published(search.SearchWorkflow(config))
    assert not responses and not actions.search_draft(job, result)["offline"]
    jobs_url = "/api/v1/ext/structure/pdb-searches"
    assert search_client.get(jobs_url).status_code == 401
    search_client.headers["Authorization"] = "Bearer sample"
    assert search_client.get(jobs_url).json()["items"] == [
        {"job_id": job.id, "job_name": "example-protein-search", "returned": 2}
    ]
    assert not search_client.get(jobs_url + "?search=absent").json()["items"]
    selected = search_client.get(jobs_url + "?search=absent&selected=" + job.id).json()
    assert [item["job_id"] for item in selected["items"]] == [job.id]
    url = f"/api/v1/jobs/{job.id}/analysis?view_id=entries"
    page = search_client.get(url).json()
    assert not page["warnings"]
    assert page["actions"] == [
        {"id": "choose", "title": "Download structures", "target_tool_id": "structure/fetch"}
    ]
    handoff = search_client.post(f"/api/v1/jobs/{job.id}/result-actions/choose").json()
    assert handoff["tool_id"] == "structure/fetch"
    assert handoff["config"]["__gui_source_job_ids"] == [job.id]
    assert not handoff["config"].get("input_path")
    columns = {c["key"]: c["label"] for c in page["columns"]}
    assert columns["resolution_A"] == "Resolution (Å)" and "identity" not in columns
    nmr, crystal = page["items"]
    assert nmr["pdb_id"] == "1r02" and nmr["method"] == "SOLUTION NMR"
    assert nmr["resolution_A"] is None
    assert crystal["title"] == "Orexin receptor" and crystal["method"] == "X-RAY DIFFRACTION"
    assert crystal["resolution_A"] == 3.29 and crystal["score"] == 0.83
    assert search_client.get(url + "&search=receptor").json()["items"][0]["pdb_id"] == "21ci"
    review = search_client.get("/api/v1/ext/structure/review/" + job.id).json()
    assert review["provider"] == "rcsb" and not review["legacy_scores_only"]


def test_download_form_is_public_only_and_reviews_pdb_lists_and_uniprot(search_client):
    search_client.headers["Authorization"] = "Bearer sample"
    url = "/api/v1/gui/tools/structure/fetch"
    descriptor = search_client.get(url).json()
    assert {"input_path", "assembly_parent_path", "mirror_dir", "offline", "database_dir"}.issubset(
        descriptor["managed_fields"]
    )

    def verify(**settings):
        return search_client.post(url + "/validate", json={"config": settings}).json()

    for settings, hint in (
        ({}, "Enter a PDB ID or select entries"),
        ({"provider": "pdbe", "identifier": "  "}, "Enter a PDB ID or select entries"),
        ({"provider": "alphafold", "identifier": None}, "Enter a UniProt accession"),
    ):
        empty = verify(**settings)
        assert not empty["valid"] and empty["errors"][0]["msg"].startswith(hint)
    for provider in ("rcsb", "pdbe"):
        batch = verify(provider=provider, identifier="4s0v 6tp3 6tot")
        assert batch["valid"], batch
        assert batch["review"]["rows"]["PDB IDs"] == "4S0V, 6TP3, 6TOT"
        assert batch["review"]["rows"]["Structures"] == 3
    predicted = verify(provider="alphafold", identifier="p69905", include_pae=True)
    assert predicted["valid"] and predicted["review"]["rows"]["UniProt ID"] == "P69905"
    assert predicted["config"]["include_pae"]
    for settings in (
        {"offline": True},
        {"input_path": "/private/file.cif"},
        {"mirror_dir": "/local"},
        {"cache_dir": "/local"},
        {"assembly_parent_path": "/private/file.cif"},
        {"resource": "metadata"},
    ):
        assert not verify(identifier="4s0v", **settings)["valid"]


def test_batch_download_offers_the_coordinates_in_results(
    tmp_path, search_client, monkeypatch, cif
):
    from cadd_structure.preparation import acquisition

    def download(url, limit):
        code = url.split("/")[-1].split(".")[0]
        return cif.read_text().replace("1XAA", code.upper()).encode(), {}

    monkeypatch.setattr(acquisition, "download", download)
    cfg = acquisition.FetchConfig(
        identifier="4s0v, 6tp3, 6tot",
        run_directory=tmp_path / "batch",
        registry_path=tmp_path / "jobs.sqlite",
    )
    job, _ = published(acquisition.FetchWorkflow(cfg))
    search_client.headers["Authorization"] = "Bearer sample"
    page = search_client.get(f"/api/v1/jobs/{job.id}/analysis").json()
    assert [r["entry"] for r in page["items"]] == ["4S0V", "6TP3", "6TOT"]
    assert [item["name"] for item in page["downloads"]] == ["4s0v.cif", "6tp3.cif", "6tot.cif"]
    assert all(action["id"] != "inspect" for action in page["actions"])
    assert not search_client.get("/api/v1/ext/structure/pdb-searches?selected=" + job.id).json()[
        "items"
    ]


def test_inspect_chooses_downloaded_coordinates_with_their_own_receipts(
    tmp_path, search_client, monkeypatch, cif
):
    from caddforge.core.filesystem import file_sha256

    from cadd_structure.preparation import acquisition

    def download(url, limit):
        if "/core/entry/" in url:
            return b'{"rcsb_id":"1XAA"}', {}
        code = url.split("/")[-1].split(".")[0]
        return cif.read_text().replace("1XAA", code.upper()).encode(), {}

    monkeypatch.setattr(acquisition, "download", download)

    def fetch(name, **settings):
        config = acquisition.FetchConfig(
            job_name=name,
            run_directory=tmp_path / name,
            registry_path=tmp_path / "jobs.sqlite",
            **settings,
        )
        return published(acquisition.FetchWorkflow(config))

    job, result = fetch("paired-download", identifier="6to7, 6tod")
    single, single_result = fetch("one-entry", identifier="1xaa", provider="pdbe")
    local, _ = fetch("local-file", input_path=cif)
    metadata, _ = fetch("metadata", identifier="1xaa", resource="metadata")
    inspection, _ = committed(tmp_path, cif, selection={"assembly": "deposited"})
    url = "/api/v1/ext/structure/downloads"
    assert search_client.get(url).status_code == 401
    assert search_client.get(f"{url}/{job.id}:1").status_code == 401
    search_client.headers["Authorization"] = "Bearer sample"
    endpoint = "/api/v1/gui/tools/structure/inspect"
    ports = {p["name"]: p for p in search_client.get(endpoint).json()["inputs"]}
    assert ports["source"]["previous_job"]["endpoint"] == url
    assert ports["source_record"]["previous_job"] is False
    page = search_client.get(url).json()
    assert len(page["items"]) == 3 and not page["truncated"]
    assert {item["path"] for item in page["items"]} == {
        str(result.paths["source_0"]),
        str(result.paths["source_1"]),
        str(single_result.paths["source"]),
    }
    assert search_client.get(url + "?search=source.json").json()["items"] == []
    batch = search_client.get(url + "?search=PAIRED").json()["items"]
    assert [r["label"].split()[0] for r in batch] == ["6TO7", "6TOD"]
    assert search_client.get(url + "?search=6tod").json()["items"] == [batch[1]]
    assert search_client.get(url + "?search=paired&limit=1").json() == {
        "items": batch[:1],
        "truncated": True,
    }
    assert search_client.get(url + "?search=paired&offset=1&limit=1").json() == {
        "items": batch[1:],
        "truncated": False,
    }
    for index, item in enumerate(batch):
        draft = search_client.get(f"{url}/{item['id']}").json()["config"]
        assert draft["__gui_source_job_ids"] == [job.id]
        assert draft["input_path"] == str(result.paths[f"source_{index}"])
        assert draft["source_record"] == str(result.paths[f"receipt_{index}"])
        assert draft["expected_sha256"] == file_sha256(result.paths[f"source_{index}"])
        assert search_client.post(endpoint + "/validate", json={"config": draft}).json()["valid"]
    assert search_client.get(f"{url}/{single.id}:0").json()["config"] == actions.inspect_draft(
        single, single_result
    )
    for invalid in [f"{local.id}:0", f"{metadata.id}:0", f"{single.id}:1", f"{job.id}:2", "bad"]:
        assert search_client.get(f"{url}/{invalid}").status_code == 422
    assert search_client.get(f"{url}/{inspection.id}:0").status_code == 404
    result.paths["source_1"].write_bytes(result.paths["source_0"].read_bytes())
    assert search_client.get(f"{url}/{job.id}:1").status_code == 422
    assert search_client.get(f"{url}/{job.id}:0").status_code == 200
    result.paths["receipt_0"].write_bytes(result.paths["receipt_1"].read_bytes())
    assert search_client.get(f"{url}/{job.id}:0").status_code == 422


def test_downloaded_assembly_opens_the_deposited_parent(tmp_path, search_client, monkeypatch, cif):
    from cadd_structure.preparation import acquisition
    from cadd_structure.preparation.formats import mmcif
    from cadd_structure.preparation.model import load_model
    from cadd_structure.preparation.selection import Selection, select

    model = load_model(cif)
    select(model, Selection(assembly="1"))
    expanded = mmcif(model).replace(b"data_caddforge", b"data_XXXX\n_entry.id XXXX")
    monkeypatch.setattr(
        acquisition,
        "download",
        lambda url, limit: (expanded if "-assembly" in url else cif.read_bytes(), {}),
    )
    config = acquisition.FetchConfig(
        identifier="1xaa",
        resource="assembly",
        assembly_id=1,
        run_directory=tmp_path / "assembly",
        registry_path=tmp_path / "jobs.sqlite",
    )
    job, result = published(acquisition.FetchWorkflow(config))
    search_client.headers["Authorization"] = "Bearer sample"
    url = "/api/v1/ext/structure/downloads"
    (option,) = search_client.get(url).json()["items"]
    assert "1XAA · assembly 1" in option["label"]
    draft = search_client.get(f"{url}/{option['id']}").json()["config"]
    assert draft == actions.inspect_draft(job, result)
    assert draft["input_path"] == option["path"] == str(result.paths["assembly_parent"])
    assert draft["source_record"] == str(result.paths["assembly_parent_record"])
    assert draft["selection"] == {"assembly": "1"}
