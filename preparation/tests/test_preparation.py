import json
import shutil
from zipfile import ZipFile

import pytest

from cadd_structure.preparation.config import (
    DeriveConfig,
    InspectConfig,
    PrepareConfig,
    ValidateConfig,
    WaterDecision,
)
from cadd_structure.preparation.operations import (
    DeriveWorkflow,
    InspectWorkflow,
    PrepareWorkflow,
    ValidateWorkflow,
)
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import ReviewRequired, digest


def test_quick_and_interactive_are_scientifically_identical(pdb, execute):
    preview = execute(InspectWorkflow, InspectConfig(input_path=pdb))
    a = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    b = execute(
        PrepareWorkflow,
        PrepareConfig(
            input_path=pdb, mode="interactive", inspection_path=preview.paths["inspection"]
        ),
    )
    for key in (
        "prepared_mmcif",
        "complex",
        "receptor",
        "water_annotations",
        "protonation_states",
        "model",
        "validation_report",
        "projections",
    ):
        assert a.paths[key].read_bytes() == b.paths[key].read_bytes(), key
    assert a.metrics["waters"] == 4
    assert "reference_ligand" not in a.paths
    assert "complex_protein_states" not in a.paths
    assert read_json(a.paths["validation_report"])["readiness"]["md"]["status"] == "blocked"
    with pytest.raises(ReviewRequired, match="stale"):
        execute(
            PrepareWorkflow,
            PrepareConfig(
                input_path=pdb,
                mode="interactive",
                inspection_path=preview.paths["inspection"],
                ph=5.2,
            ),
        )
    inspection = preview.paths["inspection"]
    original = inspection.read_bytes()
    altered = read_json(inspection)
    altered["waters"]["waters"]["A:203"]["protected"] = False
    inspection.write_text(json.dumps(altered))
    with pytest.raises(ReviewRequired, match="stale"):
        execute(
            PrepareWorkflow,
            PrepareConfig(input_path=pdb, mode="interactive", inspection_path=inspection),
        )
    inspection.write_bytes(original)
    pdb.write_bytes(pdb.read_bytes().replace(b" 16.00", b" 17.00"))
    with pytest.raises(ReviewRequired, match="stale"):
        execute(
            PrepareWorkflow,
            PrepareConfig(
                input_path=pdb, mode="interactive", inspection_path=preview.paths["inspection"]
            ),
        )


def test_relocatable_and_reversible_docking_water_selection(tmp_path, pdb, execute):
    canonical = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    path = tmp_path / "worker" / "relocated.zip"
    path.parent.mkdir()
    shutil.copyfile(canonical.paths["prepared_package"], path)
    hash_before = digest(path.read_bytes())
    assert str(tmp_path) not in canonical.paths["configuration"].read_text()
    original = read_json(canonical.paths["model"])
    initial = read_json(canonical.paths["water_annotations"])
    assert initial["waters"]["A:203"]["protected"]
    assert "metal_coordination" in initial["waters"]["A:203"]["labels"]
    assert initial["waters"]["A:201"]["network_size"] == 2
    assert initial["waters"]["A:201"]["occupancy"] == 0.7
    assert "A:204" in initial["waters"]
    shutil.rmtree(canonical.root)
    pdb.unlink()
    checked = execute(ValidateWorkflow, ValidateConfig(bundle=path, expected_sha256=hash_before))
    assert checked.metrics["waters"] == 4
    remove = WaterDecision(water_id="A:201", action="remove", reason="reviewed receptor derivative")
    derivative = execute(
        DeriveWorkflow, DeriveConfig(bundle=path, purpose="docking", water_decisions=[remove])
    )
    child = derivative.paths["prepared_package"]
    assert derivative.metrics["waters"] == 3
    assert read_json(derivative.paths["prepared_manifest"])["parent_sha256"] == hash_before
    assert digest(path.read_bytes()) == hash_before
    assert "A:201" not in read_json(derivative.paths["projections"])["receptor"]["residue_keys"]
    restore = WaterDecision(water_id="A:201", action="restore", reason="sensitivity study")
    restored = execute(
        DeriveWorkflow, DeriveConfig(bundle=child, purpose="docking", water_decisions=[restore])
    )
    data = read_json(restored.paths["model"])
    assert {r["uid"]: r for r in data["residues"]} == {r["uid"]: r for r in original["residues"]}
    assert restored.metrics["waters"] == 4
    assert not data["removed_waters"]
    assert [e["action"] for e in data["history"] if e["operation"] == "water"] == [
        "remove",
        "restore",
    ]
    with pytest.raises(ReviewRequired, match="method-specific"):
        execute(DeriveWorkflow, DeriveConfig(bundle=child, purpose="md"))
    assert execute(DeriveWorkflow, DeriveConfig(bundle=path, purpose="md")).metrics["waters"] == 4


def test_metal_protection_is_stronger_than_a_bulk_filter(pdb, execute):
    def run(**kw):
        change = WaterDecision(water_id="A:203", action="remove", reason="test sensitivity", **kw)
        return execute(PrepareWorkflow, PrepareConfig(input_path=pdb, water_decisions=[change]))

    with pytest.raises(ReviewRequired, match="protected"):
        run()
    with pytest.raises(ReviewRequired, match="Bulk"):
        run(selection="exposed", override_protection=True)
    explicit = run(override_protection=True)
    assert explicit.metrics["waters"] == 3
    assert read_json(explicit.paths["model"])["removed_links"][0]["kind"] == "metalc"
    restored = execute(
        DeriveWorkflow,
        DeriveConfig(
            bundle=explicit.paths["prepared_package"],
            purpose="comparison",
            water_decisions=[
                {"water_id": "A:203", "action": "restore", "reason": "verify restoration"}
            ],
        ),
    )
    assert read_json(restored.paths["water_annotations"])["waters"]["A:203"]["protected"]
    assert read_json(restored.paths["model"])["links"][0]["kind"] == "metalc"


def test_user_water_protection_and_conflicting_decisions(pdb, execute):
    protect = WaterDecision(water_id="A:204", action="protect", reason="conserved")
    remove = WaterDecision(water_id="A:204", action="remove", reason="selected")
    with pytest.raises(ValueError, match="Conflicting"):
        execute(PrepareWorkflow, PrepareConfig(input_path=pdb, water_decisions=[protect, remove]))
    prepared = execute(PrepareWorkflow, PrepareConfig(input_path=pdb, water_decisions=[protect]))
    with pytest.raises(ReviewRequired, match="protected"):
        execute(
            DeriveWorkflow,
            DeriveConfig(
                bundle=prepared.paths["prepared_package"],
                purpose="docking",
                water_decisions=[remove],
            ),
        )
    with pytest.raises(ValueError, match="reason"):
        WaterDecision(water_id="A:204", action="remove", reason=" ")


def test_occupancy_and_bfactor_are_not_used_as_confidence_on_predicted_models(pdb, execute):
    result = execute(InspectWorkflow, InspectConfig(input_path=pdb, source_kind="predicted"))
    water = read_json(result.paths["water_annotations"])["waters"]["A:201"]
    assert water["origin"] == "predicted" and "local_b" not in water


def repackage(path, target, operation):
    with ZipFile(path) as original:
        files = {name: original.read(name) for name in original.namelist()}
    manifest = json.loads(files.pop("manifest.json"))
    operation(files, manifest)
    with ZipFile(target, "w") as archive:
        archive.writestr("manifest.json", json.dumps(manifest))
        for name, content in files.items():
            archive.writestr(name, content)


def test_rehashed_missing_coordinate_index_is_rejected(execute, pdb, tmp_path):
    from cadd_structure.preparation.formats import mmcif
    from cadd_structure.preparation.model import Model

    base = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))

    def drop_index(files, manifest):
        field = manifest["files"]["prepared_mmcif"]
        unindexed = mmcif(Model.model_validate(read_json(base.paths["model"])))
        files[field["path"]] = unindexed
        field.update(size=len(unindexed), sha256=digest(unindexed))

    damaged = tmp_path / "incomplete.zip"
    repackage(base.paths["prepared_package"], damaged, drop_index)
    with pytest.raises(ValueError, match="mmCIF differs"):
        execute(ValidateWorkflow, ValidateConfig(bundle=damaged))


@pytest.mark.parametrize("encoding", ["no_field", "explicit_null", "invented_value"])
def test_experimental_confidence_v1_encodings(execute, pdb, tmp_path, encoding):
    from cadd_structure.preparation.formats import mmcif
    from cadd_structure.preparation.model import Model

    base = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    assert b"_caddforge_site.source_plddt" not in base.paths["prepared_mmcif"].read_bytes()

    def earlier(files, manifest):
        role = "validation_report" if encoding == "no_field" else "prepared_mmcif"
        field = manifest["files"][role]
        if encoding == "no_field":
            data = json.loads(files[field["path"]])
            assert data.pop("model_confidence") is None
            raw = json.dumps(data).encode()
        else:
            model = Model.model_validate(read_json(base.paths["model"]))
            # Historical exports predate the embedded source index.
            plan_file = manifest["files"]["configuration"]
            plan = json.loads(files[plan_file["path"]])
            assert plan["steps"][-1].pop("coordinate_index_version") == 1
            from cadd_structure.preparation.runtime import canonical_json

            previous = canonical_json(plan)
            files[plan_file["path"]] = previous
            manifest["plan_sha256"] = digest(previous)
            plan_file.update(sha256=digest(previous), size=len(previous))
            if encoding == "invented_value":
                model.residues[0].source_plddt = 99
            raw = mmcif(model, empty_confidence=True)
        files[field["path"]] = raw
        field.update(size=len(raw), sha256=digest(raw))

    old = tmp_path / "historical.zip"
    repackage(base.paths["prepared_package"], old, earlier)
    if encoding == "invented_value":
        with pytest.raises(ValueError, match="mmCIF differs"):
            execute(ValidateWorkflow, ValidateConfig(bundle=old))
    else:
        assert (
            execute(ValidateWorkflow, ValidateConfig(bundle=old)).metrics["integrity"] == "passed"
        )


@pytest.mark.parametrize(
    "case",
    [
        "extra",
        "corrupt",
        "missing",
        "unknown",
        "unsafe",
        "stale_water",
        "coordinate",
        "states",
        "purpose",
    ],
)
def test_package_rejects_untrusted_substitutions(pdb, tmp_path, execute, case):
    prepared = execute(PrepareWorkflow, PrepareConfig(input_path=pdb))
    path = tmp_path / "bad.zip"

    def mutate(files, manifest):
        if case == "extra":
            files["private.dat"] = b"undeclared"
        if case == "corrupt":
            files["complex.pdb"] = b"!" + files["complex.pdb"][1:]
        if case == "missing":
            del files["projections.json"]
        if case == "unknown":
            manifest["schema_version"] = 91
        if case == "unsafe":
            name = "../outside"
            files[name] = files.pop("prepared.cif")
            manifest["files"]["prepared_mmcif"]["path"] = name
        if case == "purpose":
            manifest["purpose"] = "docking"
        if case in ("stale_water", "coordinate", "states"):
            role = {
                "stale_water": "water_annotations",
                "coordinate": "model",
                "states": "protonation_states",
            }[case]
            entry = manifest["files"][role]
            content = json.loads(files[entry["path"]])
            if case == "stale_water":
                content["waters"]["A:203"]["protected"] = False
            elif case == "coordinate":
                content["residues"][0]["sites"][0]["xyz"][0] += 1
            else:
                content["A:21"] = {"state": "HID", "proton_sites": ["ND1"]}
            altered = json.dumps(content).encode()
            files[entry["path"]] = altered
            entry.update(sha256=digest(altered), size=len(altered))

    repackage(prepared.paths["prepared_package"], path, mutate)
    with pytest.raises(ValueError):
        execute(ValidateWorkflow, ValidateConfig(bundle=path))
    assert not (tmp_path / "outside").exists()
    with pytest.raises(ValueError, match="expected SHA-256"):
        execute(
            ValidateWorkflow,
            ValidateConfig(bundle=path, expected_sha256=prepared.metrics["package_sha256"]),
        )
