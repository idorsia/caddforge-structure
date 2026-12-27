import csv
import gzip
import json
import shutil
import subprocess
from pathlib import Path
from zipfile import ZipFile

import pytest
from caddforge.core import Job, JobStatus

from cadd_structure.databases import DatabasesConfig, DatabasesWorkflow
from cadd_structure.databases.coordinates import active, snapshot
from cadd_structure.preparation.acquisition import FetchWorkflow, resolve
from cadd_structure.preparation.config import FetchConfig, SearchConfig
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.search import SearchWorkflow, _matches, rcsb_query


def test_mmseqs_fractions_avoid_threshold_rounding_and_validate_target():
    matches = _matches(["cf1\t123\t124\t1\t124\t125\n"], 125, 2)
    assert matches[1] == (123 / 124, 124 / 125)
    assert matches[1][0] > 0.9917
    for invalid in [
        "cf0\t1\t1\t1\t1\t125",
        "cf2\t5\t2\t1\t2\t125",
        "cf3\t1\t1\t1\t1\t125",
        "cf1\t0\t1\t1\t1\t124",
    ]:
        with pytest.raises(ValueError):
            _matches([invalid], 125, 2)


@pytest.mark.external
@pytest.mark.skipif(not shutil.which("mmseqs"), reason="MMseqs2 executable unavailable")
def test_mmseqs_preserves_identical_members_and_filters_exact_counts(mirror, tmp_path, execute):
    # Use canonical sequences with one mutation, and two different ligands on the same sequence.
    seq = "MNSDVLQRFSAGTIEPDLKGYHWPNESYIKIRSDMNAGLPWRAYTDEVKP" * 2
    for path in sorted(mirror.glob("*.gz")):
        data = gzip.decompress(path.read_bytes()).decode()
        data = data.replace("'polypeptide(L)' G", "'polypeptide(L)' " + seq)
        path.write_bytes(gzip.compress(data.encode()))
    mutant = seq[:22] + "F" + seq[23:]
    assert mutant != seq
    (mirror / "1xac.cif.gz").write_bytes(
        gzip.compress(data.replace("1XAB", "1XAC").replace(seq, mutant).encode())
    )
    db = tmp_path / "db"
    execute(
        DatabasesWorkflow,
        DatabasesConfig(action="index", database_dir=db, mirror_dir=mirror, build_mmseqs=True),
    )
    cfg = SearchConfig(
        database_dir=db, sequence=seq, minimum_identity=0.95, sequence_engine="mmseqs"
    )
    result = read_json(execute(SearchWorkflow, cfg).paths["search_results"])
    assert [r["identifier"] for r in result["results"]] == ["1xaa", "1xab", "1xac"]
    assert result["results"][0]["ligands"] != result["results"][1]["ligands"]
    assert result["results"][2]["chains"][0]["identity"] == (len(seq) - 1) / len(seq)
    cfg.minimum_identity = 1
    assert read_json(execute(SearchWorkflow, cfg).paths["search_results"])["total"] == 2


@pytest.fixture
def mirror(tmp_path, cif):
    directory = tmp_path / "mirror"
    directory.mkdir()
    for code, component in [("1xaa", "BEN"), ("1xab", "ATP")]:
        text = (
            cif.read_text().replace("1XAA", code.upper())
            + f"""
_pdbx_entity_nonpoly.entity_id 3
_pdbx_entity_nonpoly.comp_id {component}
_struct_ref.db_name UNP
_struct_ref.entity_id 1
_struct_ref.pdbx_db_accession P00001
_entity_src_nat.entity_id 1
_entity_src_nat.pdbx_organism_scientific 'Synthetic organism'
_struct.title 'Protein test'
"""
        )
        (directory / (code + ".cif.gz")).write_bytes(gzip.compress(text.encode(), mtime=0))
    return directory


def test_all_sequence_members_are_resolvable_and_pinned(mirror, tmp_path, execute):
    db = tmp_path / "db"
    db.mkdir()
    fold = b'{"schema_version":1,"databases":{"pdb100":{"version":"230517"}}}'
    (db / "active.json").write_bytes(fold)
    cfg = DatabasesConfig(database_dir=db, mirror_dir=mirror, action="index")
    done = execute(DatabasesWorkflow, cfg)
    original = active(db)
    assert original and done.metrics["snapshot"] == original
    assert read_json(done.paths["install_report"])["changes"]["added"] == ["1xaa", "1xab"]

    def search(**filters):
        result = execute(SearchWorkflow, SearchConfig(database_dir=db, **filters))
        return read_json(result.paths["search_results"])

    assert (
        search(organism="synthetic", protein_name="test", uniprot="P00001", sequence="G")["total"]
        == 2
    )
    assert search(sequence="G", ligand="BEN")["results"][0]["identifier"] == "1xaa"
    assert search(sequence="G", ligand="ATP")["results"][0]["identifier"] == "1xab"
    assert search(sequence="A")["total"] == 0
    initial = search(identifier="1xaa")["results"][0]
    selected = FetchConfig(
        identifier="1xaa",
        database_dir=db,
        snapshot=original,
        offline=True,
        cache_dir=tmp_path / "cache",
        expected_sha256=initial["sha256"],
    )
    raw, record = resolve(selected)
    assert record["snapshot"] == original
    assert raw == (mirror / "1xaa.cif.gz").read_bytes()
    (mirror / "1xab.cif.gz").unlink()
    (mirror / "1xaa.cif.gz").write_bytes(
        gzip.compress(gzip.decompress(raw).replace(b"BEN", b"ADP"), mtime=0)
    )
    updated = execute(DatabasesWorkflow, cfg)
    assert active(db) != original and search(sequence="G")["total"] == 1
    assert read_json(updated.paths["install_report"])["changes"] == {
        "added": [],
        "revised": ["1xaa"],
        "removed": ["1xab"],
    }
    assert resolve(selected)[0] == raw
    assert search(sequence="G", snapshot=original)["total"] == 2
    with pytest.raises(ValueError, match="Offline miss"):
        resolve(selected.model_copy(update={"cache_dir": None}))
    assert (db / "active.json").read_bytes() == fold


def test_offline_prefetch_plans_once_and_keeps_old_revision_pinned(
    mirror, tmp_path, execute, monkeypatch
):
    from cadd_structure.databases import coordinates as databases
    from cadd_structure.preparation import acquisition

    def forbid_network(*args):
        pytest.fail("Snapshot prefetch must never access a public provider")

    monkeypatch.setattr(acquisition, "download", forbid_network)
    db, cache = tmp_path / "db", tmp_path / "cache"
    # Names are resolved through the catalog, even in an unusual mirror layout.
    subdir = mirror / "institutional"
    subdir.mkdir()
    second = (mirror / "1xab.cif.gz").rename(subdir / "1xab.cif.gz")
    first = mirror / "1xaa.cif.gz"
    old = first.read_bytes()
    index = DatabasesConfig(database_dir=db, mirror_dir=mirror, action="index")
    execute(DatabasesWorkflow, index)
    key = active(db)
    cfg = DatabasesConfig(
        action="prefetch",
        database_dir=db,
        snapshot=key,
        cache_dir=cache,
        prefetch=[
            {"identifier": "1xaa"},
            {"identifier": "1xab"},
            {"identifier": "1XAA", "provider": "pdbe"},
        ],
    )
    checks = []
    original = databases.file_sha256

    def count(path):
        checks.append(path.name)
        return original(path)

    def run(plan):
        checks.clear()
        out = execute(DatabasesWorkflow, plan)
        assert checks == ["index.sqlite"]
        return read_json(out.paths["install_report"])

    monkeypatch.setattr(databases, "file_sha256", count)
    preview = run(cfg)
    total = len(old) + second.stat().st_size
    assert preview["dry_run"] and "prefetched" not in preview and not cache.exists()
    assert preview["unique_coordinate_bytes"] == preview["estimated_new_object_bytes"] == total
    assert len(preview["coordinate_plan"]) == 3
    first_pin = preview["coordinate_plan"][0]["fetch"]["expected_sha256"]
    assert first_pin == preview["coordinate_plan"][2]["fetch"]["expected_sha256"]

    live = cfg.model_copy(update={"dry_run": False})
    loaded = run(live)
    assert [item["resolved_via"] for item in loaded["prefetched"]] == ["mirror"] * 3
    assert all(item["snapshot"] == key for item in loaded["prefetched"])
    assert len(list((cache / "objects").iterdir())) == 2
    assert not (cache / "aliases").exists()
    assert run(cfg)["estimated_new_object_bytes"] == 0

    # Change the active index and the default alias. Keep the old catalog and cache.
    first.write_bytes(gzip.compress(gzip.decompress(old) + b"\n", mtime=0))
    execute(DatabasesWorkflow, index)
    latest = active(db)
    assert latest != key
    current = FetchConfig(identifier="1xaa", mirror_dir=mirror, cache_dir=cache, offline=True)
    new, _ = resolve(current)
    assert new != old
    first.unlink()
    second.unlink()
    rerun = run(live)
    assert rerun["active_snapshot"] == active(db) == latest
    assert rerun["snapshot"] == key
    assert [item["resolved_via"] for item in rerun["prefetched"]] == ["cache"] * 3
    assert resolve(current)[0] == new
    for item in loaded["coordinate_plan"]:
        portable = FetchConfig(**item["fetch"])
        assert portable.offline and portable.shared_cache_dir == cache and not portable.database_dir
        raw, source = resolve(portable)
        assert len(raw) == item["size"] and source["resolved_via"] == "shared_cache"
        if portable.identifier == "1xaa":
            assert raw == old
    (cache / "objects" / first_pin).write_bytes(b"x" * len(old))
    with pytest.raises(ValueError, match="Corrupt cached evidence"):
        run(live)


def test_snapshot_prefetch_checks_the_entire_selection_before_writing(
    mirror, tmp_path, execute, monkeypatch
):
    from cadd_structure.preparation import acquisition

    monkeypatch.setattr(acquisition, "download", lambda *_: pytest.fail("Unexpected network"))
    db, cache = tmp_path / "db", tmp_path / "cache"
    execute(DatabasesWorkflow, DatabasesConfig(database_dir=db, mirror_dir=mirror, action="index"))
    fields = {"action": "prefetch", "database_dir": db, "snapshot": active(db), "cache_dir": cache}
    for request in [
        {"identifier": "ATP", "resource": "ccd"},
        {"identifier": "P00001", "provider": "alphafold"},
    ]:
        with pytest.raises(ValueError, match="only deposited PDB coordinates"):
            DatabasesConfig(**fields, prefetch=[request])
    for request, reason in [
        ({"identifier": "1xac"}, "absent"),
        ({"identifier": "1xab", "expected_sha256": "a" * 64}, "conflicts"),
    ]:
        cfg = DatabasesConfig(**fields, prefetch=[{"identifier": "1xaa"}, request], dry_run=False)
        with pytest.raises(ValueError, match=reason):
            execute(DatabasesWorkflow, cfg)
        assert not cache.exists()
    cfg = DatabasesConfig(**fields, prefetch=[{"identifier": "1xaa"}], dry_run=False)
    for inside in (mirror, snapshot(db).directory):
        with pytest.raises(ValueError, match="outside"):
            execute(DatabasesWorkflow, cfg.model_copy(update={"cache_dir": inside / "cache"}))
    (mirror / "1xaa.cif.gz").write_bytes(b"changed")
    with pytest.raises(ValueError, match="Offline miss"):
        execute(DatabasesWorkflow, cfg)
    assert not (cache / "objects").exists()
    (snapshot(db).directory / "index.sqlite").write_bytes(b"broken")
    with pytest.raises(ValueError, match="Corrupt snapshot index"):
        execute(DatabasesWorkflow, cfg.model_copy(update={"dry_run": True}))


def test_public_prefetch_without_snapshot_keeps_downloading(cif, tmp_path, execute, monkeypatch):
    from cadd_structure.preparation import acquisition

    calls = []

    def download(url, limit):
        calls.append(url)
        return cif.read_bytes(), {"url": url}

    monkeypatch.setattr(acquisition, "download", download)
    cfg = DatabasesConfig(
        action="prefetch",
        database_dir=tmp_path / "db",
        cache_dir=tmp_path / "cache",
        prefetch=[{"identifier": "1xaa"}],
    )
    report = read_json(execute(DatabasesWorkflow, cfg).paths["install_report"])
    assert len(calls) == 1 and report["prefetched"][0]["resolved_via"] == "rcsb"
    assert resolve(FetchConfig(identifier="1xaa", cache_dir=cfg.cache_dir, offline=True))[0] == (
        cif.read_bytes()
    )


def test_sync_interruption_keeps_prior_generation(mirror, tmp_path, execute, monkeypatch):
    db = tmp_path / "db"
    execute(DatabasesWorkflow, DatabasesConfig(database_dir=db, mirror_dir=mirror, action="index"))
    previous = active(db)
    calls = []

    def interrupted(args, **kwargs):
        calls.append(args)
        assert "--delete" not in args
        (Path(args[-1]) / "partial.cif").write_bytes(b"interrupted")
        raise subprocess.CalledProcessError(12, args)

    monkeypatch.setattr(subprocess, "run", interrupted)
    sync = DatabasesConfig(database_dir=db, action="sync")
    execute(DatabasesWorkflow, sync)
    assert not calls
    with pytest.raises(subprocess.CalledProcessError):
        execute(DatabasesWorkflow, sync.model_copy(update={"dry_run": False}))
    assert len(calls) == 1 and active(db) == previous
    assert snapshot(db).key == previous
    assert not list(db.rglob(".staging-*"))


def test_activation_and_corruption_detection(mirror, tmp_path, execute):
    db = tmp_path / "db"
    result = execute(
        DatabasesWorkflow,
        DatabasesConfig(database_dir=db, mirror_dir=mirror, action="index", activate=False),
    )
    key = read_json(result.paths["install_report"])["snapshot"]
    assert active(db) is None
    execute(DatabasesWorkflow, DatabasesConfig(database_dir=db, action="activate", snapshot=key))
    assert active(db) == key
    (snapshot(db).directory / "index.sqlite").write_bytes(b"changed")
    with pytest.raises(ValueError, match="Corrupt"):
        snapshot(db)


def test_coordinate_reads_skip_unused_sequences_but_verify_all_inputs(
    mirror, tmp_path, execute, monkeypatch
):
    from cadd_structure.databases import coordinates as databases

    db = tmp_path / "db"
    execute(DatabasesWorkflow, DatabasesConfig(database_dir=db, mirror_dir=mirror, action="index"))
    current = snapshot(db)
    digests = []
    original = databases.file_sha256

    def measure(path):
        digests.append(path.name)
        return original(path)

    monkeypatch.setattr(databases, "file_sha256", measure)
    cfg = FetchConfig(
        database_dir=db, identifier="1xaa", cache_dir=tmp_path / "cache", offline=True
    )
    raw = resolve(cfg)[0]
    assert raw == (mirror / "1xaa.cif.gz").read_bytes()
    (current.directory / "chains.fasta").write_bytes(b"broken")
    assert resolve(cfg)[0] == raw
    for fields in ({"identifier": "1xaa"}, {"sequence": "G", "sequence_engine": "gemmi"}):
        result = execute(SearchWorkflow, SearchConfig(database_dir=db, **fields))
        assert read_json(result.paths["search_results"])["results"][0]["identifier"] == "1xaa"
    assert digests == ["index.sqlite"] * 4

    # A full audit and any MMseqs2 query must catch the defect before starting an engine.
    with pytest.raises(ValueError, match="Corrupt snapshot index: chains.fasta"):
        execute(DatabasesWorkflow, DatabasesConfig(database_dir=db))
    with pytest.raises(ValueError, match="Corrupt snapshot index: chains.fasta"):
        execute(
            SearchWorkflow, SearchConfig(database_dir=db, sequence="G", sequence_engine="mmseqs")
        )
    (current.directory / "index.sqlite").write_bytes(b"broken")
    with pytest.raises(ValueError, match="Corrupt snapshot index: index.sqlite"):
        resolve(cfg)  # A valid cache hit cannot mask a changed catalog.
    with pytest.raises(ValueError, match="Corrupt snapshot index: index.sqlite"):
        execute(SearchWorkflow, SearchConfig(database_dir=db, identifier="1xaa"))


def test_invalid_directory_is_not_a_coordinate_database(tmp_path, execute):
    root = tmp_path / "fold"
    root.mkdir()
    (root / "pdb100_230517.index").write_text("sequence index")
    with pytest.raises(ValueError, match="PDB100"):
        execute(
            DatabasesWorkflow,
            DatabasesConfig(database_dir=tmp_path / "db", mirror_dir=root, action="index"),
        )


def test_remote_search_explicit_filters_and_recorded_response(monkeypatch, execute):
    from cadd_structure.preparation import search

    sent = []
    hit = b'{"total_count":1,"result_set":[{"identifier":"3PTB","score":1.0}]}'
    entry = {
        "rcsb_id": "3PTB",
        "struct": {"title": "Trypsin with benzamidine"},
        "exptl": [{"method": "X-RAY DIFFRACTION"}],
        "rcsb_entry_info": {"resolution_combined": [1.8]},
    }
    details = json.dumps({"data": {"entries": [entry]}}).encode()

    def download(url, limit, body):
        sent.append((url, json.loads(body)))
        return (hit if url == search.SEARCH_API else details), {"url": url}

    monkeypatch.setattr(search, "download", download)
    config = SearchConfig(
        provider="rcsb", ligand="ben", uniprot="P00760", organism="Bos taurus", max_resolution=2.0
    )
    result = execute(SearchWorkflow, config)
    query = read_json(result.paths["query"])
    terms = {n["parameters"]["attribute"]: n["parameters"] for n in query["query"]["nodes"]}
    assert (
        terms["rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id"]["value"] == "BEN"
    )
    assert terms["rcsb_entity_source_organism.scientific_name"]["operator"] == "exact_match"
    assert sent == [
        (search.SEARCH_API, query),
        (search.DATA_API, {"query": search.ENTRY_QUERY, "variables": {"ids": ["3PTB"]}}),
    ]
    assert result.paths["provider_response"].read_bytes() == hit
    with ZipFile(result.paths["entry_metadata"]) as archive:
        assert archive.read("batch-0001/response.json") == details
        assert json.loads(archive.read("batch-0001/request.json")) == sent[1][1]
        assert json.loads(archive.read("batch-0001/headers.json")) == {"url": search.DATA_API}
    data = read_json(result.paths["search_results"])
    assert data["response_sha256"] == search.digest(hit)
    assert "warning" not in data["entry_metadata"]
    (row,) = data["results"]
    assert (row["identifier"], row["score"], row["resolution"]) == ("3ptb", 1.0, 1.8)
    assert row["title"] == "Trypsin with benzamidine" and row["method"] == "X-RAY DIFFRACTION"
    assert (
        rcsb_query(SearchConfig(provider="rcsb", similar_ligand_smiles="C1=CC=CC=C1"))["query"][
            "service"
        ]
        == "chemical"
    )
    with pytest.raises(ValueError):
        SearchConfig(similar_ligand_smiles="CO")
    with pytest.raises(ValueError):
        SearchConfig(sequence="TOO-SHORT", provider="rcsb")


def test_remote_details_match_accessions_across_batches(monkeypatch, execute):
    from cadd_structure.preparation import search

    hits = [
        {"identifier": "1R02", "score": 1},
        {"identifier": "1e10", "score": 0.75},
        {"identifier": "pdb_1000xyzz", "score": 0},
    ]
    nmr = {
        "rcsb_id": "pdb_00001r02",
        "struct": {"title": "Solution structure, Orexin-A"},
        "exptl": [{"method": "SOLUTION NMR"}],
        "rcsb_entry_info": {"resolution_combined": None},
        "nonpolymer_entities": None,
    }
    other = {
        "rcsb_id": "1E10",
        "struct": {"title": "Hybrid structure"},
        "exptl": [{"method": name} for name in ["METHOD A", "METHOD B", "METHOD A"]],
        "rcsb_entry_info": {"resolution_combined": [3.2, None, -1, 2.4]},
        "nonpolymer_entities": [
            {"rcsb_nonpolymer_entity_container_identifiers": {"nonpolymer_comp_id": code}}
            for code in ("SO4", "BEN", "SO4")
        ],
        "polymer_entities": [
            {"rcsb_polymer_entity_container_identifiers": {"asym_ids": ["B", "A"]}}
        ],
    }
    batches = []

    def download(url, limit, body):
        if url == search.SEARCH_API:
            return json.dumps({"total_count": 3, "result_set": hits}).encode(), {}
        batches.append(json.loads(body)["variables"]["ids"])
        entries = [other, nmr] if len(batches) == 1 else [dict(other, rcsb_id="PDB_1000XYZZ")]
        return json.dumps({"data": {"entries": entries}}).encode(), {}

    monkeypatch.setattr(search, "download", download)
    monkeypatch.setattr(search, "ENTRY_BATCH_SIZE", 2)
    result = execute(SearchWorkflow, SearchConfig(provider="rcsb", protein_name="Orexin"))
    assert batches == [["1R02", "1E10"], ["PDB_1000XYZZ"]]
    data = read_json(result.paths["search_results"])
    assert "warning" not in data["entry_metadata"]
    assert data["results"][1]["resolutions"] == [3.2, 2.4]
    views = result.paths["gui_analysis_manifest"].parent
    with (views / "entries.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert [(r["pdb_id"], r["score"]) for r in rows] == [
        ("1r02", "1"),
        ("1e10", "0.75"),
        ("pdb_1000xyzz", "0"),
    ]
    assert rows[0]["title"] == nmr["struct"]["title"] and rows[0]["resolution_A"] == ""
    assert rows[0]["method"] == "SOLUTION NMR"
    assert rows[1]["resolution_A"] == "2.4" and rows[1]["method"] == "METHOD A / METHOD B"
    assert rows[1]["ligands"] == "BEN, SO4" and rows[1]["chains"] == "A, B"
    assert rows[2]["title"] == "Hybrid structure"


@pytest.mark.parametrize("failure", ["timeout", "invalid", "partial"])
def test_metadata_failure_preserves_ranked_hits_and_warns(monkeypatch, execute, failure):
    from cadd_structure.preparation import search

    def download(url, limit, body):
        if url == search.SEARCH_API:
            hits = (
                b'{"total_count":2,"result_set":[{"identifier":"1R02","score":1},'
                b'{"identifier":"1WSO","score":0.9}]}'
            )
            return hits, {}
        if failure == "timeout":
            raise TimeoutError("service unavailable")
        if failure == "invalid":
            return b"not JSON", {}
        partial = (
            b'{"data":{"entries":[null,{"rcsb_id":"1WSO","struct":{"title":"Orexin"},'
            b'"exptl":[{"method":"SOLUTION NMR"}]},{"rcsb_id":"9ZZZ"}]},'
            b'"errors":[{"message":"unavailable"}]}'
        )
        return partial, {}

    monkeypatch.setattr(search, "download", download)
    result = execute(SearchWorkflow, SearchConfig(provider="rcsb", protein_name="Orexin"))
    data = read_json(result.paths["search_results"])
    first, second = data["results"]
    assert first == {"identifier": "1r02", "score": 1}
    assert (second["identifier"], second["score"]) == ("1wso", 0.9)
    assert second.get("title") == ("Orexin" if failure == "partial" else None)
    metadata = data["entry_metadata"]
    assert metadata["matched"] == (1 if failure == "partial" else 0)
    view = read_json(result.paths["gui_analysis_manifest"].with_name("entries.json"))
    assert metadata["warning"] and view["warnings"] == [metadata["warning"]]


def test_queued_jobs_keep_submission_snapshot(mirror, tmp_path, execute):
    db = tmp_path / "db"
    index = DatabasesConfig(database_dir=db, mirror_dir=mirror, action="index")
    execute(DatabasesWorkflow, index)
    generation = snapshot(db)

    def queued(workflow, cfg):
        submitted = workflow(cfg).prepare_job()
        assert cfg.snapshot is None
        job = Job.from_metadata_dict(
            json.loads((submitted.run_directory / "metadata.json").read_bytes())
        )
        assert job.metadata["coordinate_snapshot"] == generation.key
        return workflow(type(cfg).model_validate_json(cfg.model_dump_json())), job

    args = {"database_dir": db, "registry_path": tmp_path / "jobs.sqlite"}
    search, sj = queued(
        SearchWorkflow,
        SearchConfig(
            **args,
            backend="slurm",
            protein_name="protein",
            limit=1,
            run_directory=tmp_path / "search",
        ),
    )
    fetch_config = FetchConfig(
        **args,
        identifier="1xab",
        offline=True,
        cache_dir=tmp_path / "cache",
        run_directory=tmp_path / "fetch",
    )
    original, _ = resolve(fetch_config)
    fetch, fj = queued(FetchWorkflow, fetch_config)
    (mirror / "1xab.cif.gz").unlink()
    execute(DatabasesWorkflow, index)
    assert active(db) != generation.key

    hits = search.run(sj)
    assert hits.status == JobStatus.COMPLETED
    assert read_json(hits.paths["query"])["snapshot"] == generation.key
    result = read_json(hits.paths["search_results"])
    assert result["total"] == 2
    assert [row["identifier"] for row in result["results"]] == ["1xaa"]
    found = fetch.run(fj)
    assert found.status == JobStatus.COMPLETED
    assert found.paths["source"].read_bytes() == original
    assert read_json(found.paths["source_record"])["snapshot"] == generation.key

    del fj.metadata["coordinate_snapshot"]
    assert "Missing reviewed" in fetch.run(fj).metrics["error"]
    (generation.directory / "READY").write_text("invalid")
    assert "READY" in search.run(sj).metrics["error"]


def test_slurm_search_can_pin_worker_only_index(mirror, tmp_path, execute):
    db = tmp_path / "db"
    execute(DatabasesWorkflow, DatabasesConfig(database_dir=db, mirror_dir=mirror, action="index"))
    worker_only = tmp_path / "worker"
    config = SearchConfig(
        database_dir=worker_only,
        snapshot=active(db),
        identifier="1xab",
        backend="slurm",
        run_directory=tmp_path / "run",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = SearchWorkflow(config)
    job = workflow.prepare_job()
    assert not worker_only.exists()
    db.rename(worker_only)
    result = workflow.run(job)
    assert result.status == JobStatus.COMPLETED
    assert read_json(result.paths["search_results"])["snapshot"] == config.snapshot


def test_no_remote_results_preserves_empty_body(monkeypatch, tmp_path):
    import hashlib
    import io
    import urllib.request

    class NoContent(io.BytesIO):
        status = 204

    monkeypatch.setattr(urllib.request, "urlopen", lambda *a, **k: NoContent())
    config = SearchConfig(
        provider="rcsb",
        identifier="1xab",
        run_directory=tmp_path / "run",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = SearchWorkflow(config)
    result = workflow.run(workflow.prepare_job())
    assert result.status == JobStatus.COMPLETED
    data = read_json(result.paths["search_results"])
    assert data["response_metadata"]["status"] == 204
    assert data["total"] == 0 and not data["results"]
    assert data["response_sha256"] == hashlib.sha256(b"").hexdigest()
    assert result.paths["provider_response"].read_bytes() == b""
    assert "entry_metadata" not in result.paths and "entry_metadata" not in data


def test_sequence_ranking_preserves_members_counts_and_stable_ties(tmp_path):
    from cadd_structure.preparation.search import _top_entries

    def member(code, label, number, sequence="DDD"):
        return {
            "id": code,
            "member": number,
            "label": label,
            "sequence": sequence,
            "sha256": code,
            "title": "",
            "resolution": None,
            "method": None,
            "revision": "",
            "author": label,
            "entity": label,
            "name": "",
            "organisms": "",
        }

    rows = [
        member("1aaa", "A", 1),
        member("1aab", "A", 2),
        member("1aac", "A", 3),
        member("1aac", "B", 4),
        member("1aad", "A", 5, "GGG"),
        member("1aae", "A", 6),
        member("1aaf", "A", 7),
        member("1aag", None, None, None),
    ]
    matches = {
        1: (0.4, 0.9),
        2: (0.61, 0.86),
        3: (0.61, 0.81),
        4: (0.9, 0.92),
        6: (0.99, 0.25),
        7: (0.61, 0.75),
    }
    query = SearchConfig(database_dir=tmp_path, sequence="GGG", minimum_identity=0.4, limit=3)
    total, hits = _top_entries(iter(rows), query, 0.7, matches)
    assert total == 5
    assert [r["identifier"] for r in hits] == ["1aad", "1aac", "1aab"]
    assert [c["identity"] for c in hits[1]["chains"]] == [0.61, 0.9]
    assert hits[0]["chains"][0]["query_coverage"] == 1.0
    total, hits = _top_entries(
        iter(rows), SearchConfig(database_dir=tmp_path, protein_name="test"), 0.7, None
    )
    assert total == 7 and hits[-1]["chains"] == []


def test_slow_build_cannot_replace_a_later_activation(tmp_path, mirror, execute, monkeypatch):
    from cadd_structure.databases import coordinates as databases
    from cadd_structure.preparation.runtime import ReviewRequired

    db = tmp_path / "db"
    cfg = DatabasesConfig(database_dir=db, mirror_dir=mirror, action="index")
    execute(DatabasesWorkflow, cfg)
    first = active(db)
    other = tmp_path / "other"
    other.mkdir()
    shutil.copyfile(mirror / "1xaa.cif.gz", other / "1xaa.cif.gz")
    installed = execute(
        DatabasesWorkflow, cfg.model_copy(update={"activate": False, "mirror_dir": other})
    )
    winner = read_json(installed.paths["install_report"])["snapshot"]
    assert first != winner and active(db) == first
    install = databases.install
    (mirror / "1xaa.cif.gz").unlink()

    def delayed(config, previous):
        selected = install(config, previous)
        # A different publisher finishes while this job is indexing.
        databases._activate(db, first, winner)
        return selected

    monkeypatch.setattr(databases, "install", delayed)
    with pytest.raises(ReviewRequired, match="changed during") as stopped:
        execute(DatabasesWorkflow, cfg)
    (issue,) = stopped.value.issues
    assert issue["previous_snapshot"] == first
    assert issue["active_snapshot"] == active(db) == winner
    staged = snapshot(db, issue["candidate_snapshot"])
    assert staged.key not in (first, winner)
    assert snapshot(db, first).manifest["counts"]["entries"] == 2
    databases._activate(db, first, winner)  # same selection is idempotent
    assert active(db) == winner

    with databases._writer(db, "activation"):
        assert snapshot(db).key == winner  # reads never need this lock
        with pytest.raises(RuntimeError, match="activation is in progress"):
            databases._activate(db, winner, staged.key)
    assert active(db) == winner
    execute(
        DatabasesWorkflow, DatabasesConfig(database_dir=db, action="activate", snapshot=staged.key)
    )
    assert active(db) == staged.key


def test_explicit_rollback_from_a_damaged_active_generation(mirror, tmp_path, execute):
    db = tmp_path / "db"
    cfg = DatabasesConfig(database_dir=db, mirror_dir=mirror, action="index")
    execute(DatabasesWorkflow, cfg)
    original = active(db)
    (mirror / "1xab.cif.gz").unlink()
    execute(DatabasesWorkflow, cfg)
    damaged = snapshot(db)
    assert damaged.key != original
    (damaged.directory / "index.sqlite").write_bytes(b"interrupted")
    with pytest.raises(ValueError, match="Corrupt"):
        execute(DatabasesWorkflow, DatabasesConfig(database_dir=db))
    activate = DatabasesConfig(database_dir=db, action="activate", snapshot=damaged.key)
    with pytest.raises(ValueError, match="Corrupt"):
        execute(DatabasesWorkflow, activate)
    assert active(db) == damaged.key
    rollback = execute(DatabasesWorkflow, activate.model_copy(update={"snapshot": original}))
    report = read_json(rollback.paths["install_report"])
    assert report["previous_snapshot"] == damaged.key
    assert report["changes"] is None and "Corrupt" in report["previous_error"]
    assert active(db) == snapshot(db).key == original
    assert (damaged.directory / "index.sqlite").read_bytes() == b"interrupted"


def test_local_sync_takes_shared_lease(tmp_path):
    from cadd_structure import locks
    from cadd_structure.databases.coordinates import _writer, namespace

    path = namespace(tmp_path) / ".locks" / "sync.lease"
    with _writer(tmp_path, "sync"):
        owner = locks.lock_holder(path)
        assert owner["resource"] == "pdb_mmcif" and owner["operation"] == "sync"
    assert not path.exists()


def test_unified_database_job_publishes_both_inventories(mirror, tmp_path):
    from cadd_structure.preparation.gui import database_review

    root = tmp_path / "shared"
    root.mkdir()
    original = b'{"schema_version":1,"databases":{"pdb100":{"version":"230517"}}}'
    (root / "active.json").write_bytes(original)
    cfg = DatabasesConfig(
        databases_dir=root,
        action="index",
        mirror_dir=mirror,
        registry_path=tmp_path / "jobs.sqlite",
        run_directory=tmp_path / "index",
    )
    workflow = DatabasesWorkflow(cfg)
    job = workflow.prepare_job()
    assert job.tool_name == "databases" and job.metadata["section"] == "structure"
    result = workflow.run(job)
    assert result.status == JobStatus.COMPLETED, result.metrics
    assert (root / "active.json").read_bytes() == original
    inventory = read_json(result.paths["active_databases"])
    assert inventory["snapshot"] == active(root)
    assert inventory["databases"] == json.loads(original)["databases"]
    assert result.paths["active_databases"] != root / "active.json"
    assert read_json(result.paths["install_report"])["pdb100"]["status"] == "unavailable"
    assert DatabasesConfig(database_dir=root).databases_dir == root
    assert DatabasesConfig(databases_dir=root).action == "status"
    preview = DatabasesConfig(databases_dir=root, action="sync")
    assert preview.preview_only and not database_review(preview)["warnings"]
    assert database_review(preview.model_copy(update={"dry_run": False}))["warnings"]


@pytest.mark.parametrize("stored", [{}, {"dry_run": None}, {"dry_run": False}])
def test_reviewing_status_never_opts_a_later_draft_into_archive_transfer(
    tmp_path, monkeypatch, stored
):
    from cadd_structure.databases import coordinates
    from cadd_structure.preparation.gui import database_review
    from cadd_structure.preparation.runtime import review

    monkeypatch.setattr(coordinates, "install", lambda *_: pytest.fail("Unexpected transfer"))
    root = tmp_path / "shared"
    status = DatabasesConfig(
        databases_dir=root,
        registry_path=tmp_path / "jobs.sqlite",
        run_directory=tmp_path / "preview",
        **stored,
    )
    # Workbench retains a validated config when moving between steps and actions.
    draft = status.model_dump(mode="json")
    assert draft["dry_run"] is None
    draft["action"] = "sync"
    config = DatabasesConfig.model_validate(draft)
    assert database_review(config)["rows"]["Preview only"] is True
    assert config.model_dump(mode="json")["dry_run"] is None
    assert review(config) != review(config.model_copy(update={"dry_run": False}))
    job = DatabasesWorkflow(config).prepare_job()
    assert job.metadata["dry_run"] is True
    worker = DatabasesWorkflow(DatabasesConfig.model_validate_json(config.model_dump_json()))
    result = worker.run(job)
    assert result.status == JobStatus.COMPLETED, result.metrics
    assert read_json(result.paths["install_report"])["dry_run"] is True
    assert not root.exists()


def test_selecting_an_offline_snapshot_recalculates_the_prefetch_default(tmp_path):
    public = DatabasesConfig(
        databases_dir=tmp_path / "shared",
        action="prefetch",
        cache_dir=tmp_path / "cache",
        prefetch=[{"identifier": "1crn"}],
    )
    assert not public.preview_only
    draft = public.model_dump(mode="json")
    draft["snapshot"] = "b" * 64
    assert DatabasesConfig.model_validate(draft).preview_only
    assert not DatabasesConfig.model_validate({**draft, "dry_run": False}).preview_only


def test_public_prefetch_preview_never_downloads_or_writes(tmp_path, execute, monkeypatch):
    from cadd_structure.preparation import acquisition

    monkeypatch.setattr(acquisition, "download", lambda *_: pytest.fail("Unexpected network"))
    cfg = DatabasesConfig(
        databases_dir=tmp_path / "db",
        action="prefetch",
        dry_run=True,
        cache_dir=tmp_path / "cache",
        prefetch=[{"identifier": "1xaa"}],
    )
    result = execute(DatabasesWorkflow, cfg)
    report = read_json(result.paths["install_report"])
    assert report["dry_run"] is True and report["requests"][0]["identifier"] == "1xaa"
    assert not cfg.cache_dir.exists() and not cfg.databases_dir.exists()


def test_database_actions_refuse_ambiguous_or_mixed_inputs(tmp_path):
    old = DatabasesConfig.example_dict()
    old.pop("action")
    assert DatabasesConfig.model_validate(old).action == "install"
    with pytest.raises(ValueError, match="Catalogue installation"):
        DatabasesConfig.model_validate({**old, "action": "sync"})
    with pytest.raises(ValueError, match="Coordinate settings"):
        DatabasesConfig.model_validate({**old, "mirror_dir": tmp_path})
    with pytest.raises(ValueError, match="archive_dir"):
        DatabasesConfig(databases_dir=tmp_path, action="install")
    with pytest.raises(ValueError, match="database_dir"):
        DatabasesConfig(databases_dir=tmp_path, database_dir=tmp_path / "other")
    with pytest.raises(ValueError, match="dry_run"):
        DatabasesConfig(databases_dir=tmp_path, action="index", mirror_dir=tmp_path, dry_run=True)


@pytest.mark.parametrize("config", [FetchConfig, SearchConfig])
def test_same_database_root_for_coordinate_readers(tmp_path, config):
    from cadd_structure.preparation.runtime import review

    common = {"identifier": "1crn", "snapshot": "a" * 64}
    current = config(databases_dir=tmp_path, **common)
    previous = config(database_dir=tmp_path, **common)
    assert current.database_dir == tmp_path
    assert current.model_dump()["database_dir"] == tmp_path
    assert review(current) == review(previous)
    with pytest.raises(ValueError, match="databases_dir"):
        config(database_dir=tmp_path, databases_dir=tmp_path / "other", **common)


@pytest.mark.parametrize("action", ["sync", "install"])
def test_worker_cannot_turn_reviewed_preview_into_transfer(tmp_path, monkeypatch, action):
    from cadd_structure.databases import coordinates, workflow

    def unexpected(*args, **kwargs):
        pytest.fail("Unauthorised transfer")

    monkeypatch.setattr(workflow, "install_entry", unexpected)
    monkeypatch.setattr(coordinates, "install", unexpected)
    options = {}
    if action == "install":
        options.update(
            work_dirs=[tmp_path / "work"],
            archive_dir=tmp_path / "archive",
            databases=[
                {
                    "name": "control",
                    "version": "1",
                    "role": "weights",
                    "recipe": "file",
                    "url": "https://example.invalid/control",
                    "db_name": "control",
                }
            ],
        )
    cfg = DatabasesConfig(
        databases_dir=tmp_path / "root",
        action=action,
        dry_run=True,
        run_directory=tmp_path / "job",
        registry_path=tmp_path / "jobs.sqlite",
        **options,
    )
    runner = DatabasesWorkflow(cfg)
    job = runner.prepare_job()
    runner.config.dry_run = False
    result = runner.run(job)
    assert result.status == JobStatus.FAILED
    assert "changed after review" in result.metrics["error"]
    assert not cfg.databases_dir.exists()


def test_damaged_template_activation_is_reported_without_changing_coordinates(
    mirror, tmp_path, execute
):
    root = tmp_path / "shared"
    cfg = DatabasesConfig(databases_dir=root, action="index", mirror_dir=mirror)
    execute(DatabasesWorkflow, cfg)
    key = active(root)
    (root / "active.json").write_bytes(b"bad catalogue")
    status = execute(DatabasesWorkflow, DatabasesConfig(databases_dir=root))
    report = read_json(status.paths["install_report"])
    assert report["active_snapshot"] == key and report["catalogue_error"]
    assert report["pdb100"]["status"] == "unavailable"
    assert (root / "active.json").read_bytes() == b"bad catalogue"
