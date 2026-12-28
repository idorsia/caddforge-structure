import gzip
import json
from concurrent.futures import ThreadPoolExecutor

import pytest

from cadd_structure.preparation import acquisition
from cadd_structure.preparation.acquisition import FetchWorkflow, decode, endpoint, resolve
from cadd_structure.preparation.config import FetchConfig
from cadd_structure.preparation.formats import mmcif
from cadd_structure.preparation.model import load_model
from cadd_structure.preparation.runtime import digest
from cadd_structure.preparation.selection import Selection, select


def forbidden(*args, **kwargs):
    pytest.fail("Network used on a local or offline request")


@pytest.mark.parametrize("provider", ["rcsb", "pdbe"])
def test_multi_pdb_download_is_an_ordered_source_collection(cif, execute, monkeypatch, provider):
    from caddforge.core.artifacts import iter_manifest_paths

    from cadd_structure.preparation.tools import FetchTool

    calls = []
    codes = ["4s0v", "6tp3", "6tot"]

    def download(url, limit):
        code = url.split("/")[-1].split(".")[0]
        calls.append(code)
        body = cif.read_text().replace("1XAA", code.upper()).encode()
        return (gzip.compress(body) if provider == "rcsb" else body), {"url": url}

    monkeypatch.setattr(acquisition, "download", download)
    cfg = FetchConfig(identifier="4s0v, 6tp3, 6tot", provider=provider)
    assert cfg.identifiers == codes
    for text in ("4S0V 6tp3 6tot", "  4s0v, 6tp3\n6tot pdb_00004s0v "):
        alternate = FetchConfig(identifier=text, provider=provider)
        assert alternate.scientific_config() == cfg.scientific_config()
    with pytest.raises(ValueError, match="one resource"):
        resolve(cfg)
    out = execute(FetchWorkflow, cfg)
    assert calls == codes == out.extra["identifiers"]
    assert "source" not in out.paths and "source_record" not in out.paths
    assert out.metrics == {"members": 3, "unique_sources": 3}
    manifests = {
        port.name: list(
            iter_manifest_paths(out.paths[port.result_path_key], port.path_collection_column)
        )
        for port in FetchTool.output_ports
        if port.path_collection_column
    }
    assert [p.name.split(".")[0] for p in manifests["sources"]] == codes
    rows = json.loads(out.paths["batch_report"].read_bytes())["members"]
    for i, code in enumerate(codes):
        record = manifests["source_records"][i]
        assert json.loads(record.read_bytes())["identifier"] == code
        assert rows[i]["sha256"] == digest(manifests["sources"][i].read_bytes())
        assert rows[i]["record_sha256"] == digest(record.read_bytes())


def test_batch_validates_every_id_and_never_publishes_a_partial_result(tmp_path, cif, monkeypatch):
    from caddforge.core import JobStatus

    from cadd_structure.preparation.config import ResourceRequest

    for ids in (", ,", "4s0v, wrong", "6tp3 ../6tot"):
        with pytest.raises(ValueError, match="PDB ID"):
            FetchConfig(identifier=ids)
    with pytest.raises(ValueError, match="multiple PDB IDs"):
        FetchConfig(identifier="4s0v 6tp3", expected_sha256="d" * 64)
    with pytest.raises(ValueError, match="prefetch"):
        ResourceRequest(identifier="4s0v 6tp3")
    with pytest.raises(ValueError):
        FetchConfig(identifier="4s0v 6tp3", resource="assembly", assembly_id=1)
    monkeypatch.setattr(acquisition, "download", lambda *a: (cif.read_bytes(), {}))
    workflow = FetchWorkflow(
        FetchConfig(
            identifier="1xaa 6tot",
            run_directory=tmp_path / "run",
            registry_path=tmp_path / "registry.sqlite",
        )
    )
    result = workflow.run(workflow.prepare_job())
    assert result.status == JobStatus.FAILED
    assert "Expected 6tot" in result.metrics["error"]
    assert set(result.paths) == {"diagnostics"}
    assert set((tmp_path / "run" / "results").glob("structure-*")) == {result.paths["diagnostics"]}


def test_local_is_never_shared(pdb, tmp_path, monkeypatch, execute):
    monkeypatch.setattr(acquisition, "download", forbidden)
    output = execute(
        FetchWorkflow, FetchConfig(input_path=pdb, cache_dir=tmp_path / "shared", offline=True)
    )
    assert output.paths["source"].read_bytes() == pdb.read_bytes()
    assert not (tmp_path / "shared").exists()
    assert json.loads(output.paths["source_record"].read_text())["format"] == "pdb"


def test_concurrent_mirror_refresh_and_pinned_offline_replay(cif, tmp_path, monkeypatch):
    monkeypatch.setattr(acquisition, "download", forbidden)
    body = gzip.compress(cif.read_bytes(), mtime=0)
    root = tmp_path / "mirror"
    path = root / "divided/mmCIF/xa/1xaa.cif.gz"
    path.parent.mkdir(parents=True)
    path.write_bytes(body)
    cache = tmp_path / "cache"
    config = FetchConfig(identifier="pdb_00001xaa", mirror_dir=root, cache_dir=cache, offline=True)
    with ThreadPoolExecutor(max_workers=4) as executor:
        results = list(executor.map(resolve, [config] * 8))
    assert all(data == body and record["sha256"] == digest(body) for data, record in results)
    assert not list(cache.rglob("*.pending"))
    assert len(list((cache / "objects").iterdir())) == 1
    new = gzip.compress(cif.read_bytes().replace(b"1.123456", b"1.456789"), mtime=0)
    path.write_bytes(new)
    assert resolve(config)[0] == body
    assert resolve(config.model_copy(update={"refresh": True}))[0] == new
    assert resolve(config)[0] == new
    path.unlink()
    assert resolve(config.model_copy(update={"expected_sha256": digest(body)}))[0] == body
    (cache / "objects" / digest(new)).write_bytes(body)
    with pytest.raises(ValueError, match="Corrupt"):
        resolve(config)


def test_read_only_cache_overlay_and_pinned_replay(cif, tmp_path, monkeypatch):
    monkeypatch.setattr(acquisition, "download", forbidden)
    shared, overlay, mirror = (tmp_path / name for name in ("shared", "local", "mirror"))
    mirror.mkdir()
    path = mirror / "1xaa.cif"
    first = cif.read_bytes()
    path.write_bytes(first)
    seed = FetchConfig(identifier="1xaa", mirror_dir=mirror, cache_dir=shared, offline=True)
    assert "shared_cache_dir" not in seed.scientific_config()
    resolve(seed)

    def inventory():
        return {p: (p.stat().st_mtime_ns, p.read_bytes()) for p in shared.rglob("*") if p.is_file()}

    before = inventory()
    cfg = FetchConfig(
        identifier="1xaa",
        shared_cache_dir=shared,
        cache_dir=overlay,
        mirror_dir=mirror,
        offline=True,
    )
    assert cfg.scientific_config()["shared_cache_dir"] == str(shared)
    updated = first + b"\n"
    path.write_bytes(updated)
    raw, record = resolve(cfg)
    assert raw == first and record["resolved_via"] == "shared_cache"
    assert not overlay.exists()
    assert resolve(cfg.model_copy(update={"refresh": True}))[0] == updated
    path.unlink()
    assert resolve(cfg)[0] == updated
    pinned = cfg.model_copy(update={"expected_sha256": digest(first)})
    assert resolve(pinned)[0] == first
    assert not (overlay / "objects" / digest(first)).exists()
    assert inventory() == before

    # Never hide corruption by silently selecting the shared alias instead.
    (overlay / "objects" / digest(updated)).write_bytes(first)
    with pytest.raises(ValueError, match="Corrupt"):
        resolve(cfg)
    (shared / "objects" / digest(first)).unlink()
    with pytest.raises(ValueError, match="Incomplete"):
        resolve(pinned)


def test_non_overlapping_cache_directories(tmp_path):
    shared = tmp_path / "shared"
    shared.mkdir()
    link = tmp_path / "alias"
    link.symlink_to(shared, target_is_directory=True)
    for writable in (shared, tmp_path, shared / "nested", link / "nested"):
        with pytest.raises(ValueError, match="non-overlapping"):
            FetchConfig(identifier="1xaa", cache_dir=writable, shared_cache_dir=shared)


def test_concurrent_public_requests_fill_cache_once(cif, tmp_path, monkeypatch):
    from threading import Barrier

    cfg = FetchConfig(identifier="1xaa", cache_dir=tmp_path / "cache")
    calls = []
    barrier = Barrier(6, timeout=10)

    def download(url, limit):
        calls.append(url)
        return cif.read_bytes(), {}

    def fetch():
        barrier.wait()
        return resolve(cfg)

    monkeypatch.setattr(acquisition, "download", download)
    with ThreadPoolExecutor(max_workers=6) as pool:
        results = [pool.submit(fetch) for _ in range(6)]
        records = [item.result()[1] for item in results]
    assert calls == [endpoint(cfg)]
    assert [item["resolved_via"] for item in records].count("cache") == 5
    assert {item["sha256"] for item in records} == {digest(cif.read_bytes())}


def test_shared_assembly_rechecks_the_exact_deposited_parent(cif, tmp_path, monkeypatch):
    model = load_model(cif)
    select(model, Selection(assembly="1"))
    expanded = mmcif(model).replace(b"data_caddforge", b"data_XXXX\n_entry.id XXXX")
    shared = tmp_path / "shared"
    args = {"identifier": "1xaa", "resource": "assembly", "assembly_id": 1}
    monkeypatch.setattr(
        acquisition,
        "download",
        lambda url, limit: (expanded if "assembly" in url else cif.read_bytes(), {}),
    )
    resolve(FetchConfig(**args, cache_dir=shared))
    monkeypatch.setattr(acquisition, "download", forbidden)
    cfg = FetchConfig(**args, shared_cache_dir=shared, offline=True)
    raw, record = resolve(cfg)
    assert raw == expanded and record["assembly_parent_sha256"] == digest(cif.read_bytes())
    (shared / "objects" / record["assembly_parent_sha256"]).write_bytes(expanded)
    with pytest.raises(ValueError, match="Corrupt"):
        resolve(cfg)


def test_provider_identity_and_compression_limits(cif, monkeypatch, tmp_path):
    config = FetchConfig(identifier="1xaa", provider="pdbe", cache_dir=tmp_path / "cache")
    assert endpoint(config).endswith("1xaa.cif")
    monkeypatch.setattr(acquisition, "download", lambda *_: (cif.read_bytes(), {}))
    data, record = resolve(config)
    assert record["origin"] == "pdbe" and data == cif.read_bytes()
    cfg = FetchConfig(identifier="3ptb", provider="rcsb", cache_dir=config.cache_dir)
    with pytest.raises(ValueError, match="received"):
        resolve(cfg)
    assert not any("3ptb" in p.name for p in config.cache_dir.rglob("*"))
    with pytest.raises(ValueError, match="exceeds"):
        decode(gzip.compress(b"a" * 1000), 10)
    with pytest.raises((ValueError, EOFError)):
        decode(gzip.compress(b"xyz")[:-3])


def test_interrupted_update_leaves_prior_alias(cif, tmp_path, monkeypatch):
    cfg = FetchConfig(identifier="1xaa", cache_dir=tmp_path / "cache")
    monkeypatch.setattr(acquisition, "download", lambda *_: (cif.read_bytes(), {}))
    first = resolve(cfg)[0]
    monkeypatch.setattr(acquisition, "download", lambda *_: (cif.read_bytes() + b"\n", {}))

    def fail(target, record):
        raise OSError("interrupted")

    monkeypatch.setattr(acquisition, "atomic_write_json", fail)
    with pytest.raises(OSError):
        resolve(cfg.model_copy(update={"refresh": True}))
    assert resolve(cfg.model_copy(update={"offline": True}))[0] == first


def test_pdb100_alone_is_not_a_coordinate_mirror(tmp_path, monkeypatch):
    monkeypatch.setattr(acquisition, "download", forbidden)
    (tmp_path / "pdb100_230517").write_text(">1xaa_A\nG\n")
    with pytest.raises(ValueError, match="Offline miss"):
        resolve(FetchConfig(identifier="1xaa", mirror_dir=tmp_path, offline=True))


@pytest.mark.parametrize("identifier", ["../../../", "AB/CD", "0x01", "1aaaaaaaa", "1ab:"])
def test_reject_invalid_identifiers(identifier):
    with pytest.raises(ValueError):
        FetchConfig(identifier=identifier)


def test_preexpanded_assembly_requires_matching_deposited_parent(cif, tmp_path, execute):
    m = load_model(cif)
    select(m, Selection(assembly="1"))
    expanded = tmp_path / "assembly.cif"
    expanded.write_bytes(mmcif(m).replace(b"data_caddforge", b"data_XXXX\n_entry.id XXXX"))
    config = FetchConfig(
        identifier="1xaa",
        input_path=expanded,
        assembly_parent_path=cif,
        resource="assembly",
        assembly_id=1,
    )
    result = execute(FetchWorkflow, config)
    assert result.paths["assembly_parent"].read_bytes() == cif.read_bytes()
    record = json.loads(result.paths["source_record"].read_text())
    assert record["verified_sites"] == 10 and record["reported_entry"] == "XXXX"
    assert record["entry"] == "1XAA"
    expanded.write_bytes(expanded.read_bytes().replace(b"1.123456", b"1.234567"))
    with pytest.raises(ValueError, match="Assembly site"):
        resolve(config)


def test_supplemental_resources_validate_identity(monkeypatch):
    data = {
        "ccd": b"data_BEN\n_chem_comp.id BEN\n_chem_comp_atom.atom_id C1\n",
        "sifts": b'{"1xaa":{"UniProt":{}}}',
        "metadata": b'{"rcsb_id":"1XAA"}',
        "validation": gzip.compress(b'<ValidationReport><Entry pdbid="1XAA"/></ValidationReport>'),
        "structure_factors": b"data_1xaa\n_entry.id 1xaa\n_refln.index_h 1\n",
    }
    for resource, content in data.items():
        cfg = FetchConfig(identifier="BEN" if resource == "ccd" else "1xaa", resource=resource)
        monkeypatch.setattr(acquisition, "download", lambda *_, content=content: (content, {}))
        assert resolve(cfg)[0] == content
        with pytest.raises(ValueError):
            resolve(cfg.model_copy(update={"identifier": "2xbc"}))
