import json
import os
import shutil
from pathlib import Path

import pytest
from caddforge.core import JobStatus

from cadd_structure.ligandmpnn import LigandMPNNConfig as Config
from cadd_structure.ligandmpnn import LigandMPNNWorkflow as Workflow
from cadd_structure.ligandmpnn import engine
from cadd_structure.ligandmpnn.inputs import fasta, structure
from cadd_structure.preparation.config import PrepareConfig
from cadd_structure.preparation.operations import PrepareWorkflow

from .test_gui import published


@pytest.fixture
def fake(monkeypatch):
    def run(work, sha, threads):
        assert sha == "a" * 64
        spec = json.loads((work / "request.json").read_text())
        records = []
        for name, seq in spec["inputs"].items():
            records.append(
                {
                    "name": name if spec["operation"] == "score" else "design_1",
                    "sequence": seq,
                    "logp": [-1.5] * len(seq),
                }
            )
        if spec["pack"]:
            packed = work / "record-0/packed"
            packed.mkdir(parents=True)
            shutil.copyfile(work / "input.pdb", packed / "input_packed_1_1.pdb")
        (work / "records.json").write_text(json.dumps(records))

    monkeypatch.setattr(engine, "run", run)
    monkeypatch.setattr(engine, "resources", lambda: (None, "a" * 64))


def test_coordinates_and_pack(pdb, tmp_path, fake):
    original = pdb.read_bytes()
    cfg = Config(
        input_path=pdb,
        pack_side_chains=True,
        registry_path=tmp_path / "jobs.sqlite",
        run_directory=tmp_path / "job",
    )
    _job, result = published(Workflow(cfg))
    assert result.metrics["positions"] == 2
    assert (Path(result.paths["packed_structures"]) / "design_1.pdb").is_file()
    manifest = json.loads(Path(result.paths["manifest"]).read_text())
    assert [r["key"] for r in manifest["residues"]] == ["A21", "A22B"]
    assert pdb.read_bytes() == original


def test_mmcif_and_fasta(cif, tmp_path, fake):
    path = tmp_path / "variants.fa"
    path.write_text(">example\nA\n")
    cfg = Config(
        input_path=cif,
        operation="score",
        variants=path,
        run_directory=tmp_path / "job",
        registry_path=tmp_path / "jobs.sqlite",
    )
    _, result = published(Workflow(cfg))
    assert Path(result.paths["sequences"]).read_text() == ">input\nG\n>example\nA\n"
    assert "AB:72A" in Path(result.paths["residue_scores"]).read_text()


def test_parent(pdb, tmp_path, fake):
    _, parent = published(
        PrepareWorkflow(
            PrepareConfig(
                input_path=pdb,
                registry_path=tmp_path / "jobs.sqlite",
                run_directory=tmp_path / "prepare",
            )
        )
    )
    path = parent.paths["prepared_package"]
    cfg = Config(
        bundle=path,
        expected_sha256=parent.metrics["package_sha256"],
        operation="score",
        registry_path=tmp_path / "jobs.sqlite",
        run_directory=tmp_path / "score",
    )
    _, result = published(Workflow(cfg))
    assert result.metrics["positions"] == 2


def test_preflight(pdb, tmp_path, fake):
    with pytest.raises(ValueError, match="exactly one"):
        Config(input_path=pdb, bundle=pdb)
    with pytest.raises(ValueError, match="Unknown residue"):
        structure(Config(input_path=pdb, residues=["missing"]), tmp_path)
    cfg = Config(
        input_path=pdb, registry_path=tmp_path / "jobs.sqlite", run_directory=tmp_path / "job"
    )
    workflow = Workflow(cfg)
    job = workflow.prepare_job()
    pdb.write_text("changed")
    assert workflow.run(job).status == JobStatus.FAILED


@pytest.mark.parametrize("text", ["", ">a\nAA\n", "no header", ">a\nA/B", ">a\nA/G\n>a\nG/A"])
def test_invalid_variants(tmp_path, text):
    path = tmp_path / "input.fa"
    path.write_text(text)
    with pytest.raises(ValueError):
        fasta(path, [1, 1])


def test_pack_missing(monkeypatch):
    monkeypatch.delenv("CADDFORGE_LIGANDMPNN_PACK", raising=False)
    with pytest.raises(ValueError, match="CADDFORGE_LIGANDMPNN_PACK"):
        engine.resources()


def test_workbench_preview(tmp_path, pdb, fake):
    # Discovery also imports MD's GUI extension, which requires FastAPI.
    pytest.importorskip("caddforge_gui")
    pytest.importorskip("httpx")
    from caddforge.gui import discover_gui_extensions

    if not any(ext.plugin_id == "structure" for ext in discover_gui_extensions()):
        pytest.skip("Install the Structure distribution for Workbench discovery")
    from caddforge_gui.app import create_app
    from caddforge_gui.config import GuiConfig
    from fastapi.testclient import TestClient

    app = create_app(
        GuiConfig(
            runs_root=tmp_path,
            registry_path=tmp_path / "jobs.sqlite",
            auth_mode="token",
            auth_token="test",
        )
    )
    client = TestClient(app)
    url = "/api/v1/ext/structure/ligandmpnn/"
    assert client.post(url + "preview", json={}).status_code == 401
    client.headers["Authorization"] = "Bearer test"
    assert client.post(url + "preview", json={"path": str(pdb)}).status_code == 422
    response = client.post(
        "/api/v1/gui/uploads", files={"file": ("fragment.pdb", pdb.read_bytes())}
    )
    preview = client.post(url + "preview", json={"path": response.json()["path"]}).json()
    assert preview["residues"][1]["key"] == "A22B"
    assert "_atom_site" in preview["mmcif"]
    assert "HOH" in preview["mmcif"] and "HOH" not in preview["protein"]
    cfg = Config(
        input_path=pdb,
        pack_side_chains=True,
        registry_path=tmp_path / "jobs.sqlite",
        run_directory=tmp_path / "job",
    )
    job, result = published(Workflow(cfg))
    base = url + "results/" + job.id
    assert client.get(base).json()["rows"][0]["sequence"] == "GA"
    assert client.get(base + "?index=0").json()["mmcif"]
    Path(result.paths["scores"]).write_text("changed")
    assert client.get(base).status_code == 422


@pytest.mark.skipif(
    not os.environ.get("CADDFORGE_LIGANDMPNN_SMOKE_PDB"),
    reason="Requires a real verified engine pack and input",
)
def test_real_engine(tmp_path):
    cfg = Config(
        input_path=os.environ["CADDFORGE_LIGANDMPNN_SMOKE_PDB"],
        pack_side_chains=True,
        registry_path=tmp_path / "jobs.sqlite",
        run_directory=tmp_path / "job",
    )
    _, result = published(Workflow(cfg))
    assert result.metrics["packed"] == 1
