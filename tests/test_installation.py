"""Exercise entry points in installed wheels with and without cofolding packages."""

import os
import subprocess
import sys
from importlib.metadata import PackageNotFoundError, distribution
from importlib.util import find_spec
from pathlib import Path

import pytest
import yaml
from caddforge.plugins import scan_tools

PROFILE = os.environ.get("CADD_STRUCTURE_INSTALL_PROFILE")
STANDARD = {
    "adopt",
    "align",
    "batch-inputs",
    "colabfold-search",
    "databases",
    "derive",
    "ensemble",
    "fetch",
    "handoff",
    "hydrogen-network",
    "import-pose",
    "inspect",
    "ligandmpnn",
    "microstates",
    "model",
    "prepare",
    "search",
    "validate",
    "water-conservation",
}
OPTIONAL = {"cofoldia", "predict"}
TOOLS = STANDARD | OPTIONAL


def _package():
    try:
        return distribution("caddforge-structure")
    except PackageNotFoundError:
        if PROFILE:
            raise
        pytest.skip("Install the wheel to verify its registered tools")


def test_single_distribution_and_gui_resources():
    dist = _package()
    entries = dist.entry_points.select(group="caddforge.tools")
    assert len(entries) == len(TOOLS)
    assert {x.name for x in entries} == {"structure-" + name for name in TOOLS}
    tools, diagnostics = scan_tools()
    assert not [d for d in diagnostics if d.provider.distribution == dist.name]
    assert {name for name in tools if name.startswith("structure/")} == {
        "structure/" + name for name in TOOLS
    }
    (extension,) = dist.entry_points.select(group="caddforge.gui_extensions")
    gui = extension.load()()
    from cadd_structure._optional import NeedsCofoldia

    available = STANDARD | {
        name for name in OPTIONAL if tools["structure/" + name].tool.config_cls is not NeedsCofoldia
    }
    assert {item.tool_id for item in gui.tools} == {"structure/" + name for name in available}
    assert (Path(gui.frontend_dir) / "workbench.js").is_file()
    if PROFILE:
        assert Path(gui.frontend_dir).is_relative_to(Path(sys.prefix))
    assert (
        tools["structure/databases"].tool.config_cls.__module__ == "cadd_structure.databases.config"
    )


def test_base_installs_no_engines_and_reports_missing_extras_before_submission(tmp_path):
    if PROFILE != "lightweight":
        pytest.skip("Requires the isolated lightweight installation")
    for package in (
        "numpy",
        "rdkit",
        "torch",
        "openmm",
        "pdbfixer",
        "cadd_md",
        "cadd_docking",
        "caddforge_gui",
        "posebusters",
        "propka",
        "scipy",
        "fastapi",
    ):
        assert find_spec(package) is None, package
    tools, diagnostics = scan_tools()
    assert not diagnostics
    for name in OPTIONAL:
        spec = tools["structure/" + name].tool
        assert (
            "caddforge-structure[cofoldia]"
            in spec.config_cls.example_dict()["installation_required"]
        )
        with pytest.raises(ValueError, match=r"caddforge-structure\[cofoldia\]"):
            spec.config_cls.model_validate({"run_directory": tmp_path / name})
        assert not (tmp_path / name).exists()
    shown = subprocess.run(
        ["caddforge", "show-config", "structure", "prepare"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "water_decisions" in yaml.safe_load(shown.stdout)
    assert "Tool discovery:" not in shown.stderr


def test_cofoldia_installs_the_real_providers():
    if PROFILE != "cofoldia":
        pytest.skip("Requires the isolated Cofoldia installation")
    from cadd_structure import PredictTool
    from cadd_structure.cofoldia import CofoldiaConfig, CofoldiaWorkflow
    from cadd_structure.predict import PredictConfig, PredictWorkflow

    tools, diagnostics = scan_tools()
    assert not diagnostics
    cofoldia, prediction = (tools["structure/" + name].tool for name in ("cofoldia", "predict"))
    assert (cofoldia.config_cls, cofoldia.workflow_cls) == (CofoldiaConfig, CofoldiaWorkflow)
    assert cofoldia.plugin.resume_spec is not None
    assert isinstance(prediction.plugin, PredictTool)
    assert (prediction.config_cls, prediction.workflow_cls) == (PredictConfig, PredictWorkflow)
