"""The engine cache has one canonical key and a read-only input alias."""

import json
from pathlib import Path

import pytest
import yaml
from pydantic import ValidationError
from typer.testing import CliRunner

from caddforge import plugins
from caddforge.cli.main import app


@pytest.mark.parametrize(
    ("tool", "plugin"),
    [
        ("cofoldia", "CofoldiaTool"),
        ("predict", "PredictTool"),
        ("colabfold-search", "ColabFoldSearchTool"),
        ("databases", "DatabasesTool"),
    ],
)
def test_structure_engine_cache_keys_round_trip(
    tool: str, plugin: str, monkeypatch: pytest.MonkeyPatch, tmp_path: Path,
) -> None:
    monkeypatch.setattr(plugins, "_iter_tool_entry_points", list)
    monkeypatch.setenv("CADD_FORGE_DEV_PLUGINS", f"cadd_structure.tool:{plugin}")
    result = CliRunner().invoke(app, ["show-config", "structure", tool])
    assert result.exit_code == 0, result.output
    example = yaml.safe_load(result.output)
    assert example["engine_env_cache_dir"] is None
    assert "environment_cache_dir" not in example

    real_cache = tmp_path / "real"
    real_cache.mkdir()
    exposed_cache = tmp_path / "compute-node"
    exposed_cache.symlink_to(real_cache, target_is_directory=True)
    monkeypatch.setenv("STRUCTURE_TEST_ENGINE_CACHE", str(exposed_cache))
    worker_cache = tmp_path / "worker"
    example["slurm_env_cache_dir"] = str(worker_cache)

    cls = plugins.get_tool("structure", tool).config_cls
    for key in ("engine_env_cache_dir", "environment_cache_dir"):
        payload = {**example}
        payload.pop("engine_env_cache_dir")
        payload[key] = "${STRUCTURE_TEST_ENGINE_CACHE}"
        path = tmp_path / f"{key}.yaml"
        path.write_text(yaml.safe_dump(payload), encoding="utf-8")
        cfg = cls.from_yaml(path)
        assert cls.model_validate_json(json.dumps(payload)).engine_env_cache_dir == exposed_cache
        assert cfg.engine_env_cache_dir == exposed_cache
        assert cfg.slurm_env_cache_dir == worker_cache
        saved = cfg.model_dump(mode="json", by_alias=True)
        assert saved["engine_env_cache_dir"] == str(exposed_cache)
        assert "environment_cache_dir" not in saved
        assert cls.model_validate_json(cfg.model_dump_json()).engine_env_cache_dir == exposed_cache

    with pytest.raises(ValidationError, match="environment_cache_dir"):
        cls.model_validate({**example, "environment_cache_dir": str(exposed_cache)})


def test_worker_scripts_select_installed_distribution():
    from importlib.metadata import distribution

    project = distribution("caddforge-structure").metadata["Name"].replace("-", "_")
    for action in ("build", "refresh"):
        script = Path(__file__).parents[1] / "examples" / "pilot_smoke" / f"{action}_worker_pack.sh"
        assert f"{project}-*.whl" in script.read_text()
