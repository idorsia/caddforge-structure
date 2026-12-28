"""Test the installed wheel using an isolated copy of the selected test fixtures."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib


def main() -> None:
    """Keep checkout sources off the import path while preserving relative fixtures."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core-source", type=Path, help="Core source for the bundle ownership test")
    parser.add_argument("--lightweight", action="store_true", help="Check the base installation before extras")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    project = tomllib.loads((root / "pyproject.toml").read_text())["project"]
    profile = json.loads((root / "scripts/ci_tests.json").read_text())
    env = dict(os.environ, MPLBACKEND="Agg", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    env.pop("PYTHONPATH", None)
    env.pop("CADD_FORGE_DEV_PLUGINS", None)
    selection = profile["lightweight_tests" if args.lightweight else "tests"]
    env["CADD_STRUCTURE_INSTALL_PROFILE"] = "lightweight" if args.lightweight else "cofoldia"
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env.get("PATH", "")
    with TemporaryDirectory(prefix="caddforge-wheel-tests-") as directory:
        workspace = Path(directory)
        source = workspace / root.name
        shutil.copytree(root, source, ignore=shutil.ignore_patterns(
            ".git", ".venv", "src", "site", "dist", "build", "__pycache__",
            ".pytest_cache", ".hypothesis", ".ruff_cache", "node_modules", "runs",
        ))
        if project["name"] == "caddforge":
            if args.core_source is None:
                raise ValueError("Bundle CI requires --core-source; migration must not be skipped")
            core = workspace / "caddforge-core"
            shutil.copytree(args.core_source, core, ignore=shutil.ignore_patterns(
                ".git", ".venv", "dist", "build", "__pycache__", ".pytest_cache",
            ))
            version = next(item.split("==")[1] for item in project["dependencies"]
                           if item.startswith("caddforge-core=="))
            build_env = dict(env, SETUPTOOLS_SCM_PRETEND_VERSION=version)
            output = workspace / "core-wheel"
            subprocess.run([sys.executable, "-m", "build", "--wheel", "--no-isolation",
                            "--outdir", str(output), str(core)], env=build_env, check=True)
            wheel, = output.glob("*.whl")
            subprocess.run([sys.executable, "-m", "pip", "--isolated", "install",
                            "--index-url", "https://pypi.org/simple", str(wheel)],
                           env=env, check=True)
        # Verify the wheel's module can only come from the installed environment.
        modules = profile.get("modules", [])
        code = """
import importlib.util
import sys
from pathlib import Path

prefix = Path(sys.prefix).resolve()
for name in sys.argv[1:]:
    spec = importlib.util.find_spec(name)
    if spec is None or not spec.origin or not Path(spec.origin).resolve().is_relative_to(prefix):
        raise ImportError(f"{name} must load from {prefix}, got {spec}")
"""
        subprocess.run([sys.executable, "-c", code, *modules], cwd=source, env=env, check=True)
        if project["name"] == "caddforge-docs":
            docs_check = (
                "from caddforge_docs.server import site_directory; "
                "site = site_directory(); "
                "assert (site / 'search/search_index.json').is_file()"
            )
            subprocess.run([sys.executable, "-c", docs_check], cwd=source, env=env, check=True)
            subprocess.run(["caddforge", "docs", "--help"], cwd=source, env=env, check=True)
        # Only staged tests enter sys.path. Stable module names also let spawned
        # worker processes import fixtures, and tests can import shared test helpers.
        config = source / "pyproject.toml"
        subprocess.run([sys.executable, "-m", "pytest", "--import-mode=prepend", "-q",
                        "-c", str(config), *selection, *profile.get("options", [])],
                       cwd=source, env=env, check=True)


if __name__ == "__main__":
    main()
