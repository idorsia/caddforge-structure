"""Trusted, isolated CLI bridge for optional hydrogen and contact engines.

Run only with -I, in a private working directory. This file has no imports
from the plugin or from CADDForge. No paths or PHIL options come from a job.
"""

import hashlib
import importlib.metadata
import json
import re
import runpy
import sys
from pathlib import Path

MODULES = {
    "probe2": "mmtbx.command_line.probe2",
    "reduce2": "mmtbx.command_line.reduce2",
    "pdb2pqr": "pdb2pqr",
}


def _hash(data):
    return hashlib.sha256(data).hexdigest()


def _restraints(data):
    """Fingerprint available dictionary candidates. The CLI controls resolution."""
    from mmtbx.monomer_library import server

    names = {
        line[17:20].strip()
        for line in data.decode("ascii").splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    }
    index = [
        "list/mon_lib_list.cif",
        "list/geostd_list.cif",
        "ener_lib.cif",
        "geostd_ener_lib.cif",
    ]
    for code in sorted(names):
        if not re.fullmatch("[A-Z0-9][A-Z0-9_+-]{0,2}", code):
            raise ValueError("Unrecognized component identifier for restraint lookup")
        index.extend([f"{code[0].lower()}/{prefix}{code}.cif" for prefix in ("data_", "")])
    results = {}
    for key in index:
        path = server.find_mon_lib_file(relative_path_components=key.split("/"))
        results[key] = _hash(Path(path).read_bytes()) if path else None
    return results


def _describe(engine, data):
    result = {"input_sha256": _hash(data), "engine": engine}
    if engine == "pdb2pqr":
        dist = importlib.metadata.distribution("pdb2pqr")
        result["version"] = dist.version
        result["data_sha256"] = {
            f.name: _hash(f.read_binary())
            for f in dist.files or ()
            if f.parent.as_posix() == "pdb2pqr/dat"
        }
        if "HYDROGENS.xml" not in result["data_sha256"]:
            raise FileNotFoundError("Missing PDB2PQR hydrogen topology data")
    else:
        result["cctbx_base"] = importlib.metadata.version("cctbx-base")
        from mmtbx.programs import probe2, reduce2

        result["version"] = (probe2 if engine == "probe2" else reduce2).version
        result["restraint_candidates_sha256"] = _restraints(data)
    return result


def main():
    if sys.platform != "win32":
        import resource

        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    engine = sys.argv.pop(1)
    data = Path("input.pdb").read_bytes()
    expected = _describe(engine, data)
    runpy.run_module(MODULES[engine], run_name="__main__", alter_sys=True)
    if _describe(engine, Path("input.pdb").read_bytes()) != expected:
        raise RuntimeError("Analysis inputs or installed data changed during the run")
    Path("engine.json").write_text(json.dumps(expected), encoding="utf-8")


if __name__ == "__main__":
    main()
