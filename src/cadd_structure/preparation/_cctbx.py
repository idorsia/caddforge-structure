"""Isolated validation process. This module deliberately has no CADDForge dependencies.

Some binary builds of Boost.Python fail during import after other scientific
extensions. Start this file with the configured environment's Python in
isolated mode so that the host worker always retains control of publication.
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import sys
from pathlib import Path


def _digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _references():
    """Pin installed rotamer tables, including the local generated CCTBX cache."""
    from mmtbx.monomer_library import server
    from mmtbx.rotamer import rotamer_eval

    monomers = server.find_mon_lib_file(relative_path_components=["list", "mon_lib_list.cif"])
    folder = rotamer_eval.find_rotarama_data_dir(optional=True)
    if not monomers or not folder:
        raise FileNotFoundError(
            "Install a trusted CCP4 monomer library and locally rebuilt Top8000 rotamer cache"
        )
    pinned = {"mon_lib_list.cif": _digest(Path(monomers))}
    for name in sorted(set(rotamer_eval.aminoAcids.values())):
        for extension in ("data", "pickle"):
            item = Path(folder) / f"rota8000-{name}.{extension}"
            if not item.is_file():
                raise FileNotFoundError(f"Missing trusted CCTBX rotamer data: {item.name}")
            pinned[item.name] = _digest(item)
    return pinned


def _run(name, hierarchy):
    from mmtbx.validation import cbetadev, omegalyze, ramalyze, rotalyze

    engines = {
        "ramachandran": ramalyze.ramalyze,
        "rotamers": rotalyze.rotalyze,
        "cb_deviation": cbetadev.cbetadev,
        "peptide_omega": omegalyze.omegalyze,
    }
    kwargs = {"nontrans_only": False} if name == "peptide_omega" else {"outliers_only": False}
    if name == "rotamers":
        kwargs.update(data_version="8000", quiet=True)
    result = engines[name](pdb_hierarchy=hierarchy, **kwargs)
    return [json.loads(row.as_JSON()) for row in result.results]


def main():
    if sys.platform != "win32":
        import resource

        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    data = Path("input.pdb").read_bytes()
    report = {"sha256": hashlib.sha256(data).hexdigest(), "results": {}}
    try:
        report["version"] = importlib.metadata.version("cctbx-base")
        from iotbx import pdb
        from libtbx.utils import Sorry
        from mmtbx.monomer_library.server import MonomerLibraryServerError
    except (ImportError, OSError) as exc:
        report["unavailable"] = (
            f"Install the compatible validation extra or configure a CCTBX interpreter. {exc}"
        )
    else:
        for check in sys.argv[1:]:
            try:
                if check == "rotamers":
                    report["rotamer_reference_sha256"] = _references()
                hierarchy = pdb.input(
                    source_info="prepared protein", lines=data.decode("ascii").splitlines()
                ).construct_hierarchy()
                report["results"][check] = {"rows": _run(check, hierarchy)}
            except (FileNotFoundError, ImportError, Sorry, MonomerLibraryServerError) as exc:
                report["results"][check] = {"unavailable": str(exc)}
    Path("results.json").write_text(json.dumps(report, allow_nan=False), encoding="utf-8")


if __name__ == "__main__":
    main()
