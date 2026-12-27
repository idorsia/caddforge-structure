"""Check the small CCTBX pilot data subset or explicitly stage it in an empty location.

Review the reference sources and terms in docs/validation.md before fetching.
Only plain CIF and grid files are accepted. Never download Python pickle caches.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

from cadd_structure.preparation.acquisition import download, endpoint, read_bytes
from cadd_structure.preparation.config import FetchConfig
from cadd_structure.preparation.package import read_json
from cadd_structure.preparation.runtime import digest

PINS = read_json(Path(__file__).with_suffix(".json"))
LIMIT = 32 * 1024**2


def source(name):
    loc = Path(name)
    if loc.is_absolute() or ".." in loc.parts or loc.suffix not in {".cif", ".data"}:
        raise ValueError(f"Invalid reference path {name}")
    category, subpath = name.split("/", 1)
    if category == "chemical_components":
        return endpoint(FetchConfig(identifier=loc.stem.removeprefix("data_"), resource="ccd"))
    owner, revision = {
        "geostd": ("phenix-project/geostd", "geostd"),
        "mon_lib": ("MonomerLibrary/monomers", "monomers"),
        "rotarama_data": ("rlabduke/reference_data", "Top8000"),
    }[category]
    if category == "rotarama_data":
        series = "rotamer" if loc.name.startswith("rota") else "ramachandran"
        subpath = f"Top8000/Top8000_{series}_pct_contour_grids/{loc.name}"
    return f"https://raw.githubusercontent.com/{owner}/{PINS['sources'][revision]}/{subpath}"


def check(root, *, fetch=False):
    def one(name):
        url = source(name)
        path = root / name
        if not path.resolve().is_relative_to(root.resolve()):
            raise ValueError(f"Reference escapes its directory: {name}")
        raw = download(url, LIMIT)[0] if fetch else read_bytes(path, LIMIT)
        if digest(raw) != PINS["files"][name]:
            raise ValueError(f"Pilot reference differs from the recorded version: {name}")
        if fetch:
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as handle:
                handle.write(raw)

    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(one, PINS["files"]))


def stage(root):
    if root.exists() or root.is_symlink():
        raise ValueError("Fetch only to a new chem_data directory")
    with TemporaryDirectory(dir=root.parent) as work:
        pending = Path(work) / "chem_data"
        check(pending, fetch=True)
        check(pending)
        if root.exists() or root.is_symlink():
            raise ValueError("Another process installed the reference data")
        pending.rename(root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chem_data", type=Path)
    parser.add_argument(
        "--fetch", action="store_true", help="Fetch pins online into a new directory"
    )
    args = parser.parse_args()
    if args.fetch:
        stage(args.chem_data)
    else:
        check(args.chem_data)
    print(
        f"Verified {len(PINS['files'])} data files. The installed Python and generated cache need independent verification."
    )
