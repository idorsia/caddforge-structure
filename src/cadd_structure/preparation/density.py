"""Independent review of phased wwPDB validation maps at source positions.

Use Gemmi for symmetry, Fourier transformation and interpolation. These
observations describe coordinates in the deposited crystal frame, without
conferring experimental support on an edited or reconstructed atom.
"""

from __future__ import annotations

import math

import gemmi
from caddforge.core.filesystem import file_sha256

from .config import accession
from .runtime import ReviewRequired, digest

LABELS = {
    "map_2fo_fc": ("pdbx_FWT", "pdbx_PHWT"),
    "map_fo_fc": ("pdbx_DELFWT", "pdbx_DELPHWT"),
}
SAMPLE_RATE = 4.0
MAX_POINTS = 64 * 1024**2
MAX_REFLECTIONS = 1_000_000
NOTICE = (
    "Model-phased X-ray validation maps sampled at original coordinates. "
    "Values in map RMS units are descriptive. The coefficients do not identify an exact "
    "coordinate revision. No classification, deletion or validation threshold is applied."
)


def _finite(text):
    value = gemmi.cif.as_number(text)
    if not math.isfinite(value):
        raise ValueError("Non-finite or invalid map coefficient")
    return value


def coefficients(body, kind):
    # Bound both input and planned transform before invoking the native FFT.
    doc = gemmi.cif.read_string(body)
    block = doc.sole_block()
    code = accession(gemmi.cif.as_string(block.find_value("_entry.id") or ""))
    for tag in ("_cell.entry_id", "_symmetry.entry_id"):
        token = block.find_value(tag)
        if token and accession(gemmi.cif.as_string(token)) != code:
            raise ValueError("Inconsistent entry identifiers within coefficient file")
    f, phi = LABELS[kind]
    table = block.find("_refln.", ["index_h", "index_k", "index_l", f, phi])
    if not len(table) or len(table) > MAX_REFLECTIONS:
        raise ValueError(
            f"Expected 1 to {MAX_REFLECTIONS} merged {kind} reflections with {f} and {phi}"
        )
    if any(
        not block.find_value("_cell." + label)
        for label in (
            "length_a",
            "length_b",
            "length_c",
            "angle_alpha",
            "angle_beta",
            "angle_gamma",
        )
    ):
        raise ValueError("Map coefficients require an explicit unit cell")
    # as_refln_blocks transfers the CIF block into Gemmi's reflection object.
    refs = gemmi.as_refln_blocks(doc)
    if len(refs) != 1:
        raise ValueError("Expected one reflection dataset")
    rb = refs[0]
    cell, sg = rb.cell, rb.spacegroup
    if not sg or not cell.is_crystal() or not math.isfinite(cell.volume) or cell.volume <= 0:
        raise ValueError("Missing or invalid crystal frame")
    if not cell.is_compatible_with_spacegroup(sg):
        raise ValueError("Crystal cell is inconsistent with map symmetry")
    table = rb.block.find("_refln.", ["index_h", "index_k", "index_l", f, phi])
    asu = gemmi.ReciprocalAsu(sg)
    unique = set()
    missing = 0
    shortest = math.inf
    for row in table:
        hkl = tuple(int(row[i]) for i in range(3))
        if not any(hkl) or max(map(abs, hkl)) > 4096 or not asu.is_in(hkl):
            raise ValueError(f"Invalid or non-unique reciprocal ASU index {hkl}")
        if hkl in unique:
            raise ValueError(f"Duplicate reflection {hkl}")
        unique.add(hkl)
        d = cell.calculate_d(hkl)
        if not math.isfinite(d) or d <= 0:
            raise ValueError("Invalid reflection spacing")
        shortest = min(shortest, d)
        absent = [row[i] in {"?", "."} for i in (3, 4)]
        if any(absent):
            if not all(absent):
                raise ValueError(f"Incomplete amplitude and phase pair at {hkl}")
            missing += 1
            continue
        amp, angle = _finite(row[3]), _finite(row[4])
        if not 0 <= amp <= 1e20 or abs(angle) > 1e6:
            raise ValueError(f"Unsupported amplitude or phase at {hkl}")
    if missing == len(unique):
        raise ValueError("No complete amplitude and phase pairs")
    if max(cell.parameters[:3]) * SAMPLE_RATE / shortest > 8192:
        raise ValueError("Unsupported grid dimension")
    return rb, {
        "entry": code,
        "kind": kind,
        "columns": [f, phi],
        "phase_units": "degrees",
        "cell": list(cell.parameters),
        "space_group": sg.xhm(),
        "hall": sg.hall,
        "reflections": len(unique),
        "missing_pairs": missing,
        "complete_pairs": len(unique) - missing,
        "minimum_indexed_spacing_angstrom": round(shortest, 6),
    }


def _frame(source):
    from .acquisition import decode, read_bytes
    from .model import parse_document

    data = read_bytes(source)
    body = decode(data)
    st, block, fmt = parse_document(body)
    if len(st) != 1 or not st.cell.is_crystal() or not st.find_spacegroup():
        raise ReviewRequired(
            "Density review requires one deposited model with a crystal cell and space group"
        )
    method = dict(st.info).get("_exptl.method", "").upper()
    if method != "X-RAY DIFFRACTION":
        raise ReviewRequired("Validation maps are supported for deposited X-ray data only")
    check_fractional_frame(st, block, pdb=body if fmt == "pdb" else None)
    return st.cell, st.find_spacegroup(), digest(data)


def check_fractional_frame(st, block, *, pdb=None):
    """Only compare crystal images or maps in a verified conventional frame."""
    if st.cell.explicit_matrices:
        raise ReviewRequired("Nonstandard crystallographic frames require an explicit transform")
    # A partial SCALE declaration can be ignored by a coordinate reader. Check
    # the explicit fractionalisation matrix independently at deposited precision.
    transform = block.get_mmcif_category("_atom_sites.")
    if pdb is not None:
        rows = [s for s in pdb.splitlines() if s.startswith(b"SCALE")]
        if rows:
            if sorted(s[:6] for s in rows) != [b"SCALE1", b"SCALE2", b"SCALE3"]:
                raise ReviewRequired("Incomplete or duplicate PDB SCALE records")
            for i, row in enumerate(sorted(rows), 1):
                for j in range(1, 4):
                    field = row[j * 10 : (j + 1) * 10]
                    transform[f"fract_transf_matrix[{i}][{j}]"] = [field.decode("ascii").strip()]
                transform[f"fract_transf_vector[{i}]"] = [row[45:55].decode("ascii").strip()]
    if any(k.startswith("fract_transf_") for k in transform):
        matrix = gemmi.UnitCell(*st.cell.parameters).frac.mat.tolist()
        expected = {
            f"fract_transf_matrix[{i + 1}][{j + 1}]": matrix[i][j]
            for i in range(3)
            for j in range(3)
        }
        expected.update({f"fract_transf_vector[{i + 1}]": 0 for i in range(3)})
        for k, value in expected.items():
            observed = transform.get(k, [])
            if (
                len(observed) != 1
                or not observed[0]
                or not math.isclose(_finite(observed[0]), value, rel_tol=0, abs_tol=1e-6)
            ):
                raise ReviewRequired(
                    f"Incomplete or nonstandard fractional transform at {k}. "
                    f"Observed {observed[:1]}, expected {value:.9g} within 1e-6."
                )


def _transform(data, kind, frame):
    from .acquisition import decode

    rb, info = coefficients(decode(data), kind)
    cell, sg, _ = frame
    if sg.hall != rb.spacegroup.hall or not all(
        math.isclose(a, b, rel_tol=0, abs_tol=1e-5)
        for a, b in zip(cell.parameters, rb.cell.parameters, strict=True)
    ):
        raise ReviewRequired(
            "Map and coordinates have different crystal cells or space-group settings"
        )
    size = rb.get_size_for_hkl(sample_rate=SAMPLE_RATE)
    if min(size) < 1 or math.prod(size) > MAX_POINTS:
        raise ReviewRequired(f"Full-cell FFT grid {size} exceeds the supported capacity")
    grid = rb.transform_f_phi_to_map(*LABELS[kind], exact_size=size)
    ccp4 = gemmi.Ccp4Map()
    ccp4.grid = grid
    ccp4.update_ccp4_header(mode=2, update_stats=True)
    minimum, maximum, mean, rms = [ccp4.header_float(i) for i in (20, 21, 22, 55)]
    if not all(map(math.isfinite, (minimum, maximum, mean, rms))) or rms <= 0 or minimum >= maximum:
        raise ValueError("Empty or invalid Fourier map")
    info.update(
        sha256=digest(data),
        sampling_rate=SAMPLE_RATE,
        grid_size=size,
        grid_spacing_angstrom=list(grid.spacing),
        axis_order="XYZ",
        origin_fractional=[0, 0, 0],
        full_cell=True,
        periodic=True,
        interpolation="trilinear",
        mean=mean,
        rms_deviation=rms,
        minimum=minimum,
        maximum=maximum,
    )
    return ccp4, info


def sample(model, source, paths):
    """Run only in the acquisition/selection phase, before modelling or edits."""
    from .acquisition import read_bytes

    if (
        model.source_kind != "experimental"
        or model.assembly != "deposited"
        or any(r.operator for r in model.residues)
        or source is None
    ):
        raise ReviewRequired(
            "Use deposited X-ray coordinates for map review before expanding assemblies"
        )
    frame = _frame(source)
    if frame[2] != model.source_sha256:
        raise ValueError("Density source does not match the reviewed model")
    report = {
        "schema_version": 1,
        "scope": NOTICE,
        "maps": {},
        "by_residue": {},
        "source_sha256": model.source_sha256,
        "model_number": model.model_number,
        "frame": "deposited",
        "operator": "identity",
        "coordinate_revision": "unverified_by_coefficients",
    }
    sites = {}
    for r in model.residues:
        rows = []
        for a in r.sites:
            if a.hydrogen or a.origin != "source":
                continue
            row = {
                "site": a.uid,
                "atom": a.name,
                "component": r.name,
                "altloc": a.alt,
                "xyz": list(a.xyz),
                "occupancy": a.occupancy,
                "status": "sampled"
                if a.occupancy and a.occupancy > 0
                else "unknown_or_zero_occupancy",
            }
            if row["status"] == "sampled":
                sites[a.uid] = row
            rows.append(row)
        if rows:
            report["by_residue"][r.uid] = rows
    report["sampled_sites"] = len(sites)
    for kind, path in paths.items():
        ccp4, info = _transform(read_bytes(path), kind, frame)
        if info["entry"] != accession(model.metadata["entry"]):
            raise ValueError("Map describes a different structure")
        report["maps"][kind] = info
        for row in sites.values():
            value = ccp4.grid.interpolate_value(gemmi.Position(*row["xyz"]))
            if not math.isfinite(value):
                raise ValueError("Invalid density at a source position")
            row[kind] = round((value - info["mean"]) / info["rms_deviation"], 4)
        del ccp4
    return report


def export(bundle, model, out):
    """Publish only the verified, full unit-cell maps in the original frame."""
    from .acquisition import read_bytes

    evidence = model.metadata.get("experimental_evidence", {}).get("density")
    if not evidence:
        raise ReviewRequired(
            "Archive phased validation coefficients before requesting density export"
        )
    frame = _frame(bundle.paths["original"])
    exported = {}
    for kind, expected in evidence["maps"].items():
        ccp4, info = _transform(read_bytes(bundle.paths[kind]), kind, frame)
        if info != expected or evidence["source_sha256"] != frame[2]:
            raise ValueError("Fourier map differs from the reviewed experiment")
        name = kind.replace("map_", "density_")
        path = out.file(name, f"density/{name}.ccp4")
        ccp4.write_ccp4_map(str(path))
        del ccp4
        saved = gemmi.read_ccp4_map(str(path))
        if (
            not saved.full_cell()
            or saved.grid.axis_order != gemmi.AxisOrder.XYZ
            or list(saved.grid.shape) != info["grid_size"]
            or saved.grid.spacegroup.hall != info["hall"]
        ):
            raise ValueError("Density grid frame changed during CCP4 export")
        for rows in evidence["by_residue"].values():
            for row in rows:
                if kind in row:
                    value = saved.grid.interpolate_value(gemmi.Position(*row["xyz"]))
                    if round((value - info["mean"]) / info["rms_deviation"], 4) != row[kind]:
                        raise ValueError("Density changed during CCP4 export")
        exported[name] = {"map_sha256": file_sha256(path), "coefficients": info}
        del saved
    return {"scope": NOTICE, "frame": "deposited", "maps": exported}
