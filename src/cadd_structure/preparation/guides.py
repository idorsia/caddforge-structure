"""A reviewed AlphaFold DB monomer can propose one internal backbone.

Fit to both observed flanks in the deposited frame. Never replace an
observation or interpret the prediction as experimental evidence.
"""

from __future__ import annotations

import math

import gemmi
from caddforge.core.filesystem import copy_verified, file_sha256

from . import prediction
from .alignment import superpose
from .config import GUIDE_INPUTS
from .model import load_model
from .package import read_json
from .runtime import ReviewRequired, canonical_json, digest

_FIT_ATOMS = ("N", "CA", "C")
_BACKBONE = (*_FIT_ATOMS, "O")
_FILENAMES = {
    "guide_source": "guide.cif",
    "guide_record": "source.json",
    "guide_metadata": "prediction.json",
    "guide_pae": "pae.json",
}
_NOTICE = (
    "Original AlphaFold DB confidence and directed errors describe the donor only. "
    "The predicted backbone is a search seed. Neither confidence nor PAE is transferred "
    "to a rebuilt residue. Training or structural template overlap may be unknown."
)


def _load(config, out):
    paths = {}
    for name, role in GUIDE_INPUTS.items():
        dest = out.file(role, "guide/" + _FILENAMES[role])
        copy_verified(getattr(config, name), dest)
        paths[role] = dest
    record = read_json(paths["guide_record"])
    if record.get("origin") != "alphafold" or "pae" not in record:
        raise ReviewRequired("Supply one verified AlphaFold DB monomer with its directional PAE")
    guide = load_model(
        paths["guide_source"], "predicted", None, record["sha256"], paths["guide_record"]
    )
    prediction.attach(
        guide,
        {"prediction_metadata_path": paths["guide_metadata"], "pae_path": paths["guide_pae"]},
        paths["guide_source"],
    )
    if guide.issues or any(
        r.kind != "protein" or r.alternatives or r.source_plddt is None for r in guide.residues
    ):
        raise ReviewRequired(
            "The guide must be a resolved protein monomer with complete confidence"
        )
    provenance = {k: file_sha256(path) for k, path in paths.items()}
    return guide, read_json(paths["guide_pae"])[0]["predicted_aligned_error"], provenance


def _match(guide, plan, settings):
    seq = plan["target"]
    first = settings.first_label_seq
    offset = first - 1
    label = {int(r.label_seq): r for r in guide.residues}
    if set(label) != set(range(1, len(guide.residues) + 1)):
        raise ReviewRequired("The prediction requires contiguous, unique label sequence positions")
    mapped = {}
    for i, letter in enumerate(seq, 1):
        residue = label.get(i + offset)
        if residue is None or gemmi.find_tabulated_residue(residue.name).one_letter_code != letter:
            raise ReviewRequired(
                f"Guide and complete template sequence disagree at target column {i}"
            )
        mapped[i] = residue
    interior = plan["emit"]
    left = range(interior[0] - settings.flank_length, interior[0])
    right = range(interior[-1] + 1, interior[-1] + 1 + settings.flank_length)
    flanks = [*left, *right]
    if (
        min(flanks) < 1
        or max(flanks) > len(seq)
        or any(plan["template_residue_by_column"][i - 1] is None for i in flanks)
    ):
        raise ReviewRequired("Use complete observed flanks on both sides of the requested gap")
    return mapped, flanks


def _point(residue, name):
    site = residue.by_name.get(name)
    if not site or site.occupancy == 0 or site.origin != "source" or site.element != name[0]:
        raise ReviewRequired(f"Missing or unreliable guide or flank site {residue.uid} {name}")
    return site.xyz


def bind(config, parent, plan, request, out):
    guide, pae, files = _load(config, out)
    mapped, flanks = _match(guide, plan, config.guide)
    by_id = parent.by_id
    anchors = {i: by_id[plan["template_residue_by_column"][i - 1]] for i in flanks}

    def points(chain):
        return [_point(chain[i], name) for i in flanks for name in _FIT_ATOMS]

    transform = superpose(guide, points(mapped), points(anchors))
    columns = sorted([*flanks, *plan["emit"]])
    positions = [int(mapped[i].label_seq) for i in columns]
    confidence = []
    for i in columns:
        r = mapped[i]
        row = {
            "target_position": i,
            "prediction_label_seq": int(r.label_seq),
            "residue": r.uid,
            "component": r.name,
            "source_plddt": r.source_plddt,
            "template_residue": anchors[i].uid if i in anchors else None,
        }
        if i in anchors:
            row["fit_rmsd_angstrom"] = math.sqrt(
                math.fsum(math.dist(_point(r, a), _point(anchors[i], a)) ** 2 for a in _FIT_ATOMS)
                / len(_FIT_ATOMS)
            )
        confidence.append(row)
    source = guide.metadata["prediction"]
    start, stop = plan["emit"][0] - 1, plan["emit"][-1] + 1
    donor = {
        "entry": source["model_entity"],
        "origin": "alphafold",
        "version": source["model_version"],
        "first_label_seq": int(mapped[start].label_seq),
        "last_label_seq": int(mapped[stop].label_seq),
    }
    backbone = [
        {name: list(_point(mapped[i], name)) for name in _BACKBONE} for i in range(start, stop + 1)
    ]
    request["guide"] = {"backbone": backbone, "donor": donor}
    # This arm never queries a fragment library. There is exactly one proposal.
    request.update(budget=1, exclude=[])
    plan.update(projection_sha256=digest(canonical_json(request)), excluded_donors=[])
    plan["guide"] = {
        "source": source,
        "donor": donor,
        "files": files,
        "scope": _NOTICE,
        "alignment": "Exact sequence from first target column, including unobserved internal segments",
        "fit_atoms": list(_FIT_ATOMS),
        "rigid_fit": transform,
        "positions": confidence,
        "pae_label_seq_order": positions,
        "pae_angstrom": [[pae[i - 1][j - 1] for j in positions] for i in positions],
        "initial_backbone": backbone,
    }


def displacement(plan, built, proposal):
    """Compare before and after closure with no second superposition."""
    source = plan["guide"]
    if proposal.get("donor") != source["donor"]:
        raise ValueError("The closed fragment does not match the reviewed guide")
    distances = []
    for i, row in zip(plan["emit"], source["initial_backbone"][1:-1], strict=True):
        sites = {site.name: site for site in built[i]}
        distances.extend(math.dist(row[key], sites[key].xyz) for key in _BACKBONE)
    return {
        "backbone_sites": len(distances),
        "rmsd_angstrom": math.sqrt(math.fsum(d * d for d in distances) / len(distances)),
        "maximum_angstrom": max(distances),
    }
