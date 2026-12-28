"""Contacts with symmetry images of deposited atoms. Never edit the chosen assembly."""

from __future__ import annotations

import math
from collections import defaultdict

import gemmi
from caddforge.core.filesystem import file_sha256
from caddforge.core.reporting import report_stage

from .acquisition import decode, read_bytes
from .density import check_fractional_frame
from .formats import mmcif
from .model import Model, _residues, parse_document
from .runtime import ReviewRequired, digest

MAX_PAIRS = 100_000
MAX_SCENE_SITES = 75_000
NOTICE = (
    "Original diffraction coordinates and crystallographic images. All alternate "
    "observations are considered, including partners outside the selection. An image "
    "can belong to a biological assembly or coincide at a special position. These "
    "distances alone cannot establish an interaction or justify a water edit."
)


def _frame(structure, block, radius, *, pdb=None):
    cell = structure.cell
    group = structure.find_spacegroup()
    if not group or not cell.is_crystal() or not math.isfinite(cell.volume) or cell.volume <= 0:
        raise ReviewRequired("A valid deposited crystal cell and space group are required")
    check_fractional_frame(structure, block, pdb=pdb)
    if not cell.is_compatible_with_spacegroup(group):
        raise ReviewRequired("Unit cell is inconsistent with crystal symmetry")
    operations = list(group.operations())
    if len(cell.images) + 1 != len(operations) or any(not op.given for op in structure.ncs):
        raise ReviewRequired("Additional noncrystallographic images require separate review")
    # Gemmi enumerates 27 cells around the fractionally nearest image. Keep
    # the search radius smaller than the distance between parallel cell faces.
    if radius * max(cell.reciprocal().parameters[:3]) >= 1:
        raise ReviewRequired("Use a smaller contact radius for this crystal cell")
    if math.prod(math.ceil(d / max(radius, 4.0)) for d in cell.parameters[:3]) > 4_000_000:
        raise ReviewRequired("Cell exceeds the crystal neighbour grid budget")
    return group, operations


class Packing:
    """Spatial index of all source heavy atoms in one original asymmetric unit."""

    def __init__(self, path, model, radius):
        if model.source_kind != "experimental" or model.metadata["method"] not in {
            "X-RAY DIFFRACTION",
            "NEUTRON DIFFRACTION",
        }:
            raise ReviewRequired("Crystal contacts require deposited X-ray or neutron coordinates")
        if model.metadata["source_record"].get("resource") == "assembly" or any(
            row["code"] == "assembly_parent_required" for row in model.issues
        ):
            raise ReviewRequired("Use the deposited parent for crystal contacts")
        raw = read_bytes(path)
        if digest(raw) != model.source_sha256:
            raise ValueError("Crystal input changed")
        body = decode(raw)
        structure, block, fmt = parse_document(body)
        self.group, self.operations = _frame(
            structure, block, radius, pdb=body if fmt == "pdb" else None
        )
        self.structure = structure
        self.cell = structure.cell
        self.radius = radius
        self.residues = list(_residues(block, model.model_number))
        self.sites = {a.source_id: (r, a) for r in self.residues for a in r.sites}
        if len(self.sites) != sum(len(r.sites) for r in self.residues):
            raise ValueError("Ambiguous atom identity in the asymmetric unit")
        if len(self.sites) * len(self.operations) > 4_000_000:
            raise ReviewRequired("Crystal exceeds the contact image budget")
        # Store indices into our own source rows using Gemmi's low-level add_atom.
        # Deposited IDs can be nonnumeric and atom order can change on import.
        self.index_model = gemmi.Model(1)
        self.search = gemmi.NeighborSearch(self.index_model, self.cell, max(radius, 4.0))
        for i, residue in enumerate(self.residues):
            for j, site in enumerate(residue.sites):
                if site.hydrogen or site.occupancy == 0:
                    continue
                atom = gemmi.Atom()
                atom.pos = gemmi.Position(*site.xyz)
                atom.element = gemmi.Element(site.element)
                self.search.add_atom(atom, 0, i, j)

    def mates(self, site):
        """Resolve Cartesian image distances including multiple cell translations."""
        pos = gemmi.Position(*site.xyz)
        ref = self.cell.fractionalize(pos)
        hits, seen = [], set()
        for mark in self.search.find_atoms(pos, radius=self.radius + 1e-5):
            key = (mark.residue_idx, mark.atom_idx, mark.image_idx)
            if key in seen:
                continue
            seen.add(key)
            residue = self.residues[mark.residue_idx]
            partner = residue.sites[mark.atom_idx]
            f = self.cell.fractionalize(gemmi.Position(*partner.xyz))
            # Apply symmetry once, then enumerate translations with the identity
            # operation on the *unwrapped* site. Keep the original operation
            # index beside each translation, even several cells from the origin.
            op = self.operations[mark.image_idx]
            transformed = gemmi.Fractional(*op.apply_to_xyz(f.tolist()))
            for image in self.cell.find_nearest_pbc_images(ref, self.radius + 1e-8, transformed, 0):
                if (not mark.image_idx and image.same_asu()) or image.dist() > self.radius + 1e-8:
                    continue
                mate = self.search.get_image_transformation(mark.image_idx).apply(f)
                xyz = self.cell.orthogonalize(self.cell.fract_image(image, mate)).tolist()
                if not math.isclose(math.dist(site.xyz, xyz), image.dist(), abs_tol=1e-6):
                    raise ValueError("Inconsistent crystal image transformation")
                hits.append(
                    {
                        "atom": partner.uid,
                        "residue": residue.uid,
                        "component": residue.name,
                        "name": partner.name,
                        "alt": partner.alt,
                        "occupancy": partner.occupancy,
                        "image": str(mark.image_idx + 1) + image.symmetry_code()[1:],
                        "operator": op.triplet(),
                        "shift": list(image.pbc_shift),
                        "xyz": xyz,
                        "distance_angstrom": image.dist(),
                    }
                )
                if len(hits) > MAX_PAIRS:
                    raise ReviewRequired("Too many crystal contacts at one site")
        return sorted(hits, key=lambda x: (x["distance_angstrom"], x["atom"], x["image"]))


def _scene(index, model, contacts, out):
    """Display complete contacting residues with each image tagged as a separate instance."""
    residues = {r.uid: r for r in index.residues}
    originals = {row["residue"] for row in contacts}
    images = {
        (row["partner"]["residue"], row["partner"]["image"]): row["partner"] for row in contacts
    }
    count = sum(len(residues[k].sites) for k in originals)
    count += sum(len(residues[k].sites) for k, _ in images)
    if not count or count > MAX_SCENE_SITES:
        return "no_contacts" if not count else "over_preview_budget"
    copies = [residues[k] for k in sorted(originals)]
    for key, code in sorted(images):
        partner = images[key, code]
        op = gemmi.Op(partner["operator"])
        copy = residues[key].model_copy(deep=True)
        copy.operator = "xtal_" + code
        suffix = "@" + copy.operator
        copy.uid += suffix
        copy.chain += suffix
        for a in copy.sites:
            f = index.cell.fractionalize(gemmi.Position(*a.xyz))
            transformed = op.apply_to_xyz(f.tolist())
            f = gemmi.Fractional(
                *(v + n for v, n in zip(transformed, partner["shift"], strict=True))
            )
            a.xyz = tuple(index.cell.orthogonalize(f).tolist())
            a.uid += suffix
        copies.append(copy)
    context = Model(
        source_sha256=model.source_sha256,
        source_kind=model.source_kind,
        source_format=model.source_format,
        model_number=model.model_number,
        assembly="crystal_context",
        metadata=model.metadata,
        residues=copies,
    )
    doc = gemmi.cif.read_string(mmcif(context))
    block = doc.sole_block()
    block.set_pair("_caddforge_crystal_context.source_sha256", model.source_sha256)
    block.set_pair("_caddforge_crystal_context.purpose", "visualization_only")
    data = doc.as_string().encode()
    if len(data) > 32 * 1024**2:
        return "over_preview_budget"
    out.file("crystal_context", "evidence/crystal_context.cif").write_bytes(data)
    return "available"


def evaluate(path, model, radius, out):
    report_stage("crystal", summary="Checking contacts in the deposited diffraction frame")
    packing = Packing(path, model, radius)
    targets = defaultdict(list)
    for residue in model.residues:
        for a in residue.sites:
            if a.hydrogen or a.origin != "source":
                continue
            original = packing.sites.get(a.source_id)
            if not original or original[1].element != a.element:
                raise ValueError("Unmapped crystal contact target")
            if original[1].occupancy != 0:
                targets[a.source_id].append({"residue": residue.uid, "atom": a.uid})
    contacts = []
    for key, instances in targets.items():
        residue, a = packing.sites[key]
        for hit in packing.mates(a):
            contacts.append(
                {
                    "atom": a.uid,
                    "residue": residue.uid,
                    "component": residue.name,
                    "name": a.name,
                    "alt": a.alt,
                    "occupancy": a.occupancy,
                    "xyz": a.xyz,
                    "selected": instances,
                    "own_image": a.uid == hit["atom"],
                    "partner": hit,
                }
            )
            if len(contacts) > MAX_PAIRS:
                raise ReviewRequired(
                    "Too many crystal contacts. Use a smaller radius or selection."
                )
    summary = {
        "version": 1,
        "source_sha256": model.source_sha256,
        "model_number": model.model_number,
        "assembly": model.assembly,
        "frame": "deposited",
        "method": model.metadata["method"],
        "space_group": packing.group.xhm(),
        "cell": list(packing.cell.parameters),
        "gemmi": gemmi.__version__,
        "radius_angstrom": radius,
        "notice": NOTICE,
        "targets": len(targets),
        "directed_contacts": len(contacts),
        "own_images": sum(row["own_image"] for row in contacts),
        "scene": _scene(packing, model, contacts, out),
    }
    out.json(
        "crystal_contacts", "evidence/crystal_contacts.json", {**summary, "contacts": contacts}
    )
    out.metrics["crystal_contacts"] = len(contacts)
    return {**summary, "report_sha256": file_sha256(out.paths["crystal_contacts"])}


def display(views, paths):
    """Keep the lattice view separate from all preparation and assembly views."""
    from .package import read_json

    data = read_json(paths["crystal_contacts"])
    baseline = views.structures
    views.structures = []
    if "crystal_context" in paths:
        views.scene(paths["crystal_context"], "Crystal packing at deposited coordinates")
    views.table(
        "crystal_contacts",
        (
            "selected_residues",
            "selected_atoms",
            "deposited_residue",
            "atom",
            "alt",
            "occupancy",
            "mate_residue",
            "mate_atom",
            "mate_alt",
            "mate_occupancy",
            "image",
            "operator",
            "cell_shift",
            "distance_angstrom",
            "own_image",
        ),
        (
            (
                ", ".join(x["residue"] for x in row["selected"]),
                ", ".join(x["atom"] for x in row["selected"]),
                row["component"] + " " + row["residue"],
                row["name"],
                row["alt"],
                row["occupancy"],
                p["component"] + " " + p["residue"],
                p["name"] + " " + p["atom"],
                p["alt"],
                p["occupancy"],
                p["image"],
                p["operator"],
                ", ".join(map(str, p["shift"])),
                p["distance_angstrom"],
                "Review" if row["own_image"] else "",
            )
            for row in data["contacts"]
            for p in [row["partner"]]
        ),
        numeric=("occupancy", "mate_occupancy", "distance_angstrom"),
        label="Crystal contacts",
        warning=NOTICE,
    )
    views.structures = baseline
