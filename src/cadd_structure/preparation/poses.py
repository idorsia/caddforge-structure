"""Paired cofold predictions enter the same inspection and preparation path as other sources."""

from __future__ import annotations

import io
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi
from caddforge.core.filesystem import file_sha256
from caddforge.core.reporting import report_stage

from ..manifest import SCHEMA_NAME
from .acquisition import read_bytes
from .config import ChemistryConfig, ImportPoseConfig, PrepareConfig, SourceConfig
from .model import Model, load_model
from .package import parse_json, read_json
from .pose_manifest import MIB, ORIGINS, SCHEMAS, capture
from .runtime import (
    Output,
    ReviewRequired,
    StructureWorkflow,
    canonical_json,
    digest,
    input_digests,
)


def _ligand(model: Model, provenance):
    chains = [name for group in provenance["msa_chains"] for name in group.split(",")]
    if not chains or len(chains) != len(set(chains)):
        raise ValueError("Ambiguous Fold protein chain inventory")
    if len(model.metadata["models"]) != 1 or any(r.alternatives for r in model.residues):
        raise ReviewRequired("A Fold prediction requires one unambiguous coordinate model")
    sequences = {}
    for name in chains:
        residues = [r for r in model.residues if r.auth_chain == name]
        if not residues or any(not r.polymer for r in residues):
            raise ValueError(f"Missing or nonprotein Fold chain {name}")
        sequences[name] = gemmi.one_letter_code([r.name for r in residues]).upper()
    ligands = [r for r in model.residues if r.auth_chain not in sequences]
    if len(ligands) != 1 or ligands[0].kind != "component":
        raise ReviewRequired("Expected one nonpolymer ligand in a separate Fold chain")
    return ligands[0], sequences


def _receptor(complex_model, receptor, ligand):
    def index(model, exclude=None):
        sites = {}
        for residue in model.residues:
            if residue is exclude:
                continue
            for site in residue.sites:
                key = (
                    residue.auth_chain,
                    residue.number,
                    residue.insertion,
                    residue.auth_name,
                    site.auth_name,
                    site.alt,
                    site.element,
                )
                if key in sites:
                    raise ValueError("Ambiguous receptor atom identity")
                sites[key] = site.xyz
        return sites

    expected = index(complex_model, ligand)
    actual = index(receptor)
    if expected.keys() != actual.keys() or any(
        math.dist(xyz, actual[key]) > 0.0009 for key, xyz in expected.items()
    ):
        raise ValueError("Fold receptor and paired complex differ beyond PDB rounding")


def _molecule(text):
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise RuntimeError(
            "Install caddforge-structure[chemistry] to import a Fold ligand"
        ) from exc
    mols = list(Chem.ForwardSDMolSupplier(io.BytesIO(text.encode()), removeHs=False))
    if len(mols) != 1 or mols[0] is None or len(Chem.GetMolFrags(mols[0])) != 1:
        raise ValueError("Expected one connected ligand in the selected Fold SDF")
    return mols[0]


def _chemistry(residue, row, evidence, atom_map):
    """Independently check indexed graph, stereochemistry and cofold heavy-site frame."""
    source = _molecule(evidence["authoritative_sdf"])
    pose = _molecule(evidence["pose_file"])
    from rdkit import Chem

    for key in ("pose_id", "ligand_id", "microstate_id", "engine", "seed", "sample"):
        if not pose.HasProp(key) or pose.GetProp(key) != row[key]:
            raise ValueError(f"Fold ligand record differs from the selected {key}")
    if not pose.GetConformer().Is3D() or any(atom.GetNumImplicitHs() for atom in pose.GetAtoms()):
        raise ReviewRequired("A complete 3D Fold SDF with explicit hydrogens is required")

    def graph(mol):
        heavy = Chem.RemoveHs(mol)
        for i, atom in enumerate(heavy.GetAtoms()):
            if atom.GetAtomicNum() <= 1 or atom.GetNumRadicalElectrons():
                raise ReviewRequired("Unsupported isotope, dummy or radical in Fold ligand")
            atom.SetAtomMapNum(i + 1)
        return Chem.MolToSmiles(heavy, isomericSmiles=True)

    if graph(source) != graph(pose):
        raise ReviewRequired(
            "The Fold SDF changed the indexed authoritative graph, charge or stereo"
        )
    heavy = [a for a in pose.GetAtoms() if a.GetAtomicNum() > 1]
    predicted = {i for i, a in enumerate(residue.sites) if not a.hydrogen}
    if (
        set(atom_map) != {str(i) for i in range(len(heavy))}
        or not all(type(i) is int for i in atom_map.values())
        or set(atom_map.values()) != predicted
        or len(predicted) != len(heavy)
    ):
        raise ValueError("Incomplete or ambiguous Fold heavy atom mapping")
    mapping = {}
    conformer = pose.GetConformer()
    for i, atom in enumerate(heavy):
        site = residue.sites[atom_map[str(i)]]
        distance = math.dist(site.xyz, conformer.GetAtomPosition(atom.GetIdx()))
        if (
            site.element != atom.GetSymbol()
            or not math.isfinite(distance)
            or distance > 0.002
            or site.charge is not None
            and site.charge != atom.GetFormalCharge()
        ):
            raise ValueError(f"Fold ligand does not match the predicted site {site.uid}")
        mapping[site.uid] = atom.GetIdx()
    for atom in pose.GetAtoms():
        if not all(math.isfinite(x) for x in conformer.GetAtomPosition(atom.GetIdx())):
            raise ValueError("Nonfinite Fold SDF geometry")
    for site in residue.sites:
        if site.hydrogen:
            matches = [
                atom.GetIdx()
                for atom in pose.GetAtoms()
                if atom.GetSymbol() == site.element
                and math.dist(site.xyz, conformer.GetAtomPosition(atom.GetIdx())) <= 0.002
            ]
            if len(matches) != 1 or matches[0] in mapping.values():
                raise ReviewRequired(
                    "Fold generated different hydrogens from the complex. Review the two coordinate sets."
                )
            mapping[site.uid] = matches[0]
    return {
        "reference_ligand": residue.uid,
        "ligand_atom_map": mapping,
        "sdf_mode": "same_frame",
        "ligand_sdf_sha256": digest(evidence["pose_file"].encode()),
        "authoritative_record_sha256": digest(evidence["authoritative_sdf"].encode()),
        "smiles": Chem.MolToSmiles(Chem.RemoveHs(pose)),
        "formal_charge": Chem.GetFormalCharge(pose),
    }


def _report(model, data):
    manifest = data["manifest"]
    row = manifest["row"]
    if manifest["files"]["complex_file"] != model.source_sha256:
        raise ValueError("Fold complex does not match the selected prediction")
    parsed = {}
    for key in ("pose_file", "atom_map_file", "qc_file", "native_confidence_file"):
        if digest(data[key].encode()) != manifest["files"][key]:
            raise ValueError(f"Fold evidence digest changed: {key}")
        if key != "pose_file":
            parsed[key] = parse_json(data[key].encode())
    qc = parsed["qc_file"]
    if (
        qc["qc_class"] != row["qc_class"]
        or qc["qc_class"] not in {"repairable", "plausible"}
        or ";".join(qc["flags"]) != row["qc_flags"]
        or (manifest["schema"] == SCHEMA_NAME and qc.get("geometry_qc") != "assessed")
        or qc["execution_error"]
        or parsed["native_confidence_file"]["engine"] != row["engine"]
    ):
        raise ValueError("Fold QC or native confidence differs from the selected prediction")
    ligand, sequences = _ligand(model, data["provenance"])
    mapped = _chemistry(
        ligand, row, data, parsed["atom_map_file"]["authoritative_heavy_atom_to_predicted_atom"]
    )
    return {
        "source": SCHEMAS[manifest["schema"]][1],
        "pose_id": row["pose_id"],
        "ligand_id": row["ligand_id"],
        "microstate_id": row["microstate_id"],
        "engine": row["engine"],
        "engine_version": row["engine_version"],
        "seed": row["seed"],
        "sample": row["sample"],
        "sequences": sequences,
        "ensemble_complete": row["ensemble_complete"] == "1",
        "partial_ensemble_reason": data["partial_ensemble_reason"],
        "cofoldia_selected": data["campaign"] is not None,
        "coordinates": "original_prediction",
        "qc": qc,
        "native_confidence": parsed["native_confidence_file"]["native"],
        "chemistry": parsed["atom_map_file"]["chemistry"],
        **mapped,
        "scope": "Original cofold hypothesis only. Native scores and Fold QC do not establish preparation or simulation readiness.",
    }


def _binds_pose(config):
    return isinstance(config, PrepareConfig) or (
        isinstance(config, ChemistryConfig) and (config.ligand_sdf or config.ccd_path)
    )


def resolve(config: SourceConfig):
    """Make the committed reference and map explicit in the saved plan."""
    if not config.source_record:
        return config
    source = read_json(config.source_record)
    if source.get("origin") not in ORIGINS:
        return config
    updates = {}
    if not config.selection.reference_ligand:
        updates["selection"] = config.selection.model_copy(
            update={"reference_ligand": source["pose"]["reference_ligand"]}
        )
    if _binds_pose(config) and not config.ligand_atom_map:
        updates["ligand_atom_map"] = source["pose"]["ligand_atom_map"]
    return config.model_copy(update=updates)


def interpret(model: Model):
    """Interpret Fold fields identically for inspection, replay and source comparisons."""
    source = model.metadata["source_record"]
    if source.get("origin") not in ORIGINS:
        return
    if model.source_kind != "predicted":
        raise ReviewRequired("Use source_kind: predicted for a Fold hypothesis")
    content = {key: value for key, value in source.items() if key != "record_sha256"}
    if source.get("schema_version") != 1 or digest(canonical_json(content)) != source.get(
        "record_sha256"
    ):
        raise ValueError("Fold source record changed after import")
    report = _report(model, source["evidence"])
    if report["source"] != source["origin"] or report != source["pose"]:
        raise ValueError("Imported prediction no longer reproduces the Fold mapping")
    # Raw engine B fields remain in the immutable source. Their scientific
    # meaning is engine-dependent, so never report them as experimental ADPs.
    for atom in model.atoms.values():
        atom.b_iso = None
    model.metadata.setdefault("prediction", {}).update(
        database="Structure" if source["origin"] == "structure/predict" else "Fold",
        pose=report,
        scope=report["scope"],
    )


def attach(model: Model, config: SourceConfig):
    """Require the verified Fold pairing on preparation and replay."""
    if model.metadata["source_record"].get("origin") not in ORIGINS:
        return
    report = model.metadata["prediction"]["pose"]
    selection = config.selection
    if (
        selection.assembly not in {None, "deposited"}
        or selection.exclude
        or selection.chains
        and set(selection.chains) != set(report["sequences"])
        or selection.reference_ligand != report["reference_ligand"]
    ):
        raise ReviewRequired(
            f"Keep the paired Fold model and reference ligand {report['reference_ligand']}"
        )
    if _binds_pose(config) and (
        config.sdf_mode != "same_frame"
        or not config.ligand_sdf
        or file_sha256(config.ligand_sdf) != report["ligand_sdf_sha256"]
        or config.ligand_atom_map != report["ligand_atom_map"]
    ):
        raise ReviewRequired(
            "Prepare the paired Fold SDF in same_frame mode with its reviewed ligand atom map"
        )


class ImportPoseWorkflow(StructureWorkflow):
    tool_name = "import-pose"

    def review_submission(self, job):
        directory = job.run_directory / "reviewed-poses" / job.id
        job.metadata["pose_selection_sha256"] = capture(self.config, directory)

    def execute_job(self, job, config: ImportPoseConfig, out: Output):
        self._import(
            config,
            out,
            job.run_directory / "reviewed-poses" / job.id,
            job.metadata["pose_selection_sha256"],
        )

    def execute(self, config: ImportPoseConfig, out: Output):
        with TemporaryDirectory(dir=out.root.parent) as tmp:
            directory = Path(tmp) / "pose"
            self._import(config, out, directory, capture(config, directory))

    @staticmethod
    def _import(config, out, directory, expected):
        report_stage(
            "prediction",
            summary="Verifying the original Fold complex, receptor and ligand microstate",
        )
        payload = read_bytes(directory / "selection.json", 14 * MIB)
        if digest(payload) != expected:
            raise ValueError("Fold pose selection changed after review")
        data = parse_json(payload)
        files = data["manifest"]["files"]
        hashes = input_digests(config)
        if (
            hashes["manifest_path"] != data["manifest"]["sha256"]
            or hashes.get("hypotheses_path") != (data["campaign"] or {}).get("sha256")
            or data["manifest"]["row"]["pose_id"] != config.pose_id
            or data["partial_ensemble_reason"] != config.partial_ensemble_reason
        ):
            raise ValueError("Fold pose selection differs from the reviewed request")
        path = out.file("source", "complex.cif")
        path.write_bytes(read_bytes(directory / "complex.cif"))
        model = load_model(path, "predicted", expected=files["complex_file"])
        receptor = load_model(
            directory / "receptor.pdb", "predicted", expected=files["receptor_file"]
        )
        report = _report(model, data)
        _receptor(model, receptor, model.by_id[report["reference_ligand"]])
        record = {
            "schema_version": 1,
            "origin": report["source"],
            "resource": "coordinates",
            "source_kind": "predicted",
            "format": model.source_format,
            "sha256": model.source_sha256,
            "pose": report,
            "evidence": data,
        }
        record["record_sha256"] = digest(canonical_json(record))
        out.json("source_record", "source.json", record)
        out.json("pose_report", "pose.json", report)
        out.file("ligand_sdf", "ligand.sdf").write_bytes(data["pose_file"].encode())
        out.extra.update(resource="coordinates", origin=report["source"])
        out.metrics.update(
            pose_id=config.pose_id,
            engine=report["engine"],
            microstate_id=report["microstate_id"],
            source_sha256=model.source_sha256,
            qc_class=report["qc"]["qc_class"],
            geometry_qc=report["qc"]["geometry_qc"],
            coordinates="original_prediction",
            reference_ligand=report["reference_ligand"],
        )
