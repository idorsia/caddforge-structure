"""Data adapters for the host-owned LigandMPNN editor."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import gemmi
from caddforge.core.filesystem import file_sha256
from caddforge.gui import GuiFieldGroup as Group
from caddforge.gui import GuiInputChoiceSpec, GuiResultView, GuiToolSpec

from ..gui_catalog import FOLDING
from ..preparation import formats, gui_actions
from ..preparation.package import read_json
from . import engine
from .config import LigandMPNNConfig
from .inputs import preflight, structure


def prepare(data, *, state_root):
    # Route preflight errors through the Workbench validation response.
    try:
        engine.resources()
        preflight(LigandMPNNConfig.model_validate(data))
    except (OSError, RuntimeError, ValueError) as exc:
        raise ValueError(str(exc)) from exc
    return data


def review(cfg):
    return {
        "rows": preflight(cfg),
        "warnings": [
            "Water is excluded from the engine input. Model scores do not predict binding affinity."
        ],
    }


def descriptor():
    return GuiToolSpec(
        "structure/ligandmpnn",
        "LigandMPNN",
        "Design protein sequences or score variants in the context of a bound ligand.",
        category=FOLDING,
        icon="molecule",
        input_choices=(
            GuiInputChoiceSpec(
                "source",
                "Structure source",
                (
                    Group("PDB or mmCIF", ("input_path",), step="inputs"),
                    Group("Prepared package", ("bundle",), step="inputs"),
                ),
            ),
        ),
        groups=(
            Group("Calculation", ("operation", "seed")),
            Group("Design", ("designs", "pack_side_chains"), show_when={"operation": "design"}),
            Group("Variant sequences", ("variants",), show_when={"operation": "score"}),
        ),
        results=(GuiResultView("metrics"),),
        review_adapter=review,
        config_preparer=prepare,
    )


def register(router):
    from caddforge.core.execution import load_result_for_job
    from caddforge.core.job_registry import get_job
    from fastapi import HTTPException, Request

    def committed(request, job_id):
        job = get_job(job_id, registry_path=request.app.state.workbench.config.registry_path)
        if not job or job.metadata.get("section") != "structure":
            raise HTTPException(404, "Structure job unavailable")
        return job, load_result_for_job(job)

    @router.post("/ligandmpnn/preview")
    def preview(request: Request, body: dict):
        try:
            path = Path(body["path"])
            root = (request.app.state.workbench.state_root / "uploads").resolve()
            if (
                path.is_absolute()
                and path.parent.parent == root
                and path.resolve() == path
                and path.is_file()
            ):
                args = {"bundle" if body.get("package") else "input_path": path}
            elif body.get("source_job"):
                args = gui_actions.validate_draft(*committed(request, body["source_job"]))
                args.pop("__gui_source_job_ids")
                if Path(args["bundle"]) != path:
                    raise ValueError("Package does not match source")
            else:
                raise HTTPException(
                    422,
                    "Upload a file or use the LigandMPNN action on a prepared result for preview.",
                )
            sha = file_sha256(path)
            cfg = LigandMPNNConfig(**{**args, "expected_sha256": args.get("expected_sha256", sha)})
            with TemporaryDirectory() as tmp:
                model, _, rows, components, _ = structure(cfg, Path(tmp))
                serial = 1
                by_id = {r["id"]: r for r in rows}
                for residue in model.residues:
                    if residue.uid in by_id:
                        by_id[residue.uid].update(start=serial, end=serial + len(residue.sites))
                    serial += len(residue.sites)
                cif = formats.mmcif(model).decode()
                protein = None
                if components:
                    # Preserve atom_site IDs when switching the viewer to protein only.
                    doc = gemmi.cif.read_string(cif)
                    block = doc.sole_block()
                    table = block.get_mmcif_category("_atom_site.", raw=True)
                    keep = [i - 1 for row in rows for i in range(row["start"], row["end"])]
                    block.set_mmcif_category(
                        "_atom_site.", {k: [v[i] for i in keep] for k, v in table.items()}, raw=True
                    )
                    for category in ("_struct_conn.", "_caddforge_site."):
                        if block.find_mmcif_category(category):
                            block.find_mmcif_category(category).erase()
                    protein = doc.as_string()
                return {
                    "sha": sha,
                    "mmcif": cif,
                    "protein": protein,
                    "residues": rows,
                    "components": components,
                }
        except (ValueError, KeyError, OSError, TypeError) as exc:
            raise HTTPException(
                422, "Cannot preview this input. Check the structure and package integrity."
            ) from exc

    @router.get("/ligandmpnn/results/{job_id}")
    def results(request: Request, job_id: str, index: int | None = None):
        job, result = committed(request, job_id)
        if job.tool_name != "ligandmpnn":
            raise HTTPException(404, "LigandMPNN job unavailable")

        def owned(key):
            return gui_actions.owned(job, result, key, gui_actions.MAX_SCENE)

        try:
            with owned("scores").open() as handle:
                rows = list(csv.DictReader(handle))
            if index is None:
                manifest = read_json(owned("manifest"))
                return {"rows": rows, "residues": manifest["residues"]}
            if not 0 <= index < len(rows):
                raise HTTPException(404, "Unknown record")
            row = rows[index]
            with owned("residue_scores").open() as handle:
                scores = {
                    p["residue_id"]: float(p["log_probability"])
                    for p in csv.DictReader(handle)
                    if p["name"] == row["name"]
                }
            cif = None
            if row["structure"]:
                st = gemmi.read_structure(str(owned(row["structure"])))
                st.setup_entities()
                cif = st.make_mmcif_document().as_string()
            return {"scores": scores, "mmcif": cif}
        except (KeyError, TypeError, ValueError, OSError) as exc:
            raise HTTPException(422, "Unable to verify result files") from exc
