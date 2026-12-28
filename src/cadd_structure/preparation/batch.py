"""Stage paired coordinate sources for Core's existing file-collection scatter."""

from __future__ import annotations

import csv

from caddforge.core.filesystem import copy_verified, file_sha256

from .acquisition import resolve
from .config import BatchInputsConfig, FetchConfig
from .runtime import Output, StructureWorkflow, canonical_json, digest
from .views import Views


class BatchInputsWorkflow(StructureWorkflow):
    tool_name = "batch-inputs"

    def execute(self, config: BatchInputsConfig, out: Output):
        rows = []
        for index, path in enumerate(config.member_paths):
            prefix = f"inputs/{index:04}/"
            expected = config.expected_digests[index] if config.expected_digests else None
            raw, record = resolve(
                FetchConfig(input_path=path, offline=True, expected_sha256=expected)
            )
            ext = record["format"] + (".gz" if record["compressed"] else "")
            name = prefix + "source." + ext
            out.file(f"source_{index}", name).write_bytes(raw)
            out.json(f"receipt_{index}", prefix + "record.json", record)
            row = source_row(out, index, record)
            if config.ccd_paths:
                raw, ccd = resolve(
                    FetchConfig(input_path=config.ccd_paths[index], resource="ccd", offline=True)
                )
                name = prefix + "component.cif" + (".gz" if ccd["compressed"] else "")
                out.file(f"ccd_{index}", name).write_bytes(raw)
                row.update(ccd=name, ccd_sha256=ccd["sha256"], component=ccd["entry"])
            if config.ligand_paths:
                target = out.file(f"ligand_{index}", prefix + "template.sdf")
                copy_verified(config.ligand_paths[index], target)
                row.update(ligand_sdf=prefix + "template.sdf", ligand_sha256=file_sha256(target))
            rows.append(row)
        publish_sources(out, rows)


def source_row(out: Output, index: int, record: dict) -> dict:
    """Pair a coordinate and its exact receipt using the standard collection columns."""
    source = out.paths[f"source_{index}"]
    receipt = out.paths[f"receipt_{index}"]
    return {
        "index": index,
        "source": source.relative_to(out.root).as_posix(),
        "source_record": receipt.relative_to(out.root).as_posix(),
        "sha256": record["sha256"],
        "record_sha256": file_sha256(receipt),
        "format": record["format"] + (".gz" if record["compressed"] else ""),
        "entry": record["entry"],
        "revision": record["revision"],
    }


def publish_sources(out: Output, rows: list[dict], *, downloads=False) -> None:
    fields = ["index", "source", "source_record", "sha256", "record_sha256"]
    if "ccd" in rows[0]:
        fields.extend(["ccd", "ccd_sha256"])
    if "ligand_sdf" in rows[0]:
        fields.extend(["ligand_sdf", "ligand_sha256"])
    with out.file("sources_manifest", "sources.csv").open(
        "w", encoding="utf-8", newline=""
    ) as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    # Bind optional column ports only when every row has that partner.
    if "ccd" in rows[0]:
        out.paths["ccd_manifest"] = out.paths["sources_manifest"]
    if "ligand_sdf" in rows[0]:
        out.paths["ligand_manifest"] = out.paths["sources_manifest"]
    notice = (
        "Each coordinate file is paired with its source record in the requested PDB ID order."
        if downloads
        else "Sources are paired in the submitted order. Each preparation independently checks selection, ligand chemistry and protonation."
    )
    report = {
        "schema_version": 1,
        "members": rows,
        "scope": notice,
        "manifest_sha256": file_sha256(out.paths["sources_manifest"]),
    }
    report["record_sha256"] = digest(canonical_json(report))
    out.json("batch_report", "batch.json", report)
    out.metrics.update(members=len(rows), unique_sources=len({r["sha256"] for r in rows}))
    views = Views(out)
    if downloads:
        columns = ("entry", "format", "revision", "bytes", "sha256")
        views.table(
            "downloads",
            columns,
            (
                (
                    row["entry"],
                    row["format"],
                    row["revision"],
                    (out.root / row["source"]).stat().st_size,
                    row["sha256"],
                )
                for row in rows
            ),
            numeric={"bytes"},
            display_columns={
                "entry": "PDB ID",
                "format": "Format",
                "revision": "Revision date",
                "bytes": "Bytes",
                "sha256": "SHA-256",
            },
            warning="Open Files to download entries beyond the first ten."
            if len(rows) > 10
            else None,
        )
        views.finish()
        return
    columns = (
        "index",
        "entry",
        "format",
        "revision",
        "component",
        "sha256",
        "ligand_sha256",
        "ccd_sha256",
    )
    views.table(
        "inputs",
        columns,
        ([row.get(k) for k in columns] for row in rows),
        numeric={"index"},
        warning=notice,
    )
    views.finish()
