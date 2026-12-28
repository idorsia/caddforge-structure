"""Offline chain-aware mirror search and explicit public RCSB queries."""

from __future__ import annotations

import json
import math
import shutil
import subprocess
from contextlib import closing
from functools import lru_cache
from heapq import heappush, heapreplace
from http.client import HTTPException
from itertools import groupby
from operator import itemgetter
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

import gemmi
from caddforge.core.reporting import report_stage

from ..databases.coordinates import Snapshot, bind_snapshot, bound_config, snapshot
from .acquisition import download
from .config import SearchConfig, accession
from .runtime import Output, StructureWorkflow, canonical_json, digest
from .views import search_views

SEARCH_API = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA_API = "https://data.rcsb.org/graphql"
ENTRY_BATCH_SIZE = 100
ENTRY_QUERY = """
query SearchDetails($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    struct { title }
    exptl { method }
    rcsb_entry_info { resolution_combined }
    nonpolymer_entities { rcsb_nonpolymer_entity_container_identifiers { nonpolymer_comp_id } }
    polymer_entities { rcsb_polymer_entity_container_identifiers { asym_ids } }
  }
}
"""


def rcsb_query(config: SearchConfig):
    nodes = []

    def term(service, **parameters):
        nodes.append({"type": "terminal", "service": service, "parameters": parameters})

    for value, attribute, operator in (
        (config.identifier, "rcsb_entry_container_identifiers.entry_id", "exact_match"),
        (
            config.uniprot,
            "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
            "exact_match",
        ),
        (config.protein_name, "rcsb_polymer_entity.pdbx_description", "contains_words"),
        (config.organism, "rcsb_entity_source_organism.scientific_name", "exact_match"),
        (
            config.ligand,
            "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id",
            "exact_match",
        ),
        (config.max_resolution, "rcsb_entry_info.resolution_combined", "less_or_equal"),
        (config.method, "exptl.method", "exact_match"),
    ):
        if value:
            term(
                "text",
                attribute=attribute,
                operator=operator,
                value=value.upper()
                if operator == "exact_match"
                and attribute != "rcsb_entity_source_organism.scientific_name"
                else value,
            )
    if config.uniprot:
        term(
            "text",
            attribute="rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name",
            operator="exact_match",
            value="UniProt",
        )
    if config.sequence:
        term(
            "sequence",
            value=config.sequence,
            sequence_type="protein",
            identity_cutoff=config.minimum_identity,
            evalue_cutoff=1.0,
        )
    if config.similar_ligand_smiles:
        term(
            "chemical",
            value=config.similar_ligand_smiles,
            type="descriptor",
            descriptor_type="SMILES",
            match_type="fingerprint-similarity",
        )
    query = (
        nodes[0]
        if len(nodes) == 1
        else {"type": "group", "logical_operator": "and", "nodes": nodes}
    )
    return {
        "query": query,
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": config.limit},
            "results_content_type": ["experimental"],
        },
    }


def _entry_details(entry: dict) -> dict:
    """Read deposited entry metadata, independently of the search match score."""
    title = (entry.get("struct") or {}).get("title")
    methods = dict.fromkeys(
        row["method"].strip()
        for row in entry.get("exptl") or []
        if isinstance(row, dict) and isinstance(row.get("method"), str) and row["method"].strip()
    )
    info = entry.get("rcsb_entry_info") or {}
    resolutions = [
        value
        for value in info.get("resolution_combined") or []
        if type(value) in (int, float) and math.isfinite(value) and value > 0
    ]
    ligands = set()
    for entity in entry.get("nonpolymer_entities") or []:
        ids = (entity or {}).get("rcsb_nonpolymer_entity_container_identifiers") or {}
        component = ids.get("nonpolymer_comp_id")
        if isinstance(component, str) and component:
            ligands.add(component)
    chains = set()
    for entity in entry.get("polymer_entities") or []:
        ids = (entity or {}).get("rcsb_polymer_entity_container_identifiers") or {}
        labels = ids.get("asym_ids")
        if isinstance(labels, list):
            chains.update(x for x in labels if isinstance(x, str) and x)
    return {
        "title": title.strip() if isinstance(title, str) else None,
        "method": " / ".join(methods) or None,
        # Report the highest resolution for sorting. Preserve all deposited values.
        "resolution": min(resolutions, default=None),
        "resolutions": resolutions,
        "ligands": sorted(ligands),
        "chains": [{"label": label} for label in sorted(chains)],
    }


def _annotate_hits(records: list[dict], out: Output) -> dict:
    """Join by accession, never by response order. Keep the original ranked hits."""
    codes = list(dict.fromkeys(row["identifier"] for row in records))
    details = {}
    partial = False
    with ZipFile(out.file("entry_metadata", "entry_metadata.zip"), "w", ZIP_DEFLATED) as archive:
        for start in range(0, len(codes), ENTRY_BATCH_SIZE):
            batch = codes[start : start + ENTRY_BATCH_SIZE]
            report_stage(
                "search",
                summary=f"Reading RCSB entry details ({start + len(batch)} of {len(codes)})",
            )
            body = canonical_json(
                {"query": ENTRY_QUERY, "variables": {"ids": [code.upper() for code in batch]}}
            )
            prefix = f"batch-{start // ENTRY_BATCH_SIZE + 1:04d}"
            archive.writestr(f"{prefix}/request.json", body)
            try:
                raw, headers = download(DATA_API, 16 * 1024**2, body)
            except (OSError, HTTPException, ValueError) as error:
                # The shared transport has already retried transient errors. Avoid
                # repeating a long outage for every batch of a large search.
                archive.writestr(f"{prefix}/error.txt", type(error).__name__)
                break
            archive.writestr(f"{prefix}/response.json", raw)
            archive.writestr(f"{prefix}/headers.json", canonical_json(headers))
            try:
                response = json.loads(raw)
                entries = response["data"]["entries"]
            except (ValueError, KeyError, TypeError):
                break
            if not isinstance(entries, list):
                break
            partial |= bool(response.get("errors"))
            requested = set(batch)
            for entry in entries:
                if not isinstance(entry, dict) or not isinstance(entry.get("rcsb_id"), str):
                    continue
                try:
                    code = accession(entry["rcsb_id"])
                    if code in requested:
                        details[code] = _entry_details(entry)
                except (AttributeError, TypeError, ValueError, OverflowError):
                    # A malformed entry must not discard the other hits.
                    partial = True

    for record in records:
        record.update(details.get(record["identifier"], {}))
    missing = sum(not row.get("title") or not row.get("method") for row in records)
    summary = {"endpoint": DATA_API, "matched": len(details), "requested": len(codes)}
    if missing or partial:
        warning = (
            f"RCSB entry details are incomplete for {missing} of {len(records)} hits."
            if missing
            else "RCSB reported errors while retrieving some entry details."
        )
        summary["warning"] = warning + " IDs and scores are saved. Retry the search for updates."
    return summary


def search_rcsb(config: SearchConfig, out: Output):
    query = rcsb_query(config)
    raw, metadata = download(SEARCH_API, 64 * 1024**2, canonical_json(query))
    empty = metadata.get("status") == 204
    if empty and raw:
        raise ValueError("Unexpected body in RCSB no-content response")
    response = {"total_count": 0} if empty else json.loads(raw)
    if "total_count" not in response:
        raise ValueError("RCSB Search returned no result count")
    records = [
        {"identifier": accession(item["identifier"]), "score": item.get("score")}
        for item in response.get("result_set", [])
    ]
    if len(records) > config.limit or len(records) > int(response["total_count"]):
        raise ValueError("Inconsistent RCSB result count")
    out.json("query", "query.json", query)
    out.file("provider_response", "response.bin" if empty else "response.json").write_bytes(raw)
    result = {
        "provider": "rcsb",
        "return_type": "entry",
        "total": response["total_count"],
        "results": records,
        "response_sha256": digest(raw),
        "response_metadata": metadata,
    }
    if records:
        result["entry_metadata"] = _annotate_hits(records, out)
    return result


def _compare(query: str, target: str):
    if not target:
        return None
    if target == query:
        return 1.0, 1.0
    alignment = gemmi.align_string_sequences(list(query), list(target), [])
    paired = sum(
        a != "-" and b != "-"
        for a, b in zip(alignment.add_gaps(query, 1), alignment.add_gaps(target, 2), strict=True)
    )
    return (alignment.match_count / paired, paired / len(query)) if paired else None


def _mmseqs(config: SearchConfig, chosen: Snapshot, work: Path):
    program = shutil.which("mmseqs")
    if not program or not chosen.manifest["sequence_index"]["mmseqs_version"]:
        raise ValueError(
            "MMseqs2 search requires the executable and an MMseqs2 index for this snapshot"
        )
    version = subprocess.check_output([program, "version"], text=True).strip()
    if version != chosen.manifest["sequence_index"]["mmseqs_version"]:
        raise ValueError("Use the same MMseqs2 version for indexing and search")
    (work / "query.fasta").write_text(">query\n" + config.sequence + "\n")
    # A k-mer table for a single query can cost nearly a GB even for a tiny
    # mirror. MMseqs2's ungapped prefilter performs well on small targets.
    members = chosen.manifest["counts"]["chains"]
    prefilter = ["--prefilter-mode", "1"] if members <= 10000 else []
    subprocess.run(
        [
            program,
            "easy-search",
            "query.fasta",
            str(chosen.directory / "chains_db"),
            "hits.tsv",
            "tmp",
            "--format-output",
            "target,nident,alnlen,qstart,qend,qlen",
            "-a",
            "--search-type",
            "1",
            *prefilter,
            "--min-seq-id",
            str(config.minimum_identity),
            "--max-seqs",
            str(members),
            "--threads",
            str(config.slurm_cpus_per_task),
        ],
        cwd=work,
        check=True,
    )
    with (work / "hits.tsv").open() as hits:
        return _matches(hits, len(config.sequence), members)


def _matches(hits, query_length, members):
    # fident and qcov are truncated to three decimal places in MMseqs2 15.
    # Backtrace (-a) is needed for an actual nident count on this version.
    matches = {}
    for line in hits:
        target, *columns = line.split("\t")
        if not target.startswith("cf") or not target[2:].isdigit():
            raise ValueError("Unexpected MMseqs2 target identifier")
        member = int(target[2:])
        same, length, start, end, size = map(int, columns)
        if not (
            1 <= member <= members
            and member not in matches
            and size == query_length
            and 1 <= start <= end <= size
            and 0 <= same <= end - start + 1 <= length
        ):
            raise ValueError("Invalid MMseqs2 member or alignment counts")
        matches[member] = (same / length, (end - start + 1) / size)
    return matches


def _conditions(config):
    tests = []
    args = []
    for value, expression in (
        (config.identifier, "e.id=?"),
        (config.max_resolution, "e.resolution<=?"),
        (config.method, "upper(e.method)=upper(?)"),
        (config.protein_name, "instr(lower(c.name||' '||e.title),lower(?))>0"),
        (config.organism, "instr(lower(c.organisms),lower(?))>0"),
        (
            config.ligand,
            "EXISTS (SELECT 1 FROM ligands WHERE entry_id=e.id AND component=upper(?))",
        ),
        (
            config.uniprot,
            "EXISTS (SELECT 1 FROM accessions WHERE entry_id=e.id AND entity=c.entity AND code=upper(?))",
        ),
    ):
        if value:
            tests.append(expression)
            args.append(value)
    return " AND ".join(tests) or "1", args


def _top_entries(rows, config, coverage, matches):
    """Consume consecutive chain groups, retaining at most limit complete hits.

    SQLite gives us lexical entry order. Keep the earliest entry on identity
    ties and always count each distinct matching entry, even after the limit.
    """
    compare = lru_cache(maxsize=1024)(_compare)
    total = 0
    ranked = []
    for code, members in groupby(rows, itemgetter("id")):
        if not config.sequence and total >= config.limit:
            total += 1
            continue
        chains = []
        best = 0.0
        for row in members:
            if not row["member"]:
                continue
            match = None
            if config.sequence:
                # Recover all exact members, including low-complexity targets
                # omitted from a statistical prefilter.
                if row["sequence"] == config.sequence:
                    match = (1.0, 1.0)
                elif matches is not None:
                    match = matches.get(row["member"])
                else:
                    match = compare(config.sequence, row["sequence"])
                if not match or match[0] < config.minimum_identity or match[1] < coverage:
                    continue
                best = max(best, match[0])
            chain = {key: row[key] for key in ("entity", "label", "author", "name", "organisms")}
            if match:
                chain.update(identity=match[0], query_coverage=match[1])
            chains.append(chain)
        if config.sequence and not chains:
            continue
        total += 1
        if len(ranked) == config.limit and best <= ranked[0][0]:
            continue
        entry = {key: row[key] for key in ("sha256", "title", "resolution", "method", "revision")}
        entry.update(identifier=code, chains=chains)
        push = heappush if len(ranked) < config.limit else heapreplace
        push(ranked, (best, -total, entry))
    return total, [entry for _, _, entry in sorted(ranked, reverse=True)]


def search_local(config: SearchConfig, out: Output):
    chosen = snapshot(config.database_dir, config.snapshot, include_sequences=False)
    where, args = _conditions(config)
    engine = config.sequence_engine
    if engine == "auto":
        engine = (
            "mmseqs"
            if chosen.manifest["sequence_index"]["mmseqs_version"] and shutil.which("mmseqs")
            else "gemmi"
        )
    matches = None
    coverage = 0.7 if config.minimum_coverage is None else config.minimum_coverage
    if config.sequence and engine == "mmseqs":
        chosen.verify_sequences()
        with TemporaryDirectory(dir=out.root.parent) as tmp:
            matches = _mmseqs(config, chosen, Path(tmp))
    with closing(chosen.connect()) as db:
        sql = (
            """SELECT e.id,e.sha256,e.title,e.resolution,e.method,e.revision,c.id AS member,
               c.entity,c.label,c.author,c.name,c.organisms,c.sequence
               FROM entries AS e LEFT JOIN chains AS c ON e.id=c.entry_id WHERE """
            + where
            + " ORDER BY e.id,c.label"
        )
        total, entries = _top_entries(db.execute(sql, args), config, coverage, matches)
        for row in entries:
            row["ligands"] = [
                r[0]
                for r in db.execute(
                    "SELECT component FROM ligands WHERE entry_id=? ORDER BY component",
                    (row["identifier"],),
                )
            ]
    request = config.scientific_config()
    request.pop("database_dir")
    request.update(snapshot=chosen.key)
    if config.sequence:
        request.update(sequence_engine=engine, minimum_coverage=coverage)
    out.json("query", "query.json", request)
    return {
        "provider": "local",
        "return_type": "entry",
        "total": total,
        "results": entries,
        "snapshot": chosen.key,
        "sequence_engine": engine if config.sequence else None,
        "sequence_method": (
            "Gemmi global alignment. Identity per paired position, coverage per query residue."
            if engine == "gemmi"
            else "MMseqs2 local alignments plus exact sequences. Identity per alignment column, query span per query length."
        )
        if config.sequence
        else None,
    }


class SearchWorkflow(StructureWorkflow):
    tool_name = "search"

    def review_submission(self, job):
        bind_snapshot(job, self.config)

    def execute_job(self, job, config, out):
        self.execute(bound_config(job, config), out)

    def execute(self, config: SearchConfig, out: Output):
        report_stage(
            "search",
            summary="Querying RCSB"
            if config.provider == "rcsb"
            else "Searching a verified coordinate snapshot",
        )
        result = (
            search_rcsb(config, out) if config.provider == "rcsb" else search_local(config, out)
        )
        out.json("search_results", "results.json", {"schema_version": 1, **result})
        search_views(out, result)
        if config.database_dir:
            out.extra["database_dir"] = str(config.database_dir)
        out.metrics.update(
            total=result["total"], returned=len(result["results"]), provider=config.provider
        )
