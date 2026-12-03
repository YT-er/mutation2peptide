from __future__ import annotations

import csv
import json
import os
import tempfile
from collections.abc import Iterable
from dataclasses import asdict
from pathlib import Path

from .models import PeptideRecord, ProteinCandidate, Rejection, UniquePeptideRecord, json_ready

REJECTION_FIELDS = ("stage", "source", "record", "reason", "detail")


def assert_distinct_outputs(inputs: Iterable[str | Path], outputs: Iterable[str | Path]) -> None:
    input_paths = {Path(path).resolve() for path in inputs}
    output_paths = [Path(path).resolve() for path in outputs]
    if len(set(output_paths)) != len(output_paths):
        raise ValueError("output paths must be distinct")
    collisions = input_paths.intersection(output_paths)
    if collisions:
        raise ValueError(
            "output path would overwrite an input: "
            + ", ".join(str(path) for path in sorted(collisions, key=str))
        )


def ensure_parent(path: str | Path) -> Path:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    return target


def temporary_path_for(target: str | Path, suffix: str = "") -> Path:
    target = ensure_parent(target)
    descriptor, name = tempfile.mkstemp(prefix=f".{target.name}.", suffix=suffix, dir=target.parent)
    os.close(descriptor)
    return Path(name)


def atomic_text(path: str | Path, content: str) -> None:
    target = ensure_parent(path)
    temporary = temporary_path_for(target)
    try:
        temporary.write_text(content)
        os.replace(temporary, target)
    finally:
        temporary.unlink(missing_ok=True)


def write_rejections(path: str | Path, rejections: Iterable[Rejection]) -> None:
    target = ensure_parent(path)
    temporary = temporary_path_for(target)
    try:
        with temporary.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=REJECTION_FIELDS, delimiter="\t")
            writer.writeheader()
            for rejection in rejections:
                writer.writerow(rejection.as_dict())
        os.replace(temporary, target)
    finally:
        temporary.unlink(missing_ok=True)


def write_json(path: str | Path, payload: object) -> None:
    atomic_text(path, json.dumps(json_ready(payload), indent=2, sort_keys=True) + "\n")


def write_jsonl(path: str | Path, values: Iterable[object]) -> None:
    target = ensure_parent(path)
    temporary = temporary_path_for(target)
    try:
        with temporary.open("w") as handle:
            for value in values:
                handle.write(json.dumps(json_ready(value), sort_keys=True) + "\n")
        os.replace(temporary, target)
    finally:
        temporary.unlink(missing_ok=True)


PEPTIDE_FIELDS = tuple(
    asdict(
        PeptideRecord(
            peptide_id="",
            candidate_id="",
            transcript_id="",
            gene_id="",
            gene_name="",
            haplotype="",
            phase_status="",
            phase_set=None,
            length=0,
            mt_start=0,
            wt_start=None,
            mt_peptide="",
            wt_peptide="",
            somatic_variants=(),
            germline_variants=(),
            consequences=(),
            phase_sources=(),
            warnings=(),
            phase_decision_ids=(),
            merged_haplotypes=(),
            in_same_wt_protein=False,
        )
    ).keys()
)


def _tabular_peptide(record: PeptideRecord) -> dict[str, object]:
    row = asdict(record)
    for field in (
        "somatic_variants",
        "germline_variants",
        "consequences",
        "phase_sources",
        "warnings",
        "phase_decision_ids",
        "merged_haplotypes",
    ):
        row[field] = ",".join(row[field])
    row["phase_set"] = row["phase_set"] or ""
    row["wt_start"] = "" if row["wt_start"] is None else row["wt_start"] + 1
    row["mt_start"] = row["mt_start"] + 1
    row["in_same_wt_protein"] = "true" if record.in_same_wt_protein else "false"
    return row


def write_peptide_tsv(path: str | Path, records: Iterable[PeptideRecord]) -> None:
    target = ensure_parent(path)
    temporary = temporary_path_for(target)
    try:
        with temporary.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=PEPTIDE_FIELDS, delimiter="\t")
            writer.writeheader()
            for record in records:
                writer.writerow(_tabular_peptide(record))
        os.replace(temporary, target)
    finally:
        temporary.unlink(missing_ok=True)


def write_peptide_fasta(path: str | Path, records: Iterable[PeptideRecord]) -> None:
    lines: list[str] = []
    for record in records:
        lines.extend((f">{record.peptide_id}|type=MT", record.mt_peptide))
        if record.wt_peptide:
            lines.extend((f">{record.peptide_id}|type=WT", record.wt_peptide))
    atomic_text(path, "\n".join(lines) + ("\n" if lines else ""))


def write_protein_fasta(path: str | Path, candidates: Iterable[ProteinCandidate]) -> None:
    lines: list[str] = []
    for candidate in candidates:
        lines.extend((f">{candidate.candidate_id}|type=WT", candidate.wt_protein))
        lines.extend((f">{candidate.candidate_id}|type=MT", candidate.mt_protein))
    atomic_text(path, "\n".join(lines) + ("\n" if lines else ""))


UNIQUE_PEPTIDE_FIELDS = (
    "unique_peptide_id",
    "mt_peptide",
    "length",
    "source_count",
    "candidate_count",
    "transcript_count",
    "gene_names",
    "gene_ids",
    "transcript_ids",
    "candidate_ids",
    "peptide_ids",
    "haplotypes",
    "phase_statuses",
    "phase_sets",
    "phase_decision_ids",
    "wt_peptides",
    "somatic_variants",
    "germline_variants",
    "consequences",
    "phase_sources",
    "warnings",
    "has_complete_phase",
    "all_ambiguous",
    "any_in_same_wt_protein",
    "all_in_same_wt_protein",
)

_UNIQUE_TUPLE_FIELDS = (
    "gene_names",
    "gene_ids",
    "transcript_ids",
    "candidate_ids",
    "peptide_ids",
    "haplotypes",
    "phase_statuses",
    "phase_sets",
    "phase_decision_ids",
    "wt_peptides",
    "somatic_variants",
    "germline_variants",
    "consequences",
    "phase_sources",
    "warnings",
)


def _tabular_unique_peptide(record: UniquePeptideRecord) -> dict[str, object]:
    row = {field: getattr(record, field) for field in UNIQUE_PEPTIDE_FIELDS}
    for field in _UNIQUE_TUPLE_FIELDS:
        row[field] = ",".join(row[field])
    row["has_complete_phase"] = "true" if record.has_complete_phase else "false"
    row["all_ambiguous"] = "true" if record.all_ambiguous else "false"
    row["any_in_same_wt_protein"] = "true" if record.any_in_same_wt_protein else "false"
    row["all_in_same_wt_protein"] = "true" if record.all_in_same_wt_protein else "false"
    return row


def write_unique_peptide_tsv(
    path: str | Path, records: Iterable[UniquePeptideRecord]
) -> None:
    target = ensure_parent(path)
    temporary = temporary_path_for(target)
    try:
        with temporary.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=UNIQUE_PEPTIDE_FIELDS, delimiter="\t")
            writer.writeheader()
            for record in records:
                writer.writerow(_tabular_unique_peptide(record))
        os.replace(temporary, target)
    finally:
        temporary.unlink(missing_ok=True)


def write_peptide_sources_jsonl(
    path: str | Path, records: Iterable[UniquePeptideRecord]
) -> None:
    write_jsonl(path, records)
