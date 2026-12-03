from __future__ import annotations

from dataclasses import dataclass, field
from enum import StrEnum
from typing import Any


class VariantOrigin(StrEnum):
    SOMATIC = "somatic"
    GERMLINE = "germline"


class PhaseStatus(StrEnum):
    COMPLETE = "complete"
    INCOMPLETE = "phase_incomplete"
    AMBIGUOUS = "AMBIGUOUS"
    COMBINATORIAL_LIMIT = "COMBINATORIAL_LIMIT"


@dataclass(frozen=True, order=True)
class Interval:
    """A zero-based, half-open interval."""

    start: int
    end: int

    def __post_init__(self) -> None:
        if self.start < 0 or self.end < self.start:
            raise ValueError(f"invalid interval: {self.start}-{self.end}")

    def overlaps(self, other: Interval) -> bool:
        return self.start < other.end and other.start < self.end


@dataclass(frozen=True)
class Variant:
    contig: str
    start: int
    ref: str
    alt: str
    origin: VariantOrigin
    source_id: str
    source_sample: str
    genotype: tuple[int | None, ...]
    phased: bool = False
    phase_set: str | None = None
    input_gt: str | None = None
    input_ps: str | None = None
    original_allele: str | None = None
    phase_source: str | None = None
    consequences: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()

    @property
    def end(self) -> int:
        return self.start + len(self.ref)

    @property
    def key(self) -> str:
        return f"{self.contig}:{self.start + 1}:{self.ref}>{self.alt}"

    @property
    def interval(self) -> Interval:
        return Interval(self.start, self.end)

    @property
    def alt_haplotypes(self) -> tuple[int, ...]:
        return tuple(index for index, allele in enumerate(self.genotype) if allele == 1)

    @property
    def is_homozygous_alt(self) -> bool:
        return bool(self.genotype) and all(allele == 1 for allele in self.genotype)

    @property
    def is_heterozygous(self) -> bool:
        return 0 in self.genotype and 1 in self.genotype


@dataclass
class Transcript:
    transcript_id: str
    gene_id: str
    gene_name: str
    contig: str
    strand: str
    interval: Interval
    biotype: str
    tags: set[str] = field(default_factory=set)
    exons: list[Interval] = field(default_factory=list)
    cds: list[Interval] = field(default_factory=list)
    cds_phases: dict[Interval, int] = field(default_factory=dict)

    @property
    def complete_cds(self) -> bool:
        return bool(self.cds) and not {"cds_start_NF", "cds_end_NF"}.intersection(self.tags)


@dataclass(frozen=True)
class ProjectedVariant:
    variant: Variant
    start: int
    ref: str
    alt: str

    @property
    def end(self) -> int:
        return self.start + len(self.ref)


@dataclass(frozen=True)
class CdnaEditOperation:
    variant_key: str
    origin: str
    genomic_contig: str
    genomic_start: int
    genomic_end: int
    genomic_ref: str
    genomic_alt: str
    cdna_ref_start: int
    cdna_ref_end: int
    cdna_ref: str
    cdna_alt: str
    applied_cdna_start: int
    applied_cdna_end: int
    trimmed_applied_start: int
    trimmed_applied_end: int
    length_delta: int
    edit_type: str
    consequences: tuple[str, ...] = ()


@dataclass
class AppliedSequence:
    sequence: str
    reference_map: list[int | None]
    coordinate_map: list[str]
    base_sources: list[frozenset[str]]
    deletion_boundaries: list[tuple[int, str]]
    edit_spans: list[tuple[int, int, str, int]]
    edits: list[CdnaEditOperation] = field(default_factory=list)


@dataclass
class TranslatedSequence:
    sequence: str
    aa_reference_map: list[int | None]
    aa_coordinate_map: list[tuple[str, str, str]]
    aa_sources: list[frozenset[str]]
    no_terminal_stop: bool
    cds_start: int


@dataclass
class ProteinCandidate:
    candidate_id: str
    transcript: Transcript
    haplotype: str
    phase_status: PhaseStatus
    phase_set: str | None
    somatic_variants: list[Variant]
    germline_variants: list[Variant]
    wt_protein: str
    mt_protein: str
    affected_positions: set[int]
    affected_boundaries: set[int]
    mt_to_wt: list[int | None]
    warnings: list[str] = field(default_factory=list)
    phase_decision_ids: list[str] = field(default_factory=list)
    merged_haplotypes: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class PeptideRecord:
    peptide_id: str
    candidate_id: str
    transcript_id: str
    gene_id: str
    gene_name: str
    haplotype: str
    phase_status: str
    phase_set: str | None
    length: int
    mt_start: int
    wt_start: int | None
    mt_peptide: str
    wt_peptide: str
    somatic_variants: tuple[str, ...]
    germline_variants: tuple[str, ...]
    consequences: tuple[str, ...]
    phase_sources: tuple[str, ...]
    warnings: tuple[str, ...]
    phase_decision_ids: tuple[str, ...] = ()
    merged_haplotypes: tuple[str, ...] = ()
    in_same_wt_protein: bool = False


@dataclass(frozen=True)
class UniquePeptideRecord:
    unique_peptide_id: str
    mt_peptide: str
    length: int
    source_count: int
    candidate_count: int
    transcript_count: int
    gene_names: tuple[str, ...]
    gene_ids: tuple[str, ...]
    transcript_ids: tuple[str, ...]
    candidate_ids: tuple[str, ...]
    peptide_ids: tuple[str, ...]
    haplotypes: tuple[str, ...]
    phase_statuses: tuple[str, ...]
    phase_sets: tuple[str, ...]
    phase_decision_ids: tuple[str, ...]
    wt_peptides: tuple[str, ...]
    somatic_variants: tuple[str, ...]
    germline_variants: tuple[str, ...]
    consequences: tuple[str, ...]
    phase_sources: tuple[str, ...]
    warnings: tuple[str, ...]
    has_complete_phase: bool
    all_ambiguous: bool
    any_in_same_wt_protein: bool = False
    all_in_same_wt_protein: bool = False
    sources: tuple[PeptideRecord, ...] = ()


@dataclass(frozen=True)
class Rejection:
    stage: str
    source: str
    record: str
    reason: str
    detail: str = ""

    def as_dict(self) -> dict[str, str]:
        return {
            "stage": self.stage,
            "source": self.source,
            "record": self.record,
            "reason": self.reason,
            "detail": self.detail,
        }


def json_ready(value: Any) -> Any:
    if isinstance(value, StrEnum):
        return str(value)
    if isinstance(value, set):
        return [json_ready(item) for item in sorted(value, key=str)]
    if isinstance(value, tuple):
        return [json_ready(item) for item in value]
    if isinstance(value, list):
        return [json_ready(item) for item in value]
    if isinstance(value, dict):
        return {
            key if isinstance(key, str) else str(key): json_ready(item)
            for key, item in value.items()
        }
    if hasattr(value, "__dataclass_fields__"):
        return {name: json_ready(getattr(value, name)) for name in value.__dataclass_fields__}
    return value
