from __future__ import annotations

import hashlib
from dataclasses import dataclass

from .models import VariantOrigin
from .variants import SUPPORTED_CONTIGS

CONTIG_RANK = {contig: index for index, contig in enumerate(SUPPORTED_CONTIGS)}


@dataclass(frozen=True)
class PhasedVariant:
    contig: str
    start: int
    ref: str
    alt: str
    origin: VariantOrigin
    genotype: tuple[int, ...]
    phased: bool
    phase_set: str | None
    phase_source: str

    @property
    def end(self) -> int:
        return self.start + len(self.ref)

    @property
    def key(self) -> str:
        return f"{self.contig}:{self.start + 1}:{self.ref}>{self.alt}"

    @property
    def full_key(self) -> str:
        return f"{self.origin}:{self.key}"

    @property
    def is_heterozygous(self) -> bool:
        return 0 in self.genotype and 1 in self.genotype

    @property
    def alt_haplotype(self) -> int | None:
        indices = [index for index, allele in enumerate(self.genotype) if allele == 1]
        return indices[0] if len(indices) == 1 else None

    @property
    def sort_key(self) -> tuple[int, int, str, str, str]:
        return (
            CONTIG_RANK.get(self.contig, len(CONTIG_RANK)),
            self.start,
            self.ref,
            self.alt,
            str(self.origin),
        )


def matching_ends(ref: str, alt: str) -> tuple[int, int]:
    left = 0
    while left < min(len(ref), len(alt)) and ref[left] == alt[left]:
        left += 1
    right = 0
    while (
        right < len(ref) - left
        and right < len(alt) - left
        and ref[len(ref) - right - 1] == alt[len(alt) - right - 1]
    ):
        right += 1
    return left, right


def pair_id(
    origin_a: str,
    variant_a: str,
    origin_b: str,
    variant_b: str,
) -> str:
    value = f"{origin_a}:{variant_a}|{origin_b}:{variant_b}"
    return f"PE_{hashlib.sha256(value.encode()).hexdigest()[:16]}"


def decision_id(sample: str, phased_vcf_sha256: str, pair_identifier: str) -> str:
    value = f"resolve-phase:v1|{sample}|{phased_vcf_sha256}|{pair_identifier}"
    return f"PD_{hashlib.sha256(value.encode()).hexdigest()[:16]}"


def vcf_relation(variant_a: PhasedVariant, variant_b: PhasedVariant) -> str:
    if (
        not variant_a.phased
        or not variant_b.phased
        or variant_a.phase_set is None
        or variant_b.phase_set is None
        or variant_a.phase_set != variant_b.phase_set
        or variant_a.alt_haplotype is None
        or variant_b.alt_haplotype is None
    ):
        return "unknown"
    return "cis" if variant_a.alt_haplotype == variant_b.alt_haplotype else "trans"


def pair_pattern_direction(
    origin_a: VariantOrigin | str,
    origin_b: VariantOrigin | str,
    pattern: str,
) -> str | None:
    """Map an observed fragment call pattern to cis/trans phase direction."""

    norm_a = VariantOrigin(str(origin_a))
    norm_b = VariantOrigin(str(origin_b))
    if pattern == "alt_alt":
        return "cis"
    if norm_a is VariantOrigin.SOMATIC and norm_b is VariantOrigin.GERMLINE:
        return "trans" if pattern == "alt_ref" else None
    if norm_a is VariantOrigin.GERMLINE and norm_b is VariantOrigin.SOMATIC:
        return "trans" if pattern == "ref_alt" else None
    return "trans" if pattern in {"ref_alt", "alt_ref"} else None


def pair_support_counts(
    origin_a: VariantOrigin | str,
    origin_b: VariantOrigin | str,
    *,
    alt_alt: int,
    ref_alt: int,
    alt_ref: int,
) -> tuple[int, int]:
    """Return (cis_support, trans_support) accounting for somatic-germline asymmetry."""

    norm_a = VariantOrigin(str(origin_a))
    norm_b = VariantOrigin(str(origin_b))
    cis_support = alt_alt
    if norm_a is VariantOrigin.SOMATIC and norm_b is VariantOrigin.GERMLINE:
        trans_support = alt_ref
    elif norm_a is VariantOrigin.GERMLINE and norm_b is VariantOrigin.SOMATIC:
        trans_support = ref_alt
    else:
        trans_support = ref_alt + alt_ref
    return cis_support, trans_support


def classify_dna_evidence(
    cis_support: int,
    trans_support: int,
    min_informative_fragments: int,
    min_dominant_fraction: float,
) -> tuple[int, float | None, str]:
    informative = cis_support + trans_support
    dominant = max(cis_support, trans_support) / informative if informative else None
    if informative < min_informative_fragments:
        relation = "insufficient"
    elif (
        dominant is None
        or cis_support == trans_support
        or dominant < min_dominant_fraction
    ):
        relation = "conflicting"
    else:
        relation = "cis" if cis_support > trans_support else "trans"
    return informative, dominant, relation


def expected_concordance(vcf_rel: str, dna_rel: str) -> str:
    if vcf_rel in {"cis", "trans"} and dna_rel in {"cis", "trans"}:
        return "concordant" if vcf_rel == dna_rel else "discordant"
    return "not_assessable"
