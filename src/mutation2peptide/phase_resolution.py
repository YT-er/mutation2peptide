from __future__ import annotations

import csv
import hashlib
import os
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import pysam

from .models import VariantOrigin
from .outputs import assert_distinct_outputs, temporary_path_for
from .phase_evidence import PAIR_FIELDS
from .variants import SUPPORTED_CONTIGS, canonical_contig, gt_string, sha256_file

CONTIG_RANK = {contig: index for index, contig in enumerate(SUPPORTED_CONTIGS)}

DECISION_FIELDS = (
    "decision_id",
    "pair_id",
    "sample",
    "phased_vcf_sha256",
    "contig",
    "variant_a",
    "origin_a",
    "variant_b",
    "origin_b",
    "decision",
    "evidence_source",
    "reason",
    "vcf_relation",
    "dna_relation",
)

_VCF_RELATIONS = {"cis", "trans", "unknown"}
_DNA_RELATIONS = {"cis", "trans", "insufficient", "conflicting"}


@dataclass(frozen=True)
class _VcfVariant:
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
            CONTIG_RANK[self.contig],
            self.start,
            self.ref,
            self.alt,
            str(self.origin),
        )


def decide_phase(
    vcf_relation: str,
    dna_relation: str,
) -> tuple[str, str, str]:
    """Return decision, decisive evidence source, and a stable reason code."""

    if vcf_relation not in _VCF_RELATIONS:
        raise ValueError(f"invalid VCF relation: {vcf_relation}")
    if dna_relation not in _DNA_RELATIONS:
        raise ValueError(f"invalid DNA relation: {dna_relation}")

    if dna_relation in {"cis", "trans"}:
        if vcf_relation in {"cis", "trans"}:
            if vcf_relation == dna_relation:
                return (
                    dna_relation.upper(),
                    "VCF_AND_DNA_FRAGMENT",
                    "vcf_dna_concordant",
                )
            return (
                "CONFLICT",
                "VCF_AND_DNA_FRAGMENT",
                "vcf_dna_discordant",
            )
        return dna_relation.upper(), "DNA_FRAGMENT", "dna_fragment_only"

    if dna_relation == "conflicting":
        source = (
            "VCF_AND_DNA_FRAGMENT"
            if vcf_relation in {"cis", "trans"}
            else "DNA_FRAGMENT"
        )
        return "CONFLICT", source, "dna_fragment_conflicting"

    if vcf_relation in {"cis", "trans"}:
        return vcf_relation.upper(), "VCF", "vcf_only_dna_insufficient"
    return "UNKNOWN", "NONE", "no_resolved_phase"


def _load_vcf_variants(path: Path) -> tuple[str, dict[str, _VcfVariant]]:
    if not path.is_file():
        raise ValueError(f"phased VCF is not a file: {path}")

    variants: dict[str, _VcfVariant] = {}
    with pysam.VariantFile(str(path)) as vcf:
        samples = list(vcf.header.samples)
        if len(samples) != 1:
            raise ValueError(f"{path}: expected exactly one sample, found {len(samples)}")
        sample = samples[0]
        for record in vcf:
            if not record.alts or len(record.alts) != 1:
                raise ValueError(
                    f"{path}: phased VCF contains a non-biallelic record at "
                    f"{record.contig}:{record.pos}"
                )
            contig = canonical_contig(record.contig)
            if contig is None:
                raise ValueError(
                    f"{path}: unsupported contig at {record.contig}:{record.pos}"
                )
            raw_origin = record.info.get("M2P_ORIGIN")
            if raw_origin is None:
                raise ValueError(
                    f"{path}: missing M2P_ORIGIN at {record.contig}:{record.pos}"
                )
            try:
                origin = VariantOrigin(str(raw_origin))
            except ValueError as exc:
                raise ValueError(
                    f"{path}: invalid M2P_ORIGIN at {record.contig}:{record.pos}: "
                    f"{raw_origin}"
                ) from exc
            phase_source = str(record.info.get("M2P_PHASE_SOURCE", ""))
            if not phase_source:
                raise ValueError(
                    f"{path}: missing M2P_PHASE_SOURCE at {record.contig}:{record.pos}"
                )
            call = record.samples[sample]
            raw_genotype = tuple(call.get("GT") or ())
            if not raw_genotype or any(allele is None for allele in raw_genotype):
                raise ValueError(f"{path}: missing GT at {record.contig}:{record.pos}")
            genotype = tuple(int(allele) for allele in raw_genotype)
            if any(allele not in {0, 1} for allele in genotype):
                raise ValueError(
                    f"{path}: non-biallelic GT at {record.contig}:{record.pos}"
                )
            phase_set = call.get("PS")
            variant = _VcfVariant(
                contig=contig,
                start=record.start,
                ref=record.ref.upper(),
                alt=record.alts[0].upper(),
                origin=origin,
                genotype=genotype,
                phased=call.phased,
                phase_set=str(phase_set) if phase_set is not None else None,
                phase_source=phase_source,
            )
            if variant.full_key in variants:
                raise ValueError(f"{path}: duplicate phased VCF variant {variant.full_key}")
            variants[variant.full_key] = variant
    return sample, variants


def _canonical_evidence_key(value: str, line_number: int, field: str) -> str:
    try:
        contig, position_text, alleles = value.split(":", 2)
        ref, alt = alleles.split(">", 1)
        position = int(position_text)
    except (AttributeError, TypeError, ValueError) as exc:
        raise ValueError(
            f"phase evidence line {line_number}: invalid {field}: {value!r}"
        ) from exc
    canonical = canonical_contig(contig)
    if canonical is None or position < 1 or not ref or not alt:
        raise ValueError(
            f"phase evidence line {line_number}: invalid {field}: {value!r}"
        )
    return f"{canonical}:{position}:{ref.upper()}>{alt.upper()}"


def _pair_id(
    origin_a: str,
    variant_a: str,
    origin_b: str,
    variant_b: str,
) -> str:
    value = f"{origin_a}:{variant_a}|{origin_b}:{variant_b}"
    return f"PE_{hashlib.sha256(value.encode()).hexdigest()[:16]}"


def _decision_id(sample: str, phased_vcf_sha256: str, pair_id: str) -> str:
    value = f"resolve-phase:v1|{sample}|{phased_vcf_sha256}|{pair_id}"
    return f"PD_{hashlib.sha256(value.encode()).hexdigest()[:16]}"


def _vcf_relation(variant_a: _VcfVariant, variant_b: _VcfVariant) -> str:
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


def _expected_concordance(vcf_relation: str, dna_relation: str) -> str:
    if vcf_relation in {"cis", "trans"} and dna_relation in {"cis", "trans"}:
        return "concordant" if vcf_relation == dna_relation else "discordant"
    return "not_assessable"


def _require_equal(
    row: dict[str, str],
    field: str,
    expected: str,
    line_number: int,
) -> None:
    observed = row[field]
    if observed != expected:
        raise ValueError(
            f"phase evidence line {line_number}: {field} does not match phased VCF "
            f"({observed!r} != {expected!r})"
        )


def _parse_nonnegative_int(
    row: dict[str, str],
    field: str,
    line_number: int,
) -> int:
    try:
        value = int(row[field])
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"phase evidence line {line_number}: invalid integer {field}: "
            f"{row[field]!r}"
        ) from exc
    if value < 0:
        raise ValueError(
            f"phase evidence line {line_number}: {field} must be nonnegative"
        )
    return value


def _validate_dna_summary(
    row: dict[str, str],
    line_number: int,
) -> tuple[int, str]:
    counts = {
        field: _parse_nonnegative_int(row, field, line_number)
        for field in (
            "fragments_considered",
            "callable_fragments",
            "ref_ref",
            "ref_alt",
            "alt_ref",
            "alt_alt",
            "other_or_conflict",
            "no_call",
            "cis_support",
            "trans_support",
            "informative_fragments",
        )
    }
    expected_callable = (
        counts["ref_ref"]
        + counts["ref_alt"]
        + counts["alt_ref"]
        + counts["alt_alt"]
    )
    if counts["callable_fragments"] != expected_callable:
        raise ValueError(
            f"phase evidence line {line_number}: callable_fragments is inconsistent"
        )
    expected_considered = (
        expected_callable + counts["other_or_conflict"] + counts["no_call"]
    )
    if counts["fragments_considered"] != expected_considered:
        raise ValueError(
            f"phase evidence line {line_number}: fragments_considered is inconsistent"
        )
    if counts["cis_support"] != counts["alt_alt"]:
        raise ValueError(
            f"phase evidence line {line_number}: cis_support is inconsistent"
        )
    expected_trans = counts["ref_alt"] + counts["alt_ref"]
    if counts["trans_support"] != expected_trans:
        raise ValueError(
            f"phase evidence line {line_number}: trans_support is inconsistent"
        )
    expected_informative = counts["cis_support"] + counts["trans_support"]
    if counts["informative_fragments"] != expected_informative:
        raise ValueError(
            f"phase evidence line {line_number}: informative_fragments is inconsistent"
        )

    dominant: float | None = None
    if expected_informative:
        dominant = max(counts["cis_support"], counts["trans_support"]) / expected_informative
        try:
            observed_dominant = float(row["dominant_fraction"])
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"phase evidence line {line_number}: invalid dominant_fraction: "
                f"{row['dominant_fraction']!r}"
            ) from exc
        if abs(observed_dominant - dominant) > 0.0000005:
            raise ValueError(
                f"phase evidence line {line_number}: dominant_fraction is inconsistent"
            )
    elif row["dominant_fraction"] != "":
        raise ValueError(
            f"phase evidence line {line_number}: dominant_fraction must be empty "
            "without informative fragments"
        )

    try:
        min_informative = int(row["min_informative_fragments"])
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"phase evidence line {line_number}: invalid min_informative_fragments"
        ) from exc
    try:
        min_dominant = float(row["min_dominant_fraction"])
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"phase evidence line {line_number}: invalid min_dominant_fraction"
        ) from exc
    if min_informative < 1:
        raise ValueError(
            f"phase evidence line {line_number}: min_informative_fragments must be positive"
        )
    if not 0.0 < min_dominant <= 1.0:
        raise ValueError(
            f"phase evidence line {line_number}: min_dominant_fraction is out of range"
        )

    if expected_informative < min_informative:
        expected_relation = "insufficient"
    elif (
        dominant is None
        or counts["cis_support"] == counts["trans_support"]
        or dominant < min_dominant
    ):
        expected_relation = "conflicting"
    else:
        expected_relation = (
            "cis" if counts["cis_support"] > counts["trans_support"] else "trans"
        )
    if row["evidence_relation"] != expected_relation:
        raise ValueError(
            f"phase evidence line {line_number}: evidence_relation is inconsistent "
            f"with fragment counts ({row['evidence_relation']!r} != "
            f"{expected_relation!r})"
        )
    return min_informative, repr(min_dominant)


def _resolve_row(
    row: dict[str, str],
    line_number: int,
    variants: dict[str, _VcfVariant],
    sample: str,
    phased_vcf_sha256: str,
) -> tuple[
    tuple[object, ...],
    dict[str, str],
    frozenset[str],
    tuple[int, str],
]:
    try:
        origin_a = str(VariantOrigin(row["origin_a"]))
        origin_b = str(VariantOrigin(row["origin_b"]))
    except ValueError as exc:
        raise ValueError(
            f"phase evidence line {line_number}: invalid variant origin"
        ) from exc
    variant_a_key = _canonical_evidence_key(row["variant_a"], line_number, "variant_a")
    variant_b_key = _canonical_evidence_key(row["variant_b"], line_number, "variant_b")
    full_key_a = f"{origin_a}:{variant_a_key}"
    full_key_b = f"{origin_b}:{variant_b_key}"
    if full_key_a == full_key_b:
        raise ValueError(
            f"phase evidence line {line_number}: variant pair contains the same allele twice"
        )
    try:
        variant_a = variants[full_key_a]
        variant_b = variants[full_key_b]
    except KeyError as exc:
        raise ValueError(
            f"phase evidence line {line_number}: variant is absent from phased VCF: "
            f"{exc.args[0]}"
        ) from exc
    if not variant_a.is_heterozygous or not variant_b.is_heterozygous:
        raise ValueError(
            f"phase evidence line {line_number}: pair contains a non-heterozygous variant"
        )
    if variant_a.contig != variant_b.contig:
        raise ValueError(
            f"phase evidence line {line_number}: pair spans different contigs"
        )
    if VariantOrigin.SOMATIC not in {variant_a.origin, variant_b.origin}:
        raise ValueError(
            f"phase evidence line {line_number}: pair does not contain a somatic variant"
        )

    _require_equal(row, "sample", sample, line_number)
    _require_equal(
        row,
        "phased_vcf_sha256",
        phased_vcf_sha256,
        line_number,
    )
    canonical_row_contig = canonical_contig(row["contig"])
    if canonical_row_contig != variant_a.contig:
        raise ValueError(
            f"phase evidence line {line_number}: contig does not match variants"
        )
    _require_equal(
        row,
        "gt_a",
        gt_string(variant_a.genotype, variant_a.phased),
        line_number,
    )
    _require_equal(row, "ps_a", variant_a.phase_set or "", line_number)
    _require_equal(row, "phase_source_a", variant_a.phase_source, line_number)
    _require_equal(
        row,
        "gt_b",
        gt_string(variant_b.genotype, variant_b.phased),
        line_number,
    )
    _require_equal(row, "ps_b", variant_b.phase_set or "", line_number)
    _require_equal(row, "phase_source_b", variant_b.phase_source, line_number)

    expected_pair_id = _pair_id(origin_a, variant_a_key, origin_b, variant_b_key)
    if row["pair_id"] != expected_pair_id:
        raise ValueError(
            f"phase evidence line {line_number}: pair_id does not match variant pair"
        )
    vcf_relation = _vcf_relation(variant_a, variant_b)
    _require_equal(row, "vcf_relation", vcf_relation, line_number)
    thresholds = _validate_dna_summary(row, line_number)
    dna_relation = row["evidence_relation"]
    _require_equal(
        row,
        "concordance",
        _expected_concordance(vcf_relation, dna_relation),
        line_number,
    )

    decision, evidence_source, reason = decide_phase(vcf_relation, dna_relation)
    output_row = {
        "decision_id": _decision_id(sample, phased_vcf_sha256, expected_pair_id),
        "pair_id": expected_pair_id,
        "sample": sample,
        "phased_vcf_sha256": phased_vcf_sha256,
        "contig": variant_a.contig,
        "variant_a": variant_a.key,
        "origin_a": origin_a,
        "variant_b": variant_b.key,
        "origin_b": origin_b,
        "decision": decision,
        "evidence_source": evidence_source,
        "reason": reason,
        "vcf_relation": vcf_relation,
        "dna_relation": dna_relation,
    }
    sort_key = (*variant_a.sort_key, *variant_b.sort_key, expected_pair_id)
    return sort_key, output_row, frozenset((full_key_a, full_key_b)), thresholds


def resolve_phase(
    phased_vcf: str | Path,
    phase_evidence: str | Path,
    output: str | Path,
) -> dict[str, object]:
    """Resolve pair-level DNA phase decisions without modifying the phased VCF."""

    phased_vcf = Path(phased_vcf)
    phase_evidence = Path(phase_evidence)
    output = Path(output)
    if not phase_evidence.is_file():
        raise ValueError(f"phase evidence is not a file: {phase_evidence}")
    assert_distinct_outputs((phased_vcf, phase_evidence), (output,))
    sample, variants = _load_vcf_variants(phased_vcf)
    phased_vcf_sha256 = sha256_file(phased_vcf)

    resolved: list[tuple[tuple[object, ...], dict[str, str]]] = []
    seen_pair_ids: set[str] = set()
    seen_pairs: set[frozenset[str]] = set()
    thresholds_seen: set[tuple[int, str]] = set()
    with phase_evidence.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        raw_fieldnames = reader.fieldnames or []
        if len(raw_fieldnames) != len(set(raw_fieldnames)):
            raise ValueError("phase evidence contains duplicate column names")
        fieldnames = set(raw_fieldnames)
        missing = sorted(set(PAIR_FIELDS) - fieldnames)
        if missing:
            raise ValueError(
                "phase evidence is missing required columns: " + ", ".join(missing)
            )
        for line_number, row in enumerate(reader, start=2):
            missing_values = sorted(field for field in PAIR_FIELDS if row.get(field) is None)
            if missing_values:
                raise ValueError(
                    f"phase evidence line {line_number}: missing values for "
                    + ", ".join(missing_values)
                )
            if None in row:
                raise ValueError(
                    f"phase evidence line {line_number}: contains unexpected extra values"
                )
            sort_key, output_row, pair_key, thresholds = _resolve_row(
                row,
                line_number,
                variants,
                sample,
                phased_vcf_sha256,
            )
            pair_id = output_row["pair_id"]
            if pair_id in seen_pair_ids or pair_key in seen_pairs:
                raise ValueError(
                    f"phase evidence line {line_number}: duplicate variant pair {pair_id}"
                )
            seen_pair_ids.add(pair_id)
            seen_pairs.add(pair_key)
            thresholds_seen.add(thresholds)
            resolved.append((sort_key, output_row))
    if len(thresholds_seen) > 1:
        raise ValueError("phase evidence contains inconsistent decision thresholds")

    resolved.sort(key=lambda item: item[0])
    temporary = temporary_path_for(output)
    try:
        with temporary.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=DECISION_FIELDS, delimiter="\t")
            writer.writeheader()
            writer.writerows(row for _, row in resolved)
        os.replace(temporary, output)
    finally:
        temporary.unlink(missing_ok=True)

    decisions = Counter(row["decision"] for _, row in resolved)
    return {
        "pairs": len(resolved),
        "decisions": dict(sorted(decisions.items())),
        "output": str(output),
    }
