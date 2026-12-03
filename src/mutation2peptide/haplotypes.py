from __future__ import annotations

import csv
import hashlib
import re
from collections import deque
from dataclasses import dataclass
from itertools import combinations, product
from pathlib import Path

from .models import PhaseStatus, Variant, VariantOrigin
from .phase_common import PhasedVariant, decision_id, pair_id, vcf_relation
from .phase_resolution import DECISION_FIELDS, decide_phase
from .variants import canonical_contig, variant_sort_key

_SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")
DEFAULT_MAX_UNKNOWN_VARIANTS = 4
DEFAULT_MAX_HAPLOTYPE_COMBINATIONS = 16


@dataclass(frozen=True)
class PhaseDecision:
    decision_id: str
    pair_id: str
    sample: str
    phased_vcf_sha256: str
    contig: str
    variant_a: str
    origin_a: str
    variant_b: str
    origin_b: str
    decision: str
    evidence_source: str
    reason: str
    vcf_relation: str
    dna_relation: str

    @property
    def full_key_a(self) -> str:
        return f"{self.origin_a}:{self.variant_a}"

    @property
    def full_key_b(self) -> str:
        return f"{self.origin_b}:{self.variant_b}"

    @property
    def pair_key(self) -> frozenset[str]:
        return frozenset((self.full_key_a, self.full_key_b))


@dataclass(frozen=True)
class PhaseDecisionSet:
    sample: str
    phased_vcf_sha256: str | None
    decisions_by_pair: dict[frozenset[str], PhaseDecision]
    decisions: tuple[PhaseDecision, ...]


@dataclass(frozen=True)
class HaplotypeGroup:
    haplotype: str
    phase_set: str | None
    somatic_variants: list[Variant]
    germline_variants: list[Variant]
    phase_status: PhaseStatus
    warnings: tuple[str, ...] = ()
    phase_decision_ids: tuple[str, ...] = ()


@dataclass(frozen=True)
class HaplotypePlan:
    groups: list[HaplotypeGroup]
    heterozygous_variant_count: int
    phase_component_count: int
    enumerated: bool
    combinatorial_limit_exceeded: bool
    haplotype_combinations_required: int


def _variant_full_key(variant: Variant) -> str:
    contig = canonical_contig(variant.contig) or variant.contig
    return (
        f"{variant.origin}:{contig}:{variant.start + 1}:"
        f"{variant.ref.upper()}>{variant.alt.upper()}"
    )


def _as_phased_variant(variant: Variant) -> PhasedVariant:
    contig = canonical_contig(variant.contig) or variant.contig
    if any(allele is None for allele in variant.genotype):
        genotype: tuple[int, ...] = ()
    else:
        genotype = tuple(int(allele) for allele in variant.genotype if allele is not None)
    return PhasedVariant(
        contig=contig,
        start=variant.start,
        ref=variant.ref.upper(),
        alt=variant.alt.upper(),
        origin=variant.origin,
        genotype=genotype,
        phased=variant.phased,
        phase_set=variant.phase_set,
        phase_source=variant.phase_source or "unknown",
    )


def _canonical_variant_key(value: str, line_number: int, field: str) -> str:
    try:
        contig, position_text, alleles = value.split(":", 2)
        ref, alt = alleles.split(">", 1)
        position = int(position_text)
    except (AttributeError, TypeError, ValueError) as exc:
        raise ValueError(
            f"phase decisions line {line_number}: invalid {field}: {value!r}"
        ) from exc
    canonical = canonical_contig(contig)
    if canonical is None or position < 1 or not ref or not alt:
        raise ValueError(
            f"phase decisions line {line_number}: invalid {field}: {value!r}"
        )
    return f"{canonical}:{position}:{ref.upper()}>{alt.upper()}"


def load_phase_decisions(
    path: str | Path,
    variants: list[Variant],
    sample: str,
    expected_phased_vcf_sha256: str | None = None,
) -> PhaseDecisionSet:
    """Load and validate resolve-phase decisions against build input variants."""

    decisions_path = Path(path)
    if not decisions_path.is_file():
        raise ValueError(f"phase decisions is not a file: {decisions_path}")

    by_full_key = {_variant_full_key(variant): variant for variant in variants}
    normalized_expected_sha = (
        expected_phased_vcf_sha256.lower() if expected_phased_vcf_sha256 is not None else None
    )

    decisions: list[PhaseDecision] = []
    decisions_by_pair: dict[frozenset[str], PhaseDecision] = {}
    seen_decision_ids: set[str] = set()
    seen_pair_ids: set[str] = set()
    seen_sha256: str | None = None

    with decisions_path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        raw_fieldnames = reader.fieldnames or []
        if len(raw_fieldnames) != len(set(raw_fieldnames)):
            raise ValueError("phase decisions contains duplicate column names")
        missing = sorted(set(DECISION_FIELDS) - set(raw_fieldnames))
        if missing:
            raise ValueError(
                "phase decisions is missing required columns: " + ", ".join(missing)
            )
        for line_number, row in enumerate(reader, start=2):
            missing_values = sorted(field for field in DECISION_FIELDS if row.get(field) is None)
            if missing_values:
                raise ValueError(
                    f"phase decisions line {line_number}: missing values for "
                    + ", ".join(missing_values)
                )
            if None in row:
                raise ValueError(
                    f"phase decisions line {line_number}: contains unexpected extra values"
                )
            if row["sample"] != sample:
                raise ValueError(
                    f"phase decisions line {line_number}: sample {row['sample']!r} "
                    f"does not match VCF sample {sample!r}"
                )
            raw_sha = row["phased_vcf_sha256"]
            if not _SHA256_RE.match(raw_sha):
                raise ValueError(
                    f"phase decisions line {line_number}: invalid phased_vcf_sha256: {raw_sha!r}"
                )
            row_sha = raw_sha.lower()
            if normalized_expected_sha is not None and row_sha != normalized_expected_sha:
                raise ValueError(
                    f"phase decisions line {line_number}: phased_vcf_sha256 {row_sha!r} "
                    f"does not match annotated VCF header {normalized_expected_sha!r}"
                )
            if seen_sha256 is None:
                seen_sha256 = row_sha
            elif row_sha != seen_sha256:
                raise ValueError(
                    f"phase decisions line {line_number}: inconsistent phased_vcf_sha256"
                )

            try:
                origin_a = VariantOrigin(row["origin_a"])
                origin_b = VariantOrigin(row["origin_b"])
            except ValueError as exc:
                raise ValueError(
                    f"phase decisions line {line_number}: invalid variant origin"
                ) from exc
            if VariantOrigin.SOMATIC not in {origin_a, origin_b}:
                raise ValueError(
                    f"phase decisions line {line_number}: pair does not contain a somatic variant"
                )

            variant_a_key = _canonical_variant_key(row["variant_a"], line_number, "variant_a")
            variant_b_key = _canonical_variant_key(row["variant_b"], line_number, "variant_b")
            full_key_a = f"{origin_a}:{variant_a_key}"
            full_key_b = f"{origin_b}:{variant_b_key}"
            if full_key_a == full_key_b:
                raise ValueError(
                    f"phase decisions line {line_number}: variant pair contains the same allele"
                )
            try:
                var_a = by_full_key[full_key_a]
                var_b = by_full_key[full_key_b]
            except KeyError as exc:
                raise ValueError(
                    f"phase decisions line {line_number}: variant is absent from annotated VCF: "
                    f"{exc.args[0]}"
                ) from exc
            if not var_a.is_heterozygous or not var_b.is_heterozygous:
                raise ValueError(
                    f"phase decisions line {line_number}: pair contains a non-heterozygous variant"
                )
            contig_a = canonical_contig(var_a.contig) or var_a.contig
            contig_b = canonical_contig(var_b.contig) or var_b.contig
            if contig_a != contig_b:
                raise ValueError(
                    f"phase decisions line {line_number}: pair spans different contigs"
                )
            if canonical_contig(row["contig"]) != contig_a:
                raise ValueError(
                    f"phase decisions line {line_number}: contig does not match variants"
                )

            expected_pair = pair_id(str(origin_a), variant_a_key, str(origin_b), variant_b_key)
            if row["pair_id"] != expected_pair:
                raise ValueError(
                    f"phase decisions line {line_number}: pair_id does not match variant pair"
                )
            expected_decision = decision_id(sample, row_sha, expected_pair)
            if row["decision_id"] != expected_decision:
                raise ValueError(
                    f"phase decisions line {line_number}: decision_id does not match inputs"
                )

            expected_vcf_rel = vcf_relation(_as_phased_variant(var_a), _as_phased_variant(var_b))
            if row["vcf_relation"] != expected_vcf_rel:
                raise ValueError(
                    f"phase decisions line {line_number}: vcf_relation does not match "
                    f"annotated VCF ({row['vcf_relation']!r} != {expected_vcf_rel!r})"
                )
            expected_call, expected_source, expected_reason = decide_phase(
                expected_vcf_rel, row["dna_relation"]
            )
            if (row["decision"], row["evidence_source"], row["reason"]) != (
                expected_call,
                expected_source,
                expected_reason,
            ):
                raise ValueError(
                    f"phase decisions line {line_number}: decision fields do not match "
                    f"resolve-phase rules"
                )

            pair_key = frozenset((full_key_a, full_key_b))
            if (
                row["decision_id"] in seen_decision_ids
                or expected_pair in seen_pair_ids
                or pair_key in decisions_by_pair
            ):
                raise ValueError(
                    f"phase decisions line {line_number}: duplicate variant pair {expected_pair}"
                )
            seen_decision_ids.add(row["decision_id"])
            seen_pair_ids.add(expected_pair)

            record = PhaseDecision(
                decision_id=row["decision_id"],
                pair_id=expected_pair,
                sample=sample,
                phased_vcf_sha256=row_sha,
                contig=contig_a,
                variant_a=variant_a_key,
                origin_a=str(origin_a),
                variant_b=variant_b_key,
                origin_b=str(origin_b),
                decision=row["decision"],
                evidence_source=row["evidence_source"],
                reason=row["reason"],
                vcf_relation=expected_vcf_rel,
                dna_relation=row["dna_relation"],
            )
            decisions.append(record)
            decisions_by_pair[pair_key] = record

    return PhaseDecisionSet(
        sample=sample,
        phased_vcf_sha256=seen_sha256 or normalized_expected_sha,
        decisions_by_pair=decisions_by_pair,
        decisions=tuple(decisions),
    )


def _sort_groups(groups: list[HaplotypeGroup]) -> list[HaplotypeGroup]:
    groups.sort(
        key=lambda group: (
            group.haplotype,
            group.phase_set or "",
            tuple(variant.key for variant in group.somatic_variants),
            tuple(variant.key for variant in group.germline_variants),
        )
    )
    return groups


def _side_has_somatic_seed(
    side: set[str],
    het_by_fk: dict[str, Variant],
    effective_seed_keys: set[str],
) -> bool:
    return any(
        het_by_fk[fk].origin is VariantOrigin.SOMATIC
        and het_by_fk[fk].key in effective_seed_keys
        for fk in side
    )


def _group_from_selected_fks(
    haplotype: str,
    phase_set: str | None,
    selected_fks: set[str],
    het_by_fk: dict[str, Variant],
    homozygous_somatic: list[Variant],
    homozygous_germline: list[Variant],
    phase_status: PhaseStatus,
    warnings: tuple[str, ...],
    phase_decision_ids: tuple[str, ...],
    *,
    include_het_somatic: bool = True,
) -> HaplotypeGroup:
    side_variants = [het_by_fk[fk] for fk in selected_fks]
    selected_somatic = (
        sorted(
            {
                *homozygous_somatic,
                *[
                    variant
                    for variant in side_variants
                    if variant.origin is VariantOrigin.SOMATIC
                ],
            },
            key=variant_sort_key,
        )
        if include_het_somatic
        else list(homozygous_somatic)
    )
    selected_germline = sorted(
        {
            *homozygous_germline,
            *[
                variant
                for variant in side_variants
                if variant.origin is VariantOrigin.GERMLINE
            ],
        },
        key=variant_sort_key,
    )
    return HaplotypeGroup(
        haplotype=haplotype,
        phase_set=phase_set,
        somatic_variants=selected_somatic,
        germline_variants=selected_germline,
        phase_status=phase_status,
        warnings=warnings,
        phase_decision_ids=phase_decision_ids,
    )


def _required_haplotype_combinations(
    resolved_components: list[tuple[set[str], set[str], set[str], set[str], bool]],
    het_by_fk: dict[str, Variant],
    effective_seed_keys: set[str],
    has_het_somatic_seed: bool,
    has_hom_somatic_seed: bool,
) -> int:
    component_count = len(resolved_components)
    if component_count == 0:
        return 1 if has_hom_somatic_seed else 0
    if not has_het_somatic_seed:
        return (1 << component_count) if has_hom_somatic_seed else 0
    empty_components = 0
    for side_0, side_1, _, _, _ in resolved_components:
        has_0 = _side_has_somatic_seed(side_0, het_by_fk, effective_seed_keys)
        has_1 = _side_has_somatic_seed(side_1, het_by_fk, effective_seed_keys)
        if has_0 and has_1:
            return 1 << component_count
        if not has_0 and not has_1:
            empty_components += 1
    return (1 << component_count) - (1 << empty_components)


def _has_overlapping_variants(variants: list[Variant]) -> bool:
    if len(variants) < 2:
        return False
    ordered = sorted(variants, key=lambda item: (item.contig, item.start, item.end))
    for first, second in zip(ordered, ordered[1:], strict=False):
        if first.contig == second.contig and first.interval.overlaps(second.interval):
            return True
    return False


def _enumerate_component_combinations(
    resolved_components: list[tuple[set[str], set[str], set[str], set[str], bool]],
    het_by_fk: dict[str, Variant],
    homozygous_somatic: list[Variant],
    homozygous_germline: list[Variant],
    effective_seed_keys: set[str],
    has_het_somatic_seed: bool,
    has_hom_somatic_seed: bool,
    *,
    conflicted: bool,
    decision_ids: tuple[str, ...],
) -> list[HaplotypeGroup]:
    if not has_het_somatic_seed and not has_hom_somatic_seed:
        return []
    component_count = len(resolved_components)
    base_warnings = ("phase_ambiguous", "phase_conflict") if conflicted else ("phase_ambiguous",)
    groups: list[HaplotypeGroup] = []
    skipped_overlap = False
    for tail in product((0, 1), repeat=component_count - 1):
        bits = (0, *tail)
        if component_count == 2:
            prefix = "ambiguous:cis" if bits == (0, 0) else "ambiguous:trans"
        else:
            config = "".join(str(bit) for bit in bits)
            prefix = f"ambiguous:cfg{config}"
        hap1_fks: set[str] = set()
        hap2_fks: set[str] = set()
        for (side_0, side_1, _, _, _), bit in zip(resolved_components, bits, strict=True):
            if bit == 0:
                hap1_fks.update(side_0)
                hap2_fks.update(side_1)
            else:
                hap1_fks.update(side_1)
                hap2_fks.update(side_0)
        for label, side_fks in ((f"{prefix}:hap1", hap1_fks), (f"{prefix}:hap2", hap2_fks)):
            if has_het_somatic_seed and not _side_has_somatic_seed(
                side_fks, het_by_fk, effective_seed_keys
            ):
                continue
            candidate_group = _group_from_selected_fks(
                haplotype=label,
                phase_set=None,
                selected_fks=side_fks,
                het_by_fk=het_by_fk,
                homozygous_somatic=homozygous_somatic,
                homozygous_germline=homozygous_germline,
                phase_status=PhaseStatus.AMBIGUOUS,
                warnings=base_warnings,
                phase_decision_ids=decision_ids,
                include_het_somatic=has_het_somatic_seed,
            )
            if _has_overlapping_variants(
                [*candidate_group.somatic_variants, *candidate_group.germline_variants]
            ):
                skipped_overlap = True
                continue
            groups.append(candidate_group)
    if skipped_overlap and groups:
        overlap_warnings = (*base_warnings, "overlapping_alleles_trans_only")
        groups = [
            HaplotypeGroup(
                haplotype=group.haplotype,
                phase_set=group.phase_set,
                somatic_variants=group.somatic_variants,
                germline_variants=group.germline_variants,
                phase_status=group.phase_status,
                warnings=overlap_warnings,
                phase_decision_ids=group.phase_decision_ids,
            )
            for group in groups
        ]
    return _sort_groups(groups)


def _build_adj(
    nodes: set[str],
    edges: dict[frozenset[str], str],
) -> dict[str, list[tuple[str, str]]]:
    adjacency: dict[str, list[tuple[str, str]]] = {node: [] for node in nodes}
    for pair_key, relation in edges.items():
        first, second = sorted(pair_key)
        if first in nodes and second in nodes:
            adjacency[first].append((second, relation))
            adjacency[second].append((first, relation))
    for neighbors in adjacency.values():
        neighbors.sort()
    return adjacency


def _connected_components(
    ordered_nodes: list[str],
    adjacency: dict[str, list[tuple[str, str]]],
) -> list[set[str]]:
    visited: set[str] = set()
    components: list[set[str]] = []
    for start in ordered_nodes:
        if start in visited:
            continue
        component: set[str] = {start}
        queue = deque([start])
        visited.add(start)
        while queue:
            current = queue.popleft()
            for neighbor, _ in adjacency[current]:
                if neighbor not in visited:
                    visited.add(neighbor)
                    component.add(neighbor)
                    queue.append(neighbor)
        components.append(component)
    return components


def _try_bipartition(
    component: set[str],
    adjacency: dict[str, list[tuple[str, str]]],
    conflict_pairs: set[frozenset[str]],
    sort_key_fn,
) -> tuple[set[str], set[str]] | None:
    if any(pair <= component for pair in conflict_pairs):
        return None
    start = min(component, key=sort_key_fn)
    color: dict[str, int] = {start: 0}
    queue = deque([start])
    while queue:
        current = queue.popleft()
        for neighbor, relation in adjacency[current]:
            if neighbor not in component:
                continue
            expected = color[current] if relation == "CIS" else 1 - color[current]
            if neighbor in color:
                if color[neighbor] != expected:
                    return None
            else:
                color[neighbor] = expected
                queue.append(neighbor)
    side_0 = {node for node, side in color.items() if side == 0}
    side_1 = {node for node, side in color.items() if side == 1}
    return side_0, side_1


def _single_alt_haplotype(variant: Variant) -> int | None:
    return variant.alt_haplotypes[0] if len(variant.alt_haplotypes) == 1 else None


def _label_component(
    side_0: set[str],
    side_1: set[str],
    comp_nodes: set[str],
    conflicted: bool,
    het_by_fk: dict[str, Variant],
) -> tuple[str, str, str | None, set[str], set[str]]:
    phase_sets = {het_by_fk[fk].phase_set for fk in comp_nodes}
    all_phased = all(
        het_by_fk[fk].phased
        and het_by_fk[fk].phase_set is not None
        and _single_alt_haplotype(het_by_fk[fk]) is not None
        for fk in comp_nodes
    )
    shared_ps = next(iter(phase_sets)) if all_phased and len(phase_sets) == 1 else None
    if shared_ps is not None and not conflicted:
        h0_set = {_single_alt_haplotype(het_by_fk[fk]) for fk in side_0}
        h1_set = {_single_alt_haplotype(het_by_fk[fk]) for fk in side_1}
        if len(h0_set) == 1 and (
            not h1_set or (len(h1_set) == 1 and h0_set != h1_set)
        ):
            h0 = next(iter(h0_set))
            h1 = next(iter(h1_set)) if h1_set else (1 - int(h0))
            return f"hap{int(h0) + 1}", f"hap{int(h1) + 1}", shared_ps, side_0, side_1

    if len(comp_nodes) == 1:
        only_variant = het_by_fk[next(iter(comp_nodes))]
        return (
            f"unknown:{only_variant.key}",
            f"unknown:{only_variant.key}:trans",
            None,
            side_0,
            side_1,
        )

    min_fk = min(comp_nodes, key=lambda fk: variant_sort_key(het_by_fk[fk]))
    if min_fk in side_1:
        side_0, side_1 = side_1, side_0
    comp_hash = hashlib.sha256(",".join(sorted(comp_nodes)).encode()).hexdigest()[:12]
    return (
        f"decision:{comp_hash}:hap1",
        f"decision:{comp_hash}:hap2",
        shared_ps if not conflicted else None,
        side_0,
        side_1,
    )


def _emit_component_groups(
    resolved_components: list[tuple[set[str], set[str], set[str], set[str], bool]],
    het_variants: list[Variant],
    het_by_fk: dict[str, Variant],
    homozygous_somatic: list[Variant],
    homozygous_germline: list[Variant],
    local_decisions: dict[frozenset[str], PhaseDecision],
    conflict_pairs: set[frozenset[str]],
    effective_seed_keys: set[str],
    has_het_somatic_seed: bool,
    has_hom_somatic_seed: bool,
    *,
    status_override: PhaseStatus | None = None,
    extra_warning: str | None = None,
) -> list[HaplotypeGroup]:
    groups: list[HaplotypeGroup] = []
    if has_het_somatic_seed:
        for side_0, side_1, comp_nodes, scope_nodes, conflicted in resolved_components:
            label_0, label_1, group_ps, side_0, side_1 = _label_component(
                side_0, side_1, comp_nodes, conflicted, het_by_fk
            )
            decision_ids = tuple(
                sorted(
                    {
                        decision.decision_id
                        for decision in local_decisions.values()
                        if decision.pair_key & scope_nodes
                    }
                )
            )
            warnings = tuple(
                dict.fromkeys(
                    [
                        *((extra_warning,) if extra_warning else ()),
                        *(("phase_conflict",) if conflicted else ()),
                    ]
                )
            )
            status = (
                status_override
                if status_override is not None
                else (
                    PhaseStatus.INCOMPLETE
                    if conflicted or len(comp_nodes) < len(het_by_fk)
                    else PhaseStatus.COMPLETE
                )
            )
            for label, side in ((label_0, side_0), (label_1, side_1)):
                if not _side_has_somatic_seed(side, het_by_fk, effective_seed_keys):
                    continue
                groups.append(
                    _group_from_selected_fks(
                        haplotype=label,
                        phase_set=group_ps,
                        selected_fks=side,
                        het_by_fk=het_by_fk,
                        homozygous_somatic=homozygous_somatic,
                        homozygous_germline=homozygous_germline,
                        phase_status=status,
                        warnings=warnings,
                        phase_decision_ids=decision_ids,
                    )
                )
    elif has_hom_somatic_seed:
        for side_0, side_1, comp_nodes, scope_nodes, conflicted in resolved_components:
            label_0, label_1, group_ps, side_0, side_1 = _label_component(
                side_0, side_1, comp_nodes, conflicted, het_by_fk
            )
            if not (len(comp_nodes) >= 2 or (not conflicted and group_ps is not None)):
                continue
            decision_ids = tuple(
                sorted(
                    {
                        decision.decision_id
                        for decision in local_decisions.values()
                        if decision.pair_key & scope_nodes
                    }
                )
            )
            warnings = tuple(
                dict.fromkeys(
                    [
                        *((extra_warning,) if extra_warning else ()),
                        *(("phase_conflict",) if conflicted else ()),
                    ]
                )
            )
            status = (
                status_override
                if status_override is not None
                else (
                    PhaseStatus.INCOMPLETE
                    if conflicted or len(comp_nodes) < len(het_by_fk)
                    else PhaseStatus.COMPLETE
                )
            )
            for label, side in ((label_0, side_0), (label_1, side_1)):
                groups.append(
                    _group_from_selected_fks(
                        haplotype=label,
                        phase_set=group_ps,
                        selected_fks=side,
                        het_by_fk=het_by_fk,
                        homozygous_somatic=homozygous_somatic,
                        homozygous_germline=homozygous_germline,
                        phase_status=status,
                        warnings=warnings,
                        phase_decision_ids=decision_ids,
                        include_het_somatic=False,
                    )
                )
        if not groups:
            decision_ids = tuple(
                sorted({decision.decision_id for decision in local_decisions.values()})
            )
            warnings = tuple(
                dict.fromkeys(
                    [
                        *((extra_warning,) if extra_warning else ()),
                        *(("phase_conflict",) if conflict_pairs else ()),
                    ]
                )
            )
            status = (
                status_override
                if status_override is not None
                else (PhaseStatus.INCOMPLETE if het_variants else PhaseStatus.COMPLETE)
            )
            groups.append(
                HaplotypeGroup(
                    haplotype="all",
                    phase_set=None,
                    somatic_variants=list(homozygous_somatic),
                    germline_variants=list(homozygous_germline),
                    phase_status=status,
                    warnings=warnings,
                    phase_decision_ids=decision_ids,
                )
            )
    return _sort_groups(groups)


def resolve_phase_components(
    variants: list[Variant],
    decisions: PhaseDecisionSet | None = None,
) -> tuple[
    list[Variant],
    dict[str, Variant],
    list[tuple[set[str], set[str], set[str], set[str], bool]],
    dict[frozenset[str], PhaseDecision],
    set[frozenset[str]],
]:
    """Resolve heterozygous variants into phased two-sided components across VCF and decisions."""

    het_variants = sorted(
        [variant for variant in variants if variant.is_heterozygous],
        key=variant_sort_key,
    )
    het_by_fk = {_variant_full_key(variant): variant for variant in het_variants}
    ordered_het_fks = list(het_by_fk)

    local_decisions = (
        {
            pair_key: decision
            for pair_key, decision in decisions.decisions_by_pair.items()
            if pair_key.issubset(het_by_fk)
        }
        if decisions is not None
        else {}
    )
    conflict_pairs = {
        pair_key
        for pair_key, decision in local_decisions.items()
        if decision.decision == "CONFLICT"
    }
    conflict_fks = {fk for pair_key in conflict_pairs for fk in pair_key}

    decision_edges: dict[frozenset[str], str] = {
        pair_key: decision.decision
        for pair_key, decision in local_decisions.items()
        if decision.decision in {"CIS", "TRANS"}
    }
    vcf_edges: dict[frozenset[str], str] = {}
    for first_fk, second_fk in combinations(ordered_het_fks, 2):
        pair_key = frozenset((first_fk, second_fk))
        if pair_key in local_decisions:
            continue
        relation = vcf_relation(
            _as_phased_variant(het_by_fk[first_fk]),
            _as_phased_variant(het_by_fk[second_fk]),
        )
        if relation in {"cis", "trans"}:
            vcf_edges[pair_key] = relation.upper()

    combined_edges = {**vcf_edges, **decision_edges}
    combined_adj = _build_adj(set(het_by_fk), combined_edges)
    sort_fk = lambda fk: variant_sort_key(het_by_fk[fk])  # noqa: E731

    resolved_components: list[tuple[set[str], set[str], set[str], set[str], bool]] = []
    for component in _connected_components(ordered_het_fks, combined_adj):
        bipart = _try_bipartition(component, combined_adj, conflict_pairs, sort_fk)
        if bipart is not None:
            side_0, side_1 = bipart
            resolved_components.append(
                (side_0, side_1, component, component, bool(component & conflict_fks))
            )
            continue

        comp_decision_adj = _build_adj(component, decision_edges)
        comp_ordered = [fk for fk in ordered_het_fks if fk in component]
        for sub in _connected_components(comp_ordered, comp_decision_adj):
            sub_bipart = _try_bipartition(sub, comp_decision_adj, conflict_pairs, sort_fk)
            if sub_bipart is not None:
                side_0, side_1 = sub_bipart
                resolved_components.append((side_0, side_1, sub, sub, True))
            else:
                for node in [fk for fk in ordered_het_fks if fk in sub]:
                    resolved_components.append(({node}, set(), {node}, sub, True))

    resolved_components.sort(key=lambda item: sort_fk(min(item[2], key=sort_fk)))
    return het_variants, het_by_fk, resolved_components, local_decisions, conflict_pairs


def plan_candidate_haplotypes(
    somatic: list[Variant],
    germline: list[Variant],
    seed_keys: set[str] | None = None,
    decisions: PhaseDecisionSet | None = None,
    *,
    max_unknown_variants: int = DEFAULT_MAX_UNKNOWN_VARIANTS,
    max_haplotype_combinations: int = DEFAULT_MAX_HAPLOTYPE_COMBINATIONS,
) -> HaplotypePlan:
    """Plan deterministic candidate haplotypes with bounded unknown-phase enumeration."""

    if max_unknown_variants < 0:
        raise ValueError("max_unknown_variants must be >= 0")
    if max_haplotype_combinations < 1:
        raise ValueError("max_haplotype_combinations must be >= 1")

    effective_seed_keys = seed_keys if seed_keys is not None else {v.key for v in somatic}
    seed_somatic = [variant for variant in somatic if variant.key in effective_seed_keys]
    homozygous_somatic = sorted(
        [variant for variant in somatic if variant.is_homozygous_alt], key=variant_sort_key
    )
    homozygous_germline = sorted(
        [variant for variant in germline if variant.is_homozygous_alt], key=variant_sort_key
    )
    (
        het_variants,
        het_by_fk,
        resolved_components,
        local_decisions,
        conflict_pairs,
    ) = resolve_phase_components([*somatic, *germline], decisions)

    has_het_somatic_seed = any(
        variant.origin is VariantOrigin.SOMATIC and variant.key in effective_seed_keys
        for variant in het_variants
    )
    has_hom_somatic_seed = any(variant.is_homozygous_alt for variant in seed_somatic)
    component_count = len(resolved_components)

    if component_count >= 2:
        required_combinations = _required_haplotype_combinations(
            resolved_components,
            het_by_fk,
            effective_seed_keys,
            has_het_somatic_seed,
            has_hom_somatic_seed,
        )
        within_bounds = (
            len(het_variants) <= max_unknown_variants
            and required_combinations <= max_haplotype_combinations
        )
        if within_bounds:
            conflicted = any(component[4] for component in resolved_components)
            decision_ids = tuple(
                sorted({decision.decision_id for decision in local_decisions.values()})
            )
            groups = _enumerate_component_combinations(
                resolved_components,
                het_by_fk,
                homozygous_somatic,
                homozygous_germline,
                effective_seed_keys,
                has_het_somatic_seed,
                has_hom_somatic_seed,
                conflicted=conflicted,
                decision_ids=decision_ids,
            )
            return HaplotypePlan(
                groups=groups,
                heterozygous_variant_count=len(het_variants),
                phase_component_count=component_count,
                enumerated=True,
                combinatorial_limit_exceeded=False,
                haplotype_combinations_required=required_combinations,
            )

        groups = _emit_component_groups(
            resolved_components,
            het_variants,
            het_by_fk,
            homozygous_somatic,
            homozygous_germline,
            local_decisions,
            conflict_pairs,
            effective_seed_keys,
            has_het_somatic_seed,
            has_hom_somatic_seed,
            status_override=PhaseStatus.COMBINATORIAL_LIMIT,
            extra_warning="COMBINATORIAL_LIMIT",
        )
        return HaplotypePlan(
            groups=groups,
            heterozygous_variant_count=len(het_variants),
            phase_component_count=component_count,
            enumerated=False,
            combinatorial_limit_exceeded=True,
            haplotype_combinations_required=required_combinations,
        )

    groups = _emit_component_groups(
        resolved_components,
        het_variants,
        het_by_fk,
        homozygous_somatic,
        homozygous_germline,
        local_decisions,
        conflict_pairs,
        effective_seed_keys,
        has_het_somatic_seed,
        has_hom_somatic_seed,
    )
    return HaplotypePlan(
        groups=groups,
        heterozygous_variant_count=len(het_variants),
        phase_component_count=component_count,
        enumerated=False,
        combinatorial_limit_exceeded=False,
        haplotype_combinations_required=len(groups),
    )


def group_candidate_haplotypes(
    somatic: list[Variant],
    germline: list[Variant],
    seed_keys: set[str] | None = None,
    decisions: PhaseDecisionSet | None = None,
    *,
    max_unknown_variants: int = DEFAULT_MAX_UNKNOWN_VARIANTS,
    max_haplotype_combinations: int = DEFAULT_MAX_HAPLOTYPE_COMBINATIONS,
) -> list[HaplotypeGroup]:
    """Group transcript somatic/germline variants into candidate haplotypes."""

    return plan_candidate_haplotypes(
        somatic,
        germline,
        seed_keys,
        decisions=decisions,
        max_unknown_variants=max_unknown_variants,
        max_haplotype_combinations=max_haplotype_combinations,
    ).groups
