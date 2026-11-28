from __future__ import annotations

import csv
import hashlib
import re
from collections import deque
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

from .models import PhaseStatus, Variant, VariantOrigin
from .phase_common import PhasedVariant, decision_id, pair_id, vcf_relation
from .phase_resolution import DECISION_FIELDS, decide_phase
from .variants import canonical_contig, variant_sort_key

_SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")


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


def _enumerate_two_unresolved_heterozygous(
    pair_variants: list[Variant],
    homozygous_somatic: list[Variant],
    homozygous_germline: list[Variant],
    seed_somatic: list[Variant],
    effective_seed_keys: set[str],
    *,
    conflicted: bool,
    decision_ids: tuple[str, ...],
) -> list[HaplotypeGroup]:
    first, second = pair_variants
    hypotheses = (
        ("ambiguous:cis:hap1", [first, second]),
        ("ambiguous:cis:hap2", []),
        ("ambiguous:trans:hap1", [first]),
        ("ambiguous:trans:hap2", [second]),
    )
    warnings = ("phase_ambiguous", "phase_conflict") if conflicted else ("phase_ambiguous",)
    has_het_somatic_seed = any(
        variant.origin is VariantOrigin.SOMATIC and variant.key in effective_seed_keys
        for variant in pair_variants
    )
    groups: list[HaplotypeGroup] = []
    if has_het_somatic_seed:
        for label, side in hypotheses:
            if not any(
                variant.origin is VariantOrigin.SOMATIC
                and variant.key in effective_seed_keys
                for variant in side
            ):
                continue
            selected_somatic = sorted(
                {
                    *homozygous_somatic,
                    *[
                        variant
                        for variant in side
                        if variant.origin is VariantOrigin.SOMATIC
                    ],
                },
                key=variant_sort_key,
            )
            selected_germline = sorted(
                {
                    *homozygous_germline,
                    *[
                        variant
                        for variant in side
                        if variant.origin is VariantOrigin.GERMLINE
                    ],
                },
                key=variant_sort_key,
            )
            groups.append(
                HaplotypeGroup(
                    haplotype=label,
                    phase_set=None,
                    somatic_variants=selected_somatic,
                    germline_variants=selected_germline,
                    phase_status=PhaseStatus.AMBIGUOUS,
                    warnings=warnings,
                    phase_decision_ids=decision_ids,
                )
            )
    elif any(variant.is_homozygous_alt for variant in seed_somatic):
        for label, side in hypotheses:
            selected_germline = sorted(
                {
                    *homozygous_germline,
                    *[
                        variant
                        for variant in side
                        if variant.origin is VariantOrigin.GERMLINE
                    ],
                },
                key=variant_sort_key,
            )
            groups.append(
                HaplotypeGroup(
                    haplotype=label,
                    phase_set=None,
                    somatic_variants=list(homozygous_somatic),
                    germline_variants=selected_germline,
                    phase_status=PhaseStatus.AMBIGUOUS,
                    warnings=warnings,
                    phase_decision_ids=decision_ids,
                )
            )
    groups.sort(
        key=lambda group: (
            group.haplotype,
            group.phase_set or "",
            tuple(variant.key for variant in group.somatic_variants),
            tuple(variant.key for variant in group.germline_variants),
        )
    )
    return groups


def _group_vcf_only(
    somatic: list[Variant],
    germline: list[Variant],
    seed_keys: set[str],
) -> list[HaplotypeGroup]:
    seed_somatic = [variant for variant in somatic if variant.key in seed_keys]
    homozygous = sorted(
        [variant for variant in somatic if variant.is_homozygous_alt], key=variant_sort_key
    )
    all_heterozygous = sorted(
        [variant for variant in [*somatic, *germline] if variant.is_heterozygous],
        key=variant_sort_key,
    )
    if len(all_heterozygous) == 2:
        relation = vcf_relation(
            _as_phased_variant(all_heterozygous[0]),
            _as_phased_variant(all_heterozygous[1]),
        )
        if relation == "unknown":
            homozygous_germline = sorted(
                [variant for variant in germline if variant.is_homozygous_alt],
                key=variant_sort_key,
            )
            return _enumerate_two_unresolved_heterozygous(
                all_heterozygous,
                homozygous,
                homozygous_germline,
                seed_somatic,
                seed_keys,
                conflicted=False,
                decision_ids=(),
            )
    heterozygous_seeds = [variant for variant in seed_somatic if not variant.is_homozygous_alt]
    seeds: dict[tuple[str, str | None, int | None], list[Variant]] = {}
    for variant in heterozygous_seeds:
        if variant.phased and variant.phase_set is not None and variant.alt_haplotypes:
            for haplotype in variant.alt_haplotypes:
                key = (f"hap{haplotype + 1}", variant.phase_set, haplotype)
                seeds.setdefault(key, []).append(variant)
        else:
            key = (f"unknown:{variant.key}", None, None)
            seeds[key] = [variant]
    if not seeds and any(variant.is_homozygous_alt for variant in seed_somatic):
        phased_context = [
            variant
            for variant in [*somatic, *germline]
            if variant.is_heterozygous and variant.phased and variant.phase_set is not None
        ]
        for phase_set in sorted({variant.phase_set for variant in phased_context}):
            ploidy = max(
                len(variant.genotype)
                for variant in phased_context
                if variant.phase_set == phase_set
            )
            for haplotype in range(ploidy):
                seeds[(f"hap{haplotype + 1}", phase_set, haplotype)] = []
        if not seeds:
            seeds[("all", None, None)] = []

    groups: list[HaplotypeGroup] = []
    for (haplotype_label, phase_set, haplotype), seed_variants in sorted(seeds.items()):
        selected_somatic = sorted({*homozygous, *seed_variants}, key=variant_sort_key)
        selected_germline = [variant for variant in germline if variant.is_homozygous_alt]
        if phase_set is not None and haplotype is not None:
            selected_somatic.extend(
                variant
                for variant in somatic
                if not variant.is_homozygous_alt
                and variant.phased
                and variant.phase_set == phase_set
                and haplotype in variant.alt_haplotypes
            )
            selected_germline.extend(
                variant
                for variant in germline
                if variant.phased
                and variant.phase_set == phase_set
                and haplotype in variant.alt_haplotypes
            )
        selected_somatic = sorted(set(selected_somatic), key=variant_sort_key)
        selected_germline = sorted(set(selected_germline), key=variant_sort_key)
        selected = set(selected_somatic).union(selected_germline)
        incomplete = False
        for other in all_heterozygous:
            if other in selected:
                continue
            explicitly_trans = (
                phase_set is not None
                and haplotype is not None
                and other.phased
                and other.phase_set == phase_set
                and haplotype not in other.alt_haplotypes
            )
            if not explicitly_trans:
                incomplete = True
                break
        groups.append(
            HaplotypeGroup(
                haplotype=haplotype_label,
                phase_set=phase_set,
                somatic_variants=selected_somatic,
                germline_variants=selected_germline,
                phase_status=PhaseStatus.INCOMPLETE if incomplete else PhaseStatus.COMPLETE,
            )
        )
    return groups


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


def group_candidate_haplotypes(
    somatic: list[Variant],
    germline: list[Variant],
    seed_keys: set[str] | None = None,
    decisions: PhaseDecisionSet | None = None,
) -> list[HaplotypeGroup]:
    """Group transcript somatic/germline variants into candidate haplotypes."""

    effective_seed_keys = seed_keys if seed_keys is not None else {v.key for v in somatic}
    if decisions is None:
        return _group_vcf_only(somatic, germline, effective_seed_keys)

    seed_somatic = [variant for variant in somatic if variant.key in effective_seed_keys]
    homozygous_somatic = sorted(
        [variant for variant in somatic if variant.is_homozygous_alt], key=variant_sort_key
    )
    homozygous_germline = sorted(
        [variant for variant in germline if variant.is_homozygous_alt], key=variant_sort_key
    )
    het_variants = sorted(
        [variant for variant in [*somatic, *germline] if variant.is_heterozygous],
        key=variant_sort_key,
    )
    het_by_fk = {_variant_full_key(variant): variant for variant in het_variants}
    ordered_het_fks = list(het_by_fk)

    local_decisions = {
        pair_key: decision
        for pair_key, decision in decisions.decisions_by_pair.items()
        if pair_key.issubset(het_by_fk)
    }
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

    if len(het_variants) == 2 and len(resolved_components) == 2:
        conflicted = any(component[4] for component in resolved_components)
        decision_ids = tuple(
            sorted({decision.decision_id for decision in local_decisions.values()})
        )
        return _enumerate_two_unresolved_heterozygous(
            het_variants,
            homozygous_somatic,
            homozygous_germline,
            seed_somatic,
            effective_seed_keys,
            conflicted=conflicted,
            decision_ids=decision_ids,
        )

    has_het_somatic_seed = any(
        variant.origin is VariantOrigin.SOMATIC and variant.key in effective_seed_keys
        for variant in het_variants
    )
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
            warnings = ("phase_conflict",) if conflicted else ()
            status = (
                PhaseStatus.INCOMPLETE
                if conflicted or len(comp_nodes) < len(het_by_fk)
                else PhaseStatus.COMPLETE
            )
            for label, side in ((label_0, side_0), (label_1, side_1)):
                side_variants = [het_by_fk[fk] for fk in side]
                if not any(
                    variant.origin is VariantOrigin.SOMATIC
                    and variant.key in effective_seed_keys
                    for variant in side_variants
                ):
                    continue
                selected_somatic = sorted(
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
                groups.append(
                    HaplotypeGroup(
                        haplotype=label,
                        phase_set=group_ps,
                        somatic_variants=selected_somatic,
                        germline_variants=selected_germline,
                        phase_status=status,
                        warnings=warnings,
                        phase_decision_ids=decision_ids,
                    )
                )
    elif any(variant.is_homozygous_alt for variant in seed_somatic):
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
            warnings = ("phase_conflict",) if conflicted else ()
            status = (
                PhaseStatus.INCOMPLETE
                if conflicted or len(comp_nodes) < len(het_by_fk)
                else PhaseStatus.COMPLETE
            )
            for label, side in ((label_0, side_0), (label_1, side_1)):
                side_variants = [het_by_fk[fk] for fk in side]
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
                groups.append(
                    HaplotypeGroup(
                        haplotype=label,
                        phase_set=group_ps,
                        somatic_variants=list(homozygous_somatic),
                        germline_variants=selected_germline,
                        phase_status=status,
                        warnings=warnings,
                        phase_decision_ids=decision_ids,
                    )
                )
        if not groups:
            decision_ids = tuple(
                sorted({decision.decision_id for decision in local_decisions.values()})
            )
            warnings = ("phase_conflict",) if conflict_pairs else ()
            status = PhaseStatus.INCOMPLETE if het_variants else PhaseStatus.COMPLETE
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

    groups.sort(
        key=lambda group: (
            group.haplotype,
            group.phase_set or "",
            tuple(variant.key for variant in group.somatic_variants),
            tuple(variant.key for variant in group.germline_variants),
        )
    )
    return groups
