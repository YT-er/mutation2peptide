from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass
from pathlib import Path

from .annotation import (
    phased_vcf_header_sha256,
    read_annotated_variants,
    vep_header_version,
)
from .haplotypes import (
    DEFAULT_MAX_HAPLOTYPE_COMBINATIONS,
    DEFAULT_MAX_UNKNOWN_VARIANTS,
    HaplotypeGroup,
    HaplotypePlan,
    PhaseDecision,
    PhaseDecisionSet,
    _variant_full_key,
    group_candidate_haplotypes,
    load_phase_decisions,
    plan_candidate_haplotypes,
    resolve_phase_components,
)
from .models import (
    AppliedSequence,
    PeptideRecord,
    PhaseStatus,
    ProjectedVariant,
    ProteinCandidate,
    Rejection,
    Transcript,
    TranslatedSequence,
    UniquePeptideRecord,
    Variant,
    VariantOrigin,
    json_ready,
)
from .outputs import (
    assert_distinct_outputs,
    write_json,
    write_jsonl,
    write_peptide_fasta,
    write_peptide_sources_jsonl,
    write_peptide_tsv,
    write_protein_fasta,
    write_rejections,
    write_unique_peptide_tsv,
)
from .phase_common import matching_ends
from .sequence import (
    apply_variants,
    map_mt_to_wt,
    somatic_effects,
    translate_applied,
    translate_codon_token,
)
from .transcripts import (
    ProjectionError,
    TranscriptSequence,
    assemble_transcript,
    fasta_contig_map,
    gtf_reference_metadata,
    load_transcripts,
    project_variant,
)
from .validation import GRCH38_LENGTHS
from .variants import canonical_contig, sha256_file, variant_sort_key

CODING_CONSEQUENCES = {
    "coding_sequence_variant",
    "frameshift_variant",
    "incomplete_terminal_codon_variant",
    "inframe_deletion",
    "inframe_insertion",
    "missense_variant",
    "protein_altering_variant",
    "start_lost",
    "stop_gained",
    "stop_lost",
    "stop_retained_variant",
    "synonymous_variant",
}
SEQUENCE_CONTEXT_CONSEQUENCES = CODING_CONSEQUENCES | {"3_prime_UTR_variant"}
ESSENTIAL_SPLICE_CONSEQUENCES = frozenset(
    {
        "splice_acceptor_variant",
        "splice_donor_variant",
    }
)
NON_CANONICAL_SPLICE_CONSEQUENCES = frozenset(
    {
        "splice_region_variant",
        "splice_polypyrimidine_tract_variant",
        "splice_donor_5th_base_variant",
        "splice_donor_region_variant",
    }
)
PROTEIN_SILENT_CONSEQUENCES = frozenset(
    {
        "synonymous_variant",
        "stop_retained_variant",
        "3_prime_UTR_variant",
    }
)


def parse_peptide_lengths(value: str) -> tuple[int, ...]:
    try:
        lengths = tuple(sorted({int(item.strip()) for item in value.split(",") if item.strip()}))
    except ValueError as exc:
        raise ValueError("peptide lengths must be comma-separated integers") from exc
    if not lengths or any(length <= 0 for length in lengths):
        raise ValueError("at least one positive peptide length is required")
    return lengths


def _stable_id(prefix: str, *parts: object) -> str:
    payload = "\x1f".join(str(part) for part in parts)
    return f"{prefix}_{hashlib.sha256(payload.encode()).hexdigest()[:20]}"


def _transcript_priority(transcript: Transcript) -> tuple[int, int, int, str]:
    tags = {tag.lower() for tag in transcript.tags}
    mane = int(not any("mane" in tag for tag in tags))
    canonical = int("canonical" not in tags)
    appris = int(not any("appris_principal" in tag for tag in tags))
    return mane, canonical, appris, transcript.transcript_id


def _variant_has_unsupported_consequence(variant: Variant) -> str | None:
    if "start_lost" in variant.consequences:
        return "start_loss"
    if ESSENTIAL_SPLICE_CONSEQUENCES.intersection(variant.consequences):
        return "splice_consequence"
    return None


def _coding_variant(variant: Variant) -> bool:
    return bool(CODING_CONSEQUENCES.intersection(variant.consequences))


def _candidate_groups(
    somatic: list[Variant],
    germline: list[Variant],
    seed_keys: set[str] | None = None,
    *,
    max_unknown_variants: int = DEFAULT_MAX_UNKNOWN_VARIANTS,
    max_haplotype_combinations: int = DEFAULT_MAX_HAPLOTYPE_COMBINATIONS,
) -> list[tuple[str, str | None, list[Variant], list[Variant], PhaseStatus]]:
    return [
        (
            group.haplotype,
            group.phase_set,
            group.somatic_variants,
            group.germline_variants,
            group.phase_status,
        )
        for group in group_candidate_haplotypes(
            somatic,
            germline,
            seed_keys,
            decisions=None,
            max_unknown_variants=max_unknown_variants,
            max_haplotype_combinations=max_haplotype_combinations,
        )
    ]


@dataclass
class _BuiltCandidate:
    candidate: ProteinCandidate
    transcript_sequence: TranscriptSequence
    wt_applied: AppliedSequence
    mt_applied: AppliedSequence
    wt_translation: TranslatedSequence
    mt_translation: TranslatedSequence
    plan: HaplotypePlan
    merged_equivalent_haplotypes: list[dict[str, object]]


@dataclass
class _BuildContext:
    decision_set: PhaseDecisionSet | None
    built_by_id: dict[str, _BuiltCandidate]
    participating_variant_keys: set[str]
    combinatorial_limit_clusters: int = 0
    merged_equivalent_candidates: int = 0


def _build_candidate_with_audit(
    transcript_sequence: TranscriptSequence,
    projected_by_key: dict[str, ProjectedVariant],
    haplotype: str,
    phase_set: str | None,
    somatic: list[Variant],
    germline: list[Variant],
    phase_status: PhaseStatus,
    extra_warnings: tuple[str, ...] = (),
    phase_decision_ids: tuple[str, ...] = (),
) -> tuple[
    ProteinCandidate,
    AppliedSequence,
    AppliedSequence,
    TranslatedSequence,
    TranslatedSequence,
]:
    wt_projected = [projected_by_key[variant.key] for variant in germline]
    mt_projected = [*wt_projected, *[projected_by_key[variant.key] for variant in somatic]]
    wt_applied = apply_variants(transcript_sequence.sequence, wt_projected)
    mt_applied = apply_variants(transcript_sequence.sequence, mt_projected)
    wt_translation = translate_applied(wt_applied, transcript_sequence.cds_start)
    mt_translation = translate_applied(mt_applied, transcript_sequence.cds_start)
    mt_to_wt = map_mt_to_wt(mt_translation, wt_translation)
    affected, boundaries = somatic_effects(
        mt_applied,
        mt_translation,
        wt_translation,
        mt_to_wt,
        {variant.key for variant in somatic},
    )
    warnings: list[str] = []
    if phase_status is PhaseStatus.INCOMPLETE:
        warnings.append(str(PhaseStatus.INCOMPLETE))
    elif phase_status is PhaseStatus.AMBIGUOUS:
        warnings.append("phase_ambiguous")
    elif phase_status is PhaseStatus.COMBINATORIAL_LIMIT:
        warnings.append(str(PhaseStatus.COMBINATORIAL_LIMIT))
    for warning in extra_warnings:
        if warning not in warnings:
            warnings.append(warning)
    if any(
        NON_CANONICAL_SPLICE_CONSEQUENCES.intersection(variant.consequences)
        for variant in [*somatic, *germline]
    ):
        if "splice_region_variant" not in warnings:
            warnings.append("splice_region_variant")
    if mt_translation.no_terminal_stop:
        warnings.append("no_terminal_stop")
    variant_keys = sorted(variant.key for variant in [*somatic, *germline])
    candidate_id = _stable_id(
        "cand",
        transcript_sequence.transcript.transcript_id,
        ",".join(variant_keys),
        haplotype,
        phase_set or "",
    )
    candidate = ProteinCandidate(
        candidate_id=candidate_id,
        transcript=transcript_sequence.transcript,
        haplotype=haplotype,
        phase_status=phase_status,
        phase_set=phase_set,
        somatic_variants=somatic,
        germline_variants=germline,
        wt_protein=wt_translation.sequence,
        mt_protein=mt_translation.sequence,
        affected_positions=affected,
        affected_boundaries=boundaries,
        mt_to_wt=mt_to_wt,
        warnings=warnings,
        phase_decision_ids=list(phase_decision_ids),
    )
    return candidate, wt_applied, mt_applied, wt_translation, mt_translation


def _build_candidate(
    transcript_sequence,
    projected_by_key: dict[str, ProjectedVariant],
    haplotype: str,
    phase_set: str | None,
    somatic: list[Variant],
    germline: list[Variant],
    phase_status: PhaseStatus,
    extra_warnings: tuple[str, ...] = (),
    phase_decision_ids: tuple[str, ...] = (),
) -> ProteinCandidate:
    return _build_candidate_with_audit(
        transcript_sequence,
        projected_by_key,
        haplotype,
        phase_set,
        somatic,
        germline,
        phase_status,
        extra_warnings=extra_warnings,
        phase_decision_ids=phase_decision_ids,
    )[0]


def _merge_equivalent_cluster_candidates(
    built_items: list[_BuiltCandidate],
) -> tuple[list[_BuiltCandidate], int]:
    buckets: dict[tuple[object, ...], list[_BuiltCandidate]] = {}
    for item in built_items:
        candidate = item.candidate
        key = (
            candidate.wt_protein,
            candidate.mt_protein,
            tuple(sorted(candidate.affected_positions)),
            tuple(sorted(candidate.affected_boundaries)),
            tuple(candidate.mt_to_wt),
        )
        buckets.setdefault(key, []).append(item)

    merged_items: list[_BuiltCandidate] = []
    merged_count = 0
    for bucket in buckets.values():
        if len(bucket) == 1:
            merged_items.append(bucket[0])
            continue
        bucket.sort(
            key=lambda entry: (
                len(entry.candidate.somatic_variants) + len(entry.candidate.germline_variants),
                entry.candidate.haplotype,
                entry.candidate.candidate_id,
            )
        )
        rep = bucket[0]
        merged_haplotypes = sorted(entry.candidate.haplotype for entry in bucket)
        merged_decision_ids = sorted(
            {did for entry in bucket for did in entry.candidate.phase_decision_ids}
        )
        merged_warnings = list(
            dict.fromkeys(
                [
                    *[w for entry in bucket for w in entry.candidate.warnings],
                    "merged_equivalent_haplotypes",
                ]
            )
        )
        merged_equivalent_entries = [
            {
                "haplotype": entry.candidate.haplotype,
                "somatic_variants": [variant.key for variant in entry.candidate.somatic_variants],
                "germline_variants": [variant.key for variant in entry.candidate.germline_variants],
                "phase_decision_ids": list(entry.candidate.phase_decision_ids),
                "mt_edits": [json_ready(edit) for edit in entry.mt_applied.edits],
            }
            for entry in sorted(bucket, key=lambda item: item.candidate.haplotype)
        ]
        rep.candidate.candidate_id = _stable_id(
            "cand",
            rep.candidate.transcript.transcript_id,
            ",".join(merged_haplotypes),
            rep.candidate.wt_protein,
            rep.candidate.mt_protein,
        )
        rep.candidate.phase_decision_ids = merged_decision_ids
        rep.candidate.warnings = merged_warnings
        rep.candidate.merged_haplotypes = merged_haplotypes
        rep.merged_equivalent_haplotypes = merged_equivalent_entries
        merged_count += len(bucket) - 1
        merged_items.append(rep)
    return merged_items, merged_count


def _variant_codon_span(projected: ProjectedVariant, cds_start: int) -> tuple[int, int]:
    start_offset = max(0, projected.start - cds_start)
    end_offset = max(start_offset + 1, projected.end - cds_start)
    codon_start = start_offset // 3
    codon_end = (end_offset - 1) // 3 + 1
    if len(projected.alt) > len(projected.ref):
        left, _ = matching_ends(projected.ref, projected.alt)
        ins_offset = max(0, projected.start + left - cds_start)
        if ins_offset % 3 == 0 and ins_offset > 0:
            codon_start = min(codon_start, (ins_offset // 3) - 1)
        codon_end = max(codon_end, ins_offset // 3 + 1)
    return codon_start, codon_end


def _is_frameshift(variant: Variant, projected: ProjectedVariant) -> bool:
    return (
        len(projected.alt) - len(projected.ref)
    ) % 3 != 0 or "frameshift_variant" in variant.consequences


def _downstream_readthrough_end_codon(
    transcript_sequence: TranscriptSequence,
    projected: ProjectedVariant,
    all_projected: list[ProjectedVariant],
) -> int:
    total_codons = max(
        1, (len(transcript_sequence.sequence) - transcript_sequence.cds_start + 2) // 3
    )
    try:
        applied = apply_variants(transcript_sequence.sequence, [projected])
        translated = translate_applied(applied, transcript_sequence.cds_start)
    except ValueError:
        return total_codons
    if translated.no_terminal_stop:
        return total_codons

    stop_nt = translated.cds_start + 3 * len(translated.sequence)
    stop_map = applied.reference_map[stop_nt : stop_nt + 3]
    if len(stop_map) == 3 and all(position is not None for position in stop_map):
        ref_stop_start = int(stop_map[0])
        ref_stop_end = int(stop_map[2]) + 1
    else:
        ref_stop_start = projected.start
        ref_stop_end = projected.end

    for other in all_projected:
        if other.variant.key == projected.variant.key:
            continue
        if (
            other.start < ref_stop_end
            and other.end > projected.start
            and (len(other.alt) - len(other.ref)) % 3 != 0
        ):
            return total_codons
        if other.start < ref_stop_end and other.end > ref_stop_start:
            return total_codons

    return max(1, (max(0, ref_stop_end - transcript_sequence.cds_start) + 2) // 3)


def _local_variant_clusters(
    transcript_sequence: TranscriptSequence,
    projected_by_key: dict[str, ProjectedVariant],
    somatic_coding: list[Variant],
    sequence_variants: list[Variant],
    max_peptide_length: int,
) -> list[tuple[list[Variant], list[Variant], set[str]]]:
    cds_start = transcript_sequence.cds_start
    total_codons = max(1, (len(transcript_sequence.sequence) - cds_start + 2) // 3)
    margin = max(0, max_peptide_length - 1)
    spans = {
        variant.key: _variant_codon_span(projected_by_key[variant.key], cds_start)
        for variant in sequence_variants
    }
    all_projected = [projected_by_key[variant.key] for variant in sequence_variants]

    relevant_by_seed: dict[str, set[str]] = {}
    for seed in somatic_coding:
        s_start, s_end = spans[seed.key]
        win_start = max(0, s_start - margin)
        win_end = s_end + margin
        seed_proj = projected_by_key[seed.key]
        if _is_frameshift(seed, seed_proj) or "stop_lost" in seed.consequences:
            win_end = max(
                win_end,
                _downstream_readthrough_end_codon(transcript_sequence, seed_proj, all_projected),
            )

        included: set[str] = {seed.key}
        changed = True
        while changed:
            changed = False
            for variant in sequence_variants:
                if variant.key in included:
                    continue
                u_start, u_end = spans[variant.key]
                proj = projected_by_key[variant.key]
                upstream_truncating = u_start < s_end and (
                    _is_frameshift(variant, proj) or "stop_gained" in variant.consequences
                )
                in_window = u_start < win_end and win_start < u_end
                if not (in_window or upstream_truncating):
                    continue
                included.add(variant.key)
                changed = True
                delta = len(proj.alt) - len(proj.ref)
                if delta < 0:
                    del_codons = (-delta + 2) // 3
                    if u_end <= s_start:
                        win_start = max(0, win_start - del_codons)
                    elif u_start >= s_end:
                        win_end += del_codons
                    else:
                        win_start = max(0, win_start - del_codons)
                        win_end += del_codons
                if (_is_frameshift(variant, proj) or "stop_lost" in variant.consequences) and (
                    u_start < s_end
                ):
                    win_end = max(win_end, total_codons)

        relevant_by_seed[seed.key] = included

    seeds_by_key = {seed.key: seed for seed in somatic_coding}
    adjacency: dict[str, set[str]] = {seed.key: set() for seed in somatic_coding}
    for index, first in enumerate(somatic_coding):
        for second in somatic_coding[index + 1 :]:
            if relevant_by_seed[first.key] & relevant_by_seed[second.key]:
                adjacency[first.key].add(second.key)
                adjacency[second.key].add(first.key)

    visited: set[str] = set()
    components: list[list[Variant]] = []
    for seed in sorted(somatic_coding, key=variant_sort_key):
        if seed.key in visited:
            continue
        stack = [seed.key]
        visited.add(seed.key)
        comp_keys: list[str] = []
        while stack:
            current = stack.pop()
            comp_keys.append(current)
            for neighbor in sorted(adjacency[current]):
                if neighbor not in visited:
                    visited.add(neighbor)
                    stack.append(neighbor)
        comp_seeds = sorted(
            (seeds_by_key[key] for key in comp_keys), key=variant_sort_key
        )
        components.append(comp_seeds)

    components.sort(key=lambda items: variant_sort_key(items[0]))
    clusters: list[tuple[list[Variant], list[Variant], set[str]]] = []
    for comp_seeds in components:
        cluster_keys = set().union(*(relevant_by_seed[seed.key] for seed in comp_seeds))
        cluster_somatic = sorted(
            [
                variant
                for variant in sequence_variants
                if variant.origin is VariantOrigin.SOMATIC and variant.key in cluster_keys
            ],
            key=variant_sort_key,
        )
        cluster_germline = sorted(
            [
                variant
                for variant in sequence_variants
                if variant.origin is VariantOrigin.GERMLINE and variant.key in cluster_keys
            ],
            key=variant_sort_key,
        )
        clusters.append(
            (cluster_somatic, cluster_germline, {seed.key for seed in comp_seeds})
        )
    return clusters


def _prunable_silent_germline_keys(
    cluster_somatic: list[Variant],
    cluster_germline: list[Variant],
    projected_by_key: dict[str, ProjectedVariant],
    transcript_sequence: TranscriptSequence,
    decision_set: PhaseDecisionSet | None,
) -> set[str]:
    all_cluster = [*cluster_somatic, *cluster_germline]
    if any(
        _is_frameshift(variant, projected_by_key[variant.key])
        or "stop_lost" in variant.consequences
        for variant in all_cluster
    ):
        return set()

    cds_start = transcript_sequence.cds_start
    cds_end = transcript_sequence.cds_end
    spans = {
        variant.key: _variant_codon_span(projected_by_key[variant.key], cds_start)
        for variant in all_cluster
    }
    het_fks = {
        _variant_full_key(variant)
        for variant in all_cluster
        if variant.is_heterozygous
    }
    # Any heterozygous variant participating in a phase decision may bridge a VCF PS block
    # with DNA evidence or carry decisive phase_decision_ids/conflict provenance.
    active_decision_fks = (
        {
            fk
            for pair_key, decision in decision_set.decisions_by_pair.items()
            if pair_key.issubset(het_fks) and decision.decision in {"CIS", "TRANS", "CONFLICT"}
            for fk in pair_key
        }
        if decision_set is not None
        else set()
    )

    prunable: set[str] = set()
    for variant in cluster_germline:
        if not variant.is_heterozygous:
            continue
        if not (
            bool(variant.consequences)
            and set(variant.consequences).issubset(PROTEIN_SILENT_CONSEQUENCES)
        ):
            continue
        proj = projected_by_key[variant.key]
        if len(proj.ref) != len(proj.alt):
            continue
        if _variant_full_key(variant) in active_decision_fks:
            continue
        if proj.start >= cds_end and set(variant.consequences) == {"3_prime_UTR_variant"}:
            prunable.add(variant.key)
            continue
        if not (proj.start >= cds_start and proj.end <= cds_end):
            continue
        c_start, c_end = spans[variant.key]
        if any(
            other.key != variant.key
            and spans[other.key][0] < c_end
            and c_start < spans[other.key][1]
            for other in all_cluster
        ):
            continue
        codon_nt_start = cds_start + 3 * c_start
        codon_nt_end = cds_start + 3 * c_end
        if codon_nt_end > len(transcript_sequence.sequence):
            continue
        ref_region = transcript_sequence.sequence[codon_nt_start:codon_nt_end]
        rel_start = proj.start - codon_nt_start
        rel_end = proj.end - codon_nt_start
        alt_region = ref_region[:rel_start] + proj.alt + ref_region[rel_end:]
        if all(
            translate_codon_token(ref_region[idx : idx + 3])
            == translate_codon_token(alt_region[idx : idx + 3])
            for idx in range(0, len(ref_region), 3)
        ):
            prunable.add(variant.key)
    return prunable


def _remote_cis_germline_for_group(
    group: HaplotypeGroup,
    cluster_somatic: list[Variant],
    cluster_germline: list[Variant],
    transcript_het_by_fk: dict[str, Variant],
    transcript_components: list[tuple[set[str], set[str], set[str], set[str], bool]],
    transcript_decisions: dict[frozenset[str], PhaseDecision],
) -> tuple[list[Variant], tuple[str, ...]]:
    """Return non-overlapping remote cis heterozygous germline variants matching group."""

    local_fks = {_variant_full_key(v) for v in (*cluster_somatic, *cluster_germline)}
    group_het_fks = {
        _variant_full_key(v)
        for v in (*group.somatic_variants, *group.germline_variants)
        if v.is_heterozygous
    }
    cluster_absent_het_fks = (local_fks & set(transcript_het_by_fk)) - group_het_fks

    base_variants = [*group.somatic_variants, *group.germline_variants]
    existing_germ_keys = {variant.key for variant in group.germline_variants}
    selected: list[Variant] = []
    decision_ids: set[str] = set()

    for side_0, side_1, comp_nodes, _raw_nodes, conflicted in transcript_components:
        if conflicted:
            continue
        in_0 = bool(side_0 & group_het_fks)
        in_1 = bool(side_1 & group_het_fks)
        if in_0 != in_1:
            target_side = side_0 if in_0 else side_1
        elif (
            not in_0
            and not in_1
            and group.phase_status is not PhaseStatus.COMBINATORIAL_LIMIT
            and group.phase_set is not None
            and all(transcript_het_by_fk[fk].phase_set == group.phase_set for fk in comp_nodes)
        ):
            abs_0 = bool(side_0 & cluster_absent_het_fks)
            abs_1 = bool(side_1 & cluster_absent_het_fks)
            if abs_0 == abs_1:
                continue
            target_side = side_1 if abs_0 else side_0
        else:
            continue

        added_from_comp = False
        for fk in sorted(target_side, key=lambda key: variant_sort_key(transcript_het_by_fk[key])):
            if fk in local_fks:
                continue
            variant = transcript_het_by_fk[fk]
            if variant.origin is not VariantOrigin.GERMLINE or variant.key in existing_germ_keys:
                continue
            if any(
                variant.interval.overlaps(other.interval) for other in [*base_variants, *selected]
            ):
                continue
            selected.append(variant)
            existing_germ_keys.add(variant.key)
            added_from_comp = True

        if added_from_comp:
            for pair_key, decision in transcript_decisions.items():
                if decision.decision in {"CIS", "TRANS"} and pair_key.issubset(comp_nodes):
                    decision_ids.add(decision.decision_id)

    selected.sort(key=variant_sort_key)
    return selected, tuple(sorted(decision_ids))


def _build_candidates_with_decisions(
    annotated_vcf: str | Path,
    reference_fasta: str | Path,
    gtf: str | Path,
    phase_decisions: str | Path | PhaseDecisionSet | None = None,
    peptide_lengths: tuple[int, ...] | None = None,
    max_unknown_variants: int = DEFAULT_MAX_UNKNOWN_VARIANTS,
    max_haplotype_combinations: int = DEFAULT_MAX_HAPLOTYPE_COMBINATIONS,
) -> tuple[list[ProteinCandidate], list[Rejection], list[Variant], str, _BuildContext]:
    import pysam

    by_transcript, all_variants, sample, transcript_labels = read_annotated_variants(annotated_vcf)
    decision_set: PhaseDecisionSet | None = None
    if isinstance(phase_decisions, PhaseDecisionSet):
        decision_set = phase_decisions
    elif phase_decisions is not None:
        decision_set = load_phase_decisions(
            phase_decisions,
            all_variants,
            sample,
            phased_vcf_header_sha256(annotated_vcf),
        )
    transcripts = load_transcripts(gtf, set(by_transcript))
    by_base = {key.split(".", 1)[0]: transcript for key, transcript in transcripts.items()}
    candidates: list[ProteinCandidate] = []
    rejections: list[Rejection] = []
    context = _BuildContext(
        decision_set=decision_set,
        built_by_id={},
        participating_variant_keys=set(),
    )
    with pysam.FastaFile(str(reference_fasta)) as fasta:
        contig_map = fasta_contig_map(fasta)
        ordered_annotations = sorted(by_transcript.items(), key=lambda item: item[0])
        resolved: list[tuple[Transcript, list[Variant], bool]] = []
        for annotated_id, variants in ordered_annotations:
            transcript = transcripts.get(annotated_id) or by_base.get(annotated_id.split(".", 1)[0])
            somatic = [variant for variant in variants if variant.origin is VariantOrigin.SOMATIC]
            if transcript is None:
                rejections.extend(
                    Rejection(
                        "build",
                        variant.key,
                        annotated_id,
                        "unsupported_transcript",
                        "not a complete protein_coding GENCODE transcript",
                    )
                    for variant in somatic
                )
                continue
            transcript.tags.update(transcript_labels.get(annotated_id, set()))
            resolved.append((transcript, variants, transcript.transcript_id != annotated_id))

        resolved.sort(key=lambda item: _transcript_priority(item[0]))
        for transcript, variants, version_mismatched in resolved:
            coding = [variant for variant in variants if _coding_variant(variant)]
            sequence_variants = [
                variant
                for variant in variants
                if SEQUENCE_CONTEXT_CONSEQUENCES.intersection(variant.consequences)
            ]
            somatic_coding = [
                variant for variant in coding if variant.origin is VariantOrigin.SOMATIC
            ]
            if not somatic_coding:
                rejections.extend(
                    Rejection(
                        "build",
                        variant.key,
                        transcript.transcript_id,
                        "unsupported_consequence",
                        ",".join(variant.consequences),
                    )
                    for variant in variants
                    if variant.origin is VariantOrigin.SOMATIC
                )
                continue
            transcript_warnings: list[str] = (
                ["transcript_version_mismatch"] if version_mismatched else []
            )
            unsupported = [
                (variant, reason)
                for variant in variants
                if (reason := _variant_has_unsupported_consequence(variant)) is not None
            ]
            if unsupported:
                blocking_unsupported = [
                    (variant, reason)
                    for variant, reason in unsupported
                    if variant.origin is VariantOrigin.SOMATIC or variant.is_homozygous_alt
                ]
                if blocking_unsupported:
                    rejections.extend(
                        Rejection("build", variant.key, transcript.transcript_id, reason)
                        for variant, reason in unsupported
                    )
                    continue
                excluded_keys: set[str] = set()
                for variant, reason in unsupported:
                    excluded_keys.add(variant.key)
                    rejections.append(
                        Rejection(
                            "build",
                            variant.key,
                            transcript.transcript_id,
                            reason,
                            "heterozygous germline excluded from transcript",
                        )
                    )
                    warning = (
                        "germline_start_loss"
                        if reason == "start_loss"
                        else "germline_splice_disruption"
                    )
                    if warning not in transcript_warnings:
                        transcript_warnings.append(warning)
                sequence_variants = [
                    variant for variant in sequence_variants if variant.key not in excluded_keys
                ]
            try:
                transcript_sequence = assemble_transcript(
                    transcript, fasta, contig_map=contig_map
                )
            except ValueError as exc:
                rejections.extend(
                    Rejection(
                        "build",
                        variant.key,
                        transcript.transcript_id,
                        "transcript_reconstruction_failed",
                        str(exc),
                    )
                    for variant in somatic_coding
                )
                continue
            projected_by_key: dict[str, ProjectedVariant] = {}
            projected_variants: list[Variant] = []
            for variant in sequence_variants:
                try:
                    projected_by_key[variant.key] = project_variant(variant, transcript_sequence)
                    projected_variants.append(variant)
                except ProjectionError as exc:
                    rejections.append(
                        Rejection(
                            "build",
                            variant.key,
                            transcript.transcript_id,
                            "projection_failed",
                            str(exc),
                        )
                    )
                    warning = (
                        "germline_projection_skipped"
                        if variant.origin is VariantOrigin.GERMLINE
                        else "somatic_projection_skipped"
                    )
                    if warning not in transcript_warnings:
                        transcript_warnings.append(warning)
            somatic_coding = [
                variant for variant in somatic_coding if variant.key in projected_by_key
            ]
            if not somatic_coding:
                continue

            if peptide_lengths is not None:
                clusters = _local_variant_clusters(
                    transcript_sequence,
                    projected_by_key,
                    somatic_coding,
                    projected_variants,
                    max(peptide_lengths),
                )
            else:
                clusters = [
                    (
                        [
                            variant
                            for variant in projected_variants
                            if variant.origin is VariantOrigin.SOMATIC
                        ],
                        [
                            variant
                            for variant in projected_variants
                            if variant.origin is VariantOrigin.GERMLINE
                        ],
                        {variant.key for variant in somatic_coding},
                    )
                ]

            transcript_hom_germline = sorted(
                [
                    variant
                    for variant in projected_variants
                    if variant.origin is VariantOrigin.GERMLINE and variant.is_homozygous_alt
                ],
                key=variant_sort_key,
            )
            (
                _,
                transcript_het_by_fk,
                transcript_components,
                transcript_decisions,
                _,
            ) = resolve_phase_components(projected_variants, decision_set)

            for cluster_somatic, cluster_germline, cluster_seed_keys in clusters:
                plan = plan_candidate_haplotypes(
                    cluster_somatic,
                    cluster_germline,
                    cluster_seed_keys,
                    decisions=decision_set,
                    max_unknown_variants=max_unknown_variants,
                    max_haplotype_combinations=max_haplotype_combinations,
                )
                cluster_warnings: list[str] = []
                if plan.combinatorial_limit_exceeded:
                    prunable_keys = _prunable_silent_germline_keys(
                        cluster_somatic,
                        cluster_germline,
                        projected_by_key,
                        transcript_sequence,
                        decision_set,
                    )
                    if prunable_keys:
                        pruned_germline = [
                            variant
                            for variant in cluster_germline
                            if variant.key not in prunable_keys
                        ]
                        pruned_plan = plan_candidate_haplotypes(
                            cluster_somatic,
                            pruned_germline,
                            cluster_seed_keys,
                            decisions=decision_set,
                            max_unknown_variants=max_unknown_variants,
                            max_haplotype_combinations=max_haplotype_combinations,
                        )
                        if not pruned_plan.combinatorial_limit_exceeded:
                            plan = pruned_plan
                            cluster_warnings.append("silent_germline_pruned_for_enumeration")
                if plan.combinatorial_limit_exceeded:
                    context.combinatorial_limit_clusters += 1

                cluster_built: list[_BuiltCandidate] = []
                for group in plan.groups:
                    extra_warnings = tuple(
                        dict.fromkeys([*group.warnings, *cluster_warnings, *transcript_warnings])
                    )
                    base_variants = [*group.somatic_variants, *group.germline_variants]
                    remote_cis_germline, remote_decision_ids = _remote_cis_germline_for_group(
                        group,
                        cluster_somatic,
                        cluster_germline,
                        transcript_het_by_fk,
                        transcript_components,
                        transcript_decisions,
                    )
                    existing_germ_keys = {
                        variant.key for variant in [*group.germline_variants, *remote_cis_germline]
                    }
                    remote_hom_germline = [
                        variant
                        for variant in transcript_hom_germline
                        if variant.key not in existing_germ_keys
                        and not any(
                            variant.interval.overlaps(other.interval)
                            for other in [*base_variants, *remote_cis_germline]
                        )
                    ]
                    full_germline = sorted(
                        [*group.germline_variants, *remote_cis_germline, *remote_hom_germline],
                        key=variant_sort_key,
                    )
                    full_decision_ids = tuple(
                        sorted({*group.phase_decision_ids, *remote_decision_ids})
                    )
                    try:
                        (
                            candidate,
                            wt_applied,
                            mt_applied,
                            wt_translation,
                            mt_translation,
                        ) = _build_candidate_with_audit(
                            transcript_sequence,
                            projected_by_key,
                            group.haplotype,
                            group.phase_set,
                            group.somatic_variants,
                            full_germline,
                            group.phase_status,
                            extra_warnings=extra_warnings,
                            phase_decision_ids=full_decision_ids,
                        )
                    except ValueError as exc:
                        rejections.extend(
                            Rejection(
                                "build",
                                variant.key,
                                transcript.transcript_id,
                                "sequence_build_failed",
                                str(exc),
                            )
                            for variant in group.somatic_variants
                        )
                        continue
                    context.participating_variant_keys.update(
                        variant.key for variant in [*group.somatic_variants, *full_germline]
                    )
                    cluster_built.append(
                        _BuiltCandidate(
                            candidate=candidate,
                            transcript_sequence=transcript_sequence,
                            wt_applied=wt_applied,
                            mt_applied=mt_applied,
                            wt_translation=wt_translation,
                            mt_translation=mt_translation,
                            plan=plan,
                            merged_equivalent_haplotypes=[],
                        )
                    )

                if plan.enumerated and len(cluster_built) > 1:
                    cluster_built, merged_count = _merge_equivalent_cluster_candidates(
                        cluster_built
                    )
                    context.merged_equivalent_candidates += merged_count

                for built_item in cluster_built:
                    candidates.append(built_item.candidate)
                    context.built_by_id[built_item.candidate.candidate_id] = built_item

    candidates.sort(key=lambda item: (_transcript_priority(item.transcript), item.candidate_id))
    annotated_keys = {
        variant.key
        for transcript_variants in by_transcript.values()
        for variant in transcript_variants
    }
    rejections.extend(
        Rejection("build", variant.key, ".", "no_transcript_annotation")
        for variant in all_variants
        if variant.origin is VariantOrigin.SOMATIC and variant.key not in annotated_keys
    )
    return candidates, rejections, all_variants, sample, context


def build_candidates(
    annotated_vcf: str | Path,
    reference_fasta: str | Path,
    gtf: str | Path,
    phase_decisions: str | Path | PhaseDecisionSet | None = None,
    peptide_lengths: tuple[int, ...] | None = None,
    max_unknown_variants: int = DEFAULT_MAX_UNKNOWN_VARIANTS,
    max_haplotype_combinations: int = DEFAULT_MAX_HAPLOTYPE_COMBINATIONS,
) -> tuple[list[ProteinCandidate], list[Rejection], list[Variant], str]:
    candidates, rejections, all_variants, sample, _ = _build_candidates_with_decisions(
        annotated_vcf,
        reference_fasta,
        gtf,
        phase_decisions=phase_decisions,
        peptide_lengths=peptide_lengths,
        max_unknown_variants=max_unknown_variants,
        max_haplotype_combinations=max_haplotype_combinations,
    )
    return candidates, rejections, all_variants, sample


def _paired_wt_window(
    candidate: ProteinCandidate, start: int, length: int
) -> tuple[int | None, str]:
    center = start + (length - 1) / 2
    anchors = [
        index
        for index in range(start, start + length)
        if index < len(candidate.mt_to_wt) and candidate.mt_to_wt[index] is not None
    ]
    anchors.sort(key=lambda index: (abs(index - center), index))
    for mt_index in anchors:
        wt_index = candidate.mt_to_wt[mt_index]
        if wt_index is None:
            continue
        wt_start = wt_index - (mt_index - start)
        if 0 <= wt_start and wt_start + length <= len(candidate.wt_protein):
            return wt_start, candidate.wt_protein[wt_start : wt_start + length]
    return None, ""


def generate_peptides(
    candidates: list[ProteinCandidate], lengths: tuple[int, ...]
) -> list[PeptideRecord]:
    records: list[PeptideRecord] = []
    for candidate in candidates:
        consequences = tuple(
            sorted(
                {item for variant in candidate.somatic_variants for item in variant.consequences}
            )
        )
        for length in lengths:
            if len(candidate.mt_protein) < length:
                continue
            for start in range(len(candidate.mt_protein) - length + 1):
                end = start + length
                covers_change = any(
                    start <= position < end for position in candidate.affected_positions
                )
                covers_junction = any(
                    start < boundary < end for boundary in candidate.affected_boundaries
                )
                if not (covers_change or covers_junction):
                    continue
                mt_peptide = candidate.mt_protein[start:end]
                wt_start, wt_peptide = _paired_wt_window(candidate, start, length)
                if mt_peptide == wt_peptide:
                    continue
                peptide_id = _stable_id(
                    "pep",
                    candidate.transcript.transcript_id,
                    ",".join(sorted(variant.key for variant in candidate.somatic_variants)),
                    ",".join(sorted(variant.key for variant in candidate.germline_variants)),
                    candidate.haplotype,
                    length,
                    start,
                )
                records.append(
                    PeptideRecord(
                        peptide_id=peptide_id,
                        candidate_id=candidate.candidate_id,
                        transcript_id=candidate.transcript.transcript_id,
                        gene_id=candidate.transcript.gene_id,
                        gene_name=candidate.transcript.gene_name,
                        haplotype=candidate.haplotype,
                        phase_status=str(candidate.phase_status),
                        phase_set=candidate.phase_set,
                        length=length,
                        mt_start=start,
                        wt_start=wt_start,
                        mt_peptide=mt_peptide,
                        wt_peptide=wt_peptide,
                        somatic_variants=tuple(
                            sorted(variant.key for variant in candidate.somatic_variants)
                        ),
                        germline_variants=tuple(
                            sorted(variant.key for variant in candidate.germline_variants)
                        ),
                        consequences=consequences,
                        phase_sources=tuple(
                            sorted(
                                {
                                    variant.phase_source or "unknown"
                                    for variant in [
                                        *candidate.somatic_variants,
                                        *candidate.germline_variants,
                                    ]
                                }
                            )
                        ),
                        warnings=tuple(candidate.warnings),
                        phase_decision_ids=tuple(candidate.phase_decision_ids),
                        merged_haplotypes=tuple(candidate.merged_haplotypes),
                        in_same_wt_protein=mt_peptide in candidate.wt_protein,
                    )
                )
    return records


def unique_peptide_id(mt_peptide: str) -> str:
    return _stable_id("upep", mt_peptide)


def aggregate_unique_peptides(records: list[PeptideRecord]) -> list[UniquePeptideRecord]:
    grouped: dict[str, list[PeptideRecord]] = {}
    for record in records:
        grouped.setdefault(record.mt_peptide, []).append(record)

    aggregated: list[UniquePeptideRecord] = []
    for mt_peptide in sorted(grouped, key=lambda seq: (len(seq), seq)):
        sources = sorted(
            grouped[mt_peptide],
            key=lambda rec: (
                rec.transcript_id,
                rec.candidate_id,
                rec.haplotype,
                rec.mt_start,
                rec.peptide_id,
            ),
        )
        phase_statuses = tuple(sorted({rec.phase_status for rec in sources}))
        aggregated.append(
            UniquePeptideRecord(
                unique_peptide_id=unique_peptide_id(mt_peptide),
                mt_peptide=mt_peptide,
                length=len(mt_peptide),
                source_count=len(sources),
                candidate_count=len({rec.candidate_id for rec in sources}),
                transcript_count=len({rec.transcript_id for rec in sources}),
                gene_names=tuple(sorted({rec.gene_name for rec in sources if rec.gene_name})),
                gene_ids=tuple(sorted({rec.gene_id for rec in sources if rec.gene_id})),
                transcript_ids=tuple(sorted({rec.transcript_id for rec in sources})),
                candidate_ids=tuple(sorted({rec.candidate_id for rec in sources})),
                peptide_ids=tuple(sorted({rec.peptide_id for rec in sources})),
                haplotypes=tuple(
                    sorted(
                        {
                            haplotype
                            for rec in sources
                            for haplotype in (rec.haplotype, *rec.merged_haplotypes)
                        }
                    )
                ),
                phase_statuses=phase_statuses,
                phase_sets=tuple(
                    sorted({rec.phase_set for rec in sources if rec.phase_set is not None})
                ),
                phase_decision_ids=tuple(
                    sorted({did for rec in sources for did in rec.phase_decision_ids})
                ),
                wt_peptides=tuple(sorted({rec.wt_peptide for rec in sources if rec.wt_peptide})),
                somatic_variants=tuple(
                    sorted({var for rec in sources for var in rec.somatic_variants})
                ),
                germline_variants=tuple(
                    sorted({var for rec in sources for var in rec.germline_variants})
                ),
                consequences=tuple(sorted({c for rec in sources for c in rec.consequences})),
                phase_sources=tuple(sorted({ps for rec in sources for ps in rec.phase_sources})),
                warnings=tuple(sorted({w for rec in sources for w in rec.warnings})),
                has_complete_phase=str(PhaseStatus.COMPLETE) in phase_statuses,
                all_ambiguous=phase_statuses == (str(PhaseStatus.AMBIGUOUS),),
                any_in_same_wt_protein=any(rec.in_same_wt_protein for rec in sources),
                all_in_same_wt_protein=all(rec.in_same_wt_protein for rec in sources),
                sources=tuple(sources),
            )
        )
    return aggregated


def _sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def _build_sequence_audit_records(
    candidates: list[ProteinCandidate],
    peptides: list[PeptideRecord],
    context: _BuildContext,
) -> list[dict[str, object]]:
    decisions_by_id = (
        {decision.decision_id: decision for decision in context.decision_set.decisions}
        if context.decision_set is not None
        else {}
    )
    peptides_by_candidate: dict[str, list[PeptideRecord]] = {}
    for record in peptides:
        peptides_by_candidate.setdefault(record.candidate_id, []).append(record)

    records: list[dict[str, object]] = []
    for candidate in candidates:
        built = context.built_by_id[candidate.candidate_id]
        transcript_seq = built.transcript_sequence
        transcript = candidate.transcript
        resolved_decisions = [
            {
                "decision_id": decision.decision_id,
                "pair_id": decision.pair_id,
                "variant_a": decision.variant_a,
                "origin_a": decision.origin_a,
                "variant_b": decision.variant_b,
                "origin_b": decision.origin_b,
                "decision": decision.decision,
                "evidence_source": decision.evidence_source,
                "reason": decision.reason,
                "vcf_relation": decision.vcf_relation,
                "dna_relation": decision.dna_relation,
            }
            for did in candidate.phase_decision_ids
            if (decision := decisions_by_id.get(did)) is not None
        ]
        peptide_entries: list[dict[str, object]] = []
        for record in peptides_by_candidate.get(candidate.candidate_id, []):
            cdna_mt_start = built.mt_translation.cds_start + 3 * record.mt_start
            cdna_mt_end = cdna_mt_start + 3 * record.length
            covering: set[str] = set()
            for aa_index in range(record.mt_start, record.mt_start + record.length):
                covering.update(built.mt_translation.aa_sources[aa_index])
            for boundary_nt, source_key in built.mt_applied.deletion_boundaries:
                if cdna_mt_start < boundary_nt < cdna_mt_end:
                    covering.add(source_key)
            peptide_entries.append(
                {
                    "peptide_id": record.peptide_id,
                    "unique_peptide_id": unique_peptide_id(record.mt_peptide),
                    "length": record.length,
                    "mt_start": record.mt_start,
                    "wt_start": record.wt_start,
                    "mt_peptide": record.mt_peptide,
                    "wt_peptide": record.wt_peptide,
                    "cdna_mt_start": cdna_mt_start,
                    "cdna_mt_end": cdna_mt_end,
                    "covering_variants": sorted(covering),
                    "in_same_wt_protein": record.in_same_wt_protein,
                }
            )
        records.append(
            {
                "schema_version": "1.0",
                "candidate_id": candidate.candidate_id,
                "phase": {
                    "haplotype": candidate.haplotype,
                    "merged_haplotypes": list(candidate.merged_haplotypes),
                    "phase_status": str(candidate.phase_status),
                    "phase_set": candidate.phase_set,
                    "phase_decision_ids": list(candidate.phase_decision_ids),
                    "phase_decisions": resolved_decisions,
                    "enumeration": {
                        "heterozygous_variant_count": built.plan.heterozygous_variant_count,
                        "phase_component_count": built.plan.phase_component_count,
                        "enumerated": built.plan.enumerated,
                        "combinatorial_limit_exceeded": built.plan.combinatorial_limit_exceeded,
                        "haplotype_combinations_required": (
                            built.plan.haplotype_combinations_required
                        ),
                    },
                    "warnings": list(candidate.warnings),
                },
                "transcript": {
                    "transcript_id": transcript.transcript_id,
                    "gene_id": transcript.gene_id,
                    "gene_name": transcript.gene_name,
                    "contig": transcript.contig,
                    "strand": transcript.strand,
                    "tags": sorted(transcript.tags),
                    "cdna_length": len(transcript_seq.sequence),
                    "cds_start_cdna": transcript_seq.cds_start,
                    "cds_end_cdna": transcript_seq.cds_end,
                },
                "cdna": {
                    "wt_length": len(built.wt_applied.sequence),
                    "mt_length": len(built.mt_applied.sequence),
                    "wt_sha256": _sha256_text(built.wt_applied.sequence),
                    "mt_sha256": _sha256_text(built.mt_applied.sequence),
                    "wt_edits": [json_ready(edit) for edit in built.wt_applied.edits],
                    "mt_edits": [json_ready(edit) for edit in built.mt_applied.edits],
                },
                "protein": {
                    "wt_cds_start_cdna": built.wt_translation.cds_start,
                    "mt_cds_start_cdna": built.mt_translation.cds_start,
                    "wt_length": len(candidate.wt_protein),
                    "mt_length": len(candidate.mt_protein),
                    "wt_sha256": _sha256_text(candidate.wt_protein),
                    "mt_sha256": _sha256_text(candidate.mt_protein),
                    "wt_no_terminal_stop": built.wt_translation.no_terminal_stop,
                    "mt_no_terminal_stop": built.mt_translation.no_terminal_stop,
                    "affected_positions": sorted(candidate.affected_positions),
                    "affected_boundaries": sorted(candidate.affected_boundaries),
                    "merged_equivalent_haplotypes": built.merged_equivalent_haplotypes,
                },
                "peptides": peptide_entries,
            }
        )
    return records


def _encode_mt_to_wt_segments(mt_to_wt: list[int | None]) -> list[dict[str, int]]:
    segments: list[dict[str, int]] = []
    seg_mt_start: int | None = None
    seg_wt_start: int | None = None
    seg_length = 0
    for mt_idx, wt_idx in enumerate(mt_to_wt):
        if (
            wt_idx is not None
            and seg_mt_start is not None
            and seg_wt_start is not None
            and mt_idx == seg_mt_start + seg_length
            and wt_idx == seg_wt_start + seg_length
        ):
            seg_length += 1
            continue
        if seg_mt_start is not None and seg_wt_start is not None:
            segments.append(
                {
                    "mt_start": seg_mt_start,
                    "wt_start": seg_wt_start,
                    "length": seg_length,
                }
            )
            seg_mt_start = None
            seg_wt_start = None
            seg_length = 0
        if wt_idx is not None:
            seg_mt_start = mt_idx
            seg_wt_start = wt_idx
            seg_length = 1
    if seg_mt_start is not None and seg_wt_start is not None:
        segments.append(
            {
                "mt_start": seg_mt_start,
                "wt_start": seg_wt_start,
                "length": seg_length,
            }
        )
    return segments


def _candidate_payload(candidate: ProteinCandidate) -> dict[str, object]:
    transcript = candidate.transcript
    return {
        "candidate_id": candidate.candidate_id,
        "haplotype": candidate.haplotype,
        "merged_haplotypes": list(candidate.merged_haplotypes),
        "phase_status": str(candidate.phase_status),
        "phase_set": candidate.phase_set,
        "phase_decision_ids": list(candidate.phase_decision_ids),
        "warnings": list(candidate.warnings),
        "somatic_variants": json_ready(candidate.somatic_variants),
        "germline_variants": json_ready(candidate.germline_variants),
        "transcript": {
            "transcript_id": transcript.transcript_id,
            "gene_id": transcript.gene_id,
            "gene_name": transcript.gene_name,
            "contig": transcript.contig,
            "strand": transcript.strand,
            "interval": json_ready(transcript.interval),
            "biotype": transcript.biotype,
            "tags": sorted(transcript.tags),
            "exon_count": len(transcript.exons),
            "cds_count": len(transcript.cds),
        },
        "wt_protein": candidate.wt_protein,
        "mt_protein": candidate.mt_protein,
        "wt_protein_length": len(candidate.wt_protein),
        "mt_protein_length": len(candidate.mt_protein),
        "affected_positions": sorted(candidate.affected_positions),
        "affected_boundaries": sorted(candidate.affected_boundaries),
        "mt_to_wt_segments": _encode_mt_to_wt_segments(candidate.mt_to_wt),
    }


def _resolve_references_metadata(
    gtf: str | Path,
    reference_fasta: str | Path,
    vep_version: str | None,
) -> dict[str, object]:
    import pysam

    references = gtf_reference_metadata(gtf)
    if references["assembly"] == "unknown":
        with pysam.FastaFile(str(reference_fasta)) as fasta:
            for name, length in zip(fasta.references, fasta.lengths, strict=True):
                if canonical_contig(name) == "chr1" and length == GRCH38_LENGTHS["chr1"]:
                    references["assembly"] = "GRCh38"
                    break
    if vep_version:
        match = re.search(r"(\d+)", vep_version)
        if match:
            references["ensembl"] = int(match.group(1))
    if references["ensembl"] is None:
        references["ensembl"] = "unknown"
    return references


def build_results(
    annotated_vcf: str | Path,
    reference_fasta: str | Path,
    gtf: str | Path,
    peptide_lengths: tuple[int, ...],
    output_dir: str | Path,
    tool_versions: dict[str, str] | None = None,
    phase_decisions: str | Path | None = None,
    max_unknown_variants: int = DEFAULT_MAX_UNKNOWN_VARIANTS,
    max_haplotype_combinations: int = DEFAULT_MAX_HAPLOTYPE_COMBINATIONS,
) -> dict[str, object]:
    output_dir = Path(output_dir)
    expected_outputs = [
        output_dir / name
        for name in (
            "peptides.tsv",
            "peptides.fasta",
            "unique_peptides.tsv",
            "peptide_sources.jsonl",
            "proteins.fasta",
            "candidates.jsonl",
            "sequence_audit.jsonl",
            "rejected.tsv",
            "run.json",
        )
    ]
    inputs_to_check: tuple[str | Path, ...] = (
        (annotated_vcf, reference_fasta, gtf, phase_decisions)
        if phase_decisions is not None
        else (annotated_vcf, reference_fasta, gtf)
    )
    assert_distinct_outputs(
        inputs_to_check,
        expected_outputs,
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    candidates, rejections, variants, sample, context = _build_candidates_with_decisions(
        annotated_vcf,
        reference_fasta,
        gtf,
        phase_decisions=phase_decisions,
        peptide_lengths=peptide_lengths,
        max_unknown_variants=max_unknown_variants,
        max_haplotype_combinations=max_haplotype_combinations,
    )
    peptides = generate_peptides(candidates, peptide_lengths)
    unique_peptides = aggregate_unique_peptides(peptides)
    audit_records = _build_sequence_audit_records(candidates, peptides, context)
    outputs = {
        "peptides_tsv": output_dir / "peptides.tsv",
        "peptides_fasta": output_dir / "peptides.fasta",
        "unique_peptides_tsv": output_dir / "unique_peptides.tsv",
        "peptide_sources_jsonl": output_dir / "peptide_sources.jsonl",
        "proteins_fasta": output_dir / "proteins.fasta",
        "candidates_jsonl": output_dir / "candidates.jsonl",
        "sequence_audit_jsonl": output_dir / "sequence_audit.jsonl",
        "rejected_tsv": output_dir / "rejected.tsv",
        "run_json": output_dir / "run.json",
    }
    write_peptide_tsv(outputs["peptides_tsv"], peptides)
    write_peptide_fasta(outputs["peptides_fasta"], peptides)
    write_unique_peptide_tsv(outputs["unique_peptides_tsv"], unique_peptides)
    write_peptide_sources_jsonl(outputs["peptide_sources_jsonl"], unique_peptides)
    write_protein_fasta(outputs["proteins_fasta"], candidates)
    write_jsonl(outputs["candidates_jsonl"], (_candidate_payload(item) for item in candidates))
    write_jsonl(outputs["sequence_audit_jsonl"], audit_records)
    write_rejections(outputs["rejected_tsv"], rejections)
    candidate_keys = set(context.participating_variant_keys)
    rejected_keys = {rejection.source for rejection in rejections}
    variant_outcomes = {
        variant.key: (
            "candidate"
            if variant.key in candidate_keys
            else "rejected"
            if variant.key in rejected_keys
            else "no_candidate"
        )
        for variant in variants
    }
    versions = dict(tool_versions or {})
    vep_version = vep_header_version(annotated_vcf)
    if vep_version:
        versions["vep"] = vep_version
    references_payload = _resolve_references_metadata(gtf, reference_fasta, vep_version)
    inputs_payload: dict[str, object] = {
        "annotated_vcf": {
            "path": str(Path(annotated_vcf).resolve()),
            "sha256": sha256_file(annotated_vcf),
        },
        "reference_fasta": {
            "path": str(Path(reference_fasta).resolve()),
            "sha256": sha256_file(reference_fasta),
        },
        "gtf": {"path": str(Path(gtf).resolve()), "sha256": sha256_file(gtf)},
    }
    statistics_payload: dict[str, object] = {
        "input_variants": len(variants),
        "candidates": len(candidates),
        "ambiguous_candidates": sum(
            1 for item in candidates if item.phase_status is PhaseStatus.AMBIGUOUS
        ),
        "combinatorial_limit_candidates": sum(
            1 for item in candidates if item.phase_status is PhaseStatus.COMBINATORIAL_LIMIT
        ),
        "combinatorial_limit_clusters": context.combinatorial_limit_clusters,
        "merged_equivalent_candidates": context.merged_equivalent_candidates,
        "peptides": len(peptides),
        "unique_peptides": len(unique_peptides),
        "rejections": len(rejections),
        "variant_outcomes": {
            outcome: list(variant_outcomes.values()).count(outcome)
            for outcome in ("candidate", "no_candidate", "rejected")
        },
    }
    decision_set = context.decision_set
    if phase_decisions is not None and decision_set is not None:
        inputs_payload["phase_decisions"] = {
            "path": str(Path(phase_decisions).resolve()),
            "sha256": sha256_file(phase_decisions),
        }
        statistics_payload["phase_decisions"] = {
            "input_pairs": len(decision_set.decisions),
            "candidates_with_decisions": sum(
                1 for item in candidates if item.phase_decision_ids
            ),
            "conflict_candidates": sum(
                1 for item in candidates if "phase_conflict" in item.warnings
            ),
        }
    run_payload: dict[str, object] = {
        "sample": sample,
        "references": references_payload,
        "inputs": inputs_payload,
        "parameters": {
            "peptide_lengths": list(peptide_lengths),
            "max_unknown_variants": max_unknown_variants,
            "max_haplotype_combinations": max_haplotype_combinations,
        },
        "tool_versions": versions,
        "statistics": statistics_payload,
        "variant_outcomes": variant_outcomes,
        "outputs": {name: path.name for name, path in outputs.items()},
    }
    write_json(outputs["run_json"], run_payload)
    return run_payload
