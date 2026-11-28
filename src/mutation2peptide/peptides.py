from __future__ import annotations

import hashlib
from pathlib import Path

from .annotation import (
    phased_vcf_header_sha256,
    read_annotated_variants,
    vep_header_version,
)
from .haplotypes import PhaseDecisionSet, group_candidate_haplotypes, load_phase_decisions
from .models import (
    PeptideRecord,
    PhaseStatus,
    ProjectedVariant,
    ProteinCandidate,
    Rejection,
    Transcript,
    Variant,
    VariantOrigin,
    json_ready,
)
from .outputs import (
    assert_distinct_outputs,
    write_json,
    write_jsonl,
    write_peptide_fasta,
    write_peptide_tsv,
    write_protein_fasta,
    write_rejections,
)
from .sequence import (
    apply_variants,
    map_mt_to_wt,
    somatic_effects,
    translate_applied,
)
from .transcripts import (
    ProjectionError,
    assemble_transcript,
    fasta_contig_map,
    load_transcripts,
    project_variant,
)
from .variants import sha256_file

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
    if any("splice" in consequence for consequence in variant.consequences):
        return "splice_consequence"
    return None


def _coding_variant(variant: Variant) -> bool:
    return bool(CODING_CONSEQUENCES.intersection(variant.consequences))


def _candidate_groups(
    somatic: list[Variant],
    germline: list[Variant],
    seed_keys: set[str] | None = None,
) -> list[tuple[str, str | None, list[Variant], list[Variant], PhaseStatus]]:
    return [
        (
            group.haplotype,
            group.phase_set,
            group.somatic_variants,
            group.germline_variants,
            group.phase_status,
        )
        for group in group_candidate_haplotypes(somatic, germline, seed_keys, decisions=None)
    ]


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
    for warning in extra_warnings:
        if warning not in warnings:
            warnings.append(warning)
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
    return ProteinCandidate(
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


def _build_candidates_with_decisions(
    annotated_vcf: str | Path,
    reference_fasta: str | Path,
    gtf: str | Path,
    phase_decisions: str | Path | PhaseDecisionSet | None = None,
) -> tuple[list[ProteinCandidate], list[Rejection], list[Variant], str, PhaseDecisionSet | None]:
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
    with pysam.FastaFile(str(reference_fasta)) as fasta:
        contig_map = fasta_contig_map(fasta)
        ordered_annotations = sorted(by_transcript.items(), key=lambda item: item[0])
        resolved: list[tuple[Transcript, list[Variant]]] = []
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
            resolved.append((transcript, variants))

        resolved.sort(key=lambda item: _transcript_priority(item[0]))
        for transcript, variants in resolved:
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
            unsupported = [
                (variant, reason)
                for variant in variants
                if (reason := _variant_has_unsupported_consequence(variant)) is not None
            ]
            if unsupported:
                rejections.extend(
                    Rejection("build", variant.key, transcript.transcript_id, reason)
                    for variant, reason in unsupported
                )
                continue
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
            projection_failed = False
            for variant in sequence_variants:
                try:
                    projected_by_key[variant.key] = project_variant(variant, transcript_sequence)
                except ProjectionError as exc:
                    projection_failed = True
                    rejections.append(
                        Rejection(
                            "build",
                            variant.key,
                            transcript.transcript_id,
                            "projection_failed",
                            str(exc),
                        )
                    )
            if projection_failed:
                continue
            somatic = [
                variant for variant in sequence_variants if variant.origin is VariantOrigin.SOMATIC
            ]
            germline = [
                variant for variant in sequence_variants if variant.origin is VariantOrigin.GERMLINE
            ]
            for group in group_candidate_haplotypes(
                somatic,
                germline,
                {variant.key for variant in somatic_coding},
                decisions=decision_set,
            ):
                try:
                    candidate = _build_candidate(
                        transcript_sequence,
                        projected_by_key,
                        group.haplotype,
                        group.phase_set,
                        group.somatic_variants,
                        group.germline_variants,
                        group.phase_status,
                        extra_warnings=group.warnings,
                        phase_decision_ids=group.phase_decision_ids,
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
                candidates.append(candidate)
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
    return candidates, rejections, all_variants, sample, decision_set


def build_candidates(
    annotated_vcf: str | Path,
    reference_fasta: str | Path,
    gtf: str | Path,
    phase_decisions: str | Path | PhaseDecisionSet | None = None,
) -> tuple[list[ProteinCandidate], list[Rejection], list[Variant], str]:
    candidates, rejections, all_variants, sample, _ = _build_candidates_with_decisions(
        annotated_vcf,
        reference_fasta,
        gtf,
        phase_decisions=phase_decisions,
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
                wt_start, wt_peptide = _paired_wt_window(candidate, start, length)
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
                        mt_peptide=candidate.mt_protein[start:end],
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
                    )
                )
    return records


def _candidate_payload(candidate: ProteinCandidate) -> dict[str, object]:
    return json_ready(candidate)


def build_results(
    annotated_vcf: str | Path,
    reference_fasta: str | Path,
    gtf: str | Path,
    peptide_lengths: tuple[int, ...],
    output_dir: str | Path,
    tool_versions: dict[str, str] | None = None,
    phase_decisions: str | Path | None = None,
) -> dict[str, object]:
    output_dir = Path(output_dir)
    expected_outputs = [
        output_dir / name
        for name in (
            "peptides.tsv",
            "peptides.fasta",
            "proteins.fasta",
            "candidates.jsonl",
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
    candidates, rejections, variants, sample, decision_set = _build_candidates_with_decisions(
        annotated_vcf,
        reference_fasta,
        gtf,
        phase_decisions=phase_decisions,
    )
    peptides = generate_peptides(candidates, peptide_lengths)
    outputs = {
        "peptides_tsv": output_dir / "peptides.tsv",
        "peptides_fasta": output_dir / "peptides.fasta",
        "proteins_fasta": output_dir / "proteins.fasta",
        "candidates_jsonl": output_dir / "candidates.jsonl",
        "rejected_tsv": output_dir / "rejected.tsv",
        "run_json": output_dir / "run.json",
    }
    write_peptide_tsv(outputs["peptides_tsv"], peptides)
    write_peptide_fasta(outputs["peptides_fasta"], peptides)
    write_protein_fasta(outputs["proteins_fasta"], candidates)
    write_jsonl(outputs["candidates_jsonl"], (_candidate_payload(item) for item in candidates))
    write_rejections(outputs["rejected_tsv"], rejections)
    candidate_keys = {
        variant.key
        for candidate in candidates
        for variant in [*candidate.somatic_variants, *candidate.germline_variants]
    }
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
    if vep_version := vep_header_version(annotated_vcf):
        versions["vep"] = vep_version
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
        "peptides": len(peptides),
        "rejections": len(rejections),
        "variant_outcomes": {
            outcome: list(variant_outcomes.values()).count(outcome)
            for outcome in ("candidate", "no_candidate", "rejected")
        },
    }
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
        "references": {
            "assembly": "GRCh38.p14",
            "gencode": "v50",
            "ensembl": 116,
        },
        "inputs": inputs_payload,
        "parameters": {"peptide_lengths": list(peptide_lengths)},
        "tool_versions": versions,
        "statistics": statistics_payload,
        "variant_outcomes": variant_outcomes,
        "outputs": {name: path.name for name, path in outputs.items()},
    }
    write_json(outputs["run_json"], run_payload)
    return run_payload
