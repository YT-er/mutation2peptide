from __future__ import annotations

import hashlib
from pathlib import Path

from .annotation import read_annotated_variants, vep_header_version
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
from .variants import sha256_file, variant_sort_key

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
    seed_keys = seed_keys or {variant.key for variant in somatic}
    seed_somatic = [variant for variant in somatic if variant.key in seed_keys]
    homozygous = sorted(
        [variant for variant in somatic if variant.is_homozygous_alt], key=variant_sort_key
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

    groups: list[tuple[str, str | None, list[Variant], list[Variant], PhaseStatus]] = []
    all_heterozygous = [variant for variant in [*somatic, *germline] if variant.is_heterozygous]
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
            (
                haplotype_label,
                phase_set,
                selected_somatic,
                selected_germline,
                PhaseStatus.INCOMPLETE if incomplete else PhaseStatus.COMPLETE,
            )
        )
    return groups


def _build_candidate(
    transcript_sequence,
    projected_by_key: dict[str, ProjectedVariant],
    haplotype: str,
    phase_set: str | None,
    somatic: list[Variant],
    germline: list[Variant],
    phase_status: PhaseStatus,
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
    )


def build_candidates(
    annotated_vcf: str | Path,
    reference_fasta: str | Path,
    gtf: str | Path,
) -> tuple[list[ProteinCandidate], list[Rejection], list[Variant], str]:
    import pysam

    by_transcript, all_variants, sample, transcript_labels = read_annotated_variants(annotated_vcf)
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
            for group in _candidate_groups(
                somatic,
                germline,
                {variant.key for variant in somatic_coding},
            ):
                haplotype, phase_set, selected_somatic, selected_germline, status = group
                try:
                    candidate = _build_candidate(
                        transcript_sequence,
                        projected_by_key,
                        haplotype,
                        phase_set,
                        selected_somatic,
                        selected_germline,
                        status,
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
                        for variant in selected_somatic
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
    assert_distinct_outputs(
        (annotated_vcf, reference_fasta, gtf),
        expected_outputs,
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    candidates, rejections, variants, sample = build_candidates(annotated_vcf, reference_fasta, gtf)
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
    run_payload: dict[str, object] = {
        "sample": sample,
        "references": {
            "assembly": "GRCh38.p14",
            "gencode": "v50",
            "ensembl": 116,
        },
        "inputs": {
            "annotated_vcf": {
                "path": str(Path(annotated_vcf).resolve()),
                "sha256": sha256_file(annotated_vcf),
            },
            "reference_fasta": {
                "path": str(Path(reference_fasta).resolve()),
                "sha256": sha256_file(reference_fasta),
            },
            "gtf": {"path": str(Path(gtf).resolve()), "sha256": sha256_file(gtf)},
        },
        "parameters": {"peptide_lengths": list(peptide_lengths)},
        "tool_versions": versions,
        "statistics": {
            "input_variants": len(variants),
            "candidates": len(candidates),
            "peptides": len(peptides),
            "rejections": len(rejections),
            "variant_outcomes": {
                outcome: list(variant_outcomes.values()).count(outcome)
                for outcome in ("candidate", "no_candidate", "rejected")
            },
        },
        "variant_outcomes": variant_outcomes,
        "outputs": {name: path.name for name, path in outputs.items()},
    }
    write_json(outputs["run_json"], run_payload)
    return run_payload
