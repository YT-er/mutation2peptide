from __future__ import annotations

import csv
import json
import os
import platform
from collections import Counter, OrderedDict
from dataclasses import dataclass, field
from enum import StrEnum
from itertools import combinations
from pathlib import Path

import pysam

from . import __version__
from .models import VariantOrigin
from .outputs import assert_distinct_outputs, temporary_path_for, write_json
from .phase_common import (
    PhasedVariant,
    classify_dna_evidence,
    expected_concordance,
    matching_ends,
    pair_id,
    pair_pattern_direction,
    pair_support_counts,
    vcf_relation,
)
from .variants import (
    allele_event_length,
    canonical_contig,
    gt_string,
    is_symbolic_allele,
    sha256_file,
)

TILE_SIZE = 65_536
MAX_CACHED_TILES = 256
INDEL_FLANK = 10
MAX_REPEAT_FLANK = 64
MATE_TILE_SIZE = 8192
MAX_CACHED_MATE_TILES = 128

PAIR_FIELDS = (
    "pair_id",
    "sample",
    "phased_vcf_sha256",
    "min_informative_fragments",
    "min_dominant_fraction",
    "contig",
    "variant_a",
    "origin_a",
    "gt_a",
    "ps_a",
    "phase_source_a",
    "variant_b",
    "origin_b",
    "gt_b",
    "ps_b",
    "phase_source_b",
    "start_distance_bp",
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
    "dominant_fraction",
    "evidence_relation",
    "vcf_relation",
    "concordance",
)


class AlleleCall(StrEnum):
    REF = "REF"
    ALT = "ALT"
    OTHER = "OTHER"
    NO_CALL = "NO_CALL"
    CONFLICT = "CONFLICT"


EvidenceVariant = PhasedVariant


@dataclass(frozen=True)
class AlleleObservation:
    call: AlleleCall
    reason: str = ""
    min_base_quality: int | None = None


@dataclass
class PairEvidence:
    variant_a: EvidenceVariant
    variant_b: EvidenceVariant
    counts: Counter[str] = field(default_factory=Counter)

    @property
    def pair_id(self) -> str:
        return pair_id(
            str(self.variant_a.origin),
            self.variant_a.key,
            str(self.variant_b.origin),
            self.variant_b.key,
        )

    def add(self, category: str) -> None:
        self.counts[category] += 1


@dataclass(frozen=True)
class _ReconstructedSequence:
    sequence: str
    min_base_quality: int | None


def _variant_sort_key(variant: EvidenceVariant) -> tuple[int, int, str, str, str]:
    return variant.sort_key


def _canonical_name_map(names: tuple[str, ...] | list[str], label: str) -> dict[str, str]:
    mapping: dict[str, str] = {}
    for name in names:
        canonical = canonical_contig(name)
        if canonical is None:
            continue
        if canonical in mapping:
            raise ValueError(f"{label} contains duplicate aliases for {canonical}")
        mapping[canonical] = name
    return mapping


def _record_to_variant(record, sample: str) -> EvidenceVariant:
    genotype = tuple(record.samples[sample].get("GT") or ())
    origin = VariantOrigin(str(record.info["M2P_ORIGIN"]))
    phase_source = str(record.info["M2P_PHASE_SOURCE"])
    phase_set = record.samples[sample].get("PS")
    return EvidenceVariant(
        contig=canonical_contig(record.contig) or record.contig,
        start=record.start,
        ref=record.ref.upper(),
        alt=record.alts[0].upper(),
        origin=origin,
        genotype=tuple(int(allele) for allele in genotype),
        phased=record.samples[sample].phased,
        phase_set=str(phase_set) if phase_set is not None else None,
        phase_source=phase_source,
    )


class _ReferenceTileCache:
    def __init__(
        self,
        fasta: pysam.FastaFile,
        contigs: dict[str, str],
        max_tiles: int = MAX_CACHED_TILES,
    ) -> None:
        self.fasta = fasta
        self.contigs = contigs
        self.max_tiles = max_tiles
        self.cache: OrderedDict[tuple[str, int], str] = OrderedDict()

    def _tile(self, contig: str, tile_start: int) -> str:
        key = (contig, tile_start)
        if key in self.cache:
            self.cache.move_to_end(key)
            return self.cache[key]
        name = self.contigs[contig]
        tile_end = min(tile_start + TILE_SIZE, self.fasta.get_reference_length(name))
        sequence = self.fasta.fetch(name, tile_start, tile_end).upper()
        self.cache[key] = sequence
        if len(self.cache) > self.max_tiles:
            self.cache.popitem(last=False)
        return sequence

    def fetch(self, contig: str, start: int, end: int) -> str:
        if start < 0 or end < start:
            raise ValueError(f"invalid reference interval: {contig}:{start}-{end}")
        pieces: list[str] = []
        position = start
        while position < end:
            tile_start = position // TILE_SIZE * TILE_SIZE
            tile = self._tile(contig, tile_start)
            piece_end = min(end, tile_start + len(tile))
            if piece_end <= position:
                raise ValueError(f"reference interval exceeds {contig} length: {start}-{end}")
            pieces.append(tile[position - tile_start : piece_end - tile_start])
            position = piece_end
        return "".join(pieces)


class _VariantTileCache:
    def __init__(
        self,
        path: Path,
        sample: str,
        contigs: dict[str, str],
        max_tiles: int = MAX_CACHED_TILES,
    ) -> None:
        self.vcf = pysam.VariantFile(str(path))
        self.sample = sample
        self.contigs = contigs
        self.max_tiles = max_tiles
        self.cache: OrderedDict[tuple[str, int], tuple[EvidenceVariant, ...]] = OrderedDict()

    def close(self) -> None:
        self.vcf.close()

    def _tile(self, contig: str, tile_start: int) -> tuple[EvidenceVariant, ...]:
        key = (contig, tile_start)
        if key in self.cache:
            self.cache.move_to_end(key)
            return self.cache[key]
        records = tuple(
            _record_to_variant(record, self.sample)
            for record in self.vcf.fetch(
                self.contigs[contig], tile_start, tile_start + TILE_SIZE
            )
            if record.start >= tile_start and record.start < tile_start + TILE_SIZE
        )
        self.cache[key] = records
        if len(self.cache) > self.max_tiles:
            self.cache.popitem(last=False)
        return records

    def variants_for_interval(
        self, contig: str, start: int, end: int
    ) -> tuple[EvidenceVariant, ...]:
        if end <= start:
            return ()
        variants: dict[str, EvidenceVariant] = {}
        first_tile = start // TILE_SIZE * TILE_SIZE
        final_tile = (end - 1) // TILE_SIZE * TILE_SIZE
        for tile_start in range(first_tile, final_tile + TILE_SIZE, TILE_SIZE):
            for variant in self._tile(contig, tile_start):
                if start <= variant.start and variant.end <= end and variant.is_heterozygous:
                    variants[variant.full_key] = variant
        return tuple(sorted(variants.values(), key=_variant_sort_key))

    def has_other_heterozygous(
        self, contig: str, start: int, end: int, exclude_full_key: str
    ) -> bool:
        if end <= start:
            return False
        first_tile = start // TILE_SIZE * TILE_SIZE
        final_tile = (end - 1) // TILE_SIZE * TILE_SIZE
        for tile_start in range(first_tile, final_tile + TILE_SIZE, TILE_SIZE):
            for variant in self._tile(contig, tile_start):
                if (
                    start <= variant.start
                    and variant.end <= end
                    and variant.is_heterozygous
                    and variant.full_key != exclude_full_key
                ):
                    return True
        return False


class _MateTileCache:
    def __init__(
        self,
        alignment_file: pysam.AlignmentFile,
        alignment_contigs: dict[str, str],
        alignment_lengths: dict[str, int],
        max_tiles: int = MAX_CACHED_MATE_TILES,
    ) -> None:
        self.alignment_file = alignment_file
        self.alignment_contigs = alignment_contigs
        self.alignment_lengths = alignment_lengths
        self.max_tiles = max_tiles
        self.cache: OrderedDict[
            tuple[str, int], dict[tuple[str, int, bool], list[pysam.AlignedSegment]]
        ] = OrderedDict()

    def _tile(
        self, contig: str, tile_start: int
    ) -> dict[tuple[str, int, bool], list[pysam.AlignedSegment]]:
        key = (contig, tile_start)
        if key in self.cache:
            self.cache.move_to_end(key)
            return self.cache[key]
        index: dict[tuple[str, int, bool], list[pysam.AlignedSegment]] = {}
        tile_end = min(tile_start + MATE_TILE_SIZE, self.alignment_lengths[contig])
        if tile_start < tile_end:
            for candidate in self.alignment_file.fetch(
                self.alignment_contigs[contig],
                tile_start,
                tile_end,
                multiple_iterators=True,
            ):
                if (
                    candidate.reference_start is None
                    or candidate.reference_start < tile_start
                    or candidate.reference_start >= tile_end
                    or candidate.query_name is None
                ):
                    continue
                mate_key = (
                    candidate.query_name,
                    candidate.reference_start,
                    candidate.is_read1,
                )
                index.setdefault(mate_key, []).append(candidate)
        self.cache[key] = index
        if len(self.cache) > self.max_tiles:
            self.cache.popitem(last=False)
        return index

    def find_mate(
        self, contig: str, read: pysam.AlignedSegment
    ) -> pysam.AlignedSegment | None:
        mate_start = read.next_reference_start
        if mate_start < 0 or read.query_name is None:
            return None
        tile = self._tile(contig, mate_start // MATE_TILE_SIZE * MATE_TILE_SIZE)
        candidates = tile.get((read.query_name, mate_start, not read.is_read1))
        if not candidates:
            return None
        primary = [
            cand
            for cand in candidates
            if not cand.is_secondary and not cand.is_supplementary and not cand.is_unmapped
        ]
        pool = primary or candidates
        for cand in pool:
            if (
                cand.next_reference_start == read.reference_start
                and cand.reference_id == read.reference_id
            ):
                return cand
        return pool[0]


def _validate_thresholds(
    min_mapq: int,
    min_base_quality: int,
    min_informative_fragments: int,
    min_dominant_fraction: float,
) -> None:
    if min_mapq < 0:
        raise ValueError("min_mapq must be >= 0")
    if min_base_quality < 0:
        raise ValueError("min_base_quality must be >= 0")
    if min_informative_fragments < 1:
        raise ValueError("min_informative_fragments must be >= 1")
    if not 0 < min_dominant_fraction <= 1:
        raise ValueError("min_dominant_fraction must be > 0 and <= 1")


def _require_input_files(phased_vcf: Path, alignment: Path, reference: Path) -> None:
    for path, label in (
        (phased_vcf, "phased VCF"),
        (alignment, "alignment"),
        (reference, "reference FASTA"),
    ):
        if not path.is_file():
            raise ValueError(f"{label} not found: {path}")
    if phased_vcf.suffix != ".gz":
        raise ValueError(f"phased VCF must be bgzip-compressed: {phased_vcf}")
    if not any(Path(f"{phased_vcf}{suffix}").is_file() for suffix in (".tbi", ".csi")):
        raise ValueError(f"phased VCF index is missing: {phased_vcf}.tbi or .csi")
    if not Path(f"{reference}.fai").is_file():
        raise ValueError(f"FASTA index is missing: {reference}.fai")


def _validate_and_collect_variants(
    phased_vcf: Path,
    reference_cache: _ReferenceTileCache,
    reference_contigs: dict[str, str],
    alignment_contigs: dict[str, str],
    alignment_lengths: dict[str, int],
    reference_lengths: dict[str, int],
) -> tuple[str, dict[str, str], list[EvidenceVariant], Counter[str]]:
    stats: Counter[str] = Counter()
    seen: set[str] = set()
    somatic: list[EvidenceVariant] = []
    with pysam.VariantFile(str(phased_vcf)) as vcf:
        samples = list(vcf.header.samples)
        if len(samples) != 1:
            raise ValueError(
                f"{phased_vcf}: expected exactly one sample, found {len(samples)}"
            )
        sample = samples[0]
        for required in ("M2P_ORIGIN", "M2P_PHASE_SOURCE"):
            if required not in vcf.header.info:
                raise ValueError(f"{phased_vcf}: required INFO/{required} is missing")
        if "GT" not in vcf.header.formats:
            raise ValueError(f"{phased_vcf}: required FORMAT/GT is missing")
        vcf_contigs = _canonical_name_map(list(vcf.header.contigs), "VCF")

        for record in vcf:
            stats["variants_scanned"] += 1
            label = f"{record.contig}:{record.pos}"
            canonical = canonical_contig(record.contig)
            if canonical is None:
                raise ValueError(f"{phased_vcf}: unsupported contig at {label}")
            if canonical not in reference_contigs:
                raise ValueError(f"reference FASTA is missing {canonical}")
            if canonical not in alignment_contigs:
                raise ValueError(f"alignment is missing {canonical}")
            if alignment_lengths[canonical] != reference_lengths[canonical]:
                raise ValueError(
                    f"alignment/reference length mismatch for {canonical}: "
                    f"{alignment_lengths[canonical]} != {reference_lengths[canonical]}"
                )
            if list(record.filter.keys()) != ["PASS"]:
                raise ValueError(f"{phased_vcf}: non-PASS record at {label}")
            if not record.alts or len(record.alts) != 1:
                raise ValueError(f"{phased_vcf}: non-biallelic record at {label}")
            if is_symbolic_allele(record.alts[0]):
                raise ValueError(f"{phased_vcf}: symbolic allele at {label}")
            if allele_event_length(record.ref, record.alts[0]) >= 50:
                raise ValueError(f"{phased_vcf}: unsupported allele length at {label}")
            genotype = tuple(record.samples[sample].get("GT") or ())
            if not genotype or any(allele not in {0, 1} for allele in genotype):
                raise ValueError(f"{phased_vcf}: invalid biallelic GT at {label}")
            if 1 not in genotype:
                raise ValueError(f"{phased_vcf}: GT does not contain ALT at {label}")
            if "M2P_ORIGIN" not in record.info or "M2P_PHASE_SOURCE" not in record.info:
                raise ValueError(f"{phased_vcf}: missing phase provenance at {label}")
            try:
                variant = _record_to_variant(record, sample)
            except ValueError as exc:
                raise ValueError(f"{phased_vcf}: invalid origin at {label}: {exc}") from exc
            if variant.key in seen:
                raise ValueError(f"{phased_vcf}: duplicate normalized allele: {variant.key}")
            seen.add(variant.key)
            observed_ref = reference_cache.fetch(canonical, variant.start, variant.end)
            if observed_ref != variant.ref:
                raise ValueError(
                    f"{phased_vcf}: REF mismatch at {variant.key}: FASTA has {observed_ref}"
                )
            if variant.is_heterozygous:
                stats["eligible_heterozygous_variants"] += 1
                if variant.origin is VariantOrigin.SOMATIC:
                    somatic.append(variant)
                    stats["somatic_anchors"] += 1
            else:
                stats["homozygous_alt_excluded"] += 1
    return sample, vcf_contigs, sorted(somatic, key=_variant_sort_key), stats


def _read_group(read: pysam.AlignedSegment) -> str | None:
    try:
        return str(read.get_tag("RG"))
    except KeyError:
        return None


def _read_filter_reason(
    read: pysam.AlignedSegment,
    min_mapq: int,
    include_duplicates: bool,
    read_group_samples: dict[str, str],
    sample: str,
) -> str | None:
    if read.is_unmapped:
        return "unmapped"
    if read.is_secondary:
        return "secondary"
    if read.is_supplementary:
        return "supplementary"
    if read.is_qcfail:
        return "qc_fail"
    if read.is_duplicate and not include_duplicates:
        return "duplicate"
    if read.mapping_quality < min_mapq:
        return "low_mapq"
    read_group = _read_group(read)
    if read_group is None:
        return "missing_read_group"
    if read_group_samples.get(read_group) != sample:
        return "sample_mismatch"
    return None


def _can_merge_mate(read: pysam.AlignedSegment) -> bool:
    return bool(
        read.is_paired
        and read.is_proper_pair
        and not read.mate_is_unmapped
        and read.next_reference_id == read.reference_id
    )


def _processing_key(read: pysam.AlignedSegment, read_group: str) -> tuple[str, str, str]:
    if _can_merge_mate(read):
        member = "fragment"
    elif read.is_read1:
        member = "read1"
    elif read.is_read2:
        member = "read2"
    else:
        member = f"segment:{read.reference_start}:{read.flag}"
    return read_group, read.query_name, member


def _reconstruct_interval(
    read: pysam.AlignedSegment,
    start: int,
    end: int,
    min_base_quality: int,
) -> tuple[_ReconstructedSequence | None, str]:
    if (
        read.reference_start is None
        or read.reference_end is None
        or read.reference_start > start
        or read.reference_end < end
    ):
        return None, "incomplete_coverage"
    sequence = read.query_sequence
    qualities = read.query_qualities
    if sequence is None:
        return None, "missing_query_sequence"
    if qualities is None:
        return None, "missing_base_quality"
    if not read.cigartuples:
        return None, "missing_cigar"

    query_position = 0
    reference_position = read.reference_start
    observed: list[str] = []
    min_bq: int | None = None
    covered_reference = 0
    for operation, length in read.cigartuples:
        if operation in {0, 7, 8}:  # M, =, X
            overlap_start = max(start, reference_position)
            overlap_end = min(end, reference_position + length)
            if overlap_start < overlap_end:
                q_start = query_position + (overlap_start - reference_position)
                q_end = query_position + (overlap_end - reference_position)
                observed.append(sequence[q_start:q_end])
                seg_min = min(qualities[q_start:q_end])
                min_bq = seg_min if min_bq is None else min(min_bq, seg_min)
                covered_reference += overlap_end - overlap_start
            query_position += length
            reference_position += length
        elif operation == 1:  # insertion after reference_position - 1
            if start < reference_position <= end and length > 0:
                observed.append(sequence[query_position : query_position + length])
                seg_min = min(qualities[query_position : query_position + length])
                min_bq = seg_min if min_bq is None else min(min_bq, seg_min)
            query_position += length
        elif operation == 2:  # deletion
            overlap_start = max(start, reference_position)
            overlap_end = min(end, reference_position + length)
            covered_reference += max(0, overlap_end - overlap_start)
            reference_position += length
        elif operation == 3:  # reference skip
            if reference_position < end and start < reference_position + length:
                return None, "reference_skip"
            reference_position += length
        elif operation == 4:  # soft clip
            query_position += length
        elif operation in {5, 6}:  # hard clip, pad
            continue
        else:
            return None, f"unsupported_cigar_operation_{operation}"

    if covered_reference != end - start:
        return None, "incomplete_coverage"
    if min_bq is not None and min_bq < min_base_quality:
        return None, "low_base_quality"
    return (
        _ReconstructedSequence(
            sequence="".join(observed).upper(),
            min_base_quality=min_bq,
        ),
        "",
    )


def _read_indel_events(
    read: pysam.AlignedSegment,
) -> list[tuple[str, int, int, str]]:
    if read.reference_start is None or read.query_sequence is None or not read.cigartuples:
        return []
    query_position = 0
    reference_position = read.reference_start
    events: list[tuple[str, int, int, str]] = []
    for operation, length in read.cigartuples:
        if operation in {0, 7, 8}:  # M, =, X
            query_position += length
            reference_position += length
        elif operation == 1:  # insertion before reference_position
            events.append(
                (
                    "insertion",
                    reference_position,
                    reference_position,
                    read.query_sequence[query_position : query_position + length].upper(),
                )
            )
            query_position += length
        elif operation == 2:  # deletion
            events.append(("deletion", reference_position, reference_position + length, ""))
            reference_position += length
        elif operation == 3:  # reference skip
            reference_position += length
        elif operation == 4:  # soft clip
            query_position += length
        elif operation in {5, 6}:  # hard clip, pad
            continue
    return events


def _indel_search_window(
    read: pysam.AlignedSegment,
    variant: EvidenceVariant,
    reference_cache: _ReferenceTileCache,
) -> tuple[int, int] | None:
    if read.reference_start is None or read.reference_end is None:
        return None
    window_start = max(read.reference_start, variant.start - INDEL_FLANK)
    window_end = min(read.reference_end, variant.end + INDEL_FLANK)
    if window_start >= variant.start or window_end <= variant.end:
        return None

    left, right = matching_ends(variant.ref, variant.alt)
    ref_end = len(variant.ref) - right if right else len(variant.ref)
    alt_end = len(variant.alt) - right if right else len(variant.alt)
    ref_event = variant.ref[left:ref_end]
    alt_event = variant.alt[left:alt_end]
    if bool(ref_event) != bool(alt_event):
        unit = ref_event or alt_event
        unit_len = len(unit)
        max_start = max(read.reference_start, variant.start - MAX_REPEAT_FLANK)
        max_end = min(read.reference_end, variant.end + MAX_REPEAT_FLANK)
        if max_start < max_end:
            region = reference_cache.fetch(variant.contig, max_start, max_end)
            left_pos = variant.start + left
            while (
                left_pos - unit_len >= max_start
                and region[left_pos - unit_len - max_start : left_pos - max_start] == unit
            ):
                left_pos -= unit_len
            right_pos = variant.end - right
            while (
                right_pos + unit_len <= max_end
                and region[right_pos - max_start : right_pos + unit_len - max_start] == unit
            ):
                right_pos += unit_len
            window_start = min(window_start, max(read.reference_start, left_pos - 1))
            window_end = max(window_end, min(read.reference_end, right_pos + 1))
    return window_start, window_end


def _shifted_indel_call(
    read: pysam.AlignedSegment,
    variant: EvidenceVariant,
    reference_haplotype: str,
    alternate_haplotype: str,
    window_start: int,
    window_end: int,
    min_base_quality: int,
) -> AlleleObservation | None:
    left, right = matching_ends(variant.ref, variant.alt)
    ref_end = len(variant.ref) - right if right else len(variant.ref)
    alt_end = len(variant.alt) - right if right else len(variant.alt)
    ref_event = variant.ref[left:ref_end]
    alt_event = variant.alt[left:alt_end]
    if bool(ref_event) == bool(alt_event):
        return None

    target_kind = "deletion" if ref_event else "insertion"
    target_length = len(ref_event or alt_event)
    for kind, event_start, event_end, event_sequence in _read_indel_events(read):
        if kind != target_kind:
            continue
        event_length = event_end - event_start if kind == "deletion" else len(event_sequence)
        if event_length != target_length:
            continue
        if kind == "deletion":
            if event_start < window_start or event_end > window_end:
                continue
            offset_start = event_start - window_start
            offset_end = event_end - window_start
            event_haplotype = (
                reference_haplotype[:offset_start] + reference_haplotype[offset_end:]
            )
            anchored = window_start < event_start and event_end < window_end
        else:
            if event_start < window_start or event_start > window_end:
                continue
            offset = event_start - window_start
            event_haplotype = (
                reference_haplotype[:offset]
                + event_sequence
                + reference_haplotype[offset:]
            )
            anchored = window_start < event_start < window_end
        if event_haplotype == alternate_haplotype:
            if not anchored:
                return AlleleObservation(AlleleCall.NO_CALL, "missing_flank_anchor")
            event_span_start = event_start - 1 if kind == "insertion" else event_start
            span_start = min(variant.start, event_span_start)
            span_end = max(variant.end, event_end)
            span_reconstructed, span_reason = _reconstruct_interval(
                read, span_start, span_end, min_base_quality
            )
            if span_reconstructed is None:
                return AlleleObservation(AlleleCall.NO_CALL, span_reason)
            expected_span_alt = (
                reference_haplotype[span_start - window_start : variant.start - window_start]
                + variant.alt
                + reference_haplotype[variant.end - window_start : span_end - window_start]
            )
            if span_reconstructed.sequence != expected_span_alt:
                return AlleleObservation(
                    AlleleCall.OTHER,
                    "non_ref_non_alt_haplotype",
                    span_reconstructed.min_base_quality,
                )
            return AlleleObservation(
                AlleleCall.ALT,
                "equivalent_shifted_indel",
                span_reconstructed.min_base_quality,
            )
    return None


def _call_allele(
    read: pysam.AlignedSegment,
    variant: EvidenceVariant,
    reference_cache: _ReferenceTileCache,
    min_base_quality: int,
) -> AlleleObservation:
    if len(variant.ref) == len(variant.alt):
        reconstructed, reason = _reconstruct_interval(
            read, variant.start, variant.end, min_base_quality
        )
        if reconstructed is None:
            return AlleleObservation(AlleleCall.NO_CALL, reason)
        if reconstructed.sequence == variant.ref:
            call = AlleleCall.REF
            reason = ""
        elif reconstructed.sequence == variant.alt:
            call = AlleleCall.ALT
            reason = ""
        else:
            call = AlleleCall.OTHER
            reason = "non_ref_non_alt_sequence"
        return AlleleObservation(call, reason, reconstructed.min_base_quality)

    window = _indel_search_window(read, variant, reference_cache)
    if window is None:
        return AlleleObservation(AlleleCall.NO_CALL, "missing_flank_anchor")
    window_start, window_end = window
    target_reconstructed, reason = _reconstruct_interval(
        read, variant.start, variant.end, min_base_quality
    )
    if target_reconstructed is None:
        return AlleleObservation(AlleleCall.NO_CALL, reason)
    if target_reconstructed.sequence == variant.alt:
        return AlleleObservation(
            AlleleCall.ALT, "", target_reconstructed.min_base_quality
        )

    reference_haplotype = reference_cache.fetch(variant.contig, window_start, window_end)
    offset_start = variant.start - window_start
    offset_end = variant.end - window_start
    alternate_haplotype = (
        reference_haplotype[:offset_start]
        + variant.alt
        + reference_haplotype[offset_end:]
    )
    shifted_observation = _shifted_indel_call(
        read,
        variant,
        reference_haplotype,
        alternate_haplotype,
        window_start,
        window_end,
        min_base_quality,
    )
    if shifted_observation is not None:
        return shifted_observation
    if target_reconstructed.sequence == variant.ref:
        return AlleleObservation(
            AlleleCall.REF, "", target_reconstructed.min_base_quality
        )
    return AlleleObservation(
        AlleleCall.OTHER,
        "non_ref_non_alt_haplotype",
        target_reconstructed.min_base_quality,
    )


def _merge_observations(observations: list[AlleleObservation]) -> AlleleObservation:
    callable_observations = [
        observation for observation in observations if observation.call is not AlleleCall.NO_CALL
    ]
    if not callable_observations:
        reasons = sorted({observation.reason for observation in observations if observation.reason})
        return AlleleObservation(AlleleCall.NO_CALL, ",".join(reasons))
    calls = {observation.call for observation in callable_observations}
    qualities = [
        observation.min_base_quality
        for observation in callable_observations
        if observation.min_base_quality is not None
    ]
    if len(calls) == 1:
        call = next(iter(calls))
        reasons = sorted(
            {observation.reason for observation in callable_observations if observation.reason}
        )
        return AlleleObservation(call, ",".join(reasons), min(qualities) if qualities else None)
    return AlleleObservation(
        AlleleCall.CONFLICT,
        "overlapping_mate_conflict",
        min(qualities) if qualities else None,
    )


def _pair_category(call_a: AlleleCall, call_b: AlleleCall) -> str:
    if AlleleCall.NO_CALL in {call_a, call_b}:
        return "no_call"
    if call_a in {AlleleCall.OTHER, AlleleCall.CONFLICT} or call_b in {
        AlleleCall.OTHER,
        AlleleCall.CONFLICT,
    }:
        return "other_or_conflict"
    return f"{call_a.lower()}_{call_b.lower()}"


def _pair_result(
    pair: PairEvidence,
    min_informative_fragments: int,
    min_dominant_fraction: float,
) -> dict[str, object]:
    counts = pair.counts
    cis_support, trans_support = pair_support_counts(
        pair.variant_a.origin,
        pair.variant_b.origin,
        alt_alt=counts["alt_alt"],
        ref_alt=counts["ref_alt"],
        alt_ref=counts["alt_ref"],
    )
    informative, dominant, evidence_relation = classify_dna_evidence(
        cis_support,
        trans_support,
        min_informative_fragments,
        min_dominant_fraction,
    )
    vcf_rel = vcf_relation(pair.variant_a, pair.variant_b)
    concordance = expected_concordance(vcf_rel, evidence_relation)
    callable_fragments = sum(
        counts[category] for category in ("ref_ref", "ref_alt", "alt_ref", "alt_alt")
    )
    fragments_considered = callable_fragments + counts["other_or_conflict"] + counts["no_call"]
    return {
        "pair_id": pair.pair_id,
        "contig": pair.variant_a.contig,
        "variant_a": pair.variant_a.key,
        "origin_a": str(pair.variant_a.origin),
        "gt_a": gt_string(pair.variant_a.genotype, pair.variant_a.phased),
        "ps_a": pair.variant_a.phase_set or "",
        "phase_source_a": pair.variant_a.phase_source,
        "variant_b": pair.variant_b.key,
        "origin_b": str(pair.variant_b.origin),
        "gt_b": gt_string(pair.variant_b.genotype, pair.variant_b.phased),
        "ps_b": pair.variant_b.phase_set or "",
        "phase_source_b": pair.variant_b.phase_source,
        "start_distance_bp": pair.variant_b.start - pair.variant_a.start,
        "fragments_considered": fragments_considered,
        "callable_fragments": callable_fragments,
        "ref_ref": counts["ref_ref"],
        "ref_alt": counts["ref_alt"],
        "alt_ref": counts["alt_ref"],
        "alt_alt": counts["alt_alt"],
        "other_or_conflict": counts["other_or_conflict"],
        "no_call": counts["no_call"],
        "cis_support": cis_support,
        "trans_support": trans_support,
        "informative_fragments": informative,
        "dominant_fraction": "" if dominant is None else f"{dominant:.6f}",
        "evidence_relation": evidence_relation,
        "vcf_relation": vcf_rel,
        "concordance": concordance,
    }


def _write_pair_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    temporary = temporary_path_for(path)
    try:
        with temporary.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=PAIR_FIELDS, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def _segment_payload(read: pysam.AlignedSegment) -> dict[str, object]:
    return {
        "start_0based": read.reference_start,
        "end_0based_exclusive": read.reference_end,
        "mapq": read.mapping_quality,
        "reverse": read.is_reverse,
        "read1": read.is_read1,
        "read2": read.is_read2,
        "cigar": read.cigarstring or "",
    }


def _evaluate_fragment(
    read_group: str,
    query_name: str,
    segments: list[pysam.AlignedSegment],
    contig: str,
    variant_cache: _VariantTileCache,
    reference_cache: _ReferenceTileCache,
    min_base_quality: int,
    pairs: dict[tuple[str, str], PairEvidence],
    stats: Counter[str],
) -> dict[str, object] | None:
    variants: dict[str, EvidenceVariant] = {}
    for segment in segments:
        if segment.reference_start is None or segment.reference_end is None:
            continue
        for variant in variant_cache.variants_for_interval(
            contig, segment.reference_start, segment.reference_end
        ):
            variants[variant.full_key] = variant
    ordered_variants = sorted(variants.values(), key=_variant_sort_key)
    if len(ordered_variants) < 2:
        return None

    observations: dict[str, AlleleObservation] = {}
    for variant in ordered_variants:
        per_segment = [
            _call_allele(segment, variant, reference_cache, min_base_quality)
            for segment in segments
            if segment.reference_start is not None
            and segment.reference_end is not None
            and segment.reference_start <= variant.start
            and variant.end <= segment.reference_end
        ]
        if not per_segment:
            continue
        observation = _merge_observations(per_segment)
        observations[variant.full_key] = observation
        stats[f"allele_call_{observation.call.lower()}"] += 1
        if observation.call is AlleleCall.NO_CALL and observation.reason:
            for reason in observation.reason.split(","):
                stats[f"no_call_{reason}"] += 1

    pair_details: list[dict[str, object]] = []
    involved: set[str] = set()
    has_emittable_pair = False
    for variant_a, variant_b in combinations(ordered_variants, 2):
        if VariantOrigin.SOMATIC not in {variant_a.origin, variant_b.origin}:
            continue
        observation_a = observations.get(variant_a.full_key)
        observation_b = observations.get(variant_b.full_key)
        if observation_a is None or observation_b is None:
            continue
        key = (variant_a.full_key, variant_b.full_key)
        pair = pairs.setdefault(key, PairEvidence(variant_a, variant_b))
        category = _pair_category(observation_a.call, observation_b.call)
        pair.add(category)
        involved.update(key)
        if category != "no_call":
            has_emittable_pair = True
        direction = pair_pattern_direction(variant_a.origin, variant_b.origin, category)
        pair_details.append(
            {
                "pair_id": pair.pair_id,
                "variant_a": variant_a.key,
                "variant_b": variant_b.key,
                "pattern": category,
                "contributes": direction is not None,
                "direction": direction,
            }
        )
    if not has_emittable_pair:
        return None

    observation_payload = []
    for variant in ordered_variants:
        if variant.full_key not in involved:
            continue
        observation = observations[variant.full_key]
        observation_payload.append(
            {
                "variant": variant.key,
                "origin": str(variant.origin),
                "call": str(observation.call),
                "reason": observation.reason,
                "min_base_quality": observation.min_base_quality,
            }
        )
    return {
        "query_name": query_name,
        "read_group": read_group,
        "contig": contig,
        "segments": [_segment_payload(segment) for segment in segments],
        "observations": observation_payload,
        "pairs": pair_details,
    }


def generate_phase_evidence(
    phased_vcf: str | Path,
    alignment: str | Path,
    reference_fasta: str | Path,
    output_dir: str | Path,
    min_mapq: int = 20,
    min_base_quality: int = 20,
    min_informative_fragments: int = 3,
    min_dominant_fraction: float = 0.8,
    include_duplicates: bool = False,
    verbose: bool = False,
) -> dict[str, object]:
    """Report independent read-backed evidence without changing VCF phase."""

    _validate_thresholds(
        min_mapq,
        min_base_quality,
        min_informative_fragments,
        min_dominant_fraction,
    )
    phased_vcf = Path(phased_vcf)
    alignment_path = Path(alignment)
    reference_path = Path(reference_fasta)
    output_dir = Path(output_dir)
    _require_input_files(phased_vcf, alignment_path, reference_path)
    phased_vcf_sha256 = sha256_file(phased_vcf)
    if output_dir.exists() and not output_dir.is_dir():
        raise ValueError(f"output directory is not a directory: {output_dir}")
    output_dir.mkdir(parents=True, exist_ok=True)
    pair_path = output_dir / "phase_evidence.tsv"
    fragment_path = output_dir / "fragments.jsonl"
    run_path = output_dir / "run.json"
    assert_distinct_outputs(
        (phased_vcf, alignment_path, reference_path),
        (pair_path, fragment_path, run_path),
    )

    filter_counts: Counter[str] = Counter()
    pairs: dict[tuple[str, str], PairEvidence] = {}
    fragments_evaluated = 0
    fragments_emitted = 0
    alignments_seen = 0
    mates_retrieved = 0
    temporary_fragments = temporary_path_for(fragment_path)
    try:
        with (
            pysam.FastaFile(str(reference_path)) as fasta,
            pysam.AlignmentFile(
                str(alignment_path), reference_filename=str(reference_path)
            ) as alignment_file,
        ):
            if not alignment_file.has_index():
                raise ValueError(f"alignment index is missing: {alignment_path}")
            reference_contigs = _canonical_name_map(list(fasta.references), "FASTA")
            alignment_contigs = _canonical_name_map(
                list(alignment_file.references), "alignment"
            )
            reference_lengths = {
                contig: fasta.get_reference_length(name)
                for contig, name in reference_contigs.items()
            }
            alignment_lengths = {
                contig: alignment_file.get_reference_length(name)
                for contig, name in alignment_contigs.items()
            }
            reference_cache = _ReferenceTileCache(fasta, reference_contigs)
            sample, vcf_contigs, somatic_anchors, variant_stats = (
                _validate_and_collect_variants(
                    phased_vcf,
                    reference_cache,
                    reference_contigs,
                    alignment_contigs,
                    alignment_lengths,
                    reference_lengths,
                )
            )
            read_group_samples: dict[str, str] = {}
            for read_group in alignment_file.header.to_dict().get("RG", []):
                identifier = read_group.get("ID")
                rg_sample = read_group.get("SM")
                if identifier and rg_sample:
                    if (
                        identifier in read_group_samples
                        and read_group_samples[identifier] != rg_sample
                    ):
                        raise ValueError(f"alignment RG/{identifier} has conflicting SM values")
                    read_group_samples[str(identifier)] = str(rg_sample)
            alignment_samples = set(read_group_samples.values())
            if sample not in alignment_samples:
                observed = ", ".join(sorted(alignment_samples)) or "none"
                raise ValueError(
                    f"VCF sample {sample!r} is not present in BAM/CRAM RG/SM ({observed})"
                )

            variant_cache = _VariantTileCache(phased_vcf, sample, vcf_contigs)
            mate_cache = _MateTileCache(alignment_file, alignment_contigs, alignment_lengths)
            try:
                current_contig: str | None = None
                processed: set[tuple[str, str, str]] = set()
                with temporary_fragments.open("w") as fragment_handle:
                    for anchor in somatic_anchors:
                        if anchor.contig != current_contig:
                            current_contig = anchor.contig
                            processed.clear()
                        alignment_contig = alignment_contigs[anchor.contig]
                        for read in alignment_file.fetch(
                            alignment_contig,
                            anchor.start,
                            max(anchor.end, anchor.start + 1),
                            multiple_iterators=True,
                        ):
                            alignments_seen += 1
                            reason = _read_filter_reason(
                                read,
                                min_mapq,
                                include_duplicates,
                                read_group_samples,
                                sample,
                            )
                            if reason:
                                filter_counts[reason] += 1
                                continue
                            read_group = _read_group(read)
                            if read_group is None or read.query_name is None:
                                filter_counts["missing_fragment_identity"] += 1
                                continue
                            processing_key = _processing_key(read, read_group)
                            if processing_key in processed:
                                filter_counts["already_processed"] += 1
                                continue
                            processed.add(processing_key)
                            segments = [read]
                            if _can_merge_mate(read):
                                read_has_multiple = (
                                    read.reference_start is not None
                                    and read.reference_end is not None
                                    and len(
                                        variant_cache.variants_for_interval(
                                            anchor.contig,
                                            read.reference_start,
                                            read.reference_end,
                                        )
                                    )
                                    >= 2
                                )
                                mate_start = read.next_reference_start
                                mate_window_end = mate_start + max(
                                    (read.query_length or 250) * 4, 2000
                                )
                                mate_has_other = (
                                    mate_start >= 0
                                    and variant_cache.has_other_heterozygous(
                                        anchor.contig,
                                        mate_start,
                                        mate_window_end,
                                        anchor.full_key,
                                    )
                                )
                                if not (read_has_multiple or mate_has_other):
                                    filter_counts["mate_skipped_no_second_variant"] += 1
                                else:
                                    mate = mate_cache.find_mate(anchor.contig, read)
                                    if mate is None:
                                        filter_counts["mate_not_found"] += 1
                                    else:
                                        mates_retrieved += 1
                                        mate_reason = _read_filter_reason(
                                            mate,
                                            min_mapq,
                                            include_duplicates,
                                            read_group_samples,
                                            sample,
                                        )
                                        if mate_reason:
                                            filter_counts[f"mate_{mate_reason}"] += 1
                                        elif (
                                            _read_group(mate) == read_group
                                            and mate.reference_id == read.reference_id
                                        ):
                                            segments.append(mate)
                                        else:
                                            filter_counts["mate_identity_mismatch"] += 1
                            segments.sort(
                                key=lambda item: (
                                    item.reference_start,
                                    0 if item.is_read1 else 1,
                                    item.flag,
                                )
                            )
                            fragments_evaluated += 1
                            payload = _evaluate_fragment(
                                read_group,
                                read.query_name,
                                segments,
                                anchor.contig,
                                variant_cache,
                                reference_cache,
                                min_base_quality,
                                pairs,
                                variant_stats,
                            )
                            if payload is not None:
                                fragment_handle.write(json.dumps(payload, sort_keys=True) + "\n")
                                fragments_emitted += 1
            finally:
                variant_cache.close()

        ordered_pairs = sorted(
            pairs.values(),
            key=lambda pair: (_variant_sort_key(pair.variant_a), _variant_sort_key(pair.variant_b)),
        )
        rows = [
            _pair_result(pair, min_informative_fragments, min_dominant_fraction)
            for pair in ordered_pairs
        ]
        for row in rows:
            row.update(
                {
                    "sample": sample,
                    "phased_vcf_sha256": phased_vcf_sha256,
                    "min_informative_fragments": min_informative_fragments,
                    "min_dominant_fraction": repr(min_dominant_fraction),
                }
            )
        _write_pair_tsv(pair_path, rows)
        os.replace(temporary_fragments, fragment_path)

        evidence_relations = Counter(str(row["evidence_relation"]) for row in rows)
        vcf_relations = Counter(str(row["vcf_relation"]) for row in rows)
        concordance = Counter(str(row["concordance"]) for row in rows)
        run: dict[str, object] = {
            "schema_version": 2,
            "command": "phase-evidence",
            "inputs": {
                "phased_vcf": str(phased_vcf.resolve()),
                "alignment": str(alignment_path.resolve()),
                "reference_fasta": str(reference_path.resolve()),
            },
            "sample": sample,
            "phased_vcf_sha256": phased_vcf_sha256,
            "parameters": {
                "min_mapq": min_mapq,
                "min_base_quality": min_base_quality,
                "min_informative_fragments": min_informative_fragments,
                "min_dominant_fraction": min_dominant_fraction,
                "include_duplicates": include_duplicates,
            },
            "versions": {
                "mutation2peptide": __version__,
                "python": platform.python_version(),
                "pysam": pysam.__version__,
            },
            "statistics": {
                **dict(sorted(variant_stats.items())),
                "alignments_seen": alignments_seen,
                "mates_retrieved": mates_retrieved,
                "fragments_evaluated": fragments_evaluated,
                "fragments_emitted": fragments_emitted,
                "pairs": len(rows),
                "alignment_filters": dict(sorted(filter_counts.items())),
                "evidence_relations": dict(sorted(evidence_relations.items())),
                "vcf_relations": dict(sorted(vcf_relations.items())),
                "concordance": dict(sorted(concordance.items())),
            },
            "outputs": [
                "phase_evidence.tsv",
                "fragments.jsonl",
                "run.json",
            ],
        }
        write_json(run_path, run)
        if verbose:
            print(
                f"phase-evidence: {len(rows)} pairs, "
                f"{fragments_emitted} emitted fragments"
            )
        return run
    finally:
        temporary_fragments.unlink(missing_ok=True)
