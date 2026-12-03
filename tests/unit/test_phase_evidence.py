from __future__ import annotations

from pathlib import Path

import pysam

from mutation2peptide.models import VariantOrigin
from mutation2peptide.phase_evidence import (
    AlleleCall,
    AlleleObservation,
    EvidenceVariant,
    PairEvidence,
    _call_allele,
    _merge_observations,
    _pair_result,
    _read_filter_reason,
    _ReferenceTileCache,
)


def _variant(
    start: int,
    ref: str,
    alt: str,
    *,
    origin: VariantOrigin = VariantOrigin.SOMATIC,
    genotype: tuple[int, int] = (0, 1),
    phased: bool = True,
    phase_set: str | None = "10",
) -> EvidenceVariant:
    return EvidenceVariant(
        contig="chr1",
        start=start,
        ref=ref,
        alt=alt,
        origin=origin,
        genotype=genotype,
        phased=phased,
        phase_set=phase_set,
        phase_source="whatshap",
    )


def _read(
    sequence: str,
    cigar: list[tuple[int, int]],
    *,
    start: int = 0,
    qualities: list[int] | None = None,
    flag: int = 0,
) -> pysam.AlignedSegment:
    read = pysam.AlignedSegment()
    read.query_name = "read"
    read.query_sequence = sequence
    read.flag = flag
    read.reference_id = 0
    read.reference_start = start
    read.mapping_quality = 60
    read.cigar = cigar
    read.query_qualities = qualities or [40] * len(sequence)
    read.set_tag("RG", "rg1")
    return read


def _reference(tmp_path: Path, sequence: str):
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "reference.fa"
    path.write_text(f">chr1\n{sequence}\n")
    pysam.faidx(str(path))
    return path


def test_snv_mnv_soft_clip_and_reverse_reads(tmp_path: Path) -> None:
    reference = "AACCGGTTAACCGGTT"
    path = _reference(tmp_path, reference)
    with pysam.FastaFile(str(path)) as fasta:
        cache = _ReferenceTileCache(fasta, {"chr1": "chr1"})

        snv_sequence = reference[:2] + "T" + reference[3:]
        snv = _variant(2, "C", "T")
        assert _call_allele(
            _read(snv_sequence, [(0, len(reference))]), snv, cache, 20
        ).call is AlleleCall.ALT

        mnv_sequence = reference[:2] + "TT" + reference[4:]
        mnv = _variant(2, "CC", "TT")
        assert _call_allele(
            _read(mnv_sequence, [(0, len(reference))], flag=16), mnv, cache, 20
        ).call is AlleleCall.ALT

        clipped = "NN" + snv_sequence
        assert _call_allele(
            _read(clipped, [(4, 2), (0, len(reference))]), snv, cache, 20
        ).call is AlleleCall.ALT


def test_insertion_deletion_delins_and_shifted_repeat(tmp_path: Path) -> None:
    reference = "AACCGGTTAACCGGTT"
    path = _reference(tmp_path, reference)
    with pysam.FastaFile(str(path)) as fasta:
        cache = _ReferenceTileCache(fasta, {"chr1": "chr1"})

        insertion = _variant(2, "C", "CAT")
        insertion_read = reference[:3] + "AT" + reference[3:]
        assert _call_allele(
            _read(insertion_read, [(0, 3), (1, 2), (0, len(reference) - 3)]),
            insertion,
            cache,
            20,
        ).call is AlleleCall.ALT
        ambiguous_insertion = _call_allele(
            _read(
                reference[:3] + "GG" + reference[3:],
                [(0, 3), (1, 2), (0, len(reference) - 3)],
            ),
            insertion,
            cache,
            20,
        )
        assert ambiguous_insertion.call is AlleleCall.OTHER
        assert ambiguous_insertion.reason == "non_ref_non_alt_haplotype"

        deletion = _variant(2, "CCG", "C")
        deletion_read = reference[:3] + reference[5:]
        assert _call_allele(
            _read(deletion_read, [(0, 3), (2, 2), (0, len(reference) - 5)]),
            deletion,
            cache,
            20,
        ).call is AlleleCall.ALT

        delins = _variant(2, "CCG", "CAT")
        delins_read = reference[:3] + "AT" + reference[5:]
        assert _call_allele(
            _read(
                delins_read,
                [(0, 3), (2, 2), (1, 2), (0, len(reference) - 5)],
            ),
            delins,
            cache,
            20,
        ).call is AlleleCall.ALT

        insertion_and_snv = list(insertion_read)
        insertion_and_snv[8] = "A"
        combined_read = _read(
            "".join(insertion_and_snv),
            [(0, 3), (1, 2), (0, len(reference) - 3)],
        )
        neighboring_snv = _variant(6, "T", "A")
        insertion_call = _call_allele(combined_read, insertion, cache, 20)
        assert insertion_call.call is AlleleCall.ALT
        assert insertion_call.reason == ""
        assert _call_allele(combined_read, neighboring_snv, cache, 20).call is AlleleCall.ALT

        insertion_and_deletion_read = _read(
            reference[:3] + "AT" + reference[3:8] + reference[10:],
            [(0, 3), (1, 2), (0, 5), (2, 2), (0, 6)],
        )
        neighboring_deletion = _variant(7, "TAA", "T")
        assert (
            _call_allele(insertion_and_deletion_read, insertion, cache, 20).call
            is AlleleCall.ALT
        )
        assert (
            _call_allele(insertion_and_deletion_read, neighboring_deletion, cache, 20).call
            is AlleleCall.ALT
        )

    repeat_path = _reference(tmp_path / "repeat", "AAAAAAAAAAAA")
    with pysam.FastaFile(str(repeat_path)) as fasta:
        cache = _ReferenceTileCache(fasta, {"chr1": "chr1"})
        shifted = _variant(1, "AA", "A")
        shifted_read = _read("A" * 11, [(0, 4), (2, 1), (0, 7)])
        shifted_call = _call_allele(shifted_read, shifted, cache, 20)
        assert shifted_call.call is AlleleCall.ALT
        assert shifted_call.reason == "equivalent_shifted_indel"

        anchor_mismatched_read = _read("AG" + "A" * 9, [(0, 4), (2, 1), (0, 7)])
        mismatched_call = _call_allele(anchor_mismatched_read, shifted, cache, 20)
        assert mismatched_call.call is AlleleCall.OTHER
        assert mismatched_call.reason == "non_ref_non_alt_haplotype"

        # Distant flank base with low BQ does not drop a valid shifted indel
        distant_low_bq = [40] * 11
        distant_low_bq[10] = 5
        distant_call = _call_allele(
            _read("A" * 11, [(0, 4), (2, 1), (0, 7)], qualities=distant_low_bq),
            shifted,
            cache,
            20,
        )
        assert distant_call.call is AlleleCall.ALT

        # Mid-span mismatch outside [variant.start, variant.end) returns OTHER, not REF
        mid_mismatch_read = _read("AAAG" + "A" * 7, [(0, 6), (2, 1), (0, 5)])
        mid_mismatch_call = _call_allele(mid_mismatch_read, shifted, cache, 20)
        assert mid_mismatch_call.call is AlleleCall.OTHER
        assert mid_mismatch_call.reason == "non_ref_non_alt_haplotype"

        # Low BQ inside shifted span returns NO_CALL, not REF
        span_low_bq = [40] * 11
        span_low_bq[4] = 5
        span_bq_call = _call_allele(
            _read("A" * 11, [(0, 6), (2, 1), (0, 5)], qualities=span_low_bq),
            shifted,
            cache,
            20,
        )
        assert span_bq_call.call is AlleleCall.NO_CALL
        assert span_bq_call.reason == "low_base_quality"

    long_repeat_path = _reference(tmp_path / "long_repeat", "G" + "A" * 15 + "G")
    with pysam.FastaFile(str(long_repeat_path)) as fasta:
        cache = _ReferenceTileCache(fasta, {"chr1": "chr1"})
        long_del = _variant(1, "AA", "A")
        # Deletion shifted to position 15 (> INDEL_FLANK=10 bp away)
        long_shifted_read = _read(
            "G" + "A" * 14 + "G",
            [(0, 15), (2, 1), (0, 1)],
        )
        long_call = _call_allele(long_shifted_read, long_del, cache, 20)
        assert long_call.call is AlleleCall.ALT
        assert long_call.reason == "equivalent_shifted_indel"


def test_neighboring_mnv_does_not_impersonate_target_deletion(tmp_path: Path) -> None:
    reference = "AACACCAA"
    path = _reference(tmp_path, reference)
    with pysam.FastaFile(str(path)) as fasta:
        cache = _ReferenceTileCache(fasta, {"chr1": "chr1"})
        read = _read("AACACACA", [(0, len(reference))])
        target_deletion = _variant(3, "AC", "A")
        neighboring_mnv = _variant(5, "CA", "AC")
        assert _call_allele(read, target_deletion, cache, 20).call is AlleleCall.REF
        assert _call_allele(read, neighboring_mnv, cache, 20).call is AlleleCall.ALT


def test_shifted_indel_requires_both_flank_anchors(tmp_path: Path) -> None:
    reference = "AAAAAA"
    path = _reference(tmp_path, reference)
    with pysam.FastaFile(str(path)) as fasta:
        cache = _ReferenceTileCache(fasta, {"chr1": "chr1"})
        deletion = _variant(1, "AA", "A")
        insertion = _variant(1, "A", "AA")
        reads = (
            (_read("A" * 5, [(0, 5), (2, 1)]), deletion),
            (_read("A" * 5, [(2, 1), (0, 5)]), deletion),
            (_read("A" * 7, [(0, 6), (1, 1)]), insertion),
            (_read("A" * 7, [(1, 1), (0, 6)]), insertion),
        )
        for read, variant in reads:
            observation = _call_allele(read, variant, cache, 20)
            assert observation.call is AlleleCall.NO_CALL
            assert observation.reason == "missing_flank_anchor"


def test_low_quality_incomplete_and_non_ref_non_alt_are_conservative(tmp_path: Path) -> None:
    reference = "AACCGGTTAACCGGTT"
    path = _reference(tmp_path, reference)
    with pysam.FastaFile(str(path)) as fasta:
        cache = _ReferenceTileCache(fasta, {"chr1": "chr1"})
        snv = _variant(2, "C", "T")
        low_quality = [40] * len(reference)
        low_quality[2] = 10
        observation = _call_allele(
            _read(reference, [(0, len(reference))], qualities=low_quality),
            snv,
            cache,
            20,
        )
        assert observation.call is AlleleCall.NO_CALL
        assert observation.reason == "low_base_quality"

        incomplete = _call_allele(
            _read(reference[3:], [(0, len(reference) - 3)], start=3),
            snv,
            cache,
            20,
        )
        assert incomplete.call is AlleleCall.NO_CALL

        other_sequence = reference[:2] + "G" + reference[3:]
        other = _call_allele(
            _read(other_sequence, [(0, len(reference))]), snv, cache, 20
        )
        assert other.call is AlleleCall.OTHER


def test_overlapping_mates_merge_agree_one_callable_and_conflict() -> None:
    ref = AlleleObservation(AlleleCall.REF, min_base_quality=35)
    alt = AlleleObservation(AlleleCall.ALT, min_base_quality=30)
    no_call = AlleleObservation(AlleleCall.NO_CALL, "low_base_quality")
    assert _merge_observations([alt, alt]).call is AlleleCall.ALT
    assert _merge_observations([no_call, ref]).call is AlleleCall.REF
    conflict = _merge_observations([ref, alt])
    assert conflict.call is AlleleCall.CONFLICT
    assert conflict.reason == "overlapping_mate_conflict"


def test_pair_thresholds_rr_exclusion_and_vcf_concordance() -> None:
    first = _variant(2, "C", "T")
    second = _variant(5, "G", "A")

    insufficient = PairEvidence(first, second)
    insufficient.counts.update({"alt_alt": 2, "ref_ref": 20})
    row = _pair_result(insufficient, 3, 0.8)
    assert row["evidence_relation"] == "insufficient"
    assert row["informative_fragments"] == 2

    exact_threshold = PairEvidence(first, second)
    exact_threshold.counts.update({"alt_alt": 4, "alt_ref": 1})
    row = _pair_result(exact_threshold, 3, 0.8)
    assert row["dominant_fraction"] == "0.800000"
    assert row["evidence_relation"] == "cis"
    assert row["vcf_relation"] == "cis"
    assert row["concordance"] == "concordant"

    conflicting = PairEvidence(first, second)
    conflicting.counts.update({"alt_alt": 3, "ref_alt": 1})
    assert _pair_result(conflicting, 3, 0.8)["evidence_relation"] == "conflicting"

    tied = PairEvidence(first, second)
    tied.counts.update({"alt_alt": 3, "ref_alt": 3})
    assert _pair_result(tied, 3, 0.5)["evidence_relation"] == "conflicting"

    trans_variant = _variant(5, "G", "A", genotype=(1, 0))
    trans = PairEvidence(first, trans_variant)
    trans.counts.update({"ref_alt": 3})
    trans_row = _pair_result(trans, 3, 0.8)
    assert trans_row["evidence_relation"] == "trans"
    assert trans_row["vcf_relation"] == "trans"

    unknown = _variant(5, "G", "A", phased=False, phase_set=None)
    unknown_pair = PairEvidence(first, unknown)
    unknown_pair.counts.update({"alt_alt": 3})
    assert _pair_result(unknown_pair, 3, 0.8)["concordance"] == "not_assessable"


def test_tumor_aware_somatic_germline_phase_counts() -> None:
    germline_first = _variant(2, "C", "T", origin=VariantOrigin.GERMLINE)
    somatic_second = _variant(5, "G", "A", origin=VariantOrigin.SOMATIC)

    # Low tumor purity CIS: 10 tumor alt_alt + 40 normal alt_ref + 50 ref_ref
    gs_cis = PairEvidence(germline_first, somatic_second)
    gs_cis.counts.update({"alt_alt": 10, "alt_ref": 40, "ref_alt": 0, "ref_ref": 50})
    gs_cis_row = _pair_result(gs_cis, 3, 0.8)
    assert gs_cis_row["cis_support"] == 10
    assert gs_cis_row["trans_support"] == 0
    assert gs_cis_row["informative_fragments"] == 10
    assert gs_cis_row["evidence_relation"] == "cis"

    # True TRANS when germline is first: somatic=ALT/germline=REF (ref_alt) votes trans
    gs_trans = PairEvidence(germline_first, somatic_second)
    gs_trans.counts.update({"alt_alt": 0, "alt_ref": 40, "ref_alt": 10, "ref_ref": 50})
    gs_trans_row = _pair_result(gs_trans, 3, 0.8)
    assert gs_trans_row["cis_support"] == 0
    assert gs_trans_row["trans_support"] == 10
    assert gs_trans_row["informative_fragments"] == 10
    assert gs_trans_row["evidence_relation"] == "trans"

    # Only germline=ALT/somatic=REF and ref_ref -> insufficient
    gs_uninformative = PairEvidence(germline_first, somatic_second)
    gs_uninformative.counts.update({"alt_ref": 30, "ref_ref": 30})
    gs_uninf_row = _pair_result(gs_uninformative, 3, 0.8)
    assert gs_uninf_row["cis_support"] == 0
    assert gs_uninf_row["trans_support"] == 0
    assert gs_uninf_row["informative_fragments"] == 0
    assert gs_uninf_row["evidence_relation"] == "insufficient"

    # Mirrored order: somatic first, germline second
    somatic_first = _variant(2, "C", "T", origin=VariantOrigin.SOMATIC)
    germline_second = _variant(5, "G", "A", origin=VariantOrigin.GERMLINE)

    sg_cis = PairEvidence(somatic_first, germline_second)
    sg_cis.counts.update({"alt_alt": 10, "ref_alt": 40, "alt_ref": 0, "ref_ref": 50})
    sg_cis_row = _pair_result(sg_cis, 3, 0.8)
    assert sg_cis_row["cis_support"] == 10
    assert sg_cis_row["trans_support"] == 0
    assert sg_cis_row["evidence_relation"] == "cis"

    sg_trans = PairEvidence(somatic_first, germline_second)
    sg_trans.counts.update({"alt_alt": 0, "ref_alt": 40, "alt_ref": 10, "ref_ref": 50})
    sg_trans_row = _pair_result(sg_trans, 3, 0.8)
    assert sg_trans_row["cis_support"] == 0
    assert sg_trans_row["trans_support"] == 10
    assert sg_trans_row["evidence_relation"] == "trans"

    # Somatic-somatic remains symmetric
    somatic_a = _variant(2, "C", "T", origin=VariantOrigin.SOMATIC)
    somatic_b = _variant(5, "G", "A", origin=VariantOrigin.SOMATIC)
    ss_pair = PairEvidence(somatic_a, somatic_b)
    ss_pair.counts.update({"alt_alt": 1, "ref_alt": 3, "alt_ref": 2})
    ss_row = _pair_result(ss_pair, 3, 0.8)
    assert ss_row["cis_support"] == 1
    assert ss_row["trans_support"] == 5
    assert ss_row["evidence_relation"] == "trans"


def test_alignment_filters_and_duplicate_override() -> None:
    read = _read("AAAA", [(0, 4)])
    assert _read_filter_reason(read, 20, False, {"rg1": "TUMOR"}, "TUMOR") is None
    read.flag = 1024
    assert _read_filter_reason(read, 20, False, {"rg1": "TUMOR"}, "TUMOR") == "duplicate"
    assert _read_filter_reason(read, 20, True, {"rg1": "TUMOR"}, "TUMOR") is None
    read.flag = 256
    assert _read_filter_reason(read, 20, False, {"rg1": "TUMOR"}, "TUMOR") == "secondary"
    read.flag = 2048
    assert (
        _read_filter_reason(read, 20, False, {"rg1": "TUMOR"}, "TUMOR")
        == "supplementary"
    )
    read.flag = 512
    assert _read_filter_reason(read, 20, False, {"rg1": "TUMOR"}, "TUMOR") == "qc_fail"
