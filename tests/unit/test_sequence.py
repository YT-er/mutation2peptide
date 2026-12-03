from __future__ import annotations

from Bio.Seq import reverse_complement
from hypothesis import given
from hypothesis import strategies as st

from mutation2peptide.models import (
    Interval,
    PhaseStatus,
    ProjectedVariant,
    ProteinCandidate,
    Transcript,
    Variant,
    VariantOrigin,
)
from mutation2peptide.peptides import generate_peptides
from mutation2peptide.sequence import (
    apply_variants,
    map_mt_to_wt,
    somatic_effects,
    translate_applied,
)


def projected(start: int, ref: str, alt: str, source: str = "som") -> ProjectedVariant:
    variant = Variant(
        contig="chr1",
        start=start,
        ref=ref,
        alt=alt,
        origin=VariantOrigin.SOMATIC,
        source_id=source,
        source_sample="TUMOR",
        genotype=(0, 1),
    )
    return ProjectedVariant(variant, start, ref, alt)


@given(
    sequence=st.text(alphabet="ACGT", min_size=1, max_size=100),
    data=st.data(),
)
def test_equal_length_edit_map_invariant(sequence: str, data: st.DataObject) -> None:
    start = data.draw(st.integers(min_value=0, max_value=len(sequence) - 1))
    alt = data.draw(st.sampled_from([base for base in "ACGT" if base != sequence[start]]))
    applied = apply_variants(sequence, [projected(start, sequence[start], alt)])
    assert len(applied.sequence) == len(sequence)
    assert applied.reference_map == list(range(len(sequence)))
    assert applied.sequence[:start] == sequence[:start]
    assert applied.sequence[start + 1 :] == sequence[start + 1 :]


@given(sequence=st.text(alphabet="ACGT", min_size=0, max_size=100))
def test_reverse_complement_is_an_involution(sequence: str) -> None:
    assert str(reverse_complement(reverse_complement(sequence))) == sequence


def test_missense_stop_loss_and_no_terminal_stop() -> None:
    reference = "ATGAAATAAGCCTGA"
    wt_applied = apply_variants(reference, [])
    wt = translate_applied(wt_applied, 0)
    assert wt.sequence == "MK"
    assert not wt.no_terminal_stop

    stop_loss = projected(6, "TAA", "CAA")
    mt_applied = apply_variants(reference, [stop_loss])
    mt = translate_applied(mt_applied, 0)
    assert mt.sequence == "MKQA"
    assert not mt.no_terminal_stop
    affected, _ = somatic_effects(mt_applied, mt, wt, [0, 1, None, None], {stop_loss.variant.key})
    assert {2, 3}.issubset(affected)

    no_stop = translate_applied(apply_variants("ATGAAA", []), 0)
    assert no_stop.sequence == "MK"
    assert no_stop.no_terminal_stop


def test_stop_gain_and_inframe_insertion() -> None:
    reference = "ATGAAACCCTAA"
    stop_gain = translate_applied(apply_variants(reference, [projected(3, "AAA", "TAA")]), 0)
    assert stop_gain.sequence == "M"
    assert not stop_gain.no_terminal_stop

    insertion = translate_applied(apply_variants(reference, [projected(5, "A", "AGGG")]), 0)
    assert insertion.sequence.startswith("MKG")


def test_synonymous_change_does_not_create_a_peptide_region() -> None:
    reference = "ATGGCTTAA"
    wt = translate_applied(apply_variants(reference, []), 0)
    synonymous = projected(3, "GCT", "GCC")
    mt_applied = apply_variants(reference, [synonymous])
    mt = translate_applied(mt_applied, 0)
    mt_to_wt = map_mt_to_wt(mt, wt)
    affected, boundaries = somatic_effects(mt_applied, mt, wt, mt_to_wt, {synonymous.variant.key})
    assert mt.sequence == wt.sequence
    assert affected == set()
    assert boundaries == set()


def test_germline_novel_bases_are_stable_wt_mt_anchors() -> None:
    reference = "ATGAAACCCTAA"
    germline_insertion = projected(5, "A", "AGGG", source="germline")
    wt = translate_applied(apply_variants(reference, [germline_insertion]), 0)
    mt = translate_applied(apply_variants(reference, [germline_insertion]), 0)
    assert map_mt_to_wt(mt, wt) == list(range(len(mt.sequence)))


def test_inframe_insertion_does_not_mark_the_shifted_protein_tail() -> None:
    reference = "ATGAAACCCGGGTAA"
    insertion = projected(5, "A", "AGGG")
    wt = translate_applied(apply_variants(reference, []), 0)
    mt_applied = apply_variants(reference, [insertion])
    mt = translate_applied(mt_applied, 0)
    mt_to_wt = map_mt_to_wt(mt, wt)
    affected, _ = somatic_effects(mt_applied, mt, wt, mt_to_wt, {insertion.variant.key})
    assert mt_to_wt == [0, 1, None, 2, 3]
    assert affected == {2}


def test_frameshift_then_reading_frame_restoration() -> None:
    reference = "ATGAAAAAAAAAAAATAA"
    insertion = projected(3, "A", "AT")
    deletion = projected(10, "AA", "A")
    applied = apply_variants(reference, [insertion, deletion])
    translated = translate_applied(applied, 0)
    wt = translate_applied(apply_variants(reference, []), 0)
    affected, boundaries = somatic_effects(
        applied,
        translated,
        wt,
        [None] * len(translated.sequence),
        {insertion.variant.key, deletion.variant.key},
    )
    assert affected
    assert boundaries
    assert max(affected) < len(translated.sequence)


def test_mnv_delins_and_deletion_junction() -> None:
    reference = "ATGAAACCCGGGTAA"
    mnv = projected(3, "AAA", "CGC")
    deletion = projected(9, "GGG", "G")
    applied = apply_variants(reference, [mnv, deletion])
    assert applied.sequence == "ATGCGCCCCGTAA"
    assert applied.deletion_boundaries
    assert any(mnv.variant.key in sources for sources in applied.base_sources)


def test_clean_inframe_deletion_emits_only_junction_spanning_peptides() -> None:
    reference = "ATGAAACCCTTTGGGTAA"  # MKPFG
    deletion = projected(5, "ACCC", "A")  # deletes P -> MKFG
    wt = translate_applied(apply_variants(reference, []), 0)
    mt_applied = apply_variants(reference, [deletion])
    mt = translate_applied(mt_applied, 0)
    mt_to_wt = map_mt_to_wt(mt, wt)
    affected, boundaries = somatic_effects(
        mt_applied, mt, wt, mt_to_wt, {deletion.variant.key}
    )
    assert mt.sequence == "MKFG"
    assert affected == set()
    assert boundaries == {2}
    transcript = Transcript(
        transcript_id="ENST1.1",
        gene_id="ENSG1.1",
        gene_name="GENE",
        contig="chr1",
        strand="+",
        interval=Interval(0, len(reference)),
        biotype="protein_coding",
    )
    candidate = ProteinCandidate(
        candidate_id="cand1",
        transcript=transcript,
        haplotype="hap1",
        phase_status=PhaseStatus.COMPLETE,
        phase_set=None,
        somatic_variants=[deletion.variant],
        germline_variants=[],
        wt_protein=wt.sequence,
        mt_protein=mt.sequence,
        affected_positions=affected,
        affected_boundaries=boundaries,
        mt_to_wt=mt_to_wt,
    )
    peptides = generate_peptides([candidate], (2, 3))
    assert [record.mt_peptide for record in peptides] == ["KF", "MKF", "KFG"]


def test_chimeric_inframe_deletion_distinguishes_synonymous_junction_from_novel_aa() -> None:
    # Codon-synonymous chimeric junction: ATG AAA AAG CCT TAA (M K K P) -> M K P
    syn_reference = "ATGAAAAAGCCTTAA"
    syn_deletion = projected(3, "AAAA", "A")
    syn_wt = translate_applied(apply_variants(syn_reference, []), 0)
    syn_mt_applied = apply_variants(syn_reference, [syn_deletion])
    syn_mt = translate_applied(syn_mt_applied, 0)
    syn_affected, syn_boundaries = somatic_effects(
        syn_mt_applied,
        syn_mt,
        syn_wt,
        map_mt_to_wt(syn_mt, syn_wt),
        {syn_deletion.variant.key},
    )
    assert syn_mt.sequence == "MKP"
    assert syn_affected == set()
    assert syn_boundaries == {2}

    # Novel chimeric amino acid: ATG AAA CCC TAA (M K P) -> M T P
    novel_reference = "ATGAAACCCTAA"
    novel_deletion = projected(3, "AAAC", "A")
    novel_wt = translate_applied(apply_variants(novel_reference, []), 0)
    novel_mt_applied = apply_variants(novel_reference, [novel_deletion])
    novel_mt = translate_applied(novel_mt_applied, 0)
    novel_affected, novel_boundaries = somatic_effects(
        novel_mt_applied,
        novel_mt,
        novel_wt,
        map_mt_to_wt(novel_mt, novel_wt),
        {novel_deletion.variant.key},
    )
    assert novel_mt.sequence == "MT"
    assert novel_affected == {1}
    assert novel_boundaries == set()


def test_frameshift_synonymous_anchor_does_not_emit_wt_identical_peptide() -> None:
    # ATG(M) GCT(A) GCT(A) CTT(L) CGG(R) GCT(A) TAA(*) -> del 1 bp in CTT (pos 10: TT->T)
    # turns CTT+CGG... into CTC(L) GGG(G) CTT(L) TAA(*) -> first affected codon is synonymous L!
    reference = "ATGGCTGCTCTTCGGGCTTAA"  # WT: MAALRA
    fs_del = projected(10, "TT", "T")
    wt = translate_applied(apply_variants(reference, []), 0)
    mt_applied = apply_variants(reference, [fs_del])
    mt = translate_applied(mt_applied, 0)
    mt_to_wt = map_mt_to_wt(mt, wt)
    affected, boundaries = somatic_effects(
        mt_applied, mt, wt, mt_to_wt, {fs_del.variant.key}
    )
    assert wt.sequence == "MAALRA"
    assert mt.sequence == "MAALGL"
    transcript = Transcript(
        transcript_id="ENST1.1",
        gene_id="ENSG1.1",
        gene_name="GENE",
        contig="chr1",
        strand="+",
        interval=Interval(0, len(reference)),
        biotype="protein_coding",
    )
    candidate = ProteinCandidate(
        candidate_id="cand_fs_syn",
        transcript=transcript,
        haplotype="hap1",
        phase_status=PhaseStatus.COMPLETE,
        phase_set=None,
        somatic_variants=[fs_del.variant],
        germline_variants=[],
        wt_protein=wt.sequence,
        mt_protein=mt.sequence,
        affected_positions=affected,
        affected_boundaries=boundaries,
        mt_to_wt=mt_to_wt,
    )
    peptides = generate_peptides([candidate], (4,))
    assert peptides
    assert all(record.mt_peptide != record.wt_peptide for record in peptides)
    assert [record.mt_peptide for record in peptides] == ["AALG", "ALGL"]


def test_apply_variants_records_cdna_edits_with_shifted_coordinates() -> None:
    reference = "ATGAAACCCTTTGGGAAACCC"
    ins = projected(3, "A", "ATTT")  # insertion +3 at cdna 3..4 -> trimmed 4..7
    snv = projected(8, "C", "G")  # SNV at cdna 8..9 -> shifted +3 to 11..12
    mnv = projected(10, "TT", "GC")  # MNV at cdna 10..12 -> shifted +3 to 13..15
    deletion = projected(14, "GAA", "G")  # deletion -2 at cdna 14..17 -> shifted +3 to 17..18
    delins = projected(18, "CC", "TAG")  # delins +1 at cdna 18..20 -> shifted +1 to 19..22

    applied = apply_variants(reference, [delins, snv, ins, deletion, mnv])
    assert [edit.edit_type for edit in applied.edits] == [
        "insertion",
        "snv",
        "mnv",
        "deletion",
        "delins",
    ]
    assert [
        (edit.cdna_ref_start, edit.cdna_ref_end, edit.applied_cdna_start, edit.applied_cdna_end)
        for edit in applied.edits
    ] == [
        (3, 4, 3, 7),
        (8, 9, 11, 12),
        (10, 12, 13, 15),
        (14, 17, 17, 18),
        (18, 20, 19, 22),
    ]
    assert [(edit.trimmed_applied_start, edit.trimmed_applied_end) for edit in applied.edits] == [
        (4, 7),
        (11, 12),
        (13, 15),
        (18, 18),
        (19, 22),
    ]
    assert [edit.length_delta for edit in applied.edits] == [3, 0, 0, -2, 1]


def test_somatic_effects_ignores_pre_cds_indel_without_false_frameshift() -> None:
    # 5' UTR insertion (pos 1) before CDS start (pos 6): ATG GCT TAA (MA)
    reference = "CCAAACATG" + "GCTTAA"
    cds_start = 6
    utr_ins = projected(1, "C", "CT")
    cds_snv = projected(9, "G", "A")  # GCT -> ACT (A -> T)
    wt = translate_applied(apply_variants(reference, []), cds_start)
    mt_applied = apply_variants(reference, [utr_ins, cds_snv])
    mt = translate_applied(mt_applied, cds_start)
    mt_to_wt = map_mt_to_wt(mt, wt)
    affected, _ = somatic_effects(
        mt_applied,
        mt,
        wt,
        mt_to_wt,
        {utr_ins.variant.key, cds_snv.variant.key},
    )
    assert wt.sequence == "MA"
    assert mt.sequence == "MT"
    assert affected == {1}
