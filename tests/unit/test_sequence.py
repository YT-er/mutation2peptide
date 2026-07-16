from __future__ import annotations

from Bio.Seq import reverse_complement
from hypothesis import given
from hypothesis import strategies as st

from mutation2peptide.models import ProjectedVariant, Variant, VariantOrigin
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
