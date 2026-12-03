from __future__ import annotations

from mutation2peptide.models import Variant, VariantOrigin
from mutation2peptide.outputs import assert_distinct_outputs
from mutation2peptide.variants import (
    allele_event_length,
    canonical_contig,
    find_incompatible_overlapping_variants,
    find_overlapping_variants,
    is_symbolic_allele,
    stable_phase_set,
)


def variant(start: int, ref: str, alt: str) -> Variant:
    return Variant(
        contig="chr1",
        start=start,
        ref=ref,
        alt=alt,
        origin=VariantOrigin.SOMATIC,
        source_id="id",
        source_sample="TUMOR",
        genotype=(0, 1),
    )


def test_contig_aliases_and_event_length() -> None:
    assert canonical_contig("1") == "chr1"
    assert canonical_contig("chr01") == "chr1"
    assert canonical_contig("X") == "chrX"
    assert canonical_contig("chrM") is None
    assert allele_event_length("ACGT", "ATGT") == 1
    assert allele_event_length("A", "A" + "T" * 48) == 48
    assert allele_event_length("A", "A" + "T" * 49) == 49
    assert allele_event_length("A", "A" + "T" * 50) == 50


def test_symbolic_and_overlapping_records() -> None:
    assert is_symbolic_allele("<DEL>")
    assert is_symbolic_allele("A[chr2:3[")
    assert not is_symbolic_allele("AT")
    first = variant(3, "AAA", "A")
    overlap = variant(5, "A", "T")
    adjacent = variant(6, "A", "G")
    assert find_overlapping_variants([first, overlap, adjacent]) == {first.key, overlap.key}


def test_incompatible_overlapping_variants_allows_heterozygous_trans_and_unphased() -> None:
    hom_del = Variant("chr1", 3, "AAA", "A", VariantOrigin.SOMATIC, "d", "T", (1, 1))
    het_snv = Variant("chr1", 4, "A", "T", VariantOrigin.GERMLINE, "s", "T", (0, 1))
    assert find_incompatible_overlapping_variants([hom_del, het_snv]) == {
        hom_del.key,
        het_snv.key,
    }

    cis_a = Variant("chr1", 3, "AAA", "A", VariantOrigin.SOMATIC, "a", "T", (0, 1), True, "10")
    cis_b = Variant("chr1", 4, "A", "T", VariantOrigin.SOMATIC, "b", "T", (0, 1), True, "10")
    assert find_incompatible_overlapping_variants([cis_a, cis_b]) == {cis_a.key, cis_b.key}

    trans_b = Variant("chr1", 4, "A", "T", VariantOrigin.SOMATIC, "b", "T", (1, 0), True, "10")
    assert find_incompatible_overlapping_variants([cis_a, trans_b]) == set()

    unphased_germ = Variant("chr1", 4, "A", "T", VariantOrigin.GERMLINE, "g", "T", (0, 1))
    assert find_incompatible_overlapping_variants([cis_a, unphased_germ]) == set()

    cross_origin_same_ps = Variant(
        "chr1", 4, "A", "T", VariantOrigin.GERMLINE, "g2", "T", (0, 1), True, "10"
    )
    assert find_incompatible_overlapping_variants([cis_a, cross_origin_same_ps]) == set()


def test_phase_set_is_namespaced_by_origin() -> None:
    somatic_ps = stable_phase_set("somatic", "10")
    germline_ps = stable_phase_set("germline", "10")
    assert somatic_ps == stable_phase_set("somatic", "10")
    assert somatic_ps != germline_ps
    assert 1_000_000_000 <= somatic_ps < 2_000_000_000
    assert 1_000_000_000 <= germline_ps < 2_000_000_000


def test_output_cannot_overwrite_an_input(tmp_path) -> None:
    path = tmp_path / "input.vcf"
    path.touch()
    try:
        assert_distinct_outputs((path,), (path,))
    except ValueError as exc:
        assert "overwrite an input" in str(exc)
    else:
        raise AssertionError("path collision was not rejected")
