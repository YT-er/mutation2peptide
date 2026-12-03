from __future__ import annotations

from mutation2peptide.models import (
    Interval,
    PhaseStatus,
    ProteinCandidate,
    Transcript,
    Variant,
    VariantOrigin,
)
from mutation2peptide.peptides import (
    _candidate_groups,
    aggregate_unique_peptides,
    generate_peptides,
)


def make_variant(
    start: int,
    origin: VariantOrigin = VariantOrigin.SOMATIC,
    genotype: tuple[int, int] = (0, 1),
    phase_set: str | None = "10",
    phased: bool = True,
) -> Variant:
    return Variant(
        contig="chr1",
        start=start,
        ref="A",
        alt="T",
        origin=origin,
        source_id=f"v{start}",
        source_sample="TUMOR",
        genotype=genotype,
        phased=phased,
        phase_set=phase_set,
        consequences=("missense_variant",),
    )


def test_cis_trans_unknown_and_germline_haplotype_selection() -> None:
    first = make_variant(3)
    cis = make_variant(6)
    trans = make_variant(9, genotype=(1, 0))
    germline_cis = make_variant(12, VariantOrigin.GERMLINE)
    groups = _candidate_groups([first, cis, trans], [germline_cis])
    hap2 = next(group for group in groups if group[0] == "hap2")
    assert {variant.key for variant in hap2[2]} == {first.key, cis.key}
    assert [variant.key for variant in hap2[3]] == [germline_cis.key]
    assert hap2[4] is PhaseStatus.COMPLETE

    unknown = make_variant(15, phase_set=None, phased=False)
    two_unknown_groups = _candidate_groups([first, unknown], [])
    assert [group[0] for group in two_unknown_groups] == [
        "ambiguous:cis:hap1",
        "ambiguous:trans:hap1",
        "ambiguous:trans:hap2",
    ]
    assert [group[2] for group in two_unknown_groups] == [
        [first, unknown],
        [first],
        [unknown],
    ]
    assert all(group[4] is PhaseStatus.AMBIGUOUS for group in two_unknown_groups)

    three_unknown_groups = _candidate_groups([first, cis, unknown], [])
    assert len(three_unknown_groups) == 3
    assert all(group[4] is PhaseStatus.AMBIGUOUS for group in three_unknown_groups)

    limited_three_unknown = _candidate_groups(
        [first, cis, unknown], [], max_unknown_variants=2
    )
    unknown_group = next(
        group for group in limited_three_unknown if group[0].startswith("unknown:")
    )
    assert unknown_group[4] is PhaseStatus.COMBINATORIAL_LIMIT


def test_homozygous_alt_is_applied_to_each_candidate() -> None:
    phased = make_variant(3)
    homozygous = make_variant(6, genotype=(1, 1), phase_set=None, phased=False)
    groups = _candidate_groups([phased, homozygous], [])
    assert all(homozygous in group[2] for group in groups)


def test_homozygous_somatic_is_built_on_both_phased_germline_haplotypes() -> None:
    homozygous = make_variant(3, genotype=(1, 1), phase_set=None, phased=False)
    germline = make_variant(6, VariantOrigin.GERMLINE)
    groups = _candidate_groups([homozygous], [germline])
    assert [group[0] for group in groups] == ["hap1", "hap2"]
    assert all(homozygous in group[2] for group in groups)
    assert germline not in groups[0][3]
    assert germline in groups[1][3]


def test_novel_peptide_has_empty_wt_and_sources_are_not_deduplicated() -> None:
    transcript = Transcript(
        transcript_id="ENST1.1",
        gene_id="ENSG1.1",
        gene_name="GENE",
        contig="chr1",
        strand="+",
        interval=Interval(0, 30),
        biotype="protein_coding",
    )
    candidates = []
    for index, start in enumerate((3, 6), 1):
        candidates.append(
            ProteinCandidate(
                candidate_id=f"cand{index}",
                transcript=transcript,
                haplotype="unknown",
                phase_status=PhaseStatus.COMPLETE,
                phase_set=None,
                somatic_variants=[make_variant(start)],
                germline_variants=[],
                wt_protein="AAAA",
                mt_protein="WXYZ",
                affected_positions={0, 1, 2, 3},
                affected_boundaries=set(),
                mt_to_wt=[None, None, None, None],
            )
        )
    peptides = generate_peptides(candidates, (4,))
    assert len(peptides) == 2
    assert peptides[0].mt_peptide == peptides[1].mt_peptide == "WXYZ"
    assert peptides[0].wt_peptide == peptides[1].wt_peptide == ""
    assert peptides[0].peptide_id != peptides[1].peptide_id

    aggregated = aggregate_unique_peptides(peptides)
    assert len(aggregated) == 1
    unique = aggregated[0]
    assert unique.mt_peptide == "WXYZ"
    assert unique.source_count == 2
    assert unique.candidate_count == 2
    assert unique.transcript_count == 1
    assert unique.transcript_ids == ("ENST1.1",)
    assert unique.candidate_ids == ("cand1", "cand2")
    assert unique.somatic_variants == ("chr1:4:A>T", "chr1:7:A>T")
    assert unique.has_complete_phase
    assert not unique.all_ambiguous
    assert not unique.any_in_same_wt_protein
    assert not unique.all_in_same_wt_protein
    assert len(unique.sources) == 2


def test_in_same_wt_protein_annotation_and_aggregation() -> None:
    transcript = Transcript(
        transcript_id="ENST1.1",
        gene_id="ENSG1.1",
        gene_name="GENE",
        contig="chr1",
        strand="+",
        interval=Interval(0, 30),
        biotype="protein_coding",
    )
    # MEAGTKAGT -> MKAGTKAGT (SNV E>K at pos 1): "KAGT" matches WT[5:9]
    cand = ProteinCandidate(
        candidate_id="cand_repeat",
        transcript=transcript,
        haplotype="hap1",
        phase_status=PhaseStatus.COMPLETE,
        phase_set=None,
        somatic_variants=[make_variant(3)],
        germline_variants=[],
        wt_protein="MEAGTKAGT",
        mt_protein="MKAGTKAGT",
        affected_positions={1},
        affected_boundaries=set(),
        mt_to_wt=list(range(9)),
    )
    peptides = generate_peptides([cand], (4,))
    by_seq = {record.mt_peptide: record for record in peptides}
    assert by_seq["KAGT"].in_same_wt_protein is True
    assert by_seq["MKAG"].in_same_wt_protein is False

    unique = {item.mt_peptide: item for item in aggregate_unique_peptides(peptides)}
    assert unique["KAGT"].any_in_same_wt_protein is True
    assert unique["KAGT"].all_in_same_wt_protein is True
    assert unique["MKAG"].any_in_same_wt_protein is False
    assert unique["MKAG"].all_in_same_wt_protein is False
