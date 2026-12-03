from __future__ import annotations

import csv
from pathlib import Path

import pytest

from mutation2peptide.haplotypes import (
    _as_phased_variant,
    group_candidate_haplotypes,
    load_phase_decisions,
    plan_candidate_haplotypes,
)
from mutation2peptide.models import PhaseStatus, Variant, VariantOrigin
from mutation2peptide.phase_common import decision_id, pair_id, vcf_relation
from mutation2peptide.phase_resolution import DECISION_FIELDS, decide_phase

SAMPLE = "TUMOR"
SHA256 = "a" * 64


def _variant(
    start: int,
    origin: VariantOrigin = VariantOrigin.SOMATIC,
    genotype: tuple[int, int] = (0, 1),
    phase_set: str | None = None,
    phased: bool = False,
    contig: str = "chr1",
) -> Variant:
    return Variant(
        contig=contig,
        start=start,
        ref="A",
        alt="T",
        origin=origin,
        source_id=f"v{start}",
        source_sample=SAMPLE,
        genotype=genotype,
        phased=phased,
        phase_set=phase_set,
        phase_source="whatshap" if phased else "unknown",
        consequences=("missense_variant",),
    )


def _write_decisions(
    path: Path,
    rows: list[tuple[Variant, Variant, str]],
    *,
    sample: str = SAMPLE,
    vcf_sha256: str = SHA256,
    overrides: list[dict[str, str]] | None = None,
) -> Path:
    records: list[dict[str, str]] = []
    for index, (first, second, dna_relation) in enumerate(rows):
        vcf_rel = vcf_relation(_as_phased_variant(first), _as_phased_variant(second))
        decision, source, reason = decide_phase(vcf_rel, dna_relation)
        pair = pair_id(str(first.origin), first.key, str(second.origin), second.key)
        row = {
            "decision_id": decision_id(sample, vcf_sha256, pair),
            "pair_id": pair,
            "sample": sample,
            "phased_vcf_sha256": vcf_sha256,
            "contig": first.contig,
            "variant_a": first.key,
            "origin_a": str(first.origin),
            "variant_b": second.key,
            "origin_b": str(second.origin),
            "decision": decision,
            "evidence_source": source,
            "reason": reason,
            "vcf_relation": vcf_rel,
            "dna_relation": dna_relation,
        }
        if overrides and index < len(overrides):
            row.update(overrides[index])
        records.append(row)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=DECISION_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    return path


def test_dna_cis_links_unphased_somatic_and_germline(tmp_path: Path) -> None:
    somatic = _variant(3, VariantOrigin.SOMATIC)
    germline = _variant(6, VariantOrigin.GERMLINE)
    decisions_path = _write_decisions(
        tmp_path / "decisions.tsv", [(somatic, germline, "cis")]
    )
    decision_set = load_phase_decisions(
        decisions_path, [somatic, germline], SAMPLE, SHA256
    )
    groups = group_candidate_haplotypes([somatic], [germline], decisions=decision_set)
    assert len(groups) == 1
    group = groups[0]
    assert group.phase_status is PhaseStatus.COMPLETE
    assert group.somatic_variants == [somatic]
    assert group.germline_variants == [germline]
    assert group.warnings == ()
    assert len(group.phase_decision_ids) == 1


def test_dna_trans_excludes_germline_and_stays_complete(tmp_path: Path) -> None:
    somatic = _variant(3, VariantOrigin.SOMATIC)
    germline = _variant(6, VariantOrigin.GERMLINE)
    decisions_path = _write_decisions(
        tmp_path / "decisions.tsv", [(somatic, germline, "trans")]
    )
    decision_set = load_phase_decisions(
        decisions_path, [somatic, germline], SAMPLE, SHA256
    )
    groups = group_candidate_haplotypes([somatic], [germline], decisions=decision_set)
    assert len(groups) == 1
    group = groups[0]
    assert group.phase_status is PhaseStatus.COMPLETE
    assert group.somatic_variants == [somatic]
    assert group.germline_variants == []
    assert group.warnings == ()
    assert len(group.phase_decision_ids) == 1


def test_decisions_bridge_distinct_vcf_phase_blocks(tmp_path: Path) -> None:
    somatic_a = _variant(3, VariantOrigin.SOMATIC, (0, 1), "10", True)
    germline_a = _variant(6, VariantOrigin.GERMLINE, (0, 1), "10", True)
    somatic_b = _variant(9, VariantOrigin.SOMATIC, (1, 0), "20", True)
    germline_b = _variant(12, VariantOrigin.GERMLINE, (0, 1), "20", True)
    decisions_path = _write_decisions(
        tmp_path / "decisions.tsv", [(somatic_a, somatic_b, "cis")]
    )
    decision_set = load_phase_decisions(
        decisions_path,
        [somatic_a, germline_a, somatic_b, germline_b],
        SAMPLE,
        SHA256,
    )
    groups = group_candidate_haplotypes(
        [somatic_a, somatic_b], [germline_a, germline_b], decisions=decision_set
    )
    assert len(groups) == 1
    group = groups[0]
    assert group.phase_status is PhaseStatus.COMPLETE
    assert group.somatic_variants == [somatic_a, somatic_b]
    assert group.germline_variants == [germline_a]
    assert group.warnings == ()
    assert len(group.phase_decision_ids) == 1


def test_conflict_breaks_vcf_cis_pair_into_ambiguous_conflicted_candidates(
    tmp_path: Path,
) -> None:
    somatic_a = _variant(3, VariantOrigin.SOMATIC, (0, 1), "10", True)
    somatic_b = _variant(6, VariantOrigin.SOMATIC, (0, 1), "10", True)
    decisions_path = _write_decisions(
        tmp_path / "decisions.tsv", [(somatic_a, somatic_b, "trans")]
    )
    decision_set = load_phase_decisions(
        decisions_path, [somatic_a, somatic_b], SAMPLE, SHA256
    )
    groups = group_candidate_haplotypes(
        [somatic_a, somatic_b], [], decisions=decision_set
    )
    assert len(groups) == 3
    assert [group.haplotype for group in groups] == [
        "ambiguous:cis:hap1",
        "ambiguous:trans:hap1",
        "ambiguous:trans:hap2",
    ]
    assert all(group.phase_status is PhaseStatus.AMBIGUOUS for group in groups)
    assert all(
        group.warnings == ("phase_ambiguous", "phase_conflict") for group in groups
    )
    assert [group.somatic_variants for group in groups] == [
        [somatic_a, somatic_b],
        [somatic_a],
        [somatic_b],
    ]
    expected_id = decision_set.decisions[0].decision_id
    assert all(group.phase_decision_ids == (expected_id,) for group in groups)


def test_indirect_conflict_splits_on_decision_edges_without_transitive_merge(
    tmp_path: Path,
) -> None:
    somatic_1 = _variant(3, VariantOrigin.SOMATIC, (0, 1), "10", True)
    germline_1 = _variant(6, VariantOrigin.GERMLINE, (0, 1), "10", True)
    somatic_2 = _variant(9, VariantOrigin.SOMATIC, (0, 1), "10", True)
    decisions_path = _write_decisions(
        tmp_path / "decisions.tsv",
        [
            (somatic_1, germline_1, "cis"),
            (somatic_1, somatic_2, "trans"),
        ],
    )
    decision_set = load_phase_decisions(
        decisions_path, [somatic_1, germline_1, somatic_2], SAMPLE, SHA256
    )
    enumerated = group_candidate_haplotypes(
        [somatic_1, somatic_2], [germline_1], decisions=decision_set
    )
    assert len(enumerated) == 3
    assert all(group.phase_status is PhaseStatus.AMBIGUOUS for group in enumerated)
    assert all(
        group.warnings == ("phase_ambiguous", "phase_conflict") for group in enumerated
    )

    limited = group_candidate_haplotypes(
        [somatic_1, somatic_2],
        [germline_1],
        decisions=decision_set,
        max_unknown_variants=2,
    )
    assert len(limited) == 2
    by_somatic = {tuple(group.somatic_variants): group for group in limited}
    group_1 = by_somatic[(somatic_1,)]
    group_2 = by_somatic[(somatic_2,)]
    assert group_1.germline_variants == [germline_1]
    assert group_1.phase_status is PhaseStatus.COMBINATORIAL_LIMIT
    assert group_1.warnings == ("COMBINATORIAL_LIMIT", "phase_conflict")
    assert len(group_1.phase_decision_ids) == 2
    assert group_2.germline_variants == []
    assert group_2.phase_status is PhaseStatus.COMBINATORIAL_LIMIT
    assert group_2.warnings == ("COMBINATORIAL_LIMIT", "phase_conflict")
    assert group_2.phase_decision_ids == (decision_set.decisions[1].decision_id,)


def test_decision_triangle_contradiction_falls_back_to_singletons(
    tmp_path: Path,
) -> None:
    somatic_1 = _variant(3, VariantOrigin.SOMATIC)
    germline_1 = _variant(6, VariantOrigin.GERMLINE)
    somatic_2 = _variant(9, VariantOrigin.SOMATIC)
    decisions_path = _write_decisions(
        tmp_path / "decisions.tsv",
        [
            (somatic_1, germline_1, "cis"),
            (germline_1, somatic_2, "cis"),
            (somatic_1, somatic_2, "trans"),
        ],
    )
    decision_set = load_phase_decisions(
        decisions_path, [somatic_1, germline_1, somatic_2], SAMPLE, SHA256
    )
    enumerated = group_candidate_haplotypes(
        [somatic_1, somatic_2], [germline_1], decisions=decision_set
    )
    assert len(enumerated) == 6
    assert all(group.phase_status is PhaseStatus.AMBIGUOUS for group in enumerated)
    assert all(
        group.warnings == ("phase_ambiguous", "phase_conflict") for group in enumerated
    )

    limited = group_candidate_haplotypes(
        [somatic_1, somatic_2],
        [germline_1],
        decisions=decision_set,
        max_unknown_variants=2,
    )
    assert len(limited) == 2
    expected_ids = tuple(sorted(d.decision_id for d in decision_set.decisions))
    assert {tuple(group.somatic_variants) for group in limited} == {
        (somatic_1,),
        (somatic_2,),
    }
    assert all(group.germline_variants == [] for group in limited)
    assert all(group.phase_status is PhaseStatus.COMBINATORIAL_LIMIT for group in limited)
    assert all(
        group.warnings == ("COMBINATORIAL_LIMIT", "phase_conflict") for group in limited
    )
    assert all(group.phase_decision_ids == expected_ids for group in limited)


def test_unknown_decision_enumerates_two_variant_cis_and_trans_with_decision_id(
    tmp_path: Path,
) -> None:
    somatic = _variant(3, VariantOrigin.SOMATIC)
    germline = _variant(6, VariantOrigin.GERMLINE)
    decisions_path = _write_decisions(
        tmp_path / "decisions.tsv", [(somatic, germline, "insufficient")]
    )
    decision_set = load_phase_decisions(
        decisions_path, [somatic, germline], SAMPLE, SHA256
    )
    groups = group_candidate_haplotypes([somatic], [germline], decisions=decision_set)
    assert len(groups) == 2
    assert [group.haplotype for group in groups] == [
        "ambiguous:cis:hap1",
        "ambiguous:trans:hap1",
    ]
    assert [group.germline_variants for group in groups] == [[germline], []]
    assert all(group.phase_status is PhaseStatus.AMBIGUOUS for group in groups)
    assert all(group.warnings == ("phase_ambiguous",) for group in groups)
    assert all(
        group.phase_decision_ids == (decision_set.decisions[0].decision_id,)
        for group in groups
    )


def test_vcf_only_two_unresolved_somatic_and_germline_enumerates_cis_and_trans() -> None:
    somatic_unphased = _variant(3, VariantOrigin.SOMATIC)
    germline_unphased = _variant(6, VariantOrigin.GERMLINE)
    unphased_groups = group_candidate_haplotypes(
        [somatic_unphased], [germline_unphased]
    )
    assert [group.germline_variants for group in unphased_groups] == [
        [germline_unphased],
        [],
    ]
    assert all(group.phase_status is PhaseStatus.AMBIGUOUS for group in unphased_groups)

    somatic_ps10 = _variant(3, VariantOrigin.SOMATIC, (0, 1), "10", True)
    germline_ps20 = _variant(6, VariantOrigin.GERMLINE, (0, 1), "20", True)
    cross_block_groups = group_candidate_haplotypes([somatic_ps10], [germline_ps20])
    assert [group.germline_variants for group in cross_block_groups] == [
        [germline_ps20],
        [],
    ]
    assert all(group.phase_status is PhaseStatus.AMBIGUOUS for group in cross_block_groups)


def test_vcf_only_two_unresolved_somatic_coding_and_utr_enumerates_two_hypotheses() -> None:
    somatic_coding = _variant(3, VariantOrigin.SOMATIC)
    somatic_utr = _variant(15, VariantOrigin.SOMATIC)
    groups = group_candidate_haplotypes(
        [somatic_coding, somatic_utr], [], seed_keys={somatic_coding.key}
    )
    assert len(groups) == 2
    assert [group.somatic_variants for group in groups] == [
        [somatic_coding, somatic_utr],
        [somatic_coding],
    ]
    assert all(group.phase_status is PhaseStatus.AMBIGUOUS for group in groups)


def test_homozygous_somatic_with_two_unresolved_germline_enumerates_four_hypotheses() -> None:
    homozygous = _variant(3, VariantOrigin.SOMATIC, (1, 1))
    germline_1 = _variant(6, VariantOrigin.GERMLINE)
    germline_2 = _variant(9, VariantOrigin.GERMLINE)
    groups = group_candidate_haplotypes(
        [homozygous], [germline_1, germline_2], seed_keys={homozygous.key}
    )
    assert len(groups) == 4
    assert [group.germline_variants for group in groups] == [
        [germline_1, germline_2],
        [],
        [germline_1],
        [germline_2],
    ]
    assert all(group.somatic_variants == [homozygous] for group in groups)
    assert all(group.phase_status is PhaseStatus.AMBIGUOUS for group in groups)


def test_three_unresolved_variants_enumerate_within_limit_and_stop_at_limit() -> None:
    somatic_1 = _variant(3, VariantOrigin.SOMATIC)
    germline_1 = _variant(6, VariantOrigin.GERMLINE)
    somatic_2 = _variant(9, VariantOrigin.SOMATIC)

    plan = plan_candidate_haplotypes([somatic_1, somatic_2], [germline_1])
    assert plan.enumerated
    assert not plan.combinatorial_limit_exceeded
    assert plan.heterozygous_variant_count == 3
    assert plan.phase_component_count == 3
    assert plan.haplotype_combinations_required == 6
    assert len(plan.groups) == 6
    assert all(group.phase_status is PhaseStatus.AMBIGUOUS for group in plan.groups)
    assert all(group.warnings == ("phase_ambiguous",) for group in plan.groups)

    # Reproducible deterministic ordering across calls
    repeat = plan_candidate_haplotypes([somatic_2, somatic_1], [germline_1])
    assert [(g.haplotype, g.somatic_variants, g.germline_variants) for g in repeat.groups] == [
        (g.haplotype, g.somatic_variants, g.germline_variants) for g in plan.groups
    ]

    # Exceeding max_unknown_variants triggers COMBINATORIAL_LIMIT
    limited_by_variants = plan_candidate_haplotypes(
        [somatic_1, somatic_2], [germline_1], max_unknown_variants=2
    )
    assert not limited_by_variants.enumerated
    assert limited_by_variants.combinatorial_limit_exceeded
    assert limited_by_variants.haplotype_combinations_required == 6
    assert len(limited_by_variants.groups) == 2
    assert all(
        group.phase_status is PhaseStatus.COMBINATORIAL_LIMIT
        for group in limited_by_variants.groups
    )
    assert all(group.warnings == ("COMBINATORIAL_LIMIT",) for group in limited_by_variants.groups)

    # Exceeding max_haplotype_combinations triggers COMBINATORIAL_LIMIT
    limited_by_combos = plan_candidate_haplotypes(
        [somatic_1, somatic_2], [germline_1], max_haplotype_combinations=4
    )
    assert not limited_by_combos.enumerated
    assert limited_by_combos.combinatorial_limit_exceeded
    assert limited_by_combos.haplotype_combinations_required == 6
    assert all(
        group.phase_status is PhaseStatus.COMBINATORIAL_LIMIT
        for group in limited_by_combos.groups
    )


def test_four_unresolved_variants_and_large_cluster_limit_safety() -> None:
    # 1. Phased block (somatic + germline) + 2 unphased germline -> 4 combos
    somatic = _variant(3, VariantOrigin.SOMATIC, (0, 1), "10", True)
    germline_phased = _variant(6, VariantOrigin.GERMLINE, (0, 1), "10", True)
    germline_u1 = _variant(9, VariantOrigin.GERMLINE)
    germline_u2 = _variant(12, VariantOrigin.GERMLINE)
    plan = plan_candidate_haplotypes(
        [somatic], [germline_phased, germline_u1, germline_u2]
    )
    assert plan.enumerated
    assert plan.heterozygous_variant_count == 4
    assert plan.phase_component_count == 3
    assert plan.haplotype_combinations_required == 4
    assert len(plan.groups) == 4
    assert {tuple(g.germline_variants) for g in plan.groups} == {
        (germline_phased,),
        (germline_phased, germline_u1),
        (germline_phased, germline_u2),
        (germline_phased, germline_u1, germline_u2),
    }

    # 2. Homozygous somatic + 3 unresolved germline = 8 AMBIGUOUS combinations
    homozygous = _variant(3, VariantOrigin.SOMATIC, (1, 1))
    hom_plan = plan_candidate_haplotypes(
        [homozygous],
        [
            _variant(6, VariantOrigin.GERMLINE),
            _variant(9, VariantOrigin.GERMLINE),
            _variant(12, VariantOrigin.GERMLINE),
        ],
        seed_keys={homozygous.key},
    )
    assert hom_plan.enumerated
    assert hom_plan.haplotype_combinations_required == 8
    assert len(hom_plan.groups) == 8
    assert all(g.phase_status is PhaseStatus.AMBIGUOUS for g in hom_plan.groups)

    # 3. 20 unphased somatic variants complete immediately without combinatorial explosion
    many_somatic = [_variant(3 + 3 * i, VariantOrigin.SOMATIC) for i in range(20)]
    large_plan = plan_candidate_haplotypes(many_somatic, [])
    assert not large_plan.enumerated
    assert large_plan.combinatorial_limit_exceeded
    assert large_plan.haplotype_combinations_required == (1 << 20) - 1
    assert len(large_plan.groups) == 20
    assert all(g.phase_status is PhaseStatus.COMBINATORIAL_LIMIT for g in large_plan.groups)

    with pytest.raises(ValueError, match="max_unknown_variants"):
        plan_candidate_haplotypes([somatic], [], max_unknown_variants=-1)
    with pytest.raises(ValueError, match="max_haplotype_combinations"):
        plan_candidate_haplotypes([somatic], [], max_haplotype_combinations=0)


def test_homozygous_somatic_with_decision_phased_germline_emits_both_haplotypes(
    tmp_path: Path,
) -> None:
    homozygous = _variant(3, VariantOrigin.SOMATIC, (1, 1))
    somatic_noncoding = _variant(15, VariantOrigin.SOMATIC, (0, 1))
    germline = _variant(6, VariantOrigin.GERMLINE, (0, 1))
    decisions_path = _write_decisions(
        tmp_path / "decisions.tsv", [(somatic_noncoding, germline, "cis")]
    )
    decision_set = load_phase_decisions(
        decisions_path, [homozygous, somatic_noncoding, germline], SAMPLE, SHA256
    )
    groups = group_candidate_haplotypes(
        [homozygous, somatic_noncoding],
        [germline],
        seed_keys={homozygous.key},
        decisions=decision_set,
    )
    assert len(groups) == 2
    assert all(group.somatic_variants == [homozygous] for group in groups)
    assert [group.germline_variants for group in groups] == [[germline], []]
    assert all(group.phase_status is PhaseStatus.COMPLETE for group in groups)
    assert all(
        group.phase_decision_ids == (decision_set.decisions[0].decision_id,)
        for group in groups
    )


def test_load_phase_decisions_validates_integrity_and_empty_header(
    tmp_path: Path,
) -> None:
    somatic = _variant(3, VariantOrigin.SOMATIC, (0, 1), "10", True)
    germline = _variant(6, VariantOrigin.GERMLINE, (0, 1), "10", True)
    empty_path = _write_decisions(tmp_path / "empty.tsv", [])
    empty_set = load_phase_decisions(empty_path, [somatic, germline], SAMPLE, SHA256)
    assert empty_set.decisions == ()

    bad_sha = _write_decisions(
        tmp_path / "bad-sha.tsv", [(somatic, germline, "cis")], vcf_sha256="b" * 64
    )
    with pytest.raises(ValueError, match="does not match annotated VCF header"):
        load_phase_decisions(bad_sha, [somatic, germline], SAMPLE, SHA256)

    bad_sample = _write_decisions(
        tmp_path / "bad-sample.tsv", [(somatic, germline, "cis")], sample="OTHER"
    )
    with pytest.raises(ValueError, match="does not match VCF sample"):
        load_phase_decisions(bad_sample, [somatic, germline], SAMPLE, SHA256)

    bad_decision_id = _write_decisions(
        tmp_path / "bad-id.tsv",
        [(somatic, germline, "cis")],
        overrides=[{"decision_id": "PD_0000000000000000"}],
    )
    with pytest.raises(ValueError, match="decision_id does not match"):
        load_phase_decisions(bad_decision_id, [somatic, germline], SAMPLE, SHA256)

    bad_vcf_rel = _write_decisions(
        tmp_path / "bad-vcf-rel.tsv",
        [(somatic, germline, "cis")],
        overrides=[{"vcf_relation": "trans"}],
    )
    with pytest.raises(ValueError, match="vcf_relation does not match"):
        load_phase_decisions(bad_vcf_rel, [somatic, germline], SAMPLE, SHA256)

    bad_rule = _write_decisions(
        tmp_path / "bad-rule.tsv",
        [(somatic, germline, "cis")],
        overrides=[{"decision": "TRANS"}],
    )
    with pytest.raises(ValueError, match="resolve-phase rules"):
        load_phase_decisions(bad_rule, [somatic, germline], SAMPLE, SHA256)

    dup_path = _write_decisions(
        tmp_path / "dup.tsv", [(somatic, germline, "cis"), (somatic, germline, "cis")]
    )
    with pytest.raises(ValueError, match="duplicate variant pair"):
        load_phase_decisions(dup_path, [somatic, germline], SAMPLE, SHA256)

    absent_var = _variant(12, VariantOrigin.SOMATIC)
    absent_path = _write_decisions(
        tmp_path / "absent.tsv", [(absent_var, germline, "cis")]
    )
    with pytest.raises(ValueError, match="absent from annotated VCF"):
        load_phase_decisions(absent_path, [somatic, germline], SAMPLE, SHA256)

    homozygous = _variant(3, VariantOrigin.SOMATIC, (1, 1))
    hom_path = _write_decisions(tmp_path / "hom.tsv", [(homozygous, germline, "cis")])
    with pytest.raises(ValueError, match="non-heterozygous"):
        load_phase_decisions(hom_path, [homozygous, germline], SAMPLE, SHA256)


def test_overlapping_heterozygous_variants_skip_impossible_cis_and_emit_trans_only() -> None:
    somatic = Variant(
        contig="chr1",
        start=4,
        ref="A",
        alt="T",
        origin=VariantOrigin.SOMATIC,
        source_id="som",
        source_sample=SAMPLE,
        genotype=(0, 1),
        phased=False,
        consequences=("missense_variant",),
    )
    germline_del = Variant(
        contig="chr1",
        start=3,
        ref="AAA",
        alt="A",
        origin=VariantOrigin.GERMLINE,
        source_id="germ",
        source_sample=SAMPLE,
        genotype=(0, 1),
        phased=False,
        consequences=("inframe_deletion",),
    )
    groups = group_candidate_haplotypes([somatic], [germline_del])
    assert len(groups) == 1
    assert groups[0].haplotype == "ambiguous:trans:hap2"
    assert groups[0].somatic_variants == [somatic]
    assert groups[0].germline_variants == []
    assert groups[0].phase_status is PhaseStatus.AMBIGUOUS
    assert groups[0].warnings == ("phase_ambiguous", "overlapping_alleles_trans_only")
