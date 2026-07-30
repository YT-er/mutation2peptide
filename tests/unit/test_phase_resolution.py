from __future__ import annotations

import pytest

from mutation2peptide.phase_resolution import decide_phase


@pytest.mark.parametrize(
    ("vcf_relation", "dna_relation", "expected"),
    [
        ("cis", "cis", ("CIS", "VCF_AND_DNA_FRAGMENT", "vcf_dna_concordant")),
        ("cis", "trans", ("CONFLICT", "VCF_AND_DNA_FRAGMENT", "vcf_dna_discordant")),
        ("cis", "insufficient", ("CIS", "VCF", "vcf_only_dna_insufficient")),
        (
            "cis",
            "conflicting",
            ("CONFLICT", "VCF_AND_DNA_FRAGMENT", "dna_fragment_conflicting"),
        ),
        ("trans", "cis", ("CONFLICT", "VCF_AND_DNA_FRAGMENT", "vcf_dna_discordant")),
        ("trans", "trans", ("TRANS", "VCF_AND_DNA_FRAGMENT", "vcf_dna_concordant")),
        ("trans", "insufficient", ("TRANS", "VCF", "vcf_only_dna_insufficient")),
        (
            "trans",
            "conflicting",
            ("CONFLICT", "VCF_AND_DNA_FRAGMENT", "dna_fragment_conflicting"),
        ),
        ("unknown", "cis", ("CIS", "DNA_FRAGMENT", "dna_fragment_only")),
        ("unknown", "trans", ("TRANS", "DNA_FRAGMENT", "dna_fragment_only")),
        ("unknown", "insufficient", ("UNKNOWN", "NONE", "no_resolved_phase")),
        (
            "unknown",
            "conflicting",
            ("CONFLICT", "DNA_FRAGMENT", "dna_fragment_conflicting"),
        ),
    ],
)
def test_decide_phase_matrix(
    vcf_relation: str,
    dna_relation: str,
    expected: tuple[str, str, str],
) -> None:
    assert decide_phase(vcf_relation, dna_relation) == expected


def test_decide_phase_rejects_unknown_enums() -> None:
    with pytest.raises(ValueError, match="invalid VCF relation"):
        decide_phase("same_block", "cis")
    with pytest.raises(ValueError, match="invalid DNA relation"):
        decide_phase("cis", "ambiguous")
