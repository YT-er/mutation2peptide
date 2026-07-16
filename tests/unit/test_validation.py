from __future__ import annotations

from mutation2peptide.validation import validate_alignment


def test_minimal_bam_and_index_are_accepted(mini_bam, mini_reference) -> None:
    assert validate_alignment(mini_bam, mini_reference) == []
