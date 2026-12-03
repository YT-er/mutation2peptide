from __future__ import annotations

from pathlib import Path

from mutation2peptide.validation import has_vep_release_dir, validate_alignment


def test_minimal_bam_and_index_are_accepted(mini_bam, mini_reference) -> None:
    assert validate_alignment(mini_bam, mini_reference) == []


def test_has_vep_release_dir_uses_bounded_depth(tmp_path: Path) -> None:
    cache_ok = tmp_path / "cache-ok"
    (cache_ok / "homo_sapiens" / "116_GRCh38" / "chr1").mkdir(parents=True)
    assert has_vep_release_dir(cache_ok)

    cache_too_deep = tmp_path / "cache-deep"
    (cache_too_deep / "a" / "b" / "c" / "116_GRCh38").mkdir(parents=True)
    assert not has_vep_release_dir(cache_too_deep, max_depth=3)
