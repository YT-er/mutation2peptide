from __future__ import annotations

import json
from pathlib import Path

import pysam
from click.testing import CliRunner

from mutation2peptide.cli import main
from mutation2peptide.peptides import build_results

FIXTURES = Path(__file__).parents[1] / "fixtures"


def test_build_uses_phased_germline_background(mini_reference: Path, tmp_path: Path) -> None:
    output = tmp_path / "results"
    run = build_results(
        FIXTURES / "annotated.vcf",
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        output,
        {"mutation2peptide": "test"},
    )
    assert run["statistics"]["candidates"] == 1
    assert run["statistics"]["peptides"] > 0
    assert run["statistics"]["variant_outcomes"] == {
        "candidate": 2,
        "no_candidate": 0,
        "rejected": 0,
    }
    proteins = (output / "proteins.fasta").read_text()
    assert "MAV" in proteins
    assert "MDV" in proteins
    candidates = [
        json.loads(line) for line in (output / "candidates.jsonl").read_text().splitlines()
    ]
    assert candidates[0]["phase_status"] == "complete"
    assert candidates[0]["germline_variants"][0]["origin"] == "germline"
    assert candidates[0]["somatic_variants"][0]["phase_source"] == "whatshap"
    assert "canonical" in candidates[0]["transcript"]["tags"]
    assert (output / "run.json").is_file()
    assert (output / "rejected.tsv").read_text().splitlines() == [
        "stage\tsource\trecord\treason\tdetail"
    ]


def test_build_is_byte_stable(mini_reference: Path, tmp_path: Path) -> None:
    first = tmp_path / "first"
    second = tmp_path / "second"
    for output in (first, second):
        build_results(
            FIXTURES / "annotated.vcf",
            mini_reference,
            FIXTURES / "gencode.v50.mini.gtf",
            (3, 4),
            output,
        )
    for name in (
        "peptides.tsv",
        "peptides.fasta",
        "proteins.fasta",
        "candidates.jsonl",
        "rejected.tsv",
    ):
        assert (first / name).read_bytes() == (second / name).read_bytes()


def test_stop_loss_extension_uses_phased_germline_3_prime_utr(
    mini_reference: Path, tmp_path: Path
) -> None:
    output = tmp_path / "stop-loss"
    run = build_results(
        FIXTURES / "stop_loss_utr.vcf",
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        output,
    )
    assert run["statistics"]["candidates"] == 1
    proteins = (output / "proteins.fasta").read_text().splitlines()
    mt_protein = proteins[proteins.index(next(line for line in proteins if "type=MT" in line)) + 1]
    assert mt_protein.endswith("QVAA")


def test_build_cli_requires_peptide_lengths(mini_reference: Path, tmp_path: Path) -> None:
    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "build",
            "--annotated-vcf",
            str(FIXTURES / "annotated.vcf"),
            "--reference-fasta",
            str(mini_reference),
            "--gtf",
            str(FIXTURES / "gencode.v50.mini.gtf"),
            "--output-dir",
            str(tmp_path / "out"),
        ],
    )
    assert result.exit_code != 0
    assert "Missing option '--peptide-lengths'" in result.output


def test_build_cli_succeeds_when_there_are_no_candidate_peptides(
    mini_reference: Path, tmp_path: Path
) -> None:
    runner = CliRunner()
    output = tmp_path / "no-peptides"
    result = runner.invoke(
        main,
        [
            "build",
            "--annotated-vcf",
            str(FIXTURES / "synonymous.vcf"),
            "--reference-fasta",
            str(mini_reference),
            "--gtf",
            str(FIXTURES / "gencode.v50.mini.gtf"),
            "--peptide-lengths",
            "4",
            "--output-dir",
            str(output),
        ],
    )
    assert result.exit_code == 0, result.output
    assert "0 条突变肽" in result.output
    assert (output / "peptides.tsv").read_text().count("\n") == 1


def test_fixture_vcf_is_readable() -> None:
    with pysam.VariantFile(str(FIXTURES / "annotated.vcf")) as vcf:
        assert len(list(vcf)) == 2
