from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import pysam
from click.testing import CliRunner

from mutation2peptide.cli import main
from mutation2peptide.peptides import build_results
from mutation2peptide.phase_common import decision_id, pair_id
from mutation2peptide.phase_resolution import DECISION_FIELDS, decide_phase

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


def _write_annotated_vcf(
    path: Path,
    records: list[tuple[int, str, str, str, tuple[int, int], bool, int | None]],
    *,
    phased_vcf_sha256: str | None = None,
) -> Path:
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    if phased_vcf_sha256 is not None:
        header.add_meta("M2P_PHASED_VCF_SHA256", value=phased_vcf_sha256)
    header.contigs.add("chr1", length=120)
    header.info.add("M2P_ORIGIN", 1, "String", "Variant origin")
    header.info.add("M2P_SOURCE_ID", 1, "String", "Original record ID")
    header.info.add("M2P_SOURCE_SAMPLE", 1, "String", "Original sample")
    header.info.add("M2P_INPUT_GT", 1, "String", "Original genotype")
    header.info.add("M2P_INPUT_PS", 1, "String", "Original phase set")
    header.info.add("M2P_ORIGINAL_ALLELE", 1, "String", "Original allele")
    header.info.add("M2P_PHASE_SOURCE", 1, "String", "Phase source")
    header.info.add(
        "CSQ",
        ".",
        "String",
        "VEP annotations. Format: Allele|Consequence|Feature_type|Feature|SYMBOL|"
        "CANONICAL|MANE_SELECT|APPRIS",
    )
    header.formats.add("GT", 1, "String", "Genotype")
    header.formats.add("PS", 1, "Integer", "Phase set")
    header.add_sample("TUMOR")
    with pysam.VariantFile(str(path), "w", header=header) as vcf:
        for index, (pos1, ref, alt, origin, gt, phased, ps) in enumerate(records, 1):
            record = vcf.new_record(
                contig="chr1",
                start=pos1 - 1,
                alleles=(ref, alt),
                id=f"var{index}",
                filter="PASS",
            )
            record.info["M2P_ORIGIN"] = origin
            record.info["M2P_SOURCE_ID"] = f"var{index}"
            record.info["M2P_SOURCE_SAMPLE"] = "TUMOR"
            record.info["M2P_PHASE_SOURCE"] = "whatshap" if phased else "unknown"
            record.info["CSQ"] = (
                f"{alt}|missense_variant|Transcript|ENSTTEST.1|TEST|YES|"
                "ENSTTEST.1|principal1",
            )
            record.samples["TUMOR"]["GT"] = gt
            record.samples["TUMOR"].phased = phased
            if ps is not None:
                record.samples["TUMOR"]["PS"] = ps
            vcf.write(record)
    return path


def _write_decision_file(
    path: Path,
    entries: list[tuple[str, str, str, str, str, str]],
    *,
    vcf_sha256: str,
) -> Path:
    rows = []
    for var_a, origin_a, var_b, origin_b, vcf_rel, dna_rel in entries:
        decision, source, reason = decide_phase(vcf_rel, dna_rel)
        pid = pair_id(origin_a, var_a, origin_b, var_b)
        rows.append(
            {
                "decision_id": decision_id("TUMOR", vcf_sha256, pid),
                "pair_id": pid,
                "sample": "TUMOR",
                "phased_vcf_sha256": vcf_sha256,
                "contig": "chr1",
                "variant_a": var_a,
                "origin_a": origin_a,
                "variant_b": var_b,
                "origin_b": origin_b,
                "decision": decision,
                "evidence_source": source,
                "reason": reason,
                "vcf_relation": vcf_rel,
                "dna_relation": dna_rel,
            }
        )
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=DECISION_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return path


def test_build_cli_uses_phase_decisions_for_unphased_cis_pair(
    mini_reference: Path, tmp_path: Path
) -> None:
    phased_sha = hashlib.sha256(b"phased-vcf").hexdigest()
    annotated_vcf = _write_annotated_vcf(
        tmp_path / "unphased.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), False, None),
            (8, "C", "T", "germline", (0, 1), False, None),
        ],
        phased_vcf_sha256=phased_sha,
    )
    decisions_tsv = _write_decision_file(
        tmp_path / "phase_decisions.tsv",
        [("chr1:5:C>A", "somatic", "chr1:8:C>T", "germline", "unknown", "cis")],
        vcf_sha256=phased_sha,
    )
    output = tmp_path / "results-cis"
    result = CliRunner().invoke(
        main,
        [
            "build",
            "--annotated-vcf",
            str(annotated_vcf),
            "--reference-fasta",
            str(mini_reference),
            "--gtf",
            str(FIXTURES / "gencode.v50.mini.gtf"),
            "--peptide-lengths",
            "4",
            "--phase-decisions",
            str(decisions_tsv),
            "--output-dir",
            str(output),
        ],
    )
    assert result.exit_code == 0, result.output
    proteins = (output / "proteins.fasta").read_text()
    assert "MAV" in proteins
    assert "MDV" in proteins

    candidates = [
        json.loads(line)
        for line in (output / "candidates.jsonl").read_text().splitlines()
    ]
    assert len(candidates) == 1
    assert candidates[0]["phase_status"] == "complete"
    expected_id = decision_id(
        "TUMOR",
        phased_sha,
        pair_id("somatic", "chr1:5:C>A", "germline", "chr1:8:C>T"),
    )
    assert candidates[0]["phase_decision_ids"] == [expected_id]

    with (output / "peptides.tsv").open() as handle:
        peptide_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert peptide_rows
    assert all(row["phase_decision_ids"] == expected_id for row in peptide_rows)

    run = json.loads((output / "run.json").read_text())
    assert run["inputs"]["phase_decisions"]["sha256"]
    assert run["statistics"]["phase_decisions"] == {
        "input_pairs": 1,
        "candidates_with_decisions": 1,
        "conflict_candidates": 0,
    }


def test_build_handles_conflict_and_header_only_and_sha_mismatch(
    mini_reference: Path, tmp_path: Path
) -> None:
    phased_sha = hashlib.sha256(b"phased-vcf-conflict").hexdigest()
    annotated_vcf = _write_annotated_vcf(
        tmp_path / "conflict.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), True, 10),
            (11, "C", "A", "somatic", (0, 1), True, 10),
        ],
        phased_vcf_sha256=phased_sha,
    )
    conflict_tsv = _write_decision_file(
        tmp_path / "conflict.tsv",
        [("chr1:5:C>A", "somatic", "chr1:11:C>A", "somatic", "cis", "trans")],
        vcf_sha256=phased_sha,
    )
    conflict_out = tmp_path / "conflict-out"
    run = build_results(
        annotated_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        conflict_out,
        phase_decisions=conflict_tsv,
    )
    assert run["statistics"]["candidates"] == 3
    assert run["statistics"]["ambiguous_candidates"] == 3
    assert run["statistics"]["phase_decisions"]["conflict_candidates"] == 3
    candidates = [
        json.loads(line)
        for line in (conflict_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert all(
        "phase_ambiguous" in cand["warnings"] and "phase_conflict" in cand["warnings"]
        for cand in candidates
    )
    assert all(cand["phase_status"] == "AMBIGUOUS" for cand in candidates)
    assert {
        tuple(variant["start"] for variant in cand["somatic_variants"])
        for cand in candidates
    } == {(4,), (10,), (4, 10)}

    empty_tsv = _write_decision_file(
        tmp_path / "empty.tsv", [], vcf_sha256=phased_sha
    )
    empty_out = tmp_path / "empty-out"
    without_out = tmp_path / "without-out"
    build_results(
        annotated_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        empty_out,
        phase_decisions=empty_tsv,
    )
    build_results(
        annotated_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        without_out,
    )
    assert (empty_out / "proteins.fasta").read_bytes() == (
        without_out / "proteins.fasta"
    ).read_bytes()

    wrong_sha_tsv = _write_decision_file(
        tmp_path / "wrong-sha.tsv",
        [("chr1:5:C>A", "somatic", "chr1:11:C>A", "somatic", "cis", "trans")],
        vcf_sha256="f" * 64,
    )
    result = CliRunner().invoke(
        main,
        [
            "build",
            "--annotated-vcf",
            str(annotated_vcf),
            "--reference-fasta",
            str(mini_reference),
            "--gtf",
            str(FIXTURES / "gencode.v50.mini.gtf"),
            "--peptide-lengths",
            "4",
            "--phase-decisions",
            str(wrong_sha_tsv),
            "--output-dir",
            str(tmp_path / "bad-out"),
        ],
    )
    assert result.exit_code != 0
    assert "does not match annotated VCF header" in result.output


def test_build_enumerates_two_unresolved_somatic_and_germline_as_ambiguous(
    mini_reference: Path, tmp_path: Path
) -> None:
    annotated_vcf = _write_annotated_vcf(
        tmp_path / "unphased-sg.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), False, None),
            (8, "C", "T", "germline", (0, 1), False, None),
        ],
    )
    output = tmp_path / "ambiguous-sg"
    run = build_results(
        annotated_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        output,
    )
    assert run["statistics"]["candidates"] == 2
    assert run["statistics"]["ambiguous_candidates"] == 2
    proteins = (output / "proteins.fasta").read_text()
    assert "MAV" in proteins
    assert "MDV" in proteins
    assert "MAA" in proteins
    assert "MDA" in proteins

    candidates = [
        json.loads(line)
        for line in (output / "candidates.jsonl").read_text().splitlines()
    ]
    assert all(cand["phase_status"] == "AMBIGUOUS" for cand in candidates)
    assert all(cand["warnings"] == ["phase_ambiguous"] for cand in candidates)

    with (output / "peptides.tsv").open() as handle:
        peptide_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert peptide_rows
    assert all(row["phase_status"] == "AMBIGUOUS" for row in peptide_rows)
    assert all(row["warnings"] == "phase_ambiguous" for row in peptide_rows)


def test_build_enumerates_two_unresolved_somatic_variants_as_ambiguous(
    mini_reference: Path, tmp_path: Path
) -> None:
    annotated_vcf = _write_annotated_vcf(
        tmp_path / "unphased-ss.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), False, None),
            (11, "C", "A", "somatic", (0, 1), False, None),
        ],
    )
    output = tmp_path / "ambiguous-ss"
    run = build_results(
        annotated_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        output,
    )
    assert run["statistics"]["candidates"] == 3
    assert run["statistics"]["ambiguous_candidates"] == 3
    candidates = [
        json.loads(line)
        for line in (output / "candidates.jsonl").read_text().splitlines()
    ]
    assert all(cand["phase_status"] == "AMBIGUOUS" for cand in candidates)
    assert {
        tuple(variant["start"] for variant in cand["somatic_variants"])
        for cand in candidates
    } == {(4,), (10,), (4, 10)}
