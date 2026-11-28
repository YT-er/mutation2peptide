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
    records: list[
        tuple[int, str, str, str, tuple[int, int], bool, int | None]
        | tuple[int, str, str, str, tuple[int, int], bool, int | None, str]
    ],
    *,
    phased_vcf_sha256: str | None = None,
    contig_length: int = 120,
) -> Path:
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    if phased_vcf_sha256 is not None:
        header.add_meta("M2P_PHASED_VCF_SHA256", value=phased_vcf_sha256)
    header.contigs.add("chr1", length=contig_length)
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
        for index, entry in enumerate(records, 1):
            if len(entry) == 7:
                pos1, ref, alt, origin, gt, phased, ps = entry
                consequence = "missense_variant"
            else:
                pos1, ref, alt, origin, gt, phased, ps, consequence = entry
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
                f"{alt}|{consequence}|Transcript|ENSTTEST.1|TEST|YES|"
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


def test_build_retains_non_canonical_splice_and_isolates_germline_disruption(
    mini_reference: Path, tmp_path: Path
) -> None:
    # 1. Benign germline splice_polypyrimidine_tract_variant does not reject somatic neoantigen
    benign_splice_vcf = _write_annotated_vcf(
        tmp_path / "benign-splice.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), True, 10, "missense_variant"),
            (80, "A", "G", "germline", (0, 1), False, None, "splice_polypyrimidine_tract_variant"),
        ],
    )
    benign_out = tmp_path / "benign-splice-out"
    run = build_results(
        benign_splice_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        benign_out,
    )
    assert run["statistics"]["candidates"] == 1
    assert run["statistics"]["peptides"] > 0
    assert (benign_out / "rejected.tsv").read_text().splitlines() == [
        "stage\tsource\trecord\treason\tdetail"
    ]

    # 2. Somatic missense_variant&splice_region_variant is retained with warning
    somatic_region_vcf = _write_annotated_vcf(
        tmp_path / "somatic-splice-region.annotated.vcf",
        [
            (
                5,
                "C",
                "A",
                "somatic",
                (0, 1),
                True,
                10,
                "missense_variant&splice_region_variant",
            ),
        ],
    )
    region_out = tmp_path / "somatic-splice-region-out"
    run = build_results(
        somatic_region_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        region_out,
    )
    assert run["statistics"]["candidates"] == 1
    assert run["statistics"]["peptides"] > 0
    candidates = [
        json.loads(line)
        for line in (region_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert "splice_region_variant" in candidates[0]["warnings"]
    with (region_out / "peptides.tsv").open() as handle:
        peptide_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert all("splice_region_variant" in row["warnings"] for row in peptide_rows)

    # 3. Canonical somatic splice_donor_variant, splice_acceptor_variant, start_lost still reject
    for idx, (conseq, expected_reason) in enumerate(
        (
            ("splice_donor_variant", "splice_consequence"),
            ("splice_acceptor_variant", "splice_consequence"),
            ("start_lost", "start_loss"),
        )
    ):
        bad_vcf = _write_annotated_vcf(
            tmp_path / f"bad-{idx}.annotated.vcf",
            [(5, "C", "A", "somatic", (0, 1), True, 10, f"missense_variant&{conseq}")],
        )
        bad_out = tmp_path / f"bad-out-{idx}"
        bad_run = build_results(
            bad_vcf,
            mini_reference,
            FIXTURES / "gencode.v50.mini.gtf",
            (4,),
            bad_out,
        )
        assert bad_run["statistics"]["candidates"] == 0
        with (bad_out / "rejected.tsv").open() as handle:
            rej_rows = list(csv.DictReader(handle, delimiter="\t"))
        assert rej_rows[0]["reason"] == expected_reason

    # 4. Homozygous germline splice_donor rejects; het germline splice_donor warns
    hom_germ_vcf = _write_annotated_vcf(
        tmp_path / "hom-germ-splice.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), True, 10, "missense_variant"),
            (8, "C", "T", "germline", (1, 1), False, None, "splice_donor_variant"),
        ],
    )
    hom_out = tmp_path / "hom-germ-splice-out"
    hom_run = build_results(
        hom_germ_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        hom_out,
    )
    assert hom_run["statistics"]["candidates"] == 0

    het_germ_vcf = _write_annotated_vcf(
        tmp_path / "het-germ-splice.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), True, 10, "missense_variant"),
            (8, "C", "T", "germline", (0, 1), False, None, "splice_donor_variant"),
        ],
    )
    het_out = tmp_path / "het-germ-splice-out"
    het_run = build_results(
        het_germ_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        het_out,
    )
    assert het_run["statistics"]["candidates"] == 1
    het_cands = [
        json.loads(line)
        for line in (het_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert "germline_splice_disruption" in het_cands[0]["warnings"]
    with (het_out / "rejected.tsv").open() as handle:
        het_rej = list(csv.DictReader(handle, delimiter="\t"))
    assert len(het_rej) == 1
    assert het_rej[0]["reason"] == "splice_consequence"

    # 5. Germline exon-boundary projection failure skips germline with warning
    germ_proj_vcf = _write_annotated_vcf(
        tmp_path / "germ-proj.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), True, 10, "missense_variant"),
            (120, "A", "AT", "germline", (0, 1), False, None, "3_prime_UTR_variant"),
        ],
    )
    germ_proj_out = tmp_path / "germ-proj-out"
    germ_proj_run = build_results(
        germ_proj_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        germ_proj_out,
    )
    assert germ_proj_run["statistics"]["candidates"] == 1
    proj_cands = [
        json.loads(line)
        for line in (germ_proj_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert "germline_projection_skipped" in proj_cands[0]["warnings"]
    with (germ_proj_out / "rejected.tsv").open() as handle:
        proj_rej = list(csv.DictReader(handle, delimiter="\t"))
    assert len(proj_rej) == 1
    assert proj_rej[0]["reason"] == "projection_failed"


def _write_long_transcript_refs(tmp_path: Path) -> tuple[Path, Path]:
    # 100 codons (0..300) + TAA stop (300..303) + 57 bp 3'UTR (303..360) = 360 bp
    # Codons 14..15 (0-based 42..48) are GTA ACT so 1-bp deletion at codon 10 stops at codon 14.
    codons = ["ATG"] + ["GCT"] * 99
    codons[14] = "GTA"
    codons[15] = "ACT"
    cds_seq = "".join(codons)
    assert len(cds_seq) == 300
    seq = cds_seq + "TAA" + "CCC" * 19
    assert len(seq) == 360
    fasta = tmp_path / "long.fa"
    fasta.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fasta))
    gtf = tmp_path / "long.gtf"
    gtf.write_text(
        "##description: evidence-based annotation of the human genome (GRCh38), version 50\n"
        'chr1\tGENCODE\ttranscript\t1\t360\t.\t+\t.\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1"; gene_name "TEST"; '
        'transcript_type "protein_coding"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t1\t360\t.\t+\t.\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1"; exon_number "1";\n'
        'chr1\tGENCODE\tCDS\t1\t303\t.\t+\t0\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1";\n'
    )
    return fasta, gtf


def test_build_scopes_phasing_and_enumeration_to_local_peptide_window(
    tmp_path: Path,
) -> None:
    fasta, gtf = _write_long_transcript_refs(tmp_path)

    # 1. Near unphased germline (codon 12) + far unphased germline (codon 80) -> 2 AMBIGUOUS
    near_far_vcf = _write_annotated_vcf(
        tmp_path / "near-far.annotated.vcf",
        [
            (31, "G", "T", "somatic", (0, 1), False, None, "missense_variant"),
            (37, "G", "C", "germline", (0, 1), False, None, "missense_variant"),
            (241, "G", "C", "germline", (0, 1), False, None, "missense_variant"),
        ],
        contig_length=360,
    )
    out1 = tmp_path / "out-near-far"
    run1 = build_results(near_far_vcf, fasta, gtf, (9,), out1)
    assert run1["statistics"]["candidates"] == 2
    assert run1["statistics"]["ambiguous_candidates"] == 2
    cands1 = [json.loads(line) for line in (out1 / "candidates.jsonl").read_text().splitlines()]
    assert {len(c["germline_variants"]) for c in cands1} == {0, 1}
    assert all(
        all(g["start"] != 240 for g in c["germline_variants"]) for c in cands1
    )

    # 2. Phased S+G_near + unphased G_far -> COMPLETE (not phase_incomplete)
    phased_far_vcf = _write_annotated_vcf(
        tmp_path / "phased-far.annotated.vcf",
        [
            (31, "G", "T", "somatic", (0, 1), True, 10, "missense_variant"),
            (37, "G", "C", "germline", (0, 1), True, 10, "missense_variant"),
            (241, "G", "C", "germline", (0, 1), False, None, "missense_variant"),
        ],
        contig_length=360,
    )
    out2 = tmp_path / "out-phased-far"
    run2 = build_results(phased_far_vcf, fasta, gtf, (9,), out2)
    assert run2["statistics"]["candidates"] == 1
    cands2 = [json.loads(line) for line in (out2 / "candidates.jsonl").read_text().splitlines()]
    assert cands2[0]["phase_status"] == "complete"
    assert [g["start"] for g in cands2[0]["germline_variants"]] == [36]

    # 3. Two disjoint unphased somatic missense variants -> 2 independent COMPLETE candidates
    disjoint_vcf = _write_annotated_vcf(
        tmp_path / "disjoint.annotated.vcf",
        [
            (31, "G", "T", "somatic", (0, 1), False, None, "missense_variant"),
            (241, "G", "C", "somatic", (0, 1), False, None, "missense_variant"),
        ],
        contig_length=360,
    )
    out3 = tmp_path / "out-disjoint"
    run3 = build_results(disjoint_vcf, fasta, gtf, (9,), out3)
    assert run3["statistics"]["candidates"] == 2
    assert run3["statistics"]["ambiguous_candidates"] == 0
    cands3 = [json.loads(line) for line in (out3 / "candidates.jsonl").read_text().splitlines()]
    assert all(c["phase_status"] == "complete" for c in cands3)
    assert {tuple(v["start"] for v in c["somatic_variants"]) for c in cands3} == {(30,), (240,)}

    # 4. Frameshift stopping at codon 14 keeps tail germline (13) and drops codon 80
    fs_vcf = _write_annotated_vcf(
        tmp_path / "frameshift.annotated.vcf",
        [
            (32, "CT", "C", "somatic", (0, 1), True, 10, "frameshift_variant"),
            (40, "G", "A", "germline", (0, 1), True, 10, "missense_variant"),
            (241, "G", "C", "germline", (0, 1), False, None, "missense_variant"),
        ],
        contig_length=360,
    )
    out4 = tmp_path / "out-frameshift"
    run4 = build_results(fs_vcf, fasta, gtf, (9,), out4)
    assert run4["statistics"]["candidates"] == 1
    cands4 = [json.loads(line) for line in (out4 / "candidates.jsonl").read_text().splitlines()]
    assert cands4[0]["phase_status"] == "complete"
    assert [g["start"] for g in cands4[0]["germline_variants"]] == [39]

    # 5. Upstream somatic stop_gained + downstream somatic missense remain coupled
    stop_vcf = _write_annotated_vcf(
        tmp_path / "upstream-stop.annotated.vcf",
        [
            (31, "G", "T", "somatic", (0, 1), False, None, "stop_gained"),
            (241, "G", "C", "somatic", (0, 1), False, None, "missense_variant"),
        ],
        contig_length=360,
    )
    out5 = tmp_path / "out-upstream-stop"
    run5 = build_results(stop_vcf, fasta, gtf, (9,), out5)
    assert run5["statistics"]["candidates"] == 3
    assert run5["statistics"]["ambiguous_candidates"] == 3

    # 6. Iterative expansion across 6-bp deletion pulls codon 19 into 9-mer window
    del_expand_vcf = _write_annotated_vcf(
        tmp_path / "del-expand.annotated.vcf",
        [
            (31, "G", "T", "somatic", (0, 1), True, 10, "missense_variant"),
            (49, "GCTGCTG", "G", "germline", (0, 1), True, 10, "inframe_deletion"),
            (58, "G", "C", "germline", (0, 1), True, 10, "missense_variant"),
            (241, "G", "C", "germline", (0, 1), False, None, "missense_variant"),
        ],
        contig_length=360,
    )
    out6 = tmp_path / "out-del-expand"
    run6 = build_results(del_expand_vcf, fasta, gtf, (9,), out6)
    assert run6["statistics"]["candidates"] == 1
    assert (out6 / "rejected.tsv").read_text().splitlines() == [
        "stage\tsource\trecord\treason\tdetail"
    ]
    cands6 = [json.loads(line) for line in (out6 / "candidates.jsonl").read_text().splitlines()]
    assert cands6[0]["phase_status"] == "complete"
    assert [g["start"] for g in cands6[0]["germline_variants"]] == [48, 57]
