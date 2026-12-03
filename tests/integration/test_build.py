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
        "unique_peptides.tsv",
        "peptide_sources.jsonl",
        "proteins.fasta",
        "candidates.jsonl",
        "sequence_audit.jsonl",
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


def test_build_multi_variant_bounded_enumeration_and_combinatorial_limit_cli(
    mini_reference: Path, tmp_path: Path
) -> None:
    vcf = _write_annotated_vcf(
        tmp_path / "three-unphased.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
            (8, "C", "T", "germline", (0, 1), False, None, "missense_variant"),
            (14, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
        ],
    )
    enum_out = tmp_path / "enum-out"
    enum_run = build_results(
        vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        enum_out,
    )
    assert enum_run["statistics"]["candidates"] == 6
    assert enum_run["statistics"]["ambiguous_candidates"] == 6
    assert enum_run["statistics"]["combinatorial_limit_candidates"] == 0
    assert enum_run["statistics"]["combinatorial_limit_clusters"] == 0

    limit_out = tmp_path / "limit-out"
    cli_result = CliRunner().invoke(
        main,
        [
            "build",
            "--annotated-vcf",
            str(vcf),
            "--reference-fasta",
            str(mini_reference),
            "--gtf",
            str(FIXTURES / "gencode.v50.mini.gtf"),
            "--peptide-lengths",
            "4",
            "--max-unknown-variants",
            "2",
            "--output-dir",
            str(limit_out),
        ],
    )
    assert cli_result.exit_code == 0, cli_result.output
    limit_run = json.loads((limit_out / "run.json").read_text())
    assert limit_run["parameters"]["max_unknown_variants"] == 2
    assert limit_run["statistics"]["candidates"] == 2
    assert limit_run["statistics"]["combinatorial_limit_candidates"] == 2
    assert limit_run["statistics"]["combinatorial_limit_clusters"] == 1
    cands = [json.loads(line) for line in (limit_out / "candidates.jsonl").read_text().splitlines()]
    assert all(c["phase_status"] == "COMBINATORIAL_LIMIT" for c in cands)
    assert all("COMBINATORIAL_LIMIT" in c["warnings"] for c in cands)
    with (limit_out / "peptides.tsv").open() as handle:
        pep_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert pep_rows
    assert all(row["phase_status"] == "COMBINATORIAL_LIMIT" for row in pep_rows)
    audits = [
        json.loads(line)
        for line in (limit_out / "sequence_audit.jsonl").read_text().splitlines()
    ]
    assert all(a["phase"]["enumeration"]["combinatorial_limit_exceeded"] for a in audits)

    combo_limit_out = tmp_path / "combo-limit-out"
    combo_result = CliRunner().invoke(
        main,
        [
            "build",
            "--annotated-vcf",
            str(vcf),
            "--reference-fasta",
            str(mini_reference),
            "--gtf",
            str(FIXTURES / "gencode.v50.mini.gtf"),
            "--peptide-lengths",
            "4",
            "--max-unknown-variants",
            "4",
            "--max-haplotype-combinations",
            "4",
            "--output-dir",
            str(combo_limit_out),
        ],
    )
    assert combo_result.exit_code == 0, combo_result.output
    combo_run = json.loads((combo_limit_out / "run.json").read_text())
    assert combo_run["parameters"]["max_haplotype_combinations"] == 4
    assert combo_run["statistics"]["combinatorial_limit_candidates"] == 2


def test_build_merges_equivalent_enumerated_proteins_and_preserves_audit(
    mini_reference: Path, tmp_path: Path
) -> None:
    vcf = _write_annotated_vcf(
        tmp_path / "syn-germ-merge.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
            (8, "C", "T", "germline", (0, 1), False, None, "missense_variant"),
            (12, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
        ],
    )
    out = tmp_path / "merged-out"
    run = build_results(
        vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        out,
    )
    assert run["statistics"]["candidates"] == 2
    assert run["statistics"]["merged_equivalent_candidates"] == 2
    assert run["variant_outcomes"] == {
        "chr1:5:C>A": "candidate",
        "chr1:8:C>T": "candidate",
        "chr1:12:T>C": "candidate",
    }
    cands = [json.loads(line) for line in (out / "candidates.jsonl").read_text().splitlines()]
    assert all("merged_equivalent_haplotypes" in c["warnings"] for c in cands)
    assert all(len(c["merged_haplotypes"]) == 2 for c in cands)
    audits = [
        json.loads(line) for line in (out / "sequence_audit.jsonl").read_text().splitlines()
    ]
    assert len(audits) == 2
    for audit in audits:
        merged_entries = audit["protein"]["merged_equivalent_haplotypes"]
        assert len(merged_entries) == 2
        assert all(entry["mt_edits"] for entry in merged_entries)


def test_build_sequence_audit_traces_phase_to_peptides(
    mini_reference: Path, tmp_path: Path
) -> None:
    phased_sha = hashlib.sha256(b"audit-phased-vcf").hexdigest()
    annotated_vcf = _write_annotated_vcf(
        tmp_path / "audit.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), False, None),
            (8, "C", "T", "germline", (0, 1), False, None),
        ],
        phased_vcf_sha256=phased_sha,
    )
    decisions_tsv = _write_decision_file(
        tmp_path / "audit.decisions.tsv",
        [("chr1:5:C>A", "somatic", "chr1:8:C>T", "germline", "unknown", "cis")],
        vcf_sha256=phased_sha,
    )
    out = tmp_path / "audit-out"
    build_results(
        annotated_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        out,
        phase_decisions=decisions_tsv,
    )
    cands = [json.loads(line) for line in (out / "candidates.jsonl").read_text().splitlines()]
    audits = [json.loads(line) for line in (out / "sequence_audit.jsonl").read_text().splitlines()]
    assert len(audits) == len(cands) == 1
    audit = audits[0]
    assert audit["schema_version"] == "1.0"
    assert audit["candidate_id"] == cands[0]["candidate_id"]
    assert audit["phase"]["phase_decisions"][0]["decision"] == "CIS"
    assert audit["transcript"]["transcript_id"] == "ENSTTEST.1"
    assert audit["transcript"]["cds_start_cdna"] == 0
    assert audit["transcript"]["cds_end_cdna"] == 36
    assert [edit["variant_key"] for edit in audit["cdna"]["wt_edits"]] == ["chr1:8:C>T"]
    assert [edit["variant_key"] for edit in audit["cdna"]["mt_edits"]] == [
        "chr1:5:C>A",
        "chr1:8:C>T",
    ]
    assert all(edit["edit_type"] == "snv" for edit in audit["cdna"]["mt_edits"])
    assert audit["protein"]["wt_length"] == len(cands[0]["wt_protein"])
    assert audit["protein"]["mt_length"] == len(cands[0]["mt_protein"])
    assert audit["peptides"]
    first_pep = audit["peptides"][0]
    assert first_pep["unique_peptide_id"].startswith("upep_")
    assert first_pep["cdna_mt_end"] - first_pep["cdna_mt_start"] == 12
    assert "chr1:5:C>A" in first_pep["covering_variants"]


def test_build_aggregates_unique_peptides_and_handles_empty_peptides(
    mini_reference: Path, tmp_path: Path
) -> None:
    multi_gtf = tmp_path / "multi.gtf"
    multi_gtf.write_text(
        "##description: evidence-based annotation of the human genome (GRCh38), version 50\n"
        'chr1\tGENCODE\ttranscript\t1\t120\t.\t+\t.\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1"; gene_name "TEST"; '
        'transcript_type "protein_coding"; tag "MANE_Select"; tag "canonical";\n'
        'chr1\tGENCODE\texon\t1\t120\t.\t+\t.\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1"; exon_number "1";\n'
        'chr1\tGENCODE\tCDS\t1\t36\t.\t+\t0\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1";\n'
        'chr1\tGENCODE\ttranscript\t1\t120\t.\t+\t.\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "2"; gene_name "TEST"; '
        'transcript_type "protein_coding";\n'
        'chr1\tGENCODE\texon\t1\t120\t.\t+\t.\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "2"; exon_number "1";\n'
        'chr1\tGENCODE\tCDS\t1\t36\t.\t+\t0\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "2";\n'
    )
    multi_vcf = tmp_path / "multi-tx.annotated.vcf"
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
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
    header.add_sample("TUMOR")
    with pysam.VariantFile(str(multi_vcf), "w", header=header) as vcf:
        record = vcf.new_record(
            contig="chr1", start=4, alleles=("C", "A"), id="var1", filter="PASS"
        )
        record.info["M2P_ORIGIN"] = "somatic"
        record.info["M2P_SOURCE_ID"] = "var1"
        record.info["M2P_SOURCE_SAMPLE"] = "TUMOR"
        record.info["M2P_PHASE_SOURCE"] = "unknown"
        record.info["CSQ"] = (
            "A|missense_variant|Transcript|ENSTTEST.1|TEST|YES|ENSTTEST.1|principal1",
            "A|missense_variant|Transcript|ENSTTEST.2|TEST|||",
        )
        record.samples["TUMOR"]["GT"] = (0, 1)
        vcf.write(record)

    out = tmp_path / "multi-out"
    run = build_results(multi_vcf, mini_reference, multi_gtf, (4,), out)
    assert run["statistics"]["candidates"] == 2
    assert run["statistics"]["peptides"] == 4
    assert run["statistics"]["unique_peptides"] == 2

    with (out / "peptides.tsv").open() as handle:
        pep_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(pep_rows) == 4
    with (out / "unique_peptides.tsv").open() as handle:
        unique_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(unique_rows) == 2
    assert all(row["source_count"] == "2" for row in unique_rows)
    assert all(row["transcript_count"] == "2" for row in unique_rows)
    assert all(row["transcript_ids"] == "ENSTTEST.1,ENSTTEST.2" for row in unique_rows)
    assert all(row["has_complete_phase"] == "true" for row in unique_rows)
    assert all(row["all_ambiguous"] == "false" for row in unique_rows)

    sources_records = [
        json.loads(line)
        for line in (out / "peptide_sources.jsonl").read_text().splitlines()
    ]
    assert len(sources_records) == 2
    assert all(len(item["sources"]) == 2 for item in sources_records)
    assert all(src["mt_start"] >= 0 for item in sources_records for src in item["sources"])

    empty_out = tmp_path / "empty-peptides"
    build_results(
        FIXTURES / "synonymous.vcf",
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        empty_out,
    )
    assert (empty_out / "unique_peptides.tsv").read_text().count("\n") == 1
    assert (empty_out / "peptide_sources.jsonl").read_text() == ""
    assert (empty_out / "sequence_audit.jsonl").read_text().strip() != ""


def test_build_upstream_germline_frameshift_and_silent_pruning_and_minimal_headers(
    mini_reference: Path, tmp_path: Path
) -> None:
    # 1. Upstream germline frameshift expands local window to downstream germline in shifted frame
    fasta, gtf = _write_long_transcript_refs(tmp_path)
    germ_fs_vcf = _write_annotated_vcf(
        tmp_path / "germ-fs.annotated.vcf",
        [
            (32, "CT", "C", "germline", (0, 1), True, 10, "frameshift_variant"),
            (40, "G", "A", "somatic", (0, 1), True, 10, "missense_variant"),
            (241, "G", "C", "germline", (0, 1), True, 10, "missense_variant"),
        ],
        contig_length=360,
    )
    fs_out = tmp_path / "germ-fs-out"
    build_results(germ_fs_vcf, fasta, gtf, (9,), fs_out)
    fs_cands = [json.loads(line) for line in (fs_out / "candidates.jsonl").read_text().splitlines()]
    assert len(fs_cands) == 1
    assert [g["start"] for g in fs_cands[0]["germline_variants"]] == [31, 240]

    # 2. Polymorphic cluster with silent germline SNPs prunes them instead of COMBINATORIAL_LIMIT
    poly_vcf = _write_annotated_vcf(
        tmp_path / "poly-silent.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
            (8, "C", "T", "germline", (0, 1), False, None, "missense_variant"),
            (12, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
            (15, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
            (18, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
            (21, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
        ],
    )
    poly_out = tmp_path / "poly-out"
    poly_run = build_results(
        poly_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (6,),
        poly_out,
    )
    assert poly_run["statistics"]["combinatorial_limit_candidates"] == 0
    assert poly_run["statistics"]["candidates"] == 2
    poly_cands = [
        json.loads(line) for line in (poly_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert all(c["phase_status"] == "AMBIGUOUS" for c in poly_cands)
    assert all("silent_germline_pruned_for_enumeration" in c["warnings"] for c in poly_cands)

    # 3. Minimal annotated VCF without optional M2P_INPUT_* headers + version mismatch warning
    minimal_vcf = tmp_path / "minimal.annotated.vcf"
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    header.contigs.add("chr1", length=120)
    header.info.add("M2P_ORIGIN", 1, "String", "Variant origin")
    header.info.add(
        "CSQ",
        ".",
        "String",
        "VEP annotations. Format: Allele|Consequence|Feature_type|Feature|SYMBOL",
    )
    header.formats.add("GT", 1, "String", "Genotype")
    header.add_sample("TUMOR")
    with pysam.VariantFile(str(minimal_vcf), "w", header=header) as vcf:
        rec = vcf.new_record(contig="chr1", start=4, alleles=("C", "A"), filter="PASS")
        rec.info["M2P_ORIGIN"] = "somatic"
        rec.info["CSQ"] = ("A|missense_variant|Transcript|ENSTTEST.99|TEST",)
        rec.samples["TUMOR"]["GT"] = (0, 1)
        vcf.write(rec)
    min_out = tmp_path / "minimal-out"
    min_run = build_results(
        minimal_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        min_out,
    )
    assert min_run["statistics"]["candidates"] == 1
    min_cands = [
        json.loads(line) for line in (min_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert "transcript_version_mismatch" in min_cands[0]["warnings"]

    # 4. Merged haplotypes are propagated to peptides.tsv and unique_peptides.tsv
    merged_vcf = _write_annotated_vcf(
        tmp_path / "merged-peps.annotated.vcf",
        [
            (5, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
            (8, "C", "T", "germline", (0, 1), False, None, "missense_variant"),
            (12, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
        ],
    )
    merged_out = tmp_path / "merged-peps-out"
    build_results(
        merged_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        merged_out,
    )
    with (merged_out / "peptides.tsv").open() as handle:
        merged_pep_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert all(len(row["merged_haplotypes"].split(",")) == 2 for row in merged_pep_rows)
    with (merged_out / "unique_peptides.tsv").open() as handle:
        merged_unique_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert any(len(row["haplotypes"].split(",")) == 2 for row in merged_unique_rows)


def test_build_compact_candidates_dynamic_references_repeat_flag_and_trans_overlap(
    mini_reference: Path, tmp_path: Path
) -> None:
    # 1. Compact candidates.jsonl + dynamic run.json["references"]
    v47_gtf = tmp_path / "gencode.v47.annotation.gtf"
    v47_gtf.write_text(
        "##description: evidence-based annotation of the human genome (GRCh38), version 47\n"
        'chr1\tGENCODE\ttranscript\t1\t120\t.\t+\t.\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1"; gene_name "TEST"; '
        'transcript_type "protein_coding"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t1\t120\t.\t+\t.\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1"; exon_number "1";\n'
        'chr1\tGENCODE\tCDS\t1\t36\t.\t+\t0\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1";\n'
    )
    vep115_vcf = _write_annotated_vcf(
        tmp_path / "vep115.annotated.vcf",
        [(5, "C", "A", "somatic", (0, 1), True, 10)],
    )
    with pysam.VariantFile(str(vep115_vcf)) as src:
        hdr = src.header.copy()
        hdr.add_meta("VEP", value='"v115.0"')
        stamped_vcf = tmp_path / "vep115.stamped.vcf"
        with pysam.VariantFile(str(stamped_vcf), "w", header=hdr) as dst:
            for rec in src:
                dst.write(rec)

    compact_out = tmp_path / "compact-out"
    compact_run = build_results(stamped_vcf, mini_reference, v47_gtf, (4,), compact_out)
    assert compact_run["references"] == {
        "assembly": "GRCh38",
        "gencode": "v47",
        "ensembl": 115,
    }
    compact_cands = [
        json.loads(line) for line in (compact_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert len(compact_cands) == 1
    cand = compact_cands[0]
    assert "mt_to_wt" not in cand
    assert cand["mt_to_wt_segments"] == [{"length": 11, "mt_start": 0, "wt_start": 0}]
    assert cand["transcript"]["exon_count"] == 1
    assert cand["transcript"]["cds_count"] == 1
    assert "cds_phases" not in cand["transcript"]

    # 2. Repeat-region peptide gets in_same_wt_protein="true" without dropping
    # MEAGTKAGT = ATG GAA GCT GGT ACT AAG GCT GGT ACT TAA
    repeat_seq = "ATGGAAGCTGGTACTAAGGCTGGTACTTAA" + "A" * 30
    repeat_fa = tmp_path / "repeat.fa"
    repeat_fa.write_text(f">chr1\n{repeat_seq}\n")
    pysam.faidx(str(repeat_fa))
    repeat_gtf = tmp_path / "repeat.gtf"
    repeat_gtf.write_text(
        "##description: evidence-based annotation of the human genome (GRCh38), version 50\n"
        'chr1\tGENCODE\ttranscript\t1\t60\t.\t+\t.\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1"; gene_name "TEST"; '
        'transcript_type "protein_coding"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t1\t60\t.\t+\t.\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1"; exon_number "1";\n'
        'chr1\tGENCODE\tCDS\t1\t30\t.\t+\t0\tgene_id "ENSGTEST.1"; '
        'transcript_id "ENSTTEST"; transcript_version "1";\n'
    )
    repeat_vcf = _write_annotated_vcf(
        tmp_path / "repeat.annotated.vcf",
        [(4, "G", "A", "somatic", (0, 1), True, 10)],  # GAA (E) -> AAA (K)
        contig_length=60,
    )
    repeat_out = tmp_path / "repeat-out"
    build_results(repeat_vcf, repeat_fa, repeat_gtf, (4,), repeat_out)
    with (repeat_out / "peptides.tsv").open() as handle:
        repeat_rows = {row["mt_peptide"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert repeat_rows["KAGT"]["in_same_wt_protein"] == "true"
    assert repeat_rows["MKAG"]["in_same_wt_protein"] == "false"
    with (repeat_out / "unique_peptides.tsv").open() as handle:
        unique_repeat = {row["mt_peptide"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert unique_repeat["KAGT"]["any_in_same_wt_protein"] == "true"
    assert unique_repeat["KAGT"]["all_in_same_wt_protein"] == "true"
    assert unique_repeat["MKAG"]["any_in_same_wt_protein"] == "false"
    repeat_audits = [
        json.loads(line)
        for line in (repeat_out / "sequence_audit.jsonl").read_text().splitlines()
    ]
    audit_by_pep = {item["mt_peptide"]: item for item in repeat_audits[0]["peptides"]}
    assert audit_by_pep["KAGT"]["in_same_wt_protein"] is True
    assert audit_by_pep["MKAG"]["in_same_wt_protein"] is False

    # 3. Overlapping het germline deletion + het somatic SNV stays clean on trans haplotype
    overlap_vcf = _write_annotated_vcf(
        tmp_path / "overlap-trans.annotated.vcf",
        [
            (4, "GCTG", "G", "germline", (0, 1), False, None, "inframe_deletion"),
            (5, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
        ],
    )
    overlap_out = tmp_path / "overlap-out"
    overlap_run = build_results(
        overlap_vcf,
        mini_reference,
        FIXTURES / "gencode.v50.mini.gtf",
        (4,),
        overlap_out,
    )
    assert overlap_run["statistics"]["candidates"] == 1
    assert overlap_run["statistics"]["rejections"] == 0
    overlap_cands = [
        json.loads(line) for line in (overlap_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert "overlapping_alleles_trans_only" in overlap_cands[0]["warnings"]


def test_build_safe_silent_pruning_preserves_same_codon_germline_epistasis(
    tmp_path: Path,
) -> None:
    fasta, gtf = _write_long_transcript_refs(tmp_path)
    # Pos 32 C>A (somatic) + Pos 33 T>G (germline synonymous) share codon 11 (GCT -> GAT=D / GAG=E)
    # Pos 36, 39, 42 T>C are independent synonymous germline SNPs in codons 12-14.
    epistasis_vcf = _write_annotated_vcf(
        tmp_path / "epistasis.annotated.vcf",
        [
            (32, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
            (33, "T", "G", "germline", (0, 1), False, None, "synonymous_variant"),
            (36, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
            (39, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
            (42, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
        ],
        contig_length=360,
    )

    default_out = tmp_path / "epistasis-default"
    default_run = build_results(epistasis_vcf, fasta, gtf, (9,), default_out)
    wide_out = tmp_path / "epistasis-wide"
    wide_run = build_results(
        epistasis_vcf,
        fasta,
        gtf,
        (9,),
        wide_out,
        max_unknown_variants=8,
        max_haplotype_combinations=128,
    )

    with (default_out / "peptides.tsv").open() as handle:
        default_peptides = {row["mt_peptide"] for row in csv.DictReader(handle, delimiter="\t")}
    with (wide_out / "peptides.tsv").open() as handle:
        wide_peptides = {row["mt_peptide"] for row in csv.DictReader(handle, delimiter="\t")}
    assert default_peptides == wide_peptides
    assert any("D" in pep for pep in default_peptides)
    assert any("E" in pep for pep in default_peptides)

    default_cands = [
        json.loads(line) for line in (default_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert len(default_cands) == 2
    assert all(cand["phase_status"] == "AMBIGUOUS" for cand in default_cands)
    assert all(
        "silent_germline_pruned_for_enumeration" in cand["warnings"] for cand in default_cands
    )
    assert wide_run["statistics"]["ambiguous_candidates"] == 2
    assert default_run["statistics"]["combinatorial_limit_candidates"] == 0

    # If safe pruning still leaves > max_unknown_variants unresolved, preserve COMBINATORIAL_LIMIT
    still_over_vcf = _write_annotated_vcf(
        tmp_path / "still-over.annotated.vcf",
        [
            (32, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
            (33, "T", "G", "germline", (0, 1), False, None, "synonymous_variant"),
            (35, "C", "A", "germline", (0, 1), False, None, "missense_variant"),
            (38, "C", "A", "germline", (0, 1), False, None, "missense_variant"),
            (41, "C", "A", "germline", (0, 1), False, None, "missense_variant"),
            (45, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
        ],
        contig_length=360,
    )
    still_over_out = tmp_path / "still-over-out"
    still_over_run = build_results(still_over_vcf, fasta, gtf, (9,), still_over_out)
    assert still_over_run["statistics"]["combinatorial_limit_candidates"] >= 1


def test_build_applies_remote_homozygous_germline_to_full_length_proteins_only(
    tmp_path: Path,
) -> None:
    fasta, gtf = _write_long_transcript_refs(tmp_path)
    control_vcf = _write_annotated_vcf(
        tmp_path / "control-som.annotated.vcf",
        [(32, "C", "A", "somatic", (0, 1), False, None, "missense_variant")],
        contig_length=360,
    )
    control_out = tmp_path / "control-out"
    build_results(control_vcf, fasta, gtf, (9,), control_out)
    with (control_out / "peptides.tsv").open() as handle:
        control_peptides = {row["mt_peptide"] for row in csv.DictReader(handle, delimiter="\t")}

    hom_bg_vcf = _write_annotated_vcf(
        tmp_path / "remote-hom-germ.annotated.vcf",
        [
            (32, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
            (241, "G", "C", "germline", (1, 1), False, None, "missense_variant"),
        ],
        contig_length=360,
    )
    hom_out = tmp_path / "remote-hom-out"
    hom_run = build_results(hom_bg_vcf, fasta, gtf, (9,), hom_out)
    assert hom_run["statistics"]["candidates"] == 1
    assert hom_run["variant_outcomes"] == {
        "chr1:32:C>A": "candidate",
        "chr1:241:G>C": "candidate",
    }

    fasta_lines = [
        line.strip()
        for line in (hom_out / "proteins.fasta").read_text().splitlines()
        if line.strip() and not line.startswith(">")
    ]
    assert len(fasta_lines) == 2
    assert fasta_lines[0][80] == "P"
    assert fasta_lines[1][80] == "P"

    audits = [
        json.loads(line) for line in (hom_out / "sequence_audit.jsonl").read_text().splitlines()
    ]
    assert [edit["variant_key"] for edit in audits[0]["cdna"]["wt_edits"]] == ["chr1:241:G>C"]
    assert [edit["variant_key"] for edit in audits[0]["cdna"]["mt_edits"]] == [
        "chr1:32:C>A",
        "chr1:241:G>C",
    ]
    with (hom_out / "peptides.tsv").open() as handle:
        hom_peptides = {row["mt_peptide"] for row in csv.DictReader(handle, delimiter="\t")}
    assert hom_peptides == control_peptides

    # Disjoint somatic variants sharing remote 1/1 germline remain independent complete clusters
    two_som_vcf = _write_annotated_vcf(
        tmp_path / "two-som-hom-germ.annotated.vcf",
        [
            (32, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
            (152, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
            (241, "G", "C", "germline", (1, 1), False, None, "missense_variant"),
        ],
        contig_length=360,
    )
    two_som_out = tmp_path / "two-som-out"
    two_som_run = build_results(two_som_vcf, fasta, gtf, (9,), two_som_out)
    assert two_som_run["statistics"]["candidates"] == 2
    assert two_som_run["statistics"]["ambiguous_candidates"] == 0
    two_som_cands = [
        json.loads(line) for line in (two_som_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert all(c["phase_status"] == "complete" for c in two_som_cands)
    assert all(c["wt_protein"][80] == "P" and c["mt_protein"][80] == "P" for c in two_som_cands)

    # Remote heterozygous germline variant with unknown phase remains excluded
    het_bg_vcf = _write_annotated_vcf(
        tmp_path / "remote-het-germ.annotated.vcf",
        [
            (32, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
            (241, "G", "C", "germline", (0, 1), False, None, "missense_variant"),
        ],
        contig_length=360,
    )
    het_out = tmp_path / "remote-het-out"
    build_results(het_bg_vcf, fasta, gtf, (9,), het_out)
    het_cands = [
        json.loads(line) for line in (het_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert len(het_cands) == 1
    assert het_cands[0]["wt_protein"][80] == "A"
    assert het_cands[0]["mt_protein"][80] == "A"


def test_build_safe_silent_pruning_preserves_vcf_plus_decision_cis_bridge(
    tmp_path: Path,
) -> None:
    fasta, gtf = _write_long_transcript_refs(tmp_path)
    # 36 is synonymous germline 0|1 PS=10 bridging 32 (0|1 PS=10) and 38 (CIS decision);
    # 27 and 42 are unphased synonymous germline variants pushing cluster het count above 4.
    bridge_records = [
        (27, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
        (32, "C", "A", "somatic", (0, 1), True, 10, "missense_variant"),
        (36, "T", "C", "germline", (0, 1), True, 10, "synonymous_variant"),
        (38, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
        (42, "T", "C", "germline", (0, 1), False, None, "synonymous_variant"),
    ]
    bridge_vcf = _write_annotated_vcf(
        tmp_path / "bridge.annotated.vcf",
        bridge_records,
        phased_vcf_sha256="b" * 64,
        contig_length=360,
    )
    bridge_decisions = _write_decision_file(
        tmp_path / "bridge.decisions.tsv",
        [("chr1:36:T>C", "germline", "chr1:38:C>A", "somatic", "unknown", "cis")],
        vcf_sha256="b" * 64,
    )
    control_vcf = _write_annotated_vcf(
        tmp_path / "bridge-control.annotated.vcf",
        bridge_records[1:4],
        phased_vcf_sha256="b" * 64,
        contig_length=360,
    )

    default_out = tmp_path / "bridge-default"
    wide_out = tmp_path / "bridge-wide"
    control_out = tmp_path / "bridge-control"
    build_results(bridge_vcf, fasta, gtf, (9,), default_out, phase_decisions=bridge_decisions)
    build_results(
        bridge_vcf,
        fasta,
        gtf,
        (9,),
        wide_out,
        phase_decisions=bridge_decisions,
        max_unknown_variants=8,
        max_haplotype_combinations=128,
    )
    build_results(control_vcf, fasta, gtf, (9,), control_out, phase_decisions=bridge_decisions)

    default_cands = [
        json.loads(line) for line in (default_out / "candidates.jsonl").read_text().splitlines()
    ]
    control_cands = [
        json.loads(line) for line in (control_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert len(default_cands) == 1
    assert [
        f"{v['contig']}:{v['start'] + 1}:{v['ref']}>{v['alt']}"
        for v in default_cands[0]["somatic_variants"]
    ] == ["chr1:32:C>A", "chr1:38:C>A"]
    assert [
        f"{v['contig']}:{v['start'] + 1}:{v['ref']}>{v['alt']}"
        for v in default_cands[0]["germline_variants"]
    ] == ["chr1:36:T>C"]
    assert default_cands[0]["phase_status"] == "complete"
    assert len(default_cands[0]["phase_decision_ids"]) == 1
    assert default_cands[0]["phase_decision_ids"] == control_cands[0]["phase_decision_ids"]
    assert "silent_germline_pruned_for_enumeration" in default_cands[0]["warnings"]

    with (default_out / "peptides.tsv").open() as handle:
        default_peps = {row["mt_peptide"] for row in csv.DictReader(handle, delimiter="\t")}
    with (wide_out / "peptides.tsv").open() as handle:
        wide_peps = {row["mt_peptide"] for row in csv.DictReader(handle, delimiter="\t")}
    with (control_out / "peptides.tsv").open() as handle:
        control_peps = {row["mt_peptide"] for row in csv.DictReader(handle, delimiter="\t")}
    assert len(default_peps) == 11
    assert default_peps == wide_peps == control_peps


def test_build_applies_remote_phased_cis_heterozygous_germline_to_full_length_proteins(
    tmp_path: Path,
) -> None:
    fasta, gtf = _write_long_transcript_refs(tmp_path)
    control_vcf = _write_annotated_vcf(
        tmp_path / "remote-cis-control.annotated.vcf",
        [(32, "C", "A", "somatic", (0, 1), True, 10, "missense_variant")],
        contig_length=360,
    )
    control_out = tmp_path / "remote-cis-control-out"
    build_results(control_vcf, fasta, gtf, (9,), control_out)
    with (control_out / "peptides.tsv").open() as handle:
        control_peps = {row["mt_peptide"] for row in csv.DictReader(handle, delimiter="\t")}

    # 1. Remote 0|1 PS=10 germline at pos 241 is cis with somatic 0|1 PS=10 at pos 32
    cis_vcf = _write_annotated_vcf(
        tmp_path / "remote-cis-het.annotated.vcf",
        [
            (32, "C", "A", "somatic", (0, 1), True, 10, "missense_variant"),
            (241, "G", "C", "germline", (0, 1), True, 10, "missense_variant"),
        ],
        contig_length=360,
    )
    cis_out = tmp_path / "remote-cis-het-out"
    cis_run = build_results(cis_vcf, fasta, gtf, (9,), cis_out)
    assert cis_run["statistics"]["candidates"] == 1
    assert cis_run["variant_outcomes"] == {
        "chr1:32:C>A": "candidate",
        "chr1:241:G>C": "candidate",
    }
    cis_cands = [
        json.loads(line) for line in (cis_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert [
        f"{v['contig']}:{v['start'] + 1}:{v['ref']}>{v['alt']}"
        for v in cis_cands[0]["germline_variants"]
    ] == ["chr1:241:G>C"]
    assert cis_cands[0]["wt_protein"][80] == "P"
    assert cis_cands[0]["mt_protein"][80] == "P"
    fasta_lines = [
        line.strip()
        for line in (cis_out / "proteins.fasta").read_text().splitlines()
        if line.strip() and not line.startswith(">")
    ]
    assert fasta_lines[0][80] == "P"
    assert fasta_lines[1][80] == "P"
    audits = [
        json.loads(line) for line in (cis_out / "sequence_audit.jsonl").read_text().splitlines()
    ]
    assert [edit["variant_key"] for edit in audits[0]["cdna"]["wt_edits"]] == ["chr1:241:G>C"]
    assert [edit["variant_key"] for edit in audits[0]["cdna"]["mt_edits"]] == [
        "chr1:32:C>A",
        "chr1:241:G>C",
    ]
    with (cis_out / "peptides.tsv").open() as handle:
        cis_peps = {row["mt_peptide"] for row in csv.DictReader(handle, delimiter="\t")}
    assert cis_peps == control_peps

    # 2. Remote 1|0 PS=10 germline at pos 241 is trans and stays excluded from both WT and MT
    trans_vcf = _write_annotated_vcf(
        tmp_path / "remote-trans-het.annotated.vcf",
        [
            (32, "C", "A", "somatic", (0, 1), True, 10, "missense_variant"),
            (241, "G", "C", "germline", (1, 0), True, 10, "missense_variant"),
        ],
        contig_length=360,
    )
    trans_out = tmp_path / "remote-trans-het-out"
    build_results(trans_vcf, fasta, gtf, (9,), trans_out)
    trans_cands = [
        json.loads(line) for line in (trans_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert trans_cands[0]["germline_variants"] == []
    assert trans_cands[0]["wt_protein"][80] == "A"
    assert trans_cands[0]["mt_protein"][80] == "A"

    # 3. Remote unphased het germline bridged via --phase-decisions CIS is also included
    dec_vcf = _write_annotated_vcf(
        tmp_path / "remote-dec-het.annotated.vcf",
        [
            (32, "C", "A", "somatic", (0, 1), False, None, "missense_variant"),
            (241, "G", "C", "germline", (0, 1), False, None, "missense_variant"),
        ],
        phased_vcf_sha256="c" * 64,
        contig_length=360,
    )
    dec_file = _write_decision_file(
        tmp_path / "remote-dec.tsv",
        [("chr1:32:C>A", "somatic", "chr1:241:G>C", "germline", "unknown", "cis")],
        vcf_sha256="c" * 64,
    )
    dec_out = tmp_path / "remote-dec-het-out"
    build_results(dec_vcf, fasta, gtf, (9,), dec_out, phase_decisions=dec_file)
    dec_cands = [
        json.loads(line) for line in (dec_out / "candidates.jsonl").read_text().splitlines()
    ]
    assert [
        f"{v['contig']}:{v['start'] + 1}:{v['ref']}>{v['alt']}"
        for v in dec_cands[0]["germline_variants"]
    ] == ["chr1:241:G>C"]
    assert dec_cands[0]["wt_protein"][80] == "P"
    assert dec_cands[0]["mt_protein"][80] == "P"
    assert len(dec_cands[0]["phase_decision_ids"]) == 1
