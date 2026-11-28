from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from mutation2peptide.cli import main
from mutation2peptide.models import VariantOrigin
from mutation2peptide.phase_evidence import generate_phase_evidence
from mutation2peptide.phase_resolution import resolve_phase


def _reference_sequence(path: Path) -> str:
    with pysam.FastaFile(str(path)) as fasta:
        return fasta.fetch("chr1")


def _write_phased_vcf(
    path: Path,
    records: list[tuple[int, str, str, VariantOrigin, tuple[int, int]]],
    *,
    sample: str = "TUMOR",
) -> Path:
    plain = path.with_suffix("").with_suffix("")
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    header.contigs.add("chr1", length=120)
    header.info.add("M2P_ORIGIN", 1, "String", "Variant origin")
    header.info.add("M2P_PHASE_SOURCE", 1, "String", "Phase source")
    header.formats.add("GT", 1, "String", "Genotype")
    header.formats.add("PS", 1, "Integer", "Phase set")
    header.add_sample(sample)
    with pysam.VariantFile(str(plain), "w", header=header) as vcf:
        for start, ref, alt, origin, genotype in records:
            record = vcf.new_record(
                contig="chr1",
                start=start,
                alleles=(ref, alt),
                filter="PASS",
            )
            record.info["M2P_ORIGIN"] = str(origin)
            record.info["M2P_PHASE_SOURCE"] = "whatshap"
            record.samples[sample]["GT"] = genotype
            record.samples[sample].phased = True
            record.samples[sample]["PS"] = 10
            vcf.write(record)
    pysam.tabix_compress(str(plain), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    plain.unlink()
    return path


def _new_read(
    name: str,
    sequence: str,
    start: int,
    flag: int = 0,
) -> pysam.AlignedSegment:
    read = pysam.AlignedSegment()
    read.query_name = name
    read.query_sequence = sequence
    read.flag = flag
    read.reference_id = 0
    read.reference_start = start
    read.mapping_quality = 60
    read.cigar = [(0, len(sequence))]
    read.query_qualities = pysam.qualitystring_to_array("I" * len(sequence))
    read.set_tag("RG", "rg1")
    return read


def _write_single_end_bam(
    path: Path,
    reference: str,
    alternate_positions: tuple[int, ...],
    *,
    alt_count: int = 3,
    ref_count: int = 1,
    sample: str = "TUMOR",
) -> Path:
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": len(reference)}],
        "RG": [{"ID": "rg1", "SM": sample}],
    }
    alternate = list(reference[:30])
    for position in alternate_positions:
        alternate[position] = "A" if reference[position] != "A" else "T"
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for index in range(alt_count):
            bam.write(_new_read(f"alt-{index}", "".join(alternate), 0))
        for index in range(ref_count):
            bam.write(_new_read(f"ref-{index}", reference[:30], 0))
    pysam.index(str(path))
    return path


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_phase_evidence_cli_reports_cis_trans_and_excludes_germline_pairs(
    mini_reference: Path, tmp_path: Path
) -> None:
    reference = _reference_sequence(mini_reference)
    phased_vcf = _write_phased_vcf(
        tmp_path / "patient.phased.vcf.gz",
        [
            (4, reference[4], "A", VariantOrigin.SOMATIC, (0, 1)),
            (7, reference[7], "A", VariantOrigin.SOMATIC, (0, 1)),
            (10, reference[10], "A", VariantOrigin.GERMLINE, (0, 1)),
            (13, reference[13], "A", VariantOrigin.GERMLINE, (0, 1)),
        ],
    )
    bam = _write_single_end_bam(tmp_path / "tumor.bam", reference, (4, 7))
    output = tmp_path / "evidence"
    result = CliRunner().invoke(
        main,
        [
            "phase-evidence",
            "--phased-vcf",
            str(phased_vcf),
            "--alignment",
            str(bam),
            "--reference-fasta",
            str(mini_reference),
            "--output-dir",
            str(output),
        ],
    )
    assert result.exit_code == 0, result.output
    assert "5 个变异对" in result.output

    rows = _read_tsv(output / "phase_evidence.tsv")
    assert len(rows) == 5
    expected_vcf_sha256 = hashlib.sha256(phased_vcf.read_bytes()).hexdigest()
    assert {row["sample"] for row in rows} == {"TUMOR"}
    assert {row["phased_vcf_sha256"] for row in rows} == {expected_vcf_sha256}
    assert {row["min_informative_fragments"] for row in rows} == {"3"}
    assert {row["min_dominant_fraction"] for row in rows} == {"0.8"}
    assert all(not (row["origin_a"] == row["origin_b"] == "germline") for row in rows)
    somatic_pair = next(
        row for row in rows if row["origin_a"] == row["origin_b"] == "somatic"
    )
    assert somatic_pair["alt_alt"] == "3"
    assert somatic_pair["ref_ref"] == "1"
    assert somatic_pair["evidence_relation"] == "cis"
    assert somatic_pair["concordance"] == "concordant"
    discordant = next(row for row in rows if row["origin_b"] == "germline")
    assert discordant["evidence_relation"] == "trans"
    assert discordant["vcf_relation"] == "cis"
    assert discordant["concordance"] == "discordant"

    fragments = [
        json.loads(line) for line in (output / "fragments.jsonl").read_text().splitlines()
    ]
    assert len(fragments) == 4
    assert {fragment["query_name"] for fragment in fragments} == {
        "alt-0",
        "alt-1",
        "alt-2",
        "ref-0",
    }
    run = json.loads((output / "run.json").read_text())
    assert run["schema_version"] == 2
    assert run["statistics"]["pairs"] == 5
    assert run["parameters"]["min_mapq"] == 20
    assert run["phased_vcf_sha256"] == expected_vcf_sha256

    decisions = tmp_path / "phase_decisions.tsv"
    decision_run = resolve_phase(
        phased_vcf,
        output / "phase_evidence.tsv",
        decisions,
    )
    assert decision_run["pairs"] == 5
    assert "CONFLICT" in {row["decision"] for row in _read_tsv(decisions)}

    repeated = tmp_path / "evidence-repeated"
    generate_phase_evidence(phased_vcf, bam, mini_reference, repeated)
    for name in ("phase_evidence.tsv", "fragments.jsonl"):
        assert (output / name).read_bytes() == (repeated / name).read_bytes()

    precise = tmp_path / "evidence-precise-threshold"
    generate_phase_evidence(
        phased_vcf,
        bam,
        mini_reference,
        precise,
        min_dominant_fraction=0.8000004,
    )
    precise_rows = _read_tsv(precise / "phase_evidence.tsv")
    assert {row["min_dominant_fraction"] for row in precise_rows} == {"0.8000004"}
    assert (
        resolve_phase(
            phased_vcf,
            precise / "phase_evidence.tsv",
            tmp_path / "precise-threshold-decisions.tsv",
        )["pairs"]
        == 5
    )


def test_phase_evidence_bridges_proper_mates(
    mini_reference: Path, tmp_path: Path
) -> None:
    reference = _reference_sequence(mini_reference)
    phased_vcf = _write_phased_vcf(
        tmp_path / "paired.phased.vcf.gz",
        [
            (4, reference[4], "A", VariantOrigin.SOMATIC, (0, 1)),
            (54, reference[54], "T", VariantOrigin.GERMLINE, (0, 1)),
        ],
    )
    bam_path = tmp_path / "paired.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": len(reference)}],
        "RG": [{"ID": "rg1", "SM": "TUMOR"}],
    }
    read_pairs = []
    for index in range(3):
        left_sequence = list(reference[:20])
        left_sequence[4] = "A"
        right_sequence = list(reference[50:70])
        right_sequence[4] = "T"
        left = _new_read(f"pair-{index}", "".join(left_sequence), 0, flag=99)
        right = _new_read(f"pair-{index}", "".join(right_sequence), 50, flag=147)
        left.next_reference_id = right.next_reference_id = 0
        left.next_reference_start = 50
        right.next_reference_start = 0
        left.template_length = 70
        right.template_length = -70
        read_pairs.append((left, right))
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as bam:
        for left, _ in read_pairs:
            bam.write(left)
        for _, right in read_pairs:
            bam.write(right)
    pysam.index(str(bam_path))

    output = tmp_path / "paired-evidence"
    run = generate_phase_evidence(phased_vcf, bam_path, mini_reference, output)
    rows = _read_tsv(output / "phase_evidence.tsv")
    assert len(rows) == 1
    assert rows[0]["alt_alt"] == "3"
    assert rows[0]["evidence_relation"] == "cis"
    assert run["statistics"]["mates_retrieved"] == 3
    fragments = [
        json.loads(line) for line in (output / "fragments.jsonl").read_text().splitlines()
    ]
    assert len(fragments) == 3
    assert all(len(fragment["segments"]) == 2 for fragment in fragments)


def test_phase_evidence_skips_mate_lookup_without_second_variant(
    mini_reference: Path, tmp_path: Path
) -> None:
    reference = _reference_sequence(mini_reference)
    phased_vcf = _write_phased_vcf(
        tmp_path / "isolated.phased.vcf.gz",
        [(4, reference[4], "A", VariantOrigin.SOMATIC, (0, 1))],
    )
    bam_path = tmp_path / "isolated.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": len(reference)}],
        "RG": [{"ID": "rg1", "SM": "TUMOR"}],
    }
    read_pairs = []
    for index in range(3):
        left_sequence = list(reference[:20])
        left_sequence[4] = "A"
        right_sequence = list(reference[50:70])
        left = _new_read(f"pair-{index}", "".join(left_sequence), 0, flag=99)
        right = _new_read(f"pair-{index}", "".join(right_sequence), 50, flag=147)
        left.next_reference_id = right.next_reference_id = 0
        left.next_reference_start = 50
        right.next_reference_start = 0
        left.template_length = 70
        right.template_length = -70
        read_pairs.append((left, right))
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as bam:
        for left, _ in read_pairs:
            bam.write(left)
        for _, right in read_pairs:
            bam.write(right)
    pysam.index(str(bam_path))

    output = tmp_path / "isolated-evidence"
    run = generate_phase_evidence(phased_vcf, bam_path, mini_reference, output)
    assert run["statistics"]["pairs"] == 0
    assert run["statistics"]["mates_retrieved"] == 0
    assert run["statistics"]["alignment_filters"]["mate_skipped_no_second_variant"] == 3


def test_phase_evidence_no_pair_is_success(mini_reference: Path, tmp_path: Path) -> None:
    reference = _reference_sequence(mini_reference)
    phased_vcf = _write_phased_vcf(
        tmp_path / "single.phased.vcf.gz",
        [(4, reference[4], "A", VariantOrigin.SOMATIC, (0, 1))],
    )
    bam = _write_single_end_bam(tmp_path / "single.bam", reference, (4,))
    output = tmp_path / "no-pair"
    run = generate_phase_evidence(phased_vcf, bam, mini_reference, output)
    assert run["statistics"]["pairs"] == 0
    assert (output / "phase_evidence.tsv").read_text().count("\n") == 1
    assert (output / "fragments.jsonl").read_text() == ""


def test_phase_evidence_does_not_emit_unbridged_variant_pair(
    mini_reference: Path, tmp_path: Path
) -> None:
    reference = _reference_sequence(mini_reference)
    phased_vcf = _write_phased_vcf(
        tmp_path / "unbridged.phased.vcf.gz",
        [
            (4, reference[4], "A", VariantOrigin.SOMATIC, (0, 1)),
            (54, reference[54], "T", VariantOrigin.GERMLINE, (0, 1)),
        ],
    )
    bam_path = tmp_path / "unbridged.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": len(reference)}],
        "RG": [{"ID": "rg1", "SM": "TUMOR"}],
    }
    left_sequence = list(reference[:20])
    left_sequence[4] = "A"
    right_sequence = list(reference[50:70])
    right_sequence[4] = "T"
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as bam:
        bam.write(_new_read("left", "".join(left_sequence), 0))
        bam.write(_new_read("right", "".join(right_sequence), 50))
    pysam.index(str(bam_path))

    output = tmp_path / "unbridged-evidence"
    run = generate_phase_evidence(phased_vcf, bam_path, mini_reference, output)
    assert run["statistics"]["eligible_heterozygous_variants"] == 2
    assert run["statistics"]["pairs"] == 0
    assert (output / "phase_evidence.tsv").read_text().count("\n") == 1
    assert (output / "fragments.jsonl").read_text() == ""


def test_phase_evidence_summarizes_no_call_without_fragment_detail(
    mini_reference: Path, tmp_path: Path
) -> None:
    reference = _reference_sequence(mini_reference)
    phased_vcf = _write_phased_vcf(
        tmp_path / "low-quality.phased.vcf.gz",
        [
            (4, reference[4], "A", VariantOrigin.SOMATIC, (0, 1)),
            (7, reference[7], "A", VariantOrigin.GERMLINE, (0, 1)),
        ],
    )
    bam_path = tmp_path / "low-quality.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": len(reference)}],
        "RG": [{"ID": "rg1", "SM": "TUMOR"}],
    }
    sequence = list(reference[:30])
    sequence[4] = sequence[7] = "A"
    read = _new_read("low-quality", "".join(sequence), 0)
    qualities = [40] * len(sequence)
    qualities[7] = 10
    read.query_qualities = qualities
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as bam:
        bam.write(read)
    pysam.index(str(bam_path))

    output = tmp_path / "low-quality-evidence"
    generate_phase_evidence(phased_vcf, bam_path, mini_reference, output)
    rows = _read_tsv(output / "phase_evidence.tsv")
    assert rows[0]["no_call"] == "1"
    assert rows[0]["informative_fragments"] == "0"
    assert (output / "fragments.jsonl").read_text() == ""


def test_phase_evidence_keeps_no_call_details_in_mixed_fragment(
    mini_reference: Path, tmp_path: Path
) -> None:
    reference = _reference_sequence(mini_reference)
    phased_vcf = _write_phased_vcf(
        tmp_path / "mixed.phased.vcf.gz",
        [
            (4, reference[4], "A", VariantOrigin.SOMATIC, (0, 1)),
            (7, reference[7], "A", VariantOrigin.GERMLINE, (0, 1)),
            (10, reference[10], "A", VariantOrigin.GERMLINE, (0, 1)),
        ],
    )
    bam_path = tmp_path / "mixed.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": len(reference)}],
        "RG": [{"ID": "rg1", "SM": "TUMOR"}],
    }
    sequence = list(reference[:30])
    sequence[4] = sequence[7] = sequence[10] = "A"
    read = _new_read("mixed", "".join(sequence), 0)
    qualities = [40] * len(sequence)
    qualities[10] = 10
    read.query_qualities = qualities
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as bam:
        bam.write(read)
    pysam.index(str(bam_path))

    output = tmp_path / "mixed-evidence"
    generate_phase_evidence(phased_vcf, bam_path, mini_reference, output)
    rows = _read_tsv(output / "phase_evidence.tsv")
    assert len(rows) == 2
    assert {row["no_call"] for row in rows} == {"0", "1"}
    fragment = json.loads((output / "fragments.jsonl").read_text())
    assert {pair["pattern"] for pair in fragment["pairs"]} == {"alt_alt", "no_call"}
    assert {observation["call"] for observation in fragment["observations"]} == {
        "ALT",
        "NO_CALL",
    }


def test_phase_evidence_rejects_alignment_sample_mismatch(
    mini_reference: Path, tmp_path: Path
) -> None:
    reference = _reference_sequence(mini_reference)
    phased_vcf = _write_phased_vcf(
        tmp_path / "mismatch.phased.vcf.gz",
        [(4, reference[4], "A", VariantOrigin.SOMATIC, (0, 1))],
    )
    bam = _write_single_end_bam(
        tmp_path / "other-sample.bam", reference, (4,), sample="OTHER"
    )
    with pytest.raises(ValueError, match="not present in BAM/CRAM RG/SM"):
        generate_phase_evidence(phased_vcf, bam, mini_reference, tmp_path / "mismatch")


def test_phase_evidence_rejects_reference_mismatch(
    mini_reference: Path, tmp_path: Path
) -> None:
    reference = _reference_sequence(mini_reference)
    phased_vcf = _write_phased_vcf(
        tmp_path / "bad-ref.phased.vcf.gz",
        [(4, "T", "A", VariantOrigin.SOMATIC, (0, 1))],
    )
    bam = _write_single_end_bam(tmp_path / "bad-ref.bam", reference, (4,))
    with pytest.raises(ValueError, match="REF mismatch"):
        generate_phase_evidence(phased_vcf, bam, mini_reference, tmp_path / "bad-ref")


def test_phase_evidence_low_purity_tumor_cis_with_normal_germline_reads(
    mini_reference: Path, tmp_path: Path
) -> None:
    reference = _reference_sequence(mini_reference)
    # Germline at pos 4 (0-based), somatic at pos 7 (0-based), unphased in VCF
    plain_vcf = tmp_path / "low-purity.phased.vcf"
    phased_vcf = tmp_path / "low-purity.phased.vcf.gz"
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    header.contigs.add("chr1", length=len(reference))
    header.info.add("M2P_ORIGIN", 1, "String", "Variant origin")
    header.info.add("M2P_PHASE_SOURCE", 1, "String", "Phase source")
    header.formats.add("GT", 1, "String", "Genotype")
    header.formats.add("PS", 1, "Integer", "Phase set")
    header.add_sample("TUMOR")
    with pysam.VariantFile(str(plain_vcf), "w", header=header) as vcf:
        for pos, origin in ((4, VariantOrigin.GERMLINE), (7, VariantOrigin.SOMATIC)):
            rec = vcf.new_record(
                contig="chr1",
                start=pos,
                alleles=(reference[pos], "A"),
                filter="PASS",
            )
            rec.info["M2P_ORIGIN"] = str(origin)
            rec.info["M2P_PHASE_SOURCE"] = "unknown"
            rec.samples["TUMOR"]["GT"] = (0, 1)
            rec.samples["TUMOR"].phased = False
            vcf.write(rec)
    pysam.tabix_compress(str(plain_vcf), str(phased_vcf), force=True)
    pysam.tabix_index(str(phased_vcf), preset="vcf", force=True)
    plain_vcf.unlink()

    bam_path = tmp_path / "low-purity.bam"
    bam_header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": len(reference)}],
        "RG": [{"ID": "rg1", "SM": "TUMOR"}],
    }
    cis_seq = list(reference[:30])
    cis_seq[4] = "A"
    cis_seq[7] = "A"
    normal_germ_only_seq = list(reference[:30])
    normal_germ_only_seq[4] = "A"
    ref_seq = reference[:30]
    with pysam.AlignmentFile(str(bam_path), "wb", header=bam_header) as bam:
        for index in range(4):
            bam.write(_new_read(f"cis-{index}", "".join(cis_seq), 0))
        for index in range(8):
            bam.write(_new_read(f"norm-germ-{index}", "".join(normal_germ_only_seq), 0))
        for index in range(8):
            bam.write(_new_read(f"norm-ref-{index}", ref_seq, 0))
    pysam.index(str(bam_path))

    output = tmp_path / "low-purity-evidence"
    generate_phase_evidence(phased_vcf, bam_path, mini_reference, output)
    rows = _read_tsv(output / "phase_evidence.tsv")
    assert len(rows) == 1
    assert rows[0]["alt_alt"] == "4"
    assert rows[0]["alt_ref"] == "8"
    assert rows[0]["ref_ref"] == "8"
    assert rows[0]["cis_support"] == "4"
    assert rows[0]["trans_support"] == "0"
    assert rows[0]["informative_fragments"] == "4"
    assert rows[0]["evidence_relation"] == "cis"

    fragments = [
        json.loads(line) for line in (output / "fragments.jsonl").read_text().splitlines()
    ]
    norm_germ_fragments = [
        frag for frag in fragments if frag["query_name"].startswith("norm-germ-")
    ]
    assert len(norm_germ_fragments) == 8
    for frag in norm_germ_fragments:
        assert frag["pairs"][0]["pattern"] == "alt_ref"
        assert frag["pairs"][0]["contributes"] is False
        assert frag["pairs"][0]["direction"] is None

    decisions = tmp_path / "low-purity-decisions.tsv"
    resolve_phase(phased_vcf, output / "phase_evidence.tsv", decisions)
    decision_rows = _read_tsv(decisions)
    assert len(decision_rows) == 1
    assert decision_rows[0]["decision"] == "CIS"
    assert decision_rows[0]["evidence_source"] == "DNA_FRAGMENT"
