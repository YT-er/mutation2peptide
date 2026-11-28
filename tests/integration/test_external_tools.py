from __future__ import annotations

import csv
import json
import os
import shutil
import time
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from mutation2peptide.cli import main
from mutation2peptide.validation import command_version
from mutation2peptide.variants import reference_contig_names


@pytest.mark.external_tools
@pytest.mark.parametrize(
    ("command", "arguments"),
    (("bcftools", ["--version"]), ("whatshap", ["--version"]), ("vep", ["--version"])),
)
def test_external_tool_version_command(command: str, arguments: list[str]) -> None:
    if shutil.which(command) is None:
        pytest.skip(f"{command} is not installed")
    version, error = command_version(command, arguments)
    assert error is None
    assert version


def _write_single_sample_vcf(
    path: Path,
    contig: str,
    contig_length: int,
    records: list[tuple[int, str, str, str]],
    sample: str = "TUMOR",
) -> None:
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    header.contigs.add(contig, length=contig_length)
    header.formats.add("GT", 1, "String", "Genotype")
    header.add_sample(sample)
    with pysam.VariantFile(str(path), "w", header=header) as vcf:
        for pos1, ref, alt, var_id in records:
            record = vcf.new_record(
                contig=contig,
                start=pos1 - 1,
                alleles=(ref, alt),
                id=var_id,
                filter="PASS",
            )
            record.samples[sample]["GT"] = (0, 1)
            vcf.write(record)


def _make_read(
    name: str,
    sequence: str,
    start0: int,
    *,
    flag: int = 0,
) -> pysam.AlignedSegment:
    read = pysam.AlignedSegment()
    read.query_name = name
    read.query_sequence = sequence
    read.flag = flag
    read.reference_id = 0
    read.reference_start = start0
    read.mapping_quality = 60
    read.cigar = [(0, len(sequence))]
    read.query_qualities = pysam.qualitystring_to_array("I" * len(sequence))
    read.set_tag("RG", "rg1")
    return read


@pytest.mark.external_tools
def test_real_reference_end_to_end_pipeline(tmp_path: Path) -> None:
    ref_env = os.environ.get("M2P_TEST_REFERENCE_FASTA")
    gtf_env = os.environ.get("M2P_TEST_GTF")
    cache_env = os.environ.get("M2P_TEST_VEP_CACHE")
    if not (ref_env and gtf_env and cache_env):
        pytest.skip(
            "M2P_TEST_REFERENCE_FASTA, M2P_TEST_GTF, and M2P_TEST_VEP_CACHE must be set"
        )
    for command in ("bcftools", "whatshap", "vep"):
        if shutil.which(command) is None:
            pytest.skip(f"{command} is not installed")

    reference_fasta = Path(ref_env)
    gtf = Path(gtf_env)
    vep_cache = Path(cache_env)
    if not (reference_fasta.is_file() and gtf.is_file() and vep_cache.is_dir()):
        pytest.skip("configured real reference files do not exist")

    contig_12 = reference_contig_names(reference_fasta)["chr12"]
    window_start0 = 25245320
    window_len = 100
    with pysam.FastaFile(str(reference_fasta)) as fasta:
        contig_len = fasta.get_reference_length(contig_12)
        window_seq = fasta.fetch(contig_12, window_start0, window_start0 + window_len).upper()
        ref_g12d = fasta.fetch(contig_12, 25245349, 25245350).upper()
        ref_g10e = fasta.fetch(contig_12, 25245355, 25245356).upper()
        ref_intron = fasta.fetch(contig_12, 25245402, 25245403).upper()

    assert ref_g12d == "C"
    assert ref_g10e == "C"
    intron_alt = "A" if ref_intron != "A" else "G"

    somatic_vcf = tmp_path / "somatic.vcf"
    germline_vcf = tmp_path / "germline.vcf"
    _write_single_sample_vcf(
        somatic_vcf,
        contig_12,
        contig_len,
        [(25245350, ref_g12d, "T", "kras_g12d")],
    )
    _write_single_sample_vcf(
        germline_vcf,
        contig_12,
        contig_len,
        [
            (25245356, ref_g10e, "T", "kras_g10e"),
            (25245403, ref_intron, intron_alt, "kras_intron_splice_region"),
        ],
    )

    bam_path = tmp_path / "tumor.bam"
    bam_header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": contig_12, "LN": contig_len}],
        "RG": [{"ID": "rg1", "SM": "TUMOR"}],
    }
    cis_bases = list(window_seq)
    cis_bases[25245349 - window_start0] = "T"
    cis_bases[25245355 - window_start0] = "T"
    germ_only_bases = list(window_seq)
    germ_only_bases[25245355 - window_start0] = "T"
    with pysam.AlignmentFile(str(bam_path), "wb", header=bam_header) as bam:
        for index in range(4):
            bam.write(_make_read(f"cis-{index}", "".join(cis_bases), window_start0))
        for index in range(8):
            bam.write(
                _make_read(f"germ-only-{index}", "".join(germ_only_bases), window_start0)
            )
        for index in range(8):
            bam.write(_make_read(f"ref-{index}", window_seq, window_start0))
    pysam.index(str(bam_path))

    runner = CliRunner()
    validation_json = tmp_path / "validation.json"
    res = runner.invoke(
        main,
        [
            "validate",
            "--somatic-vcf",
            str(somatic_vcf),
            "--germline-vcf",
            str(germline_vcf),
            "--alignment",
            str(bam_path),
            "--reference-fasta",
            str(reference_fasta),
            "--gtf",
            str(gtf),
            "--vep-cache",
            str(vep_cache),
            "--output",
            str(validation_json),
        ],
    )
    assert res.exit_code == 0, res.output
    assert json.loads(validation_json.read_text())["valid"] is True

    som_norm = tmp_path / "somatic.norm.vcf.gz"
    germ_norm = tmp_path / "germline.norm.vcf.gz"
    res = runner.invoke(
        main,
        [
            "normalize",
            "--somatic-vcf",
            str(somatic_vcf),
            "--germline-vcf",
            str(germline_vcf),
            "--reference-fasta",
            str(reference_fasta),
            "--somatic-output",
            str(som_norm),
            "--germline-output",
            str(germ_norm),
            "--rejected-output",
            str(tmp_path / "normalize.rejected.tsv"),
        ],
    )
    assert res.exit_code == 0, res.output

    phased_vcf = tmp_path / "patient.phased.vcf.gz"
    res = runner.invoke(
        main,
        [
            "phase",
            "--somatic-vcf",
            str(som_norm),
            "--germline-vcf",
            str(germ_norm),
            "--alignment",
            str(bam_path),
            "--reference-fasta",
            str(reference_fasta),
            "--output-vcf",
            str(phased_vcf),
            "--rejected-output",
            str(tmp_path / "phase.rejected.tsv"),
        ],
    )
    assert res.exit_code == 0, res.output

    evidence_dir = tmp_path / "evidence"
    res = runner.invoke(
        main,
        [
            "phase-evidence",
            "--phased-vcf",
            str(phased_vcf),
            "--alignment",
            str(bam_path),
            "--reference-fasta",
            str(reference_fasta),
            "--output-dir",
            str(evidence_dir),
        ],
    )
    assert res.exit_code == 0, res.output
    with (evidence_dir / "phase_evidence.tsv").open() as handle:
        ev_rows = list(csv.DictReader(handle, delimiter="\t"))
    exonic_ev = next(
        row
        for row in ev_rows
        if {row["variant_a"], row["variant_b"]}
        == {"chr12:25245350:C>T", "chr12:25245356:C>T"}
    )
    assert exonic_ev["cis_support"] == "4"
    assert exonic_ev["trans_support"] == "0"
    assert exonic_ev["evidence_relation"] == "cis"

    decisions_tsv = tmp_path / "phase_decisions.tsv"
    res = runner.invoke(
        main,
        [
            "resolve-phase",
            "--phased-vcf",
            str(phased_vcf),
            "--phase-evidence",
            str(evidence_dir / "phase_evidence.tsv"),
            "--output",
            str(decisions_tsv),
        ],
    )
    assert res.exit_code == 0, res.output
    with decisions_tsv.open() as handle:
        dec_rows = list(csv.DictReader(handle, delimiter="\t"))
    exonic_dec = next(
        row
        for row in dec_rows
        if {row["variant_a"], row["variant_b"]}
        == {"chr12:25245350:C>T", "chr12:25245356:C>T"}
    )
    assert exonic_dec["decision"] == "CIS"

    annotated_vcf = tmp_path / "patient.annotated.vcf.gz"
    res = runner.invoke(
        main,
        [
            "annotate",
            "--input-vcf",
            str(phased_vcf),
            "--reference-fasta",
            str(reference_fasta),
            "--vep-cache",
            str(vep_cache),
            "--output-vcf",
            str(annotated_vcf),
        ],
    )
    assert res.exit_code == 0, res.output

    build_dir = tmp_path / "results"
    res = runner.invoke(
        main,
        [
            "build",
            "--annotated-vcf",
            str(annotated_vcf),
            "--reference-fasta",
            str(reference_fasta),
            "--gtf",
            str(gtf),
            "--peptide-lengths",
            "9,10",
            "--phase-decisions",
            str(decisions_tsv),
            "--output-dir",
            str(build_dir),
        ],
    )
    assert res.exit_code == 0, res.output
    with (build_dir / "rejected.tsv").open() as handle:
        rej_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert all(row["record"] != "ENST00000311936.8" for row in rej_rows)
    assert all(
        row["reason"] not in {"splice_consequence", "start_loss", "projection_failed"}
        for row in rej_rows
    )
    candidates = [
        json.loads(line)
        for line in (build_dir / "candidates.jsonl").read_text().splitlines()
    ]
    kras_mane = next(
        cand for cand in candidates if cand["transcript"]["transcript_id"] == "ENST00000311936.8"
    )
    assert kras_mane["phase_status"] == "complete"
    assert kras_mane["wt_protein"].startswith("MTEYKLVVVEAGGVGK")
    assert kras_mane["mt_protein"].startswith("MTEYKLVVVEADGVGK")
    with (build_dir / "peptides.tsv").open() as handle:
        all_peptides = list(csv.DictReader(handle, delimiter="\t"))
    assert all(row["mt_peptide"] != row["wt_peptide"] for row in all_peptides)
    peptides = {
        row["mt_peptide"]
        for row in all_peptides
        if row["transcript_id"] == "ENST00000311936.8"
    }
    assert {"VVEADGVGK", "VVVEADGVGK"}.issubset(peptides)


def _merge_cigar(ops: list[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[tuple[int, int]] = []
    for op, length in ops:
        if length <= 0:
            continue
        if merged and merged[-1][0] == op:
            merged[-1] = (op, merged[-1][1] + length)
        else:
            merged.append((op, length))
    return merged


def _make_edited_read(
    name: str,
    ref_window: str,
    window_start0: int,
    reference_id: int,
    edits: list[tuple[int, int, str]],
) -> pysam.AlignedSegment:
    """Build a read with exact query sequence and CIGAR from 0-based genomic edits."""

    seq_parts: list[str] = []
    cigar_ops: list[tuple[int, int]] = []
    cursor = window_start0
    window_end0 = window_start0 + len(ref_window)
    for pos0, ref_len, alt_seq in sorted(edits):
        assert window_start0 <= pos0 and pos0 + ref_len <= window_end0
        assert pos0 >= cursor
        if pos0 > cursor:
            seq_parts.append(ref_window[cursor - window_start0 : pos0 - window_start0])
            cigar_ops.append((0, pos0 - cursor))
        ref_slice = ref_window[pos0 - window_start0 : pos0 - window_start0 + ref_len]
        if ref_len == len(alt_seq):
            seq_parts.append(alt_seq)
            cigar_ops.append((0, ref_len))
        elif ref_len < len(alt_seq) and alt_seq.startswith(ref_slice):
            seq_parts.append(alt_seq)
            cigar_ops.append((0, ref_len))
            cigar_ops.append((1, len(alt_seq) - ref_len))
        elif ref_len > len(alt_seq) and ref_slice.startswith(alt_seq):
            seq_parts.append(alt_seq)
            cigar_ops.append((0, len(alt_seq)))
            cigar_ops.append((2, ref_len - len(alt_seq)))
        else:
            seq_parts.append(alt_seq)
            cigar_ops.append((2, ref_len))
            cigar_ops.append((1, len(alt_seq)))
        cursor = pos0 + ref_len
    if cursor < window_end0:
        seq_parts.append(ref_window[cursor - window_start0 :])
        cigar_ops.append((0, window_end0 - cursor))

    query_sequence = "".join(seq_parts)
    cigar = _merge_cigar(cigar_ops)
    assert sum(length for op, length in cigar if op in {0, 1, 4}) == len(query_sequence)

    read = pysam.AlignedSegment()
    read.query_name = name
    read.query_sequence = query_sequence
    read.flag = 0
    read.reference_id = reference_id
    read.reference_start = window_start0
    read.mapping_quality = 60
    read.cigar = cigar
    read.query_qualities = pysam.qualitystring_to_array("I" * len(query_sequence))
    read.set_tag("RG", "rg1")
    return read


def _write_multi_contig_vcf(
    path: Path,
    contigs: list[tuple[str, int]],
    records: list[tuple[str, int, str, str, str]],
    sample: str = "TUMOR",
) -> None:
    contig_rank = {name: index for index, (name, _) in enumerate(contigs)}
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    for name, length in contigs:
        header.contigs.add(name, length=length)
    header.formats.add("GT", 1, "String", "Genotype")
    header.add_sample(sample)
    ordered = sorted(records, key=lambda item: (contig_rank[item[0]], item[1], item[2], item[3]))
    with pysam.VariantFile(str(path), "w", header=header) as vcf:
        for contig, pos1, ref, alt, var_id in ordered:
            record = vcf.new_record(
                contig=contig,
                start=pos1 - 1,
                alleles=(ref, alt),
                id=var_id,
                filter="PASS",
            )
            record.samples[sample]["GT"] = (0, 1)
            vcf.write(record)


@pytest.mark.external_tools
def test_real_reference_multi_mutation_matrix(tmp_path: Path) -> None:
    ref_env = os.environ.get("M2P_TEST_REFERENCE_FASTA")
    gtf_env = os.environ.get("M2P_TEST_GTF")
    cache_env = os.environ.get("M2P_TEST_VEP_CACHE")
    if not (ref_env and gtf_env and cache_env):
        pytest.skip(
            "M2P_TEST_REFERENCE_FASTA, M2P_TEST_GTF, and M2P_TEST_VEP_CACHE must be set"
        )
    for command in ("bcftools", "whatshap", "vep"):
        if shutil.which(command) is None:
            pytest.skip(f"{command} is not installed")

    reference_fasta = Path(ref_env)
    gtf = Path(gtf_env)
    vep_cache = Path(cache_env)
    if not (reference_fasta.is_file() and gtf.is_file() and vep_cache.is_dir()):
        pytest.skip("configured real reference files do not exist")

    canonical_to_ref = reference_contig_names(reference_fasta)
    target_canonicals = [
        "chr2",
        "chr3",
        "chr5",
        "chr7",
        "chr8",
        "chr10",
        "chr12",
        "chr13",
        "chr17",
        "chr18",
        "chr19",
    ]
    with pysam.FastaFile(str(reference_fasta)) as fasta:
        contigs = [
            (canonical_to_ref[c], fasta.get_reference_length(canonical_to_ref[c]))
            for c in target_canonicals
        ]
        tid_by_canon = {c: idx for idx, c in enumerate(target_canonicals)}

        def fetch(canon: str, start0: int, end0: int) -> str:
            return fasta.fetch(canonical_to_ref[canon], start0, end0).upper()

        # Verify exact reference bases across all 15 GRCh38 MANE Select scenarios
        assert fetch("chr12", 25245349, 25245350) == "C"
        assert fetch("chr12", 25245355, 25245356) == "C"
        kras_intron_ref = fetch("chr12", 25245402, 25245403)
        kras_intron_alt = "A" if kras_intron_ref != "A" else "G"

        assert fetch("chr3", 179198999, 179199000) == "C"
        assert fetch("chr3", 179199005, 179199006) == "C"

        assert fetch("chr7", 55205436, 55205438) == "CG"
        assert fetch("chr7", 55019299, 55019300) == "G"

        assert fetch("chr17", 39727866, 39727873) == "GACACCC"
        assert fetch("chr17", 39727873, 39727874) == "C"

        assert fetch("chr17", 7676130, 7676131) == "G"
        assert fetch("chr2", 208248510, 208248512) == "AT"

        assert fetch("chr3", 41233696, 41233698) == "CT"
        assert fetch("chr3", 41233706, 41233707) == "G"
        assert fetch("chr3", 41233839, 41233840) == "C"

        assert fetch("chr18", 51078464, 51078465) == "T"
        assert fetch("chr18", 51078470, 51078471) == "C"

        assert fetch("chr10", 87933131, 87933132) == "A"
        assert fetch("chr10", 87933143, 87933144) == "G"

        assert fetch("chr7", 140834724, 140834726) == "CT"
        assert fetch("chr7", 140834731, 140834732) == "G"

        assert fetch("chr13", 48304049, 48304050) == "G"
        assert fetch("chr3", 10141847, 10141848) == "A"
        assert fetch("chr19", 1207057, 1207058) == "T"
        assert fetch("chr19", 1207203, 1207204) == "G"
        assert fetch("chr8", 127738633, 127738634) == "C"
        assert fetch("chr5", 112840838, 112840839) == "C"

        somatic_records = [
            (canonical_to_ref["chr12"], 25245350, "C", "T", "kras_g12d"),
            (canonical_to_ref["chr3"], 179199000, "C", "G", "pik3ca_h_d"),
            (canonical_to_ref["chr7"], 55205437, "CG", "AA", "egfr_mnv"),
            (canonical_to_ref["chr17"], 39727867, "GACACCC", "G", "erbb2_inframe_del"),
            (canonical_to_ref["chr17"], 7676131, "G", "GTTT", "tp53_inframe_ins"),
            (canonical_to_ref["chr2"], 208248511, "AT", "TCGAA", "idh1_delins"),
            (canonical_to_ref["chr3"], 41233697, "CT", "C", "ctnnb1_frameshift"),
            (canonical_to_ref["chr18"], 51078465, "T", "C", "smad4_stoploss"),
            (canonical_to_ref["chr10"], 87933132, "A", "G", "pten_ambig"),
            (canonical_to_ref["chr7"], 140834725, "CT", "C", "braf_fs_del"),
            (canonical_to_ref["chr7"], 140834732, "G", "GA", "braf_fs_ins"),
            (canonical_to_ref["chr13"], 48304050, "G", "A", "rb1_splice_donor"),
            (canonical_to_ref["chr3"], 10141848, "A", "G", "vhl_start_lost"),
            (canonical_to_ref["chr19"], 1207058, "T", "C", "stk11_missense"),
            (canonical_to_ref["chr8"], 127738634, "C", "T", "myc_synonymous"),
            (canonical_to_ref["chr5"], 112840839, "C", "T", "apc_stop_gained"),
        ]
        germline_records = [
            (canonical_to_ref["chr12"], 25245356, "C", "T", "kras_g10e_cis"),
            (
                canonical_to_ref["chr12"],
                25245403,
                kras_intron_ref,
                kras_intron_alt,
                "kras_intron_splice",
            ),
            (canonical_to_ref["chr3"], 179199006, "C", "A", "pik3ca_trans_germ"),
            (canonical_to_ref["chr7"], 55019300, "G", "A", "egfr_far_germ"),
            (canonical_to_ref["chr17"], 39727874, "C", "A", "erbb2_cis_germ"),
            (canonical_to_ref["chr3"], 41233707, "G", "A", "ctnnb1_tail_cis"),
            (canonical_to_ref["chr3"], 41233840, "C", "T", "ctnnb1_past_stop"),
            (canonical_to_ref["chr18"], 51078471, "C", "A", "smad4_utr_cis"),
            (canonical_to_ref["chr10"], 87933144, "G", "A", "pten_unbridged_germ"),
            (canonical_to_ref["chr19"], 1207204, "G", "A", "stk11_het_splice_donor"),
        ]

        reads: list[pysam.AlignedSegment] = []

        def add_group(
            prefix: str,
            canon: str,
            start0: int,
            length: int,
            count: int,
            edits: list[tuple[int, int, str]],
        ) -> None:
            win = fetch(canon, start0, start0 + length)
            tid = tid_by_canon[canon]
            for i in range(count):
                reads.append(_make_edited_read(f"{prefix}-{i}", win, start0, tid, edits))

        # 1. KRAS: 4 CIS + 8 germ-only + 8 ref
        add_group("kras-cis", "chr12", 25245320, 100, 4, [(25245349, 1, "T"), (25245355, 1, "T")])
        add_group("kras-germ", "chr12", 25245320, 100, 8, [(25245355, 1, "T")])
        add_group("kras-ref", "chr12", 25245320, 100, 8, [])

        # 2. PIK3CA: 4 somatic-ALT/germ-REF + 8 germ-ALT/som-REF + 8 ref
        add_group("pik3ca-tr", "chr3", 179198970, 100, 4, [(179198999, 1, "G")])
        add_group("pik3ca-germ", "chr3", 179198970, 100, 8, [(179199005, 1, "A")])
        add_group("pik3ca-ref", "chr3", 179198970, 100, 8, [])

        # 3. EGFR: 6 MNV + 6 ref
        add_group("egfr-mnv", "chr7", 55205400, 100, 6, [(55205436, 2, "AA")])
        add_group("egfr-ref", "chr7", 55205400, 100, 6, [])

        # 4. ERBB2: 6 CIS (6-bp del + cis SNP) + 8 germ-only + 8 ref
        add_group(
            "erbb2-cis",
            "chr17",
            39727830,
            100,
            6,
            [(39727866, 7, "G"), (39727873, 1, "A")],
        )
        add_group("erbb2-germ", "chr17", 39727830, 100, 8, [(39727873, 1, "A")])
        add_group("erbb2-ref", "chr17", 39727830, 100, 8, [])

        # 5. TP53: 6 inframe ins + 6 ref
        add_group("tp53-ins", "chr17", 7676090, 100, 6, [(7676130, 1, "GTTT")])
        add_group("tp53-ref", "chr17", 7676090, 100, 6, [])

        # 6. IDH1: 6 delins + 6 ref
        add_group("idh1-di", "chr2", 208248470, 100, 6, [(208248510, 2, "TCGAA")])
        add_group("idh1-ref", "chr2", 208248470, 100, 6, [])

        # 7. CTNNB1: 5 CIS (1-bp fs del + tail cis SNP) + 8 germ-only + 8 ref
        add_group(
            "ctnnb1-cis",
            "chr3",
            41233670,
            100,
            5,
            [(41233696, 2, "C"), (41233706, 1, "A")],
        )
        add_group("ctnnb1-germ", "chr3", 41233670, 100, 8, [(41233706, 1, "A")])
        add_group("ctnnb1-ref", "chr3", 41233670, 100, 8, [])

        # 8. SMAD4: 5 CIS (stop-loss + 3'UTR SNP) + 8 germ-only + 8 ref
        add_group("smad4-cis", "chr18", 51078430, 100, 5, [(51078464, 1, "C"), (51078470, 1, "A")])
        add_group("smad4-germ", "chr18", 51078430, 100, 8, [(51078470, 1, "A")])
        add_group("smad4-ref", "chr18", 51078430, 100, 8, [])

        # 9. PTEN: unbridged non-overlapping left (som only) and right (germ only) reads
        add_group("pten-som", "chr10", 87933070, 70, 5, [(87933131, 1, "G")])
        add_group("pten-som-ref", "chr10", 87933070, 70, 5, [])
        add_group("pten-germ", "chr10", 87933140, 70, 5, [(87933143, 1, "A")])
        add_group("pten-germ-ref", "chr10", 87933140, 70, 5, [])

        # 10. BRAF: 6 CIS (del + ins frame restoration) + 8 ref
        add_group(
            "braf-cis",
            "chr7",
            140834690,
            100,
            6,
            [(140834724, 2, "C"), (140834731, 1, "GA")],
        )
        add_group("braf-ref", "chr7", 140834690, 100, 8, [])

        # 11-15: supporting reads for RB1, VHL, STK11, MYC, APC
        add_group("rb1-alt", "chr13", 48304010, 80, 4, [(48304049, 1, "A")])
        add_group("vhl-alt", "chr3", 10141820, 80, 4, [(10141847, 1, "G")])
        add_group("stk11-alt", "chr19", 1207020, 80, 4, [(1207057, 1, "C")])
        add_group("myc-alt", "chr8", 127738600, 80, 4, [(127738633, 1, "T")])
        add_group("apc-alt", "chr5", 112840800, 80, 4, [(112840838, 1, "T")])

    somatic_vcf = tmp_path / "somatic.vcf"
    germline_vcf = tmp_path / "germline.vcf"
    _write_multi_contig_vcf(somatic_vcf, contigs, somatic_records)
    _write_multi_contig_vcf(germline_vcf, contigs, germline_records)

    bam_path = tmp_path / "tumor.bam"
    bam_header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": name, "LN": length} for name, length in contigs],
        "RG": [{"ID": "rg1", "SM": "TUMOR"}],
    }
    reads.sort(key=lambda item: (item.reference_id, item.reference_start, item.query_name))
    with pysam.AlignmentFile(str(bam_path), "wb", header=bam_header) as bam:
        for read in reads:
            bam.write(read)
    pysam.index(str(bam_path))

    runner = CliRunner()
    timings: dict[str, float] = {}

    def run_stage(name: str, args: list[str]) -> None:
        t0 = time.perf_counter()
        result = runner.invoke(main, args)
        timings[name] = round(time.perf_counter() - t0, 3)
        assert result.exit_code == 0, f"{name} failed:\n{result.output}"

    validation_json = tmp_path / "validation.json"
    run_stage(
        "validate",
        [
            "validate",
            "--somatic-vcf",
            str(somatic_vcf),
            "--germline-vcf",
            str(germline_vcf),
            "--alignment",
            str(bam_path),
            "--reference-fasta",
            str(reference_fasta),
            "--gtf",
            str(gtf),
            "--vep-cache",
            str(vep_cache),
            "--output",
            str(validation_json),
        ],
    )
    assert json.loads(validation_json.read_text())["valid"] is True

    som_norm = tmp_path / "somatic.norm.vcf.gz"
    germ_norm = tmp_path / "germline.norm.vcf.gz"
    norm_rej = tmp_path / "normalize.rejected.tsv"
    run_stage(
        "normalize",
        [
            "normalize",
            "--somatic-vcf",
            str(somatic_vcf),
            "--germline-vcf",
            str(germline_vcf),
            "--reference-fasta",
            str(reference_fasta),
            "--somatic-output",
            str(som_norm),
            "--germline-output",
            str(germ_norm),
            "--rejected-output",
            str(norm_rej),
        ],
    )
    assert norm_rej.read_text().count("\n") == 1

    phased_vcf = tmp_path / "patient.phased.vcf.gz"
    phase_rej = tmp_path / "phase.rejected.tsv"
    run_stage(
        "phase",
        [
            "phase",
            "--somatic-vcf",
            str(som_norm),
            "--germline-vcf",
            str(germ_norm),
            "--alignment",
            str(bam_path),
            "--reference-fasta",
            str(reference_fasta),
            "--output-vcf",
            str(phased_vcf),
            "--rejected-output",
            str(phase_rej),
        ],
    )
    assert phase_rej.read_text().count("\n") == 1

    evidence_dir = tmp_path / "evidence"
    run_stage(
        "phase-evidence",
        [
            "phase-evidence",
            "--phased-vcf",
            str(phased_vcf),
            "--alignment",
            str(bam_path),
            "--reference-fasta",
            str(reference_fasta),
            "--output-dir",
            str(evidence_dir),
        ],
    )

    decisions_tsv = tmp_path / "phase_decisions.tsv"
    run_stage(
        "resolve-phase",
        [
            "resolve-phase",
            "--phased-vcf",
            str(phased_vcf),
            "--phase-evidence",
            str(evidence_dir / "phase_evidence.tsv"),
            "--output",
            str(decisions_tsv),
        ],
    )

    annotated_vcf = tmp_path / "patient.annotated.vcf.gz"
    run_stage(
        "annotate",
        [
            "annotate",
            "--input-vcf",
            str(phased_vcf),
            "--reference-fasta",
            str(reference_fasta),
            "--vep-cache",
            str(vep_cache),
            "--output-vcf",
            str(annotated_vcf),
        ],
    )

    build_dir = tmp_path / "results"
    run_stage(
        "build",
        [
            "build",
            "--annotated-vcf",
            str(annotated_vcf),
            "--reference-fasta",
            str(reference_fasta),
            "--gtf",
            str(gtf),
            "--peptide-lengths",
            "9,10",
            "--phase-decisions",
            str(decisions_tsv),
            "--output-dir",
            str(build_dir),
        ],
    )

    with (evidence_dir / "phase_evidence.tsv").open() as handle:
        ev_rows = list(csv.DictReader(handle, delimiter="\t"))
    with decisions_tsv.open() as handle:
        dec_rows = list(csv.DictReader(handle, delimiter="\t"))
    candidates = [
        json.loads(line) for line in (build_dir / "candidates.jsonl").read_text().splitlines()
    ]
    with (build_dir / "peptides.tsv").open() as handle:
        peptide_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert peptide_rows
    assert all(row["mt_peptide"] != row["wt_peptide"] for row in peptide_rows)
    with (build_dir / "rejected.tsv").open() as handle:
        rej_rows = list(csv.DictReader(handle, delimiter="\t"))
    build_run = json.loads((build_dir / "run.json").read_text())

    def find_pair(rows: list[dict[str, str]], v1: str, v2: str) -> dict[str, str]:
        return next(row for row in rows if {row["variant_a"], row["variant_b"]} == {v1, v2})

    expected_pairs = [
        ("chr12:25245350:C>T", "chr12:25245356:C>T", "cis", "4", "0", "CIS"),
        ("chr3:179199000:C>G", "chr3:179199006:C>A", "trans", "0", "4", "TRANS"),
        ("chr17:39727867:GACACCC>G", "chr17:39727874:C>A", "cis", "6", "0", "CIS"),
        ("chr3:41233697:CT>C", "chr3:41233707:G>A", "cis", "5", "0", "CIS"),
        ("chr18:51078465:T>C", "chr18:51078471:C>A", "cis", "5", "0", "CIS"),
        ("chr7:140834725:CT>C", "chr7:140834732:G>GA", "cis", "6", "0", "CIS"),
    ]
    for v1, v2, exp_rel, exp_cis, exp_trans, exp_dec in expected_pairs:
        ev = find_pair(ev_rows, v1, v2)
        assert ev["evidence_relation"] == exp_rel, ev
        assert ev["cis_support"] == exp_cis, ev
        assert ev["trans_support"] == exp_trans, ev
        dec = find_pair(dec_rows, v1, v2)
        assert dec["decision"] == exp_dec, dec

    cands_by_tid: dict[str, list[dict[str, object]]] = {}
    for cand in candidates:
        cands_by_tid.setdefault(cand["transcript"]["transcript_id"], []).append(cand)
    peps_by_tid: dict[str, list[dict[str, str]]] = {}
    for pep in peptide_rows:
        peps_by_tid.setdefault(pep["transcript_id"], []).append(pep)

    # Assert MANE Select outcomes for all 15 scenarios
    kras = cands_by_tid["ENST00000311936.8"]
    assert len(kras) == 1 and kras[0]["phase_status"] == "complete"
    assert kras[0]["mt_protein"].startswith("MTEYKLVVVEADGVGK")
    assert any(p["mt_peptide"] == "VVEADGVGK" for p in peps_by_tid["ENST00000311936.8"])

    pik3ca = cands_by_tid["ENST00000263967.4"]
    assert len(pik3ca) == 1 and pik3ca[0]["phase_status"] == "complete"
    assert "DQLLQDES" in pik3ca[0]["mt_protein"]
    assert "HQLLQDES" in pik3ca[0]["wt_protein"]

    egfr = cands_by_tid["ENST00000275493.7"]
    assert len(egfr) == 1 and egfr[0]["phase_status"] == "complete"
    assert "LNSPAHWA" in egfr[0]["mt_protein"]
    assert len(egfr[0]["germline_variants"]) == 0

    erbb2 = cands_by_tid["ENST00000269571.10"]
    assert len(erbb2) == 1 and erbb2[0]["phase_status"] == "complete"
    assert "LKGGAA" in erbb2[0]["mt_protein"]
    assert "LTPKGGAA" in erbb2[0]["wt_protein"]

    tp53 = cands_by_tid["ENST00000269305.9"]
    assert len(tp53) == 1 and tp53[0]["phase_status"] == "complete"
    assert "AKPTPAAPA" in tp53[0]["mt_protein"]

    idh1 = cands_by_tid["ENST00000345146.7"]
    assert len(idh1) == 1 and idh1[0]["phase_status"] == "complete"
    assert "QFEWKSPNG" in idh1[0]["mt_protein"]

    ctnnb1 = cands_by_tid["ENST00000349496.11"]
    assert len(ctnnb1) == 1 and ctnnb1[0]["phase_status"] == "complete"
    assert "LGLMTGKTS" in ctnnb1[0]["mt_protein"]
    assert len(ctnnb1[0]["germline_variants"]) == 1
    assert any(p["wt_peptide"] == "" for p in peps_by_tid["ENST00000349496.11"])

    smad4 = cands_by_tid["ENST00000342988.8"]
    assert len(smad4) == 1 and smad4[0]["phase_status"] == "complete"
    assert len(smad4[0]["mt_protein"]) == len(smad4[0]["wt_protein"]) + 40
    assert "RGILPLGP" in smad4[0]["mt_protein"]
    assert any(p["wt_peptide"] == "" for p in peps_by_tid["ENST00000342988.8"])

    pten = cands_by_tid["ENST00000371953.8"]
    assert len(pten) == 2
    assert all(c["phase_status"] == "AMBIGUOUS" for c in pten)
    assert any("EAGKRRTG" in c["mt_protein"] for c in pten)
    assert any("EAGKGRTG" in c["mt_protein"] for c in pten)

    braf = cands_by_tid["ENST00000646891.2"]
    assert len(braf) == 1 and braf[0]["phase_status"] == "complete"
    assert len(braf[0]["mt_protein"]) == len(braf[0]["wt_protein"])
    assert "SSSPFVLP" in braf[0]["mt_protein"]

    assert "ENST00000267163.6" not in cands_by_tid
    assert any(
        r["record"] == "ENST00000267163.6"
        and (
            r["reason"] == "splice_consequence"
            or (
                r["reason"] == "unsupported_consequence"
                and "splice_donor_variant" in r["detail"]
            )
        )
        for r in rej_rows
    )

    assert "ENST00000256474.3" not in cands_by_tid
    assert any(
        r["record"] == "ENST00000256474.3" and r["reason"] == "start_loss" for r in rej_rows
    )

    stk11 = cands_by_tid["ENST00000326873.12"]
    assert len(stk11) == 1
    assert "germline_splice_disruption" in stk11[0]["warnings"]
    assert "HLMGDLLG" in stk11[0]["mt_protein"]
    assert any(
        r["record"] == "ENST00000326873.12"
        and r["source"] == "chr19:1207204:G>A"
        and r["reason"] == "splice_consequence"
        for r in rej_rows
    )

    myc = cands_by_tid["ENST00000621592.8"]
    assert len(myc) == 1 and myc[0]["mt_protein"] == myc[0]["wt_protein"]
    assert peps_by_tid.get("ENST00000621592.8", []) == []

    apc = cands_by_tid["ENST00000257430.9"]
    assert len(apc) == 1 and len(apc[0]["mt_protein"]) < len(apc[0]["wt_protein"])
    assert peps_by_tid.get("ENST00000257430.9", []) == []

    report_path = os.environ.get("M2P_TEST_REPORT_JSON")
    if report_path:
        mane_ids = {
            "KRAS": "ENST00000311936.8",
            "PIK3CA": "ENST00000263967.4",
            "EGFR": "ENST00000275493.7",
            "ERBB2": "ENST00000269571.10",
            "TP53": "ENST00000269305.9",
            "IDH1": "ENST00000345146.7",
            "CTNNB1": "ENST00000349496.11",
            "SMAD4": "ENST00000342988.8",
            "PTEN": "ENST00000371953.8",
            "BRAF": "ENST00000646891.2",
            "RB1": "ENST00000267163.6",
            "VHL": "ENST00000256474.3",
            "STK11": "ENST00000326873.12",
            "MYC": "ENST00000621592.8",
            "APC": "ENST00000257430.9",
        }
        summary = {
            "validation": json.loads(validation_json.read_text()),
            "timings_seconds": timings,
            "build_statistics": build_run["statistics"],
            "tool_versions": build_run["tool_versions"],
            "phase_evidence_rows": ev_rows,
            "phase_decision_rows": dec_rows,
            "genes": {
                gene: {
                    "transcript_id": tid,
                    "candidates": [
                        {
                            "haplotype": c["haplotype"],
                            "phase_status": c["phase_status"],
                            "warnings": c["warnings"],
                            "wt_len": len(c["wt_protein"]),
                            "mt_len": len(c["mt_protein"]),
                            "somatic_count": len(c["somatic_variants"]),
                            "germline_count": len(c["germline_variants"]),
                            "phase_decision_ids": c["phase_decision_ids"],
                        }
                        for c in cands_by_tid.get(tid, [])
                    ],
                    "peptide_count": len(peps_by_tid.get(tid, [])),
                    "sample_peptides": [
                        {
                            "mt_peptide": p["mt_peptide"],
                            "wt_peptide": p["wt_peptide"],
                            "haplotype": p["haplotype"],
                            "phase_status": p["phase_status"],
                            "warnings": p["warnings"],
                        }
                        for p in peps_by_tid.get(tid, [])[:3]
                    ],
                    "rejections": [r for r in rej_rows if r["record"] == tid],
                }
                for gene, tid in mane_ids.items()
            },
        }
        out_file = Path(report_path)
        out_file.parent.mkdir(parents=True, exist_ok=True)
        out_file.write_text(json.dumps(summary, indent=2))
