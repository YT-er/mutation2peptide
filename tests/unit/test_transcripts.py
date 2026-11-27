from __future__ import annotations

from pathlib import Path

import pysam
from Bio.Seq import reverse_complement

from mutation2peptide.models import Interval, Transcript, Variant, VariantOrigin
from mutation2peptide.transcripts import (
    assemble_transcript,
    load_transcripts,
    project_variant,
)


def test_load_and_assemble_positive_transcript(mini_reference: Path) -> None:
    gtf = Path(__file__).parents[1] / "fixtures" / "gencode.v50.mini.gtf"
    transcripts = load_transcripts(gtf, {"ENSTTEST.1"})
    assert set(transcripts) == {"ENSTTEST.1"}
    with pysam.FastaFile(str(mini_reference)) as fasta:
        assembled = assemble_transcript(transcripts["ENSTTEST.1"], fasta)
    assert assembled.sequence.startswith("ATGGCT")
    assert assembled.cds_start == 0
    assert assembled.cds_end == 36


def test_negative_strand_projection(mini_reference: Path) -> None:
    transcript = Transcript(
        transcript_id="ENSTNEG.1",
        gene_id="ENSGNEG.1",
        gene_name="NEG",
        contig="chr1",
        strand="-",
        interval=Interval(0, 36),
        biotype="protein_coding",
        exons=[Interval(0, 36)],
        cds=[Interval(0, 36)],
        cds_phases={Interval(0, 36): 0},
    )
    with pysam.FastaFile(str(mini_reference)) as fasta:
        assembled = assemble_transcript(transcript, fasta)
    reference = pysam.FastaFile(str(mini_reference)).fetch("chr1", 0, 36)
    assert assembled.sequence == str(reverse_complement(reference))
    genomic_ref = reference[0]
    variant = Variant(
        contig="chr1",
        start=0,
        ref=genomic_ref,
        alt="C" if genomic_ref != "C" else "A",
        origin=VariantOrigin.SOMATIC,
        source_id="v1",
        source_sample="TUMOR",
        genotype=(0, 1),
    )
    projected = project_variant(variant, assembled)
    assert projected.start == 35
    assert projected.ref == str(reverse_complement(genomic_ref))


def test_multi_exon_utr_assembly_and_cached_projection(tmp_path: Path) -> None:
    sequence = "AACCCATGGCTAAAGGGTAGTTTCCCGGGAAATGA"
    reference_path = tmp_path / "multi.fa"
    reference_path.write_text(f">chr1\n{sequence}\n")
    pysam.faidx(str(reference_path))

    pos_transcript = Transcript(
        transcript_id="ENSTPOS.1",
        gene_id="ENSGPOS.1",
        gene_name="POS",
        contig="chr1",
        strand="+",
        interval=Interval(0, 35),
        biotype="protein_coding",
        # 5'UTR(0..5), CDS(5..14), CDS(20..29), 3'UTR(29..35)
        exons=[Interval(0, 14), Interval(20, 35)],
        cds=[Interval(5, 14), Interval(20, 29)],
        cds_phases={Interval(5, 14): 0, Interval(20, 29): 0},
    )
    neg_transcript = Transcript(
        transcript_id="ENSTNEG2.1",
        gene_id="ENSGNEG2.1",
        gene_name="NEG2",
        contig="chr1",
        strand="-",
        interval=Interval(0, 35),
        biotype="protein_coding",
        exons=[Interval(0, 14), Interval(20, 35)],
        cds=[Interval(5, 14), Interval(20, 29)],
        cds_phases={Interval(20, 29): 0, Interval(5, 14): 0},
    )
    with pysam.FastaFile(str(reference_path)) as fasta:
        pos_assembled = assemble_transcript(pos_transcript, fasta)
        neg_assembled = assemble_transcript(neg_transcript, fasta)

    assert pos_assembled.cds_start == 5
    assert pos_assembled.cds_end == 23
    assert pos_assembled.sequence[pos_assembled.cds_start : pos_assembled.cds_end] == (
        sequence[5:14] + sequence[20:29]
    )
    pos_variant = Variant(
        contig="chr1",
        start=21,
        ref=sequence[21],
        alt="C" if sequence[21] != "C" else "T",
        origin=VariantOrigin.SOMATIC,
        source_id="vpos",
        source_sample="TUMOR",
        genotype=(0, 1),
    )
    assert project_variant(pos_variant, pos_assembled).start == 15

    assert neg_assembled.cds_start == 6
    assert neg_assembled.cds_end == 24
    expected_neg_cds = str(reverse_complement(sequence[20:29])) + str(
        reverse_complement(sequence[5:14])
    )
    assert (
        neg_assembled.sequence[neg_assembled.cds_start : neg_assembled.cds_end]
        == expected_neg_cds
    )
    neg_variant = Variant(
        contig="chr1",
        start=5,
        ref=sequence[5],
        alt="C" if sequence[5] != "C" else "T",
        origin=VariantOrigin.SOMATIC,
        source_id="vneg",
        source_sample="TUMOR",
        genotype=(0, 1),
    )
    assert project_variant(neg_variant, neg_assembled).start == 23
