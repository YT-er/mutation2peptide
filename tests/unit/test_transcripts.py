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
