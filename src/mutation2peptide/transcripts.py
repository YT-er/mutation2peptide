from __future__ import annotations

import gzip
import re
from dataclasses import dataclass
from pathlib import Path

from Bio.Seq import reverse_complement

from .models import Interval, ProjectedVariant, Transcript, Variant
from .variants import canonical_contig, interval_contains

_ATTRIBUTE_RE = re.compile(r'(\S+)\s+"([^"]*)";')


@dataclass(frozen=True)
class TranscriptSequence:
    transcript: Transcript
    sequence: str
    genomic_positions: tuple[int, ...]
    cds_start: int
    cds_end: int


class ProjectionError(ValueError):
    pass


def _open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def _attributes(text: str) -> dict[str, list[str]]:
    result: dict[str, list[str]] = {}
    for key, value in _ATTRIBUTE_RE.findall(text):
        result.setdefault(key, []).append(value)
    return result


def _attribute(attributes: dict[str, list[str]], *names: str, default: str = "") -> str:
    for name in names:
        values = attributes.get(name)
        if values:
            return values[0]
    return default


def _versioned_transcript_id(attributes: dict[str, list[str]]) -> str:
    transcript_id = _attribute(attributes, "transcript_id")
    version = _attribute(attributes, "transcript_version")
    if transcript_id and version and "." not in transcript_id:
        return f"{transcript_id}.{version}"
    return transcript_id


def load_transcripts(
    gtf_path: str | Path,
    wanted_transcripts: set[str] | None = None,
) -> dict[str, Transcript]:
    """Load protein-coding transcripts from GENCODE GTF using internal coordinates."""

    path = Path(gtf_path)
    wanted_bases = {item.split(".", 1)[0] for item in wanted_transcripts or set()}
    transcripts: dict[str, Transcript] = {}
    pending_features: dict[str, list[tuple[str, Interval, int | None]]] = {}
    with _open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{path}:{line_number}: expected 9 GTF columns")
            raw_contig, _, feature, start, end, _, strand, frame, attribute_text = fields
            if feature not in {"transcript", "exon", "CDS"}:
                continue
            contig = canonical_contig(raw_contig)
            if contig is None:
                continue
            attributes = _attributes(attribute_text)
            transcript_id = _versioned_transcript_id(attributes)
            if not transcript_id:
                continue
            if wanted_bases and transcript_id.split(".", 1)[0] not in wanted_bases:
                continue
            interval = Interval(int(start) - 1, int(end))
            if feature == "transcript":
                biotype = _attribute(
                    attributes, "transcript_type", "transcript_biotype", default="unknown"
                )
                tags = set(attributes.get("tag", []))
                for name in ("mane_select", "MANE_Select", "appris_principal"):
                    tags.update(attributes.get(name, []))
                transcripts[transcript_id] = Transcript(
                    transcript_id=transcript_id,
                    gene_id=_attribute(attributes, "gene_id"),
                    gene_name=_attribute(attributes, "gene_name"),
                    contig=contig,
                    strand=strand,
                    interval=interval,
                    biotype=biotype,
                    tags=tags,
                )
            else:
                phase = None if frame == "." else int(frame)
                pending_features.setdefault(transcript_id, []).append((feature, interval, phase))

    for transcript_id, transcript in transcripts.items():
        for feature, interval, phase in pending_features.get(transcript_id, []):
            if feature == "exon":
                transcript.exons.append(interval)
            else:
                transcript.cds.append(interval)
                if phase is not None:
                    transcript.cds_phases[interval] = phase
        transcript.exons.sort()
        transcript.cds.sort()
    return {
        transcript_id: transcript
        for transcript_id, transcript in transcripts.items()
        if transcript.biotype == "protein_coding"
    }


def _fasta_contig_map(fasta) -> dict[str, str]:
    result: dict[str, str] = {}
    for name in fasta.references:
        canonical = canonical_contig(name)
        if canonical is not None:
            if canonical in result:
                raise ValueError(f"FASTA contains duplicate aliases for {canonical}")
            result[canonical] = name
    return result


def assemble_transcript(transcript: Transcript, fasta) -> TranscriptSequence:
    if not transcript.complete_cds:
        raise ValueError(f"incomplete CDS: {transcript.transcript_id}")
    if not transcript.exons:
        raise ValueError(f"transcript has no exons: {transcript.transcript_id}")
    contig_map = _fasta_contig_map(fasta)
    if transcript.contig not in contig_map:
        raise ValueError(f"FASTA is missing {transcript.contig}")
    fasta_contig = contig_map[transcript.contig]
    ordered_exons = sorted(transcript.exons, reverse=transcript.strand == "-")
    sequence_parts: list[str] = []
    positions: list[int] = []
    for exon in ordered_exons:
        exon_sequence = fasta.fetch(fasta_contig, exon.start, exon.end).upper()
        if transcript.strand == "+":
            sequence_parts.append(exon_sequence)
            positions.extend(range(exon.start, exon.end))
        elif transcript.strand == "-":
            sequence_parts.append(str(reverse_complement(exon_sequence)))
            positions.extend(range(exon.end - 1, exon.start - 1, -1))
        else:
            raise ValueError(f"invalid strand for {transcript.transcript_id}: {transcript.strand}")

    coding_indices = [
        index
        for index, position in enumerate(positions)
        if interval_contains(transcript.cds, position, position + 1)
    ]
    if not coding_indices:
        raise ValueError(f"CDS is outside exons: {transcript.transcript_id}")
    if coding_indices != list(range(min(coding_indices), max(coding_indices) + 1)):
        raise ValueError(f"CDS is not contiguous in cDNA: {transcript.transcript_id}")
    first_cds = min(transcript.cds) if transcript.strand == "+" else max(transcript.cds)
    if transcript.cds_phases.get(first_cds, 0) != 0:
        raise ValueError(f"CDS does not start in phase 0: {transcript.transcript_id}")
    return TranscriptSequence(
        transcript=transcript,
        sequence="".join(sequence_parts),
        genomic_positions=tuple(positions),
        cds_start=min(coding_indices),
        cds_end=max(coding_indices) + 1,
    )


def _common_prefix_length(ref: str, alt: str) -> int:
    length = 0
    while length < min(len(ref), len(alt)) and ref[length] == alt[length]:
        length += 1
    return length


def project_variant(variant: Variant, transcript: TranscriptSequence) -> ProjectedVariant:
    containing = [
        exon
        for exon in transcript.transcript.exons
        if exon.start <= variant.start and variant.end <= exon.end
    ]
    if len(containing) != 1:
        raise ProjectionError("variant is not fully contained in one exon")
    exon = containing[0]
    if len(variant.ref) != len(variant.alt):
        event_point = variant.start + _common_prefix_length(variant.ref, variant.alt)
        if len(variant.ref) == 1 and not (exon.start < event_point < exon.end):
            raise ProjectionError("insertion crosses an exon boundary")

    position_to_cdna = {
        position: index for index, position in enumerate(transcript.genomic_positions)
    }
    try:
        indices = [position_to_cdna[position] for position in range(variant.start, variant.end)]
    except KeyError as exc:
        raise ProjectionError("variant crosses an exon boundary") from exc
    start = min(indices)
    if transcript.transcript.strand == "+":
        ref, alt = variant.ref.upper(), variant.alt.upper()
    else:
        ref = str(reverse_complement(variant.ref.upper()))
        alt = str(reverse_complement(variant.alt.upper()))
    observed = transcript.sequence[start : start + len(ref)]
    if observed != ref:
        raise ProjectionError(f"transcript REF mismatch: expected {ref}, observed {observed}")
    return ProjectedVariant(variant=variant, start=start, ref=ref, alt=alt)
