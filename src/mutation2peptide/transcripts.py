from __future__ import annotations

import gzip
import re
from bisect import bisect_right
from dataclasses import dataclass, field
from pathlib import Path

from Bio.Seq import reverse_complement

from .models import Interval, ProjectedVariant, Transcript, Variant
from .variants import canonical_contig

_ATTRIBUTE_RE = re.compile(r'(\S+)\s+"([^"]*)";')


@dataclass(frozen=True)
class TranscriptSequence:
    transcript: Transcript
    sequence: str
    genomic_positions: tuple[int, ...]
    cds_start: int
    cds_end: int
    position_to_cdna: dict[int, int] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "position_to_cdna",
            {position: index for index, position in enumerate(self.genomic_positions)},
        )


class ProjectionError(ValueError):
    pass


def _open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def gtf_reference_metadata(gtf_path: str | Path) -> dict[str, object]:
    path = Path(gtf_path)
    header_lines: list[str] = []
    with _open_text(path) as handle:
        for _ in range(200):
            line = handle.readline()
            if not line or not line.startswith("#"):
                break
            header_lines.append(line)
    header = "".join(header_lines)

    assembly = "unknown"
    for source in (header, path.name):
        match = re.search(r"\b(GRCh3[78](?:\.p\d+)?)\b", source, re.I)
        if match:
            raw = match.group(1)
            prefix = "GRCh38" if raw.lower().startswith("grch38") else "GRCh37"
            suffix = raw[6:].lower()
            assembly = f"{prefix}{suffix}"
            break

    gencode = "unknown"
    for pattern, source in (
        (r"version\s+(\d+)", header),
        (r"(?:GENCODE|genebuild)[^\n]*?\bv?(\d+)\b", header),
        (r"(?:^|[._-])v(\d+)(?:[._-]|$)", path.name),
    ):
        match = re.search(pattern, source, re.I)
        if match:
            gencode = f"v{match.group(1)}"
            break

    ensembl: int | None = None
    ensembl_match = re.search(r"Ensembl\s+(\d+)", header, re.I)
    if ensembl_match:
        ensembl = int(ensembl_match.group(1))

    return {
        "assembly": assembly,
        "gencode": gencode,
        "ensembl": ensembl,
    }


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


def fasta_contig_map(fasta) -> dict[str, str]:
    result: dict[str, str] = {}
    for name in fasta.references:
        canonical = canonical_contig(name)
        if canonical is not None:
            if canonical in result:
                raise ValueError(f"FASTA contains duplicate aliases for {canonical}")
            result[canonical] = name
    return result


_fasta_contig_map = fasta_contig_map


def assemble_transcript(
    transcript: Transcript,
    fasta,
    contig_map: dict[str, str] | None = None,
) -> TranscriptSequence:
    if not transcript.complete_cds:
        raise ValueError(f"incomplete CDS: {transcript.transcript_id}")
    if not transcript.exons:
        raise ValueError(f"transcript has no exons: {transcript.transcript_id}")
    if contig_map is None:
        contig_map = fasta_contig_map(fasta)
    if transcript.contig not in contig_map:
        raise ValueError(f"FASTA is missing {transcript.contig}")
    fasta_contig = contig_map[transcript.contig]
    ordered_exons = sorted(transcript.exons, reverse=transcript.strand == "-")
    sorted_cds = sorted(transcript.cds)
    cds_ends = [item.end for item in sorted_cds]
    sequence_parts: list[str] = []
    positions: list[int] = []
    cdna_cds_ranges: list[tuple[int, int]] = []
    base_offset = 0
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
        cds_index = bisect_right(cds_ends, exon.start)
        while cds_index < len(sorted_cds) and sorted_cds[cds_index].start < exon.end:
            cds_interval = sorted_cds[cds_index]
            lo = max(exon.start, cds_interval.start)
            hi = min(exon.end, cds_interval.end)
            if lo < hi:
                if transcript.strand == "+":
                    cdna_cds_ranges.append(
                        (base_offset + (lo - exon.start), base_offset + (hi - exon.start))
                    )
                else:
                    cdna_cds_ranges.append(
                        (base_offset + (exon.end - hi), base_offset + (exon.end - lo))
                    )
            cds_index += 1
        base_offset += exon.end - exon.start

    if not cdna_cds_ranges:
        raise ValueError(f"CDS is outside exons: {transcript.transcript_id}")
    cdna_cds_ranges.sort()
    cds_start, cds_end = cdna_cds_ranges[0]
    for range_start, range_end in cdna_cds_ranges[1:]:
        if range_start > cds_end:
            raise ValueError(f"CDS is not contiguous in cDNA: {transcript.transcript_id}")
        cds_end = max(cds_end, range_end)
    first_cds = min(transcript.cds) if transcript.strand == "+" else max(transcript.cds)
    if transcript.cds_phases.get(first_cds, 0) != 0:
        raise ValueError(f"CDS does not start in phase 0: {transcript.transcript_id}")
    return TranscriptSequence(
        transcript=transcript,
        sequence="".join(sequence_parts),
        genomic_positions=tuple(positions),
        cds_start=cds_start,
        cds_end=cds_end,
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

    try:
        indices = [
            transcript.position_to_cdna[position]
            for position in range(variant.start, variant.end)
        ]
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
