from __future__ import annotations

from collections.abc import Iterable

from Bio.Data import CodonTable

from .models import AppliedSequence, CdnaEditOperation, ProjectedVariant, TranslatedSequence
from .phase_common import matching_ends

_TABLE = CodonTable.unambiguous_dna_by_id[1]


def _classify_edit_type(ref: str, alt: str, left: int, right: int) -> str:
    ref_mid = len(ref) - left - right
    alt_mid = len(alt) - left - right
    if ref_mid == 1 and alt_mid == 1:
        return "snv"
    if ref_mid > 1 and alt_mid == ref_mid:
        return "mnv"
    if ref_mid == 0 and alt_mid > 0:
        return "insertion"
    if alt_mid == 0 and ref_mid > 0:
        return "deletion"
    return "delins"


def apply_variants(reference: str, variants: Iterable[ProjectedVariant]) -> AppliedSequence:
    """Apply non-overlapping cDNA edits once while retaining reference-coordinate provenance."""

    ordered = sorted(variants, key=lambda item: (item.start, item.end, item.variant.key))
    sequence: list[str] = []
    reference_map: list[int | None] = []
    coordinate_map: list[str] = []
    base_sources: list[frozenset[str]] = []
    deletion_boundaries: list[tuple[int, str]] = []
    edit_spans: list[tuple[int, int, str, int]] = []
    edits: list[CdnaEditOperation] = []
    cursor = 0
    for projected in ordered:
        if projected.start < cursor:
            raise ValueError(f"overlapping projected variants at {projected.variant.key}")
        if reference[projected.start : projected.end] != projected.ref:
            raise ValueError(f"cDNA REF mismatch at {projected.variant.key}")
        unchanged = reference[cursor : projected.start]
        sequence.extend(unchanged)
        reference_map.extend(range(cursor, projected.start))
        coordinate_map.extend(f"r:{position}" for position in range(cursor, projected.start))
        base_sources.extend([frozenset()] * len(unchanged))

        output_start = len(sequence)
        left, right = matching_ends(projected.ref, projected.alt)
        ref_middle = len(projected.ref) - left - right
        alt_middle = len(projected.alt) - left - right
        source = frozenset({projected.variant.key})
        for index, base in enumerate(projected.alt):
            sequence.append(base)
            if index < left:
                reference_map.append(projected.start + index)
                coordinate_map.append(f"r:{projected.start + index}")
                base_sources.append(frozenset())
            elif right and index >= len(projected.alt) - right:
                suffix_index = index - (len(projected.alt) - right)
                reference_map.append(projected.end - right + suffix_index)
                coordinate_map.append(f"r:{projected.end - right + suffix_index}")
                base_sources.append(frozenset())
            elif ref_middle == alt_middle:
                reference_map.append(projected.start + left + index - left)
                coordinate_map.append(f"r:{projected.start + index}")
                base_sources.append(source)
            else:
                reference_map.append(None)
                coordinate_map.append(f"v:{projected.variant.key}:{index - left}")
                base_sources.append(source)
        output_end = len(sequence)
        delta = len(projected.alt) - len(projected.ref)
        edit_spans.append((output_start + left, output_end - right, projected.variant.key, delta))
        edits.append(
            CdnaEditOperation(
                variant_key=projected.variant.key,
                origin=str(projected.variant.origin),
                genomic_contig=projected.variant.contig,
                genomic_start=projected.variant.start,
                genomic_end=projected.variant.end,
                genomic_ref=projected.variant.ref,
                genomic_alt=projected.variant.alt,
                cdna_ref_start=projected.start,
                cdna_ref_end=projected.end,
                cdna_ref=projected.ref,
                cdna_alt=projected.alt,
                applied_cdna_start=output_start,
                applied_cdna_end=output_end,
                trimmed_applied_start=output_start + left,
                trimmed_applied_end=output_end - right,
                length_delta=delta,
                edit_type=_classify_edit_type(projected.ref, projected.alt, left, right),
                consequences=tuple(projected.variant.consequences),
            )
        )
        if len(projected.ref) > len(projected.alt):
            deletion_boundaries.append((output_start + left, projected.variant.key))
        cursor = projected.end

    tail = reference[cursor:]
    sequence.extend(tail)
    reference_map.extend(range(cursor, len(reference)))
    coordinate_map.extend(f"r:{position}" for position in range(cursor, len(reference)))
    base_sources.extend([frozenset()] * len(tail))
    return AppliedSequence(
        sequence="".join(sequence),
        reference_map=reference_map,
        coordinate_map=coordinate_map,
        base_sources=base_sources,
        deletion_boundaries=deletion_boundaries,
        edit_spans=edit_spans,
        edits=edits,
    )


def applied_coordinate(applied: AppliedSequence, reference_coordinate: int) -> int | None:
    try:
        return applied.reference_map.index(reference_coordinate)
    except ValueError:
        return None


def translate_codon_token(codon: str) -> str:
    if len(codon) != 3 or any(base not in "ACGT" for base in codon):
        return "X"
    if codon in _TABLE.stop_codons:
        return "*"
    return _TABLE.forward_table[codon]


def translate_applied(applied: AppliedSequence, reference_cds_start: int) -> TranslatedSequence:
    cds_start = applied_coordinate(applied, reference_cds_start)
    if cds_start is None:
        raise ValueError("the annotated CDS start was deleted")
    protein: list[str] = []
    aa_reference_map: list[int | None] = []
    aa_coordinate_map: list[tuple[str, str, str]] = []
    aa_sources: list[frozenset[str]] = []
    found_stop = False
    for nucleotide_start in range(cds_start, len(applied.sequence) - 2, 3):
        codon = applied.sequence[nucleotide_start : nucleotide_start + 3]
        amino_acid = translate_codon_token(codon)
        if amino_acid == "*":
            found_stop = True
            break
        protein.append(amino_acid)
        nucleotide_map = applied.reference_map[nucleotide_start : nucleotide_start + 3]
        mapped: int | None = None
        if all(position is not None for position in nucleotide_map):
            positions = [int(position) for position in nucleotide_map]
            if positions == list(range(positions[0], positions[0] + 3)):
                offset = positions[0] - reference_cds_start
                if offset >= 0 and offset % 3 == 0:
                    mapped = offset // 3
        aa_reference_map.append(mapped)
        aa_coordinate_map.append(
            tuple(applied.coordinate_map[nucleotide_start : nucleotide_start + 3])
        )
        sources: set[str] = set()
        for item in applied.base_sources[nucleotide_start : nucleotide_start + 3]:
            sources.update(item)
        aa_sources.append(frozenset(sources))
    return TranslatedSequence(
        sequence="".join(protein),
        aa_reference_map=aa_reference_map,
        aa_coordinate_map=aa_coordinate_map,
        aa_sources=aa_sources,
        no_terminal_stop=not found_stop,
        cds_start=cds_start,
    )


def map_mt_to_wt(mt: TranslatedSequence, wt: TranslatedSequence) -> list[int | None]:
    wt_by_coordinate: dict[tuple[str, str, str], int] = {}
    repeated: set[tuple[str, str, str]] = set()
    for index, coordinate in enumerate(wt.aa_coordinate_map):
        if coordinate in wt_by_coordinate:
            repeated.add(coordinate)
        else:
            wt_by_coordinate[coordinate] = index
    for coordinate in repeated:
        wt_by_coordinate.pop(coordinate, None)
    return [wt_by_coordinate.get(coordinate) for coordinate in mt.aa_coordinate_map]


def somatic_effects(
    mt_applied: AppliedSequence,
    mt_translation: TranslatedSequence,
    wt_translation: TranslatedSequence,
    mt_to_wt: list[int | None],
    somatic_keys: set[str],
) -> tuple[set[int], set[int]]:
    affected: set[int] = set()
    boundaries: set[int] = set()
    for index, sources in enumerate(mt_translation.aa_sources):
        wt_index = mt_to_wt[index]
        if somatic_keys.intersection(sources) and (
            wt_index is None or mt_translation.sequence[index] != wt_translation.sequence[wt_index]
        ):
            affected.add(index)
        if (
            wt_index is not None
            and mt_translation.sequence[index] != wt_translation.sequence[wt_index]
        ):
            affected.add(index)
    wt_first_coord_aa = {
        coord[0]: aa
        for coord, aa in zip(
            wt_translation.aa_coordinate_map, wt_translation.sequence, strict=True
        )
    }
    wt_last_coord_aa = {
        coord[2]: aa
        for coord, aa in zip(
            wt_translation.aa_coordinate_map, wt_translation.sequence, strict=True
        )
    }
    for nucleotide, source in mt_applied.deletion_boundaries:
        if source in somatic_keys and nucleotide >= mt_translation.cds_start:
            offset = nucleotide - mt_translation.cds_start
            if offset % 3 == 0:
                boundary = offset // 3
                if 0 < boundary < len(mt_translation.sequence):
                    boundaries.add(boundary)
            else:
                codon_index = offset // 3
                if 0 <= codon_index < len(mt_translation.sequence):
                    coord = mt_translation.aa_coordinate_map[codon_index]
                    mt_aa = mt_translation.sequence[codon_index]
                    if wt_first_coord_aa.get(coord[0]) == mt_aa:
                        if 0 < codon_index + 1 < len(mt_translation.sequence):
                            boundaries.add(codon_index + 1)
                    elif wt_last_coord_aa.get(coord[2]) == mt_aa:
                        if 0 < codon_index < len(mt_translation.sequence):
                            boundaries.add(codon_index)
                    else:
                        affected.add(codon_index)

    cumulative_frame = 0
    active_start: int | None = None
    somatic_edits = sorted(
        span for span in mt_applied.edit_spans if span[2] in somatic_keys and span[3] != 0
    )
    for start, end, _, delta in somatic_edits:
        if end <= mt_translation.cds_start:
            continue
        aa_start = max(0, (start - mt_translation.cds_start) // 3)
        previous = cumulative_frame
        cumulative_frame = (cumulative_frame + delta) % 3
        if previous == 0 and cumulative_frame != 0:
            active_start = aa_start
        elif previous != 0 and cumulative_frame == 0 and active_start is not None:
            affected.update(range(active_start, min(aa_start + 1, len(mt_translation.sequence))))
            active_start = None
    if active_start is not None:
        affected.update(range(active_start, len(mt_translation.sequence)))
    propagate_unmapped = False
    for index, wt_index in enumerate(mt_to_wt):
        if index in affected and wt_index is None:
            propagate_unmapped = True
        if propagate_unmapped and wt_index is None:
            affected.add(index)
        elif wt_index is not None:
            propagate_unmapped = False
    return affected, boundaries
