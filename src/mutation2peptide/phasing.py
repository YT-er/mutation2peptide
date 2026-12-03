from __future__ import annotations

import shutil
import tempfile
from pathlib import Path

from .models import Rejection, Variant, VariantOrigin
from .outputs import assert_distinct_outputs, ensure_parent, write_rejections
from .phase_common import CONTIG_RANK
from .variants import (
    _compress_vcf,
    _rename_vcf_contigs,
    _run_checked,
    find_incompatible_overlapping_variants,
    reference_contig_names,
    stable_phase_set,
)

PHASE_INFO_HEADER = (
    "##INFO=<ID=M2P_PHASE_SOURCE,Number=1,Type=String,"
    'Description="Phase source: whatshap, input_vcf, or unknown">'
)


def _single_sample_name(path: Path) -> str:
    import pysam

    with pysam.VariantFile(str(path)) as vcf:
        samples = list(vcf.header.samples)
    if len(samples) != 1:
        raise ValueError(f"{path}: expected exactly one sample, found {len(samples)}")
    return samples[0]


def _read_variants(path: Path, expected_origin: VariantOrigin) -> list[Variant]:
    import pysam

    variants: list[Variant] = []
    with pysam.VariantFile(str(path)) as vcf:
        sample = _single_sample_name(path)
        optional_info = {
            name
            for name in (
                "M2P_ORIGIN",
                "M2P_SOURCE_ID",
                "M2P_SOURCE_SAMPLE",
                "M2P_INPUT_GT",
                "M2P_INPUT_PS",
                "M2P_ORIGINAL_ALLELE",
            )
            if name in vcf.header.info
        }
        for record in vcf:
            if not record.alts or len(record.alts) != 1:
                raise ValueError(f"{path}: normalized VCF contains a non-biallelic record")
            origin = VariantOrigin(
                str(record.info.get("M2P_ORIGIN", expected_origin))
                if "M2P_ORIGIN" in optional_info
                else expected_origin
            )
            if origin is not expected_origin:
                raise ValueError(
                    f"{path}: expected {expected_origin} record, found {origin} at "
                    f"{record.contig}:{record.pos}"
                )
            call = record.samples[sample]
            genotype = tuple(call.get("GT") or ())
            if not genotype or any(allele is None for allele in genotype):
                raise ValueError(f"{path}: missing GT at {record.contig}:{record.pos}")
            variants.append(
                Variant(
                    contig=record.contig,
                    start=record.start,
                    ref=record.ref.upper(),
                    alt=record.alts[0].upper(),
                    origin=origin,
                    source_id=(
                        str(record.info.get("M2P_SOURCE_ID", record.id or "."))
                        if "M2P_SOURCE_ID" in optional_info
                        else (record.id or ".")
                    ),
                    source_sample=(
                        str(record.info.get("M2P_SOURCE_SAMPLE", sample))
                        if "M2P_SOURCE_SAMPLE" in optional_info
                        else sample
                    ),
                    genotype=genotype,
                    phased=call.phased,
                    phase_set=str(call.get("PS")) if call.get("PS") is not None else None,
                    input_gt=(
                        str(record.info.get("M2P_INPUT_GT", "")) or None
                        if "M2P_INPUT_GT" in optional_info
                        else None
                    ),
                    input_ps=(
                        str(record.info.get("M2P_INPUT_PS", "")) or None
                        if "M2P_INPUT_PS" in optional_info
                        else None
                    ),
                    original_allele=(
                        str(record.info.get("M2P_ORIGINAL_ALLELE", "")) or None
                        if "M2P_ORIGINAL_ALLELE" in optional_info
                        else None
                    ),
                )
            )
    return variants


def _alignment_samples(path: Path, reference: Path) -> set[str]:
    import pysam

    with pysam.AlignmentFile(str(path), reference_filename=str(reference)) as alignment:
        if not alignment.has_index():
            raise ValueError(f"alignment index is missing: {path}")
        return {item["SM"] for item in alignment.header.to_dict().get("RG", []) if item.get("SM")}


def _union_header(reference: Path, sample: str):
    import pysam

    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    reference_by_canonical = reference_contig_names(reference)
    with pysam.FastaFile(str(reference)) as fasta:
        lengths = dict(zip(fasta.references, fasta.lengths, strict=True))
    for reference_name in reference_by_canonical.values():
        header.contigs.add(reference_name, length=lengths[reference_name])
    header.formats.add("GT", 1, "String", "Genotype")
    header.formats.add("PS", 1, "Integer", "Phase set")
    header.info.add("M2P_ORIGIN", 1, "String", "Variant origin")
    header.info.add("M2P_SOURCE_ID", 1, "String", "Original record ID")
    header.info.add("M2P_SOURCE_SAMPLE", 1, "String", "Original sample")
    header.info.add("M2P_INPUT_GT", 1, "String", "Original genotype")
    header.info.add("M2P_INPUT_PS", 1, "String", "Original phase set")
    header.info.add("M2P_ORIGINAL_ALLELE", 1, "String", "Original allele")
    header.add_line(PHASE_INFO_HEADER)
    header.add_sample(sample)
    return header, reference_by_canonical


def _write_union(path: Path, reference: Path, sample: str, variants: list[Variant]) -> None:
    import pysam

    header, reference_by_canonical = _union_header(reference, sample)
    with pysam.VariantFile(str(path), "w", header=header) as output:
        for variant in sorted(
            variants,
            key=lambda item: (
                CONTIG_RANK.get(item.contig, len(CONTIG_RANK)),
                item.start,
                item.ref,
                item.alt,
            ),
        ):
            record = output.new_record(
                contig=reference_by_canonical[variant.contig],
                start=variant.start,
                stop=variant.end,
                alleles=(variant.ref, variant.alt),
                id=variant.source_id if variant.source_id != "." else None,
                filter="PASS",
            )
            record.info["M2P_ORIGIN"] = str(variant.origin)
            record.info["M2P_SOURCE_ID"] = variant.source_id
            record.info["M2P_SOURCE_SAMPLE"] = variant.source_sample
            if variant.input_gt is not None:
                record.info["M2P_INPUT_GT"] = variant.input_gt
            if variant.input_ps is not None:
                record.info["M2P_INPUT_PS"] = variant.input_ps
            record.info["M2P_ORIGINAL_ALLELE"] = variant.original_allele or variant.key
            record.info["M2P_PHASE_SOURCE"] = "unknown"
            record.samples[sample]["GT"] = variant.genotype
            record.samples[sample].phased = False
            output.write(record)


def _restore_phase(
    whatshap_output: Path,
    output_path: Path,
    sample: str,
    variants_by_key: dict[str, Variant],
) -> None:
    import pysam

    plain = output_path.parent / f".{output_path.name}.phased.vcf"
    try:
        with pysam.VariantFile(str(whatshap_output)) as source:
            header = source.header.copy()
            if "M2P_PHASE_SOURCE" not in header.info:
                header.add_line(PHASE_INFO_HEADER)
            with pysam.VariantFile(str(plain), "w", header=header) as target:
                for record in source:
                    key = (
                        f"{record.contig}:{record.pos}:"
                        f"{record.ref.upper()}>{record.alts[0].upper()}"
                    )
                    original = variants_by_key[key]
                    copied = record.copy()
                    copied.translate(header)
                    call = copied.samples[sample]
                    phase_set = call.get("PS")
                    if call.phased and phase_set is not None:
                        copied.info["M2P_PHASE_SOURCE"] = "whatshap"
                    elif original.input_gt and "|" in original.input_gt and original.input_ps:
                        call["GT"] = original.genotype
                        call.phased = True
                        call["PS"] = stable_phase_set(str(original.origin), original.input_ps)
                        copied.info["M2P_PHASE_SOURCE"] = "input_vcf"
                    else:
                        call["GT"] = original.genotype
                        call.phased = False
                        call["PS"] = None
                        copied.info["M2P_PHASE_SOURCE"] = "unknown"
                    target.write(copied)
        _compress_vcf(plain, output_path)
    finally:
        plain.unlink(missing_ok=True)


def phase_variants(
    somatic_vcf: str | Path,
    germline_vcf: str | Path,
    alignment: str | Path,
    reference_fasta: str | Path,
    output_vcf: str | Path,
    rejected_output: str | Path,
    verbose: bool = False,
) -> None:
    """Merge normalized inputs, phase heterozygous alleles, and retain safe fallback phase."""

    somatic_vcf = Path(somatic_vcf)
    germline_vcf = Path(germline_vcf)
    alignment = Path(alignment)
    reference = Path(reference_fasta)
    assert_distinct_outputs(
        (somatic_vcf, germline_vcf, alignment, reference),
        (output_vcf, rejected_output),
    )
    output_vcf = ensure_parent(output_vcf)
    sample = _single_sample_name(somatic_vcf)
    alignment_samples = _alignment_samples(alignment, reference)
    if sample not in alignment_samples:
        observed = ", ".join(sorted(alignment_samples)) or "none"
        raise ValueError(
            f"somatic VCF sample {sample!r} is not present in BAM/CRAM RG/SM ({observed})"
        )

    variants = _read_variants(somatic_vcf, VariantOrigin.SOMATIC)
    variants.extend(_read_variants(germline_vcf, VariantOrigin.GERMLINE))
    overlapping = find_incompatible_overlapping_variants(variants)
    rejections = [
        Rejection("phase", str(variant.origin), variant.key, "overlapping_record")
        for variant in variants
        if variant.key in overlapping
    ]
    retained = [variant for variant in variants if variant.key not in overlapping]
    if len({variant.key for variant in retained}) != len(retained):
        raise ValueError("phase inputs contain duplicate normalized alleles")

    with tempfile.TemporaryDirectory(prefix="mutation2peptide-phase-") as temporary:
        work_dir = Path(temporary)
        union = work_dir / "union.vcf"
        whatshap_output = work_dir / "whatshap.vcf"
        canonical_whatshap_output = work_dir / "whatshap.canonical.vcf"
        _write_union(union, reference, sample, retained)
        _run_checked(
            [
                shutil.which("whatshap") or "whatshap",
                "phase",
                "--reference",
                str(reference),
                "--indels",
                "--tag",
                "PS",
                "--sample",
                sample,
                "--output",
                str(whatshap_output),
                str(union),
                str(alignment),
            ],
            verbose,
        )
        reference_by_canonical = reference_contig_names(reference)
        _rename_vcf_contigs(
            whatshap_output,
            canonical_whatshap_output,
            {name: canonical for canonical, name in reference_by_canonical.items()},
            work_dir,
            "whatshap.to-canonical",
            verbose,
        )
        _restore_phase(
            canonical_whatshap_output,
            output_vcf,
            sample,
            {variant.key: variant for variant in retained},
        )
    write_rejections(rejected_output, rejections)
