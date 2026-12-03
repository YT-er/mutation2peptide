from __future__ import annotations

import re
import shutil
import tempfile
from dataclasses import replace
from pathlib import Path

from .models import Variant, VariantOrigin
from .outputs import assert_distinct_outputs, ensure_parent
from .validation import command_version, has_vep_release_dir
from .variants import (
    _compress_vcf,
    _rename_vcf_contigs,
    _run_checked,
    reference_contig_names,
    sha256_file,
)


def _check_vep(cache_dir: Path) -> None:
    version, error = command_version("vep", ["--version"])
    if error:
        raise RuntimeError(error)
    if not re.search(r"\b116\b", version or ""):
        raise RuntimeError(f"VEP 116 is required, found: {version}")
    if not cache_dir.is_dir():
        raise ValueError(f"VEP cache directory not found: {cache_dir}")
    if not has_vep_release_dir(cache_dir):
        raise ValueError(f"VEP cache release 116 was not found below: {cache_dir}")


def _add_header_meta(source: Path, target: Path, key: str, value: str) -> None:
    import pysam

    with pysam.VariantFile(str(source)) as reader:
        header = reader.header.copy()
        if not any(record.key == key for record in header.records):
            header.add_meta(key, value=value)
        with pysam.VariantFile(str(target), "w", header=header) as writer:
            for record in reader:
                copied = record.copy()
                copied.translate(header)
                writer.write(copied)


def annotate_variants(
    input_vcf: str | Path,
    reference_fasta: str | Path,
    cache_dir: str | Path,
    output_vcf: str | Path,
    verbose: bool = False,
) -> None:
    """Run VEP 116 in offline mode without transcript picking."""

    input_vcf = Path(input_vcf)
    reference_fasta = Path(reference_fasta)
    cache_dir = Path(cache_dir)
    assert_distinct_outputs((input_vcf, reference_fasta), (output_vcf,))
    output_vcf = ensure_parent(output_vcf)
    _check_vep(cache_dir)
    input_sha256 = sha256_file(input_vcf)
    with tempfile.TemporaryDirectory(prefix="mutation2peptide-annotate-") as temporary:
        work_dir = Path(temporary)
        reference_named_input = work_dir / "reference-named.vcf"
        reference_named_output = work_dir / "annotated-reference-named.vcf"
        plain = work_dir / "annotated.vcf"
        stamped = work_dir / "annotated.stamped.vcf"
        reference_by_canonical = reference_contig_names(reference_fasta)
        _rename_vcf_contigs(
            input_vcf,
            reference_named_input,
            reference_by_canonical,
            work_dir,
            "input.to-reference",
            verbose,
        )
        _run_checked(
            [
                shutil.which("vep") or "vep",
                "--input_file",
                str(reference_named_input),
                "--output_file",
                str(reference_named_output),
                "--vcf",
                "--offline",
                "--cache",
                "--dir_cache",
                str(cache_dir),
                "--assembly",
                "GRCh38",
                "--species",
                "homo_sapiens",
                "--fasta",
                str(reference_fasta),
                "--transcript_version",
                "--canonical",
                "--mane",
                "--appris",
                "--tsl",
                "--numbers",
                "--symbol",
                "--check_ref",
                "--force_overwrite",
                "--no_stats",
            ],
            verbose,
        )
        _rename_vcf_contigs(
            reference_named_output,
            plain,
            {name: canonical for canonical, name in reference_by_canonical.items()},
            work_dir,
            "output.to-canonical",
            verbose,
        )
        _add_header_meta(plain, stamped, "M2P_PHASED_VCF_SHA256", input_sha256)
        _compress_vcf(stamped, output_vcf)


def _csq_fields(vcf) -> list[str]:
    if "CSQ" not in vcf.header.info:
        raise ValueError("annotated VCF does not declare INFO/CSQ")
    description = vcf.header.info["CSQ"].description or ""
    match = re.search(r"Format:\s*([^\"]+)", description)
    if not match:
        raise ValueError("cannot determine VEP CSQ field order")
    return [field.strip() for field in match.group(1).rstrip("> ").split("|")]


def read_annotated_variants(
    path: str | Path,
) -> tuple[dict[str, list[Variant]], list[Variant], str, dict[str, set[str]]]:
    """Read VEP transcript consequences while retaining the phased logical sample."""

    import pysam

    by_transcript: dict[str, list[Variant]] = {}
    transcript_labels: dict[str, set[str]] = {}
    all_variants: list[Variant] = []
    with pysam.VariantFile(str(path)) as vcf:
        samples = list(vcf.header.samples)
        if len(samples) != 1:
            raise ValueError(f"{path}: expected exactly one sample, found {len(samples)}")
        sample = samples[0]
        fields = _csq_fields(vcf)
        optional_info = {
            name
            for name in (
                "M2P_SOURCE_ID",
                "M2P_SOURCE_SAMPLE",
                "M2P_INPUT_GT",
                "M2P_INPUT_PS",
                "M2P_ORIGINAL_ALLELE",
                "M2P_PHASE_SOURCE",
            )
            if name in vcf.header.info
        }
        required = {"Consequence", "Feature", "Feature_type"}
        if not required.issubset(fields):
            missing = ", ".join(sorted(required - set(fields)))
            raise ValueError(f"INFO/CSQ is missing required fields: {missing}")
        for record in vcf:
            if not record.alts or len(record.alts) != 1:
                raise ValueError("build input must contain biallelic records")
            call = record.samples[sample]
            genotype = tuple(call.get("GT") or ())
            if not genotype or any(allele is None for allele in genotype):
                raise ValueError(f"missing GT at {record.contig}:{record.pos}")
            try:
                origin = VariantOrigin(str(record.info["M2P_ORIGIN"]))
            except (KeyError, ValueError) as exc:
                raise ValueError(
                    f"missing or invalid M2P_ORIGIN at {record.contig}:{record.pos}"
                ) from exc
            base = Variant(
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
                phase_source=(
                    str(record.info.get("M2P_PHASE_SOURCE", "")) or None
                    if "M2P_PHASE_SOURCE" in optional_info
                    else None
                ),
            )
            transcript_consequences: dict[str, set[str]] = {}
            for raw_annotation in record.info.get("CSQ", ()):
                values = str(raw_annotation).split("|")
                annotation = dict(zip(fields, values, strict=False))
                if annotation.get("Feature_type") != "Transcript":
                    continue
                transcript_id = annotation.get("Feature", "")
                if not transcript_id:
                    continue
                transcript_consequences.setdefault(transcript_id, set()).update(
                    item for item in annotation.get("Consequence", "").split("&") if item
                )
                labels = transcript_labels.setdefault(transcript_id, set())
                if annotation.get("CANONICAL") == "YES":
                    labels.add("canonical")
                if annotation.get("MANE_SELECT"):
                    labels.add(f"MANE_Select:{annotation['MANE_SELECT']}")
                if annotation.get("MANE_PLUS_CLINICAL"):
                    labels.add(f"MANE_Plus_Clinical:{annotation['MANE_PLUS_CLINICAL']}")
                if annotation.get("APPRIS"):
                    labels.add(annotation["APPRIS"])
            all_consequences = sorted(
                consequence for values in transcript_consequences.values() for consequence in values
            )
            all_variants.append(replace(base, consequences=tuple(dict.fromkeys(all_consequences))))
            for transcript_id, consequences in transcript_consequences.items():
                by_transcript.setdefault(transcript_id, []).append(
                    replace(base, consequences=tuple(sorted(consequences)))
                )
    return by_transcript, all_variants, sample, transcript_labels


def vep_header_version(path: str | Path) -> str | None:
    import pysam

    with pysam.VariantFile(str(path)) as vcf:
        for line in str(vcf.header).splitlines():
            match = re.match(r'^##VEP="?([^"\s]+)', line)
            if match:
                return match.group(1)
    return None


def phased_vcf_header_sha256(path: str | Path) -> str | None:
    import pysam

    with pysam.VariantFile(str(path)) as vcf:
        for line in str(vcf.header).splitlines():
            match = re.match(r'^##M2P_PHASED_VCF_SHA256="?([0-9a-fA-F]{64})"?$', line.strip())
            if match:
                return match.group(1).lower()
    return None
