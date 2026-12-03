from __future__ import annotations

import hashlib
import re
import shutil
import subprocess
import tempfile
from collections.abc import Iterable
from pathlib import Path

from .models import Interval, Rejection, Variant, VariantOrigin
from .outputs import assert_distinct_outputs, ensure_parent, write_rejections

SUPPORTED_CONTIGS = tuple([f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"])
_CONTIG_RANK = {contig: index for index, contig in enumerate(SUPPORTED_CONTIGS)}
_SYMBOLIC_RE = re.compile(r"^<.*>$|[\[\]]|^\*$")


def canonical_contig(contig: str) -> str | None:
    value = contig[3:] if contig.lower().startswith("chr") else contig
    if value.upper() in {"X", "Y"}:
        result = f"chr{value.upper()}"
    elif value.isdigit() and 1 <= int(value) <= 22:
        result = f"chr{int(value)}"
    else:
        return None
    return result


def allele_event_length(ref: str, alt: str) -> int:
    left = 0
    limit = min(len(ref), len(alt))
    while left < limit and ref[left] == alt[left]:
        left += 1

    ref_end = len(ref)
    alt_end = len(alt)
    while ref_end > left and alt_end > left and ref[ref_end - 1] == alt[alt_end - 1]:
        ref_end -= 1
        alt_end -= 1
    return max(ref_end - left, alt_end - left)


def is_symbolic_allele(allele: str | None) -> bool:
    return allele is None or bool(_SYMBOLIC_RE.search(allele))


def gt_string(genotype: tuple[int | None, ...], phased: bool) -> str:
    separator = "|" if phased else "/"
    return separator.join("." if allele is None else str(allele) for allele in genotype)


def stable_phase_set(origin: str, phase_set: str) -> int:
    digest = hashlib.sha1(f"{origin}:{phase_set}".encode()).hexdigest()
    return 1_000_000_000 + (int(digest[:8], 16) % 1_000_000_000)


def variant_sort_key(variant: Variant) -> tuple[int, int, str, str, str]:
    return (
        _CONTIG_RANK.get(variant.contig, len(_CONTIG_RANK)),
        variant.start,
        variant.ref,
        variant.alt,
        str(variant.origin),
    )


def find_overlapping_variants(variants: Iterable[Variant]) -> set[str]:
    rejected: set[str] = set()
    by_contig: dict[str, list[Variant]] = {}
    for variant in variants:
        by_contig.setdefault(variant.contig, []).append(variant)
    for records in by_contig.values():
        records.sort(key=lambda item: (item.start, item.end, item.key))
        active: list[Variant] = []
        for record in records:
            active = [item for item in active if item.end > record.start]
            for other in active:
                if record.interval.overlaps(other.interval):
                    rejected.update({record.key, other.key})
            active.append(record)
    return rejected


def _variants_are_cis_overlapping_incompatible(first: Variant, second: Variant) -> bool:
    if first.is_homozygous_alt or second.is_homozygous_alt:
        return True
    if (
        first.origin == second.origin
        and first.phased
        and second.phased
        and first.phase_set is not None
        and first.phase_set == second.phase_set
    ):
        return bool(set(first.alt_haplotypes) & set(second.alt_haplotypes))
    return False


def find_incompatible_overlapping_variants(variants: Iterable[Variant]) -> set[str]:
    rejected: set[str] = set()
    by_contig: dict[str, list[Variant]] = {}
    for variant in variants:
        by_contig.setdefault(variant.contig, []).append(variant)
    for records in by_contig.values():
        records.sort(key=lambda item: (item.start, item.end, item.key))
        active: list[Variant] = []
        for record in records:
            active = [item for item in active if item.end > record.start]
            for other in active:
                if record.interval.overlaps(
                    other.interval
                ) and _variants_are_cis_overlapping_incompatible(record, other):
                    rejected.update({record.key, other.key})
            active.append(record)
    return rejected


def sha256_file(path: str | Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def interval_contains(intervals: Iterable[Interval], start: int, end: int) -> bool:
    return any(interval.start <= start and end <= interval.end for interval in intervals)


def reference_contig_names(reference: str | Path) -> dict[str, str]:
    import pysam

    result: dict[str, str] = {}
    with pysam.FastaFile(str(reference)) as fasta:
        for name in fasta.references:
            canonical = canonical_contig(name)
            if canonical is None:
                continue
            if canonical in result:
                raise ValueError(f"FASTA contains duplicate aliases for {canonical}")
            result[canonical] = name
    return result


M2P_INFO_HEADERS = (
    '##INFO=<ID=M2P_ORIGIN,Number=1,Type=String,Description="Variant origin">',
    '##INFO=<ID=M2P_SOURCE_ID,Number=1,Type=String,Description="Original record ID">',
    '##INFO=<ID=M2P_SOURCE_SAMPLE,Number=1,Type=String,Description="Original sample">',
    '##INFO=<ID=M2P_INPUT_GT,Number=1,Type=String,Description="Original genotype">',
    '##INFO=<ID=M2P_INPUT_PS,Number=1,Type=String,Description="Original phase set">',
    '##INFO=<ID=M2P_ORIGINAL_ALLELE,Number=1,Type=String,Description="Original allele">',
)


def _record_label(record) -> str:
    alts = ",".join(record.alts or ())
    return f"{record.contig}:{record.pos}:{record.ref}>{alts}"


def _prepare_vcf(
    input_path: Path,
    output_path: Path,
    origin: VariantOrigin,
    rejections: list[Rejection],
) -> tuple[str, dict[str, str]]:
    import pysam

    with pysam.VariantFile(str(input_path)) as source:
        samples = list(source.header.samples)
        if len(samples) != 1:
            raise ValueError(f"{input_path}: expected one sample, found {len(samples)}")
        sample = samples[0]
        header = source.header.copy()
        for line in M2P_INFO_HEADERS:
            key = line.split("ID=", 1)[1].split(",", 1)[0]
            if key not in header.info:
                header.add_line(line)

        rename_map: dict[str, str] = {}
        with pysam.VariantFile(str(output_path), "w", header=header) as target:
            for record in source:
                label = _record_label(record)
                canonical = canonical_contig(record.contig)
                if canonical is None:
                    rejections.append(
                        Rejection("normalize", str(origin), label, "unsupported_contig")
                    )
                    continue
                rename_map[record.contig] = canonical
                if list(record.filter.keys()) != ["PASS"]:
                    rejections.append(Rejection("normalize", str(origin), label, "non_pass"))
                    continue
                genotype = record.samples[sample].get("GT")
                if not genotype or any(allele is None for allele in genotype):
                    rejections.append(Rejection("normalize", str(origin), label, "missing_gt"))
                    continue
                if any(is_symbolic_allele(allele) for allele in record.alts or ()):
                    rejections.append(Rejection("normalize", str(origin), label, "symbolic_allele"))
                    continue

                copied = record.copy()
                copied.translate(header)
                copied.info["M2P_ORIGIN"] = str(origin)
                copied.info["M2P_SOURCE_ID"] = record.id or label
                copied.info["M2P_SOURCE_SAMPLE"] = sample
                copied.info["M2P_INPUT_GT"] = gt_string(
                    tuple(genotype), record.samples[sample].phased
                )
                phase_set = record.samples[sample].get("PS")
                if phase_set is not None:
                    copied.info["M2P_INPUT_PS"] = str(phase_set)
                copied.info["M2P_ORIGINAL_ALLELE"] = label
                target.write(copied)
    return sample, rename_map


def _run_checked(command: list[str], verbose: bool = False) -> None:
    if verbose:
        print("+", " ".join(command))
    if shutil.which(command[0]) is None and not Path(command[0]).is_file():
        raise RuntimeError(f"command not found: {command[0]}")
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        message = (result.stderr or result.stdout).strip()
        raise RuntimeError(f"command failed ({result.returncode}): {' '.join(command)}\n{message}")


def _rename_vcf_contigs(
    source: Path,
    target: Path,
    mapping: dict[str, str],
    work_dir: Path,
    label: str,
    verbose: bool,
) -> None:
    changes = {old: new for old, new in mapping.items() if old != new}
    if not changes:
        if source.suffix == ".gz" and target.suffix != ".gz":
            _run_checked(
                [
                    shutil.which("bcftools") or "bcftools",
                    "view",
                    "-Ov",
                    "-o",
                    str(target),
                    str(source),
                ],
                verbose,
            )
            return
        shutil.copyfile(source, target)
        return
    rename_file = work_dir / f"{label}.rename.tsv"
    rename_file.write_text("".join(f"{old}\t{new}\n" for old, new in sorted(changes.items())))
    _run_checked(
        [
            shutil.which("bcftools") or "bcftools",
            "annotate",
            "--rename-chrs",
            str(rename_file),
            "-Ov",
            "-o",
            str(target),
            str(source),
        ],
        verbose,
    )


def _normalize_one(
    input_path: Path,
    origin: VariantOrigin,
    reference: Path,
    work_dir: Path,
    rejections: list[Rejection],
    verbose: bool,
) -> Path:
    prepared = work_dir / f"{origin}.prepared.vcf"
    reference_named = work_dir / f"{origin}.reference-named.vcf"
    normalized_reference_named = work_dir / f"{origin}.normalized-reference-named.vcf"
    normalized = work_dir / f"{origin}.normalized.vcf"
    _, canonical_by_input = _prepare_vcf(input_path, prepared, origin, rejections)
    reference_by_canonical = reference_contig_names(reference)
    missing = set(canonical_by_input.values()) - set(reference_by_canonical)
    if missing:
        raise ValueError(f"reference FASTA is missing contigs: {', '.join(sorted(missing))}")
    _rename_vcf_contigs(
        prepared,
        reference_named,
        {
            input_name: reference_by_canonical[canonical]
            for input_name, canonical in canonical_by_input.items()
        },
        work_dir,
        f"{origin}.to-reference",
        verbose,
    )
    _run_checked(
        [
            shutil.which("bcftools") or "bcftools",
            "norm",
            "-f",
            str(reference),
            "-c",
            "e",
            "-m",
            "-any",
            "-Ov",
            "-o",
            str(normalized_reference_named),
            str(reference_named),
        ],
        verbose,
    )
    _rename_vcf_contigs(
        normalized_reference_named,
        normalized,
        {name: canonical for canonical, name in reference_by_canonical.items()},
        work_dir,
        f"{origin}.to-canonical",
        verbose,
    )
    return normalized


def _scan_normalized(path: Path, origin: VariantOrigin, rejections: list[Rejection]):
    import pysam

    valid_keys: set[str] = set()
    duplicate_ids: dict[str, list[str]] = {}
    invalid_keys: set[str] = set()
    with pysam.VariantFile(str(path)) as vcf:
        samples = list(vcf.header.samples)
        if len(samples) != 1:
            raise ValueError(f"{path}: expected one sample, found {len(samples)}")
        sample = samples[0]
        for record in vcf:
            if not record.alts or len(record.alts) != 1:
                label = _record_label(record)
                rejections.append(
                    Rejection("normalize", str(origin), label, "not_biallelic_after_normalization")
                )
                continue
            ref = record.ref.upper()
            alt = record.alts[0].upper()
            key = f"{record.contig}:{record.pos}:{ref}>{alt}"
            genotype = tuple(record.samples[sample].get("GT") or ())
            if not genotype or any(allele not in {0, 1} for allele in genotype):
                invalid_keys.add(key)
                rejections.append(Rejection("normalize", str(origin), key, "invalid_biallelic_gt"))
                continue
            if 1 not in genotype:
                invalid_keys.add(key)
                rejections.append(Rejection("normalize", str(origin), key, "genotype_no_alt"))
                continue
            if allele_event_length(ref, alt) >= 50:
                invalid_keys.add(key)
                rejections.append(
                    Rejection("normalize", str(origin), key, "unsupported_size", ">=50 bp")
                )
                continue
            source_id = str(record.info.get("M2P_SOURCE_ID", record.id or key))
            duplicate_ids.setdefault(key, []).append(source_id)
            valid_keys.add(key)
    return valid_keys - invalid_keys, duplicate_ids


def _overlapping_normalized_keys(
    paths_with_origins: Iterable[tuple[Path, VariantOrigin]],
    allowed_keys: set[str] | None = None,
) -> set[str]:
    import pysam

    records: dict[str, Variant] = {}
    for path, origin in paths_with_origins:
        with pysam.VariantFile(str(path)) as vcf:
            samples = list(vcf.header.samples)
            if not samples:
                continue
            sample = samples[0]
            for record in vcf:
                if not record.alts or len(record.alts) != 1:
                    continue
                ref = record.ref.upper()
                alt = record.alts[0].upper()
                key = f"{record.contig}:{record.pos}:{ref}>{alt}"
                if allowed_keys is not None and key not in allowed_keys:
                    continue
                call = record.samples[sample]
                genotype = tuple(call.get("GT") or ())
                if not genotype or any(allele is None for allele in genotype):
                    continue
                ps = call.get("PS")
                records.setdefault(
                    key,
                    Variant(
                        contig=record.contig,
                        start=record.start,
                        ref=ref,
                        alt=alt,
                        origin=origin,
                        source_id=str(record.id or "."),
                        source_sample=sample,
                        genotype=tuple(int(allele) for allele in genotype),
                        phased=call.phased,
                        phase_set=str(ps) if ps is not None else None,
                    ),
                )
    return find_incompatible_overlapping_variants(records.values())


def _compress_vcf(source: Path, target: Path) -> None:
    import pysam

    ensure_parent(target)
    temporary = target.parent / f".{target.name}.tmp.gz"
    temporary_index = Path(f"{temporary}.tbi")
    target_index = Path(f"{target}.tbi")
    try:
        pysam.tabix_compress(str(source), str(temporary), force=True)
        pysam.tabix_index(str(temporary), preset="vcf", force=True)
        temporary.replace(target)
        temporary_index.replace(target_index)
    finally:
        temporary.unlink(missing_ok=True)
        temporary_index.unlink(missing_ok=True)


def _write_selected_normalized(
    source: Path,
    target: Path,
    allowed_keys: set[str],
    duplicate_ids: dict[str, list[str]],
) -> None:
    import pysam

    plain = target.parent / f".{target.name}.selected.vcf"
    try:
        with pysam.VariantFile(str(source)) as input_vcf:
            with pysam.VariantFile(str(plain), "w", header=input_vcf.header) as output_vcf:
                written: set[str] = set()
                for record in input_vcf:
                    if not record.alts or len(record.alts) != 1:
                        continue
                    ref = record.ref.upper()
                    alt = record.alts[0].upper()
                    key = f"{record.contig}:{record.pos}:{ref}>{alt}"
                    if key not in allowed_keys or key in written:
                        continue
                    copied = record.copy()
                    if copied.ref != ref or copied.alts[0] != alt:
                        copied.alleles = (ref, alt)
                    copied.info["M2P_SOURCE_ID"] = "|".join(sorted(set(duplicate_ids[key])))
                    output_vcf.write(copied)
                    written.add(key)
        _compress_vcf(plain, target)
    finally:
        plain.unlink(missing_ok=True)


def normalize_pair(
    somatic_vcf: str | Path,
    germline_vcf: str | Path,
    reference_fasta: str | Path,
    somatic_output: str | Path,
    germline_output: str | Path,
    rejected_output: str | Path,
    verbose: bool = False,
) -> None:
    assert_distinct_outputs(
        (somatic_vcf, germline_vcf, reference_fasta),
        (somatic_output, germline_output, rejected_output),
    )
    somatic_output = ensure_parent(somatic_output)
    germline_output = ensure_parent(germline_output)
    rejections: list[Rejection] = []
    with tempfile.TemporaryDirectory(prefix="mutation2peptide-normalize-") as temporary:
        work_dir = Path(temporary)
        somatic_normalized = _normalize_one(
            Path(somatic_vcf),
            VariantOrigin.SOMATIC,
            Path(reference_fasta),
            work_dir,
            rejections,
            verbose,
        )
        germline_normalized = _normalize_one(
            Path(germline_vcf),
            VariantOrigin.GERMLINE,
            Path(reference_fasta),
            work_dir,
            rejections,
            verbose,
        )
        somatic_keys, somatic_ids = _scan_normalized(
            somatic_normalized, VariantOrigin.SOMATIC, rejections
        )
        germline_keys, germline_ids = _scan_normalized(
            germline_normalized, VariantOrigin.GERMLINE, rejections
        )
        conflicts = somatic_keys.intersection(germline_keys)
        for key in sorted(conflicts):
            for origin in VariantOrigin:
                rejections.append(
                    Rejection("normalize", str(origin), key, "classification_conflict")
                )
        overlapping = _overlapping_normalized_keys(
            (
                (somatic_normalized, VariantOrigin.SOMATIC),
                (germline_normalized, VariantOrigin.GERMLINE),
            ),
            allowed_keys=(somatic_keys | germline_keys) - conflicts,
        )
        for key in sorted(overlapping):
            if key in somatic_keys:
                rejections.append(Rejection("normalize", "somatic", key, "overlapping_record"))
            if key in germline_keys:
                rejections.append(Rejection("normalize", "germline", key, "overlapping_record"))
        _write_selected_normalized(
            somatic_normalized,
            somatic_output,
            somatic_keys - conflicts - overlapping,
            somatic_ids,
        )
        _write_selected_normalized(
            germline_normalized,
            germline_output,
            germline_keys - conflicts - overlapping,
            germline_ids,
        )
    write_rejections(rejected_output, rejections)
