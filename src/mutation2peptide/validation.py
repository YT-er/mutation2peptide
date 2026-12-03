from __future__ import annotations

import gzip
import re
import shutil
import subprocess
from dataclasses import asdict, dataclass
from pathlib import Path

from .outputs import write_json
from .variants import SUPPORTED_CONTIGS, canonical_contig

GRCH38_LENGTHS = {
    "chr1": 248_956_422,
    "chr2": 242_193_529,
    "chr3": 198_295_559,
    "chr4": 190_214_555,
    "chr5": 181_538_259,
    "chr6": 170_805_979,
    "chr7": 159_345_973,
    "chr8": 145_138_636,
    "chr9": 138_394_717,
    "chr10": 133_797_422,
    "chr11": 135_086_622,
    "chr12": 133_275_309,
    "chr13": 114_364_328,
    "chr14": 107_043_718,
    "chr15": 101_991_189,
    "chr16": 90_338_345,
    "chr17": 83_257_441,
    "chr18": 80_373_285,
    "chr19": 58_617_616,
    "chr20": 64_444_167,
    "chr21": 46_709_983,
    "chr22": 50_818_468,
    "chrX": 156_040_895,
    "chrY": 57_227_415,
}


@dataclass(frozen=True)
class ValidationIssue:
    level: str
    component: str
    message: str


def _open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def validate_vcf(path: str | Path, label: str) -> list[ValidationIssue]:
    import pysam

    issues: list[ValidationIssue] = []
    path = Path(path)
    if not path.is_file():
        return [ValidationIssue("error", label, f"VCF not found: {path}")]
    try:
        with pysam.VariantFile(str(path)) as vcf:
            samples = list(vcf.header.samples)
            if len(samples) != 1:
                issues.append(
                    ValidationIssue(
                        "error", label, f"expected exactly one sample, found {len(samples)}"
                    )
                )
            if "GT" not in vcf.header.formats:
                issues.append(ValidationIssue("error", label, "FORMAT/GT is not declared"))
    except (OSError, ValueError) as exc:
        issues.append(ValidationIssue("error", label, f"cannot read VCF: {exc}"))
    return issues


def validate_reference(path: str | Path) -> list[ValidationIssue]:
    import pysam

    issues: list[ValidationIssue] = []
    path = Path(path)
    if not path.is_file():
        return [ValidationIssue("error", "reference", f"FASTA not found: {path}")]
    fai = Path(f"{path}.fai")
    if not fai.is_file():
        issues.append(ValidationIssue("error", "reference", f"FASTA index not found: {fai}"))
        return issues
    try:
        with pysam.FastaFile(str(path)) as fasta:
            observed: dict[str, int] = {}
            for name, length in zip(fasta.references, fasta.lengths, strict=True):
                canonical = canonical_contig(name)
                if canonical:
                    if canonical in observed:
                        issues.append(
                            ValidationIssue(
                                "error", "reference", f"duplicate canonical contig: {canonical}"
                            )
                        )
                    observed[canonical] = length
            for contig in SUPPORTED_CONTIGS:
                if contig not in observed:
                    issues.append(
                        ValidationIssue("error", "reference", f"missing required contig: {contig}")
                    )
                elif observed[contig] != GRCH38_LENGTHS[contig]:
                    issues.append(
                        ValidationIssue(
                            "error",
                            "reference",
                            f"{contig} length {observed[contig]} != "
                            f"GRCh38 {GRCH38_LENGTHS[contig]}",
                        )
                    )
    except (OSError, ValueError) as exc:
        issues.append(ValidationIssue("error", "reference", f"cannot read FASTA: {exc}"))
    return issues


def validate_gtf(path: str | Path) -> list[ValidationIssue]:
    issues: list[ValidationIssue] = []
    path = Path(path)
    if not path.is_file():
        return [ValidationIssue("error", "annotation", f"GTF not found: {path}")]
    header_lines: list[str] = []
    try:
        with _open_text(path) as handle:
            for _ in range(200):
                line = handle.readline()
                if not line or not line.startswith("#"):
                    break
                header_lines.append(line)
    except OSError as exc:
        return [ValidationIssue("error", "annotation", f"cannot read GTF: {exc}")]

    header = "".join(header_lines)
    release_in_name = bool(re.search(r"(?:^|[._-])v?50(?:[._-]|$)", path.name, re.I))
    release_in_header = bool(re.search(r"(?:GENCODE|genebuild)[^\n]*\b50\b", header, re.I))
    if not (release_in_name or release_in_header):
        issues.append(
            ValidationIssue(
                "error", "annotation", "GENCODE release 50 cannot be confirmed from name/header"
            )
        )
    if "GRCh38" not in header and "GRCh38" not in path.name:
        issues.append(
            ValidationIssue(
                "warning", "annotation", "GRCh38 cannot be confirmed from GTF name/header"
            )
        )
    return issues


def validate_alignment(path: str | Path, reference: str | Path) -> list[ValidationIssue]:
    import pysam

    issues: list[ValidationIssue] = []
    path = Path(path)
    if not path.is_file():
        return [ValidationIssue("error", "alignment", f"alignment not found: {path}")]
    try:
        with pysam.AlignmentFile(str(path), reference_filename=str(reference)) as alignment:
            if not alignment.has_index():
                issues.append(ValidationIssue("error", "alignment", "BAM/CRAM index is missing"))
            samples = {
                read_group.get("SM")
                for read_group in alignment.header.to_dict().get("RG", [])
                if read_group.get("SM")
            }
            if not samples:
                issues.append(
                    ValidationIssue("error", "alignment", "no RG/SM sample found in header")
                )
    except (OSError, ValueError) as exc:
        issues.append(ValidationIssue("error", "alignment", f"cannot read alignment: {exc}"))
    return issues


def command_version(command: str, args: list[str]) -> tuple[str | None, str | None]:
    executable = shutil.which(command)
    if not executable:
        return None, f"command not found: {command}"
    result = subprocess.run([executable, *args], capture_output=True, text=True, check=False)
    output = (result.stdout or result.stderr).strip()
    if result.returncode != 0:
        return None, f"{command} version check failed: {output}"
    return output.splitlines()[0] if output else "unknown", None


def has_vep_release_dir(
    cache_dir: Path, release: str = "116", max_depth: int = 3
) -> bool:
    if not cache_dir.is_dir():
        return False
    pattern = re.compile(rf"(?<!\d){re.escape(release)}(?!\d)")
    stack: list[tuple[Path, int]] = [(cache_dir, 0)]
    while stack:
        current, depth = stack.pop()
        if depth > 0 and pattern.search(current.name):
            return True
        if depth >= max_depth:
            continue
        try:
            entries = list(current.iterdir())
        except OSError:
            continue
        for entry in entries:
            if entry.is_dir() and not entry.is_symlink():
                stack.append((entry, depth + 1))
    return False


def validate_external_tools(vep_cache: str | Path) -> tuple[dict[str, str], list[ValidationIssue]]:
    versions: dict[str, str] = {}
    issues: list[ValidationIssue] = []
    commands = (
        ("bcftools", ["--version"]),
        ("whatshap", ["--version"]),
        ("vep", ["--version"]),
    )
    for name, args in commands:
        version, error = command_version(name, args)
        if error:
            issues.append(ValidationIssue("error", name, error))
        else:
            versions[name] = version or "unknown"

    vep_version = versions.get("vep", "")
    if vep_version and not re.search(r"\b116\b", vep_version):
        issues.append(ValidationIssue("error", "vep", f"VEP 116 required, found: {vep_version}"))

    cache = Path(vep_cache)
    if not cache.is_dir():
        issues.append(ValidationIssue("error", "vep_cache", f"cache directory not found: {cache}"))
    elif not has_vep_release_dir(cache):
        issues.append(ValidationIssue("error", "vep_cache", "VEP cache release 116 was not found"))
    return versions, issues


def write_validation_report(
    output: str | Path, issues: list[ValidationIssue], versions: dict[str, str]
) -> None:
    payload = {
        "valid": not any(issue.level == "error" for issue in issues),
        "versions": versions,
        "issues": [asdict(issue) for issue in issues],
    }
    write_json(output, payload)
