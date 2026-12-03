from __future__ import annotations

import platform
from pathlib import Path

import click

from . import __version__
from .annotation import annotate_variants
from .haplotypes import (
    DEFAULT_MAX_HAPLOTYPE_COMBINATIONS,
    DEFAULT_MAX_UNKNOWN_VARIANTS,
)
from .outputs import assert_distinct_outputs
from .peptides import build_results, parse_peptide_lengths
from .phase_evidence import generate_phase_evidence
from .phase_resolution import resolve_phase
from .phasing import phase_variants
from .validation import (
    validate_alignment,
    validate_external_tools,
    validate_gtf,
    validate_reference,
    validate_vcf,
    write_validation_report,
)
from .variants import normalize_pair

FILE = click.Path(exists=True, dir_okay=False, path_type=Path)
DIRECTORY = click.Path(exists=True, file_okay=False, path_type=Path)
OUTPUT = click.Path(dir_okay=False, path_type=Path)


def _fail(exc: Exception) -> click.ClickException:
    return click.ClickException(str(exc))


@click.group()
@click.version_option(__version__)
@click.option("--verbose", is_flag=True, help="输出外部命令和调试信息。")
@click.pass_context
def main(context: click.Context, verbose: bool) -> None:
    """从 phased somatic/germline 小变异构建个体化突变蛋白和肽。"""

    context.ensure_object(dict)
    context.obj["verbose"] = verbose


@main.command("validate")
@click.option("--somatic-vcf", required=True, type=FILE)
@click.option("--germline-vcf", required=True, type=FILE)
@click.option("--alignment", required=True, type=FILE, help="肿瘤 BAM 或 CRAM。")
@click.option("--reference-fasta", required=True, type=FILE)
@click.option("--gtf", required=True, type=FILE)
@click.option("--vep-cache", required=True, type=DIRECTORY)
@click.option("--output", required=True, type=OUTPUT, help="验证报告 JSON。")
def validate_command(
    somatic_vcf: Path,
    germline_vcf: Path,
    alignment: Path,
    reference_fasta: Path,
    gtf: Path,
    vep_cache: Path,
    output: Path,
) -> None:
    """验证文件、参考版本、索引和外部工具。"""

    try:
        assert_distinct_outputs(
            (somatic_vcf, germline_vcf, alignment, reference_fasta, gtf), (output,)
        )
    except ValueError as exc:
        raise _fail(exc) from exc
    issues = []
    issues.extend(validate_vcf(somatic_vcf, "somatic_vcf"))
    issues.extend(validate_vcf(germline_vcf, "germline_vcf"))
    issues.extend(validate_reference(reference_fasta))
    issues.extend(validate_gtf(gtf))
    issues.extend(validate_alignment(alignment, reference_fasta))
    versions, tool_issues = validate_external_tools(vep_cache)
    issues.extend(tool_issues)
    write_validation_report(output, issues, versions)
    errors = [issue for issue in issues if issue.level == "error"]
    if errors:
        raise click.ClickException(f"验证失败，共 {len(errors)} 个错误；详情见 {output}")
    click.echo(f"验证通过：{output}")


@main.command("normalize")
@click.option("--somatic-vcf", required=True, type=FILE)
@click.option("--germline-vcf", required=True, type=FILE)
@click.option("--reference-fasta", required=True, type=FILE)
@click.option("--somatic-output", required=True, type=OUTPUT)
@click.option("--germline-output", required=True, type=OUTPUT)
@click.option("--rejected-output", required=True, type=OUTPUT)
@click.pass_context
def normalize_command(
    context: click.Context,
    somatic_vcf: Path,
    germline_vcf: Path,
    reference_fasta: Path,
    somatic_output: Path,
    germline_output: Path,
    rejected_output: Path,
) -> None:
    """过滤并规范化两个单样本 VCF。"""

    try:
        normalize_pair(
            somatic_vcf,
            germline_vcf,
            reference_fasta,
            somatic_output,
            germline_output,
            rejected_output,
            context.obj["verbose"],
        )
    except (OSError, ValueError, RuntimeError) as exc:
        raise _fail(exc) from exc
    click.echo(f"规范化完成：{somatic_output}, {germline_output}")


@main.command("phase")
@click.option("--somatic-vcf", required=True, type=FILE)
@click.option("--germline-vcf", required=True, type=FILE)
@click.option("--alignment", required=True, type=FILE)
@click.option("--reference-fasta", required=True, type=FILE)
@click.option("--output-vcf", required=True, type=OUTPUT)
@click.option("--rejected-output", required=True, type=OUTPUT)
@click.pass_context
def phase_command(
    context: click.Context,
    somatic_vcf: Path,
    germline_vcf: Path,
    alignment: Path,
    reference_fasta: Path,
    output_vcf: Path,
    rejected_output: Path,
) -> None:
    """合并两个规范化 VCF 并使用 WhatsHap 进行 read-backed phasing。"""

    try:
        phase_variants(
            somatic_vcf,
            germline_vcf,
            alignment,
            reference_fasta,
            output_vcf,
            rejected_output,
            context.obj["verbose"],
        )
    except (OSError, ValueError, RuntimeError) as exc:
        raise _fail(exc) from exc
    click.echo(f"相位分析完成：{output_vcf}")


@main.command("phase-evidence")
@click.option("--phased-vcf", required=True, type=FILE)
@click.option("--alignment", required=True, type=FILE, help="肿瘤 BAM 或 CRAM。")
@click.option("--reference-fasta", required=True, type=FILE)
@click.option(
    "--output-dir", required=True, type=click.Path(file_okay=False, path_type=Path)
)
@click.option("--min-mapq", default=20, show_default=True, type=click.IntRange(min=0))
@click.option(
    "--min-base-quality", default=20, show_default=True, type=click.IntRange(min=0)
)
@click.option(
    "--min-informative-fragments",
    default=3,
    show_default=True,
    type=click.IntRange(min=1),
)
@click.option(
    "--min-dominant-fraction",
    default=0.8,
    show_default=True,
    type=click.FloatRange(min=0.0, max=1.0, min_open=True),
)
@click.option("--include-duplicates", is_flag=True, help="纳入 duplicate reads。")
@click.pass_context
def phase_evidence_command(
    context: click.Context,
    phased_vcf: Path,
    alignment: Path,
    reference_fasta: Path,
    output_dir: Path,
    min_mapq: int,
    min_base_quality: int,
    min_informative_fragments: int,
    min_dominant_fraction: float,
    include_duplicates: bool,
) -> None:
    """独立报告 read-backed 相位证据，不修改 VCF 的 GT/PS。"""

    try:
        run = generate_phase_evidence(
            phased_vcf,
            alignment,
            reference_fasta,
            output_dir,
            min_mapq,
            min_base_quality,
            min_informative_fragments,
            min_dominant_fraction,
            include_duplicates,
            context.obj["verbose"],
        )
    except (OSError, ValueError, RuntimeError) as exc:
        raise _fail(exc) from exc
    statistics = run["statistics"]
    click.echo(
        f"相位证据完成：{statistics['pairs']} 个变异对，"
        f"{statistics['fragments_emitted']} 个片段；结果位于 {output_dir}"
    )


@main.command("resolve-phase")
@click.option("--phased-vcf", required=True, type=FILE)
@click.option("--phase-evidence", required=True, type=FILE)
@click.option("--output", required=True, type=OUTPUT)
def resolve_phase_command(
    phased_vcf: Path,
    phase_evidence: Path,
    output: Path,
) -> None:
    """合并 VCF 与 DNA fragment 证据，输出独立相位决策文件。"""

    try:
        result = resolve_phase(phased_vcf, phase_evidence, output)
    except (OSError, ValueError, RuntimeError) as exc:
        raise _fail(exc) from exc
    click.echo(f"相位决策完成：{result['pairs']} 个变异对；结果位于 {output}")


@main.command("annotate")
@click.option("--input-vcf", required=True, type=FILE)
@click.option("--reference-fasta", required=True, type=FILE)
@click.option("--vep-cache", required=True, type=DIRECTORY)
@click.option("--output-vcf", required=True, type=OUTPUT)
@click.pass_context
def annotate_command(
    context: click.Context,
    input_vcf: Path,
    reference_fasta: Path,
    vep_cache: Path,
    output_vcf: Path,
) -> None:
    """使用 VEP 116 offline cache 注释全部转录本。"""

    try:
        annotate_variants(
            input_vcf,
            reference_fasta,
            vep_cache,
            output_vcf,
            context.obj["verbose"],
        )
    except (OSError, ValueError, RuntimeError) as exc:
        raise _fail(exc) from exc
    click.echo(f"注释完成：{output_vcf}")


@main.command("build")
@click.option("--annotated-vcf", required=True, type=FILE)
@click.option("--reference-fasta", required=True, type=FILE)
@click.option("--gtf", required=True, type=FILE)
@click.option(
    "--peptide-lengths",
    required=True,
    help="逗号分隔的正整数，例如 8,9,10,11。",
)
@click.option(
    "--phase-decisions",
    default=None,
    type=FILE,
    help="可选的 resolve-phase 相位决策 TSV。",
)
@click.option(
    "--max-unknown-variants",
    default=DEFAULT_MAX_UNKNOWN_VARIANTS,
    show_default=True,
    type=click.IntRange(min=0),
    help="局部窗口内允许有限枚举的最大未知相位异质变异数。",
)
@click.option(
    "--max-haplotype-combinations",
    default=DEFAULT_MAX_HAPLOTYPE_COMBINATIONS,
    show_default=True,
    type=click.IntRange(min=1),
    help="局部窗口内允许枚举的最大单倍型组合数。",
)
@click.option("--output-dir", required=True, type=click.Path(file_okay=False, path_type=Path))
def build_command(
    annotated_vcf: Path,
    reference_fasta: Path,
    gtf: Path,
    peptide_lengths: str,
    phase_decisions: Path | None,
    max_unknown_variants: int,
    max_haplotype_combinations: int,
    output_dir: Path,
) -> None:
    """重建个体化 WT/MT 蛋白并输出突变肽。"""

    try:
        lengths = parse_peptide_lengths(peptide_lengths)
        run = build_results(
            annotated_vcf,
            reference_fasta,
            gtf,
            lengths,
            output_dir,
            {"mutation2peptide": __version__, "python": platform.python_version()},
            phase_decisions=phase_decisions,
            max_unknown_variants=max_unknown_variants,
            max_haplotype_combinations=max_haplotype_combinations,
        )
    except (OSError, ValueError, RuntimeError) as exc:
        raise _fail(exc) from exc
    statistics = run["statistics"]
    click.echo(
        f"构建完成：{statistics['candidates']} 个候选，"
        f"{statistics['peptides']} 条突变肽（{statistics['unique_peptides']} 条唯一序列）；"
        f"结果位于 {output_dir}"
    )
