from __future__ import annotations

import csv
import shutil
from pathlib import Path

import pysam

from mutation2peptide import annotation
from mutation2peptide import variants as variant_module
from mutation2peptide.models import Rejection, Variant, VariantOrigin
from mutation2peptide.phasing import _read_variants, _restore_phase, _write_union
from mutation2peptide.variants import _prepare_vcf, _scan_normalized, reference_contig_names


def _input_header() -> pysam.VariantHeader:
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    header.contigs.add("1", length=120)
    header.filters.add("q10", None, None, "Low quality")
    header.add_meta("ALT", items=[("ID", "DEL"), ("Description", "Deletion")])
    header.formats.add("GT", 1, "String", "Genotype")
    header.add_sample("TUMOR")
    return header


def test_prepare_vcf_keeps_only_exact_pass_and_present_gt(tmp_path: Path) -> None:
    source = tmp_path / "input.vcf"
    prepared = tmp_path / "prepared.vcf"
    header = _input_header()
    with pysam.VariantFile(str(source), "w", header=header) as output:
        for position, alt, filter_value, genotype in (
            (5, "A", "PASS", (0, 1)),
            (6, "T", "q10", (0, 1)),
            (7, "G", "PASS", (None, None)),
            (8, "<DEL>", "PASS", (0, 1)),
        ):
            record = output.new_record(
                contig="1", start=position - 1, alleles=("C", alt), filter=filter_value
            )
            record.samples["TUMOR"]["GT"] = genotype
            output.write(record)
    rejections: list[Rejection] = []
    sample, aliases = _prepare_vcf(source, prepared, VariantOrigin.SOMATIC, rejections)
    assert sample == "TUMOR"
    assert aliases == {"1": "chr1"}
    with pysam.VariantFile(str(prepared)) as vcf:
        assert [record.pos for record in vcf] == [5]
    assert {item.reason for item in rejections} == {
        "non_pass",
        "missing_gt",
        "symbolic_allele",
    }


def test_scan_rejects_event_length_of_50_bp(tmp_path: Path) -> None:
    source = tmp_path / "normalized.vcf"
    header = _input_header()
    header.info.add("M2P_SOURCE_ID", 1, "String", "Original record ID")
    with pysam.VariantFile(str(source), "w", header=header) as output:
        record = output.new_record(
            contig="1", start=9, alleles=("A", "A" + "T" * 50), filter="PASS"
        )
        record.info["M2P_SOURCE_ID"] = "long"
        record.samples["TUMOR"]["GT"] = (0, 1)
        output.write(record)
    rejections: list[Rejection] = []
    valid, _ = _scan_normalized(source, VariantOrigin.SOMATIC, rejections)
    assert valid == set()
    assert rejections[0].reason == "unsupported_size"


def test_scan_rejects_genotype_without_alt(tmp_path: Path) -> None:
    source = tmp_path / "normalized.vcf"
    header = _input_header()
    header.info.add("M2P_SOURCE_ID", 1, "String", "Original record ID")
    with pysam.VariantFile(str(source), "w", header=header) as output:
        record = output.new_record(contig="1", start=9, alleles=("A", "T"), filter="PASS")
        record.info["M2P_SOURCE_ID"] = "reference-only"
        record.samples["TUMOR"]["GT"] = (0, 0)
        output.write(record)
    rejections: list[Rejection] = []
    valid, _ = _scan_normalized(source, VariantOrigin.SOMATIC, rejections)
    assert valid == set()
    assert rejections[0].reason == "genotype_no_alt"


def _write_normalized(
    path: Path,
    origin: VariantOrigin,
    alleles: list[tuple[int, str, str, str] | tuple[int, str, str, str, tuple[int, int]]],
) -> None:
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    header.contigs.add("chr1", length=120)
    header.info.add("M2P_SOURCE_ID", 1, "String", "Original record ID")
    header.formats.add("GT", 1, "String", "Genotype")
    header.add_sample("TUMOR")
    with pysam.VariantFile(str(path), "w", header=header) as output:
        for entry in alleles:
            if len(entry) == 4:
                position, ref, alt, source_id = entry
                genotype = (0, 1)
            else:
                position, ref, alt, source_id, genotype = entry
            record = output.new_record(
                contig="chr1",
                start=position - 1,
                alleles=(ref, alt),
                filter="PASS",
            )
            record.info["M2P_SOURCE_ID"] = source_id
            record.samples["TUMOR"]["GT"] = genotype
            output.write(record)


def test_normalize_rejects_both_conflicts_and_overlaps_and_merges_duplicates(
    mini_reference: Path, tmp_path: Path, monkeypatch
) -> None:
    somatic = tmp_path / "somatic.normalized.vcf"
    germline = tmp_path / "germline.normalized.vcf"
    _write_normalized(
        somatic,
        VariantOrigin.SOMATIC,
        [
            (5, "C", "A", "som-conflict"),
            (10, "AA", "A", "som-overlap", (1, 1)),
            (20, "G", "T", "duplicate-a"),
            (20, "G", "T", "duplicate-b"),
            (30, "CC", "C", "som-het-overlap", (0, 1)),
        ],
    )
    _write_normalized(
        germline,
        VariantOrigin.GERMLINE,
        [
            (5, "C", "A", "germ-conflict"),
            (11, "A", "T", "germ-overlap", (0, 1)),
            (31, "C", "G", "germ-het-overlap", (0, 1)),
        ],
    )

    def fake_normalize(input_path, origin, reference, work_dir, rejections, verbose) -> Path:
        del input_path, reference, work_dir, rejections, verbose
        return somatic if origin is VariantOrigin.SOMATIC else germline

    monkeypatch.setattr(variant_module, "_normalize_one", fake_normalize)
    somatic_output = tmp_path / "somatic.vcf.gz"
    germline_output = tmp_path / "germline.vcf.gz"
    rejected_output = tmp_path / "rejected.tsv"
    variant_module.normalize_pair(
        tmp_path / "unused-somatic.vcf",
        tmp_path / "unused-germline.vcf",
        mini_reference,
        somatic_output,
        germline_output,
        rejected_output,
    )
    with rejected_output.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [row["reason"] for row in rows].count("classification_conflict") == 2
    assert [row["reason"] for row in rows].count("overlapping_record") == 2
    with pysam.VariantFile(str(somatic_output)) as vcf:
        retained = list(vcf)
        assert [rec.info["M2P_SOURCE_ID"] for rec in retained] == [
            "duplicate-a|duplicate-b",
            "som-het-overlap",
        ]
    with pysam.VariantFile(str(germline_output)) as vcf:
        retained_germ = list(vcf)
        assert [rec.info["M2P_SOURCE_ID"] for rec in retained_germ] == ["germ-het-overlap"]


def _phased_variant(start: int, origin: VariantOrigin, input_ps: str | None) -> Variant:
    return Variant(
        contig="chr1",
        start=start,
        ref="C",
        alt="A",
        origin=origin,
        source_id=f"v{start}",
        source_sample="TUMOR",
        genotype=(0, 1),
        input_gt="0|1" if input_ps else "0/1",
        input_ps=input_ps,
    )


def test_phase_fallback_does_not_link_same_ps_across_sources(
    mini_reference: Path, tmp_path: Path
) -> None:
    variants = [
        _phased_variant(4, VariantOrigin.SOMATIC, "10"),
        _phased_variant(7, VariantOrigin.GERMLINE, "10"),
        _phased_variant(10, VariantOrigin.SOMATIC, None),
    ]
    whatshap_output = tmp_path / "whatshap.vcf"
    output = tmp_path / "phased.vcf.gz"
    _write_union(whatshap_output, mini_reference, "TUMOR", variants)
    _restore_phase(
        whatshap_output,
        output,
        "TUMOR",
        {variant.key: variant for variant in variants},
    )
    with pysam.VariantFile(str(output)) as vcf:
        records = list(vcf)
        somatic_ps = records[0].samples["TUMOR"]["PS"]
        germline_ps = records[1].samples["TUMOR"]["PS"]
        assert records[0].samples["TUMOR"].phased
        assert records[1].samples["TUMOR"].phased
        assert somatic_ps != germline_ps
        assert not records[2].samples["TUMOR"].phased
        assert records[2].samples["TUMOR"].get("PS") is None


def test_external_tool_boundary_uses_actual_fasta_contig_name(tmp_path: Path) -> None:
    reference = tmp_path / "no-chr.fa"
    reference.write_text(">1\n" + "A" * 30 + "\n")
    pysam.faidx(str(reference))
    assert reference_contig_names(reference) == {"chr1": "1"}
    variant = Variant(
        contig="chr1",
        start=3,
        ref="A",
        alt="T",
        origin=VariantOrigin.SOMATIC,
        source_id="v1",
        source_sample="TUMOR",
        genotype=(0, 1),
    )
    union = tmp_path / "union.vcf"
    _write_union(union, reference, "TUMOR", [variant])
    with pysam.VariantFile(str(union)) as vcf:
        assert next(vcf).contig == "1"


def test_vep_wrapper_requests_all_transcripts_without_pick(
    mini_reference: Path, tmp_path: Path, monkeypatch
) -> None:
    input_vcf = Path(__file__).parents[1] / "fixtures" / "annotated.vcf"
    output_vcf = tmp_path / "output.vcf.gz"
    cache = tmp_path / "cache"
    cache.mkdir()
    captured: list[str] = []

    monkeypatch.setattr(annotation, "_check_vep", lambda _: None)

    def fake_run(command: list[str], verbose: bool = False) -> None:
        del verbose
        captured.extend(command)
        output = Path(command[command.index("--output_file") + 1])
        shutil.copyfile(input_vcf, output)

    def fake_compress(source: Path, target: Path) -> None:
        shutil.copyfile(source, target)

    monkeypatch.setattr(annotation, "_run_checked", fake_run)
    monkeypatch.setattr(annotation, "_compress_vcf", fake_compress)
    monkeypatch.setattr(
        annotation,
        "_rename_vcf_contigs",
        lambda source, target, mapping, work_dir, label, verbose: shutil.copyfile(source, target),
    )
    annotation.annotate_variants(input_vcf, mini_reference, cache, output_vcf)
    assert "--offline" in captured
    assert "--transcript_version" in captured
    assert "--pick" not in captured
    assert output_vcf.is_file()
    assert annotation.phased_vcf_header_sha256(output_vcf) == variant_module.sha256_file(input_vcf)


def test_normalize_does_not_reject_valid_allele_for_overlapping_no_alt_split(
    mini_reference: Path, tmp_path: Path, monkeypatch
) -> None:
    somatic = tmp_path / "somatic.normalized.vcf"
    germline = tmp_path / "germline.normalized.vcf"
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    header.contigs.add("chr1", length=120)
    header.info.add("M2P_SOURCE_ID", 1, "String", "Original record ID")
    header.formats.add("GT", 1, "String", "Genotype")
    header.add_sample("TUMOR")
    with pysam.VariantFile(str(somatic), "w", header=header) as output:
        for alt, source_id, genotype in (
            ("C", "valid-alt", (0, 1)),
            ("G", "uncalled-alt", (0, 0)),
        ):
            record = output.new_record(
                contig="chr1", start=9, alleles=("A", alt), filter="PASS"
            )
            record.info["M2P_SOURCE_ID"] = source_id
            record.samples["TUMOR"]["GT"] = genotype
            output.write(record)
    _write_normalized(germline, VariantOrigin.GERMLINE, [])

    monkeypatch.setattr(
        variant_module,
        "_normalize_one",
        lambda input_path, origin, reference, work_dir, rejections, verbose: (
            somatic if origin is VariantOrigin.SOMATIC else germline
        ),
    )
    somatic_output = tmp_path / "somatic.vcf.gz"
    germline_output = tmp_path / "germline.vcf.gz"
    rejected_output = tmp_path / "rejected.tsv"
    variant_module.normalize_pair(
        tmp_path / "unused-somatic.vcf",
        tmp_path / "unused-germline.vcf",
        mini_reference,
        somatic_output,
        germline_output,
        rejected_output,
    )
    with rejected_output.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [row["reason"] for row in rows] == ["genotype_no_alt"]
    with pysam.VariantFile(str(somatic_output)) as vcf:
        retained = list(vcf)
        assert len(retained) == 1
        assert retained[0].alts == ("C",)


def test_union_sorts_contigs_biologically_and_normalizes_lowercase_alleles(
    tmp_path: Path,
) -> None:
    reference = tmp_path / "contigs.fa"
    reference.write_text(">chr2\n" + "A" * 30 + "\n>chr10\n" + "C" * 30 + "\n")
    pysam.faidx(str(reference))
    source_vcf = tmp_path / "lowercase.vcf"
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    header.contigs.add("chr2", length=30)
    header.contigs.add("chr10", length=30)
    for line in variant_module.M2P_INFO_HEADERS:
        header.add_line(line)
    header.formats.add("GT", 1, "String", "Genotype")
    header.add_sample("TUMOR")
    with pysam.VariantFile(str(source_vcf), "w", header=header) as vcf:
        for contig, ref, alt in (("chr10", "c", "t"), ("chr2", "a", "g")):
            record = vcf.new_record(
                contig=contig, start=4, alleles=(ref, alt), filter="PASS"
            )
            record.info["M2P_ORIGIN"] = "somatic"
            record.samples["TUMOR"]["GT"] = (0, 1)
            vcf.write(record)

    variants = _read_variants(source_vcf, VariantOrigin.SOMATIC)
    union = tmp_path / "union.vcf"
    phased = tmp_path / "phased.vcf.gz"
    _write_union(union, reference, "TUMOR", variants)
    with pysam.VariantFile(str(union)) as vcf:
        records = list(vcf)
        assert [(rec.contig, rec.ref, rec.alts[0]) for rec in records] == [
            ("chr2", "A", "G"),
            ("chr10", "C", "T"),
        ]
    _restore_phase(union, phased, "TUMOR", {variant.key: variant for variant in variants})
    with pysam.VariantFile(str(phased)) as vcf:
        assert [rec.contig for rec in vcf] == ["chr2", "chr10"]
