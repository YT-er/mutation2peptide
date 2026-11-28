from __future__ import annotations

import csv
import hashlib
from dataclasses import dataclass
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from mutation2peptide.cli import main
from mutation2peptide.phase_common import pair_support_counts
from mutation2peptide.phase_evidence import PAIR_FIELDS
from mutation2peptide.phase_resolution import DECISION_FIELDS, resolve_phase


@dataclass(frozen=True)
class _VariantSpec:
    start: int
    origin: str
    genotype: tuple[int, int]
    phased: bool
    phase_set: int | None
    phase_source: str

    @property
    def key(self) -> str:
        return f"chr1:{self.start + 1}:A>T"

    @property
    def gt(self) -> str:
        separator = "|" if self.phased else "/"
        return separator.join(str(allele) for allele in self.genotype)

    @property
    def alt_haplotype(self) -> int:
        return self.genotype.index(1)


def _write_phased_vcf(path: Path, variants: list[_VariantSpec]) -> None:
    header = pysam.VariantHeader()
    header.add_meta("fileformat", value="VCFv4.3")
    header.contigs.add("1", length=100)
    header.info.add("M2P_ORIGIN", 1, "String", "Variant origin")
    header.info.add("M2P_PHASE_SOURCE", 1, "String", "Phase source")
    header.formats.add("GT", 1, "String", "Genotype")
    header.formats.add("PS", 1, "Integer", "Phase set")
    header.add_sample("TUMOR")
    with pysam.VariantFile(str(path), "w", header=header) as vcf:
        for variant in variants:
            record = vcf.new_record(
                contig="1",
                start=variant.start,
                alleles=("A", "T"),
                filter="PASS",
            )
            record.info["M2P_ORIGIN"] = variant.origin
            record.info["M2P_PHASE_SOURCE"] = variant.phase_source
            record.samples["TUMOR"]["GT"] = variant.genotype
            record.samples["TUMOR"].phased = variant.phased
            if variant.phase_set is not None:
                record.samples["TUMOR"]["PS"] = variant.phase_set
            vcf.write(record)


def _vcf_relation(first: _VariantSpec, second: _VariantSpec) -> str:
    if (
        not first.phased
        or not second.phased
        or first.phase_set is None
        or second.phase_set is None
        or first.phase_set != second.phase_set
    ):
        return "unknown"
    return "cis" if first.alt_haplotype == second.alt_haplotype else "trans"


def _pair_id(first: _VariantSpec, second: _VariantSpec) -> str:
    value = f"{first.origin}:{first.key}|{second.origin}:{second.key}"
    return f"PE_{hashlib.sha256(value.encode()).hexdigest()[:16]}"


def _evidence_row(
    first: _VariantSpec,
    second: _VariantSpec,
    dna_relation: str,
    phased_vcf_sha256: str,
) -> dict[str, str]:
    counts = {
        "ref_ref": 0,
        "ref_alt": 0,
        "alt_ref": 0,
        "alt_alt": 0,
    }
    if dna_relation == "cis":
        counts["alt_alt"] = 3
    elif dna_relation == "trans":
        if first.origin == "somatic" and second.origin == "germline":
            counts["alt_ref"] = 3
        else:
            counts["ref_alt"] = 3
    elif dna_relation == "insufficient":
        counts["alt_alt"] = 2
    elif dna_relation == "conflicting":
        counts["alt_alt"] = 2
        if first.origin == "somatic" and second.origin == "germline":
            counts["alt_ref"] = 2
        else:
            counts["ref_alt"] = 2
    else:
        raise AssertionError(dna_relation)
    cis_support, trans_support = pair_support_counts(
        first.origin,
        second.origin,
        alt_alt=counts["alt_alt"],
        ref_alt=counts["ref_alt"],
        alt_ref=counts["alt_ref"],
    )
    informative = cis_support + trans_support
    dominant = max(cis_support, trans_support) / informative
    vcf_relation = _vcf_relation(first, second)
    if vcf_relation in {"cis", "trans"} and dna_relation in {"cis", "trans"}:
        concordance = "concordant" if vcf_relation == dna_relation else "discordant"
    else:
        concordance = "not_assessable"
    row = {field: "" for field in PAIR_FIELDS}
    row.update(
        {
            "pair_id": _pair_id(first, second),
            "sample": "TUMOR",
            "phased_vcf_sha256": phased_vcf_sha256,
            "min_informative_fragments": "3",
            "min_dominant_fraction": "0.800000",
            "contig": "chr1",
            "variant_a": first.key,
            "origin_a": first.origin,
            "gt_a": first.gt,
            "ps_a": "" if first.phase_set is None else str(first.phase_set),
            "phase_source_a": first.phase_source,
            "variant_b": second.key,
            "origin_b": second.origin,
            "gt_b": second.gt,
            "ps_b": "" if second.phase_set is None else str(second.phase_set),
            "phase_source_b": second.phase_source,
            "start_distance_bp": str(second.start - first.start),
            "fragments_considered": str(informative),
            "callable_fragments": str(informative),
            **{field: str(value) for field, value in counts.items()},
            "other_or_conflict": "0",
            "no_call": "0",
            "cis_support": str(cis_support),
            "trans_support": str(trans_support),
            "informative_fragments": str(informative),
            "dominant_fraction": f"{dominant:.6f}",
            "evidence_relation": dna_relation,
            "vcf_relation": vcf_relation,
            "concordance": concordance,
        }
    )
    return row


def _write_evidence(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PAIR_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_resolve_phase_cli_is_deterministic_and_does_not_modify_vcf(
    tmp_path: Path,
) -> None:
    variants = [
        _VariantSpec(4, "somatic", (0, 1), True, 10, "whatshap"),
        _VariantSpec(7, "germline", (0, 1), True, 10, "whatshap"),
        _VariantSpec(10, "somatic", (1, 0), True, 10, "whatshap"),
        _VariantSpec(13, "germline", (0, 1), False, None, "unknown"),
        _VariantSpec(16, "somatic", (0, 1), True, 20, "input_vcf"),
    ]
    phased_vcf = tmp_path / "patient.phased.vcf"
    _write_phased_vcf(phased_vcf, variants)
    phased_vcf_sha256 = hashlib.sha256(phased_vcf.read_bytes()).hexdigest()
    evidence_rows = [
        _evidence_row(variants[0], variants[1], "cis", phased_vcf_sha256),
        _evidence_row(variants[0], variants[2], "cis", phased_vcf_sha256),
        _evidence_row(variants[0], variants[3], "trans", phased_vcf_sha256),
        _evidence_row(variants[1], variants[2], "insufficient", phased_vcf_sha256),
        _evidence_row(variants[2], variants[3], "conflicting", phased_vcf_sha256),
        _evidence_row(variants[0], variants[4], "insufficient", phased_vcf_sha256),
    ]
    evidence = tmp_path / "phase_evidence.tsv"
    _write_evidence(evidence, list(reversed(evidence_rows)))
    before = phased_vcf.read_bytes()
    output = tmp_path / "phase_decisions.tsv"

    result = CliRunner().invoke(
        main,
        [
            "resolve-phase",
            "--phased-vcf",
            str(phased_vcf),
            "--phase-evidence",
            str(evidence),
            "--output",
            str(output),
        ],
    )

    assert result.exit_code == 0, result.output
    assert "6 个变异对" in result.output
    assert phased_vcf.read_bytes() == before
    rows = _read_tsv(output)
    assert list(rows[0]) == list(DECISION_FIELDS)
    assert [row["decision"] for row in rows] == [
        "CIS",
        "CONFLICT",
        "TRANS",
        "UNKNOWN",
        "TRANS",
        "CONFLICT",
    ]
    assert [row["reason"] for row in rows] == [
        "vcf_dna_concordant",
        "vcf_dna_discordant",
        "dna_fragment_only",
        "no_resolved_phase",
        "vcf_only_dna_insufficient",
        "dna_fragment_conflicting",
    ]
    assert all(row["decision_id"].startswith("PD_") for row in rows)
    assert len({row["decision_id"] for row in rows}) == len(rows)

    ordered_evidence = tmp_path / "phase_evidence_ordered.tsv"
    repeated_output = tmp_path / "phase_decisions_repeated.tsv"
    _write_evidence(ordered_evidence, evidence_rows)
    resolve_phase(phased_vcf, ordered_evidence, repeated_output)
    assert output.read_bytes() == repeated_output.read_bytes()


def test_resolve_phase_header_only_input_succeeds(tmp_path: Path) -> None:
    phased_vcf = tmp_path / "patient.phased.vcf"
    _write_phased_vcf(
        phased_vcf,
        [_VariantSpec(4, "somatic", (0, 1), True, 10, "whatshap")],
    )
    evidence = tmp_path / "phase_evidence.tsv"
    _write_evidence(evidence, [])
    output = tmp_path / "phase_decisions.tsv"

    result = resolve_phase(phased_vcf, evidence, output)

    assert result["pairs"] == 0
    assert output.read_text().splitlines() == ["\t".join(DECISION_FIELDS)]


def test_resolve_phase_rejects_stale_or_duplicate_evidence(tmp_path: Path) -> None:
    first = _VariantSpec(4, "somatic", (0, 1), True, 10, "whatshap")
    second = _VariantSpec(7, "germline", (0, 1), True, 10, "whatshap")
    phased_vcf = tmp_path / "patient.phased.vcf"
    _write_phased_vcf(phased_vcf, [first, second])
    phased_vcf_sha256 = hashlib.sha256(phased_vcf.read_bytes()).hexdigest()
    row = _evidence_row(first, second, "cis", phased_vcf_sha256)

    stale = tmp_path / "stale.tsv"
    stale_row = dict(row)
    stale_row["vcf_relation"] = "trans"
    _write_evidence(stale, [stale_row])
    with pytest.raises(ValueError, match="vcf_relation does not match phased VCF"):
        resolve_phase(phased_vcf, stale, tmp_path / "stale-output.tsv")

    wrong_vcf = tmp_path / "wrong-vcf.tsv"
    wrong_vcf_row = dict(row)
    wrong_vcf_row["phased_vcf_sha256"] = "0" * 64
    _write_evidence(wrong_vcf, [wrong_vcf_row])
    with pytest.raises(ValueError, match="phased_vcf_sha256 does not match phased VCF"):
        resolve_phase(phased_vcf, wrong_vcf, tmp_path / "wrong-vcf-output.tsv")

    inconsistent = tmp_path / "inconsistent.tsv"
    inconsistent_row = dict(row)
    inconsistent_row["evidence_relation"] = "trans"
    inconsistent_row["concordance"] = "discordant"
    _write_evidence(inconsistent, [inconsistent_row])
    with pytest.raises(ValueError, match="evidence_relation is inconsistent"):
        resolve_phase(phased_vcf, inconsistent, tmp_path / "inconsistent-output.tsv")

    duplicate = tmp_path / "duplicate.tsv"
    _write_evidence(duplicate, [row, row])
    with pytest.raises(ValueError, match="duplicate variant pair"):
        resolve_phase(phased_vcf, duplicate, tmp_path / "duplicate-output.tsv")

    wrong_trans = tmp_path / "wrong-trans.tsv"
    wrong_trans_row = dict(row)
    wrong_trans_row["alt_alt"] = "0"
    wrong_trans_row["ref_alt"] = "3"
    wrong_trans_row["alt_ref"] = "0"
    wrong_trans_row["cis_support"] = "0"
    wrong_trans_row["trans_support"] = "3"
    wrong_trans_row["informative_fragments"] = "3"
    wrong_trans_row["dominant_fraction"] = "1.000000"
    wrong_trans_row["evidence_relation"] = "trans"
    wrong_trans_row["concordance"] = "discordant"
    _write_evidence(wrong_trans, [wrong_trans_row])
    with pytest.raises(ValueError, match="trans_support is inconsistent"):
        resolve_phase(phased_vcf, wrong_trans, tmp_path / "wrong-trans-output.tsv")


def test_resolve_phase_refuses_to_overwrite_an_input(tmp_path: Path) -> None:
    phased_vcf = tmp_path / "patient.phased.vcf"
    _write_phased_vcf(
        phased_vcf,
        [_VariantSpec(4, "somatic", (0, 1), True, 10, "whatshap")],
    )
    evidence = tmp_path / "phase_evidence.tsv"
    _write_evidence(evidence, [])

    with pytest.raises(ValueError, match="overwrite an input"):
        resolve_phase(phased_vcf, evidence, evidence)


def test_resolve_phase_rejects_malformed_evidence_header(tmp_path: Path) -> None:
    phased_vcf = tmp_path / "patient.phased.vcf"
    _write_phased_vcf(
        phased_vcf,
        [_VariantSpec(4, "somatic", (0, 1), True, 10, "whatshap")],
    )
    incomplete = tmp_path / "incomplete.tsv"
    incomplete.write_text("pair_id\tcontig\n")
    with pytest.raises(ValueError, match="missing required columns"):
        resolve_phase(phased_vcf, incomplete, tmp_path / "incomplete-output.tsv")

    duplicate = tmp_path / "duplicate-header.tsv"
    duplicate.write_text("\t".join((*PAIR_FIELDS, "pair_id")) + "\n")
    with pytest.raises(ValueError, match="duplicate column names"):
        resolve_phase(phased_vcf, duplicate, tmp_path / "duplicate-header-output.tsv")
