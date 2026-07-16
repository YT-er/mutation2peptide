from __future__ import annotations

import shutil
from pathlib import Path

import pysam
import pytest

FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture
def mini_reference(tmp_path: Path) -> Path:
    target = tmp_path / "mini.fa"
    shutil.copyfile(FIXTURES / "mini.fa", target)
    pysam.faidx(str(target))
    return target


@pytest.fixture
def mini_bam(tmp_path: Path, mini_reference: Path) -> Path:
    target = tmp_path / "tumor.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 120}],
        "RG": [{"ID": "rg1", "SM": "TUMOR"}],
    }
    with pysam.AlignmentFile(str(target), "wb", header=header) as bam:
        read = pysam.AlignedSegment()
        read.query_name = "read1"
        read.query_sequence = "ATGGCTGCTGCTGCTGCTGCTGCTGCTGCTGCT"
        read.flag = 0
        read.reference_id = 0
        read.reference_start = 0
        read.mapping_quality = 60
        read.cigar = [(0, len(read.query_sequence))]
        read.query_qualities = pysam.qualitystring_to_array("I" * len(read.query_sequence))
        read.set_tag("RG", "rg1")
        bam.write(read)
    pysam.index(str(target))
    return target
