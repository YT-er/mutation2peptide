from __future__ import annotations

import shutil

import pytest

from mutation2peptide.validation import command_version


@pytest.mark.external_tools
@pytest.mark.parametrize(
    ("command", "arguments"),
    (("bcftools", ["--version"]), ("whatshap", ["--version"]), ("vep", ["--version"])),
)
def test_external_tool_version_command(command: str, arguments: list[str]) -> None:
    if shutil.which(command) is None:
        pytest.skip(f"{command} is not installed")
    version, error = command_version(command, arguments)
    assert error is None
    assert version
