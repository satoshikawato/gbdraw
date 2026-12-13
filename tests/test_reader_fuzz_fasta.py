"""FASTA reader fuzz: mutated FASTA files given without GFF3, through the render's source load.

``load_render_source_records`` is the one source load of a request render: the
CLI's ``--fasta`` input without ``--gff`` and the Web Worker's Generate read a
FASTA-only record source through it.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from hypothesis import given

from gbdraw.api.request_render import load_render_source_records
from gbdraw.api.requests import FastaInputSource
from tests.utils.reader_fuzz import (
    READER_FUZZ,
    TEST_TIMEOUT_SECONDS,
    assert_reader_passes,
    input_files,
    mutated,
    read_fixture,
    saved_inputs,
)

SEEDS = [
    read_fixture(f"fixtures/input_variants/{name}.fasta")
    for name in ("clinker67_single_line_fasta", "ggn117_crlf", "ggn227_fasta_header_tab")
]


def _read(path: Path) -> None:
    load_render_source_records(FastaInputSource(path))


@pytest.mark.timeout(TEST_TIMEOUT_SECONDS)
@READER_FUZZ
@given(mutated(SEEDS))
def test_fasta_reader_meets_the_pass_rule(data: bytes) -> None:
    with input_files({"input.fasta": data}) as folder:
        assert_reader_passes(lambda: _read(folder / "input.fasta"))


@pytest.mark.parametrize("path", saved_inputs("fasta"), ids=lambda path: path.name)
def test_saved_fasta_inputs_meet_the_pass_rule(path: Path) -> None:
    assert_reader_passes(lambda: _read(path))
