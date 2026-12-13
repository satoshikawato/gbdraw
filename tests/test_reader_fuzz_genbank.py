"""GenBank reader fuzz: mutated GenBank files through the render's source load.

``load_render_source_records`` is the one source load of a request render: the
CLI's ``--gbk`` input and the Web Worker's Generate (and its CDS and record
span helpers) read a GenBank file through it, so a defect there reaches both.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from hypothesis import given

from gbdraw.api.request_render import load_render_source_records
from gbdraw.api.requests import GenBankInputSource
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
    read_fixture(name)
    for name in (
        "fixtures/feature_location_search.gb",
        "fixtures/input_variants/dfv29_origin_spanning_join.gb",
        "fixtures/input_variants/pgap_partial_locations.gb",
        "fixtures/input_variants/cgview7_multi_record.gbff",
    )
]


def _read(path: Path) -> None:
    load_render_source_records(GenBankInputSource(path))


@pytest.mark.timeout(TEST_TIMEOUT_SECONDS)
@READER_FUZZ
@given(mutated(SEEDS))
def test_genbank_reader_meets_the_pass_rule(data: bytes) -> None:
    with input_files({"input.gb": data}) as folder:
        assert_reader_passes(lambda: _read(folder / "input.gb"))


@pytest.mark.parametrize("path", saved_inputs("genbank"), ids=lambda path: path.name)
def test_saved_genbank_inputs_meet_the_pass_rule(path: Path) -> None:
    assert_reader_passes(lambda: _read(path))
