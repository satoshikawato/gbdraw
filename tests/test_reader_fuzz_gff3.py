"""GFF3 + FASTA reader fuzz: mutated GFF3/FASTA pairs through the render's source load.

``load_render_source_records`` is the one source load of a request render: the
CLI's ``--gff`` and ``--fasta`` pair and the Web Worker's Generate read a
GFF3/FASTA pair through it. Each example mutates one side of a real pair and
keeps the other side as it is, so a defect in either parser shows on its own.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from hypothesis import given
from hypothesis import strategies as st

from gbdraw.api.request_render import load_render_source_records
from gbdraw.api.requests import GffFastaInputSource
from tests.utils.reader_fuzz import (
    READER_FUZZ,
    TEST_TIMEOUT_SECONDS,
    assert_reader_passes,
    input_files,
    mutated,
    read_fixture,
    saved_inputs,
)

PAIRS = [
    (read_fixture(f"fixtures/input_variants/{name}.gff3"), read_fixture(f"fixtures/input_variants/{name}.fasta"))
    for name in ("ncbi_gene_mrna_cds", "ggn65_augustus_exon_hierarchy", "ggn93_exonerate_style")
]


def _one_side_mutated(pair: tuple[bytes, bytes]) -> st.SearchStrategy[tuple[bytes, bytes]]:
    gff, fasta = pair
    return st.one_of(
        mutated([gff]).map(lambda changed: (changed, fasta)),
        mutated([fasta]).map(lambda changed: (gff, changed)),
    )


def _read(gff: Path, fasta: Path) -> None:
    load_render_source_records(GffFastaInputSource(gff, fasta))


@pytest.mark.timeout(TEST_TIMEOUT_SECONDS)
@READER_FUZZ
@given(st.sampled_from(PAIRS).flatmap(_one_side_mutated))
def test_gff3_fasta_reader_meets_the_pass_rule(pair: tuple[bytes, bytes]) -> None:
    with input_files({"input.gff3": pair[0], "input.fasta": pair[1]}) as folder:
        assert_reader_passes(lambda: _read(folder / "input.gff3", folder / "input.fasta"))


# A saved input is a pair: ``ov-<id>-<slug>.gff3`` with ``ov-<id>-<slug>.fasta`` beside it.
@pytest.mark.parametrize(
    "gff", [path for path in saved_inputs("gff3") if path.suffix == ".gff3"], ids=lambda path: path.name
)
def test_saved_gff3_fasta_inputs_meet_the_pass_rule(gff: Path) -> None:
    assert_reader_passes(lambda: _read(gff, gff.with_suffix(".fasta")))
