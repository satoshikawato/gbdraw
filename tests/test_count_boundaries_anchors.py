"""Linear alignment anchors (``--anchor_feature``) that match 0, 1 and many features.

A selector that matches no feature in any record is refused with a code, never drawn unaligned. One complete
circular record is rotated to start at its feature: the SVG of the same start given explicitly. One record drawn
linear is the reference, which keeps its place: the plain SVG. Several features of one record at one start (a gene
and its CDS) are one anchor, and several records each start at their own feature (whole document in each case).
The mitogenome cases of ``tests/test_linear_anchor_feature.py`` pin the moves between records.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from gbdraw.api import (
    FeatureSelector,
    GenBankInputSource,
    LinearDiagramOptions,
    LinearDiagramRequest,
    RecordInput,
    plan_linear_request,
)
from gbdraw.api.request_render import build_request_diagram
from gbdraw.api.requests import RecordDisplayOptions
from tests.utils.count_boundaries import assert_cli_refusal, cds_start, coded_refusal, record, run_cli, write_genbank

DNAA = FeatureSelector(value="dnaA", key="gene")
pytestmark = pytest.mark.linear


@pytest.fixture
def inputs(tmp_path: Path) -> Path:
    """``rec<n>.gb`` for n = 1..3, each one circular record whose gene ``dnaA`` (a gene and a CDS at one span)
    starts at ``cds_start(n) + 1``."""

    for index in (1, 2, 3):
        write_genbank(tmp_path / f"rec{index}.gb", [record(index)])
    return tmp_path


def _svg(
    paths: list[Path], *, anchor: FeatureSelector | None = None, display: list[RecordDisplayOptions] | None = None
) -> str:
    displays = display or [RecordDisplayOptions()] * len(paths)
    request = LinearDiagramRequest(
        records=tuple(RecordInput(GenBankInputSource(path), display=item) for path, item in zip(paths, displays)),
        options=LinearDiagramOptions(anchor_feature=anchor),
    )
    return build_request_diagram(request).drawing.tostring()


def test_an_anchor_that_matches_no_feature_is_a_coded_refusal(inputs: Path) -> None:
    request = LinearDiagramRequest(
        records=(RecordInput(GenBankInputSource(inputs / "rec1.gb")),),
        options=LinearDiagramOptions(anchor_feature=FeatureSelector(value="none", key="gene")),
    )
    error, _code = coded_refusal(lambda: plan_linear_request(request))
    assert "matched no feature in any record" in str(error)
    result = run_cli(inputs, "linear", "--gbk", "rec1.gb", "--anchor_feature", "gene=none", "-o", "fig", "-f", "svg")
    assert_cli_refusal(result, inputs, "matched no feature in any record")


def test_one_circular_record_starts_at_its_one_anchor(inputs: Path) -> None:
    """The record holds a gene and a CDS at one start: one anchor, not a refusal."""

    path = inputs / "rec1.gb"
    explicit = RecordDisplayOptions(start_coordinate=cds_start(1) + 1)
    assert _svg([path], anchor=DNAA) == _svg([path], display=[explicit])
    assert _svg([path], anchor=DNAA) != _svg([path])


def test_one_record_drawn_linear_is_the_reference_and_keeps_its_place(inputs: Path) -> None:
    path = inputs / "rec1.gb"
    drawn_linear = [RecordDisplayOptions(is_circular=False)]
    assert _svg([path], anchor=DNAA, display=drawn_linear) == _svg([path], display=drawn_linear)


def test_several_circular_records_each_start_at_their_anchor(inputs: Path) -> None:
    paths = [inputs / f"rec{index}.gb" for index in (1, 2, 3)]
    explicit = [RecordDisplayOptions(start_coordinate=cds_start(index) + 1) for index in (1, 2, 3)]
    assert _svg(paths, anchor=DNAA) == _svg(paths, display=explicit)
