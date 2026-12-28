"""The color of a record on one circle: one owner gives it by the record's place in file order, and the ribbons and the
record band both read it, so a ribbon and the arc of its record have one fill."""

from __future__ import annotations

import xml.etree.ElementTree as ET
from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.conservation import CONSERVATION_COLOR_SCHEMES
from gbdraw.api.diagram import build_circular_multi_diagram
from gbdraw.api.options import CircularDiagramOptions, CircularMultiRecordOptions, CircularRibbonOptions
from gbdraw.api.request_render import build_request_diagram
from gbdraw.api.requests import CircularDiagramRequest, GenBankInputSource, RecordCardinality, RecordInput
from gbdraw.diagrams.circular.ribbons import RIBBON_NEUTRAL_COLOR
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.layout.record_colors import RECORD_HUES, record_colors
from gbdraw.linear_comparison import LinearComparison
from gbdraw.render.drawers.circular.record_band import record_band_fill

_SVG = "{http://www.w3.org/2000/svg}"
_ONE_CIRCLE = CircularMultiRecordOptions(record_layout="one_circle")
_Row = tuple[int, int, int, int]


def _record(record_id: str, length: int = 20_000) -> SeqRecord:
    record = SeqRecord(Seq("GATC" * (length // 4)), id=record_id, name=record_id.partition(".")[0])
    record.annotations.update(molecule_type="DNA", topology="linear")
    return record


def _comparison(query: int, subject: int, *rows: _Row) -> LinearComparison:
    return LinearComparison(query, subject, pd.DataFrame(
        [("q", "s", 99.0, abs(qend - qstart) + 1, 0, 0, qstart, qend, sstart, send, 1e-50, 900.0)
         for qstart, qend, sstart, send in rows],
        columns=list(COMPARISON_COLUMNS),
    ))


def _svg(
    records: Sequence[SeqRecord],
    ribbons: CircularRibbonOptions | None,
    layout: CircularMultiRecordOptions = _ONE_CIRCLE,
) -> str:
    return build_circular_multi_diagram(
        records, options=CircularDiagramOptions(ribbons=ribbons), layout=layout
    ).tostring()


def _ribbon_fills(svg: str) -> dict[tuple[str, str], str]:
    """Each ribbon's fill by its query and subject record IDs."""

    groups = [item for item in ET.fromstring(svg).iter(f"{_SVG}g") if item.get("id") == "ribbons"]
    return {
        (str(path.get("data-query-record-id")), str(path.get("data-subject-record-id"))): str(path.get("fill"))
        for group in groups for path in group
    }


def _band_fills(svg: str) -> dict[str, str]:
    """Each record band arc's fill by its record ID, in drawing order."""

    band = next(item for item in ET.fromstring(svg).iter(f"{_SVG}g") if item.get("id") == "record_band_arcs")
    return {
        str(arc.get("data-gbdraw-record-id")): str(next(arc.iter(f"{_SVG}path")).get("fill")) for arc in band
    }


def _gray(count: int) -> list[str]:
    return [record_band_fill(index, count) for index in range(count)]


def test_the_record_hues_are_the_ten_of_the_ring_scheme_and_follow_the_place_in_file_order() -> None:
    assert CONSERVATION_COLOR_SCHEMES["ten"] is RECORD_HUES
    colors = record_colors((4, 7, 9), set_color=None)
    assert colors == {4: RECORD_HUES[0], 7: RECORD_HUES[1], 9: RECORD_HUES[2]}
    assert record_colors((4, 7, 9), set_color="#123456") == {}
    assert record_colors((), set_color=None) == {} and record_colors(None, set_color=None) == {}


def test_records_past_the_ten_hues_take_another_tone_of_them_so_no_two_of_thirty_match() -> None:
    colors = record_colors(tuple(range(30)), set_color=None)
    assert len(set(colors.values())) == 30
    assert [colors[index] for index in range(10)] == list(RECORD_HUES)


@pytest.mark.circular
def test_one_genome_draws_one_color_and_keeps_the_gray_band() -> None:
    records = [_record("a"), _record("b"), _record("c")]
    svg = _svg(records, CircularRibbonOptions(
        comparisons=(_comparison(0, 1, (1, 5_000, 1, 5_000)), _comparison(1, 2, (1, 5_000, 1, 5_000))),
        colored_records=(),
    ))
    assert set(_ribbon_fills(svg).values()) == {RIBBON_NEUTRAL_COLOR}
    assert list(_band_fills(svg).values()) == _gray(3)


@pytest.mark.circular
def test_a_ribbon_and_the_band_arc_of_its_colored_record_have_one_fill() -> None:
    records = [_record("a"), _record("b"), _record("c"), _record("d")]
    svg = _svg(records, CircularRibbonOptions(
        comparisons=(_comparison(0, 2, (1, 5_000, 1, 5_000)), _comparison(3, 1, (1, 5_000, 1, 5_000))),
        colored_records=(0, 1),
    ))
    band = _band_fills(svg)
    assert band == {"a": RECORD_HUES[0], "b": RECORD_HUES[1], "c": _gray(4)[2], "d": _gray(4)[3]}
    assert _ribbon_fills(svg) == {("a", "c"): band["a"], ("d", "b"): band["b"]}


@pytest.mark.circular
def test_a_set_color_paints_every_ribbon_and_keeps_the_gray_band() -> None:
    records = [_record("a"), _record("b"), _record("c")]
    svg = _svg(records, CircularRibbonOptions(
        comparisons=(_comparison(0, 2, (1, 5_000, 1, 5_000)),), colored_records=(0, 1), color="#ff0000",
    ))
    assert _ribbon_fills(svg) == {("a", "c"): "#ff0000"}
    assert list(_band_fills(svg).values()) == _gray(3)


@pytest.mark.circular
def test_another_record_order_recolors_no_record() -> None:
    records = [_record("a"), _record("b"), _record("c")]
    ribbons = CircularRibbonOptions(comparisons=(_comparison(0, 1, (1, 5_000, 1, 5_000)),), colored_records=(0, 1, 2))
    in_file_order = _svg(records, ribbons)
    reordered = _svg(records, ribbons, replace(_ONE_CIRCLE, multi_record_positions=("#3@1", "#1@2", "#2@3")))
    assert list(_band_fills(reordered)) == ["c", "a", "b"]
    assert _band_fills(reordered) == _band_fills(in_file_order)
    assert _ribbon_fills(reordered) == _ribbon_fills(in_file_order) == {("a", "b"): RECORD_HUES[0]}


@pytest.mark.circular
@pytest.mark.parametrize("colored", [(0, 1), (1,), (0,)])
def test_swapping_query_and_subject_keeps_a_ribbons_color(colored: tuple[int, ...]) -> None:
    records = [_record("a"), _record("b"), _record("c")]

    def fill(comparison: LinearComparison) -> str:
        (color,) = _ribbon_fills(_svg(records, CircularRibbonOptions(
            comparisons=(comparison,), colored_records=colored
        ))).values()
        return color

    forward = fill(_comparison(0, 1, (1, 5_000, 2_001, 7_000)))
    assert fill(_comparison(1, 0, (2_001, 7_000, 1, 5_000))) == forward
    # Both ends colored: the record earlier in file order gives the color.
    assert forward == record_colors(colored, set_color=None)[min(colored)]


@pytest.mark.circular
def test_a_circle_without_ribbons_keeps_the_gray_band() -> None:
    records = [_record("a"), _record("b"), _record("c")]
    assert list(_band_fills(_svg(records, None)).values()) == _gray(3)


def _genbank(path: Path, *records: SeqRecord) -> RecordInput:
    SeqIO.write(records, path, "genbank")
    return RecordInput(GenBankInputSource(str(path)), cardinality=RecordCardinality.ALL)


def _table(path: Path, *hits: tuple[str, str]) -> str:
    path.write_text("".join(
        f"{query}\t{subject}\t99.0\t5000\t0\t0\t1\t5000\t1\t5000\t1e-50\t900\n" for query, subject in hits
    ), encoding="utf-8")
    return str(path)


@pytest.mark.circular
@pytest.mark.parametrize(
    ("color_genome", "ribbons", "band"),
    [
        (1, {("a.1", "c.1"): RECORD_HUES[0], ("b.1", "c.1"): RECORD_HUES[1]}, ("a.1", "b.1")),
        (2, {("a.1", "c.1"): RECORD_HUES[0], ("b.1", "c.1"): RECORD_HUES[0]}, ("c.1",)),
    ],
)
def test_two_genomes_draw_the_colors_of_the_chosen_genomes_records(
    tmp_path: Path, color_genome: int, ribbons: dict[tuple[str, str], str], band: tuple[str, ...]
) -> None:
    records = [
        _genbank(tmp_path / "one.gb", _record("a.1"), _record("b.1")), _genbank(tmp_path / "two.gb", _record("c.1")),
    ]
    table = _table(tmp_path / "hits.tsv", ("a.1", "c.1"), ("b.1", "c.1"))
    svg = build_request_diagram(CircularDiagramRequest(
        records=tuple(records),
        options=CircularDiagramOptions(ribbons=CircularRibbonOptions(
            blast_files=(table,), color_genome=color_genome, min_length=0
        )),
        layout=_ONE_CIRCLE,
    )).drawing.tostring()
    assert _ribbon_fills(svg) == ribbons
    fills = _band_fills(svg)
    assert {record_id for record_id, fill in fills.items() if fill in RECORD_HUES} == set(band)
    assert fills[band[0]] == RECORD_HUES[0]
