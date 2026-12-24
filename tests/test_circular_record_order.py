"""The drawn order of several Circular records: the layout's record positions on one circle as on the grid, and
``record_order`` ("by length"), which the planner resolves into those positions once (D-105)."""

from __future__ import annotations

import re

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.api.diagram import build_circular_multi_diagram
from gbdraw.api.options import CircularDiagramOptions, CircularMultiRecordOptions, CircularRecordOrderOptions
from gbdraw.api.request_render import plan_circular_request
from gbdraw.api.requests import (
    CircularBatchOutputPolicy,
    CircularBatchRequest,
    CircularDiagramRequest,
    InMemoryRecordSource,
    RecordInput,
    RecordPresentation,
)
from gbdraw.exceptions import ValidationError


def _record(record_id: str, length: int) -> SeqRecord:
    bases = "".join("G" if index % 4 == 0 else "A" for index in range(length))
    record = SeqRecord(Seq(bases), id=record_id, name=record_id, description=f"{record_id} test record")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "linear"
    record.features = [
        SeqFeature(FeatureLocation(0, length, strand=1), type="source"),
        SeqFeature(FeatureLocation(100, 400, strand=1), type="CDS", qualifiers={"product": [f"{record_id} gene"]}),
    ]
    return record


def _band_order(svg: str) -> list[str]:
    band = svg[svg.index('id="record_band_arcs"'):]
    return re.findall(r'<g data-gbdraw-record-id="([^"]+)" data-gbdraw-record-key="[^"]+" id="record_band_\d+">', band)


# Three records: c is the longest; a and b tie, so by length they keep their file order.
_LENGTHS = (("a", 20_000), ("b", 20_000), ("c", 30_000))


def test_one_circle_draws_its_records_in_the_order_the_positions_give() -> None:
    # Fails before C4 PR-A: one circle drew in request order and ignored the positions the grid reads.
    records = [_record("first", 30_000), _record("second", 20_000)]
    drawing = build_circular_multi_diagram(
        records,
        options=CircularDiagramOptions(),
        layout=CircularMultiRecordOptions(record_layout="one_circle", multi_record_positions=("#2@1", "#1@1")),
    )
    assert _band_order(drawing.tostring()) == ["second", "first"]


def _request(layout: CircularMultiRecordOptions | None, **options: object) -> CircularDiagramRequest:
    return CircularDiagramRequest(
        records=[RecordInput(InMemoryRecordSource(_record(name, length))) for name, length in _LENGTHS],
        options=CircularDiagramOptions(**options),  # type: ignore[arg-type]
        layout=layout,
    )


@pytest.mark.parametrize("record_layout", ["one_circle", "grid"])
def test_by_length_resolves_once_into_positions_longest_first_ties_in_file_order(record_layout: str) -> None:
    plan = plan_circular_request(_request(
        CircularMultiRecordOptions(record_layout=record_layout),  # type: ignore[arg-type]
        record_order=CircularRecordOrderOptions(by="length"),
    ))
    # Rows as the default grid of three records lays them out (two, then one).
    assert plan.layout is not None and plan.layout.multi_record_positions == ("#3@1", "#1@1", "#2@2")
    assert plan.request.layout == plan.layout
    assert plan.request.options.record_order is None


def test_file_order_changes_nothing() -> None:
    layout = CircularMultiRecordOptions(record_layout="one_circle")
    plan = plan_circular_request(_request(layout, record_order=CircularRecordOrderOptions(by="file")))
    assert plan.layout == layout and plan.request.options.record_order is None
    assert plan.request.options == plan_circular_request(_request(layout)).request.options


def test_by_length_is_refused_beside_an_order_the_request_already_gives() -> None:
    with pytest.raises(ValidationError, match="record_order"):
        plan_circular_request(_request(
            CircularMultiRecordOptions(record_layout="one_circle", multi_record_positions=("#2@1", "#1@1", "#3@1")),
            record_order=CircularRecordOrderOptions(by="length"),
        ))
    rows = CircularDiagramRequest(
        records=[
            RecordInput(InMemoryRecordSource(_record(name, length)), presentation=RecordPresentation(grid_row=1))
            for name, length in _LENGTHS
        ],
        options=CircularDiagramOptions(record_order=CircularRecordOrderOptions(by="length")),
        layout=CircularMultiRecordOptions(),
    )
    with pytest.raises(ValidationError, match="record_order"):
        plan_circular_request(rows)


def test_by_length_is_refused_for_separate_diagrams() -> None:
    from gbdraw.api.request_render import plan_circular_batch_request

    request = CircularBatchRequest(
        records=[RecordInput(InMemoryRecordSource(_record(name, length))) for name, length in _LENGTHS],
        options=CircularDiagramOptions(record_order=CircularRecordOrderOptions(by="length")),
        output_policy=CircularBatchOutputPolicy(output_prefix="out", formats=("svg",)),
    )
    with pytest.raises(ValidationError, match="record_order"):
        plan_circular_batch_request(request)


def test_record_order_takes_file_or_length_only() -> None:
    with pytest.raises(ValidationError, match="record_order"):
        CircularRecordOrderOptions(by="size")  # type: ignore[arg-type]


def _three_records_file(tmp_path) -> str:
    source = tmp_path / "three.gb"
    SeqIO.write([_record(name, length) for name, length in _LENGTHS], source, "genbank")
    return str(source)


def test_the_cli_orders_by_length_and_its_session_stores_positions_and_replays_the_same_svg(tmp_path) -> None:
    from gbdraw.circular import circular_main
    from tests.utils.session_files import read_session_payload

    source = _three_records_file(tmp_path)
    circular_main([
        "--gbk", source, "--one_circle", "--record_order", "length",
        "-o", str(tmp_path / "length"), "-f", "svg", "--save_session",
    ])
    svg = (tmp_path / "length.svg").read_text(encoding="utf-8")
    assert _band_order(svg) == ["c", "a", "b"]
    request = read_session_payload(tmp_path / "length.gbdraw")["drawings"][0]["renderRequest"]
    assert request["layout"]["multiRecordPositions"] == ["#3@1", "#1@1", "#2@2"]
    assert "recordOrder" not in request["diagramOptions"]
    circular_main(["--session", str(tmp_path / "length.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])
    assert (tmp_path / "replay.svg").read_bytes() == (tmp_path / "length.svg").read_bytes()


def test_the_cli_draws_one_circle_in_the_order_multi_record_position_gives(tmp_path) -> None:
    from gbdraw.circular import circular_main

    source = _three_records_file(tmp_path)
    circular_main([
        "--gbk", source, "--one_circle", "--multi_record_position", "#2@1", "--multi_record_position", "#3@1",
        "--multi_record_position", "#1@1", "-o", str(tmp_path / "placed"), "-f", "svg",
    ])
    assert _band_order((tmp_path / "placed.svg").read_text(encoding="utf-8")) == ["b", "c", "a"]


def test_the_cli_refuses_record_order_beside_multi_record_position(tmp_path) -> None:
    from gbdraw.circular import circular_main

    with pytest.raises(ValidationError, match="record_order length cannot be combined with multi_record_position or"):
        circular_main([
            "--gbk", _three_records_file(tmp_path), "--one_circle", "--record_order", "length",
            "--multi_record_position", "#1@1", "--multi_record_position", "#2@1", "--multi_record_position", "#3@1",
            "-o", str(tmp_path / "refused"), "-f", "svg",
        ])
    assert not (tmp_path / "refused.svg").exists()


@pytest.mark.parametrize("layout_args", [[], ["--multi_record_canvas"], ["--one_circle"]])
def test_by_length_of_one_drawn_record_draws_the_figure_without_the_option(tmp_path, layout_args: list[str]) -> None:
    # Fails before D-109 (a1): one drawn record was refused, though it is already in length order.
    from gbdraw.circular import circular_main

    source = tmp_path / "one.gb"
    SeqIO.write([_record("solo", 20_000)], source, "genbank")
    for name, extra in (("plain", []), ("length", ["--record_order", "length"])):
        circular_main(["--gbk", str(source), *layout_args, *extra, "-o", str(tmp_path / name), "-f", "svg"])
    assert (tmp_path / "length.svg").read_bytes() == (tmp_path / "plain.svg").read_bytes()


def _records_table(tmp_path, columns: tuple[str, ...], values: dict[str, tuple[str, ...]]) -> str:
    source = _three_records_file(tmp_path)
    lines = ["\t".join(("gbk", "record_id", *columns))]
    for index, (name, _length) in enumerate(_LENGTHS):
        lines.append("\t".join((source, name, *(values[column][index] for column in columns))))
    table = tmp_path / "records.tsv"
    table.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(table)


@pytest.mark.parametrize(
    ("columns", "values"),
    [
        (("order",), {"order": ("3", "1", "2")}),
        (("row", "column"), {"row": ("1", "1", "2"), "column": ("1", "2", "1")}),
    ],
    ids=["order", "column"],
)
def test_the_cli_refuses_by_length_beside_a_records_table_that_gives_the_order(
    tmp_path, columns: tuple[str, ...], values: dict[str, tuple[str, ...]]
) -> None:
    # Fails before D-109 (d): the order column was silently overridden by length, and the message named no columns.
    from gbdraw.circular import circular_main

    table = _records_table(tmp_path, columns, values)
    with pytest.raises(ValidationError, match="records table's order, row or column values"):
        circular_main([
            "--records_table", table, "--one_circle", "--record_order", "length",
            "-o", str(tmp_path / "refused"), "-f", "svg",
        ])
    assert not (tmp_path / "refused.svg").exists()


def test_the_cli_orders_a_records_table_without_order_row_or_column_by_length(tmp_path) -> None:
    from gbdraw.circular import circular_main

    table = _records_table(tmp_path, (), {})
    circular_main([
        "--records_table", table, "--one_circle", "--record_order", "length", "-o", str(tmp_path / "length"),
        "-f", "svg",
    ])
    assert _band_order((tmp_path / "length.svg").read_text(encoding="utf-8")) == ["c", "a", "b"]


@pytest.mark.parametrize(
    ("layout_args", "table_column"),
    [
        (["--one_circle", "--multi_record_position", "#1@1"], None),
        (["--multi_record_canvas", "--multi_record_position", "#1@1"], None),
        (["--one_circle"], "order"),
        (["--multi_record_canvas"], "row"),
    ],
    ids=["one-circle-position", "canvas-position", "table-order", "table-row"],
)
def test_by_length_of_one_drawn_record_is_refused_beside_an_order_already_given(
    tmp_path, layout_args: list[str], table_column: str | None
) -> None:
    # Fails before review r2 MED-1: the one-record no-op ran before the refusal, so the given order was overridden.
    from gbdraw.circular import circular_main

    source = tmp_path / "one.gb"
    SeqIO.write([_record("solo", 20_000)], source, "genbank")
    if table_column is None:
        inputs = ["--gbk", str(source)]
    else:
        table = tmp_path / "one.tsv"
        table.write_text(f"gbk\trecord_id\t{table_column}\n{source}\tsolo\t1\n", encoding="utf-8")
        inputs = ["--records_table", str(table)]
    with pytest.raises(ValidationError, match="record_order length cannot be combined with multi_record_position or"):
        circular_main([*inputs, *layout_args, "--record_order", "length", "-o", str(tmp_path / "refused"), "-f", "svg"])
    assert not (tmp_path / "refused.svg").exists()
