"""Records at 0, 1 and many: GenBank, GFF3 with FASTA, and ``--records_table``, Circular and Linear.

No record is a refusal with a code a user sees, never a crash or an unclassified error. One record draws one
figure. Several records draw one figure per record in a Circular batch (each the figure the record draws alone) and
one figure in a Linear diagram or a Multi-Record Canvas. A one-record Linear diagram draws the same SVG whichever
request form carries the record.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import gbdraw
from gbdraw.api import (
    CircularBatchRequest,
    CircularDiagramRequest,
    GenBankInputSource,
    LinearDiagramRequest,
    LinearMultiRecordOptions,
    RecordCardinality,
    RecordInput,
    plan_request,
    read_records_table,
)
from gbdraw.api.request_render import build_request_diagram
from tests.utils.count_boundaries import (
    assert_cli_refusal,
    coded_refusal,
    drawn,
    record,
    run_cli,
    svg_text,
    svgs,
    write_gff_fasta,
    write_genbank,
)

MODES = ("circular", "linear")


@pytest.fixture
def inputs(tmp_path: Path) -> Path:
    """``empty.gb`` (no record), ``one.gb`` (rec1), ``two.gb`` (rec2), ``three.gb`` (rec1-rec3), the GFF3 and
    FASTA pairs ``none``, ``one`` and ``three``, and the records tables ``rows0`` (header only), ``rows1``
    (one.gb) and ``rows2`` (one.gb, two.gb)."""

    write_genbank(tmp_path / "empty.gb", [])
    write_genbank(tmp_path / "one.gb", [record(1)])
    write_genbank(tmp_path / "two.gb", [record(2)])
    write_genbank(tmp_path / "three.gb", [record(1), record(2), record(3)])
    write_gff_fasta(tmp_path, "none", [])
    write_gff_fasta(tmp_path, "one", [record(1)])
    write_gff_fasta(tmp_path, "three", [record(1), record(2), record(3)])
    (tmp_path / "rows0.tsv").write_text("gbk\n", encoding="utf-8")
    (tmp_path / "rows1.tsv").write_text("gbk\none.gb\n", encoding="utf-8")
    (tmp_path / "rows2.tsv").write_text("gbk\none.gb\ntwo.gb\n", encoding="utf-8")
    return tmp_path


# ----------------------------------------------------------------------------------------------------- 0 records


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize(
    ("args", "phrase"),
    [
        (("--gbk", "empty.gb"), "empty.gb is empty"),
        (("--gff", "none.gff", "--fasta", "none.fa"), "has no feature lines"),
        (("--records_table", "rows0.tsv"), "records table has no data rows"),
    ],
    ids=["genbank", "gff3-fasta", "records-table"],
)
def test_a_cli_input_without_a_record_is_refused_and_writes_nothing(
    inputs: Path, mode: str, args: tuple[str, ...], phrase: str
) -> None:
    result = run_cli(inputs, mode, *args, "-o", "fig", "-f", "svg")
    assert_cli_refusal(result, inputs, phrase)


@pytest.mark.parametrize(
    ("reader", "code"),
    [
        (lambda d: gbdraw.read_genbank(d / "empty.gb"), "NO_RECORDS"),
        (lambda d: gbdraw.read_gff(d / "none.gff", d / "none.fa"), "NO_RECORDS"),
        (lambda d: read_records_table(str(d / "rows0.tsv")), "TABLE_INVALID"),
        (
            lambda d: plan_request(
                CircularDiagramRequest(
                    records=(RecordInput(GenBankInputSource(d / "empty.gb"), cardinality=RecordCardinality.ALL),)
                )
            ),
            "NO_RECORDS",
        ),
    ],
    ids=["read_genbank", "read_gff", "read_records_table", "request-all-of-empty-file"],
)
def test_a_python_input_without_a_record_is_a_coded_refusal(inputs: Path, reader, code: str) -> None:
    assert coded_refusal(lambda: reader(inputs))[1] == code


@pytest.mark.parametrize(
    "call",
    [
        lambda: gbdraw.draw_circular([]),
        lambda: gbdraw.draw_linear([]),
        lambda: gbdraw.draw_linear(
            [], options=gbdraw.LinearOptions(depth_tracks=(gbdraw.DepthTrackOptions(source=()),))
        ),
        lambda: gbdraw.draw_linear(
            [], options=gbdraw.LinearOptions(depth_tracks=(gbdraw.DepthTrackOptions(source="depth.tsv"),))
        ),
        lambda: gbdraw.draw_circular([], record_displays=[gbdraw.RecordDisplayOptions()]),
        lambda: plan_request(CircularDiagramRequest(records=())),
        lambda: plan_request(CircularBatchRequest(records=())),
        lambda: plan_request(LinearDiagramRequest(records=())),
    ],
    ids=[
        "draw_circular", "draw_linear", "draw_linear-depth-no-source", "draw_linear-depth-one-file",
        "draw_circular-record-display", "circular-request", "circular-batch-request", "linear-request",
    ],
)
def test_an_empty_record_list_is_a_coded_refusal(call) -> None:
    """OV-4324: the Python API's empty record list is refused as an empty GenBank file is, under ``NO_RECORDS``, before
    any option or record display is read (an option that needs one value per record would otherwise fail first)."""

    error, code = coded_refusal(call)
    assert code == "NO_RECORDS"
    # One owner of the rule (``gbdraw.api.requests.require_records``): every entry gives its message.
    assert str(error) == "A diagram request requires at least one record input."


# ------------------------------------------------------------------------------------------------ 1 and many


@pytest.mark.circular
@pytest.mark.parametrize(
    ("args", "expected"),
    [
        (("--gbk", "one.gb"), ["fig.svg"]),
        (("--gbk", "three.gb"), ["fig_1.svg", "fig_2.svg", "fig_3.svg"]),
        (("--gbk", "one.gb", "two.gb"), ["fig_1.svg", "fig_2.svg"]),
        (("--gff", "one.gff", "--fasta", "one.fa"), ["fig.svg"]),
        (("--gff", "three.gff", "--fasta", "three.fa"), ["fig_1.svg", "fig_2.svg", "fig_3.svg"]),
        (("--records_table", "rows1.tsv"), ["fig.svg"]),
        (("--records_table", "rows2.tsv"), ["fig_1.svg", "fig_2.svg"]),
        (("--gbk", "one.gb", "--multi_record_canvas"), ["fig.svg"]),
        (("--gbk", "three.gb", "--multi_record_canvas"), ["fig.svg"]),
        (("--gbk", "one.gb", "--one_circle"), ["fig.svg"]),
        (("--gbk", "three.gb", "--one_circle"), ["fig.svg"]),
    ],
    ids=[
        "genbank-1", "genbank-3", "two-files", "gff-1", "gff-3", "table-1", "table-2",
        "canvas-1", "canvas-3", "one-circle-1", "one-circle-3",
    ],
)
def test_circular_writes_one_figure_per_record_unless_records_share_a_canvas(
    inputs: Path, args: tuple[str, ...], expected: list[str]
) -> None:
    result = run_cli(inputs, "circular", *args, "-o", "fig", "-f", "svg")
    assert result.returncode == 0, result.stderr
    assert svgs(inputs) == expected


@pytest.mark.linear
@pytest.mark.parametrize(
    "args",
    [
        ("--gbk", "one.gb"),
        ("--gbk", "three.gb"),
        ("--gbk", "one.gb", "two.gb"),
        ("--gff", "one.gff", "--fasta", "one.fa"),
        ("--gff", "three.gff", "--fasta", "three.fa"),
        ("--records_table", "rows1.tsv"),
        ("--records_table", "rows2.tsv"),
    ],
    ids=["genbank-1", "genbank-3", "two-files", "gff-1", "gff-3", "table-1", "table-2"],
)
def test_linear_writes_one_figure_for_any_number_of_records(inputs: Path, args: tuple[str, ...]) -> None:
    result = run_cli(inputs, "linear", *args, "-o", "fig", "-f", "svg")
    assert result.returncode == 0, result.stderr
    assert svgs(inputs) == ["fig.svg"]


@pytest.mark.parametrize("mode", MODES)
def test_a_one_row_records_table_draws_the_figure_of_its_file(inputs: Path, mode: str) -> None:
    for name, args in (("table", ("--records_table", "rows1.tsv")), ("file", ("--gbk", "one.gb"))):
        assert run_cli(inputs, mode, *args, "-o", name, "-f", "svg").returncode == 0
    assert svg_text(inputs / "table.svg") == svg_text(inputs / "file.svg")


@pytest.mark.circular
def test_each_figure_of_a_circular_batch_is_the_figure_its_record_draws_alone(inputs: Path) -> None:
    """A batch draws each record as its own figure: nothing the other records hold changes it (whole SVG)."""

    assert run_cli(inputs, "circular", "--gbk", "one.gb", "two.gb", "-o", "batch", "-f", "svg").returncode == 0
    for index, name in ((1, "one.gb"), (2, "two.gb")):
        assert run_cli(inputs, "circular", "--gbk", name, "-o", f"alone{index}", "-f", "svg").returncode == 0
        assert svg_text(inputs / f"batch_{index}.svg") == svg_text(inputs / f"alone{index}.svg")


@pytest.mark.circular
def test_a_one_record_canvas_draws_what_the_single_record_figure_draws(inputs: Path) -> None:
    """A Multi-Record Canvas of one record draws the single-record figure. The SVG differs in the record group that
    wraps the canvas's drawing, so the drawn texts and paints are compared, in canvas px. (One circle is its own
    layout, with a record ring and its own default tracks, so it is not compared with the single-record figure.)"""

    assert run_cli(inputs, "circular", "--gbk", "one.gb", "-o", "single", "-f", "svg").returncode == 0
    args = ("--gbk", "one.gb", "--multi_record_canvas", "-o", "canvas", "-f", "svg")
    assert run_cli(inputs, "circular", *args).returncode == 0
    assert drawn(inputs / "canvas.svg") == drawn(inputs / "single.svg")


@pytest.mark.linear
def test_a_one_record_linear_diagram_is_the_same_svg_through_every_request_form(inputs: Path) -> None:
    """One record drawn Linear: the single-record request, a request with a multi-record layout, every record of a
    one-record file, the beginner API and the CLI all draw the same SVG (whole document)."""

    source = GenBankInputSource(inputs / "one.gb")
    forms = {
        "single": LinearDiagramRequest(records=(RecordInput(source),)),
        "layout": LinearDiagramRequest(records=(RecordInput(source),), layout=LinearMultiRecordOptions()),
        "all": LinearDiagramRequest(records=(RecordInput(source, cardinality=RecordCardinality.ALL),)),
    }
    svgs_by_form = {name: build_request_diagram(request).drawing.tostring() for name, request in forms.items()}
    svgs_by_form["draw_linear"] = gbdraw.draw_linear(gbdraw.read_genbank(inputs / "one.gb")).to_svg()
    assert run_cli(inputs, "linear", "--gbk", "one.gb", "-o", "cli", "-f", "svg").returncode == 0
    svgs_by_form["cli"] = svg_text(inputs / "cli.svg").split("?>", 1)[1].strip()
    single = svgs_by_form["single"]
    assert {name: text == single for name, text in svgs_by_form.items()} == dict.fromkeys(svgs_by_form, True)


@pytest.mark.linear
def test_a_linear_record_is_drawn_the_same_alone_and_first_of_several(inputs: Path) -> None:
    """The first record of a several-record Linear figure is drawn where and as the one-record figure draws it,
    when the others are no longer (the canvas width is set by the longest record). Compared are the first record's
    drawn feature paints and definition texts, in canvas px; the figure frame grows with the rows below."""

    assert run_cli(inputs, "linear", "--gbk", "one.gb", "-o", "alone", "-f", "svg").returncode == 0
    assert run_cli(inputs, "linear", "--gbk", "one.gb", "two.gb", "-o", "first", "-f", "svg").returncode == 0
    from tests.utils.svg_figure import read_figure

    def first_record(path: Path) -> tuple[object, ...]:
        figure = read_figure(path)
        paints = tuple(
            (paint.kind, tuple(tuple((round(x, 2), round(y, 2)) for x, y in o) for o in paint.outlines))
            for paint in figure.paints
            if paint.kind == "feature" and paint.record_index in (None, 0)
        )
        texts = tuple(text.text for text in figure.texts_of("definition") if text.record_index in (None, 0))
        return paints, texts

    assert first_record(inputs / "first.svg") == first_record(inputs / "alone.svg")
