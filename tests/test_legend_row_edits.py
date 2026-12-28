"""Python draws and fits Legend row edits and Canvas padding (issue #1427, PR-D).

The config leaves ``objects.legends.row_names``, ``hidden_rows`` and
``row_order`` rename, hide and order Legend rows by key; ``canvas.padding``
adds room per side outside the edge padding. ``--legend_rows FILE`` and
``--canvas_padding TOP,RIGHT,BOTTOM,LEFT`` set them from the CLI, a saved
Session keeps them, and a requested figure size fits the edited Legend and the
padding. How the drawn rows match the Web's executor is pinned by
``tests/fixtures/legend_row_edit_vectors.json``.
"""

from __future__ import annotations

from tests.utils.session_files import read_session_payload
import html
import json
import re
import sys
from pathlib import Path

import pytest

import gbdraw
from gbdraw.api.config import apply_config_overrides
from gbdraw.config.models.canvas import CANVAS_PADDING_PATH
from gbdraw.config.models.objects import LEGEND_HIDDEN_ROWS_PATH, LEGEND_ROW_NAMES_PATH, LEGEND_ROW_ORDER_PATH
from gbdraw.exceptions import ValidationError
from gbdraw.legend.table import rule_row_id
from gbdraw.render.composition import applied_composition_plan
from gbdraw.api.assembly_inputs import CircularAssemblyInputs

INPUTS = Path(__file__).resolve().parent / "test_inputs"
MITO = INPUTS / "HmmtDNA.gbk"
LONG_NAME = "Protein-coding genes of the human mitochondrial genome"
RENAMED = "Protein-coding genes"
PADDING = (10.0, 20.0, 30.0, 40.0)


def _mito() -> list:
    return gbdraw.read_genbank(MITO)


def _draw(mode: str, **options) -> gbdraw.Diagram:
    if mode == "circular":
        return gbdraw.draw_circular(_mito(), options=gbdraw.CircularOptions(**options))
    return gbdraw.draw_linear(_mito(), options=gbdraw.LinearOptions(**options))


def _rows(svg: str) -> list[tuple[str, str | None, str]]:
    """The feature Legend rows of the first feature group: key, display, and text."""

    rows = []
    for match in re.finditer(r'<g ([^>]*data-legend-key="[^"]*"[^>]*)>(.*?)</g>', svg):
        attributes = dict(re.findall(r'([\w:-]+)="([^"]*)"', match[1]))
        text = re.search(r"<text[^>]*>([^<]*)</text>", match[2])
        rows.append((html.unescape(attributes["data-legend-key"]), attributes.get("display"),
                     html.unescape(text[1]) if text else ""))
    return rows


def _composition_metadata(svg: str) -> dict:
    head = svg[svg.index("<svg") : svg.index(">", svg.index("<svg"))]
    found = re.search(r'data-gbdraw-composition="([^"]+)"', head)
    assert found
    return json.loads(html.unescape(found[1]))


def _legend_bounds(diagram: gbdraw.Diagram):
    plan = applied_composition_plan(diagram._drawing)
    return plan, next(placement.final_bounds for placement in plan.placements if placement.role == "legend")


# --- the leaves ---


def test_the_leaves_are_empty_by_default_and_typed_when_set() -> None:
    config = apply_config_overrides(None, None)
    assert (config.objects.legends.row_names, config.objects.legends.hidden_rows, config.objects.legends.row_order) == (
        (), (), ())
    assert config.canvas.padding == (0.0, 0.0, 0.0, 0.0)
    edited = apply_config_overrides(None, {
        LEGEND_ROW_NAMES_PATH: [["CDS", "Genes"]], LEGEND_HIDDEN_ROWS_PATH: ["tRNA"],
        LEGEND_ROW_ORDER_PATH: ["rRNA", "CDS"], CANVAS_PADDING_PATH: [1, 2.5, 0, 4],
    })
    assert edited.objects.legends.row_names == (("CDS", "Genes"),)
    assert edited.objects.legends.hidden_rows == ("tRNA",)
    assert edited.objects.legends.row_order == ("rRNA", "CDS")
    assert edited.canvas.padding == (1.0, 2.5, 0.0, 4.0)


@pytest.mark.parametrize(
    ("path", "value"),
    [
        (LEGEND_ROW_NAMES_PATH, "CDS"),
        (LEGEND_ROW_NAMES_PATH, [["CDS"]]),
        (LEGEND_ROW_NAMES_PATH, [["CDS", " "]]),
        (LEGEND_HIDDEN_ROWS_PATH, "tRNA"),
        (LEGEND_HIDDEN_ROWS_PATH, [""]),
        (LEGEND_ROW_ORDER_PATH, [1]),
        (CANVAS_PADDING_PATH, [1, 2, 3]),
        (CANVAS_PADDING_PATH, [1, 2, 3, -1]),
        (CANVAS_PADDING_PATH, [1, 2, 3, float("inf")]),
        (CANVAS_PADDING_PATH, [True, 2, 3, 4]),
        (CANVAS_PADDING_PATH, "1,2,3,4"),
    ],
)
def test_a_bad_leaf_is_refused_with_its_config_path(path: str, value: object) -> None:
    with pytest.raises(ValidationError) as error:
        apply_config_overrides(None, {path: value})
    assert error.value.diagnostic == {"code": "INPUT_INVALID", "configPath": path}


# --- the drawn rows ---


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_each_edit_kind_is_drawn(mode: str) -> None:
    unedited = _rows(_draw(mode).to_svg())
    keys = [key for key, _display, _text in unedited]
    assert {"CDS", "tRNA"} <= set(keys)
    renamed = _rows(_draw(mode, config_overrides={LEGEND_ROW_NAMES_PATH: [["CDS", "Genes"]]}).to_svg())
    assert ("Genes", None, "Genes") in renamed and all(key != "CDS" for key, _d, _t in renamed)
    hidden = _rows(_draw(mode, config_overrides={LEGEND_HIDDEN_ROWS_PATH: ["tRNA"]}).to_svg())
    assert ("tRNA", "none", "tRNA") in hidden
    order = list(reversed(dict.fromkeys(keys)))
    ordered = _rows(_draw(mode, config_overrides={LEGEND_ROW_ORDER_PATH: order}).to_svg())
    assert list(dict.fromkeys(key for key, _d, _t in ordered)) == order


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_requests_without_the_leaves_draw_as_before(mode: str) -> None:
    """A request with the empty leaves is the request without them: the same bytes."""

    plain = _draw(mode).to_svg()
    empty = _draw(mode, config_overrides={LEGEND_ROW_NAMES_PATH: [], LEGEND_HIDDEN_ROWS_PATH: [],
                                          LEGEND_ROW_ORDER_PATH: [], CANVAS_PADDING_PATH: [0, 0, 0, 0]}).to_svg()
    assert empty == plain
    assert "canvasPadding" not in _composition_metadata(plain)["spacing"]


# --- every row hidden (D-36 A) ---

# Every Legend row of HmmtDNA, by mode.
ALL_ROWS = {
    "circular": ["tRNA", "rRNA", "CDS", "GC content", "GC skew (+)", "GC skew (-)"],
    "linear": ["tRNA", "rRNA", "CDS"],
}


def _all_hidden(mode: str, **options) -> gbdraw.Diagram:
    return _draw(mode, config_overrides={LEGEND_HIDDEN_ROWS_PATH: ALL_ROWS[mode]}, **options)


def _drawn_facts(drawing) -> tuple[str, ...]:
    from gbdraw.legend.row_facts import collect_legend_row_facts

    return tuple(collect_legend_row_facts(drawing, result_index=0, result_name="r")["drawn"])


def _primary_bounds(drawing):
    return next(p.final_bounds for p in applied_composition_plan(drawing).placements if p.role == "primary")


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_legend_with_every_row_hidden_is_drawn_and_takes_no_room(mode: str) -> None:
    """The Legend keeps its hidden rows and records, so the row facts are the rows the SVG holds; the canvas is
    the canvas with no Legend."""

    diagram = _all_hidden(mode)
    svg = diagram.to_svg()
    rows = _rows(svg)
    assert rows and all(display == "none" for _key, display, _text in rows)
    assert 'data-gbdraw-base-display=""' in svg
    assert list(dict.fromkeys(key for key, _d, _t in rows)) == list(_drawn_facts(diagram._drawing))
    assert set(_drawn_facts(diagram._drawing)) == set(ALL_ROWS[mode])
    metadata = _composition_metadata(svg)
    assert metadata["legend"]["localBounds"] == {"x": 0.0, "y": 0.0, "width": 0.0, "height": 0.0}
    assert metadata["legend"]["automaticTranslation"] == [0.0, 0.0]
    no_legend = applied_composition_plan(_draw(mode, legend="none")._drawing)
    plan = applied_composition_plan(diagram._drawing)
    assert plan.canvas_bounds == no_legend.canvas_bounds
    assert [p.role for p in plan.placements] == ["primary"]


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_sized_figure_gives_the_map_the_room_of_a_legend_with_every_row_hidden(mode: str) -> None:
    size = {"figure_width": "250mm"} if mode == "linear" else {"figure_width": "180mm", "figure_height": "180mm"}
    hidden = _primary_bounds(_all_hidden(mode, **size)._drawing)
    shown = _primary_bounds(_draw(mode, **size)._drawing)
    no_legend = _primary_bounds(_draw(mode, legend="none", **size)._drawing)
    assert (hidden.width, hidden.height) == pytest.approx((no_legend.width, no_legend.height))
    assert hidden.width > shown.width


def test_a_multi_record_legend_with_every_row_hidden_is_drawn_and_takes_no_room() -> None:
    from gbdraw.api.diagram import assemble_circular_diagram_from_records

    records = _mito() + gbdraw.read_genbank(INPUTS / "MERS-CoV.gbk")
    hidden = sorted({key for key, _d, _t in _rows(
        assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                legend="right",
                cfg=apply_config_overrides(None, None),
            ),
        )
        .tostring())})

    def draw(legend: str, overrides: dict[str, object] | None = None):
        return assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                legend=legend,
                cfg=apply_config_overrides(None, overrides),
            ),
        )

    drawing = draw("right", {LEGEND_HIDDEN_ROWS_PATH: hidden})
    rows = _rows(drawing.tostring())
    assert rows and all(display == "none" for _key, display, _text in rows)
    assert [key for key, _d, _t in rows] == list(_drawn_facts(drawing))
    assert applied_composition_plan(drawing).canvas_bounds == applied_composition_plan(draw("none")).canvas_bounds


# --- the fit and the composition ---


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_auto_canvas_padding_grows_the_canvas_by_the_padding(mode: str) -> None:
    auto = applied_composition_plan(_draw(mode)._drawing)
    padded_diagram = _draw(mode, config_overrides={CANVAS_PADDING_PATH: list(PADDING)})
    padded = applied_composition_plan(padded_diagram._drawing)
    top, right, bottom, left = PADDING
    assert padded.canvas_bounds.width == pytest.approx(auto.canvas_bounds.width + left + right)
    assert padded.canvas_bounds.height == pytest.approx(auto.canvas_bounds.height + top + bottom)
    assert _composition_metadata(padded_diagram.to_svg())["spacing"]["canvasPadding"] == {
        "top": top, "right": right, "bottom": bottom, "left": left}


def test_a_multi_record_canvas_is_padded_once_and_draws_the_edits() -> None:
    """The grid canvas takes the padding; its record cells keep their own size, and the shared Legend has the edits."""

    from gbdraw.api.diagram import assemble_circular_diagram_from_records

    records = _mito() + gbdraw.read_genbank(INPUTS / "MERS-CoV.gbk")

    def draw(overrides: dict[str, object]):
        return assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                legend="right",
                cfg=apply_config_overrides(None, overrides),
            ),
        )

    plain = applied_composition_plan(draw({}))
    edited_drawing = draw({CANVAS_PADDING_PATH: [30, 60, 30, 90], LEGEND_ROW_NAMES_PATH: [["CDS", "Genes"]],
                           LEGEND_HIDDEN_ROWS_PATH: ["tRNA"]})
    edited = applied_composition_plan(edited_drawing)
    assert edited.canvas_bounds.width == pytest.approx(plain.canvas_bounds.width + 60 + 90)
    assert edited.canvas_bounds.height == pytest.approx(plain.canvas_bounds.height + 30 + 30)
    plain_grid, edited_grid = (next(p.final_bounds for p in plan.placements if p.role == "primary")
                               for plan in (plain, edited))
    assert (edited_grid.width, edited_grid.height) == pytest.approx((plain_grid.width, plain_grid.height))
    assert (edited_grid.min_x - plain_grid.min_x, edited_grid.min_y - plain_grid.min_y) == pytest.approx((90, 30))
    rows = _rows(edited_drawing.tostring())
    assert ("Genes", None, "Genes") in rows and ("tRNA", "none", "tRNA") in rows


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_sized_figure_fits_a_longer_renamed_row_and_the_padding(mode: str) -> None:
    width = 250 * 96 / 25.4
    plain_plan, plain_legend = _legend_bounds(_draw(mode, figure_width="250mm"))
    diagram = _draw(mode, figure_width="250mm", config_overrides={
        LEGEND_ROW_NAMES_PATH: [["CDS", RENAMED]], CANVAS_PADDING_PATH: list(PADDING)})
    plan, legend = _legend_bounds(diagram)
    _top, right, _bottom, left = PADDING
    assert plan.canvas_bounds.width == pytest.approx(width, abs=0.01)
    assert plain_plan.canvas_bounds.width == pytest.approx(width, abs=0.01)
    # The fit measured the renamed row: the Legend is wider, and it and the padding stay inside the canvas.
    assert legend.width > plain_legend.width
    assert plan.content_bounds.width <= width + 1e-6
    assert plan.canvas_bounds.min_x - 1e-6 <= plan.content_bounds.min_x
    assert legend.min_x >= plan.content_bounds.min_x + left - 1e-6
    assert legend.max_x <= plan.content_bounds.max_x - right + 1e-6
    assert RENAMED in diagram.to_svg()


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_refusal_counts_the_renamed_row_and_the_padding(mode: str) -> None:
    def refusal(overrides: dict[str, object]) -> str:
        with pytest.raises(ValidationError) as error:
            _draw(mode, figure_width="60mm", config_overrides=overrides)
        return str(error.value)

    def part(message: str, name: str) -> float:
        found = re.search(rf"{name} ([0-9.]+) mm", message)
        assert found, message
        return float(found[1])

    plain = refusal({})
    edited = refusal({LEGEND_ROW_NAMES_PATH: [["CDS", LONG_NAME]], CANVAS_PADDING_PATH: list(PADDING)})
    assert part(edited, "legend") > part(plain, "legend")
    # The padding part grows by the left and right canvas padding (60 px).
    assert part(edited, "padding") == pytest.approx(part(plain, "padding") + 60 * 25.4 / 96, abs=0.1)


# --- the CLI and the Session ---


def _rows_table(tmp_path: Path, text: str) -> Path:
    path = tmp_path / "rows.tsv"
    path.write_text(text, encoding="utf-8")
    return path


ROWS_TSV = "key\tname\thidden\tposition\nCDS\tGenes\tfalse\t2\ntRNA\t\ttrue\t3\nrRNA\t\t\t1\n"


def _gbdraw(monkeypatch, capsys, *args: str) -> tuple[int, str]:
    """Run the ``gbdraw`` command in this process: its exit status and its standard error."""

    from gbdraw import cli

    monkeypatch.setattr(sys, "argv", ["gbdraw", *args])
    try:
        cli.main()
        status = 0
    except SystemExit as exit_:
        status = int(exit_.code or 0)
    return status, capsys.readouterr().err


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_the_cli_options_draw_the_edits_and_a_saved_session_replays_them(
    mode: str, tmp_path: Path, monkeypatch, capsys
) -> None:
    rows = _rows_table(tmp_path, ROWS_TSV)
    out = tmp_path / "out"
    session = tmp_path / "out.gbdraw"
    status, err = _gbdraw(monkeypatch, capsys, mode, "--gbk", str(MITO), "--legend_rows", str(rows),
                          "--canvas_padding", "10,20,30,40", "-o", str(out), "-f", "svg", "--save_session",
                          "--session_output", str(session))
    assert status == 0, err
    drawn = (tmp_path / "out.svg").read_text(encoding="utf-8")
    assert [key for key, _d, _t in _rows(drawn)][:3] == ["rRNA", "Genes", "tRNA"]
    assert ("tRNA", "none", "tRNA") in _rows(drawn)
    assert _composition_metadata(drawn)["spacing"]["canvasPadding"] == {
        "top": 10.0, "right": 20.0, "bottom": 30.0, "left": 40.0}
    replay = tmp_path / "replay"
    status, err = _gbdraw(monkeypatch, capsys, "render", "--session", str(session), "-o", str(replay), "-f", "svg")
    assert status == 0, err
    assert (tmp_path / "replay.svg").read_text(encoding="utf-8") == drawn


def _row_swatches(svg: str) -> dict[str, tuple[str, str]]:
    """Each feature Legend row's key: its text and its swatch fill."""

    swatches = {}
    for match in re.finditer(r'<g ([^>]*data-legend-key="[^"]*"[^>]*)>(.*?)</g>', svg):
        key = html.unescape(re.search(r'data-legend-key="([^"]*)"', match[1])[1])
        text = re.search(r"<text[^>]*>([^<]*)</text>", match[2])
        fill = re.search(r'fill="([^"]*)"', match[2])
        swatches[key] = (html.unescape(text[1]) if text else "", fill[1] if fill else "")
    return swatches


def test_a_type_row_named_from_the_cli_keeps_its_palette_color_and_replays(tmp_path: Path, monkeypatch, capsys) -> None:
    """``CDS<TAB>Coding`` names the CDS row of a 530-CDS genome as the Web app's rename of that row does (OV-244 (c)):
    the row keeps its key and its palette color, no other row is drawn, and ``render --session`` draws the same SVG."""

    genome = INPUTS / "AP027078.gb"
    status, err = _gbdraw(monkeypatch, capsys, "circular", "--gbk", str(genome), "-o", str(tmp_path / "plain"), "-f", "svg")
    assert status == 0, err
    plain = _row_swatches((tmp_path / "plain.svg").read_text(encoding="utf-8"))
    rows = _rows_table(tmp_path, "key\tname\thidden\tposition\nCDS\tCoding\n")
    session = tmp_path / "named.gbdraw"
    status, err = _gbdraw(monkeypatch, capsys, "circular", "--gbk", str(genome), "--legend_rows", str(rows),
                          "-o", str(tmp_path / "named"), "-f", "svg", "--save_session", "--session_output", str(session))
    assert status == 0, err
    drawn = (tmp_path / "named.svg").read_text(encoding="utf-8")
    named = _row_swatches(drawn)
    assert named["CDS"] == ("Coding", plain["CDS"][1])
    assert {key: row for key, row in named.items() if key != "CDS"} == {key: row for key, row in plain.items() if key != "CDS"}
    status, err = _gbdraw(monkeypatch, capsys, "render", "--session", str(session), "-o", str(tmp_path / "replay"), "-f", "svg")
    assert status == 0, err
    assert (tmp_path / "replay.svg").read_text(encoding="utf-8") == drawn


MARKER_TABLE = "CDS\tproduct\tcytochrome c oxidase subunit I\t#ff0000\tMarker\n"
# The Legend row of the captioned rule, found by its selector, never by its caption ``Marker`` (``rule_row_id``).
MARKER_ROW = rule_row_id(("CDS", "Marker", "#ff0000", "product", "cytochrome c oxidase subunit I"), "CDS")


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize(
    ("rows", "expected"),
    [
        # The type's name names its default row, the "other" row while a captioned rule draws some of its features.
        ("CDS\tCoding\n", {MARKER_ROW: "Marker", "other proteins": "Coding"}),
        # The other row's own name wins (D-23).
        ("CDS\tCoding\nother proteins\tOther coding\n", {MARKER_ROW: "Marker", "other proteins": "Other coding"}),
        # A rule's caption names its row (the written name a key may give) and no type's row: it names no other row.
        ("Marker\tKey genes\n", {MARKER_ROW: "Key genes", "other proteins": "other proteins"}),
        ("Unknown\tCoding\n", {MARKER_ROW: "Marker", "other proteins": "other proteins"}),
    ],
)
def test_a_type_name_names_its_other_row_while_a_captioned_rule_draws_some_of_its_features(
    mode: str, rows: str, expected: dict[str, str], tmp_path: Path, monkeypatch, capsys
) -> None:
    """``--legend_rows CDS<TAB>Coding`` with a captioned rule for one CDS (OV-244 (c), V-OD26): Python draws no CDS row
    then, and the name names the type's "other" row, drawn ``Coding``; the row keeps Python's key as a record. Rows
    are found by their keys; the rule's row by its selector (``MARKER_ROW``), as the Legend keys it."""

    table = tmp_path / "rules.tsv"
    table.write_text(MARKER_TABLE, encoding="utf-8")
    rows_table = _rows_table(tmp_path, "key\tname\thidden\tposition\n" + rows)
    status, err = _gbdraw(monkeypatch, capsys, mode, "--gbk", str(MITO), "-t", str(table), "--legend_rows",
                          str(rows_table), "-o", str(tmp_path / "named"), "-f", "svg")
    assert status == 0, err
    svg = (tmp_path / "named.svg").read_text(encoding="utf-8")
    drawn = {}
    for match in re.finditer(r'<g ([^>]*data-legend-key="[^"]*"[^>]*)>(.*?)</g>', svg):
        attributes = {name: html.unescape(value) for name, value in re.findall(r'([\w:-]+)="([^"]*)"', match[1])}
        key = attributes.get("data-gbdraw-base-data-legend-key", attributes["data-legend-key"])
        text = re.search(r"<text[^>]*>([^<]*)</text>", match[2])
        drawn.setdefault(key, html.unescape(text[1]) if text else "")
    assert "CDS" not in drawn
    assert {key: drawn[key] for key in expected} == expected


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("CDS\tGenes\n", "the first line must be the header"),
        ("key\tname\thidden\tposition\nCDS\t\tmaybe\t\n", "hidden must be true or false"),
        ("key\tname\thidden\tposition\nCDS\t\t\t0\n", "position must be a whole number from 1"),
        ("key\tname\thidden\tposition\nCDS\t\t\t1\ntRNA\t\t\t\n", "give a position on every shown row or on none"),
        ("key\tname\thidden\tposition\nCDS\t\ttrue\t1\ntRNA\t\t\t\n", "give a position on every shown row or on none"),
        ("key\tname\thidden\tposition\nCDS\t\t\t1\ntRNA\t\t\t1\n", "each position must be on one row"),
        ("key\tname\thidden\tposition\nCDS\tA\t\t\nCDS\tB\t\t\n", "each key must be on one row"),
    ],
)
def test_the_cli_refuses_a_bad_rows_table(text: str, message: str, tmp_path: Path, monkeypatch, capsys) -> None:
    rows = _rows_table(tmp_path, text)
    status, err = _gbdraw(monkeypatch, capsys, "linear", "--gbk", str(MITO), "--legend_rows", str(rows),
                          "-o", str(tmp_path / "x"))
    assert status == 2
    assert "--legend_rows" in err and message in err


HEADER = "key\tname\thidden\tposition\n"


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        # A quote is part of a cell: a key and a name are read as written (S1).
        (HEADER + '"5\' leader" region\tLeader\t\t\n', ((('"5\' leader" region', "Leader"),), (), ())),
        (HEADER + 'CDS\t"Genes" (all)\t\t\n', ((("CDS", '"Genes" (all)'),), (), ())),
        # A key is trimmed as the executor trims it, for the name, the hidden flag, and the order alike (N1).
        (HEADER + "CDS \tX\ttrue\t2\n tRNA\t\t\t1\n", ((("CDS", "X"),), ("CDS",), ("tRNA", "CDS"))),
        # Trimmed as JavaScript's trim() trims: U+FEFF and U+3000 too, which str.strip() keeps or not (N1).
        (HEADER + "CDS\ufeff\tX\t\t\n\u3000tRNA\u2028\t\ttrue\t\n", ((("CDS", "X"),), ("tRNA",), ())),
        # A UTF-8 byte order mark (Excel) is skipped (N2).
        ("\ufeff" + HEADER + "CDS\tX\t\t\n", ((("CDS", "X"),), (), ())),
        # A hidden row may leave its position blank while the shown rows have one (OV-2514): the Web's edited order
        # lists the shown rows only.
        (HEADER + "tRNA\t\ttrue\t\nrRNA\t\t\t1\nCDS\tGenes\t\t2\n", ((("CDS", "Genes"),), ("tRNA",), ("rRNA", "CDS"))),
    ],
)
def test_the_rows_table_reads_cells_as_written(text: str, expected: tuple, tmp_path: Path) -> None:
    from gbdraw.cli_utils.common import read_legend_rows_table

    table = read_legend_rows_table(str(_rows_table(tmp_path, text)))
    assert (table.row_names, table.hidden_rows, table.row_order) == expected


@pytest.mark.parametrize(
    ("text", "message"),
    [
        # Two keys equal after trimming are one key (N1).
        (HEADER + "CDS\tX\t\t\nCDS \tY\t\t\n", "each key must be on one row"),
        # A position is written in ASCII digits (N3).
        (HEADER + "CDS\t\t\t\u0661\n", "position must be a whole number from 1"),
    ],
)
def test_the_rows_table_refuses_a_trimmed_duplicate_and_other_digits(text: str, message: str, tmp_path: Path) -> None:
    import argparse

    from gbdraw.cli_utils.common import read_legend_rows_table

    with pytest.raises(argparse.ArgumentTypeError, match=message):
        read_legend_rows_table(str(_rows_table(tmp_path, text)))


@pytest.mark.parametrize("value", ["1,2,3", "1,2,3,-4", "a,b,c,d"])
def test_the_cli_refuses_a_bad_padding(value: str, tmp_path: Path, monkeypatch, capsys) -> None:
    status, err = _gbdraw(monkeypatch, capsys, "circular", "--gbk", str(MITO), "--canvas_padding", value,
                          "-o", str(tmp_path / "x"))
    assert status == 2
    assert "--canvas_padding" in err


def test_a_saved_session_holds_the_new_config_fields_only_when_set(tmp_path: Path, monkeypatch, capsys) -> None:
    """A Session without the edits is the one written before the fields existed (its full config lacks them)."""

    def saved_config(*args: str) -> dict:
        session = tmp_path / f"s{len(args)}.gbdraw"
        status, err = _gbdraw(monkeypatch, capsys, "linear", "--gbk", str(MITO), *args, "-o", str(tmp_path / "o"),
                              "-f", "svg", "--save_session", "--session_output", str(session), "--overwrite")
        assert status == 0, err
        document = read_session_payload(session)
        return document["drawings"][0]["renderRequest"]["diagramOptions"]["config"]

    plain = saved_config()
    assert "padding" not in plain["canvas"]
    assert not {"row_names", "hidden_rows", "row_order"} & set(plain["objects"]["legends"])
    edited = saved_config("--legend_rows", str(_rows_table(tmp_path, ROWS_TSV)), "--canvas_padding", "0,0,5,0")
    assert edited["canvas"]["padding"] == [0.0, 0.0, 5.0, 0.0]
    assert edited["objects"]["legends"]["row_names"] == [["CDS", "Genes"]]
    assert edited["objects"]["legends"]["hidden_rows"] == ["tRNA"]
    assert edited["objects"]["legends"]["row_order"] == ["rRNA", "CDS", "tRNA"]


def _batch_records(path: Path) -> Path:
    """Three records drawn as a batch: rules A and B (both captioned "X") draw in record 2, B alone in record 3."""

    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord

    def record(name: str, products: str) -> SeqRecord:
        rec = SeqRecord(Seq("ATGC" * 1500), id=name, name=name, description="batch")
        rec.annotations.update(molecule_type="DNA", topology="circular")
        for index, product in enumerate(products):
            rec.features.append(SeqFeature(FeatureLocation(100 + 500 * index, 400 + 500 * index, strand=1), type="CDS",
                                           qualifiers={"product": [product], "locus_tag": [f"{name}_{index}"]}))
        return rec

    SeqIO.write([record("p1", "CD"), record("p2", "ABD"), record("p3", "BD")], path, "genbank")
    return path


RULE_B = rule_row_id(("CDS", "X", "#00aa00", "product", "^B$"), "CDS")


@pytest.mark.parametrize(
    ("rows_tsv", "expected"),
    [
        # A numbered name lands on rule B in Result 2 ("X (2)"); Result 3 draws B alone ("X"), and names it too.
        ("X (2)\tY\t\t\n", ("Y", None)),
        ("X (2)\t\ttrue\t\n", ("X", "none")),
        (f'X (2)\t\ttrue\t\n{rule_row_id(("CDS", "X", "#ff0000", "product", "^A$"), "CDS")}\tY\t\t\n', ("X", "none")),
    ],
    ids=["named", "hidden", "hidden-and-another-named"],
)
def test_a_cli_key_lands_on_the_rows_it_names_in_every_result_of_a_batch(
    rows_tsv: str, expected: tuple[str, str | None], tmp_path: Path, monkeypatch, capsys
) -> None:
    gbk = _batch_records(tmp_path / "three.gb")
    colors = tmp_path / "rules.tsv"
    colors.write_text("CDS\tproduct\t^A$\t#ff0000\tX\nCDS\tproduct\t^B$\t#00aa00\tX\n", encoding="utf-8")
    rows = _rows_table(tmp_path, "key\tname\thidden\tposition\n" + rows_tsv)
    session = tmp_path / "out.gbdraw"
    status, err = _gbdraw(monkeypatch, capsys, "circular", "--gbk", str(gbk), "-t", str(colors), "--legend_rows",
                          str(rows), "-o", str(tmp_path / "out"), "-f", "svg", "--session_output", str(session))
    assert status == 0, err
    second, third = ((tmp_path / f"out_{index}.svg").read_text(encoding="utf-8") for index in (2, 3))
    row_b = {key: (text, display) for key, display, text in _rows(second)}
    assert row_b.get(RULE_B, row_b.get("Y")) in {("Y", None), ("X (2)", "none")}
    drawn_b = {key: (text, display) for key, display, text in _rows(third)}
    assert drawn_b.get(RULE_B, drawn_b.get("Y")) == expected
    status, err = _gbdraw(monkeypatch, capsys, "render", "--session", str(session), "-o", str(tmp_path / "replay"),
                          "-f", "svg")
    assert status == 0, err
    for index in (1, 2, 3):
        assert (tmp_path / f"replay_{index}.svg").read_text(encoding="utf-8") == (
            tmp_path / f"out_{index}.svg").read_text(encoding="utf-8")


def test_a_batch_key_that_lands_on_the_same_rows_in_every_result_draws_each_result_once(tmp_path: Path) -> None:
    from gbdraw.legend.table import DrawnLegendTable, LegendRowEdits, LegendTable, batch_legend_row_edits

    def table(*names: str) -> LegendTable:
        legend = LegendTable()
        for name in names:
            legend.add(name, {"type": "solid", "fill": "#000000", "stroke": "none", "width": 0})
        return legend

    edits = LegendRowEdits(names=(("CDS", "Genes"),), hidden=("nowhere",))
    assert batch_legend_row_edits([DrawnLegendTable(table("CDS"), edits), None, DrawnLegendTable(table("CDS"), edits)]) \
        == (None, None, None)
    assert batch_legend_row_edits([DrawnLegendTable(table("CDS"), edits)]) == (None,)
