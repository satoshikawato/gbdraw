"""Numeric series (depth and GC content) with no input, input without rows, one row or window, and many.

No depth input draws no depth track. A depth file draws a depth track from one row as from many. A record whose
reference the file does not name never draws another record's rows (web/CLAUDE.md R8: "no input" differs from
"input without a cell"). A file without rows is not refused as a reference mismatch. A record shorter than the GC
window still draws its GC content track, in Circular and in Linear.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

import gbdraw
import gbdraw.analysis.depth as depth_module
from gbdraw.analysis.depth import DepthCoverage, DepthFileFormat, clear_depth_tsv_cache, depth_df
from gbdraw.analysis.depth_tracks import DepthRowsAbsent, depth_track_cells
from gbdraw.api import (
    CircularBatchOutputPolicy,
    CircularBatchRequest,
    CircularDiagramRequest,
    GenBankInputSource,
    LinearDiagramRequest,
    RecordCardinality,
    RecordInput,
    RenderOutputRequest,
    render_request,
)
from gbdraw.api.request_render import CircularBatchRenderResult, RequestRenderResult
from gbdraw.api.options import CircularDiagramOptions, CircularMultiRecordOptions, DepthTrackInput, LinearDiagramOptions
from gbdraw.core.record_metadata import RECORD_ORIGIN_ANNOTATION, RecordContent, RecordOrigin
from gbdraw.exceptions import GbdrawError, stated_diagnostic
from tests.utils.count_boundaries import record, run_cli, svg_text, svgs, write_genbank
from tests.utils.svg_figure import DrawnTrack, read_figure

# rec1 rows: 100x over its first half, 1x after.
# The one coded warning of a drawn record its Depth file holds no rows of (``depth_rows_not_found``).
REC2_NO_ROWS = "WARNING: Record rec2 (two.gb): Depth track 1 draws nothing for it: rec1.tsv has no depth rows for this record."
REC1_ROWS = "".join(f"rec1\t{position}\t{100 if position < 1500 else 1}\n" for position in range(1, 3001))


@pytest.fixture
def inputs(tmp_path: Path) -> Path:
    """``one.gb`` (rec1), ``two.gb`` (rec1, rec2; drawn linear) and the depth files ``rec1.tsv`` (rows of rec1
    only), ``row.tsv`` (one row of rec1), ``empty.tsv`` and ``header.tsv`` (no row)."""

    write_genbank(tmp_path / "one.gb", [record(1)])
    write_genbank(tmp_path / "two.gb", [record(1, topology="linear"), record(2, topology="linear")])
    (tmp_path / "rec1.tsv").write_text(REC1_ROWS, encoding="utf-8")
    (tmp_path / "row.tsv").write_text("rec1\t5\t7\n", encoding="utf-8")
    (tmp_path / "empty.tsv").write_text("", encoding="utf-8")
    (tmp_path / "header.tsv").write_text("track type=bedGraph\n", encoding="utf-8")
    return tmp_path


def _tracks(path: Path, slot_id: str) -> list[DrawnTrack]:
    return [track for track in read_figure(path).tracks if track.slot_id == slot_id]


def _filled_height(track: DrawnTrack) -> float:
    """How far the filled paints of ``track`` reach across it (0 for a track that draws no area)."""

    ys = [y for paint in track.paints if paint.fill_opacity > 0 for outline in paint.outlines for _x, y in outline]
    return max(ys) - min(ys) if ys else 0.0


# ------------------------------------------------------------------------------------------------------- depth


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_no_depth_input_draws_no_depth_track(inputs: Path, mode: str) -> None:
    assert run_cli(inputs, mode, "--gbk", "one.gb", "-o", "fig", "-f", "svg").returncode == 0
    assert _tracks(inputs / "fig.svg", "depth") == []


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("depth", ["row.tsv", "rec1.tsv"], ids=["one-row", "many-rows"])
def test_a_depth_file_of_one_row_or_many_draws_a_depth_track(inputs: Path, mode: str, depth: str) -> None:
    result = run_cli(inputs, mode, "--gbk", "one.gb", "--depth_track", depth, "-o", "fig", "-f", "svg")
    assert result.returncode == 0, result.stderr
    tracks = _tracks(inputs / "fig.svg", "depth")
    assert len(tracks) == 1
    assert _filled_height(tracks[0]) > 0


@pytest.mark.linear
def test_a_record_the_depth_file_does_not_name_never_draws_another_records_rows(inputs: Path) -> None:
    """OV-4323: ``rec1.tsv`` names rec1 only; rec2 is drawn too. The figure draws (the file covers some of the
    records); rec1 draws its rows and rec2, which has none in the file, draws no Depth track and is warned of. (A file
    of a single reference still draws on a single record whose ID differs: ``tests/test_depth_input_forms.py`` pins
    that form.)"""

    result = run_cli(inputs, "linear", "--gbk", "two.gb", "--depth_track", "rec1.tsv", "-o", "fig", "-f", "svg")
    assert result.returncode == 0, result.stderr
    tracks = _tracks(inputs / "fig.svg", "depth")
    assert len(tracks) == 1, [track.record_index for track in tracks]
    assert _filled_height(tracks[0]) > 0
    assert result.stderr.splitlines().count(REC2_NO_ROWS) == 1, result.stderr


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_record_drawn_alone_never_draws_rows_its_file_gives_another_record(inputs: Path, mode: str) -> None:
    """rec2 drawn alone (selected by ``#2`` in a records table) from a file of rec1 and rec2, with a depth file of rec1's rows:
    the rows name a record of the input, so rec2 draws none of them, whichever records are drawn."""

    (inputs / "second.tsv").write_text("gbk\trecord_id\ntwo.gb\t#2\n", encoding="utf-8")
    result = run_cli(
        inputs, mode, "--records_table", "second.tsv", "--depth_track", "rec1.tsv", "-o", "fig", "-f", "svg"
    )
    assert result.returncode == 0, result.stderr
    assert _tracks(inputs / "fig.svg", "depth") == []


@pytest.mark.circular
@pytest.mark.parametrize(
    ("args", "figures"),
    [((), ["fig_1.svg", "fig_2.svg"]), (("--multi_record_canvas",), ["fig.svg"])],
    ids=["one-figure-per-record", "canvas"],
)
def test_a_circular_record_the_depth_file_does_not_name_never_draws_another_records_rows(
    inputs: Path, args: tuple[str, ...], figures: list[str]
) -> None:
    """OV-4323 in Circular: each record's own figure (one per record) and one canvas of both. rec1 draws its rows;
    rec2, which the file does not name, draws no Depth track."""

    result = run_cli(inputs, "circular", "--gbk", "two.gb", "--depth_track", "rec1.tsv", *args, "-o", "fig", "-f", "svg")
    assert result.returncode == 0, result.stderr
    tracks = [(figure, track) for figure in figures for track in _tracks(inputs / figure, "depth")]
    assert len(tracks) == 1, tracks
    assert tracks[0][0] == figures[0] and _filled_height(tracks[0][1]) > 0
    assert result.stderr.splitlines().count(REC2_NO_ROWS) == 1, result.stderr


def _render_depth(inputs: Path, mode: str, source: object, prefix: str) -> RequestRenderResult | CircularBatchRenderResult:
    """Render ``two.gb`` (rec1, rec2) with one Depth track of ``source`` through the typed request API: ``linear`` (both
    records stacked), ``batch`` (one Circular figure per record) or ``canvas`` (one Multi-Record Canvas)."""

    records = (RecordInput(GenBankInputSource(inputs / "two.gb"), cardinality=RecordCardinality.ALL),)
    track = DepthTrackInput(source=source)  # type: ignore[arg-type]
    output = RenderOutputRequest(output_prefix=prefix, output_directory=inputs)
    if mode == "linear":
        return render_request(
            LinearDiagramRequest(records=records, options=LinearDiagramOptions(depth_tracks=(track,)), output=output)
        )
    if mode == "batch":
        return render_request(
            CircularBatchRequest(
                records=records,
                options=CircularDiagramOptions(depth_tracks=(track,)),
                output_policy=CircularBatchOutputPolicy(output_prefix=inputs / prefix),
            )
        )
    return render_request(
        CircularDiagramRequest(
            records=records,
            options=CircularDiagramOptions(depth_tracks=(track,)),
            layout=CircularMultiRecordOptions(),
            output=output,
        )
    )


@pytest.mark.parametrize("mode", ["linear", "batch", "canvas"])
def test_a_record_its_file_gives_no_rows_draws_what_a_record_given_no_file_draws(inputs: Path, mode: str) -> None:
    """One file over rec1 and rec2 that names only rec1 draws, byte for byte, the figure of that file bound to
    rec1 with rec2's cell empty (the record-major Depth matrix's null cell): no reserved empty row, no extra legend entry."""

    rows = str(inputs / "rec1.tsv")
    _render_depth(inputs, mode, rows, "file")
    _render_depth(inputs, mode, (rows, None), "cell")
    file_figures = [name for name in svgs(inputs) if name.startswith("file")]
    cell_figures = [name for name in svgs(inputs) if name.startswith("cell")]
    assert len(file_figures) == (2 if mode == "batch" else 1)
    assert [name.replace("file", "cell", 1) for name in file_figures] == cell_figures
    for file_figure, cell_figure in zip(file_figures, cell_figures):
        assert svg_text(inputs / file_figure) == svg_text(inputs / cell_figure), file_figure


@pytest.mark.parametrize("mode", ["linear", "batch", "canvas"])
def test_the_run_reads_a_depth_file_once_for_the_figure_and_its_warning(
    inputs: Path, mode: str, monkeypatch: pytest.MonkeyPatch, request: pytest.FixtureRequest
) -> None:
    """The run summary asks the drawing's owner which records a file has no rows for; it reads the file the drawing read
    (the run's read cache), not the file again."""

    clear_depth_tsv_cache()
    request.addfinalizer(clear_depth_tsv_cache)
    parsed: list[str] = []
    real_parse = depth_module._parse_depth_file

    def counting_parse(resolved_path: str, file_format: DepthFileFormat = "auto") -> DepthCoverage:
        parsed.append(resolved_path)
        return real_parse(resolved_path, file_format)

    monkeypatch.setattr(depth_module, "_parse_depth_file", counting_parse)
    result = _render_depth(inputs, mode, str(inputs / "rec1.tsv"), "file")
    summaries = (
        [item.input_summary for item in result.items]
        if isinstance(result, CircularBatchRenderResult)
        else [result.input_summary]
    )

    assert [len(summary.depth_rows_absent) for summary in summaries] == ([0, 1] if mode == "batch" else [1])
    assert parsed == [str((inputs / "rec1.tsv").resolve())]


def _rows(*references: str) -> pd.DataFrame:
    """Depth rows of ``references`` over positions 1-300 of each: the first at depth 10, the next 20, and so on."""

    return pd.DataFrame(
        [
            (reference, position, 10 * (index + 1))
            for index, reference in enumerate(references)
            for position in range(1, 301)
        ],
        columns=["reference_name", "position", "depth"],
    )


@pytest.mark.parametrize(
    ("references", "input_ids", "outcome"),
    [
        (("rec1", "rec2"), ("rec1", "rec2"), "rec2"),
        (("chr",), ("rec2",), "chr"),
        (("rec1",), ("rec1", "rec2"), "no cell"),
        (("rec1", "chr"), ("rec1", "rec2"), "no cell"),
        (("chrA", "chrB"), ("rec1", "rec2"), "REFERENCE_MISMATCH"),
        ((), ("rec2",), "NO_ROWS"),
    ],
    ids=["named", "renamed-single-reference", "other-input-record", "several-one-input", "several-none-input", "no-rows"],
)
def test_the_rows_a_record_draws(references: tuple[str, ...], input_ids: tuple[str, ...], outcome: str) -> None:
    """The reference rule (``record_depth_reference``) for rec2, drawn alone, whose input files hold ``input_ids``: its
    own rows; else the only reference when the file names no record of the input; else no cell (the null cell of a
    record given no file) when the file names another record of the input; else a coded refusal (several references,
    none of the input; no rows). Each reference has its own depth, so the value tells which rows were drawn."""

    rec2 = record(2, length=300)
    # The origin the request planner keeps on a record it read from a file of ``input_ids``.
    rec2.annotations[RECORD_ORIGIN_ANNOTATION] = RecordOrigin(
        content=RecordContent(rec2),
        source_kind="genbank",
        source_paths=("input.gb",),
        source_record_index=input_ids.index("rec2"),
        source_record_count=len(input_ids),
        source_record_id="rec2",
        source_record_id_unique=True,
        source_record_ids=input_ids,
    )
    options = LinearDiagramOptions(depth_tracks=(DepthTrackInput(source=_rows(*references)),))

    def cells() -> list:
        normalized = depth_track_cells([rec2], options)
        assert normalized is not None
        assert normalized.rows_absent == ((DepthRowsAbsent(0, 0, ""),) if outcome == "no cell" else ())
        return normalized.specs[0]

    if outcome in {"NO_ROWS", "REFERENCE_MISMATCH"}:
        with pytest.raises(GbdrawError) as refused:
            cells()
        assert stated_diagnostic(refused.value) == {"code": "DEPTH_INVALID", "reason": outcome, "seriesIndex": 0}
        return
    row = cells()
    if outcome == "no cell":
        assert row == []
        return
    (spec,) = row
    windows = depth_df(rec2, spec.table, 50, 25, circular=False)
    assert set(windows["depth"]) == {10.0 * (references.index(outcome) + 1)}


@pytest.mark.parametrize("name", ["empty.tsv", "header.tsv"], ids=["empty", "header-only"])
def test_a_depth_file_without_rows_is_not_refused_as_a_reference_mismatch(inputs: Path, name: str) -> None:
    """OV-4325: a file without rows names no reference at all; refusing it as one whose references do not match the record
    (and listing none) misleads. It may draw an empty track or be refused for having no rows, under its code."""

    options = gbdraw.LinearOptions(depth_tracks=(gbdraw.DepthTrackOptions(source=str(inputs / name)),))
    try:
        gbdraw.draw_linear(gbdraw.read_genbank(inputs / "one.gb"), options=options)
    except GbdrawError as error:
        diagnostic = stated_diagnostic(error)
        assert diagnostic is not None and diagnostic.get("code"), error
        assert diagnostic.get("reason") != "REFERENCE_MISMATCH", (diagnostic, str(error))


# ---------------------------------------------------------------------------------------------------------- GC


@pytest.mark.parametrize(("mode", "extra"), [("circular", ()), ("linear", ("--gc",))])
def test_a_record_shorter_than_the_gc_window_draws_its_gc_content(tmp_path: Path, mode: str, extra: tuple[str, ...]) -> None:
    write_genbank(tmp_path / "short.gb", [record(1, length=300)])
    args = ("--gbk", "short.gb", *extra, "-w", "1000", "-s", "100", "-o", "fig", "-f", "svg")
    result = run_cli(tmp_path, mode, *args)
    assert result.returncode == 0, result.stderr
    tracks = _tracks(tmp_path / "fig.svg", "gc_content")
    assert len(tracks) == 1 and tracks[0].paints
