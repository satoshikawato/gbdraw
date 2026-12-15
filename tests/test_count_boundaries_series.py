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
from gbdraw.analysis.depth import depth_df
from gbdraw.exceptions import GbdrawError, stated_diagnostic
from tests.utils.count_boundaries import record, run_cli, write_genbank
from tests.utils.svg_figure import DrawnTrack, read_figure

# rec1 rows: 100x over its first half, 1x after.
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
    """OV-4323: ``rec1.tsv`` names rec1 only; rec2 is drawn too. rec2 has no rows in the file, so it either is refused
    with a code or draws no depth area; it must not draw rec1's rows. (A file of a single reference still draws
    on a single record whose ID differs: ``tests/test_depth_input_forms.py`` pins that form.)"""

    result = run_cli(inputs, "linear", "--gbk", "two.gb", "--depth_track", "rec1.tsv", "-o", "fig", "-f", "svg")
    if result.returncode != 0:
        assert result.returncode == 1 and "ERROR:" in result.stderr, result.stderr
        return
    rec1, rec2 = _tracks(inputs / "fig.svg", "depth")
    assert _filled_height(rec1) > 0
    assert _filled_height(rec2) == pytest.approx(0.0, abs=0.01)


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
    rec2, which the file does not name, draws no depth area."""

    result = run_cli(inputs, "circular", "--gbk", "two.gb", "--depth_track", "rec1.tsv", *args, "-o", "fig", "-f", "svg")
    assert result.returncode == 0, result.stderr
    heights = [_filled_height(track) for figure in figures for track in _tracks(inputs / figure, "depth")]
    assert len(heights) == 2, heights
    assert heights[0] > 0
    assert heights[1] == pytest.approx(0.0, abs=0.01)


def _rows(*references: str) -> pd.DataFrame:
    """Depth rows of ``references``: depth 5 over positions 1-300 of each."""

    return pd.DataFrame(
        [(reference, position, 5) for reference in references for position in range(1, 301)],
        columns=["reference_name", "position", "depth"],
    )


@pytest.mark.parametrize(
    ("references", "drawn", "outcome"),
    [
        (("rec1", "rec2"), ("rec1", "rec2"), "draws"),
        (("chr",), ("rec2",), "draws"),
        (("rec1",), ("rec1", "rec2"), "empty"),
        (("rec1", "chr"), ("rec1", "rec2"), "empty"),
        (("chrA", "chrB"), ("rec1", "rec2"), "REFERENCE_MISMATCH"),
        ((), ("rec2",), "NO_ROWS"),
    ],
    ids=["named", "renamed-single-reference", "other-drawn-record", "several-one-drawn", "several-none-drawn", "no-rows"],
)
def test_the_rows_a_record_draws(references: tuple[str, ...], drawn: tuple[str, ...], outcome: str) -> None:
    """The reference rule at its owner (``depth_df``), for record rec2 drawn among ``drawn``: its own rows; else the
    only reference when the file names no drawn record; else nothing when the file names another drawn record; else
    a coded refusal (several references, none drawn; no rows)."""

    def frame() -> pd.DataFrame:
        return depth_df(record(2, length=300), _rows(*references), 50, 25, circular=False, drawn_record_ids=drawn)

    if outcome in {"draws", "empty"}:
        windows = frame()
        assert windows.empty == (outcome == "empty")
        assert outcome == "empty" or set(windows["depth"]) == {5.0}
        return
    with pytest.raises(GbdrawError) as refused:
        frame()
    assert stated_diagnostic(refused.value) == {"code": "DEPTH_INVALID", "reason": outcome}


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
