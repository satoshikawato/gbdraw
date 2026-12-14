"""Scale marks keep a gap of one mark width (OV-4102), and a closing circle keeps it at its origin (OV-4116)."""

from __future__ import annotations

import logging
import math
import re
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.core.numeric import first_round_multiple, scale_mark_interval
from gbdraw.labels.label_style import scale_label_stride
from gbdraw.svg.circular_ticks import (
    CircularMarkRing,
    circular_scale_marks,
    get_circular_tick_intervals,
    get_circular_tick_path_radius_bounds,
)
from tests.utils.svg_figure import DrawnText, read_figure
from tests.utils.svg_figure_checks import figure_violations, mark_gap_violations

MG1655 = 4_641_652
RADIUS = 390.0
WIDTH = 2.0


def _marks(total_len: int, interval: int | None, *, radius: float = RADIUS, width: float = WIDTH, closes: bool = True):
    ring = CircularMarkRing(radius, total_len, "tuckin", True, "legacy", None, width, radius, 75_000)
    return circular_scale_marks(ring, interval, scale_length=total_len, extent=total_len, closes=closes)


def _inner_radius(total_len: int) -> float:
    return get_circular_tick_path_radius_bounds(
        RADIUS, total_len, "large", "tuckin", True, tick_side="legacy", length_threshold=75_000
    )[0]


def _corner_gap(inner_px: float, step: int, total_len: int) -> float:
    half = min(math.pi, 2.0 * math.pi * step / total_len) / 2.0
    return 2.0 * inner_px * math.sin(half) - WIDTH * math.cos(half)


@pytest.mark.parametrize(
    ("first_fit", "expected"), [(1, 1), (2, 2), (3, 5), (5, 5), (6, 10), (11, 20), (21, 50), (51, 100)]
)
def test_first_round_multiple_steps_one_two_five(first_fit: int, expected: int) -> None:
    assert first_round_multiple(lambda multiple: multiple >= first_fit) == expected


def test_scale_label_stride_keeps_its_steps() -> None:
    gaps = {1: 0.0, 2: 0.0, 5: 100.0}
    assert scale_label_stride(lambda stride: gaps.get(stride, 1000.0), 10.0) == 5


def test_scale_mark_interval_keeps_an_interval_at_exactly_two_widths() -> None:
    # Linear: marks 2 px wide, 2 px of line per 100 bases: a pitch of exactly two widths leaves a gap of one width.
    def gap(step: int) -> float:
        return 2.0 * 2.0 * step / 100 - 2.0

    assert scale_mark_interval(100, 10_000, gap, 2.0) == 100
    # Just below two widths the next round step is drawn.
    assert scale_mark_interval(99, 10_000, gap, 2.0) == 198


@pytest.mark.parametrize(("asked", "drawn"), [(100, 10_000), (1_000, 10_000), (5_000, 10_000), (20_000, 20_000)])
def test_circular_typed_interval_steps_until_marks_keep_one_width(asked: int, drawn: int) -> None:
    marks = _marks(MG1655, asked)
    assert marks.interval == drawn
    inner = _inner_radius(MG1655)
    assert _corner_gap(inner, marks.interval, MG1655) >= WIDTH
    steps = [scale * step for scale in (1, 10, 100, 1000) for step in (1, 2, 5)]
    multiple = steps.index(marks.interval // asked)
    if multiple:  # The round step before it would leave less than one width.
        assert _corner_gap(inner, asked * steps[multiple - 1], MG1655) < WIDTH


def test_circular_auto_interval_is_drawn_as_asked_off_the_wrap() -> None:
    asked, _ = get_circular_tick_intervals(MG1655)
    assert tuple(_marks(MG1655, None)) == (asked, MG1655)


def test_circular_mark_before_the_origin_is_left_out_when_it_meets_the_origin_mark() -> None:
    # 95,141,156 bp at Auto 5 Mbp: the mark at 95,000,000 stands 0.68 px short of one width from the mark at 0.
    length = 95_141_156
    marks = _marks(length, None)
    assert marks.interval == 5_000_000
    assert marks.end == 95_000_000
    assert list(range(0, marks.end, marks.interval))[-1] == 90_000_000


def test_circular_mark_before_the_origin_stays_on_a_shared_circle_and_with_room() -> None:
    length = 95_141_156
    assert _marks(length, None, closes=False).end == length
    assert _marks(96_000_000, None).end == 96_000_000


def test_circular_ring_without_marks_keeps_the_asked_interval() -> None:
    ring = CircularMarkRing(RADIUS, MG1655, "tuckin", True, "none", None, WIDTH, RADIUS, 75_000)
    marks = circular_scale_marks(ring, 100, scale_length=MG1655, extent=MG1655, closes=True)
    assert tuple(marks) == (100, MG1655)


def test_only_a_typed_interval_drawn_wider_is_a_warning_fact() -> None:
    from gbdraw.render.group_content import ScaleMarksThinned

    # Auto (no typed interval, or a non-positive one the scale reads as Auto) names no interval the user asked for.
    assert ScaleMarksThinned.of(None, 50_000, 200_000) is None
    assert ScaleMarksThinned.of(0, 50_000, 200_000) is None
    assert ScaleMarksThinned.of(5_000, 5_000, 200_000) is None
    assert ScaleMarksThinned.of(5_000, 10_000, 200_000) == ScaleMarksThinned(5_000, 10_000)
    # An interval the length stop of ``scale_mark_interval`` gave (drawn >= length) is not reported.
    assert ScaleMarksThinned.of(10, 200, 150) is None
    assert ScaleMarksThinned.of(10, 200, 200) is None


# The warning: one per record, on every surface (CLI WARNING line, API summary, Web reply, Session replay).
# A source record with more than one drawn record names the drawn region of the interval.
_THINNED = re.compile(
    r"(?:The scale ruler|Record (?P<record>\S+) \((?P<file>\S+)\): the scale) draws its marks every (?P<drawn>[\d,]+) bp"
    r"(?: in (?P<region>[\d,]+\.\.[\d,]+))?, not every (?P<asked>[\d,]+) bp, "
    r"so that neighbouring marks keep a gap of one mark width\."
)


def _gbk(tmp_path: Path, record_id: str = "THIN0001.1", length: int = 200_000, file_name: str | None = None) -> Path:
    record = SeqRecord(Seq("ATGC" * (length // 4)), id=record_id, name=record_id, description=f"{record_id} test")
    record.annotations["molecule_type"] = "DNA"
    record.features.append(SeqFeature(FeatureLocation(1_000, 2_000, strand=1), type="CDS", qualifiers={"product": ["p"]}))
    path = tmp_path / (file_name or f"{record_id}.gb")
    SeqIO.write([record], path, "genbank")
    return path


def _thinned_warnings(caplog: pytest.LogCaptureFixture) -> list[tuple[str | None, int, int]]:
    """Each scale warning logged: its record (``None``: the scale ruler), the interval drawn and the one asked."""

    return [(record_id, drawn, asked) for record_id, _file, drawn, asked in _thinned_warnings_by_file(caplog)]


def _thinned_warnings_by_file(caplog: pytest.LogCaptureFixture) -> list[tuple[str | None, str | None, int, int]]:
    """Each scale warning logged: its record and file (``None``: the scale ruler), the interval drawn and the one
    asked."""

    found = []
    for item in caplog.records:
        match = _THINNED.fullmatch(item.getMessage())
        if item.levelno == logging.WARNING and match:
            found.append((
                match["record"], match["file"], int(match["drawn"].replace(",", "")),
                int(match["asked"].replace(",", "")),
            ))
    return found


def _is_round_multiple(drawn: int, asked: int) -> bool:
    return drawn % asked == 0 and drawn // asked in {scale * step for scale in (1, 10, 100, 1000) for step in (1, 2, 5)}


def test_circular_cli_warns_once_of_a_thinned_typed_interval(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    from gbdraw.circular import circular_main

    caplog.set_level(logging.WARNING)
    circular_main(["--gbk", str(_gbk(tmp_path)), "--scale_interval", "100", "-o", str(tmp_path / "c"), "-f", "svg"])
    ((record_id, drawn, asked),) = _thinned_warnings(caplog)
    assert (record_id, asked) == ("THIN0001.1", 100)
    assert drawn > asked and _is_round_multiple(drawn, asked)



def test_circular_cli_warns_of_each_figure_of_one_record_drawn_at_another_scale(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """Two figures of one run that draw two regions of one record at other scales each write their own warning: the
    run log writes a warning once per input and text, so the second figure's interval is not dropped."""
    from gbdraw.circular import circular_main

    source = _gbk(tmp_path, "WIN1.1", file_name="w.gb")
    table = tmp_path / "records.tsv"
    table.write_text(f"gbk\tregion\n{source}\t1-150000\n{source}\t1-20000\n", encoding="utf-8")
    caplog.set_level(logging.WARNING)
    circular_main(["--records_table", str(table), "--scale_interval", "10", "-o", str(tmp_path / "c"), "-f", "svg"])
    assert sorted(path.name for path in tmp_path.glob("c_*.svg")) == ["c_1.svg", "c_2.svg"]
    assert _thinned_warnings(caplog) == [("WIN1.1", 500, 10), ("WIN1.1", 50, 10)]

def test_circular_cli_warns_nothing_at_auto_or_a_sparse_interval(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    from gbdraw.circular import circular_main

    caplog.set_level(logging.WARNING)
    path = str(_gbk(tmp_path))
    circular_main(["--gbk", path, "-o", str(tmp_path / "auto"), "-f", "svg"])
    circular_main(["--gbk", path, "--scale_interval", "50000", "-o", str(tmp_path / "sparse"), "-f", "svg"])
    assert _thinned_warnings(caplog) == []


def test_circular_multi_record_canvas_warns_once_per_thinned_record(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # Records on one canvas, each on its own circle: each record's slot is copied into its record group.
    from gbdraw.circular import circular_main

    caplog.set_level(logging.WARNING)
    paths = [str(_gbk(tmp_path, "THIN0001.1")), str(_gbk(tmp_path, "THIN0002.1", 40_000))]
    command = ["--gbk", *paths, "--multi_record_canvas", "--scale_interval", "100", "-o", str(tmp_path / "c")]
    circular_main([*command, "-f", "svg"])
    warned = _thinned_warnings(caplog)
    assert sorted(record_id for record_id, _drawn, _asked in warned) == ["THIN0001.1", "THIN0002.1"]
    assert all(asked == 100 and drawn > asked and _is_round_multiple(drawn, asked) for _id, drawn, asked in warned)


@pytest.mark.parametrize(("extra", "subject"), [((), None), (("--ruler_on_axis", "--track_layout", "above"), "THIN0001.1")])
def test_linear_ruler_cli_warns_once_of_a_thinned_typed_interval(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, extra: tuple[str, ...], subject: str | None
) -> None:
    from gbdraw.linear import linear_main

    caplog.set_level(logging.WARNING)
    path = str(_gbk(tmp_path))
    command = ["--gbk", path, "--scale_style", "ruler", *extra, "-f", "svg"]
    linear_main([*command, "--scale_interval", "10", "-o", str(tmp_path / "dense")])
    ((record_id, drawn, asked),) = _thinned_warnings(caplog)
    assert (record_id, asked) == (subject, 10)
    assert drawn > asked and _is_round_multiple(drawn, asked)
    # The ruler under the records is the group "length_bar"; the axis ruler's marks are paint of the features slot.
    figure = read_figure((tmp_path / "dense.svg").read_text(encoding="utf-8"))
    ruler = (lambda paint: paint.key == "length_bar") if subject is None else (lambda paint: paint.kind == "track")
    assert sum(map(ruler, figure.paints)) > 2
    assert mark_gap_violations(figure, mode="linear", paints=ruler) == ()
    caplog.clear()
    linear_main([*command, "-o", str(tmp_path / "auto")])
    assert _thinned_warnings(caplog) == []


def test_linear_axis_ruler_warns_once_per_thinned_record(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    from gbdraw.linear import linear_main

    caplog.set_level(logging.WARNING)
    paths = [str(_gbk(tmp_path, "THIN0001.1")), str(_gbk(tmp_path, "THIN0002.1", 150_000))]
    command = ["--gbk", *paths, "--scale_style", "ruler", "--ruler_on_axis", "--track_layout", "above"]
    linear_main([*command, "--scale_interval", "10", "-o", str(tmp_path / "dense"), "-f", "svg"])
    assert sorted(record_id for record_id, _drawn, _asked in _thinned_warnings(caplog)) == ["THIN0001.1", "THIN0002.1"]


def test_a_window_its_length_stops_reports_no_interval(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """A window whose interval the length stop of ``scale_mark_interval`` gave (the interval reaches the window's
    length) has no interval to report: its source record warns of the interval its long window draws, in that
    window, whichever window comes first."""
    from gbdraw.linear import linear_main

    caplog.set_level(logging.WARNING)
    path = str(_gbk(tmp_path, "WIN1.1"))
    command = [
        "--gbk", path, "--scale_style", "ruler", "--ruler_on_axis", "--track_layout", "above", "--scale_interval", "10",
        "-f", "svg",
    ]
    short, long = ["--region", "WIN1.1:1-150"], ["--region", "WIN1.1:1-100000"]
    reported = []
    for name, windows in (("short_first", [*short, *long]), ("long_first", [*long, *short])):
        caplog.clear()
        linear_main([*command, *windows, "-o", str(tmp_path / name)])
        ((record_id, drawn, asked),) = _thinned_warnings(caplog)
        assert (record_id, asked) == ("WIN1.1", 10)
        assert f"every {drawn:,} bp in 1..100,000, not every 10 bp" in caplog.text
        reported.append(drawn)
    # The 150 bp window stops at 200 bp, its length stop; the long window draws a wider interval.
    assert reported[0] == reported[1] > 200 and _is_round_multiple(reported[0], 10)


def test_windows_drawing_other_intervals_name_each_in_one_warning() -> None:
    """The windows of one source record warn once, and the warning names every interval they draw with its window."""
    from gbdraw.api.input_summary import SCALE_MARKS_THINNED, InputSummary, RecordInputSummary, input_warnings
    from gbdraw.render.group_content import DrawnScaleMarksThinned, ScaleMarksThinned

    subject = ("file record", "0", "", "w.gb")
    windows = tuple(
        RecordInputSummary(
            index, "WIN1.1", "w.gb", ("w.gb",), 0, 1, length, 200_000, (1, length), (), source_subject=subject
        )
        for index, length in enumerate((100_000, 20_000, 50_000))
    )
    summary = InputSummary(
        windows,
        scale_marks_thinned=(
            DrawnScaleMarksThinned(0, ScaleMarksThinned(10, 2_000)),
            DrawnScaleMarksThinned(1, ScaleMarksThinned(10, 500)),
            DrawnScaleMarksThinned(2, ScaleMarksThinned(10, 2_000)),
        ),
    )
    assert [item.message for item in input_warnings(summary) if item.code == SCALE_MARKS_THINNED] == [
        "Record WIN1.1 (w.gb): the scale draws its marks every 500 bp in 1..20,000 and every 2,000 bp in 1..50,000 "
        "and every 2,000 bp in 1..100,000, not every 10 bp, so that neighbouring marks keep a gap of one mark width."
    ]
    # A source record drawn once names no region: the interval is that of its one drawn record.
    once = InputSummary(windows[:1], scale_marks_thinned=summary.scale_marks_thinned[:1])
    assert [item.message for item in input_warnings(once) if item.code == SCALE_MARKS_THINNED] == [
        "Record WIN1.1 (w.gb): the scale draws its marks every 2,000 bp, not every 10 bp, so that neighbouring marks "
        "keep a gap of one mark width."
    ]


@pytest.mark.parametrize(
    ("typed", "intervals"),
    [
        (100, "every 500 bp in 1..150,000"),
        (10, "every 100 bp in 1..20,000 and every 500 bp in 1..150,000"),
    ],
)
@pytest.mark.parametrize("long_first", [True, False])
def test_a_record_drawn_twice_names_the_region_of_each_interval(
    tmp_path: Path, typed: int, intervals: str, long_first: bool
) -> None:
    """A source record drawn twice on one canvas names the drawn region of each interval: the circle that keeps the
    typed interval is not spoken for (the warning is true of every drawn record), whichever comes first."""
    from gbdraw.api import CircularDiagramOptions, CircularDiagramRequest, CircularMultiRecordOptions
    from gbdraw.api import GenBankInputSource, RecordInput, RenderOutputRequest, render_request
    from gbdraw.api.input_summary import SCALE_MARKS_THINNED, input_warnings
    from gbdraw.io.regions import RecordWindow

    source = GenBankInputSource(_gbk(tmp_path, "WIN1.1", file_name="w.gb"))
    windows = [RecordInput(source=source, windows=(RecordWindow(1, end),)) for end in (150_000, 20_000)]
    request = CircularDiagramRequest(
        records=tuple(windows if long_first else reversed(windows)),
        options=CircularDiagramOptions(config_overrides={"objects.scale.interval": typed}),
        layout=CircularMultiRecordOptions(),
        grouping="grid",
        output=RenderOutputRequest(output_prefix="grid", formats=("svg",), output_directory=tmp_path / "grid"),
    )
    summary = render_request(request).input_summary
    assert [item.message for item in input_warnings(summary) if item.code == SCALE_MARKS_THINNED] == [
        f"Record WIN1.1 (w.gb): the scale draws its marks {intervals}, not every {typed:,} bp, so that neighbouring "
        "marks keep a gap of one mark width."
    ]


def test_records_of_one_id_in_two_files_warn_each(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    """A warning is the drawn record's, known by its place in its files, not by its id: two files of one id warn
    twice, on one canvas of Circular records and in a Linear figure."""
    from gbdraw.circular import circular_main
    from gbdraw.linear import linear_main

    caplog.set_level(logging.WARNING)
    first = str(_gbk(tmp_path, "DUP1.1", 200_000, "a.gb"))
    circular_main([
        "--gbk", first, str(_gbk(tmp_path, "DUP1.1", 40_000, "b.gb")), "--multi_record_canvas", "--scale_interval",
        "100", "-o", str(tmp_path / "c"), "-f", "svg",
    ])
    warned = _thinned_warnings_by_file(caplog)
    assert sorted((record_id, file) for record_id, file, _drawn, _asked in warned) == [
        ("DUP1.1", "a.gb"), ("DUP1.1", "b.gb")
    ]
    # Each circle draws its own interval: the 40 kbp circle is the larger at the same canvas.
    assert len({drawn for _id, _file, drawn, _asked in warned}) == 2
    caplog.clear()
    linear_main([
        "--gbk", first, str(_gbk(tmp_path, "DUP1.1", 150_000, "c.gb")), "--scale_style", "ruler", "--ruler_on_axis",
        "--track_layout", "above", "--scale_interval", "10", "-o", str(tmp_path / "l"), "-f", "svg",
    ])
    assert sorted(file for _id, file, _drawn, _asked in _thinned_warnings_by_file(caplog)) == ["a.gb", "c.gb"]


@pytest.mark.parametrize("wrap", [(), ("--wrap_length", "50000")])
def test_linear_axis_ruler_room_is_that_of_the_drawn_marks(tmp_path: Path, wrap: tuple[str, ...]) -> None:
    """The figure keeps room for the axis ruler numbers it draws, not for those of the typed interval: a typed 100
    and a typed 500 both draw every 500 bp, and their figures are the same."""
    from gbdraw.linear import linear_main

    command = ["--gbk", str(_gbk(tmp_path)), "--scale_style", "ruler", "--ruler_on_axis", "--track_layout", "above"]
    for interval in ("100", "500"):
        linear_main([*command, *wrap, "--scale_interval", interval, "-o", str(tmp_path / interval), "-f", "svg"])
    dense, drawn = ((tmp_path / f"{name}.svg").read_text(encoding="utf-8") for name in ("100", "500"))
    assert dense == drawn



@pytest.mark.parametrize("wrap", [(), ("--wrap_length", "50000")])
def test_linear_axis_ruler_numbers_keep_apart(tmp_path: Path, wrap: tuple[str, ...]) -> None:
    """The axis ruler numbers every n-th mark as the ruler under the records does (``scale_label_stride``, OV-4117):
    no two numbers overlap, in one row or each of the wrap rows, and every mark keeps its line."""
    from gbdraw.linear import linear_main

    command = ["--gbk", str(_gbk(tmp_path)), "--scale_style", "ruler", "--ruler_on_axis", "--track_layout", "above"]
    linear_main([*command, *wrap, "--scale_interval", "10", "-o", str(tmp_path / "dense"), "-f", "svg"])
    figure = read_figure((tmp_path / "dense.svg").read_text(encoding="utf-8"))

    def number(text: DrawnText) -> bool:  # the axis ruler's numbers are unmarked texts of the features slot
        return text.kind == "unmarked" and text.key.endswith("_features")

    numbers = [text for text in figure.texts if number(text)]
    marks = [paint for paint in figure.paints if paint.kind == "track"]
    assert 2 < len(numbers) < len(marks)
    assert [v for v in figure_violations(figure, mode="linear", texts=number) if v.invariant == "text-text"] == []


def test_api_summary_web_reply_and_session_carry_the_warning_and_keep_the_typed_interval(tmp_path: Path) -> None:
    from gbdraw.api import CircularDiagramOptions, CircularDiagramRequest, GenBankInputSource, RecordInput
    from gbdraw.api import RenderOutputRequest, render_request
    from gbdraw.api.input_summary import SCALE_MARKS_THINNED, input_warnings
    from gbdraw.session import build_session_document
    from gbdraw.web_support.request_render import render_embedded_canonical_web_request
    from tests.utils.session_files import embedded_session

    request = CircularDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(_gbk(tmp_path))),),
        options=CircularDiagramOptions(config_overrides={"objects.scale.interval": 100}),
        output=RenderOutputRequest(output_prefix="api", formats=("svg",), output_directory=tmp_path / "api"),
    )
    result = render_request(request)
    (warning,) = [item for item in input_warnings(result.input_summary) if item.code == SCALE_MARKS_THINNED]
    (record,) = result.input_summary.records
    assert warning.subject == record.source_subject != ()
    assert _THINNED.fullmatch(warning.message)

    document = build_session_document(request)
    embedded = embedded_session(document.to_dict(), document.resources.sources)
    render_request_payload = embedded["drawings"][0]["renderRequest"]
    # The Session keeps the interval as typed.
    assert render_request_payload["diagramOptions"]["configOverrides"]["objects.scale.interval"] == 100
    reply = render_embedded_canonical_web_request(
        render_request_payload, resources=embedded["resources"], workspace=tmp_path / "web",
    )
    warnings = reply["metadata"]["inputSummaries"][0]["warnings"]
    assert [item for item in warnings if item["code"] == SCALE_MARKS_THINNED] == [
        {"code": SCALE_MARKS_THINNED, "message": warning.message}
    ]
