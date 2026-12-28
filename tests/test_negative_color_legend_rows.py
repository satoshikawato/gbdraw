"""A GC content or depth track with a negative colour shows a ``(+)`` and a ``(-)`` Legend row when it draws below
its baseline on some record the figure draws (OV-4541, Owner choice A2 of 2026-12-25).

The rows are named as GC skew's are: ``<name> (+)`` in the series colour and ``<name> (-)`` in the negative colour.
A track that draws nothing below its baseline keeps its one row, as does a track with no negative colour (or one
equal to its colour). The answer is the drawing's own (``NumericSeriesPlot.draws_below``), one for the figure: below
on any record it draws together (Linear with several records, a Multi-Record Canvas, One circle).
"""

from __future__ import annotations

import random
import re
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.api import (
    CircularDiagramOptions,
    CircularDiagramRequest,
    CircularMultiRecordOptions,
    CircularOutputOptions,
    CircularRequestTrackOptions,
    DepthTrackInput,
    InMemoryRecordSource,
    LinearDiagramOptions,
    LinearDiagramRequest,
    LinearOutputOptions,
    LinearRequestTrackOptions,
    RecordInput,
    RenderOutputRequest,
)
from gbdraw.api.request_render import render_request
from gbdraw.features.colors import series_negative_color
from gbdraw.io.colors import paint_key
from gbdraw.legend.row_facts import collect_legend_row_facts
from tests.utils.cli_in_process import run_gbdraw

_SVG = "{http://www.w3.org/2000/svg}"
GC_COLOUR = "#a1a1a1"
NEGATIVE = "#ff0000"
DEPTH_COLOUR = "#2563eb"
DEPTH_NEGATIVE = "#dc2626"
MODES = ["circular", "linear"]
# GC content in percent from a baseline of 50: a record whose windows fall below 50 % draws below it, a GC-rich one
# never does.
PERCENT_50 = {"objects.gc_content.mode": "percent", "objects.gc_content.baseline": 50}


def _record(record_id: str, *, gc_rich: bool = False, length: int = 2000) -> SeqRecord:
    """A record whose GC content varies between blocks: from 30 % to 70 %, or (``gc_rich``) from 60 % to 90 %."""

    rng = random.Random(record_id)
    low, high = (0.6, 0.9) if gc_rich else (0.3, 0.7)
    bases = []
    for block in range(length // 100):
        share = low + (high - low) * (block % 5) / 4
        bases.extend(rng.choice("GC") if rng.random() < share else rng.choice("AT") for _ in range(100))
    record = SeqRecord(Seq("".join(bases)), id=record_id, name=record_id)
    record.annotations.update(molecule_type="DNA", topology="circular")
    return record


def _legend_rows(svg: str) -> dict[str, str]:
    """Each Legend row's key and the fill of its swatch (a Linear figure writes its Legend laid out both ways)."""

    rows: dict[str, str] = {}
    for row in ET.fromstring(svg).iter(f"{_SVG}g"):
        key = row.get("data-legend-key")
        if key is not None:
            swatch = row.find(f"{_SVG}path")
            assert swatch is not None
            rows[key] = str(swatch.get("fill")).lower()
    return rows


def _series_rows(rows: dict[str, str], name: str) -> dict[str, str]:
    return {key: fill for key, fill in rows.items() if key == name or key.startswith(f"{name} (")}


def _render(
    mode: str,
    records: list[SeqRecord],
    tmp_path: Path,
    *,
    layout: str | None = None,
    legend: str = "right",
    depth_tracks: tuple[DepthTrackInput, ...] = (),
    slots: tuple[str, ...] | None = None,
    **overrides: object,
):
    """The Legend rows of the SVG and the row facts of the Result, through the typed API (Legend at ``legend``;
    ``depth_tracks`` read in windows of 100 bp; ``slots``: the track slots)."""

    output = RenderOutputRequest(output_prefix="rows", formats=("svg",), output_directory=tmp_path, overwrite=True)
    inputs = tuple(RecordInput(source=InMemoryRecordSource(record), record_key=record.id) for record in records)
    depth_options: dict[str, object] = (
        {"depth_tracks": depth_tracks, "depth_window": 100, "depth_step": 100} if depth_tracks else {}
    )
    if mode == "linear":
        # Linear draws no GC track by default.
        overrides = {"canvas.show_gc": True, "canvas.show_skew": True, **overrides}
        request: CircularDiagramRequest | LinearDiagramRequest = LinearDiagramRequest(
            records=inputs,
            options=LinearDiagramOptions(
                config_overrides=overrides, output=LinearOutputOptions(legend=legend), **depth_options,
                **({"tracks": LinearRequestTrackOptions(linear_track_slots=slots)} if slots else {}),  # type: ignore[arg-type]
            ),
            output=output,
        )
    else:
        extra: dict[str, object] = {}
        if layout is not None:
            extra = {"layout": CircularMultiRecordOptions(record_layout=layout), "grouping": "grid"}  # type: ignore[arg-type]
        request = CircularDiagramRequest(
            records=inputs,
            options=CircularDiagramOptions(
                config_overrides=overrides, output=CircularOutputOptions(legend=legend), **depth_options,
                **({"tracks": CircularRequestTrackOptions(circular_track_slots=slots)} if slots else {}),  # type: ignore[arg-type]
            ),
            output=output,
            **extra,
        )
    result = render_request(request, include_feature_catalog=True)
    (item,) = result.items if hasattr(result, "items") else (result,)
    svg = Path(item.output_paths[0]).read_text(encoding="utf-8")
    facts = collect_legend_row_facts(item.drawing, result_index=0, result_name="rows.svg")
    rows = _legend_rows(svg)
    assert list(facts["drawn"]) == list(dict.fromkeys(re.findall(r'data-legend-key="([^"]*)"', svg)))
    return rows, facts


# GC content.


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("style", ["area", "line"])
def test_gc_content_drawing_below_its_baseline_in_its_negative_colour_has_a_plus_and_a_minus_row(
    mode: str, style: str, tmp_path: Path
) -> None:
    rows, facts = _render(
        mode, [_record("rec")], tmp_path,
        **{"objects.gc_content.negative_color": NEGATIVE, "objects.gc_content.style": style},
    )

    assert _series_rows(rows, "GC content") == {"GC content (+)": GC_COLOUR, "GC content (-)": NEGATIVE}
    assert {"GC content (+)", "GC content (-)"} <= set(facts["drawn"]) and "GC content" not in facts["drawn"]
    # GC skew's rows are its own, as before.
    assert set(_series_rows(rows, "GC skew")) == {"GC skew (+)", "GC skew (-)"}


@pytest.mark.parametrize("mode", MODES)
def test_gc_content_that_never_draws_below_its_baseline_keeps_its_one_row(mode: str, tmp_path: Path) -> None:
    rows, facts = _render(
        mode, [_record("rich", gc_rich=True)], tmp_path, **PERCENT_50, **{"objects.gc_content.negative_color": NEGATIVE}
    )

    assert _series_rows(rows, "GC content") == {"GC content": GC_COLOUR}
    assert "GC content (-)" not in facts["drawn"] + facts["suppressed"]


@pytest.mark.parametrize("mode", MODES)
def test_gc_content_without_a_negative_colour_keeps_its_one_row(mode: str, tmp_path: Path) -> None:
    rows, _facts = _render(mode, [_record("rec")], tmp_path)

    assert _series_rows(rows, "GC content") == {"GC content": GC_COLOUR}


@pytest.mark.parametrize(
    ("mode", "layout"), [("linear", None), ("circular", "grid"), ("circular", "one_circle")],
    ids=["linear", "multi_record_canvas", "one_circle"],
)
def test_gc_content_below_its_baseline_on_one_record_only_has_two_rows(
    mode: str, layout: str | None, tmp_path: Path
) -> None:
    negative = {"objects.gc_content.negative_color": NEGATIVE}
    records = [_record("rich", gc_rich=True), _record("mixed")]

    rows, _facts = _render(mode, records, tmp_path, layout=layout, **PERCENT_50, **negative)
    assert _series_rows(rows, "GC content") == {"GC content (+)": GC_COLOUR, "GC content (-)": NEGATIVE}

    rich = [_record("rich", gc_rich=True), _record("richer", gc_rich=True)]
    rows, _facts = _render(mode, rich, tmp_path / "rich", layout=layout, **PERCENT_50, **negative)
    assert _series_rows(rows, "GC content") == {"GC content": GC_COLOUR}


def test_a_legend_label_names_both_rows(tmp_path: Path) -> None:
    """A slot's ``legend_label`` is the name both rows take, before their sign."""

    gbk = tmp_path / "rec.gb"
    SeqIO.write([_record("rec")], gbk, "genbank")
    result = run_gbdraw(
        [
            "circular", "--gbk", gbk, "--gc_content_negative_color", NEGATIVE, "--legend", "right",
            "--circular_track_slot", "gc_content:dinucleotide_content@side=inside,nt=GC,legend_label=GC content (%)",
            "-o", "labelled",
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr

    rows = _legend_rows((tmp_path / "labelled.svg").read_text(encoding="utf-8"))
    assert _series_rows(rows, "GC content (%)") == {"GC content (%) (+)": GC_COLOUR, "GC content (%) (-)": NEGATIVE}


# Depth: a track of a slot of its own (labelled) and a lone track (its row is ``Depth``).


def _bedgraph(path: Path, records: dict[str, list[float]]) -> Path:
    path.write_text(
        "".join(
            f"{record_id}\t{index * 100}\t{index * 100 + 100}\t{value}\n"
            for record_id, values in records.items()
            for index, value in enumerate(values)
        ),
        encoding="utf-8",
    )
    return path


SIGNED = [1.5, 0.5, -0.5, -1.0, 0.0, 1.0, 2.0, -0.25, 0.75, 1.25] * 2
POSITIVE = [1.5, 0.5, 0.25, 1.0, 0.0, 1.0, 2.0, 0.25, 0.75, 1.25] * 2


def _depth_svg(
    mode: str, tmp_path: Path, tracks: dict[str, list[float]], *extra: object, label: bool = True, log_scale: bool = False
) -> str:
    records = [_record(record_id) for record_id in tracks]
    gbk = tmp_path / "records.gb"
    SeqIO.write(records, gbk, "genbank")
    bedgraph = _bedgraph(tmp_path / "signal.bedgraph", tracks)
    args: list[object] = [
        mode, "--gbk", gbk, "--depth_track", bedgraph, "--depth_track_format", "bedgraph",
        "--depth_track_color", DEPTH_COLOUR, "--depth_track_baseline", "0",
        "--depth_window", "100", "--depth_step", "100", "--legend", "right",
        "--depth_log_scale" if log_scale else "--no_depth_log_scale", *(["--depth_track_label", "Signal"] if label else []), *extra, "-o", "depth",
    ]
    if mode == "circular" and len(records) > 1:
        args.append("--multi_record_canvas")
    result = run_gbdraw(args, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    return (tmp_path / "depth.svg").read_text(encoding="utf-8")


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("label", [True, False], ids=["slot", "lone"])
@pytest.mark.parametrize("style", ["area", "line"])
def test_a_depth_track_drawing_below_its_baseline_in_its_negative_colour_has_a_plus_and_a_minus_row(
    mode: str, label: bool, style: str, tmp_path: Path
) -> None:
    svg = _depth_svg(
        mode, tmp_path, {"rec": SIGNED}, "--depth_track_style", style,
        "--depth_track_negative_color", DEPTH_NEGATIVE, label=label,
    )

    name = "Signal" if label else "Depth"
    assert _series_rows(_legend_rows(svg), name) == {f"{name} (+)": DEPTH_COLOUR, f"{name} (-)": DEPTH_NEGATIVE}


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("label", [True, False], ids=["slot", "lone"])
def test_a_depth_track_that_never_draws_below_its_baseline_keeps_its_one_row(
    mode: str, label: bool, tmp_path: Path
) -> None:
    svg = _depth_svg(
        mode, tmp_path, {"rec": POSITIVE}, "--depth_track_negative_color", DEPTH_NEGATIVE, label=label
    )

    name = "Signal" if label else "Depth"
    assert _series_rows(_legend_rows(svg), name) == {name: DEPTH_COLOUR}


@pytest.mark.parametrize("mode", MODES)
def test_a_depth_track_below_its_baseline_on_one_record_only_has_two_rows(mode: str, tmp_path: Path) -> None:
    svg = _depth_svg(
        mode, tmp_path, {"up": POSITIVE, "down": SIGNED}, "--depth_track_negative_color", DEPTH_NEGATIVE
    )

    assert _series_rows(_legend_rows(svg), "Signal") == {"Signal (+)": DEPTH_COLOUR, "Signal (-)": DEPTH_NEGATIVE}


def test_two_depth_tracks_take_their_rows_each_from_its_own_drawing(tmp_path: Path) -> None:
    """One negative colour for two tracks: the signed one gains a ``(-)`` row, the one that never falls below its
    baseline keeps its one row (the T-CLI-05 tutorial figure)."""

    gbk = tmp_path / "rec.gb"
    SeqIO.write([_record("rec")], gbk, "genbank")
    signed = _bedgraph(tmp_path / "signed.bedgraph", {"rec": SIGNED})
    positive = _bedgraph(tmp_path / "positive.bedgraph", {"rec": POSITIVE})
    result = run_gbdraw(
        [
            "circular", "--gbk", gbk, "--depth_track", signed, "--depth_track", positive,
            "--depth_track_format", "bedgraph", "bedgraph", "--depth_track_label", "Signed", "Positive",
            "--depth_track_color", DEPTH_COLOUR, "#b45309", "--depth_track_baseline", "0",
            "--depth_track_negative_color", DEPTH_NEGATIVE, "--depth_window", "100", "--depth_step", "100",
            "--no_depth_log_scale", "--legend", "right", "-o", "two",
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr

    rows = _legend_rows((tmp_path / "two.svg").read_text(encoding="utf-8"))
    assert _series_rows(rows, "Signed") == {"Signed (+)": DEPTH_COLOUR, "Signed (-)": DEPTH_NEGATIVE}
    assert _series_rows(rows, "Positive") == {"Positive": "#b45309"}


# Edges of the rule (OV-4541 receipt): each answer is the drawing's own.


@pytest.mark.parametrize("mode", MODES)
def test_gc_content_drawing_only_below_its_baseline_has_both_rows(mode: str, tmp_path: Path) -> None:
    """Every window lies below a baseline of 90 %: nothing is drawn above it, and the rows are still (+) and (-), as
    GC skew's are whatever its windows."""

    rows, _facts = _render(
        mode, [_record("rec")], tmp_path,
        **{"objects.gc_content.mode": "percent", "objects.gc_content.baseline": 90},
        **{"objects.gc_content.negative_color": NEGATIVE},
    )

    assert _series_rows(rows, "GC content") == {"GC content (+)": GC_COLOUR, "GC content (-)": NEGATIVE}


@pytest.mark.parametrize("mode", MODES)
def test_a_depth_track_drawing_only_below_its_baseline_has_both_rows(mode: str, tmp_path: Path) -> None:
    """A baseline above the axis end lies at the band's top: the whole series is drawn below it."""

    svg = _depth_svg(
        mode, tmp_path, {"rec": POSITIVE}, "--depth_track_baseline", "5",
        "--depth_track_negative_color", DEPTH_NEGATIVE,
    )

    assert _series_rows(_legend_rows(svg), "Signal") == {"Signal (+)": DEPTH_COLOUR, "Signal (-)": DEPTH_NEGATIVE}


@pytest.mark.parametrize("mode", MODES)
def test_gc_content_that_draws_nothing_is_left_out_whatever_its_negative_colour(mode: str, tmp_path: Path) -> None:
    """Every window holds the same GC content, so the deviation track draws nothing: its rows are left out
    (PD-OI-2266), neither one row nor two."""

    record = SeqRecord(Seq("ATGC" * 500), id="flat", name="flat")
    record.annotations.update(molecule_type="DNA", topology="circular")
    rows, facts = _render(mode, [record], tmp_path, **{"objects.gc_content.negative_color": NEGATIVE})

    assert _series_rows(rows, "GC content") == {}
    assert not [key for key in facts["drawn"] if key.startswith("GC content")]


@pytest.mark.parametrize("mode", MODES)
def test_gc_content_whose_baseline_lies_under_its_axis_keeps_its_one_row(mode: str, tmp_path: Path) -> None:
    """A baseline of 20 % on an axis from 40 % lies at the band's bottom: the windows under 40 % are drawn at it,
    nothing below it."""

    rows, _facts = _render(
        mode, [_record("rec")], tmp_path,
        **{"objects.gc_content.mode": "percent", "objects.gc_content.baseline": 20},
        **{"objects.gc_content.min_percent": 40, "objects.gc_content.negative_color": NEGATIVE},
    )

    assert _series_rows(rows, "GC content") == {"GC content": GC_COLOUR}


@pytest.mark.parametrize(("log_scale", "expected"), [(True, {"Signal": DEPTH_COLOUR}), (False, {"Signal (+)": DEPTH_COLOUR, "Signal (-)": DEPTH_NEGATIVE})], ids=["log", "linear"])
def test_a_depth_baseline_under_its_log_axis_lies_at_the_band_bottom(
    log_scale: bool, expected: dict[str, str], tmp_path: Path
) -> None:
    """A baseline of 0.05 on a log axis from 0 lies under the axis (log10(0.05) + 1 < 0) and is drawn at the band's
    bottom, where the windows of 0 lie too: nothing is drawn below it, one row. On a linear axis the windows of 0 lie
    below 0.05: two rows. (The rule reads the drawn windows, not the input's intervals.)"""

    gaps = [0.0] * 5 + [1.0] * 5
    svg = _depth_svg(
        "circular", tmp_path, {"rec": gaps * 2}, "--depth_track_baseline", "0.05",
        "--depth_track_negative_color", DEPTH_NEGATIVE, log_scale=log_scale,
    )

    assert _series_rows(_legend_rows(svg), "Signal") == expected


@pytest.mark.parametrize("mode", MODES)
def test_a_figure_without_a_legend_draws_no_row(mode: str, tmp_path: Path) -> None:
    """Legend position none: no row is drawn, and the facts name none as drawn. A later Generate with a visible
    Legend renders the figure again and draws the (+) and (-) rows
    (test_gc_content_drawing_below_its_baseline_in_its_negative_colour_has_a_plus_and_a_minus_row)."""

    rows, facts = _render(
        mode, [_record("rec")], tmp_path, legend="none", **{"objects.gc_content.negative_color": NEGATIVE}
    )

    assert rows == {} and list(facts["drawn"]) == []


# The row facts name every form of a GC content or Depth track (OV-4805, OV-4544, OV-4815): the rows it drew, the
# rows it suppressed, and the other form's keys (``other_form``), whatever the Legend position.


def _forms(name: str) -> set[str]:
    return {name, f"{name} (+)", f"{name} (-)"}


# The modes and layouts the facts tests run in: one Circular record, Linear, and a Multi-Record Canvas of two records.
FACT_LAYOUTS = pytest.mark.parametrize(
    ("mode", "layout"), [("circular", None), ("linear", None), ("circular", "grid")],
    ids=["circular", "linear", "multi_record_canvas"],
)


def _fact_records(layout: str | None) -> list[SeqRecord]:
    return [_record("rec"), *([_record("rec2")] if layout else [])]


def _assert_forms(facts: dict, name: str, drawn: set[str]) -> None:
    """``name``'s keys drawn are ``drawn``; every other one is reported as of the other form or suppressed, and no
    key is in two of the three sets."""

    sets = [set(facts["drawn"]), set(facts["suppressed"]), set(facts["otherForm"])]
    assert len(facts["drawn"]) + len(facts["suppressed"]) + len(facts["otherForm"]) == len(set.union(*sets))
    assert sets[0] & _forms(name) == drawn
    assert _forms(name) <= set.union(*sets)
    assert sets[1] & _forms(name) <= {name}, "a form of the track is not suppressed"


@FACT_LAYOUTS
def test_the_facts_name_gc_contents_one_row_as_its_other_form_when_it_draws_below(
    mode: str, layout: str | None, tmp_path: Path
) -> None:
    _rows, facts = _render(
        mode, _fact_records(layout), tmp_path, layout=layout, **{"objects.gc_content.negative_color": NEGATIVE}
    )

    assert "GC content" in facts["otherForm"]
    _assert_forms(facts, "GC content", {"GC content (+)", "GC content (-)"})


@FACT_LAYOUTS
@pytest.mark.parametrize("negative", [None, GC_COLOUR], ids=["no-negative", "equal-negative"])
def test_the_facts_name_gc_contents_plus_and_minus_rows_as_its_other_form_when_it_draws_one_row(
    mode: str, layout: str | None, negative: str | None, tmp_path: Path
) -> None:
    overrides = {} if negative is None else {"objects.gc_content.negative_color": negative}
    _rows, facts = _render(mode, _fact_records(layout), tmp_path, layout=layout, **overrides)

    assert {"GC content (+)", "GC content (-)"} <= set(facts["otherForm"])
    _assert_forms(facts, "GC content", {"GC content"})


@FACT_LAYOUTS
@pytest.mark.parametrize("label", [True, False], ids=["labelled", "lone"])
@pytest.mark.parametrize("values", [SIGNED, POSITIVE], ids=["below", "never-below"])
def test_the_facts_name_a_depth_tracks_other_form(
    mode: str, layout: str | None, label: bool, values: list[float], tmp_path: Path
) -> None:
    track = _depth_track(tmp_path, values, label=label)
    _rows, facts = _render(mode, _fact_records(layout), tmp_path, layout=layout, depth_tracks=(track,))

    name = "Signal" if label else "Depth"
    _assert_forms(facts, name, {f"{name} (+)", f"{name} (-)"} if values is SIGNED else {name})


_CONTENT_SLOT = {
    "circular": "gc_content:dinucleotide_content@side=inside,nt=GC,legend_label=GC content (%)",
    "linear": "gc_content:dinucleotide_content@nt=GC,legend_label=GC content (%)",
}


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("negative", [NEGATIVE, None], ids=["negative", "no-negative"])
def test_the_facts_name_a_content_slots_other_form_by_its_legend_label(
    mode: str, negative: str | None, tmp_path: Path
) -> None:
    overrides = {} if negative is None else {"objects.gc_content.negative_color": negative}
    slots = ("features:features", _CONTENT_SLOT[mode])
    _rows, facts = _render(mode, [_record("rec")], tmp_path, slots=slots, **overrides)

    name = "GC content (%)"
    _assert_forms(facts, name, {f"{name} (+)", f"{name} (-)"} if negative else {name})


def _depth_track(tmp_path: Path, values: list[float], *, label: bool) -> DepthTrackInput:
    tmp_path.mkdir(parents=True, exist_ok=True)
    return DepthTrackInput(
        source=str(_bedgraph(tmp_path / "signal.bedgraph", {"rec": values})),
        label="Signal" if label else None,
        color=DEPTH_COLOUR,
        negative_color=DEPTH_NEGATIVE,
        baseline=0,
        format="bedgraph",
    )


@FACT_LAYOUTS
@pytest.mark.parametrize(
    "case",
    ["gc-below", "gc-never-below", "gc-plain", "depth-labelled", "depth-lone", "depth-never-below"],
)
def test_without_a_legend_the_facts_name_every_key_a_drawn_legend_draws(
    mode: str, layout: str | None, case: str, tmp_path: Path
) -> None:
    """Legend position none draws no row; each key a visible Legend draws for the same request is named suppressed
    or of the other form, for GC content and Depth, whatever the part below."""

    kwargs: dict[str, object] = {
        "gc-below": {"objects.gc_content.negative_color": NEGATIVE},
        "gc-never-below": {"objects.gc_content.negative_color": NEGATIVE, **PERCENT_50, "objects.gc_content.baseline": 0},
        "gc-plain": {},
    }.get(case, {})
    if case.startswith("depth"):
        values = POSITIVE if case == "depth-never-below" else SIGNED
        kwargs = {"depth_tracks": (_depth_track(tmp_path, values, label=case != "depth-lone"),)}
    records = _fact_records(layout)
    _, shown = _render(mode, records, tmp_path / "right", layout=layout, legend="right", **kwargs)  # type: ignore[arg-type]
    _, hidden = _render(mode, records, tmp_path / "none", layout=layout, legend="none", **kwargs)  # type: ignore[arg-type]

    assert list(hidden["drawn"]) == []
    reported = set(hidden["suppressed"]) | set(hidden["otherForm"])
    assert set(shown["drawn"]) <= reported
    assert not set(hidden["suppressed"]) & set(hidden["otherForm"])
    name = "GC content" if case.startswith("gc") else ("Depth" if case == "depth-lone" else "Signal")
    assert _forms(name) <= reported


@pytest.mark.parametrize("mode", MODES)
def test_a_visible_legend_still_reports_every_key_it_suppressed_before_the_other_form(
    mode: str, tmp_path: Path
) -> None:
    """Every key a visible Legend reported as suppressed before ``otherForm`` (pinned by value, for a labelled
    content slot that draws below in a negative colour) is still reported, as suppressed or of the other form: the
    default ``GC content`` row's key among them (OV-4805 class)."""

    slots = ("features:features", _CONTENT_SLOT[mode])
    _rows, facts = _render(
        mode, [_record("rec")], tmp_path, slots=slots, **{"objects.gc_content.negative_color": NEGATIVE}
    )

    assert set(SUPPRESSED_BEFORE_OTHER_FORM) <= set(facts["suppressed"]) | set(facts["otherForm"])
    assert not set(facts["suppressed"]) & set(facts["otherForm"])
    assert list(facts)[:4] == ["resultIndex", "resultName", "drawn", "suppressed"] and "otherForm" in facts


SUPPRESSED_BEFORE_OTHER_FORM = ["GC content", "GC skew (+)", "GC skew (-)"]


@pytest.mark.parametrize("mode", MODES)
def test_a_labelled_content_slot_that_draws_below_still_reports_the_default_gc_content_key(
    mode: str, tmp_path: Path
) -> None:
    """The default ``GC content`` row's key, which an edit made before the slot was labelled holds, is reported
    (suppressed or of the other form), so a Generate with that edit is admitted."""

    slots = ("features:features", _CONTENT_SLOT[mode])
    _rows, facts = _render(
        mode, [_record("rec")], tmp_path, slots=slots, **{"objects.gc_content.negative_color": NEGATIVE}
    )

    assert {"GC content (%) (+)", "GC content (%) (-)"} <= set(facts["drawn"])
    assert _forms("GC content") <= set(facts["suppressed"]) | set(facts["otherForm"])
    assert not set(facts["suppressed"]) & set(facts["otherForm"])


# A negative colour equal to the track's colour in another spelling is the track's colour (one paint, one row).


def _svg(tmp_path: Path) -> str:
    return (tmp_path / "rows.svg").read_text(encoding="utf-8")


@pytest.mark.parametrize("mode", MODES)
def test_a_gc_content_negative_colour_spelt_otherwise_than_the_track_colour_keeps_one_row(
    mode: str, tmp_path: Path
) -> None:
    rows, facts = _render(mode, [_record("rec")], tmp_path / "upper", **{"objects.gc_content.negative_color": "#A1A1A1"})
    _render(mode, [_record("rec")], tmp_path / "plain")

    assert _series_rows(rows, "GC content") == {"GC content": GC_COLOUR}
    assert _svg(tmp_path / "upper") == _svg(tmp_path / "plain"), "the figure draws a copy below its baseline"


@pytest.mark.parametrize("mode", MODES)
def test_a_depth_negative_colour_spelt_otherwise_than_the_track_colour_keeps_one_row(
    mode: str, tmp_path: Path
) -> None:
    source = str(_bedgraph(tmp_path / "signal.bedgraph", {"rec": SIGNED}))

    def track(negative: str | None) -> DepthTrackInput:
        return DepthTrackInput(
            source=source, label="Signal", color="red", negative_color=negative, baseline=0, format="bedgraph"
        )

    rows, _facts = _render(mode, [_record("rec")], tmp_path / "hex", depth_tracks=(track("#ff0000"),))
    _render(mode, [_record("rec")], tmp_path / "plain", depth_tracks=(track(None),))

    assert _series_rows(rows, "Signal") == {"Signal": "red"}
    assert _svg(tmp_path / "hex") == _svg(tmp_path / "plain"), "the figure draws a copy below its baseline"


_SKEW_SLOT = {
    "circular": "gc_skew:dinucleotide_skew@side=inside,nt=GC,positive_color=#FF0000,negative_color=#ff0000",
    "linear": "gc_skew:dinucleotide_skew@nt=GC,positive_color=#FF0000,negative_color=#ff0000",
}


@pytest.mark.parametrize("mode", MODES)
def test_gc_skew_with_its_two_colours_equal_in_two_spellings_has_one_row(mode: str, tmp_path: Path) -> None:
    rows, facts = _render(mode, [_record("rec")], tmp_path, slots=("features:features", _SKEW_SLOT[mode]))

    assert _series_rows(rows, "GC skew") == {"GC skew": "#ff0000"}
    assert "GC skew" in facts["drawn"]


# Depth tracks that share a label take numbered keys (``LegendTable.add_source``); a form change of one moves the
# keys of the others, so the facts name every numbered key of each form (OV-4807: the Generate is admitted, the
# edit stays dormant; the identity fix is later work).


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("values", [SIGNED, POSITIVE], ids=["first-below", "first-never-below"])
def test_the_facts_name_the_numbered_keys_of_depth_tracks_that_share_a_label(
    mode: str, values: list[float], tmp_path: Path
) -> None:
    first = DepthTrackInput(
        source=str(_bedgraph(tmp_path / "first.bedgraph", {"rec": values})), label="Signal", color="blue",
        negative_color=DEPTH_NEGATIVE, baseline=0, format="bedgraph",
    )
    second = DepthTrackInput(
        source=str(_bedgraph(tmp_path / "second.bedgraph", {"rec": POSITIVE})), label="Signal", color="#b45309",
        baseline=0, format="bedgraph",
    )
    _rows, facts = _render(mode, [_record("rec")], tmp_path, depth_tracks=(first, second))

    keys = {f"{row}{number}" for row in _forms("Signal") for number in ("", " (2)")}
    sets = [set(facts["drawn"]), set(facts["suppressed"]), set(facts["otherForm"])]
    assert keys <= set.union(*sets)
    assert len(facts["drawn"]) + len(facts["suppressed"]) + len(facts["otherForm"]) == len(set.union(*sets))
    if values is SIGNED:
        assert {"Signal (+)", "Signal (-)", "Signal"} <= sets[0] and "Signal (2)" in sets[2]
    else:
        assert {"Signal", "Signal (2)"} <= sets[0]
        assert {"Signal (+)", "Signal (-)", "Signal (+) (2)", "Signal (-) (2)"} <= sets[2]


@FACT_LAYOUTS
def test_without_a_legend_a_series_without_a_negative_colour_is_not_read_for_the_legend(
    mode: str, layout: str | None, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Legend position none reads no record's series for the Legend, with or without a negative colour, on every
    path: the row facts name both forms of a GC content or Depth track without asking its part below."""

    import gbdraw.api.diagram as api_diagram
    import gbdraw.diagrams.circular.assemble as circular_assemble
    import gbdraw.diagrams.linear.assemble as linear_assemble
    import gbdraw.render.numeric_series as numeric_series

    read: list[object] = []
    frame_sides = numeric_series._frame_sides
    drawing_below = numeric_series.depth_tracks_drawing_below

    def counted(*args: object, **kwargs: object) -> tuple[bool, bool]:
        read.append(args[0])
        return frame_sides(*args, **kwargs)  # type: ignore[arg-type]

    def counted_depth(record_depth_tracks):  # type: ignore[no-untyped-def]
        tracks = [list(row) for row in record_depth_tracks]
        read.extend(track for row in tracks for track in row)
        return drawing_below(tracks)

    monkeypatch.setattr(numeric_series, "_frame_sides", counted)
    for module in (api_diagram, circular_assemble, linear_assemble):
        monkeypatch.setattr(module, "depth_tracks_drawing_below", counted_depth)
    records = _fact_records(layout)
    _render(mode, records, tmp_path / "plain", layout=layout, legend="none")
    assert read == []
    negative = {"objects.gc_content.negative_color": NEGATIVE}
    _render(mode, records, tmp_path / "negative", layout=layout, legend="none", **negative)  # type: ignore[arg-type]
    assert read == []
    depth = (_depth_track(tmp_path / "depth", SIGNED, label=True),)
    _render(mode, records, tmp_path / "depth", layout=layout, legend="none", depth_tracks=depth)
    assert read == []


# The other form (``other_form``) of every GC content, Depth and GC skew track: each key it can take in a form it
# does not have now, numbered past the keys the table's other rows hold (``LegendTable.add_source``).


def _assert_reported(facts: dict, keys: set[str]) -> None:
    """Every key of ``keys`` is drawn, suppressed or of the other form, and no key is in two of the three sets."""

    sets = [set(facts["drawn"]), set(facts["suppressed"]), set(facts["otherForm"])]
    assert len(facts["drawn"]) + len(facts["suppressed"]) + len(facts["otherForm"]) == len(set.union(*sets))
    assert keys <= set.union(*sets), keys - set.union(*sets)


def _skew_slot(mode: str, negative: str, label: str | None = None) -> str:
    side = "side=inside," if mode == "circular" else ""
    named = f",legend_label={label}" if label else ""
    return f"gc_skew:dinucleotide_skew@{side}nt=GC,positive_color=#FF0000,negative_color={negative}{named}"


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("negative", ["#ff0000", "#0000ff"], ids=["equal", "different"])
def test_the_facts_name_a_gc_skew_slots_other_form(mode: str, negative: str, tmp_path: Path) -> None:
    _rows, facts = _render(mode, [_record("rec")], tmp_path, slots=("features:features", _skew_slot(mode, negative)))

    _assert_reported(facts, _forms("GC skew"))
    if negative == "#0000ff":
        assert "GC skew" in facts["otherForm"]


def _record_with_cds(record_id: str) -> SeqRecord:
    record = _record(record_id)
    record.features.append(SeqFeature(FeatureLocation(100, 400, strand=1), type="CDS", qualifiers={"product": ["x"]}))
    return record


def _signal(tmp_path: Path, name: str, label: str, values: list[float]) -> DepthTrackInput:
    tmp_path.mkdir(parents=True, exist_ok=True)
    return DepthTrackInput(
        source=str(_bedgraph(tmp_path / f"{name}.bedgraph", {"rec": values})), label=label, color=DEPTH_COLOUR,
        negative_color=DEPTH_NEGATIVE, baseline=0, format="bedgraph",
    )


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("values", [SIGNED, POSITIVE], ids=["below", "never-below"])
def test_the_facts_number_a_depth_tracks_other_form_past_a_feature_row_of_its_name(
    mode: str, values: list[float], tmp_path: Path
) -> None:
    track = _signal(tmp_path, "cds", "CDS", values)
    _rows, facts = _render(mode, [_record_with_cds("rec")], tmp_path, depth_tracks=(track,))

    assert "CDS" in facts["drawn"]
    _assert_reported(facts, {"CDS (2)", "CDS (+)", "CDS (-)"})


@pytest.mark.parametrize("mode", MODES)
def test_the_facts_number_the_other_form_of_a_track_named_as_a_numbered_key(mode: str, tmp_path: Path) -> None:
    """Labels ``Signal``, ``Signal``, ``Signal (2)``, all drawn below: in one row each they take ``Signal``,
    ``Signal (2)`` and ``Signal (2) (2)``."""

    tracks = tuple(_signal(tmp_path, f"s{index}", label, SIGNED) for index, label in enumerate(["Signal", "Signal", "Signal (2)"]))
    _rows, facts = _render(mode, [_record("rec")], tmp_path, depth_tracks=tracks)

    assert {"Signal (2) (+)", "Signal (2) (-)"} <= set(facts["drawn"])
    _assert_reported(facts, {"Signal", "Signal (2)", "Signal (2) (2)"})


@pytest.mark.parametrize("mode", MODES)
def test_the_facts_name_the_keys_a_skew_slot_takes_when_a_content_slot_of_its_label_changes_form(
    mode: str, tmp_path: Path
) -> None:
    """A content slot and a skew slot labelled ``X``: the content slot's (+) and (-) rows move the skew slot's to
    ``X (+) (2)`` and ``X (-) (2)``; a skew slot of one row beside the content slot's one row takes ``X (2)``."""

    content = f"gc_content:dinucleotide_content@{'side=inside,' if mode == 'circular' else ''}nt=GC,legend_label=X"
    slots = ("features:features", content, _skew_slot(mode, "#0000ff", "X"))
    _rows, facts = _render(mode, [_record("rec")], tmp_path, slots=slots)

    assert {"X", "X (+)", "X (-)"} <= set(facts["drawn"])
    _assert_reported(facts, {"X (2)", "X (+) (2)", "X (-) (2)"})


# The keys the Web's ``paintKey`` (gbdraw/web/js/utils/color-utils.js) gives these spellings, written as node printed
# them: Python's ``paint_key`` gives each the same key, so Python and the Web draw and list one paint alike.
WEB_PAINT_KEYS = {
    "rgb(161,161,161)": "#a1a1a1",
    "rgb(161, 161, 161)": "#a1a1a1",
    "rgba(161, 161, 161, 1)": "#a1a1a1",
    "rgb(0 0 0 / 100%)": "#000000",
    "rgb(161.5,0,0)": "#a20000",
    "rgb(50%, 0, 0)": "#800000",
    "rgb(1., 2, 3)": "#010203",
    "hsl(0, 0%, 63.1373%)": "#a1a1a1",
    "hsl(0, 50%, 20%)": "#4d1a1a",
    "hsl(0.5turn, 100%, 50%)": "#00ffff",
    "hsl(0.55turn, 50%, 25%)": "#204d60",
    "#a1a1a1ff": "#a1a1a1",
    "#A1A1A1": "#a1a1a1",
    "#AAAF": "#aaaaaa",
    " darkgray ": "#a9a9a9",
    "DarkGray": "#a9a9a9",
    "#a1a1a180": "#a1a1a180",
    "rgba(161, 161, 161, 0.5)": "rgba(161, 161, 161, 0.5)",
    "rgba(1., 2, 3, 0.5)": "rgba(1, 2, 3, 0.5)",
    "hsl(120 100% 50% / 0.5)": "hsl(120 100% 50% / 0.5)",
    "none": "none",
    "NONE": "none",
}


@pytest.mark.parametrize(("color", "key"), WEB_PAINT_KEYS.items())
def test_paint_key_gives_the_key_the_web_gives(color: str, key: str) -> None:
    assert paint_key(color) == key


# Every spelling the command line takes for one colour is that colour (``paint_key``): rgb() with or without
# spaces, rgba() and #RRGGBBAA of full alpha. A colour of less alpha is another colour.


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("negative", ["rgb(161,161,161)", "rgb(161, 161, 161)", "#a1a1a1ff", "rgba(161, 161, 161, 1)"])
def test_a_gc_content_negative_colour_in_any_spelling_of_the_track_colour_keeps_one_row(
    mode: str, negative: str, tmp_path: Path
) -> None:
    rows, _facts = _render(mode, [_record("rec")], tmp_path / "spelt", **{"objects.gc_content.negative_color": negative})
    _render(mode, [_record("rec")], tmp_path / "plain")

    assert _series_rows(rows, "GC content") == {"GC content": GC_COLOUR}
    assert _svg(tmp_path / "spelt") == _svg(tmp_path / "plain"), "the figure draws a copy below its baseline"


@pytest.mark.parametrize("mode", MODES)
def test_a_gc_content_negative_colour_of_less_alpha_is_another_colour(mode: str, tmp_path: Path) -> None:
    rows, _facts = _render(mode, [_record("rec")], tmp_path, **{"objects.gc_content.negative_color": "#a1a1a180"})

    assert set(_series_rows(rows, "GC content")) == {"GC content (+)", "GC content (-)"}


@pytest.mark.parametrize("mode", MODES)
def test_gc_skew_with_its_two_colours_equal_in_two_rgb_spellings_has_one_row(mode: str, tmp_path: Path) -> None:
    gbk, colours = tmp_path / "rec.gb", tmp_path / "colours.tsv"
    SeqIO.write([_record("rec")], gbk, "genbank")
    colours.write_text("skew_high\trgb(255, 0, 0)\nskew_low\trgb(255,0,0)\n", encoding="utf-8")
    result = run_gbdraw(
        [mode, "--gbk", gbk, "-d", colours, "--legend", "right", *(["--skew"] if mode == "linear" else []), "-o", "skew"],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr

    assert set(_series_rows(_legend_rows((tmp_path / "skew.svg").read_text(encoding="utf-8")), "GC skew")) == {"GC skew"}



# A negative colour that paints nothing (``none``, ``transparent``, a colour of alpha 0) is no negative colour: the
# figure is the one without it, with one Legend row.
PAINTS_NOTHING = [
    "none", " NONE ", "transparent", "Transparent", "#ff000000", "#F000", "rgba(255, 0, 0, 0)", "rgba(255,0,0,0.0)",
    "hsla(0, 100%, 50%, 0)", "rgb(255 0 0 / 0%)", "hsl(0 100% 50% / 0)",
]


@pytest.mark.parametrize("negative", PAINTS_NOTHING)
def test_a_negative_colour_that_paints_nothing_is_none(negative: str) -> None:
    assert series_negative_color(negative, GC_COLOUR) is None


@pytest.mark.parametrize("negative", ["#ff000001", "#f001", "rgba(255, 0, 0, 0.5)", "rgb(255 0 0 / 1%)", "red"])
def test_a_negative_colour_that_paints_something_stays(negative: str) -> None:
    assert series_negative_color(negative, GC_COLOUR) == negative


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("negative", ["none", " Transparent ", "#ff000000", "rgb(255 0 0 / 0%)"])
def test_a_gc_content_negative_colour_that_paints_nothing_keeps_one_row_and_the_figure(
    mode: str, negative: str, tmp_path: Path
) -> None:
    rows, facts = _render(mode, [_record("rec")], tmp_path / "nothing", **{"objects.gc_content.negative_color": negative})
    _render(mode, [_record("rec")], tmp_path / "plain")

    assert _series_rows(rows, "GC content") == {"GC content": GC_COLOUR}
    assert _svg(tmp_path / "nothing") == _svg(tmp_path / "plain")


@pytest.mark.parametrize("mode", MODES)
def test_the_gc_content_negative_colour_option_none_keeps_one_row(mode: str, tmp_path: Path) -> None:
    gbk = tmp_path / "rec.gb"
    SeqIO.write([_record("rec")], gbk, "genbank")
    svgs = []
    for name, extra in (("nothing", ["--gc_content_negative_color", "none"]), ("plain", [])):
        args = [mode, "--gbk", gbk, "--legend", "right", *(["--gc"] if mode == "linear" else []), *extra, "-o", name]
        result = run_gbdraw(args, cwd=tmp_path)
        assert result.returncode == 0, result.stderr
        svgs.append((tmp_path / f"{name}.svg").read_text(encoding="utf-8"))

    assert _series_rows(_legend_rows(svgs[0]), "GC content") == {"GC content": GC_COLOUR}
    assert svgs[0] == svgs[1]


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("negative", ["none", "#f000"])
def test_a_depth_negative_colour_that_paints_nothing_keeps_one_row_and_the_figure(
    mode: str, negative: str, tmp_path: Path
) -> None:
    (tmp_path / "nothing").mkdir()
    (tmp_path / "plain").mkdir()
    svg = _depth_svg(mode, tmp_path / "nothing", {"rec": SIGNED}, "--depth_track_negative_color", negative)
    plain = _depth_svg(mode, tmp_path / "plain", {"rec": SIGNED})

    assert _series_rows(_legend_rows(svg), "Signal") == {"Signal": DEPTH_COLOUR}
    assert svg == plain


@pytest.mark.parametrize("mode", MODES)
def test_gc_skew_whose_low_colour_paints_nothing_has_one_row(mode: str, tmp_path: Path) -> None:
    gbk, colours = tmp_path / "rec.gb", tmp_path / "colours.tsv"
    SeqIO.write([_record("rec")], gbk, "genbank")
    colours.write_text("skew_high\t#ff0000\nskew_low\tnone\n", encoding="utf-8")
    result = run_gbdraw(
        [mode, "--gbk", gbk, "-d", colours, "--legend", "right", *(["--skew"] if mode == "linear" else []), "-o", "skew"],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr

    assert _series_rows(_legend_rows((tmp_path / "skew.svg").read_text(encoding="utf-8")), "GC skew") == {"GC skew": "#ff0000"}


# Each key a track takes in one form is reported in every other form, however the slots are ordered and wherever the
# Legend is.


def _series_slot_facts(mode: str, tmp_path: Path, forms: tuple[int, int, int], legend: str = "right") -> dict:
    """Linear or Circular slots: GC content ``X`` (below in its negative colour when ``forms[0]``), GC skew ``X (2)``
    (two colours when ``forms[1]``) and Depth ``X`` (below when ``forms[2]``), on a record with a CDS."""

    side = "side=inside," if mode == "circular" else ""
    tag = tmp_path / f"{legend}-{''.join(map(str, forms))}"
    slots = (
        "features:features",
        f"c:dinucleotide_content@{side}nt=GC,legend_label=X",
        _skew_slot(mode, "#0000ff" if forms[1] else "#ff0000", "X (2)"),
        f"d:depth@{side}track_index=0",
    )
    depth = (_signal(tag, "d", "X", SIGNED if forms[2] else POSITIVE),)
    overrides = {"objects.gc_content.negative_color": NEGATIVE} if forms[0] else {}
    return _render(mode, [_record_with_cds("rec")], tag, slots=slots, depth_tracks=depth, legend=legend, **overrides)[1]


@pytest.mark.parametrize("mode", MODES)
def test_every_key_a_series_slot_takes_in_one_form_is_reported_in_the_others(mode: str, tmp_path: Path) -> None:
    forms = [(content, skew, depth) for content in (0, 1) for skew in (0, 1) for depth in (0, 1)]
    facts = {form: _series_slot_facts(mode, tmp_path, form) for form in forms}
    drawn = set().union(*(set(each["drawn"]) for each in facts.values()))

    for each in facts.values():
        _assert_reported(each, drawn)
    hidden = _series_slot_facts(mode, tmp_path, forms[0], legend="none")
    _assert_reported(hidden, drawn)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("kind", ["depth", "content"])
def test_without_a_legend_the_facts_number_a_track_named_as_a_feature_row(
    mode: str, kind: str, tmp_path: Path
) -> None:
    side = "side=inside," if mode == "circular" else ""
    options: dict[str, object] = (
        {"depth_tracks": (_signal(tmp_path, "cds", "CDS", POSITIVE),)}
        if kind == "depth"
        else {"slots": ("features:features", f"gc:dinucleotide_content@{side}nt=GC,legend_label=CDS")}
    )
    _rows, shown = _render(mode, [_record_with_cds("rec")], tmp_path / "right", **options)  # type: ignore[arg-type]
    _rows, hidden = _render(mode, [_record_with_cds("rec")], tmp_path / "none", legend="none", **options)  # type: ignore[arg-type]

    assert "CDS (2)" in shown["drawn"]
    _assert_reported(hidden, {"CDS (2)", "CDS (+)", "CDS (-)"} | set(shown["drawn"]))
