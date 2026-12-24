"""Horizontal inner labels and the scale's numbers.

With a ticks slot between the feature track and the inner labels (``--separate_strands --track_type spreadout``),
inner labels were drawn over the numbers ("SimC" and "PmgC-like head morphogenesis" over "50 kbp" of NC_005856.1).
The figures are drawn by the command line; the tests read the labels the label drawer is given, the letters of the
numbers the drawn tick groups have (``TickSlotLayout.numbers``) and what the data tracks paint (``_record_track_ink``
with ``data_paint``). Whether a label is over a number is the placement's own test
(``labels_over_tick_numbers``). The inner labels are held inside the numbers whatever paint they land on, and under
the default protection (``auto``) every inner label whose letters lie on a data track's paint gets the white box of
``--label_protection box``; the tests find those labels on their own (each label's letters' box, turned with them,
against the paint, ``polygon_meets_ink``) and the boxes in the SVG by their label. The paint is read after the ``circular_labels`` render
stage, so a Worker transaction still reuses the labels.
"""

from __future__ import annotations

import math
import re
import warnings
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

import pytest

from gbdraw import circular as circular_cli_module
from gbdraw.diagrams.circular import assemble, builders
from gbdraw.labels.circular import (
    PlacedCircularLabels,
    circular_label_defects,
    held_unless_worse,
    labels_over_tick_numbers,
)
from gbdraw.labels.circular_types import CircularLabel
from gbdraw.labels.label_ink import circular_label_ink
from gbdraw.labels.fit import LabelFit
from gbdraw.labels.label_style import FeatureLabelStyle, LabelProtection
from gbdraw.layout.circular_ink import CircularInk, CircularInkPolygon, CircularInkRing, polygon_meets_ink
from gbdraw.layout.spatial import Aabb, bounding_aabb
from gbdraw.render.drawers.label_backing import feature_label_backing
from tests.utils.render_stage_equivalence import EquivalenceHarness

INPUTS = Path(__file__).resolve().parent / "test_inputs"
P1 = INPUTS / "NC_005856.1.gb"
BGC = INPUTS / "BGC0000708.gbk"
HMM = INPUTS / "HmmtDNA.gbk"
LAMBDA = INPUTS / "NC_001416.gb"
P1_ARGS = ("--separate_strands", "--track_type", "spreadout", "--labels", "both")
BGC_ARGS = ("--definition_font_size", "30", "--species", "<i>Genus species</i>", "--strain", "strain X-1", "--labels", "both")
# GC content and GC skew inside the scale, under the inner labels.
INSIDE_TRACKS = (
    "--circular_track_slot", "features:features",
    "--circular_track_slot", "ticks:ticks@side=inside",
    "--circular_track_slot", "gc_content:dinucleotide_content@side=inside",
    "--circular_track_slot", "gc_skew:dinucleotide_skew@side=inside",
)
# GC content and GC skew inside the features, the scale outside: inner labels on the GC paint, none near a number.
INSIDE_GC_ONLY = (
    "--circular_track_slot", "features:features",
    "--circular_track_slot", "gc_content:dinucleotide_content@side=inside",
    "--circular_track_slot", "gc_skew:dinucleotide_skew@side=inside",
)
# Lambda's regions inside the scale, GC content inside them: the inner labels meet the region labels.
LAMBDA_TRACKS = (
    "--annotation_table", str(INPUTS / "lambda_wrap_regions.tsv"), "--track_type", "spreadout", "--labels", "both",
    "--circular_track_slot", "features:features",
    "--circular_track_slot", "ticks:ticks@side=inside",
    "--circular_track_slot", "regions:annotations@set_id=regions,side=inside,overflow=compress",
    "--circular_track_slot", "gc_content:dinucleotide_content@side=inside",
)
# A box behind a label's letters, bound to its label (``feature_label_box``), cut away by its clip where it would
# cover other text (``feature_label_box_cut``).
BOX = re.compile(
    r'<rect aria-hidden="true"(?: clip-path="url\(#[^)]*\)")? data-label-feature-id="([^"]*)" fill="#ffffff"'
    r' fill-opacity="0.8"[^>]*/>'
)
CUT_BOX = re.compile(
    r'<rect aria-hidden="true" clip-path="url\(#([^)]*)\)" data-label-feature-id="([^"]*)" fill="#ffffff"'
    r' fill-opacity="0.8"[^>]*/>'
)
CLIP = re.compile(r'<clipPath id="([^"]*)"><path [^>]*\bd="([^"]*)"')


class _Drawn:
    """The inner labels the drawer was given, the letters of the numbers the tick groups drew, and what the
    record's data tracks paint, in one record assembly."""

    def __init__(self) -> None:
        self.numbers: list[CircularInkRing] = []
        self.inner_labels: list[CircularLabel] = []
        self.total_length = 0
        self.data_paint: tuple[CircularInk, ...] = ()
        # The axis, slots and paint sources each read of the data paint was given.
        self.data_paint_inputs: list[tuple[Any, Sequence[Any], Any]] = []
        # The convex parts of the drawn region labels' letters.
        self.region_letters: list[tuple[tuple[float, float], ...]] = []

    def over_numbers(self) -> list[str]:
        """The inner labels over a number's letters, by the placement's own test."""

        return [str(label["label_text"]) for label in labels_over_tick_numbers(self.inner_labels, self.numbers, self.total_length)]

    def on_data_paint(self) -> set[str]:
        """The feature ids of the inner labels whose letters (their box turned with them) meet the data paint."""

        style = FeatureLabelStyle("none", "none", False)
        on_paint: set[str] = set()
        for label in self.inner_labels:
            ink = circular_label_ink(label, self.total_length, style)
            letters = CircularInkPolygon(tuple(ink.from_label_frame(corner) for corner in (
                (ink.ink.min_x, ink.ink.min_y), (ink.ink.max_x, ink.ink.min_y),
                (ink.ink.max_x, ink.ink.max_y), (ink.ink.min_x, ink.ink.max_y),
            )))
            if polygon_meets_ink(letters, self.data_paint):
                on_paint.add(str(label["feature_id"]))
        return on_paint


def _draw(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, gbk: Path, args: tuple[str, ...]) -> tuple[str, _Drawn]:
    """Draw a one-record map with the command line; return its SVG and what its first record assembly drew, the drawn
    figure's. A figure whose labels warn is assembled again for each label fit row ``_checked_circular_drawing``
    verifies, at that row's settings; those assemblies are not the figure, so each assembly is captured on its own."""

    assemblies: list[_Drawn] = []
    current: _Drawn | None = None
    assemble_record = assemble._assemble_circular_record
    tick_layout = builders.tick_slot_layout
    track_ink = assemble._record_track_ink
    draw_labels = assemble.add_labels_group_on_canvas
    draw_annotations = assemble._draw_circular_annotation_slot

    def assembly(*args: Any, **kwargs: Any) -> Any:
        nonlocal current
        current = _Drawn()
        assemblies.append(current)
        try:
            return assemble_record(*args, **kwargs)
        finally:
            current = None

    def drawing() -> _Drawn:
        assert current is not None, "drawn outside a record assembly"
        return current

    def annotations(*args: Any, **kwargs: Any) -> Any:
        drawing().region_letters.extend(tuple(part) for label in kwargs["annotation_labels"] for part in label.parts)
        return draw_annotations(*args, **kwargs)

    def ticks(*args: Any, **kwargs: Any) -> Any:
        layout = tick_layout(*args, **kwargs)
        drawing().numbers.extend(number.letters for number in layout.numbers)
        return layout

    def paint(axis: Any, slots: Sequence[Any], sources: Any, annotation_labels: Any, **kwargs: Any) -> tuple[CircularInk, ...]:
        inks = track_ink(axis, slots, sources, annotation_labels, **kwargs)
        if kwargs.get("data_paint"):
            drawn = drawing()
            drawn.data_paint += inks
            drawn.data_paint_inputs.append((axis, slots, sources))
        return inks

    def labels(canvas: Any, gb_record: Any, canvas_config: Any, **kwargs: Any) -> Any:
        if kwargs["phase"] == "text":
            drawn = drawing()
            drawn.total_length = kwargs.get("display_length") or len(gb_record.seq)
            drawn.inner_labels.extend(
                label for label in kwargs["precalculated_labels"]
                if label.get("is_inner") and not label.get("is_embedded")
            )
        return draw_labels(canvas, gb_record, canvas_config, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(assemble, "_assemble_circular_record", assembly)
        # The drawing builds its tick groups through ``builders.tick_slot_layout``; the label stage reads its own.
        patch.setattr(builders, "tick_slot_layout", ticks)
        patch.setattr(assemble, "_record_track_ink", paint)
        patch.setattr(assemble, "add_labels_group_on_canvas", labels)
        patch.setattr(assemble, "_draw_circular_annotation_slot", annotations)
        out = tmp_path / "figure"
        circular_cli_module.circular_main(["--gbk", str(gbk), *args, "-o", str(out), "-f", "svg"])
    return (tmp_path / "figure.svg").read_text(encoding="utf-8"), assemblies[0]


def _boxed(svg: str) -> set[str]:
    """The feature ids of the labels drawn with a white box."""

    return set(BOX.findall(svg))


def _without_tick_numbers(monkeypatch: pytest.MonkeyPatch) -> None:
    """Place the labels as if the label stage were given no scale numbers."""

    radii: Callable[..., Any] = assemble.circular_label_radii
    monkeypatch.setattr(assemble, "circular_label_radii", lambda layout, *_numbers: radii(layout))


@pytest.mark.circular
def test_inner_labels_keep_off_the_scale_numbers(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """No inner label of NC_005856.1 (ticks inside the strands) is drawn over a scale number."""

    _, drawn = _draw(tmp_path, monkeypatch, P1, P1_ARGS)

    assert drawn.numbers and len(drawn.inner_labels) > 20
    assert drawn.over_numbers() == []


@pytest.mark.circular
def test_a_record_whose_inner_labels_reach_no_number_is_placed_as_before(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """BGC0000708 with a large definition: its inner labels come near the scale but over no number, so the numbers
    hold none of them and the figure is the one drawn without them; NC_005856.1, whose labels reach the numbers,
    is not."""

    svg, drawn = _draw(tmp_path / "with", monkeypatch, BGC, BGC_ARGS)
    assert drawn.numbers and drawn.inner_labels and drawn.over_numbers() == []
    held_p1, _ = _draw(tmp_path / "p1", monkeypatch, P1, P1_ARGS)

    _without_tick_numbers(monkeypatch)
    unheld, unheld_drawn = _draw(tmp_path / "without", monkeypatch, BGC, BGC_ARGS)
    unheld_p1, unheld_p1_drawn = _draw(tmp_path / "p1-without", monkeypatch, P1, P1_ARGS)

    assert unheld == svg
    assert unheld_drawn.over_numbers() == []
    assert unheld_p1 != held_p1 and unheld_p1_drawn.over_numbers()


@pytest.mark.circular
def test_inner_labels_are_held_inside_the_numbers_over_data_tracks_and_boxed_there(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """NC_005856.1 with GC content and GC skew inside the scale: the inner labels are held inside the numbers although
    the held places lie on the GC paint, and each inner label whose letters lie on that paint, and no other label,
    gets a white box."""

    svg, drawn = _draw(tmp_path / "held", monkeypatch, P1, P1_ARGS + INSIDE_TRACKS)
    _without_tick_numbers(monkeypatch)
    _, unheld = _draw(tmp_path / "unheld", monkeypatch, P1, P1_ARGS + INSIDE_TRACKS)

    assert unheld.over_numbers() and len(drawn.inner_labels) > 20
    assert drawn.over_numbers() == []
    assert drawn.data_paint and len(drawn.on_data_paint()) > 10
    assert _boxed(svg) == drawn.on_data_paint()


@pytest.mark.circular
def test_inner_labels_on_data_tracks_gain_a_box_and_nothing_else(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """HmmtDNA with GC content and GC skew inside the features: no inner label is near a number, some lie on the GC
    paint; the default draws a box behind each of those, and the figure without the boxes is the one an explicit
    ``--label_protection none`` draws."""

    args = ("--labels", "both", *INSIDE_GC_ONLY)
    svg, drawn = _draw(tmp_path / "auto", monkeypatch, HMM, args)
    plain, _ = _draw(tmp_path / "none", monkeypatch, HMM, (*args, "--label_protection", "none"))

    assert drawn.on_data_paint() and _boxed(svg) == drawn.on_data_paint()
    assert BOX.sub("", svg) == plain


@pytest.mark.circular
@pytest.mark.parametrize("protection", ["none", "halo", "box"])
def test_an_explicit_label_protection_holds_no_inner_label_onto_paint(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, protection: str
) -> None:
    """NC_005856.1 with GC content and GC skew inside the scale, where ``auto`` holds the inner labels inside the
    numbers onto the GC paint and boxes them there: under an explicit ``--label_protection`` that hold would put
    inner labels onto paint they were not on, so the figure is the one drawn without it, as before ``auto``. The
    data paint for the box is not built, and the boxes are those of ``box`` on every label with a leader, or none."""

    args = (*P1_ARGS, *INSIDE_TRACKS, "--label_protection", protection)
    svg, drawn = _draw(tmp_path / "explicit", monkeypatch, P1, args)
    _without_tick_numbers(monkeypatch)
    unheld, _ = _draw(tmp_path / "unheld", monkeypatch, P1, args)

    assert drawn.inner_labels and drawn.data_paint == ()
    assert svg == unheld
    assert bool(_boxed(svg)) is (protection == "box")


@pytest.mark.circular
@pytest.mark.parametrize("tracks", [(), INSIDE_TRACKS], ids=["held", "held-boxed-on-gc-paint"])
def test_a_warm_render_reuses_the_labels_held_off_the_numbers(tmp_path: Path, tracks: tuple[str, ...]) -> None:
    """In a Worker transaction the ``circular_labels`` stage of NC_005856.1 (inner labels held off the numbers;
    with GC tracks inside, also boxed on their paint after the stage) is built once: the same render again and a GC
    window change, which the labels do not read, reuse it."""

    harness = EquivalenceHarness("circular", tmp_path)
    args = ["--gbk", str(P1), *P1_ARGS, *tracks]
    first, again, window = (
        harness.warm(arguments).stages for arguments in (args, args, [*args, "--window", "500", "--step", "100"])
    )

    counts = [
        (stages.builds.get("circular_labels", 0), stages.hits.get("circular_labels", 0),
         stages.uncacheable.get("circular_labels", 0))
        for stages in (first, again, window)
    ]
    assert counts == [(1, 0, 0), (0, 1, 0), (0, 1, 0)]


# A pale highlight under lambda's inner labels from the features to the GC content (as Gallery's tobacco tints its
# regions), between these positions; its outline as the table gives it.
TINT_START, TINT_END = 22000, 36000
TINT_TRACKS = (
    "--labels", "both",
    "--circular_track_slot", "features:features",
    "--circular_track_slot",
    "tint:annotations@set_id=tint,side=overlay,anchor_slot=features,layer=underlay,to_slot=gc_content,"
    "marks=highlight,padding_px=0,show_labels=false,z=-1",
    "--circular_track_slot", "gc_content:dinucleotide_content@side=inside,r=0.56,w=0.08",
)


def _letter_turns(label: CircularLabel, total_length: int) -> tuple[float, float]:
    """The least and greatest turn (from the top, clockwise) of a label's letters' box corners."""

    ink = circular_label_ink(label, total_length, FeatureLabelStyle("none", "none", False))
    corners = [ink.from_label_frame(corner) for corner in (
        (ink.ink.min_x, ink.ink.min_y), (ink.ink.max_x, ink.ink.min_y),
        (ink.ink.max_x, ink.ink.max_y), (ink.ink.min_x, ink.ink.max_y),
    )]
    turns = [math.atan2(x, -y) / (2.0 * math.pi) % 1.0 for x, y in corners]
    return min(turns), max(turns)


@pytest.mark.circular
def test_a_label_on_an_annotation_fill_gets_no_box_one_across_its_outline_does(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Lambda's inner labels over a pale highlight with a black outline, and the GC content: a label whose letters
    lie only on the highlight's fill is legible and gets no box; the GC paint boxes the labels it boxes without the
    highlight; and the labels whose letters cross the highlight's end lines are boxed too, and no other. The box's
    paint (no fill) and the whole paint the definition-over-track check reads (with the fill) are measured apart
    when one assembly keeps its annotation measures for both, in either order."""

    table = tmp_path / "tint.tsv"
    table.write_text(
        "set_id\tid\tmark\tstart\tend\tfill\tfill_opacity\tstroke\tstroke_width\n"
        f"tint\tlate\thighlight\t{TINT_START}\t{TINT_END}\t#7b68b5\t0.18\t#000000\t2\n",
        encoding="utf-8",
    )
    plain, _ = _draw(tmp_path / "plain", monkeypatch, LAMBDA, TINT_TRACKS)
    tinted, drawn = _draw(tmp_path / "tint", monkeypatch, LAMBDA, ("--annotation_table", str(table), *TINT_TRACKS))
    start, end = TINT_START / drawn.total_length, TINT_END / drawn.total_length
    turns = [(str(label["feature_id"]), _letter_turns(label, drawn.total_length)) for label in drawn.inner_labels]
    across_ends = {feature_id for feature_id, (low, high) in turns if low < start < high or low < end < high}
    on_fill = {feature_id for feature_id, (low, high) in turns if start < low and high < end} - across_ends
    added = _boxed(tinted) - _boxed(plain)

    assert _boxed(plain) and len(on_fill - _boxed(plain)) >= 3
    assert not (on_fill & added)
    assert added and added <= across_ends

    axis, slots, sources = drawn.data_paint_inputs[0]

    def painted(data_paint: bool) -> list[str]:
        return [repr(ink) for ink in assemble._record_track_ink(axis, slots, sources, {}, data_paint=data_paint)]

    alone = {data_paint: painted(data_paint) for data_paint in (False, True)}
    assert alone[False] != alone[True]
    for order in ((False, True), (True, False)):
        with assemble.kept_annotation_measures(assemble.CircularAnnotationMeasures()):
            assert [painted(data_paint) for data_paint in order] == [alone[data_paint] for data_paint in order]


@pytest.mark.circular
def test_a_label_on_a_hatched_highlight_is_boxed_one_on_a_plain_fill_is_not(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Lambda's inner labels over a highlight filled plainly or hatched, with its default outline: a hatch is drawn
    lines through the letters, so every label whose letters lie inside the highlight gets a box, and on the plain
    fill none of them gains one (a label across the highlight's end lines is boxed for the outline in both)."""

    columns = "set_id\tid\tmark\tstart\tend\tfill\tfill_opacity\thatch_angle\thatch_color\n"
    tables = {}
    for name, hatch in (("plain", "\t"), ("hatched", "45\t#7b68b5")):
        tables[name] = tmp_path / f"{name}.tsv"
        tables[name].write_text(
            f"{columns}tint\tlate\thighlight\t{TINT_START}\t{TINT_END}\t#7b68b5\t0.18\t{hatch}\n", encoding="utf-8"
        )
    untinted, _ = _draw(tmp_path / "untinted", monkeypatch, LAMBDA, TINT_TRACKS)
    plain, drawn = _draw(tmp_path / "plain", monkeypatch, LAMBDA, ("--annotation_table", str(tables["plain"]), *TINT_TRACKS))
    hatched, _ = _draw(tmp_path / "hatched", monkeypatch, LAMBDA, ("--annotation_table", str(tables["hatched"]), *TINT_TRACKS))
    start, end = TINT_START / drawn.total_length, TINT_END / drawn.total_length
    turns = [(str(label["feature_id"]), _letter_turns(label, drawn.total_length)) for label in drawn.inner_labels]
    across_ends = {feature_id for feature_id, (low, high) in turns if low < start < high or low < end < high}
    on_tint = {feature_id for feature_id, (low, high) in turns if start < low and high < end} - across_ends

    assert len(on_tint - _boxed(untinted)) >= 3
    assert on_tint <= _boxed(hatched)
    assert not on_tint & (_boxed(plain) - _boxed(untinted))


@pytest.mark.circular
def test_a_turned_label_is_boxed_by_its_letters_not_by_the_box_around_them(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Lambda's inner labels turned along the radius (``--label_placement radial``) over a pale highlight whose end
    lines cross them where they lie aslant, so a turned label's upright bounding box is far wider than its letters:
    the labels whose letters cross an end line gain a box, and a label whose upright bounding box reaches an end line
    while its letters stay clear of it gains none."""

    table = tmp_path / "tint.tsv"
    start_bp, end_bp = 30700, 33400
    table.write_text(
        "set_id\tid\tmark\tstart\tend\tfill\tfill_opacity\tstroke\tstroke_width\n"
        f"tint\tdiagonal\thighlight\t{start_bp}\t{end_bp}\t#7b68b5\t0.18\t#000000\t2\n",
        encoding="utf-8",
    )
    tracks = (*TINT_TRACKS, "--label_placement", "radial")
    plain, _ = _draw(tmp_path / "plain", monkeypatch, LAMBDA, tracks)
    tinted, drawn = _draw(tmp_path / "tint", monkeypatch, LAMBDA, ("--annotation_table", str(table), *tracks))
    ends = (start_bp / drawn.total_length, end_bp / drawn.total_length)
    style = FeatureLabelStyle("none", "none", False)

    def straddles(points: Sequence[tuple[float, float]]) -> bool:
        turns = [math.atan2(x, -y) / (2.0 * math.pi) % 1.0 for x, y in points]
        return any(min(turns) < end < max(turns) for end in ends)

    across_ends: set[str] = set()
    upright_only: set[str] = set()
    for label in drawn.inner_labels:
        ink = circular_label_ink(label, drawn.total_length, style)
        letters = [ink.from_label_frame(corner) for corner in (
            (ink.ink.min_x, ink.ink.min_y), (ink.ink.max_x, ink.ink.min_y),
            (ink.ink.max_x, ink.ink.max_y), (ink.ink.min_x, ink.ink.max_y),
        )]
        upright = bounding_aabb(letters)
        assert upright is not None
        if straddles(letters):
            across_ends.add(str(label["feature_id"]))
        elif straddles([(x, y) for x in (upright.min_x, upright.max_x) for y in (upright.min_y, upright.max_y)]):
            upright_only.add(str(label["feature_id"]))
    added = _boxed(tinted) - _boxed(plain)

    assert upright_only - _boxed(plain), "no turned label whose upright box alone reaches an end line"
    assert added and added <= across_ends


V0145_WEB_CIRCULAR_SESSION = (
    Path(__file__).resolve().parent / "fixtures" / "sessions" / "tobacco-chloroplast.v50-web0145.gbdraw-session.json.gz"
)


@pytest.mark.circular
def test_a_session_saved_before_auto_replays_without_boxes(tmp_path: Path) -> None:
    """The v0.14.5 Web saved this Circular drawing (inner labels on, the default protection) with no
    ``labels.circular.protection`` in its request: it drew no box. Replay reads the unstated protection as that
    writer's ``none`` and draws no box; the same request stating ``auto`` boxes inner labels on the GC paint."""

    from dataclasses import replace

    from gbdraw.api import render_request
    from gbdraw.session import materialize_session, session_to_request
    from gbdraw.session_legacy_values import CIRCULAR_LABEL_PROTECTION_PATH

    circular_cli_module.circular_main(
        ["--session", str(V0145_WEB_CIRCULAR_SESSION), "-o", str(tmp_path / "replay"), "-f", "svg"]
    )
    with materialize_session(V0145_WEB_CIRCULAR_SESSION, output_directory=tmp_path / "session") as materialized:
        request = session_to_request(materialized)
        overrides = dict(request.options.config_overrides or {})
        auto = render_request(replace(request, options=replace(
            request.options, config_overrides={**overrides, CIRCULAR_LABEL_PROTECTION_PATH: "auto"}
        )))

    assert overrides[CIRCULAR_LABEL_PROTECTION_PATH] == "none"
    assert _boxed((tmp_path / "replay.svg").read_text(encoding="utf-8")) == set()
    assert any(_boxed(item.drawing.tostring()) for item in auto.items)


def _without_circular_protection(value: Any) -> Any:
    """``value`` (a Session document) with every statement of the Circular label protection taken out, as a writer
    before ``auto`` left it."""

    if isinstance(value, list):
        return [_without_circular_protection(item) for item in value]
    if not isinstance(value, dict):
        return value
    kept = {key: _without_circular_protection(item) for key, item in value.items() if key != "labels.circular.protection"}
    labels = kept.get("labels")
    if isinstance(labels, dict) and isinstance(labels.get("circular"), dict):
        labels["circular"].pop("protection", None)
    return kept


@pytest.mark.circular
def test_a_session_saved_before_auto_replays_its_held_figure_as_drawn(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """NC_005856.1 with the GC tracks inside the scale, saved as a Session that does not state the Circular protection,
    as every Session written before ``auto``: it replays with ``none``, without the hold that ``auto`` draws onto the
    GC paint, so as the figure drawn without the hold; the Session as saved now (``auto``) replays held and boxed."""

    import json
    import zipfile

    saved, old = tmp_path / "saved.gbdraw", tmp_path / "old.gbdraw"
    circular_cli_module.circular_main([
        "--gbk", str(P1), *P1_ARGS, *INSIDE_TRACKS, "-o", str(tmp_path / "saved"), "-f", "svg",
        "--save_session", "--session_output", str(saved),
    ])
    with zipfile.ZipFile(saved) as source, zipfile.ZipFile(old, "w", zipfile.ZIP_DEFLATED) as target:
        for entry in source.infolist():
            data = source.read(entry)
            if entry.filename == "gbdraw-session.json":
                document = json.loads(data)
                assert document != _without_circular_protection(document)
                data = json.dumps(_without_circular_protection(document)).encode("utf-8")
            target.writestr(entry.filename, data)

    def replay(session: Path, name: str) -> str:
        circular_cli_module.circular_main(["--session", str(session), "-o", str(tmp_path / name), "-f", "svg"])
        return (tmp_path / f"{name}.svg").read_text(encoding="utf-8")

    held, replayed = replay(saved, "held"), replay(old, "old")
    _without_tick_numbers(monkeypatch)
    unheld = replay(old, "unheld")

    assert _boxed(held) and BOX.sub("", held) != replayed
    assert replayed == unheld and not _boxed(replayed)


@pytest.mark.circular
def test_inner_labels_are_held_where_their_region_label_makes_way(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Lambda with its strands apart: inner labels over the scale numbers, and a region label inside them. Held off
    the numbers, an inner label meets the region label "Late region" where it is drawn first; the region label moves
    to another place along its region where the feature labels make way, and the choice reads the region labels
    drawn that way, so the held figure warns of no region label and is drawn, with no inner label over a number."""

    args = ("--separate_strands", *LAMBDA_TRACKS)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        svg, drawn = _draw(tmp_path / "held", monkeypatch, LAMBDA, args)
    _without_tick_numbers(monkeypatch)
    unheld, unheld_drawn = _draw(tmp_path / "unheld", monkeypatch, LAMBDA, args)

    assert unheld_drawn.over_numbers() and unheld_drawn.region_letters
    assert not drawn.over_numbers() and drawn.region_letters
    assert not [warning for warning in caught if "region label" in str(warning.message)]
    assert svg != unheld


def _inner_label(text: str, start: tuple[float, float], elbow: tuple[float, float], anchor: tuple[float, float]) -> CircularLabel:
    """A horizontal inner label at 3 o'clock of a 1,000 bp record, 60 x 10 px, its text running left of ``start``, its
    leader from ``start`` to ``elbow`` to its feature at ``anchor``."""

    return CircularLabel(
        track_id=0, label_text=text, feature_id=text, stable_id=text, input_order=0, preferred_middle=250.0,
        preferred_angle_deg=0.0, middle=250.0, start=240.0, end=260.0, middle_x=elbow[0], middle_y=elbow[1],
        feature_middle_x=anchor[0], feature_middle_y=anchor[1], feature_anchor_x=anchor[0], feature_anchor_y=anchor[1],
        feature_inner_radius_px=390.0, feature_center_radius_px=400.0, feature_outer_radius_px=410.0,
        track_preset="middle", width_px=60.0, height_px=10.0, strand="positive", is_embedded=False, font_size=10.0,
        font_family="Liberation Sans", font_style="normal", is_inner=True, start_x=start[0], start_y=start[1],
        leader_start_x=start[0], leader_start_y=start[1],
    )


def _chosen(
    first_b: CircularLabel,
    held_b: CircularLabel,
    protection: LabelProtection,
    region_warnings: Callable[[Sequence[CircularLabel]], LabelFit] = lambda _labels: LabelFit(0, 0),
) -> tuple[bool, PlacedCircularLabels]:
    """Whether the placement held with ``held_b`` has no fit defect, and the one ``held_unless_worse`` draws, for "A"
    (its text left of x 270, its leader along y 0 to x 400) with ``first_b`` placed and ``held_b`` held, the region
    labels warning of ``region_warnings`` (none by default) with each."""

    first_a = _inner_label("A", (270.0, 0.0), (380.0, 0.0), (400.0, 0.0))
    first = PlacedCircularLabels([first_a, first_b])
    held = PlacedCircularLabels([CircularLabel(**first_a), held_b])
    chosen = held_unless_worse(
        first._replace(held=held),
        (),
        total_length=1000,
        definition_text=(),
        region_warnings=region_warnings,
        style=FeatureLabelStyle(protection, "none", False),
        track_paint=lambda: (),
    )
    return not circular_label_defects(held.labels, 1000), chosen


_FIRST_B = _inner_label("B", (350.0, 60.0), (360.0, 70.0), (400.0, 80.0))


@pytest.mark.parametrize("protection", ["auto", "none"])
def test_a_held_placement_that_runs_a_leader_through_another_label_is_not_drawn(protection: LabelProtection) -> None:
    """Holding the inner labels moves the letters of "B" onto the leader of "A" (no boxes overlap, no leaders
    cross): a leader through another label's letters that the placement without the hold does not draw, so that
    placement is drawn (NC_001568.1 with ``--track_type middle --labels both`` drew 4 more of them with the hold)."""

    fits, chosen = _chosen(_FIRST_B, _inner_label("B", (350.0, 3.0), (360.0, 15.0), (400.0, 30.0)), protection)

    assert fits
    assert chosen.labels == [_inner_label("A", (270.0, 0.0), (380.0, 0.0), (400.0, 0.0)), _FIRST_B]


@pytest.mark.parametrize("protection", ["auto", "none"])
def test_a_held_placement_whose_leader_runs_only_through_the_room_around_letters_is_drawn(
    protection: LabelProtection,
) -> None:
    """The leader of "A" runs through the box of the held "B" below its letters, not through them: no reader sees a
    leader through a word, so the hold is drawn (NC_001879 with ``--track_type spreadout`` keeps five labels off
    the scale numbers this way)."""

    held_b = _inner_label("B", (350.0, -4.0), (360.0, -15.0), (400.0, -30.0))

    fits, chosen = _chosen(_FIRST_B, held_b, protection)

    assert fits
    assert chosen.labels[1] == held_b


@pytest.mark.parametrize("protection", ["auto", "none"])
def test_a_held_placement_whose_region_labels_warn_of_more_is_not_drawn(protection: LabelProtection) -> None:
    """The held placement that is drawn above, where its region labels would overlap one more label than the
    placement without the hold: the region labels would warn of more, so the placement without the hold is drawn."""

    held_b = _inner_label("B", (350.0, -4.0), (360.0, -15.0), (400.0, -30.0))

    def region_warnings(labels: Sequence[CircularLabel]) -> LabelFit:
        return LabelFit(0, 0, region_overlaps=int(labels[1] == held_b))

    fits, chosen = _chosen(_FIRST_B, held_b, protection, region_warnings)

    assert fits
    assert chosen.labels == [_inner_label("A", (270.0, 0.0), (380.0, 0.0), (400.0, 0.0)), _FIRST_B]


def _turns_point(radius: float, turn: float) -> tuple[float, float]:
    """A point at ``radius`` and ``turn`` (from the top, clockwise) around the circle centre."""

    return radius * math.sin(2.0 * math.pi * turn), -radius * math.cos(2.0 * math.pi * turn)


def _number_corners(ring: CircularInkRing) -> list[tuple[float, float]]:
    """The corners and arc middles of a scale number's letters."""

    span = (ring.end_turn - ring.start_turn) % 1.0
    turns = (ring.start_turn, ring.start_turn + 0.5 * span, ring.start_turn + span)
    return [_turns_point(radius, turn) for radius in (ring.band.inner_px, ring.band.outer_px) for turn in turns]


def _cuts(path_data: str) -> list[Aabb]:
    """The boxes a clip's path cuts out: every closed figure after its first."""

    boxes = []
    for figure in path_data.split("Z")[1:]:
        values = [float(value) for value in re.findall(r"-?[0-9.]+", figure)]
        if values:
            xs, ys = values[0::2], values[1::2]
            boxes.append(Aabb(min(xs), min(ys), max(xs), max(ys)))
    return boxes


@pytest.mark.circular
@pytest.mark.parametrize(
    "track_args",
    [("--track_type", "middle"), ("--track_type", "tuckin"), ("--separate_strands", "--track_type", "tuckin")],
    ids=["middle", "tuckin", "separate-strands-tuckin"],
)
def test_a_box_hides_no_region_label_or_scale_number(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, track_args: tuple[str, ...]
) -> None:
    """Lambda with ``--track_type middle``: "HNH endonuclease" lies on the GC paint and its letters reach the region
    label "Late region", which no other place clears (the figure warns of it): its box is cut away over every letter
    of a region label or scale number it would cover, so a box never hides other text. Every other boxed label is
    checked alike, and so are the boxes of ``tuckin``, with the strands together and apart, whose labels warn of
    crossing leaders: the letters a box is checked against are the drawn figure's, not those of the label fit rows
    assembled after it."""

    svg, drawn = _draw(tmp_path, monkeypatch, LAMBDA, (*LAMBDA_TRACKS, *track_args))
    style = FeatureLabelStyle("none", "auto", False)
    clips = dict(CLIP.findall(svg))
    cuts = {feature_id: _cuts(clips[clip_id]) for clip_id, feature_id in CUT_BOX.findall(svg)}
    others = [*(point for part in drawn.region_letters for point in part), *(
        point for ring in drawn.numbers for point in _number_corners(ring)
    )]

    covered: dict[str, list[tuple[float, float]]] = {}
    for label in drawn.inner_labels:
        feature_id = str(label["feature_id"])
        if feature_id not in _boxed(svg):
            continue
        ink = circular_label_ink(label, drawn.total_length, style)
        box = feature_label_backing(ink)
        for x, y in (ink.to_label_frame(point) for point in others):
            if box.min_x + 1e-6 < x < box.max_x - 1e-6 and box.min_y + 1e-6 < y < box.max_y - 1e-6:
                covered.setdefault(feature_id, []).append((x, y))

    assert drawn.region_letters and covered
    for feature_id, points in covered.items():
        assert all(
            any(cut.min_x - 0.01 <= x <= cut.max_x + 0.01 and cut.min_y - 0.01 <= y <= cut.max_y + 0.01 for cut in cuts.get(feature_id, ()))
            for x, y in points
        ), feature_id
