"""GC content and GC skew drawn as an area or a line, from a baseline of their own, GC content below it in a colour
of its own: the config leaves ``objects.gc_content.{style,negative_color,baseline}`` and
``objects.gc_skew.{style,baseline}``, their CLI options, and a Session the CLI writes.

At their defaults (``area``, no negative colour, ``auto``) both tracks draw as they did before the leaves existed:
``auto`` is the series mean of a deviation track and the depth rule of a GC content track in percent.
"""

from __future__ import annotations

import math
import random
import re
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.skew import skew_df
from gbdraw.api.assembly_inputs import CircularAssemblyInputs, LinearAssemblyInputs
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.diagram import assemble_circular_diagram_from_record, assemble_linear_diagram_from_records
from gbdraw.config.models import CircularRenderProfile, GbdrawConfig
from gbdraw.config.toml import load_config_toml
from gbdraw.configurators import GcContentConfigurator, GcSkewConfigurator
from gbdraw.exceptions import ValidationError
from gbdraw.io.colors import load_default_colors
from gbdraw.layout.circular_ink import CircularInkProfile, CircularInkRing
from gbdraw.layout.record_coordinates import RecordDisplayTransform
from gbdraw.render.drawers.circular.numeric_series import circular_series_ink, draw_circular_series
from gbdraw.render.drawers.linear.numeric_series import draw_linear_series
from gbdraw.render.numeric_series import SERIES_PAINT_ATTRIBUTE, gc_content_series, gc_skew_series
from gbdraw.svg.circular_tracks import CircularTrackPlace
from gbdraw.svg.elements import Group
from gbdraw.svg.linear_tracks import LinearTrackFrame
from tests.utils.cli_in_process import run_gbdraw
from tests.utils.session_files import read_session_payload

_SVG = "{http://www.w3.org/2000/svg}"
MITO = Path(__file__).resolve().parent / "test_inputs" / "HmmtDNA.gbk"
GC_COLOUR = "#a1a1a1"
SKEW_HIGH = "#6dded3"
SKEW_LOW = "#ad72e3"
MODES = ["circular", "linear"]


def _record(length: int = 2000) -> SeqRecord:
    """A record whose GC content varies and whose GC skew has a mean well above 0 (G-rich first half)."""

    rng = random.Random(7)
    bases = []
    for block in range(length // 100):
        gc_share = 0.3 + 0.4 * (block % 5) / 4
        g_share = 0.75 if block < length // 200 else 0.45
        for _ in range(100):
            if rng.random() < gc_share:
                bases.append("G" if rng.random() < g_share else "C")
            else:
                bases.append(rng.choice("AT"))
    record = SeqRecord(Seq("".join(bases)), id="rec1", name="rec1")
    record.annotations["molecule_type"] = "DNA"
    return record


def _svg(mode: str, record: SeqRecord | None = None, **overrides: object) -> str:
    common = dict(legend="left", cfg=apply_config_overrides(None, overrides), window=100, step=50)
    if mode == "circular":
        return assemble_circular_diagram_from_record(record or _record(), CircularAssemblyInputs(**common)).tostring()
    return assemble_linear_diagram_from_records([_record()], LinearAssemblyInputs(**common)).tostring()


def _slot_paths(svg: str, slot_id: str) -> list[ET.Element]:
    """The series paths of one GC slot (its white background left out)."""

    root = ET.fromstring(svg)
    (slot,) = [element for element in root.iter(f"{_SVG}g") if element.get("data-gbdraw-slot-id") == slot_id]
    return [path for path in slot.iter(f"{_SVG}path") if path.get("fill") != "white"]


def _legend_rows(svg: str) -> set[tuple[str, str]]:
    root = ET.fromstring(svg)
    rows = set()
    for row in root.iter(f"{_SVG}g"):
        key = row.get("data-legend-key")
        if key is not None:
            swatch = row.find(f"{_SVG}path")
            assert swatch is not None
            rows.add((key, str(swatch.get("fill"))))
    return rows


def _configs(**overrides: object) -> tuple[GcContentConfigurator, GcSkewConfigurator]:
    profile = CircularRenderProfile(apply_config_overrides(None, overrides))
    colours = load_default_colors("", "default")
    return (
        GcContentConfigurator(100, 50, "GC", profile, colours),
        GcSkewConfigurator(100, 50, "GC", profile, colours),
    )


def _frame():
    return skew_df(_record(), 100, 50, "GC", circular=True)


# (1) GC content as a line.


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("gc_mode", ["deviation", "percent"])
def test_a_gc_content_line_strokes_its_value_line_without_a_fill(mode: str, gc_mode: str) -> None:
    svg = _svg(mode, **{"objects.gc_content.style": "line", "objects.gc_content.mode": gc_mode})

    (line,) = [path for path in _slot_paths(svg, "gc_content") if path.get("stroke") == GC_COLOUR]
    assert (line.get("fill"), line.get("stroke-width")) == ("none", "1.0")
    # An open line: no close back to the baseline (and no baseline circle of a deviation track).
    assert "z" not in (line.get("d") or "").lower()
    # Its Legend row stays one row filled in the series colour.
    assert {row for row in _legend_rows(svg) if row[0] == "GC content"} == {("GC content", GC_COLOUR)}


# (2) GC content's negative colour.


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("gc_mode", ["deviation", "percent"])
def test_gc_content_fills_below_its_baseline_in_its_negative_colour(mode: str, gc_mode: str) -> None:
    overrides: dict[str, object] = {"objects.gc_content.negative_color": "#ff0000", "objects.gc_content.mode": gc_mode}
    if gc_mode == "percent":
        overrides["objects.gc_content.baseline"] = 50
    svg = _svg(mode, **overrides)

    paths = _slot_paths(svg, "gc_content")
    (above,) = [path for path in paths if path.get("fill") == GC_COLOUR]
    (below,) = [path for path in paths if path.get("fill") == "#ff0000"]
    assert below.get("clip-path", "").startswith("url(#")
    assert above.get("d") == below.get("d")
    # The record's GC content runs from 30 % to 70 %, so the track draws below its baseline in both modes: two
    # Legend rows, (+) in the series colour and (-) in the negative colour (OV-4541).
    assert {row for row in _legend_rows(svg) if row[0].startswith("GC content")} == {
        ("GC content (+)", GC_COLOUR),
        ("GC content (-)", "#ff0000"),
    }


def test_a_negative_colour_equal_to_the_series_colour_paints_nothing_more() -> None:
    assert _svg("linear", **{"objects.gc_content.negative_color": GC_COLOUR}) == _svg("linear")


# (3) A numeric baseline in percent mode.


def test_a_percent_baseline_closes_the_area_at_that_percent() -> None:
    content, _ = _configs(**{"objects.gc_content.mode": "percent", "objects.gc_content.baseline": 50})
    samples = gc_content_series(content, _frame()).samples
    assert samples is not None and samples.baseline == pytest.approx(0.5)
    # Within a 20-70 % axis, 50 % is three fifths up; a number outside the axis is held at its edge.
    content, _ = _configs(**{"objects.gc_content.mode": "percent", "objects.gc_content.min_percent": 20,
                             "objects.gc_content.max_percent": 70, "objects.gc_content.baseline": 50})
    assert gc_content_series(content, _frame()).samples.baseline == pytest.approx(0.6)  # type: ignore[union-attr]
    for baseline, fraction in ((90, 1.0), (10, 0.0)):
        content, _ = _configs(**{"objects.gc_content.mode": "percent", "objects.gc_content.min_percent": 20,
                                 "objects.gc_content.max_percent": 70, "objects.gc_content.baseline": baseline})
        assert gc_content_series(content, _frame()).samples.baseline == pytest.approx(fraction)  # type: ignore[union-attr]


@pytest.mark.parametrize("mode", MODES)
def test_a_percent_baseline_moves_the_drawn_area(mode: str) -> None:
    percent = {"objects.gc_content.mode": "percent"}
    assert _svg(mode, **percent, **{"objects.gc_content.baseline": "auto"}) == _svg(mode, **percent)
    assert _svg(mode, **percent, **{"objects.gc_content.baseline": 50}) != _svg(mode, **percent)


# (4) The deviation centre: auto is the mean, a number is that value.


def test_a_skew_baseline_of_zero_centres_the_deviation_on_zero() -> None:
    frame = _frame()
    assert float(frame["GC skew"].mean()) > 0.05
    _, skew = _configs(**{"objects.gc_skew.baseline": 0})
    scale = gc_skew_series(skew, frame).samples.deviation  # type: ignore[union-attr]
    assert scale is not None and scale.centre == 0.0
    assert scale.max_diff == pytest.approx(float(frame["GC skew"].abs().max()))
    _, skew = _configs()
    assert gc_skew_series(skew, frame).samples.deviation.centre == pytest.approx(frame["GC skew"].mean())  # type: ignore[union-attr]


def test_a_gc_content_baseline_is_a_percent_in_deviation_mode() -> None:
    content, _ = _configs(**{"objects.gc_content.baseline": 50})
    scale = gc_content_series(content, _frame()).samples.deviation  # type: ignore[union-attr]
    assert scale is not None and scale.centre == pytest.approx(0.5)


@pytest.mark.parametrize("mode", MODES)
def test_mean_draws_as_auto_and_zero_moves_the_skew_track(mode: str) -> None:
    auto = _svg(mode)
    assert _svg(mode, **{"objects.gc_skew.baseline": "mean", "objects.gc_content.baseline": "mean"}) == auto
    assert _svg(mode, **{"objects.gc_skew.baseline": 0}) != auto


# (5) GC skew as a line.


@pytest.mark.parametrize("mode", MODES)
def test_a_skew_line_strokes_high_above_and_low_below(mode: str) -> None:
    svg = _svg(mode, **{"objects.gc_skew.style": "line"})

    paths = _slot_paths(svg, "gc_skew")
    (above,) = [path for path in paths if path.get("stroke") == SKEW_HIGH]
    (below,) = [path for path in paths if path.get("stroke") == SKEW_LOW]
    assert (above.get("fill"), above.get("stroke-width")) == ("none", "1.0")
    assert (below.get("fill"), below.get("stroke-width")) == ("none", "1.0")
    assert below.get("clip-path", "").startswith("url(#")
    assert "z" not in (above.get("d") or "").lower()
    # The Legend keeps the (+) and (-) rows in their fills.
    skew_rows = {row for row in _legend_rows(svg) if row[0].startswith("GC skew")}
    assert skew_rows == {("GC skew (+)", SKEW_HIGH), ("GC skew (-)", SKEW_LOW)}


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("style", ["area", "line"])
def test_a_line_series_path_and_its_clipped_copy_say_their_colour_paints_the_stroke(mode: str, style: str) -> None:
    """The Web paints a palette colour on the attribute the path states (a line's stroke), not on one it guesses
    from the path's paint or from a request: an area writes nothing, so an area figure is as before."""

    svg = _svg(mode, **{"objects.gc_content.style": style, "objects.gc_content.negative_color": "#ff0000",
                        "objects.gc_skew.style": style})
    paint = "stroke" if style == "line" else "fill"
    for slot_id, colours in (("gc_content", {GC_COLOUR, "#ff0000"}), ("gc_skew", {SKEW_HIGH, SKEW_LOW})):
        series = [path for path in _slot_paths(svg, slot_id) if path.get(paint) in colours]
        assert len(series) == 2 and sum(path.get("clip-path") is not None for path in series) == 1, slot_id
        assert {path.get(SERIES_PAINT_ATTRIBUTE) for path in series} == {"stroke" if style == "line" else None}, slot_id
    assert (SERIES_PAINT_ATTRIBUTE in svg) == (style == "line")


@pytest.mark.parametrize(("slot_id", "colour"), [("gc_content", GC_COLOUR), ("gc_skew", SKEW_HIGH), ("gc_skew", SKEW_LOW)])
def test_a_circular_deviation_line_runs_round_to_its_first_sample(slot_id: str, colour: str) -> None:
    # The area of a whole circular molecule is a closed ring; its line, with no area to close it, runs on from the
    # last window to 12 o'clock on the first window's value, so the ring has no gap at the origin.
    style = {"gc_content": "objects.gc_content.style", "gc_skew": "objects.gc_skew.style"}[slot_id]
    record = _record()
    record.annotations["topology"] = "circular"
    svg = _svg("circular", record, **{style: "line"})
    (line,) = [path for path in _slot_paths(svg, slot_id) if path.get("stroke") == colour]
    points = re.findall(r"(-?[\d.]+)[ ,](-?[\d.]+)", line.get("d") or "")
    assert points[0] == points[-1]


# (6) The Circular ink of a deviation line.


def test_a_deviation_line_inks_its_line_alone() -> None:
    place = CircularTrackPlace(100.0, 2000, 20.0, 0.8, RecordDisplayTransform(2000, 1, 1, None, True))
    _, skew = _configs(**{"objects.gc_skew.style": "line"})
    inks = circular_series_ink(gc_skew_series(skew, _frame()), place)
    assert len(inks) == 1 and isinstance(inks[0], CircularInkProfile)
    _, skew = _configs(**{"objects.gc_skew.stroke_color": "black", "objects.gc_skew.stroke_width": 1.0})
    area = circular_series_ink(gc_skew_series(skew, _frame()), place)
    assert [type(ink) for ink in area] == [CircularInkProfile, CircularInkRing]


# (7) A series that draws nothing (``NumericSeriesPlot.draws``) paints no mark; its ink is its baseline, its place.


def _flat_frame():
    """A frame whose windows all hold one GC content and one GC skew: each deviation series lies on its baseline."""

    frame = _frame()
    frame["GC content"] = 0.4
    frame["GC skew"] = 0.0
    return frame


_FLAT_PLACE = CircularTrackPlace(100.0, 2000, 20.0, 0.8, RecordDisplayTransform(2000, 1, 1, None, True))


def _flat_plots(**overrides: object):
    content, skew = _configs(**overrides)
    return gc_content_series(content, _flat_frame()), gc_skew_series(skew, _flat_frame())


def test_a_flat_deviation_series_paints_nothing_in_either_mode() -> None:
    """Its fill would be zero high: between the chords of its windows and its baseline circle it rasterized as a
    faint ring in its colours. The ring is its baseline alone, so without a stroke that shows it draws nothing."""

    for plot in _flat_plots():
        assert not plot.draws
        assert len(draw_circular_series(Group(), plot, _FLAT_PLACE, "flat", None).elements) == 0
        assert len(draw_linear_series(Group(), plot, LinearTrackFrame(0.0, 0.0, 2000, 600.0, 24.0), "flat").elements) == 0
        # Its ink stays its baseline without width: the ring's place, which the layout keeps.
        (ink,) = circular_series_ink(plot, _FLAT_PLACE)
        assert isinstance(ink, CircularInkProfile)
        base = _FLAT_PLACE.radius * _FLAT_PLACE.norm_factor
        assert [*ink.inner_px, *ink.outer_px] == pytest.approx([base] * (2 * len(ink.turns)))


def test_a_flat_deviation_series_with_a_stroke_draws_its_baseline() -> None:
    overrides = {
        f"objects.{kind}.{leaf}": value
        for kind in ("gc_content", "gc_skew")
        for leaf, value in (("stroke_color", "black"), ("stroke_width", 1.0))
    }
    for plot in _flat_plots(**overrides):
        assert plot.draws
        assert draw_circular_series(Group(), plot, _FLAT_PLACE, "flat", None).elements
        assert draw_linear_series(Group(), plot, LinearTrackFrame(0.0, 0.0, 2000, 600.0, 24.0), "flat").elements
        assert CircularInkRing in {type(ink) for ink in circular_series_ink(plot, _FLAT_PLACE)}


def test_a_gg_skew_of_the_mitochondrion_draws_no_path() -> None:
    """``gbdraw circular -n GG``: no window of the record holds a GG skew other than 0."""

    record = SeqIO.read(MITO, "genbank")
    svg = assemble_circular_diagram_from_record(
        record, CircularAssemblyInputs(legend="left", cfg=apply_config_overrides(None, {}), dinucleotide="GG")
    ).tostring()
    assert _slot_paths(svg, "gc_skew") == []
    assert _slot_paths(svg, "gc_content")


def _ring_radii(svg_path: Path, slot_id: str) -> tuple[float, float]:
    """The smallest and largest distance from the centre of the points of one slot's series paths."""

    radii = [
        math.hypot(float(x), float(y))
        for path in _slot_paths(svg_path.read_text(encoding="utf-8"), slot_id)
        for x, y in re.findall(r"[ML](-?[\d.]+) (-?[\d.]+)", path.get("d", ""))
    ]
    return min(radii), max(radii)


@pytest.mark.circular
@pytest.mark.parametrize(("skew_width", "radii"), [("4", (235.509, 308.404)), ("2", (236.510, 309.405))])
def test_a_flat_skew_keeps_the_place_of_the_rings_beside_it(
    skew_width: str, radii: tuple[float, float], tmp_path: Path
) -> None:
    """The tick labels next to a flat skew keep their margin from its baseline, the ring's place, so the GC content
    ring inside it stays where it is (PD-OI-2266): its radii as before the skew stopped painting."""

    result = run_gbdraw(
        [
            "circular", "--gbk", str(MITO), "-n", "GG", "--circular_track_order", "features,ticks,gc_skew,gc_content",
            "--gc_skew_width", skew_width, "-o", "figure", "-f", "svg",
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    assert _slot_paths((tmp_path / "figure.svg").read_text(encoding="utf-8"), "gc_skew") == []
    assert _ring_radii(tmp_path / "figure.svg", "gc_content") == pytest.approx(radii, abs=1e-3)


# (8) Validation, by the leaf's path.


@pytest.mark.parametrize(
    ("path", "value"),
    [
        ("objects.gc_content.style", "dots"),
        ("objects.gc_skew.style", "dots"),
        ("objects.gc_content.negative_color", "notacolour"),
        ("objects.gc_content.baseline", "median"),
        ("objects.gc_skew.baseline", float("inf")),
        ("objects.gc_skew.baseline", True),
        # No GC content lies outside 0-100 % and no GC skew outside -1..1: such a baseline draws a flat line.
        ("objects.gc_content.baseline", 100.5),
        ("objects.gc_content.baseline", -1),
        ("objects.gc_content.baseline", "150"),
        ("objects.gc_skew.baseline", 1.5),
        ("objects.gc_skew.baseline", -1.01),
    ],
)
def test_a_bad_value_is_refused_with_its_path(path: str, value: object) -> None:
    with pytest.raises(ValidationError) as refused:
        apply_config_overrides(None, {path: value})
    assert refused.value.diagnostic is not None
    assert refused.value.diagnostic.get("code") == "INPUT_INVALID"
    assert refused.value.diagnostic.get("configPath") == path


@pytest.mark.parametrize(("path", "value"), [("objects.gc_content.baseline", 150), ("objects.gc_skew.baseline", 5)])
def test_web_generate_names_the_baseline_out_of_its_range(path: str, value: float) -> None:
    from gbdraw.web_support.error_adapter import serialize_web_error

    with pytest.raises(ValidationError) as refused:
        apply_config_overrides(None, {path: value})
    payload = serialize_web_error(refused.value, operation="generate", stage="render")
    assert (payload["code"], payload["context"].get("configPath")) == ("INPUT_INVALID", path)


@pytest.mark.parametrize(
    ("path", "value"),
    [
        ("objects.gc_content.baseline", 0),
        ("objects.gc_content.baseline", 100),
        ("objects.gc_skew.baseline", -1),
        ("objects.gc_skew.baseline", 1),
    ],
)
def test_a_baseline_at_either_end_of_its_range_is_kept(path: str, value: float) -> None:
    section = path.split(".")[1]
    assert getattr(apply_config_overrides(None, {path: value}).objects, section).baseline == value


@pytest.mark.parametrize(
    ("section", "leaf", "value"),
    [("gc_content", "style", "dots"), ("gc_content", "baseline", "median"), ("gc_skew", "baseline", "nan")],
)
def test_a_bad_value_in_a_config_file_is_refused(section: str, leaf: str, value: str) -> None:
    raw = load_config_toml("gbdraw.data", "config.toml")
    raw["objects"][section][leaf] = value
    with pytest.raises(ValidationError):
        GbdrawConfig.from_dict(raw)


def test_a_config_file_reads_its_words_in_any_case_and_a_number_as_text() -> None:
    raw = load_config_toml("gbdraw.data", "config.toml")
    raw["objects"]["gc_content"].update(style="Line", baseline="MEAN")
    raw["objects"]["gc_skew"].update(style="AREA", baseline="0.1")
    config = GbdrawConfig.from_dict(raw)
    assert (config.objects.gc_content.style, config.objects.gc_content.baseline) == ("line", "mean")
    assert (config.objects.gc_skew.style, config.objects.gc_skew.baseline) == ("area", 0.1)


# The CLI options, and (9) the Session the CLI writes.


def _gbdraw(monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], *args: str) -> tuple[int, str]:
    from gbdraw import cli

    monkeypatch.setattr(sys, "argv", ["gbdraw", *args])
    try:
        cli.main()
        status = 0
    except SystemExit as exit_:
        status = int(exit_.code or 0)
    return status, capsys.readouterr().err


@pytest.mark.parametrize(
    ("option", "value"),
    [
        ("--gc_content_style", "dots"),
        ("--gc_skew_style", "dots"),
        ("--gc_content_baseline", "median"),
        ("--gc_skew_baseline", "inf"),
        ("--gc_content_baseline", "150"),
        ("--gc_skew_baseline", "-2"),
        ("--gc_content_negative_color", "notacolour"),
    ],
)
def test_the_cli_refuses_a_bad_value_by_its_option(
    option: str, value: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    status, err = _gbdraw(monkeypatch, capsys, "linear", "--gbk", str(MITO), option, value, "-o", str(tmp_path / "x"),
                          "-f", "svg")
    assert status == 2
    # The option's own check refuses the value (not argparse's "unrecognized arguments").
    assert f"argument {option}:" in err


@pytest.mark.parametrize("mode", MODES)
def test_a_cli_session_holds_the_gc_series_leaves_only_when_set(
    mode: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def run(name: str, *args: str) -> tuple[dict, str]:
        session = tmp_path / f"{name}.gbdraw"
        status, err = _gbdraw(monkeypatch, capsys, mode, "--gbk", str(MITO), *args, "-o", str(tmp_path / name),
                              "-f", "svg", "--save_session", "--session_output", str(session), "--overwrite")
        assert status == 0, err
        config = read_session_payload(session)["drawings"][0]["renderRequest"]["diagramOptions"]["config"]
        return config, (tmp_path / f"{name}.svg").read_text(encoding="utf-8")

    plain, _ = run("plain")
    assert not {"style", "negative_color", "baseline"} & set(plain["objects"]["gc_content"])
    assert not {"style", "baseline"} & set(plain["objects"]["gc_skew"])

    edited, drawn = run(
        "edited",
        "--gc_content_style", "line", "--gc_content_negative_color", "#ff0000", "--gc_content_baseline", "mean",
        "--gc_skew_style", "line", "--gc_skew_baseline", "0",
    )
    assert {key: edited["objects"]["gc_content"][key] for key in ("style", "negative_color", "baseline")} == {
        "style": "line", "negative_color": "#ff0000", "baseline": "mean"}
    assert {key: edited["objects"]["gc_skew"][key] for key in ("style", "baseline")} == {"style": "line", "baseline": 0.0}

    # The Session replays to the same figure.
    replay = tmp_path / "replay"
    status, err = _gbdraw(monkeypatch, capsys, mode, "--session", str(tmp_path / "edited.gbdraw"), "-o", str(replay),
                          "-f", "svg")
    assert status == 0, err
    assert replay.with_suffix(".svg").read_text(encoding="utf-8") == drawn


def test_the_gc_series_flags_name_each_value_option_as_the_parser_spells_it() -> None:
    """``describe_gc_series_flags`` (the Web's ``GC_SERIES_FLAGS``, generated) gives the option of every GC content and
    GC skew config leaf a value option sets, as both commands' parsers spell it; ``gc_series_overrides`` sets each of
    those leaves from that option."""

    import argparse

    from gbdraw.circular import _get_args as circular_args
    from gbdraw.cli_utils.common import describe_gc_series_flags
    from gbdraw.cli_utils.diagram_run import gc_series_overrides
    from gbdraw.linear import _get_args as linear_args

    flags = describe_gc_series_flags()
    assert list(flags) == [
        "objects.gc_content.mode", "objects.gc_content.axis_labels", "objects.gc_content.min_percent",
        "objects.gc_content.max_percent", "objects.gc_content.large_tick_interval",
        "objects.gc_content.small_tick_interval", "objects.gc_content.tick_font_size", "objects.gc_content.style",
        "objects.gc_content.negative_color", "objects.gc_content.baseline", "objects.gc_skew.style",
        "objects.gc_skew.baseline",
    ]
    values = {
        "objects.gc_content.mode": "percent", "objects.gc_content.axis_labels": "numbered",
        "objects.gc_content.min_percent": "10", "objects.gc_content.max_percent": "90",
        "objects.gc_content.large_tick_interval": "20", "objects.gc_content.small_tick_interval": "5",
        "objects.gc_content.tick_font_size": "9", "objects.gc_content.style": "line",
        "objects.gc_content.negative_color": "#ff0000", "objects.gc_content.baseline": "mean",
        "objects.gc_skew.style": "line", "objects.gc_skew.baseline": "0",
    }
    for parse in (circular_args, linear_args):
        args: argparse.Namespace = parse(["--gbk", str(MITO), *[token for path, flag in flags.items()
                                                                 for token in (flag, values[path])]])
        overrides = gc_series_overrides(args, gc_content_mode=args.gc_content_mode)
        assert {path: overrides[path] for path in flags} == {
            "objects.gc_content.mode": "percent", "objects.gc_content.axis_labels": "numbered",
            "objects.gc_content.min_percent": 10.0, "objects.gc_content.max_percent": 90.0,
            "objects.gc_content.large_tick_interval": 20.0, "objects.gc_content.small_tick_interval": 5.0,
            "objects.gc_content.tick_font_size": 9.0, "objects.gc_content.style": "line",
            "objects.gc_content.negative_color": "#ff0000", "objects.gc_content.baseline": "mean",
            "objects.gc_skew.style": "line", "objects.gc_skew.baseline": 0.0,
        }
        # The axis switches are on-or-off options, which the Source recipe writes by hand; the alias of the large
        # interval sets it when the interval itself is not given.
        assert overrides["objects.gc_content.show_axis"] is None
        alias = parse(["--gbk", str(MITO), "--gc_content_tick_interval", "15"])
        assert gc_series_overrides(alias, gc_content_mode=None)["objects.gc_content.large_tick_interval"] == 15.0
