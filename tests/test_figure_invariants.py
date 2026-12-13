"""Generated Circular figures (``tests.utils.svg_figure_configs``) drawn through the request path the CLI and the Web
use, checked for gbdraw's refusal rule: every configuration draws a figure the reader can read, or gbdraw refuses it
with a coded ``GbdrawError``; anything else raised is a violation. The figures drawn are then checked sub-area by
sub-area with the exact checker (``tests.utils.svg_figure_checks``): the selected texts against every other text and
every visible paint, and the frame.

The PR tier draws the fixed seeds ``PR_SEEDS``; the ``slow`` sweep draws fresh seeds (or ``GBDRAW_FIGURE_SEED``) and
runs only in the release tier and the campaign's weekly run. Every failure names its seed and the configuration
literal that rebuilds it; ``shrink`` reduces a failing one to its smallest form.
"""

from __future__ import annotations

import functools
import os
import random
import shlex
import time
from collections import Counter
from collections.abc import Callable, Iterable
from dataclasses import dataclass, fields, replace
from pathlib import Path

import pytest

from gbdraw.config.toml import load_config_toml
from tests.utils import svg_figure_configs
from tests.utils.cli_in_process import run_gbdraw
from tests.utils.svg_figure import DrawnFigure, DrawnPaint, DrawnText, read_figure
from tests.utils.svg_figure_checks import Violation, figure_violations
from tests.utils.svg_figure_configs import (
    CircularFigureConfig,
    FeatureCase,
    FigureOutcome,
    RecordCase,
    RefusalInvariantViolation,
    RegionCase,
    SlotId,
    circular_figure_config,
    figure_command,
    render_figure,
    shrink,
    write_figure_inputs,
)

# About 0.2 s a figure on the development machine under load (150 seeds: about 33 s), so about a minute on a CI
# runner: the PR tier's share of the Core PR job.
PR_SEEDS = range(150)
# The fresh sweep stops drawing new figures after this long, inside slow-main's 600 s per-test timeout.
SWEEP_DEADLINE_S = 420.0


@dataclass(frozen=True)
class _Drawing:
    """One seed drawn: its configuration; gbdraw's outcome (None when it raised outside the refusal rule); what broke
    the refusal rule or the reader, if anything; and the figure the reader read from a drawn SVG."""

    seed: int
    config: CircularFigureConfig
    outcome: FigureOutcome | None
    broken: str | None
    figure: DrawnFigure | None


def _draw(seed: int) -> _Drawing:
    config = circular_figure_config(seed)
    try:
        outcome = render_figure(config)
    except RefusalInvariantViolation as error:
        return _Drawing(seed, config, None, f"seed {seed}: {error}\n  command: {figure_command(config)}", None)
    if outcome.svg is None:
        return _Drawing(seed, config, outcome, None, None)
    try:
        figure = read_figure(outcome.svg)
    except ValueError as error:
        broken = f"seed {seed}: the reader cannot read the figure ({error}) of {config!r}"
        return _Drawing(seed, config, outcome, broken, None)
    return _Drawing(seed, config, outcome, None, figure)


# Each fixed seed is drawn and read once per test process; the refusal test and every sub-area test share it (Core
# PR runs ``-n auto --dist loadfile``, so this file's tests run in one worker).
_fixed_drawing = functools.cache(_draw)


def _fixed_drawings() -> list[_Drawing]:
    return [_fixed_drawing(seed) for seed in PR_SEEDS]


def _failures(drawings: Iterable[_Drawing]) -> tuple[list[str], Counter[str]]:
    """The refusal-rule violations (seed, error, configuration) and the refusal counts by code."""

    violations: list[str] = []
    refusals: Counter[str] = Counter()
    for drawing in drawings:
        if drawing.broken is not None:
            violations.append(drawing.broken)
        elif drawing.outcome is not None and drawing.outcome.refusal_code is not None:
            refusals[f"{drawing.outcome.refusal_code}/{drawing.outcome.refusal_reason}"] += 1
    return violations, refusals


@pytest.mark.circular
def test_fixed_seeds_draw_or_refuse_with_a_code() -> None:
    violations, refusals = _failures(_fixed_drawings())
    assert not violations, f"{len(violations)} of {len(PR_SEEDS)} seeds broke the refusal rule:\n" + "\n".join(
        violations
    )
    # A generator that gbdraw refuses this often draws too few figures to check: widen it, not this bound.
    assert sum(refusals.values()) * 3 < len(PR_SEEDS), f"refused too often: {dict(refusals)}"


@pytest.mark.slow
@pytest.mark.circular
def test_fresh_seeds_draw_or_refuse_with_a_code() -> None:
    """``GBDRAW_FIGURE_SEED`` (one int) is the first seed, else a fresh one; ``GBDRAW_FIGURE_COUNT`` seeds follow."""

    first = int(os.environ.get("GBDRAW_FIGURE_SEED") or random.SystemRandom().randrange(2**32))
    count = int(os.environ.get("GBDRAW_FIGURE_COUNT") or 200)
    started = time.monotonic()
    violations: list[str] = []
    refusals: Counter[str] = Counter()
    seeds_tried = 0
    for seed in range(first, first + count):
        if time.monotonic() - started > SWEEP_DEADLINE_S:
            break
        drawing = _draw(seed)
        found, refused = _failures([drawing])
        violations += found
        refusals += refused
        for name in _SWEPT_SUB_AREAS:
            violations += _sub_area_failures(name, drawing)
        seeds_tried += 1
    print(f"figure sweep: seeds {first}..{first + seeds_tried - 1} ({seeds_tried} of {count}), refused {dict(refusals)}")
    assert not violations, (
        f"seeds from {first}: {len(violations)} failures in {seeds_tried} seeds, of the refusal rule or of "
        f"{', '.join(_SWEPT_SUB_AREAS) or 'no sub-area'} "
        "(rerun one with GBDRAW_FIGURE_SEED=<seed> GBDRAW_FIGURE_COUNT=1):\n" + "\n".join(violations)
    )


# ----------------------------------------------------------------------------------------------- sub-areas

# A sub-area: the texts it checks (against every other text, every visible paint and the frame) and, for one figure,
# the paints whose frame it checks.
_SubArea = tuple[Callable[[DrawnText], bool], Callable[[DrawnFigure], Callable[[DrawnPaint], bool]]]


def _region_paints(figure: DrawnFigure) -> Callable[[DrawnPaint], bool]:
    """Region marks, bands and highlights, and the backings of region labels."""

    keys = {text.key for text in figure.texts if text.kind == "region-label"}
    return lambda paint: paint.kind in ("region-mark", "region-band", "region-highlight") or (
        paint.kind == "label-backing" and paint.key in keys
    )


_SUB_AREAS: dict[str, _SubArea] = {
    # Every tick label against everything: tick marks are never a tick label's own paint. The frame holds the marks.
    "tick labels": (lambda text: text.kind == "tick-label", lambda figure: lambda paint: paint.kind == "tick-mark"),
    # Region-annotation labels (the generator draws Circular figures only).
    "region labels": (lambda text: text.kind == "region-label", _region_paints),
}
# The sub-areas the fresh sweep checks too, besides the refusal rule.
_SWEPT_SUB_AREAS: tuple[str, ...] = ("region labels", "tick labels")


def _sub_area_violations(name: str, figure: DrawnFigure) -> tuple[Violation, ...]:
    texts, paints = _SUB_AREAS[name]
    return figure_violations(figure, mode="circular", texts=texts, paints=paints(figure))


def _named(element: DrawnText | DrawnPaint | None) -> str:
    if element is None:
        return "the frame"
    if isinstance(element, DrawnText):
        return f"{element.kind} {element.text!r}"
    return f"{element.kind} {element.identity}"


def _sub_area_failures(name: str, drawing: _Drawing) -> list[str]:
    """One entry per seed whose figure breaks the sub-area: seed, configuration, command, and each violation."""

    if drawing.figure is None:
        return []
    found = _sub_area_violations(name, drawing.figure)
    if not found:
        return []
    lines = [f"seed {drawing.seed} ({name}): {drawing.config!r}", f"  command: {figure_command(drawing.config)}"]
    lines += [
        f"  {v.invariant}: {_named(v.subject)} on {_named(v.other)}, depth {v.depth_px:.3f} px at {v.where}" for v in found
    ]
    return ["\n".join(lines)]


def _assert_fixed_seeds_meet(name: str) -> None:
    failures = [failure for drawing in _fixed_drawings() for failure in _sub_area_failures(name, drawing)]
    assert not failures, (
        f"{name}: {len(failures)} of {len(PR_SEEDS)} fixed seeds draw a figure that breaks the invariants "
        "(rerun one with GBDRAW_FIGURE_SEED=<seed> GBDRAW_FIGURE_COUNT=1):\n" + "\n".join(failures)
    )


@pytest.mark.circular
def test_fixed_seeds_draw_region_labels_clear_of_other_texts_visible_paint_and_the_frame() -> None:
    _assert_fixed_seeds_meet("region labels")


@pytest.mark.circular
def test_fixed_seeds_draw_tick_labels_clear_of_other_texts_visible_paint_and_the_frame() -> None:
    _assert_fixed_seeds_meet("tick labels")


_LABEL = '<text x="100" y="100" font-family="\'Liberation Sans\', sans-serif" font-size="20">10 kbp</text>'
# For each sub-area: a hand-made figure with one overlap of its kind, and the same figure with the paint moved clear.
_TICK_LINE = '<line x1="{x}" y1="20" x2="{x}" y2="280" stroke="black" stroke-width="1"/>'
_TICKS = '<g data-gbdraw-slot-id="ticks1" data-gbdraw-slot-renderer="ticks">{line}' + _LABEL + "</g>"
# The label sits beside its own band A (a Circular label inside its own band would be a violation too).
_BANDS = (
    '<g id="A" data-gbdraw-annotation-mark="band"><rect x="90" y="120" width="100" height="40" fill="#ddd"/>'
    + _LABEL
    + '</g><g id="B" data-gbdraw-annotation-mark="band"><rect x="{x}" y="60" width="40" height="60" fill="#ccc"/></g>'
)
_HAND_MADE: dict[str, tuple[str, str]] = {
    "tick labels": (_TICKS.format(line=_TICK_LINE.format(x=120)), _TICKS.format(line=_TICK_LINE.format(x=300))),
    "region labels": (_BANDS.format(x=110), _BANDS.format(x=300)),
}


@pytest.mark.parametrize("name", sorted(_SUB_AREAS))
def test_each_sub_area_finds_its_overlap_on_a_hand_made_figure_and_passes_the_clean_one(name: str) -> None:
    assert set(_HAND_MADE) == set(_SUB_AREAS)
    overlapping, clean = (
        read_figure(
            '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="400" '
            f'height="300">{body}</svg>'
        )
        for body in _HAND_MADE[name]
    )
    (violation,) = _sub_area_violations(name, overlapping)
    assert violation.invariant == "text-paint" and violation.depth_px > 1
    assert _sub_area_violations(name, clean) == ()


def test_the_same_seed_gives_the_same_configuration_and_its_literal_rebuilds_it() -> None:
    namespace = vars(svg_figure_configs)
    for seed in range(40):
        config = circular_figure_config(seed)
        assert circular_figure_config(seed) == config
        assert eval(repr(config), namespace) == config  # noqa: S307 - the literal of our own dataclasses


# ----------------------------------------------------------------------------------------------- axis reach

_ONE_SLOTS: tuple[SlotId, ...] = ("ticks", "features", "gc_content", "gc_skew", "regions")
_ONE = CircularFigureConfig(
    seed=None,
    records=(RecordCase(40_000, (FeatureCase("CDS", 1_000, 2_500, 1, "dnaA"), FeatureCase("tRNA", 9_000, 9_080, -1, "tRNA-Leu"))),),
    record_layout="grid",
    size_mode="auto",
    track_type="tuckin",
    slot_order=_ONE_SLOTS,
    axis_index=1,
    side_conflict=None,
    show_scale=True,
    scale_interval=None,
    tick_label_font_size=None,
    labels="out",
    label_placement="horizontal",
    show_gc=True,
    show_skew=True,
    show_definition=True,
    title_position="top",
    title="Synthetic genome",
    regions=(RegionCase(0, 5_000, 12_000, "band", "island"),),
    region_placement="track",
)
_TWO = replace(_ONE, records=(*_ONE.records, RecordCase(15_000, (FeatureCase("rRNA", 3_000, 4_500, 1, "16S rRNA"),))))


def _with_record(config: CircularFigureConfig, index: int, **changes: object) -> CircularFigureConfig:
    records = list(config.records)
    records[index] = replace(records[index], **changes)  # type: ignore[arg-type]
    return replace(config, records=tuple(records))


def _with_feature(config: CircularFigureConfig, **changes: object) -> CircularFigureConfig:
    first = config.records[0]
    return _with_record(config, 0, features=(replace(first.features[0], **changes), *first.features[1:]))  # type: ignore[arg-type]


def _with_region(config: CircularFigureConfig, **changes: object) -> CircularFigureConfig:
    return replace(config, regions=(replace(config.regions[0], **changes),))  # type: ignore[arg-type]


# Each axis of a configuration (a field, or a field of its records, features and regions) and a pair that differs by
# it alone, as far as the configuration's consistency allows (a slot leaves the slot order with its track).
_AXIS_PAIRS: dict[str, tuple[CircularFigureConfig, CircularFigureConfig]] = {
    "records": (_ONE, _TWO),
    "records.length": (_ONE, _with_record(_ONE, 0, length=400_000)),
    "records.features": (_ONE, _with_record(_ONE, 0, features=_ONE.records[0].features[:1])),
    "features.kind": (_ONE, _with_feature(_ONE, kind="rRNA")),
    "features.start": (_ONE, _with_feature(_ONE, start=1_800)),
    "features.end": (_ONE, _with_feature(_ONE, end=3_900)),
    "features.strand": (_ONE, _with_feature(_ONE, strand=-1)),
    "features.name": (_ONE, _with_feature(_ONE, name="gyrA")),
    "record_layout": (
        replace(_TWO, regions=(), region_placement="auto", slot_order=_ONE_SLOTS[:-1]),
        replace(_TWO, regions=(), region_placement="auto", slot_order=_ONE_SLOTS[:-1], record_layout="one_circle"),
    ),
    "size_mode": (_TWO, replace(_TWO, size_mode="equal")),
    "track_type": (_ONE, replace(_ONE, track_type="spreadout")),
    "slot_order": (_ONE, replace(_ONE, slot_order=("ticks", "features", "regions", "gc_skew", "gc_content"))),
    "axis_index": (_ONE, replace(_ONE, axis_index=3)),
    "side_conflict": (_ONE, replace(_ONE, side_conflict="gc_content")),
    "show_scale": (_ONE, replace(_ONE, show_scale=False, slot_order=_ONE_SLOTS[1:], axis_index=0)),
    "scale_interval": (_ONE, replace(_ONE, scale_interval=2_000)),
    "tick_label_font_size": (_ONE, replace(_ONE, tick_label_font_size=20.0)),
    "labels": (_ONE, replace(_ONE, labels="both")),
    "label_placement": (_ONE, replace(_ONE, label_placement="radial")),
    "show_gc": (_ONE, replace(_ONE, show_gc=False, slot_order=("ticks", "features", "gc_skew", "regions"))),
    "show_skew": (_ONE, replace(_ONE, show_skew=False, slot_order=("ticks", "features", "gc_content", "regions"))),
    "show_definition": (_ONE, replace(_ONE, show_definition=False)),
    "title_position": (_ONE, replace(_ONE, title_position="bottom")),
    "title": (_ONE, replace(_ONE, title="Synthetic genome of a long name")),
    "regions": (_ONE, replace(_ONE, regions=(*_ONE.regions, RegionCase(0, 38_000, 1_500, "line", "oriC")))),
    "regions.record": (_TWO, _with_region(_TWO, record=1)),
    "regions.start": (_ONE, _with_region(_ONE, start=8_000)),
    "regions.end": (_ONE, _with_region(_ONE, end=20_000)),
    "regions.mark": (_ONE, _with_region(_ONE, mark="bracket")),
    "regions.label": (_ONE, _with_region(_ONE, label="prophage cluster")),
    "region_placement": (_ONE, replace(_ONE, region_placement="overlay", slot_order=_ONE_SLOTS[:-1])),
}


def _axes() -> set[str]:
    """Every axis a configuration has: its fields but the seed, and the fields of its records, features, regions."""

    nested = {"records": RecordCase, "features": FeatureCase, "regions": RegionCase}
    axes = {field.name for field in fields(CircularFigureConfig)} - {"seed"}
    for prefix, kind in nested.items():
        axes |= {f"{prefix}.{field.name}" for field in fields(kind)}
    return axes


def _what_gbdraw_did(config: CircularFigureConfig) -> str:
    """The SVG text, or the refusal; an uncoded error counts here too (the refusal tests report it as a violation)."""

    try:
        outcome = render_figure(config)
    except RefusalInvariantViolation as error:
        return f"raised {error.__cause__!r}"
    return outcome.svg if outcome.svg is not None else f"refused {outcome.refusal_code}/{outcome.refusal_reason}"


def test_every_axis_has_a_pair_that_differs_by_it_alone() -> None:
    assert set(_AXIS_PAIRS) == _axes()


@pytest.mark.circular
@pytest.mark.parametrize("axis", sorted(_AXIS_PAIRS))
def test_every_axis_reaches_the_drawing(axis: str) -> None:
    before, after = _AXIS_PAIRS[axis]
    assert before != after
    assert _what_gbdraw_did(before) != _what_gbdraw_did(after), f"{axis} changes nothing: {after!r}"


# ----------------------------------------------------------------------------------------------- shrinking


def _crosses_origin_with_gc(config: CircularFigureConfig) -> bool:
    return config.show_gc and any(region.start > region.end for region in config.regions)


def test_shrink_keeps_the_failure_and_stops_at_a_smallest_configuration() -> None:
    start = next(
        config
        for config in map(circular_figure_config, range(2_000))
        if _crosses_origin_with_gc(config) and len(config.records) > 1
    )
    reports: list[str] = []
    smallest = shrink(start, _crosses_origin_with_gc, report=reports.append)

    assert _crosses_origin_with_gc(smallest)
    assert len(smallest.records) == 1 and len(smallest.regions) == 1
    assert smallest.records[0].features == () and smallest.regions[0].label == ""
    assert (smallest.labels, smallest.show_scale, smallest.show_skew, smallest.title_position) == ("none", False, False, "none")
    assert not any(
        _crosses_origin_with_gc(neighbour) for neighbour in _neighbours(smallest)
    ), "shrink stopped before a smaller failing configuration"
    assert reports == [f"smallest failing configuration: {smallest!r}"]
    with pytest.raises(ValueError, match="needs a failing configuration"):
        shrink(replace(smallest, show_gc=False), _crosses_origin_with_gc, report=reports.append)


def _neighbours(config: CircularFigureConfig) -> list[CircularFigureConfig]:
    """The consistent simpler neighbours ``shrink`` tries from ``config``."""

    neighbours: list[CircularFigureConfig] = []
    for candidate in svg_figure_configs._candidates(config):
        try:
            neighbours.append(candidate())
        except ValueError:
            continue
    return neighbours


# ----------------------------------------------------------------------------------------------- the CLI equivalent


_REFUSED = "a slot on the wrong side of the axis (refused)"
# The smallest fixed seed that draws, of each layout the generator draws (one record; a grid of each size mode; one circle; a
# slot order with regions on their own track or over the features; a slot on the wrong side of the axis).
_COMMAND_SEEDS = {
    "one record, regions placed automatically": 2,
    "one record, slot order, regions over the features": 15,
    "grid, size mode auto, slot order, regions over the features": 65,
    "grid, size mode equal, slot order, regions on their track": 144,
    "grid, size mode linear": 61,
    "one circle": 133,
    _REFUSED: 67,
}


def _layout(config: CircularFigureConfig) -> str:
    if config.side_conflict is not None:
        return _REFUSED
    if len(config.records) == 1:
        if config.slot_order is None:
            return f"one record, regions {_REGION_PLACES[config.region_placement]}"
        return f"one record, slot order, regions {_REGION_PLACES[config.region_placement]}"
    if config.record_layout == "one_circle":
        return "one circle"
    tail = "" if config.slot_order is None else f", slot order, regions {_REGION_PLACES[config.region_placement]}"
    return f"grid, size mode {config.size_mode}{tail}"


_REGION_PLACES = {"auto": "placed automatically", "overlay": "over the features", "track": "on their track"}


def test_the_command_seeds_have_the_layout_they_stand_for() -> None:
    assert {seed: _layout(circular_figure_config(seed)) for seed in _COMMAND_SEEDS.values()} == {
        seed: layout for layout, seed in _COMMAND_SEEDS.items()
    }


def test_no_generated_name_holds_a_keyword_the_api_hides_and_the_command_shows() -> None:
    """The command passes no ``--label_blacklist``, so the CLI hides no label by keyword, while the request
    ``render_figure`` draws keeps the packaged configuration's keywords (docs/CLI_Reference.md, on
    ``--label_blacklist``). The two draw the same labels only while no name the generator writes holds one of
    them."""

    keywords = load_config_toml("gbdraw.data", "config.toml")["labels"]["filtering"]["blacklist_keywords"]
    assert keywords
    names = (
        *svg_figure_configs._GENE_NAMES,
        *(name for names in svg_figure_configs._RNA_NAMES.values() for name in names),
        *svg_figure_configs._LABEL_WORDS,
    )
    assert [(name, word) for name in names for word in keywords if word.lower() in name.lower()] == []


@pytest.mark.circular
@pytest.mark.parametrize("layout", sorted(_COMMAND_SEEDS))
def test_figure_command_draws_the_same_figure(layout: str, tmp_path: Path) -> None:
    """The command every failure message prints draws the figure the test drew, or refuses it too."""

    config = circular_figure_config(_COMMAND_SEEDS[layout])
    write_figure_inputs(config, tmp_path)
    result = run_gbdraw(shlex.split(figure_command(config))[1:], cwd=tmp_path)
    outcome = render_figure(config)
    if layout == _REFUSED:
        assert outcome.svg is None, "gbdraw drew the configuration this seed stands for as refused"
        assert result.returncode != 0, f"gbdraw refused it with {outcome.refusal_code}; the command drew it"
        return
    assert outcome.svg is not None, f"gbdraw refused it with {outcome.refusal_code}"
    assert result.returncode == 0, result.stderr
    # The file adds the XML declaration to the document the drawing holds.
    assert (tmp_path / "figure.svg").read_text(encoding="utf-8") == '<?xml version="1.0" encoding="utf-8" ?>\n' + outcome.svg
