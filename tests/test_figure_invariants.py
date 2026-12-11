"""Generated Circular figures (``tests.utils.svg_figure_configs``) drawn through the request path the CLI and the Web
use, checked for gbdraw's refusal rule: every configuration draws a figure the reader can read, or gbdraw refuses it
with a coded ``GbdrawError``; anything else raised is a violation.

The PR tier draws the fixed seeds ``PR_SEEDS``; the ``slow`` sweep draws fresh seeds (or ``GBDRAW_FIGURE_SEED``) and
runs only in the release tier and the campaign's weekly run. Every failure names its seed and the configuration
literal that rebuilds it; ``shrink`` reduces a failing one to its smallest form.
"""

from __future__ import annotations

import os
import random
import shlex
import time
from collections import Counter
from dataclasses import fields, replace
from pathlib import Path

import pytest

from tests.utils import svg_figure_configs
from tests.utils.cli_in_process import run_gbdraw
from tests.utils.svg_figure import read_figure
from tests.utils.svg_figure_configs import (
    CircularFigureConfig,
    FeatureCase,
    RecordCase,
    RefusalInvariantViolation,
    RegionCase,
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


def _failures(seeds: range | list[int]) -> tuple[list[str], Counter[str], int]:
    """Draw each seed: the violations (seed, error, configuration), the refusal counts by code, the figures drawn."""

    violations: list[str] = []
    refusals: Counter[str] = Counter()
    drawn = 0
    for seed in seeds:
        config = circular_figure_config(seed)
        try:
            outcome = render_figure(config)
        except RefusalInvariantViolation as error:
            violations.append(f"seed {seed}: {error}\n  command: {figure_command(config)}")
            continue
        drawn += 1
        if outcome.refusal_code is not None:
            refusals[f"{outcome.refusal_code}/{outcome.refusal_reason}"] += 1
            continue
        assert outcome.svg is not None
        try:
            read_figure(outcome.svg)
        except ValueError as error:
            violations.append(f"seed {seed}: the reader cannot read the figure ({error}) of {config!r}")
    return violations, refusals, drawn


@pytest.mark.circular
def test_fixed_seeds_draw_or_refuse_with_a_code() -> None:
    violations, refusals, _ = _failures(PR_SEEDS)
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
        found, refused, _ = _failures([seed])
        violations += found
        refusals += refused
        seeds_tried += 1
    print(f"figure sweep: seeds {first}..{first + seeds_tried - 1} ({seeds_tried} of {count}), refused {dict(refusals)}")
    assert not violations, (
        f"seeds from {first}: {len(violations)} of {seeds_tried} broke the refusal rule "
        "(rerun one with GBDRAW_FIGURE_SEED=<seed> GBDRAW_FIGURE_COUNT=1):\n" + "\n".join(violations)
    )


def test_the_same_seed_gives_the_same_configuration_and_its_literal_rebuilds_it() -> None:
    namespace = vars(svg_figure_configs)
    for seed in range(40):
        config = circular_figure_config(seed)
        assert circular_figure_config(seed) == config
        assert eval(repr(config), namespace) == config  # noqa: S307 - the literal of our own dataclasses


# ----------------------------------------------------------------------------------------------- axis reach

_ONE = CircularFigureConfig(
    seed=None,
    records=(RecordCase(40_000, (FeatureCase("CDS", 1_000, 2_500, 1, "dnaA"), FeatureCase("tRNA", 9_000, 9_080, -1, "tRNA-Leu"))),),
    record_layout="grid",
    size_mode="auto",
    track_type="tuckin",
    slot_order=("ticks", "features", "gc_content", "gc_skew", "regions"),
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
        replace(_TWO, regions=(), region_placement="auto", slot_order=_ONE.slot_order[:-1]),
        replace(_TWO, regions=(), region_placement="auto", slot_order=_ONE.slot_order[:-1], record_layout="one_circle"),
    ),
    "size_mode": (_TWO, replace(_TWO, size_mode="equal")),
    "track_type": (_ONE, replace(_ONE, track_type="spreadout")),
    "slot_order": (_ONE, replace(_ONE, slot_order=("ticks", "features", "regions", "gc_skew", "gc_content"))),
    "axis_index": (_ONE, replace(_ONE, axis_index=3)),
    "side_conflict": (_ONE, replace(_ONE, side_conflict="gc_content")),
    "show_scale": (_ONE, replace(_ONE, show_scale=False, slot_order=_ONE.slot_order[1:], axis_index=0)),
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
    "region_placement": (_ONE, replace(_ONE, region_placement="overlay", slot_order=_ONE.slot_order[:-1])),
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


@pytest.mark.circular
def test_figure_command_draws_the_same_figure(tmp_path: Path) -> None:
    config = circular_figure_config(2)
    write_figure_inputs(config, tmp_path)
    result = run_gbdraw(shlex.split(figure_command(config))[1:], cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    outcome = render_figure(config)
    assert outcome.svg is not None
    # The file adds the XML declaration to the document the drawing holds.
    assert (tmp_path / "figure.svg").read_text(encoding="utf-8") == '<?xml version="1.0" encoding="utf-8" ?>\n' + outcome.svg
