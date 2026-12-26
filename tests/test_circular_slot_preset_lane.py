"""OV-1326: an explicit Circular features slot's ``side`` sets its lane; the track
preset's ``lane_direction`` never conflicts with it. Two explicit values that
conflict are still refused where they are entered."""

from __future__ import annotations

from pathlib import Path
from typing import cast

import pytest

from gbdraw import CircularOptions, CircularTrackOptions, draw_circular, read_genbank
from gbdraw.exceptions import ValidationError
from gbdraw.interface import AnnotationOptions
from gbdraw.diagrams.circular.presets import CircularPresetContext, circular_track_slots_from_preset_order
from gbdraw.tracks.circular import CircularTrackSlot

HUMAN = Path(__file__).resolve().parents[1] / "gbdraw" / "web" / "tutorial-data" / "human-mitochondrion" / "HmmtDNA.gbk"
ANNOTATIONS = (
    "set_id\tid\tmark\tstart\tend\tlabel\tfill\tfill_opacity\tlegend_label\n"
    "review\twindow\tband\t1000\t5000\tReview window\t#f59e0b\t0.25\tReview region\n"
)
# docs/RECIPES.md "Highlight named regions"; the Tutorials add `,lane_direction=split`.
RECIPE_SLOTS = (
    "review:annotations@set_id=review,side=outside,w=28px",
    "features:features@side=overlay",
    "ticks:ticks@side=inside",
)
LANE_FOR_SIDE = {"inside": "inside", "outside": "outside", "overlay": "split"}


def _with_lane(slots: tuple[str, ...], lane: str) -> tuple[str, ...]:
    return tuple(f"{slot},lane_direction={lane}" if slot.startswith("features:") else slot for slot in slots)


@pytest.mark.circular
def test_the_recipe_command_draws_what_the_tutorial_spelling_draws(tmp_path: Path, gbdraw_runner) -> None:
    table = tmp_path / "annotations.tsv"
    table.write_text(ANNOTATIONS, encoding="utf-8")
    svgs = []
    for name, slots in (("recipe", RECIPE_SLOTS), ("tutorial", _with_lane(RECIPE_SLOTS, "split"))):
        extra = ["--annotation_table", str(table)]
        for slot in slots:
            extra += ["--circular_track_slot", slot]
        returncode, output, svg_path = gbdraw_runner.run("circular", [HUMAN], name, tmp_path, extra_args=extra)
        assert returncode == 0, output
        assert "Traceback" not in output
        svgs.append(svg_path.read_text(encoding="utf-8").replace(name, "OUT"))
    assert svgs[0] == svgs[1]


def test_the_python_recipe_draws_what_the_tutorial_spelling_draws(tmp_path: Path) -> None:
    table = tmp_path / "annotations.tsv"
    table.write_text(ANNOTATIONS, encoding="utf-8")
    records = read_genbank(str(HUMAN))
    svgs = [
        draw_circular(
            records,
            options=CircularOptions(
                annotations=AnnotationOptions(table_file=str(table)),
                tracks=CircularTrackOptions(slots=slots),
            ),
        ).to_svg()
        for slots in (RECIPE_SLOTS, _with_lane(RECIPE_SLOTS, "split"))
    ]
    assert svgs[0] == svgs[1]


@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
@pytest.mark.parametrize("side", ["inside", "outside", "overlay"])
def test_an_explicit_side_draws_the_lane_it_implies_under_every_preset(track_type: str, side: str) -> None:
    records = read_genbank(str(HUMAN))
    svgs = [
        draw_circular(
            records,
            options=CircularOptions(
                config_overrides={"canvas.circular.track_type": track_type},
                tracks=CircularTrackOptions(slots=slots),
            ),
        ).to_svg()
        for slots in ((f"features:features@side={side}",), (f"features:features@side={side},lane_direction={LANE_FOR_SIDE[side]}",))
    ]
    assert svgs[0] == svgs[1]


def test_two_explicit_values_that_conflict_are_still_refused(capsys: pytest.CaptureFixture[str]) -> None:
    import gbdraw.circular as circular_cli_module

    slot = "features:features@side=overlay,lane_direction=inside"
    with pytest.raises(ValidationError, match=r"features slot 'features' has conflicting side='overlay' and lane_direction='inside'"):
        CircularTrackOptions(slots=(slot,))
    with pytest.raises(SystemExit) as excinfo:
        circular_cli_module._get_args(["--gbk", str(HUMAN), "--circular_track_slot", slot])
    assert excinfo.value.code == 2
    assert "conflicting side='overlay' and lane_direction='inside'" in capsys.readouterr().err


def _draw(track_type: str, slots: tuple[str, ...], axis_index: int | None = None) -> str:
    return draw_circular(
        read_genbank(str(HUMAN)),
        options=CircularOptions(
            config_overrides={"canvas.circular.track_type": track_type},
            tracks=CircularTrackOptions(slots=slots, axis_index=axis_index),
        ),
    ).to_svg()


@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
@pytest.mark.parametrize("slot_id", ["features", "genes"])
def test_the_lane_a_request_writes_for_an_unplaced_features_row_is_the_lane_it_draws(track_type: str, slot_id: str) -> None:
    # The request writer states this lane for a features row with neither side nor lane in a stack with no Axis
    # index (Web Load reads the row by it); the drawing inherits the lane from the track type's own row.
    from gbdraw.diagrams.circular.presets import circular_track_slots_with_drawn_sides
    from gbdraw.tracks.circular import CircularTrackSlot

    written = circular_track_slots_with_drawn_sides(
        [
            CircularTrackSlot(id=slot_id, renderer="features"),
            CircularTrackSlot(id="ticks", renderer="ticks"),
            CircularTrackSlot(id="gc_content", renderer="gc_content"),
        ],
        track_type,
    )
    assert all(isinstance(slot, CircularTrackSlot) for slot in written)
    features, ticks, gc = cast(list[CircularTrackSlot], written)
    lane = features.params["lane_direction"]
    assert _draw(track_type, (f"{slot_id}:features", "ticks:ticks", "gc_content:gc_content")) == _draw(
        track_type,
        (f"{slot_id}:features@lane_direction={lane}", f"ticks:ticks@side={ticks.side}", f"gc_content:gc_content@side={gc.side}"),
    )


@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
@pytest.mark.parametrize("strandedness", [False, True])
@pytest.mark.parametrize("channel", ["short", "long"])
def test_every_preset_ticks_row_stands_inside(track_type: str, strandedness: bool, channel: str) -> None:
    # The request writer states the inside side for a ticks row with no side and no Axis index; the preset's ticks
    # row stands inside when its tick paths end within the circle.
    from gbdraw.svg.circular_ticks import _tick_path_ratio_table

    assert max(ratio for pair in _tick_path_ratio_table(channel, track_type, strandedness).values() for ratio in pair) <= 1.0


def test_a_stack_with_a_numeric_row_the_preset_has_no_row_for_draws_as_written() -> None:
    # The request writer states the inside side on the second GC skew row; the stack it writes draws what the stack
    # as given draws.
    from gbdraw.diagrams.circular.presets import circular_track_slots_with_drawn_sides
    from gbdraw.tracks.circular import circular_track_slots_as_written, parse_circular_track_slots

    given = ("features:features", "ticks:ticks", "gc_content:gc_content", "gc_skew:gc_skew", "skew2:gc_skew")
    written = circular_track_slots_as_written(
        circular_track_slots_with_drawn_sides(parse_circular_track_slots(given), "middle"), None
    )
    assert draw_circular(
        read_genbank(str(HUMAN)),
        options=CircularOptions(
            config_overrides={"canvas.circular.track_type": "middle"}, tracks=CircularTrackOptions(slots=tuple(written))
        ),
    ).to_svg() == _draw("middle", given)


def test_a_features_row_on_the_axis_may_state_side_overlay_alone() -> None:
    # With an Axis index, side=overlay places a features row on the Axis as lane_direction=split does; the row at the
    # index is not refused for stating the side its lane implies.
    assert _draw("tuckin", ("features:features@side=overlay", "ticks:ticks"), axis_index=0) == _draw(
        "tuckin", ("features:features@lane_direction=split", "ticks:ticks"), axis_index=0
    )


LAMBDA = Path(__file__).resolve().parent / "test_inputs" / "NC_001416.gb"
ANNOTATIONS_ON_RECORD_1 = (
    "set_id\tid\tmark\trecord\tstart\tend\tlabel\tfill\tfill_opacity\tlegend_label\n"
    "review\twindow\tband\t#1\t1000\t5000\tReview window\t#f59e0b\t0.25\tReview region\n"
)
UNPLACED_ANNOTATIONS_STACK = (
    "review:annotations@set_id=review",
    "features:features",
    "ticks:ticks",
    "gc_content:gc_content",
    "gc_skew:gc_skew",
)


@pytest.mark.parametrize(
    ("inputs", "extra"),
    [
        pytest.param((LAMBDA, HUMAN), ("--multi_record_canvas",), id="multi-record-canvas"),
        pytest.param((LAMBDA,), ("--track_type", "tuckin"), id="tuckin"),
    ],
)
def test_an_annotations_row_with_no_side_draws_as_the_row_stated_outside_and_its_session_replays_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, inputs: tuple[Path, ...], extra: tuple[str, ...]
) -> None:
    # An annotations row with no side is drawn outside, its renderer's default side: the command draws what the same
    # command with side=outside stated draws (on a Multi-Record Canvas the GC rings of the later records keep their
    # room), and the command's Session, which states the side, replays that figure.
    import sys

    from gbdraw.cli import main as cli_main

    table = tmp_path / "annotations.tsv"
    table.write_text(ANNOTATIONS_ON_RECORD_1, encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    for name, annotations_row in (("command", UNPLACED_ANNOTATIONS_STACK[0]), ("stated", f"{UNPLACED_ANNOTATIONS_STACK[0]},side=outside")):
        stack = (annotations_row, *UNPLACED_ANNOTATIONS_STACK[1:])
        slots = [arg for slot in stack for arg in ("--circular_track_slot", slot)]
        monkeypatch.setattr(sys, "argv", [
            "gbdraw", "circular", "--gbk", *map(str, inputs), *extra, "--annotation_table", str(table), *slots,
            "-o", name, "-f", "svg", "--session_output", f"{name}.gbdraw",
        ])
        cli_main()
    monkeypatch.setattr(sys, "argv", ["gbdraw", "render", "--session", "command.gbdraw", "-o", "replay", "-f", "svg"])
    cli_main()
    command = (tmp_path / "command.svg").read_text(encoding="utf-8")
    assert (tmp_path / "stated.svg").read_text(encoding="utf-8") == command
    assert (tmp_path / "replay.svg").read_text(encoding="utf-8") == command


def _preset_context(track_type: str, *, show_depth: bool = False) -> CircularPresetContext:
    from Bio import SeqIO

    from gbdraw.canvas import CircularCanvasConfigurator
    from gbdraw.config.models import CircularRenderProfile, GbdrawConfig
    from gbdraw.config.modify import modify_config_dict
    from gbdraw.config.toml import load_config_toml

    record = SeqIO.read(str(HUMAN), "genbank")
    cfg = GbdrawConfig.from_dict(
        modify_config_dict(
            load_config_toml("gbdraw.data", "config.toml"),
            {
                "canvas.circular.track_type": track_type,
                "canvas.show_gc": True,
                "canvas.show_skew": True,
                "canvas.show_depth": show_depth,
            },
        )
    )
    canvas = CircularCanvasConfigurator("t", CircularRenderProfile(cfg), "none", record)
    return CircularPresetContext(
        cfg=cfg,
        geometry=canvas.geometry(),
        total_length=len(record.seq),
        strandedness=bool(cfg.canvas.strandedness),
        show_features=True,
        show_ticks=True,
        show_depth=show_depth,
        show_gc=True,
        show_skew=True,
        track_ids=tuple(canvas.track_ids.items()),
    )


@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
@pytest.mark.parametrize(
    ("stack", "row_id"),
    [
        pytest.param(UNPLACED_ANNOTATIONS_STACK, "review", id="annotations"),
        pytest.param(
            ("features:features", "ticks:ticks", "gc_content:gc_content", "gc_skew:gc_skew", "at_skew:gc_skew@nt=AT"),
            "at_skew",
            id="second-numeric-row-of-its-kind",
        ),
        # Pins: the only numeric row of its kind with an id the preset has no row for, and a ticks row, already
        # drew as stated.
        pytest.param(("features:features", "ticks:ticks", "skew:gc_skew"), "skew", id="only-numeric-row-of-its-kind"),
        # A second depth row: depth does not count as an inside row the preset lacks, so the preset lanes stay on.
        pytest.param(
            (
                "features:features",
                "ticks:ticks",
                "gc_content:gc_content",
                "gc_skew:gc_skew",
                "depth:depth@track_index=0",
                "depth_2:depth@track_index=1",
            ),
            "depth_2",
            id="second-depth-row",
        ),
        pytest.param(("features:features", "ticks:ticks", "gc_content:gc_content", "gc_skew:gc_skew"), "ticks", id="ticks"),
    ],
)
def test_a_row_with_no_side_plans_as_the_row_stated_at_its_default_side(
    track_type: str, stack: tuple[str, ...], row_id: str
) -> None:
    from dataclasses import replace

    from gbdraw.diagrams.circular.radial_layout import resolve_circular_radial_layout
    from gbdraw.tracks.circular import circular_slot_default_side, parse_circular_track_slots

    given = parse_circular_track_slots(stack)
    context = _preset_context(track_type, show_depth=any(slot.renderer == "depth" for slot in given))
    stated = [replace(slot, side=circular_slot_default_side(slot.renderer)) if slot.id == row_id else slot for slot in given]

    def drawn(slots: list[CircularTrackSlot]) -> tuple[frozenset[str], object]:
        plan = circular_track_slots_from_preset_order(slots, track_type, context)
        layout = resolve_circular_radial_layout(
            total_length=context.total_length,
            geometry=context.geometry,
            cfg=context.cfg,
            slots=plan.slots,
            preferred_anchor_slot_ids=plan.preferred_anchor_slot_ids,
        )
        return plan.preferred_anchor_slot_ids, layout.slots

    assert drawn(given) == drawn(stated)


def test_the_request_writer_states_the_side_of_every_enabled_row() -> None:
    from gbdraw.diagrams.circular.presets import circular_track_slots_with_drawn_sides
    from gbdraw.tracks.circular import parse_circular_track_slots

    given = parse_circular_track_slots(
        (*UNPLACED_ANNOTATIONS_STACK, "at_skew:gc_skew@nt=AT", "skew2:gc_skew", "off:gc_content@enabled=false")
    )
    written = {
        slot.id: slot.side
        for slot in circular_track_slots_with_drawn_sides(given, "tuckin")
        if slot.renderer != "features"
    }
    assert written == {
        "review": "outside",
        "ticks": "inside",
        "gc_content": "inside",
        "gc_skew": "inside",
        "at_skew": "inside",
        "skew2": "inside",
        "off": None,
    }


DENSE_DEPTH_STACK = (
    "features:features",
    "ticks:ticks",
    "gc_content:gc_content",
    "gc_skew:gc_skew",
    "depth:depth@track_index=0",
    "depth_2:depth@track_index=1",
    "at_skew:gc_skew@nt=AT",
)
DENSE_NUMERIC_STACK = (
    "features:features",
    "gc_content:gc_content",
    "gc_skew:gc_skew",
    "x0:gc_content@nt=AC",
    "x1:gc_skew@nt=AC",
    "x2:gc_content@nt=AT",
    "x3:gc_skew@nt=AT",
    "x4:gc_skew@nt=AT",
    "ticks:ticks",
)


def _stated_inside(stack: tuple[str, ...]) -> tuple[str, ...]:
    # The stack as the Web writes it: every row but the features row states side=inside.
    return tuple(row if row.startswith("features:") else f"{row}{',' if '@' in row else '@'}side=inside" for row in stack)


def _innermost_ring_radius(svg_path: Path) -> float:
    import math
    import re
    import xml.etree.ElementTree as ET

    point = re.compile(r"[ML]\s*(-?\d+(?:\.\d+)?)[ ,](-?\d+(?:\.\d+)?)")
    radii = [
        math.hypot(float(x), float(y))
        for group in ET.parse(svg_path).getroot().iter("{http://www.w3.org/2000/svg}g")
        if group.get("data-gbdraw-slot-id") and group.get("data-gbdraw-slot-renderer") != "features"
        for path in group.iter("{http://www.w3.org/2000/svg}path")
        for x, y in point.findall(path.get("d", ""))
    ]
    assert radii
    return min(radii)


@pytest.mark.circular
@pytest.mark.parametrize("form", ["unstated", "stated"])
def test_a_dense_stack_with_a_second_depth_and_skew_row_keeps_its_rings_clear_of_the_definition(
    tmp_path: Path, gbdraw_runner, form: str
) -> None:
    # The rows on preset lanes take the Auto gap, which narrows with the stack, so the rings fit between the features
    # track and the centre text instead of all being drawn towards the centre over the definition.
    import math

    depth_args: list[str] = []
    for index, period in enumerate((700.0, 1000.0)):
        table = tmp_path / f"depth{index}.tsv"
        table.write_text(
            "".join(f"NC_012920.1\t{p}\t{100 + int(50 * math.sin(p / period))}\n" for p in range(1, 16570)),
            encoding="utf-8",
        )
        depth_args += ["--depth_track", str(table)]
    stack = DENSE_DEPTH_STACK if form == "unstated" else _stated_inside(DENSE_DEPTH_STACK)
    returncode, output, svg_path = gbdraw_runner.run(
        "circular",
        [HUMAN],
        "dense_depth",
        tmp_path,
        extra_args=[
            "--track_type", "tuckin", "--separate_strands", *depth_args,
            *[arg for row in stack for arg in ("--circular_track_slot", row)],
        ],
    )
    assert returncode == 0, output
    assert "definition lines do not fit" not in output
    assert _innermost_ring_radius(svg_path) > 100.0


@pytest.mark.circular
@pytest.mark.parametrize("form", ["unstated", "stated"])
def test_a_dense_stack_of_seven_gc_rows_draws(tmp_path: Path, gbdraw_runner, form: str) -> None:
    stack = DENSE_NUMERIC_STACK if form == "unstated" else _stated_inside(DENSE_NUMERIC_STACK)
    returncode, output, svg_path = gbdraw_runner.run(
        "circular",
        [HUMAN],
        "dense_numeric",
        tmp_path,
        extra_args=["--track_type", "middle", *[arg for row in stack for arg in ("--circular_track_slot", row)]],
    )
    assert returncode == 0, output
    assert svg_path.exists()


@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
def test_the_default_stack_states_no_gap_so_the_layout_gives_its_rows_the_auto_gap(track_type: str) -> None:
    # The preset rows of the default stack (no rows given) carry no gap: the layout's Auto gap is the one reading,
    # which narrows with the stack, instead of a copy of its number that the layout reads as the user's gap.
    from gbdraw.diagrams.circular.presets import circular_radial_plan_for_preset

    plan = circular_radial_plan_for_preset(track_type, _preset_context(track_type, show_depth=True))
    assert {slot.id for slot in plan.slots} == {"features", "ticks", "depth", "gc_content", "gc_skew"}
    assert {(slot.id, slot.inner_gap_px, slot.outer_gap_px) for slot in plan.slots} == {
        (slot.id, None, None) for slot in plan.slots
    }


@pytest.mark.circular
@pytest.mark.parametrize("track_type", ["tuckin", "middle"])
def test_a_dense_default_stack_keeps_its_rings_clear_of_the_definition(
    tmp_path: Path, gbdraw_runner, track_type: str
) -> None:
    # The default stack with every row it can have (separate strands, two depth tables, GC content and skew) and
    # wide features: its rings fit between the features track and the centre text.
    import math

    depth_args: list[str] = []
    for index, period in enumerate((700.0, 1000.0)):
        table = tmp_path / f"depth{index}.tsv"
        table.write_text(
            "".join(f"NC_012920.1\t{p}\t{100 + int(50 * math.sin(p / period))}\n" for p in range(1, 16570)),
            encoding="utf-8",
        )
        depth_args += ["--depth_track", str(table)]
    returncode, output, svg_path = gbdraw_runner.run(
        "circular",
        [HUMAN],
        "dense_default",
        tmp_path,
        extra_args=["--track_type", track_type, "--separate_strands", "--feature_width", "40", *depth_args],
    )
    assert returncode == 0, output
    assert "definition lines do not fit" not in output
    assert _innermost_ring_radius(svg_path) > 100.0


MJE = Path(__file__).resolve().parent / "test_inputs" / "MjeNMV.gbk"
RADIAL_LABELS = ("--labels", "both", "--label_placement", "radial", "--label_rendering", "external_only", "--legend", "none")
# The default stack as the Web writes it: placeCircularTrackStack states each row's side and lane.
WEB_DEFAULT_STACK = (
    "features:features@side=inside,lane_direction=inside",
    "ticks:ticks@side=inside,tick_label_layout=label_in_tick_out",
    "gc_content:gc_content@side=inside,nt=GC",
    "gc_skew:gc_skew@side=inside,nt=GC",
)


def _draw_svg(gbdraw_runner, tmp_path: Path, name: str, extra: list[str]) -> str:
    returncode, output, svg_path = gbdraw_runner.run("circular", [MJE], name, tmp_path, extra_args=extra)
    assert returncode == 0, output
    return svg_path.read_text(encoding="utf-8").replace(name, "OUT")


def _slot_args(stack: tuple[str, ...]) -> list[str]:
    return [arg for row in stack for arg in ("--circular_track_slot", row)]


@pytest.mark.circular
def test_the_default_stack_draws_what_its_web_form_draws_when_radial_labels_grow_the_axis(
    tmp_path: Path, gbdraw_runner
) -> None:
    # Radial labels grow the axis after the preset rows are planned; the numeric rows' width is the layout's Auto
    # width at the drawn axis, as for the rows the Web states, not a number taken at the axis before it grew.
    default = _draw_svg(gbdraw_runner, tmp_path, "default", list(RADIAL_LABELS))
    web = _draw_svg(gbdraw_runner, tmp_path, "web", [*RADIAL_LABELS, *_slot_args(WEB_DEFAULT_STACK)])
    assert default == web


@pytest.mark.circular
def test_a_features_row_with_no_side_draws_as_the_row_stated_inside_when_radial_labels_grow_the_axis(
    tmp_path: Path, gbdraw_runner
) -> None:
    rows = ("ticks:ticks@side=inside", "gc_content:gc_content@side=inside", "gc_skew:gc_skew@side=inside")
    unstated = _draw_svg(gbdraw_runner, tmp_path, "unstated", [*RADIAL_LABELS, *_slot_args(("features:features", *rows))])
    stated = _draw_svg(
        gbdraw_runner, tmp_path, "stated", [*RADIAL_LABELS, *_slot_args(("features:features@side=inside", *rows))]
    )
    assert unstated == stated
