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
    # The second GC skew row sets the preset's GC skew rows aside; a stated side would move the GC skew paths, so the
    # stack the request writer writes must draw what the stack as given draws.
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
def test_the_session_of_a_stack_with_an_annotations_row_with_no_side_replays_the_command_figure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, inputs: tuple[Path, ...], extra: tuple[str, ...]
) -> None:
    # The preset planner reads an annotations row with no side as an inside row, so the Session keeps it unstated:
    # a stated side takes the planner's other path (preset lanes, and on a Multi-Record Canvas the record summary's
    # reserve) and the replay moves the GC skew ring.
    import sys

    from gbdraw.cli import main as cli_main

    table = tmp_path / "annotations.tsv"
    table.write_text(ANNOTATIONS_ON_RECORD_1, encoding="utf-8")
    slots = [arg for slot in UNPLACED_ANNOTATIONS_STACK for arg in ("--circular_track_slot", slot)]
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", [
        "gbdraw", "circular", "--gbk", *map(str, inputs), *extra, "--annotation_table", str(table), *slots,
        "-o", "command", "-f", "svg", "--session_output", "command.gbdraw",
    ])
    cli_main()
    monkeypatch.setattr(sys, "argv", ["gbdraw", "render", "--session", "command.gbdraw", "-o", "replay", "-f", "svg"])
    cli_main()
    assert (tmp_path / "replay.svg").read_text(encoding="utf-8") == (tmp_path / "command.svg").read_text(encoding="utf-8")
