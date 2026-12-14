from __future__ import annotations

import hashlib
import re
from pathlib import Path
from types import SimpleNamespace

import pytest

from gbdraw.canvas import CircularCanvasConfigurator
from gbdraw.circular import circular_main
from gbdraw.config.models import CircularRenderProfile, GbdrawConfig
from gbdraw.config.modify import modify_config_dict
from gbdraw.config.toml import load_config_toml
from gbdraw.configurators import DepthConfigurator
from gbdraw.layout.circular_depth_axis import CircularScalarAxes, DepthSlotWidth, scalar_axis_footprint
from gbdraw.layout.series_style import ScalarAxisStyle
from gbdraw.exceptions import ValidationError
from gbdraw.diagrams.circular.radial_layout import (
    CircularScaleRooms,
    build_circular_feature_layout,
    measure_circular_feature_stack,
    resolve_circular_radial_layout,
)
from gbdraw.layout.circular import (
    CircularFeatureLayout,
    CircularRadialLayout,
    RadialBand,
    calculate_feature_position_factors_circular,
)
from gbdraw.tracks import CircularTrackSlot, ScalarSpec


class _Feature:
    def __init__(self, track_id: int) -> None:
        self.feature_track_id = track_id


def test_radial_contracts_are_owned_by_layout_layer() -> None:
    assert RadialBand.__module__ == "gbdraw.layout.circular"
    assert CircularFeatureLayout.__module__ == "gbdraw.layout.circular"
    assert CircularRadialLayout.__module__ == "gbdraw.layout.circular"


@pytest.mark.parametrize(
    ("preset", "expected_center", "expected_inner", "expected_outer"),
    [
        ("tuckin", 93.0, 88.0, 98.0),
        ("middle", 100.0, 95.0, 105.0),
        ("spreadout", 107.0, 102.0, 112.0),
    ],
)
def test_feature_stack_metrics_follow_preset_radius_rules(
    preset: str,
    expected_center: float,
    expected_inner: float,
    expected_outer: float,
) -> None:
    metrics = measure_circular_feature_stack(
        axis_radius_px=100.0,
        lane_width_px=10.0,
        lane_spacing_px=2.0,
        preset=preset,
        strandedness=False,
        track_ids=(0,),
    )

    assert metrics.lane_count == 1
    assert metrics.band_width_px == pytest.approx(10.0)
    assert metrics.center_radius_px == pytest.approx(expected_center)
    assert metrics.inner_radius_px == pytest.approx(expected_inner)
    assert metrics.outer_radius_px == pytest.approx(expected_outer)


def test_stranded_feature_stack_lane_order_is_preset_deterministic() -> None:
    tuckin = measure_circular_feature_stack(
        axis_radius_px=100.0,
        lane_width_px=10.0,
        lane_spacing_px=2.0,
        preset="tuckin",
        strandedness=True,
        track_ids=(-1, 0),
    )
    middle = measure_circular_feature_stack(
        axis_radius_px=100.0,
        lane_width_px=10.0,
        lane_spacing_px=2.0,
        preset="middle",
        strandedness=True,
        track_ids=(-1, 0),
    )
    spreadout = measure_circular_feature_stack(
        axis_radius_px=100.0,
        lane_width_px=10.0,
        lane_spacing_px=2.0,
        preset="spreadout",
        strandedness=True,
        track_ids=(-1, 0),
    )

    assert tuckin.lane_centers_by_track_id[-1] == pytest.approx(81.0)
    assert tuckin.lane_centers_by_track_id[0] == pytest.approx(93.0)
    assert middle.lane_centers_by_track_id[-1] == pytest.approx(94.0)
    assert middle.lane_centers_by_track_id[0] == pytest.approx(106.0)
    assert spreadout.lane_centers_by_track_id[-1] == pytest.approx(107.0)
    assert spreadout.lane_centers_by_track_id[0] == pytest.approx(119.0)

    for metrics in (tuckin, middle, spreadout):
        assert metrics.lane_centers_by_track_id[0] > metrics.lane_centers_by_track_id[-1]


@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
def test_stranded_feature_position_factors_keep_positive_strand_outermost(
    track_type: str,
) -> None:
    positive = calculate_feature_position_factors_circular(
        total_length=1000,
        strand="positive",
        track_ratio=0.19,
        cds_ratio=0.1,
        offset=0.0,
        track_type=track_type,
        strandedness=True,
    )
    negative = calculate_feature_position_factors_circular(
        total_length=1000,
        strand="negative",
        track_ratio=0.19,
        cds_ratio=0.1,
        offset=0.0,
        track_type=track_type,
        strandedness=True,
    )

    assert positive[1] > negative[1]


def test_middle_combined_feature_center_is_axis_radius() -> None:
    layout = build_circular_feature_layout(
        {"a": _Feature(0)},
        axis_radius_px=390.0,
        width_px=74.1,
        track_type="middle",
        strandedness=False,
    )

    assert layout is not None
    assert layout.lanes_by_track_id[0].center_px == pytest.approx(390.0)


def test_spreadout_and_tuckin_feature_lanes_stay_on_expected_side() -> None:
    spreadout = build_circular_feature_layout(
        {"a": _Feature(0), "b": _Feature(1)},
        axis_radius_px=390.0,
        width_px=74.1,
        track_type="spreadout",
        strandedness=False,
    )
    tuckin = build_circular_feature_layout(
        {"a": _Feature(0), "b": _Feature(1)},
        axis_radius_px=390.0,
        width_px=74.1,
        track_type="tuckin",
        strandedness=False,
    )

    assert spreadout is not None
    assert tuckin is not None
    assert all(lane.inner_px > 390.0 for lane in spreadout.lanes_by_track_id.values())
    assert all(lane.outer_px < 390.0 for lane in tuckin.lanes_by_track_id.values())


def test_tuckin_combined_feature_lane_sits_close_to_axis() -> None:
    layout = build_circular_feature_layout(
        {"a": _Feature(0)},
        axis_radius_px=390.0,
        width_px=74.1,
        track_type="tuckin",
        strandedness=False,
    )

    assert layout is not None
    spacing_px = 0.01 * 390.0
    assert layout.lanes_by_track_id[0].center_px == pytest.approx(390.0 - spacing_px - (0.5 * 74.1))
    assert layout.lanes_by_track_id[0].outer_px == pytest.approx(390.0 - spacing_px)


def test_tuckin_combined_feature_position_factors_sit_close_to_axis() -> None:
    factors = calculate_feature_position_factors_circular(
        total_length=1000,
        strand="positive",
        track_ratio=0.19,
        cds_ratio=0.1,
        offset=0.0,
        track_type="tuckin",
        strandedness=False,
        track_id=0,
    )

    assert factors == pytest.approx([0.89, 0.94, 0.99])


def test_tuckin_combined_overlap_position_factors_still_move_inward() -> None:
    factors = calculate_feature_position_factors_circular(
        total_length=1000,
        strand="positive",
        track_ratio=0.19,
        cds_ratio=0.1,
        offset=0.0,
        track_type="tuckin",
        strandedness=False,
        track_id=2,
    )

    assert factors == pytest.approx([0.67, 0.72, 0.77])


def test_custom_core_slot_order_moves_feature_inward_when_ticks_are_axis_side() -> None:
    canvas_config, cfg = _small_radial_canvas()
    layout = resolve_circular_radial_layout(
        total_length=5_500_000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="ticks", renderer="ticks"),
            CircularTrackSlot(id="features", renderer="features"),
        ],
        feature_dict={"a": _Feature(0)},
    )

    assert layout.features is not None
    assert layout.ticks is not None
    assert layout.ticks.reserved_band_px.inner_px >= layout.features.all_band_px.outer_px - 1e-6
    assert layout.features.all_band_px.outer_px < layout.axis.radius_px - 1.0


def test_custom_core_slot_order_keeps_default_feature_then_ticks_order() -> None:
    canvas_config, cfg = _small_radial_canvas()
    layout = resolve_circular_radial_layout(
        total_length=5_500_000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="features", renderer="features"),
            CircularTrackSlot(id="ticks", renderer="ticks"),
        ],
        feature_dict={"a": _Feature(0)},
    )

    assert layout.features is not None
    assert layout.ticks is not None
    assert layout.features.all_band_px.inner_px > layout.ticks.reserved_band_px.outer_px


def test_pinned_inside_slots_are_reserved_before_auto_feature_slots() -> None:
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.circular.track_type": 'tuckin',
            "canvas.strandedness": True,
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)
    record = SimpleNamespace(seq="N" * 1000)
    profile = CircularRenderProfile(cfg)
    canvas_config = CircularCanvasConfigurator("test", profile, "none", record)
    canvas_config.radius = 100.0

    with pytest.raises(Exception, match="cannot fit inside"):
        resolve_circular_radial_layout(
            total_length=1000,
            geometry=canvas_config.geometry(),
            cfg=canvas_config.profile.config,
            slots=[
                CircularTrackSlot(
                    id="upper_spacer",
                    renderer="spacer",
                    radius=ScalarSpec(70.0, "px"),
                    width=ScalarSpec(8.0, "px"),
                ),
                CircularTrackSlot(
                    id="features",
                    renderer="features",
                    width=ScalarSpec(10.0, "px"),
                ),
            ],
            feature_dict={"plus": _Feature(0), "minus": _Feature(-1)},
            definition_reserved_radius_px=60.0,
            center_reserved_radius_explicit=True,
        )


def _small_radial_canvas() -> tuple[CircularCanvasConfigurator, GbdrawConfig]:
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": 'tuckin',
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)
    record = SimpleNamespace(seq="N" * 1000)
    profile = CircularRenderProfile(cfg)
    canvas_config = CircularCanvasConfigurator("test", profile, "none", record)
    canvas_config.radius = 100.0
    return canvas_config, cfg


def test_auto_conservation_stack_compresses_ring_width_and_gap_when_tight() -> None:
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 300.0
    conservation_slots = [
        CircularTrackSlot(id=f"conservation_{idx}", renderer="sequence_conservation")
        for idx in range(22)
    ]

    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="features", renderer="features"),
            *conservation_slots,
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content"),
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew"),
        ],
        feature_dict={"a": _Feature(0)},
    )

    by_id = {slot.id: slot for slot in layout.slots}
    resolved_conservation = [by_id[f"conservation_{idx}"] for idx in range(22)]
    assert all(slot.compressed for slot in resolved_conservation)
    assert resolved_conservation[0].resolved_width_px < resolved_conservation[0].requested_width_px

    gap_px = (
        resolved_conservation[0].packing_band_px.inner_px
        - resolved_conservation[1].packing_band_px.outer_px
    )
    assert gap_px == pytest.approx(1.0)
    assert gap_px < 0.01 * float(canvas_config.radius)
    assert by_id["gc_content"].compressed
    assert by_id["gc_skew"].compressed


def test_outside_physical_gap_uses_facing_radial_sides() -> None:
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 300.0

    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(
                id="outer",
                renderer="dinucleotide_content",
                side="outside",
                width=ScalarSpec(10.0, "px"),
                inner_gap_px=31.0,
                outer_gap_px=0.0,
            ),
            CircularTrackSlot(
                id="inner",
                renderer="dinucleotide_skew",
                side="outside",
                width=ScalarSpec(10.0, "px"),
                inner_gap_px=0.0,
                outer_gap_px=7.0,
            ),
        ],
    )

    by_id = {slot.id: slot for slot in layout.slots}
    gap = by_id["outer"].packing_band_px.inner_px - by_id["inner"].packing_band_px.outer_px
    assert gap == pytest.approx(31.0)


def test_inside_physical_gap_uses_facing_radial_sides() -> None:
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 300.0

    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(
                id="outer",
                renderer="dinucleotide_content",
                side="inside",
                width=ScalarSpec(10.0, "px"),
                inner_gap_px=29.0,
                outer_gap_px=0.0,
            ),
            CircularTrackSlot(
                id="inner",
                renderer="dinucleotide_skew",
                side="inside",
                width=ScalarSpec(10.0, "px"),
                inner_gap_px=0.0,
                outer_gap_px=11.0,
            ),
        ],
    )

    by_id = {slot.id: slot for slot in layout.slots}
    gap = by_id["outer"].packing_band_px.inner_px - by_id["inner"].packing_band_px.outer_px
    assert gap == pytest.approx(29.0)


def test_explicit_inside_gaps_are_not_auto_compressed_when_widths_are() -> None:
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 300.0
    conservation_slots = [
        CircularTrackSlot(
            id=f"conservation_{idx}",
            renderer="sequence_conservation",
            inner_gap_px=4.0,
            outer_gap_px=4.0,
        )
        for idx in range(18)
    ]

    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="features", renderer="features"),
            *conservation_slots,
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content"),
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew"),
        ],
        feature_dict={"a": _Feature(0)},
    )

    by_id = {slot.id: slot for slot in layout.slots}
    resolved_conservation = [by_id[f"conservation_{idx}"] for idx in range(18)]
    assert any(slot.compressed for slot in resolved_conservation)
    gap_px = (
        resolved_conservation[0].packing_band_px.inner_px
        - resolved_conservation[1].packing_band_px.outer_px
    )
    assert gap_px == pytest.approx(4.0)


def test_explicit_conservation_ring_width_is_not_auto_compressed() -> None:
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 300.0

    with pytest.raises(Exception, match="cannot fit inside"):
        resolve_circular_radial_layout(
            total_length=1000,
            geometry=canvas_config.geometry(),
            cfg=canvas_config.profile.config,
            slots=[
                CircularTrackSlot(id="features", renderer="features"),
                *[
                    CircularTrackSlot(
                        id=f"conservation_{idx}",
                        renderer="sequence_conservation",
                        width=ScalarSpec(20.0, "px"),
                    )
                    for idx in range(22)
                ],
            ],
            feature_dict={"a": _Feature(0)},
        )


def test_radial_numeric_stack_places_default_inside_tracks_when_space_allows() -> None:
    canvas_config, cfg = _small_radial_canvas()
    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content"),
            CircularTrackSlot(id="at_skew", renderer="dinucleotide_skew"),
        ],
        definition_reserved_radius_px=60.0,
    )
    by_id = {track.id: track for track in layout.tracks}

    assert by_id["gc_content"].draw_band_px.width_px == pytest.approx(19.0)
    assert by_id["at_skew"].draw_band_px.width_px == pytest.approx(19.0)
    assert by_id["gc_content"].draw_band_px.inner_px > by_id["at_skew"].draw_band_px.outer_px
    assert min(track.draw_band_px.inner_px for track in layout.tracks) >= 60.0 - 1e-6


def test_radial_numeric_stack_compresses_group_no_lower_than_readable_minimum() -> None:
    canvas_config, cfg = _small_radial_canvas()
    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content"),
            CircularTrackSlot(id="at_skew", renderer="dinucleotide_skew"),
        ],
        definition_reserved_radius_px=65.0,
        center_reserved_radius_explicit=True,
    )
    by_id = {track.id: track for track in layout.tracks}

    assert by_id["gc_content"].draw_band_px.width_px < 19.0
    assert by_id["at_skew"].draw_band_px.width_px < 19.0
    assert by_id["gc_content"].draw_band_px.width_px >= 12.35 - 1e-6
    assert by_id["at_skew"].draw_band_px.width_px >= 12.35 - 1e-6
    assert min(track.draw_band_px.inner_px for track in layout.tracks) >= 65.0 - 1e-6


def test_radial_numeric_stack_raises_when_readable_minimum_cannot_fit() -> None:
    canvas_config, cfg = _small_radial_canvas()

    with pytest.raises(Exception, match="Circular track slot 'at_skew' cannot fit inside"):
        resolve_circular_radial_layout(
            total_length=1000,
            geometry=canvas_config.geometry(),
            cfg=canvas_config.profile.config,
            slots=[
                CircularTrackSlot(id="gc_content", renderer="dinucleotide_content"),
                CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew"),
                CircularTrackSlot(id="at_skew", renderer="dinucleotide_skew"),
            ],
            definition_reserved_radius_px=70.0,
            center_reserved_radius_explicit=True,
        )


def test_outside_auto_numeric_width_is_independent_from_inside_compression() -> None:
    canvas_config, cfg = _small_radial_canvas()
    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="outer_skew", renderer="dinucleotide_skew", side="outside"),
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content"),
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew"),
        ],
        definition_reserved_radius_px=65.0,
        center_reserved_radius_explicit=True,
    )
    by_id = {track.id: track for track in layout.tracks}

    assert by_id["outer_skew"].side == "outside"
    assert by_id["outer_skew"].draw_band_px.width_px == pytest.approx(19.0)
    assert by_id["gc_skew"].draw_band_px.width_px < by_id["outer_skew"].draw_band_px.width_px
    assert by_id["outer_skew"].draw_band_px.inner_px >= canvas_config.radius


def test_outside_auto_stack_order_is_outermost_first() -> None:
    canvas_config, cfg = _small_radial_canvas()
    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="outer_content", renderer="dinucleotide_content", side="outside"),
            CircularTrackSlot(id="middle_skew", renderer="dinucleotide_skew", side="outside"),
            CircularTrackSlot(id="inner_depth", renderer="depth", side="outside"),
        ],
    )
    by_id = {track.id: track for track in layout.tracks}

    assert by_id["outer_content"].draw_band_px.inner_px >= by_id["middle_skew"].draw_band_px.outer_px
    assert by_id["middle_skew"].draw_band_px.inner_px >= by_id["inner_depth"].draw_band_px.outer_px
    assert by_id["inner_depth"].draw_band_px.inner_px >= canvas_config.radius


def test_user_preset_generated_private_param_is_rejected() -> None:
    canvas_config, cfg = _small_radial_canvas()
    tagged_slot = CircularTrackSlot(
        id="gc_content",
        renderer="dinucleotide_content",
        radius=ScalarSpec(0.5, "factor"),
        width=ScalarSpec(20.0, "px"),
        params={"_preset_generated": True},
    )

    with pytest.raises(ValueError, match="private parameter '_preset_generated'"):
        resolve_circular_radial_layout(
            total_length=1000,
            geometry=canvas_config.geometry(),
            cfg=canvas_config.profile.config,
            slots=[tagged_slot],
            definition_reserved_radius_px=35.0,
        )


def test_depth_reserved_band_includes_axis_radial_footprint_without_depth_df() -> None:
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": False,
            "canvas.show_skew": False,
            "canvas.show_depth": True,
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)
    record = SimpleNamespace(seq="N" * 1000)
    profile = CircularRenderProfile(cfg)
    canvas_config = CircularCanvasConfigurator("test", profile, "none", record)
    canvas_config.radius = 100.0
    depth_config = DepthConfigurator(10, 10, profile, show_axis=True, show_ticks=True)
    width_px = 24.0

    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(
                id="depth",
                renderer="depth",
                radius=ScalarSpec(0.7, "factor"),
                width=ScalarSpec(width_px, "px"),
            )
        ],
        scales=CircularScaleRooms(CircularScalarAxes(depth=ScalarAxisStyle.of(depth_config))),
    )
    depth = layout.tracks[0]
    footprint = scalar_axis_footprint(ScalarAxisStyle.of(depth_config), width_px)

    assert depth.draw_band_px is not None
    assert depth.reserved_band_px is not None
    assert depth.draw_band_px.width_px == pytest.approx(width_px)
    assert depth.reserved_band_px.inner_px == pytest.approx(
        depth.draw_band_px.inner_px - footprint.radial_inner_extra_px
    )
    assert depth.reserved_band_px.outer_px == pytest.approx(
        depth.draw_band_px.outer_px + footprint.radial_outer_extra_px
    )

    hidden_axis_config = DepthConfigurator(10, 10, profile, show_axis=False)
    hidden_axis_layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(
                id="depth",
                renderer="depth",
                radius=ScalarSpec(0.7, "factor"),
                width=ScalarSpec(width_px, "px"),
            )
        ],
        scales=CircularScaleRooms(CircularScalarAxes(depth=ScalarAxisStyle.of(hidden_axis_config))),
    )
    hidden_axis_depth = hidden_axis_layout.tracks[0]
    assert hidden_axis_depth.reserved_band_px == hidden_axis_depth.draw_band_px


@pytest.mark.parametrize(
    ("gc_font", "depth_font", "expected_font"),
    [
        # Without its own size the GC axis takes the depth axis's: its own, or the Auto size of the depth track.
        (None, None, 5.28),
        (None, 7.0, 7.0),
        # Its own size wins.
        (9.0, 7.0, 9.0),
    ],
)
def test_a_percent_gc_slot_reserves_half_its_numbered_label_line_in_the_font_it_is_drawn_in(
    gc_font: float | None, depth_font: float | None, expected_font: float
) -> None:
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 200.0

    def axis(tick_font_size: float | None, axis_labels: str = "numbered") -> ScalarAxisStyle:
        return ScalarAxisStyle(show_axis=True, show_ticks=True, tick_font_size=tick_font_size, axis_labels=axis_labels)

    def layout(gc_labels: str):
        return resolve_circular_radial_layout(
            total_length=1000,
            geometry=canvas_config.geometry(),
            cfg=cfg,
            slots=[
                CircularTrackSlot(id="depth", renderer="depth", radius=ScalarSpec(0.8, "factor"), width=ScalarSpec(24.0, "px")),
                CircularTrackSlot(
                    id="gc", renderer="dinucleotide_content", radius=ScalarSpec(0.6, "factor"),
                    width=ScalarSpec(40.0, "px"), params={"nt": "GC"},
                ),
            ],
            scales=CircularScaleRooms(CircularScalarAxes(depth=axis(depth_font), gc_content=axis(gc_font, gc_labels))),
        )

    numbered = layout("numbered")
    gc = next(slot for slot in numbered.tracks if slot.id == "gc")
    assert gc.draw_band_px is not None and gc.reserved_band_px is not None
    assert gc.reserved_band_px.outer_px - gc.draw_band_px.outer_px == pytest.approx(0.5 * expected_font)
    assert gc.draw_band_px.inner_px - gc.reserved_band_px.inner_px == pytest.approx(0.5 * expected_font)
    # The range label sits inside the band: the band keeps no room past it.
    ranged = next(slot for slot in layout("range").tracks if slot.id == "gc")
    assert ranged.reserved_band_px == ranged.draw_band_px
    # A GC axis without numbered labels is left out of the axes the layout reads.
    assert CircularScalarAxes.of(None, axis(gc_font, "range")).gc_content is None


def test_each_depth_slot_reserves_room_for_its_own_tracks_numbered_labels_and_the_gc_axis_takes_the_first() -> None:
    # OV-2875: a depth track with its own tick font draws its numbers in it, so its slot keeps room in that font;
    # the Percent GC axis takes the font of the first depth slot that draws an axis.
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 200.0

    def axis(tick_font_size: float | None) -> ScalarAxisStyle:
        return ScalarAxisStyle(show_axis=True, show_ticks=True, tick_font_size=tick_font_size, axis_labels="numbered")

    scalar_axes = CircularScalarAxes(
        gc_content=axis(None),
        depth_tracks=((0, axis(6.0)), (1, axis(14.0))),
    )
    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=cfg,
        slots=[
            CircularTrackSlot(
                id="depth_2", renderer="depth", radius=ScalarSpec(0.9, "factor"), width=ScalarSpec(24.0, "px"),
                params={"track_index": 1},
            ),
            CircularTrackSlot(
                id="depth_1", renderer="depth", radius=ScalarSpec(0.65, "factor"), width=ScalarSpec(24.0, "px"),
                params={"track_index": 0},
            ),
            CircularTrackSlot(
                id="gc", renderer="dinucleotide_content", radius=ScalarSpec(0.4, "factor"),
                width=ScalarSpec(40.0, "px"), params={"nt": "GC"},
            ),
        ],
        scales=CircularScaleRooms(scalar_axes),
    )
    room = {
        slot.id: slot.reserved_band_px.outer_px - slot.draw_band_px.outer_px
        for slot in layout.tracks
        if slot.draw_band_px is not None and slot.reserved_band_px is not None
    }
    assert room["depth_2"] == pytest.approx(7.0)
    assert room["depth_1"] == pytest.approx(3.0)
    assert room["gc"] == pytest.approx(7.0)
    # A depth slot of a track that is not drawn keeps no axis room and gives the GC axis no font.
    assert scalar_axes.depth_axis(2) is None
    assert scalar_axes.gc_tick_font_size(
        axis(None), [DepthSlotWidth(2, 24.0), DepthSlotWidth(0, 24.0)]
    ) == pytest.approx(6.0)


@pytest.mark.parametrize("side", ["inside", "outside"])
def test_unpinned_rows_pack_on_both_sides_of_a_pinned_row_in_stack_order(side: str) -> None:
    # Stack order runs from the outermost row to the innermost on both sides of the axis.
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 300.0
    pinned_radius = 0.5 if side == "inside" else 1.5
    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="above", renderer="dinucleotide_content", side=side),
            CircularTrackSlot(
                id="pinned",
                renderer="dinucleotide_skew",
                side=side,
                radius=ScalarSpec(pinned_radius, "factor"),
            ),
            CircularTrackSlot(id="below", renderer="dinucleotide_content", side=side),
        ],
    )
    by_id = {slot.id: slot.packing_band_px for slot in layout.slots}
    gap = 0.01 * canvas_config.radius

    assert by_id["pinned"].center_px == pytest.approx(pinned_radius * canvas_config.radius)
    assert by_id["above"].inner_px >= by_id["pinned"].outer_px + gap - 1e-6
    assert by_id["below"].outer_px <= by_id["pinned"].inner_px - gap + 1e-6
    if side == "inside":
        assert by_id["above"].outer_px <= canvas_config.radius - gap + 1e-6
    else:
        assert by_id["below"].inner_px >= canvas_config.radius + gap - 1e-6


def test_outside_row_after_a_pinned_feature_row_lies_between_it_and_the_axis() -> None:
    # The order check skips feature rows, so this order was not enforced before.
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 300.0
    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(
                id="features",
                renderer="features",
                side="outside",
                radius=ScalarSpec(1.4, "factor"),
                params={"lane_direction": "outside"},
            ),
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", side="outside"),
        ],
        feature_dict={"a": _Feature(0)},
    )
    by_id = {slot.id: slot.packing_band_px for slot in layout.slots}

    assert by_id["gc_skew"].inner_px >= canvas_config.radius
    assert by_id["gc_skew"].outer_px < by_id["features"].inner_px


_FACING_GAP_PX = 20.0


def _facing_gap_stack(case: str) -> tuple[list[CircularTrackSlot], str, str]:
    """Slots, then the outer and the inner row of the adjacent pair."""

    if case == "inside_after_pin":
        return [
            CircularTrackSlot(id="pinned", renderer="dinucleotide_content", side="inside", radius=ScalarSpec(0.6, "factor")),
            CircularTrackSlot(id="next", renderer="dinucleotide_skew", side="inside", outer_gap_px=_FACING_GAP_PX),
        ], "pinned", "next"
    if case == "inside_after_pin_gap_on_pin":
        return [
            CircularTrackSlot(
                id="pinned",
                renderer="dinucleotide_content",
                side="inside",
                radius=ScalarSpec(0.6, "factor"),
                inner_gap_px=_FACING_GAP_PX,
            ),
            CircularTrackSlot(id="next", renderer="dinucleotide_skew", side="inside"),
        ], "pinned", "next"
    if case == "outside_after_pin":
        return [
            CircularTrackSlot(id="above", renderer="dinucleotide_skew", side="outside", inner_gap_px=_FACING_GAP_PX),
            CircularTrackSlot(id="pinned", renderer="dinucleotide_content", side="outside", radius=ScalarSpec(1.3, "factor")),
        ], "above", "pinned"
    if case == "inside_after_overlay_boundary":
        return [
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content", side="inside"),
            CircularTrackSlot(id="ticks", renderer="ticks", side="overlay"),
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", side="inside", outer_gap_px=_FACING_GAP_PX),
        ], "gc_content", "gc_skew"
    if case == "inside_after_pinned_features":
        return [
            CircularTrackSlot(
                id="features",
                renderer="features",
                side="inside",
                radius=ScalarSpec(0.8, "factor"),
                params={"lane_direction": "inside"},
            ),
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", side="inside", outer_gap_px=_FACING_GAP_PX),
        ], "features", "gc_skew"
    if case == "inside_below_outside_features_across_axis":
        return [
            CircularTrackSlot(
                id="features",
                renderer="features",
                side="outside",
                radius=ScalarSpec(1.0, "factor"),
                params={"lane_direction": "outside"},
            ),
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", side="inside", outer_gap_px=_FACING_GAP_PX),
        ], "features", "gc_skew"
    if case == "outside_above_inside_features_across_axis":
        return [
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", side="outside", inner_gap_px=_FACING_GAP_PX),
            CircularTrackSlot(
                id="features",
                renderer="features",
                side="inside",
                radius=ScalarSpec(1.0, "factor"),
                params={"lane_direction": "inside"},
            ),
        ], "gc_skew", "features"
    assert case == "between_ordinary_rows"
    return [
        CircularTrackSlot(id="gc_content", renderer="dinucleotide_content", side="inside"),
        CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", side="inside", outer_gap_px=_FACING_GAP_PX),
    ], "gc_content", "gc_skew"


@pytest.mark.parametrize(
    "case",
    [
        "inside_after_pin",
        "inside_after_pin_gap_on_pin",
        "outside_after_pin",
        "inside_after_overlay_boundary",
        "inside_after_pinned_features",
        "inside_below_outside_features_across_axis",
        "outside_above_inside_features_across_axis",
        "between_ordinary_rows",
    ],
)
def test_adjacent_rows_keep_the_larger_facing_gap_after_a_pin_or_group_boundary(case: str) -> None:
    # GX-04: the gap between two adjacent rows is the larger of the inner row's
    # outer gap and the outer row's inner gap, wherever the rows are placed.
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 300.0
    slots, outer_id, inner_id = _facing_gap_stack(case)

    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=slots,
        feature_dict={"a": _Feature(0)},
    )

    by_id = {slot.id: slot.packing_band_px for slot in layout.slots}
    assert by_id[outer_id].inner_px - by_id[inner_id].outer_px == pytest.approx(_FACING_GAP_PX)


_HMMTDNA = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"


def test_cli_outer_gap_after_a_pinned_row_is_reserved(tmp_path: Path) -> None:
    # GX-04: this stack failed with "order cannot be honored"; without the pin it rendered.
    circular_main(
        [
            "--gbk",
            str(_HMMTDNA),
            "--circular_track_slot",
            "gc_content:dinucleotide_content@side=inside,r=0.6",
            "--circular_track_slot",
            "gc_skew:dinucleotide_skew@side=inside,outer_gap_px=20",
            "--circular_track_axis_index",
            "0",
            "-f",
            "svg",
            "-o",
            str(tmp_path / "gx04"),
        ]
    )

    assert (tmp_path / "gx04.svg").is_file()


def _gx05_args(gc_content_spec: str, output: Path) -> list[str]:
    return [
        "--gbk",
        str(_HMMTDNA),
        "--track_type",
        "tuckin",
        "--separate_strands",
        "--labels",
        "none",
        "-k",
        "CDS,rRNA,tRNA,tmRNA,ncRNA,misc_RNA,repeat_region",
        "--circular_track_slot",
        "features:features@lane_direction=inside",
        "--circular_track_slot",
        "ticks:ticks@side=inside,tick_label_layout=label_in_tick_out",
        "--circular_track_slot",
        f"gc_content:dinucleotide_content@side=inside,{gc_content_spec}",
        "--circular_track_slot",
        "gc_skew:dinucleotide_skew@side=inside",
        "--circular_track_axis_index",
        "0",
        "-f",
        "svg",
        "-o",
        str(output),
    ]


def test_cli_pin_just_above_the_auto_radius_compresses_the_pinned_row(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # GX-05, GX-17: gc_content's Auto radius is 0.61695 R (0.60692 R while labels
    # inside the scale kept a quarter of their height more from the ticks, OV-3300;
    # 0.60128 R while the tick labels were laid out in points, OV-165). Just above
    # it, its full width leaves features and ticks too little room. A pinned row
    # with an Auto width now compresses like Auto, centred on its radius.
    import gbdraw.diagrams.circular.assemble as assemble_module

    layouts = []
    resolve = assemble_module.resolve_circular_radial_layout

    def capture(*args, **kwargs):
        layout = resolve(*args, **kwargs)
        layouts.append(layout)
        return layout

    monkeypatch.setattr(assemble_module, "resolve_circular_radial_layout", capture)
    circular_main(_gx05_args("r=0.6170", tmp_path / "gx05"))

    assert (tmp_path / "gx05.svg").is_file()
    gc_content = next(slot for slot in layouts[-1].slots if slot.id == "gc_content")
    assert gc_content.anchor_radius_px == pytest.approx(0.6170 * layouts[-1].axis.radius_px)
    assert gc_content.packing_band_px.center_px == pytest.approx(gc_content.anchor_radius_px)
    assert gc_content.compressed
    assert 10.0 <= gc_content.resolved_width_px < gc_content.requested_width_px


def test_cli_pinned_row_with_an_explicit_width_keeps_it(tmp_path: Path) -> None:
    # An explicit width is not compressed: the same pin then leaves the ticks no room.
    with pytest.raises(ValidationError, match="'ticks' cannot fit inside between") as error:
        circular_main(_gx05_args("r=0.6170,w=74.1px", tmp_path / "explicit"))
    assert error.value.diagnostic == {
        "code": "TRACK_LAYOUT",
        "reason": "CANNOT_FIT",
        "innerPx": 282,
        "outerPx": 386,
        "slotIndex": 1,
        # OV-1276: the scale ticks offer hiding the scale.
        "slotTrack": "ticks",
    }


@pytest.mark.parametrize("width", ["8", "33"])
def test_a_typed_width_wider_than_the_inside_band_names_its_own_row(tmp_path: Path, width: str) -> None:
    # OV-2314: a bare width is a factor of the radius, so w=8 asks for 800 % of it. The GC content row takes the
    # whole inside band and the Auto GC skew row under it then has none; the failure names the GC content row, with
    # its width, not the Auto row. The CLI and the typed request (the Web's route) name the same row.
    from Bio import SeqIO

    from gbdraw.api import CircularDiagramOptions, CircularRequestTrackOptions
    from gbdraw.api.diagram import build_circular_diagram
    from gbdraw.web_support.error_adapter import serialize_web_error

    args = _gx05_args(f"w={width}", tmp_path / "cli")
    with pytest.raises(ValidationError, match=r"'gc_content' \(\d+\.\dpx wide\) cannot fit inside between") as cli:
        circular_main(args)
    slots = [args[index + 1] for index, arg in enumerate(args) if arg == "--circular_track_slot"]
    record = next(SeqIO.parse(str(_HMMTDNA), "genbank"))
    with pytest.raises(ValidationError) as typed:
        build_circular_diagram(
            record,
            options=CircularDiagramOptions(
                tracks=CircularRequestTrackOptions(circular_track_slots=slots, circular_track_axis_index=0)
            ),
        )
    for error in (cli.value, typed.value):
        context = serialize_web_error(error, operation="generate", stage="render")["context"]
        assert (context["reason"], context["slotIndex"], context["slotTrack"]) == ("CANNOT_FIT", 2, "gc_content")
        assert context["slotWidthPx"] > context["outerPx"] - context["innerPx"]


@pytest.mark.parametrize("width", ["8", "500px"])
def test_a_wide_typed_row_after_the_failed_row_is_not_named(tmp_path: Path, width: str) -> None:
    # OV-2314, the reverse order: thirty Auto GC content rows fail at 'gc26' before the wide GC skew row under them
    # is placed. The innermost row may be wider than the band (it is clamped at the centre), so a wide row placed
    # after the failure is not its cause; the failure names 'gc26', without a width.
    args = _gx05_args("w=auto", tmp_path / "reverse")
    slots = [
        "features:features@lane_direction=inside",
        "ticks:ticks@side=inside,tick_label_layout=label_in_tick_out",
        *(f"gc{index}:dinucleotide_content@side=inside" for index in range(30)),
        f"wide:dinucleotide_skew@side=inside,w={width}",
    ]
    first = args.index("--circular_track_slot")
    last = len(args) - 1 - args[::-1].index("--circular_track_slot")
    args[first : last + 2] = [item for slot in slots for item in ("--circular_track_slot", slot)]
    from gbdraw.web_support.error_adapter import serialize_web_error

    with pytest.raises(ValidationError, match=r"Circular track slot 'gc26' cannot fit inside between") as error:
        circular_main(args)
    context = serialize_web_error(error.value, operation="generate", stage="render")["context"]
    assert (context["slotIndex"], context["slotTrack"]) == (28, "gc_content")
    assert "slotWidthPx" not in context


def test_cli_preset_stack_with_nothing_typed_draws_the_default_figure(tmp_path: Path) -> None:
    # GX-19: the Web sends this stack when "Use custom stack" is turned on and
    # nothing is typed. On MG1655 Middle it packed gc_content under the ticks
    # (0.759 R) instead of keeping the default 0.75 R.
    common = ["--gbk", str(Path(__file__).parent / "test_inputs" / "MG1655.gbk"), "--track_type", "middle", "-f", "svg"]
    circular_main([*common, "-o", str(tmp_path / "default")])
    circular_main(
        [
            *common,
            "--circular_track_slot",
            "features:features@lane_direction=split",
            "--circular_track_slot",
            "ticks:ticks@side=inside,tick_label_layout=label_in_tick_out",
            "--circular_track_slot",
            "gc_content:dinucleotide_content@side=inside",
            "--circular_track_slot",
            "gc_skew:dinucleotide_skew@side=inside",
            "--circular_track_axis_index",
            "0",
            "-o",
            str(tmp_path / "preset_stack"),
        ]
    )

    # A custom stack wraps each row in a slot group, so compare what is drawn:
    # every path and transform. Digests, as a diff of large SVGs is too slow to print.
    def drawn(name: str) -> str:
        text = (tmp_path / f"{name}.svg").read_text()
        values = sorted(re.findall(r' (?:d|transform)="([^"]*)"', text))
        return hashlib.sha256("\n".join(values).encode()).hexdigest()

    assert drawn("preset_stack") == drawn("default")


def _pinned_below_a_fixed_row(radius: float, **pinned_fields) -> CircularRadialLayout:
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 300.0
    return resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="above", renderer="dinucleotide_skew", side="inside", width=ScalarSpec(40.0, "px")),
            CircularTrackSlot(
                id="pinned",
                renderer="dinucleotide_content",
                side="inside",
                radius=ScalarSpec(radius, "factor"),
                **pinned_fields,
            ),
        ],
    )


def test_pinned_row_with_an_auto_width_compresses_centred_on_its_radius() -> None:
    # GX-17: the row above keeps its explicit 40 px; the pinned row gives way.
    layout = _pinned_below_a_fixed_row(0.8)

    by_id = {slot.id: slot for slot in layout.slots}
    pinned, above = by_id["pinned"], by_id["above"]
    assert pinned.anchor_radius_px == pytest.approx(240.0)
    assert pinned.packing_band_px.center_px == pytest.approx(240.0)
    assert pinned.compressed
    assert 10.0 <= pinned.resolved_width_px < pinned.requested_width_px
    assert above.resolved_width_px == pytest.approx(40.0)
    assert pinned.packing_band_px.outer_px <= above.packing_band_px.inner_px - 3.0 + 1e-6


def test_pinned_row_keeps_auto_minimum_and_an_explicit_width() -> None:
    # Below Auto's minimum width (10 px) the layout fails with CANNOT_FIT, and an
    # explicit width is never compressed.
    with pytest.raises(ValidationError) as error:
        _pinned_below_a_fixed_row(0.84)
    assert (error.value.diagnostic or {}).get("reason") == "CANNOT_FIT"
    with pytest.raises(ValidationError):
        _pinned_below_a_fixed_row(0.8, width=ScalarSpec(57.0, "px"))


def test_inside_row_pinned_beyond_the_axis_keeps_its_width() -> None:
    # Auto never places inside rows at or beyond the Axis, so such a pin keeps
    # its full width, as before GX-17.
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 300.0
    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", side="inside", radius=ScalarSpec(1.3, "factor")),
            CircularTrackSlot(id="features", renderer="features", params={"lane_direction": "inside"}),
        ],
        feature_dict={"a": _Feature(0)},
    )
    gc_skew = next(slot for slot in layout.slots if slot.id == "gc_skew")
    assert gc_skew.anchor_radius_px == pytest.approx(390.0)
    assert not gc_skew.compressed
    assert gc_skew.resolved_width_px == pytest.approx(gc_skew.requested_width_px)


def test_row_pinned_above_an_earlier_pinned_row_does_not_bound_the_rows_before_it() -> None:
    # gc_content is listed after at_skew but pinned above it (out of stack order).
    # It is no lower bound for the group of features and at_skew, which still
    # place around it as before GX-17.
    canvas_config, cfg = _small_radial_canvas()
    canvas_config.radius = 300.0
    layout = resolve_circular_radial_layout(
        total_length=1000,
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=[
            CircularTrackSlot(id="features", renderer="features", params={"lane_direction": "inside"}),
            CircularTrackSlot(id="at_skew", renderer="dinucleotide_skew", side="inside", radius=ScalarSpec(0.45, "factor")),
            CircularTrackSlot(
                id="gc_content",
                renderer="dinucleotide_content",
                side="inside",
                radius=ScalarSpec(0.8, "factor"),
                width=ScalarSpec(20.0, "px"),
            ),
        ],
        feature_dict={"a": _Feature(0)},
    )
    by_id = {slot.id: slot.packing_band_px for slot in layout.slots}
    assert by_id["at_skew"].center_px == pytest.approx(135.0)
    assert by_id["features"].inner_px > by_id["at_skew"].outer_px


def _drawn_layouts(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, args: list[str]) -> list[CircularRadialLayout]:
    """Draw a feature-less 7,269 bp record (with ``regions.tsv`` when the args name it) and return every radial
    layout the drawing resolved."""

    import gbdraw.diagrams.circular.assemble as assemble_module
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

    record = SeqRecord(Seq("ACGGTCAT" * 908 + "ACGGT"), id="r1", name="r1", description="r1")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "circular"
    SeqIO.write(record, tmp_path / "r1.gb", "genbank")
    (tmp_path / "regions.tsv").write_text(
        "set_id\tid\trecord\tstart\tend\twraps_origin\tmark\tlabel\n"
        "regions\tregion1\tr1\t7113\t310\ttrue\tline\t\n"
        "regions\tregion2\tr1\t6777\t95\ttrue\tline\t\n"
        "regions\tregion3\tr1\t4909\t4912\tfalse\tline\tc\n",
        encoding="utf-8",
    )
    layouts: list[CircularRadialLayout] = []
    resolve = assemble_module.resolve_circular_radial_layout

    def capture(*capture_args, **kwargs):
        layout = resolve(*capture_args, **kwargs)
        layouts.append(layout)
        return layout

    monkeypatch.setattr(assemble_module, "resolve_circular_radial_layout", capture)
    circular_main(
        [
            "--gbk",
            str(tmp_path / "r1.gb"),
            "--labels",
            "none",
            "--no-gc",
            "--no-skew",
            "--hide_definition",
            *args,
            "-f",
            "svg",
            "-o",
            str(tmp_path / "figure"),
        ]
    )
    assert (tmp_path / "figure.svg").is_file()
    return layouts


@pytest.mark.parametrize(
    ("slots", "axis_index"),
    [
        # A ticks row between the features and the axis, outside it: its labels face the axis (OV-4105).
        (("features:features", "ticks:ticks"), "2"),
        # The same row inside the axis, before the features: its labels face the axis too.
        (("ticks:ticks", "features:features"), "0"),
    ],
)
def test_tick_labels_that_face_the_axis_keep_off_its_line(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, slots: tuple[str, ...], axis_index: str
) -> None:
    slot_args = [arg for spec in slots for arg in ("--circular_track_slot", spec)]
    layouts = _drawn_layouts(tmp_path, monkeypatch, [*slot_args, "--circular_track_axis_index", axis_index])

    layout = layouts[-1]
    axis_paint = layout.axis.paint_band_px
    ticks = next(slot for slot in layout.slots if slot.id == "ticks")
    reserved = ticks.reserved_band_px
    assert reserved is not None
    clearance = (
        reserved.inner_px - axis_paint.outer_px if ticks.side == "outside" else axis_paint.inner_px - reserved.outer_px
    )
    # The labels keep the axis gap the ticks keep from the axis line.
    assert clearance > 1.0


def test_an_annotation_row_reserves_at_least_the_band_it_draws(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # OV-4107: the region marks stay inside their band, so the labels' reach past it was negative and the row
    # reserved less than it draws; the ticks row was packed onto its outer lane.
    layouts = _drawn_layouts(
        tmp_path,
        monkeypatch,
        [
            "--annotation_table",
            str(tmp_path / "regions.tsv"),
            "--circular_track_slot",
            "features:features",
            "--circular_track_slot",
            "ticks:ticks",
            "--circular_track_slot",
            "regions:annotations@set_id=regions",
            "--circular_track_axis_index",
            "3",
        ],
    )

    layout = layouts[-1]
    regions = next(slot for slot in layout.slots if slot.id == "regions")
    assert regions.draw_band_px is not None and regions.reserved_band_px is not None
    assert regions.reserved_band_px.inner_px <= regions.draw_band_px.inner_px + 1e-6
    assert regions.reserved_band_px.outer_px >= regions.draw_band_px.outer_px - 1e-6
    for slot in layout.slots:
        if slot.id != "regions" and slot.reserved_band_px is not None:
            assert (
                slot.reserved_band_px.inner_px >= regions.draw_band_px.outer_px - 1e-6
                or slot.reserved_band_px.outer_px <= regions.draw_band_px.inner_px + 1e-6
            ), slot.id


@pytest.mark.parametrize("radius", ["430px", "440px"])
def test_ticks_below_a_pinned_row_keep_their_place_when_the_axis_gap_leaves_no_room(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, radius: str
) -> None:
    # A features row pinned just above an outside ticks row leaves no room for the tick labels to keep the axis
    # gap as well: the pin wins, and the ticks are drawn where they were before that rule (no refusal).
    layouts = _drawn_layouts(
        tmp_path,
        monkeypatch,
        [
            "--circular_track_slot",
            f"features:features@r={radius}",
            "--circular_track_slot",
            "ticks:ticks",
            "--circular_track_axis_index",
            "2",
        ],
    )

    ticks = next(slot for slot in layouts[-1].slots if slot.id == "ticks")
    assert ticks.packing_band_px is not None
    assert ticks.packing_band_px.inner_px == pytest.approx(393.9, abs=0.1)
    assert ticks.packing_band_px.outer_px == pytest.approx(401.7, abs=0.1)


@pytest.mark.parametrize("seed", [15, 98, 101, 105, 121])
def test_generated_figures_draw_their_tick_labels_clear_of_everything(seed: int) -> None:
    # Generated figures (``tests.utils.svg_figure_configs``) whose tick labels were drawn over the axis line or over
    # an annotation row's band: the tick-label sub-area of the figure invariants reads the drawn figure.
    from tests.test_figure_invariants import _sub_area_violations
    from tests.utils.svg_figure import read_figure
    from tests.utils.svg_figure_configs import circular_figure_config, render_figure

    outcome = render_figure(circular_figure_config(seed))
    assert outcome.svg is not None, outcome.refusal_code
    assert _sub_area_violations("tick labels", read_figure(outcome.svg)) == ()
