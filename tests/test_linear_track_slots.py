from __future__ import annotations

import re
from pathlib import Path
from types import SimpleNamespace
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from svgwrite import Drawing

import gbdraw.api.request_render as request_render_module
from gbdraw.api.input_summary import InputSummary
import gbdraw.linear as linear_cli_module
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.diagram import assemble_linear_diagram_from_records
from gbdraw.canvas import LinearCanvasConfigurator
from gbdraw.config.models import GbdrawConfig, LinearRenderProfile
from gbdraw.config.toml import load_config_toml
from gbdraw.exceptions import ValidationError
from gbdraw.io.colors import load_default_colors
from gbdraw.diagrams.linear.track_slots import LinearTrackLayout, resolve_linear_track_layout
from gbdraw.tracks import (
    LinearTrackSlot,
    LinearTrackSlotParseError,
    default_linear_track_slots,
    linear_track_slots_from_order,
    normalize_linear_track_slots,
    normalize_linear_track_slots_with_axis,
    parse_linear_track_slot,
    parse_linear_track_slots,
)
from gbdraw.api.assembly_inputs import LinearAssemblyInputs


def _record(record_id: str = "rec1") -> SeqRecord:
    record = SeqRecord(Seq("ATGCGC" * 200), id=record_id, description=record_id)
    record.features = [
        SeqFeature(FeatureLocation(10, 120, strand=1), type="CDS"),
        SeqFeature(FeatureLocation(180, 260, strand=-1), type="tRNA"),
    ]
    return record


def _depth_table(reference: str = "rec1") -> pd.DataFrame:
    return pd.DataFrame(
        {
            "reference_name": [reference, reference, reference, reference],
            "position": [1, 2, 10, 30],
            "depth": [10, 20, 40, 80],
        }
    )


def _resolve_layout(slot_specs: list[str]) -> tuple[LinearTrackLayout, LinearCanvasConfigurator]:
    config_dict = load_config_toml("gbdraw.data", "config.toml")
    cfg = GbdrawConfig.from_dict(config_dict)
    canvas_config = LinearCanvasConfigurator(
        num_of_entries=1,
        longest_genome=1200,
        profile=LinearRenderProfile(cfg),
        legend="none",
    )
    slots = normalize_linear_track_slots_with_axis(parse_linear_track_slots(slot_specs), None)
    return (
        resolve_linear_track_layout(
            slots,
            canvas_config=canvas_config,
            cfg=cfg,
        ),
        canvas_config,
    )


def _layout_track(layout: LinearTrackLayout, track_id: str):
    track = next((slot for slot in layout.slots if slot.id == track_id), None)
    assert track is not None
    return track


def _extract_group_y(svg_text: str, group_id: str) -> float:
    root = ET.fromstring(svg_text)
    group = next(
        (
            element
            for element in root.iter()
            if element.tag.rsplit("}", 1)[-1] == "g"
            and (
                element.attrib.get("data-gbdraw-record-id") == group_id
                or element.attrib.get("data-gbdraw-slot-id") == group_id
                or element.attrib.get("id") == group_id
            )
        ),
        None,
    )
    assert group is not None
    translations = re.findall(
        r"translate\(\s*([-+0-9.eE]+)[,\s]+([-+0-9.eE]+)\s*\)",
        group.attrib.get("transform", ""),
    )
    assert translations
    return sum(float(y_value) for _x_value, y_value in translations)


def _extract_axis_baseline_y(svg_text: str, group_id: str) -> float:
    root = ET.fromstring(svg_text)
    slot_group = next(
        element
        for element in root.iter()
        if element.tag.rsplit("}", 1)[-1] == "g"
        and (
            element.attrib.get("data-gbdraw-slot-id") == group_id
            or element.attrib.get("id") == group_id
        )
    )
    axis_group = next(
        (
            element
            for element in slot_group.iter()
            if element.tag.rsplit("}", 1)[-1] == "g"
            and element is not slot_group
            and element.attrib.get("id", "").endswith("_axis")
        ),
        slot_group,
    )
    for line in axis_group.iter():
        if line.tag.rsplit("}", 1)[-1] != "line":
            continue
        attrs = line.attrib
        if "y1" in attrs and attrs.get("y2") == attrs["y1"]:
            return float(attrs["y1"])
    raise AssertionError(f"axis baseline line not found for {group_id}")


def _extract_group_fragment(svg_text: str, group_id: str) -> str:
    root = ET.fromstring(svg_text)
    group = next(
        element
        for element in root.iter()
        if element.tag.rsplit("}", 1)[-1] == "g"
        and (
            element.attrib.get("data-gbdraw-slot-id") == group_id
            or element.attrib.get("id") == group_id
        )
    )
    return ET.tostring(group, encoding="unicode")


def _resolved_slot_geometry(canvas, slot_id: str) -> dict[str, object]:
    slots = canvas._gbdraw_track_slot_geometry["records"][0]["slots"]
    return next(slot for slot in slots if slot["slotId"] == slot_id)


def _adjacent_band_gap(
    inner: dict[str, object],
    outer: dict[str, object],
    band_key: str,
) -> float:
    inner_band = inner[band_key]
    outer_band = outer[band_key]
    assert isinstance(inner_band, dict)
    assert isinstance(outer_band, dict)
    return float(outer_band["topPx"]) - float(inner_band["bottomPx"])


def test_parse_linear_track_slot_with_layout_fields() -> None:
    slot = parse_linear_track_slot("depth_1:depth@track_index=0,h=35px,spacing=8,z=2,side=below")

    assert slot.id == "depth_1"
    assert slot.renderer == "depth"
    assert slot.side == "below"
    assert slot.height is not None
    assert slot.height.resolve(1.0) == pytest.approx(35.0)
    assert slot.spacing is not None
    assert slot.spacing.resolve(1.0) == pytest.approx(8.0)
    assert slot.z == 2
    assert slot.params["track_index"] == 0


@pytest.mark.parametrize("track_index", [True, 1.9, -0.2, "1.9", "not-an-integer"])
def test_normalize_linear_depth_track_index_rejects_non_integer_identity(
    track_index: object,
) -> None:
    with pytest.raises(ValueError, match="invalid track_index"):
        normalize_linear_track_slots(
            [
                LinearTrackSlot(
                    id="depth",
                    renderer="depth",
                    params={"track_index": track_index},
                )
            ]
        )


@pytest.mark.parametrize("track_index", [2, "2", np.int64(2)])
def test_normalize_linear_depth_track_index_accepts_integer_identity(
    track_index: object,
) -> None:
    normalized = normalize_linear_track_slots(
        [
            LinearTrackSlot(
                id="depth",
                renderer="depth",
                params={"track_index": track_index},
            )
        ]
    )

    assert normalized[0].params["track_index"] == 2
    assert isinstance(normalized[0].params["track_index"], int)


def test_linear_resolved_track_retains_spacing_after_px() -> None:
    layout, _canvas_config = _resolve_layout(
        [
            "features:features@side=overlay",
            "depth_1:depth@track_index=0,h=10px,spacing=8px",
        ]
    )

    depth_track = _layout_track(layout, "depth_1")

    assert depth_track.height == pytest.approx(10.0)
    assert depth_track.spacing_after_px == pytest.approx(8.0)


def test_linear_track_spacing_falls_back_to_zero() -> None:
    config_dict = load_config_toml("gbdraw.data", "config.toml")
    linear_config = config_dict["canvas"]["linear"]
    linear_config.pop("track_spacing")

    cfg = GbdrawConfig.from_dict(config_dict)

    assert cfg.canvas.linear.track_spacing == pytest.approx(0.0)


def test_linear_track_slot_geometry_metadata_keeps_duplicate_record_instances() -> None:
    canvas = assemble_linear_diagram_from_records(
        [_record("duplicate"), _record("duplicate")],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            legend="none",
            linear_track_slots=[
                "features:features@side=overlay",
                "gc_content:dinucleotide_content@h=20px,spacing=8px",
            ],
            linear_track_axis_index=0,
        ),
    )

    geometry = getattr(canvas, "_gbdraw_track_slot_geometry", None)

    assert geometry["schema"] == 2
    assert geometry["mode"] == "linear"
    assert geometry["source"] == "resolved"
    assert [record["recordIndex"] for record in geometry["records"]] == [0, 1]
    assert [record["recordId"] for record in geometry["records"]] == ["duplicate", "duplicate"]
    gc_slots = [
        next(slot for slot in record["slots"] if slot["slotId"] == "gc_content")
        for record in geometry["records"]
    ]
    assert [slot["slotIndex"] for slot in gc_slots] == [1, 1]
    assert [slot["spacingAfterPx"] for slot in gc_slots] == [pytest.approx(8.0), pytest.approx(8.0)]
    assert all(slot["dataAvailable"] for slot in gc_slots)
    assert all(slot["paintBand"] is not None for slot in gc_slots)
    assert all(slot["reserveBand"] is not None for slot in gc_slots)
    assert all(record["recordBodyBand"] is not None for record in geometry["records"])
    assert all(record["comparisonExclusionBand"] is not None for record in geometry["records"])
    assert all(record["canvasBand"] is not None for record in geometry["records"])


def test_linear_record_plans_expand_only_records_with_extra_feature_lanes() -> None:
    shallow = _record("shallow")
    deep = _record("deep")
    shallow.features = [
        SeqFeature(FeatureLocation(100, 400, strand=-1), type="CDS"),
    ]
    deep.features = [
        SeqFeature(FeatureLocation(100, 400, strand=-1), type="CDS")
        for _ in range(3)
    ]
    canvas = assemble_linear_diagram_from_records(
        [shallow, deep],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(
                None,
                {
                    "labels.linear.scope": "none",
                    "canvas.show_gc": False,
                    "canvas.show_skew": False,
                    "canvas.strandedness": True,
                    "canvas.resolve_overlaps": True,
                },
            ),
            legend="none",
            depth_track_tables=[[_depth_table("shallow")], [_depth_table("deep")]],
            linear_track_slots=[
                "features:features@side=overlay",
                "depth:depth@track_index=0,side=below,h=10px",
            ],
        ),
    )
    records = canvas._gbdraw_track_slot_geometry["records"]
    features = [
        next(slot for slot in record["slots"] if slot["slotId"] == "features")
        for record in records
    ]
    depth = [
        next(slot for slot in record["slots"] if slot["slotId"] == "depth")
        for record in records
    ]

    assert features[1]["reserveBand"]["bottomPx"] > features[0]["reserveBand"]["bottomPx"]
    assert depth[1]["resolvedOriginPx"] > depth[0]["resolvedOriginPx"]


@pytest.mark.linear
@pytest.mark.parametrize("record_count", [1, 2])
def test_default_slots_draw_the_same_svg_as_the_same_explicit_stack(record_count: int) -> None:
    """A Linear figure without a stack tags its slot groups as the same stack written out does (OV-3012).

    The Web keeps the Result when Use custom stack is turned on, and the next Generate sends the stack, so the
    two must draw the same SVG, slot ids and group ids included.
    """

    cfg = apply_config_overrides(None, {"labels.linear.scope": "none"})
    records = [_record(f"rec{index + 1}") for index in range(record_count)]
    depth = [[_depth_table(record.id)] for record in records]

    def draw(slots: list[str] | None) -> str:
        return assemble_linear_diagram_from_records(
            records,
            LinearAssemblyInputs(cfg=cfg, legend="none", depth_track_tables=depth, linear_track_slots=slots),
        ).tostring()

    default_svg = draw(None)
    explicit_svg = draw(
        [
            "features:features@side=overlay",
            "depth:depth@side=below,track_index=0",
            "gc_content:dinucleotide_content@side=below,nt=GC",
            "gc_skew:dinucleotide_skew@side=below,nt=GC",
        ]
    )

    tagged = {
        element.attrib["data-gbdraw-slot-id"]: element.attrib["data-gbdraw-slot-renderer"]
        for element in ET.fromstring(default_svg).iter()
        if "data-gbdraw-slot-id" in element.attrib
    }
    assert tagged == {
        "features": "features",
        "depth": "depth",
        "gc_content": "dinucleotide_content",
        "gc_skew": "dinucleotide_skew",
    }
    assert default_svg == explicit_svg


@pytest.mark.linear
def test_default_middle_slots_match_explicit_geometry_and_shared_spacing() -> None:
    overrides = {
        "canvas.show_gc": True,
        "canvas.show_skew": True,
        "labels.linear.scope": "none",
        "canvas.strandedness": True,
    }
    cfg = apply_config_overrides(None, overrides)
    default_canvas = assemble_linear_diagram_from_records(
        [_record()],
        LinearAssemblyInputs(
            cfg=cfg,
            legend="none",
        ),
    )
    explicit_canvas = assemble_linear_diagram_from_records(
        [_record()],
        LinearAssemblyInputs(
            cfg=cfg,
            legend="none",
            linear_track_slots=[
                "features:features@side=overlay",
                "gc_content:dinucleotide_content@side=below,nt=GC",
                "gc_skew:dinucleotide_skew@side=below,nt=GC",
            ],
        ),
    )
    default_features = _resolved_slot_geometry(default_canvas, "features")
    default_gc = _resolved_slot_geometry(default_canvas, "gc_content")
    default_skew = _resolved_slot_geometry(default_canvas, "gc_skew")
    explicit_features = _resolved_slot_geometry(explicit_canvas, "features")
    explicit_gc = _resolved_slot_geometry(explicit_canvas, "gc_content")
    explicit_skew = _resolved_slot_geometry(explicit_canvas, "gc_skew")

    assert default_features["reserveBand"] == pytest.approx(
        explicit_features["reserveBand"]
    )
    assert default_gc["resolvedOriginPx"] == pytest.approx(
        explicit_gc["resolvedOriginPx"]
    )
    assert default_gc["paintBand"] == pytest.approx(explicit_gc["paintBand"])
    assert default_gc["reserveBand"] == pytest.approx(explicit_gc["reserveBand"])
    assert default_skew["resolvedOriginPx"] == pytest.approx(
        explicit_skew["resolvedOriginPx"]
    )
    assert default_skew["paintBand"] == pytest.approx(explicit_skew["paintBand"])
    assert default_skew["reserveBand"] == pytest.approx(explicit_skew["reserveBand"])
    assert cfg.canvas.linear.track_spacing == pytest.approx(0.0)
    for band_key in ("paintBand", "reserveBand"):
        assert _adjacent_band_gap(
            default_features,
            default_gc,
            band_key,
        ) == pytest.approx(cfg.canvas.linear.track_spacing)
        assert _adjacent_band_gap(
            default_gc,
            default_skew,
            band_key,
        ) == pytest.approx(cfg.canvas.linear.track_spacing)


def test_parse_linear_track_slot_aliases() -> None:
    content = parse_linear_track_slot("gc_content:gc_content@nt=at")
    skew = parse_linear_track_slot("gc_skew:skew@dinucleotide=gc")

    assert content.renderer == "dinucleotide_content"
    assert content.params["nt"] == "AT"
    assert skew.renderer == "dinucleotide_skew"
    assert skew.params["nt"] == "GC"


def test_parse_linear_track_slot_canonicalizes_skew_color_aliases() -> None:
    alias = parse_linear_track_slot(
        "at_skew:dinucleotide_skew@nt=AT,high_color=tomato,low_color=#2a9d8f"
    )
    canonical = parse_linear_track_slot(
        "at_skew:dinucleotide_skew@nt=AT,positive_color=#e76f51,high_color=tomato"
    )

    assert alias.params["positive_color"] == "tomato"
    assert alias.params["negative_color"] == "#2a9d8f"
    assert "high_color" not in alias.params
    assert "low_color" not in alias.params
    assert canonical.params["positive_color"] == "#e76f51"


def test_linear_track_slots_reject_invalid_inputs() -> None:
    with pytest.raises(LinearTrackSlotParseError, match="duplicate"):
        parse_linear_track_slots(["a:features", "a:gc_content"])

    with pytest.raises(LinearTrackSlotParseError, match="unknown"):
        parse_linear_track_slot("bad:not_a_renderer")

    with pytest.raises(LinearTrackSlotParseError, match="generic layout field"):
        parse_linear_track_slots(
            [
                LinearTrackSlot(
                    id="bad",
                    renderer="depth",
                    params={"height": "20px"},
                )
            ]
        )

    with pytest.raises(ValueError, match="overlay"):
        normalize_linear_track_slots_with_axis(
            [LinearTrackSlot(id="bad", renderer="gc_content", side="overlay")],
            None,
        )


def test_normalize_linear_track_slots_with_axis_derives_sides() -> None:
    slots = parse_linear_track_slots(
        [
            "gc_skew:gc_skew@h=28px",
            "features:features",
            "gc_content:gc_content@h=30px",
        ]
    )

    normalized = normalize_linear_track_slots_with_axis(slots, 2)

    assert [slot.side for slot in normalized] == ["above", "above", "below"]
    assert [slot.id for slot in normalized] == ["gc_skew", "features", "gc_content"]


def test_normalize_linear_track_slots_with_axis_rejects_explicit_side_conflicts() -> None:
    slots = parse_linear_track_slots(
        [
            "gc_skew:gc_skew@side=below",
            "features:features",
            "gc_content:gc_content",
        ]
    )

    with pytest.raises(ValueError, match="conflicts with --linear_track_axis_index"):
        normalize_linear_track_slots_with_axis(slots, 1)


def test_normalize_linear_track_slots_with_axis_ignores_disabled_side_conflict() -> None:
    slots = [
        LinearTrackSlot(
            id="disabled_depth",
            renderer="depth",
            enabled=False,
            side="below",
            params={"track_index": 0},
        ),
        LinearTrackSlot(id="features", renderer="features", side="overlay"),
    ]

    normalized = normalize_linear_track_slots_with_axis(slots, 1)

    assert [slot.id for slot in normalized] == ["features"]
    assert normalized[0].side == "overlay"


def test_normalize_linear_track_slots_with_axis_does_not_normalize_disabled_side() -> None:
    slots = [
        LinearTrackSlot(
            id="disabled_circular_draft",
            renderer="depth",
            enabled=False,
            side="inside",
            params={"track_index": 0},
        ),
        LinearTrackSlot(id="features", renderer="features", side="overlay"),
    ]

    normalized = normalize_linear_track_slots_with_axis(slots, 1)

    assert [slot.id for slot in normalized] == ["features"]


def test_normalize_linear_track_slots_with_axis_keeps_exact_depth_conflict() -> None:
    slots = parse_linear_track_slots(
        [
            "spacer:spacer@side=above",
            "depth_3:depth@side=above,track_index=0",
        ]
    )

    with pytest.raises(
        ValueError,
        match=(
            r"linear track slot 'depth_3' at index 1 has side='above'.*"
            r"--linear_track_axis_index 1.*axis-derived side is 'below'"
        ),
    ):
        normalize_linear_track_slots_with_axis(slots, 1)


def test_normalize_linear_track_slots_with_axis_allows_feature_overlay_at_axis() -> None:
    slots = parse_linear_track_slots(
        [
            "gc_skew:gc_skew",
            "features:features@side=overlay",
            "gc_content:gc_content",
        ]
    )

    normalized = normalize_linear_track_slots_with_axis(slots, 1)

    assert [slot.side for slot in normalized] == ["above", "overlay", "below"]


def test_normalize_linear_track_slots_with_axis_rejects_overlay_off_axis() -> None:
    slots = parse_linear_track_slots(
        [
            "features:features@side=overlay",
            "gc_content:gc_content",
        ]
    )

    with pytest.raises(ValueError, match="conflicts with --linear_track_axis_index"):
        normalize_linear_track_slots_with_axis(slots, 1)


def test_default_and_order_linear_track_slots() -> None:
    defaults = default_linear_track_slots(
        show_depth=True,
        depth_track_count=2,
        show_gc=True,
        show_skew=False,
        track_layout="middle",
    )
    assert [slot.id for slot in defaults] == ["features", "depth_1", "depth_2", "gc_content"]
    assert defaults[0].side == "overlay"
    assert defaults[1].params["track_index"] == 0
    assert defaults[2].params["track_index"] == 1

    ordered = linear_track_slots_from_order(
        "gc_skew,features,gc_content",
        show_gc=True,
        show_skew=True,
        track_layout="above",
    )
    assert [slot.id for slot in ordered] == ["gc_skew", "features", "gc_content"]
    assert ordered[1].side == "above"


def test_resolve_linear_track_layout_clears_depth_above_axis_when_features_are_below() -> None:
    layout, canvas_config = _resolve_layout(
        [
            "depth:depth@side=above",
            "features:features@side=below",
        ]
    )
    depth = _layout_track(layout, "depth")

    assert depth.y_offset + depth.height < 0
    assert 0.0 - (depth.y_offset + depth.height) == pytest.approx(canvas_config.vertical_padding)


def test_resolve_linear_track_layout_clears_depth_below_axis_when_features_are_above() -> None:
    layout, canvas_config = _resolve_layout(
        [
            "features:features@side=above",
            "depth:depth@side=below",
        ]
    )
    depth = _layout_track(layout, "depth")

    assert depth.y_offset > 0
    assert depth.y_offset == pytest.approx(canvas_config.vertical_padding)


def test_resolve_linear_spacer_reserves_height_and_spacing_without_painting() -> None:
    layout, canvas_config = _resolve_layout(
        [
            "space:spacer@side=below,h=20px,spacing=7px",
            "depth:depth@side=below,h=10px",
        ]
    )
    spacer = _layout_track(layout, "space")
    depth = _layout_track(layout, "depth")

    assert spacer.renderer == "spacer"
    assert spacer.height == pytest.approx(20.0)
    assert spacer.spacing_after_px == pytest.approx(7.0)
    assert spacer.y_offset == pytest.approx(canvas_config.vertical_padding)
    assert depth.y_offset == pytest.approx(
        canvas_config.vertical_padding + 20.0 + 7.0
    )


def test_resolve_linear_track_layout_does_not_clear_depth_after_same_side_features() -> None:
    layout, _canvas_config = _resolve_layout(
        [
            "features:features@side=below",
            "depth:depth@side=below",
        ]
    )
    features = _layout_track(layout, "features")
    depth = _layout_track(layout, "depth")

    assert features.y_offset == pytest.approx(0.0)
    assert depth.y_offset == pytest.approx(0.0)


def _axis_features_slot_geometry(features_spec: str) -> dict[str, object]:
    canvas = assemble_linear_diagram_from_records(
        [_record("r1")],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            legend="none",
            linear_track_slots=[features_spec, "gc_content:dinucleotide_content"],
            linear_track_axis_index=0,
        ),
    )
    return _resolved_slot_geometry(canvas, "features")


def _band_height(band: object) -> float:
    assert isinstance(band, dict)
    return float(band["bottomPx"]) - float(band["topPx"])


def test_features_on_the_axis_reserve_at_least_their_typed_height() -> None:
    """A features slot on the Axis (side overlay) reserves max(measured, h), centred on its lanes, as below or above
    the Axis does (OV-4268); a blank h keeps the measured band, and the features are drawn where they were."""

    blank = _axis_features_slot_geometry("features:features@side=overlay")
    typed = _axis_features_slot_geometry("features:features@side=overlay,h=80px")
    measured = _band_height(blank["reserveBand"])
    assert measured < 80.0
    assert blank["heightPx"] == pytest.approx(0.0)
    assert _band_height(blank["reserveBand"]) == pytest.approx(_band_height(blank["paintBand"]))

    assert typed["heightPx"] == pytest.approx(80.0)
    assert _band_height(typed["reserveBand"]) == pytest.approx(80.0)
    assert typed["paintBand"] == blank["paintBand"]
    paint, reserve = typed["paintBand"], typed["reserveBand"]
    assert isinstance(paint, dict) and isinstance(reserve, dict)
    assert float(reserve["topPx"]) + float(reserve["bottomPx"]) == pytest.approx(
        float(paint["topPx"]) + float(paint["bottomPx"])
    )


def test_resolve_linear_track_layout_keeps_features_on_the_axis_at_the_axis() -> None:
    layout, _canvas_config = _resolve_layout(["features:features@side=overlay,h=80px"])
    features = _layout_track(layout, "features")

    assert features.height == pytest.approx(80.0)
    assert (features.y_offset, features.top_extent, features.bottom_extent) == pytest.approx((0.0, 0.0, 0.0))


def test_resolve_linear_track_layout_keeps_stack_extents_with_a_track_on_the_axis() -> None:
    """A track on the Axis leaves the extents of the stacks above and below the Axis as they are."""

    layout, _canvas_config = _resolve_layout(
        [
            "gc_skew:gc_skew@side=above,h=28px",
            "features:features@side=overlay,h=80px",
            "gc_content:gc_content@side=below,h=30px",
        ]
    )

    assert (
        layout.top_extent,
        layout.bottom_extent,
        layout.plot_tracks_height,
        layout.plot_tracks_visual_bottom,
    ) == pytest.approx((36.0, 38.0, 38.0, 38.0))


def test_resolve_linear_track_layout_clears_numeric_track_below_axis() -> None:
    layout, canvas_config = _resolve_layout(["gc_skew:gc_skew@side=below,h=20px"])
    gc_skew = _layout_track(layout, "gc_skew")

    assert gc_skew.y_offset - gc_skew.top_extent == pytest.approx(canvas_config.vertical_padding)


def test_assemble_linear_custom_slots_places_tracks_above_and_below_axis() -> None:
    svg = assemble_linear_diagram_from_records(
        [_record()],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(
                None,
                {"canvas.show_gc": True, "canvas.show_skew": True},
            ),
            legend="none",
            linear_track_slots=[
                "gc_skew:gc_skew@side=above,h=28px",
                "features:features@side=overlay",
                "gc_content:gc_content@side=below,h=30px",
            ],
        ),
    ).tostring()

    axis_y = _extract_group_y(svg, "rec1")
    skew_y = _extract_group_y(svg, "gc_skew")
    content_y = _extract_group_y(svg, "gc_content")

    assert skew_y < axis_y
    assert content_y > axis_y


def test_assemble_linear_dinucleotide_skew_slot_uses_custom_colors_and_legend() -> None:
    default_colors = load_default_colors("", palette="default")
    record = _record()
    # Two halves of different GC and AT skew, so both skew tracks draw (a flat track draws no Legend row).
    record.seq = Seq("ATGCGC" * 100 + "AAAGGC" * 100)
    svg = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(
                None,
                {"canvas.show_gc": True, "canvas.show_skew": True},
            ),
            legend="right",
            default_colors=default_colors,
            linear_track_slots=[
                "features:features@side=overlay",
                "gc_skew:dinucleotide_skew@nt=GC,h=20px",
                "at_skew:dinucleotide_skew@nt=AT,h=20px,positive_color=tomato,negative_color=#2a9d8f,legend_label=AT skew",
            ],
        ),
    ).tostring()
    at_skew = _extract_group_fragment(svg, "at_skew")
    gc_skew = _extract_group_fragment(svg, "gc_skew")
    default_skew_high = default_colors.loc[default_colors["feature_type"] == "skew_high", "color"].iloc[0]
    default_skew_low = default_colors.loc[default_colors["feature_type"] == "skew_low", "color"].iloc[0]

    assert 'fill="#FF6347"' in at_skew
    assert 'fill="#2a9d8f"' in at_skew
    assert f'fill="{default_skew_high}"' in gc_skew
    assert f'fill="{default_skew_low}"' in gc_skew
    assert "AT skew (+)" in svg
    assert "AT skew (-)" in svg
    assert svg.count('fill="#FF6347"') >= 2
    assert svg.count('fill="#2a9d8f"') >= 2


def test_assemble_linear_dinucleotide_skew_slot_rejects_invalid_custom_color() -> None:
    with pytest.raises(ValidationError, match="Unknown color name"):
        assemble_linear_diagram_from_records(
            [_record()],
            LinearAssemblyInputs(
                cfg=apply_config_overrides(
                    None,
                    {"canvas.show_gc": True, "canvas.show_skew": True},
                ),
                legend="none",
                linear_track_slots=[
                    "features:features@side=overlay",
                    "at_skew:dinucleotide_skew@nt=AT,positive_color=not-a-color",
                ],
            ),
        )


def test_assemble_linear_custom_depth_above_axis_keeps_depth_axis_clear() -> None:
    svg = assemble_linear_diagram_from_records(
        [_record()],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            legend="none",
            depth_table=_depth_table("rec1"),
            linear_track_slots=[
                "depth:depth@side=above,h=10px",
                "features:features@side=below",
            ],
        ),
    ).tostring()
    cfg = GbdrawConfig.from_dict(load_config_toml("gbdraw.data", "config.toml"))

    genome_axis_y = _extract_group_y(svg, "rec1")
    depth_group_y = _extract_group_y(svg, "depth")
    depth_axis_y = depth_group_y + _extract_axis_baseline_y(svg, "depth")

    assert depth_axis_y < genome_axis_y
    assert genome_axis_y - depth_axis_y == pytest.approx(cfg.canvas.linear.vertical_padding)


def test_linear_cli_forwards_track_slots_to_api(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    captured: dict[str, object] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda *args, **kwargs: [_record()])
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)

    def fake_render_request(request, **_kwargs):
        resolved = request_render_module.resolve_request(request)
        captured["canonical_request"] = resolved
        return SimpleNamespace(
            drawing=Drawing(filename=str(tmp_path / "dummy.svg")),
            interactive_context=None,
            linear_metadata=None,
            records=tuple(item.source.record for item in resolved.records),
            annotation_warnings=(),
            feature_identity_notices=(),
            input_summary=InputSummary(()),
            losat_cache_entries=(),
            losat_derived_cache_entries=(),
            protein_identity_manifest=None,
            request=resolved,
        )

    monkeypatch.setattr(linear_cli_module, "render_request", fake_render_request)

    linear_cli_module.linear_main(
        [
            "--gbk",
            "dummy.gb",
            "--gc",
            "--skew",
            "--linear_track_axis_index",
            "1",
            "--linear_track_slot",
            "gc_skew:gc_skew@h=28px",
            "--linear_track_slot",
            "features:features",
            "--linear_track_slot",
            "gc_content:gc_content@h=30px",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    tracks = captured["canonical_request"].options.tracks
    assert tracks is not None
    slots = tracks.linear_track_slots
    assert slots is not None
    assert [slot.id for slot in slots] == ["gc_skew", "features", "gc_content"]
    assert tracks.linear_track_axis_index == 1
