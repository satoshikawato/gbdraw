from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from collections.abc import Callable
from functools import cache
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from Bio import SeqIO
from svgwrite import Drawing

import gbdraw.circular as circular_cli_module
import gbdraw.api.request_render as request_render_module
from gbdraw.api.diagram import assemble_circular_diagram_from_record
from gbdraw.config.models import GbdrawConfig
from gbdraw.config.modify import modify_config_dict
from gbdraw.config.toml import load_config_toml
from gbdraw.exceptions import ValidationError
from gbdraw.io.colors import load_default_colors
from gbdraw.svg.circular_ticks import get_circular_tick_path_ratio_bounds
from gbdraw.tracks import (
    CircularTrackSlot,
    CircularTrackSlotParseError,
    ScalarSpec,
    default_circular_track_slots,
    normalize_circular_track_slots,
    normalize_circular_track_slots_with_axis,
    parse_circular_track_slot,
    parse_circular_track_slots,
)
from tests.utils.svg_compare import assert_nested_approx
from tests.utils.circular_drawer_fakes import (
    patch_series_groups,
    make_numeric_slot_capture,
    make_numeric_slot_geometry_capture,
)
from gbdraw.api.assembly_inputs import CircularAssemblyInputs


SELECTED_FEATURES = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]


def _load_record():
    input_path = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    return SeqIO.read(str(input_path), "genbank")


# An explicit centre reserve that leaves the EDL933 inside rows less room than their preset widths need.
EDL933_CENTER_RESERVED_RADIUS = 200.0


def _load_edl933_record():
    input_path = Path(__file__).parent / "test_inputs" / "EDL933.gbk"
    return SeqIO.read(str(input_path), "genbank")


def _load_mjenmv_record():
    input_path = Path(__file__).parent.parent / "examples" / "MjeNMV.gb"
    return SeqIO.read(str(input_path), "genbank")


def _base_config(*, track_type: str = "middle"):
    return modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": track_type,
        },
    )


def _depth_table(record_id: str) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "reference_name": [record_id, record_id, record_id, record_id],
            "position": [1, 2, 50, 100],
            "depth": [10, 20, 40, 80],
        }
    )


def _normalize_svg_auto_ids(svg_text: str) -> str:
    return re.sub(r"id\d+", "id_auto", svg_text)


def test_circular_track_slot_geometry_metadata_preserves_factor_width_and_gaps() -> None:
    record = _load_record()
    canvas = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(_base_config(track_type="tuckin")),
            default_colors=load_default_colors("", palette="default"),
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=[
                "features:features",
                "gc_content:dinucleotide_content@w=0.15,r=0.75,inner_gap_px=4,outer_gap_px=6",
            ],
            circular_track_axis_index=1,
        ),
    )

    geometry = getattr(canvas, "_gbdraw_track_slot_geometry", None)
    assert geometry["schema"] == 1
    assert geometry["mode"] == "circular"
    assert geometry["records"][0]["recordIndex"] == 0
    assert geometry["records"][0]["recordId"] == record.id
    gc_slot = next(slot for slot in geometry["records"][0]["slots"] if slot["slotId"] == "gc_content")
    assert gc_slot["slotIndex"] == 1
    assert gc_slot["widthPx"] > 0
    assert gc_slot["widthFactor"] == pytest.approx(0.15)
    assert gc_slot["radiusFactor"] == pytest.approx(0.75)
    assert gc_slot["innerGapPx"] == pytest.approx(4.0)
    assert gc_slot["outerGapPx"] == pytest.approx(6.0)


@pytest.mark.parametrize("with_depth", [False, True])
def test_default_slots_draw_the_same_svg_as_the_same_explicit_stack(with_depth: bool) -> None:
    """A Circular figure without a stack names and tags its slot groups as the same stack written out does
    (OV-3084), as Linear does (OV-3012): the Web keeps the Result when Use custom stack is turned on, and the next
    Generate sends the stack."""

    record = _load_record()
    depth_table = _depth_table(str(record.id)) if with_depth else None
    window = 100 if with_depth else None

    def draw(slots: list[CircularTrackSlot] | None) -> str:
        return assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=GbdrawConfig.from_dict(_base_config()),
                default_colors=load_default_colors("", palette="default"),
                selected_features_set=SELECTED_FEATURES,
                legend="none",
                circular_track_slots=slots,
                depth_table=depth_table,
                window=window,
                step=window,
            ),
        ).tostring()

    default_svg = draw(None)
    tagged = {
        match.group(2): match.group(1)
        for match in re.finditer(r'data-gbdraw-slot-id="([^"]+)" data-gbdraw-slot-renderer="([^"]+)"', default_svg)
    }
    assert set(tagged) == {"features", "ticks", "dinucleotide_content", "dinucleotide_skew"} | (
        {"depth"} if with_depth else set()
    )
    assert default_svg == draw(default_circular_track_slots(show_depth=with_depth))


def test_circular_spacer_reserves_resolved_geometry_without_rendering_a_group() -> None:
    record = _load_record()
    canvas = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(_base_config(track_type="tuckin")),
            default_colors=load_default_colors("", palette="default"),
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=[
                "features:features@side=inside,lane_direction=inside,r=0.8",
                "space:spacer@side=inside,w=12px,r=0.55,inner_gap_px=3,outer_gap_px=4",
            ],
        ),
    )

    geometry = canvas._gbdraw_track_slot_geometry["records"][0]["slots"]
    spacer = next(slot for slot in geometry if slot["slotId"] == "space")
    assert spacer["renderer"] == "spacer"
    assert spacer["widthPx"] == pytest.approx(12.0)
    assert spacer["radiusFactor"] == pytest.approx(0.55)
    assert spacer["innerGapPx"] == pytest.approx(3.0)
    assert spacer["outerGapPx"] == pytest.approx(4.0)
    assert 'data-gbdraw-slot-id="space"' not in canvas.tostring()


def _axis_circle_radius(svg_text: str) -> float:
    match = re.search(
        r'<g\b(?=[^>]*\bid="Axis")[^>]*>.*?<circle\b[^>]*\br="([^"]+)"',
        svg_text,
        re.S,
    )
    assert match is not None
    return float(match.group(1))


def _svg_group_fragment(svg_text: str, group_id: str) -> str:
    match = re.search(
        rf'<g\b(?=[^>]*\bdata-gbdraw-slot-id="{re.escape(group_id)}")[^>]*>.*?</g>',
        svg_text,
        re.S,
    )
    if match is None:
        match = re.search(
            rf'<g\b(?=[^>]*\bid="{re.escape(group_id)}")[^>]*>.*?</g>',
            svg_text,
            re.S,
        )
    assert match is not None
    return match.group(0)


def _capture_circular_core_geometry(
    monkeypatch: pytest.MonkeyPatch,
    *,
    track_type: str,
    strandedness: bool = True,
    show_depth: bool = False,
    use_default_slots: bool = False,
    custom_slots: list[CircularTrackSlot] | None = None,
) -> dict[str, tuple[float, float]]:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": track_type,
            "canvas.strandedness": strandedness,
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, tuple[float, float]] = {}

    def fake_add_record_group_on_canvas(
        canvas,
        gb_record,
        canvas_config,
        feature_config,
        *,
        feature_layers=None,
        precalculated_labels=None,
        feature_track_ratio_factor_override=None,
        feature_anchor_radius_px=None,
        **kwargs,
    ):
        cfg = canvas_config.profile.config
        ratio_factor = (
            float(feature_track_ratio_factor_override)
            if feature_track_ratio_factor_override is not None
            else float(cfg.canvas.circular.track_ratio_factors[str(canvas_config.length_param)][0])
        )
        captured["features"] = (
            float(feature_anchor_radius_px if feature_anchor_radius_px is not None else canvas_config.radius),
            float(canvas_config.radius) * float(canvas_config.track_ratio) * ratio_factor,
        )
        return canvas

    def fake_add_tick_group_on_canvas(
        canvas,
        gb_record,
        canvas_config,
        *,
        radius_override=None,
        label_side="legacy",
        tick_side="legacy",
        tick_length_px=None,
        track_preset=None,
        **kwargs,
    ):
        center = float(radius_override if radius_override is not None else canvas_config.radius)
        if tick_length_px is not None and str(tick_side).strip().lower() != "legacy":
            width_px = float(tick_length_px)
        else:
            tick_min_ratio, tick_max_ratio = get_circular_tick_path_ratio_bounds(
                len(gb_record.seq),
                str(canvas_config.profile.config.canvas.circular.track_type),
                bool(canvas_config.profile.strandedness),
                length_threshold=int(canvas_config.profile.config.labels.length_threshold.circular),
            )
            width_px = center * (max(float(tick_min_ratio), float(tick_max_ratio)) - min(float(tick_min_ratio), float(tick_max_ratio)))
        captured["ticks"] = (
            center,
            width_px,
        )
        return canvas

    capture_numeric_slot = make_numeric_slot_geometry_capture(captured)

    def fake_add_depth_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        depth_df,
        canvas_config,
        depth_config,
        slot,
    ):
        capture_numeric_slot("depth", canvas_config, slot.track_width, slot.norm_factor)
        return canvas

    def fake_add_gc_content_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        gc_df,
        canvas_config,
        gc_config,
        slot,
    ):
        capture_numeric_slot("gc_content", canvas_config, slot.track_width, slot.norm_factor)
        return canvas

    def fake_add_gc_skew_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        gc_df,
        canvas_config,
        skew_config,
        slot,
    ):
        capture_numeric_slot("gc_skew", canvas_config, slot.track_width, slot.norm_factor)
        return canvas

    monkeypatch.setattr(circular_assemble_module, "add_record_group_on_canvas", fake_add_record_group_on_canvas)
    monkeypatch.setattr(circular_assemble_module, "add_tick_group_on_canvas", fake_add_tick_group_on_canvas)
    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        depth_content=fake_add_depth_group_on_canvas,
        gc_content_content=fake_add_gc_content_group_on_canvas,
        gc_skew_content=fake_add_gc_skew_group_on_canvas,
    )

    slots = custom_slots if custom_slots is not None else (
        default_circular_track_slots(show_depth=show_depth, show_gc=True, show_skew=True)
        if use_default_slots
        else None
    )
    kwargs = {}
    if use_default_slots or custom_slots is not None:
        kwargs["circular_track_slots"] = slots
    if show_depth:
        kwargs.update({"depth_table": _depth_table(str(record.id)), "window": 100, "step": 100})

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            **kwargs,
        ),
    )
    return captured


def _capture_resolved_radial_layout(
    monkeypatch: pytest.MonkeyPatch,
    circular_assemble_module,
    captured: dict[str, object],
) -> None:
    resolve_layout = circular_assemble_module.resolve_circular_radial_layout

    def capture_layout(*args, **kwargs):
        layout = resolve_layout(*args, **kwargs)
        captured["radial_layout"] = layout
        return layout

    monkeypatch.setattr(
        circular_assemble_module,
        "resolve_circular_radial_layout",
        capture_layout,
    )


def _capture_circular_radial_layout(
    monkeypatch: pytest.MonkeyPatch,
    *,
    track_type: str,
    circular_track_slots: list[CircularTrackSlot] | list[str] | None = None,
    circular_track_axis_index: int | None = None,
    center_reserved_radius: float | None = None,
    input_filename: str = "HmmtDNA.gbk",
    plot_title: str | None = None,
    config_overrides: dict[str, object] | None = None,
    species: str | None = None,
):
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    input_path = Path(__file__).parent / "test_inputs" / input_filename
    record = SeqIO.read(str(input_path), "genbank")
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": track_type,
            "canvas.strandedness": True,
            **(config_overrides or {}),
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, object] = {}
    _capture_resolved_radial_layout(monkeypatch, circular_assemble_module, captured)
    kwargs = {}
    if circular_track_slots is not None:
        kwargs["circular_track_slots"] = circular_track_slots
    if circular_track_axis_index is not None:
        kwargs["circular_track_axis_index"] = circular_track_axis_index
    if center_reserved_radius is not None:
        kwargs["center_reserved_radius"] = center_reserved_radius
    if plot_title is not None:
        kwargs["plot_title"] = plot_title
        kwargs["plot_title_position"] = "top"
    if species is not None:
        kwargs["species"] = species

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            **kwargs,
        ),
    )
    return captured["radial_layout"]


def _assert_geometry_matches(
    observed: dict[str, tuple[float, float]],
    expected: dict[str, tuple[float, float]],
) -> None:
    assert observed.keys() == expected.keys()
    for key, expected_pair in expected.items():
        assert observed[key] == pytest.approx(expected_pair)


def test_parse_circular_track_slot_with_duplicate_renderer_params() -> None:
    slot = parse_circular_track_slot(
        "at_skew:dinucleotide_skew@nt=AT,w=24px,r=0.42,z=7,legend_label=AT skew"
    )

    assert slot.id == "at_skew"
    assert slot.renderer == "dinucleotide_skew"
    assert slot.params["nt"] == "AT"
    assert slot.params["legend_label"] == "AT skew"
    assert slot.width is not None
    assert slot.width.resolve(390) == 24
    assert slot.radius is not None
    assert slot.radius.resolve(390) == pytest.approx(163.8)
    assert slot.z == 7


@pytest.mark.parametrize("track_index", [True, 1.9, -0.2, "1.9", "not-an-integer"])
def test_normalize_circular_depth_track_index_rejects_non_integer_identity(
    track_index: object,
) -> None:
    with pytest.raises(ValueError, match="invalid track_index"):
        normalize_circular_track_slots(
            [
                CircularTrackSlot(
                    id="depth",
                    renderer="depth",
                    params={"track_index": track_index},
                )
            ]
        )


@pytest.mark.parametrize("track_index", [2, "2", np.int64(2)])
def test_normalize_circular_depth_track_index_accepts_integer_identity(
    track_index: object,
) -> None:
    normalized = normalize_circular_track_slots(
        [
            CircularTrackSlot(
                id="depth",
                renderer="depth",
                params={"track_index": track_index},
            )
        ]
    )

    assert normalized[0].params["track_index"] == 2
    assert isinstance(normalized[0].params["track_index"], int)


def test_parse_circular_track_slot_canonicalizes_skew_color_aliases() -> None:
    alias = parse_circular_track_slot(
        "at_skew:dinucleotide_skew@nt=AT,high_color=tomato,low_color=#2a9d8f"
    )
    canonical = parse_circular_track_slot(
        "at_skew:dinucleotide_skew@nt=AT,positive_color=#e76f51,high_color=tomato"
    )

    assert alias.params["positive_color"] == "tomato"
    assert alias.params["negative_color"] == "#2a9d8f"
    assert "high_color" not in alias.params
    assert "low_color" not in alias.params
    assert canonical.params["positive_color"] == "#e76f51"


def test_parse_circular_track_slots_rejects_duplicate_ids_and_unknown_renderer() -> None:
    with pytest.raises(CircularTrackSlotParseError, match="duplicate circular track slot id"):
        parse_circular_track_slots(["gc_skew:dinucleotide_skew", "gc_skew:dinucleotide_skew@nt=AT"])

    with pytest.raises(CircularTrackSlotParseError, match="unknown circular track renderer"):
        parse_circular_track_slots(["custom:not_a_renderer"])


def test_parse_circular_track_slots_normalizes_object_renderer_aliases() -> None:
    slots = parse_circular_track_slots([CircularTrackSlot(id="custom_skew", renderer="skew")])

    assert slots[0].renderer == "dinucleotide_skew"


def test_parse_circular_track_slot_accepts_physical_gap_fields() -> None:
    slot = parse_circular_track_slot(
        "gc_content:dinucleotide_content@inner_gap_px=4,outer_gap_px=6,w=24px"
    )

    assert slot.inner_gap_px == pytest.approx(4.0)
    assert slot.outer_gap_px == pytest.approx(6.0)

    normalized = normalize_circular_track_slots([slot])[0]
    assert normalized.inner_gap_px == pytest.approx(4.0)
    assert normalized.outer_gap_px == pytest.approx(6.0)


def test_parse_circular_track_slot_rejects_removed_spacing_field() -> None:
    with pytest.raises(CircularTrackSlotParseError, match="spacing.*no longer supported"):
        parse_circular_track_slot("gc_content:dinucleotide_content@spacing=4px")

    assert parse_circular_track_slot(
        "gc_content:dinucleotide_content@inner_gap_px=4px"
    ).inner_gap_px == pytest.approx(4.0)


@pytest.mark.parametrize(
    "option_args",
    [
        [
            "--circular-track-slot",
            "gc_content:dinucleotide_content",
        ],
        ["--multi_record_size_mode", "sqrt"],
        [
            "--circular_track_slot",
            "gc_content:dinucleotide_content@spacing=4px",
        ],
        [
            "--circular_track_slot",
            "gc_content:dinucleotide_content@strict=true",
        ],
        [
            "--circular_track_slot",
            "gc_content:dinucleotide_content@compress=true",
        ],
        [
            "--circular_track_slot",
            "gc_content:dinucleotide_content@reserve=true",
        ],
    ],
)
def test_circular_cli_rejects_removed_layout_syntax(
    option_args: list[str],
) -> None:
    with pytest.raises(SystemExit):
        circular_cli_module._get_args(["--gbk", "dummy.gb", *option_args])


def test_default_circular_track_slots_do_not_include_tick_axis_param() -> None:
    slots = default_circular_track_slots(show_depth=False, show_gc=True, show_skew=True)
    ticks = next(slot for slot in slots if slot.renderer == "ticks")

    assert "axis" not in ticks.params


def test_parse_circular_tick_slot_rejects_axis_param() -> None:
    with pytest.raises(CircularTrackSlotParseError, match="ticks slots no longer accept 'axis'"):
        parse_circular_track_slot("ticks:ticks@axis=false")

    with pytest.raises(CircularTrackSlotParseError, match="ticks slots no longer accept 'axis'"):
        parse_circular_track_slots(
            [CircularTrackSlot(id="ticks", renderer="ticks", params={"axis": True})]
        )


@pytest.mark.parametrize(
    "spec",
    ["axis", "axis@r=0.80", "gc_skew@w=5px"],
)
def test_circular_track_slot_shortcuts_are_rejected(spec: str) -> None:
    with pytest.raises(CircularTrackSlotParseError, match="require '<slot_id>:<renderer>@"):
        parse_circular_track_slot(spec)


@pytest.mark.parametrize(
    "spec",
    [
        "features:features@ri=0.75",
        "features:features@ro=0.82",
        "features:features@innerRadius=0.75",
        "features:features@outerRadius=0.82",
        "gc_skew:dinucleotide_skew@gap=4px",
        "gc_skew:dinucleotide_skew@gap_after=4px",
        "gc_skew:dinucleotide_skew@gapAfter=4px",
    ],
)
def test_circular_track_slot_rejects_obsolete_geometry_keys(spec: str) -> None:
    with pytest.raises(CircularTrackSlotParseError, match="no longer supported"):
        parse_circular_track_slot(spec)


@pytest.mark.parametrize(
    "param_key",
    ["side", "radius", "width", "spacing", "inner_gap_px", "outer_gap_px", "gap_after", "inner_radius"],
)
def test_normalize_circular_track_slots_rejects_generic_layout_keys_in_params(param_key: str) -> None:
    with pytest.raises(ValueError, match="generic layout field"):
        normalize_circular_track_slots(
            [
                CircularTrackSlot(
                    id="gc_content",
                    renderer="dinucleotide_content",
                    params={param_key: "inside" if param_key == "side" else "1"},
                )
            ]
        )


def test_custom_slots_ignore_track_type_for_explicit_geometry(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    custom_slots = [
        CircularTrackSlot(
            id="features",
            renderer="features",
            radius=ScalarSpec(0.95, "factor"),
            width=ScalarSpec(36.0, "px"),
            params={"lane_direction": "inside"},
        ),
        CircularTrackSlot(
            id="ticks",
            renderer="ticks",
            side="outside",
            radius=ScalarSpec(1.05, "factor"),
            width=ScalarSpec(8.0, "px"),
            params={"tick_label_layout": "tick_only"},
        ),
        CircularTrackSlot(
            id="gc_content",
            renderer="dinucleotide_content",
            radius=ScalarSpec(0.64, "factor"),
            width=ScalarSpec(30.0, "px"),
        ),
        CircularTrackSlot(
            id="gc_skew",
            renderer="dinucleotide_skew",
            radius=ScalarSpec(0.44, "factor"),
            width=ScalarSpec(24.0, "px"),
        ),
    ]
    tuckin = _capture_circular_core_geometry(
        monkeypatch,
        track_type="tuckin",
        custom_slots=custom_slots,
    )
    monkeypatch.undo()
    spreadout = _capture_circular_core_geometry(
        monkeypatch,
        track_type="spreadout",
        custom_slots=custom_slots,
    )

    _assert_geometry_matches(spreadout, tuckin)


@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
def test_default_custom_slots_auto_place_near_preset_without_radius_inheritance(
    monkeypatch: pytest.MonkeyPatch,
    track_type: str,
) -> None:
    preset_layout = _capture_circular_radial_layout(
        monkeypatch,
        track_type=track_type,
        input_filename="MG1655.gbk",
    )
    monkeypatch.undo()
    custom_layout = _capture_circular_radial_layout(
        monkeypatch,
        track_type=track_type,
        circular_track_slots=default_circular_track_slots(show_depth=False, show_gc=True, show_skew=True),
        input_filename="MG1655.gbk",
    )

    preset_by_id = {slot.id: slot for slot in preset_layout.slots}  # type: ignore[attr-defined]
    custom_by_id = {slot.id: slot for slot in custom_layout.slots}  # type: ignore[attr-defined]
    default_spacing_px = max(1.0, 0.01 * float(custom_layout.axis.radius_px))  # type: ignore[attr-defined]

    assert custom_by_id.keys() == preset_by_id.keys()
    for slot_id, custom_slot in custom_by_id.items():
        assert not custom_slot.explicit_anchor
        assert custom_slot.anchor_radius_px == pytest.approx(
            preset_by_id[slot_id].anchor_radius_px,
            abs=2.0 * default_spacing_px,
        )


def test_custom_slot_order_places_ticks_axis_side_of_features_when_ordered_before_features(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_edl933_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": False,
            "canvas.show_skew": False,
            "canvas.circular.track_type": 'tuckin',
            "canvas.strandedness": True,
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, object] = {}
    _capture_resolved_radial_layout(monkeypatch, circular_assemble_module, captured)

    def fake_add_record_group_on_canvas(canvas, *args, **kwargs):
        return canvas

    def fake_add_tick_group_on_canvas(canvas, *args, **kwargs):
        return canvas

    monkeypatch.setattr(circular_assemble_module, "add_record_group_on_canvas", fake_add_record_group_on_canvas)
    monkeypatch.setattr(circular_assemble_module, "add_tick_group_on_canvas", fake_add_tick_group_on_canvas)

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=[
                CircularTrackSlot(id="ticks", renderer="ticks"),
                CircularTrackSlot(id="features", renderer="features"),
            ],
        ),
    )

    layout = captured["radial_layout"]
    assert layout.features is not None
    assert layout.ticks is not None
    assert layout.ticks.anchor_radius_px > layout.features.anchor_radius_px
    assert layout.ticks.reserved_band_px.inner_px >= layout.features.all_band_px.outer_px - 1e-6
    assert layout.ticks.label_band_px is not None
    assert layout.ticks.label_band_px.inner_px >= layout.features.all_band_px.outer_px - 1e-6


@pytest.mark.parametrize("retired_field", ["strict=true", "compress=true", "reserve=true"])
def test_parse_circular_track_slot_rejects_retired_layout_flags(
    retired_field: str,
) -> None:
    with pytest.raises(CircularTrackSlotParseError, match="no longer supported"):
        parse_circular_track_slot(
            f"at_skew:dinucleotide_skew@nt=AT,w=24px,side=inside,{retired_field},z=7"
        )


def test_normalize_circular_track_slots_derives_feature_side_from_lane_direction() -> None:
    inside, split, outside = normalize_circular_track_slots(
        [
            CircularTrackSlot(id="features_inside", renderer="features", params={"lane_direction": "inside"}),
            CircularTrackSlot(id="features_split", renderer="features", params={"lane_direction": "split"}),
            CircularTrackSlot(id="features_outside", renderer="features", params={"lane_direction": "outside"}),
        ]
    )

    assert inside.side == "inside"
    assert split.side == "overlay"
    assert split.reserve is True
    assert outside.side == "outside"


def test_normalize_circular_track_slots_with_axis_derives_sides_and_feature_lane() -> None:
    ticks, features, gc_content = normalize_circular_track_slots_with_axis(
        [
            CircularTrackSlot(id="ticks", renderer="ticks"),
            CircularTrackSlot(id="features", renderer="features"),
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content"),
        ],
        axis_index=2,
    )

    assert ticks.side == "outside"
    assert features.side == "outside"
    assert features.params["lane_direction"] == "outside"
    assert gc_content.side == "inside"


def test_normalize_circular_track_slots_with_axis_rejects_conflicting_side() -> None:
    with pytest.raises(ValueError, match="places slot 'ticks' outside"):
        normalize_circular_track_slots_with_axis(
            [CircularTrackSlot(id="ticks", renderer="ticks", side="inside")],
            axis_index=1,
        )


@pytest.mark.parametrize(
    "disabled_slot",
    [
        pytest.param(
            CircularTrackSlot(
                id="ticks",
                renderer="ticks",
                side="inside",
                enabled=False,
            ),
            id="side",
        ),
        pytest.param(
            CircularTrackSlot(
                id="features",
                renderer="features",
                enabled=False,
                params={"lane_direction": "inside"},
            ),
            id="feature-lane",
        ),
    ],
)
def test_normalize_circular_track_slots_with_axis_ignores_disabled_conflicts(
    disabled_slot: CircularTrackSlot,
) -> None:
    normalized = normalize_circular_track_slots_with_axis(
        [disabled_slot],
        axis_index=1,
    )

    assert normalized == []


def test_normalize_circular_track_slots_with_axis_keeps_split_feature_overlay() -> None:
    split = normalize_circular_track_slots_with_axis(
        [
            CircularTrackSlot(
                id="features",
                renderer="features",
                params={"lane_direction": "split"},
            )
        ],
        axis_index=0,
    )[0]

    assert split.side == "overlay"
    assert split.reserve is True
    assert split.params["lane_direction"] == "split"


def test_normalize_circular_track_slots_allows_tick_overlay_defaults_and_axis_index() -> None:
    direct = normalize_circular_track_slots(
        [
            CircularTrackSlot(
                id="ticks",
                renderer="ticks",
                side="overlay",
            )
        ]
    )[0]

    assert direct.side == "overlay"
    assert direct.reserve is True
    assert direct.params["tick_label_layout"] == "label_out_tick_in"

    with_axis = normalize_circular_track_slots_with_axis(
        [
            CircularTrackSlot(
                id="ticks",
                renderer="ticks",
                side="overlay",
                params={"tick_label_layout": "label_in_tick_out"},
            ),
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content"),
        ],
        axis_index=1,
    )[0]

    assert with_axis.side == "overlay"
    assert with_axis.reserve is True
    assert with_axis.params["tick_label_layout"] == "label_in_tick_out"


def test_tick_overlay_layout_places_anchor_on_axis_and_supports_inverted_sides(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    layout = _capture_circular_radial_layout(
        monkeypatch,
        track_type="tuckin",
        circular_track_slots=[
            CircularTrackSlot(
                id="ticks",
                renderer="ticks",
                side="overlay",
                params={"tick_label_layout": "label_in_tick_out"},
            ),
            CircularTrackSlot(
                id="features",
                renderer="features",
                params={"lane_direction": "inside"},
            ),
        ],
    )

    assert layout.ticks is not None
    assert layout.ticks.anchor_radius_px == pytest.approx(layout.axis.radius_px)
    assert layout.ticks.tick_side == "outside"
    assert layout.ticks.label_side == "inside"
    assert layout.ticks.tick_band_px.inner_px == pytest.approx(layout.axis.radius_px)
    assert layout.ticks.tick_band_px.outer_px > layout.axis.radius_px
    assert layout.ticks.label_band_px is not None
    assert layout.ticks.label_band_px.outer_px < layout.axis.radius_px


@pytest.mark.circular
def test_circular_preset_slots_do_not_emit_origin_metadata() -> None:
    from gbdraw.canvas import CircularCanvasConfigurator
    from gbdraw.config.models import CircularRenderProfile, GbdrawConfig
    from gbdraw.diagrams.circular.presets import (
        CircularPresetContext,
        circular_radial_plan_for_preset,
        circular_track_slots_for_preset,
    )

    record = _load_record()
    config_dict = _base_config(track_type="tuckin")
    cfg = GbdrawConfig.from_dict(config_dict)
    canvas_config = CircularCanvasConfigurator(
        "test", CircularRenderProfile(cfg), "none", record
    )
    context = CircularPresetContext(
        cfg=cfg,
        geometry=canvas_config.geometry(),
        total_length=len(record.seq),
        strandedness=bool(cfg.canvas.strandedness),
        show_features=True,
        show_ticks=True,
        show_depth=False,
        show_gc=True,
        show_skew=True,
        track_ids=tuple(canvas_config.track_ids.items()),
    )

    slots = circular_track_slots_for_preset("tuckin", context)
    assert all("_preset_generated" not in dict(slot.params) for slot in slots)
    ticks = next(slot for slot in slots if slot.id == "ticks")
    assert ticks.side == "inside"
    assert ticks.params["tick_label_layout"] == "label_in_tick_out"

    plan = circular_radial_plan_for_preset("tuckin", context)
    assert {"gc_content", "gc_skew"} <= set(plan.preferred_anchor_slot_ids)


@pytest.mark.circular
def test_blank_builtin_numeric_slots_keep_the_preset_anchors_of_the_default_stack() -> None:
    # GX-19: a preset stack with nothing typed resolves like the default stack;
    # here the preset lanes fit, so both keep them.
    from gbdraw.canvas import CircularCanvasConfigurator
    from gbdraw.config.models import CircularRenderProfile, GbdrawConfig
    from gbdraw.diagrams.circular.presets import (
        CircularPresetContext,
        circular_radial_plan_for_preset,
        circular_track_slots_from_preset_order,
    )
    from gbdraw.diagrams.circular.radial_layout import resolve_circular_radial_layout

    record = _load_record()
    config_dict = _base_config(track_type="middle")
    cfg = GbdrawConfig.from_dict(config_dict)
    canvas_config = CircularCanvasConfigurator(
        "test", CircularRenderProfile(cfg), "none", record
    )
    context = CircularPresetContext(
        cfg=cfg,
        geometry=canvas_config.geometry(),
        total_length=len(record.seq),
        strandedness=bool(cfg.canvas.strandedness),
        show_features=True,
        show_ticks=True,
        show_depth=False,
        show_gc=True,
        show_skew=True,
        track_ids=tuple(canvas_config.track_ids.items()),
    )

    plan = circular_track_slots_from_preset_order(
        default_circular_track_slots(show_depth=False, show_gc=True, show_skew=True),
        "middle",
        context,
    )
    plan_by_id = {slot.id: slot for slot in plan.slots}
    normalized_by_id = {
        slot.id: slot
        for slot in normalize_circular_track_slots(plan.slots)
    }

    assert plan_by_id["gc_content"].radius is None
    assert plan_by_id["gc_skew"].radius is None
    assert normalized_by_id["gc_content"].preferred_anchor_radius is not None
    assert normalized_by_id["gc_skew"].preferred_anchor_radius is not None
    assert not any(
        str(key).startswith("_")
        for slot in plan.slots
        for key in slot.params
    )

    layout = resolve_circular_radial_layout(
        total_length=len(record.seq),
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=plan.slots,
        preferred_anchor_slot_ids=plan.preferred_anchor_slot_ids,
    )
    by_id = {slot.id: slot for slot in layout.slots}
    length_param = str(canvas_config.length_param)
    track_dict = cfg.canvas.circular.track_dict[length_param]["middle"]

    assert not by_id["gc_content"].explicit_anchor
    assert not by_id["gc_skew"].explicit_anchor
    # Rule L: the lanes keep their spacing and start right under the tick labels (OV-1850).
    assert by_id["gc_content"].anchor_radius_px - by_id["gc_skew"].anchor_radius_px == pytest.approx(
        float(canvas_config.radius) * (float(track_dict["2"]) - float(track_dict["3"]))
    )
    assert by_id["gc_content"].reserved_band_px.outer_px == pytest.approx(by_id["ticks"].reserved_band_px.inner_px)
    default_plan = circular_radial_plan_for_preset("middle", context)
    default_layout = resolve_circular_radial_layout(
        total_length=len(record.seq),
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=default_plan.slots,
        preferred_anchor_slot_ids=default_plan.preferred_anchor_slot_ids,
    )
    expected = _slot_geometry(default_layout)
    assert _slot_geometry(layout).keys() == expected.keys()
    for key, geometry in _slot_geometry(layout).items():
        assert geometry == pytest.approx(expected[key], abs=1e-6), key
    assert by_id["features"].packing_band_px.center_px > by_id["ticks"].packing_band_px.center_px
    assert by_id["ticks"].packing_band_px.center_px > by_id["gc_content"].packing_band_px.center_px
    assert by_id["gc_content"].packing_band_px.center_px > by_id["gc_skew"].packing_band_px.center_px
    assert by_id["gc_content"].reserved_band_px.outer_px <= by_id["ticks"].reserved_band_px.inner_px + 1e-6
    assert by_id["gc_skew"].reserved_band_px.outer_px <= by_id["gc_content"].reserved_band_px.inner_px + 1e-6


@pytest.mark.circular
@pytest.mark.parametrize(
    ("added_rows", "keeps_lanes"),
    [
        ((), True),
        (
            (
                CircularTrackSlot(
                    id="conservation_1",
                    renderer="sequence_conservation",
                    side="inside",
                    params={"track_index": 1, "source_index": 0},
                ),
            ),
            True,
        ),
        ((CircularTrackSlot(id="depth_2", renderer="depth", params={"track_index": 1}),), True),
        ((CircularTrackSlot(id="a_skew_2", renderer="dinucleotide_skew", params={"nt": "AT"}),), False),
        (
            (CircularTrackSlot(id="regions", renderer="annotations", side="inside", params={"set_id": "regions"}),),
            False,
        ),
    ],
    ids=["preset_rows", "comparison_ring", "second_depth_series", "at_skew_row", "annotation_slot"],
)
def test_only_a_stack_of_the_presets_rows_keeps_the_preset_lanes(
    added_rows: tuple[CircularTrackSlot, ...],
    keeps_lanes: bool,
) -> None:
    # OV-1711: a stack with an inside row the preset does not have packs from
    # the feature track. Depth series and comparison rings follow the inputs,
    # so the default stack keeps its lanes with them; a second depth file adds
    # the row `depth_2` after the preset's `depth`.
    from gbdraw.canvas import CircularCanvasConfigurator
    from gbdraw.config.models import CircularRenderProfile, GbdrawConfig
    from gbdraw.diagrams.circular.presets import CircularPresetContext, circular_track_slots_from_preset_order

    record = _load_record()
    show_depth = any(slot.renderer == "depth" for slot in added_rows)
    cfg = GbdrawConfig.from_dict(_base_config(track_type="middle"))
    canvas_config = CircularCanvasConfigurator("test", CircularRenderProfile(cfg), "none", record)
    context = CircularPresetContext(
        cfg=cfg,
        geometry=canvas_config.geometry(),
        total_length=len(record.seq),
        strandedness=bool(cfg.canvas.strandedness),
        show_features=True,
        show_ticks=True,
        show_depth=show_depth,
        show_gc=True,
        show_skew=True,
        track_ids=tuple(canvas_config.track_ids.items()),
    )

    plan = circular_track_slots_from_preset_order(
        [*default_circular_track_slots(show_depth=show_depth, show_gc=True, show_skew=True), *added_rows],
        "middle",
        context,
    )

    assert plan.preferred_anchor_slot_ids == (frozenset({"gc_content", "gc_skew"}) if keeps_lanes else frozenset())


@pytest.mark.circular
@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
@pytest.mark.parametrize(
    ("stack", "expected_place"),
    [
        (("ticks", "features", "gc_content"), "before"),
        (("features", "ticks", "gc_content"), "after"),
        (("gc_content", "features", "ticks"), "after"),
        (("ticks", "gc_content", "features"), "before"),
    ],
    ids=["ticks_first", "default_order", "ticks_last", "ticks_above_gc_above_features"],
)
def test_a_ticks_row_without_a_layout_takes_the_layout_of_its_place_by_the_features(
    track_type: str,
    stack: tuple[str, ...],
    expected_place: str,
) -> None:
    # OV-3189: a ticks row that names no tick_label_layout (as the CLI and a
    # CLI Session write it) took the preset's layout, labels inside the ticks,
    # wherever it stood. Above the feature track that put the labels on the
    # features, far from their ticks. Its place by the first features row now
    # chooses: before it the labels stand outside, after it the preset's
    # layout. The Web reads the same table (mode-profiles.generated.js).
    from gbdraw.canvas import CircularCanvasConfigurator
    from gbdraw.config.models import CircularRenderProfile, GbdrawConfig
    from gbdraw.diagrams.circular.presets import (
        CircularPresetContext,
        circular_track_preset_table,
        circular_track_slots_for_preset,
        circular_track_slots_from_preset_order,
    )

    record = _load_record()
    cfg = GbdrawConfig.from_dict(_base_config(track_type=track_type))
    canvas_config = CircularCanvasConfigurator("test", CircularRenderProfile(cfg), "none", record)
    context = CircularPresetContext(
        cfg=cfg,
        geometry=canvas_config.geometry(),
        total_length=len(record.seq),
        strandedness=bool(cfg.canvas.strandedness),
        show_features=True,
        show_ticks=True,
        show_depth=False,
        show_gc=True,
        show_skew=False,
        track_ids=tuple(canvas_config.track_ids.items()),
    )
    renderers = {"features": "features", "ticks": "ticks", "gc_content": "dinucleotide_content"}
    by_place = circular_track_preset_table()["tickLabelLayoutByFeaturePlace"]
    preset_ticks = next(slot for slot in circular_track_slots_for_preset(track_type, context) if slot.id == "ticks")

    def drawn_layout(params: dict[str, object]) -> object:
        slots = [
            CircularTrackSlot(id=slot_id, renderer=renderers[slot_id], params=params if slot_id == "ticks" else {})
            for slot_id in stack
        ]
        plan = circular_track_slots_from_preset_order(slots, track_type, context)
        return next(slot for slot in plan.slots if slot.id == "ticks").params.get("tick_label_layout")

    assert by_place == {"before": "label_out_tick_in", "after": "label_in_tick_out", "no_features": "label_out_tick_in"}
    # The preset's own ticks row, after the features, draws the "after" layout.
    assert preset_ticks.params["tick_label_layout"] == by_place["after"]
    assert drawn_layout({}) == by_place[expected_place]
    # A layout the row names is kept wherever the row stands.
    for layout in ("label_out_tick_in", "label_in_tick_out", "tick_only", "label_only"):
        assert drawn_layout({"tick_label_layout": layout}) == layout


@pytest.mark.circular
@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
@pytest.mark.parametrize("strandedness", [True, False])
@pytest.mark.parametrize("load_record", [_load_record, _load_edl933_record], ids=["short", "long"])
def test_a_ticks_row_in_a_stack_without_features_takes_the_tables_no_features_layout(
    track_type: str,
    strandedness: bool,
    load_record: Callable[[], Any],
) -> None:
    # OV-4392: Overview draws no features row. Python's ticks row there names no layout and draws the table's
    # "no_features" layout; the Web's own stack without features writes that layout from the same table
    # (tests/web/tick-label-layout-by-place.test.mjs), so the CLI and the Web place the scale alike.
    from gbdraw.canvas import CircularCanvasConfigurator
    from gbdraw.config.models import CircularRenderProfile, GbdrawConfig
    from gbdraw.diagrams.circular.presets import (
        CircularPresetContext,
        circular_track_preset_table,
        circular_track_slots_for_preset,
        circular_track_slots_from_preset_order,
    )

    record = load_record()
    config = _base_config(track_type=track_type)
    config = modify_config_dict(config, {"canvas.strandedness": strandedness})
    cfg = GbdrawConfig.from_dict(config)
    canvas_config = CircularCanvasConfigurator("test", CircularRenderProfile(cfg), "none", record)
    context = CircularPresetContext(
        cfg=cfg,
        geometry=canvas_config.geometry(),
        total_length=len(record.seq),
        strandedness=strandedness,
        show_features=False,
        show_ticks=True,
        show_depth=False,
        show_gc=True,
        show_skew=False,
        track_ids=tuple(canvas_config.track_ids.items()),
    )
    no_features = circular_track_preset_table()["tickLabelLayoutByFeaturePlace"]["no_features"]
    preset_ticks = next(slot for slot in circular_track_slots_for_preset(track_type, context) if slot.id == "ticks")
    stack = default_circular_track_slots(show_features=False, show_skew=False)
    plan = circular_track_slots_from_preset_order(stack, track_type, context)

    assert preset_ticks.params["tick_label_layout"] == no_features
    assert next(slot for slot in plan.slots if slot.id == "ticks").params["tick_label_layout"] == no_features


@pytest.mark.circular
@pytest.mark.parametrize("input_name", ["HmmtDNA.gbk", "NC_005856.1.gb"])
@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
@pytest.mark.parametrize("separate_strands", [True, False])
def test_web_auto_slot_sizes_are_the_sizes_generate_draws(
    tmp_path: Path,
    input_name: str,
    track_type: str,
    separate_strands: bool,
) -> None:
    # OV-1712: before Generate draws a row, the Web shows these Auto sizes
    # (mode-profiles.generated.js) and no radius. They are the width and gaps
    # Generate draws for each row the layout does not narrow, for the preset's
    # stack and for a stack that packs (an AT skew row added, OV-1711). A row
    # narrowed around the centre definition stays at or above the floor
    # (canvas.circular.track_narrowing_min_px, rule L).
    from gbdraw.circular import _get_args, run_circular_from_namespace
    from gbdraw.web_support.mode_profile_data import mode_profiles_payload

    sizes = mode_profiles_payload()["autoSizes"]["circularSlots"]  # type: ignore[index]
    record_path = Path(__file__).parent / "test_inputs" / input_name
    record = SeqIO.read(str(record_path), "genbank")
    packaged = GbdrawConfig.from_dict(load_config_toml("gbdraw.data", "config.toml"))
    threshold = int(packaged.labels.length_threshold.circular)
    floor_px = float(packaged.canvas.circular.track_narrowing_min_px)
    size = "short" if len(record.seq) < threshold else "long"
    default_stack = ["features:features", "ticks:ticks", "gc_content:dinucleotide_content", "gc_skew:dinucleotide_skew"]
    for stack in (default_stack, [*default_stack, "at_skew:dinucleotide_skew@nt=AT"]):
        argv = ["--gbk", str(record_path), "-o", str(tmp_path / f"out{len(stack)}"), "--track_type", track_type,
                "-f", "svg", "--legend", "none"]
        argv += ["--separate_strands"] if separate_strands else []
        for spec in stack:
            argv += ["--circular_track_slot", spec]
        run = run_circular_from_namespace(_get_args(argv))
        # The editor shows the rows of the stack (not the layout's own underlay rows).
        rows = [row for row in run.run_metadata["trackSlotGeometry"]["records"][0]["slots"]
                if row["slotId"] in {spec.split(":")[0] for spec in stack}]
        assert len(rows) == len(stack)
        for row in rows:
            renderer = row["renderer"]
            auto_width = (
                sizes["ticksWidthPx"][size][track_type]["separate" if separate_strands else "combined"]
                if renderer == "ticks"
                else sizes["widthPx"][size][renderer]
            )
            name = f"{row['slotId']} in {len(stack)} rows"
            if row["compressed"]:
                assert floor_px - 1e-6 <= row["widthPx"] < auto_width, name
            else:
                assert row["widthPx"] == pytest.approx(auto_width), name
            assert (row["innerGapPx"], row["outerGapPx"]) == pytest.approx((sizes["gapPx"], sizes["gapPx"])), name
    assert sizes["presetNumericRowSides"][track_type] == {"depth": "inside", "gc_content": "inside", "gc_skew": "inside"}


@pytest.mark.circular
def test_custom_conservation_slot_keeps_auto_width_for_compression() -> None:
    from gbdraw.canvas import CircularCanvasConfigurator
    from gbdraw.config.models import CircularRenderProfile, GbdrawConfig
    from gbdraw.diagrams.circular.presets import CircularPresetContext, circular_track_slots_from_preset_order
    from gbdraw.diagrams.circular.radial_layout import resolve_circular_radial_layout

    record = _load_record()
    config_dict = _base_config(track_type="tuckin")
    cfg = GbdrawConfig.from_dict(config_dict)
    canvas_config = CircularCanvasConfigurator(
        "test", CircularRenderProfile(cfg), "none", record
    )
    context = CircularPresetContext(
        cfg=cfg,
        geometry=canvas_config.geometry(),
        total_length=len(record.seq),
        strandedness=bool(cfg.canvas.strandedness),
        show_features=True,
        show_ticks=True,
        show_depth=False,
        show_gc=True,
        show_skew=True,
        track_ids=tuple(canvas_config.track_ids.items()),
    )

    plan = circular_track_slots_from_preset_order(
        [
            CircularTrackSlot(id="features", renderer="features"),
            CircularTrackSlot(
                id="conservation_1",
                renderer="sequence_conservation",
                params={"track_index": 1, "source_index": 0},
            ),
            CircularTrackSlot(id="ticks", renderer="ticks"),
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content", params={"nt": "GC"}),
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", params={"nt": "GC"}),
        ],
        "tuckin",
        context,
    )
    plan_by_id = {slot.id: slot for slot in plan.slots}
    normalized_by_id = {
        slot.id: slot
        for slot in normalize_circular_track_slots(plan.slots)
    }

    assert plan_by_id["conservation_1"].width is None
    assert normalized_by_id["conservation_1"].compress is True
    assert plan_by_id["gc_content"].width is None
    assert normalized_by_id["gc_content"].compress is True
    assert plan_by_id["gc_skew"].width is None
    assert normalized_by_id["gc_skew"].compress is True
    assert not any(
        str(key).startswith("_")
        for slot in plan.slots
        for key in slot.params
    )

    layout = resolve_circular_radial_layout(
        total_length=len(record.seq),
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        slots=plan.slots,
        preferred_anchor_slot_ids=plan.preferred_anchor_slot_ids,
    )
    by_id = {slot.id: slot for slot in layout.slots}

    assert not by_id["conservation_1"].explicit_width
    assert not by_id["gc_content"].explicit_width
    assert not by_id["gc_skew"].explicit_width
    assert by_id["conservation_1"].requested_width_px > 0
    assert by_id["gc_content"].requested_width_px > 0
    assert by_id["gc_skew"].requested_width_px > 0


@pytest.mark.circular
def test_default_preset_tick_draw_uses_resolved_tick_options(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": False,
            "canvas.show_skew": False,
            "canvas.circular.track_type": 'spreadout',
            "canvas.strandedness": True,
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, object] = {}

    def fake_add_tick_group_on_canvas(
        canvas,
        gb_record,
        canvas_config,
        *,
        radius_override=None,
        label_side="legacy",
        tick_side="legacy",
        tick_length_px=None,
        track_preset=None,
        **kwargs,
    ):
        captured["label_side"] = label_side
        captured["tick_side"] = tick_side
        captured["tick_length_px"] = tick_length_px
        captured["track_preset"] = track_preset
        return canvas

    monkeypatch.setattr(circular_assemble_module, "add_tick_group_on_canvas", fake_add_tick_group_on_canvas)

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
        ),
    )

    assert captured["label_side"] != "legacy"
    assert captured["tick_side"] != "legacy"
    assert captured["tick_length_px"] is not None
    assert captured["track_preset"] == "spreadout"


@pytest.mark.circular
def test_default_custom_slots_tuckin_inherit_preset_when_inside_numeric_tracks_are_tight(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_edl933_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": 'tuckin',
            "canvas.strandedness": True,
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, tuple[float, float]] = {}

    capture_numeric_slot = make_numeric_slot_geometry_capture(captured)

    fake_add_gc_content_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_content')

    fake_add_gc_skew_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_skew')

    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        gc_content_content=fake_add_gc_content_group_on_canvas,
        gc_skew_content=fake_add_gc_skew_group_on_canvas,
    )

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=default_circular_track_slots(show_depth=False, show_gc=True, show_skew=True),
        ),
    )

    assert {"gc_content", "gc_skew"} <= set(captured)
    assert captured["gc_content"][0] > captured["gc_skew"][0]


@pytest.mark.circular
def test_explicit_pure_auto_slots_tuckin_raise_when_inside_numeric_tracks_cannot_fit(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The two 240 px rows cannot fit outside an explicit center_reserved_radius (the definition alone reserves
    no band, DF-D02)."""

    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_edl933_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": 'tuckin',
            "canvas.strandedness": True,
        },
    )
    default_colors = load_default_colors("", palette="default")

    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        gc_content_content=lambda *args, **kwargs: args[0],
        gc_skew_content=lambda *args, **kwargs: args[0],
    )

    with pytest.raises(Exception, match="cannot fit inside"):
        assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=GbdrawConfig.from_dict(config_dict),
                default_colors=default_colors,
                selected_features_set=SELECTED_FEATURES,
                legend="none",
                center_reserved_radius=150.0,
                circular_track_slots=[
                    CircularTrackSlot(id="features", renderer="features"),
                    CircularTrackSlot(id="ticks", renderer="ticks"),
                    CircularTrackSlot(
                        id="gc_content",
                        renderer="dinucleotide_content",
                        side="inside",
                        width=ScalarSpec(240.0, "px"),
                        params={"nt": "GC"},
                    ),
                    CircularTrackSlot(
                        id="gc_skew",
                        renderer="dinucleotide_skew",
                        side="inside",
                        width=ScalarSpec(240.0, "px"),
                        params={"nt": "GC"},
                    ),
                ],
            ),
        )


@pytest.mark.circular
@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
def test_default_custom_slots_use_ordered_legacy_numeric_lanes(
    monkeypatch: pytest.MonkeyPatch,
    track_type: str,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_record()
    config_dict = _base_config(track_type=track_type)
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, tuple[float, float]] = {}

    capture_numeric_slot = make_numeric_slot_geometry_capture(captured)

    fake_add_gc_content_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_content')

    fake_add_gc_skew_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_skew')

    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        gc_content_content=fake_add_gc_content_group_on_canvas,
        gc_skew_content=fake_add_gc_skew_group_on_canvas,
    )

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=default_circular_track_slots(show_depth=False, show_gc=True, show_skew=True),
        ),
    )

    assert captured["gc_content"][0] > captured["gc_skew"][0]
    assert captured["gc_content"][1] == pytest.approx(captured["gc_skew"][1])


@pytest.mark.circular
def test_reordered_builtin_numeric_slots_follow_slot_order(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_record()
    config_dict = _base_config(track_type="middle")
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, tuple[float, float]] = {}

    capture_numeric_slot = make_numeric_slot_geometry_capture(captured)

    fake_add_gc_content_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_content')

    fake_add_gc_skew_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_skew')

    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        gc_content_content=fake_add_gc_content_group_on_canvas,
        gc_skew_content=fake_add_gc_skew_group_on_canvas,
    )

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=[
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(
                    id="ticks",
                    renderer="ticks",
                    params={"tick_label_layout": "label_out_tick_in"},
                ),
                CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew"),
                CircularTrackSlot(id="gc_content", renderer="dinucleotide_content"),
            ],
        ),
    )

    assert captured["gc_skew"][0] > captured["gc_content"][0]


@pytest.mark.circular
def test_edl933_ticks_before_features_use_measured_tick_footprint(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_edl933_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": 'tuckin',
            "canvas.strandedness": True,
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, object] = {}
    _capture_resolved_radial_layout(monkeypatch, circular_assemble_module, captured)

    def fake_add_record_group_on_canvas(canvas, *args, **kwargs):
        return canvas

    def capture_numeric_slot(
        slot_id: str,
        canvas_config,
        track_width_override,
        norm_factor_override,
    ) -> None:
        assert track_width_override is not None
        assert norm_factor_override is not None
        cfg = canvas_config.profile.config
        captured[slot_id] = (
            float(norm_factor_override) * float(canvas_config.radius),
            float(track_width_override),
        )
        captured["default_gc_width"] = (
            float(canvas_config.radius)
            * float(canvas_config.track_ratio)
            * float(cfg.canvas.circular.track_ratio_factors[str(canvas_config.length_param)][1])
        )
        captured["default_gap"] = max(1.0, 0.01 * float(canvas_config.radius))

    def fake_add_gc_content_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        gc_df,
        canvas_config,
        gc_config,
        slot,
    ):
        capture_numeric_slot(
            str(slot.group_id or "gc_content"),
            canvas_config,
            slot.track_width,
            slot.norm_factor,
        )
        return canvas

    def fake_add_gc_skew_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        gc_df,
        canvas_config,
        skew_config,
        slot,
    ):
        capture_numeric_slot(
            str(slot.group_id or "gc_skew"),
            canvas_config,
            slot.track_width,
            slot.norm_factor,
        )
        return canvas

    def fake_add_tick_group_on_canvas(canvas, *args, **kwargs):
        return canvas

    monkeypatch.setattr(circular_assemble_module, "add_record_group_on_canvas", fake_add_record_group_on_canvas)
    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        gc_content_content=fake_add_gc_content_group_on_canvas,
        gc_skew_content=fake_add_gc_skew_group_on_canvas,
    )
    monkeypatch.setattr(circular_assemble_module, "add_tick_group_on_canvas", fake_add_tick_group_on_canvas)
    monkeypatch.setattr(circular_assemble_module, "_definition_reserved_radius_px", lambda *args, **kwargs: 0.0)

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=[
                CircularTrackSlot(
                    id="ticks",
                    renderer="ticks",
                    params={"tick_label_layout": "tick_only"},
                ),
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(id="gc_content", renderer="dinucleotide_content", params={"nt": "GC"}),
                CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", params={"nt": "GC"}),
            ],
        ),
    )

    gc_center, gc_width = captured["gc_content"]  # type: ignore[misc]
    layout = captured["radial_layout"]

    assert 0.0 < gc_width <= float(captured["default_gc_width"]) + 1e-6
    assert 0.0 < captured["gc_skew"][1] <= float(captured["default_gc_width"]) + 1e-6  # type: ignore[index]
    assert captured["gc_content"][0] > captured["gc_skew"][0]  # type: ignore[index]
    assert layout.features is not None
    assert layout.ticks is not None
    assert layout.ticks.reserved_band_px.inner_px >= layout.features.all_band_px.outer_px - 1e-6
    assert (float(gc_center) - (0.5 * float(gc_width))) > 0.0


@pytest.mark.circular
def test_inside_order_places_axis_side_tracks_before_features(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": 'tuckin',
            "canvas.strandedness": True,
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, object] = {}
    _capture_resolved_radial_layout(monkeypatch, circular_assemble_module, captured)

    def capture_record_layout(canvas, gb_record, canvas_config, *args, **kwargs):
        return canvas

    monkeypatch.setattr(circular_assemble_module, "add_record_group_on_canvas", capture_record_layout)
    monkeypatch.setattr(circular_assemble_module, "add_tick_group_on_canvas", lambda *args, **kwargs: args[0])
    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        gc_content_content=lambda *args, **kwargs: args[0],
        gc_skew_content=lambda *args, **kwargs: args[0],
    )

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=[
                CircularTrackSlot(id="ticks", renderer="ticks"),
                CircularTrackSlot(id="gc_content", renderer="dinucleotide_content", params={"nt": "GC"}),
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", params={"nt": "GC"}),
            ],
        ),
    )

    layout = captured["radial_layout"]
    by_id = {slot.id: slot for slot in layout.slots}  # type: ignore[attr-defined]

    assert by_id["features"].reserved_width_px > by_id["features"].resolved_width_px
    assert by_id["ticks"].packing_band_px.center_px > by_id["gc_content"].packing_band_px.center_px
    assert by_id["gc_content"].packing_band_px.center_px > by_id["features"].packing_band_px.center_px
    assert by_id["features"].packing_band_px.center_px > by_id["gc_skew"].packing_band_px.center_px


@pytest.mark.circular
def test_order_only_gc_content_moves_feature_inward_instead_of_falling_back_outside(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_mjenmv_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": 'tuckin',
            "canvas.strandedness": True,
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, object] = {}
    _capture_resolved_radial_layout(monkeypatch, circular_assemble_module, captured)

    def capture_record_layout(canvas, gb_record, canvas_config, *args, **kwargs):
        return canvas

    monkeypatch.setattr(circular_assemble_module, "add_record_group_on_canvas", capture_record_layout)
    monkeypatch.setattr(circular_assemble_module, "add_tick_group_on_canvas", lambda *args, **kwargs: args[0])
    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        gc_content_content=lambda *args, **kwargs: args[0],
        gc_skew_content=lambda *args, **kwargs: args[0],
    )

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=[
                CircularTrackSlot(id="gc_content", renderer="dinucleotide_content", params={"nt": "GC"}),
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", params={"nt": "GC"}),
                CircularTrackSlot(id="ticks", renderer="ticks"),
            ],
        ),
    )

    layout = captured["radial_layout"]
    by_id = {slot.id: slot for slot in layout.slots}  # type: ignore[attr-defined]
    assert by_id["gc_content"].packing_band_px.center_px > by_id["features"].packing_band_px.center_px
    assert by_id["features"].packing_band_px.center_px > by_id["gc_skew"].packing_band_px.center_px
    assert by_id["gc_skew"].packing_band_px.center_px > by_id["ticks"].packing_band_px.center_px


@pytest.mark.circular
def test_order_only_numeric_before_ticks_reserves_inner_numeric_space(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_edl933_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": 'tuckin',
            "canvas.strandedness": True,
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, object] = {}
    _capture_resolved_radial_layout(monkeypatch, circular_assemble_module, captured)

    def capture_layout(canvas, *args, **kwargs):
        return canvas

    def passthrough(canvas, *args, **kwargs):
        return canvas

    monkeypatch.setattr(circular_assemble_module, "add_record_group_on_canvas", capture_layout)
    monkeypatch.setattr(circular_assemble_module, "add_tick_group_on_canvas", capture_layout)
    patch_series_groups(monkeypatch, circular_assemble_module, gc_content_content=passthrough, gc_skew_content=passthrough)

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=[
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(id="gc_content", renderer="dinucleotide_content", params={"nt": "GC"}),
                CircularTrackSlot(id="ticks", renderer="ticks"),
                CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", params={"nt": "GC"}),
            ],
        ),
    )

    layout = captured["radial_layout"]
    by_id = {slot.id: slot for slot in layout.slots}  # type: ignore[attr-defined]

    assert not by_id["ticks"].explicit_anchor
    assert by_id["features"].packing_band_px.center_px > by_id["gc_content"].packing_band_px.center_px
    assert by_id["gc_content"].packing_band_px.center_px > by_id["ticks"].packing_band_px.center_px
    assert by_id["ticks"].packing_band_px.center_px > by_id["gc_skew"].packing_band_px.center_px


@pytest.mark.circular
def test_inside_auto_stack_compresses_numeric_tracks_to_preserve_ticks(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # An explicit center_reserved_radius still narrows the inside rows (DF-D05).
    layout = _capture_circular_radial_layout(
        monkeypatch,
        track_type="tuckin",
        input_filename="EDL933.gbk",
        center_reserved_radius=EDL933_CENTER_RESERVED_RADIUS,
        circular_track_slots=[
            CircularTrackSlot(id="features", renderer="features"),
            CircularTrackSlot(id="ticks", renderer="ticks"),
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content", params={"nt": "GC"}),
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", params={"nt": "GC"}),
            CircularTrackSlot(id="gc_skew_2", renderer="dinucleotide_skew", params={"nt": "AT"}),
        ],
    )

    by_id = {slot.id: slot for slot in layout.slots}  # type: ignore[attr-defined]

    assert not by_id["ticks"].compressed
    assert by_id["gc_content"].compressed
    assert by_id["gc_skew"].compressed
    assert by_id["gc_skew_2"].compressed
    assert by_id["gc_content"].resolved_width_px < by_id["gc_content"].requested_width_px
    assert by_id["gc_skew"].resolved_width_px < by_id["gc_skew"].requested_width_px
    assert by_id["gc_skew_2"].resolved_width_px == pytest.approx(by_id["gc_skew"].resolved_width_px)
    assert by_id["features"].packing_band_px.center_px > by_id["ticks"].packing_band_px.center_px
    assert by_id["ticks"].packing_band_px.center_px > by_id["gc_content"].packing_band_px.center_px
    assert by_id["gc_content"].packing_band_px.center_px > by_id["gc_skew"].packing_band_px.center_px
    assert by_id["gc_skew"].packing_band_px.center_px > by_id["gc_skew_2"].packing_band_px.center_px


@pytest.mark.circular
def test_inside_movable_stack_reflows_preferred_numeric_tracks_after_features(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    layout = _capture_circular_radial_layout(
        monkeypatch,
        track_type="tuckin",
        input_filename="EDL933.gbk",
        center_reserved_radius=EDL933_CENTER_RESERVED_RADIUS,
        circular_track_slots=[
            CircularTrackSlot(id="features", renderer="features"),
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content", params={"nt": "GC"}),
            CircularTrackSlot(id="ticks", renderer="ticks"),
            CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", params={"nt": "GC"}),
            CircularTrackSlot(id="gc_skew_2", renderer="dinucleotide_skew", params={"nt": "AT"}),
        ],
    )

    by_id = {slot.id: slot for slot in layout.slots}  # type: ignore[attr-defined]

    assert by_id["features"].packing_band_px.center_px > by_id["gc_content"].packing_band_px.center_px
    assert by_id["gc_content"].packing_band_px.center_px > by_id["ticks"].packing_band_px.center_px
    assert by_id["ticks"].packing_band_px.center_px > by_id["gc_skew"].packing_band_px.center_px
    assert by_id["gc_skew"].packing_band_px.center_px > by_id["gc_skew_2"].packing_band_px.center_px
    assert by_id["gc_content"].compressed
    assert by_id["gc_skew"].compressed
    assert by_id["gc_skew_2"].compressed


@pytest.mark.circular
def test_default_custom_slots_with_depth_use_outer_to_inner_numeric_lanes(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_record()
    config_dict = _base_config(track_type="middle")
    default_colors = load_default_colors("", palette="default")
    depth_table = _depth_table(str(record.id))
    captured: dict[str, tuple[float, float]] = {}

    capture_numeric_slot = make_numeric_slot_geometry_capture(captured)

    fake_add_depth_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, "depth")

    fake_add_gc_content_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_content')

    fake_add_gc_skew_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_skew')

    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        depth_content=fake_add_depth_group_on_canvas,
        gc_content_content=fake_add_gc_content_group_on_canvas,
        gc_skew_content=fake_add_gc_skew_group_on_canvas,
    )

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            depth_table=depth_table,
            window=100,
            step=100,
            circular_track_slots=default_circular_track_slots(show_depth=True, show_gc=True, show_skew=True),
        ),
    )

    assert captured["depth"][0] > captured["gc_content"][0] > captured["gc_skew"][0]
    assert captured["depth"][1] < captured["gc_content"][1]
    assert captured["gc_content"][1] > 0
    assert captured["gc_skew"][1] > 0


@pytest.mark.circular
def test_custom_duplicate_skew_with_depth_tuckin_avoids_definition(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Rule L: the inside rows move outward, then narrow (not below the floor), until the definition's band clears
    them."""

    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_record()
    config_dict = _base_config(track_type="tuckin")
    default_colors = load_default_colors("", palette="default")
    depth_table = _depth_table(str(record.id))
    captured: dict[str, tuple[float, float] | float] = {}

    capture_numeric_slot = make_numeric_slot_geometry_capture(captured)

    fake_add_depth_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, "depth")

    fake_add_gc_content_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_content')

    def fake_add_gc_skew_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        gc_df,
        canvas_config,
        skew_config,
        slot,
    ):
        capture_numeric_slot(str(slot.group_id or "gc_skew"), canvas_config, slot.track_width, slot.norm_factor)
        if "definition_reserved" not in captured:
            captured["definition_reserved"] = circular_assemble_module._definition_reserved_radius_px(
                circular_assemble_module.definition_record_facts(gb_record),
                canvas_config.geometry(),
                None,
                None,
                cfg=canvas_config.profile.config,
                plot_title=None,
                definition_profile="full",
            )
        return canvas

    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        depth_content=fake_add_depth_group_on_canvas,
        gc_content_content=fake_add_gc_content_group_on_canvas,
        gc_skew_content=fake_add_gc_skew_group_on_canvas,
    )

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            depth_table=depth_table,
            window=100,
            step=100,
            circular_track_slots=[
                *default_circular_track_slots(show_depth=True, show_gc=True, show_skew=True),
                "at_skew:dinucleotide_skew@nt=AT,w=20px,side=outside",
            ],
        ),
    )

    definition_reserved = float(captured["definition_reserved"])
    for slot_id in ("depth", "gc_content", "gc_skew", "at_skew"):
        center_px, width_px = captured[slot_id]  # type: ignore[misc]
        assert center_px - (0.5 * width_px) >= definition_reserved - 1e-6


@pytest.mark.circular
def test_api_circular_track_slots_render_duplicate_dinucleotide_skew_slots() -> None:
    record = _load_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": False,
            "canvas.show_skew": False,
        },
    )
    default_colors = load_default_colors("", palette="default")

    canvas = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="right",
            circular_track_slots=[
                CircularTrackSlot(id="features", renderer="features"),
                "ticks:ticks",
                "gc_skew:dinucleotide_skew@nt=GC,w=20px",
                "at_skew:dinucleotide_skew@nt=AT,w=20px",
            ],
        ),
    )
    svg_text = canvas.tostring()

    assert 'data-gbdraw-slot-id="gc_skew"' in svg_text
    assert 'data-gbdraw-slot-id="at_skew"' in svg_text
    assert "GC skew" in svg_text
    assert "AT skew" in svg_text


@pytest.mark.circular
def test_api_circular_dinucleotide_skew_slot_uses_custom_colors_and_legend() -> None:
    record = _load_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
        },
    )
    default_colors = load_default_colors("", palette="default")

    canvas = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="right",
            circular_track_slots=[
                CircularTrackSlot(id="features", renderer="features"),
                "ticks:ticks",
                "gc_skew:dinucleotide_skew@nt=GC,w=20px",
                "at_skew:dinucleotide_skew@nt=AT,w=20px,positive_color=tomato,negative_color=#2a9d8f,legend_label=AT skew",
            ],
        ),
    )
    svg_text = canvas.tostring()
    at_skew = _svg_group_fragment(svg_text, "at_skew")
    gc_skew = _svg_group_fragment(svg_text, "gc_skew")
    default_skew_high = default_colors.loc[default_colors["feature_type"] == "skew_high", "color"].iloc[0]
    default_skew_low = default_colors.loc[default_colors["feature_type"] == "skew_low", "color"].iloc[0]

    assert 'fill="#FF6347"' in at_skew
    assert 'fill="#2a9d8f"' in at_skew
    assert f'fill="{default_skew_high}"' in gc_skew
    assert f'fill="{default_skew_low}"' in gc_skew
    assert "AT skew (+)" in svg_text
    assert "AT skew (-)" in svg_text
    assert svg_text.count('fill="#FF6347"') >= 2
    assert svg_text.count('fill="#2a9d8f"') >= 2


def test_api_circular_dinucleotide_skew_slot_rejects_invalid_custom_color() -> None:
    record = _load_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
        },
    )
    default_colors = load_default_colors("", palette="default")

    with pytest.raises(ValidationError, match="Unknown color name"):
        assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=GbdrawConfig.from_dict(config_dict),
                default_colors=default_colors,
                selected_features_set=SELECTED_FEATURES,
                legend="none",
                circular_track_slots=[
                    CircularTrackSlot(id="features", renderer="features"),
                    "at_skew:dinucleotide_skew@nt=AT,positive_color=not-a-color",
                ],
            ),
        )


@pytest.mark.circular
def test_api_circular_track_slots_distribute_extra_dinucleotide_slots_evenly(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_edl933_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": 'middle',
            "canvas.strandedness": True,
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, tuple[float, float]] = {}

    capture_numeric_slot = make_numeric_slot_geometry_capture(captured)

    fake_add_gc_content_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_content')

    fake_add_gc_skew_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_skew')

    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        gc_content_content=fake_add_gc_content_group_on_canvas,
        gc_skew_content=fake_add_gc_skew_group_on_canvas,
    )

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            window=1000,
            step=1000,
            circular_track_slots=[
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(
                    id="ticks",
                    renderer="ticks",
                    params={"tick_label_layout": "label_out_tick_in"},
                ),
                "gc_content:dinucleotide_content@nt=GC,side=outside",
                "gc_skew:dinucleotide_skew@nt=GC,side=outside",
                "gc_skew_2:dinucleotide_skew@nt=AT,side=outside",
            ],
        ),
    )

    assert set(captured) == {"gc_content", "gc_skew", "gc_skew_2"}
    annuli = {
        slot_id: (center_px - (0.5 * width_px), center_px + (0.5 * width_px))
        for slot_id, (center_px, width_px) in captured.items()
    }
    widths = [captured[slot_id][1] for slot_id in ("gc_content", "gc_skew", "gc_skew_2")]
    ordered_annuli = sorted(annuli.values(), key=lambda item: item[0])

    assert min(widths) > 30.0
    for previous, current in zip(ordered_annuli, ordered_annuli[1:]):
        assert current[0] >= previous[1] - 1e-6


@pytest.mark.circular
def test_api_explicit_inside_duplicate_dinucleotide_skew_places_when_space_is_reserved(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_edl933_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.circular.track_type": 'tuckin',
            "canvas.strandedness": True,
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, object] = {}
    _capture_resolved_radial_layout(monkeypatch, circular_assemble_module, captured)

    def capture_numeric_slot(
        slot_id: str,
        canvas_config,
        track_width_override,
        norm_factor_override,
    ) -> None:
        assert track_width_override is not None
        assert norm_factor_override is not None
        captured[slot_id] = (
            float(norm_factor_override) * float(canvas_config.radius),
            float(track_width_override),
        )

    def fake_add_record_group_on_canvas(canvas, *args, **kwargs):
        return canvas

    def fake_add_tick_group_on_canvas(canvas, *args, **kwargs):
        return canvas

    fake_add_gc_content_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_content')

    fake_add_gc_skew_group_on_canvas = make_numeric_slot_capture(capture_numeric_slot, 'gc_skew')

    monkeypatch.setattr(circular_assemble_module, "add_record_group_on_canvas", fake_add_record_group_on_canvas)
    monkeypatch.setattr(circular_assemble_module, "add_tick_group_on_canvas", fake_add_tick_group_on_canvas)
    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        gc_content_content=fake_add_gc_content_group_on_canvas,
        gc_skew_content=fake_add_gc_skew_group_on_canvas,
    )

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            window=1000,
            step=1000,
            circular_track_slots=[
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(
                    id="ticks",
                    renderer="ticks",
                    side="outside",
                    params={"tick_label_layout": "tick_only"},
                ),
                CircularTrackSlot(id="gc_content", renderer="dinucleotide_content", params={"nt": "GC"}),
                CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", params={"nt": "GC"}),
                "gc_skew_2:dinucleotide_skew@nt=AT,side=inside",
            ],
        ),
    )

    assert {"gc_content", "gc_skew", "gc_skew_2"} <= set(captured)
    layout = captured["radial_layout"]
    by_id = {slot.id: slot for slot in layout.slots}  # type: ignore[attr-defined]
    assert by_id["gc_skew_2"].packing_band_px is not None


@pytest.mark.circular
def test_api_circular_track_slots_distribute_repeated_depth_slots_evenly(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_edl933_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": False,
            "canvas.show_skew": False,
            "canvas.circular.track_type": 'middle',
            "canvas.strandedness": True,
        },
    )
    default_colors = load_default_colors("", palette="default")
    depth_table = _depth_table(str(record.id))
    captured: dict[str, tuple[float, float]] = {}

    def fake_add_depth_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        depth_df,
        canvas_config,
        depth_config,
        slot,
    ):
        assert slot.track_width is not None
        assert slot.norm_factor is not None
        captured[str(slot.group_id or "depth")] = (
            float(slot.norm_factor) * float(canvas_config.radius),
            float(slot.track_width),
        )
        return canvas

    patch_series_groups(monkeypatch, circular_assemble_module, depth_content=fake_add_depth_group_on_canvas)

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            depth_table=depth_table,
            window=1000,
            step=1000,
            circular_track_slots=[
                "depth:depth",
                "depth_2:depth",
                "depth_3:depth",
            ],
        ),
    )

    assert set(captured) == {"depth", "depth_2", "depth_3"}
    annuli = {
        slot_id: (center_px - (0.5 * width_px), center_px + (0.5 * width_px))
        for slot_id, (center_px, width_px) in captured.items()
    }
    widths = [captured[slot_id][1] for slot_id in ("depth", "depth_2", "depth_3")]
    gaps = [
        annuli["depth"][0] - annuli["depth_2"][1],
        annuli["depth_2"][0] - annuli["depth_3"][1],
    ]

    assert min(widths) > 20.0
    assert widths[0] == pytest.approx(widths[1])
    assert widths[1] == pytest.approx(widths[2])
    assert gaps[0] == pytest.approx(gaps[1])


@pytest.mark.circular
def test_slot_mode_draws_axis_when_ticks_are_disabled() -> None:
    record = _load_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": False,
            "canvas.show_skew": False,
        },
    )
    default_colors = load_default_colors("", palette="default")

    canvas = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=[CircularTrackSlot(id="ticks", renderer="ticks", enabled=False)],
        ),
    )

    assert 'id="Axis"' in canvas.tostring()


@pytest.mark.circular
def test_hidden_implicit_scale_omits_tick_slot_but_keeps_axis_and_numeric_tracks() -> None:
    record = _load_record()
    config_dict = modify_config_dict(
        _base_config(track_type="middle"),
        {
            "objects.scale.show": False,
            "objects.gc_content.mode": "percent",
        },
    )

    canvas = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=load_default_colors("", palette="default"),
            selected_features_set=SELECTED_FEATURES,
            legend="none",
        ),
    )
    svg = canvas.tostring()
    renderers = {
        slot["renderer"]
        for slot in canvas._gbdraw_track_slot_geometry["records"][0]["slots"]
    }

    assert 'id="Axis"' in svg
    assert 'data-gbdraw-slot-renderer="ticks"' not in svg
    # The GC content slot group keeps its axis group.
    gc_content_groups = [
        element
        for element in ET.fromstring(svg).iter()
        if element.attrib.get("data-gbdraw-slot-renderer") == "dinucleotide_content"
    ]
    assert len(gc_content_groups) == 1
    assert any(child.tag.rsplit("}", 1)[-1] == "g" for child in gc_content_groups[0])
    assert "ticks" not in renderers
    assert {"dinucleotide_content", "dinucleotide_skew"} <= renderers


@pytest.mark.parametrize(
    ("slots", "expect_ticks"),
    [
        (["features:features", "ticks:ticks"], True),
        (["features:features"], False),
        (
            [
                "features:features",
                CircularTrackSlot(id="ticks", renderer="ticks", enabled=False),
            ],
            False,
        ),
    ],
)
@pytest.mark.circular
def test_hidden_scale_defers_to_explicit_tick_slots(
    slots: list[str | CircularTrackSlot],
    expect_ticks: bool,
) -> None:
    record = _load_record()
    config_dict = modify_config_dict(
        _base_config(track_type="middle"),
        {"objects.scale.show": False},
    )

    canvas = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=load_default_colors("", palette="default"),
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=slots,
        ),
    )
    svg = canvas.tostring()
    renderers = [
        slot["renderer"]
        for slot in canvas._gbdraw_track_slot_geometry["records"][0]["slots"]
    ]

    assert ("ticks" in renderers) is expect_ticks
    assert ('data-gbdraw-slot-renderer="ticks"' in svg) is expect_ticks
    assert 'id="Axis"' in svg


@pytest.mark.circular
def test_slot_mode_tick_radius_does_not_move_axis(monkeypatch: pytest.MonkeyPatch) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _load_record()
    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "labels.circular.scope": "none",
            "canvas.show_gc": False,
            "canvas.show_skew": False,
        },
    )
    default_colors = load_default_colors("", palette="default")
    captured: dict[str, float | None] = {}

    def fake_add_tick_group_on_canvas(
        canvas,
        gb_record,
        canvas_config,
        *,
        radius_override=None,
        label_side="legacy",
        tick_side="legacy",
        tick_length_px=None,
        track_preset=None,
        **kwargs,
    ):
        captured["tick_radius"] = radius_override
        return canvas

    monkeypatch.setattr(circular_assemble_module, "add_tick_group_on_canvas", fake_add_tick_group_on_canvas)

    canvas = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=GbdrawConfig.from_dict(config_dict),
            default_colors=default_colors,
            selected_features_set=SELECTED_FEATURES,
            legend="none",
            circular_track_slots=["ticks:ticks@r=250px,w=12px,tick_label_layout=tick_only"],
        ),
    )

    assert captured["tick_radius"] == pytest.approx(250.0)
    assert _axis_circle_radius(canvas.tostring()) == pytest.approx(390.0)


def test_cli_circular_track_order_forwards_slots(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    record = _load_record()
    captured: dict[str, object] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda paths, **_kwargs: [record])
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)

    def fake_assemble(*args, **kwargs):
        captured["circular_track_slots"] = kwargs["options"].tracks.circular_track_slots
        return Drawing(filename=str(tmp_path / "dummy.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_assemble)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--circular_track_order",
            "features,ticks,gc_skew",
            "--nt",
            "AT",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    slots = captured["circular_track_slots"]
    assert slots is not None
    assert [slot.id for slot in slots] == ["features", "ticks", "gc_skew"]
    assert slots[2].renderer == "dinucleotide_skew"
    assert slots[2].params["nt"] == "AT"


@pytest.mark.parametrize(
    ("track_args", "expect_ticks", "expect_warning"),
    [
        (["--circular_track_order", "features,ticks"], True, True),
        (["--circular_track_order", "features"], False, False),
        (
            [
                "--circular_track_slot",
                "features:features",
                "--circular_track_slot",
                "ticks:ticks@enabled=false",
            ],
            False,
            False,
        ),
    ],
)
def test_cli_hidden_scale_preserves_explicit_tick_slot_authority(
    track_args: list[str],
    expect_ticks: bool,
    expect_warning: bool,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    caplog: pytest.LogCaptureFixture,
    stub_typed_request_export,
) -> None:
    record = _load_record()
    captured: dict[str, object] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda paths, **_kwargs: [record])
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)

    def fake_assemble(*args, **kwargs):
        options = kwargs["options"]
        captured["config"] = options.config
        captured["slots"] = options.tracks.circular_track_slots
        return Drawing(filename=str(tmp_path / "dummy.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_assemble)

    with caplog.at_level("WARNING"):
        circular_cli_module.circular_main(
            [
                "--gbk",
                "dummy.gb",
                "--hide_scale",
                *track_args,
                "--format",
                "svg",
                "-o",
                str(tmp_path / "out"),
            ]
        )

    config = captured["config"]
    slots = captured["slots"]
    assert isinstance(config, GbdrawConfig)
    assert config.objects.scale.show is False
    assert isinstance(slots, list)
    assert (
        any(slot.enabled and slot.renderer == "ticks" for slot in slots)
        is expect_ticks
    )
    assert (
        "--hide_scale does not suppress an enabled ticks slot" in caplog.text
    ) is expect_warning


def test_cli_circular_track_slot_forwards_typed_slots(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    record = _load_record()
    captured: dict[str, object] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda paths, **_kwargs: [record])
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)

    def fake_assemble(*args, **kwargs):
        captured["circular_track_slots"] = kwargs["options"].tracks.circular_track_slots
        return Drawing(filename=str(tmp_path / "dummy.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_assemble)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--circular_track_slot",
            "features:features",
            "--circular_track_slot",
            "at_skew:dinucleotide_skew@nt=AT,w=24px",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    slots = captured["circular_track_slots"]
    assert isinstance(slots, list)
    assert all(isinstance(slot, CircularTrackSlot) for slot in slots)
    assert [(slot.id, slot.renderer) for slot in slots] == [
        ("features", "features"),
        ("at_skew", "dinucleotide_skew"),
    ]
    assert slots[1].width == ScalarSpec(24.0, "px")
    assert slots[1].params == {"nt": "AT"}


def test_cli_circular_track_axis_index_forwards_value(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    record = _load_record()
    captured: dict[str, object] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda paths, **_kwargs: [record])
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)

    def fake_assemble(*args, **kwargs):
        captured["circular_track_axis_index"] = (
            kwargs["options"].tracks.circular_track_axis_index
        )
        return Drawing(filename=str(tmp_path / "dummy.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_assemble)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--circular_track_axis_index",
            "1",
            "--circular_track_slot",
            "ticks:ticks",
            "--circular_track_slot",
            "gc_skew:dinucleotide_skew",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert captured["circular_track_axis_index"] == 1


def test_center_reserved_radius_overrides_radial_definition_band(monkeypatch: pytest.MonkeyPatch) -> None:
    layout = _capture_circular_radial_layout(
        monkeypatch,
        track_type="tuckin",
        center_reserved_radius=42.0,
    )

    assert layout.definition_reserved_band_px is not None
    assert layout.definition_reserved_band_px.inner_px == pytest.approx(0.0)
    assert layout.definition_reserved_band_px.outer_px == pytest.approx(42.0)


def test_cli_center_reserved_radius_forwards_value(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    record = _load_record()
    captured: dict[str, object] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda paths, **_kwargs: [record])
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)

    def fake_assemble(*args, **kwargs):
        captured["center_reserved_radius"] = (
            kwargs["options"].tracks.center_reserved_radius
        )
        return Drawing(filename=str(tmp_path / "dummy.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_assemble)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--center_reserved_radius",
            "48",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert captured["center_reserved_radius"] == pytest.approx(48.0)


# The Web "Reset to <preset>" stacks as CLI slots: feature lane and axis index.
_WEB_PRESET_FEATURE_LANES = {"tuckin": ("inside", 0), "middle": ("split", 0), "spreadout": ("outside", 1)}


def _web_preset_stack(track_type: str, **radius: str) -> tuple[list[str], int]:
    lane, axis_index = _WEB_PRESET_FEATURE_LANES[track_type]
    rows = {
        "features": f"features:features@lane_direction={lane}",
        "ticks": "ticks:ticks@side=inside,tick_label_layout=label_in_tick_out",
        "gc_content": "gc_content:dinucleotide_content@side=inside",
        "gc_skew": "gc_skew:dinucleotide_skew@side=inside",
    }
    return [
        f"{spec},r={radius[slot_id]}" if slot_id in radius else spec for slot_id, spec in rows.items()
    ], axis_index


def _web_preset_layout(
    monkeypatch: pytest.MonkeyPatch,
    track_type: str,
    input_filename: str = "HmmtDNA.gbk",
    **radius: str,
):
    slots, axis_index = _web_preset_stack(track_type, **radius)
    layout = _capture_circular_radial_layout(
        monkeypatch,
        track_type=track_type,
        circular_track_slots=slots,
        circular_track_axis_index=axis_index,
        input_filename=input_filename,
    )
    monkeypatch.undo()
    return layout


@cache
def _auto_preset_layout(track_type: str, input_filename: str):
    """The Web preset stack with no radius typed: one read-only (frozen) layout per track type and input."""

    with pytest.MonkeyPatch.context() as monkeypatch:
        return _web_preset_layout(monkeypatch, track_type, input_filename)


@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
@pytest.mark.parametrize(("slot_id", "radius"), [("gc_content", 0.6), ("gc_skew", 0.45)])
def test_pinned_numeric_row_keeps_unpinned_rows_above_it_in_stack_order(
    monkeypatch: pytest.MonkeyPatch,
    track_type: str,
    slot_id: str,
    radius: float,
) -> None:
    # TK-01: the rows above a pinned inside row pack between it and the axis.
    layout = _web_preset_layout(monkeypatch, track_type, **{slot_id: str(radius)})

    pinned = next(slot for slot in layout.slots if slot.id == slot_id)
    assert pinned.explicit_anchor
    assert pinned.anchor_radius_px == pytest.approx(radius * layout.axis.radius_px)
    inside = [slot for slot in layout.slots if slot.side == "inside"]
    assert [slot.id for slot in inside][-2:] == ["gc_content", "gc_skew"]
    assert inside[0].reserved_band_px.outer_px < layout.axis.radius_px
    for outer_slot, inner_slot in zip(inside, inside[1:]):
        assert inner_slot.reserved_band_px.outer_px <= outer_slot.reserved_band_px.inner_px + 1e-6


def _slot_geometry(layout) -> dict[str, tuple[float, ...]]:
    return {
        slot.id: (
            float(slot.anchor_radius_px),
            float(slot.resolved_width_px),
            *(
                edge
                for band in (slot.packing_band_px, slot.draw_band_px, slot.reserved_band_px)
                for edge in ((band.inner_px, band.outer_px) if band is not None else ())
            ),
        )
        for slot in layout.slots
    }


def test_preset_lane_rows_reflow_when_their_preset_anchors_leave_no_room(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # GX-19: a preset anchor is a preference. Here keeping gc_skew on its
    # preset lane leaves the ticks no room above the pinned feature row, so
    # gc_skew reflows with the Auto rows, as before.
    layout = _capture_circular_radial_layout(
        monkeypatch,
        track_type="tuckin",
        circular_track_slots=[
            "features:features@lane_direction=inside,r=0.6",
            "ticks:ticks@side=inside,tick_label_layout=label_in_tick_out",
            "gc_skew:dinucleotide_skew@side=inside,w=10px",
            "at_skew:dinucleotide_skew@side=inside,nt=AT",
        ],
        circular_track_axis_index=0,
    )

    inside = [slot for slot in layout.slots if slot.side == "inside" and slot.renderer != "features"]
    assert [slot.id for slot in inside] == ["ticks", "gc_skew", "at_skew"]
    for outer_slot, inner_slot in zip(inside, inside[1:]):
        assert inner_slot.reserved_band_px.outer_px <= outer_slot.reserved_band_px.inner_px + 1e-6


@pytest.mark.parametrize("input_filename", ["HmmtDNA.gbk", "MG1655.gbk"])
@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
def test_preset_stack_with_nothing_typed_matches_the_default_stack(
    monkeypatch: pytest.MonkeyPatch,
    input_filename: str,
    track_type: str,
) -> None:
    # GX-19: turning on "Use custom stack" without typing anything keeps the
    # default figure. On MG1655 the numeric rows used to pack under the ticks
    # instead of keeping their preset anchors.
    default = _capture_circular_radial_layout(monkeypatch, track_type=track_type, input_filename=input_filename)
    monkeypatch.undo()
    preset_stack = _auto_preset_layout(track_type, input_filename)

    observed = _slot_geometry(preset_stack)
    expected = _slot_geometry(default)
    assert observed.keys() == expected.keys()
    for key, geometry in expected.items():
        assert observed[key] == pytest.approx(geometry, abs=1e-6), key


@pytest.mark.parametrize("input_filename", ["HmmtDNA.gbk", "MG1655.gbk"])
@pytest.mark.parametrize("track_type", ["tuckin", "middle", "spreadout"])
@pytest.mark.parametrize("slot_id", ["features", "ticks", "gc_content", "gc_skew"])
def test_row_pinned_at_its_auto_radius_keeps_the_auto_layout(
    monkeypatch: pytest.MonkeyPatch,
    input_filename: str,
    track_type: str,
    slot_id: str,
) -> None:
    # GX-17: typing a row's Auto radius back gives the Auto layout, also where
    # Auto compressed the numeric rows (MG1655 Tuckin): a pinned row with an
    # Auto width compresses like Auto.
    auto = _auto_preset_layout(track_type, input_filename)
    auto_radius = next(slot for slot in auto.slots if slot.id == slot_id).anchor_radius_px

    pinned = _web_preset_layout(monkeypatch, track_type, input_filename, **{slot_id: f"{auto_radius!r}px"})

    observed = _slot_geometry(pinned)
    expected = _slot_geometry(auto)
    assert observed.keys() == expected.keys()
    for key, geometry in expected.items():
        assert observed[key] == pytest.approx(geometry, abs=1e-6), key



# OV-1710: a plot title changes only the center text. The HmmtDNA_ATskew
# Gallery stack (Middle) adds an AT skew row that the preset does not have.
_GALLERY_AT_SKEW_STACK = (
    "features:features@lane_direction=split",
    "gc_content:dinucleotide_content@side=inside,w=0.1",
    "gc_skew:dinucleotide_skew@side=inside,w=0.1",
    "a_skew_2:dinucleotide_skew@side=inside,w=0.1,nt=AT",
    "ticks:ticks@side=inside,tick_label_layout=label_in_tick_out",
)
_GALLERY_AT_SKEW_STACK_AUTO_WIDTH = tuple(spec.replace(",w=0.1", "") for spec in _GALLERY_AT_SKEW_STACK)


def _gallery_stack_layout(monkeypatch: pytest.MonkeyPatch, stack: tuple[str, ...], **kwargs: object):
    layout = _capture_circular_radial_layout(
        monkeypatch,
        track_type="middle",
        circular_track_slots=list(stack),
        circular_track_axis_index=0,
        **kwargs,
    )
    monkeypatch.undo()
    return layout


@pytest.mark.parametrize(
    "stack",
    [_GALLERY_AT_SKEW_STACK, _GALLERY_AT_SKEW_STACK_AUTO_WIDTH],
    ids=["explicit_width", "auto_width"],
)
def test_a_plot_title_does_not_move_the_inside_rows(
    monkeypatch: pytest.MonkeyPatch,
    stack: tuple[str, ...],
) -> None:
    # OV-1710: the title replaces the species lines with a shorter record
    # summary. The rows used to move to the preset lanes (explicit widths) or
    # widen toward the center (Auto widths) around the smaller definition.
    expected = _slot_geometry(_gallery_stack_layout(monkeypatch, stack))
    observed = _slot_geometry(_gallery_stack_layout(monkeypatch, stack, plot_title="Human mitochondrial genome"))

    assert observed.keys() == expected.keys()
    for key, geometry in expected.items():
        assert observed[key] == pytest.approx(geometry, abs=1e-6), key


def test_a_definition_that_cannot_fit_moves_no_row_with_or_without_a_title(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # DF-D02 (retires OV-1710's failure): a full definition that no wrap clears
    # is drawn over the rows; the rows stay where a short definition leaves them.
    overrides = {"objects.definition.circular.font_size": 30}
    species = "Homo sapiens " * 6
    expected = _slot_geometry(_gallery_stack_layout(monkeypatch, _GALLERY_AT_SKEW_STACK))
    for plot_title in (None, "Human mitochondrial genome"):
        layout = _gallery_stack_layout(
            monkeypatch,
            _GALLERY_AT_SKEW_STACK,
            config_overrides=overrides,
            species=species,
            plot_title=plot_title,
        )
        assert_nested_approx(_slot_geometry(layout), expected)


def test_a_definition_that_needs_more_room_still_bounds_the_gallery_stack(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # OV-1710: the rows stay above a reservation that fits, and one that leaves
    # the explicit-width rows no room fails and names the reservation.
    reserved_px = 180.0
    layout = _gallery_stack_layout(monkeypatch, _GALLERY_AT_SKEW_STACK, center_reserved_radius=reserved_px)
    inside = [slot for slot in layout.slots if slot.side == "inside"]
    assert inside
    assert all(slot.reserved_band_px.inner_px >= reserved_px - 1e-6 for slot in inside)

    with pytest.raises(ValidationError) as error:
        _gallery_stack_layout(monkeypatch, _GALLERY_AT_SKEW_STACK, center_reserved_radius=250.0)
    assert error.value.diagnostic["reason"] == "CENTER_RESERVED"


def _gallery_session_drawing(*edits: Callable[[dict[str, Any]], None]) -> tuple[dict[str, Any], str]:
    """The HmmtDNA_ATskew Gallery session drawn after ``edits``: its slot geometry and SVG."""

    from tempfile import TemporaryDirectory

    from tests.utils.session_files import read_session_payload, write_unchecked_session_file
    from gbdraw.api import load_session_document, materialize_session, session_to_request
    from gbdraw.api.session_compat import build_session_compatible_request_diagram
    from gbdraw.session import session_drawing_artifacts

    source = Path(__file__).parents[1] / "gbdraw" / "web" / "gallery" / "sessions" / "HmmtDNA_ATskew.gbdraw"
    session = read_session_payload(source)
    for edit in edits:
        edit(session)
    with TemporaryDirectory(prefix="gbdraw-gallery-stack-") as output_dir:
        session_path = Path(output_dir) / "session.gbdraw"
        write_unchecked_session_file(session_path, session)
        document = load_session_document(session_path)
        with materialize_session(document, output_directory=output_dir) as materialized:
            prepared = build_session_compatible_request_diagram(
                session_to_request(materialized),
                session_drawing_artifacts(document),
            )
    geometry = getattr(prepared.drawing, "_gbdraw_track_slot_geometry")
    return geometry, prepared.drawing.tostring()


def _with_plot_title(plot_title: str) -> Callable[[dict[str, Any]], None]:
    def edit(session: dict[str, Any]) -> None:
        options = session["drawings"][0]["renderRequest"]["diagramOptions"]
        options["plotTitle"] = plot_title
        options["output"]["plotTitlePosition"] = "top"

    return edit


def _on_a_two_record_canvas(session: dict[str, Any]) -> None:
    """The session's record twice, side by side on one Multi-Record Canvas: each draws the record summary."""

    import copy

    request = session["drawings"][0]["renderRequest"]
    first = request["records"][0]
    second = copy.deepcopy(first)
    second["recordKey"] = "record-2"
    second["source"]["resourceId"] = "record-2-genbank"
    session["resources"]["record-2-genbank"] = {
        **session["resources"][first["source"]["resourceId"]],
        "name": "record-2-genbank-HmmtDNA.gbk",
    }
    request["records"] = [first, second]
    request["grouping"] = "grid"
    request["layout"] = {
        "multiRecordSizeMode": "auto",
        "multiRecordMinRadiusRatio": 0.55,
        "multiRecordColumnGapRatio": 0.1,
        "multiRecordRowGapRatio": 0.05,
        "multiRecordPositions": ["#1@1", "#2@1"],
    }


def _with_auto_widths(session: dict[str, Any]) -> None:
    for slot in session["drawings"][0]["renderRequest"]["diagramOptions"]["tracks"]["circularTrackSlots"]:
        if slot["renderer"] in {"dinucleotide_content", "dinucleotide_skew"}:
            slot["width"] = None


def _with_default_stack(session: dict[str, Any]) -> None:
    tracks = session["drawings"][0]["renderRequest"]["diagramOptions"]["tracks"]
    tracks["circularTrackSlots"] = None
    tracks["circularTrackAxisIndex"] = None


def _tick_label_arcs(svg: str) -> list[tuple[float, float, float, str]]:
    """Each tick label's center angle, half width and half an em, in radians of its arc."""

    import math
    import xml.etree.ElementTree as ET

    from gbdraw.core.text import calculate_svg_bbox_dimensions

    root = ET.fromstring(svg)
    paths = {
        element.get("id"): element.get("d")
        for element in root.iter()
        if element.tag.endswith("path") and str(element.get("id", "")).startswith("circular_tick_label_path_")
    }
    labels = []
    for element in root.iter():
        if not element.tag.endswith("textPath"):
            continue
        path_id = next(value for key, value in element.attrib.items() if key.endswith("href")).lstrip("#")
        if path_id not in paths:
            continue
        numbers = [float(value) for value in re.findall(r"-?\d+(?:\.\d+)?(?:e-?\d+)?", paths[path_id])]
        start_x, start_y, radius = numbers[0], numbers[1], numbers[2]
        end_x, end_y = numbers[-2], numbers[-1]
        start, end = math.atan2(start_y, start_x), math.atan2(end_y, end_x)
        center = start + (((end - start) + math.pi) % (2.0 * math.pi) - math.pi) / 2.0
        font_size = float(element.get("font-size"))
        width_px, _height = calculate_svg_bbox_dimensions(element.text or "", element.get("font-family"), font_size)
        labels.append((center % (2.0 * math.pi), 0.5 * float(width_px) / radius, 0.5 * font_size / radius, element.text))
    return sorted(labels)


def test_a_plot_title_keeps_the_gallery_session_slots_and_readable_tick_labels() -> None:
    # OV-1710: the Owner saw the titled HmmtDNA_ATskew figure with the inside
    # rows far from the features and the 1 kbp labels running together.
    import math

    untitled, _svg = _gallery_session_drawing()
    titled, titled_svg = _gallery_session_drawing(_with_plot_title("Human mitochondrial genome"))

    assert titled["records"][0]["slots"] == untitled["records"][0]["slots"]
    labels = _tick_label_arcs(titled_svg)
    assert len(labels) > 3
    # Neighbouring labels keep at least half an em of arc between them.
    for (angle_a, half_a, space, text_a), (angle_b, half_b, _space, text_b) in zip(labels, labels[1:] + labels[:1]):
        gap = (angle_b - angle_a) % (2.0 * math.pi)
        assert gap - (half_a + half_b) >= space, (text_a, text_b)


@pytest.mark.parametrize(
    "stack_edits",
    [(), (_with_auto_widths,)],
    ids=["explicit_width", "auto_width"],
)
def test_a_multi_record_canvas_draws_the_gallery_stack_as_the_single_record_figure(
    stack_edits: tuple[Callable[[dict[str, Any]], None], ...],
) -> None:
    # OV-1711: each record of a Multi-Record Canvas draws only the record
    # summary. The stack, which adds an AT skew row, used to switch to the
    # preset lanes (explicit widths) or widen its Auto rows toward the center
    # around the smaller definition, so the tick labels ran together.
    single, _svg = _gallery_session_drawing(*stack_edits)
    canvas, _canvas_svg = _gallery_session_drawing(*stack_edits, _on_a_two_record_canvas)

    expected = single["records"][0]["slots"]
    assert [record["slots"] for record in canvas["records"]] == [expected, expected]


def test_the_default_stack_keeps_its_preset_lanes_on_a_multi_record_canvas() -> None:
    # OV-1711: only rows that pack follow the full definition; the preset's own
    # stack keeps its lanes around the drawn record summary (Vnig Gallery figure).
    # Rule L moves the lanes outward together, under the tick labels, keeping
    # their spacing and widths.
    canvas, _svg = _gallery_session_drawing(_with_default_stack, _on_a_two_record_canvas)

    for record in canvas["records"]:
        inside = {slot["slotId"]: slot for slot in record["slots"] if slot["side"] == "inside"}
        assert inside["gc_content"]["radiusFactor"] >= 0.75 - 1e-9
        assert inside["gc_content"]["radiusFactor"] - inside["gc_skew"]["radiusFactor"] == pytest.approx(0.20)
        assert not any(inside[slot_id]["compressed"] for slot_id in ("gc_content", "gc_skew"))
