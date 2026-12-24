"""Preset expansion for circular track layouts.

The public ``track_type`` value is treated as a preset name at this boundary.
Downstream layout code consumes explicit slot geometry/parameters rather than
branching on the legacy preset name.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Literal, Sequence, TypedDict, cast, get_args

from ...auto_sizes import circular_track_width_px, one_circle_track_ratio_factors
from ...canvas import CircularCanvasGeometry
from ...config.models import CircularCanvasConfig, GbdrawConfig
from ...tracks.circular import (
    CircularTickLabelLayoutByFeaturePlace,
    CircularTrackSlot,
    NUMERIC_CIRCULAR_TRACK_RENDERERS,
    SUPPORTED_CIRCULAR_TRACK_RENDERERS,
    _TICK_LABEL_LAYOUT_BY_FEATURE_PLACE,
    _internal_circular_track_slot,
    circular_feature_default_lane,
    circular_feature_side_for_lane,
    circular_slot_default_side,
    circular_tick_label_layout_for_place,
    circular_track_slots_with_axis_side,
    tick_label_layout_from_sides,
    tick_sides_for_tick_label_layout,
)
from ...tracks.scalars import ScalarSpec
from ...svg.circular_ticks import (
    get_circular_tick_label_radius_bounds,
    get_circular_tick_path_ratio_bounds,
)


CircularTrackPreset = Literal["tuckin", "middle", "spreadout"]
CircularFeatureLaneDirection = Literal["inside", "split", "outside"]

_VALID_PRESETS: frozenset[str] = frozenset(get_args(CircularTrackPreset))
_NUMERIC_PRESET_SLOT_IDS: frozenset[str] = frozenset({"depth", "gc_content", "gc_skew"})
_NON_NUMERIC_PRESET_SLOT_IDS: frozenset[str] = frozenset({"features", "ticks"})
_RENDERER_ALIASES: dict[str, str] = {
    "gc_content": "dinucleotide_content",
    "content": "dinucleotide_content",
    "gc_skew": "dinucleotide_skew",
    "skew": "dinucleotide_skew",
}


@dataclass(frozen=True)
class CircularPresetContext:
    cfg: GbdrawConfig
    geometry: CircularCanvasGeometry
    total_length: int
    strandedness: bool
    show_features: bool
    show_ticks: bool
    show_depth: bool
    show_gc: bool
    show_skew: bool
    # The canvas track ids of ``depth_track``, ``gc_track`` and ``skew_track``.
    track_ids: tuple[tuple[str, int], ...]
    dinucleotide: str = "GC"

    def track_id(self, name: str) -> int | None:
        """The track id of ``depth_track``, ``gc_track`` or ``skew_track``; ``None`` when not drawn."""

        return dict(self.track_ids).get(name)


@dataclass(frozen=True)
class CircularFeatureSlotDefaults:
    lane_direction: CircularFeatureLaneDirection
    radius: ScalarSpec | None
    width: ScalarSpec | None


@dataclass(frozen=True)
class CircularPresetRadialPlan:
    slots: tuple[CircularTrackSlot, ...]
    preferred_anchor_slot_ids: frozenset[str]


class CircularAutoSlotSizes(TypedDict):
    """The Auto sizes a Circular row asks for, as the Web shows them before Generate draws the row.

    ``widthPx`` is keyed by size class and renderer, and ``oneCircleWidthPx`` likewise for a drawing of
    records on one circle (``one_circle_track_ratio_factors``); ``ticksWidthPx`` by size class, preset and
    Separate Strands (``separate`` or ``combined``); ``presetNumericRowSides`` gives the side of each
    preset's depth, GC content and GC skew rows.
    """

    gapPx: float
    widthPx: dict[str, dict[str, float]]
    oneCircleWidthPx: dict[str, dict[str, float]]
    ticksWidthPx: dict[str, dict[str, dict[str, float]]]
    presetNumericRowSides: dict[str, dict[str, str]]


def normalize_circular_track_preset(raw: str | None) -> CircularTrackPreset:
    preset = str(raw or "tuckin").strip().lower()
    if preset not in _VALID_PRESETS:
        raise ValueError(
            "Circular track preset must be one of: tuckin, middle, spreadout"
        )
    return cast(CircularTrackPreset, preset)  # membership checked above


_FEATURE_LANE_DIRECTION_BY_PRESET: dict[CircularTrackPreset, CircularFeatureLaneDirection] = {
    "tuckin": "inside",
    "middle": "split",
    "spreadout": "outside",
}
_PRESET_BY_FEATURE_LANE_DIRECTION: dict[str, CircularTrackPreset] = {
    direction: preset for preset, direction in _FEATURE_LANE_DIRECTION_BY_PRESET.items()
}


class CircularTrackPresetTable(TypedDict):
    """The Circular track presets in menu order and the feature lane direction of each, and the tick label layout
    by place (the Web orients its ticks rows by it), for the Web."""

    presets: list[CircularTrackPreset]
    featureLaneDirection: dict[CircularTrackPreset, CircularFeatureLaneDirection]
    tickLabelLayoutByFeaturePlace: CircularTickLabelLayoutByFeaturePlace


def circular_feature_lane_direction_for_preset(
    preset: str | None,
) -> CircularFeatureLaneDirection:
    """The feature lane direction of a preset: the one owner of this mapping."""

    return _FEATURE_LANE_DIRECTION_BY_PRESET[normalize_circular_track_preset(preset)]


def circular_preset_for_feature_lane_direction(lane_direction: str | None) -> CircularTrackPreset:
    """The preset whose features take ``lane_direction``; ``tuckin`` for an unknown direction."""

    return _PRESET_BY_FEATURE_LANE_DIRECTION.get(str(lane_direction or "inside").strip().lower(), "tuckin")


def circular_track_preset_table() -> CircularTrackPresetTable:
    presets = list(get_args(CircularTrackPreset))
    return {
        "presets": presets,
        "featureLaneDirection": {
            preset: circular_feature_lane_direction_for_preset(preset) for preset in presets
        },
        "tickLabelLayoutByFeaturePlace": {**_TICK_LABEL_LAYOUT_BY_FEATURE_PLACE},
    }


def _scalar_factor(value: float) -> ScalarSpec:
    return ScalarSpec(float(value), "factor")


def _scalar_px(value: float) -> ScalarSpec:
    return ScalarSpec(float(value), "px")


def _normalized_renderer(raw: object) -> str:
    renderer = str(raw).strip().lower()
    return _RENDERER_ALIASES.get(renderer, renderer)


def _default_width_px(renderer: str, context: CircularPresetContext) -> float:
    return circular_track_width_px(
        renderer,
        radius=context.geometry.radius,
        track_ratio=context.geometry.track_ratio,
        factors=context.geometry.track_ratio_factors,
    )


def _numeric_slot(
    *,
    slot_id: str,
    renderer: str,
    preset: CircularTrackPreset,
    context: CircularPresetContext,
    params: dict[str, object] | None = None,
) -> CircularTrackSlot:
    track_id_key = {
        "depth": "depth_track",
        "gc_content": "gc_track",
        "gc_skew": "skew_track",
    }.get(slot_id)
    track_id = (
        context.track_id(track_id_key)
        if track_id_key is not None
        else None
    )
    length_param = str(context.geometry.length_param)
    radius = None
    if track_id is not None:
        radius = _scalar_factor(
            float(context.cfg.canvas.circular.track_dict[length_param][preset][str(track_id)])
        )
    return CircularTrackSlot(
        id=slot_id,
        renderer=renderer,
        side="inside",
        radius=radius,
        width=_scalar_px(_default_width_px(renderer, context)),
        inner_gap_px=max(1.0, 0.01 * float(context.geometry.radius)),
        outer_gap_px=max(1.0, 0.01 * float(context.geometry.radius)),
        params=dict(params or {}),
    )


def circular_feature_slot_defaults_for_preset(
    preset: str,
    context: CircularPresetContext,
) -> CircularFeatureSlotDefaults:
    normalized = normalize_circular_track_preset(preset)
    lane_direction = circular_feature_lane_direction_for_preset(normalized)
    return CircularFeatureSlotDefaults(
        lane_direction=lane_direction,
        radius=None,
        width=_scalar_px(_default_width_px("features", context)),
    )


def _tick_slot_for_preset(
    preset: CircularTrackPreset,
    context: CircularPresetContext,
) -> CircularTrackSlot:
    base_radius = float(context.geometry.radius)
    tick_inner_ratio, tick_outer_ratio = get_circular_tick_path_ratio_bounds(
        int(context.total_length),
        preset,
        bool(context.strandedness),
        length_threshold=int(context.cfg.labels.length_threshold.circular),
    )
    tick_inner_ratio, tick_outer_ratio = sorted((float(tick_inner_ratio), float(tick_outer_ratio)))
    placement_side = "inside" if tick_outer_ratio <= 1.0 else "outside"
    tick_side = placement_side
    label_side = "outside"
    if context.show_features and placement_side == "inside":
        # The preset's ticks row stands after its features row.
        label_side, tick_side = tick_sides_for_tick_label_layout(_TICK_LABEL_LAYOUT_BY_FEATURE_PLACE["after"])
    anchor_ratio = tick_outer_ratio if tick_side == "inside" else tick_inner_ratio
    tick_width_px = max(0.0, (tick_outer_ratio - tick_inner_ratio) * base_radius)

    if not (context.show_features and placement_side == "inside"):
        label_bounds = get_circular_tick_label_radius_bounds(
            center_radius_px=anchor_ratio * base_radius,
            total_len=int(context.total_length),
            track_type=preset,
            strandedness=bool(context.strandedness),
            font_size=float(context.cfg.objects.ticks.tick_labels.font_size),
            font_family=str(context.cfg.objects.text.font_family),
            manual_interval=context.cfg.objects.scale.interval,
            tick_width=float(context.cfg.objects.ticks.tick_width),
            tick_side=tick_side,
            tick_length_px=tick_width_px,
            length_reference_radius_px=base_radius,
            length_threshold=int(context.cfg.labels.length_threshold.circular),
        )
        if label_bounds is not None:
            label_center = (float(label_bounds[0]) + float(label_bounds[1])) / 2.0
            label_side = "inside" if label_center < (anchor_ratio * base_radius) else "outside"

    return CircularTrackSlot(
        id="ticks",
        renderer="ticks",
        side=placement_side,
        radius=None,
        width=_scalar_px(tick_width_px),
        inner_gap_px=max(1.0, 0.01 * base_radius),
        outer_gap_px=max(1.0, 0.01 * base_radius),
        params={
            "tick_label_layout": tick_label_layout_from_sides(label_side, tick_side),
            "preset": preset,
        },
    )


def circular_track_slots_for_preset(
    preset: str,
    context: CircularPresetContext,
) -> list[CircularTrackSlot]:
    normalized = normalize_circular_track_preset(preset)
    slots: list[CircularTrackSlot] = []
    nt = str(context.dinucleotide or "GC").upper()

    if context.show_features:
        feature_defaults = circular_feature_slot_defaults_for_preset(normalized, context)
        slots.append(
            CircularTrackSlot(
                id="features",
                renderer="features",
                side=circular_feature_side_for_lane(feature_defaults.lane_direction),
                radius=feature_defaults.radius,
                width=feature_defaults.width,
                inner_gap_px=max(1.0, 0.01 * float(context.geometry.radius)),
                outer_gap_px=max(1.0, 0.01 * float(context.geometry.radius)),
                params={
                    "lane_direction": feature_defaults.lane_direction,
                    "stack_preset": normalized,
                },
            )
        )
    if context.show_ticks:
        slots.append(_tick_slot_for_preset(normalized, context))
    if context.show_depth:
        slots.append(
            _numeric_slot(
                slot_id="depth",
                renderer="depth",
                preset=normalized,
                context=context,
            )
        )
    if context.show_gc:
        slots.append(
            _numeric_slot(
                slot_id="gc_content",
                renderer="dinucleotide_content",
                preset=normalized,
                context=context,
                params={"nt": nt},
            )
        )
    if context.show_skew:
        slots.append(
            _numeric_slot(
                slot_id="gc_skew",
                renderer="dinucleotide_skew",
                preset=normalized,
                context=context,
                params={"nt": nt},
            )
        )
    return slots


def circular_radial_plan_for_preset(
    preset: str,
    context: CircularPresetContext,
) -> CircularPresetRadialPlan:
    """The default stack: the preset's rows, its numeric rows on their preset lanes with an Auto width.

    The preset's width of a numeric row on a preset lane is an Auto width (``auto_compress``), as on a blank
    built-in slot of a user stack (``_overlay_slot_on_preset_lane``), so the layout tells a width the user typed
    (``compress`` off) from the preset's (OV-1853). The row keeps the lane as its radius, so it never reflows with
    the Auto rows (GX-19).
    """

    preset_slots = tuple(circular_track_slots_for_preset(preset, context))
    preferred_ids = frozenset(
        slot.id
        for slot in preset_slots
        if slot.renderer in {"depth", "dinucleotide_content", "dinucleotide_skew"}
        and slot.side == "inside"
        and slot.radius is not None
    )
    slots = tuple(
        _internal_circular_track_slot(slot, auto_compress=True) if slot.id in preferred_ids else slot
        for slot in preset_slots
    )
    return CircularPresetRadialPlan(
        slots=slots,
        preferred_anchor_slot_ids=preferred_ids,
    )


def _auto_widths_px(circular: CircularCanvasConfig, factors: Sequence[float]) -> dict[str, float]:
    """The Auto width of a row of each renderer at a size class's ``track_ratio_factors``."""
    return {
        renderer: circular_track_width_px(
            renderer, radius=circular.radius, track_ratio=circular.track_ratio, factors=factors
        )
        for renderer in sorted(SUPPORTED_CIRCULAR_TRACK_RENDERERS - {"ticks"})
    }


def circular_auto_slot_sizes(cfg: GbdrawConfig) -> CircularAutoSlotSizes:
    """Return the Auto width of each row, the default gaps and the preset rows' sides of ``cfg``.

    These are the sizes the preset slots and the radial layout start from. The layout can still
    narrow a width when the rows do not fit, and the radius of a row is the layout's own result, so
    neither is known before Generate (OV-1712).
    """

    circular = cfg.canvas.circular
    threshold = int(cfg.labels.length_threshold.circular)
    width_px: dict[str, dict[str, float]] = {}
    one_circle_width_px: dict[str, dict[str, float]] = {}
    one_circle_factors = one_circle_track_ratio_factors(circular.track_ratio_factors)
    ticks_width_px: dict[str, dict[str, dict[str, float]]] = {}
    gaps: set[float] = set()
    numeric_sides: dict[str, dict[str, str]] = {}
    # A record length of each size class: short below the threshold (determine_length_parameter).
    for size, total_length in (("short", threshold - 1), ("long", threshold)):
        geometry = CircularCanvasGeometry(
            radius=circular.radius,
            track_ratio=circular.track_ratio,
            length_param=size,
            track_ratio_factors=tuple(circular.track_ratio_factors[size]),
        )
        width_px[size] = _auto_widths_px(circular, geometry.track_ratio_factors)
        one_circle_width_px[size] = _auto_widths_px(circular, one_circle_factors[size])
        ticks_width_px[size] = {}
        for preset in sorted(_VALID_PRESETS):
            ticks_width_px[size][preset] = {}
            for strands, strandedness in (("combined", False), ("separate", True)):
                context = CircularPresetContext(
                    cfg=cfg,
                    geometry=geometry,
                    total_length=total_length,
                    strandedness=strandedness,
                    show_features=True,
                    show_ticks=True,
                    show_depth=True,
                    show_gc=True,
                    show_skew=True,
                    track_ids=(),
                )
                for slot in circular_track_slots_for_preset(preset, context):
                    gaps.update({float(slot.inner_gap_px or 0.0), float(slot.outer_gap_px or 0.0)})
                    if slot.id == "ticks" and slot.width is not None:
                        ticks_width_px[size][preset][strands] = float(slot.width.value)
                    if slot.id in _NUMERIC_PRESET_SLOT_IDS:
                        numeric_sides.setdefault(preset, {})[str(slot.id)] = str(slot.side)
    if len(gaps) != 1:
        raise ValueError(f"The preset rows have more than one default gap: {sorted(gaps)}")
    return CircularAutoSlotSizes(
        gapPx=gaps.pop(),
        widthPx=width_px,
        oneCircleWidthPx=one_circle_width_px,
        ticksWidthPx=ticks_width_px,
        presetNumericRowSides=numeric_sides,
    )


def _slot_uses_builtin_preset_lane(slot: CircularTrackSlot, renderer: str) -> bool:
    if renderer in NUMERIC_CIRCULAR_TRACK_RENDERERS:
        return str(slot.id) in _NUMERIC_PRESET_SLOT_IDS
    if renderer in {"features", "ticks"}:
        return str(slot.id) in _NON_NUMERIC_PRESET_SLOT_IDS
    return False


def _slot_is_blank_unmatched_numeric_duplicate(slot: CircularTrackSlot, renderer: str) -> bool:
    return (
        renderer in NUMERIC_CIRCULAR_TRACK_RENDERERS
        and str(slot.id) not in _NUMERIC_PRESET_SLOT_IDS
        and slot.enabled
        and slot.side is None
        and slot.radius is None
        and slot.width is None
        and slot.inner_gap_px is None
        and slot.outer_gap_px is None
    )


def _requested_slot_side(slot: CircularTrackSlot, renderer: str) -> str | None:
    if slot.side is not None:
        return str(slot.side).strip().lower()
    if renderer == "features":
        params = dict(slot.params or {})
        return circular_feature_side_for_lane(params.get("lane_direction", params.get("lanes")))
    return None


def _inherited_params_for_slot(
    slot: CircularTrackSlot,
    preset_slot: CircularTrackSlot | None,
) -> dict[str, object]:
    inherited = dict(preset_slot.params or {}) if preset_slot is not None else {}
    explicit = dict(slot.params or {})

    # Programmatic callers may still use accepted aliases. Do not let an
    # inherited canonical key hide an explicit alias supplied by the caller.
    if "lanes" in explicit and "lane_direction" not in explicit:
        inherited.pop("lane_direction", None)
    if "dinucleotide" in explicit and "nt" not in explicit:
        inherited.pop("nt", None)
    # An explicit side sets the lane it implies (inside, outside, or split for
    # overlay), so the preset's lane never conflicts with it (OV-1326).
    if slot.side is not None and not {"lane_direction", "lanes"} & explicit.keys():
        inherited.pop("lane_direction", None)
        inherited.pop("lanes", None)

    inherited.update(explicit)
    return inherited


def _inherited_width_for_renderer(
    renderer: str,
    params_slot: CircularTrackSlot | None,
    context: CircularPresetContext,
) -> ScalarSpec | None:
    if renderer == "features":
        return _scalar_px(_default_width_px("features", context))
    if renderer in NUMERIC_CIRCULAR_TRACK_RENDERERS:
        return None
    if params_slot is not None:
        return params_slot.width
    return None


def _overlay_slot_on_preset_lane(
    slot: CircularTrackSlot,
    *,
    renderer: str,
    geometry_slot: CircularTrackSlot | None,
    params_slot: CircularTrackSlot | None,
    context: CircularPresetContext,
) -> CircularTrackSlot:
    params = _inherited_params_for_slot(slot, params_slot)
    side = slot.side
    if side is None and not (
        renderer == "features"
        and ("lane_direction" in params or "lanes" in params)
    ):
        side = geometry_slot.side if geometry_slot is not None else None
    auto_compress = (
        renderer in NUMERIC_CIRCULAR_TRACK_RENDERERS
        and slot.radius is None
        and slot.width is None
        and str(side or "inside").strip().lower() == "inside"
    )
    preferred_anchor_radius = (
        geometry_slot.radius
        if (
        renderer in NUMERIC_CIRCULAR_TRACK_RENDERERS
        and slot.radius is None
        and geometry_slot is not None
        and geometry_slot.radius is not None
        and str(side or "inside").strip().lower() == "inside"
        )
        else None
    )
    overlaid = replace(
        slot,
        renderer=renderer,
        side=side,
        radius=slot.radius,
        width=slot.width if slot.width is not None else _inherited_width_for_renderer(renderer, params_slot, context),
        inner_gap_px=(
            slot.inner_gap_px
            if slot.inner_gap_px is not None
            else (geometry_slot.inner_gap_px if geometry_slot is not None else None)
        ),
        outer_gap_px=(
            slot.outer_gap_px
            if slot.outer_gap_px is not None
            else (geometry_slot.outer_gap_px if geometry_slot is not None else None)
        ),
        params=params,
    )
    if auto_compress or preferred_anchor_radius is not None:
        return _internal_circular_track_slot(
            overlaid,
            auto_compress=auto_compress,
            preferred_anchor_radius=preferred_anchor_radius,
        )
    return overlaid


def circular_track_slots_with_drawn_sides(
    slots: Sequence[CircularTrackSlot | str],
    preset: str,
) -> list[CircularTrackSlot | str]:
    """The rows of a stack with no Axis index, each enabled row stating the side ``preset`` draws it at.

    A features row that states neither side nor lane takes the lane of the preset's features row when it is that
    row (id ``features``), else its default lane; another row that states no side takes its renderer's default side,
    where every preset row but the features row stands. Two rows keep an unstated side, because the preset planner
    reads an unstated side as inside and a stated one would take its other path: a numeric row the preset has no row
    for (it sets the preset's rows of its renderer aside) and an annotations row (drawn outside, counted as an inside
    row the preset does not have). Rows given as text are kept as stated.
    """

    written: list[CircularTrackSlot | str] = []
    for slot in slots:
        if isinstance(slot, CircularTrackSlot) and slot.enabled and slot.side is None:
            renderer = _normalized_renderer(slot.renderer)
            params = dict(slot.params or {})
            if renderer == "features":
                if not {"lane_direction", "lanes"} & params.keys():
                    lane = (
                        circular_feature_lane_direction_for_preset(preset)
                        if _slot_uses_builtin_preset_lane(slot, renderer)
                        else circular_feature_default_lane()
                    )
                    slot = replace(slot, params={**params, "lane_direction": lane})
            elif renderer != "annotations" and not _slot_is_blank_unmatched_numeric_duplicate(slot, renderer):
                slot = replace(slot, side=circular_slot_default_side(renderer))
        written.append(slot)
    return written


def circular_track_slots_from_preset_order(
    slots: Sequence[CircularTrackSlot],
    preset: str,
    context: CircularPresetContext,
    *,
    axis_index: int | None = None,
) -> CircularPresetRadialPlan:
    """Overlay user slot order/overrides onto record-local preset defaults.

    The returned slots are transient render-time inputs. The caller's slot
    objects remain unchanged, so preset-derived geometry is not persisted back
    into web/session/API state.
    """

    normalized_preset = normalize_circular_track_preset(preset)
    if axis_index is not None:
        slots = circular_track_slots_with_axis_side(slots, axis_index)
    preset_slots = tuple(circular_track_slots_for_preset(normalized_preset, context))
    preset_by_id = {str(slot.id): slot for slot in preset_slots}
    preset_by_renderer: dict[str, CircularTrackSlot] = {}
    for preset_slot in preset_slots:
        renderer = _normalized_renderer(preset_slot.renderer)
        preset_by_renderer.setdefault(renderer, preset_slot)
    renderer_has_blank_unmatched_duplicates: dict[str, bool] = {}
    for slot in slots:
        if slot.enabled:
            renderer = _normalized_renderer(slot.renderer)
            if _slot_is_blank_unmatched_numeric_duplicate(slot, renderer):
                renderer_has_blank_unmatched_duplicates[renderer] = True
    layout_slots: list[CircularTrackSlot] = []
    preferred_ids: set[str] = set()
    adds_inside_row = False
    feature_index = next(
        (index for index, slot in enumerate(slots) if slot.enabled and _normalized_renderer(slot.renderer) == "features"),
        None,
    )

    for index, slot in enumerate(slots):
        renderer = _normalized_renderer(slot.renderer)
        geometry_slot: CircularTrackSlot | None = None
        params_slot: CircularTrackSlot | None = None
        prefers_numeric_auto_group = False
        has_extra_numeric_renderer = bool(renderer_has_blank_unmatched_duplicates.get(renderer, False))
        if (
            slot.enabled
            and not has_extra_numeric_renderer
            and _slot_uses_builtin_preset_lane(slot, renderer)
        ):
            geometry_slot = preset_by_id.get(str(slot.id))
            requested_side = _requested_slot_side(slot, renderer)
            if (
                geometry_slot is not None
                and requested_side is not None
                and requested_side != str(geometry_slot.side or "inside").strip().lower()
            ):
                geometry_slot = None
            params_slot = preset_by_id.get(str(slot.id), preset_by_renderer.get(renderer))
            prefers_numeric_auto_group = (
                renderer in NUMERIC_CIRCULAR_TRACK_RENDERERS
                and slot.radius is None
                and geometry_slot is not None
                and geometry_slot.radius is not None
            )

        overlaid = _overlay_slot_on_preset_lane(
            slot,
            renderer=renderer,
            geometry_slot=geometry_slot,
            params_slot=params_slot,
            context=context,
        )
        if renderer == "ticks" and feature_index is not None and "tick_label_layout" not in (slot.params or {}):
            # A ticks row that names no layout takes the layout of its place by the features row (OV-3189).
            layout = circular_tick_label_layout_for_place(index, feature_index)
            overlaid = replace(overlaid, params={**overlaid.params, "tick_label_layout": layout})
        layout_slots.append(overlaid)
        inside = str(overlaid.side or "inside").strip().lower() == "inside"
        if prefers_numeric_auto_group and inside:
            preferred_ids.add(str(overlaid.id))
        adds_inside_row = adds_inside_row or (
            slot.enabled
            and inside
            and geometry_slot is None
            and renderer not in {"features", "ticks", "depth", "sequence_conservation"}
        )

    # Only the preset's own stack keeps the preset lanes. A stack with an inside row the preset does not have
    # packs every row from the feature track toward the center, as in 0.13.0, so a smaller center definition
    # cannot switch it to the lanes (OV-1711). Rows that follow the inputs, depth series and comparison rings,
    # count as the preset's.
    return CircularPresetRadialPlan(
        slots=tuple(layout_slots),
        preferred_anchor_slot_ids=frozenset() if adds_inside_row else frozenset(preferred_ids),
    )


__all__ = [
    "CircularAutoSlotSizes",
    "CircularTickLabelLayoutByFeaturePlace",
    "CircularFeatureLaneDirection",
    "CircularFeatureSlotDefaults",
    "CircularPresetContext",
    "CircularPresetRadialPlan",
    "CircularTrackPreset",
    "CircularTrackPresetTable",
    "circular_auto_slot_sizes",
    "circular_radial_plan_for_preset",
    "circular_feature_lane_direction_for_preset",
    "circular_feature_slot_defaults_for_preset",
    "circular_preset_for_feature_lane_direction",
    "circular_track_preset_table",
    "circular_track_slots_from_preset_order",
    "circular_track_slots_for_preset",
    "circular_track_slots_with_drawn_sides",
    "normalize_circular_track_preset",
]
