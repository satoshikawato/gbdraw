from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Callable, Literal, Mapping, Sequence, cast

from ...annotations.models import AnnotationTrackParams, annotation_track_params_from_mapping
from ...canvas import LinearCanvasConfigurator
from ...config.models import GbdrawConfig
from ...layout.linear import (
    LinearResolvedTrack,
    LinearTrackLayout,
    VerticalBand,
    union_vertical_bands,
)
from ...layout.linear_wrap import stack_row_offsets
from ...tracks import NormalizedLinearTrackSlot


@dataclass(frozen=True)
class LinearSlotFootprint:
    """Record-local paint and reservation geometry for one slot."""

    paint_band: VerticalBand | None
    reserve_band: VerticalBand
    data_available: bool = True
    # The band a span covers on this slot; None means its nominal extents if it has data.
    body_band: VerticalBand | None = None
    # A features slot that separates the strands: each strand's lane (``LinearFeatureLaneGeometry.strand_lane_bands``).
    strand_bands: Mapping[Literal["+", "-"], VerticalBand] = field(default_factory=dict)
    # An annotation overlay whose labels stand beyond its anchor's feature lanes: those lanes, in its own frame
    # (``ResolvedAnnotationTrack.labels_beyond_slot``).
    label_beyond_band: VerticalBand | None = None


@dataclass(frozen=True)
class LinearResolvedSlot:
    """One slot after per-record vertical packing."""

    slot_index: int
    id: str
    renderer: str
    side: str
    origin_y: float
    height: float
    spacing_after_px: float
    paint_band: VerticalBand | None
    reserve_band: VerticalBand
    data_available: bool
    z: int
    params: Mapping[str, object]
    # An overlay that spans slots with a body on this record (``_overlay_span``)
    # takes its band from them, not from its own height.
    spans_slots: bool = False
    # The footprint's ``body_band`` in record coordinates: where a features slot's lanes lie, without labels.
    body_band: VerticalBand | None = None
    # The footprint's ``strand_bands`` in record coordinates; on an overlay that covers such a features slot
    # (``cover_anchor``), the lanes a region with a strand covers.
    strand_bands: Mapping[Literal["+", "-"], VerticalBand] = field(default_factory=dict)
    # The footprint's ``label_beyond_band`` in record coordinates.
    label_beyond_band: VerticalBand | None = None

@dataclass(frozen=True)
class LinearRecordVerticalPlan:
    """Immutable vertical geometry for one Linear record."""

    axis_band: VerticalBand
    slots: tuple[LinearResolvedSlot, ...]
    record_body_band: VerticalBand
    comparison_exclusion_band: VerticalBand
    canvas_band: VerticalBand
    # A wrapped record's rows, the one owner of their offsets (``stack_linear_wrap_rows``). Empty: one row,
    # which this plan is. The fields above are its first row's, with bands that cover every row.
    wrap_rows: tuple[LinearWrapRow, ...] = ()

    @property
    def rows(self) -> tuple[LinearWrapRow, ...]:
        """Every row of the record, one when it does not wrap."""

        return self.wrap_rows or (LinearWrapRow(0.0, self),)

    @property
    def row_offsets(self) -> tuple[float, ...]:
        """Each row's axis below the record's axis."""

        return tuple(row.axis_offset_y for row in self.rows)

    def slot_row_shifts(self, slot_id: str) -> tuple[float, ...]:
        """How far one slot lies on each row of a wrapped record below where it lies on the first (a label
        band moves the slots past it, so a slot's place in its row differs by row). Empty otherwise."""

        origin_y = self.slot_by_id(slot_id).origin_y
        return tuple(
            row.axis_offset_y + row.plan.slot_by_id(slot_id).origin_y - origin_y for row in self.wrap_rows
        )

    @property
    def paint_band(self) -> VerticalBand:
        """Axis-and-slot paint extent, excluding reservation-only whitespace."""

        return self.comparison_exclusion_band

    @property
    def top_extent(self) -> float:
        return max(0.0, -self.record_body_band.top_y)

    @property
    def bottom_extent(self) -> float:
        return max(0.0, self.record_body_band.bottom_y)

    @property
    def comparison_top_extent(self) -> float:
        return max(0.0, -self.comparison_exclusion_band.top_y)

    @property
    def comparison_bottom_extent(self) -> float:
        return max(0.0, self.comparison_exclusion_band.bottom_y)

    @property
    def canvas_top_extent(self) -> float:
        return max(0.0, -self.canvas_band.top_y)

    @property
    def canvas_bottom_extent(self) -> float:
        return max(0.0, self.canvas_band.bottom_y)

    @property
    def features_origin_y(self) -> float:
        """The origin of the record's features slot (0 without one): the y its feature labels are placed
        from (record coordinates)."""

        return next((float(slot.origin_y) for slot in self.slots if slot.renderer == "features"), 0.0)

    @property
    def feature_lanes_band(self) -> VerticalBand:
        """Where the record's feature lanes lie, without their labels (record coordinates); the axis band
        without them."""

        slot = next((slot for slot in self.slots if slot.renderer == "features"), None)
        return self.axis_band if slot is None or slot.body_band is None else slot.body_band

    def slot_by_id(self, slot_id: str) -> LinearResolvedSlot:
        for slot in self.slots:
            if slot.id == slot_id:
                return slot
        raise KeyError(slot_id)


@dataclass(frozen=True)
class LinearWrapRow:
    """One row of a wrapped record: where its axis lies below the record's, and its own packed slots."""

    axis_offset_y: float
    plan: LinearRecordVerticalPlan


def stack_linear_wrap_rows(row_plans: Sequence[LinearRecordVerticalPlan], row_gap: float) -> LinearRecordVerticalPlan:
    """A wrapped record's plan from each row's own plan: every row as tall as its own content needs, and the
    record's bands the union of its rows, so the record's bottom extent is the sum of its rows."""

    offsets = stack_row_offsets([plan.canvas_band for plan in row_plans], row_gap)

    def union(band_of: Callable[[LinearRecordVerticalPlan], VerticalBand]) -> VerticalBand:
        return union_vertical_bands(
            [band_of(plan).translate(offset) for offset, plan in zip(offsets, row_plans, strict=True)]
        )

    return replace(
        row_plans[0],
        record_body_band=union(lambda plan: plan.record_body_band),
        comparison_exclusion_band=union(lambda plan: plan.comparison_exclusion_band),
        canvas_band=union(lambda plan: plan.canvas_band),
        wrap_rows=tuple(LinearWrapRow(offset, plan) for offset, plan in zip(offsets, row_plans, strict=True)),
    )


def _resolve_scalar_px(value, default: float) -> float:
    if value is None:
        return float(default)
    return float(value.resolve(1.0))


def _slot_height(
    slot: NormalizedLinearTrackSlot,
    *,
    canvas_config: LinearCanvasConfigurator,
) -> float:
    if slot.renderer == "features":
        return max(0.0, _resolve_scalar_px(slot.height, 0.0))
    if slot.renderer == "spacer":
        return max(0.0, _resolve_scalar_px(slot.height, 0.0))
    if slot.renderer in {"depth", "feature_density"}:
        return max(0.0, _resolve_scalar_px(slot.height, canvas_config.default_depth_height))
    return max(0.0, _resolve_scalar_px(slot.height, canvas_config.default_gc_height))


def _slot_spacing(
    slot: NormalizedLinearTrackSlot,
    *,
    canvas_config: LinearCanvasConfigurator,
) -> float:
    if slot.spacing is not None:
        return max(0.0, _resolve_scalar_px(slot.spacing, 0.0))
    if slot.renderer in {"depth", "feature_density"}:
        return max(0.0, float(canvas_config.configured_depth_padding))
    if slot.renderer in {
        "features",
        "dinucleotide_content",
        "dinucleotide_skew",
    }:
        return max(0.0, float(canvas_config.configured_track_spacing))
    return 0.0


def _axis_clearance_px(canvas_config: LinearCanvasConfigurator) -> float:
    return max(0.0, float(canvas_config.vertical_padding))


def _slot_needs_axis_clearance(slot: NormalizedLinearTrackSlot) -> bool:
    return slot.renderer != "features"


def _track_extents_for_slot(
    slot: NormalizedLinearTrackSlot,
    *,
    height: float,
    cfg: GbdrawConfig,
) -> tuple[float, float]:
    if slot.renderer == "dinucleotide_content":
        mode = str(getattr(cfg.objects.gc_content, "mode", "deviation")).strip().lower()
        if mode == "percent":
            return 0.0, float(height)
        return 0.5 * float(height), 0.5 * float(height)
    if slot.renderer == "dinucleotide_skew":
        return 0.5 * float(height), 0.5 * float(height)
    if slot.renderer in {"depth", "feature_density", "annotations", "spacer"}:
        return 0.0, float(height)
    return 0.0, 0.0


def _resolve_below_tracks(
    slots: list[NormalizedLinearTrackSlot],
    *,
    canvas_config: LinearCanvasConfigurator,
    cfg: GbdrawConfig,
) -> tuple[list[LinearResolvedTrack], float]:
    resolved: list[LinearResolvedTrack] = []
    cursor = (
        _axis_clearance_px(canvas_config)
        if slots and _slot_needs_axis_clearance(slots[0])
        else 0.0
    )
    for slot in slots:
        height = _slot_height(slot, canvas_config=canvas_config)
        spacing = _slot_spacing(slot, canvas_config=canvas_config)
        top_extent, bottom_extent = _track_extents_for_slot(slot, height=height, cfg=cfg)
        y_offset = cursor + top_extent
        resolved.append(
            LinearResolvedTrack(
                slot_index=slot.slot_index,
                id=slot.id,
                renderer=slot.renderer,
                side=slot.side,
                y_offset=float(y_offset),
                height=float(height),
                spacing_after_px=float(spacing),
                top_extent=float(top_extent),
                bottom_extent=float(bottom_extent),
                z=slot.z,
                params=dict(slot.params),
            )
        )
        if slot.renderer != "features":
            cursor = y_offset + bottom_extent + spacing
    return resolved, float(cursor)


def _resolve_above_tracks(
    slots: list[NormalizedLinearTrackSlot],
    *,
    canvas_config: LinearCanvasConfigurator,
    cfg: GbdrawConfig,
) -> tuple[list[LinearResolvedTrack], float]:
    by_slot_index: dict[int, LinearResolvedTrack] = {}
    axis_adjacent_slot = slots[-1] if slots else None
    cursor = (
        _axis_clearance_px(canvas_config)
        if axis_adjacent_slot is not None and _slot_needs_axis_clearance(axis_adjacent_slot)
        else 0.0
    )
    for slot in reversed(slots):
        height = _slot_height(slot, canvas_config=canvas_config)
        spacing = _slot_spacing(slot, canvas_config=canvas_config)
        top_extent, bottom_extent = _track_extents_for_slot(slot, height=height, cfg=cfg)
        y_offset = -(cursor + bottom_extent)
        resolved = LinearResolvedTrack(
            slot_index=slot.slot_index,
            id=slot.id,
            renderer=slot.renderer,
            side=slot.side,
            y_offset=float(y_offset),
            height=float(height),
            spacing_after_px=float(spacing),
            top_extent=float(top_extent),
            bottom_extent=float(bottom_extent),
            z=slot.z,
            params=dict(slot.params),
        )
        by_slot_index[slot.slot_index] = resolved
        if slot.renderer != "features":
            cursor = cursor + top_extent + bottom_extent + spacing
    return [by_slot_index[slot.slot_index] for slot in slots], float(cursor)


def linear_overlay_y_offset(anchor: LinearResolvedTrack | None, top_extent: float, bottom_extent: float) -> float:
    """Where an overlay slot of these extents stands: centred on its anchor's extents (on the axis without one)."""

    anchor_center = (
        0.0
        if anchor is None
        else 0.5 * (
            (float(anchor.y_offset) - float(anchor.top_extent)) + (float(anchor.y_offset) + float(anchor.bottom_extent))
        )
    )
    return anchor_center - 0.5 * (float(bottom_extent) - float(top_extent))


def resolve_linear_track_layout(
    slots: list[NormalizedLinearTrackSlot],
    *,
    canvas_config: LinearCanvasConfigurator,
    cfg: GbdrawConfig,
) -> LinearTrackLayout:
    """Resolve normalized linear slots into concrete y offsets around the axis."""

    above_slots = [slot for slot in slots if slot.side == "above"]
    below_slots = [slot for slot in slots if slot.side == "below"]
    overlay_slots = [slot for slot in slots if slot.side == "overlay"]

    above_resolved, top_extent = _resolve_above_tracks(
        above_slots,
        canvas_config=canvas_config,
        cfg=cfg,
    )
    below_resolved, bottom_extent = _resolve_below_tracks(
        below_slots,
        canvas_config=canvas_config,
        cfg=cfg,
    )
    overlay_resolved: list[LinearResolvedTrack] = []
    anchor_by_id = {track.id: track for track in (*above_resolved, *below_resolved)}
    for slot in overlay_slots:
        # The same height and extents as on either side, centred on the anchor: a features slot keeps its lanes at
        # the anchor and its typed h as the minimum of its reserve band (OV-4268).
        height = _slot_height(slot, canvas_config=canvas_config)
        slot_top, slot_bottom = _track_extents_for_slot(slot, height=height, cfg=cfg)
        spacing = (
            _slot_spacing(slot, canvas_config=canvas_config)
            if slot.renderer == "features"
            else 0.0
        )
        anchor = anchor_by_id.get(
            (slot.annotation.anchor_slot or "") if slot.annotation is not None else ""
        )
        resolved_overlay = LinearResolvedTrack(
            slot_index=slot.slot_index,
            id=slot.id,
            renderer=slot.renderer,
            side=slot.side,
            y_offset=linear_overlay_y_offset(anchor, slot_top, slot_bottom),
            height=float(height),
            spacing_after_px=float(spacing),
            top_extent=float(slot_top),
            bottom_extent=float(slot_bottom),
            z=slot.z,
            params=dict(slot.params),
        )
        overlay_resolved.append(resolved_overlay)
        anchor_by_id[slot.id] = resolved_overlay

    resolved_by_index = {
        track.slot_index: track
        for track in (*above_resolved, *below_resolved, *overlay_resolved)
    }
    resolved = tuple(
        resolved_by_index[slot.slot_index]
        for slot in sorted(slots, key=lambda item: item.slot_index)
        if slot.slot_index in resolved_by_index
    )

    depth_offsets_by_index: dict[int, float] = {}
    depth_heights_by_index: dict[int, float] = {}
    gc_content_track_offset = 0.0
    gc_skew_track_offset = 0.0
    for track in resolved:
        if track.renderer == "depth":
            track_index = int(cast(int, track.params.get("track_index", 0)))
            depth_offsets_by_index[track_index] = float(track.y_offset)
            depth_heights_by_index[track_index] = float(track.height)
        elif track.renderer == "dinucleotide_content":
            gc_content_track_offset = float(track.y_offset)
        elif track.renderer == "dinucleotide_skew":
            gc_skew_track_offset = float(track.y_offset)

    depth_track_count = max(
        max(depth_offsets_by_index.keys(), default=-1),
        max(depth_heights_by_index.keys(), default=-1),
    ) + 1
    depth_track_offsets = tuple(
        depth_offsets_by_index.get(index, 0.0)
        for index in range(depth_track_count)
    )
    depth_track_heights = tuple(
        depth_heights_by_index.get(index, 0.0)
        for index in range(depth_track_count)
    )

    return LinearTrackLayout(
        slots=resolved,
        top_extent=float(top_extent),
        bottom_extent=float(bottom_extent),
        plot_tracks_height=float(bottom_extent),
        plot_tracks_visual_bottom=float(bottom_extent),
        depth_track_offsets=depth_track_offsets,
        depth_track_heights=depth_track_heights,
        gc_content_track_offset=float(gc_content_track_offset),
        gc_skew_track_offset=float(gc_skew_track_offset),
    )


def _default_slot_footprint(track: LinearResolvedTrack) -> LinearSlotFootprint:
    reserve_band = VerticalBand(-float(track.top_extent), float(track.bottom_extent))
    return LinearSlotFootprint(
        paint_band=None if track.renderer == "spacer" else reserve_band,
        reserve_band=reserve_band,
        data_available=track.renderer != "spacer",
    )


def _translate_optional_band(band: VerticalBand | None, origin_y: float) -> VerticalBand | None:
    return None if band is None else band.translate(origin_y)


def _combine_slot_footprint(
    footprint: LinearSlotFootprint,
    overlays: Sequence[tuple[float, LinearSlotFootprint]],
) -> LinearSlotFootprint:
    reserve_bands = [footprint.reserve_band]
    paint_bands = [footprint.paint_band] if footprint.paint_band is not None else []
    for relative_origin, overlay in overlays:
        reserve_bands.append(overlay.reserve_band.translate(relative_origin))
        if overlay.data_available and overlay.paint_band is not None:
            paint_bands.append(overlay.paint_band.translate(relative_origin))
    return LinearSlotFootprint(
        paint_band=(union_vertical_bands(paint_bands) if paint_bands else None),
        reserve_band=union_vertical_bands(reserve_bands),
        data_available=footprint.data_available,
        body_band=footprint.body_band,
        strand_bands=footprint.strand_bands,
    )


def _slot_is_missing(footprint: LinearSlotFootprint) -> bool:
    """A slot with nothing to paint or reserve on this record (its own data and overlays only)."""

    return footprint.paint_band is None and footprint.reserve_band.height <= 0.0


def _join_label_rooms(footprint: LinearSlotFootprint, rooms: Sequence[VerticalBand]) -> LinearSlotFootprint:
    """The slot's reservation with the span label rooms joined to it (they paint nothing)."""

    if not rooms:
        return footprint
    return replace(footprint, reserve_band=union_vertical_bands([footprint.reserve_band, *rooms]))


def _resolved_slot(
    track: LinearResolvedTrack,
    footprint: LinearSlotFootprint,
    origin_y: float,
) -> LinearResolvedSlot:
    return LinearResolvedSlot(
        slot_index=track.slot_index,
        id=track.id,
        renderer=track.renderer,
        side=track.side,
        origin_y=float(origin_y),
        height=float(track.height),
        spacing_after_px=float(track.spacing_after_px),
        paint_band=(
            _translate_optional_band(footprint.paint_band, origin_y)
            if footprint.data_available
            else None
        ),
        reserve_band=footprint.reserve_band.translate(origin_y),
        data_available=bool(footprint.data_available),
        z=track.z,
        params=dict(track.params),
        body_band=_translate_optional_band(footprint.body_band, origin_y),
        strand_bands={strand: band.translate(origin_y) for strand, band in footprint.strand_bands.items()},
        label_beyond_band=_translate_optional_band(footprint.label_beyond_band, origin_y),
    )


def _span_body(track: LinearResolvedTrack, footprint: LinearSlotFootprint) -> VerticalBand | None:
    if footprint.body_band is not None:
        return footprint.body_band
    if footprint.data_available:
        return VerticalBand(-track.top_extent, track.bottom_extent)
    return None


def _overlay_span(
    params: AnnotationTrackParams,
    slots: Mapping[str, LinearResolvedTrack],
    footprints: Mapping[str, LinearSlotFootprint],
) -> tuple[LinearResolvedTrack, ...] | None:
    """The slots an annotation overlay spans on one record, or ``None`` when it is not a span.

    A ``to_slot`` overlay is a span and adds no space; it covers those of its
    two slots that have a body on the record. ``cover_anchor`` on a
    ``features`` slot spans the slot when it has lanes there. With nothing
    to cover the overlay is not a span on the record: it keeps its own band
    and reserves it, with its labels, as a plain overlay does (OV-1158,
    OV-1171).
    The plan stretches an overlay over the slots it covers and records that
    as ``spans_slots``, the one span decision its labels follow (OV-1158).
    """

    anchor = slots.get(params.anchor_slot or "")
    if anchor is None:
        return None

    def has_body(track: LinearResolvedTrack) -> bool:
        return _span_body(track, footprints.get(track.id, _default_slot_footprint(track))) is not None

    if params.to_slot is not None:
        ids = dict.fromkeys((anchor.id, params.to_slot))
        covered = tuple(slots[slot_id] for slot_id in ids if slot_id in slots and has_body(slots[slot_id]))
        return covered or None
    if params.cover_anchor and anchor.renderer == "features" and has_body(anchor):
        return (anchor,)
    return None


def _span_label_rooms(
    overlay: LinearResolvedTrack,
    footprint: LinearSlotFootprint,
    referenced: Sequence[tuple[LinearResolvedTrack, LinearSlotFootprint]],
    stack_order: Mapping[str, int],
) -> list[tuple[str, VerticalBand]]:
    """Room for a span's labels beyond the outermost slot it covers on each side.

    The room joins that slot's reservation, so the next slot (or the axis)
    keeps clear of the labels instead of lying under them. A room never makes
    an empty slot present (``_pack_side_slots``, OV-1170).
    """

    bodies = sorted(
        (
            (track.id, body)
            for track, slot_footprint in referenced
            if (body := _span_body(track, slot_footprint)) is not None
        ),
        key=lambda item: stack_order[item[0]],
    )
    # The overlay's label overhang beyond its own nominal band, on each side.
    above = -float(overlay.top_extent) - footprint.reserve_band.top_y
    below = footprint.reserve_band.bottom_y - float(overlay.bottom_extent)
    rooms: list[tuple[str, VerticalBand]] = []
    if above > 0.0:
        top_id, top_body = bodies[0]
        rooms.append((top_id, VerticalBand(top_body.top_y - above, top_body.top_y)))
    if below > 0.0:
        bottom_id, bottom_body = bodies[-1]
        rooms.append((bottom_id, VerticalBand(bottom_body.bottom_y, bottom_body.bottom_y + below)))
    return rooms


def _span_resolved_slot(
    overlay: LinearResolvedSlot,
    referenced: Sequence[tuple[LinearResolvedTrack, LinearSlotFootprint, float]],
) -> LinearResolvedSlot:
    """Stretch a spanning overlay over the hull of the bodies of the slots it covers.

    Label overhangs keep their size.
    """

    bodies = [
        body.translate(origin_y)
        for track, footprint, origin_y in referenced
        if (body := _span_body(track, footprint)) is not None
    ]
    span = union_vertical_bands(bodies)
    shift = span.top_y - overlay.origin_y
    grow = span.height - overlay.height
    return replace(
        overlay,
        spans_slots=True,
        origin_y=span.top_y,
        height=span.height,
        paint_band=(
            None
            if overlay.paint_band is None
            else VerticalBand(overlay.paint_band.top_y + shift, overlay.paint_band.bottom_y + shift + grow)
        ),
        reserve_band=VerticalBand(
            overlay.reserve_band.top_y + shift,
            overlay.reserve_band.bottom_y + shift + grow,
        ),
    )


def _resolve_side_slot_origin(
    *,
    direction: str,
    occupied_edge: float,
    incoming_spacing: float,
    local_reserve_band: VerticalBand,
    preferred_origin: float | None,
) -> float:
    """Resolve one absolute preferred origin against the occupied reserve edge."""

    spacing = max(0.0, float(incoming_spacing))
    if direction == "above":
        collision_origin = (
            float(occupied_edge) - spacing - local_reserve_band.bottom_y
        )
        return (
            collision_origin
            if preferred_origin is None
            else min(float(preferred_origin), collision_origin)
        )
    if direction == "below":
        collision_origin = (
            float(occupied_edge) + spacing - local_reserve_band.top_y
        )
        return (
            collision_origin
            if preferred_origin is None
            else max(float(preferred_origin), collision_origin)
        )
    raise ValueError("direction must be 'above' or 'below'")


def _pack_side_slots(
    tracks: Sequence[LinearResolvedTrack],
    *,
    direction: str,
    seed_band: VerticalBand,
    footprints: Mapping[str, LinearSlotFootprint],
    overlays_by_anchor: Mapping[str, Sequence[tuple[float, LinearSlotFootprint]]],
    label_rooms: Mapping[str, Sequence[VerticalBand]],
    initial_spacing: float = 0.0,
) -> list[LinearResolvedSlot]:
    """Pack one side's slots outward from ``seed_band``.

    A slot is missing when neither its own data nor an overlay on it paints or
    reserves anything; when one is, the side is compacted and the missing slot
    adds no spacing. A span label room joined to a slot never makes it present:
    a missing slot lies at the occupied edge, moved out only as far as a room
    on its inner side needs, and a room on its outer side moves the next slot.
    """

    if direction not in {"above", "below"}:
        raise ValueError("direction must be 'above' or 'below'")

    ordered = list(reversed(tracks)) if direction == "above" else list(tracks)
    resolved: list[LinearResolvedSlot] = []
    occupied_edge = seed_band.top_y if direction == "above" else seed_band.bottom_y
    spacing_from_inner = max(0.0, float(initial_spacing))

    prepared = [
        (
            track,
            _combine_slot_footprint(
                footprints.get(track.id, _default_slot_footprint(track)),
                overlays_by_anchor.get(track.id, ()),
            ),
        )
        for track in ordered
    ]
    compact_missing = any(_slot_is_missing(footprint) for _track, footprint in prepared)

    for track, own_footprint in prepared:
        footprint = _join_label_rooms(own_footprint, label_rooms.get(track.id, ()))
        if _slot_is_missing(own_footprint):
            item = _resolved_slot(
                track,
                footprint,
                _resolve_side_slot_origin(
                    direction=direction,
                    occupied_edge=occupied_edge,
                    incoming_spacing=0.0,
                    local_reserve_band=footprint.reserve_band,
                    preferred_origin=None,
                ),
            )
            resolved.append(item)
            if direction == "above":
                occupied_edge = min(occupied_edge, item.reserve_band.top_y)
            else:
                occupied_edge = max(occupied_edge, item.reserve_band.bottom_y)
            continue
        origin_y = _resolve_side_slot_origin(
            direction=direction,
            occupied_edge=occupied_edge,
            incoming_spacing=spacing_from_inner,
            local_reserve_band=footprint.reserve_band,
            preferred_origin=None if compact_missing else float(track.y_offset),
        )

        item = _resolved_slot(track, footprint, origin_y)
        resolved.append(item)
        if direction == "above":
            occupied_edge = item.reserve_band.top_y
        else:
            occupied_edge = item.reserve_band.bottom_y
        spacing_from_inner = max(0.0, float(track.spacing_after_px))

    if direction == "above":
        resolved.reverse()
    return resolved


@dataclass(frozen=True)
class _OverlayAnchoring:
    """An anchored overlay's anchor, its origin from the anchor, the slots it spans, and whether it covers its anchor
    alone (``cover_anchor``), so a region with a strand covers that strand's lane of it."""

    anchor_id: str
    relative_origin: float
    span_tracks: tuple[LinearResolvedTrack, ...]
    covers_anchor: bool


def _place_anchored_overlays(
    overlay_tracks: Sequence[LinearResolvedTrack],
    anchorings: Mapping[str, _OverlayAnchoring],
    *,
    anchors: Sequence[LinearResolvedSlot],
    footprint_of: Callable[[LinearResolvedTrack], LinearSlotFootprint],
) -> list[LinearResolvedSlot]:
    """Each anchored overlay at its origin from its placed anchor (``anchors``, then the overlays placed before it),
    over the slots it spans, with its anchor's strand lanes when it covers its anchor alone."""

    placed = {slot.id: slot for slot in anchors}
    resolved: list[LinearResolvedSlot] = []
    for overlay in overlay_tracks:
        anchoring = anchorings.get(overlay.id)
        if anchoring is None:
            continue
        anchor_slot = placed.get(anchoring.anchor_id)
        if anchor_slot is None:
            continue
        item = _resolved_slot(overlay, footprint_of(overlay), anchor_slot.origin_y + anchoring.relative_origin)
        if anchoring.span_tracks:
            item = _span_resolved_slot(
                item,
                [
                    (track, footprint_of(track), placed[track.id].origin_y)
                    for track in anchoring.span_tracks
                    if track.id in placed
                ],
            )
        if anchoring.covers_anchor:
            item = replace(item, strand_bands=anchor_slot.strand_bands)
        resolved.append(item)
        placed[overlay.id] = item
    return resolved


def resolve_linear_record_vertical_plan(
    layout: LinearTrackLayout,
    *,
    axis_band: VerticalBand,
    footprints: Mapping[str, LinearSlotFootprint] | None = None,
) -> LinearRecordVerticalPlan:
    """Pack one record's slots around its axis from measured footprints."""

    footprint_map = dict(footprints or {})
    tracks_by_id = {track.id: track for track in layout.slots}
    overlay_tracks = [track for track in layout.slots if track.side == "overlay"]
    overlays_by_anchor: dict[str, list[tuple[float, LinearSlotFootprint]]] = {}
    label_rooms: dict[str, list[VerticalBand]] = {}
    standalone_overlays: list[LinearResolvedSlot] = []
    overlay_anchorings: dict[str, _OverlayAnchoring] = {}

    def footprint_of(track: LinearResolvedTrack) -> LinearSlotFootprint:
        return footprint_map.get(track.id, _default_slot_footprint(track))

    # Top-to-bottom order of the slots a span can cover.
    stack_order = {
        track.id: index
        for index, track in enumerate(
            [
                *(track for track in layout.slots if track.side == "above"),
                *(track for track in overlay_tracks if track.renderer == "features"),
                *(track for track in layout.slots if track.side == "below"),
            ]
        )
    }

    for overlay in overlay_tracks:
        if overlay.renderer == "features":
            continue
        annotation = annotation_track_params_from_mapping(overlay.params)
        anchor = tracks_by_id.get(annotation.anchor_slot or "")
        overlay_footprint = footprint_of(overlay)
        if anchor is None:
            standalone_overlays.append(
                _resolved_slot(overlay, overlay_footprint, overlay.y_offset)
            )
            continue
        if _slot_is_missing(overlay_footprint):
            # Nothing to draw on this record (``ResolvedAnnotationTrack.records_without_anchor``): it lies at its
            # anchor's origin and makes no slot present.
            overlay_anchorings[overlay.id] = _OverlayAnchoring(anchor.id, 0.0, (), False)
            continue
        relative_origin = float(overlay.y_offset) - float(anchor.y_offset)
        span = _overlay_span(annotation, tracks_by_id, footprint_map)
        span_tracks = span or ()
        # A span pushes no slot: its extent comes from the packed slots. Its labels
        # keep room beyond the outermost slot it covers (or its own band), on their side.
        if span is None:
            overlays_by_anchor.setdefault(anchor.id, []).append((relative_origin, overlay_footprint))
        else:
            rooms = _span_label_rooms(
                overlay,
                overlay_footprint,
                [(track, footprint_of(track)) for track in span_tracks],
                stack_order,
            )
            for slot_id, room in rooms:
                label_rooms.setdefault(slot_id, []).append(room)
        overlay_anchorings[overlay.id] = _OverlayAnchoring(
            anchor.id, relative_origin, span_tracks, span is not None and annotation.to_slot is None,
        )

    structural_slots: list[LinearResolvedSlot] = []
    seed_band = axis_band
    for track in overlay_tracks:
        if track.renderer != "features":
            continue
        footprint = _join_label_rooms(
            _combine_slot_footprint(footprint_of(track), overlays_by_anchor.get(track.id, ())),
            label_rooms.get(track.id, ()),
        )
        item = _resolved_slot(track, footprint, 0.0)
        structural_slots.append(item)
        seed_band = seed_band.union(item.reserve_band)

    above_tracks = [track for track in layout.slots if track.side == "above"]
    below_tracks = [track for track in layout.slots if track.side == "below"]
    structural_spacing = max(
        (slot.spacing_after_px for slot in structural_slots),
        default=0.0,
    )
    above_slots = _pack_side_slots(
        above_tracks,
        direction="above",
        seed_band=seed_band,
        footprints=footprint_map,
        overlays_by_anchor=overlays_by_anchor,
        label_rooms=label_rooms,
        initial_spacing=structural_spacing,
    )
    below_slots = _pack_side_slots(
        below_tracks,
        direction="below",
        seed_band=seed_band,
        footprints=footprint_map,
        overlays_by_anchor=overlays_by_anchor,
        label_rooms=label_rooms,
        initial_spacing=structural_spacing,
    )

    resolved_overlays = [
        *standalone_overlays,
        *_place_anchored_overlays(
            overlay_tracks,
            overlay_anchorings,
            anchors=(*structural_slots, *above_slots, *below_slots, *standalone_overlays),
            footprint_of=footprint_of,
        ),
    ]
    resolved_by_index = {
        slot.slot_index: slot
        for slot in (*structural_slots, *above_slots, *below_slots, *resolved_overlays)
    }
    resolved_slots = tuple(
        resolved_by_index[track.slot_index]
        for track in sorted(layout.slots, key=lambda item: item.slot_index)
        if track.slot_index in resolved_by_index
    )
    reserve_bands = [axis_band, *(slot.reserve_band for slot in resolved_slots)]
    body_band = union_vertical_bands(reserve_bands)
    paint_bands = [
        axis_band,
        *(slot.paint_band for slot in resolved_slots if slot.paint_band is not None),
    ]
    comparison_band = union_vertical_bands(paint_bands)
    return LinearRecordVerticalPlan(
        axis_band=axis_band,
        slots=resolved_slots,
        record_body_band=body_band,
        comparison_exclusion_band=comparison_band,
        canvas_band=body_band,
    )


__all__ = [
    "LinearRecordVerticalPlan",
    "LinearResolvedTrack",
    "LinearResolvedSlot",
    "LinearSlotFootprint",
    "LinearTrackLayout",
    "LinearWrapRow",
    "linear_overlay_y_offset",
    "stack_linear_wrap_rows",
    "resolve_linear_track_layout",
    "resolve_linear_record_vertical_plan",
]
