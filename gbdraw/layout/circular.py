#!/usr/bin/env python
# coding: utf-8

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Any, Literal, Mapping, NamedTuple, Sequence, TypeAlias

from ._immutable import freeze_layout_mapping
from .record_coordinates import CirclePlace
from ..features.objects import FeatureLocationPart, FeatureObject, circular_drawn_parts

if TYPE_CHECKING:
    from ..config.models import CircularRenderProfile


LAYOUT_EPSILON = 1e-6


@dataclass(frozen=True)
class RadialBand:
    inner_px: float
    outer_px: float

    def __post_init__(self) -> None:
        inner, outer = sorted((max(0.0, float(self.inner_px)), max(0.0, float(self.outer_px))))
        object.__setattr__(self, "inner_px", inner)
        object.__setattr__(self, "outer_px", outer)

    @property
    def width_px(self) -> float:
        return max(0.0, float(self.outer_px) - float(self.inner_px))

    @property
    def center_px(self) -> float:
        return (float(self.inner_px) + float(self.outer_px)) / 2.0

    def expanded(self, spacing_px: float) -> "RadialBand":
        spacing = max(0.0, float(spacing_px))
        return RadialBand(max(0.0, self.inner_px - spacing), self.outer_px + spacing)

    def expanded_sides(self, inner_gap_px: float, outer_gap_px: float) -> "RadialBand":
        inner_gap = max(0.0, float(inner_gap_px))
        outer_gap = max(0.0, float(outer_gap_px))
        return RadialBand(max(0.0, self.inner_px - inner_gap), self.outer_px + outer_gap)


@dataclass(frozen=True)
class CircularFeatureLane:
    track_id: int
    strand_group: str
    inner_px: float
    center_px: float
    outer_px: float

    @property
    def band_px(self) -> RadialBand:
        return RadialBand(self.inner_px, self.outer_px)


@dataclass(frozen=True)
class CircularFeatureStackMetrics:
    lane_count: int
    lane_width_px: float
    lane_spacing_px: float
    band_width_px: float
    center_radius_px: float
    inner_radius_px: float
    outer_radius_px: float
    lane_centers_by_track_id: Mapping[int, float]

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "lane_centers_by_track_id",
            freeze_layout_mapping(self.lane_centers_by_track_id),
        )


@dataclass(frozen=True)
class CircularFeatureLayout:
    anchor_radius_px: float
    width_px: float
    lanes_by_track_id: Mapping[int, CircularFeatureLane]
    primary_band_px: RadialBand
    all_band_px: RadialBand

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "lanes_by_track_id",
            freeze_layout_mapping(self.lanes_by_track_id),
        )

    def lane_for_track_id(self, track_id: int) -> CircularFeatureLane:
        return self.lanes_by_track_id[int(track_id)]

    def strand_lane_bands(self, *, strands_separated: bool) -> Mapping[Literal["+", "-"], RadialBand]:
        """Where each strand's features lie when the track separates the strands: the band of the strand's first
        lane (track 0 for the plus strand, -1 for the minus strand), the lanes of ``primary_band_px``. A strand
        without features there has none; without separated strands, neither has."""

        if not strands_separated:
            return {}
        bands: dict[Literal["+", "-"], RadialBand] = {}
        lanes: tuple[tuple[Literal["+", "-"], int, str], ...] = (("+", 0, "positive"), ("-", -1, "negative"))
        for strand, track_id, group in lanes:
            lane = self.lanes_by_track_id.get(track_id)
            if lane is not None and lane.strand_group == group:
                bands[strand] = lane.band_px
        return bands


@dataclass(frozen=True)
class CircularAxisLayout:
    radius_px: float
    stroke_width_px: float

    @property
    def paint_band_px(self) -> RadialBand:
        """The ring the axis circle's stroke paints."""
        half_stroke = 0.5 * float(self.stroke_width_px)
        return RadialBand(float(self.radius_px) - half_stroke, float(self.radius_px) + half_stroke)


@dataclass(frozen=True)
class CircularTickLayout:
    anchor_radius_px: float
    tick_band_px: RadialBand
    label_band_px: RadialBand | None
    reserved_band_px: RadialBand
    track_preset: str
    label_side: str
    tick_side: str
    tick_length_px: float | None


@dataclass(frozen=True)
class CircularFeatureLabelLayout:
    side: str
    reserved_band_px: RadialBand
    labels: tuple[Mapping[str, Any], ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "labels",
            tuple(freeze_layout_mapping(label) for label in self.labels),
        )


CircularSlotPayload: TypeAlias = CircularFeatureLayout | CircularTickLayout | CircularFeatureLabelLayout
CircularFeatureLaneDirection: TypeAlias = Literal["inside", "outside", "split"]


@dataclass(frozen=True)
class CircularResolvedSlot:
    slot_index: int
    id: str
    renderer: str
    side: str
    z: int
    anchor_radius_px: float | None
    anchor_offset_px: float | None
    requested_width_px: float | None
    resolved_width_px: float | None
    packing_band_px: RadialBand | None
    draw_band_px: RadialBand | None
    reserved_band_px: RadialBand | None
    inner_gap_px: float
    outer_gap_px: float
    params: Mapping[str, Any]
    payload: CircularSlotPayload | None = None
    explicit_anchor: bool = False
    explicit_width: bool = False
    compressed: bool = False
    # An overlay stretched over the slots it covers (``to_slot``, or ``cover_anchor`` on a band): its labels keep
    # ``label_offset`` beyond the span's edge, as a Linear span's do.
    spans_slots: bool = False
    # How far ``reserved_band_px`` reaches past the slot's own reservation, on the label side, for the labels of a
    # span overlay that covers this slot: other slots keep out of it, but it does not move the slot itself.
    span_label_room_px: float = 0.0
    # An annotation overlay whose labels the layout keeps a room for past its outer edge, where set radii allow: the
    # room lies past the slot that holds it (the outermost slot it covers, split feature lanes included, or its
    # anchor when it spans nothing), so only a span whose outer edge is another overlay (a plot overlay) keeps none.
    span_keeps_label_room: bool = False
    # An overlay that covers a feature track that separates the strands (``cover_anchor``): the band of each
    # strand's lane (``CircularFeatureLayout.strand_lane_bands``), where a region with that strand is drawn.
    strand_bands_px: Mapping[Literal["+", "-"], RadialBand] = field(default_factory=dict)
    # An annotation overlay whose labels keep off the glyphs of the features slot it is anchored to
    # (``overlay_labels_clear_anchor``): that slot's lanes, which the letters clear by ``label_offset`` as they clear
    # the axis circle (OV-3220).
    label_clear_band_px: RadialBand | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "params", freeze_layout_mapping(self.params))
        object.__setattr__(self, "strand_bands_px", freeze_layout_mapping(self.strand_bands_px))

    @property
    def center_radius_px(self) -> float:
        if self.draw_band_px is not None:
            return float(self.draw_band_px.center_px)
        return float(self.anchor_radius_px or 0.0)

    @property
    def draw_inner_radius_px(self) -> float:
        return float(self.draw_band_px.inner_px) if self.draw_band_px is not None else 0.0

    @property
    def draw_outer_radius_px(self) -> float:
        return float(self.draw_band_px.outer_px) if self.draw_band_px is not None else 0.0

    @property
    def reserved_inner_radius_px(self) -> float:
        return float(self.reserved_band_px.inner_px) if self.reserved_band_px is not None else 0.0

    @property
    def reserved_outer_radius_px(self) -> float:
        return float(self.reserved_band_px.outer_px) if self.reserved_band_px is not None else 0.0

    @property
    def own_reserved_band_px(self) -> RadialBand | None:
        """The band the slot itself takes: its drawing with its tick or axis labels and its own labels' room, without
        the room of the span labels past it, which never moves the slot itself."""

        reserved = self.reserved_band_px
        if reserved is None or self.span_label_room_px <= 0.0:
            return reserved
        return RadialBand(reserved.inner_px, float(reserved.outer_px) - self.span_label_room_px)

    @property
    def band_without_label_rooms_px(self) -> RadialBand | None:
        """The band the slot takes without the room it keeps for region labels: an annotation slot's own band
        without its labels' room, else ``own_reserved_band_px`` (without the room of the span labels past it)."""

        if self.renderer == "annotations" and self.side != "overlay":
            return self.packing_band_px
        return self.own_reserved_band_px

    @property
    def feature_layout(self) -> CircularFeatureLayout | None:
        """The lanes of a features slot, which this slot alone owns (each features slot of a stack has its own);
        ``None`` for any other row."""

        return self.payload if isinstance(self.payload, CircularFeatureLayout) else None

    @property
    def draw_width_px(self) -> float:
        return float(self.draw_band_px.width_px) if self.draw_band_px is not None else 0.0

    @property
    def reserved_width_px(self) -> float:
        return float(self.reserved_band_px.width_px) if self.reserved_band_px is not None else 0.0


def content_outer_radius_px(
    axis: CircularAxisLayout, definition_band: RadialBand | None, bands: Sequence[RadialBand | None]
) -> float:
    """How far a record's drawing reaches from its centre: its axis, its centre definition band, and ``bands``."""

    return max(
        [float(axis.radius_px)]
        + ([float(definition_band.outer_px)] if definition_band is not None else [])
        + [float(band.outer_px) for band in bands if band is not None]
    )


def slots_feature_layout(slots: Sequence[CircularResolvedSlot]) -> CircularFeatureLayout | None:
    """The lanes of the first features slot among ``slots``. Labels read ``slots_label_lanes`` instead; this one
    serves the record-level feature band (``CircularRadialLayout.features``), which still follows the first slot."""

    for slot in slots:
        if slot.renderer == "features" and slot.feature_layout is not None:
            return slot.feature_layout
    return None


@dataclass(frozen=True)
class CircularLabelLanes:
    """The feature lanes a record's labels name their features on.

    Outer labels name the features of the outermost features slot and inner labels those of the innermost, so a
    label never reaches its feature across another copy of it (OV-3626); with one features slot both are its lanes.
    ``outer_past_axis``: the outer labels' lanes lie wholly outside the axis circle, in the room the outer labels
    would take, so the labels keep clear of each feature's own lane there (OV-3627).
    """

    outer: CircularFeatureLayout | None
    inner: CircularFeatureLayout | None
    outer_past_axis: bool = False


# The lanes of a record without a features slot: the labels read the configured preset's lane radii.
NO_LABEL_LANES = CircularLabelLanes(None, None)


def slots_label_lanes(slots: Sequence[CircularResolvedSlot], axis_radius_px: float) -> CircularLabelLanes:
    """The lanes the labels of ``slots`` read (``CircularLabelLanes``), around an axis of ``axis_radius_px``."""

    lanes = [slot.feature_layout for slot in slots if slot.renderer == "features" and slot.feature_layout is not None]
    if not lanes:
        return NO_LABEL_LANES
    outer = max(lanes, key=lambda layout: float(layout.all_band_px.outer_px))
    inner = min(lanes, key=lambda layout: float(layout.all_band_px.inner_px))
    past_axis = float(outer.all_band_px.inner_px) >= float(axis_radius_px) - LAYOUT_EPSILON
    return CircularLabelLanes(outer, inner, past_axis)


@dataclass(frozen=True)
class CircularRadialLayout:
    axis: CircularAxisLayout
    slots: tuple[CircularResolvedSlot, ...]
    definition_reserved_band_px: RadialBand | None
    outer_content_radius_px: float

    def __post_init__(self) -> None:
        object.__setattr__(self, "slots", tuple(self.slots))

    @property
    def ring_outer_radius_px(self) -> float:
        """``outer_content_radius_px`` without the room the slots keep for region labels: the labels' own letters
        bound the figure past it, so a label reaches past the rings only where it is drawn (OV-2809)."""

        return content_outer_radius_px(
            self.axis, self.definition_reserved_band_px, [slot.band_without_label_rooms_px for slot in self.slots]
        )

    @property
    def features(self) -> CircularFeatureLayout | None:
        return slots_feature_layout(self.slots)

    @property
    def label_lanes(self) -> CircularLabelLanes:
        """The lanes this layout's outer and inner labels name their features on (``slots_label_lanes``)."""

        return slots_label_lanes(self.slots, self.axis.radius_px)

    @property
    def ticks(self) -> CircularTickLayout | None:
        for slot in self.slots:
            if slot.renderer == "ticks" and isinstance(slot.payload, CircularTickLayout):
                return slot.payload
        return None

    @property
    def tracks(self) -> tuple[CircularResolvedSlot, ...]:
        return tuple(slot for slot in self.slots if slot.renderer not in {"features", "ticks", "feature_labels"})


@dataclass(frozen=True)
class CircularFeatureRenderContext:
    """What a record's feature group reads of its render context (the ``circular_record_content`` key).

    The feature group places features and embedded labels by the feature lanes
    alone: the other slots and the definition band do not reach it. ``circle`` is the record's place on a circle
    it shares with other records (its angles read the circle's length), ``None`` when it has the circle to itself.
    """

    profile: CircularRenderProfile
    track_preset: str
    feature_layout: CircularFeatureLayout | None
    circle: CirclePlace | None = None


@dataclass(frozen=True)
class CircularRecordRenderContext:
    """Resolved layout state required to render one Circular record; ``circle`` as in
    ``CircularFeatureRenderContext`` (``on_circle`` gives each record of a shared circle its own)."""

    profile: CircularRenderProfile
    track_preset: str
    feature_lane_direction: CircularFeatureLaneDirection
    radial_layout: CircularRadialLayout
    circle: CirclePlace | None = None

    def on_circle(self, circle: CirclePlace | None) -> CircularRecordRenderContext:
        """This context for the record drawn at ``circle``."""

        return self if circle == self.circle else replace(self, circle=circle)

    def slot_feature_context(self, slot: CircularResolvedSlot) -> CircularFeatureRenderContext:
        """What the feature group of the features slot ``slot`` reads: that slot's own lanes, so a second features
        slot draws its features at its own radii, not at the first one's (OV-3626)."""

        return CircularFeatureRenderContext(self.profile, self.track_preset, slot.feature_layout, self.circle)


def band_union(bands: Sequence[RadialBand]) -> RadialBand | None:
    non_empty = [band for band in bands if band.width_px > LAYOUT_EPSILON]
    if not non_empty:
        return None
    return RadialBand(
        min(float(band.inner_px) for band in non_empty),
        max(float(band.outer_px) for band in non_empty),
    )


def bands_overlap(a: RadialBand, b: RadialBand) -> bool:
    return (
        float(a.inner_px) < (float(b.outer_px) - LAYOUT_EPSILON)
        and float(a.outer_px) > (float(b.inner_px) + LAYOUT_EPSILON)
    )


def feature_band_bounds_px(feature_layout: CircularFeatureLayout | None) -> tuple[float, float] | None:
    if feature_layout is None:
        return None
    return float(feature_layout.all_band_px.inner_px), float(feature_layout.all_band_px.outer_px)


def feature_radii_for_object(
    feature_object: Any,
    feature_layout: CircularFeatureLayout,
) -> tuple[float, float, float]:
    lane = feature_layout.lane_for_track_id(int(getattr(feature_object, "feature_track_id", 0)))
    return float(lane.inner_px), float(lane.center_px), float(lane.outer_px)


def feature_radii_for_coordinate(
    feature_object: Any,
    coordinate: Any,
    feature_layout: CircularFeatureLayout,
) -> tuple[float, float, float]:
    del coordinate
    return feature_radii_for_object(feature_object, feature_layout)


def feature_block_intervals(
    feature_object: FeatureObject, total_length: int
) -> list[tuple[FeatureLocationPart, float, float]]:
    """The intervals each drawn block of a feature covers, with the block: ``(block, start, end)``, a block over the
    origin in two pieces. Label placement avoids these intervals, so they are the blocks the feature is drawn with
    (``circular_drawn_parts``): read from the record's location, they missed every block of a record drawn from a
    display start (OV-3861); read from its unjoined parts, they split a join over the origin where it has no edge."""

    intervals: list[tuple[FeatureLocationPart, float, float]] = []
    for block in circular_drawn_parts(feature_object, total_length):
        start_raw, end_raw = int(block.start), int(block.end)
        if block.kind != "block" or start_raw == end_raw:
            continue
        start = float(start_raw % total_length)
        end = float(end_raw) if start_raw < end_raw <= total_length else float(end_raw % total_length)
        if start < end:
            intervals.append((block, start, end))
        else:
            intervals.extend(((block, start, float(total_length)), (block, 0.0, end)))
    return intervals


class FeatureRadiusBlock(NamedTuple):
    """One drawn block of a feature as the interval it covers, ``feature_block_intervals``, in its lane's radii."""

    feature: FeatureObject
    start: float
    end: float
    inner_px: float
    outer_px: float

    @property
    def interval(self) -> tuple[float, float, float, float]:
        return (self.start, self.end, self.inner_px, self.outer_px)


def feature_radius_blocks(
    feature_dict: Mapping[str, Any],
    total_length: int,
    feature_layout: CircularFeatureLayout,
) -> list[FeatureRadiusBlock]:
    if total_length <= 0:
        return []
    blocks: list[FeatureRadiusBlock] = []
    for feature_object in feature_dict.values():
        lane = feature_layout.lane_for_track_id(int(getattr(feature_object, "feature_track_id", 0)))
        for _block, start, end in feature_block_intervals(feature_object, total_length):
            blocks.append(FeatureRadiusBlock(feature_object, start, end, lane.inner_px, lane.outer_px))
    return blocks


def feature_radius_intervals(
    feature_dict: Mapping[str, Any],
    total_length: int,
    feature_layout: CircularFeatureLayout,
) -> list[tuple[float, float, float, float]]:
    return [block.interval for block in feature_radius_blocks(feature_dict, total_length, feature_layout)]


def calculate_feature_position_factors_circular(
    total_length: int,
    strand: str,
    track_ratio: float,
    cds_ratio: float,
    offset: float,
    track_type: str = "tuckin",
    strandedness: bool = True,
    track_id: int = 0,
) -> list[float]:
    """
    Calculates position factors for a feature based on its strand orientation on a circular canvas.

    The factors determine the inner, middle, and outer radii of the feature arc relative to
    the base radius. When resolve_overlaps is enabled with strandedness=False, track_id is
    used to offset features to avoid visual overlap.

    Args:
        total_length: Total length of the genome (not used in calculation but kept for API consistency)
        strand: "positive", "negative", or "undefined"
        track_ratio: Base track ratio from config
        cds_ratio: Calculated CDS ratio for feature height
        offset: Base offset value
        track_type: "tuckin", "middle", or "spreadout"
        strandedness: Whether to separate strands
        track_id: Track number for overlap resolution. Only effective when strandedness=False.
                  - spreadout: displaced outward
                  - middle: positive/undefined displaced outward, negative displaced inward
                  - tuckin: displaced inward

    Returns:
        List of three floats [inner_factor, middle_factor, outer_factor] used to calculate
        the actual radii by multiplying with the base radius.
    """
    BASE: float = 1.0
    cds_ratio = float(cds_ratio)
    offset = float(offset)

    lane_width = cds_ratio
    lane_spacing = 0.01
    lane_step = lane_width + lane_spacing

    def factors_from_center(center: float) -> list[float]:
        return [
            center - (0.5 * lane_width),
            center,
            center + (0.5 * lane_width),
        ]

    if strandedness is True:
        if track_type == "middle":
            center_positive = BASE + (0.5 * lane_spacing) + (0.5 * lane_width)
            center_negative = BASE - (0.5 * lane_spacing) - (0.5 * lane_width)
        elif track_type == "spreadout":
            center_negative = BASE + lane_spacing + (0.5 * lane_width)
            center_positive = center_negative + lane_step
        elif track_type == "tuckin":
            center_positive = BASE - lane_spacing - (0.5 * lane_width)
            center_negative = center_positive - lane_step
        else:
            center_positive = BASE + (0.5 * lane_spacing) + (0.5 * lane_width)
            center_negative = BASE - (0.5 * lane_spacing) - (0.5 * lane_width)

        if strand == "positive":
            factors = factors_from_center(center_positive + offset)
        else:
            factors = factors_from_center(center_negative - offset)

        return factors

    else:
        if track_type == "middle":
            if track_id != 0:
                if int(track_id) < 0 or strand == "negative":
                    center = BASE - (abs(track_id) * lane_step)
                else:
                    center = BASE + (abs(track_id) * lane_step)
            else:
                center = BASE
        elif track_type == "spreadout":
            center = BASE + lane_spacing + (0.5 * lane_width) + (abs(track_id) * lane_step)
        elif track_type == "tuckin":
            center = BASE - lane_spacing - (0.5 * lane_width) - (abs(track_id) * lane_step)
        else:
            center = BASE

        return factors_from_center(center)


__all__ = [
    "slots_feature_layout",
    "slots_label_lanes",
    "CircularLabelLanes",
    "NO_LABEL_LANES",
    "CircularAxisLayout",
    "CircularFeatureLabelLayout",
    "CircularFeatureLaneDirection",
    "CircularFeatureLane",
    "CircularFeatureLayout",
    "CircularFeatureRenderContext",
    "CircularFeatureStackMetrics",
    "CircularRadialLayout",
    "CircularRecordRenderContext",
    "CircularResolvedSlot",
    "CircularSlotPayload",
    "CircularTickLayout",
    "RadialBand",
    "band_union",
    "bands_overlap",
    "calculate_feature_position_factors_circular",
    "content_outer_radius_px",
    "feature_band_bounds_px",
    "feature_radii_for_coordinate",
    "feature_radii_for_object",
    "FeatureRadiusBlock",
    "feature_radius_blocks",
    "feature_radius_intervals",
]
