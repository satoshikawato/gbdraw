"""Circular annotation SVG geometry."""

from __future__ import annotations

import math
import sys
from collections.abc import Callable, Hashable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field, replace
from functools import partial
from typing import Literal, NamedTuple, Protocol, TypeAlias, TypeVar

from svgwrite.base import BaseElement

from gbdraw.svg.elements import ClipPath, Group, Path, Text, TextPath

from gbdraw.annotations import (
    AnnotationTrackParams,
    MarkPart,
    ResolvedAnnotationTrack,
    annotation_label_font_size,
    apply_feature_underlay_dom_attributes,
    effective_annotation_style,
    is_auto_feature_underlay,
    mark_parts,
)
from gbdraw.annotations.label_search import nearest_fewest_conflicts
from gbdraw.annotations.layout import (
    LANE_EXTENT_PX,
    LabelExtent,
    PlacedRegionAnnotation,
    lane_count_of,
    lane_edge_px,
    lane_width_px,
)
from gbdraw.annotations.models import RegionAnnotationStyle, ResolvedRegionAnnotation, annotation_solid_fill
from gbdraw.core.text import GlyphOutlines, TextRun, italic_markup_runs, text_runs_glyph_outlines
from gbdraw.layout.circular import LAYOUT_EPSILON, RadialBand
from gbdraw.layout.circular_ink import (
    CircularInk,
    CircularInkPolygon,
    CircularInkRing,
    InkArcs,
    ink_meeting_band,
    stroke_pad_px,
)
from gbdraw.layout.spatial import Aabb, BoxedLetters, BoxedPart, boxed_parts_meet, union_aabbs
from gbdraw.layout.text_geometry import (
    Point,
    annular_sector_parts,
    convex_polygons_intersect,
    convex_polygons_overlap_area,
    GlyphsAlongCircle,
    glyphs_across_circle,
    glyphs_along_circle,
    grown_convex_polygon,
    segment_intersects_polygon,
)
from gbdraw.render.drawers.annotation_marks import (
    ANNOTATION_ID_ATTRIBUTE,
    ANNOTATION_SET_ID_ATTRIBUTE,
    MarkReach,
    annotation_dom_id,
    cap_size,
    gradient_fill_group,
    gradient_steps,
    label_ink_offsets,
    mark_reach,
    past_span_edge,
)
from gbdraw.render.drawers.label_backing import (
    BackedRegionLabel,
    SectorBacking,
    TurnedBacking,
    region_label_front,
    sector_backing,
    turned_backing,
)
from gbdraw.render.group_content import GroupContent
from gbdraw.render.patterns import hatch_pattern, hatch_pattern_id, hatch_pattern_paint
from gbdraw.svg.ids import stable_svg_id
from gbdraw.svg.circular_arcs import (
    circle_arc,
    circle_arc_to,
    circle_point,
    circle_point_rad,
    position_angle,
    position_angle_rad,
    span_angle,
)
from gbdraw.svg.path_data import path_number, path_point
from gbdraw.svg.text_path import write_text_runs

Polygon = tuple[Point, ...]


def _point(position: float, total_length: int, radius: float) -> tuple[float, float]:
    return circle_point_rad(radius, position_angle_rad(position, max(1, total_length)))


def _span_deg(start: float, end: float, total_length: int) -> float:
    return span_angle(max(0.0, end - start), max(1, total_length))


def _arc_path(start: float, end: float, total_length: int, radius: float) -> str:
    return circle_arc(radius, position_angle(start, max(1, total_length)), _span_deg(start, end, total_length))


def _band_path(start: float, end: float, total_length: int, inner: float, outer: float) -> str:
    start_angle = position_angle(start, max(1, total_length))
    span = _span_deg(start, end, total_length)
    return (
        f"{circle_arc(outer, start_angle, span)} "
        f"L {path_point(*circle_point(inner, start_angle + span))} {circle_arc_to(inner, start_angle + span, -span)} Z"
    )


def _safe_segments(start: int, end: int, total_length: int):
    if end - start >= total_length:
        middle = start + total_length / 2.0
        return ((float(start), middle), (middle, float(end)))
    return ((float(start), float(end)),)


# The orientations whose labels are drawn along the circle (OV-1210); ``tangent`` keeps straight text on the tangent.
CURVED_LABEL_ORIENTATIONS = frozenset({"auto", "arc"})


@dataclass(frozen=True)
class CircularLabelArc:
    """The circle a curved label's alphabetic baseline follows, and the text path drawn on it.

    The path is centred on ``angle`` (degrees, clockwise from 3 o'clock) and
    spans ``half_span`` degrees each way; ``flipped`` text reads anticlockwise,
    so text in the lower half (past 3 o'clock to 9 o'clock) stays upright.
    """

    radius: float
    angle: float
    half_span: float
    flipped: bool

    @property
    def path(self) -> str:
        """The SVG path the label's ``<textPath>`` follows, in reading order."""

        span = 2.0 * self.half_span
        if self.flipped:
            return circle_arc(self.radius, self.angle + self.half_span, -span)
        return circle_arc(self.radius, self.angle - self.half_span, span)


@dataclass(frozen=True)
class CircularAnnotationLabel:
    """One Circular annotation label as it is drawn, around the circle centre.

    Straight text (``arc`` is None) is drawn ``text-anchor=middle``,
    ``dominant-baseline=central`` at ``x``, ``y``, turned ``rotation`` degrees
    clockwise about that point. Curved text follows ``arc`` on its alphabetic
    baseline, its middle at ``x``, ``y``. ``parts`` are the convex shapes of
    its painted letters (the turned ink box, or an annular sector cut into
    nearly flat parts), which the room, the conflict count, later slots and
    the canvas bounds all read; ``ink_radii`` are how near the centre and how
    far from it those letters come, and ``height`` how tall they stand across
    their baseline (the ink box's top to bottom for straight text, ``ink_radii``
    for curved text). ``runs`` are the styled runs it draws
    (``italic_markup_runs`` of the region's label). A ``cut`` label is curved
    text longer than its circle, drawn as the start of its runs and an ellipsis;
    one cut so far that no letter is left keeps no letter (``keeps_no_letter``).
    A ``backed`` label is drawn in front of the leader lines behind its letters
    on its ``backing_shape`` (``CIR-RGN-FRONT``, as Linear's ``RGN-FRONT``;
    OV-3156): Linear's rounded box turned with straight text, an annular
    sector for curved text (``label_backing``); ``backing`` is its convex parts.
    """

    annotation_id: str
    runs: tuple[TextRun, ...]
    x: float
    y: float
    rotation: float
    font_size: float
    color: str
    parts: tuple[Polygon, ...]
    ink_radii: tuple[float, float]
    label_offset: float
    height: float
    arc: CircularLabelArc | None = None
    cut: bool = False
    backing_shape: TurnedBacking | SectorBacking | None = None

    @property
    def backed(self) -> bool:
        return self.backing_shape is not None

    @property
    def backing(self) -> tuple[Polygon, ...]:
        return () if self.backing_shape is None else self.backing_shape.parts

    @property
    def footprint(self) -> tuple[Polygon, ...]:
        """What the drawn label covers, which later labels keep clear of: its letters, and its backing when it has
        one (as Linear's ``LinearAnnotationLabel.footprint``)."""

        return (*self.parts, *self.backing)

    @property
    def ink_bounds(self) -> Aabb:
        return _box([point for part in self.parts for point in part])

    @property
    def keeps_no_letter(self) -> bool:
        """Whether the cut left only the ellipsis (``_cut_to``): such a label is not drawn (RGN-CUT-EMPTY-OMIT)."""

        return self.cut and self.runs == _CUT_ONLY


class RegionLabelPlace(NamedTuple):
    """Where an annotation's label is drawn along its region: the annotation's id and the place in bp, unwrapped
    around the region's label midpoint (``_along_region``)."""

    annotation_id: str
    place_bp: float


class RegionLabelOtherPlace(NamedTuple):
    """Another place along its region where a label drawn over a feature label's letters meets as few labels
    (``_TrackLabelPlacing._other_places``), and the room the feature labels keep clear for it there (``_kept_letters``,
    as ``CircularAnnotationLabels.letters`` holds it): the feature labels may make way for it there (CIR-RGN-YIELD,
    OV-2041)."""

    place: RegionLabelPlace
    letters: BoxedLetters


@dataclass(frozen=True)
class CircularAnnotationLabels:
    """The labels of one record's annotation track (``circular_annotation_labels``): those drawn, and those left
    out because no letter of their text fits their circle (``without_letters``, RGN-CUT-EMPTY-OMIT, OV-2804): the
    labels whose cut keeps no letter, and those the track leaves out because their cut would keep none where their
    text would put their mark (``ResolvedAnnotationTrack.without_letters``, OV-2805), each at its midpoint. A label
    left out is not drawn and takes no place, room, obstacle or canvas bounds; the label fit warning counts it,
    with its font size. With obstacles, each drawn label also has what it still overlaps where it is drawn
    (``overlapped``): the labels or leader lines of the obstacles, then the labels of the track placed before it, by
    their index, that its letters meet with no clearance kept (REGION-WARN, OV-3015); and the room the feature labels
    keep clear when they make way (``letters``, ``_kept_letters``, CIR-RGN-YIELD): its letters grown by the obstacles'
    clearance and its backing, with how tall that room stands. Both are keyed by annotation id.
    ``over_feature_letters`` are the places of the drawn labels whose letters meet a feature label's letters
    (OV-3017), and ``other_places`` the other places of each of those labels with as few conflicts, nearest its
    default first, one for each set of labels met, by annotation id (OV-2041)."""

    drawn: tuple[CircularAnnotationLabel, ...]
    without_letters: tuple[CircularAnnotationLabel, ...]
    overlapped: Mapping[str, frozenset[int]] = field(default_factory=dict)
    letters: Mapping[str, BoxedLetters] = field(default_factory=dict)
    over_feature_letters: tuple[RegionLabelPlace, ...] = ()
    other_places: Mapping[str, tuple[RegionLabelOtherPlace, ...]] = field(default_factory=dict)

    @property
    def overlaps(self) -> int:
        """What the region label warning counts: each obstacle or earlier label a drawn label overlaps, once."""

        return sum(len(met) for met in self.overlapped.values())


def _record_lanes(
    track: ResolvedAnnotationTrack,
    *,
    record_index: int,
    inner_radius_px: float,
    outer_radius_px: float,
    params: AnnotationTrackParams,
) -> tuple[list[PlacedRegionAnnotation], float]:
    """The record's placements and the width of one lane: the lanes share the band less its padding and the slot's
    label room (``lane_width_px``)."""

    placements = [item for item in track.placements if item.annotation.record_index == record_index]
    lane_count = lane_count_of(placements)
    width = lane_width_px(
        outer_radius_px - inner_radius_px, padding_px=params.padding_px, room_px=track.lane_room_px, lane_count=lane_count
    )
    return placements, LANE_EXTENT_PX if track.clipped else width


def _lane_radii(
    track: ResolvedAnnotationTrack,
    placement: PlacedRegionAnnotation,
    lane_width: float,
    *,
    side: str,
    inner_radius_px: float,
    outer_radius_px: float,
    params: AnnotationTrackParams,
) -> tuple[float, float]:
    """The inner and outer radius of a placement's lane: ``inside`` slots stack their lanes inward, each past the
    label room of the gaps before it (``ResolvedAnnotationTrack.room_before``). A lane stacked past the centre (a
    clipped slot of set width) stops at it: a negative radius would draw the mark through the centre, on the far
    side of the circle (OV-2666)."""

    # A circle draws its record on one row.
    room = track.room_before(placement.annotation.record_index, 0, placement.lane)
    if side == "inside":
        lane_outer = lane_edge_px(
            placement.lane, lane_width, padding_px=params.padding_px, room_before_px=room, from_px=outer_radius_px, toward=-1
        )
        return max(0.0, lane_outer - lane_width), max(0.0, lane_outer)
    lane_inner = lane_edge_px(
        placement.lane, lane_width, padding_px=params.padding_px, room_before_px=room, from_px=inner_radius_px
    )
    return lane_inner, lane_inner + lane_width


StrandBands: TypeAlias = Mapping[Literal["+", "-"], RadialBand]


@dataclass(frozen=True)
class AnnotationRing:
    """Where a circular annotation track is drawn: the slot's ring (``CircularResolvedSlot.draw_inner_radius_px`` and
    ``draw_outer_radius_px``), the side its lanes stack from, and each strand's lane of the feature track it covers
    (``CircularResolvedSlot.strand_bands_px``; none when it covers no track that separates the strands)."""

    inner_radius_px: float
    outer_radius_px: float
    side: str
    strand_bands_px: StrandBands = field(default_factory=dict)


def _strand_lanes(
    track: ResolvedAnnotationTrack, *, record_index: int, strand_bands_px: StrandBands, params: AnnotationTrackParams
) -> dict[Literal["+", "-"], tuple[RadialBand, float]]:
    """Each strand lane of the feature track a slot covers (``CircularResolvedSlot.strand_bands_px``), with the width
    of one of the record's lanes in it."""

    return {
        strand: (band, _record_lanes(
            track, record_index=record_index, inner_radius_px=band.inner_px, outer_radius_px=band.outer_px, params=params
        )[1])
        for strand, band in strand_bands_px.items()
    }


def _mark_lane(
    track: ResolvedAnnotationTrack,
    placement: PlacedRegionAnnotation,
    lane_width: float,
    strand_lanes: Mapping[Literal["+", "-"], tuple[RadialBand, float]],
    *,
    ring: AnnotationRing,
    params: AnnotationTrackParams,
) -> tuple[float, float, float]:
    """The inner and outer radius of a placement's lane and the lane's width: in its strand's lane when the slot
    covers a feature track that separates the strands, else in the slot's band."""

    inner_radius_px, outer_radius_px = ring.inner_radius_px, ring.outer_radius_px
    strand = placement.annotation.display_strand
    if strand is not None and strand in strand_lanes:
        band, lane_width = strand_lanes[strand]
        inner_radius_px, outer_radius_px = band.inner_px, band.outer_px
    lane_inner, lane_outer = _lane_radii(
        track, placement, lane_width, side=ring.side, inner_radius_px=inner_radius_px, outer_radius_px=outer_radius_px,
        params=params,
    )
    return lane_inner, lane_outer, lane_width


def _label_rotation(orientation: str, angle: float) -> float:
    """The turn of a label at ``angle`` (degrees, clockwise from 3 o'clock): along the ring kept upright, along the
    ray, or none."""

    if orientation == "tangent":
        rotation = angle + 90.0
        return rotation + 180.0 if 90.0 < rotation % 360.0 < 270.0 else rotation
    return angle if orientation == "radial" else 0.0


def _ink_extent(
    radius: float, direction: tuple[float, float], offsets: tuple[float, float, float, float]
) -> tuple[float, float]:
    """How near the centre and how far from it a label's ink box comes with its anchor at ``radius``.

    ``direction`` is the unit ray in the text's own frame; the box excludes the centre.
    """

    left, right, top, bottom = offsets
    wx, wy = direction
    # The centre lies at -radius * direction from the anchor.
    ox, oy = -radius * wx, -radius * wy
    near = math.hypot(max(left - ox, 0.0, ox - right), max(top - oy, 0.0, oy - bottom))
    far = max(math.hypot(x - ox, y - oy) for x in (left, right) for y in (top, bottom))
    return near, far


def _label_radius(
    target: float,
    outward: bool,
    direction: tuple[float, float],
    offsets: tuple[float, float, float, float],
) -> float:
    """The anchor radius at which a label's ink comes nearest the centre at ``target`` (``outward``) or reaches
    farthest from it at ``target``."""

    left, right, top, bottom = offsets
    projections = [x * direction[0] + y * direction[1] for x in (left, right) for y in (top, bottom)]
    # The projection on the ray bounds the reach; each step closes the rest, as the reach moves almost one for one.
    radius = target - (min(projections) if outward else max(projections))
    for _ in range(32):
        near, far = _ink_extent(radius, direction, offsets)
        miss = target - (near if outward else far)
        if abs(miss) < 1e-9 or radius + miss <= 0.0:
            break
        radius += miss
    return max(radius, 0.0)


class LeaderSegment(NamedTuple):
    """One straight part of a feature label's leader, with half the width it is drawn at (its label's own)."""

    start: Point
    end: Point
    half_width: float


class CircularObstacleLabel(NamedTuple):
    """One label that annotation labels keep clear of: its convex ``parts`` and its ``leader`` line's segments."""

    parts: tuple[Polygon, ...]
    leader: tuple[LeaderSegment, ...] = ()
    # A feature label, which makes way for an annotation label over its letters (CIR-RGN-YIELD) where the record's
    # feature labels can move (``CircularLabelObstacles.feature_labels_make_way``); annotation labels do not.
    feature: bool = False
    # A region label's painted letters, ``parts`` being its footprint (``CircularAnnotationLabel.footprint``): a
    # region label's backing may cover its backing but not these (``_ObstacleIndex.backing_kept_off``). Every other
    # obstacle is letters all over.
    letters: tuple[Polygon, ...] | None = None

    @classmethod
    def region(cls, label: CircularAnnotationLabel) -> CircularObstacleLabel:
        """A placed region label as an obstacle: what it covers and its letters."""

        return cls(label.footprint, letters=label.parts)


@dataclass(frozen=True)
class CircularLabelObstacles:
    """What Circular annotation labels keep clear of, around the circle centre (OV-1173).

    ``labels`` are the feature labels as the fit count sees them, each with
    its leader, and annotation labels placed before. A label met counts once,
    whichever of its parts or leader segments the letters meet, as in Linear
    (OV-3016). Letters keep ``clearance`` from a part, and ``clearance`` plus
    the segment's half width from a leader segment. ``made_way`` are the
    places along their regions that the feature labels made way for
    (CIR-RGN-YIELD, OV-3017): the label of each named annotation is drawn
    there, not moved. ``feature_labels_make_way``: whether the record's
    feature labels can move off a region label's letters
    (``feature_labels_can_move``); where they cannot (radial or turned
    labels), their letters stay drawn over it, as another region label's do.
    """

    labels: tuple[CircularObstacleLabel, ...] = ()
    clearance: float = 0.0
    made_way: tuple[RegionLabelPlace, ...] = ()
    feature_labels_make_way: bool = True

    def with_labels(self, labels: Sequence[CircularAnnotationLabel]) -> CircularLabelObstacles:
        return replace(self, labels=(*self.labels, *(CircularObstacleLabel.region(label) for label in labels)))


def _box(points: Sequence[Point]) -> Aabb:
    return Aabb(min(x for x, _ in points), min(y for _, y in points), max(x for x, _ in points), max(y for _, y in points))


def _grown_label_parts(parts: Sequence[Sequence[Point]], by: float) -> list[BoxedPart]:
    """A label's convex parts grown by ``by``, each with its box (``boxed_parts_meet``)."""

    return _boxed_parts([grown_convex_polygon(part, by) for part in parts])


def _kept_letters(label: CircularAnnotationLabel, clearance: float, *, outward: bool) -> BoxedLetters:
    """The room the feature labels keep clear when they make way for a region label (CIR-RGN-YIELD): its letters
    grown by the obstacles' clearance, and its backing as the drawer draws it (``_backing``), so that the label, once
    only leader lines run behind its letters, is backed in front of them (CIR-RGN-FRONT); with how tall that room
    stands across the letters' baseline (radially for curved text). The backing reaches past the clearance where its
    padding (0.18 em) does, and toward the mark no further than the letters' ``label_offset``: the room's height
    reads each side of the backing as drawn."""

    backing = _backing(label, outward=outward)
    if isinstance(backing, SectorBacking):
        letters, backed = label.ink_radii, (backing.inner, backing.outer)
    else:
        ink = _upright_ink(label)
        letters, backed = (ink.min_y, ink.max_y), (backing.box.min_y, backing.box.max_y)
    return BoxedLetters(
        (*_grown_label_parts(label.parts, clearance), *_boxed_parts(backing.parts)),
        max(letters[1] + clearance, backed[1]) - min(letters[0] - clearance, backed[0]),
    )


def _boxed_parts(parts: Sequence[Sequence[Point]]) -> list[BoxedPart]:
    """Convex parts, each with its box (``boxed_parts_meet``)."""

    return [(_box(part), part) for part in parts]


class _BoxedParts(NamedTuple):
    """Convex parts with their boxes: the box around them all (``None`` without parts), and each part with its box."""

    box: Aabb | None
    parts: list[tuple[Aabb, Polygon]]


class _IndexedLabel(NamedTuple):
    """An obstacle label with its boxes: the box around its parts (``None`` without parts), each part with its box,
    each leader segment with its box and half width, and the box around all of them (``None`` without any); and a
    region label's letters (``CircularObstacleLabel.letters``) with their boxes, ``None`` where it is letters all
    over."""

    box: Aabb | None
    parts: list[tuple[Aabb, Polygon]]
    segments: list[tuple[Aabb, tuple[Point, Point], float]]
    feature: bool
    extent: Aabb | None
    letters: _BoxedParts | None = None


class _Overlaps(NamedTuple):
    """What a label's letters overlap with no clearance kept (``_ObstacleIndex.overlaps``): the obstacle labels, by
    their index (the warning counts them), whether the letters meet a feature label's letters, not only its leader
    (OV-3017), whether they meet the letters (or backing) of a region label placed before them, whether they meet
    a feature label's leader (OV-3156), and whether they meet letters (or backing) that stay drawn over them
    (``_ObstacleIndex._stays``).
    """

    met: frozenset[int]
    feature_letters: bool
    region_letters: bool
    feature_leaders: bool
    staying_letters: bool

    @property
    def only_leaders(self) -> bool:
        """Whether only feature labels' leader lines run behind the letters: the label may be backed in front of
        them (CIR-RGN-FRONT), unless its backing meets another label (``_ObstacleIndex.backing_kept_off``)."""

        return self.feature_leaders and not (self.feature_letters or self.region_letters)


def _boxed_obstacle_parts(parts: Sequence[Polygon]) -> _BoxedParts:
    points = [point for part in parts for point in part]
    return _BoxedParts(_box(points) if points else None, [(_box(part), part) for part in parts])


def _meets_parts(near: Sequence[BoxedPart], reach: Aabb, obstacle: _IndexedLabel | _BoxedParts) -> bool:
    """Whether ``near`` (parts with their boxes, ``reach`` the box around them all) meets ``obstacle``'s parts: an
    obstacle whose box misses ``reach`` misses each part's box, and is skipped before the parts are paired with it."""

    return obstacle.box is not None and reach.intersects(obstacle.box) and boxed_parts_meet(near, obstacle.parts)


# More than any count of labels and leader segments a place meets (a figure has fewer than 2**32): the placer's cost
# (``_ObstacleIndex.conflicts``) ranks what stays drawn over a label's letters before the count, exactly, and stays
# far below ``sys.maxsize``, the cost of a place that does not fit.
_STAYS = 1 << 32


def _cost(stays: int, count: int) -> int:
    """A place's cost (``_ObstacleIndex.conflicts``) from how many labels and leader segments stay drawn over a
    label's letters there and how many it meets in all: by what stays, then by the count. One number, which the
    placer compares and bounds as a count."""

    return stays * _STAYS + count


class _ObstacleIndex:
    """What a label's letters meet: an obstacle label's parts within ``clearance``, or one of its leader segments
    within its own; parts met by several parts of a curved label count once. ``conflicts`` is the placer's cost:
    first what stays drawn over the letters, then the labels whose parts the letters meet plus the leader segments
    they meet; where as much stays, a place over a feature label's letters and its leader costs more than one over
    that leader alone. ``overlaps`` counts the labels the letters overlap, with no clearance kept, each once, whether its parts, its
    leader or both are met (OV-3015, OV-3016; one per label, as in Linear), and says whether a feature label's
    letters are among them (OV-3017). ``add`` takes a label placed since, so a track's labels are boxed once each,
    not once per later label (OV-2664). The labels it measures stand ``outward`` of their marks or inward
    (``_backed``)."""

    def __init__(self, obstacles: CircularLabelObstacles, *, outward: bool) -> None:
        self._obstacles = obstacles
        self._outward = outward
        self._labels: list[_IndexedLabel] = []
        for label in obstacles.labels:
            self._add(label)
        self._half_widths = {segment.half_width for label in obstacles.labels for segment in label.leader}

    def _add(self, label: CircularObstacleLabel) -> None:
        box, parts = _boxed_obstacle_parts(label.parts)
        letters = None if label.letters is None else _boxed_obstacle_parts(label.letters)
        segments = [
            (_box((segment.start, segment.end)), (segment.start, segment.end), segment.half_width)
            for segment in label.leader
        ]
        extent = union_aabbs([*([box] if box is not None else []), *(segment_box for segment_box, _, _ in segments)])
        self._labels.append(
            _IndexedLabel(box, parts, segments, label.feature, extent, letters)
        )

    def add(self, label: CircularAnnotationLabel) -> None:
        """Count ``label`` as an obstacle from now on, as ``CircularLabelObstacles.with_labels`` would."""

        self._add(CircularObstacleLabel.region(label))

    def put(self, at: int, label: CircularAnnotationLabel) -> None:
        """Count ``label`` in place of the obstacle at index ``at`` (one ``add`` placed)."""

        self._add(CircularObstacleLabel.region(label))
        self._labels[at] = self._labels.pop()

    def conflicts(self, label: CircularAnnotationLabel, skip: int | None = None, *, most: int | None = None) -> int:
        """The placer's cost of ``label`` (see the class), ``_cost`` of what stays and of the count. The count is the
        labels whose parts its letters, grown by the clearance, meet and the leader segments they meet within it.
        What stays drawn over the letters is what no later step clears: the parts of labels other than feature
        labels that make way for a region label over their letters (``_stays``, CIR-RGN-YIELD), and, where the drawer
        does not back the label once they made way (``leaders_stay``), each leader line whose segments
        they meet, once. So a place ranks after every place where fewer labels' letters and leader lines stay,
        however many leader lines its backing hides there (OV-4448). The obstacle at index ``skip`` is not counted. With ``most``, counting stops once the cost is above it: a result
        above ``most`` is only known to be at least that."""

        stays = count = lines = 0
        for obstacle, (parts, met) in zip(self._labels, self._hits(label, self._obstacles.clearance, skip)):
            if not (parts or met):
                continue
            stays += int(parts and self._stays(obstacle))
            count += int(parts) + met
            lines += int(met > 0)
            if most is not None and _cost(stays, count) > most:
                return _cost(stays, count)
        # A leader the letters meet (``overlaps`` keeps no clearance) is met within the clearance too.
        return _cost(stays + (lines if lines and self.leaders_stay(label, skip) else 0), count)

    def _stays(self, obstacle: _IndexedLabel) -> bool:
        """Whether ``obstacle``'s letters (or backing) stay drawn over a region label's letters they meet: every
        label's but a feature label's where the record's feature labels make way
        (``CircularLabelObstacles.feature_labels_make_way``, CIR-RGN-YIELD)."""

        return not (obstacle.feature and self._obstacles.feature_labels_make_way)

    def leaders_stay(self, label: CircularAnnotationLabel, skip: int | None = None) -> bool:
        """Whether the leader lines behind ``label``'s letters stay drawn over them: the drawer does not back the
        label. Its letters meet letters that stay (``_Overlaps.staying_letters``, by ``_stays``: another region label's
        letters or backing, or a feature label's where the feature labels cannot make way; a label over letters is
        never backed), or its backing is refused (``backing_kept_off``) once only leader lines run behind them. Where
        its letters meet a feature label's letters and the feature labels make way, they make way off the letters and
        the backing (``_kept_letters``, CIR-RGN-YIELD) and the drawer backs the label by what is left: the labels
        whose letters stay and its backing meets. Where the backing meets no label's letters or backing, nothing
        refuses it: straight letters lie within it, so they meet no label either and nothing is measured further;
        curved letters and their backing are cut into chords that need not hold them, so only whether the letters
        meet letters that stay is measured. The obstacle at index ``skip`` is not counted."""

        touched, meets = self._backing_meets(label, skip)
        if not touched:
            return label.arc is not None and self._meets_staying_letters(label, skip)
        met = self.overlaps(label, skip)
        if met.staying_letters:
            return True
        if met.feature_letters:
            met = met._replace(feature_letters=False)
            meets = frozenset(at for at in meets if self._stays(self._labels[at]))
        return bool(self.backing_kept_off(label, met, skip, meets=meets))

    def backing_kept_off(
        self, label: CircularAnnotationLabel, met: _Overlaps, skip: int | None = None, *, meets: frozenset[int] | None = None
    ) -> frozenset[int]:
        """The labels of the index, by index, that keep ``label``'s backing off where the drawer would back it, only
        leader lines running behind its letters (``met``, what they overlap, ``_Overlaps.only_leaders``,
        CIR-RGN-FRONT): those whose letters its backing, as drawn (``_backing``), meets, a feature label's backing and
        underline among them; another region label's backing alone keeps it off nowhere (white over white hides no
        letters, as Linear's ``LabelObstacle.meets``). None where it is backed or would not be. The rule the drawer backs a label by (``_TrackLabelPlacing._settled``); the placer
        reads it through ``leaders_stay``. The obstacle at index ``skip`` is not counted. ``meets``: what the backing
        meets (``_backing_meets``), where it is measured already."""

        if not met.only_leaders:
            return frozenset()
        return self._backing_meets(label, skip)[1] if meets is None else meets

    def _meets_staying_letters(self, label: CircularAnnotationLabel, skip: int | None) -> bool:
        """Whether ``label``'s letters meet, no clearance kept, the letters (or backing) of a label of the index
        whose letters stay (``_stays``): ``overlaps(label, skip).staying_letters``, with no leader line measured."""

        near = _grown_label_parts(label.parts, 0.0)
        reach = union_aabbs(box for box, _ in near)
        return reach is not None and any(
            at != skip and self._stays(obstacle) and _meets_parts(near, reach, obstacle)
            for at, obstacle in enumerate(self._labels)
        )

    def _backing_meets(self, label: CircularAnnotationLabel, skip: int | None) -> tuple[frozenset[int], frozenset[int]]:
        """The labels of the index, by index, whose parts ``label``'s backing, as drawn (``_backing``), meets, and
        those of them whose letters it meets: a region label's letters, not its backing
        (``CircularObstacleLabel.letters``), and all of every other label's parts. The obstacle at index ``skip`` is
        not counted."""

        backing = _boxed_parts(_backing(label, outward=self._outward).parts)
        reach = union_aabbs(box for box, _ in backing)
        if reach is None:
            return frozenset(), frozenset()
        touched = frozenset(
            at for at, obstacle in enumerate(self._labels) if at != skip and _meets_parts(backing, reach, obstacle)
        )
        return touched, frozenset(
            at
            for at in touched
            if (letters := self._labels[at].letters) is None or _meets_parts(backing, reach, letters)
        )

    def covered(self, label: CircularAnnotationLabel, skip: int | None = None) -> float:
        """How much of ``label``'s letters the letters (or backing) that stay drawn over them cover
        (``label_ink_covered``): those of labels whose letters stay (``_stays``), not a feature label's where the
        feature labels make way for a region label over their letters (CIR-RGN-YIELD). The obstacle at index ``skip``
        is not counted."""

        box = label.ink_bounds
        return label_ink_covered(
            label.parts,
            (
                part
                for at, obstacle in enumerate(self._labels)
                if at != skip and self._stays(obstacle) and obstacle.box is not None and obstacle.box.intersects(box)
                for part_box, part in obstacle.parts
                if part_box.intersects(box)
            ),
        )

    def overlaps(self, label: CircularAnnotationLabel, skip: int | None = None) -> _Overlaps:
        """What ``label``'s letters overlap (see the class); the obstacle at index ``skip`` is not counted."""

        hits = list(zip(self._labels, self._hits(label, 0.0, skip)))
        return _Overlaps(
            frozenset(at for at, (_obstacle, (parts, segments)) in enumerate(hits) if parts or segments),
            any(obstacle.feature and parts for obstacle, (parts, _segments) in hits),
            any(not obstacle.feature and parts for obstacle, (parts, _segments) in hits),
            any(obstacle.feature and segments > 0 for obstacle, (_parts, segments) in hits),
            any(parts and self._stays(obstacle) for obstacle, (parts, _segments) in hits),
        )

    def _hits(self, label: CircularAnnotationLabel, kept: float, skip: int | None) -> Iterator[tuple[bool, int]]:
        """For each obstacle label, whether the letters grown by ``kept`` meet its parts, and how many of its leader
        segments they meet within ``kept`` plus the segment's half width; none for the one at index ``skip``."""

        near = _grown_label_parts(label.parts, kept)
        reach = union_aabbs(box for box, _ in near)
        if reach is None:
            return iter(())
        # The letters grown by each distinct segment clearance (one per leader width), made once per call.
        line_near = {
            distance: _grown_label_parts(label.parts, distance)
            for distance in {kept + half_width for half_width in self._half_widths}
        }
        line_reach = {distance: union_aabbs(box for box, _ in parts) for distance, parts in line_near.items()}
        # An obstacle whose parts and segments all lie outside every box the letters reach meets none of them: it is
        # skipped before either is paired with the letters.
        anywhere = union_aabbs([reach, *(box for box in line_reach.values() if box is not None)])
        assert anywhere is not None

        def segments_met(obstacle: _IndexedLabel) -> int:
            return sum(
                1
                for box, segment, half_width in obstacle.segments
                if (reach_at := line_reach[kept + half_width]) is not None
                and reach_at.intersects(box)
                and any(
                    part_box.intersects(box) and segment_intersects_polygon(segment, part, touching=False)
                    for part_box, part in line_near[kept + half_width]
                )
            )

        return (
            (False, 0)
            if at == skip or obstacle.extent is None or not anywhere.intersects(obstacle.extent)
            else (_meets_parts(near, reach, obstacle), segments_met(obstacle))
            for at, obstacle in enumerate(self._labels)
        )


def _origin_distance(polygon: Sequence[Point]) -> float:
    """How near the circle centre a convex polygon that does not hold it comes."""

    def to_segment(a: Point, b: Point) -> float:
        dx, dy = b[0] - a[0], b[1] - a[1]
        length = dx * dx + dy * dy
        t = 0.0 if length == 0.0 else max(0.0, min(1.0, -(a[0] * dx + a[1] * dy) / length))
        return math.hypot(a[0] + t * dx, a[1] + t * dy)

    return min(to_segment(polygon[at], polygon[(at + 1) % len(polygon)]) for at in range(len(polygon)))


class _RingLetters(NamedTuple):
    """A label's letters (convex parts around the circle centre) as ``region_labels_close_on_one_ring`` reads them:
    the parts, each with its box, the box around them all, and how near the centre and how far from it they come.
    Measured once for each label (``_ring_letters``)."""

    parts: Sequence[Polygon]
    boxed: list[BoxedPart]
    box: Aabb
    near: float
    far: float


def _ring_letters(parts: Sequence[Polygon]) -> _RingLetters:
    return _RingLetters(
        parts,
        [(_box(part), part) for part in parts],
        _box([point for part in parts for point in part]),
        min(_origin_distance(part) for part in parts),
        max(math.hypot(x, y) for part in parts for x, y in part),
    )


def _close_on_one_ring(first: _RingLetters, second: _RingLetters, em: float) -> bool:
    """``region_labels_close_on_one_ring`` of two labels' letters measured once each (``_ring_letters``)."""

    if not first.box.intersects(second.box, em):
        return False
    shared = min(first.far, second.far) - max(first.near, second.near)
    if shared < 0.5 * min(first.far - first.near, second.far - second.near):
        return False
    return boxed_parts_meet(_grown_label_parts(first.parts, em), second.boxed)


def region_labels_close_on_one_ring(first: Sequence[Polygon], second: Sequence[Polygon], em: float) -> bool:
    """Whether two region labels' letters, convex parts around the circle centre, stand end to end closer than a
    reading gap: on one ring (how near the centre and how far from it they come overlap by at least half the narrower
    of the two) and within ``em``, one em of the larger font, of each other. Two such labels read as one phrase. The
    one test of it: the placer ranks a place by how many labels it is close to (``_fewest``), and the tests read drawn
    figures with it."""

    return _close_on_one_ring(_ring_letters(first), _ring_letters(second), em)


def label_ink_covered(parts: Sequence[Polygon], others: Iterable[Polygon]) -> float:
    """How much of a label's letters (``parts``, convex shapes that do not overlap each other) the convex parts
    ``others`` of other labels cover, in square pixels; ink under two of them counts twice. A label hidden under
    another reads as one label, or with it as a false one: of places that overlap as many labels, the placer takes
    the less covered (``_fewest``), and the tests read drawn figures with it. In thousandths of a square pixel, so
    that places covered alike rank alike rather than by the rounding of their outlines."""

    boxed = [(_box(part), part) for part in parts]
    total = 0.0
    for other in others:
        other_box = _box(other)
        total += sum(convex_polygons_overlap_area(part, other) for box, part in boxed if box.intersects(other_box))
    return round(total, 3)


def _close_labels(
    label: CircularAnnotationLabel,
    others: Iterable[tuple[CircularAnnotationLabel, _RingLetters]],
    *,
    most: int | None = None,
) -> int:
    """How many of ``others`` (each with its letters, ``_ring_letters``) stand close beside ``label`` on its ring
    (``region_labels_close_on_one_ring``). With ``most``, counting stops once the count is above it."""

    if not label.parts:
        return 0
    letters = _ring_letters(label.parts)
    total = 0
    for other, other_letters in others:
        if other.parts and _close_on_one_ring(letters, other_letters, max(label.font_size, other.font_size)):
            total += 1
            if most is not None and total > most:
                break
    return total


def _backed(label: CircularAnnotationLabel, *, outward: bool) -> CircularAnnotationLabel:
    """``label`` on its backing (``_backing``)."""

    return replace(label, backing_shape=_backing(label, outward=outward))


def _upright_ink(label: CircularAnnotationLabel) -> Aabb:
    """A straight label's ink box in its own frame: turned back about its centre, so its height runs along y."""

    turn = math.radians(label.rotation)
    cos, sin = math.cos(turn), math.sin(turn)
    return _box([
        (label.x + (x - label.x) * cos + (y - label.y) * sin, label.y - (x - label.x) * sin + (y - label.y) * cos)
        for x, y in label.parts[0]
    ])


def _backing(label: CircularAnnotationLabel, *, outward: bool) -> TurnedBacking | SectorBacking:
    """The backing ``label`` is drawn on (CIR-RGN-FRONT, ``label_backing``): its letters padded as Linear's, but toward
    its mark no further than ``label_offset`` (the gap the letters keep from the mark), so it never covers its mark."""

    near, far = label.ink_radii
    if label.arc is not None:
        anchor = math.atan2(label.y, label.x)
        turns = [
            anchor + (math.atan2(y, x) - anchor + math.pi) % (2.0 * math.pi) - math.pi for part in label.parts for x, y in part
        ]
        edge = near - label.label_offset if outward else far + label.label_offset
        return sector_backing(near, far, min(turns), max(turns), label.font_size, edge=edge)
    # Straight text: its ink box in its own frame, and the direction of the centre in that frame (toward the mark
    # when outward).
    turn = math.radians(label.rotation)
    cos, sin = math.cos(turn), math.sin(turn)
    ink = _upright_ink(label)
    toward = (-label.x * cos - label.y * sin, label.x * sin - label.y * cos)
    if not outward:
        toward = (-toward[0], -toward[1])

    def clear_of_mark(polygon: Sequence[Point]) -> bool:
        if outward:
            return _origin_distance(polygon) >= near - label.label_offset - 1e-6
        return max(math.hypot(x, y) for x, y in polygon) <= far + label.label_offset + 1e-6

    return turned_backing(
        ink, label.font_size, rotation=label.rotation, center=(label.x, label.y), toward=toward, clear=clear_of_mark
    )


def _reach(label: CircularAnnotationLabel, inner_radius_px: float, outer_radius_px: float, outward: bool) -> float:
    """How far a label's letters, ``label_offset`` beyond them included, reach past its slot's band on its side."""

    near, far = label.ink_radii
    return far + label.label_offset - outer_radius_px if outward else inner_radius_px - near + label.label_offset


def _labels_reach(
    labels: Iterable[CircularAnnotationLabel], inner_radius_px: float, outer_radius_px: float, outward: bool
) -> float:
    """How far the farthest of ``labels`` reaches past its slot's band (``_reach``): negative when all end inside it,
    ``-inf`` when there is none. The one label room: the slot reserves it (``circular_annotation_label_room``, at
    least its band in ``_centred_bands``, up to the letters for a span's holder) and a label moved along its region
    stays within it (``circular_annotation_labels``)."""

    return max((_reach(label, inner_radius_px, outer_radius_px, outward) for label in labels), default=-math.inf)


def _label_centre_bp(annotation: ResolvedRegionAnnotation, *, join_origin: bool, record_length: int) -> float:
    """Where a region's centred label stands on its record's circle: ``label_place``, which gives it in the frame of
    the part it stands on (past the record's end on a part joined across the origin or the display cut), turned
    back onto the record."""

    return annotation.label_midpoint_bp(join_origin=join_origin) % max(1, record_length)


class _Cleared(NamedTuple):
    """A label at one place as ``_clear_of_marks`` clears it off the other marks of its track, one step of that
    clearing, and how many other marks its letters still meet there."""

    label: CircularAnnotationLabel
    marks: int


class _Conflicts(Protocol):
    """A placer's count for a label (its cost, ``_ObstacleIndex.conflicts``; the labels it stands close beside,
    ``_close_labels``), counted no further than above ``most``."""

    def __call__(self, label: CircularAnnotationLabel, *, most: int | None = None) -> int: ...


# A place's counts, ranked in order (``_fewest``): conflicts, other marks met, letters covered (px^2), close labels.
_Counts: TypeAlias = tuple[int, int, float, int]


class _Ranks(NamedTuple):
    """What ranks a label's places, in order (``_fewest``): its ``conflicts`` (what stays drawn over its letters,
    then the other labels and leader segments they meet), then the other marks met, then how much of its letters
    other labels cover (``label_ink_covered``), then how many region labels it stands ``close`` beside on its ring
    (``region_labels_close_on_one_ring``)."""

    conflicts: _Conflicts
    covered: Callable[[CircularAnnotationLabel], float]
    close: _Conflicts


def _fewest(
    steps: Sequence[_Cleared], ranks: _Ranks, below: _Counts | None = None
) -> tuple[_Counts, _Cleared]:
    """The step of a label's clearing (``_clear_of_marks``) whose letters meet the fewest ``ranks.conflicts`` (what
    stays drawn over them, then other labels and their leaders), then meet the fewest other marks, then have the
    least ink covered by other labels, then stand close beside the fewest region labels on their ring, the most
    cleared on a tie: clearing a mark is never bought with a label overlap, nor a label hidden less or standing apart
    with either; of places as clear, the one less hidden under labels it overlaps is taken before one beside fewer
    labels. With its counts, in that order.

    With ``below``, the counts are exact only when they are below it; else they are any counts not below it (the
    search keeps a place only with fewer than every place before, ``nearest_fewest_conflicts``): a step is counted
    only as far as it could still come below ``below`` and every step before it."""

    best: tuple[_Counts, _Cleared] | None = None
    for step in reversed(steps):
        beat = below if best is None else best[0] if below is None else min(below, best[0])
        # Fewer than ``beat``: as many conflicts while a later count could still come below it (fewer marks, or as
        # many and less covered or fewer close labels); else one fewer.
        tie = beat is None or step.marks < beat[1] or (step.marks == beat[1] and (beat[2] > 0.0 or beat[3] > 0))
        most = None if beat is None else beat[0] - (not tie)
        if most is not None and most < 0:
            continue
        met = ranks.conflicts(step.label, most=most)
        # As many conflicts and marks as ``beat`` with no later count that could come below it: not counted further.
        if beat is not None and ((met, step.marks) > beat[:2] or (not tie and (met, step.marks) == beat[:2])):
            continue
        # Letters that meet no label, within the clearance, are covered by none.
        covered = ranks.covered(step.label) if met else 0.0
        if beat is not None and (met, step.marks, covered) > beat[:3]:
            continue
        # As many conflicts, marks and as covered as ``beat``: the close labels are counted only as far as they could
        # come below it.
        close_most = None if beat is None or (met, step.marks, covered) < beat[:3] else beat[3] - 1
        if close_most is not None and close_most < 0:
            continue
        count = (met, step.marks, covered, ranks.close(step.label, most=close_most))
        if best is None or count < best[0]:
            best = (count, step)
        if not any(count):
            break
    if best is None:
        assert below is not None
        return below, steps[-1]
    return best


def _region_places(
    annotation: ResolvedRegionAnnotation, default: CircularAnnotationLabel, *, record_length: int, join_origin: bool
) -> tuple[float, set[float]]:
    """The places a label may take along its own region (``_along_region``): its default, the region's label midpoint,
    and a place every pixel of arc at the default label's radius over each of the region's segments, unwrapped around
    the default so that "nearest" is measured along the circle."""

    length = max(1, record_length)
    centre = _label_centre_bp(annotation, join_origin=join_origin, record_length=record_length)
    step = max(1e-9, length / (2.0 * math.pi * max(1.0, math.hypot(default.x, default.y))))
    candidates: set[float] = {centre}
    for start, end in annotation.geometry_segments:
        steps = max(1, math.ceil((float(end) - float(start)) / step))
        for index in range(steps + 1):
            position = float(start) + (float(end) - float(start)) * index / steps
            candidates.add(centre + ((position - centre + 0.5 * length) % length - 0.5 * length))
    return centre, candidates


def _along_region(
    annotation: ResolvedRegionAnnotation,
    default: CircularAnnotationLabel,
    label_at: Callable[[float], Sequence[_Cleared]],
    *,
    record_length: int,
    fits: Callable[[CircularAnnotationLabel], bool],
    ranks: _Ranks,
    join_origin: bool,
) -> tuple[float, _Cleared]:
    """The label moved along its own region to the clear place nearest its default (OV-1173, the Linear rule), and
    that place.

    Its centre stays over one of the region's segments, sampled every pixel of
    arc at the label's radius; a place whose letters would reach past the
    slot's label room (``fits``) is not taken. At each place the label is
    cleared off other marks only as far as that meets no more conflicts
    (``_fewest``). A place is clear when its letters meet no conflict and no
    other mark and stand close beside no region label on their ring
    (``region_labels_close_on_one_ring``). With no clear place the label takes
    the place with the fewest conflicts, then the fewest other marks met, then
    the least of its letters covered by other labels, then the fewest close
    labels, nearest its default.
    """

    length = max(1, record_length)
    centre, candidates = _region_places(annotation, default, record_length=record_length, join_origin=join_origin)
    labels: dict[float, _Cleared] = {}
    # The search keeps a place only with fewer than every place it tried before: the fewest so far bound the count
    # (``_fewest``).
    fewest: _Counts | None = None
    fitting = ranks._replace(
        conflicts=lambda label, most=None: ranks.conflicts(label, most=most) if fits(label) else sys.maxsize
    )

    def count(position: float) -> _Counts:
        nonlocal fewest
        counts, labels[position] = _fewest(label_at(position % length), fitting, fewest)
        fewest = counts if fewest is None else min(fewest, counts)
        return counts

    place = nearest_fewest_conflicts(centre, candidates, count)
    return place, labels[place]


class _TrackMarks(NamedTuple):
    """The paint of a track's marks that labels keep off (``_mark_ink``), an outlined band's whole area included (a
    label inside its outline reads as its label), not a highlight's, a tint letters may lie on: each ink with the arc
    it paints on, and the id of the annotation whose mark it is."""

    inks: InkArcs
    owners: tuple[str, ...]


def _track_marks(
    track: ResolvedAnnotationTrack,
    placements: Sequence[PlacedRegionAnnotation],
    lane_width: float,
    *,
    record_length: int,
    ring: AnnotationRing,
    params: AnnotationTrackParams,
) -> _TrackMarks:
    owned = [
        (placement.annotation.id, ink)
        for placement in placements
        if placement.annotation.mark != "highlight"
        for ink in _mark_ink(
            track, placement, lane_width, {}, record_length=record_length, ring=ring, params=params, area=True
        )
    ]
    return _TrackMarks(InkArcs([ink for _owner, ink in owned]), tuple(owner for owner, _ink in owned))


class _FirstStep(NamedTuple):
    """The first step of a label's clearing at one place (``_first_clearing_step``): the label ``label_at`` places
    there with the other marks it meets, and those marks' bands by index (none where it is not cleared further)."""

    cleared: _Cleared
    met: Mapping[int, RadialBand]


def _marks_met(
    label: CircularAnnotationLabel, marks: _TrackMarks, annotation_id: str, met: Mapping[int, RadialBand]
) -> dict[int, RadialBand]:
    """The marks of ``marks`` but its own (``annotation_id``) and those already ``met`` whose paint ``label``'s
    letters, grown by ``label_offset``, meet: the band of each by index."""

    if not label.parts:
        return {}
    middle = math.atan2(label.y, label.x)
    turns = [(math.atan2(y, x) - middle + math.pi) % (2.0 * math.pi) - math.pi for part in label.parts for x, y in part]
    # Display turns run clockwise from the top; screen angles from 3 o'clock.
    start = (middle + min(turns) + 0.5 * math.pi) / (2.0 * math.pi) % 1.0
    end = start + (max(turns) - min(turns)) / (2.0 * math.pi)
    near, far = label.ink_radii
    reach = RadialBand(near - label.label_offset, far + label.label_offset)
    return {
        index: band
        for index in marks.inks.near(start, end)
        if index not in met
        and marks.owners[index] != annotation_id
        and (band := ink_meeting_band(marks.inks.inks[index], start, end, reach)) is not None
    }


def _first_clearing_step(
    position_bp: float,
    *,
    label_at: Callable[..., CircularAnnotationLabel],
    marks: _TrackMarks,
    annotation_id: str,
    anchor_bp: float,
    mark_edge: float,
    outward: bool,
) -> _FirstStep:
    """The first step of ``_clear_of_marks`` at ``position_bp``: the label ``label_at`` places there, and the other
    marks of ``marks`` (but its own, ``annotation_id``) it meets.

    A label at its anchor (``anchor_bp``, ``_label_centre_bp``) whose letters keep just ``label_offset`` from its
    own ``mark_edge`` stands where the lane rooms measured it (``label_anchor``), clear of the marks of the lanes it
    would cross (``_lane_rooms``): it meets none and is not cleared again. A label moved along its region, or pushed
    past its mark by a ring, stands where no room was measured, and clears the marks it meets."""

    label = label_at(position_bp)
    near, far = label.ink_radii
    pushed = (
        near > mark_edge + label.label_offset + LAYOUT_EPSILON
        if outward
        else far < mark_edge - label.label_offset - LAYOUT_EPSILON
    )
    if position_bp == anchor_bp and not pushed:
        return _FirstStep(_Cleared(label, 0), {})
    met = _marks_met(label, marks, annotation_id, {})
    return _FirstStep(_Cleared(label, len(met)), met)


def _clear_of_marks(
    position_bp: float,
    *,
    first: Callable[[float], _FirstStep],
    label_at: Callable[..., CircularAnnotationLabel],
    marks: _TrackMarks,
    annotation_id: str,
    rings: Sequence[RadialBand],
) -> tuple[_Cleared, ...]:
    """The label at ``position_bp`` as its ``first`` clearing step leaves it (``_first_clearing_step``), then with
    its letters ``label_offset`` beyond the paint of every mark of ``marks`` but its own (``annotation_id``) they
    meet, cleared as the rings are (``_cleared_radius``), again until they meet no other (OV-4109): each step, the
    last clear of every other mark."""

    step, first_met = first(position_bp)
    if not first_met:
        return (step,)
    met = dict(first_met)
    steps = [step]
    while True:
        label = label_at(position_bp, rings=(*rings, *met.values()))
        more = _marks_met(label, marks, annotation_id, met)
        if not more:
            break
        steps.append(_Cleared(label, len(more)))
        met.update(more)
    return (*steps, _Cleared(label, 0))


def circular_annotation_labels(
    track: ResolvedAnnotationTrack,
    *,
    record_index: int,
    record_length: int,
    inner_radius_px: float,
    outer_radius_px: float,
    side: str,
    font_family: str,
    params: AnnotationTrackParams,
    rings: Sequence[RadialBand] = (),
    obstacles: CircularLabelObstacles | None = None,
    covers_slots: bool = False,
) -> CircularAnnotationLabels:
    """The labels of one record's annotation track, around the centre of the circle.

    Each label's painted letters keep ``label_offset`` from the painted edge of
    its mark (stroke included), outward or, on an ``inside`` slot, inward, at
    the label's own turn (OV-849, the Linear rule of OV-844). A painted ring of
    ``rings`` (the axis circle) that the letters would meet, or come within
    ``label_offset`` of, is cleared the same way beyond its paint. A span that
    ``covers_slots`` measures the gap from its band's edge, or from the mark's
    paint where it passes that edge (OD-R1174 F1, the Linear span rule), so its
    letters stay off every ring it covers.

    A label sits at its region's midpoint. With ``obstacles``, a label whose
    letters meet one, or a label of this track placed before it, moves along
    its region (``_along_region``) within the room the default places take, to
    a place where it keeps a letter. A label whose letters meet only leader
    lines there is drawn in front of them on a backing (``_backed``,
    CIR-RGN-FRONT) unless the backing would cover another label's letters or
    backing. A label that still overlaps an earlier label of this track has
    that earlier label re-placed once along its own region, the later one an
    obstacle, kept where it overlaps less (``_TrackLabelPlacing.placed``,
    OV-4108). A label whose letters still meet a feature label's letters there
    is reported
    (``CircularAnnotationLabels.over_feature_letters``), with its other places
    where the feature labels may make way instead
    (``CircularAnnotationLabels.other_places``); a label the feature
    labels then made way for is drawn at that place
    (``CircularLabelObstacles.made_way``, CIR-RGN-YIELD). A label whose cut
    at its midpoint keeps no letter, or that the track leaves out for want of
    a letter, is left out (``CircularAnnotationLabels.without_letters``).
    """

    if not params.show_labels:
        return CircularAnnotationLabels((), ())
    placements, lane_width = _record_lanes(
        track, record_index=record_index, inner_radius_px=inner_radius_px, outer_radius_px=outer_radius_px, params=params
    )
    outward = side != "inside"
    marks = _track_marks(
        track,
        placements,
        lane_width,
        record_length=record_length,
        ring=AnnotationRing(inner_radius_px, outer_radius_px, side),
        params=params,
    )
    entries: list[
        tuple[ResolvedRegionAnnotation, Callable[[float], _FirstStep], Callable[[float], tuple[_Cleared, ...]]]
    ] = []
    for placement in placements:
        annotation = placement.annotation
        # A label the track leaves out (no room, or cut by its clip) is not drawn, placed or given room; one it leaves
        # out for want of a letter is counted below.
        if not (track.draws_label(annotation) or track.leaves_out_letters(annotation)):
            continue
        style = effective_annotation_style(annotation, params)
        lane_inner, lane_outer = _lane_radii(
            track,
            placement,
            lane_width,
            side=side,
            inner_radius_px=inner_radius_px,
            outer_radius_px=outer_radius_px,
            params=params,
        )
        reach = circular_annotation_mark_reach(annotation, style, lane_width)
        if covers_slots:
            inset = outer_radius_px - lane_outer if outward else lane_inner - inner_radius_px
            beyond = past_span_edge(reach, inset)
            mark_edge = outer_radius_px + beyond if outward else inner_radius_px - beyond
        else:
            centre = 0.5 * (lane_inner + lane_outer)
            mark_edge = centre + reach.from_centre if outward else centre - reach.from_centre
        size = annotation_label_font_size(style, track.label_font_size)
        label_at = partial(
            _label_at,
            annotation_id=annotation.id,
            runs=italic_markup_runs(annotation.label),
            record_length=record_length,
            mark_edge=mark_edge,
            outward=outward,
            gap=float(style.label_offset),
            font=_label_font(font_family, size, style.label_orientation),
            color=style.label_color,
            rings=rings,
        )
        # Each place's first clearing step is measured once and read alone by the first pass; the later steps,
        # continued from it, only where they are read.
        first = _once_each(partial(
            _first_clearing_step,
            label_at=label_at,
            marks=marks,
            annotation_id=annotation.id,
            anchor_bp=_label_centre_bp(annotation, join_origin=track.join_origin, record_length=record_length),
            mark_edge=mark_edge,
            outward=outward,
        ))
        entries.append(
            (
                annotation,
                first,
                _once_each(partial(
                    _clear_of_marks, first=first, label_at=label_at, marks=marks, annotation_id=annotation.id, rings=rings
                )),
            )
        )
    # A label's default place is cleared off every other mark: the room the track takes.
    defaults = [
        cleared(_label_centre_bp(annotation, join_origin=track.join_origin, record_length=record_length))[-1].label
        for annotation, _first, cleared in entries
    ]
    letterless = [label.keeps_no_letter or track.leaves_out_letters(entry[0]) for entry, label in zip(entries, defaults)]
    without_letters = tuple(label for label, left_out in zip(defaults, letterless) if left_out)
    kept = [(entry, label) for entry, label, left_out in zip(entries, defaults, letterless) if not left_out]
    if obstacles is None:
        return CircularAnnotationLabels(tuple(label for _entry, label in kept), without_letters)
    room = _labels_reach((label for _entry, label in kept), inner_radius_px, outer_radius_px, outward)
    placing = _TrackLabelPlacing(
        tuple(_TrackLabelEntry(*entry, default) for entry, default in kept),
        obstacles,
        lambda label: not label.keeps_no_letter and _reach(label, inner_radius_px, outer_radius_px, outward) <= room + 1e-9,
        record_length=record_length,
        join_origin=track.join_origin,
        outward=outward,
    )
    track_labels = placing.placed()
    return CircularAnnotationLabels(
        track_labels.drawn,
        without_letters,
        track_labels.overlapped,
        {label.annotation_id: _kept_letters(label, obstacles.clearance, outward=outward) for label in track_labels.drawn},
        track_labels.over_feature_letters,
        track_labels.other_places,
    )


class _TrackLabelEntry(NamedTuple):
    """One label of a track to place: its annotation, its letters at a place along the circle with the first step
    of their clearing off other marks (``_first_clearing_step``), and each step of that clearing
    (``_clear_of_marks``), and those letters at its midpoint, cleared."""

    annotation: ResolvedRegionAnnotation
    first_at: Callable[[float], _FirstStep]
    label_at: Callable[[float], tuple[_Cleared, ...]]
    default: CircularAnnotationLabel


class _TrackLabelPlacement(NamedTuple):
    """A track's labels as ``_TrackLabelPlacing.placed`` places them, in the track's order: the drawn
    labels, what each still overlaps by annotation id (``CircularAnnotationLabels.overlapped``), and the places of
    those whose letters meet a feature label's letters, with the other places of each of those
    (``CircularAnnotationLabels.other_places``)."""

    drawn: tuple[CircularAnnotationLabel, ...]
    overlapped: dict[str, frozenset[int]]
    over_feature_letters: tuple[RegionLabelPlace, ...]
    other_places: dict[str, tuple[RegionLabelOtherPlace, ...]]


@dataclass
class _DrawnRing:
    """The labels of a track drawn so far (``drawn``, which the placer changes in place), with each one's letters as
    ``_close_labels`` reads them, measured once for each label drawn at an index."""

    drawn: list[CircularAnnotationLabel]
    _letters: dict[int, tuple[CircularAnnotationLabel, _RingLetters]] = field(default_factory=dict)

    def _drawn_letters(self, at: int) -> tuple[CircularAnnotationLabel, _RingLetters]:
        kept = self._letters.get(at)
        if kept is None or kept[0] is not self.drawn[at]:
            kept = self._letters[at] = (self.drawn[at], _ring_letters(self.drawn[at].parts))
        return kept

    def close(self, label: CircularAnnotationLabel, skip: int | None = None, *, most: int | None = None) -> int:
        """How many of the labels drawn so far (but the one at ``skip``) ``label`` stands close beside on its ring."""

        return _close_labels(
            label,
            (self._drawn_letters(at) for at in range(len(self.drawn)) if at != skip and self.drawn[at].parts),
            most=most,
        )


@dataclass(frozen=True)
class _TrackLabelPlacing:
    """How one record's track labels are placed off ``obstacles`` (``circular_annotation_labels``): each label in
    the track's order moves along its own region (``_along_region``) to a place that ``fits`` its room, clear of the
    obstacles and of the labels placed before it (OV-1173)."""

    entries: tuple[_TrackLabelEntry, ...]
    obstacles: CircularLabelObstacles
    fits: Callable[[CircularAnnotationLabel], bool]
    record_length: int
    join_origin: bool
    outward: bool

    def _along(
        self,
        entry: _TrackLabelEntry,
        ranks: _Ranks,
        *,
        cleared: bool,
    ) -> tuple[float, _Cleared]:
        """``entry``'s label moved along its region (``_along_region``); ``cleared`` off the other marks it meets or
        not (``_clear_of_marks``, its first step)."""

        return _along_region(
            entry.annotation,
            entry.default,
            entry.label_at if cleared else lambda position: (entry.first_at(position).cleared,),
            record_length=self.record_length,
            fits=self.fits,
            ranks=ranks,
            join_origin=self.join_origin,
        )

    def _settled(
        self, label: CircularAnnotationLabel, met: _Overlaps, index: _ObstacleIndex, skip: int | None = None
    ) -> tuple[CircularAnnotationLabel, _Overlaps, frozenset[int]]:
        """``label`` as drawn where its letters overlap ``met`` of ``index`` (but the obstacle at ``skip``): where only
        leader lines run behind them, in front of them on a backing that covers no other label's letters, nor a
        feature label's backing or underline (CIR-RGN-FRONT), a leader behind it no conflict; and the labels of
        ``index`` whose letters keep that backing off (``_ObstacleIndex.backing_kept_off``; none when it is backed or needs none)."""

        blockers = index.backing_kept_off(label, met, skip)
        if met.only_leaders and not blockers:
            return _backed(label, outward=self.outward), met._replace(met=frozenset()), blockers
        return label, met, blockers

    def _resettled(
        self, at: int, drawn: CircularAnnotationLabel, index: _ObstacleIndex
    ) -> tuple[CircularAnnotationLabel, frozenset[int], frozenset[int]]:
        """The drawn label at index ``at`` of ``index`` settled again (``_settled``) where it stands, against every
        other label of ``index``: as drawn, what its letters overlap of the obstacles and the labels before it, and
        what keeps its backing off."""

        label, met, blockers = self._settled(
            replace(drawn, backing_shape=None), index.overlaps(replace(drawn, backing_shape=None), at), index, at
        )
        return label, frozenset(other for other in met.met if other < at), blockers

    def _first(
        self, entry: _TrackLabelEntry, ranks: _Ranks, index: _ObstacleIndex, made_way: dict[str, float]
    ) -> tuple[float, int, CircularAnnotationLabel, _Overlaps, frozenset[int]]:
        """``entry``'s label placed in the first pass, not cleared off other marks: its place, the other marks it
        meets, and the label settled there (``_settled``). A place the feature labels made way at is kept while its
        letters still meet neither theirs nor an earlier region label's (a legend may have moved feature labels
        since); else the label moves along its region."""

        annotation = entry.annotation
        if annotation.id in made_way:
            pinned = _fewest(entry.label_at(made_way[annotation.id] % max(1, self.record_length)), ranks)[1]
            met = index.overlaps(pinned.label)
            if not (met.feature_letters or met.region_letters):
                return (made_way[annotation.id], pinned.marks, *self._settled(pinned.label, met, index))
        place, step = self._along(entry, ranks, cleared=False)
        return (place, step.marks, *self._settled(step.label, index.overlaps(step.label), index))

    def _other_places(
        self, entry: _TrackLabelEntry, place: float, drawn: CircularAnnotationLabel, index: _ObstacleIndex, at: int
    ) -> tuple[RegionLabelOtherPlace, ...]:
        """The other places along its region (``_region_places``) of ``entry``'s label, drawn at ``place`` over a
        feature label's letters (``drawn``, at index ``at`` of ``index``, which holds every label drawn), nearest its
        default first: where its letters, cleared off every other mark (``_clear_of_marks``, its last step), fit its
        room, meet no more conflicts than where it is drawn, meet a feature label's letters and no other region
        label's letters (the feature labels cannot clear those), and meet another set of labels than where it is drawn
        and at every place before, so each is a different way for the feature labels to make (OV-2041)."""

        most = index.conflicts(drawn, at)
        centre, candidates = _region_places(
            entry.annotation, entry.default, record_length=self.record_length, join_origin=self.join_origin
        )
        seen = {index.overlaps(drawn, at).met}
        found: list[RegionLabelOtherPlace] = []
        for position in sorted(candidates - {place}, key=lambda position: (abs(position - centre), position)):
            label = entry.label_at(position % max(1, self.record_length))[-1].label
            if not self.fits(label) or index.conflicts(label, at, most=most) > most:
                continue
            met = index.overlaps(label, at)
            if not met.feature_letters or met.region_letters or met.met in seen:
                continue
            seen.add(met.met)
            found.append(
                RegionLabelOtherPlace(
                    RegionLabelPlace(entry.annotation.id, position),
                    _kept_letters(label, self.obstacles.clearance, outward=self.outward),
                )
            )
        return tuple(found)

    def placed(self) -> _TrackLabelPlacement:
        """The labels placed in the track's order, not cleared off other marks; then each label that a later one
        still overlaps or that meets another mark, in that order, re-placed once along its own region with every
        other drawn label an obstacle, cleared off other marks (``_clear_of_marks``), kept where it overlaps fewer of
        them and of the obstacles than before, or just what it overlapped before, no more covered, and meets fewer
        other marks, close beside no more labels on its ring (OV-4108, OV-4109): clearing a mark is never bought with
        a label overlap, even with a label placed after it, nor with a label hidden further, nor with two labels read
        as one phrase. Each label's letters at a place
        are measured once (``_once_each``), and the obstacles and labels are boxed once, the moved label boxed again
        in its place."""

        index = _ObstacleIndex(self.obstacles, outward=self.outward)
        drawn: list[CircularAnnotationLabel] = []
        places: list[float] = []
        # What each label's letters overlap, without the clearance the places keep (OV-3015): the obstacles and the
        # labels before it, by index; and whether a feature label's letters are among them.
        overlapped: list[frozenset[int]] = []
        over_letters: list[bool] = []
        # What keeps each label's backing off, by index (``_settled``).
        blocked: list[frozenset[int]] = []
        # How many other marks each label's letters meet (``_Cleared.marks``).
        marks: list[int] = []
        made_way = {place.annotation_id: place.place_bp for place in self.obstacles.made_way}
        close = _DrawnRing(drawn).close
        ranks = _Ranks(index.conflicts, index.covered, close)

        for entry in self.entries:
            place, met_marks, label, met, blockers = self._first(entry, ranks, index, made_way)
            blocked.append(blockers)
            marks.append(met_marks)
            drawn.append(label)
            places.append(place)
            overlapped.append(met.met)
            over_letters.append(met.feature_letters)
            index.add(label)
        first = len(self.obstacles.labels)
        for at, entry in enumerate(self.entries):
            later = [other for other in range(at + 1, len(drawn)) if first + at in overlapped[other]]
            # The later labels whose backing this one keeps off: where it moves, they are settled again.
            backs = [other for other in range(at + 1, len(drawn)) if first + at in blocked[other]]
            if not (later or backs or marks[at]) or entry.annotation.id in made_way:
                continue
            # The label looks for a place clear of their backings as well as of their letters.
            for other in backs:
                index.put(first + other, _backed(drawn[other], outward=self.outward))
            skipped = _Ranks(
                partial(index.conflicts, skip=first + at), partial(index.covered, skip=first + at), partial(close, skip=at)
            )
            place, step = self._along(entry, skipped, cleared=True)
            for other in backs:
                index.put(first + other, drawn[other])
            label, met, blockers = self._settled(step.label, index.overlaps(step.label, first + at), index, first + at)
            before = drawn[at]
            index.put(first + at, label)
            settled = {other: self._resettled(first + other, drawn[other], index) for other in backs}
            # What the label and the labels settled again overlap, each pair counted once as ``overlapped`` counts
            # it, before and after the move. The move is kept where that falls; or, where the label meets fewer other
            # marks, where they overlap just what they overlapped before and it stands close beside no more labels
            # on its ring: clearing a mark moves no overlap onto another label and sets no two labels end to end.
            was = overlapped[at] | {first + other for other in later if other not in backs}
            now = frozenset(met_at for met_at in met.met if met_at - first not in settled)
            pairs_was = len(was) + sum(len(overlapped[other]) for other in backs)
            pairs_now = len(now) + sum(len(again) for _label, again, _blockers in settled.values())
            clears = (
                step.marks < marks[at]
                and now == was
                and all(again == overlapped[other] for other, (_label, again, _blockers) in settled.items())
                and skipped.covered(label) <= skipped.covered(before)
                and close(label, at) <= close(before, at)
            )
            if not (pairs_now < pairs_was or clears):
                index.put(first + at, before)
                continue
            drawn[at], places[at], over_letters[at], blocked[at], marks[at] = (
                label, place, met.feature_letters, blockers, step.marks
            )
            overlapped[at] = frozenset(other for other in met.met if other < first + at)
            for other in range(at + 1, len(drawn)):
                overlapped[other] = (
                    overlapped[other] | {first + at} if first + other in met.met else overlapped[other] - {first + at}
                )
            for other, (again, met_again, blockers_again) in settled.items():
                drawn[other], overlapped[other], blocked[other] = again, met_again, blockers_again
                index.put(first + other, again)
        return _TrackLabelPlacement(
            tuple(drawn),
            {entry.annotation.id: met for entry, met in zip(self.entries, overlapped)},
            tuple(
                RegionLabelPlace(entry.annotation.id, place)
                for entry, place, over in zip(self.entries, places, over_letters)
                if over
            ),
            {
                entry.annotation.id: self._other_places(entry, places[at], drawn[at], index, first + at)
                for at, entry in enumerate(self.entries)
                if over_letters[at]
            },
        )


class CircularLaneLabels(NamedTuple):
    """A track's labels as the lane packer's checks read them (``circular_annotation_lane_labels``): the ring its
    lanes take, the record length they were placed on, and the labels drawn for each record (record index, labels),
    placed among the track's own labels only."""

    ring: AnnotationRing
    record_length: int
    labels: tuple[tuple[int, tuple[CircularAnnotationLabel, ...]], ...]


# ``circular_annotation_lane_labels`` bound to where a slot's lanes stack: the labels of a track, its parameters and
# the extent its lanes take.
LaneLabelPlacer: TypeAlias = Callable[[ResolvedAnnotationTrack, AnnotationTrackParams, float], CircularLaneLabels]


def circular_annotation_lane_labels(
    track: ResolvedAnnotationTrack,
    params: AnnotationTrackParams,
    extent_px: float,
    *,
    font_family: str,
    record_length: int,
    lanes_from_px: float,
    outward: bool,
    clearance_px: float,
) -> CircularLaneLabels:
    """The labels ``circular_annotation_labels`` draws for each record of ``track``, the lanes taking ``extent_px``
    from ``lanes_from_px``, the radius they stack from (away from the centre, or toward it when not ``outward``), with
    the track's own labels as the only obstacles, kept ``clearance_px`` apart as where the drawing places them
    (``CircularLabelObstacles.clearance``): each label moved along its region where it comes that near one placed
    before it. The one placement the lane packer's checks read (``circular_annotation_lanes_meeting``,
    ``circular_annotation_labels_across_centre``)."""

    inner, outer = (lanes_from_px, lanes_from_px + extent_px) if outward else (lanes_from_px - extent_px, lanes_from_px)
    ring = AnnotationRing(max(0.0, inner), outer, "outside" if outward else "inside")
    return CircularLaneLabels(
        ring,
        record_length,
        tuple(
            (
                record_index,
                circular_annotation_labels(
                    track, record_index=record_index, record_length=record_length, inner_radius_px=ring.inner_radius_px,
                    outer_radius_px=ring.outer_radius_px, side=ring.side, font_family=font_family, params=params,
                    obstacles=CircularLabelObstacles(clearance=clearance_px),
                ).drawn,
            )
            for record_index in sorted({item.annotation.record_index for item in track.placements})
        ),
    )


def circular_annotation_lanes_meeting(
    track: ResolvedAnnotationTrack,
    params: AnnotationTrackParams,
    extent_px: float,
    *,
    placed: LaneLabelPlacer,
) -> frozenset[tuple[int, int, int]]:
    """The lanes (record index, row, lane) in which ``circular_annotation_labels`` draws two of ``track``'s labels over
    each other, the lanes taking ``extent_px``, its labels ``placed`` (``circular_annotation_lane_labels``). The lane
    packer's measure (``LabelSizing.meet``)."""

    met: set[tuple[int, int, int]] = set()
    for record_index, drawn in placed(track, params, extent_px).labels:
        lanes = {item.annotation.id: item.lane for item in track.placements if item.annotation.record_index == record_index}
        for index, first in enumerate(drawn):
            for second in drawn[index + 1 :]:
                lane = lanes[first.annotation_id]
                if lanes[second.annotation_id] == lane and any(
                    convex_polygons_intersect(one, other) for one in first.parts for other in second.parts
                ):
                    met.add((record_index, 0, lane))
    return frozenset(met)


def circular_annotation_labels_across_centre(
    track: ResolvedAnnotationTrack,
    params: AnnotationTrackParams,
    extent_px: float,
    *,
    placed: LaneLabelPlacer,
) -> frozenset[tuple[int, str]]:
    """The labels (record index, annotation id) of an inside track whose letters ``circular_annotation_labels`` draws
    over the centre of the circle and within their ``label_offset`` of another annotation's painted mark, or across the
    paint of their own mark (``_mark_ink``), its lanes taking ``extent_px`` toward the centre in the ring, and its labels,
    ``placed`` as ``circular_annotation_lanes_meeting`` reads them (``circular_annotation_lane_labels``).
    Letters too wide for the circle their mark leaves them are centred on the centre of the circle and come back across
    it, where no room keeps them clear of the marks they meet (LBL-ACROSS-CENTRE-OMIT; OV-2991, OV-3035). Letters that
    only come nearer their own mark than their ``label_offset`` are not counted. The lane packer's measure
    (``LabelSizing.across_centre``)."""

    ring, record_length, labels = placed(track, params, extent_px)
    met: set[tuple[int, str]] = set()
    for record_index, drawn in labels:
        across = [label for label in drawn if label.ink_radii[0] <= 0.0]
        if not across:
            continue
        placements, lane_width = _record_lanes(
            track, record_index=record_index, inner_radius_px=ring.inner_radius_px,
            outer_radius_px=ring.outer_radius_px, params=params,
        )
        strand_lanes = _strand_lanes(track, record_index=record_index, strand_bands_px=ring.strand_bands_px, params=params)
        marks = {
            placement.annotation.id: [
                part
                for ink in _mark_ink(
                    track, placement, lane_width, strand_lanes, record_length=record_length, ring=ring, params=params
                )
                for part in _ink_parts(ink)
            ]
            for placement in placements
        }
        met.update(
            (record_index, label.annotation_id)
            for label in across
            if any(
                convex_polygons_intersect(part if identity == label.annotation_id else grown_convex_polygon(part, label.label_offset), mark)
                for part in label.parts
                for identity, parts in marks.items()
                for mark in parts
            )
        )
    return frozenset(met)


def _ink_parts(ink: CircularInk) -> tuple[Sequence[Point], ...]:
    """A mark's paint (``circular_annotation_track_ink``) as convex parts: a ring's arc cut into sector parts
    (``annular_sector_parts``), a polygon as it is."""

    if isinstance(ink, CircularInkPolygon):
        return (ink.points,)
    if not isinstance(ink, CircularInkRing):
        return ()
    span = 1.0 if ink.end_turn - ink.start_turn >= 1.0 else (ink.end_turn - ink.start_turn) % 1.0
    return annular_sector_parts(
        ink.band.inner_px, ink.band.outer_px, position_angle(ink.start_turn + 0.5 * span, 1.0), 180.0 * span
    )


def _label_ink(font_family: str, font_size: float, orientation: str) -> LabelInk:
    """How a label's ink box is measured around its anchor (``_label_at``)."""

    return partial(
        label_ink_offsets,
        font_family=font_family,
        font_size=font_size,
        anchor="middle",
        baseline="alphabetic" if orientation in CURVED_LABEL_ORIENTATIONS else "central",
    )


def circular_annotation_mark_reach(
    annotation: ResolvedRegionAnnotation, style: RegionAnnotationStyle, lane_width: float
) -> MarkReach:
    """How far a Circular mark paints across its lane on its label's side (``MarkReach``), where its label stands
    ``label_offset`` beyond: a band fills its whole lane, and an arrow cap is drawn as a straight cap. The lane
    packer measures the same paint (``LabelSizing.reach``, ``circular_annotation_mark_past_lane``)."""

    return mark_reach(annotation, style, lane_width, fill_share=1.0, arrow_heads=False)


def circular_annotation_mark_past_lane(
    annotation: ResolvedRegionAnnotation, style: RegionAnnotationStyle, lane_width: float
) -> float:
    """How far a Circular mark paints past its lane's edge on its label's side (``circular_annotation_mark_reach``):
    the lane packer's ``MarkReachMeasure``."""

    return circular_annotation_mark_reach(annotation, style, lane_width).past_lane_edge


def circular_annotation_label_extent(
    annotation: ResolvedRegionAnnotation,
    style: RegionAnnotationStyle,
    font_size: float,
    place_bp: float,
    mark_offset_px: float,
    *,
    font_family: str,
    record_length: int,
    lanes_from_px: float,
    outward: bool,
) -> LabelExtent:
    """A region label's letters as ``circular_annotation_labels`` draws them at ``place_bp`` (``_label_at``),
    beside a mark whose edge lies ``mark_offset_px`` from ``lanes_from_px``, the radius the slot's lanes stack
    from: away from the centre, or toward it when not ``outward`` (an ``inside`` slot). The bp the letters reach
    along the circle on each side of the place, how far they reach across the lanes, and whether the label is drawn
    there (not when its cut keeps no letter, ``CircularAnnotationLabel.keeps_no_letter``): the lane packer's measure
    (``LabelSizing.extent``)."""

    edge = lanes_from_px + mark_offset_px if outward else lanes_from_px - mark_offset_px
    # The packer gives the place in the frame of the part it stands on, which runs on past the record's end where
    # it is joined across the origin or the display cut (``ResolvedRegionAnnotation.label_place``).
    place_bp %= max(1, record_length)
    label = _label_at(
        place_bp,
        annotation_id="",
        runs=italic_markup_runs(annotation.label),
        record_length=record_length,
        mark_edge=max(1.0, edge),
        outward=outward,
        gap=float(style.label_offset),
        font=_label_font(font_family, font_size, style.label_orientation),
        color="",
        rings=(),
    )
    centre = 360.0 * place_bp / max(1, record_length) - 90.0
    # Each corner's turn from the place, in degrees clockwise.
    turns = [
        (math.degrees(math.atan2(y, x)) - centre + 180.0) % 360.0 - 180.0 for part in label.parts for x, y in part
    ]
    bp_per_degree = record_length / 360.0
    near, far = label.ink_radii
    return LabelExtent(
        min(turns) * bp_per_degree, max(turns) * bp_per_degree, far - near, drawn=not label.keeps_no_letter
    )


# A curved label's text path stays just short of a whole circle (one SVG arc command); the text keeps one em clear of
# each end of it.
_MAX_HALF_PATH_DEG = 179.9
# What ends a curved label cut to fit its circle (OV-1210).
_CUT_MARK = "\u2026"
# A curved label cut to nothing but the ellipsis.
_CUT_ONLY: tuple[TextRun, ...] = ((_CUT_MARK, "normal"),)

LabelInk: TypeAlias = Callable[[Sequence[TextRun]], tuple[float, float, float, float]]

_Key = TypeVar("_Key", bound=Hashable)
_Measured = TypeVar("_Measured")


def _once_each(measure: Callable[[_Key], _Measured]) -> Callable[[_Key], _Measured]:
    """``measure``, run once for each argument: each text one curved label tries (``_curved_label``), each place
    along the circle one region label is tried at (``circular_annotation_labels``)."""

    kept: dict[_Key, _Measured] = {}

    def measured(key: _Key) -> _Measured:
        if key not in kept:
            kept[key] = measure(key)
        return kept[key]

    return measured


def _cleared_radius(
    extent: Callable[[float], tuple[float, float]],
    radius_for: Callable[[float], float],
    *,
    mark_edge: float,
    outward: bool,
    gap: float,
    rings: Sequence[RadialBand],
) -> tuple[float, tuple[float, float]]:
    """The anchor radius whose letters keep ``gap`` beyond ``mark_edge``, and beyond the paint of any ring of
    ``rings`` they would otherwise meet or come within ``gap`` of; and how near the centre and how far from it the
    letters come there (``extent``, measured once for each radius tried)."""

    edge = mark_edge
    radius = radius_for(edge + gap if outward else edge - gap)
    reach: tuple[float, float] | None = None
    for ring in sorted(rings, key=lambda band: band.inner_px if outward else -band.outer_px):
        near, far = reach = extent(radius) if reach is None else reach
        if outward and edge < ring.outer_px and ring.inner_px < far + gap:
            edge = ring.outer_px
        elif not outward and ring.inner_px < edge and near - gap < ring.outer_px:
            edge = ring.inner_px
        else:
            continue
        radius = radius_for(edge + gap if outward else edge - gap)
        reach = None
    return radius, extent(radius) if reach is None else reach


def _label_at(
    position_bp: float,
    *,
    annotation_id: str,
    runs: tuple[TextRun, ...],
    record_length: int,
    mark_edge: float,
    outward: bool,
    gap: float,
    font: _LabelFont,
    color: str,
    rings: Sequence[RadialBand],
) -> CircularAnnotationLabel:
    """One label with its centre on the ray through ``position_bp``, ``gap`` beyond ``mark_edge`` (and any ring).

    Its ink box is measured around its anchor (``_label_ink``): on the central
    baseline for straight text, on the alphabetic baseline for curved text
    (``CURVED_LABEL_ORIENTATIONS``), whose glyphs are also measured one by one
    (``text_runs_glyph_outlines``), and whose shape is measured once for each
    half of the circle (``_LabelFont.shapes``).
    """

    angle = 360.0 * position_bp / max(1, record_length) - 90.0
    clear = partial(_cleared_radius, mark_edge=mark_edge, outward=outward, gap=gap, rings=rings)
    label = partial(
        CircularAnnotationLabel, annotation_id=annotation_id, font_size=font.size, color=color, label_offset=gap
    )
    ink = _label_ink(font.family, font.size, font.orientation)
    if font.orientation in CURVED_LABEL_ORIENTATIONS:
        # Text in the lower half reads anticlockwise with its tops toward the centre; elsewhere its tops face out.
        flipped = 0.0 < angle % 360.0 < 180.0
        key = (runs, mark_edge, gap, outward, flipped, tuple(rings))
        if key not in font.shapes:
            glyphs = partial(text_runs_glyph_outlines, font_family=font.family, font_size=font.size)
            font.shapes[key] = _curved_shape(
                runs, ink, glyphs, clear, flipped=flipped, outward=outward, font_size=font.size
            )
        return _curved_label(label, runs, angle, font.shapes[key], flipped=flipped, font_size=font.size)
    offsets = ink(runs)
    theta = math.radians(angle)
    rotation = _label_rotation(font.orientation, angle)
    turn = math.radians(rotation)
    # The ray's direction in the text's frame: the screen direction turned back by the label's rotation.
    direction = (math.cos(theta - turn), math.sin(theta - turn))
    radius, ink_radii = clear(
        partial(_ink_extent, direction=direction, offsets=offsets),
        partial(_label_radius, outward=outward, direction=direction, offsets=offsets),
    )
    x, y = circle_point(radius, angle)
    left, right, top, bottom = offsets
    cos, sin = math.cos(turn), math.sin(turn)
    return label(
        runs=runs,
        x=x,
        y=y,
        rotation=rotation,
        ink_radii=ink_radii,
        height=bottom - top,
        parts=(
            tuple(
                (x + cx * cos - cy * sin, y + cx * sin + cy * cos)
                for cx, cy in ((left, top), (right, top), (right, bottom), (left, bottom))
            ),
        ),
    )


class _CurvedShape(NamedTuple):
    """A curved label's letters as they stand on either half of the circle (``_curved_shape``), wherever along it:
    the text shown (cut to fit its circle or whole), its ink along the baseline from its anchor (left, right), how
    near the centre and how far from it its letters come, its baseline radius, and how far each way its standing
    glyphs turn (``GlyphsAlongCircle.half_turn``; None where no glyph is known)."""

    shown: tuple[TextRun, ...]
    left: float
    right: float
    near: float
    far: float
    radius: float
    ink_turn: float | None


_ShapeKey: TypeAlias = tuple[tuple[TextRun, ...], float, float, bool, bool, tuple[RadialBand, ...]]


class _LabelFont(NamedTuple):
    """How a label's letters are measured (``_label_at``): their font family, size and orientation; and, for a curved
    label, each shape they take (``_curved_shape``), measured once for each text, mark edge, gap, side, half of the
    circle and rings it is measured for: curved letters take one shape wherever they stand along the circle on one
    half of it, so a label tried at many places is measured once for each half (one per label, not per module: a
    custom font may take a family's name between renders)."""

    family: str
    size: float
    orientation: str
    shapes: dict[_ShapeKey, _CurvedShape]


def _label_font(family: str, size: float, orientation: str) -> _LabelFont:
    """A label's font (``_LabelFont``), with no shape measured yet."""

    return _LabelFont(family, size, orientation, {})


def _curved_shape(
    runs: tuple[TextRun, ...],
    ink: LabelInk,
    glyphs: Callable[[tuple[TextRun, ...]], GlyphOutlines],
    clear: Callable[[Callable[[float], tuple[float, float]], Callable[[float], float]], tuple[float, tuple[float, float]]],
    *,
    flipped: bool,
    outward: bool,
    font_size: float,
) -> _CurvedShape:
    """The shape of a label drawn along the circle, upright (OV-1210), on the half of the circle where it reads
    anticlockwise with its tops toward the centre (``flipped``) or on the other (``_CurvedShape``).

    The text keeps one em clear of each end of a path just short of a whole
    circle, measured on the circle its letters come nearest the centre on, and
    no two of its letters' ink overlap where they stand (``glyphs``, one by
    one); a text that does not is cut: it keeps its start and ends with an
    ellipsis, centred on the label like a whole one.
    """

    glyphs = _once_each(glyphs)

    @_once_each
    def placed(shown: tuple[TextRun, ...]) -> tuple[float, float, float, float, float]:
        """The ink of ``shown`` along its baseline (left, right), how near the centre and how far from it its
        letters come, and its baseline radius, cleared of its mark (and rings): measured once for each text tried."""

        left, right, top, bottom = ink(shown)
        low, high = (top, bottom) if flipped else (-bottom, -top)
        # Each glyph stands upright and unbent on the circle, so its corners off the ray through its middle reach
        # farther from the centre than its ink box along the ray (OV-2979). Where no glyph is known, the ink box's
        # extent moves one for one with the baseline radius.
        across = glyphs_across_circle(glyphs(shown))

        def extent(radius: float) -> tuple[float, float]:
            return (radius + low, radius + high) if across is None else across.radii(radius, tops_in=flipped)

        def radius_for(target: float) -> float:
            reach = (
                target - (low if outward else high)
                if across is None
                else across.radius_reaching(target, tops_in=flipped, nearest=outward)
            )
            # The nearest ink stays off the centre.
            return max(reach, 1e-6 - low)

        radius, (near, far) = clear(extent, radius_for)
        return left, right, near, far, radius

    @_once_each
    def standing(shown: tuple[TextRun, ...]) -> GlyphsAlongCircle:
        """The glyphs of ``shown`` standing along their baseline circle (``placed``)."""

        return glyphs_along_circle(glyphs(shown), placed(shown)[4], tops_in=flipped)

    def fits(shown: tuple[TextRun, ...]) -> bool:
        # The ink reaches at most this far each way from the label's middle along the circle its letters come
        # nearest the centre on, where they stand closest together (OV-2806): a circle about as small as the
        # letters, or letters pressed against the centre past their mark, leave no room for one. And no two letters'
        # ink overlaps: letters that stand apart on a line close up at their tops on the inner side of a circle.
        left, right, near, _far, _radius = placed(shown)
        return max(-left, right) <= math.radians(_MAX_HALF_PATH_DEG) * near - font_size and not standing(shown).meet()

    shown = runs if fits(runs) else _cut_to(runs, fits)
    return _CurvedShape(shown, *placed(shown), standing(shown).half_turn())


def _curved_label(
    label: Callable[..., CircularAnnotationLabel],
    runs: tuple[TextRun, ...],
    angle: float,
    shape: _CurvedShape,
    *,
    flipped: bool,
    font_size: float,
) -> CircularAnnotationLabel:
    """A label drawn along the circle through its anchor at ``angle`` in its ``shape`` there (``_curved_shape``); the
    label is ``cut`` where the shape shows less than ``runs``."""

    shown, left, right, near, far, radius, ink_turn = shape
    # The letters' shape turns as far each way as their ink box along the baseline; nearer the centre than the
    # baseline it turns as far as their ink does where that is further: a glyph does not bend to the circle, so there
    # it spans a wider turn than its arc on the baseline (OV-2851). Where no glyph is known, the ink box is measured
    # at the circle the letters come nearest the centre on.
    half_turn = 0.5 * (right - left) / radius
    inner_turn = 0.5 * (right - left) / near if ink_turn is None else ink_turn
    # Along the reading direction an offset is an arc length on the baseline; anticlockwise when flipped.
    sign = -1.0 if flipped else 1.0
    centre = angle + sign * math.degrees(0.5 * (left + right) / radius)
    x, y = circle_point(radius, angle)
    return label(
        runs=shown,
        x=x,
        y=y,
        rotation=0.0,
        ink_radii=(near, far),
        height=far - near,
        # Letters near the centre cover at most one turn (OV-2665: an inside lane that rooms carry past the centre).
        parts=(
            *annular_sector_parts(near, far, centre, min(180.0, math.degrees(half_turn))),
            *(
                annular_sector_parts(near, min(radius, far), centre, min(180.0, math.degrees(inner_turn)))
                if inner_turn > half_turn and near < radius
                else ()
            ),
        ),
        arc=CircularLabelArc(
            radius=radius,
            angle=angle,
            half_span=min(_MAX_HALF_PATH_DEG, math.degrees((max(-left, right) + font_size) / radius)),
            flipped=flipped,
        ),
        cut=shown != runs,
    )


def _cut_to(runs: tuple[TextRun, ...], fits: Callable[[tuple[TextRun, ...]], bool]) -> tuple[TextRun, ...]:
    """The longest start of ``runs``, ended with an ellipsis in the style of its last run, that ``fits`` its circle
    where its own letters stand (only the ellipsis when no start fits): a longer start reaches further along the
    circle and no less far across it, and holds the letters of a shorter one, so the starts that fit are the shorter
    ones."""

    def cut(length: int) -> tuple[TextRun, ...]:
        kept: list[TextRun] = []
        for text, style in runs:
            if length <= 0:
                break
            kept.append((text[:length], style))
            length -= len(text)
        while kept and not kept[-1][0].rstrip():
            kept.pop()
        if not kept:
            return _CUT_ONLY
        text, style = kept[-1]
        return (*kept[:-1], (text.rstrip() + _CUT_MARK, style))

    low, high = 0, sum(len(text) for text, _style in runs) - 1
    while low < high:
        middle = (low + high + 1) // 2
        if fits(cut(middle)):
            low = middle
        else:
            high = middle - 1
    return cut(low)


class CircularLabelRoom(NamedTuple):
    """What a slot's labels take at a band (``circular_annotation_label_room``): how far they reach beyond it on their
    side (``px``; negative when they end inside it, ``-inf`` when none is drawn), and whether the band leaves out, for
    want of a letter, a label the track draws where its lanes were packed (``drops_labels``; OV-2848): the slot may not
    stand there, or moving it would free room by losing labels."""

    px: float
    drops_labels: bool


def circular_annotation_label_room(
    track: ResolvedAnnotationTrack,
    *,
    record_index: int,
    record_length: int,
    band: RadialBand,
    side: str,
    font_family: str,
    params: AnnotationTrackParams,
    rings: Sequence[RadialBand] = (),
    covers_slots: bool = False,
) -> CircularLabelRoom:
    """How far the record's labels reach beyond the slot's ``band`` on their side (outward, or inward on an
    ``inside`` slot), ``label_offset`` beyond the letters included, so the next ring keeps that gap (OV-1192):
    negative when they stay inside the band, ``-inf`` when none is drawn. A slot reserves at least the band it draws
    (OV-4107); a span overlay's holder reserves up to the letters even inside the span's own band (OV-4109);
    for a span overlay, ``band`` is the stretched span band and ``covers_slots`` is set. Also whether the band leaves
    out a label the track draws (``ResolvedAnnotationTrack.draws_label``) because no letter of it fits its circle
    there (``CircularLabelRoom.drops_labels``).

    Labels moved along their regions stay within this room (``circular_annotation_labels``)."""

    outward = side != "inside"
    labels = circular_annotation_labels(
        track,
        record_index=record_index,
        record_length=record_length,
        inner_radius_px=band.inner_px,
        outer_radius_px=band.outer_px,
        side=side,
        font_family=font_family,
        params=params,
        rings=rings,
        covers_slots=covers_slots,
    )
    return CircularLabelRoom(
        _labels_reach(labels.drawn, band.inner_px, band.outer_px, outward),
        any((record_index, label.annotation_id) not in track.without_letters for label in labels.without_letters),
    )


def _label_text(
    label: CircularAnnotationLabel, font_family: str, definitions: dict[str, BaseElement], item_id: str
) -> Text:
    """A label's ``<text>``, its runs written by ``write_text_runs``; a curved label's path goes into the track's
    ``definitions``."""

    paint = {"fill": label.color, "stroke": "none", "font_size": label.font_size, "font_family": font_family}
    if label.arc is None:
        text = write_text_runs(
            Text("", insert=(label.x, label.y), text_anchor="middle", dominant_baseline="central", **paint), label.runs
        )
        if label.rotation:
            text.rotate(label.rotation, center=(label.x, label.y))
        return text
    # The annotation's DOM id carries its record, so records merged onto one canvas keep distinct paths: a merge that
    # renamed a colliding id would not reach the copied <textPath>, which writes its href from its own path object.
    path_id = stable_svg_id("circular_annotation_label_path", item_id)
    path = Path(id=path_id, d=label.arc.path, fill="none", stroke="none")
    definitions[path_id] = path
    text = Text("", text_anchor="middle", **paint)
    text.add(write_text_runs(TextPath(path, text="", startOffset="50%"), label.runs))
    return text


def _band_fill(mark: str, style: RegionAnnotationStyle) -> str:
    """The fill a band or highlight mark is drawn with."""

    return hatch_pattern_paint(style.hatch) if style.hatch else annotation_solid_fill(mark, style)


def _band_paint(
    target: Group,
    definitions: dict[str, BaseElement],
    annotation: ResolvedRegionAnnotation,
    style: RegionAnnotationStyle,
    part: MarkPart,
    start: float,
    end: float,
    record_length: int,
    inner: float,
    outer: float,
) -> str:
    """The fill of one part of a band or highlight mark: its hatch pattern (added to ``definitions``), its solid
    fill, or ``none`` over the steps of its gradient (added to ``target`` before the mark's outline)."""

    if style.hatch:
        definitions.setdefault(hatch_pattern_id(style.hatch), hatch_pattern(style.hatch))
    if style.gradient is None:
        return _band_fill(annotation.mark, style)
    steps = gradient_steps(
        annotation, style.gradient, part, start, end, record_length=record_length,
        length_px=math.radians(_span_deg(start, end, record_length)) * 0.5 * (inner + outer),
    )
    target.add(gradient_fill_group(steps, style.fill_opacity, lambda step, color: Path(
        d=_band_path(step, end, record_length, inner, outer), fill=color, stroke="none",
    )))
    return "none"



def _piece_ends(start: float, end: float, part: MarkPart) -> tuple[tuple[float, bool], tuple[float, bool]]:
    """Each end of one drawn piece of a part (``_safe_segments``) and whether it is drawn: not where the part was
    split into pieces or cut."""

    return (start, start == part.start and part.capped_start), (end, end == part.end and part.capped_end)


def _turn(position: float, record_length: int) -> float:
    """A display position in turns of the circle; a part joined across the origin ends past one turn."""

    turn = position / record_length
    return turn - 1.0 if turn > 1.0 else turn


def _mark_ink(
    track: ResolvedAnnotationTrack,
    placement: PlacedRegionAnnotation,
    slot_lane_width: float,
    strand_lanes: Mapping[Literal["+", "-"], tuple[RadialBand, float]],
    *,
    record_length: int,
    ring: AnnotationRing,
    params: AnnotationTrackParams,
    area: bool = False,
) -> list[CircularInk]:
    """What ``circular_annotation_track_content`` paints for one placement's mark: its band or highlight (its area
    when filled, else its outline), or its line with its end caps. With ``area``, an outlined band or highlight
    gives the whole area its outline holds, as labels keep off it (``_track_marks``)."""

    annotation = placement.annotation
    inks: list[CircularInk] = []
    auto_feature_underlay = is_auto_feature_underlay(annotation)
    style = effective_annotation_style(annotation, params)
    lane_inner, lane_outer, lane_width = _mark_lane(track, placement, slot_lane_width, strand_lanes, ring=ring, params=params)
    radius = 0.5 * (lane_inner + lane_outer)
    pad = 0.0 if auto_feature_underlay else stroke_pad_px(style.stroke, style.stroke_width)
    for part in mark_parts(annotation, join_origin=track.join_origin):
        for start, end in _safe_segments(part.start, part.end, record_length):
            start_turn, end_turn = _turn(start, record_length), _turn(end, record_length)
            ends = _piece_ends(start, end, part)
            if annotation.mark in {"band", "highlight"}:
                if _band_fill(annotation.mark, style) != "none" or (area and pad > 0):
                    inks.append(CircularInkRing(RadialBand(lane_inner - pad, lane_outer + pad), start_turn, end_turn))
                elif pad > 0:
                    inks.extend(
                        CircularInkRing(RadialBand(edge - pad, edge + pad), start_turn, end_turn)
                        for edge in (lane_inner, lane_outer)
                    )
                # The stroke of a drawn end reaches half the stroke past it, filled or not.
                if pad > 0:
                    inks.extend(
                        CircularInkPolygon.segment(
                            _point(position, record_length, lane_inner),
                            _point(position, record_length, lane_outer),
                            pad,
                        )
                        for position, capped in ends
                        if capped
                    )
                continue
            if pad <= 0:
                continue
            # A round cap reaches half the stroke past each end.
            reach = pad / max(radius, 1e-9) / (2.0 * math.pi)
            inks.append(CircularInkRing(RadialBand(radius - pad, radius + pad), start_turn - reach, end_turn + reach))
            if annotation.mark == "bracket" and style.line_cap != "none":
                cap = cap_size(lane_width)
                inks.extend(
                    CircularInkPolygon.segment(
                        _point(position, record_length, radius - cap),
                        _point(position, record_length, radius + cap),
                        pad,
                    )
                    for position, capped in ends
                    if capped
                )
    return inks


def circular_annotation_track_ink(
    track: ResolvedAnnotationTrack,
    *,
    record_index: int,
    record_length: int,
    ring: AnnotationRing,
    params: AnnotationTrackParams,
    labels: Sequence[CircularAnnotationLabel] = (),
) -> tuple[CircularInk, ...]:
    """What ``circular_annotation_track_content`` paints with the same arguments: each band or highlight (its
    area when filled, else its outline), each line with its end caps, and the labels' letters."""

    if record_length <= 0:
        return ()
    placements, slot_lane_width = _record_lanes(
        track, record_index=record_index, inner_radius_px=ring.inner_radius_px, outer_radius_px=ring.outer_radius_px,
        params=params,
    )
    strand_lanes = _strand_lanes(track, record_index=record_index, strand_bands_px=ring.strand_bands_px, params=params)
    labels_by_id = {label.annotation_id: label for label in labels}
    inks: list[CircularInk] = []
    for placement in placements:
        annotation = placement.annotation
        inks.extend(
            _mark_ink(track, placement, slot_lane_width, strand_lanes, record_length=record_length, ring=ring, params=params)
        )
        label = labels_by_id.get(annotation.id)
        if label is not None:
            inks.extend(CircularInkPolygon(tuple(part)) for part in label.parts if len(part) >= 3)
    return tuple(inks)


def circular_annotation_track_content(
    track: ResolvedAnnotationTrack,
    *,
    record_id: str,
    record_index: int,
    record_length: int,
    ring: AnnotationRing,
    font_family: str,
    params: AnnotationTrackParams,
    labels: Sequence[CircularAnnotationLabel] = (),
    dom_group_id: str,
    semantic_slot_id: str,
) -> GroupContent:
    """Build an annotation track around the circle centre (render stage ``annotation_content``).

    ``labels`` are the track's labels (``circular_annotation_labels``), drawn
    with their annotations. A region with a strand is drawn in its strand's
    lane of ``ring.strand_bands_px`` (a slot that covers a feature track that
    separates the strands), any other in the slot's band. The hatch patterns the marks use, in order of first
    use, and the clip path of a clipped track are the content's definitions.
    """

    group = Group(id=dom_group_id)
    definitions: dict[str, BaseElement] = {}
    group.attribs["data-gbdraw-slot-id"] = str(semantic_slot_id)
    group.attribs["data-gbdraw-slot-renderer"] = "annotations"
    placements, slot_lane_width = _record_lanes(
        track, record_index=record_index, inner_radius_px=ring.inner_radius_px, outer_radius_px=ring.outer_radius_px,
        params=params,
    )
    strand_lanes = _strand_lanes(track, record_index=record_index, strand_bands_px=ring.strand_bands_px, params=params)
    labels_by_id = {label.annotation_id: label for label in labels}

    for placement in placements:
        annotation = placement.annotation
        auto_feature_underlay = is_auto_feature_underlay(annotation)
        style = effective_annotation_style(annotation, params)
        lane_inner, lane_outer, lane_width = _mark_lane(track, placement, slot_lane_width, strand_lanes, ring=ring, params=params)
        radius = 0.5 * (lane_inner + lane_outer)
        item_group = Group(
            id=annotation_dom_id(
                record_index=record_index,
                slot_id=track.slot_id,
                set_id=track.set_id,
                annotation_id=annotation.id,
            ),
        )
        if not auto_feature_underlay:
            item_group.attribs.update(
                {
                    ANNOTATION_ID_ATTRIBUTE: annotation.id,
                    ANNOTATION_SET_ID_ATTRIBUTE: track.set_id,
                    "data-gbdraw-annotation-track-id": track.slot_id,
                    "data-gbdraw-record-id": record_id,
                    "data-gbdraw-record-index": str(record_index),
                    "data-gbdraw-annotation-mark": annotation.mark,
                    "data-gbdraw-annotation-label": annotation.label,
                }
            )
        dash = ",".join(f"{value:g}" for value in style.stroke_dasharray) or None
        parts = mark_parts(annotation, join_origin=track.join_origin)
        part_count = sum(len(_safe_segments(part.start, part.end, record_length)) for part in parts)
        part_index = 0
        for part in parts:
            for start, end in _safe_segments(part.start, part.end, record_length):
                part_index += 1
                ends = _piece_ends(start, end, part)
                closed = all(capped for _position, capped in ends)
                if annotation.mark in {"band", "highlight"}:
                    fill = _band_paint(item_group, definitions, annotation, style, part, start, end,
                                       record_length, lane_inner, lane_outer)
                    path = Path(
                        d=_band_path(start, end, record_length, lane_inner, lane_outer),
                        fill=fill,
                        fill_opacity=style.fill_opacity,
                        stroke="none" if auto_feature_underlay else style.stroke,
                        stroke_width=0 if auto_feature_underlay else style.stroke_width,
                    )
                else:
                    path = Path(
                        d=_arc_path(start, end, record_length, radius),
                        fill="none",
                        stroke=style.stroke,
                        stroke_width=style.stroke_width,
                        stroke_linecap="round" if part.capped_start and part.capped_end else "butt",
                    )
                if dash:
                    path.attribs["stroke-dasharray"] = dash
                if auto_feature_underlay:
                    apply_feature_underlay_dom_attributes(
                        path,
                        annotation,
                        record_id=record_id,
                        record_index=record_index,
                        part_index=part_index,
                        part_count=part_count,
                        include_stable_id=False,
                    )
                item_group.add(path)
                if annotation.mark in {"band", "highlight"} and not auto_feature_underlay and not closed:
                    path.attribs["stroke"] = "none"
                    outline = _arc_path(start, end, record_length, lane_inner) + " " + _arc_path(start, end, record_length, lane_outer)
                    for position, capped in ends:
                        if capped:
                            x1, y1 = _point(position, record_length, lane_inner)
                            x2, y2 = _point(position, record_length, lane_outer)
                            outline += f" M {path_number(x1)},{path_number(y1)} L {path_number(x2)},{path_number(y2)}"
                    border = Path(d=outline, fill="none", stroke=style.stroke, stroke_width=style.stroke_width, stroke_linecap="butt")
                    if dash:
                        border.attribs["stroke-dasharray"] = dash
                    item_group.add(border)
                if annotation.mark == "bracket" and style.line_cap != "none":
                    cap = cap_size(lane_width)
                    for position in (position for position, capped in ends if capped):
                        x1, y1 = _point(position, record_length, radius - cap)
                        x2, y2 = _point(position, record_length, radius + cap)
                        cap_path = Path(
                            d=f"M {path_number(x1)},{path_number(y1)} L {path_number(x2)},{path_number(y2)}",
                            fill="none",
                            stroke=style.stroke,
                            stroke_width=style.stroke_width,
                        )
                        item_group.add(cap_path)

        label = labels_by_id.get(annotation.id)
        if label is not None and not label.backed:  # else in front of the leaders (circular_region_label_front_content)
            item_group.add(_label_text(label, font_family, definitions, str(item_group.attribs["id"])))
        group.add(item_group)
    clip_paths: list[BaseElement] = []
    if track.clipped:
        group.attribs["data-gbdraw-annotation-clipped"] = "true"
        clip_id = stable_svg_id("annotation_clip", "circular", dom_group_id)
        clip_ring = Path(
            d=f"{circle_arc(ring.outer_radius_px, 0.0, -360.0)} Z {circle_arc(ring.inner_radius_px, 0.0, 360.0)} Z"
        )
        clip_ring.attribs["clip-rule"] = "evenodd"
        clip_path = ClipPath(id=clip_id)
        clip_path.add(clip_ring)
        clip_paths.append(clip_path)
        group.attribs["clip-path"] = f"url(#{clip_id})"
    return GroupContent.of(group, (*definitions.values(), *clip_paths))


def circular_region_label_front_content(
    track: ResolvedAnnotationTrack,
    *,
    record_index: int,
    font_family: str,
    labels: Sequence[CircularAnnotationLabel],
    dom_group_id: str,
) -> GroupContent | None:
    """The track's backed labels in front of the record's leader lines (CIR-RGN-FRONT, OV-3156), around the circle
    centre; ``None`` when it has none. Each label is drawn on its ``backing_shape``, white at 70 % opacity
    (``region_label_front``, as in Linear); a curved label's path goes into the content's definitions."""

    definitions: dict[str, BaseElement] = {}
    backed: list[BackedRegionLabel] = []
    for label in labels:
        if label.backing_shape is None:
            continue
        item_id = annotation_dom_id(
            record_index=record_index, slot_id=track.slot_id, set_id=track.set_id, annotation_id=label.annotation_id
        )
        backed.append(
            BackedRegionLabel(item_id, label.backing_shape.element(), _label_text(label, font_family, definitions, item_id))
        )
    group = region_label_front(dom_group_id, backed)
    return None if group is None else GroupContent.of(group, tuple(definitions.values()))


__all__ = [
    "CURVED_LABEL_ORIENTATIONS",
    "AnnotationRing",
    "CircularAnnotationLabel",
    "CircularAnnotationLabels",
    "CircularLabelArc",
    "CircularLabelObstacles",
    "RegionLabelOtherPlace",
    "RegionLabelPlace",
    "CircularObstacleLabel",
    "CircularLabelRoom",
    "CircularLaneLabels",
    "LaneLabelPlacer",
    "LeaderSegment",
    "circular_annotation_label_extent",
    "circular_annotation_lane_labels",
    "circular_annotation_mark_past_lane",
    "circular_annotation_mark_reach",
    "circular_annotation_label_room",
    "circular_annotation_labels",
    "circular_annotation_labels_across_centre",
    "circular_annotation_track_content",
    "circular_annotation_track_ink",
    "circular_region_label_front_content",
]
