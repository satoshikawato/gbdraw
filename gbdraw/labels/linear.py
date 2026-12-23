#!/usr/bin/env python
# coding: utf-8

"""Linear track-based label placement utilities."""

import math
from bisect import bisect_left, bisect_right
from collections import defaultdict
from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import dataclass
from functools import lru_cache, partial
from typing import Any, NamedTuple, TypeAlias, TypedDict, cast
from .coordinates import display_label_segment

from .filtering import feature_label, label_filter_maps
from .linear_embedded_fit import (
    DrawnPartSpans,
    InkBox,
    LaneRow,
    embedded_label_anchor_x,
)
from .label_style import LINEAR_LABEL_HEIGHT_MARGIN_EM, ROW_LABEL_GAP_EM, LabelFontStyle
from .linear_types import LinearLabel, is_above_feature_label, is_horizontal_label, is_level_rotation
from .policy import LabelRenderingPolicy
from ..config.models import LinearRenderProfile
from ..features.ids import compute_feature_object_hash
from ..canvas.linear import LinearCanvasGeometry
from ..features.objects import FeatureLocationPart, FeatureObject, linear_drawn_parts
from ..core.record_metadata import _source_feature_index
from ..core.text import drawn_text_box, text_ink_offsets
from ..svg.arrows import (
    ArrowHeadLengthRatio,
    calculate_normalized_arrow_length,
    linear_block_glyph,
    linear_block_outline,
)
from ..annotations.layout import RegionLabelShift
from ..auto_sizes import linear_label_font_size
from ..layout.linear_coords import normalize_position_to_linear_track
from ..layout.linear import (
    LinearFeatureLaneGeometry,
    calculate_feature_position_factors_linear,
)
from ..layout.spatial import Aabb, Interval, IntervalIndex
from ..layout.text_geometry import (
    GEOMETRY_EPSILON,
    Point,
    aabb_from_points,
    anchor_x_bounds,
    convex_polygons_intersect,
    segment_intersects_polygon,
    text_box_corner_offsets,
    translate_points,
)
from .fit import (
    FITS,
    SEPARATE_FEATURES_VALUES,
    LabelFit,
    LabelFitRecord,
    LabelFitReport,
    LabelFitRow,
    LabelFitOutcome,
    LabelFitVerification,
    LabelFitValue,
    LabelShape,
    crossing_pairs,
    label_fit_outcome,
    overlapping_pairs,
    raise_or_warn,
    switch_row,
)


from gbdraw.layout.record_coordinates import RecordDisplayTransform

def _row_label_margin_px(label: LinearLabel) -> float:
    """The room a label keeps free at both ends of its text in its label row: half of
    ``ROW_LABEL_GAP_EM`` of its own font size, so neighbours on one line keep the gap between them
    (LP-D104), horizontal or turned. The rows are the auto rows and the rows ``above_feature``
    labels stack in; a label drawn inside its feature is in no row."""

    if label["is_embedded"] and not is_above_feature_label(label):
        return 0.0
    return 0.5 * ROW_LABEL_GAP_EM * label["font_size"]


def _row_span(label: LinearLabel, x: float) -> Interval:
    """The x span an external label holds in its row, for the record at ``x`` in the row: its text with the
    room it keeps at both ends. The span is closed: two labels share a row only when one span ends before the
    other starts, so spans that touch take two rows."""

    margin = _row_label_margin_px(label)
    return Interval(float(label["start"]) + x - margin, float(label["end"]) + x + margin)


def _external_label_bucket_size(alignment_width: float) -> float:
    return max(16.0, float(alignment_width) / 256.0)


def _above_feature_label_bucket_size(labels: list[LinearLabel], min_gap_px: float) -> float:
    """Bucket width of the above-feature broad phase on x: a few label heights.

    A bucket sized by the widest label puts most of a dense record in a few
    buckets, which made the collision pass quadratic (OV-695).
    """
    max_height = max((float(label["height_px"]) for label in labels), default=0.0)
    return max(16.0, 4.0 * max_height + float(min_gap_px))


class _RowsByX:
    """The rows (one bit per row) held at the x positions ``points`` (sorted, distinct): a segment tree
    whose nodes keep the rows of the spans that cover their whole range (``_whole``) and of those that
    meet any point of it (``_meeting``). Holding a span and asking which rows a span meets each walk
    the tree once, so the row search does not try the rows one by one (OV-3734)."""

    def __init__(self, points: Sequence[float]) -> None:
        self.points = points
        self._whole = [0] * (4 * len(points))
        self._meeting = [0] * (4 * len(points))

    def hold(self, start: float, end: float, rows: int) -> None:
        """Hold ``rows`` at the points from ``start`` to ``end``, both included."""

        first, last = bisect_left(self.points, start), bisect_right(self.points, end) - 1
        if rows and first <= last:
            self._hold(1, 0, len(self.points) - 1, first, last, rows)

    def rows_meeting(self, start: float, end: float) -> int:
        """The rows held at a point from ``start`` to ``end``, both included."""

        return self._rows(bisect_left(self.points, start), bisect_right(self.points, end) - 1)

    def rows_inside(self, start: float, end: float) -> int:
        """The rows held at a point between ``start`` and ``end``, both left out."""

        return self._rows(bisect_right(self.points, start), bisect_left(self.points, end) - 1)

    def _rows(self, first: int, last: int) -> int:
        return self._rows_in(1, 0, len(self.points) - 1, first, last) if first <= last else 0

    def _hold(self, node: int, low: int, high: int, first: int, last: int, rows: int) -> None:
        self._meeting[node] |= rows
        if first <= low and high <= last:
            self._whole[node] |= rows
            return
        middle = (low + high) // 2
        if first <= middle:
            self._hold(2 * node, low, middle, first, last, rows)
        if middle < last:
            self._hold(2 * node + 1, middle + 1, high, first, last, rows)

    def _rows_in(self, node: int, low: int, high: int, first: int, last: int) -> int:
        if first <= low and high <= last:
            return self._meeting[node]
        middle = (low + high) // 2
        rows = self._whole[node]
        if first <= middle:
            rows |= self._rows_in(2 * node, low, middle, first, last)
        if middle < last:
            rows |= self._rows_in(2 * node + 1, middle + 1, high, first, last)
        return rows


def _lowest_free_row(held: int, refused: Callable[[int], bool] | None) -> int:
    """The lowest row from 1 that is not in ``held`` (one bit per row) and that ``refused`` (a keep-clear
    box in the label's place there) does not refuse."""

    held |= 1  # row 0 is the features'
    while True:
        row = (~held & (held + 1)).bit_length() - 1
        if refused is None or not refused(row):
            return row
        held |= 1 << row


@lru_cache(maxsize=4096)
def _rotated_corner_offsets(
    width_px: float,
    height_px: float,
    rotation_deg: float,
    text_anchor: str,
    along_text_px: float = 0.0,
) -> tuple[tuple[float, float], ...]:
    return text_box_corner_offsets(width_px, height_px, rotation_deg, text_anchor, along_text_px=along_text_px)


def _rotated_y_bounds_from_anchor(
    width_px: float,
    height_px: float,
    rotation_deg: float,
    text_anchor: str,
) -> tuple[float, float]:
    """Return min/max y-offset after rotation around the text anchor point."""
    _, _, y_min, y_max = _rotated_bounds_from_anchor(width_px, height_px, rotation_deg, text_anchor)
    return y_min, y_max


def _rotated_bounds_from_anchor(
    width_px: float,
    height_px: float,
    rotation_deg: float,
    text_anchor: str,
) -> tuple[float, float, float, float]:
    """Return min/max x/y offsets after rotation around the text anchor point."""
    offsets = _rotated_corner_offsets(width_px, height_px, rotation_deg, text_anchor)
    min_x, min_y, max_x, max_y = aabb_from_points(offsets)
    return min_x, max_x, min_y, max_y


def _rotated_extreme_y_point_from_anchor(
    width_px: float,
    height_px: float,
    rotation_deg: float,
    text_anchor: str,
    *,
    choose_max: bool,
) -> tuple[float, float]:
    """Return the rotated corner offset at the top/bottom edge used as a leader contact."""
    points = _rotated_corner_offsets(width_px, height_px, rotation_deg, text_anchor)
    return max(points, key=lambda point: point[1]) if choose_max else min(points, key=lambda point: point[1])


def calculate_label_bounds(label: LinearLabel) -> tuple[float, float, float, float]:
    """Return absolute left/right/top/bottom coordinates for a label after rotation."""
    width_px = float(label["width_px"])
    height_px = float(label["height_px"])
    rotation_deg = float(label["rotation_deg"])
    text_anchor = label["text_anchor"]
    middle_x = float(label["middle_x"])
    middle_y = float(label["middle_y"])
    if is_horizontal_label(label):
        x_min_offset, x_max_offset = anchor_x_bounds(width_px, text_anchor)
        half_height = 0.5 * max(0.0, height_px)
        return (
            middle_x + x_min_offset,
            middle_x + x_max_offset,
            middle_y - half_height,
            middle_y + half_height,
        )
    x_min_offset, x_max_offset, y_min_offset, y_max_offset = _rotated_bounds_from_anchor(
        width_px,
        height_px,
        rotation_deg,
        text_anchor,
    )
    return (
        middle_x + x_min_offset,
        middle_x + x_max_offset,
        middle_y + y_min_offset,
        middle_y + y_max_offset,
    )


def calculate_label_y_bounds(label: LinearLabel) -> tuple[float, float]:
    """Return absolute top/bottom y coordinates for a label after rotation."""
    _, _, top_y, bottom_y = calculate_label_bounds(label)
    return top_y, bottom_y


def _label_covers_keep_clear(label: LinearLabel, boxes: Sequence[Aabb]) -> bool:
    """Whether a label's box intersects one of ``boxes`` (in the label's coordinates): the one test of a
    label over the definition text, for the packers and the fit count (OV-1395, OV-1398)."""

    if not boxes:
        return False
    corners = _label_corners(label)
    return any(
        convex_polygons_intersect(
            corners,
            ((box.min_x, box.min_y), (box.max_x, box.min_y), (box.max_x, box.max_y), (box.min_x, box.max_y)),
            touching=False,
        )
        for box in boxes
    )


def _label_corners(label: LinearLabel, shift_y: float = 0.0, along_text_px: float = 0.0) -> list[tuple[float, float]]:
    """A label's box moved ``shift_y`` down, with ``along_text_px`` added at both ends of its text."""

    middle_x = float(label["middle_x"])
    middle_y = float(label["middle_y"]) + shift_y
    return list(
        translate_points(
            _rotated_corner_offsets(
                float(label["width_px"]),
                float(label["height_px"]),
                float(label["rotation_deg"]),
                label["text_anchor"],
                along_text_px,
            ),
            middle_x,
            middle_y,
        )
    )


def _project_polygon(points: Sequence[tuple[float, float]], axis_x: float, axis_y: float) -> tuple[float, float]:
    projections = [(x * axis_x) + (y * axis_y) for x, y in points]
    return min(projections), max(projections)


def _rotated_label_rects_intersect(label1: LinearLabel, label2: LinearLabel, label1_shift_y: float = 0.0) -> bool:
    return _shifted_label_overlaps(label1, _label_corners(label2), label1_shift_y, None, 0.0)


def _update_linear_label_leader_end(label: LinearLabel) -> None:
    contact_x_offset = float(label["label_contact_x_offset"])
    contact_y_offset = float(label["label_contact_y_offset"])
    label["leader_end_x"] = float(label["middle_x"]) + contact_x_offset
    label["leader_end_y"] = float(label["middle_y"]) + contact_y_offset


# Shifts this close to an edge of the overlap range are decided by the polygon test itself.
_SHIFT_DECISION_MARGIN_PX = 1e-6


class _PlacedLinearLabel(NamedTuple):
    """A label that no longer moves, or a box the labels keep clear of, with the shapes the collision
    pass reads: a label's box with its row gap (``_row_label_corners``), a keep-clear box as it is."""

    aabb: Aabb
    corners: list[tuple[float, float]]
    # A label: the moving label keeps its own row gap from it too. A keep-clear box: its bare box.
    keeps_row_gap: bool


def _vertical_overlap_shift_range(
    first: Sequence[tuple[float, float]],
    second: Sequence[tuple[float, float]],
) -> tuple[float, float] | None:
    """Return the open range of vertical shifts of ``first`` at which it overlaps ``second``.

    The range is the separating-axis test of ``convex_polygons_intersect`` solved for
    the shift. Text boxes are rectangles, so the first two edges of each give every
    axis. ``None`` means an axis is too close to horizontal for a safe bound.
    """
    low, high = -math.inf, math.inf
    for polygon in (first, second):
        for index in (0, 1):
            x_coord, y_coord = polygon[index]
            next_x, next_y = polygon[index + 1]
            edge_x = next_x - x_coord
            edge_y = next_y - y_coord
            axis_len = math.hypot(edge_x, edge_y)
            if axis_len <= _SHIFT_DECISION_MARGIN_PX:
                return None
            axis_x = -edge_y / axis_len
            axis_y = edge_x / axis_len
            min_first, max_first = _project_polygon(first, axis_x, axis_y)
            min_second, max_second = _project_polygon(second, axis_x, axis_y)
            # Overlap on this axis at shift s: shift * axis_y lies strictly inside (below, above).
            below = min_second + GEOMETRY_EPSILON - max_first
            above = max_second - GEOMETRY_EPSILON - min_first
            if abs(axis_y) <= 1e-12:
                if below > _SHIFT_DECISION_MARGIN_PX or above < -_SHIFT_DECISION_MARGIN_PX:
                    return math.inf, -math.inf
                if below >= -_SHIFT_DECISION_MARGIN_PX or above <= _SHIFT_DECISION_MARGIN_PX:
                    return None
                continue
            if abs(axis_y) < 1e-3:
                return None
            bounds = sorted((below / axis_y, above / axis_y))
            low = max(low, bounds[0])
            high = min(high, bounds[1])
    return low, high


def _shifted_label_overlaps(
    label: LinearLabel,
    other_corners: Sequence[tuple[float, float]],
    shift: float,
    overlap_range: tuple[float, float] | None,
    along_text_px: float,
) -> bool:
    """Polygon test of ``label`` moved by ``shift``, with ``along_text_px`` at both ends of its text,
    against fixed corners.

    A shift clearly inside or outside ``overlap_range`` is answered from the range;
    one within the margin of its edges, or any shift without a range, runs the test.
    """
    if overlap_range is not None:
        low, high = overlap_range
        if low + _SHIFT_DECISION_MARGIN_PX < shift < high - _SHIFT_DECISION_MARGIN_PX:
            return True
        if shift < low - _SHIFT_DECISION_MARGIN_PX or shift > high + _SHIFT_DECISION_MARGIN_PX:
            return False
    return convex_polygons_intersect(
        _label_corners(label, shift_y=shift, along_text_px=along_text_px), other_corners, touching=False
    )


def _vertical_label_shift_to_clear(
    label: LinearLabel,
    other_corners: Sequence[tuple[float, float]],
    overlap_range: tuple[float, float] | None,
    direction: float,
    fallback_shift: float,
    min_gap_px: float,
    along_text_px: float,
) -> float:
    shift_sign = -1.0 if direction < 0.0 else 1.0
    high = max(abs(float(fallback_shift)), float(min_gap_px), 1.0)
    while _shifted_label_overlaps(label, other_corners, shift_sign * high, overlap_range, along_text_px):
        high *= 2.0
        if high > max(abs(float(fallback_shift)) * 8.0, 1024.0):
            return fallback_shift

    low = 0.0
    for _ in range(20):
        mid = (low + high) / 2.0
        if _shifted_label_overlaps(label, other_corners, shift_sign * mid, overlap_range, along_text_px):
            low = mid
        else:
            high = mid
    return shift_sign * (high + float(min_gap_px))


def _place_linear_label_without_overlap(
    label: LinearLabel,
    placed_x_index: IntervalIndex,
    placed_by_id: dict[int, _PlacedLinearLabel],
    min_gap_px: float,
    direction: float,
    row_pitch: float | None,
) -> bool:
    """Move one linear label away from the axis until its bbox clears placed labels.

    With ``row_pitch`` (a horizontal ``above_feature`` label, which starts in the first row off its own
    feature), the label moves by whole rows (``_above_feature_row_y``), the rows of the auto placement
    (AF-ROW-PITCH); without it (a turned label), by the clearing shift plus ``min_gap_px``.

    The label moves only vertically (OV-841), so the work that does not depend on
    its height is done once per label instead of once per round:

    - the placed labels whose bbox x range meets the label's form its column; a
      round looks only at the column members whose y range its bbox has reached
      and not yet left, which the climb visits in order;
    - each neighbour's overlap range is solved for the start position and
      translated by the shift accumulated since. The rounding of the translation is
      far below ``_SHIFT_DECISION_MARGIN_PX``, inside which the polygon test decides.
    """
    original_y = float(label["middle_y"])
    row = 1
    row_gap = _row_label_margin_px(label)
    # The label's box at its start, bare (against keep-clear boxes) and with its row gap (against labels).
    original_corners = {0.0: _label_corners(label), row_gap: _label_corners(label, along_text_px=row_gap)}
    clearance = _SHIFT_DECISION_MARGIN_PX
    moves_up = direction < 0.0
    start_aabb = _row_label_aabb(label)
    column = [
        (placed_id, placed_by_id[placed_id])
        for placed_id in (
            cast(int, label_id)  # only int ids are inserted
            for label_id in placed_x_index.query(Interval(start_aabb.min_x, start_aabb.max_x), padding=min_gap_px)
        )
        if start_aabb.min_x < placed_by_id[placed_id].aabb.max_x + clearance
        and start_aabb.max_x > placed_by_id[placed_id].aabb.min_x - clearance
    ]
    # The order in which the climbing bbox reaches each column member's y range.
    column.sort(key=(lambda item: -item[1].aabb.max_y) if moves_up else (lambda item: item[1].aabb.min_y))
    next_member = 0
    reached: list[tuple[int, _PlacedLinearLabel]] = []
    start_ranges: dict[int, tuple[float, float] | None] = {}
    for _ in range(len(placed_by_id) + 1):
        required_shift = 0.0
        label_aabb = _row_label_aabb(label)
        accumulated_shift = float(label["middle_y"]) - original_y
        # The y clauses of ``Aabb.intersects(other, clearance)``: as the label moves
        # away from the axis, the first becomes true and stays true, the second
        # becomes false and stays false. The column already meets the x clauses.
        if moves_up:
            while next_member < len(column) and label_aabb.min_y < column[next_member][1].aabb.max_y + clearance:
                reached.append(column[next_member])
                next_member += 1
            reached = [item for item in reached if label_aabb.max_y > item[1].aabb.min_y - clearance]
        else:
            while next_member < len(column) and label_aabb.max_y > column[next_member][1].aabb.min_y - clearance:
                reached.append(column[next_member])
                next_member += 1
            reached = [item for item in reached if label_aabb.min_y < item[1].aabb.max_y + clearance]

        # ``reached`` now holds exactly the placed labels whose bbox the label's meets.
        for placed_id, other in reached:
            other_aabb = other.aabb
            along_text_px = row_gap if other.keeps_row_gap else 0.0
            if placed_id not in start_ranges:
                start_ranges[placed_id] = _vertical_overlap_shift_range(original_corners[along_text_px], other.corners)
            start_range = start_ranges[placed_id]
            overlap_range = (
                None
                if start_range is None
                else (start_range[0] - accumulated_shift, start_range[1] - accumulated_shift)
            )
            if not _shifted_label_overlaps(label, other.corners, 0.0, overlap_range, along_text_px):
                continue

            if moves_up:
                fallback_shift = (other_aabb.min_y - float(min_gap_px)) - label_aabb.max_y
            else:
                fallback_shift = (other_aabb.max_y + float(min_gap_px)) - label_aabb.min_y
            shift = _vertical_label_shift_to_clear(
                label, other.corners, overlap_range, direction, fallback_shift, min_gap_px, along_text_px
            )
            required_shift = min(required_shift, shift) if moves_up else max(required_shift, shift)

        if required_shift == 0.0:
            return abs(float(label["middle_y"]) - original_y) > 0.001

        if row_pitch is None:
            label["middle_y"] = float(label["middle_y"]) + required_shift
        else:
            # The clearing shift without the stacking gap, rounded up to whole rows.
            clear = abs(required_shift) - float(min_gap_px)
            row += max(1, math.ceil(clear / row_pitch - _SHIFT_DECISION_MARGIN_PX))
            label["middle_y"] = _above_feature_row_y(label, row_pitch, row)

    return abs(float(label["middle_y"]) - original_y) > 0.001


def _leader_obstacle(label: LinearLabel) -> _PlacedLinearLabel:
    """A placed label's vertical leader as a box the labels of a record drawn before it keep clear of,
    with their row gap: that record's group is drawn first, so the leader would lie over their letters
    (OV-2892)."""

    x = float(label["feature_anchor_x"])  # where the leader starts, in the row's coordinates here
    top, bottom = sorted((float(label["leader_start_y"]), float(label["leader_end_y"])))
    box = Aabb(x - GEOMETRY_EPSILON, top, x + GEOMETRY_EPSILON, bottom)
    return _PlacedLinearLabel(box, [(box.min_x, top), (box.max_x, top), (box.max_x, bottom), (box.min_x, bottom)], True)


def _resolve_above_feature_label_overlaps(
    labels: list[LinearLabel],
    min_gap_px: float,
    row_pitch: float,
    keep_clear: Sequence[Aabb],
    *,
    units: Sequence[int],
) -> None:
    """Stack above-feature labels away from the axis when their boxes, each with its row gap along its
    text, collide, and off the ``keep_clear`` boxes (the definition text), which are placed first. A
    horizontal label moves by whole rows of ``row_pitch`` off its feature; a turned one by the clearing
    shift.

    ``units`` gives each label's record by the order the figure draws the records. A record draws its
    leaders under its labels, so the labels are stacked from the record drawn last, and a label keeps
    clear of the leaders of the records drawn after its own too (OV-2892)."""
    if not labels:
        return

    for place_above in (True, False):
        side_labels = [
            (label, unit) for label, unit in zip(labels, units, strict=True)
            if label["above_feature_place_above"] is place_above
        ]
        if not side_labels:
            continue
        placed_by_id: dict[int, _PlacedLinearLabel] = {}
        placed_x_index = IntervalIndex(
            bucket_size=_above_feature_label_bucket_size([label for label, _unit in side_labels], min_gap_px)
        )

        def keep_clear_of(placed: _PlacedLinearLabel) -> None:
            placed_id = len(placed_by_id)
            placed_by_id[placed_id] = placed
            placed_x_index.insert(placed_id, Interval(placed.aabb.min_x, placed.aabb.max_x))

        for box in keep_clear:
            corners = [(box.min_x, box.min_y), (box.max_x, box.min_y), (box.max_x, box.max_y), (box.min_x, box.max_y)]
            keep_clear_of(_PlacedLinearLabel(box, corners, keeps_row_gap=False))
        direction = -1.0 if place_above else 1.0
        # The leaders of the record being stacked, kept clear of from the record drawn before it on.
        record_leaders: list[_PlacedLinearLabel] = []
        record: int | None = None
        for label, unit in sorted(side_labels, key=lambda item: (-item[1], float(item[0]["feature_anchor_x"]))):
            if unit != record:
                for leader in record_leaders:
                    keep_clear_of(leader)
                record_leaders, record = [], unit
            pitch = row_pitch if is_horizontal_label(label) else None
            if _place_linear_label_without_overlap(label, placed_x_index, placed_by_id, min_gap_px, direction, pitch):
                label["leader_line"] = True
                _update_linear_label_leader_end(label)
            corners = _row_label_corners(label)
            keep_clear_of(_PlacedLinearLabel(Aabb(*aabb_from_points(corners)), corners, keeps_row_gap=True))
            if label["leader_line"]:
                record_leaders.append(_leader_obstacle(label))


def _passes_orthogroup_label_eligibility(
    feature_object,
    member_ids: set[str | int] | None,
    top_member_ids: set[str | int] | None,
) -> bool:
    if member_ids is None:
        return True
    source_feature_index = _source_feature_index(feature_object)
    if source_feature_index is None:
        raw_source_feature_index: Any = getattr(
            feature_object,
            "source_feature_index",
            None,
        )
        try:
            source_feature_index = int(raw_source_feature_index)
        except (TypeError, ValueError):
            source_feature_index = None
    feature_svg_id = compute_feature_object_hash(feature_object)
    identities: set[str | int | None] = {feature_svg_id}
    if source_feature_index is not None:
        identities.add(source_feature_index)
    if not identities.intersection(member_ids):
        return True
    return top_member_ids is not None and bool(identities.intersection(top_member_ids))


# Room a label needs inside its feature beyond its advance, in em (both ends together), so letters keep off
# the feature's ends and arrowhead (Owner D-20). Its ink keeps half of it at each end of the drawn outline.
_EMBEDDED_LABEL_MARGIN_EM = 0.25


class LinearLabelFrame(NamedTuple):
    """Where a record's feature labels are stacked and counted: its Linear row and the x of the record's
    start in that row. A record translation moves the record with its labels (OV-1188)."""

    row: int
    x: float


def linear_paint_order(record_count: int) -> range:
    """The order in which a Linear figure draws the groups of its ``record_count`` records: record order.
    A record's group draws its leaders under its labels, so a later group's leader lies over an earlier
    group's labels; the one owner of that order, read by the figure's drawing loop and by the label rows
    (``linear_label_rows``), which place and count labels by it (OV-2892)."""

    return range(record_count)


def linear_label_rows(frames: Sequence[LinearLabelFrame] | None, record_count: int) -> list[list[tuple[int, float]]]:
    """The records of each Linear row, rows in order and the records of a row in the order the figure
    draws them (``linear_paint_order``), each with the x of its start (``frames``; each of the
    ``record_count`` records alone in its row without them)."""

    resolved = list(frames) if frames is not None else [LinearLabelFrame(index, 0.0) for index in range(record_count)]
    if len(resolved) != record_count:
        raise ValueError("label frames must give one frame for every record")
    rows: dict[int, list[tuple[int, float]]] = {}
    for index in linear_paint_order(record_count):
        rows.setdefault(resolved[index].row, []).append((index, resolved[index].x))
    return [rows[row] for row in sorted(rows)]


class LinearRecordLabels(NamedTuple):
    """One record's feature labels before ``place_linear_label_row`` stacks them: ``labels`` in placement
    order (an external one has no row yet), and what the row needs of the record. ``keep_clear`` are
    boxes in the labels' record coordinates that no label may cover: the record's definition text
    beside its features (OV-1395)."""

    labels: list[LinearLabel]
    top_feature_y: float
    bottom_feature_y: float
    max_label_height: float
    alignment_width: float
    keep_clear: tuple[Aabb, ...] = ()


class _LinearLabelContext(NamedTuple):
    """What every feature label of one record reads: its font, whether a label goes inside its feature
    or beside it (``label_rendering``), whether labels sit over their features (``above_feature``) and
    the turn of such a label, and the record's length, drawn width, strand separation and display
    transform; and what its features' arrows are drawn with: the canvas's automatic head in bp
    (``LinearCanvasGeometry.arrow_length``), the head length ratio and the shaft width ratio."""

    font_family: str
    font_size: float
    label_rendering: LabelRenderingPolicy
    above_feature: bool
    rotation_deg: float
    genome_length: int
    alignment_width: float
    strandedness: bool
    record_transform: RecordDisplayTransform | None
    arrow_length: float
    head_length_ratio: ArrowHeadLengthRatio
    shaft_width_ratio: float


def _linear_label_context(
    profile: LinearRenderProfile,
    genome_length: int,
    alignment_width: float,
    strandedness: bool,
    record_transform: RecordDisplayTransform | None,
    label_font_size: float | None,
    arrow_length: float,
) -> _LinearLabelContext:
    cfg = profile.config
    # Both production callers pass the diagram's label size; a direct caller gets the size of this record.
    font_size = float(label_font_size) if label_font_size is not None else linear_label_font_size((genome_length,), cfg)
    above_feature = profile.label_placement == "above_feature"
    if above_feature and profile.label_rendering != "auto":
        raise ValueError(
            "label_rendering embedded_only|external_only cannot be used with label_placement above_feature"
        )
    arrow_geometry = cfg.objects.features.arrow_geometry
    return _LinearLabelContext(
        cfg.objects.text.font_family, font_size, profile.label_rendering, above_feature, profile.label_rotation,
        genome_length, alignment_width, strandedness, record_transform,
        float(arrow_length), arrow_geometry.head_length_ratio, float(arrow_geometry.shaft_width_ratio),
    )


# The y of a feature's top, middle and bottom in the record (``LinearFeatureLane.positions``).
_TrackPosition: TypeAlias = tuple[float, float, float]


def _feature_track_positions(
    feature_dict: Mapping[str, FeatureObject],
    cds_height: float,
    strandedness: bool,
    track_layout: str,
    axis_gap_factor: float | None,
    feature_lane_geometry: LinearFeatureLaneGeometry | None,
) -> dict[str, _TrackPosition]:
    """The track position of every feature with coordinates, from its lane: its track and the strand it
    is drawn on (``FeatureObject.strand``, as the feature drawer reads it)."""

    positions: dict[str, _TrackPosition] = {}
    for feature_id, feature_object in feature_dict.items():
        if len(feature_object.coordinates) == 0:
            continue
        strand = feature_object.strand
        if feature_lane_geometry is not None:
            positions[feature_id] = feature_lane_geometry.lane_for(
                strand=strand,
                track_id=feature_object.feature_track_id,
                separate_strands=strandedness,
            ).positions
        else:
            # Compatibility fallback for direct callers that have not measured lanes.
            factors = calculate_feature_position_factors_linear(
                strand,
                feature_object.feature_track_id,
                strandedness,
                track_layout=track_layout,
                axis_gap_factor=axis_gap_factor,
            )
            positions[feature_id] = (cds_height * factors[0], cds_height * factors[1], cds_height * factors[2])
    return positions


class _LabelSegment(NamedTuple):
    """The drawn block a feature's label is centred on (``block``, in the row ``block_row``;
    ``linear_drawn_parts``): its start and end x in the record's drawn width (``_drawn_part_x``) and its
    wrap row in a wrapped record (else None)."""

    start_x: float
    end_x: float
    wrap_row: int | None
    block: FeatureLocationPart
    block_row: int

    @property
    def middle_x(self) -> float:
        """The x of the segment's middle, where its label is centred."""

        return (self.start_x + self.end_x) / 2.0


def _drawn_part_x(part: FeatureLocationPart, context: _LinearLabelContext) -> tuple[float, float]:
    """The start and end x of a drawn part in the record's drawn width, as the feature drawer puts it."""

    genome_length, alignment_width = context.genome_length, context.alignment_width
    return (
        normalize_position_to_linear_track(int(part.start), genome_length, alignment_width),
        normalize_position_to_linear_track(int(part.end), genome_length, alignment_width),
    )


def _label_segment(feature_object: FeatureObject, context: _LinearLabelContext) -> _LabelSegment | None:
    """The drawn block a feature's label is centred on: the block ``display_label_segment`` chooses when
    the feature has drawn parts (None when none of them is shown), else the longest block it draws
    (``linear_drawn_parts``), the first of equal ones. Its extents are the drawn block's (``_drawn_part_x``), the one owner
    of a label's extents, its fit and the spans other labels avoid."""

    wrap_row: int | None = None
    if feature_object.display_parts is not None:
        record_transform = context.record_transform
        projected_segment = display_label_segment(
            feature_object, context.genome_length, record_transform=record_transform
        )
        if projected_segment is None:
            return None
        block, block_row = projected_segment.block, projected_segment.row
        if record_transform is not None and record_transform.wrap_length is not None:
            wrap_row = block_row
    else:
        block = max(
            (part.location for part in linear_drawn_parts(feature_object) if part.location.kind == "block"),
            key=lambda part: abs(int(part.end) - int(part.start)),
        )
        block_row = 0
    return _LabelSegment(*_drawn_part_x(block, context), wrap_row, block, block_row)


# The x spans that the features drawn after a label's feature draw in a lane and row over a stretch of it.
_DrawnAfter: TypeAlias = Callable[[LaneRow, float, float], list[tuple[float, float]]]


def _drawn_part_spans(
    feature_dict: Mapping[str, FeatureObject], positions: Mapping[str, _TrackPosition], context: _LinearLabelContext
) -> tuple[DrawnPartSpans, dict[str, int]]:
    """The parts every feature with a lane draws (``linear_drawn_parts``), by lane and row, and the order
    the features are drawn in: the order of ``feature_dict`` (``SeqRecordGroup.draw_record``)."""

    spans = DrawnPartSpans(_external_label_bucket_size(context.alignment_width))
    order: dict[str, int] = {}
    for feature_id, feature_object in feature_dict.items():
        position = positions.get(feature_id)
        if position is None:
            continue
        order[feature_id] = len(order)
        for part in linear_drawn_parts(feature_object):
            spans.add(order[feature_id], (position, part.row), *_drawn_part_x(part.location, context))
    return spans, order


def _embedded_label_anchor_x(
    feature_object: FeatureObject,
    segment: _LabelSegment,
    label_text: str,
    font_style: LabelFontStyle,
    position: _TrackPosition,
    context: _LinearLabelContext,
    drawn_after: _DrawnAfter,
) -> float | None:
    """The anchor x of a label drawn inside its feature (``embedded_label_anchor_x``), or None when it
    fits nowhere there. It reads the outline its block is drawn with (``linear_block_outline``); a label
    whose ink cannot be measured stays at the middle of its block."""

    centre_x = segment.middle_x
    ink = text_ink_offsets(
        label_text, context.font_family, context.font_size, dominant_baseline="central", text_anchor="middle",
        font_style=font_style,
    )
    if ink is None:
        return centre_x
    block, start_x, end_x = segment.block, segment.start_x, segment.end_x
    genome_length, alignment_width = context.genome_length, context.alignment_width
    outline = linear_block_outline(
        linear_block_glyph(feature_object.glyph_kind, block.strand, block.is_last, context.shaft_width_ratio),
        start_x,
        end_x,
        block.strand,
        position,
        calculate_normalized_arrow_length(context.arrow_length, genome_length, alignment_width),
        context.head_length_ratio,
        context.shaft_width_ratio,
    )
    return embedded_label_anchor_x(
        outline,
        InkBox(*ink),
        _EMBEDDED_LABEL_MARGIN_EM / 2.0 * context.font_size,
        centre_x,
        drawn_after((position, segment.block_row), min(start_x, end_x), max(start_x, end_x)),
    )


def _above_feature_gap_px(height_px: float) -> float:
    """The gap of an ``above_feature`` label ``height_px`` tall: 5 % of its height, at least 1 px. A label
    keeps it off its feature's edge, and labels keep the gap of the row's tallest label between them."""

    return max(1.0, height_px * 0.05)


class _AboveFeatureLabelKeys(TypedDict):
    """The keys only an ``above_feature`` label has, in their order in its label dict: its row on its
    feature, whether it sits over its feature or under it, the offset of its contact point from its text
    anchor, and its leader (not drawn) from the feature's edge to the contact point."""

    track_id: str
    above_feature_place_above: bool
    label_contact_x_offset: float
    label_contact_y_offset: float
    leader_line: bool
    leader_start_x: float
    leader_start_y: float
    leader_end_x: float
    leader_end_y: float


class _AboveFeaturePose(NamedTuple):
    """An ``above_feature`` label's turn, text anchor and the y of its middle, and its own keys."""

    rotation_deg: float
    text_anchor: str
    middle_y: float
    label_keys: _AboveFeatureLabelKeys


def _above_feature_pose(
    width_px: float,
    height_px: float,
    position: _TrackPosition,
    base_rotation_deg: float,
    below_feature: bool,
    feature_anchor_x: float,
) -> _AboveFeaturePose:
    """An ``above_feature`` label beside its feature at ``feature_anchor_x``, its box edge one gap off the
    feature's edge."""

    # Above-feature mode tilts labels in the opposite direction of the user-provided angle.
    # In separate-strands mode, negative strand labels are mirrored and placed below features.
    rotation_deg = base_rotation_deg if below_feature else -base_rotation_deg
    # A whole turn reads level: the label is horizontal and drawn without a turn (OV-1438).
    level = is_level_rotation(rotation_deg)
    if level:
        rotation_deg = 0.0
    text_anchor = "middle" if level else "start"
    place_above = not below_feature
    y_min_offset, y_max_offset = _rotated_y_bounds_from_anchor(width_px, height_px, rotation_deg, text_anchor)
    if level:
        contact_x = 0.0
        contact_y = y_max_offset if place_above else y_min_offset
    else:
        contact_x, contact_y = _rotated_extreme_y_point_from_anchor(
            width_px, height_px, rotation_deg, text_anchor, choose_max=place_above
        )
    gap = _above_feature_gap_px(height_px)
    feature_top_y, _feature_y, feature_bottom_y = position
    if below_feature:
        # Keep rotated label top edge below the feature bottom.
        middle_y = feature_bottom_y + gap - y_min_offset
        leader_start_y = feature_bottom_y
    else:
        # Keep rotated label bottom edge above the feature top.
        middle_y = feature_top_y - gap - y_max_offset
        leader_start_y = feature_top_y
    # A horizontal label moves to the first row off its feature when its row is placed
    # (``place_linear_label_row``, LP-D120); the row's tallest label sets the row pitch.
    label_keys: _AboveFeatureLabelKeys = {
        "track_id": "track_0",
        "above_feature_place_above": place_above,
        "label_contact_x_offset": contact_x,
        "label_contact_y_offset": contact_y,
        "leader_line": False,
        "leader_start_x": feature_anchor_x,
        "leader_start_y": leader_start_y,
        "leader_end_x": feature_anchor_x,
        "leader_end_y": middle_y + contact_y,
    }
    return _AboveFeaturePose(rotation_deg, text_anchor, middle_y, label_keys)


def _linear_label_entry(
    feature_object: FeatureObject,
    label_text: str,
    font_style: LabelFontStyle,
    width_px: float,
    height_px: float,
    position: _TrackPosition,
    context: _LinearLabelContext,
    drawn_after: _DrawnAfter,
) -> LinearLabel | None:
    """A feature's measured label put on or beside its feature, or None when it is not drawn: its feature
    has no part shown, or ``label_rendering`` allows it neither inside nor beside its feature. An
    ``above_feature`` label sits beside its feature; otherwise a level label (auto mode keeps labels level
    whatever the configured turn) goes inside its feature when its advance fits there with its margin
    (Owner D-20) and its ink fits inside the drawn block somewhere (``_embedded_label_anchor_x``, Owner
    D-161), else external, in a row placed later."""

    segment = _label_segment(feature_object, context)
    if segment is None:
        return None
    feature_start_x, feature_end_x = segment.start_x, segment.end_x
    # The strand of the feature's lane, so a label stays beside its feature when the parts lie on both
    # strands (a trans-spliced gene): the side a label takes follows the lane, not one of its parts.
    strand = feature_object.strand
    assignment = feature_object.placement
    secondary_below = (
        assignment is not None and assignment.side == "below"
        and assignment.level > 0 and assignment.strand_pool == "combined"
    )
    feature_anchor_x = segment.middle_x
    feature_top_y, feature_y, feature_bottom_y = position
    pose: _AboveFeaturePose | None = None
    if context.above_feature:
        below_feature = secondary_below or (context.strandedness and strand != "positive")
        pose = _above_feature_pose(width_px, height_px, position, context.rotation_deg, below_feature, feature_anchor_x)
        rotation_deg, text_anchor, label_y = pose.rotation_deg, pose.text_anchor, pose.middle_y
        label_anchor_x = feature_anchor_x - pose.label_keys["label_contact_x_offset"]
        is_embedded = True
    else:
        rotation_deg, text_anchor = 0.0, "middle"
        label_rendering = context.label_rendering
        inside_x = (
            _embedded_label_anchor_x(feature_object, segment, label_text, font_style, position, context, drawn_after)
            if label_rendering != "external_only"
            and width_px + _EMBEDDED_LABEL_MARGIN_EM * context.font_size < abs(feature_end_x - feature_start_x) + 1
            else None
        )
        if inside_x is not None:
            label_anchor_x, label_y, is_embedded = inside_x, feature_y, True
        elif label_rendering != "embedded_only":
            label_anchor_x = feature_anchor_x
            label_y, is_embedded = 0, False
        else:
            return None
    label_entry: LinearLabel = {
        "label_text": label_text,
        "source_feature_index": feature_object.source_feature_index,
        "middle": label_anchor_x,
        "start": label_anchor_x - (width_px / 2),
        "end": label_anchor_x + (width_px / 2),
        "middle_x": label_anchor_x,
        "width_px": width_px,
        "height_px": height_px,
        "strand": strand,
        "secondary_below": secondary_below,
        "feature_middle_y": feature_y,
        "feature_top_y": feature_top_y,
        "feature_bottom_y": feature_bottom_y,
        "feature_start_x": feature_start_x,
        "feature_end_x": feature_end_x,
        "feature_anchor_x": feature_anchor_x,
        "font_size": context.font_size,
        "font_family": context.font_family,
        "font_style": font_style,
        "rotation_deg": rotation_deg,
        "text_anchor": text_anchor,
        "middle_y": label_y,
        "is_embedded": is_embedded,
    }
    if segment.wrap_row is not None:
        label_entry["wrap_row"] = segment.wrap_row
    if pose is not None:
        label_entry.update(pose.label_keys)
    elif is_embedded:
        label_entry["track_id"] = "track_0"
    return label_entry


def linear_record_labels(
    feature_dict,
    genome_length,
    alignment_width,
    canvas_geometry: LinearCanvasGeometry,
    strandedness,
    track_layout,
    profile: LinearRenderProfile,
    label_font_size: float | None = None,
    orthogroup_label_member_ids: set[str | int] | None = None,
    orthogroup_label_top_member_ids: set[str | int] | None = None,
    labels_overrides_only: bool = False,
    feature_lane_geometry: LinearFeatureLaneGeometry | None = None,
    record_transform: RecordDisplayTransform | None = None,
    label_filtering: Mapping[str, Any] | None = None,
) -> LinearRecordLabels:
    """One record's feature labels, measured and put on or beside their features.

    A feature outside the label display scope (``labels_overrides_only``, or
    not selected by orthogroup eligibility) is labeled only by its per-feature
    override. ``label_filtering``: the compiled maps when the caller holds them.
    A label is as wide as its text's advance in SVG px, the box the renderer
    anchors the text on (OV-1294). ``canvas_geometry`` gives the feature height,
    the track's gap from the axis and the arrows' automatic head, as the
    features are drawn with them.
    """
    cds_height, track_axis_gap = canvas_geometry.cds_height, canvas_geometry.track_axis_gap
    axis_gap_factor = (
        (float(track_axis_gap) / float(cds_height))
        if (track_axis_gap is not None and float(cds_height) > 0.0)
        else None
    )
    context = _linear_label_context(
        profile, genome_length, alignment_width, strandedness, record_transform, label_font_size,
        canvas_geometry.arrow_length,
    )
    if label_filtering is None:
        label_filtering = label_filter_maps(profile.config.labels.filtering.as_dict())
    positions = _feature_track_positions(
        feature_dict, cds_height, strandedness, track_layout, axis_gap_factor, feature_lane_geometry
    )
    drawn_parts, draw_order = _drawn_part_spans(feature_dict, positions, context)
    font_family, font_size = context.font_family, context.font_size
    height_margin_px = LINEAR_LABEL_HEIGHT_MARGIN_EM * float(font_size)
    font_style_of = profile.label_style.font_style
    labels: list[LinearLabel] = []
    max_bbox_height = 0.0
    for feature_id, feature_object in reversed(list(feature_dict.items())):
        # Orthogroup eligibility passes every feature when there are no member ids.
        overrides_only = labels_overrides_only or (
            orthogroup_label_member_ids is not None
            and not _passes_orthogroup_label_eligibility(
                feature_object, orthogroup_label_member_ids, orthogroup_label_top_member_ids
            )
        )
        if overrides_only and not profile.forced_labels:
            continue
        choice = feature_label(
            feature_object, label_filtering, overrides_only=overrides_only,
            feature_override=feature_object.feature_override,
        )
        label_text = choice.text
        position = positions.get(feature_id)
        if not label_text or position is None:
            continue
        font_style = font_style_of(choice.source_qualifier)
        width_px, height_px = drawn_text_box(label_text, font_family, font_size, "normal", font_style)
        height_px += height_margin_px
        # The row pitch counts every measured label, also one that is not drawn after all.
        if height_px > max_bbox_height:
            max_bbox_height = height_px
        label_entry = _linear_label_entry(
            feature_object, label_text, font_style, width_px, height_px, position, context,
            partial(drawn_parts.drawn_after, draw_order[feature_id]),
        )
        if label_entry is not None:
            labels.append(label_entry)

    top_feature_y = min((position[0] for position in positions.values()), default=0.0)
    bottom_feature_y = max((position[2] for position in positions.values()), default=0.0)
    return LinearRecordLabels(labels, top_feature_y, bottom_feature_y, max_bbox_height, float(alignment_width))


def place_linear_label_row(
    records: Sequence[tuple[LinearRecordLabels, float]],
    *,
    profile: LinearRenderProfile,
    track_layout: str,
) -> list[list[LinearLabel]]:
    """Stack the feature labels of the records in one Linear row, each with the x of its start in the
    row (records in the order the figure draws them), so that no two labels of the row overlap (OV-1188)
    and no leader is drawn over a label's letters (OV-2892).

    A record draws its leaders under its labels, so a leader may pass behind a label of its own record
    or of a record drawn later, never of a record drawn before. The external labels are stacked from
    the record drawn last, each in the lowest row free where the row draws it and above the rows that
    the leaders of the records drawn after it pass through there; the rows of a side are one row pitch
    apart from the outermost feature of the row. ``above_feature``
    labels start at their own feature: a horizontal one in the first row off it, with a leader, a turned
    one on it (LP-D120); then they move away from the axis off each other. A record's labels keep
    record coordinates, and the last record's external labels take the rows they take alone. Returns
    each record's labels: those on their features first, then the external ones by row.
    """

    if not records:
        return []
    spacing_px = float(profile.config.labels.spacing.linear)
    below = str(track_layout).strip().lower() == "below"
    labelled = [record for record, _x in records if record.labels]
    max_height = max((record.max_label_height for record in labelled), default=0.0)
    top_feature_y = min((record.top_feature_y for record in labelled), default=0.0)
    bottom_feature_y = max((record.bottom_feature_y for record in labelled), default=0.0)
    track_height = max_height + spacing_px
    # The records' keep-clear boxes (definition text) in row coordinates.
    keep_clear = [box.translated(x, 0.0) for record, x in records for box in record.keep_clear]

    def side(label: LinearLabel) -> tuple[float, float]:
        """The origin and pitch of the rows of a label's side."""

        if below or label["secondary_below"]:
            return bottom_feature_y, track_height
        return top_feature_y, -track_height

    # The external labels in stacking order (the record drawn last first) with their x span in the row; the
    # packer reads their span, and their box in a row where a keep-clear box lies (OV-1398).
    stacking = [
        (x, [(label, _row_span(label, x)) for label in record.labels if not label["is_embedded"]])
        for record, x in reversed(records)
    ]
    # The rows the labels stacked so far hold over x, and by side the rows the leaders of the records stacked
    # so far (drawn after the record being stacked) pass through at their x: those below their label's row.
    held = _RowsByX(sorted({end for _x, labels in stacking for _label, span in labels for end in (span.start, span.end)}))
    leader_points = sorted({float(label["middle"]) + x for x, labels in stacking for label, _span in labels})
    later_leaders: defaultdict[tuple[float, float], _RowsByX] = defaultdict(partial(_RowsByX, leader_points))
    for x, labels in stacking:
        stacked: list[tuple[tuple[float, float], float, int]] = []
        for label, span in labels:
            label_side = side(label)
            row = _lowest_free_row(
                held.rows_meeting(span.start, span.end) | later_leaders[label_side].rows_inside(span.start, span.end),
                _keep_clear_rows(label, x, label_side, keep_clear) if keep_clear else None,
            )
            label["track_id"] = f"track_{row}"
            held.hold(span.start, span.end, 1 << row)
            stacked.append((label_side, float(label["middle"]) + x, row))
        for label_side, leader_x, row in stacked:
            later_leaders[label_side].hold(leader_x, leader_x, (1 << row) - 2)

    if profile.label_placement == "above_feature":
        for record, _x in records:
            for label in record.labels:
                if is_horizontal_label(label):
                    _above_feature_label_in_first_row(label, track_height)
        # Every label is at its feature here; the resolver reads their anchor and box x.
        on_features = [(label, x, unit) for unit, (record, x) in enumerate(records) for label in record.labels]
        framed_labels: list[LinearLabel] = [
            {
                **label,
                "middle_x": float(label["middle_x"]) + x,
                "feature_anchor_x": float(label["feature_anchor_x"]) + x,
            }
            for label, x, _unit in on_features
        ]
        _resolve_above_feature_label_overlaps(
            framed_labels, _above_feature_gap_px(max_height), track_height, keep_clear,
            units=[unit for _label, _x, unit in on_features],
        )
        for (label, _x, _unit), framed in zip(on_features, framed_labels):
            label["middle_y"] = framed["middle_y"]
            if framed["leader_line"]:
                label["leader_line"] = True
                _update_linear_label_leader_end(label)

    placed: list[list[LinearLabel]] = []
    for record, _x in records:
        external = sorted(
            (label for label in record.labels if not label["is_embedded"]), key=lambda label: label["track_id"]
        )
        for label in external:
            # Compact vertical positioning for external labels: row N of its side
            # (``linear_label_in_row`` moves a label to another row of it).
            label["row_origin_y"], label["row_pitch"] = side(label)
            label["middle_y"] = linear_row_y(label["row_origin_y"], label["row_pitch"], linear_label_row(label))
        placed.append([label for label in record.labels if label["is_embedded"]] + external)
    return placed


def _keep_clear_rows(
    label: LinearLabel, x: float, side: tuple[float, float], keep_clear: Sequence[Aabb]
) -> Callable[[int], bool]:
    """Whether ``label`` of the record at ``x``, in a row of its ``side`` (origin, pitch), would lie over
    one of the row's ``keep_clear`` boxes (row coordinates)."""

    in_row: LinearLabel = {**label, "middle_x": float(label["middle_x"]) + x}
    origin, pitch = side
    return lambda row: _label_covers_keep_clear({**in_row, "middle_y": linear_row_y(origin, pitch, row)}, keep_clear)


def linear_row_y(origin_y: float, pitch: float, row: int) -> float:
    """The y of a label in row ``row`` of a side that starts at ``origin_y`` (the features' edge) and steps
    ``pitch`` (the tallest label plus ``labels.spacing.linear``, away from the axis): the one owner of
    a Linear label row's position, for the auto rows and the rows of horizontal ``above_feature``
    labels (LP-D120, AF-ROW-PITCH)."""

    return origin_y + pitch * row


def _above_feature_label_in_first_row(label: LinearLabel, track_height: float) -> None:
    """Put a horizontal ``above_feature`` label in the first row off its own feature, where the auto
    placement puts its first row, with a leader from the feature edge, as an auto label in its rows has
    (LP-D120). A turned label stays on its feature."""

    label["middle_y"] = _above_feature_row_y(label, track_height, 1)
    label["leader_line"] = True
    _update_linear_label_leader_end(label)


def _above_feature_row_y(label: LinearLabel, track_height: float, row: int) -> float:
    """The y of a horizontal ``above_feature`` label in row ``row`` off its own feature: the auto rows
    (``linear_row_y``) counted from the feature edge its leader starts at, away from the axis."""

    pitch = -track_height if label["above_feature_place_above"] else track_height
    return linear_row_y(float(label["leader_start_y"]), pitch, row)


def linear_label_row(label: LinearLabel) -> int:
    """The row of a label (0: on its feature, or a label that is not in a row)."""

    return int(label["track_id"].split("_")[1])


def linear_label_side(label: LinearLabel) -> tuple[float, float] | None:
    """The rows an external, horizontal label stacks in (``None`` for a label that has no rows to
    move to: embedded, above-feature mode, or without a source feature)."""

    if (
        label["is_embedded"]
        or label.get("leader_line", False)
        or label["source_feature_index"] is None
        or "row_pitch" not in label
    ):
        return None
    return label["row_origin_y"], label["row_pitch"]


def linear_label_in_row(label: LinearLabel, side: tuple[float, float], row: int) -> LinearLabel:
    """A copy of an external label in row ``row`` of its ``side`` (``linear_label_side``), at the same x
    (LP-D82 ``RGN-YIELD-ROW``)."""

    origin, pitch = side
    return {**label, "middle_y": linear_row_y(origin, pitch, row), "track_id": f"track_{row}"}


def place_wrapped_record_labels(
    record: LinearRecordLabels,
    x: float,
    row_count: int,
    *,
    profile: LinearRenderProfile,
    track_layout: str,
) -> list[LinearLabel]:
    """A wrapped record's labels, stacked row by row, so that one row's labels never push another's. Its
    definition text stands beside its first row, so only that row keeps clear of it."""

    by_row: dict[int, list[LinearLabel]] = {}
    for label in record.labels:
        by_row.setdefault(label["wrap_row"], []).append(label)
    placed: list[LinearLabel] = []
    for row in range(row_count):
        labels = by_row.get(row)
        if labels:
            placed.extend(
                place_linear_label_row(
                    [
                        (
                            record._replace(
                                labels=labels,
                                max_label_height=max(float(label["height_px"]) for label in labels),
                                keep_clear=record.keep_clear if row == 0 else (),
                            ),
                            x,
                        )
                    ],
                    profile=profile,
                    track_layout=track_layout,
                )[0]
            )
    return placed


def linear_label_on_its_wrap_row(label: LinearLabel, shift_y: float) -> LinearLabel:
    """A copy of a label placed in its row's frame, moved ``shift_y`` down into the record's first-row frame:
    from here on the labels of a wrapped record are read and counted as one list that does not overlap by row."""

    moved: LinearLabel = {
        **label,
        "middle_y": float(label["middle_y"]) + shift_y,
        "feature_middle_y": float(label["feature_middle_y"]) + shift_y,
        "feature_top_y": float(label["feature_top_y"]) + shift_y,
        "feature_bottom_y": float(label["feature_bottom_y"]) + shift_y,
    }
    if "leader_start_y" in label:
        moved["leader_start_y"] = float(label["leader_start_y"]) + shift_y
        moved["leader_end_y"] = float(label["leader_end_y"]) + shift_y
    if "row_origin_y" in label:
        moved["row_origin_y"] = float(label["row_origin_y"]) + shift_y
    return moved


class FeatureLabelRow(NamedTuple):
    """A feature label moved to another row of its side for a region label (LP-D82 ``RGN-YIELD-ROW``),
    by its record and source feature."""

    record_index: int
    source_feature_index: int
    row: int


def with_feature_label_rows(all_labels: Sequence[list[LinearLabel]], rows: Sequence[FeatureLabelRow]) -> list[list[LinearLabel]]:
    """Each record's labels with the listed feature labels moved to their rows."""

    moved = {(row.record_index, row.source_feature_index): row.row for row in rows}

    def placed(record_index: int, label: LinearLabel) -> LinearLabel:
        side = linear_label_side(label)
        source_feature_index = label["source_feature_index"]
        row = None if source_feature_index is None else moved.get((record_index, source_feature_index))
        return label if side is None or row is None else linear_label_in_row(label, side, row)

    return [[placed(record_index, label) for label in labels] for record_index, labels in enumerate(all_labels)]


def linear_leader_polyline(label: LinearLabel) -> tuple[Point, ...]:
    """The leader the record drawer draws for a Linear label (empty for an embedded label)."""

    if label.get("leader_line", False):
        return (
            (label["leader_start_x"], label["leader_start_y"]),
            (label["leader_end_x"], label["leader_end_y"]),
        )
    if label["is_embedded"]:
        return ()
    label_middle_y = float(label["middle_y"])
    label_height = float(label["height_px"])
    if label_middle_y >= float(label["feature_middle_y"]):
        # Label is below the feature track, so connect to its upper edge.
        label_edge_y = label_middle_y - (0.45 * label_height)
    else:
        # Label is above the feature track, so connect to its lower edge.
        label_edge_y = label_middle_y + (0.45 * label_height)
    return ((label["middle"], label["feature_middle_y"]), (label["middle"], label_edge_y))


def _row_label_corners(label: LinearLabel) -> list[tuple[float, float]]:
    """The corners of a label's box with the room it keeps at both ends of its text in its row: the one
    shape of a row label for the packer, the above-feature resolver and the fit count."""

    return _label_corners(label, along_text_px=_row_label_margin_px(label))


def _row_label_aabb(label: LinearLabel) -> Aabb:
    return Aabb(*aabb_from_points(_row_label_corners(label)))


def linear_label_shapes(labels: Sequence[LinearLabel], x: float = 0.0) -> list[LabelShape]:
    """One record's drawn Linear labels as the fit count sees them, moved ``x`` right (the record's
    start in its row): each row label with the room it keeps beside it, so a pair the rows separate
    for their gap counts as an overlap."""

    return [
        LabelShape(
            "linear",
            (translate_points(_row_label_corners(label), x, 0.0),),
            translate_points(linear_leader_polyline(label), x, 0.0),
        )
        for label in labels
    ]


def _leaders_over_earlier_labels(shapes: Sequence[LabelShape], owners: Sequence[int]) -> list[int]:
    """The owners of the leaders (``shapes``, each owned by its record's place in the row's drawing order)
    that pass over a label of a record drawn before theirs, with the room the label keeps in its row, one
    per such pair: the later record's group draws that leader on top of the label (OV-2892)."""

    if len(set(owners)) < 2:
        return []
    boxes = [aabb_from_points(shape.parts[0]) for shape in shapes]
    row_width = max(box[2] for box in boxes) - min(box[0] for box in boxes)
    index = IntervalIndex(bucket_size=_external_label_bucket_size(row_width))
    for label, box in enumerate(boxes):
        index.insert(label, Interval(box[0], box[2]))
    found: list[int] = []
    for leader, shape in enumerate(shapes):
        if len(shape.leader) < 2:
            continue
        xs = [point[0] for point in shape.leader]
        for label_id in index.query(Interval(min(xs), max(xs))):
            label = cast(int, label_id)  # only int ids are inserted
            if owners[label] < owners[leader] and any(
                segment_intersects_polygon(segment, shapes[label].parts[0], touching=False)
                for segment in zip(shape.leader, shape.leader[1:])
            ):
                found.append(owners[leader])
    return found


def _linear_row_label_fits(
    row: Sequence[tuple[Sequence[LinearLabel], float]],
    definition_boxes: Sequence[Sequence[Aabb]] | None = None,
) -> tuple[list[LabelFit], bool]:
    """The fit of each record's drawn feature labels in one Linear row (records in the order the figure
    draws them, each with the x of its start), counted together with the shared rule (their layout boxes
    and leaders): a pair of labels of two records counts for the record drawn later (OV-1188), and so
    does a leader of it over a label of the earlier one, as a crossing (OV-2892). A label whose letters
    cover one of its record's ``definition_boxes`` (record coordinates, as its labels) counts once for
    its record (OV-1395). Also whether an overlapping pair has a label drawn on its feature."""

    owners: list[int] = []
    labels: list[LinearLabel] = []
    shapes: list[LabelShape] = []
    for position, (record_labels, x) in enumerate(row):
        owners.extend([position] * len(record_labels))
        labels.extend(record_labels)
        shapes.extend(linear_label_shapes(record_labels, x))
    counts = [[0, 0, 0] for _record in row]
    overlaps = overlapping_pairs([shape.parts for shape in shapes], touching=False)
    for left, right in overlaps:
        counts[max(owners[left], owners[right])][0] += 1
    for left, right in crossing_pairs([shape.leader for shape in shapes]):
        counts[max(owners[left], owners[right])][1] += 1
    for owner in _leaders_over_earlier_labels(shapes, owners):
        counts[owner][1] += 1
    for position, ((record_labels, _x), boxes) in enumerate(zip(row, definition_boxes or [()] * len(row), strict=True)):
        counts[position][2] += sum(_label_covers_keep_clear(label, boxes) for label in record_labels)
    embedded_overlap = any(labels[left]["is_embedded"] or labels[right]["is_embedded"] for left, right in overlaps)
    return [LabelFit(overlap, crossing, covered) for overlap, crossing, covered in counts], embedded_overlap


def linear_row_label_fit(
    row: Sequence[tuple[Sequence[LinearLabel], float]],
    definition_boxes: Sequence[Sequence[Aabb]] | None = None,
) -> LabelFit:
    """The drawn feature labels of one Linear row (each record's labels with the x of its start, its
    ``LinearLabelFrame``) counted together, as ``linear_label_fit`` counts them, with each record's
    ``definition_boxes`` (as ``linear_label_fit`` reads them; none without them)."""

    return sum(_linear_row_label_fits(row, definition_boxes)[0], FITS)


# The drawing attribute that carries a Linear figure's label fit to the check.
LINEAR_LABEL_FIT_ATTR = "_gbdraw_linear_label_fit"


class RegionLabelConflict(NamedTuple):
    """A drawn region label still over other labels or lines (``region_label``: record index, placement order),
    with the labels among them whose requests for room may have put them in its way: the region labels it meets
    (record index, placement order), those its letters overlap and, where its letters are on leader lines in a
    track that may back it, those its backing overlaps, as that backing is what would draw it clear in front of
    the leaders; and the feature labels its letters overlap (record index, source feature index)."""

    region_label: tuple[int, int]
    region_labels_met: frozenset[tuple[int, int]]
    feature_labels_met: frozenset[tuple[int, int]]


@dataclass(frozen=True)
class RecordRegionLabels:
    """One record's drawn region (annotation) labels: their font sizes, how many pairs of
    them and other labels or lines still overlap (LP-D68), the labels in those pairs with
    what they meet (``conflicts``), and the labels left without the room between lanes they need
    (``rooms_left_out``, ``region_rooms_left_out``) with their font sizes
    (``left_out_font_sizes``, ``region_left_out_font_sizes``)."""

    font_sizes: tuple[float, ...] = ()
    overlaps: int = 0
    conflicts: tuple[RegionLabelConflict, ...] = ()
    rooms_left_out: LabelFit = FITS
    left_out_font_sizes: tuple[float, ...] = ()


class LabelRoomRequest(NamedTuple):
    """One region label's request for room the figure's plan does not have: feature labels moved to a new row
    for it (``rows``, LP-D82 ``RGN-YIELD-ROW``), the label itself moved past the letters of a region label
    placed before it (``shift``), or both (the feature labels it meets at that place moved to other rows), with
    the region label pairs of the label that it would clear (``overlaps``).
    ``region_label`` is the label: record index, placement order."""

    region_label: tuple[int, int]
    overlaps: int
    rows: tuple[FeatureLabelRow, ...] = ()
    shift: RegionLabelShift | None = None


@dataclass(frozen=True)
class LabelRoomProposal:
    """An assembly that proposes room for its region labels (``LinearLabelFit.new_rows``) and draws none of it:
    every region label may request room but those ``left_out`` (record index, placement order), whose requests a
    refused figure left out (``FeatureLabelRows.left_out_by``). Its figure is the same whatever it leaves out."""

    left_out: frozenset[tuple[int, int]] = frozenset()


@dataclass(frozen=True)
class FeatureLabelRows:
    """Label rows a figure needs room for, one per feature label: the feature labels its first assembly moved
    within their rows (``moved``) and the region labels' requests for more room (``requests``). The figure is assembled again
    with them and kept when that clears the overlaps of every requesting label and makes no other count larger
    (``keeps_feature_label_rows``); otherwise, for each region label it still has over another label or line, the
    request of at most one label is left out (``left_out_by``) and the others are proposed again
    (``LabelRoomProposal``)."""

    moved: tuple[FeatureLabelRow, ...]
    requests: tuple[LabelRoomRequest, ...]

    @classmethod
    def proposed(cls, moved: Sequence[FeatureLabelRow], requests: Sequence[LabelRoomRequest]) -> "FeatureLabelRows":
        """The rows of one proposal, one per feature label: a feature label a request moves on from the row its
        first assembly moved it to (or moves while that assembly moves it for a later label) is in the request's
        rows only."""

        requested = {(row.record_index, row.source_feature_index) for request in requests for row in request.rows}
        return cls(tuple(row for row in moved if (row.record_index, row.source_feature_index) not in requested), tuple(requests))

    @property
    def rows(self) -> tuple[FeatureLabelRow, ...]:
        """Every feature label row the figure draws: those moved within their rows and those requested."""

        return (*self.moved, *(row for request in self.requests for row in request.rows))

    @property
    def overlaps(self) -> int:
        """The region label pairs the requests would clear."""

        return sum(request.overlaps for request in self.requests)

    @property
    def region_labels(self) -> tuple[tuple[int, int], ...]:
        """The region labels that request room (record index, placement order)."""

        return tuple(request.region_label for request in self.requests)

    @property
    def region_rows(self) -> tuple[RegionLabelShift, ...]:
        """The region labels moved past the letters of another region label."""

        return tuple(request.shift for request in self.requests if request.shift is not None)

    def left_out_by(self, conflicts: Collection[RegionLabelConflict]) -> frozenset[tuple[int, int]]:
        """The region labels whose requests a figure drawn with these rows leaves out, for the region labels it
        still has in ``conflicts``: at most one label for each conflict. For a label in conflict that requested
        room, its own request; for one that requested nothing, the request of the last placed of the labels that
        requested room and may have put something in its way: the region labels it meets (whatever they moved: a
        request moves its label past other letters, or moves feature labels so that the next figure backs it
        where the first drew it unbacked) and those that moved a feature label it meets (to any row); none when no
        such label requested room. The requests placed before it were measured without it, so
        the next proposal still asks for them and the figure may keep them. Each label named requests room in
        these rows, so a proposal that leaves it out leaves out the request of one label more than these rows did."""

        requesters = set(self.region_labels)

        def mover(conflict: RegionLabelConflict) -> set[tuple[int, int]]:
            movers = [
                request.region_label
                for request in self.requests
                if request.region_label in conflict.region_labels_met
                or any((row.record_index, row.source_feature_index) in conflict.feature_labels_met for row in request.rows)
            ]
            return {max(movers)} if movers else set()

        return frozenset(
            label
            for conflict in conflicts
            for label in ({conflict.region_label} if conflict.region_label in requesters else mover(conflict))
        )


@dataclass(frozen=True)
class LinearLabelFit:
    """The drawn Linear labels that do not fit, by record.

    ``embedded_overlap`` marks an overlapping pair with a label drawn on its
    feature: the features are drawn on top of each other. ``new_rows`` are the
    feature label rows this figure has no room for yet; ``region_conflicts`` the
    region labels still over other labels or lines, with the labels they meet.
    """

    records: tuple[LabelFitRecord, ...] = ()
    embedded_overlap: bool = False
    new_rows: FeatureLabelRows | None = None
    region_conflicts: tuple[RegionLabelConflict, ...] = ()

    @property
    def fit(self) -> LabelFit:
        return sum((record.fit for record in self.records), FITS)

    @property
    def outcome(self) -> LabelFitOutcome:
        return label_fit_outcome([record.fit for record in self.records])


def linear_label_fit(
    record_labels: Sequence[tuple[str, Sequence[LinearLabel]]],
    font_size: float,
    region_labels: Sequence[RecordRegionLabels] | None = None,
    new_rows: FeatureLabelRows | None = None,
    *,
    frames: Sequence[LinearLabelFrame] | None = None,
    definition_boxes: Sequence[Sequence[Aabb]] | None = None,
) -> LinearLabelFit:
    """Count one figure's drawn Linear labels with the shared rule (LP-D48 SCOPE-ALL-LABELS).

    The feature labels of the records in one row (``frames``, where their
    labels were stacked; each record alone in its row without them) are
    counted together (OV-1188). ``definition_boxes`` are each record's definition text boxes in its
    labels' record coordinates; a label over one warns (OV-1395). ``region_labels`` are each record's region
    labels as their placer counted them (LP-D68); a record whose region labels
    overlap other labels or lines, or were left without room between lanes, gets a
    ``linear_region`` record, which only warns.
    """

    regions = list(region_labels) if region_labels is not None else [RecordRegionLabels()] * len(record_labels)
    fits: list[LabelFit] = [FITS] * len(record_labels)
    embedded_overlap = False
    for row in linear_label_rows(frames, len(record_labels)):
        row_fits, row_embedded_overlap = _linear_row_label_fits(
            [(record_labels[index][1], x) for index, x in row],
            [definition_boxes[index] for index, _x in row] if definition_boxes is not None else None,
        )
        embedded_overlap = embedded_overlap or row_embedded_overlap
        for (index, _x), fit in zip(row, row_fits, strict=True):
            fits[index] = fit
    failing: list[LabelFitRecord] = []
    for (record_id, labels), region, fit in zip(record_labels, regions, fits, strict=True):
        if not fit.fits:
            failing.append(LabelFitRecord(record_id, "linear", len(labels), font_size, fit))
        region_fit = LabelFit(0, 0, region_overlaps=region.overlaps) + region.rooms_left_out
        if not region_fit.fits:
            failing.append(
                LabelFitRecord(
                    record_id,
                    "linear_region",
                    len(region.font_sizes) + region_fit.region_left_out,
                    # The region labels' own sizes, drawn or left out.
                    max((*region.font_sizes, *region.left_out_font_sizes), default=font_size),
                    region_fit,
                )
            )
    conflicts = tuple(conflict for region in regions for conflict in region.conflicts)
    return LinearLabelFit(tuple(failing), embedded_overlap, new_rows, conflicts)


def keeps_feature_label_rows(before: LinearLabelFit, after: LinearLabelFit) -> bool:
    """Whether the figure assembled with ``before.new_rows`` (``after``) is kept: it clears the
    overlaps of the region labels that asked for the rows (LP-D77) and makes no other count larger."""

    if before.new_rows is None:
        return False
    return {conflict.region_label for conflict in after.region_conflicts}.isdisjoint(
        before.new_rows.region_labels
    ) and _no_count_larger(before.fit, after.fit, cleared=before.new_rows.overlaps)


def draws_refused_figure(first: LabelFit, drawn: LabelFit, refused: LabelFit) -> bool:
    """Whether a figure ``keeps_feature_label_rows`` refused (``refused``) is drawn in place of the one drawn so far
    (``drawn``: the first figure, or a figure refused before it) when no try is kept: it has fewer region label
    overlaps than that figure, and no count the keep rule checks is larger than in the first figure (``first``).
    Equal region label overlaps keep the earlier figure."""

    return refused.region_overlaps < drawn.region_overlaps and _no_count_larger(first, refused, cleared=0)


def draws_kept_figure(drawn: LabelFit, kept: LabelFit) -> bool:
    """Whether a figure ``keeps_feature_label_rows`` kept (``kept``) is drawn, which ends the tries: no figure drawn
    so far (``drawn``: the first figure, or the refused figure ``draws_refused_figure`` chose) has fewer region label
    overlaps; otherwise that figure is drawn. Equal region label overlaps draw the kept figure. The keep rule leaves
    a kept figure no more region label overlaps than the first figure, so only a refused figure can be drawn instead."""

    return kept.region_overlaps <= drawn.region_overlaps


def _no_count_larger(old: LabelFit, new: LabelFit, *, cleared: int) -> bool:
    """The counts the keep rule checks: ``new`` has no more region label overlaps than ``old`` less ``cleared``,
    and no more label overlaps, leader line crossings or label overlaps with the definition line."""

    return (
        new.region_overlaps <= old.region_overlaps - cleared
        and new.overlap_pairs <= old.overlap_pairs
        and new.crossing_pairs <= old.crossing_pairs
        and new.definition_overlaps <= old.definition_overlaps
    )


def check_linear_label_fit(
    label_fit: LinearLabelFit,
    verify: Callable[[Mapping[str, LabelFitValue]], LabelFitVerification],
    *,
    features_separated: bool,
) -> LabelFitReport | None:
    """Raise or warn for a drawn Linear figure whose labels do not fit.

    Placed Linear labels keep apart, so overlaps come from labels drawn on
    features drawn on top of each other; their one row puts overlapping
    features on separate tracks (LP-D52 ``E-ROW``), verified with ``verify``.
    A figure drawn with crossing leaders or with region labels over other
    labels or lines warns (LP-D68) and returns its report, which has no rows.
    """

    outcome = label_fit.outcome
    if outcome == "fits":
        return None
    rows: tuple[LabelFitRow, ...] = ()
    if outcome == "stop" and label_fit.embedded_overlap and not features_separated:
        values = SEPARATE_FEATURES_VALUES
        rows = (switch_row("separate_features", values, verify(values), offer_notice=True),)
    report = LabelFitReport(label_fit.records, rows=rows, drawn=outcome == "warn")
    raise_or_warn(report)
    return report


__all__ = [
    "LINEAR_LABEL_FIT_ATTR",
    "FeatureLabelRow",
    "FeatureLabelRows",
    "LabelRoomProposal",
    "LabelRoomRequest",
    "LinearLabelFit",
    "LinearLabelFrame",
    "LinearRecordLabels",
    "RecordRegionLabels",
    "RegionLabelConflict",
    "calculate_label_bounds",
    "check_linear_label_fit",
    "draws_kept_figure",
    "draws_refused_figure",
    "keeps_feature_label_rows",
    "linear_label_fit",
    "linear_label_in_row",
    "linear_label_row",
    "linear_label_rows",
    "linear_label_side",
    "linear_row_label_fit",
    "linear_record_labels",
    "place_linear_label_row",
    "with_feature_label_rows",
    "calculate_label_y_bounds",
    "linear_label_shapes",
    "linear_leader_polyline",
]
