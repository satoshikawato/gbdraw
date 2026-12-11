"""Deterministic radial placement for external circular feature labels."""

from __future__ import annotations

import math
from collections.abc import Sequence
from itertools import chain
from typing import cast

from ..exceptions import LabelLayoutError, ValidationError
from ..layout.spatial import Aabb, AabbIndex
from ..layout.text_geometry import (
    GEOMETRY_EPSILON,
    OrientedTextBox,
    oriented_text_box,
    segment_intersects_polygon,
    segments_intersect,
)
from ..svg.circular_arcs import position_turn_angle, position_turn_rad
from .circular_leaders import leader_crossing_count, leader_segments
from .fit import overlapping_pairs, polylines_cross
from .circular_types import CircularLabel, CircularLabelLayoutResult, LeaderObstacle

_TAU = 2.0 * math.pi
_ANGLE_EPSILON = 1e-9
_RADIAL_CLEARANCE_PX = 4.0
# OV-3841: the slanted part of a radial leader rises at least this far from the feature band.
_LEADER_MIN_SLOPE_RAD = math.radians(20.0)
_LEADER_ROOM_TOLERANCE_PX = 1e-3
_CONVERGENCE_LIMIT = 256
# Radius growth at or below this is none: the assembly stops growing the
# canvas, and an inner side waits for growth only above it (OV-694).
RADIAL_GROWTH_TOLERANCE_PX = 1e-3
# The highest ratio between the growths of two rounds that the assembly extrapolates (OV-3907): above it the rounds
# to come would add more than ten times the growth, and a small error in the ratio a large error in the radius.
_GROWTH_RATIO_EXTRAPOLATED = 0.9


def _normalize_readable_rotation(rotation_deg: float) -> float:
    normalized = ((float(rotation_deg) + 180.0) % 360.0) - 180.0
    if normalized > 90.0:
        normalized -= 180.0
    elif normalized < -90.0:
        normalized += 180.0
    return normalized


def radial_text_orientation(
    placed_angle_deg: float,
    *,
    is_inner: bool,
) -> tuple[float, str, str]:
    """Return readable SVG rotation, anchor and baseline for a radial label.

    ``placed_angle_deg`` uses genome convention: 0 degrees is twelve o'clock
    and values increase clockwise.
    """
    radial_rotation = (float(placed_angle_deg) % 360.0) - 90.0
    radial_x = math.cos(math.radians(radial_rotation))
    # Treat the exact top/bottom axes as part of the right half-plane. This
    # fixed tie-break prevents tiny input noise from flipping text 180 degrees.
    right_half = radial_x >= -_ANGLE_EPSILON
    if right_half:
        rotation = _normalize_readable_rotation(radial_rotation)
        text_anchor = "end" if is_inner else "start"
    else:
        rotation = _normalize_readable_rotation(radial_rotation + 180.0)
        text_anchor = "start" if is_inner else "end"
    return rotation, text_anchor, "middle"


def _preferred_middle(label: CircularLabel) -> float:
    return float(label.get("preferred_middle", label.get("middle", 0.0)))


def _preferred_angle_rad(label: CircularLabel, total_length: int) -> float:
    return position_turn_rad(_preferred_middle(label), total_length) % _TAU


def _radius_of_point(x_coord: float, y_coord: float) -> float:
    return math.hypot(float(x_coord), float(y_coord))


def _leader_ends(label: CircularLabel, elbow: tuple[float, float]) -> list[tuple[float, float]]:
    """Where a radial leader from ``elbow`` may end: the points of its feature's outline edge facing the label whose
    leader passes the other features it can meet (``leader_obstacles``), nearest ``elbow`` first; every point,
    nearest first, when none passes (OV-3841)."""
    points = sorted(label["feature_edge_points"], key=lambda point: math.dist(point, elbow))
    obstacles = label.get("leader_obstacles", ())
    passing = [
        point
        for point in points
        if not any(_outline_meeting((point, elbow), obstacle) is not None for obstacle in obstacles)
    ]
    return passing or points


def _leader_passing_end(label: CircularLabel, elbow: tuple[float, float]) -> tuple[float, float] | None:
    """The point of the facing edge nearest ``elbow`` whose leader passes ``leader_obstacles``; None when none does.

    Leaders from one elbow to points side by side meet the same outline edge, so each point's leader is tested first
    against the edge that stopped the leader before it (OV-3907)."""
    obstacles = label.get("leader_obstacles", ())
    # The obstacle that stopped the last leader and the edge to test first, as indices.
    blocked: tuple[int, int] | None = None
    for point in sorted(label["feature_edge_points"], key=lambda point: math.dist(point, elbow)):
        segment = (point, elbow)
        if blocked is not None:
            edge = _outline_meeting(segment, obstacles[blocked[0]], blocked[1])
            if edge is not None:
                blocked = (blocked[0], edge)
                continue
        for index, obstacle in enumerate(obstacles):
            if blocked is not None and index == blocked[0]:
                continue
            edge = _outline_meeting(segment, obstacle)
            if edge is not None:
                blocked = (index, edge)
                break
        else:
            return point
    return None


def _leader_anchor(label: CircularLabel, elbow: tuple[float, float]) -> tuple[float, float]:
    """Where a radial leader ends: the point of its feature's outline edge facing the label nearest ``elbow`` whose
    leader passes the other features (the nearest point when none does)."""
    if "feature_edge_points" not in label:
        return float(label["feature_anchor_x"]), float(label["feature_anchor_y"])
    passing = _leader_passing_end(label, elbow)
    if passing is not None:
        return passing
    return min(label["feature_edge_points"], key=lambda point: math.dist(point, elbow))


def _outline_meeting(
    segment: tuple[tuple[float, float], tuple[float, float]], obstacle: LeaderObstacle, first_edge: int = 0
) -> int | None:
    """Whether a leader segment crosses or lies inside a feature outline (a simple polygon, not always convex): None
    when it passes; else the edge to test first next time, the edge it crosses (the edges are tested from
    ``first_edge`` on) or ``first_edge`` when it lies inside."""
    (x1, y1), (x2, y2) = segment
    left, top, right, bottom = obstacle.box
    low_x, high_x = min(x1, x2), max(x1, x2)
    low_y, high_y = min(y1, y2), max(y1, y2)
    if high_x < left or low_x > right or high_y < top or low_y > bottom:
        return None
    outline, edge_boxes = obstacle.outline, obstacle.edge_boxes
    # An edge whose box lies apart from the segment's, beyond the touch tolerance, is passed over as
    # ``segments_intersect`` passes it, without the call.
    reach_x, reach_y = low_x - GEOMETRY_EPSILON, low_y - GEOMETRY_EPSILON
    for index in chain(range(first_edge, len(edge_boxes)), range(first_edge)):
        edge_left, edge_top, edge_right, edge_bottom = edge_boxes[index]
        if (
            high_x < edge_left - GEOMETRY_EPSILON
            or edge_right < reach_x
            or high_y < edge_top - GEOMETRY_EPSILON
            or edge_bottom < reach_y
        ):
            continue
        if segments_intersect(segment, (outline[index], outline[(index + 1) % len(outline)]), touching=True):
            return index
    x_coord, y_coord = segment[0]
    # A start outside the outline's box (beyond the tolerance across) is not inside: every edge it could cross to
    # its right, it crosses, and those come in pairs; none lies above or below it.
    if not (left - GEOMETRY_EPSILON < x_coord < right + GEOMETRY_EPSILON and top <= y_coord <= bottom):
        return None
    inside = False
    for (x1, y1), (x2, y2) in zip(outline, [*outline[1:], outline[0]], strict=True):
        if (y1 > y_coord) != (y2 > y_coord) and x_coord < x1 + (y_coord - y1) * (x2 - x1) / (y2 - y1):
            inside = not inside
    return first_edge if inside else None


def _leader_aim_middle(label: CircularLabel, elbow_radius_px: float, total_length: int) -> float:
    """Where a label whose feature's facing edge lies wholly under other features is aimed (OV-3841): the position
    nearest its middle, within ``leader_aim_offsets_bp``, from which the leader to its feature's facing edge passes
    none of ``leader_obstacles``; its middle when none does or it has none. The positions step half a pixel of arc
    at the elbow."""
    middle = float(label["middle"])
    if "leader_aim_offsets_bp" not in label or elbow_radius_px <= 0.0:
        return middle
    low, high = label["leader_aim_offsets_bp"]
    step_bp = 0.5 * total_length / (_TAU * float(elbow_radius_px))
    offsets = sorted(
        (index * step_bp for index in range(int(low / step_bp), int(high / step_bp) + 1)),
        key=lambda offset: (abs(offset), offset),
    )
    for offset in offsets:
        position = (middle + offset) % total_length
        if _leader_passes(label, _elbow_at(position, elbow_radius_px, total_length)):
            return position
    return middle


def _elbow_at(position_bp: float, elbow_radius_px: float, total_length: int) -> tuple[float, float]:
    angle = position_turn_rad(position_bp, total_length) - (0.5 * math.pi)
    return (elbow_radius_px * math.cos(angle), elbow_radius_px * math.sin(angle))


def _leader_passes(label: CircularLabel, elbow: tuple[float, float]) -> bool:
    """Whether a leader from ``elbow`` to its feature's facing edge can pass the label's ``leader_obstacles``."""
    return "feature_edge_points" not in label or _leader_passing_end(label, elbow) is not None


def _packed_under_obstacles(placed: Sequence[CircularLabel], total_length: int) -> int:
    """The aimed labels the packing moved to where their leaders meet the features they were aimed past (OV-3841).

    A label whose facing edge lies under other features is aimed from its preferred position; packing may move it.
    Its leader at the packed angle must pass the obstacles as it does at the preferred position, or the pass is not
    done. A label aimed where no position passes (its preferred position is its middle) is not counted."""
    count = 0
    for label in placed:
        if "leader_aim_offsets_bp" not in label:
            continue
        elbow = (float(label["middle_x"]), float(label["middle_y"]))
        preferred = _elbow_at(_preferred_middle(label), math.hypot(*elbow), total_length)
        if _leader_passes(label, preferred) and not _leader_passes(label, elbow):
            count += 1
    return count


def _aim_side(labels: Sequence[CircularLabel], anchor_radius_px: float, *, is_inner: bool, total_length: int) -> bool:
    """Aim the labels whose facing edge lies under other features from the side's elbow radius; whether a preferred
    position moved."""
    elbow_radius = anchor_radius_px + (_RADIAL_CLEARANCE_PX if is_inner else -_RADIAL_CLEARANCE_PX)
    moved = False
    for label in labels:
        if "leader_aim_offsets_bp" not in label:
            continue
        aim = _leader_aim_middle(label, elbow_radius, total_length)
        if abs(aim - _preferred_middle(label)) > _ANGLE_EPSILON:
            label["preferred_middle"] = aim
            moved = True
    return moved


def _leader_ends_in_order(placed: Sequence[CircularLabel], angles: Sequence[float]) -> list[CircularLabel]:
    """The packed labels with each leader ending, clockwise, no earlier on the circle than the leader before it.

    A leader ends at the point of its feature's facing edge nearest its elbow (``_leader_anchor``). On the slanted
    edges of two overlapping arrowheads the nearest points are their tips, which lie in the opposite order of the
    labels: the two leaders crossed, and no larger circle uncrossed them, so packing never converged (OV-3841). Ends
    in order still cross where a leader from an inner lane passes the end of a feature of an outer lane on its way
    to a label beyond that feature's: the circle had to grow until the slant fell (OV-4180). The labels come in their
    packed order with their unwrapped ``angles``. Where a leader's end lies before the end of the leader before it,
    or the two leaders cross, the two ends are chosen again from their edge points: in order, after the end before
    them, the two leaders apart, and nearest their elbows in sum. Leaders that neither cross nor end out of order
    keep their ends."""

    ordered = [label.copy() for label in placed]
    ends: list[float | None] = []

    def unwrapped(point: tuple[float, float], angle: float) -> float:
        turn = math.atan2(point[1], point[0]) + 0.5 * math.pi
        return angle + ((turn - angle + math.pi) % _TAU) - math.pi

    def anchor_of(label: CircularLabel) -> tuple[float, float]:
        return float(label["feature_anchor_x"]), float(label["feature_anchor_y"])

    def elbow_of(label: CircularLabel) -> tuple[float, float]:
        return float(label["middle_x"]), float(label["middle_y"])

    def leaders_cross(
        first: CircularLabel, first_end: tuple[float, float], second: CircularLabel, second_end: tuple[float, float]
    ) -> bool:
        return polylines_cross(
            (first_end, elbow_of(first), (float(first["leader_start_x"]), float(first["leader_start_y"]))),
            (second_end, elbow_of(second), (float(second["leader_start_x"]), float(second["leader_start_y"]))),
        )

    for index, (label, angle) in enumerate(zip(ordered, angles, strict=True)):
        points = label.get("feature_edge_points")
        if not points:
            ends.append(None)
            continue
        end = unwrapped(anchor_of(label), angle)
        before = ends[index - 1] if index else None
        if before is not None and (
            end < before - _ANGLE_EPSILON
            or leaders_cross(ordered[index - 1], anchor_of(ordered[index - 1]), label, anchor_of(label))
        ):
            previous, previous_angle = ordered[index - 1], angles[index - 1]
            earlier = ends[index - 2] if index > 1 else None
            floor = -math.inf if earlier is None else earlier
            seconds = [(second, unwrapped(second, angle)) for second in _leader_ends(label, elbow_of(label))]
            pairs = [
                (math.dist(first, elbow_of(previous)) + math.dist(second, elbow_of(label)), first, second)
                for first in _leader_ends(previous, elbow_of(previous))
                if unwrapped(first, previous_angle) >= floor - _ANGLE_EPSILON
                for second, second_end in seconds
                if second_end >= unwrapped(first, previous_angle) - _ANGLE_EPSILON
                and not leaders_cross(previous, first, label, second)
            ]
            if pairs:
                _total, first, second = min(pairs, key=lambda pair: pair[0])
                previous["feature_anchor_x"], previous["feature_anchor_y"] = first
                label["feature_anchor_x"], label["feature_anchor_y"] = second
                ends[index - 1] = unwrapped(first, previous_angle)
                end = unwrapped(second, angle)
        ends.append(end)
    return ordered


def _leader_room_text_radius(label: CircularLabel, placed_angle_rad: float, *, is_inner: bool) -> float:
    """The text radius whose leader keeps outside the feature band (OV-3841), for a label placed at ``placed_angle_rad``.

    The leader runs from the elbow (``_RADIAL_CLEARANCE_PX`` from the text, at the label's angle) to the point of its
    feature's facing outline nearest the elbow. The elbow keeps ``_RADIAL_CLEARANCE_PX`` off the lane edge facing the
    label, and away from the leader's end by a radial drop that lets the slanted part rise at least
    ``_LEADER_MIN_SLOPE_RAD`` from the band; without it, leaders of a crowded cluster ran side by side along the band
    or crossed. Features are drawn over leaders, so a leader inside the band is hidden.
    """
    radial_angle = placed_angle_rad - (0.5 * math.pi)
    lane_edge = float(label["feature_inner_radius_px"] if is_inner else label["feature_outer_radius_px"])
    sign = -1.0 if is_inner else 1.0
    elbow_radius = lane_edge + sign * _RADIAL_CLEARANCE_PX
    anchor = _leader_anchor(label, (elbow_radius * math.cos(radial_angle), elbow_radius * math.sin(radial_angle)))
    anchor_radius = math.hypot(*anchor)
    turn = abs(((math.atan2(anchor[1], anchor[0]) - radial_angle + math.pi) % _TAU) - math.pi)
    drop = max(
        _RADIAL_CLEARANCE_PX,
        math.tan(_LEADER_MIN_SLOPE_RAD) * anchor_radius * math.sin(min(turn, 0.5 * math.pi)),
    )
    if is_inner:
        elbow_radius = min(elbow_radius, anchor_radius - drop)
    else:
        elbow_radius = max(elbow_radius, anchor_radius + drop)
    return elbow_radius + sign * _RADIAL_CLEARANCE_PX


def _outer_base_anchor(label: CircularLabel, outer_reserved_radius_px: float, total_length: int) -> float:
    elbow_radius = _radius_of_point(label["middle_x"], label["middle_y"])
    configured_minimum = float(label.get("min_outer_start_radius_px", 0.0))
    return max(
        elbow_radius + _RADIAL_CLEARANCE_PX,
        _leader_room_text_radius(label, _preferred_angle_rad(label, total_length), is_inner=False),
        configured_minimum,
        float(outer_reserved_radius_px) + _RADIAL_CLEARANCE_PX,
    )


def _inner_base_anchor(label: CircularLabel, total_length: int) -> float:
    elbow_radius = _radius_of_point(label["middle_x"], label["middle_y"])
    band_clear = _leader_room_text_radius(label, _preferred_angle_rad(label, total_length), is_inner=True)
    configured_maximum = float(label.get("max_inner_start_radius_px", band_clear))
    return max(0.0, min(elbow_radius - _RADIAL_CLEARANCE_PX, band_clear, configured_maximum))


def _seam_order(labels: Sequence[CircularLabel], total_length: int) -> list[CircularLabel]:
    ordered = sorted(
        labels,
        key=lambda label: (
            _preferred_angle_rad(label, total_length),
            str(label.get("stable_id", label.get("feature_id", ""))),
            int(label.get("input_order", 0)),
        ),
    )
    if len(ordered) < 2:
        return ordered
    angles = [_preferred_angle_rad(label, total_length) for label in ordered]
    gaps = [
        ((angles[(index + 1) % len(angles)] - angles[index]) % _TAU)
        for index in range(len(angles))
    ]
    seam_after = max(range(len(gaps)), key=lambda index: (gaps[index], -index))
    start = (seam_after + 1) % len(ordered)
    return ordered[start:] + ordered[:start]


def _pair_clearance_px(first: CircularLabel, second: CircularLabel, spacing_px: float) -> float:
    return (
        0.5 * float(first.get("height_px", 0.0))
        + 0.5 * float(second.get("height_px", 0.0))
        + max(0.0, float(spacing_px))
        + 0.75
    )


def _required_collision_radius(labels: Sequence[CircularLabel], spacing_px: float) -> float:
    if len(labels) < 2:
        return 0.0
    circumference = sum(
        _pair_clearance_px(labels[index - 1], labels[index], spacing_px)
        for index in range(len(labels))
    )
    return circumference / _TAU


def _pack_angles(
    labels: Sequence[CircularLabel],
    total_length: int,
    collision_radius_px: float,
    spacing_px: float,
) -> list[float]:
    """The placed angles of ``labels``: the midpoint of the clockwise and the counterclockwise packing.

    Clockwise packing alone keeps a crowded cluster's first label on its feature and pushes the others clockwise;
    counterclockwise packing does the mirror. Both obey the same cyclic gap constraints, so their midpoint does too
    and keeps the text order, and it spreads a cluster to both sides of its features. It is the one rule for every
    cluster: packing that ran clockwise alone unless its leaders crossed turned a whole cluster by degrees when a
    leader end moved by a pixel (OV-3648).
    """
    if not labels:
        return []
    if len(labels) == 1:
        return [_preferred_angle_rad(labels[0], total_length)]

    radius = max(1.0, float(collision_radius_px))
    preferred: list[float] = []
    wrap_offset = 0.0
    previous_raw: float | None = None
    for label in labels:
        raw_angle = _preferred_angle_rad(label, total_length)
        if previous_raw is not None and raw_angle < previous_raw - _ANGLE_EPSILON:
            wrap_offset += _TAU
        preferred.append(raw_angle + wrap_offset)
        previous_raw = raw_angle
    gaps = [
        _pair_clearance_px(labels[index - 1], labels[index], spacing_px) / radius
        for index in range(len(labels))
    ]

    start_angle = preferred[0]
    placed: list[float] = []
    for _ in range((4 * len(labels)) + 4):
        placed = [start_angle]
        for index in range(1, len(labels)):
            placed.append(max(preferred[index], placed[index - 1] + gaps[index]))
        closing_overflow = (placed[-1] + gaps[0]) - (placed[0] + _TAU)
        if closing_overflow <= _ANGLE_EPSILON:
            break
        start_angle += closing_overflow
    else:  # pragma: no cover - arithmetic guard for non-finite input
        raise LabelLayoutError("radial label cyclic relaxation did not converge")

    end_angle = preferred[-1]
    for _ in range((4 * len(labels)) + 4):
        backward = [end_angle]
        for index in range(len(labels) - 2, -1, -1):
            backward.append(min(preferred[index], backward[-1] - gaps[index + 1]))
        backward.reverse()
        overflow = backward[-1] + gaps[0] - backward[0] - _TAU
        if overflow <= _ANGLE_EPSILON:
            break
        end_angle -= overflow
    else:  # pragma: no cover - arithmetic guard for non-finite input
        raise LabelLayoutError("radial label cyclic relaxation did not converge")

    return [((first + second) / 2.0) % _TAU for first, second in zip(placed, backward, strict=True)]


def _make_placed_label(
    source: CircularLabel,
    *,
    total_length: int,
    placed_angle_rad: float,
    text_anchor_radius_px: float,
) -> CircularLabel:
    label = source.copy()
    is_inner = bool(label.get("is_inner", False))
    placed_angle_deg = math.degrees(placed_angle_rad) % 360.0
    radial_angle = placed_angle_rad - (0.5 * math.pi)
    radial_x = math.cos(radial_angle)
    radial_y = math.sin(radial_angle)
    text_x = float(text_anchor_radius_px) * radial_x
    text_y = float(text_anchor_radius_px) * radial_y
    rotation_deg, text_anchor, dominant_baseline = radial_text_orientation(
        placed_angle_deg,
        is_inner=is_inner,
    )
    box = oriented_text_box(
        text_x,
        text_y,
        float(label.get("width_px", 0.0)),
        float(label.get("height_px", 0.0)),
        rotation_deg,
        text_anchor,
    )

    if is_inner:
        elbow_radius = text_anchor_radius_px + _RADIAL_CLEARANCE_PX
    else:
        elbow_radius = max(0.0, text_anchor_radius_px - _RADIAL_CLEARANCE_PX)
    elbow_x = elbow_radius * radial_x
    elbow_y = elbow_radius * radial_y
    anchor_x, anchor_y = _leader_anchor(source, (elbow_x, elbow_y))

    label.update(
        {
            "placement": "radial",
            "preferred_middle": _preferred_middle(source),
            "preferred_angle_deg": position_turn_angle(_preferred_middle(source), total_length) % 360.0,
            "placed_angle_deg": placed_angle_deg,
            "middle": (placed_angle_deg / 360.0) * float(total_length),
            "start_x": text_x,
            "start_y": text_y,
            "text_x": text_x,
            "text_y": text_y,
            "rotation_deg": rotation_deg,
            "text_anchor": text_anchor,
            "dominant_baseline": dominant_baseline,
            "middle_x": elbow_x,
            "middle_y": elbow_y,
            "feature_anchor_x": anchor_x,
            "feature_anchor_y": anchor_y,
            "leader_start_x": text_x,
            "leader_start_y": text_y,
            "oriented_corners": box.corners,
            "aabb_local": box.aabb,
        }
    )
    return label


def _box_for_label(label: CircularLabel, padding_px: float = 0.0) -> OrientedTextBox:
    return oriented_text_box(
        float(label.get("text_x", label.get("start_x", 0.0))),
        float(label.get("text_y", label.get("start_y", 0.0))),
        float(label.get("width_px", 0.0)),
        float(label.get("height_px", 0.0)),
        float(label.get("rotation_deg", 0.0)),
        str(label.get("text_anchor", "middle")),
        padding_px=padding_px,
    )


def _text_collision_pairs(labels: Sequence[CircularLabel], spacing_px: float) -> list[tuple[int, int]]:
    padding = 0.5 * max(0.0, float(spacing_px))
    return overlapping_pairs(
        [(_box_for_label(label, padding_px=padding).corners,) for label in labels],
        touching=False,
    )


# How far apart (px) a leader's box and a text box must lie for the leader to be passed over without the polygon test:
# far beyond the tolerance of the test (``GEOMETRY_EPSILON``) and its rounding.
_APART_PX = 1e-6


def _leader_text_collision_count(labels: Sequence[CircularLabel]) -> int:
    boxes = [_box_for_label(label) for label in labels]
    box_index = AabbIndex(bucket_size=64.0)
    for index, box in enumerate(boxes):
        box_index.insert(index, Aabb(*box.aabb))
    count = 0
    for label_index, label in enumerate(labels):
        for segment in leader_segments(label):
            (x1, y1), (x2, y2) = segment
            low_x, high_x = min(x1, x2) - _APART_PX, max(x1, x2) + _APART_PX
            low_y, high_y = min(y1, y2) - _APART_PX, max(y1, y2) + _APART_PX
            for candidate in box_index.query_segment(*segment):
                # Every id inserted into box_index above is a label index (int).
                candidate_index = cast(int, candidate)
                if candidate_index == label_index:
                    continue
                # A leader whose box lies apart from a text box neither crosses it nor lies inside it.
                left, top, right, bottom = boxes[candidate_index].aabb
                if high_x < left or right < low_x or high_y < top or bottom < low_y:
                    continue
                if segment_intersects_polygon(segment, boxes[candidate_index].corners, touching=False):
                    count += 1
    return count


def _order_violation_count(labels: Sequence[CircularLabel]) -> int:
    if len(labels) < 2:
        return 0
    preferred = sorted(range(len(labels)), key=lambda index: float(labels[index]["preferred_angle_deg"]))
    placed = sorted(range(len(labels)), key=lambda index: float(labels[index]["placed_angle_deg"]))
    if not preferred:
        return 0
    doubled = placed + placed
    return 0 if any(doubled[offset : offset + len(preferred)] == preferred for offset in range(len(placed))) else 1


def _content_bounds(labels: Sequence[CircularLabel]) -> tuple[float, float, float, float] | None:
    if not labels:
        return None
    points: list[tuple[float, float]] = []
    for label in labels:
        points.extend(tuple(label.get("oriented_corners", ())))
        for segment in leader_segments(label):
            points.extend(segment)
    if not points:
        return None
    return (
        min(point[0] for point in points),
        min(point[1] for point in points),
        max(point[0] for point in points),
        max(point[1] for point in points),
    )


class _InwardSearch:
    """Where the inner text moves inward to its leaders' room (OV-3841). The room moves too, as packing changes with
    the radius. A radius is short when it lies more than the tolerance above its room. Each move goes to the room of
    the radius it leaves; once a move recovers less than half of the shortfall, the highest radius that is not short
    is searched, to the tolerance, in the interval between the lowest radius found short and the highest found not
    short, at first ``minimum_radius``, whose room is never below it. The next radius is where the excess (the
    shortfall less the tolerance), drawn as a straight line through the interval's ends, meets zero (false position:
    an end kept twice in a row counts half its excess), moved half the tolerance past it, away from the end the last
    move replaced, so that the interval closes from both sides; the interval's middle when it did not halve in three
    moves. A short radius whose room lies at or below the interval's low end sends the text to that end, as the room
    only falls as the text moves inward (OV-3907: a crowded side moved inward by ever smaller steps until the pass
    limit stopped it; halving alone took about 20 passes a side)."""

    def __init__(self, minimum_radius: float) -> None:
        self.previous_shortfall: float | None = None
        # The interval's ends as (radius, excess); the room of ``minimum_radius`` is at most it (an excess of minus
        # the tolerance or less).
        self.low = (minimum_radius, -_LEADER_ROOM_TOLERANCE_PX)
        self.high: tuple[float, float] | None = None
        # Moves in a row that replaced the same end: positive for the high end, negative for the low end.
        self.same_end_moves = 0
        self.width_before = math.inf
        self.moves_since_halved = 0

    def next_radius(self, radius: float, room_radius: float) -> float | None:
        """The radius the text moves to from ``radius``, whose room is at ``room_radius``; None when it stays."""
        shortfall = radius - room_radius
        excess = shortfall - _LEADER_ROOM_TOLERANCE_PX
        if self.high is None:
            previous, self.previous_shortfall = self.previous_shortfall, shortfall
            if excess <= 0.0:
                return None
            if previous is None or shortfall <= 0.5 * previous or room_radius <= self.low[0]:
                return room_radius
            self.high, self.same_end_moves = (radius, excess), 1
        elif self.high[0] - self.low[0] <= _LEADER_ROOM_TOLERANCE_PX:
            return None
        elif excess > 0.0 and room_radius <= self.low[0]:
            self.high = self.low
            return self.low[0]
        elif excess > 0.0:
            self.high = (radius, excess)
            self.same_end_moves = max(self.same_end_moves, 0) + 1
        else:
            self.low = (radius, excess)
            self.same_end_moves = min(self.same_end_moves, 0) - 1
        (low, low_excess), (high, high_excess) = self.low, self.high
        if high - low <= _LEADER_ROOM_TOLERANCE_PX:
            return None if radius == low else low
        if high - low <= 0.5 * self.width_before:
            self.width_before, self.moves_since_halved = high - low, 0
        else:
            self.moves_since_halved += 1
        if self.moves_since_halved >= 3:
            return 0.5 * (low + high)
        if self.same_end_moves > 1:
            low_excess *= 0.5 ** (self.same_end_moves - 1)
        elif self.same_end_moves < -1:
            high_excess *= 0.5 ** (-self.same_end_moves - 1)
        crossing = high - high_excess * (high - low) / (high_excess - low_excess)
        crossing += 0.5 * _LEADER_ROOM_TOLERANCE_PX * (-1.0 if self.same_end_moves > 0 else 1.0)
        margin = 0.5 * _LEADER_ROOM_TOLERANCE_PX
        return min(max(crossing, low + margin), high - margin)


class RadialGrowthSteps:
    """How far the assembly grows the radius after each round of radial placement (OV-3907, LP-D49 ``RADIAL-JOIN``).

    A round asks for the growth its inner text still lacks. Growing the radius by it makes room for the text, but the
    leaders' room grows more slowly than the radius, so each round regains a fixed share of what the round before
    added and the growths fall by a nearly constant ratio, down to the tolerance (a dozen rounds where the room
    grows with two thirds of the radius). When a growth falls by more than the tolerance from the growth applied in
    the round before it, at most to ``_GROWTH_RATIO_EXTRAPOLATED`` of it, the growths the rounds to come would ask at
    that ratio, down to the first at or below the tolerance, are applied at once: the radius those rounds would stop
    at, reached in one round. The round after such a step and the first round (asked before the tracks are held for
    growth) are applied as asked. A growth that does not fall by more than the tolerance two rounds in a row means
    growing no longer makes room: the layout is refused."""

    def __init__(self) -> None:
        self.refused = False
        self._previous_growth: float | None = None
        self._stagnant_rounds = 0
        # The growth applied as asked in the round before, which a falling growth is compared with.
        self._applied_as_asked: float | None = None

    def step(self, growth: float) -> float | None:
        """The radius growth to apply after a round that asked for ``growth``; None when growing stops."""
        if growth <= RADIAL_GROWTH_TOLERANCE_PX:
            return None
        if self._previous_growth is not None and growth >= self._previous_growth - RADIAL_GROWTH_TOLERANCE_PX:
            self._stagnant_rounds += 1
        else:
            self._stagnant_rounds = 0
        if self._stagnant_rounds >= 2:
            self.refused = True
            return None
        first, self._previous_growth = self._previous_growth is None, growth
        earlier, self._applied_as_asked = self._applied_as_asked, None if first else growth
        if earlier is None or growth > min(_GROWTH_RATIO_EXTRAPOLATED * earlier, earlier - RADIAL_GROWTH_TOLERANCE_PX):
            return growth
        ratio = growth / earlier
        self._applied_as_asked = None
        rounds = max(1, math.ceil(math.log(RADIAL_GROWTH_TOLERANCE_PX / growth) / math.log(ratio)))
        return growth * (1.0 - ratio**rounds) / (1.0 - ratio)


def _place_side(
    labels: Sequence[CircularLabel],
    *,
    total_length: int,
    spacing_px: float,
    is_inner: bool,
    outer_reserved_radius_px: float,
    inner_reserved_outer_radius_px: float,
) -> tuple[list[CircularLabel], float]:
    copied = [label.copy() for label in labels]
    if not copied:
        return [], 0.0
    ordered = _seam_order(copied, total_length)
    max_width = max(float(label.get("width_px", 0.0)) for label in ordered)
    density_radius = _required_collision_radius(ordered, spacing_px)
    required_growth = 0.0
    minimum_anchor = 0.0

    def side_base_anchors() -> list[float]:
        if is_inner:
            return [_inner_base_anchor(label, total_length) for label in ordered]
        return [_outer_base_anchor(label, outer_reserved_radius_px, total_length) for label in ordered]

    base_anchors = side_base_anchors()
    if is_inner:
        minimum_anchor = max(
            float(inner_reserved_outer_radius_px) + max_width + _RADIAL_CLEARANCE_PX,
            density_radius + max_width + 1.0,
        )
        anchor_radius = max(min(base_anchors), minimum_anchor)
        collision_radius = max(1.0, anchor_radius - max_width)
    else:
        anchor_radius = max(max(base_anchors), density_radius + 1.0)
        collision_radius = anchor_radius

    pushed_out = False
    inward = _InwardSearch(minimum_anchor)
    for _ in range(_CONVERGENCE_LIMIT):
        # A label whose leader must pass other features is aimed from this pass's elbow radius (OV-3841).
        if _aim_side(ordered, anchor_radius, is_inner=is_inner, total_length=total_length):
            ordered = _seam_order(ordered, total_length)
            base_anchors = side_base_anchors()
        angles = _pack_angles(ordered, total_length, collision_radius, spacing_px)
        # The leaders' room at the packed angles (OV-3841): inner text moves inward to it while it may, else the
        # radius must grow; outer text moves outward to it.
        room = [
            _leader_room_text_radius(label, angle, is_inner=is_inner)
            for label, angle in zip(ordered, angles, strict=True)
        ]
        if is_inner:
            limit = min(min(base_anchors), min(room))
            target = max(limit, minimum_anchor)
            step = None if pushed_out else inward.next_radius(anchor_radius, target)
            if step is not None:
                collision_radius -= anchor_radius - step
                anchor_radius = step
                continue
            required_growth = max(0.0, anchor_radius - limit)
        elif max(room) > anchor_radius + _LEADER_ROOM_TOLERANCE_PX:
            collision_radius += max(room) - anchor_radius
            anchor_radius = max(room)
            continue
        # Labels are placed only for a pass that keeps its radius.
        placed = _leader_ends_in_order(
            [
                _make_placed_label(
                    label,
                    total_length=total_length,
                    placed_angle_rad=angle,
                    text_anchor_radius_px=anchor_radius,
                )
                for label, angle in zip(ordered, angles, strict=True)
            ],
            angles,
        )
        collisions = _text_collision_pairs(placed, spacing_px)
        leader_text_collisions = _leader_text_collision_count(placed)
        leader_crossings = leader_crossing_count(placed)
        order_violations = _order_violation_count(placed)
        buried_leaders = _packed_under_obstacles(placed, total_length)
        awaiting_inner_preflight = is_inner and required_growth > RADIAL_GROWTH_TOLERANCE_PX
        if not collisions and (
            awaiting_inner_preflight
            or (not leader_text_collisions and not leader_crossings and not order_violations and not buried_leaders)
        ):
            return placed, required_growth
        radial_deficit = max(
            (
                _pair_clearance_px(placed[left], placed[right], spacing_px)
                for left, right in collisions
            ),
            default=max(
                _RADIAL_CLEARANCE_PX,
                max(float(label.get("height_px", 0.0)) for label in placed)
                + max(0.0, float(spacing_px)),
            ),
        )
        anchor_radius += radial_deficit
        collision_radius += radial_deficit
        pushed_out = True
    raise LabelLayoutError(
        "radial label packing did not converge after deterministic radius expansion; "
        f"side={'inner' if is_inner else 'outer'}, labels={len(ordered)}"
    )


def place_radial_labels(
    outer_labels: Sequence[CircularLabel],
    inner_labels: Sequence[CircularLabel],
    *,
    total_length: int,
    spacing_px: float,
    outer_reserved_radius_px: float = 0.0,
    inner_reserved_outer_radius_px: float = 0.0,
) -> CircularLabelLayoutResult:
    """Place all selected external labels without count or text-length cutoffs."""
    if total_length <= 0:
        raise ValidationError("radial circular labels require a positive genome length")
    outer, outer_growth = _place_side(
        outer_labels,
        total_length=total_length,
        spacing_px=spacing_px,
        is_inner=False,
        outer_reserved_radius_px=outer_reserved_radius_px,
        inner_reserved_outer_radius_px=inner_reserved_outer_radius_px,
    )
    inner, inner_growth = _place_side(
        inner_labels,
        total_length=total_length,
        spacing_px=spacing_px,
        is_inner=True,
        outer_reserved_radius_px=outer_reserved_radius_px,
        inner_reserved_outer_radius_px=inner_reserved_outer_radius_px,
    )
    labels = sorted(
        outer + inner,
        key=lambda label: (float(label["placed_angle_deg"]), bool(label.get("is_inner", False))),
    )
    text_collisions = len(_text_collision_pairs(labels, spacing_px))
    leader_text_collisions = _leader_text_collision_count(labels)
    leader_crossings = leader_crossing_count(labels)
    order_violations = _order_violation_count(outer) + _order_violation_count(inner)
    # The assembly grows the canvas while growth is required and refuses a layout
    # that still collides once it stops (LP-D49 ``RADIAL-JOIN``).
    return CircularLabelLayoutResult(
        labels=tuple(labels),
        content_bounds=_content_bounds(labels),
        required_radius_growth_px=max(outer_growth, inner_growth),
        text_collision_count=text_collisions,
        leader_text_collision_count=leader_text_collisions,
        leader_crossing_count=leader_crossings,
        order_violation_count=order_violations,
    )


__all__ = ["RADIAL_GROWTH_TOLERANCE_PX", "RadialGrowthSteps", "place_radial_labels", "radial_text_orientation"]
