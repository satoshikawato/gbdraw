"""What a Circular track paints, as radial spans along the circle, and whether a box meets it.

A track's owner describes its paint: a ring between two radii over an arc (a feature block, the axis circle, a
conservation hit, an annotation band), the area between a circle and a line drawn through samples (GC content, GC
skew, depth), or a convex polygon (a tick mark, an axis tick label, an annotation label). ``box_meets_ink``
and ``polygon_meets_ink`` cast rays from the centre through an upright box or a convex polygon (a stroke, a turned
label's letters) and ask whether any ray meets it and the paint at the same radius.
The centre definition text warns only when one of its line boxes meets a track's paint (D-18).
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import NamedTuple, TypeAlias

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ..svg.circular_arcs import position_angles_rad
from .circular import LAYOUT_EPSILON, RadialBand
from .spatial import Aabb

# Rays through a box are this far apart at most, in turns of the circle (0.25 degrees).
_RAY_STEP_TURNS = 0.25 / 360.0


@dataclass(frozen=True, eq=False)
class CircularInkRing:
    """Paint between two radii over the arc from ``start_turn`` to ``end_turn`` (display turns from the top,
    clockwise; the whole circle by default)."""

    band: RadialBand
    start_turn: float = 0.0
    end_turn: float = 1.0

    def spans(self, turns: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        if self.end_turn - self.start_turn >= 1.0:
            inside = np.ones(turns.shape, dtype=bool)
        elif self.start_turn <= self.end_turn:
            inside = (turns >= self.start_turn) & (turns <= self.end_turn)
        else:
            inside = (turns >= self.start_turn) | (turns <= self.end_turn)
        inner = np.where(inside, float(self.band.inner_px), np.inf)
        outer = np.where(inside, float(self.band.outer_px), -np.inf)
        return inner, outer

    @property
    def nearest_px(self) -> float:
        return float(self.band.inner_px)

    def ray_turns(self) -> NDArray[np.float64]:
        if self.end_turn - self.start_turn >= 1.0:
            return np.empty(0)
        return np.array([self.start_turn, self.end_turn], dtype=float)


@dataclass(frozen=True, eq=False)
class CircularInkProfile:
    """The area between the circle at ``base_px`` and a line through samples: at ``turns[i]`` the paint spans
    ``inner_px[i]`` to ``outer_px[i]``, straight between samples."""

    turns: NDArray[np.float64]
    inner_px: NDArray[np.float64]
    outer_px: NDArray[np.float64]

    @classmethod
    def between(
        cls,
        positions: ArrayLike,
        radii: ArrayLike,
        *,
        record_length: int,
        base_px: float,
        pad_px: float = 0.0,
    ) -> CircularInkProfile:
        """The paint between the circle at ``base_px`` and the line through ``radii`` at display ``positions``,
        widened by ``pad_px`` (half a stroke)."""

        line = np.asarray(radii, dtype=float)
        turns = np.asarray(positions, dtype=float) / float(record_length)
        return cls(
            turns=np.mod(turns, 1.0),
            inner_px=np.minimum(line, base_px) - pad_px,
            outer_px=np.maximum(line, base_px) + pad_px,
        )

    @classmethod
    def along(cls, positions: ArrayLike, radii: ArrayLike, *, record_length: int, pad_px: float) -> CircularInkProfile:
        """The paint of the line through ``radii`` at display ``positions`` alone, ``pad_px`` (half its stroke) to
        either side."""

        line = np.asarray(radii, dtype=float)
        turns = np.asarray(positions, dtype=float) / float(record_length)
        return cls(turns=np.mod(turns, 1.0), inner_px=line - pad_px, outer_px=line + pad_px)

    def spans(self, turns: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        if self.turns.size == 0:
            return np.full(turns.shape, np.inf), np.full(turns.shape, -np.inf)
        inner = np.interp(turns, self.turns, self.inner_px, period=1.0)
        outer = np.interp(turns, self.turns, self.outer_px, period=1.0)
        return inner, outer

    @property
    def nearest_px(self) -> float:
        return float(self.inner_px.min()) if self.inner_px.size else math.inf

    def ray_turns(self) -> NDArray[np.float64]:
        return self.turns


@dataclass(frozen=True, eq=False)
class CircularInkPolygon:
    """Paint inside a convex polygon, in coordinates around the circle centre (y down, as drawn)."""

    points: tuple[tuple[float, float], ...]

    @classmethod
    def segment(cls, start: tuple[float, float], end: tuple[float, float], half_width: float) -> CircularInkPolygon:
        """A straight stroke from ``start`` to ``end`` with butt caps, ``half_width`` to each side."""

        (x1, y1), (x2, y2) = start, end
        length = math.hypot(x2 - x1, y2 - y1)
        if length <= 0.0:
            nx, ny = half_width, 0.0
        else:
            nx, ny = -(y2 - y1) / length * half_width, (x2 - x1) / length * half_width
        return cls(((x1 + nx, y1 + ny), (x2 + nx, y2 + ny), (x2 - nx, y2 - ny), (x1 - nx, y1 - ny)))

    @classmethod
    def box(cls, box: Aabb) -> CircularInkPolygon:
        return cls(((box.min_x, box.min_y), (box.max_x, box.min_y), (box.max_x, box.max_y), (box.min_x, box.max_y)))

    @cached_property
    def _edges(self) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """Each edge's outward normal (one row per edge) and that normal's dot product with the edge's start."""

        points = np.asarray(self.points, dtype=float)
        centroid = points.mean(axis=0)
        normals, limits = [], []
        for index in range(len(points)):
            p0, p1 = points[index], points[(index + 1) % len(points)]
            normal = np.array([p1[1] - p0[1], p0[0] - p1[0]])
            if float(np.dot(normal, centroid - p0)) > 0.0:
                normal = -normal
            normals.append(normal)
            limits.append(float(np.dot(normal, p0)))
        return np.array(normals, dtype=float).reshape(-1, 2), np.array(limits, dtype=float)

    def spans(self, turns: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        angles = position_angles_rad(turns)
        dx, dy = np.cos(angles), np.sin(angles)
        normals, limits = self._edges
        # Inside: normal . (t * d - p0) <= 0, so t * (normal . d) <= normal . p0; one row per edge.
        along = normals[:, :1] * dx + normals[:, 1:] * dy
        limit = limits[:, None]
        bound = limit / np.where(np.abs(along) < 1e-12, 1.0, along)
        entry = np.maximum(0.0, np.where(along < -1e-12, bound, 0.0).max(axis=0, initial=0.0))
        exit_ = np.where(along > 1e-12, bound, np.inf).min(axis=0, initial=np.inf)
        exit_ = np.where(((np.abs(along) <= 1e-12) & (limit < 0.0)).any(axis=0), -np.inf, exit_)
        missed = exit_ < entry
        return np.where(missed, np.inf, entry), np.where(missed, -np.inf, exit_)

    @cached_property
    def farthest_px(self) -> float:
        """How far from the centre the polygon reaches: at one of its corners, as it is convex."""

        return max(math.hypot(x, y) for x, y in self.points)

    @cached_property
    def nearest_px(self) -> float:
        """How near the centre the polygon comes (0 where it holds the centre): measured once, as a track's paint
        is counted against each line of the centre definition (``box_meets_ink``)."""

        edges = list(zip(self.points, (*self.points[1:], self.points[0])))
        sides = {math.copysign(1.0, x1 * y2 - x2 * y1) for (x1, y1), (x2, y2) in edges}
        return 0.0 if len(sides) == 1 else min(_segment_distance(p0, p1) for p0, p1 in edges)

    def ray_turns(self) -> NDArray[np.float64]:
        return self._ray_turns

    @cached_property
    def _ray_turns(self) -> NDArray[np.float64]:
        """The turn of the ray through each corner: measured once, as a mark's paint is asked about by each place a
        label is tried at (``ink_meeting_band``)."""

        points = np.asarray(self.points, dtype=float)
        turns = _turns_of(np.arctan2(points[:, 1], points[:, 0]))
        turns.flags.writeable = False
        return turns


CircularInk: TypeAlias = CircularInkRing | CircularInkProfile | CircularInkPolygon


class CircularTextInk(NamedTuple):
    """One text along a circle: the box the layout places it by (``box``: its line box over its advance, as its
    margins are kept), and the ink box of each glyph it paints (``glyphs``), each between the nearest and the farthest
    radius it reaches over the rays it covers."""

    box: CircularInkRing
    glyphs: tuple[CircularInkRing, ...]


def _segment_distance(start: tuple[float, float], end: tuple[float, float]) -> float:
    """How near the centre the segment from ``start`` to ``end`` comes."""

    (x1, y1), (x2, y2) = start, end
    dx, dy = x2 - x1, y2 - y1
    length = dx * dx + dy * dy
    t = 0.0 if length <= 0.0 else min(1.0, max(0.0, -(x1 * dx + y1 * dy) / length))
    return math.hypot(x1 + t * dx, y1 + t * dy)


def paint_shows(color: str, opacity: float = 1.0) -> bool:
    """Whether a fill or stroke of ``color`` at ``opacity`` paints at all."""

    return str(color).strip().lower() != "none" and float(opacity) > 0


def stroke_pad_px(color: str, width: float) -> float:
    """How far a stroke paints past its line: half its width, when it paints at all."""

    return 0.5 * float(width) if float(width) > 0 and paint_shows(color) else 0.0


def _turns_of(angles: NDArray[np.float64]) -> NDArray[np.float64]:
    return np.mod((angles + 0.5 * math.pi) / (2.0 * math.pi), 1.0)


def _box_turn_range(box: Aabb) -> tuple[float, float] | None:
    """The arc of turns a box covers seen from the centre, or ``None`` when the box holds the centre."""

    if box.min_x <= 0.0 <= box.max_x and box.min_y <= 0.0 <= box.max_y:
        return None
    corners = np.array(
        [
            math.atan2(y, x)
            for x, y in ((box.min_x, box.min_y), (box.min_x, box.max_y), (box.max_x, box.min_y), (box.max_x, box.max_y))
        ]
    )
    middle = math.atan2(0.5 * (box.min_y + box.max_y), 0.5 * (box.min_x + box.max_x))
    relative = np.mod(corners - middle + math.pi, 2.0 * math.pi) - math.pi
    start = float(_turns_of(np.array([middle + float(relative.min())]))[0])
    return start, start + float(relative.max() - relative.min()) / (2.0 * math.pi)


def _ray_turns(box: Aabb, inks: Sequence[CircularInk]) -> NDArray[np.float64]:
    covered = _box_turn_range(box)
    start, end = (0.0, 1.0) if covered is None else covered
    # At least three rays: one runs through the middle of a box narrower than a step, whose corner rays can
    # miss it by rounding (OV-3322).
    count = max(3, int(math.ceil((end - start) / _RAY_STEP_TURNS)) + 1)
    candidates = [np.linspace(start, end, count)]
    # Where each edge comes nearest the centre, and where each ink starts, ends, or turns.
    candidates.append(_turns_of(np.array([0.0, 0.5 * math.pi, math.pi, -0.5 * math.pi])))
    candidates.extend(ink.ray_turns() for ink in inks)
    turns = np.mod(np.concatenate(candidates), 1.0)
    if covered is None:
        return turns
    offset = np.mod(turns - start, 1.0)
    return turns[offset <= (end - start) + 1e-12]


def _ray_box(box: Aabb, turns: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Where each ray from the centre enters and leaves ``box`` (``inf``/``-inf`` when it misses)."""

    angles = position_angles_rad(turns)
    entries: list[NDArray[np.float64]] = []
    exits: list[NDArray[np.float64]] = []
    for direction, low, high in ((np.cos(angles), box.min_x, box.max_x), (np.sin(angles), box.min_y, box.max_y)):
        parallel = np.abs(direction) < 1e-12
        safe = np.where(parallel, 1.0, direction)
        near = np.minimum(low / safe, high / safe)
        far = np.maximum(low / safe, high / safe)
        holds = low <= 0.0 <= high
        entries.append(np.where(parallel, -np.inf if holds else np.inf, near))
        exits.append(np.where(parallel, np.inf if holds else -np.inf, far))
    entry = np.maximum(np.maximum(entries[0], entries[1]), 0.0)
    exit_ = np.minimum(exits[0], exits[1])
    missed = exit_ < entry
    return np.where(missed, np.inf, entry), np.where(missed, -np.inf, exit_)


def polygon_meets_ink(polygon: CircularInkPolygon, inks: Sequence[CircularInk]) -> bool:
    """Whether the convex ``polygon`` (a stroke, a turned label's letters) meets any of ``inks``: rays from the
    centre through the polygon, at most ``_RAY_STEP_TURNS`` apart and through each corner of the paint, each asked
    whether the polygon and the paint share a radius on it."""

    # Only paint that comes nearer the centre than the polygon's farthest corner can meet it.
    reach = max(math.hypot(x, y) for x, y in polygon.points)
    inks = [ink for ink in inks if ink.nearest_px <= reach]
    if not inks:
        return False
    if polygon.nearest_px == 0.0:
        low, high = 0.0, 1.0
    else:
        x, y = np.asarray(polygon.points, dtype=float).mean(axis=0)
        middle = float(_turns_of(np.array([math.atan2(y, x)]))[0])
        relative = np.mod(polygon.ray_turns() - middle + 0.5, 1.0) - 0.5
        low, high = middle + float(relative.min()), middle + float(relative.max())
    # The end rays meet the polygon only at its corners: rays strictly between them carry the comparison.
    turns = np.linspace(low, high, max(2, int(math.ceil((high - low) / _RAY_STEP_TURNS)) + 1) + 2)[1:-1]
    edges = np.mod(np.concatenate([ink.ray_turns() for ink in inks]) - low, 1.0) + low
    turns = np.mod(np.concatenate([turns, edges[edges <= high]]), 1.0)
    inner, outer = polygon.spans(turns)
    for ink in inks:
        ink_inner, ink_outer = ink.spans(turns)
        if bool(np.any(np.maximum(inner, ink_inner) <= np.minimum(outer, ink_outer))):
            return True
    return False


def stroke_meets_ink(start: tuple[float, float], end: tuple[float, float], half_width: float, ink: CircularInk) -> bool:
    """Whether a straight stroke from ``start`` to ``end`` (butt caps, ``half_width`` to each side) meets ``ink``
    (``polygon_meets_ink``)."""

    return polygon_meets_ink(CircularInkPolygon.segment(start, end, half_width), (ink,))


def stroke_radial_reach(start: tuple[float, float], end: tuple[float, float], half_width: float) -> tuple[float, float]:
    """The radii a straight stroke from ``start`` to ``end`` (``half_width`` to each side) stays between: every
    point of it is within ``half_width`` of the segment. A ring of paint outside them cannot meet the stroke
    (``stroke_meets_ink``), so a caller may skip that test."""

    farthest = max(math.hypot(*start), math.hypot(*end))
    return _segment_distance(start, end) - half_width, farthest + half_width


def ink_meeting_band(ink: CircularInk, start_turn: float, end_turn: float, band: RadialBand) -> RadialBand | None:
    """Where ``ink`` paints within ``band`` on the rays from ``start_turn`` to ``end_turn`` (display turns, clockwise;
    rays at most ``_RAY_STEP_TURNS`` apart and through each place the paint starts, ends or turns): from the nearest
    to the farthest radius it paints on the rays that meet the band, or ``None`` when none does."""

    # Paint that starts at or beyond the band's far edge meets it on no ray: it is not sampled.
    if ink.nearest_px >= float(band.outer_px) - LAYOUT_EPSILON:
        return None
    # Paint that ends at or within the band's near edge on every ray (a polygon reaches farthest at a corner) meets
    # it on none.
    if isinstance(ink, CircularInkPolygon) and ink.farthest_px <= float(band.inner_px) + LAYOUT_EPSILON:
        return None
    if isinstance(ink, CircularInkRing):
        edges = np.mod(ink.ray_turns() - start_turn, 1.0) + start_turn
        # A ring paints its whole band on every ray of its arc: where it meets the band, it meets it from end to end,
        # on a ray of the window whenever the window's ends or its own ends (the rays a meeting arc starts or ends
        # on) are among them.
        if not (ink.band.outer_px > float(band.inner_px) + LAYOUT_EPSILON):
            return None
        inner, _outer = ink.spans(np.mod(np.concatenate([[start_turn, end_turn], ink.ray_turns()[edges <= end_turn]]), 1.0))
        return RadialBand(float(ink.band.inner_px), float(ink.band.outer_px)) if bool(np.isfinite(inner).any()) else None
    _rays, inner, outer = ink_on_rays(ink, start_turn, end_turn)
    # Paint that only touches the band (the gap a lane room keeps, up to rounding) does not meet it.
    meets = (inner < float(band.outer_px) - LAYOUT_EPSILON) & (outer > float(band.inner_px) + LAYOUT_EPSILON)
    if not meets.any():
        return None
    return RadialBand(float(inner[meets].min()), float(outer[meets].max()))


def ink_on_rays(
    ink: CircularInk, start_turn: float, end_turn: float
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Where ``ink`` paints on the rays from ``start_turn`` to ``end_turn`` (display turns, clockwise, ``end_turn`` not
    wrapped; rays at most ``_RAY_STEP_TURNS`` apart and through each place the paint starts, ends or turns): each ray
    as its turn past ``start_turn``, and the nearest and the farthest radius the paint reaches on it (``inf`` and
    ``-inf`` where it paints nothing)."""

    edges = np.mod(ink.ray_turns() - start_turn, 1.0) + start_turn
    count = max(3, int(math.ceil((end_turn - start_turn) / _RAY_STEP_TURNS)) + 1)
    rays = np.concatenate([np.linspace(start_turn, end_turn, count), edges[edges <= end_turn]])
    inner, outer = ink.spans(np.mod(rays, 1.0))
    return rays - start_turn, inner, outer


def _turn_arc(ink: CircularInk) -> tuple[float, float] | None:
    """The arc of rays ``ink`` paints on, as its first display turn and its length in turns, or ``None`` when it may
    paint on every ray (a whole ring, a profile, a polygon around the centre)."""

    if isinstance(ink, CircularInkRing):
        length = ink.end_turn - ink.start_turn
        return None if length >= 1.0 else (ink.start_turn % 1.0, length)
    if isinstance(ink, CircularInkPolygon) and ink.nearest_px > 0.0:
        # A convex polygon clear of the centre spans less than half a turn, between its corners' rays.
        turns = ink.ray_turns()
        relative = np.mod(turns - turns[0] + 0.5, 1.0) - 0.5
        return float((turns[0] + relative.min()) % 1.0), float(relative.max() - relative.min())
    return None


class InkArcs:
    """``inks`` with the arc of rays each paints on, to pick, without sampling them, those the rays of a window of
    turns may meet (``ink_meeting_band`` then says where)."""

    def __init__(self, inks: Sequence[CircularInk]) -> None:
        self.inks = tuple(inks)
        arcs = [_turn_arc(ink) for ink in self.inks]
        self._starts = np.array([0.0 if arc is None else arc[0] for arc in arcs], dtype=float)
        self._lengths = np.array([1.0 if arc is None else arc[1] for arc in arcs], dtype=float)

    def near(self, start_turn: float, end_turn: float) -> list[int]:
        """The indices of the inks whose arc shares a ray with the turns from ``start_turn`` to ``end_turn``."""

        shared = (np.mod(self._starts - start_turn, 1.0) <= end_turn - start_turn) | (
            np.mod(start_turn - self._starts, 1.0) <= self._lengths
        )
        return [int(index) for index in np.flatnonzero(shared)]


def box_meets_ink(box: Aabb, inks: Sequence[CircularInk], *, threshold_px: float) -> bool:
    """Whether ``box`` (centred on the circle) reaches more than ``threshold_px`` into any of ``inks``."""

    inner = Aabb(
        box.min_x + threshold_px, box.min_y + threshold_px, box.max_x - threshold_px, box.max_y - threshold_px
    ) if box.max_x - box.min_x > 2 * threshold_px and box.max_y - box.min_y > 2 * threshold_px else None
    if inner is None:
        return False
    # Only paint that comes nearer the centre than the box's farthest corner can meet it.
    reach = max(math.hypot(x, y) for x in (inner.min_x, inner.max_x) for y in (inner.min_y, inner.max_y))
    inks = [ink for ink in inks if ink.nearest_px <= reach]
    if not inks:
        return False
    turns = _ray_turns(inner, inks)
    entry, exit_ = _ray_box(inner, turns)
    for ink in inks:
        ink_inner, ink_outer = ink.spans(turns)
        if bool(np.any((exit_ >= ink_inner) & (entry <= ink_outer) & (ink_inner <= ink_outer))):
            return True
    return False


__all__ = [
    "CircularInk",
    "CircularInkPolygon",
    "CircularInkProfile",
    "CircularInkRing",
    "CircularTextInk",
    "InkArcs",
    "box_meets_ink",
    "ink_meeting_band",
    "ink_on_rays",
    "paint_shows",
    "polygon_meets_ink",
    "stroke_meets_ink",
    "stroke_pad_px",
    "stroke_radial_reach",
]
