"""Exact checks of a drawn figure (``tests.utils.svg_figure``): no text on another text, no text on visible paint
that is not its own, and nothing outside the frame.

Exact means geometry, not sampling. Two texts overlap when two of their convex ink parts do (``overlap_depth``). A
text lies on paint when the set of points inside one of its ink parts that the paint covers, is not clipped away
from, and no opaque shape drawn between the paint and the text hides, has an area: the parts' window clips every
outline involved (Sutherland-Hodgman keeps each outline's winding number inside the window), and a sweep over the
x-slabs between all vertices and crossings counts each outline's winding number in every trapezoid of the
arrangement, so a fill rule, a clip and an occluder are read point for point, never by a sample. A stroke is its
segments widened by half its width each side, with the joins (miter within the miter limit, else bevel; round) and
caps (butt, square, round) the paint names. Round caps and joins are flattened like the reader's arcs (0.25 px).

One epsilon, ``EPSILON`` (1e-6 px), separates float noise from a real overlap: a depth, slab width or trapezoid
height at or below it is noise. There is no other tolerance and no list of accepted hits. What the checker cannot
check exactly (a clipped text) raises ``ValueError``, so a figure is never called clean unchecked.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Literal

import numpy as np

from tests.utils.svg_figure import (
    _PAINT_TOLERANCE,
    Area,
    DrawnFigure,
    DrawnPaint,
    DrawnText,
    PaintKind,
    Point,
    TextKind,
    _ellipse_points,
    overlap_depth,
)

# Lengths at or below this, in canvas px, are float noise.
EPSILON = 1e-6

# A text's own paint: a paint of one of these kinds whose key (marker value) is the text's key. Anything else is
# not its own, tick marks included (a number on its tick line is a defect).
OWN_PAINT: frozenset[tuple[TextKind, PaintKind]] = frozenset(
    {
        # A feature label's leader or underline, and its box or underline casing (gbdraw/render/drawers/
        # label_backing.py: UnderlineCasing.element, bind_label_part).
        ("feature-label", "leader"),
        ("feature-label", "label-backing"),
        # A label drawn inside its own feature (gbdraw/labels/linear.py:997 is_embedded; Circular embedded labels
        # on their feature's arc). gbdraw writes no marker that tells an embedded label from an external one.
        ("feature-label", "feature"),
        # A region label's backing in front of the leaders (label_backing.py: region_label_front), and the band or
        # highlight a region label may sit inside (gbdraw/render/drawers/linear/annotations.py:237 _label_boxes,
        # LP-D75).
        ("region-label", "label-backing"),
        ("region-label", "region-mark"),
    }
)

# Paint every text may lie on: a highlight tints a region of the figure as a surface, behind the features
# (gbdraw/annotations/planning.py:35 _highlight_overlay_slot, layer "underlay") or, for a sequence search's, in
# front of them; the Gallery chloroplast map draws its region labels on its region tints on purpose. A highlight
# still hides, where it is opaque, the paint drawn before it.
SURFACE_PAINT: frozenset[PaintKind] = frozenset({"region-highlight"})

Invariant = Literal["text-text", "text-paint", "frame"]


@dataclass(frozen=True)
class Violation:
    """One broken invariant."""

    invariant: Invariant
    # The text (or, for a paint outside the frame, the paint) checked.
    subject: DrawnText | DrawnPaint
    # The other text or the paint it lies on; None for the frame.
    other: DrawnText | DrawnPaint | None
    # How far in, px: the two texts' overlap depth; the largest distance from a covered point of the text part to
    # the part's edge; the largest distance outside the frame.
    depth_px: float
    # A canvas point inside the violation (for a crop image).
    where: Point


def is_own_paint(text: DrawnText, paint: DrawnPaint) -> bool:
    """``paint`` belongs to ``text`` by the markers gbdraw writes (``OWN_PAINT``)."""

    return (text.kind, paint.kind) in OWN_PAINT and text.key == paint.key


# ---- polygons ---------------------------------------------------------------------------------------------------

Box = tuple[float, float, float, float]  # min x, min y, max x, max y


def _box(points: Sequence[Point]) -> Box:
    xs, ys = [x for x, _ in points], [y for _, y in points]
    return (min(xs), min(ys), max(xs), max(ys))


def _apart(a: Box, b: Box) -> bool:
    return a[2] < b[0] or b[2] < a[0] or a[3] < b[1] or b[3] < a[1]


def _signed_area(polygon: Sequence[Point]) -> float:
    return 0.5 * sum(x1 * y2 - x2 * y1 for (x1, y1), (x2, y2) in zip(polygon, [*polygon[1:], polygon[0]]))


def _positive(polygon: Sequence[Point]) -> list[Point]:
    """``polygon`` turned so its signed area is positive (its inside on the left of each edge)."""

    return list(polygon) if _signed_area(polygon) >= 0.0 else list(polygon)[::-1]


def _loop(outline: Sequence[Point]) -> list[Point]:
    """An outline as a closed loop without its repeated last point."""

    return list(outline[:-1]) if len(outline) > 1 and outline[0] == outline[-1] else list(outline)


def _cross(o: Point, a: Point, b: Point) -> float:
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def _clip(loop: Sequence[Point], window: Sequence[Point]) -> list[Point]:
    """Sutherland-Hodgman: the closed ``loop`` clipped by the convex ``window`` (positive). Every point strictly
    inside the window keeps its winding number: what is cut away is replaced by runs along the window's edges."""

    output = list(loop)
    for a, b in zip(window, [*window[1:], window[0]]):
        if not output:
            break
        points, output = output, []
        for p, q in zip(points, [*points[1:], points[0]]):
            p_in, q_in = _cross(a, b, p) >= 0.0, _cross(a, b, q) >= 0.0
            if p_in:
                output.append(p)
            if p_in != q_in:
                dp, dq = _cross(a, b, p), _cross(a, b, q)
                share = dp / (dp - dq)
                output.append((p[0] + share * (q[0] - p[0]), p[1] + share * (q[1] - p[1])))
    return output


def _distance_to_segment(p: Point, a: Point, b: Point) -> float:
    dx, dy = b[0] - a[0], b[1] - a[1]
    length = dx * dx + dy * dy
    share = 0.0 if length == 0.0 else min(1.0, max(0.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / length))
    return math.hypot(p[0] - a[0] - share * dx, p[1] - a[1] - share * dy)


def _outside(p: Point, polygon: Sequence[Point]) -> float:
    """How far ``p`` lies outside the convex positive ``polygon`` (0 inside or on it)."""

    edges = list(zip(polygon, [*polygon[1:], polygon[0]]))
    if all(_cross(a, b, p) >= 0.0 for a, b in edges):
        return 0.0
    return min(_distance_to_segment(p, a, b) for a, b in edges)


def _deepest(piece: Sequence[Point], window: Sequence[Point]) -> tuple[float, Point]:
    """The point of the convex ``piece`` (inside the convex ``window``, both positive) farthest from the window's
    edges, and that distance: the linear programme max t, d_i(x) >= t (window edges), m_k(x) >= 0 (piece edges),
    solved at the vertices of its constraints."""

    rows: list[tuple[float, float, float, float]] = []  # a x + b y + c t >= e
    for polygon, with_t in ((window, -1.0), (piece, 0.0)):
        for (x1, y1), (x2, y2) in zip(polygon, [*polygon[1:], polygon[0]]):
            length = math.hypot(x2 - x1, y2 - y1)
            if length > 0.0:
                nx, ny = -(y2 - y1) / length, (x2 - x1) / length
                rows.append((nx, ny, with_t, nx * x1 + ny * y1))
    best: tuple[float, Point] = (-math.inf, piece[0])
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            for k in range(j + 1, len(rows)):
                (a1, b1, c1, e1), (a2, b2, c2, e2), (a3, b3, c3, e3) = rows[i], rows[j], rows[k]
                det = a1 * (b2 * c3 - b3 * c2) - b1 * (a2 * c3 - a3 * c2) + c1 * (a2 * b3 - a3 * b2)
                if abs(det) < 1e-12:
                    continue
                # Cramer's rule.
                x = (e1 * (b2 * c3 - b3 * c2) - b1 * (e2 * c3 - e3 * c2) + c1 * (e2 * b3 - e3 * b2)) / det
                y = (a1 * (e2 * c3 - e3 * c2) - e1 * (a2 * c3 - a3 * c2) + c1 * (a2 * e3 - a3 * e2)) / det
                t = (a1 * (b2 * e3 - b3 * e2) - b1 * (a2 * e3 - a3 * e2) + e1 * (a2 * b3 - a3 * b2)) / det
                if t > best[0] and all(a * x + b * y + c * t >= e - 1e-9 for a, b, c, e in rows):
                    best = (t, (x, y))
    return best


# ---- covered pieces ---------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class _Cover:
    """What a paint covers: any of ``union`` (indices of areas), inside one area of every group in ``clips``."""

    union: tuple[int, ...]
    clips: tuple[tuple[int, ...], ...]

    def covers(self, inside: Sequence[bool]) -> bool:
        return any(inside[i] for i in self.union) and all(any(inside[i] for i in group) for group in self.clips)


def _pieces(
    window: Sequence[Point], areas: Sequence[Area], wanted: Callable[[Sequence[bool]], bool]
) -> list[list[Point]]:
    """The trapezoids of the convex positive ``window`` where ``wanted`` (given, per area, whether the point is
    inside it by the area's rule) holds; each is wider and taller than ``EPSILON``. ``wanted`` must be false
    where no area holds the point."""

    window_box = _box(window)
    # (left x, left y, right x, right y, area, winding step); vertical edges never span a slab's inside.
    edges: list[tuple[float, float, float, float, int, int]] = []
    for index, area in enumerate(areas):
        for outline in area.outlines:
            if _apart(_box(outline), window_box):
                continue  # a loop whose box misses the window cannot wind around a point of it
            loop = _clip(_loop(outline), window)
            for (x1, y1), (x2, y2) in zip(loop, [*loop[1:], loop[0]] if loop else []):
                if x1 < x2:
                    edges.append((x1, y1, x2, y2, index, 1))
                elif x2 < x1:
                    edges.append((x2, y2, x1, y1, index, -1))
    if not edges:
        return []
    xs = {x for x, _ in window} | {edge[0] for edge in edges} | {edge[2] for edge in edges}
    ordered = sorted(edges)
    for i, (ax1, ay1, ax2, ay2, _, _) in enumerate(ordered):
        for bx1, by1, bx2, by2, _, _ in ordered[i + 1:]:
            if bx1 >= ax2:
                break
            # Where the two segments cross, if they do inside both.
            rx, ry, sx, sy = ax2 - ax1, ay2 - ay1, bx2 - bx1, by2 - by1
            denominator = rx * sy - ry * sx
            if denominator == 0.0:
                continue
            t = ((bx1 - ax1) * sy - (by1 - ay1) * sx) / denominator
            u = ((bx1 - ax1) * ry - (by1 - ay1) * rx) / denominator
            if 0.0 < t < 1.0 and 0.0 < u < 1.0:
                xs.add(ax1 + t * rx)
    stops = sorted(xs)
    rules = [area.rule for area in areas]
    pieces: list[list[Point]] = []
    for xa, xb in zip(stops, stops[1:]):
        if xb - xa <= EPSILON:
            continue
        xm = 0.5 * (xa + xb)
        crossing = []
        for x1, y1, x2, y2, index, step in ordered:
            if x1 > xa:
                break
            if x2 >= xb:
                slope = (y2 - y1) / (x2 - x1)
                crossing.append((y1 + slope * (xm - x1), y1 + slope * (xa - x1), y1 + slope * (xb - x1), index, step))
        crossing.sort()
        winding = [0] * len(areas)
        for below, above in zip(crossing, crossing[1:]):
            winding[below[3]] += below[4]
            if above[0] - below[0] <= EPSILON:
                continue
            inside = [w != 0 if rule == "nonzero" else w % 2 == 1 for w, rule in zip(winding, rules)]
            if wanted(inside):
                pieces.append([(xa, below[1]), (xb, below[2]), (xb, above[2]), (xa, above[1])])
    return pieces


# ---- paint as areas ---------------------------------------------------------------------------------------------


def _disk(centre: Point, radius: float, start: float = 0.0, sweep: float = 2 * math.pi) -> list[Point]:
    return _ellipse_points(centre[0], centre[1], radius, radius, 0.0, start, sweep, _PAINT_TOLERANCE)


def _stroke_pieces(paint: DrawnPaint) -> tuple[tuple[Point, ...], ...]:
    """The stroke of ``paint`` as positive convex pieces (closed) whose union it is: each segment widened by half
    the width each side, the joins on the outer side of each turn, and the caps of open subpaths."""

    half = paint.stroke_px / 2.0
    pieces: list[list[Point]] = []
    for outline, closed in zip(paint.outlines, paint.closed):
        points = [p for i, p in enumerate(_loop(outline) if closed else outline) if i == 0 or p != outline[i - 1]]
        if closed and len(points) > 1 and points[0] == points[-1]:
            points.pop()
        if len(points) == 1:  # a zero-length subpath: a dot for round and square caps
            if paint.linecap == "round":
                pieces.append(_disk(points[0], half))
            elif paint.linecap == "square":
                (x, y) = points[0]
                pieces.append([(x - half, y - half), (x + half, y - half), (x + half, y + half), (x - half, y + half)])
            continue
        segments = list(zip(points, points[1:] + points[:1] if closed else points[1:]))
        directions = []
        for (x1, y1), (x2, y2) in segments:
            length = math.hypot(x2 - x1, y2 - y1)
            directions.append(((x2 - x1) / length, (y2 - y1) / length))
        for ((x1, y1), (x2, y2)), (dx, dy) in zip(segments, directions):
            nx, ny = -dy * half, dx * half
            pieces.append([(x1 + nx, y1 + ny), (x2 + nx, y2 + ny), (x2 - nx, y2 - ny), (x1 - nx, y1 - ny)])
        turns = range(len(segments)) if closed else range(1, len(segments))
        for index in turns:
            vertex = segments[index][0]
            pieces.extend(_join(paint, vertex, directions[index - 1], directions[index], half))
        if not closed:
            for end, (dx, dy) in ((points[0], (-directions[0][0], -directions[0][1])), (points[-1], directions[-1])):
                if paint.linecap == "round":
                    pieces.append(_disk(end, half))
                elif paint.linecap == "square":
                    nx, ny = -dy * half, dx * half
                    ex, ey = end[0] + dx * half, end[1] + dy * half
                    pieces.append([(end[0] + nx, end[1] + ny), (ex + nx, ey + ny), (ex - nx, ey - ny),
                                   (end[0] - nx, end[1] - ny)])
    closed_pieces = []
    for piece in pieces:
        if abs(_signed_area(piece)) > 0.0:
            positive = _positive(piece)
            closed_pieces.append((*positive, positive[0]))
    return tuple(closed_pieces)


def _join(paint: DrawnPaint, vertex: Point, d1: Point, d2: Point, half: float) -> list[list[Point]]:
    """The join at ``vertex`` from direction ``d1`` to ``d2``: the area on the outer side of the turn that the two
    widened segments leave out."""

    cross = d1[0] * d2[1] - d1[1] * d2[0]
    dot = d1[0] * d2[0] + d1[1] * d2[1]
    if cross == 0.0 and dot > 0.0:
        return []  # straight on
    side = -1.0 if cross > 0.0 else 1.0  # the outer side: against the turn
    n1 = (-d1[1] * side, d1[0] * side)
    n2 = (-d2[1] * side, d2[0] * side)
    p1 = (vertex[0] + n1[0] * half, vertex[1] + n1[1] * half)
    p2 = (vertex[0] + n2[0] * half, vertex[1] + n2[1] * half)
    if paint.linejoin == "round":
        start = math.atan2(n1[1], n1[0])
        sweep = math.atan2(n1[0] * n2[1] - n1[1] * n2[0], n1[0] * n2[0] + n1[1] * n2[1])
        if cross == 0.0:
            sweep = math.pi  # a reversal: the half disk ahead
            ahead = (vertex[0] + d1[0], vertex[1] + d1[1])
            if _cross(vertex, p1, ahead) * math.copysign(1.0, sweep) < 0.0:
                sweep = -math.pi
        return [[vertex, p1, *_disk(vertex, half, start, sweep)]]
    # The miter tip, and the ratio of the miter length to the stroke width: 1 / sin(half the angle between them).
    cosine = n1[0] * n2[0] + n1[1] * n2[1]
    if paint.linejoin == "miter" and cosine > -1.0 and math.sqrt(2.0 / (1.0 + cosine)) <= paint.miterlimit:
        tip = (vertex[0] + half * (n1[0] + n2[0]) / (1.0 + cosine), vertex[1] + half * (n1[1] + n2[1]) / (1.0 + cosine))
        return [[vertex, p1, tip, p2]]
    return [[vertex, p1, p2]]


def _reach(paint: DrawnPaint) -> float:
    """How far a paint's stroke reaches past its outlines, at most."""

    if paint.stroke_px <= 0.0:
        return 0.0
    factor = max(1.0, paint.miterlimit if paint.linejoin == "miter" else 1.0,
                 math.sqrt(2.0) if paint.linecap == "square" else 1.0)
    return paint.stroke_px / 2.0 * factor


class _PaintAreas:
    """Each paint's areas (fill, stroke, clips), built once, and its box with the stroke's reach."""

    def __init__(self, paints: Sequence[DrawnPaint]) -> None:
        self.paints = paints
        self.cache: dict[int, tuple[Area | None, Area | None]] = {}
        boxes = []
        for paint in paints:
            x0, y0, x1, y1 = _box([point for outline in paint.outlines for point in outline])
            reach = _reach(paint)
            boxes.append((x0 - reach, y0 - reach, x1 + reach, y1 + reach))
        self.boxes = np.array(boxes, dtype=float).reshape(-1, 4)
        self.orders = np.array([paint.order for paint in paints], dtype=int)

    def near(self, box: Box) -> np.ndarray:
        """Indices of the paints whose box meets ``box``."""

        b = self.boxes
        return np.flatnonzero((b[:, 0] <= box[2]) & (box[0] <= b[:, 2]) & (b[:, 1] <= box[3]) & (box[1] <= b[:, 3]))

    def fill_and_stroke(self, index: int) -> tuple[Area | None, Area | None]:
        if index not in self.cache:
            paint = self.paints[index]
            fill = Area(tuple((*_loop(o), _loop(o)[0]) for o in paint.outlines), paint.fill_rule) if paint.filled else None
            stroke = Area(_stroke_pieces(paint), "nonzero") if paint.stroke_px > 0.0 else None
            self.cache[index] = (fill, stroke)
        return self.cache[index]

    def add(self, index: int, areas: list[Area], *, opaque_only: bool) -> _Cover | None:
        """Append paint ``index``'s areas to ``areas`` and say what it covers (with ``opaque_only``, only its opaque
        fill and stroke: what hides the paint drawn under it); None when it covers nothing."""

        paint = self.paints[index]
        fill, stroke = self.fill_and_stroke(index)
        if opaque_only:
            fill = fill if paint.fill_opacity >= 1.0 and not paint.fill_server else None
            stroke = stroke if paint.stroke_opacity >= 1.0 else None
        union = []
        for area in (fill, stroke):
            if area is not None and area.outlines:
                union.append(len(areas))
                areas.append(area)
        if not union:
            return None
        clips = []
        for clip in paint.clip:
            clips.append(tuple(range(len(areas), len(areas) + len(clip))))
            areas.extend(clip)
        return _Cover(tuple(union), tuple(clips))


# ---- the checks -------------------------------------------------------------------------------------------------


def _text_box(text: DrawnText) -> Box:
    return _box([point for part in text.parts for point in part])


def _require_unclipped(text: DrawnText) -> None:
    if text.clip:
        raise ValueError(f"cannot check a clipped text exactly: {text.kind} {text.identity!r}")


def _text_text(texts: Sequence[DrawnText], selected: Sequence[int]) -> list[Violation]:
    boxes = np.array([_text_box(text) for text in texts], dtype=float).reshape(-1, 4)
    chosen = set(selected)
    violations = []
    for i in selected:
        box = boxes[i]
        near = np.flatnonzero(
            (boxes[:, 0] <= box[2]) & (box[0] <= boxes[:, 2]) & (boxes[:, 1] <= box[3]) & (box[1] <= boxes[:, 3])
        )
        for j in near:
            if j == i or (j in chosen and j < i):
                continue  # itself, or a pair already checked from the other side
            text, other = texts[i], texts[int(j)]
            depth, where = 0.0, (0.0, 0.0)
            for p in text.parts:
                for q in other.parts:
                    d = overlap_depth(p, q)
                    if d > depth:
                        common = _clip(_positive(p), _positive(q))
                        depth, where = d, (sum(x for x, _ in common) / len(common), sum(y for _, y in common) / len(common))
            if depth > EPSILON:
                _require_unclipped(text)
                _require_unclipped(other)
                violations.append(Violation("text-text", text, other, depth, where))
    return violations


def _text_paint(text: DrawnText, areas_of: _PaintAreas) -> list[Violation]:
    violations = []
    near = areas_of.near(_text_box(text))
    for index in near:
        paint = areas_of.paints[int(index)]
        if paint.kind in SURFACE_PAINT or is_own_paint(text, paint):
            continue
        depth, where = 0.0, (0.0, 0.0)
        for part in text.parts:
            window = _positive(part)
            box = _box(window)
            if _apart(tuple(areas_of.boxes[index]), box):
                continue
            areas: list[Area] = []
            cover = areas_of.add(int(index), areas, opaque_only=False)
            if cover is None:
                continue
            hiders: list[_Cover] = []
            if paint.order < text.order:  # an opaque shape drawn between them hides the paint under it
                for other in areas_of.near(box):
                    if paint.order < areas_of.orders[other] < text.order:
                        hider = areas_of.add(int(other), areas, opaque_only=True)
                        if hider is not None:
                            hiders.append(hider)
            pieces = _pieces(
                window, areas, lambda inside: cover.covers(inside) and not any(h.covers(inside) for h in hiders)
            )
            for piece in pieces:
                d, point = _deepest(piece, window)
                if d > depth:
                    depth, where = d, point
        if depth > EPSILON:
            _require_unclipped(text)
            violations.append(Violation("text-paint", text, paint, depth, where))
    return violations


def _frame_of_text(text: DrawnText, frame: Sequence[Point]) -> list[Violation]:
    depth, where = max((_outside(p, frame), p) for part in text.parts for p in part)
    if depth > EPSILON:
        _require_unclipped(text)
        return [Violation("frame", text, None, depth, where)]
    return []


def _frame_of_paint(index: int, areas_of: _PaintAreas, frame: Sequence[Point]) -> list[Violation]:
    x0, y0, x1, y1 = (float(v) for v in areas_of.boxes[index])
    reach = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    if all(_outside(p, frame) == 0.0 for p in reach):
        return []
    depth, where = 0.0, (0.0, 0.0)
    for a, b in zip(frame, [*frame[1:], frame[0]]):
        window = _clip(reach, _beyond(a, b, reach))
        if len(window) < 3 or abs(_signed_area(window)) <= 0.0:
            continue
        areas: list[Area] = []
        cover = areas_of.add(index, areas, opaque_only=False)
        if cover is None:
            return []
        for piece in _pieces(_positive(window), areas, cover.covers):
            for p in piece:
                d = _outside(p, frame)
                if d > depth:
                    depth, where = d, p
    if depth > EPSILON:
        return [Violation("frame", areas_of.paints[index], None, depth, where)]
    return []


def _beyond(a: Point, b: Point, box: Sequence[Point]) -> list[Point]:
    """A convex positive window holding the half-plane right of the frame edge ``a``-``b`` (outside the positive
    frame) wherever it meets ``box``."""

    span = sum(abs(x) + abs(y) for x, y in box) + abs(a[0]) + abs(a[1]) + abs(b[0]) + abs(b[1]) + 1.0
    length = math.hypot(b[0] - a[0], b[1] - a[1])
    ux, uy = (b[0] - a[0]) / length, (b[1] - a[1]) / length
    nx, ny = uy, -ux  # to the right of a -> b: outside
    far_a = (a[0] - ux * span, a[1] - uy * span)
    far_b = (b[0] + ux * span, b[1] + uy * span)
    return _positive([far_a, far_b, (far_b[0] + nx * span, far_b[1] + ny * span),
                      (far_a[0] + nx * span, far_a[1] + ny * span)])


def figure_violations(
    figure: DrawnFigure,
    *,
    texts: Callable[[DrawnText], bool],
    paints: Callable[[DrawnPaint], bool] = lambda paint: False,
) -> tuple[Violation, ...]:
    """Every violation of the texts ``texts`` selects (against every other text and every paint of the figure, and
    the frame) and of the paints ``paints`` selects (the frame), in drawing order of the subject."""

    frame = _positive(figure.frame)
    areas_of = _PaintAreas(figure.paints)
    selected = [i for i, text in enumerate(figure.texts) if texts(text)]
    violations = _text_text(figure.texts, selected)
    for i in selected:
        violations.extend(_text_paint(figure.texts[i], areas_of))
        violations.extend(_frame_of_text(figure.texts[i], frame))
    for index, paint in enumerate(figure.paints):
        if paints(paint):
            violations.extend(_frame_of_paint(index, areas_of, frame))
    return tuple(sorted(violations, key=lambda v: (v.subject.order, v.invariant)))


__all__ = ["EPSILON", "OWN_PAINT", "SURFACE_PAINT", "Invariant", "Violation", "figure_violations", "is_own_paint"]
