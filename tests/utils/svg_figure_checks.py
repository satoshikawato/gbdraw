"""Exact checks of a drawn figure (``tests.utils.svg_figure``): no text on another text, no text on visible paint
that is not its own, and nothing outside the frame.

Exact means geometry, not sampling. Two texts overlap when two of their convex ink parts do (``overlap_depth``). A
text lies on paint when the set of points inside one of its ink parts that the paint covers, is not clipped away
from, and no opaque shape drawn between the paint and the text hides, has an area: the parts' window clips every
outline involved (Sutherland-Hodgman keeps each outline's winding number inside the window), and a sweep over the
x-slabs between all vertices and crossings counts each outline's winding number in every trapezoid of the
arrangement, so a fill rule, a clip and an occluder are read point for point, never by a sample. A stroke is its
segments widened by half its width each side (an arc narrower than its stroke sweeps through its centre and
paints a sector on each side of it), with the joins (miter within the miter limit, else bevel; round) and
caps (butt, square, round) the paint names. A curve (the reader's sampled arcs and Bezier curves, a stroke's round
caps and joins) is not taken for its samples: each chord's band, which holds the drawn curve, counts once as covered
and once as not, a hit is called only when it holds both ways, and circular arcs are sampled closer until it does
("curves" below).

A text's ink is the reader's: one box for a straight text; for a text on a path, the hull of each pair of
neighbouring glyphs (``text_ink``), so a line through the space between two words counts on a curved text as on a
straight one (whose box spans the space). A leader drawn under a label's own backing (``is_own_backing``) is hidden
there at any opacity of the backing: the Contract draws region labels (CIR-RGN-FRONT), boxed Linear feature labels
(LIN-BOX-080) and backed tick numbers (OV-3301) in front of the leaders on a translucent white backing. Only leaders:
any other paint under a translucent backing is still seen. A tick number's backing carries no marker yet, so it reads
as a tick mark and the rule does not reach it.

One epsilon, ``EPSILON`` (1e-6 px), separates float noise from a real overlap. A depth at or below it is noise. Thin
ink may be noise too: two edges that are one edge computed two ways leave a sliver between them, however deep inside
a text, and two such slivers meet at a corner computed two ways. Ink is thick at a point when the vertical line
through it runs on in the ink for more than EPSILON (the point is in the ink's tall part) and the horizontal line
through it runs on in the tall part for more than EPSILON; all other ink is thin. Ink thinner than EPSILON across y
has no tall part, and a tall part thinner than EPSILON across x has no thick point: so a sliver is thin along its
length, and an L of two slivers is thin at its corner too (the corner's long horizontal run lies in the arm that is
not tall). Ink that holds a square of side above EPSILON is thick there, and whether a point is thick depends on the
ink alone, not on how the sweep cuts it, never on an area, so not on where the figure lies on the canvas. Thin ink
counts where it could clear a check and never where it would make a hit: a check clears only when every covered
point, thin or thick, is at most EPSILON deep; it is a hit only when thick ink reaches deeper than EPSILON; and when
only thin ink does, it raises (below). No overlap deeper than EPSILON is called clear, and no sliver is called a hit.
A hit's depth is its thick ink's (a wedge of angle 2a that points along x or y is short by the last
EPSILON / (2 tan a) px of its point). There is no other tolerance and no list of accepted hits.

What the checker cannot check exactly raises ``ValueError``, so a figure is never called clean unchecked:
- a clipped text with a hit (whether its clip hides the hit is not checked);
- a text on a paint, or a paint past the frame, that only thin ink, or a curve's bands after the last closer
  sampling, leaves open;
- a stroked Bezier curve or elliptical arc whose box, grown by its stroke's reach, meets a checked text part's box
  (as the paint checked or one that may hide it) or, for a paint checked against the frame, reaches past it: the
  exact stroke of such a curve is bounded by offset curves this checker does not build, however far the curve lies.
"""

from __future__ import annotations

import itertools
import math
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from typing import Literal

import numpy as np

from tests.utils.svg_figure import (
    _PAINT_TOLERANCE,
    Area,
    CircleArc,
    ConvexPolygon,
    Curve,
    DrawnFigure,
    DrawnPaint,
    DrawnText,
    PaintKind,
    Point,
    TextKind,
    _arc_steps,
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
        # A region label's backing in front of the leaders (label_backing.py: region_label_front).
        ("region-label", "label-backing"),
    }
)

Mode = Literal["circular", "linear"]

# Paint every text may lie on: a highlight tints a region of the figure as a surface, behind the features
# (gbdraw/annotations/planning.py:35 _highlight_overlay_slot, layer "underlay") or, for a sequence search's, in
# front of them; the Gallery chloroplast map draws its region labels on its region tints on purpose. A highlight
# still hides, where it is opaque, the paint drawn before it.
SURFACE_PAINT: frozenset[PaintKind] = frozenset({"region-highlight"})

Invariant = Literal["text-text", "text-paint", "frame", "mark-gap"]


@dataclass(frozen=True)
class Violation:
    """One broken invariant."""

    invariant: Invariant
    # The text (or, for a paint outside the frame, the paint) checked.
    subject: DrawnText | DrawnPaint
    # The other text or the paint it lies on, the neighbouring mark; None for the frame.
    other: DrawnText | DrawnPaint | None
    # How far in, px: the two texts' overlap depth; the largest distance from a covered point of the text part to
    # the part's edge; the largest distance outside the frame; how much the gap between two neighbouring marks falls
    # short of one mark width.
    depth_px: float
    # A canvas point inside the violation (for a crop image).
    where: Point


def is_own_paint(text: DrawnText, paint: DrawnPaint) -> bool:
    """``paint`` belongs to ``text`` by the markers gbdraw writes (``OWN_PAINT``), fill and stroke. The solid band a
    Linear region label may sit inside is its own only by its fill (``is_own_band``)."""

    return text.key == paint.key and (text.kind, paint.kind) in OWN_PAINT


def is_own_band(text: DrawnText, paint: DrawnPaint, mode: Mode) -> bool:
    """``paint`` is part of a solid-filled band that a Linear drawing places its region label inside on purpose
    (gbdraw/render/drawers/linear/annotations.py ``_label_boxes``, LP-D75; a highlight is a surface anyway). Its fill
    is the label's own; its border never is: gbdraw draws the border of a part not capped at both ends as a separate
    path, and the same border drawn as the band's own stroke is the same ink, so it gets the same answer (a hit where
    it crosses the label). A hatched band (a paint server) or a band's outline without fill is not the label's own;
    nor is any mark in Circular, which draws a region label off its mark, nor a line or a bracket in either mode."""

    return (
        mode == "linear" and text.kind == "region-label" and paint.kind == "region-band" and text.key == paint.key
        and paint.filled and not paint.fill_server
    )


def is_own_backing(text: DrawnText, paint: DrawnPaint) -> bool:
    """``paint`` is the backing ``text`` is drawn on (a box, a casing or a region label's backing): a leader drawn
    before it is hidden where it covers it, whatever its opacity."""

    return paint.kind == "label-backing" and (text.kind, paint.kind) in OWN_PAINT and text.key == paint.key


# ---- polygons ---------------------------------------------------------------------------------------------------

Box = tuple[float, float, float, float]  # min x, min y, max x, max y


def _box(points: Sequence[Point]) -> Box:
    xs, ys = [x for x, _ in points], [y for _, y in points]
    return (min(xs), min(ys), max(xs), max(ys))


def _apart(a: Box, b: Box) -> bool:
    return a[2] < b[0] or b[2] < a[0] or a[3] < b[1] or b[3] < a[1]


def _signed_area(polygon: Sequence[Point]) -> float:
    """The shoelace area, taken about the first vertex: about the origin, far from it, the products of two
    coordinates carry a float error larger than a small polygon's area, and the sign could flip."""

    ox, oy = polygon[0]
    return 0.5 * sum((x1 - ox) * (y2 - oy) - (x2 - ox) * (y1 - oy)
                     for (x1, y1), (x2, y2) in zip(polygon, [*polygon[1:], polygon[0]]))


def _positive(polygon: Sequence[Point]) -> list[Point]:
    """``polygon`` turned so its signed area is positive (its inside on the left of each edge)."""

    return list(polygon) if _signed_area(polygon) >= 0.0 else list(polygon)[::-1]


def _hull(points: Sequence[Point]) -> tuple[Point, ...]:
    """The convex hull of ``points``, positive (Andrew's monotone chain)."""

    ordered = sorted(set(points))
    if len(ordered) < 3:
        return tuple(ordered)
    lower: list[Point] = []
    upper: list[Point] = []
    for chain, sequence in ((lower, ordered), (upper, ordered[::-1])):
        for p in sequence:
            while len(chain) >= 2 and _cross(chain[-2], chain[-1], p) <= 0.0:
                chain.pop()
            chain.append(p)
    return tuple(lower[:-1] + upper[:-1])


def text_ink(text: DrawnText) -> tuple[ConvexPolygon, ...]:
    """The convex parts of ``text``'s ink: its parts for a straight text or a single glyph; for a text on a path,
    the hull of each pair of neighbouring glyphs, which spans the gap between them as a straight text's box does."""

    if not text.on_path or len(text.parts) < 2:
        return text.parts
    return tuple(_hull([*first, *second]) for first, second in zip(text.parts, text.parts[1:]))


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


def _triples(count: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Every ``i < j < k`` below ``count``, in ``itertools.combinations`` order, as three index arrays."""

    if count not in _TRIPLES:
        i, j, k = zip(*itertools.combinations(range(count), 3)) if count >= 3 else ((), (), ())
        _TRIPLES[count] = (np.array(i, dtype=np.intp), np.array(j, dtype=np.intp), np.array(k, dtype=np.intp))
    return _TRIPLES[count]


_TRIPLES: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}


def _deepest(piece: Sequence[Point], window: Sequence[Point]) -> tuple[float, Point]:
    """The point of the convex ``piece`` (inside the convex ``window``, both positive) farthest from the window's
    edges, and that distance: the linear programme max t, d_i(x) >= t (window edges), m_k(x) >= 0 (piece edges),
    solved at the vertices of its constraints (every three rows, by Cramer's rule; the first feasible vertex of the
    largest t, three rows taken in ``itertools.combinations`` order)."""

    rows: list[tuple[float, float, float, float]] = []  # a x + b y + c t >= e
    for polygon, with_t in ((window, -1.0), (piece, 0.0)):
        for (x1, y1), (x2, y2) in zip(polygon, [*polygon[1:], polygon[0]]):
            length = math.hypot(x2 - x1, y2 - y1)
            if length > 0.0:
                nx, ny = -(y2 - y1) / length, (x2 - x1) / length
                rows.append((nx, ny, with_t, nx * x1 + ny * y1))
    i, j, k = _triples(len(rows))
    if not len(i):
        return (-math.inf, piece[0])
    a, b, c, e = np.array(rows).T
    a1, b1, c1, e1, a2, b2, c2, e2, a3, b3, c3, e3 = a[i], b[i], c[i], e[i], a[j], b[j], c[j], e[j], a[k], b[k], c[k], e[k]
    det = a1 * (b2 * c3 - b3 * c2) - b1 * (a2 * c3 - a3 * c2) + c1 * (a2 * b3 - a3 * b2)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        x = (e1 * (b2 * c3 - b3 * c2) - b1 * (e2 * c3 - e3 * c2) + c1 * (e2 * b3 - e3 * b2)) / det
        y = (a1 * (e2 * c3 - e3 * c2) - e1 * (a2 * c3 - a3 * c2) + c1 * (a2 * e3 - a3 * e2)) / det
        t = (a1 * (b2 * e3 - b3 * e2) - b1 * (a2 * e3 - a3 * e2) + e1 * (a2 * b3 - a3 * b2)) / det
        feasible = (a[None, :] * x[:, None] + b[None, :] * y[:, None] + c[None, :] * t[:, None]
                    >= e[None, :] - 1e-9).all(axis=1)
    candidate = ~(np.abs(det) < 1e-12) & feasible & (t > -math.inf)
    if not candidate.any():
        return (-math.inf, piece[0])
    best = int(np.argmax(np.where(candidate, t, -math.inf)))
    return (float(t[best]), (float(x[best]), float(y[best])))


# ---- covered pieces ---------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class _Cover:
    """What a paint covers: any of ``union`` (indices of areas), inside one area of every group in ``clips``."""

    union: tuple[int, ...]
    clips: tuple[tuple[int, ...], ...]

    def covers(self, inside: Sequence[bool]) -> bool:
        return any(inside[i] for i in self.union) and all(any(inside[i] for i in group) for group in self.clips)


@dataclass(frozen=True)
class _Trapezoid:
    """The covered set in one slab between x = ``xa`` and x = ``xb``, over one run of y: from its low edge (``ya0`` at
    ``xa``, ``yb0`` at ``xb``) to its high edge (``ya1``, ``yb1``). It is the whole run: the covered set holds no
    point just below or above it in the slab."""

    xa: float
    xb: float
    ya0: float
    yb0: float
    ya1: float
    yb1: float

    def polygon(self) -> list[Point]:
        return [(self.xa, self.ya0), (self.xb, self.yb0), (self.xb, self.yb1), (self.xa, self.ya1)]

    def between(self, x0: float, x1: float) -> _Trapezoid:
        """The part over [``x0``, ``x1``] (within [``xa``, ``xb``]); a side kept keeps its exact heights."""

        def at(x: float, ya: float, yb: float) -> float:
            if x == self.xa:
                return ya
            if x == self.xb:
                return yb
            return ya + (x - self.xa) / (self.xb - self.xa) * (yb - ya)

        return _Trapezoid(x0, x1, at(x0, self.ya0, self.yb0), at(x1, self.ya0, self.yb0),
                          at(x0, self.ya1, self.yb1), at(x1, self.ya1, self.yb1))


# A function of y piece by piece: (y0, y1, s, c) gives x = s y + c for y0 <= y <= y1; pieces in order of y.
_Ends = list[tuple[float, float, float, float]]


def _line_at(trapezoid: _Trapezoid, y: float, left: bool) -> tuple[float, float]:
    """The line x = s y + c of the left (``left``) or right end of the horizontal line through ``trapezoid`` at
    height ``y``, near ``y`` (on the interval between the heights of its corners that holds ``y``)."""

    t = trapezoid
    width = t.xb - t.xa
    lines: list[tuple[float, float]] = [(0.0, t.xa if left else t.xb)]
    for y_at_a, y_at_b, low in ((t.ya0, t.yb0, True), (t.ya1, t.yb1, False)):
        if y_at_a == y_at_b:
            continue
        slope = width / (y_at_b - y_at_a)
        line = (slope, t.xa - y_at_a * slope)
        # The low edge bounds x from the left where it falls to the right, the high edge where it rises.
        if (y_at_b < y_at_a) == low:
            if left:
                lines.append(line)
        elif not left:
            lines.append(line)
    values = [s * y + c for s, c in lines]
    return lines[values.index(max(values) if left else min(values))]


def _cuts(lo: float, hi: float, *groups: Sequence[float]) -> list[tuple[float, float, float]]:
    """The intervals between ``lo``, ``hi`` and the points of ``groups`` between them, with their middles."""

    points = sorted({lo, hi, *(y for group in groups for y in group if lo < y < hi)})
    return [(a, b, 0.5 * (a + b)) for a, b in zip(points, points[1:])]


def _segment_at(ends: _Ends, y: float) -> tuple[float, float] | None:
    for y0, y1, slope, c in ends:
        if y0 < y < y1:
            return (slope, c)
    return None


def _ends(trapezoid: _Trapezoid, lo: float, hi: float, beyond: Sequence[_Ends], *, left: bool) -> _Ends:
    """Where the horizontal line through ``trapezoid`` at each height in [``lo``, ``hi``] leaves the covered set to
    the left (``left``) or right: inside the trapezoid, or, where the line crosses its side at ``xa`` (or ``xb``),
    as far as the ends ``beyond`` of the trapezoids it enters in the slab next to it say (the side itself where it
    enters none)."""

    t = trapezoid
    side_lo, side_hi = (t.ya0, t.ya1) if left else (t.yb0, t.yb1)
    side = t.xa if left else t.xb
    marks = [y for ends in beyond for y0, y1, _, _ in ends for y in (y0, y1)]
    out: _Ends = []
    for y0, y1, ym in _cuts(lo, hi, (t.ya0, t.yb0, t.ya1, t.yb1), marks):
        line = None
        if side_lo < ym < side_hi:
            line = next((found for ends in beyond if (found := _segment_at(ends, ym)) is not None), (0.0, side))
        out.append((y0, y1, *(line or _line_at(t, ym, left))))
    return out


def _saturated(ends: _Ends, bound: float, *, left: bool) -> _Ends:
    """``ends`` held at ``bound`` beyond it (below it for left ends, above for right ends), and equal neighbours
    joined. A run that reaches the side ``bound`` lies within 2 EPSILON of runs on, so whether it is longer than
    EPSILON does not change, and the pieces stay few however many slabs the run crosses."""

    out: _Ends = []
    for y0, y1, slope, c in ends:
        parts = [(y0, y1, slope, c)]
        if slope != 0.0:
            y = (bound - c) / slope
            if y0 < y < y1:
                parts = [(y0, y, slope, c), (y, y1, slope, c)]
        for a, b, s, k in parts:
            x = s * 0.5 * (a + b) + k
            if (x < bound) if left else (x > bound):
                s, k = 0.0, bound
            if out and out[-1][1] == a and out[-1][2:] == (s, k):
                out[-1] = (out[-1][0], b, s, k)
            else:
                out.append((a, b, s, k))
    return out


def _long_runs(trapezoid: _Trapezoid, left_ends: _Ends, right_ends: _Ends) -> list[tuple[float, float]]:
    """The intervals of y where the horizontal line through ``trapezoid`` runs in the covered set for more than
    EPSILON."""

    out: list[tuple[float, float]] = []
    marks = [y for ends in (left_ends, right_ends) for y0, y1, _, _ in ends for y in (y0, y1)]
    for y0, y1, ym in _cuts(left_ends[0][0], left_ends[-1][1], marks):
        sl, cl = _segment_at(left_ends, ym) or (0.0, 0.0)
        sr, cr = _segment_at(right_ends, ym) or (0.0, 0.0)
        slope, c = sr - sl, cr - cl  # the run's length: slope y + c
        a, b = y0, y1
        if slope == 0.0:
            if c <= EPSILON:
                continue
        else:
            y = (EPSILON - c) / slope
            a, b = (max(a, y), b) if slope > 0.0 else (a, min(b, y))
        if b > a:
            if out and out[-1][1] == a:
                out[-1] = (out[-1][0], b)
            else:
                out.append((a, b))
    return out


def _pieces(
    window: Sequence[Point], areas: Sequence[Area], wanted: Callable[[Sequence[bool]], bool], *, thick: bool
) -> list[list[Point]]:
    """The covered set: the points of the convex positive ``window`` where ``wanted`` (given, per area, whether the
    point is inside it by the area's rule) holds, as convex pieces. With ``thick``, only its thick part: the points
    through which the covered set runs on for more than EPSILON across y (its tall part) and the tall part runs on
    for more than EPSILON across x, however the slabs cut it (a function of the set alone, so a subset's thick part
    lies in the set's). No piece is dropped for its area. ``wanted`` must be false where no area holds the
    point."""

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
            along_a = ((bx1 - ax1) * sy - (by1 - ay1) * sx) / denominator
            along_b = ((bx1 - ax1) * ry - (by1 - ay1) * rx) / denominator
            if 0.0 < along_a < 1.0 and 0.0 < along_b < 1.0:
                xs.add(ax1 + along_a * rx)
    stops = sorted(xs)
    rules = [area.rule for area in areas]
    # The covered set in each slab, as its runs along y.
    slabs: list[list[_Trapezoid]] = []
    for xa, xb in zip(stops, stops[1:]):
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
        runs: list[_Trapezoid] = []
        first: tuple[float, float, float, int, int] | None = None
        last = crossing[0] if crossing else None
        for below, above in zip(crossing, crossing[1:]):
            winding[below[3]] += below[4]
            if above[0] <= below[0]:
                continue  # edges that meet here: no gap between them
            inside = [w != 0 if rule == "nonzero" else w % 2 == 1 for w, rule in zip(winding, rules)]
            if wanted(inside):
                first, last = first or below, above
            elif first is not None and last is not None:
                runs.append(_Trapezoid(xa, xb, first[1], first[2], last[1], last[2]))
                first = None
        if first is not None and last is not None:
            runs.append(_Trapezoid(xa, xb, first[1], first[2], last[1], last[2]))
        slabs.append(runs)
    if not thick:
        # A run is a piece unless its trapezoid is empty: no height at either side (its height is linear in x). The
        # test at the slab's middle above evaluates the edges another way, so it can see a run there that the corners
        # do not hold. No area decides it: far from the origin, an area's float error exceeds a small piece's area.
        return [t.polygon() for runs in slabs for t in runs if t.ya1 > t.ya0 or t.yb1 > t.yb0]
    # The tall part: where the vertical line through a run's point runs on for more than EPSILON. A run's height is
    # linear in x, so its tall part is the run over [x0, x1], a trapezoid, open on a side only where it reaches it.
    talls: list[list[_Trapezoid]] = []
    for runs in slabs:
        tall = []
        for t in runs:
            ha, hb = t.ya1 - t.ya0, t.yb1 - t.yb0
            if max(ha, hb) <= EPSILON:
                continue
            x0, x1 = t.xa, t.xb
            if ha != hb:
                x = t.xa + (EPSILON - ha) / (hb - ha) * (t.xb - t.xa)
                x0, x1 = (max(x0, x), x1) if hb > ha else (x0, min(x1, x))
            if x1 > x0:
                tall.append(t.between(x0, x1))
        talls.append(tall)

    def meets(near: _Trapezoid, t: _Trapezoid, left: bool) -> bool:
        """Whether the tall run ``near`` of the next slab to the left (``left``) or right goes on through ``t``'s
        side: both reach the slabs' common side and overlap along it."""

        if left:
            return near.xb == t.xa and near.yb0 < t.ya1 and t.ya0 < near.yb1
        return near.xa == t.xb and near.ya0 < t.yb1 and t.yb0 < near.ya1

    # Where each tall run's horizontal lines leave the tall part: left ends from the left, right ends from the right.
    lefts: list[list[_Ends]] = []
    for k, tall in enumerate(talls):
        before = list(zip(talls[k - 1], lefts[k - 1])) if k else []
        lefts.append([
            _saturated(_ends(t, t.yb0, t.yb1, [ends for s, ends in before if meets(s, t, True)], left=True),
                       t.xb - 2.0 * EPSILON, left=True)
            for t in tall
        ])
    rights: list[list[_Ends]] = [[] for _ in talls]
    for k in range(len(talls) - 1, -1, -1):
        after = list(zip(talls[k + 1], rights[k + 1])) if k + 1 < len(talls) else []
        rights[k] = [
            _saturated(_ends(t, t.ya0, t.ya1, [ends for s, ends in after if meets(s, t, False)], left=False),
                       t.xa + 2.0 * EPSILON, left=False)
            for t in talls[k]
        ]
    pieces: list[list[Point]] = []
    for k, tall in enumerate(talls):
        before = list(zip(talls[k - 1], lefts[k - 1])) if k else []
        after = list(zip(talls[k + 1], rights[k + 1])) if k + 1 < len(talls) else []
        for t in tall:
            lo, hi = min(t.ya0, t.yb0), max(t.ya1, t.yb1)
            near_left = [ends for s, ends in before if meets(s, t, True)]
            near_right = [ends for s, ends in after if meets(s, t, False)]
            # Across x, inside the tall part: the heights where the horizontal line runs on for more than EPSILON.
            for y0, y1 in _long_runs(t, _ends(t, lo, hi, near_left, left=True),
                                     _ends(t, lo, hi, near_right, left=False)):
                piece = _clip(t.polygon(), [(t.xa, y0), (t.xb, y0), (t.xb, y1), (t.xa, y1)])
                if len(piece) >= 3:
                    pieces.append(piece)
    return pieces


# ---- curves -----------------------------------------------------------------------------------------------------
#
# A curve is drawn through chords (the reader's, or a stroke's own arcs here). The drawn curve between two samples
# lies in the chord's band: the chord lengthened and widened by the curve's deviation on each side, a convex set that
# holds both. Outside every band, an outline and the drawn shape it samples wind the same number of times around a
# point, so a point there is inside one exactly when it is inside the other. Inside a band of a shape, the drawn
# shape may hold the point or not: a check reads the point every way its bands allow, and takes it once where any
# reading is wanted (the largest depth the drawn shapes can reach) and once where every reading is (the least they
# reach): the first at or below EPSILON clears, the second above it is a hit. When neither decides, the circular arcs whose
# bands meet the window are sampled closer (a quarter of the angle, a sixteenth of the deviation) and checked again,
# at most _LEVELS times; then the check raises. A Bezier curve or an elliptical arc is not sampled again.

_LEVELS = 6


def _band(p: Point, q: Point, deviation: float) -> tuple[Point, ...]:
    """The chord ``p``-``q`` lengthened and widened by ``deviation`` each side, closed and positive."""

    length = math.hypot(q[0] - p[0], q[1] - p[1])
    ux, uy = ((q[0] - p[0]) / length, (q[1] - p[1]) / length) if length > 0.0 else (1.0, 0.0)
    nx, ny = -uy * deviation, ux * deviation
    ax, ay, bx, by = p[0] - ux * deviation, p[1] - uy * deviation, q[0] + ux * deviation, q[1] + uy * deviation
    positive = _positive([(ax + nx, ay + ny), (bx + nx, by + ny), (bx - nx, by - ny), (ax - nx, ay - ny)])
    return (*positive, positive[0])


def _sagitta(radius: float, angle: float) -> float:
    """How far an arc of ``radius`` over ``angle`` radians lies from its chord, at most."""

    return radius * 2.0 * math.sin(abs(angle) / 4.0) ** 2


def _on_circle(circle: CircleArc, angle: float) -> Point:
    return (circle.centre[0] + circle.radius * math.cos(angle), circle.centre[1] + circle.radius * math.sin(angle))


def _arc_points(circle: CircleArc, steps: int) -> list[Point]:
    """``steps`` chords along ``circle`` from its start to its end, as ``steps`` + 1 points."""

    return [_on_circle(circle, circle.start + (circle.end - circle.start) * i / steps) for i in range(steps + 1)]


def _arc_curve(first: int, circle: CircleArc) -> tuple[list[Point], Curve]:
    """``circle`` sampled as the reader samples arcs, and its curve when its first point sits at index ``first``."""

    steps = _arc_steps(circle.radius, circle.end - circle.start, _PAINT_TOLERANCE)
    deviation = _sagitta(circle.radius, (circle.end - circle.start) / steps)
    return _arc_points(circle, steps), Curve(first, first + steps, deviation, circle)


def _sampled(area: Area, window: Sequence[Point], level: int) -> tuple[Area, list[tuple[Point, ...]]]:
    """``area`` with its circular arcs sampled closer (``level`` times) where their bands meet the ``window``'s box,
    and the bands of its curves that meet that box."""

    window_box = _box(window)
    bands: list[tuple[Point, ...]] = []

    def chord(points: list[Point], circle: CircleArc | None, deviation: float, a0: float, a1: float, q: Point,
              depth: int) -> None:
        p = points[-1]
        reach = deviation if circle is None else _sagitta(circle.radius, a1 - a0)
        # The band lies within reach * sqrt(2) of the chord: a chord this far from the window's box needs no band.
        margin = 2.0 * reach + EPSILON
        if _apart((min(p[0], q[0]) - margin, min(p[1], q[1]) - margin, max(p[0], q[0]) + margin,
                   max(p[1], q[1]) + margin), window_box):
            points.append(q)
            return
        band = _band(p, q, reach)
        if _apart(_box(band), window_box):
            points.append(q)
            return
        if circle is None or depth == 0:
            bands.append(band)
            points.append(q)
            return
        for k in range(1, 5):
            angle = a0 + (a1 - a0) * k / 4
            chord(points, circle, deviation, a0 + (a1 - a0) * (k - 1) / 4, angle,
                  q if k == 4 else _on_circle(circle, angle), depth - 1)

    outlines = []
    for outline, curves in zip(area.outlines, area.curves):
        points: list[Point] = [outline[0]]
        position = 0
        for curve in sorted(curves, key=lambda c: c.first):
            points.extend(outline[position + 1:curve.first + 1])
            steps = curve.last - curve.first
            for i in range(steps):
                circle = curve.circle
                a0, a1 = (0.0, 0.0) if circle is None else (
                    circle.start + (circle.end - circle.start) * i / steps,
                    circle.start + (circle.end - circle.start) * (i + 1) / steps,
                )
                chord(points, circle, curve.deviation, a0, a1, outline[curve.first + i + 1], level)
            position = curve.last
        points.extend(outline[position + 1:])
        outlines.append(tuple(points))
    return Area(tuple(outlines), tuple(() for _ in outlines), area.rule), bands


def _oriented(outline: Sequence[Point], curves: Sequence[Curve]) -> tuple[tuple[Point, ...], tuple[Curve, ...]]:
    """A closed outline (its first point again at the end) and its curves, turned positive."""

    if _signed_area(outline) >= 0.0:
        return tuple(outline), tuple(curves)
    last = len(outline) - 1
    return tuple(outline[::-1]), tuple(
        Curve(last - c.last, last - c.first, c.deviation,
              None if c.circle is None else CircleArc(c.circle.centre, c.circle.radius, c.circle.end, c.circle.start))
        for c in curves
    )


# ---- paint as areas ---------------------------------------------------------------------------------------------

# A piece of a stroke: a closed positive outline and its curves.
_Piece = tuple[tuple[Point, ...], tuple[Curve, ...]]


def _disk(centre: Point, radius: float) -> _Piece:
    points, curve = _arc_curve(0, CircleArc(centre, radius, 0.0, 2 * math.pi))
    points[-1] = points[0]
    return _oriented(points, [curve])


@dataclass(frozen=True)
class _Segment:
    """A straight or circular segment of a stroked outline: its ends and the directions there."""

    start: Point
    end: Point
    leaving: Point  # the direction at the start
    arriving: Point  # the direction at the end
    circle: CircleArc | None


def _segments(paint: DrawnPaint, outline: Sequence[Point], curves: Sequence[Curve]) -> list[_Segment]:
    starts = {curve.first: curve for curve in curves}
    segments = []
    i = 0
    while i < len(outline) - 1:
        curve = starts.get(i)
        if curve is None:
            p, q = outline[i], outline[i + 1]
            i += 1
            if p != q:
                length = math.hypot(q[0] - p[0], q[1] - p[1])
                d = ((q[0] - p[0]) / length, (q[1] - p[1]) / length)
                segments.append(_Segment(p, q, d, d, None))
            continue
        circle = curve.circle
        if circle is None:
            raise ValueError(f"cannot check the stroke of a Bezier curve or an elliptical arc exactly: {paint.kind} "
                             f"{paint.identity!r}")
        i = curve.last
        if circle.end == circle.start:
            continue
        turn = math.copysign(1.0, circle.end - circle.start)
        segments.append(_Segment(
            outline[curve.first], outline[curve.last],
            (-math.sin(circle.start) * turn, math.cos(circle.start) * turn),
            (-math.sin(circle.end) * turn, math.cos(circle.end) * turn), circle,
        ))
    return segments


def _sector(centre: Point, radius: float, start: float, end: float) -> _Piece:
    arc, curve = _arc_curve(1, CircleArc(centre, radius, start, end))
    return _oriented([centre, *arc, centre], [curve])


def _segment_pieces(segment: _Segment, half: float) -> list[_Piece]:
    """The segment widened by ``half`` each side (every point ``half`` or less along a normal of it): a rectangle,
    or an annular sector for an arc. An arc narrower than its stroke (radius r below ``half``) sweeps its normals
    through its centre: the points at r + t along the normal at angle a, for t from -``half`` to ``half``, are the
    sector of radius r + ``half`` over the arc's angles and, where r + t is negative, the sector of radius
    ``half`` - r over the opposite angles."""

    circle = segment.circle
    if circle is None:
        (x1, y1), (x2, y2), (dx, dy) = segment.start, segment.end, segment.leaving
        nx, ny = -dy * half, dx * half
        rectangle = [(x1 + nx, y1 + ny), (x2 + nx, y2 + ny), (x2 - nx, y2 - ny), (x1 - nx, y1 - ny)]
        return [_oriented([*rectangle, rectangle[0]], [])]
    centre, radius, start, end = circle.centre, circle.radius, circle.start, circle.end
    if radius < half:
        return [_sector(centre, radius + half, start, end), _sector(centre, half - radius, start + math.pi, end + math.pi)]
    outer, outer_curve = _arc_curve(0, CircleArc(centre, radius + half, start, end))
    inner, inner_curve = _arc_curve(len(outer), CircleArc(centre, radius - half, end, start))
    return [_oriented([*outer, *inner, outer[0]], [outer_curve, inner_curve])]


def _stroke_area(paint: DrawnPaint) -> Area:
    """The stroke of ``paint`` as positive pieces whose union it is: each segment widened by half the width each
    side (an arc as an annular sector), the joins on the outer side of each turn between segments, and the caps of
    open subpaths."""

    half = paint.stroke_px / 2.0
    pieces: list[_Piece] = []
    for outline, curves, closed in zip(paint.outlines, paint.curves, paint.closed):
        segments = _segments(paint, outline, curves)
        if not segments:  # a zero-length subpath: a dot for round and square caps
            (x, y) = outline[0]
            if paint.linecap == "round":
                pieces.append(_disk((x, y), half))
            elif paint.linecap == "square":
                square = [(x - half, y - half), (x + half, y - half), (x + half, y + half), (x - half, y + half)]
                pieces.append(_oriented([*square, square[0]], []))
            continue
        for segment in segments:
            pieces.extend(_segment_pieces(segment, half))
        for before, after in zip(segments, segments[1:] + segments[:1] if closed else segments[1:]):
            pieces.extend(_join(paint, after.start, before.arriving, after.leaving, half))
        if not closed:
            first, last = segments[0], segments[-1]
            for end, (dx, dy) in ((first.start, (-first.leaving[0], -first.leaving[1])), (last.end, last.arriving)):
                if paint.linecap == "round":
                    pieces.append(_disk(end, half))
                elif paint.linecap == "square":
                    nx, ny = -dy * half, dx * half
                    ex, ey = end[0] + dx * half, end[1] + dy * half
                    square = [(end[0] + nx, end[1] + ny), (ex + nx, ey + ny), (ex - nx, ey - ny), (end[0] - nx, end[1] - ny)]
                    pieces.append(_oriented([*square, square[0]], []))
    kept = [(outline, curves) for outline, curves in pieces if abs(_signed_area(outline)) > 0.0]
    return Area(tuple(outline for outline, _ in kept), tuple(curves for _, curves in kept), "nonzero")


def _join(paint: DrawnPaint, vertex: Point, d1: Point, d2: Point, half: float) -> list[_Piece]:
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
        return [_sector(vertex, half, start, start + sweep)]
    # The miter tip, and the ratio of the miter length to the stroke width: 1 / sin(half the angle between them).
    cosine = n1[0] * n2[0] + n1[1] * n2[1]
    if paint.linejoin == "miter" and cosine > -1.0 and math.sqrt(2.0 / (1.0 + cosine)) <= paint.miterlimit:
        tip = (vertex[0] + half * (n1[0] + n2[0]) / (1.0 + cosine), vertex[1] + half * (n1[1] + n2[1]) / (1.0 + cosine))
        return [_oriented([vertex, p1, tip, p2, vertex], [])]
    return [_oriented([vertex, p1, p2, vertex], [])]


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
            reach = _reach(paint) + max((c.deviation for cs in paint.curves for c in cs), default=0.0)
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
            fill = (
                Area(tuple((*_loop(o), _loop(o)[0]) for o in paint.outlines), paint.curves, paint.fill_rule)
                if paint.filled else None
            )
            stroke = _stroke_area(paint) if paint.stroke_px > 0.0 else None
            self.cache[index] = (fill, stroke)
        return self.cache[index]

    def add(self, index: int, areas: list[Area], *, opaque_only: bool, stroke_only: bool = False) -> _Cover | None:
        """Append paint ``index``'s areas to ``areas`` and say what it covers (with ``opaque_only``, only its opaque
        fill and stroke: what hides the paint drawn under it; with ``stroke_only``, only its stroke); None when it
        covers nothing."""

        paint = self.paints[index]
        fill, stroke = self.fill_and_stroke(index)
        if stroke_only:
            fill = None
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


def _ink_box(ink: Sequence[ConvexPolygon]) -> Box:
    return _box([point for part in ink for point in part])


def _require_unclipped(text: DrawnText) -> None:
    if text.clip:
        raise ValueError(f"cannot check a clipped text exactly: {text.kind} {text.identity!r}")


def _text_text(texts: Sequence[DrawnText], inks: Sequence[tuple[ConvexPolygon, ...]], selected: Sequence[int]) -> list[Violation]:
    boxes = np.array([_ink_box(ink) for ink in inks], dtype=float).reshape(-1, 4)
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
            for p in inks[i]:
                for q in inks[int(j)]:
                    d = overlap_depth(p, q)
                    if d > depth:
                        common = _clip(_positive(p), _positive(q))
                        depth, where = d, (sum(x for x, _ in common) / len(common), sum(y for _, y in common) / len(common))
            if depth > EPSILON:
                _require_unclipped(text)
                _require_unclipped(other)
                violations.append(Violation("text-text", text, other, depth, where))
    return violations


def _depth(
    window: Sequence[Point], areas: Sequence[Area], wanted: Callable[[Sequence[bool]], bool],
    measure: Callable[[Sequence[Point]], tuple[float, Point]],
) -> tuple[float, Point] | None:
    """The largest ``measure`` of the pieces of ``window`` where ``wanted`` holds for the drawn shapes ``areas``
    sample, and its point (0 when there are none), or None when it is undecided whether it exceeds EPSILON.

    Two readings bound it. The upper one counts every point any reading of the curves' bands may want, thin ink
    included; at or below EPSILON it clears. The lower one counts only the thick part (``_pieces``) of the points
    every reading wants; above EPSILON it is a hit, and its measure a least value the drawn shapes reach. Thin ink
    may be float noise (two edges that are one edge, computed two ways), so it neither clears nor makes a hit:
    where no thick ink but some thin ink reaches deeper than EPSILON, or the bands still leave it open after the
    last refinement, the result is None."""

    def largest(pieces: Sequence[Sequence[Point]]) -> tuple[float, Point]:
        return max((measure(piece) for piece in pieces), default=(0.0, window[0]))

    def any_above(pieces: Sequence[Sequence[Point]]) -> tuple[float, Point]:
        """The first measure above EPSILON, if a piece has one (only whether one has matters); else the largest."""

        measures = []
        for piece in pieces:
            measures.append(measure(piece))
            if measures[-1][0] > EPSILON:
                return measures[-1]
        return max(measures, default=(0.0, window[0]))

    def readings(inside: Sequence[bool], bands_of: dict[int, int]) -> Iterator[bool]:
        """``wanted`` for every way the drawn shapes may hold the point: inside a band of an area, the drawn area
        may hold it or not, whatever its sampled outline says."""

        unsure = [i for i, band in bands_of.items() if inside[band]]
        for held in itertools.product((False, True), repeat=len(unsure)):
            reading = list(inside)
            for i, h in zip(unsure, held):
                reading[i] = h
            yield wanted(reading)

    for level in range(_LEVELS + 1):
        sampled: list[Area] = []
        bands: list[Area] = []
        for area in areas:
            area_sampled, area_bands = _sampled(area, window, level)
            sampled.append(area_sampled)
            bands.append(Area(tuple(area_bands), tuple(() for _ in area_bands), "nonzero"))
        bands_of = {i: len(areas) + i for i, band in enumerate(bands) if band.outlines}
        sampled.extend(bands)
        upper = any_above(_pieces(window, sampled, lambda inside: any(readings(inside, bands_of)), thick=False))
        if upper[0] <= EPSILON:
            return upper
        lower = largest(_pieces(window, sampled, lambda inside: all(readings(inside, bands_of)), thick=True))
        if lower[0] > EPSILON:
            return lower
        if not bands_of:
            return None  # only thin ink reaches deeper than EPSILON: no closer sampling changes that
    return None


def _text_paint(text: DrawnText, ink: Sequence[ConvexPolygon], areas_of: _PaintAreas, mode: Mode) -> list[Violation]:
    violations = []
    near = areas_of.near(_ink_box(ink))
    for index in near:
        paint = areas_of.paints[int(index)]
        if paint.kind in SURFACE_PAINT or is_own_paint(text, paint):
            continue
        own_band = is_own_band(text, paint, mode)
        depth, where, undecided = 0.0, (0.0, 0.0), False
        for part in ink:
            window = _positive(part)
            box = _box(window)
            if _apart(tuple(areas_of.boxes[index]), box):
                continue
            areas: list[Area] = []
            cover = areas_of.add(int(index), areas, opaque_only=False, stroke_only=own_band)
            if cover is None:
                continue
            hiders: list[_Cover] = []
            if paint.order < text.order:
                # An opaque shape drawn between them hides the paint under it; the text's own backing hides a
                # leader at any opacity.
                for other in areas_of.near(box):
                    if paint.order < areas_of.orders[other] < text.order:
                        backing = paint.kind == "leader" and is_own_backing(text, areas_of.paints[int(other)])
                        hider = areas_of.add(int(other), areas, opaque_only=not backing)
                        if hider is not None:
                            hiders.append(hider)
            found = _depth(
                window, areas, lambda inside: cover.covers(inside) and not any(h.covers(inside) for h in hiders),
                lambda piece: _deepest(piece, window),
            )
            if found is None:
                undecided = True
            elif found[0] > depth:
                depth, where = found
        if depth > EPSILON:
            _require_unclipped(text)
            violations.append(Violation("text-paint", text, paint, depth, where))
        elif undecided:
            raise ValueError(f"cannot decide exactly whether {text.kind} {text.text!r} lies on {paint.kind} "
                             f"{paint.identity!r}: only a curve's bands or ink thinner than EPSILON reach in deeper")
    return violations


def _frame_of_text(text: DrawnText, ink: Sequence[ConvexPolygon], frame: Sequence[Point]) -> list[Violation]:
    depth, where = max((_outside(p, frame), p) for part in ink for p in part)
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
        found = _depth(_positive(window), areas, cover.covers, lambda piece: max((_outside(p, frame), p) for p in piece))
        if found is None:
            raise ValueError(f"cannot decide exactly whether {areas_of.paints[index].kind} "
                             f"{areas_of.paints[index].identity!r} reaches past the frame: only a curve's bands or ink "
                             "thinner than EPSILON reach out further")
        if found[0] > depth:
            depth, where = found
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



# ---- scale marks ------------------------------------------------------------------------------------------------
#
# Neighbouring scale marks keep a gap of at least one mark width: closer, a comb of marks reads as one band. A mark is
# a stroked subpath through two points (``M p L q``, or ``M p L q z``, which strokes p to q and back); its stroke is a
# rectangle (butt caps, or the bevel a reversal gets from a miter or bevel join), the rectangle reaching half the
# width past each end (square caps), or a capsule (round caps or joins). Two marks' gap is the exact distance between
# those shapes. The marks of one ring (Circular: one slot of one record) are ordered round the ring by the angle of
# their midpoints about the midpoints' centroid, which lies inside the circle the midpoints lie on, so the order is the
# order round the circle, and the last mark is the first one's neighbour; the marks of one ruler row (Linear: one
# slot or group of one record, marks of one span across the line) are ordered along the line.


@dataclass(frozen=True)
class _Mark:
    paint: DrawnPaint
    # Its core (a rectangle, or the segment of a capsule) and the radius the stroke adds round the core.
    core: tuple[Point, ...]
    radius: float
    # The segment the stroke follows.
    start: Point
    end: Point


def _mark(paint: DrawnPaint) -> _Mark | None:
    """``paint`` as a scale mark, or None when it is not one stroked subpath through two points."""

    if paint.stroke_px <= 0.0 or len(paint.outlines) != 1:
        return None
    points = list(dict.fromkeys(paint.outlines[0]))
    if len(points) != 2:
        return None
    (p, q), half = points, 0.5 * paint.stroke_px
    closed = paint.closed[0]
    if (paint.linejoin if closed else paint.linecap) == "round":
        return _Mark(paint, (p, q), half, p, q)
    length = math.dist(p, q)
    ux, uy = (q[0] - p[0]) / length, (q[1] - p[1]) / length
    reach = half if not closed and paint.linecap == "square" else 0.0
    a = (p[0] - reach * ux, p[1] - reach * uy)
    b = (q[0] + reach * ux, q[1] + reach * uy)
    nx, ny = -uy * half, ux * half
    core = ((a[0] + nx, a[1] + ny), (b[0] + nx, b[1] + ny), (b[0] - nx, b[1] - ny), (a[0] - nx, a[1] - ny))
    return _Mark(paint, tuple(_positive(core)), 0.0, p, q)


def _segments_cross(a: Point, b: Point, c: Point, d: Point) -> bool:
    """The closed segments ab and cd share a point."""

    d1, d2, d3, d4 = _cross(c, d, a), _cross(c, d, b), _cross(a, b, c), _cross(a, b, d)
    if d1 * d2 < 0.0 and d3 * d4 < 0.0:  # Each crosses the other's line strictly.
        return True
    # Else they meet only where an end lies on the other.
    return any(_distance_to_segment(r, o, e) == 0.0 for o, e, r in ((c, d, a), (c, d, b), (a, b, c), (a, b, d)))


def _core_distance(first: Sequence[Point], second: Sequence[Point]) -> float:
    """The distance between two convex cores (a positive polygon, or a segment): 0 when they meet."""

    def edges(core: Sequence[Point]) -> list[tuple[Point, Point]]:
        return [(core[0], core[1])] if len(core) == 2 else list(zip(core, [*core[1:], core[0]]))

    first_edges, second_edges = edges(first), edges(second)
    if any(_segments_cross(a, b, c, d) for a, b in first_edges for c, d in second_edges):
        return 0.0
    for inner, outer in ((first, second), (second, first)):
        if len(outer) > 2 and _outside(inner[0], outer) == 0.0:
            return 0.0
    return min(
        min(_distance_to_segment(p, a, b) for p in first for a, b in second_edges),
        min(_distance_to_segment(p, a, b) for p in second for a, b in first_edges),
    )


def _mark_rings(marks: Sequence[_Mark], mode: Mode) -> list[list[_Mark]]:
    """The marks grouped by ring (Circular) or ruler row (Linear), each in order round the ring or along the row."""

    groups: dict[tuple[object, ...], list[_Mark]] = {}
    for mark in marks:
        key: tuple[object, ...] = (mark.paint.key, mark.paint.record_index)
        if mode == "linear":  # One row: the marks span the same stretch across the line.
            key += (tuple(sorted((mark.start[1], mark.end[1]))),)
        groups.setdefault(key, []).append(mark)
    rings: list[list[_Mark]] = []
    for group in groups.values():
        middles = [((m.start[0] + m.end[0]) / 2.0, (m.start[1] + m.end[1]) / 2.0) for m in group]
        if mode == "linear":
            order = sorted(range(len(group)), key=lambda i: middles[i][0])
        else:
            cx, cy = sum(x for x, _ in middles) / len(middles), sum(y for _, y in middles) / len(middles)
            order = sorted(range(len(group)), key=lambda i: math.atan2(middles[i][1] - cy, middles[i][0] - cx))
        rings.append([group[i] for i in order])
    return rings


def mark_gap_violations(
    figure: DrawnFigure, *, mode: Mode, paints: Callable[[DrawnPaint], bool]
) -> tuple[Violation, ...]:
    """Every pair of neighbouring scale marks among the paints ``paints`` selects whose gap falls short of one mark
    width (the wider of the two), by more than ``EPSILON``: one violation per pair, its subject the mark drawn
    first. A selected paint that is not a mark (a number's backing) is passed over."""

    marks = [mark for paint in figure.paints if paints(paint) for mark in [_mark(paint)] if mark is not None]
    violations: list[Violation] = []
    for ring in _mark_rings(marks, mode):
        if len(ring) < 2:
            continue
        pairs = list(zip(ring, ring[1:]))
        if mode == "circular" and len(ring) > 2:
            pairs.append((ring[-1], ring[0]))
        for first, second in pairs:
            width = max(first.paint.stroke_px, second.paint.stroke_px)
            gap = _core_distance(first.core, second.core) - first.radius - second.radius
            if width - gap > EPSILON:
                subject, other = sorted((first, second), key=lambda mark: mark.paint.order)
                where = (
                    (first.start[0] + first.end[0] + second.start[0] + second.end[0]) / 4.0,
                    (first.start[1] + first.end[1] + second.start[1] + second.end[1]) / 4.0,
                )
                violations.append(Violation("mark-gap", subject.paint, other.paint, width - gap, where))
    return tuple(sorted(violations, key=lambda v: v.subject.order))

def figure_violations(
    figure: DrawnFigure,
    *,
    mode: Mode,
    texts: Callable[[DrawnText], bool],
    paints: Callable[[DrawnPaint], bool] = lambda paint: False,
) -> tuple[Violation, ...]:
    """Every violation of the texts ``texts`` selects (against every other text and every paint of the figure, and
    the frame) and of the paints ``paints`` selects (the frame), in drawing order of the subject. ``mode`` is the
    diagram mode that drew the figure (its SVG does not say), which decides a region label's own band."""

    frame = _positive(figure.frame)
    areas_of = _PaintAreas(figure.paints)
    selected = [i for i, text in enumerate(figure.texts) if texts(text)]
    inks = [text_ink(text) for text in figure.texts]
    violations = _text_text(figure.texts, inks, selected)
    for i in selected:
        violations.extend(_text_paint(figure.texts[i], inks[i], areas_of, mode))
        violations.extend(_frame_of_text(figure.texts[i], inks[i], frame))
    for index, paint in enumerate(figure.paints):
        if paints(paint):
            violations.extend(_frame_of_paint(index, areas_of, frame))
    return tuple(sorted(violations, key=lambda v: (v.subject.order, v.invariant)))


__all__ = [
    "EPSILON", "OWN_PAINT", "SURFACE_PAINT", "Invariant", "Mode", "Violation", "figure_violations", "is_own_backing",
    "is_own_band", "is_own_paint", "mark_gap_violations", "text_ink",
]
