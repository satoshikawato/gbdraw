"""One reader of a drawn gbdraw figure: what its SVG paints, and where, in canvas px.

``read_figure`` walks the SVG once, as a renderer draws it: every ancestor's ``transform`` composed with the
element's own, what is not drawn skipped (``<defs>`` and other non-rendering content, a subtree under
``display="none"`` or ``opacity="0"``, a text or shape whose inherited ``visibility`` is ``hidden`` or ``collapse``;
a child that sets ``visibility="visible"`` under a hidden parent is drawn), ``<use>`` placed at its reference. A
drawn text is read once where it stands; a ``<use>`` of it at the same place (a halo) adds nothing, a ``<use>`` that
places it elsewhere reads it again there. Text ink comes from gbdraw's measurement owner (``gbdraw.core.text``): a
straight text's ink box from ``text_runs_ink_offsets``, a text on a path one box per glyph from
``text_runs_glyph_outlines``, each glyph standing at its advance middle on the path (a closed path including its
closing segment) and turned to the path's tangent there. Paint is each subpath flattened (arcs and curves sampled to
about 0.25 px from the drawn curve, each curve kept with its samples), never a hull, with what decides where and how
it paints: its effective fill and stroke opacity, fill rule, stroke caps and joins, and its clip region
(``clip-path``: each clip path's areas in canvas px; an element's and its ancestors' clips all apply). Texts and
paints share one drawing order.

Kinds come from the markers gbdraw writes (never from colour or text), the nearest marked ancestor winning. What the
reader cannot read exactly (an unknown transform function, path command or element, a malformed number, a ``tspan``
placed or hidden on its own, a ``<use>`` of a ``<symbol>``, a marker or mask, a dashed stroke, a clip path in
object-bounding-box units or holding anything but shapes, a colour with its own alpha, a font it cannot measure) raises
``ValueError`` naming the element, so a figure is never read with something left out.
"""

from __future__ import annotations

import bisect
import math
import re
import xml.etree.ElementTree as ET
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Literal, NamedTuple, TypeVar

from gbdraw.core.text import (
    TEXT_ANCHOR_SHARE,
    collapse_runs_white_space,
    dominant_baseline_shift_em,
    get_font_vertical_metrics,
    text_runs_glyph_outlines,
    text_runs_ink_offsets,
)

Point = tuple[float, float]
# A convex polygon on the canvas: three or more points in order (clockwise or counter-clockwise), canvas px.
ConvexPolygon = tuple[Point, ...]
FillRule = Literal["nonzero", "evenodd"]
LineCap = Literal["butt", "round", "square"]
LineJoin = Literal["miter", "round", "bevel"]


@dataclass(frozen=True)
class CircleArc:
    """A circular arc on the canvas: its centre and radius (px), and the angles (radians) of its two ends."""

    centre: Point
    radius: float
    start: float
    end: float


@dataclass(frozen=True)
class Curve:
    """The points ``first`` to ``last`` (indices into an outline) sample a curve, which lies within ``deviation``
    canvas px of each chord between them. ``circle`` is the circular arc they sample, which a checker may sample
    again closer; None for a Bezier curve or an elliptical arc, which it cannot."""

    first: int
    last: int
    deviation: float
    circle: CircleArc | None


@dataclass(frozen=True)
class Area:
    """A filled area: closed outlines (each ends with its first point again), canvas px, the curves each outline
    samples, and the rule that says which points they enclose."""

    outlines: tuple[tuple[Point, ...], ...]
    curves: tuple[tuple[Curve, ...], ...]
    rule: FillRule


# What one clip path lets through: the union of its children's areas. An element is drawn only inside every clip
# path that applies to it (its own and its ancestors').
ClipArea = tuple[Area, ...]

TextKind = Literal[
    "feature-label",  # a <text> with data-label-feature-id, on a path or not
    "tick-label",  # a <text> in a group with data-gbdraw-slot-renderer="ticks"
    "region-label",  # a region annotation's text: in an item with data-gbdraw-annotation-mark, or a group with
    # data-gbdraw-region-label-for
    "definition",  # in a group with data-gbdraw-role="record-definition" or "record-definition-row"
    "title",  # in a group with data-gbdraw-role="plot-title" or id="plot_title"
    "legend",  # in the legend: data-gbdraw-composition-role="legend" or id="legend"
    "length-bar",  # in the group id="length_bar"
    "unmarked",  # any other drawn text, e.g. Linear ruler numbers, which carry no marker yet
]
PaintKind = Literal[
    "feature",  # an element (or its group) with data-gbdraw-feature-id
    "region-mark",  # paint in an annotation item (data-gbdraw-annotation-mark) other than a band or a highlight
    "region-band",  # paint in a band item (data-gbdraw-annotation-mark="band")
    "region-highlight",  # paint in a highlight item (data-gbdraw-annotation-mark="highlight"): a tint over a
    # region of the figure, drawn behind the features (or in front of them for a sequence search's), never a mark a
    # text is placed against
    "leader",  # a line or polyline with data-label-feature-id and no aria-hidden="true": a feature label's leader
    # or underline
    "label-backing",  # any other shape with data-label-feature-id: a box behind a label, or an underline's white
    # casing (gbdraw marks both, and halos, aria-hidden="true"); or paint in a group with
    # data-gbdraw-region-label-for (a region label's backing)
    "tick-mark",  # paint in a ticks slot that is not text
    "axis",  # paint in the group id="Axis", or id="Axis_<n>" (one per record of a multi-record Circular figure)
    "track",  # any other paint in a group with data-gbdraw-slot-id (GC content, skew, depth, a Linear axis line, ...)
    "legend",  # paint in the legend
    "other",  # paint outside every group above
]


@dataclass(frozen=True)
class DrawnText:
    """One drawn ``<text>``, read once wherever it is drawn (a halo ``<use>`` of it adds nothing)."""

    kind: TextKind
    # Its identity: the feature id of a feature label, the slot id of a tick label, the item group's id of a region
    # label, the legend key of a legend entry, "definition:<record id>" of a definition line, the nearest ancestor id
    # (or "figure") of an unmarked text. The n-th text (n >= 2) of one kind with one identity gets "#n" appended.
    identity: str
    # The characters drawn, white space collapsed across its runs as a renderer does.
    text: str
    # The ink in canvas px: one convex part (the ink box) for a straight text, one per painted glyph (its ink box,
    # turned with it) for a text on a path.
    parts: tuple[ConvexPolygon, ...]
    # True when the text is drawn along a <textPath>.
    on_path: bool
    # The nearest ancestor's data-gbdraw-slot-id, or None.
    slot_id: str | None
    # The nearest ancestor's data-gbdraw-record-index, or None.
    record_index: int | None
    # The clip paths that apply (the text's, its ancestors', and those of a <use> that draws it): its ink is drawn
    # only inside all of them. Empty when nothing clips it.
    clip: tuple[ClipArea, ...]
    # Its identity without the ordinal: the marker's value (feature id, slot id, item id, ...).
    key: str
    # Its place in the one drawing order of the figure's texts and paints (a <use> drawing it again: the use's place).
    order: int
    # Its effective opacity: fill-opacity times its own and every ancestor's opacity (above 0: a text drawn at 0 is
    # not read).
    opacity: float


@dataclass(frozen=True)
class DrawnPaint:
    """One drawn shape (``path``, ``line``, ``polyline``, ``polygon``, ``rect``, ``circle`` or ``ellipse``) that
    paints something: a fill or a stroke. A shape that paints neither is not read."""

    kind: PaintKind
    # Its identity: the feature id of a feature or a leader, the item group's id of a region mark or region label
    # backing, the slot id of a track or tick mark, the legend key of a legend entry, the axis group's id ("Axis" or
    # "Axis_<n>"), or the nearest ancestor id (or "figure") of other paint. The n-th paint (n >= 2) of one kind with one identity gets "#n" appended.
    identity: str
    # Each subpath flattened (arcs and curves sampled to about 0.25 px from the drawn curve; ``curves`` says how far
    # exactly), canvas px. A closed subpath (Z, a rect, circle, ellipse or polygon) ends with its first point again.
    outlines: tuple[tuple[Point, ...], ...]
    # Per outline, the curves its points sample (the drawn shape differs from the outline only near them).
    curves: tuple[tuple[Curve, ...], ...]
    # The drawn stroke width in canvas px (the stroke-width scaled by the transform's mean scale), 0 when the stroke
    # is none, transparent or of width 0.
    stroke_px: float
    # The nearest ancestor's data-gbdraw-slot-id, or None.
    slot_id: str | None
    # The nearest ancestor's data-gbdraw-record-index, or None.
    record_index: int | None
    # The clip paths that apply (the shape's, its ancestors', and those of a <use> that draws it): it paints only
    # inside all of them. Empty when nothing clips it.
    clip: tuple[ClipArea, ...]
    # Its identity without the ordinal: the marker's value (feature id, slot id, item id, ...).
    key: str
    # Its place in the one drawing order of the figure's texts and paints (a <use> drawing it again: the use's place).
    order: int
    # True when each subpath is closed (Z, or a rect, circle, ellipse or polygon), one per outline: a closed subpath's
    # stroke joins at its start, an open one's ends in caps.
    closed: tuple[bool, ...]
    # The fill's effective opacity: fill-opacity times its own and every ancestor's opacity; 0 when the fill is
    # none or transparent (always for a line).
    fill_opacity: float
    # The fill is a paint server (url(#...): a gradient or a pattern), whose own opacity may vary over the area.
    fill_server: bool
    # Which points of a self-overlapping or nested outline the fill paints.
    fill_rule: FillRule
    # The stroke's effective opacity (stroke-opacity times every opacity), 0 when there is no stroke.
    stroke_opacity: float
    # How the stroke ends an open subpath, joins two segments, and how far a miter join may reach (in stroke widths).
    linecap: LineCap
    linejoin: LineJoin
    miterlimit: float

    @property
    def filled(self) -> bool:
        """The fill paints: not none or transparent, at an effective opacity above 0."""

        return self.fill_opacity > 0.0


@dataclass(frozen=True)
class DrawnTrack:
    """What one element with data-gbdraw-slot-id draws (texts and paints whose nearest slot element it is)."""

    slot_id: str
    # Its data-gbdraw-slot-renderer.
    renderer: str
    # Its nearest data-gbdraw-record-index (its own or an ancestor's), or None.
    record_index: int | None
    paints: tuple[DrawnPaint, ...]
    texts: tuple[DrawnText, ...]


@dataclass(frozen=True)
class DrawnFigure:
    """A drawn figure: its frame, and every drawn text and paint in drawing order."""

    # The viewBox rectangle (width and height from the origin when there is no viewBox), canvas px.
    frame: ConvexPolygon
    texts: tuple[DrawnText, ...]
    paints: tuple[DrawnPaint, ...]
    # One per element with data-gbdraw-slot-id, in drawing order.
    tracks: tuple[DrawnTrack, ...]

    def texts_of(self, *kinds: TextKind) -> tuple[DrawnText, ...]:
        """The drawn texts of ``kinds``, in drawing order."""

        return tuple(text for text in self.texts if text.kind in kinds)


def overlap_depth(p: ConvexPolygon, q: ConvexPolygon) -> float:
    """How deep two convex polygons overlap along their separating axes, px (<= 0: apart)."""

    depth = math.inf
    for polygon in (p, q):
        for (x1, y1), (x2, y2) in zip(polygon, polygon[1:] + polygon[:1]):
            norm = math.hypot(x2 - x1, y2 - y1)
            if norm == 0.0:
                continue
            axis = (-(y2 - y1) / norm, (x2 - x1) / norm)
            pp = [axis[0] * x + axis[1] * y for x, y in p]
            qq = [axis[0] * x + axis[1] * y for x, y in q]
            depth = min(depth, min(max(pp), max(qq)) - max(min(pp), min(qq)))
    return depth


# ----------------------------------------------------------------------------------------------------------------
# Reading

_SVG_NS = "{http://www.w3.org/2000/svg}"
_XLINK_HREF = "{http://www.w3.org/1999/xlink}href"
_NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
_NUMBER_RE = re.compile(_NUMBER)
_LENGTH_RE = re.compile(rf"\s*({_NUMBER})\s*(?:px)?\s*")
# One number of a list and the separator after it; a list is read by a match loop, so a malformed one fails at once.
_LIST_ITEM_RE = re.compile(rf"\s*({_NUMBER})\s*,?")
_AXIS_ID_RE = re.compile(r"Axis(?:_\d+)?")
_TRANSFORM_RE = re.compile(r"\s*,?\s*([A-Za-z]+)\s*\(([^)]*)\)")
_PATH_TOKEN_RE = re.compile(rf"\s*,?\s*(?:([A-Za-z])|({_NUMBER}))")
# Paint is flattened to this far from the drawn curve, canvas px. The path a text follows is flattened much closer,
# because a glyph turns with the chord it stands on: a chord within t of an arc of radius r is off the arc's tangent
# by at most sqrt(2 t / r) rad, so a glyph corner 20 px from its middle on a 100 px arc lands within 0.01 px.
_PAINT_TOLERANCE = 0.25
_TEXT_PATH_TOLERANCE = 1e-5

# Elements that draw nothing where they stand (their content draws only through a reference, if at all).
_NOT_DRAWN = frozenset(
    {
        "defs", "clipPath", "mask", "symbol", "marker", "title", "desc", "metadata", "linearGradient",
        "radialGradient", "pattern", "filter", "style", "script",
    }
)
_SHAPES = frozenset({"path", "line", "polyline", "polygon", "rect", "circle", "ellipse"})
# Presentation properties a child inherits.
_INHERITED = (
    "fill", "fill-opacity", "stroke", "stroke-width", "stroke-opacity", "font-family", "font-size", "font-weight",
    "font-style", "text-anchor", "dominant-baseline", "visibility", "fill-rule", "clip-rule", "stroke-linecap",
    "stroke-linejoin", "stroke-miterlimit", "stroke-dasharray",
)
_INITIAL: dict[str, str] = {
    "fill": "black", "fill-opacity": "1", "stroke": "none", "stroke-width": "1", "stroke-opacity": "1",
    "font-family": "", "font-size": "16", "font-weight": "normal", "font-style": "normal", "text-anchor": "start",
    "dominant-baseline": "auto", "visibility": "visible", "fill-rule": "nonzero", "clip-rule": "nonzero",
    "stroke-linecap": "butt", "stroke-linejoin": "miter", "stroke-miterlimit": "4", "stroke-dasharray": "none",
}
_FILL_RULES: dict[str, FillRule] = {"nonzero": "nonzero", "evenodd": "evenodd"}
_LINE_CAPS: dict[str, LineCap] = {"butt": "butt", "round": "round", "square": "square"}
_LINE_JOINS: dict[str, LineJoin] = {"miter": "miter", "round": "round", "bevel": "bevel"}
# A colour that carries its own alpha, which the reader does not read.
_ALPHA_COLOUR_RE = re.compile(r"(?:rgba|hsla)\s*\(|#(?:[0-9a-fA-F]{4}|[0-9a-fA-F]{8})$")
# Properties that draw something the reader does not read (a marker's or mask's content, a filter's result);
# markers inherit.
_UNREAD_PROPERTIES = ("marker", "marker-start", "marker-mid", "marker-end", "mask", "filter")

_T = TypeVar("_T")
Affine = tuple[float, float, float, float, float, float]
_IDENTITY: Affine = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)
# The marker of the nearest marked ancestor.
_Marker = Literal[
    "none", "ticks", "slot", "annotation-item", "annotation-band", "annotation-highlight", "region-label", "definition",
    "title", "legend", "length-bar", "axis", "feature",
]
_TEXT_KIND: dict[_Marker, TextKind] = {
    "ticks": "tick-label", "annotation-item": "region-label", "annotation-band": "region-label",
    "annotation-highlight": "region-label",
    "region-label": "region-label",
    "definition": "definition", "title": "title", "legend": "legend", "length-bar": "length-bar",
}
_PAINT_KIND: dict[_Marker, PaintKind] = {
    "feature": "feature", "annotation-item": "region-mark", "annotation-band": "region-band",
    "annotation-highlight": "region-highlight",
    "region-label": "label-backing", "ticks": "tick-mark",
    "axis": "axis", "slot": "track", "legend": "legend",
}
# The annotation item markers that a mark value of their own gives (others: "annotation-item").
_ANNOTATION_MARKERS: dict[str, _Marker] = {"band": "annotation-band", "highlight": "annotation-highlight"}
_DEFINITION_ROLES = frozenset({"record-definition", "record-definition-row"})


@dataclass(frozen=True)
class _Scope:
    """What the ancestors of an element say about it."""

    marker: _Marker
    base: str  # the nearest marker's identity
    nearest_id: str  # the nearest id, or "figure"
    track: int | None  # index of the nearest slot element in the reader's tracks
    slot_id: str | None
    record_index: int | None
    clip: tuple[ClipArea, ...]  # the clip paths of the element and its ancestors
    opacity: float  # the product of the element's and its ancestors' opacity


@dataclass
class _TrackDraft:
    slot_id: str
    renderer: str
    record_index: int | None
    paints: list[DrawnPaint]
    texts: list[DrawnText]


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _describe(element: ET.Element) -> str:
    attributes = " ".join(f'{_local(key)}="{value[:40]}"' for key, value in list(element.attrib.items())[:6])
    return f"<{_local(element.tag)} {attributes}>"


def _style(element: ET.Element) -> dict[str, str]:
    declarations: dict[str, str] = {}
    for declaration in (element.get("style") or "").split(";"):
        if ":" in declaration:
            name, value = declaration.split(":", 1)
            declarations[name.strip()] = value.strip()
    return declarations


def _own(element: ET.Element, name: str) -> str | None:
    """A presentation property set on ``element``: its style declaration, else its attribute."""

    return _style(element).get(name, element.get(name))


def _hidden(element: ET.Element) -> bool:
    """``element`` and its whole subtree draw nothing (``display`` and ``opacity`` do not inherit, and a child
    cannot undo them; ``visibility`` inherits and is read by ``_shown``)."""

    opacity = _own(element, "opacity")
    return _own(element, "display") == "none" or (opacity is not None and _length(opacity, "opacity", element) <= 0.0)


def _choice(properties: dict[str, str], name: str, choices: dict[str, _T], element: ET.Element) -> _T:
    value = properties[name].strip()
    if value not in choices:
        raise ValueError(f"cannot read {name}={value!r} of {_describe(element)}")
    return choices[value]


def _colour(properties: dict[str, str], name: str, element: ET.Element) -> str:
    """The paint ``name`` (fill or stroke): "none" for none or transparent."""

    value = properties[name].strip()
    if _ALPHA_COLOUR_RE.match(value):
        raise ValueError(f"cannot read {name}={value!r} of {_describe(element)}: a colour with its own alpha")
    return "none" if value in ("none", "transparent") else value


def _opacity(value: str, name: str, element: ET.Element) -> float:
    return min(1.0, max(0.0, _length(value, name, element)))


def _shown(properties: dict[str, str], element: ET.Element) -> bool:
    """The inherited ``visibility`` of ``element`` lets it draw."""

    visibility = properties["visibility"].strip()
    if visibility not in ("visible", "hidden", "collapse"):
        raise ValueError(f"cannot read visibility={visibility!r} of {_describe(element)}")
    return visibility == "visible"


def _length(value: str, name: str, element: ET.Element) -> float:
    match = _LENGTH_RE.fullmatch(value)
    if match is None:
        raise ValueError(f"cannot read {name}={value!r} of {_describe(element)}")
    return float(match.group(1))


def _single(element: ET.Element, name: str) -> float:
    """A coordinate attribute holding one value (0 when absent); a list would place glyphs one by one."""

    value = element.get(name)
    if value is None:
        return 0.0
    if len(_NUMBER_RE.findall(value)) != 1:
        raise ValueError(f"cannot read {name}={value!r} of {_describe(element)}: one value expected")
    return _length(value, name, element)


def _compose(a: Affine, b: Affine) -> Affine:
    """``a`` after ``b``: a point goes through ``b`` first."""

    return (
        a[0] * b[0] + a[2] * b[1],
        a[1] * b[0] + a[3] * b[1],
        a[0] * b[2] + a[2] * b[3],
        a[1] * b[2] + a[3] * b[3],
        a[0] * b[4] + a[2] * b[5] + a[4],
        a[1] * b[4] + a[3] * b[5] + a[5],
    )


def _apply(m: Affine, point: Point) -> Point:
    x, y = point
    return (m[0] * x + m[2] * y + m[4], m[1] * x + m[3] * y + m[5])


def _mean_scale(m: Affine) -> float:
    return math.sqrt(abs(m[0] * m[3] - m[1] * m[2]))


def _number_list(value: str, name: str, element: ET.Element) -> list[float]:
    """The numbers of a list separated by white space and at most one comma (a trailing comma allowed)."""

    numbers: list[float] = []
    position = 0
    while (match := _LIST_ITEM_RE.match(value, position)) is not None:
        numbers.append(float(match.group(1)))
        position = match.end()
    if value[position:].strip():
        raise ValueError(f"cannot read {name}={value!r} of {_describe(element)}")
    return numbers


def _transform(element: ET.Element) -> Affine:
    text = element.get("transform") or ""
    matrix = _IDENTITY
    position = 0
    while text[position:].strip():
        match = _TRANSFORM_RE.match(text, position)
        if match is None:
            raise ValueError(f"cannot read transform {text!r} of {_describe(element)}")
        name, values = match.group(1), _number_list(match.group(2), "transform", element)
        count = len(values)
        if name == "matrix" and count == 6:
            step: Affine = (values[0], values[1], values[2], values[3], values[4], values[5])
        elif name == "translate" and count in (1, 2):
            step = (1.0, 0.0, 0.0, 1.0, values[0], values[1] if count == 2 else 0.0)
        elif name == "scale" and count in (1, 2):
            step = (values[0], 0.0, 0.0, values[1] if count == 2 else values[0], 0.0, 0.0)
        elif name == "rotate" and count in (1, 3):
            cos, sin = math.cos(math.radians(values[0])), math.sin(math.radians(values[0]))
            cx, cy = (values[1], values[2]) if count == 3 else (0.0, 0.0)
            step = (cos, sin, -sin, cos, cx - cos * cx + sin * cy, cy - sin * cx - cos * cy)
        elif name == "skewX" and count == 1:
            step = (1.0, 0.0, math.tan(math.radians(values[0])), 1.0, 0.0, 0.0)
        elif name == "skewY" and count == 1:
            step = (1.0, math.tan(math.radians(values[0])), 0.0, 1.0, 0.0, 0.0)
        else:
            raise ValueError(f"cannot read transform {name}({match.group(2)}) of {_describe(element)}")
        matrix = _compose(matrix, step)
        position = match.end()
    return matrix


# ---- geometry of shapes ---------------------------------------------------------------------------------------


def _arc_steps(radius: float, sweep: float, tolerance: float) -> int:
    """Chords that keep an arc of ``radius`` over ``sweep`` radians within ``tolerance`` of its curve."""

    step = math.pi / 2 if tolerance >= radius else min(math.pi / 2, 2.0 * math.acos(1.0 - tolerance / radius))
    return max(1, math.ceil(abs(sweep) / step))


def _ellipse_points(
    cx: float, cy: float, rx: float, ry: float, phi: float, start: float, sweep: float, tolerance: float
) -> list[Point]:
    """Points along an ellipse from angle ``start`` over ``sweep`` (radians), the first point left out."""

    cos, sin = math.cos(phi), math.sin(phi)
    steps = _arc_steps(max(rx, ry), sweep, tolerance)
    points = []
    for index in range(1, steps + 1):
        angle = start + sweep * index / steps
        x, y = rx * math.cos(angle), ry * math.sin(angle)
        points.append((cos * x - sin * y + cx, sin * x + cos * y + cy))
    return points


def _arc(
    start: Point, rx: float, ry: float, rotation: float, large: bool, sweep_positive: bool, end: Point,
    tolerance: float,
) -> tuple[list[Point], CircleArc | None]:
    """An SVG elliptical arc as points after ``start`` (SVG 1.1 F.6.5, endpoint to centre), and the circular arc
    they sample when its radii are equal (None for an elliptical arc or none: a missing or straight arc)."""

    (x1, y1), (x2, y2) = start, end
    if (x1, y1) == (x2, y2):
        return [], None
    rx, ry = abs(rx), abs(ry)
    if rx == 0.0 or ry == 0.0:
        return [end], None
    phi = math.radians(rotation)
    cos, sin = math.cos(phi), math.sin(phi)
    dx, dy = (x1 - x2) / 2, (y1 - y2) / 2
    x1p, y1p = cos * dx + sin * dy, -sin * dx + cos * dy
    excess = x1p**2 / rx**2 + y1p**2 / ry**2
    if excess > 1.0:
        rx, ry = rx * math.sqrt(excess), ry * math.sqrt(excess)
    numerator = rx**2 * ry**2 - rx**2 * y1p**2 - ry**2 * x1p**2
    denominator = rx**2 * y1p**2 + ry**2 * x1p**2
    coefficient = math.sqrt(max(0.0, numerator / denominator))
    if large == sweep_positive:
        coefficient = -coefficient
    cxp, cyp = coefficient * rx * y1p / ry, -coefficient * ry * x1p / rx
    cx, cy = cos * cxp - sin * cyp + (x1 + x2) / 2, sin * cxp + cos * cyp + (y1 + y2) / 2
    theta = math.atan2((y1p - cyp) / ry, (x1p - cxp) / rx)
    sweep = math.atan2((-y1p - cyp) / ry, (-x1p - cxp) / rx) - theta
    if not sweep_positive and sweep > 0:
        sweep -= 2 * math.pi
    elif sweep_positive and sweep < 0:
        sweep += 2 * math.pi
    points = _ellipse_points(cx, cy, rx, ry, phi, theta, sweep, tolerance)
    points[-1] = end
    return points, (CircleArc((cx, cy), rx, phi + theta, phi + theta + sweep) if rx == ry else None)


def _bezier(control: Sequence[Point], tolerance: float) -> list[Point]:
    """A quadratic or cubic Bezier curve (``control`` from its start) as points after its start."""

    degree = len(control) - 1
    second = max(
        math.hypot(a[0] - 2 * b[0] + c[0], a[1] - 2 * b[1] + c[1])
        for a, b, c in zip(control, control[1:], control[2:])
    )
    # Uniform steps keep a curve within |B''| / (8 n^2) of its chords; |B''| <= degree (degree - 1) * second.
    steps = max(1, math.ceil(math.sqrt(degree * (degree - 1) * second / (8.0 * tolerance))))
    points = []
    for index in range(1, steps + 1):
        t = index / steps
        weights = (
            ((1 - t) ** 2, 2 * (1 - t) * t, t * t)
            if degree == 2
            else ((1 - t) ** 3, 3 * (1 - t) ** 2 * t, 3 * (1 - t) * t * t, t**3)
        )
        points.append(
            (sum(w * p[0] for w, p in zip(weights, control)), sum(w * p[1] for w, p in zip(weights, control)))
        )
    return points


_ARGUMENTS = {"M": 2, "L": 2, "H": 1, "V": 1, "C": 6, "S": 4, "Q": 4, "T": 2, "A": 7, "Z": 0}


def _path_tokens(d: str, element: ET.Element) -> list[str | float]:
    tokens: list[str | float] = []
    position = 0
    while True:
        match = _PATH_TOKEN_RE.match(d, position)
        if match is None:
            break
        command, number = match.groups()
        if command is not None and command.upper() not in _ARGUMENTS:
            raise ValueError(f"unknown path command {command!r} in {_describe(element)}")
        tokens.append(command if command is not None else float(number))
        position = match.end()
    if d[position:].strip():
        raise ValueError(f"cannot read path data at {d[position:position + 20]!r} in {_describe(element)}")
    return tokens


class _Subpath(NamedTuple):
    """A subpath flattened in user space: its points, whether it is closed, and its curves (first and last point
    index, and the circular arc they sample or None)."""

    points: list[Point]
    closed: bool
    curves: list[tuple[int, int, CircleArc | None]]


def _path_subpaths(d: str, element: ET.Element, tolerance: float) -> list[_Subpath]:
    """The subpaths of path data ``d``, flattened."""

    subpaths: list[_Subpath] = []
    points: list[Point] | None = None
    curves: list[tuple[int, int, CircleArc | None]] = []
    current = start = (0.0, 0.0)
    previous_control: Point | None = None  # the last control point of a C/S (cubic) or Q/T (quadratic) command
    previous_kind = ""
    command = ""
    tokens = _path_tokens(d, element)
    index = 0
    while index < len(tokens):
        token = tokens[index]
        if isinstance(token, str):
            command = token
            index += 1
            if command in "Zz":
                if points is None:
                    raise ValueError(f"path closes before it starts in {_describe(element)}")
                subpaths.append(_Subpath(points, True, curves))
                points, curves, current, previous_kind = None, [], start, ""
                continue
            if index >= len(tokens) or isinstance(tokens[index], str):
                raise ValueError(f"path command {command!r} without numbers in {_describe(element)}")
        elif command == "" or command in "Zz":
            raise ValueError(f"path numbers without a command in {_describe(element)}")
        upper = command.upper()
        count = _ARGUMENTS[upper]
        values = tokens[index:index + count]
        if len(values) != count or not all(isinstance(value, float) for value in values):
            raise ValueError(f"path command {command!r} needs {count} numbers in {_describe(element)}")
        index += count
        args = [float(value) for value in values]
        relative = command.islower()
        ox, oy = current if relative else (0.0, 0.0)
        if upper == "M":
            if points is not None:
                subpaths.append(_Subpath(points, False, curves))
            current = start = (args[0] + ox, args[1] + oy)
            points, curves = [current], []
            previous_kind = ""
            command = "l" if relative else "L"
            continue
        if points is None:
            if not subpaths:
                raise ValueError(f"path data must start with a move in {_describe(element)}")
            points = [start]
        kind = ""
        if upper == "L" or upper == "T" and previous_kind != "Q":
            target = (args[0] + ox, args[1] + oy)
            if upper == "T":
                kind, previous_control = "Q", current
            points.append(target)
        elif upper == "H":
            target = (args[0] + ox, current[1])
            points.append(target)
        elif upper == "V":
            target = (current[0], args[0] + oy)
            points.append(target)
        elif upper == "A":
            if args[3] not in (0.0, 1.0) or args[4] not in (0.0, 1.0):
                raise ValueError(f"arc flags must be 0 or 1 in {_describe(element)}")
            target = (args[5] + ox, args[6] + oy)
            arc, circle = _arc(current, args[0], args[1], args[2], args[3] == 1.0, args[4] == 1.0, target, tolerance)
            if arc and args[0] != 0.0 and args[1] != 0.0:  # else none, or a straight line (SVG F.6.2)
                curves.append((len(points) - 1, len(points) - 1 + len(arc), circle))
            points.extend(arc)
        else:
            if upper in "ST":
                reflected = (
                    (2 * current[0] - previous_control[0], 2 * current[1] - previous_control[1])
                    if previous_control is not None and previous_kind == ("C" if upper == "S" else "Q")
                    else current
                )
                given = [(args[i] + ox, args[i + 1] + oy) for i in range(0, count, 2)]
                control = [current, reflected, *given]
            else:
                control = [current, *((args[i] + ox, args[i + 1] + oy) for i in range(0, count, 2))]
            target = control[-1]
            kind, previous_control = ("C" if upper in "CS" else "Q"), control[-2]
            curve = _bezier(control, tolerance)
            curves.append((len(points) - 1, len(points) - 1 + len(curve), None))
            points.extend(curve)
        previous_kind = kind
        current = target
    if points is not None:
        subpaths.append(_Subpath(points, False, curves))
    return [subpath for subpath in subpaths if len(subpath.points) > 1]


def _numbers(element: ET.Element, name: str) -> list[float]:
    return _number_list(element.get(name) or "", name, element)


def _shape_subpaths(element: ET.Element, tag: str, tolerance: float) -> list[_Subpath]:
    def number(name: str) -> float:
        return _single(element, name)

    if tag == "path":
        return _path_subpaths(element.get("d") or "", element, tolerance)
    if tag == "line":
        return [_Subpath([(number("x1"), number("y1")), (number("x2"), number("y2"))], False, [])]
    if tag in ("polyline", "polygon"):
        values = _numbers(element, "points")
        if len(values) % 2:
            raise ValueError(f"odd number of coordinates in {_describe(element)}")
        points = list(zip(values[0::2], values[1::2]))
        return [_Subpath(points, tag == "polygon", [])] if len(points) > 1 else []
    if tag == "rect":
        x, y, width, height = number("x"), number("y"), number("width"), number("height")
        if width <= 0.0 or height <= 0.0:
            return []
        return [_Subpath([(x, y), (x + width, y), (x + width, y + height), (x, y + height)], True, [])]
    cx, cy = number("cx"), number("cy")
    rx, ry = (number("r"), number("r")) if tag == "circle" else (number("rx"), number("ry"))
    if rx <= 0.0 or ry <= 0.0:
        return []
    points = _ellipse_points(cx, cy, rx, ry, 0.0, 0.0, 2 * math.pi, tolerance)
    # The closed outline's points 0 .. n sample the angles 2 pi / n .. 2 pi + 2 pi / n.
    first = 2 * math.pi / len(points)
    circle = CircleArc((cx, cy), rx, first, 2 * math.pi + first) if rx == ry else None
    return [_Subpath(points, True, [(0, len(points), circle)])]


def _canvas_curves(m: Affine, curves: Sequence[tuple[int, int, CircleArc | None]], tolerance: float) -> tuple[Curve, ...]:
    """``curves`` (in user space, sampled within ``tolerance`` of their chords) placed on the canvas by ``m``: a
    circular arc stays one under a similarity (rotation, uniform scale, reflection); the deviation grows by the
    transform's largest stretch."""

    a, b, c, d = m[0], m[1], m[2], m[3]
    squares, det = a * a + b * b + c * c + d * d, a * d - b * c
    stretch = math.sqrt((squares + math.sqrt(max(0.0, squares * squares - 4.0 * det * det))) / 2.0)
    similar = det != 0.0 and abs(a * a + b * b - c * c - d * d) <= 1e-12 * squares and abs(a * c + b * d) <= 1e-12 * squares
    turn, sign = math.atan2(b, a), math.copysign(1.0, det)
    placed = []
    for first, last, circle in curves:
        canvas = (
            CircleArc(_apply(m, circle.centre), circle.radius * math.sqrt(abs(det)), turn + sign * circle.start,
                      turn + sign * circle.end)
            if circle is not None and similar else None
        )
        placed.append(Curve(first, last, tolerance * stretch, canvas))
    return tuple(placed)


# ---- texts ----------------------------------------------------------------------------------------------------


def _runs(element: ET.Element, properties: dict[str, str]) -> list[tuple[str, str]]:
    """The styled runs (text, font-style) of a text or textPath, its tspans read in place."""

    runs = [(element.text or "", properties["font-style"])]
    for child in element:
        tag = _local(child.tag)
        if tag == "tspan":
            for name in ("x", "y", "dx", "dy", "rotate", "textLength"):
                if child.get(name) is not None:
                    raise ValueError(f"cannot read a tspan placed on its own ({name}) in {_describe(element)}")
            inner = _inherit(child, properties)
            if _hidden(child) or inner["visibility"] != properties["visibility"]:
                raise ValueError(f"cannot read a tspan hidden or shown on its own in {_describe(element)}")
            for name in ("font-family", "font-size", "font-weight"):
                if inner[name] != properties[name]:
                    raise ValueError(f"cannot read a tspan with its own {name} in {_describe(element)}")
            runs.extend(_runs(child, inner))
        elif tag not in ("title", "desc"):
            raise ValueError(f"cannot read <{tag}> in {_describe(element)}")
        runs.append((child.tail or "", properties["font-style"]))
    return runs


def _inherit(element: ET.Element, parent: dict[str, str]) -> dict[str, str]:
    properties = dict(parent)
    style = _style(element)
    for name in _INHERITED:
        value = style.get(name, element.get(name))
        if value is not None and value != "inherit":
            properties[name] = value
    return properties


@dataclass(frozen=True)
class _Font:
    family: str
    size: float
    weight: str
    anchor: str
    baseline: str


def _font(element: ET.Element, properties: dict[str, str]) -> _Font:
    anchor = properties["text-anchor"]
    if anchor not in TEXT_ANCHOR_SHARE:
        raise ValueError(f"cannot read text-anchor={anchor!r} of {_describe(element)}")
    return _Font(
        properties["font-family"],
        _length(properties["font-size"], "font-size", element),
        properties["font-weight"],
        anchor,
        properties["dominant-baseline"],
    )


def _straight_text_part(element: ET.Element, runs: tuple[tuple[str, str], ...], font: _Font) -> ConvexPolygon:
    offsets = text_runs_ink_offsets(
        runs, font.family, font.size, dominant_baseline=font.baseline, text_anchor=font.anchor,
        font_weight=font.weight,
    )
    if offsets is None:
        raise ValueError(f"cannot measure {_describe(element)} (its font or dominant-baseline)")
    left, right, top, bottom = offsets
    x, y = _single(element, "x"), _single(element, "y")
    return ((x + left, y + top), (x + right, y + top), (x + right, y + bottom), (x + left, y + bottom))


def _path_glyph_parts(
    text_path: ET.Element, path: ET.Element, runs: tuple[tuple[str, str], ...], font: _Font, scale: float
) -> list[ConvexPolygon]:
    """The glyph boxes of a text along ``path``, in the text's user space."""

    subpaths = _path_subpaths(path.get("d") or "", path, _TEXT_PATH_TOLERANCE / max(scale, 1e-12))
    if len(subpaths) != 1:
        raise ValueError(f"cannot read a text path of {len(subpaths)} subpaths: {_describe(path)}")
    placement = _transform(path)
    flattened, closed, _curves = subpaths[0]
    # A closed path runs on along its closing segment back to its start.
    points = [_apply(placement, point) for point in (flattened + flattened[:1] if closed else flattened)]
    lengths = [0.0]
    for (x1, y1), (x2, y2) in zip(points, points[1:]):
        lengths.append(lengths[-1] + math.hypot(x2 - x1, y2 - y1))
    total = lengths[-1]
    offset_text = text_path.get("startOffset") or "0"
    offset = (
        _length(offset_text[:-1], "startOffset", text_path) / 100.0 * total
        if offset_text.strip().endswith("%")
        else _length(offset_text, "startOffset", text_path)
    )
    # The total advance the anchor aligns: the owner's ink box drawn from its start less the one drawn from its end.
    ends = [
        text_runs_ink_offsets(
            runs, font.family, font.size, dominant_baseline="auto", text_anchor=anchor, font_weight=font.weight
        )
        for anchor in ("start", "end")
    ]
    metrics = get_font_vertical_metrics(font.family, font.weight, "normal")
    shift = None if metrics is None else dominant_baseline_shift_em(font.baseline, metrics)
    if ends[0] is None or ends[1] is None or shift is None:
        raise ValueError(f"cannot measure {_describe(text_path)} (its font or dominant-baseline)")
    advance = ends[0][0] - ends[1][0]
    origin = offset - TEXT_ANCHOR_SHARE[font.anchor] * advance
    down = shift * font.size
    glyphs = text_runs_glyph_outlines(runs, font.family, font.size, font.weight)
    parts: list[ConvexPolygon] = []
    for glyph in range(glyphs.glyph_count):
        first, last = glyphs.glyph_starts[glyph], glyphs.glyph_starts[glyph + 1]
        xs, ys = glyphs.points[first:last, 0], glyphs.points[first:last, 1]
        along = origin + float(glyphs.middles[first])
        if along < -1e-6 or along > total + 1e-6:
            raise ValueError(f"a glyph of {_describe(text_path)} stands past its path's end ({along:.2f} of {total:.2f})")
        segment = min(max(bisect.bisect_right(lengths, along) - 1, 0), len(points) - 2)
        (x1, y1), (x2, y2) = points[segment], points[segment + 1]
        length = lengths[segment + 1] - lengths[segment]
        share = 0.0 if length == 0.0 else (along - lengths[segment]) / length
        tx, ty = ((x2 - x1) / length, (y2 - y1) / length) if length else (1.0, 0.0)
        px, py = x1 + share * (x2 - x1), y1 + share * (y2 - y1)
        # Glyph x along the tangent, glyph y (up from the baseline) against the normal (-ty, tx), which points down.
        parts.append(
            tuple(
                (px + gx * tx - (down - gy) * ty, py + gx * ty + (down - gy) * tx)
                for gx, gy in (
                    (float(xs.min()), float(ys.max())),
                    (float(xs.max()), float(ys.max())),
                    (float(xs.max()), float(ys.min())),
                    (float(xs.min()), float(ys.min())),
                )
            )
        )
    return parts


# ---- the walk -------------------------------------------------------------------------------------------------


class _Reader:
    def __init__(self, root: ET.Element) -> None:
        self.ids = {element.get("id"): element for element in root.iter() if element.get("id")}
        self.parents = {child: parent for parent in root.iter() for child in parent}
        self.texts: list[DrawnText] = []
        self.paints: list[DrawnPaint] = []
        self.tracks: list[_TrackDraft] = []
        self.ordinals: dict[tuple[str, str, str], int] = {}
        self.using: set[str] = set()
        self.order = 0

    def next_order(self) -> int:
        self.order += 1
        return self.order - 1

    def properties_of(self, element: ET.Element) -> dict[str, str]:
        """The presentation properties ``element`` inherits from the document's root down to itself."""

        properties = dict(_INITIAL)
        for node in self.chain(element):
            properties = _inherit(node, properties)
        return properties

    def clip_area(self, value: str, matrix: Affine, element: ET.Element) -> ClipArea:
        """The areas of the clip path ``value`` (``url(#id)``) on ``element``, whose user space ``matrix`` places
        on the canvas (clipPathUnits="userSpaceOnUse", the default)."""

        match = re.fullmatch(r"\s*url\(\s*#([^)\s]+)\s*\)\s*", value)
        clip_path = self.ids.get(match.group(1)) if match else None
        if clip_path is None or _local(clip_path.tag) != "clipPath":
            raise ValueError(f"cannot read clip-path={value!r} of {_describe(element)}")
        if clip_path.get("clipPathUnits", "userSpaceOnUse") != "userSpaceOnUse":
            raise ValueError(f"cannot read a clip path in object bounding box units: {_describe(clip_path)}")
        own = _own(clip_path, "clip-path")
        if own is not None and own.strip() != "none":
            raise ValueError(f"cannot read a clip path that is clipped itself: {_describe(clip_path)}")
        placement = _compose(matrix, _transform(clip_path))
        areas: list[Area] = []
        for child in clip_path:
            tag = _local(child.tag)
            if tag in ("title", "desc") or _hidden(child):
                continue
            if tag not in _SHAPES:
                raise ValueError(f"cannot read <{tag}> in a clip path: {_describe(child)}")
            child_clip = _own(child, "clip-path")
            if child_clip is not None and child_clip.strip() != "none":
                raise ValueError(f"cannot read a clipped child of a clip path: {_describe(child)}")
            properties = self.properties_of(child)
            if not _shown(properties, child):
                continue
            child_placement = _compose(placement, _transform(child))
            tolerance = _PAINT_TOLERANCE / max(_mean_scale(child_placement), 1e-12)
            subpaths = _shape_subpaths(child, tag, tolerance)
            outlines = tuple(
                tuple(_apply(child_placement, point) for point in subpath.points + subpath.points[:1])
                for subpath in subpaths
            )
            if outlines:
                curves = tuple(_canvas_curves(child_placement, subpath.curves, tolerance) for subpath in subpaths)
                areas.append(Area(outlines, curves, _choice(properties, "clip-rule", _FILL_RULES, child)))
        return tuple(areas)

    def identity(self, record: Literal["text", "paint"], kind: str, base: str) -> str:
        """``base``, with "#n" for the n-th (n >= 2) text, or paint, of one kind with that base."""

        count = self.ordinals.get((record, kind, base), 0) + 1
        self.ordinals[(record, kind, base)] = count
        return base if count == 1 else f"{base}#{count}"

    def chain(self, element: ET.Element) -> list[ET.Element]:
        """``element`` and its ancestors, the root first."""

        chain = [element]
        while chain[-1] in self.parents:
            chain.append(self.parents[chain[-1]])
        return chain[::-1]

    def drawn_in_place(self, element: ET.Element) -> Affine | None:
        """Where ``element``'s parent places it (its ancestors' transforms composed) when it is drawn where it
        stands, else None."""

        matrix, properties = _IDENTITY, dict(_INITIAL)
        chain = self.chain(element)
        for node in chain:
            if _local(node.tag) in _NOT_DRAWN or _hidden(node):
                return None
            properties = _inherit(node, properties)
            if node is not element:
                matrix = _compose(matrix, _transform(node))
        return matrix if _shown(properties, element) else None

    def enter(self, element: ET.Element, scope: _Scope, matrix: Affine) -> _Scope:
        get = element.get
        marker, base = scope.marker, scope.base
        track, slot_id, record_index = scope.track, scope.slot_id, scope.record_index
        nearest_id = get("id") or scope.nearest_id
        clip_value = _own(element, "clip-path")
        clip = scope.clip
        if clip_value is not None and clip_value.strip() != "none":
            clip = (*clip, self.clip_area(clip_value, matrix, element))
        own_opacity = _own(element, "opacity")
        opacity = scope.opacity * (1.0 if own_opacity is None else _opacity(own_opacity, "opacity", element))
        if get("data-gbdraw-record-index") is not None:
            record_index = int(get("data-gbdraw-record-index") or "")
        slot = get("data-gbdraw-slot-id")
        if slot is not None:
            renderer = get("data-gbdraw-slot-renderer")
            if renderer is None:
                raise ValueError(f"a slot without data-gbdraw-slot-renderer: {_describe(element)}")
            track, slot_id = len(self.tracks), slot
            self.tracks.append(_TrackDraft(slot, renderer, record_index, [], []))
            marker, base = ("ticks" if renderer == "ticks" else "slot"), slot
        role = get("data-gbdraw-role")
        if role in _DEFINITION_ROLES:
            marker, base = "definition", f"definition:{get('data-gbdraw-record-id') or nearest_id}"
        if role == "plot-title" or get("id") == "plot_title":
            marker, base = "title", "title"
        if get("data-gbdraw-composition-role") == "legend" or get("id") == "legend":
            marker, base = "legend", "legend"
        if marker == "legend" and get("data-legend-key") is not None:
            base = get("data-legend-key") or ""
        if get("id") == "length_bar":
            marker, base = "length-bar", "length_bar"
        if _AXIS_ID_RE.fullmatch(get("id") or ""):
            marker, base = "axis", get("id") or ""
        mark = get("data-gbdraw-annotation-mark")
        if mark is not None:
            marker = _ANNOTATION_MARKERS.get(mark, "annotation-item")
            base = get("id") or get("data-gbdraw-annotation-id") or nearest_id
        if get("data-gbdraw-region-label-for") is not None:
            marker, base = "region-label", get("data-gbdraw-region-label-for") or ""
        if get("data-gbdraw-feature-id") is not None:
            marker, base = "feature", get("data-gbdraw-feature-id") or ""
        return _Scope(marker, base, nearest_id, track, slot_id, record_index, clip, opacity)

    def walk(self, element: ET.Element, matrix: Affine, properties: dict[str, str], scope: _Scope) -> None:
        tag = _local(element.tag)
        if tag == "style" and (element.text or "").strip():
            raise ValueError(f"cannot apply a style sheet: {_describe(element)}")
        if tag in _NOT_DRAWN or _hidden(element):
            return
        if tag == "svg" and element in self.parents:
            raise ValueError(f"cannot read a nested <svg>: {_describe(element)}")
        for name in _UNREAD_PROPERTIES:
            value = _own(element, name)
            if value is not None and value.strip() != "none":
                raise ValueError(f"cannot read {name}={value!r} of {_describe(element)}")
        if "transform" in _style(element):
            raise ValueError(f"cannot read a transform given in style: {_describe(element)}")
        matrix = _compose(matrix, _transform(element))
        properties = _inherit(element, properties)
        scope = self.enter(element, scope, matrix)
        if tag in ("svg", "g"):
            for child in element:
                self.walk(child, matrix, properties, scope)
        elif tag == "text":
            self.read_text(element, matrix, properties, scope)
        elif tag in _SHAPES:
            self.read_shape(element, tag, matrix, properties, scope)
        elif tag == "use":
            self.read_use(element, matrix, properties, scope)
        else:
            raise ValueError(f"cannot read <{tag}>: {_describe(element)}")

    def read_use(self, element: ET.Element, matrix: Affine, properties: dict[str, str], scope: _Scope) -> None:
        reference = element.get(_XLINK_HREF) or element.get("href") or ""
        target = self.ids.get(reference[1:]) if reference.startswith("#") else None
        if target is None:
            raise ValueError(f"a <use> of nothing: {_describe(element)}")
        if _local(target.tag) == "symbol":
            raise ValueError(f"cannot read a <use> of a <symbol>: {_describe(element)}")
        placed = _compose(matrix, (1.0, 0.0, 0.0, 1.0, _single(element, "x"), _single(element, "y")))
        if _local(target.tag) == "text":
            in_place = self.drawn_in_place(target)
            if in_place is not None and all(abs(a - b) <= 1e-9 for a, b in zip(in_place, placed)):
                return  # a halo: the text is read where it is drawn
        if reference in self.using:
            raise ValueError(f"a <use> that uses itself: {_describe(element)}")
        self.using.add(reference)
        self.walk(target, placed, properties, scope)
        self.using.discard(reference)

    def add_text(self, kind: TextKind, base: str, text: str, parts: Sequence[ConvexPolygon], on_path: bool,
                 scope: _Scope, opacity: float) -> None:
        drawn = DrawnText(kind, self.identity("text", kind, base), text, tuple(parts), on_path, scope.slot_id,
                          scope.record_index, scope.clip, base, self.next_order(), opacity)
        self.texts.append(drawn)
        if scope.track is not None:
            self.tracks[scope.track].texts.append(drawn)

    def read_text(self, element: ET.Element, matrix: Affine, properties: dict[str, str], scope: _Scope) -> None:
        for name in ("dx", "dy", "rotate", "textLength"):
            if element.get(name) is not None:
                raise ValueError(f"cannot read {name} of {_describe(element)}")
        if _colour(properties, "stroke", element) != "none":
            raise ValueError(f"cannot read a stroked text: {_describe(element)}")
        opacity = (
            0.0 if _colour(properties, "fill", element) == "none"
            else scope.opacity * _opacity(properties["fill-opacity"], "fill-opacity", element)
        )
        if opacity <= 0.0:
            return  # draws no ink
        label = element.get("data-label-feature-id")
        kind: TextKind = "feature-label" if label else _TEXT_KIND.get(scope.marker, "unmarked")
        base = label or (scope.base if kind != "unmarked" else scope.nearest_id)
        text_paths = [child for child in element if _local(child.tag) == "textPath"]
        if not text_paths:
            runs = tuple(_runs(element, properties))
            drawn = "".join(text for text, _style in collapse_runs_white_space(runs))
            if drawn and _shown(properties, element):
                part = _straight_text_part(element, runs, _font(element, properties))
                self.add_text(
                    kind, base, drawn, [tuple(_apply(matrix, point) for point in part)], False, scope, opacity
                )
            return
        others = [child for child in element if _local(child.tag) not in ("textPath", "title", "desc")]
        loose = (element.text or "") + "".join(child.tail or "" for child in element)
        if len(text_paths) != 1 or others or loose.strip():
            raise ValueError(f"cannot read text beside its <textPath> in {_describe(element)}")
        text_path = text_paths[0]
        if _hidden(text_path):
            return
        path_properties = _inherit(text_path, properties)
        runs = tuple(_runs(text_path, path_properties))
        drawn = "".join(text for text, _style in collapse_runs_white_space(runs))
        if not drawn or not _shown(path_properties, text_path):
            return
        reference = text_path.get(_XLINK_HREF) or text_path.get("href") or ""
        path = self.ids.get(reference[1:]) if reference.startswith("#") else None
        if path is None or _local(path.tag) != "path":
            raise ValueError(f"a <textPath> without its path: {_describe(text_path)}")
        parts = _path_glyph_parts(text_path, path, runs, _font(text_path, path_properties), _mean_scale(matrix))
        self.add_text(kind, base, drawn, [tuple(_apply(matrix, point) for point in part) for part in parts], True,
                      scope, opacity)

    def read_shape(self, element: ET.Element, tag: str, matrix: Affine, properties: dict[str, str],
                   scope: _Scope) -> None:
        if not _shown(properties, element):
            return
        fill = _colour(properties, "fill", element)
        fill_opacity = (
            0.0 if tag == "line" or fill == "none"
            else scope.opacity * _opacity(properties["fill-opacity"], "fill-opacity", element)
        )
        stroke = _colour(properties, "stroke", element)
        stroke_width = _length(properties["stroke-width"], "stroke-width", element)
        stroke_opacity = (
            0.0 if stroke == "none" or stroke_width <= 0.0
            else scope.opacity * _opacity(properties["stroke-opacity"], "stroke-opacity", element)
        )
        stroke_px = stroke_width * _mean_scale(matrix) if stroke_opacity > 0.0 else 0.0
        if stroke_opacity <= 0.0:
            stroke_opacity = 0.0
        if fill_opacity <= 0.0 and stroke_px <= 0.0:
            return  # paints nothing (a text's path, an empty backdrop)
        if stroke_px > 0.0 and properties["stroke-dasharray"].strip() != "none":
            raise ValueError(f"cannot read a dashed stroke: {_describe(element)}")
        tolerance = _PAINT_TOLERANCE / max(_mean_scale(matrix), 1e-12)
        subpaths = _shape_subpaths(element, tag, tolerance)
        if not subpaths:
            return
        outlines = tuple(
            tuple(_apply(matrix, point) for point in (points + points[:1] if closed else points))
            for points, closed, _curves in subpaths
        )
        miterlimit = _length(properties["stroke-miterlimit"], "stroke-miterlimit", element)
        if miterlimit < 1.0:
            raise ValueError(f"cannot read stroke-miterlimit below 1 of {_describe(element)}")
        feature = element.get("data-gbdraw-feature-id")
        label = element.get("data-label-feature-id")
        kind: PaintKind
        if feature:
            kind, base = "feature", feature
        elif label:
            # gbdraw writes aria-hidden="true" only on a label's decorations (halo, underline casing, box).
            leader = tag in ("line", "polyline") and element.get("aria-hidden") != "true"
            kind, base = ("leader" if leader else "label-backing"), label
        else:
            kind = _PAINT_KIND.get(scope.marker, "other")
            base = scope.base if kind != "other" else scope.nearest_id
        drawn = DrawnPaint(
            kind, self.identity("paint", kind, base), outlines,
            tuple(_canvas_curves(matrix, subpath.curves, tolerance) for subpath in subpaths), stroke_px, scope.slot_id,
            scope.record_index, scope.clip, base, self.next_order(), tuple(subpath.closed for subpath in subpaths),
            fill_opacity,
            fill.startswith("url("), _choice(properties, "fill-rule", _FILL_RULES, element), stroke_opacity,
            _choice(properties, "stroke-linecap", _LINE_CAPS, element),
            _choice(properties, "stroke-linejoin", _LINE_JOINS, element), miterlimit,
        )
        self.paints.append(drawn)
        if scope.track is not None:
            self.tracks[scope.track].paints.append(drawn)


def _frame(root: ET.Element) -> ConvexPolygon:
    view_box = root.get("viewBox")
    if view_box is not None:
        values = _numbers(root, "viewBox")
        if len(values) != 4:
            raise ValueError(f"cannot read viewBox={view_box!r}")
        x, y, width, height = values
    else:
        width_text, height_text = root.get("width"), root.get("height")
        if width_text is None or height_text is None:
            raise ValueError("a figure without a viewBox, width or height")
        x, y = 0.0, 0.0
        width, height = _length(width_text, "width", root), _length(height_text, "height", root)
    return ((x, y), (x + width, y), (x + width, y + height), (x, y + height))


def read_figure(svg: Path | str) -> DrawnFigure:
    """What the figure ``svg`` (a file, or SVG text) draws: its frame, texts, paints and tracks, in canvas px.

    Raises ``ValueError`` naming the element for anything it cannot read exactly.
    """

    root = ET.parse(svg).getroot() if isinstance(svg, Path) else ET.fromstring(svg)
    if root.tag != f"{_SVG_NS}svg":
        raise ValueError(f"not an SVG document: <{root.tag}>")
    if root.get("transform"):
        raise ValueError("cannot read a transform on the root <svg>")
    reader = _Reader(root)
    reader.walk(root, _IDENTITY, dict(_INITIAL), _Scope("none", "figure", "figure", None, None, None, (), 1.0))
    return DrawnFigure(
        frame=_frame(root),
        texts=tuple(reader.texts),
        paints=tuple(reader.paints),
        tracks=tuple(
            DrawnTrack(track.slot_id, track.renderer, track.record_index, tuple(track.paints), tuple(track.texts))
            for track in reader.tracks
        ),
    )


__all__ = [
    "Area",
    "CircleArc",
    "Curve",
    "ClipArea",
    "ConvexPolygon",
    "DrawnFigure",
    "DrawnPaint",
    "DrawnText",
    "DrawnTrack",
    "FillRule",
    "LineCap",
    "LineJoin",
    "PaintKind",
    "Point",
    "TextKind",
    "overlap_depth",
    "read_figure",
]
