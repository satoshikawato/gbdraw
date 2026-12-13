"""The reader of a drawn figure (``tests.utils.svg_figure``) reads what a renderer draws, where it draws it.

Each hand-written figure pins one rule; its expected numbers are worked out here by hand or from gbdraw's text
measurement owner, never from the reader's own helpers. Two real renders then check invariants that hold whatever
the numbers are.
"""

from __future__ import annotations

import math
import time
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import pytest

from gbdraw.core.text import dominant_baseline_shift_em, get_font_vertical_metrics, text_ink, text_ink_offsets
from tests.utils.cli_in_process import run_gbdraw
from tests.utils.svg_figure import _PAINT_TOLERANCE, Area, ConvexPolygon, Curve, DrawnFigure, read_figure

REPO_ROOT = Path(__file__).resolve().parents[1]
MAJANI_ORTHOGROUP = REPO_ROOT / "examples" / "majani_orthogroup.svg"
HMMTDNA = REPO_ROOT / "tests" / "test_inputs" / "HmmtDNA.gbk"
SANS = "'Liberation Sans', 'Arial', 'Helvetica', 'Nimbus Sans L', sans-serif"
SVG_NS = "http://www.w3.org/2000/svg"


def _figure(body: str) -> DrawnFigure:
    return read_figure(
        f'<svg xmlns="{SVG_NS}" xmlns:xlink="http://www.w3.org/1999/xlink" width="400" height="300">{body}</svg>'
    )


def _close(actual: tuple[tuple[float, float], ...], expected: list[tuple[float, float]], tolerance: float) -> bool:
    return len(actual) == len(expected) and all(
        math.hypot(ax - ex, ay - ey) <= tolerance for (ax, ay), (ex, ey) in zip(actual, expected)
    )


def test_nested_transforms_compose_from_the_element_outwards() -> None:
    figure = _figure(
        '<g transform="translate(10,20)"><g transform="rotate(90, 5, 5) scale(2)">'
        '<g transform="matrix(1,0,0,1,3,4)"><rect x="0" y="0" width="1" height="1" fill="black" stroke="black" '
        'stroke-width="1"/></g></g></g>'
    )
    # (0,0) -> matrix: (3,4) -> scale 2: (6,8) -> rotate 90 about (5,5): (5-3, 5+1) = (2,6) -> translate: (12,26).
    # (1,0) -> (4,4) -> (8,8) -> (5-3, 5+3) = (2,8) -> (12,28); (1,1) -> (4,5) -> (8,10) -> (0,8) -> (10,28);
    # (0,1) -> (3,5) -> (6,10) -> (0,6) -> (10,26).
    (paint,) = figure.paints
    assert _close(paint.outlines[0], [(12, 26), (12, 28), (10, 28), (10, 26), (12, 26)], 1e-9)
    # The stroke is drawn twice as wide: the scale 2 (rotation and translation keep lengths).
    assert (paint.kind, paint.identity, paint.filled, paint.stroke_px) == ("other", "figure", True, pytest.approx(2.0))


def test_hidden_subtrees_and_defs_are_not_read_but_a_use_draws_its_reference_in_place() -> None:
    figure = _figure(
        '<defs><path id="tick" d="M 0,0 L 10,0" fill="none" stroke="black"/></defs>'
        f'<g display="none"><rect width="5" height="5"/><text font-family="{SANS}" font-size="10">gone</text></g>'
        f'<g visibility="hidden"><rect width="5" height="5"/></g><g opacity="0"><rect width="5" height="5"/></g>'
        '<use xlink:href="#tick" x="5" y="7"/>'
    )
    assert figure.texts == ()
    (paint,) = figure.paints
    assert _close(paint.outlines[0], [(5, 7), (15, 7)], 1e-9)
    assert (paint.filled, paint.stroke_px) == (False, 1.0)


def test_a_halo_use_of_a_drawn_text_does_not_read_the_text_twice() -> None:
    figure = _figure(
        f'<use href="#label" stroke="white" stroke-width="3"/>'
        f'<text id="label" x="20" y="40" font-family="{SANS}" font-size="10">halo</text>'
    )
    assert [text.text for text in figure.texts] == ["halo"]


def test_a_use_of_a_drawn_text_at_the_same_place_adds_nothing_and_elsewhere_reads_it_again() -> None:
    font = f'font-family="{SANS}" font-size="10"'
    # The text's parent places it by translate(5,5); a use with transform="translate(5,5)" places it there too.
    same = _figure(
        f'<g transform="translate(5,5)"><text id="t" x="10" y="20" {font}>AB</text></g>'
        '<use href="#t" transform="translate(5,5)" stroke="white"/>'
    )
    assert [(text.identity, text.text) for text in same.texts] == [("t", "AB")]
    moved = _figure(f'<text id="t" x="10" y="20" {font}>AB</text><use href="#t" x="100" y="100"/>')
    assert [(text.identity, text.text) for text in moved.texts] == [("t", "AB"), ("t#2", "AB")]
    first, second = (text.parts[0] for text in moved.texts)
    assert _close(second, [(x + 100, y + 100) for x, y in first], 1e-9)


def test_visibility_is_inherited_and_a_child_may_show_itself_under_a_hidden_parent() -> None:
    font = f'font-family="{SANS}" font-size="10"'
    figure = _figure(
        '<g visibility="hidden"><rect id="shown" visibility="visible" x="1" width="5" height="5"/>'
        f'<rect id="hidden" width="5" height="5"/><text {font}>gone</text>'
        f'<text visibility="visible" {font}>kept</text></g>'
        # display="none" removes the whole subtree; a child's visibility cannot bring it back.
        '<g display="none"><rect visibility="visible" width="5" height="5"/></g>'
        '<rect style="visibility: collapse" width="5" height="5"/>'
    )
    assert [paint.identity for paint in figure.paints] == ["shown"]
    assert [text.text for text in figure.texts] == ["kept"]


def test_clipped_texts_and_paints_say_so() -> None:
    font = f'font-family="{SANS}" font-size="10"'
    figure = _figure(
        '<defs><clipPath id="c"><rect width="3" height="3"/></clipPath>'
        '<rect id="r" width="5" height="5" fill="red"/></defs>'
        f'<g clip-path="url(#c)"><g><rect id="inner" width="5" height="5"/><text {font}>in</text></g></g>'
        f'<rect id="free" width="5" height="5"/><text {font}>out</text>'
        '<use href="#r" clip-path="url(#c)"/><rect id="none" clip-path="none" width="5" height="5"/>'
    )
    square = (Area((((0.0, 0.0), (3.0, 0.0), (3.0, 3.0), (0.0, 3.0), (0.0, 0.0)),), ((),), "nonzero"),)
    assert [(paint.identity, paint.clip) for paint in figure.paints] == [
        ("inner", (square,)), ("free", ()), ("r", (square,)), ("none", ()),
    ]
    assert [(text.text, text.clip) for text in figure.texts] == [("in", (square,)), ("out", ())]


def _rect_outline(x0: float, y0: float, x1: float, y1: float) -> tuple[tuple[float, float], ...]:
    return ((x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0))


def test_clip_paths_compose_ancestor_first_in_the_user_space_of_the_element_that_names_them() -> None:
    # The group's clip is in the group's user space (translate(10,20)); the rect's clip is in the rect's own
    # (translate(10,20) scale(2)), moved by the clip path's transform and then its child's: a point (x, y) of the
    # child lands at (10 + 2 (x + 1), 20 + 2 (y + 1)). The clip path's clip-rule is inherited by its children; a
    # clip path with two children lets through their union.
    figure = _figure(
        '<defs><clipPath id="a"><rect width="5" height="5"/></clipPath>'
        '<clipPath id="b" transform="translate(1,0)" clip-rule="evenodd">'
        '<rect transform="translate(0,1)" width="2" height="2"/><rect x="3" width="1" height="1" clip-rule="nonzero"/>'
        '</clipPath></defs>'
        '<g clip-path="url(#a)" transform="translate(10,20)"><rect id="r" clip-path="url(#b)" transform="scale(2)"'
        ' width="9" height="9"/></g>'
    )
    (paint,) = figure.paints
    assert paint.clip == (
        (Area((_rect_outline(10, 20, 15, 25),), ((),), "nonzero"),),
        (
            Area((_rect_outline(12, 22, 16, 26),), ((),), "evenodd"),
            Area((_rect_outline(18, 20, 20, 22),), ((),), "nonzero"),
        ),
    )


def test_one_drawing_order_runs_across_texts_and_paints_and_a_use_takes_its_own_place() -> None:
    font = f'font-family="{SANS}" font-size="10"'
    figure = _figure(
        f'<defs><rect id="d" width="1" height="1"/></defs><rect id="a" width="1" height="1"/>'
        f'<text id="t" x="10" y="20" {font}>AB</text><rect id="b" width="1" height="1"/>'
        '<use href="#d"/><use href="#t" x="100" y="100"/><rect id="c" width="1" height="1"/>'
    )
    assert [(paint.identity, paint.order) for paint in figure.paints] == [("a", 0), ("b", 2), ("d", 3), ("c", 5)]
    assert [text.order for text in figure.texts] == [1, 4]


def test_opacity_multiplies_down_the_tree_into_fill_stroke_and_text_opacity() -> None:
    font = f'font-family="{SANS}" font-size="10"'
    figure = _figure(
        '<g opacity="0.5" fill-opacity="0.8">'
        '<rect opacity="0.5" stroke="black" stroke-opacity="0.4" width="1" height="1"/>'
        f'<text {font} fill-opacity="0.6">t</text><text {font} opacity="0">gone</text>'
        '<rect fill="none" stroke="black" width="1" height="1"/><line x2="5" stroke="black"/>'
        '<rect fill="url(#g)" width="1" height="1"/></g>'
    )
    assert [
        (paint.fill_opacity, paint.stroke_opacity, paint.filled, paint.fill_server) for paint in figure.paints
    ] == [
        (pytest.approx(0.5 * 0.5 * 0.8), pytest.approx(0.5 * 0.5 * 0.4), True, False),
        (0.0, 0.5, False, False),
        (0.0, 0.5, False, False),
        (pytest.approx(0.5 * 0.8), 0.0, True, True),
    ]
    assert [(text.text, text.opacity) for text in figure.texts] == [("t", pytest.approx(0.5 * 0.6))]


def test_fill_rule_is_inherited_and_an_own_value_wins() -> None:
    figure = _figure(
        '<g style="fill-rule: evenodd"><rect id="inherits" width="1" height="1"/>'
        '<rect id="own" fill-rule="nonzero" width="1" height="1"/></g><rect id="initial" width="1" height="1"/>'
    )
    assert [(paint.identity, paint.fill_rule) for paint in figure.paints] == [
        ("inherits", "evenodd"), ("own", "nonzero"), ("initial", "nonzero"),
    ]


def test_each_subpath_says_whether_it_is_closed() -> None:
    figure = _figure(
        '<path id="p" d="M 0,0 L 5,0 L 5,5 Z M 10,10 L 20,10" stroke="black" fill="none"/>'
        '<rect id="r" width="1" height="1" fill="black"/><line id="l" x2="5" stroke="black"/>'
        '<polyline id="pl" points="0,0 5,0 5,5" stroke="black" fill="none"/>'
        '<polygon id="pg" points="0,0 5,0 5,5" fill="black"/>'
    )
    assert [(paint.identity, paint.closed) for paint in figure.paints] == [
        ("p", (True, False)), ("r", (True,)), ("l", (False,)), ("pl", (False,)), ("pg", (True,)),
    ]
    closed_path = figure.paints[0].outlines[0]
    assert closed_path[0] == closed_path[-1] == (0.0, 0.0)
    assert figure.paints[2].outlines == (((0.0, 0.0), (5.0, 0.0)),)


def _samples_its_circle(outline: tuple[tuple[float, float], ...], curve: Curve) -> bool:
    """Whether the outline's points ``first`` .. ``last`` lie on ``curve.circle`` at evenly spaced angles from its
    start to its end."""

    assert curve.circle is not None
    (cx, cy), radius, start, end = curve.circle.centre, curve.circle.radius, curve.circle.start, curve.circle.end
    steps = curve.last - curve.first
    expected = [
        (cx + radius * math.cos(start + (end - start) * i / steps), cy + radius * math.sin(start + (end - start) * i / steps))
        for i in range(steps + 1)
    ]
    return _close(outline[curve.first:curve.last + 1], expected, 1e-9)


def test_a_circular_arc_keeps_its_circle_on_the_canvas_under_a_similarity_and_its_deviation_grows_by_the_stretch() -> None:
    # The reader samples in user space within 0.25 px over the transform's mean scale; on the canvas a chord then
    # lies within that times the transform's largest stretch of its curve.
    figure = _figure(
        '<circle id="turned" cx="10" cy="20" r="5" fill="black" transform="translate(100,50) rotate(30) scale(2)"/>'
        '<circle id="mirrored" cx="10" cy="20" r="5" fill="black" transform="scale(-1,1)"/>'
        '<path id="arc" d="M 0,0 A 5,5 0 0 1 10,0 L 10,10" stroke="black" fill="none" transform="rotate(-45)"/>'
        '<circle id="squashed" cx="10" cy="20" r="5" fill="black" transform="scale(2,1)"/>'
        '<path id="ellipse" d="M 0,0 A 5,3 0 0 1 10,0" stroke="black" fill="none"/>'
        '<path id="bezier" d="M 0,0 C 0,10 10,10 10,0 L 20,0" stroke="black" fill="none"/>'
    )
    paints = {paint.identity: paint for paint in figure.paints}
    turn = math.radians(30)
    centre = (100 + 2 * (10 * math.cos(turn) - 20 * math.sin(turn)), 50 + 2 * (10 * math.sin(turn) + 20 * math.cos(turn)))
    for identity, radius, at in [("turned", 10.0, centre), ("mirrored", 5.0, (-10.0, 20.0))]:
        ((curve,),) = paints[identity].curves
        assert curve.circle is not None and curve.circle.radius == pytest.approx(radius, abs=1e-12)
        assert curve.circle.centre == pytest.approx(at, abs=1e-12)
        assert (curve.first, curve.last) == (0, len(paints[identity].outlines[0]) - 1)
        assert curve.deviation == pytest.approx(_PAINT_TOLERANCE, abs=1e-12)
        assert _samples_its_circle(paints[identity].outlines[0], curve)
    # An arc inside a path is one curve over its own points; the straight segment after it is none.
    ((curve,),) = paints["arc"].curves
    assert curve.first == 0 and curve.last == len(paints["arc"].outlines[0]) - 2
    assert curve.circle is not None and curve.circle.radius == pytest.approx(5.0, abs=1e-12)
    assert _samples_its_circle(paints["arc"].outlines[0], curve)
    # A circle stretched unevenly, an elliptical arc and a Bezier curve keep only their deviation.
    for identity, stretch in [("squashed", 2.0 / math.sqrt(2.0)), ("ellipse", 1.0), ("bezier", 1.0)]:
        ((curve,),) = paints[identity].curves
        assert curve.circle is None
        assert curve.deviation == pytest.approx(_PAINT_TOLERANCE * stretch, abs=1e-12)
    assert paints["bezier"].curves[0][0].last == len(paints["bezier"].outlines[0]) - 2


def test_caps_joins_and_the_miter_limit_are_read_and_inherited() -> None:
    figure = _figure(
        '<g stroke-linecap="round" stroke-miterlimit="2.5">'
        '<polyline id="a" points="0,0 5,0 5,5" stroke="black" fill="none" stroke-linejoin="bevel"/>'
        '<polyline id="b" points="0,0 5,0 5,5" stroke="black" fill="none" style="stroke-linecap: square"/></g>'
        '<polyline id="c" points="0,0 5,0 5,5" stroke="black" fill="none"/>'
    )
    assert [(paint.identity, paint.linecap, paint.linejoin, paint.miterlimit) for paint in figure.paints] == [
        ("a", "round", "bevel", 2.5), ("b", "square", "miter", 2.5), ("c", "butt", "miter", 4.0),
    ]


def test_skew_transforms_shear_along_their_axis() -> None:
    figure = _figure('<rect transform="skewX(30) skewY(45)" x="2" y="10" width="4" height="6" fill="black"/>')
    # skewY(45) first: (x, y + x tan 45) = (x, x + y); then skewX(30): (x + y' tan 30, y').
    t30 = math.tan(math.radians(30))
    expected = []
    for x, y in ((2, 10), (6, 10), (6, 16), (2, 16), (2, 10)):
        y_skewed = y + x
        expected.append((x + y_skewed * t30, y_skewed))
    (paint,) = figure.paints
    assert _close(paint.outlines[0], expected, 1e-9)


def test_a_straight_text_is_its_measured_ink_box_moved_by_its_transform() -> None:
    figure = _figure(
        f'<g transform="translate(100,50) rotate(30)"><text x="5" y="6" font-family="{SANS}" font-size="12" '
        'text-anchor="middle" dominant-baseline="central">Gbdraw</text></g>'
    )
    offsets = text_ink_offsets("Gbdraw", SANS, 12.0, dominant_baseline="central", text_anchor="middle")
    assert offsets is not None
    left, right, top, bottom = offsets
    cos, sin = math.cos(math.radians(30)), math.sin(math.radians(30))
    expected = [
        (x * cos - y * sin + 100, x * sin + y * cos + 50)
        for x, y in ((5 + left, 6 + top), (5 + right, 6 + top), (5 + right, 6 + bottom), (5 + left, 6 + bottom))
    ]
    (text,) = figure.texts
    assert (text.text, text.on_path, len(text.parts)) == ("Gbdraw", False, 1)
    assert _close(text.parts[0], expected, 1e-9)


def test_a_text_on_a_half_circle_stands_each_glyph_on_the_circle_turned_to_its_tangent() -> None:
    radius, size = 100.0, 20.0
    figure = _figure(
        f'<g transform="translate(200,150)"><path id="arc" d="M -100,0 A 100,100 0 0 1 100,0" fill="none" '
        'stroke="none"/><text data-label-feature-id="f1"><textPath xlink:href="#arc" startOffset="50%" '
        f'text-anchor="middle" font-family="{SANS}" font-size="{size}">HHH</textPath></text></g>'
    )
    glyph = text_ink("H", SANS)
    word = text_ink("HHH", SANS)
    assert glyph is not None and word is not None
    # "H" has no kerning with itself, so the glyphs stand one advance apart.
    assert word.advance == pytest.approx(3 * glyph.advance)
    advance = glyph.advance * size
    total = 3 * advance
    # The glyph's ink box around the middle of its advance: x along the path, y up from the baseline.
    box = [
        (glyph.left * size - advance / 2, glyph.top * size),
        (glyph.right * size - advance / 2, glyph.top * size),
        (glyph.right * size - advance / 2, glyph.bottom * size),
        (glyph.left * size - advance / 2, glyph.bottom * size),
    ]
    expected: list[list[tuple[float, float]]] = []
    for index in range(3):
        # startOffset 50 % of the arc (pi R), less half the advance (text-anchor middle), plus the glyph's middle.
        along = math.pi * radius / 2 - total / 2 + (index + 0.5) * advance
        # The arc runs from angle pi through 3 pi / 2 (the top) to 2 pi, with the y axis pointing down.
        theta = math.pi + along / radius
        px, py = radius * math.cos(theta), radius * math.sin(theta)
        tx, ty = -math.sin(theta), math.cos(theta)
        nx, ny = -ty, tx  # the normal on the side the y axis points to: the centre
        expected.append([(200 + px + gx * tx - gy * nx, 150 + py + gx * ty - gy * ny) for gx, gy in box])
    (text,) = figure.texts
    assert (text.kind, text.identity, text.text, text.on_path) == ("feature-label", "f1", "HHH", True)
    for part, corners in zip(text.parts, expected, strict=True):
        assert _close(part, corners, 0.02), (part, corners)
    # The middle glyph stands at the top of the circle, upright.
    middle = text.parts[1]
    assert sum(x for x, _ in middle) / 4 == pytest.approx(200.0, abs=0.02)
    assert max(y for _, y in middle) == pytest.approx(150 - radius - glyph.bottom * size, abs=0.02)


def _glyph_on_line(char: str, size: float, start: tuple[float, float], along: float, down: float) -> list[tuple[float, float]]:
    """The ink box of glyph ``char`` standing with its advance middle ``along`` a horizontal line from ``start``,
    moved ``down`` px below the line (the baseline shift)."""

    glyph = text_ink(char, SANS)
    assert glyph is not None
    middle = glyph.advance * size / 2
    x0, y0 = start[0] + along - middle, start[1] + down
    return [
        (x0 + glyph.left * size, y0 - glyph.top * size),
        (x0 + glyph.right * size, y0 - glyph.top * size),
        (x0 + glyph.right * size, y0 - glyph.bottom * size),
        (x0 + glyph.left * size, y0 - glyph.bottom * size),
    ]


def test_a_text_path_moves_its_glyphs_off_the_path_by_the_dominant_baseline_shift() -> None:
    size = 20.0
    figure = _figure(
        '<path id="line" d="M 50,100 L 250,100" fill="none"/><text><textPath xlink:href="#line" startOffset="25%" '
        f'dominant-baseline="central" font-family="{SANS}" font-size="{size}">H</textPath></text>'
    )
    metrics = get_font_vertical_metrics(SANS)
    assert metrics is not None
    shift = dominant_baseline_shift_em("central", metrics)
    assert shift is not None and shift != 0.0
    glyph = text_ink("H", SANS)
    assert glyph is not None
    # startOffset 25 % of 200 px; text-anchor start, so the glyph's advance middle stands half an advance further.
    expected = _glyph_on_line("H", size, (50, 100), 50 + glyph.advance * size / 2, shift * size)
    (text,) = figure.texts
    assert _close(text.parts[0], expected, 1e-6)


def test_a_numeric_start_offset_is_a_length_along_the_path() -> None:
    size = 20.0
    figure = _figure(
        '<path id="line" d="M 50,100 L 250,100" fill="none"/><text><textPath xlink:href="#line" startOffset="120" '
        f'text-anchor="end" font-family="{SANS}" font-size="{size}">H</textPath></text>'
    )
    glyph = text_ink("H", SANS)
    assert glyph is not None
    # text-anchor end: the advance ends at 120 px, so its middle stands half an advance before.
    expected = _glyph_on_line("H", size, (50, 100), 120 - glyph.advance * size / 2, 0.0)
    (text,) = figure.texts
    assert _close(text.parts[0], expected, 1e-6)


def test_a_text_on_a_closed_path_runs_on_along_its_closing_segment() -> None:
    size = 10.0
    figure = _figure(
        '<g transform="translate(150,100)"><path id="loop" d="M 0,0 L 100,0 L 100,100 Z" fill="none"/>'
        '<text><textPath xlink:href="#loop" startOffset="75%" text-anchor="middle" '
        f'font-family="{SANS}" font-size="{size}">i</textPath></text></g>'
    )
    glyph = text_ink("i", SANS)
    assert glyph is not None
    advance = glyph.advance * size
    total = 200 + 100 * math.sqrt(2)  # 341.42: the closing segment from (100,100) back to (0,0) included
    into_closing = 0.75 * total - 200  # one glyph, anchored at its middle, stands at the offset itself
    c = math.sqrt(0.5)
    px, py = 150 + 100 - into_closing * c, 100 + 100 - into_closing * c
    assert (px, py) == (pytest.approx(210.36, abs=0.01), pytest.approx(160.36, abs=0.01))
    tx, ty = -c, -c
    nx, ny = -ty, tx
    box = [
        (glyph.left * size - advance / 2, glyph.top * size),
        (glyph.right * size - advance / 2, glyph.top * size),
        (glyph.right * size - advance / 2, glyph.bottom * size),
        (glyph.left * size - advance / 2, glyph.bottom * size),
    ]
    expected = [(px + gx * tx - gy * nx, py + gx * ty - gy * ny) for gx, gy in box]
    (text,) = figure.texts
    assert _close(text.parts[0], expected, 1e-6), (text.parts[0], expected)


def test_each_kind_comes_from_the_marker_gbdraw_writes() -> None:
    font = f'font-family="{SANS}" font-size="10"'
    figure = _figure(
        f'<g data-gbdraw-record-index="2">'
        f'<g data-gbdraw-slot-id="ticks" data-gbdraw-slot-renderer="ticks"><path d="M 0,0 L 0,5" stroke="gray"/>'
        f'<text {font}>10 kbp</text></g>'
        f'<g data-gbdraw-slot-id="gc" data-gbdraw-slot-renderer="gc_content"><path d="M 0,0 L 5,5 L 0,5 Z" fill="red"/>'
        f'<g data-gbdraw-feature-id="f1"><path d="M 0,0 L 5,0 L 5,5 Z" fill="blue"/></g>'
        f'<text data-label-feature-id="f1" {font}>cds</text>'
        f'<line data-label-feature-id="f1" x1="0" y1="0" x2="5" y2="5" stroke="black"/>'
        f'<line data-label-feature-id="f1" aria-hidden="true" x1="0" y1="0" x2="5" y2="0" stroke="#ffffff"/>'
        f'<rect data-label-feature-id="f1" width="5" height="5" fill="white"/></g></g>'
        f'<g data-gbdraw-role="record-definition" data-gbdraw-record-id="NC_1"><text {font}>Homo</text>'
        f'<text {font}>sapiens</text></g>'
        f'<g id="legend"><g data-legend-key="CDS"><rect width="5" height="5" fill="red"/><text {font}>CDS</text></g></g>'
        f'<g id="length_bar"><line x1="0" y1="0" x2="5" y2="0" stroke="black"/><text {font}>1 kbp</text></g>'
        f'<g id="Axis"><circle r="10" fill="none" stroke="black"/></g>'
        f'<g id="Axis_1"><circle r="10" fill="none" stroke="black"/></g>'
        f'<g id="Axis_box"><circle r="10" fill="none" stroke="black"/></g>'
        '<g data-gbdraw-annotation-mark="highlight" id="tint"><rect width="5" height="5" fill="#eee"/></g>'
        f'<g data-gbdraw-annotation-mark="region" id="ann1"><rect width="5" height="5" fill="red"/>'
        f'<text {font}>region</text></g>'
        f'<g data-gbdraw-annotation-mark="band" id="band1"><rect width="5" height="5" fill="red"/>'
        f'<text {font}>band</text></g>'
        f'<g data-gbdraw-region-label-for="ann2"><rect width="5" height="5" fill="white"/><text {font}>R2</text></g>'
        f'<g id="plot_title"><text {font}>Title</text></g>'
        f'<g id="ruler"><text {font}>500</text></g>'
    )
    assert [(t.kind, t.identity, t.text, t.slot_id, t.record_index) for t in figure.texts] == [
        ("tick-label", "ticks", "10 kbp", "ticks", 2),
        ("feature-label", "f1", "cds", "gc", 2),
        ("definition", "definition:NC_1", "Homo", None, None),
        ("definition", "definition:NC_1#2", "sapiens", None, None),
        ("legend", "CDS", "CDS", None, None),
        ("length-bar", "length_bar", "1 kbp", None, None),
        ("region-label", "ann1", "region", None, None),
        ("region-label", "band1", "band", None, None),
        ("region-label", "ann2", "R2", None, None),
        ("title", "title", "Title", None, None),
        ("unmarked", "ruler", "500", None, None),
    ]
    assert [(p.kind, p.identity) for p in figure.paints] == [
        ("tick-mark", "ticks"),
        ("track", "gc"),
        ("feature", "f1"),
        ("leader", "f1"),
        ("label-backing", "f1"),  # the underline's casing
        ("label-backing", "f1#2"),
        ("legend", "CDS"),
        ("other", "length_bar"),
        ("axis", "Axis"),
        ("axis", "Axis_1"),
        ("other", "Axis_box"),
        ("region-highlight", "tint"),
        ("region-mark", "ann1"),
        ("region-band", "band1"),
        ("label-backing", "ann2"),
    ]
    assert [(t.slot_id, t.renderer, t.record_index, len(t.paints), len(t.texts)) for t in figure.tracks] == [
        ("ticks", "ticks", 2, 1, 1),
        ("gc", "gc_content", 2, 5, 1),
    ]


def test_underline_casings_of_a_real_figure_are_label_backings_not_leaders() -> None:
    root = ET.parse(MAJANI_ORTHOGROUP).getroot()
    lines = Counter(
        element.get("aria-hidden") for element in root.iter(f"{{{SVG_NS}}}line") if element.get("data-label-feature-id")
    )
    boxes = sum(1 for element in root.iter(f"{{{SVG_NS}}}rect") if element.get("data-label-feature-id"))
    # Leaders and underlines are plain lines; white casings (aria-hidden) and label boxes are backings.
    assert lines["true"] > 0 and lines[None] > 0 and boxes > 0
    kinds = Counter(paint.kind for paint in read_figure(MAJANI_ORTHOGROUP).paints)
    assert (kinds["leader"], kinds["label-backing"]) == (lines[None], lines["true"] + boxes)


@pytest.mark.parametrize(
    ("body", "message"),
    [
        ('<g transform="perspective(3)"><rect width="1" height="1"/></g>', "transform"),
        ('<path d="M 0,0 B 1,2" stroke="black"/>', "path|command"),
        (f'<text font-family="{SANS}" font-size="10">a<tspan x="4">b</tspan></text>', "tspan"),
        (f'<text font-family="{SANS}" font-size="10">a<tspan visibility="hidden">b</tspan></text>', "tspan"),
        ('<rect transform="translate(-90.2666645893524,nan)" width="1" height="1"/>', "transform"),
        ('<polygon points="0,0 5,5 inf,0" fill="black"/>', "points"),
        ('<defs><symbol id="s"><rect width="5" height="5"/></symbol></defs><use href="#s"/>', "symbol"),
        ('<path d="M 0,0 L 5,5" stroke="black" marker-end="url(#m)"/>', "marker-end"),
        ('<g style="marker-start: url(#m)"><path d="M 0,0 L 5,5" stroke="black"/></g>', "marker-start"),
        ('<rect mask="url(#m)" width="5" height="5"/>', "mask"),
        ('<rect filter="url(#f)" width="5" height="5"/>', "filter"),
        ('<rect style="transform: translate(50px,0)" width="5" height="5"/>', "transform given in style"),
        ('<style>rect { fill: none; }</style><rect width="5" height="5"/>', "style sheet"),
        ('<defs><clipPath id="c" clipPathUnits="objectBoundingBox"><rect width="1" height="1"/></clipPath></defs>'
         '<rect clip-path="url(#c)" width="5" height="5"/>', "object bounding box"),
        ('<defs><rect id="s" width="1" height="1"/><clipPath id="c"><use href="#s"/></clipPath></defs>'
         '<rect clip-path="url(#c)" width="5" height="5"/>', "<use> in a clip path"),
        ('<defs><clipPath id="d"><rect width="1" height="1"/></clipPath><clipPath id="c" clip-path="url(#d)">'
         '<rect width="1" height="1"/></clipPath></defs><rect clip-path="url(#c)" width="5" height="5"/>',
         "clipped itself"),
        ('<defs><clipPath id="d"><rect width="1" height="1"/></clipPath><clipPath id="c">'
         '<rect clip-path="url(#d)" width="1" height="1"/></clipPath></defs><rect clip-path="url(#c)" width="5" height="5"/>',
         "clipped child"),
        ('<rect clip-path="inset(1px)" width="5" height="5"/>', "clip-path"),
        ('<rect clip-path="url(#nothing)" width="5" height="5"/>', "clip-path"),
        ('<line x2="5" stroke="black" stroke-dasharray="2 1"/>', "dashed"),
        ('<g stroke-dasharray="2"><line x2="5" stroke="black"/></g>', "dashed"),
        ('<rect fill="rgba(0,0,0,0.5)" width="5" height="5"/>', "alpha"),
        ('<rect fill="hsla(0,0%,0%,0.5)" width="5" height="5"/>', "alpha"),
        ('<line x2="5" stroke="#0008"/>', "alpha"),
        ('<rect fill="#00000080" width="5" height="5"/>', "alpha"),
        ('<line x2="5" stroke="black" stroke-miterlimit="0.5"/>', "miterlimit"),
        ('<rect fill-rule="winding" width="5" height="5"/>', "fill-rule"),
        ('<line x2="5" stroke="black" stroke-linecap="flat"/>', "stroke-linecap"),
        ('<line x2="5" stroke="black" stroke-linejoin="arcs"/>', "stroke-linejoin"),
        ('<defs><clipPath id="c"><rect clip-rule="odd" width="1" height="1"/></clipPath></defs>'
         '<rect clip-path="url(#c)" width="5" height="5"/>', "clip-rule"),
        (f'<text font-family="{SANS}" font-size="10" stroke="white">a</text>', "stroked text"),
    ],
    ids=[
        "unknown transform", "unknown path command", "tspan with its own x", "tspan hidden on its own",
        "nan in a transform", "inf in points", "use of a symbol", "marker-end", "inherited marker-start", "mask",
        "filter", "transform in style", "style sheet", "clip in bounding box units", "use in a clip path",
        "clipped clip path", "clipped clip path child", "clip-path shape", "clip-path to nothing", "dashed stroke",
        "inherited dashes", "rgba", "hsla", "#rgba", "#rrggbbaa", "miter limit below 1", "unknown fill-rule",
        "unknown linecap", "unknown linejoin", "unknown clip-rule", "stroked text",
    ],
)
def test_what_cannot_be_read_exactly_raises(body: str, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        _figure(body)


def test_a_long_malformed_number_list_raises_at_once() -> None:
    started = time.perf_counter()
    for body in (
        f'<rect transform="translate(1{"1" * 40}x)" width="1" height="1"/>',
        f'<polyline points="{"1 " * 2000}x" stroke="black"/>',
    ):
        with pytest.raises(ValueError, match="cannot read"):
            _figure(body)
    assert time.perf_counter() - started < 0.5


def _inside(part: ConvexPolygon, frame: ConvexPolygon, margin: float) -> bool:
    xs, ys = [x for x, _ in frame], [y for _, y in frame]
    return all(min(xs) - margin <= x <= max(xs) + margin and min(ys) - margin <= y <= max(ys) + margin for x, y in part)


def _render(tmp_path: Path, mode: str, labels: str) -> tuple[DrawnFigure, ET.Element]:
    result = run_gbdraw([mode, "--gbk", str(HMMTDNA), labels, "-f", "svg", "-o", mode], cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    svg = tmp_path / f"{mode}.svg"
    return read_figure(svg), ET.parse(svg).getroot()


def _check_render(figure: DrawnFigure, root: ET.Element) -> None:
    # Every feature label written is read once, by its feature id (none is in <defs> or hidden in these figures).
    written = Counter(text.get("data-label-feature-id") for text in root.iter(f"{{{SVG_NS}}}text"))
    del written[None]
    read = Counter(text.identity.split("#")[0] for text in figure.texts_of("feature-label"))
    assert read == written and read
    # Every part lies on or near the canvas (labels may stand a little past it, never far away).
    frame = figure.frame
    margin = 0.1 * max(abs(frame[2][0] - frame[0][0]), abs(frame[2][1] - frame[0][1]))
    outside = [(text.kind, text.identity) for text in figure.texts for part in text.parts if not _inside(part, frame, margin)]
    assert outside == []


@pytest.mark.circular
def test_a_circular_render_reads_its_labels_and_tick_numbers(tmp_path: Path) -> None:
    figure, root = _render(tmp_path, "circular", "--labels")
    _check_render(figure, root)
    assert any(text.on_path for text in figure.texts_of("feature-label"))
    ticks = [element for element in root.iter() if element.get("data-gbdraw-slot-renderer") == "ticks"]
    written = sum(1 for slot in ticks for _ in slot.iter(f"{{{SVG_NS}}}text"))
    tick_labels = figure.texts_of("tick-label")
    assert len(tick_labels) == written > 0
    assert {text.slot_id for text in tick_labels} == {slot.get("data-gbdraw-slot-id") for slot in ticks}


@pytest.mark.linear
def test_a_linear_render_reads_its_labels_and_only_the_shown_legend(tmp_path: Path) -> None:
    figure, root = _render(tmp_path, "linear", "--show_labels")
    _check_render(figure, root)
    # The legend group holds a horizontal and a vertical layout; only one is shown, the other has display="none".
    (legend,) = [group for group in root.iter(f"{{{SVG_NS}}}g") if group.get("id") == "legend"]
    hidden = [group for group in legend.iter(f"{{{SVG_NS}}}g") if group.get("display") == "none"]
    written = sum(1 for _ in legend.iter(f"{{{SVG_NS}}}text"))
    hidden_texts = sum(1 for group in hidden for _ in group.iter(f"{{{SVG_NS}}}text"))
    assert hidden_texts > 0
    assert len(figure.texts_of("legend")) == written - hidden_texts > 0
