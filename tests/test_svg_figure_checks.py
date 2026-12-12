"""Tests of the exact figure checker (``tests.utils.svg_figure_checks``) on hand-written SVGs.

Each expected depth is worked out here from the text's ink box (read by the reader, whose geometry its own tests
pin) and the shapes the SVG draws, not by the checker's own routines.
"""

from __future__ import annotations

import math

import pytest

from tests.utils.svg_figure import DrawnFigure, DrawnPaint, read_figure
from tests.utils.svg_figure_checks import EPSILON, OWN_PAINT, SURFACE_PAINT, Violation, figure_violations

SANS = "'Liberation Sans', 'Arial', 'Helvetica', 'Nimbus Sans L', sans-serif"
SVG_NS = "http://www.w3.org/2000/svg"
FONT = f'font-family="{SANS}" font-size="20"'
# The text every test checks, drawn at (100, 100); WORD is its ink box.
WORD_SVG = f'<text x="100" y="100" {FONT}>HHH</text>'


def _figure(body: str, width: float = 400, height: float = 300) -> DrawnFigure:
    return read_figure(
        f'<svg xmlns="{SVG_NS}" xmlns:xlink="http://www.w3.org/1999/xlink" width="{width}" height="{height}">'
        f"{body}</svg>"
    )


def _box_of(body: str) -> tuple[float, float, float, float]:
    (text,) = _figure(body).texts
    (part,) = text.parts
    xs, ys = [x for x, _ in part], [y for _, y in part]
    return min(xs), min(ys), max(xs), max(ys)


WORD = _box_of(WORD_SVG)


def _best(lo: float, hi: float, a: float, b: float) -> float:
    """The largest min(t - lo, hi - t) for t in [a, b] (inside [lo, hi])."""

    mid = (lo + hi) / 2
    t = mid if a <= mid <= b else (b if b < mid else a)
    return min(t - lo, hi - t)


def _depth_in_word(x0: float, y0: float, x1: float, y1: float) -> float:
    """How deep the rectangle [x0, x1] x [y0, y1] reaches into WORD: the largest distance from one of its points
    inside WORD to WORD's edges."""

    wx0, wy0, wx1, wy1 = WORD
    a, b, c, d = max(x0, wx0), min(x1, wx1), max(y0, wy0), min(y1, wy1)
    return min(_best(wx0, wx1, a, b), _best(wy0, wy1, c, d))


def _check(body: str) -> tuple[Violation, ...]:
    return figure_violations(_figure(body), texts=lambda text: text.text == "HHH")


def _paint(violation: Violation) -> DrawnPaint:
    assert isinstance(violation.other, DrawnPaint)
    return violation.other


def _rect(x0: float, y0: float, x1: float, y1: float, extra: str = 'fill="red"') -> str:
    return f'<rect x="{x0!r}" y="{y0!r}" width="{x1 - x0!r}" height="{y1 - y0!r}" {extra}/>'


X0, Y0, X1, Y1 = WORD
XM, YM = (X0 + X1) / 2, (Y0 + Y1) / 2
W, H = X1 - X0, Y1 - Y0


# ---- text vs text -----------------------------------------------------------------------------------------------


def test_two_overlapping_texts_violate_by_their_overlap_depth_and_touching_texts_do_not() -> None:
    dx, dy = 0.8 * W, 0.6 * H
    (violation,) = _check(WORD_SVG + f'<text x="{100 + dx!r}" y="{100 + dy!r}" {FONT}>HHH</text>')
    # Two equal boxes moved by (dx, dy) overlap by (W - dx) x (H - dy); the shortest way apart is the smaller.
    assert violation.invariant == "text-text"
    assert violation.depth_px == pytest.approx(min(W - dx, H - dy), abs=1e-9)
    wx, wy = violation.where
    assert X0 + dx <= wx <= X1 and Y0 + dy <= wy <= Y1
    assert _check(WORD_SVG + f'<text x="{100 + W!r}" y="100" {FONT}>HHH</text>') == ()


# ---- text vs paint ----------------------------------------------------------------------------------------------


def test_a_rect_over_part_of_a_text_reaches_as_deep_as_its_deepest_point_in_the_ink_box() -> None:
    cover = (X0 + 0.7 * W, Y0 - 5, X1 + 5, Y1 + 5)
    (violation,) = _check(_rect(*cover, 'id="box" fill="red"') + WORD_SVG)
    assert (violation.invariant, _paint(violation).identity) == ("text-paint", "box")
    assert violation.depth_px == pytest.approx(_depth_in_word(*cover), abs=1e-9)
    assert violation.depth_px == pytest.approx(min(0.3 * W, H / 2), abs=1e-9)
    assert _check(_rect(X1, Y0, X1 + 5, Y1) + WORD_SVG) == ()  # touching the box is not a violation


def test_a_number_on_its_tick_line_is_a_violation_tick_marks_are_never_a_tick_labels_own() -> None:
    body = (
        '<g data-gbdraw-slot-id="ticks1" data-gbdraw-slot-renderer="ticks">'
        f'<line x1="{XM!r}" y1="0" x2="{XM!r}" y2="300" stroke="black" stroke-width="1"/>'
        f'<text x="100" y="100" {FONT}>HHH</text></g>'
    )
    figure = _figure(body)
    (violation,) = figure_violations(figure, texts=lambda text: text.kind == "tick-label")
    assert (violation.subject.kind, _paint(violation).kind) == ("tick-label", "tick-mark")
    assert violation.depth_px == pytest.approx(_depth_in_word(XM - 0.5, 0, XM + 0.5, 300), abs=1e-9)
    assert ("tick-label", "tick-mark") not in OWN_PAINT


def test_a_region_label_on_its_own_band_passes_and_on_another_items_band_does_not() -> None:
    band = _rect(X0 - 5, Y0 - 5, X1 + 5, Y1 + 5, 'fill="#ddd"')
    own = f'<g id="A" data-gbdraw-annotation-mark="band">{band}<text x="100" y="100" {FONT}>HHH</text></g>'
    figure = _figure(own)
    assert figure_violations(figure, texts=lambda text: text.kind == "region-label") == ()
    other = own + f'<g id="B" data-gbdraw-annotation-mark="band">{band}</g>'
    figure = _figure(other)
    (violation,) = figure_violations(figure, texts=lambda text: text.kind == "region-label")
    assert (_paint(violation).kind, _paint(violation).identity) == ("region-mark", "B")
    assert violation.depth_px == pytest.approx(min(W, H) / 2, abs=1e-9)
    # Another set's highlight is a tint the label may sit on, drawn before or after it.
    tint = f'<g id="T" data-gbdraw-annotation-mark="highlight">{band}</g>'
    for body in (tint + own, own + tint):
        figure = _figure(body)
        assert figure_violations(figure, texts=lambda text: text.kind == "region-label") == ()
    assert SURFACE_PAINT == {"region-highlight"}


def test_a_feature_label_passes_on_its_own_leader_and_box_but_not_on_another_labels_leader() -> None:
    label = f'<text data-label-feature-id="f1" x="100" y="100" {FONT}>HHH</text>'
    leader = f'<line x1="0" y1="{YM!r}" x2="400" y2="{YM!r}" stroke="black" stroke-width="2"'
    box = _rect(X0 - 2, Y0 - 2, X1 + 2, Y1 + 2, 'data-label-feature-id="f1" aria-hidden="true" fill="white"')
    assert _check(f'{leader} data-label-feature-id="f1"/>{box}{label}') == ()
    (violation,) = _check(f'{leader} data-label-feature-id="f2"/>{label}')
    assert (_paint(violation).kind, _paint(violation).identity) == ("leader", "f2")
    assert violation.depth_px == pytest.approx(_depth_in_word(0, YM - 1, 400, YM + 1), abs=1e-9)


# ---- occlusion --------------------------------------------------------------------------------------------------


def _stacked_labels(box_opacity: str) -> str:
    """OV-4100: an upper label's leader runs down through a lower label, behind the lower label's white box."""

    return (
        f'<line data-label-feature-id="upper" x1="{XM!r}" y1="0" x2="{XM!r}" y2="300" stroke="black"/>'
        + _rect(X0 - 2, Y0 - 2, X1 + 2, Y1 + 2,
                f'data-label-feature-id="lower" aria-hidden="true" fill="white" fill-opacity="{box_opacity}"')
        + f'<text data-label-feature-id="lower" x="100" y="100" {FONT}>HHH</text>'
    )


def test_a_leader_behind_a_label_box_at_fill_opacity_0_8_stays_visible_and_an_opaque_box_hides_it() -> None:
    (violation,) = _check(_stacked_labels("0.8"))
    assert (_paint(violation).kind, _paint(violation).identity) == ("leader", "upper")
    assert violation.depth_px == pytest.approx(_depth_in_word(XM - 0.5, 0, XM + 0.5, 300), abs=1e-9)
    assert _check(_stacked_labels("1")) == ()


def test_two_opaque_shapes_drawn_between_hide_together_what_neither_hides_alone() -> None:
    line = f'<line id="l" x1="0" y1="{YM!r}" x2="400" y2="{YM!r}" stroke="black" stroke-width="2"/>'
    left = _rect(X0 - 5, Y0 - 5, XM, Y1 + 5, 'fill="white"')
    right = _rect(XM, Y0 - 5, X1 + 5, Y1 + 5, 'fill="white"')
    covered = _check(line + left + right + WORD_SVG)
    # The two white rects lie on the text themselves; the line under them is hidden.
    assert [_paint(v).identity for v in covered] == ["figure", "figure#2"]
    half = _check(line + left + WORD_SVG)
    assert [_paint(v).identity for v in half] == ["l", "figure"]
    assert half[0].depth_px == pytest.approx(_depth_in_word(XM, YM - 1, 400, YM + 1), abs=1e-9)
    # An opaque shape drawn before the paint, or after the text, hides nothing of it.
    before = _check(left + right + line + WORD_SVG)
    assert "l" in [_paint(v).identity for v in before]


def test_texts_never_hide_paint() -> None:
    line = f'<line id="l" x1="0" y1="{YM!r}" x2="400" y2="{YM!r}" stroke="black" stroke-width="2"/>'
    # The second of two texts drawn on one another over a line: the first text does not hide the line from it.
    violations = _check(line + WORD_SVG + WORD_SVG)
    assert sorted((v.invariant, v.subject.order) for v in violations if v.other is not None and v.other.identity == "l") == [
        ("text-paint", 1), ("text-paint", 2),
    ]


# ---- fill rule and clip -----------------------------------------------------------------------------------------


def _ring(rule: str) -> str:
    """A square with a square hole around WORD (both drawn clockwise)."""

    outer = f"M {X0 - 20!r},{Y0 - 20!r} H {X1 + 20!r} V {Y1 + 20!r} H {X0 - 20!r} Z"
    inner = f"M {X0 - 1!r},{Y0 - 1!r} H {X1 + 1!r} V {Y1 + 1!r} H {X0 - 1!r} Z"
    return f'<path id="ring" d="{outer} {inner}" fill="black" fill-rule="{rule}"/>'


def test_an_evenodd_hole_leaves_the_text_free_and_the_same_outline_at_nonzero_covers_it() -> None:
    assert _check(_ring("evenodd") + WORD_SVG) == ()
    (violation,) = _check(_ring("nonzero") + WORD_SVG)
    assert violation.depth_px == pytest.approx(min(W, H) / 2, abs=1e-9)


def test_a_clipped_paint_counts_only_inside_its_clip() -> None:
    def clipped(clip: str) -> str:
        return (
            f'<defs><clipPath id="c">{clip}</clipPath></defs>'
            + _rect(X0 - 5, Y0 - 5, X1 + 5, Y1 + 5, 'id="box" fill="red" clip-path="url(#c)"')
            + WORD_SVG
        )

    assert _check(clipped(_rect(0, 0, X0 - 1, 300, ""))) == ()
    inside = (X0 + 0.25 * W, 0, X0 + 0.5 * W, 300)
    (violation,) = _check(clipped(_rect(*inside, "")))
    assert violation.depth_px == pytest.approx(_depth_in_word(*inside), abs=1e-9)
    # An annulus clip (evenodd) whose hole holds the text lets nothing through on it; at nonzero it would.
    r_out, r_in = 2 * W, W  # the inner circle of radius W around the text's middle holds its whole ink box
    circles = (
        f"M {XM - r_out!r},{YM!r} A {r_out!r},{r_out!r} 0 1 0 {XM + r_out!r},{YM!r}"
        f" A {r_out!r},{r_out!r} 0 1 0 {XM - r_out!r},{YM!r} Z"
        f" M {XM - r_in!r},{YM!r} A {r_in!r},{r_in!r} 0 1 0 {XM + r_in!r},{YM!r}"
        f" A {r_in!r},{r_in!r} 0 1 0 {XM - r_in!r},{YM!r} Z"
    )
    assert _check(clipped(f'<path d="{circles}" clip-rule="evenodd"/>')) == ()
    assert len(_check(clipped(f'<path d="{circles}" clip-rule="nonzero"/>'))) == 1


def test_a_clipped_text_is_checked_when_clean_and_raises_when_it_may_violate() -> None:
    clip = f'<defs><clipPath id="c">{_rect(0, 0, 400, 300, "")}</clipPath></defs>'
    text = f'<text x="100" y="100" clip-path="url(#c)" {FONT}>HHH</text>'
    assert _check(clip + text) == ()
    with pytest.raises(ValueError, match="clipped text"):
        _check(clip + _rect(X0, Y0, X1, Y1) + text)


# ---- caps and joins ---------------------------------------------------------------------------------------------


@pytest.mark.parametrize(("cap", "depth"), [("butt", None), ("square", 1.0), ("round", 1.0)])
def test_a_line_ending_one_px_short_of_the_text_reaches_in_by_its_cap(cap: str, depth: float | None) -> None:
    # Width 4: a square or round cap reaches 2 px past the end, 1 px into the ink box.
    line = (
        f'<line id="l" x1="{X0 - 51!r}" y1="{YM!r}" x2="{X0 - 1!r}" y2="{YM!r}" stroke="black" stroke-width="4"'
        f' stroke-linecap="{cap}"/>'
    )
    violations = _check(line + WORD_SVG)
    if depth is None:
        assert violations == ()
    else:
        (violation,) = violations
        assert violation.depth_px == pytest.approx(depth, abs=1e-6)


@pytest.mark.parametrize(
    ("join", "limit", "depth"), [("miter", 4, 2.0), ("miter", 2, None), ("bevel", 4, None), ("round", 4, None)]
)
def test_a_miter_join_reaches_its_tip_only_within_the_miter_limit(join: str, limit: float, depth: float | None) -> None:
    # Two segments meet at V, 1 px left of the ink box, at an angle 2a with sin(a) = 1/3: the miter tip lies
    # 1/sin(a) = 3 half widths (width 2) past V, 2 px into the box; its ratio 3 is within a limit of 4, not of 2.
    # A bevel reaches V + sin(a) and a round join V + 1: neither enters the box.
    tan_a = 1 / math.sqrt(8)
    vx, length = X0 - 1, 30.0
    points = f"{vx - length!r},{YM - length * tan_a!r} {vx!r},{YM!r} {vx - length!r},{YM + length * tan_a!r}"
    line = (
        f'<polyline points="{points}" fill="none" stroke="black" stroke-width="2" stroke-linejoin="{join}"'
        f' stroke-miterlimit="{limit}"/>'
    )
    violations = _check(line + WORD_SVG)
    if depth is None:
        assert violations == ()
    else:
        (violation,) = violations
        assert violation.depth_px == pytest.approx(depth, abs=1e-6)
        assert violation.where == pytest.approx((vx + 3, YM), abs=1e-6)


# ---- the frame --------------------------------------------------------------------------------------------------


def test_a_text_reaching_past_the_frame_violates_by_how_far() -> None:
    shift = X0 - 100  # the ink box's left edge relative to x
    (violation,) = _check(f'<text x="{-shift - 3!r}" y="100" {FONT}>HHH</text>')
    assert (violation.invariant, violation.other) == ("frame", None)
    assert violation.depth_px == pytest.approx(3.0, abs=1e-9)


def test_a_selected_paint_past_the_frame_violates_by_its_fill_or_stroke_and_not_where_it_is_clipped() -> None:
    def paint_violations(body: str) -> list[tuple[str, float]]:
        figure = _figure(body)
        return [(v.invariant, v.depth_px) for v in figure_violations(figure, texts=lambda _t: False,
                                                                     paints=lambda _p: True)]

    assert paint_violations(_rect(-3, 10, 20, 20)) == [("frame", pytest.approx(3.0, abs=1e-9))]
    assert paint_violations(_rect(0, 10, 20, 20, 'fill="none" stroke="black" stroke-width="4"')) == [
        ("frame", pytest.approx(2.0, abs=1e-9))
    ]
    assert paint_violations(_rect(5, 10, 20, 20)) == []
    clip = f'<defs><clipPath id="c">{_rect(0, 0, 400, 300, "")}</clipPath></defs>'
    assert paint_violations(clip + _rect(-10, 10, 20, 20, 'fill="red" clip-path="url(#c)"')) == []
    # A paint nobody selects is not checked against the frame.
    figure = _figure(_rect(-3, 10, 20, 20))
    assert figure_violations(figure, texts=lambda _t: False) == ()


def test_epsilon_is_the_only_tolerance() -> None:
    assert EPSILON == 1e-6
    sliver = _rect(X1 - 1e-7, Y0, X1 + 5, Y1)
    assert _check(sliver + WORD_SVG) == ()
    (violation,) = _check(_rect(X1 - 1e-5, Y0, X1 + 5, Y1) + WORD_SVG)
    assert violation.depth_px == pytest.approx(1e-5, rel=1e-3)
