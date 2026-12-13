"""Tests of the exact figure checker (``tests.utils.svg_figure_checks``) on hand-written SVGs.

Each expected depth is worked out here from the text's ink box (read by the reader, whose geometry its own tests
pin) and the shapes the SVG draws, not by the checker's own routines.
"""

from __future__ import annotations

import math

import pytest

from tests.utils.svg_figure import DrawnFigure, DrawnPaint, read_figure
from tests.utils.svg_figure_checks import EPSILON, OWN_PAINT, SURFACE_PAINT, Mode, Violation, figure_violations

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
    return figure_violations(_figure(body), mode="circular", texts=lambda text: text.text == "HHH")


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
    (violation,) = figure_violations(figure, mode="circular", texts=lambda text: text.kind == "tick-label")
    assert (violation.subject.kind, _paint(violation).kind) == ("tick-label", "tick-mark")
    assert violation.depth_px == pytest.approx(_depth_in_word(XM - 0.5, 0, XM + 0.5, 300), abs=1e-9)
    assert ("tick-label", "tick-mark") not in OWN_PAINT


def _region_label_violations(body: str, mode: Mode) -> tuple[Violation, ...]:
    return figure_violations(_figure(body), mode=mode, texts=lambda text: text.kind == "region-label")


BAND = _rect(X0 - 5, Y0 - 5, X1 + 5, Y1 + 5, 'fill="#ddd"')


def _item(identity: str, mark: str, paint: str, text: str = "") -> str:
    return f'<g id="{identity}" data-gbdraw-annotation-mark="{mark}">{paint}{text}</g>'


def test_a_linear_region_label_on_its_own_solid_band_passes_and_on_another_items_band_does_not() -> None:
    own = _item("A", "band", BAND, WORD_SVG)
    assert _region_label_violations(own, "linear") == ()
    (violation,) = _region_label_violations(own + _item("B", "band", BAND), "linear")
    assert (_paint(violation).kind, _paint(violation).identity) == ("region-band", "B")
    assert violation.depth_px == pytest.approx(min(W, H) / 2, abs=1e-9)
    # Another set's highlight is a tint the label may sit on, drawn before or after it.
    tint = _item("T", "highlight", BAND)
    for body in (tint + own, own + tint):
        assert _region_label_violations(body, "linear") == ()
    assert SURFACE_PAINT == {"region-highlight"}


def test_a_linear_region_labels_own_band_is_its_own_by_its_fill_and_never_by_its_border() -> None:
    # A band whose top edge runs through the middle of the label, drawn as one rect with its stroke or as gbdraw draws
    # a part not capped at both ends: the rect's fill and a separate path for its border. The same drawn ink gets the
    # same answer: the border is a hit, the fill is the label's own.
    x0, x1, top, bottom = X0 - 5, X1 + 5, YM, YM + 50
    stroke = 'stroke="black" stroke-width="2"'
    whole = _rect(x0, top, x1, bottom, f'fill="#ddd" {stroke}')
    split = _rect(x0, top, x1, bottom, 'fill="#ddd" stroke="none"') + (
        f'<path d="M {x0!r},{top!r} L {x1!r},{top!r} M {x0!r},{bottom!r} L {x1!r},{bottom!r}" fill="none" {stroke}'
        ' stroke-linecap="butt"/>'
    )
    for band, identity in ((whole, "A"), (split, "A#2")):  # the border is the item's second paint
        (violation,) = _region_label_violations(_item("A", "band", band, WORD_SVG), "linear")
        assert (_paint(violation).kind, _paint(violation).identity) == ("region-band", identity)
        assert violation.depth_px == pytest.approx(_depth_in_word(x0, top - 1, x1, top + 1), abs=1e-9)
    # The same band with its border clear of the label passes in both forms.
    for band in (_rect(X0 - 5, Y0 - 5, X1 + 5, Y1 + 5, f'fill="#ddd" {stroke}'),
                 _rect(X0 - 5, Y0 - 5, X1 + 5, Y1 + 5, 'fill="#ddd" stroke="none"')
                 + f'<path d="M {X0 - 5!r},{Y0 - 5!r} L {X1 + 5!r},{Y0 - 5!r}" fill="none" {stroke}/>'):
        assert _region_label_violations(_item("A", "band", band, WORD_SVG), "linear") == ()


_OWN_LINE = f'<line x1="{X0 - 5!r}" y1="{YM!r}" x2="{X1 + 5!r}" y2="{YM!r}" stroke="black" stroke-width="2"/>'
_OWN_BRACKET = (
    f'<path d="M {X0 - 5!r},{Y1 + 5!r} L {X0 - 5!r},{YM!r} L {X1 + 5!r},{YM!r} L {X1 + 5!r},{Y1 + 5!r}" '
    'fill="none" stroke="black" stroke-width="2"/>'
)
_PATTERN = '<defs><pattern id="hatch" width="4" height="4" patternUnits="userSpaceOnUse"><rect width="2" height="4" fill="black"/></pattern></defs>'


@pytest.mark.parametrize(
    ("mode", "mark", "paint", "kind"),
    [
        ("circular", "line", _OWN_LINE, "region-mark"),
        ("circular", "bracket", _OWN_BRACKET, "region-mark"),
        ("circular", "band", BAND, "region-band"),
        ("linear", "line", _OWN_LINE, "region-mark"),
        ("linear", "bracket", _OWN_BRACKET, "region-mark"),
        ("linear", "band", _PATTERN + _rect(X0 - 5, Y0 - 5, X1 + 5, Y1 + 5, 'fill="url(#hatch)"'), "region-band"),
        # An outline whose right edge crosses the text.
        ("linear", "band", _rect(X0 - 5, Y0 - 5, XM, Y1 + 5, 'fill="none" stroke="black" stroke-width="2"'),
         "region-band"),
    ],
    ids=["circular line", "circular bracket", "circular band", "linear line", "linear bracket", "linear hatched band",
         "linear band outline"],
)
def test_a_region_label_on_its_own_mark_is_a_violation_unless_it_is_a_linear_solid_band(
    mode: Mode, mark: str, paint: str, kind: str
) -> None:
    (violation,) = _region_label_violations(_item("A", mark, paint, WORD_SVG), mode)
    assert (_paint(violation).kind, _paint(violation).identity) == (kind, "A")


def test_a_feature_label_passes_on_its_own_leader_and_box_but_not_on_another_labels_leader() -> None:
    label = f'<text data-label-feature-id="f1" x="100" y="100" {FONT}>HHH</text>'
    leader = f'<line x1="0" y1="{YM!r}" x2="400" y2="{YM!r}" stroke="black" stroke-width="2"'
    box = _rect(X0 - 2, Y0 - 2, X1 + 2, Y1 + 2, 'data-label-feature-id="f1" aria-hidden="true" fill="white"')
    assert _check(f'{leader} data-label-feature-id="f1"/>{box}{label}') == ()
    (violation,) = _check(f'{leader} data-label-feature-id="f2"/>{label}')
    assert (_paint(violation).kind, _paint(violation).identity) == ("leader", "f2")
    assert violation.depth_px == pytest.approx(_depth_in_word(0, YM - 1, 400, YM + 1), abs=1e-9)


# ---- occlusion --------------------------------------------------------------------------------------------------


def _stacked_labels(box_opacity: str, under: str = 'data-label-feature-id="upper"') -> str:
    """OV-4100: an upper label's leader (or other paint, ``under``) runs down through a lower label, behind the
    lower label's white box."""

    return (
        f'<line {under} x1="{XM!r}" y1="0" x2="{XM!r}" y2="300" stroke="black"/>'
        + _rect(X0 - 2, Y0 - 2, X1 + 2, Y1 + 2,
                f'data-label-feature-id="lower" aria-hidden="true" fill="white" fill-opacity="{box_opacity}"')
        + f'<text data-label-feature-id="lower" x="100" y="100" {FONT}>HHH</text>'
    )


def test_paint_behind_a_label_box_at_fill_opacity_0_8_stays_visible_and_an_opaque_box_hides_it() -> None:
    (violation,) = _check(_stacked_labels("0.8", 'id="l"'))
    assert (_paint(violation).kind, _paint(violation).identity) == ("other", "l")
    assert violation.depth_px == pytest.approx(_depth_in_word(XM - 0.5, 0, XM + 0.5, 300), abs=1e-9)
    assert _check(_stacked_labels("1", 'id="l"')) == ()


# ---- a leader behind a label's own backing (CIR-RGN-FRONT, LIN-BOX-080, OV-3301) -------------------------------


def test_another_labels_leader_behind_a_labels_own_box_at_any_opacity_is_its_design() -> None:
    for opacity in ("0.8", "0.7", "0.1", "1"):
        assert _check(_stacked_labels(opacity)) == ()


def _region_label(item: str, backing: str, text: str = f'<text x="100" y="100" {FONT}>HHH</text>') -> str:
    return f'<g data-gbdraw-region-label-for="{item}">{backing}{text}</g>'


LEADER = f'<line data-label-feature-id="f1" x1="0" y1="{YM!r}" x2="400" y2="{YM!r}" stroke="black" stroke-width="2"/>'
BACKING = _rect(X0 - 3, Y0 - 3, X1 + 3, Y1 + 3, 'fill="#ffffff" fill-opacity="0.7" stroke="none"')


def _region_violations(body: str) -> tuple[Violation, ...]:
    return figure_violations(_figure(body), mode="circular", texts=lambda text: text.kind == "region-label")


def test_a_leader_behind_a_region_labels_own_backing_passes() -> None:
    assert _region_violations(LEADER + _region_label("A", BACKING)) == ()


def test_a_leader_behind_another_labels_backing_is_a_hit() -> None:
    other = _region_label("B", BACKING, f'<text x="300" y="250" {FONT}>HHH</text>')
    violations = _region_violations(LEADER + other + _region_label("A", ""))
    hits = {(_paint(v).kind, _paint(v).key): v.depth_px for v in violations if v.subject.key == "A"}
    assert hits[("leader", "f1")] == pytest.approx(_depth_in_word(0, YM - 1, 400, YM + 1), abs=1e-9)
    assert ("label-backing", "B") in hits


def test_paint_other_than_a_leader_behind_a_labels_own_backing_is_a_hit() -> None:
    tick = (
        '<g data-gbdraw-slot-id="ticks1" data-gbdraw-slot-renderer="ticks">'
        f'<line x1="{XM!r}" y1="0" x2="{XM!r}" y2="300" stroke="black" stroke-width="1"/></g>'
    )
    feature = _rect(XM - 0.5, 0, XM + 0.5, 300, 'data-gbdraw-feature-id="g1" fill="black"')
    for under, kind in ((tick, "tick-mark"), (feature, "feature")):
        (violation,) = _region_violations(under + _region_label("A", BACKING))
        assert _paint(violation).kind == kind
        assert violation.depth_px == pytest.approx(_depth_in_word(XM - 0.5, 0, XM + 0.5, 300), abs=1e-9)


def test_a_leader_partly_outside_a_labels_own_backing_is_a_hit_where_it_is_uncovered() -> None:
    half = _rect(X0 - 3, Y0 - 3, XM, Y1 + 3, 'fill="#ffffff" fill-opacity="0.7" stroke="none"')
    (violation,) = _region_violations(LEADER + _region_label("A", half))
    assert (_paint(violation).kind, _paint(violation).key) == ("leader", "f1")
    assert violation.depth_px == pytest.approx(_depth_in_word(XM, YM - 1, 400, YM + 1), abs=1e-9)
    assert violation.where[0] > XM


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


# ---- the gap between words ----------------------------------------------------------------------------------------


# The arc "HH HH" is written on: the upper half of the circle of radius 150 about (200, 200).
ARC_CENTRE = (200.0, 200.0)


def _two_words(on_path: bool) -> str:
    if not on_path:
        return f'<text x="100" y="100" {FONT}>HH HH</text>'
    return (
        '<defs><path id="p" d="M 50,200 A 150,150 0 0 1 350,200" fill="none"/></defs>'
        f'<text {FONT}><textPath xlink:href="#p" startOffset="170">HH HH</textPath></text>'
    )


def _centre(points: tuple[tuple[float, float], ...]) -> tuple[float, float]:
    return sum(x for x, _ in points) / len(points), sum(y for _, y in points) / len(points)


@pytest.mark.parametrize("on_path", [False, True], ids=["straight", "curved"])
def test_a_line_through_the_space_between_two_words_is_a_hit_straight_or_curved(on_path: bool) -> None:
    (text,) = _figure(_two_words(on_path)).texts
    if on_path:
        # One rotated box per glyph; the space between the second and the third has none. A radial line through
        # the middle of the space misses every glyph box but crosses their pair's hull, the ink there.
        (cx, cy), (gx, gy) = ARC_CENTRE, _centre((_centre(text.parts[1]), _centre(text.parts[2])))
        ux, uy = (gx - cx) / math.hypot(gx - cx, gy - cy), (gy - cy) / math.hypot(gx - cx, gy - cy)
        for part in text.parts:
            across = [(x - cx) * uy - (y - cy) * ux for x, y in part]
            assert min(across) > 0.25 or max(across) < -0.25, "the line crosses a glyph box"
        end = (cx + 300 * ux, cy + 300 * uy)
        line = f'<line id="l" x1="{cx!r}" y1="{cy!r}" x2="{end[0]!r}" y2="{end[1]!r}" stroke="black" stroke-width="0.5"/>'
    else:
        (part,) = text.parts
        x0, y0, x1, y1 = _box_of_points(part)
        gap = (x0 + x1) / 2  # "HH HH" is symmetric: its middle lies in the space
        line = f'<line id="l" x1="{gap!r}" y1="0" x2="{gap!r}" y2="300" stroke="black" stroke-width="0.5"/>'
    (violation,) = figure_violations(_figure(line + _two_words(on_path)), mode="circular", texts=lambda t: t.text == "HH HH")
    assert _paint(violation).identity == "l"
    if on_path:
        assert violation.depth_px > 1
    else:
        assert violation.depth_px == pytest.approx(min(gap - x0, x1 - gap, (y1 - y0) / 2), abs=1e-6)


def _box_of_points(points: tuple[tuple[float, float], ...]) -> tuple[float, float, float, float]:
    xs, ys = [x for x, _ in points], [y for _, y in points]
    return min(xs), min(ys), max(xs), max(ys)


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
    elif cap == "square":
        (violation,) = violations
        assert violation.depth_px == pytest.approx(depth, abs=1e-6)
    else:
        # A curve's hit reports the least depth the drawn shape surely reaches (``_depth``): its bands are left out.
        (violation,) = violations
        assert depth - 0.25 < violation.depth_px <= depth + 1e-9


@pytest.mark.parametrize(
    ("join", "limit", "depth"), [("miter", 4, 2.0), ("miter", 2, None), ("bevel", 4, None), ("round", 4, None)]
)
def test_a_miter_join_reaches_its_tip_only_within_the_miter_limit(join: str, limit: float, depth: float | None) -> None:
    # Two segments meet at V, 1 px left of the ink box, at an angle 2a with sin(a) = 1/3: the miter tip lies
    # 1/sin(a) = 3 half widths (width 2) past V, 2 px into the box; its ratio 3 is within a limit of 4, not of 2.
    # A bevel reaches V + sin(a) and a round join V + 1: neither enters the box.
    # The tip is a wedge of angle 2a, 2 s tan(a) high at s from its point: its last EPSILON / (2 tan(a)) px are
    # thinner than EPSILON across y, ink that may be float noise. The hit stands on the thick ink, so its depth is
    # the deepest thick point's, that much short of the tip (``test_ink_thinner_than_epsilon_...`` below).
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
        thin = EPSILON / (2 * tan_a)
        (violation,) = violations
        assert violation.depth_px == pytest.approx(depth - thin, abs=1e-9)
        assert violation.where == pytest.approx((vx + 3 - thin, YM), abs=1e-6)


def _spike(depth: float, half_base: float) -> str:
    """A red triangle pointing right along the ink box's middle line, its point ``depth`` px into the box and its
    base 100 px back, ``2 half_base`` high: ``2 half_base / 100`` px high a px from its point."""

    tip, base = X0 + depth, X0 + depth - 100.0
    return f'<path d="M {tip!r},{YM!r} L {base!r},{YM - half_base!r} L {base!r},{YM + half_base!r} Z" fill="red"/>'


def test_ink_thinner_than_epsilon_never_clears_an_overlap_and_never_makes_one() -> None:
    # Ink thinner than EPSILON across x or y cannot be told from float noise, so it neither clears nor makes a hit.
    # A spike 3 px into the box but 0.6 EPSILON high where it enters: only thin ink reaches in, and the check raises
    # rather than call it clear.
    with pytest.raises(ValueError, match="thinner than EPSILON"):
        _check(_spike(3.0, 1e-5) + WORD_SVG)
    # Five times higher, it is EPSILON high 1 px from its point: a hit on its thick ink, 3 - 1 px deep. (Its height
    # grows by EPSILON a px, so a float error in its height moves that point a million times as far.)
    (violation,) = _check(_spike(3.0, 5e-5) + WORD_SVG)
    assert violation.depth_px == pytest.approx(2.0, abs=1e-6)


@pytest.mark.parametrize("degrees", [7.3 * k for k in range(1, 50, 4)])
def test_one_edge_computed_two_ways_is_never_a_hit(degrees: float) -> None:
    # The lower half of the box's surroundings, painted red, then hidden by the same rectangle drawn white through a
    # rotation and its inverse: the two top edges, through the middle of the text, differ by float error only. The
    # sliver between them is never a hit on the red paint (the white one is a hit of its own); where it falls on the
    # red side it is thin ink deeper than EPSILON, and the check raises.
    x0, x1, top, bottom = X0 - 5, X1 + 5, YM, Y1 + 5
    cx, cy, turn = 137.3, 91.7, math.radians(degrees)

    def turned(x: float, y: float) -> tuple[float, float]:
        dx, dy = x - cx, y - cy
        return cx + dx * math.cos(turn) + dy * math.sin(turn), cy - dx * math.sin(turn) + dy * math.cos(turn)

    corners = " L ".join(f"{x!r},{y!r}" for x, y in map(turned, (x0, x1, x1, x0), (top, top, bottom, bottom)))
    body = (
        _rect(x0, top, x1, bottom, 'fill="red"')
        + f'<path transform="rotate({degrees!r} {cx!r} {cy!r})" d="M {corners} Z" fill="white"/>'
        + WORD_SVG
    )
    try:
        violations = _check(body)
    except ValueError as error:
        assert "thinner than EPSILON" in str(error)
    else:
        assert [_paint(v).order for v in violations] == [1]


def _word_at(x: float, y: float) -> tuple[str, tuple[float, float, float, float]]:
    """The checked text drawn at (``x``, ``y``), on a canvas 300 px larger, and its ink box."""

    svg = f'<text x="{x!r}" y="{y!r}" {FONT}>HHH</text>'
    (text,) = _figure(svg, x + 300, y + 300).texts
    (part,) = text.parts
    xs, ys = [p for p, _ in part], [q for _, q in part]
    return svg, (min(xs), min(ys), max(xs), max(ys))


def _check_at(body: str, x: float, y: float) -> tuple[Violation, ...]:
    return figure_violations(_figure(body, x + 300, y + 300), mode="circular", texts=lambda text: text.text == "HHH")


@pytest.mark.parametrize("at", [(100.0, 100.0), (3000.3, 2000.7), (6000.3, 4000.7)])
@pytest.mark.parametrize("depth", [2e-6, 1e-5])
def test_a_corner_a_few_epsilon_into_the_ink_box_is_a_hit_wherever_the_figure_lies(
    at: tuple[float, float], depth: float
) -> None:
    # A square turned 45 degrees, 20 px across, its right corner ``depth`` px into the box: the ink inside is a
    # triangle ``depth`` deep and 2 ``depth`` high, a wedge of angle 2a = 90 degrees, thick but for its last
    # EPSILON / (2 tan(a)) = EPSILON / 2 px. Far from the canvas origin, a product of two coordinates carries a float
    # error larger than the triangle's area, so no decision may rest on such an area.
    word, (x0, y0, _, _) = _word_at(*at)
    for k in range(25):
        y = y0 + 2 + k * 0.4137
        tip = x0 + depth
        square = (f'<path d="M {tip!r},{y!r} L {tip - 10!r},{y - 10!r} L {tip - 20!r},{y!r} '
                  f'L {tip - 10!r},{y + 10!r} Z" fill="red"/>')
        violations = _check_at(square + word, *at)
        assert len(violations) == 1, k
        assert violations[0].depth_px == pytest.approx(depth - EPSILON / 2, abs=1e-9), k


@pytest.mark.parametrize("at", [(100.0, 100.0), (6000.3, 4000.7)])
def test_a_strip_two_epsilon_into_the_ink_box_is_a_hit_wherever_the_figure_lies(at: tuple[float, float]) -> None:
    # A rect 1e-4 px high reaching 2e-6 px into the box from its left: thick, so a hit 2e-6 px deep.
    word, (x0, y0, _, _) = _word_at(*at)
    for k in range(20):
        y = y0 + 2 + k * 0.6123
        violations = _check_at(_rect(x0 - 50, y, x0 + 2e-6, y + 1e-4) + word, *at)
        assert len(violations) == 1, k
        assert violations[0].depth_px == pytest.approx(2e-6, abs=1e-9), k


@pytest.mark.parametrize("at", [(2.0, 18.0), (100.0, 100.0)])
@pytest.mark.parametrize("arm", [1e-12, 5e-7, 9e-7])
def test_an_l_shaped_sliver_is_thin_at_its_corner_too(at: tuple[float, float], arm: float) -> None:
    # Red paint, then white paint over all of it but an L whose two arms are ``arm`` px thick and meet at the middle
    # of the text: one corner computed two ways. Each point of the corner square has a long run along x (in one arm)
    # and a long run along y (in the other); but the arm along x is thin across y, so not tall, and the tall arm along
    # y, corner included, is thin across x. It is never a hit; only thin red ink reaches deeper than EPSILON, and the
    # check raises.
    word, (x0, y0, x1, y1) = _word_at(*at)
    xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
    for white in (_rect(xm + arm, ym + arm, x1 + 5, y1 + 5, 'fill="white"'),
                  _rect(xm + arm, ym, x1 + 5, y1 + 5, 'fill="white"')):  # and one arm alone
        with pytest.raises(ValueError, match="thinner than EPSILON"):
            _check_at(_rect(xm, ym, x1 + 5, y1 + 5) + white + word, *at)


def test_one_corner_computed_two_ways_inside_the_text_is_never_a_hit() -> None:
    # As ``test_one_edge_computed_two_ways_is_never_a_hit``, with the red rectangle's corner at the text's middle:
    # where the sliver along either edge, or at the corner, falls on the red side, it is thin ink deeper than
    # EPSILON and the check raises; it is never a hit on the red paint.
    x0, x1, top, bottom = XM, X1 + 5, YM, Y1 + 5
    cx, cy = 137.3, 91.7
    for k in range(1, 200):
        degrees = 1.37 * k
        turn = math.radians(degrees)

        def turned(x: float, y: float) -> tuple[float, float]:
            dx, dy = x - cx, y - cy
            return cx + dx * math.cos(turn) + dy * math.sin(turn), cy - dx * math.sin(turn) + dy * math.cos(turn)

        corners = " L ".join(f"{x!r},{y!r}" for x, y in map(turned, (x0, x1, x1, x0), (top, top, bottom, bottom)))
        body = (
            _rect(x0, top, x1, bottom, 'fill="red"')
            + f'<path transform="rotate({degrees!r} {cx!r} {cy!r})" d="M {corners} Z" fill="white"/>'
            + WORD_SVG
        )
        try:
            violations = _check(body)
        except ValueError as error:
            assert "thinner than EPSILON" in str(error), degrees
        else:
            assert [_paint(v).order for v in violations] == [1], degrees


# ---- curves -----------------------------------------------------------------------------------------------------
#
# A drawn curve is checked exactly, not as the polygon the reader samples: these cases sit closer to the ink box than
# the sampling's sagitta, so a checker that read the samples alone would miss or invent the hit.


# The circle is sampled every 18 degrees: turned by 9 its samples' chord meets the box's edge 0.246 px short of it.
@pytest.mark.parametrize("degrees", [0.0, 5.73, 9.0])
def test_a_disk_entering_the_ink_box_by_a_fifth_of_a_px_is_a_hit_however_its_samples_turn(degrees: float) -> None:
    radius, cx = 20.0, X0 + 0.2 - 20.0
    disk = f'<circle cx="{cx!r}" cy="{YM!r}" r="{radius!r}" fill="red" transform="rotate({degrees!r} {cx!r} {YM!r})"/>'
    (violation,) = _check(disk + WORD_SVG)
    assert 0.0 < violation.depth_px <= 0.2 + 1e-9


# A real overlap a few EPSILON deep is a hit at every turn of a large disk, however many stops the closer samples put
# inside it; half an EPSILON deep it is noise.
@pytest.mark.parametrize("radius", [50.0, 400.0])
@pytest.mark.parametrize("depth", [2e-6, 3e-6])
def test_a_disk_a_few_epsilon_into_the_ink_box_is_a_hit_at_every_turn(radius: float, depth: float) -> None:
    cx = X0 + depth - radius
    for step in range(40):
        degrees = step * 0.3
        disk = f'<circle cx="{cx!r}" cy="{YM!r}" r="{radius!r}" fill="red" transform="rotate({degrees!r} {cx!r} {YM!r})"/>'
        violations = _check(disk + WORD_SVG)
        assert len(violations) == 1, degrees
        assert 0.0 < violations[0].depth_px <= depth + 1e-9, degrees


@pytest.mark.parametrize("radius", [50.0, 400.0])
def test_a_disk_half_an_epsilon_into_the_ink_box_is_noise(radius: float) -> None:
    cx = X0 + 0.5e-6 - radius
    for degrees in (0.0, 1.5, 4.2):
        disk = f'<circle cx="{cx!r}" cy="{YM!r}" r="{radius!r}" fill="red" transform="rotate({degrees!r} {cx!r} {YM!r})"/>'
        assert _check(disk + WORD_SVG) == (), degrees


def _ring_around_word(inner: float, degrees: float) -> str:
    """A ring of stroke width 2 about the ink box's middle, whose inner edge has radius ``inner``, and the text
    turned by ``degrees`` about that middle (its corners stay at the same distance from it)."""

    ring = f'<circle cx="{XM!r}" cy="{YM!r}" r="{inner + 1!r}" fill="none" stroke="black" stroke-width="2"/>'
    text = f'<text x="100" y="100" {FONT} transform="rotate({degrees!r} {XM!r} {YM!r})">HHH</text>'
    return ring + text


def test_a_ring_a_tenth_of_a_px_clear_of_every_ink_corner_is_no_hit_however_the_text_turns() -> None:
    corner = math.hypot(W / 2, H / 2)
    for step in range(32):
        assert _check(_ring_around_word(corner + 0.1, step / 10)) == (), step / 10
    (violation,) = _check(_ring_around_word(corner - 0.1, 0.0))
    assert 0.0 < violation.depth_px <= 0.1 + 1e-9


def test_a_round_cap_whose_tip_falls_between_two_samples_still_reaches_in() -> None:
    # Width 4: the cap is a disk of radius 2, sampled in canvas angles 2 pi k / 7; turned by pi / 7 the tip lies
    # halfway between two samples, where the samples' chord falls short of it by 2 (1 - cos(pi / 7)) = 0.198 px.
    end = X0 + 0.05 - 2.0
    line = (
        f'<line x1="{end - 50!r}" y1="{YM!r}" x2="{end!r}" y2="{YM!r}" stroke="black" stroke-width="4"'
        ' stroke-linecap="round"/>'
    )
    (violation,) = _check(f'<g transform="rotate({180 / 7!r} {XM!r} {YM!r})">{line}{WORD_SVG}</g>')
    assert 0.0 < violation.depth_px <= 0.05 + 1e-9


# An arc narrower than its stroke: the stroke sweeps past the centre, so a circle of radius 3 stroked 10 wide paints the
# disk of radius 8 (an arc of it, the sector of radius 8 and the opposite sector of radius 2).
@pytest.mark.parametrize("gap", [-0.2, 0.1])
def test_a_circle_narrower_than_its_stroke_paints_the_disk_its_stroke_sweeps(gap: float) -> None:
    cx = X0 - 8.0 - gap
    circle = f'<circle cx="{cx!r}" cy="{YM!r}" r="3" fill="none" stroke="black" stroke-width="10"/>'
    violations = _check(circle + WORD_SVG)
    if gap > 0:
        assert violations == ()
    else:
        (violation,) = violations
        assert 0.0 < violation.depth_px <= -gap + 1e-9


@pytest.mark.parametrize(("sweep", "depth"), [("0 1", min(6.2, H / 2)), ("0 0", 0.2)], ids=["towards", "away"])
def test_a_half_circle_narrower_than_its_stroke_paints_its_opposite_sector_too(sweep: str, depth: float) -> None:
    # A half circle of radius 3 about a centre 1.8 px left of the ink box, stroked 10 wide (butt caps). The half
    # towards the text (sweep flag 1 from the top) reaches 8 - 1.8 px in; the half away from it reaches the text only
    # through the opposite sector (radius 2), 0.2 px in.
    cx = X0 - 1.8
    arc = (f'<path d="M {cx!r},{YM - 3!r} A 3 3 0 {sweep} {cx!r},{YM + 3!r}" fill="none" stroke="black"'
           ' stroke-width="10"/>')
    (violation,) = _check(arc + WORD_SVG)
    assert 0.0 < violation.depth_px <= depth + 1e-9


# ---- the frame --------------------------------------------------------------------------------------------------


def test_a_text_reaching_past_the_frame_violates_by_how_far() -> None:
    shift = X0 - 100  # the ink box's left edge relative to x
    (violation,) = _check(f'<text x="{-shift - 3!r}" y="100" {FONT}>HHH</text>')
    assert (violation.invariant, violation.other) == ("frame", None)
    assert violation.depth_px == pytest.approx(3.0, abs=1e-9)


def test_a_selected_paint_past_the_frame_violates_by_its_fill_or_stroke_and_not_where_it_is_clipped() -> None:
    def paint_violations(body: str) -> list[tuple[str, float]]:
        figure = _figure(body)
        return [(v.invariant, v.depth_px) for v in figure_violations(figure, mode="circular", texts=lambda _t: False,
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
    assert figure_violations(figure, mode="circular", texts=lambda _t: False) == ()


def test_epsilon_is_the_only_tolerance() -> None:
    assert EPSILON == 1e-6
    sliver = _rect(X1 - 1e-7, Y0, X1 + 5, Y1)
    assert _check(sliver + WORD_SVG) == ()
    (violation,) = _check(_rect(X1 - 1e-5, Y0, X1 + 5, Y1) + WORD_SVG)
    assert violation.depth_px == pytest.approx(1e-5, rel=1e-3)
