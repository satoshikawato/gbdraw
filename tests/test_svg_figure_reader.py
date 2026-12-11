"""The reader of a drawn figure (``tests.utils.svg_figure``) reads what a renderer draws, where it draws it.

Each hand-written figure pins one rule; its expected numbers are worked out here by hand or from gbdraw's text
measurement owner, never from the reader's own helpers. Two real renders then check invariants that hold whatever
the numbers are.
"""

from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import pytest

from gbdraw.core.text import text_ink, text_ink_offsets
from tests.utils.cli_in_process import run_gbdraw
from tests.utils.svg_figure import ConvexPolygon, DrawnFigure, read_figure

REPO_ROOT = Path(__file__).resolve().parents[1]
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
        f'<rect data-label-feature-id="f1" width="5" height="5" fill="white"/></g></g>'
        f'<g data-gbdraw-role="record-definition" data-gbdraw-record-id="NC_1"><text {font}>Homo</text>'
        f'<text {font}>sapiens</text></g>'
        f'<g id="legend"><g data-legend-key="CDS"><rect width="5" height="5" fill="red"/><text {font}>CDS</text></g></g>'
        f'<g id="length_bar"><line x1="0" y1="0" x2="5" y2="0" stroke="black"/><text {font}>1 kbp</text></g>'
        f'<g id="Axis"><circle r="10" fill="none" stroke="black"/></g>'
        f'<g data-gbdraw-annotation-mark="region" id="ann1"><rect width="5" height="5" fill="red"/>'
        f'<text {font}>region</text></g>'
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
        ("region-label", "ann2", "R2", None, None),
        ("title", "title", "Title", None, None),
        ("unmarked", "ruler", "500", None, None),
    ]
    assert [(p.kind, p.identity) for p in figure.paints] == [
        ("tick-mark", "ticks"),
        ("track", "gc"),
        ("feature", "f1"),
        ("leader", "f1"),
        ("label-backing", "f1"),
        ("legend", "CDS"),
        ("other", "length_bar"),
        ("axis", "Axis"),
        ("region-mark", "ann1"),
        ("label-backing", "ann2"),
    ]
    assert [(t.slot_id, t.renderer, t.record_index, len(t.paints), len(t.texts)) for t in figure.tracks] == [
        ("ticks", "ticks", 2, 1, 1),
        ("gc", "gc_content", 2, 4, 1),
    ]


@pytest.mark.parametrize(
    ("body", "message"),
    [
        ('<g transform="perspective(3)"><rect width="1" height="1"/></g>', "transform"),
        ('<path d="M 0,0 B 1,2" stroke="black"/>', "path|command"),
        (f'<text font-family="{SANS}" font-size="10">a<tspan x="4">b</tspan></text>', "tspan"),
    ],
    ids=["unknown transform", "unknown path command", "tspan with its own x"],
)
def test_what_cannot_be_read_exactly_raises(body: str, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        _figure(body)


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
