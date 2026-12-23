"""A Circular label is drawn inside its feature only when its glyphs stay inside the feature's drawn outline
(OV-3649): the embed test read the label's length against the feature's span alone, so a label near the end of its
feature ran into the arrowhead or touched the narrowed outline beside it.

The checks read the drawn SVG alone: each embedded label's glyph box from its text path and the font's ink
(``text_ink``), and its feature's outline from the feature path, less half the path's stroke.
"""

from __future__ import annotations

import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from gbdraw.core.text import text_ink
from gbdraw.labels.circular import EmbeddedPlace
from tests.utils.cli_in_process import run_gbdraw

INPUTS = Path(__file__).parent / "test_inputs"
SESSIONS = Path(__file__).parent.parent / "gbdraw" / "web" / "gallery" / "sessions"
QUALIFIER_PRIORITY = Path(__file__).parent.parent / "examples" / "qualifier_priority.tsv"
SVG = "{http://www.w3.org/2000/svg}"
XLINK = "{http://www.w3.org/1999/xlink}"
_NUMBER = r"-?\d+(?:\.\d+)?(?:e-?\d+)?"
Point = tuple[float, float]

# Feature ids (``data-gbdraw-feature-id``) of the human mitochondrial genome (HmmtDNA.gbk, NC_012920.1).
HMMTDNA_ATP8 = "f31dbd2ba"
HMMTDNA_ND4L = "f63cda8a2"
HMMTDNA_ND6 = "f6b2a293e"


def _draw(tmp_path: Path, gbk: str, *options: str) -> ET.Element:
    return _draw_args(tmp_path, "--gbk", str(INPUTS / gbk), *options)


def _draw_args(tmp_path: Path, *args: str) -> ET.Element:
    result = run_gbdraw(["circular", *args, "-o", "out", "-f", "svg"], cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    return ET.parse(tmp_path / "out.svg").getroot()


def _gene_labels(tmp_path: Path) -> Path:
    path = tmp_path / "cds_gene_qualifier_priority.tsv"
    path.write_text("CDS\tgene\n", encoding="utf-8")
    return path


def _outline(d: str) -> list[Point]:
    """A feature path as a polygon: its moves and lines, and each arc sampled along its circle."""

    points: list[Point] = []
    tokens = re.findall(rf"[MLAZmlaz]|{_NUMBER}", d)
    command = ""
    index = 0
    while index < len(tokens):
        if tokens[index].isalpha():
            command = tokens[index]
            index += 1
            continue
        if command == "A":
            sweep = int(float(tokens[index + 4]))
            x, y = float(tokens[index + 5]), float(tokens[index + 6])
            x0, y0 = points[-1]
            a0 = math.atan2(y0, x0)
            turn = (math.atan2(y, x) - a0) % math.tau if sweep else -((a0 - math.atan2(y, x)) % math.tau)
            r0, r1 = math.hypot(x0, y0), math.hypot(x, y)
            for k in range(1, 64):
                radius = r0 + (r1 - r0) * k / 64
                points.append((radius * math.cos(a0 + turn * k / 64), radius * math.sin(a0 + turn * k / 64)))
            points.append((x, y))
            index += 7
        else:
            points.append((float(tokens[index]), float(tokens[index + 1])))
            index += 2
    return points


def _signed_gap(point: Point, polygon: list[Point]) -> float:
    """The distance from ``point`` to the polygon's outline: positive inside it, negative outside (even-odd rule)."""

    x, y = point
    edges = list(zip(polygon, polygon[1:] + polygon[:1]))
    crossings = sum(1 for (x1, y1), (x2, y2) in edges if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1))
    gap = math.inf
    for (x1, y1), (x2, y2) in edges:
        dx, dy = x2 - x1, y2 - y1
        t = max(0.0, min(1.0, ((x - x1) * dx + (y - y1) * dy) / ((dx * dx + dy * dy) or 1.0)))
        gap = min(gap, math.hypot(x - x1 - t * dx, y - y1 - t * dy))
    return gap if crossings % 2 else -gap


def _glyph_corners(text_path: ET.Element, arc: str) -> list[Point]:
    """The corners of the glyph box an embedded label paints along its text path (``startOffset="50%"``,
    ``text-anchor="middle"``): a clockwise path turns the glyphs' tops outward, an anticlockwise one inward."""

    # The arc may be drawn in several pieces, all on one circle and turning one way.
    values = [float(value) for value in re.findall(_NUMBER, arc)]
    x0, y0, radius, sweep, x1, y1 = values[0], values[1], values[2], int(values[6]), values[-2], values[-1]
    a0, a1 = math.atan2(y0, x0), math.atan2(y1, x1)
    direction = 1 if sweep else -1
    span = (a1 - a0) % math.tau if sweep else (a0 - a1) % math.tau
    size = float(text_path.get("font-size", "nan"))
    ink = text_ink(text_path.text or "", text_path.get("font-family", ""), "normal", text_path.get("font-style", "normal"))
    assert ink is not None
    middle = a0 + direction * span / 2
    band = (radius + ink.bottom * size, radius + ink.top * size) if direction == 1 else (
        radius - ink.top * size, radius - ink.bottom * size
    )
    corners = []
    for along in ((ink.left - ink.advance / 2) * size, (ink.right - ink.advance / 2) * size):
        angle = middle + direction * along / radius
        corners += [(r * math.cos(angle), r * math.sin(angle)) for r in band]
    return corners


def _embedded_glyph_gaps(root: ET.Element) -> dict[str, float]:
    """For each embedded label, by its feature id: how far its glyph box stays inside its feature's outline, past half
    the outline's stroke (negative: the glyphs touch or cross the stroke)."""

    arcs = {path.get("id"): path.get("d", "") for path in root.iter(f"{SVG}path") if path.get("id")}
    outlines: dict[str, list[tuple[list[Point], float]]] = {}
    for path in root.iter(f"{SVG}path"):
        feature_id = path.get("data-gbdraw-feature-id")
        if feature_id and path.get("fill", "none") != "none":
            outlines.setdefault(feature_id, []).append((_outline(path.get("d", "")), float(path.get("stroke-width") or 0)))
    gaps = {}
    for text in root.iter(f"{SVG}text"):
        text_path = text.find(f"{SVG}textPath")
        feature_id = text.get("data-label-feature-id")
        if text_path is None or not feature_id:
            continue
        corners = _glyph_corners(text_path, arcs[(text_path.get(f"{XLINK}href") or text_path.get("href", ""))[1:]])
        gaps[feature_id] = max(
            min(_signed_gap(corner, polygon) for corner in corners) - 0.5 * stroke
            for polygon, stroke in outlines[feature_id]
        )
    return gaps


@pytest.mark.parametrize(
    ("gbk", "options"),
    [
        pytest.param(
            # ATP8 runs into its arrowhead once its length is read at the lane centre without the outline (H-CLI-11).
            "HmmtDNA.gbk",
            ("-k", "CDS,rRNA,tRNA", "--feature_shape", "CDS=arrow", "--arrow_shaft_width_ratio", "0.72",
             "--resolve_overlaps", "--separate_strands", "--track_type", "spreadout", "--labels", "both",
             "--block_stroke_width", "1.5"),
            id="human-mitochondrion-narrow-shafts",
        ),
        pytest.param(
            # ndhH touched its arrowhead's stroke; petA crosses its head when read at the lane centre alone.
            "NC_001879.gbk",
            ("-k", "CDS,rRNA,tRNA", "--qualifier_priority", str(QUALIFIER_PRIORITY), "--separate_strands",
             "--track_type", "tuckin", "--labels", "both", "--label_placement", "radial", "--block_stroke_width", "1"),
            id="tobacco-plastome",
        ),
    ],
)
def test_embedded_labels_keep_their_glyphs_inside_the_drawn_outline(
    tmp_path: Path, gbk: str, options: tuple[str, ...]
) -> None:
    """OV-3649: every embedded label's glyphs clear its feature's stroke, beside arrowheads too."""

    extra = ("--qualifier_priority", str(_gene_labels(tmp_path))) if gbk == "HmmtDNA.gbk" else ()
    gaps = _embedded_glyph_gaps(_draw(tmp_path, gbk, *extra, *options))

    assert len(gaps) >= 10
    assert {feature_id: round(gap, 2) for feature_id, gap in gaps.items() if gap < 0.0} == {}


def test_the_tobacco_gallery_figure_keeps_embedded_glyphs_inside_the_drawn_outline(tmp_path: Path) -> None:
    """OV-3649: in the Gallery tobacco plastome ndhD touched its arrowhead's stroke, and psbC ran into its head once
    its length was read at the lane centre without the outline."""

    gaps = _embedded_glyph_gaps(_draw_args(tmp_path, "--session", str(SESSIONS / "tobacco-chloroplast.gbdraw")))

    assert len(gaps) >= 10
    assert {feature_id: round(gap, 2) for feature_id, gap in gaps.items() if gap < 0.0} == {}


def test_a_label_whose_glyphs_clear_its_outline_is_drawn_inside_an_outer_lane(tmp_path: Path) -> None:
    """OV-3649: the embed length was read at the axis radius as well as the lane centre, so on a lane outside the
    axis ND4L went outside although its glyphs clear its outline; it is read at the lane centre alone now."""

    gaps = _embedded_glyph_gaps(
        _draw(
            tmp_path, "HmmtDNA.gbk", "--qualifier_priority", str(_gene_labels(tmp_path)), "--separate_strands",
            "--track_type", "middle", "--labels", "out",
        )
    )

    assert HMMTDNA_ND4L in gaps
    assert gaps[HMMTDNA_ND4L] > 0.0


def test_a_label_whose_glyphs_clear_its_outline_is_drawn_inside_a_lane_inside_the_axis(tmp_path: Path) -> None:
    """OV-3649: on the minus-strand lane of ``--separate_strands``, inside the axis, "ND6 prot" fits inside ND6's
    drawn outline; the 1.1x span test at the lane centre put it outside although its glyphs clear the outline."""

    label_table = tmp_path / "labels.tsv"
    label_table.write_text(
        "record_id\tfeature_type\tqualifier\tvalue\tlabel_text\n*\t*\tlabel\t^NADH dehydrogenase subunit 6$\tND6 prot\n",
        encoding="utf-8",
    )
    root = _draw(
        tmp_path, "HmmtDNA.gbk", "--label_table", str(label_table), "--separate_strands", "--track_type", "tuckin",
        "--labels", "out",
    )
    labels = {
        text.get("data-label-feature-id"): "".join(text.itertext())
        for text in root.iter(f"{SVG}text")
        if text.get("data-label-feature-id")
    }
    gaps = _embedded_glyph_gaps(root)

    assert labels[HMMTDNA_ND6] == "ND6 prot"
    assert HMMTDNA_ND6 in gaps
    assert gaps[HMMTDNA_ND6] > 0.0
    assert min(gaps.values()) > 0.0


# Feature id of gp23 in the Staphylococcus aureus plasmid of the label-fit tests (NC_005856.1.gb).
P1_GP23 = "f9ef2b7ed"


def test_a_label_whose_centred_glyphs_cross_its_arrowhead_slides_along_its_feature(tmp_path: Path) -> None:
    """OV-3649: at 14 pt the glyphs of gp23, centred on its feature, cross its arrowhead by 0.7 px. Drawn outside
    instead, the inner labels no longer fit and the figure that drew before was refused; the label slides back
    along its feature until its glyphs clear the outline."""

    root = _draw(
        tmp_path, "NC_005856.1.gb", "--separate_strands", "--track_type", "tuckin", "--labels", "both",
        "--legend", "right", "--label_font_size", "14",
    )
    gaps = _embedded_glyph_gaps(root)

    assert P1_GP23 in gaps
    assert min(gaps.values()) > 0.0



def _place_beside(
    obstacle_bp: tuple[float, float],
    obstacle_radii: tuple[float, float],
    head_bp: tuple[float, float] | None = None,
) -> EmbeddedPlace:
    """Where a label 300 bp wide, centred on 500 in the block 0..1000 of a 10 kbp record (glyph band 99..101 px, its
    lane wider), is drawn when one block of a feature drawn over its own covers ``obstacle_bp`` between
    ``obstacle_radii``; with ``head_bp`` (shoulder, tip), that block is an arrowhead wider than its shaft: across the
    whole lane at the shoulder, narrowing to ``obstacle_radii`` at the tip."""

    from gbdraw.labels.circular import EmbeddedGlyphBox, EmbeddedObstacle, embedded_label_place
    from gbdraw.svg.circular_features import CircularOutline

    total_length = 10_000

    def radii_at(position: float) -> tuple[float, float]:
        if head_bp is None or position < head_bp[0]:
            return obstacle_radii
        share = min(1.0, (position - head_bp[0]) / (head_bp[1] - head_bp[0]))
        return 0.0, 1000.0 + (obstacle_radii[1] - 1000.0) * share

    half_px = 0.5 * 300 * 2 * math.pi * 100.0 / total_length
    steps = () if head_bp is None else (head_bp[0],)
    obstacle = EmbeddedObstacle(*obstacle_bp, CircularOutline(radii_at, steps))
    return embedded_label_place(
        EmbeddedGlyphBox(-half_px, half_px, -1.0, 1.0), 100.0, 0.0, 500.0, total_length,
        lambda _position: (0.0, 1000.0), (0.0, 1000.0), 0.5, lambda: (obstacle,),
    )


# Half a stroke (0.5 px) along the band's inner radius (99 px) of the 10 kbp record of ``_place_beside``, in bp.
HALF_STROKE_BP = 0.5 * 10_000 / (2 * math.pi * 99.0)


def test_an_embedded_label_slides_to_the_part_of_its_feature_no_other_feature_covers() -> None:
    """OV-4182: a feature drawn over the middle of the label's own hides the letters there; the label slides to the
    nearest uncovered stretch that holds it, clear of the other block's stroke."""

    middle = _place_beside((400.0, 700.0), (0.0, 1000.0)).middle

    assert middle is not None
    assert 235.0 < middle <= 250.0 - HALF_STROKE_BP


def test_an_embedded_label_goes_outside_when_no_uncovered_stretch_holds_it() -> None:
    """OV-4182: covered from 200 to 900, neither end of the block holds the 300 bp label. Only the feature drawn over
    its own keeps it out: its own outline holds it centred, where it would print if it overprints another embedded
    label (OV-4292)."""

    assert _place_beside((200.0, 900.0), (0.0, 1000.0)) == EmbeddedPlace(None, 500.0)


def test_an_embedded_label_stays_centred_beside_a_shape_that_does_not_reach_its_letters() -> None:
    """OV-4182: a shape drawn over the block but below the glyph band (here a narrow shaft) leaves the letters in
    view."""

    assert _place_beside((300.0, 700.0), (0.0, 97.0)) == EmbeddedPlace(500.0)


def test_an_embedded_label_keeps_clear_of_the_shoulder_of_an_arrowhead_beside_it() -> None:
    """OV-4182: beside a narrow shaft the letters stay in view up to the arrowhead's shoulder, where the shape
    widens across the lane; they end half a stroke before it."""

    middle = _place_beside((300.0, 700.0), (0.0, 97.0), head_bp=(450.0, 700.0)).middle

    assert middle is not None
    assert 285.0 < middle <= 300.0 - HALF_STROKE_BP


def test_an_embedded_label_keeps_clear_of_an_arrowhead_its_letters_pass_over() -> None:
    """OV-4182: letters from the narrow shaft to past the tip of a short arrowhead have both ends in view while the
    shoulder between them crosses them: read at the shoulder, the label slides on past the tip."""

    middle = _place_beside((300.0, 520.0), (0.0, 97.0), head_bp=(450.0, 520.0)).middle

    assert middle is not None
    assert 520.0 + HALF_STROKE_BP <= middle - 150.0 < 535.0


def test_a_block_refused_before_the_search_holds_the_glyphs_at_no_position(monkeypatch: pytest.MonkeyPatch) -> None:
    """The embed decision refuses a block too short for a label's glyphs and their clearance before it searches the
    block (``_block_can_hold_glyphs``), to spare the search for the many labels longer than their features. Over
    blocks from about 30 bp shorter to 30 bp longer than that, on both halves of the circle (the text runs both ways), the
    decision is the same with and without the early refusal, and the refusal takes part."""

    from gbdraw.labels import circular
    from gbdraw.labels.circular import EmbeddedGlyphBox, embedded_label_place

    total_length, radius, clearance = 10_000, 100.0, 0.5
    glyphs = EmbeddedGlyphBox(-20.0, 22.0, -1.0, 3.0)

    def decisions() -> list[float | None]:
        return [
            embedded_label_place(
                glyphs, radius, 4.0, middle, total_length, lambda _position: (0.0, 1000.0),
                (middle - half_span, middle + half_span), clearance,
            ).middle
            for middle in (1_000.0, 5_000.0)
            for half_span in (310.0 + 0.5 * step for step in range(120))
        ]

    refused = 0
    real = circular._block_can_hold_glyphs

    def counting(*args: object) -> bool:
        nonlocal refused
        holds = real(*args)
        refused += not holds
        return holds

    monkeypatch.setattr(circular, "_block_can_hold_glyphs", counting)
    with_refusal = decisions()
    monkeypatch.setattr(circular, "_block_can_hold_glyphs", lambda *_args: True)
    assert decisions() == with_refusal
    assert 0 < refused < len(with_refusal) and any(middle is not None for middle in with_refusal)


def test_the_margin_over_several_drawn_over_blocks_is_the_least_over_each_alone() -> None:
    """The margin of a label's glyphs over the blocks drawn over its own is the least of the margins over each block
    alone, whatever their order: the shoulder steps of one block's outline (an arrowhead wider than its shaft) do not
    change how another block's edges are read, and a shoulder at bp 0 is read like any other."""

    from gbdraw.labels.circular import (
        EmbeddedGlyphBox,
        EmbeddedObstacle,
        EmbeddedTextPath,
        embedded_glyphs_obstacle_margin_px,
    )
    from gbdraw.svg.circular_features import CircularOutline

    total_length, middle = 10_000, 500.0
    path, glyphs = EmbeddedTextPath(100.0, False), EmbeddedGlyphBox(-40.0, 40.0, -1.0, 3.0)

    def slanted(position: float) -> tuple[float, float]:
        share = min(1.0, max(0.0, (position - 600.0) / 100.0))
        return 104.0 - 4.0 * share, 120.0

    shouldered = EmbeddedObstacle(4000.0, 4100.0, CircularOutline(lambda _position: (90.0, 110.0), (4050.0,)))
    shoulder_at_zero = EmbeddedObstacle(9000.0, 9999.0, CircularOutline(lambda _position: (90.0, 110.0), (0.0,)))
    slanted_edge = EmbeddedObstacle(600.0, 700.0, CircularOutline(slanted, ()))

    def margin(*obstacles: EmbeddedObstacle) -> float:
        return embedded_glyphs_obstacle_margin_px(path, glyphs, middle, total_length, obstacles)

    for other in (shouldered, shoulder_at_zero):
        least = min(margin(other), margin(slanted_edge))
        assert margin(other, slanted_edge) == pytest.approx(least, abs=1e-12)
        assert margin(slanted_edge, other) == pytest.approx(least, abs=1e-12)


def test_a_hidden_label_meets_another_embedded_label_by_the_rule_of_the_fit_count() -> None:
    """OV-4292: a hidden label is drawn inside, overprinting another embedded label, where its letters meet that
    label's as the fit count reads them (``_touching``): sectors that only touch meet while no label is drawn radially,
    so also under radial placement once no label is drawn outside (``--label_rendering embedded_only``), and do not
    while a label is drawn outside under radial placement."""

    from gbdraw.labels.circular import _PreparedLabels

    total_length = 10_000

    def label(order: int, center_radius_px: float, *, embedded: bool) -> dict[str, object]:
        # A quarter of the centre radius wide: every label covers the same arc, a quarter radian.
        return {
            "input_order": order, "middle": 2_500.0, "width_px": 0.25 * center_radius_px, "height_px": 4.0,
            "feature_center_radius_px": center_radius_px, "is_embedded": embedded,
        }

    def drawn_inside(*, radial: bool, drawn_outside: bool) -> bool:
        # The sectors 98..102 px and 102..106 px over the same arc share the arc at 102 px: they only touch.
        prepared = _PreparedLabels(embedded=[label(0, 100.0, embedded=True)])
        outside, inside = label(1, 104.0, embedded=False), label(1, 104.0, embedded=True)
        prepared.hidden.append((outside, inside))
        if drawn_outside:
            prepared.outer.append(outside)
        prepared.overprint_hidden(total_length, radial=radial)
        assert (outside in prepared.outer) == (drawn_outside and inside not in prepared.embedded)
        return inside in prepared.embedded

    assert drawn_inside(radial=False, drawn_outside=True)
    assert drawn_inside(radial=True, drawn_outside=False)
    assert not drawn_inside(radial=True, drawn_outside=True)
