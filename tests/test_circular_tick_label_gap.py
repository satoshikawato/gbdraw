"""The scale's tick labels keep their margin from the track next to them, whatever that track draws.

A Circular tick label keeps ``circular_tick_label_margin_px`` from its own tick marks and from the paint of the row
beside it (the depth area, the GC content or GC skew line, feature blocks), measured from the letters' ink. The
figures are drawn through the command and read back from the SVG (``tests.utils.svg_figure``): the gap is the
distance from each glyph's ink box to the nearest drawn edge of another track's paint, less half its stroke.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from gbdraw.config.toml import load_config_toml
from gbdraw.diagrams.circular.radial_layout import _labels_shortfall
from gbdraw.layout.circular import RadialBand
from gbdraw.layout.circular_ink import CircularInkRing, CircularTextInk
from gbdraw.svg.circular_ticks import circular_tick_label_margin_px
from tests.utils.cli_in_process import run_gbdraw
from tests.utils.svg_figure import DrawnFigure, read_figure

INPUTS = Path(__file__).parent / "test_inputs"
# The paint of a row beside the tick labels. Leaders and label backings follow their labels, not the rows.
_ROW_PAINT = frozenset({"feature", "track", "axis", "region-mark", "region-band"})
# How far a glyph's ink box may come nearer than the margin as the reader measures it: the drawn outlines sample
# curves to about 0.25 px (a circle's chords stand inside it).
_TOLERANCE_PX = 0.3


def _segment_distances(points: np.ndarray, starts: np.ndarray, ends: np.ndarray) -> np.ndarray:
    along = ends - starts
    length = (along**2).sum(axis=1)
    length[length == 0.0] = 1e-18
    offset = points[:, None, :] - starts[None, :, :]
    t = np.clip((offset * along[None]).sum(axis=2) / length[None], 0.0, 1.0)
    nearest = starts[None] + t[..., None] * along[None]
    return np.sqrt(((points[:, None, :] - nearest) ** 2).sum(axis=2))


def _polygon_gap(glyph: np.ndarray, outline: np.ndarray) -> float:
    glyph_starts, glyph_ends = glyph, np.roll(glyph, -1, axis=0)
    outline_starts, outline_ends = (outline, outline) if len(outline) < 2 else (outline[:-1], outline[1:])
    return float(
        min(
            _segment_distances(glyph, outline_starts, outline_ends).min(),
            _segment_distances(outline, glyph_starts, glyph_ends).min(),
        )
    )


def tick_label_row_gaps(figure: DrawnFigure) -> dict[str, float]:
    """The smallest gap from any tick label's letters to each other row's paint, by paint kind and slot."""

    gaps: dict[str, float] = {}
    for text in figure.texts_of("tick-label"):
        glyphs = [np.asarray(part, dtype=float) for part in text.parts]
        low = np.min([glyph.min(axis=0) for glyph in glyphs], axis=0) - 12.0
        high = np.max([glyph.max(axis=0) for glyph in glyphs], axis=0) + 12.0
        for paint in figure.paints:
            if paint.kind not in _ROW_PAINT or paint.slot_id == text.slot_id:
                continue
            for outline in paint.outlines:
                points = np.asarray(outline, dtype=float)
                if (points.max(axis=0) < low).any() or (points.min(axis=0) > high).any():
                    continue
                gap = min(_polygon_gap(glyph, points) for glyph in glyphs) - 0.5 * paint.stroke_px
                key = f"{paint.kind}:{paint.slot_id}"
                gaps[key] = min(gap, gaps.get(key, np.inf))
    return gaps


def _depth_table(path: Path, record_id: str, length: int, depth: int) -> Path:
    path.write_text("".join(f"{record_id}\t{position}\t{depth}\n" for position in range(1, length + 1)))
    return path


_HMMT = str(INPUTS / "HmmtDNA.gbk")
_HMMT_ID, _HMMT_LENGTH = "NC_012920.1", 16569

# (name, arguments, whether it draws a depth table): the depth table holds one depth everywhere, so the depth area
# reaches its band's edge under every label.
_CASES = {
    "depth next to labels inside": (["--gbk", _HMMT], True),
    "depth next to labels outside": (
        [
            "--gbk",
            _HMMT,
            "--circular_track_slot",
            "depth:depth",
            "--circular_track_slot",
            "ticks:ticks@tick_label_layout=label_out_tick_in",
            "--circular_track_slot",
            "features:features",
            "--circular_track_axis_index",
            "1",
        ],
        True,
    ),
    # The GC content line of this record peaks at the outer edge of its band under a label.
    "GC content next to labels inside": (
        ["--gbk", str(INPUTS / "AP027078.gb"), "--separate_strands", "--track_type", "tuckin"],
        False,
    ),
    "GC skew next to labels inside": (
        ["--gbk", _HMMT, "--circular_track_order", "features,ticks,gc_skew,gc_content"],
        False,
    ),
    "features next to labels inside": (
        [
            "--gbk",
            _HMMT,
            "--circular_track_slot",
            "ticks:ticks@tick_label_layout=label_in_tick_out",
            "--circular_track_slot",
            "features:features",
            "--circular_track_axis_index",
            "0",
        ],
        False,
    ),
    "default figure": (["--gbk", _HMMT], False),
}


@pytest.mark.circular
@pytest.mark.parametrize("name", sorted(_CASES))
def test_tick_labels_keep_their_margin_from_the_row_beside_them(name: str, tmp_path: Path) -> None:
    arguments, draws_depth = _CASES[name]
    depth = (
        ["--depth_track", str(_depth_table(tmp_path / "depth.tsv", _HMMT_ID, _HMMT_LENGTH, 60))] if draws_depth else []
    )
    result = run_gbdraw(["circular", *arguments, *depth, "-o", "figure", "-f", "svg"], cwd=tmp_path)
    assert result.returncode == 0, result.stderr

    cfg = load_config_toml("gbdraw.data", "config.toml")
    ticks = cfg["objects"]["ticks"]
    margin_px = circular_tick_label_margin_px(float(ticks["tick_labels"]["font_size"]), float(ticks["tick_width"]))
    gaps = tick_label_row_gaps(read_figure(tmp_path / "figure.svg"))
    assert gaps, "no row paint was read near the tick labels"
    near = {key: round(gap, 3) for key, gap in gaps.items() if gap < margin_px - _TOLERANCE_PX}
    assert not near, f"tick labels nearer than their {margin_px:.2f} px margin to: {near}"


# A label as the layout reads it: its line box from 100 to 116 px over turns 0 to 0.02, and one glyph whose ink stands
# 2.5 px inside the box's inner edge (a cap height below the font's ascent) over turns 0.005 to 0.015.
_BOX = CircularInkRing(RadialBand(100.0, 116.0), 0.0, 0.02)
_GLYPH = CircularInkRing(RadialBand(102.5, 113.0), 0.005, 0.015)
# How near paint 0.001 turn (0.644 px along the circle at the glyph's inner edge) past the glyph's rays may come.
_REACH_BESIDE = 3.1 * np.sqrt(1.0 - (0.001 * 2 * np.pi * 102.5 / 3.1) ** 2)


@pytest.mark.circular
@pytest.mark.parametrize(
    ("paint", "shortfall"),
    [
        # Within the margin of the box, but not of the letters: the row beside it stays where it is.
        (CircularInkRing(RadialBand(90.0, 99.0)), 0.0),
        # Within the margin of the letters: the label keeps the margin from the paint, measured from its box.
        (CircularInkRing(RadialBand(90.0, 100.0)), 3.1),
        # Beside the glyph's rays, 0.644 px along the circle past them, nearer than sqrt(3.1² - 0.644²) to its letters.
        (CircularInkRing(RadialBand(90.0, 101.0), 0.0, 0.004), _REACH_BESIDE + 1.0),
        # Under the box but farther along the circle from the letters than the margin.
        (CircularInkRing(RadialBand(90.0, 101.0), 0.0, 0.0001), 0.0),
    ],
)
def test_a_label_asks_for_room_only_where_paint_comes_near_its_letters(
    paint: CircularInkRing, shortfall: float
) -> None:
    label = CircularTextInk(_BOX, (_GLYPH,))
    assert _labels_shortfall((label,), (paint,), 3.1, inward=True) == pytest.approx(shortfall, abs=1e-6)
