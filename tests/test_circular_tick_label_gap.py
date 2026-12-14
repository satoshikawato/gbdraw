"""The scale's tick labels keep their margin from the track next to them, whatever that track draws.

A Circular tick label keeps ``circular_tick_label_margin_px`` from its own tick marks and from the paint of the row
beside it (the depth area, the GC content or GC skew line, feature blocks), measured from the letters' ink. The
figures are drawn through the command and read back from the SVG (``tests.utils.svg_figure``): the gap is the
distance from each glyph's ink box to the nearest drawn edge of another track's paint, less half its stroke.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.config.toml import load_config_toml
from gbdraw.diagrams.circular.radial_layout import _labels_shortfall
from gbdraw.layout.circular import RadialBand
from gbdraw.layout.circular_ink import CircularInkRing, CircularTextInk
from gbdraw.svg.circular_ticks import circular_tick_label_margin_px
from tests.utils.cli_in_process import run_gbdraw
from tests.utils.svg_figure import DrawnFigure, read_figure

INPUTS = Path(__file__).parent / "test_inputs"
# The paint of a row beside the tick labels. Leaders and label backings follow their labels, not the rows.
_ROW_PAINT = frozenset({"feature", "track", "axis", "region-mark", "region-band", "region-highlight"})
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


def _depth(tmp_path: Path) -> list[str]:
    """One depth everywhere, so the depth area reaches its band's edge under every label."""

    return [
        "--gbk",
        _HMMT,
        "--depth_track",
        str(_depth_table(tmp_path / "depth.tsv", _HMMT_ID, _HMMT_LENGTH, 60)),
    ]


def _two_skews(tmp_path: Path) -> list[str]:
    """A record whose first half is G-rich and second half C-rich: the GC skew line runs along one edge of its band
    over each half, under the labels there."""

    path = tmp_path / "two_skews.gbk"
    record = SeqRecord(
        Seq("GGCAT" * 1650 + "GCCAT" * 1650),
        id="two_skews",
        name="two_skews",
        description="two skews",
        annotations={"molecule_type": "DNA", "topology": "circular"},
    )
    SeqIO.write(record, path, "genbank")
    return ["--gbk", str(path)]


def _hmmt_with(tmp_path: Path, start: int, end: int, kinds: frozenset[str]) -> Path:
    """HmmtDNA.gbk with its source and only the features of ``kinds`` that lie within ``start``..``end`` (0-based)."""

    record = SeqIO.read(_HMMT, "genbank")
    record.features = [
        feature
        for feature in record.features
        if feature.type == "source"
        or (feature.type in kinds and int(feature.location.start) >= start and int(feature.location.end) <= end)
    ]
    path = tmp_path / f"hmmt_{start}_{end}.gbk"
    SeqIO.write(record, path, "genbank")
    return path


_LABELS_INSIDE_FEATURES = [
    "--circular_track_slot",
    "ticks:ticks@tick_label_layout=label_in_tick_out",
    "--circular_track_slot",
    "features:features",
    "--circular_track_axis_index",
    "0",
]


def _lone_misc_feature(tmp_path: Path) -> list[str]:
    """One misc_feature (3107), under the "3 kbp" label."""

    path = _hmmt_with(tmp_path, 3106, 3107, frozenset({"misc_feature"}))
    return ["--gbk", str(path), "-k", "misc_feature", *_LABELS_INSIDE_FEATURES]


# name: the arguments, or a function that writes the inputs into the test's folder and returns the arguments.
_CASES: dict[str, list[str] | Callable[[Path], list[str]]] = {
    "depth next to labels inside": _depth,
    # The depth band packed against the outward-facing labels' band, without the slots' gaps.
    "depth next to labels outside": lambda tmp_path: [
        *_depth(tmp_path),
        "--circular_track_slot",
        "depth:depth@inner_gap_px=0",
        "--circular_track_slot",
        "ticks:ticks@tick_label_layout=label_out_tick_in,outer_gap_px=0",
        "--circular_track_slot",
        "features:features",
        "--circular_track_axis_index",
        "0",
    ],
    # The GC content line of this record peaks at the outer edge of its band under a label.
    "GC content next to labels inside": [
        "--gbk",
        str(INPUTS / "AP027078.gb"),
        "--separate_strands",
        "--track_type",
        "tuckin",
    ],
    "GC skew next to labels inside": lambda tmp_path: [
        *_two_skews(tmp_path),
        "--circular_track_order",
        "features,ticks,gc_skew,gc_content",
    ],
    "features next to labels inside": ["--gbk", _HMMT, *_LABELS_INSIDE_FEATURES],
    "lone misc_feature next to labels inside": _lone_misc_feature,
    "default figure": ["--gbk", _HMMT],
}


def _draw(tmp_path: Path, arguments: list[str]) -> DrawnFigure:
    result = run_gbdraw(["circular", *arguments, "-o", "figure", "-f", "svg"], cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    return read_figure(tmp_path / "figure.svg")


@pytest.mark.circular
@pytest.mark.parametrize("name", sorted(_CASES))
def test_tick_labels_keep_their_margin_from_the_row_beside_them(name: str, tmp_path: Path) -> None:
    case = _CASES[name]
    figure = _draw(tmp_path, case(tmp_path) if callable(case) else case)

    cfg = load_config_toml("gbdraw.data", "config.toml")
    ticks = cfg["objects"]["ticks"]
    margin_px = circular_tick_label_margin_px(float(ticks["tick_labels"]["font_size"]), float(ticks["tick_width"]))
    gaps = tick_label_row_gaps(figure)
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
    assert _labels_shortfall((label,), (paint,), 0.0, 3.1, inward=True) == pytest.approx(shortfall, abs=1e-6)


@pytest.mark.circular
@pytest.mark.parametrize(
    ("paint", "shortfall"),
    [
        # Outside the box, 4 px past the glyph's outer edge (113): farther than the margin from the letters.
        (CircularInkRing(RadialBand(117.0, 130.0)), 0.0),
        # 2 px past the letters, inside the box: the label keeps the margin from the paint, measured from its box.
        (CircularInkRing(RadialBand(115.0, 130.0)), 4.1),
    ],
)
def test_a_label_asks_for_room_outward_only_where_paint_comes_near_its_letters(
    paint: CircularInkRing, shortfall: float
) -> None:
    label = CircularTextInk(_BOX, (_GLYPH,))
    assert _labels_shortfall((label,), (paint,), 0.0, 3.1, inward=False) == pytest.approx(shortfall, abs=1e-6)


@pytest.mark.circular
@pytest.mark.parametrize(
    ("kept_px", "shortfall"),
    [
        # The room the row keeps from its band already takes the paint past the margin from the letters.
        (1.0, 1.0),
        # Not far enough: the label keeps the margin from the paint, measured from its box, as without that room.
        (0.5, 3.1),
        # No paint near the letters: what the row keeps from its band stands.
        (2.0, 2.0),
    ],
)
def test_a_row_keeps_its_band_room_and_more_only_where_its_paint_nears_the_letters(
    kept_px: float, shortfall: float
) -> None:
    label = CircularTextInk(_BOX, (_GLYPH,))
    paint = CircularInkRing(RadialBand(90.0, 100.0))
    assert _labels_shortfall((label,), (paint,), kept_px, 3.1, inward=True) == pytest.approx(shortfall, abs=1e-6)
    assert _labels_shortfall((label,), (), kept_px, 3.1, inward=True) == kept_px


def _feature_row_reach(figure: DrawnFigure) -> tuple[float, float]:
    """The nearest and farthest radius of the feature blocks' paint, about the axis circle's centre."""

    axis = np.concatenate(
        [
            np.asarray(outline, dtype=float)
            for paint in figure.paints
            if paint.kind == "axis"
            for outline in paint.outlines
        ]
    )
    centre = 0.5 * (axis.max(axis=0) + axis.min(axis=0))
    radii = [
        (
            np.hypot(*(np.asarray(outline, dtype=float) - centre).T),
            0.5 * paint.stroke_px,
        )
        for paint in figure.paints
        if paint.kind == "feature"
        for outline in paint.outlines
    ]
    return min(float(r.min()) - half for r, half in radii), max(float(r.max()) + half for r, half in radii)


@pytest.mark.circular
def test_a_feature_row_keeps_its_band_room_from_the_labels_beside_it(
    tmp_path: Path,
) -> None:
    """A feature row beside the labels keeps its band room from them: a lone tRNA far from every label (TRNW,
    5512..5579) and ATP8/ATP6 (8366..9207), whose blocks stand under a label 4.7 px from its letters (beyond the
    margin), place the row at one radius. A row moves further only where a block comes within the margin of a label's
    letters (see the lone ``misc_feature`` case above)."""

    reaches = []
    for name, (start, end, kinds) in {
        "trnw": (5511, 5579, frozenset({"tRNA"})),
        "atp86": (8365, 9207, frozenset({"CDS"})),
    }.items():
        folder = tmp_path / name
        folder.mkdir()
        path = _hmmt_with(folder, start, end, kinds)
        reaches.append(
            _feature_row_reach(
                _draw(
                    folder,
                    [
                        "--gbk",
                        str(path),
                        "-k",
                        ",".join(sorted(kinds)),
                        *_LABELS_INSIDE_FEATURES,
                    ],
                )
            )
        )
    assert reaches[0] == pytest.approx(reaches[1], abs=0.01)
