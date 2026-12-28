#!/usr/bin/env python3
"""Generate the shared Legend layout vectors (Python's results, exact).

``tests/fixtures/legend_layout_vectors.json`` holds inputs and Python's own
results for:

- caption measurement (``legend_caption_box``: ``drawn_text_box`` of a literal
  caption, the runs of a caption written with ``<i>``);
- the Legend of every Gallery Session Result, and edited copies of it (rows
  renamed, deleted, added, reordered; Circular Legends moved to each side);
- synthetic Legends for the branches the Gallery does not reach (conservation
  gradients, annotation gradients with their own scale texts, the Circular
  side block of rings and gradient rows, wrapping, an empty table).

``tests/test_legend_layout_vectors.py`` recomputes the expected values with
Python and ``tests/web/legend-layout-vectors.test.mjs`` with the JavaScript
port (``gbdraw/web/js/services/legend-layout.js``); both require equality.

Usage:
  python tools/generate_legend_layout_vectors.py            # recompute expected values
  python tools/generate_legend_layout_vectors.py --check    # fail when stale
  python tools/generate_legend_layout_vectors.py --from-gallery  # rebuild inputs, then expected
  python tools/generate_legend_layout_vectors.py --check --from-gallery  # also fail when the Gallery moved (tested)
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Literal, TypedDict

REPO_ROOT = Path(__file__).resolve().parents[1]
TARGET = REPO_ROOT / "tests" / "fixtures" / "legend_layout_vectors.json"
GALLERY_SESSIONS = REPO_ROOT / "gbdraw" / "web" / "gallery" / "sessions"
sys.path.insert(0, str(REPO_ROOT))

from gbdraw.analysis.conservation import CONSERVATION_COLOR_SCHEMES  # noqa: E402
from gbdraw.comparisons.identity_scale import identity_color_domain  # noqa: E402
from gbdraw.session_drawings import checked_drawing_views  # noqa: E402
from gbdraw.configurators.legend import (  # noqa: E402
    _circular_legend_local_bounds,
    _linear_legend_local_bounds,
)
from gbdraw.core.fonts import resolve_font_face  # noqa: E402
from gbdraw.config.models.canvas import CANVAS_PADDING_SIDES  # noqa: E402
from gbdraw.layout.composition import (  # noqa: E402
    OVERLAY_CANDIDATE_SCORE_ORDER,
    OVERLAY_CANVAS_GROWTH_CANDIDATE_ORDER,
    OVERLAY_CANVAS_GROWTH_SCORE_ORDER,
    OVERLAY_QUADRANT_BOUNDARY_RATIO,
    CompositionItem,
    CompositionRequest,
    CompositionSpacing,
    plan_composition,
)
from gbdraw.layout.spatial import Aabb  # noqa: E402
from gbdraw.legend.circular_layout import build_circular_legend_layout  # noqa: E402
from gbdraw.legend.linear_layout import build_linear_legend_layout  # noqa: E402
from gbdraw.legend.metrics import GRADIENT_SCALE_NAME_ATTRIBUTES, legend_caption_box  # noqa: E402
from gbdraw.legend.table import LegendTable  # noqa: E402
from gbdraw.session_container import SESSION_DOCUMENT_ENTRY  # noqa: E402
from gbdraw.svg.result_records import result_base_attribute  # noqa: E402

SVG = "{http://www.w3.org/2000/svg}"
NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
LONG_CAPTION = "A much longer Legend caption for this row"
# The colors of ring rows whose rings differ in color (Python's ``fill``; the Web reads its ramp's end).
RING_COLORS = CONSERVATION_COLOR_SCHEMES["ten"]
# A gradient title wider than its bar: the bar and scale move under it.
LONG_GRADIENT_TITLE = "Pairwise match identity of every compared genome pair"
OVERLAY_POLICY = {
    "candidateScoreOrder": list(OVERLAY_CANDIDATE_SCORE_ORDER),
    "canvasGrowthCandidateOrder": list(OVERLAY_CANVAS_GROWTH_CANDIDATE_ORDER),
    "canvasGrowthScoreOrder": list(OVERLAY_CANVAS_GROWTH_SCORE_ORDER),
    "quadrantBoundaryRatio": OVERLAY_QUADRANT_BOUNDARY_RATIO,
}
MEASUREMENT_TEXTS = (
    "", "CDS", "tRNA", "GC content", "GC skew (+)", "other proteins", "AVATAR", "To Ty Ye",
    "Wolf", "Pairwise match identity", "rRNA [#ff0000]", "Core biosynthetic genes",
    "Café crème", "Δ-proteobacteria", "日本語", "emoji 🧬 row", "ﬁ ligature", "  spaced  ",
    "a b", "ab", "a中b", "中", "😀", "אל", "שלום עולם", "e\u0301 combining", "Ünïcödé Ωmega",
    # OV-165 part 1: white space collapses as a renderer draws it (no trimming,
    # NBSP kept); a character the face lacks is an em box.
    "a  b", "a\tb", "a\nb", "a\r\nb", "a\u00a0\u00a0b", " a ", " ", "Plain  ", "Plain ",
    "\tTabbed\n", "漢字 and ASCII",
    # OV-2760: captions written with <i> measure their runs, each in its own face; the others are literal.
    "<i>Danio rerio</i> (zebrafish)", "<i>E. coli</i> and <i>V. cholerae</i>", "<i>Homo sapiens</i>", "<i>f</i>",
    "x <i>f</i>", "<i>a  </i>  b", "<b>x</b>", "a & <i>b</i>", "<i></i>x", "<i>a</i",
    # OV-4561: a character XML forbids (U+000B, a word processor's line break) measures as the space it is drawn as.
    "small\u000bsubunit rRNA", "a\u000c\ufffeb", "<i>a\u000bb</i>",
)
MEASUREMENT_FAMILIES = (
    "'Liberation Sans', 'Arial', 'Helvetica', 'Nimbus Sans L', sans-serif",
    "Times New Roman, serif",
    "Courier New",
    "Unknown Family",
)


# ---- inputs ----

def _font_file(family: str) -> str:
    face = resolve_font_face(family)
    if face is None:
        raise SystemExit(f"No bundled font for {family!r}")
    return face.measurement_name


def _translation(element: ET.Element | None) -> list[float]:
    x = y = 0.0
    if element is None:
        return [x, y]
    for first, second in re.findall(
        rf"translate\(\s*({NUMBER})\s*[, ]\s*({NUMBER})?\s*\)", element.get("transform", "")
    ):
        x += float(first)
        y += float(second or 0)
    return [x, y]


def _children(element: ET.Element, tag: str) -> list[ET.Element]:
    return [child for child in element if child.tag == SVG + tag]


def _by_id(root: ET.Element, ident: str) -> ET.Element | None:
    return next((element for element in root.iter() if element.get("id") == ident), None)


class _LegendVectorRowFacts(TypedDict):
    key: str
    name: str
    type: Literal["solid", "gradient", "ring"]
    stroke: str
    strokeWidth: float


class LegendVectorRow(_LegendVectorRowFacts, total=False):
    """One Legend row of a vector, as the Web's Legend layout reads it (``LegendLayoutRow`` in
    ``gbdraw/web/js/services/legend-layout.js``): its key, which places it, apart from its name, which it draws.
    Python's table holds the row under its key with that name (``_table``)."""

    minValue: float
    color: str | None
    minLabel: str
    maxLabel: str


def _row_identity(entry: ET.Element) -> tuple[str, str] | None:
    """A drawn row's key and name, read as the Web reads them (``pythonLegendKey`` and ``legendRowName`` in
    ``gbdraw/web/js/services/legend-svg.js``): the key is ``data-legend-key``; the name is ``data-legend-name``,
    which Python writes where the name is not the key (a color rule's row, keyed by the rule), else the key. A
    Gallery Result is Python's drawing with no Legend row edits, so no row carries a rename's record."""

    key = entry.get("data-legend-key")
    if key is None:
        return None
    if entry.get(result_base_attribute("data-legend-key")) is not None:
        raise SystemExit(f"Legend row {key!r} carries a rename: the vectors read Python's unedited Legends")
    return key, entry.get("data-legend-name") or key


def _named(name: str, kind: Literal["solid", "gradient", "ring"], stroke: str, stroke_width: float) -> LegendVectorRow:
    """A synthetic row named by its key."""

    return {"key": name, "name": name, "type": kind, "stroke": stroke, "strokeWidth": stroke_width}


def _solid_rows(group: ET.Element) -> list[LegendVectorRow]:
    rows: list[LegendVectorRow] = []
    for entry in _children(group, "g"):
        identity = _row_identity(entry)
        if identity is None:
            continue
        key, name = identity
        swatch = _children(entry, "path")[0]
        label = _children(entry, "text")[0]
        rows.append({
            "key": key, "name": name, "type": "solid", "stroke": swatch.get("stroke") or "none",
            "strokeWidth": float(swatch.get("stroke-width") or 0),
            "_font": (label.get("font-family"), float(label.get("font-size"))),
        })
    return rows


def _gradient_rows(group: ET.Element | None) -> list[LegendVectorRow]:
    """The rows of a comparison or conservation block as the Web's Legend layout owner reads them
    (``readGradientRows`` in ``gbdraw/web/js/app/legend/layout-actions.js``): a row with ``data-track-index`` is a
    similarity ring (the color its own ramp ends at, none without a ramp); any other is a gradient row (its bar's
    stroke; an annotation gradient names its scale's ends). Every row has the lowest identity the block's scale shows."""
    if group is None:
        return []
    labels = [(label.text or "").strip() for label in group.iter(SVG + "text")]
    minimum = next((label for label in labels if re.fullmatch(r"-?\d+(?:\.\d+)?%", label) and label != "100%"), None)
    min_value = float(minimum[:-1]) if minimum else 0.0
    rows: list[LegendVectorRow] = []
    for entry in _children(group, "g"):
        identity = _row_identity(entry)
        if identity is None:
            continue
        key, name = identity
        bar = next((path for path in _children(entry, "path") if (path.get("fill") or "").startswith("url(")), None)
        if entry.get("data-track-index") is not None:
            stops = list(entry.iter(SVG + "stop"))
            color = stops[-1].get("stop-color") if bar is not None and stops else None
            rows.append({
                "key": key, "name": name, "type": "ring", "stroke": "none", "strokeWidth": 0.0, "minValue": min_value, "color": color,
            })
            continue
        row: LegendVectorRow = {
            "key": key, "name": name, "type": "gradient", "stroke": (bar.get("stroke") if bar is not None else None) or "none",
            "strokeWidth": float((bar.get("stroke-width") if bar is not None else None) or 0), "minValue": min_value,
        }
        min_name, max_name = (entry.get(attribute) for attribute in GRADIENT_SCALE_NAME_ATTRIBUTES)
        if min_name is not None and max_name is not None:
            row.update({"minLabel": min_name, "maxLabel": max_name})
        rows.append(row)
    return rows


def _box_from_payload(payload: dict[str, float]) -> list[float]:
    return [payload["x"], payload["y"], payload["x"] + payload["width"], payload["y"] + payload["height"]]


def _corners(payload: dict[str, float]) -> list[float]:
    return [payload["minX"], payload["minY"], payload["maxX"], payload["maxY"]]


def _gallery_cases() -> list[dict[str, Any]]:
    cases = []
    for path in sorted(GALLERY_SESSIONS.iterdir()):
        if path.suffix != ".gbdraw":
            continue
        with zipfile.ZipFile(path) as archive:
            session = json.loads(archive.read(SESSION_DOCUMENT_ENTRY))
        # A Gallery Session is a Session 51: its Results are its drawing's.
        results = [result for view in checked_drawing_views(session) for result in view.get("results") or []]
        for index, result in enumerate(results):
            root = ET.fromstring(result["content"].encode())
            legend = _by_id(root, "legend")
            if legend is None:
                continue
            meta = json.loads(root.get("data-gbdraw-composition"))
            linear = _by_id(root, "legend_horizontal") is not None
            if linear:
                horizontal = _by_id(root, "legend_horizontal")
                solids = _solid_rows(_by_id(horizontal, "feature_legend_h"))
                gradients = _gradient_rows(_by_id(horizontal, "pairwise_legend_h"))
            else:
                feature = _by_id(legend, "feature_legend")
                solids = _solid_rows(feature if feature is not None else legend)
                gradients = _gradient_rows(_by_id(legend, "conservation_identity_legend"))
            family, size = solids[0].pop("_font")
            for row in solids[1:]:
                row.pop("_font")
            auto = meta["primary"]["automaticTranslation"]
            final = meta["primary"]["finalBounds"]
            reflow = meta["legendReflow"]
            if "wrapWidth" in reflow:
                # The inputs Python laid the Legend out with (`legendReflow`).
                if reflow["fontFile"] != _font_file(family):
                    raise SystemExit(f"{path.name}#{index}: legendReflow.fontFile {reflow['fontFile']!r} "
                                     f"is not the face of {family!r}")
                primary = _corners(reflow["primaryLocalBounds"])
                wrap_width, size = reflow["wrapWidth"], reflow["fontSize"]
            else:
                # A Result written before Python recorded them: the Web's fallbacks.
                primary = [final["x"] - auto[0], final["y"] - auto[1]]
                primary += [primary[0] + final["width"], primary[1] + final["height"]]
                wrap_width = final["width"]
            title = meta.get("title")
            cases.append({
                "name": f"{path.name.split('.gbdraw')[0]}#{index}",
                "mode": "linear" if linear else "circular",
                "edit": "none",
                "rows": solids + gradients,
                "options": {
                    "side": meta["legendSide"], "wrapWidth": wrap_width, "fontFile": _font_file(family),
                    "fontFamily": family, "fontSize": size,
                    "colorRectSize": reflow["colorRectSize"],
                },
                "composition": {
                    "primary": primary,
                    # The title's box Python placed (`titleLocalBounds`), or for a Result written before
                    # Python recorded it, the Web's fallback.
                    "title": (
                        None if not title
                        else _corners(meta["titleLocalBounds"]) if "titleLocalBounds" in meta
                        else _box_from_payload(title["localBounds"])
                    ),
                    "titleSide": meta.get("titleSide", "none") if title else "none",
                    # The obstacles Python planned with (`overlayObstacleLocalBounds`), or for a Result written
                    # before Python recorded them, the Web's fallback.
                    "overlayObstacles": (
                        [_corners(o) for o in meta["overlayObstacleLocalBounds"]]
                        if "overlayObstacleLocalBounds" in meta
                        else [
                            [o["x"] - auto[0], o["y"] - auto[1], o["x"] - auto[0] + o["width"], o["y"] - auto[1] + o["height"]]
                            for o in meta.get("overlayObstacles", [])
                        ]
                    ),
                    "spacing": meta["spacing"],
                },
            })
    return cases


def _edited(case: dict[str, Any]) -> list[dict[str, Any]]:
    rows = case["rows"]
    solids = [row for row in rows if row["type"] == "solid"]
    gradients = [row for row in rows if row["type"] == "gradient"]
    variants: list[tuple[str, list[dict[str, Any]], str]] = []
    side = case["options"]["side"]

    def renamed(key: str, name: str) -> list[dict[str, Any]]:
        # A rename keeps the row's key and draws its new name.
        return [{**row, "name": name} if row["key"] == key else row for row in rows]

    if solids:
        variants.append(("rename the first row to a long caption", renamed(solids[0]["key"], LONG_CAPTION), side))
        variants.append(("rename the last row", renamed(solids[-1]["key"], "GC percent"), side))
    if len(solids) >= 2:
        variants.append(("delete the second row", [row for row in rows if row is not solids[1]], side))
        variants.append(("delete the first row", [row for row in rows if row is not solids[0]], side))
        variants.append(("reverse the row order", list(reversed(solids)) + [row for row in rows if row["type"] != "solid"], side))
    if solids:
        first = solids[0]
        added = _named("Manual row", "solid", first["stroke"], first["strokeWidth"])
        variants.append(("add a row", rows + [added], side))
        another = _named("Another manually added row with a long name", "solid", first["stroke"], first["strokeWidth"])
        variants.append(("add two rows", rows + [added, another], side))
    if case["mode"] == "linear" and len(gradients) == 1:
        variants.append(("rename the gradient title", renamed(gradients[0]["key"], LONG_GRADIENT_TITLE), side))
    if case["mode"] == "circular":
        variants += [(f"move the Legend to {other}", rows, other) for other in ("top", "bottom", "left", "right") if other != side]
    return [
        {**case, "edit": label, "rows": edited_rows, "options": {**case["options"], "side": edited_side}}
        for label, edited_rows, edited_side in variants
    ]


def _synthetic(template: dict[str, Any]) -> list[dict[str, Any]]:
    options = template["options"]
    composition = template["composition"]
    solid = [_named(caption, "solid", "gray", 2.0) for caption in (
        "CDS", "tRNA", "rRNA", "repeat_region", "GC content", "GC skew (+)", "GC skew (-)",
        "hypothetical chloroplast reading frames (ycf)", "Café", "日本語",
    )]
    conservation: list[LegendVectorRow] = [{**_named("Conservation identity", "gradient", "none", 0.0), "minValue": 70}]
    compact: list[LegendVectorRow] = [
        {**_named("Sequence A identity", "gradient", "none", 0.0), "minValue": 52.5},
        {**_named("B", "gradient", "black", 1.0), "minValue": 52.5},
    ]
    # Color rule rows: each keyed by its rule (``rule_row_id``), drawn with its caption.
    rules = [
        {**_named(caption, "solid", "gray", 2.0), "key": f'rule:["CDS","product","{pattern}"]'}
        for caption, pattern in (("Core biosynthetic genes", "synthase"), ("Transport-related genes", "transport"))
    ]
    cases = []
    for mode in ("circular", "linear"):
        for side in ("left", "top", "upper_right", "lower_left"):
            for label, rows in (
                ("solid rows", solid),
                ("solid rows and one gradient", solid + conservation),
                ("solid rows and two gradients", solid + compact),
                ("one gradient only", conservation),
                # OV-1261: a title wider than the bar centers the bar under it.
                ("one gradient with a title wider than its bar",
                 [{**conservation[0], **_named("Conservation identity of NC_000913 against NC_002695", "gradient", "none", 0.0)}]),
                ("one very wide row", [_named("W" * 160, "solid", "none", 0.0)] + solid[:2]),
                ("color rule rows keyed apart from their captions", rules + solid[:2]),
            ):
                cases.append({
                    "name": f"synthetic {mode}", "mode": mode, "edit": f"{label}, {side}", "rows": rows,
                    "options": {**options, "side": side, "wrapWidth": 900.0},
                    "composition": composition,
                })
        cases.append({
            "name": f"synthetic {mode}", "mode": mode, "edit": "empty table", "rows": [],
            "options": {**options, "side": "left"}, "composition": composition,
        })
        # A figure drawn to a requested size: the canvas is the requested side when the content fits, centred.
        for label, side, requested in (
            ("requested width larger than the content", "left", {"widthPx": 3000.0, "heightPx": None}),
            ("requested height larger than the content", "top", {"widthPx": None, "heightPx": 3000.0}),
            ("requested width and height larger than the content", "upper_right", {"widthPx": 3000.0, "heightPx": 2800.0}),
            ("requested sides smaller than the content", "right", {"widthPx": 100.0, "heightPx": 100.0}),
        ):
            cases.append({
                "name": f"synthetic {mode}", "mode": mode, "edit": f"solid rows, {label}", "rows": solid,
                "options": {**options, "side": side, "wrapWidth": 900.0},
                "composition": {**composition, "requestedCanvas": requested},
            })
        # Canvas padding: room outside the edge padding, per side; with a requested canvas the padded content is
        # what fits and is centred.
        padding = {"top": 12.0, "right": 40.5, "bottom": 0.0, "left": 7.25}
        for label, side, requested in (
            ("canvas padding", "right", None),
            ("canvas padding, an overlay Legend", "lower_left", None),
            ("canvas padding in a requested width and height", "top", {"widthPx": 3000.0, "heightPx": 2800.0}),
            ("canvas padding in requested sides smaller than the content", "left", {"widthPx": 100.0, "heightPx": 100.0}),
        ):
            padded = {**composition, "spacing": {**composition["spacing"], "canvasPadding": padding}}
            cases.append({
                "name": f"synthetic {mode}", "mode": mode, "edit": f"solid rows, {label}", "rows": solid,
                "options": {**options, "side": side, "wrapWidth": 900.0},
                "composition": {**padded, "requestedCanvas": requested} if requested else padded,
            })
    cases.extend(_ring_cases(options, composition, solid))
    cases.extend(_caption_markup_cases(options, composition, solid))
    cases.extend(_annotation_gradient_cases(options, composition, solid, conservation, compact))
    return cases


def _annotation_gradient_cases(
    options: dict[str, Any],
    composition: dict[str, Any],
    solid: list[dict[str, Any]],
    conservation: list[dict[str, Any]],
    compact: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Annotation gradient rows (a sequence search's "Query position", scale texts ``start`` and ``end``): alone,
    beside identity rows (one scale line per group of rows that share scale texts, in order of first appearance),
    and, in Circular, below the similarity-ring block."""

    query: LegendVectorRow = {**_named("Query position", "gradient", "none", 0.0), "minLabel": "start", "maxLabel": "end"}
    ring: LegendVectorRow = {**_named("AF332093 (China)", "ring", "none", 0.0), "minValue": 90, "color": None}
    cases = []
    for mode in ("circular", "linear"):
        for side in ("left", "top"):
            variants = [
                ("one annotation gradient", solid + [query]),
                ("an identity gradient and an annotation gradient", solid + conservation + [query]),
                ("an annotation gradient between two identity gradients", [compact[0], query, compact[1]]),
            ]
            if mode == "circular":
                variants += [
                    ("rings and an annotation gradient", solid + [ring, query]),
                    ("rings and two gradients of two scales", [ring, query, conservation[0]]),
                ]
            cases.extend(
                {
                    "name": f"synthetic {mode}", "mode": mode, "edit": f"{label}, {side}", "rows": rows,
                    "options": {**options, "side": side, "wrapWidth": 900.0}, "composition": composition,
                }
                for label, rows in variants
            )
    return cases


def _caption_markup_cases(
    options: dict[str, Any], composition: dict[str, Any], solid: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    """Captions written with ``<i>`` (OV-2760): solid rows, a gradient title, compact gradient captions and, in
    Circular, ring rows draw and measure their italic runs; a caption outside the italic subset stays literal."""

    def row(name: str, kind: Literal["solid", "gradient", "ring"] = "solid", **extra: Any) -> dict[str, Any]:
        return {**_named(name, kind, "none", 0.0), **extra}

    names = ("<i>Danio rerio</i> (zebrafish)", "<i>E. coli</i> and <i>V. cholerae</i>", "<b>x</b>", "a & <i>b</i>")
    solids = [row(name) for name in names] + solid[:2]
    one_gradient = [row("<i>Danio rerio</i> identity", "gradient", minValue=70)]
    two_gradients = [row(name, "gradient", minValue=70) for name in names[:2]]
    rings = [row(name, "ring", minValue=90, color=color) for name, color in zip(names, RING_COLORS)]
    cases = []
    for mode in ("circular", "linear"):
        variants = [
            ("italic captions", solids),
            ("italic captions and an italic gradient title", solids + one_gradient),
            ("italic gradient captions", solid[:2] + two_gradients),
        ]
        if mode == "circular":
            variants.append(("italic ring names", solid[:2] + rings))
        cases.extend(
            {
                "name": f"synthetic {mode}", "mode": mode, "edit": f"{label}, {side}", "rows": rows,
                "options": {**options, "side": side, "wrapWidth": 900.0}, "composition": composition,
            }
            for label, rows in variants
            for side in ("left", "top")
        )
    return cases


def _ring_cases(
    options: dict[str, Any], composition: dict[str, Any], solid: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    """The Circular similarity-ring block (PD-OI-110, scenario revision 2): one color (names only), colors that
    all differ (each row's own ramp, no captions) and colors some rings share (ramps and captions), beside or below
    the solid rows and alone."""

    def rings(colors: list[str | None]) -> list[dict[str, Any]]:
        names = ["AF332093 (China)", "AF369029 (Thailand)", "A much longer similarity ring name (KT995472)", "B"]
        return [
            {**_named(names[index % len(names)] + (f" {index}" if index >= len(names) else ""), "ring", "none", 0.0),
             "minValue": 90, "color": color}
            for index, color in enumerate(colors)
        ]

    cases = []
    for side in ("left", "top", "upper_right", "lower_left"):
        for label, rows in (
            ("solid rows and one-color rings", solid + rings([None] * 3)),
            ("solid rows and rings of several colors", solid + rings([*RING_COLORS, "#000001", "#000002"])),
            ("solid rows and rings that share colors", solid + rings([RING_COLORS[0]] * 5 + [RING_COLORS[1]])),
            ("rings only", rings([None])),
        ):
            cases.append({
                "name": "synthetic circular", "mode": "circular", "edit": f"{label}, {side}", "rows": rows,
                "options": {**options, "side": side, "wrapWidth": 900.0}, "composition": composition,
            })
    return cases


def _layout_cases(gallery: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Each Gallery Legend, its edited copies, then the synthetic Legends."""
    layout = []
    for case in gallery:
        layout.append(case)
        layout.extend(_edited(case))
    circular_template = next(case for case in gallery if case["mode"] == "circular")
    layout.extend(_synthetic(circular_template))
    return layout


def _measurement_cases() -> list[dict[str, Any]]:
    return [
        {"text": caption, "fontFamily": family, "fontFile": _font_file(family), "fontSize": size}
        for family in MEASUREMENT_FAMILIES
        for size in (14.0, 20.0, 16.5)
        for caption in MEASUREMENT_TEXTS
    ]


def build_inputs() -> dict[str, Any]:
    layout = _layout_cases(_gallery_cases())
    return {"overlayPolicy": OVERLAY_POLICY, "measurement": _measurement_cases(), "layout": layout}


# ---- expected values (Python's own functions) ----

def _table(rows: list[LegendVectorRow]) -> LegendTable:
    """Python's legend table of a vector's rows: each row under its key with its name, so the layouts measure the
    name the row draws and place it by its key."""

    table = LegendTable()
    for index, row in enumerate(rows):
        properties: dict[str, Any] = {
            "type": row["type"], "fill": "#000000", "stroke": row["stroke"], "width": row["strokeWidth"],
        }
        if row["type"] in {"gradient", "ring"}:
            minimum = row.get("minValue", 0)
            properties.update({
                "min_value": minimum, "max_value": identity_color_domain(minimum, None).maximum,
                "min_color": "#000000", "max_color": "#ffffff",
            })
        if "minLabel" in row:
            properties.update({"min_label": row["minLabel"], "max_label": row["maxLabel"]})
        if row["type"] == "ring":
            properties.update({"track_index": index + 1, "fill": row["color"]})
        table.add(row["name"], properties, key=row["key"])
    return table


def _box(box: Aabb) -> list[float]:
    return [box.min_x, box.min_y, box.max_x, box.max_y]


def _aabb(values: list[float]) -> Aabb:
    return Aabb(*values)


def _entries(entries) -> list[dict[str, Any]]:
    return [
        {"key": entry.key, "rectX": entry.rect_x, "rectY": entry.rect_y, "textX": entry.text_x, "textY": entry.text_y}
        for entry in entries
    ]


def _scales(scales) -> list[dict[str, Any]]:
    return [
        {"minLabelText": scale.min_label_text, "maxLabelText": scale.max_label_text, "minLabelX": scale.min_label_x,
         "maxLabelX": scale.max_label_x, "scaleLabelY": scale.scale_label_y}
        for scale in scales
    ]


def _linear_expected(case: dict[str, Any]) -> tuple[dict[str, Any], Aabb]:
    options = case["options"]
    layout = build_linear_legend_layout(
        _table(case["rows"]), legend_position=options["side"], canvas_width=options["wrapWidth"],
        font_family=options["fontFamily"], font_size=options["fontSize"],
        color_rect_size=options["colorRectSize"],
    )

    def orientation(value) -> dict[str, Any]:
        gradient = value.gradient
        return {
            "feature": {
                "entries": _entries(value.feature.entries), "width": value.feature.width,
                "height": value.feature.height, "numLines": value.feature.num_lines,
            },
            "gradient": None if gradient is None else {
                "compact": gradient.compact,
                "entries": [
                    {"key": entry.key, "titleX": entry.title_x, "titleY": entry.title_y, "barX": entry.bar_x, "barY": entry.bar_y}
                    for entry in gradient.entries
                ],
                "width": gradient.width, "height": gradient.height, "barWidth": gradient.bar_width,
                "minLabelText": gradient.min_label_text, "maxLabelText": gradient.max_label_text,
                "minLabelX": gradient.min_label_x, "maxLabelX": gradient.max_label_x,
                "scaleLabelY": gradient.scale_label_y, "moreScales": _scales(gradient.more_scales),
            },
            "featureX": value.feature_x, "featureY": value.feature_y,
            "gradientX": value.gradient_x, "gradientY": value.gradient_y,
            "width": value.width, "height": value.height,
        }

    bounds = _linear_legend_local_bounds(layout, color_rect_size=options["colorRectSize"])
    return {
        "horizontal": orientation(layout.horizontal), "vertical": orientation(layout.vertical),
        "activeOrientation": layout.active_orientation,
    }, bounds


def _circular_expected(case: dict[str, Any]) -> tuple[dict[str, Any], Aabb]:
    options = case["options"]
    layout = build_circular_legend_layout(
        _table(case["rows"]), legend_position=options["side"], canvas_width=options["wrapWidth"],
        font_family=options["fontFamily"], font_size=options["fontSize"],
        color_rect_size=options["colorRectSize"],
    )
    gradient = layout.gradient
    rows = layout.gradient_rows
    bounds = _circular_legend_local_bounds(layout, color_rect_size=options["colorRectSize"])
    return {
        "horizontal": layout.horizontal, "width": layout.width, "height": layout.height,
        "featureWidth": layout.feature_width, "featureHeight": layout.feature_height,
        "pairwiseLegendWidth": layout.pairwise_legend_width, "lineMargin": layout.line_margin,
        "xMargin": layout.x_margin, "numLines": layout.num_lines, "numColumns": layout.num_columns,
        "numItemsPerLine": layout.num_items_per_line, "entries": _entries(layout.solid_entries),
        "rings": None if gradient is None else {
            "width": gradient.width, "height": gradient.height, "showCaptions": gradient.show_captions,
            "outerCaptionY": gradient.outer_caption_y, "innerCaptionY": gradient.inner_caption_y,
            "rows": [{"key": row.key, "y": row.y} for row in gradient.rows],
            "namesX": gradient.names_x, "barX": gradient.bar_x, "barWidth": gradient.bar_width,
            "bandY": gradient.band_y,
            "identityLabelX": gradient.identity_label_x, "identityLabelY": gradient.identity_label_y,
            "minLabelText": gradient.min_label_text, "minLabelX": gradient.min_label_x,
            "maxLabelX": gradient.max_label_x, "scaleLabelY": gradient.scale_label_y,
        },
        "gradient": None if rows is None else {
            "compact": rows.compact, "width": rows.width, "height": rows.height, "barWidth": rows.bar_width,
            "barX": rows.bar_x, "minLabelText": rows.min_label_text, "maxLabelText": rows.max_label_text,
            "minLabelX": rows.min_label_x, "maxLabelX": rows.max_label_x, "scaleLabelY": rows.scale_label_y,
            "moreScales": _scales(rows.more_scales),
            "compactEntries": [
                {"key": e.key, "labelX": e.label_x, "labelY": e.label_y, "barY": e.bar_y} for e in rows.compact_entries
            ],
            "singleEntries": [
                {"key": e.key, "titleX": e.title_x, "titleY": e.title_y, "barX": e.bar_x, "barY": e.bar_y}
                for e in rows.single_entries
            ],
        },
        "gradientX": layout.gradient_x, "gradientY": layout.gradient_y,
    }, bounds


def _composition_expected(case: dict[str, Any], legend: Aabb) -> dict[str, Any]:
    inputs = case["composition"]
    spacing = inputs["spacing"]
    side = case["options"]["side"]
    plan = plan_composition(CompositionRequest(
        primary=CompositionItem("primary", _aabb(inputs["primary"])),
        legend=CompositionItem("legend", legend),
        title=CompositionItem("title", _aabb(inputs["title"])) if inputs["title"] else None,
        legend_placement=side,
        title_placement=inputs["titleSide"] if inputs["title"] else "none",
        overlay_obstacles=tuple(_aabb(obstacle) for obstacle in inputs["overlayObstacles"]),
        spacing=CompositionSpacing(
            edge_padding_px=spacing["edgePaddingPx"], dock_gap_px=spacing["dockGapPx"],
            title_gap_px=spacing["titleGapPx"], stack_gap_px=spacing["stackGapPx"],
            overlay_clearance_px=spacing["overlayClearancePx"],
            canvas_padding_px=tuple(
                (spacing.get("canvasPadding") or {}).get(side, 0.0) for side in CANVAS_PADDING_SIDES
            ),
        ),
        requested_width_px=(inputs.get("requestedCanvas") or {}).get("widthPx"),
        requested_height_px=(inputs.get("requestedCanvas") or {}).get("heightPx"),
    ))
    return {
        "canvas": _box(plan.canvas_bounds),
        "placements": [
            {"role": placement.role, "translation": list(placement.translation), "finalBounds": _box(placement.final_bounds)}
            for placement in plan.placements
        ],
        "overlayObstacles": [_box(obstacle) for obstacle in plan.overlay_obstacles],
        "overlayConflictIndices": list(plan.overlay_conflict_indices),
        "overlayResolution": plan.overlay_resolution.value if plan.overlay_resolution else None,
    }


def expected_values(inputs: dict[str, Any]) -> dict[str, Any]:
    measurement = []
    for case in inputs["measurement"]:
        width, height = legend_caption_box(case["text"], case["fontFamily"], case["fontSize"])
        measurement.append({**case, "expected": {"width": width, "height": height}})
    layout = []
    for case in inputs["layout"]:
        build = _linear_expected if case["mode"] == "linear" else _circular_expected
        result, bounds = build(case)
        result["localBounds"] = _box(bounds)
        result["composition"] = _composition_expected(case, bounds)
        layout.append({**case, "expected": result})
    return {
        "description": (
            "Python's Legend measurement, layout, local bounds and composition for shared inputs. "
            "Generated by tools/generate_legend_layout_vectors.py; boxes are [minX, minY, maxX, maxY]."
        ),
        "overlayPolicy": inputs["overlayPolicy"],
        "measurement": measurement,
        "layout": layout,
    }


def _stored_inputs() -> dict[str, Any]:
    # The stored Gallery Legends stay as read; their edits, the synthetic
    # Legends and the measurement cases are derived again, so a new case needs
    # no Gallery rebuild.
    stored = json.loads(TARGET.read_text(encoding="utf-8"))
    strip = lambda cases: [{key: value for key, value in case.items() if key != "expected"} for case in cases]  # noqa: E731
    gallery = [
        case for case in strip(stored["layout"])
        if case["edit"] == "none" and not case["name"].startswith("synthetic")
    ]
    return {
        "overlayPolicy": stored["overlayPolicy"],
        "measurement": _measurement_cases(),
        "layout": _layout_cases(gallery),
    }


def render(inputs: dict[str, Any]) -> str:
    # One case per line keeps a regeneration's diff readable case by case.
    values = expected_values(inputs)
    compact = lambda value: json.dumps(value, ensure_ascii=False, separators=(",", ":"))  # noqa: E731
    lines = ["{"]
    lines.append(f' "description": {compact(values["description"])},')
    lines.append(f' "overlayPolicy": {compact(values["overlayPolicy"])},')
    for key in ("measurement", "layout"):
        cases = values[key]
        lines.append(f' "{key}": [')
        lines.extend(f"  {compact(case)}{',' if index < len(cases) - 1 else ''}" for index, case in enumerate(cases))
        lines.append(" ]," if key == "measurement" else " ]")
    lines.append("}")
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Fail if the expected values are stale.")
    parser.add_argument("--from-gallery", action="store_true", help="Rebuild the inputs from the Gallery Sessions.")
    args = parser.parse_args()
    inputs = build_inputs() if args.from_gallery or not TARGET.is_file() else _stored_inputs()
    expected = render(inputs)
    if args.check:
        if not TARGET.is_file() or TARGET.read_text(encoding="utf-8") != expected:
            print("Legend layout vectors are stale. Run: python tools/generate_legend_layout_vectors.py")
            return 1
        return 0
    TARGET.write_text(expected, encoding="utf-8", newline="\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
