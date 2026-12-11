#!/usr/bin/env python
# coding: utf-8

import math
import re
from collections.abc import Callable, Iterable
from typing import Literal, NamedTuple, TypeVar


ArrowHeadLengthRatio = Literal["auto"] | float
_Part = TypeVar("_Part")


def set_arrow_shoulder(feat_strand: str, arrow_end: float, cds_arrow_length: float) -> float:
    """
    Calculates the shoulder position for an arrow representing a genomic feature.
    """
    if feat_strand == "positive":
        shoulder = float(arrow_end - cds_arrow_length)
    else:
        shoulder = float(arrow_end + cds_arrow_length)
    return shoulder


def calculate_circular_arrow_length(total_length: int) -> float:
    """Return circular arrow head length (bp) derived from genome size."""
    min_arrow_length = 30.0
    max_arrow_length = 700.0
    param_a = 3.0
    param_b = 5.0
    return min_arrow_length + (max_arrow_length - min_arrow_length) * (
        1.0 / (1.0 + math.exp(-param_a * (math.log10(total_length) - param_b)))
    )


def resolve_arrow_head_length_px(
    head_length_ratio: ArrowHeadLengthRatio,
    feature_thickness_px: float,
    automatic_head_length_px: float,
    shaft_width_ratio: float = 1.0,
) -> float:
    """Resolve a head in display space, extending Auto for a narrowed shaft."""
    if head_length_ratio == "auto":
        return float(automatic_head_length_px) + abs(
            float(feature_thickness_px)
        ) * (1.0 - float(shaft_width_ratio))
    return abs(float(feature_thickness_px)) * float(head_length_ratio)


def circular_head_length_bp_to_px(
    head_length_bp: float,
    total_length: int,
    center_radius_px: float,
) -> float:
    """Convert a Circular head span from base pairs to arc length in pixels."""
    return (
        (2.0 * math.pi * abs(float(center_radius_px)))
        * (float(head_length_bp) / float(total_length))
    )


def circular_head_length_px_to_bp(
    head_length_px: float,
    total_length: int,
    center_radius_px: float,
) -> float:
    """Convert a Circular display-space head length to a floating-point bp span."""
    circumference_px = 2.0 * math.pi * abs(float(center_radius_px))
    if circumference_px == 0.0:
        raise ValueError("center_radius_px must be nonzero")
    return float(head_length_px) * float(total_length) / circumference_px


CIRCULAR_AUTO_HEAD_MAX_THICKNESS_RATIO = 0.5
"""The longest automatic Circular head, as a multiple of the feature's thickness.

The automatic head length grows with the record's length and has a 30 bp floor; on a record of a few
hundred bases that floor spans tens of degrees, many times the feature's thickness. An automatic head
already shorter than this cap is drawn unchanged; with the default track layout that is most records
above about 6 kb.
"""


def resolve_circular_arrow_head_length_bp(
    head_length_ratio: ArrowHeadLengthRatio,
    feature_thickness_px: float,
    automatic_head_length_bp: float,
    total_length: int,
    center_radius_px: float,
    shaft_width_ratio: float = 1.0,
) -> float:
    """Resolve a Circular head span in bp.

    Auto takes the record's automatic head, capped at ``CIRCULAR_AUTO_HEAD_MAX_THICKNESS_RATIO`` times
    the feature's thickness, and extends it for a narrowed shaft; a full-width Auto head below the cap
    is returned exactly. A numeric ratio is a multiple of the thickness, not capped.
    """
    if head_length_ratio != "auto":
        return circular_head_length_px_to_bp(
            resolve_arrow_head_length_px(head_length_ratio, feature_thickness_px, 0.0, shaft_width_ratio),
            total_length,
            center_radius_px,
        )
    automatic_head_length_px = circular_head_length_bp_to_px(
        automatic_head_length_bp,
        total_length,
        center_radius_px,
    )
    cap_px = CIRCULAR_AUTO_HEAD_MAX_THICKNESS_RATIO * abs(float(feature_thickness_px))
    if automatic_head_length_px > cap_px:
        automatic_head_length_px = cap_px
        automatic_head_length_bp = circular_head_length_px_to_bp(cap_px, total_length, center_radius_px)
    if float(shaft_width_ratio) == 1.0:
        return float(automatic_head_length_bp)
    return circular_head_length_px_to_bp(
        resolve_arrow_head_length_px(
            head_length_ratio,
            feature_thickness_px,
            automatic_head_length_px,
            shaft_width_ratio,
        ),
        total_length,
        center_radius_px,
    )


def cap_arrow_head_length(feature_length: float, head_length: float) -> float:
    """Cap a nonnegative head length at the available terminal block length."""
    return min(abs(float(feature_length)), max(0.0, float(head_length)))


def is_legacy_arrow_short(feature_length: float, head_length: float) -> bool:
    """Return the legacy five-vertex arrow's strict short-feature decision."""
    return abs(float(feature_length)) < float(head_length)


def has_arrow_shaft(feature_length: float, head_length: float) -> bool:
    """Return whether an arrow has positive shaft length."""
    return abs(float(feature_length)) > float(head_length)


def calculate_arrow_shaft_bounds(
    full_inner_or_top: float,
    center: float,
    full_outer_or_bottom: float,
    shaft_width_ratio: float,
) -> tuple[float, float]:
    """Interpolate reduced shaft edges from the center toward full-width edges."""
    ratio = float(shaft_width_ratio)
    center_value = float(center)
    return (
        center_value + (float(full_inner_or_top) - center_value) * ratio,
        center_value + (float(full_outer_or_bottom) - center_value) * ratio,
    )


def get_arrow_strand_positions(normalized_start: float, normalized_end: float) -> dict[str, list[float]]:
    """Get start and end positions for arrow based on strand."""
    return {"positive": [normalized_start, normalized_end], "negative": [normalized_end, normalized_start]}


def calculate_normalized_arrow_length(
    arrow_length: float, genome_length: int, alignment_width: float
) -> float:
    return alignment_width * (arrow_length / genome_length)


LinearBlockGlyph = Literal["arrow", "shaft", "rectangle"]


def linear_block_glyph(glyph_kind: str, strand: str, is_last: bool, shaft_width_ratio: float) -> LinearBlockGlyph:
    """The glyph one block of a Linear feature is drawn with: an arrow glyph on a defined strand draws its
    head on the block that ends the feature (``is_last``) and a narrowed shaft on its other blocks when the
    shaft is narrower than the head; every other block is a rectangle."""

    if glyph_kind != "arrow" or strand not in {"positive", "negative"}:
        return "rectangle"
    if is_last:
        return "arrow"
    return "shaft" if float(shaft_width_ratio) < 1.0 else "rectangle"


class LinearBlockOutline(NamedTuple):
    """The outline of one drawn block of a Linear feature, in the record's drawn px.

    ``tail_x`` is the end without a head, ``tip_x`` the end the head points to and ``shoulder_x`` where
    the head begins; a block without a head has its shoulder at its tip, and an arrow too short for a
    shaft (``triangle``) has its shoulder at its tail. ``top_y``, ``middle_y`` and ``bottom_y`` are the
    block's lane; ``shaft_top_y`` and ``shaft_bottom_y`` bound its shaft (the lane's edges unless the shaft
    is narrowed). The block's path and the fit of a label drawn inside it read this one outline.
    """

    glyph: LinearBlockGlyph
    tail_x: float
    shoulder_x: float
    tip_x: float
    top_y: float
    middle_y: float
    bottom_y: float
    shaft_top_y: float
    shaft_bottom_y: float
    triangle: bool


def linear_block_outline(
    glyph: LinearBlockGlyph,
    start_x: float,
    end_x: float,
    strand: str,
    y_positions: tuple[float, float, float],
    automatic_head_length_px: float,
    head_length_ratio: ArrowHeadLengthRatio,
    shaft_width_ratio: float,
) -> LinearBlockOutline:
    """The outline of a block from ``start_x`` to ``end_x`` drawn as ``glyph`` in the lane ``y_positions``.

    An arrow's head is ``resolve_arrow_head_length_px`` of the record's automatic head; at full shaft width
    it keeps the legacy five-vertex rule (a triangle only when the block is shorter than the head), and with
    a narrowed shaft the head is capped at the block (a triangle when no shaft remains).
    """

    top_y, middle_y, bottom_y = (float(value) for value in y_positions)
    full_width = float(shaft_width_ratio) == 1.0
    shaft_top_y, shaft_bottom_y = (
        (top_y, bottom_y)
        if glyph == "rectangle" or full_width
        else calculate_arrow_shaft_bounds(top_y, middle_y, bottom_y, shaft_width_ratio)
    )
    if glyph != "arrow":
        return LinearBlockOutline(
            glyph, start_x, end_x, end_x, top_y, middle_y, bottom_y, shaft_top_y, shaft_bottom_y, False
        )
    tail_x, tip_x = get_arrow_strand_positions(start_x, end_x)[strand]
    block_length = end_x - start_x
    head_length = resolve_arrow_head_length_px(
        head_length_ratio, abs(bottom_y - top_y), automatic_head_length_px, shaft_width_ratio
    )
    if full_width:
        triangle = is_legacy_arrow_short(block_length, head_length)
    else:
        head_length = cap_arrow_head_length(block_length, head_length)
        triangle = not has_arrow_shaft(block_length, head_length)
    shoulder_x = tail_x if triangle else set_arrow_shoulder(strand, tip_x, head_length)
    return LinearBlockOutline(
        glyph, tail_x, shoulder_x, tip_x, top_y, middle_y, bottom_y, shaft_top_y, shaft_bottom_y, triangle
    )


def in_drawing_order(parts: Iterable[_Part], kind: Callable[[_Part], str]) -> list[_Part]:
    """A feature's parts in the order both modes draw them: its connector lines first, then its blocks, each in
    their own order. A line ends on a block's edge, so the block's outline is drawn over the line's cap."""

    listed = list(parts)
    return [part for part in listed if kind(part) == "line"] + [part for part in listed if kind(part) != "line"]


__all__ = [
    "ArrowHeadLengthRatio",
    "CIRCULAR_AUTO_HEAD_MAX_THICKNESS_RATIO",
    "LinearBlockGlyph",
    "LinearBlockOutline",
    "calculate_arrow_shaft_bounds",
    "calculate_normalized_arrow_length",
    "calculate_circular_arrow_length",
    "cap_arrow_head_length",
    "circular_head_length_bp_to_px",
    "circular_head_length_px_to_bp",
    "get_arrow_strand_positions",
    "has_arrow_shaft",
    "in_drawing_order",
    "is_legacy_arrow_short",
    "linear_block_glyph",
    "linear_block_outline",
    "resolve_arrow_head_length_px",
    "resolve_circular_arrow_head_length_bp",
    "set_arrow_shoulder",
]




def block_path_with_open_caps(
    path: str, *, open_tail: bool = False, end_cap: str | None = None,
    tail_cap: str | None = None,
) -> list[str]:
    """Keep the filled silhouette while omitting artificial cross-section strokes.

    Glyph helpers supply their exact end-cap command; the final close command
    is their tail cap. This does not parse arbitrary SVG or alter coverage.
    """
    if not open_tail and end_cap is None:
        return ["block", path]
    # No separator is left at the end (OV-3296): this is the one producer of the outline, and the SVG carries it
    # as written here (the Web's sanitizer only trimmed the space when it read the SVG).
    outline = path.rstrip().removesuffix("z").rstrip()
    if not open_tail:
        if tail_cap is None:
            raise ValueError("An open head requires the authored tail-cap command")
        outline += " " + tail_cap
    if end_cap is not None:
        # The cap is a whole command: its last number must not continue (``L 200,-1`` is not ``L 200,-12``).
        cap = re.search(re.escape(end_cap) + r"(?![\d.eE])", outline)
        if cap is None:
            raise ValueError(f"The end-cap command {end_cap!r} is not in the path")
        before, after = outline[: cap.start()], outline[cap.end():]
        if open_tail:
            outline = before + "M" + end_cap[1:] + after
        else:
            # The tail cap returns to the first point, so the stroke after the open
            # end continues into the one before it: one subpath, joined corners.
            outline = "M" + end_cap[1:] + after + " " + re.sub(r"^M\s*\S+\s*", "", before).rstrip()
    return ["block", path, outline]
