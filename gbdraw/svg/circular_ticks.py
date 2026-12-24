#!/usr/bin/env python
# coding: utf-8

import math
from dataclasses import dataclass
from typing import Literal, NamedTuple

from gbdraw.exceptions import ValidationError
from gbdraw.svg.elements import Path, Text, TextPath
from gbdraw.svg.circular_arcs import circle_arc, circle_point, position_angle, position_turn_angle, span_angle
from gbdraw.svg.path_data import PATH_DECIMALS, path_point

from ..auto_sizes import circular_tick_intervals, determine_length_parameter
from ..core.numeric import scale_mark_interval, scaled_tick_text
from ..core.text import drawn_text_box
from .ids import stable_svg_id


from gbdraw.layout.record_coordinates import RecordDisplayTransform

_TICK_LABEL_MIN_MARGIN_PX = 2.0
_TICK_LABEL_MARGIN_FONT_FACTOR = 0.15
# How far path data's rounding (``PATH_DECIMALS``) may bring the facing corners of two drawn marks together.
_MARK_ROUNDING_PX = 2 * 10.0**-PATH_DECIMALS


@dataclass(frozen=True)
class CircularTickLabelGeometry:
    path_radius_px: float
    radial_inner_px: float
    radial_outer_px: float
    bbox_width_px: float
    bbox_height_px: float
    text_anchor: str = "middle"
    dominant_baseline: str = "middle"
    # Drawn anticlockwise, its letters' tops toward the centre (the lower half of the circle).
    reverse_path: bool = False


def circular_tick_label_margin_px(font_size: float, tick_width: float) -> float:
    """The room a Circular tick label keeps from its tick marks, and from the paint of the track beside it: from its
    letters, and from the band of a track whose paint may fill it (the radial layout's tick-label clearances)."""

    return max(_TICK_LABEL_MIN_MARGIN_PX, float(font_size) * _TICK_LABEL_MARGIN_FONT_FACTOR) + (
        max(0.0, float(tick_width)) / 2.0
    )


def get_circular_tick_intervals(total_len: int, manual_interval: int | None = None) -> tuple[int, int]:
    """Return (large, small) tick intervals for circular scales."""
    if manual_interval is not None and manual_interval > 0:
        tick_large = int(manual_interval)
        tick_small = int(manual_interval) // 10
        return tick_large, tick_small

    return circular_tick_intervals(total_len)


class CircularScaleMarks(NamedTuple):
    """The large scale marks a ring draws: the interval drawn and the end of the bases they run over (marks stand at
    the drawn interval before ``end``)."""

    interval: int
    end: int


def _radial_mark_gap_px(inner_radius_px: float, width_px: float, step: float, total_len: int) -> float:
    """The gap between two radial butt-capped marks ``width_px`` wide, ``step`` of ``total_len`` bases apart round
    their circle, from ``inner_radius_px`` out: between their facing corners nearest the centre, less path rounding."""

    half_angle = min(math.pi, 2.0 * math.pi * float(step) / float(total_len)) / 2.0
    return 2.0 * inner_radius_px * math.sin(half_angle) - width_px * math.cos(half_angle) - _MARK_ROUNDING_PX


@dataclass(frozen=True)
class CircularMarkRing:
    """The ring a Circular scale draws its large marks on: where they stand (the arguments of
    ``get_circular_tick_path_radius_bounds``) and how wide they are."""

    center_radius_px: float
    total_len: int
    track_type: str
    strandedness: bool
    tick_side: str
    tick_length_px: float | None
    tick_width: float
    length_reference_radius_px: float | None
    length_threshold: int


def circular_scale_marks(
    ring: CircularMarkRing,
    manual_interval: int | None,
    *,
    scale_length: int,
    extent: int,
    closes: bool,
) -> CircularScaleMarks:
    """The one owner of the large scale marks a Circular ring draws, for its layout and its drawing alike.

    The interval is the one asked at ``scale_length`` (``get_circular_tick_intervals``), stepped by
    ``scale_mark_interval`` until neighbouring marks keep a gap of one mark width at the marks' inner radius
    (OV-4102). On a circle the record has alone (``closes``), the last mark before ``extent`` is left out when it
    stands closer than one mark width to the mark at the origin, where the circle closes (OV-4116). A ring without
    marks (``tick_side`` none) keeps the interval asked."""

    asked, _ = get_circular_tick_intervals(scale_length, manual_interval=manual_interval)
    width = max(0.0, float(ring.tick_width))
    if asked <= 0 or width <= 0.0 or str(ring.tick_side or "legacy").strip().lower() in {"none", ""}:
        return CircularScaleMarks(asked, extent)
    inner_px, _ = get_circular_tick_path_radius_bounds(
        ring.center_radius_px,
        ring.total_len,
        "large",
        ring.track_type,
        ring.strandedness,
        tick_side=ring.tick_side,
        tick_length_px=ring.tick_length_px,
        length_reference_radius_px=ring.length_reference_radius_px,
        length_threshold=ring.length_threshold,
    )

    def gap_px(step: int) -> float:
        return _radial_mark_gap_px(inner_px, width, step, ring.total_len)

    interval = scale_mark_interval(asked, scale_length, gap_px, width)
    last = (max(0, extent - 1) // interval) * interval
    if closes and last > 0 and gap_px(ring.total_len - last) < width:
        return CircularScaleMarks(interval, last)
    return CircularScaleMarks(interval, extent)


def _format_tick_label_text(tick: int, total_len: int, tick_interval: int | None) -> str:
    """Format circular tick label text with existing kbp/Mbp rules."""
    if total_len < 1000000:
        return f"{scaled_tick_text(tick, 1000, tick_interval)} kbp"
    return f"{tick / 1000000} Mbp"


def _tick_path_ratio_table(track_channel: str, track_type: str, strandedness: bool) -> dict[str, tuple[float, float]]:
    """Return radial ratios for tick line paths (small/large)."""
    if strandedness:
        if track_channel == "long":
            if track_type == "middle":
                return {"small": (0.915, 0.93), "large": (0.91, 0.93)}
            if track_type == "spreadout":
                return {"small": (0.985, 1.0), "large": (0.98, 1.0)}
            if track_type == "tuckin":
                return {"small": (0.845, 0.86), "large": (0.84, 0.86)}
            return {"small": (1.06, 1.08), "large": (0.98, 1.0)}
        if track_type == "middle":
            return {"small": (0.885, 0.90), "large": (0.88, 0.90)}
        if track_type == "spreadout":
            return {"small": (0.985, 1.0), "large": (0.98, 1.0)}
        if track_type == "tuckin":
            return {"small": (0.985, 1.0), "large": (0.98, 1.0)}
        return {"small": (1.06, 1.08), "large": (0.98, 1.0)}

    if track_channel == "long":
        if track_type == "middle":
            return {"small": (0.945, 0.96), "large": (0.94, 0.96)}
        if track_type == "spreadout":
            return {"small": (0.985, 1.0), "large": (0.98, 1.0)}
        if track_type == "tuckin":
            return {"small": (0.885, 0.90), "large": (0.88, 0.90)}
        return {"small": (1.06, 1.08), "large": (0.98, 1.0)}
    if track_type == "middle":
        return {"small": (0.925, 0.94), "large": (0.92, 0.94)}
    if track_type == "spreadout":
        return {"small": (0.985, 1.0), "large": (0.98, 1.0)}
    if track_type == "tuckin":
        return {"small": (0.985, 1.0), "large": (0.98, 1.0)}
    return {"small": (1.06, 1.08), "large": (0.98, 1.0)}


def get_circular_tick_path_ratio_bounds(
    total_len: int,
    track_type: str,
    strandedness: bool,
    *,
    length_threshold: int,
) -> tuple[float, float]:
    """Return (min_ratio, max_ratio) across small/large tick path ratios."""
    track_channel = determine_length_parameter(int(total_len), int(length_threshold))
    ratio_table = _tick_path_ratio_table(track_channel, track_type, strandedness)
    ratio_values = [ratio for pair in ratio_table.values() for ratio in pair]
    return min(ratio_values), max(ratio_values)


def _default_tick_length_px(
    radius: float,
    *,
    length_reference_radius_px: float | None = None,
) -> float:
    reference_radius = float(length_reference_radius_px) if length_reference_radius_px is not None else float(radius)
    return max(6.0, 0.025 * reference_radius)


def get_circular_tick_path_radius_bounds(
    center_radius_px: float,
    total_len: int,
    size: str,
    track_type: str,
    strandedness: bool,
    tick_side: str = "legacy",
    tick_length_px: float | None = None,
    length_reference_radius_px: float | None = None,
    *,
    length_threshold: int,
) -> tuple[float, float]:
    """Return the radial bounds occupied by circular tick marks."""
    normalized_side = str(tick_side or "legacy").strip().lower()
    radius = float(center_radius_px)
    if normalized_side == "legacy":
        track_channel = determine_length_parameter(int(total_len), int(length_threshold))
        ratio = _tick_path_ratio_table(track_channel, track_type, strandedness)
        prox, dist = ratio[size]
        prox_radius = radius * prox
        dist_radius = radius * dist
    else:
        if normalized_side in {"none", ""}:
            return radius, radius
        large_len = (
            float(tick_length_px)
            if tick_length_px is not None
            else _default_tick_length_px(radius, length_reference_radius_px=length_reference_radius_px)
        )
        length_px = large_len if size == "large" else max(3.0, large_len * 0.6)
        if normalized_side == "inside":
            prox_radius = radius
            dist_radius = radius - length_px
        elif normalized_side == "outside":
            prox_radius = radius
            dist_radius = radius + length_px
        elif normalized_side == "both":
            prox_radius = radius - (length_px / 2.0)
            dist_radius = radius + (length_px / 2.0)
        else:
            prox_radius = radius
            dist_radius = radius + length_px
    inner, outer = sorted((float(prox_radius), float(dist_radius)))
    return max(0.0, inner), max(0.0, outer)


def _tick_label_ratio_table(track_channel: str, track_type: str, strandedness: bool) -> dict[str, tuple[float, float]]:
    """Return radial ratios for circular tick labels (small/large)."""
    if strandedness is True:
        if track_channel == "long":
            if track_type == "middle":
                return {"small": (0.88, 1.10), "large": (0.88, 1.13)}
            if track_type == "spreadout":
                return {"small": (0.94, 1.21), "large": (0.94, 1.24)}
            if track_type == "tuckin":
                return {"small": (0.882, 1.10), "large": (0.82, 1.13)}
            return {"small": (0.98, 1.0), "large": (0.98, 1.0)}
        if track_type == "middle":
            return {"small": (0.85, 1.09), "large": (0.85, 1.12)}
        if track_type == "spreadout":
            return {"small": (0.95, 1.21), "large": (0.95, 1.24)}
        if track_type == "tuckin":
            return {"small": (1.03, 1.21), "large": (1.03, 1.24)}
        return {"small": (0.98, 1.0), "large": (0.98, 1.0)}

    if track_channel == "long":
        if track_type == "middle":
            return {"small": (0.90, 1.12), "large": (0.90, 1.15)}
        if track_type == "spreadout":
            return {"small": (0.95, 1.21), "large": (0.95, 1.24)}
        if track_type == "tuckin":
            return {"small": (0.84, 1.14), "large": (0.84, 1.17)}
        return {"small": (0.98, 1.0), "large": (0.98, 1.0)}
    if track_type == "middle":
        return {"small": (0.89, 1.10), "large": (0.89, 1.13)}
    if track_type == "spreadout":
        return {"small": (0.96, 1.21), "large": (0.96, 1.24)}
    if track_type == "tuckin":
        return {"small": (1.03, 1.21), "large": (1.03, 1.24)}
    return {"small": (0.98, 1.0), "large": (0.98, 1.0)}


def _tick_label_path_length(label_text: str, geometry: CircularTickLabelGeometry, total_len: int) -> float:
    """The length, in bp, of the arc a tick label's text path spans: one and a half times the label's width.

    A label whose path would wrap its circle more than once is refused as a track that does not fit
    (``TRACK_LAYOUT``, ``CANNOT_FIT``; OV-2559): the map is too small for its scale labels, and a requested figure
    size counts such a radius as too small. The assembly adds the row of the tick slot.
    """

    length = total_len * 1.5 * geometry.bbox_width_px / (2 * math.pi * max(1.0, geometry.path_radius_px))
    if length > total_len:
        raise ValidationError(
            f"Circular tick label '{label_text}' is longer than the circle it is written on. "
            "Draw the map at a larger radius, or hide the scale.",
            diagnostic={"code": "TRACK_LAYOUT", "reason": "CANNOT_FIT"},
        )
    return length


def get_circular_tick_label_radius_bounds(
    center_radius_px: float,
    total_len: int,
    track_type: str,
    strandedness: bool,
    font_size: float,
    font_family: str,
    manual_interval: int | None = None,
    label_side: str = "legacy",
    tick_side: str = "legacy",
    tick_length_px: float | None = None,
    tick_width: float = 0.0,
    length_reference_radius_px: float | None = None,
    *,
    length_threshold: int,
) -> tuple[float, float] | None:
    """Return (inner, outer) radial bounds occupied by large circular tick labels."""
    if str(label_side or "legacy").strip().lower() in {"none", ""}:
        return None
    ring = CircularMarkRing(
        center_radius_px,
        total_len,
        track_type,
        strandedness,
        tick_side,
        tick_length_px,
        tick_width,
        length_reference_radius_px,
        length_threshold,
    )
    marks = circular_scale_marks(ring, manual_interval, scale_length=total_len, extent=total_len, closes=True)
    tick_large = marks.interval
    if tick_large <= 0:
        return None

    ticks_large_nonzero = [tick for tick in range(0, marks.end, tick_large) if tick != 0]
    if not ticks_large_nonzero:
        return None

    min_radius = float("inf")
    max_radius = float("-inf")
    for tick in ticks_large_nonzero:
        label_text = _format_tick_label_text(tick, total_len, tick_large)
        geometry = resolve_circular_tick_label_geometry(
            center_radius_px=center_radius_px,
            total_len=total_len,
            size="large",
            tick=tick,
            label_text=label_text,
            font_size=font_size,
            font_family=font_family,
            track_type=track_type,
            strandedness=strandedness,
            label_side=label_side,
            tick_side=tick_side,
            tick_length_px=tick_length_px,
            tick_width=tick_width,
            length_reference_radius_px=length_reference_radius_px,
            length_threshold=length_threshold,
        )

        min_radius = min(min_radius, geometry.radial_inner_px)
        max_radius = max(max_radius, geometry.radial_outer_px)

    if not math.isfinite(min_radius) or not math.isfinite(max_radius):
        return None
    if max_radius < min_radius:
        min_radius, max_radius = max_radius, min_radius
    return max(0.0, min_radius), max(0.0, max_radius)


def _raw_tick_label_base_radius(
    *,
    center_radius_px: float,
    total_len: int,
    size: str,
    track_type: str,
    strandedness: bool,
    font_size: float,
    label_side: str,
    tick_length_px: float | None,
    length_reference_radius_px: float | None,
    length_threshold: int,
) -> float | None:
    normalized_side = str(label_side or "legacy").strip().lower()
    radius = float(center_radius_px)
    if normalized_side in {"none", ""}:
        return None
    if normalized_side == "legacy":
        track_channel = determine_length_parameter(int(total_len), int(length_threshold))
        ratio = _tick_label_ratio_table(track_channel, track_type, strandedness)
        prox, _ = ratio[size]
        return radius * prox

    large_len = (
        float(tick_length_px)
        if tick_length_px is not None
        else _default_tick_length_px(radius, length_reference_radius_px=length_reference_radius_px)
    )
    offset = large_len + float(font_size) * 0.9
    if normalized_side == "inside":
        return radius - offset
    return radius + offset


def _separate_label_path_radius_from_tick_band(
    *,
    path_radius: float,
    label_inner_offset_px: float,
    label_outer_offset_px: float,
    tick_inner_px: float,
    tick_outer_px: float,
    label_side: str,
    font_size: float,
    tick_width: float,
) -> float:
    normalized_side = str(label_side or "legacy").strip().lower()
    tick_inner, tick_outer = sorted((float(tick_inner_px), float(tick_outer_px)))
    tick_midpoint = (tick_inner + tick_outer) / 2.0
    desired_side = normalized_side
    if desired_side not in {"inside", "outside"}:
        desired_side = "inside" if float(path_radius) <= tick_midpoint else "outside"

    margin_px = circular_tick_label_margin_px(font_size, tick_width)
    inner = float(path_radius) - float(label_inner_offset_px)
    outer = float(path_radius) + float(label_outer_offset_px)
    adjusted = float(path_radius)
    if desired_side == "inside":
        max_outer = tick_inner - margin_px
        if outer > max_outer:
            adjusted -= outer - max_outer
    else:
        min_inner = tick_outer + margin_px
        if inner < min_inner:
            adjusted += min_inner - inner
    return max(1.0, adjusted)


def _tick_label_radial_offsets(
    *,
    bbox_height_px: float,
    dominant_baseline: str,
    reverse_path: bool,
) -> tuple[float, float]:
    """Return (inner_offset, outer_offset) from the text path radius."""
    bbox_height = max(0.0, float(bbox_height_px))
    baseline = str(dominant_baseline or "middle").strip().lower()
    if baseline == "middle":
        half_height = bbox_height / 2.0
        return half_height, half_height
    if baseline == "text-before-edge":
        return (0.0, bbox_height) if reverse_path else (bbox_height, 0.0)
    if baseline == "text-after-edge":
        return (bbox_height, 0.0) if reverse_path else (0.0, bbox_height)
    half_height = bbox_height / 2.0
    return half_height, half_height


def resolve_circular_tick_label_geometry(
    *,
    center_radius_px: float,
    total_len: int,
    size: str,
    tick: int,
    label_text: str,
    font_size: float,
    font_family: str,
    track_type: str,
    strandedness: bool,
    label_side: str = "legacy",
    tick_side: str = "legacy",
    tick_length_px: float | None = None,
    tick_width: float = 0.0,
    length_reference_radius_px: float | None = None,
    length_threshold: int,
) -> CircularTickLabelGeometry:
    """Resolve one circular tick label path and its radial text footprint."""
    label_radius_base = _raw_tick_label_base_radius(
        center_radius_px=center_radius_px,
        total_len=total_len,
        size=size,
        track_type=track_type,
        strandedness=strandedness,
        font_size=font_size,
        label_side=label_side,
        tick_length_px=tick_length_px,
        length_reference_radius_px=length_reference_radius_px,
        length_threshold=length_threshold,
    )
    if label_radius_base is None:
        return CircularTickLabelGeometry(0.0, 0.0, 0.0, 0.0, 0.0)

    bbox_width_px, bbox_height_px = drawn_text_box(label_text, font_family, font_size)
    anchor_value, dominant_baseline = set_tick_label_anchor_value(total_len, tick)
    angle = position_turn_angle(tick, total_len)
    reverse_path = 90 <= angle < 270
    path_radius = float(label_radius_base)
    label_inner_offset_px, label_outer_offset_px = _tick_label_radial_offsets(
        bbox_height_px=float(bbox_height_px),
        dominant_baseline=dominant_baseline,
        reverse_path=reverse_path,
    )
    tick_inner, tick_outer = get_circular_tick_path_radius_bounds(
        center_radius_px=center_radius_px,
        total_len=total_len,
        size=size,
        track_type=track_type,
        strandedness=strandedness,
        tick_side=tick_side,
        tick_length_px=tick_length_px,
        length_reference_radius_px=length_reference_radius_px,
        length_threshold=length_threshold,
    )
    normalized_label_side = str(label_side or "legacy").strip().lower()
    normalized_tick_side = str(tick_side or "legacy").strip().lower()
    if normalized_label_side in {"inside", "outside"} and normalized_tick_side in {"inside", "outside", "both"}:
        # One gap on either side: the label's text box stands the label margin from the tick marks (OV-3300).
        margin_px = circular_tick_label_margin_px(font_size, tick_width)
        if normalized_label_side == "inside":
            path_radius = float(tick_inner) - margin_px - label_outer_offset_px
        else:
            path_radius = float(tick_outer) + margin_px + label_inner_offset_px
    if str(tick_side or "legacy").strip().lower() not in {"none", ""}:
        path_radius = _separate_label_path_radius_from_tick_band(
            path_radius=path_radius,
            label_inner_offset_px=label_inner_offset_px,
            label_outer_offset_px=label_outer_offset_px,
            tick_inner_px=tick_inner,
            tick_outer_px=tick_outer,
            label_side=label_side,
            font_size=font_size,
            tick_width=tick_width,
        )
    return CircularTickLabelGeometry(
        path_radius_px=path_radius,
        radial_inner_px=max(0.0, path_radius - label_inner_offset_px),
        radial_outer_px=max(0.0, path_radius + label_outer_offset_px),
        bbox_width_px=float(bbox_width_px),
        bbox_height_px=float(bbox_height_px),
        text_anchor=anchor_value,
        dominant_baseline=dominant_baseline,
        reverse_path=reverse_path,
    )


TickMark = tuple[tuple[float, float], tuple[float, float]]


def circular_tick_marks(
    radius: float,
    total_len: int,
    size: str,
    ticks: list,
    track_type: str,
    strandedness: bool,
    tick_side: str = "legacy",
    tick_length_px: float | None = None,
    length_reference_radius_px: float | None = None,
    record_transform: RecordDisplayTransform | None = None,
    *,
    length_threshold: int,
) -> list[TickMark]:
    """The tick marks as drawn: each from its point nearer the centre to its point farther out."""

    if str(tick_side or "legacy").strip().lower() in {"none", ""}:
        return []
    prox_radius, dist_radius = get_circular_tick_path_radius_bounds(
        center_radius_px=radius,
        total_len=total_len,
        size=size,
        track_type=track_type,
        strandedness=strandedness,
        tick_side=tick_side,
        tick_length_px=tick_length_px,
        length_reference_radius_px=length_reference_radius_px,
        length_threshold=length_threshold,
    )
    marks: list[TickMark] = []
    for tick in ticks:
        if record_transform is not None and record_transform.circle is not None:
            tick = record_transform.source_boundary_to_display_offset(tick)
        elif record_transform is not None and record_transform.start_coordinate is not None:
            tick = record_transform.source_base_to_display_index(tick or 1)
        angle = position_angle(tick, total_len)
        marks.append((circle_point(prox_radius, angle), circle_point(dist_radius, angle)))
    return marks


def generate_circular_tick_paths(
    radius: float,
    total_len: int,
    size: str,
    ticks: list,
    tick_width: float,
    track_type: str,
    strandedness: bool,
    tick_side: str = "legacy",
    tick_length_px: float | None = None,
    length_reference_radius_px: float | None = None,
    record_transform: RecordDisplayTransform | None = None,
    *,
    length_threshold: int,
) -> list[Path]:
    """
    Generates SVG path descriptions for tick marks on a circular canvas.
    """
    tick_paths_list: list[Path] = []
    for (prox_x, prox_y), (dist_x, dist_y) in circular_tick_marks(
        radius,
        total_len,
        size,
        ticks,
        track_type,
        strandedness,
        tick_side=tick_side,
        tick_length_px=tick_length_px,
        length_reference_radius_px=length_reference_radius_px,
        record_transform=record_transform,
        length_threshold=length_threshold,
    ):
        tick_path_desc: str = "M " + path_point(prox_x, prox_y) + " L" + path_point(dist_x, dist_y) + " z"
        tick_path = Path(d=tick_path_desc, stroke="gray", stroke_width=tick_width)
        tick_paths_list.append(tick_path)
    return tick_paths_list


def set_tick_label_anchor_value(
    total_len: int, tick: float
) -> tuple[Literal["middle"], Literal["text-after-edge", "text-before-edge", "middle", "hanging"]]:
    """
    Determines the anchor and baseline values for tick labels based on their position.

    Tick labels are centered on their tick; only the baseline changes by angle.
    """
    anchor_value: Literal["middle"] = "middle"
    angle: float = position_turn_angle(tick, total_len)
    baseline_value: Literal["text-after-edge", "text-before-edge", "middle", "hanging"]
    if 0 <= angle < 90:
        baseline_value = "text-after-edge"
    elif 90 <= angle < 270:
        baseline_value = "text-before-edge"
    else:
        baseline_value = "text-after-edge"
    return anchor_value, baseline_value


def _tick_label_path_range(
    *,
    tick: float,
    label_as_feature_length: float,
    reverse_path: bool,
    text_anchor: str,
) -> tuple[float, float, str]:
    label_length = float(label_as_feature_length)
    anchor = str(text_anchor or "middle").strip().lower()
    if anchor == "start":
        start_tick = float(tick)
        end_tick = float(tick) - label_length if reverse_path else float(tick) + label_length
        return start_tick, end_tick, "0%"
    if anchor == "end":
        start_tick = float(tick) + label_length if reverse_path else float(tick) - label_length
        end_tick = float(tick)
        return start_tick, end_tick, "100%"
    half_length = label_length / 2.0
    if reverse_path:
        return float(tick) + half_length, float(tick) - half_length, "50%"
    return float(tick) - half_length, float(tick) + half_length, "50%"


def circular_tick_labels(
    radius: float,
    total_len: int,
    size: str,
    ticks: list,
    font_size: float,
    font_family: str,
    track_type: str,
    strandedness: bool,
    label_side: str = "legacy",
    tick_side: str = "legacy",
    tick_length_px: float | None = None,
    tick_width: float = 0.0,
    length_reference_radius_px: float | None = None,
    record_transform: RecordDisplayTransform | None = None,
    tick_interval: int | None = None,
    *,
    length_threshold: int,
) -> list[tuple[str, float, CircularTickLabelGeometry]]:
    """The tick labels as drawn: each one's text, its display position, and its geometry."""

    normalized_side = str(label_side or "legacy").strip().lower()
    if normalized_side in {"none", ""}:
        return []
    labels: list[tuple[str, float, CircularTickLabelGeometry]] = []
    # The length the labels are written for: on a circle several records share, its longest record's.
    place = None if record_transform is None else record_transform.circle
    label_length = total_len if place is None else place.scale_length
    for tick in ticks:
        label_text = _format_tick_label_text(tick, label_length, tick_interval)
        if record_transform is not None and record_transform.circle is not None:
            tick = record_transform.source_boundary_to_display_offset(tick)
        elif record_transform is not None and record_transform.start_coordinate is not None:
            tick = record_transform.source_base_to_display_index(tick)
        geometry = resolve_circular_tick_label_geometry(
            center_radius_px=radius,
            total_len=total_len,
            size=size,
            tick=tick,
            label_text=label_text,
            font_size=font_size,
            font_family=font_family,
            track_type=track_type,
            strandedness=strandedness,
            label_side=label_side,
            tick_side=tick_side,
            tick_length_px=tick_length_px,
            tick_width=tick_width,
            length_reference_radius_px=length_reference_radius_px,
            length_threshold=length_threshold,
        )
        labels.append((label_text, tick, geometry))
    return labels


def generate_circular_tick_labels(
    radius: float,
    total_len: int,
    size: str,
    ticks: list,
    stroke: str,
    fill: str,
    font_size: float,
    font_weight: str,
    font_family: str,
    track_type: str,
    strandedness: bool,
    label_side: str = "legacy",
    tick_side: str = "legacy",
    tick_length_px: float | None = None,
    tick_width: float = 0.0,
    length_reference_radius_px: float | None = None,
    group_identifier: str | None = None,
    record_identifier: str | None = None,
    record_transform: RecordDisplayTransform | None = None,
    tick_interval: int | None = None,
    *,
    length_threshold: int,
) -> list[Text]:
    tick_label_paths_list: list[Text] = []
    for label_index, (label_text, tick, geometry) in enumerate(
        circular_tick_labels(
            radius,
            total_len,
            size,
            ticks,
            font_size,
            font_family,
            track_type,
            strandedness,
            label_side=label_side,
            tick_side=tick_side,
            tick_length_px=tick_length_px,
            tick_width=tick_width,
            length_reference_radius_px=length_reference_radius_px,
            record_transform=record_transform,
            tick_interval=tick_interval,
            length_threshold=length_threshold,
        )
    ):
        path_radius = geometry.path_radius_px
        label_as_feature_length = _tick_label_path_length(label_text, geometry, total_len)
        label_start, label_end, start_offset = _tick_label_path_range(
            tick=tick,
            label_as_feature_length=label_as_feature_length,
            reverse_path=geometry.reverse_path,
            text_anchor=geometry.text_anchor,
        )
        # Clockwise from label_start to label_end, or anticlockwise on a reversed (lower-half) path.
        tick_label_paths_list.extend(
            text_along_circle(
                label_text,
                path_radius,
                position_angle(label_start, total_len),
                span_angle(label_end - label_start, total_len),
                id_parts=(group_identifier, record_identifier, size, label_index, tick, total_len),
                startOffset=start_offset,
                text_anchor=geometry.text_anchor,
                dominant_baseline=geometry.dominant_baseline,
                font_size=font_size,
                font_style="normal",
                font_weight="normal",
                font_family=font_family,
            )
        )
    return tick_label_paths_list


def text_along_circle(
    text: str,
    radius: float,
    start_deg: float,
    span_deg: float,
    *,
    id_parts: tuple[object, ...],
    dominant_baseline: str | None = None,
    **text_path_attributes: object,
) -> tuple[Path, Text]:
    """``text`` along the circle of ``radius`` from ``start_deg`` over ``span_deg`` (positive clockwise): the
    invisible path, with a stable id from ``id_parts`` and the arc, and the text that follows it.
    ``dominant_baseline`` set places the path on that baseline in browsers only (CairoSVG keeps the alphabetic
    baseline on a path), so a label both must place alike leaves it unset."""

    path_desc = circle_arc(radius, start_deg, span_deg)
    path = Path(
        id=stable_svg_id("circular_tick_label_path", *id_parts, text, path_desc),
        d=path_desc,
        stroke="none",
        fill="none",
    )
    baseline = {} if dominant_baseline is None else {"dominant_baseline": dominant_baseline}
    label = Text("", **baseline)
    label.add(TextPath(path, text=text, method="align", **baseline, **text_path_attributes))
    return path, label


__all__ = [
    "CircularTickLabelGeometry",
    "TickMark",
    "circular_tick_labels",
    "circular_tick_marks",
    "get_circular_tick_intervals",
    "CircularMarkRing",
    "CircularScaleMarks",
    "circular_scale_marks",
    "get_circular_tick_label_radius_bounds",
    "text_along_circle",
    "get_circular_tick_path_radius_bounds",
    "get_circular_tick_path_ratio_bounds",
    "generate_circular_tick_labels",
    "generate_circular_tick_paths",
    "resolve_circular_tick_label_geometry",
    "set_tick_label_anchor_value",
]
