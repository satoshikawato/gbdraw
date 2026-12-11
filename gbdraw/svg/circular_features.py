#!/usr/bin/env python
# coding: utf-8

"""Circular feature paths: introns, arrows and blocks between explicit radii.

Every arc goes through :func:`gbdraw.svg.circular_arcs.circle_arc_to`, which
splits it so that no drawn arc is near 180 or 360 degrees. The factor-based
functions resolve the three radii of a feature track and draw through the
explicit-radii functions.
"""

import math
from collections.abc import Sequence
from typing import TYPE_CHECKING, Callable, Dict, NamedTuple, TypeVar, Union

from .arrows import (
    LinearBlockGlyph,
    calculate_arrow_shaft_bounds,
    block_path_with_open_caps,
    cap_arrow_head_length,
    has_arrow_shaft,
    in_drawing_order,
    is_legacy_arrow_short,
    linear_block_glyph,
    set_arrow_shoulder,
)
from ..layout.circular import calculate_feature_position_factors_circular
from .circular_arcs import circle_arc_to, circle_point, position_angle, span_angle
from .path_data import path_point

if TYPE_CHECKING:
    from ..features.objects import FeatureDisplayPart, FeatureLocationPart, FeatureObject

CircularCoordDict = Dict[str, Union[str, int]]
_Piece = TypeVar("_Piece")


class RunPiece(NamedTuple):
    """One drawn piece of a feature as the run rule (``circular_runs``) reads it: its kind, location part
    (``segment_id``) and bounds (``location``), and the direction the feature runs along the circle there
    (``orientation``, 1 or -1)."""

    location: "FeatureLocationPart"
    orientation: int


def _point(radius: float, position: float, total_length: int) -> str:
    return path_point(*circle_point(radius, position_angle(position, total_length)))


def _arc_to(radius: float, from_position: float, span_bp: float, total_length: int) -> str:
    return circle_arc_to(radius, position_angle(from_position, total_length), span_angle(span_bp, total_length))


def _span_bp(coord_dict: Dict[str, Union[str, int]], total_length: int) -> int:
    """The bases a block covers, from its raw bounds: ``end - start``, plus the record's length for a block over
    the origin (start > end). A block over the whole record (1..N) covers N."""
    coord_start = int(coord_dict["coord_start"])
    coord_end = int(coord_dict["coord_end"])
    return coord_end - coord_start if coord_end >= coord_start else coord_end - coord_start + total_length


def _strand_ends(coord_dict: Dict[str, Union[str, int]], total_length: int) -> tuple[str, int, int, float]:
    """The strand, the tail and head positions of a directional block, and the direction of travel."""
    coord_strand = str(coord_dict["coord_strand"])
    coord_start = int(coord_dict["coord_start"]) % total_length
    coord_end = int(coord_dict["coord_end"]) % total_length
    if coord_strand == "positive":
        return coord_strand, coord_start, coord_end, 1.0
    return coord_strand, coord_end, coord_start, -1.0


def _arrow_span(coord_dict: Dict[str, Union[str, int]], total_length: int) -> tuple[str, int, int, float, float]:
    """``_strand_ends`` and the block's length in bp, from tail to tip (``_span_bp``)."""
    coord_strand, arrow_start, arrow_end, direction = _strand_ends(coord_dict, total_length)
    return coord_strand, arrow_start, arrow_end, direction, float(_span_bp(coord_dict, total_length))


def _open_tail(coord_dict: Dict[str, Union[str, int]], coord_strand: str) -> bool:
    return bool(coord_dict.get("open_start" if coord_strand == "positive" else "open_end"))


def _factor_radii(
    radius: float,
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    track_ratio: float,
    cds_ratio: float,
    offset: float,
    track_type: str,
    strandedness: bool,
    track_id: int,
) -> tuple[float, float, float]:
    factors = calculate_feature_position_factors_circular(
        total_length, str(coord_dict["coord_strand"]), track_ratio, cds_ratio, offset, track_type, strandedness, track_id
    )
    return radius * factors[0], radius * factors[1], radius * factors[2]


def generate_circular_intron_path_with_radii(
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    center_radius_px: float,
) -> list[str]:
    raw_start = int(coord_dict["coord_start"])
    raw_end = int(coord_dict["coord_end"])
    arc_start = raw_start % total_length
    # A connector spans a half-open gap between two parts (``connector_gaps``), start < end.
    coord_len_bp = (raw_end % total_length - arc_start) % total_length
    # Introns follow the axis direction (clockwise in this coordinate system).
    feature_path = (
        f"M {_point(center_radius_px, arc_start, total_length)} "
        f"{_arc_to(center_radius_px, arc_start, coord_len_bp, total_length)}"
    )
    return ["line", feature_path]


def generate_circular_arrow_path_with_radii(
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    cds_arrow_length: float,
    inner_radius_px: float,
    center_radius_px: float,
    outer_radius_px: float,
) -> list[str]:
    """Generate the legacy five-vertex circular arrow with explicit radii."""
    coord_strand, arrow_start, arrow_end, direction, coord_len_bp = _arrow_span(coord_dict, total_length)

    point = _point(center_radius_px, arrow_end, total_length)
    start_inner = _point(inner_radius_px, arrow_start, total_length)
    start_outer = _point(outer_radius_px, arrow_start, total_length)
    open_tail = _open_tail(coord_dict, coord_strand)
    if is_legacy_arrow_short(coord_len_bp, cds_arrow_length):
        return block_path_with_open_caps(f"M {start_inner} L {point} L {start_outer} z", open_tail=open_tail)

    shoulder = set_arrow_shoulder(coord_strand, arrow_end, cds_arrow_length) % total_length
    arc_len_bp = direction * (coord_len_bp - cds_arrow_length)
    feature_path = (
        f"M {start_inner} {_arc_to(inner_radius_px, arrow_start, arc_len_bp, total_length)} L {point} "
        f"L {_point(outer_radius_px, shoulder, total_length)} "
        f"{_arc_to(outer_radius_px, shoulder, -arc_len_bp, total_length)} z"
    )
    return block_path_with_open_caps(feature_path, open_tail=open_tail)


def generate_circular_narrow_arrow_path_with_radii(
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    head_length_bp: float,
    inner_radius_px: float,
    center_radius_px: float,
    outer_radius_px: float,
    shaft_width_ratio: float,
) -> list[str]:
    """Generate a narrow-shaft arrow using explicit feature radii."""
    coord_strand, arrow_start, arrow_end, direction, coord_len_bp = _arrow_span(coord_dict, total_length)
    resolved_head_length_bp = cap_arrow_head_length(coord_len_bp, head_length_bp)

    point = _point(center_radius_px, arrow_end, total_length)
    open_tail = _open_tail(coord_dict, coord_strand)
    if not has_arrow_shaft(coord_len_bp, resolved_head_length_bp):
        feature_path = (
            f"M {_point(inner_radius_px, arrow_start, total_length)} L {point} "
            f"L {_point(outer_radius_px, arrow_start, total_length)} z"
        )
        return block_path_with_open_caps(feature_path, open_tail=open_tail)

    shoulder = set_arrow_shoulder(coord_strand, arrow_end, resolved_head_length_bp) % total_length
    shaft_inner_radius_px, shaft_outer_radius_px = calculate_arrow_shaft_bounds(
        inner_radius_px,
        center_radius_px,
        outer_radius_px,
        shaft_width_ratio,
    )
    shaft_len_bp = direction * (coord_len_bp - resolved_head_length_bp)
    feature_path = (
        f"M {_point(shaft_inner_radius_px, arrow_start, total_length)} "
        f"{_arc_to(shaft_inner_radius_px, arrow_start, shaft_len_bp, total_length)} "
        f"L {_point(inner_radius_px, shoulder, total_length)} L {point} "
        f"L {_point(outer_radius_px, shoulder, total_length)} L {_point(shaft_outer_radius_px, shoulder, total_length)} "
        f"{_arc_to(shaft_outer_radius_px, shoulder, -shaft_len_bp, total_length)} z"
    )
    return block_path_with_open_caps(feature_path, open_tail=open_tail)


def generate_circular_rectangle_path_with_radii(
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    inner_radius_px: float,
    center_radius_px: float,
    outer_radius_px: float,
) -> list[str]:
    del center_radius_px
    coord_strand = str(coord_dict["coord_strand"])
    coord_start = int(coord_dict["coord_start"])
    coord_end = int(coord_dict["coord_end"])
    coord_len_bp = _span_bp(coord_dict, total_length)
    if coord_strand == "positive":
        rect_start, rect_end, span_bp = coord_start, coord_end, float(coord_len_bp)
    else:
        rect_start, rect_end, span_bp = coord_end, coord_start, -float(coord_len_bp)

    start_inner = _point(inner_radius_px, rect_start, total_length)
    end_outer = f"L {_point(outer_radius_px, rect_end, total_length)}"
    feature_path = (
        f"M {start_inner} {_arc_to(inner_radius_px, rect_start, span_bp, total_length)} {end_outer} "
        f"{_arc_to(outer_radius_px, rect_end, -span_bp, total_length)} z"
    )
    return block_path_with_open_caps(
        feature_path,
        open_tail=_open_tail(coord_dict, coord_strand),
        tail_cap=f"L {start_inner}",
        end_cap=end_outer if coord_dict.get("open_end" if coord_strand == "positive" else "open_start") else None,
    )


def generate_circular_narrow_arrow_shaft_path_with_radii(
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    inner_radius_px: float,
    center_radius_px: float,
    outer_radius_px: float,
    shaft_width_ratio: float,
) -> list[str]:
    """Generate a reduced-width body block for a multipart arrow."""
    shaft_inner_radius_px, shaft_outer_radius_px = calculate_arrow_shaft_bounds(
        inner_radius_px,
        center_radius_px,
        outer_radius_px,
        shaft_width_ratio,
    )
    return generate_circular_rectangle_path_with_radii(
        coord_dict,
        total_length,
        shaft_inner_radius_px,
        center_radius_px,
        shaft_outer_radius_px,
    )


def circular_feature_parts(feature_object: "FeatureObject", total_length: int) -> list[tuple[CircularCoordDict, bool]]:
    """The parts a Circular feature is drawn with, each with its ``is_last``, in drawing order
    (``in_drawing_order``: lines under blocks): its pieces (the record's display fragments when it is projected,
    else its location parts), each run of them as one piece (``circular_runs``). A feature whose two parts are
    drawn as one block (``FeatureObject.joins_over_origin``) is drawn without a split where they meet, in either
    case (``_merged_origin_spanning_block``, ``circular_runs``). The feature path and the leader anchor
    (``circular_feature_edge_radii_at``) read these same parts."""
    if feature_object.display_parts is None:
        merged = _merged_origin_spanning_block(feature_object, total_length)
        if merged is not None:
            return [merged]
        pieces = [_location_piece(part) for part in feature_object.location]
    else:
        pieces = [_display_piece(part) for part in feature_object.display_parts]
    runs = _runs(pieces, _as_read, total_length, across_parts=feature_object.joins_over_origin)
    parts: list[tuple[CircularCoordDict, bool]] = []
    for coord in (_run_location(run, total_length) for run in runs):
        coord_dict: CircularCoordDict = {
            "coord_type": str(coord.kind),
            "coord_strand": coord.strand,
            "coord_start": coord.start,
            "coord_end": coord.end,
            "open_start": coord.open_start,
            "open_end": coord.open_end,
        }
        parts.append((coord_dict, bool(coord.is_last)))
    return in_drawing_order(parts, lambda part: str(part[0]["coord_type"]))


def _display_piece(part: "FeatureDisplayPart") -> RunPiece:
    """A display fragment of a projected feature as the run rule reads it: its location part is its
    ``part_index``, its direction the fragment's ``orientation``."""
    return RunPiece(part.location, part.fragment.orientation)


def _location_piece(part: "FeatureLocationPart") -> RunPiece:
    """A location part of the whole view as the run rule reads it: the feature runs along its strand."""
    return RunPiece(part, -1 if part.strand == "negative" else 1)


def _as_read(piece: RunPiece) -> RunPiece:
    return piece


def _runs(
    pieces: "Sequence[_Piece]", read: Callable[[_Piece], RunPiece], total_length: int, *, across_parts: bool
) -> list[list[_Piece]]:
    """``pieces`` (in the feature's traversal order, each read by ``read``) in runs that are drawn as one piece.

    A piece continues the run before it where it is of the same kind and starts where that run ends, read in the
    feature's direction and also over the end of the axis of a ``total_length`` circle: within one location part
    (one ``segment_id`` of a kind), which the display start cuts at the axis end (OV-4053) and a connector over
    the record's origin crosses in two pieces (``connector_gaps``), and, with ``across_parts``
    (``FeatureObject.joins_over_origin``), from one part into the next where the feature joins over the origin
    (OV-3866). A record on a circle it shares with other records is cut at the two ends of its arc, next to the
    gaps to the other records: the pieces there do not meet and stay apart."""
    runs: list[list[_Piece]] = []
    for piece in pieces:
        if runs and _continues(read(runs[-1][-1]), read(piece), total_length, across_parts=across_parts):
            runs[-1].append(piece)
        else:
            runs.append([piece])
    return runs


def _continues(last: RunPiece, piece: RunPiece, total_length: int, *, across_parts: bool) -> bool:
    """Whether ``piece`` goes on from ``last`` as one drawn piece (``_runs``)."""
    before, after = last.location, piece.location
    return before.kind == after.kind and (across_parts or before.segment_id == after.segment_id) and (
        (after.start - before.end if last.orientation == 1 else before.start - after.end) % total_length == 0
    )


def circular_runs(
    parts: "Sequence[FeatureDisplayPart]", total_length: int, *, across_parts: bool
) -> list[list["FeatureDisplayPart"]]:
    """The display pieces of a projected feature (``parts``, in its traversal order) in the runs the Circular
    drawer draws as one piece (``_runs``)."""
    return _runs(parts, _display_piece, total_length, across_parts=across_parts)


def _run_ends(run: Sequence[RunPiece]) -> tuple[RunPiece, RunPiece]:
    """The pieces at the low and the high end of a run (``_runs``) on the display axis."""
    return (run[0], run[-1]) if run[0].orientation == 1 else (run[-1], run[0])


def _bounds(run: Sequence[RunPiece], total_length: int) -> tuple[int, int]:
    """The start of a run's low end piece and the end of its high one (``run_bounds``). A run of one piece keeps
    its own bounds: a zero-length part (a between position, 500^501) stays 0 bp, not the whole circle."""
    if len(run) == 1:
        return run[0].location.start, run[0].location.end
    low, high = _run_ends(run)
    start = low.location.start
    return start, end_over_origin(start, high.location.end, total_length)


def run_bounds(run: "Sequence[FeatureDisplayPart]", total_length: int) -> tuple[int, int]:
    """Where a run (``circular_runs``) starts and ends on a ``total_length`` circle: at the start of its low end
    piece and the end of its high one (``end_over_origin``: an end before the start for a run over the end of the
    axis, one circle after the start for a run round the whole circle)."""
    return _bounds([_display_piece(part) for part in run], total_length)


def _run_location(run: Sequence[RunPiece], total_length: int) -> "FeatureLocationPart":
    """One run (``_runs``) as the one piece it is drawn as: open where its end pieces are, last where one of its
    pieces is (so the arrowhead stays at the feature's 3' end)."""
    low, high = _run_ends(run)
    start, end = _bounds(run, total_length)
    return low.location._replace(
        start=start, end=end, is_last=any(piece.location.is_last for piece in run),
        open_start=low.location.open_start, open_end=high.location.open_end,
    )


def end_over_origin(start: int, end: int, total_length: int) -> int:
    """The end of one block from ``start`` to ``end`` over the origin: ``end``, or ``start`` plus the circle's length
    when the block closes the circle (its two parts touch at both ends, OV-3866), which ``_span_bp`` and the label
    embed check read as the whole circle instead of 0 bp."""
    return end if (end - start) % total_length else start + total_length


def _merged_origin_spanning_block(
    feature_object: "FeatureObject", total_length: int
) -> tuple[CircularCoordDict, bool] | None:
    """The two blocks of a feature drawn as one block (``FeatureObject.joins_over_origin``, e.g. a D-loop as
    ``join(end..genome,1..start)``): its location runs in the order ``origin_join_order`` gives, the first part's
    3' end meeting the second part's 5' end, at the first part's end on the plus strand and at its start on the
    minus strand. The block runs from the start of the low one to the end of the high one (``end_over_origin``),
    over the origin or round the whole circle."""
    if not feature_object.joins_over_origin:
        return None
    block_coords = [coord for coord in feature_object.location if coord.kind == "block"]
    first, second = block_coords
    low, high = (second, first) if first.strand == "negative" else (first, second)
    merged: CircularCoordDict = {
        "coord_type": "block",
        "coord_strand": first.strand,
        "coord_start": int(low.start),
        "coord_end": end_over_origin(int(low.start), int(high.end), total_length),
        "open_start": low.open_start,
        "open_end": high.open_end,
    }
    return merged, any(coord.is_last for coord in block_coords)


def _ray_radius_on_chord(angle_deg: float, start: tuple[float, float], end: tuple[float, float]) -> float:
    """Where the ray from the centre at ``angle_deg`` meets the straight edge from ``start`` to ``end``."""
    ux, uy = circle_point(1.0, angle_deg)
    dx, dy = end[0] - start[0], end[1] - start[1]
    across = ux * dy - uy * dx
    if abs(across) <= 1e-12:
        return math.hypot(*start)
    return (start[0] * dy - start[1] * dx) / across


def circular_block_edge_radii_at(
    coord_dict: CircularCoordDict,
    glyph: LinearBlockGlyph,
    position_bp: float,
    total_length: int,
    head_length_bp: float,
    inner_radius_px: float,
    center_radius_px: float,
    outer_radius_px: float,
    shaft_width_ratio: float,
) -> tuple[float, float]:
    """The inner and outer radius, at ``position_bp`` (held to the block), of the outline the block's path draws as
    ``glyph`` (``generate_circular_*_path_with_radii``): the lane's edges on a rectangle, the shaft's on a narrowed
    shaft, and in an arrowhead the straight edges from the shoulder's corners to the tip on the centre radius."""
    if glyph == "rectangle":
        return inner_radius_px, outer_radius_px
    full_width = float(shaft_width_ratio) == 1.0
    shaft_inner_px, shaft_outer_px = (
        (inner_radius_px, outer_radius_px)
        if full_width
        else calculate_arrow_shaft_bounds(inner_radius_px, center_radius_px, outer_radius_px, shaft_width_ratio)
    )
    if glyph == "shaft":
        return shaft_inner_px, shaft_outer_px
    coord_strand, tail, tip, direction, coord_len_bp = _arrow_span(coord_dict, total_length)
    if full_width:
        head_bp, triangle = float(head_length_bp), is_legacy_arrow_short(coord_len_bp, head_length_bp)
    else:
        head_bp = cap_arrow_head_length(coord_len_bp, head_length_bp)
        triangle = not has_arrow_shaft(coord_len_bp, head_bp)
    shoulder_from_tail_bp = 0.0 if triangle else coord_len_bp - head_bp
    from_tail_bp = (direction * (float(position_bp) - tail)) % total_length
    if from_tail_bp > coord_len_bp:
        # Past the block: hold to the nearer end.
        from_tail_bp = coord_len_bp if from_tail_bp - coord_len_bp < total_length - from_tail_bp else 0.0
    if from_tail_bp < shoulder_from_tail_bp:
        return shaft_inner_px, shaft_outer_px
    shoulder_angle = position_angle(tail + direction * shoulder_from_tail_bp, total_length)
    tip_point = circle_point(center_radius_px, position_angle(tip, total_length))
    angle = position_angle(tail + direction * from_tail_bp, total_length)
    return (
        _ray_radius_on_chord(angle, circle_point(inner_radius_px, shoulder_angle), tip_point),
        _ray_radius_on_chord(angle, circle_point(outer_radius_px, shoulder_angle), tip_point),
    )


def circular_feature_edge_radii_at(
    feature_object: "FeatureObject",
    position_bp: float,
    total_length: int,
    head_length_bp: float,
    radii_px: tuple[float, float, float],
    shaft_width_ratio: float,
) -> tuple[float, float]:
    """The inner and outer radius of the outline ``feature_object`` is drawn with at ``position_bp``, in its lane of
    ``radii_px`` (inner, centre, outer): read on the drawn block that holds the position, or the nearest one. A
    leader that starts there starts on the feature's ink, also beside an arrowhead that narrows toward its tip."""
    best: tuple[float, CircularCoordDict, bool] | None = None
    for coord_dict, is_last in circular_feature_parts(feature_object, total_length):
        if coord_dict["coord_type"] != "block":
            continue
        span_bp = _span_bp(coord_dict, total_length)
        offset_bp = (float(position_bp) - int(coord_dict["coord_start"])) % total_length
        miss_bp = 0.0 if offset_bp <= span_bp else min(offset_bp - span_bp, total_length - offset_bp)
        if best is None or miss_bp < best[0]:
            best = (miss_bp, coord_dict, is_last)
    if best is None:
        return radii_px[0], radii_px[2]
    _, coord_dict, is_last = best
    glyph = linear_block_glyph(feature_object.glyph_kind, str(coord_dict["coord_strand"]), is_last, shaft_width_ratio)
    return circular_block_edge_radii_at(
        coord_dict, glyph, position_bp, total_length, head_length_bp, *radii_px, shaft_width_ratio
    )


def generate_circular_intron_path(
    radius: float,
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    track_ratio: float,
    cds_ratio: float,
    offset: float,
    track_type: str,
    strandedness: bool,
    track_id: int = 0,
) -> list[str]:
    """An intron on the centre radius of its feature track (factor-based layout); ``["line", path]``."""
    _, center_radius_px, _ = _factor_radii(
        radius, coord_dict, total_length, track_ratio, cds_ratio, offset, track_type, strandedness, track_id
    )
    return generate_circular_intron_path_with_radii(coord_dict, total_length, center_radius_px)


def generate_circular_arrow_path(
    radius: float,
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    cds_arrow_length: float,
    track_ratio: float,
    cds_ratio: float,
    offset: float,
    track_type: str,
    strandedness: bool,
    track_id: int = 0,
) -> list[str]:
    """The legacy five-vertex arrow of a feature track (factor-based layout); ``["block", path, ...]``."""
    return generate_circular_arrow_path_with_radii(
        coord_dict,
        total_length,
        cds_arrow_length,
        *_factor_radii(radius, coord_dict, total_length, track_ratio, cds_ratio, offset, track_type, strandedness, track_id),
    )


def generate_circular_narrow_arrow_path(
    radius: float,
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    head_length_bp: float,
    track_ratio: float,
    cds_ratio: float,
    offset: float,
    track_type: str,
    strandedness: bool,
    shaft_width_ratio: float,
    track_id: int = 0,
) -> list[str]:
    """Generate a narrow-shaft arrow using legacy factor-based layout."""
    return generate_circular_narrow_arrow_path_with_radii(
        coord_dict,
        total_length,
        head_length_bp,
        *_factor_radii(radius, coord_dict, total_length, track_ratio, cds_ratio, offset, track_type, strandedness, track_id),
        shaft_width_ratio,
    )


def generate_circular_narrow_arrow_shaft_path(
    radius: float,
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    track_ratio: float,
    cds_ratio: float,
    offset: float,
    track_type: str,
    strandedness: bool,
    shaft_width_ratio: float,
    track_id: int = 0,
) -> list[str]:
    """Generate a multipart narrow arrow body using legacy factor-based layout."""
    return generate_circular_narrow_arrow_shaft_path_with_radii(
        coord_dict,
        total_length,
        *_factor_radii(radius, coord_dict, total_length, track_ratio, cds_ratio, offset, track_type, strandedness, track_id),
        shaft_width_ratio,
    )


def generate_circular_rectangle_path(
    radius: float,
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    track_ratio: float,
    cds_ratio,
    offset,
    track_type: str,
    strandedness: bool,
    track_id: int = 0,
) -> list[str]:
    """A rectangular block of a feature track (factor-based layout); ``["block", path, ...]``."""
    return generate_circular_rectangle_path_with_radii(
        coord_dict,
        total_length,
        *_factor_radii(radius, coord_dict, total_length, track_ratio, cds_ratio, offset, track_type, strandedness, track_id),
    )


def generate_circular_arrowhead_path_with_radii(
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    cds_arrow_length: float,
    inner_radius_px: float,
    center_radius_px: float,
    outer_radius_px: float,
) -> list[str]:
    """Compatibility wrapper for the legacy five-vertex arrow helper."""
    return generate_circular_arrow_path_with_radii(
        coord_dict,
        total_length,
        cds_arrow_length,
        inner_radius_px,
        center_radius_px,
        outer_radius_px,
    )


def generate_circular_arrowhead_path(
    radius: float,
    coord_dict: Dict[str, Union[str, int]],
    total_length: int,
    cds_arrow_length: float,
    track_ratio: float,
    cds_ratio: float,
    offset: float,
    track_type: str,
    strandedness: bool,
    track_id: int = 0,
) -> list[str]:
    """Compatibility wrapper for the legacy five-vertex arrow helper."""
    return generate_circular_arrow_path(
        radius,
        coord_dict,
        total_length,
        cds_arrow_length,
        track_ratio,
        cds_ratio,
        offset,
        track_type,
        strandedness,
        track_id,
    )


__all__ = [
    "CircularCoordDict",
    "circular_block_edge_radii_at",
    "circular_feature_edge_radii_at",
    "circular_feature_parts",
    "circular_runs",
    "end_over_origin",
    "generate_circular_arrow_path",
    "generate_circular_arrow_path_with_radii",
    "generate_circular_arrowhead_path",
    "generate_circular_arrowhead_path_with_radii",
    "generate_circular_intron_path",
    "generate_circular_intron_path_with_radii",
    "generate_circular_narrow_arrow_path",
    "generate_circular_narrow_arrow_path_with_radii",
    "generate_circular_narrow_arrow_shaft_path",
    "generate_circular_narrow_arrow_shaft_path_with_radii",
    "generate_circular_rectangle_path",
    "generate_circular_rectangle_path_with_radii",
    "run_bounds",
]
