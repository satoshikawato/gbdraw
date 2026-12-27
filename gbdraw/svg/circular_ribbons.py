"""SVG path of a ribbon between two spans of one circle."""

from __future__ import annotations

import math

from .circular_arcs import circle_arc_to, circle_point, circle_point_rad
from .path_data import path_point


def generate_circular_ribbon_path_desc(
    *,
    first_angles: tuple[float, float],
    second_angles: tuple[float, float],
    radius_px: float,
    control_radius_px: float,
) -> str:
    """Return the closed path of a ribbon: an arc on each end at ``radius_px`` and two curves between them.

    Each pair of angles (``position_angle`` of the display ends) is in the direction its row reads. Each arc runs
    from the first to the second of its pair, so it covers the row's own bases, clockwise when the pair ascends.
    The path goes on from the end of the first arc to the start of the second: a row drawn in the same direction
    at both ends is a flat ribbon, and one drawn in opposite directions is twisted (its two curves cross).
    Both curves bend toward one control point at ``control_radius_px`` (0.0 is the centre), in the direction half
    way between the middles of the two arcs, the shorter way round.
    """

    middles = [circle_point(1.0, (start + end) / 2.0) for start, end in (first_angles, second_angles)]
    # The sum of the two middles points along their bisector.
    bisector = math.atan2(sum(y for _, y in middles), sum(x for x, _ in middles))
    control = path_point(*circle_point_rad(control_radius_px, bisector))
    first_point, second_point = (
        path_point(*circle_point(radius_px, angles[0])) for angles in (first_angles, second_angles)
    )
    first_arc, second_arc = (
        circle_arc_to(radius_px, start, end - start) for start, end in (first_angles, second_angles)
    )
    return f"M {first_point} {first_arc} Q {control} {second_point} {second_arc} Q {control} {first_point} z"


__all__ = ["generate_circular_ribbon_path_desc"]
