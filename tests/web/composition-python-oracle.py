"""Emit Python composition plans and their schema-1 Web replay payloads."""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

from svgwrite import Drawing

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from gbdraw.layout.composition import (  # noqa: E402
    CompositionItem,
    CompositionRequest,
    LegendPlacement,
    TitlePlacement,
    plan_composition,
)
from gbdraw.layout.spatial import Aabb  # noqa: E402
from gbdraw.render.composition import (  # noqa: E402
    COMPOSITION_METADATA_ATTRIBUTE,
    COMPOSITION_SCHEMA_ATTRIBUTE,
    apply_composition_plan,
)

LEGEND_REFLOW = {
    "colorRectSize": 14.0,
    "fontFile": "LiberationSans-Regular",
    "fontSize": 14.0,
    "lineHeight": 24.0,
    "textXOffset": 22.0,
    "wrapWidth": 100.0,
}


def _wire(value: float) -> float:
    value = float(value)
    return 0.0 if value == 0.0 else value


def _bounds(bounds: Aabb) -> dict[str, float]:
    return {
        "x": _wire(bounds.min_x),
        "y": _wire(bounds.min_y),
        "width": _wire(bounds.width),
        "height": _wire(bounds.height),
    }


def _case(name: str, request: CompositionRequest) -> dict[str, object]:
    plan = plan_composition(request)
    drawing = Drawing(debug=False)
    primary = drawing.g(id=f"{name}-primary")
    drawing.add(primary)
    legend = drawing.g(id=f"{name}-legend") if plan.placement_for("legend") else None
    title = drawing.g(id=f"{name}-title") if plan.placement_for("title") else None
    if legend is not None:
        drawing.add(legend)
    if title is not None:
        drawing.add(title)
    apply_composition_plan(
        drawing,
        plan,
        primary_targets=(primary,),
        legend_target=legend,
        legend_side=request.legend_placement,
        legend_reflow_metrics=LEGEND_REFLOW if legend is not None else None,
        title_target=title,
        title_side=request.title_placement,
    )
    metadata = json.loads(drawing.attribs[COMPOSITION_METADATA_ATTRIBUTE])
    placements = {
        placement.role: {
            "automaticTranslation": [_wire(placement.dx), _wire(placement.dy)],
            "finalBounds": _bounds(placement.final_bounds),
        }
        for placement in plan.placements
    }
    return {
        "name": name,
        "schema": drawing.attribs[COMPOSITION_SCHEMA_ATTRIBUTE],
        "metadata": metadata,
        "expected": {
            "width": _wire(plan.width),
            "height": _wire(plan.height),
            "placements": placements,
            "overlayObstacles": [_bounds(bounds) for bounds in plan.overlay_obstacles],
            "overlayPolicy": metadata["overlayPolicy"],
            "spacing": metadata["spacing"],
        },
    }


OBSTACLE_EDGE_CASES = 40
_CORNERS = (
    LegendPlacement.UPPER_LEFT,
    LegendPlacement.UPPER_RIGHT,
    LegendPlacement.LOWER_LEFT,
    LegendPlacement.LOWER_RIGHT,
)


def _obstacle_inside(rng: random.Random, min_x: float, min_y: float, max_x: float, max_y: float) -> Aabb:
    """An obstacle inside the primary, as the Circular assembler's obstacles are (a planner request requires it)."""
    x, y = rng.uniform(min_x, max_x - 5.0), rng.uniform(min_y, max_y - 5.0)
    return Aabb(x, y, min(x + rng.uniform(5.0, 200.0), max_x), min(y + rng.uniform(5.0, 200.0), max_y))


def _obstacle_edge_requests() -> list[CompositionRequest]:
    """Seeded corner Legends among obstacles whose edges are not integers (OV-4186).

    The automatic translation moves such an edge by a non-integer, so a replay
    that rebuilds a max edge from the final x and width can land one ulp away
    from the planner's, and a placement that starts at that edge moves with it.
    """

    rng = random.Random(4186)
    requests = []
    for _ in range(OBSTACLE_EDGE_CASES):
        min_x, min_y = rng.uniform(-50.0, 50.0), rng.uniform(-50.0, 50.0)
        max_x, max_y = min_x + rng.uniform(100.0, 600.0), min_y + rng.uniform(100.0, 600.0)
        obstacles = []
        for _ in range(rng.randint(1, 6)):
            obstacles.append(_obstacle_inside(rng, min_x, min_y, max_x, max_y))
        requests.append(
            CompositionRequest(
                primary=CompositionItem("primary", Aabb(min_x, min_y, max_x, max_y)),
                legend=CompositionItem("legend", Aabb(0.0, 0.0, rng.uniform(20.0, 150.0), rng.uniform(20.0, 150.0))),
                legend_placement=rng.choice(_CORNERS),
                overlay_obstacles=tuple(obstacles),
            )
        )
    return requests


LOCAL_EDGE_CASES = 40
_TITLE_SIDES = (TitlePlacement.TOP, TitlePlacement.BOTTOM, TitlePlacement.NONE)


def _local_edge_requests() -> list[CompositionRequest]:
    """Seeded Legends and titles whose own boxes start at non-integer edges (OV-4291).

    Rebuilt as the final bounds less the translation, x plus width, such a
    box's max edge can land one ulp away from the planner's, and the Legend or
    title placed after it moves with it.
    """

    rng = random.Random(4291)
    sides = tuple(side for side in LegendPlacement if side is not LegendPlacement.NONE)
    requests = []
    for _ in range(LOCAL_EDGE_CASES):
        min_x, min_y = rng.uniform(-50.0, 50.0), rng.uniform(-50.0, 50.0)
        max_x, max_y = min_x + rng.uniform(100.0, 600.0), min_y + rng.uniform(100.0, 600.0)
        legend_x, legend_y = rng.uniform(-9.0, 3.0), rng.uniform(-9.0, 3.0)
        title_x, title_y = rng.uniform(-200.0, 0.0), rng.uniform(-30.0, 0.0)
        obstacles = []
        for _ in range(rng.randint(0, 4)):
            obstacles.append(_obstacle_inside(rng, min_x, min_y, max_x, max_y))
        title_side = rng.choice(_TITLE_SIDES)
        requests.append(
            CompositionRequest(
                primary=CompositionItem("primary", Aabb(min_x, min_y, max_x, max_y)),
                legend=CompositionItem(
                    "legend",
                    Aabb(legend_x, legend_y, legend_x + rng.uniform(20.0, 150.0), legend_y + rng.uniform(20.0, 150.0)),
                ),
                title=(
                    CompositionItem(
                        "title", Aabb(title_x, title_y, title_x + rng.uniform(40.0, 400.0), title_y + rng.uniform(8.0, 30.0))
                    )
                    if title_side is not TitlePlacement.NONE
                    else None
                ),
                legend_placement=rng.choice(sides),
                title_placement=title_side,
                overlay_obstacles=tuple(obstacles),
            )
        )
    return requests


def main() -> None:
    primary = CompositionItem("primary", Aabb(10.0, 20.0, 110.0, 100.0))
    legend = CompositionItem("legend", Aabb(-2.0, -5.0, 28.0, 15.0))
    title = CompositionItem("title", Aabb(-5.0, -10.0, 55.0, 10.0))
    fractional_primary = Aabb(46.472264471960884, 24.396888244509327, 934.5771729675101, 395.2363551974866)
    cases = [
        _case(
            "dock",
            CompositionRequest(
                primary=primary,
                legend=legend,
                legend_placement=LegendPlacement.RIGHT,
            ),
        ),
        _case(
            "overlay",
            CompositionRequest(
                primary=CompositionItem("primary", Aabb(0.0, 0.0, 100.0, 100.0)),
                legend=CompositionItem("legend", Aabb(0.0, 0.0, 20.0, 20.0)),
                legend_placement=LegendPlacement.UPPER_LEFT,
                overlay_obstacles=(
                    Aabb(70.0, 70.0, 90.0, 90.0),
                    Aabb(0.0, 0.0, 30.0, 30.0),
                ),
            ),
        ),
        _case(
            "title_stack",
            CompositionRequest(
                primary=primary,
                legend=legend,
                title=title,
                legend_placement=LegendPlacement.TOP,
                title_placement=TitlePlacement.TOP,
            ),
        ),
        _case("no_legend", CompositionRequest(primary=primary)),
        _case(
            "canvas_growth",
            CompositionRequest(
                primary=CompositionItem("primary", Aabb(0.0, 0.0, 40.0, 40.0)),
                legend=CompositionItem("legend", Aabb(0.0, 0.0, 20.0, 20.0)),
                legend_placement=LegendPlacement.UPPER_LEFT,
                overlay_obstacles=(Aabb(0.0, 0.0, 40.0, 40.0),),
            ),
        ),
        _case(
            # The corner Legend leaves the primary only as far as the obstacles in its row need (OV-3905).
            "canvas_growth_partial",
            CompositionRequest(
                primary=CompositionItem("primary", Aabb(0.0, 0.0, 200.0, 120.0)),
                legend=CompositionItem("legend", Aabb(0.0, 0.0, 50.0, 30.0)),
                legend_placement=LegendPlacement.UPPER_RIGHT,
                overlay_obstacles=(Aabb(40.0, 25.0, 160.0, 95.0), Aabb(150.0, 0.0, 170.0, 10.0)),
            ),
        ),
        _case(
            # The record box, the only obstacle, has edges that are not integers: the Legend's far edge just past it
            # rounds one ulp into the clearance, and the Legend steps out of it (OV-4183).
            "canvas_growth_fractional_edge",
            CompositionRequest(
                primary=CompositionItem("primary", fractional_primary),
                legend=CompositionItem("legend", Aabb(0.0, -10.0, 237.9309648624661, 185.4851617043708)),
                legend_placement=LegendPlacement.UPPER_LEFT,
                overlay_obstacles=(fractional_primary,),
            ),
        ),
        _case(
            # 348.122 - 8 - 54.071 puts the Legend's right edge one ulp into the obstacle's clearance; it slides to
            # the spot just clear of it, not on to the middle of the primary (OV-4445).
            "shifted_rounding_edge",
            CompositionRequest(
                primary=CompositionItem("primary", Aabb(0.0, 0.0, 400.0, 300.0)),
                legend=CompositionItem("legend", Aabb(0.0, 0.0, 54.071, 40.0)),
                legend_placement=LegendPlacement.UPPER_RIGHT,
                overlay_obstacles=(Aabb(370.0, 0.0, 390.0, 20.0), Aabb(348.122, 10.0, 360.0, 30.0)),
            ),
        ),
        _case(
            # The corner Legend moves sideways at its corner's height, never onto the title's side (PD-OI-2224).
            "canvas_growth_title",
            CompositionRequest(
                primary=CompositionItem("primary", Aabb(0.0, 0.0, 40.0, 60.0)),
                legend=CompositionItem("legend", Aabb(0.0, 0.0, 20.0, 20.0)),
                title=CompositionItem("title", Aabb(0.0, 0.0, 60.0, 10.0)),
                legend_placement=LegendPlacement.UPPER_LEFT,
                title_placement=TitlePlacement.TOP,
                overlay_obstacles=(Aabb(0.0, 0.0, 40.0, 60.0),),
            ),
        ),
        _case(
            # A Legend taller than the primary with its corner clear goes beside the primary, never at its corner
            # (OV-4584).
            "canvas_growth_oversize",
            CompositionRequest(
                primary=CompositionItem("primary", Aabb(0.0, 0.0, 100.0, 100.0)),
                legend=CompositionItem("legend", Aabb(0.0, 0.0, 20.0, 150.0)),
                legend_placement=LegendPlacement.UPPER_LEFT,
                overlay_obstacles=(Aabb(40.0, 0.0, 100.0, 100.0),),
            ),
        ),
        _case(
            # A figure drawn to a requested size: the metadata carries the requested sides, and the replan keeps the
            # canvas at them with the content centred (issue #1427).
            "requested_canvas",
            CompositionRequest(
                primary=primary,
                legend=legend,
                legend_placement=LegendPlacement.RIGHT,
                requested_width_px=400.0,
                requested_height_px=300.0,
            ),
        ),
    ]
    # A Legend shifted off obstacle 3 starts at that obstacle's max x (OV-4186). It pins the recorded obstacle box
    # at a shifted placement; with Python and JavaScript both from dev it happens to replay exactly, and the seeded
    # obstacle_edges_* cases below are the ones that fail there. Obstacles lie inside the primary.
    shifted = CompositionRequest(
        primary=CompositionItem("primary", Aabb(-3.2314574458047645, 49.561465087301684, 377.6112307867917, 366.0705608465016)),
        legend=CompositionItem("legend", Aabb(0.0, 0.0, 121.87060555624524, 69.89232739158498)),
        legend_placement=LegendPlacement.UPPER_LEFT,
        overlay_obstacles=(
            Aabb(145.5515015833451, 129.83412170306187, 160.26840890742955, 146.86778151508406),
            Aabb(196.0665435399514, 202.44347648463955, 231.719853210834, 235.73255003733732),
            Aabb(4.6276424204137925, 164.5696613976325, 90.22594752017395, 316.5996524768176),
            Aabb(-3.2314574458047645, 114.49023913161662, 111.19129827530921, 261.7688725146745),
        ),
    )
    # A Legend and a title whose own boxes start at non-integer edges (OV-4291): on dev the replay rebuilds the
    # title's max edge from its final bounds less the translation and places the title one ulp away.
    shifted_legend = CompositionRequest(
        primary=CompositionItem("primary", Aabb(-37.14620425915485, 21.68530906587224, 503.2471478398463, 349.3404296542711)),
        legend=CompositionItem("legend", Aabb(-6.307203418729335, -2.4096117420364717, 99.50146402633413, 103.2883140285408)),
        title=CompositionItem("title", Aabb(-153.0418342287046, -21.33140453215237, 141.5807006427089, -1.2716224458034582)),
        legend_placement=LegendPlacement.UPPER_RIGHT,
        title_placement=TitlePlacement.TOP,
    )
    cases.extend(
        _case(name, request)
        for name, request in (
            ("shifted_obstacle_edge", shifted),
            *((f"obstacle_edges_{index}", request) for index, request in enumerate(_obstacle_edge_requests())),
            ("shifted_legend_edge", shifted_legend),
            *((f"local_edges_{index}", request) for index, request in enumerate(_local_edge_requests())),
        )
    )
    print(json.dumps(cases, allow_nan=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
