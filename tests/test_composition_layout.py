from __future__ import annotations

from dataclasses import FrozenInstanceError

import pytest

from gbdraw.layout.composition import (
    DEFAULT_COMPOSITION_SPACING,
    CompositionItem,
    CompositionRequest,
    CompositionSpacing,
    LegendPlacement,
    OverlayResolution,
    TitlePlacement,
    plan_composition,
)
from gbdraw.layout.spatial import Aabb, union_aabbs


PRIMARY_BOUNDS = Aabb(10.0, 20.0, 110.0, 100.0)
LEGEND_BOUNDS = Aabb(-2.0, -5.0, 28.0, 15.0)
TITLE_BOUNDS = Aabb(-5.0, -10.0, 55.0, 10.0)


def _item(role: str, bounds: Aabb) -> CompositionItem:
    return CompositionItem(role=role, local_bounds=bounds)


def _request(**changes: object) -> CompositionRequest:
    values: dict[str, object] = {
        "primary": _item("primary", PRIMARY_BOUNDS),
    }
    values.update(changes)
    return CompositionRequest(**values)  # type: ignore[arg-type]


def _bounds(plan, role: str) -> Aabb:
    placement = plan.placement_for(role)
    assert placement is not None
    return placement.final_bounds


def _painted_union(plan) -> Aabb:
    result = union_aabbs(placement.final_bounds for placement in plan.placements)
    assert result is not None
    return result


def test_aabb_pure_operations_and_empty_union() -> None:
    normalized = Aabb(8, 7, 2, 3)
    assert normalized == Aabb(2, 3, 8, 7)
    assert normalized.width == 6.0
    assert normalized.height == 4.0
    assert normalized.translated(-4, 5) == Aabb(-2, 8, 4, 12)
    assert normalized.expanded(2) == Aabb(0, 1, 10, 9)
    assert normalized.expanded(2, 3) == Aabb(0, 0, 10, 10)
    assert union_aabbs([]) is None
    assert union_aabbs(box for box in (normalized, Aabb(-1, 4, 4, 12))) == Aabb(
        -1,
        3,
        8,
        12,
    )


def test_aabb_intersection_allows_edge_contact_and_exact_clearance() -> None:
    left = Aabb(0, 0, 10, 10)
    touching = Aabb(10, 0, 20, 10)
    eight_away = Aabb(18, 0, 28, 10)
    assert not left.intersects(touching)
    assert not left.intersects(eight_away, clearance=8)
    assert left.intersects(eight_away, clearance=8.001)


@pytest.mark.parametrize(
    ("operation", "match"),
    [
        (lambda: Aabb(0, 0, 1, 1).translated(float("nan"), 0), "translation"),
        (lambda: Aabb(0, 0, 1, 1).expanded(-1), "non-negative"),
        (
            lambda: Aabb(0, 0, 1, 1).intersects(Aabb(2, 2, 3, 3), clearance=-1),
            "non-negative",
        ),
        (lambda: union_aabbs([Aabb(0, 0, 1, 1), object()]), "Aabb"),
    ],
)
def test_aabb_operations_validate_inputs(operation, match: str) -> None:
    with pytest.raises((TypeError, ValueError), match=match):
        operation()


def test_shared_spacing_defaults_are_frozen() -> None:
    assert DEFAULT_COMPOSITION_SPACING == CompositionSpacing(
        edge_padding_px=16,
        dock_gap_px=24,
        title_gap_px=20,
        stack_gap_px=20,
        overlay_clearance_px=8,
    )
    with pytest.raises(FrozenInstanceError):
        DEFAULT_COMPOSITION_SPACING.edge_padding_px = 99  # type: ignore[misc]


@pytest.mark.parametrize(
    ("placement", "expected_primary", "expected_legend", "expected_canvas"),
    [
        (
            LegendPlacement.RIGHT,
            Aabb(16, 16, 116, 96),
            Aabb(140, 46, 170, 66),
            Aabb(0, 0, 186, 112),
        ),
        (
            LegendPlacement.LEFT,
            Aabb(70, 16, 170, 96),
            Aabb(16, 46, 46, 66),
            Aabb(0, 0, 186, 112),
        ),
        (
            LegendPlacement.TOP,
            Aabb(16, 60, 116, 140),
            Aabb(51, 16, 81, 36),
            Aabb(0, 0, 132, 156),
        ),
        (
            LegendPlacement.BOTTOM,
            Aabb(16, 16, 116, 96),
            Aabb(51, 120, 81, 140),
            Aabb(0, 0, 132, 156),
        ),
    ],
)
def test_exact_dock_gap_and_outer_padding(
    placement: LegendPlacement,
    expected_primary: Aabb,
    expected_legend: Aabb,
    expected_canvas: Aabb,
) -> None:
    plan = plan_composition(
        _request(
            legend=_item("legend", LEGEND_BOUNDS),
            legend_placement=placement,
        )
    )
    assert plan.primary_bounds == expected_primary
    assert _bounds(plan, "legend") == expected_legend
    assert plan.canvas_bounds == expected_canvas
    assert plan.view_box == (0.0, 0.0, expected_canvas.width, expected_canvas.height)

    primary = plan.primary_bounds
    legend = _bounds(plan, "legend")
    if placement is LegendPlacement.RIGHT:
        assert legend.min_x - primary.max_x == 24.0
        assert (legend.min_y + legend.max_y) == (primary.min_y + primary.max_y)
    elif placement is LegendPlacement.LEFT:
        assert primary.min_x - legend.max_x == 24.0
        assert (legend.min_y + legend.max_y) == (primary.min_y + primary.max_y)
    elif placement is LegendPlacement.TOP:
        assert primary.min_y - legend.max_y == 24.0
        assert (legend.min_x + legend.max_x) == (primary.min_x + primary.max_x)
    else:
        assert legend.min_y - primary.max_y == 24.0
        assert (legend.min_x + legend.max_x) == (primary.min_x + primary.max_x)

    painted = _painted_union(plan)
    assert painted.min_x == 16.0
    assert painted.min_y == 16.0
    assert plan.width - painted.max_x == 16.0
    assert plan.height - painted.max_y == 16.0


@pytest.mark.parametrize(
    ("placement", "expected_primary", "expected_title", "expected_canvas"),
    [
        (
            TitlePlacement.TOP,
            Aabb(16, 56, 116, 136),
            Aabb(36, 16, 96, 36),
            Aabb(0, 0, 132, 152),
        ),
        (
            TitlePlacement.BOTTOM,
            Aabb(16, 16, 116, 96),
            Aabb(36, 116, 96, 136),
            Aabb(0, 0, 132, 152),
        ),
        (
            TitlePlacement.CENTER,
            Aabb(16, 16, 116, 96),
            Aabb(36, 46, 96, 66),
            Aabb(0, 0, 132, 112),
        ),
    ],
)
def test_title_is_centered_on_primary_content(
    placement: TitlePlacement,
    expected_primary: Aabb,
    expected_title: Aabb,
    expected_canvas: Aabb,
) -> None:
    plan = plan_composition(
        _request(
            title=_item("title", TITLE_BOUNDS),
            title_placement=placement,
        )
    )
    assert plan.primary_bounds == expected_primary
    assert _bounds(plan, "title") == expected_title
    assert plan.canvas_bounds == expected_canvas
    assert (
        _bounds(plan, "title").min_x + _bounds(plan, "title").max_x
        == plan.primary_bounds.min_x + plan.primary_bounds.max_x
    )


@pytest.mark.parametrize(
    ("legend_placement", "title_placement", "expected_primary", "expected_legend", "expected_title"),
    [
        (
            LegendPlacement.TOP,
            TitlePlacement.TOP,
            Aabb(16, 100, 116, 180),
            Aabb(51, 56, 81, 76),
            Aabb(36, 16, 96, 36),
        ),
        (
            LegendPlacement.BOTTOM,
            TitlePlacement.BOTTOM,
            Aabb(16, 16, 116, 96),
            Aabb(51, 120, 81, 140),
            Aabb(36, 160, 96, 180),
        ),
    ],
)
def test_same_side_title_is_outer_of_legend(
    legend_placement: LegendPlacement,
    title_placement: TitlePlacement,
    expected_primary: Aabb,
    expected_legend: Aabb,
    expected_title: Aabb,
) -> None:
    plan = plan_composition(
        _request(
            legend=_item("legend", LEGEND_BOUNDS),
            legend_placement=legend_placement,
            title=_item("title", TITLE_BOUNDS),
            title_placement=title_placement,
        )
    )
    assert plan.canvas_bounds == Aabb(0, 0, 132, 196)
    assert plan.primary_bounds == expected_primary
    assert _bounds(plan, "legend") == expected_legend
    assert _bounds(plan, "title") == expected_title
    if title_placement is TitlePlacement.TOP:
        assert expected_primary.min_y - expected_legend.max_y == 24.0
        assert expected_legend.min_y - expected_title.max_y == 20.0
    else:
        assert expected_legend.min_y - expected_primary.max_y == 24.0
        assert expected_title.min_y - expected_legend.max_y == 20.0


def test_long_top_title_moves_outward_from_tall_side_legend() -> None:
    plan = plan_composition(
        _request(
            legend=_item("legend", Aabb(0, 0, 30, 200)),
            legend_placement=LegendPlacement.RIGHT,
            title=_item("title", Aabb(0, 0, 200, 20)),
            title_placement=TitlePlacement.TOP,
        )
    )
    primary = plan.primary_bounds
    legend = _bounds(plan, "legend")
    title = _bounds(plan, "title")
    assert legend.min_x - primary.max_x == 24.0
    assert legend.min_y + legend.max_y == primary.min_y + primary.max_y
    assert legend.min_y - title.max_y == 20.0
    assert not title.intersects(legend)


@pytest.mark.parametrize(
    ("legend_bounds", "placement", "expected_canvas", "expected_primary", "expected_legend"),
    [
        (
            Aabb(0, 0, 30, 200),
            LegendPlacement.RIGHT,
            Aabb(0, 0, 186, 232),
            Aabb(16, 76, 116, 156),
            Aabb(140, 16, 170, 216),
        ),
        (
            Aabb(0, 0, 200, 20),
            LegendPlacement.TOP,
            Aabb(0, 0, 232, 156),
            Aabb(66, 60, 166, 140),
            Aabb(16, 16, 216, 36),
        ),
    ],
)
def test_tall_and_wide_decorations_drive_the_union(
    legend_bounds: Aabb,
    placement: LegendPlacement,
    expected_canvas: Aabb,
    expected_primary: Aabb,
    expected_legend: Aabb,
) -> None:
    plan = plan_composition(
        _request(
            legend=_item("legend", legend_bounds),
            legend_placement=placement,
        )
    )
    assert plan.canvas_bounds == expected_canvas
    assert plan.primary_bounds == expected_primary
    assert _bounds(plan, "legend") == expected_legend


def test_docked_placements_are_mirror_symmetric() -> None:
    legend = _item("legend", LEGEND_BOUNDS)
    left = plan_composition(_request(legend=legend, legend_placement="left"))
    right = plan_composition(_request(legend=legend, legend_placement="right"))
    assert left.canvas_bounds == right.canvas_bounds
    for role in ("primary", "legend"):
        left_bounds = _bounds(left, role)
        right_bounds = _bounds(right, role)
        assert left_bounds.min_x == right.width - right_bounds.max_x
        assert left_bounds.max_x == right.width - right_bounds.min_x
        assert (left_bounds.min_y, left_bounds.max_y) == (
            right_bounds.min_y,
            right_bounds.max_y,
        )

    top = plan_composition(_request(legend=legend, legend_placement="top"))
    bottom = plan_composition(_request(legend=legend, legend_placement="bottom"))
    assert top.canvas_bounds == bottom.canvas_bounds
    for role in ("primary", "legend"):
        top_bounds = _bounds(top, role)
        bottom_bounds = _bounds(bottom, role)
        assert top_bounds.min_y == bottom.height - bottom_bounds.max_y
        assert top_bounds.max_y == bottom.height - bottom_bounds.min_y
        assert (top_bounds.min_x, top_bounds.max_x) == (
            bottom_bounds.min_x,
            bottom_bounds.max_x,
        )


def test_negative_primary_and_decoration_coordinates_do_not_change_layout() -> None:
    positive = plan_composition(
        _request(
            legend=_item("legend", LEGEND_BOUNDS),
            legend_placement=LegendPlacement.RIGHT,
        )
    )
    negative = plan_composition(
        CompositionRequest(
            primary=_item("primary", Aabb(-40, -10, 60, 70)),
            legend=_item("legend", LEGEND_BOUNDS),
            legend_placement=LegendPlacement.RIGHT,
        )
    )
    assert negative.canvas_bounds == positive.canvas_bounds
    assert negative.primary_bounds == positive.primary_bounds
    assert _bounds(negative, "legend") == _bounds(positive, "legend")


@pytest.mark.parametrize(
    "changes",
    [
        {"legend": None, "legend_placement": LegendPlacement.RIGHT},
        {
            "legend": _item("legend", Aabb(0, 0, 0, 20)),
            "legend_placement": LegendPlacement.RIGHT,
        },
        {
            "legend": _item("legend", LEGEND_BOUNDS),
            "legend_placement": LegendPlacement.NONE,
        },
        {
            "title": _item("title", Aabb(0, 0, 20, 0)),
            "title_placement": TitlePlacement.TOP,
        },
        {
            "title": _item("title", TITLE_BOUNDS),
            "title_placement": TitlePlacement.NONE,
        },
    ],
)
def test_empty_or_absent_decorations_reserve_no_space(changes: dict[str, object]) -> None:
    primary_only = plan_composition(_request())
    plan = plan_composition(_request(**changes))
    assert plan == primary_only
    assert plan.canvas_bounds == Aabb(0, 0, 132, 112)
    assert plan.primary_bounds == Aabb(16, 16, 116, 96)


@pytest.mark.parametrize(
    ("placement", "expected"),
    [
        (LegendPlacement.UPPER_LEFT, Aabb(16, 16, 36, 26)),
        (LegendPlacement.UPPER_RIGHT, Aabb(96, 16, 116, 26)),
        (LegendPlacement.LOWER_LEFT, Aabb(16, 106, 36, 116)),
        (LegendPlacement.LOWER_RIGHT, Aabb(96, 106, 116, 116)),
    ],
)
def test_overlay_legends_anchor_to_requested_primary_corner(
    placement: LegendPlacement,
    expected: Aabb,
) -> None:
    plan = plan_composition(
        CompositionRequest(
            primary=_item("primary", Aabb(0, 0, 100, 100)),
            legend=_item("legend", Aabb(-3, -2, 17, 8)),
            legend_placement=placement,
        )
    )
    assert plan.canvas_bounds == Aabb(0, 0, 132, 132)
    assert _bounds(plan, "legend") == expected
    assert plan.overlay_conflict_indices == ()
    assert plan.overlay_resolution is OverlayResolution.ANCHORED


def test_overlay_reports_initial_conflicts_then_moves_within_quadrant() -> None:
    obstacles = (
        Aabb(70, 70, 90, 90),
        Aabb(0, 0, 30, 30),
    )
    plan = plan_composition(
        CompositionRequest(
            primary=_item("primary", Aabb(0, 0, 100, 100)),
            legend=_item("legend", Aabb(0, 0, 20, 20)),
            legend_placement=LegendPlacement.UPPER_LEFT,
            overlay_obstacles=obstacles,
        )
    )
    legend = _bounds(plan, "legend")
    assert plan.overlay_conflict_indices == (1,)
    assert plan.overlay_resolution is OverlayResolution.SHIFTED
    assert legend == Aabb(16, 54, 36, 74)
    assert 0.5 * (legend.min_x + legend.max_x) <= 0.5 * (
        plan.primary_bounds.min_x + plan.primary_bounds.max_x
    )
    assert 0.5 * (legend.min_y + legend.max_y) <= 0.5 * (
        plan.primary_bounds.min_y + plan.primary_bounds.max_y
    )
    translated_obstacles = tuple(obstacle.translated(16, 16) for obstacle in obstacles)
    assert plan.overlay_obstacles == translated_obstacles
    assert all(
        not legend.intersects(obstacle, clearance=8)
        for obstacle in translated_obstacles
    )


def test_overlay_canvas_growth_fallback_is_exact_and_deterministic() -> None:
    request = CompositionRequest(
        primary=_item("primary", Aabb(0, 0, 40, 40)),
        legend=_item("legend", Aabb(0, 0, 20, 20)),
        legend_placement=LegendPlacement.UPPER_LEFT,
        overlay_obstacles=(Aabb(0, 0, 40, 40),),
    )
    first = plan_composition(request)
    second = plan_composition(request)
    assert first == second
    assert first.overlay_conflict_indices == (0,)
    assert first.overlay_resolution is OverlayResolution.CANVAS_GROWTH
    assert first.canvas_bounds == Aabb(0, 0, 100, 72)
    assert _bounds(first, "legend") == Aabb(16, 16, 36, 36)
    assert first.primary_bounds == Aabb(44, 16, 84, 56)
    assert first.primary_bounds.min_x - _bounds(first, "legend").max_x == 8.0


# A record box that leaves a 40 px strip left and right of it and a 25 px strip
# above and below it: a 50 x 30 Legend fits in no corner.
_TIGHT_PRIMARY = Aabb(0, 0, 200, 120)
_TIGHT_RECORD = Aabb(40, 25, 160, 95)


@pytest.mark.parametrize(
    ("placement", "expected_legend"),
    [
        (LegendPlacement.UPPER_LEFT, Aabb(16, 16, 66, 46)),
        (LegendPlacement.UPPER_RIGHT, Aabb(184, 16, 234, 46)),
        (LegendPlacement.LOWER_LEFT, Aabb(16, 106, 66, 136)),
        (LegendPlacement.LOWER_RIGHT, Aabb(184, 106, 234, 136)),
    ],
)
def test_corner_legend_grows_the_canvas_only_by_what_it_needs(
    placement: LegendPlacement,
    expected_legend: Aabb,
) -> None:
    """OV-3905: the Legend leaves the primary only as far as the record box needs, 8 px from it."""
    plan = plan_composition(
        CompositionRequest(
            primary=_item("primary", _TIGHT_PRIMARY),
            legend=_item("legend", Aabb(0, 0, 50, 30)),
            legend_placement=placement,
            overlay_obstacles=(_TIGHT_RECORD,),
        )
    )
    legend = _bounds(plan, "legend")
    record = plan.overlay_obstacles[0]
    assert plan.overlay_resolution is OverlayResolution.CANVAS_GROWTH
    # 18 px wider than the primary and its edge padding: the Legend's 50 px less the 40 px strip, plus 8 px.
    assert plan.canvas_bounds == Aabb(0, 0, 250, 152)
    assert legend == expected_legend
    assert min(abs(legend.max_x - record.min_x), abs(record.max_x - legend.min_x)) == 8.0
    assert not legend.intersects(record, clearance=8)


def test_corner_legend_grows_along_the_side_that_adds_less_area() -> None:
    """Upward costs 13 px of a 60 px-wide primary, sideways 58 px of a 220 px-tall one."""
    plan = plan_composition(
        CompositionRequest(
            primary=_item("primary", Aabb(0, 0, 60, 220)),
            legend=_item("legend", Aabb(0, 0, 50, 30)),
            legend_placement=LegendPlacement.UPPER_LEFT,
            overlay_obstacles=(Aabb(0, 25, 60, 195),),
        )
    )
    assert plan.overlay_resolution is OverlayResolution.CANVAS_GROWTH
    assert plan.canvas_bounds == Aabb(0, 0, 92, 265)
    assert _bounds(plan, "legend") == Aabb(16, 16, 66, 46)


def test_corner_legend_clears_obstacles_outside_the_primary() -> None:
    """Every placement keeps the clearance from every obstacle, also one past the primary's edge."""
    from gbdraw.layout.composition import _place_overlay_legend

    for primary, legend, obstacles, spacing in _overlay_fuzz_cases():
        for placement in _OVERLAY_PLACEMENTS:
            working, _conflicts, _resolution = _place_overlay_legend(
                primary.local_bounds, legend, placement, obstacles, spacing
            )
            assert not any(
                working.bounds.intersects(obstacle, clearance=spacing.overlay_clearance_px)
                for obstacle in obstacles
            ), (placement, primary.local_bounds, legend.local_bounds)


# A primary whose edges are not integers, with the record box as its only
# obstacle (a figure without labels). Just past its left and top edges, the
# Legend's far edge rounds one ulp into the clearance (OV-4183).
_FRACTIONAL_PRIMARY = Aabb(42.87394635142861, 42.19558856726552, 882.3421049806221, 881.6637471964591)


def test_corner_legend_just_past_a_fractional_primary_edge_is_placed() -> None:
    """OV-4183: the Legend goes 8 px left of the primary, top-aligned, as the base put it."""
    plan = plan_composition(
        CompositionRequest(
            primary=_item("primary", _FRACTIONAL_PRIMARY),
            legend=_item("legend", Aabb(0.0, -10.0, 291.0790767122064, 318.00895314042697)),
            legend_placement=LegendPlacement.UPPER_LEFT,
            overlay_obstacles=(_FRACTIONAL_PRIMARY,),
        )
    )
    legend = _bounds(plan, "legend")
    primary = _bounds(plan, "primary")
    assert plan.overlay_resolution is OverlayResolution.CANVAS_GROWTH
    assert plan.canvas_bounds == Aabb(0.0, 0.0, 1170.5472353414, 871.4681586291936)
    assert legend == Aabb(16.0, 16.0, 307.0790767122064, 344.00895314042697)
    # The record box's edge less the clearance rounds past the Legend's edge
    # by one ulp; the Legend steps out of it.
    assert 8.0 <= primary.min_x - legend.max_x <= 8.0 + 1e-9
    assert not legend.intersects(plan.overlay_obstacles[0], clearance=8.0)


def _base_column_placement(
    primary: Aabb,
    legend: Aabb,
    placement: LegendPlacement,
    clearance: float,
) -> Aabb:
    """Where the base put a corner Legend that fits nowhere inside the primary:
    beside it or above or below it, aligned with its corner, whichever adds
    less area, then less extent, then sideways first."""
    left = placement in {LegendPlacement.UPPER_LEFT, LegendPlacement.LOWER_LEFT}
    upper = placement in {LegendPlacement.UPPER_LEFT, LegendPlacement.UPPER_RIGHT}
    aligned_x = primary.min_x if left else primary.max_x - legend.width
    aligned_y = primary.min_y if upper else primary.max_y - legend.height
    beside_x = primary.min_x - clearance - legend.width if left else primary.max_x + clearance
    beyond_y = primary.min_y - clearance - legend.height if upper else primary.max_y + clearance

    def growth(min_x: float, min_y: float) -> tuple[Aabb, float, float]:
        bounds = legend.translated(min_x - legend.min_x, min_y - legend.min_y)
        union = union_aabbs((primary, bounds))
        assert union is not None
        added_area = (union.width * union.height) - (primary.width * primary.height)
        added_extent = (union.width - primary.width) + (union.height - primary.height)
        return bounds, added_area, added_extent

    beside = growth(beside_x, aligned_y)
    beyond = growth(aligned_x, beyond_y)
    return beside[0] if beside[1:] <= beyond[1:] else beyond[0]


def test_corner_legend_without_labels_takes_the_base_column() -> None:
    """OV-4183: with the record box as the only obstacle, every Legend is placed,
    clear of it, where the base put it; when the base's column rounded into the
    clearance, a few ulps outward of it (within 1e-9 px)."""
    import random

    from gbdraw.layout.composition import _place_overlay_legend

    rnd = random.Random(4183)
    exact = 0
    for _trial in range(1500):
        min_x = rnd.uniform(-60.0, 60.0)
        min_y = rnd.uniform(-60.0, 60.0)
        primary = Aabb(min_x, min_y, min_x + rnd.uniform(80.0, 1200.0), min_y + rnd.uniform(80.0, 1200.0))
        local_x = rnd.uniform(-20.0, 20.0)
        local_y = rnd.uniform(-20.0, 20.0)
        legend = Aabb(
            local_x,
            local_y,
            local_x + rnd.uniform(10.0, 1.3 * primary.width),
            local_y + rnd.uniform(10.0, 1.3 * primary.height),
        )
        spacing = CompositionSpacing(overlay_clearance_px=rnd.choice((0.0, 3.5, 8.0, 12.25)))
        clearance = spacing.overlay_clearance_px
        for placement in _OVERLAY_PLACEMENTS:
            working, _conflicts, resolution = _place_overlay_legend(
                primary, _item("legend", legend), placement, (primary,), spacing
            )
            bounds = working.bounds
            base = _base_column_placement(primary, legend, placement, clearance)
            case = (placement, primary, legend, clearance)
            assert resolution is OverlayResolution.CANVAS_GROWTH, case
            assert not bounds.intersects(primary, clearance=clearance), case
            if not base.intersects(primary, clearance=clearance):
                assert bounds == base, case
                exact += 1
            else:
                assert all(
                    abs(value - base_value) <= 1e-9
                    for value, base_value in zip(
                        (bounds.min_x, bounds.min_y, bounds.max_x, bounds.max_y),
                        (base.min_x, base.min_y, base.max_x, base.max_y),
                    )
                ), case
    assert exact > 4000


@pytest.mark.parametrize(
    ("legend_placement", "title_placement"),
    [
        (LegendPlacement.UPPER_LEFT, TitlePlacement.TOP),
        (LegendPlacement.UPPER_RIGHT, TitlePlacement.TOP),
        (LegendPlacement.LOWER_LEFT, TitlePlacement.BOTTOM),
        (LegendPlacement.LOWER_RIGHT, TitlePlacement.BOTTOM),
    ],
)
def test_title_moves_outward_of_a_corner_legend_grown_onto_its_side(
    legend_placement: LegendPlacement,
    title_placement: TitlePlacement,
) -> None:
    """A title that meets the Legend's final bounds stacks outside it, whatever the Legend placement."""
    plan = plan_composition(
        CompositionRequest(
            # Taller than wide, so growing the canvas vertically adds less area.
            primary=_item("primary", Aabb(0, 0, 40, 60)),
            legend=_item("legend", Aabb(0, 0, 20, 20)),
            legend_placement=legend_placement,
            overlay_obstacles=(Aabb(0, 0, 40, 60),),
            title=_item("title", Aabb(0, 0, 60, 10)),
            title_placement=title_placement,
        )
    )
    primary = plan.primary_bounds
    legend = _bounds(plan, "legend")
    title = _bounds(plan, "title")
    assert plan.overlay_resolution is OverlayResolution.CANVAS_GROWTH
    assert not title.intersects(legend)
    if title_placement is TitlePlacement.TOP:
        assert primary.min_y - legend.max_y == 8.0
        assert legend.min_y - title.max_y == 20.0
    else:
        assert legend.min_y - primary.max_y == 8.0
        assert title.min_y - legend.max_y == 20.0
    assert title.min_x + title.max_x == primary.min_x + primary.max_x


def test_title_keeps_its_gap_from_the_primary_when_a_corner_legend_stays_inside() -> None:
    plan = plan_composition(
        _request(
            legend=_item("legend", LEGEND_BOUNDS),
            legend_placement=LegendPlacement.UPPER_LEFT,
            title=_item("title", TITLE_BOUNDS),
            title_placement=TitlePlacement.TOP,
        )
    )
    assert plan.overlay_resolution is OverlayResolution.ANCHORED
    assert plan.primary_bounds.min_y - _bounds(plan, "title").max_y == 20.0


def test_request_freezes_obstacles_and_planning_does_not_mutate_inputs() -> None:
    obstacle_list = [Aabb(0, 0, 10, 10)]
    primary = _item("primary", Aabb(-5, -7, 95, 73))
    legend = _item("legend", Aabb(-2, -1, 18, 9))
    request = CompositionRequest(
        primary=primary,
        legend=legend,
        legend_placement="upper_right",
        overlay_obstacles=obstacle_list,  # type: ignore[arg-type]
    )
    obstacle_list.append(Aabb(50, 50, 60, 60))
    before = (request.primary, request.legend, request.overlay_obstacles)
    first = plan_composition(request)
    second = plan_composition(request)
    assert first == second
    assert (request.primary, request.legend, request.overlay_obstacles) == before
    assert request.overlay_obstacles == (Aabb(0, 0, 10, 10),)
    assert isinstance(request.legend_placement, LegendPlacement)
    with pytest.raises(FrozenInstanceError):
        request.legend = None  # type: ignore[misc]


@pytest.mark.parametrize(
    "field_name",
    [
        "edge_padding_px",
        "dock_gap_px",
        "title_gap_px",
        "stack_gap_px",
        "overlay_clearance_px",
    ],
)
@pytest.mark.parametrize("invalid", [-1.0, float("nan"), float("inf")])
def test_spacing_rejects_negative_or_nonfinite_values(
    field_name: str,
    invalid: float,
) -> None:
    values = {
        "edge_padding_px": 16.0,
        "dock_gap_px": 24.0,
        "title_gap_px": 20.0,
        "stack_gap_px": 20.0,
        "overlay_clearance_px": 8.0,
    }
    values[field_name] = invalid
    with pytest.raises(ValueError, match=field_name):
        CompositionSpacing(**values)


@pytest.mark.parametrize(
    ("changes", "match"),
    [
        ({"primary": None}, "primary"),
        ({"primary": _item("primary", Aabb(0, 0, 0, 10))}, "positive"),
        ({"legend_placement": "beside"}, "unknown legend"),
        ({"title_placement": "middle"}, "unknown title"),
        ({"overlay_obstacles": (object(),)}, "Aabb"),
        ({"legend": _item("primary", LEGEND_BOUNDS)}, "unique"),
    ],
)
def test_request_validation_is_explicit(changes: dict[str, object], match: str) -> None:
    with pytest.raises((TypeError, ValueError), match=match):
        _request(**changes)


def test_unknown_placements_fail_even_when_decorations_are_absent() -> None:
    with pytest.raises(ValueError, match="unknown legend"):
        _request(legend=None, legend_placement="outside")
    with pytest.raises(ValueError, match="unknown title"):
        _request(title=None, title_placement="above")


def _overlay_fuzz_cases() -> list[tuple[CompositionItem, CompositionItem, tuple[Aabb, ...], CompositionSpacing]]:
    import random

    rnd = random.Random(20261016)
    cases = []
    for _trial in range(300):
        width = rnd.uniform(300.0, 900.0)
        height = rnd.uniform(200.0, 700.0)
        primary = Aabb(rnd.uniform(-50.0, 50.0), rnd.uniform(-50.0, 50.0), 0.0, 0.0)
        primary = Aabb(primary.min_x, primary.min_y, primary.min_x + width, primary.min_y + height)
        legend_width = rnd.uniform(30.0, 0.6 * width)
        legend_height = rnd.uniform(20.0, 0.6 * height)
        legend_min_x = rnd.uniform(-20.0, 20.0)
        legend_min_y = rnd.uniform(-20.0, 20.0)
        legend = _item(
            "legend",
            Aabb(legend_min_x, legend_min_y, legend_min_x + legend_width, legend_min_y + legend_height),
        )
        obstacles = []
        for _ in range(rnd.randint(1, 60)):
            x = rnd.uniform(primary.min_x - 50.0, primary.max_x)
            y = rnd.uniform(primary.min_y - 50.0, primary.max_y)
            obstacles.append(Aabb(x, y, x + rnd.uniform(1.0, 0.25 * width), y + rnd.uniform(1.0, 0.15 * height)))
        spacing = CompositionSpacing(overlay_clearance_px=rnd.choice((0.0, 3.5, 8.0, 12.25)))
        cases.append((_item("primary", primary), legend, tuple(obstacles), spacing))
    return cases


_OVERLAY_PLACEMENTS = (
    LegendPlacement.UPPER_LEFT,
    LegendPlacement.UPPER_RIGHT,
    LegendPlacement.LOWER_LEFT,
    LegendPlacement.LOWER_RIGHT,
)


def test_overlay_search_keeps_the_recorded_placements() -> None:
    """1,200 seeded cases, counted by resolution and hashed in two digests.

    The anchored and shifted outcomes are the base's, byte for byte: their
    digest was recorded at the base (a86dd2d74). OV-3905 changed the
    canvas-growth outcomes (the Legend leaves the primary only as far as it
    needs); their digest was recorded with OV-4183.
    """

    import hashlib

    from gbdraw.layout.composition import _place_overlay_legend

    outcomes = []
    for primary, legend, obstacles, spacing in _overlay_fuzz_cases():
        for placement in _OVERLAY_PLACEMENTS:
            working, conflicts, resolution = _place_overlay_legend(
                primary.local_bounds, legend, placement, obstacles, spacing
            )
            bounds = working.bounds
            outcomes.append(
                (
                    resolution.value,
                    working.dx.hex(),
                    working.dy.hex(),
                    tuple(value.hex() for value in (bounds.min_x, bounds.min_y, bounds.max_x, bounds.max_y)),
                    conflicts,
                )
            )
    counts = {
        resolution.value: sum(1 for outcome in outcomes if outcome[0] == resolution.value)
        for resolution in OverlayResolution
    }
    growth = OverlayResolution.CANVAS_GROWTH.value
    digests = {
        "inside the primary": hashlib.sha256(
            repr([outcome for outcome in outcomes if outcome[0] != growth]).encode()
        ).hexdigest(),
        "canvas growth": hashlib.sha256(
            repr([outcome for outcome in outcomes if outcome[0] == growth]).encode()
        ).hexdigest(),
    }
    assert counts == _RECORDED_OVERLAY_COUNTS
    assert digests == _RECORDED_OVERLAY_DIGESTS


_RECORDED_OVERLAY_COUNTS = {"anchored": 166, "shifted": 312, "canvas_growth": 722}
_RECORDED_OVERLAY_DIGESTS = {
    "inside the primary": "972d65b76ab07228de92c91ee242b8dafed1644701318432c4c60b1b9cf75099",
    "canvas growth": "f7db9a91f10fdafd8b868b264f98acf476006d5702dc73c4a3c6f4dbf63033b4",
}


def test_overlay_search_tests_each_obstacle_once_per_placement(monkeypatch: pytest.MonkeyPatch) -> None:
    import gbdraw.layout.spatial as spatial_module
    from gbdraw.layout.composition import _place_overlay_legend

    # A grid of obstacles leaves no free position, so every candidate is tried.
    primary = Aabb(0.0, 0.0, 400.0, 300.0)
    obstacles = tuple(
        Aabb(x, y, x + 6.0, y + 6.0)
        for x in range(0, 400, 20)
        for y in range(0, 300, 20)
    )
    legend = _item("legend", Aabb(0.0, 0.0, 60.0, 40.0))
    calls = 0
    real_intersects = spatial_module.Aabb.intersects

    def count_intersects(self: Aabb, other: Aabb, clearance: float = 0.0) -> bool:
        nonlocal calls
        calls += 1
        return real_intersects(self, other, clearance)

    monkeypatch.setattr(spatial_module.Aabb, "intersects", count_intersects)
    for placement in _OVERLAY_PLACEMENTS:
        calls = 0
        _working, conflicts, resolution = _place_overlay_legend(
            primary, legend, placement, obstacles, DEFAULT_COMPOSITION_SPACING
        )
        assert resolution is OverlayResolution.CANVAS_GROWTH
        assert conflicts
        assert calls <= len(obstacles)
