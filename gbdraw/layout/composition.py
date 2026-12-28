"""Pure, mode-neutral composition geometry for complete diagrams.

The planner in this module operates only on authoritative axis-aligned bounds.
It does not inspect rendered SVG, configuration files, or mode-specific feature
geometry.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from enum import Enum
from typing import TYPE_CHECKING, cast

from .spatial import Aabb, _validate_padding, union_aabbs

if TYPE_CHECKING:
    from ..core.figure_length import RequestedFigureSize
    from ..render.group_content import GroupContent


# A request's canvas padding, px per side: top, right, bottom, left (``canvas.padding``).
CanvasPaddingSides = tuple[float, float, float, float]
NO_CANVAS_PADDING_SIDES: CanvasPaddingSides = (0.0, 0.0, 0.0, 0.0)


@dataclass(frozen=True, slots=True)
class CompositionSpacing:
    """Shared spacing policy for final diagram composition.

    ``canvas_padding_px`` is a request's room outside the edge padding, per side (top, right, bottom, left): the
    padded content is the painted items, the edge padding, and the canvas padding.
    """

    edge_padding_px: float = 16.0
    dock_gap_px: float = 24.0
    title_gap_px: float = 20.0
    stack_gap_px: float = 20.0
    overlay_clearance_px: float = 8.0
    canvas_padding_px: CanvasPaddingSides = NO_CANVAS_PADDING_SIDES

    def __post_init__(self) -> None:
        for field_name in (
            "edge_padding_px",
            "dock_gap_px",
            "title_gap_px",
            "stack_gap_px",
            "overlay_clearance_px",
        ):
            value = float(getattr(self, field_name))
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(f"{field_name} must be a finite non-negative value")
            object.__setattr__(self, field_name, value)
        sides = tuple(float(side) for side in self.canvas_padding_px)
        if len(sides) != 4 or not all(math.isfinite(side) and side >= 0.0 for side in sides):
            raise ValueError("canvas_padding_px must be four finite non-negative values")
        object.__setattr__(self, "canvas_padding_px", sides)


DEFAULT_COMPOSITION_SPACING = CompositionSpacing()

# The Web editor replays the same pure composition algorithm after legend or
# title edits, with these values from every schema-1 composition payload.  A
# corner Legend keeps its corner's height (PD-OI-2224), so every candidate is
# ordered by its distance from the corner whatever the score orders say: the
# three orders are written only because the schema-1 payload requires them.
OVERLAY_CANDIDATE_SCORE_ORDER = (
    "totalAnchorDistance",
    "xAnchorDistance",
    "yAnchorDistance",
    "nearEdgeX",
    "nearEdgeY",
)
OVERLAY_CANVAS_GROWTH_CANDIDATE_ORDER = ("horizontal", "vertical")
OVERLAY_CANVAS_GROWTH_SCORE_ORDER = (
    "addedArea",
    "addedExtent",
    "candidateOrder",
)
OVERLAY_QUADRANT_BOUNDARY_RATIO = 0.5


class LegendPlacement(str, Enum):
    """Closed set of supported legend placement semantics."""

    LEFT = "left"
    RIGHT = "right"
    TOP = "top"
    BOTTOM = "bottom"
    UPPER_LEFT = "upper_left"
    UPPER_RIGHT = "upper_right"
    LOWER_LEFT = "lower_left"
    LOWER_RIGHT = "lower_right"
    NONE = "none"

    @property
    def is_dock(self) -> bool:
        return self in {
            LegendPlacement.LEFT,
            LegendPlacement.RIGHT,
            LegendPlacement.TOP,
            LegendPlacement.BOTTOM,
        }

    @property
    def is_overlay(self) -> bool:
        return self in {
            LegendPlacement.UPPER_LEFT,
            LegendPlacement.UPPER_RIGHT,
            LegendPlacement.LOWER_LEFT,
            LegendPlacement.LOWER_RIGHT,
        }


class TitlePlacement(str, Enum):
    """Closed set of supported plot-title placement semantics."""

    TOP = "top"
    BOTTOM = "bottom"
    CENTER = "center"
    NONE = "none"


class OverlayResolution(str, Enum):
    """How an overlay legend's automatic placement was resolved."""

    ANCHORED = "anchored"
    SHIFTED = "shifted"
    CANVAS_GROWTH = "canvas_growth"


@dataclass(frozen=True, slots=True)
class CompositionItem:
    """One item with authoritative bounds in its own local coordinates."""

    role: str
    local_bounds: Aabb

    def __post_init__(self) -> None:
        if not isinstance(self.role, str) or not self.role.strip():
            raise ValueError("composition item role must be a non-empty string")
        if not isinstance(self.local_bounds, Aabb):
            raise TypeError("composition item local_bounds must be an Aabb")

    @property
    def is_empty(self) -> bool:
        """Whether this item has no two-dimensional painted extent."""
        return self.local_bounds.width <= 0.0 or self.local_bounds.height <= 0.0


def _coerce_legend_placement(value: LegendPlacement | str) -> LegendPlacement:
    if isinstance(value, LegendPlacement):
        return value
    try:
        return LegendPlacement(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"unknown legend placement: {value!r}") from exc


def _coerce_title_placement(value: TitlePlacement | str) -> TitlePlacement:
    if isinstance(value, TitlePlacement):
        return value
    try:
        return TitlePlacement(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"unknown title placement: {value!r}") from exc


@dataclass(frozen=True, slots=True)
class CompositionInputs:
    """What a diagram is composed with besides its own drawing, the same for both modes.

    The API builds it once from the request: the plot title content (``None``
    when no title is drawn) and its placement (``TitlePlacement.NONE`` without
    a title), the requested figure size, and the canvas padding. The assembler
    places the title and turns these into its ``CompositionRequest``. A title
    content has its local bounds and a placement other than ``NONE``; without
    one the placement is ``NONE``.
    """

    title_content: GroupContent | None
    title_placement: TitlePlacement
    requested_size: RequestedFigureSize
    canvas_padding: CanvasPaddingSides

    def __post_init__(self) -> None:
        if self.title_content is not None and self.title_content.local_bounds is None:
            raise ValueError("a title content needs its local bounds")
        if self.title_content is None and self.title_placement is not TitlePlacement.NONE:
            raise ValueError("title placement requires a title content")
        if self.title_content is not None and self.title_placement is TitlePlacement.NONE:
            raise ValueError("title content requires a non-none title placement")


@dataclass(frozen=True, slots=True)
class CompositionRequest:
    """Complete immutable input to the composition planner.

    Overlay obstacles use the same plot-space coordinate system as the primary
    item. Their tuple order is retained so conflict indices can be mapped back
    to mode-owned geometry without putting that geometry in the shared planner.
    A requested canvas side (px) is the canvas size on that axis when the padded
    content fits in it; the content is centred, never stretched or shrunk.
    """

    primary: CompositionItem
    legend: CompositionItem | None = None
    title: CompositionItem | None = None
    legend_placement: LegendPlacement | str = LegendPlacement.NONE
    title_placement: TitlePlacement | str = TitlePlacement.NONE
    overlay_obstacles: tuple[Aabb, ...] = ()
    spacing: CompositionSpacing = DEFAULT_COMPOSITION_SPACING
    requested_width_px: float | None = None
    requested_height_px: float | None = None

    def __post_init__(self) -> None:
        for requested in (self.requested_width_px, self.requested_height_px):
            if requested is not None and not (math.isfinite(requested) and requested > 0.0):
                raise ValueError("a requested canvas side must be a positive finite value")
        if not isinstance(self.primary, CompositionItem):
            raise ValueError("composition request requires a primary item")
        if self.primary.is_empty:
            raise ValueError("primary bounds must have positive width and height")
        if self.legend is not None and not isinstance(self.legend, CompositionItem):
            raise TypeError("legend must be a CompositionItem or None")
        if self.title is not None and not isinstance(self.title, CompositionItem):
            raise TypeError("title must be a CompositionItem or None")
        if not isinstance(self.spacing, CompositionSpacing):
            raise TypeError("spacing must be CompositionSpacing")

        object.__setattr__(
            self,
            "legend_placement",
            _coerce_legend_placement(self.legend_placement),
        )
        object.__setattr__(
            self,
            "title_placement",
            _coerce_title_placement(self.title_placement),
        )

        obstacles = tuple(self.overlay_obstacles)
        if any(not isinstance(obstacle, Aabb) for obstacle in obstacles):
            raise TypeError("overlay obstacles must be Aabb instances")
        primary = self.primary.local_bounds
        # The corner Legend's outward search counts on this; the Circular
        # assembler's primary box is the union of the record and its obstacles.
        if any(
            obstacle.min_x < primary.min_x
            or obstacle.min_y < primary.min_y
            or obstacle.max_x > primary.max_x
            or obstacle.max_y > primary.max_y
            for obstacle in obstacles
        ):
            raise ValueError("overlay obstacles must lie inside the primary item's bounds")
        object.__setattr__(self, "overlay_obstacles", obstacles)

        items = tuple(
            item
            for item in (self.primary, self.legend, self.title)
            if item is not None
        )
        roles = tuple(item.role for item in items)
        if len(set(roles)) != len(roles):
            raise ValueError("composition item roles must be unique")


@dataclass(frozen=True, slots=True)
class CompositionPlacement:
    """Final automatic translation and bounds for one composition item.

    ``local_bounds`` are the item's own bounds, kept exactly as the request
    gave them; ``final_bounds`` are the same box after ``translation``.
    """

    role: str
    translation: tuple[float, float]
    final_bounds: Aabb
    local_bounds: Aabb

    def __post_init__(self) -> None:
        if not isinstance(self.role, str) or not self.role.strip():
            raise ValueError("composition placement role must be a non-empty string")
        if len(self.translation) != 2:
            raise ValueError("composition translation must contain two values")
        translation = (float(self.translation[0]), float(self.translation[1]))
        if not all(math.isfinite(value) for value in translation):
            raise ValueError("composition translation must be finite")
        if not isinstance(self.final_bounds, Aabb):
            raise TypeError("composition final_bounds must be an Aabb")
        if not isinstance(self.local_bounds, Aabb):
            raise TypeError("composition local_bounds must be an Aabb")
        object.__setattr__(self, "translation", translation)

    @property
    def dx(self) -> float:
        return self.translation[0]

    @property
    def dy(self) -> float:
        return self.translation[1]


@dataclass(frozen=True, slots=True)
class CompositionPlan:
    """Resolved final canvas and automatic item placements.

    ``primary_bounds`` is the primary placement's ``final_bounds``; the
    request's own primary box is that placement's ``local_bounds``.
    ``overlay_obstacle_local_bounds`` are the request's overlay obstacles, kept
    exactly as given, and ``overlay_obstacles`` the same boxes, in the same
    order, after the primary's automatic translation.
    ``content_bounds`` is the padded content: the canvas itself unless a
    requested canvas side is larger, in which case it is centred in the canvas.
    ``requested_width_px`` and ``requested_height_px`` are the request's, so the
    drawing's metadata can carry them to a later replan (``None``: Auto).
    """

    canvas_bounds: Aabb
    view_box: tuple[float, float, float, float]
    primary_bounds: Aabb
    placements: tuple[CompositionPlacement, ...]
    spacing: CompositionSpacing
    content_bounds: Aabb
    overlay_obstacles: tuple[Aabb, ...] = ()
    overlay_obstacle_local_bounds: tuple[Aabb, ...] = ()
    overlay_conflict_indices: tuple[int, ...] = ()
    overlay_resolution: OverlayResolution | None = None
    requested_width_px: float | None = None
    requested_height_px: float | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.canvas_bounds, Aabb):
            raise TypeError("canvas_bounds must be an Aabb")
        if not isinstance(self.primary_bounds, Aabb):
            raise TypeError("primary_bounds must be an Aabb")
        if not isinstance(self.content_bounds, Aabb):
            raise TypeError("content_bounds must be an Aabb")
        view_box = tuple(float(value) for value in self.view_box)
        if len(view_box) != 4 or not all(math.isfinite(value) for value in view_box):
            raise ValueError("view_box must contain four finite values")
        object.__setattr__(self, "view_box", view_box)
        object.__setattr__(self, "placements", tuple(self.placements))
        obstacles = tuple(self.overlay_obstacles)
        local_obstacles = tuple(self.overlay_obstacle_local_bounds)
        if any(not isinstance(obstacle, Aabb) for obstacle in (*obstacles, *local_obstacles)):
            raise TypeError("overlay_obstacles must be Aabb instances")
        if len(local_obstacles) != len(obstacles):
            raise ValueError("overlay_obstacle_local_bounds must hold one box per overlay obstacle")
        object.__setattr__(self, "overlay_obstacles", obstacles)
        object.__setattr__(self, "overlay_obstacle_local_bounds", local_obstacles)
        object.__setattr__(
            self,
            "overlay_conflict_indices",
            tuple(int(index) for index in self.overlay_conflict_indices),
        )

    @property
    def width(self) -> float:
        return self.canvas_bounds.width

    @property
    def height(self) -> float:
        return self.canvas_bounds.height

    def placement_for(self, role: str) -> CompositionPlacement | None:
        """Return the placement for ``role``, if that role is present."""
        return next(
            (placement for placement in self.placements if placement.role == role),
            None,
        )


@dataclass(frozen=True, slots=True)
class _WorkingPlacement:
    item: CompositionItem
    dx: float
    dy: float

    @property
    def bounds(self) -> Aabb:
        return self.item.local_bounds.translated(self.dx, self.dy)


def _align_min(
    item: CompositionItem,
    *,
    min_x: float,
    min_y: float,
) -> _WorkingPlacement:
    return _WorkingPlacement(
        item=item,
        dx=float(min_x) - item.local_bounds.min_x,
        dy=float(min_y) - item.local_bounds.min_y,
    )


def _align_center(
    item: CompositionItem,
    *,
    center_x: float,
    center_y: float,
) -> _WorkingPlacement:
    bounds = item.local_bounds
    return _align_min(
        item,
        min_x=float(center_x) - (0.5 * bounds.width),
        min_y=float(center_y) - (0.5 * bounds.height),
    )


def _place_docked_legend(
    primary: Aabb,
    legend: CompositionItem,
    placement: LegendPlacement,
    spacing: CompositionSpacing,
) -> _WorkingPlacement:
    gap = spacing.dock_gap_px
    if placement is LegendPlacement.LEFT:
        return _align_min(
            legend,
            min_x=primary.min_x - gap - legend.local_bounds.width,
            min_y=0.5 * (primary.min_y + primary.max_y - legend.local_bounds.height),
        )
    if placement is LegendPlacement.RIGHT:
        return _align_min(
            legend,
            min_x=primary.max_x + gap,
            min_y=0.5 * (primary.min_y + primary.max_y - legend.local_bounds.height),
        )
    if placement is LegendPlacement.TOP:
        return _align_min(
            legend,
            min_x=0.5 * (primary.min_x + primary.max_x - legend.local_bounds.width),
            min_y=primary.min_y - gap - legend.local_bounds.height,
        )
    if placement is LegendPlacement.BOTTOM:
        return _align_min(
            legend,
            min_x=0.5 * (primary.min_x + primary.max_x - legend.local_bounds.width),
            min_y=primary.max_y + gap,
        )
    raise ValueError(f"legend placement is not docked: {placement.value}")


def _overlay_axis_range(
    *,
    primary_min: float,
    primary_max: float,
    item_size: float,
    near_min: bool,
    boundary_ratio: float,
) -> tuple[float, float] | None:
    minimum = primary_min
    maximum = primary_max - item_size
    midpoint_start = minimum + (boundary_ratio * (maximum - minimum))
    if near_min:
        maximum = min(maximum, midpoint_start)
    else:
        minimum = max(minimum, midpoint_start)
    if minimum > maximum:
        return None
    return minimum, maximum


def _conflict_indices(
    bounds: Aabb,
    obstacles: tuple[Aabb, ...],
    clearance: float,
) -> tuple[int, ...]:
    return tuple(
        index
        for index, obstacle in enumerate(obstacles)
        if bounds.intersects(obstacle, clearance=clearance)
    )


def _overlay_value_beside(
    *,
    limit: float,
    local_min: float,
    local_max: float,
    before: bool,
) -> float:
    """The Legend's minimum edge that puts it just before or just after ``limit``.

    Before ``limit`` the Legend's maximum edge, and after it its minimum edge,
    meets ``limit`` without crossing it, computed as ``_align_min`` and
    ``Aabb.translated`` compute them: the plain difference can round one ulp
    past ``limit`` (OV-4183, OV-4445), so the value steps away until it clears.
    """
    if before:
        value = limit - (local_max - local_min)
        while local_max + (value - local_min) > limit:
            value = math.nextafter(value, -math.inf)
        return value
    value = limit
    while local_min + (value - local_min) < limit:
        value = math.nextafter(value, math.inf)
    return value


def _place_overlay_legend(
    primary: Aabb,
    legend: CompositionItem,
    placement: LegendPlacement,
    obstacles: tuple[Aabb, ...],
    spacing: CompositionSpacing,
) -> tuple[_WorkingPlacement, tuple[int, ...], OverlayResolution]:
    """Place a corner Legend clear of ``obstacles`` at its corner's height.

    The corner's height puts an upper corner's Legend top on the primary's top
    and a lower corner's Legend bottom on the primary's bottom; the Legend never
    leaves it (Product Contract PD-OI-2224). It stays at its corner when that is
    clear and the Legend fits inside the primary on both axes; else it takes
    the free spot nearest the corner at that height in its half of the
    primary; else it moves outward only as far as the obstacles in its row
    need, and the canvas grows sideways (OV-3905). A Legend larger than the
    primary whose corner is clear goes just beside the primary (OV-4584).
    """
    clearance = spacing.overlay_clearance_px
    left = placement in {LegendPlacement.UPPER_LEFT, LegendPlacement.LOWER_LEFT}
    upper = placement in {LegendPlacement.UPPER_LEFT, LegendPlacement.UPPER_RIGHT}
    local = legend.local_bounds
    width = local.width
    anchor_x = primary.min_x if left else primary.max_x - width
    anchor_y = primary.min_y if upper else primary.max_y - local.height
    anchor = _align_min(legend, min_x=anchor_x, min_y=anchor_y)
    initial_conflicts = _conflict_indices(anchor.bounds, obstacles, clearance)
    x_range = _overlay_axis_range(
        primary_min=primary.min_x,
        primary_max=primary.max_x,
        item_size=width,
        near_min=left,
        boundary_ratio=OVERLAY_QUADRANT_BOUNDARY_RATIO,
    )
    y_range = _overlay_axis_range(
        primary_min=primary.min_y,
        primary_max=primary.max_y,
        item_size=local.height,
        near_min=upper,
        boundary_ratio=OVERLAY_QUADRANT_BOUNDARY_RATIO,
    )
    padding = _validate_padding(clearance)

    def beside(limit: float, *, before: bool) -> float:
        return _overlay_value_beside(limit=limit, local_min=local.min_x, local_max=local.max_x, before=before)

    if not initial_conflicts:
        # Only a Legend that fits inside the primary stays at its corner, as
        # before PD-OI-2224: a larger one overhangs the primary, so the label
        # pass, which predicts the Legend from the record alone, would move
        # labels off a corner the final plan cannot take (OV-4584).
        if x_range is not None and y_range is not None:
            return anchor, (), OverlayResolution.ANCHORED
        outside = beside(primary.min_x - padding, before=True) if left else beside(primary.max_x + padding, before=False)
        return _align_min(legend, min_x=outside, min_y=anchor_y), (), OverlayResolution.CANVAS_GROWTH

    # Every candidate has the corner's height, so only the obstacles in the
    # Legend's row can meet it; each is compared as Aabb.intersects compares,
    # with the clearance applied once.
    row = anchor.bounds
    in_row = tuple(
        obstacle
        for obstacle in obstacles
        if row.min_y < obstacle.max_y + padding and row.max_y > obstacle.min_y - padding
    )
    row_limits = tuple((obstacle.max_x + padding, obstacle.min_x - padding) for obstacle in in_row)

    def clear_at(min_x: float) -> bool:
        dx = float(min_x) - local.min_x
        left_edge = local.min_x + dx
        right_edge = local.max_x + dx
        return not any(left_edge < right_limit and right_edge > left_limit for right_limit, left_limit in row_limits)

    # The free spot nearest the corner in a row lies just beside an obstacle:
    # past its inner edge when the Legend slides inward, before its outer edge
    # when it moves outward. Obstacles lie inside the primary, so outward of
    # the corner only their outer edges count.
    after_obstacles = {beside(obstacle.max_x + padding, before=False) for obstacle in in_row}
    before_obstacles = {beside(obstacle.min_x - padding, before=True) for obstacle in in_row}
    inward, outward = (after_obstacles, before_obstacles) if left else (before_obstacles, after_obstacles)
    if x_range is not None:
        inside = sorted((value for value in inward if x_range[0] <= value <= x_range[1]), reverse=not left)
        shifted = next((value for value in inside if clear_at(value)), None)
        if shifted is not None:
            return _align_min(legend, min_x=shifted, min_y=anchor_y), initial_conflicts, OverlayResolution.SHIFTED

    # From the corner outward, up to the value past every obstacle in the row,
    # which clears them all.
    if left:
        past = min(outward)
        beyond = sorted((value for value in outward if past < value < anchor_x), reverse=True)
    else:
        past = max(outward)
        beyond = sorted(value for value in outward if anchor_x < value < past)
    min_x = next((value for value in beyond if clear_at(value)), past)
    return _align_min(legend, min_x=min_x, min_y=anchor_y), initial_conflicts, OverlayResolution.CANVAS_GROWTH


def _place_title(
    primary: Aabb,
    title: CompositionItem,
    placement: TitlePlacement,
    spacing: CompositionSpacing,
    legend: _WorkingPlacement | None,
) -> _WorkingPlacement:
    title_bounds = title.local_bounds
    primary_center_x = 0.5 * (primary.min_x + primary.max_x)
    primary_center_y = 0.5 * (primary.min_y + primary.max_y)
    if placement is TitlePlacement.CENTER:
        return _align_center(
            title,
            center_x=primary_center_x,
            center_y=primary_center_y,
        )

    title_min_x = primary_center_x - (0.5 * title_bounds.width)
    if placement is TitlePlacement.TOP:
        result = _align_min(
            title,
            min_x=title_min_x,
            min_y=primary.min_y - spacing.title_gap_px - title_bounds.height,
        )
    elif placement is TitlePlacement.BOTTOM:
        result = _align_min(
            title,
            min_x=title_min_x,
            min_y=primary.max_y + spacing.title_gap_px,
        )
    else:
        raise ValueError(f"unsupported title placement: {placement.value}")

    # Whatever its placement (a docked Legend on the title's side or beside a
    # long title, or a corner Legend that grew the canvas), a Legend the title
    # meets stays nearest the primary and the title takes the outer lane.
    if legend is not None and result.bounds.intersects(legend.bounds):
        result = _align_min(
            title,
            min_x=title_min_x,
            min_y=(
                legend.bounds.min_y - spacing.stack_gap_px - title_bounds.height
                if placement is TitlePlacement.TOP
                else legend.bounds.max_y + spacing.stack_gap_px
            ),
        )
    return result


def plan_composition(request: CompositionRequest) -> CompositionPlan:
    """Resolve a complete immutable composition plan for ``request``."""
    if not isinstance(request, CompositionRequest):
        raise TypeError("request must be a CompositionRequest")

    # CompositionRequest.__post_init__ coerces both fields to their enums.
    legend_placement = cast(LegendPlacement, request.legend_placement)
    title_placement = cast(TitlePlacement, request.title_placement)
    primary = _WorkingPlacement(request.primary, 0.0, 0.0)
    working: list[_WorkingPlacement] = [primary]
    legend: _WorkingPlacement | None = None
    overlay_conflict_indices: tuple[int, ...] = ()
    overlay_resolution: OverlayResolution | None = None

    if (
        request.legend is not None
        and not request.legend.is_empty
        and legend_placement is not LegendPlacement.NONE
    ):
        if legend_placement.is_dock:
            legend = _place_docked_legend(
                primary.bounds,
                request.legend,
                legend_placement,
                request.spacing,
            )
        elif legend_placement.is_overlay:
            legend, overlay_conflict_indices, overlay_resolution = _place_overlay_legend(
                primary.bounds,
                request.legend,
                legend_placement,
                request.overlay_obstacles,
                request.spacing,
            )
        else:  # pragma: no cover - closed enum exhaustiveness
            raise ValueError(f"unsupported legend placement: {legend_placement.value}")
        working.append(legend)

    if (
        request.title is not None
        and not request.title.is_empty
        and title_placement is not TitlePlacement.NONE
    ):
        title = _place_title(
            primary.bounds,
            request.title,
            title_placement,
            request.spacing,
            legend,
        )
        working.append(title)

    painted_union = union_aabbs(placement.bounds for placement in working)
    if painted_union is None:  # pragma: no cover - validated primary is always present
        raise RuntimeError("composition has no painted bounds")
    top, right, bottom, left = request.spacing.canvas_padding_px
    edge_padded = painted_union.expanded(request.spacing.edge_padding_px)
    padded_union = Aabb(
        edge_padded.min_x - left, edge_padded.min_y - top, edge_padded.max_x + right, edge_padded.max_y + bottom
    )
    canvas_width = max(padded_union.width, request.requested_width_px or 0.0)
    canvas_height = max(padded_union.height, request.requested_height_px or 0.0)
    # Room a requested canvas leaves around the padded content is shared equally by both sides.
    content_x = 0.5 * (canvas_width - padded_union.width)
    content_y = 0.5 * (canvas_height - padded_union.height)
    outer_dx = content_x - padded_union.min_x
    outer_dy = content_y - padded_union.min_y

    placements = tuple(
        CompositionPlacement(
            role=placement.item.role,
            translation=(placement.dx + outer_dx, placement.dy + outer_dy),
            final_bounds=placement.bounds.translated(outer_dx, outer_dy),
            local_bounds=placement.item.local_bounds,
        )
        for placement in working
    )
    primary_placement = placements[0]
    canvas_bounds = Aabb(0.0, 0.0, canvas_width, canvas_height)
    return CompositionPlan(
        canvas_bounds=canvas_bounds,
        view_box=(0.0, 0.0, canvas_bounds.width, canvas_bounds.height),
        primary_bounds=primary_placement.final_bounds,
        placements=placements,
        spacing=request.spacing,
        content_bounds=padded_union.translated(outer_dx, outer_dy),
        overlay_obstacles=tuple(
            obstacle.translated(outer_dx, outer_dy)
            for obstacle in request.overlay_obstacles
        ),
        overlay_obstacle_local_bounds=request.overlay_obstacles,
        overlay_conflict_indices=overlay_conflict_indices,
        overlay_resolution=overlay_resolution,
        requested_width_px=request.requested_width_px,
        requested_height_px=request.requested_height_px,
    )


__all__ = [
    "CompositionItem",
    "CompositionPlacement",
    "CompositionPlan",
    "CompositionRequest",
    "CanvasPaddingSides",
    "CompositionSpacing",
    "DEFAULT_COMPOSITION_SPACING",
    "NO_CANVAS_PADDING_SIDES",
    "LegendPlacement",
    "OVERLAY_CANDIDATE_SCORE_ORDER",
    "OVERLAY_CANVAS_GROWTH_CANDIDATE_ORDER",
    "OVERLAY_CANVAS_GROWTH_SCORE_ORDER",
    "OVERLAY_QUADRANT_BOUNDARY_RATIO",
    "OverlayResolution",
    "TitlePlacement",
    "plan_composition",
]
