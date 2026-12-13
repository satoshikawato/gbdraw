"""Place a drawing's legend and title, plan its composition and apply the plan to its SVG targets.

Both modes and the multi-record Circular canvas compose through ``place_legend``,
``place_title`` and ``compose_drawing``; ``apply_composition_plan`` binds a plan
to the drawing's existing groups.
"""

from __future__ import annotations

import json
import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import TypedDict

from svgwrite.container import Group
from svgwrite.drawing import Drawing

from gbdraw.configurators.legend import LegendMeasurement
from gbdraw.layout.composition import (
    CompositionInputs,
    CompositionItem,
    CompositionPlacement,
    CompositionPlan,
    CompositionRequest,
    CompositionSpacing,
    LegendPlacement,
    OVERLAY_CANDIDATE_SCORE_ORDER,
    OVERLAY_CANVAS_GROWTH_CANDIDATE_ORDER,
    OVERLAY_CANVAS_GROWTH_SCORE_ORDER,
    OVERLAY_QUADRANT_BOUNDARY_RATIO,
    TitlePlacement,
    plan_composition,
)
from gbdraw.layout.spatial import Aabb
from gbdraw.legend.table import LegendTable, draws_legend
from gbdraw.render.group_content import CANVAS_SCOPE, GroupContent, GroupKey, GroupKind, place_content
from gbdraw.render_stages import render_stage

COMPOSITION_SCHEMA_VERSION = 1
COMPOSITION_SCHEMA_ATTRIBUTE = "data-gbdraw-composition-schema"
COMPOSITION_METADATA_ATTRIBUTE = "data-gbdraw-composition"
COMPOSITION_ROLE_ATTRIBUTE = "data-gbdraw-composition-role"

# The plan a drawing was composed by, kept on the drawing for the figure-size check (``applied_composition_plan``).
_APPLIED_PLAN_ATTR = "_gbdraw_composition_plan"
_PRIMARY_ROLE = "primary"
_LEGEND_ROLE = "legend"
_TITLE_ROLE = "title"
_ROLE_SELECTORS = {
    role: f'[{COMPOSITION_ROLE_ATTRIBUTE}="{role}"]'
    for role in (_PRIMARY_ROLE, _LEGEND_ROLE, _TITLE_ROLE)
}


class BoundsPayload(TypedDict):
    height: float
    width: float
    x: float
    y: float


class CornerBoundsPayload(TypedDict):
    """A box field for field, so a reader needs no ``x + width``."""

    maxX: float
    maxY: float
    minX: float
    minY: float


class _TargetPayloadBase(TypedDict):
    automaticTranslation: list[float]
    role: str
    selector: str


class PrimaryTargetPayload(_TargetPayloadBase):
    finalBounds: BoundsPayload


class LocalTargetPayload(_TargetPayloadBase):
    localBounds: BoundsPayload


class LengthBarPayload(TypedDict):
    """The Linear scale's painted bounds before its leading composition translate."""

    localBounds: BoundsPayload


class OverlayPolicyPayload(TypedDict):
    candidateScoreOrder: list[str]
    canvasGrowthCandidateOrder: list[str]
    canvasGrowthScoreOrder: list[str]
    quadrantBoundaryRatio: float


class CanvasPaddingPayload(TypedDict):
    """A request's canvas padding, px per side (``canvas.padding``)."""

    bottom: float
    left: float
    right: float
    top: float


class _SpacingPayloadRequired(TypedDict):
    dockGapPx: float
    edgePaddingPx: float
    overlayClearancePx: float
    stackGapPx: float
    titleGapPx: float


class SpacingPayload(_SpacingPayloadRequired, total=False):
    """``canvasPadding`` exists only for a figure drawn with canvas padding, so a Result without it keeps its
    metadata bytes; the Web replans with it as ``plan_composition`` does."""

    canvasPadding: CanvasPaddingPayload


class _CompositionMetadataRequired(TypedDict):
    legend: LocalTargetPayload | None
    legendReflow: dict[str, object] | None
    legendSide: str
    overlayObstacles: list[BoundsPayload]
    overlayPolicy: OverlayPolicyPayload
    primary: PrimaryTargetPayload
    spacing: SpacingPayload
    title: LocalTargetPayload | None
    titleSide: str


class RequestedCanvasPayload(TypedDict):
    """The canvas sides a requested figure size asked for, in px; ``None`` for an Auto side."""

    heightPx: float | None
    widthPx: float | None


class CompositionMetadataPayload(_CompositionMetadataRequired, total=False):
    """The ``data-gbdraw-composition`` JSON (schema 1) that the Web reads.

    ``lengthBar`` exists only for a Linear figure with a drawn scale, and
    ``requestedCanvas`` only for a figure drawn to a requested size, so the Web
    replans a Legend edit within the requested canvas as ``plan_composition`` does.
    ``overlayObstacleLocalBounds`` exists only for a figure with overlay
    obstacles: the planner's obstacles before the automatic translation, one
    per ``overlayObstacles`` entry, so the Web replans with Python's edges.
    ``legendLocalBounds`` and ``titleLocalBounds`` exist exactly when
    ``legend`` and ``title`` are not null: the box the planner placed, as the
    request gave it, so the Web replans with Python's edges, not ``x + width``.
    """

    legendLocalBounds: CornerBoundsPayload
    lengthBar: LengthBarPayload
    overlayObstacleLocalBounds: list[CornerBoundsPayload]
    requestedCanvas: RequestedCanvasPayload
    titleLocalBounds: CornerBoundsPayload


def painted_title_content(content: GroupContent) -> GroupContent | None:
    """The plot title's content, or None when the title paints nothing.

    The planner leaves a title item with no painted extent out
    (``CompositionItem.is_empty``), and ``apply_composition_plan`` takes a
    title target only with a title placement, so both modes place no title
    target for such a title (OV-1837, OV-1845).
    """

    bounds = content.local_bounds
    if bounds is not None and CompositionItem(_TITLE_ROLE, bounds).is_empty:
        return None
    return content


def _wire_number(value: float) -> float:
    value = float(value)
    return 0.0 if value == 0.0 else value


def _bounds_payload(bounds: Aabb) -> BoundsPayload:
    return {
        "height": _wire_number(bounds.height),
        "width": _wire_number(bounds.width),
        "x": _wire_number(bounds.min_x),
        "y": _wire_number(bounds.min_y),
    }


def _corner_bounds_payload(bounds: Aabb) -> CornerBoundsPayload:
    """Return ``bounds`` field for field, so readers need no ``x + width``."""
    return {
        "maxX": _wire_number(bounds.max_x),
        "maxY": _wire_number(bounds.max_y),
        "minX": _wire_number(bounds.min_x),
        "minY": _wire_number(bounds.min_y),
    }


def _translation_payload(placement: CompositionPlacement) -> list[float]:
    return [_wire_number(placement.dx), _wire_number(placement.dy)]


def _primary_target_payload(placement: CompositionPlacement) -> PrimaryTargetPayload:
    return {
        "automaticTranslation": _translation_payload(placement),
        "finalBounds": _bounds_payload(placement.final_bounds),
        "role": _PRIMARY_ROLE,
        "selector": _ROLE_SELECTORS[_PRIMARY_ROLE],
    }


def _local_target_payload(
    placement: CompositionPlacement, *, composition_role: str
) -> LocalTargetPayload:
    return {
        "automaticTranslation": _translation_payload(placement),
        "localBounds": _bounds_payload(placement.local_bounds),
        "role": composition_role,
        "selector": _ROLE_SELECTORS[composition_role],
    }


def _metadata_payload(
    plan: CompositionPlan,
    *,
    primary_placement: CompositionPlacement,
    legend_placement: CompositionPlacement | None,
    title_placement: CompositionPlacement | None,
    legend_side: LegendPlacement,
    title_side: TitlePlacement,
    legend_reflow_metrics: Mapping[str, object] | None,
    length_bar_local_bounds: Aabb | None,
) -> str:
    spacing = plan.spacing
    spacing_payload: SpacingPayload = {
        "dockGapPx": _wire_number(spacing.dock_gap_px),
        "edgePaddingPx": _wire_number(spacing.edge_padding_px),
        "overlayClearancePx": _wire_number(spacing.overlay_clearance_px),
        "stackGapPx": _wire_number(spacing.stack_gap_px),
        "titleGapPx": _wire_number(spacing.title_gap_px),
    }
    if any(spacing.canvas_padding_px):
        top, right, bottom, left = spacing.canvas_padding_px
        spacing_payload["canvasPadding"] = {
            "bottom": _wire_number(bottom),
            "left": _wire_number(left),
            "right": _wire_number(right),
            "top": _wire_number(top),
        }
    payload: CompositionMetadataPayload = {
        "legend": (
            _local_target_payload(legend_placement, composition_role=_LEGEND_ROLE)
            if legend_placement is not None
            else None
        ),
        "legendReflow": (
            {
                **legend_reflow_metrics,
                "primaryLocalBounds": _corner_bounds_payload(
                    primary_placement.local_bounds
                ),
            }
            if legend_reflow_metrics is not None
            else None
        ),
        "legendSide": legend_side.value,
        "overlayObstacles": [
            _bounds_payload(bounds) for bounds in plan.overlay_obstacles
        ],
        "overlayPolicy": {
            "candidateScoreOrder": list(OVERLAY_CANDIDATE_SCORE_ORDER),
            "canvasGrowthCandidateOrder": list(
                OVERLAY_CANVAS_GROWTH_CANDIDATE_ORDER
            ),
            "canvasGrowthScoreOrder": list(OVERLAY_CANVAS_GROWTH_SCORE_ORDER),
            "quadrantBoundaryRatio": _wire_number(
                OVERLAY_QUADRANT_BOUNDARY_RATIO
            ),
        },
        "primary": _primary_target_payload(primary_placement),
        "spacing": spacing_payload,
        "title": (
            _local_target_payload(title_placement, composition_role=_TITLE_ROLE)
            if title_placement is not None
            else None
        ),
        "titleSide": title_side.value,
    }
    # PD-OI-052 scenario revision 2 admits the Linear scale's size. The Owner
    # accepted on 2026-12-13 the recorded Legend, title and overlay-obstacle
    # boxes below, as the record this change adds to the Product Contract
    # states. Nothing else is admitted.
    if legend_placement is not None:
        payload["legendLocalBounds"] = _corner_bounds_payload(legend_placement.local_bounds)
    if title_placement is not None:
        payload["titleLocalBounds"] = _corner_bounds_payload(title_placement.local_bounds)
    # Only a drawn Linear scale has bounds: the key is absent otherwise, so a
    # Result without a scale keeps its metadata bytes.
    if length_bar_local_bounds is not None:
        payload["lengthBar"] = {"localBounds": _bounds_payload(length_bar_local_bounds)}
    # Absent without obstacles, so such a Result keeps its metadata bytes.
    if plan.overlay_obstacle_local_bounds:
        payload["overlayObstacleLocalBounds"] = [
            _corner_bounds_payload(bounds) for bounds in plan.overlay_obstacle_local_bounds
        ]
    # Absent at Auto, so an Auto Result keeps its metadata bytes.
    if plan.requested_width_px is not None or plan.requested_height_px is not None:
        payload["requestedCanvas"] = {
            "heightPx": None if plan.requested_height_px is None else _wire_number(plan.requested_height_px),
            "widthPx": None if plan.requested_width_px is None else _wire_number(plan.requested_width_px),
        }
    return json.dumps(
        payload,
        allow_nan=False,
        separators=(",", ":"),
        sort_keys=True,
    )


# The placement an empty Legend is bound with (``apply_composition_plan``): the planner gives it no room.
_EMPTY_LEGEND_PLACEMENT = CompositionPlacement(
    _LEGEND_ROLE, (0.0, 0.0), Aabb(0.0, 0.0, 0.0, 0.0), Aabb(0.0, 0.0, 0.0, 0.0)
)


def _placement_for_role(
    plan: CompositionPlan, role: str
) -> CompositionPlacement | None:
    matches = [placement for placement in plan.placements if placement.role == role]
    if len(matches) > 1:
        raise ValueError(f"composition plan contains duplicate role {role!r}")
    return matches[0] if matches else None


def _require_group(target: object, *, name: str) -> Group:
    if not isinstance(target, Group):
        raise TypeError(f"{name} must be an svgwrite Group")
    return target


def _validate_targets(
    drawing: Drawing,
    *,
    primary_targets: Sequence[Group],
    legend_target: Group | None,
    title_target: Group | None,
) -> tuple[Group, ...]:
    if not isinstance(drawing, Drawing):
        raise TypeError("drawing must be an svgwrite Drawing")
    targets = tuple(
        _require_group(target, name="primary target") for target in primary_targets
    )
    if not targets:
        raise ValueError("at least one primary target is required")
    if legend_target is not None:
        targets += (_require_group(legend_target, name="legend target"),)
    if title_target is not None:
        targets += (_require_group(title_target, name="title target"),)
    if len({id(target) for target in targets}) != len(targets):
        raise ValueError("composition targets must be distinct")
    if drawing.debug:
        raise ValueError("composition metadata requires a drawing with debug=False")
    return targets


def _ensure_not_applied(drawing: Drawing, targets: Sequence[Group]) -> None:
    root_attributes = drawing.attribs
    if (
        COMPOSITION_SCHEMA_ATTRIBUTE in root_attributes
        or COMPOSITION_METADATA_ATTRIBUTE in root_attributes
    ):
        raise RuntimeError("composition plan has already been applied to this drawing")
    if any(COMPOSITION_ROLE_ATTRIBUTE in target.attribs for target in targets):
        raise RuntimeError("a composition target has already been marked")


def _compose_outer_translation(target: Group, placement: CompositionPlacement) -> None:
    translation = (
        f"translate({_wire_number(placement.dx)},{_wire_number(placement.dy)})"
    )
    existing = str(target.attribs.get("transform", "")).strip()
    target.attribs["transform"] = f"{translation} {existing}".strip()


def _apply_target(
    target: Group,
    placement: CompositionPlacement,
    *,
    composition_role: str,
) -> None:
    _compose_outer_translation(target, placement)
    target.attribs[COMPOSITION_ROLE_ATTRIBUTE] = composition_role


def _coerce_legend_side(value: LegendPlacement | str) -> LegendPlacement:
    try:
        return value if isinstance(value, LegendPlacement) else LegendPlacement(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"unknown legend side: {value!r}") from exc


def _coerce_title_side(value: TitlePlacement | str) -> TitlePlacement:
    try:
        return value if isinstance(value, TitlePlacement) else TitlePlacement(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"unknown title side: {value!r}") from exc


_LEGEND_REFLOW_POSITIVE_FIELDS = (
    "colorRectSize",
    "fontSize",
    "lineHeight",
    "textXOffset",
)


def _reflow_number(value: object, field: str, *, positive: bool) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"legend reflow metric {field} must be a finite number")
    number = float(value)
    if not math.isfinite(number) or number < 0.0 or (positive and number == 0.0):
        bound = "positive" if positive else "non-negative"
        raise ValueError(f"legend reflow metric {field} must be finite and {bound}")
    return _wire_number(number)


def _validate_legend_reflow_metrics(
    value: Mapping[str, object] | None,
    *,
    required: bool,
) -> dict[str, object] | None:
    """Validate the Legend layout inputs written as ``legendReflow``.

    ``fontFile`` and ``fontSize`` are what the Legend layout measured captions
    with, and ``wrapWidth`` the exact width it wrapped rows in.
    """
    if value is None:
        if required:
            raise ValueError("legend target requires legend reflow metrics")
        return None
    if not required:
        raise ValueError("legend reflow metrics require a legend target")
    required_keys = {*_LEGEND_REFLOW_POSITIVE_FIELDS, "fontFile", "wrapWidth"}
    if set(value) != required_keys:
        raise ValueError("legend reflow metrics have an invalid field set")
    normalized: dict[str, object] = {
        field: _reflow_number(value[field], field, positive=True)
        for field in _LEGEND_REFLOW_POSITIVE_FIELDS
    }
    font_file = value["fontFile"]
    if font_file is not None and (not isinstance(font_file, str) or not font_file.strip()):
        raise ValueError("legend reflow metric fontFile must be a non-empty string or None")
    normalized["fontFile"] = font_file
    normalized["wrapWidth"] = _reflow_number(value["wrapWidth"], "wrapWidth", positive=False)
    return normalized


def apply_composition_plan(
    drawing: Drawing,
    plan: CompositionPlan,
    *,
    primary_targets: Sequence[Group],
    primary_role: str = _PRIMARY_ROLE,
    legend_target: Group | None = None,
    legend_role: str = _LEGEND_ROLE,
    legend_side: LegendPlacement | str = LegendPlacement.NONE,
    legend_reflow_metrics: Mapping[str, object] | None = None,
    legend_local_bounds: Aabb | None = None,
    title_target: Group | None = None,
    title_role: str = _TITLE_ROLE,
    title_side: TitlePlacement | str = TitlePlacement.NONE,
    length_bar_local_bounds: Aabb | None = None,
) -> None:
    """Apply ``plan`` once without changing the drawing's group topology.

    ``primary_targets`` share one planner placement, which lets callers retain
    several existing top-level primary groups instead of inserting a wrapper.
    ``length_bar_local_bounds`` are the painted bounds of the Linear scale, a
    primary target, before its leading composition translate; the Web grows
    the canvas with them for a moved scale.
    The role arguments name placements in ``plan``; the SVG bookkeeping roles
    remain the stable internal values ``primary``, ``legend``, and ``title``.
    ``legend_local_bounds`` are the Legend's measured bounds. A ``legend_target``
    that ``plan`` does not place is bound only when they are empty (every row
    hidden, D-36; the planner leaves an empty item out): with no translation and
    empty bounds, so a replan also gives it no room.
    """
    if not isinstance(plan, CompositionPlan):
        raise TypeError("plan must be a CompositionPlan")
    all_targets = _validate_targets(
        drawing,
        primary_targets=primary_targets,
        legend_target=legend_target,
        title_target=title_target,
    )
    resolved_legend_side = _coerce_legend_side(legend_side)
    resolved_title_side = _coerce_title_side(title_side)
    if length_bar_local_bounds is not None and not isinstance(length_bar_local_bounds, Aabb):
        raise TypeError("length_bar_local_bounds must be an Aabb or None")
    resolved_legend_reflow = _validate_legend_reflow_metrics(
        legend_reflow_metrics,
        required=legend_target is not None,
    )

    roles = (primary_role, legend_role, title_role)
    if any(not isinstance(role, str) or not role.strip() for role in roles):
        raise ValueError("composition placement roles must be non-empty strings")
    if len(set(roles)) != len(roles):
        raise ValueError("primary, legend, and title placement roles must be distinct")

    primary_placement = _placement_for_role(plan, primary_role)
    if primary_placement is None:
        raise ValueError(f"composition plan has no primary role {primary_role!r}")
    if primary_placement.final_bounds != plan.primary_bounds:
        raise ValueError("primary placement does not match plan.primary_bounds")
    legend_placement = _placement_for_role(plan, legend_role)
    title_placement = _placement_for_role(plan, title_role)
    empty_legend = (
        legend_target is not None
        and legend_placement is None
        and legend_local_bounds is not None
        and CompositionItem(_LEGEND_ROLE, legend_local_bounds).is_empty
    )
    if (legend_target is None) != (legend_placement is None) and not empty_legend:
        raise ValueError(
            "legend target and plan placement must either both exist or be absent"
        )
    if (title_target is None) != (title_placement is None):
        raise ValueError(
            "title target and plan placement must either both exist or be absent"
        )
    expected_roles = {
        primary_role,
        *(() if legend_placement is None else (legend_role,)),
        *(() if title_placement is None else (title_role,)),
    }
    actual_roles = {placement.role for placement in plan.placements}
    if actual_roles != expected_roles:
        raise ValueError("composition plan contains unbound placement roles")

    _ensure_not_applied(drawing, all_targets)
    if empty_legend:
        legend_placement = _EMPTY_LEGEND_PLACEMENT
    metadata = _metadata_payload(
        plan,
        primary_placement=primary_placement,
        legend_placement=legend_placement,
        title_placement=title_placement,
        legend_side=resolved_legend_side,
        title_side=resolved_title_side,
        legend_reflow_metrics=resolved_legend_reflow,
        length_bar_local_bounds=length_bar_local_bounds,
    )

    primary_count = len(primary_targets)
    for target in all_targets[:primary_count]:
        _apply_target(target, primary_placement, composition_role=_PRIMARY_ROLE)
    if legend_target is not None and legend_placement is not None:
        _apply_target(legend_target, legend_placement, composition_role=_LEGEND_ROLE)
    if title_target is not None and title_placement is not None:
        _apply_target(title_target, title_placement, composition_role=_TITLE_ROLE)

    drawing.attribs["width"] = f"{_wire_number(plan.width)}px"
    drawing.attribs["height"] = f"{_wire_number(plan.height)}px"
    drawing.attribs["viewBox"] = " ".join(
        str(_wire_number(value)) for value in plan.view_box
    )
    drawing.attribs[COMPOSITION_SCHEMA_ATTRIBUTE] = str(COMPOSITION_SCHEMA_VERSION)
    drawing.attribs[COMPOSITION_METADATA_ATTRIBUTE] = metadata
    setattr(drawing, _APPLIED_PLAN_ATTR, plan)


def applied_composition_plan(drawing: Drawing) -> CompositionPlan:
    """The plan ``apply_composition_plan`` composed ``drawing`` by."""

    plan = getattr(drawing, _APPLIED_PLAN_ATTR, None)
    if not isinstance(plan, CompositionPlan):
        raise ValueError("the drawing has no applied composition plan")
    return plan


@dataclass(frozen=True, slots=True)
class PlacedLegend:
    """The legend group on a drawing and the measurement it was drawn from."""

    target: Group
    measurement: LegendMeasurement


@dataclass(frozen=True, slots=True)
class CompositionPrimary:
    """What the composition moves as one primary item.

    ``bounds`` and ``overlay_obstacles`` are in the frame of ``targets``;
    ``length_bar_bounds`` are the painted bounds of a Linear scale bar among
    the targets (``None`` without one).
    """

    bounds: Aabb
    targets: tuple[Group, ...]
    overlay_obstacles: tuple[Aabb, ...] = ()
    length_bar_bounds: Aabb | None = None


def place_legend(
    drawing: Drawing,
    content: Callable[[LegendMeasurement, LegendTable], GroupContent],
    placement: LegendPlacement,
    measurement: LegendMeasurement,
    table: LegendTable,
) -> PlacedLegend | None:
    """Draw the legend with the mode's ``content`` (render stage ``legend_content``) and add it to ``drawing``.

    Nothing is drawn when the placement is ``none`` or the table has no row. A
    Legend whose rows are all hidden is drawn too; its empty bounds take no room.
    """

    if placement is LegendPlacement.NONE or not draws_legend(table):
        return None
    target = place_content(
        drawing,
        render_stage("legend_content", content, measurement, table),
        GroupKey(CANVAS_SCOPE, GroupKind.LEGEND),
    )
    drawing.add(target)
    return PlacedLegend(target=target, measurement=measurement)


def place_title(drawing: Drawing, composition: CompositionInputs) -> Group | None:
    """Add the plot title group to ``drawing`` when ``composition`` has a title content."""

    if composition.title_content is None:
        return None
    target = place_content(drawing, composition.title_content, GroupKey(CANVAS_SCOPE, GroupKind.PLOT_TITLE))
    drawing.add(target)
    return target


def compose_drawing(
    drawing: Drawing,
    composition: CompositionInputs,
    primary: CompositionPrimary,
    legend_placement: LegendPlacement,
    legend: PlacedLegend | None,
    title_target: Group | None,
) -> CompositionPlan:
    """Plan where the primary item, the legend and the title go (render stage ``composition_plan``), move them
    there, and return the plan.

    The title is the one ``place_title`` placed from ``composition``; the
    canvas takes the requested size and the canvas padding of ``composition``.
    """

    title_content = composition.title_content
    plan = render_stage(
        "composition_plan",
        plan_composition,
        CompositionRequest(
            primary=CompositionItem("primary", primary.bounds),
            legend=CompositionItem("legend", legend.measurement.local_bounds) if legend is not None else None,
            title=(
                CompositionItem("title", title_content.local_bounds)
                if title_target is not None and title_content is not None and title_content.local_bounds is not None
                else None
            ),
            legend_placement=legend_placement,
            title_placement=composition.title_placement,
            overlay_obstacles=primary.overlay_obstacles,
            spacing=CompositionSpacing(canvas_padding_px=composition.canvas_padding),
            requested_width_px=composition.requested_size.width_px,
            requested_height_px=composition.requested_size.height_px,
        ),
    )
    apply_composition_plan(
        drawing,
        plan,
        primary_targets=primary.targets,
        legend_target=legend.target if legend is not None else None,
        legend_side=legend_placement,
        legend_reflow_metrics=legend.measurement.reflow_metrics if legend is not None else None,
        legend_local_bounds=legend.measurement.local_bounds if legend is not None else None,
        title_target=title_target,
        title_side=composition.title_placement,
        length_bar_local_bounds=primary.length_bar_bounds,
    )
    return plan


__all__ = [
    "COMPOSITION_METADATA_ATTRIBUTE",
    "COMPOSITION_ROLE_ATTRIBUTE",
    "COMPOSITION_SCHEMA_ATTRIBUTE",
    "COMPOSITION_SCHEMA_VERSION",
    "apply_composition_plan",
    "applied_composition_plan",
    "painted_title_content",
]
