#!/usr/bin/env python
# coding: utf-8

"""Circular and arc-based label placement utilities."""

from __future__ import annotations

import heapq
import math
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field, replace
from functools import cached_property, lru_cache, partial
from typing import TYPE_CHECKING, Any, Literal, NamedTuple, TypeAlias, cast, get_args

from .filtering import label_filter_maps
from .circular_candidates import build_circular_label_candidates
from .circular_leaders import chosen_contact_end, leader_polyline
from .circular_packer import PACKER_LOOKS, BoxOffsets, PackerLook, SideRules, pack_side
from .circular_radial import place_radial_labels
from .circular_capacity import (
    CircularLabelCapacity,
    LabelArc,
    check_label_capacity,
    circular_label_capacity,
    label_capacity_checked,
    sides_packable,
)
from .circular_types import (
    LABEL_FIT_X_MARGIN_PX,
    LABEL_FIT_Y_MARGIN_PX,
    CircularLabel,
    CircularLabelCandidateCache,
    PackerSkip,
)
from .fit import (
    FITS, LabelDefect, LabelFit, LabelKind, LabelShape, Polygon, label_defects, label_fits_by_kind, overlapping_pairs,
)
from .label_style import CIRCULAR_LABEL_GAP_EM, LabelFontStyle
from ..config.models import (
    CircularRenderProfile,
    GbdrawConfig,
)
from ..core.text import drawn_text_box, text_ink
from ..diagrams.circular.presets import CircularTrackPreset, circular_feature_lane_direction_for_preset
from ..auto_sizes import determine_length_parameter
from ..layout.common import calculate_cds_ratio
from ..layout.circular import (
    CircularFeatureLayout,
    CircularLabelLanes,
    CircularRadialLayout,
    NO_LABEL_LANES,
    calculate_feature_position_factors_circular,
    feature_block_intervals,
    feature_radii_for_object,
    feature_radius_intervals,
)
from ..layout.spatial import (
    Aabb,
    bounding_aabb,
    candidate_aabb_partners,
    grid_bucket_size,
    Interval,
    IntervalIndex,
    split_circular_interval,
    TouchingAabbIndex,
    touching_aabb_indices,
    touching_aabb_pairs,
    union_aabbs,
)
from ..svg.arrows import (
    ArrowHeadLengthRatio,
    calculate_circular_arrow_length,
    resolve_circular_arrow_head_length_bp,
)
from ..layout.text_geometry import annular_sector_parts
from ..svg.circular_arcs import circle_point, circle_point_rad, position_angle, position_angle_rad, position_turn_angle
from ..svg.circular_features import CircularOutline, circular_feature_edge_radii
from ..svg.ids import instance_svg_id
from ..tracks.circular import NUMERIC_CIRCULAR_TRACK_RENDERERS

# Keep dense large-font labels from being pushed excessively far from features.
from gbdraw.layout.record_coordinates import RecordDisplayTransform, span_over_origin

if TYPE_CHECKING:
    from ..features.objects import FeatureLocationPart, FeatureObject

MIN_BBOX_GAP_RATIO = 0.01
MIN_BBOX_GAP_FLOOR_PX = 1.2
HEAVY_CLUSTER_RELAX_MAX_LABELS = 70
FULL_SCAN_LABEL_LIMIT = 70
MAX_EXPANDED_SHIFT_DEG = 90.0
RELAX_CENTER_DELTA_CAP_DEG = 35.0
LEGACY_PLACEMENT_LABEL_THRESHOLD = 50
# Smallest row gap of the dense legacy packer: the y margin of the overlap count.
LEGACY_MIN_ROW_GAP_PX = 0.1
DenseOuterRows: TypeAlias = Literal["spaced", "legacy"]
# The outer and the inner side as the order-preserving packer placed them (CP-D04).
PackedSides: TypeAlias = tuple[list[CircularLabel], list[CircularLabel]]


# How far a record's horizontal placement goes. A fit probe ("probe") may stop at the first overlap and is never
# repaired; a drawn placement repairs slight defects (LP-D57) and then may try the packer (CP-D04): "packed" on every
# record with a movable defect, "packed_to_fit" only where packing may make the labels fit (`PackerSkip`), "todays"
# on none. A figure-size search draws its passes with "todays" first, then "packed_to_fit" (CP-D11), and draws a
# refusal for its labels with "packed", as a figure without a requested size is drawn (OV-4449).
CircularLabelPass: TypeAlias = Literal["probe", "todays", "packed_to_fit", "packed"]
DrawnLabelPass: TypeAlias = Literal["todays", "packed_to_fit", "packed"]
# The skips each drawn label pass tries the packer on: read by the placement (`_drawn_placement`) and by the
# figure-size search, which reuses a "todays" pass as the "packed_to_fit" pass when it skipped none of these.
PACKED_SKIPS: Mapping[DrawnLabelPass, tuple[PackerSkip, ...]] = {
    "todays": (),
    "packed_to_fit": ("fit",),
    "packed": ("fit", "refusal"),
}


class PlacedCircularLabels(NamedTuple):
    """A record's placed labels, and what its label pass left that "packed" would try the packer on (`PackerSkip`):
    with "packed" the same placement might have packed them. Otherwise "packed" places the same labels."""

    labels: list[CircularLabel]
    packer_skipped: PackerSkip | None = None


class CircularLabelProbeStopped(Exception):
    """The dense outer candidate overlaps, so this placement attempt cannot fit."""

    def __init__(self, overlap_pairs: int) -> None:
        super().__init__(overlap_pairs)
        self.overlap_pairs = int(overlap_pairs)
DENSE_INNER_RELAX_MIN_LABELS = 40
HEMISPHERE_AXIS_NEUTRAL_DEG = 8.0
HEMISPHERE_AXIS_EPS_PX = 1.0
LABEL_MIN_ORDER_GAP_DEG = 0.05
"""The smallest angle every label placement stage keeps between labels in feature order, in degrees."""
LABEL_ANGLE_STEP_DEG = 0.25
"""The angle step of the searches that place labels on their arc (first placement, arc search, leader polish), in degrees."""
HEMISPHERE_REFINE_MAX_SHIFT_DEG = 90.0
HEMISPHERE_REFINE_STEP_DEG = 0.25
DENSE_DISTANCE_COMPACTION_MIN_LABELS = 30
DENSE_DISTANCE_COMPACTION_MIN_GAP_RELAX = 1
LEADER_START_PROXIMITY_EPS_PX = 0.75
LEADER_START_ORDER_GAP_CANDIDATES = (1.0, 0.75, 0.5, 0.25, 0.0)
MIN_OUTER_LABEL_ANCHOR_CLEARANCE_PX = 6.0
MIN_OUTER_LABEL_TEXT_CLEARANCE_PX = 13.0
OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX = 3.0
RESOLVE_OVERLAP_MARGIN_EXTRA_PX = 4.2
LEADER_LABEL_COLLISION_MARGIN_PX = 0.8
LEADER_LABEL_SHIFT_STEP_DEG = 0.25
LEADER_LABEL_MAX_SHIFT_DEG = 45.0
LEADER_LABEL_MAX_PASSES = 6
# OV-1823: an outer label that no angular shift clears of a leader may step outward, 1 px at a time,
# by up to twice its own height (enough to clear the elbow of a neighbour's leader one row up).
LEADER_LABEL_RADIAL_STEP_PX = 1.0
LEADER_LABEL_MAX_RADIAL_SHIFT_HEIGHTS = 2.0


def radial_label_inner_reserve_px(radial_layout: CircularRadialLayout) -> float:
    """The radius inner radial labels keep outside: the centre definition's band and the bands of the tracks inside
    the lanes the inner labels name (``CircularRadialLayout.label_lanes``, the innermost features slot).

    The labels read the centre band only through this value, which the labels stage takes instead of the band:
    beside a plot title the tracks keep the band of the untitled definition (OV-1710), and a band that stays
    inside those tracks leaves the stage key unchanged (OV-2103).
    """

    reserve = 0.0
    definition_band = radial_layout.definition_reserved_band_px
    if definition_band is not None:
        reserve = max(reserve, float(definition_band.outer_px))
    inner_lanes = radial_layout.label_lanes.inner
    feature_inner_radius = float(inner_lanes.all_band_px.inner_px) if inner_lanes is not None else float("inf")
    for resolved_slot in radial_layout.slots:
        if resolved_slot.renderer in {"features", "feature_labels"}:
            continue
        reserved_band = resolved_slot.reserved_band_px
        if reserved_band is None:
            continue
        if float(reserved_band.outer_px) <= feature_inner_radius + 1e-6:
            reserve = max(reserve, float(reserved_band.outer_px))
    return reserve


def outer_label_scale_floor_px(radial_layout: CircularRadialLayout) -> float:
    """The radius outer horizontal labels and their leader elbows keep past: the outer edge of every ring that
    stands outside the lanes the outer labels name (``CircularRadialLayout.label_lanes``, the outermost features
    slot), between the features and their labels: a scale (OV-3301) or a plot ring such as GC content (OV-3320);
    0 when no ring stands there. Each edge is the ring's own band (``own_reserved_band_px``: what it draws and its
    tick or axis labels), without the room of a region band's labels drawn over it, which share the outer label
    space as the labels of a region slot outside the features do (CIR-RGN-YIELD). Only scales and plot rings
    count: feature and feature-label slots are the labels' own lanes, region labels share their space, and a
    spacer draws nothing there."""

    features = radial_layout.label_lanes.outer
    if features is None:
        return 0.0
    feature_outer = float(features.all_band_px.outer_px)
    ring_bands = (
        slot.own_reserved_band_px
        for slot in radial_layout.slots
        if slot.renderer == "ticks" or slot.renderer in NUMERIC_CIRCULAR_TRACK_RENDERERS
    )
    return max(
        (
            float(band.outer_px)
            for band in ring_bands
            if band is not None and float(band.inner_px) >= feature_outer - 1e-6
        ),
        default=0.0,
    )


@dataclass(frozen=True)
class CircularLabelRadii:
    """What the labels read of the radial layout besides the feature lanes (``circular_label_radii``)."""

    # Radial outer labels keep past it: the radial layout's content.
    outer_content_radius_px: float
    # Radial inner labels keep outside it (``radial_label_inner_reserve_px``).
    inner_reserve_px: float
    # Horizontal outer labels and their leader elbows keep past it (``outer_label_scale_floor_px``).
    outer_floor_px: float = 0.0


def circular_label_radii(radial_layout: CircularRadialLayout) -> CircularLabelRadii:
    """The radii the labels of ``radial_layout`` keep clear of."""

    return CircularLabelRadii(
        outer_content_radius_px=float(radial_layout.outer_content_radius_px),
        inner_reserve_px=radial_label_inner_reserve_px(radial_layout),
        outer_floor_px=outer_label_scale_floor_px(radial_layout),
    )


def _normalize_circular_track_preset(raw: object) -> str:
    preset = str(raw or "tuckin").strip().lower()
    return preset if preset in get_args(CircularTrackPreset) else "tuckin"


def _effective_outer_middle_anchor_clearance_px(
    *,
    resolve_overlaps: bool,
    strandedness: bool,
    lane_direction: str,
    feature_band_width_px: float,
) -> float:
    """Return the middle-anchor clearance used for outer label elbows."""
    base_clearance = float(MIN_OUTER_LABEL_ANCHOR_CLEARANCE_PX)
    if (not resolve_overlaps) or strandedness or str(lane_direction) != "split":
        return base_clearance

    feature_band_width_px = max(0.0, float(feature_band_width_px))
    adaptive_extra = 2.0 + min(2.0, 0.1 * feature_band_width_px)
    return base_clearance + adaptive_extra


def _effective_outer_text_clearance_px(
    *,
    resolve_overlaps: bool,
    strandedness: bool,
    lane_direction: str,
    feature_band_width_px: float,
) -> float:
    """Return text-to-feature clearance used for outer label bboxes."""
    base_clearance = float(MIN_OUTER_LABEL_TEXT_CLEARANCE_PX)
    if (not resolve_overlaps) or strandedness or str(lane_direction) != "split":
        return base_clearance

    feature_band_width_px = max(0.0, float(feature_band_width_px))
    adaptive_extra = 1.0 + min(1.0, 0.05 * feature_band_width_px)
    return base_clearance + adaptive_extra


def _resolve_label_spacing_px(
    label1: CircularLabel | None = None,
    label2: CircularLabel | None = None,
    *,
    base_margin_px: float | None = None,
) -> float:
    """Return the configured circular label spacing for a label pair."""
    if base_margin_px is not None:
        return max(0.0, float(base_margin_px))
    for label in (label1, label2):
        if label is None:
            continue
        if not bool(label.get("_enforce_spacing_px", False)):
            continue
        spacing_px = label.get("_spacing_px")
        if spacing_px is None:
            continue
        return max(0.0, float(spacing_px))
    return 0.0


def _effective_group_spacing_px(
    requested_spacing_px: float,
    *,
    legacy_spacing_px: float,
) -> float:
    """Return the requested circular label spacing without legacy dampening."""
    del legacy_spacing_px
    return max(0.0, float(requested_spacing_px))


def minimum_bbox_gap_px(label1: CircularLabel, label2: CircularLabel, base_margin_px: float | None = None) -> float:
    """Return a minimum spacing margin in pixels derived from label bbox size.

    It is the larger of the two labels' parts (`_label_gap_part_px`) at the pair's spacing.
    """
    resolved_base_margin_px = _resolve_label_spacing_px(label1, label2, base_margin_px=base_margin_px)
    return max(
        _label_gap_part_px(label1, resolved_base_margin_px),
        _label_gap_part_px(label2, resolved_base_margin_px),
    )


def _label_gap_part_px(label: CircularLabel, spacing_px: float) -> float:
    """One label's part of a pair's minimum gap at the pair's spacing: its size ratio, the floor, the resolve extra."""
    resolve_extra = RESOLVE_OVERLAP_MARGIN_EXTRA_PX if "min_outer_start_radius_px" in label else 0.0
    ratio_gap = MIN_BBOX_GAP_RATIO * max(float(label.get("width_px", 0.0)), float(label.get("height_px", 0.0)))
    return max(spacing_px + resolve_extra, MIN_BBOX_GAP_FLOOR_PX, ratio_gap)


class _PairGaps:
    """The minimum gaps of a label list's pairs, ``minimum_bbox_gap_px(labels[i], labels[j], base_margin_px)`` for i < j.

    When the pair's spacing does not depend on the pair (a given ``base_margin_px``, or labels that
    all resolve one spacing), a gap is the larger of the two labels' parts, so no pair table is kept.
    """

    def __init__(self, labels: Sequence[CircularLabel], base_margin_px: float | None = None) -> None:
        self._labels = labels
        self._base_margin_px = base_margin_px
        spacings = {_resolve_label_spacing_px(label, base_margin_px=base_margin_px) for label in labels}
        self._largest_spacing_px = max(spacings, default=0.0)
        self._parts: list[float] | None = None
        if len(spacings) <= 1:
            spacing_px = next(iter(spacings), 0.0)
            self._parts = [_label_gap_part_px(label, spacing_px) for label in labels]

    @cached_property
    def largest(self) -> float:
        """The largest gap of a pair (0.0 for fewer than two labels).

        Taken on first use: with mixed spacings it visits every pair, which a reader of `gap` alone
        (the min-gap overlap count) must not pay for.
        """
        count = len(self._labels)
        if count < 2:
            return 0.0
        if self._parts is not None:
            return max(self._parts)
        return max(self.gap(idx, jdx) for idx in range(count) for jdx in range(idx + 1, count))

    @cached_property
    def bound(self) -> float:
        """An upper bound of every pair's gap in one pass over the labels (0.0 for fewer than two labels).

        A pair resolves one of its labels' spacings, and a label's part grows with the spacing, so
        each label's part at the largest spacing bounds its pairs. With one spacing it is `largest`.
        """
        if len(self._labels) < 2:
            return 0.0
        if self._parts is not None:
            return max(self._parts)
        return max(_label_gap_part_px(label, self._largest_spacing_px) for label in self._labels)

    def gap(self, idx: int, jdx: int) -> float:
        """The gap of labels ``idx`` and ``jdx`` (either order)."""
        parts = self._parts
        if parts is not None:
            low, high = (parts[idx], parts[jdx]) if idx < jdx else (parts[jdx], parts[idx])
            return high if high > low else low  # max(low, high)
        if jdx < idx:
            idx, jdx = jdx, idx
        return minimum_bbox_gap_px(self._labels[idx], self._labels[jdx], base_margin_px=self._base_margin_px)


def _all_label_pairs(label_count: int) -> Iterator[tuple[int, int]]:
    return ((idx, jdx) for idx in range(label_count) for jdx in range(idx + 1, label_count))


def _candidate_label_pairs(
    labels: list[CircularLabel],
    total_length: int,
    padding: float,
) -> Iterator[tuple[int, int]]:
    """The label index pairs whose boxes may touch, in sorted order, without holding them all.

    The boxes are taken when this is called, so the caller may move labels while it iterates.
    """
    label_count = len(labels)
    if label_count < 2:
        return iter(())

    bboxes: list[Aabb] = []
    try:
        for label in labels:
            bboxes.append(Aabb(*_label_bbox_rect(label, total_length, margin_px=0.0)))
    except (KeyError, TypeError, ValueError):
        return _all_label_pairs(label_count)
    return _sorted_label_pairs(
        candidate_aabb_partners(
            bboxes,
            padding=padding,
            bucket_size=grid_bucket_size(bboxes, padding),
        ),
        label_count,
    )


def _sorted_label_pairs(partners_by_label: Iterable[set[int]], label_count: int) -> Iterator[tuple[int, int]]:
    # Preserve explicit angular-neighbor checks even when broad-phase buckets prune aggressively.
    for idx, partners in enumerate(partners_by_label):
        if idx + 1 < label_count:
            partners.add(idx + 1)
        if idx == 0 and label_count > 2:
            partners.add(label_count - 1)
        for jdx in sorted(partners):
            yield idx, jdx


def _overlapping_label_pairs(
    labels: list[CircularLabel],
    total_length: int,
    *,
    padding: float,
    margins: Callable[[int, int], OverlapMargins],
) -> Iterator[tuple[int, int]]:
    """The candidate pairs (`_candidate_label_pairs`) whose boxes at ``margins(i, j)`` overlap (`_label_bounds_overlap`).

    The boxes are kept for as long as they repeat and no longer (OV-1937): label i's boxes while
    its pairs (i, j) run, and each label j's box at the last margin it was asked for, so the
    memory stays linear when the margin differs per pair (min gap).
    """
    last: list[tuple[OverlapMargins, LabelBounds] | None] = [None] * len(labels)
    first_idx = -1
    first_boxes: dict[OverlapMargins, LabelBounds] = {}
    for idx, jdx in _candidate_label_pairs(labels, total_length, padding=padding):
        margin = margins(idx, jdx)
        if idx != first_idx:
            first_idx, first_boxes = idx, {}
        box_a = first_boxes.get(margin)
        if box_a is None:
            box_a = first_boxes[margin] = _label_bounds(labels[idx], total_length, margin)
        held = last[jdx]
        if held is not None and held[0] == margin:
            box_b = held[1]
        else:
            box_b = _label_bounds(labels[jdx], total_length, margin)
            last[jdx] = (margin, box_b)
        if _label_bounds_overlap(box_a, box_b):
            yield idx, jdx


def _count_label_overlaps(labels: list[CircularLabel], total_length: int, use_min_gap: bool) -> int:
    """Count the label pairs that `_labels_overlap` finds overlapping, at their min gap or at the plain margins.

    The broad phase is padded by a bound of every pair's gap (OV-730): a pair's gap can exceed every
    label's own, when one label's spacing applies to the other.
    """
    if use_min_gap:
        gaps = _PairGaps(labels)
        padding = gaps.bound

        def margins(idx: int, jdx: int) -> OverlapMargins:
            return _min_gap_margins(gaps.gap(idx, jdx))
    else:
        padding = 1.0

        def margins(idx: int, jdx: int) -> OverlapMargins:
            return PLAIN_OVERLAP_MARGINS

    return sum(1 for _ in _overlapping_label_pairs(labels, total_length, padding=padding, margins=margins))


def circular_label_font_size(cfg: GbdrawConfig, total_length: int) -> float:
    """The label font size of a record of this length (its size class)."""

    length_param = determine_length_parameter(total_length, cfg.labels.length_threshold.circular)
    return float(cfg.labels.font_size.for_length_param(length_param))


def _label_fit_box(label: CircularLabel, total_length: int) -> Polygon:
    """A horizontal label's box for the fit count, with the overlap margins."""

    min_x, min_y, max_x, max_y = _label_fit_bounds_at(label, total_length)(float(label["start_x"]), float(label["start_y"]))
    return ((min_x, min_y), (max_x, min_y), (max_x, max_y), (min_x, max_y))


def _label_fit_bounds_at(label: CircularLabel, total_length: int) -> Callable[[float, float], tuple[float, float, float, float]]:
    """The horizontal label's fit box with its text start at ``(x, y)``, as (min_x, min_y, max_x, max_y); the one owner
    of that box (`_label_fit_box` calls it with the label's own start).

    The offsets depend on the label's width, height, side and feature position, not on its start, so a search that
    turns one label on its circle looks them up once; the additions are the offsets' (see `_label_x_offsets` and
    `_label_y_offsets`).
    """

    is_outer = label.get("is_inner", False) is False
    right, left = _label_x_offsets(float(label["width_px"]), float(LABEL_FIT_X_MARGIN_PX), is_outer)
    low_y, low_y_margin, high_y, high_y_margin = _label_y_offsets(
        float(label["middle"]), int(total_length), float(label["height_px"]), float(LABEL_FIT_Y_MARGIN_PX), is_outer
    )

    def bounds(x: float, y: float) -> tuple[float, float, float, float]:
        low, low_margin, high, high_margin = right if x > 0 else left
        return (x + low) + low_margin, (y + low_y) + low_y_margin, (x + high) + high_margin, (y + high_y) + high_y_margin

    return bounds


def _embedded_label_parts(label: CircularLabel, total_length: int) -> tuple[Polygon, ...]:
    """An embedded label as the annular sector its text path covers, cut into nearly flat parts."""

    radius = float(label["feature_center_radius_px"])
    half_height = 0.5 * float(label["height_px"])
    if radius <= half_height:
        return ()
    center_deg = position_angle(float(label["middle"]), total_length)
    half_span_deg = math.degrees(0.5 * float(label["width_px"]) / radius)
    return annular_sector_parts(radius - half_height, radius + half_height, center_deg, half_span_deg)


def circular_label_shapes(labels: Sequence[CircularLabel], total_length: int) -> list[LabelShape]:
    """One record's labels as the fit count sees them, one shape per label in the labels' order.

    Horizontal labels are their boxes, radial labels their rotated text boxes,
    and embedded labels the sector of their text path (no parts when too small
    to draw); outer and inner labels carry the leader the label drawer draws.
    """

    return [circular_label_shape(label, total_length) for label in labels]


def circular_label_shape(label: CircularLabel, total_length: int) -> LabelShape:
    """One drawn label as the fit count sees it (no parts: an embedded label too small to draw)."""

    if label.get("is_embedded"):
        return LabelShape("circular_embedded", _embedded_label_parts(label, total_length))
    corners = label.get("oriented_corners")
    parts = (tuple(corners),) if corners else (_label_fit_box(label, total_length),)
    kind: LabelKind = "circular_inner" if label.get("is_inner") else "circular_outer"
    return LabelShape(kind, parts, leader_polyline(label))


def _circular_label_box(
    text: str, font_family: str, font_size: float, font_style: LabelFontStyle
) -> tuple[float, float]:
    """The box a Circular feature label is laid out in: its drawn box, ``CIRCULAR_LABEL_GAP_EM`` wider."""

    width, height = drawn_text_box(text, font_family, font_size, "normal", font_style)
    return width + CIRCULAR_LABEL_GAP_EM * float(font_size), height


def circular_label_fits(
    labels: Sequence[CircularLabel],
    total_length: int,
    *,
    definition_text: Sequence[Aabb] = (),
) -> dict[LabelKind, LabelFit]:
    """The fit of one record's drawn labels by kind (horizontal labels touch with their margins)."""

    return label_fits_by_kind(
        circular_label_shapes(labels, total_length), touching=_touching(labels), definition_text=definition_text
    )


def circular_label_defects(
    labels: Sequence[CircularLabel],
    total_length: int,
    *,
    definition_text: Sequence[Aabb] = (),
) -> tuple[LabelDefect, ...]:
    """The defects ``circular_label_fits`` counts, by the labels' indices (a label too small to draw has none)."""

    return label_defects(
        circular_label_shapes(labels, total_length), touching=_touching(labels), definition_text=definition_text
    )


def _touching(labels: Sequence[CircularLabel], *, radial: bool = False) -> bool:
    """Whether labels touching with their margins overlap: horizontal labels only, none once a label is radial, as
    a label is once placed with its rotated box (``oriented_corners``), or before that, an external label that
    ``radial`` placement will place."""

    return not any(
        label.get("oriented_corners") or (radial and not label.get("is_embedded")) for label in labels
    )


def _label_y_bounds(label: CircularLabel, total_len: int, minimum_margin: float) -> tuple[float, float]:
    """Return (min_y, max_y) for label bbox using the same baseline model as rendering."""
    low, low_margin, high, high_margin = _label_y_offsets(
        float(label["middle"]),
        int(total_len),
        float(label["height_px"]),
        float(minimum_margin),
        label.get("is_inner", False) is False,
    )
    start_y = float(label["start_y"])
    return (start_y + low) + low_margin, (start_y + high) + high_margin


@lru_cache(maxsize=65536)
def _label_y_offsets(
    label_middle: float,
    total_len: int,
    label_height: float,
    minimum_margin: float,
    is_outer: bool,
) -> tuple[float, float, float, float]:
    """The baseline model of a label's box: (low, low_margin, high, high_margin).

    The box is ``min_y = (start_y + low) + low_margin`` and ``max_y = (start_y + high) + high_margin``,
    in that order of additions; ``-0.0`` adds nothing. A label's offsets do not depend on its
    position, so the placement loops look them up once per label and step the position (OV-870):
    the step loops of `_legacy_place_labels_on_arc_fc` and `_legacy_improved_label_placement_fc`
    apply them inline, as does `_label_fit_bounds_at`; change them with this rule.
    """
    label_angle = position_turn_angle(label_middle, total_len) % 360.0
    margin_half = 0.5 * minimum_margin
    half = 0.5 * label_height
    full = 1.0 * label_height
    hanging = (-0.0, -0.0, full, margin_half)  # max_y = start_y + height + margin
    middle = (-half, -margin_half, half, margin_half)

    if is_outer:
        if 0 <= label_angle < 10 or not label_angle < 350:  # baseline = text-after-edge
            return (-full, -margin_half, -0.0, -0.0)
        if 170 <= label_angle < 190:  # baseline = hanging
            return (-0.0, -margin_half, full, margin_half)
        return middle  # baseline = middle
    if 0 <= label_angle < 10 or not label_angle < 350:  # baseline = hanging
        return hanging
    return middle  # baseline = middle


def _label_x_bounds(label: CircularLabel, minimum_margin: float) -> tuple[float, float]:
    """Return (min_x, max_x) for label bbox using current text-anchor semantics."""
    start_x = float(label["start_x"])
    right, left = _label_x_offsets(
        float(label["width_px"]), float(minimum_margin), label.get("is_inner", False) is False
    )
    low, low_margin, high, high_margin = right if start_x > 0 else left
    return (start_x + low) + low_margin, (start_x + high) + high_margin


@lru_cache(maxsize=65536)
def _label_x_offsets(
    label_width: float,
    minimum_margin: float,
    is_outer: bool,
) -> tuple[tuple[float, float, float, float], tuple[float, float, float, float]]:
    """The text-anchor model of a label's box: offsets for ``start_x > 0`` and for the other labels.

    Each is (low, low_margin, high, high_margin) as in `_label_y_offsets`: the text runs away
    from the circle's vertical axis (outer labels) or toward it (inner labels).

    Inlined copies of how the offsets are applied (the ``start_x > 0`` side choice, the
    two additions, the `_bounds_overlap` test) live in the step loops of
    `_legacy_place_labels_on_arc_fc`, `_legacy_improved_label_placement_fc` and
    `_label_fit_bounds_at`; change them with this rule. The overlap counts test boxes with `_label_bounds_overlap`, which
    inlines only the interval test.
    """
    margin_half = 0.5 * minimum_margin
    away = (-0.0, -margin_half, label_width, margin_half)  # text from start_x to start_x + width
    toward = (-label_width, -margin_half, -0.0, margin_half)
    return (away, toward) if is_outer else (toward, away)


def _leader_start_meta(label: CircularLabel, total_length: int | None) -> tuple[str, float, float, float, float] | None:
    """
    Return leader anchor metadata as (side, fixed_coord, lower, upper, preferred).

    - side: one of "left", "right", "bottom", "top"
    - fixed_coord: x for left/right, y for bottom/top
    - lower/upper: movable coordinate bounds on the chosen edge
    - preferred: preferred movable coordinate before clamping
    """
    if total_length is None:
        return None
    if "middle_x" not in label or "middle_y" not in label:
        return None
    start_x = float(label.get("start_x", 0.0))
    start_y = float(label.get("start_y", 0.0))
    min_x, max_x = _label_x_bounds(label, minimum_margin=0.0)
    min_y, max_y = _label_y_bounds(label, total_length, minimum_margin=0.0)
    if (max_x - min_x) <= 1e-9 or (max_y - min_y) <= 1e-9:
        return None

    middle_x = float(label["middle_x"])
    middle_y = float(label["middle_y"])

    # Avoid snapping exactly to corners; corner hits look noisy for dense labels.
    corner_inset = 0.75
    y_min_usable = min_y + corner_inset if (max_y - min_y) > (2.0 * corner_inset) else min_y
    y_max_usable = max_y - corner_inset if (max_y - min_y) > (2.0 * corner_inset) else max_y
    x_min_usable = min_x + corner_inset if (max_x - min_x) > (2.0 * corner_inset) else min_x
    x_max_usable = max_x - corner_inset if (max_x - min_x) > (2.0 * corner_inset) else max_x

    # Horizontal labels look cleaner when leaders attach on the feature-facing side.
    # Keep the attachment coordinate biased toward text anchor (`start_x/start_y`)
    # so each leader visually maps back to its own label row.
    anchor_y = float(label.get("start_y", start_y))
    if bool(label.get("is_inner", False)) and abs(start_x) > HEMISPHERE_AXIS_EPS_PX:
        # For inner labels, keep elbow anchors on the radial outer edge of the text bbox.
        # This avoids leaders exiting from the center-facing edge on lower-left / lower-right arcs.
        if start_x < 0:
            return "left", min_x, y_min_usable, y_max_usable, anchor_y
        return "right", max_x, y_min_usable, y_max_usable, anchor_y

    if middle_x >= max_x:
        return "right", max_x, y_min_usable, y_max_usable, anchor_y
    if middle_x <= min_x:
        return "left", min_x, y_min_usable, y_max_usable, anchor_y
    if middle_y >= max_y:
        return "top", max_y, x_min_usable, x_max_usable, middle_x
    if middle_y <= min_y:
        return "bottom", min_y, x_min_usable, x_max_usable, middle_x

    # Fallback (point inside bbox): attach to nearest edge.
    left_d = abs(middle_x - min_x)
    right_d = abs(max_x - middle_x)
    bottom_d = abs(middle_y - min_y)
    top_d = abs(max_y - middle_y)
    best = min((left_d, "left"), (right_d, "right"), (bottom_d, "bottom"), (top_d, "top"))[1]
    if best == "left":
        return "left", min_x, y_min_usable, y_max_usable, middle_y
    if best == "right":
        return "right", max_x, y_min_usable, y_max_usable, middle_y
    if best == "bottom":
        return "bottom", min_y, x_min_usable, x_max_usable, middle_x
    return "top", max_y, x_min_usable, x_max_usable, middle_x


def _leader_start_point(label: CircularLabel, total_length: int | None = None) -> tuple[float, float]:
    """Choose a visually stable leader anchor on the label bbox perimeter."""
    start_x = float(label.get("start_x", 0.0))
    start_y = float(label.get("start_y", 0.0))
    meta = _leader_start_meta(label, total_length)
    if meta is None:
        return start_x, start_y
    side, fixed_coord, lower, upper, preferred = meta
    movable = min(max(float(preferred), float(lower)), float(upper))
    if side in ("left", "right"):
        return fixed_coord, movable
    return movable, fixed_coord


class _LeaderEdgeItem(NamedTuple):
    """One label on a box edge while its leader start is refined (``_leader_start_meta``)."""

    label: CircularLabel
    fixed: float
    lower: float
    upper: float
    preferred: float
    current: float
    order: float


def _leader_start_group_score(group: list[_LeaderEdgeItem], coords: list[float], side: str) -> tuple[int, int, float, float]:
    """Score leader-start coordinates for one edge group."""
    inversion_count = 0
    for idx in range(len(coords)):
        for jdx in range(idx + 1, len(coords)):
            if coords[idx] > (coords[jdx] + 1e-9):
                inversion_count += 1

    close_pairs = 0
    for idx in range(len(coords) - 1):
        if (coords[idx + 1] - coords[idx]) < LEADER_START_PROXIMITY_EPS_PX:
            close_pairs += 1

    leader_sum = 0.0
    preference_deviation = 0.0
    for item, coord in zip(group, coords):
        label = item.label
        if side in ("left", "right"):
            x = float(item.fixed)
            y = float(coord)
        else:
            x = float(coord)
            y = float(item.fixed)
        leader_sum += math.hypot(x - float(label["middle_x"]), y - float(label["middle_y"]))
        preference_deviation += abs(float(coord) - float(item.preferred))

    return inversion_count, close_pairs, leader_sum, preference_deviation


def _fit_monotonic_leader_coords(group: list[_LeaderEdgeItem], min_gap: float) -> list[float] | None:
    """Fit edge coordinates under bounds while enforcing monotonic order."""
    if not group:
        return []

    coords = [min(max(float(item.preferred), float(item.lower)), float(item.upper)) for item in group]

    for _ in range(max(3, len(coords) * 2)):
        changed = False
        for idx in range(1, len(coords)):
            lower_bound = max(float(group[idx].lower), coords[idx - 1] + min_gap)
            if coords[idx] < lower_bound:
                coords[idx] = lower_bound
                changed = True
            if coords[idx] > (float(group[idx].upper) + 1e-9):
                return None

        for idx in range(len(coords) - 2, -1, -1):
            upper_bound = min(float(group[idx].upper), coords[idx + 1] - min_gap)
            if coords[idx] > upper_bound:
                coords[idx] = upper_bound
                changed = True
            if coords[idx] < (float(group[idx].lower) - 1e-9):
                return None

        if not changed:
            break

    for idx, coord in enumerate(coords):
        if coord < (float(group[idx].lower) - 1e-9) or coord > (float(group[idx].upper) + 1e-9):
            return None
        if idx > 0 and coord < (coords[idx - 1] + min_gap - 1e-9):
            return None
    return coords


def _refine_leader_start_points(labels: list[CircularLabel], total_length: int) -> list[CircularLabel]:
    """
    Improve readability by reducing leader-end inversions and excessive crowding.

    The optimization runs per bbox edge and keeps each anchor on the same edge.
    """
    if len(labels) < 2:
        return labels

    edge_groups: dict[str, list[_LeaderEdgeItem]] = {"left": [], "right": [], "bottom": [], "top": []}
    for label in labels:
        meta = _leader_start_meta(label, total_length)
        if meta is None:
            continue
        side, fixed, lower, upper, preferred = meta
        if side not in edge_groups:
            continue
        if side in ("left", "right"):
            current_coord = float(label.get("leader_start_y", label.get("start_y", 0.0)))
            order_coord = float(label.get("middle_y", 0.0))
        else:
            current_coord = float(label.get("leader_start_x", label.get("start_x", 0.0)))
            order_coord = float(label.get("middle_x", 0.0))

        edge_groups[side].append(
            _LeaderEdgeItem(label, fixed, lower, upper, preferred, current_coord, order_coord)
        )

    for side, group in edge_groups.items():
        if len(group) < 2:
            continue
        group.sort(key=lambda item: float(item.order))
        current_coords = [float(item.current) for item in group]
        current_score = _leader_start_group_score(group, current_coords, side)
        best_coords = current_coords
        best_score = current_score

        for min_gap in LEADER_START_ORDER_GAP_CANDIDATES:
            candidate_coords = _fit_monotonic_leader_coords(group, float(min_gap))
            if candidate_coords is None:
                continue
            candidate_score = _leader_start_group_score(group, candidate_coords, side)
            if candidate_score < best_score:
                best_coords = candidate_coords
                best_score = candidate_score

        if best_score >= current_score:
            continue

        for item, coord in zip(group, best_coords):
            label = item.label
            if side in ("left", "right"):
                label["leader_start_x"] = float(item.fixed)
                label["leader_start_y"] = float(coord)
            else:
                label["leader_start_x"] = float(coord)
                label["leader_start_y"] = float(item.fixed)
    return labels


def _optimize_top_bottom_leader_start_points(labels: list[CircularLabel], total_length: int) -> list[CircularLabel]:
    """
    Prefer long-edge midpoint anchors for top/bottom labels when safe.

    Candidate order is:
    1) long-edge midpoint
    2) middle_x projection on the edge (feature-facing)
    3) current anchor (fallback)

    Scoring priority:
    1) local label-leader collisions (minimum)
    2) distance to long-edge midpoint (minimum)
    3) leader length from text middle anchor (minimum)
    """
    if not labels:
        return labels

    # Built on first use and kept current: a label's update below only moves its own leader start.
    rects: list[tuple[float, float, float, float]] | None = None
    segments: list[list[tuple[tuple[float, float], tuple[float, float]]]] | None = None
    for idx, label in enumerate(labels):
        meta = _leader_start_meta(label, total_length)
        if meta is None:
            continue

        side, fixed_coord, lower, upper, _ = meta
        if side not in ("top", "bottom"):
            continue

        lower_bound = float(lower)
        upper_bound = float(upper)
        if upper_bound < lower_bound:
            lower_bound, upper_bound = upper_bound, lower_bound

        midpoint_coord = 0.5 * (lower_bound + upper_bound)
        feature_projection = min(
            max(float(label.get("middle_x", midpoint_coord)), lower_bound),
            upper_bound,
        )
        current_coord = min(
            max(float(label.get("leader_start_x", label.get("start_x", midpoint_coord))), lower_bound),
            upper_bound,
        )

        fixed = float(fixed_coord)
        candidate_coords = [midpoint_coord, feature_projection, current_coord]
        unique_coords: list[float] = []
        for coord in candidate_coords:
            if not any(math.isclose(coord, seen, abs_tol=1e-9) for seen in unique_coords):
                unique_coords.append(coord)

        best_score: tuple[int, float, float] | None = None
        best_coord = current_coord
        if rects is None or segments is None:
            rects, segments = _build_label_leader_collision_geometry(
                labels, total_length, LEADER_LABEL_COLLISION_MARGIN_PX
            )
        for coord in unique_coords:
            candidate_label = label.copy()
            candidate_label["leader_start_x"] = float(coord)
            candidate_label["leader_start_y"] = fixed
            local_collision_count = _count_local_leader_line_collisions(
                labels,
                total_length,
                idx,
                margin_px=LEADER_LABEL_COLLISION_MARGIN_PX,
                candidate=candidate_label,
                rects=rects,
                segments=segments,
            )
            midpoint_distance = abs(float(coord) - midpoint_coord)
            leader_length = math.hypot(
                float(coord) - float(label.get("middle_x", 0.0)),
                fixed - float(label.get("middle_y", 0.0)),
            )
            score = (local_collision_count, midpoint_distance, leader_length)
            if best_score is None or score < best_score:
                best_score = score
                best_coord = float(coord)

        label["leader_start_x"] = float(best_coord)
        label["leader_start_y"] = fixed
        segments[idx] = _leader_segments(label)

    return labels


def _assign_leader_start_points(labels: list[CircularLabel], total_length: int) -> list[CircularLabel]:
    """Populate `leader_start_x/y` used for drawing the first leader segment.

    A contact the local repair chose stays (LP-D52), and its label leaves the edge-group refinement.
    """
    engine_labels: list[CircularLabel] = []
    for label in labels:
        chosen = chosen_contact_end(label, total_length)
        leader_x, leader_y = chosen if chosen is not None else _leader_start_point(label, total_length)
        label["leader_start_x"] = leader_x
        label["leader_start_y"] = leader_y
        if chosen is None:
            engine_labels.append(label)
    _refine_leader_start_points(engine_labels, total_length)
    _optimize_top_bottom_leader_start_points(engine_labels, total_length)
    return labels


def assign_leader_start_points(labels: list[CircularLabel], total_length: int) -> list[CircularLabel]:
    """Public wrapper to (re)compute leader start anchors after label motion."""
    return _assign_leader_start_points(labels, total_length)


def _packer_side_rules(total_length: int, spacing_px: float, *, is_outer: bool, max_crossings: int) -> SideRules:
    """This placement's rules for the order-preserving packer (CP-D04) on one side.

    The boxes are `_label_y_offsets` and the text side of `_label_x_offsets` with no margin, the leader
    starts `_assign_leader_start_points`, and the row gaps the circular label spacing, then the 0.1 px of
    the dense rows (LP-D45 order).
    """

    def box_offsets(label: CircularLabel) -> BoxOffsets:
        top, _, bottom, _ = _label_y_offsets(float(label["middle"]), total_length, float(label["height_px"]), 0.0, is_outer)
        right_text, left_text = _label_x_offsets(float(label["width_px"]), 0.0, is_outer)
        return (top, bottom), (right_text[0], right_text[2]), (left_text[0], left_text[2])

    return SideRules(
        total_length=total_length,
        row_gaps=tuple(sorted({max(float(spacing_px), LEGACY_MIN_ROW_GAP_PX), LEGACY_MIN_ROW_GAP_PX}, reverse=True)),
        max_crossings=max_crossings,
        box_offsets=box_offsets,
        leader_starts=partial(_assign_leader_start_points, total_length=total_length),
        arc_point=_arc_point,
    )


def _arc_point(arc: LabelArc) -> Callable[[float], tuple[float, float]]:
    """The point at an angle on ``arc`` for the packer (radians from 12 o'clock, clockwise): where today's placement
    puts a start at that angle less 90 degrees (``_LabelEllipse.start_at``)."""

    ellipse = _LabelEllipse.on_arc(arc, 0)

    def point(psi: float) -> tuple[float, float]:
        return ellipse.start_at(math.degrees(psi) - 90.0, 0.0)

    return point


def _leader_length_px(label: CircularLabel, total_length: int | None = None) -> float:
    """Return leader length from label middle anchor to chosen label-side leader anchor."""
    if "middle_x" not in label or "middle_y" not in label:
        return 0.0
    leader_start_x, leader_start_y = _leader_start_point(label, total_length)
    return math.hypot(
        leader_start_x - float(label["middle_x"]),
        leader_start_y - float(label["middle_y"]),
    )


def _leader_distance_score(labels: list[CircularLabel], total_length: int | None = None) -> tuple[float, float]:
    """Return (sum_length, max_length) for leader segments."""
    if not labels:
        return 0.0, 0.0
    leader_lengths = [_leader_length_px(label, total_length) for label in labels]
    return sum(leader_lengths), max(leader_lengths)


def _label_bbox_rect(label: CircularLabel, total_length: int, margin_px: float) -> tuple[float, float, float, float]:
    """Return label bbox rectangle as (min_x, min_y, max_x, max_y)."""
    min_x, max_x = _label_x_bounds(label, minimum_margin=float(margin_px))
    min_y, max_y = _label_y_bounds(label, total_length, minimum_margin=float(margin_px))
    return min_x, min_y, max_x, max_y


def _leader_segments(label: CircularLabel) -> list[tuple[tuple[float, float], tuple[float, float]]]:
    """Return two leader segments drawn for non-embedded circular labels."""
    middle_x = float(label.get("middle_x", 0.0))
    middle_y = float(label.get("middle_y", 0.0))
    leader_start_x = float(label.get("leader_start_x", label.get("start_x", 0.0)))
    leader_start_y = float(label.get("leader_start_y", label.get("start_y", 0.0)))
    feature_anchor_x = float(label.get("feature_anchor_x", label.get("feature_middle_x", 0.0)))
    feature_anchor_y = float(label.get("feature_anchor_y", label.get("feature_middle_y", 0.0)))
    middle_point = (middle_x, middle_y)
    return [
        (middle_point, (leader_start_x, leader_start_y)),
        (middle_point, (feature_anchor_x, feature_anchor_y)),
    ]


def _primary_leader_segment(label: CircularLabel) -> tuple[tuple[float, float], tuple[float, float]]:
    """Return the primary leader segment (middle -> leader-start) for line-cross checks."""
    middle_x = float(label.get("middle_x", 0.0))
    middle_y = float(label.get("middle_y", 0.0))
    leader_start_x = float(label.get("leader_start_x", label.get("start_x", 0.0)))
    leader_start_y = float(label.get("leader_start_y", label.get("start_y", 0.0)))
    return ((middle_x, middle_y), (leader_start_x, leader_start_y))


def _build_label_leader_collision_geometry(
    labels: list[CircularLabel],
    total_length: int,
    margin_px: float,
) -> tuple[
    list[tuple[float, float, float, float]],
    list[list[tuple[tuple[float, float], tuple[float, float]]]],
]:
    """Precompute per-label rectangles and leader segments used by collision checks."""
    rects = [_label_bbox_rect(label, total_length, margin_px=margin_px) for label in labels]
    segments = [_leader_segments(label) for label in labels]
    return rects, segments


def _build_primary_leader_segments(
    labels: list[CircularLabel],
) -> list[tuple[tuple[float, float], tuple[float, float]]]:
    """Precompute primary leader segments used by line-cross checks."""
    return [_primary_leader_segment(label) for label in labels]


def _segments_properly_intersect(
    seg_a: tuple[tuple[float, float], tuple[float, float]],
    seg_b: tuple[tuple[float, float], tuple[float, float]],
) -> bool:
    """
    Return True when two segments intersect, including endpoint and boundary touch.
    """
    (ax1, ay1), (ax2, ay2) = seg_a
    (bx1, by1), (bx2, by2) = seg_b
    eps = 1e-9
    # Segments whose bounding boxes lie more than 1e-6 px apart neither cross nor touch within eps.
    if (
        (ax1 if ax1 > ax2 else ax2) < (bx1 if bx1 < bx2 else bx2) - 1e-6
        or (bx1 if bx1 > bx2 else bx2) < (ax1 if ax1 < ax2 else ax2) - 1e-6
        or (ay1 if ay1 > ay2 else ay2) < (by1 if by1 < by2 else by2) - 1e-6
        or (by1 if by1 > by2 else by2) < (ay1 if ay1 < ay2 else ay2) - 1e-6
    ):
        return False

    def _on_segment(px: float, py: float, qx: float, qy: float, rx: float, ry: float) -> bool:
        return (
            (min(px, rx) - eps) <= qx <= (max(px, rx) + eps)
            and (min(py, ry) - eps) <= qy <= (max(py, ry) + eps)
        )

    # Orientations of each end against the other segment, inlined (OV-870).
    o1 = ((ax2 - ax1) * (by1 - ay1)) - ((ay2 - ay1) * (bx1 - ax1))
    o2 = ((ax2 - ax1) * (by2 - ay1)) - ((ay2 - ay1) * (bx2 - ax1))
    o3 = ((bx2 - bx1) * (ay1 - by1)) - ((by2 - by1) * (ax1 - bx1))
    o4 = ((bx2 - bx1) * (ay2 - by1)) - ((by2 - by1) * (ax2 - bx1))

    if ((o1 > eps and o2 < -eps) or (o1 < -eps and o2 > eps)) and (
        (o3 > eps and o4 < -eps) or (o3 < -eps and o4 > eps)
    ):
        return True
    if abs(o1) <= eps and _on_segment(ax1, ay1, bx1, by1, ax2, ay2):
        return True
    if abs(o2) <= eps and _on_segment(ax1, ay1, bx2, by2, ax2, ay2):
        return True
    if abs(o3) <= eps and _on_segment(bx1, by1, ax1, ay1, bx2, by2):
        return True
    if abs(o4) <= eps and _on_segment(bx1, by1, ax2, ay2, bx2, by2):
        return True
    return False


def _count_leader_line_intersections(
    labels: list[CircularLabel],
    *,
    primary_segments: list[tuple[tuple[float, float], tuple[float, float]]] | None = None,
) -> int:
    """Count intersections between primary leader segments."""
    if primary_segments is None:
        primary_segments = _build_primary_leader_segments(labels)
    intersection_count = 0
    for idx, jdx in touching_aabb_pairs([bounding_aabb(segment, 1.0) for segment in primary_segments]):
        if _segments_properly_intersect(primary_segments[idx], primary_segments[jdx]):
            intersection_count += 1
    return intersection_count


def _count_local_leader_line_intersections(
    labels: list[CircularLabel],
    idx: int,
    *,
    candidate: CircularLabel | None = None,
    primary_segments: list[tuple[tuple[float, float], tuple[float, float]]] | None = None,
    candidate_segment: tuple[tuple[float, float], tuple[float, float]] | None = None,
    peers: list[int] | None = None,
    cap: int | None = None,
) -> int:
    """Count primary leader-line intersections involving one label.

    `peers` limits the scan to labels that can touch it; `cap` stops counting once the count exceeds it.
    """
    if idx < 0 or idx >= len(labels):
        return 0
    if primary_segments is None:
        primary_segments = _build_primary_leader_segments(labels)
    if candidate_segment is not None:
        target_segment = candidate_segment
    elif candidate is not None:
        target_segment = _primary_leader_segment(candidate)
    else:
        target_segment = primary_segments[idx]
    intersection_count = 0
    for peer_idx in range(len(primary_segments)) if peers is None else peers:
        if peer_idx == idx:
            continue
        if _segments_properly_intersect(target_segment, primary_segments[peer_idx]):
            intersection_count += 1
            if cap is not None and intersection_count > cap:
                break
    return intersection_count


def _segment_intersects_rect_interior(
    p1: tuple[float, float],
    p2: tuple[float, float],
    rect: tuple[float, float, float, float],
) -> bool:
    """
    Return True when a segment intersects the rectangle interior.

    Boundary-only touches are treated as non-overlaps.
    """
    return _segments_through_rect_interior(((p1, p2),), rect) > 0


def _segments_through_rect_interior(
    segments: Iterable[tuple[tuple[float, float], tuple[float, float]]],
    rect: tuple[float, float, float, float],
) -> int:
    """How many of `segments` intersect the rectangle interior; boundary-only touches do not count.

    One call per segment list: the collision counts test about 0.6 M segments per search (OV-870).
    """
    min_x, min_y, max_x, max_y = map(float, rect)
    if max_x <= min_x or max_y <= min_y:
        return 0
    eps = 1e-9
    count = 0
    for p1, p2 in segments:
        x1, y1 = float(p1[0]), float(p1[1])
        x2, y2 = float(p2[0]), float(p2[1])
        # A segment on one side of the rectangle has no interior point.
        if (
            (x1 <= min_x and x2 <= min_x)
            or (x1 >= max_x and x2 >= max_x)
            or (y1 <= min_y and y2 <= min_y)
            or (y1 >= max_y and y2 >= max_y)
        ):
            continue

        dx = x2 - x1
        dy = y2 - y1
        p_vals = (-dx, dx, -dy, dy)
        q_vals = (x1 - min_x, max_x - x1, y1 - min_y, max_y - y1)

        t_enter = 0.0
        t_exit = 1.0
        missed = False
        for p_val, q_val in zip(p_vals, q_vals):
            if abs(p_val) <= eps:
                if q_val < 0.0:
                    missed = True
                    break
                continue
            t_hit = q_val / p_val
            if p_val < 0.0:
                t_enter = max(t_enter, t_hit)
            else:
                t_exit = min(t_exit, t_hit)
            if t_enter > t_exit:
                missed = True
                break
        if missed:
            continue

        clipped_start = max(0.0, t_enter)
        clipped_end = min(1.0, t_exit)
        if clipped_end <= (clipped_start + eps):
            continue

        t_mid = 0.5 * (clipped_start + clipped_end)
        x_mid = x1 + (dx * t_mid)
        y_mid = y1 + (dy * t_mid)
        if (min_x + eps) < x_mid < (max_x - eps) and (min_y + eps) < y_mid < (max_y - eps):
            count += 1
    return count


def _count_label_leader_line_collisions(
    labels: list[CircularLabel],
    total_length: int,
    margin_px: float,
    *,
    rects: list[tuple[float, float, float, float]] | None = None,
    segments: list[list[tuple[tuple[float, float], tuple[float, float]]]] | None = None,
) -> int:
    """Count segment-vs-label collisions for all label pairs."""
    if rects is None or segments is None:
        rects, segments = _build_label_leader_collision_geometry(labels, total_length, margin_px)
    collision_count = 0
    boxes = [
        bounding_aabb(
            [(rect[0], rect[1]), (rect[2], rect[3]), *(point for segment in label_segments for point in segment)],
            1.0,
        )
        for rect, label_segments in zip(rects, segments)
    ]
    for idx, jdx in touching_aabb_pairs(boxes):
        collision_count += _segments_through_rect_interior(segments[idx], rects[jdx])
        collision_count += _segments_through_rect_interior(segments[jdx], rects[idx])
    return collision_count


def _count_local_leader_line_collisions(
    labels: list[CircularLabel],
    total_length: int,
    idx: int,
    margin_px: float,
    *,
    candidate: CircularLabel | None = None,
    rects: list[tuple[float, float, float, float]] | None = None,
    segments: list[list[tuple[tuple[float, float], tuple[float, float]]]] | None = None,
    candidate_rect: tuple[float, float, float, float] | None = None,
    candidate_segments: list[tuple[tuple[float, float], tuple[float, float]]] | None = None,
    peers: list[int] | None = None,
    cap: int | None = None,
) -> int:
    """Count collisions involving one label (optionally with a candidate geometry).

    `peers` limits the scan to labels that can touch it; `cap` stops counting once the count exceeds it.
    """
    if idx < 0 or idx >= len(labels):
        return 0
    if rects is None or segments is None:
        rects, segments = _build_label_leader_collision_geometry(labels, total_length, margin_px)
    if candidate_rect is not None:
        target_rect = candidate_rect
    elif candidate is not None:
        target_rect = _label_bbox_rect(candidate, total_length, margin_px=margin_px)
    else:
        target_rect = rects[idx]

    if candidate_segments is not None:
        target_segments = candidate_segments
    elif candidate is not None:
        target_segments = _leader_segments(candidate)
    else:
        target_segments = segments[idx]
    collision_count = 0

    for peer_idx in range(len(segments)) if peers is None else peers:
        if peer_idx == idx:
            continue
        collision_count += _segments_through_rect_interior(target_segments, rects[peer_idx])
        collision_count += _segments_through_rect_interior(segments[peer_idx], target_rect)
        if cap is not None and collision_count > cap:
            break
    return collision_count


def _reach_pad(margin_bound_px: float) -> float:
    """Pad of a reach box for predicates whose margins are at most `margin_bound_px`.

    A bbox at margin m grows by m/2 on each side; the pad covers half the bound (at least
    1 px, the plain predicates' margin) plus 1 px that keeps disjoint reach boxes strictly apart.
    """
    return 0.5 * max(margin_bound_px, 1.0) + 1.0


def _label_reach_pad(labels: list[CircularLabel], *, extra_margin_px: float = 0.0) -> float:
    """Reach pad covering the bbox-overlap and leader predicates of these labels.

    The min-gap margin of a pair never exceeds the largest single-label min gap plus
    RESOLVE_OVERLAP_MARGIN_EXTRA_PX; `extra_margin_px` covers a caller's collision rect margin.
    """
    gap_bound = (
        max((minimum_bbox_gap_px(label, label) for label in labels), default=0.0)
        + RESOLVE_OVERLAP_MARGIN_EXTRA_PX
    )
    return _reach_pad(max(gap_bound, float(extra_margin_px)))


def _label_reach_box(
    label: CircularLabel,
    pad: float,
    *,
    anchors: Sequence[tuple[float, float]] | None = None,
    points: Sequence[tuple[float, float]] = (),
) -> Aabb | None:
    """Return a box holding the label's bbox anchored at each of `anchors`, and `points`.

    A label's bbox at margin m lies within width_px and height_px (plus m/2) of its anchor
    (start_x, start_y) whatever its text anchor and baseline, so full sizes padded by `pad`
    (see `_reach_pad`) hold it. `anchors` defaults to where the label is. ``None``: unknown
    extent (a non-finite coordinate), which touches every box.
    """
    if anchors is None:
        anchors = [(float(label["start_x"]), float(label["start_y"]))]
    box = bounding_aabb(anchors, float(label["width_px"]) + pad, float(label["height_px"]) + pad)
    if box is None or not points:
        return box
    point_box = bounding_aabb(points, pad)
    return None if point_box is None else union_aabbs((box, point_box))


OverlapMargins: TypeAlias = tuple[float, float]
"""The (x, y) margins at which a pair of labels is tested."""
LabelBounds: TypeAlias = tuple[float, float, float, float]
"""A label's box at given margins: (min_x, max_x, min_y, max_y)."""
PLAIN_OVERLAP_MARGINS: OverlapMargins = (LABEL_FIT_X_MARGIN_PX, LABEL_FIT_Y_MARGIN_PX)
"""The plain overlap test's margins (x, y): the fit box's margins, which the capacity check also reads."""


def _min_gap_margins(gap_px: float) -> OverlapMargins:
    """The margins of the min-gap overlap test for a pair whose minimum gap is `gap_px`: the gap on both axes."""
    return gap_px, gap_px


def _overlap_margins(label_a: CircularLabel, label_b: CircularLabel, *, use_min_gap: bool) -> OverlapMargins:
    """The margins at which `label_a` and `label_b` are tested: their min gap, or the plain margins."""
    if use_min_gap:
        return _min_gap_margins(minimum_bbox_gap_px(label_a, label_b))
    return PLAIN_OVERLAP_MARGINS


def _label_bounds(label: CircularLabel, total_length: int, margins: OverlapMargins) -> LabelBounds:
    """The label's box at `margins` (`_label_x_bounds` and `_label_y_bounds`)."""
    return (*_label_x_bounds(label, margins[0]), *_label_y_bounds(label, total_length, margins[1]))


def _label_bounds_overlap(bounds_a: LabelBounds, bounds_b: LabelBounds) -> bool:
    """Whether two label boxes overlap; touching counts: `_labels_overlap_at` on boxes taken beforehand.

    Twin of `_labels_overlap_at`, kept for speed (OV-870): the counts that keep boxes across pairs
    test them here, with `_bounds_overlap` inlined on x and then on y. Change both together;
    `test_circular_label_bounds_test_equals_the_pair_test` compares them.
    """
    min_xa, max_xa, min_ya, max_ya = bounds_a
    min_xb, max_xb, min_yb, max_yb = bounds_b
    return (max_xa >= min_xb if min_xa < min_xb else max_xb >= min_xa) and (
        max_ya >= min_yb if min_ya < min_yb else max_yb >= min_ya
    )


def _labels_overlap_at(
    label_a: CircularLabel, label_b: CircularLabel, total_length: int, margins: OverlapMargins
) -> bool:
    """Whether the boxes of two labels at `margins` overlap: on x (`x_overlap`), then on y (`y_overlap`)."""
    x_margin, y_margin = margins
    return x_overlap(label_a, label_b, minimum_margin=x_margin) and y_overlap(
        label_a, label_b, total_length, y_margin
    )


def _labels_overlap(label_a: CircularLabel, label_b: CircularLabel, total_length: int, *, use_min_gap: bool) -> bool:
    """Return whether two label bboxes overlap, at their min gap or at the plain margins."""
    return _labels_overlap_at(
        label_a, label_b, total_length, _overlap_margins(label_a, label_b, use_min_gap=use_min_gap)
    )


def _count_local_label_overlaps(
    labels: list[CircularLabel],
    total_length: int,
    label_idx: int,
    candidate_label: CircularLabel,
    *,
    use_min_gap: bool,
    peers: Iterable[int] | None = None,
    cap: int | None = None,
    peer_bounds: dict[tuple[int, float, float], tuple[float, float, float, float]] | None = None,
) -> int:
    """Count the labels (except `label_idx`) that `candidate_label` overlaps.

    `peers` limits the scan to labels that can touch it; `cap` stops counting once the count exceeds it.
    `peer_bounds` keeps the other labels' bounds by (index, x margin, y margin) across calls while
    they do not move.
    """
    overlap_count = 0
    # `_labels_overlap(candidate_label, other)` with the candidate's bounds taken once per margin.
    candidate_bounds: dict[OverlapMargins, LabelBounds] = {}
    plain_margins = None if use_min_gap else _overlap_margins(candidate_label, candidate_label, use_min_gap=False)
    for other_idx in range(len(labels)) if peers is None else peers:
        if other_idx == label_idx:
            continue
        other = labels[other_idx]
        margins = plain_margins or _overlap_margins(candidate_label, other, use_min_gap=True)
        bounds = candidate_bounds.get(margins)
        if bounds is None:
            bounds = candidate_bounds[margins] = _label_bounds(candidate_label, total_length, margins)
        if peer_bounds is None:
            other_bounds = _label_bounds(other, total_length, margins)
        else:
            other_key = (other_idx, *margins)
            kept = peer_bounds.get(other_key)
            if kept is None:
                kept = peer_bounds[other_key] = _label_bounds(other, total_length, margins)
            other_bounds = kept
        if _label_bounds_overlap(bounds, other_bounds):
            overlap_count += 1
            if cap is not None and overlap_count > cap:
                break
    return overlap_count


def _label_positions(labels: Sequence[CircularLabel]) -> tuple[tuple[float, float], ...]:
    """Where the labels are: their (start_x, start_y), the key of results that depend only on positions."""
    return tuple((label["start_x"], label["start_y"]) for label in labels)


class _SettledEvaluations:
    """Which label evaluations of a placement pass can move something (a skipped one would move nothing again).

    A label's evaluation reads only the labels of its window (``windows[idx]``, which holds the
    label itself). Each move is counted; an evaluation is needed while a label of its window has
    moved since the label was last evaluated.
    """

    def __init__(self, windows: list[list[int]]) -> None:
        self._windows = windows
        self._changed_at = [0 for _ in windows]
        self._evaluated_at = [-1 for _ in windows]
        self._moves = 0

    def moved(self, label_indexes: Iterable[int]) -> None:
        """One move changed these labels."""
        self._moves += 1
        for label_idx in label_indexes:
            self._changed_at[label_idx] = self._moves

    def needs_evaluation(self, label_idx: int) -> bool:
        """Whether evaluating `label_idx` can move it; if so, it counts as evaluated now."""
        changed_at = self._changed_at
        if self._evaluated_at[label_idx] >= max(changed_at[peer] for peer in self._windows[label_idx]):
            return False
        self._evaluated_at[label_idx] = self._moves
        return True


class _LabelPeers:
    """The labels a box can touch, by the labels' reach boxes at `pad` (see `_reach_pad`), kept as labels move.

    A predicate whose margins the pad covers is false for two labels whose reach boxes do not
    touch, so a count over `near` equals the count over every label.
    """

    def __init__(self, pad: float, bucket_size: float) -> None:
        self.pad = pad
        self._index = TouchingAabbIndex(bucket_size)

    @classmethod
    def of(cls, labels: Iterable[CircularLabel], pad: float) -> _LabelPeers:
        boxes = [_label_reach_box(label, pad) for label in labels]
        peers = cls(pad, grid_bucket_size([box for box in boxes if box is not None], 0.0))
        for box in boxes:
            peers._index.append(box)
        return peers

    @classmethod
    def empty(cls, labels: Iterable[CircularLabel], pad: float) -> _LabelPeers:
        """No labels yet, in a grid sized for `labels`."""
        boxes = (_label_reach_box(label, pad, anchors=[(0.0, 0.0)]) for label in labels)
        return cls(pad, grid_bucket_size([box for box in boxes if box is not None], 0.0))

    def box(self, label: CircularLabel) -> Aabb | None:
        """The reach box of `label` where it is."""
        return _label_reach_box(label, self.pad)

    def kept_box(self, idx: int) -> Aabb | None:
        """The reach box of label `idx` where it was when added or last moved."""
        return self._index.boxes[idx]

    def add(self, label: CircularLabel) -> None:
        """Append `label` as the next index."""
        self._index.append(self.box(label))

    def move(self, idx: int, label: CircularLabel) -> None:
        """Label `idx` is now `label` (it moved)."""
        self._index.replace(idx, self.box(label))

    def near(self, box: Aabb | None, *, skip: int | None = None) -> list[int]:
        """The indexes, in order, whose reach boxes touch `box` (an unknown box touches every label)."""
        return self._index.touching(box, skip=skip)


class _MovedLabelOverlaps:
    """Count the overlapping pairs of a label set after some labels move, from the pairs before.

    Only pairs with a moved label can change. `overlaps(label_i, label_j, i, j)` (i < j) is the pair
    predicate; it must be false for labels whose reach boxes at `reach_pad` (see `_reach_pad`) do
    not touch, so the peers of a moved label come from the reach boxes.
    """

    def __init__(
        self,
        labels: Sequence[CircularLabel],
        overlapping_pairs: Iterable[tuple[int, int]],
        overlaps: Callable[[CircularLabel, CircularLabel, int, int], bool],
        reach_pad: float,
    ) -> None:
        self._labels = labels
        self._overlaps = overlaps
        self._partners: list[list[int]] = [[] for _ in labels]
        self.count = 0
        for idx, jdx in overlapping_pairs:
            self._partners[idx].append(jdx)
            self._partners[jdx].append(idx)
            self.count += 1
        self._peers = _LabelPeers.of(labels, reach_pad)

    def count_after_move(self, moved: Mapping[int, CircularLabel], cap: int | None = None) -> int:
        """Overlapping pairs once each label `idx` in `moved` is replaced by `moved[idx]`.

        With `cap` the count may stop once it exceeds `cap`: exact up to `cap`, above it otherwise.
        """
        total = self.count
        for idx in moved:
            for partner in self._partners[idx]:
                if partner not in moved or partner > idx:
                    total -= 1
        if cap is not None and total > cap:
            return total
        labels = self._labels
        overlaps = self._overlaps
        moved_ids = sorted(moved)
        moved_boxes = [self._peers.box(moved[idx]) for idx in moved_ids]
        for position, idx in enumerate(moved_ids):
            label = moved[idx]
            box = moved_boxes[position]
            for peer in self._peers.near(box):
                if peer in moved:
                    continue
                if overlaps(labels[peer], label, peer, idx) if peer < idx else overlaps(label, labels[peer], idx, peer):
                    total += 1
                    if cap is not None and total > cap:
                        return total
            for later in range(position + 1, len(moved_ids)):
                peer = moved_ids[later]
                if touching_aabb_indices(moved_boxes, box, candidates=(later,)) and overlaps(
                    label, moved[peer], idx, peer
                ):
                    total += 1
                    if cap is not None and total > cap:
                        return total
        return total


_LeaderSegment: TypeAlias = tuple[tuple[float, float], tuple[float, float]]
"""A leader segment: (from, to) points."""
_LeaderRect: TypeAlias = tuple[float, float, float, float]
"""A label's text rectangle at the collision margin: (min_x, min_y, max_x, max_y)."""
_LeaderMoveKind: TypeAlias = tuple[int, float]
"""How a candidate moves a label: (0, angle offset in degrees) or (1, outward shift in px).

Any angular shift ranks before a radial one."""
_LeaderPosition: TypeAlias = tuple[_LeaderMoveKind, float, float, float]
"""A candidate place of a label: its move, unwrapped angle, start_x and start_y."""
_LeaderScore: TypeAlias = tuple[int, int, int, _LeaderMoveKind, float]
"""How a label place ranks, smallest first: crossings, collisions, min-gap overlaps, move, leader length."""


class _LeaderCollisionGeometry(NamedTuple):
    """The collision geometry of a label set, by label index: text rectangles at the margin, both leader segments, and
    the primary leader segment."""

    rects: list[_LeaderRect]
    segments: list[list[_LeaderSegment]]
    primary_segments: list[_LeaderSegment]

    @classmethod
    def of(cls, labels: list[CircularLabel], total_length: int, margin_px: float) -> _LeaderCollisionGeometry:
        rects, segments = _build_label_leader_collision_geometry(labels, total_length, margin_px)
        return cls(rects, segments, _build_primary_leader_segments(labels))

    def is_clear(self, labels: list[CircularLabel], total_length: int, margin_px: float) -> bool:
        """No leader passes through another label's text and no two primary leaders cross."""
        return (
            _count_label_leader_line_collisions(
                labels, total_length, margin_px=margin_px, rects=self.rects, segments=self.segments
            )
            == 0
            and _count_leader_line_intersections(labels, primary_segments=self.primary_segments) == 0
        )


class _LeaderReachIndexes:
    """The reach boxes of a label set at `pad` (see `_reach_pad`) in three grids, kept as labels move.

    `text` holds the text boxes (bbox overlaps), `crossing` the primary leaders (leader crossings), and
    `collision` the text with both leaders (leader collisions). Each predicate of the leader collision pass
    is false for two labels whose boxes of its grid do not touch, so a count over the touching labels
    equals the count over every label (output-preserving peer pruning).
    """

    __slots__ = ("_labels", "_geometry", "pad", "text", "crossing", "collision")

    def __init__(self, labels: list[CircularLabel], geometry: _LeaderCollisionGeometry, pad: float) -> None:
        self._labels = labels
        self._geometry = geometry
        self.pad = pad
        boxes = [self._boxes(idx) for idx in range(len(labels))]
        # The peer lookups look only at the boxes in grid buckets near the query.
        self.text, self.crossing, self.collision = (
            TouchingAabbIndex.of([label_boxes[family] for label_boxes in boxes]) for family in range(3)
        )

    def _boxes(self, idx: int) -> tuple[Aabb | None, Aabb | None, Aabb | None]:
        """Reach boxes of the text, the primary leader, and the text with both leaders of label `idx`."""
        label = self._labels[idx]
        rect = self._geometry.rects[idx]
        pad = self.pad
        return (
            _label_reach_box(label, pad),
            bounding_aabb(self._geometry.primary_segments[idx], pad),
            _label_reach_box(
                label,
                pad,
                points=[
                    (rect[0], rect[1]),
                    (rect[2], rect[3]),
                    *(point for segment in self._geometry.segments[idx] for point in segment),
                    *self._geometry.primary_segments[idx],
                ],
            ),
        )

    def moved(self, idx: int) -> None:
        """Label `idx` and its geometry moved."""
        for index, box in zip((self.text, self.crossing, self.collision), self._boxes(idx)):
            index.replace(idx, box)

    @staticmethod
    def peers(index: TouchingAabbIndex, idx: int) -> list[int]:
        """The other labels whose boxes in `index` touch the box of label `idx`."""
        return index.touching(index.boxes[idx], skip=idx)

    def sweep_peers(
        self, label: CircularLabel, idx: int, sweep_points: list[tuple[float, float]]
    ) -> tuple[list[int], list[int], list[int]]:
        """The other labels that `label` (index `idx`) can touch at any of `sweep_points`: by text, crossing, collision.

        The leaders run from the label to its middle point and on to its feature anchor, which do not move.
        """
        middle_point, feature_anchor_point = _leader_segments(label)[1]
        pad = self.pad
        return (
            self.text.touching(_label_reach_box(label, pad, anchors=sweep_points), skip=idx),
            self.crossing.touching(
                _label_reach_box(label, pad, anchors=sweep_points, points=[middle_point]), skip=idx
            ),
            self.collision.touching(
                _label_reach_box(label, pad, anchors=sweep_points, points=[middle_point, feature_anchor_point]),
                skip=idx,
            ),
        )


class _LeaderMove(NamedTuple):
    """The best place found for a label, its geometry, and the overlap totals of the label set once it moves there."""

    score: _LeaderScore
    candidate: CircularLabel
    rect: _LeaderRect
    segments: list[_LeaderSegment]
    primary_segment: _LeaderSegment
    angle: float
    plain_total: int
    min_gap_total: int


class _LeaderPlace(NamedTuple):
    """A label at a candidate place: the moved copy, its text rectangle at the margin, and its leader segments."""

    candidate: CircularLabel
    rect: _LeaderRect
    segments: list[_LeaderSegment]
    primary_segment: _LeaderSegment

    @classmethod
    def of(cls, label: CircularLabel, position: _LeaderPosition, total_length: int, margin_px: float) -> _LeaderPlace:
        _, candidate_angle, candidate_x, candidate_y = position
        candidate = label.copy()
        candidate["start_x"] = float(candidate_x)
        candidate["start_y"] = float(candidate_y)
        candidate["angle_unwrapped"] = float(candidate_angle)
        leader_start_x, leader_start_y = _leader_start_point(candidate, total_length)
        candidate["leader_start_x"] = float(leader_start_x)
        candidate["leader_start_y"] = float(leader_start_y)
        return cls(
            candidate,
            _label_bbox_rect(candidate, total_length, margin_px=margin_px),
            _leader_segments(candidate),
            _primary_leader_segment(candidate),
        )


class _LeaderStep(NamedTuple):
    """What one turn of the leader collision pass moves: each label index with its new place, and the overlap totals
    of the label set once they are there."""

    moves: tuple[tuple[int, _LeaderMove], ...]
    plain_total: int
    min_gap_total: int


def _leader_move_distance(label: CircularLabel, x: float, y: float) -> float:
    """How far a move takes a label on the page: from its start point to (`x`, `y`)."""
    return math.hypot(float(x) - float(label.get("start_x", 0.0)), float(y) - float(label.get("start_y", 0.0)))


def _text_gap(first: CircularLabel, second: CircularLabel, total_length: int) -> float:
    """The distance between the text boxes of two labels; 0 when they touch or overlap."""
    a = _label_bbox_rect(first, total_length, margin_px=0.0)
    b = _label_bbox_rect(second, total_length, margin_px=0.0)
    return math.hypot(max(0.0, a[0] - b[2], b[0] - a[2]), max(0.0, a[1] - b[3], b[1] - a[3]))


def _nearest_first(
    label: CircularLabel, placed: tuple[list[list[_LeaderPosition]], list[_LeaderPosition]]
) -> list[_LeaderPosition]:
    """The angular and radial places of `_LeaderCollisionPass._places` for `label`, nearest first by
    `_leader_move_distance`."""
    step_positions, radial_positions = placed
    return sorted(
        (*(item for positions in step_positions for item in positions), *radial_positions),
        key=lambda item: _leader_move_distance(label, item[2], item[3]),
    )


@dataclass(frozen=True, slots=True)
class _LeaderShiftSettings:
    """The settings of the leader collision repair, normalized: collision margin, angle step, steps, order gap."""

    margin_px: float
    step_deg: float
    max_steps: int
    min_order_gap_deg: float


def _leader_shift_positions(
    current_angle: float,
    bounds: tuple[float, float],
    radius: float,
    start_x: float,
    settings: _LeaderShiftSettings,
) -> list[list[_LeaderPosition]]:
    """The angular candidate places of a label, per step and in search order (+ then -), within its order bounds.

    A label on one side of the vertical axis stays on that side.
    """
    inner_lower, inner_upper = _inner_order_bounds(bounds)
    current_half = _current_half_from_x(start_x, axis_eps_px=HEMISPHERE_AXIS_EPS_PX)
    step_deg = settings.step_deg
    step_positions: list[list[_LeaderPosition]] = []
    for step_idx in range(1, settings.max_steps + 1):
        angle_offset = step_idx * step_deg
        positions: list[_LeaderPosition] = []
        for direction in (1.0, -1.0):
            candidate_angle = current_angle + (direction * angle_offset)
            if candidate_angle <= inner_lower or candidate_angle >= inner_upper:
                continue

            candidate_x, candidate_y = circle_point(radius, candidate_angle)
            if current_half != 0 and _current_half_from_x(
                candidate_x, axis_eps_px=HEMISPHERE_AXIS_EPS_PX
            ) != current_half:
                continue
            positions.append(((0, angle_offset), candidate_angle, candidate_x, candidate_y))
        step_positions.append(positions)
    return step_positions


def _leader_radial_positions(
    label: CircularLabel, current_angle: float, start_x: float, start_y: float, radius: float
) -> list[_LeaderPosition]:
    """The radial candidate places of an outer label: the same angle, further out (OV-1823).

    An angular shift cannot clear a label that sits across a neighbour's radial leader between the
    neighbour's feature and text. An inner label has none.
    """
    if label.get("is_inner", False) is not False:
        return []
    max_shift_px = LEADER_LABEL_MAX_RADIAL_SHIFT_HEIGHTS * float(label["height_px"])
    radial_steps = int(max_shift_px / LEADER_LABEL_RADIAL_STEP_PX)
    radial_positions: list[_LeaderPosition] = []
    for step_idx in range(1, radial_steps + 1):
        shift_px = step_idx * LEADER_LABEL_RADIAL_STEP_PX
        scale = (radius + shift_px) / radius
        radial_positions.append(((1, shift_px), current_angle, start_x * scale, start_y * scale))
    return radial_positions


@dataclass(frozen=True, slots=True)
class _LeaderCandidateSearch:
    """The candidate places of one label, judged against where it is: the accept/reject chain and the score.

    `line_count` and `collision_count` are the label's crossings and collisions where it is; the overlap
    counts are its own (`*_for_label`) and the label set's (`*_total`); the peers come from
    `_LeaderReachIndexes.sweep_peers`.
    """

    labels: list[CircularLabel]
    total_length: int
    margin_px: float
    geometry: _LeaderCollisionGeometry
    label_idx: int
    line_count: int
    collision_count: int
    plain_for_label: int
    min_gap_for_label: int
    plain_total: int
    min_gap_total: int
    text_peers: list[int]
    crossing_peers: list[int]
    collision_peers: list[int]

    def best(
        self,
        step_positions: list[list[_LeaderPosition]],
        radial_positions: list[_LeaderPosition],
        current_score: _LeaderScore,
    ) -> _LeaderMove | None:
        """The candidate that ranks below `current_score` and every other candidate, or None."""
        best_score = current_score
        best: _LeaderMove | None = None
        for positions in (*step_positions, radial_positions):
            if positions is radial_positions and best_score[1] == 0:
                break  # an angular shift (or none) clears every leader collision of this label
            for position in positions:
                found = self._judge(position, best_score)
                if found is not None:
                    best_score = found.score
                    best = found

            if best_score[0] == 0 and best_score[1] == 0 and best_score[2] == 0:
                break
        return best

    def _judge(self, position: _LeaderPosition, best_score: _LeaderScore) -> _LeaderMove | None:
        """The label at `position`, if it adds no overlap and ranks below `best_score`; otherwise None."""
        move, candidate_angle = position[0], position[1]
        labels = self.labels
        total_length = self.total_length
        label_idx = self.label_idx
        margin_px = self.margin_px
        geometry = self.geometry
        candidate, candidate_rect, candidate_segments, candidate_primary_segment = _LeaderPlace.of(
            labels[label_idx], position, total_length, margin_px
        )

        # Same rejections as counting everything first: a count only has to be exact
        # while it stays within the bound that would reject the candidate.
        line_cap = min(self.line_count, best_score[0])
        line_count = _count_local_leader_line_intersections(
            labels,
            label_idx,
            candidate=candidate,
            primary_segments=geometry.primary_segments,
            candidate_segment=candidate_primary_segment,
            peers=self.crossing_peers,
            cap=line_cap,
        )
        if line_count > line_cap:
            return None
        collision_cap = (
            min(self.collision_count, best_score[1]) if line_count == best_score[0] else self.collision_count
        )
        collision_count = _count_local_leader_line_collisions(
            labels,
            total_length,
            label_idx,
            margin_px=margin_px,
            candidate=candidate,
            rects=geometry.rects,
            segments=geometry.segments,
            candidate_rect=candidate_rect,
            candidate_segments=candidate_segments,
            peers=self.collision_peers,
            cap=collision_cap,
        )
        if collision_count > collision_cap:
            return None

        plain_for_label = _count_local_label_overlaps(
            labels,
            total_length,
            label_idx,
            candidate,
            use_min_gap=False,
            peers=self.text_peers,
            cap=self.plain_for_label,
        )
        plain_total = self.plain_total - self.plain_for_label + plain_for_label
        if plain_total > self.plain_total:
            return None

        min_gap_for_label = _count_local_label_overlaps(
            labels,
            total_length,
            label_idx,
            candidate,
            use_min_gap=True,
            peers=self.text_peers,
            cap=self.min_gap_for_label,
        )
        min_gap_total = self.min_gap_total - self.min_gap_for_label + min_gap_for_label
        if min_gap_total > self.min_gap_total:
            return None

        score = (line_count, collision_count, min_gap_for_label, move, _leader_length_px(candidate, total_length))
        if not score < best_score:
            return None
        return _LeaderMove(
            score,
            candidate,
            candidate_rect,
            candidate_segments,
            candidate_primary_segment,
            candidate_angle,
            plain_total,
            min_gap_total,
        )


@dataclass(frozen=True, slots=True)
class _LeaderCollisionPass:
    """One pass of the leader collision repair: each label with leader crossings or collisions, worst first, moves
    to its best candidate place, kept in feature order and adding no label overlap.

    When a label's own move would take it out of its column (`_leaves_column`), the label that its leader meets (a
    leader crossing, or a leader through the other's text) may move with it instead: a move of the two together that
    leaves the set no worse than the label's own move, keeps both labels in their columns and moves them less on the
    page wins, so a label is not sent far away when its partner can step aside (`_pair_step`).

    A label's angle in the pass is the angle of its start point (`_derive_monotonic_unwrapped_angles`)."""

    labels: list[CircularLabel]
    total_length: int
    settings: _LeaderShiftSettings
    geometry: _LeaderCollisionGeometry
    reach: _LeaderReachIndexes

    def run(self) -> bool:
        """Move the labels of this pass; return whether any moved."""
        labels = self.labels
        total_length = self.total_length
        plain_total = _count_label_overlaps(labels, total_length, use_min_gap=False)
        min_gap_total = _count_label_overlaps(labels, total_length, use_min_gap=True)
        changed = False
        unwrapped_angles = _derive_monotonic_unwrapped_angles(labels, total_length)
        for line_count, collision_count, label_idx in self._local_scores():
            if line_count <= 0 and collision_count <= 0:
                break
            step = self._best_move(
                label_idx, line_count, collision_count, unwrapped_angles, plain_total, min_gap_total
            )
            if step is None:
                continue
            for moved_idx, move in step.moves:
                self._apply(moved_idx, move)
                unwrapped_angles[moved_idx] = float(move.angle)
            plain_total = step.plain_total
            min_gap_total = step.min_gap_total
            changed = True
        return changed

    def _local_scores(self) -> list[tuple[int, int, int]]:
        """(crossings, collisions, index) of every label where it is, most crossings, then most collisions, first."""
        labels = self.labels
        geometry = self.geometry
        reach = self.reach
        local_scores = []
        for idx in range(len(labels)):
            crossing_peers = reach.peers(reach.crossing, idx)
            collision_peers = reach.peers(reach.collision, idx)
            local_scores.append(
                (
                    _count_local_leader_line_intersections(
                        labels,
                        idx,
                        primary_segments=geometry.primary_segments,
                        peers=crossing_peers,
                    ),
                    _count_local_leader_line_collisions(
                        labels,
                        self.total_length,
                        idx,
                        margin_px=self.settings.margin_px,
                        rects=geometry.rects,
                        segments=geometry.segments,
                        peers=collision_peers,
                    ),
                    idx,
                )
            )
        local_scores.sort(key=lambda item: (item[0], item[1]), reverse=True)
        return local_scores

    def _places(
        self, label_idx: int, unwrapped_angles: list[float]
    ) -> tuple[list[list[_LeaderPosition]], list[_LeaderPosition]] | None:
        """The angular (per step) and radial candidate places of label `label_idx`, or None when it has no radius or no
        room between its neighbours."""
        label = self.labels[label_idx]
        start_x = float(label.get("start_x", 0.0))
        start_y = float(label.get("start_y", 0.0))
        radius = math.hypot(start_x, start_y)
        if radius <= 1e-9:
            return None
        current_angle = float(unwrapped_angles[label_idx])
        bounds = _cyclic_order_bounds(unwrapped_angles, label_idx, self.settings.min_order_gap_deg)
        if bounds[0] >= bounds[1]:
            return None
        return (
            _leader_shift_positions(current_angle, bounds, radius, start_x, self.settings),
            _leader_radial_positions(label, current_angle, start_x, start_y, radius),
        )

    def _search(
        self,
        label_idx: int,
        line_count: int,
        collision_count: int,
        plain_total: int,
        min_gap_total: int,
        sweep_points: list[tuple[float, float]],
    ) -> _LeaderCandidateSearch:
        """The candidate search of label `label_idx` where it is, with the peers it can touch at `sweep_points`."""
        labels = self.labels
        total_length = self.total_length
        label = labels[label_idx]
        current_peers = self.reach.peers(self.reach.text, label_idx)
        text_peers, crossing_peers, collision_peers = self.reach.sweep_peers(label, label_idx, sweep_points)
        return _LeaderCandidateSearch(
            labels=labels,
            total_length=total_length,
            margin_px=self.settings.margin_px,
            geometry=self.geometry,
            label_idx=label_idx,
            line_count=line_count,
            collision_count=collision_count,
            plain_for_label=_count_local_label_overlaps(
                labels, total_length, label_idx, label, use_min_gap=False, peers=current_peers
            ),
            min_gap_for_label=_count_local_label_overlaps(
                labels, total_length, label_idx, label, use_min_gap=True, peers=current_peers
            ),
            plain_total=plain_total,
            min_gap_total=min_gap_total,
            text_peers=text_peers,
            crossing_peers=crossing_peers,
            collision_peers=collision_peers,
        )

    def _best_move(
        self,
        label_idx: int,
        line_count: int,
        collision_count: int,
        unwrapped_angles: list[float],
        plain_total: int,
        min_gap_total: int,
    ) -> _LeaderStep | None:
        """What moves for label `label_idx`: its own best place or, when that takes the label out of its column, a
        nearer pair move with the label its leader meets; None when the label has no place of its own that lowers its
        crossings or collisions.

        `plain_total` and `min_gap_total` are the label set's plain and min-gap overlap counts.
        """
        placed = self._places(label_idx, unwrapped_angles)
        if placed is None:
            return None
        step_positions, radial_positions = placed
        sweep_points = [(item[2], item[3]) for positions in (*step_positions, radial_positions) for item in positions]
        if not sweep_points:
            return None
        search = self._search(label_idx, line_count, collision_count, plain_total, min_gap_total, sweep_points)
        current_score: _LeaderScore = (
            line_count,
            collision_count,
            search.min_gap_for_label,
            (0, 0.0),
            _leader_length_px(self.labels[label_idx], self.total_length),
        )
        best = search.best(step_positions, radial_positions, current_score)
        if best is None or (best.score[0] >= line_count and best.score[1] >= collision_count):
            return None
        leaves = self._leaves_column(label_idx, {label_idx: best.candidate})
        pair = self._pair_step(search, best, unwrapped_angles, plain_total, min_gap_total) if leaves else None
        return pair or _LeaderStep(((label_idx, best),), best.plain_total, best.min_gap_total)

    def _meeting(self, label_idx: int, partner_idx: int) -> int:
        """Crossings of the two labels' leaders and their leaders through each other's text, where they are."""
        geometry = self.geometry
        return _count_local_leader_line_intersections(
            self.labels, label_idx, primary_segments=geometry.primary_segments, peers=[partner_idx]
        ) + _count_local_leader_line_collisions(
            self.labels,
            self.total_length,
            label_idx,
            margin_px=self.settings.margin_px,
            rects=geometry.rects,
            segments=geometry.segments,
            peers=[partner_idx],
        )

    def _pair_step(
        self,
        search: _LeaderCandidateSearch,
        single: _LeaderMove,
        unwrapped_angles: list[float],
        plain_total: int,
        min_gap_total: int,
    ) -> _LeaderStep | None:
        """The nearest pair move for the label of `search` that moves the labels less than `single`, its own move.

        A partner is a label its leader meets. The partner steps to one of its own candidate places, and the label stays
        or steps to one of its places; together they must clear at least the crossings and collisions that `single`
        clears, leave the label set no more plain or min-gap overlaps than `single` leaves it, and keep both labels in
        their columns. Distances are `_leader_move_distance`; each side's places are judged nearest first, and a pair
        found bounds the rest.
        """
        labels = self.labels
        total_length = self.total_length
        margin_px = self.settings.margin_px
        label_idx = search.label_idx
        label = labels[label_idx]
        limit = _leader_move_distance(label, single.candidate["start_x"], single.candidate["start_y"])
        cleared = (search.line_count - single.score[0], search.collision_count - single.score[1])
        stay: _LeaderPosition = (
            (0, 0.0),
            float(unwrapped_angles[label_idx]),
            float(label.get("start_x", 0.0)),
            float(label.get("start_y", 0.0)),
        )
        best: _LeaderStep | None = None
        near_peers = set(self.reach.peers(self.reach.crossing, label_idx)) | set(
            self.reach.peers(self.reach.collision, label_idx)
        )
        for partner_idx in sorted(near_peers):
            if self._meeting(label_idx, partner_idx) == 0:
                continue
            placed = self._places(partner_idx, unwrapped_angles)
            if placed is None:
                continue
            partner = labels[partner_idx]
            partner_positions = _nearest_first(partner, placed)
            if not partner_positions:
                continue
            text_peers, crossing_peers, collision_peers = (
                [idx for idx in peers if idx != label_idx]
                for peers in self.reach.sweep_peers(
                    partner, partner_idx, [(item[2], item[3]) for item in partner_positions]
                )
            )
            partner_peers = (text_peers, crossing_peers, collision_peers)
            kept = self._place_at(partner_idx)
            now = self._partner_counts(partner_idx, kept, partner_peers)
            line_goal = search.line_count + now[0] - cleared[0]
            collision_goal = search.collision_count + now[1] - cleared[1]
            # The two labels' overlaps now, and what they may keep: no more than the label's own move leaves the set.
            plain_now = search.plain_for_label + now[2]
            min_gap_now = search.min_gap_for_label + now[3]
            plain_budget = plain_now - plain_total + single.plain_total
            min_gap_budget = min_gap_now - min_gap_total + single.min_gap_total
            for position in partner_positions:
                partner_distance = _leader_move_distance(partner, position[2], position[3])
                if partner_distance >= limit:
                    break
                place = _LeaderPlace.of(partner, position, total_length, margin_px)
                moved = self._partner_counts(partner_idx, place, partner_peers)
                if moved[0] > line_goal or moved[1] > collision_goal or moved[2] > plain_budget or moved[3] > min_gap_budget:
                    continue
                self._put(partner_idx, place)
                try:
                    found = self._pair_label_place(
                        search, partner_idx, moved, (line_goal, collision_goal, plain_budget, min_gap_budget),
                        stay, unwrapped_angles, position[1], limit - partner_distance,
                    )
                finally:
                    self._put(partner_idx, kept)
                if found is None:
                    continue
                label_move, label_distance = found
                after = {partner_idx: place.candidate, label_idx: label_move.candidate}
                if self._leaves_column(partner_idx, after) or self._leaves_column(label_idx, after):
                    continue
                limit = partner_distance + label_distance
                pair_plain_total = plain_total - plain_now + label_move.plain_total + moved[2]
                pair_min_gap_total = min_gap_total - min_gap_now + label_move.min_gap_total + moved[3]
                partner_move = _LeaderMove(
                    (moved[0], moved[1], moved[3], position[0], _leader_length_px(place.candidate, total_length)),
                    *place,
                    float(position[1]),
                    pair_plain_total,
                    pair_min_gap_total,
                )
                best = _LeaderStep(
                    ((partner_idx, partner_move), (label_idx, label_move._replace(
                        plain_total=pair_plain_total, min_gap_total=pair_min_gap_total
                    ))),
                    pair_plain_total,
                    pair_min_gap_total,
                )
        return best

    def _leaves_column(self, label_idx: int, after: dict[int, CircularLabel]) -> bool:
        """Whether the labels at their places in `after` (by index) take label `label_idx` out of its column: a
        neighbour in the arc order whose text stood less than a text line from the label's text stands a line or more
        from it."""
        labels = self.labels
        line = float(labels[label_idx]["height_px"])
        for neighbour_idx in {(label_idx - 1) % len(labels), (label_idx + 1) % len(labels)} - {label_idx}:
            now = _text_gap(labels[label_idx], labels[neighbour_idx], self.total_length)
            moved = _text_gap(
                after.get(label_idx, labels[label_idx]), after.get(neighbour_idx, labels[neighbour_idx]), self.total_length
            )
            if now < line <= moved:
                return True
        return False

    def _place_at(self, label_idx: int) -> _LeaderPlace:
        """Label `label_idx` where it is, with its geometry."""
        geometry = self.geometry
        return _LeaderPlace(
            self.labels[label_idx],
            geometry.rects[label_idx],
            geometry.segments[label_idx],
            geometry.primary_segments[label_idx],
        )

    def _put(self, label_idx: int, place: _LeaderPlace) -> None:
        """Set label `label_idx` and its geometry to `place` (a trial place of the pair search, or back where it was)."""
        geometry = self.geometry
        self.labels[label_idx] = place.candidate
        geometry.rects[label_idx] = place.rect
        geometry.segments[label_idx] = place.segments
        geometry.primary_segments[label_idx] = place.primary_segment

    def _partner_counts(
        self, partner_idx: int, place: _LeaderPlace, peers: tuple[list[int], list[int], list[int]]
    ) -> tuple[int, int, int, int]:
        """The crossings, collisions, plain and min-gap overlaps of label `partner_idx` at `place`, against the text,
        crossing and collision `peers` (which leave the moving label out)."""
        labels = self.labels
        total_length = self.total_length
        geometry = self.geometry
        text_peers, crossing_peers, collision_peers = peers
        return (
            _count_local_leader_line_intersections(
                labels,
                partner_idx,
                primary_segments=geometry.primary_segments,
                candidate_segment=place.primary_segment,
                peers=crossing_peers,
            ),
            _count_local_leader_line_collisions(
                labels,
                total_length,
                partner_idx,
                margin_px=self.settings.margin_px,
                rects=geometry.rects,
                segments=geometry.segments,
                candidate_rect=place.rect,
                candidate_segments=place.segments,
                peers=collision_peers,
            ),
            _count_local_label_overlaps(
                labels, total_length, partner_idx, place.candidate, use_min_gap=False, peers=text_peers
            ),
            _count_local_label_overlaps(
                labels, total_length, partner_idx, place.candidate, use_min_gap=True, peers=text_peers
            ),
        )

    def _pair_label_place(
        self,
        search: _LeaderCandidateSearch,
        partner_idx: int,
        moved: tuple[int, int, int, int],
        goals: tuple[int, int, int, int],
        stay: _LeaderPosition,
        unwrapped_angles: list[float],
        partner_angle: float,
        limit: float,
    ) -> tuple[_LeaderMove, float] | None:
        """With the partner at its candidate place (already in `labels` and the geometry): the nearest place of the
        label, closer than `limit`, that meets the goals with the partner's counts `moved`, or None."""
        label_idx = search.label_idx
        line_goal, collision_goal, plain_budget, min_gap_budget = goals
        angles = list(unwrapped_angles)
        angles[partner_idx] = partner_angle
        placed = self._places(label_idx, angles)
        label = self.labels[label_idx]
        positions = [stay, *(_nearest_first(label, placed) if placed is not None else ())]
        plain_left = plain_budget - moved[2]
        min_gap_left = min_gap_budget - moved[3]
        with_partner = sorted({*search.text_peers, partner_idx})
        label_search = replace(
            search,
            line_count=line_goal - moved[0],
            collision_count=collision_goal - moved[1],
            plain_for_label=plain_left,
            min_gap_for_label=min_gap_left,
            plain_total=plain_left,
            min_gap_total=min_gap_left,
            text_peers=with_partner,
            crossing_peers=sorted({*search.crossing_peers, partner_idx}),
            collision_peers=sorted({*search.collision_peers, partner_idx}),
        )
        if label_search.line_count < 0 or label_search.collision_count < 0 or plain_left < 0 or min_gap_left < 0:
            return None
        bound: _LeaderScore = (label_search.line_count, label_search.collision_count, min_gap_left + 1, (2, 0.0), math.inf)
        for position in positions:
            distance = _leader_move_distance(label, position[2], position[3])
            if distance >= limit:
                break
            found = label_search._judge(position, bound)
            if found is not None:
                return found, distance
        return None

    def _apply(self, label_idx: int, move: _LeaderMove) -> None:
        """Move label `label_idx` to `move`, with its geometry and reach boxes."""
        label = self.labels[label_idx]
        candidate = move.candidate
        label["start_x"] = float(candidate["start_x"])
        label["start_y"] = float(candidate["start_y"])
        label["angle_unwrapped"] = float(move.angle)
        label["leader_start_x"] = float(candidate["leader_start_x"])
        label["leader_start_y"] = float(candidate["leader_start_y"])
        self.geometry.rects[label_idx] = move.rect
        self.geometry.segments[label_idx] = move.segments
        self.geometry.primary_segments[label_idx] = move.primary_segment
        self.reach.moved(label_idx)


def _set_angles_from_start(labels: list[CircularLabel], total_length: int) -> None:
    """Set each label's `angle_unwrapped` to the angle of its start point, unwrapped near its target angle."""
    for label in labels:
        label["angle_unwrapped"] = _angle_unwrapped_from_start(label, total_length)


def _resolve_label_leader_line_collisions(
    labels: list[CircularLabel],
    total_length: int,
    *,
    margin_px: float,
    step_deg: float,
    max_shift_deg: float,
    max_passes: int,
    min_order_gap_deg: float,
) -> list[CircularLabel]:
    """Reduce leader crossings and leaders through label text by moving labels along their arc or outward (one label,
    or a label with the label its leader meets; `_LeaderCollisionPass`), without overlap regressions."""
    if len(labels) < 2:
        return labels

    step_deg = max(float(step_deg), 1e-6)
    max_shift_deg = max(float(max_shift_deg), step_deg)
    settings = _LeaderShiftSettings(
        margin_px=margin_px,
        step_deg=step_deg,
        max_steps=max(1, int(max_shift_deg / step_deg)),
        min_order_gap_deg=max(float(min_order_gap_deg), 1e-6),
    )
    passes = max(1, int(max_passes))
    geometry = _LeaderCollisionGeometry.of(labels, total_length, margin_px)
    if geometry.is_clear(labels, total_length, margin_px):
        return labels

    reach_pad = _label_reach_pad(labels, extra_margin_px=margin_px)
    for _ in range(passes):
        reach = _LeaderReachIndexes(labels, geometry, reach_pad)
        changed = _LeaderCollisionPass(labels, total_length, settings, geometry, reach).run()
        labels = assign_leader_start_points(labels, total_length)
        geometry = _LeaderCollisionGeometry.of(labels, total_length, margin_px)
        # A pass that moved nothing would move nothing again; the geometry is checked again only after a move.
        if not changed or geometry.is_clear(labels, total_length, margin_px):
            break

    _set_angles_from_start(labels, total_length)
    return labels


def _label_bbox_min_radius(label: CircularLabel, total_length: int, minimum_margin: float = 0.0) -> float:
    """Return minimum distance from origin to the label bbox."""
    min_x, max_x = _label_x_bounds(label, minimum_margin=minimum_margin)
    min_y, max_y = _label_y_bounds(label, total_length, minimum_margin=minimum_margin)
    closest_x = min(max(0.0, min_x), max_x)
    closest_y = min(max(0.0, min_y), max_y)
    return math.hypot(closest_x, closest_y)


def _label_bbox_max_radius(label: CircularLabel, total_length: int, minimum_margin: float = 0.0) -> float:
    """Return maximum distance from origin to the label bbox."""
    min_x, max_x = _label_x_bounds(label, minimum_margin=minimum_margin)
    min_y, max_y = _label_y_bounds(label, total_length, minimum_margin=minimum_margin)
    corner_radii = (
        math.hypot(min_x, min_y),
        math.hypot(min_x, max_y),
        math.hypot(max_x, min_y),
        math.hypot(max_x, max_y),
    )
    return max(corner_radii)


def _build_feature_radius_intervals(
    feature_dict: dict,
    total_length: int,
    radius: float,
    track_ratio: float,
    profile: CircularRenderProfile,
    *,
    feature_track_ratio_factor_override: float | None = None,
    feature_layout: CircularFeatureLayout | None = None,
    track_preset: str | None = None,
) -> list[tuple[float, float, float, float]]:
    """Build local genome intervals as (start, end, inner_radius_px, outer_radius_px)."""
    cfg = profile.config
    if total_length <= 0:
        return []
    if feature_layout is not None:
        return feature_radius_intervals(feature_dict, total_length, feature_layout)

    length_param = determine_length_parameter(total_length, cfg.labels.length_threshold.circular)
    track_ratio_factor = (
        float(feature_track_ratio_factor_override)
        if feature_track_ratio_factor_override is not None
        else float(cfg.canvas.circular.track_ratio_factors[length_param][0])
    )
    cds_ratio, offset = calculate_cds_ratio(track_ratio, length_param, track_ratio_factor)
    track_type = _normalize_circular_track_preset(track_preset or cfg.canvas.circular.track_type)
    lanes = _FeatureLanes(None, radius, total_length, track_ratio, cds_ratio, offset, track_type, profile.strandedness)
    return [
        (start, end, inner, outer)
        for feature_object in feature_dict.values()
        for block, start, end in feature_block_intervals(feature_object, total_length)
        for inner, _center, outer in (lanes.radii(feature_object, block.strand),)
    ]


def _build_outer_feature_radius_intervals(
    feature_dict: dict,
    total_length: int,
    radius: float,
    track_ratio: float,
    profile: CircularRenderProfile,
    *,
    feature_track_ratio_factor_override: float | None = None,
    feature_layout: CircularFeatureLayout | None = None,
    track_preset: str | None = None,
) -> list[tuple[float, float, float]]:
    """Build local genome intervals as (start, end, outer_radius_px)."""
    detailed_intervals = _build_feature_radius_intervals(
        feature_dict,
        total_length,
        radius,
        track_ratio,
        profile,
        feature_track_ratio_factor_override=feature_track_ratio_factor_override,
        feature_layout=feature_layout,
        track_preset=track_preset,
    )
    return [(start, end, outer_radius) for start, end, _inner_radius, outer_radius in detailed_intervals]


def _build_inner_feature_radius_intervals(
    feature_dict: dict,
    total_length: int,
    radius: float,
    track_ratio: float,
    profile: CircularRenderProfile,
    *,
    feature_track_ratio_factor_override: float | None = None,
    feature_layout: CircularFeatureLayout | None = None,
    track_preset: str | None = None,
) -> list[tuple[float, float, float]]:
    """Build local genome intervals as (start, end, inner_radius_px)."""
    detailed_intervals = _build_feature_radius_intervals(
        feature_dict,
        total_length,
        radius,
        track_ratio,
        profile,
        feature_track_ratio_factor_override=feature_track_ratio_factor_override,
        feature_layout=feature_layout,
        track_preset=track_preset,
    )
    return [(start, end, inner_radius) for start, end, inner_radius, _outer_radius in detailed_intervals]


def _max_outer_feature_radius_at_position(
    intervals: list[tuple[float, float, float]],
    position: float,
    total_length: int,
) -> float:
    """Return the max feature outer radius that covers a genome position."""
    if not intervals or total_length <= 0:
        return 0.0
    position_wrapped = float(position % float(total_length))
    max_outer_radius = 0.0
    for start_pos, end_pos, outer_radius in intervals:
        if start_pos <= position_wrapped < end_pos:
            if outer_radius > max_outer_radius:
                max_outer_radius = outer_radius
    return max_outer_radius


def _min_inner_feature_radius_at_position(
    intervals: list[tuple[float, float, float]],
    position: float,
    total_length: int,
) -> float:
    """Return the min feature inner radius that covers a genome position."""
    if not intervals or total_length <= 0:
        return 0.0
    position_wrapped = float(position % float(total_length))
    min_inner_radius: float | None = None
    for start_pos, end_pos, inner_radius in intervals:
        if start_pos <= position_wrapped < end_pos:
            if min_inner_radius is None or inner_radius < min_inner_radius:
                min_inner_radius = inner_radius
    return 0.0 if min_inner_radius is None else float(min_inner_radius)


def _label_genome_intervals_for_clearance(label: CircularLabel, total_length: int) -> list[tuple[float, float]]:
    """Return genome intervals covered by the current label width estimate."""
    if total_length <= 0:
        return []

    total_length_f = float(total_length)
    start_x = float(label.get("start_x", 0.0))
    start_y = float(label.get("start_y", 0.0))
    label_radius = math.hypot(start_x, start_y)

    if label_radius <= 1e-9:
        middle = float(label.get("middle", 0.0)) % total_length_f
        return [(middle, middle)]

    width_px = max(0.0, float(label.get("width_px", 0.0)))
    if width_px <= 1e-9:
        anchor_angle = (math.degrees(math.atan2(start_y, start_x)) + 90.0) % 360.0
        anchor_position = (anchor_angle / 360.0) * total_length_f
        return [(anchor_position, anchor_position)]

    span_bp = total_length_f * (width_px / (2.0 * math.pi * label_radius))
    if span_bp >= total_length_f:
        return [(0.0, total_length_f)]

    anchor_angle = (math.degrees(math.atan2(start_y, start_x)) + 90.0) % 360.0
    center_position = (anchor_angle / 360.0) * total_length_f
    half_span = 0.5 * span_bp
    interval_start = center_position - half_span
    interval_end = center_position + half_span

    if interval_start < 0.0:
        return [(interval_start + total_length_f, total_length_f), (0.0, interval_end)]
    if interval_end > total_length_f:
        return [(interval_start, total_length_f), (0.0, interval_end - total_length_f)]
    return [(interval_start, interval_end)]


def _max_outer_feature_radius_for_intervals(
    feature_radius_intervals: list[tuple[float, float, float]],
    label_intervals: list[tuple[float, float]],
    total_length: int,
) -> float:
    """Return max feature outer radius intersecting any label genome interval."""
    if total_length <= 0 or not feature_radius_intervals or not label_intervals:
        return 0.0

    max_outer_radius = 0.0
    for label_start, label_end in label_intervals:
        label_start_f = float(label_start)
        label_end_f = float(label_end)

        # Degenerate interval: treat as a point lookup.
        if label_end_f <= label_start_f + 1e-9:
            max_outer_radius = max(
                max_outer_radius,
                _max_outer_feature_radius_at_position(feature_radius_intervals, label_start_f, total_length),
            )
            continue

        for feature_start, feature_end, feature_outer in feature_radius_intervals:
            if float(feature_start) < label_end_f and float(feature_end) > label_start_f:
                max_outer_radius = max(max_outer_radius, float(feature_outer))
    return max_outer_radius


def _min_inner_feature_radius_for_intervals(
    feature_radius_intervals: list[tuple[float, float, float]],
    label_intervals: list[tuple[float, float]],
    total_length: int,
) -> float:
    """Return min feature inner radius intersecting any label genome interval."""
    if total_length <= 0 or not feature_radius_intervals or not label_intervals:
        return 0.0

    min_inner_radius: float | None = None
    for label_start, label_end in label_intervals:
        label_start_f = float(label_start)
        label_end_f = float(label_end)

        if label_end_f <= label_start_f + 1e-9:
            point_inner = _min_inner_feature_radius_at_position(
                feature_radius_intervals,
                label_start_f,
                total_length,
            )
            if point_inner > 0.0:
                min_inner_radius = (
                    point_inner
                    if min_inner_radius is None
                    else min(min_inner_radius, point_inner)
                )
            continue

        for feature_start, feature_end, feature_inner in feature_radius_intervals:
            if float(feature_start) < label_end_f and float(feature_end) > label_start_f:
                min_inner_radius = (
                    float(feature_inner)
                    if min_inner_radius is None
                    else min(min_inner_radius, float(feature_inner))
                )
    return 0.0 if min_inner_radius is None else min_inner_radius


def _update_outer_label_minimum_radii_against_features(
    labels: list[CircularLabel],
    total_length: int,
    feature_radius_intervals: list[tuple[float, float, float]],
    *,
    text_clearance_px: float,
) -> list[CircularLabel]:
    """Raise minimum outer-label radii so text clears local feature tracks."""
    if not labels or not feature_radius_intervals:
        return labels

    for label in labels:
        label_intervals = _label_genome_intervals_for_clearance(label, total_length)
        if not label_intervals:
            continue

        local_outer_radius = _max_outer_feature_radius_for_intervals(
            feature_radius_intervals,
            label_intervals,
            total_length,
        )
        if local_outer_radius <= 0.0:
            continue

        required_radius = (
            local_outer_radius
            + float(text_clearance_px)
            + OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX
        )
        current_min_radius = float(label.get("min_outer_start_radius_px", 0.0))
        if required_radius > current_min_radius:
            label["min_outer_start_radius_px"] = required_radius

    return labels


def _update_outer_label_minimum_middle_radii_against_features(
    labels: list[CircularLabel],
    total_length: int,
    feature_radius_intervals: list[tuple[float, float, float]],
    *,
    anchor_clearance_px: float,
) -> list[CircularLabel]:
    """Raise leader middle-point radii so elbows stay outside local feature tracks."""
    if not labels or not feature_radius_intervals:
        return labels

    for label in labels:
        label_intervals = _label_genome_intervals_for_clearance(label, total_length)
        if not label_intervals:
            continue

        local_outer_radius = _max_outer_feature_radius_for_intervals(
            feature_radius_intervals,
            label_intervals,
            total_length,
        )
        if local_outer_radius <= 0.0:
            continue

        required_radius = (
            local_outer_radius
            + float(anchor_clearance_px)
            + OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX
        )
        current_min_radius = float(label.get("min_outer_middle_radius_px", 0.0))
        if required_radius > current_min_radius:
            label["min_outer_middle_radius_px"] = required_radius

    return labels


def _update_inner_label_maximum_radii_against_features(
    labels: list[CircularLabel],
    total_length: int,
    feature_radius_intervals: list[tuple[float, float, float]],
    *,
    text_clearance_px: float,
) -> list[CircularLabel]:
    """Lower maximum inner-label radii so text stays inside local feature tracks."""
    if not labels or not feature_radius_intervals:
        return labels

    for label in labels:
        label_intervals = _label_genome_intervals_for_clearance(label, total_length)
        if not label_intervals:
            continue

        local_inner_radius = _min_inner_feature_radius_for_intervals(
            feature_radius_intervals,
            label_intervals,
            total_length,
        )
        if local_inner_radius <= 0.0:
            continue

        allowed_radius = max(
            0.0,
            local_inner_radius
            - float(text_clearance_px)
            - OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX,
        )
        current_max_radius = float(label.get("max_inner_start_radius_px", float("inf")))
        if allowed_radius < current_max_radius:
            label["max_inner_start_radius_px"] = allowed_radius

    return labels


def _update_inner_label_maximum_middle_radii_against_features(
    labels: list[CircularLabel],
    total_length: int,
    feature_radius_intervals: list[tuple[float, float, float]],
    *,
    anchor_clearance_px: float,
) -> list[CircularLabel]:
    """Lower maximum inner-label middle radii so elbows stay inside local feature tracks."""
    if not labels or not feature_radius_intervals:
        return labels

    for label in labels:
        label_intervals = _label_genome_intervals_for_clearance(label, total_length)
        if not label_intervals:
            continue

        local_inner_radius = _min_inner_feature_radius_for_intervals(
            feature_radius_intervals,
            label_intervals,
            total_length,
        )
        if local_inner_radius <= 0.0:
            continue

        allowed_radius = max(
            0.0,
            local_inner_radius
            - float(anchor_clearance_px)
            - OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX,
        )
        current_max_radius = float(label.get("max_inner_middle_radius_px", float("inf")))
        if allowed_radius < current_max_radius:
            label["max_inner_middle_radius_px"] = allowed_radius

    return labels


def _hold_outer_text_clear(
    labels: list[CircularLabel], total_length: int, intervals: list[tuple[float, float, float]], clearance_px: float
) -> list[CircularLabel]:
    """Raise and enforce the outer labels' text radii against ``intervals`` (feature tracks, a scale)."""

    labels = _update_outer_label_minimum_radii_against_features(
        labels, total_length, intervals, text_clearance_px=clearance_px
    )
    return _enforce_outer_label_minimum_radius(labels, total_length)


def _hold_outer_elbows_clear(
    labels: list[CircularLabel], total_length: int, intervals: list[tuple[float, float, float]], clearance_px: float
) -> list[CircularLabel]:
    """Raise and enforce the outer labels' leader elbow radii against ``intervals`` (feature tracks, a scale)."""

    labels = _update_outer_label_minimum_middle_radii_against_features(
        labels, total_length, intervals, anchor_clearance_px=clearance_px
    )
    return _enforce_outer_label_minimum_middle_radius(labels, total_length)


def _enforce_outer_label_minimum_radius(labels: list[CircularLabel], total_length: int) -> list[CircularLabel]:
    """Push outer labels outward until their text bboxes clear required radii."""
    for label in labels:
        required_outer_radius = float(label.get("min_outer_start_radius_px", 0.0))
        if required_outer_radius <= 0.0:
            continue

        start_x = float(label.get("start_x", 0.0))
        start_y = float(label.get("start_y", 0.0))
        current_radius = math.hypot(start_x, start_y)
        if _label_bbox_min_radius(label, total_length, minimum_margin=0.0) >= (required_outer_radius - 1e-6):
            continue

        if current_radius > 1e-9:
            angle_rad = math.atan2(start_y, start_x)
        else:
            angle_rad = math.radians(angle_from_middle(float(label["middle"]), total_length))
        current_half = _current_half_from_x(start_x, axis_eps_px=HEMISPHERE_AXIS_EPS_PX)
        candidate_radius = max(current_radius, required_outer_radius)

        for _ in range(8):
            new_x, new_y = circle_point_rad(candidate_radius, angle_rad)
            if current_half > 0 and new_x < 0:
                new_x = abs(new_x)
            elif current_half < 0 and new_x > 0:
                new_x = -abs(new_x)
            label["start_x"] = float(new_x)
            label["start_y"] = float(new_y)

            bbox_min_radius = _label_bbox_min_radius(label, total_length, minimum_margin=0.0)
            deficit = required_outer_radius - bbox_min_radius
            if deficit <= 1e-3:
                break
            candidate_radius += deficit + 0.5

    return labels


def _enforce_outer_label_minimum_middle_radius(labels: list[CircularLabel], total_length: int) -> list[CircularLabel]:
    """Push leader middle points outward until they clear required radii."""
    for label in labels:
        required_middle_radius = float(label.get("min_outer_middle_radius_px", 0.0))
        if required_middle_radius <= 0.0:
            continue

        middle_x = float(label.get("middle_x", 0.0))
        middle_y = float(label.get("middle_y", 0.0))
        current_middle_radius = math.hypot(middle_x, middle_y)
        if current_middle_radius >= (required_middle_radius - 1e-6):
            continue

        if current_middle_radius > 1e-9:
            middle_angle_rad = math.atan2(middle_y, middle_x)
        else:
            middle_angle_rad = math.radians(angle_from_middle(float(label["middle"]), total_length))

        label["middle_x"], label["middle_y"] = circle_point_rad(required_middle_radius, middle_angle_rad)

    return labels


def _enforce_inner_label_maximum_radius(labels: list[CircularLabel], total_length: int) -> list[CircularLabel]:
    """Pull inner labels inward until their text bboxes stay inside required radii."""
    for label in labels:
        allowed_outer_radius = float(label.get("max_inner_start_radius_px", float("inf")))
        if not math.isfinite(allowed_outer_radius):
            continue

        start_x = float(label.get("start_x", 0.0))
        start_y = float(label.get("start_y", 0.0))
        current_radius = math.hypot(start_x, start_y)
        if _label_bbox_max_radius(label, total_length, minimum_margin=0.0) <= (allowed_outer_radius + 1e-6):
            continue

        if current_radius > 1e-9:
            angle_rad = math.atan2(start_y, start_x)
        else:
            angle_rad = math.radians(angle_from_middle(float(label["middle"]), total_length))
        current_half = _current_half_from_x(start_x, axis_eps_px=HEMISPHERE_AXIS_EPS_PX)
        candidate_radius = min(current_radius, allowed_outer_radius)

        for _ in range(8):
            new_x, new_y = circle_point_rad(candidate_radius, angle_rad)
            if current_half > 0 and new_x < 0:
                new_x = abs(new_x)
            elif current_half < 0 and new_x > 0:
                new_x = -abs(new_x)
            label["start_x"] = float(new_x)
            label["start_y"] = float(new_y)

            bbox_max_radius = _label_bbox_max_radius(label, total_length, minimum_margin=0.0)
            excess = bbox_max_radius - allowed_outer_radius
            if excess <= 1e-3:
                break
            candidate_radius = max(0.0, candidate_radius - (excess + 0.5))

    return labels


def _enforce_inner_label_maximum_middle_radius(labels: list[CircularLabel], total_length: int) -> list[CircularLabel]:
    """Pull inner label middle points inward until they stay inside required radii."""
    for label in labels:
        allowed_middle_radius = float(label.get("max_inner_middle_radius_px", float("inf")))
        if not math.isfinite(allowed_middle_radius):
            continue

        middle_x = float(label.get("middle_x", 0.0))
        middle_y = float(label.get("middle_y", 0.0))
        current_middle_radius = math.hypot(middle_x, middle_y)
        if current_middle_radius <= (allowed_middle_radius + 1e-6):
            continue

        if current_middle_radius > 1e-9:
            middle_angle_rad = math.atan2(middle_y, middle_x)
        else:
            middle_angle_rad = math.radians(angle_from_middle(float(label["middle"]), total_length))

        bounded_middle_radius = max(0.0, allowed_middle_radius)
        label["middle_x"], label["middle_y"] = circle_point_rad(bounded_middle_radius, middle_angle_rad)

    return labels


def _stabilize_inner_label_clearance(
    labels: list[CircularLabel],
    total_length: int,
    feature_inner_radius_intervals: list[tuple[float, float, float]],
    *,
    text_clearance_px: float,
    anchor_clearance_px: float,
) -> list[CircularLabel]:
    """Apply iterative inner-label clearance passes against local feature tracks."""
    if not labels or not feature_inner_radius_intervals:
        return labels

    labels = _update_inner_label_maximum_radii_against_features(
        labels,
        total_length,
        feature_inner_radius_intervals,
        text_clearance_px=text_clearance_px,
    )
    labels = _enforce_inner_label_maximum_radius(labels, total_length)
    for _ in range(2):
        labels = _resolve_outer_label_overlaps_with_fixed_radii(labels, total_length)
        labels = _update_inner_label_maximum_radii_against_features(
            labels,
            total_length,
            feature_inner_radius_intervals,
            text_clearance_px=text_clearance_px,
        )
        labels = _enforce_inner_label_maximum_radius(labels, total_length)

    labels = _resolve_outer_label_overlaps_with_fixed_radii(labels, total_length)
    labels = _update_inner_label_maximum_radii_against_features(
        labels,
        total_length,
        feature_inner_radius_intervals,
        text_clearance_px=text_clearance_px,
    )
    labels = _enforce_inner_label_maximum_radius(labels, total_length)
    labels = _update_inner_label_maximum_middle_radii_against_features(
        labels,
        total_length,
        feature_inner_radius_intervals,
        anchor_clearance_px=anchor_clearance_px,
    )
    labels = _enforce_inner_label_maximum_middle_radius(labels, total_length)

    labels = _resolve_outer_label_overlaps_with_fixed_radii(labels, total_length)
    labels = _update_inner_label_maximum_radii_against_features(
        labels,
        total_length,
        feature_inner_radius_intervals,
        text_clearance_px=text_clearance_px,
    )
    labels = _enforce_inner_label_maximum_radius(labels, total_length)
    labels = _update_inner_label_maximum_middle_radii_against_features(
        labels,
        total_length,
        feature_inner_radius_intervals,
        anchor_clearance_px=anchor_clearance_px,
    )
    labels = _enforce_inner_label_maximum_middle_radius(labels, total_length)
    return labels


def _resolve_outer_label_overlaps_with_fixed_radii(
    labels: list[CircularLabel],
    total_length: int,
    *,
    max_angle_shift_deg: float = 40.0,
    step_deg: float = 0.2,
) -> list[CircularLabel]:
    """Resolve overlaps by shifting label angles while keeping each label radius fixed."""
    if len(labels) < 2:
        return labels

    labels, targets = _seam_ordered_targets(sort_labels(labels), total_length)
    _FixedRadiiRun(labels, targets, total_length, max_shift_deg=max_angle_shift_deg, step_deg=step_deg).separate()
    return sort_labels(labels)


class _FixedRadiiRun:
    """One fixed-radius overlap pass over labels in arc order, changed in place.

    Each label keeps the radius of its start point (`radii`) and moves only in angle: within
    `max_shift` degrees of its target (`targets`) and in strict order with its neighbours, at least
    `LABEL_MIN_ORDER_GAP_DEG` apart. `angles` holds the current angles, unwrapped near the targets;
    `_apply` writes a label's start point from its angle.
    """

    __slots__ = ("labels", "total_length", "targets", "gaps", "padding", "max_shift", "half_step", "max_steps", "radii", "angles")

    def __init__(
        self,
        labels: list[CircularLabel],
        targets: list[float],
        total_length: int,
        *,
        max_shift_deg: float,
        step_deg: float,
    ) -> None:
        self.labels = labels
        self.total_length = total_length
        self.targets = targets
        self.gaps = _PairGaps(labels)
        self.padding = self.gaps.largest
        self.max_shift = max_shift_deg
        self.half_step = 0.5 * step_deg
        self.max_steps = max(1, int(max_shift_deg / max(step_deg, 1e-6)))
        self.radii = [math.hypot(float(label.get("start_x", 0.0)), float(label.get("start_y", 0.0))) for label in labels]
        self.angles = [_start_angle_near(label, target) for label, target in zip(labels, targets)]

    def separate(self) -> None:
        """Order the angles, then separate overlapping neighbours and other overlapping pairs, up to 120 passes.

        The passes end when one moves no label, or when its moves cancel out and it leaves every angle
        as it was. A pass reads only the angles and the start points, which `_apply` writes from the
        angles at fixed radii, so a pass that starts from the angles it ended with repeats itself
        exactly: every later pass would make the same moves and end at the same place.
        """
        self._order_angles()
        for idx in range(len(self.labels)):
            self._apply(idx)
        for _ in range(120):
            before = list(self.angles)
            changed = False
            for idx in range(len(self.labels) - 1):
                if self._overlaps(idx, idx + 1) and self._separate_neighbours(idx):
                    changed = True
            # Adjacent passes can still miss sparse non-adjacent bbox collisions.
            for idx, jdx in _candidate_label_pairs(self.labels, self.total_length, padding=self.padding):
                if jdx > idx + 1 and self._overlaps(idx, jdx) and self._separate_pair(idx, jdx):
                    changed = True
            if not changed or self.angles == before:
                break

    def _order_angles(self) -> None:
        """Clamp each angle, first to last, into its target's reach and past its predecessor by the order gap."""
        angles = self.angles
        gap = LABEL_MIN_ORDER_GAP_DEG
        for idx, target in enumerate(self.targets):
            candidate = angles[idx]
            if idx > 0:
                candidate = max(candidate, angles[idx - 1] + gap)
            candidate = min(max(candidate, target - self.max_shift), target + self.max_shift)
            if idx > 0 and candidate <= angles[idx - 1] + gap:
                candidate = angles[idx - 1] + gap
            angles[idx] = candidate

    def _apply(self, idx: int) -> None:
        """Write label `idx`'s start point at its radius and current angle."""
        label = self.labels[idx]
        label["start_x"], label["start_y"] = circle_point(self.radii[idx], self.angles[idx])

    def _overlaps(self, idx: int, jdx: int) -> bool:
        """Whether labels `idx` and `jdx` overlap at their pair's minimum gap."""
        return _labels_overlap_at(
            self.labels[idx], self.labels[jdx], self.total_length, _min_gap_margins(self.gaps.gap(idx, jdx))
        )

    def _separate_neighbours(self, idx: int) -> bool:
        """Move overlapping neighbours `idx` and `idx + 1` apart by half a step each until they clear; whether any moved.

        The left label stays above its target's reach and its predecessor, the right one below its
        target's reach and its successor.
        """
        angles = self.angles
        gap = LABEL_MIN_ORDER_GAP_DEG
        jdx = idx + 1
        left_low = self.targets[idx] - self.max_shift
        right_high = self.targets[jdx] + self.max_shift
        moved = False
        for _ in range(self.max_steps):
            new_left = max(left_low, angles[idx] - self.half_step)
            new_right = min(right_high, angles[jdx] + self.half_step)
            if idx > 0:
                new_left = max(new_left, angles[idx - 1] + gap)
            if jdx + 1 < len(angles):
                new_right = min(new_right, angles[jdx + 1] - gap)
            if new_right <= new_left + gap:
                break
            if abs(new_left - angles[idx]) <= 1e-9 and abs(new_right - angles[jdx]) <= 1e-9:
                break
            angles[idx] = new_left
            angles[jdx] = new_right
            self._apply(idx)
            self._apply(jdx)
            moved = True
            if not self._overlaps(idx, jdx):
                break
        return moved

    def _angle_bounds(self, idx: int) -> tuple[float, float]:
        """The angles label `idx` may take: its target's reach, inside its neighbours by the order gap."""
        target = self.targets[idx]
        low_bound = target - self.max_shift
        high_bound = target + self.max_shift
        if idx > 0:
            low_bound = max(low_bound, self.angles[idx - 1] + LABEL_MIN_ORDER_GAP_DEG)
        if idx + 1 < len(self.angles):
            high_bound = min(high_bound, self.angles[idx + 1] - LABEL_MIN_ORDER_GAP_DEG)
        return low_bound, high_bound

    def _separate_pair(self, idx: int, jdx: int) -> bool:
        """Move overlapping labels `idx` < `jdx` (not neighbours) apart by half a step each while they overlap.

        A step stays inside both labels' bounds (`_angle_bounds`) and keeps the labels between them in
        order; whether any moved. The labels stay in strict order, so the step always leaves the two
        more than the order gap apart: the left one at most at its successor's angle less the gap, the
        right one at least at its predecessor's plus the gap.
        """
        angles = self.angles
        gap = LABEL_MIN_ORDER_GAP_DEG
        moved = False
        for _ in range(self.max_steps):
            if not self._overlaps(idx, jdx):
                break
            left_low, left_high = self._angle_bounds(idx)
            right_low, right_high = self._angle_bounds(jdx)
            new_left = max(left_low, angles[idx] - self.half_step)
            new_right = min(right_high, angles[jdx] + self.half_step)
            # Preserve strict ordering with labels between idx and jdx.
            new_left = min(new_left, angles[idx + 1] - gap)
            new_right = max(new_right, angles[jdx - 1] + gap)
            if (
                new_left < (left_low - 1e-9)
                or new_left > (left_high + 1e-9)
                or new_right < (right_low - 1e-9)
                or new_right > (right_high + 1e-9)
            ):
                break
            if abs(new_left - angles[idx]) <= 1e-9 and abs(new_right - angles[jdx]) <= 1e-9:
                break
            angles[idx] = new_left
            angles[jdx] = new_right
            self._apply(idx)
            self._apply(jdx)
            moved = True
        return moved


def _angle_deviation_score(labels: list[CircularLabel], total_length: int) -> tuple[float, float]:
    """
    Return (sum_delta, max_delta) where deltas are angular deviations from each
    label's target feature angle.
    """
    sum_delta = 0.0
    max_delta = 0.0
    for label in labels:
        if "angle_unwrapped" in label:
            target_angle = _label_target_angle_unwrapped(label, total_length)
            delta = abs(float(label["angle_unwrapped"]) - target_angle)
        elif "start_x" in label and "start_y" in label:
            actual_angle = math.degrees(math.atan2(float(label["start_y"]), float(label["start_x"]))) % 360.0
            target_angle = angle_from_middle(float(label["middle"]), total_length)
            delta = abs(angle_delta_deg(actual_angle, target_angle))
        else:
            delta = 0.0
        sum_delta += delta
        max_delta = max(max_delta, delta)
    return sum_delta, max_delta


def _placement_score(labels: list[CircularLabel], total_length: int) -> tuple[int, int, int, float, float, float, float, float]:
    """Return tuple score used to compare placement candidates."""
    overlap_plain = _count_label_overlaps(labels, total_length, use_min_gap=False)
    overlap_min_gap = _count_label_overlaps(labels, total_length, use_min_gap=True)
    hemisphere_mismatch_count, hemisphere_mismatch_weight = _hemisphere_mismatch_metrics(labels, total_length)
    leader_sum, leader_max = _leader_distance_score(labels, total_length)
    sum_delta, max_delta = _angle_deviation_score(labels, total_length)
    return (
        overlap_plain,
        overlap_min_gap,
        hemisphere_mismatch_count,
        hemisphere_mismatch_weight,
        leader_sum,
        leader_max,
        sum_delta,
        max_delta,
    )


def _dense_inner_candidate_score(
    placement_score: tuple[int, int, int, float, float, float, float, float],
    leader_collision_count: int,
) -> tuple[int, int, int, int, float, float, float, float, float]:
    """
    Return comparison score for dense inner candidates.

    Dense inner clusters are readability-sensitive around the lower axis, so we
    prioritize hemisphere consistency and leader-line collisions ahead of
    minimum-gap strictness.
    """
    (
        overlap_plain,
        overlap_min_gap,
        hemisphere_mismatch_count,
        hemisphere_mismatch_weight,
        leader_sum,
        leader_max,
        sum_delta,
        max_delta,
    ) = placement_score
    return (
        overlap_plain,
        hemisphere_mismatch_count,
        int(leader_collision_count),
        overlap_min_gap,
        hemisphere_mismatch_weight,
        leader_sum,
        leader_max,
        sum_delta,
        max_delta,
    )


def _bounds_overlap(bounds1: tuple[float, float], bounds2: tuple[float, float]) -> bool:
    """Return whether two (min, max) label bounds overlap; touching counts."""
    if bounds1[0] < bounds2[0]:
        return bounds1[1] >= bounds2[0]
    return bounds2[1] >= bounds1[0]


def y_overlap(label1: CircularLabel, label2: CircularLabel, total_len: int, minimum_margin: float) -> bool:
    return _bounds_overlap(
        _label_y_bounds(label1, total_len, minimum_margin),
        _label_y_bounds(label2, total_len, minimum_margin),
    )


def x_overlap(label1: CircularLabel, label2: CircularLabel, minimum_margin: float = 1.0) -> bool:
    return _bounds_overlap(_label_x_bounds(label1, minimum_margin), _label_x_bounds(label2, minimum_margin))


def calculate_angle_degrees(
    center_x, center_y, x, y, middle, start_angle, end_angle, total_length, x_radius, y_radius, normalize
):
    """Calculate the angle in degrees from a point (x, y) relative to the center of an ellipse."""
    # Normalize coordinates to a unit circle
    x_normalized = (x - center_x) / x_radius
    y_normalized = (y - center_y) / y_radius

    angle_radians = math.atan2(y_normalized, x_normalized)
    angle_degrees = math.degrees(angle_radians)
    return angle_degrees


def calculate_coordinates(center_x, center_y, x_radius, y_radius, angle_degrees, middle, total_length):
    angle_radians = math.radians(angle_degrees)
    y = center_y + y_radius * math.sin(angle_radians)
    x = center_x + x_radius * math.cos(angle_radians)

    return x, y


def calculate_angle_for_y(center_y, y_radius, y):
    """Calculate the angle in degrees for a given y-coordinate on an ellipse."""
    if center_y - y_radius <= y <= center_y + y_radius:
        # Calculate the arcsine of the normalized y-coordinate
        angle_radians = math.asin((y - center_y) / y_radius)
        angle_degrees = math.degrees(angle_radians)
        return angle_degrees
    else:
        return None  # Indicates the y-coordinate is outside the ellipse's bounds


def angle_from_middle(middle: float, total_length: int) -> float:
    """The angle of a feature middle (``position_angle``) wrapped into [0, 360) degrees."""
    return position_angle(middle, total_length) % 360.0


def _label_target_angle_unwrapped(label: CircularLabel, total_length: int) -> float:
    """The unwrapped angle a label aims at: its `target_angle_unwrapped` when a placer set one, else its feature middle's.

    The middle's angle is computed first in either case, so a label without `middle` raises KeyError.
    """
    return float(label.get("target_angle_unwrapped", position_angle(float(label["middle"]), total_length)))


def _angle_unwrapped_from_start(label: CircularLabel, total_length: int) -> float:
    """The angle of a label's start point near its target angle (`_start_angle_near`, `_label_target_angle_unwrapped`)."""
    return _start_angle_near(label, _label_target_angle_unwrapped(label, total_length))


def _start_angle_near(label: CircularLabel, reference_unwrapped: float) -> float:
    """The angle of a label's start point (the origin when unset), on the 360-degree branch nearest `reference_unwrapped`."""
    start_x = float(label.get("start_x", 0.0))
    start_y = float(label.get("start_y", 0.0))
    return normalize_angle_near_reference(math.degrees(math.atan2(start_y, start_x)), reference_unwrapped)


def angle_delta_deg(a: float, b: float) -> float:
    """Return the signed smallest angle delta from b to a in [-180, 180)."""
    return ((a - b + 180.0) % 360.0) - 180.0


def normalize_angle_near_reference(angle_deg: float, reference_unwrapped: float) -> float:
    """Project an angle to the nearest 360-degree branch around a reference angle."""
    normalized = angle_deg % 360.0
    return normalized + 360.0 * round((reference_unwrapped - normalized) / 360.0)


def _vertical_axis_distance_deg(angle_mod: float) -> float:
    """Return angular distance to the nearest vertical axis (90 or 270 degrees)."""
    return min(abs(angle_delta_deg(angle_mod, 90.0)), abs(angle_delta_deg(angle_mod, 270.0)))


def _current_half_from_x(x: float, axis_eps_px: float = HEMISPHERE_AXIS_EPS_PX) -> int:
    """Return +1 (right), -1 (left), or 0 (near vertical axis) from x-coordinate."""
    if x > axis_eps_px:
        return 1
    if x < -axis_eps_px:
        return -1
    return 0


def _preferred_half_for_label(
    label: CircularLabel,
    total_length: int,
    axis_neutral_deg: float = HEMISPHERE_AXIS_NEUTRAL_DEG,
) -> int:
    """
    Return preferred label half: +1 right, -1 left, or 0 (neutral near top/bottom).

    Prefer feature midpoint x when available so preference follows actual feature side.
    """
    feature_middle_x = label.get("feature_middle_x")
    if feature_middle_x is not None:
        feature_half = _current_half_from_x(float(feature_middle_x), axis_eps_px=HEMISPHERE_AXIS_EPS_PX)
        if feature_half != 0:
            return feature_half

    target_angle_mod = _label_target_angle_unwrapped(label, total_length) % 360.0
    if _vertical_axis_distance_deg(target_angle_mod) <= axis_neutral_deg:
        return 0
    return 1 if math.cos(math.radians(target_angle_mod)) >= 0 else -1


def _hemisphere_mismatch_metrics(
    labels: list[CircularLabel],
    total_length: int,
    axis_neutral_deg: float = HEMISPHERE_AXIS_NEUTRAL_DEG,
) -> tuple[int, float]:
    """
    Return (mismatch_count, weighted_mismatch_score) for hemisphere preference.

    Labels close to top/bottom are treated as neutral and excluded.
    """
    mismatch_count = 0
    weighted_score = 0.0
    for label in labels:
        weight = _label_hemisphere_mismatch_weight(label, total_length, axis_neutral_deg)
        if weight is None:
            continue
        mismatch_count += 1
        weighted_score += weight

    return mismatch_count, weighted_score


def _label_hemisphere_mismatch_weight(
    label: CircularLabel,
    total_length: int,
    axis_neutral_deg: float = HEMISPHERE_AXIS_NEUTRAL_DEG,
) -> float | None:
    """Return the mismatch weight of one label on the wrong half, or None when it is not."""
    preferred_half = _preferred_half_for_label(label, total_length, axis_neutral_deg)
    if preferred_half == 0:
        return None

    current_half = _current_half_from_x(float(label.get("start_x", 0.0)), axis_eps_px=HEMISPHERE_AXIS_EPS_PX)
    if current_half in (0, preferred_half):
        return None

    target_angle_mod = _label_target_angle_unwrapped(label, total_length) % 360.0
    distance_from_axis = _vertical_axis_distance_deg(target_angle_mod)
    return max(0.0, distance_from_axis - axis_neutral_deg)


def place_labels_on_arc_fc(
    labels: list[CircularLabel],
    center_x: float,
    center_y: float,
    x_radius: float,
    y_radius: float,
    start_angle: float,
    end_angle: float,
    total_length: int,
    spacing_px: float | None = None,
) -> list[CircularLabel]:
    requested_spacing_px = 2.0 if spacing_px is None else max(0.0, float(spacing_px))
    resolved_spacing_px = _effective_group_spacing_px(
        requested_spacing_px,
        legacy_spacing_px=2.0,
    )

    def check_overlap(label1: CircularLabel, label2: CircularLabel, total_length: int, margin: float) -> bool:
        effective_margin = minimum_bbox_gap_px(label1, label2, base_margin_px=max(margin, resolved_spacing_px))
        return _labels_overlap_at(label1, label2, total_length, _min_gap_margins(effective_margin))

    if not labels:
        return []

    for label in labels:
        label["_spacing_px"] = resolved_spacing_px
        label["_enforce_spacing_px"] = True

    rearranged_labels: list[CircularLabel] = []
    labels = sort_labels(labels)
    angle_step = LABEL_ANGLE_STEP_DEG
    max_shift = 25.0
    max_steps = int(max_shift / angle_step)
    min_order_gap = LABEL_MIN_ORDER_GAP_DEG
    prev_angle_unwrapped = -float("inf")
    # Peer pruning (output-preserving): a candidate is tested only against the placed labels whose
    # reach boxes meet its own; the margins of `check_overlap` are pair gaps at the 0.1 px base.
    pad = _reach_pad(_PairGaps(labels, base_margin_px=max(0.1, resolved_spacing_px)).largest)
    placed = _LabelPeers.empty(labels, pad)

    for label in labels:
        target_angle_unwrapped = position_angle(label["middle"], total_length)
        label["target_angle_unwrapped"] = target_angle_unwrapped
        lower_bound = prev_angle_unwrapped + min_order_gap
        best_x = None
        best_y = None
        best_overlaps = None
        best_angle_unwrapped = None

        for step in range(max_steps + 1):
            if step == 0:
                candidate_offsets = [0.0]
            else:
                offset = step * angle_step
                candidate_offsets = [offset, -offset]

            for offset in candidate_offsets:
                candidate_angle_unwrapped = target_angle_unwrapped + offset
                if candidate_angle_unwrapped < lower_bound:
                    continue
                candidate_x, candidate_y = calculate_coordinates(
                    center_x, center_y, x_radius, y_radius, candidate_angle_unwrapped, label["middle"], total_length
                )
                candidate = label.copy()
                candidate["start_x"] = candidate_x
                candidate["start_y"] = candidate_y

                overlap_count = 0
                for existing_idx in placed.near(placed.box(candidate)):
                    if check_overlap(candidate, rearranged_labels[existing_idx], total_length, 0.1):
                        overlap_count += 1

                if overlap_count == 0:
                    label["start_x"] = candidate_x
                    label["start_y"] = candidate_y
                    best_overlaps = 0
                    best_angle_unwrapped = candidate_angle_unwrapped
                    break

                if best_overlaps is None or overlap_count < best_overlaps:
                    best_x = candidate_x
                    best_y = candidate_y
                    best_overlaps = overlap_count
                    best_angle_unwrapped = candidate_angle_unwrapped

            if best_overlaps == 0:
                break

        if best_overlaps != 0:
            if best_angle_unwrapped is None:
                # Fallback: preserve ordering even when local placement is crowded.
                best_angle_unwrapped = lower_bound
                best_x, best_y = calculate_coordinates(
                    center_x, center_y, x_radius, y_radius, best_angle_unwrapped, label["middle"], total_length
                )
            label["start_x"] = best_x if best_x is not None else 0.0
            label["start_y"] = best_y if best_y is not None else 0.0

        label["angle_unwrapped"] = best_angle_unwrapped if best_angle_unwrapped is not None else lower_bound
        prev_angle_unwrapped = label["angle_unwrapped"]
        rearranged_labels.append(label)
        placed.add(label)

    return rearranged_labels


def euclidean_distance(x1, y1, x2, y2):
    return math.sqrt((x2 - x1) ** 2 + (y2 - y1) ** 2)


def sort_labels(labels: Iterable[CircularLabel]) -> list[CircularLabel]:
    return sorted(labels, key=lambda x: x["middle"])


def _legacy_place_labels_on_arc_fc(
    labels: list[CircularLabel],
    center_x: float,
    center_y: float,
    x_radius: float,
    y_radius: float,
    start_angle: float,
    end_angle: float,
    total_length: int,
    *,
    spacing_px: float,
) -> list[CircularLabel]:
    """
    Legacy placement strategy (from pre-93dc098 implementation).

    This remains as a fallback for dense cases where the new optimizer leaves
    unresolved overlaps. ``spacing_px`` is the circular label spacing: the
    vertical gap kept between neighbouring labels.
    """

    if not labels:
        return []

    rearranged_labels = []
    labels = sort_labels(labels)
    current_angle = -75.0
    increment = 0.1

    for idx, label in enumerate(labels):
        if idx == 0:
            label["start_x"], label["start_y"] = calculate_coordinates(
                center_x, center_y, x_radius, y_radius, current_angle, label["middle"], total_length
            )
            rearranged_labels.append(label)
            continue

        new_angle = current_angle + increment
        if new_angle < -75:
            new_angle = -75.0
        elif -75 <= new_angle < 85:
            if label["middle"] > (total_length / 2) or idx >= len(labels) * (2 / 3):
                new_angle = 85.0
        elif 85 < new_angle < 90:
            new_angle = 90.0
        if new_angle > 269:
            new_angle = 269.0

        x, y = calculate_coordinates(center_x, center_y, x_radius, y_radius, new_angle, label["middle"], total_length)
        # The previous label stays put while this one steps away from it. The step loop makes
        # no call per step (about 0.4 M steps per search, OV-870): the label's box offsets are
        # looked up once, and the coordinates and the interval test (`calculate_coordinates`,
        # `_bounds_overlap`) are inlined.
        prev_min_y, prev_max_y = _label_y_bounds(rearranged_labels[-1], total_length, spacing_px)
        prev_min_x, prev_max_x = _label_x_bounds(rearranged_labels[-1], 2)
        is_outer = label.get("is_inner", False) is False
        low_y, low_y_margin, high_y, high_y_margin = _label_y_offsets(
            float(label["middle"]), int(total_length), float(label["height_px"]), float(spacing_px), is_outer
        )
        right, left = _label_x_offsets(float(label["width_px"]), 2.0, is_outer)
        while True:
            min_y, max_y = (y + low_y) + low_y_margin, (y + high_y) + high_y_margin
            if not (max_y >= prev_min_y if min_y < prev_min_y else prev_max_y >= min_y):
                break
            low_x, low_x_margin, high_x, high_x_margin = right if x > 0 else left
            min_x, max_x = (x + low_x) + low_x_margin, (x + high_x) + high_x_margin
            if not (max_x >= prev_min_x if min_x < prev_min_x else prev_max_x >= min_x):
                break
            new_angle += 0.01
            radians = math.radians(new_angle)
            y = center_y + y_radius * math.sin(radians)
            x = center_x + x_radius * math.cos(radians)
        label["start_x"], label["start_y"] = x, y

        rearranged_labels.append(label)
        current_angle = new_angle

    return rearranged_labels


def _legacy_improved_label_placement_fc(
    labels: list[CircularLabel],
    ellipse: _LabelEllipse,
    start_angle: float,
    end_angle: float,
    *,
    y_margin: float,
    max_iterations: int = 10000,
) -> list[CircularLabel]:
    """
    Legacy local optimizer (from pre-93dc098 implementation).

    This solver is intentionally conservative and is used as a fallback to
    improve dense-label robustness.
    """
    # Locals, for the step loop below.
    center_x, center_y, x_radius, y_radius, total_length = (
        ellipse.center_x,
        ellipse.center_y,
        ellipse.x_radius,
        ellipse.y_radius,
        ellipse.total_length,
    )

    def feature_angle_scorer(label: CircularLabel) -> Callable[[float, float], float]:
        """Return the angle in degrees at the origin between the label's feature middle and a point."""
        v1_x = float(label["feature_middle_x"])
        v1_y = float(label["feature_middle_y"])
        mag1 = math.sqrt(v1_x**2 + v1_y**2)

        def angle_to(x: float, y: float) -> float:
            v2_x = float(x)
            v2_y = float(y)
            dot_product = v1_x * v2_x + v1_y * v2_y
            mag2 = math.sqrt(v2_x**2 + v2_y**2)
            if mag1 == 0 or mag2 == 0:
                return 0.0
            cos_angle = dot_product / (mag1 * mag2)
            return math.degrees(math.acos(max(-1.0, min(1.0, cos_angle))))

        return angle_to

    def check_overlap(label1: CircularLabel, label2: CircularLabel, total_length: int) -> bool:
        return y_overlap(label1, label2, total_length, y_margin) and x_overlap(
            label1, label2, minimum_margin=1
        )

    labels = sort_labels(labels)
    if len(labels) < 2:
        return labels

    # A label's evaluation reads only its own position and its two cyclic neighbours', so a
    # label that stayed put stays put until one of the three moves. Each pass visits the labels
    # from the last to the first, as before, but only those that can move: a label whose move
    # touches an index the pass has yet to reach is visited in this pass, others in the next.
    label_count = len(labels)
    to_visit: Iterable[int] = range(label_count)
    for _ in range(max_iterations):
        changes_made = False
        queued = set(to_visit)
        pending = [-index for index in queued]  # a max-heap of the indexes this pass visits
        heapq.heapify(pending)
        next_pass: set[int] = set()
        while pending:
            reverse_idx = -heapq.heappop(pending)
            idx = label_count - 1 - reverse_idx
            label = labels[reverse_idx]
            moved = False
            current_angle = calculate_angle_degrees(
                center_x,
                center_y,
                label["start_x"],
                label["start_y"],
                label["middle"],
                start_angle,
                end_angle,
                total_length,
                x_radius,
                y_radius,
                normalize=False,
            )

            feature_angle = feature_angle_scorer(label)
            current_score = feature_angle(label["start_x"], label["start_y"])

            if idx == 0:
                overlaps_prev = check_overlap(label, labels[reverse_idx - 1], total_length)
                overlaps_next = check_overlap(label, labels[0], total_length)
            elif 0 < idx < len(labels) - 1:
                overlaps_prev = check_overlap(labels[reverse_idx - 1], label, total_length)
                overlaps_next = check_overlap(label, labels[reverse_idx + 1], total_length)
            else:
                overlaps_prev = check_overlap(label, labels[-1], total_length)
                overlaps_next = check_overlap(label, labels[reverse_idx + 1], total_length)

            if overlaps_prev and overlaps_next:
                continue

            if overlaps_prev:
                direction = 1
            elif overlaps_next:
                direction = -1
            else:
                test_x_plus, test_y_plus = ellipse.start_at(current_angle + 1.0, label["middle"])
                score_plus = feature_angle(test_x_plus, test_y_plus)

                test_x_minus, test_y_minus = ellipse.start_at(current_angle - 1.0, label["middle"])
                score_minus = feature_angle(test_x_minus, test_y_minus)
                direction = 1 if abs(score_plus) < abs(score_minus) else -1

            # The labels this move must not run into; they stay put while this label steps.
            if idx == 0:
                prev_label, next_label = labels[reverse_idx - 1], labels[0]
            elif 0 < idx < len(labels) - 1:
                prev_label, next_label = labels[reverse_idx - 1], labels[reverse_idx + 1]
            else:
                prev_label, next_label = labels[-1], labels[reverse_idx + 1]
            if overlaps_prev:
                fixed_labels = [next_label]
            elif overlaps_next:
                fixed_labels = [prev_label]
            else:
                fixed_labels = [prev_label, next_label]
            fixed_bounds = [
                (*_label_y_bounds(other, total_length, y_margin), *_label_x_bounds(other, 1)) for other in fixed_labels
            ]
            # The step loop makes no call per step (about 0.5 M steps per search, OV-870): the
            # label's box offsets are looked up once, and the coordinates, the feature angle and
            # the interval test (`calculate_coordinates`, `feature_angle`, `_bounds_overlap`) are inlined.
            is_outer = label.get("is_inner", False) is False
            low_y, low_y_margin, high_y, high_y_margin = _label_y_offsets(
                float(label["middle"]), int(total_length), float(label["height_px"]), float(y_margin), is_outer
            )
            right, left = _label_x_offsets(float(label["width_px"]), 1.0, is_outer)
            feature_x, feature_y = float(label["feature_middle_x"]), float(label["feature_middle_y"])
            feature_norm = math.sqrt(feature_x**2 + feature_y**2)
            while True:
                new_angle = current_angle + direction * 0.05
                radians = math.radians(new_angle)
                new_y = center_y + y_radius * math.sin(radians)
                new_x = center_x + x_radius * math.cos(radians)
                norm = math.sqrt(new_x**2 + new_y**2)
                if feature_norm == 0 or norm == 0:
                    new_score = 0.0
                else:
                    cos_angle = (feature_x * new_x + feature_y * new_y) / (feature_norm * norm)
                    new_score = math.degrees(math.acos(max(-1.0, min(1.0, cos_angle))))
                if not abs(new_score) <= abs(current_score):
                    break

                min_y, max_y = (new_y + low_y) + low_y_margin, (new_y + high_y) + high_y_margin
                creates_new_overlap = False
                for other_min_y, other_max_y, other_min_x, other_max_x in fixed_bounds:
                    if not (max_y >= other_min_y if min_y < other_min_y else other_max_y >= min_y):
                        continue
                    low_x, low_x_margin, high_x, high_x_margin = right if new_x > 0 else left
                    min_x, max_x = (new_x + low_x) + low_x_margin, (new_x + high_x) + high_x_margin
                    if max_x >= other_min_x if min_x < other_min_x else other_max_x >= min_x:
                        creates_new_overlap = True
                        break
                if creates_new_overlap:
                    break
                label["start_x"], label["start_y"] = new_x, new_y
                current_angle = new_angle
                current_score = new_score
                changes_made = True
                moved = True
            if moved:
                next_pass.add(reverse_idx)
                for neighbour in ((reverse_idx - 1) % label_count, (reverse_idx + 1) % label_count):
                    if neighbour >= reverse_idx:
                        next_pass.add(neighbour)
                    elif neighbour not in queued:
                        queued.add(neighbour)
                        heapq.heappush(pending, -neighbour)
        if not changes_made:
            break
        to_visit = next_pass

    return labels


@dataclass(frozen=True, slots=True)
class _LabelEllipse:
    """The ellipse a set of labels sits on: its center and radii, and the record length that maps a feature to an angle."""

    total_length: int
    center_x: float
    center_y: float
    x_radius: float
    y_radius: float

    @classmethod
    def on_arc(cls, arc: LabelArc, total_length: int) -> _LabelEllipse:
        """The ellipse of a side's label arc (``label_arc``), whose centre lies on the x axis."""
        return cls(total_length, arc.center_x, 0, arc.x_radius, arc.y_radius)

    def start_at(self, angle_unwrapped: float, middle: float) -> tuple[float, float]:
        """The start point of a label at `angle_unwrapped` on the ellipse."""
        return calculate_coordinates(
            self.center_x, self.center_y, self.x_radius, self.y_radius, angle_unwrapped, middle, self.total_length
        )


class _ArcLabelField:
    """The labels of one arc in optimization order, and the questions the arc search asks of them.

    The search moves a label with `place_at` (or by writing its angle and position together).
    The overlapping pairs are kept until a label's position changes.
    """

    __slots__ = (
        "labels",
        "total_length",
        "max_pair_margin",
        "dense_inner",
        "_center_x",
        "_center_y",
        "_x_radius",
        "_y_radius",
        "_pair_gaps",
        "_pairs_positions",
        "_pairs_at_positions",
    )

    def __init__(self, labels: list[CircularLabel], ellipse: _LabelEllipse, pair_gaps: _PairGaps) -> None:
        self.labels = labels
        self.total_length = ellipse.total_length
        # Kept as plain attributes: `position_at` runs once per search candidate.
        self._center_x, self._center_y = ellipse.center_x, ellipse.center_y
        self._x_radius, self._y_radius = ellipse.x_radius, ellipse.y_radius
        self._pair_gaps = pair_gaps
        self.max_pair_margin = pair_gaps.largest
        # Inner dense sets take a coarser search grid (the labels' sides do not change while they move).
        self.dense_inner = len(labels) >= DENSE_INNER_RELAX_MIN_LABELS and all(
            bool(label.get("is_inner", False)) for label in labels
        )
        self._pairs_positions: tuple[tuple[float, float], ...] | None = None
        self._pairs_at_positions: list[tuple[int, int]] = []

    def position_at(self, angle: float) -> tuple[float, float]:
        """The label anchor (start_x, start_y) at `angle` on the arc."""
        return (
            self._center_x + self._x_radius * math.cos(math.radians(angle)),
            self._center_y + self._y_radius * math.sin(math.radians(angle)),
        )

    def place_at(self, label: CircularLabel, angle_unwrapped: float) -> None:
        """Move `label` to `angle_unwrapped`: its angle and its position."""
        label["angle_unwrapped"] = angle_unwrapped
        label["start_x"], label["start_y"] = self.position_at(angle_unwrapped)

    def pair_margins(self, idx1: int, idx2: int) -> OverlapMargins:
        """The margins at which labels `idx1` and `idx2` are tested: their minimum gap."""
        return _min_gap_margins(self._pair_gaps.gap(idx1, idx2))

    def overlaps(self, label1: CircularLabel, label2: CircularLabel, idx1: int, idx2: int) -> bool:
        """Whether `label1` and `label2`, at the places of labels `idx1` and `idx2`, overlap at their minimum gap."""
        return _labels_overlap_at(label1, label2, self.total_length, self.pair_margins(idx1, idx2))

    def overlap_indices(self, label_idx: int, *, full_scan: bool) -> set[int]:
        """The labels that the search checks against `label_idx`: every label, or its order neighbours."""
        n_labels = len(self.labels)
        checked_indices: set[int] = set()
        if full_scan:
            checked_indices = set(range(n_labels))
            checked_indices.discard(label_idx)
        else:
            # In angular-sorted order, most overlaps are local. Start with nearby labels.
            neighbor_span = 6
            for delta in range(1, neighbor_span + 1):
                checked_indices.add((label_idx - delta) % n_labels)
                checked_indices.add((label_idx + delta) % n_labels)
        return checked_indices

    def overlap_count(
        self,
        label_idx: int,
        candidate_label: CircularLabel | None = None,
        *,
        full_scan: bool = False,
        indices: Iterable[int] | None = None,
        cap: int | None = None,
    ) -> int:
        """Count overlaps with the checked labels (`indices`: a subset holding every one that can overlap)."""
        labels = self.labels
        current = candidate_label if candidate_label is not None else labels[label_idx]
        if len(labels) <= 1:
            return 0
        overlaps = self.overlaps
        count = 0
        for other_idx in self.overlap_indices(label_idx, full_scan=full_scan) if indices is None else indices:
            if other_idx == label_idx:
                continue
            if overlaps(current, labels[other_idx], label_idx, other_idx):
                count += 1
                if cap is not None and count > cap:
                    break
        return count

    def local_density_weight(self, label_idx: int) -> float:
        """1 plus the number of order neighbours whose targets lie within 8 degrees of this label's target."""
        dense_threshold_deg = 8.0
        labels = self.labels
        target = labels[label_idx]["target_angle_unwrapped"]
        close_neighbors = 0
        if label_idx > 0 and (target - labels[label_idx - 1]["target_angle_unwrapped"]) <= dense_threshold_deg:
            close_neighbors += 1
        if (
            label_idx < len(labels) - 1
            and (labels[label_idx + 1]["target_angle_unwrapped"] - target) <= dense_threshold_deg
        ):
            close_neighbors += 1
        return 1.0 + close_neighbors

    def is_dense_center(self, label_idx: int) -> bool:
        """Whether both order neighbours of `label_idx` have targets within 8 degrees of its target."""
        labels = self.labels
        if label_idx <= 0 or label_idx >= len(labels) - 1:
            return False
        dense_threshold_deg = 8.0
        left_gap = labels[label_idx]["target_angle_unwrapped"] - labels[label_idx - 1]["target_angle_unwrapped"]
        right_gap = labels[label_idx + 1]["target_angle_unwrapped"] - labels[label_idx]["target_angle_unwrapped"]
        return left_gap <= dense_threshold_deg and right_gap <= dense_threshold_deg

    def middle_proximity_penalty(self, label_idx: int, candidate_angle: float) -> float:
        """
        Penalize configurations where edge labels in a dense triplet are closer to
        their features than the center label.
        """
        labels = self.labels
        edge_delta = abs(candidate_angle - labels[label_idx]["target_angle_unwrapped"])
        penalty = 0.0

        center_right = label_idx + 1
        if center_right < len(labels) - 1 and self.is_dense_center(center_right):
            center_delta = abs(labels[center_right]["angle_unwrapped"] - labels[center_right]["target_angle_unwrapped"])
            if edge_delta < center_delta:
                penalty += center_delta - edge_delta

        center_left = label_idx - 1
        if center_left > 0 and self.is_dense_center(center_left):
            center_delta = abs(labels[center_left]["angle_unwrapped"] - labels[center_left]["target_angle_unwrapped"])
            if edge_delta < center_delta:
                penalty += center_delta - edge_delta
        return penalty

    def enforce_order(self) -> bool:
        """Keep the labels in feature order around the circle (`_keep_cyclic_order`); return whether any label moved."""
        angles = [float(label["angle_unwrapped"]) for label in self.labels]
        if not _keep_cyclic_order(angles, LABEL_MIN_ORDER_GAP_DEG):
            return False
        for label, angle in zip(self.labels, angles):
            if angle != label["angle_unwrapped"]:
                self.place_at(label, angle)
        return True

    def overlapping_pairs(self) -> list[tuple[int, int]]:
        """The overlapping label pairs where the labels are now (kept while no label moves)."""
        positions = _label_positions(self.labels)
        if positions != self._pairs_positions:
            self._pairs_positions = positions
            self._pairs_at_positions = list(
                _overlapping_label_pairs(
                    self.labels, self.total_length, padding=self.max_pair_margin, margins=self.pair_margins
                )
            )
        return self._pairs_at_positions

    def remaining_overlaps(self) -> int:
        """The number of overlapping label pairs."""
        return len(self.overlapping_pairs())

    def snapshot_angles(self) -> list[float]:
        """Every label's angle, to restore later."""
        return [float(label["angle_unwrapped"]) for label in self.labels]

    def restore_angles(self, angle_snapshot: list[float]) -> None:
        """Move every label back to its angle in `angle_snapshot`."""
        for idx, angle in enumerate(angle_snapshot):
            self.place_at(self.labels[idx], angle)

    def reset_angles_to_targets(self) -> None:
        """Move every label to its feature's angle, then restore the feature order."""
        for label in self.labels:
            self.place_at(label, float(label["target_angle_unwrapped"]))
        self.enforce_order()

    def placement_score(self) -> tuple[int, int, float]:
        """(overlapping pairs, labels on the wrong side, total angle from targets): lower is better."""
        mismatch_count, _ = _hemisphere_mismatch_metrics(self.labels, self.total_length)
        return (
            self.remaining_overlaps(),
            mismatch_count,
            sum(abs(float(label["angle_unwrapped"]) - float(label["target_angle_unwrapped"])) for label in self.labels),
        )


def _order_labels_for_arc(labels: list[CircularLabel], total_length: int, spacing_px: float) -> list[CircularLabel]:
    """Put sorted labels in optimization order and give each its target angle.

    Each label is tagged with `spacing_px`, its sorted index (`_opt_original_idx`) and a target angle
    that grows along the returned order (`target_angle_unwrapped`). The order starts after the
    largest gap between targets, so a dense cluster is not cut at the 0/360-degree seam.
    """
    for label in labels:
        label["_spacing_px"] = spacing_px
        label["_enforce_spacing_px"] = True
    for idx, label in enumerate(labels):
        label["_opt_original_idx"] = idx

    labels, targets = _seam_ordered_targets(labels, total_length)
    for label, target in zip(labels, targets):
        label["target_angle_unwrapped"] = target
    return labels


def _seam_ordered_targets(labels: list[CircularLabel], total_length: int) -> tuple[list[CircularLabel], list[float]]:
    """Sorted labels in arc order, and the target angle of each along that order.

    The order starts after the largest gap between the labels' feature angles, so a dense cluster
    is not cut at the 0/360-degree seam (the list itself when it already starts there). Each target
    is the feature angle on the first 360-degree branch above the previous target.
    """
    raw_targets = [position_angle(float(label["middle"]), total_length) for label in labels]
    if len(labels) > 2:
        gap_values = [raw_targets[idx + 1] - raw_targets[idx] for idx in range(len(labels) - 1)]
        gap_values.append(raw_targets[0] + 360.0 - raw_targets[-1])
        largest_gap_idx = max(range(len(gap_values)), key=gap_values.__getitem__)
        if largest_gap_idx < len(labels) - 1:
            rotate_by = largest_gap_idx + 1
            labels = labels[rotate_by:] + labels[:rotate_by]
            raw_targets = raw_targets[rotate_by:] + raw_targets[:rotate_by]
    targets: list[float] = []
    for raw_target in raw_targets:
        targets.append(_unwrap_above(raw_target, targets[-1]) if targets else raw_target)
    return labels, targets


def _unwrap_above(angle_deg: float, previous_unwrapped: float) -> float:
    """`angle_deg` on the first 360-degree branch above `previous_unwrapped`, starting from the branch nearest it."""
    unwrapped = normalize_angle_near_reference(angle_deg, previous_unwrapped)
    while unwrapped <= previous_unwrapped:
        unwrapped += 360.0
    return unwrapped


def _overlap_components(pairs: Iterable[tuple[int, int]], n_labels: int) -> list[list[int]]:
    """The connected groups (each sorted, in order of their lowest index) of labels joined by overlapping `pairs`."""
    adjacency: dict[int, set[int]] = {i: set() for i in range(n_labels)}
    for i, j in pairs:
        adjacency[i].add(j)
        adjacency[j].add(i)

    components: list[list[int]] = []
    visited: set[int] = set()
    for idx in range(n_labels):
        if idx in visited or not adjacency[idx]:
            continue
        stack = [idx]
        component: list[int] = []
        visited.add(idx)
        while stack:
            current = stack.pop()
            component.append(current)
            for neigh in adjacency[current]:
                if neigh not in visited:
                    visited.add(neigh)
                    stack.append(neigh)
        if component:
            components.append(sorted(component))
    return components


def _merge_close_components(components: list[list[int]], max_gap: int = 2) -> list[list[int]]:
    """Join label groups whose index ranges lie at most `max_gap` apart."""
    if not components:
        return []
    sorted_components = sorted((sorted(comp) for comp in components), key=lambda comp: comp[0])
    merged: list[list[int]] = [sorted_components[0]]
    for comp in sorted_components[1:]:
        if comp[0] - merged[-1][-1] <= max_gap:
            merged[-1] = sorted(set(merged[-1] + comp))
        else:
            merged.append(comp)
    return merged


class _ClusterRelaxPlan(NamedTuple):
    """The search grid of one cluster relaxation at one shift limit."""

    shift_limit_deg: float
    dense_inner: bool
    cluster_step_limit: int
    center_shift_steps: range
    center_delta_cap: float

    @classmethod
    def at(cls, shift_limit_deg: float, *, dense_inner: bool) -> _ClusterRelaxPlan:
        # Inner dense sets are the primary hot path; a coarser search grid keeps
        # near-identical placements while avoiding runaway overlap evaluations.
        limit_steps = int(shift_limit_deg / LABEL_ANGLE_STEP_DEG)
        cluster_step_limit = min(limit_steps, 10 if dense_inner else 40)
        center_shift_limit_steps = min(limit_steps, 16 if dense_inner else 48)
        return cls(
            shift_limit_deg,
            dense_inner,
            cluster_step_limit,
            range(-center_shift_limit_steps, center_shift_limit_steps + 1, 8 if dense_inner else 4),
            min(float(shift_limit_deg), RELAX_CENTER_DELTA_CAP_DEG),
        )


class _ClusterWindow(NamedTuple):
    """One overlapping cluster with its padding, and the label angles before it relaxes."""

    center: int
    indices: list[int]
    current_angles: list[float]
    at_angle: list[bool]
    """Whether each label's stored position is the one its angle gives (one that is not moves in every candidate)."""


def _relax_overlapping_clusters(field: _ArcLabelField, shift_limit_deg: float) -> bool:
    """
    When local single-label optimization stalls, nudge clusters as a group.
    This allows neighboring labels to move together while keeping the
    cluster center label relatively close to its feature.
    """
    labels = field.labels
    if len(labels) > HEAVY_CLUSTER_RELAX_MAX_LABELS:
        return False
    components = _merge_close_components(_overlap_components(field.overlapping_pairs(), len(labels)), max_gap=2)
    if not components:
        return False

    plan = _ClusterRelaxPlan.at(shift_limit_deg, dense_inner=field.dense_inner)
    changed = False
    for component in components:
        best_ordered = _relax_cluster(field, component, plan)
        if best_ordered is not None:
            for idx, label in enumerate(labels):
                field.place_at(label, best_ordered[idx])
            changed = True
    return changed


def _relax_cluster(field: _ArcLabelField, component: list[int], plan: _ClusterRelaxPlan) -> list[float] | None:
    """The best angles of every label when `component` (with its padding) moves as a group, or None."""
    labels = field.labels
    n_labels = len(labels)
    cluster_padding = min(6, max(2, len(component) + 1))
    current_angles = [float(label["angle_unwrapped"]) for label in labels]
    window = _ClusterWindow(
        component[len(component) // 2],
        list(range(max(0, component[0] - cluster_padding), min(n_labels - 1, component[-1] + cluster_padding) + 1)),
        current_angles,
        [
            field.position_at(angle) == (label["start_x"], label["start_y"])
            for label, angle in zip(labels, current_angles)
        ],
    )
    # Candidates are counted from the current pairs: only pairs with a label that moves can change.
    current_overlaps = _MovedLabelOverlaps(
        labels, field.overlapping_pairs(), field.overlaps, _reach_pad(field.max_pair_margin)
    )
    current_score = (
        current_overlaps.count,
        abs(labels[window.center]["angle_unwrapped"] - labels[window.center]["target_angle_unwrapped"]),
        sum(abs(labels[idx]["angle_unwrapped"] - labels[idx]["target_angle_unwrapped"]) for idx in window.indices),
    )
    best_score = current_score
    best_ordered: list[float] | None = None

    center_candidates = [window.center]
    if not plan.dense_inner and len(component) >= 2:
        center_candidates.append(component[0])
        center_candidates.append(component[-1])
    for center_idx in sorted(set(center_candidates)):
        for step in range(0, plan.cluster_step_limit + 1):
            spread = step * LABEL_ANGLE_STEP_DEG
            for shift_step in plan.center_shift_steps:
                candidate = _cluster_candidate_angles(field, plan, window, center_idx, spread, shift_step)
                if candidate is None:
                    continue
                ordered, center_delta = candidate
                overlap_total = current_overlaps.count_after_move(
                    _moved_cluster_labels(field, window, ordered), cap=best_score[0]
                )
                if overlap_total > best_score[0]:
                    continue
                candidate_score = (
                    overlap_total,
                    center_delta,
                    sum(abs(ordered[idx] - labels[idx]["target_angle_unwrapped"]) for idx in window.indices),
                )
                if candidate_score < best_score:
                    best_score = candidate_score
                    best_ordered = ordered
                if best_score[0] == 0:
                    break
            if best_score[0] == 0:
                break
        if best_score[0] == 0:
            break
    return best_ordered if best_ordered is not None and best_score < current_score else None


def _cluster_candidate_angles(
    field: _ArcLabelField,
    plan: _ClusterRelaxPlan,
    window: _ClusterWindow,
    center_idx: int,
    spread: float,
    shift_step: int,
) -> tuple[list[float], float] | None:
    """Every label's angle when the cluster spreads by `spread` around `center_idx` and shifts by `shift_step`.

    Returns the angles and the cluster center's distance from its target, or None when a label
    would leave its shift budget or the center would move more than the plan allows.
    """
    labels = field.labels
    shift_limit_deg = plan.shift_limit_deg
    center_shift = shift_step * LABEL_ANGLE_STEP_DEG
    ordered = list(window.current_angles)
    for idx in window.indices:
        rel = idx - center_idx
        distance_weight = 1.0 + 0.25 * max(0, abs(rel) - 1)
        target = float(labels[idx]["target_angle_unwrapped"])
        lower_bound = target - shift_limit_deg
        upper_bound = target + shift_limit_deg
        candidate = target + center_shift + (rel * spread * distance_weight)
        if candidate < lower_bound:
            candidate = lower_bound
        elif candidate > upper_bound:
            candidate = upper_bound
        ordered[idx] = candidate

    # Keep global ordering constraints valid.
    _keep_cyclic_order(ordered, LABEL_MIN_ORDER_GAP_DEG)

    # Respect per-label shift budget.
    for idx in range(len(labels)):
        if abs(ordered[idx] - float(labels[idx]["target_angle_unwrapped"])) > shift_limit_deg + 1e-6:
            return None

    center_delta = abs(ordered[window.center] - labels[window.center]["target_angle_unwrapped"])
    if center_delta > plan.center_delta_cap:
        return None
    return ordered, center_delta


def _moved_cluster_labels(
    field: _ArcLabelField, window: _ClusterWindow, ordered: list[float]
) -> dict[int, CircularLabel]:
    """Copies of the labels that `ordered` moves (or that are not at their angle), placed at their new angles."""
    labels = field.labels
    current_angles = window.current_angles
    at_angle = window.at_angle
    position_at = field.position_at
    moved: dict[int, CircularLabel] = {}
    for idx in range(len(labels)):
        if ordered[idx] != current_angles[idx] or not at_angle[idx]:
            moved_label = labels[idx].copy()
            moved_label["angle_unwrapped"] = ordered[idx]
            moved_label["start_x"], moved_label["start_y"] = position_at(ordered[idx])
            moved[idx] = moved_label
    return moved


_SWEEP_PROXIMITY_PENALTY_FACTOR = 4.0
"""The weight of `middle_proximity_penalty` against the weighted target distance in the sweep score."""


class _SweepPass(NamedTuple):
    """What one pass of the single-label sweep reads besides the field; `angles` and `reach_boxes` follow its moves."""

    shift_limit_deg: float
    max_steps: int
    full_scan: bool
    angles: list[float]
    reach_pad: float
    reach_boxes: list[Aabb | None]


def _optimize_with_shift_limit(
    field: _ArcLabelField, shift_limit_deg: float, *, full_scan_checks: bool, max_iterations: int
) -> None:
    """Move single labels toward their targets and out of overlaps within `shift_limit_deg`, then relax clusters."""
    labels = field.labels
    max_steps = int(shift_limit_deg / LABEL_ANGLE_STEP_DEG)
    # A label's evaluation reads only the labels of its overlap window (`overlap_indices`, which
    # holds its order neighbours): their positions and angles.
    skips = _SettledEvaluations(
        [[label_idx, *field.overlap_indices(label_idx, full_scan=full_scan_checks)] for label_idx in range(len(labels))]
    )
    for _ in range(max_iterations):
        changes_made = False
        positions_before = [label["start_x"] for label in labels]
        if field.enforce_order():
            changes_made = True
            skips.moved(
                label_idx for label_idx, label in enumerate(labels) if label["start_x"] is not positions_before[label_idx]
            )
        # Peer pruning (output-preserving): the overlap test is false for labels whose reach boxes are disjoint.
        reach_pad = _reach_pad(field.max_pair_margin)
        sweep = _SweepPass(
            shift_limit_deg,
            max_steps,
            full_scan_checks,
            [float(label["angle_unwrapped"]) for label in labels],
            reach_pad,
            [_label_reach_box(label, reach_pad) for label in labels],
        )
        for label_idx in sorted(range(len(labels)), key=field.local_density_weight):
            if not skips.needs_evaluation(label_idx):
                continue
            best = _improve_label_angle(field, label_idx, sweep)
            if best is None:
                continue
            label = labels[label_idx]
            label["start_x"] = best[1]
            label["start_y"] = best[2]
            label["angle_unwrapped"] = best[0]
            sweep.angles[label_idx] = best[0]
            sweep.reach_boxes[label_idx] = _label_reach_box(label, reach_pad)
            changes_made = True
            skips.moved((label_idx,))
        if not changes_made:
            break
    if len(labels) <= HEAVY_CLUSTER_RELAX_MAX_LABELS and field.remaining_overlaps() > 0:
        for _ in range(1 if field.dense_inner else 3):
            if not _relax_overlapping_clusters(field, shift_limit_deg):
                break
            if field.remaining_overlaps() == 0:
                break


def _improve_label_angle(
    field: _ArcLabelField, label_idx: int, sweep: _SweepPass
) -> tuple[float, float, float] | None:
    """The better (angle, x, y) of label `label_idx` from a sweep around its target, or None to stay."""
    label = field.labels[label_idx]
    current_angle = label["angle_unwrapped"]
    target_angle = label["target_angle_unwrapped"]
    current_overlaps = field.overlap_count(label_idx, full_scan=sweep.full_scan)
    current_target_delta = abs(current_angle - target_angle)
    current_middle_penalty = field.middle_proximity_penalty(label_idx, current_angle)
    current_leader_length = _leader_length_px(label, field.total_length)
    if current_overlaps == 0 and current_middle_penalty == 0 and current_target_delta == 0:
        return None

    step_positions = _sweep_positions(field, label_idx, target_angle, sweep)
    sweep_anchors = [(item[1], item[2]) for positions in step_positions for item in positions]
    if not sweep_anchors:
        return None
    peer_indices = touching_aabb_indices(
        sweep.reach_boxes,
        _label_reach_box(label, sweep.reach_pad, anchors=sweep_anchors),
        skip=label_idx,
        candidates=field.overlap_indices(label_idx, full_scan=sweep.full_scan),
    )
    anchor_weight = field.local_density_weight(label_idx)
    initial_score = (
        current_overlaps,
        anchor_weight * current_target_delta + _SWEEP_PROXIMITY_PENALTY_FACTOR * current_middle_penalty,
        current_leader_length,
        0.0,
    )
    best_score, best_position = _best_swept_position(
        field, label_idx, step_positions, peer_indices, anchor_weight, initial_score
    )
    return best_position if best_score < initial_score else None


def _sweep_positions(
    field: _ArcLabelField, label_idx: int, target_angle: float, sweep: _SweepPass
) -> list[list[tuple[float, float, float]]]:
    """The (angle, x, y) a label may take, by step away from its target, within its budget and feature order.

    Empty when no angle keeps the label between its neighbours.
    """
    order_lower, order_upper = _cyclic_order_bounds(sweep.angles, label_idx, LABEL_MIN_ORDER_GAP_DEG)
    lower_bound = max(target_angle - sweep.shift_limit_deg, order_lower)
    upper_bound = min(target_angle + sweep.shift_limit_deg, order_upper)
    if lower_bound > upper_bound:
        lower_bound, upper_bound = order_lower, order_upper
        if lower_bound > upper_bound:
            return []
    step_positions: list[list[tuple[float, float, float]]] = []
    for step in range(sweep.max_steps + 1):
        if step == 0:
            offsets = [0.0]
        else:
            offset = step * LABEL_ANGLE_STEP_DEG
            offsets = [offset, -offset]
        positions: list[tuple[float, float, float]] = []
        for offset in offsets:
            candidate_angle = target_angle + offset
            if not (lower_bound <= candidate_angle <= upper_bound):
                continue
            positions.append((candidate_angle, *field.position_at(candidate_angle)))
        step_positions.append(positions)
    return step_positions


def _best_swept_position(
    field: _ArcLabelField,
    label_idx: int,
    step_positions: list[list[tuple[float, float, float]]],
    peer_indices: Iterable[int],
    anchor_weight: float,
    initial_score: tuple[int, float, float, float],
) -> tuple[tuple[int, float, float, float], tuple[float, float, float] | None]:
    """The best score among the swept positions, and its position (None when none beats `initial_score`).

    A score is (overlaps, weighted target distance, leader length, move). The search stops at a
    position with no overlap, no target distance, no proximity penalty and no leader.
    """
    label = field.labels[label_idx]
    current_angle = label["angle_unwrapped"]
    target_angle = label["target_angle_unwrapped"]
    total_length = field.total_length
    overlap_count = field.overlap_count
    middle_proximity_penalty = field.middle_proximity_penalty
    penalty_factor = _SWEEP_PROXIMITY_PENALTY_FACTOR
    best_score = initial_score
    best_position: tuple[float, float, float] | None = None
    for positions in step_positions:
        for position in positions:
            candidate_angle, candidate_x, candidate_y = position
            label_copy = label.copy()
            label_copy["start_x"] = candidate_x
            label_copy["start_y"] = candidate_y

            # A candidate with more overlaps than the best, or a worse (overlaps, weighted
            # delta) prefix, cannot win; the rest of its score is then not needed.
            candidate_overlaps = overlap_count(label_idx, label_copy, indices=peer_indices, cap=best_score[0])
            if candidate_overlaps > best_score[0]:
                continue
            candidate_weighted_delta = (
                anchor_weight * abs(candidate_angle - target_angle)
                + penalty_factor * middle_proximity_penalty(label_idx, candidate_angle)
            )
            if (candidate_overlaps, candidate_weighted_delta) > best_score[:2]:
                continue
            candidate_score = (
                candidate_overlaps,
                candidate_weighted_delta,
                _leader_length_px(label_copy, total_length),
                abs(candidate_angle - current_angle),
            )
            if candidate_score < best_score:
                best_score = candidate_score
                best_position = position
            # The weighted delta is 0 only when both the target distance and the penalty are 0.
            if best_score[0] == 0 and best_score[1] == 0 and best_score[2] == 0:
                return best_score, best_position
    return best_score, best_position


def _separate_remaining_adjacent_overlaps(field: _ArcLabelField, shift_limit_deg: float) -> bool:
    """Push the labels on either side of each overlapping order neighbour pair apart, step by step, within budget."""
    labels = field.labels
    changed = False
    n_labels = len(labels)
    if n_labels < 2:
        return False
    angle_step = LABEL_ANGLE_STEP_DEG

    for _ in range(160):
        pass_changed = False
        for i in range(n_labels - 1):
            if not field.overlaps(labels[i], labels[i + 1], i, i + 1):
                continue

            pair_changed = False
            for _ in range(80):
                can_shift_left = True
                for k in range(0, i + 1):
                    target = float(labels[k]["target_angle_unwrapped"])
                    if labels[k]["angle_unwrapped"] - angle_step < target - shift_limit_deg - 1e-6:
                        can_shift_left = False
                        break

                can_shift_right = True
                for k in range(i + 1, n_labels):
                    target = float(labels[k]["target_angle_unwrapped"])
                    if labels[k]["angle_unwrapped"] + angle_step > target + shift_limit_deg + 1e-6:
                        can_shift_right = False
                        break

                if not can_shift_left and not can_shift_right:
                    break

                if can_shift_left:
                    for k in range(0, i + 1):
                        field.place_at(labels[k], labels[k]["angle_unwrapped"] - angle_step)
                if can_shift_right:
                    for k in range(i + 1, n_labels):
                        field.place_at(labels[k], labels[k]["angle_unwrapped"] + angle_step)

                field.enforce_order()
                if not field.overlaps(labels[i], labels[i + 1], i, i + 1):
                    pair_changed = True
                    break

            if pair_changed:
                pass_changed = True
                changed = True

        if not pass_changed:
            break

    return changed


def _resolve_arc_overlaps(field: _ArcLabelField, max_angle_shift_deg: float, max_iterations: int) -> None:
    """Run the arc search: sweeps at growing shift limits, adjacent separation, then two retries kept if better."""
    labels = field.labels
    relaxable = len(labels) <= HEAVY_CLUSTER_RELAX_MAX_LABELS
    shift_schedule = [min(float(max_angle_shift_deg), MAX_EXPANDED_SHIFT_DEG)]
    allow_full_scan_checks = (len(labels) <= FULL_SCAN_LABEL_LIMIT) and (not field.dense_inner)
    if relaxable:
        for extra_shift in (35.0, 45.0, 60.0):
            if extra_shift > shift_schedule[-1]:
                shift_schedule.append(extra_shift)

    for phase_idx, shift_limit in enumerate(shift_schedule):
        run_full_scan = allow_full_scan_checks and len(shift_schedule) > 1 and phase_idx == (len(shift_schedule) - 1)
        _optimize_with_shift_limit(field, shift_limit, full_scan_checks=run_full_scan, max_iterations=max_iterations)
        if field.remaining_overlaps() == 0:
            break

    if field.remaining_overlaps() > 0:
        for extra_shift in (75.0, MAX_EXPANDED_SHIFT_DEG):
            if extra_shift <= shift_schedule[-1]:
                continue
            _optimize_with_shift_limit(
                field, extra_shift, full_scan_checks=allow_full_scan_checks, max_iterations=max_iterations
            )
            shift_schedule.append(extra_shift)
            if field.remaining_overlaps() == 0:
                break

    widest_shift = max(shift_schedule)
    if relaxable and field.remaining_overlaps() > 0:
        _separate_remaining_adjacent_overlaps(field, widest_shift)

    # Continue from here, then restart from the targets; keep each result only when it scores better.
    for reset_to_targets in (False, True):
        if field.remaining_overlaps() > 0:
            baseline_angles = field.snapshot_angles()
            baseline_score = field.placement_score()
            if reset_to_targets:
                field.reset_angles_to_targets()
            _optimize_with_shift_limit(
                field, widest_shift, full_scan_checks=allow_full_scan_checks, max_iterations=max_iterations
            )
            if relaxable and field.remaining_overlaps() > 0:
                _separate_remaining_adjacent_overlaps(field, widest_shift)
            if field.placement_score() > baseline_score:
                field.restore_angles(baseline_angles)


def improved_label_placement_fc(
    labels: list[CircularLabel],
    ellipse: _LabelEllipse,
    start_angle: float,
    end_angle: float,
    y_margin: float = 0.3,
    max_angle_shift_deg: float = 25.0,
    max_iterations: int = 60,
    spacing_px: float | None = None,
):
    """Move labels placed on an arc toward their features and out of overlaps; returns them in sorted order."""
    labels = sort_labels(labels)
    if not labels:
        return []

    requested_spacing_px = 1.5 if spacing_px is None else max(0.0, float(spacing_px))
    resolved_spacing_px = _effective_group_spacing_px(
        requested_spacing_px,
        legacy_spacing_px=1.5,
    )
    labels = _order_labels_for_arc(labels, ellipse.total_length, resolved_spacing_px)
    field = _ArcLabelField(
        labels,
        ellipse,
        _PairGaps(labels, base_margin_px=max(float(y_margin), resolved_spacing_px)),
    )
    for label in labels:
        current_angle_mod = calculate_angle_degrees(
            ellipse.center_x,
            ellipse.center_y,
            label["start_x"],
            label["start_y"],
            label["middle"],
            start_angle,
            end_angle,
            ellipse.total_length,
            ellipse.x_radius,
            ellipse.y_radius,
            normalize=False,
        )
        field.place_at(
            label, normalize_angle_near_reference(current_angle_mod, float(label["target_angle_unwrapped"]))
        )
    field.enforce_order()

    _resolve_arc_overlaps(field, max_angle_shift_deg, max_iterations)

    field.enforce_order()
    labels = _refine_labels_to_preferred_hemisphere(labels, ellipse)
    labels = _polish_total_leader_distance(
        labels,
        ellipse,
        min_order_gap=LABEL_MIN_ORDER_GAP_DEG,
        angle_step_deg=LABEL_ANGLE_STEP_DEG,
        max_passes=8,
    )
    labels.sort(key=lambda x: x["_opt_original_idx"])
    for label in labels:
        label.pop("_opt_original_idx", None)
    return labels


def _cyclic_order_bounds(angles: Sequence[float], idx: int, min_gap: float) -> tuple[float, float]:
    """The open angle interval that keeps label ``idx`` between its neighbours in feature order.

    ``angles`` are the labels' unwrapped angles in feature order. The first and last labels are
    neighbours across the origin, so no label may pass another by wrapping around the circle.
    """
    last = len(angles) - 1
    lower = float(angles[idx - 1]) + min_gap if idx > 0 else float(angles[last]) - 360.0 + min_gap
    upper = float(angles[idx + 1]) - min_gap if idx < last else float(angles[0]) + 360.0 - min_gap
    return lower, upper


def _inner_order_bounds(bounds: tuple[float, float]) -> tuple[float, float]:
    """The order bounds of `_cyclic_order_bounds` pulled in by 1e-9 degrees at each end: a candidate angle
    keeps the feature order when it is above the first and below the second.

    Computed once per label, so the candidate loops compare against plain floats (no call per candidate).
    """
    lower_bound, upper_bound = bounds
    return lower_bound + 1e-9, upper_bound - 1e-9


def _keep_cyclic_order(angles: list[float], min_gap: float) -> bool:
    """Move ``angles`` in place into their `_cyclic_order_bounds`, keeping the first; return whether any moved.

    A forward pass lifts each label above the one before it; a backward pass then lowers the labels
    that passed the first label's place one turn later, so the chain spans less than a full circle.
    The backward pass ignores overshoots below 1e-9 degrees: ``(a + gap) - gap`` can round below ``a``,
    and lowering by that rounding would undo the forward pass on every call.
    """
    changed = False
    last = len(angles) - 1
    for idx in range(1, last + 1):
        lower, _ = _cyclic_order_bounds(angles, idx, min_gap)
        if angles[idx] < lower:
            angles[idx] = lower
            changed = True
    for idx in range(last, 0, -1):
        _, upper = _cyclic_order_bounds(angles, idx, min_gap)
        if angles[idx] > upper + 1e-9:
            angles[idx] = upper
            changed = True
    return changed


def _derive_monotonic_unwrapped_angles(
    labels: list[CircularLabel], total_length: int, *, stored: bool = False
) -> list[float]:
    """The unwrapped angles of labels in arc order: the first near its target angle, each next above the one before.

    By default a label's angle is the angle of its start point, which every pass after the ellipse stage moves on a
    circle around the origin (`circle_point`), so the start point is the one owner of where the label is; those passes
    do not keep `angle_unwrapped` in step with it. With ``stored`` it is `angle_unwrapped`: the ellipse stage's
    `_HemisphereRefine` and `_LeaderPolish` read the angle on the label ellipse (`_LabelEllipse.start_at`), which is
    not the start point's angle around the origin.
    """
    unwrapped_angles: list[float] = []
    prev_unwrapped: float | None = None

    for label in labels:
        if stored and "angle_unwrapped" in label:
            angle_raw = float(label["angle_unwrapped"])
        else:
            angle_raw = math.degrees(math.atan2(float(label["start_y"]), float(label["start_x"])))

        target_unwrapped = _label_target_angle_unwrapped(label, total_length)
        if prev_unwrapped is None:
            angle_unwrapped = normalize_angle_near_reference(angle_raw, target_unwrapped)
        else:
            angle_unwrapped = _unwrap_above(angle_raw, prev_unwrapped)
        unwrapped_angles.append(angle_unwrapped)
        prev_unwrapped = angle_unwrapped

    return unwrapped_angles


def _neighbor_min_gap_overlap_count(
    labels: list[CircularLabel],
    label_idx: int,
    candidate_label: CircularLabel,
    total_length: int,
) -> int:
    """Count min-gap overlaps for immediate neighbors only."""
    overlap_count = 0
    for neighbor_idx in (label_idx - 1, label_idx + 1):
        if neighbor_idx < 0 or neighbor_idx >= len(labels):
            continue
        if _labels_overlap(candidate_label, labels[neighbor_idx], total_length, use_min_gap=True):
            overlap_count += 1
    return overlap_count


class _InnerLabelQuality(NamedTuple):
    """The quality of a set of inner labels that the strict-order rebalance compares; fewer is better."""

    plain_overlap: int
    min_gap_overlap: int
    mismatch_count: int
    mismatch_weighted: float
    leader_bbox_collisions: int
    line_intersections: int

    def is_settled(self) -> bool:
        """At most a few labels sit on the wrong side and no two leaders cross."""
        return self.mismatch_count <= _INNER_REBALANCE_MISMATCHES_KEPT and self.line_intersections == 0

    def regresses_leaders(self, baseline: _InnerLabelQuality) -> bool:
        """These labels have more leader/label collisions or more leader crossings than `baseline`."""
        return (
            self.leader_bbox_collisions > baseline.leader_bbox_collisions
            or self.line_intersections > baseline.line_intersections
        )


def _inner_rebalance_metrics(
    labels: list[CircularLabel],
    total_length: int,
    plain_overlap: int | None = None,
) -> _InnerLabelQuality:
    """Return baseline/candidate quality metrics for strict-order inner rebalance.

    `plain_overlap`, when given, is the plain overlap count of these labels.
    """
    if plain_overlap is None:
        plain_overlap = _count_label_overlaps(labels, total_length, use_min_gap=False)
    min_gap_overlap = _count_label_overlaps(labels, total_length, use_min_gap=True)
    mismatch_count, mismatch_weighted = _hemisphere_mismatch_metrics(labels, total_length)
    labels_with_leaders = _assign_leader_start_points([label.copy() for label in labels], total_length)
    leader_bbox_collisions = _count_label_leader_line_collisions(
        labels_with_leaders,
        total_length,
        margin_px=LEADER_LABEL_COLLISION_MARGIN_PX,
    )
    leader_line_intersections = _count_leader_line_intersections(labels_with_leaders)
    return _InnerLabelQuality(
        plain_overlap,
        min_gap_overlap,
        mismatch_count,
        mismatch_weighted,
        leader_bbox_collisions,
        leader_line_intersections,
    )


_INNER_REBALANCE_MAX_PASSES = 6
"""The most block shifts the strict-order inner rebalance makes."""
_INNER_REBALANCE_MISMATCHES_KEPT = 3
"""The number of inner labels on the wrong side of the vertical axis that the rebalance leaves alone."""
_INNER_REBALANCE_SHIFTS_DEG = (
    0.25,
    0.5,
    0.75,
    1.0,
    1.5,
    2.0,
    3.0,
    4.0,
    5.0,
    6.0,
    8.0,
    10.0,
    12.0,
    14.0,
    16.0,
    18.0,
    20.0,
    22.0,
    24.0,
    26.0,
    28.0,
    30.0,
)
"""The block shifts the strict-order inner rebalance tries for each block and direction, smallest first, in degrees."""
_INNER_REBALANCE_FALLBACK_SHIFT_CAPS_DEG = (22.0, 23.0, 24.0, 25.0, 26.0, 27.0, 30.0)
"""The largest angle shifts the fixed-radius fallback of the inner rebalance tries, in degrees."""

_InnerLabelKey: TypeAlias = tuple[tuple[float, float, float, float, float, float, float, float, float, bool, bool], ...]
_InnerShiftScore: TypeAlias = tuple[int, int, float, int, int, int, int, float]
_InnerFallbackScore: TypeAlias = tuple[int, float, int, int, int, float]


class _InnerRebalanceMetrics:
    """The quality metrics of inner label sets, each computed once per set of label fields it reads."""

    __slots__ = ("total_length", "_quality", "_plain_overlap", "_mismatch")

    def __init__(self, total_length: int) -> None:
        self.total_length = total_length
        self._quality: dict[_InnerLabelKey, _InnerLabelQuality] = {}
        self._plain_overlap: dict[_InnerLabelKey, int] = {}
        self._mismatch: dict[_InnerLabelKey, tuple[int, float]] = {}

    @staticmethod
    def key(label_list: list[CircularLabel]) -> _InnerLabelKey:
        """The label fields the metrics read, in label order."""
        return tuple(
            (
                float(label.get("middle", 0.0)),
                float(label.get("start_x", 0.0)),
                float(label.get("start_y", 0.0)),
                float(label.get("middle_x", 0.0)),
                float(label.get("middle_y", 0.0)),
                float(label.get("width_px", 0.0)),
                float(label.get("height_px", 0.0)),
                float(label.get("feature_anchor_x", label.get("feature_middle_x", 0.0))),
                float(label.get("feature_anchor_y", label.get("feature_middle_y", 0.0))),
                bool(label.get("is_inner", False)),
                ("min_outer_start_radius_px" in label),
            )
            for label in label_list
        )

    def quality(self, label_list: list[CircularLabel]) -> _InnerLabelQuality:
        cache_key = self.key(label_list)
        cached = self._quality.get(cache_key)
        if cached is None:
            cached = _inner_rebalance_metrics(label_list, self.total_length, self._plain_overlap.get(cache_key))
            self._quality[cache_key] = cached
        return cached

    def plain_overlap(self, label_list: list[CircularLabel]) -> int:
        cache_key = self.key(label_list)
        cached = self._plain_overlap.get(cache_key)
        if cached is None:
            cached = _count_label_overlaps(label_list, self.total_length, use_min_gap=False)
            self._plain_overlap[cache_key] = cached
        return cached

    def mismatch(self, label_list: list[CircularLabel]) -> tuple[int, float]:
        cache_key = self.key(label_list)
        cached = self._mismatch.get(cache_key)
        if cached is None:
            cached = _hemisphere_mismatch_metrics(label_list, self.total_length)
            self._mismatch[cache_key] = cached
        return cached


class _InnerPlacement(NamedTuple):
    """Inner labels in feature order and their unwrapped angles, index for index."""

    labels: list[CircularLabel]
    angles: list[float]


class _InnerFocus(NamedTuple):
    """The label a rebalance pass moves first, whether it sits on the wrong side, and the shift directions to try."""

    label_idx: int
    half_bad: int
    directions: tuple[float, float]


def _wrong_half(preferred_half: int, label: CircularLabel) -> int:
    """1 when the label has a preferred side of the vertical axis and sits on the other side, else 0."""
    if preferred_half == 0:
        return 0
    current_half = _current_half_from_x(float(label["start_x"]), axis_eps_px=HEMISPHERE_AXIS_EPS_PX)
    return int(current_half not in (0, preferred_half))


def _inner_mismatch_priority(label: CircularLabel, total_length: int) -> tuple[float, float]:
    """Labels on the wrong side are moved first when their feature lies far from a vertical axis and far out."""
    target_angle_unwrapped = _label_target_angle_unwrapped(label, total_length)
    return _vertical_axis_distance_deg(target_angle_unwrapped % 360.0), abs(float(label["start_x"]))


def _inner_focus_index(labels: list[CircularLabel], total_length: int) -> int | None:
    """The label on the wrong side nearest a vertical axis, else the one whose leader crosses most others.

    None when no label is on the wrong side and no leaders cross.
    """
    mismatch_indices = [
        idx for idx, label in enumerate(labels) if _wrong_half(_preferred_half_for_label(label, total_length), label)
    ]
    if mismatch_indices:
        return max(mismatch_indices, key=lambda idx: _inner_mismatch_priority(labels[idx], total_length))
    labels_with_leaders = _assign_leader_start_points([label.copy() for label in labels], total_length)
    local_line_scores = [
        (_count_local_leader_line_intersections(labels_with_leaders, idx), idx) for idx in range(len(labels_with_leaders))
    ]
    if not local_line_scores:
        return None
    crossings, label_idx = max(local_line_scores)
    return label_idx if crossings > 0 else None


def _inner_focus(placement: _InnerPlacement, total_length: int) -> _InnerFocus | None:
    """The focus of the next rebalance pass; the direction toward the label's own feature is tried first."""
    label_idx = _inner_focus_index(placement.labels, total_length)
    if label_idx is None:
        return None
    focus_label = placement.labels[label_idx]
    current_angle = placement.angles[label_idx]
    preferred_half = _preferred_half_for_label(focus_label, total_length)
    target_angle_unwrapped = _label_target_angle_unwrapped(focus_label, total_length)
    delta_to_target = normalize_angle_near_reference(target_angle_unwrapped, current_angle) - current_angle
    if abs(delta_to_target) <= 1e-9:
        primary_direction = -1.0 if preferred_half < 0 else 1.0
    else:
        primary_direction = 1.0 if delta_to_target > 0.0 else -1.0
    return _InnerFocus(label_idx, _wrong_half(preferred_half, focus_label), (primary_direction, -primary_direction))


def _shift_inner_block(
    placement: _InnerPlacement,
    radii: list[float],
    block_start: int,
    block_end: int,
    shift_deg: float,
) -> _InnerPlacement:
    """Copies of the labels with labels `block_start`..`block_end` turned by `shift_deg` on their own radii."""
    candidate_labels = [item.copy() for item in placement.labels]
    candidate_angles = placement.angles.copy()
    for move_idx in range(block_start, block_end + 1):
        moved_angle = candidate_angles[move_idx] + shift_deg
        candidate_angles[move_idx] = moved_angle
        moved_label = candidate_labels[move_idx]
        moved_label["angle_unwrapped"] = moved_angle
        moved_label["start_x"], moved_label["start_y"] = circle_point(radii[move_idx], moved_angle)
    return _InnerPlacement(candidate_labels, candidate_angles)


def _half_progress_non_worsening(
    before_labels: list[CircularLabel],
    after_labels: list[CircularLabel],
    block_start: int,
    block_end: int,
    total_length: int,
) -> bool:
    """No moved label with a preferred side moves away from that side."""
    for move_idx in range(block_start, block_end + 1):
        preferred_half = _preferred_half_for_label(before_labels[move_idx], total_length)
        if preferred_half == 0:
            continue
        before_x = float(before_labels[move_idx]["start_x"])
        after_x = float(after_labels[move_idx]["start_x"])
        if (preferred_half * after_x) < ((preferred_half * before_x) - 1e-6):
            return False
    return True


@dataclass(frozen=True, slots=True)
class _InnerBlockShiftSearch:
    """The search of one rebalance pass: shift the focus label and the labels after it as one block.

    It tries every block end, both directions and every shift of `_INNER_REBALANCE_SHIFTS_DEG`, keeps
    feature order, and accepts a candidate only when it regresses no overlap, side or leader count
    and improves one of them.
    """

    placement: _InnerPlacement
    radii: list[float]
    focus: _InnerFocus
    baseline: _InnerLabelQuality
    metrics: _InnerRebalanceMetrics

    def best(self) -> _InnerPlacement | None:
        """The best candidate, or None. A candidate with no wrong side and no crossing ends the search."""
        best: tuple[_InnerShiftScore, _InnerPlacement] | None = None
        for block_end in range(self.focus.label_idx, len(self.placement.labels)):
            for direction in self.focus.directions:
                best = self._best_shift(block_end, direction, best)
                if best is not None and best[0][0] == 0 and best[0][1] == 0 and best[0][3] == 0:
                    return best[1]
        return None if best is None else best[1]

    def _best_shift(
        self,
        block_end: int,
        direction: float,
        best: tuple[_InnerShiftScore, _InnerPlacement] | None,
    ) -> tuple[_InnerShiftScore, _InnerPlacement] | None:
        """`best`, or a better candidate among the shifts of one block in one direction."""
        label_idx = self.focus.label_idx
        angles = self.placement.angles
        last_idx = len(self.placement.labels) - 1
        for shift_abs in _INNER_REBALANCE_SHIFTS_DEG:
            shift_deg = direction * shift_abs
            moved_start = angles[label_idx] + shift_deg
            moved_end = angles[block_end] + shift_deg
            if label_idx > 0 and moved_start <= (angles[label_idx - 1] + LABEL_MIN_ORDER_GAP_DEG):
                continue
            if block_end < last_idx and moved_end >= (angles[block_end + 1] - LABEL_MIN_ORDER_GAP_DEG):
                continue
            candidate = _shift_inner_block(self.placement, self.radii, label_idx, block_end, shift_deg)
            score = self._score(candidate.labels, block_end, shift_abs)
            if score is not None and (best is None or score < best[0]):
                best = (score, candidate)
        return best

    def _score(self, candidate_labels: list[CircularLabel], block_end: int, shift_abs: float) -> _InnerShiftScore | None:
        """The candidate's score, lower is better, or None when it regresses or improves nothing."""
        label_idx = self.focus.label_idx
        baseline = self.baseline
        total_length = self.metrics.total_length
        if not _half_progress_non_worsening(self.placement.labels, candidate_labels, label_idx, block_end, total_length):
            return None
        candidate_focus = candidate_labels[label_idx]
        candidate_half_bad = _wrong_half(_preferred_half_for_label(candidate_focus, total_length), candidate_focus)
        if candidate_half_bad > self.focus.half_bad:
            return None
        if self.metrics.plain_overlap(candidate_labels) > baseline.plain_overlap:
            return None
        if candidate_half_bad >= self.focus.half_bad and baseline.line_intersections == 0:
            candidate_mismatch_count_cheap, _ = self.metrics.mismatch(candidate_labels)
            if candidate_mismatch_count_cheap >= baseline.mismatch_count:
                return None
        quality = self.metrics.quality(candidate_labels)
        if quality.regresses_leaders(baseline):
            return None
        if not (
            quality.mismatch_count < baseline.mismatch_count
            or quality.line_intersections < baseline.line_intersections
            or candidate_half_bad < self.focus.half_bad
        ):
            return None
        return (
            quality.mismatch_count,
            candidate_half_bad,
            quality.mismatch_weighted,
            quality.line_intersections,
            quality.min_gap_overlap,
            quality.leader_bbox_collisions,
            block_end - label_idx,
            shift_abs,
        )


def _labels_keep_strict_order(label_list: list[CircularLabel], total_length: int) -> bool:
    """The labels' angles, unwrapped near their features, increase strictly in feature order."""
    ordered = sort_labels(label_list)
    prev_unwrapped: float | None = None
    for label in ordered:
        angle = math.atan2(float(label["start_y"]), float(label["start_x"]))
        target = position_angle_rad(label["middle"], total_length)
        angle_unwrapped = angle + (2.0 * math.pi) * round((target - angle) / (2.0 * math.pi))
        if prev_unwrapped is not None and angle_unwrapped <= prev_unwrapped:
            return False
        prev_unwrapped = angle_unwrapped
    return True


def _inner_fixed_radii_fallback(
    ordered_labels: list[CircularLabel],
    baseline: _InnerLabelQuality,
    metrics: _InnerRebalanceMetrics,
) -> list[CircularLabel] | None:
    """The best fixed-radius overlap resolution of the labels that keeps strict order and regresses nothing, or None."""
    total_length = metrics.total_length
    fallback_best_labels: list[CircularLabel] | None = None
    fallback_best_score: _InnerFallbackScore | None = None
    for max_shift_cap in _INNER_REBALANCE_FALLBACK_SHIFT_CAPS_DEG:
        candidate_labels = _resolve_outer_label_overlaps_with_fixed_radii(
            [label.copy() for label in ordered_labels],
            total_length,
            max_angle_shift_deg=max_shift_cap,
        )
        if not _labels_keep_strict_order(candidate_labels, total_length):
            continue
        if metrics.plain_overlap(candidate_labels) > baseline.plain_overlap:
            continue
        quality = metrics.quality(candidate_labels)
        if quality.regresses_leaders(baseline):
            continue
        if not (
            quality.mismatch_count < baseline.mismatch_count
            or quality.line_intersections < baseline.line_intersections
            or quality.min_gap_overlap < baseline.min_gap_overlap
        ):
            continue
        fallback_candidate_score = (
            quality.mismatch_count,
            quality.mismatch_weighted,
            quality.line_intersections,
            quality.min_gap_overlap,
            quality.leader_bbox_collisions,
            max_shift_cap,
        )
        if fallback_best_score is None or fallback_candidate_score < fallback_best_score:
            fallback_best_score = fallback_candidate_score
            fallback_best_labels = candidate_labels
    return fallback_best_labels


def _rebalance_inner_labels_strict_order(labels: list[CircularLabel], total_length: int) -> list[CircularLabel]:
    """
    Rebalance inner labels without overtaking, using suffix block pushes only.

    This pass preserves strict middle-order monotonicity and only accepts
    candidates that do not regress plain overlaps, leader/bbox collisions, or
    leader-line intersections.
    """
    if len(labels) < 2:
        return labels

    ordered_labels = sort_labels([label.copy() for label in labels])
    current_angles = _derive_monotonic_unwrapped_angles(ordered_labels, total_length)
    radii: list[float] = []
    for idx, label in enumerate(ordered_labels):
        current_angles[idx] = float(current_angles[idx])
        label["angle_unwrapped"] = current_angles[idx]
        radii.append(math.hypot(float(label["start_x"]), float(label["start_y"])))

    placement = _InnerPlacement(ordered_labels, current_angles)
    metrics = _InnerRebalanceMetrics(total_length)
    for _ in range(_INNER_REBALANCE_MAX_PASSES):
        baseline = metrics.quality(placement.labels)
        if baseline.is_settled():
            break
        focus = _inner_focus(placement, total_length)
        if focus is None:
            break
        shifted = _InnerBlockShiftSearch(placement, radii, focus, baseline, metrics).best()
        if shifted is None:
            break
        placement = shifted

    baseline = metrics.quality(placement.labels)
    if baseline.plain_overlap == 0 and baseline.is_settled():
        return placement.labels
    fallback_labels = _inner_fixed_radii_fallback(placement.labels, baseline, metrics)
    return placement.labels if fallback_labels is None else fallback_labels


class _HemisphereFocus(NamedTuple):
    """A label on the half away from its feature that may move, and how it stands where it is.

    `lower_bound` < angle < `upper_bound` keeps its feature order. `overlaps` counts its plain
    overlaps and `neighbor_overlaps` its min-gap overlaps with its two neighbours, where it is.
    """

    label_idx: int
    label: CircularLabel
    preferred_half: int
    lower_bound: float
    upper_bound: float
    target_angle_mod: float
    overlaps: int
    neighbor_overlaps: int


class _HemisphereShift(NamedTuple):
    """The focus label alone at a new place: a copy with its new start point, the angle there, the plain
    overlap total of the label set and the label's neighbour overlaps after the move."""

    label: CircularLabel
    angle_unwrapped: float
    plain_total: int
    neighbor_overlaps: int


class _HemisphereBlockShift(NamedTuple):
    """A block of labels around the focus label turned together: copies of every label and their angles,
    the plain overlap total and the focus label's neighbour overlaps after the move."""

    labels: list[CircularLabel]
    angles: list[float]
    plain_total: int
    neighbor_overlaps: int


@dataclass(frozen=True, slots=True)
class _HemisphereSettings:
    """The ellipse the labels sit on and the search settings of the hemisphere refinement."""

    ellipse: _LabelEllipse
    axis_neutral_deg: float
    axis_eps_px: float
    angle_step_deg: float
    max_steps: int
    block_max_steps: int


def _hemisphere_blocks(label_idx: int, label_count: int) -> list[tuple[int, int]]:
    """The index ranges a block shift tries: the label with one or two neighbours on one side, then one on
    each side, clipped to the labels, each range once."""
    blocks: list[tuple[int, int]] = []
    for block_start_raw, block_end_raw in (
        (label_idx - 1, label_idx),
        (label_idx, label_idx + 1),
        (label_idx - 2, label_idx),
        (label_idx, label_idx + 2),
        (label_idx - 1, label_idx + 1),
    ):
        block = (max(0, block_start_raw), min(label_count - 1, block_end_raw))
        if block[0] < block[1] and block not in blocks:
            blocks.append(block)
    return blocks


class _HemisphereRefine:
    """One run of the hemisphere refinement over `labels`, which it changes in place.

    It keeps the labels' unwrapped angles (`angles`, in feature order), the plain overlap total of
    the label set (`plain_total`) and the labels' reach-box peers (`peers`) up to date as labels move.
    """

    __slots__ = ("settings", "labels", "plain_total", "angles", "peers")

    def __init__(self, settings: _HemisphereSettings, labels: list[CircularLabel]) -> None:
        total_length = settings.ellipse.total_length
        self.settings = settings
        self.labels = labels
        self.plain_total = _count_label_overlaps(labels, total_length, use_min_gap=False)
        self.angles = _derive_monotonic_unwrapped_angles(labels, total_length, stored=True)
        # Peer pruning (output-preserving): the plain predicate is false for labels whose reach boxes are disjoint.
        self.peers = _LabelPeers.of(labels, _reach_pad(1.0))

    def refine(self, label_idx: int) -> None:
        """Move label `label_idx` onto its preferred half when it is on the other one: alone when it
        can, else (a near-axis label) in a small block with its neighbours."""
        focus = self._focus(label_idx)
        if focus is None:
            return
        shift = self._best_shift(focus)
        if shift is not None:
            if self._kept(focus, shift.plain_total, shift.neighbor_overlaps):
                self._apply_shift(focus, shift)
            return
        # Keep this block search intentionally small: it is only a fallback for near-axis labels
        # where tiny coordinated moves can fix side preference without overlap regressions.
        settings = self.settings
        if len(self.labels) > FULL_SCAN_LABEL_LIMIT or settings.block_max_steps <= 0:
            return
        if _vertical_axis_distance_deg(focus.target_angle_mod) > (settings.axis_neutral_deg + 4.0):
            return
        block = self._best_block_shift(focus)
        if block is not None and self._kept(focus, block.plain_total, block.neighbor_overlaps):
            self.labels[:] = block.labels
            self.peers = _LabelPeers.of(self.labels, self.peers.pad)
            self.angles = block.angles
            self.plain_total = block.plain_total

    def _plain_overlaps(self, label_idx: int, candidate_label: CircularLabel) -> int:
        """The plain overlaps of `candidate_label` in place of label `label_idx`."""
        peers = self.peers
        return _count_local_label_overlaps(
            self.labels,
            self.settings.ellipse.total_length,
            label_idx,
            candidate_label,
            use_min_gap=False,
            peers=peers.near(peers.box(candidate_label), skip=label_idx),
        )

    def _focus(self, label_idx: int) -> _HemisphereFocus | None:
        """Label `label_idx` when it sits on the half away from its feature, outside the neutral band
        and with room between its neighbours; else None."""
        settings = self.settings
        total_length = settings.ellipse.total_length
        label = self.labels[label_idx]
        preferred_half = _preferred_half_for_label(label, total_length, axis_neutral_deg=settings.axis_neutral_deg)
        if preferred_half == 0:
            return None
        if _current_half_from_x(float(label["start_x"]), axis_eps_px=settings.axis_eps_px) in (0, preferred_half):
            return None
        lower_bound, upper_bound = _cyclic_order_bounds(self.angles, label_idx, LABEL_MIN_ORDER_GAP_DEG)
        if lower_bound >= upper_bound:
            return None
        return _HemisphereFocus(
            label_idx,
            label,
            preferred_half,
            lower_bound,
            upper_bound,
            _label_target_angle_unwrapped(label, total_length) % 360.0,
            self._plain_overlaps(label_idx, label),
            _neighbor_min_gap_overlap_count(self.labels, label_idx, label, total_length),
        )

    def _kept(self, focus: _HemisphereFocus, plain_total: int, neighbor_overlaps: int) -> bool:
        """Whether a move is taken: an inner label moves only when it lowers its plain or neighbour overlaps."""
        return not (
            bool(focus.label.get("is_inner", False))
            and plain_total >= self.plain_total
            and neighbor_overlaps >= focus.neighbor_overlaps
        )

    def _best_shift(self, focus: _HemisphereFocus) -> _HemisphereShift | None:
        """The best place for the focus label alone, on its preferred half within its order bounds, or None.

        Offsets from its target angle grow by one step in both directions. A place may not raise the
        plain overlap total; places rank by (plain total, neighbour overlaps, |offset|). The search stops
        after the first step that has a place with no more neighbour overlaps than now.
        """
        settings = self.settings
        ellipse = settings.ellipse
        label_idx, label = focus.label_idx, focus.label
        lower_bound, upper_bound = focus.lower_bound, focus.upper_bound
        target_angle_mod, preferred_half, axis_eps_px = focus.target_angle_mod, focus.preferred_half, settings.axis_eps_px
        current_angle = self.angles[label_idx]
        best: _HemisphereShift | None = None
        best_score: tuple[int, int, float] | None = None
        for step in range(settings.max_steps + 1):
            if step == 0:
                offsets = [0.0]
            else:
                step_offset = step * settings.angle_step_deg
                offsets = [step_offset, -step_offset]
            for offset in offsets:
                candidate_angle_mod = (target_angle_mod + offset) % 360.0
                candidate_angle_unwrapped = normalize_angle_near_reference(candidate_angle_mod, current_angle)
                while candidate_angle_unwrapped <= lower_bound:
                    candidate_angle_unwrapped += 360.0
                while candidate_angle_unwrapped >= upper_bound and (candidate_angle_unwrapped - 360.0) > lower_bound:
                    candidate_angle_unwrapped -= 360.0
                if not (lower_bound < candidate_angle_unwrapped < upper_bound):
                    continue
                candidate_x, candidate_y = ellipse.start_at(candidate_angle_unwrapped, label["middle"])
                if _current_half_from_x(candidate_x, axis_eps_px=axis_eps_px) != preferred_half:
                    continue
                candidate_label = label.copy()
                candidate_label["start_x"] = candidate_x
                candidate_label["start_y"] = candidate_y
                plain_total = self.plain_total - focus.overlaps + self._plain_overlaps(label_idx, candidate_label)
                if plain_total > self.plain_total:
                    continue
                neighbor_overlaps = _neighbor_min_gap_overlap_count(
                    self.labels, label_idx, candidate_label, ellipse.total_length
                )
                score = (plain_total, neighbor_overlaps, abs(offset))
                if best_score is None or score < best_score:
                    best_score = score
                    best = _HemisphereShift(candidate_label, candidate_angle_unwrapped, plain_total, neighbor_overlaps)
            if best is not None and best.neighbor_overlaps <= focus.neighbor_overlaps:
                break
        return best

    def _apply_shift(self, focus: _HemisphereFocus, shift: _HemisphereShift) -> None:
        label = focus.label
        label["start_x"] = shift.label["start_x"]
        label["start_y"] = shift.label["start_y"]
        self.peers.move(focus.label_idx, label)
        if "angle_unwrapped" in label:
            label["angle_unwrapped"] = shift.angle_unwrapped
        self.angles[focus.label_idx] = shift.angle_unwrapped
        self.plain_total = shift.plain_total

    def _best_block_shift(self, focus: _HemisphereFocus) -> _HemisphereBlockShift | None:
        """The best turn of a block around the focus label by up to `block_max_steps` steps, or None.

        Turns rank by (plain total, neighbour overlaps, |turn|, block width). A block's search stops
        after the first step that has a turn with no more neighbour overlaps than now, and so does the
        search over blocks.
        """
        best: _HemisphereBlockShift | None = None
        best_score: tuple[int, int, float, int] | None = None
        for block_start, block_end in _hemisphere_blocks(focus.label_idx, len(self.labels)):
            for step in range(1, self.settings.block_max_steps + 1):
                step_offset = step * self.settings.angle_step_deg
                for delta in (step_offset, -step_offset):
                    candidate = self._block_candidate(focus, block_start, block_end, delta)
                    if candidate is None:
                        continue
                    score = (candidate.plain_total, candidate.neighbor_overlaps, abs(delta), block_end - block_start)
                    if best_score is None or score < best_score:
                        best_score = score
                        best = candidate
                if best is not None and best.neighbor_overlaps <= focus.neighbor_overlaps:
                    break
            if best is not None and best.neighbor_overlaps <= focus.neighbor_overlaps:
                break
        return best

    def _block_candidate(
        self, focus: _HemisphereFocus, block_start: int, block_end: int, delta: float
    ) -> _HemisphereBlockShift | None:
        """Copies of the labels with `block_start`..`block_end` turned by `delta` on the ellipse, or None
        when the turn breaks feature order, leaves the focus label off its preferred half or raises the
        plain overlap total."""
        settings = self.settings
        ellipse = settings.ellipse
        candidate_angles = self.angles.copy()
        for move_idx in range(block_start, block_end + 1):
            candidate_angles[move_idx] += delta
        if any(
            candidate_angles[check_idx] <= _cyclic_order_bounds(candidate_angles, check_idx, LABEL_MIN_ORDER_GAP_DEG)[0]
            for check_idx in range(len(candidate_angles))
        ):
            return None
        candidate_labels = [item.copy() for item in self.labels]
        for move_idx in range(block_start, block_end + 1):
            moved_label = candidate_labels[move_idx]
            moved_label["start_x"], moved_label["start_y"] = ellipse.start_at(
                candidate_angles[move_idx], moved_label["middle"]
            )
            if "angle_unwrapped" in moved_label:
                moved_label["angle_unwrapped"] = candidate_angles[move_idx]
        focus_x = float(candidate_labels[focus.label_idx]["start_x"])
        if _current_half_from_x(focus_x, axis_eps_px=settings.axis_eps_px) != focus.preferred_half:
            return None
        plain_total = _count_label_overlaps(candidate_labels, ellipse.total_length, use_min_gap=False)
        if plain_total > self.plain_total:
            return None
        neighbor_overlaps = _neighbor_min_gap_overlap_count(
            candidate_labels, focus.label_idx, candidate_labels[focus.label_idx], ellipse.total_length
        )
        return _HemisphereBlockShift(candidate_labels, candidate_angles, plain_total, neighbor_overlaps)


def _refine_labels_to_preferred_hemisphere(
    labels: list[CircularLabel],
    ellipse: _LabelEllipse,
    *,
    axis_neutral_deg: float = HEMISPHERE_AXIS_NEUTRAL_DEG,
    axis_eps_px: float = HEMISPHERE_AXIS_EPS_PX,
    max_shift_deg: float = HEMISPHERE_REFINE_MAX_SHIFT_DEG,
    angle_step_deg: float = HEMISPHERE_REFINE_STEP_DEG,
) -> list[CircularLabel]:
    """
    Refine mismatched labels toward their preferred hemisphere without increasing plain overlaps.

    This is a lightweight post-pass and only touches labels that are clearly on the
    opposite side (outside the neutral top/bottom band). Labels are taken last to first, then
    first to last; a block shift replaces the label dicts of `labels` with moved copies.
    """
    if not labels:
        return labels

    settings = _HemisphereSettings(
        ellipse,
        axis_neutral_deg,
        axis_eps_px,
        angle_step_deg,
        max_steps=int(max_shift_deg / angle_step_deg),
        block_max_steps=int(min(max_shift_deg, 6.0) / angle_step_deg),
    )
    refine = _HemisphereRefine(settings, labels)
    for pass_order in (range(len(labels) - 1, -1, -1), range(len(labels))):
        for label_idx in pass_order:
            refine.refine(label_idx)
    return labels


_LeaderPolishScore: TypeAlias = tuple[int, int, int, float, float]
"""How a label set ranks in the leader polish, smallest first: plain overlaps, min-gap overlaps, labels on the half
away from their feature, the sum of leader lengths, and the sum of the labels' distances from their target angles."""
_LeaderPolishMove: TypeAlias = tuple[float, _LeaderPolishScore]
"""A move the leader polish accepts: the label's new unwrapped angle and the score of the label set after it."""


@dataclass(frozen=True, slots=True)
class _LeaderPolishSettings:
    """The ellipse the labels sit on and the step settings of the leader polish."""

    ellipse: _LabelEllipse
    min_order_gap: float
    angle_step_deg: float


class _LeaderPolishFocus(NamedTuple):
    """A label away from its target angle, how it stands where it is, and where it may go.

    `positions` are its candidate places (unwrapped angle, start_x, start_y), stepping from where it is
    toward its target and kept inside its feature-order bounds; `peers` are the labels whose reach boxes
    touch any of them. `plain` and `min_gap` count its overlaps where it is, `leader` is its leader
    length there, `target_delta` its distance from the target, and `others_mismatch` the labels other
    than this one on the half away from their feature.
    """

    label_idx: int
    label: CircularLabel
    target_angle: float
    positions: list[tuple[float, float, float]]
    peers: list[int]
    plain: int
    min_gap: int
    leader: float
    target_delta: float
    others_mismatch: int


def _angles_toward_target(current_angle: float, target_angle: float, angle_step_deg: float) -> list[float]:
    """The angles from `current_angle` toward `target_angle` in steps of `angle_step_deg`, ending at the target."""
    direction = 1.0 if target_angle > current_angle else -1.0
    max_steps = int(abs(target_angle - current_angle) / angle_step_deg)
    candidate_angles = [current_angle + direction * angle_step_deg * step for step in range(1, max_steps + 1)]
    if not candidate_angles or not math.isclose(candidate_angles[-1], target_angle, abs_tol=1e-9):
        candidate_angles.append(target_angle)
    return candidate_angles


class _LeaderPolish:
    """One run of the leader polish over `labels`, which it changes in place.

    It keeps the labels' unwrapped angles (`angles`, in feature order), their reach-box peers
    (`peers`) and the score of the label set (`score`) up to date as labels move. A move must keep
    the plain overlaps and the hemisphere mismatches from rising; the min-gap overlaps may rise by
    `DENSE_DISTANCE_COMPACTION_MIN_GAP_RELAX` above where the run started (`max_min_gap`) when the set
    has `DENSE_DISTANCE_COMPACTION_MIN_LABELS` labels or more (`relax_min_gap`).
    """

    __slots__ = ("settings", "labels", "peers", "angles", "relax_min_gap", "max_min_gap", "score")

    def __init__(self, settings: _LeaderPolishSettings, labels: list[CircularLabel]) -> None:
        total_length = settings.ellipse.total_length
        self.settings = settings
        self.labels = labels
        # Peer pruning (output-preserving): both overlap predicates are false for labels whose reach boxes are disjoint.
        self.peers = _LabelPeers.of(labels, _label_reach_pad(labels))
        self.angles = _derive_monotonic_unwrapped_angles(labels, total_length, stored=True)
        for idx, angle_unwrapped in enumerate(self.angles):
            labels[idx]["angle_unwrapped"] = angle_unwrapped
        plain_overlaps = _count_label_overlaps(labels, total_length, use_min_gap=False)
        min_gap_overlaps = _count_label_overlaps(labels, total_length, use_min_gap=True)
        self.relax_min_gap = len(labels) >= DENSE_DISTANCE_COMPACTION_MIN_LABELS
        self.max_min_gap = min_gap_overlaps + (DENSE_DISTANCE_COMPACTION_MIN_GAP_RELAX if self.relax_min_gap else 0)
        mismatch_count, _ = _hemisphere_mismatch_metrics(labels, total_length)
        leader_sum, _ = _leader_distance_score(labels, total_length)
        self.score: _LeaderPolishScore = (
            plain_overlaps,
            min_gap_overlaps,
            mismatch_count,
            leader_sum,
            _angle_deviation_score(labels, total_length)[0],
        )

    def polish(self, max_passes: int) -> None:
        """Up to `max_passes` passes over the labels, longest leader first, each moving a label to its best
        accepted place toward its target; stop after a pass that moves nothing."""
        labels = self.labels
        total_length = self.settings.ellipse.total_length
        for _ in range(max_passes):
            pass_changed = False
            label_order = sorted(
                range(len(labels)),
                key=lambda label_idx: _leader_length_px(labels[label_idx], total_length),
                reverse=True,
            )
            for label_idx in label_order:
                focus = self._focus(label_idx)
                if focus is None:
                    continue
                accepted = self._best_move(focus)
                if accepted is None:
                    continue
                self._move(label_idx, *accepted)
                pass_changed = True
            if not pass_changed:
                break

    def _focus(self, label_idx: int) -> _LeaderPolishFocus | None:
        """Label `label_idx` with its candidate places, when it is away from its target and has a place
        toward it between its neighbours; else None."""
        settings = self.settings
        ellipse = settings.ellipse
        total_length = ellipse.total_length
        labels = self.labels
        label = labels[label_idx]
        current_angle = self.angles[label_idx]
        target_angle = _label_target_angle_unwrapped(label, total_length)
        if math.isclose(current_angle, target_angle, abs_tol=1e-9):
            return None
        bounds = _cyclic_order_bounds(self.angles, label_idx, settings.min_order_gap)
        if bounds[0] >= bounds[1]:
            return None
        inner_lower, inner_upper = _inner_order_bounds(bounds)
        candidate_angles = _angles_toward_target(current_angle, target_angle, settings.angle_step_deg)
        peers = self.peers
        current_peers = peers.near(peers.kept_box(label_idx), skip=label_idx)
        current_plain = _count_local_label_overlaps(
            labels, total_length, label_idx, label, use_min_gap=False, peers=current_peers
        )
        current_min_gap = _count_local_label_overlaps(
            labels, total_length, label_idx, label, use_min_gap=True, peers=current_peers
        )
        current_leader = _leader_length_px(label, total_length)
        current_target_delta = abs(current_angle - target_angle)
        # The mismatch count always counts the current labels, so a move changes it by this label's own flag only.
        others_mismatch = self.score[2] - (_label_hemisphere_mismatch_weight(label, total_length) is not None)
        positions = [
            (candidate_angle, *ellipse.start_at(candidate_angle, label["middle"]))
            for candidate_angle in candidate_angles
            if not (candidate_angle <= inner_lower or candidate_angle >= inner_upper)
        ]
        if not positions:
            return None
        candidate_peers = peers.near(
            _label_reach_box(label, peers.pad, anchors=[(item[1], item[2]) for item in positions]), skip=label_idx
        )
        return _LeaderPolishFocus(
            label_idx,
            label,
            target_angle,
            positions,
            candidate_peers,
            current_plain,
            current_min_gap,
            current_leader,
            current_target_delta,
            others_mismatch,
        )

    def _best_move(self, focus: _LeaderPolishFocus) -> _LeaderPolishMove | None:
        """The best place of the focus label that keeps the plain overlaps and the hemisphere mismatches
        from rising: the lowest score below the current one without more min-gap overlaps, else (in a
        dense set) the shortest leaders and target distances with a few more min-gap overlaps
        (`_relaxed_move`); None when no place is better."""
        labels = self.labels
        total_length = self.settings.ellipse.total_length
        label_idx, label, target_angle = focus.label_idx, focus.label, focus.target_angle
        peers = focus.peers
        current_plain_for_label, current_min_gap_for_label = focus.plain, focus.min_gap
        current_leader, current_target_delta = focus.leader, focus.target_delta
        others_mismatch_count = focus.others_mismatch
        best_score = self.score
        plain_overlaps, min_gap_overlaps, hemisphere_mismatch_count, leader_sum, target_delta_sum = best_score
        max_allowed_min_gap_overlaps = self.max_min_gap
        allow_min_gap_relaxation = self.relax_min_gap
        peer_bounds: dict[tuple[int, float, float], LabelBounds] = {}
        best_strict: _LeaderPolishMove | None = None
        best_relaxed: tuple[float, _LeaderPolishScore, tuple[float, float, int]] | None = None
        for candidate_angle, candidate_x, candidate_y in focus.positions:
            candidate_label = label.copy()
            candidate_label["angle_unwrapped"] = candidate_angle
            candidate_label["start_x"], candidate_label["start_y"] = candidate_x, candidate_y

            candidate_plain_for_label = _count_local_label_overlaps(
                labels,
                total_length,
                label_idx,
                candidate_label,
                use_min_gap=False,
                peers=peers,
                peer_bounds=peer_bounds,
                cap=current_plain_for_label,
            )
            candidate_plain_total = plain_overlaps - current_plain_for_label + candidate_plain_for_label
            if candidate_plain_total > plain_overlaps:
                continue

            candidate_min_gap_for_label = _count_local_label_overlaps(
                labels,
                total_length,
                label_idx,
                candidate_label,
                use_min_gap=True,
                peers=peers,
                peer_bounds=peer_bounds,
                cap=max_allowed_min_gap_overlaps - min_gap_overlaps + current_min_gap_for_label,
            )
            candidate_min_gap_total = min_gap_overlaps - current_min_gap_for_label + candidate_min_gap_for_label
            if candidate_min_gap_total > max_allowed_min_gap_overlaps:
                continue

            candidate_leader = _leader_length_px(candidate_label, total_length)
            candidate_leader_sum = leader_sum - current_leader + candidate_leader
            candidate_target_delta = abs(candidate_angle - target_angle)
            candidate_target_delta_sum = target_delta_sum - current_target_delta + candidate_target_delta

            candidate_mismatch_count = others_mismatch_count + (
                _label_hemisphere_mismatch_weight(candidate_label, total_length) is not None
            )
            if candidate_mismatch_count > hemisphere_mismatch_count:
                continue

            candidate_score = (
                candidate_plain_total,
                candidate_min_gap_total,
                candidate_mismatch_count,
                candidate_leader_sum,
                candidate_target_delta_sum,
            )
            if candidate_min_gap_total <= min_gap_overlaps and candidate_score < best_score:
                if best_strict is None or candidate_score < best_strict[1]:
                    best_strict = (candidate_angle, candidate_score)
                continue
            if (
                allow_min_gap_relaxation
                and candidate_plain_total == plain_overlaps
                and candidate_mismatch_count <= hemisphere_mismatch_count
                and candidate_min_gap_total > min_gap_overlaps
            ):
                relaxed_cmp = (
                    candidate_leader_sum,
                    candidate_target_delta_sum,
                    candidate_min_gap_total,
                )
                if best_relaxed is None or relaxed_cmp < best_relaxed[2]:
                    best_relaxed = (candidate_angle, candidate_score, relaxed_cmp)

        if best_strict is None and best_relaxed is not None:
            return self._relaxed_move(best_relaxed[0], best_relaxed[1])
        return best_strict

    def _relaxed_move(self, angle_unwrapped: float, score: _LeaderPolishScore) -> _LeaderPolishMove | None:
        """The move to `angle_unwrapped`, which adds min-gap overlaps, when the label set's (leader sum,
        target distance sum, min-gap overlaps) after it ranks below the current ones; else None."""
        current = self.score
        if (score[3], score[4], score[1]) < (current[3], current[4], current[1]):
            return angle_unwrapped, score
        return None

    def _move(self, label_idx: int, angle_unwrapped: float, score: _LeaderPolishScore) -> None:
        """Put label `label_idx` at `angle_unwrapped` on the ellipse; the label set now scores `score`."""
        self.angles[label_idx] = angle_unwrapped
        label = self.labels[label_idx]
        label["angle_unwrapped"] = angle_unwrapped
        label["start_x"], label["start_y"] = self.settings.ellipse.start_at(angle_unwrapped, label["middle"])
        self.peers.move(label_idx, label)
        self.score = score


def _polish_total_leader_distance(
    labels: list[CircularLabel],
    ellipse: _LabelEllipse,
    *,
    min_order_gap: float = LABEL_MIN_ORDER_GAP_DEG,
    angle_step_deg: float = LABEL_ANGLE_STEP_DEG,
    max_passes: int = 8,
) -> list[CircularLabel]:
    """
    Reduce total leader length while preserving overlap/order/hemisphere quality.

    This is a conservative final pass that only accepts strictly better global
    scores and never regresses plain/min-gap overlaps or hemisphere mismatches.
    """
    if not labels:
        return labels
    settings = _LeaderPolishSettings(ellipse, min_order_gap, angle_step_deg)
    _LeaderPolish(settings, labels).polish(max_passes)
    return labels


def label_arc(
    feature_radius,
    genome_len,
    cfg: GbdrawConfig,
    strands,
    is_outer,
    arena_outer_radius: float | None = None,
    track_preset: str | None = None,
) -> LabelArc:
    """The ellipse one side's horizontal labels are placed on; the capacity check reads the same one."""

    track_type = _normalize_circular_track_preset(track_preset or cfg.canvas.circular.track_type)

    if is_outer:
        offset_config = cfg.labels.unified_adjustment.outer_labels
        x_radius_factor = cfg.labels.arc_x_radius_factor[track_type][strands][genome_len]
        y_radius_factor = cfg.labels.arc_y_radius_factor[track_type][strands][genome_len]
        default_center_x = cfg.labels.arc_center_x[track_type][genome_len]
    else:
        offset_config = cfg.labels.unified_adjustment.inner_labels
        x_radius_factor = cfg.labels.inner_arc_x_radius_factor[track_type][strands][genome_len]
        y_radius_factor = cfg.labels.inner_arc_y_radius_factor[track_type][strands][genome_len]
        default_center_x = cfg.labels.inner_arc_center_x[track_type][genome_len]

    x_radius_offset = offset_config.x_radius_offset
    y_radius_offset = offset_config.y_radius_offset

    if is_outer:
        x_radius = feature_radius * x_radius_factor * x_radius_offset
        y_radius = feature_radius * y_radius_factor * y_radius_offset
    else:
        x_radius = feature_radius * x_radius_factor * (2 - x_radius_offset)
        y_radius = feature_radius * y_radius_factor * (2 - y_radius_offset)

    # Optional "arena" override: scale the ellipse so it fits the desired outer radius (px).
    if arena_outer_radius is not None:
        arena_outer_radius = float(arena_outer_radius)
        if arena_outer_radius > 0:
            current_max = max(abs(x_radius), abs(y_radius))
            if current_max == 0:
                x_radius = arena_outer_radius
                y_radius = arena_outer_radius
            else:
                scale = arena_outer_radius / current_max
                x_radius *= scale
                y_radius *= scale
    return LabelArc(x_radius, y_radius, default_center_x)


def rearrange_labels_fc(
    labels: list[CircularLabel],
    feature_radius,
    total_length,
    genome_len,
    cfg: GbdrawConfig,
    strands,
    is_outer,
    inner_labels_enabled: bool,
    arena_outer_radius: float | None = None,
    spacing_px: float | None = None,
    track_preset: str | None = None,
    *,
    dense_outer_rows: DenseOuterRows = "legacy",
    probe: bool = False,
):
    """Place one side's external labels on their arc.

    ``dense_outer_rows`` chooses the row gap of the dense legacy packer for
    outer labels: ``"spaced"`` keeps the circular label spacing (OV-479),
    ``"legacy"`` keeps the 0.1 px gap of earlier releases. When the dense outer
    candidate overlaps and the caller can use that answer (a ``"spaced"``
    attempt, which falls back to ``"legacy"``, or a fit ``probe``), placement
    stops with :class:`CircularLabelProbeStopped` instead of trying the slower
    candidates.
    """
    arc = label_arc(feature_radius, genome_len, cfg, strands, is_outer, arena_outer_radius, track_preset)
    ellipse = _LabelEllipse.on_arc(arc, total_length)
    center_x, center_y, x_radius, y_radius = ellipse.center_x, ellipse.center_y, ellipse.x_radius, ellipse.y_radius
    start_angle = 0
    end_angle = 360

    sorted_labels = sorted(labels, key=lambda x: x["middle"])
    if not sorted_labels:
        return []
    label_spacing_px = _resolve_label_spacing_px(sorted_labels[0], base_margin_px=spacing_px)
    # OV-479: a spaced attempt keeps the circular label spacing between dense outer rows.
    legacy_row_gap_px = (
        max(label_spacing_px, LEGACY_MIN_ROW_GAP_PX)
        if is_outer and dense_outer_rows == "spaced"
        else LEGACY_MIN_ROW_GAP_PX
    )

    def _build_legacy_candidate() -> list[CircularLabel]:
        candidate_legacy = [label.copy() for label in sorted_labels]
        candidate_legacy = _legacy_place_labels_on_arc_fc(
            candidate_legacy,
            center_x,
            center_y,
            x_radius,
            y_radius,
            start_angle,
            end_angle,
            total_length,
            spacing_px=legacy_row_gap_px,
        )
        candidate_legacy = _legacy_improved_label_placement_fc(
            candidate_legacy, ellipse, start_angle, end_angle, y_margin=legacy_row_gap_px
        )
        candidate_legacy = sort_labels(candidate_legacy)
        return _refine_labels_to_preferred_hemisphere(candidate_legacy, ellipse)

    candidate_legacy = None
    legacy_score = None
    legacy_with_leaders: list[CircularLabel] | None = None
    legacy_leader_collisions: int | None = None
    is_dense = len(sorted_labels) >= LEGACY_PLACEMENT_LABEL_THRESHOLD

    # Very dense sets are better handled by the legacy strategy: it keeps labels
    # closer to feature angles and avoids expensive combinatorial relaxation.
    if is_dense:
        candidate_legacy = _build_legacy_candidate()
        if is_outer and (probe or dense_outer_rows == "spaced"):
            # The stop needs only the first part of the score (the plain overlaps).
            legacy_overlaps = _count_label_overlaps(candidate_legacy, total_length, use_min_gap=False)
            if legacy_overlaps > 0:
                raise CircularLabelProbeStopped(legacy_overlaps)
        legacy_score = _placement_score(candidate_legacy, total_length)
        if (not is_outer) and legacy_score[0] == 0:
            # Dense inner labels prioritize leader-collision-free readability and runtime over min-gap polishing.
            legacy_with_leaders = _assign_leader_start_points(
                [label.copy() for label in candidate_legacy],
                total_length,
            )
            legacy_leader_collisions = _count_label_leader_line_collisions(
                legacy_with_leaders,
                total_length,
                margin_px=LEADER_LABEL_COLLISION_MARGIN_PX,
            )
            if legacy_leader_collisions == 0:
                return legacy_with_leaders
        if is_outer and (not inner_labels_enabled) and legacy_score[0] == 0:
            return _assign_leader_start_points(candidate_legacy, total_length)
        if is_outer and legacy_score[0] == 0 and legacy_score[2] == 0:
            return _assign_leader_start_points(candidate_legacy, total_length)

    # Candidate A: current placement pipeline.
    candidate_current = [label.copy() for label in sorted_labels]
    candidate_current = place_labels_on_arc_fc(
        candidate_current,
        center_x,
        center_y,
        x_radius,
        y_radius,
        start_angle,
        end_angle,
        total_length,
        spacing_px=label_spacing_px,
    )
    candidate_current = improved_label_placement_fc(
        candidate_current, ellipse, start_angle, end_angle, spacing_px=label_spacing_px
    )
    candidate_current = _refine_labels_to_preferred_hemisphere(candidate_current, ellipse)
    best_labels = candidate_current
    best_score = _placement_score(candidate_current, total_length)

    # Always compare dense candidates when both are available.
    if candidate_legacy is not None and legacy_score is not None:
        if is_dense and (not is_outer) and legacy_score[0] == 0 and best_score[0] == 0:
            if legacy_with_leaders is None:
                legacy_with_leaders = _assign_leader_start_points(
                    [label.copy() for label in candidate_legacy],
                    total_length,
                )
            if legacy_leader_collisions is None:
                legacy_leader_collisions = _count_label_leader_line_collisions(
                    legacy_with_leaders,
                    total_length,
                    margin_px=LEADER_LABEL_COLLISION_MARGIN_PX,
                )
            current_with_leaders = _assign_leader_start_points(
                [label.copy() for label in candidate_current],
                total_length,
            )
            current_leader_collisions = _count_label_leader_line_collisions(
                current_with_leaders,
                total_length,
                margin_px=LEADER_LABEL_COLLISION_MARGIN_PX,
            )
            legacy_dense_score = _dense_inner_candidate_score(legacy_score, legacy_leader_collisions)
            current_dense_score = _dense_inner_candidate_score(best_score, current_leader_collisions)
            if legacy_dense_score < current_dense_score:
                best_labels = candidate_legacy
                best_score = legacy_score
        elif legacy_score < best_score:
            best_labels = candidate_legacy
            best_score = legacy_score

    return _assign_leader_start_points(best_labels, total_length)


# Where an embedded label's glyphs are tested against its feature's drawn outline: the ink's two ends and the points
# that cut the text into this many equal parts between them.
EMBEDDED_OUTLINE_SAMPLE_PARTS = 4


@dataclass(frozen=True)
class EmbeddedTextPath:
    """The circle an embedded label's text runs on (its baseline) and the way it runs.

    The baseline lies a quarter of the label's line box from the lane centre, the same offset for every label of one
    face and size (OV-1743): inside the centre in the upper half, where the text runs clockwise with its glyphs
    pointing outward, and outside it in the lower half, where the text runs anticlockwise (``reverse``) with its
    glyphs pointing inward, so it stays upright. ``LabelDrawer.embed_label`` draws this path and the embed test
    reads it.
    """

    baseline_radius_px: float
    reverse: bool


def embedded_text_path(
    center_radius_px: float, line_height_px: float, middle_bp: float, total_length: int
) -> EmbeddedTextPath:
    """The text path of an embedded label centred on ``middle_bp`` in a lane centred at ``center_radius_px``."""

    return _embedded_text_path_running(
        center_radius_px, line_height_px, 90 <= position_turn_angle(middle_bp, total_length) < 270
    )


def _embedded_text_path_running(center_radius_px: float, line_height_px: float, reverse: bool) -> EmbeddedTextPath:
    """The text path of an embedded label in a lane centred at ``center_radius_px`` that runs anticlockwise when
    ``reverse``."""

    offset = float(line_height_px) / 4
    return EmbeddedTextPath(float(center_radius_px) + offset if reverse else float(center_radius_px) - offset, reverse)


class EmbeddedGlyphBox(NamedTuple):
    """Where an embedded label's glyphs are painted, in px: along the text from the middle of its advance (the point
    ``text-anchor="middle"`` puts on the path's middle) and across it from the baseline, positive toward the glyphs'
    tops."""

    along_start_px: float
    along_end_px: float
    bottom_px: float
    top_px: float


def embedded_glyph_box(
    text: str, font_family: str, font_size: float, font_style: LabelFontStyle, box_width_px: float, line_height_px: float
) -> EmbeddedGlyphBox:
    """The painted glyphs of ``text`` (``text_ink``); without a readable font, the laid-out box less its gap
    (``CIRCULAR_LABEL_GAP_EM``) along the text and the line box centred on the lane across it."""

    size = float(font_size)
    ink = text_ink(text, font_family, "normal", font_style)
    if ink is not None:
        middle = 0.5 * ink.advance
        return EmbeddedGlyphBox((ink.left - middle) * size, (ink.right - middle) * size, ink.bottom * size, ink.top * size)
    half_width = 0.5 * max(0.0, float(box_width_px) - CIRCULAR_LABEL_GAP_EM * size)
    return EmbeddedGlyphBox(-half_width, half_width, -0.25 * float(line_height_px), 0.75 * float(line_height_px))


def _embedded_glyph_extent(
    path: EmbeddedTextPath, glyphs: EmbeddedGlyphBox
) -> tuple[tuple[float, float], tuple[float, float]]:
    """Where an embedded label's glyphs are painted on ``path``: their band (inner and outer radius, in px) and their
    two ends along the text, in px clockwise from the label's middle."""

    baseline = path.baseline_radius_px
    if path.reverse:
        return (baseline - glyphs.top_px, baseline - glyphs.bottom_px), (-glyphs.along_start_px, -glyphs.along_end_px)
    return (baseline + glyphs.bottom_px, baseline + glyphs.top_px), (glyphs.along_start_px, glyphs.along_end_px)


def _outline_edges_at(
    radii_at: Callable[[float], tuple[float, float]], position_bp: float, step_bp: float, total_length: int
) -> tuple[tuple[float, float], tuple[float, float]]:
    """An outline's inner and outer edge at a position, each with the factor a gap read along the ray from the centre
    is divided by to give the gap across the edge (an arrowhead's slanted edge comes nearer than the ray shows), its
    slope read ``step_bp`` to each side."""

    step_rad = 2 * math.pi * (2 * step_bp) / float(total_length)
    inner_px, outer_px = radii_at(position_bp)
    before = radii_at(position_bp - step_bp)
    after = radii_at(position_bp + step_bp)

    def across(edge_px: float, earlier: float, later: float) -> float:
        return math.hypot(1.0, (later - earlier) / step_rad / edge_px) if edge_px > 0.0 else 1.0

    return (inner_px, across(inner_px, before[0], after[0])), (outer_px, across(outer_px, before[1], after[1]))


def embedded_glyphs_outline_margin_px(
    path: EmbeddedTextPath,
    glyphs: EmbeddedGlyphBox,
    middle_bp: float,
    total_length: int,
    outline_radii_at: Callable[[float], tuple[float, float]],
    block_bp: tuple[float, float],
) -> float:
    """The least distance from an embedded label's glyphs to its feature's drawn outline; negative where the glyphs
    cross it.

    ``outline_radii_at`` gives the outline's inner and outer radius at a position (``circular_feature_edge_radii``):
    beside an arrowhead or on a narrowed shaft it lies inside the lane's edges. The glyphs are read at their two ends
    and at points between them (``EMBEDDED_OUTLINE_SAMPLE_PARTS``), each across the band from their bottom to their
    top at the baseline of ``path``. The gap along the ray from the centre is taken across the edge: an arrowhead's
    slanted edge comes nearer the glyphs than the ray shows. Along the text, the glyphs' two ends stay inside the
    block they are drawn on (``block_bp``, its start and end, clockwise), whose ends are radial edges; the gap there
    is read at the band's inner radius, where it is least.
    """

    baseline = path.baseline_radius_px
    if baseline <= 0.0:
        return -math.inf
    band, along_bp = _embedded_glyph_extent(path, glyphs)
    bp_per_px = float(total_length) / (2 * math.pi * baseline)
    # Half a pixel of arc on each side of a sample, where the edge's slope is read.
    step_bp = 0.5 * bp_per_px
    margin = math.inf
    for part in range(EMBEDDED_OUTLINE_SAMPLE_PARTS + 1):
        share = part / EMBEDDED_OUTLINE_SAMPLE_PARTS
        position = float(middle_bp) + (along_bp[0] + (along_bp[1] - along_bp[0]) * share) * bp_per_px
        (inner_px, inner_across), (outer_px, outer_across) = _outline_edges_at(
            outline_radii_at, position, step_bp, total_length
        )
        margin = min(margin, (band[0] - inner_px) / inner_across, (outer_px - band[1]) / outer_across)
    block_start = float(block_bp[0])
    block_span = span_over_origin(block_start, float(block_bp[1]), total_length)
    px_per_bp_inner = 2 * math.pi * band[0] / float(total_length)
    for along in along_bp:
        offset = (float(middle_bp) + along * bp_per_px - block_start) % float(total_length)
        if offset <= block_span:
            gap_bp = min(offset, block_span - offset)
        else:
            gap_bp = -min(offset - block_span, float(total_length) - offset)
        margin = min(margin, gap_bp * px_per_bp_inner)
    return margin


class EmbeddedObstacle(NamedTuple):
    """A drawn block of a feature drawn over an embedded label's own feature: the interval it covers (clockwise from
    ``start_bp`` to ``end_bp``, not over the origin: a piece of ``feature_block_intervals``) and its feature's outline
    in the lane the label reads (``circular_feature_edge_radii``)."""

    start_bp: float
    end_bp: float
    outline: CircularOutline


def embedded_glyphs_obstacle_margin_px(
    path: EmbeddedTextPath,
    glyphs: EmbeddedGlyphBox,
    middle_bp: float,
    total_length: int,
    obstacles: Sequence[EmbeddedObstacle],
) -> float:
    """The least distance from an embedded label's glyphs to the drawn shapes of the features drawn over its own
    feature (``obstacles``); negative where the glyphs run onto one, which hides them or crosses them with its
    outline (OV-4182).

    Where the glyphs and a shape share positions, the gap across the band is read at the two ends of that stretch;
    beside a shape, it is the larger of the gap along the text, at the band's inner radius, and the gap across the
    band at the shape's nearer end. A shape's steps (``CircularOutline``), where it is widest, are read the same way:
    across the band where the glyphs pass over one, and also along the text beside one.
    """

    baseline = path.baseline_radius_px
    if not obstacles:
        return math.inf
    if baseline <= 0.0:
        return -math.inf
    length = float(total_length)
    band, along_px = _embedded_glyph_extent(path, glyphs)
    bp_per_px = length / (2 * math.pi * baseline)
    first_bp = float(middle_bp) + min(along_px) * bp_per_px
    width_bp = abs(along_px[1] - along_px[0]) * bp_per_px
    px_per_bp_inner = 2 * math.pi * band[0] / length
    step_bp = 0.5 * bp_per_px

    def gap_across(outline: CircularOutline, position_bp: float) -> float:
        (inner_px, inner_across), (outer_px, outer_across) = _outline_edges_at(
            outline.radii_at, position_bp, step_bp, total_length
        )
        return max((inner_px - band[1]) / inner_across, (band[0] - outer_px) / outer_across)

    margin = math.inf
    for obstacle in obstacles:
        span_bp = obstacle.end_bp - obstacle.start_bp
        offset = (first_bp - obstacle.start_bp) % length
        if offset > span_bp and offset + width_bp > length:
            offset -= length
        low, high = max(offset, 0.0), min(offset + width_bp, span_bp)
        if low <= high:
            margin = min(
                margin,
                gap_across(obstacle.outline, obstacle.start_bp + low),
                gap_across(obstacle.outline, obstacle.start_bp + high),
            )
        else:
            after_bp, before_bp = offset - span_bp, length - offset - width_bp
            nearest_bp = obstacle.end_bp if after_bp <= before_bp else obstacle.start_bp
            margin = min(
                margin, max(min(after_bp, before_bp) * px_per_bp_inner, gap_across(obstacle.outline, nearest_bp))
            )
        for shoulder_bp in obstacle.outline.steps_bp:
            if (step := (shoulder_bp - obstacle.start_bp) % length) > span_bp:
                continue
            inner_px, outer_px = obstacle.outline.radii_at(shoulder_bp)
            along_gap_bp = max(offset - step, step - offset - width_bp)
            margin = min(margin, max(along_gap_bp * px_per_bp_inner, inner_px - band[1], band[0] - outer_px))
    return margin


# How finely an embedded label's position is searched along its feature when its centred glyphs cross the outline:
# this many steps over the block, then halving the step that crossed into the clear positions this many times.
EMBEDDED_SLIDE_STEPS = 128
EMBEDDED_SLIDE_REFINEMENTS = 12
# A slid label stops where its glyphs clear the outline by this much more than the clearance: the search ends on
# the edge of the clear positions, where the drawn arcs, read as chords, would come a thousandth of a pixel short.
EMBEDDED_SLIDE_SPARE_PX = 0.1


# A block refused for an embedded label (``_block_can_hold_glyphs``) is too short by more than this many px: the
# least gap at its ends, read by ``embedded_glyphs_outline_margin_px`` in floating point, stays below the clearance.
EMBEDDED_BLOCK_REFUSAL_TOLERANCE_PX = 1e-6


def _block_can_hold_glyphs(
    glyphs: EmbeddedGlyphBox, center_radius_px: float, line_height_px: float, total_length: int,
    block_bp: tuple[float, float], clearance_px: float,
) -> bool:
    """Whether some position in the block ``block_bp`` may hold an embedded label's glyphs ``clearance_px`` from both
    of its ends. The ends of the glyphs lie inside the block at most its span less their length apart from its ends,
    so the lesser of the two gaps that ``embedded_glyphs_outline_margin_px`` reads there, at the band's inner radius,
    is at most half that, whichever way the text runs; a block that cannot give it refuses the label at every
    position. Glyphs as long as the rest of the circle are not refused here (their ends may lie inside the block
    with the glyphs round the other side)."""

    length = float(total_length)
    span_bp = span_over_origin(float(block_bp[0]), float(block_bp[1]), total_length)
    for reverse in (False, True):
        path = _embedded_text_path_running(center_radius_px, line_height_px, reverse)
        if path.baseline_radius_px <= 0.0:
            continue
        band, along_px = _embedded_glyph_extent(path, glyphs)
        glyphs_bp = abs(along_px[1] - along_px[0]) * length / (2 * math.pi * path.baseline_radius_px)
        px_per_bp_inner = 2 * math.pi * band[0] / length
        if (
            px_per_bp_inner <= 0.0 or glyphs_bp >= length - span_bp
            or 0.5 * (span_bp - glyphs_bp) * px_per_bp_inner >= clearance_px - EMBEDDED_BLOCK_REFUSAL_TOLERANCE_PX
        ):
            return True
    return False


class EmbeddedPlace(NamedTuple):
    """Where an embedded label goes inside its feature (``embedded_label_place``): ``middle``, ``None`` when it goes
    outside; ``hidden_middle``, where its own drawn outline holds its glyphs when only the features drawn over its own
    keep it outside (``None`` otherwise): those features hide its letters there (OV-4182), and where it would print
    over another embedded label the record still stops as two overprinted embedded labels (LP-D52, OV-4292)."""

    middle: float | None
    hidden_middle: float | None = None


def embedded_label_place(
    glyphs: EmbeddedGlyphBox,
    center_radius_px: float,
    line_height_px: float,
    middle_bp: float,
    total_length: int,
    outline_radii_at: Callable[[float], tuple[float, float]],
    block_bp: tuple[float, float],
    clearance_px: float,
    obstacles: Callable[[], Sequence[EmbeddedObstacle]] = tuple,
) -> EmbeddedPlace:
    """Where an embedded label is drawn: centred on ``middle_bp`` when its glyphs lie in the visible part of its
    feature, clear of its drawn outline and of the shapes drawn over it (``obstacles()``, built only for a block that
    may hold the glyphs: ``_block_can_hold_glyphs``) by ``clearance_px``, else the
    nearest position along the block ``block_bp`` where they do; no ``middle`` when none does, and the label goes
    outside (OV-3649, OV-4182). When only the shapes drawn over it keep it outside, ``hidden_middle`` is where the
    outline alone holds it.

    Centred, the glyphs of a label near its feature's arrowhead can cross the narrowing outline while the rest of the
    block holds them: the label slides toward the block's other end. The positions step over the block
    (``EMBEDDED_SLIDE_STEPS``), and the first clear one moves back toward the centre while it stays clear
    (``EMBEDDED_SLIDE_REFINEMENTS``), keeping ``EMBEDDED_SLIDE_SPARE_PX`` to spare.
    """

    if not _block_can_hold_glyphs(glyphs, center_radius_px, line_height_px, total_length, block_bp, clearance_px):
        return EmbeddedPlace(None)
    drawn_over = obstacles()

    def place(shapes_over: Sequence[EmbeddedObstacle]) -> float | None:
        def clear(position_bp: float, spare_px: float = EMBEDDED_SLIDE_SPARE_PX) -> bool:
            path = embedded_text_path(center_radius_px, line_height_px, position_bp, total_length)
            return min(
                embedded_glyphs_outline_margin_px(path, glyphs, position_bp, total_length, outline_radii_at, block_bp),
                embedded_glyphs_obstacle_margin_px(path, glyphs, position_bp, total_length, shapes_over),
            ) >= clearance_px + spare_px

        if clear(middle_bp, 0.0):
            return float(middle_bp)
        span_bp = span_over_origin(float(block_bp[0]), float(block_bp[1]), total_length)
        span_px = 2 * math.pi * float(center_radius_px) * span_bp / float(total_length)
        if glyphs.along_end_px - glyphs.along_start_px + 2 * clearance_px >= span_px:
            return None
        start_offset = (
            (float(block_bp[0]) - float(middle_bp) + 0.5 * total_length) % total_length
        ) - 0.5 * total_length
        step_bp = span_bp / EMBEDDED_SLIDE_STEPS
        offsets = sorted(
            (start_offset + step_bp * step for step in range(EMBEDDED_SLIDE_STEPS + 1)),
            key=lambda offset: (abs(offset), offset),
        )
        for offset in offsets:
            if offset == 0.0 or not clear(float(middle_bp) + offset):
                continue
            near, far = offset - math.copysign(min(step_bp, abs(offset)), offset), offset
            for _ in range(EMBEDDED_SLIDE_REFINEMENTS):
                between = 0.5 * (near + far)
                if clear(float(middle_bp) + between):
                    far = between
                else:
                    near = between
            return float(middle_bp) + far
        return None

    middle = place(drawn_over)
    if middle is not None or not drawn_over:
        return EmbeddedPlace(middle)
    return EmbeddedPlace(None, place(()))


def _moved_inside(label: CircularLabel, middle_bp: float, total_length: int, slot_id: str | None) -> CircularLabel:
    """``label`` as it is drawn embedded at ``middle_bp``, by the features slot ``slot_id`` (OV-4181)."""

    inside = label.copy()
    shift_bp = float(middle_bp) - float(label["middle"])
    inside["preferred_middle"] = float(middle_bp)
    inside["preferred_angle_deg"] = position_turn_angle(middle_bp, total_length) % 360.0
    inside["middle"] = float(middle_bp)
    inside["start"] = float(label["start"]) + shift_bp
    inside["end"] = float(label["end"]) + shift_bp
    inside["is_embedded"] = True
    if slot_id is not None:
        inside["slot_id"] = slot_id
    return inside


@dataclass
class _PreparedLabels:
    """The labels ``prepare_label_list`` builds, each list in input order: ``embedded``, drawn inside their features;
    ``outer`` and ``inner``, drawn outside; and ``hidden``, the labels that only the features drawn over their own
    keep outside (``EmbeddedPlace.hidden_middle``), each with the label as it would be drawn inside."""

    embedded: list[CircularLabel] = field(default_factory=list)
    outer: list[CircularLabel] = field(default_factory=list)
    inner: list[CircularLabel] = field(default_factory=list)
    hidden: list[tuple[CircularLabel, CircularLabel]] = field(default_factory=list)

    def add(
        self,
        label: CircularLabel,
        place: EmbeddedPlace,
        slot_id: str | None,
        total_length: int,
        *,
        outer: bool,
        drawn_outside: bool,
    ) -> None:
        """File ``label`` by where ``place`` puts it: embedded, drawn by the slot ``slot_id`` whose lanes placed it
        (OV-4181); else outside on its ``outer`` or inner side when labels are ``drawn_outside``, and also as a hidden
        label where ``place`` has a ``hidden_middle``."""

        if place.middle is not None:
            if slot_id is not None:
                label["slot_id"] = slot_id
            self.embedded.append(label)
            return
        if place.hidden_middle is not None:
            self.hidden.append((label, _moved_inside(label, place.hidden_middle, total_length, slot_id)))
        if drawn_outside:
            label["is_inner"] = not outer
            (self.outer if outer else self.inner).append(label)

    def overprint_hidden(self, total_length: int, *, radial: bool) -> None:
        """Draw inside, as two overprinted embedded labels, each hidden label whose letters inside would meet another
        embedded or hidden label's, so the fit count stops the record and offers to separate overlapping features
        (LP-D52, OV-4292); the others stay outside (OV-4182). The lists keep their input order.

        Letters meet as the fit count reads them (``_touching``), with the external labels that the ``radial``
        placement will place. Those labels are read before the hidden labels leave them: once every one has left,
        no hidden label is left outside for the count's rule to differ on."""

        if not self.hidden:
            return
        inside = [label for _outside, label in self.hidden]
        shapes = [circular_label_shape(label, total_length).parts for label in (*self.embedded, *inside)]
        first = len(self.embedded)
        touching = _touching((*self.embedded, *inside, *self.outer, *self.inner), radial=radial)
        overprinted = sorted(
            {index - first for pair in overlapping_pairs(shapes, touching=touching) for index in pair if index >= first}
        )
        if not overprinted:
            return
        moved = {id(self.hidden[index][0]) for index in overprinted}
        self.outer[:] = [label for label in self.outer if id(label) not in moved]
        self.inner[:] = [label for label in self.inner if id(label) not in moved]
        self.embedded.extend(inside[index] for index in overprinted)
        self.embedded.sort(key=lambda label: int(label["input_order"]))


class _FeatureLanes(NamedTuple):
    """Where a record's labels read a feature's lane (inner, centre and outer radius, in px): in the lanes of the
    features slot they name their features on (``CircularLabelLanes``), or without one, from the configured preset's
    factors."""

    layout: CircularFeatureLayout | None
    radius: float
    total_length: int
    track_ratio: float
    cds_ratio: float
    offset: float
    track_type: str
    strandedness: bool

    def radii(self, feature_object: FeatureObject, strand: str) -> tuple[float, float, float]:
        """The lane of ``feature_object``'s track (``feature_radii_for_object``); without lanes, of its part on
        ``strand``."""

        if self.layout is not None:
            return feature_radii_for_object(feature_object, self.layout)
        factors = calculate_feature_position_factors_circular(
            self.total_length, strand, self.track_ratio, self.cds_ratio, self.offset, self.track_type,
            self.strandedness, int(getattr(feature_object, "feature_track_id", 0)),
        )
        return (
            self.radius * min(float(factors[0]), float(factors[2])),
            self.radius * float(factors[1]),
            self.radius * max(float(factors[0]), float(factors[2])),
        )


class _FeatureOutlines(NamedTuple):
    """How a record's features are drawn in a lane: their arrowheads' length (``resolve_circular_arrow_head_length_bp``)
    and their outlines (``circular_feature_edge_radii``)."""

    total_length: int
    head_length_ratio: ArrowHeadLengthRatio
    automatic_head_length_bp: float
    shaft_width_ratio: float

    @classmethod
    def for_record(cls, cfg: GbdrawConfig, total_length: int) -> _FeatureOutlines:
        """The outlines of a record of ``total_length`` bp drawn with the arrow geometry of ``cfg``."""

        arrow_geometry = cfg.objects.features.arrow_geometry
        return cls(
            total_length,
            arrow_geometry.head_length_ratio,
            calculate_circular_arrow_length(total_length),
            arrow_geometry.shaft_width_ratio,
        )

    def outline(self, feature_object: FeatureObject, radii_px: tuple[float, float, float]) -> CircularOutline:
        inner_px, center_px, outer_px = radii_px
        head_length_bp = resolve_circular_arrow_head_length_bp(
            self.head_length_ratio, abs(outer_px - inner_px), self.automatic_head_length_bp, self.total_length,
            center_px, self.shaft_width_ratio,
        )
        return circular_feature_edge_radii(
            feature_object, self.total_length, head_length_bp, radii_px, self.shaft_width_ratio
        )


# The drawn blocks of a record's features are indexed in this many equal stretches of the record.
DRAWN_BLOCK_INDEX_BINS = 1024


class _DrawnOver:
    """The drawn blocks (``feature_block_intervals``) of a record's features in the order the record group draws them
    (``feature_dict``'s order), to find the blocks of the features drawn over a feature: an embedded label's letters
    are seen only where no such block covers its own (OV-4182)."""

    def __init__(self, features: Sequence[FeatureObject], total_length: int) -> None:
        self._features = features
        self._length = int(total_length)
        self._blocks: list[tuple[int, FeatureLocationPart, float, float]] | None = None
        self._index = IntervalIndex(max(1.0, self._length / DRAWN_BLOCK_INDEX_BINS))

    def _indexed(self) -> list[tuple[int, FeatureLocationPart, float, float]]:
        if self._blocks is None:
            self._blocks = []
            for index, feature_object in enumerate(self._features):
                for block, start, end in feature_block_intervals(feature_object, self._length):
                    self._index.insert(len(self._blocks), Interval(start, end))
                    self._blocks.append((index, block, start, end))
        return self._blocks

    def over(
        self, index: int, block_bp: tuple[int, int]
    ) -> list[tuple[FeatureObject, FeatureLocationPart, float, float]]:
        """The drawn blocks of the features drawn after feature ``index`` that meet the interval ``block_bp``
        (clockwise, maybe over the origin), as ``(feature, block, start, end)`` in drawing order."""

        blocks = self._indexed()
        found: set[int] = set()
        for piece in split_circular_interval(block_bp[0] % self._length, block_bp[1] % self._length, self._length):
            for item in self._index.query(piece):
                later, _block, start, end = blocks[number := cast(int, item)]  # only int ids are inserted
                if later > index and start <= piece.end and end >= piece.start:
                    found.add(number)
        return [
            (self._features[later], block, start, end)
            for later, block, start, end in sorted((blocks[number] for number in found), key=lambda entry: entry[0::2])
        ]


def _embedded_obstacles(
    drawn_over: _DrawnOver,
    index: int,
    block_bp: tuple[int, int],
    lanes: _FeatureLanes,
    outlines: _FeatureOutlines,
) -> tuple[EmbeddedObstacle, ...]:
    """The drawn blocks of the features drawn over feature ``index`` across its block ``block_bp``, each with its
    feature's outline in the lanes the feature's label reads."""

    return tuple(
        EmbeddedObstacle(
            start,
            end,
            outlines.outline(
                feature_object,
                lanes.radii(feature_object, str(block.strand)),
            ),
        )
        for feature_object, block, start, end in drawn_over.over(index, block_bp)
    )


def prepare_label_list(
    feature_dict,
    total_length,
    radius,
    track_ratio,
    profile: CircularRenderProfile,
    *,
    outer_arena: tuple[float, float] | None = None,
    feature_track_ratio_factor_override: float | None = None,
    label_lanes: CircularLabelLanes = NO_LABEL_LANES,
    room: CircularLabelRadii | None = None,
    track_preset: str | None = None,
    feature_lane_direction: str | None = None,
    label_font_size: float | None = None,
    _candidate_cache: CircularLabelCandidateCache | None = None,
    record_transform: RecordDisplayTransform | None = None,
    label_pass: CircularLabelPass = "packed",
    definition_text: Sequence[Aabb] = (),
    label_filtering: Mapping[str, Any] | None = None,
    record_id: str | None = None,
) -> PlacedCircularLabels:
    """Return the record's drawn label list: embedded labels, then external labels.

    With ``label_pass`` "probe" (a fit search), horizontal placement raises
    :class:`CircularLabelProbeStopped` as soon as the dense outer candidate
    overlaps, because such a layout does not fit. Otherwise slight defects of
    the final horizontal layout are repaired locally (LP-D57), and the packer may place them as far as
    ``label_pass`` allows (``_drawn_placement``); ``definition_text``
    is the centre definition's lines, in the labels' coordinates.
    ``room`` (``circular_label_radii``): radial labels keep past its outer
    content radius and outside its inner reserve; horizontal outer labels and
    their leader elbows keep past its outer floor, a scale standing between the
    features and them (OV-3301).
    ``label_lanes``: the lanes outer and inner labels name their features on (``slots_label_lanes``); without
    them the labels read the configured preset's lane radii.
    ``label_filtering``: the compiled maps when the caller holds them.
    With ``record_id`` (a drawn placement, not a probe), horizontal outer and
    inner labels are first read against the room around the map
    (:func:`~gbdraw.labels.circular_capacity.check_label_capacity`), which may
    raise ``CircularLabelCapacityExceeded`` or warn before they are placed.
    """
    cfg = profile.config
    probe = label_pass == "probe"
    prepared = _PreparedLabels()
    embedded_labels, outer_labels, inner_labels = prepared.embedded, prepared.outer, prepared.inner
    if label_filtering is None:
        label_filtering = label_filter_maps(cfg.labels.filtering.as_dict())
    label_rendering = profile.label_rendering
    length_threshold = cfg.labels.length_threshold.circular
    length_param = determine_length_parameter(total_length, length_threshold)
    track_type = _normalize_circular_track_preset(track_preset or cfg.canvas.circular.track_type)
    lane_direction = (
        str(feature_lane_direction).strip().lower()
        if feature_lane_direction is not None
        else circular_feature_lane_direction_for_preset(track_type)
    )
    if lane_direction not in {"inside", "outside", "split"}:
        lane_direction = circular_feature_lane_direction_for_preset(track_type)
    strandedness = profile.strandedness
    resolve_overlaps = profile.resolve_overlaps
    displaced_lanes = any(
        getattr(feature, "placement", None) is not None
        and feature.placement.level > 0 and feature.placement.requested_target is not None
        for feature in feature_dict.values()
    )
    lane_clearance = (resolve_overlaps and not strandedness) or displaced_lanes
    # Outer labels also keep clear of each feature's own lane when their lanes lie outside the axis circle, in the
    # arena the labels would otherwise take (OV-3627): their leaders leave a feature at its outer edge and never run
    # under its neighbours, and their text stays off the lanes.
    outer_lane_clearance = lane_clearance or label_lanes.outer_past_axis

    strands = "separate" if strandedness else "single"
    inner_labels_enabled = profile.inner_labels_enabled
    radius_factor = cfg.labels.radius_factor[track_type][strands][length_param]
    inner_radius_factor = cfg.labels.inner_radius_factor[track_type][strands][length_param]

    font_family = cfg.objects.text.font_family
    font_size: float = (
        float(label_font_size)
        if label_font_size is not None
        else circular_label_font_size(cfg, total_length)
    )
    label_spacing_px = float(cfg.labels.spacing.circular)

    track_ratio_factor = (
        float(feature_track_ratio_factor_override)
        if feature_track_ratio_factor_override is not None
        else float(cfg.canvas.circular.track_ratio_factors[length_param][0])
    )
    cds_ratio, offset = calculate_cds_ratio(track_ratio, length_param, track_ratio_factor)
    feature_band_width_px = float(radius) * float(cds_ratio)
    effective_anchor_clearance_px = _effective_outer_middle_anchor_clearance_px(
        resolve_overlaps=lane_clearance,
        strandedness=bool(strandedness),
        lane_direction=lane_direction,
        feature_band_width_px=feature_band_width_px,
    )
    effective_text_clearance_px = _effective_outer_text_clearance_px(
        resolve_overlaps=lane_clearance,
        strandedness=bool(strandedness),
        lane_direction=lane_direction,
        feature_band_width_px=feature_band_width_px,
    )
    # An embedded label's glyphs keep clear of the inner edge of its feature's stroke.
    outline_clearance_px = 0.5 * float(cfg.objects.features.block_stroke_width.for_length_param(length_param))
    lanes_by_side = {
        outer: _FeatureLanes(layout, radius, total_length, track_ratio, cds_ratio, offset, track_type, strandedness)
        for outer, layout in ((True, label_lanes.outer), (False, label_lanes.inner))
    }
    outlines = _FeatureOutlines.for_record(cfg, total_length)
    drawn_over = _DrawnOver(tuple(feature_dict.values()), total_length)

    cached_candidates = (
        _candidate_cache.get("candidates")
        if _candidate_cache is not None
        else None
    )
    if isinstance(cached_candidates, tuple):
        candidates = cached_candidates
    else:
        candidates = build_circular_label_candidates(
            feature_dict,
            total_length,
            label_filtering,
            font_family=font_family,
            font_size=font_size,
            measure_text=_circular_label_box,
            label_style=profile.label_style,
            record_transform=record_transform,
            overrides_only=profile.labels_overrides_only,
        )
        if _candidate_cache is not None:
            _candidate_cache["candidates"] = candidates
    candidates_by_id = {candidate.stable_id: candidate for candidate in candidates}
    feature_ids = {
        key: feature.feature_hash for key, feature in feature_dict.items()
    }

    for input_order, (stable_id, feature_object) in enumerate(feature_dict.items()):
        candidate = candidates_by_id.get(str(stable_id))
        if candidate is None:
            continue
        else:
            feature_label_text = candidate.text
            longest_segment_start = int(candidate.segment_start_bp)
            longest_segment_end = int(candidate.segment_end_bp)
            longeset_segment_middle = float(candidate.segment_middle_bp)
            is_embedded = False
            label_middle: float = 0
            coordinate_strand = candidate.strand

            # Get track_id for overlap resolution
            track_id = getattr(feature_object, 'feature_track_id', 0)
            assignment = getattr(feature_object, "placement", None)
            is_outer_label = (feature_object.strand == "positive") or (inner_labels_enabled is False)
            if (
                assignment is not None and assignment.level > 0
                and lane_direction == "split" and inner_labels_enabled
            ):
                is_outer_label = assignment.side == "outward"
            feature_lanes = lanes_by_side[is_outer_label]
            feature_radii = feature_lanes.radii(feature_object, coordinate_strand)
            feature_inner_radius, feature_center_radius, feature_outer_radius = feature_radii
            # The text path of an embedded label: 1.1 times its laid-out box at the lane centre it is drawn on
            # (``feature_center_radius_px``), longer than its text, so no glyph falls off the path's end. Whether the
            # label goes inside its feature is decided by its glyphs against the drawn outline, below (OV-3649).
            bbox_width_px = candidate.width_px
            bbox_height_px = candidate.height_px
            label_middle = longeset_segment_middle
            label_as_feature_length = total_length * (1.1 * bbox_width_px) / (2 * math.pi * feature_center_radius)
            feature_angle_deg = position_angle(label_middle, total_length)
            feature_middle_x, feature_middle_y = circle_point(feature_center_radius, feature_angle_deg)
            feature_anchor_x: float = feature_middle_x
            feature_anchor_y: float = feature_middle_y
            feature_outline = outlines.outline(feature_object, feature_radii)
            # The feature's drawn outline at the label's angle: beside an arrowhead it lies inside the lane's edge.
            ink_inner_radius, ink_outer_radius = feature_outline.radii_at(label_middle)
            if is_outer_label:
                if outer_lane_clearance:
                    # Raised feature tracks look disconnected when leaders target the track center.
                    # Anchor to the outer edge so feature-to-label distance reads more naturally.
                    feature_anchor_x, feature_anchor_y = circle_point(ink_outer_radius, feature_angle_deg)
                # With an arena, its inner edge is the "anchor" radius for leader lines.
                middle_radius = (
                    float(outer_arena[0]) if outer_arena is not None else radius_factor * radius
                )
                if outer_lane_clearance:
                    middle_radius = max(
                        float(middle_radius),
                        float(
                            feature_outer_radius
                            + effective_anchor_clearance_px
                            + OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX
                        ),
                    )
                middle_x, middle_y = circle_point(middle_radius, feature_angle_deg)
            else:
                if lane_clearance:
                    # For displaced inner features, anchor leaders on the inner edge so lines
                    # do not cross over raised feature bodies.
                    feature_anchor_x, feature_anchor_y = circle_point(ink_inner_radius, feature_angle_deg)
                middle_x, middle_y = circle_point(inner_radius_factor * radius, feature_angle_deg)
            embedded_place = EmbeddedPlace(None) if label_rendering == "external_only" else embedded_label_place(
                embedded_glyph_box(
                    feature_label_text, font_family, font_size, candidate.font_style, bbox_width_px, bbox_height_px
                ),
                feature_center_radius,
                bbox_height_px,
                label_middle,
                total_length,
                feature_outline.radii_at,
                (longest_segment_start, longest_segment_end),
                outline_clearance_px,
                partial(
                    _embedded_obstacles,
                    drawn_over, input_order, (longest_segment_start, longest_segment_end), feature_lanes, outlines,
                ),
            )
            embedded_middle = embedded_place.middle
            is_embedded = embedded_middle is not None
            if label_rendering == "embedded_only" and not is_embedded and embedded_place.hidden_middle is None:
                continue
            label_middle = label_middle if embedded_middle is None else embedded_middle
            label_start = label_middle - (label_as_feature_length / 2)
            label_end = label_middle + (label_as_feature_length / 2)
            feature_id = feature_ids[stable_id]
            label_entry: CircularLabel = {
                "track_id": track_id,
                "label_text": feature_label_text,
                "feature_id": (
                    instance_svg_id(feature_id, feature_object.rendered_instance_index)
                    if feature_id and feature_object.rendered_instance_index is not None
                    else feature_id
                ),
                "stable_id": str(stable_id),
                "input_order": int(input_order),
                "preferred_middle": float(label_middle),
                "preferred_angle_deg": position_turn_angle(label_middle, total_length) % 360.0,
                "middle": label_middle,
                "start": label_start,
                "end": label_end,
                "middle_x": middle_x,
                "middle_y": middle_y,
                "feature_middle_x": feature_middle_x,
                "feature_middle_y": feature_middle_y,
                "feature_anchor_x": feature_anchor_x,
                "feature_anchor_y": feature_anchor_y,
                "feature_inner_radius_px": feature_inner_radius,
                "feature_center_radius_px": feature_center_radius,
                "feature_outer_radius_px": feature_outer_radius,
                "track_preset": track_type,
                "width_px": bbox_width_px,
                "height_px": bbox_height_px,
                "strand": coordinate_strand,
                "is_embedded": is_embedded,
                "font_size": font_size,
                "font_family": font_family,
                "font_style": candidate.font_style,
            }
            # Feature clearance of a displaced lane, for the external label stages.
            if outer_lane_clearance and is_outer_label:
                label_entry["min_outer_start_radius_px"] = float(
                    feature_outer_radius
                    + effective_text_clearance_px
                    + OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX
                )
            elif lane_clearance:
                label_entry["max_inner_start_radius_px"] = max(
                    0.0,
                    feature_inner_radius
                    - effective_text_clearance_px
                    - OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX,
                )
                label_entry["max_inner_middle_radius_px"] = max(
                    0.0,
                    feature_inner_radius
                    - effective_anchor_clearance_px
                    - OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX,
                )

            prepared.add(
                label_entry, embedded_place,
                label_lanes.outer_slot_id if is_outer_label else label_lanes.inner_slot_id, total_length,
                outer=is_outer_label, drawn_outside=label_rendering != "embedded_only",
            )
    prepared.overprint_hidden(total_length, radial=profile.label_placement == "radial")

    if profile.label_placement == "radial":
        outer_reserved_radius_px = 0.0
        if outer_arena is not None:
            outer_reserved_radius_px = max(float(outer_arena[0]), float(outer_arena[1]))
        if room is not None:
            outer_reserved_radius_px = max(outer_reserved_radius_px, float(room.outer_content_radius_px))

        radial_result = place_radial_labels(
            outer_labels,
            inner_labels if inner_labels_enabled else (),
            total_length=total_length,
            spacing_px=label_spacing_px,
            outer_reserved_radius_px=outer_reserved_radius_px,
            inner_reserved_outer_radius_px=float(room.inner_reserve_px) if room is not None else 0.0,
        )
        external_labels = [label.copy() for label in radial_result.labels]
        for label in external_labels:
            label["required_radius_growth_px"] = radial_result.required_radius_growth_px
            label["layout_collision_counts"] = (
                radial_result.text_collision_count,
                radial_result.leader_text_collision_count,
                radial_result.leader_crossing_count,
                radial_result.order_violation_count,
            )
        return PlacedCircularLabels(embedded_labels + external_labels)

    # The ellipses and the capacity value, derived once: the capacity check and the packer read them (CP-D04).
    outer_arc = label_arc(
        radius, length_param, cfg, strands, True, float(outer_arena[1]) if outer_arena is not None else None, track_type
    )
    inner_arc = label_arc(radius, length_param, cfg, strands, False, None, track_type)
    capacities: tuple[CircularLabelCapacity, ...] = () if probe else circular_label_capacity(
        outer_labels,
        inner_labels if inner_labels_enabled else (),
        outer_arc=outer_arc,
        inner_arc=inner_arc,
        outer_offsets=(
            float(cfg.labels.unified_adjustment.outer_labels.x_radius_offset),
            float(cfg.labels.unified_adjustment.outer_labels.y_radius_offset),
        ),
        font_size=font_size,
    )
    if record_id is not None and not probe and label_capacity_checked():
        check_label_capacity(record_id, capacities)

    def place_external_labels(
        dense_outer_rows: DenseOuterRows, packed: PackedSides | None = None
    ) -> list[CircularLabel]:
        """The external labels placed as today, or from the packer's sides (``packed``, CP-D04)."""
        outer_labels_rearranged = packed[0] if packed is not None else rearrange_labels_fc(
            [label.copy() for label in outer_labels],
            radius,
            total_length,
            length_param,
            cfg,
            strands,
            is_outer=True,
            inner_labels_enabled=inner_labels_enabled,
            arena_outer_radius=(float(outer_arena[1]) if outer_arena is not None else None),
            spacing_px=label_spacing_px,
            track_preset=track_type,
            dense_outer_rows=dense_outer_rows,
            probe=probe,
        )
        feature_outer_radius_intervals: list[tuple[float, float, float]] | None = (
            _build_outer_feature_radius_intervals(
                feature_dict,
                total_length,
                radius,
                track_ratio,
                profile,
                feature_track_ratio_factor_override=feature_track_ratio_factor_override,
                feature_layout=label_lanes.outer,
                track_preset=track_type,
            )
            if outer_lane_clearance
            else None
        )
        feature_inner_radius_intervals: list[tuple[float, float, float]] | None = (
            _build_inner_feature_radius_intervals(
                feature_dict,
                total_length,
                radius,
                track_ratio,
                profile,
                feature_track_ratio_factor_override=feature_track_ratio_factor_override,
                feature_layout=label_lanes.inner,
                track_preset=track_type,
            )
            if lane_clearance
            else None
        )
        # OV-3301, OV-3320: a track between the features and the outer labels holds them off as a feature track would.
        if room is not None and room.outer_floor_px > 0.0:
            feature_outer_radius_intervals = [
                *(feature_outer_radius_intervals or ()), (0.0, float(total_length), float(room.outer_floor_px))
            ]
        intervals = feature_outer_radius_intervals or []
        clear_text = partial(
            _hold_outer_text_clear, total_length=total_length, intervals=intervals, clearance_px=effective_text_clearance_px
        )
        clear_elbows = partial(
            _hold_outer_elbows_clear, total_length=total_length, intervals=intervals, clearance_px=effective_anchor_clearance_px
        )
        if feature_outer_radius_intervals is not None:
            outer_labels_rearranged = clear_text(outer_labels_rearranged)
            for _ in range(2):
                outer_labels_rearranged = _resolve_outer_label_overlaps_with_fixed_radii(outer_labels_rearranged, total_length)
                outer_labels_rearranged = clear_text(outer_labels_rearranged)
            outer_labels_rearranged = _resolve_outer_label_overlaps_with_fixed_radii(outer_labels_rearranged, total_length)
            outer_labels_rearranged = clear_text(outer_labels_rearranged)
            # Final overlap pass, then enforce outer clearances as the final priority.
            outer_labels_rearranged = _resolve_outer_label_overlaps_with_fixed_radii(outer_labels_rearranged, total_length)
            outer_labels_rearranged = clear_text(outer_labels_rearranged)
            outer_labels_rearranged = clear_elbows(outer_labels_rearranged)
            # Reconcile angular overlaps once more after stricter radial clearances.
            outer_labels_rearranged = _resolve_outer_label_overlaps_with_fixed_radii(outer_labels_rearranged, total_length)
            outer_labels_rearranged = clear_text(outer_labels_rearranged)
            outer_labels_rearranged = clear_elbows(outer_labels_rearranged)
        inner_labels_rearranged: list[CircularLabel] = []
        if inner_labels_enabled:
            inner_labels_rearranged = packed[1] if packed is not None else rearrange_labels_fc(
                [label.copy() for label in inner_labels],
                radius,
                total_length,
                length_param,
                cfg,
                strands,
                is_outer=False,
                inner_labels_enabled=inner_labels_enabled,
                spacing_px=label_spacing_px,
                track_preset=track_type,
            )
            if (not resolve_overlaps) and len(inner_labels_rearranged) >= 2:
                inner_labels_rearranged = _rebalance_inner_labels_strict_order(
                    inner_labels_rearranged,
                    total_length,
                )
            if feature_inner_radius_intervals is not None and inner_labels_rearranged:
                inner_labels_rearranged = _stabilize_inner_label_clearance(
                    inner_labels_rearranged,
                    total_length,
                    feature_inner_radius_intervals,
                    text_clearance_px=effective_text_clearance_px,
                    anchor_clearance_px=effective_anchor_clearance_px,
                )

        external_labels = outer_labels_rearranged + inner_labels_rearranged
        if external_labels:
            # Collision optimization assumes angularly ordered neighbors.
            external_labels_sorted = sorted(external_labels, key=lambda label: float(label["middle"]))
            assign_leader_start_points(external_labels_sorted, total_length)
            if packed is None:  # a packed side keeps its order and its leaders as packed
                _resolve_label_leader_line_collisions(
                    external_labels_sorted,
                    total_length,
                    margin_px=LEADER_LABEL_COLLISION_MARGIN_PX,
                    step_deg=LEADER_LABEL_SHIFT_STEP_DEG,
                    max_shift_deg=LEADER_LABEL_MAX_SHIFT_DEG,
                    max_passes=LEADER_LABEL_MAX_PASSES,
                    min_order_gap_deg=LABEL_MIN_ORDER_GAP_DEG,
                )
            reanchor_required = False
            if feature_outer_radius_intervals is not None and outer_labels_rearranged:
                outer_labels_rearranged = clear_text(outer_labels_rearranged)
                outer_labels_rearranged = clear_elbows(outer_labels_rearranged)
                outer_labels_rearranged = _resolve_outer_label_overlaps_with_fixed_radii(outer_labels_rearranged, total_length)
                outer_labels_rearranged = clear_text(outer_labels_rearranged)
                outer_labels_rearranged = clear_elbows(outer_labels_rearranged)
                reanchor_required = True
            if feature_inner_radius_intervals is not None and inner_labels_rearranged:
                inner_labels_rearranged = _stabilize_inner_label_clearance(
                    inner_labels_rearranged,
                    total_length,
                    feature_inner_radius_intervals,
                    text_clearance_px=effective_text_clearance_px,
                    anchor_clearance_px=effective_anchor_clearance_px,
                )
                reanchor_required = True
            if reanchor_required:
                assign_leader_start_points(external_labels_sorted, total_length)

        external_labels_ordered = sorted(
            outer_labels_rearranged + inner_labels_rearranged,
            key=lambda label: float(label["middle"]),
        )
        # The drawer reads leader starts from this final assignment.
        assign_leader_start_points(external_labels_ordered, total_length)
        return external_labels_ordered

    # OV-479 / LP-D45: dense outer rows keep the circular label spacing when the
    # drawn layout then fits; otherwise the record is placed as in earlier releases.
    if not (
        len(outer_labels) >= LEGACY_PLACEMENT_LABEL_THRESHOLD
        and max(label_spacing_px, LEGACY_MIN_ROW_GAP_PX) > LEGACY_MIN_ROW_GAP_PX
    ):
        final_labels = embedded_labels + place_external_labels("legacy")
    else:
        # A probe asks only whether either layout fits. It tries today's layout first
        # and stops when its dense rows overlap: wider spaced rows overlap as well.
        attempts: tuple[DenseOuterRows, ...] = ("legacy", "spaced") if probe else ("spaced", "legacy")
        final_labels = []
        for dense_outer_rows in attempts:
            try:
                attempt_labels = place_external_labels(dense_outer_rows)
            except CircularLabelProbeStopped:
                if dense_outer_rows == "legacy":
                    raise
                continue
            if circular_label_fits(attempt_labels, total_length).get("circular_outer", FITS).fits:
                final_labels = embedded_labels + attempt_labels
                break
            if dense_outer_rows == "legacy":
                final_labels = embedded_labels + attempt_labels
    if label_pass == "probe":
        return PlacedCircularLabels(final_labels)
    # LP-D57 repair (Q7: not in probes; Q2: not the spaced attempt), then the packer (CP-D04).
    return _drawn_placement(
        final_labels,
        total_length,
        definition_text,
        capacities,
        pack=partial(
            _pack_sides,
            sides=((outer_labels, outer_arc, True), (inner_labels if inner_labels_enabled else [], inner_arc, False)),
            total_length=total_length,
            spacing_px=label_spacing_px,
        ),
        place=lambda packed: embedded_labels + place_external_labels("legacy", packed),
        label_pass=label_pass,
    )


def _pack_sides(
    look: PackerLook,
    max_crossings: int,
    *,
    sides: tuple[tuple[Sequence[CircularLabel], LabelArc, bool], tuple[Sequence[CircularLabel], LabelArc, bool]],
    total_length: int,
    spacing_px: float,
) -> PackedSides | None:
    """The outer and the inner side packed in ``look``, or None when a side has no packing."""
    packed = [
        pack_side(labels, arc, look, _packer_side_rules(total_length, spacing_px, is_outer=is_outer, max_crossings=max_crossings))
        for labels, arc, is_outer in sides
    ]
    outer, inner = packed
    return None if outer is None or inner is None else (outer, inner)


def _drawn_placement(
    labels: list[CircularLabel],
    total_length: int,
    definition_text: Sequence[Aabb],
    capacities: Sequence[CircularLabelCapacity],
    *,
    pack: Callable[[PackerLook, int], PackedSides | None],
    place: Callable[[PackedSides], list[CircularLabel]],
    label_pass: DrawnLabelPass,
) -> PlacedCircularLabels:
    """A record's drawn labels: ``labels`` with their slight defects repaired (LP-D57), or packed (CP-D04).

    The defects are counted once. When the repair cannot clear them, one of them is movable (`RecordDefects.movable`:
    not among embedded labels only; the packer and the repair move only the horizontal labels, so no look could clear
    a defect among embedded labels, OV-2038, OV-4449), and every side may fit on its ellipse (`sides_packable`), each
    packer look in turn (CP-D05: "half" first) packs the sides (``pack``) and the placement places them (``place``); a
    look's placement is drawn only when the fit check then finds no movable defect, or the repair clears them; both
    count a packed pair on one text line closer than its line gap as a defect (`defect_count`, OV-2037). Otherwise
    ``labels`` are drawn as placed, with their warning. A record whose defects include one among embedded labels
    stops whatever the packer does, so only "packed" packs it, for what its refusal names; "packed_to_fit" packs only
    the others, "todays" none (CP-D11). A record the label pass does not pack says which skip it was (`PackerSkip`).
    """
    from .circular_repair import MAX_DEFECTS, record_defects, repair_circular_labels

    defects = record_defects(labels, total_length, definition_text)
    repaired = repair_circular_labels(labels, total_length, definition_text=definition_text, defects=defects)
    if not defects.movable or repaired is not None or not sides_packable(capacities):
        return PlacedCircularLabels(labels if repaired is None else repaired)
    skipped: PackerSkip = "refusal" if defects.unmovable else "fit"
    if skipped not in PACKED_SKIPS[label_pass]:
        return PlacedCircularLabels(labels, packer_skipped=skipped)
    for look in PACKER_LOOKS:
        packed_sides = pack(look, MAX_DEFECTS)
        if packed_sides is None:
            continue
        packed = place(packed_sides)
        packed_defects = record_defects(packed, total_length, definition_text)
        if not packed_defects.movable:
            return PlacedCircularLabels(packed)
        packed_repaired = repair_circular_labels(
            packed, total_length, definition_text=definition_text, defects=packed_defects
        )
        if packed_repaired is not None:
            return PlacedCircularLabels(packed_repaired)
    return PlacedCircularLabels(labels)


__all__ = [
    "minimum_bbox_gap_px",
    "radial_label_inner_reserve_px",
    "outer_label_scale_floor_px",
    "CircularLabelProbeStopped",
    "CircularLabelRadii",
    "circular_label_radii",
    "calculate_angle_degrees",
    "circular_label_defects",
    "circular_label_fits",
    "circular_label_shape",
    "circular_label_shapes",
    "circular_label_font_size",
    "calculate_angle_for_y",
    "calculate_coordinates",
    "angle_from_middle",
    "angle_delta_deg",
    "normalize_angle_near_reference",
    "euclidean_distance",
    "improved_label_placement_fc",
    "CircularLabelPass",
    "DrawnLabelPass",
    "PACKED_SKIPS",
    "PlacedCircularLabels",
    "label_arc",
    "place_labels_on_arc_fc",
    "assign_leader_start_points",
    "prepare_label_list",
    "rearrange_labels_fc",
    "sort_labels",
    "x_overlap",
    "y_overlap",
]
