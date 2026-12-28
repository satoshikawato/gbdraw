"""Where a Linear record's annotation labels go along their spans (OV-845).

An annotation label keeps the place ``linear_annotation_labels`` gives it
when its painted letters are clear of the record's feature labels, their
leaders, the record names and definition text, the other records of its row
and the annotation labels placed before it. Otherwise it moves, with its
centre over one of its marks (never into a gap between them), to the nearest
clear place; with none, to the place with the fewest conflicts, nearest
first. Its letters may hang past either end of the bar into empty space (the
figure's bounds follow them).

When that place still overlaps something, the label goes into the empty area
inside its own filled mark (LP-D75) when that clears every conflict (LP-D77).
Otherwise, at that place, the record's other labels make way (LP-D82), only
when that clears every conflict of the label and makes no new overlap: each
feature label whose letters it meets moves to another row of its side, the
nearest row first, then a new row beyond the others (``RGN-YIELD-ROW``), off
the feature labels the labels before it asked to move. A feature label one of
them asked to move is met where it was asked to go, and moved on from there,
so a figure asks for one row per feature label; and a label that then
meets only the record's leader lines is drawn in front of them on a white backing (``RGN-FRONT``), where a leader behind it is no
conflict. A move to a new row needs room the record's plan does not have:
the figure proposes it (``PlacedAnnotationLabels.requests``) and is assembled
again with it. The figure makes its own ways for every label first; each label's
conflicts are then counted, and its request made, in the figure as drawn: a
conflict that a later label's way cleared (it moved that feature label away) is
neither counted nor requested, and no request keeps the figure from a way it
can draw. Nor does a later label's way keep a request from a row it needs: a
request may move again a feature label that a later label's way moved, where
that later label stays clear (off what it covered there, as its way measured
it). A move into an existing row that meets only such feature labels pushes
them out of their rows; the way's other moves are made without them, then each
moves again from where it was, off those moves, and the label fit counts the
whole way, which makes no count larger. Where a way that moves such a label
again is refused, the request's way is the one found with them fixed, so a
request finds every way it found without them. A label that still meets the letters of a region label placed
before it (two marks at one place: a highlight track draws every mark in one
lane, and an overlay over the feature lanes puts every label at its edge) moves
on away from its mark, past those letters, along its span: the figure proposes
that place too, past the places proposed for the labels before it (a label
left in conflict, which the next assembly may draw in place on its backing,
at that backing), with the
feature labels whose letters it meets there moved to other rows as for any
request, and the next assembly draws the label there with room for it. When that figure is
refused, then for each region label it still has over another label or line,
the request of at most one label is left out (the label's own request, or,
when it requested nothing, that of the last placed of the labels that requested
room and that it meets or that moved a feature label it meets), and the others
are proposed again, each past the labels before it
where they are then drawn. The font never changes, and the label keeps one line. A
conflict that remains is drawn and counted: one pair per label and each thing
it overlaps (a feature label with its leader, a text band, a bar, an
annotation label), which the label fit warns about (OV-1155, LP-D68).
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections.abc import Mapping, Sequence
from dataclasses import replace
from functools import partial
from itertools import chain
from typing import NamedTuple, TypeAlias

from gbdraw.annotations import ResolvedAnnotationTrack, annotation_track_params_from_mapping
from gbdraw.annotations.layout import RegionLabelShift
from gbdraw.annotations.label_search import nearest_fewest_conflicts
from gbdraw.core.text import text_ink_offsets
from gbdraw.features.objects import FeatureObject
from gbdraw.labels.fit import FITS, LabelFit, region_rooms_left_out
from gbdraw.labels.label_ink import linear_label_ink
from gbdraw.labels.label_style import FeatureLabelStyle, label_leader_width_px
from gbdraw.labels.linear_types import LinearLabel, is_horizontal_label
from gbdraw.labels.linear import (
    FeatureLabelRow,
    LabelRoomProposal,
    LabelRoomRequest,
    RecordRegionLabels,
    RegionLabelConflict,
    calculate_label_bounds,
    linear_label_in_row,
    linear_label_row,
    linear_label_side,
    linear_leader_polyline,
    linear_row_label_fit,
)
from gbdraw.layout.linear import LinearFeatureLaneGeometry
from gbdraw.layout.spatial import Aabb
from gbdraw.render.drawers.label_backing import feature_label_drawn_parts, halo_width, linear_underline_casing
from gbdraw.render.drawers.linear.annotations import (
    AnnotationRowFrame,
    AnnotationSlotFrame,
    LinearAnnotationLabel,
    linear_annotation_labels,
)

from .track_slots import LinearRecordVerticalPlan

AnnotationLabelsBySlot = Mapping[str, tuple[LinearAnnotationLabel, ...]]
# What drew an obstacle: (record index, kind, index); a feature label's box and leader share one.
ObstacleOwner: TypeAlias = tuple[int, str, int]
# What a region label covers (its backing where it is drawn backed, else its letters) and its painted letters.
_RegionCover: TypeAlias = tuple[Aabb, Aabb]


class LabelObstacle(NamedTuple):
    # What the obstacle covers: a region label's footprint (its backing when it is backed, else its letters).
    box: Aabb
    owner: ObstacleOwner
    # A piece of a feature label's leader line, the only obstacle a backed region label may cover (LP-D82).
    leader: bool = False
    # A feature label's source feature, which names it in every assembly of the figure (``FeatureLabelRow``).
    feature: int | None = None
    # A region label's painted letters (``_region_obstacle``); every other obstacle is letters or lines all over.
    letters: Aabb | None = None
    # A white part of a feature label drawn over the region labels behind the record: the casing under its
    # underline (LP-D103, ``linear_underline_casing``) or the halo round its letters (``halo_width``). It hides
    # only the letters it lies on. A region label keeps off it as off letters (``RGN-FRONT``: a backing covers no
    # white part either), with no spacing from it (``spacing``); the search for their place sees it as one obstacle
    # with the letters it is drawn with (``_place_along_span``), and a feature label's move meets it only over a
    # region label's letters (``lies_under``). A place that overlaps it is a conflict.
    white: bool = False

    def meets(self, footprint: Aabb, letters: Aabb) -> bool:
        """Whether a region label that covers ``footprint`` with its painted ``letters`` meets this obstacle: its
        letters meet what this covers, or what it covers meets this one's letters. The one measure of a region
        label against what is placed before it: two region labels meet where one's backing or letters meet the
        other's letters, and backing on backing alone is no meeting (white over white hides no letters)."""

        own = self.own_letters
        return self.box.intersects(letters) or (own is not None and own.intersects(footprint))

    @property
    def own_letters(self) -> Aabb | None:
        """What of this obstacle a region label may not cover: a region label's painted letters, all of any other
        obstacle (letters, lines or a feature label's white part all over)."""

        return self.box if self.letters is None else self.letters

    def lies_under(self, part: LabelObstacle) -> bool:
        """Whether ``part``, a part of a feature label at a row it may move to, lies over this obstacle: over what
        this covers, or, for a white part (``white``), which hides only the letters under it, over a region label's
        letters; nothing lies over a white part, which has no letters."""

        under = None if self.white else self.letters if part.white else self.box
        return under is not None and under.intersects(part.box)

    def spacing(self, gap: float) -> float:
        """How far a region label's letters keep from this obstacle: the label spacing ``gap``, or nothing from a
        feature label's white part (``white``), which hides only what lies under it."""

        return 0.0 if self.white else gap

    def translated(self, dx: float, dy: float) -> LabelObstacle:
        return self._replace(
            box=self.box.translated(dx, dy), letters=None if self.letters is None else self.letters.translated(dx, dy)
        )


class PlacedAnnotationLabels(NamedTuple):
    """One record's annotation labels by slot, its region labels as the label fit counts them,
    the feature labels moved to another row for them (``rows``), and the region labels' requests
    for room the record's plan does not have (``requests``: feature labels to a new row, the
    label moved past the letters of another region label, or both), in placement order."""

    by_slot: dict[str, tuple[LinearAnnotationLabel, ...]]
    region_labels: RecordRegionLabels
    rows: tuple[FeatureLabelRow, ...] = ()
    requests: tuple[LabelRoomRequest, ...] = ()


def _region_obstacle(label: LinearAnnotationLabel, origin_y: float, owner: ObstacleOwner) -> LabelObstacle:
    """A placed region label as an obstacle, from its slot's origin: what it covers and its letters."""

    return LabelObstacle(label.footprint.translated(0.0, origin_y), owner, letters=label.ink.translated(0.0, origin_y))


def _feature_label_box(label: LinearLabel) -> Aabb:
    """A feature label's painted letters as ``LabelDrawer`` draws them (central baseline); its layout box
    when it is rotated or the font cannot be measured."""

    offsets = (
        text_ink_offsets(
            str(label["label_text"]),
            str(label["font_family"]),
            float(label["font_size"]),
            dominant_baseline="central",
            text_anchor=label["text_anchor"],
            font_style=label["font_style"],
        )
        if is_horizontal_label(label)
        else None
    )
    if offsets is None:
        left, right, top, bottom = calculate_label_bounds(label)
        return Aabb(left, top, right, bottom)
    left, right, top, bottom = offsets
    x = float(label["middle_x"])
    y = float(label["middle_y"])
    return Aabb(x + left, y + top, x + right, y + bottom)


def _feature_label_obstacles(
    label: LinearLabel,
    owner: ObstacleOwner,
    origin_y: float,
    *,
    label_style: FeatureLabelStyle,
) -> list[LabelObstacle]:
    """One feature label's drawing and leader line, from its record's bar start and axis. What the
    ``label_style`` draws with the letters, its underline (LP-D102) and its white box (OV-1357), belongs to
    the letters, not to the leader: a region label keeps off it, and a backed one may not cover it. The white
    casing under the underline (LP-D103) and the halo round the letters are obstacles of their own
    (``LabelObstacle.white``)."""

    letters = _feature_label_box(label)
    leader = linear_leader_polyline(label)
    feature = label["source_feature_index"]
    white = (
        [letters.expanded(0.5 * halo_width(float(label["font_size"])))]
        if label_style.draws_halo(has_leader=bool(leader))
        else []
    )
    if label_style.draws_from_ink:
        ink = linear_label_ink(label, leader, label_style)
        drawn = feature_label_drawn_parts(ink, label_style)
        points = [point for part in drawn for point in part]
        if points:
            letters = Aabb(
                min(letters.min_x, *(x for x, _ in points)), min(letters.min_y, *(y for _, y in points)),
                max(letters.max_x, *(x for x, _ in points)), max(letters.max_y, *(y for _, y in points)),
            )
        casing = linear_underline_casing(ink)
        if casing is not None:
            corners = casing.corners()
            white.append(
                Aabb(min(x for x, _ in corners), min(y for _, y in corners), max(x for x, _ in corners), max(y for _, y in corners))
            )
    obstacles = [
        LabelObstacle(letters.translated(0.0, origin_y), owner, feature=feature),
        *(LabelObstacle(part.translated(0.0, origin_y), owner, feature=feature, white=True) for part in white),
    ]
    leader_half_width = 0.5 * label_leader_width_px(label)
    for (x1, y1), (x2, y2) in zip(leader, leader[1:]):
        obstacles.append(
            LabelObstacle(Aabb(x1, origin_y + y1, x2, origin_y + y2).expanded(leader_half_width), owner, True, feature)
        )
    return obstacles


def linear_feature_label_obstacles(
    feature_labels: Sequence[LinearLabel],
    plan: LinearRecordVerticalPlan,
    record_index: int,
    *,
    label_style: FeatureLabelStyle,
) -> list[LabelObstacle]:
    """A record's feature label boxes (with what ``label_style`` draws with their letters) and leader lines,
    from its bar start and axis."""

    origin_y = plan.features_origin_y
    return [
        obstacle
        for index, label in enumerate(feature_labels)
        for obstacle in _feature_label_obstacles(
            label, (record_index, "feature", index), origin_y, label_style=label_style
        )
    ]


def linear_feature_glyph_boxes(
    features: Mapping[str, FeatureObject],
    geometry: LinearFeatureLaneGeometry,
    plan: LinearRecordVerticalPlan,
    *,
    separate_strands: bool,
    scale: float,
    stroke_width: float,
) -> list[Aabb]:
    """Each feature part's lane across its x range and stroke, from the record's bar start and
    axis: the ink a label inside a filled mark keeps clear of (LP-D75)."""

    slot = next((slot for slot in plan.slots if slot.renderer == "features"), None)
    if slot is None:
        return []
    origin_y = float(slot.origin_y)
    # A wrapped record's rows, in its first row's frame.
    row_shifts = plan.slot_row_shifts(slot.id)
    half_stroke = 0.5 * stroke_width
    boxes: list[Aabb] = []
    for feature in features.values():
        band = geometry.lane_for(
            strand=feature.strand, track_id=feature.feature_track_id, separate_strands=separate_strands
        ).band.translate(origin_y)
        if feature.display_parts is None:
            located = [(part, 0.0) for part in feature.location]
        else:
            located = [
                (part.location, row_shifts[part.fragment.row] if row_shifts else 0.0)
                for part in feature.display_parts
            ]
        boxes.extend(
            Aabb(part.start * scale - half_stroke, band.top_y + shift, part.end * scale + half_stroke, band.bottom_y + shift)
            for part, shift in located
        )
    return boxes


def linear_annotation_slot_frame(plan: LinearRecordVerticalPlan, slot_id: str) -> AnnotationSlotFrame:
    """An annotation slot as its marks and labels are drawn, slot-local: its height, its frame on each row of a
    wrapped record (none otherwise), the strand lanes it covers (``LinearResolvedSlot.strand_bands``) and the
    feature lanes its labels stand beyond (``LinearResolvedSlot.label_beyond_band``), moved from record
    coordinates."""

    slot = plan.slot_by_id(slot_id)
    beyond = slot.label_beyond_band
    return AnnotationSlotFrame(
        height_px=float(slot.height),
        row_frames=tuple(
            AnnotationRowFrame(shift, float(row.plan.slot_by_id(slot_id).height))
            for row, shift in zip(plan.wrap_rows, plan.slot_row_shifts(slot_id), strict=True)
        ),
        strand_bands={strand: band.translate(-float(slot.origin_y)) for strand, band in slot.strand_bands.items()},
        beyond_band=None if beyond is None else beyond.translate(-float(slot.origin_y)),
    )


def _place_along_span(label: LinearAnnotationLabel, origin_y: float, obstacles: Sequence[LabelObstacle], gap: float) -> float:
    """The anchor x for ``label`` (in a slot at ``origin_y``).

    Its own x when what it covers (its letters, or its backing) is clear,
    ``gap`` apart, as ``LabelObstacle.meets`` measures it;
    else, with the label's centre over one of its marks, the x
    ``nearest_fewest_conflicts`` picks. A sorted sweep keeps the conflict
    count O(log B) in the B obstacles in the label's row.
    """

    ink = label.footprint.translated(0.0, origin_y)
    letters = label.ink.translated(0.0, origin_y)
    centre = 0.5 * (ink.min_x + ink.max_x) - label.x

    def near(box: Aabb | None, cover: Aabb, gap: float) -> tuple[float, float] | None:
        # The open interval of anchor x that puts ``cover`` within ``gap`` of ``box``, when it is in their rows and
        # not empty (a ``gap`` below minus half the two boxes' widths leaves none, as ``Aabb.intersects`` measures it).
        if box is not None and box.min_y < cover.max_y + gap and box.max_y > cover.min_y - gap:
            low = box.min_x - gap - (cover.max_x - label.x)
            high = box.max_x + gap - (cover.min_x - label.x)
            if low < high:
                return low, high
        return None

    # Per obstacle, the anchor x where the letters come near what it covers or what the label covers comes near its
    # letters: two intervals that overlap where they both apply (the letters over its letters), so one interval.
    # A feature label's letters and the white parts drawn on them are one obstacle (their owner; each piece of its
    # leader is one of its own): the letters, and what the label covers, keep ``gap`` from its letters and no spacing
    # from its white parts (``LabelObstacle.spacing``), so whatever the gap and a white part's reach, a place clear of
    # it keeps both, and no edge of a white part within the spacing of its letters is a place the search tries.
    spans: dict[ObstacleOwner | int, list[tuple[float, float]]] = {}
    for index, obstacle in enumerate(obstacles):
        spans.setdefault(index if obstacle.leader else obstacle.owner, []).extend(
            span
            for span in (
                near(obstacle.box, letters, obstacle.spacing(gap)),
                near(obstacle.own_letters, ink, obstacle.spacing(gap)),
            )
            if span is not None
        )
    blocked = [(min(low for low, _high in part), max(high for _low, high in part)) for part in spans.values() if part]
    starts = sorted(start for start, _end in blocked)
    ends = sorted(end for _start, end in blocked)

    def conflicts(x: float) -> int:
        # Intervals with start < x, less those already closed (end <= x): start < x < end.
        return bisect_left(starts, x) - bisect_right(ends, x)

    allowed = [(low - centre, high - centre) for low, high in label.segments]
    candidates: set[float] = set()
    for low, high in allowed:
        candidates.update((low, high))
        candidates.update(value for value in (*starts, *ends) if low <= value <= high)
    return nearest_fewest_conflicts(label.x, candidates, conflicts)


def _place_inside(
    label: LinearAnnotationLabel,
    origin_y: float,
    obstacles: Sequence[LabelObstacle],
    hard: Sequence[Aabb],
    gap: float,
) -> LinearAnnotationLabel | None:
    """``label`` within one of its filled boxes, ``gap`` clear of the box edges, the ``hard`` ink
    and every obstacle (LP-D75), or ``None`` where no such place exists.

    Of the clear places, the one nearest the label's own x, then centred in
    the empty height it occupies, nearest the box's middle."""

    ink = label.ink.translated(0.0, origin_y)
    best: tuple[tuple[float, float], float, float] | None = None
    # Each with how far the letters keep from it (``LabelObstacle.spacing``).
    blockers = [*((item, gap) for item in hard), *((obstacle.box, obstacle.spacing(gap)) for obstacle in obstacles)]
    for box in (item.translated(0.0, origin_y) for item in label.boxes):
        low_x, high_x = box.min_x + gap, box.max_x - gap - ink.width
        low_y, high_y = box.min_y + gap, box.max_y - gap
        if high_x < low_x or high_y - low_y < ink.height:
            continue
        near = [(item, keep) for item, keep in blockers if item.intersects(box, keep)]
        want = min(max(ink.min_x, low_x), high_x)
        lefts = {low_x, high_x, want}
        lefts.update(
            value
            for item, keep in near
            for value in (item.max_x + keep, item.min_x - keep - ink.width)
            if low_x <= value <= high_x
        )
        middle = 0.5 * (box.min_y + box.max_y)
        for left in sorted(lefts):
            column = sorted(
                (item.min_y - keep, item.max_y + keep)
                for item, keep in near
                if item.min_x < left + ink.width + keep and item.max_x > left - keep
            )
            cursor, spaces = low_y, []
            for top, bottom in column:
                if top > cursor:
                    spaces.append((cursor, min(top, high_y)))
                cursor = max(cursor, bottom)
            if cursor < high_y:
                spaces.append((cursor, high_y))
            for top, bottom in spaces:
                if bottom - top < ink.height:
                    continue
                centre_y = 0.5 * (top + bottom)
                key = (abs(left - want), abs(centre_y - middle))
                if best is None or key < best[0]:
                    best = (key, left - ink.min_x, centre_y - 0.5 * (ink.min_y + ink.max_y))
    return None if best is None else label.translated(best[1], best[2])


def _hits(
    footprint: Aabb, letters: Aabb, obstacles: Sequence[LabelObstacle], *, measured: bool = False
) -> dict[ObstacleOwner, bool]:
    """The owners of the obstacles a region label covering ``footprint`` with its ``letters`` meets
    (``LabelObstacle.meets``), each with whether more than what a backing may cover is hit (its leader line,
    ``LabelObstacle.leader``): a feature label hit only there need not make way. A backing that is only
    ``measured`` (``_make_way``) meets a feature label's white part only with its letters."""

    hits: dict[ObstacleOwner, bool] = {}
    for obstacle in obstacles:
        if obstacle.meets(letters if measured and obstacle.white else footprint, letters):
            hits[obstacle.owner] = hits.get(obstacle.owner, False) or not obstacle.leader
    return hits


def _conflicts(label: LinearAnnotationLabel, origin_y: float, obstacles: Sequence[LabelObstacle]) -> int:
    """The pairs ``label`` makes: one per obstacle owner its letters overlap."""

    letters = label.ink.translated(0.0, origin_y)
    return len(_hits(letters, letters, obstacles))


def _meets_white_only(label: LinearAnnotationLabel, origin_y: float, obstacles: Sequence[LabelObstacle]) -> bool:
    """Whether the letters of ``label`` meet feature labels' white parts (``LabelObstacle.white``) and nothing
    else but leader lines: a meeting that the ways of the labels placed after it may clear, so its own way waits
    until every label is placed (``_settle_white_only``)."""

    letters = label.ink.translated(0.0, origin_y)
    met = [obstacle for obstacle in obstacles if obstacle.meets(letters, letters)]
    return any(obstacle.white for obstacle in met) and all(obstacle.white or obstacle.leader for obstacle in met)


def _conflict(
    label: LinearAnnotationLabel, key: tuple[int, int], origin_y: float, obstacles: Sequence[LabelObstacle], *, may_back: bool
) -> RegionLabelConflict:
    """The region label ``label`` (``key``: record index, placement order) in conflict, with the region labels it
    meets and the feature labels its letters overlap. It meets a region label as ``LabelObstacle.meets`` measures
    it, with what it covers as an assembly draws it (``_next_footprint``): its backing where its letters are on
    leader lines in a track that may back it (a label there is drawn in front on that backing once the backing is
    clear), else its letters."""

    ink = label.ink.translated(0.0, origin_y)
    covered = _next_footprint(label, origin_y, obstacles, key[0], may_back=may_back)
    return RegionLabelConflict(
        key,
        frozenset(
            (obstacle.owner[0], obstacle.owner[2])
            for obstacle in obstacles
            if obstacle.owner[1] == "region" and obstacle.meets(covered, ink)
        ),
        frozenset(
            (obstacle.owner[0], obstacle.feature)
            for obstacle in obstacles
            if obstacle.feature is not None and obstacle.box.intersects(ink)
        ),
    )


def _track_inks(plan: LinearRecordVerticalPlan, slot_id: str, glyphs: Sequence[Aabb], width: float) -> list[Aabb]:
    """What a label placed off its one-line room keeps clear of: the feature glyphs, the axis
    and the paint of every other slot that is not an annotation track, across the bar."""

    bands = [
        band.translate(row.axis_offset_y)
        for row in plan.rows
        for band in [row.plan.axis_band] + [
            slot.paint_band
            for slot in row.plan.slots
            if slot.id != slot_id and slot.paint_band is not None and slot.renderer not in {"features", "spacer", "annotations"}
        ]
    ]
    return [*glyphs, *(Aabb(0.0, band.top_y, width, band.bottom_y) for band in bands if band.height > 0.0)]


def _choose_candidate(
    label: LinearAnnotationLabel,
    *,
    origin_y: float,
    obstacles: Sequence[LabelObstacle],
    hard: Sequence[Aabb],
    gap: float,
) -> LinearAnnotationLabel:
    """The normal place along the span, unless it keeps a conflict and the place inside the
    filled box clears every conflict of the label (LP-D75, LP-D77)."""

    normal = label.moved_to(_place_along_span(label, origin_y, obstacles, gap))
    if _conflicts(normal, origin_y, obstacles) == 0:
        return normal
    inside = _place_inside(label, origin_y, obstacles, hard, gap)
    return inside if inside is not None and _conflicts(inside, origin_y, obstacles) == 0 else normal


def _behind(obstacle: LabelObstacle, record_index: int) -> bool:
    """Whether a backed region label of record ``record_index`` may cover ``obstacle``: a piece of the leader line
    of one of the record's feature labels (LP-D82, ``LabelObstacle.leader``)."""

    return obstacle.leader and obstacle.owner[:2] == (record_index, "feature")


def _on_leaders(
    label: LinearAnnotationLabel, origin_y: float, obstacles: Sequence[LabelObstacle], record_index: int
) -> bool:
    """Whether the letters of ``label`` meet leader lines of record ``record_index``'s feature labels (``_behind``)
    and nothing but those feature labels: once the feature labels its letters meet made way, such a
    label is drawn there in front of them on its backing (``_make_way``)."""

    letters = label.ink.translated(0.0, origin_y)
    met = [obstacle for obstacle in obstacles if obstacle.box.intersects(letters)]
    return any(_behind(obstacle, record_index) for obstacle in met) and all(
        obstacle.owner[:2] == (record_index, "feature") for obstacle in met
    )


def _next_footprint(
    label: LinearAnnotationLabel, origin_y: float, obstacles: Sequence[LabelObstacle], record_index: int, *, may_back: bool
) -> Aabb:
    """What ``label`` covers where the next assembly draws it, with the other labels where ``obstacles`` has
    them (the places the next assembly draws them at): its backing where the next assembly may back it, at its
    current x (in a track that may back it, on leader lines, ``_on_leaders``: the precondition of ``_make_way``'s
    backing, which must also clear the front ink and may slide along the span), else its letters; never smaller
    than the letters. The measure of a region label at a place the requests propose before it, read wherever a
    later label is measured against it (``_next_view``) and where a move past other region labels meets them
    (``_past_region_labels``)."""

    backed = may_back and _on_leaders(label, origin_y, obstacles, record_index)
    return replace(label, backed=backed).footprint.translated(0.0, origin_y)


def _past_region_labels(
    label: LinearAnnotationLabel,
    origin_y: float,
    obstacles: Sequence[LabelObstacle],
    gap: float,
    *,
    above: bool,
    may_back: bool,
    record_index: int,
    own_x: float,
    backings: bool = False,
) -> LinearAnnotationLabel | None:
    """``label`` moved on away from its mark (up when its track's labels stand ``above`` their marks) past the
    region labels that what it covers in the next assembly (``_next_footprint``) meets, its letters ``gap`` past
    them and, in a track that may back it, its backing clear of their letters, so the next assembly accepts it there backed
    or not, and placed again along its span (``_place_along_span``), while it meets one it has not passed; ``None``
    where it meets none. With ``backings``, it also passes the region labels whose backing what it covers meets,
    and its backing ends clear of theirs (``_past_way``). It is measured from where the next assembly places it:
    along its span from its own x (``own_x``), not at the x this figure gave it. Each move passes every label it met, and a label passed is not
    met again, so the moves end whatever the gap."""

    # With ``backings``, all a region label covers counts as its letters.
    regions = [
        obstacle._replace(letters=None) if backings else obstacle for obstacle in obstacles if obstacle.owner[1] == "region"
    ]
    start = label.moved_to(own_x)
    start = start.moved_to(_place_along_span(start, origin_y, obstacles, gap))
    moved = start
    while met := [
        region
        for region in regions
        if region.meets(_next_footprint(moved, origin_y, obstacles, record_index, may_back=may_back), moved.ink.translated(0.0, origin_y))
    ]:
        ink, foot = moved.ink.translated(0.0, origin_y), replace(moved, backed=may_back).footprint.translated(0.0, origin_y)
        # Its letters ``gap`` past what each label met covers, and what it covers past that label's letters.
        passed = [(region.box, region.box if region.letters is None else region.letters) for region in met]
        dy = (
            min(min(box.min_y - ink.max_y - gap, letters.min_y - foot.max_y) for box, letters in passed)
            if above
            else max(max(box.max_y - ink.min_y + gap, letters.max_y - foot.min_y) for box, letters in passed)
        )
        # Placed along its span from its own x (``own_x``), as the next assembly places it there.
        moved = moved.translated(0.0, dy).moved_to(own_x)
        moved = moved.moved_to(_place_along_span(moved, origin_y, obstacles, gap))
        regions = [region for region in regions if region not in met]
    return None if moved is start else moved


def _at_places(obstacles: Sequence[LabelObstacle], places: Mapping[ObstacleOwner, LabelObstacle]) -> list[LabelObstacle]:
    """``obstacles``, each whose owner ``places`` names as the obstacle it gives."""

    return [places.get(obstacle.owner, obstacle) for obstacle in obstacles]


def _at_requested(obstacles: Sequence[LabelObstacle], record: _Record) -> list[LabelObstacle]:
    """``obstacles``, with each feature label the requests placed before moved (``_Record.requested``) at the
    place the next assembly draws it."""

    owners = {(record.record_index, "feature", index): label for index, label in record.requested.items()}
    return [
        *(obstacle for obstacle in obstacles if obstacle.owner not in owners),
        *(
            obstacle
            for owner, label in owners.items()
            for obstacle in _feature_label_obstacles(label, owner, record.origin_y, label_style=record.label_style)
        ),
    ]


class _NextLabel(NamedTuple):
    """A region label at the place the next assembly draws it at, with its slot's origin and whether its track may
    back it."""

    label: LinearAnnotationLabel
    origin_y: float
    may_back: bool


def _next_view(
    obstacles: Sequence[LabelObstacle], record: _Record, labels: Mapping[ObstacleOwner, _NextLabel]
) -> list[LabelObstacle]:
    """``obstacles`` where the next assembly draws them: the feature labels the requests placed so far moved
    (``_at_requested``), and each region label of ``labels`` (in the order they are placed) at what it covers
    there (``_next_footprint``), measured as the next assembly measures it: against those feature labels and the
    region labels placed before it there. A request that moves a feature label's leader across an earlier region
    label, or an earlier region label off it, has the next assembly draw that one backed."""

    requested = _at_requested(obstacles, record)
    fixed = [obstacle for obstacle in requested if obstacle.owner not in labels]
    places: dict[ObstacleOwner, LabelObstacle] = {}
    for owner, item in labels.items():
        covered = _next_footprint(item.label, item.origin_y, [*fixed, *places.values()], record.record_index, may_back=item.may_back)
        places[owner] = _region_obstacle(item.label, item.origin_y, owner)._replace(box=covered)
    return _at_places(requested, places)


class _Record(NamedTuple):
    """What the record's feature labels move within: their dicts, their origin,
    their style (what is drawn with their letters), the ink they must not newly meet (feature glyphs, the axis and other tracks), and where the
    label fit counts them: the feature labels of the records of its row, each with the x of its start
    (``LinearLabelFrame``), in the order the figure draws them, with the record's place in that order
    (``row_position``; its own entry gives its start), the record's definition text boxes
    (label coordinates), which no label may newly cover (OV-1395, OV-1436), and the labels that the requests
    placed before moved to other rows (``requested``: by index in ``labels``, each in its requested row), where
    the next assembly draws them, and the region labels placed so far in the feature labels' room (``in_room``: in a
    slot whose band meets the features slot's, an overlay over it), which the next assembly's plan keeps in place
    when a request adds a row, as it moves a slot stacked beyond the feature labels out with their room, and the
    feature labels that the ways of the region labels placed after the one measured moved in this figure
    (``later``: by owner, each with those region labels where this figure draws them), which a request may move
    again where those labels stay clear (``_another_row``), and the feature labels that a way's move pushed out
    of their rows until they move again (``lifted``), which the other moves of that way neither meet nor count."""

    record_index: int
    labels: list[LinearLabel]
    origin_y: float
    label_style: FeatureLabelStyle
    inks: tuple[LabelObstacle, ...]
    row: tuple[tuple[Sequence[LinearLabel], float], ...]
    row_position: int
    definition_boxes: tuple[Aabb, ...]
    requested: Mapping[int, LinearLabel]
    in_room: frozenset[ObstacleOwner]
    later: Mapping[ObstacleOwner, tuple[_RegionCover, ...]]
    lifted: frozenset[ObstacleOwner]

    def proposed(self) -> list[LinearLabel]:
        """The record's feature labels where the next assembly draws them: each one the requests placed before
        moved (``requested``) in the row asked for."""

        return [self.requested.get(index, item) for index, item in enumerate(self.labels)]

    def label_fit(self, labels: Sequence[LinearLabel]) -> LabelFit:
        """The label fit's count of the row's feature labels with the record's labels ``labels``. The
        other records' labels do not move here, so only the record's own definition text is counted. A feature
        label out of its row (``lifted``) is not counted."""

        labels = [item for index, item in enumerate(labels) if (self.record_index, "feature", index) not in self.lifted]
        return linear_row_label_fit(
            [(labels, x) if position == self.row_position else (row_labels, x) for position, (row_labels, x) in enumerate(self.row)],
            [self.definition_boxes if position == self.row_position else () for position in range(len(self.row))],
        )


class _Way(NamedTuple):
    """The other labels making way for a region label (LP-D82), drawn in this figure or, as a request
    (``_request``), asked of the next assembly."""

    label: LinearAnnotationLabel
    labels: list[LinearLabel]
    obstacles: list[LabelObstacle]
    rows: tuple[FeatureLabelRow, ...]
    # What the feature labels moved off: the label's cover where the way leaves it (``_way_cover``).
    cover: _RegionCover


def _owners_met(boxes: Sequence[LabelObstacle], owner: ObstacleOwner, others: Sequence[LabelObstacle]) -> set[ObstacleOwner]:
    """The owners of ``others`` but ``owner`` that the parts ``boxes`` of a feature label lie over
    (``LabelObstacle.lies_under``)."""

    return {other.owner for other in others if other.owner != owner and any(other.lies_under(item) for item in boxes)}


class _RowMove(NamedTuple):
    """A feature label's move to another row (``_another_row``): its owner, the row, whether that row is new to
    the next assembly, the label there, its parts as obstacles, and the feature labels a later label's way moved
    that it newly meets there (``pushed``), which move again before the move is counted (``_make_way``)."""

    owner: ObstacleOwner
    row: int
    room: bool
    moved: LinearLabel
    boxes: list[LabelObstacle]
    pushed: frozenset[ObstacleOwner] = frozenset()


def _another_row(
    owner: ObstacleOwner,
    regions: Sequence[_RegionCover],
    record: _Record,
    views: tuple[Sequence[LinearLabel], Sequence[LinearLabel]],
    obstacles: Sequence[LabelObstacle],
    *,
    gap: float,
    new_rows: bool,
    past_requests: bool,
    start: Sequence[LabelObstacle] | None = None,
    measured: bool = False,
) -> _RowMove | None:
    """The row the feature label ``owner`` moves to, off what the region label covers and its letters (``regions``,
    ``_way_cover``): the label spacing from the letters, nothing from a backing, as from a white part (``spacing``):
    another row of its side that this figure draws, the nearest first (the outer one on a tie), then, when
    ``new_rows``, a new row beyond them, the nearest first, up to one beyond the rows the requests placed before
    asked for (``_Record.requested``) and those this request asked for so far: a row this request asked for is
    new to the next assembly, whose plan makes its room, however many of its feature labels move there.
    ``views`` are the record's labels as this figure draws them and as the next assembly draws them (with the
    rows the requests placed before asked for), each with the moves made for the region label so far. A move into an existing row makes no new overlap with the ink and
    obstacles, and puts the letters over or under nothing they were not over or under before (a leader that ran under
    an earlier region label's backing lets no letters there; with ``start``, than in the obstacles ``start`` at its
    place there: a feature label pushed out of its row moves again from where it was before the way); no move makes the label fit's count of the row's feature labels larger, counted
    where and as the label fit counts them (``_Record.label_fit``): it covers no more of the definition
    text either (the packer's keep-clear rule, OV-1436). A move to a new row, and with ``past_requests`` every
    move (those of a request, which moves the label from the place the next assembly draws it at), is also
    counted in the next assembly's view, as a region label's move passes the places proposed before it: two
    requests never put two feature labels over each other. A new row's room is made by the next assembly's plan,
    which moves a slot stacked beyond the feature labels out with their room and keeps the region labels placed
    before in the feature labels' room where they are (``_Record.in_room``, at their places in ``obstacles``): a
    move to a new row puts the letters under none of those that they are not under already, else the label goes on
    to the next new row. A backing of ``regions`` that is only ``measured`` (``_make_way``) keeps off the moved
    label's letters, not its white parts.

    A request measures its label in the figure as drawn, where the ways of the region labels placed after it
    already moved feature labels (``_Record.later``). Such a feature label is not fixed for the request: a move
    of ``owner`` into an existing row that newly meets only such feature labels is found with them as ``pushed``,
    and they move again (``_make_way``). Any request's move of such a feature label keeps each later label that
    moved it clear, measured as that label's way measured it (off its footprint, over or under nothing new)."""

    labels, proposed = views
    label = (proposed if past_requests else labels)[owner[2]]
    side = linear_label_side(label)
    if side is None:
        return None
    # A feature label a later label's way moved keeps off what that label covered, as that way measured it; one
    # pushed out of its row (``_Record.lifted``) is met nowhere until it moves again.
    # Each cover with whether its backing is only measured.
    covers: list[tuple[Aabb, Aabb, bool]] = [
        *((covered, letters, measured) for covered, letters in regions),
        *((covered, letters, False) for covered, letters in (record.later.get(owner, ()) if past_requests else ())),
    ]
    obstacles = [item for item in obstacles if item.owner not in record.lifted]
    current = linear_label_row(label)
    top, beyond = (
        max(linear_label_row(item) for item in view if linear_label_side(item) == side) for view in (record.labels, proposed)
    )
    rows = sorted((row for row in range(1, top + 1) if row != current), key=lambda row: (abs(row - current), -row))
    others = [*(item for item in obstacles if item.owner != owner), *record.inks]

    def met(
        boxes: Sequence[LabelObstacle], others: Sequence[LabelObstacle] = others
    ) -> tuple[set[ObstacleOwner], set[ObstacleOwner]]:
        # What the letters (with what is drawn with them) meet, and what the letters and the leader meet: a leader
        # that ran under an obstacle does not let the letters go under it (``RGN-FRONT``: a backing may cover a
        # leader, never the letters, their underline or their white box).
        return _owners_met([item for item in boxes if not item.leader], owner, others), _owners_met(boxes, owner, others)

    first = obstacles if start is None else start
    letters_before, before = met(
        [item for item in first if item.owner == owner], [*(item for item in first if item.owner != owner), *record.inks]
    )
    drawn = [(labels, record.label_fit(labels))]
    asked = [(proposed, record.label_fit(proposed))] if record.requested else []
    for row in [*rows, *(row for row in range(top + 1, beyond + 2) if row != current and new_rows)]:
        moved = linear_label_in_row(label, side, row)
        boxes = _feature_label_obstacles(
            moved, owner, record.origin_y, label_style=record.label_style
        )
        room = row > top
        letters, after = met(boxes)
        # A new row is placed by the next assembly, whose plan makes its room there and keeps the region labels
        # placed before in the feature labels' room in place: only the letters' place under those is checked here.
        new = set() if room else (letters - letters_before) | (after - before)
        if not room and any(
            item.box.intersects(region_letters, item.spacing(gap))
            or item.box.intersects(region_letters if only_measured and item.white else covered)
            for covered, region_letters, only_measured in covers
            for item in boxes
            if not item.leader
        ):
            continue
        if (room and not letters & record.in_room <= letters_before) or not new <= set(record.later if past_requests else ()):
            continue
        # A move that newly meets feature labels a later label's way moved has the label fit counted once they
        # moved again, over every move of the way (``_make_way``).
        if new or not any(_fit_grows(record, view, fit, {owner[2]: moved}) for view, fit in [*drawn, *asked]):
            return _RowMove(owner, row, room, moved, boxes, frozenset(new))
    return None


def _fit_grows(record: _Record, labels: Sequence[LinearLabel], fit: LabelFit, placed: Mapping[int, LinearLabel]) -> bool:
    """Whether the feature labels ``placed`` (by index) in place of those of ``labels`` make a count of the label fit
    (``fit``) larger."""

    after = record.label_fit([placed.get(position, item) for position, item in enumerate(labels)])
    return (
        after.overlap_pairs > fit.overlap_pairs
        or after.crossing_pairs > fit.crossing_pairs
        or after.definition_overlaps > fit.definition_overlaps
    )


def _backed_place(
    label: LinearAnnotationLabel, origin_y: float, obstacles: Sequence[LabelObstacle], record_index: int, gap: float
) -> tuple[LinearAnnotationLabel, Aabb, list[LabelObstacle]]:
    """``label`` backed where an assembly draws it in front of the record's leader lines (``RGN-FRONT``): placed
    again along its span clear of what is not behind it (``_behind``), as the letters keep clear of it; with its
    backing and those obstacles, ``front``, which the backing must not meet. The place where an assembly draws a
    backed label, read by the figure's backing test and by a way's measure of that backing (``_way_cover``)."""

    front = [item for item in obstacles if not _behind(item, record_index)]
    backed = replace(label, backed=True)
    backed = backed.moved_to(_place_along_span(backed, origin_y, front, gap))
    return backed, backed.backing.translated(0.0, origin_y), front


def _way_cover(
    label: LinearAnnotationLabel,
    origin_y: float,
    obstacles: Sequence[LabelObstacle],
    record_index: int,
    gap: float,
    *,
    may_back: bool,
) -> _RegionCover:
    """What ``label`` covers and its letters as a way starts to measure it: where it is handed backed in a track
    that may back it (a move past other region labels, ``_past_way``), its backing and letters where an assembly
    backs it (``_backed_place``), else its letters. Once the feature labels its letters meet made way, the way
    measures its backing where the label still lies on leader lines (``_make_way``), as the drawing backs it. The
    measure of the region label that a way moves feature labels off, also for a request that moves them again
    (``_Record.later``)."""

    letters = label.ink.translated(0.0, origin_y)
    if not (may_back and label.backed):
        return letters, letters
    backed, backing, _front = _backed_place(label, origin_y, obstacles, record_index, gap)
    return backing, backed.ink.translated(0.0, origin_y)


def _make_way(
    label: LinearAnnotationLabel,
    *,
    origin_y: float,
    obstacles: Sequence[LabelObstacle],
    hard: Sequence[Aabb],
    record: _Record,
    gap: float,
    may_back: bool,
    own_x: float,
    past_requests: bool = False,
    cover: _RegionCover | None = None,
) -> _Way | None:
    """The record's other labels making way for ``label``, which keeps conflicts (LP-D82), or
    ``None`` when they cannot clear every conflict of it (LP-D77).

    Each feature label of the record whose letters ``label`` meets (with what
    an assembly draws there, ``_way_cover``: its letters, or its backing where it is handed
    backed, then its backing where it still lies on leader lines once they moved) moves to another row (``RGN-YIELD-ROW``); then ``label`` may meet only the record's
    leader lines, and is backed (``RGN-FRONT``) where its backing covers
    nothing but those leaders and no other ink (another region label's backing
    is no ink: ``LabelObstacle.meets``). A way the figure draws now
    moves feature labels only to rows it draws. A request (``past_requests``, ``_request``) may also move them to a
    new row, and is found in ``obstacles`` as the next assembly draws them
    (the feature labels the requests before it moved in the
    rows asked for, the region labels at their next places): it meets such a
    label only where its letters meet the place asked for, and moves a feature
    label on from there, so a feature label has one row in a proposal. A
    request measures ``label`` where the next assembly places it, from its own
    x (``own_x``, ``_choose_candidate``), and by what that assembly draws once
    those feature labels moved (also where its letters meet none there, as where a
    request before it moved the one they met): where that assembly does not place it clear,
    the backing it draws there (``_backed_place``).
    The feature labels whose letters that backing meets make way for it too,
    each once; where it meets anything else (a region label's letters, a
    feature label moved before, other ink) the next assembly refuses that backing and this
    returns ``None``, so the label may move
    past the other region labels instead (``_past_way``). A
    request that moves no feature label to a new row and leaves ``label``
    on leader lines there is a request only where the next assembly's backing
    test passes in ``obstacles`` (its backing covers nothing there but those
    leaders), as that assembly backs it only then; else this returns ``None``.
    For a move past other region labels (``_past_way``) that test reads
    ``obstacles`` only, with no ``hard`` boxes (the feature glyphs, the axis and
    the other tracks are left to the next assembly, which places the label
    again), and where it fails ``_past_way`` still requests the move, of the
    label only. A way with a new row skips that final backing test: the next
    assembly's plan makes that row's room and places the label again.
    A way the figure draws now is measured in it only, as when no label
    requests room.
    """

    labels = list(record.labels)
    proposed = record.proposed()
    obstacles = list(obstacles)
    rows: list[FeatureLabelRow] = []
    new_row = False
    covered, painted = cover or _way_cover(label, origin_y, obstacles, record.record_index, gap, may_back=may_back)
    # The backing of a label handed backed (``_past_way``) is only measured: no assembly lays it there unless the
    # next one backs the label again, under its own backing test (``RGN-FRONT``). It meets feature labels' letters,
    # not their white parts. A backing measured after the moves, where the next assembly places the label, and
    # one a way restarts from (``cover``), meet both.
    measured = past_requests and cover is None and label.backed
    made_way: set[ObstacleOwner] = set()
    backing_measured = False
    pushes = False
    # Where the obstacles were before the way: a feature label pushed out of its row moves again from there.
    first = list(obstacles)
    while (
        met := sorted(owner for owner, letters in _hits(covered, painted, obstacles, measured=measured).items() if letters)
    ) or not backing_measured:
        # The feature labels the label meets, then each one their moves pushed (``_RowMove.pushed``), which moves
        # again off those moves (``made_way``) and pushes nothing on.
        moving: list[ObstacleOwner] = list(met)
        lifted: set[ObstacleOwner] = set()
        for position, owner in enumerate(moving):
            again = position >= len(met)
            if owner in made_way and again:
                continue
            if owner in made_way and backing_measured and cover is None and owner[:2] == (record.record_index, "feature"):
                # The backing meets a feature label that moved off the letters: the way is found again from the
                # start, off that backing (what the assembly draws there).
                return _make_way(
                    label, origin_y=origin_y, obstacles=first, hard=hard, record=record, gap=gap, may_back=may_back,
                    own_x=own_x, past_requests=past_requests, cover=(covered, painted),
                )
            if owner[:2] != (record.record_index, "feature") or owner in made_way:
                return None
            pushed_out = owner in lifted
            lifted.discard(owner)
            found = _another_row(
                owner, ((covered, painted),),
                record._replace(later={owner: record.later[owner]} if again else record.later, lifted=frozenset(lifted)),
                (labels, proposed), obstacles, gap=gap, new_rows=past_requests, past_requests=past_requests,
                start=first if pushed_out else None, measured=measured,
            )
            if found is None:
                return None
            moving.extend(found.pushed)
            lifted |= found.pushed
            pushes = pushes or bool(found.pushed)
            labels[owner[2]] = proposed[owner[2]] = found.moved
            obstacles = [*(item for item in obstacles if item.owner != owner), *found.boxes]
            made_way.add(owner)
            source_feature_index = found.moved["source_feature_index"]
            # A label that moves rows has a source feature (``linear_label_side``).
            assert source_feature_index is not None
            rows.append(FeatureLabelRow(record.record_index, source_feature_index, found.row))
            new_row = new_row or found.room
        # A way whose moves pushed feature labels is counted by the label fit once they moved again: it makes no
        # count larger than before the way, in this figure or in the next assembly's view.
        if pushes and any(
            _fit_grows(record, view, record.label_fit(start), {}) for view, start in [(labels, record.labels), (proposed, record.proposed())]
        ):
            return None
        # A request is measured by what the next assembly draws once these labels moved: nothing more where that
        # assembly places the label clear, else its backing there, which the feature labels whose letters it meets
        # make way for too; where it meets anything else the next assembly refuses it, and so does this. That
        # assembly places the letters from the label's own x, then backs them.
        candidate = _choose_candidate(
            replace(label, backed=False).moved_to(own_x), origin_y=origin_y, obstacles=obstacles, hard=hard, gap=gap
        )
        place = candidate if past_requests else label
        if not may_back or not _conflicts(place, origin_y, obstacles):
            break
        backed, covered, front = _backed_place(place, origin_y, obstacles, record.record_index, gap)
        painted = backed.ink.translated(0.0, origin_y)
        if any(box.intersects(covered) for box in hard) or any(
            item.meets(covered, painted) and item.owner[:2] != (record.record_index, "feature") for item in front
        ):
            return None
        backing_measured, measured = True, False
    # A request is judged where the next assembly places the label (``candidate``), as its backing was measured.
    if past_requests:
        label = candidate
    # A way with a new row is a request (``past_requests``): the next assembly's plan makes that row's room and
    # places the label there again.
    if new_row or not _conflicts(label, origin_y, obstacles):
        return _Way(label, proposed if past_requests else labels, obstacles, tuple(rows), (covered, painted))
    if not (may_back and _on_leaders(label, origin_y, obstacles, record.record_index)):
        return None
    # The backing is wider than the letters: it keeps clear of what is not behind it, as the letters do.
    backed, backing, front = _backed_place(label, origin_y, obstacles, record.record_index, gap)
    if any(obstacle.meets(backing, backed.ink.translated(0.0, origin_y)) for obstacle in front) or any(
        box.intersects(backing) for box in hard
    ):
        return None
    return _Way(
        backed, proposed if past_requests else labels, obstacles, tuple(rows), (backing, backed.ink.translated(0.0, origin_y))
    )


def _figure_way(
    label: LinearAnnotationLabel,
    origin_y: float,
    obstacles: Sequence[LabelObstacle],
    hard: Sequence[Aabb],
    record: _Record,
    gap: float,
    *,
    may_back: bool,
    own_x: float,
) -> tuple[_Way, dict[ObstacleOwner, _RegionCover]] | None:
    """A way the figure draws now for ``label``, measured in it only (``_make_way``), with the feature labels it
    moved, each with what it moved them off (``_way_cover``); ``None`` where there is none."""

    way = _make_way(
        label, origin_y=origin_y, obstacles=obstacles, hard=hard, record=record, gap=gap, may_back=may_back, own_x=own_x
    )
    if way is None:
        return None
    cover = way.cover
    moved = (
        (record.record_index, "feature", index)
        for index, (item, drawn) in enumerate(zip(way.labels, record.labels))
        if item is not drawn
    )
    return way, dict.fromkeys(moved, cover)


def _request_way(
    label: LinearAnnotationLabel,
    *,
    origin_y: float,
    obstacles: Sequence[LabelObstacle],
    hard: Sequence[Aabb],
    record: _Record,
    gap: float,
    may_back: bool,
    own_x: float,
) -> _Way | None:
    """The way a request finds for ``label`` (``_make_way`` with ``past_requests``). It may move again the feature
    labels that the ways of later region labels moved (``_Record.later``); where a way that does is refused (one
    of those labels finds no row again, the label fit counts more, or the backing fails), the way is found with
    those labels fixed, as where no later way moved them, so moving them again adds ways and takes none away."""

    find = partial(
        _make_way, label, origin_y=origin_y, obstacles=obstacles, hard=hard, gap=gap, may_back=may_back, own_x=own_x,
        past_requests=True,
    )
    way = find(record=record)
    return find(record=record._replace(later={})) if way is None and record.later else way


def _past_way(
    label: LinearAnnotationLabel,
    *,
    origin_y: float,
    obstacles: Sequence[LabelObstacle],
    record: _Record,
    gap: float,
    above: bool,
    may_back: bool,
    own_x: float,
) -> _Way | None:
    """``label`` moved on past the region labels it meets (``_past_region_labels``; ``obstacles`` has them where
    the next assembly draws them), as a request; ``None`` where it meets none. The record's feature labels whose
    letters it meets at that place make way for it as for any request, met by what the next assembly may draw there
    (``_way_cover``: in a track that may back it, its backing, which meets their letters but not their white parts,
    since only the next assembly lays it, under its own backing test) (``_make_way`` with ``past_requests``: met
    where the next assembly draws them, moved to another row or a new one), so the request asks for their rows
    too. Where they cannot clear it, or where it would rest on leader lines whose backing test fails there, the
    request moves the label only, as before they were measured: the next assembly places it again, and the request
    is kept or left out as any other (a refused figure in which the label is still in conflict leaves it out). With a
    label spacing below the backing's pad that move still clears more region labels than leaving the label in place.
    The move has two stops, the nearer first: past the region labels' letters, and past all they cover, their
    backings too (``backings``). The request is the way at the nearest stop where its feature labels make way for it
    in the rows the next assembly draws (no new row, ``_adds_row``), else the one at the nearest stop: a figure one
    row taller is no better than one whose labels read as clear without that row."""

    def way_past(backings: bool) -> tuple[LinearAnnotationLabel, _Way | None] | None:
        past = _past_region_labels(
            label, origin_y, obstacles, gap, above=above, may_back=may_back, record_index=record.record_index,
            own_x=own_x, backings=backings,
        )
        if past is None:
            return None
        find = partial(
            _request_way, origin_y=origin_y, obstacles=obstacles, hard=(), record=record, gap=gap, may_back=may_back,
            own_x=own_x,
        )
        # A request draws no backing: the next assembly places the label again, and may back it there, so the
        # feature labels whose letters that backing would meet make way for it (``_make_way``). Where that way is
        # refused (the backing meets more than feature labels, so that assembly would not lay it), they make way
        # for its letters, as in a track that may not back it.
        way = find(replace(past, backed=may_back))
        return past, (find(past) if way is None and may_back else way)

    stops = (way_past(backings) for backings in (False, True))
    nearest = next(stops)
    if nearest is None:
        return None
    past, way = next(
        (
            stop
            for stop in chain((nearest,), stops)
            if stop is not None and stop[1] is not None and not _adds_row(record, stop[1].labels)
        ),
        nearest,
    )
    letters = past.ink.translated(0.0, origin_y)
    return way if way is not None else _Way(past, record.proposed(), list(obstacles), (), (letters, letters))


def _adds_row(record: _Record, labels: Sequence[LinearLabel]) -> bool:
    """Whether the record's feature labels ``labels`` stand, on a side, in a row beyond those the next assembly
    draws without them (``_Record.proposed``)."""

    def tops(items: Sequence[LinearLabel]) -> dict[tuple[float, float], int]:
        top: dict[tuple[float, float], int] = {}
        for item in items:
            if (side := linear_label_side(item)) is not None:
                top[side] = max(top.get(side, 0), linear_label_row(item))
        return top

    before = tops(record.proposed())
    return any(row > before.get(side, 0) for side, row in tops(labels).items())


def _request(
    label: LinearAnnotationLabel,
    *,
    origin_y: float,
    next_view: Sequence[LabelObstacle],
    hard: Sequence[Aabb],
    record: _Record,
    gap: float,
    track: ResolvedAnnotationTrack,
    clear: bool,
) -> tuple[_Way | None, LinearAnnotationLabel]:
    """The request of ``label`` and the place the next assembly draws it at, both measured in ``next_view`` (the
    other labels where that assembly draws them), where that assembly places it, from its own x: the record's
    feature labels make way for it there (``_make_way`` with ``past_requests``), else it moves past the region
    labels it meets (``_past_way``, not in a clipped track, whose letters past its room would be cut). A label in
    conflict in this figure requests whatever way is found, also where the figure could not clear it without a
    new row. A label this figure draws ``clear`` requests only where the next assembly places it in conflict (the
    requests before it moved what it is placed against) and must move something to clear it there; where that
    assembly places it clear, or backs it on leader lines with nothing moved, it requests nothing."""

    may_back = not track.clipped
    start = _choose_candidate(label, origin_y=origin_y, obstacles=next_view, hard=hard, gap=gap)
    if clear and not _conflicts(start, origin_y, next_view):
        return None, start
    way = _request_way(
        start, origin_y=origin_y, obstacles=next_view, hard=hard, record=record, gap=gap, may_back=may_back,
        own_x=label.x,
    )
    if way is None and not track.clipped:
        way = _past_way(
            start, origin_y=origin_y, obstacles=next_view, record=record, gap=gap,
            above=track.labels_above, may_back=may_back, own_x=label.x,
        )
    if way is None or (clear and not way.rows and way.label.y == start.y):
        return None, start if way is None else way.label
    return way, way.label


def _moved_on(requests: Sequence[LabelRoomRequest], rows: Sequence[FeatureLabelRow]) -> list[LabelRoomRequest]:
    """``requests`` without the rows of the feature labels a later request moves on (``rows``): one row per
    feature label, the later one."""

    moved = {row.source_feature_index for row in rows}
    return [request._replace(rows=tuple(row for row in request.rows if row.source_feature_index not in moved)) for request in requests]


class _Placement(NamedTuple):
    """A region label this figure places: as its track gives it (``label``), where the figure draws it
    (``moved``), whether it is left there in conflict (no way the figure draws clears it; a label drawn clear, or
    in front of leader lines on its backing, is in none), its owner, its slot and that slot's origin, the ink of its track it keeps off (``hard``), its
    track, whether that slot's band meets the feature labels' room (``_Record.in_room``), and the feature labels its
    way moved (``made_way``, by owner), each with what that way moved it off (``_way_cover``)."""

    label: LinearAnnotationLabel
    moved: LinearAnnotationLabel
    in_conflict: bool
    owner: ObstacleOwner
    slot_id: str
    origin_y: float
    hard: list[Aabb]
    track: ResolvedAnnotationTrack
    in_room: bool
    made_way: Mapping[ObstacleOwner, _RegionCover]


def _settle_white_only(
    placements: list[_Placement],
    waiting: Sequence[int],
    obstacles: list[LabelObstacle],
    record: _Record,
    rows: dict[int, FeatureLabelRow],
    gap: float,
) -> tuple[list[LabelObstacle], _Record]:
    """The ways of the region labels at ``waiting`` (positions in ``placements``), whose letters met only white
    parts where they were placed (``_meets_white_only``), made once every label is placed: none where the ways of
    the labels placed after one cleared it, else its feature labels move to rows the figure draws, off every label
    placed (``RGN-YIELD-ROW``), else it keeps the conflict, counted and requested (``_counted_requests``). Updates
    ``placements`` and ``rows``; returns the obstacles and the record after those ways."""

    for position in waiting:
        placement = placements[position]
        others = [obstacle for obstacle in obstacles if obstacle.owner != placement.owner]
        found = (
            _figure_way(
                placement.moved, placement.origin_y, others, placement.hard, record, gap,
                may_back=not placement.track.clipped, own_x=placement.label.x,
            )
            if _conflicts(placement.moved, placement.origin_y, others)
            else None
        )
        if found is None:
            continue
        way, made_way = found
        placements[position] = placement._replace(moved=way.label, in_conflict=False, made_way=made_way)
        record = record._replace(labels=way.labels)
        obstacles = [*way.obstacles, _region_obstacle(way.label, placement.origin_y, placement.owner)]
        rows.update((row.source_feature_index, row) for row in way.rows)
    return obstacles, record


def _counted_requests(
    placements: Sequence[_Placement],
    obstacles: Sequence[LabelObstacle],
    record: _Record,
    *,
    proposal: LabelRoomProposal | None,
    gap: float,
) -> tuple[list[LabelRoomRequest], int, list[RegionLabelConflict]]:
    """The requests of ``placements`` (``_request``; with a ``proposal``, of those it does not leave out), with
    the region label pairs they leave and those labels in conflict, each counted in the figure as drawn once every
    label is placed (``obstacles``: the feature labels where the ways of the later labels moved them too), against
    the region labels placed before it only. A conflict that a later label's way cleared is no conflict of the
    figure, so it is neither counted nor requested; a way makes no new overlap, so none is added. Each request is
    measured where the next assembly draws the labels, past the places requested before it."""

    requests: list[LabelRoomRequest] = []
    # Each region label counted so far at the place the next assembly draws it at (moved past other region labels
    # where a request shifts it), which the later labels' requests pass (the counts of this figure stay at the places
    # it draws); what it covers there is read when they are measured (``_next_view``), by every way a later
    # label requests (``_request``).
    next_labels: dict[ObstacleOwner, _NextLabel] = {}
    conflicts_left: list[RegionLabelConflict] = []
    overlaps = 0
    order = {placement.owner: position for position, placement in enumerate(placements)}
    for position, placement in enumerate(placements):
        drawn = [obstacle for obstacle in obstacles if order.get(obstacle.owner, -1) < position]
        label, moved, in_conflict, owner, slot_id, origin_y, hard, track, in_room, _made_way = placement
        # The feature labels the ways of the later labels moved, each with what those ways moved it off.
        later: dict[ObstacleOwner, tuple[_RegionCover, ...]] = {}
        for after in placements[position + 1 :]:
            for moved_owner, cover in after.made_way.items():
                later[moved_owner] = (*later.get(moved_owner, ()), cover)
        record = record._replace(later=later)
        key = (record.record_index, owner[2])
        requests_room = proposal is not None and key not in proposal.left_out
        conflicts = _conflicts(moved, origin_y, drawn) if in_conflict else 0
        # A request is measured where the next assembly draws the labels: for a label in conflict here, and for one
        # drawn clear here once the requests before it moved what that assembly places it against.
        request, next_place = (
            _request(
                label, origin_y=origin_y, next_view=_next_view(drawn, record, next_labels), hard=hard,
                record=record, gap=gap, track=track, clear=not conflicts,
            )
            if requests_room and (conflicts or requests)
            else (None, moved)
        )
        if request is not None:
            # The next assembly places them, and the figure keeps it when it is better (``keeps_feature_label_rows``).
            # A way found past other region labels (``_past_way``) moves the label there too.
            shift = (
                None
                if request.label.y == moved.y
                else RegionLabelShift(slot_id, record.record_index, moved.annotation_id, request.label.y - moved.y)
            )
            requests.append(LabelRoomRequest(key, conflicts, request.rows, shift))
            requests[:-1] = _moved_on(requests[:-1], request.rows)
            # The later requests' rows are measured with these labels where the next assembly draws them.
            record = record._replace(
                requested={
                    index: item for index, (item, drawn_label) in enumerate(zip(request.labels, record.labels)) if item is not drawn_label
                }
            )
        overlaps += conflicts
        if conflicts:
            conflicts_left.append(_conflict(moved, key, origin_y, drawn, may_back=not track.clipped))
        next_labels[owner] = _NextLabel(next_place, origin_y, not track.clipped)
        if in_room:
            record = record._replace(in_room=record.in_room | {owner})
    return requests, overlaps, conflicts_left


def place_linear_annotation_labels(
    *,
    record_index: int,
    record_length: int,
    sequence_width: float,
    plan: LinearRecordVerticalPlan,
    annotation_track_layouts: Mapping[str, ResolvedAnnotationTrack],
    obstacles: Sequence[LabelObstacle],
    feature_labels: Sequence[LinearLabel],
    glyphs: Sequence[Aabb],
    font_family: str,
    label_style: FeatureLabelStyle,
    gap: float,
    proposal: LabelRoomProposal | None,
    row: Sequence[tuple[Sequence[LinearLabel], float]],
    row_position: int,
    definition_boxes: Sequence[Aabb],
) -> PlacedAnnotationLabels:
    """Each annotation slot's labels on one record, placed along their spans (slot-local y).

    ``obstacles`` is the ink placed before these labels (the record's feature
    labels and leaders, the record names and definition text, the other
    records of its row), from this record's bar start and axis; ``glyphs``
    the record's feature glyph boxes (``linear_feature_glyph_boxes``). The
    record's ``feature_labels`` may make way (LP-D82), with what their
    ``label_style`` draws with their letters; a ``proposal`` lets the labels it does not leave out request
    room (a move to a new row, a move past other region labels); without one, none does. ``row`` and ``row_position`` are where the label fit counts the row's feature labels
    (each record's labels with its start, in the order the figure draws them, and this record's place in
    that order), with the record's ``definition_boxes`` (its definition text in its
    feature labels' coordinates; required, as without them a move could cover that text, OV-1436); no
    move makes that count larger. A placed label still over an obstacle counts one pair per obstacle
    owner.
    """

    obstacles = list(obstacles)
    record = _Record(
        record_index,
        list(feature_labels),
        plan.features_origin_y,
        label_style,
        tuple(
            LabelObstacle(box, (record_index, "ink", index))
            for index, box in enumerate(_track_inks(plan, "", glyphs, sequence_width))
        ),
        tuple(row),
        row_position,
        tuple(definition_boxes),
        {},
        frozenset(),
        {},
        frozenset(),
    )
    features_band = next((slot.reserve_band for slot in plan.slots if slot.renderer == "features"), None)
    placed: dict[str, tuple[LinearAnnotationLabel, ...]] = {}
    font_sizes: list[float] = []
    # One row per feature label, by source feature: a later move moves it on from the row an earlier one gave it.
    rows: dict[int, FeatureLabelRow] = {}
    rooms_left_out = FITS
    left_out_sizes: list[float] = []
    # The labels this figure places, in order: their places first, with the ways the figure draws (those of labels
    # whose letters meet only white parts once every label is placed, ``_settle_white_only``); their counts and
    # requests then, once every way is made (``_counted_requests``).
    placements: list[_Placement] = []
    waiting: list[int] = []
    for slot in plan.slots:
        track = annotation_track_layouts.get(slot.id)
        if slot.renderer != "annotations" or track is None:
            continue
        left_out = region_rooms_left_out((track,), record_index)
        rooms_left_out += left_out.fit
        left_out_sizes.extend(left_out.left_out_font_sizes)
        params = annotation_track_params_from_mapping(slot.params)
        labels = linear_annotation_labels(
            track,
            record_index=record_index,
            record_length=record_length,
            bar_length_px=sequence_width,
            covers_slots=slot.spans_slots,
            frame=linear_annotation_slot_frame(plan, slot.id),
            font_family=font_family,
            params=params,
        )
        placed[slot.id] = ()
        origin_y = float(slot.origin_y)
        hard = _track_inks(plan, slot.id, glyphs, sequence_width)
        # A clipped track's letters are clipped with it, so they cannot come in front on a backing.
        may_back = not track.clipped
        in_room = features_band is not None and slot.reserve_band.intersects(features_band)
        for label in labels:
            owner: ObstacleOwner = (record_index, "region", len(font_sizes))
            moved = _choose_candidate(label, origin_y=origin_y, obstacles=obstacles, hard=hard, gap=gap)
            in_conflict = bool(_conflicts(moved, origin_y, obstacles))
            waits = in_conflict and _meets_white_only(moved, origin_y, obstacles)
            if waits:
                waiting.append(len(placements))
            found = (
                _figure_way(moved, origin_y, obstacles, hard, record, gap, may_back=may_back, own_x=label.x)
                if in_conflict and not waits
                else None
            )
            made_way: dict[ObstacleOwner, _RegionCover] = {}
            if found is not None:
                way, made_way = found
                moved, in_conflict = way.label, False
                record = record._replace(labels=way.labels)
                obstacles = way.obstacles
                rows.update((row.source_feature_index, row) for row in way.rows)
            obstacles.append(_region_obstacle(moved, origin_y, owner))
            placements.append(_Placement(label, moved, in_conflict, owner, slot.id, origin_y, hard, track, in_room, made_way))
            font_sizes.append(moved.font_size)
    obstacles, record = _settle_white_only(placements, waiting, obstacles, record, rows, gap)
    for placement in placements:
        placed[placement.slot_id] += (placement.moved,)
    requests, overlaps, conflicts_left = _counted_requests(placements, obstacles, record, proposal=proposal, gap=gap)
    return PlacedAnnotationLabels(
        placed,
        RecordRegionLabels(tuple(font_sizes), overlaps, tuple(conflicts_left), rooms_left_out, tuple(left_out_sizes)),
        tuple(rows.values()),
        tuple(requests),
    )


def linear_annotation_label_inks(
    labels: AnnotationLabelsBySlot, plan: LinearRecordVerticalPlan, record_index: int
) -> list[LabelObstacle]:
    """What a record's placed annotation labels cover, from its bar start and axis."""

    placed = [
        (label, float(plan.slot_by_id(slot_id).origin_y))
        for slot_id, slot_labels in labels.items()
        for label in slot_labels
    ]
    return [_region_obstacle(label, origin_y, (record_index, "region", index)) for index, (label, origin_y) in enumerate(placed)]


__all__ = [
    "AnnotationLabelsBySlot",
    "LabelObstacle",
    "ObstacleOwner",
    "PlacedAnnotationLabels",
    "linear_annotation_label_inks",
    "linear_annotation_slot_frame",
    "linear_feature_glyph_boxes",
    "linear_feature_label_obstacles",
    "place_linear_annotation_labels",
]
