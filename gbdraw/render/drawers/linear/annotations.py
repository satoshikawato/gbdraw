"""Linear annotation SVG geometry."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from functools import partial
from typing import Literal, NamedTuple

from svgwrite.base import BaseElement

from gbdraw.svg.elements import ClipPath, Group, Line, Path, Rect, Text

from gbdraw.annotations import (
    AnnotationTrackParams,
    MarkPart,
    RegionAnnotationStyle,
    ResolvedAnnotationTrack,
    ResolvedRegionAnnotation,
    annotation_label_font_size,
    apply_feature_underlay_dom_attributes,
    effective_annotation_style,
    is_auto_feature_underlay,
    mark_parts,
)
from gbdraw.annotations.models import annotation_solid_fill
from gbdraw.annotations.layout import (
    LabelExtent,
    PlacedRegionAnnotation,
    lane_count_of,
    lane_edge_px,
    LANE_EXTENT_PX,
    lane_width_px,
)
from gbdraw.core.text import italic_markup_runs
from gbdraw.layout.linear import VerticalBand
from gbdraw.layout.spatial import Aabb
from gbdraw.layout.text_geometry import TextAnchor
from gbdraw.render.drawers.annotation_marks import (
    ANNOTATION_ID_ATTRIBUTE,
    ANNOTATION_SET_ID_ATTRIBUTE,
    MarkReach,
    annotation_dom_id,
    cap_size,
    gradient_fill_group,
    gradient_steps,
    label_ink_offsets,
    mark_reach,
    past_span_edge,
)
from gbdraw.render.drawers.label_backing import BackedRegionLabel, backing_box, backing_rect, region_label_front
from gbdraw.render.drawers.linear.wrap_rows import wrap_row_group
from gbdraw.render.group_content import GroupContent
from gbdraw.render.patterns import hatch_pattern, hatch_pattern_id, hatch_pattern_paint
from gbdraw.svg.ids import stable_svg_id
from gbdraw.svg.path_data import path_number
from gbdraw.svg.text_path import write_text_runs


@dataclass(frozen=True)
class LinearAnnotationLabel:
    """One Linear annotation label as it is drawn (``dominant-baseline=central``).

    ``x`` and ``y`` anchor the text in record-local x and slot-local y;
    ``ink`` is the box of its painted letters in the same frame, and
    ``segments`` the x ranges of its marks: the label's centre may move along
    them, never into a gap between them. ``mark_edge`` is the y, on the
    letters' side, where the paint of its mark (or the slot it keeps clear of)
    begins, ``label_offset`` from the letters; the ``backing`` never crosses it
    (OV-1290). ``boxes`` are the filled rectangles of a band or highlight
    mark, where the label may sit instead (LP-D75). A ``backed`` label is
    drawn in front of the record's leader lines on its ``backing`` (LP-D82).
    """

    annotation_id: str
    text: str
    x: float
    y: float
    anchor: TextAnchor
    font_size: float
    color: str
    ink: Aabb
    segments: tuple[tuple[float, float], ...]
    mark_edge: float
    boxes: tuple[Aabb, ...] = ()
    backed: bool = False

    @property
    def backing(self) -> Aabb:
        """The box a backed label is drawn on: the one geometry its drawer and its count read. It
        stops at ``mark_edge``, so its padding never reaches past ``label_offset`` into its own
        mark or the feature glyphs under it."""

        return backing_box(self.ink, self.font_size, edge_y=self.mark_edge)

    @property
    def footprint(self) -> Aabb:
        """What the drawn label covers: its backing when it has one, else its letters."""

        return self.backing if self.backed else self.ink

    def translated(self, dx: float, dy: float) -> LinearAnnotationLabel:
        return replace(self, x=self.x + dx, y=self.y + dy, ink=self.ink.translated(dx, dy))

    def moved_to(self, x: float) -> LinearAnnotationLabel:
        return replace(self, x=x, ink=self.ink.translated(x - self.x, 0.0))


class AnnotationRowFrame(NamedTuple):
    """A slot on one row of a wrapped record: how far it lies below the slot's first-row frame, and its height there."""

    shift_y: float
    height_px: float


@dataclass(frozen=True)
class AnnotationSlotFrame:
    """An annotation slot as its marks are drawn, slot-local: its height on the first row, its frame on each row of a
    wrapped record (none on an unwrapped one), each strand's lane of the feature track it covers (none when it
    covers no track that separates the strands; the same on every row), and the feature lanes its labels stand beyond
    (``ResolvedAnnotationTrack.labels_beyond_slot``; none where they stand beside their marks). Those lanes lie on the
    axis, where a record is never wrapped, so a wrapped record has none."""

    height_px: float
    row_frames: tuple[AnnotationRowFrame, ...] = ()
    strand_bands: Mapping[Literal["+", "-"], VerticalBand] = field(default_factory=dict)
    beyond_band: VerticalBand | None = None

    def clip_path(
        self, clip_id: str, *, y_offset_px: float, bar_length_px: float, labels: Sequence[LinearAnnotationLabel]
    ) -> ClipPath:
        """The clip of a clipped track: one rectangle per row, the slot's height on each of them.

        The set size bounds the slot across its lanes only. Along the bar each rectangle holds the bar and the
        letters of ``labels``, which may hang past the bar's ends (the figure grows to hold them); the packer
        leaves out the labels the set size would cut.
        """

        clip_path = ClipPath(id=clip_id)
        start: float = min((0, *(label.ink.min_x for label in labels)))  # an int 0 keeps the bytes of x="0"
        end = max((float(bar_length_px), *(label.ink.max_x for label in labels)))
        for frame in self.row_frames or (AnnotationRowFrame(0.0, float(self.height_px)),):
            clip_path.add(
                Rect(
                    insert=(start, float(y_offset_px) + frame.shift_y),
                    size=(float(end) - float(start), frame.height_px),
                )
            )
        return clip_path


def _band_height_factor(mark: str) -> float:
    """The share of its lane a ``highlight`` or ``band`` rectangle fills."""

    return 1.0 if mark == "highlight" else 0.84


def _room_before(track: ResolvedAnnotationTrack, placement: PlacedRegionAnnotation, row: int) -> float:
    return track.room_before(placement.annotation.record_index, row, placement.lane)


def _lane_top(
    track: ResolvedAnnotationTrack, placement: PlacedRegionAnnotation, row: int, lane_height: float, padding_px: float
) -> float:
    """The slot-local y of the top of a placement's lane on ``row``: lanes stack down from the slot's padding,
    each past the label room of the gaps above it on that row (``ResolvedAnnotationTrack.room_before``)."""

    room = _room_before(track, placement, row)
    return lane_edge_px(placement.lane, lane_height, padding_px=padding_px, room_before_px=room)


def _lane_center(
    track: ResolvedAnnotationTrack, placement: PlacedRegionAnnotation, row: int, lane_height: float, padding_px: float
) -> float:
    """The slot-local y of the middle of a placement's lane on ``row`` (``_lane_top``)."""

    room = _room_before(track, placement, row)
    return lane_edge_px(placement.lane + 0.5, lane_height, padding_px=padding_px, room_before_px=room)


def _band_rect(mark: str, lane_center: float, lane_height: float, x1: float, x2: float) -> tuple[float, float, float, float]:
    """The ``(x, y, width, height)`` of one part of a ``band`` or ``highlight`` mark."""

    height_factor = _band_height_factor(mark)
    return x1, lane_center - 0.5 * height_factor * lane_height, max(0.1, x2 - x1), height_factor * lane_height


def _solid_fill(annotation: ResolvedRegionAnnotation, style: RegionAnnotationStyle) -> str:
    """The fill colour of a ``band`` or ``highlight`` mark without hatching (``none`` for none)."""

    return annotation_solid_fill(annotation.mark, style)


def _band_paint(
    target: Group,
    definitions: dict[str, BaseElement],
    annotation: ResolvedRegionAnnotation,
    style: RegionAnnotationStyle,
    part: MarkPart,
    start: float,
    end: float,
    record_length: int,
    scale: float,
    band: tuple[float, float],
) -> str:
    """The fill of one part of a band or highlight mark: its hatch pattern (added to ``definitions``), its solid
    fill, or ``none`` over the steps of its gradient (added to ``target`` before the mark's outline). ``band``
    is the part's top and height."""

    if style.hatch:
        definitions.setdefault(hatch_pattern_id(style.hatch), hatch_pattern(style.hatch))
        return hatch_pattern_paint(style.hatch)
    if style.gradient is None:
        return _solid_fill(annotation, style)
    top, height = band
    x2 = float(end) * scale
    steps = gradient_steps(
        annotation, style.gradient, part, start, end, record_length=record_length, length_px=x2 - start * scale
    )
    target.add(gradient_fill_group(steps, style.fill_opacity, lambda step, color: Rect(
        insert=(float(step) * scale, top), size=(max(0.1, x2 - float(step) * scale), height), fill=color, stroke="none",
    )))
    return "none"


def _label_boxes(
    annotation: ResolvedRegionAnnotation,
    style: RegionAnnotationStyle,
    lane: tuple[float, float],
    *,
    scale: float,
    segments: Sequence[tuple[int, int]],
) -> tuple[Aabb, ...]:
    """The filled rectangles of a mark a label may sit inside (LP-D75): a band or highlight
    with a solid fill, as ``_band_part`` draws its parts in its ``lane`` (middle y and height, ``_mark_lane``);
    a hatched, unfilled, bracket or line mark has none."""

    if annotation.mark not in {"band", "highlight"} or style.hatch or _solid_fill(annotation, style) == "none":
        return ()
    lane_center, lane_height = lane
    boxes: list[Aabb] = []
    for start, end in segments:
        x, y, width, height = _band_rect(annotation.mark, lane_center, lane_height, float(start) * scale, float(end) * scale)
        boxes.append(Aabb(x, y, x + width, y + height))
    return tuple(boxes)


def _label_anchor(style: RegionAnnotationStyle) -> TextAnchor:
    return "start" if style.label_position == "start" else "end" if style.label_position == "end" else "middle"


def _record_lanes(
    track: ResolvedAnnotationTrack,
    *,
    record_index: int,
    height_px: float,
    params: AnnotationTrackParams,
) -> tuple[list[PlacedRegionAnnotation], float]:
    """The record's placements and the height of one lane."""

    placements = [item for item in track.placements if item.annotation.record_index == record_index]
    return placements, _lane_height(track, placements, height_px, params)


def _lane_height(
    track: ResolvedAnnotationTrack,
    placements: Sequence[PlacedRegionAnnotation],
    height_px: float,
    params: AnnotationTrackParams,
) -> float:
    """The height of one lane of the record's ``placements`` in a slot ``height_px`` high: the lanes share it less
    its padding and the slot's label room (``lane_width_px``)."""

    lane_count = lane_count_of(placements)
    return (
        LANE_EXTENT_PX
        if track.clipped
        else lane_width_px(
            float(height_px), padding_px=params.padding_px, room_px=track.lane_room_px, lane_count=lane_count
        )
    )


def _mark_lane(
    track: ResolvedAnnotationTrack,
    placement: PlacedRegionAnnotation,
    placements: Sequence[PlacedRegionAnnotation],
    *,
    row: int,
    y_offset_px: float,
    frame: AnnotationSlotFrame,
    lane_height: float,
    params: AnnotationTrackParams,
) -> tuple[float, float]:
    """The middle y of a placement's lane on ``row`` and the lane's height: in its strand's lane of
    ``frame.strand_bands`` (a slot that covers a feature track that separates the strands), else in the slot's
    band."""

    strand = placement.annotation.display_strand
    band = frame.strand_bands.get(strand) if strand is not None else None
    if band is not None:
        y_offset_px = float(y_offset_px) + band.top_y
        lane_height = _lane_height(track, placements, band.height, params)
    return float(y_offset_px) + _lane_center(track, placement, row, lane_height, params.padding_px), lane_height


def _label_rows(
    track: ResolvedAnnotationTrack,
    *,
    record_index: int,
    covers_slots: bool,
    height_px: float,
    font_family: str,
    params: AnnotationTrackParams,
    wrap_row: int | None = None,
    beyond_band: VerticalBand | None = None,
) -> list[tuple[PlacedRegionAnnotation, RegionAnnotationStyle, float, tuple[float, float, float, float]]]:
    """Each labelled region of the record (of one row when ``wrap_row`` is given): its style, the label's
    slot-local ``y`` and its ink offsets.

    The letters keep ``label_offset`` from the painted edge of the mark on the
    track's side (``ResolvedAnnotationTrack.labels_above``, OV-844), and as far
    from ``beyond_band``, the feature lanes an overlay lying on them puts its
    labels beyond (``labels_beyond_slot``, OV-3078), where that is farther. A slot that
    ``covers_slots`` (the plan's ``spans_slots``) keeps them outside every slot
    it covers too: ``label_offset`` beyond the slot's edge, or beyond the
    mark's paint where it passes that edge, so the place does not depend on
    the overlay's own height (OV-1156, review 1176). The paint passes the edge
    where ``MarkReach.past_lane_edge`` exceeds ``padding_px``: with lane
    height ``h``, a stroke wider than ``2 * padding_px`` (highlight),
    ``2 * padding_px + 0.16 * h`` (band) or ``h + 2 * padding_px`` (bracket,
    line), or an arrow cap whose ``min(5, 0.35 * h) + stroke_width * sqrt(0.5) / 2``
    exceeds ``h / 2 + padding_px``. A label whose place another label's letters
    take stands ``ResolvedAnnotationTrack.label_shift`` from there, so its room
    and its place both follow it.
    """

    if not params.show_labels:
        return []
    placements, lane_height = _record_lanes(track, record_index=record_index, height_px=height_px, params=params)
    above = track.labels_above
    rows = []
    for placement in placements:
        annotation = placement.annotation
        # A label the track leaves out (no room, or cut by its clip) is not drawn, placed or given room.
        if not track.draws_label(annotation):
            continue
        style = effective_annotation_style(annotation, params)
        row = annotation.label_anchor(style.label_position, join_origin=track.join_origin).part.row
        if wrap_row is not None and row != wrap_row:
            continue
        size = annotation_label_font_size(style, track.label_font_size)
        offsets = label_ink_offsets(italic_markup_runs(annotation.label), font_family, size, _label_anchor(style))
        _left, _right, top, bottom = offsets
        reach = linear_annotation_mark_reach(annotation, style, lane_height)
        if covers_slots:
            # Beyond the slot edge, or beyond the mark's paint where it passes that edge.
            lane_top = _lane_top(track, placement, row, lane_height, params.padding_px)
            inset = lane_top if above else float(height_px) - lane_top - lane_height
            near = past_span_edge(reach, inset) + float(style.label_offset)
            y = -near - bottom if above else float(height_px) + near - top
        else:
            lane_center = _lane_center(track, placement, row, lane_height, params.padding_px)
            near = reach.from_centre + float(style.label_offset)
            y = lane_center - near - bottom if above else lane_center + near - top
            if beyond_band is not None:
                gap = float(style.label_offset)
                y = min(y, beyond_band.top_y - gap - bottom) if above else max(y, beyond_band.bottom_y + gap - top)
        # A label the placement moved past another label's letters (``ResolvedAnnotationTrack.label_shifts``).
        rows.append((placement, style, y + track.label_shift(annotation), offsets))
    return rows


def linear_annotation_label_room(
    track: ResolvedAnnotationTrack,
    *,
    record_index: int,
    covers_slots: bool,
    height_px: float,
    font_family: str,
    params: AnnotationTrackParams,
    wrap_row: int | None = None,
    beyond_band: VerticalBand | None = None,
) -> float:
    """How far the record's labels (one row's, when ``wrap_row`` is given) reach beyond the slot's ``height_px``
    on their side.

    The room holds the letters and ``label_offset`` beyond them too, so the
    axis line, the next slot or the record edge keeps that gap (OV-844).
    """

    above = track.labels_above
    room = 0.0
    for _placement, style, y, (_left, _right, top, bottom) in _label_rows(
        track,
        record_index=record_index,
        covers_slots=covers_slots,
        height_px=height_px,
        font_family=font_family,
        params=params,
        wrap_row=wrap_row,
        beyond_band=beyond_band,
    ):
        far = -(y + top) if above else y + bottom - float(height_px)
        room = max(room, far + float(style.label_offset))
    return room


def linear_annotation_mark_reach(
    annotation: ResolvedRegionAnnotation, style: RegionAnnotationStyle, lane_height: float
) -> MarkReach:
    """How far a Linear mark paints across its lane on its label's side (``MarkReach``), where its label stands
    ``label_offset`` beyond: a band fills ``_band_height_factor`` of its lane, and an arrow cap is a head of two
    diagonals. The lane packer measures the same paint (``LabelSizing.reach``, ``linear_annotation_mark_past_lane``)."""

    return mark_reach(annotation, style, lane_height, fill_share=_band_height_factor(annotation.mark), arrow_heads=True)


def linear_annotation_mark_past_lane(
    annotation: ResolvedRegionAnnotation, style: RegionAnnotationStyle, lane_height: float
) -> float:
    """How far a Linear mark paints past its lane's edge on its label's side (``linear_annotation_mark_reach``):
    the lane packer's ``MarkReachMeasure``."""

    return linear_annotation_mark_reach(annotation, style, lane_height).past_lane_edge


def linear_annotation_label_extent(
    annotation: ResolvedRegionAnnotation,
    style: RegionAnnotationStyle,
    font_size: float,
    _place_bp: float,
    _mark_offset_px: float,
    *,
    font_family: str,
    bp_per_px: Mapping[int, float],
) -> LabelExtent:
    """A region label's letters as ``linear_annotation_labels`` draws them at its place (``label_ink_offsets`` at
    its anchor): the bp they reach on each side of the place, at the record's ``bp_per_px``, and the height they
    take. The lane packer's measure (``LabelSizing.extent``); a Linear label's letters do not depend on its lane,
    and are never cut, so it is drawn wherever it stands."""

    left, right, top, bottom = label_ink_offsets(
        italic_markup_runs(annotation.label), font_family, font_size, _label_anchor(style)
    )
    scale = float(bp_per_px.get(annotation.record_index, 1.0))
    return LabelExtent(left * scale, right * scale, bottom - top, drawn=True)


def linear_annotation_labels(
    track: ResolvedAnnotationTrack,
    *,
    record_index: int,
    record_length: int,
    bar_length_px: float,
    covers_slots: bool,
    frame: AnnotationSlotFrame,
    font_family: str,
    params: AnnotationTrackParams,
) -> tuple[LinearAnnotationLabel, ...]:
    """The labels of one record's annotation track at their ``label_position``, in the slot's ``frame``, the one
    its marks are drawn in (``linear_annotation_track_content``).

    On a wrapped record (``frame.row_frames``) a label stands on the row of its place (``label_anchor``), its y
    moved from that row's frame into the slot's first-row frame.
    """

    height_px = frame.height_px
    row_frames = frame.row_frames

    scale = float(bar_length_px) / max(1, int(record_length))
    placements, _lane = _record_lanes(track, record_index=record_index, height_px=height_px, params=params)
    above = track.labels_above
    labels: list[LinearAnnotationLabel] = []
    candidates = (
        [
            (row_item, row_frame.shift_y)
            for row, row_frame in enumerate(row_frames)
            for row_item in _label_rows(
                track,
                record_index=record_index,
                covers_slots=covers_slots,
                height_px=row_frame.height_px,
                font_family=font_family,
                params=params,
                wrap_row=row,
            )
        ]
        if row_frames
        else [
            (row_item, 0.0)
            for row_item in _label_rows(
                track,
                record_index=record_index,
                covers_slots=covers_slots,
                height_px=height_px,
                font_family=font_family,
                params=params,
                beyond_band=frame.beyond_band,
            )
        ]
    )
    for (placement, style, row_y, (left, right, top, bottom)), shift_y in candidates:
        annotation = placement.annotation
        place = annotation.label_anchor(style.label_position, join_origin=track.join_origin)
        row = place.part.row
        y = row_y + shift_y
        lane_height = _lane_height(track, placements, row_frames[row].height_px if row_frames else height_px, params)
        # The parts the mark draws on the label's row, which the label may sit inside.
        segments = tuple(
            (part.start, part.end)
            for part in mark_parts(annotation, join_origin=track.join_origin)
            if part.row == row
        )
        anchor = _label_anchor(style)
        x = place.bp * scale
        labels.append(
            LinearAnnotationLabel(
                annotation_id=annotation.id,
                text=annotation.label,
                x=x,
                y=y,
                anchor=anchor,
                font_size=annotation_label_font_size(style, track.label_font_size),
                color=style.label_color,
                ink=Aabb(x + left, y + top, x + right, y + bottom),
                segments=tuple((float(start) * scale, float(end) * scale) for start, end in segments),
                mark_edge=y + bottom + style.label_offset if above else y + top - style.label_offset,
                # A clipped track may hide part of its marks.
                boxes=()
                if track.clipped
                else tuple(
                    box.translated(0.0, shift_y)
                    for box in _label_boxes(
                        annotation,
                        style,
                        _mark_lane(
                            track,
                            placement,
                            placements,
                            row=row,
                            y_offset_px=0.0,
                            frame=frame,
                            lane_height=lane_height,
                            params=params,
                        ),
                        scale=scale,
                        segments=segments,
                    )
                ),
            )
        )
    return tuple(labels)


def _label_text(label: LinearAnnotationLabel, font_family: str, y_offset_px: float = 0.0) -> Text:
    """A label's ``<text>``: its runs (``italic_markup_runs``) as ``write_text_runs`` writes them."""

    text = Text(
        "",
        insert=(label.x, y_offset_px + label.y),
        fill=label.color,
        stroke="none",
        font_size=label.font_size,
        font_family=font_family,
        text_anchor=label.anchor,
        dominant_baseline="central",
    )
    return write_text_runs(text, italic_markup_runs(label.text))


class _RecordMarks(NamedTuple):
    """What every mark of one record's annotation track reads (``linear_annotation_track_content``): the track, the
    record's placements and identity, its scale (px per bp), the slot's frame and offset, the track's parameters,
    and the height of one lane of the slot's band."""

    track: ResolvedAnnotationTrack
    placements: Sequence[PlacedRegionAnnotation]
    record_id: str
    record_index: int
    record_length: int
    scale: float
    y_offset_px: float
    frame: AnnotationSlotFrame
    params: AnnotationTrackParams
    slot_lane_height: float


class _AnnotationMark(NamedTuple):
    """One annotation as its parts are drawn: its effective style, its stroke dash (``None`` for a solid stroke),
    and whether it is an automatic feature underlay."""

    annotation: ResolvedRegionAnnotation
    style: RegionAnnotationStyle
    dash: str | None
    underlay: bool


def _annotation_dom_id(track: ResolvedAnnotationTrack, record_index: int, annotation_id: str) -> str:
    """The id of an annotation's item in the record's track, which its marks and its backed label share."""

    return annotation_dom_id(
        record_index=record_index,
        slot_id=track.slot_id,
        set_id=track.set_id,
        annotation_id=annotation_id,
    )


def _item_group(record: _RecordMarks, annotation: ResolvedRegionAnnotation, underlay: bool) -> Group:
    """An annotation's item group, with the attributes that name it; an automatic feature underlay's marks carry
    the feature's attributes instead (``apply_feature_underlay_dom_attributes``)."""

    track = record.track
    item_group = Group(id=_annotation_dom_id(track, record.record_index, annotation.id))
    if not underlay:
        item_group.attribs.update(
            {
                ANNOTATION_ID_ATTRIBUTE: annotation.id,
                ANNOTATION_SET_ID_ATTRIBUTE: track.set_id,
                "data-gbdraw-annotation-track-id": track.slot_id,
                "data-gbdraw-record-id": record.record_id,
                "data-gbdraw-record-index": str(record.record_index),
                "data-gbdraw-annotation-mark": annotation.mark,
                "data-gbdraw-annotation-label": annotation.label,
            }
        )
    return item_group


def _annotation_item(
    record: _RecordMarks, placement: PlacedRegionAnnotation, definitions: dict[str, BaseElement]
) -> Group:
    """One annotation's item group with its marks: each part of its mark in its lane, on a wrapped record in an
    id-less group of its row (``wrap_row_group``). The hatch patterns its marks use go to ``definitions``."""

    annotation = placement.annotation
    underlay = is_auto_feature_underlay(annotation)
    style = effective_annotation_style(annotation, record.params)
    lane = partial(
        _mark_lane,
        record.track,
        placement,
        record.placements,
        y_offset_px=record.y_offset_px,
        frame=record.frame,
        params=record.params,
    )
    lane_center, lane_height = lane(row=annotation.geometry_rows[0], lane_height=record.slot_lane_height)
    item_group = _item_group(record, annotation, underlay)
    mark = _AnnotationMark(annotation, style, ",".join(f"{value:g}" for value in style.stroke_dasharray) or None, underlay)
    parts = mark_parts(annotation, join_origin=record.track.join_origin)
    row_targets: dict[int, Group] = {}
    for part_index, part in enumerate(parts, start=1):
        part_target = item_group
        if record.frame.row_frames and annotation.display_parts is not None:
            row = record.frame.row_frames[part.row]
            part_target = row_targets.get(part.row) or wrap_row_group(part.row, row.shift_y)
            if part.row not in row_targets:
                row_targets[part.row] = part_target
                item_group.add(part_target)
            lane_center, lane_height = lane(
                row=part.row, lane_height=_lane_height(record.track, record.placements, row.height_px, record.params)
            )
        if annotation.mark in {"band", "highlight"}:
            _band_part(part_target, definitions, record, mark, part, (part_index, len(parts)), (lane_center, lane_height))
        else:
            _line_part(part_target, mark, part, record.scale, (lane_center, lane_height))
    return item_group


def _band_part(
    target: Group,
    definitions: dict[str, BaseElement],
    record: _RecordMarks,
    mark: _AnnotationMark,
    part: MarkPart,
    part_of: tuple[int, int],
    lane: tuple[float, float],
) -> None:
    """One part of a ``band`` or ``highlight`` mark in its ``lane`` (middle y and height, ``_mark_lane``): its
    rectangle, and, unless it draws both its ends, its border without the edges at its cuts. ``part_of`` is the
    part's number (from 1) and the count of the mark's parts, which name an automatic feature underlay's
    rectangles."""

    annotation, style, dash, underlay = mark
    x1, x2 = float(part.start) * record.scale, float(part.end) * record.scale
    lane_center, lane_height = lane
    cap_start, cap_end = part.capped_start, part.capped_end
    height_factor = _band_height_factor(annotation.mark)
    rect_x, rect_y, rect_width, rect_height = _band_rect(annotation.mark, lane_center, lane_height, x1, x2)
    fill = _band_paint(target, definitions, annotation, style, part, part.start, part.end,
                       record.record_length, record.scale, (rect_y, rect_height))
    rect = Rect(
        insert=(rect_x, rect_y),
        size=(rect_width, rect_height),
        fill=fill,
        fill_opacity=style.fill_opacity,
        stroke="none" if underlay else style.stroke,
        stroke_width=0 if underlay else style.stroke_width,
    )
    if dash:
        rect.attribs["stroke-dasharray"] = dash
    if underlay:
        part_index, part_count = part_of
        apply_feature_underlay_dom_attributes(
            rect,
            annotation,
            record_id=record.record_id,
            record_index=record.record_index,
            part_index=part_index,
            part_count=part_count,
            include_stable_id=True,
        )
    if not underlay and not (cap_start and cap_end):
        rect.attribs['stroke'] = 'none'
        top = lane_center - 0.5 * height_factor * lane_height
        bottom = lane_center + 0.5 * height_factor * lane_height
        outline = f"M {path_number(x1)},{path_number(top)} L {path_number(x2)},{path_number(top)} M {path_number(x1)},{path_number(bottom)} L {path_number(x2)},{path_number(bottom)}"
        for x, capped in ((x1, cap_start), (x2, cap_end)):
            if capped:
                outline += f" M {path_number(x)},{path_number(top)} L {path_number(x)},{path_number(bottom)}"
        border = Path(d=outline, fill="none", stroke=style.stroke, stroke_width=style.stroke_width, stroke_linecap="butt")
        if dash:
            border.attribs["stroke-dasharray"] = dash
        target.add(rect)
        target.add(border)
    else:
        target.add(rect)


def _line_part(
    target: Group, mark: _AnnotationMark, part: MarkPart, scale: float, lane: tuple[float, float]
) -> None:
    """One part of a ``line`` or ``bracket`` mark in its ``lane`` (middle y and height, ``_mark_lane``), at
    ``scale`` px per bp: its line, and a bracket's end caps (``line_cap``: a tick across its lane, or an arrow head
    at its end and a tick at its start) at the ends it draws."""

    annotation, style, dash, _underlay = mark
    x1, x2 = float(part.start) * scale, float(part.end) * scale
    lane_center, lane_height = lane
    cap_start, cap_end = part.capped_start, part.capped_end
    line = Line(
        start=(x1, lane_center),
        end=(x2, lane_center),
        fill="none",
        stroke=style.stroke,
        stroke_width=style.stroke_width,
        stroke_linecap="round" if cap_start and cap_end else "butt",
    )
    if dash:
        line.attribs["stroke-dasharray"] = dash
    target.add(line)
    if annotation.mark != "bracket" or style.line_cap == "none":
        return
    cap = cap_size(lane_height)
    if style.line_cap == "arrow":
        path = Path(
            d=f"M {path_number(x2 - cap)},{path_number(lane_center - cap)} L {path_number(x2)},{path_number(lane_center)} "
            f"L {path_number(x2 - cap)},{path_number(lane_center + cap)}",
            fill="none",
            stroke=style.stroke,
            stroke_width=style.stroke_width,
        )
        if cap_end:
            target.add(path)
        if cap_start:
            target.add(_cap_tick(x1, lane_center, cap, style))
    else:
        if cap_start:
            target.add(_cap_tick(x1, lane_center, cap, style))
        if cap_end:
            target.add(_cap_tick(x2, lane_center, cap, style))


def _cap_tick(x: float, lane_center: float, cap: float, style: RegionAnnotationStyle) -> Line:
    """A bracket's tick end cap at ``x``: ``cap`` on each side of its lane's middle."""

    return Line(start=(x, lane_center - cap), end=(x, lane_center + cap), stroke=style.stroke, stroke_width=style.stroke_width)


def linear_annotation_track_content(
    track: ResolvedAnnotationTrack,
    *,
    record_id: str,
    record_index: int,
    record_length: int,
    bar_length_px: float,
    y_offset_px: float,
    frame: AnnotationSlotFrame,
    font_family: str,
    params: AnnotationTrackParams,
    labels: Sequence[LinearAnnotationLabel] = (),
    group_id: str,
    slot_id: str,
) -> GroupContent:
    """Build an annotation track in record-local coordinates (render stage ``annotation_content``).

    On a wrapped record (``frame.row_frames``) each part of a mark goes into an id-less group of its row in its
    item. A region with a strand is drawn in its strand's lane of ``frame.strand_bands``, any other in the slot's
    band.

    ``labels`` are the track's placed labels (``linear_annotation_labels``,
    moved by the record's label placement), drawn with their annotations.
    The hatch patterns the marks use, in order of first use, and the clip path
    of a clipped track are the content's definitions.
    """

    group = Group(id=group_id)
    definitions: dict[str, BaseElement] = {}
    group.attribs["data-gbdraw-slot-id"] = slot_id
    group.attribs["data-gbdraw-slot-renderer"] = "annotations"
    placements, slot_lane_height = _record_lanes(
        track, record_index=record_index, height_px=frame.height_px, params=params
    )
    scale = float(bar_length_px) / max(1, int(record_length))
    labels_by_id = {label.annotation_id: label for label in labels}
    record = _RecordMarks(
        track, placements, record_id, record_index, record_length, scale, y_offset_px, frame, params, slot_lane_height
    )
    for placement in placements:
        item_group = _annotation_item(record, placement, definitions)
        label = labels_by_id.get(placement.annotation.id)
        # A backed label is drawn in front of the leader lines (linear_region_label_front_content).
        if label is not None and not label.backed:
            item_group.add(_label_text(label, font_family, float(y_offset_px)))
        group.add(item_group)
    clip_paths: list[BaseElement] = []
    if track.clipped:
        group.attribs["data-gbdraw-annotation-clipped"] = "true"
        clip_id = stable_svg_id("annotation_clip", "linear", group_id)
        clip_paths.append(frame.clip_path(clip_id, y_offset_px=y_offset_px, bar_length_px=bar_length_px, labels=labels))
        group.attribs["clip-path"] = f"url(#{clip_id})"
    return GroupContent.of(group, (*definitions.values(), *clip_paths))


def linear_region_label_front_content(
    track: ResolvedAnnotationTrack,
    *,
    record_index: int,
    font_family: str,
    labels: Sequence[LinearAnnotationLabel],
    group_id: str,
) -> GroupContent | None:
    """The track's backed labels in front of the record's leader lines (LP-D82 ``RGN-FRONT``), in
    the track's slot-local frame; ``None`` when it has none.

    Each label is drawn on its ``backing``, a white box with rounded corners at
    70 % opacity (``region_label_front``, as in Circular).
    """

    group = region_label_front(
        group_id,
        [
            BackedRegionLabel(
                _annotation_dom_id(track, record_index, label.annotation_id),
                backing_rect(label.backing, label.font_size),
                _label_text(label, font_family),
            )
            for label in labels
            if label.backed
        ],
    )
    return None if group is None else GroupContent.of(group)


__all__ = [
    "AnnotationRowFrame",
    "AnnotationSlotFrame",
    "LinearAnnotationLabel",
    "linear_annotation_label_extent",
    "linear_annotation_mark_past_lane",
    "linear_annotation_mark_reach",
    "linear_annotation_label_room",
    "linear_annotation_labels",
    "linear_annotation_track_content",
    "linear_region_label_front_content",
]
