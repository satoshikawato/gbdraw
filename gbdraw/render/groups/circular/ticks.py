#!/usr/bin/env python
# coding: utf-8

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from typing import ParamSpec

import numpy as np
from Bio.SeqRecord import SeqRecord
from gbdraw.svg.elements import Group, Path, Text

from ....canvas import CircularCanvasGeometry
from ....config.models import CircularRenderProfile
from ....labels.label_style import scale_label_stride
from ....layout.circular import RadialBand
from ....core.text import dominant_baseline_shift_em, get_font_vertical_metrics, text_ink, text_runs_glyph_outlines
from ....layout.circular_ink import (
    CircularInk,
    CircularInkPolygon,
    CircularInkRing,
    CircularTextInk,
    stroke_meets_ink,
    stroke_radial_reach,
)
from ....render.drawers.circular.annotations import LeaderSegment
from ....render.drawers.label_backing import BACKING_PADDING_EM, SectorBacking, sector_backing
from ....render.group_content import GroupContent, ScaleMarksThinned
from ....svg.circular_arcs import position_angle_rad, position_turn_rad
from ....svg.ids import track_slot_svg_id
from ....svg.circular_ticks import (
    CircularTickLabelGeometry,
    circular_tick_labels,
    CircularMarkRing,
    circular_scale_marks,
    circular_tick_marks,
    generate_circular_tick_paths,
    generate_circular_tick_labels,
)
from ....svg.circular_tracks import within_record_arc


from gbdraw.layout.record_coordinates import CirclePlace, RecordDisplayTransform
from gbdraw.layout.record_transform import circular_display_length


P = ParamSpec("P")


def _closest_label_gap_px(
    labels: Sequence[tuple[str, float, CircularTickLabelGeometry]], total_len: int
) -> float | None:
    """The smallest gap between neighbouring tick labels, round the circle: along the circle at the smaller of
    their path radii, between the ends of their text (each centred on its tick); None for fewer than two."""

    if len(labels) < 2:
        return None
    arcs = sorted(
        (float(tick) / total_len - half_turn, float(tick) / total_len + half_turn, radius)
        for _text, tick, geometry in labels
        for radius in [max(1.0, geometry.path_radius_px)]
        for half_turn in [0.5 * geometry.bbox_width_px / radius / (2.0 * math.pi)]
    )
    following = [*arcs[1:], (arcs[0][0] + 1.0, arcs[0][1] + 1.0, arcs[0][2])]
    return min(
        position_turn_rad(right[0] - left[1], 1.0) * min(left[2], right[2]) for left, right in zip(arcs, following)
    )


@dataclass(frozen=True)
class TickNumber:
    """One scale number: its letters along its circle, and the backing it is drawn on when a feature label's leader
    runs behind it or within the backing's padding of it (OV-3301)."""

    letters: CircularInkRing
    backing: SectorBacking


@dataclass(frozen=True)
class TickSlotLayout:
    """A tick slot's ticks and numbers before any backing (render stage ``ticks_layout``): ``content`` holds the
    ``mark_count`` tick marks, then the numbers; ``pad_px`` is how near a leader's stroke may come to a number's
    letters before the number is backed."""

    content: GroupContent
    mark_count: int
    numbers: tuple[TickNumber, ...]
    pad_px: float


# How far past a band a leader's radial reach still counts (px): far above rounding, far below a drawn width.
_REACH_SLACK_PX = 1e-6


def backed_tick_numbers(layout: TickSlotLayout, feature_leaders: Sequence[LeaderSegment]) -> tuple[int, ...]:
    """The numbers (their places in ``layout.numbers``) a feature label's leader runs behind or within
    ``layout.pad_px`` of (render stage ``ticks_backed_numbers``).

    A leader whose radii (``stroke_radial_reach``) miss a number's band cannot meet its letters, so only the
    leaders that reach the band are tested; the slack keeps a pair the test could count on rounding.
    """

    leaders = [
        (leader, leader.half_width + layout.pad_px, *stroke_radial_reach(
            leader.start, leader.end, leader.half_width + layout.pad_px
        ))
        for leader in feature_leaders
    ]
    return tuple(
        index
        for index, number in enumerate(layout.numbers)
        if any(
            nearest - _REACH_SLACK_PX <= number.letters.band.outer_px
            and farthest + _REACH_SLACK_PX >= number.letters.band.inner_px
            and stroke_meets_ink(leader.start, leader.end, half_width, number.letters)
            for leader, half_width, nearest, farthest in leaders
        )
    )


def backed_tick_content(layout: TickSlotLayout, backed: tuple[int, ...]) -> GroupContent:
    """The tick slot's content (render stage ``ticks_content``): the tick marks, the backings of the ``backed``
    numbers, then the numbers, so a leader drawn before the slot passes behind a backed number."""

    if not backed:
        return layout.content
    children = layout.content.children
    backings = tuple(layout.numbers[index].backing.element() for index in backed)
    return replace(
        layout.content, children=(*children[: layout.mark_count], *backings, *children[layout.mark_count :])
    )


def build_tick_slot_layout(
    group_class: Callable[P, "TickGroup"], /, *args: P.args, **kwargs: P.kwargs
) -> TickSlotLayout:
    """A render-stage function (``ticks_layout``): build a tick slot's group with ``group_class`` (``TickGroup``)
    and keep its layout, as ``build_group_content`` keeps a group's content."""

    return group_class(*args, **kwargs).layout()


class TickGroup:
    """
    Represents a group for tick marks and labels on a circular genomic plot.
    """

    def __init__(
        self,
        gb_record: SeqRecord,
        geometry: CircularCanvasGeometry,
        *,
        profile: CircularRenderProfile,
        radius: float | None = None,
        label_side: str = "legacy",
        tick_side: str = "legacy",
        tick_length_px: float | None = None,
        track_preset: str | None = None,
        slot_id: str,
        record_transform: RecordDisplayTransform | None = None,
    ) -> None:
        self.record_transform = record_transform
        self.gb_record: SeqRecord = gb_record
        self.geometry = geometry
        self.radius: float = float(radius) if radius is not None else geometry.radius
        self.tick_group = Group(id=track_slot_svg_id(slot_id, renderer="ticks"))
        self.tick_group.attribs["data-gbdraw-slot-id"] = slot_id
        self.tick_group.attribs["data-gbdraw-slot-renderer"] = "ticks"
        self.total_len: int = circular_display_length(gb_record, record_transform)
        place = None if record_transform is None else record_transform.circle
        # The positions ticks run over: the record's own bases (on a shared circle, numbered from its start, at the
        # interval and in the unit of the circle's longest record, with no tick at the record's start).
        self.tick_extent: int = len(self.gb_record.seq)
        self.scale_length: int = self.total_len if place is None else place.scale_length
        self.first_tick: int = 0
        cfg = profile.config
        ticks_config = cfg.objects.ticks
        self.tick_width = ticks_config.tick_width
        self.stroke = ticks_config.tick_labels.stroke
        self.fill = ticks_config.tick_labels.fill
        self.font_size = ticks_config.tick_labels.font_size
        self.font_weight = ticks_config.tick_labels.font_weight
        self.manual_interval = cfg.objects.scale.interval
        self.font_family = cfg.objects.text.font_family
        self.track_type = str(track_preset or cfg.canvas.circular.track_type)
        self.length_threshold = int(cfg.labels.length_threshold.circular)
        self.separate_strands = profile.strandedness
        self.label_side = str(label_side or "legacy").strip().lower()
        self.tick_side = str(tick_side or "legacy").strip().lower()
        self.tick_length_px = tick_length_px
        self.set_tick_size()
        self.set_labelled_ticks()
        self.add_elements_to_group()

    def set_tick_size(self) -> None:
        """The interval the large marks are drawn at and the bases they run over (``circular_scale_marks``)."""

        ring = CircularMarkRing(
            self.radius,
            self.total_len,
            self.track_type,
            self.separate_strands,
            self.tick_side,
            self.tick_length_px,
            float(self.tick_width),
            float(self.geometry.radius),
            self.length_threshold,
        )
        scale_marks = circular_scale_marks(
            ring,
            self.manual_interval,
            scale_length=self.scale_length,
            extent=self.tick_extent,
            closes=self.scale_length == self.total_len,
        )
        self.tick_large: int = scale_marks.interval
        self.tick_extent = scale_marks.end
        self.scale_marks_thinned = ScaleMarksThinned.of(self.manual_interval, self.tick_large, self.scale_length)
        if self.scale_length != self.total_len:
            self.first_tick = self.tick_large

    def _tick_labels(self, ticks: list[int]) -> list[tuple[str, float, CircularTickLabelGeometry]]:
        return circular_tick_labels(
            self.radius,
            self.total_len,
            "large",
            ticks,
            self.font_size,
            self.font_family,
            self.track_type,
            self.separate_strands,
            label_side=self.label_side,
            tick_side=self.tick_side,
            tick_length_px=self.tick_length_px,
            tick_width=float(self.tick_width),
            length_reference_radius_px=float(self.geometry.radius),
            record_transform=self.record_transform,
            tick_interval=self.tick_large,
            length_threshold=self.length_threshold,
        )

    def set_labelled_ticks(self) -> None:
        """Which large ticks carry a label (OV-3020): every ``label_stride``-th (``scale_label_stride``), with their
        gaps measured along the circle. Every tick keeps its mark at the interval, Auto or typed."""

        ticks = [tick for tick in range(0, self.tick_extent, self.tick_large) if tick != 0]
        # On a circle several records share, every record labels the same ticks of its own numbering: the
        # stride the circle's longest record would take at the circle's scale, so neighbours' labels keep apart.
        probe = (
            self._tick_labels(ticks)
            if self.scale_length == self.total_len
            else circular_tick_labels(
                self.radius, self.total_len, "large",
                [tick for tick in range(self.tick_large, self.scale_length, self.tick_large)],
                self.font_size, self.font_family, self.track_type, self.separate_strands,
                label_side=self.label_side, tick_side=self.tick_side, tick_length_px=self.tick_length_px,
                tick_width=float(self.tick_width), length_reference_radius_px=float(self.geometry.radius),
                # The circle's longest record, from the circle's start: its labels' text and spacing.
                record_transform=RecordDisplayTransform(self.scale_length, 1, 1, None, False).with_circle(
                    CirclePlace(0, self.total_len, self.scale_length), self.scale_length
                ),
                tick_interval=self.tick_large, length_threshold=self.length_threshold,
            )
        )
        self.label_stride: int = scale_label_stride(
            lambda stride: _closest_label_gap_px(probe[stride - 1 :: stride], self.total_len), self.font_size
        )
        self.labelled_ticks: list[int] = self._labels_within_record(ticks[self.label_stride - 1 :: self.label_stride])

    def _labels_within_record(self, ticks: list[int]) -> list[int]:
        """The ticks whose label lies within its record's arc on a circle several records share (OV-3113): a label
        that would run past the record's start or end, over the gap and onto its neighbour, is left out; its tick
        keeps its mark. A record alone keeps every label."""

        transform = self.record_transform
        labels = [] if transform is None or transform.circle is None else self._tick_labels(ticks)
        if not labels:  # A record alone, or no labels drawn at all.
            return ticks
        kept = []
        for (_, position, label), tick in zip(labels, ticks, strict=True):
            if within_record_arc(*self._label_turns(position, label), transform):
                kept.append(tick)
        return kept

    def _large_ticks(self) -> list[int]:
        """The positions of the large tick marks: every interval over the record's own bases (on a shared circle,
        from one interval past the record's start)."""

        return list(range(self.first_tick, self.tick_extent, self.tick_large))

    def _label_turns(self, tick: float, label: CircularTickLabelGeometry) -> tuple[float, float]:
        """The turns of the circle from the top that a label's letters span, centred on its tick (its display
        place) at its path radius; not wrapped past 1."""

        half_turn = 0.5 * label.bbox_width_px / max(1.0, label.path_radius_px) / (2.0 * math.pi)
        turn = float(tick) / self.total_len
        return turn - half_turn, turn + half_turn

    def add_elements_to_group(self) -> Group:
        size: str = "large"
        tick_paths_large: list[Path] = generate_circular_tick_paths(
            self.radius,
            self.total_len,
            size,
            self._large_ticks(),
            self.tick_width,
            self.track_type,
            self.separate_strands,
            tick_side=self.tick_side,
            tick_length_px=self.tick_length_px,
            length_reference_radius_px=float(self.geometry.radius),
            record_transform=self.record_transform,
            length_threshold=self.length_threshold,
        )
        tick_label_paths_large: list[Text] = generate_circular_tick_labels(
            self.radius,
            self.total_len,
            size,
            self.labelled_ticks,
            self.stroke,
            self.fill,
            self.font_size,
            self.font_weight,
            self.font_family,
            self.track_type,
            self.separate_strands,
            label_side=self.label_side,
            tick_side=self.tick_side,
            tick_length_px=self.tick_length_px,
            tick_width=float(self.tick_width),
            length_reference_radius_px=float(self.geometry.radius),
            group_identifier=str(self.tick_group.attribs["id"]),
            record_identifier=str(self.gb_record.id),
            record_transform=self.record_transform,
            tick_interval=self.tick_large,
            length_threshold=self.length_threshold,
        )
        for tick_path_large in tick_paths_large:
            self.tick_group.add(tick_path_large)
        # The numbers' backings go between the marks and the numbers (``backed_tick_content``).
        self.mark_count: int = len(tick_paths_large)
        for tick_label_path_large in tick_label_paths_large:
            self.tick_group.add(tick_label_path_large)
        return self.tick_group

    def _tick_marks(self) -> list[tuple[tuple[float, float], tuple[float, float]]]:
        return circular_tick_marks(
            self.radius,
            self.total_len,
            "large",
            self._large_ticks(),
            self.track_type,
            self.separate_strands,
            tick_side=self.tick_side,
            tick_length_px=self.tick_length_px,
            length_reference_radius_px=float(self.geometry.radius),
            record_transform=self.record_transform,
            length_threshold=self.length_threshold,
        )

    def _label_rings(self) -> list[CircularInkRing]:
        """Each label's letters along its circle: centred on its tick at its path radius, as the turns of the circle
        from the top (a ring across the top runs from its start past 1 to its end)."""

        return [self._label_ring(tick, label) for _, tick, label in self._tick_labels(self.labelled_ticks)]

    def _label_ring(self, tick: float, label: CircularTickLabelGeometry) -> CircularInkRing:
        start, end = self._label_turns(tick, label)
        return CircularInkRing(RadialBand(label.radial_inner_px, label.radial_outer_px), start % 1.0, end % 1.0)

    def _numbers(self) -> tuple[TickNumber, ...]:
        """Each number's letters and its backing (OV-3301): as a region label's (``sector_backing``,
        CIR-RGN-FRONT), stopped before the tick marks and their stroke on the side they lie."""

        rings = self._label_rings()
        if not rings:
            return ()
        radii = [math.hypot(*point) for mark in self._tick_marks() for point in mark]
        half = 0.5 * float(self.tick_width)
        numbers: list[TickNumber] = []
        for ring in rings:
            outside = not radii or ring.band.inner_px >= max(radii)
            edge = (max(radii) + half if radii else 0.0) if outside else min(radii) - half
            low = position_angle_rad(ring.start_turn, 1.0)
            high = low + position_turn_rad((ring.end_turn - ring.start_turn) % 1.0, 1.0)
            backing = sector_backing(ring.band.inner_px, ring.band.outer_px, low, high, float(self.font_size), edge=edge)
            numbers.append(TickNumber(ring, backing))
        return tuple(numbers)

    def layout(self) -> TickSlotLayout:
        """The group's content, its numbers and their backings, before any number is backed."""

        return TickSlotLayout(
            GroupContent.of(self.tick_group, scale_marks_thinned=self.scale_marks_thinned),
            self.mark_count,
            self._numbers(),
            BACKING_PADDING_EM * float(self.font_size),
        )

    def ink(self) -> tuple[CircularInk, ...]:
        """What the group paints: each large tick mark (butt-capped, ``tick_width`` wide) and each label's letters
        along its circle."""

        half = 0.5 * float(self.tick_width)
        inks: list[CircularInk] = (
            [CircularInkPolygon.segment(start, end, half) for start, end in self._tick_marks()] if half > 0 else []
        )
        inks.extend(self._label_rings())
        return tuple(inks)

    def label_ink(self) -> tuple[CircularTextInk, ...]:
        """Each label as it is placed (``_label_rings``) and the ink of each of its glyphs (``_glyph_rings``)."""

        return tuple(
            CircularTextInk(self._label_ring(tick, label), self._glyph_rings(text, tick, label))
            for text, tick, label in self._tick_labels(self.labelled_ticks)
        )

    def _glyph_rings(self, text: str, tick: float, label: CircularTickLabelGeometry) -> tuple[CircularInkRing, ...]:
        """The ink box of each glyph of a label as its text path sets it (``text_along_circle``): centred on its tick
        along the path circle, read clockwise or, on a reversed path, anticlockwise with the tops toward the centre,
        moved off the path by its dominant baseline, each glyph upright at the middle of its advance. Its nearest and
        farthest radius over its corners (or straight across its middle ray), over the turns its corners take."""

        font_weight = "normal"  # As generate_circular_tick_labels draws it.
        outlines = text_runs_glyph_outlines(((text, None),), self.font_family, float(self.font_size), font_weight)
        advance = text_ink(text, self.font_family, font_weight)
        metrics = get_font_vertical_metrics(self.font_family, font_weight)
        shift_em = None if metrics is None else dominant_baseline_shift_em(label.dominant_baseline, metrics)
        if not outlines.glyph_count or advance is None or shift_em is None:
            return ()
        size, radius = float(self.font_size), max(1.0, float(label.path_radius_px))
        tops = -1.0 if label.reverse_path else 1.0
        # The baseline lies the dominant baseline's shift down from the path: inward when the tops face out.
        baseline = radius - tops * shift_em * size
        starts = list(outlines.glyph_starts[:-1])
        x, y = outlines.points[:, 0], outlines.points[:, 1]
        left, right = np.minimum.reduceat(x, starts), np.maximum.reduceat(x, starts)
        low, high = np.minimum.reduceat(y, starts), np.maximum.reduceat(y, starts)
        middles = outlines.middles[starts] - 0.5 * advance.advance * size
        centre = float(tick) / self.total_len
        rings: list[CircularInkRing] = []
        for middle, x0, x1, y0, y1 in zip(middles, left, right, low, high):
            out = sorted((baseline + tops * float(y0), baseline + tops * float(y1)))
            corners = [(cx, cu) for cx in (float(x0), float(x1)) for cu in out]
            radii = [math.hypot(cx, cu) for cx, cu in corners]
            nearest = out[0] if x0 <= 0.0 <= x1 else min(radii)
            turns = [middle / radius + math.atan2(cx, cu) for cx, cu in corners]
            # Turns along the reading direction, from the tick: clockwise, or anticlockwise on a reversed path.
            first, last = (-max(turns), -min(turns)) if label.reverse_path else (min(turns), max(turns))
            rings.append(
                CircularInkRing(
                    RadialBand(nearest, max(radii)),
                    (centre + first / (2.0 * math.pi)) % 1.0,
                    (centre + last / (2.0 * math.pi)) % 1.0,
                )
            )
        return tuple(rings)

    def get_group(self) -> Group:
        return self.tick_group


__all__ = [
    "TickGroup",
    "TickNumber",
    "TickSlotLayout",
    "backed_tick_content",
    "backed_tick_numbers",
    "build_tick_slot_layout",
]
