#!/usr/bin/env python
# coding: utf-8

"""External (non-embedded) label layer for circular diagrams."""

from __future__ import annotations

from typing import TYPE_CHECKING, Literal, Sequence

from gbdraw.svg.elements import Group, Line

from ....canvas import CircularCanvasGeometry
from ....labels.circular_leaders import leader_polyline
from ....labels.circular_types import CircularLabel
from ....labels.label_ink import FeatureLabelInk, circular_label_ink
from ....labels.label_style import label_leader_width_px
from ....svg.ids import stable_svg_id
from ...drawers.circular.labels import LabelDrawer
from ...drawers.label_backing import feature_label_box, label_halo
from ...label_binding import bind_label_part

if TYPE_CHECKING:
    from ....config.models import CircularRenderProfile

Point = tuple[float, float]


class LabelsGroup:
    """Draws the leader lines (``label_leaders``) or the text (``label_text``) of the non-embedded labels.

    The text layer is in front of every leader: per ``FeatureLabelStyle``, the
    boxes, the halos and the underlines go in it before all of its letters,
    never between a text and the leaders of ``label_leaders``.
    """

    def __init__(
        self,
        record_length: int,
        geometry: CircularCanvasGeometry,
        profile: CircularRenderProfile,
        *,
        precalculated_labels: Sequence[CircularLabel] | None = None,
        phase: Literal["leaders", "text"],
    ) -> None:
        self.record_length = int(record_length)
        self.geometry = geometry
        # The labels read the profile alone of the record render context (its layout does not reach them).
        self.profile = profile
        self.precalculated_labels: Sequence[CircularLabel] | None = precalculated_labels
        self.phase = phase
        self.show_labels = profile.labels_enabled
        self.labels_group: Group = self.setup_labels_group()

    def _part(self, start: Point, end: Point, label: CircularLabel) -> Line:
        """One straight part of a leader or of its underline: one style for both (LP-D95)."""

        part = Line(
            start=start,
            end=end,
            stroke=self.profile.config.labels.stroke_color.label_stroke_color,
            stroke_width=label_leader_width_px(label),
            stroke_linecap="round",
        )
        bind_label_part(part, label["feature_id"])
        return part

    def setup_labels_group(self) -> Group:
        group = Group(id="label_leaders" if self.phase == "leaders" else "label_text")
        if not self.show_labels:
            return group

        # The record assembly places every drawn label (and checks their fit) once.
        labels = [label for label in self.precalculated_labels or [] if not label.get("is_embedded")]
        style = self.profile.label_style
        drawn: list[tuple[CircularLabel, FeatureLabelInk | None, tuple[Point, ...], tuple[Point, Point, Point] | None]] = []
        for label in labels:
            ink = circular_label_ink(label, self.record_length, style) if style.draws_from_ink else None
            line = ink.underline if ink is not None else None
            # The route the placement checked (``leader_polyline``); the leader ends on its underline, which continues
            # it (LP-D88), or stops above the letters.
            leader = leader_polyline(label)
            drawn.append((label, ink, (*leader[:-1], line[0]) if line is not None else leader, line))

        if self.phase == "leaders":
            for label, _ink, leader, _line in drawn:
                # Drawn from the elbow: to the label, then back along the route toward the feature, so the last part
                # of a label ends on its feature; the Web label editor reads its feature end there (OV-4290).
                route, contact = leader[:-1], leader[-1]
                group.add(self._part(route[-1], contact, label))
                for start, end in zip(route[::-1], route[-2::-1]):
                    group.add(self._part(start, end, label))
            return group

        for label, ink, _leader, _line in drawn:
            if ink is not None and ink.draws_box(style):
                group.add(feature_label_box(ink, label["feature_id"]))
        drawer = LabelDrawer(profile=self.profile)
        feature_anchor_radius = float(self.geometry.radius)
        letters = Group()
        for label, _ink, _leader, _line in drawn:
            drawer.draw(label, letters, self.record_length, feature_anchor_radius, self.geometry.track_ratio)
        if style.protection == "halo":
            for (label, _ink, _leader, _line), text in zip(drawn, letters.elements):
                group.add(label_halo(text, stable_svg_id("label_text", label["stable_id"], label["input_order"])))
        for label, _ink, _leader, line in drawn:
            if line is not None and line[1] != line[2]:
                group.add(self._part(line[1], line[2], label))
        group.elements.extend(letters.elements)
        return group

    def get_group(self) -> Group:
        return self.labels_group


__all__ = ["LabelsGroup"]
