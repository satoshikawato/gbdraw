"""Label anchors selected from the feature owner's projected coverage."""
from __future__ import annotations

from dataclasses import dataclass

from ..features.objects import (
    FeatureDisplayPart, FeatureLocationPart, FeatureObject, display_run_piece, run_location, run_span, runs,
)
from ..layout.record_coordinates import RecordDisplayTransform


@dataclass(frozen=True)
class DisplayLabelSegment:
    start: float
    end: float
    middle: float
    span: float
    strand: str
    source_span: tuple[int, int]
    part_index: int
    source_middle: float | None
    anchor_part: FeatureDisplayPart
    # The drawn block the label stands on: its run (``runs``) as the one piece the drawer draws.
    block: FeatureLocationPart
    row: int = 0


def _size(part: FeatureDisplayPart) -> int:
    return part.fragment.display_end - part.fragment.display_start


def display_label_segment(
    feature: FeatureObject, length: int, *, circular: bool = False,
    record_transform: RecordDisplayTransform | None = None,
) -> DisplayLabelSegment | None:
    """The drawn block a feature's label stands on and the anchor at its middle.

    The label stands on the longest drawn block: a run (``runs``) of the parts that touch in the feature's own
    order where the drawing puts them next to each other, on a circle of ``length`` in Circular, on one row of a
    Linear axis. Linear placement breaks ties by the earlier row and display start, then both by the original part
    order and the traversal order. A cut of the drawing (a Linear row break or display cut, the two ends of a
    record's arc on a circle it shares with other records) ends a block, whether it cuts one part or falls where
    two parts touch (OV-4141). No source or local feature coordinates are rewritten here.
    """
    blocks = [part for part in feature.display_parts or () if part.kind == "block"]
    if not blocks:
        return None
    contacts = feature.part_contacts
    circle = length if circular else None
    run = min(runs(blocks, display_run_piece, contacts, circle), key=lambda items: (
        -sum(_size(p) for p in items),
        (0, 0) if circular else min((p.fragment.row, p.fragment.display_start) for p in items),
        items[0].fragment.part_index,
    ))
    span = sum(_size(part) for part in run)
    remaining = span / 2.0
    anchor_part = run[-1]
    for anchor_part in run:
        if remaining <= _size(anchor_part):
            break
        remaining -= _size(anchor_part)
    anchor = anchor_part.fragment
    middle = (anchor.display_start + remaining if anchor.orientation == 1
              else anchor.display_end - remaining)
    source_middle = None
    if record_transform is not None:
        distance = middle - anchor.display_start
        source_middle = (anchor.source_start + distance if record_transform.source_step == 1
                         else anchor.source_end - distance)
        if circular and middle == length:
            middle = record_transform.source_boundary_to_display_offset(int(source_middle))
    pieces = [display_run_piece(part) for part in run]
    start, end = run_span(pieces, length)
    return DisplayLabelSegment(
        start, end,
        middle, span, run[0].strand,
        (anchor.source_start, anchor.source_end), anchor.part_index, source_middle, anchor_part,
        run_location(pieces, circle), anchor.row,
    )
