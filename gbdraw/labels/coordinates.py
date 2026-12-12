"""Label anchors selected from the feature owner's projected coverage."""
from __future__ import annotations

from dataclasses import dataclass

from collections.abc import Set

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


def _longest_run(group: list[FeatureDisplayPart], contacts: Set[int], length: int | None) -> list[FeatureDisplayPart]:
    """The stretch of ``group`` a label stands on: its longest run as the drawer draws it (``runs``; on a circle of
    ``length``, else on a Linear axis), the first of equal ones in traversal order. The fragments of a record on a
    circle it shares with other records meet only inside the record's arc, so a group that the record's display cut
    splits is two runs, and its label stands on the longer one, away from the cut.
    """
    return max(runs(group, display_run_piece, contacts, length), key=lambda run: sum(_size(part) for part in run))


def _circular_groups(
    blocks: list[FeatureDisplayPart], contacts: Set[int], length: int
) -> list[list[FeatureDisplayPart]]:
    """``blocks`` in the groups a Circular label is placed by: the runs the drawer draws (``runs``, on a circle of
    ``length``: the parts that touch in the feature's own order, ``part_contacts``, where the drawing puts them next
    to each other), and the runs of one location part that a cut of the drawing splits (the record's display cut on
    a circle it shares with other records) in one group. Parts that touch at that cut are drawn apart and are two
    groups (OV-4050 review r1)."""
    groups: list[list[FeatureDisplayPart]] = []
    for run in runs(blocks, display_run_piece, contacts, length):
        if groups and display_run_piece(groups[-1][-1]).part == display_run_piece(run[0]).part:
            groups[-1].extend(run)
        else:
            groups.append(run)
    return groups


def display_label_segment(
    feature: FeatureObject, length: int, *, circular: bool = False,
    record_transform: RecordDisplayTransform | None = None,
) -> DisplayLabelSegment | None:
    """Choose one anchor, retaining biological parts for circular placement.

    Linear placement uses the longest drawn block (a run of touching parts on one row, ``runs``), breaking ties
    by the earlier row, display start and original part order. Circular placement retains the
    source part across its artificial cut and the parts drawn as one block (``_circular_groups``).
    No source or local feature coordinates are rewritten here.
    """
    blocks = [part for part in feature.display_parts or () if part.kind == "block"]
    if not blocks:
        return None
    contacts = feature.part_contacts
    circle = length if circular else None
    groups = _circular_groups(blocks, contacts, length) if circular else runs(blocks, display_run_piece, contacts, None)

    group = min(groups, key=lambda items: (
        -sum(_size(p) for p in items),
        (0, 0) if circular else min((p.fragment.row, p.fragment.display_start) for p in items),
        items[0].fragment.part_index,
    ))
    run = _longest_run(group, contacts, circle)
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
        middle, span, group[0].strand,
        (anchor.source_start, anchor.source_end), anchor.part_index, source_middle, anchor_part,
        run_location(pieces, circle), anchor.row,
    )
