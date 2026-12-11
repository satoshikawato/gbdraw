"""Label anchors selected from the feature owner's projected coverage."""
from __future__ import annotations

from dataclasses import dataclass

from ..features.objects import FeatureDisplayPart, FeatureObject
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
    row: int = 0


def display_label_segment(
    feature: FeatureObject, length: int, *, circular: bool = False,
    record_transform: RecordDisplayTransform | None = None,
) -> DisplayLabelSegment | None:
    """Choose one anchor, retaining biological parts for circular placement.

    Linear placement uses the longest continuous fragment, breaking ties by
    the earlier row, display start and original part order. Circular placement retains the
    source part across its artificial cut and the feature's join over the origin.
    No source or local feature coordinates are rewritten here.
    """
    blocks = [part for part in feature.display_parts or () if part.kind == "block"]
    if not blocks:
        return None
    groups = [[part] for part in blocks]
    if circular:
        by_part: dict[int, list[FeatureDisplayPart]] = {}
        for part in blocks:
            by_part.setdefault(part.fragment.part_index, []).append(part)
        # A feature whose two parts are drawn as one block (``FeatureObject.joins_over_origin``) is one anchor group.
        groups = [blocks] if feature.joins_over_origin else list(by_part.values())

    group = min(groups, key=lambda items: (
        -sum(p.fragment.display_end - p.fragment.display_start for p in items),
        (0, 0) if circular else min((p.fragment.row, p.fragment.display_start) for p in items),
        items[0].fragment.part_index,
    ))
    span = sum(p.fragment.display_end - p.fragment.display_start for p in group)
    remaining = span / 2.0
    anchor_part = group[-1]
    for anchor_part in group:
        size = anchor_part.fragment.display_end - anchor_part.fragment.display_start
        if remaining <= size:
            break
        remaining -= size
    anchor = anchor_part.fragment
    middle = (anchor.display_start + remaining if anchor.orientation == 1
              else anchor.display_end - remaining)
    local_forward = anchor.orientation == 1
    ordered = group if local_forward else list(reversed(group))
    source_middle = None
    if record_transform is not None:
        distance = middle - anchor.display_start
        source_middle = (anchor.source_start + distance if record_transform.source_step == 1
                         else anchor.source_end - distance)
        if circular and middle == length:
            middle = record_transform.source_boundary_to_display_offset(int(source_middle))
    start, end = ordered[0].fragment.display_start, ordered[-1].fragment.display_end
    if circular and (end - start) % length == 0:
        # A group that ends where it starts runs round the whole arc of its record: it ends its own length after it
        # starts, as the drawer and the whole view's label candidate read a block round the whole circle
        # (``end_over_origin``). On a circle the record shares with others its arc is shorter than the circle.
        end = start + span
    return DisplayLabelSegment(
        start, end,
        middle, span, group[0].strand,
        (anchor.source_start, anchor.source_end), anchor.part_index, source_middle, anchor_part, anchor.row,
    )
