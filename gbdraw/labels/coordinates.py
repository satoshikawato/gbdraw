"""Label anchors selected from the feature owner's projected coverage."""
from __future__ import annotations

from dataclasses import dataclass

from ..features.objects import FeatureDisplayPart, FeatureObject
from ..layout.record_coordinates import DisplayFragment, RecordDisplayTransform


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


def _run_holding(
    anchor: DisplayFragment, fragments: list[DisplayFragment], first_start: int, length: int,
) -> tuple[int, int]:
    """The stretch of the circle a label at ``anchor`` may stand on: the fragments of its group that meet there.

    A group's fragments meet where one ends at the next one's start, also over the origin of a ``length`` circle.
    A run over that origin ends before it starts; a run round the whole circle starts at the group's first base,
    ``first_start``, and ends ``length`` after it (``end_over_origin``). The fragments of a record on a circle it
    shares with other records meet only inside the record's arc, so its run never leaves the arc.
    """
    runs: list[list[int]] = []
    for fragment in sorted(fragments, key=lambda item: item.display_start):
        if runs and fragment.display_start <= runs[-1][1]:
            runs[-1][1] = max(runs[-1][1], fragment.display_end)
        else:
            runs.append([fragment.display_start, fragment.display_end])
    if runs[-1][1] % length == runs[0][0] % length:
        if len(runs) == 1:
            return first_start, first_start + length
        runs[0][0] = runs.pop()[0]
    return next(
        (run_start, run_end) for run_start, run_end in runs
        if (anchor.display_start - run_start) % length < (run_end - run_start) % length
    )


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
    start, end = _run_holding(anchor, [part.fragment for part in group], ordered[0].fragment.display_start, length)
    return DisplayLabelSegment(
        start, end,
        middle, span, group[0].strand,
        (anchor.source_start, anchor.source_end), anchor.part_index, source_middle, anchor_part, anchor.row,
    )
