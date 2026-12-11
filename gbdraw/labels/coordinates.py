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


def _size(part: FeatureDisplayPart) -> int:
    return part.fragment.display_end - part.fragment.display_start


def _longest_run(group: list[FeatureDisplayPart], length: int) -> list[FeatureDisplayPart]:
    """The stretch of ``group`` a label stands on: its longest run, the first of equal ones in traversal order.

    ``group`` is in the feature's traversal order. A fragment continues the run before it where it starts at the
    point that run ended, read in the feature's direction, also over the origin of a ``length`` circle. The
    fragments of a record on a circle it shares with other records meet only inside the record's arc, so a group
    that the record's display cut splits is two runs, and its label stands on the longer one, away from the cut.
    """
    forward = group[0].fragment.orientation == 1
    runs: list[list[FeatureDisplayPart]] = []
    for part in group:
        last = runs[-1][-1].fragment if runs else None
        if last is not None and (
            (part.fragment.display_start - last.display_end if forward
             else last.display_start - part.fragment.display_end) % length == 0
        ):
            runs[-1].append(part)
        else:
            runs.append([part])
    return max(runs, key=lambda run: sum(_size(part) for part in run))


def _run_bounds(run: list[FeatureDisplayPart], length: int) -> tuple[int, int]:
    """Where ``run`` starts and ends on the circle: a run over the origin of a ``length`` circle ends before it
    starts, and a run round the whole circle ends ``length`` after it starts (``end_over_origin``)."""
    ordered = run if run[0].fragment.orientation == 1 else run[::-1]
    start, end = ordered[0].fragment.display_start, ordered[-1].fragment.display_end
    return (start, start + length) if end % length == start % length else (start, end)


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
        -sum(_size(p) for p in items),
        (0, 0) if circular else min((p.fragment.row, p.fragment.display_start) for p in items),
        items[0].fragment.part_index,
    ))
    run = _longest_run(group, length)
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
    start, end = _run_bounds(run, length)
    return DisplayLabelSegment(
        start, end,
        middle, span, group[0].strand,
        (anchor.source_start, anchor.source_end), anchor.part_index, source_middle, anchor_part, anchor.row,
    )
