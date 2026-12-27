"""The ribbons between the records of one circle: which spans they join, in which order, and their colors."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from Bio.SeqRecord import SeqRecord

from ...analysis.ribbon_rows import check_ribbon_records, rows_longest_first
from ...layout.linear_multi_record import record_key_at
from ...layout.record_coordinates import RecordDisplayTransform
from ...linear_comparison import LinearComparison, project_match_endpoints, project_search_frame_comparisons
from ...svg.circular_arcs import position_angle
from .parts import CircularRibbon, CircularRibbonEnd

# The color of every ribbon when the reader set none.
RIBBON_NEUTRAL_COLOR = "#9ca3af"


def ribbon_color(set_color: str | None) -> str:
    """The fill of a ribbon: the color set for all of them, else the neutral one."""

    return RIBBON_NEUTRAL_COLOR if set_color is None else set_color


def circle_ribbons(
    comparisons: Sequence[LinearComparison],
    records: Sequence[SeqRecord],
    drawn: Mapping[int, RecordDisplayTransform],
    *,
    display_length: int,
    set_color: str | None,
) -> tuple[CircularRibbon, ...]:
    """The rows of ``comparisons`` as ribbons on the circle of ``display_length``, the longest first.

    ``comparisons`` name ``records`` by index, in the search frame. ``drawn`` are the transforms of the records on
    the circle by that index (``RecordDisplayTransform.with_circle``): a comparison of a record the circle leaves
    out draws nothing, and one that names no record of the figure is refused.
    """

    check_ribbon_records(comparisons, len(records))
    rows = rows_longest_first(project_search_frame_comparisons(
        [one for one in comparisons if {one.query_record_index, one.subject_record_index} <= drawn.keys()], records
    ))

    def end(record_index: int, start: int, stop: int) -> CircularRibbonEnd:
        record = records[record_index]
        return CircularRibbonEnd(record_index, str(record_key_at(record, record_index)), str(record.id), start, stop)

    ribbons = []
    for query, subject, qstart, qend, sstart, send in zip(*(
        rows[column].tolist()
        for column in ("query_record_index", "subject_record_index", "qstart", "qend", "sstart", "send")
    ), strict=True):
        ribbons.append(CircularRibbon(
            end(query, qstart, qend),
            end(subject, sstart, send),
            tuple(
                (
                    position_angle(q0, display_length), position_angle(q1, display_length),
                    position_angle(s0, display_length), position_angle(s1, display_length),
                )
                for q0, q1, s0, s1 in project_match_endpoints(
                    (qstart, qend, sstart, send), (drawn[query], drawn[subject])
                )
            ),
            ribbon_color(set_color),
        ))
    return tuple(ribbons)


__all__ = ["RIBBON_NEUTRAL_COLOR", "circle_ribbons", "ribbon_color"]
