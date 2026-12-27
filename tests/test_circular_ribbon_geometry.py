"""The geometry of a ribbon between two spans of one circle: its display ends and its path (#200)."""

from __future__ import annotations

import math
import re

import pandas as pd
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.api.diagram import build_linear_diagram
from gbdraw.api.options import LinearDiagramOptions
from gbdraw.core.record_metadata import _write_coord_map
from gbdraw.exceptions import ValidationError
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.layout.record_coordinates import CirclePlace, RecordDisplayTransform, SourceInterval
from gbdraw.layout.record_units import circle_units, record_units
from gbdraw.linear_comparison import (
    LinearComparison,
    project_match_endpoints,
    project_search_frame_comparisons,
    validate_linear_comparison_topology,
)
from gbdraw.svg.circular_arcs import circle_point, position_angle
from gbdraw.svg.circular_ribbons import generate_circular_ribbon_path_desc

Ends = tuple[float, float, float, float]
Row = tuple[int, int, int, int]
Point = tuple[float, float]

_LENGTHS = (3000, 2000)
_RADIUS = 100.0
_NUMBER = r"-?\d+(?:\.\d+)?"


class _Circle:
    """Two records on one circle, with rows read in the search frame as the comparison chain reads them."""

    def __init__(
        self, *, reverse: tuple[bool, bool] = (False, False), starts: tuple[int | None, int | None] = (None, None)
    ) -> None:
        self.records = [SeqRecord(Seq("A" * length), id=name) for name, length in zip("QS", _LENGTHS)]
        whole = []
        for record, length, reversed_, start in zip(self.records, _LENGTHS, reverse, starts):
            if reversed_:
                _write_coord_map(record, base=length, step=-1)
            whole.append(
                RecordDisplayTransform(length, length if reversed_ else 1, -1 if reversed_ else 1, start, start is not None)
            )
        layout = circle_units(record_units(self.records, whole), gap_degrees=2.0, min_length_bp=0)
        self.length = layout.display_length
        self.offsets = [place.offset for _unit, place in layout.placed]
        self.transforms = [whole[unit.record_index].with_circle(place, unit.length) for unit, place in layout.placed]

    def pieces(self, row: Row, records: tuple[int, int] = (0, 1)) -> tuple[Ends, ...]:
        frame = pd.DataFrame([row], columns=["qstart", "qend", "sstart", "send"])
        (comparison,) = project_search_frame_comparisons([LinearComparison(*records, frame)], self.records)
        qstart, qend, sstart, send = (int(value) for value in comparison.matches.iloc[0])
        query, subject = records
        return project_match_endpoints(
            (qstart, qend, sstart, send), (self.transforms[query], self.transforms[subject])
        )

    def path(self, ends: Ends) -> str:
        q_start, q_end, s_start, s_end = (position_angle(value, self.length) for value in ends)
        return _path((q_start, q_end), (s_start, s_end))

    def feature_ends(self, record: int, start: int, end: int) -> tuple[int, int]:
        """The display boundaries of source bases ``start``..``end`` (either order), as a feature is projected."""

        low, high = sorted((start, end))
        (part,) = self.transforms[record].project_interval(SourceInterval(low - 1, high, 1 if start <= end else -1))
        return (part.display_start, part.display_end) if part.orientation == 1 else (part.display_end, part.display_start)

    def point(self, position: float) -> Point:
        return circle_point(_RADIUS, position_angle(position, self.length))


def _path(first: tuple[float, float], second: tuple[float, float], control_radius: float = 0.0) -> str:
    return generate_circular_ribbon_path_desc(
        first_angles=first, second_angles=second, radius_px=_RADIUS, control_radius_px=control_radius
    )


def _curves(path: str) -> list[tuple[Point, Point, Point]]:
    """(start, control, end) of each curve of ``path``."""

    commands = re.findall(r"([MAQz])([^MAQz]*)", path)
    assert [letter for letter, _ in commands if letter != "A"] == ["M", "Q", "Q", "z"]
    curves = []
    at = (math.nan, math.nan)
    for letter, text in commands:
        numbers = [float(value) for value in re.findall(_NUMBER, text)]
        if letter == "Q":
            curves.append((at, (numbers[0], numbers[1]), (numbers[2], numbers[3])))
        if numbers:
            at = (numbers[-2], numbers[-1])
    return curves


def _twisted(path: str) -> bool:
    """Whether the two side curves cross: inside a circle they do exactly when their ends alternate round it."""

    turns = [[math.atan2(y, x) % math.tau for x, y in (start, end)] for start, _control, end in _curves(path)]
    low, high = sorted(turns[0])
    return sum(low < turn < high for turn in turns[1]) == 1


@pytest.mark.circular
@pytest.mark.parametrize("reverse", [(False, False), (False, True), (True, False), (True, True)])
@pytest.mark.parametrize("row", [(101, 900, 301, 1200), (101, 900, 1200, 301)])
def test_ribbon_ends_lie_where_a_feature_of_the_same_span_is_drawn(reverse: tuple[bool, bool], row: Row) -> None:
    circle = _Circle(reverse=reverse)
    (ends,) = circle.pieces(row)
    q_ends, s_ends = circle.feature_ends(0, *row[:2]), circle.feature_ends(1, *row[2:])

    assert ends == pytest.approx((*q_ends, *s_ends))
    (q_end, _, s_start), (s_end, _, q_start) = _curves(circle.path(ends))
    for position, corner in zip((*q_ends, *s_ends), (q_start, q_end, s_start, s_end), strict=True):
        assert math.dist(circle.point(position), corner) < 0.002


@pytest.mark.circular
@pytest.mark.parametrize("reverse", [(False, False), (False, True), (True, False), (True, True)])
@pytest.mark.parametrize("row", [(101, 900, 301, 1200), (101, 900, 1200, 301)])
def test_a_ribbon_is_flat_when_both_ends_are_drawn_in_one_direction_and_twisted_otherwise(
    reverse: tuple[bool, bool], row: Row
) -> None:
    circle = _Circle(reverse=reverse)
    (ends,) = circle.pieces(row)

    opposite_strands = row[2] > row[3]
    one_record_reversed = reverse[0] != reverse[1]
    assert _twisted(circle.path(ends)) is (opposite_strands != one_record_reversed)


@pytest.mark.circular
def test_a_reversed_record_moves_its_end_to_the_mirrored_place() -> None:
    circle = _Circle(reverse=(False, True))
    q_offset, s_offset = circle.offsets
    assert circle.pieces((101, 900, 301, 1200)) == (
        (q_offset + 100, q_offset + 900, s_offset + 2000 - 300, s_offset + 2000 - 1200),
    )


@pytest.mark.circular
def test_a_display_start_on_one_record_cuts_both_ends_at_the_same_fraction_on_the_circle() -> None:
    circle = _Circle(starts=(401, None))
    q_offset, s_offset = circle.offsets
    # 300 of the 800 query bases lie before the display start, so the cut is at 3/8 of both ends.
    first, second = circle.pieces((101, 900, 301, 1100))
    assert first == pytest.approx((q_offset + 2700, q_offset + 3000, s_offset + 300, s_offset + 600))
    assert second == pytest.approx((q_offset, q_offset + 500, s_offset + 600, s_offset + 1100))

    # The start on the other record, outside the row: one piece, and still both ends on the circle.
    circle = _Circle(starts=(None, 1501))
    q_offset, s_offset = circle.offsets
    (whole,) = circle.pieces((101, 900, 301, 1100))
    assert whole == pytest.approx((q_offset + 100, q_offset + 900, s_offset + 800, s_offset + 1600))


@pytest.mark.circular
@pytest.mark.parametrize("reverse", [False, True])
def test_a_crop_across_the_origin_lies_on_its_own_arc(reverse: bool) -> None:
    # 1000 bases of a 5000-base record: 4501..5000 then 1..500, drawn from either end.
    crop = RecordDisplayTransform(
        5000, 500 if reverse else 4501, -1 if reverse else 1, None, True, display_length=1000, crosses_origin=True
    ).with_circle(CirclePlace(100, 4000, 2000), 1000)
    whole = RecordDisplayTransform(2000, 1, 1, None, False).with_circle(CirclePlace(1500, 4000, 2000), 2000)

    # The row crosses the origin in the middle of the crop: one piece.
    assert project_match_endpoints((401, 700, 1200, 301), (crop, whole)) == ((500, 800, 2700, 1800),)


@pytest.mark.circular
def test_an_end_past_the_drawn_bases_of_a_crop_is_refused_not_drawn_on_the_next_record() -> None:
    crop = RecordDisplayTransform(3000, 501, 1, None, False).with_circle(CirclePlace(0, 5000, 2000), 1000)
    whole = RecordDisplayTransform(2000, 1, 1, None, False).with_circle(CirclePlace(1500, 5000, 2000), 2000)

    assert project_match_endpoints((1, 1000, 1, 1000), (crop, whole)) == ((0, 1000, 1500, 2500),)
    with pytest.raises(ValidationError, match="within their record"):
        project_match_endpoints((1, 1001, 1, 1000), (crop, whole))


@pytest.mark.circular
@pytest.mark.parametrize("reverse", [False, True])
def test_a_row_inside_one_record_has_both_ends_on_its_arc(reverse: bool) -> None:
    circle = _Circle(reverse=(reverse, False))
    offset = circle.offsets[0]
    (ends,) = circle.pieces((101, 400, 2001, 2300), records=(0, 0))

    expected = (2900, 2600, 1000, 700) if reverse else (100, 400, 2000, 2300)
    assert ends == pytest.approx([offset + value for value in expected])
    assert not _twisted(circle.path(ends))


@pytest.mark.linear
def test_linear_still_refuses_a_comparison_inside_one_record() -> None:
    inside = LinearComparison(1, 1, pd.DataFrame())
    with pytest.raises(ValidationError, match="must connect two different records"):
        validate_linear_comparison_topology((inside,), (0, 1))

    # The drawing reads that check, also when no row of the table is drawn.
    row = ["S", "S", 90.0, 300, 0, 0, 101, 400, 1001, 1300, 1e-20, 200]
    table = pd.DataFrame([row], columns=COMPARISON_COLUMNS)
    records = _Circle().records
    for record in records:
        record.annotations["molecule_type"] = "DNA"
    for matches in (table, table.iloc[:0]):
        with pytest.raises(ValidationError, match="must connect two different records"):
            build_linear_diagram(records, options=LinearDiagramOptions(
                linear_comparisons=[LinearComparison(1, 1, matches)]
            ))


@pytest.mark.circular
def test_a_one_base_row_and_a_row_of_the_whole_records() -> None:
    circle = _Circle()
    q_offset, s_offset = circle.offsets

    assert circle.pieces((5, 5, 7, 7)) == ((q_offset + 4, q_offset + 5, s_offset + 6, s_offset + 7),)
    (whole,) = circle.pieces((1, 3000, 1, 2000))
    assert whole == (q_offset, q_offset + 3000, s_offset, s_offset + 2000)
    # The query takes more than half the circle: its arc follows its bases, not the shorter way round.
    joints = [
        (float(x), float(y)) for x, y in re.findall(rf"A \S+ 0 [01] 1 ({_NUMBER}),({_NUMBER})", circle.path(whole))
    ]
    assert len(joints) == 4  # each arc is drawn in two halves, both clockwise
    for middle, joint in zip((q_offset + 1500, s_offset + 1000), joints[::2], strict=True):
        assert math.dist(circle.point(middle), joint) < 0.002


@pytest.mark.circular
@pytest.mark.parametrize("angles", [((-60.0, -40.0), (200.0, 240.0)), ((240.0, 200.0), (-60.0, -40.0))])
def test_both_curves_bend_toward_one_point_at_the_control_radius(
    angles: tuple[tuple[float, float], tuple[float, float]]
) -> None:
    assert [control for _, control, _ in _curves(_path(*angles))] == [(0.0, 0.0)] * 2
    # The arcs' middles are at -50 and 220 (= -140) degrees: half way, the shorter way round, is -95.
    expected = circle_point(40.0, -95.0)
    for _, control, _ in _curves(_path(*angles, control_radius=40.0)):
        assert math.dist(control, expected) < 0.002


@pytest.mark.linear
def test_rows_without_a_circle_or_a_display_start_keep_their_endpoints() -> None:
    plain = RecordDisplayTransform(3000, 1, 1, None, False)
    wrapped = plain.with_wrap(1000, 3000)
    ends = (101, 900, 1200, 301)
    for transforms in ((plain, plain), (wrapped, wrapped), (plain, wrapped)):
        assert project_match_endpoints(ends, transforms) == (ends,)
    # Next to a record with a display start, a record without one keeps its own boundaries, wrapped or not.
    rotated = RecordDisplayTransform(3000, 1, 1, 401, True)
    for other in (plain, wrapped):
        assert project_match_endpoints((501, 900, 1200, 301), (rotated, other)) == ((100.0, 500.0, 1200.0, 300.0),)
