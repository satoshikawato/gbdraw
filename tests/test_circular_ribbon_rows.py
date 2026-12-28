"""The rows of BLAST tables drawn as ribbons between the records of one circle (CircularRibbonOptions): which rows
stay, why each other row is left out, and which of two rows that list one match in both directions is kept."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import astuple

import pandas as pd
import pytest

from gbdraw.analysis.ribbon_rows import RibbonRecord, RibbonRowCounts, RibbonRows, RibbonTable, select_ribbon_rows
from gbdraw.exceptions import ValidationError
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.linear_comparison import LinearComparison
from gbdraw.mode_profiles import ComparisonThresholds

_ALL_ROWS = ComparisonThresholds(evalue=1.0, bitscore=0.0, identity=0.0, alignment_length=0)
_Hit = tuple[str, str, int, int, int, int]


def _rows(*hits: _Hit, identity: float = 99.0) -> pd.DataFrame:
    return pd.DataFrame(
        [
            (query, subject, identity, abs(qend - qstart) + 1, 0, 0, qstart, qend, sstart, send, 1e-50, 500.0)
            for query, subject, qstart, qend, sstart, send in hits
        ],
        columns=list(COMPARISON_COLUMNS),
    )


def _select(
    *tables: pd.DataFrame,
    comparisons: Sequence[LinearComparison] = (),
    drawn: Sequence[str] = ("a.1", "b.1", "c.1"),
    too_short: Sequence[str] = (),
    left_out: Sequence[str] = (),
    thresholds: ComparisonThresholds = _ALL_ROWS,
    min_length: int = 0,
    max_count: int = 5000,
) -> RibbonRows:
    return select_ribbon_rows(
        tables=[RibbonTable(f"hits{index}.tsv", frame) for index, frame in enumerate(tables, start=1)],
        comparisons=comparisons,
        records=[RibbonRecord(name, too_short=name in too_short) for name in drawn],
        left_out_ids=left_out,
        thresholds=thresholds,
        min_length=min_length,
        max_count=max_count,
    )


def _spans(selected: RibbonRows) -> list[tuple[int, ...]]:
    columns = ["query_record_index", "subject_record_index", "qstart", "qend", "sstart", "send"]
    return [tuple(int(value) for value in row) for row in selected.rows[columns].itertuples(index=False)]


def test_every_row_left_out_is_counted_once_under_the_first_reason_that_applies() -> None:
    table = pd.concat([
        _rows(
            ("a.1", "b.1", 1, 5_000, 1, 5_000),  # kept
            ("a.1", "gone.1", 1, 10, 1, 10),  # a record the selection left out (short too: counted once)
            ("a.1", "a.1", 1, 90_000, 1, 90_000),  # exact self hit
            ("a.1", "c.1", 1, 10, 1, 10),  # c is too short to draw (the row is short too: counted once)
            ("a.1", "b.1", 20_001, 20_100, 1, 100),  # below the length
            ("b.1", "a.1", 11, 4_990, 11, 4_990),  # the first row again, from the other side
            ("a.1", "b.1", 30_001, 32_000, 30_001, 32_000),  # over the cap
        ),
        _rows(("a.1", "b.1", 1, 9_000, 1, 9_000), identity=40.0),  # below the thresholds
    ])
    selected = _select(
        table, left_out=("gone.1",), too_short=("c.1",), min_length=1_000, max_count=1,
        thresholds=ComparisonThresholds(evalue=1.0, bitscore=0.0, identity=50.0),
    )
    assert _spans(selected) == [(0, 1, 1, 5_000, 1, 5_000)]
    assert selected.counts == RibbonRowCounts(
        read=8, left_out_records=1, below_thresholds=1, self_hits=1, short_records=1, below_length=1, repeats=1,
        over_cap=1,
    )
    assert selected.counts.read == len(selected.rows) + sum(astuple(selected.counts)[1:])


def test_a_table_names_a_record_with_or_without_its_version() -> None:
    selected = _select(_rows(("a", "b.1", 1, 100, 1, 100), ("a.1", "b.2", 201, 300, 201, 300)))
    assert _spans(selected) == [(0, 1, 1, 100, 1, 100), (0, 1, 201, 300, 201, 300)]
    # The exact ID comes first, so two drawn versions stay apart.
    assert _spans(_select(_rows(("a.2", "a.1", 1, 100, 1, 100)), drawn=("a.1", "a.2"))) == [(1, 0, 1, 100, 1, 100)]


def test_an_id_that_is_no_record_is_refused_with_the_table_and_the_id() -> None:
    good = _rows(("a.1", "b.1", 1, 100, 1, 100))
    bad = _rows(("a.1", "x1", 1, 100, 1, 100), *((f"y{i}", "b.1", 1, 100, 1, 100) for i in range(9)))
    with pytest.raises(ValidationError, match=r"hits2\.tsv.*: x1, y0, y1, y2, y3, \.\.\.\.") as refused:
        _select(good, bad)
    assert refused.value.diagnostic == {"code": "COMPARISON_INPUT", "field": "comparison"}


@pytest.mark.parametrize(("drawn", "left_out"), [(("a.1", "b.1", "a.1"), ()), (("a.1", "b.1"), ("a.1",))])
def test_an_id_that_a_drawn_record_shares_with_another_record_is_refused(
    drawn: tuple[str, ...], left_out: tuple[str, ...]
) -> None:
    with pytest.raises(ValidationError, match=r"hits1\.tsv.*a\.1") as refused:
        _select(_rows(("a.1", "b.1", 1, 100, 1, 100)), drawn=drawn, left_out=left_out)
    assert refused.value.diagnostic == {"code": "COMPARISON_INPUT", "reason": "UNIQUE_IDS", "field": "records"}


def test_a_shared_id_that_no_row_names_or_no_drawn_record_has_is_accepted() -> None:
    assert len(_select(_rows(("a.1", "b.1", 1, 100, 1, 100)), drawn=("a.1", "b.1", "z", "z")).rows) == 1
    selected = _select(_rows(("a.1", "z", 1, 100, 1, 100)), left_out=("z", "z"))
    assert selected.counts.left_out_records == 1 and selected.rows.empty


@pytest.mark.parametrize("inverted", [False, True])
def test_one_match_listed_in_both_directions_with_other_ends_makes_one_ribbon(inverted: bool) -> None:
    def hit(query: str, subject: str, qstart: int, qend: int, sstart: int, send: int) -> _Hit:
        return (query, subject, qstart, qend, *((send, sstart) if inverted else (sstart, send)))

    table = _rows(hit("b.1", "a.1", 7_010, 8_990, 1_012, 2_991), hit("a.1", "b.1", 1_001, 3_000, 7_001, 9_000))
    selected = _select(table)
    assert _spans(selected) == [_spans(_select(table.iloc[1:]))[0]]  # the longer row stays, not the first one
    assert selected.counts.repeats == 1


def test_one_match_inside_a_record_listed_in_both_directions_makes_one_ribbon() -> None:
    selected = _select(_rows(
        ("a.1", "a.1", 1, 90_000, 1, 90_000),
        ("a.1", "a.1", 1_001, 3_000, 9_000, 7_001),
        ("a.1", "a.1", 7_011, 8_999, 2_990, 1_002),
        ("a.1", "a.1", 1_001, 3_000, 1_501, 3_500),  # a tandem repeat across the diagonal
        ("a.1", "a.1", 1_501, 3_500, 1_001, 3_000),
    ))
    assert _spans(selected) == [(0, 0, 1_001, 3_000, 9_000, 7_001), (0, 0, 1_001, 3_000, 1_501, 3_500)]
    assert (selected.counts.self_hits, selected.counts.repeats) == (1, 2)


def test_a_row_found_in_one_direction_only_stays() -> None:
    first = ("a.1", "b.1", 1, 10_000, 1, 10_000)
    others: list[_Hit] = [
        ("a.1", "b.1", 1_001, 2_000, 1_001, 2_000),  # the same direction
        ("b.1", "a.1", 1_001, 2_000, 2_000, 1_001),  # the other relative strand
        ("b.1", "a.1", 1_001, 2_000, 50_001, 51_000),  # another place on one side
        ("c.1", "a.1", 1_001, 2_000, 1_001, 2_000),  # another record pair
    ]
    selected = _select(_rows(first, *others))
    assert len(selected.rows) == 5 and selected.counts.repeats == 0


def test_a_repeat_does_not_take_another_row_with_it() -> None:
    # The second row repeats the first; the third lies in the second's ends but not in the first's.
    selected = _select(_rows(
        ("a.1", "b.1", 1, 10_000, 1, 10_000),
        ("b.1", "a.1", 5_001, 14_500, 5_001, 14_500),
        ("a.1", "b.1", 11_001, 13_000, 11_001, 13_000),
    ))
    assert _spans(selected) == [(0, 1, 1, 10_000, 1, 10_000), (0, 1, 11_001, 13_000, 11_001, 13_000)]


def test_a_row_listed_twice_with_the_same_ends_is_one_ribbon() -> None:
    table = _rows(
        ("a.1", "b.1", 1, 2_000, 1, 2_000),
        ("a.1", "b.1", 1, 2_000, 1, 1_999),  # one other end: another hit
        ("a.1", "a.1", 1, 2_000, 5_000, 3_001),
        ("b.1", "a.1", 7_001, 8_000, 7_001, 8_000),
    )
    once = _select(table)
    assert len(once.rows) == 4
    for twice in (_select(table, table), _select(table, comparisons=once.comparisons)):
        assert sorted(_spans(twice)) == sorted(_spans(once))
        assert twice.counts == RibbonRowCounts(read=8, repeats=4)


def test_a_row_with_the_ends_of_a_repeat_only_is_no_repeat() -> None:
    # The second row repeats the first; the third has the second's ends, but the direction of the first.
    selected = _select(_rows(
        ("b.1", "a.1", 1, 10_000, 1, 10_000),
        ("a.1", "b.1", 1_001, 3_000, 1_001, 3_000),
        ("b.1", "a.1", 1_001, 3_000, 1_001, 3_000),
    ))
    assert _spans(selected) == [(1, 0, 1, 10_000, 1, 10_000), (1, 0, 1_001, 3_000, 1_001, 3_000)]


def test_the_length_is_the_shorter_end() -> None:
    table = _rows(
        ("a.1", "b.1", 1, 1_000, 5_000, 4_001),
        ("a.1", "b.1", 10_001, 13_000, 10_001, 10_999),
        ("a.1", "b.1", 20_001, 20_999, 20_001, 23_000),
    )
    selected = _select(table, min_length=1_000)
    assert _spans(selected) == [(0, 1, 1, 1_000, 5_000, 4_001)]
    assert selected.counts.below_length == 2


def test_the_cap_keeps_the_longest_rows_in_the_order_of_the_table() -> None:
    table = _rows(
        ("a.1", "b.1", 1, 100, 1, 100),
        ("a.1", "b.1", 1_001, 1_500, 1_001, 1_500),
        ("a.1", "c.1", 1, 100, 1, 100),
        ("a.1", "c.1", 1_001, 1_900, 1_001, 1_900),
        ("a.1", "c.1", 3_001, 3_100, 3_001, 3_100),
    )
    selected = _select(table, max_count=3)
    # Of the three rows of 100 bases the first in the table stays.
    assert [row[2] for row in _spans(selected)] == [1, 1_001, 1_001]
    assert _spans(selected)[0] == (0, 1, 1, 100, 1, 100)
    assert selected.counts.over_cap == 2


def test_the_result_groups_into_one_comparison_per_source_and_directed_pair() -> None:
    given = LinearComparison(1, 2, _rows(("any", "name", 1, 100, 1, 100)), source_name="given.tsv")
    first = _rows(("a.1", "b.1", 1, 100, 1, 100), ("b.1", "a.1", 501, 600, 901, 1_000), ("a.1", "b.1", 201, 300, 201, 300))
    selected = _select(first, _rows(("a.1", "b.1", 401, 500, 401, 500)), comparisons=[given])
    assert [
        (one.query_record_index, one.subject_record_index, one.source_name, one.matches["qstart"].tolist())
        for one in selected.comparisons
    ] == [
        (1, 2, "given.tsv", [1]), (0, 1, "hits1.tsv", [1, 201]), (1, 0, "hits1.tsv", [501]), (0, 1, "hits2.tsv", [401]),
    ]
    assert all(list(one.matches.columns) == list(COMPARISON_COLUMNS) for one in selected.comparisons)


def test_a_given_comparison_past_the_records_is_refused() -> None:
    given = LinearComparison(0, 3, _rows(("a.1", "b.1", 1, 100, 1, 100)))
    with pytest.raises(ValidationError, match="record_count=3") as refused:
        _select(comparisons=[given])
    assert refused.value.diagnostic == {"code": "COMPARISON_INPUT", "field": "comparison"}


def test_a_second_pass_over_the_result_changes_nothing() -> None:
    # Rows 2 and 3 are equally long and only row 3 holds the middle of both ends of the other, while grouping by
    # record pair puts them in the other order than the table did.
    table = _rows(
        ("b.1", "a.1", 90_001, 90_100, 90_001, 90_100),
        ("a.1", "b.1", 1, 1_000, 1, 2_100),
        ("b.1", "a.1", 1_000, 1_999, 500, 2_599),
        ("c.1", "a.1", 1, 10, 1, 10),
        ("a.1", "a.1", 1, 500, 2_001, 2_500),
        ("a.1", "a.1", 2_001, 2_500, 1, 500),
    )
    once = _select(table, max_count=4)
    assert (once.counts.repeats, once.counts.over_cap) == (1, 1)
    twice = _select(comparisons=once.comparisons, max_count=4)
    assert twice.counts == RibbonRowCounts(read=len(once.rows))
    assert [(one.query_record_index, one.subject_record_index, one.source_name) for one in twice.comparisons] == [
        (one.query_record_index, one.subject_record_index, one.source_name) for one in once.comparisons
    ]
    for before, after in zip(once.comparisons, twice.comparisons, strict=True):
        pd.testing.assert_frame_equal(before.matches, after.matches)


@pytest.mark.parametrize("tables", [(), (_rows(),), (_rows(), _rows(("a.1", "b.1", 1, 100, 1, 100)))])
def test_an_empty_table_gives_no_rows(tables: tuple[pd.DataFrame, ...]) -> None:
    selected = _select(*tables)
    expected = sum(len(table) for table in tables)
    assert selected.counts == RibbonRowCounts(read=expected)
    assert (len(selected.rows), len(selected.comparisons)) == (expected, expected)


def test_the_given_frames_are_not_changed() -> None:
    table = _rows(("b.1", "a.1", 1, 100, 1, 100), ("a.1", "a.1", 1, 100, 1, 100))
    before = table.copy(deep=True)
    _select(table, comparisons=[LinearComparison(0, 1, table)])
    pd.testing.assert_frame_equal(table, before)


def test_the_rows_of_many_tables_are_joined_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """OV-4905: columns added to each table copy it again, so a draft with a table per contig pair pays for each."""

    added: list[int] = []
    assign = pd.DataFrame.assign
    monkeypatch.setattr(pd.DataFrame, "assign", lambda frame, **new: (added.append(len(frame)), assign(frame, **new))[1])
    counts = []
    for tables in (1, 5):
        frames = [_rows(("a.1", "b.1", 1, 100, 1, 100)) for _ in range(tables)]
        added.clear()
        _select(*frames, comparisons=[LinearComparison(0, 1, frame) for frame in frames])
        counts.append(len(added))

    assert counts[0] == counts[1]
