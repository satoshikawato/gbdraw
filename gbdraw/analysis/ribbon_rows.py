"""The rows of BLAST tables drawn as ribbons between the records of one circle (``CircularRibbonOptions``).

One decision for every surface: each row is bound to the two drawn records its IDs name, and a row that is not drawn is
counted under the first reason that applies (the fields of :class:`RibbonRowCounts`, in their order). A match that the
search lists in both directions, or that is given twice, is drawn once (:func:`_repeats`). The caller stores the
selected rows as comparisons with record indexes, and selecting them again changes nothing, so a replay draws the same
ribbons.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import TypeAlias

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from pandas import DataFrame

from gbdraw.exceptions import ValidationError
from gbdraw.io.comparisons import (
    COMPARISON_COLUMNS,
    ComparisonFilter,
    filter_comparison_dataframe,
    normalize_comparison_dataframe,
)
from gbdraw.linear_comparison import LinearComparison, TableIdIndex, table_id_index, table_id_matches

_NAMED_IN_A_MESSAGE = 5
# The index of a record that the selection left out.
_LEFT_OUT = -1
_ENDPOINTS = ["query_record_index", "subject_record_index"]
_SOURCE = "source"

_Flags: TypeAlias = NDArray[np.bool_]
_Integers: TypeAlias = NDArray[np.int64]
# The rows of one table and, for each, the indexes of its query and subject records.
_Bound: TypeAlias = tuple[DataFrame, _Integers, _Integers]


@dataclass(frozen=True)
class RibbonRecord:
    """One drawn record: its ID as a search reports it, and whether it is too short to have a place on the circle."""

    record_id: str
    too_short: bool = False


@dataclass(frozen=True)
class RibbonTable:
    """One BLAST table whose rows name their records by ID, under the name a message calls it."""

    name: str
    rows: DataFrame


@dataclass(frozen=True)
class RibbonRowCounts:
    """The rows read, and the rows left out by reason. A row counts once, under the first reason that applies."""

    read: int = 0
    left_out_records: int = 0
    below_thresholds: int = 0
    self_hits: int = 0
    short_records: int = 0
    below_length: int = 0
    repeats: int = 0
    over_cap: int = 0


@dataclass(frozen=True)
class RibbonRows:
    """The selected rows in the order read (given comparisons first, then the tables), and the counts.

    ``rows`` has the outfmt 6 columns, ``query_record_index``, ``subject_record_index``, and ``source``, which is an
    index into ``source_names``.
    """

    rows: DataFrame
    source_names: tuple[str | None, ...]
    counts: RibbonRowCounts

    @property
    def comparisons(self) -> tuple[LinearComparison, ...]:
        """One comparison for each source and directed record pair, in the order their first rows appear."""

        return tuple(
            LinearComparison(
                query_record_index=int(query),
                subject_record_index=int(subject),
                matches=rows.loc[:, list(COMPARISON_COLUMNS)].reset_index(drop=True),
                source_name=self.source_names[int(source)],
            )
            for (source, query, subject), rows in self.rows.groupby([_SOURCE, *_ENDPOINTS], sort=False)
        )


def _record_indexes(table: RibbonTable, rows: DataFrame, index: TableIdIndex, drawn_count: int) -> dict[str, int]:
    """The drawn record each ID of a table names, or ``_LEFT_OUT``."""

    named: dict[str, int] = {}
    unknown: list[str] = []
    for name in pd.unique(rows[["query", "subject"]].to_numpy(dtype=object).ravel()):
        matches = table_id_matches(name, index)
        drawn = [match for match in matches if match < drawn_count]
        if not matches:
            unknown.append(name)
        elif drawn and len(matches) > 1:
            raise ValidationError(
                f"The ribbon table {table.name} names the record {name}, and more than one input record has this ID. "
                "Give the records distinct IDs.",
                diagnostic={"code": "COMPARISON_INPUT", "reason": "UNIQUE_IDS", "field": "records"},
            )
        named[name] = drawn[0] if drawn else _LEFT_OUT
    if unknown:
        shown = ", ".join(unknown[:_NAMED_IN_A_MESSAGE]) + (", ..." if len(unknown) > _NAMED_IN_A_MESSAGE else "")
        raise ValidationError(
            f"The ribbon table {table.name} names records that are not in the input files: {shown}. A row names its "
            "records by ID, the first word of a FASTA header or a GenBank accession.version.",
            diagnostic={"code": "COMPARISON_INPUT", "field": "comparison"},
        )
    return named


def check_ribbon_records(comparisons: Sequence[LinearComparison], record_count: int) -> None:
    """Refuse a comparison that names a record past the figure's ``record_count`` records."""

    for comparison in comparisons:
        endpoints = (comparison.query_record_index, comparison.subject_record_index)
        if max(endpoints) >= record_count:
            raise ValidationError(
                "A ribbon comparison names a record that is not drawn: "
                f"query=#{endpoints[0] + 1}, subject=#{endpoints[1] + 1}, record_count={record_count}.",
                diagnostic={"code": "COMPARISON_INPUT", "field": "comparison"},
            )


def _comparison_rows(comparison: LinearComparison) -> _Bound:
    frame = normalize_comparison_dataframe(comparison.matches)
    query, subject = (
        np.full(len(frame), index, dtype=np.int64)
        for index in (comparison.query_record_index, comparison.subject_record_index)
    )
    return frame, query, subject


def _joined(bound: Sequence[_Bound]) -> DataFrame:
    """The rows of ``bound`` as one frame, with their two record indexes and the place of their frame as its source.

    The three columns are added once, to the joined rows: added to each frame, they copy every frame again.
    """

    # An empty frame has no column types to give; with no rows at all, any one of them is the result.
    with_rows = [frame for frame, _query, _subject in bound if len(frame)]
    if with_rows:
        added = (
            np.concatenate([query for _frame, query, _subject in bound]),
            np.concatenate([subject for _frame, _query, subject in bound]),
            np.repeat(np.arange(len(bound), dtype=np.int64), [len(frame) for frame, _query, _subject in bound]),
        )
        return pd.concat(with_rows, ignore_index=True).assign(
            **dict(zip((*_ENDPOINTS, _SOURCE), added, strict=True))
        )
    return DataFrame(columns=[*COMPARISON_COLUMNS, *_ENDPOINTS, _SOURCE]).astype({
        column: "int64" for column in ("qstart", "qend", "sstart", "send", *_ENDPOINTS, _SOURCE)
    })


def _bound_rows(
    tables: Sequence[RibbonTable],
    comparisons: Sequence[LinearComparison],
    records: Sequence[RibbonRecord],
    left_out_ids: Sequence[str],
) -> DataFrame:
    """Every row with its two record indexes and its source: the given comparisons, then the tables."""

    check_ribbon_records(comparisons, len(records))
    bound = [_comparison_rows(comparison) for comparison in comparisons]
    index = table_id_index([[record.record_id] for record in records] + [[name] for name in left_out_ids])
    for table in tables:
        frame = normalize_comparison_dataframe(table.rows)
        named = _record_indexes(table, frame, index, len(records))
        query, subject = (frame[side].map(named).to_numpy(dtype=np.int64) for side in ("query", "subject"))
        bound.append((frame, query, subject))
    return _joined(bound)


@dataclass(frozen=True)
class _Ends:
    """The two ends of each row in one order for both search directions: the record with the lower index first, and
    inside one record the end with the lower middle. Middles are doubled, so they stay integers."""

    low: tuple[_Integers, _Integers]
    high: tuple[_Integers, _Integers]
    middle: tuple[_Integers, _Integers]
    swapped: _Flags
    # The rows of one record pair and one relative strand share a group.
    group: _Integers


def _ends(rows: DataFrame) -> _Ends:
    query, subject = (rows[column].to_numpy(dtype=np.int64) for column in _ENDPOINTS)
    qstart, qend, sstart, send = (
        rows[column].to_numpy(dtype=np.int64) for column in ("qstart", "qend", "sstart", "send")
    )
    low = (np.minimum(qstart, qend), np.minimum(sstart, send))
    high = (np.maximum(qstart, qend), np.maximum(sstart, send))
    middle = (low[0] + high[0], low[1] + high[1])
    later_end_first = (middle[0] > middle[1]) | ((middle[0] == middle[1]) & (low[0] > low[1]))
    swapped = (query > subject) | ((query == subject) & later_end_first)

    def ordered(values: tuple[_Integers, _Integers]) -> tuple[_Integers, _Integers]:
        return np.where(swapped, values[1], values[0]), np.where(swapped, values[0], values[1])

    pair = ordered((query, subject))
    keys = DataFrame({"first": pair[0], "second": pair[1], "inverted": (qstart <= qend) != (sstart <= send)})
    group = keys.groupby(["first", "second", "inverted"], sort=False).ngroup().to_numpy(dtype=np.int64)
    return _Ends(ordered(low), ordered(high), ordered(middle), swapped, group)


def _end_lengths(rows: DataFrame) -> _Integers:
    """The bases of each row's query end and of its subject end, as two lines of one array."""

    spans = (rows["qend"] - rows["qstart"], rows["send"] - rows["sstart"])
    return np.stack([span.abs().to_numpy(dtype=np.int64) + 1 for span in spans])


def _longest_first(lengths: _Integers, ends: _Ends) -> _Integers:
    """The rows by the length of the shorter end, then of the longer end, then in table order.

    Between the last two, a row comes before an equally long row of the other direction when its ends are not
    swapped: grouping rows into comparisons moves the two directions past each other, and a second selection must
    still take them in the same order.
    """

    return np.lexsort((ends.swapped, -lengths.max(axis=0), -lengths.min(axis=0))).astype(np.int64)


def rows_longest_first(comparisons: Sequence[LinearComparison]) -> DataFrame:
    """Every row of ``comparisons`` with its two record indexes, in the order the ribbons are drawn."""

    rows = _joined([_comparison_rows(comparison) for comparison in comparisons])
    return rows.iloc[_longest_first(_end_lengths(rows), _ends(rows))]


def _repeats(ends: _Ends, order: _Integers) -> _Flags:
    """The rows that repeat a row before them in ``order``: the same match again, or its other search direction.

    A row with the same direction, the same two ends and the same relative strand is the same match, as when a table
    is given twice; whatever makes the first of them a repeat makes the others repeats too. A search of records
    against each other also lists most matches in both directions, with slightly different ends: a row that stays
    makes each later row its repeat that has the same record pair, the other direction, and the same relative strand,
    and whose middle lies inside it at both ends. A match found in one direction only has no such row and stays, and
    so do two hits of one direction whose ends differ.
    """

    repeats = np.zeros(len(order), dtype=np.bool_)
    matches = DataFrame(np.stack([ends.group, ends.swapped, *ends.low, *ends.high], axis=1)[order])
    repeats[order] = matches.duplicated().to_numpy()
    rank = np.empty(len(order), dtype=np.int64)
    rank[order] = np.arange(len(order))
    by_group = order[np.argsort(ends.group[order], kind="stable")]
    for members in np.split(by_group, np.flatnonzero(np.diff(ends.group[by_group])) + 1):
        directions = [members[ends.swapped[members] == swapped] for swapped in (False, True)]
        if not all(map(len, directions)):
            continue
        sorted_by_middle = [rows[np.argsort(ends.middle[0][rows], kind="stable")] for rows in directions]
        for row in members:
            if repeats[row]:
                continue
            others = sorted_by_middle[0 if ends.swapped[row] else 1]
            middles = ends.middle[0][others]
            start = np.searchsorted(middles, 2 * ends.low[0][row], side="left")
            stop = np.searchsorted(middles, 2 * ends.high[0][row], side="right")
            inside = others[start:stop]
            second = ends.middle[1][inside]
            repeats[inside[
                (rank[inside] > rank[row]) & (second >= 2 * ends.low[1][row]) & (second <= 2 * ends.high[1][row])
            ]] = True
    return repeats


def _is_exact_self_hit(rows: DataFrame) -> pd.Series:
    return (
        (rows["query_record_index"] == rows["subject_record_index"])
        & (rows["qstart"] == rows["sstart"])
        & (rows["qend"] == rows["send"])
    )


def select_ribbon_rows(
    *,
    tables: Sequence[RibbonTable],
    comparisons: Sequence[LinearComparison],
    records: Sequence[RibbonRecord],
    left_out_ids: Sequence[str],
    thresholds: ComparisonFilter,
    min_length: int,
    max_count: int,
) -> RibbonRows:
    """The rows to draw as ribbons between ``records``.

    ``comparisons`` name their records by index and ``tables`` by ID, with or without its version. ``left_out_ids``
    are the IDs of the input records that are not drawn: their rows are counted, and an ID that is neither theirs nor
    a drawn record's is refused. A row is as long as its shorter end; at most ``max_count`` rows stay, the longest.
    """

    rows = _bound_rows(tables, comparisons, records, left_out_ids)
    # The number of rows after each step: each step leaves out only what the steps before it kept.
    sizes = [len(rows)]
    rows = rows[(rows[_ENDPOINTS] != _LEFT_OUT).all(axis=1)]
    sizes.append(len(rows))
    rows = filter_comparison_dataframe(rows, thresholds)
    sizes.append(len(rows))
    rows = rows[~_is_exact_self_hit(rows)]
    sizes.append(len(rows))
    too_short = [index for index, record in enumerate(records) if record.too_short]
    rows = rows[~rows[_ENDPOINTS].isin(too_short).any(axis=1)]
    sizes.append(len(rows))
    rows = rows[_end_lengths(rows).min(axis=0) >= min_length]
    sizes.append(len(rows))
    ends = _ends(rows)
    order = _longest_first(_end_lengths(rows), ends)
    kept = order[~_repeats(ends, order)[order]]
    sizes.append(len(kept))
    rows = rows.iloc[np.sort(kept[:max_count])]
    sizes.append(len(rows))
    return RibbonRows(
        rows=rows.reset_index(drop=True),
        source_names=(*(comparison.source_name for comparison in comparisons), *(table.name for table in tables)),
        counts=RibbonRowCounts(sizes[0], *(before - after for before, after in zip(sizes, sizes[1:]))),
    )


__all__ = [
    "RibbonRecord",
    "RibbonRowCounts",
    "RibbonRows",
    "RibbonTable",
    "check_ribbon_records",
    "rows_longest_first",
    "select_ribbon_rows",
]
