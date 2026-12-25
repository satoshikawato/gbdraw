"""The order and orientation of drawn records against a reference genome (``record_order`` "reference").

One decision for every surface (CLI, Python, and the Web through ``web_support``): each drawn record goes to the
reference record with the most aligned bases of its hits, at the aligned-length-weighted median of its hit
midpoints there, and is reverse-complemented when its reverse hits there weigh more than half
(:func:`reverse_outweighs`, the rule Linear ``auto_orient`` reads too). Records without hits go last in file order.
The planner writes the decision into the layout's record positions and each record's reverse flag, so a Session
stores what the figure drew (Contract ``PD-OI-2242``).
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Sequence

import pandas as pd
from pandas import DataFrame

from gbdraw.analysis.conservation import drawn_side_of_rows
from gbdraw.exceptions import ValidationError
from gbdraw.io.comparisons import ComparisonFilter, filter_comparison_dataframe

logger = logging.getLogger(__name__)

_NAMED_IN_A_MESSAGE = 5


@dataclass(frozen=True)
class OrderDrawnRecord:
    """One drawn record: its ID as a search reports it, its length in its search frame (the drawn record after
    its crop), and whether an explicit reverse already turns it (it keeps that orientation)."""

    record_id: str
    length: int
    keep_orientation: bool


@dataclass(frozen=True)
class OrderReferenceRecord:
    """One record of the reference genome: its ID as a search reports it, its length, and whether it is circular."""

    record_id: str
    length: int
    circular: bool


@dataclass(frozen=True)
class RecordOrderDecision:
    """The drawn records' indexes in drawn order, those to reverse-complement, and those without hits (drawn last)."""

    order: tuple[int, ...]
    reversed: frozenset[int]
    unplaced: tuple[int, ...]


def strand_weights(rows: DataFrame) -> tuple[float, float]:
    """The forward and the reverse weight of comparison rows: the sums of ``alignment_length`` (BLAST column 4) of
    the rows whose two strands agree and of those whose strands differ (``qstart <= qend`` against
    ``sstart <= send``)."""

    values = rows.loc[:, ["qstart", "qend", "sstart", "send", "alignment_length"]].apply(pd.to_numeric)
    strand_reverse = (values["qstart"] <= values["qend"]) != (values["sstart"] <= values["send"])
    length = values["alignment_length"]
    return float(length[~strand_reverse].sum()), float(length[strand_reverse].sum())


def reverse_outweighs(reverse: float, total: float) -> bool:
    """Whether a record is turned: its reverse weight is more than half of ``total``; at exactly half, or without
    hits, it keeps its orientation."""

    return 2 * reverse > total


def _first_seen(values: Sequence[str]) -> tuple[str, ...]:
    return tuple(dict.fromkeys(values))


def _refused(message: str) -> ValidationError:
    return ValidationError(message, diagnostic={"code": "COMPARISON_INPUT", "field": "comparison"})


def _bound_rows(
    rows: DataFrame, drawn: Sequence[OrderDrawnRecord], references: Sequence[OrderReferenceRecord], table_name: str
) -> DataFrame:
    """``rows`` with the drawn record index, the reference record index, the hit's span on the drawn record and its
    midpoint on the reference.

    The drawn side is decided once for the table, by the rule the similarity ring's table reader follows
    (:func:`gbdraw.analysis.conservation.drawn_side_of_rows`): the column that names drawn records. A table
    that names drawn records in both columns is refused, so a reference and drawn records that share IDs never
    have their table read one way round by guess (D-119). Each row then compares a drawn record with a record
    of the reference by exact ID.
    """

    drawn_index: dict[str, int] = {}
    repeated: set[str] = set()
    for index, record in enumerate(drawn):
        if drawn_index.setdefault(record.record_id, index) != index:
            repeated.add(record.record_id)
    reference_index: dict[str, int] = {}
    for index, reference in enumerate(references):
        reference_index.setdefault(reference.record_id, index)
    query = rows["query"].astype(str)
    subject = rows["subject"].astype(str)
    side = drawn_side_of_rows(query, subject, drawn_index.keys())
    if side == "both":
        in_query = query[query.isin(drawn_index.keys())].iloc[0]
        in_subject = subject[subject.isin(drawn_index.keys())].iloc[0]
        raise _refused(
            f"The reference hits table {table_name} names drawn records in both its query and its subject column "
            f"({in_query} and {in_subject}), so its drawn side cannot be told: each row compares a drawn record "
            "with a record of the order reference, in one search direction. Give the order reference's records "
            "IDs that no drawn record has."
        )
    drawn_names, reference_names = (subject, query) if side == "subject" else (query, subject)
    unbound = ~(drawn_names.isin(drawn_index.keys()) & reference_names.isin(reference_index.keys()))
    if bool(unbound.any()):
        named = [name for pair in zip(query[unbound], subject[unbound]) for name in pair]
        unknown = [name for name in _first_seen(named) if name not in drawn_index and name not in reference_index]
        if unknown:
            shown = ", ".join(unknown[:_NAMED_IN_A_MESSAGE]) + (", ..." if len(unknown) > _NAMED_IN_A_MESSAGE else "")
            raise _refused(
                f"The reference hits table {table_name} names records that are neither drawn nor in the order "
                f"reference: {shown}. A row names its records by ID, the first word of a FASTA header or a GenBank "
                "accession.version."
            )
        first = int(unbound.to_numpy().nonzero()[0][0])
        raise _refused(
            f"The reference hits table {table_name} compares {query.iloc[first]} with {subject.iloc[first]}: each "
            "row compares a drawn record with a record of the order reference."
        )
    shared = [name for name in _first_seen(list(drawn_names)) if name in repeated]
    if shared:
        raise ValidationError(
            f"The reference hits table {table_name} cannot place its hits on record {shared[0]}: two drawn records "
            "have this ID. Give the records distinct IDs.",
            diagnostic={"code": "COMPARISON_INPUT", "reason": "UNIQUE_IDS", "field": "records"},
        )
    drawn_columns, reference_columns = (
        (["sstart", "send"], ["qstart", "qend"]) if side == "subject" else (["qstart", "qend"], ["sstart", "send"])
    )
    bound = rows.copy()
    bound["drawn_index"] = drawn_names.map(drawn_index).to_numpy()
    bound["reference_index"] = reference_names.map(reference_index).to_numpy()
    drawn_span = bound.loc[:, drawn_columns].apply(pd.to_numeric)
    bound["drawn_low"] = drawn_span.min(axis=1)
    bound["drawn_high"] = drawn_span.max(axis=1)
    bound["reference_mid"] = bound.loc[:, reference_columns].apply(pd.to_numeric).sum(axis=1) / 2
    bound["alignment_length"] = pd.to_numeric(bound["alignment_length"])
    return bound


def _within_drawn_records(bound: DataFrame, drawn: Sequence[OrderDrawnRecord], table_name: str) -> DataFrame:
    """The bound rows that touch their drawn record: positions are in its search frame, ``1`` to its length.

    A row wholly outside (a hit on bases a crop leaves out) does not count, as the ring reader leaves such a row
    out of a similarity ring; a row across the record's end counts.
    """

    lengths = bound["drawn_index"].map(lambda index: drawn[int(index)].length)
    inside = (bound["drawn_high"] >= 1) & (bound["drawn_low"] <= lengths)
    left_out = int((~inside).sum())
    if left_out:
        logger.warning(
            "Left out %d row(s) of the reference hits table %s that lie outside their drawn record.",
            left_out,
            table_name,
        )
    return bound[inside]


def _weighted_median(midpoints: Sequence[float], weights: Sequence[float], reference: OrderReferenceRecord) -> float:
    """The aligned-length-weighted median of hit midpoints (the lower median at an even split).

    On a circular reference the hits are read on the circle cut at their widest gap, so the hits of a record that
    crosses the origin are one run and the record is placed once, at the origin.
    """

    points = sorted(zip(midpoints, weights))
    length = reference.length
    if reference.circular and len(points) > 1:
        count = len(points)
        gaps = [points[index + 1][0] - points[index][0] for index in range(count - 1)]
        gaps.append(points[0][0] + length - points[-1][0])
        # The widest gap; at a tie the gap across the origin (no cut), else the first.
        widest = max(range(count), key=lambda index: (gaps[index], index == count - 1, -index))
        if widest != count - 1:
            points = points[widest + 1:] + [(midpoint + length, weight) for midpoint, weight in points[: widest + 1]]
    total = sum(weight for _midpoint, weight in points)
    running = 0.0
    for midpoint, weight in points:
        running += weight
        if 2 * running >= total:
            return midpoint - length if midpoint > length else midpoint
    raise AssertionError("weighted median of hits without weight")


def decide_reference_order(
    rows: DataFrame,
    *,
    drawn: Sequence[OrderDrawnRecord],
    references: Sequence[OrderReferenceRecord],
    thresholds: ComparisonFilter,
    table_name: str,
) -> RecordOrderDecision:
    """Order and orient the drawn records by their hits against a reference genome.

    ``rows`` are comparison rows (``COMPARISON_COLUMNS``) of the drawn records against the reference, in the
    drawn records' search frame; ``drawn`` are the drawn records in drawn order; a record an explicit reverse
    already turns keeps it. A table that names a record neither drawn nor in ``references`` is refused with the
    names, and so is one whose drawn side cannot be told. Rows that fail ``thresholds`` (``--evalue``,
    ``--bitscore``, ``--identity`` or ``--alignment_length``) and rows outside their drawn record do not count.

    Each record goes to the reference record with the largest sum of aligned length (ties: the first reference
    record), at the weighted median of its hit midpoints there; records are ordered by (reference record, place,
    file order), and records without hits follow in file order. A record is turned when its reverse hits on that
    reference record weigh more than half of its aligned length there.
    """

    # Every row is bound first (a name the table cannot bind stops the run), then thresholds apply and, as the ring
    # reader reads its filtered rows, rows outside their drawn record are left out.
    bound = filter_comparison_dataframe(_bound_rows(rows, drawn, references, table_name), thresholds)
    bound = _within_drawn_records(bound, drawn, table_name)
    bound = bound[bound["alignment_length"] > 0]
    placed: list[tuple[int, float, int]] = []
    turned: set[int] = set()
    for drawn_index, hits in bound.groupby("drawn_index", sort=True):
        record = int(drawn_index)
        totals = hits.groupby("reference_index", sort=True)["alignment_length"].sum()
        best = int(max(totals.index, key=lambda index: (float(totals[index]), -int(index))))
        on_best = hits[hits["reference_index"] == best]
        place = _weighted_median(
            on_best["reference_mid"].astype(float).tolist(),
            on_best["alignment_length"].astype(float).tolist(),
            references[best],
        )
        placed.append((best, place, record))
        forward, reverse = strand_weights(on_best)
        if not drawn[record].keep_orientation and reverse_outweighs(reverse, forward + reverse):
            turned.add(record)
    placed_indexes = {record for _best, _place, record in placed}
    unplaced = tuple(index for index in range(len(drawn)) if index not in placed_indexes)
    return RecordOrderDecision(
        order=tuple(record for _best, _place, record in sorted(placed)) + unplaced,
        reversed=frozenset(turned),
        unplaced=unplaced,
    )


__all__ = [
    "OrderDrawnRecord",
    "OrderReferenceRecord",
    "RecordOrderDecision",
    "decide_reference_order",
    "reverse_outweighs",
    "strand_weights",
]
