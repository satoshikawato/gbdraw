#!/usr/bin/env python
# coding: utf-8

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from typing import NamedTuple, TypeAlias

import numpy as np
import pandas as pd
from pandas import DataFrame, Series
from Bio.Seq import MutableSeq, Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.windows import SlidingWindows, sliding_windows
from gbdraw.io.record_sequences import known_base_counts_at, sequence_view
from gbdraw.mode_profiles import validate_dinucleotide


_ROWS = {base: row for row, base in enumerate("ACGT")}  # the rows of ``known_base_counts_at``


def _known_counts_at(segments: Sequence[Seq | MutableSeq], positions: np.ndarray) -> np.ndarray:
    """Row ``b`` (A, C, G, T), column ``k``: the count of base ``b`` in the first ``positions[k]`` bases of the
    segments read one after the other (clipped to their joined length), from the owner of record sequences: a
    segment read from a file reads only the rows at its edges and the positions."""

    counts = np.zeros((4, len(positions)), dtype=np.int64)
    offset = 0
    for segment in segments:
        counts += known_base_counts_at(segment, positions - offset)
        offset += len(segment)
    return counts


def _window_pieces(windows: SlidingWindows) -> list[Seq | MutableSeq]:
    """The bases the windows read, one view of the source per source piece, in local order.

    A piece read against the source (a reverse complement) is read as its reverse complement, as the record's own
    bases are (:func:`gbdraw.io.record_sequences.sequence_view`, a chunk at a time).
    """

    sequence = windows.source.sequence
    return [
        sequence_view(sequence, piece.low, piece.low + piece.length, strand=piece.direction)
        for piece in windows.pieces
    ]


def skew_df(record: SeqRecord, window: int, step: int, nt: str, *, circular: bool) -> DataFrame:
    """The dinucleotide content and skew of every GC track, Circular and Linear: one row per sample.

    The samples and their windows are those of :func:`gbdraw.analysis.windows.sliding_windows` (the index holds
    the samples); ``circular`` says whether the molecule is circular. Content is the share of the two bases among
    the known bases (A, C, G, T) the window reads, and skew their difference over their sum; U is counted as T
    (D-26), and a pair of one letter (``GG``, ``TU``) counts that letter once, so its skew is 0 (OV-4330). N and
    the other IUPAC codes are unknown bases: a window of unknown bases only has no value (NaN) in both columns, so
    its tracks break there (OV-2799).
    """
    nt = validate_dinucleotide(nt)
    counted = nt.replace("U", "T")
    content_legend = f"{nt} content"
    skew_legend = f"{nt} skew"

    if len(record.seq) == 0 or window <= 0 or step <= 0:
        return pd.DataFrame(columns=[content_legend, skew_legend])

    windows = sliding_windows(record, window, step, circular=circular)
    segments = _window_pieces(windows)
    bounds = np.concatenate([windows.starts, windows.ends]) - windows.pieces[0].local
    samples = windows.samples
    prefix = _known_counts_at(segments, bounds)
    known_prefix = prefix.sum(axis=0)
    prefix = np.stack((prefix[_ROWS[counted[0]]], prefix[_ROWS[counted[1]]], known_prefix))
    base1_counts, base2_counts, known_counts = prefix[:, len(samples) :] - prefix[:, : len(samples)]
    total_counts = base1_counts + base2_counts if counted[0] != counted[1] else base1_counts
    # A window without a known base has no value (NaN): its tracks break there (OV-2799). A window with known bases
    # but neither of the two has skew 0.
    valued = known_counts > 0
    content_values = np.divide(total_counts, known_counts, out=np.full(len(samples), np.nan), where=valued)
    skew_values = np.divide(
        base1_counts - base2_counts,
        total_counts,
        out=np.where(valued, 0.0, np.nan),
        where=total_counts != 0,
    )
    return pd.DataFrame({content_legend: content_values, skew_legend: skew_values}, index=samples)


class DeviationScale(NamedTuple):
    """The baseline and scale of a GC content or skew track drawn as deviation: the value its baseline stands for
    (the mean of the windows with a value, or the series' set baseline), and the largest distance of one of them
    from it."""

    centre: float
    max_diff: float


class DeviationSpread(NamedTuple):
    """What a deviation baseline and scale read of the windows with a value of one ``skew_df`` column (a window of
    unknown bases has none, OV-2799): their lowest and highest value and their mean."""

    lowest: float
    highest: float
    mean: float


def deviation_spread(series: Series) -> DeviationSpread | None:
    """The spread of one ``skew_df`` column; None when no window has a value. The mean of windows of one value is
    that value: the computed mean is off by rounding, which a scale would stretch to the band's edge (OV-4256)."""

    if not series.notna().any():
        return None
    lowest, highest = float(series.min()), float(series.max())
    return DeviationSpread(lowest, highest, lowest if lowest == highest else float(series.mean()))


def deviation_scale(spread: DeviationSpread, centre: float | None = None) -> DeviationScale:
    """The deviation baseline and scale of windows that spread so, about ``centre`` (None: their mean): the scale is
    the distance of the window farthest from it, 0 for windows that all lie on it, which then draw on the baseline.
    The track draws a window without a value on its baseline."""

    about = spread.mean if centre is None else float(centre)
    return DeviationScale(about, max(spread.highest - about, about - spread.lowest))


# The spread of each ``skew_df`` column, by column name, over the windows of the records drawn on one circle
# (``shared_deviation_spreads``).
DeviationSpreads: TypeAlias = Mapping[str, DeviationSpread]


def shared_deviation_spreads(frames: Iterable[DataFrame]) -> dict[str, DeviationSpread]:
    """The spread of each column of the ``skew_df`` frames of the records drawn on one circle, over the windows of
    them all: read from it, each record's track has the baseline and scale of the others, and shows its own sign and
    size against theirs (OV-4408). A column no window gives a value is left out."""

    columns: dict[str, list[Series]] = {}
    for frame in frames:
        for column in frame.columns:
            columns.setdefault(str(column), []).append(frame[column])
    shared = {column: deviation_spread(pd.concat(parts, ignore_index=True)) for column, parts in columns.items()}
    return {column: spread for column, spread in shared.items() if spread is not None}


__all__ = [
    "DeviationScale",
    "DeviationSpread",
    "DeviationSpreads",
    "deviation_scale",
    "deviation_spread",
    "shared_deviation_spreads",
    "skew_df",
]


