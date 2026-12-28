#!/usr/bin/env python
# coding: utf-8

"""Depth coverage parsing and binning helpers.

A depth file is a table of numbers along a reference. Its format (``DepthFileFormat``) is stated, or ``auto``:
then a file whose name ends in ``.bed`` or ``.bed.gz`` reads as ``bed`` (``depth_file_format_of_names``, applied
where a series' files are named, before the reader, which sees a staged copy) and any other is told apart by the
column count of its first data line: two columns are a 1-based position and a value (``position_value``), three are a reference name, a 1-based
position and a value (``samtools``, ``samtools depth``), and four or more are a reference name, a 0-based start, an
exclusive end and a value (``bedgraph``). A ``bed`` file is never told by its columns: its rows are features, each
adding its score (column 5, else 1) to every base it covers. Values may be negative. Every format is read into one
parsed form, :class:`DepthCoverage`.
"""

from __future__ import annotations

import re
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from functools import lru_cache
from os import PathLike, fspath
from pathlib import Path
from typing import Callable, Generator, Iterable, Iterator, Literal, Mapping, TextIO, TypeAlias, get_args

import numpy as np
import pandas as pd
from Bio.SeqRecord import SeqRecord
from numpy.typing import NDArray
from pandas import DataFrame
from pandas.io.parsers import TextFileReader

from gbdraw.analysis.windows import SlidingWindows, SourcePiece, sliding_windows
from gbdraw.exceptions import ValidationError
from gbdraw.io.filenames import FileParseError, FileRefusal
from gbdraw.io.input_text import GZIP_ERRORS, open_input_text
from gbdraw.io.table_text import EXACT_FLOAT_READ_OPTIONS

DEPTH_COLUMNS = ["reference_name", "position", "depth"]
# How a depth file reads: by its column count (``auto``), or as the format stated.
DepthFileFormat = Literal["auto", "samtools", "bedgraph", "bed", "position_value"]
DEPTH_FILE_FORMATS: tuple[DepthFileFormat, ...] = get_args(DepthFileFormat)
# The ends of a file name (without case) that state the file's format: a BED file of three columns reads as samtools
# depth by its columns, so a series whose format is ``auto`` reads a file named so as BED (``depth_file_format_of_names``:
# ``DepthTrackInput`` applies it once, to the file names the request decoder gives it (its resources' names), else to
# its paths; the Web keeps no copy).
DEPTH_FILE_NAME_FORMATS: Mapping[str, DepthFileFormat] = {".bed": "bed", ".bed.gz": "bed"}
# The value of a window: the mean of the bases it counts, their largest value, or their sum.
DepthAggregation = Literal["mean", "max", "sum"]
DEPTH_AGGREGATIONS: tuple[DepthAggregation, ...] = get_args(DepthAggregation)
# The value of a window when a series does not say (gbdraw.api.DepthTrackInput's default).
DEFAULT_DEPTH_AGGREGATION: DepthAggregation = "mean"
# The columns of each form, by the column count of the first data line (four or more: bedGraph).
_POSITION_VALUE_COLUMNS = ("position", "depth")
_INTERVAL_COLUMNS = ("reference_name", "start", "end", "depth")
_FORM_COLUMNS = {2: _POSITION_VALUE_COLUMNS, 3: tuple(DEPTH_COLUMNS), 4: _INTERVAL_COLUMNS}
# A BED row: a feature and its optional name and score. The name is not read.
_BED_COLUMNS = ("reference_name", "start", "end", "name", "depth")
# The columns a stated format reads, and how many a data line needs at least.
_FORMAT_COLUMNS: Mapping[DepthFileFormat, tuple[tuple[str, ...], int]] = {
    "samtools": (tuple(DEPTH_COLUMNS), 3),
    "bedgraph": (_INTERVAL_COLUMNS, 4),
    "bed": (_BED_COLUMNS, 3),
    "position_value": (_POSITION_VALUE_COLUMNS, 2),
}
_TEXT_COLUMNS = frozenset({"reference_name", "name"})
_COLUMN_DTYPES = {
    # A few names repeat on every row: codes, not one string per row.
    "reference_name": "category",
    "position": "int64",
    "start": "int64",
    "end": "int64",
    "depth": "float64",
}
# A line before the rows that is not one: a comment, or a UCSC track or browser line.
_PREAMBLE_LINE = re.compile(r"#|(?:track|browser)(?: |\r?$)")
# The header line ``samtools depth -H`` writes: the rows are samtools depth rows, one value column per sample.
_SAMTOOLS_HEADER = "#CHROM\tPOS\t"
# The reference of a file without reference names (two columns): every record that reads the file takes it.
_UNNAMED_REFERENCE = ""
_DEPTH_TSV_CACHE_MAXSIZE = 8
# Rows per chunk read: a chunk's transient columns stay small beside the stored depths.
_CHUNK_ROWS = 1 << 20
# Bases summed per chunk when binning: the running sums stay small beside the stored depths.
_SUM_CHUNK_BASES = 1 << 20
# Elements spread per batch (``_spread``), and pieces of summed rows laid out per batch: an element holds about
# four times the transient bytes of a read row (its row, index and value arrays and the store's copies), so a
# quarter of a read chunk.
_SPREAD_BASES = 1 << 18
# Rows whose values are written to the store per batch: their index arrays (a few per row) stay small beside the
# chunk's columns and the stored values, so writing them adds little to the read's peak.
_WRITE_ROWS = 1 << 15
# The positions a run of its own must save: a row this long or shorter stores a value per position, and a row at
# most this far after a run of such values continues it, the positions between holding 0. A run costs 24 bytes (two
# positions and an offset) and a Python step each time windows are read (``DepthRuns.read``), so it is opened only
# where it saves more than this many values: the runs stay fewer than two per this many positions, and the values
# never more than one per position from the first row to the last.
_RUN_BASES = 4096
# Positions per block of summed rows (``_SummedBlocks``): 2**_BLOCK_BITS. Larger blocks mean fewer directory entries,
# lookups and slots per row, smaller ones less memory where rows are sparse (a block holds 12 bytes per position
# however few rows it has). Of 2**10 to 2**12, 2**12 took the fewest instructions on dense out-of-order per-base
# rows, and a sparse out-of-order file still held half the memory of the dense sums it replaced.
_BLOCK_BITS = 12
# The counts of summed rows: a position's count is at most its reference's rows, so they widen to uint64 only once
# the rows pass what a count holds (``_SummedBlocks.add``), and never wrap.
_COUNTS = np.dtype(np.uint32)
# What a position (or a start or end) must be: the reader holds positions as int64.
_POSITION_RANGE = f"a whole number from {np.iinfo(np.int64).min} to {np.iinfo(np.int64).max}"
_COORDINATES = ("position", "start", "end")
# Whole depths take the first of these that holds them all (signed when one is negative); others are float64.
_WHOLE_DEPTH_DTYPES = (np.dtype(np.uint8), np.dtype(np.uint16), np.dtype(np.uint32))
_SIGNED_DEPTH_DTYPES = (np.dtype(np.int8), np.dtype(np.int16), np.dtype(np.int32))
DepthArray: TypeAlias = (
    NDArray[np.uint8] | NDArray[np.uint16] | NDArray[np.uint32]
    | NDArray[np.int8] | NDArray[np.int16] | NDArray[np.int32]
    | NDArray[np.float64]
)
_UNREADABLE = {"code": "INPUT_UNREADABLE"}
# A file that does not read: missing or not a file, cut off or damaged (gzip), or bytes that are not UTF-8.
_READ_ERRORS = (OSError, UnicodeDecodeError, *GZIP_ERRORS)


def _unreadable(path: str | PathLike[str], exc: BaseException) -> FileParseError:
    return FileParseError("Unable to read depth file '{file}': {error}", path, error=exc, diagnostic=_UNREADABLE)


@contextmanager
def _refused_by(path: str) -> Iterator[None]:
    """A refusal of the file a reader read by its resolved path is named by ``path``, the path the reader was given
    (so a copy is named by the name its file was given: :func:`gbdraw.io.filenames.named_input_error`)."""

    try:
        yield
    except FileRefusal as error:
        raise error.read_from(path) from error.__cause__


def _invalid_depth(reason: str) -> dict[str, str]:
    return {"code": "DEPTH_INVALID", "reason": reason}


def _is_int_like(value: str) -> bool:
    try:
        int(str(value).strip())
    except ValueError:
        return False
    return True


def _is_float_like(value: str) -> bool:
    try:
        float(str(value).strip())
    except ValueError:
        return False
    return True


def checked_depth_file_format(file_format: str) -> DepthFileFormat:
    """``file_format`` as one of ``DEPTH_FILE_FORMATS``; another value is refused."""

    for known in DEPTH_FILE_FORMATS:
        if file_format == known:
            return known
    raise ValidationError(f"Depth file format must be one of {', '.join(DEPTH_FILE_FORMATS)}; got {file_format!r}.")


def depth_file_format_of_names(file_format: DepthFileFormat, sources: Iterable[object]) -> DepthFileFormat:
    """The format a series' files are read in, by its ``file_format`` and its files' names (D-36): a stated format
    as it is; ``auto``, given or not, the format the first name that states one gives (``DEPTH_FILE_NAME_FORMATS``,
    without case), else ``auto`` (by the columns). A source is a path or the name of the file a resource was given
    as; a table or a missing source has no name. The one owner of the name rule, for every surface."""

    if file_format != "auto":
        return file_format
    for source in sources:
        if isinstance(source, (str, PathLike)):
            name = str(fspath(source)).strip().lower()
            for suffix, stated in DEPTH_FILE_NAME_FORMATS.items():
                if name.endswith(suffix):
                    return stated
    return file_format


@dataclass(frozen=True)
class _DepthForm:
    """How the rows of one depth file read: the columns of its form (a ``name`` column is skipped), the lines
    before its first row, and whether its rows stack (``bed``: each adds its value to the bases it covers)."""

    columns: tuple[str, ...]
    skiprows: int
    stacks: bool = False

    @property
    def read_columns(self) -> tuple[str, ...]:
        return tuple(column for column in self.columns if column != "name")


def _is_header(fields: list[str], columns: tuple[str, ...], file_format: DepthFileFormat = "auto") -> bool:
    """Whether the first data line names its columns: a number column of it is not a number (a BED score of ``.``
    is no score, not a name)."""

    return not all(
        (_is_float_like(field) or (file_format == "bed" and field == ".")) if column == "depth" else _is_int_like(field)
        for field, column in zip(fields, columns)
        if column not in _TEXT_COLUMNS
    )


def _fields(line: str) -> list[str]:
    """The tab-separated fields of a line without its line ending: a trailing tab starts an empty field."""

    return line.rstrip("\r\n").split("\t")


def _form_columns(fields: list[str], file_format: DepthFileFormat = "auto") -> tuple[str, ...]:
    """The columns a data line of ``fields`` reads: by its column count (``auto``), else those of the format a line
    of that many fields holds (a BED line of three fields has no name or score)."""

    if file_format == "auto":
        return _FORM_COLUMNS[min(len(fields), 4)]
    columns, _needed = _FORMAT_COLUMNS[file_format]
    return columns if file_format != "bed" else columns[: max(3, min(len(fields), len(columns)))]


def _depth_form(path: Path, file_format: DepthFileFormat = "auto") -> _DepthForm:
    """The form of a depth file from its first data line, after any comment, track and browser lines.

    By its column count (``auto``), that line has two columns, three, or four or
    more; a stated format reads its own columns of each row (the first value
    column of a several-sample ``samtools`` file) and refuses a line of fewer. A
    comment line that reads as a row is one (a reference may be named ``#1``).
    The rows after the header ``samtools depth -H`` writes are samtools depth
    rows, however many samples they hold, and their first sample is read. The
    first data line is a header line, skipped too, when one of its number
    columns is not a number. An empty file reads as three columns, as before (a
    stated format: its own).
    """

    skipped = 0
    samtools = False
    try:
        with open_input_text(path, encoding="utf-8") as handle:
            for line in handle:
                fields = _fields(line)
                if not _PREAMBLE_LINE.match(line) or (
                    len(fields) >= 2 and not _is_header(fields, _form_columns(fields, file_format), file_format)
                ):
                    break
                samtools = samtools or line.startswith(_SAMTOOLS_HEADER)
                skipped += 1
            else:
                line = ""
    except _READ_ERRORS as exc:
        raise _unreadable(path, exc) from exc

    stacks = file_format == "bed"
    if file_format != "auto":
        columns, needed = _FORMAT_COLUMNS[file_format]
        if not line:
            return _DepthForm(columns[:needed], skipped, stacks)
        if len(fields) < needed:
            raise FileParseError(
                "Depth file '{file}' read as {file_format} must have {needed} or more tab-separated columns "
                "({columns}).",
                path, file_format=file_format, needed=needed, columns=", ".join(columns[:needed]), diagnostic={"code": "TABLE_INVALID", "reason": "DEPTH_COLUMNS"},
            )
        columns = _form_columns(fields, file_format)
        return _DepthForm(columns, skipped + int(_is_header(fields, columns, file_format)), stacks)
    if not line:
        return _DepthForm(tuple(DEPTH_COLUMNS), skipped)
    if len(fields) < 2:
        raise FileParseError(
            "Depth file '{file}' must have two tab-separated columns (position, value), three "
            "(reference, position, value) or four (reference, start, end, value).",
            path, diagnostic={"code": "TABLE_INVALID", "reason": "DEPTH_COLUMNS"},
        )
    columns = tuple(DEPTH_COLUMNS) if samtools else _form_columns(fields)
    return _DepthForm(columns, skipped + int(_is_header(fields, columns)))


def _depth_tsv_cache_key(path: str) -> tuple[str, int, int]:
    depth_path = Path(path)
    if not depth_path.exists():
        raise FileParseError("Depth file does not exist: {file}", path, diagnostic=_UNREADABLE)
    if not depth_path.is_file():
        raise FileParseError("Depth path is not a file: {file}", path, diagnostic=_UNREADABLE)
    try:
        file_stat = depth_path.stat()
    except OSError as exc:
        raise _unreadable(path, exc) from exc
    try:
        resolved_path = str(depth_path.resolve())
    except OSError:
        resolved_path = str(depth_path.absolute())
    return resolved_path, int(file_stat.st_mtime_ns), int(file_stat.st_size)


@lru_cache(maxsize=_DEPTH_TSV_CACHE_MAXSIZE)
def _read_depth_tsv_cached(resolved_path: str, mtime_ns: int, size: int, file_format: DepthFileFormat) -> DepthCoverage:
    return _parse_depth_file(resolved_path, file_format)


@dataclass(frozen=True, eq=False)
class DepthRuns:
    """One reference's depths as runs of positions, in increasing order and apart.

    Run ``r`` covers the 0-based positions ``starts[r]`` to ``ends[r] - 1``
    (1-based ``starts[r] + 1`` to ``ends[r]``) and holds
    ``values[offsets[r]:offsets[r + 1]]``: one value per position, or one value
    for all of them (a bedGraph or BED row longer than ``_RUN_BASES``). A
    position no run covers reads 0, as does a position between two rows that a
    run of values per position stores as 0. The arrays follow the rows, not
    the largest position: a row at position 2^31 holds one value.
    """

    starts: NDArray[np.int64]
    ends: NDArray[np.int64]
    offsets: NDArray[np.int64]
    values: DepthArray

    @property
    def end(self) -> int:
        """The position after the last one a run covers (0-based): the last position the rows name."""

        return int(self.ends[-1]) if self.ends.size else 0

    @property
    def nbytes(self) -> int:
        return int(self.starts.nbytes + self.ends.nbytes + self.offsets.nbytes + self.values.nbytes)

    def read(self, first: int, out: NDArray[np.generic]) -> None:
        """Write the values of the 0-based positions ``first`` to ``first + out.size - 1`` into ``out``, 0 where
        no run covers one."""

        last = first + int(out.size)
        low = int(np.searchsorted(self.ends, first, side="right"))
        high = int(np.searchsorted(self.starts, last, side="left"))
        runs = zip(
            self.starts[low:high].tolist(),
            self.ends[low:high].tolist(),
            self.offsets[low:high].tolist(),
            self.offsets[low + 1 : high + 1].tolist(),
        )
        # Each position is written once: the positions before a run (since the last) are zeroed, then the run's.
        written = first
        for start, end, offset, stop in runs:
            begin, finish = max(start, first), min(end, last)
            out[written - first : begin - first] = 0
            if stop - offset == end - start:
                out[begin - first : finish - first] = self.values[offset + begin - start : offset + finish - start]
            else:
                out[begin - first : finish - first] = self.values[offset]
            written = finish
        out[written - first :] = 0


@dataclass(frozen=True, eq=False)
class DepthCoverage:
    """The parsed form of depth rows: per reference, the depth at each 1-based source position.

    ``depths[name]`` holds, at position ``p`` (0-based ``p - 1`` of its runs),
    the mean of the rows for that position (their sum, in row order, divided by
    their count; a ``bed`` file's sum) and 0 where no row names it; a bedGraph
    or BED row names the positions ``start + 1`` to ``end``. Names keep the
    order of their first row; a file without reference names (two columns) has
    one reference named ``""``. Each array is read-only and the values have the
    smallest dtype that holds every value exactly: ``uint8``, ``uint16`` or
    ``uint32`` for whole depths, ``int8``, ``int16`` or ``int32`` when one is
    negative, ``float64`` otherwise. ``extents[name]`` is the first and the
    last position the rows name: the part of the reference the file covers.
    """

    depths: Mapping[str, DepthRuns]
    extents: Mapping[str, tuple[int, int]]

    @property
    def nbytes(self) -> int:
        return sum(runs.nbytes for runs in self.depths.values())


def _smallest_exact_dtype(
    values: NDArray[np.float64], dtype: np.dtype, held: tuple[float, float]
) -> np.dtype:
    """The first whole dtype of the ladder (signed when a value is negative) that holds ``values``, stored in
    ``dtype`` with the others, exactly, given the range ``held`` of them all; ``float64`` once a value is not whole
    (an infinite value fits no whole dtype)."""

    if dtype == np.float64 or not values.size:
        return dtype
    if not bool((values == np.floor(values)).all()):
        return np.dtype(np.float64)
    smallest, largest = held
    for candidate in _WHOLE_DEPTH_DTYPES if smallest >= 0 else _SIGNED_DEPTH_DTYPES:
        limits = np.iinfo(candidate)
        if limits.min <= smallest and largest <= limits.max:
            return candidate
    return np.dtype(np.float64)


def _spread(lengths: NDArray[np.int64]) -> Iterator[tuple[NDArray[np.intp], NDArray[np.int64]]]:
    """Row ``i`` spreads ``lengths[i]`` elements, in row order, ``_SPREAD_BASES`` elements at a time: each batch's
    row of each element and the element's index within its row."""

    spread_ends = np.cumsum(lengths)
    spread_starts = spread_ends - lengths
    total = int(spread_ends[-1]) if spread_ends.size else 0
    for first in range(0, total, _SPREAD_BASES):
        last = min(first + _SPREAD_BASES, total)
        low = int(np.searchsorted(spread_ends, first, side="right"))
        high = int(np.searchsorted(spread_starts, last, side="left"))
        # Repeat counts are the platform's index type: int32 in the Web app's Pyodide, where int64 counts raise.
        taken = (np.minimum(spread_ends[low:high], last) - np.maximum(spread_starts[low:high], first)).astype(np.intp)
        rows = np.repeat(np.arange(low, high, dtype=np.intp), taken)
        within = np.arange(first, last, dtype=np.int64)
        within -= spread_starts[rows]
        yield rows, within


class _StoredRuns:
    """One reference's rows while each comes after the last without overlapping: their values are stored, not
    summed, as runs (``DepthRuns``). A row of at most ``_RUN_BASES`` positions stores a value per position and
    continues the run of values per position before it when it starts at most ``_RUN_BASES`` positions after that
    run's end, the positions between holding 0; a longer row is a run of one value."""

    def __init__(self) -> None:
        self.values: DepthArray = np.zeros(0, dtype=np.uint8)
        self.size = 0
        self.end = 0
        self.first = 0
        # Whether the last run stores a value per position, so a row after it may continue it, and the index of
        # a position's value in that run less the (0-based) position.
        self.open = False
        self.shift = 0
        self.starts: list[NDArray[np.int64]] = []
        self.ends: list[NDArray[np.int64]] = []
        self.offsets: list[NDArray[np.int64]] = []
        # The least and the largest value stored (0 holds where no row is).
        self.held = (0.0, 0.0)

    def add(self, starts: NDArray[np.int64], ends: NDArray[np.int64], depths: NDArray[np.float64]) -> bool:
        """Store rows (0-based starts, exclusive ends) that follow every earlier one; False (nothing stored) when
        they do not."""

        widths = ends - starts
        # A row opens a run when it is long, follows a long row, or starts more than _RUN_BASES after the row before:
        # one comparison per row, of the largest of the gap before it and the widths of the two rows, taken in the
        # gaps' own buffer. As unsigned, a negative gap (a row that goes back or overlaps) is above the bound and
        # opens a run, so the order check reads the gaps of the openings alone, from the rows.
        spans = (starts[1:] - ends[:-1]).view(np.uint64)
        np.maximum(spans, widths[:-1].view(np.uint64), out=spans)
        np.maximum(spans, widths[1:].view(np.uint64), out=spans)
        opens = np.empty(starts.size, dtype=bool)
        np.greater(spans, _RUN_BASES, out=opens[1:])
        del spans
        opens[0] = not self.open or int(starts[0]) - self.end > _RUN_BASES or int(widths[0]) > _RUN_BASES
        new = np.flatnonzero(opens)
        del opens
        after_first = new[1:] if new.size and not new[0] else new
        if starts[0] < self.end or (after_first.size and (starts[after_first] - ends[after_first - 1]).min() < 0):
            return False
        del after_first
        long = widths[new] > _RUN_BASES
        # Each write batch of ``_write_values`` takes its rows' widths again: the chunk's are not held with the values.
        del widths
        if not self.size:
            self.first = int(starts[0]) + 1
        self.held = (min(self.held[0], float(depths.min())), max(self.held[1], float(depths.max())))
        dtype = _smallest_exact_dtype(depths, self.values.dtype, self.held)
        if dtype != self.values.dtype:
            self.values = self.values.astype(dtype)
        run_starts, run_ends = starts[new], ends[np.append(new[1:] - 1, starts.size - 1)]
        counts = np.where(long, 1, run_ends - run_starts)
        # The rows before the first new run continue the last run: its values reach the last one's end.
        continued = int(ends[new[0] - 1 if new.size else -1]) - self.end if not new.size or new[0] else 0
        if continued:
            self.ends[-1][-1] = self.end + continued
        offsets = self.size + continued + np.cumsum(counts) - counts
        total = self.size + continued + int(counts.sum())
        if new.size:
            self.starts.append(run_starts)
            self.ends.append(run_ends)
            self.offsets.append(offsets)
        self._write_values(starts, ends, depths, new, run_starts, offsets, total)
        if new.size:
            self.shift = int(offsets[-1] - run_starts[-1])
        self.open = int(ends[-1] - starts[-1]) <= _RUN_BASES
        self.size = total
        self.end = int(ends[-1])
        return True

    def _write_values(
        self,
        starts: NDArray[np.int64],
        ends: NDArray[np.int64],
        depths: NDArray[np.float64],
        new: NDArray[np.intp],
        run_starts: NDArray[np.int64],
        offsets: NDArray[np.int64],
        total: int,
    ) -> None:
        """Write the values of the rows ``add`` stores into ``self.values``, from ``self.size`` up to ``total``: row
        ``new[r]`` opens the run that starts at ``run_starts[r]`` and holds its values from ``offsets[r]``, and the
        rows before ``new[0]`` continue the last run (``self.shift``)."""

        if total > self.values.size:
            # Grow in place where the allocator can; the new tail is 0, which the positions between rows keep.
            self.values.resize(max(total, self.values.size * 3 // 2), refcheck=False)
        # ``0.0 + depth`` as the row table summed it: -0.0 is stored as 0.0. Whole values cast exactly to the
        # whole dtype ``add`` chose.
        if total - self.size == starts.size:
            # Each row is one value, after the last with nothing between: the values are the depths in row order.
            np.add(depths, 0.0, out=self.values[self.size : total], casting="unsafe")
        else:
            # Run ``r`` of these (0: the last run), rows ``edges[r]`` to ``edges[r + 1] - 1``, holds the value of a
            # position at the position plus ``shifts[r]``: a row's first value is at its start plus its run's shift.
            shifts = np.append(self.shift, offsets - run_starts)
            edges = np.concatenate(([0], new, [starts.size]))
            # ``_WRITE_ROWS`` rows at a time: their first values, the values and spreads made for them stay small
            # beside the chunk. The runs are cut once at those batches' bounds, into pieces of rows with one shift
            # each; batch ``b`` holds pieces ``cuts[b]`` to ``cuts[b + 1] - 1``.
            bounds = np.arange(_WRITE_ROWS, starts.size, _WRITE_ROWS)
            at = np.searchsorted(edges, bounds)
            # Repeat counts are the platform's index type, as in ``_spread``.
            taken = np.diff(np.insert(edges, at, bounds)).astype(np.intp)
            shifts = np.insert(shifts, at, shifts[at - 1])
            cuts = np.concatenate(([0], at + np.arange(bounds.size), [taken.size])).tolist()
            for batch, low in enumerate(range(0, starts.size, _WRITE_ROWS)):
                high = min(low + _WRITE_ROWS, starts.size)
                pieces = slice(cuts[batch], cuts[batch + 1])
                firsts = np.repeat(shifts[pieces], taken[pieces])
                firsts += starts[low:high]
                widths = ends[low:high] - starts[low:high]
                if widths.max() == 1:
                    # Each row one value (per-base rows with positions between): no spread to make.
                    self.values[firsts] = depths[low:high] + 0.0
                    continue
                # A long row stores one value.
                spread = np.where(widths > _RUN_BASES, 1, widths)
                for rows, within in _spread(spread):
                    within += firsts[rows]
                    self.values[within] = depths[low + rows] + 0.0

    def finish(self) -> tuple[DepthRuns, tuple[int, int]]:
        self.values.resize(self.size, refcheck=False)
        starts, ends = np.concatenate(self.starts), np.concatenate(self.ends)
        offsets = np.append(np.concatenate(self.offsets), self.size)
        return DepthRuns(starts, ends, offsets, self.values), (self.first, self.end)


def _expanded(lengths: NDArray[np.int64]) -> tuple[NDArray[np.intp], NDArray[np.int64]]:
    """``_spread`` in one batch: for lengths that count pieces, not positions."""

    spread = list(_spread(lengths))
    if not spread:
        return np.zeros(0, dtype=np.intp), np.zeros(0, dtype=np.int64)
    rows, within = zip(*spread, strict=True)
    return np.concatenate(rows), np.concatenate(within)


class _SummedBlocks:
    """One reference's rows in any order: sums in row order and counts, divided at the end unless the rows stack
    (``bed``: the sum is the value).

    The positions are cut into blocks of ``2**_BLOCK_BITS``. A block that a row
    covers in part holds a sum and a count per position, in the slot of a pool
    that the directory gives it (``blocks``, sorted, and their ``slots``); every
    row of the batch it enters with, and of each later batch, adds to its
    positions. Whole blocks that no row has covered in part are pieces: runs of
    blocks with one sum and count for all their positions (``piece_*``, in order
    and apart, none in the directory), cut where a row's whole blocks start or
    end, and handed to a block's positions when the block enters the directory.
    Each position so adds the rows that cover it in row order, the store holds a
    sum and a count per position only in the blocks rows cover in part, and a row
    to position 2^31 costs two blocks and a piece, not its positions.
    """

    def __init__(self, stacks: bool) -> None:
        self.stacks = stacks
        self.blocks: NDArray[np.int64] = np.zeros(0, dtype=np.int64)
        self.slots: NDArray[np.int64] = np.zeros(0, dtype=np.int64)
        self.sums: NDArray[np.float64] = np.zeros(0, dtype=np.float64)
        self.counts: NDArray[np.uint32 | np.uint64] = np.zeros(0, dtype=_COUNTS)
        # Piece ``p`` covers the blocks ``piece_firsts[p]`` to ``piece_ends[p] - 1``.
        self.piece_firsts: NDArray[np.int64] = np.zeros(0, dtype=np.int64)
        self.piece_ends: NDArray[np.int64] = np.zeros(0, dtype=np.int64)
        self.piece_sums: NDArray[np.float64] = np.zeros(0, dtype=np.float64)
        self.piece_counts: NDArray[np.uint32 | np.uint64] = np.zeros(0, dtype=_COUNTS)
        # The blocks below the last one rows have reached: no more can enter the directory until a row reaches
        # further, so the pool grows no larger (a store of a sum and a count per position up to the last row's end
        # holds no less).
        self.reach = 0
        self.rows = 0

    def add(self, starts: NDArray[np.int64], ends: NDArray[np.int64], depths: NDArray[np.float64]) -> None:
        self.reach = max(self.reach, ((int(ends.max()) - 1) >> _BLOCK_BITS) + 1)
        self.rows += starts.size
        if self.rows > np.iinfo(self.counts.dtype).max:
            # A position's count is at most the rows': past what a count holds, the counts widen before these rows add.
            self.counts, self.piece_counts = self.counts.astype(np.uint64), self.piece_counts.astype(np.uint64)
        # ``_WRITE_ROWS`` rows at a time: their index arrays stay small beside the store.
        for low in range(0, starts.size, _WRITE_ROWS):
            high = low + _WRITE_ROWS
            self._add(starts[low:high], ends[low:high], depths[low:high])

    def _add(self, starts: NDArray[np.int64], ends: NDArray[np.int64], depths: NDArray[np.float64]) -> None:
        bits = _BLOCK_BITS
        first_blocks, last_blocks = starts >> bits, (ends - 1) >> bits
        # A row covers the blocks ``whole_firsts`` to ``whole_ends - 1`` whole (none when the first is not below
        # the end), its first and last blocks in part otherwise: those enter the directory.
        whole_firsts = first_blocks + ((starts & ((1 << bits) - 1)) != 0)
        whole_ends = ends >> bits
        first_in_part = (whole_firsts != first_blocks) | (first_blocks >= whole_ends)
        # The directory's blocks a row touches are ``lows`` to ``highs - 1``: one lookup per row, a second for a
        # row past its first block. A row's last block in part, when it is not its first, enters too.
        lows = np.searchsorted(self.blocks, first_blocks)
        known = self._known(first_blocks, lows)
        beyond = np.flatnonzero(last_blocks != first_blocks)
        last_highs = np.searchsorted(self.blocks, last_blocks[beyond], side="right")
        known_lasts = self._known(last_blocks[beyond], last_highs - 1)
        entered = np.unique(
            np.concatenate(
                (
                    first_blocks[first_in_part & ~known],
                    last_blocks[beyond][(last_blocks[beyond] >= whole_ends[beyond]) & ~known_lasts],
                )
            )
        )
        # A row within one block touches it when it is in the directory.
        highs = lows + known
        if entered.size:
            self._enter(entered)
            # The entered blocks before a row's blocks move them along the directory; those among them join them.
            lows += np.searchsorted(entered, first_blocks)
            highs += np.searchsorted(entered, first_blocks, side="right")
            last_highs += np.searchsorted(entered, last_blocks[beyond], side="right")
        highs[beyond] = last_highs
        del known, beyond, last_highs, known_lasts, first_in_part, first_blocks, last_blocks
        self._add_to_pieces(whole_firsts, whole_ends, depths, entered)
        self._add_to_blocks(starts, ends, lows, highs, depths)

    def _known(self, blocks: NDArray[np.int64], at: NDArray[np.intp]) -> NDArray[np.bool_]:
        """Whether each of ``blocks`` is the directory's block ``at`` (any index: out of range is not)."""

        if not self.blocks.size:
            return np.zeros(blocks.size, dtype=bool)
        return (at >= 0) & (at < self.blocks.size) & (self.blocks[np.clip(at, 0, self.blocks.size - 1)] == blocks)

    def _enter(self, entered: NDArray[np.int64]) -> None:
        """Give each of ``entered`` (sorted, none in the directory) a slot, its positions the sum and count of the
        piece over it (0 where none is)."""

        bits = _BLOCK_BITS
        at = np.searchsorted(self.blocks, entered)
        slots = np.arange(self.blocks.size, self.blocks.size + entered.size, dtype=np.int64)
        size = int(slots[-1] + 1) << bits
        if size > self.sums.size:
            # Grow in place where the allocator can, as the store of values does, but not past the blocks rows have
            # reached; new slots hold 0.
            size = max(size, min(self.sums.size * 3 // 2, self.reach << bits) >> bits << bits)
            self.sums.resize(size, refcheck=False)
            self.counts.resize(size, refcheck=False)
        self.blocks, self.slots = np.insert(self.blocks, at, entered), np.insert(self.slots, at, slots)
        piece = np.searchsorted(self.piece_firsts, entered, side="right") - 1
        inside = piece >= 0
        inside[inside] = entered[inside] < self.piece_ends[piece[inside]]
        self.sums.reshape(-1, 1 << bits)[slots[inside]] = self.piece_sums[piece[inside], None]
        self.counts.reshape(-1, 1 << bits)[slots[inside]] = self.piece_counts[piece[inside], None]

    def _add_to_pieces(
        self,
        whole_firsts: NDArray[np.int64],
        whole_ends: NDArray[np.int64],
        depths: NDArray[np.float64],
        entered: NDArray[np.int64],
    ) -> None:
        """Add each row, in row order, to the pieces over its whole blocks outside the directory, cut where they
        start and end; take the blocks that ``entered`` the directory out of the pieces.

        Every piece is cut and laid out again at each call (``_WRITE_ROWS`` rows), not only those the rows touch:
        pieces lie only over whole blocks that no row covers in part, so there are at most two per row that covers
        a block whole and no more than the blocks those rows span. Such a row covers ``2**_BLOCK_BITS`` positions
        or more, which a sum per position would add one by one; a piece costs a few steps per call, shared by the
        call's rows, so the pieces stay cheaper than the positions they stand for. Per-base rows make no pieces."""

        rows = np.flatnonzero(whole_firsts < whole_ends)
        firsts, ends = whole_firsts[rows], whole_ends[rows]
        # The directory's blocks in a row's whole blocks cut them into gaps: before, between and after them.
        low = np.searchsorted(self.blocks, firsts)
        inner = np.searchsorted(self.blocks, ends) - low
        gap_rows, nth = _expanded(inner + 1)
        gap_firsts, gap_ends = firsts[gap_rows], ends[gap_rows]
        after = nth > 0
        gap_firsts[after] = self.blocks[low[gap_rows[after]] + nth[after] - 1] + 1
        before = nth < inner[gap_rows]
        gap_ends[before] = self.blocks[low[gap_rows[before]] + nth[before]]
        gaps = np.flatnonzero(gap_firsts < gap_ends)
        gap_firsts, gap_ends, gap_depths = gap_firsts[gaps], gap_ends[gaps], depths[rows[gap_rows[gaps]]]
        del firsts, ends, low, inner, gap_rows, nth, after, before, gaps
        if not gap_firsts.size and not (entered.size and self.piece_firsts.size):
            return
        # The pieces and the gaps, cut at every bound of either and around each entered block.
        cuts = np.unique(
            np.concatenate((self.piece_firsts, self.piece_ends, entered, entered + 1, gap_firsts, gap_ends))
        )
        piece = np.searchsorted(self.piece_firsts, cuts[:-1], side="right") - 1
        inside = piece >= 0
        inside[inside] = cuts[:-1][inside] < self.piece_ends[piece[inside]]
        sums = np.zeros(cuts.size - 1, dtype=np.float64)
        counts = np.zeros(cuts.size - 1, dtype=self.piece_counts.dtype)
        sums[inside], counts[inside] = self.piece_sums[piece[inside]], self.piece_counts[piece[inside]]
        # An entered block's positions took its piece's sum and count: it leaves the pieces.
        counts[np.searchsorted(cuts, entered)] = 0
        low = np.searchsorted(cuts, gap_firsts)
        one = counts.dtype.type(1)
        for gap, within in _spread(np.searchsorted(cuts, gap_ends) - low):
            np.add.at(sums, low[gap] + within, gap_depths[gap])
            np.add.at(counts, low[gap] + within, one)
        kept = np.flatnonzero(counts)
        self.piece_firsts, self.piece_ends = cuts[:-1][kept], cuts[1:][kept]
        self.piece_sums, self.piece_counts = sums[kept], counts[kept]

    def _add_to_blocks(
        self,
        starts: NDArray[np.int64],
        ends: NDArray[np.int64],
        lows: NDArray[np.intp],
        highs: NDArray[np.intp],
        depths: NDArray[np.float64],
    ) -> None:
        """Add each row, in row order, to its positions in the directory's blocks ``lows`` to ``highs - 1``."""

        bits = _BLOCK_BITS
        # A one of the counts' own type: numpy adds a Python int through its casting path, at about 50 times the
        # instructions.
        one = self.counts.dtype.type(1)
        for rows, nth in _spread(highs - lows):
            at = lows[rows] + nth
            block_starts = self.blocks[at] << bits
            firsts = np.maximum(starts[rows], block_starts)
            slot_firsts = (self.slots[at] << bits) + (firsts - block_starts)
            lengths = np.minimum(ends[rows] - block_starts, 1 << bits) - (firsts - block_starts)
            for taken, within in _spread(lengths):
                index = slot_firsts[taken] + within
                np.add.at(self.sums, index, depths[rows[taken]])
                np.add.at(self.counts, index, one)

    def finish(self) -> tuple[DepthRuns, tuple[int, int]]:
        bits = _BLOCK_BITS
        used = self.blocks.size << bits
        counts = self.counts[:used].reshape(-1, 1 << bits)
        piece_values = self.piece_sums if self.stacks else self.piece_sums / self.piece_counts
        stored = _JoinedRows(_StoredRuns())
        # The blocks ``_SPREAD_BASES`` positions at a time, each batch with the pieces before its last block.
        per = max(_SPREAD_BASES >> bits, 1)
        piece_bounds = np.searchsorted(self.piece_firsts, self.blocks[per::per])
        piece_lows = np.append(0, piece_bounds)
        piece_highs = np.append(piece_bounds, self.piece_firsts.size)
        for batch, (piece_low, piece_high) in enumerate(zip(piece_lows.tolist(), piece_highs.tolist())):
            blocks, slots = self.blocks[batch * per : (batch + 1) * per], self.slots[batch * per : (batch + 1) * per]
            # The positions rows reached, in position order, found once: only their sums and counts are read (and
            # their means divided), however few of a block's positions they are.
            present = np.flatnonzero(counts[slots])
            rows = present >> bits
            present &= (1 << bits) - 1
            at = slots[rows] << bits
            at += present
            positions = blocks[rows] << bits
            positions += present
            del rows, present
            values = self.sums[at]
            if not self.stacks:
                values /= self.counts[at]
            del at
            piece_starts = self.piece_firsts[piece_low:piece_high] << bits
            at = np.searchsorted(positions, piece_starts)
            starts = np.insert(positions, at, piece_starts)
            ends = np.insert(positions + 1, at, self.piece_ends[piece_low:piece_high] << bits)
            values = np.insert(values, at, piece_values[piece_low:piece_high])
            del positions, at, piece_starts
            # ``_WRITE_ROWS`` rows at a time: the joins and index arrays made for them stay small beside the pool.
            for low in range(0, starts.size, _WRITE_ROWS):
                high = low + _WRITE_ROWS
                stored.add(starts[low:high], ends[low:high], values[low:high])
        return stored.finish()


class _JoinedRows:
    """Rows in position order, given to a store with each run of equal values over adjacent positions longer
    than ``_RUN_BASES`` as one row: what the store keeps as one value (``_StoredRuns``) arrives as one row,
    however the positions came (a block's per position, a piece's as one row). Shorter runs keep their rows; the
    store keeps a value per position of those either way."""

    def __init__(self, stored: _StoredRuns) -> None:
        self.stored = stored
        # The last run, held until a row that does not continue it: as one row.
        self.held: tuple[NDArray[np.int64], NDArray[np.int64], NDArray[np.float64]] = (
            np.zeros(0, dtype=np.int64),
            np.zeros(0, dtype=np.int64),
            np.zeros(0, dtype=np.float64),
        )

    def add(self, starts: NDArray[np.int64], ends: NDArray[np.int64], values: NDArray[np.float64]) -> None:
        starts, ends, values = (np.concatenate((held, new)) for held, new in zip(self.held, (starts, ends, values)))
        if not starts.size:
            return
        heads = np.ones(starts.size, dtype=bool)
        np.not_equal(starts[1:], ends[:-1], out=heads[1:])
        heads[1:] |= values[1:] != values[:-1]
        firsts = np.flatnonzero(heads)
        last = int(firsts[-1])
        self.held = (starts[last : last + 1], ends[-1:], values[-1:])
        starts, ends, values, heads, firsts = starts[:last], ends[:last], values[:last], heads[:last], firsts[:-1]
        self._store(starts, ends, values, heads, firsts)

    def _store(
        self,
        starts: NDArray[np.int64],
        ends: NDArray[np.int64],
        values: NDArray[np.float64],
        heads: NDArray[np.bool_],
        firsts: NDArray[np.intp],
    ) -> None:
        if not starts.size:
            return
        lasts = np.append(firsts[1:] - 1, starts.size - 1)
        joined = ends[lasts] - starts[firsts] > _RUN_BASES
        ends[firsts[joined]] = ends[lasts[joined]]
        # The rows after the first of a joined run go.
        kept = heads | ~np.repeat(joined, np.diff(np.append(firsts, starts.size)).astype(np.intp))
        self.stored.add(starts[kept], ends[kept], values[kept])

    def finish(self) -> tuple[DepthRuns, tuple[int, int]]:
        starts, ends, values = self.held
        self._store(starts, ends, values, np.ones(starts.size, dtype=bool), np.zeros(starts.size, dtype=np.intp))
        return self.stored.finish()


def _reference_rows(
    chunk: DataFrame,
) -> Iterator[tuple[str, NDArray[np.int64], NDArray[np.int64], NDArray[np.float64]]]:
    """The rows of each reference in a chunk as 0-based starts, exclusive ends and depths (a per-base row covers
    its position alone), references in the order of their first row."""

    names = chunk["reference_name"]
    if "position" in chunk:
        ends = chunk["position"].to_numpy(dtype=np.int64)
        starts = ends - 1
    else:
        starts = chunk["start"].to_numpy(dtype=np.int64)
        ends = chunk["end"].to_numpy(dtype=np.int64)
    depths = chunk["depth"].to_numpy(dtype=np.float64)
    references = [str(name) for name in names.unique()]
    if len(references) == 1:
        yield references[0], starts, ends, depths
        return
    for reference in references:
        mask = (names == reference).to_numpy(dtype=bool)
        yield reference, starts[mask], ends[mask], depths[mask]


def _coverage(references: Mapping[str, tuple[DepthRuns, tuple[int, int]]]) -> DepthCoverage:
    for runs, _extent in references.values():
        for array in (runs.starts, runs.ends, runs.offsets, runs.values):
            array.flags.writeable = False
    return DepthCoverage(
        {name: runs for name, (runs, _extent) in references.items()},
        {name: extent for name, (_runs, extent) in references.items()},
    )


def _store_rows(stored: dict[str, _StoredRuns], chunk: DataFrame) -> bool:
    """Store a chunk's rows; False once a reference's rows go back or overlap. A function of its own: no array
    made from a chunk outlives it while the next chunk is read."""

    return all(
        stored.setdefault(reference, _StoredRuns()).add(starts, ends, depths)
        for reference, starts, ends, depths in _reference_rows(chunk)
    )


def _sum_rows(summed: dict[str, _SummedBlocks], chunk: DataFrame, stacks: bool) -> None:
    for reference, starts, ends, depths in _reference_rows(chunk):
        summed.setdefault(reference, _SummedBlocks(stacks)).add(starts, ends, depths)


def _rows_coverage(read: Callable[[], Generator[DataFrame, None, None]], *, stacks: bool = False) -> DepthCoverage:
    """The coverage of the depth rows ``read`` gives: stored while each reference's rows come in increasing
    positions without overlapping, else read again from the first row and summed (``_SummedBlocks``). Not summed
    from what was stored: the store writes 0 between rows, which would count as a row of depth 0."""

    stored: dict[str, _StoredRuns] = {}
    chunks = read()
    try:
        if all(_store_rows(stored, chunk) for chunk in chunks):
            return _coverage({name: runs.finish() for name, runs in stored.items()})
    finally:
        chunks.close()
    stored.clear()
    summed: dict[str, _SummedBlocks] = {}
    chunks = read()
    try:
        for chunk in chunks:
            _sum_rows(summed, chunk, stacks)
    finally:
        chunks.close()
    return _coverage({name: runs.finish() for name, runs in summed.items()})


def _named_rows(chunk: DataFrame) -> DataFrame:
    """A chunk of rows with its reference names: a file without them names its one reference ``""``."""

    if "reference_name" not in chunk:
        codes = np.zeros(len(chunk), dtype=np.int8)
        chunk.insert(0, "reference_name", pd.Categorical.from_codes(codes, categories=[_UNNAMED_REFERENCE]))
    return chunk


def _interval_bases(rows: DataFrame) -> Iterator[DataFrame]:
    """The per-base rows of bedGraph or BED rows: bases ``start + 1`` to ``end`` of a row take its value.

    The bases are spread in row order, ``_SPREAD_BASES`` at a time, so a long row
    spans several chunks and each chunk stays small.
    """

    names = rows["reference_name"]
    codes = names.cat.codes.to_numpy()
    values = rows["depth"].to_numpy(dtype=np.float64)
    starts = rows["start"].to_numpy(dtype=np.int64)
    for row_of_base, within in _spread(rows["end"].to_numpy(dtype=np.int64) - starts):
        within += starts[row_of_base] + 1
        yield DataFrame(
            {
                "reference_name": pd.Categorical.from_codes(codes[row_of_base], dtype=names.dtype),
                "position": within,
                "depth": values[row_of_base],
            },
            copy=False,
        )


def _intervals_overlap_or_go_back(rows: DataFrame, last_ends: dict[str, int]) -> bool:
    """Whether a reference's bedGraph rows overlap or go back, in these rows or after the earlier ones.

    ``last_ends`` holds each reference's last end so far and is updated. Rows of
    a reference must come in increasing order without overlapping, as
    ``bedtools genomecov`` writes them and ``bedGraphToBigWig`` requires: then
    no base is named twice. No rows (a file without any) neither overlap nor go back.
    """

    if rows.empty:
        return False
    names = rows["reference_name"]
    order = np.argsort(names.cat.codes.to_numpy(), kind="stable")
    codes = names.cat.codes.to_numpy()[order]
    starts = rows["start"].to_numpy(dtype=np.int64)[order]
    ends = rows["end"].to_numpy(dtype=np.int64)[order]
    same_reference = codes[1:] == codes[:-1]
    failed = bool((same_reference & (starts[1:] < ends[:-1])).any())
    firsts = np.flatnonzero(np.concatenate(([True], ~same_reference)))
    lasts = np.flatnonzero(np.concatenate((~same_reference, [True])))
    for first, last in zip(firsts.tolist(), lasts.tolist()):
        name = str(names.cat.categories[codes[first]])
        failed = failed or int(starts[first]) < last_ends.get(name, 0)
        last_ends[name] = int(ends[last])
    return failed


def _scored_rows(chunk: DataFrame) -> DataFrame:
    """BED rows with their values: the score, else 1 (no score column, or ``.`` for none)."""

    if "depth" not in chunk:
        chunk["depth"] = 1.0
    else:
        chunk["depth"] = chunk["depth"].fillna(1.0)
    return chunk


def _depth_chunks(resolved_path: str, file_format: DepthFileFormat = "auto") -> Generator[DataFrame, None, None]:
    """The rows of one depth file in file order, a chunk at a time, each one valid: per-base rows (``position``)
    or interval rows (``start`` and ``end``, not spread).

    A file with an invalid row raises once it is read to the end, so a value
    that does not parse anywhere in it is reported first, and then the first
    failed check in the order of ``_DEPTH_CHECKS``, as for the whole table.
    """

    depth_path = Path(resolved_path)
    form = _depth_form(depth_path, file_format)
    failed: set[str] = set()
    last_ends: dict[str, int] = {}
    # The rows read once the chunk being read is read: where a value pandas cannot read was met, at the latest.
    reached = 0
    try:
        try:
            with open_input_text(depth_path, encoding="utf-8") as handle, _read_rows(
                handle, form, form.read_columns
            ) as reader:
                while True:
                    reached += _CHUNK_ROWS
                    # pandas casts a number column that is not whole (1e30, -1e400) to int64 before it raises the
                    # ValueError reported below: the cast's numpy warning would print beside that report.
                    with np.errstate(invalid="ignore"):
                        read = next(reader, None)
                    if read is None:
                        break
                    if any(read[column].dtype != np.int64 for column in _COORDINATES if column in read):
                        # A coordinate past int64's largest, which pandas before 3.1 reads as uint64 and 3.1
                        # refuses: refused below either way.
                        raise OverflowError
                    chunk = _named_rows(_scored_rows(read) if form.stacks else read)
                    failed.update(_failed_depth_checks(chunk))
                    if (
                        not failed
                        and "start" in chunk
                        and not form.stacks
                        and _intervals_overlap_or_go_back(chunk, last_ends)
                    ):
                        failed.add("INTERVAL")
                    if not failed:
                        yield chunk
        except _READ_ERRORS:
            # Before ValueError: a UnicodeDecodeError is one.
            raise
        except (OverflowError, ValueError) as exc:
            # A value pandas cannot read: each coordinate column that holds one, by name; else as pandas words it.
            held = _coordinates_not_held(depth_path, form, reached)
            reason = _not_positions(held) if held else str(exc)
            raise _unreadable_values(resolved_path, reason) from exc
    except _READ_ERRORS as exc:
        raise _unreadable(resolved_path, exc) from exc
    _raise_first_failed_check(failed, bed=form.stacks)


def _read_rows(
    handle: TextIO, form: _DepthForm, columns: tuple[str, ...], rows: int | None = None
) -> TextFileReader:
    """pandas' reader of the columns ``columns`` of ``form`` from ``handle``, each as its ``_COLUMN_DTYPES`` type,
    ``_CHUNK_ROWS`` rows at a time up to ``rows`` (all when None)."""

    # A BED score of ``.`` is no score; nothing else reads as missing there but an empty reference name.
    missing = {"keep_default_na": False, "na_values": {"reference_name": [""], "depth": ["."]}} if form.stacks else {}
    return pd.read_csv(
        handle,
        sep="\t",
        header=None,
        names=list(columns),
        usecols=[index for index, column in enumerate(form.columns) if column in columns],
        skiprows=form.skiprows,
        dtype={column: _COLUMN_DTYPES[column] for column in columns},
        chunksize=_CHUNK_ROWS,
        nrows=rows,
        **missing,
        **EXACT_FLOAT_READ_OPTIONS,
    )


def _coordinates_not_held(path: Path, form: _DepthForm, rows: int) -> list[str]:
    """The coordinate columns of ``form`` that hold, in the first ``rows`` rows, a value the reader cannot hold as a
    position (``_POSITION_RANGE``).

    Each column is read alone, so the columns named depend neither on the order in which pandas converts a row's
    columns (it stops at the first it cannot read) nor on the pandas version (before 3.1 it reads a value past
    int64's largest as uint64, 3.1 refuses it). Only a refusal reads the file again, and no further than ``rows``.
    """

    return [
        column for column in form.read_columns if column in _COORDINATES and not _holds_positions(path, form, column, rows)
    ]


def _holds_positions(path: Path, form: _DepthForm, column: str, rows: int) -> bool:
    """Whether the reader can hold every value of ``column`` in the first ``rows`` rows as a position."""

    try:
        with (
            open_input_text(path, encoding="utf-8") as handle,
            _read_rows(handle, form, (column,), rows) as reader,
            np.errstate(invalid="ignore"),
        ):
            return all(read[column].dtype == np.int64 for read in reader)
    except _READ_ERRORS:
        raise
    except pd.errors.ParserError:
        # Rows pandas cannot split into columns (an unclosed quote): no value of this column.
        return True
    except (OverflowError, ValueError):
        return False


def _not_positions(columns: list[str]) -> str:
    """Why ``columns`` cannot be read: each of them holds a value out of ``_POSITION_RANGE``."""

    named = [f"column {column!r}" for column in columns]
    held = f"{' and '.join(named)} each hold" if len(named) > 1 else f"{named[0]} holds"
    return f"{held} a value that is not {_POSITION_RANGE}"


def _unreadable_values(path: str, reason: str) -> FileParseError:
    return FileParseError(
        "Unable to parse depth file '{file}': {reason}", path, reason=reason, diagnostic=_invalid_depth("DEPTH_VALUES")
    )


def _parse_depth_file(resolved_path: str, file_format: DepthFileFormat = "auto") -> DepthCoverage:
    """Parse and validate one depth file into its coverage (see ``parse_depth_tsv``): a ``bed`` file's rows stack
    (the sum is the value)."""

    return _rows_coverage(lambda: _depth_chunks(resolved_path, file_format), stacks=file_format == "bed")


def clear_depth_tsv_cache() -> None:
    """Clear the process-local cache of parsed depth files used by renders."""

    _read_depth_tsv_cached.cache_clear()


def parse_depth_tsv(path: str, file_format: DepthFileFormat = "auto") -> DepthCoverage:
    """Parse one depth file, read in ``file_format``, without the process cache of renders.

    The Worker's decoded-resource layer owns the coverage it returns and shares
    it, read-only, with every record and render.
    """

    file_format = checked_depth_file_format(file_format)
    resolved_path, _mtime_ns, _size = _depth_tsv_cache_key(path)
    with _refused_by(path):
        return _parse_depth_file(resolved_path, file_format)


def read_cached_depth_coverage(path: str, file_format: DepthFileFormat = "auto") -> DepthCoverage:
    """The process cache's coverage of one file read in ``file_format`` (CLI and Python API renders), shared
    read-only."""

    file_format = checked_depth_file_format(file_format)
    resolved_path, mtime_ns, size = _depth_tsv_cache_key(path)
    with _refused_by(path):
        return _read_depth_tsv_cached(resolved_path, mtime_ns, size, file_format)


def read_depth_tsv(path: str, file_format: DepthFileFormat = "auto") -> DataFrame:
    """Read a depth file as a table of its per-base rows: reference name, 1-based position, depth.

    The file is in any form of this module, read by its column count or in
    ``file_format``: two columns (position, value),
    three (reference, position, value) or four or more (bedGraph, whose rows
    give one row per base they cover; a BED file's rows give one row per base
    each covers). Headerless files are expected; comment,
    track and browser lines before the rows are skipped, and a single header
    line is tolerated when one of its number fields is non-numeric. Reference
    names are a ``string`` column. Each call reads the file and returns a new
    table.
    """

    file_format = checked_depth_file_format(file_format)
    resolved_path, _mtime_ns, _size = _depth_tsv_cache_key(path)
    with _refused_by(path):
        chunks = [
            spread
            for chunk in _depth_chunks(resolved_path, file_format)
            for spread in ([chunk] if "position" in chunk else _interval_bases(chunk))
        ]
    table = (
        pd.concat(chunks, ignore_index=True)
        if chunks
        else pd.DataFrame({column: pd.Series(dtype=_COLUMN_DTYPES[column]) for column in DEPTH_COLUMNS})
    )
    table["reference_name"] = table["reference_name"].astype("string")
    return table


def _table_coverage(depth_table: DataFrame) -> DepthCoverage:
    """The coverage of an API table: its depth columns, by name or the first three, made numeric."""

    if set(DEPTH_COLUMNS).issubset(depth_table.columns):
        normalized = depth_table.loc[:, DEPTH_COLUMNS].copy()
    elif len(depth_table.columns) >= 3:
        normalized = depth_table.iloc[:, [0, 1, 2]].copy()
        normalized.columns = DEPTH_COLUMNS
    else:
        raise ValidationError(
            "Depth table must contain at least 3 columns.",
            diagnostic={"code": "TABLE_INVALID", "reason": "THREE_COLUMNS"},
        )

    normalized["reference_name"] = normalized["reference_name"].astype("string")
    try:
        normalized["position"] = pd.to_numeric(normalized["position"], errors="raise").astype("int64")
        normalized["depth"] = pd.to_numeric(normalized["depth"], errors="raise").astype("float64")
    except (TypeError, ValueError) as exc:
        raise ValidationError(
            "Depth table positions and values must be numeric.",
            diagnostic=_invalid_depth("DEPTH_VALUES"),
        ) from exc
    _raise_first_failed_check(_failed_depth_checks(normalized))
    return _rows_coverage(lambda: (chunk for chunk in (normalized,)))


# The checks of depth rows in the order a failure is reported: reason, message, and whether rows fail it.
_DEPTH_CHECKS: tuple[tuple[str, str, Callable[[DataFrame], bool]], ...] = (
    (
        "REFERENCE_REQUIRED",
        "Depth table contains missing reference names.",
        lambda rows: bool(rows["reference_name"].isna().any()),
    ),
    (
        "POSITIVE_INTEGER",
        "Depth positions must be 1-based positive integers.",
        lambda rows: "position" in rows and bool((rows["position"] <= 0).any()),
    ),
    (
        "INTERVAL",
        "Depth rows of four or more columns are bedGraph rows (reference, 0-based start, end, value): "
        "each start must be 0 or more and each end greater than its start, and the rows of a reference must "
        "come in increasing order without overlapping (sort -k1,1 -k2,2n). A samtools depth file of several "
        "samples has one value column per sample: keep the reference, position and one sample's column, or "
        "write it with samtools depth -H, whose header line marks its rows.",
        lambda rows: "start" in rows and bool(((rows["start"] < 0) | (rows["end"] <= rows["start"])).any()),
    ),
    (
        "FINITE",
        "Depth values must be finite numbers.",
        lambda rows: not bool(np.isfinite(rows["depth"].to_numpy(dtype=np.float64)).all()),
    ),
)


def _failed_depth_checks(rows: DataFrame) -> set[str]:
    return {reason for reason, _message, fails in _DEPTH_CHECKS if fails(rows)}


# The interval check of a BED file's rows (``bed``), which are features, not bedGraph's runs.
_BED_INTERVAL = (
    "BED_INTERVAL",
    "BED rows are a reference name, a 0-based start of 0 or more and an end greater than the start, then an "
    "optional name and score.",
)


def _raise_first_failed_check(failed: set[str], *, bed: bool = False) -> None:
    for reason, message, _fails in _DEPTH_CHECKS:
        if reason in failed:
            if bed and reason == "INTERVAL":
                reason, message = _BED_INTERVAL
            raise ValidationError(message, diagnostic=_invalid_depth(reason))


# The API tables a run converted, by the table object, with the table they hold (so its id names it the whole run).
_RUN_TABLE_COVERAGES: ContextVar[dict[int, tuple[DataFrame, DepthCoverage]] | None] = ContextVar(
    "gbdraw_run_table_coverages", default=None
)


@contextmanager
def depth_tables_converted_once() -> Iterator[None]:
    """Within it, ``depth_coverage`` converts each API table once and hands every later reader that coverage: a run
    (its figures, label fit passes and summary) or a call that reads several cells of one table. Within an outer one,
    the outer's conversions are shared. A table is not changed during a run; the next run converts it again."""

    if _RUN_TABLE_COVERAGES.get() is not None:
        yield
        return
    token = _RUN_TABLE_COVERAGES.set({})
    try:
        yield
    finally:
        _RUN_TABLE_COVERAGES.reset(token)


def depth_coverage(depth_table: DepthCoverage | DataFrame) -> DepthCoverage:
    """The coverage of a parsed depth file (as it is) or of an API table (``_table_coverage``; once per table within
    ``depth_tables_converted_once``)."""

    if isinstance(depth_table, DepthCoverage):
        return depth_table
    converted = _RUN_TABLE_COVERAGES.get()
    if converted is None:
        return _table_coverage(depth_table)
    held = converted.get(id(depth_table))
    if held is None:
        held = converted[id(depth_table)] = (depth_table, _table_coverage(depth_table))
    return held[1]


def record_depth_reference(record_id: str, coverage: DepthCoverage, input_record_ids: Iterable[str]) -> str | None:
    """The reference of the depth rows record ``record_id`` draws, or None when the rows hold none of it.

    A record draws the rows of its own ID. A record the rows do not name has none when they name another record of
    the input (``input_record_ids``: every record of the input files, drawn or not): a file given for every record
    covers only some of them, and a record never draws another's rows, whichever records are drawn. Otherwise it
    draws the file's only reference (a reference named otherwise than the record), and a file of several references,
    none of them a record of the input, is refused. A file without rows is refused for that.
    """

    references = list(coverage.depths)
    if not references:
        raise ValidationError("The depth file has no depth rows.", diagnostic=_invalid_depth("NO_ROWS"))
    if record_id in coverage.depths:
        return record_id
    input_ids = set(input_record_ids)
    if any(reference in input_ids for reference in references):
        return None
    if len(references) == 1:
        return references[0]
    raise ValidationError(
        "Depth file references do not match record "
        f"'{record_id}'. Available references: {', '.join(references)}",
        diagnostic=_invalid_depth("REFERENCE_MISMATCH"),
    )


def _counted_runs(windows: SlidingWindows, record_length: int, extent: tuple[int, int]) -> list[list[int]]:
    """The local positions ``[start, stop)`` a window's value reads (D-64), as merged runs in local order.

    Every base of the molecule the record draws counts; a base past the drawn record or crop counts only within
    ``extent``, the first to the last position the depth rows of the record name. A position inside both that
    the rows leave out adds 0 to the sum and still counts. A file of the drawn region alone then reads no flank,
    and a file of the whole record reads the true flanks.
    """

    source = windows.source
    first, last = extent
    if source.step > 0:
        extent_indexes = (first - source.base, last - source.base)
    else:
        extent_indexes = (source.base - last, source.base - first)

    def local_run(piece: SourcePiece, low: int, high: int) -> tuple[int, int]:
        """The local positions ``[start, stop)`` of ``piece`` whose source indexes lie in ``low .. high``."""
        if piece.direction > 0:
            start, stop = piece.local + low - piece.index, piece.local + high - piece.index + 1
        else:
            start, stop = piece.local + piece.index - high, piece.local + piece.index - low + 1
        return max(start, piece.local), min(stop, piece.local + piece.length)

    # The source indexes of the drawn bases, and those the depth rows cover.
    known = [extent_indexes]
    for piece in windows.pieces:
        start, stop = max(piece.local, 0), min(piece.local + piece.length, record_length)
        if start < stop:
            ends = (piece.index + piece.direction * (start - piece.local), piece.index + piece.direction * (stop - 1 - piece.local))
            known.append((min(ends), max(ends)))
    counted = [(0, record_length)]
    for piece in windows.pieces:
        for low, high in known:
            start, stop = local_run(piece, low, high)
            if start < stop:
                counted.append((start, stop))
    counted.sort()
    merged: list[list[int]] = []
    for start, stop in counted:
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], stop)
        else:
            merged.append([start, stop])
    return merged


def _window_bases_read(windows: SlidingWindows, counted: list[list[int]]) -> NDArray[np.int64]:
    """How many bases each window's mean is over: its bases in the ``counted`` runs (``_counted_runs``)."""

    bases = np.zeros(windows.starts.size, dtype=np.int64)
    for start, stop in counted:
        bases += np.clip(np.minimum(windows.ends, stop) - np.maximum(windows.starts, start), 0, None)
    return bases


@dataclass(frozen=True)
class _ShownPiece:
    """A run of local positions the windows read: local position ``local + k`` reads the 0-based source position
    ``first + direction * k``, for ``k`` below ``count``."""

    local: int
    first: int
    count: int
    direction: int

    def read(self, depths: DepthRuns, offset: int, out: NDArray[np.generic]) -> None:
        """Write the depths of local positions ``local + offset`` onwards into ``out``."""

        if self.direction > 0:
            depths.read(self.first + offset, out)
        else:
            depths.read(self.first - offset - int(out.size) + 1, out[::-1])


def _shown_pieces(windows: SlidingWindows, depths: DepthRuns) -> list[_ShownPiece]:
    """The per-base depths the windows read, in local order: for each source piece, the local positions it reads
    and their source positions, backwards when the record reads its source backwards (a reverse complement).
    Positions past the last one the depth file names, or before position 1, are left out (they read 0)."""

    source = windows.source
    available = depths.end
    pieces: list[_ShownPiece] = []
    for piece in windows.pieces:
        # Local position piece.local + k reads source coordinate first + run_step * k.
        first = source.base + source.step * piece.index
        run_step = source.step * piece.direction
        if run_step > 0:
            skip, keep = max(0, 1 - first), min(piece.length, available - first + 1)
        else:
            skip, keep = max(0, first - available), min(piece.length, first)
        if skip >= keep:
            continue
        coordinate = first + run_step * skip
        pieces.append(_ShownPiece(piece.local + skip, coordinate - 1, keep - skip, 1 if run_step > 0 else -1))
    return pieces


def _window_depth_maxima(windows: SlidingWindows, depths: DepthRuns, counted: list[list[int]]) -> NDArray[np.float64]:
    """The largest per-base depth of each window among the bases its mean counts (``counted``): a counted base the
    file leaves out is 0 (D-24).

    The depths are laid out along the local axis in their own dtype, a base no window counts at the dtype's least
    value; each window is a run of the elementary intervals between window bounds, whose maxima are reduced once
    and then combined two overlapping power-of-two runs at a time (a sparse table), so no window reads its bases
    again. Every index array is ``np.intp``: Pyodide's NumPy is 32-bit.
    """

    starts, ends = windows.starts, windows.ends
    # The local axis the pieces map (``sliding_windows``); the counted runs lie on it.
    low = min(int(starts.min()), 0)
    high = max(int(ends.max()), max((stop for _start, stop in counted), default=0))
    dtype = depths.values.dtype
    values = np.zeros(high - low, dtype=dtype)
    for shown in _shown_pieces(windows, depths):
        shown.read(depths, 0, values[shown.local - low : shown.local - low + shown.count])
    # The bases no window counts, marked as such: inverting a mark of the counted ones would hold a second mask.
    unread = np.ones(high - low, dtype=bool)
    for start, stop in counted:
        unread[start - low : stop - low] = False
    values[unread] = np.iinfo(dtype).min if dtype.kind in "iu" else -np.inf
    del unread
    bounds, bound_of = np.unique(np.concatenate((starts, ends)) - low, return_inverse=True)
    bounds = bounds.astype(np.intp)
    level = [np.maximum.reduceat(values[: int(bounds[-1])], bounds[:-1])]
    first_interval, last_interval = bound_of[: starts.size].astype(np.intp), bound_of[starts.size :].astype(np.intp)
    spans = last_interval - first_interval
    widest = int(spans.max())
    while (1 << len(level)) <= widest:
        half = 1 << (len(level) - 1)
        level.append(np.maximum(level[-1][:-half], level[-1][half:]))
    powers = np.floor(np.log2(np.maximum(spans, 1))).astype(np.intp)
    maxima = np.empty(starts.size, dtype=np.float64)
    for power in np.unique(powers).tolist():
        rows = np.flatnonzero(powers == power)
        table = level[power]
        maxima[rows] = np.maximum(table[first_interval[rows]], table[last_interval[rows] - (1 << power)])
    return maxima


def _window_depth_sums(windows: SlidingWindows, depths: DepthRuns) -> NDArray[np.float64]:
    """The depth summed over each window ``windows.starts[i] .. windows.ends[i] - 1`` of the record's local axis.

    Each source piece of the windows (:func:`gbdraw.analysis.windows.sliding_windows`) reads source coordinates
    in a run, backwards when the record reads its source backwards (a reverse complement); positions the depth
    file does not hold add 0. Each sum is ``prefix[end] - prefix[start]`` of the running float64 sums of the
    per-base depths along the local axis. The running sums are kept only at window bounds: the bases are summed
    one chunk of ``_SUM_CHUNK_BASES`` at a time, each chunk carrying on from the last sum of the one before, so
    every sum is the same chain of additions as one pass along the axis.
    """

    starts, ends = windows.starts, windows.ends
    bounds, bound_of = np.unique(np.concatenate((starts, ends)), return_inverse=True)
    prefix = np.zeros(bounds.size, dtype=np.float64)
    pieces = _shown_pieces(windows, depths)
    carry = np.float64(0.0)
    covered = int(bounds[0])
    # The first base starts the chain (adding 0.0 would turn a -0.0 depth into 0.0).
    summed = False
    for shown in pieces:
        low = shown.local
        # Bounds between the last shown base and this piece hold the running sum so far.
        prefix[np.searchsorted(bounds, covered, side="right") : np.searchsorted(bounds, low, side="right")] = carry
        # prefix[low + 1 + i] is the running sum up to the piece's base i.
        buffer = np.empty(min(_SUM_CHUNK_BASES, shown.count), dtype=np.float64)
        for offset in range(0, shown.count, buffer.size):
            sums = buffer[: min(buffer.size, shown.count - offset)]
            shown.read(depths, offset, sums)
            if summed:
                sums[0] += carry
            summed = True
            np.cumsum(sums, out=sums)
            carry = sums[-1]
            chunk_first = low + 1 + offset
            inside = slice(*np.searchsorted(bounds, (chunk_first, chunk_first + sums.size)))
            prefix[inside] = sums[bounds[inside] - chunk_first]
        covered = low + shown.count
    # Past the last shown base the running sum stays at its total.
    if pieces:
        prefix[np.searchsorted(bounds, covered, side="right") :] = carry
    return prefix[bound_of[starts.size :]] - prefix[bound_of[: starts.size]]


# The fields of the global depth range: a bound a series does not set comes from them.
DEPTH_RANGE_FIELDS = ("min_depth", "max_depth")


def check_depth_range(
    min_depth: float | None,
    max_depth: float | None,
    *,
    log_scale: bool,
    fields: tuple[str, str] = DEPTH_RANGE_FIELDS,
) -> None:
    """A value range may be negative, except on a log-scaled axis (which draws only values of 0 or more); its
    minimum is at most its maximum. Every surface's depth range (CLI, API, request, one series') meets this rule.

    ``fields`` names where each bound came from (a series' own ``min_value``/``max_value``, else the global
    ``min_depth``/``max_depth``); a minimum above the maximum names the series' bound when one is."""

    if min_depth is not None and max_depth is not None and min_depth > max_depth:
        field = fields[1] if fields[0] in DEPTH_RANGE_FIELDS and fields[1] not in DEPTH_RANGE_FIELDS else fields[0]
        raise ValidationError(
            f"{fields[0]} must be <= {fields[1]}; got {min_depth:g} and {max_depth:g}.",
            diagnostic={"code": "INPUT_INVALID", "field": field, "reason": "ORDER"},
        )
    for name, bound in zip(fields, (min_depth, max_depth)):
        if log_scale and bound is not None and bound < 0:
            raise ValidationError(
                f"A log-scaled depth range must not be negative; got {name}={bound:g}.",
                diagnostic={"code": "INPUT_INVALID", "field": name, "reason": "LOG_SCALE_NEGATIVE"},
            )


def _refuse_negative_values(depths: DepthRuns) -> None:
    """Refuse depths of which one is negative: a log-scaled axis draws only values of 0 or more."""

    values = depths.values
    if values.dtype.kind != "u" and values.size and float(values.min()) < 0:
        raise ValidationError(
            "A log-scaled depth axis draws only values of 0 or more; this series has values below 0. Turn off the "
            "depth log scale to draw them.",
            diagnostic=_invalid_depth("LOG_SCALE_NEGATIVE"),
        )


def depth_df(
    record: SeqRecord,
    depth_table: DepthCoverage | DataFrame,
    window: int,
    step: int,
    *,
    circular: bool,
    min_depth: float | None = None,
    max_depth: float | None = None,
    agg: DepthAggregation = DEFAULT_DEPTH_AGGREGATION,
    log_scale: bool = False,
) -> DataFrame:
    """The value of each sliding window of a record (``agg``: the mean depth, the largest or the sum): one row per
    sample.

    ``depth_table`` is a parsed file or a table of rows (an API table, which is
    converted here). Positions are 1-based source coordinates of the named
    record; the record coordinate map maps them to local positions, flipped for
    a reverse complement. The samples (``position``, 0-based local) and their
    windows are those of :func:`gbdraw.analysis.windows.sliding_windows`, centred
    on the sample; ``circular`` says whether the molecule is circular. A crop
    reads its flanking positions of the source where the depth rows cover them;
    a mean is over the bases a window reads (``_counted_runs``), the largest
    value is among the same bases (a base the rows leave out is 0) and the sum
    is over every base the window reads; each value is clipped to
    ``min_depth``..``max_depth``. A ``log_scale`` track refuses a negative
    value of the record's reference. Where a value is drawn on the track,
    linear or log scaled, is the drawers' (``_prepare_depth_plot_dataframe``).
    The record draws the rows of ``record_depth_reference`` with itself as the input; which records of a figure have
    no rows in a file shared by several (and so no cell) is the depth tracks' (``depth_tracks``).
    """

    if window <= 0:
        raise ValidationError("window must be > 0.")
    if step <= 0:
        raise ValidationError("step must be > 0.")
    if agg not in DEPTH_AGGREGATIONS:
        raise ValidationError(f"Depth agg must be one of {', '.join(DEPTH_AGGREGATIONS)}; got {agg!r}.")
    check_depth_range(min_depth, max_depth, log_scale=log_scale)

    coverage_source = depth_coverage(depth_table)
    record_len = len(record.seq)
    if record_len <= 0:
        return pd.DataFrame(columns=["position", "depth"])

    windows = sliding_windows(record, int(window), int(step), circular=circular)
    record_id = str(record.id)
    # A record that is its own input: its rows, else the file's only reference (never None then).
    reference = record_depth_reference(record_id, coverage_source, (record_id,))
    assert reference is not None
    depths = coverage_source.depths[reference]
    if log_scale:
        _refuse_negative_values(depths)
    counted = _counted_runs(windows, record_len, coverage_source.extents[reference])
    if agg == "max":
        means = _window_depth_maxima(windows, depths, counted)
    elif agg == "sum":
        means = _window_depth_sums(windows, depths)
    else:
        means = _window_depth_sums(windows, depths) / _window_bases_read(windows, counted)

    if min_depth is not None or max_depth is not None:
        lower = float(min_depth) if min_depth is not None else None
        upper = float(max_depth) if max_depth is not None else None
        means = np.clip(means, lower, upper)

    return pd.DataFrame(
        {
            "position": windows.samples,
            "depth": means,
        }
    )


__all__ = [
    "DEFAULT_DEPTH_AGGREGATION",
    "DEPTH_AGGREGATIONS",
    "DEPTH_COLUMNS",
    "DEPTH_FILE_FORMATS",
    "DEPTH_FILE_NAME_FORMATS",
    "DEPTH_RANGE_FIELDS",
    "DepthAggregation",
    "DepthCoverage",
    "DepthFileFormat",
    "DepthRuns",
    "check_depth_range",
    "checked_depth_file_format",
    "clear_depth_tsv_cache",
    "depth_coverage",
    "depth_df",
    "depth_file_format_of_names",
    "depth_tables_converted_once",
    "parse_depth_tsv",
    "read_cached_depth_coverage",
    "read_depth_tsv",
    "record_depth_reference",
]
