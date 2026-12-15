#!/usr/bin/env python
# coding: utf-8
"""Read BLAST outfmt 6/7 comparison tables through one reader and one normalizer."""

from __future__ import annotations

import codecs
import csv
import io
import logging
import math
import os
import re
import sys
from pathlib import Path
from dataclasses import dataclass
from typing import Literal, Mapping, Protocol, Sequence

import numpy as np
import pandas as pd
from pandas import DataFrame
from pandas.api.types import is_bool_dtype, is_numeric_dtype

from ..comparisons.losat_jobs import LOSAT_OUTFMT_EXTRA_COLUMNS, LosatOutfmt
from ..exceptions import ParseError, ValidationError
from .filenames import copied_file_name
from .input_text import GZIP_ERRORS, read_input_bytes
from .table_text import EXACT_FLOAT_READ_OPTIONS

logger = logging.getLogger(__name__)

COMPARISON_COLUMNS = (
    "query",
    "subject",
    "identity",
    "alignment_length",
    "mismatches",
    "gap_opens",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
)
_ID_COLUMNS = COMPARISON_COLUMNS[:2]
_NUMERIC_COLUMNS = COMPARISON_COLUMNS[2:]
_INTEGER_COLUMNS = frozenset(
    ("alignment_length", "mismatches", "gap_opens", "qstart", "qend", "sstart", "send")
)
# The strict outfmt 6 grammar that LOSATP writes: two IDs, then decimal numbers, the
# integer columns without a point or an exponent.
_STRICT_DECIMAL_INTEGER = r"[+-]?[0-9]+"
# Digits with an optional point, or a point and digits; then an optional exponent.
# "[0-9]+\.?[0-9]*" spells "[0-9]+(?:\.[0-9]*)?" without a group, which re matches faster.
_STRICT_DECIMAL_NUMBER = r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
_STRICT_DECIMAL_INTEGER_RE = re.compile(rf"^{_STRICT_DECIMAL_INTEGER}$")
_STRICT_DECIMAL_NUMBER_RE = re.compile(rf"^{_STRICT_DECIMAL_NUMBER}$")
# The strict grammar of each column a LOSAT outfmt writes after the 12 standard ones (LOSAT_OUTFMT_EXTRA_COLUMNS):
# a BTOP string is runs of identical residues as numbers and other alignment columns as residue pairs, "-" a gap.
_EXTRA_COLUMN_GRAMMAR = {"btop": r"[0-9A-Za-z*-]+"}


def _non_strict_line_re(outfmt: LosatOutfmt) -> re.Pattern[str]:
    """The start of a data line that is not the tab-separated fields of ``outfmt`` in the strict grammar above,
    searched in "\n" + data: a literal "\n" lets re skip to each line start, where "^" with re.MULTILINE would try
    every character."""

    return re.compile(
        "\n(?!"
        + "\t".join(
            [r"[^\t\n]*", r"[^\t\n]*"]
            + [
                _STRICT_DECIMAL_INTEGER if column in _INTEGER_COLUMNS else _STRICT_DECIMAL_NUMBER
                for column in _NUMERIC_COLUMNS
            ]
            + [_EXTRA_COLUMN_GRAMMAR[column] for column in LOSAT_OUTFMT_EXTRA_COLUMNS[outfmt]]
        )
        + "(?:\n|\\Z))"
    )


_NON_STRICT_LINE_RES = {outfmt: _non_strict_line_re(outfmt) for outfmt in LOSAT_OUTFMT_EXTRA_COLUMNS}
# The diagnostic of LOSAT output that is not the columns its search asked for.
_LOSAT_OUTPUT = {"code": "LOSAT_RUNTIME", "reason": "OUTPUT"}
# Producer diagnostics (gbdraw.web_support.error_adapter): identifiers and
# 1-based line/column locators only, never a file name or cell value.
_UNREADABLE = {"code": "INPUT_UNREADABLE", "field": "comparison"}
# The outfmt 7 "# Fields:" names of the 12 standard columns; BLAST+ names the
# IDs after the -outfmt specifier (qseqid "query id", qaccver "query acc.ver").
_STANDARD_FIELD_NAMES = (
    "query acc.ver", "subject acc.ver", "% identity", "alignment length", "mismatches",
    "gap opens", "q. start", "q. end", "s. start", "s. end", "evalue", "bit score",
)
_FIELD_NAMES = {
    **dict(zip(_STANDARD_FIELD_NAMES, COMPARISON_COLUMNS)),
    **dict.fromkeys(("query id", "query acc.", "query gi"), "query"),
    **dict.fromkeys(("subject id", "subject acc.", "subject gi"), "subject"),
}
_STANDARD_POSITIONS = tuple(range(len(COMPARISON_COLUMNS)))


def _value_reason(column: str) -> str:
    """The diagnostic reason for an invalid value of the numeric ``column``."""

    return "INTEGER" if column in _INTEGER_COLUMNS else "FINITE"


class _InvalidCell(Exception):
    """One invalid value, located by data-row position before it is reported."""

    def __init__(self, row: int, column: str, reason: str, detail: str) -> None:
        super().__init__(detail)
        self.row = row
        self.column = column
        self.reason = reason
        self.detail = detail
        # The 1-based column in the file; read_comparison_table sets it for a
        # table read in the order of its "# Fields:" line.
        self.column_number = COMPARISON_COLUMNS.index(column) + 1

    def location(self) -> str:
        return f"column {self.column_number} ({self.column})"

    def diagnostic(self, row: int) -> dict[str, object]:
        return {
            "code": "COMPARISON_INPUT",
            "reason": self.reason,
            "row": row,
            "column": self.column_number,
        }


class ComparisonFileError(ValidationError):
    """A comparison table refused: ``detail`` about the table named ``name``, read from ``source_path`` (``None``
    for a buffer). The message is ``"<name>: <detail>"``."""

    def __init__(
        self, name: str, detail: str, *, diagnostic: Mapping[str, object], source_path: str | None
    ) -> None:
        super().__init__(f"{name}: {detail}", diagnostic=diagnostic)
        self.name = name
        self.detail = detail
        self.source_path = source_path

    def given_name(self, file_names: Mapping[str, str]) -> ComparisonFileError:
        """This error naming the table by the name a request's ``file_names`` give the copy it read
        (:func:`copied_file_name`); itself when the table was read under its own name."""

        given = None if self.source_path is None else copied_file_name(file_names, self.source_path)
        if given is None:
            return self
        return ComparisonFileError(given, self.detail, diagnostic=self.diagnostic or {}, source_path=self.source_path)


@dataclass(frozen=True)
class _Table:
    """The table a read names in its messages, and the file it reads (``None`` for a buffer)."""

    name: str
    source_path: str | None

    def error(self, detail: str, diagnostic: Mapping[str, object]) -> ComparisonFileError:
        return ComparisonFileError(self.name, detail, diagnostic=diagnostic, source_path=self.source_path)


def _empty_comparison_frame() -> DataFrame:
    return DataFrame({column: pd.Series(dtype=object) for column in COMPARISON_COLUMNS})


def _normalize(frame: DataFrame) -> DataFrame:
    """Type the 12 positional columns of ``frame`` or raise ``_InvalidCell``."""

    frame = frame.reset_index(drop=True)
    first_invalid: tuple[int, int, str, str, str] | None = None

    def note(rows: np.ndarray, order: int, column: str, reason: str, detail_for_row) -> None:
        nonlocal first_invalid
        if rows.size == 0:
            return
        row = int(rows[0])
        if first_invalid is None or (row, order) < first_invalid[:2]:
            first_invalid = (row, order, column, reason, detail_for_row(row))

    normalized: dict[str, pd.Series] = {}
    for order, column in enumerate(COMPARISON_COLUMNS):
        series = frame[column]
        if column in _ID_COLUMNS:
            values = series.to_numpy(dtype=object)
            missing = pd.isna(values) | (values == "")
            note(
                np.flatnonzero(missing),
                order,
                column,
                "REQUIRED",
                lambda _row: "the sequence ID is empty",
            )
            normalized[column] = series.astype(str)
            continue
        numeric = series if is_numeric_dtype(series) else pd.to_numeric(series, errors="coerce")
        values = numeric.to_numpy(dtype=float, na_value=np.nan)
        # Booleans are numeric to pandas but are never BLAST values.
        invalid = np.full(len(values), True) if is_bool_dtype(numeric) else ~np.isfinite(values)
        integer = column in _INTEGER_COLUMNS
        if integer:
            invalid |= np.isfinite(values) & (values != np.floor(values))
        kind = "is not an integer" if integer else "is not a finite number"
        note(
            np.flatnonzero(invalid),
            order,
            column,
            _value_reason(column),
            lambda row, series=series, kind=kind: f"{str(series.iloc[row])!r} {kind}",
        )
        if integer and numeric.dtype.kind != "i" and not invalid.any():
            numeric = numeric.astype("int64")
        normalized[column] = numeric
    if first_invalid is not None:
        row, _order, column, reason, detail = first_invalid
        raise _InvalidCell(row, column, reason, detail)
    # ``frame`` is already private to this call, so its columns need no copy.
    return DataFrame(normalized, columns=list(COMPARISON_COLUMNS), copy=False)


def normalize_comparison_dataframe(dataframe: DataFrame) -> DataFrame:
    """Return the 12 typed BLAST outfmt 6 columns of a comparison DataFrame.

    Named columns are selected by name; otherwise the first 12 columns are used
    by position. Invalid values raise ValidationError with the 1-based row.
    """

    if not isinstance(dataframe, DataFrame):
        raise ValidationError(
            "A comparison table must be a pandas DataFrame.",
            diagnostic={"code": "COMPARISON_INPUT", "field": "comparison"},
        )
    if set(COMPARISON_COLUMNS).issubset(set(dataframe.columns)):
        frame = dataframe.loc[:, list(COMPARISON_COLUMNS)]
    elif len(dataframe.columns) >= len(COMPARISON_COLUMNS):
        frame = dataframe.iloc[:, : len(COMPARISON_COLUMNS)].copy()
        frame.columns = list(COMPARISON_COLUMNS)
    else:
        raise ValidationError(
            "A comparison DataFrame must contain the 12 BLAST outfmt 6 columns "
            f"({', '.join(COMPARISON_COLUMNS)}).",
            diagnostic={
                "code": "COMPARISON_INPUT",
                "reason": "FIELDS",
                "columnCount": len(COMPARISON_COLUMNS),
            },
        )
    try:
        return _normalize(frame)
    except _InvalidCell as cell:
        raise ValidationError(
            f"Comparison DataFrame row {cell.row + 1}, {cell.location()}: {cell.detail}.",
            diagnostic=cell.diagnostic(cell.row + 1),
        ) from None


_LINE_STARTS_NEEDING_CHECK = frozenset((b"", b"#", b" ", b"\t"))


def _is_data_line(line: bytes) -> bool:
    # outfmt 7 comments start a line; a "#" inside a field is data.
    text = line.strip()
    return bool(text) and not text.startswith(b"#")


def _short_row_error(table: _Table, line_number: int, field_count: int, required: int) -> ComparisonFileError:
    return table.error(
        f"line {line_number}: expected at least {required} "
        f"tab-separated BLAST outfmt 6 columns; found {field_count}.",
        {
            "code": "COMPARISON_INPUT",
            "reason": "FIELDS",
            "row": line_number,
            "columnCount": required,
        },
    )


def _field_positions(line: bytes, line_number: int, table: _Table) -> tuple[int, ...]:
    """The 0-based file position of each standard column named by a "# Fields:" line.

    A line that names every standard field gives their order (CI-07d). A line
    whose recognized fields all sit at their standard positions keeps the
    positional read; any other line would misread the table, so it fails.
    """

    names = line.strip()[len(b"# Fields:"):].decode("utf-8", "replace").split(",")
    positions: dict[str, int] = {}
    for position, field_name in enumerate(names):
        column = _FIELD_NAMES.get(field_name.strip().lower())
        if column is not None:
            positions.setdefault(column, position)
    if len(positions) == len(COMPARISON_COLUMNS):
        return tuple(positions[column] for column in COMPARISON_COLUMNS)
    if all(position == COMPARISON_COLUMNS.index(column) for column, position in positions.items()):
        return _STANDARD_POSITIONS
    missing = [label for column, label in zip(COMPARISON_COLUMNS, _STANDARD_FIELD_NAMES) if column not in positions]
    raise table.error(
        f"line {line_number}: the outfmt 7 '# Fields:' line lists the standard BLAST "
        f"outfmt 6 fields in another order but lacks {', '.join(missing)}.",
        {"code": "COMPARISON_INPUT", "reason": "OUTFMT7_FIELDS", "row": line_number},
    )


def _scan_lines(lines: list[bytes], table: _Table) -> tuple[list[int], int, tuple[int, ...]]:
    """Return non-data line indexes, the widest data row (0 if none), and column positions.

    Indexes are 0-based; the positions come from the first outfmt 7 "# Fields:" line.
    """

    skipped: list[int] = []
    widest = 0
    positions: tuple[int, ...] | None = None
    narrow_width, narrow_index = sys.maxsize, 0  # the narrowest data row
    for index, line in enumerate(lines):
        width = line.count(b"\t") + 1
        # Fast path: an ordinary data row needs no whitespace or comment check.
        if width >= len(COMPARISON_COLUMNS) and line[:1] not in _LINE_STARTS_NEEDING_CHECK:
            widest = max(widest, width)
            if width < narrow_width:
                narrow_width, narrow_index = width, index
            continue
        if not _is_data_line(line):
            skipped.append(index)
            if positions is None and line.strip().startswith(b"# Fields:"):
                positions = _field_positions(line, index + 1, table)
            continue
        if width < len(COMPARISON_COLUMNS):
            raise _short_row_error(table, index + 1, width, len(COMPARISON_COLUMNS))
        widest = max(widest, width)
        if width < narrow_width:
            narrow_width, narrow_index = width, index
    positions = positions or _STANDARD_POSITIONS
    if widest and narrow_width <= max(positions):
        raise _short_row_error(table, narrow_index + 1, narrow_width, max(positions) + 1)
    return skipped, widest, positions


def losat_outfmt_columns(outfmt: LosatOutfmt) -> tuple[str, ...]:
    """The columns a LOSAT search with ``-outfmt <outfmt>`` writes: the 12 comparison columns, then BTOP for
    ``"6 std btop"``."""

    return COMPARISON_COLUMNS + LOSAT_OUTFMT_EXTRA_COLUMNS[outfmt]


def describe_losat_outfmt_column_counts() -> dict[LosatOutfmt, int]:
    """How many columns each outfmt gbdraw reads writes (``losat_outfmt_columns``), generated into the Web contracts:
    the Web checks a stored raw entry's column count with it."""

    return {outfmt: len(losat_outfmt_columns(outfmt)) for outfmt in LOSAT_OUTFMT_EXTRA_COLUMNS}


def losat_outfmt(value: object) -> LosatOutfmt:
    """``value``, a stored raw entry's ``outfmt``, as an outfmt gbdraw reads; ValidationError for any other."""

    for outfmt in LOSAT_OUTFMT_EXTRA_COLUMNS:
        if value == outfmt:
            return outfmt
    raise ValidationError(f"LOSAT outfmt {value!r} is not one gbdraw reads.", diagnostic=_LOSAT_OUTPUT)


def is_strict_outfmt6(data: str, *, outfmt: LosatOutfmt = "6") -> bool:
    """Whether every line of ``data`` (outfmt data lines joined by newlines) is the columns of ``outfmt`` in the
    strict grammar.

    One regex pass; a value of the grammar whose float is not finite still passes.
    """

    return _NON_STRICT_LINE_RES[outfmt].search("\n" + data) is None


def _is_strict_outfmt6_numeric_field(column: str, value: str) -> bool:
    pattern = _STRICT_DECIMAL_INTEGER_RE if column in _INTEGER_COLUMNS else _STRICT_DECIMAL_NUMBER_RE
    if pattern.fullmatch(value) is None:
        return False
    try:
        return math.isfinite(float(value))
    except ValueError:  # pragma: no cover - the grammar excludes float parse failures
        return False


def check_strict_outfmt6_lines(data_lines: Sequence[str], *, label: str, outfmt: LosatOutfmt = "6") -> None:
    """Raise ParseError at the first data line that is not the fields of ``outfmt`` in the strict grammar with
    finite values: a line with another number of columns is refused, never read as another outfmt.

    A wrong column count or a non-numeric field carries the ``diagnostic`` code and reason that
    read_comparison_table gives a BLAST table, and the first failing column; it has no ``row``, as
    ``data_lines`` holds only the data lines of the output. An invalid extra field carries the LOSAT output
    diagnostic.
    """

    extra = LOSAT_OUTFMT_EXTRA_COLUMNS[outfmt]
    for line in data_lines:
        fields = line.split("\t")
        if len(fields) != len(COMPARISON_COLUMNS) + len(extra):
            raise ParseError(
                f"{label} does not match outfmt {outfmt} columns.",
                diagnostic={
                    "code": "COMPARISON_INPUT",
                    "reason": "FIELDS",
                    "columnCount": len(COMPARISON_COLUMNS) + len(extra),
                },
            )
        for index, column in enumerate(_NUMERIC_COLUMNS, start=len(_ID_COLUMNS)):
            if not _is_strict_outfmt6_numeric_field(column, fields[index]):
                raise ParseError(
                    f"{label} contains non-numeric outfmt 6 fields.",
                    diagnostic={
                        "code": "COMPARISON_INPUT",
                        "reason": _value_reason(column),
                        "column": index + 1,
                    },
                )
        for index, column in enumerate(extra, start=len(COMPARISON_COLUMNS)):
            if re.fullmatch(_EXTRA_COLUMN_GRAMMAR[column], fields[index]) is None:
                raise ParseError(f"{label} contains an invalid {column} field.", diagnostic=_LOSAT_OUTPUT)


def read_comparison_table(
    source: str | os.PathLike[str] | io.StringIO,
    *,
    label: str | None = None,
) -> DataFrame:
    """Read one BLAST outfmt 6/7 table into the 12 typed comparison columns.

    ``source`` is a UTF-8 file path, plain or gzip, or an ``io.StringIO`` buffer. Lines whose
    first non-blank character is ``#`` are outfmt 7 comments; blank and
    comment-only tables have no rows. Columns after the first 12 are ignored
    with an INFO log. A missing or unreadable file, a row with fewer than 12
    columns, or a value of the wrong type raises :class:`ComparisonFileError` with the line;
    its ``diagnostic`` carries the line as ``row`` and, for a value, the column.
    """

    if isinstance(source, io.StringIO):
        table = _Table(label or "comparison table", None)
    else:
        table = _Table(label or str(source), os.fspath(source))
    try:
        if isinstance(source, io.StringIO):
            data = source.getvalue().encode("utf-8")
        else:
            path = Path(source)
            if not path.is_file():
                raise table.error("the comparison file does not exist or is not a file.", _UNREADABLE)
            data = read_input_bytes(path)
    except (OSError, UnicodeError, *GZIP_ERRORS) as exc:
        raise table.error(f"the comparison file could not be read: {exc}", _UNREADABLE) from exc
    # bytes.splitlines() breaks at \n, \r\n and \r, as the pandas C parser does.
    lines = data.splitlines()
    if lines and lines[0].startswith(codecs.BOM_UTF8):
        lines[0] = lines[0][len(codecs.BOM_UTF8) :]
    skipped, widest, positions = _scan_lines(lines, table)
    if not widest:
        return _empty_comparison_frame()
    if widest > len(COMPARISON_COLUMNS):
        logger.info(
            "%s: using the 12 standard BLAST outfmt 6 columns and ignoring %d extra column(s).",
            table.name,
            widest - len(COMPARISON_COLUMNS),
        )
    file_columns = [f"column_{position}" for position in range(max(positions) + 1)]
    try:
        raw = pd.read_csv(
            io.BytesIO(data),
            sep="\t",
            header=None,
            names=file_columns,
            usecols=[file_columns[position] for position in positions],
            dtype={file_columns[positions[index]]: str for index in range(len(_ID_COLUMNS))},
            na_filter=False,
            quoting=csv.QUOTE_NONE,
            skiprows=skipped or None,
            encoding="utf-8-sig",
            **EXACT_FLOAT_READ_OPTIONS,
        )
        raw = raw.loc[:, [file_columns[position] for position in positions]]
        raw.columns = list(COMPARISON_COLUMNS)
    except UnicodeError as exc:
        raise table.error(f"the comparison file could not be read: {exc}", _UNREADABLE) from exc
    except pd.errors.ParserError as exc:
        raise table.error(
            f"the comparison table could not be parsed: {exc}", {"code": "COMPARISON_INPUT"}
        ) from exc
    try:
        return _normalize(raw)
    except _InvalidCell as cell:
        data_line_numbers = (
            number for number, line in enumerate(lines, start=1) if _is_data_line(line)
        )
        line_number = next(
            (number for index, number in enumerate(data_line_numbers) if index == cell.row),
            cell.row + 1,
        )
        cell.column_number = positions[COMPARISON_COLUMNS.index(cell.column)] + 1
        raise table.error(
            f"line {line_number}, {cell.location()}: {cell.detail}.", cell.diagnostic(line_number)
        ) from None


def comparison_table_text(frame: DataFrame) -> str | None:
    """``frame`` as a BLAST outfmt 6 table, which :func:`read_comparison_table` reads back as the same rows.

    None when the text would lose part of it: a column other than the 12 typed comparison columns (rows bound to
    features), or a missing one in a table with rows.
    """

    columns = set(frame.columns)
    if not columns <= set(COMPARISON_COLUMNS) or (len(frame) and columns != set(COMPARISON_COLUMNS)):
        return None
    return frame.reindex(columns=list(COMPARISON_COLUMNS)).to_csv(sep="\t", header=False, index=False, lineterminator="\n")


class ComparisonFilter(Protocol):
    """The thresholds a comparison table is filtered by."""

    @property
    def evalue(self) -> float: ...

    @property
    def bitscore(self) -> float: ...

    @property
    def identity(self) -> float: ...

    @property
    def alignment_length(self) -> int: ...


def read_comparison_resource(source: str | os.PathLike[str]) -> DataFrame:
    """``read_comparison_table`` of one comparison file, parsed once per Worker resource.

    In a Web render the staged resource's identity keys the frame in the
    prepared-input cache, so a table whose resource is unchanged is not parsed
    again; elsewhere the file is read. The frame is shared between renders:
    a reader copies it before changing it.
    """

    # Deferred: gbdraw.api imports this module.
    from gbdraw.api.prepared import get_or_build_decoded_resource

    return get_or_build_decoded_resource(
        Path(source), ("comparison-table-v1",), lambda: read_comparison_table(source)
    )


ComparisonThresholdName = Literal["evalue", "bitscore", "identity", "alignment_length"]
# A row passes a threshold at or below it (``evalue``) or at or above it (the others).
_THRESHOLD_UPPER_BOUNDS: dict[ComparisonThresholdName, bool] = {
    "evalue": True, "bitscore": False, "identity": False, "alignment_length": False,
}


def _threshold_passes(df: DataFrame, blast_config: ComparisonFilter) -> dict[ComparisonThresholdName, pd.Series]:
    """Each threshold's test of every row: the one rule the filter and its tally read."""

    return {
        name: (df[name] <= getattr(blast_config, name)) if upper else (df[name] >= getattr(blast_config, name))
        for name, upper in _THRESHOLD_UPPER_BOUNDS.items()
    }


def filter_comparison_dataframe(
    df: DataFrame, blast_config: ComparisonFilter
) -> DataFrame:
    """Apply pairwise match thresholds to a comparison DataFrame."""

    passes = _threshold_passes(df, blast_config)
    return df[passes["evalue"] & passes["bitscore"] & passes["identity"] & passes["alignment_length"]]


@dataclass(frozen=True)
class ComparisonThresholdTally:
    """The rows of a comparison table one threshold leaves out.

    ``best_value`` is the value nearest the threshold among those rows: the lowest
    e-value, else the highest value.
    """

    name: ComparisonThresholdName
    threshold: float
    rows_left_out: int
    best_value: float


@dataclass(frozen=True)
class ComparisonRowTally:
    """How many rows of a comparison table were read and kept, and why the others were left out."""

    rows_read: int
    rows_kept: int
    # Only the thresholds that leave a row out; a row below two thresholds counts in both.
    thresholds: tuple[ComparisonThresholdTally, ...]


def comparison_row_tally(df: DataFrame, blast_config: ComparisonFilter) -> ComparisonRowTally:
    """The tally of :func:`filter_comparison_dataframe` on ``df``, by the same threshold tests."""

    passes = _threshold_passes(df, blast_config)
    kept = passes["evalue"] & passes["bitscore"] & passes["identity"] & passes["alignment_length"]
    thresholds = []
    for name, upper in _THRESHOLD_UPPER_BOUNDS.items():
        values = df.loc[~passes[name], name]
        if values.empty:
            continue
        thresholds.append(ComparisonThresholdTally(
            name=name,
            threshold=float(getattr(blast_config, name)),
            rows_left_out=int(values.size),
            best_value=float(values.min() if upper else values.max()),
        ))
    return ComparisonRowTally(rows_read=int(len(df)), rows_kept=int(kept.sum()), thresholds=tuple(thresholds))


__all__ = [
    "COMPARISON_COLUMNS",
    "ComparisonFileError",
    "ComparisonFilter",
    "ComparisonRowTally",
    "ComparisonThresholdName",
    "ComparisonThresholdTally",
    "comparison_row_tally",
    "comparison_table_text",
    "describe_losat_outfmt_column_counts",
    "filter_comparison_dataframe",
    "losat_outfmt",
    "losat_outfmt_columns",
    "normalize_comparison_dataframe",
    "read_comparison_resource",
    "read_comparison_table",
]
