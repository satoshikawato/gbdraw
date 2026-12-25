#!/usr/bin/env python
# coding: utf-8

"""Shared reading of the styling, override, and annotation TSV tables.

A whole-line comment is blanked, and a ``"`` is part of the cell value: the Web
writes each value as typed, so these tables are read with CSV quoting off.
The numeric tables (comparisons, depth, canonical Session tables) read their
floats with :data:`EXACT_FLOAT_READ_OPTIONS`.
"""

from __future__ import annotations

import csv
import io
import logging
import re
from contextlib import contextmanager
from contextvars import ContextVar
from typing import Any, Callable, Iterator, NamedTuple, Sequence

import pandas as pd

from ..core.typed_list import trim_typed_list_item
from ..exceptions import GbdrawError, ParseError, ValidationError
from .filenames import FileParseError, FileValidationError, named_input_path
from .input_text import GZIP_ERRORS, open_input_text

logger = logging.getLogger(__name__)

# ``pandas.read_csv`` options that read every float as the nearest double, so a
# value is the same under every pandas version. Before 3.1 the default parser can
# miss by one unit in the last place ("2.41e-73" -> 2.4100000000000003e-73); 3.1
# reads exactly by default and deprecates ``float_precision``.
EXACT_FLOAT_READ_OPTIONS: dict[str, str] = (
    {}
    if tuple(int(part) for part in pd.__version__.split(".")[:2]) >= (3, 1)
    else {"float_precision": "round_trip"}
)


def read_table_lines(filepath: str) -> list[str]:
    """Return the file's lines; a whole-line comment or a line of only spaces and U+FEFF becomes a blank line.

    The spaces ``str.strip`` takes and U+FEFF at both ends of a line go first
    (:func:`strip_table_cell`), as in the Web readers (``utils/python-spaces.js``
    ``pythonTableLines``): a line empty then has no cell, and a line whose first
    character then is ``#`` is a comment, so a byte order mark before ``#``
    hides no comment. A ``#`` after other text is part of the cell value
    (``foo#bar``, ``Gene #1``), so the readers must not use the pandas
    ``comment`` option, which cuts a line at its first ``#``. A blanked line keeps its position,
    so line numbers in later error messages still match the file. Every UTF-8
    byte order mark at the start of the file is dropped (a file saved again may
    hold two), so none can hide a first-line comment or start the first cell,
    and pandas, which drops one more, reads the same lines as the caller.
    A file that is not UTF-8 text, or a damaged gzip file, raises
    :class:`ParseError` with the ``INPUT_UNREADABLE`` diagnostic.
    """
    try:
        with open_input_text(filepath, encoding="utf-8") as handle:
            raw_lines = list(handle)
    except (UnicodeError, *GZIP_ERRORS) as exc:  # Not UTF-8 text, or a gzip table cut off or damaged.
        raise FileParseError(
            "Table {file} could not be read: {error}", filepath, error=exc, diagnostic={"code": "INPUT_UNREADABLE"}
        ) from exc
    return _table_lines(raw_lines)


def table_text_lines(text: str) -> list[str]:
    """The lines of a table's ``text`` as :func:`read_table_lines` returns those of a file holding it."""
    return _table_lines(list(io.StringIO(text, newline=None)))


def _table_lines(raw_lines: list[str]) -> list[str]:
    if raw_lines:
        raw_lines[0] = raw_lines[0].lstrip("\ufeff")
    return ["\n" if _no_row(strip_table_cell(raw_line)) else raw_line for raw_line in raw_lines]


def _no_row(content: str) -> bool:
    """A line without its spaces and U+FEFF at both ends that has no row: empty, or a comment."""
    return not content or content.startswith("#")


def is_comment_row(cells: Sequence[str]) -> bool:
    """Whether the line that joins ``cells`` with tabs, as the Web's writers write a table's row, is a comment to
    :func:`read_table_lines`: a row the Web holds in memory and Generate's reader of the file the Web writes then
    read the same rows (OV-4648)."""
    content = strip_table_cell("\t".join(cells))
    return bool(content) and _no_row(content)


def refuse_earliest_line(frame: pd.DataFrame, checks: Sequence[Callable[[pd.DataFrame], object]]) -> None:
    """Run ``checks`` over the rows of a table :func:`read_literal_table` read as one check, line by line in file order.

    Each check refuses the first of the rows it is given that it refuses, with that row's 1-based line as the
    diagnostic's ``row``. The refusal raised is the one of the earliest line; on one line, that of the first check in
    ``checks``. Each check reads only the rows above the line refused so far, so every row it reads has passed the
    checks before it (a missing cell is never read as a color). The Web import checks each line in the same order
    (OV-4647).
    """

    refusal: GbdrawError | None = None
    rows = frame
    for check in checks:
        try:
            check(rows)
        except GbdrawError as error:
            refusal = error
            line = (error.diagnostic or {})["row"]
            assert isinstance(line, int)
            rows = rows[rows.index < line - 1]
    if refusal is not None:
        raise refusal


def refuse_missing_values(df: pd.DataFrame, required_cols: Sequence[str], filepath: str) -> None:
    """Refuse the first row of a table read with an empty ``required_cols`` cell, naming its line and columns."""

    null_rows = df[df[list(required_cols)].isnull().any(axis=1)]
    if null_rows.empty:
        return
    row = null_rows.iloc[0]
    line = int(null_rows.index[0]) + 1
    missing = [c for c in required_cols if pd.isna(row[c])]
    raise FileValidationError(
        "Missing values in '{file}' at line {line}. Missing columns: {missing}.",
        filepath, line=line, missing=missing, diagnostic=table_invalid_diagnostic(line, reason="REQUIRED"),
    )


def strip_table_cell(text: str) -> str:
    """A key cell of a table without the spaces ``str.strip`` takes and the U+FEFF around it, in any order.

    The Web import reads the cell the same way (``stripTableCell`` in
    ``utils/python-spaces.js``), so a rule whose type, qualifier or value a saved
    file wraps in a byte order mark matches the same features on both sides.
    The characters are those an item of a typed list loses, so the one reading
    of them serves both (:func:`gbdraw.core.typed_list.trim_typed_list_item`).
    """
    return trim_typed_list_item(text)


def numbered_rows(frame: pd.DataFrame) -> Iterator[tuple[int, Any]]:
    """Each row of a table with the 1-based line a message names for it.

    A table :func:`read_literal_table` read keeps its zero-based file line as the
    row index, so the line is the one in the file; a table built in memory with
    another index names the row by its position.
    """
    if pd.api.types.is_integer_dtype(frame.index):
        lines: Iterator[int] = (int(index) + 1 for index in frame.index)
    else:
        lines = iter(range(1, len(frame) + 1))
    return zip(lines, frame.itertuples(index=False))


def table_text_stream(lines: list[str]) -> io.StringIO:
    """Return the lines from :func:`read_table_lines` as one stream for ``pandas.read_csv``."""
    return io.StringIO("".join(lines))


def table_invalid_diagnostic(
    row: int | None = None,
    field: str | None = None,
    reason: str | None = None,
    *,
    column_count: int | None = None,
) -> dict[str, object]:
    """The diagnostic of a refused table: its line, column, reason and expected column count, each when known.

    ``field`` is the column name; the Web adapter keeps it only when it is in its field vocabulary.
    """

    diagnostic: dict[str, object] = {"code": "TABLE_INVALID"}
    for key, value in (("row", row), ("field", field), ("reason", reason), ("columnCount", column_count)):
        if value is not None:
            diagnostic[key] = value
    return diagnostic


def require_rule_tokens(table: str, row: int, tokens: Sequence[tuple[str, str]]) -> None:
    """Refuse row ``row`` (1-based) of a rule ``table`` at its first empty token, in the order of ``tokens``
    (the token's name and value): the message names the token and the row, and the diagnostic carries the row,
    the token's field (``pattern`` for the value regex) and the reason ``REQUIRED``."""

    for token, value in tokens:
        if not value:
            raise ValidationError(
                f"Missing {token} token in {table} table at row {row}.",
                diagnostic=table_invalid_diagnostic(row, "pattern" if token == "value regex" else token, "REQUIRED"),
            )


def invalid_table_regex(table: str, row: int | None, pattern: str, error: re.error) -> ParseError:
    """The refusal of a ``table`` pattern Python cannot compile, for the caller to raise from ``error``: the message
    and the diagnostic name the row's 1-based line ``row`` (no line when it is None); the Web adapter reads the
    reason and the position from ``error``."""

    diagnostic: dict[str, object] = {"code": "REGEX_SYNTAX"}
    if row is not None:
        diagnostic["row"] = row
    at = "" if row is None else f" at row {row}"
    return ParseError(f"Invalid regex in {table} table{at}: '{pattern}' ({error})", diagnostic=diagnostic)


class LegacyRows(NamedTuple):
    """How a Session 31-39 table reads a row: the cells it requires, and which complete rows
    hold valid values (``None``: every one)."""

    complete: Callable[[Sequence[str]], bool]
    valid: Callable[[Sequence[str]], bool] | None = None


# Sessions 31-39 stored the Default colors, Label whitelist and Qualifier
# priority tables as their Web writer wrote them, before cell values were
# normalized: a tab in a value made extra cells and a line break a short row.
# While such a Session is read (`legacy_table_rows`), these tables read a row as
# the current writer writes it, as Web Load does (services/file-imports.js
# `tableCells`, OV-40): the extra cells join the last cell with one space, and a
# row without its required cells is dropped. A Default colors row whose color is
# outside the Default colors forms is dropped too and listed as invalid, as Web
# Load does (`parseColorTable`, OV-272). The resource bytes stay as saved.
def _keyed_row(cells: Sequence[str]) -> bool:
    return bool(cells[0] and cells[1])


def _default_colors_row_valid(cells: Sequence[str]) -> bool:
    """The ``feature_type<TAB>color`` header, or a row with a documented user color."""

    from .colors import is_user_color  # colors.py reads its tables through this module

    key, color = cells[0], cells[1]
    return (key.lower() == "feature_type" and color.lower() == "color") or is_user_color(color)


LEGACY_TABLE_ROWS = {
    "label-whitelist": LegacyRows(_keyed_row),
    "qualifier-priority": LegacyRows(_keyed_row),
    "default-colors": LegacyRows(_keyed_row, valid=_default_colors_row_valid),
}
_READS_LEGACY_TABLE_ROWS: ContextVar[bool] = ContextVar("gbdraw_legacy_table_rows", default=False)


@contextmanager
def legacy_table_rows(active: bool) -> Iterator[None]:
    """Read the tables of :data:`LEGACY_TABLE_ROWS` as Session 31-39 tables while ``active``."""

    token = _READS_LEGACY_TABLE_ROWS.set(active or _READS_LEGACY_TABLE_ROWS.get())
    try:
        yield
    finally:
        _READS_LEGACY_TABLE_ROWS.reset(token)


def repair_legacy_table_text(
    text: str, rows: LegacyRows, *, columns: int
) -> tuple[str, list[dict[str, Any]]]:
    """Return the table as the current writer writes it and its repaired rows by 1-based line.

    A blank or comment line stays; a ``[`` line is a row, as in every table (no Session 31-39
    writer wrote one). A dropped row becomes a blank line, so later line numbers still match
    the file.
    """

    lines: list[str] = []
    repairs: list[dict[str, Any]] = []
    for row, line in enumerate(text.split("\n"), start=1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            lines.append(line)
            continue
        parts = line.rstrip("\r").split("\t")
        cells = [
            re.sub(r"[\t\r\n]+", " ", cell).strip()
            for cell in (*parts[: columns - 1], "\t".join(parts[columns - 1 :]))
        ]
        if len(parts) < columns or not rows.complete(cells):
            repairs.append({"row": row, "repair": "dropped"})
            lines.append("")
            continue
        if len(parts) > columns:
            repairs.append({"row": row, "repair": "joined"})
        if rows.valid is not None and not rows.valid(cells):
            repairs.append({"row": row, "repair": "invalid"})
            lines.append("")
            continue
        lines.append("\t".join(cells))
    return "\n".join(lines), repairs


def read_literal_table(
    source: Any,
    *,
    names: list[str],
    label: str,
    filepath: str | None = None,
    legacy_rows: LegacyRows | None = None,
    rows: Callable[[pd.DataFrame], pd.DataFrame] = lambda frame: frame,
    **options: Any,
) -> pd.DataFrame:
    """Read a tab-separated styling table; every cell is text (only an empty cell is missing) and a ``"`` is a plain
    character.

    ``source`` is a path, whose comments and whitespace-only lines are blanked as in
    :func:`read_table_lines`, or the stream from :func:`table_text_stream`. A blank line
    has no row, and a row's index is its zero-based line in the file. A row with more
    cells than ``names`` raises :class:`ParseError` with the file and line: pandas would
    otherwise take the extra leading cells as an index and read the row shifted. A row
    with fewer cells is left to the caller's missing-value check. ``rows`` is the caller's
    reading of the rows (its refusals, and the cells it changes), and the table returned is
    what it returns; it reads the rows above a line with too many cells before that line is
    refused, so the first line in file order that fails a check is refused (OV-4647). ``label`` names the
    table in the message and ``filepath`` names the file when ``source`` is a stream.
    Within :func:`legacy_table_rows`, a table with ``legacy_rows`` is first read as
    :func:`repair_legacy_table_text` returns it, and its repaired rows are logged.
    ``options`` are further ``pandas.read_csv`` options and may replace the defaults (the
    python engine, an error on a row with the wrong number of fields, no NA strings).
    """
    if isinstance(source, io.StringIO):
        text = source.getvalue()
    else:
        filepath = str(source)
        text = "".join(read_table_lines(filepath))
    if legacy_rows is not None and _READS_LEGACY_TABLE_ROWS.get():
        text, repairs = repair_legacy_table_text(text, legacy_rows, columns=len(names))
        for kind, reason in (
            ("joined", "had extra cells, joined into the last column with one space"),
            ("dropped", "lacked a required column and were dropped"),
            ("invalid", "had a value outside the documented forms and were dropped"),
        ):
            lines = [str(repair["row"]) for repair in repairs if repair["repair"] == kind]
            if lines:
                logger.warning(
                    f"The {label} '{named_input_path(filepath)}' of a Session 31-39 was read as the "
                    f"current version writes it: line(s) {', '.join(lines)} {reason}."
                )
    table_lines = [
        (line_no, raw_line)
        for line_no, raw_line in enumerate(text.split("\n"), start=1)
        if raw_line.strip()
    ]
    for position, (line_no, raw_line) in enumerate(table_lines):
        if raw_line.rstrip("\r").count("\t") + 1 > len(names):
            if position:  # The rows above, whose refusal comes first.
                rows(_literal_frame(table_lines[:position], names, options))
            raise FileParseError(
                "Malformed line in {label} '{file}' at line {line}: expected {columns} columns.",
                str(filepath), label=label, line=line_no, columns=len(names),
                diagnostic=table_invalid_diagnostic(line_no, column_count=len(names)),
            )
    return rows(_literal_frame(table_lines, names, options))


def _literal_frame(lines: list[tuple[int, str]], names: list[str], options: dict[str, Any]) -> pd.DataFrame:
    """The table of ``lines`` (each with its 1-based file line), as :func:`read_literal_table` reads them."""
    options = dict(options)
    options.setdefault("engine", "python")
    options.setdefault("on_bad_lines", "error")
    # Every cell is text, as the Web reads it: only an empty cell is missing, and pandas' NA strings ("NA", "None",
    # "null", "nan", ...) are values (OV-4635).
    options.setdefault("keep_default_na", False)
    if options.get("na_filter", True):
        options.setdefault("na_values", [""])
    frame = pd.read_csv(
        io.StringIO("\n".join(raw_line for _line_no, raw_line in lines)),
        sep="\t",
        header=None,
        names=names,
        dtype=str,
        quoting=csv.QUOTE_NONE,
        **options,
    )
    # One row per non-blank line; its index is the zero-based file line, so
    # ``index + 1`` in a later message is the line in the file.
    frame.index = pd.Index([line_no - 1 for line_no, _raw_line in lines])
    return frame
