"""TSV input for annotation sets."""

from __future__ import annotations

import csv
import logging
from dataclasses import fields
from pathlib import Path
from typing import Callable, Literal, Sequence, TypeVar, cast

import pandas as pd
from pandas import DataFrame

from gbdraw.core.numeric import parse_ascii_float, parse_ascii_integer
from gbdraw.exceptions import ValidationError, stated_diagnostic
from gbdraw.io.filenames import FileValidationError
from gbdraw.io.record_select import parse_record_selector
from gbdraw.io.table_text import read_table_lines, strip_table_cell, table_invalid_diagnostic

from .models import (
    AnnotationSet,
    CoordinateSpan,
    FeatureSpan,
    HatchStyle,
    RegionAnnotation,
    RegionAnnotationStyle,
    duplicate_annotation_id,
    parse_feature_selector,
)


logger = logging.getLogger(__name__)


ANNOTATION_TABLE_REQUIRED_COLUMNS = frozenset({"set_id", "id", "mark"})
ANNOTATION_TABLE_COORDINATE_COLUMNS = frozenset(
    {"record", "start", "end", "coordinate_space", "wraps_origin", "out_of_bounds"}
)
ANNOTATION_TABLE_FEATURE_COLUMNS = frozenset(
    {"record", "feature_selector", "envelope", "circular_path"}
)
ANNOTATION_TABLE_OPTIONAL_COLUMNS = frozenset(
    {
        "label",
        "lane",
        "legend_label",
        "stroke",
        "stroke_width",
        "stroke_dasharray",
        "line_cap",
        "fill",
        "fill_opacity",
        "hatch_angle",
        "hatch_spacing",
        "hatch_color",
        "hatch_width",
        "hatch_cross",
        "label_color",
        "label_font_size",
        "label_orientation",
        "label_position",
        "label_offset",
    }
)
ANNOTATION_TABLE_COLUMNS = (
    ANNOTATION_TABLE_REQUIRED_COLUMNS
    | ANNOTATION_TABLE_COORDINATE_COLUMNS
    | ANNOTATION_TABLE_FEATURE_COLUMNS
    | ANNOTATION_TABLE_OPTIONAL_COLUMNS
)


def _text(row: pd.Series, column: str) -> str:
    value = row.get(column, "")
    if value is None or pd.isna(value):
        return ""
    return strip_table_cell(str(value))


def _error(
    row_number: int, column: str, message: str, reason: str | None = None, *, diagnosed: bool = True
) -> ValidationError:
    """The refusal of one cell; ``diagnosed=False`` leaves its meaning to the cause it is raised from."""

    diagnostic = table_invalid_diagnostic(row_number, column, reason) if diagnosed else None
    return ValidationError(f"Annotation table row {row_number}, column {column!r}: {message}", diagnostic=diagnostic)


def _row_error(row_number: int, exc: ValidationError) -> ValidationError:
    """``exc``, a refusal of a row's values, located at that row; it keeps the field and reason ``exc`` states."""

    stated = stated_diagnostic(exc) or {}
    field, reason = stated.get("field"), stated.get("reason")
    return ValidationError(
        f"Annotation table row {row_number}: {exc}",
        diagnostic=table_invalid_diagnostic(
            row_number,
            field if isinstance(field, str) else None,
            reason if isinstance(reason, str) else None,
        ),
    )


_Built = TypeVar("_Built")


def _in_row(row_number: int, build: Callable[[], _Built]) -> _Built:
    """``build()``, whose refusal (a model's own check, which names no row) is located at the row.

    Call it only with the construction itself: a refusal this module raises already names its row and cell.
    """

    try:
        return build()
    except ValidationError as exc:
        raise _row_error(row_number, exc) from exc


def _bool(text: str, *, row_number: int, column: str, default: bool = False) -> bool:
    if not text:
        return default
    normalized = text.lower()
    if normalized in {"1", "true", "yes", "on"}:
        return True
    if normalized in {"0", "false", "no", "off"}:
        return False
    raise _error(row_number, column, "expected true/false", "BOOLEAN")


def _number(text: str, *, row_number: int, column: str, integer: bool = False):
    value = parse_ascii_integer(text.strip()) if integer else parse_ascii_float(text)
    if value is None:
        kind, reason = ("an integer", "INTEGER") if integer else ("a number", "FINITE")
        raise _error(row_number, column, f"expected {kind}, got {text!r}", reason)
    return value


def _style(row: pd.Series, row_number: int) -> RegionAnnotationStyle | None:
    style_columns = {
        "stroke",
        "stroke_width",
        "stroke_dasharray",
        "line_cap",
        "fill",
        "fill_opacity",
        "label_color",
        "label_font_size",
        "label_orientation",
        "label_position",
        "label_offset",
    }
    hatch_columns = {"hatch_angle", "hatch_spacing", "hatch_color", "hatch_width", "hatch_cross"}
    if not any(_text(row, column) for column in style_columns | hatch_columns):
        return None

    defaults = RegionAnnotationStyle()
    kwargs = {field.name: getattr(defaults, field.name) for field in fields(RegionAnnotationStyle)}
    if _text(row, "stroke"):
        kwargs["stroke"] = _text(row, "stroke")
    if _text(row, "stroke_width"):
        kwargs["stroke_width"] = _number(_text(row, "stroke_width"), row_number=row_number, column="stroke_width")
    if _text(row, "stroke_dasharray"):
        raw = _text(row, "stroke_dasharray").replace(",", " ")
        kwargs["stroke_dasharray"] = tuple(
            _number(item, row_number=row_number, column="stroke_dasharray")
            for item in raw.split()
        )
    if _text(row, "line_cap"):
        kwargs["line_cap"] = _text(row, "line_cap").lower()
    if "fill" in row.index and _text(row, "fill"):
        kwargs["fill"] = _text(row, "fill")
    if _text(row, "fill_opacity"):
        kwargs["fill_opacity"] = _number(_text(row, "fill_opacity"), row_number=row_number, column="fill_opacity")
    if _text(row, "label_color"):
        kwargs["label_color"] = _text(row, "label_color")
    if _text(row, "label_font_size"):
        kwargs["label_font_size"] = _number(_text(row, "label_font_size"), row_number=row_number, column="label_font_size")
    if _text(row, "label_orientation"):
        kwargs["label_orientation"] = _text(row, "label_orientation").lower()
    if _text(row, "label_position"):
        kwargs["label_position"] = _text(row, "label_position").lower()
    if _text(row, "label_offset"):
        kwargs["label_offset"] = _number(_text(row, "label_offset"), row_number=row_number, column="label_offset")

    if any(_text(row, column) for column in hatch_columns):
        hatch_defaults = HatchStyle()
        angle = (
            _number(_text(row, "hatch_angle"), row_number=row_number, column="hatch_angle")
            if _text(row, "hatch_angle")
            else hatch_defaults.angle
        )
        spacing = (
            _number(_text(row, "hatch_spacing"), row_number=row_number, column="hatch_spacing")
            if _text(row, "hatch_spacing")
            else hatch_defaults.spacing
        )
        width = (
            _number(_text(row, "hatch_width"), row_number=row_number, column="hatch_width")
            if _text(row, "hatch_width")
            else hatch_defaults.width
        )
        cross = _bool(
            _text(row, "hatch_cross"),
            row_number=row_number,
            column="hatch_cross",
            default=hatch_defaults.cross,
        )
        kwargs["hatch"] = _in_row(
            row_number,
            lambda: HatchStyle(
                angle=angle,
                spacing=spacing,
                color=_text(row, "hatch_color") or hatch_defaults.color,
                width=width,
                cross=cross,
            ),
        )
    return _in_row(row_number, lambda: RegionAnnotationStyle(**kwargs))


def _target(
    row: pd.Series,
    row_number: int,
    *,
    mode: Literal["circular", "linear"] | None,
):
    has_coordinates = bool(_text(row, "start") or _text(row, "end"))
    has_features = bool(_text(row, "feature_selector"))
    if has_coordinates == has_features:
        raise _error(
            row_number,
            "start/feature_selector",
            "provide exactly one coordinate target or feature_selector target",
        )
    record_text = _text(row, "record")
    try:
        record = parse_record_selector(record_text or None)
    except ValueError as exc:
        # The record selector's refusal states what the cell needs (classified from the cause).
        raise _error(row_number, "record", str(exc), diagnosed=False) from exc

    if has_coordinates:
        missing = next((column for column in ("start", "end") if not _text(row, column)), None)
        if missing is not None:
            raise _error(row_number, missing, "both start and end are required", "REQUIRED")
        wraps = _bool(
            _text(row, "wraps_origin"),
            row_number=row_number,
            column="wraps_origin",
        )
        start = _number(_text(row, "start"), row_number=row_number, column="start", integer=True)
        end = _number(_text(row, "end"), row_number=row_number, column="end", integer=True)
        return _in_row(
            row_number,
            lambda: CoordinateSpan(
                record=record,
                start=start,
                end=end,
                # Casts below satisfy the checker; CoordinateSpan.__post_init__ validates them.
                coordinate_space=cast(
                    'Literal["source", "local"]',
                    (_text(row, "coordinate_space") or "source").lower(),
                ),
                wraps_origin=wraps,
                out_of_bounds=cast(
                    'Literal["clip", "skip", "error"]',
                    (_text(row, "out_of_bounds") or "clip").lower(),
                ),
            ),
        )

    raw_selectors = _text(row, "feature_selector")
    selector_parts = [item.strip() for item in raw_selectors.split(";") if item.strip()]
    return _in_row(
        row_number,
        lambda: FeatureSpan(
            record=record,
            selectors=tuple(parse_feature_selector(item) for item in selector_parts),
            # Casts satisfy the checker; FeatureSpan.__post_init__ validates them.
            envelope=cast(
                'Literal["outer_bounds", "segments"]',
                (_text(row, "envelope") or "outer_bounds").lower(),
            ),
            circular_path=cast(
                'Literal["shortest", "forward", "reverse"]',
                (_text(row, "circular_path") or "shortest").lower(),
            ),
        ),
    )


def _validate_header(columns) -> list[str]:
    # A header cell loses the spaces and the U+FEFF at both ends, as the Web reads it (``table-codec.js``).
    header = [strip_table_cell(str(column)) for column in columns]
    missing = ANNOTATION_TABLE_REQUIRED_COLUMNS - set(header)
    if missing:
        raise ValidationError(
            f"Annotation table is missing required columns: {', '.join(sorted(missing))}.",
            diagnostic=table_invalid_diagnostic(reason="FIELDS"),
        )
    if len(set(header)) != len(header):
        raise ValidationError(
            "Annotation table has duplicate columns after normalization.", diagnostic=table_invalid_diagnostic()
        )
    return header


def annotation_sets_from_dataframe(
    dataframe: DataFrame,
    *,
    mode: Literal["circular", "linear"] | None = None,
) -> tuple[AnnotationSet, ...]:
    """Validate a materialized table and preserve first set appearance order.

    A refusal names the row at integer index ``i`` as row ``i + 2``, the line it holds in a TSV file whose
    header is line 1; under another index, by its position the same way.
    """

    if not isinstance(dataframe, DataFrame):
        raise ValidationError("Annotation table must be a pandas DataFrame.")
    row_numbers = [
        index + 2 if isinstance(index, int) else position + 2 for position, index in enumerate(dataframe.index)
    ]
    return _annotation_sets(dataframe, row_numbers, mode=mode)


def _annotation_sets(
    dataframe: DataFrame,
    row_numbers: Sequence[int],
    *,
    mode: Literal["circular", "linear"] | None,
) -> tuple[AnnotationSet, ...]:
    """The sets of ``dataframe``; a refusal names row ``k`` by ``row_numbers[k]``."""

    header = _validate_header(dataframe.columns)
    unknown = [column for column in header if column not in ANNOTATION_TABLE_COLUMNS]
    normalized = dataframe.copy()
    normalized.columns = header
    normalized = normalized.loc[:, [column for column in header if column in ANNOTATION_TABLE_COLUMNS]]
    grouped: dict[str, list[RegionAnnotation]] = {}
    for row_number, (_index, row) in zip(row_numbers, normalized.iterrows()):
        set_id = _text(row, "set_id")
        annotation_id = _text(row, "id")
        if not set_id:
            raise _error(row_number, "set_id", "value cannot be empty", "REQUIRED")
        if not annotation_id:
            raise _error(row_number, "id", "value cannot be empty", "REQUIRED")
        mark = _text(row, "mark").lower()
        if not mark:
            raise _error(row_number, "mark", "value cannot be empty", "REQUIRED")
        lane_text = _text(row, "lane")
        target = _target(row, row_number, mode=mode)
        lane = _number(lane_text, row_number=row_number, column="lane", integer=True) if lane_text else None
        style = _style(row, row_number)
        annotation = _in_row(
            row_number,
            lambda: RegionAnnotation(
                id=annotation_id,
                target=target,
                label=_text(row, "label"),
                # RegionAnnotation.__post_init__ validates the mark.
                mark=cast('Literal["line", "bracket", "band", "highlight"]', mark),
                lane=lane,
                style=style,
                legend_label=_text(row, "legend_label") or None,
            ),
        )
        if any(item.id == annotation_id for item in grouped.get(set_id, ())):
            # AnnotationSet's own refusal, at this row as every model refusal of a row, so a later line's error does
            # not come first (OV-4647).
            raise _row_error(row_number, duplicate_annotation_id(annotation_id, set_id))
        grouped.setdefault(set_id, []).append(annotation)

    sets = tuple(AnnotationSet(id=set_id, annotations=tuple(items)) for set_id, items in grouped.items())
    if unknown:
        logger.warning(
            "Ignored annotation table columns: %s. These columns are not saved in Sessions or TSV re-export.",
            ", ".join(unknown),
        )
    return sets


# The refusal of an annotation table that cannot be read; ``{file!r}`` names it as the user gave it in a replay.
_UNREADABLE_TABLE = "Unable to read annotation table {file!r}: {error}"


def read_annotation_table(
    path: str | Path,
    *,
    mode: Literal["circular", "linear"] | None = None,
) -> tuple[AnnotationSet, ...]:
    """Read a UTF-8 TSV annotation table into typed annotation sets."""

    try:
        # A ``"`` is part of the cell value and a whole-line ``#`` comment is skipped,
        # as in the other TSV tables (OV-24, OV-26).
        # Without quoting a row is one line, and read_table_lines keeps each line's position: a refusal names
        # the row by its line in the file.
        reader = csv.reader(read_table_lines(str(path)), delimiter="\t", quoting=csv.QUOTE_NONE)
        rows = ((line, row) for line, row in enumerate(reader, start=1) if any(cell.strip() for cell in row))
        first = next(rows, None)
        if first is None:  # An empty file, or one of only comments and blank lines, holds no annotations (the Web's).
            return ()
        header = _validate_header(first[1])
        values: list[list[str]] = []
        row_numbers: list[int] = []
        for row_number, row in rows:
            if len(row) != len(header):
                if values:  # The rows above, whose refusal comes first: lines are checked in file order (OV-4647).
                    _annotation_sets(pd.DataFrame(values, columns=header), row_numbers, mode=mode)
                raise ValidationError(
                    f"Annotation table row {row_number}: expected {len(header)} columns, got {len(row)}.",
                    diagnostic=table_invalid_diagnostic(row_number, column_count=len(header)),
                )
            values.append(row)
            row_numbers.append(row_number)
    except ValidationError:
        raise
    except OSError as exc:  # A missing or unreadable file; read_table_lines refuses bytes that are not UTF-8.
        raise FileValidationError(
            _UNREADABLE_TABLE, path, error=exc, diagnostic={"code": "INPUT_UNREADABLE"}
        ) from exc
    except csv.Error as exc:  # A cell longer than the csv module's field limit.
        raise FileValidationError(_UNREADABLE_TABLE, path, error=exc, diagnostic=table_invalid_diagnostic()) from exc
    return _annotation_sets(pd.DataFrame(values, columns=header), row_numbers, mode=mode)


__all__ = [
    "ANNOTATION_TABLE_COLUMNS",
    "ANNOTATION_TABLE_REQUIRED_COLUMNS",
    "annotation_sets_from_dataframe",
    "read_annotation_table",
]
