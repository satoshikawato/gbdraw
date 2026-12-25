#!/usr/bin/env python
# coding: utf-8

from __future__ import annotations

import logging
import re
import warnings
from collections.abc import Mapping
from typing import Any, NamedTuple, Optional, Sequence

import pandas as pd
from pandas import DataFrame

from ..exceptions import GbdrawError, InputFileError, ValidationError
from ..io.filenames import FileParseError, named_input_path
from ..io.table_text import (
    invalid_table_regex,
    numbered_rows,
    read_literal_table,
    read_table_lines,
    refuse_earliest_line,
    refuse_missing_values,
    require_rule_tokens,
    strip_table_cell,
    table_invalid_diagnostic,
    table_text_stream,
)
from .query import FeatureQuery
from .selector_values import (
    _matches_constraint,
    feature_matches_specific_color_rule,
    get_feature_record_id,
    get_feature_type,
)

logger = logging.getLogger(__name__)

_FEATURE_VISIBILITY_REQUIRED_COLS = [
    "record_id",
    "feature_type",
    "qualifier",
    "value",
    "action",
]
_FEATURE_VISIBILITY_HEADER = (
    "record_id",
    "feature_type",
    "qualifier",
    "value",
    "action",
)

_SHOW_ACTION_TOKENS = {"show", "on"}
_HIDE_ACTION_TOKENS = {"hide", "off", "false", "0"}
_EXCLUDE_MATCHING_ACTION_TOKENS = {"exclude_matching"}


def read_feature_visibility_file(filepath: str) -> Optional[DataFrame]:
    if not filepath:
        return None

    required_cols = _FEATURE_VISIBILITY_REQUIRED_COLS

    def checked_rows(df: DataFrame) -> DataFrame:
        # Line by line, as the Web import checks them: the missing cells, then the empty tokens and the action; the
        # patterns are compiled after every line passed (``compile_feature_visibility_rules``, OV-4647).
        refuse_earliest_line(df, (
            lambda rows: refuse_missing_values(rows, required_cols, filepath),
            _feature_visibility_rows,
        ))
        return df

    try:
        lines = read_table_lines(filepath)
    except FileNotFoundError as e:
        raise InputFileError(f"Feature visibility file not found: {e}") from e

    try:
        df = read_literal_table(
            table_text_stream(lines),
            names=required_cols,
            label="feature visibility file",
            filepath=filepath,
            rows=checked_rows,
            na_filter=False,  # an empty cell is an empty string
        )
    except GbdrawError:
        raise
    except pd.errors.ParserError as e:
        raise FileParseError("Malformed line in feature visibility file '{file}': {error}", filepath, error=e) from e
    except Exception as e:
        raise FileParseError("Failed to read '{file}': {error}", filepath, error=e) from e

    logger.info(f"Successfully loaded feature visibility table from {named_input_path(filepath)}")
    return df


def _is_feature_visibility_header_row(
    record_id: str,
    feature_type: str,
    qualifier: str,
    value_pattern: str,
    action: str,
) -> bool:
    normalized = (
        record_id.strip().lower(),
        feature_type.strip().lower(),
        qualifier.strip().lower(),
        value_pattern.strip().lower(),
        action.strip().lower(),
    )
    if normalized == _FEATURE_VISIBILITY_HEADER:
        return True

    return (
        normalized[0] in {"record_id", "record"}
        and normalized[1] == "feature_type"
        and normalized[2] in {"qualifier", "qualifier_key"}
        and normalized[3] in {"value", "qualifier_value_regex"}
        and normalized[4] == "action"
    )


def _normalize_visibility_action(action: str, row_idx: int) -> str:
    normalized = str(action or "").strip().lower()
    if normalized in _SHOW_ACTION_TOKENS:
        return "show"
    if normalized in _HIDE_ACTION_TOKENS:
        return "off"
    if normalized in _EXCLUDE_MATCHING_ACTION_TOKENS:
        return "exclude_matching"
    if normalized == "suppress":  # deprecated: ``compile_feature_visibility_rules`` warns
        return "suppress"
    raise ValidationError(
        f"Invalid action in feature visibility table at row {row_idx}: '{action}'. "
        "Use show, off, or exclude_matching. Accepted aliases are on, hide, "
        "false, and 0; suppress is deprecated and maps to exclude_matching.",
        diagnostic=table_invalid_diagnostic(row_idx, "action", "VISIBILITY_ACTION"),
    )


class _FeatureVisibilityRow(NamedTuple):
    line: int
    record_id: str
    feature_type: str
    qualifier: str
    value_pattern: str
    action: str


def _feature_visibility_rows(feature_visibility_df: DataFrame) -> list[_FeatureVisibilityRow]:
    """The rules of a feature visibility table with their 1-based lines and normalized actions, header rows left out;
    a rule with an empty token or an unknown action is refused at its line."""

    rows: list[_FeatureVisibilityRow] = []
    for idx, row in numbered_rows(feature_visibility_df):
        record_id = strip_table_cell(str(getattr(row, "record_id", getattr(row, "record", "")) or ""))
        feature_type = strip_table_cell(str(getattr(row, "feature_type", "") or ""))
        qualifier = strip_table_cell(str(getattr(row, "qualifier", getattr(row, "qualifier_key", "")) or ""))
        value_pattern = strip_table_cell(str(getattr(row, "value", "") or ""))
        action = strip_table_cell(str(getattr(row, "action", "") or ""))

        if _is_feature_visibility_header_row(
            record_id=record_id,
            feature_type=feature_type,
            qualifier=qualifier,
            value_pattern=value_pattern,
            action=action,
        ):
            continue

        require_rule_tokens("feature visibility", idx, (
            ("record_id", record_id), ("feature_type", feature_type),
            ("qualifier", qualifier), ("value regex", value_pattern),
        ))
        rows.append(_FeatureVisibilityRow(
            idx, record_id, feature_type, qualifier, value_pattern, _normalize_visibility_action(action, idx)
        ))
    return rows


def compile_feature_visibility_rules(
    feature_visibility_df: Optional[DataFrame],
) -> Optional[list[dict[str, Any]]]:
    if feature_visibility_df is None or feature_visibility_df.empty:
        return None

    # Every rule's tokens and action are checked before any pattern, as the Web import checks every line before
    # Python reads the patterns (OV-4647).
    compiled_rules: list[dict[str, Any]] = []
    for row in _feature_visibility_rows(feature_visibility_df):
        try:
            re.compile(row.value_pattern, re.IGNORECASE)
        except re.error as e:
            raise invalid_table_regex("feature visibility", row.line, row.value_pattern, e) from e
        if row.action == "suppress":
            message = (
                "The feature visibility action 'suppress' is deprecated; "
                "use 'exclude_matching' instead."
            )
            warnings.warn(message, DeprecationWarning, stacklevel=2)
            logger.warning("%s", message)

        compiled_rules.append(
            {
                "record_id": row.record_id,
                "query": FeatureQuery(row.feature_type, row.qualifier, row.value_pattern),
                "action": "exclude_matching" if row.action == "suppress" else row.action,
            }
        )

    return compiled_rules or None




def _first_matching_visibility_rule(
    feature: Any,
    feature_visibility_rules: Optional[list[dict[str, Any]]],
    record_id: Optional[str] = None,
    selector: Optional[dict[str, Any]] = None,
) -> Optional[dict[str, Any]]:
    if not feature_visibility_rules:
        return None

    resolved_record_id = get_feature_record_id(feature, record_id)

    for rule in feature_visibility_rules:
        if not _matches_constraint(str(rule["record_id"]), resolved_record_id):
            continue
        query: FeatureQuery = rule["query"]
        if not query.matches(feature, record_id=resolved_record_id, selector=selector):
            continue
        return rule
    return None


def resolve_candidate_feature_types(
    selected_features_set: Sequence[str] | set[str] | None,
    *,
    color_table: Optional[DataFrame] = None,
    feature_visibility_table: Optional[DataFrame] = None,
) -> tuple[set[str], bool]:
    """Return GFF3 candidate feature types and whether all types are required."""

    candidate_types = {
        str(feature_type).strip()
        for feature_type in (selected_features_set or [])
        if str(feature_type).strip()
    }

    for table in (color_table, feature_visibility_table):
        if table is None or table.empty or "feature_type" not in table.columns:
            continue
        for raw_feature_type in table["feature_type"]:
            feature_type = str(raw_feature_type or "").strip()
            if not feature_type or feature_type.lower() == "feature_type":
                continue
            if feature_type == "*":
                return candidate_types, True
            candidate_types.add(feature_type)

    return candidate_types, False


def should_render_feature(
    feature: Any,
    selected_features_set: Sequence[str] | set[str] | None,
    feature_visibility_rules: Optional[list[dict[str, Any]]] = None,
    record_id: Optional[str] = None,
    specific_color_rules: Optional[Mapping] = None,
    feature_override: Any = None,
    *,
    instance: Optional[str],
) -> bool:
    """Decide whether a feature is drawn.

    ``instance`` is the feature's instance (``ids.feature_instances``), which a
    `hash` color rule that keeps an unselected feature type drawn may name.

    A ``feature_override`` (identity row) decides before the table rules: ``on``
    draws, ``off`` hides, and ``exclude_matching`` skips the rules and keeps the
    feature-type selection.
    """
    mode = getattr(feature_override, "feature_visibility", None)
    if mode in ("on", "off"):
        return mode == "on"
    feature_type = get_feature_type(feature)
    selected_set = {str(feature_name) for feature_name in (selected_features_set or [])}

    # Keep legacy behavior when no feature filter is provided.
    if not selected_set:
        base_visible = True
    else:
        base_visible = feature_type in selected_set
        if not base_visible and specific_color_rules:
            base_visible = feature_matches_specific_color_rule(
                feature,
                specific_color_rules,
                record_id=record_id,
                instance=instance,
            )

    rule = None if mode == "exclude_matching" else _first_matching_visibility_rule(
        feature,
        feature_visibility_rules,
        record_id=record_id,
    )
    if rule is not None:
        action = str(rule["action"])
        if action == "show":
            return True
        if action == "off":
            return False

    return base_visible


def should_include_feature_in_analysis(
    feature: Any,
    feature_visibility_rules: Optional[list[dict[str, Any]]] = None,
    record_id: Optional[str] = None,
    feature_override: Any = None,
) -> bool:
    mode = getattr(feature_override, "feature_visibility", None)
    if mode is not None:
        return mode == "on"
    rule = _first_matching_visibility_rule(
        feature,
        feature_visibility_rules,
        record_id=record_id,
    )
    return not (rule is not None and str(rule["action"]) in {"off", "exclude_matching"})


__all__ = [
    "compile_feature_visibility_rules",
    "read_feature_visibility_file",
    "resolve_candidate_feature_types",
    "should_include_feature_in_analysis",
    "should_render_feature",
]
