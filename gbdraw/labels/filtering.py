#!/usr/bin/env python
# coding: utf-8

import logging
import os
import re
from collections.abc import Callable, Mapping, Sequence
from typing import Any, NamedTuple, Optional

import pandas as pd
from pandas import DataFrame

from ..core.text import xml_safe_text
from ..exceptions import GbdrawError, InputFileError, ValidationError
from ..io.filenames import FileParseError, named_input_path
from ..io.table_text import (
    LEGACY_TABLE_ROWS,
    invalid_table_regex,
    numbered_rows,
    read_literal_table,
    read_table_lines,
    refuse_earliest_line,
    refuse_missing_values,
    require_rule_tokens,
    strip_table_cell,
    table_text_lines,
    table_text_stream,
)
from ..render_stages import render_stage
from ..features.overrides import ResolvedFeatureOverride
from ..features.selector_values import (
    _matches_constraint,
    get_feature_hash as _get_feature_hash,
    get_feature_location_str as _get_feature_location_str,
    get_feature_qualifiers as _get_feature_qualifiers,
    get_feature_record_id as _get_feature_record_id,
    get_feature_record_location_str as _get_feature_record_location_str,
    get_feature_type as _get_feature_type,
    get_qualifier_values as _get_qualifier_values,
    normalize_qualifier_values as _normalize_qualifier_values,
)

logger = logging.getLogger(__name__)

DEFAULT_LABEL_PRIORITY = ["product", "gene", "locus_tag", "protein_id", "old_locus_tag", "note"]
# Compiled by ``preprocess_label_filtering`` from the attached tables. They are
# render artifacts, never user settings, and are recompiled whenever a table is
# attached (SE-08).
DERIVED_LABEL_FILTERING_KEYS = frozenset({"whitelist_map", "priority_map", "label_override_rules"})
_LABEL_OVERRIDE_REQUIRED_COLS = [
    "record_id",
    "feature_type",
    "qualifier",
    "value",
    "label_text",
]
_LABEL_OVERRIDE_HEADER = (
    "record_id",
    "feature_type",
    "qualifier",
    "value",
    "label_text",
)
_QUALIFIER_PRIORITY_COLS = ["feature_type", "priorities"]


def read_qualifier_priority_file(filepath: str) -> Optional[DataFrame]:
    if not filepath:
        return None

    required_cols = _QUALIFIER_PRIORITY_COLS

    def checked_rows(df: DataFrame) -> DataFrame:
        refuse_missing_values(df, required_cols, filepath)
        # The feature type loses the spaces and the U+FEFF around it, as the Web import reads it (OV-4574).
        df["feature_type"] = df["feature_type"].map(strip_table_cell, na_action="ignore")
        return df

    try:
        df = read_literal_table(
            filepath,
            names=required_cols,
            label="qualifier priority file",
            legacy_rows=LEGACY_TABLE_ROWS["qualifier-priority"],
            rows=checked_rows,
        )
    except GbdrawError:  # a gzip refusal stays typed: given_input_names names it
        raise
    except pd.errors.ParserError as e:
        raise FileParseError("Malformed line in qualifier priority file '{file}': {error}", filepath, error=e) from e
    except FileNotFoundError as e:
        raise InputFileError(f"Qualifier priority file not found: {e}") from e
    except Exception as e:
        raise FileParseError("Failed to read '{file}': {error}", filepath, error=e) from e

    logger.info(f"Successfully loaded qualifier priority from {named_input_path(filepath)}")
    return df


class QualifierPrioritySource(NamedTuple):
    """The qualifier priority a command names: its rules as the table their file would give, or a file to read."""

    table: DataFrame | None
    file: str | None


def _parse_qualifier_priority_rule(rule: str) -> tuple[str, str]:
    """``TYPE=QUALIFIER,...`` as the two cells of a row of the qualifier priority file."""

    feature_type, priorities = map(strip_table_cell, rule.split("=", 1))
    if not feature_type:
        raise ValidationError(
            f"missing feature type before '=' in {rule!r}; give TYPE=QUALIFIERS, for example CDS=gene,product",
            diagnostic={"code": "INPUT_INVALID", "reason": "REQUIRED"},
        )
    if not any(map(strip_table_cell, priorities.split(","))):
        raise ValidationError(
            f"missing qualifier after '=' in {rule!r}; give TYPE=QUALIFIERS, for example CDS=gene,product",
            diagnostic={"code": "INPUT_INVALID", "reason": "REQUIRED"},
        )
    if "=" in priorities:
        raise ValidationError(
            f"more than one '=' in {rule!r}; give one feature type per option and repeat the option: "
            "--qualifier_priority CDS=gene --qualifier_priority tRNA=product",
            diagnostic={"code": "INPUT_INVALID", "reason": "FIELDS"},
        )
    return feature_type, priorities


def _is_qualifier_priority_rule(value: str) -> bool:
    """Whether ``value`` is a rule: it holds ``=``, names no existing file, and has no folder in it."""

    # os.path.isfile, not Path.is_file: a rule may be longer than a file name can be.
    return "=" in value and not os.path.isfile(value) and not os.path.dirname(value)


def parse_qualifier_priority(values: Sequence[str]) -> QualifierPrioritySource:
    """The values given to ``--qualifier_priority``, in order: rules (``CDS=gene,product``) or files, not both.

    Any value that is no rule is a file, and its reader refuses one that does not exist. The last file counts. Of two
    rules for one feature type the last one counts, as of two rows of a file.
    """

    rules = [value for value in values if _is_qualifier_priority_rule(value)]
    files = [value for value in values if value not in rules]
    file = files[-1] or None if files else None
    if not rules:
        return QualifierPrioritySource(None, file)
    if file is not None:
        raise ValidationError(
            f"cannot combine file {file!r} and rule {rules[0]!r}; put the rule into the file as a tab-separated line, "
            "or give only rules",
            diagnostic={"code": "INPUT_INVALID", "reason": "FIELDS"},
        )
    rows = [_parse_qualifier_priority_rule(rule) for rule in rules]
    return QualifierPrioritySource(DataFrame(rows, columns=_QUALIFIER_PRIORITY_COLS), None)


def read_filter_list_file(filepath: str) -> Optional[DataFrame]:
    if not filepath:
        return None
    return _read_filter_list(filepath, read_table_lines)


def read_filter_list_text(text: str, name: str) -> DataFrame:
    """The Label whitelist table ``text`` read as :func:`read_filter_list_file` reads a file ``name`` holding it: the
    Web's check reads the text Generate's writer makes, or an imported file's text, with Generate's reader (OV-4645)."""
    return _read_filter_list(name, lambda _: table_text_lines(text))


def _read_filter_list(filepath: str, lines_of: Callable[[str], list[str]]) -> DataFrame:
    required_cols = ["feature_type", "qualifier", "keyword"]

    def checked_rows(df: DataFrame) -> DataFrame:
        # OV-350: an empty keyword cell is the empty pattern, which matches every
        # value of its qualifier. An empty feature type or qualifier, or a row
        # without a keyword cell, is still a missing value.
        refuse_missing_values(
            df.assign(**{column: df[column].mask(df[column] == "") for column in ("feature_type", "qualifier")}),
            required_cols,
            filepath,
        )
        return df

    try:
        df = read_literal_table(
            table_text_stream(lines_of(filepath)),
            names=required_cols,
            label="filter list file",
            filepath=filepath,
            legacy_rows=LEGACY_TABLE_ROWS["label-whitelist"],
            rows=checked_rows,
            na_filter=False,  # an empty cell is an empty string
        )
    except GbdrawError:  # a gzip refusal stays typed: given_input_names names it
        raise
    except pd.errors.ParserError as e:
        raise FileParseError("Malformed line in filter list file '{file}': {error}", filepath, error=e) from e
    except FileNotFoundError as e:
        raise InputFileError(f"Filter list file not found: {e}") from e
    except Exception as e:
        raise FileParseError("Failed to read '{file}': {error}", filepath, error=e) from e

    logger.info(f"Successfully loaded filter list from {named_input_path(filepath)}")
    return df


def read_label_override_file(filepath: str) -> Optional[DataFrame]:
    if not filepath:
        return None

    required_cols = _LABEL_OVERRIDE_REQUIRED_COLS

    def checked_rows(df: DataFrame) -> DataFrame:
        # Line by line, as the Web import checks them: the missing cells, then the empty tokens; the patterns are
        # compiled after every line passed (``_build_label_override_rules``, OV-4647).
        refuse_earliest_line(df, (
            lambda rows: refuse_missing_values(rows, required_cols, filepath),
            _label_override_rows,
        ))
        return df

    try:
        lines = read_table_lines(filepath)
    except FileNotFoundError as e:
        raise InputFileError(f"Label override file not found: {e}") from e

    try:
        df = read_literal_table(
            table_text_stream(lines),
            names=required_cols,
            label="label override file",
            filepath=filepath,
            rows=checked_rows,
            na_filter=False,  # an empty cell is an empty string
        )
    except GbdrawError:  # a gzip refusal stays typed: given_input_names names it
        raise
    except pd.errors.ParserError as e:
        raise FileParseError("Malformed line in label override file '{file}': {error}", filepath, error=e) from e
    except Exception as e:
        raise FileParseError("Failed to read '{file}': {error}", filepath, error=e) from e

    logger.info(f"Successfully loaded label override table from {named_input_path(filepath)}")
    return df






























def _is_label_override_header_row(
    record_id: str,
    feature_type: str,
    qualifier: str,
    value_pattern: str,
    label_text: str,
) -> bool:
    normalized = (
        record_id.strip().lower(),
        feature_type.strip().lower(),
        qualifier.strip().lower(),
        value_pattern.strip().lower(),
        label_text.strip().lower(),
    )
    if normalized == _LABEL_OVERRIDE_HEADER:
        return True

    return (
        normalized[0] in {"record_id", "record"}
        and normalized[1] == "feature_type"
        and normalized[2] in {"qualifier", "qualifier_key"}
        and normalized[3] in {"value", "qualifier_value_regex"}
        and normalized[4] == "label_text"
    )


class _LabelOverrideRow(NamedTuple):
    line: int
    record_id: str
    feature_type: str
    qualifier: str
    value_pattern: str
    label_text: str


def _label_override_rows(label_override_df: DataFrame) -> list[_LabelOverrideRow]:
    """The rules of a label override table with their 1-based lines, header rows left out; a rule with an empty token
    is refused at its line."""

    rows: list[_LabelOverrideRow] = []
    for idx, row in numbered_rows(label_override_df):
        record_id = strip_table_cell(str(getattr(row, "record_id", getattr(row, "record", "")) or ""))
        feature_type = strip_table_cell(str(getattr(row, "feature_type", "") or ""))
        qualifier = strip_table_cell(str(getattr(row, "qualifier", getattr(row, "qualifier_key", "")) or ""))
        value_pattern = strip_table_cell(str(getattr(row, "value", "") or ""))
        label_text = str(getattr(row, "label_text", "") or "")

        if _is_label_override_header_row(
            record_id=record_id,
            feature_type=feature_type,
            qualifier=qualifier,
            value_pattern=value_pattern,
            label_text=label_text,
        ):
            continue

        require_rule_tokens("label override", idx, (
            ("record_id", record_id), ("feature_type", feature_type),
            ("qualifier", qualifier), ("value regex", value_pattern),
        ))
        rows.append(_LabelOverrideRow(idx, record_id, feature_type, qualifier, value_pattern, label_text))
    return rows


def _build_label_override_rules(label_override_df: Optional[DataFrame]) -> Optional[list[dict[str, Any]]]:
    if label_override_df is None or label_override_df.empty:
        return None

    # Every rule's tokens are checked before any pattern, as the Web import checks every line before Python reads
    # the patterns (OV-4647).
    compiled_rules: list[dict[str, Any]] = []
    for row in _label_override_rows(label_override_df):
        try:
            pattern = re.compile(row.value_pattern, re.IGNORECASE)
        except re.error as e:
            raise invalid_table_regex("label override", row.line, row.value_pattern, e) from e

        compiled_rules.append(
            {
                "record_id": row.record_id,
                "feature_type": row.feature_type,
                "qualifier": row.qualifier,
                "qualifier_normalized": row.qualifier.lower(),
                "pattern": pattern,
                "label_text": row.label_text,
            }
        )

    return compiled_rules or None


def _build_whitelist_map(whitelist_df: Optional[DataFrame]) -> Optional[dict[str, dict[str, list[re.Pattern[str]]]]]:
    if whitelist_df is None or whitelist_df.empty:
        return None

    whitelist_map: dict[str, dict[str, list[re.Pattern[str]]]] = {}
    for idx, row in numbered_rows(whitelist_df):
        feature_type = strip_table_cell(str(getattr(row, "feature_type", "") or ""))
        qualifier = strip_table_cell(str(getattr(row, "qualifier", "") or "")).lower()
        value_pattern = strip_table_cell(str(getattr(row, "keyword", "") or ""))
        if not feature_type or not qualifier:
            continue

        try:
            pattern = re.compile(value_pattern, re.IGNORECASE)
        except re.error as e:
            raise invalid_table_regex("label whitelist", idx, value_pattern, e) from e

        whitelist_map.setdefault(feature_type, {}).setdefault(qualifier, []).append(pattern)

    return whitelist_map or None


def _matches_any_pattern(candidate: Optional[str], patterns: list[re.Pattern[str]]) -> bool:
    if candidate is None:
        return False
    return any(pattern.search(candidate) for pattern in patterns)




def _resolve_label_override(
    feature: Any,
    feature_type: str,
    qualifiers: dict,
    base_label: str,
    rules: list[dict[str, Any]],
    record_id: Optional[str],
    *,
    selector: dict | None = None,
) -> Optional[str]:
    resolved_record_id = _get_feature_record_id(feature, record_id)
    feature_location = None
    feature_hash = None
    record_location = None

    for rule in rules:
        if not _matches_constraint(rule["record_id"], resolved_record_id):
            continue
        if not _matches_constraint(rule["feature_type"], feature_type):
            continue

        qualifier_key = rule["qualifier_normalized"]
        pattern = rule["pattern"]
        replacement = rule["label_text"]

        if qualifier_key == "record_location":
            if record_location is None:
                record_location = selector.get("record_location") if selector is not None else _get_feature_record_location_str(feature, record_id)
            if record_location and pattern.search(record_location):
                return replacement
            continue

        if qualifier_key == "hash":
            if feature_hash is None:
                feature_hash = selector.get("hash") if selector is not None else _get_feature_hash(feature, record_id)
            if feature_hash and pattern.search(feature_hash):
                return replacement
            continue

        if qualifier_key == "location":
            if feature_location is None:
                feature_location = selector.get("location") if selector is not None else _get_feature_location_str(feature)
            if feature_location and pattern.search(feature_location):
                return replacement
            continue

        if qualifier_key == "label":
            # The label as drawn or as it is (OV-4561): the Web writes a row from the drawn text, and a row written
            # with the character itself, which matched the raw label before, keeps applying.
            drawn_label = xml_safe_text(base_label)
            if pattern.search(drawn_label) or (drawn_label != base_label and pattern.search(base_label)):
                return replacement
            continue

        values = _get_qualifier_values(qualifiers, rule["qualifier"])
        if any(pattern.search(value) for value in values):
            return replacement
    return None


def preprocess_label_filtering(label_filtering: Mapping[str, Any]) -> Mapping[str, Any]:
    """Return a new mapping with the whitelist, priority and override maps compiled."""

    # If already processed, return as-is unless label override rules still need compilation.
    override_df = label_filtering.get("label_override_df")
    if isinstance(override_df, str):
        override_df = None
    already_processed = {"whitelist_map", "priority_map"} <= label_filtering.keys()
    if already_processed and ("label_override_rules" in label_filtering or override_df is None):
        return label_filtering

    whitelist_df = label_filtering.get("whitelist_df")
    # Handle case where whitelist_df is a string (should be DataFrame or None)
    # This can happen if modify_config_dict overwrote a DataFrame with a string
    if isinstance(whitelist_df, str):
        whitelist_df = None
    whitelist_map = _build_whitelist_map(whitelist_df)

    priority_df = label_filtering.get("qualifier_priority_df")
    # Handle case where priority_df is a string (should be DataFrame or None)
    if isinstance(priority_df, str):
        priority_df = None
    if priority_df is not None and not priority_df.empty:
        priority_map = {}
        for row in priority_df.itertuples(index=False):
            priority_map[row.feature_type] = [p.strip() for p in row.priorities.split(",")]
    else:
        priority_map = {}

    label_override_rules = _build_label_override_rules(override_df)

    return {
        **label_filtering,
        "whitelist_map": whitelist_map,
        "priority_map": priority_map,
        "label_override_rules": label_override_rules,
    }


def label_filter_maps(label_filtering: Mapping[str, Any]) -> Mapping[str, Any]:
    """Return ``labels.filtering`` with its compiled maps (render stage ``label_filter_maps``).

    The config's own mapping is never written; every reader takes the mapping
    returned here.
    """

    return render_stage("label_filter_maps", preprocess_label_filtering, label_filtering)


def has_forced_label_overrides(label_filtering: dict) -> bool:
    """Return whether a per-feature override can show a label.

    A per-feature override is a label-override row with the ``hash`` qualifier.
    Non-empty text shows that feature's label, and empty text hides it; either
    decision takes precedence over label filters and the label display scope.
    """
    rules = label_filtering.get("label_override_rules")
    if rules is None and "label_override_rules" not in label_filtering:
        override_df = label_filtering.get("label_override_df")
        rules = _build_label_override_rules(override_df) if isinstance(override_df, DataFrame) else None
    return any(
        rule.get("qualifier_normalized") == "hash" and rule.get("label_text")
        for rule in rules or ()
    )


class FeatureLabel(NamedTuple):
    """One feature's label: the ``text`` drawn (empty: no label) and ``source_qualifier``.

    ``source_qualifier`` is the qualifier key, lower case, that the qualifier
    priority names the feature's label from (the first key of the priority with
    a value), also when an override table row or a per-feature edit replaced the
    text; None when no key of the priority has a value. How the label is drawn
    (``FeatureLabelStyle.font_style``) reads it.
    """

    text: str
    source_qualifier: Optional[str]


def get_label_text(
    feature: object,
    label_filtering: Mapping[str, Any],
    record_id: Optional[str] = None,
    *,
    overrides_only: bool = False,
    feature_override: ResolvedFeatureOverride | None = None,
) -> str:
    """Return the label text for one feature, or an empty string for no label (``feature_label``'s text)."""

    return feature_label(
        feature, label_filtering, record_id, overrides_only=overrides_only, feature_override=feature_override
    ).text


def feature_label(
    feature: object,
    label_filtering: Mapping[str, Any],
    record_id: Optional[str] = None,
    *,
    overrides_only: bool = False,
    feature_override: ResolvedFeatureOverride | None = None,
) -> FeatureLabel:
    """Return the label of one feature: its text, empty for no label, and the qualifier it is named from.

    ``overrides_only`` selects a feature outside the label display scope: only
    its per-feature override can give it a label. An identity-addressed
    ``feature_override`` decides before the tables: ``label_visibility="off"``
    hides the label; ``"on"`` shows its ``label_text``, else the qualifier text
    with the non-``hash`` rules applied, else its default label, regardless of
    scope and filters. ``label_text`` alone replaces the text of a label that is
    shown anyway; it never shows one.
    """
    visibility = getattr(feature_override, "label_visibility", None)
    if visibility == "off":
        return FeatureLabel("", None)
    text = getattr(feature_override, "label_text", None)
    if visibility == "on":
        unfiltered = {
            **label_filtering,
            "whitelist_map": None,
            "blacklist_keywords": (),
            "label_override_rules": [
                rule for rule in label_filtering.get("label_override_rules") or ()
                if rule.get("qualifier_normalized") != "hash"
            ],
        }
        label, source = _label_text(feature, unfiltered, record_id)
        return FeatureLabel(text or label or str(getattr(feature_override, "default_label", "")), source)
    label, source = _label_text(feature, label_filtering, record_id, overrides_only=overrides_only)
    return FeatureLabel(text if label and text else label, source)


def priority_label(
    feature_type: str, qualifiers: Mapping[str, object], priority_map: Mapping[str, Sequence[str]]
) -> tuple[str, Optional[str]]:
    """The label the qualifier priority names a feature of ``feature_type`` from, before any table or edit: the first
    value of the first qualifier of its priority (``priority_map``'s, else :data:`DEFAULT_LABEL_PRIORITY`) that has
    one, as the qualifier holds it, and that key in lower case; ``("", None)`` when no key of the priority has a
    value. The label every diagram draws and the Web's label rule read (``catalog_sequences``) both start here."""

    for key in priority_map.get(feature_type, DEFAULT_LABEL_PRIORITY):
        values = _get_qualifier_values(qualifiers, key)
        if values:
            return values[0], str(key).lower()
    return "", None


def _label_text(
    feature: Any,
    label_filtering: Mapping,
    record_id: Optional[str] = None,
    *,
    overrides_only: bool = False,
) -> tuple[str, Optional[str]]:
    """The label text and the qualifier key (lower case) the priority names it from."""

    feature_type = _get_feature_type(feature)
    qualifiers = _get_feature_qualifiers(feature)
    whitelist_map = label_filtering.get("whitelist_map")
    blacklist = label_filtering.get("blacklist_keywords", [])
    priority_map = label_filtering.get("priority_map", {})
    label_override_rules = label_filtering.get("label_override_rules")
    hash_rules = None
    non_hash_rules = None
    if label_override_rules:
        hash_rules = [rule for rule in label_override_rules if rule.get("qualifier_normalized") == "hash"]
        non_hash_rules = [rule for rule in label_override_rules if rule.get("qualifier_normalized") != "hash"]

    final_label, source = priority_label(feature_type, qualifiers, priority_map)

    # Hash-based per-feature overrides are highest priority and can bypass whitelist/blacklist filters.
    if hash_rules:
        hash_override_text = _resolve_label_override(
            feature=feature,
            feature_type=feature_type,
            qualifiers=qualifiers,
            base_label=final_label,
            rules=hash_rules,
            record_id=record_id,
        )
        if hash_override_text is not None:
            return hash_override_text, source

    if overrides_only:
        return "", source

    if whitelist_map:
        is_eligible = False
        rules = whitelist_map.get(feature_type, {})
        if not isinstance(rules, dict):
            rules = {}

        hash_patterns = rules.get("hash", [])
        if hash_patterns:
            feature_hash = _get_feature_hash(feature, record_id)
            if _matches_any_pattern(feature_hash, hash_patterns):
                is_eligible = True

        if not is_eligible:
            record_location_patterns = rules.get("record_location", [])
            if record_location_patterns:
                feature_record_location = _get_feature_record_location_str(feature, record_id)
                if _matches_any_pattern(feature_record_location, record_location_patterns):
                    is_eligible = True

        if not is_eligible:
            location_patterns = rules.get("location", [])
            if location_patterns:
                feature_location = _get_feature_location_str(feature)
                if _matches_any_pattern(feature_location, location_patterns):
                    is_eligible = True

        if not is_eligible:
            for key, values in qualifiers.items():
                normalized_values = _normalize_qualifier_values(values)
                qualifier_key = str(key).lower()
                patterns = rules.get(qualifier_key, [])
                if patterns and any(_matches_any_pattern(value, patterns) for value in normalized_values):
                    is_eligible = True
                    break
        if not is_eligible:
            return "", source

    # Keyword and label both as drawn (OV-4561): a keyword typed as the label appears, or written with the
    # character itself, hides it.
    if not whitelist_map and any(
        xml_safe_text(str(bl)).lower() in xml_safe_text(final_label).lower() for bl in blacklist
    ):
        return "", source

    if non_hash_rules:
        override_text = _resolve_label_override(
            feature=feature,
            feature_type=feature_type,
            qualifiers=qualifiers,
            base_label=final_label,
            rules=non_hash_rules,
            record_id=record_id,
        )
        if override_text is not None:
            return override_text, source

    return final_label, source


__all__ = [
    "DERIVED_LABEL_FILTERING_KEYS",
    "FeatureLabel",
    "feature_label",
    "get_label_text",
    "has_forced_label_overrides",
    "label_filter_maps",
    "parse_qualifier_priority",
    "preprocess_label_filtering",
    "read_filter_list_file",
    "read_label_override_file",
    "read_qualifier_priority_file",
]


