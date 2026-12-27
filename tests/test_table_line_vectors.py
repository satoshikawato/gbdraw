"""The lines of every text table, read by Python as the Web reads them (tests/fixtures/table-line-vectors.json).

The Web twin is tests/web/table-line-vectors.test.mjs; both read each vector's text and compare the outcome: the
feature types (annotation set ids; for Specific colors the type, qualifier and value) of the rows drawn, in order, or
the 1-based line of the first refusal. A vector with ``cells`` compares every key cell of each rule instead. A cell
Python compiles as a regular expression is Python's alone to decide (`regexCases`): the command line and Python's check
of the rows the Web import sends give the same outcome.
"""

from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Callable

import pytest

from gbdraw.annotations.io import read_annotation_table
from gbdraw.exceptions import GbdrawError
from gbdraw.features.colors import build_specific_color_rules
from gbdraw.features.visibility import compile_feature_visibility_rules, read_feature_visibility_file
from gbdraw.io.colors import read_color_table, read_default_color_overrides
from gbdraw.io.table_text import legacy_table_rows, read_table_lines, strip_table_cell, table_text_lines
from gbdraw.labels.filtering import (
    _build_label_override_rules,
    _build_whitelist_map,
    read_filter_list_file,
    read_label_override_file,
    read_qualifier_priority_file,
)
from gbdraw.web_support.rule_matching import evaluate_rules

VECTORS = json.loads((Path(__file__).parent / "fixtures" / "table-line-vectors.json").read_text(encoding="utf-8"))


def _default_colors(path: str) -> list[list[str]]:
    overrides = read_default_color_overrides(path)  # it checks every color (check_default_colors)
    return [[str(feature_type)] for feature_type in overrides["feature_type"]]


def _qualifier_priority(path: str) -> list[list[str]]:
    # Python keeps a `feature_type<TAB>priorities` header as the rule of a type no feature has; the Web skips it.
    return [
        [str(row.feature_type)]
        for row in read_qualifier_priority_file(path).itertuples()
        if (row.feature_type.strip().lower(), row.priorities.strip().lower()) != ("feature_type", "priorities")
    ]


def _specific_colors(path: str) -> list[list[str]]:
    # The rows as Generate reads them: the table, then its patterns compiled.
    table = read_color_table(path)
    build_specific_color_rules(table)
    return table[["feature_type", "qualifier_key", "value"]].astype(str).values.tolist()


def _label_whitelist(path: str) -> list[list[str]]:
    # As for Qualifier priority, the `feature_type<TAB>qualifier<TAB>keyword` header is a rule of no feature's type.
    whitelist = _build_whitelist_map(read_filter_list_file(path)) or {}
    return [
        [feature_type, qualifier, pattern.pattern]
        for feature_type, qualifiers in whitelist.items()
        if feature_type.lower() != "feature_type"
        for qualifier, patterns in qualifiers.items()
        for pattern in patterns
    ]


# The cell of the feature type, where it is not the first key cell.
TYPE_CELL = {"feature-visibility": 1, "label-override": 1}
# The key cells of each rule a reader keeps, in column order.
READERS: dict[str, Callable[[str], list[list[str]]]] = {
    "default-colors": _default_colors,
    "specific-colors": _specific_colors,
    "qualifier-priority": _qualifier_priority,
    "label-whitelist": _label_whitelist,
    "feature-visibility": lambda path: [
        [rule["record_id"], rule["query"].feature_type, rule["query"].qualifier, rule["query"].value, rule["action"]]
        for rule in compile_feature_visibility_rules(read_feature_visibility_file(path)) or []
    ],
    "label-override": lambda path: [
        [rule["record_id"], rule["feature_type"], rule["qualifier"], rule["pattern"].pattern]
        for rule in _build_label_override_rules(read_label_override_file(path)) or []
    ],
    "annotations": lambda path: [[item.id] for item in read_annotation_table(path) for _annotation in item.annotations],
}


def _refusal(error: GbdrawError) -> dict[str, object]:
    # The diagnostic row, or the line the message names (the Feature visibility, Label override and Label whitelist
    # rule checks).
    diagnostic = getattr(error, "diagnostic", None) or {}
    named = re.search(r"\bat (?:line|row) (\d+)", str(error))
    return {"refusedLine": diagnostic.get("row", int(named[1]) if named else None)}


def _outcome(table: str, path: str, *, legacy_rows: bool = False, cells: bool = False) -> dict[str, object]:
    try:
        with legacy_table_rows(legacy_rows):
            rules = READERS[table](path)
    except GbdrawError as error:
        return _refusal(error)
    if cells:
        return {"cells": rules}
    # `rows`: the feature type of each rule (the annotation set id); for Specific colors its three key cells.
    return {"rows": ["\t".join(rule) if table == "specific-colors" else rule[TYPE_CELL.get(table, 0)] for rule in rules]}


@pytest.mark.parametrize("vector", VECTORS["cases"], ids=lambda vector: f"{vector['table']}: {vector['name']}")
def test_python_reads_the_table_lines_of_each_vector(vector: dict[str, object], tmp_path: Path) -> None:
    path = tmp_path / "table.tsv"
    path.write_bytes(str(vector["text"]).encode("utf-8"))
    expected = {key: vector[key] for key in ("rows", "cells", "refusedLine") if key in vector}
    outcome = _outcome(
        str(vector["table"]), str(path), legacy_rows=bool(vector.get("legacyRows")), cells="cells" in vector
    )
    assert outcome == expected


@pytest.mark.parametrize(
    "vector", VECTORS["cases"] + VECTORS["regexCases"], ids=lambda vector: f"{vector['table']}: {vector['name']}"
)
def test_a_table_text_has_the_lines_of_a_file_holding_it(vector: dict[str, object], tmp_path: Path) -> None:
    # The Web's Label whitelist check reads the text (read_filter_list_text), the command line the file.
    path = tmp_path / "table.tsv"
    path.write_bytes(str(vector["text"]).encode("utf-8"))
    assert table_text_lines(str(vector["text"])) == read_table_lines(str(path))


@pytest.mark.parametrize("vector", VECTORS["regexCases"], ids=lambda vector: f"{vector['table']}: {vector['name']}")
def test_python_decides_each_regex_vector_for_the_command_line_and_the_web_import(
    vector: dict[str, object], tmp_path: Path
) -> None:
    path = tmp_path / "table.tsv"
    path.write_bytes(str(vector["text"]).encode("utf-8"))
    expected = {"rows": vector["rows"]} if "rows" in vector else {"refusedLine": vector["refusedLine"]}
    assert _outcome(str(vector["table"]), str(path)) == expected
    checked = vector.get("checked", [])
    assert isinstance(checked, list)
    try:
        if vector["table"] == "label-whitelist":
            # The import sends the file's text, which the check reads with the command line's reader: only its
            # verdict is the check's to give.
            evaluate_rules([], str(vector["text"]), "whitelist")
            web: dict[str, object] = {"rows": vector.get("rows")}
        elif vector["table"] == "label-override":
            evaluate_rules([], checked, "label")
            web = {"rows": [row["featureType"] for row in checked]}
        else:
            assert vector["table"] == "specific-colors"
            evaluate_rules([], checked, "color")
            web = {"rows": ["\t".join((row["feat"], row["qual"], row["val"])) for row in checked]}
    except GbdrawError as error:
        web = _refusal(error)
    assert web == expected


def test_a_table_line_with_a_long_inner_run_of_spaces_is_read_in_linear_time() -> None:
    """A line or a key cell is read in time proportional to its length, as ``str.strip`` read it (OV-4722: a search
    for the trailing spaces started at each space of an inner run; 20,000 spaces took 2 s)."""
    line = f"\ufeff a{' ' * 200_000}b \ufeff"
    start = time.perf_counter()
    assert strip_table_cell(line) == line[2:-2]
    assert table_text_lines(f"{line}\n") == [f"{line[1:]}\n"]
    assert time.perf_counter() - start < 1.0
