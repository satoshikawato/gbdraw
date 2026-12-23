"""Rule rows built from test fixtures, matched and synthesized by Python's rule owners.

The Web reads rule matches from the rows of a committed request
(``gbdraw.web_support.catalog_sequences.evaluate_catalog_rules``). A test that pins rule semantics on hand-made
features describes each as a fixture dict (``type``, ``record``, ``qualifiers``, ``selector`` with ``hash``,
``record_key``, ``feature_id``, ``location`` and ``record_location``, and ``label``) and reads the answer by position,
from the owners Generate's matchers share (``rule_matching.evaluate_rules``, ``synthesize_color_rules``).
"""
from __future__ import annotations

import json
from typing import Any

from gbdraw.web_support.catalog_sequences import RowIdentity, match_rule_rows, synthesize_rule_rows
from gbdraw.web_support.rule_matching import (
    MatchFeature,
    RuleEvaluationResult,
    RuleFeatureSelector,
    SynthesizedColorRules,
    color_edit,
    evaluate_rules,
    match_feature,
    synthesize_color_rules,
)


def rule_row(item: dict[str, Any]) -> MatchFeature:
    """The rule row of one fixture dict; a selector value it leaves out reads as None."""
    selector = item["selector"]
    return match_feature(item["type"], item.get("record", ""), item["qualifiers"], RuleFeatureSelector(
        hash=selector.get("hash"), record_key=selector.get("record_key"), feature_id=selector.get("feature_id"),
        location=selector.get("location"), record_location=selector.get("record_location")), item.get("label", ""))


def evaluate_fixture_rules(features: list[dict[str, Any]], rules: object, kind: str = "color") -> RuleEvaluationResult:
    """``evaluate_rules`` over the rows of ``features``, in their order."""
    return evaluate_rules([rule_row(item) for item in features], rules, kind)


def evaluate_fixture_rules_json(features_json: str, rules_json: str, kind: str = "color") -> str:
    """:func:`evaluate_fixture_rules` with JSON in and out."""
    return json.dumps(evaluate_fixture_rules(json.loads(features_json), json.loads(rules_json), kind))


def synthesize_fixture_rules(request: dict[str, Any]) -> SynthesizedColorRules:
    """``synthesize_color_rules`` of the edit ``request`` (a ``ColorEdit`` with the fixture dicts as ``features``;
    ``selected`` and ``drawn`` index them). An edit Python cannot read raises ``ValueError``."""
    if not isinstance(request.get("features"), list):
        raise ValueError("Unreadable rule synthesis request: request.features is not a list.")
    features = [rule_row(item) for item in request["features"]]
    edit = {key: value for key, value in request.items() if key != "features"}
    return synthesize_color_rules(color_edit(edit, features), features)


def synthesize_fixture_rules_json(request_json: str) -> str:
    """:func:`synthesize_fixture_rules` with JSON in and out."""
    return json.dumps(synthesize_fixture_rules(json.loads(request_json)))


def identity_rows(rows: list[dict[str, Any]]) -> dict[RowIdentity, MatchFeature]:
    """The rule rows of ``rows`` (``recordKey``, ``biologicalFeatureId`` and the fixture dict ``row``), by identity, in
    their order, as ``catalog_sequences`` keys the rows of a committed request."""
    return {(item["recordKey"], item["biologicalFeatureId"]): rule_row(item["row"]) for item in rows}


def match_identity_rows_json(request_json: str) -> str:
    """``match_rule_rows`` over the rows of ``request`` (``rows`` as :func:`identity_rows` reads them, ``rules``,
    ``kind`` and, for label rules, ``labels``); the records are those of the rows, in their order."""
    request = json.loads(request_json)
    rows = identity_rows(request["rows"])
    record_keys = list(dict.fromkeys(key for key, _feature_id in rows))
    labels = request.get("labels") if request["kind"] == "label" else None
    return json.dumps(match_rule_rows(rows, record_keys, request["rules"], request["kind"], labels))


def synthesize_identity_rows_json(request_json: str) -> str:
    """``synthesize_rule_rows`` of the edit ``request["edit"]`` (by identity) over the rows of ``request["rows"]``."""
    request = json.loads(request_json)
    return json.dumps(synthesize_rule_rows(identity_rows(request["rows"]), request["edit"]))
