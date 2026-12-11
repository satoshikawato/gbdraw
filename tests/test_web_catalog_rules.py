"""Rule matches over the rows of the committed request, by identity (``catalog_sequences.evaluate_catalog_rules``).

The page matched its color, visibility and label rules over payloads it built from each catalog row
(``buildRuleFeaturePayload`` in ``gbdraw/web/js/app/rule-matching.js``) and read the reply by position. Python now
matches every source feature of the records the committed request draws, drawn or not, with Generate's matcher
(``rule_matching.evaluate_rules``), and answers by identity (record key, biological feature ID). These tests pin that
the reply equals the positional reply over the page's payloads on real records, that an undrawn feature is answered,
that a qualifier without a value matches as Generate matches it (OV-4126), that color-rule synthesis over identities
equals the synthesis over payloads, and the reasons a read refuses.
"""

from __future__ import annotations

import json
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.exceptions import ValidationError
from gbdraw.web_support.catalog_sequences import (
    CatalogRuleMatches,
    evaluate_catalog_rules,
    evaluate_catalog_rules_json,
    synthesize_catalog_color_rules,
)
from gbdraw.web_support.rule_matching import evaluate_rules_json, synthesize_color_rules_json
from tests.test_web_catalog_sequences import _rendered

INPUTS = Path(__file__).resolve().parent / "test_inputs"

Rendered = tuple[dict[str, object], dict[str, str], str, dict[str, object]]
Row = dict[str, object]


@contextmanager
def _rendered_file(tmp_path: Path, name: str) -> Iterator[Rendered]:
    with _rendered(tmp_path, *SeqIO.parse(INPUTS / name, "genbank")) as rendered:
        yield rendered


def _strand(value: object) -> str:
    token = str(value or "").strip().lower()
    if token in ("+", "1", "positive", "plus", "forward"):
        return "+"
    return "-" if token in ("-", "-1", "negative", "minus", "reverse") else "undefined"


def _page_payload(biological: Mapping[str, object], drawn: Mapping[str, object] | None, label: str = "") -> Row:
    """The payload the page builds for a catalog row (``buildRuleFeaturePayload``, rule-matching.js): a rendered row
    (``drawn``, its drawn selector) over its biological row, or the biological row itself."""

    stored = biological.get("selector")
    selector: Mapping[str, object] = stored if isinstance(stored, Mapping) else {
        "qualifiers": biological.get("qualifiers") or {},
        "hash": biological.get("stableFeatureId") or biological["biologicalFeatureId"],
    }
    qualifiers = {
        key: [str(value) for value in (values if isinstance(values, list) else [values]) if value is not None]
        for key, values in dict(selector["qualifiers"]).items()  # type: ignore[call-overload]
    }
    record = str(biological.get("record_id") or "")
    identity = {"record_key": biological["recordKey"], "feature_id": biological["biologicalFeatureId"]}
    if drawn is not None:
        location, record_location = drawn["location"], drawn["recordLocation"]
    else:
        location = selector.get("location") or f"{biological['start']}..{biological['end']}"
        record_location = selector.get("record_location") or f"{record}:{location}:{_strand(biological.get('strand'))}"
    return {
        "type": biological["type"], "record": record, "qualifiers": qualifiers, "label": label,
        "selector": {"hash": selector.get("hash") or None, **identity, "location": location,
                     "record_location": record_location},
    }


def _page_rows(item: Mapping[str, object]) -> list[tuple[tuple[str, str], Row]]:
    """The rows the page matches (``ruleTargets``: the rendered rows, then the biological rows), each with its
    identity and payload."""

    biological = {(str(row["recordKey"]), str(row["biologicalFeatureId"])): row
                  for row in item["biologicalFeatures"]}  # type: ignore[attr-defined]
    rendered = [
        ((str(row["recordKey"]), str(row["biologicalFeatureId"])), row["drawnSelector"])
        for row in item["features"]  # type: ignore[attr-defined]
    ]
    return [(identity, _page_payload(biological[identity], drawn)) for identity, drawn in rendered] + [
        (identity, _page_payload(row, None)) for identity, row in biological.items()
    ]


def _by_identity(reply: CatalogRuleMatches, field: str) -> dict[tuple[str, str], set[int]]:
    """The rules of each identity in the reply's ``field`` (``matches`` or ``winners``)."""

    found: dict[tuple[str, str], set[int]] = {}
    for record in reply["records"]:
        for rule, ids in enumerate(record[field]):  # type: ignore[literal-required]
            for feature_id in ids:
                found.setdefault((record["recordKey"], feature_id), set()).add(rule)
    return found


def _precedence(ranks: Mapping[int, int]) -> list[int]:
    """The rules a feature matches in the order its color is decided (its first rank, then table order). The page
    reads ranks only this way; their values differ where the catalog dropped a qualifier without a value (OV-4126),
    which takes a place among the feature's keys."""

    return sorted(ranks, key=lambda rule: (ranks[rule], rule))


def _priorities(reply: CatalogRuleMatches) -> dict[tuple[str, str], dict[int, int]]:
    found: dict[tuple[str, str], dict[int, int]] = {}
    for record in reply["records"]:
        for rule, (ids, ranks) in enumerate(zip(record["matches"], record["priorities"], strict=True)):
            for feature_id, rank in zip(ids, ranks, strict=True):
                found.setdefault((record["recordKey"], feature_id), {})[rule] = rank
    return found


COLOR_RULES = [
    {"feat": "CDS", "qual": "product", "val": "(?i)protein"},
    {"feat": "gene", "qual": "gene", "val": "^[a-n]"},
    {"feat": "CDS", "qual": "location", "val": r"^1\d{3}\.\."},
    {"feat": "CDS", "qual": "record_location", "val": r":\d+\.\.\d+:-$"},
    {"feat": "tRNA", "qual": "product", "val": ".*"},
    {"feat": "CDS", "qual": "gene", "val": ".*"},
]
VISIBILITY_RULES = [
    {"recordId": "*", "featureType": "gene", "qualifier": "gene", "value": "^[a-n]", "action": "show"},
    {"recordId": "*", "featureType": "CDS", "qualifier": "product", "value": "(?i)protein", "action": "hide"},
    {"recordId": "*", "featureType": "CDS", "qualifier": "location", "value": r"^2\d{3}\.\.", "action": "hide"},
    {"recordId": "*", "featureType": "*", "qualifier": "record_location", "value": ":-$", "action": "show"},
]
LABEL_RULES = [
    {"recordId": "*", "featureType": "CDS", "qualifier": "product", "valueRegex": "(?i)protein"},
    {"recordId": "*", "featureType": "*", "qualifier": "label", "valueRegex": "^[a-m]"},
]


@pytest.mark.parametrize("name", ["NC_001416.gb", "MG1655.gbk"])
def test_identity_reply_equals_the_page_reply_over_every_row(name: str, tmp_path: Path) -> None:
    with _rendered_file(tmp_path, name) as (request, paths, output, item):
        rows = _page_rows(item)
        known = {identity for identity, _payload in rows}
        payloads = [payload for _identity, payload in rows]
        color = evaluate_catalog_rules(request, paths, output, COLOR_RULES, "color")
        visibility = evaluate_catalog_rules(request, paths, output, VISIBILITY_RULES, "visibility")
        page_color = json.loads(evaluate_rules_json(json.dumps(payloads), json.dumps(COLOR_RULES)))
        page_visibility = json.loads(evaluate_rules_json(json.dumps(payloads), json.dumps(VISIBILITY_RULES),
                                                         "visibility"))

    assert [record["recordKey"] for record in color["records"]] == item["recordKeys"]
    matches, winners, ranks = _by_identity(color, "matches"), _by_identity(color, "winners"), _priorities(color)
    hidden = _by_identity(visibility, "matches")
    assert any(matches.values()) and any(hidden.values())
    differences = [
        identity for at, (identity, _payload) in enumerate(rows)
        if set(page_color["matches"][at]) != matches.get(identity, set())
        or ({page_color["winners"][at]} - {-1}) != winners.get(identity, set())
        or _precedence(dict(zip(page_color["matches"][at], page_color["priorities"][at], strict=True)))
        != _precedence(ranks.get(identity, {}))
        or set(page_visibility["matches"][at]) != hidden.get(identity, set())
    ]
    assert differences == []
    # Every identity the reply names is a catalog row, but for the record's `source` feature, which the catalog lists
    # only when it is drawn or has a visibility of its own (S2a-D5).
    named = set(matches) | set(hidden)
    assert named - known == set()


@pytest.mark.parametrize("name", ["NC_001416.gb", "MG1655.gbk"])
def test_label_reply_equals_the_page_reply_over_the_labelled_rows(name: str, tmp_path: Path) -> None:
    with _rendered_file(tmp_path, name) as (request, paths, output, item):
        rows = _page_rows(item)[: len(item["features"])][::7]  # type: ignore[arg-type]
        texts = [str(payload["qualifiers"].get("gene", [""])[0]) or str(payload["type"])  # type: ignore[attr-defined]
                 for _identity, payload in rows]
        labelled = {identity: text for (identity, _payload), text in zip(rows, texts, strict=True)}
        labels = [{"recordKey": key, "biologicalFeatureId": feature_id, "text": text}
                  for (key, feature_id), text in labelled.items()]
        reply = json.loads(evaluate_catalog_rules_json(
            json.dumps(request), json.dumps(paths), output, json.dumps(LABEL_RULES), "label", json.dumps(labels)))
        page = json.loads(evaluate_rules_json(
            json.dumps([{**payload, "label": labelled[identity]} for identity, payload in rows]),
            json.dumps(LABEL_RULES), "label"))

    winners = _by_identity(reply, "winners")
    assert reply["records"][0]["matches"] == [] and reply["records"][0]["priorities"] == []
    assert any(winners.values())
    assert [({page["winners"][at]} - {-1}) for at in range(len(rows))] == [
        winners.get(identity, set()) for identity, _payload in rows
    ]


def _feature(feature_type: str, start: int, end: int, **qualifiers: list[str]) -> SeqFeature:
    return SeqFeature(FeatureLocation(start, end, strand=1), type=feature_type, qualifiers=dict(qualifiers))


def _record() -> SeqRecord:
    return SeqRecord(Seq("ATGAAATAAGGGATGCCCTAAGGGATGTTTTAA"), id="rules-record", features=[
        _feature("CDS", 0, 9, gene=["abc"], product=["first protein"]),
        _feature("gene", 12, 21, gene=["xyz"]),
        _feature("CDS", 24, 33, gene=["def"], product=["second protein"], pseudo=[""]),
    ])


def test_a_rule_over_an_undrawn_feature_is_reported_by_identity(tmp_path: Path) -> None:
    with _rendered(tmp_path, _record()) as (request, paths, output, item):
        drawn = {row["biologicalFeatureId"] for row in item["features"]}  # type: ignore[attr-defined]
        [gene] = [row["biologicalFeatureId"] for row in item["biologicalFeatures"]  # type: ignore[attr-defined]
                  if row["type"] == "gene"]
        color = evaluate_catalog_rules(request, paths, output, [{"feat": "gene", "qual": "gene", "val": "xyz"}],
                                       "color")
        visibility = evaluate_catalog_rules(request, paths, output, [
            {"recordId": "*", "featureType": "gene", "qualifier": "gene", "value": "xyz", "action": "show"}
        ], "visibility")

    assert gene not in drawn
    [record] = color["records"]
    assert (record["recordKey"], record["matches"], record["winners"]) == ("key-0", [[gene]], [[gene]])
    assert len(record["priorities"][0]) == 1
    assert visibility == {"records": [{"recordKey": "key-0", "matches": [[gene]], "priorities": [], "winners": []}]}


def test_a_qualifier_without_a_value_matches_as_generate_matches_it(tmp_path: Path) -> None:
    """OV-4126: the catalog drops a qualifier whose only value is empty (``/pseudo``), so the page's payload did not
    match a rule on it; Generate's matcher reads the record's feature, which has it."""

    rules = [{"feat": "CDS", "qual": "pseudo", "val": ".*"}]
    with _rendered(tmp_path, _record()) as (request, paths, output, item):
        [pseudo] = [row["biologicalFeatureId"] for row in item["biologicalFeatures"]  # type: ignore[attr-defined]
                    if row.get("product") == "second protein" or "second protein" in str(row.get("qualifiers"))]
        rows = _page_rows(item)
        reply = evaluate_catalog_rules(request, paths, output, rules, "color")
        page = json.loads(evaluate_rules_json(json.dumps([payload for _identity, payload in rows]), json.dumps(rules)))

    assert reply["records"][0]["winners"] == [[pseudo]]
    assert page["winners"] == [-1] * len(rows)


def test_synthesis_by_identity_equals_the_synthesis_over_the_page_payloads(tmp_path: Path) -> None:
    with _rendered_file(tmp_path, "NC_001416.gb") as (request, paths, output, item):
        rows = _page_rows(item)
        payloads = [payload for _identity, payload in rows]
        drawn_count = len(item["features"])  # type: ignore[arg-type]
        cds = [at for at in range(drawn_count) if payloads[at]["type"] == "CDS"][:3]
        texts = [[str(payloads[at]["qualifiers"].get("gene", [""])[0])] for at in cds]  # type: ignore[attr-defined]
        first = rows[cds[0]][0]
        hash_rule = {"feat": "CDS", "qual": "hash", "val": f"^{first[1]}$", "color": "#00ff00", "cap": "one"}
        edits: list[dict[str, object]] = [
            {"scope": "group", "selected": cds, "labels": texts, "rules": [], "color": "#ff0000", "caption": "group",
             "joins": None, "drawn": list(range(drawn_count)), "palette": {}},
            {"scope": "reset", "selected": cds[:1], "labels": [[]], "rules": [hash_rule], "color": "", "caption": "",
             "joins": None, "drawn": list(range(drawn_count)), "palette": {}},
        ]
        replies = []
        for edit in edits:
            page = json.loads(synthesize_color_rules_json(json.dumps({**edit, "features": payloads})))
            named = {**edit, **{key: [dict(zip(("recordKey", "biologicalFeatureId"), rows[at][0], strict=True))
                                      for at in edit[key]]  # type: ignore[attr-defined]
                                for key in ("selected", "drawn")}}
            replies.append((page, synthesize_catalog_color_rules(request, paths, output, named)))  # type: ignore[arg-type]

    for page, by_identity in replies:
        assert json.loads(json.dumps(by_identity)) == page
    assert replies[0][0]["table"] and replies[1][0]["table"] == []


def _read(tmp_path: Path, rules: Sequence[object], kind: str, labels: object = None) -> object:
    with _rendered(tmp_path, _record()) as (request, paths, output, _item):
        return evaluate_catalog_rules(request, paths, output, rules, kind, labels)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("kind", "labels", "code"),
    [
        ("color", [], "HELPER_PROTOCOL"),
        ("label", None, "HELPER_PROTOCOL"),
        ("shape", None, "HELPER_PROTOCOL"),
        ("label", [{"recordKey": "key-0", "biologicalFeatureId": "f0", "text": "x"}], "FEATURE_IDENTITY"),
        ("label", [{"recordKey": "key-0", "text": "x"}], "HELPER_PROTOCOL"),
    ],
)
def test_a_read_it_cannot_answer_is_refused(tmp_path: Path, kind: str, labels: object, code: str) -> None:
    with pytest.raises(ValidationError) as raised:
        _read(tmp_path, [], kind, labels)
    assert raised.value.diagnostic["code"] == code  # type: ignore[index]


def test_an_edit_of_a_feature_the_drawing_lacks_is_refused(tmp_path: Path) -> None:
    edit = {"scope": "group", "selected": [{"recordKey": "key-0", "biologicalFeatureId": "f0"}], "labels": [[]],
            "rules": [], "color": "#ff0000", "caption": "x", "joins": None, "drawn": None, "palette": {}}
    with _rendered(tmp_path, _record()) as (request, paths, output, _item), pytest.raises(ValidationError) as raised:
        synthesize_catalog_color_rules(request, paths, output, edit)  # type: ignore[arg-type]
    assert raised.value.diagnostic["code"] == "FEATURE_IDENTITY"  # type: ignore[index]
