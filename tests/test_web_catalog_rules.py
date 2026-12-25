"""Rule matches over the rows of the committed request, by identity (``catalog_sequences.evaluate_catalog_rules``).

Python matches every source feature of the records the committed request draws, drawn or not, with Generate's
matcher (``rule_matching.evaluate_rules``), and answers by identity (record key, biological feature ID); the page sends
no feature rows. These tests pin that the reply equals the positional reply over rows built from what the catalog shows
of each feature (``tests.utils.rule_rows``) on real records, that an undrawn feature is answered, that a qualifier
without a value matches as Generate matches it (OV-4126), that color-rule synthesis over identities equals the
synthesis over those rows, and the reasons a read refuses.
"""

from __future__ import annotations

import json
import re
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.api import LinearDiagramOptions
from gbdraw.exceptions import ParseError, ValidationError
from gbdraw.web_support.catalog_sequences import (
    CatalogRuleMatches,
    evaluate_catalog_rules,
    evaluate_catalog_rules_json,
    synthesize_catalog_color_rules,
    synthesize_catalog_color_rules_json,
)
from tests.test_web_catalog_sequences import _rendered
from tests.utils.rule_rows import evaluate_fixture_rules_json, synthesize_fixture_rules_json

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


def _shown_row(biological: Mapping[str, object], drawn: Mapping[str, object] | None, label: str = "") -> Row:
    """The rule row a catalog row shows (the fixture dict of ``tests.utils.rule_rows``): a rendered row (``drawn``,
    its drawn selector) over its biological row, or the biological row itself."""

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


def _shown_rows(item: Mapping[str, object]) -> list[tuple[tuple[str, str], Row]]:
    """The catalog's rows (the rendered rows, then the biological rows), each with its identity and rule row."""

    biological = {(str(row["recordKey"]), str(row["biologicalFeatureId"])): row
                  for row in item["biologicalFeatures"]}  # type: ignore[attr-defined]
    rendered = [
        ((str(row["recordKey"]), str(row["biologicalFeatureId"])), row["drawnSelector"])
        for row in item["features"]  # type: ignore[attr-defined]
    ]
    return [(identity, _shown_row(biological[identity], drawn)) for identity, drawn in rendered] + [
        (identity, _shown_row(row, None)) for identity, row in biological.items()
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
    """The rules a feature matches in the order its color is decided (its first rank, then table order). The catalog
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
    {"recordId": "*", "featureType": "gene", "qualifier": "gene", "value": "^[a-n]", "action": "show", "line": 1},
    {"recordId": "*", "featureType": "CDS", "qualifier": "product", "value": "(?i)protein", "action": "hide", "line": 2},
    {"recordId": "*", "featureType": "CDS", "qualifier": "location", "value": r"^2\d{3}\.\.", "action": "hide", "line": 3},
    {"recordId": "*", "featureType": "*", "qualifier": "record_location", "value": ":-$", "action": "show", "line": 4},
]
LABEL_RULES = [
    {"recordId": "*", "featureType": "CDS", "qualifier": "product", "valueRegex": "(?i)protein", "line": 1},
    {"recordId": "*", "featureType": "*", "qualifier": "label", "valueRegex": "^[a-m]", "line": 2},
]


@pytest.mark.parametrize("name", ["NC_001416.gb", "MG1655.gbk"])
def test_identity_reply_equals_the_reply_over_every_shown_row(name: str, tmp_path: Path) -> None:
    with _rendered_file(tmp_path, name) as (request, paths, output, item):
        rows = _shown_rows(item)
        known = {identity for identity, _payload in rows}
        payloads = [payload for _identity, payload in rows]
        color = evaluate_catalog_rules(request, paths, output, COLOR_RULES, "color")
        visibility = evaluate_catalog_rules(request, paths, output, VISIBILITY_RULES, "visibility")
        shown_color = json.loads(evaluate_fixture_rules_json(json.dumps(payloads), json.dumps(COLOR_RULES)))
        shown_visibility = json.loads(evaluate_fixture_rules_json(json.dumps(payloads), json.dumps(VISIBILITY_RULES),
                                                         "visibility"))

    assert [record["recordKey"] for record in color["records"]] == item["recordKeys"]
    matches, winners, ranks = _by_identity(color, "matches"), _by_identity(color, "winners"), _priorities(color)
    hidden = _by_identity(visibility, "matches")
    assert any(matches.values()) and any(hidden.values())
    differences = [
        identity for at, (identity, _payload) in enumerate(rows)
        if set(shown_color["matches"][at]) != matches.get(identity, set())
        or ({shown_color["winners"][at]} - {-1}) != winners.get(identity, set())
        or _precedence(dict(zip(shown_color["matches"][at], shown_color["priorities"][at], strict=True)))
        != _precedence(ranks.get(identity, {}))
        or set(shown_visibility["matches"][at]) != hidden.get(identity, set())
    ]
    assert differences == []
    # Every identity the reply names is a catalog row, but for the record's `source` feature, which the catalog lists
    # only when it is drawn or has a visibility of its own (S2a-D5).
    named = set(matches) | set(hidden)
    assert named - known == set()


@pytest.mark.parametrize("name", ["NC_001416.gb", "MG1655.gbk"])
def test_label_reply_equals_the_reply_over_the_labelled_shown_rows(name: str, tmp_path: Path) -> None:
    with _rendered_file(tmp_path, name) as (request, paths, output, item):
        rows = _shown_rows(item)[: len(item["features"])][::7]  # type: ignore[arg-type]
        texts = [str(payload["qualifiers"].get("gene", [""])[0]) or str(payload["type"])  # type: ignore[attr-defined]
                 for _identity, payload in rows]
        labelled = {identity: text for (identity, _payload), text in zip(rows, texts, strict=True)}
        labels = [{"recordKey": key, "biologicalFeatureId": feature_id, "text": text}
                  for (key, feature_id), text in labelled.items()]
        reply = json.loads(evaluate_catalog_rules_json(
            json.dumps(request), json.dumps(paths), output, json.dumps(LABEL_RULES), "label", json.dumps(labels),
            "null"))
        shown = json.loads(evaluate_fixture_rules_json(
            json.dumps([{**payload, "label": labelled[identity]} for identity, payload in rows]),
            json.dumps(LABEL_RULES), "label"))

    winners = _by_identity(reply, "winners")
    assert reply["records"][0]["matches"] == [] and reply["records"][0]["priorities"] == []
    assert any(winners.values())
    assert [({shown["winners"][at]} - {-1}) for at in range(len(rows))] == [
        winners.get(identity, set()) for identity, _payload in rows
    ]


def test_a_label_rule_reads_the_label_as_generate_names_it(tmp_path: Path) -> None:
    """OV-4561: a label whose qualifier value holds a character XML forbids shows it as a space, and the Web sends that
    text. Generate renames the label by a Label TSV ``label`` row written as shown (``^foo bar$``) or with the
    character (``^foo\\vbar$``); the read takes the label the request's qualifier priority names (here ``gene`` before
    ``product``), also when two qualifier values show alike, and the text the Web sends when the label is renamed."""

    record = SeqRecord(Seq("ATGAAATAAGGGATGCCCTAAGGGATGTTTTAA"), id="vt-record", features=[
        _feature("CDS", 0, 9, product=["foo\x0bbar"]),
        _feature("CDS", 12, 21, gene=["foo\x0bbaz"], product=["other"]),
        _feature("CDS", 24, 33, product=["foo\x0bqux"], note=["foo\x0cqux"]),
    ])
    priority = pd.DataFrame({"feature_type": ["CDS"], "priorities": ["gene,product"]})
    with _rendered(tmp_path, record, options=LinearDiagramOptions(qualifier_priority_table=priority)) as rendered:
        request, paths, output, item = rendered
        ids = [row["biologicalFeatureId"] for row in item["biologicalFeatures"]  # type: ignore[attr-defined]
               if row["type"] == "CDS"]

        def winners(value_regex: str, *texts: str) -> list[bool]:
            rules = [{"recordId": "*", "featureType": "CDS", "qualifier": "label", "valueRegex": value_regex, "line": 1}]
            labels = [{"recordKey": "key-0", "biologicalFeatureId": feature_id, "text": text}
                      for feature_id, text in zip(ids, texts, strict=True)]
            reply = evaluate_catalog_rules(request, paths, output, rules, "label", labels)  # type: ignore[arg-type]
            found = _by_identity(reply, "winners")
            return [bool(found.get(("key-0", feature_id))) for feature_id in ids]

        shown = ("foo bar", "foo baz", "foo qux")
        cases = {
            "^foo\\vbar$": winners("^foo\\vbar$", *shown),
            "^foo\x0bbar$": winners("^foo\x0bbar$", *shown),
            "^foo bar$": winners("^foo bar$", *shown),
            "^foo\\vbaz$": winners("^foo\\vbaz$", *shown),
            "^foo\\vqux$": winners("^foo\\vqux$", *shown),
            "^foo\\fqux$": winners("^foo\\fqux$", *shown),
            "renamed raw": winners("^foo\\vbar$", "renamed", *shown[1:]),
            "renamed shown": winners("^renamed$", "renamed", *shown[1:]),
        }

    assert cases == {
        "^foo\\vbar$": [True, False, False],
        "^foo\x0bbar$": [True, False, False],
        "^foo bar$": [True, False, False],
        "^foo\\vbaz$": [False, True, False],
        "^foo\\vqux$": [False, False, True],
        "^foo\\fqux$": [False, False, False],
        "renamed raw": [False, False, False],
        "renamed shown": [True, False, False],
    }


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
            {"recordId": "*", "featureType": "gene", "qualifier": "gene", "value": "xyz", "action": "show", "line": 1}
        ], "visibility")

    assert gene not in drawn
    [record] = color["records"]
    assert (record["recordKey"], record["matches"], record["winners"]) == ("key-0", [[gene]], [[gene]])
    assert len(record["priorities"][0]) == 1
    assert visibility == {"records": [{"recordKey": "key-0", "matches": [[gene]], "priorities": [], "winners": []}]}


def test_a_qualifier_without_a_value_matches_as_generate_matches_it(tmp_path: Path) -> None:
    """OV-4126: the catalog drops a qualifier whose only value is empty (``/pseudo``), so a row built from the catalog
    does not match a rule on it; Generate's matcher reads the record's feature, which has it."""

    rules = [{"feat": "CDS", "qual": "pseudo", "val": ".*"}]
    with _rendered(tmp_path, _record()) as (request, paths, output, item):
        [pseudo] = [row["biologicalFeatureId"] for row in item["biologicalFeatures"]  # type: ignore[attr-defined]
                    if row.get("product") == "second protein" or "second protein" in str(row.get("qualifiers"))]
        rows = _shown_rows(item)
        reply = evaluate_catalog_rules(request, paths, output, rules, "color")
        shown = json.loads(evaluate_fixture_rules_json(json.dumps([payload for _identity, payload in rows]), json.dumps(rules)))

    assert reply["records"][0]["winners"] == [[pseudo]]
    assert shown["winners"] == [-1] * len(rows)


def test_synthesis_by_identity_equals_the_synthesis_over_the_shown_rows(tmp_path: Path) -> None:
    with _rendered_file(tmp_path, "NC_001416.gb") as (request, paths, output, item):
        rows = _shown_rows(item)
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
            shown = json.loads(synthesize_fixture_rules_json(json.dumps({**edit, "features": payloads})))
            named = {**edit, **{key: [dict(zip(("recordKey", "biologicalFeatureId"), rows[at][0], strict=True))
                                      for at in edit[key]]  # type: ignore[attr-defined]
                                for key in ("selected", "drawn")}}
            replies.append((shown, synthesize_catalog_color_rules(request, paths, output, named)))  # type: ignore[arg-type]

    for shown, by_identity in replies:
        assert json.loads(json.dumps(by_identity)) == shown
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


def test_without_a_request_the_rules_are_read_over_no_rows(tmp_path: Path) -> None:
    """A Result without its request has no rows: a rule Generate refuses is refused, the others match nothing."""

    def read(value: str) -> object:
        rules = json.dumps([{"feat": "CDS", "qual": "product", "val": value}])
        return json.loads(evaluate_catalog_rules_json("null", "{}", str(tmp_path), rules, "color", "null", "null"))

    assert read("NADH") == {"records": []}
    with pytest.raises(ParseError) as refused:
        read("(?<enzyme>NADH)")
    assert isinstance(refused.value.__cause__, re.error)


# Rows of a Result without its request, as a Session stores them, and the rule row dev's page built of each
# (``buildRuleFeaturePayload``): a stored selector; a drawn selector the stored hash no longer names (no location);
# a drawn selector; no selector (the location from start, end and strand).
STORED_ROWS: list[dict[str, object]] = [
    {"type": "CDS", "record_id": "REC1", "svg_id": "h0_record_0", "selector": {
        "hash": "h0", "location": "100..700", "record_location": "REC1:100..700:+",
        "qualifiers": {"product": ["NADH dehydrogenase"]}}},
    {"type": "CDS", "record_id": "REC1", "svg_id": "other", "drawnSelector": None, "selector": {
        "hash": " h1 ", "location": "1..50", "record_location": "REC1:1..50:-", "qualifiers": {"gene": "nad1"}}},
    {"type": "tRNA", "record_id": "REC2", "svg_id": "h2__instance_abc", "record_key": "key-2",
     "biological_feature_id": "f2", "selector": {"hash": "", "qualifiers": {"product": ["tRNA-Leu", None]}},
     "drawnSelector": {"location": "2000..2600", "recordLocation": "REC2:2000..2600:-"}},
    {"featureType": "rRNA", "recordId": "REC2", "qualifiers": {"product": ["16S"]}, "start": 10, "end": 90,
     "strand": -1, "stable_feature_id": "s3"},
]
DEV_ROWS: list[dict[str, object]] = [
    {"type": "CDS", "record": "REC1", "qualifiers": {"product": ["NADH dehydrogenase"]}, "selector": {
        "hash": "h0", "location": "100..700", "record_location": "REC1:100..700:+"}},
    {"type": "CDS", "record": "REC1", "qualifiers": {"gene": ["nad1"]}, "selector": {"hash": "h1"}},
    {"type": "tRNA", "record": "REC2", "qualifiers": {"product": ["tRNA-Leu"]}, "selector": {
        "hash": "h2", "record_key": "key-2", "feature_id": "f2", "location": "2000..2600",
        "record_location": "REC2:2000..2600:-"}},
    {"type": "rRNA", "record": "REC2", "qualifiers": {"product": ["16S"]}, "selector": {
        "hash": "s3", "location": "10..90", "record_location": "REC2:10..90:-"}},
]
STORED_RULES: dict[str, list[dict[str, str]]] = {
    "color": [{"feat": "CDS", "qual": "product", "val": "NADH"}, {"feat": "tRNA", "qual": "hash", "val": "^h2$"},
              {"feat": "CDS", "qual": "hash", "val": "^h1$"}, {"feat": "rRNA", "qual": "product", "val": "16S"}],
    "visibility": [
        {"recordId": "*", "featureType": "*", "qualifier": "location", "value": r"^100\.\.700$", "action": "off", "line": 1},
        {"recordId": "*", "featureType": "*", "qualifier": "record_location", "value": "^REC2:", "action": "off", "line": 2},
        {"recordId": "*", "featureType": "CDS", "qualifier": "gene", "value": "nad1", "action": "on", "line": 3},
    ],
}


def _stored(rows: Sequence[Mapping[str, object]]) -> str:
    return json.dumps([{"recordKey": "stored-row", "biologicalFeatureId": str(at), "feature": row}
                       for at, row in enumerate(rows)])


@pytest.mark.parametrize("kind", sorted(STORED_RULES))
def test_without_a_request_the_rules_are_matched_over_the_stored_rows_as_dev_matched_them(
    tmp_path: Path, kind: str
) -> None:
    """A Result without its request (a Session that cannot Generate) has its stored rows: a rule matches the rows
    dev's page matched, read from the stored values as dev read them; a row without a catalog identity has no
    instance. A visibility rule on the location now matches the stored location dev declined to read."""

    rules = json.dumps(STORED_RULES[kind])
    reply = json.loads(evaluate_catalog_rules_json("null", "{}", str(tmp_path), rules, kind, "null",
                                                   _stored(STORED_ROWS)))
    dev = json.loads(evaluate_fixture_rules_json(json.dumps(DEV_ROWS), rules, kind))

    [record] = reply["records"]
    assert record["recordKey"] == "stored-row"
    matched = {int(row) for ids in record["matches"] for row in ids}
    assert matched == {at for at, rules in enumerate(dev["matches"]) if rules} and matched
    assert [[int(row) for row in ids] for ids in record["matches"]] == [
        [at for at, rules in enumerate(dev["matches"]) if rule in rules] for rule in range(len(STORED_RULES[kind]))
    ]
    if kind == "color":
        assert [[int(row) for row in ids] for ids in record["winners"]] == [
            [at for at, winner in enumerate(dev["winners"]) if winner == rule] for rule in range(4)
        ]


def test_without_a_request_the_color_edit_is_synthesized_over_the_stored_rows(tmp_path: Path) -> None:
    edit: dict[str, object] = {
        "scope": "group", "selected": [0], "labels": [["nad"]], "rules": [], "color": "#ff0000", "caption": "group",
        "joins": None, "drawn": [0, 1, 2, 3], "palette": {}}
    dev = json.loads(synthesize_fixture_rules_json(json.dumps({**edit, "features": DEV_ROWS})))
    named = {**edit, **{key: [{"recordKey": "stored-row", "biologicalFeatureId": str(at)}
                              for at in edit[key]] for key in ("selected", "drawn")}}  # type: ignore[attr-defined]

    reply = json.loads(synthesize_catalog_color_rules_json("null", "{}", str(tmp_path), json.dumps(named),
                                                           _stored(STORED_ROWS)))

    assert reply == dev and reply["table"]


@pytest.mark.parametrize("key", ["featureId", "feature_id", "id"])
def test_a_stored_row_without_a_drawn_hash_is_matched_by_the_id_dev_read(tmp_path: Path, key: str) -> None:
    """Dev's page fell back to the feature ID (``featureId``, ``feature_id``, then ``id``) when a stored row had no
    hash and an empty ``svg_id``; a hash rule (This feature only) matches that row by it."""

    row = {"type": "CDS", "record_id": "REC1", "svg_id": "", key: "f7", "start": 10, "end": 90, "strand": 1}
    rules = json.dumps([{"feat": "CDS", "qual": "hash", "val": "^f7$"}])
    reply = json.loads(evaluate_catalog_rules_json("null", "{}", str(tmp_path), rules, "color", "null", _stored([row])))
    assert reply["records"][0]["matches"] == [["0"]]


@pytest.mark.parametrize("stored", ["null", "[]"])
def test_without_a_request_or_stored_rows_the_rules_match_nothing(tmp_path: Path, stored: str) -> None:
    rules = json.dumps([{"feat": "CDS", "qual": "product", "val": "NADH"}])
    assert json.loads(evaluate_catalog_rules_json("null", "{}", str(tmp_path), rules, "color", "null", stored)) == {
        "records": []}


@pytest.mark.parametrize("stored", [
    {"recordKey": "stored-row"},
    [{"recordKey": "stored-row", "biologicalFeatureId": "0"}],
    [{"recordKey": "stored-row", "biologicalFeatureId": "0", "feature": {}}] * 2,
])
def test_stored_rows_without_their_feature_or_identity_are_refused(tmp_path: Path, stored: object) -> None:
    with pytest.raises(ValidationError) as raised:
        evaluate_catalog_rules(None, {}, str(tmp_path), [], "color", None, stored)  # type: ignore[arg-type]
    assert raised.value.diagnostic["code"] == "HELPER_PROTOCOL"  # type: ignore[index]


def test_an_edit_of_a_feature_the_drawing_lacks_is_refused(tmp_path: Path) -> None:
    edit = {"scope": "group", "selected": [{"recordKey": "key-0", "biologicalFeatureId": "f0"}], "labels": [[]],
            "rules": [], "color": "#ff0000", "caption": "x", "joins": None, "drawn": None, "palette": {}}
    with _rendered(tmp_path, _record()) as (request, paths, output, _item), pytest.raises(ValidationError) as raised:
        synthesize_catalog_color_rules(request, paths, output, edit)  # type: ignore[arg-type]
    assert raised.value.diagnostic["code"] == "FEATURE_IDENTITY"  # type: ignore[index]
