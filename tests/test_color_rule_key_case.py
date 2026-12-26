"""A color rule's qualifier key matches in any letter case and with spaces around it, as the visibility, label and
whitelist tables read their keys (OV-4470). The key is folded for matching only: the rows keep its letter case as written."""
from __future__ import annotations

import html
import json
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame

from gbdraw import cli
from gbdraw.features.colors import build_specific_color_rules, rule_selector_id
from gbdraw.features.selector_values import find_specific_color_rule, iter_specific_color_rules
from gbdraw.io.colors import read_color_table
from gbdraw.web_support.feature_metadata import extract_features_from_records_payload
from tests.utils.rule_rows import evaluate_fixture_rules_json

REPO = Path(__file__).resolve().parents[1]
MITO = REPO / "tests" / "test_inputs" / "HmmtDNA.gbk"
COX1_HASH = "f48b7bf2f"
COX1_PRODUCT = "cytochrome c oxidase subunit I$"
FILL = "#ff00ff"
KEYS = ["hash", "Hash", "HASH", " hash "]


def _run_cli(*args: str) -> None:
    argv = sys.argv
    sys.argv = ["gbdraw", *args]
    try:
        cli.main()
    finally:
        sys.argv = argv


@pytest.mark.parametrize(
    ("key", "value"),
    [*((key, COX1_HASH) for key in KEYS[1:]), ("Product", COX1_PRODUCT)],
)
def test_a_color_table_key_in_another_letter_case_colors_the_feature_and_adds_its_legend_row(
    tmp_path: Path, key: str, value: str
) -> None:
    caption = f"Marked by {key.strip()}"
    table = tmp_path / "colors.tsv"
    table.write_text(f"CDS\t{key}\t{value}\t{FILL}\t{caption}\n", encoding="utf-8")
    _run_cli("circular", "--gbk", str(MITO), "-t", str(table), "-o", str(tmp_path / "out"), "-f", "svg")
    svg = (tmp_path / "out.svg").read_text(encoding="utf-8")
    # COX1 and its Legend swatch, and the rule's Legend row, keyed by the rule's selector (the key as written) and
    # showing the caption as written.
    assert len(re.findall(f'fill="{FILL}"', svg)) == 2
    row_key = f'data-legend-key="{html.escape(rule_selector_id("CDS", key, value))}"'
    assert row_key in svg
    assert f">{caption}</text>" in svg
    # The row's key and its name sit on one element, so both name the same row.
    assert re.search(f'<g {re.escape(row_key)}[^>]*data-legend-name="{re.escape(html.escape(caption))}"', svg)
    # The table keeps the key's letter case as written, without the spaces around the cell (D-96); only the match
    # folds the case.
    color_table = read_color_table(str(table))
    assert color_table is not None and list(color_table["qualifier_key"]) == [key.strip()]


def _cox1(qualifiers: dict[str, list[str]] | None = None) -> dict[str, object]:
    return {
        "type": "CDS",
        "record": "NC_012920.1",
        "qualifiers": qualifiers or {"gene": ["COX1"], "product": ["cytochrome c oxidase subunit I"]},
        "selector": {
            "hash": COX1_HASH, "record_key": "record-1", "feature_id": COX1_HASH, "location": "5904..7445",
            "record_location": "NC_012920.1:5904..7445:+",
        },
        "label": "COX1",
    }


@pytest.mark.parametrize("key", KEYS)
def test_the_web_rule_evaluation_matches_a_key_in_any_letter_case(key: str) -> None:
    rules = [{"feat": "CDS", "qual": key, "val": f"^{COX1_HASH}@record-1$"},
             {"feat": "CDS", "qual": " Product", "val": COX1_PRODUCT}]
    result = json.loads(evaluate_fixture_rules_json(json.dumps([_cox1()]), json.dumps(rules), "color"))
    assert result["matches"] == [[0, 1]]


def _ranks(qualifiers: dict[str, list[str]], keys: list[str], value: str = ".") -> list[tuple[str, int]]:
    table = DataFrame([dict(feature_type="CDS", qualifier_key=key, value=value, color=key, caption="") for key in keys])
    rules = build_specific_color_rules(table)
    # The table keeps the key as written (the Legend and the editor show it); only the compiled rules fold it.
    assert list(table["qualifier_key"]) == keys
    return _matched(qualifiers, rules)


def _matched(qualifiers: dict[str, list[str]], rules: dict) -> list[tuple[str, int]]:
    feature = SimpleNamespace(type="CDS", qualifiers=qualifiers)
    selector = {"hash": "h", "record_location": "r:1..9:+", "location": "1..9"}
    return [(color, rank) for color, _, rank, *_ in iter_specific_color_rules(feature, rules, "r", selector=selector,
                                                                          instance=None)]


def test_a_feature_qualifier_key_in_another_letter_case_meets_the_rule_and_keeps_its_rank() -> None:
    # A GFF3 attribute keeps its case (`Product`); a rule written `product` names it. The rank stays the
    # feature's qualifier order: hash, record_location, then each qualifier, then location.
    assert _ranks({"gene": ["COX1"], "Product": ["x"]}, ["PRODUCT", "gene"]) == [("gene", 2), ("PRODUCT", 3)]
    assert _ranks({"gene": ["COX1"], "product": ["x"]}, ["product", "gene"]) == [("gene", 2), ("product", 3)]
    # Two keys of a feature that fold alike are one key at the first one's place, holding the values of both in
    # key order, as the Web's rule payload (`selector.qualifiers`) holds them.
    assert _ranks({"Note": ["a"], "gene": ["g"], "note": ["b"]}, ["note"], "^b$") == [("note", 2)]
    assert _ranks({"Note": ["a"], "gene": ["g"], "note": ["b"]}, ["Note"], "^a$") == [("Note", 2)]


@pytest.mark.parametrize("key", ["Note", "note"])
@pytest.mark.parametrize("value", ["alpha", "beta"])
def test_generate_colors_a_feature_with_keys_that_fold_alike_exactly_when_the_web_rule_evaluation_matches_it(
    key: str, value: str
) -> None:
    # A GFF3 line `Note=alpha;note=beta`: Generate reads the feature, the Web editor its payload.
    feature = SeqFeature(FeatureLocation(0, 9, strand=1), type="CDS",
                         qualifiers={"Note": ["alpha"], "note": ["beta"], "locus_tag": ["T1"]})
    record = SeqRecord(Seq("ATGAAATAA"), id="NC_1", features=[feature])
    [payload] = extract_features_from_records_payload([record], selected_features=["CDS"])["features"]
    item = {"type": "CDS", "record": "NC_1", "qualifiers": payload["qualifiers"], "selector": payload["selector"],
            "label": ""}
    rules = build_specific_color_rules(DataFrame([
        dict(feature_type="CDS", qualifier_key=key, value=f"^{value}$", color="#ff0000", caption="c")]))
    generate = list(iter_specific_color_rules(feature, rules, "NC_1", instance=None))
    result = json.loads(evaluate_fixture_rules_json(
        json.dumps([item]), json.dumps([{"feat": "CDS", "qual": key, "val": f"^{value}$"}]), "color"))
    assert find_specific_color_rule(feature, rules, "NC_1", instance=None) == ("#ff0000", "c")
    assert result["matches"] == [[0]]
    assert result["priorities"] == [[rank for _, _, rank, *_ in generate[:1]]]


def test_a_rank_does_not_depend_on_which_keys_the_table_names() -> None:
    # The Web keeps each rule's rank per feature across evaluations of different rule lists, so a key's rank is the
    # same whether or not the table also names a qualifier: here location after the two keys, a `*` rule after all.
    qualifiers = {"gene": ["COX1"], "Product": ["x"]}
    assert _ranks(qualifiers, ["location"]) == [("location", 4)]
    assert _ranks(qualifiers, ["location", "gene"]) == [("gene", 2), ("location", 4)]
    rules = build_specific_color_rules(DataFrame([dict(feature_type="*", qualifier_key=key, value=".", color=key,
                                                       caption="") for key in ("hash", "location")]))
    assert _matched(qualifiers, rules) == [("hash", 5), ("location", 9)]


@pytest.mark.parametrize("key", ["location", "hash"])
def test_a_rule_on_a_selector_key_reads_a_feature_qualifier_of_that_name_whatever_else_the_table_names(
    key: str,
) -> None:
    # A GFF3 attribute `location=chr7` (or `hash=chr7`) is a qualifier the rule reads at its own place, as on dev,
    # whether or not another row names a qualifier (OV-4473): the feature's own location and hash do not match.
    qualifiers = {key: ["chr7"], "gene": ["g"]}
    assert _ranks(qualifiers, [key], "^chr7$")[:1] == [(key, 2)]
    assert _ranks(qualifiers, [key, "gene"], "^chr7$")[:1] == [(key, 2)]
