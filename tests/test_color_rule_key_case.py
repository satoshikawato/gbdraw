"""A color rule's qualifier key matches in any letter case and with spaces around it, as the visibility, label and
whitelist tables read their keys (OV-4470). The key is folded for matching only: the rows keep the text as written."""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from pandas import DataFrame

from gbdraw import cli
from gbdraw.features.colors import build_specific_color_rules
from gbdraw.features.selector_values import iter_specific_color_rules
from gbdraw.web_support.rule_matching import evaluate_rules_json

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
    # COX1 and its Legend swatch, and the Legend row with the caption as written.
    assert len(re.findall(f'fill="{FILL}"', svg)) == 2
    assert f'data-legend-key="{caption}"' in svg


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
    result = json.loads(evaluate_rules_json(json.dumps([_cox1()]), json.dumps(rules), "color"))
    assert result["matches"] == [[0, 1]]


def _ranks(qualifiers: dict[str, list[str]], keys: list[str]) -> list[tuple[str, int]]:
    rules = build_specific_color_rules(DataFrame([
        dict(feature_type="CDS", qualifier_key=key, value=".", color=key, caption="") for key in keys
    ]))
    feature = SimpleNamespace(type="CDS", qualifiers=qualifiers)
    return [(color, rank) for color, _, rank in iter_specific_color_rules(feature, rules, "r", instance=None)]


def test_a_feature_qualifier_key_in_another_letter_case_meets_the_rule_and_keeps_its_rank() -> None:
    # A GFF3 attribute keeps its case (`Product`); a rule written `product` names it. The rank stays the
    # feature's qualifier order: hash, record_location, then each qualifier, then location.
    assert _ranks({"gene": ["COX1"], "Product": ["x"]}, ["PRODUCT", "gene"]) == [("gene", 2), ("PRODUCT", 3)]
    assert _ranks({"gene": ["COX1"], "product": ["x"]}, ["product", "gene"]) == [("gene", 2), ("product", 3)]
    # Two keys of a feature that fold alike are one key, read as the first of them (its values and its rank),
    # as every other reader takes the first key that folds alike.
    assert _ranks({"Note": ["a"], "gene": ["g"], "note": ["b"]}, ["note"]) == [("note", 2)]
