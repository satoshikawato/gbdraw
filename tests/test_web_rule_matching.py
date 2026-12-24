"""Browser drafts and native rendering must use the same regex engine and selectors."""
import json
import re
from pathlib import Path
from types import SimpleNamespace

import pytest
from Bio.SeqFeature import SeqFeature, SimpleLocation
from pandas import DataFrame

from gbdraw.exceptions import ParseError
from gbdraw.features.colors import preprocess_color_tables
from gbdraw.features.selector_values import build_feature_selector_values, find_specific_color_rule
from gbdraw.features.visibility import (
    _first_matching_visibility_rule,
    compile_feature_visibility_rules,
    should_render_feature,
)
from gbdraw.labels.filtering import _build_label_override_rules, _resolve_label_override
from tests.utils.rule_rows import evaluate_fixture_rules_json

CORPUS = ['NADH', 'NADH dehydrogenase', 'β-lactamase', 'ı', 'i', 'İ', 'unrelated']
PATTERNS = ['(?i)NADH', '(?P<enzyme>NADH)', r'NADH\Z', r'\bβ', 'i', r'^NADH$', '[']


@pytest.mark.parametrize('pattern', PATTERNS + ['(?<enzyme>NADH)'])
def test_browser_rule_targets_equal_native_color_and_label_rules(pattern):
    features = [SeqFeature(SimpleLocation(i * 100, i * 100 + 50, strand=1), type='CDS',
                           qualifiers={'product': [text]}) for i, text in enumerate(CORPUS)]
    payload = [dict(type=f.type, qualifiers=f.qualifiers,
                    selector=build_feature_selector_values(f, 'rec'), record='rec', label=text)
               for f, text in zip(features, CORPUS)]
    color = [dict(feat='CDS', qual='product', val=pattern)]
    label = [dict(recordId='*', featureType='CDS', qualifier='product', valueRegex=pattern, line=1)]
    try:
        re.compile(pattern, re.I)
    except re.error:
        for kind, rules in [('color', color), ('label', label)]:
            with pytest.raises(Exception, match='(unterminated|unknown extension)'):
                evaluate_fixture_rules_json(json.dumps(payload), json.dumps(rules), kind)
        return
    color_map, _ = preprocess_color_tables(
        DataFrame([dict(feature_type='CDS', qualifier_key='product', value=pattern, color='hit')]),
        DataFrame([dict(feature_type='CDS', color='miss')]))
    label_rules = _build_label_override_rules(DataFrame([
        dict(record_id='*', feature_type='CDS', qualifier='product', value=pattern, label_text='hit')]))
    color_expected = [0 if find_specific_color_rule(f, color_map, 'rec', instance=None) else -1 for f in features]
    label_expected = [0 if _resolve_label_override(f, f.type, f.qualifiers, text, label_rules, 'rec') else -1
                      for f, text in zip(features, CORPUS)]
    assert json.loads(evaluate_fixture_rules_json(json.dumps(payload), json.dumps(color)))['winners'] == color_expected
    assert json.loads(evaluate_fixture_rules_json(json.dumps(payload), json.dumps(label), 'label'))['winners'] == label_expected
    assert color_expected == label_expected


def test_empty_catalog_still_validates_all_rules():
    # A row without a file line (one added in the editor) is refused without a row (OV-4624, D-100).
    with pytest.raises(ParseError, match=r"^Invalid regex in specific color table: ") as caught:
        evaluate_fixture_rules_json('[]', '[{"feat":"CDS","qual":"product","val":"(?<enzyme>NADH)"}]')
    assert isinstance(caught.value.__cause__, re.error)
    # A row read from a file names its file line, as the command line does.
    rules = [dict(feat='CDS', qual='product', val='a'), dict(feat='CDS', qual='gene', val='(', line=7)]
    with pytest.raises(ParseError, match=r"^Invalid regex in specific color table at row 7: '\(' "):
        evaluate_fixture_rules_json('[]', json.dumps(rules))


# R4: tests/web/feature-drawn-resolver.test.mjs runs the same cases through the
# JavaScript resolver of the Label On dialog and the live preview.
_DRAWN = json.loads(
    (Path(__file__).parent / "fixtures" / "feature_drawn_cases.json").read_text(encoding="utf-8")
)


def _drawn_feature(name):
    spec = _DRAWN["features"][name]
    start, end, strand = spec["location"]
    feature = SeqFeature(
        SimpleLocation(start, end, strand=strand), type=spec["type"], qualifiers=spec["qualifiers"]
    )
    return feature, spec


def _visibility_rules(case):
    return compile_feature_visibility_rules(DataFrame(
        [dict(record_id=r["recordId"], feature_type=r["featureType"], qualifier=r["qualifier"],
              value=r["value"], action=r["action"]) for r in case.get("visibilityRules", [])],
        columns=["record_id", "feature_type", "qualifier", "value", "action"],
    ))


@pytest.mark.parametrize("name", sorted(_DRAWN["features"]))
def test_shared_drawn_vectors_hold_the_drawn_selector_values(name):
    feature, spec = _drawn_feature(name)
    values = build_feature_selector_values(feature, spec["recordId"])
    assert spec["drawnSelector"] == {
        "hash": values.get("hash"),
        "location": values.get("location"),
        "recordLocation": values.get("record_location"),
    }


@pytest.mark.parametrize("case", _DRAWN["cases"], ids=lambda case: case["name"])
def test_should_render_feature_answers_the_shared_drawn_vectors(case):
    feature, spec = _drawn_feature(case["feature"])
    color_rules = case.get("colorRules", [])
    color_map = preprocess_color_tables(
        DataFrame([dict(feature_type=r["feat"], qualifier_key=r["qual"], value=r["val"],
                        color="#123456", caption="") for r in color_rules]),
        DataFrame(columns=["feature_type", "color"]),
    )[0] if color_rules else None
    override = SimpleNamespace(feature_visibility=case["override"]) if case.get("override") else None
    assert should_render_feature(
        feature,
        case["selectedFeatures"],
        _visibility_rules(case),
        record_id=spec["recordId"],
        specific_color_rules=color_map,
        feature_override=override,
        instance=None,
    ) is case["drawn"]


@pytest.mark.parametrize(
    "case", [case for case in _DRAWN["cases"] if case.get("visibilityRules")], ids=lambda case: case["name"]
)
def test_visibility_helper_matches_the_rules_generate_matches(case):
    """The helper reads the drawn selector values the catalog gives the Web."""
    feature, spec = _drawn_feature(case["feature"])
    drawn = spec["drawnSelector"]
    payload = [dict(type=spec["type"], qualifiers=spec["qualifiers"], record=spec["recordId"], selector={
        "hash": drawn["hash"], "location": drawn["location"], "record_location": drawn["recordLocation"],
    })]
    # The Web sends each rule with its table row (VisibilityRuleRow.line).
    rules = [dict(rule, line=row) for row, rule in enumerate(case["visibilityRules"], 1)]
    matches = json.loads(evaluate_fixture_rules_json(json.dumps(payload), json.dumps(rules), "visibility"))["matches"][0]
    compiled = _visibility_rules(case)
    native = [index for index, rule in enumerate(compiled)
              if _first_matching_visibility_rule(feature, [rule], spec["recordId"])]
    assert matches == native


def test_visibility_helper_rejects_a_table_with_the_error_and_row_generate_reports():
    """OV-19: a rule edit reports what Generate reports for the same table."""
    rules = [
        dict(recordId="*", featureType="CDS", qualifier="locus_tag", value="^fl", action="off", line=1),
        dict(recordId="*", featureType="CDS", qualifier="locus_tag", value="^fl1(", action="show", line=2),
    ]
    table = DataFrame([dict(record_id=r["recordId"], feature_type=r["featureType"], qualifier=r["qualifier"],
                            value=r["value"], action=r["action"]) for r in rules])
    with pytest.raises(ParseError, match="at row 2:") as generate:
        compile_feature_visibility_rules(table)
    with pytest.raises(ParseError) as helper:
        evaluate_fixture_rules_json("[]", json.dumps(rules), "visibility")
    assert str(helper.value) == str(generate.value)


def test_a_rule_written_as_a_comment_line_matches_nothing_and_is_refused_nowhere():
    """OV-4648: Generate's writer writes a rule whose first cell starts with ``#`` as a line its reader takes for a
    comment, so the helper compiles no rule from it (also for a pattern Python refuses), and the other rules keep
    their indexes. A FASTA record ID may start with ``#``."""
    payload = [dict(type="CDS", qualifiers={"product": ["NADH"]}, record="#rec",
                    selector={"hash": "h1", "location": "1..9", "record_location": "#rec:1..9:+"})]
    visibility = [
        dict(recordId="#rec", featureType="CDS", qualifier="product", value="NADH", action="off", line=1),
        dict(recordId=" #rec", featureType="CDS", qualifier="product", value="(", action="off", line=2),
        dict(recordId="*", featureType="CDS", qualifier="product", value="NADH", action="show", line=3),
    ]
    answer = json.loads(evaluate_fixture_rules_json(json.dumps(payload), json.dumps(visibility), "visibility"))
    assert answer["matches"] == [[2]]
    colors = [dict(feat="#CDS", qual="product", val="("), dict(feat="CDS", qual="product", val="NADH")]
    answer = json.loads(evaluate_fixture_rules_json(json.dumps(payload), json.dumps(colors)))
    assert answer["matches"] == [[1]]



def test_a_color_rule_written_as_the_header_line_matches_nothing_and_is_refused_nowhere():
    """OV-4649: Generate's reader skips a Specific colors line whose first two cells are ``feature_type`` and
    ``qualifier_key`` (any case, the spaces around them gone) as the header, so the helper compiles no rule from a
    rule that its writer writes as such a line (also for a pattern Python refuses), and the other rules keep their
    indexes."""
    payload = [dict(type="CDS", qualifiers={"product": ["NADH"]}, record="rec",
                    selector={"hash": "h1", "location": "1..9", "record_location": "rec:1..9:+"})]
    colors = [dict(feat="Feature_Type", qual=" qualifier_key", val="("), dict(feat="CDS", qual="product", val="NADH")]
    answer = json.loads(evaluate_fixture_rules_json(json.dumps(payload), json.dumps(colors)))
    assert answer["matches"] == [[1]]

def test_color_priorities_are_aligned_with_the_matched_rules():
    """OV-193: one rank per matched rule, not one per rule."""
    payload = [dict(type="CDS", qualifiers={"product": ["NADH"]}, record="rec",
                    selector={"hash": "h1", "location": "1..9", "record_location": "rec:1..9:+"}),
               dict(type="CDS", qualifiers={"product": ["other"]}, record="rec", selector={"hash": "h2"})]
    rules = [dict(feat="CDS", qual="product", val="NADH"), dict(feat="*", qual="hash", val="h1"),
             dict(feat="CDS", qual="hash", val="h1"), dict(feat="CDS", qual="hash", val="h1"),
             dict(feat="tRNA", qual="hash", val="h1")]
    answer = json.loads(evaluate_fixture_rules_json(json.dumps(payload), json.dumps(rules)))
    assert answer["matches"] == [[2, 3, 0, 1], []]
    assert answer["priorities"] == [[0, 0, 2, 4], []]


def test_the_caption_normalization_request_is_retired():
    """A rule caption stays as written: no request rewrites it (PD-OI-042 scenario revision 2)."""
    rules = [dict(feat="CDS", qual="product", val="a", color="#112233", cap="Shared"),
             dict(feat="CDS", qual="product", val="b", color="#445566", cap="Shared")]
    with pytest.raises(ValueError, match="Unknown rule kind"):
        evaluate_fixture_rules_json("[]", json.dumps(rules), "color-captions")
