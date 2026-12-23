from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path
import xml.etree.ElementTree as ET

import pytest

import gbdraw.web_support.feature_catalog as feature_catalog_module
from gbdraw.exceptions import GbdrawError
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.render.interactive_svg import CatalogSequenceRecords, InteractiveSvgContext
from gbdraw.web_support.feature_catalog import (
    INTERACTIVE_EMBED_SCHEMA,
    STORED_SEQUENCE_KEYS,
    build_feature_catalog_item,
    canonical_catalog_sequence_sources,
    embed_catalog_item,
    materialize_catalog_nucleotide_sequence,
    promote_legacy_feature_catalog,
    select_feature_catalog_item,
)


def test_schema_three_promotion_only_restores_exact_single_part_anchors() -> None:
    legacy = {
        "schema": 3,
        "items": [
            {
                "biologicalFeatures": [
                    {"start": 2, "end": 7, "strand": -1},
                    {
                        "location_parts": [
                            {"start": 1, "end": 2, "strand": "+"},
                            {"start": 4, "end": 5, "strand": "+"},
                        ]
                    },
                ]
            }
        ],
    }

    promoted = promote_legacy_feature_catalog(legacy)

    assert legacy["schema"] == 3
    assert promoted["schema"] == feature_catalog_module.FEATURE_CATALOG_SCHEMA
    exact, compound = promoted["items"][0]["biologicalFeatures"]
    assert exact["anchorProfile"] == {
        "precision": "exact",
        "operator": "single",
        "partOrder": "biological",
        "strand": "-",
    }
    assert exact["location_parts"] == [{"start": 2, "end": 7, "strand": "-"}]
    assert compound["anchorProfile"] == {
        "precision": "unavailable",
        "operator": "unknown",
        "partOrder": "ambiguous",
        "strand": "+",
    }


def test_schema_three_promotion_reads_the_source_index_of_a_disambiguated_id() -> None:
    """OV-269: a schema 3 writer named a duplicated stable identity
    ``<stableFeatureId>~<source feature index>`` without storing the index.
    Mirrored in tests/web/feature-catalog.test.mjs."""

    features = [
        {"stableFeatureId": "s", "biologicalFeatureId": "s~136"},
        {"stableFeatureId": "s", "biologicalFeatureId": "s~137", "featureIndex": 9},
        {"biologicalFeatureId": "s~138"},
        {"stableFeatureId": "s", "biologicalFeatureId": "s~139~2"},
        {"stableFeatureId": "s", "biologicalFeatureId": "t~140"},
    ]
    legacy = {"schema": 3, "items": [{"biologicalFeatures": features}]}

    promoted = promote_legacy_feature_catalog(legacy)["items"][0]["biologicalFeatures"]

    assert [feature.get("sourceFeatureIndex") for feature in promoted] == [136, None, None, None, None]


SOURCE_INDEX_ALIAS_VECTORS = json.loads(
    (Path(__file__).resolve().parent / "fixtures" / "source-feature-index-alias-vectors.json")
    .read_text(encoding="utf-8")
)["cases"]


@pytest.mark.parametrize(
    "case", SOURCE_INDEX_ALIAS_VECTORS, ids=[case["name"] for case in SOURCE_INDEX_ALIAS_VECTORS]
)
def test_schema_three_promotion_source_index_alias_vectors(case: dict) -> None:
    """OV-274: shared with tests/web/feature-catalog.test.mjs."""

    legacy = {"schema": 3, "items": [{"biologicalFeatures": [dict(case["feature"])]}]}
    promoted = promote_legacy_feature_catalog(legacy)["items"][0]["biologicalFeatures"][0]
    assert promoted.get("sourceFeatureIndex") == case["promotedSourceFeatureIndex"]


SCHEMA_FIVE_PROMOTION_VECTORS = json.loads(
    (Path(__file__).resolve().parent / "fixtures" / "source-feature-index-alias-vectors.json")
    .read_text(encoding="utf-8")
)["schemaFiveCases"]


@pytest.mark.parametrize(
    "case", SCHEMA_FIVE_PROMOTION_VECTORS, ids=[case["name"] for case in SCHEMA_FIVE_PROMOTION_VECTORS]
)
def test_schema_five_promotion_vectors(case: dict) -> None:
    """D5: shared with tests/web/feature-catalog.test.mjs, so both promotions give the same schema 6 catalog, with
    its key order (the qualifier order ranks color rules, so a restored /translation has one place on both sides)."""

    promoted = promote_legacy_feature_catalog(case["catalog"])
    assert promoted == case["promoted"]
    assert json.dumps(promoted) == json.dumps(case["promoted"])


def _combined_catalog_fixture() -> tuple[str, InteractiveSvgContext]:
    context = InteractiveSvgContext(
        record_keys=("record-a", "record-b"),
        features=(
            {
                "stable_feature_id": "multi",
                "rendered_feature_svg_id": "multi_record_1",
                "record_idx": 0,
                "feature_index": 0,
                "type": "CDS",
            },
            {
                "stable_feature_id": "suffix",
                "rendered_feature_svg_id": "suffix_record_2",
                "record_idx": 1,
                "feature_index": 1,
                "type": "gene",
            },
        ),
        biological_features=(
            {
                "stable_feature_id": "multi",
                "record_idx": 0,
                "feature_index": 0,
                "type": "CDS",
            },
            {
                "stable_feature_id": "suffix",
                "record_idx": 1,
                "feature_index": 1,
                "type": "gene",
            },
            {
                "stable_feature_id": "fallback",
                "record_idx": 1,
                "feature_index": 2,
                "type": "misc_feature",
            },
        ),
        orthogroups=(
            {
                "id": "og-1",
                "scope": "cross_record",
                "members": [
                    {
                        "recordIndex": 0,
                        "featureIndex": 0,
                        "stableFeatureSvgId": "multi",
                    },
                    {
                        "recordIndex": 1,
                        "featureIndex": 2,
                        "stableFeatureSvgId": "fallback",
                    },
                ],
            },
        ),
        annotations=(
            {
                "record_index": 1,
                "track_id": "track-1",
                "set_id": "set-1",
                "id": "ann-1",
                "mark": "band",
                "label": "Context label",
                "start": 4,
                "end": 8,
            },
        ),
    )
    svg = """\
<svg xmlns="http://www.w3.org/2000/svg">
  <g id="features">
    <path id="multi_record_1__line1" data-gbdraw-feature-id="multi_record_1" data-gbdraw-stable-feature-id="multi" data-gbdraw-record-index="0" data-gbdraw-feature-index="0" data-gbdraw-feature-part="line" fill="#111111" />
    <path id="multi_record_1__part1" data-gbdraw-feature-id="multi_record_1" data-gbdraw-stable-feature-id="multi" data-gbdraw-record-index="0" data-gbdraw-feature-index="0" data-gbdraw-feature-part="block" fill="#22aa44" />
    <path id="suffix_record_2" data-gbdraw-feature-id="suffix_record_2" data-gbdraw-record-index="1" data-gbdraw-feature-index="1" fill="#3355cc" />
    <rect id="fallback_record_2" data-gbdraw-feature-id="fallback_record_2" data-gbdraw-record-index="1" data-label="Fallback DOM" fill="#cc7733" />
  </g>
  <path id="pairwise-dom" data-gbdraw-match-id="pair-1" data-match-kind="pairwise" data-query-record-index="0" data-subject-record-index="1" data-query-feature-svg-id="multi_record_1" data-subject-feature-svg-id="suffix_record_2" data-identity="97.5" fill="#8899aa" />
  <path id="orthogroup-dom" data-gbdraw-match-id="group-1" data-match-kind="orthogroup" data-orthogroup-id="og-1" data-group-scope="cross_record" data-group-kind="orthogroup" data-query-record-index="0" data-subject-record-index="1" data-query-feature-svg-id="multi_record_1" data-subject-feature-svg-id="fallback_record_2" fill="#778899" />
  <g id="annotation-dom" data-gbdraw-annotation-id="ann-1" data-gbdraw-annotation-set-id="set-1" data-gbdraw-annotation-track-id="track-1" data-gbdraw-record-index="1" data-gbdraw-record-id="record-b" data-gbdraw-annotation-mark="highlight" data-gbdraw-annotation-label="DOM label" />
</svg>
"""
    return svg, context


def test_feature_catalog_records_each_rendered_features_drawn_selector() -> None:
    # Design Q4 OV-02: live rule matching reads the values the feature was drawn
    # with, which crop and reverse complement change.
    svg, context = _combined_catalog_fixture()
    drawn = {"hash": "fdrawn", "location": "3..9:-", "recordLocation": "record-a:3..9:-"}
    features = list(context.features)
    features[0] = {**features[0], "drawn_selector": drawn}
    context = InteractiveSvgContext(**{**context.__dict__, "features": tuple(features)})

    item = build_feature_catalog_item(svg, context, result_index=0, result_name="drawn.svg")
    for biological in item["biologicalFeatures"]:
        biological["anchorProfile"] = {
            "precision": "unavailable",
            "operator": "unknown",
            "partOrder": "ambiguous",
            "strand": "unstranded",
        }
    catalog = {"schema": feature_catalog_module.FEATURE_CATALOG_SCHEMA, "items": [item]}

    assert feature_catalog_module.FEATURE_CATALOG_SCHEMA == 6
    assert [feature["drawnSelector"] for feature in item["features"]] == [drawn, None, None]
    assert select_feature_catalog_item(catalog, result_index=0, result_name="drawn.svg") is not None
    for invalid in ({"hash": "fdrawn"}, {**drawn, "hash": ""}):
        broken = json.loads(json.dumps(catalog))
        broken["items"][0]["features"][0]["drawnSelector"] = invalid
        with pytest.raises(GbdrawError, match="drawn selector"):
            select_feature_catalog_item(broken, result_index=0, result_name="drawn.svg")
    missing = json.loads(json.dumps(catalog))
    del missing["items"][0]["features"][0]["drawnSelector"]
    with pytest.raises(GbdrawError, match="drawn selector"):
        select_feature_catalog_item(missing, result_index=0, result_name="drawn.svg")


def test_schema_four_promotion_marks_drawn_selectors_unknown() -> None:
    svg, context = _combined_catalog_fixture()
    item = build_feature_catalog_item(svg, context, result_index=0, result_name="old.svg")
    for feature in item["features"]:
        del feature["drawnSelector"]
    anchor_catalog = {"schema": 4, "items": [item]}

    promoted = promote_legacy_feature_catalog(anchor_catalog)

    assert "drawnSelector" not in anchor_catalog["items"][0]["features"][0]
    assert promoted["schema"] == feature_catalog_module.FEATURE_CATALOG_SCHEMA
    assert [feature["drawnSelector"] for feature in promoted["items"][0]["features"]] == [
        None, None, None
    ]
    assert promoted["items"][0]["biologicalFeatures"] == item["biologicalFeatures"]


def test_feature_catalog_uses_one_read_only_svg_index(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    svg, context = _combined_catalog_fixture()
    parsed_root = ET.fromstring(svg)
    original_tree = ET.tostring(parsed_root, encoding="unicode")
    parse_count = 0
    traversal_count = 0

    class CountingRoot:
        tag = parsed_root.tag

        def iter(self):
            nonlocal traversal_count
            traversal_count += 1
            return parsed_root.iter()

    def parse_once(source: str) -> CountingRoot:
        nonlocal parse_count
        parse_count += 1
        assert source == svg
        return CountingRoot()

    monkeypatch.setattr(feature_catalog_module.ET, "fromstring", parse_once)
    diagnostics: dict[str, object] = {"metrics": {}}

    item = build_feature_catalog_item(
        svg,
        context,
        result_index=4,
        result_name="combined.svg",
        _diagnostics=diagnostics,
    )

    assert parse_count == 1
    assert traversal_count == 1
    assert ET.tostring(parsed_root, encoding="unicode") == original_tree
    assert diagnostics["metrics"] == {
        "featureCatalogSvgParseCount": 1,
        "featureCatalogFullDomTraversalCount": 1,
        "featureCatalogRenderedFeatureCollectionCount": 1,
        "featureCatalogCatalogOnlyDomMutationCount": 0,
        "featureCatalogDomElementCount": 9,
        "featureCatalogFeatureCandidateCount": 4,
        "featureCatalogUniqueRenderedFeatureCount": 3,
        "featureCatalogMatchCandidateCount": 2,
        "featureCatalogAnnotationCandidateCount": 1,
    }
    assert item == {
        "resultIndex": 4,
        "resultName": "combined.svg",
        "recordKeys": ["record-a", "record-b"],
        "features": [
            {
                "svgId": "multi_record_1",
                "recordKey": "record-a",
                "biologicalFeatureId": "multi",
                "fillColor": "#22aa44",
                "drawnSelector": None,
            },
            {
                "svgId": "suffix_record_2",
                "recordKey": "record-b",
                "biologicalFeatureId": "suffix",
                "fillColor": "#3355cc",
                "drawnSelector": None,
            },
            {
                "svgId": "fallback_record_2",
                "recordKey": "record-b",
                "biologicalFeatureId": "fallback",
                "fillColor": "#cc7733",
                "drawnSelector": None,
            },
        ],
        "biologicalFeatures": [
            {
                "type": "CDS",
                "biologicalFeatureId": "multi",
                "recordKey": "record-a",
                "sourceFeatureIndex": 0,
            },
            {
                "type": "gene",
                "biologicalFeatureId": "suffix",
                "recordKey": "record-b",
                "sourceFeatureIndex": 1,
            },
            {
                "type": "misc_feature",
                "biologicalFeatureId": "fallback",
                "recordKey": "record-b",
                "sourceFeatureIndex": 2,
            },
        ],
        "orthogroups": [
            {
                "scope": "cross_record",
                "id": "og-1",
                "members": [
                    {
                        "recordKey": "record-a",
                        "biologicalFeatureId": "multi",
                    },
                    {
                        "recordKey": "record-b",
                        "biologicalFeatureId": "fallback",
                    },
                ],
            }
        ],
        "annotations": [
            {
                "record_index": 1,
                "track_id": "track-1",
                "set_id": "set-1",
                "id": "ann-1",
                "mark": "highlight",
                "label": "DOM label",
                "start": 4,
                "end": 8,
                "dom_id": "annotation-dom",
                "record_id": "record-b",
            }
        ],
        "comparisonMatches": [
            {
                "id": "pair-1",
                "match_kind": "pairwise",
                "fill": "#8899aa",
                "query_record_index": "0",
                "subject_record_index": "1",
                "identity": "97.5",
                "queryFeatureReferences": [
                    {
                        "recordKey": "record-a",
                        "biologicalFeatureId": "multi",
                    }
                ],
                "queryRecordKey": "record-a",
                "queryBiologicalFeatureId": "multi",
                "subjectFeatureReferences": [
                    {
                        "recordKey": "record-b",
                        "biologicalFeatureId": "suffix",
                    }
                ],
                "subjectRecordKey": "record-b",
                "subjectBiologicalFeatureId": "suffix",
            },
            {
                "id": "group-1",
                "match_kind": "orthogroup",
                "orthogroup_ids": ["og-1"],
                "fill": "#778899",
                "query_record_index": "0",
                "subject_record_index": "1",
                "queryFeatureReferences": [
                    {
                        "recordKey": "record-a",
                        "biologicalFeatureId": "multi",
                    }
                ],
                "queryRecordKey": "record-a",
                "queryBiologicalFeatureId": "multi",
                "subjectFeatureReferences": [
                    {
                        "recordKey": "record-b",
                        "biologicalFeatureId": "fallback",
                    }
                ],
                "subjectRecordKey": "record-b",
                "subjectBiologicalFeatureId": "fallback",
            },
        ],
    }


def test_feature_catalog_preserves_fallback_feature_dom_order() -> None:
    context = InteractiveSvgContext(
        record_keys=("record-a",),
        biological_features=(
            {
                "stable_feature_id": "second",
                "record_idx": 0,
                "feature_index": 1,
                "type": "gene",
            },
            {
                "stable_feature_id": "first",
                "record_idx": 0,
                "feature_index": 0,
                "type": "CDS",
            },
        ),
    )
    svg = """\
<svg xmlns="http://www.w3.org/2000/svg">
  <path id="first" data-gbdraw-feature-id="first" data-gbdraw-record-index="0" />
  <path id="second" data-gbdraw-feature-id="second" data-gbdraw-record-index="0" />
</svg>
"""

    item = build_feature_catalog_item(
        svg,
        context,
        result_index=0,
        result_name="fallback-order.svg",
    )

    assert [feature["svgId"] for feature in item["features"]] == [
        "first",
        "second",
    ]


def test_sequence_source_deduplication_is_order_independent_and_fail_closed() -> None:
    matches = [
        {
            "match_kind": "pairwise",
            "query_record_index": 0,
            "subject_record_index": 0,
        }
    ]
    source_a = {
        "key": "linear:record:0",
        "origin": "linear-record",
        "recordIndex": 0,
        "recordId": "record-a",
        "sequence": "AAAA",
    }
    source_b = {**source_a, "sequence": "CCCC"}

    identical = feature_catalog_module._deduplicated_sequence_sources(
        matches,
        [source_a, dict(source_a)],
    )
    assert identical == [source_a]

    for sources in ((source_a, source_b), (source_b, source_a)):
        with pytest.raises(GbdrawError, match="duplicated with conflicting content"):
            feature_catalog_module._deduplicated_sequence_sources(
                matches,
                list(sources),
            )

    with pytest.raises(GbdrawError, match="require a non-empty key"):
        feature_catalog_module._deduplicated_sequence_sources(
            matches,
            [{key: value for key, value in source_a.items() if key != "key"}],
        )

    item = {
        "resultIndex": 0,
        "resultName": "diagram.svg",
        "recordKeys": [],
        "features": [],
        "biologicalFeatures": [],
        "orthogroups": [],
        "annotations": [],
        "comparisonMatches": [],
        "sequenceSources": [source_a, dict(source_a)],
    }
    with pytest.raises(GbdrawError, match="unique non-empty keys"):
        select_feature_catalog_item(
            {"schema": 3, "items": [item]},
            result_index=0,
            result_name="diagram.svg",
        )


def test_feature_catalog_rejects_missing_conflicting_and_duplicate_match_ids() -> None:
    base_item = {
        "resultIndex": 0,
        "resultName": "diagram.svg",
        "recordKeys": [],
        "features": [],
        "biologicalFeatures": [],
        "orthogroups": [],
        "annotations": [],
        "comparisonMatches": [],
    }
    invalid_match_sets = [
        [{"match_kind": "pairwise"}],
        [{"id": "M1", "matchId": "M2"}],
        [{"id": "M1"}, {"match_id": "M1"}],
    ]

    for comparison_matches in invalid_match_sets:
        with pytest.raises(GbdrawError, match="match ID"):
            select_feature_catalog_item(
                {
                    "schema": 3,
                    "items": [
                        {**base_item, "comparisonMatches": comparison_matches}
                    ],
                },
                result_index=0,
                result_name="diagram.svg",
            )


def test_feature_catalog_rejects_ambiguous_orthogroup_identity() -> None:
    member = {
        "recordKey": "record-a",
        "biologicalFeatureId": "feature-a",
    }
    base_item = {
        "resultIndex": 0,
        "resultName": "diagram.svg",
        "recordKeys": ["record-a"],
        "features": [],
        "biologicalFeatures": [dict(member)],
        "orthogroups": [],
        "annotations": [],
        "comparisonMatches": [],
    }
    invalid_group_sets = [
        [{"members": [member]}],
        [{"id": "og-a", "orthogroupId": "og-b", "members": [member]}],
        [
            {"id": "og-a", "members": [member]},
            {"orthogroup_id": "og-a", "members": []},
        ],
        [{"id": "og-a", "members": [member, dict(member)]}],
    ]

    for orthogroups in invalid_group_sets:
        with pytest.raises(GbdrawError, match="[Oo]rthogroup"):
            select_feature_catalog_item(
                {
                    "schema": 3,
                    "items": [{**base_item, "orthogroups": orthogroups}],
                },
                result_index=0,
                result_name="diagram.svg",
            )


def _sequence_ownership_case() -> tuple[InteractiveSvgContext, str]:
    full_note = ("x" * 49) + "😀tail"
    compact_note = ("x" * 49) + "😀"
    context = InteractiveSvgContext(
        record_keys=("stable-record-key",),
        features=(
            {
                "svg_id": "stable-feature",
                "stable_feature_id": "stable-feature",
                "rendered_feature_svg_id": "rendered-feature",
                "record_id": "public-record-id",
                "record_idx": 0,
                "type": "CDS",
                "qualifiers": {
                    "locus_tag": ["LOCUS_001"],
                    "translation": ["MK"],
                },
            },
        ),
        biological_features=(
            {
                "id": "f0",
                "stable_feature_id": "source-feature",
                "record_id": "public-record-id",
                "record_idx": 0,
                "feature_index": 0,
                "type": "source",
                "qualifiers": {"organism": ["Example organism"]},
            },
            {
                "id": "f1",
                "svg_id": "stable-feature",
                "stable_svg_id": "stable-feature",
                "stable_feature_id": "stable-feature",
                "record_id": "public-record-id",
                "record_idx": 0,
                "feature_index": 1,
                "type": "CDS",
                "start": 0,
                "end": 9,
                "strand": "+",
                "location_parts": [
                    {
                        "start": 0,
                        "end": 9,
                        "strand": "+",
                        "display": "1..9",
                    }
                ],
                "protein_id": "PROTEIN_001",
                "locus_tag": "LOCUS_001",
                "old_locus_tag": "OLD_LOCUS_001",
                "gene": "example_gene",
                "product": "Example enzyme",
                "note": compact_note,
                "source_protein_id": "PROTEIN_001",
                "qualifiers": {
                    "protein_id": ["PROTEIN_001"],
                    "locus_tag": ["LOCUS_001"],
                    "old_locus_tag": ["OLD_LOCUS_001"],
                    "gene": ["example_gene"],
                    "product": ["Example enzyme"],
                    "note": [full_note],
                    "translation": ["MK"],
                },
                "selector": {
                    "hash": "stable-feature",
                    "qualifiers": {
                        "locus_tag": ["LOCUS_001"],
                        "translation": ["MK"],
                    },
                },
            },
        ),
        orthogroups=(
            {
                "id": "og-1",
                "member_count": 1,
                "record_coverage_count": 1,
                "orthologEdges": [
                    {
                        "orthogroupId": "og-1",
                        "queryProteinId": "PROTEIN_001",
                        "subjectProteinId": "PROTEIN_001",
                    }
                ],
                "orthologPaths": [
                    {
                        "pathId": "og-1.path-1",
                        "proteinIds": ["PROTEIN_001"],
                    }
                ],
                "relatedEdges": [
                    {
                        "edgeKind": "weak_bridge",
                        "queryProteinId": "PROTEIN_001",
                    }
                ],
                "members": [
                    {
                        "orthogroupId": "og-1",
                        "recordIndex": 0,
                        "featureIndex": 1,
                        "stableFeatureSvgId": "stable-feature",
                        "proteinId": "PROTEIN_001",
                        "representative": True,
                        "role": "anchor",
                        "confidence": "high",
                        "assignment_reason": "reciprocal best hit",
                        "supportingEdges": ["internal-edge-id"],
                        "bestCoreSupport": 0.0,
                        "secondBestCoreSupport": 0.0,
                        "start": 0,
                        "end": 9,
                        "gene": "duplicated gene",
                        "product": "duplicated product",
                    }
                ],
            },
        ),
    )
    svg = """\
<svg xmlns="http://www.w3.org/2000/svg">
  <path id="rendered-feature"
        data-gbdraw-feature-id="rendered-feature"
        data-gbdraw-stable-feature-id="stable-feature"
        data-gbdraw-record-index="0"
        fill="#123456" />
  <path id="comparison-match"
        data-gbdraw-match-id="match-1"
        data-match-kind="pairwise"
        data-query-record-index="0"
        data-subject-record-index="0"
        data-query-feature-svg-id="rendered-feature"
        data-subject-feature-svg-id="rendered-feature"
        data-query-protein-id="PROTEIN_001"
        data-subject-protein-id="PROTEIN_001" />
</svg>
"""
    return context, svg


def _sequence_ownership_records() -> CatalogSequenceRecords:
    """The drawn record of ``_sequence_ownership_case``: its source feature 0 and its CDS, feature 1."""

    record = SeqRecord(
        Seq("ATGAAATAAGGG"),
        id="public-record-id",
        features=[
            SeqFeature(FeatureLocation(0, 12, strand=1), type="source"),
            SeqFeature(
                FeatureLocation(0, 9, strand=1),
                type="CDS",
                qualifiers={"locus_tag": ["LOCUS_001"], "translation": ["MK"]},
            ),
        ],
    )
    return CatalogSequenceRecords(mode="linear", records=(record,), unit_keys=("stable-record-key",))


def test_feature_catalog_normalizes_references_and_sequence_ownership() -> None:
    context, svg = _sequence_ownership_case()

    item = build_feature_catalog_item(
        svg,
        context,
        result_index=2,
        result_name="result.svg",
    )

    assert item["resultIndex"] == 2
    assert item["resultName"] == "result.svg"
    assert item["recordKeys"] == ["stable-record-key"]
    assert [feature["type"] for feature in item["biologicalFeatures"]] == ["CDS"]

    biological = item["biologicalFeatures"][0]
    biological_id = biological["biologicalFeatureId"]
    assert biological["recordKey"] == "stable-record-key"
    assert biological_id == "stable-feature"
    assert "stableFeatureId" not in biological
    assert "record_idx" not in biological
    assert "selector" not in biological
    assert "source_protein_id" not in biological
    assert "protein_id" not in biological
    assert "locus_tag" not in biological
    assert "old_locus_tag" not in biological
    assert "gene" not in biological
    assert "product" not in biological
    assert "note" not in biological
    assert "location_parts" not in biological
    # The stored catalog (schema 6) holds no sequence: /translation stays a qualifier.
    assert biological["qualifiers"]["translation"] == ["MK"]
    assert not STORED_SEQUENCE_KEYS & set(biological)
    assert "translationFromAminoAcidSequence" not in biological

    assert item["features"] == [
        {
            "svgId": "rendered-feature",
            "recordKey": "stable-record-key",
            "biologicalFeatureId": biological_id,
            "fillColor": "#123456",
            "drawnSelector": None,
        }
    ]
    group = item["orthogroups"][0]
    assert group["orthologEdgeCount"] == 1
    assert group["orthologPathCount"] == 1
    assert group["relatedEdgeCount"] == 1
    assert "orthologEdges" not in group
    assert "orthologPaths" not in group
    assert "relatedEdges" not in group
    member = group["members"][0]
    assert member["recordKey"] == "stable-record-key"
    assert member["biologicalFeatureId"] == biological_id
    assert member["representative"] is True
    assert member["assignmentReason"] == "reciprocal best hit"
    assert "assignment_reason" not in member
    assert "supportingEdges" not in member
    assert "bestCoreSupport" not in member
    assert "secondBestCoreSupport" not in member
    assert "start" not in member
    assert "end" not in member
    assert "gene" not in member
    assert "product" not in member

    match = item["comparisonMatches"][0]
    assert match["queryBiologicalFeatureId"] == biological_id
    assert match["subjectBiologicalFeatureId"] == biological_id
    assert match["queryRecordKey"] == "stable-record-key"
    assert match["subjectRecordKey"] == "stable-record-key"
    assert "query_feature_svg_id" not in match
    assert "subject_feature_svg_id" not in match
    assert "query_protein_id" not in match
    assert "subject_protein_id" not in match
    assert "sequenceSources" not in item
    assert json.dumps(item).count("ATGAAATAA") == 0

    # The export profile reads the sequences from the drawn record and keeps the compact encoding.
    item = embed_catalog_item(item, _sequence_ownership_records())
    biological = item["biologicalFeatures"][0]
    assert "translation" not in biological["qualifiers"]
    assert biological["translationFromAminoAcidSequence"] is True
    assert biological["sequenceSourceIndex"] == 0
    assert "nucleotide_sequence" not in biological
    assert [source["key"] for source in item["sequenceSources"]] == [
        "linear:record:0"
    ]

    encoded = json.dumps(item)
    assert encoded.count('"nucleotide_sequence": "ATGAAATAA"') == 0
    assert encoded.count('"sequence": "ATGAAATAAGGG"') == 1
    assert encoded.count('"MK"') == 1
    assert (
        materialize_catalog_nucleotide_sequence(
            biological,
            item["sequenceSources"],
        )
        == "ATGAAATAA"
    )
    invalid_item = json.loads(json.dumps(item))
    invalid_item["biologicalFeatures"][0]["end"] = 99
    with pytest.raises(
        GbdrawError,
        match="invalid nucleotide sequence source reference",
    ):
        select_feature_catalog_item(
            {"schema": 3, "items": [invalid_item]},
            result_index=2,
            result_name="result.svg",
        )
    for conflict in ("DIFFERENT", "", " ", None, [], [None], 0, False):
        invalid_translation = json.loads(json.dumps(item))
        invalid_translation["biologicalFeatures"][0]["qualifiers"][
            "translation"
        ] = conflict
        with pytest.raises(
            GbdrawError,
            match="invalid translation source reference",
        ):
            select_feature_catalog_item(
                {"schema": 3, "items": [invalid_translation]},
                result_index=2,
                result_name="result.svg",
            )
    for invalid_amino_acid in (0, False, {}, []):
        invalid_translation = json.loads(json.dumps(item))
        invalid_translation["biologicalFeatures"][0][
            "amino_acid_sequence"
        ] = invalid_amino_acid
        with pytest.raises(
            GbdrawError,
            match="invalid translation source reference",
        ):
            select_feature_catalog_item(
                {"schema": 3, "items": [invalid_translation]},
                result_index=2,
                result_name="result.svg",
            )
    camel_amino_acid = json.loads(json.dumps(item))
    camel_feature = camel_amino_acid["biologicalFeatures"][0]
    camel_feature["aminoAcidSequence"] = camel_feature.pop(
        "amino_acid_sequence"
    )
    select_feature_catalog_item(
        {"schema": 3, "items": [camel_amino_acid]},
        result_index=2,
        result_name="result.svg",
    )
    for shadowing_value in (None, ""):
        shadowed_amino_acid = json.loads(json.dumps(camel_amino_acid))
        shadowed_amino_acid["biologicalFeatures"][0][
            "amino_acid_sequence"
        ] = shadowing_value
        with pytest.raises(
            GbdrawError,
            match="invalid translation source reference",
        ):
            select_feature_catalog_item(
                {"schema": 3, "items": [shadowed_amino_acid]},
                result_index=2,
                result_name="result.svg",
            )
    for invalid_sequence in (123, "ATG AAA"):
        invalid_source = json.loads(json.dumps(item))
        invalid_source["sequenceSources"][0]["sequence"] = invalid_sequence
        with pytest.raises(
            GbdrawError,
            match="invalid nucleotide sequence source reference",
        ):
            select_feature_catalog_item(
                {"schema": 3, "items": [invalid_source]},
                result_index=2,
                result_name="result.svg",
            )
    unreferenced_invalid_source = json.loads(json.dumps(item))
    unreferenced_invalid_source["sequenceSources"].append(
        {
            "key": "linear:record:invalid",
            "origin": "linear-record",
            "recordIndex": 0,
            "sequence": "ATG AAA",
        }
    )
    with pytest.raises(
        GbdrawError,
        match="invalid nucleotide sequence source reference",
    ):
        select_feature_catalog_item(
            {"schema": 3, "items": [unreferenced_invalid_source]},
            result_index=2,
            result_name="result.svg",
        )
    coexisting_sequence = json.loads(json.dumps(item))
    coexisting_sequence["biologicalFeatures"][0][
        "nucleotide_sequence"
    ] = "ATGAAATAA"
    with pytest.raises(
        GbdrawError,
        match="invalid nucleotide sequence source reference",
    ):
        select_feature_catalog_item(
            {"schema": 3, "items": [coexisting_sequence]},
            result_index=2,
            result_name="result.svg",
        )


def test_feature_catalog_references_only_exactly_reconstructible_sequences() -> None:
    source_sequence = "AAAACCCCGGGGTTTT"
    biological_features = (
        {
            "stable_feature_id": "plus",
            "record_idx": 0,
            "feature_index": 0,
            "type": "CDS",
            "start": 0,
            "end": 4,
            "strand": "+",
        },
        {
            "stable_feature_id": "minus",
            "record_idx": 0,
            "feature_index": 1,
            "type": "CDS",
            "start": 4,
            "end": 8,
            "strand": "-",
        },
        {
            "stable_feature_id": "multipart",
            "record_idx": 0,
            "feature_index": 2,
            "type": "CDS",
            "start": 0,
            "end": 16,
            "strand": "+",
            "location_parts": [
                {"start": 0, "end": 2, "strand": "+"},
                {"start": 12, "end": 16, "strand": "-"},
            ],
        },
        {
            "stable_feature_id": "mismatch",
            "record_idx": 0,
            "feature_index": 3,
            "type": "CDS",
            "start": 8,
            "end": 12,
            "strand": "+",
            "qualifiers": {"translation": ["DIFFERENT"]},
        },
    )
    context = InteractiveSvgContext(
        record_keys=("record-key",),
        features=(biological_features[0],),
        biological_features=biological_features,
    )
    sources = [
        {
            "key": "linear:record:0",
            "recordId": "record-id",
            "sequence": source_sequence,
            "origin": "linear-record",
            "recordIndex": 0,
        },
    ]
    # The sequences the export reads for each row; the mismatch stands for one no source reconstructs.
    sequences = {
        "plus": "AAAA",
        "minus": "GGGG",
        "multipart": "AAAAAA",
        "mismatch": "TTTT",
    }
    svg = """\
<svg xmlns="http://www.w3.org/2000/svg">
  <path id="plus" data-gbdraw-feature-id="plus"
        data-gbdraw-stable-feature-id="plus" data-gbdraw-record-index="0" />
  <path id="match" data-gbdraw-match-id="match-1"
        data-match-kind="pairwise" data-query-record-index="0"
        data-subject-record-index="0" data-query-feature-svg-id="plus"
        data-subject-feature-svg-id="plus" />
</svg>
"""

    item = build_feature_catalog_item(
        svg,
        context,
        result_index=0,
        result_name="diagram.svg",
    )

    rows = [
        feature_catalog_module._row_with_sequences(
            row,
            {
                "nucleotideSequence": sequences[row["biologicalFeatureId"]],
                "aminoAcidSequence": "MK" if row["biologicalFeatureId"] == "mismatch" else "",
                "sequenceWarnings": [],
            },
        )
        for row in item["biologicalFeatures"]
    ]
    feature_catalog_module._reference_reconstructible_nucleotide_sequences(rows, ["record-key"], sources)
    by_id = {feature["biologicalFeatureId"]: feature for feature in rows}
    for feature_id, expected in (
        ("plus", "AAAA"),
        ("minus", "GGGG"),
        ("multipart", "AAAAAA"),
    ):
        feature = by_id[feature_id]
        assert feature["sequenceSourceIndex"] == 0
        assert "nucleotide_sequence" not in feature
        assert (
            materialize_catalog_nucleotide_sequence(
                feature,
                sources,
            )
            == expected
        )

    mismatch = by_id["mismatch"]
    assert "sequenceSourceIndex" not in mismatch
    assert mismatch["nucleotide_sequence"] == "TTTT"
    assert "translationFromAminoAcidSequence" not in mismatch
    assert mismatch["qualifiers"]["translation"] == ["DIFFERENT"]


def test_feature_catalog_compacts_translation_after_alias_resolution() -> None:
    source_feature = {
        "stable_feature_id": "translation-order",
        "record_idx": 0,
        "feature_index": 0,
        "type": "CDS",
        "amino_acid_sequence": "MPEP",
        "qualifiers": {"translation": ["", "MPEP"]},
    }
    context = InteractiveSvgContext(
        record_keys=("record-key",),
        features=(source_feature,),
        biological_features=(source_feature,),
    )
    svg = """\
<svg xmlns="http://www.w3.org/2000/svg">
  <path id="translation-order"
        data-gbdraw-feature-id="translation-order"
        data-gbdraw-stable-feature-id="translation-order"
        data-gbdraw-record-index="0" />
</svg>
"""

    item = build_feature_catalog_item(
        svg,
        context,
        result_index=0,
        result_name="diagram.svg",
    )

    biological = item["biologicalFeatures"][0]
    assert biological["qualifiers"]["translation"] == ["MPEP"]
    assert "translationFromAminoAcidSequence" not in biological


def test_feature_catalog_disambiguates_identical_biological_feature_ids() -> None:
    context = InteractiveSvgContext(
        record_keys=("record-key",),
        biological_features=(
            {
                "stable_feature_id": "duplicate",
                "record_idx": 0,
                "feature_index": 4,
                "type": "CDS",
            },
            {
                "stable_feature_id": "duplicate",
                "record_idx": 0,
                "feature_index": 7,
                "type": "CDS",
            },
        ),
    )

    item = build_feature_catalog_item(
        '<svg xmlns="http://www.w3.org/2000/svg" />',
        context,
        result_index=0,
        result_name="empty.svg",
    )

    identities = [
        feature["biologicalFeatureId"]
        for feature in item["biologicalFeatures"]
    ]
    assert len(set(identities)) == 2
    assert all(identity.startswith("duplicate~") for identity in identities)
    assert [
        feature["sourceFeatureIndex"]
        for feature in item["biologicalFeatures"]
    ] == [4, 7]


def test_feature_catalog_keeps_the_id_its_source_catalog_gave_a_row() -> None:
    """A row the extractor made keeps the ID its source feature catalog gave it, even when the item carries none of
    the features whose hash it shares (OV-4099: a crop or a window draws one of two colliding features)."""

    context = InteractiveSvgContext(
        record_keys=("record-key",),
        biological_features=(
            {
                "stable_feature_id": "duplicate",
                "source_biological_feature_id": "duplicate~7",
                "record_idx": 0,
                "feature_index": 7,
                "type": "CDS",
            },
        ),
    )

    item = build_feature_catalog_item(
        '<svg xmlns="http://www.w3.org/2000/svg" />',
        context,
        result_index=0,
        result_name="crop.svg",
    )

    (feature,) = item["biologicalFeatures"]
    assert feature["biologicalFeatureId"] == "duplicate~7"
    assert "source_biological_feature_id" not in feature


def test_feature_catalog_preserves_duplicate_location_source_identity() -> None:
    context = InteractiveSvgContext(
        record_keys=("record-key",),
        features=(
            {
                "stable_feature_id": "same-location",
                "rendered_feature_svg_id": "same-location__i4",
                "record_idx": 0,
                "feature_index": 4,
                "type": "CDS",
            },
            {
                "stable_feature_id": "same-location",
                "rendered_feature_svg_id": "same-location__i7",
                "record_idx": 0,
                "feature_index": 7,
                "type": "CDS",
            },
        ),
        biological_features=(
            {
                "stable_feature_id": "same-location",
                "record_idx": 0,
                "feature_index": 4,
                "type": "CDS",
            },
            {
                "stable_feature_id": "same-location",
                "record_idx": 0,
                "feature_index": 7,
                "type": "CDS",
            },
        ),
    )
    svg = """\
<svg xmlns="http://www.w3.org/2000/svg">
  <path id="same-location__i4"
        data-gbdraw-feature-id="same-location__i4"
        data-gbdraw-stable-feature-id="same-location"
        data-gbdraw-record-index="0"
        data-gbdraw-source-feature-index="4" />
  <path id="same-location__i7"
        data-gbdraw-feature-id="same-location__i7"
        data-gbdraw-stable-feature-id="same-location"
        data-gbdraw-record-index="0"
        data-gbdraw-source-feature-index="7" />
  <path data-gbdraw-match-id="duplicate-location-endpoints"
        data-match-kind="pairwise"
        data-query-record-index="0"
        data-query-feature-svg-id="same-location__i4;same-location__i7"
        data-query-stable-feature-svg-id="same-location;same-location"
        data-query-feature-index="4;7" />
</svg>
"""

    item = build_feature_catalog_item(
        svg,
        context,
        result_index=0,
        result_name="duplicates.svg",
    )
    by_source_index = {
        feature["sourceFeatureIndex"]: feature["biologicalFeatureId"]
        for feature in item["biologicalFeatures"]
    }
    assert set(by_source_index) == {4, 7}
    assert item["comparisonMatches"][0]["queryFeatureReferences"] == [
        {
            "recordKey": "record-key",
            "biologicalFeatureId": by_source_index[4],
        },
        {
            "recordKey": "record-key",
            "biologicalFeatureId": by_source_index[7],
        },
    ]
    select_feature_catalog_item(
        {"schema": 3, "items": [item]},
        result_index=0,
        result_name="duplicates.svg",
    )
    item["biologicalFeatures"][0].pop("sourceFeatureIndex")
    with pytest.raises(GbdrawError, match="unique source feature indexes"):
        select_feature_catalog_item(
            {"schema": 3, "items": [item]},
            result_index=0,
            result_name="duplicates.svg",
        )


@pytest.mark.parametrize(
    "identity_overrides",
    (
        {"record_idx": "0.9"},
        {"record_idx": -1},
        {"record_idx": 0, "recordIndex": 1},
        {"stable_feature_id": "stable-a", "stableFeatureId": "stable-b"},
        {"feature_index": 7, "featureIndex": 9},
    ),
)
def test_feature_catalog_rejects_invalid_or_conflicting_source_aliases(
    identity_overrides: dict[str, object],
) -> None:
    biological = {
        "record_idx": 0,
        "stable_feature_id": "stable-a",
        "feature_index": 7,
        "type": "CDS",
        **identity_overrides,
    }
    context = InteractiveSvgContext(
        record_keys=("record-key", "other-record-key"),
        biological_features=(biological,),
    )

    with pytest.raises(GbdrawError):
        build_feature_catalog_item(
            '<svg xmlns="http://www.w3.org/2000/svg" />',
            context,
            result_index=0,
            result_name="invalid.svg",
        )


def test_feature_catalog_rejects_duplicate_canonical_source_identity() -> None:
    source = {
        "record_idx": 0,
        "stable_feature_id": "duplicate",
        "feature_index": 7,
        "type": "CDS",
    }
    context = InteractiveSvgContext(
        record_keys=("record-key",),
        biological_features=(source, dict(source)),
    )

    with pytest.raises(GbdrawError, match="duplicate biological source identity"):
        build_feature_catalog_item(
            '<svg xmlns="http://www.w3.org/2000/svg" />',
            context,
            result_index=0,
            result_name="duplicate.svg",
        )


@pytest.mark.parametrize(
    "member",
    (
        {
            "recordIndex": 0,
            "proteinId": "PUBLIC_001",
            "sourceProteinId": "PUBLIC_001",
        },
        {
            "recordIndex": 0,
            "featureIndex": 7,
            "stableFeatureSvgId": "different-stable-id",
            "proteinId": "PUBLIC_001",
        },
        {
            "featureIndex": 7,
            "stableFeatureSvgId": "stable-feature",
            "proteinId": "PUBLIC_001",
        },
        {
            "stableFeatureSvgId": "stable-feature",
            "proteinId": "PUBLIC_001",
        },
    ),
)
def test_feature_catalog_fails_closed_without_matching_source_identity(
    member: dict[str, object],
) -> None:
    context = InteractiveSvgContext(
        record_keys=("record-key",),
        biological_features=(
            {
                "stable_feature_id": "stable-feature",
                "record_idx": 0,
                "feature_index": 7,
                "protein_id": "PUBLIC_001",
                "type": "CDS",
            },
        ),
        orthogroups=(
            {
                "id": "og-public-id-is-display-only",
                "members": [member],
            },
        ),
    )

    with pytest.raises(
        GbdrawError,
        match=(
            "record-scoped stable feature ID or source feature index"
        ),
    ):
        build_feature_catalog_item(
            '<svg xmlns="http://www.w3.org/2000/svg" />',
            context,
            result_index=0,
            result_name="empty.svg",
        )


def test_feature_catalog_resolves_hidden_match_endpoints_by_source_identity() -> None:
    context = InteractiveSvgContext(
        record_keys=("query-record", "subject-record"),
        biological_features=(
            {
                "stable_feature_id": "stable-query",
                "record_idx": 0,
                "feature_index": 3,
                "protein_id": "PUBLIC_QUERY",
                "type": "CDS",
            },
            {
                "stable_feature_id": "stable-subject",
                "record_idx": 1,
                "feature_index": 5,
                "protein_id": "PUBLIC_SUBJECT",
                "type": "CDS",
            },
        ),
    )
    svg = """\
<svg xmlns="http://www.w3.org/2000/svg">
  <path data-gbdraw-match-id="hidden-endpoints"
        data-match-kind="pairwise"
        data-query-record-index="0"
        data-subject-record-index="1"
        data-query-stable-feature-svg-id="stable-query"
        data-subject-stable-feature-svg-id="stable-subject"
        data-query-feature-index="3"
        data-subject-feature-index="5"
        data-query-protein-id="NOT_A_JOIN_KEY"
        data-subject-protein-id="NOT_A_JOIN_KEY" />
</svg>
"""

    item = build_feature_catalog_item(
        svg,
        context,
        result_index=0,
        result_name="hidden.svg",
    )

    match = item["comparisonMatches"][0]
    assert match["queryRecordKey"] == "query-record"
    assert match["queryBiologicalFeatureId"] == "stable-query"
    assert match["subjectRecordKey"] == "subject-record"
    assert match["subjectBiologicalFeatureId"] == "stable-subject"
    assert "query_protein_id" not in match
    assert "subject_protein_id" not in match


def test_feature_catalog_distinguishes_membership_and_presentation_scopes() -> None:
    svg = """\
<svg xmlns="http://www.w3.org/2000/svg">
  <path data-gbdraw-match-id="orthogroup-match"
        data-match-kind="orthogroup"
        data-orthogroup-id="og-1"
        data-group-kind="orthogroup"
        data-group-scope="cross_record" />
</svg>
"""

    item = build_feature_catalog_item(
        svg,
        InteractiveSvgContext(),
        result_index=0,
        result_name="orthogroup.svg",
    )

    assert item["orthogroups"] == [
        {"id": "og-1", "scope": "cross_record", "members": []}
    ]
    assert item["comparisonMatches"][0]["orthogroup_ids"] == ["og-1"]
    select_feature_catalog_item(
        {"schema": 3, "items": [item]},
        result_index=0,
        result_name="orthogroup.svg",
    )

    with pytest.raises(GbdrawError, match="invalid membership scope"):
        build_feature_catalog_item(
            svg.replace("cross_record", "invalid"),
            InteractiveSvgContext(),
            result_index=0,
            result_name="orthogroup.svg",
        )


def test_feature_catalog_derives_collinear_group_presentation_from_matches() -> None:
    biological_features = (
        {
            "stable_feature_id": "stable-query",
            "record_idx": 0,
            "feature_index": 3,
            "type": "CDS",
        },
        {
            "stable_feature_id": "stable-subject",
            "record_idx": 1,
            "feature_index": 5,
            "type": "CDS",
        },
    )
    context = InteractiveSvgContext(
        record_keys=("query-record", "subject-record"),
        biological_features=biological_features,
        orthogroups=(
            {
                "id": "og-1",
                "scope": "cross_record",
                "members": [
                    {"recordIndex": 0, "stableFeatureSvgId": "stable-query"},
                    {"recordIndex": 1, "stableFeatureSvgId": "stable-subject"},
                ],
            },
        ),
    )
    svg = """\
<svg xmlns="http://www.w3.org/2000/svg">
  <path data-gbdraw-match-id="collinear-match"
        data-match-kind="collinear"
        data-orthogroup-id="og-1"
        data-group-kind="collinear_gene_group"
        data-collinear-group-scope="adjacent_local"
        data-query-record-index="0"
        data-subject-record-index="1"
        data-query-stable-feature-svg-id="stable-query"
        data-subject-stable-feature-svg-id="stable-subject"
        data-query-feature-index="3"
        data-subject-feature-index="5" />
</svg>
"""

    item = build_feature_catalog_item(
        svg,
        context,
        result_index=0,
        result_name="collinear.svg",
    )

    group = item["orthogroups"][0]
    assert group["scope"] == "cross_record"
    assert group["presentationScope"] == "adjacent_local"
    assert group["collinearGroupScope"] == "adjacent_local"
    assert group["groupKind"] == "collinear_gene_group"

    with pytest.raises(GbdrawError, match="missing orthogroup metadata"):
        build_feature_catalog_item(
            svg,
            InteractiveSvgContext(
                record_keys=("query-record", "subject-record"),
                biological_features=biological_features,
            ),
            result_index=0,
            result_name="collinear.svg",
        )


def test_feature_catalog_applies_collinear_presentation_to_unrendered_groups() -> None:
    biological_features = (
        {
            "stable_feature_id": "stable-query",
            "record_idx": 0,
            "feature_index": 3,
            "type": "CDS",
        },
        {
            "stable_feature_id": "stable-subject",
            "record_idx": 1,
            "feature_index": 5,
            "type": "CDS",
        },
    )
    members = [
        {"recordIndex": 0, "stableFeatureSvgId": "stable-query"},
        {"recordIndex": 1, "stableFeatureSvgId": "stable-subject"},
    ]
    context = InteractiveSvgContext(
        record_keys=("query-record", "subject-record"),
        biological_features=biological_features,
        orthogroups=(
            {"id": "og-rendered", "scope": "cross_record", "members": members},
            {"id": "og-unrendered", "scope": "record_local", "members": members},
        ),
        collinearity_search_scope="adjacent",
    )
    svg = """\
<svg xmlns="http://www.w3.org/2000/svg">
  <path data-gbdraw-match-id="collinear-match"
        data-match-kind="collinear"
        data-orthogroup-id="og-rendered"
        data-group-kind="collinear_gene_group"
        data-collinear-group-scope="adjacent_local"
        data-query-record-index="0"
        data-subject-record-index="1"
        data-query-stable-feature-svg-id="stable-query"
        data-subject-stable-feature-svg-id="stable-subject"
        data-query-feature-index="3"
        data-subject-feature-index="5" />
</svg>
"""

    item = build_feature_catalog_item(
        svg,
        context,
        result_index=0,
        result_name="collinear.svg",
    )

    assert {group["scope"] for group in item["orthogroups"]} == {
        "cross_record",
        "record_local",
    }
    assert {
        (
            group["presentationScope"],
            group["collinearGroupScope"],
            group["groupKind"],
        )
        for group in item["orthogroups"]
    } == {("adjacent_local", "adjacent_local", "collinear_gene_group")}

    conflicting_svg = svg.replace(
        'data-group-kind="collinear_gene_group"',
        'data-group-kind="orthogroup"',
    ).replace(
        'data-collinear-group-scope="adjacent_local"',
        'data-collinear-group-scope="global_collinear"',
    )
    with pytest.raises(GbdrawError, match="conflicting collinearity presentation"):
        build_feature_catalog_item(
            conflicting_svg,
            context,
            result_index=0,
            result_name="collinear.svg",
        )


def test_feature_catalog_rejects_incomplete_group_presentation_aliases() -> None:
    item = {
        "resultIndex": 0,
        "resultName": "diagram.svg",
        "recordKeys": [],
        "features": [],
        "biologicalFeatures": [],
        "orthogroups": [
            {
                "id": "og-1",
                "members": [],
                "presentationScope": "adjacent_local",
                "groupKind": "collinear_gene_group",
            }
        ],
        "annotations": [],
        "comparisonMatches": [],
    }
    with pytest.raises(GbdrawError, match="incomplete or conflicting"):
        select_feature_catalog_item(
            {"schema": 3, "items": [item]},
            result_index=0,
            result_name="diagram.svg",
        )


@pytest.mark.parametrize(
    ("stable_feature_id", "feature_index"),
    (
        ("stable-subject", 1),
        ("stable-query", 1),
    ),
)
def test_feature_catalog_rejects_disagreeing_match_identity_fields(
    stable_feature_id: str,
    feature_index: int,
) -> None:
    context = InteractiveSvgContext(
        record_keys=("record-key",),
        features=(
            {
                "rendered_feature_svg_id": "rendered-query",
                "stable_feature_id": "stable-query",
                "record_idx": 0,
                "feature_index": 0,
                "type": "CDS",
            },
        ),
        biological_features=(
            {
                "stable_feature_id": "stable-query",
                "record_idx": 0,
                "feature_index": 0,
                "type": "CDS",
            },
            {
                "stable_feature_id": "stable-subject",
                "record_idx": 0,
                "feature_index": 1,
                "type": "CDS",
            },
        ),
    )
    svg = f"""\
<svg xmlns="http://www.w3.org/2000/svg">
  <path id="rendered-query"
        data-gbdraw-feature-id="rendered-query"
        data-gbdraw-stable-feature-id="stable-query"
        data-gbdraw-record-index="0" />
  <path data-gbdraw-match-id="inconsistent-endpoint"
        data-match-kind="pairwise"
        data-query-record-index="0"
        data-query-feature-svg-id="rendered-query"
        data-query-stable-feature-svg-id="{stable_feature_id}"
        data-query-feature-index="{feature_index}" />
</svg>
"""

    with pytest.raises(
        GbdrawError,
        match="identity fields do not resolve to the same biological feature",
    ):
        build_feature_catalog_item(
            svg,
            context,
            result_index=0,
            result_name="inconsistent.svg",
        )


def test_feature_catalog_references_one_biological_payload_from_many_renderings() -> None:
    rendered_count = 128
    stable_id = "stable-repeated-feature"
    sequence = "ATG" + ("ACGT" * 128) + "TAA"
    amino_acid = "M" + ("ACDEFGHIKLMNPQRSTVWY" * 8)
    context = InteractiveSvgContext(
        record_keys=("record-key",),
        features=tuple(
            {
                "stable_feature_id": stable_id,
                "rendered_feature_svg_id": f"rendered-{index}",
                "record_idx": 0,
                "feature_index": 17,
                "type": "CDS",
                "qualifiers": {
                    "product": ["Repeated protein"],
                    "translation": [amino_acid],
                },
            }
            for index in range(rendered_count)
        ),
        biological_features=(
            {
                "stable_feature_id": stable_id,
                "record_idx": 0,
                "feature_index": 17,
                "type": "CDS",
                "qualifiers": {
                    "product": ["Repeated protein"],
                    "translation": [amino_acid],
                },
            },
        ),
    )
    paths = "\n".join(
        (
            f'<path id="rendered-{index}" '
            f'data-gbdraw-feature-id="rendered-{index}" '
            f'data-gbdraw-stable-feature-id="{stable_id}" '
            'data-gbdraw-record-index="0" fill="#123456" />'
        )
        for index in range(rendered_count)
    )

    item = build_feature_catalog_item(
        f'<svg xmlns="http://www.w3.org/2000/svg">{paths}</svg>',
        context,
        result_index=0,
        result_name="repeated.svg",
    )

    assert len(item["features"]) == rendered_count
    assert len(item["biologicalFeatures"]) == 1
    references = {
        (feature["recordKey"], feature["biologicalFeatureId"])
        for feature in item["features"]
    }
    biological = item["biologicalFeatures"][0]
    assert references == {
        (biological["recordKey"], biological["biologicalFeatureId"])
    }
    assert all(
        set(feature)
        <= {"svgId", "recordKey", "biologicalFeatureId", "fillColor", "drawnSelector"}
        for feature in item["features"]
    )
    encoded = json.dumps(item)
    # Stored once, as the one biological row's /translation qualifier; the catalog stores no sequence.
    assert encoded.count(sequence) == 0
    assert encoded.count(amino_acid) == 1
    assert encoded.count('"translation"') == 1


def test_sequence_source_validation_is_bounded_by_source_count(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source_sequence = "ATG" + ("A" * 1_000_000)
    source = {
        "key": "linear:record:0",
        "origin": "linear-record",
        "recordIndex": 0,
        "sequence": source_sequence,
    }
    features = [
        {
            "recordKey": "record-key",
            "biologicalFeatureId": f"feature-{index}",
            "start": 0,
            "end": 3,
            "strand": "+",
            "nucleotide_sequence": "ATG",
        }
        for index in range(512)
    ]
    validation_calls = 0
    original = feature_catalog_module._canonical_sequence_source

    def counted(source_payload: object) -> str | None:
        nonlocal validation_calls
        validation_calls += 1
        return original(source_payload)  # type: ignore[arg-type]

    monkeypatch.setattr(
        feature_catalog_module,
        "_canonical_sequence_source",
        counted,
    )

    feature_catalog_module._reference_reconstructible_nucleotide_sequences(
        features,
        ["record-key"],
        [source],
    )
    assert validation_calls == 1
    assert all(feature["sequenceSourceIndex"] == 0 for feature in features)

    validation_calls = 0
    catalog = {
        "schema": 3,
        "items": [
            {
                "resultIndex": 0,
                "resultName": "diagram.svg",
                "recordKeys": ["record-key"],
                "features": [],
                "biologicalFeatures": features,
                "orthogroups": [],
                "annotations": [],
                "comparisonMatches": [],
                "sequenceSources": [source],
            }
        ],
    }
    select_feature_catalog_item(
        catalog,
        result_index=0,
        result_name="diagram.svg",
    )
    assert validation_calls == 1

    validation_calls = 0
    canonical_sources = canonical_catalog_sequence_sources([source])
    assert validation_calls == 1
    for feature in features:
        assert materialize_catalog_nucleotide_sequence(
            feature,
            [source],
            canonical_sources=canonical_sources,
        ) == "ATG"
    assert validation_calls == 1

    with pytest.raises(
        GbdrawError,
        match="invalid nucleotide sequence source",
    ):
        feature_catalog_module._reference_reconstructible_nucleotide_sequences(
            features,
            ["record-key"],
            [
                source,
                {
                    "origin": "linear-record",
                    "recordIndex": 0,
                    "sequence": "ATG AAA",
                },
            ],
        )


def test_catalog_match_payload_reports_record_source_coordinates() -> None:
    """Catalog-backed Interactive SVG popups show input-file coordinates (CO-10, PD-OI-076)."""

    from tests.test_record_display_interactive_browser import interactive_fixture

    for reverse in (False, True):
        _, _, catalog = interactive_fixture("linear", reverse)
        match = catalog["items"][0]["comparisonMatches"][0]
        source = {key: value for key, value in match.items() if "source_" in key or "table_" in key}
        # The table row 21..60 is in the search frame; a reversed record shows it at 80..41.
        assert (match["qstart"], match["qend"]) == (("80", "41") if reverse else ("21", "60"))
        assert source == ({"qsource_start": "21", "qsource_end": "60"} if reverse else {})

    fields = feature_catalog_module._record_source_interval_fields(
        {"match_kind": "pairwise", "query_record_index": "0", "qstart": "80", "qend": "41",
         "subject_record_index": "1", "sstart": "5", "send": "9"},
        {0: (101, 200, -1), 1: (11, 30, 1)},
    )
    # Same values as recordSourceInterval in services/record-source-coordinates.js.
    assert fields == {
        "qsource_start": "121", "qsource_end": "160", "qtable_interval": "21..60",
        "ssource_start": "15", "ssource_end": "19", "stable_interval": "5..9",
    }
    assert feature_catalog_module._record_source_interval_fields(
        {"match_kind": "homology", "query_record_index": "0", "qstart": "80", "qend": "41"},
        {0: (101, 200, -1)},
    ) == {}


def _former_reverse_complement_sequence(sequence: str) -> str:
    complements = {
        "A": "T", "C": "G", "G": "C", "T": "A", "U": "A", "R": "Y", "Y": "R",
        "S": "S", "W": "W", "K": "M", "M": "K", "B": "V", "D": "H", "H": "D",
        "V": "B", "N": "N", "-": "-",
    }
    return "".join(
        complements.get(base, "N")
        for base in reversed("".join(sequence.split()).upper())
    )


def test_reverse_complement_sequence_matches_the_former_per_base_mapping() -> None:
    import random

    from gbdraw.web_support.feature_catalog import _reverse_complement_sequence

    every_character = [chr(code) for code in range(0x300)]
    # Characters whose upper-case form is several characters or a different
    # letter ("ß", "ſ", "ı", ligatures) must be mapped after upper-casing.
    special = list("ßſıİŉǰﬃﬀ  　\t\r\n") + ["K", "Ａ"]
    for character in every_character + special:
        assert _reverse_complement_sequence(character) == (
            _former_reverse_complement_sequence(character)
        ), repr(character)

    rng = random.Random(11)
    alphabet = every_character + special + list("ACGTUacgtuNnRYKMSWBDHV- ") * 20
    for _ in range(300):
        text = "".join(rng.choice(alphabet) for _ in range(rng.randrange(0, 200)))
        assert _reverse_complement_sequence(text) == (
            _former_reverse_complement_sequence(text)
        )
    assert _reverse_complement_sequence("") == ""


def test_a_reused_catalog_normalization_starts_from_its_stored_features() -> None:
    """A request changes its copies of the normalized features, not the stored ones (M11)."""

    from gbdraw.api.prepared import PreparedBiologicalInputCache, register_prepared_value_identity

    context, svg = _sequence_ownership_case()
    # The stored rows do not depend on the comparison: the catalog stores no sequence.
    plain_svg = svg[: svg.index("  <path id=\"comparison-match\"")] + "</svg>\n"
    expected = build_feature_catalog_item(plain_svg, context, result_index=0, result_name="r.svg")
    cache = PreparedBiologicalInputCache()
    items = []
    stage_counts = []
    for source in (svg, plain_svg):
        diagnostics: dict[str, dict[str, int]] = {"metrics": {}}
        with cache.transaction(resource_paths={}, diagnostics=diagnostics):
            register_prepared_value_identity(context, ("context", 1))
            items.append(build_feature_catalog_item(source, context, result_index=0, result_name="r.svg"))
        stage_counts.append(
            {name: count for name, count in diagnostics["metrics"].items() if name.endswith(":catalog_normalization")}
        )
    # The first request builds the normalization, the second reuses it.
    assert stage_counts == [
        {"renderStageBuild:catalog_normalization": 1},
        {"renderStageHit:catalog_normalization": 1},
    ]
    assert "sequenceSourceIndex" not in items[0]["biologicalFeatures"][0]
    assert items[0]["biologicalFeatures"] == items[1]["biologicalFeatures"] == expected["biologicalFeatures"]


def _catalog_reads_fixture() -> str:
    svg, _ = _combined_catalog_fixture()
    # A record source span (PD-OI-076) and a non-ASCII label, so every read kind is present.
    return svg.replace(
        '<g id="features">',
        '<g id="features" data-gbdraw-record-index="1" data-gbdraw-record-source-start="3"'
        ' data-gbdraw-record-source-end="12" data-gbdraw-record-source-step="-1">',
    ).replace('data-gbdraw-annotation-label="DOM label"', 'data-gbdraw-annotation-label="DOM ラベル é"')


def test_catalog_reads_text_round_trips() -> None:
    """The ``catalog_item`` key text names the reads exactly: decoding it gives the same reads."""

    reads = feature_catalog_module._catalog_element_reads(ET.fromstring(_catalog_reads_fixture())).reads
    assert reads.record_source_spans == ((1, (3, 12, -1)),)
    assert len(reads.feature_entries) == 4
    assert len(reads.match_attributes) == 2
    assert len(reads.annotation_attributes) == 1

    text = feature_catalog_module._catalog_reads_text(reads)
    decoded = feature_catalog_module._catalog_reads_from_text(text)

    assert decoded == reads
    assert feature_catalog_module._catalog_reads_text(decoded) == text


def test_the_reads_of_sibling_trees_join_to_the_index_of_one_traversal() -> None:
    """Reading each content alone and joining the reads in document order gives one traversal's index."""

    root = ET.fromstring(_catalog_reads_fixture())
    whole = feature_catalog_module._rendered_svg_catalog_index(
        (feature_catalog_module._catalog_element_reads(root).reads,)
    )
    parts = []
    for child in root:
        tree = ET.Element(root.tag)
        tree.append(child)
        parts.append(feature_catalog_module._catalog_element_reads(tree).reads)

    assert len(parts) == 4
    assert feature_catalog_module._rendered_svg_catalog_index(parts) == whole


def _stored_ownership_item() -> dict:
    """The stored item of ``_sequence_ownership_case`` with the anchor profile a schema 5 or 6 item carries."""

    context, svg = _sequence_ownership_case()
    item = build_feature_catalog_item(svg, context, result_index=0, result_name="r.svg")
    for row in item["biologicalFeatures"]:
        row["anchorProfile"] = {
            "precision": "unavailable",
            "operator": "unknown",
            "partOrder": "ambiguous",
            "strand": "unstranded",
        }
    return item


def test_schema6_rows_carry_none_of_the_sequence_keys_and_keep_translation() -> None:
    item = _stored_ownership_item()

    assert feature_catalog_module.FEATURE_CATALOG_SCHEMA == 6
    assert "sequenceSources" not in item
    for row in item["biologicalFeatures"]:
        assert not STORED_SEQUENCE_KEYS & set(row)
    assert item["biologicalFeatures"][0]["qualifiers"]["translation"] == ["MK"]


def test_schema5_promotes_to_6_restoring_translation_and_dropping_sources() -> None:
    """The export profile (schema 5: sequences, references, translation marks) promotes to the stored item it was
    embedded from: the mark gives back the /translation qualifier, and the sources and sequences leave."""

    stored = _stored_ownership_item()
    embedded = embed_catalog_item(stored, _sequence_ownership_records())
    assert embedded["biologicalFeatures"][0]["translationFromAminoAcidSequence"] is True
    assert embedded["sequenceSources"]
    five = {"schema": INTERACTIVE_EMBED_SCHEMA, "items": [embedded]}
    before = json.dumps(five)

    promoted = promote_legacy_feature_catalog(five)

    assert json.dumps(five) == before
    assert promoted == {"schema": 6, "items": [stored]}
    assert select_feature_catalog_item(promoted, result_index=0, result_name="r.svg") == stored


def test_schema6_validator_rejects_sequence_keys_marks_and_sources() -> None:
    stored = _stored_ownership_item()
    catalog = {"schema": 6, "items": [stored]}
    select_feature_catalog_item(catalog, result_index=0, result_name="r.svg")

    for key, value in (
        ("nucleotide_sequence", "ATGAAATAA"),
        ("amino_acid_sequence", "MK"),
        ("sequence_warnings", []),
        ("sequenceSourceIndex", 0),
        ("translationFromAminoAcidSequence", True),
    ):
        broken = json.loads(json.dumps(catalog))
        broken["items"][0]["biologicalFeatures"][0][key] = value
        with pytest.raises(GbdrawError, match="stores no sequences"):
            select_feature_catalog_item(broken, result_index=0, result_name="r.svg")
    # Nor the item keys of an export: its whole-record sources and what its match spans read.
    for key, value in (("sequenceSources", []), ("matchSpanReads", {})):
        with_export_key = json.loads(json.dumps(catalog))
        with_export_key["items"][0][key] = value
        with pytest.raises(GbdrawError, match="stores no sequences"):
            select_feature_catalog_item(with_export_key, result_index=0, result_name="r.svg")


def test_schema5_invalid_reference_is_still_refused() -> None:
    stored = _stored_ownership_item()
    embedded = embed_catalog_item(stored, _sequence_ownership_records())
    embedded["biologicalFeatures"][0]["end"] = 99

    with pytest.raises(GbdrawError, match="invalid nucleotide sequence source reference"):
        select_feature_catalog_item(
            {"schema": INTERACTIVE_EMBED_SCHEMA, "items": [embedded]}, result_index=0, result_name="r.svg"
        )


def _refusal(catalog: dict, **kwargs: object) -> str:
    with pytest.raises(GbdrawError) as refused:
        select_feature_catalog_item(catalog, result_index=0, result_name="r.svg", **kwargs)
    return str(refused.value)


@pytest.mark.parametrize("expected_schema", [None, 6])
@pytest.mark.parametrize("schema", [[6], {"schema": 6}], ids=["array", "object"])
def test_an_array_or_object_schema_is_refused_as_a_wrong_schema(schema: object, expected_schema: int | None) -> None:
    """A JSON array or object as the catalog schema gets the refusal a wrong string gets, not a TypeError, so a
    Session that holds one is reported as invalid."""

    kwargs = {} if expected_schema is None else {"expected_schema": expected_schema}
    item = _stored_ownership_item()
    wrong_string = _refusal({"schema": "6", "items": [item]}, **kwargs)

    assert _refusal({"schema": schema, "items": [item]}, **kwargs) == wrong_string


@pytest.mark.parametrize("value", [["exact"], {"exact": True}], ids=["array", "object"])
@pytest.mark.parametrize("field", ["precision", "operator", "partOrder", "strand"])
def test_an_array_or_object_anchor_profile_value_is_refused_as_a_wrong_value(field: str, value: object) -> None:
    catalog = {"schema": 6, "items": [_stored_ownership_item()]}
    select_feature_catalog_item(catalog, result_index=0, result_name="r.svg")
    wrong_string = json.loads(json.dumps(catalog))
    wrong_string["items"][0]["biologicalFeatures"][0]["anchorProfile"][field] = "not-a-value"
    broken = json.loads(json.dumps(catalog))
    broken["items"][0]["biologicalFeatures"][0]["anchorProfile"][field] = value

    assert _refusal(broken) == _refusal(wrong_string) == "Feature catalog contains an invalid source anchor profile."


def test_every_anchor_profile_the_promotion_writes_is_one_the_reader_accepts() -> None:
    """Each anchor profile a schema 3 promotion can write (exact single parts of each strand, and unavailable
    profiles of each strand, mixed included) passes the reader's vocabulary check."""

    exact = [{"start": 2, "end": 7, "strand": strand} for strand in (1, -1, None)]
    unavailable = [
        {"location_parts": [{"start": 1, "end": 2, "strand": strand}, {"start": 4, "end": 5, "strand": strand}]}
        for strand in (1, -1, None)
    ] + [{"location_parts": [{"start": 1, "end": 2, "strand": 1}, {"start": 4, "end": 5, "strand": -1}]}]
    promoted = promote_legacy_feature_catalog({"schema": 3, "items": [{"biologicalFeatures": exact + unavailable}]})
    profiles = [feature["anchorProfile"] for feature in promoted["items"][0]["biologicalFeatures"]]

    assert [(profile["precision"], profile["strand"]) for profile in profiles] == [
        ("exact", "+"), ("exact", "-"), ("exact", "unstranded"),
        ("unavailable", "+"), ("unavailable", "-"), ("unavailable", "unstranded"), ("unavailable", "mixed"),
    ]
    for profile in profiles:
        feature_catalog_module._require_anchor_profile(profile)


@pytest.mark.parametrize("mode", ["linear", "circular"])
def test_the_sequence_source_origins_written_are_the_ones_the_readers_compare(mode: str) -> None:
    record = SeqRecord(Seq("ATGAAATAAGGG"), id="record-a", name="record-a")
    comparison = SeqRecord(Seq("ATGAAA"), id="hit-a", name="hit-a")
    sources = feature_catalog_module.match_sequence_sources(
        CatalogSequenceRecords(mode=mode, records=(record,), comparison_records=((comparison,),))
    )
    record_source, comparison_source = sources

    assert record_source["origin"] in feature_catalog_module._RECORD_SEQUENCE_ORIGINS
    assert comparison_source["origin"] not in feature_catalog_module._RECORD_SEQUENCE_ORIGINS
    record_match = (
        {"query_record_index": 0, "subject_record_index": 0}
        if mode == "linear"
        else {"match_kind": "homology", "reference_side": "query", "query_record_id": "record-a", "source_index": 1}
    )
    comparison_match = {"match_kind": "homology", "reference_side": "query", "query_record_id": "-", "source_index": 0}
    select = feature_catalog_module._sequence_sources_for_matches
    assert select([record_match], sources) == [record_source]
    assert select([comparison_match], sources) == [comparison_source]


@pytest.mark.parametrize(
    "orthogroups",
    [
        [{"members": []}],
        [{"id": " ", "members": []}],
        [{"id": "og-a", "orthogroupId": "og-b", "members": []}],
        [{"id": "og-a", "members": []}, {"orthogroup_id": "og-a", "members": []}],
    ],
    ids=["missing", "blank", "conflicting", "repeated"],
)
def test_the_catalog_builder_and_reader_refuse_the_same_orthogroup_ids(orthogroups: list[dict]) -> None:
    context, svg = _sequence_ownership_case()
    with pytest.raises(GbdrawError) as built:
        build_feature_catalog_item(
            svg, replace(context, orthogroups=tuple(orthogroups)), result_index=0, result_name="r.svg"
        )
    item = {**_stored_ownership_item(), "orthogroups": orthogroups}

    assert _refusal({"schema": 6, "items": [item]}) == str(built.value) == (
        "Feature catalog orthogroups require one consistent, unique ID."
    )
