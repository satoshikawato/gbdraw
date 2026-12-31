from __future__ import annotations

import json
import os
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from types import SimpleNamespace

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
from svgwrite import Drawing

from gbdraw.api import render as api_render
from gbdraw.api import (
    InteractiveSvgContext as PublicInteractiveSvgContext,
    build_interactive_svg_context,
    enrich_svg as public_enrich_svg,
)
from gbdraw import circular as circular_cli
from gbdraw import linear as linear_cli
from gbdraw.cli_utils import common as cli_common
from gbdraw.exceptions import ExportError, GbdrawError, ValidationError
from gbdraw.render import export as export_module
from gbdraw.render import output_paths as output_paths_module
from gbdraw.render.formats import (
    INTERACTIVE_SVG_FORMAT,
    SVG_FORMAT,
    classify_formats,
    parse_format_string,
    resolve_format_output_path,
)
from gbdraw.render.interactive_svg import (
    CatalogSequenceRecords,
    InteractiveSvgContext,
    _feature_coordinates,
    _feature_payloads,
    _normalize_location_parts,
    _normalize_orthogroup_member,
    enrich_svg,
)
from gbdraw.features.ids import compute_feature_hash, compute_feature_hash_from_parts
from gbdraw.web_support.feature_catalog import INTERACTIVE_EMBED_SCHEMA
from gbdraw.web_support.feature_metadata import extract_features_from_records_payload
from gbdraw.web_support.orthogroup_metadata import enrich_features_with_orthogroups
from tests.utils.png_chunks import png_phys, tiny_png


def _drawing(path: Path) -> Drawing:
    drawing = Drawing(filename=str(path), size=("120px", "80px"))
    drawing.add(drawing.path(d="M 10 10 L 20 20", id="fabc12345", fill="#54bcf8"))
    return drawing


def _metadata_payload(svg_source: str) -> dict[str, object]:
    root = ET.fromstring(svg_source)
    metadata = next(
        element
        for element in root.iter()
        if element.tag.rsplit("}", 1)[-1] == "metadata"
        and element.get("id") == "gbdraw-interactive-feature-metadata"
    )
    return json.loads(metadata.text or "{}")


def _cds_record(record_id: str, sequence: str, *spans: tuple[int, int], **qualifiers: list[str]) -> SeqRecord:
    """A drawn record whose source features are CDSs on the plus strand, in ``spans`` order."""

    return SeqRecord(
        Seq(sequence),
        id=record_id,
        features=[
            SeqFeature(SimpleLocation(start, end, strand=1), type="CDS", qualifiers=dict(qualifiers))
            for start, end in spans
        ],
    )


def _sequence_records(*records: SeqRecord, unit_keys: tuple[str, ...]) -> CatalogSequenceRecords:
    """The records an exported Interactive SVG reads its sequences from (D5): the catalog stores none."""

    return CatalogSequenceRecords(mode="linear", records=records, unit_keys=unit_keys)


def _catalog_item(svg_source: str) -> dict[str, object]:
    payload = _metadata_payload(svg_source)
    assert payload["schema"] == INTERACTIVE_EMBED_SCHEMA
    items = payload["items"]
    assert isinstance(items, list) and len(items) == 1
    return items[0]


def _metadata_text(svg_source: str) -> str:
    root = ET.fromstring(svg_source)
    metadata = next(
        element
        for element in root.iter()
        if element.tag.rsplit("}", 1)[-1] == "metadata"
        and element.get("id") == "gbdraw-interactive-feature-metadata"
    )
    return metadata.text or "{}"


def _script_payload(svg_source: str) -> str:
    root = ET.fromstring(svg_source)
    script = next(
        element
        for element in root.iter()
        if element.tag.rsplit("}", 1)[-1] == "script"
        and element.get("id") == "gbdraw-interactive-feature-script"
    )
    return script.text or ""


def test_enrich_svg_promotes_selected_schema_three_catalog_item_exactly() -> None:
    item = {
        "resultIndex": 1,
        "resultName": "selected.svg",
        "recordKeys": ["record-key"],
        "features": [
            {
                "svgId": "rendered-feature",
                "recordKey": "record-key",
                "biologicalFeatureId": "biological-feature",
                "fillColor": "#123456",
            }
        ],
        "biologicalFeatures": [
            {
                "recordKey": "record-key",
                "biologicalFeatureId": "biological-feature",
                "stableFeatureId": "stable-feature",
                "type": "CDS",
                "qualifiers": {"product": ["example"]},
                "nucleotide_sequence": "ATG",
            }
        ],
        "orthogroups": [],
        "annotations": [],
        "comparisonMatches": [],
    }
    catalog = {
        "schema": 3,
        "items": [
            {
                "resultIndex": 0,
                "resultName": "other.svg",
                "recordKeys": [],
                "features": [],
                "biologicalFeatures": [],
                "orthogroups": [],
                "annotations": [],
                "comparisonMatches": [],
            },
            item,
        ],
    }
    svg = """\
<svg xmlns="http://www.w3.org/2000/svg">
  <path id="rendered-feature"
        data-gbdraw-feature-id="rendered-feature"
        fill="#123456" />
</svg>
"""

    enriched = enrich_svg(
        svg,
        result_index=1,
        result_name="selected.svg",
        feature_catalog=catalog,
    )

    assert _metadata_payload(enriched) == {"schema": INTERACTIVE_EMBED_SCHEMA, "items": [item]}
    root = ET.fromstring(enriched)
    metadata = next(
        element
        for element in root.iter()
        if element.get("id") == "gbdraw-interactive-feature-metadata"
    )
    assert metadata.get("data-result-index") == "1"
    assert metadata.get("data-result-name") == "selected.svg"
    assert metadata.get("data-schema") == str(INTERACTIVE_EMBED_SCHEMA)
    feature = next(
        element
        for element in root.iter()
        if element.get("id") == "rendered-feature"
    )
    assert feature.get("data-gbdraw-stable-feature-id") == "stable-feature"


def test_enrich_svg_rejects_external_catalog_feature_with_conflicting_dom_identity() -> None:
    item = {
        "resultIndex": 0,
        "resultName": "conflict.svg",
        "recordKeys": ["record-a", "record-b"],
        "features": [
            {
                "svgId": "rendered-feature",
                "recordKey": "record-a",
                "biologicalFeatureId": "biological-feature",
            }
        ],
        "biologicalFeatures": [
            {
                "recordKey": "record-a",
                "biologicalFeatureId": "biological-feature",
                "stableFeatureId": "stable-a",
            }
        ],
        "orthogroups": [],
        "annotations": [],
        "comparisonMatches": [],
    }
    svg = """<svg xmlns="http://www.w3.org/2000/svg">
      <path id="rendered-feature" data-gbdraw-feature-id="rendered-feature"
        data-gbdraw-stable-feature-id="stable-b"
        data-gbdraw-record-index="1" />
    </svg>"""

    with pytest.raises(GbdrawError, match="does not agree with rendered SVG ID"):
        enrich_svg(
            svg,
            result_index=0,
            result_name="conflict.svg",
            feature_catalog={"schema": 3, "items": [item]},
        )

    basename_item = json.loads(json.dumps(item))
    basename_item["features"][0]["svgId"] = "stable-b"
    basename_svg = """<svg xmlns="http://www.w3.org/2000/svg">
      <path id="stable-b" data-gbdraw-feature-id="stable-b"
        data-gbdraw-stable-feature-id="stable-b"
        data-gbdraw-record-index="0" />
    </svg>"""
    with pytest.raises(GbdrawError, match="does not agree with rendered SVG ID"):
        enrich_svg(
            basename_svg,
            result_index=0,
            result_name="conflict.svg",
            feature_catalog={"schema": 3, "items": [basename_item]},
        )


def test_enrich_svg_rejects_conflicting_duplicate_dom_feature_identity_with_catalog() -> None:
    item = {
        "resultIndex": 0,
        "resultName": "duplicate.svg",
        "recordKeys": ["record-a", "record-b"],
        "features": [
            {
                "svgId": "rendered-feature",
                "recordKey": "record-a",
                "biologicalFeatureId": "biological-feature",
            }
        ],
        "biologicalFeatures": [
            {
                "recordKey": "record-a",
                "biologicalFeatureId": "biological-feature",
                "stableFeatureId": "stable-a",
            }
        ],
        "orthogroups": [],
        "annotations": [],
        "comparisonMatches": [],
    }
    svg = """<svg xmlns="http://www.w3.org/2000/svg">
      <path id="rendered-feature__part1" data-gbdraw-feature-id="rendered-feature"
        data-gbdraw-stable-feature-id="stable-a" data-gbdraw-record-index="0" />
      <path id="rendered-feature__part2" data-gbdraw-feature-id="rendered-feature"
        data-gbdraw-stable-feature-id="stable-b" data-gbdraw-record-index="1" />
    </svg>"""

    with pytest.raises(GbdrawError, match="conflicting DOM identity"):
        enrich_svg(
            svg,
            result_index=0,
            result_name="duplicate.svg",
            feature_catalog={"schema": 3, "items": [item]},
        )


def test_enrich_svg_binds_external_catalog_matches_by_unique_id() -> None:
    item = {
        "resultIndex": 0,
        "resultName": "matches.svg",
        "recordKeys": [],
        "features": [],
        "biologicalFeatures": [],
        "orthogroups": [],
        "annotations": [],
        "comparisonMatches": [
            {"id": "M2", "match_kind": "pairwise"},
            {"id": "M1", "match_kind": "pairwise"},
        ],
    }
    svg = """<svg xmlns="http://www.w3.org/2000/svg">
      <path id="path-1" data-gbdraw-match-id="M1" data-match-kind="pairwise" />
      <path id="path-2" data-gbdraw-match-id="M2" data-match-kind="pairwise" />
    </svg>"""

    enriched = enrich_svg(
        svg,
        result_index=0,
        result_name="matches.svg",
        feature_catalog={"schema": 3, "items": [item]},
    )
    root = ET.fromstring(enriched)
    by_element_id = {
        element.get("id"): element
        for element in root.iter()
        if element.get("id") in {"path-1", "path-2"}
    }

    assert by_element_id["path-1"].get("data-gbdraw-match-id") == "M1"
    assert by_element_id["path-2"].get("data-gbdraw-match-id") == "M2"
    assert "data-gbdraw-pairwise-match-id" not in enriched


def test_enrich_svg_renames_the_match_id_of_a_legacy_svg_once() -> None:
    """gbdraw 0.12.0-0.13.0 (Sessions 29, 30) named a match only by the
    legacy attribute; an element that has the current one keeps it."""

    svg = """<svg xmlns="http://www.w3.org/2000/svg">
      <path id="legacy" data-gbdraw-pairwise-match-id="comparison1_match1"
        data-match-kind="pairwise" />
      <path id="both" data-gbdraw-match-id="comparison1_match2"
        data-gbdraw-pairwise-match-id="stale" data-match-kind="pairwise" />
    </svg>"""

    enriched = enrich_svg(svg)
    root = ET.fromstring(enriched)
    by_id = {element.get("id"): element for element in root.iter() if element.get("id") in {"legacy", "both"}}

    assert by_id["legacy"].get("data-gbdraw-match-id") == "comparison1_match1"
    assert by_id["both"].get("data-gbdraw-match-id") == "comparison1_match2"
    assert "data-gbdraw-pairwise-match-id" not in enriched.split("<script", 1)[0]
    assert [match["id"] for match in _catalog_item(enriched)["comparisonMatches"]] == [
        "comparison1_match1",
        "comparison1_match2",
    ]


def test_only_the_rename_table_names_the_legacy_match_attribute() -> None:
    """Every reader reads `data-gbdraw-match-id`; the legacy name lives only in
    the Python table and its generated Web copy."""

    legacy = "data-gbdraw-pairwise-match-id"
    package = Path(__file__).resolve().parents[1] / "gbdraw"
    sources = [
        *package.rglob("*.py"),
        *(package / "web" / "js").rglob("*.js"),
        package / "web" / "index.html",
    ]
    holders = sorted(
        str(path.relative_to(package)) for path in sources if legacy in path.read_text(encoding="utf-8")
    )
    assert holders == ["render/interactive_svg.py", "web/js/contracts/schema.generated.js"]
    from gbdraw.render.interactive_svg import LEGACY_SVG_ATTRIBUTE_RENAMES

    assert dict(LEGACY_SVG_ATTRIBUTE_RENAMES) == {legacy: "data-gbdraw-match-id"}


@pytest.mark.parametrize(
    ("svg", "message"),
    [
        (
            """<svg xmlns="http://www.w3.org/2000/svg">
              <path data-gbdraw-match-id="M1" data-match-kind="pairwise" />
              <path data-gbdraw-pairwise-match-id="M1" data-match-kind="pairwise" />
            </svg>""",
            "duplicate match IDs",
        ),
    ],
)
def test_enrich_svg_internal_catalog_rejects_invalid_match_ids(
    svg: str,
    message: str,
) -> None:
    with pytest.raises(GbdrawError, match=message):
        enrich_svg(svg)


def test_interactive_types_and_builder_are_public() -> None:
    feature = SeqFeature(
        SimpleLocation(0, 9, strand=1),
        type="CDS",
        qualifiers={"gene": ["geneA"], "translation": ["M"]},
    )
    record = SeqRecord(Seq("ATG" * 4), id="rec1", features=[feature])

    context = build_interactive_svg_context(
        [record],
        selected_features_set=["CDS"],
    )

    assert PublicInteractiveSvgContext is InteractiveSvgContext
    assert public_enrich_svg is enrich_svg
    assert context.features[0]["record_id"] == "rec1"
    assert context.features[0]["type"] == "CDS"


def test_linear_interactive_context_keeps_stable_feature_ids_until_svg_enrichment() -> (
    None
):
    records = []
    for record_index in range(2):
        feature = SeqFeature(
            SimpleLocation(0, 9, strand=1),
            type="CDS",
            qualifiers={"gene": [f"gene{record_index}"], "translation": ["M"]},
        )
        records.append(
            SeqRecord(
                Seq("ATG" * 4),
                id=f"rec{record_index}",
                features=[feature],
            )
        )

    context = build_interactive_svg_context(
        records,
        selected_features_set=["CDS"],
        linear_rendered_feature_ids=True,
    )

    assert len(context.features) == 2
    assert all(
        feature["svg_id"] == feature["stable_feature_id"]
        for feature in context.features
    )
    assert [
        feature["stable_feature_id"] for feature in context.biological_features
    ] == [feature["stable_feature_id"] for feature in context.features]


def test_orthogroup_enrichment_requires_record_index_for_ambiguous_stable_ids() -> None:
    groups = [
        {
            "id": f"og_{record_index}",
            "member_count": 1,
            "record_coverage_count": 1,
            "members": [
                {
                    "featureSvgId": "fshared",
                    "stableFeatureSvgId": "fshared",
                    "recordIndex": record_index,
                    "featureIndex": 0,
                    "proteinId": f"protein_{record_index}",
                }
            ],
        }
        for record_index in range(2)
    ]

    enriched = enrich_features_with_orthogroups(
        [
            {"svg_id": "fshared", "stable_feature_id": "fshared", "record_idx": 1},
            {"svg_id": "fshared", "stable_feature_id": "fshared", "record_index": 0},
            {"svg_id": "fshared", "stable_feature_id": "fshared"},
        ],
        groups,
    )

    assert enriched[0]["orthogroup_id"] == "og_1"
    assert enriched[1]["orthogroup_id"] == "og_0"
    assert "orthogroup_id" not in enriched[2]


def test_orthogroup_enrichment_requires_matching_record_scoped_identity() -> None:
    groups = [
        {
            "id": "og_record_zero",
            "members": [
                {
                    "recordIndex": 0,
                    "featureSvgId": "stable-feature",
                    "stableFeatureSvgId": "stable-feature",
                    "renderedFeatureSvgId": "rendered-feature_record_1",
                    "proteinId": "PUBLIC_001",
                }
            ],
        }
    ]
    candidates = [
        {
            "record_idx": 0,
            "svg_id": "rendered-feature_record_1",
            "stable_feature_id": "stable-feature",
        },
        {"record_idx": 1, "stable_feature_id": "stable-feature"},
        {"stable_feature_id": "stable-feature"},
        {
            "record_idx": 0,
            "recordIndex": 1,
            "stable_feature_id": "stable-feature",
        },
        {"record_idx": 0, "protein_id": "PUBLIC_001"},
    ]

    enriched = enrich_features_with_orthogroups(candidates, groups)

    assert enriched[0]["orthogroup_id"] == "og_record_zero"
    for candidate, unresolved in zip(candidates[1:], enriched[1:], strict=True):
        assert unresolved == candidate


def test_orthogroup_enrichment_requires_complete_unique_alias_agreement() -> None:
    group = {
        "id": "og_strict",
        "members": [
            {
                "recordIndex": 0,
                "featureIndex": 7,
                "stableFeatureSvgId": "stable-feature",
                "renderedFeatureSvgId": "rendered-feature",
            }
        ],
    }
    valid = {
        "record_idx": 0,
        "feature_index": 7,
        "stable_feature_id": "stable-feature",
        "rendered_feature_svg_id": "rendered-feature",
    }
    invalid = [
        {
            **valid,
            "rendered_feature_svg_id": "unknown-rendered",
        },
        {**valid, "recordIndex": -1},
        {**valid, "record_idx": "0.9"},
        {**valid, "stableFeatureId": "wrong-stable"},
        {**valid, "featureIndex": 8},
        {
            **valid,
            "stable_feature_id": "not-a-member",
            "rendered_feature_svg_id": "not-rendered",
            "orthogroup_id": "stale",
            "orthogroup_member": {"recordIndex": 99},
        },
    ]

    enriched = enrich_features_with_orthogroups([valid, *invalid], [group])

    assert enriched[0]["orthogroup_id"] == "og_strict"
    for source, unresolved in zip(invalid, enriched[1:], strict=True):
        expected = dict(source)
        expected.pop("orthogroup_id", None)
        expected.pop("orthogroup_member", None)
        assert unresolved == expected


def test_orthogroup_enrichment_rejects_duplicate_member_identity() -> None:
    member = {
        "recordIndex": 0,
        "stableFeatureSvgId": "duplicate-stable",
    }
    feature = {"record_idx": 0, "stable_feature_id": "duplicate-stable"}
    enriched = enrich_features_with_orthogroups(
        [feature],
        [
            {"id": "og_a", "members": [member]},
            {"id": "og_b", "members": [dict(member)]},
        ],
    )

    assert enriched == [feature]


def test_orthogroup_enrichment_keeps_source_and_rendered_ids_in_separate_namespaces() -> None:
    groups = [
        {
            "id": "og_role_a",
            "members": [
                {
                    "recordIndex": 0,
                    "stableFeatureSvgId": "stable-a",
                    "featureSvgId": "stable-a",
                    "renderedFeatureSvgId": "collision",
                }
            ],
        },
        {
            "id": "og_role_b",
            "members": [
                {
                    "recordIndex": 0,
                    "stableFeatureSvgId": "collision",
                    "featureSvgId": "collision",
                    "renderedFeatureSvgId": "rendered-b",
                }
            ],
        },
    ]

    enriched = enrich_features_with_orthogroups(
        [
            {"record_idx": 0, "stable_feature_id": "collision"},
            {
                "record_idx": 0,
                "stable_feature_id": "stable-a",
                "svg_id": "collision",
            },
        ],
        groups,
    )

    assert enriched[0]["orthogroup_id"] == "og_role_b"
    assert enriched[1]["orthogroup_id"] == "og_role_a"


def test_orthogroup_enrichment_rejects_conflicting_member_source_id_aliases() -> None:
    feature = {"record_idx": 0, "stable_feature_id": "stable-a"}
    enriched = enrich_features_with_orthogroups(
        [feature],
        [
            {
                "id": "og_conflicting_member_aliases",
                "members": [
                    {
                        "recordIndex": 0,
                        "stableFeatureSvgId": "stable-a",
                        "featureSvgId": "collision",
                    }
                ],
            }
        ],
    )

    assert enriched == [feature]


def test_feature_payloads_do_not_rebind_duplicate_explicit_rendered_handle() -> None:
    root = ET.fromstring(
        """<svg xmlns="http://www.w3.org/2000/svg">
          <path id="A" data-gbdraw-feature-id="A"
            data-gbdraw-stable-feature-id="X" data-gbdraw-record-index="0" />
          <path id="Y" data-gbdraw-feature-id="Y"
            data-gbdraw-stable-feature-id="Y" data-gbdraw-record-index="0" />
        </svg>"""
    )
    context = InteractiveSvgContext(
        features=[
            {
                "record_idx": 0,
                "stable_feature_id": "X",
                "rendered_feature_svg_id": "A",
            },
            {
                "record_idx": 0,
                "stable_feature_id": "X",
                "rendered_feature_svg_id": "A",
            },
        ]
    )

    with pytest.raises(
        GbdrawError,
        match="Multiple feature metadata entries resolve to rendered SVG ID 'A'",
    ):
        _feature_payloads(root, context)


def test_feature_payloads_keep_rendered_and_stable_dom_ids_in_separate_namespaces() -> None:
    root = ET.fromstring(
        """<svg xmlns="http://www.w3.org/2000/svg">
          <path id="collision" data-gbdraw-feature-id="collision"
            data-gbdraw-stable-feature-id="stable-a" data-gbdraw-record-index="0" />
          <path id="rendered-b" data-gbdraw-feature-id="rendered-b"
            data-gbdraw-stable-feature-id="collision" data-gbdraw-record-index="0" />
        </svg>"""
    )
    payloads = _feature_payloads(
        root,
        InteractiveSvgContext(
            features=[
                {
                    "record_idx": 0,
                    "stable_feature_id": "stable-a",
                    "rendered_feature_svg_id": "collision",
                    "product": "feature A",
                },
                {
                    "record_idx": 0,
                    "stable_feature_id": "collision",
                    "rendered_feature_svg_id": "rendered-b",
                    "product": "feature B",
                },
            ]
        ),
    )

    assert {
        payload["svg_id"]: payload.get("label")
        for payload in payloads
    } == {"collision": "feature A", "rendered-b": "feature B"}


def test_feature_payloads_reject_rendered_handle_with_conflicting_dom_identity() -> None:
    root = ET.fromstring(
        """<svg xmlns="http://www.w3.org/2000/svg">
          <path id="rendered" data-gbdraw-feature-id="rendered"
            data-gbdraw-stable-feature-id="stable-A" data-gbdraw-record-index="0" />
        </svg>"""
    )

    with pytest.raises(GbdrawError, match="does not agree with rendered SVG ID"):
        _feature_payloads(
            root,
            InteractiveSvgContext(
                features=[
                    {
                        "record_idx": 0,
                        "feature_index": 1,
                        "stable_feature_id": "stable-B",
                        "rendered_feature_svg_id": "rendered",
                    }
                ]
            ),
        )


def test_feature_payloads_do_not_treat_recordless_stable_id_as_rendered_handle() -> None:
    root = ET.fromstring(
        """<svg xmlns="http://www.w3.org/2000/svg">
          <path id="actual-rendered" data-gbdraw-feature-id="actual-rendered"
            data-gbdraw-stable-feature-id="requested-rendered" />
        </svg>"""
    )
    payloads = _feature_payloads(
        root,
        InteractiveSvgContext(
            features=[
                {
                    "stable_feature_id": "requested-rendered",
                    "rendered_feature_svg_id": "requested-rendered",
                    "product": "must not bind",
                }
            ]
        ),
    )

    assert len(payloads) == 1
    assert payloads[0]["svg_id"] == "actual-rendered"
    assert payloads[0].get("product", "") == ""


def test_feature_payloads_reject_conflicting_duplicate_dom_identity() -> None:
    root = ET.fromstring(
        """<svg xmlns="http://www.w3.org/2000/svg">
          <path id="R__part1" data-gbdraw-feature-id="R"
            data-gbdraw-feature-part="block"
            data-gbdraw-stable-feature-id="stable-A" data-gbdraw-record-index="0" />
          <path id="R__part2" data-gbdraw-feature-id="R"
            data-gbdraw-feature-part="block"
            data-gbdraw-stable-feature-id="stable-B" data-gbdraw-record-index="1" />
        </svg>"""
    )

    with pytest.raises(GbdrawError, match="conflicting DOM identity"):
        _feature_payloads(root, InteractiveSvgContext())


def test_parse_formats_accepts_interactive_svg_alias_and_dedupes() -> None:
    assert export_module.parse_formats("svg,interactive-svg,interactive_svg") == [
        SVG_FORMAT,
        INTERACTIVE_SVG_FORMAT,
    ]
    assert parse_format_string("interactive_svg") == [INTERACTIVE_SVG_FORMAT]


def test_format_classification_and_filename_resolution() -> None:
    classification = classify_formats(["interactive-svg", "png", "svg"])

    assert classification.interactive is True
    assert classification.cairosvg == ("png",)
    assert resolve_format_output_path("out", "interactive_svg") == "out.interactive.svg"


def test_handle_output_formats_refuses_formats_cairosvg_cannot_make(monkeypatch) -> None:
    def missing_cairosvg():
        raise ImportError("CairoSVG is not installed.")

    monkeypatch.setattr(export_module, "get_cairosvg", missing_cairosvg)

    with pytest.raises(ValidationError, match=r"^Cannot generate PNG, PDF: CairoSVG is not installed\.$"):
        cli_common.handle_output_formats(["interactive-svg", "png", "pdf"])


def test_handle_output_formats_leaves_browser_conversion_to_webassembly(monkeypatch) -> None:
    def unexpected_lookup():
        raise AssertionError("WebAssembly output should not look for CairoSVG.")

    monkeypatch.setattr(export_module, "get_cairosvg", unexpected_lookup)
    monkeypatch.setitem(sys.modules, "pyodide", SimpleNamespace())

    assert cli_common.handle_output_formats(["interactive-svg", "png", "pdf"]) == [
        "interactive_svg"
    ]


def test_enrich_svg_marks_features_matches_and_embeds_assets() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px" viewBox="0 0 100 80">
      <defs />
      <path id="fabc12345" data-gbdraw-feature-id="fabc12345" fill="#54bcf8" d="M 1 1 L 2 2" />
      <path data-gbdraw-match-id="m1" data-match-kind="pairwise" data-identity="98.7" d="M 1 3 L 2 4" />
    </svg>"""

    enriched = enrich_svg(
        svg,
        InteractiveSvgContext(
            features=[
                {
                    "svg_id": "fabc12345",
                    "label": "geneA",
                    "type": "CDS",
                    "record_id": "rec1",
                    "record_idx": 0,
                }
            ]
        ),
    )

    assert 'data-gbdraw-interactive-svg="true"' in enriched
    assert "gbdraw-interactive-feature-style" in enriched
    assert "gbdraw-interactive-feature-script" in enriched
    assert "gbdraw-interactive-feature-glow" in enriched
    assert 'data-gbdraw-interactive-feature="true"' in enriched
    assert 'data-gbdraw-interactive-match="true"' in enriched
    item = _catalog_item(enriched)
    assert item["features"][0]["svgId"] == "fabc12345"
    assert item["comparisonMatches"][0]["id"] == "m1"


def test_enrich_svg_embeds_valid_regexp_escape_runtime() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px">
      <path id="fabc12345" data-gbdraw-feature-id="fabc12345" fill="#54bcf8" d="M 1 1 L 2 2" />
    </svg>"""

    script = _script_payload(enrich_svg(svg))

    assert "replace(/[.*+?^${}()|[\\]\\\\]/g, '\\\\$&');" in script
    assert "replace(/[.*+?^${}()|[\\]\\]/g, '\\\\$&');" not in script


def test_enrich_svg_embeds_match_sequence_sources_once() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px">
      <path data-gbdraw-match-id="comparison1_match1" data-match-kind="pairwise"
        data-query-record-index="0" data-subject-record-index="1"
        data-query-record-id="query" data-subject-record-id="subject"
        data-qstart="2" data-qend="4" data-sstart="5" data-send="3"
        fill="#ff7272" d="M 1 1 L 2 2" />
    </svg>"""
    keys = ("query-key", "subject-key", "unused-key")
    records = _sequence_records(
        _cds_record("query", "AACCGG"),
        _cds_record("subject", "TTGGCC"),
        _cds_record("unused", "NNNN"),
        unit_keys=keys,
    )

    enriched = enrich_svg(svg, InteractiveSvgContext(record_keys=keys, sequence_records=records))
    payload = _catalog_item(enriched)

    assert payload["comparisonMatches"][0]["id"] == "comparison1_match1"
    assert [source["key"] for source in payload["sequenceSources"]] == [
        "linear:record:0",
        "linear:record:1",
    ]
    assert enriched.count('"sequence":"AACCGG"') == 1
    script = _script_payload(enriched)
    assert "buildEmbeddedMatchBundle" in script
    assert "coords=" in script


def test_enrich_svg_generates_fallback_feature_payload() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px">
      <path id="fabc12345__line1" data-gbdraw-feature-id="fabc12345"
        data-gbdraw-feature-part="connector" fill="none" d="M 1 1 A 2 2 0 0 1 2 2" />
      <path id="fabc12345__part1" data-gbdraw-feature-id="fabc12345" fill="#54bcf8" d="M 1 1 L 2 2" />
    </svg>"""

    payload = _catalog_item(enrich_svg(svg))

    assert payload["features"][0]["svgId"] == "fabc12345"
    assert payload["features"][0]["fillColor"] == "#54bcf8"


def test_enrich_svg_v4_embeds_sequences_without_precomputed_fastas() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px">
      <path id="fseq" data-gbdraw-feature-id="fseq" fill="#54bcf8" d="M 1 1 L 2 2" />
    </svg>"""

    enriched = enrich_svg(
        svg,
        InteractiveSvgContext(
            features=[
                {
                    "svg_id": "fseq",
                    "record_id": "rec1",
                    "record_idx": 0,
                    "type": "CDS",
                    "start": 0,
                    "end": 9,
                    "strand": "+",
                    "feature_index": 0,
                    "product": "protein A",
                    "qualifiers": {"protein_id": ["WP_000001.1"]},
                }
            ],
            record_keys=("rec1-key",),
            sequence_records=_sequence_records(
                _cds_record("rec1", "ATGAAATAA", (0, 9), protein_id=["WP_000001.1"]),
                unit_keys=("rec1-key",),
            ),
        ),
    )

    payload = _metadata_payload(enriched)
    feature = payload["items"][0]["biologicalFeatures"][0]

    assert payload["schema"] == INTERACTIVE_EMBED_SCHEMA
    assert feature["nucleotide_sequence"] == "ATGAAATAA"
    assert feature["amino_acid_sequence"] == "MK"
    assert "nucleotide_fasta" not in feature
    assert "amino_acid_fasta" not in feature


def test_enrich_svg_v4_deduplicates_translation_sequence() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px">
      <path id="fseq" data-gbdraw-feature-id="fseq" fill="#54bcf8" d="M 1 1 L 2 2" />
    </svg>"""
    payload = _metadata_payload(
        enrich_svg(
            svg,
            InteractiveSvgContext(
                features=[
                    {
                        "svg_id": "fseq",
                        "record_idx": 0,
                        "feature_index": 0,
                        "type": "CDS",
                        "qualifiers": {"translation": ["MPEPTIDE"]},
                    }
                ],
                record_keys=("rec1-key",),
                sequence_records=_sequence_records(
                    _cds_record("rec1", "ATGCCCGAACCCACCATCGACGAATAA", (0, 27), translation=["MPEPTIDE"]),
                    unit_keys=("rec1-key",),
                ),
            ),
        )
    )

    feature = payload["items"][0]["biologicalFeatures"][0]
    assert "qualifiers" not in feature or "translation" not in feature["qualifiers"]
    assert feature["amino_acid_sequence"] == "MPEPTIDE"


def test_enrich_svg_v4_metadata_is_at_least_35_percent_smaller_than_v1_fixture() -> None:
    features = [
        {
            "svg_id": f"feature-{index}",
            "record_id": "synthetic-reference",
            "record_idx": 0,
            "type": "CDS",
            "start": index * 30,
            "end": index * 30 + 24,
            "strand": "+",
            "product": f"synthetic feature {index}",
            "nucleotide_fasta": f">feature-{index}\n" + "ATG" * 100,
            "amino_acid_fasta": f">feature-{index}\n" + "MPEPTIDE" * 25,
        }
        for index in range(12)
    ]
    paths = "".join(
        f'<path id="feature-{index}" data-gbdraw-feature-id="feature-{index}" '
        f'fill="#54bcf8" d="M {index} 1 L {index + 1} 2" />'
        for index in range(12)
    )
    legacy_payload = json.dumps({"schema": 1, "features": features, "orthogroups": []})
    source = (
        '<svg xmlns="http://www.w3.org/2000/svg" width="120px" height="80px">'
        f'{paths}<metadata id="gbdraw-interactive-feature-metadata">'
        f"{legacy_payload}</metadata></svg>"
    )
    v1_text = _metadata_text(source)
    v1_payload = json.loads(v1_text)
    enriched = enrich_svg(
        source,
        InteractiveSvgContext(
            features=v1_payload.get("features", []),
            orthogroups=v1_payload.get("orthogroups", []),
            popup_mode="rich",
        ),
    )
    v4_text = _metadata_text(enriched)

    assert _metadata_payload(enriched)["schema"] == INTERACTIVE_EMBED_SCHEMA
    assert len(v4_text.encode("utf-8")) <= len(v1_text.encode("utf-8")) * 0.65


def test_enrich_svg_matches_record_suffixed_session_feature_ids() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px">
      <path id="fseq" data-gbdraw-feature-id="fseq" fill="#54bcf8" d="M 1 1 L 2 2" />
    </svg>"""

    enriched = enrich_svg(
        svg,
        InteractiveSvgContext(
            features=[
                {
                    "svg_id": "fseq_record_1",
                    "stable_feature_id": "fseq",
                    "rendered_feature_svg_id": "fseq",
                    "record_id": "rec1",
                    "record_idx": 0,
                    "type": "CDS",
                    "start": 0,
                    "end": 9,
                    "strand": "+",
                    "feature_index": 0,
                    "product": "protein A",
                }
            ],
            record_keys=("rec1-key",),
            sequence_records=_sequence_records(_cds_record("rec1", "ATGAAATAA", (0, 9)), unit_keys=("rec1-key",)),
        ),
    )

    feature = _catalog_item(enriched)["features"][0]

    assert feature["svgId"] == "fseq"
    biological = _catalog_item(enriched)["biologicalFeatures"][0]
    assert biological["nucleotide_sequence"] == "ATGAAATAA"
    assert 'data-gbdraw-interactive-feature="true"' in enriched


def test_enrich_svg_rejects_malformed_svg() -> None:
    with pytest.raises(GbdrawError, match="Malformed SVG source"):
        enrich_svg("<svg><path></svg")


def test_records_metadata_uses_shared_feature_id_helper() -> None:
    feature = SeqFeature(
        SimpleLocation(0, 9, strand=1),
        type="CDS",
        qualifiers={"gene": ["geneA"], "translation": ["MK"]},
    )
    record = SeqRecord(Seq("ATGAAATAG"), id="rec1", features=[feature])

    payload = extract_features_from_records_payload([record], selected_features=["CDS"])

    assert payload["features"][0]["svg_id"] == compute_feature_hash(
        feature,
        record_id=record.id,
    )


def test_linear_cli_interactive_context_includes_orthogroup_payload() -> None:
    feature = SeqFeature(
        SimpleLocation(0, 9, strand=1),
        type="CDS",
        qualifiers={"gene": ["geneA"], "translation": ["MK"]},
    )
    record = SeqRecord(Seq("ATGAAATAG"), id="rec1", features=[feature])
    svg_id = compute_feature_hash(feature, record_id=record.id)
    member = SimpleNamespace(
        orthogroup_id="og_1",
        protein_id="gbd_r0001_cds000001",
        source_protein_id="WP_000001.1",
        record_index=0,
        record_id="rec1",
        feature_index=0,
        label="geneA",
        feature_svg_id=svg_id,
        start=0,
        end=9,
        strand=1,
        representative=True,
        role="anchor",
        confidence="high",
        assignment_reason="rbh",
        supporting_edges=(),
        best_core_support=0.0,
        second_best_core_support=0.0,
        gene="geneA",
        product="protein A",
        note=None,
        locus_tag=None,
        gene_id=None,
        old_locus_tag=None,
    )
    orthogroups = SimpleNamespace(
        orthogroups={"og_1": [member]},
        names_by_orthogroup_id={"og_1": "geneA"},
        descriptions_by_orthogroup_id={"og_1": "protein A"},
        name_candidates_by_orthogroup_id={},
        confidence_by_orthogroup_id={"og_1": "high"},
        rbh_orthogroups={"og_1": ("gbd_r0001_cds000001",)},
        ortholog_edges_by_orthogroup_id={},
        ortholog_paths_by_orthogroup_id={},
        related_edges_by_orthogroup_id={},
        scope_by_orthogroup_id={"og_1": "cross_record"},
        source_record_index_by_orthogroup_id={},
    )

    context = build_interactive_svg_context(
        [record],
        selected_features_set={"CDS"},
        orthogroups=orthogroups,
        linear_rendered_feature_ids=True,
        mode="linear",
    )

    assert context.orthogroups[0]["id"] == "og_1"
    assert context.orthogroups[0]["members"][0]["start"] == 0
    assert context.orthogroups[0]["members"][0]["end"] == 9
    assert context.orthogroups[0]["members"][0]["strand"] == "+"
    assert context.features[0]["orthogroup_id"] == "og_1"
    assert context.features[0]["orthogroup_member"]["sourceProteinId"] == "WP_000001.1"
    assert context.features[0]["orthogroup_member"]["strand"] == "+"


def test_linear_cli_interactive_context_orthogroup_members_use_absolute_region_coordinates() -> None:
    feature = SeqFeature(
        SimpleLocation(0, 457, strand=-1),
        type="CDS",
        qualifiers={"gene": ["geneA"], "translation": ["M"]},
    )
    record = SeqRecord(Seq("N" * 1000), id="rec1", features=[feature])
    record.annotations["gbdraw_coord_base"] = 10000
    record.annotations["gbdraw_coord_step"] = 1
    svg_id = compute_feature_hash_from_parts(
        "CDS",
        9999,
        10456,
        -1,
        record_id=record.id,
    )
    member = SimpleNamespace(
        orthogroup_id="og_1",
        protein_id="gbd_r0001_cds000001",
        source_protein_id="WP_000001.1",
        record_index=0,
        record_id="rec1",
        feature_index=0,
        label="geneA",
        feature_svg_id=svg_id,
        start=0,
        end=457,
        strand=-1,
        representative=True,
        role="anchor",
        confidence="high",
        assignment_reason="rbh",
        supporting_edges=(),
        best_core_support=0.0,
        second_best_core_support=0.0,
        gene="geneA",
        product="protein A",
        note=None,
        locus_tag=None,
        gene_id=None,
        old_locus_tag=None,
    )
    orthogroups = SimpleNamespace(
        orthogroups={"og_1": [member]},
        names_by_orthogroup_id={"og_1": "geneA"},
        descriptions_by_orthogroup_id={"og_1": "protein A"},
        name_candidates_by_orthogroup_id={},
        confidence_by_orthogroup_id={"og_1": "high"},
        rbh_orthogroups={"og_1": ("gbd_r0001_cds000001",)},
        ortholog_edges_by_orthogroup_id={},
        ortholog_paths_by_orthogroup_id={},
        related_edges_by_orthogroup_id={},
        scope_by_orthogroup_id={"og_1": "cross_record"},
        source_record_index_by_orthogroup_id={},
    )

    context = build_interactive_svg_context(
        [record],
        selected_features_set={"CDS"},
        orthogroups=orthogroups,
        linear_rendered_feature_ids=True,
        mode="linear",
    )

    member_payload = context.orthogroups[0]["members"][0]
    assert member_payload["start"] == 9999
    assert member_payload["end"] == 10456
    assert member_payload["strand"] == "-"
    assert context.features[0]["orthogroup_member"]["start"] == 9999
    assert context.features[0]["orthogroup_member"]["end"] == 10456


def test_enrich_svg_uses_orthogroup_payload_for_feature_and_match_metadata() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px" viewBox="0 0 100 80">
      <path id="fquery" data-gbdraw-feature-id="fquery" fill="#54bcf8" d="M 1 1 L 2 2" />
      <path data-gbdraw-match-id="m1" data-match-kind="orthogroup"
        data-orthogroup-id="og_1" data-query-feature-svg-id="fquery"
        data-subject-feature-svg-id="fquery" d="M 1 3 L 2 4" />
    </svg>"""

    enriched = enrich_svg(
        svg,
        InteractiveSvgContext(
            features=[
                {
                    "svg_id": "fquery",
                    "record_id": "rec1",
                    "record_idx": 0,
                    "type": "CDS",
                    "orthogroup_id": "og_1",
                    "orthogroup_member_count": 1,
                    "orthogroup_record_coverage": 1,
                    "orthogroup_member": {
                        "featureSvgId": "fquery",
                        "sourceProteinId": "WP_000001.1",
                        "recordIndex": 0,
                    },
                }
            ],
            orthogroups=[
                {
                    "id": "og_1",
                    "name": "geneA",
                    "description": "protein A",
                    "member_count": 1,
                    "record_coverage_count": 1,
                    "members": [
                        {
                            "featureSvgId": "fquery",
                            "recordId": "rec1",
                            "recordIndex": 0,
                            "sourceProteinId": "WP_000001.1",
                            "start": 0,
                            "end": 9,
                            "strand": 1,
                            "product": "protein A",
                        }
                    ],
                }
            ],
        ),
    )

    payload = _catalog_item(enriched)

    rendered = payload["features"][0]
    member = payload["orthogroups"][0]["members"][0]
    assert rendered["recordKey"] == member["recordKey"]
    assert rendered["biologicalFeatureId"] == member["biologicalFeatureId"]
    assert payload["orthogroups"][0]["id"] == "og_1"
    match = payload["comparisonMatches"][0]
    assert match["match_kind"] == "orthogroup"
    assert match["orthogroup_ids"] == ["og_1"]
    assert "sections" not in match
    assert "hover_rows" not in match


def test_enrich_svg_uses_stable_orthogroup_member_feature_ids() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px">
      <path id="fstable" data-gbdraw-feature-id="fstable" fill="#54bcf8" d="M 1 1 L 2 2" />
    </svg>"""
    member = {
        "orthogroupId": "og_1",
        "featureSvgId": "fstable_record_1",
        "stableFeatureSvgId": "fstable",
        "recordId": "rec1",
        "recordIndex": 0,
        "sourceProteinId": "WP_000001.1",
        "start": 0,
        "end": 9,
        "strand": "+",
    }

    payload = _catalog_item(
        enrich_svg(
            svg,
            InteractiveSvgContext(
                features=[
                    {
                        "svg_id": "fstable_record_1",
                        "stable_svg_id": "fstable",
                        "rendered_feature_svg_id": "fstable",
                        "record_id": "rec1",
                        "record_idx": 0,
                        "type": "CDS",
                        "start": 0,
                        "end": 9,
                        "strand": "+",
                        "orthogroup_id": "og_1",
                        "orthogroup_member": member,
                    }
                ],
                orthogroups=[
                    {
                        "id": "og_1",
                        "member_count": 1,
                        "record_coverage_count": 1,
                        "members": [member],
                    }
                ],
            ),
        )
    )

    rendered = payload["features"][0]
    member_ref = payload["orthogroups"][0]["members"][0]
    assert rendered["svgId"] == "fstable"
    assert member_ref["recordKey"] == rendered["recordKey"]
    assert member_ref["biologicalFeatureId"] == rendered["biologicalFeatureId"]


def test_enrich_svg_keeps_hidden_biological_features_and_orthogroup_members() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px">
      <path id="fvisible_record_1" data-gbdraw-feature-id="fvisible_record_1"
        data-gbdraw-stable-feature-id="fvisible" data-gbdraw-record-index="0"
        fill="#54bcf8" d="M 1 1 L 2 2" />
    </svg>"""
    visible_member = {
        "orthogroupId": "og_shared",
        "featureSvgId": "fvisible",
        "stableFeatureSvgId": "fvisible",
        "recordIndex": 0,
        "recordId": "rec1",
        "sourceProteinId": "WP_VISIBLE.1",
    }
    hidden_member = {
        "orthogroupId": "og_shared",
        "featureSvgId": "fvisible",
        "stableFeatureSvgId": "fvisible",
        "recordIndex": 1,
        "recordId": "rec2",
        "sourceProteinId": "WP_HIDDEN.1",
    }
    hidden_only_member = {
        "orthogroupId": "og_hidden",
        "featureSvgId": "fhiddenonly",
        "stableFeatureSvgId": "fhiddenonly",
        "recordIndex": 1,
        "recordId": "rec2",
        "sourceProteinId": "WP_HIDDEN_ONLY.1",
    }

    payload = _catalog_item(
        enrich_svg(
            svg,
            InteractiveSvgContext(
                features=[
                    {
                        "svg_id": "fvisible",
                        "stable_svg_id": "fvisible",
                        "record_idx": 0,
                        "record_id": "rec1",
                        "type": "CDS",
                        "orthogroup_id": "og_shared",
                        "orthogroup_member": visible_member,
                    }
                ],
                biological_features=[
                    {
                        "svg_id": "fvisible",
                        "stable_svg_id": "fvisible",
                        "stable_feature_id": "fvisible",
                        "record_idx": 0,
                        "feature_index": 0,
                        "record_id": "rec1",
                        "type": "CDS",
                    },
                    {
                        "svg_id": "fvisible",
                        "stable_svg_id": "fvisible",
                        "stable_feature_id": "fvisible",
                        "record_idx": 1,
                        "feature_index": 0,
                        "record_id": "rec2",
                        "type": "CDS",
                    },
                    {
                        "svg_id": "fhiddenonly",
                        "stable_svg_id": "fhiddenonly",
                        "stable_feature_id": "fhiddenonly",
                        "record_idx": 1,
                        "feature_index": 1,
                        "record_id": "rec2",
                        "type": "CDS",
                    },
                ],
                orthogroups=[
                    {
                        "id": "og_shared",
                        "member_count": 2,
                        "record_coverage_count": 2,
                        "members": [visible_member, hidden_member],
                    },
                    {
                        "id": "og_hidden",
                        "member_count": 1,
                        "record_coverage_count": 1,
                        "members": [hidden_only_member],
                    },
                ],
                sequence_records=_sequence_records(
                    _cds_record("rec1", "ATGAAATAA", (0, 9)),
                    _cds_record("rec2", "ATGCCCTAAATGGGGTAA", (0, 9), (9, 18)),
                    unit_keys=("record-1", "record-2"),
                ),
            ),
        )
    )

    assert [feature["svgId"] for feature in payload["features"]] == [
        "fvisible_record_1"
    ]
    biological_by_key = {
        (
            feature["recordKey"],
            feature.get("stableFeatureId") or feature["biologicalFeatureId"],
        ): feature
        for feature in payload["biologicalFeatures"]
    }
    rendered = payload["features"][0]
    assert rendered["biologicalFeatureId"] == biological_by_key[
        ("record-1", "fvisible")
    ]["biologicalFeatureId"]
    assert "rendered_svg_id" not in biological_by_key[("record-1", "fvisible")]
    assert "rendered_svg_id" not in biological_by_key[("record-2", "fvisible")]
    assert biological_by_key[("record-2", "fvisible")]["amino_acid_sequence"] == "MP"

    groups = {group["id"]: group for group in payload["orthogroups"]}
    assert set(groups) == {"og_shared", "og_hidden"}
    shared_members = {
        member["recordKey"]: member for member in groups["og_shared"]["members"]
    }
    assert shared_members["record-1"]["biologicalFeatureId"] == (
        biological_by_key[("record-1", "fvisible")]["biologicalFeatureId"]
    )
    assert shared_members["record-2"]["biologicalFeatureId"] == (
        biological_by_key[("record-2", "fvisible")]["biologicalFeatureId"]
    )
    assert groups["og_hidden"]["members"][0]["biologicalFeatureId"] == (
        biological_by_key[("record-2", "fhiddenonly")]["biologicalFeatureId"]
    )


def test_enrich_svg_match_metadata_matches_standalone_pairwise_sections() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px" viewBox="0 0 100 80">
      <path id="fquery" data-gbdraw-feature-id="fquery" fill="#54bcf8" d="M 1 1 L 2 2" />
      <path id="fsubject" data-gbdraw-feature-id="fsubject" fill="#54bcf8" d="M 3 1 L 4 2" />
      <path data-gbdraw-match-id="m1" data-match-kind="pairwise"
        data-orthogroup-id="og_1" data-query-record-id="rec1"
        data-subject-record-id="rec2" data-qstart="1" data-qend="9"
        data-sstart="10" data-send="18" data-query-feature-svg-id="fquery"
        data-subject-feature-svg-id="fsubject" data-query-locus-id="geneA"
        data-subject-locus-id="geneB" data-query-display-name="Protein A"
        data-subject-display-name="Protein B" data-identity="99.1"
        data-alignment-length="9" d="M 1 3 L 2 4" />
    </svg>"""

    enriched = enrich_svg(
        svg,
        InteractiveSvgContext(
            features=[
                {
                    "svg_id": "fquery",
                    "record_id": "rec1",
                    "record_idx": 0,
                    "type": "CDS",
                    "start": 0,
                    "end": 9,
                    "strand": "+",
                    "orthogroup_id": "og_1",
                    "orthogroup_member_count": 2,
                    "orthogroup_record_coverage": 2,
                    "source_protein_id": "WP_000001.1",
                    "product": "Protein A",
                    "orthogroup_member": {
                        "featureSvgId": "fquery",
                        "recordId": "rec1",
                        "recordIndex": 0,
                        "sourceProteinId": "WP_000001.1",
                        "start": 0,
                        "end": 9,
                        "strand": "+",
                        "product": "Protein A",
                    },
                },
                {
                    "svg_id": "fsubject",
                    "record_id": "rec2",
                    "record_idx": 1,
                    "type": "CDS",
                    "start": 9,
                    "end": 18,
                    "strand": "-",
                    "orthogroup_id": "og_1",
                    "orthogroup_member_count": 2,
                    "orthogroup_record_coverage": 2,
                    "source_protein_id": "WP_000002.1",
                    "product": "Protein B",
                    "orthogroup_member": {
                        "featureSvgId": "fsubject",
                        "recordId": "rec2",
                        "recordIndex": 1,
                        "sourceProteinId": "WP_000002.1",
                        "start": 9,
                        "end": 18,
                        "strand": "-",
                        "product": "Protein B",
                    },
                },
            ],
            orthogroups=[
                {
                    "id": "og_1",
                    "name": "Protein family",
                    "description": "conserved protein",
                    "member_count": 2,
                    "record_coverage_count": 2,
                    "members": [
                        {
                            "featureSvgId": "fquery",
                            "recordId": "rec1",
                            "recordIndex": 0,
                            "sourceProteinId": "WP_000001.1",
                            "start": 0,
                            "end": 9,
                            "strand": "+",
                            "product": "Protein A",
                        },
                        {
                            "featureSvgId": "fsubject",
                            "recordId": "rec2",
                            "recordIndex": 1,
                            "sourceProteinId": "WP_000002.1",
                            "start": 9,
                            "end": 18,
                            "strand": "-",
                            "product": "Protein B",
                        },
                    ],
                }
            ],
        ),
    )

    match = _catalog_item(enriched)["comparisonMatches"][0]

    assert match["match_kind"] == "pairwise"
    assert match["orthogroup_ids"] == ["og_1"]
    assert match["query_record_id"] == "rec1"
    assert match["subject_record_id"] == "rec2"
    assert "query_feature_svg_id" not in match
    assert "subject_feature_svg_id" not in match
    assert match["queryBiologicalFeatureId"]
    assert match["subjectBiologicalFeatureId"]
    assert match["identity"] == "99.1"
    assert "sections" not in match


def test_enrich_svg_match_metadata_matches_standalone_collinear_sections() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px" viewBox="0 0 100 80">
      <path id="fquery" data-gbdraw-feature-id="fquery" fill="#54bcf8" d="M 1 1 L 2 2" />
      <path id="fsubject" data-gbdraw-feature-id="fsubject" fill="#54bcf8" d="M 3 1 L 4 2" />
      <path data-gbdraw-match-id="m1" data-match-kind="collinear"
        data-orthogroup-id="og_1" data-collinearity-block-id="block_1"
        data-collinearity-block-kind="cluster" data-collinearity-orientation="+"
        data-collinearity-color-mode="orthogroup" data-collinearity-block-score="42"
        data-collinearity-block-evalue="1e-10" data-collinearity-anchor-index="1"
        data-collinearity-anchor-count="3" data-query-record-id="rec1"
        data-subject-record-id="rec2" data-qstart="1" data-qend="9"
        data-sstart="10" data-send="18" data-query-feature-svg-id="fquery"
        data-subject-feature-svg-id="fsubject" data-identity="95.5"
        data-alignment-length="9" d="M 1 3 L 2 4" />
    </svg>"""

    context = InteractiveSvgContext(
        features=[
            {
                "svg_id": "fquery",
                "record_id": "rec1",
                "record_idx": 0,
                "type": "CDS",
                "orthogroup_id": "og_1",
                "source_protein_id": "WP_000001.1",
                "orthogroup_member": {
                    "featureSvgId": "fquery",
                    "recordId": "rec1",
                    "recordIndex": 0,
                    "sourceProteinId": "WP_000001.1",
                },
            },
            {
                "svg_id": "fsubject",
                "record_id": "rec2",
                "record_idx": 1,
                "type": "CDS",
                "orthogroup_id": "og_1",
                "source_protein_id": "WP_000002.1",
                "orthogroup_member": {
                    "featureSvgId": "fsubject",
                    "recordId": "rec2",
                    "recordIndex": 1,
                    "sourceProteinId": "WP_000002.1",
                },
            },
        ],
        orthogroups=[
            {
                "id": "og_1",
                "name": "Protein family",
                "member_count": 2,
                "record_coverage_count": 2,
                "members": [
                    {
                        "featureSvgId": "fquery",
                        "recordId": "rec1",
                        "recordIndex": 0,
                        "sourceProteinId": "WP_000001.1",
                    },
                    {
                        "featureSvgId": "fsubject",
                        "recordId": "rec2",
                        "recordIndex": 1,
                        "sourceProteinId": "WP_000002.1",
                    },
                ],
            }
        ],
    )

    match = _catalog_item(enrich_svg(svg, context))["comparisonMatches"][0]

    assert match["match_kind"] == "collinear"
    assert match["orthogroup_ids"] == ["og_1"]
    assert match["collinearity_block_id"] == "block_1"
    assert match["block_kind"] == "cluster"
    # OV-2300: the catalog no longer reads the removed block E-value attribute.
    assert "block_evalue" not in match
    assert match["identity"] == "95.5"
    assert match["alignment_length"] == "9"
    assert "block_orthogroups" not in match
    assert "sections" not in match


def test_save_figure_to_interactive_png_uses_cairosvg_only_for_png(
    tmp_path: Path,
    monkeypatch,
) -> None:
    drawing = _drawing(tmp_path / "out.svg")
    monkeypatch.setattr(
        api_render,
        "enrich_svg",
        lambda _source, context=None, **_kwargs: "<svg />",
    )

    class FakeCairoSvg:
        @staticmethod
        def svg2png(*, bytestring, scale):
            return tiny_png()

    monkeypatch.setattr(export_module, "get_cairosvg", lambda: FakeCairoSvg)

    api_render.save_figure_to(drawing, ["interactive-svg", "png"])

    assert (tmp_path / "out.interactive.svg").exists()
    assert (tmp_path / "out.png").exists()


def test_save_figure_to_returns_interactive_path_and_checks_overwrite(
    tmp_path: Path,
    monkeypatch,
) -> None:
    drawing = _drawing(tmp_path / "ignored.svg")
    monkeypatch.setattr(
        api_render,
        "enrich_svg",
        lambda _source, context=None, **_kwargs: "<svg />",
    )

    paths = api_render.save_figure_to(
        drawing,
        "interactive_svg",
        output_dir=str(tmp_path),
        output_prefix="api-out",
    )

    assert paths == [
        str(tmp_path / "api-out.svg"),
        str(tmp_path / "api-out.interactive.svg"),
    ]
    with pytest.raises(ValidationError, match="already exist"):
        api_render.save_figure_to(
            drawing,
            ["interactive-svg"],
            output_dir=str(tmp_path),
            output_prefix="api-out",
        )


def test_save_figure_to_overwrite_replaces_existing_binary(
    tmp_path: Path,
    monkeypatch,
) -> None:
    drawing = _drawing(tmp_path / "ignored.svg")
    svg_path = tmp_path / "api-out.svg"
    png_path = tmp_path / "api-out.png"
    svg_path.write_text("stale svg", encoding="utf-8")
    png_path.write_bytes(b"stale png")

    class FakeCairoSvg:
        @staticmethod
        def svg2png(*, bytestring, scale):
            return tiny_png()

    monkeypatch.setattr(api_render._export, "get_cairosvg", lambda: FakeCairoSvg)

    paths = api_render.save_figure_to(
        drawing,
        "png",
        output_dir=str(tmp_path),
        output_prefix="api-out",
        overwrite=True,
    )

    assert paths == [str(svg_path), str(png_path)]
    assert svg_path.read_text(encoding="utf-8").startswith("<?xml")
    # Replaced: the stale file had none; 300 dpi is the default.
    assert png_phys(png_path.read_bytes()) == (11811, 11811, 1)


@pytest.mark.parametrize("blocked_kind", ("directory", "fifo"))
def test_save_figure_to_preflights_all_formats_before_overwrite_removal(
    blocked_kind: str,
    tmp_path: Path,
) -> None:
    drawing = _drawing(tmp_path / "ignored.svg")
    svg_path = tmp_path / "api-out.svg"
    svg_path.write_text("keep", encoding="utf-8")
    blocked_png = tmp_path / "api-out.png"
    if blocked_kind == "directory":
        blocked_png.mkdir()
    else:
        if not hasattr(os, "mkfifo"):
            pytest.skip("FIFOs are unavailable on this platform")
        os.mkfifo(blocked_png)

    with pytest.raises(ValidationError, match="not replaceable files"):
        api_render.save_figure_to(
            drawing,
            "png",
            output_dir=str(tmp_path),
            output_prefix="api-out",
            overwrite=True,
        )

    assert svg_path.read_text(encoding="utf-8") == "keep"


@pytest.mark.parametrize("parent_kind", ("file", "fifo", "dangling-symlink"))
def test_save_figure_to_rejects_invalid_output_parent_before_writing(
    parent_kind: str,
    tmp_path: Path,
) -> None:
    drawing = _drawing(tmp_path / "ignored.svg")
    output_dir = tmp_path / "blocked-parent"
    if parent_kind == "file":
        output_dir.write_text("keep", encoding="utf-8")
    elif parent_kind == "fifo":
        if not hasattr(os, "mkfifo"):
            pytest.skip("FIFOs are unavailable on this platform")
        os.mkfifo(output_dir)
    else:
        try:
            output_dir.symlink_to(
                tmp_path / "missing-output-directory",
                target_is_directory=True,
            )
        except OSError as exc:
            pytest.skip(f"directory symlinks are unavailable: {exc}")

    with pytest.raises(ValidationError, match="parent path.*not directories"):
        api_render.save_figure_to(
            drawing,
            "svg",
            output_dir=str(output_dir),
            output_prefix="api-out",
            overwrite=True,
        )

    assert not (output_dir / "api-out.svg").exists()


def test_save_figure_to_does_not_follow_binary_target_created_after_preflight(
    tmp_path: Path,
    monkeypatch,
) -> None:
    drawing = _drawing(tmp_path / "ignored.svg")
    png_path = tmp_path / "api-out.png"
    protected_target = tmp_path / "protected.png"
    protected_target.write_bytes(b"keep")

    class FakeCairoSvg:
        @staticmethod
        def svg2png(*, bytestring, scale):
            return tiny_png()

    def inject_symlink():
        try:
            png_path.symlink_to(protected_target)
        except OSError as exc:
            pytest.skip(f"file symlinks are unavailable: {exc}")
        return FakeCairoSvg

    monkeypatch.setattr(api_render._export, "get_cairosvg", inject_symlink)

    with pytest.raises(ValidationError, match="already exists"):
        api_render.save_figure_to(
            drawing,
            "png",
            output_dir=str(tmp_path),
            output_prefix="api-out",
        )

    assert (tmp_path / "api-out.svg").is_file()
    assert png_path.is_symlink()
    assert protected_target.read_bytes() == b"keep"


def test_render_to_bytes_supports_interactive_svg(monkeypatch, tmp_path: Path) -> None:
    drawing = _drawing(tmp_path / "out.svg")
    context = InteractiveSvgContext(features=[{"svg_id": "fabc12345"}])

    def fake_enrich(_source, *, context=None):
        assert context is not None
        return "<svg interactive=\"yes\" />"

    monkeypatch.setattr(api_render, "enrich_svg", fake_enrich)

    assert api_render.render_to_bytes(
        drawing,
        "interactive_svg",
        interactive_context=context,
    ) == b"<svg interactive=\"yes\" />"


def test_save_figure_to_raises_when_cairosvg_is_unavailable(
    tmp_path: Path,
    monkeypatch,
) -> None:
    drawing = _drawing(tmp_path / "out.svg")

    def missing_cairosvg():
        raise ImportError("CairoSVG is not installed.")

    monkeypatch.setattr(api_render._export, "get_cairosvg", missing_cairosvg)

    with pytest.raises(ValidationError, match="CairoSVG is not installed"):
        api_render.save_figure_to(
            drawing,
            "png",
            output_dir=str(tmp_path),
            output_prefix="strict",
        )

    assert list(tmp_path.iterdir()) == []


class _PdfFailsCairoSvg:
    @staticmethod
    def svg2png(*, bytestring, scale):
        return tiny_png()

    @staticmethod
    def svg2pdf(*, bytestring, write_to):
        write_to.write(b"%PDF-partial")
        raise RuntimeError("converter failed")


def _directory_bytes(directory: Path) -> dict[str, bytes]:
    return {path.name: path.read_bytes() for path in directory.iterdir()}


@pytest.mark.parametrize("overwrite", (False, True))
def test_save_figure_to_conversion_failure_changes_no_output(
    overwrite: bool,
    tmp_path: Path,
    monkeypatch,
) -> None:
    # OV-1152: every format is generated before any output is committed, so a
    # failed conversion keeps the old outputs and leaves no new or staged file.
    drawing = _drawing(tmp_path / "out.svg")
    if overwrite:
        (tmp_path / "partial.svg").write_text("old svg", encoding="utf-8")
        (tmp_path / "partial.png").write_bytes(b"old png")
        (tmp_path / "partial.pdf").write_bytes(b"old pdf")
    else:
        (tmp_path / "unrelated.txt").write_text("keep", encoding="utf-8")
    before = _directory_bytes(tmp_path)
    monkeypatch.setattr(api_render._export, "get_cairosvg", lambda: _PdfFailsCairoSvg)

    with pytest.raises(ExportError, match="Failed to generate PDF"):
        api_render.save_figure_to(
            drawing,
            ["png", "pdf"],
            output_dir=str(tmp_path),
            output_prefix="partial",
            overwrite=overwrite,
        )

    assert _directory_bytes(tmp_path) == before


@pytest.mark.parametrize("overwrite", (False, True))
def test_save_figure_to_reports_outputs_committed_before_a_commit_failure(
    overwrite: bool,
    tmp_path: Path,
    monkeypatch,
) -> None:
    drawing = _drawing(tmp_path / "out.svg")
    real_commit = output_paths_module.commit_staged_output_file

    def fail_on_png(staged_path, output_path, *, overwrite):
        if Path(output_path).suffix == ".png":
            raise OSError("disk full")
        real_commit(staged_path, output_path, overwrite=overwrite)

    monkeypatch.setattr(output_paths_module, "commit_staged_output_file", fail_on_png)
    monkeypatch.setattr(api_render._export, "get_cairosvg", lambda: _PdfFailsCairoSvg)

    with pytest.raises(ExportError) as raised:
        api_render.save_figure_to(
            drawing,
            "png",
            output_dir=str(tmp_path),
            output_prefix="commit",
            overwrite=overwrite,
        )

    message = str(raised.value)
    assert f"Could not write output file {tmp_path / 'commit.png'}" in message
    assert f"Already written: {tmp_path / 'commit.svg'}." in message
    assert sorted(path.name for path in tmp_path.iterdir()) == ["commit.svg"]


def test_render_to_bytes_wraps_converter_failure(
    tmp_path: Path,
    monkeypatch,
) -> None:
    drawing = _drawing(tmp_path / "out.svg")

    class BrokenCairoSvg:
        @staticmethod
        def svg2png(*, bytestring, scale):
            raise RuntimeError("converter failed")

    monkeypatch.setattr(api_render._export, "get_cairosvg", lambda: BrokenCairoSvg)

    with pytest.raises(ExportError, match="Failed to render PNG bytes"):
        api_render.render_to_bytes(drawing, "png")


def test_cli_help_lists_interactive_svg(capsys) -> None:
    with pytest.raises(SystemExit):
        circular_cli._get_args(["--help"])
    circular_help = capsys.readouterr().out

    with pytest.raises(SystemExit):
        linear_cli._get_args(["--help"])
    linear_help = capsys.readouterr().out

    assert "interactive_svg" in circular_help
    assert "interactive_svg" in linear_help


_SHARED_LOCATION_VECTORS = json.loads(
    (Path(__file__).parent / "fixtures" / "location-parts-vectors.json").read_text(encoding="utf-8")
)
_LOCATION_PART_VECTORS = _SHARED_LOCATION_VECTORS["cases"]


@pytest.mark.parametrize(
    "case", _LOCATION_PART_VECTORS, ids=[case["name"] for case in _LOCATION_PART_VECTORS]
)
def test_location_parts_normalize_to_the_shared_vectors(
    case: dict[str, object],
) -> None:
    assert _normalize_location_parts(json.loads(json.dumps(case["input"]))) == case["expected"]


_FEATURE_COORDINATE_VECTORS = _SHARED_LOCATION_VECTORS["featureCoordinateCases"]


@pytest.mark.parametrize(
    "case", _FEATURE_COORDINATE_VECTORS, ids=[case["name"] for case in _FEATURE_COORDINATE_VECTORS]
)
def test_feature_start_and_end_read_to_the_shared_vectors(
    case: dict[str, object],
) -> None:
    # OV-1011: a writer read a null start as 0. The app's and the viewer's start and end readers check the same
    # vectors (tests/web/feature-search-scope.test.mjs).
    assert _feature_coordinates(json.loads(json.dumps(case["input"]))) == case["expected"]


@pytest.mark.parametrize(
    "case", _FEATURE_COORDINATE_VECTORS, ids=[case["name"] for case in _FEATURE_COORDINATE_VECTORS]
)
def test_orthogroup_member_start_and_end_read_like_a_feature(case: dict[str, object]) -> None:
    # OV-1009: the Web writer read a member's null start as 0 (`Number(null)`)
    # and the Python writer kept fractions; both now read a member like a feature.
    member = _normalize_orthogroup_member(json.loads(json.dumps(case["input"])))
    assert member is not None
    assert {"start": member.get("start"), "end": member.get("end")} == case["expected"]


# The embedded metadata element of the CLI Interactive SVG of tests/test_inputs/BGC0000708-BGC0000713.gbdraw, written
# by dev (c75daa1de) from the same Session when its catalog stored the sequences (schema 5). The Session now stores
# none (schema 6); the export reads them from the records and writes the same bytes (D5-02).
_DEV_BGC_EMBED_SHA256 = "5f2078d91be17ba5eed51fd6ff5d010d5c7a7a39d8ef006a501415dc03161856"


def test_cli_interactive_svg_embed_is_byte_identical_to_dev(tmp_path: Path) -> None:
    import hashlib
    import re

    from gbdraw.cli_utils.session import render_main

    session = Path(__file__).resolve().parent / "test_inputs" / "BGC0000708-BGC0000713.gbdraw"
    render_main(["--session", str(session), "-f", "interactive_svg", "-o", str(tmp_path / "pin")])

    svg = (tmp_path / "pin.interactive.svg").read_text(encoding="utf-8")
    [metadata] = re.findall(r'<metadata id="gbdraw-interactive-feature-metadata".*?</metadata>', svg, re.S)
    assert 'data-schema="5"' in metadata
    assert hashlib.sha256(metadata.encode("utf-8")).hexdigest() == _DEV_BGC_EMBED_SHA256


def test_cli_interactive_svg_of_a_record_drawn_in_windows_embeds_every_feature_sequence(tmp_path: Path) -> None:
    """A feature drawn only in a later window of its record keeps its sequence in the CLI export, as the catalog of
    dev stored it: the export binds each row in the window that draws its feature."""

    from gbdraw.web_support.feature_catalog import materialize_catalog_nucleotide_sequence

    mito = Path(__file__).resolve().parent / "test_inputs" / "HmmtDNA.gbk"
    linear_cli.linear_main([
        "--gbk", str(mito), "--region", "NC_012920.1:100-900", "--region", "NC_012920.1:5000-7600",
        "-f", "interactive_svg", "-o", str(tmp_path / "windows"),
    ])

    item = _catalog_item((tmp_path / "windows.interactive.svg").read_text(encoding="utf-8"))
    rows = item["biologicalFeatures"]
    sources = list(item.get("sequenceSources") or [])
    assert len(item["recordKeys"]) == 2 and len(rows) == 25
    assert [row["biologicalFeatureId"] for row in rows if not materialize_catalog_nucleotide_sequence(row, sources)] == []


@pytest.mark.parametrize("main", [circular_cli.circular_main, linear_cli.linear_main], ids=["circular", "linear"])
def test_cli_interactive_svg_marks_the_catalog_annotations_as_interactive(tmp_path: Path, main) -> None:
    """The viewer opens a region annotation's popup only on an element marked interactive; the CLI marks the
    annotation groups whose id the embedded catalog lists, as the Web export does."""

    inputs = Path(__file__).resolve().parent / "test_inputs"
    main([
        "--gbk", str(inputs / "NC_001416.gb"), "--annotation_table", str(inputs / "lambda_wrap_regions.tsv"),
        "-f", "interactive_svg", "-o", str(tmp_path / "regions"),
    ])

    source = (tmp_path / "regions.interactive.svg").read_text(encoding="utf-8")
    dom_ids = {annotation["dom_id"] for annotation in _catalog_item(source)["annotations"]}
    groups = [element for element in ET.fromstring(source).iter() if element.get("data-gbdraw-annotation-id")]
    marked = {element.get("id") for element in ET.fromstring(source).iter()
              if element.get("data-gbdraw-interactive-annotation") == "true"}
    assert len(dom_ids) == 3 and {element.get("id") for element in groups} == dom_ids == marked
    assert all("gbdraw-interactive-annotation" in (element.get("class") or "").split() for element in groups)


def test_enrich_svg_clears_an_annotation_mark_the_catalog_does_not_list() -> None:
    svg = """<svg xmlns="http://www.w3.org/2000/svg" width="100px" height="80px" viewBox="0 0 100 80">
      <g id="stale" class="kept gbdraw-interactive-annotation" data-gbdraw-interactive-annotation="true" />
    </svg>"""

    stale = next(element for element in ET.fromstring(enrich_svg(svg)).iter() if element.get("id") == "stale")

    assert stale.get("data-gbdraw-interactive-annotation") is None and stale.get("class") == "kept"
