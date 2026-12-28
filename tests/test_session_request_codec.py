from __future__ import annotations

import ast
from collections.abc import Mapping as MappingABC, Sequence as SequenceABC
import copy
import json
import math
import typing
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Literal, Mapping, Optional, Sequence, Tuple, Union

import pandas as pd
import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.core.record_metadata import RECORD_ORIGIN_ANNOTATION, RecordContent, RecordOrigin
from gbdraw.analysis.collinearity import (
    CollinearityAnchor,
    CollinearityBlock,
    CollinearityResult,
    LosslessCollinearityParameters,
)
from gbdraw.analysis.feature_density import FeatureDensityTrack
from gbdraw.analysis.protein_colinearity import OrthogroupMember, OrthogroupResult
from gbdraw.annotations import (
    AnnotationGradient,
    AnnotationOptions,
    AnnotationSet,
    CoordinateSpan,
    FeatureIdentitySpan,
    FeatureSelector,
    FeatureSpan,
    HatchStyle,
    RegionAnnotation,
    RegionAnnotationStyle,
)
from gbdraw.api.options import (
    CircularDiagramOptions,
    CircularMultiRecordOptions,
    CircularOutputOptions,
    CircularTrackOptions,
    ColorOptions,
    DepthTrackInput,
    LinearDiagramOptions,
    LinearMultiRecordOptions,
    LinearRecordTranslation,
    LinearOutputOptions,
    LinearTrackOptions,
    LosatRuntimeOptions,
    LosatSearchOptions,
)
from gbdraw.diagrams.circular.presets import circular_track_slots_with_drawn_sides
from gbdraw.api.config import load_default_config
from gbdraw.api.request_render import render_request
from gbdraw.api.requests import (
    CircularBatchRequest,
    CircularDiagramRequest,
    FastaInputSource,
    GenBankInputSource,
    GffFastaInputSource,
    InMemoryRecordSource,
    LinearDiagramRequest,
    RecordCardinality,
    RecordInput,
    RecordPresentation,
    RenderOutputRequest,
)
from gbdraw.io.record_select import parse_record_selector
from gbdraw.io.regions import RecordWindow, parse_region_spec
from gbdraw.layout.similarity_alignment import (
    AlignmentAnchorIdentity,
    AlignmentDecisionStatus,
    AlignmentRecordDecision,
    AlignmentResolutionRationale,
    SimilarityAlignmentPlan,
)
from gbdraw.config.models import GbdrawConfig
from gbdraw.exceptions import ValidationError
from gbdraw.features.overrides import FeatureOverride
from gbdraw.features.query import FeatureQuery
from gbdraw.features.placement import FeaturePlacementOverride, FeaturePlacementTarget
from gbdraw.features.shapes import resolve_feature_rendering
from gbdraw.features.source import capture_source_features
from gbdraw.tracks.circular import circular_track_slots_as_written
from gbdraw.session_legacy_values import (
    CIRCULAR_LABEL_PROTECTION_PATH,
    LEGACY_CIRCULAR_LABEL_PROTECTION,
    SCALAR_AXIS_LABEL_PATHS,
)
from gbdraw.session_request_codec import (
    CANONICAL_REQUEST_SCHEMA,
    SUPPORTED_CANONICAL_REQUEST_SCHEMAS,
    UNKNOWN_FIELD_POLICY,
    CanonicalRequestDecodingError,
    CanonicalRequestEncodingError,
    EncodedCanonicalRequest,
    _decode_region,
    _decode_selector,
    _read_typed_json_resource,
    decode_canonical_request,
    encode_canonical_request,
    encode_canonical_table,
    encode_canonical_typed_resource,
    migrate_flat_config_overrides,
    stored_record_windows,
)
from gbdraw.tracks import (
    CircularTrackSlot,
    LinearTrackSlot,
    ScalarSpec,
    normalize_circular_track_slots,
    normalize_linear_track_slots,
    parse_circular_track_slot,
    parse_linear_track_slot,
)

# The writer states the axis label style in every configOverrides it writes;
# overrides an older writer stored without it read as numbered ticks.
RANGE_AXIS_LABELS = {path: "range" for path in SCALAR_AXIS_LABEL_PATHS}
NUMBERED_AXIS_LABELS = {path: "numbered" for path in SCALAR_AXIS_LABEL_PATHS}
# A Circular request's overrides state its label protection; unstated, it reads as an older writer's (none).
AUTO_PROTECTION = {CIRCULAR_LABEL_PROTECTION_PATH: "auto"}
LEGACY_PROTECTION = {CIRCULAR_LABEL_PROTECTION_PATH: LEGACY_CIRCULAR_LABEL_PROTECTION}


def _materialize_resources(
    encoded: EncodedCanonicalRequest,
    directory: Path,
) -> dict[str, Path]:
    directory.mkdir(parents=True, exist_ok=True)
    result: dict[str, Path] = {}
    for resource in encoded.resources:
        if resource.source_path is not None:
            result[resource.resource_id] = resource.source_path
            continue
        target = directory / resource.name
        target.write_bytes(resource.content or b"")
        result[resource.resource_id] = target
    return result


def _source_file(path: Path, content: str = "source\n") -> Path:
    path.write_text(content, encoding="utf-8")
    return path


def test_a_feature_bound_table_says_whether_it_holds_protein_matches(tmp_path: Path) -> None:
    """OV-3574: a table bound to features keeps its binding columns as a canonical table; one that holds no protein
    matches is stored with ``proteinMatches: false`` and decodes as such, a protein one without the field."""

    from gbdraw.linear_comparison import LinearComparison

    table = pd.DataFrame([{
        "query": "a", "subject": "b", "identity": 99.0, "alignment_length": 30, "mismatches": 0, "gap_opens": 0,
        "qstart": 31, "qend": 60, "sstart": 31, "send": 60, "evalue": 1e-20, "bitscore": 50.0,
        "query_feature_index": "0", "query_feature_svg_id": "f-a", "subject_feature_index": "0",
        "subject_feature_svg_id": "f-b",
    }])
    request = LinearDiagramRequest(
        records=tuple(RecordInput(source=GenBankInputSource(_source_file(tmp_path / f"{name}.gbk"))) for name in "ab"),
        options=LinearDiagramOptions(linear_comparisons=(
            LinearComparison(0, 1, table), LinearComparison(0, 1, table, protein_matches=True),
        )),
        output=RenderOutputRequest(output_prefix="bound"),
    )
    encoded = encode_canonical_request(request)
    stored = [item for item in encoded.payload["comparisons"] if "resourceId" in item]
    assert [(item["kind"], item.get("proteinMatches")) for item in stored] == [
        ("precomputedProteinComparison", False), ("precomputedProteinComparison", None),
    ]
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "materialized"),
        output_directory=tmp_path / "replay",
    )
    assert isinstance(decoded, LinearDiagramRequest)
    comparisons = decoded.options.linear_comparisons
    assert [item.protein_matches for item in comparisons] == [False, True]
    assert "subject_feature_svg_id" in comparisons[0].matches.columns


def test_typed_collinearity_anchor_schema2_and_schema1_compatibility(
    tmp_path: Path,
) -> None:
    anchor = CollinearityAnchor(
        query_protein_id="query-protein",
        subject_protein_id="subject-protein",
        query_record_index=0,
        subject_record_index=1,
        query_order=0,
        subject_order=0,
        query_start=10,
        query_end=20,
        subject_start=30,
        subject_end=40,
        identity=95.0,
        evalue=1e-10,
        bitscore=100.0,
        alignment_length=10,
        query_feature_svg_id="query-stable",
        subject_feature_svg_id="subject-stable",
        source="test",
        query_unit_id="query-unit",
        subject_unit_id="subject-unit",
        query_unit_kind="cds",
        subject_unit_kind="cds",
        query_locus_id=None,
        subject_locus_id=None,
        query_display_name="Query",
        subject_display_name="Subject",
        query_view_feature_svg_id="query-view",
        subject_view_feature_svg_id="subject-view",
        query_feature_index=3,
        subject_feature_index=7,
    )
    current = json.loads(
        encode_canonical_typed_resource("anchor", anchor).decode("utf-8")
    )
    assert current["schema"] == 3

    def decode(payload: dict[str, Any], name: str) -> CollinearityAnchor:
        path = tmp_path / name
        path.write_text(json.dumps(payload), encoding="utf-8")
        return _read_typed_json_resource(
            "typed-anchor",
            value_kind="anchor",
            expected=CollinearityAnchor,
            path="test.anchor",
            resource_paths={"typed-anchor": path},
        )

    assert decode(current, "current.json") == anchor

    legacy = copy.deepcopy(current)
    legacy["schema"] = 1
    for field_name in (
        "queryViewFeatureSvgId",
        "subjectViewFeatureSvgId",
        "queryFeatureIndex",
        "subjectFeatureIndex",
    ):
        legacy["value"]["fields"].pop(field_name)
    decoded_legacy = decode(legacy, "legacy.json")
    assert decoded_legacy.query_view_feature_svg_id == ""
    assert decoded_legacy.subject_view_feature_svg_id == ""
    assert decoded_legacy.query_feature_index is None
    assert decoded_legacy.subject_feature_index is None

    missing_current = copy.deepcopy(current)
    missing_current["value"]["fields"].pop("queryFeatureIndex")
    with pytest.raises(CanonicalRequestDecodingError, match="Missing required"):
        decode(missing_current, "missing-current.json")

    missing_legacy_required = copy.deepcopy(legacy)
    missing_legacy_required["value"]["fields"].pop("queryProteinId")
    with pytest.raises(CanonicalRequestDecodingError, match="Missing required"):
        decode(missing_legacy_required, "missing-legacy.json")

    unknown_legacy = copy.deepcopy(legacy)
    unknown_legacy["value"]["fields"]["unknownIdentity"] = "bad"
    with pytest.raises(CanonicalRequestDecodingError, match="Unknown field"):
        decode(unknown_legacy, "unknown-legacy.json")


def _payload_for_schema(
    encoded: EncodedCanonicalRequest,
    schema: int,
) -> dict[str, Any]:
    payload = copy.deepcopy(encoded.payload)
    payload["schema"] = schema
    if schema < 8:
        layout = payload.get("layout") or {}
        layout.pop("recordTranslations", None)
        layout.pop("similarityAlignment", None)
        for comparison in payload.get("comparisons", ()):
            if comparison.get("kind") == "generatedProteinComparison":
                comparison["settings"]["alignOrthogroupFeature"] = None
    if schema < 5:
        payload.pop("grouping", None)
    _remove_schema6_record_fields(payload, schema)
    if schema == 1:
        payload["records"][0].pop("recordKey", None)
    nested_output = payload["diagramOptions"].get("output")
    if schema in {1, 2} and nested_output is not None:
        nested_output["outputPrefix"] = "ignored-legacy-prefix"
    return payload


def _windows_as_region(payload: dict[str, Any], schema: int) -> None:
    if schema < 10:
        # Schemas before 10 wrote one region per record (its selector in the record's selector) and its column on
        # the presentation.
        for record in payload["records"]:
            windows = record.pop("windows")
            assert len(windows) <= 1
            record["region"] = None
            if windows:
                window = windows[0]
                record["region"] = {
                    "selector": None,
                    "start": window["start"],
                    "end": window["end"],
                    "reverseComplement": window["reverseComplement"],
                }
                if window["column"] is not None:
                    record["presentation"]["gridColumn"] = window["column"]


def _remove_schema6_record_fields(payload: dict[str, Any], schema: int) -> None:
    _windows_as_region(payload, schema)
    if schema < 9:
        payload["diagramOptions"].pop("featureOverrides", None)
    if schema < 7:
        payload["diagramOptions"].pop("featurePlacements", None)
        for record in payload["records"]:
            record.pop("display", None)
    if schema < 6:
        for record in payload["records"]:
            record.pop("cardinality", None)


def _standard_collinearity_payload(
    *,
    min_anchors: int = 1,
    max_gene_gap: int = 0,
    max_diagonal_drift: int = 0,
    max_conflicts: int = 0,
    max_paralog_links: int = 9,
) -> dict[str, Any]:
    return {
        "kind": "standard",
        "parameters": {
            "minAnchors": min_anchors,
            "maxGeneGap": max_gene_gap,
            "blockMergeGap": 50,
            "singletonMergeGap": 25,
            "maxDiagonalDrift": max_diagonal_drift,
            "maxConflictsInMergeGap": max_conflicts,
            "maxParalogLinksPerOrthogroup": max_paralog_links,
            "gapPenalty": 1.0,
            "nearbyDuplicateWindow": 0,
            "scoreMode": "constant",
            "constantAnchorScore": 50.0,
            "minBlockScore": None,
            "blockEvalue": None,
        },
    }


def _table() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "feature_type": ["CDS", "tRNA"],
            "caption": ["coding sequence", "transfer RNA"],
        }
    )


def test_canonical_text_tables_keep_empty_and_na_like_cells(tmp_path: Path) -> None:
    # The styling tables are text: an empty label text and a cell that reads
    # "NA" or "nan" must come back as the text they were saved with, not as
    # missing values (OV-138). The numeric depth table keeps its dtypes.
    label_table = pd.DataFrame(
        {
            "record_id": ["NC_1", "NC_1", "NC_1"],
            "feature_type": ["CDS", "CDS", "CDS"],
            "qualifier": ["hash", "gene", "gene"],
            "value": ["^f1$", "^NA$", "^nan$"],
            "label_text": ["", "NA", "nan"],
        }
    )
    depth_table = pd.DataFrame({"record_id": ["NC_1"], "position": [1], "depth": [2.5]})
    request = LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(_source_file(tmp_path / "a.gbk"))),),
        options=LinearDiagramOptions(
            label_override_table=label_table,
            colors=ColorOptions(color_table=label_table.copy()),
            depth_tracks=(DepthTrackInput(source=depth_table, label="Coverage"),),
        ),
    )
    encoded = encode_canonical_request(request)
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "materialized"),
        output_directory=tmp_path / "out",
    )

    assert isinstance(decoded, LinearDiagramRequest)
    pd.testing.assert_frame_equal(decoded.options.label_override_table, label_table)
    pd.testing.assert_frame_equal(decoded.options.colors.color_table, label_table)
    assert decoded.options.depth_tracks is not None
    decoded_depth = decoded.options.depth_tracks[0].source
    assert isinstance(decoded_depth, pd.DataFrame)
    assert decoded_depth["position"].dtype.kind == "i"
    assert decoded_depth["depth"].dtype.kind == "f"
    assert encode_canonical_request(decoded).payload == encoded.payload


def test_schema6_round_trips_circular_batch_grouping_and_outputs(
    tmp_path: Path,
) -> None:
    sources = (
        _source_file(tmp_path / "a.gbk"),
        _source_file(tmp_path / "b.gbk"),
    )
    encoded = encode_canonical_request(
        CircularBatchRequest(
            records=tuple(
                RecordInput(source=GenBankInputSource(source))
                for source in sources
            ),
            outputs=(
                RenderOutputRequest(output_prefix="same-id"),
                RenderOutputRequest(output_prefix="same-id_2"),
            ),
        )
    )

    assert encoded.payload["schema"] == CANONICAL_REQUEST_SCHEMA
    assert encoded.payload["grouping"] == "batch"
    assert [item["prefix"] for item in encoded.payload["output"]] == [
        "same-id",
        "same-id_2",
    ]

    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
        output_directory=tmp_path / "output",
    )

    assert isinstance(decoded, CircularBatchRequest)
    assert decoded.grouping == "batch"
    assert [item.output_prefix for item in decoded.outputs] == [
        "same-id",
        "same-id_2",
    ]


def test_schema6_round_trips_unresolved_record_cardinality_and_row(
    tmp_path: Path,
) -> None:
    source = _source_file(tmp_path / "multi-record.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(
                RecordInput(
                    source=GenBankInputSource(source),
                    cardinality=RecordCardinality.ALL,
                    record_key="source-card",
                    presentation=RecordPresentation(grid_row=2),
                ),
            ),
            layout=LinearMultiRecordOptions(),
        )
    )

    assert encoded.payload["schema"] == CANONICAL_REQUEST_SCHEMA
    assert encoded.payload["records"][0]["cardinality"] == "all"
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
        output_directory=tmp_path / "output",
    )
    assert decoded.records[0].cardinality is RecordCardinality.ALL
    assert decoded.records[0].presentation.grid_row == 2


@pytest.mark.parametrize("gap", (None, 24.0, 100.0))
def test_a_linear_record_gap_round_trips_as_auto_or_as_set(tmp_path: Path, gap: float | None) -> None:
    """OV-3572: schema 10 writes the Auto record gap as null and a set one as its number; schemas up to 9 stored the
    gap the figure drew, read as set, and never null."""

    source = _source_file(tmp_path / "multi-record.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(source), cardinality=RecordCardinality.ALL,
                                 presentation=RecordPresentation(grid_row=1)),),
            layout=LinearMultiRecordOptions(record_gap_px=gap),
        )
    )
    assert encoded.payload["layout"]["recordGapPx"] == gap
    resources = _materialize_resources(encoded, tmp_path / "resources")
    for schema in (CANONICAL_REQUEST_SCHEMA, 9):
        payload = _payload_for_schema(encoded, schema)
        if gap is None and schema < CANONICAL_REQUEST_SCHEMA:
            with pytest.raises(CanonicalRequestDecodingError, match="recordGapPx must be a finite non-negative"):
                decode_canonical_request(payload, resource_paths=resources, output_directory=tmp_path / "output")
            continue
        decoded = decode_canonical_request(payload, resource_paths=resources, output_directory=tmp_path / "output")
        assert decoded.layout is not None and decoded.layout.record_gap_px == gap, schema


def _similarity_alignment_plan() -> SimilarityAlignmentPlan:
    reference = AlignmentAnchorIdentity(
        record_key="record-a",
        biological_feature_id="feature-a",
        source_feature_index=3,
        stable_feature_svg_id="stable-a",
    )
    target = AlignmentAnchorIdentity(
        record_key="record-b",
        biological_feature_id="feature-b",
        source_feature_index=5,
        stable_feature_svg_id="stable-b",
    )
    return SimilarityAlignmentPlan(
        group_id="og-1",
        reference=reference,
        records=(
            AlignmentRecordDecision(
                record_key="record-a",
                status=AlignmentDecisionStatus.REFERENCE,
                rationale=AlignmentResolutionRationale.REFERENCE,
                anchor=reference,
            ),
            AlignmentRecordDecision(
                record_key="record-b",
                status=AlignmentDecisionStatus.ALIGNED,
                rationale=AlignmentResolutionRationale.ONLY_USABLE_CANDIDATE,
                anchor=target,
            ),
        ),
    )


def _aligned_linear_request(tmp_path: Path) -> LinearDiagramRequest:
    return LinearDiagramRequest(
        records=(
            RecordInput(
                source=GenBankInputSource(_source_file(tmp_path / "a.gbk")),
                record_key="record-a",
            ),
            RecordInput(
                source=GenBankInputSource(_source_file(tmp_path / "b.gbk")),
                record_key="record-b",
            ),
        ),
        layout=LinearMultiRecordOptions(
            record_translations=(
                LinearRecordTranslation("record-a", 4.5, -2),
                LinearRecordTranslation("record-b", -8, 3.25),
            )
        ),
        similarity_alignment=_similarity_alignment_plan(),
    )


def test_schema8_round_trips_typed_similarity_alignment_and_translations(
    tmp_path: Path,
) -> None:
    encoded = encode_canonical_request(_aligned_linear_request(tmp_path))

    assert encoded.payload["schema"] == CANONICAL_REQUEST_SCHEMA
    assert encoded.payload["layout"]["recordTranslations"] == [
        {"recordKey": "record-a", "x": 4.5, "y": -2.0},
        {"recordKey": "record-b", "x": -8.0, "y": 3.25},
    ]
    alignment = encoded.payload["layout"]["similarityAlignment"]
    assert alignment["schema"] == 2
    assert "mode" not in alignment
    assert alignment["groupId"] == "og-1"
    assert set(alignment["records"][1]) == {"recordKey", "status", "rationale", "anchor"}
    assert "alignOrthogroupFeature" not in json.dumps(encoded.payload)

    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
        output_directory=tmp_path / "output",
    )
    assert isinstance(decoded, LinearDiagramRequest)
    assert decoded.layout == _aligned_linear_request(tmp_path).layout
    assert decoded.similarity_alignment == _similarity_alignment_plan()


def test_schema8_round_trips_record_presentation_with_orientation_free_plan(
    tmp_path: Path,
) -> None:
    base = _aligned_linear_request(tmp_path)
    request = replace(base, records=(
        base.records[0],
        replace(base.records[1], presentation=RecordPresentation(reverse_complement=True)),
    ))
    encoded = encode_canonical_request(request)
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
        output_directory=tmp_path / "output",
    )
    assert decoded.similarity_alignment == request.similarity_alignment
    assert decoded.records[1].presentation.reverse_complement is True
    assert set(encoded.payload["layout"]["similarityAlignment"]["records"][1]) == {
        "recordKey", "status", "rationale", "anchor"
    }


def test_schema8_accepts_reordered_keyed_alignment_records(tmp_path: Path) -> None:
    encoded = encode_canonical_request(_aligned_linear_request(tmp_path))
    payload = copy.deepcopy(encoded.payload)
    payload["records"].reverse()

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
        output_directory=tmp_path / "output",
    )
    assert [record.record_key for record in decoded.records] == ["record-b", "record-a"]
    assert decoded.similarity_alignment == _similarity_alignment_plan()


@pytest.mark.parametrize(
    ("mutation", "message"),
    (
        (
            lambda layout: layout["recordTranslations"].append(
                {"recordKey": "record-a", "x": 0, "y": 0}
            ),
            "duplicate record keys",
        ),
        (
            lambda layout: layout["recordTranslations"][0].update(x=float("inf")),
            "finite number",
        ),
        (
            lambda layout: layout.update(unexpected=True),
            "Unknown field",
        ),
        (
            lambda layout: layout["similarityAlignment"]["records"][1].update(
                anchor=None
            ),
            "invalid plan combination|inconsistent",
        ),
        (
            lambda layout: layout["similarityAlignment"]["records"][1].update(
                orientationPolicy="preserve"
            ),
            "Unknown field|orientationPolicy",
        ),
        (
            lambda layout: layout["similarityAlignment"]["records"][1].update(
                effectiveReverseComplement=True
            ),
            "Unknown field|effectiveReverseComplement",
        ),
        (
            lambda layout: layout["similarityAlignment"].update(mode="position"),
            "mode",
        ),
        (
            lambda layout: layout["similarityAlignment"].update(schema=1),
            "schema must be 2",
        ),
        (
            lambda layout: layout["similarityAlignment"]["records"].pop(),
            "coverage",
        ),
    ),
)
def test_schema8_rejects_invalid_similarity_layout(
    tmp_path: Path,
    mutation: Any,
    message: str,
) -> None:
    encoded = encode_canonical_request(_aligned_linear_request(tmp_path))
    payload = copy.deepcopy(encoded.payload)
    mutation(payload["layout"])
    with pytest.raises(CanonicalRequestDecodingError, match=message):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
            output_directory=tmp_path / "output",
        )


def test_schema7_decodes_alignment_string_only_as_private_legacy_state(
    tmp_path: Path,
) -> None:
    request = _aligned_linear_request(tmp_path)
    encoded = encode_canonical_request(
        LinearDiagramRequest(records=request.records)
    )
    payload = _payload_for_schema(encoded, 7)
    payload["comparisons"] = [{
        "kind": "generatedProteinComparison",
        "mode": "orthogroup",
        "pairs": [],
        "settings": {
            "collinearityParams": None,
            "collinearityUnitMode": "auto",
            "collinearityAnchorMode": "rbh",
            "collinearitySearchScope": "adjacent",
            "collinearityColorMode": "orientation",
            "losatpBin": "losat",
            "ncbiBlastpBin": None,
            "losatpThreads": None,
            "proteinBlastpMaxHits": 5,
            "proteinBlastpCandidateLimit": None,
            "orthogroupMembershipMode": "anchor_core_v1",
            "orthogroupMemberMaxHits": None,
            "collinearInferOrthogroups": True,
            "collinearMaxParalogLinksPerOrthogroup": 2,
            "alignOrthogroupFeature": "og-legacy",
        },
    }]

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
        output_directory=tmp_path / "output",
    )
    assert isinstance(decoded, LinearDiagramRequest)
    assert not hasattr(decoded.options, "align_orthogroup_feature")
    assert decoded._legacy_similarity_alignment is not None
    assert decoded._legacy_similarity_alignment.target == "og-legacy"
    assert decoded._legacy_similarity_alignment.source_schema == 7
    with pytest.raises(CanonicalRequestEncodingError, match="materialized"):
        encode_canonical_request(decoded)

    malformed = copy.deepcopy(payload)
    malformed["comparisons"][0]["settings"]["alignOrthogroupFeature"] = "  "
    with pytest.raises(CanonicalRequestDecodingError, match="non-empty text"):
        decode_canonical_request(
            malformed,
            resource_paths=_materialize_resources(encoded, tmp_path / "malformed"),
            output_directory=tmp_path / "output",
        )

    ambiguous = copy.deepcopy(payload)
    ambiguous["comparisons"].append(copy.deepcopy(ambiguous["comparisons"][0]))
    with pytest.raises(CanonicalRequestDecodingError, match="Duplicate singleton"):
        decode_canonical_request(
            ambiguous,
            resource_paths=_materialize_resources(encoded, tmp_path / "ambiguous"),
            output_directory=tmp_path / "output",
        )


@pytest.mark.parametrize("schema", (2, 5))
def test_schema5_linear_records_without_selector_or_region_draw_every_record(
    tmp_path: Path, schema: int
) -> None:
    # OV-149: as Web Load promotes them (session-request.js
    # promoteRenderRequestToSchema8), a Linear record without selector and
    # region draws every record of its source; the others draw one record. The
    # per-card rows of layout.multiRecordPositions become each record's gridRow.
    source = _source_file(tmp_path / "record.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(
                RecordInput(source=GenBankInputSource(source)),
                RecordInput(source=GenBankInputSource(source), selector=parse_record_selector("#2")),
                RecordInput(source=GenBankInputSource(source), region=parse_region_spec("#1:1-10")),
            ),
            layout=LinearMultiRecordOptions(multi_record_positions=("#1@2", "#2@1", "#3@1"), record_gap_px=24.0),
        )
    )
    payload = _payload_for_schema(encoded, schema)
    assert all("cardinality" not in record for record in payload["records"])

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
        output_directory=tmp_path / "output",
    )
    assert [record.cardinality for record in decoded.records] == [
        RecordCardinality.ALL, RecordCardinality.EXACTLY_ONE, RecordCardinality.EXACTLY_ONE
    ]
    assert [record.presentation.grid_row for record in decoded.records] == [2, 1, 1]
    assert decoded.layout is not None and decoded.layout.multi_record_positions is None

    circular = encode_canonical_request(
        CircularDiagramRequest(records=(RecordInput(source=GenBankInputSource(source)),))
    )
    decoded_circular = decode_canonical_request(
        _payload_for_schema(circular, schema),
        resource_paths=_materialize_resources(circular, tmp_path / "circular"),
        output_directory=tmp_path / "output",
    )
    assert decoded_circular.records[0].cardinality is RecordCardinality.EXACTLY_ONE


@pytest.mark.parametrize("schema", (3, 4))
def test_branch_only_request_schemas_are_rejected(
    tmp_path: Path,
    schema: int,
) -> None:
    source = _source_file(tmp_path / "record.gbk")
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(source)),),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["schema"] = schema

    with pytest.raises(
        CanonicalRequestDecodingError,
        match=f"Unsupported canonical request schema: {schema}",
    ):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(
                encoded,
                tmp_path / "resources",
            ),
            output_directory=tmp_path / "output",
        )


def test_codec_module_does_not_import_cli_or_legacy_session_owners() -> None:
    source_path = Path(__file__).parents[1] / "gbdraw" / "session_request_codec.py"
    tree = ast.parse(source_path.read_text(encoding="utf-8"))
    imported_modules = {
        node.module
        for node in ast.walk(tree)
        if isinstance(node, ast.ImportFrom) and node.module is not None
    }
    imported_modules.update(
        alias.name
        for node in ast.walk(tree)
        if isinstance(node, ast.Import)
        for alias in node.names
    )

    forbidden_prefixes = (
        "gbdraw.circular",
        "gbdraw.linear",
        "gbdraw.session_io",
        "gbdraw.cli",
    )
    assert not any(
        module == prefix or module.startswith(f"{prefix}.")
        for module in imported_modules
        for prefix in forbidden_prefixes
    )


def test_a_fasta_source_round_trips_in_both_modes(tmp_path: Path) -> None:
    """A FASTA given without GFF3 is the record source kind ``fasta`` (PD-OI-068 rev 2)."""

    fasta = _source_file(tmp_path / "two.fasta", ">first\nACGT\n>second\nGGCC\n")
    for request_type in (CircularDiagramRequest, LinearDiagramRequest):
        request = request_type(
            records=(RecordInput(source=FastaInputSource(fasta)),),
            output=RenderOutputRequest(output_directory=tmp_path, output_prefix="out"),
        )
        encoded = encode_canonical_request(request)
        source = encoded.payload["records"][0]["source"]
        assert source == {"kind": "fasta", "fastaResourceId": source["fastaResourceId"]}
        (resource,) = encoded.resources
        assert (resource.resource_id, resource.kind) == (source["fastaResourceId"], "fasta")
        decoded = decode_canonical_request(
            json.loads(json.dumps(encoded.payload)),
            resource_paths={resource.resource_id: fasta},
            output_directory=tmp_path,
        )
        assert decoded.records[0].source == FastaInputSource(fasta)
        assert encode_canonical_request(decoded).payload == encoded.payload


_DENSITY_TRACKS = (
    FeatureDensityTrack("genes", FeatureQuery("gene")),
    FeatureDensityTrack(
        "long", FeatureQuery("CDS", qualifier="product", value="kinase", min_length=20, max_length=5000),
        metric="coverage", style="histogram", window=500, step=250, color="#d08a3a", caption="Long kinases",
    ),
)


def test_feature_density_tracks_round_trip_in_both_modes(tmp_path: Path) -> None:
    gbk = _source_file(tmp_path / "a.gbk")
    for request_type, options_type in ((CircularDiagramRequest, CircularDiagramOptions),
                                       (LinearDiagramRequest, LinearDiagramOptions)):
        request = request_type(
            records=(RecordInput(source=GenBankInputSource(gbk)),),
            options=options_type(feature_density_tracks=_DENSITY_TRACKS),
            output=RenderOutputRequest(output_directory=tmp_path, output_prefix="out"),
        )
        encoded = encode_canonical_request(request)
        tracks = encoded.payload["diagramOptions"]["featureDensityTracks"]
        assert tracks[1] == {
            "id": "long",
            "query": {"featureType": "CDS", "qualifier": "product", "value": "kinase", "minLength": 20,
                      "maxLength": 5000},
            "metric": "coverage",
            "style": "histogram",
            "window": 500,
            "step": 250,
            "color": "#d08a3a",
            "caption": "Long kinases",
            "empty": "draw",
        }
        resource_paths = {resource.resource_id: gbk for resource in encoded.resources}
        decoded = decode_canonical_request(
            json.loads(json.dumps(encoded.payload)), resource_paths=resource_paths, output_directory=tmp_path
        )
        assert decoded.options.feature_density_tracks == _DENSITY_TRACKS
        assert encode_canonical_request(decoded).payload == encoded.payload

        bad = copy.deepcopy(encoded.payload)
        bad["diagramOptions"]["featureDensityTracks"][0]["metric"] = "sum"
        with pytest.raises(CanonicalRequestDecodingError, match="metric must be one of"):
            decode_canonical_request(bad, resource_paths=resource_paths, output_directory=tmp_path)


def test_a_one_circle_layout_is_stored_and_read_back(tmp_path: Path) -> None:
    """A Circular request that draws its records on one circle stores the circle's settings and reads them back;
    a grid stores none of them."""

    layout = CircularMultiRecordOptions(
        record_layout="one_circle", one_circle_gap_degrees=0.5, one_circle_min_length=2_000, one_circle_record_band=False
    )
    record = RecordInput(
        source=GenBankInputSource(_source_file(tmp_path / "source.gbk")),
        selector=parse_record_selector("record-a"),
        presentation=RecordPresentation(grid_row=1, grid_column=1),
    )
    request = CircularDiagramRequest(records=(record,), layout=layout)
    encoded = encode_canonical_request(request)
    stored = encoded.payload["layout"]
    assert {key: stored[key] for key in ("recordLayout", "oneCircleGapDegrees", "oneCircleMinLength",
                                         "oneCircleRecordBand")} == {
        "recordLayout": "one_circle", "oneCircleGapDegrees": 0.5, "oneCircleMinLength": 2_000,
        "oneCircleRecordBand": False,
    }
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "materialized"),
        output_directory=tmp_path / "output",
    )
    assert isinstance(decoded, CircularDiagramRequest) and decoded.layout == layout
    grid = encode_canonical_request(CircularDiagramRequest(records=(record,), layout=CircularMultiRecordOptions()))
    assert "recordLayout" not in grid.payload["layout"]
    # Before request schema 10 a layout had no circle settings, so a schema 9 request that names them is refused.
    with pytest.raises(CanonicalRequestDecodingError, match="recordLayout"):
        decode_canonical_request(
            _payload_for_schema(encoded, 9),
            resource_paths=_materialize_resources(encoded, tmp_path / "materialized-9"),
            output_directory=tmp_path / "output",
        )


def test_circular_request_payload_round_trip_uses_stable_resources(tmp_path: Path) -> None:
    gbk = _source_file(tmp_path / "source-a.gbk")
    gff = _source_file(tmp_path / "source-b.gff3")
    fasta = _source_file(tmp_path / "source-b.fna")
    table = _table()
    request = CircularDiagramRequest(
        records=(
            RecordInput(
                source=GenBankInputSource(gbk),
                selector=parse_record_selector("record-a"),
                presentation=RecordPresentation(
                    label="Record A", grid_row=1, grid_column=1
                ),
            ),
            RecordInput(
                source=GffFastaInputSource(gff, fasta),
                region=parse_region_spec("1-100:rc"),
                presentation=RecordPresentation(
                    subtitle="annotation", grid_row=1, grid_column=2
                ),
            ),
        ),
        options=CircularDiagramOptions(
            colors=ColorOptions(
                color_table=table,
                default_colors_palette="soft",
            ),
            tracks=CircularTrackOptions(
                circular_track_slots=(
                    CircularTrackSlot(
                        id="features",
                        renderer="features",
                        radius=ScalarSpec(0.8),
                    ),
                ),
                circular_track_axis_index=0,
            ),
            selected_features_set=("CDS", "tRNA"),
            feature_visibility_table=table,
            depth_track_tables=((table, None), (None, table)),
            conservation_dataframes=(table,),
            conservation_reference="query",
            species="Example species",
            evalue=1e-10,
            output=CircularOutputOptions(
                legend="left",
                plot_title_position="top",
            ),
        ),
        layout=CircularMultiRecordOptions(
            multi_record_size_mode="auto",
            multi_record_min_radius_ratio=0.6,
            multi_record_column_gap_ratio=0.2,
            multi_record_row_gap_ratio=0.1,
        ),
        output=RenderOutputRequest(
            output_prefix="canonical-circular",
            output_directory=tmp_path / "untrusted-output",
            formats=("svg", "interactive_svg"),
            overwrite=True,
            interactive_metadata_policy="required",
        ),
    )

    encoded = encode_canonical_request(request)

    assert encoded.payload["schema"] == CANONICAL_REQUEST_SCHEMA
    assert encoded.payload["mode"] == "circular"
    assert encoded.payload["comparisons"] == []
    assert encoded.payload["records"][0]["source"] == {
        "kind": "genbank",
        "resourceId": "record-1-genbank",
    }
    serialized = json.dumps(encoded.payload)
    assert str(tmp_path) not in serialized
    assert "outputDirectory" not in encoded.payload["output"]
    assert encoded.payload["output"]["prefix"] == "canonical-circular"
    assert encoded.payload["output"]["overwrite"] is False
    assert encoded.payload["diagramOptions"]["output"] == {
        "legend": "left",
        "plotTitlePosition": "top",
    }

    resource_paths = _materialize_resources(encoded, tmp_path / "materialized")
    replay_directory = tmp_path / "replay-output"
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=resource_paths,
        output_directory=replay_directory,
    )

    assert isinstance(decoded, CircularDiagramRequest)
    assert decoded.output.output_directory == replay_directory
    assert isinstance(decoded.options.feature_visibility_table, pd.DataFrame)
    assert isinstance(decoded.options.tracks.circular_track_slots[0], CircularTrackSlot)
    assert decoded.options.tracks.circular_track_slots[0].radius == ScalarSpec(0.8)
    assert decoded.options.output == CircularOutputOptions(
        legend="left",
        plot_title_position="top",
    )
    assert decoded.output.output_prefix == "canonical-circular"
    assert decoded.output.overwrite is False
    assert decoded.records[1].windows == (RecordWindow(1, 100, True),)
    assert encode_canonical_request(decoded).payload == encoded.payload

    legacy_unsafe_payload = copy.deepcopy(encoded.payload)
    legacy_unsafe_payload["output"]["overwrite"] = True
    legacy_unsafe = decode_canonical_request(
        legacy_unsafe_payload,
        resource_paths=resource_paths,
        output_directory=replay_directory,
    )
    assert legacy_unsafe.output.overwrite is False


@pytest.mark.parametrize("schema", sorted(SUPPORTED_CANONICAL_REQUEST_SCHEMAS))
@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_supported_schemas_restore_mode_specific_nested_option_types(
    tmp_path: Path,
    schema: int,
    mode: str,
) -> None:
    source = _source_file(tmp_path / f"{mode}-{schema}.gbk")
    record = RecordInput(source=GenBankInputSource(source))
    if mode == "circular":
        request = CircularDiagramRequest(
            records=(record,),
            options=CircularDiagramOptions(
                tracks=CircularTrackOptions(center_reserved_radius=12),
                output=CircularOutputOptions(
                    legend="left",
                    plot_title_position="top",
                ),
            ),
            layout=CircularMultiRecordOptions(
                multi_record_positions=("#1@1",),
            ),
        )
    else:
        request = LinearDiagramRequest(
            records=(record,),
            options=LinearDiagramOptions(
                tracks=LinearTrackOptions(),
                output=LinearOutputOptions(
                    legend="left",
                    plot_title_position="top",
                ),
            ),
        )
    encoded = encode_canonical_request(request)

    decoded = decode_canonical_request(
        _payload_for_schema(encoded, schema),
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / f"materialized-{mode}-{schema}",
        ),
        output_directory=tmp_path / f"output-{mode}-{schema}",
    )

    if mode == "circular":
        assert isinstance(decoded, CircularDiagramRequest)
        assert isinstance(decoded.options.tracks, CircularTrackOptions)
        assert isinstance(decoded.options.output, CircularOutputOptions)
        assert decoded.layout is not None
        assert decoded.layout.multi_record_positions == ("#1@1",)
    else:
        assert isinstance(decoded, LinearDiagramRequest)
        assert isinstance(decoded.options.tracks, LinearTrackOptions)
        assert isinstance(decoded.options.output, LinearOutputOptions)


@pytest.mark.parametrize("schema", sorted(SUPPORTED_CANONICAL_REQUEST_SCHEMAS))
@pytest.mark.parametrize(
    ("mode", "field_name", "default_value"),
    [
        ("circular", "depthTrackHeights", None),
        ("linear", "conservationReference", "auto"),
    ],
)
def test_supported_schemas_ignore_wrong_mode_shared_defaults(
    tmp_path: Path,
    schema: int,
    mode: str,
    field_name: str,
    default_value: object,
) -> None:
    source = _source_file(tmp_path / f"{mode}-{schema}.gbk")
    record = RecordInput(source=GenBankInputSource(source))
    request = (
        CircularDiagramRequest(records=(record,))
        if mode == "circular"
        else LinearDiagramRequest(records=(record,))
    )
    encoded = encode_canonical_request(request)
    payload = _payload_for_schema(encoded, schema)
    payload["diagramOptions"][field_name] = default_value

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / f"materialized-{mode}-{schema}",
        ),
        output_directory=tmp_path / f"output-{mode}-{schema}",
    )

    assert isinstance(
        decoded,
        CircularDiagramRequest if mode == "circular" else LinearDiagramRequest,
    )


@pytest.mark.parametrize(
    ("mode", "field_name", "value"),
    [
        ("circular", "depthTrackHeights", [20]),
        ("linear", "conservationReference", "query"),
    ],
)
def test_current_schema_rejects_nondefault_wrong_mode_shared_options(
    tmp_path: Path,
    mode: str,
    field_name: str,
    value: object,
) -> None:
    source = _source_file(tmp_path / f"{mode}.gbk")
    record = RecordInput(source=GenBankInputSource(source))
    request = (
        CircularDiagramRequest(records=(record,))
        if mode == "circular"
        else LinearDiagramRequest(records=(record,))
    )
    encoded = encode_canonical_request(request)
    payload = copy.deepcopy(encoded.payload)
    payload["diagramOptions"][field_name] = value

    with pytest.raises(CanonicalRequestDecodingError, match=field_name):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(
                encoded,
                tmp_path / f"materialized-{mode}",
            ),
            output_directory=tmp_path / f"output-{mode}",
        )


@pytest.mark.parametrize(
    ("mode", "field_name", "value", "message"),
    [
        ("circular", "linearTrackAxisIndex", 0, "Linear track values"),
        ("linear", "centerReservedRadius", 10, "Circular track values"),
    ],
)
def test_current_schema_rejects_populated_wrong_mode_track_fields(
    tmp_path: Path,
    mode: str,
    field_name: str,
    value: object,
    message: str,
) -> None:
    source = _source_file(tmp_path / f"{mode}.gbk")
    record = RecordInput(source=GenBankInputSource(source))
    request = (
        CircularDiagramRequest(
            records=(record,),
            options=CircularDiagramOptions(tracks=CircularTrackOptions()),
        )
        if mode == "circular"
        else LinearDiagramRequest(
            records=(record,),
            options=LinearDiagramOptions(tracks=LinearTrackOptions()),
        )
    )
    encoded = encode_canonical_request(request)
    payload = copy.deepcopy(encoded.payload)
    payload["diagramOptions"]["tracks"][field_name] = value

    with pytest.raises(CanonicalRequestDecodingError, match=message):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(
                encoded,
                tmp_path / f"materialized-{mode}",
            ),
            output_directory=tmp_path / f"output-{mode}",
        )


def test_linear_comparison_kinds_and_payload_round_trip(tmp_path: Path) -> None:
    gbk_a = _source_file(tmp_path / "a.gbk")
    gbk_b = _source_file(tmp_path / "b.gbk")
    nucleotide = _source_file(
        tmp_path / "nucleotide.tsv",
        "record-a\trecord-b\t90\t30\t0\t0\t10\t40\t20\t50\t1e-20\t100\n",
    )
    protein_table = _table()
    member = OrthogroupMember(
        orthogroup_id="OG1",
        protein_id="protein-a",
        record_index=0,
        feature_index=1,
        record_id="record-a",
        label="Protein A",
        start=10,
        end=40,
        strand=1,
        feature_svg_id="feature-a",
        source_protein_id="source-a",
    )
    orthogroups = OrthogroupResult(
        orthogroups={"OG1": [member]},
        member_by_protein_id={"protein-a": member},
        names_by_orthogroup_id={"OG1": "Example group"},
    )
    anchor = CollinearityAnchor(
        query_protein_id="protein-a",
        subject_protein_id="protein-b",
        query_record_index=0,
        subject_record_index=1,
        query_order=0,
        subject_order=1,
        query_start=10,
        query_end=40,
        subject_start=20,
        subject_end=50,
        identity=91.5,
        evalue=1e-20,
        bitscore=100.0,
        alignment_length=30,
        query_feature_svg_id="feature-a",
        subject_feature_svg_id="feature-b",
        source="precomputed",
        query_unit_id="unit-a",
        subject_unit_id="unit-b",
        query_unit_kind="cds",
        subject_unit_kind="cds",
        query_locus_id=None,
        subject_locus_id=None,
        query_display_name="Protein A",
        subject_display_name="Protein B",
    )
    collinearity = CollinearityResult(
        blocks=(
            CollinearityBlock(
                block_id="block-1",
                query_record_index=0,
                subject_record_index=1,
                orientation="plus",
                score=100.0,
                anchors=(anchor,),
            ),
        ),
        orthogroups=orthogroups,
    )
    request = LinearDiagramRequest(
        records=(
            RecordInput(source=GenBankInputSource(gbk_a)),
            RecordInput(source=GenBankInputSource(gbk_b)),
        ),
        options=LinearDiagramOptions(
            blast_files=(str(nucleotide),),
            protein_comparisons=(protein_table,),
            orthogroups=orthogroups,
            losat_search=LosatSearchOptions(
                program="losatp",
                losatp_mode="collinear",
                runtime=LosatRuntimeOptions(threads=2),
            ),
            pairwise_match_style="curve",
            collinearity_blocks=collinearity,
            collinearity_params=LosslessCollinearityParameters(
                min_anchors=2,
                max_unit_gap=3,
            ),
            collinearity_unit_mode="locus",
            collinearity_search_scope="all",
            output=LinearOutputOptions(
                legend="bottom",
                plot_title_position="bottom",
            ),
        ),
        output=RenderOutputRequest(output_prefix="canonical-linear"),
    )

    encoded = encode_canonical_request(request)

    assert [item["kind"] for item in encoded.payload["comparisons"]] == [
        "nucleotideBlast",
        "precomputedProteinComparison",
        "orthogroupResult",
        "collinearityResult",
        "generatedProteinComparison",
    ]
    assert "blastFiles" not in encoded.payload["diagramOptions"]
    assert "proteinBlastpMode" not in encoded.payload["diagramOptions"]
    assert encoded.payload["output"]["prefix"] == "canonical-linear"
    assert encoded.payload["diagramOptions"]["output"] == {
        "legend": "bottom",
        "plotTitlePosition": "bottom",
    }
    generated_pipeline = next(
        item
        for item in encoded.payload["comparisons"]
        if item["kind"] == "generatedProteinComparison"
    )
    assert generated_pipeline["settings"]["collinearityParams"]["kind"] == "lossless"

    resource_paths = _materialize_resources(encoded, tmp_path / "materialized")
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=resource_paths,
        output_directory=tmp_path / "replay",
    )

    assert isinstance(decoded, LinearDiagramRequest)
    assert decoded.options.blast_files is None
    assert decoded.options.protein_comparisons is None
    assert [(c.query_record_index, c.subject_record_index)
            for c in decoded.options.linear_comparisons] == [(0, 1), (0, 1)]
    pd.testing.assert_frame_equal(decoded.options.linear_comparisons[1].matches, protein_table)
    from gbdraw.analysis.protein_colinearity import materialize_ortholog_paths
    assert materialize_ortholog_paths(decoded.options.orthogroups) == orthogroups
    from dataclasses import replace
    assert replace(decoded.options.collinearity_blocks,
        orthogroups=materialize_ortholog_paths(decoded.options.collinearity_blocks.orthogroups)) == collinearity
    assert decoded.options.collinearity_params == request.options.collinearity_params
    assert decoded.options.output == request.options.output
    assert decoded.output.output_prefix == "canonical-linear"
    canonical = encode_canonical_request(decoded)
    assert encode_canonical_request(decode_canonical_request(
        canonical.payload,
        resource_paths=_materialize_resources(canonical, tmp_path / "canonical"),
        output_directory=tmp_path / "replay-again",
    )).payload == canonical.payload


def test_decoded_comparisons_re_encode_with_their_kind_and_bytes(tmp_path: Path) -> None:
    # PR3-B2: a decoded nucleotideBlast item was re-encoded as a
    # precomputedProteinComparison canonical TSV.
    nucleotide_bytes = b"record-a\trecord-b\t90.000\t30\t0\t0\t10\t40\t20\t50\t1e-20\t100\r\n"
    nucleotide = tmp_path / "nucleotide.tsv"
    nucleotide.write_bytes(nucleotide_bytes)
    request = LinearDiagramRequest(
        records=(
            RecordInput(source=GenBankInputSource(_source_file(tmp_path / "a.gbk"))),
            RecordInput(source=GenBankInputSource(_source_file(tmp_path / "b.gbk"))),
        ),
        options=LinearDiagramOptions(blast_files=(str(nucleotide),), protein_comparisons=(_table(),)),
        output=RenderOutputRequest(output_prefix="canonical-linear"),
    )
    encoded = encode_canonical_request(request)
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "materialized"),
        output_directory=tmp_path / "replay",
    )
    canonical = encode_canonical_request(decoded)

    def comparisons(value: EncodedCanonicalRequest) -> list[tuple[str, int, int, bytes]]:
        paths = _materialize_resources(value, tmp_path / f"read-{id(value)}")
        return [
            (item["kind"], item["queryRecordIndex"], item["subjectRecordIndex"],
             paths[item["resourceId"]].read_bytes())
            for item in value.payload["comparisons"]
        ]

    assert [kind for kind, *_ in comparisons(canonical)] == [
        "nucleotideBlast", "precomputedProteinComparison",
    ]
    assert comparisons(canonical) == comparisons(encoded)
    assert comparisons(canonical)[0][3] == nucleotide_bytes


def test_canonical_table_encoder_writes_the_one_tsv_form(tmp_path: Path) -> None:
    # D-66: the request tables and the Web protein comparison tables share one
    # encoder, so an equal frame gives equal bytes on every surface (OV-1049).
    frame = pd.DataFrame(
        {
            "query": ["a\tb", 'say "x"', "\u03b2-lactamase"],
            "hit": [283, 100, 7],
            "bitscore": [283.0, 1.0, 0.5],
            "evalue": [1.38e-92, 1e-05, float("nan")],
            "rbh": [True, False, True],
            "note": ["", None, "kept"],
        }
    )

    assert encode_canonical_table(frame) == (
        "query\thit\tbitscore\tevalue\trbh\tnote\n"
        '"a\tb"\t283\t283.0\t1.38e-92\tTrue\t\n'
        '"say ""x"""\t100\t1.0\t1e-05\tFalse\t\n'
        "\u03b2-lactamase\t7\t0.5\t\tTrue\tkept\n"
    )
    assert encode_canonical_table(frame.iloc[0:0]) == "query\thit\tbitscore\tevalue\trbh\tnote\n"

    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(
                RecordInput(source=GenBankInputSource(_source_file(tmp_path / "a.gbk"))),
                RecordInput(source=GenBankInputSource(_source_file(tmp_path / "b.gbk"))),
            ),
            options=LinearDiagramOptions(protein_comparisons=(frame,)),
            output=RenderOutputRequest(output_prefix="canonical-linear"),
        )
    )
    (comparison,) = encoded.payload["comparisons"]
    (resource,) = (
        item for item in encoded.resources if item.resource_id == comparison["resourceId"]
    )
    assert resource.content == encode_canonical_table(frame).encode("utf-8")

    with pytest.raises(CanonicalRequestEncodingError, match="^comparison must be a pandas DataFrame.$"):
        encode_canonical_table([{"query": "a"}], name="comparison")
    with pytest.raises(CanonicalRequestEncodingError, match="'comparison' must have at least one column"):
        encode_canonical_table(pd.DataFrame(), name="comparison")


@pytest.mark.parametrize("schema", (1, 2))
def test_supported_schemas_privately_migrate_standard_collinearity_parameters(
    tmp_path: Path,
    schema: int,
) -> None:
    source = _source_file(tmp_path / f"standard-{schema}.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(source)),),
            options=LinearDiagramOptions(
                losat_search=LosatSearchOptions(
                    program="losatp",
                    losatp_mode="collinear",
                )
            ),
        )
    )
    payload = _payload_for_schema(encoded, schema)
    pipeline = next(
        item
        for item in payload["comparisons"]
        if item["kind"] == "generatedProteinComparison"
    )
    if schema == 1:
        pipeline.pop("pairs")
    pipeline["settings"]["collinearityParams"] = _standard_collinearity_payload(
        min_anchors=3,
        max_gene_gap=7,
        max_diagonal_drift=4,
        max_conflicts=2,
    )

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / f"standard-{schema}-resources",
        ),
        output_directory=tmp_path / f"standard-{schema}-output",
    )

    assert decoded.options.collinearity_params == LosslessCollinearityParameters(
        min_anchors=3,
        max_unit_gap=7,
        max_diagonal_drift=4,
        max_conflicts=2,
        merge_orientation="strand",
    )
    assert decoded.options.collinear_max_paralog_links_per_orthogroup == 9
    latest_pipeline = next(
        item
        for item in encode_canonical_request(decoded).payload["comparisons"]
        if item["kind"] == "generatedProteinComparison"
    )
    assert latest_pipeline["settings"]["collinearityParams"]["kind"] == "lossless"


def test_standard_collinearity_embedded_max_paralog_does_not_override_explicit_setting(
    tmp_path: Path,
) -> None:
    source = _source_file(tmp_path / "standard-explicit.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(source)),),
            options=LinearDiagramOptions(
                losat_search=LosatSearchOptions(
                    program="losatp",
                    losatp_mode="collinear",
                ),
                collinear_max_paralog_links_per_orthogroup=5,
            ),
        )
    )
    payload = _payload_for_schema(encoded, 2)
    pipeline = next(
        item
        for item in payload["comparisons"]
        if item["kind"] == "generatedProteinComparison"
    )
    pipeline["settings"]["collinearityParams"] = _standard_collinearity_payload()

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / "standard-explicit-resources",
        ),
        output_directory=tmp_path / "standard-explicit-output",
    )

    assert decoded.options.collinear_max_paralog_links_per_orthogroup == 5


def test_standard_collinearity_embedded_max_paralog_is_inert_in_orthogroup_mode(
    tmp_path: Path,
) -> None:
    source = _source_file(tmp_path / "standard-orthogroup.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(source)),),
            options=LinearDiagramOptions(
                losat_search=LosatSearchOptions(
                    program="losatp",
                    losatp_mode="similarity_groups",
                )
            ),
        )
    )
    payload = _payload_for_schema(encoded, 2)
    pipeline = next(
        item
        for item in payload["comparisons"]
        if item["kind"] == "generatedProteinComparison"
    )
    pipeline["settings"]["collinearityParams"] = _standard_collinearity_payload()

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / "standard-orthogroup-resources",
        ),
        output_directory=tmp_path / "standard-orthogroup-output",
    )

    assert decoded.options.collinear_max_paralog_links_per_orthogroup == 2


def test_current_schema_rejects_standard_collinearity_parameters(
    tmp_path: Path,
) -> None:
    source = _source_file(tmp_path / "current-standard.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(source)),),
            options=LinearDiagramOptions(
                losat_search=LosatSearchOptions(
                    program="losatp",
                    losatp_mode="collinear",
                )
            ),
        )
    )
    pipeline = next(
        item
        for item in encoded.payload["comparisons"]
        if item["kind"] == "generatedProteinComparison"
    )
    pipeline["settings"]["collinearityParams"] = _standard_collinearity_payload()

    with pytest.raises(
        CanonicalRequestDecodingError,
        match="Unsupported collinearity parameter kind",
    ):
        decode_canonical_request(
            encoded.payload,
            resource_paths=_materialize_resources(
                encoded,
                tmp_path / "current-standard-resources",
            ),
            output_directory=tmp_path / "current-standard-output",
        )


def test_schema2_nested_output_prefix_is_required_but_ignored(
    tmp_path: Path,
) -> None:
    source = _source_file(tmp_path / "record.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(source)),),
            options=LinearDiagramOptions(
                output=LinearOutputOptions(
                    legend="left",
                    plot_title_position="top",
                ),
            ),
            output=RenderOutputRequest(output_prefix="outer-authority"),
        )
    )
    legacy_payload = copy.deepcopy(encoded.payload)
    legacy_payload["schema"] = 2
    _remove_schema6_record_fields(legacy_payload, 2)
    legacy_payload.pop("grouping", None)
    legacy_payload["diagramOptions"]["output"]["outputPrefix"] = "ignored-nested"

    decoded = decode_canonical_request(
        legacy_payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "legacy"),
        output_directory=tmp_path / "output",
    )

    assert decoded.output.output_prefix == "outer-authority"
    assert decoded.options.output == LinearOutputOptions(
        legend="left",
        plot_title_position="top",
    )
    latest = encode_canonical_request(decoded).payload
    assert latest["schema"] == CANONICAL_REQUEST_SCHEMA
    assert latest["output"]["prefix"] == "outer-authority"
    assert "outputPrefix" not in latest["diagramOptions"]["output"]

    missing_legacy_prefix = copy.deepcopy(legacy_payload)
    missing_legacy_prefix["diagramOptions"]["output"].pop("outputPrefix")
    with pytest.raises(CanonicalRequestDecodingError, match="outputPrefix"):
        decode_canonical_request(
            missing_legacy_prefix,
            resource_paths=_materialize_resources(encoded, tmp_path / "missing"),
            output_directory=tmp_path / "output-missing",
        )


def test_current_schema_rejects_legacy_nested_output_prefix(tmp_path: Path) -> None:
    source = _source_file(tmp_path / "record.gbk")
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(source)),),
            options=CircularDiagramOptions(
                output=CircularOutputOptions(legend="none")
            ),
            output=RenderOutputRequest(output_prefix="outer-authority"),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["diagramOptions"]["output"]["outputPrefix"] = "stale"

    with pytest.raises(CanonicalRequestDecodingError, match="outputPrefix"):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(encoded, tmp_path / "materialized"),
            output_directory=tmp_path / "output",
        )


@pytest.mark.parametrize("schema", [1, 2])
def test_legacy_circular_schemas_migrate_removed_layout_values(
    tmp_path: Path,
    schema: int,
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(
                tracks=CircularTrackOptions(
                    circular_track_slots=(
                        CircularTrackSlot(
                            id="gc_content",
                            renderer="dinucleotide_content",
                        ),
                        "gc_skew:dinucleotide_skew@nt=GC",
                    ),
                ),
            ),
            layout=CircularMultiRecordOptions(multi_record_size_mode="auto"),
        )
    )
    legacy_payload = copy.deepcopy(encoded.payload)
    legacy_payload["schema"] = schema
    _remove_schema6_record_fields(legacy_payload, schema)
    legacy_payload.pop("grouping", None)
    if schema == 1:
        legacy_payload["records"][0].pop("recordKey")
    legacy_payload["layout"]["multiRecordSizeMode"] = "sqrt"
    legacy_slot = legacy_payload["diagramOptions"]["tracks"]["circularTrackSlots"][0]
    legacy_slot["spacing"] = {"value": 4.0, "unit": "px"}
    legacy_payload["diagramOptions"]["tracks"]["circularTrackSlots"][1] = (
        "gc_skew:dinucleotide_skew@nt=GC,spacing=5px,"
        "strict=true,compress=true,reserve=true"
    )

    decoded = decode_canonical_request(
        legacy_payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / f"legacy-circular-{schema}",
        ),
        output_directory=tmp_path / "output",
    )

    assert isinstance(decoded, CircularDiagramRequest)
    assert decoded.layout is not None
    assert decoded.layout.multi_record_size_mode == "auto"
    assert decoded.options.tracks is not None
    decoded_slot = decoded.options.tracks.circular_track_slots[0]
    assert isinstance(decoded_slot, CircularTrackSlot)
    decoded_string_slot = decoded.options.tracks.circular_track_slots[1]
    assert isinstance(decoded_string_slot, CircularTrackSlot)
    normalized_slots = normalize_circular_track_slots(
        [decoded_slot, decoded_string_slot]
    )
    assert normalized_slots[0].legacy_spacing == ScalarSpec(4.0, "px")
    assert normalized_slots[1].legacy_spacing == ScalarSpec(5.0, "px")
    assert "__gbdraw_legacy_spacing" not in decoded_slot.params
    assert "__gbdraw_legacy_spacing" not in decoded_string_slot.params

    latest = encode_canonical_request(decoded).payload
    latest_slot = latest["diagramOptions"]["tracks"]["circularTrackSlots"][0]
    latest_string_slot = latest["diagramOptions"]["tracks"]["circularTrackSlots"][1]
    assert latest["schema"] == CANONICAL_REQUEST_SCHEMA
    assert latest["layout"]["multiRecordSizeMode"] == "auto"
    assert latest_slot["innerGapPx"] == pytest.approx(4.0)
    assert latest_slot["outerGapPx"] == pytest.approx(4.0)
    assert "__gbdraw_legacy_spacing" not in latest_slot["params"]
    assert {"spacing", "strict", "compress", "reserve"}.isdisjoint(latest_slot)
    assert latest_string_slot["innerGapPx"] == pytest.approx(5.0)
    assert latest_string_slot["outerGapPx"] == pytest.approx(5.0)
    assert "__gbdraw_legacy_spacing" not in latest_string_slot["params"]
    assert {"spacing", "strict", "compress", "reserve"}.isdisjoint(
        latest_string_slot
    )


def test_current_circular_writer_uses_only_canonical_layout_fields() -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(
                tracks=CircularTrackOptions(
                    circular_track_slots=(
                        CircularTrackSlot(
                            id="gc_content",
                            renderer="dinucleotide_content",
                            inner_gap_px=4.0,
                            outer_gap_px=6.0,
                        ),
                    ),
                ),
            ),
            layout=CircularMultiRecordOptions(multi_record_size_mode="auto"),
        )
    )

    slot = encoded.payload["diagramOptions"]["tracks"]["circularTrackSlots"][0]
    assert encoded.payload["schema"] == CANONICAL_REQUEST_SCHEMA
    assert encoded.payload["layout"]["multiRecordSizeMode"] == "auto"
    assert slot["innerGapPx"] == pytest.approx(4.0)
    assert slot["outerGapPx"] == pytest.approx(6.0)
    assert {"spacing", "strict", "compress", "reserve"}.isdisjoint(slot)


@pytest.mark.parametrize(
    ("side", "params", "expected_side", "expected_params"),
    [
        (None, {"lane_direction": "split"}, "overlay", {"lane_direction": "split"}),
        (None, {"lane_direction": "Inside"}, "inside", {"lane_direction": "inside"}),
        (None, {"lanes": "outside"}, "outside", {"lane_direction": "outside"}),
        ("overlay", {}, "overlay", {"lane_direction": "split"}),
        ("outside", {"lane_direction": "outside"}, "outside", {"lane_direction": "outside"}),
        # Neither stated: the lane the track type draws it with (Tuck-in: inside).
        (None, {}, "inside", {"lane_direction": "inside"}),
    ],
)
def test_circular_features_slot_states_side_and_lane_together(
    side: str | None,
    params: dict[str, str],
    expected_side: str | None,
    expected_params: dict[str, str],
) -> None:
    # A features row that states its lane or its side is written with both, as the Web writes it, so the
    # request of a command and the Web's request of the same drawing are one request.
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(
                tracks=CircularTrackOptions(
                    circular_track_slots=(
                        CircularTrackSlot(id="features", renderer="features", side=side, params=params),
                    ),
                ),
            ),
        )
    )

    slot = encoded.payload["diagramOptions"]["tracks"]["circularTrackSlots"][0]
    assert (slot["side"], slot["params"]) == (expected_side, expected_params)


@pytest.mark.parametrize(
    ("track_type", "slot_id", "expected"),
    [
        ("middle", "features", ("overlay", "split")),
        ("spreadout", "features", ("outside", "outside")),
        ("tuckin", "features", ("inside", "inside")),
        # Only the track type's own features row takes its lane; another features row is drawn inside.
        ("middle", "genes", ("inside", "inside")),
        ("spreadout", "genes", ("inside", "inside")),
    ],
)
def test_circular_features_slot_without_placement_states_the_lane_its_track_type_draws(
    track_type: str,
    slot_id: str,
    expected: tuple[str, str],
) -> None:
    # A request with no Axis index draws a features row that states neither side nor lane by its track type; the
    # writer states that lane, so Web Load, which reads the stack about an Axis index, draws the same row.
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(
                config_overrides={"canvas.circular.track_type": track_type},
                tracks=CircularTrackOptions(
                    circular_track_slots=(
                        CircularTrackSlot(id=slot_id, renderer="features"),
                        CircularTrackSlot(id="ticks", renderer="ticks"),
                    ),
                ),
            ),
        )
    )

    features = encoded.payload["diagramOptions"]["tracks"]["circularTrackSlots"][0]
    assert (features["side"], features["params"]["lane_direction"]) == expected


def _encoded_circular_slots(
    slots: tuple[str | CircularTrackSlot, ...], *, track_type: str = "tuckin", axis_index: int | None = None
) -> EncodedCanonicalRequest:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    return encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(
                config_overrides={"canvas.circular.track_type": track_type},
                tracks=CircularTrackOptions(circular_track_slots=slots, circular_track_axis_index=axis_index),
            ),
        )
    )


@pytest.mark.parametrize(
    ("track_type", "slots", "axis_index", "expected"),
    [
        ("middle", ("features:features", "ticks:ticks"), None, [("overlay", "split"), ("inside", None)]),
        ("spreadout", ("genes:features", "ticks:ticks"), None, [("inside", "inside"), ("inside", None)]),
        (
            "middle",
            (CircularTrackSlot(id="features", renderer="features"), "ticks:ticks"),
            None,
            [("overlay", "split"), ("inside", None)],
        ),
        ("tuckin", ("features:features@lane_direction=split", "ticks:ticks"), 0, [("overlay", "split"), ("inside", None)]),
    ],
)
def test_circular_slots_given_as_text_state_the_placement_they_are_drawn_with(
    track_type: str,
    slots: tuple[str | CircularTrackSlot, ...],
    axis_index: int | None,
    expected: list[tuple[str, str | None]],
) -> None:
    # The typed and beginner APIs take rows as text; the writer reads them as rows first, so they state their side
    # and lane as rows given as objects do, with and without an Axis index.
    written = _encoded_circular_slots(slots, track_type=track_type, axis_index=axis_index).payload["diagramOptions"][
        "tracks"
    ]["circularTrackSlots"]
    assert [(slot["side"], slot["params"].get("lane_direction")) for slot in written] == expected


def test_circular_slots_given_as_text_replay_to_the_figure_they_draw(tmp_path: Path) -> None:
    from gbdraw import CircularOptions, CircularTrackOptions as BeginnerTrackOptions, draw_circular, read_genbank

    human = Path(__file__).resolve().parents[1] / "gbdraw" / "web" / "tutorial-data" / "human-mitochondrion" / "HmmtDNA.gbk"
    given = ("genes:features", "ticks:ticks", "gc_content:gc_content")
    encoded = _encoded_circular_slots(given, track_type="spreadout")
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
        output_directory=tmp_path / "output",
    )
    assert decoded.options.tracks is not None
    written = tuple(decoded.options.tracks.circular_track_slots)

    def draw(slots: tuple[str | CircularTrackSlot, ...]) -> str:
        return draw_circular(
            read_genbank(str(human)),
            options=CircularOptions(
                config_overrides={"canvas.circular.track_type": "spreadout"},
                tracks=BeginnerTrackOptions(slots=slots),
            ),
        ).to_svg()

    assert all(isinstance(slot, CircularTrackSlot) and slot.side is not None for slot in written)
    assert draw(written) == draw(given)


@pytest.mark.parametrize(
    ("axis_index", "renderers", "expected"),
    [
        # The Axis index gives every row its side; a split features row lies on the Axis.
        (
            0,
            ("features", "gc_content", "ticks"),
            [("overlay", "split"), ("inside", None), ("inside", "label_in_tick_out")],
        ),
        # A ticks row before the features row takes the layout of its place.
        (1, ("ticks", "features"), [("outside", "label_out_tick_in"), ("inside", "inside")]),
        # With no features row a ticks row that names no layout states the default one.
        (0, ("gc_content", "ticks"), [("inside", None), ("inside", "label_out_tick_in")]),
    ],
)
def test_circular_slots_state_the_placement_of_their_axis_index(
    axis_index: int,
    renderers: tuple[str, ...],
    expected: list[tuple[str, str | None]],
) -> None:
    # A request with an Axis index is written with the side of each row and the tick layout it is drawn with, as
    # the Web writes it, so the Session of a command publishes as the Web's request of the same drawing.
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    slots = tuple(
        CircularTrackSlot(
            id=renderer,
            renderer=renderer,
            params={"lane_direction": "split"} if renderer == "features" and axis_index == 0 else {},
        )
        for renderer in renderers
    )
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(
                tracks=CircularTrackOptions(circular_track_slots=slots, circular_track_axis_index=axis_index),
            ),
        )
    )

    written = encoded.payload["diagramOptions"]["tracks"]["circularTrackSlots"]
    assert [
        (slot["side"], slot["params"].get("lane_direction", slot["params"].get("tick_label_layout")))
        for slot in written
    ] == expected


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_spanning_annotation_slot_round_trips_with_to_slot(tmp_path: Path, mode: str) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    params = {
        "set_id": "regions",
        "anchor_slot": "features",
        "to_slot": "gc_content",
        "layer": "underlay",
    }
    request: CircularDiagramRequest | LinearDiagramRequest
    if mode == "circular":
        slots = (
            CircularTrackSlot(id="features", renderer="features"),
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content"),
            CircularTrackSlot(id="regions", renderer="annotations", side="overlay", z=-1, params=params),
        )
        request = CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(tracks=CircularTrackOptions(circular_track_slots=slots)),
        )
    else:
        slots = (
            LinearTrackSlot(id="features", renderer="features", side="overlay"),
            LinearTrackSlot(id="gc_content", renderer="dinucleotide_content", side="below"),
            LinearTrackSlot(id="regions", renderer="annotations", side="overlay", z=-1, params=params),
        )
        request = LinearDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=LinearDiagramOptions(
                tracks=LinearTrackOptions(linear_track_slots=slots, linear_track_axis_index=0)
            ),
        )

    encoded = encode_canonical_request(request)
    payload_slots = encoded.payload["diagramOptions"]["tracks"][f"{mode}TrackSlots"]
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "span"),
        output_directory=tmp_path / "output",
    )
    decoded_slots = getattr(decoded.options.tracks, f"{mode}_track_slots")
    normalize = normalize_circular_track_slots if mode == "circular" else normalize_linear_track_slots

    # With no Axis index a Circular request states the side each row is drawn at.
    written = (
        tuple(circular_track_slots_as_written(circular_track_slots_with_drawn_sides(slots, "tuckin"), None))
        if mode == "circular"
        else slots
    )

    assert payload_slots[2]["params"]["to_slot"] == "gc_content"
    assert decoded_slots == written
    assert normalize(decoded_slots)[2].annotation.to_slot == "gc_content"
    assert encode_canonical_request(decoded).payload == encoded.payload


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_annotation_slot_mark_filter_from_a_spec_is_written_as_a_list(
    tmp_path: Path, mode: str
) -> None:
    """A CLI ``marks=`` filter reaches the Session as the list the Web reads (OV-1298)."""

    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    spec = "regions:annotations@set_id=regions,side=overlay,anchor_slot=features,layer=underlay,marks=highlight|Line,z=-1"
    parsed = parse_circular_track_slot(spec) if mode == "circular" else parse_linear_track_slot(spec)
    # A Python API slot with a text filter and a style override (review F3).
    styled = replace(parsed, params={
        **dict(parsed.params or {}), "marks": "line", "style_override": RegionAnnotationStyle(stroke="#000000"),
    })
    for index, (slot, marks) in enumerate(((parsed, ["highlight", "line"]), (styled, ["line"]))):
        request: CircularDiagramRequest | LinearDiagramRequest
        if mode == "circular":
            assert isinstance(slot, CircularTrackSlot)
            request = CircularDiagramRequest(
                records=(RecordInput(source=InMemoryRecordSource(record)),),
                options=CircularDiagramOptions(tracks=CircularTrackOptions(circular_track_slots=(
                    CircularTrackSlot(id="features", renderer="features"),
                    slot,
                ))),
            )
        else:
            assert isinstance(slot, LinearTrackSlot)
            request = LinearDiagramRequest(
                records=(RecordInput(source=InMemoryRecordSource(record)),),
                options=LinearDiagramOptions(tracks=LinearTrackOptions(
                    linear_track_slots=(
                        LinearTrackSlot(id="features", renderer="features", side="overlay"),
                        slot,
                    ),
                    linear_track_axis_index=0,
                )),
            )

        encoded = encode_canonical_request(request)
        params = encoded.payload["diagramOptions"]["tracks"][f"{mode}TrackSlots"][1]["params"]
        decoded = decode_canonical_request(
            encoded.payload,
            resource_paths=_materialize_resources(encoded, tmp_path / f"marks-{index}"),
            output_directory=tmp_path / "output",
        )

        assert params["marks"] == marks
        assert encode_canonical_request(decoded).payload == encoded.payload


@pytest.mark.parametrize("field", ["width", "radius"])
@pytest.mark.parametrize("value", [float("nan"), float("inf"), -float("inf")])
@pytest.mark.parametrize("typed", [False, True])
def test_current_circular_request_rejects_nonfinite_scalar(
    tmp_path: Path, field: str, value: float, typed: bool
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(tracks=CircularTrackOptions(
                circular_track_slots=(CircularTrackSlot(id="features", renderer="features"),)
            )),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["diagramOptions"]["tracks"]["circularTrackSlots"][0][field] = (
        {"value": value, "unit": "px"} if typed else value
    )
    with pytest.raises(CanonicalRequestDecodingError, match=field):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
            output_directory=tmp_path / "output",
        )


def test_current_schema_rejects_private_circular_track_params(tmp_path: Path) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(
                tracks=CircularTrackOptions(
                    circular_track_slots=(
                        CircularTrackSlot(
                            id="gc_content",
                            renderer="dinucleotide_content",
                        ),
                    ),
                ),
            ),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["diagramOptions"]["tracks"]["circularTrackSlots"][0]["params"][
        "__gbdraw_legacy_spacing"
    ] = "4px"

    with pytest.raises(CanonicalRequestDecodingError, match="private"):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(
                encoded,
                tmp_path / "current-schema-private-slot",
            ),
            output_directory=tmp_path / "output",
        )


def test_legacy_factor_spacing_replays_but_cannot_leak_into_current_schema(
    tmp_path: Path,
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["schema"] = 2
    _remove_schema6_record_fields(payload, 2)
    payload.pop("grouping", None)
    payload["diagramOptions"]["tracks"] = {
        "circularTrackSlots": [
            "gc_content:dinucleotide_content@spacing=0.1"
        ],
        "circularTrackAxisIndex": None,
        "linearTrackSlots": None,
        "linearTrackAxisIndex": None,
        "centerReservedRadius": None,
    }

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / "legacy-factor-slot",
        ),
        output_directory=tmp_path / "output",
    )
    assert decoded.options.tracks is not None
    normalized = normalize_circular_track_slots(
        decoded.options.tracks.circular_track_slots
    )
    assert normalized[0].legacy_spacing == ScalarSpec(0.1, "factor")

    with pytest.raises(
        CanonicalRequestEncodingError,
        match="factor-based Circular spacing",
    ):
        encode_canonical_request(decoded)


def test_schema2_migrates_removed_feature_table_field(
    tmp_path: Path,
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    table = pd.DataFrame(
        [{"record_id": "record", "feature_type": "CDS", "visible": "True"}]
    )
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=LinearDiagramOptions(feature_visibility_table=table),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["schema"] = 2
    _remove_schema6_record_fields(payload, 2)
    payload.pop("grouping", None)
    diagram_options = payload["diagramOptions"]
    diagram_options["featureTable"] = diagram_options.pop(
        "featureVisibilityTable"
    )

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / "legacy-feature-table",
        ),
        output_directory=tmp_path / "output",
    )

    pd.testing.assert_frame_equal(
        decoded.options.feature_visibility_table,
        table,
    )
    latest = encode_canonical_request(decoded).payload["diagramOptions"]
    assert "featureTable" not in latest
    assert "featureVisibilityTable" in latest


def test_current_schema_rejects_removed_feature_table_field(
    tmp_path: Path,
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["diagramOptions"]["featureTable"] = None

    with pytest.raises(CanonicalRequestDecodingError, match="featureTable"):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(
                encoded,
                tmp_path / "current-feature-table",
            ),
            output_directory=tmp_path / "output",
        )


def test_collinear_pipeline_ignores_legacy_derived_comparison_pairs(
    tmp_path: Path,
) -> None:
    gbk_a = _source_file(tmp_path / "a.gbk")
    gbk_b = _source_file(tmp_path / "b.gbk")
    request = LinearDiagramRequest(
        records=(
            RecordInput(source=GenBankInputSource(gbk_a)),
            RecordInput(source=GenBankInputSource(gbk_b)),
        ),
        options=LinearDiagramOptions(
            losat_search=LosatSearchOptions(
                program="losatp",
                losatp_mode="collinear",
            ),
            collinearity_search_scope="all",
        ),
    )
    encoded = encode_canonical_request(request)
    pipeline = next(
        item
        for item in encoded.payload["comparisons"]
        if item["kind"] == "generatedProteinComparison"
    )
    pipeline["pairs"] = [{"queryRecordIndex": 0, "subjectRecordIndex": 1}]

    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "materialized-legacy"),
        output_directory=tmp_path / "replay-legacy",
    )

    assert decoded.options.losat_search is not None
    assert decoded.options.losat_search.losatp_mode == "collinear"
    assert decoded.options.losat_search.pairs is None
    reencoded_pipeline = next(
        item
        for item in encode_canonical_request(decoded).payload["comparisons"]
        if item["kind"] == "generatedProteinComparison"
    )
    assert reencoded_pipeline["pairs"] == []


def test_pipeline_writes_default_collinearity_parameters_as_lossless_object(
    tmp_path: Path,
) -> None:
    """OV-3382: options without collinearity parameters write the defaults every reader uses."""
    gbk_a = _source_file(tmp_path / "a.gbk")
    gbk_b = _source_file(tmp_path / "b.gbk")
    request = LinearDiagramRequest(
        records=(
            RecordInput(source=GenBankInputSource(gbk_a)),
            RecordInput(source=GenBankInputSource(gbk_b)),
        ),
        options=LinearDiagramOptions(
            losat_search=LosatSearchOptions(program="losatp", losatp_mode="pairwise"),
        ),
    )
    assert request.options.collinearity_params is None
    encoded = encode_canonical_request(request)
    pipeline = next(
        item
        for item in encoded.payload["comparisons"]
        if item["kind"] == "generatedProteinComparison"
    )
    defaults = LosslessCollinearityParameters()
    assert pipeline["settings"]["collinearityParams"] == {
        "kind": "lossless",
        "parameters": {
            "minAnchors": defaults.min_anchors,
            "maxUnitGap": defaults.max_unit_gap,
            "maxDiagonalDrift": defaults.max_diagonal_drift,
            "maxConflicts": defaults.max_conflicts,
            "mergeOrientation": defaults.merge_orientation,
        },
    }

    # main's writer (schema 9) wrote null for unset parameters; that request still reads, as unset.
    main_form = _payload_for_schema(encoded, 9)
    next(
        item for item in main_form["comparisons"] if item["kind"] == "generatedProteinComparison"
    )["settings"]["collinearityParams"] = None
    decoded = decode_canonical_request(
        main_form,
        resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
        output_directory=tmp_path / "output",
    )
    assert isinstance(decoded, LinearDiagramRequest)
    assert decoded.options.collinearity_params is None


def test_file_backed_options_and_typed_config_round_trip(tmp_path: Path) -> None:
    source = _source_file(tmp_path / "record.gbk")
    table_file = _source_file(tmp_path / "rules.tsv", "key\tvalue\nCDS\tkeep\n")
    depth_file = _source_file(tmp_path / "depth.tsv", "record\t1\t5\n")
    blast_file = _source_file(tmp_path / "conservation.tsv", "a\tb\n")
    fasta_file = _source_file(tmp_path / "comparison.fna", ">comparison\nACGT\n")
    config = GbdrawConfig.from_dict(load_default_config())
    request = CircularDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(source)),),
        options=CircularDiagramOptions(
            config=config,
            colors=ColorOptions(default_colors_file=str(table_file)),
            feature_visibility_table_file=str(table_file),
            label_whitelist_file=str(table_file),
            qualifier_priority_file=str(table_file),
            label_override_file=str(table_file),
            depth_track_files=((str(depth_file),),),
            conservation_blast_files=(str(blast_file),),
            conservation_sequence_files=(None, str(fasta_file)),
        ),
    )

    encoded = encode_canonical_request(request)
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "materialized-files"),
        output_directory=tmp_path / "output",
    )

    assert isinstance(decoded.options.config, GbdrawConfig)
    assert decoded.options.feature_visibility_table_file == str(table_file)
    assert set(encoded.payload["diagramOptions"]).isdisjoint(
        {
            "depthFile",
            "depthFiles",
            "depthTrackFiles",
            "depthTrackLabels",
        }
    )
    assert decoded.options.depth_tracks is not None
    assert decoded.options.depth_tracks[0].source == str(depth_file)
    assert decoded.options.depth_track_files is None
    assert decoded.options.conservation_blast_files == (str(blast_file),)
    assert decoded.options.conservation_sequence_files == ((), (str(fasta_file),))
    assert encode_canonical_request(decoded).payload == encoded.payload


@pytest.mark.parametrize(
    ("request_type", "options_type"),
    [
        (CircularDiagramRequest, CircularDiagramOptions),
        (LinearDiagramRequest, LinearDiagramOptions),
    ],
)
def test_schema5_round_trips_scale_visibility_in_full_config_and_override(
    tmp_path: Path,
    request_type,
    options_type,
) -> None:
    record = SeqRecord(
        Seq("ATGC"),
        id="record",
        annotations={"molecule_type": "DNA"},
    )
    config_dict = load_default_config()
    config_dict["objects"]["scale"]["show"] = False
    request = request_type(
        records=(RecordInput(source=InMemoryRecordSource(record)),),
        options=options_type(
            config=GbdrawConfig.from_dict(config_dict),
            config_overrides={"objects.scale.show": False},
        ),
    )

    encoded = encode_canonical_request(request)
    diagram_options = encoded.payload["diagramOptions"]
    assert diagram_options["config"]["objects"]["scale"]["show"] is False
    assert (
        diagram_options["configOverrides"]["objects.scale.show"] is False
    )
    assert "show_scale" not in diagram_options
    assert "show_scale" not in diagram_options["configOverrides"]

    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / request_type.__name__,
        ),
        output_directory=tmp_path / "output",
    )
    assert decoded.options.config.objects.scale.show is False
    assert decoded.options.config_overrides["objects.scale.show"] is False
    assert encode_canonical_request(decoded).payload == encoded.payload


@pytest.mark.parametrize(
    ("request_type", "options_type"),
    [
        (CircularDiagramRequest, CircularDiagramOptions),
        (LinearDiagramRequest, LinearDiagramOptions),
    ],
)
def test_schema5_round_trips_arrow_shape_and_geometry_overrides(
    tmp_path: Path,
    request_type,
    options_type,
) -> None:
    record = SeqRecord(
        Seq("ATGC"),
        id="record",
        annotations={"molecule_type": "DNA"},
    )
    request = request_type(
        records=(RecordInput(source=InMemoryRecordSource(record)),),
        options=options_type(
            feature_shapes={"CDS": "arrow"},
            config_overrides={
                "objects.features.arrow_geometry.head_length_ratio": 1.25,
                "objects.features.arrow_geometry.shaft_width_ratio": 0.25,
            },
        ),
    )

    encoded = encode_canonical_request(request)
    diagram_options = encoded.payload["diagramOptions"]
    assert diagram_options["featureShapes"] == {"CDS": "arrow"}
    assert (
        diagram_options["configOverrides"][
            "objects.features.arrow_geometry.head_length_ratio"
        ]
        == 1.25
    )
    assert (
        diagram_options["configOverrides"][
            "objects.features.arrow_geometry.shaft_width_ratio"
        ]
        == 0.25
    )

    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / request_type.__name__,
        ),
        output_directory=tmp_path / "output",
    )
    assert decoded.options.feature_shapes == {"CDS": "arrow"}
    assert decoded.options.config_overrides == {
        **request.options.config_overrides,
        **RANGE_AXIS_LABELS,
        **(AUTO_PROTECTION if request_type is CircularDiagramRequest else {}),
    }
    assert encode_canonical_request(decoded).payload == encoded.payload


@pytest.mark.parametrize(
    ("request_type", "options_type"),
    [
        (CircularDiagramRequest, CircularDiagramOptions),
        (LinearDiagramRequest, LinearDiagramOptions),
    ],
)
def test_schema5_full_config_missing_scale_visibility_defaults_visible(
    tmp_path: Path,
    request_type,
    options_type,
) -> None:
    record = SeqRecord(
        Seq("ATGC"),
        id="record",
        annotations={"molecule_type": "DNA"},
    )
    encoded = encode_canonical_request(
        request_type(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=options_type(
                config=GbdrawConfig.from_dict(load_default_config()),
            ),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    del payload["diagramOptions"]["config"]["objects"]["scale"]["show"]

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / request_type.__name__,
        ),
        output_directory=tmp_path / "output",
    )

    assert decoded.options.config.objects.scale.show is True


@pytest.mark.parametrize(
    ("request_type", "options_type", "protection"),
    [
        (CircularDiagramRequest, CircularDiagramOptions, "box"),
        (CircularDiagramRequest, CircularDiagramOptions, "halo"),
        (LinearDiagramRequest, LinearDiagramOptions, None),
    ],
    ids=["circular-box", "circular-halo", "linear"],
)
def test_a_full_config_states_its_own_styles_beside_an_unrelated_override(
    tmp_path: Path,
    request_type,
    options_type,
    protection: str | None,
) -> None:
    """A request that stores a full config and one override the Web's live write added (a legend font size, beside
    no style) draws the config's label protection and axis label styles: overrides without them read as an older
    writer's only when no full config is stored, and a re-save states them."""

    from gbdraw.api.diagram import _resolve_diagram_options_config

    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    config_dict = load_default_config()
    for path in SCALAR_AXIS_LABEL_PATHS:
        config_dict["objects"][path.split(".")[1]]["axis_labels"] = "range"
    if protection is not None:
        config_dict["labels"]["circular"]["protection"] = protection
    encoded = encode_canonical_request(
        request_type(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=options_type(config=GbdrawConfig.from_dict(config_dict)),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["diagramOptions"]["configOverrides"] = {"objects.legends.font_size.long": 18}

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(encoded, tmp_path / request_type.__name__),
        output_directory=tmp_path / "output",
    )

    assert decoded.options.config_overrides == {"objects.legends.font_size.long": 18}
    resolved = _resolve_diagram_options_config(decoded.options)
    assert resolved.objects.gc_content.axis_labels == resolved.objects.depth.axis_labels == "range"
    resaved = encode_canonical_request(decoded).payload["diagramOptions"]["configOverrides"]
    assert {path: resaved[path] for path in SCALAR_AXIS_LABEL_PATHS} == RANGE_AXIS_LABELS
    if protection is not None:
        assert resolved.labels.circular.protection == protection
        assert resaved[CIRCULAR_LABEL_PROTECTION_PATH] == protection


def test_canonical_depth_tracks_round_trip_mixed_sources(tmp_path: Path) -> None:
    gbk_a = _source_file(tmp_path / "a.gbk")
    gbk_b = _source_file(tmp_path / "b.gbk")
    depth_file = _source_file(
        tmp_path / "a.depth.tsv",
        "a\t1\t5\n",
    )
    depth_table = pd.DataFrame(
        {
            "reference_name": ["b"],
            "position": [1],
            "depth": [8],
        }
    )
    request = LinearDiagramRequest(
        records=(
            RecordInput(source=GenBankInputSource(gbk_a)),
            RecordInput(source=GenBankInputSource(gbk_b)),
        ),
        options=LinearDiagramOptions(
            depth_tracks=(
                DepthTrackInput(
                    source=(depth_file, depth_table),
                    label="Coverage",
                    color="#345678",
                    height=24,
                    large_tick_interval=10,
                    small_tick_interval=5,
                    tick_font_size=9,
                ),
            ),
        ),
    )

    encoded = encode_canonical_request(request)
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / "materialized-depth-tracks",
        ),
        output_directory=tmp_path / "output",
    )

    assert "depthTracks" in encoded.payload["diagramOptions"]
    assert decoded.options.depth_tracks is not None
    decoded_track = decoded.options.depth_tracks[0]
    assert isinstance(decoded_track, DepthTrackInput)
    assert isinstance(decoded_track.source, tuple)
    assert decoded_track.source[0] == str(depth_file)
    assert isinstance(decoded_track.source[1], pd.DataFrame)
    assert decoded_track.source[1].equals(depth_table)
    assert decoded_track.label == "Coverage"
    assert decoded_track.color == "#345678"
    assert decoded_track.height == 24
    assert encode_canonical_request(decoded).payload == encoded.payload


def test_canonical_depth_track_series_settings_round_trip_in_both_modes(tmp_path: Path) -> None:
    """Each series setting is written only when set and reads back as given; a track of defaults writes none."""

    gbk = _source_file(tmp_path / "record.gbk")
    depth = _source_file(tmp_path / "record.bedgraph", "record\t0\t5\t-1.5\n")
    tracks = (
        DepthTrackInput(source=depth, label="Plain"),
        DepthTrackInput(
            source=depth, label="Ratio", format="bedgraph", agg="max", style="line", negative_color="#c53030",
            baseline=0.5, min_value=-3.0, max_value="auto", unit="",
        ),
        DepthTrackInput(source=depth, label="Mean", baseline="mean", min_value="auto", max_value=4.0, unit="%"),
    )
    records = (RecordInput(source=GenBankInputSource(gbk)),)
    for request in (
        CircularDiagramRequest(records=records, options=CircularDiagramOptions(depth_tracks=tracks)),
        LinearDiagramRequest(records=records, options=LinearDiagramOptions(depth_tracks=tracks)),
    ):
        encoded = encode_canonical_request(request)
        stored = encoded.payload["diagramOptions"]["depthTracks"]
        settings = ("format", "agg", "style", "negativeColor", "baseline", "minValue", "maxValue", "unit")
        assert [{key: track[key] for key in settings if key in track} for track in stored] == [
            {},
            {"format": "bedgraph", "agg": "max", "style": "line", "negativeColor": "#c53030", "baseline": 0.5,
             "minValue": -3.0, "maxValue": "auto", "unit": ""},
            {"baseline": "mean", "minValue": "auto", "maxValue": 4.0, "unit": "%"},
        ]
        decoded = decode_canonical_request(
            encoded.payload,
            resource_paths=_materialize_resources(encoded, tmp_path / f"series-{type(request).__name__}"),
            output_directory=tmp_path / "output",
        )
        assert decoded.options.depth_tracks is not None
        assert [
            (track.format, track.agg, track.style, track.negative_color, track.baseline, track.min_value,
             track.max_value, track.unit)
            for track in decoded.options.depth_tracks
        ] == [
            ("auto", "mean", "area", None, "auto", None, None, "x"),
            ("bedgraph", "max", "line", "#c53030", 0.5, -3.0, "auto", ""),
            ("auto", "mean", "area", None, "mean", "auto", 4.0, "%"),
        ]
        assert encode_canonical_request(decoded).payload == encoded.payload


def test_canonical_depth_track_shape_and_text_are_strict(tmp_path: Path) -> None:
    gbk = _source_file(tmp_path / "record.gbk")
    depth = _source_file(tmp_path / "record.depth.tsv", "record\t1\t5\n")
    request = LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(gbk)),),
        options=LinearDiagramOptions(
            depth_tracks=(DepthTrackInput(source=depth, label="Coverage"),),
        ),
    )
    encoded = encode_canonical_request(request)
    resource_paths = _materialize_resources(
        encoded,
        tmp_path / "materialized-strict-depth",
    )

    missing = copy.deepcopy(encoded.payload)
    del missing["diagramOptions"]["depthTracks"][0]["label"]
    with pytest.raises(CanonicalRequestDecodingError, match="Missing required.*label"):
        decode_canonical_request(
            missing,
            resource_paths=resource_paths,
            output_directory=tmp_path / "missing",
        )

    blank = copy.deepcopy(encoded.payload)
    blank["diagramOptions"]["depthTracks"][0]["label"] = " "
    with pytest.raises(CanonicalRequestDecodingError, match="non-empty string"):
        decode_canonical_request(
            blank,
            resource_paths=resource_paths,
            output_directory=tmp_path / "blank",
        )

    non_string = copy.deepcopy(encoded.payload)
    non_string["diagramOptions"]["depthTracks"][0]["color"] = 123
    with pytest.raises(CanonicalRequestDecodingError, match="string or null"):
        decode_canonical_request(
            non_string,
            resource_paths=resource_paths,
            output_directory=tmp_path / "non-string",
        )

    unknown = copy.deepcopy(encoded.payload)
    unknown["diagramOptions"]["depthTracks"][0]["legacyLabel"] = "old"
    with pytest.raises(CanonicalRequestDecodingError, match="Unknown field.*legacyLabel"):
        decode_canonical_request(
            unknown,
            resource_paths=resource_paths,
            output_directory=tmp_path / "unknown",
        )


def test_legacy_depth_matrix_is_written_as_canonical_tracks(tmp_path: Path) -> None:
    gbk_a = _source_file(tmp_path / "a.gbk")
    gbk_b = _source_file(tmp_path / "b.gbk")
    depth_a = _source_file(tmp_path / "a.depth.tsv", "a\t1\t5\n")
    depth_b = _source_file(tmp_path / "b.depth.tsv", "b\t1\t8\n")
    request = LinearDiagramRequest(
        records=(
            RecordInput(source=GenBankInputSource(gbk_a)),
            RecordInput(source=GenBankInputSource(gbk_b)),
        ),
        options=LinearDiagramOptions(
            depth_track_files=((str(depth_a), None), (None, str(depth_b))),
            depth_track_labels=("First", "Second"),
            depth_track_colors=("#112233", "#445566"),
            depth_track_heights=(18, 24),
            depth_track_large_tick_intervals=(10,),
            depth_track_small_tick_intervals=(2, 4),
            depth_track_tick_font_sizes=(8, 9),
        ),
    )

    encoded = encode_canonical_request(request)
    diagram_options = encoded.payload["diagramOptions"]

    assert set(diagram_options).isdisjoint(
        {
            "depthTrackFiles",
            "depthTrackLabels",
            "depthTrackColors",
            "depthTrackHeights",
            "depthTrackLargeTickIntervals",
            "depthTrackSmallTickIntervals",
            "depthTrackTickFontSizes",
        }
    )
    assert len(diagram_options["depthTracks"]) == 2
    assert diagram_options["depthTracks"][0]["source"][1] is None
    assert diagram_options["depthTracks"][1]["source"][0] is None

    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / "materialized-legacy-depth",
        ),
        output_directory=tmp_path / "output",
    )
    assert decoded.options.depth_tracks is not None
    assert [track.label for track in decoded.options.depth_tracks] == [
        "First",
        "Second",
    ]
    assert [track.height for track in decoded.options.depth_tracks] == [18, 24]
    assert decoded.options.depth_track_files is None
    assert encode_canonical_request(decoded).payload == encoded.payload


def test_in_memory_record_is_encoded_as_a_genbank_resource(tmp_path: Path) -> None:
    record = SeqRecord(
        Seq("ATGCGC"),
        id="memory-record",
        annotations={"molecule_type": "DNA"},
    )
    request = LinearDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(record)),)
    )

    encoded = encode_canonical_request(request)

    assert encoded.payload["records"][0]["source"]["kind"] == "genbank"
    resource = encoded.resources[0]
    assert resource.content is not None
    assert b"LOCUS" in resource.content

    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path),
        output_directory=tmp_path / "output",
    )
    assert isinstance(decoded.records[0].source, GenBankInputSource)


def test_annotation_targets_and_styles_round_trip(tmp_path: Path) -> None:
    record = SeqRecord(
        Seq("ATGCGC" * 20),
        id="memory-record",
        annotations={"molecule_type": "DNA"},
    )
    annotations = AnnotationOptions(
        sets=(
            AnnotationSet(
                "review",
                (
                    RegionAnnotation(
                        "coordinates",
                        CoordinateSpan(
                            parse_record_selector("#1"),
                            2,
                            20,
                            coordinate_space="local",
                        ),
                        label="Review",
                        mark="band",
                        style=RegionAnnotationStyle(
                            fill="#88aaff",
                            hatch=HatchStyle(angle=30, cross=True),
                        ),
                        legend_label="Reviewed",
                        metadata={"owner": "curation"},
                    ),
                    RegionAnnotation(
                        "features",
                        FeatureSpan(
                            parse_record_selector("memory-record"),
                            (FeatureSelector("dnaA", "gene"),),
                            envelope="segments",
                            circular_path="forward",
                        ),
                    ),
                    RegionAnnotation(
                        "query#1",
                        CoordinateSpan(parse_record_selector("#1"), 30, 60),
                        mark="highlight",
                        style=RegionAnnotationStyle(
                            fill="#5b1a4a",
                            gradient=AnnotationGradient("#f6c9d8", "#5b1a4a", "reverse", query_start=0.25, query_end=0.75),
                        ),
                    ),
                ),
                legend_label="Review regions",
            ),
        )
    )
    request = LinearDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(record)),),
        options=LinearDiagramOptions(annotations=annotations),
    )

    encoded = encode_canonical_request(request)
    payload = encoded.payload["diagramOptions"]["annotations"]
    assert payload["sets"][0]["annotations"][0]["target"]["kind"] == "coordinateSpan"
    assert payload["sets"][0]["annotations"][1]["target"]["kind"] == "featureSpan"

    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "annotations"),
        output_directory=tmp_path / "output",
    )
    assert decoded.options.annotations == annotations
    assert encode_canonical_request(decoded).payload == encoded.payload


@pytest.mark.parametrize(
    "path",
    [("target", "start"), ("target", "end"), ("lane",)],
)
def test_an_infinite_annotation_coordinate_is_a_decoding_error(tmp_path: Path, path: tuple[str, ...]) -> None:
    """Python's json reads `1e400` as inf; the integer reading of a coordinate or a lane
    refuses it as the decoder's error, not an OverflowError (OV-3390)."""
    record = SeqRecord(Seq("ATGCGC" * 20), id="memory-record", annotations={"molecule_type": "DNA"})
    annotation = RegionAnnotation("coordinates", CoordinateSpan(parse_record_selector("#1"), 2, 20), lane=1)
    request = LinearDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(record)),),
        options=LinearDiagramOptions(
            annotations=AnnotationOptions(sets=(AnnotationSet("review", (annotation,)),))
        ),
    )
    encoded = encode_canonical_request(request)
    payload = copy.deepcopy(encoded.payload)
    stored = payload["diagramOptions"]["annotations"]["sets"][0]["annotations"][0]
    for key in path[:-1]:
        stored = stored[key]
    stored[path[-1]] = json.loads("1e400")
    with pytest.raises(CanonicalRequestDecodingError, match="could not be converted"):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
            output_directory=tmp_path / "output",
        )


def test_linear_placements_overrides_slots_and_feature_identity_round_trip(
    tmp_path: Path,
) -> None:
    record = SeqRecord(Seq("ATG" * 40), id="placed", annotations={"molecule_type": "DNA"})
    record.features = [
        SeqFeature(SimpleLocation(2, 8, 1), type="gene", qualifiers={"locus_tag": ["early"]}),
        SeqFeature(SimpleLocation(20, 40, 1), type="CDS", qualifiers={"locus_tag": ["alpha"]}),
    ]
    early, alpha = (
        item.biological_feature_id for item in capture_source_features(record).entries
    )
    options = LinearDiagramOptions(
        feature_placements=(
            FeaturePlacementOverride("one", early, FeaturePlacementTarget("lane", "above", 1)),
            FeaturePlacementOverride("one", alpha, FeaturePlacementTarget("main")),
        ),
        feature_overrides=(
            FeatureOverride("one", early, feature_visibility="off", label_visibility="off"),
            FeatureOverride("one", alpha, label_visibility="on", label_text="Alpha"),
        ),
        tracks=LinearTrackOptions(
            linear_track_slots=(
                LinearTrackSlot(
                    id="gc_content",
                    renderer="dinucleotide_content",
                    side="above",
                    height=ScalarSpec(27, "px"),
                    spacing=ScalarSpec(4, "px"),
                    params={"nt": "GC"},
                ),
                LinearTrackSlot(id="features", renderer="features", side="below", z=3),
            ),
            linear_track_axis_index=1,
        ),
        annotations=AnnotationOptions(
            sets=(
                AnnotationSet(
                    "review",
                    (
                        RegionAnnotation(
                            "identity",
                            FeatureIdentitySpan(
                                "one", alpha, envelope="segments", circular_path="forward"
                            ),
                        ),
                    ),
                ),
            )
        ),
    )
    request = LinearDiagramRequest(
        records=tuple(
            RecordInput(source=InMemoryRecordSource(record), record_key=key)
            for key in ("one", "two")
        ),
        options=replace(
            options,
            losat_search=LosatSearchOptions(
                program="losatp", losatp_mode="pairwise", pairs=((0, 1),)
            ),
        ),
    )

    encoded = encode_canonical_request(request)
    assert encoded.payload["comparisons"][0]["pairs"] == [
        {"queryRecordIndex": 0, "subjectRecordIndex": 1}
    ]
    payload = encoded.payload["diagramOptions"]
    placements = {
        row["biologicalFeatureId"]: row["placement"] for row in payload["featurePlacements"]
    }
    assert placements == {
        early: {"kind": "lane", "side": "above", "level": 1},
        alpha: {"kind": "main"},
    }
    assert [slot["kind"] for slot in payload["tracks"]["linearTrackSlots"]] == [
        "linearTrackSlot",
        "linearTrackSlot",
    ]
    target = payload["annotations"]["sets"][0]["annotations"][0]["target"]
    assert target["kind"] == "featureIdentity"

    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "placed"),
        output_directory=tmp_path / "output",
    )
    assert isinstance(decoded, LinearDiagramRequest)
    for name in ("feature_placements", "feature_overrides", "tracks", "annotations"):
        assert getattr(decoded.options, name) == getattr(options, name)
    assert decoded.options.losat_search == request.options.losat_search
    assert encode_canonical_request(decoded).payload == encoded.payload

    # A lane side belongs to one mode: outward and inward are the Circular sides.
    circular = CircularDiagramRequest(
        records=request.records[:1],
        options=CircularDiagramOptions(
            feature_placements=(
                FeaturePlacementOverride("one", early, FeaturePlacementTarget("lane", "outward", 1)),
                FeaturePlacementOverride("one", alpha, FeaturePlacementTarget("main")),
            ),
        ),
    )
    encoded = encode_canonical_request(circular)
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "placed-circular"),
        output_directory=tmp_path / "output",
    )
    assert decoded.options.feature_placements == circular.options.feature_placements
    with pytest.raises(CanonicalRequestDecodingError, match="unsupported in circular mode"):
        payload = copy.deepcopy(encoded.payload)
        next(
            row["placement"]
            for row in payload["diagramOptions"]["featurePlacements"]
            if row["placement"]["kind"] == "lane"
        )["side"] = "above"
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(encoded, tmp_path / "placed-circular"),
            output_directory=tmp_path / "output",
        )


def test_decode_requires_caller_owned_output_directory(tmp_path: Path) -> None:
    source = _source_file(tmp_path / "record.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(records=(RecordInput(source=GenBankInputSource(source)),))
    )

    with pytest.raises(CanonicalRequestDecodingError, match="supplied by the caller"):
        decode_canonical_request(
            encoded.payload,
            resource_paths=_materialize_resources(encoded, tmp_path),
            output_directory=None,
        )


@pytest.mark.parametrize(
    ("request_type", "expected_options"),
    [
        (
            CircularDiagramRequest,
            {
                "evalue": 1e-5,
                "bitscore": 50.0,
                "identity": 70.0,
                "alignmentLength": 0,
                "configOverrides": {
                    "canvas.show_gc": True,
                    "canvas.show_skew": True,
                    **RANGE_AXIS_LABELS,
                    **AUTO_PROTECTION,
                },
            },
        ),
        (
            LinearDiagramRequest,
            {
                "evalue": 1e-2,
                "bitscore": 50.0,
                "identity": 0.0,
                "alignmentLength": 0,
                "configOverrides": {
                    "canvas.show_gc": False,
                    "canvas.show_skew": False,
                    "objects.axis.linear.stroke_color": "lightgray",
                    **RANGE_AXIS_LABELS,
                },
            },
        ),
    ],
)
def test_current_writer_serializes_resolved_mode_defaults(
    request_type,
    expected_options: dict[str, object],
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})

    encoded = encode_canonical_request(
        request_type(records=(RecordInput(source=InMemoryRecordSource(record)),))
    )

    for name, expected in expected_options.items():
        assert encoded.payload["diagramOptions"][name] == expected


@pytest.mark.parametrize("schema", [1, 2])
@pytest.mark.parametrize(
    ("request_type", "expected_overrides"),
    [
        (
            CircularDiagramRequest,
            {
                "canvas.show_gc": True,
                "canvas.show_skew": True,
                **LEGACY_PROTECTION,
            },
        ),
        (
            LinearDiagramRequest,
            {
                "canvas.show_gc": True,
                "canvas.show_skew": True,
                "objects.axis.linear.stroke_color": "gray",
            },
        ),
    ],
)
def test_sparse_supported_schemas_retain_historical_defaults(
    tmp_path: Path,
    schema: int,
    request_type,
    expected_overrides: dict[str, object],
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        request_type(records=(RecordInput(source=InMemoryRecordSource(record)),))
    )
    payload = copy.deepcopy(encoded.payload)
    payload["schema"] = schema
    _remove_schema6_record_fields(payload, schema)
    payload.pop("grouping", None)
    if schema == 1:
        payload["records"][0].pop("recordKey")
    for name in (
        "configOverrides",
        "selectedFeaturesSet",
        "evalue",
        "bitscore",
        "identity",
        "alignmentLength",
    ):
        payload["diagramOptions"].pop(name)

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / f"{request_type.__name__}-{schema}",
        ),
        output_directory=tmp_path / "output",
    )

    assert decoded.options.evalue == 1e-5
    assert decoded.options.bitscore == 50.0
    assert decoded.options.identity == 70.0
    assert decoded.options.alignment_length == 0
    assert decoded.options.selected_features_set == (
        "CDS",
        "rRNA",
        "tRNA",
        "tmRNA",
        "ncRNA",
        "misc_RNA",
        "repeat_region",
    )
    assert decoded.options.config_overrides == {**expected_overrides, **NUMBERED_AXIS_LABELS}

    payload_with_null_overrides = copy.deepcopy(payload)
    payload_with_null_overrides["diagramOptions"]["configOverrides"] = {
        "show_gc": None,
        "show_skew": None,
        "linear_axis_stroke_color": None,
    }
    decoded_null_overrides = decode_canonical_request(
        payload_with_null_overrides,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / f"{request_type.__name__}-{schema}-null-overrides",
        ),
        output_directory=tmp_path / "output-null-overrides",
    )
    assert decoded_null_overrides.options.config_overrides == {
        **expected_overrides,
        **NUMBERED_AXIS_LABELS,
    }


@pytest.mark.parametrize(
    "request_type",
    [CircularDiagramRequest, LinearDiagramRequest],
)
def test_current_schema_sparse_options_use_current_mode_defaults(
    tmp_path: Path,
    request_type,
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    request = request_type(
        records=(RecordInput(source=InMemoryRecordSource(record)),),
    )
    encoded = encode_canonical_request(request)
    payload = copy.deepcopy(encoded.payload)
    for name in (
        "configOverrides",
        "selectedFeaturesSet",
        "evalue",
        "bitscore",
        "identity",
        "alignmentLength",
    ):
        payload["diagramOptions"].pop(name)

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / request_type.__name__,
        ),
        output_directory=tmp_path / "output",
    )

    assert decoded.options.evalue == request.options.evalue
    assert decoded.options.bitscore == request.options.bitscore
    assert decoded.options.identity == request.options.identity
    assert decoded.options.alignment_length == request.options.alignment_length
    assert decoded.options.selected_features_set == request.options.selected_features_set
    assert decoded.options.config_overrides == request.options.config_overrides


@pytest.mark.parametrize("schema", sorted(SUPPORTED_CANONICAL_REQUEST_SCHEMAS))
def test_supported_schemas_preserve_explicit_serialized_defaults(
    tmp_path: Path,
    schema: int,
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),)
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["schema"] = schema
    _remove_schema6_record_fields(payload, schema)
    if schema < 5:
        payload.pop("grouping", None)
    if schema == 1:
        payload["records"][0].pop("recordKey")
    payload["diagramOptions"].update(
        {
            "evalue": 0.5,
            "bitscore": 12.0,
            "identity": 85.0,
            "alignmentLength": 123,
            "configOverrides": {
                "show_gc": False,
                "show_skew": False,
                "linear_axis_stroke_color": "hotpink",
            },
        }
    )

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / f"explicit-{schema}",
        ),
        output_directory=tmp_path / "output",
    )

    assert decoded.options.evalue == 0.5
    assert decoded.options.bitscore == 12.0
    assert decoded.options.identity == 85.0
    assert decoded.options.alignment_length == 123
    assert decoded.options.config_overrides == {
        "canvas.show_gc": False,
        "canvas.show_skew": False,
        "objects.axis.linear.stroke_color": "hotpink",
        **NUMBERED_AXIS_LABELS,
    }


@pytest.mark.parametrize("schema", sorted(SUPPORTED_CANONICAL_REQUEST_SCHEMAS))
@pytest.mark.parametrize(
    ("request_type", "legacy_overrides", "scope_path", "expected_scope"),
    [
        (
            CircularDiagramRequest,
            {"show_labels": True, "allow_inner_labels": True},
            "labels.circular.scope",
            "both",
        ),
        (
            LinearDiagramRequest,
            {"show_labels": "orthogroup_top"},
            "labels.linear.scope",
            "orthogroup_top",
        ),
    ],
)
def test_supported_schemas_migrate_legacy_flat_label_settings(
    tmp_path: Path,
    schema: int,
    request_type,
    legacy_overrides: dict[str, object],
    scope_path: str,
    expected_scope: str,
) -> None:
    record = SeqRecord(
        Seq("ATGC"),
        id="record",
        annotations={"molecule_type": "DNA"},
    )
    encoded = encode_canonical_request(
        request_type(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["schema"] = schema
    _remove_schema6_record_fields(payload, schema)
    if schema < 5:
        payload.pop("grouping", None)
    if schema == 1:
        payload["records"][0].pop("recordKey")
    payload["diagramOptions"]["configOverrides"] = legacy_overrides

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / f"legacy-label-overrides-{request_type.__name__}-{schema}",
        ),
        output_directory=tmp_path / "output",
    )

    overrides = decoded.options.config_overrides
    assert overrides is not None
    assert overrides[scope_path] == expected_scope
    assert not set(legacy_overrides) & set(overrides)

    latest = encode_canonical_request(decoded).payload
    latest_overrides = latest["diagramOptions"]["configOverrides"]
    assert latest["schema"] == CANONICAL_REQUEST_SCHEMA
    assert latest_overrides[scope_path] == expected_scope
    assert not set(legacy_overrides) & set(latest_overrides)


@pytest.mark.parametrize(
    ("stored", "expected"),
    [(None, []), ("hypothetical, putative", ["hypothetical", "putative"])],
)
def test_a_stored_flat_label_blacklist_reads_as_the_web_wrote_it(stored, expected) -> None:
    """The Web writer stored ``label_blacklist`` null for a filter mode other
    than Blacklist: no blacklist, not the packaged one."""

    migrated = migrate_flat_config_overrides(
        {"label_blacklist": stored}, mode="circular", path="diagramOptions.configOverrides",
    )
    assert migrated == {"labels.filtering.blacklist_keywords": expected}


@pytest.mark.parametrize("schema", sorted(SUPPORTED_CANONICAL_REQUEST_SCHEMAS))
def test_supported_schemas_migrate_legacy_full_config_label_settings(
    tmp_path: Path,
    schema: int,
) -> None:
    record = SeqRecord(
        Seq("ATGC"),
        id="record",
        annotations={"molecule_type": "DNA"},
    )
    config = GbdrawConfig.from_dict(load_default_config())
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(config=config),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["schema"] = schema
    _remove_schema6_record_fields(payload, schema)
    if schema < 5:
        payload.pop("grouping", None)
    if schema == 1:
        payload["records"][0].pop("recordKey")
    legacy_config = payload["diagramOptions"]["config"]
    legacy_config["canvas"]["show_labels"] = True
    legacy_config["canvas"]["circular"]["show_labels"] = True
    legacy_config["canvas"]["linear"]["show_labels"] = True
    legacy_config["canvas"]["circular"]["allow_inner_labels"] = True
    legacy_config["canvas"]["linear"]["track_layout"] = "spreadout"
    legacy_config["labels"]["circular"].pop("scope")
    legacy_config["labels"]["linear"].pop("scope")
    legacy_config["labels"]["linear"]["placement"] = "on_feature"

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / f"legacy-label-config-{schema}",
        ),
        output_directory=tmp_path / "output",
    )

    decoded_config = decoded.options.config
    assert isinstance(decoded_config, GbdrawConfig)
    assert decoded_config.labels.circular.scope == "both"
    assert decoded_config.labels.linear.scope == "all"
    assert decoded_config.canvas.linear.track_layout == "above"
    assert decoded_config.labels.linear.placement == "above_feature"

    latest = encode_canonical_request(decoded).payload
    latest_config = latest["diagramOptions"]["config"]
    assert latest["schema"] == CANONICAL_REQUEST_SCHEMA
    assert latest_config["labels"]["circular"]["scope"] == "both"
    assert latest_config["labels"]["linear"]["scope"] == "all"
    assert latest_config["canvas"]["linear"]["track_layout"] == "above"
    assert latest_config["labels"]["linear"]["placement"] == "above_feature"
    assert "show_labels" not in latest_config["canvas"]
    assert "show_labels" not in latest_config["canvas"]["circular"]
    assert "show_labels" not in latest_config["canvas"]["linear"]
    assert "allow_inner_labels" not in latest_config["canvas"]["circular"]


@pytest.mark.parametrize("schema", [1, 2])
@pytest.mark.parametrize(
    ("legacy_layout", "current_layout"),
    [
        ("spreadout", "above"),
        ("tuckin", "below"),
    ],
)
def test_legacy_schemas_migrate_retired_config_overrides(
    tmp_path: Path,
    schema: int,
    legacy_layout: str,
    current_layout: str,
) -> None:
    record = SeqRecord(
        Seq("ATGC" * 100),
        id="record",
        annotations={"molecule_type": "DNA"},
    )
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            output=RenderOutputRequest(
                output_prefix=f"legacy-{schema}-{legacy_layout}",
                overwrite=True,
            ),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["schema"] = schema
    _remove_schema6_record_fields(payload, schema)
    payload.pop("grouping", None)
    if schema == 1:
        payload["records"][0].pop("recordKey")
    payload["diagramOptions"]["configOverrides"] = {
        "depth_tick_interval": 12,
        "label_placement": "on_feature",
        "linear_track_layout": legacy_layout,
    }

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(
            encoded,
            tmp_path / f"legacy-overrides-{schema}-{legacy_layout}",
        ),
        output_directory=tmp_path / "output",
    )

    overrides = decoded.options.config_overrides
    assert overrides is not None
    assert "depth_tick_interval" not in overrides
    assert overrides["objects.depth.large_tick_interval"] == 12
    assert overrides["labels.linear.placement"] == "above_feature"
    assert overrides["canvas.linear.track_layout"] == current_layout

    rendered = render_request(decoded)
    assert rendered.output_paths == (
        tmp_path / "output" / f"legacy-{schema}-{legacy_layout}.svg",
    )

    latest = encode_canonical_request(decoded).payload
    latest_overrides = latest["diagramOptions"]["configOverrides"]
    assert latest["schema"] == CANONICAL_REQUEST_SCHEMA
    assert "depth_tick_interval" not in latest_overrides
    assert latest_overrides["objects.depth.large_tick_interval"] == 12
    assert latest_overrides["labels.linear.placement"] == "above_feature"
    assert latest_overrides["canvas.linear.track_layout"] == current_layout


@pytest.mark.parametrize(
    ("overrides", "retired"),
    [
        ({"depth_tick_interval": 12}, "depth_tick_interval"),
        ({"label_placement": "on_feature"}, "label_placement"),
        ({"linear_track_layout": "spreadout"}, "linear_track_layout"),
        ({"linear_track_layout": "tuckin"}, "linear_track_layout"),
    ],
)
def test_current_schema_rejects_retired_config_overrides(
    tmp_path: Path,
    overrides: dict[str, object],
    retired: str,
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["diagramOptions"]["configOverrides"] = overrides

    with pytest.raises(CanonicalRequestDecodingError, match=retired):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(
                encoded,
                tmp_path / "current-schema-retired-overrides",
            ),
            output_directory=tmp_path / "output",
        )


@pytest.mark.parametrize(
    ("overrides", "retired"),
    [
        ({"depth_tick_interval": 12}, "depth_tick_interval"),
        ({"label_placement": "on_feature"}, "label_placement"),
        ({"linear_track_layout": "spreadout"}, "linear_track_layout"),
        ({"linear_track_layout": "tuckin"}, "linear_track_layout"),
    ],
)
def test_current_schema_writer_rejects_retired_config_overrides(
    overrides: dict[str, object],
    retired: str,
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    with pytest.raises(ValidationError, match=retired):
        LinearDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=LinearDiagramOptions(config_overrides=overrides),
        )


@pytest.mark.parametrize("schema", [1, 2])
def test_legacy_canonical_schema_preserves_repeat_rectangle_default(
    tmp_path: Path,
    schema: int,
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=LinearDiagramOptions(
                selected_features_set=("repeat_region",)
            ),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["schema"] = schema
    _remove_schema6_record_fields(payload, schema)
    payload.pop("grouping", None)
    if schema == 1:
        for record_payload in payload["records"]:
            record_payload.pop("recordKey", None)
    payload["diagramOptions"].get("featureShapes", {}).pop("repeat_region", None)

    decoded = decode_canonical_request(
        payload,
        resource_paths=_materialize_resources(encoded, tmp_path / f"schema-{schema}"),
        output_directory=tmp_path / "output",
    )

    assert decoded.options.feature_shapes["repeat_region"] == "rectangle"


def test_current_canonical_schema_uses_underlay_default_and_round_trips_override(
    tmp_path: Path,
) -> None:
    record = SeqRecord(Seq("ATGC"), id="record", annotations={"molecule_type": "DNA"})
    default_encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=LinearDiagramOptions(
                selected_features_set=("repeat_region",)
            ),
        )
    )
    default_decoded = decode_canonical_request(
        default_encoded.payload,
        resource_paths=_materialize_resources(default_encoded, tmp_path / "default"),
        output_directory=tmp_path / "output-default",
    )
    assert resolve_feature_rendering(
        "repeat_region", default_decoded.options.feature_shapes
    ) == "underlay"

    explicit_encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=LinearDiagramOptions(
                selected_features_set=("repeat_region",),
                feature_shapes={"repeat_region": "underlay"},
            ),
        )
    )
    explicit_decoded = decode_canonical_request(
        explicit_encoded.payload,
        resource_paths=_materialize_resources(explicit_encoded, tmp_path / "explicit"),
        output_directory=tmp_path / "output-explicit",
    )
    assert explicit_decoded.options.feature_shapes == {"repeat_region": "underlay"}
    assert encode_canonical_request(explicit_decoded).payload == explicit_encoded.payload


@pytest.mark.parametrize(
    ("mutator", "message"),
    [
        (lambda payload: payload.update(schema=CANONICAL_REQUEST_SCHEMA + 1), "Unsupported canonical request schema"),
        (lambda payload: payload.update(mode="radial"), "Unsupported canonical request mode"),
        (lambda payload: payload.pop("output"), "Missing required field"),
        (lambda payload: payload.update(futureField=True), "Unknown field"),
        (
            lambda payload: payload["output"].update(outputDirectory="unsafe"),
            "Unknown field",
        ),
        (
            lambda payload: payload["records"][0]["source"].update(kind="remoteUrl"),
            "Unsupported record source kind",
        ),
    ],
)
def test_current_schema_rejects_unknown_or_invalid_structure(
    tmp_path: Path,
    mutator,
    message: str,
) -> None:
    source = _source_file(tmp_path / "record.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(records=(RecordInput(source=GenBankInputSource(source)),))
    )
    payload = copy.deepcopy(encoded.payload)
    mutator(payload)

    with pytest.raises(CanonicalRequestDecodingError, match=message):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(encoded, tmp_path),
            output_directory=tmp_path / "output",
        )


def test_decode_rejects_unknown_comparison_kind(tmp_path: Path) -> None:
    source = _source_file(tmp_path / "record.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(records=(RecordInput(source=GenBankInputSource(source)),))
    )
    payload = copy.deepcopy(encoded.payload)
    payload["comparisons"].append({"kind": "futureComparison"})

    with pytest.raises(CanonicalRequestDecodingError, match="Unsupported comparison kind"):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(encoded, tmp_path),
            output_directory=tmp_path / "output",
        )


def test_decode_rejects_missing_resource_reference(tmp_path: Path) -> None:
    source = _source_file(tmp_path / "record.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(records=(RecordInput(source=GenBankInputSource(source)),))
    )

    with pytest.raises(CanonicalRequestDecodingError, match="is missing"):
        decode_canonical_request(
            encoded.payload,
            resource_paths={},
            output_directory=tmp_path / "output",
        )


def test_encode_rejects_noncanonical_option_values(tmp_path: Path) -> None:
    source = _source_file(tmp_path / "record.gbk")
    invalid_config = load_default_config()
    invalid_config["labels"]["filtering"]["extension"] = object()
    # Typed options now reject a non-integer window themselves (X-02).
    with pytest.raises(ValidationError, match="window must be a positive integer"):
        LinearDiagramOptions(window="10")
    invalid_type = LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(source)),),
        options=LinearDiagramOptions(plot_title=123),
    )
    invalid_json = LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(source)),),
        options=LinearDiagramOptions(config=invalid_config),
    )
    empty_table = LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(source)),),
        options=LinearDiagramOptions(feature_visibility_table=pd.DataFrame()),
    )

    with pytest.raises(CanonicalRequestEncodingError, match="typed contract"):
        encode_canonical_request(invalid_type)
    with pytest.raises(CanonicalRequestEncodingError, match="unsupported value type"):
        encode_canonical_request(invalid_json)
    with pytest.raises(CanonicalRequestEncodingError, match="at least one column"):
        encode_canonical_request(empty_table)


def test_schema_one_unknown_field_policy_is_explicit() -> None:
    assert UNKNOWN_FIELD_POLICY == "reject"


@pytest.mark.parametrize("inference", [False, True])
def test_collinear_inference_choice_round_trips_and_omission_preserves_old_sessions(tmp_path, inference):
    encoded = encode_canonical_request(LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(_source_file(tmp_path / "source.gbk"))),),
        options=LinearDiagramOptions(
            losat_search=LosatSearchOptions(program="losatp", losatp_mode="collinear"),
            collinear_infer_orthogroups=inference,
        ),
    ))
    resource_paths = _materialize_resources(encoded, tmp_path / "resources")
    settings = encoded.payload["comparisons"][0]["settings"]
    assert settings["collinearInferOrthogroups"] is inference
    decoded = decode_canonical_request(encoded.payload, resource_paths=resource_paths, output_directory=tmp_path / "out")
    assert decoded.options.collinear_infer_orthogroups is inference
    del settings["collinearInferOrthogroups"]
    legacy = decode_canonical_request(encoded.payload, resource_paths=resource_paths, output_directory=tmp_path / "legacy")
    assert legacy.options.collinear_infer_orthogroups is True


def test_the_losatp_match_extent_is_written_only_for_hsp(tmp_path):
    """A cds request holds no key, so its bytes and stored results stay as before; an absent key reads as cds."""

    def encoded(extent):
        return encode_canonical_request(LinearDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(_source_file(tmp_path / "source.gbk"))),),
            options=LinearDiagramOptions(
                losat_search=LosatSearchOptions(program="losatp", losatp_mode="pairwise", losatp_match_extent=extent),
            ),
        ))

    for extent, written in (("hsp", {"proteinBlastpMatchExtent": "hsp"}), ("cds", {})):
        request = encoded(extent)
        settings = request.payload["comparisons"][0]["settings"]
        assert {key: settings[key] for key in settings if key == "proteinBlastpMatchExtent"} == written
        decoded = decode_canonical_request(
            request.payload,
            resource_paths=_materialize_resources(request, tmp_path / f"resources-{extent}"),
            output_directory=tmp_path / f"out-{extent}",
        )
        assert decoded.options.losat_search.losatp_match_extent == extent

def test_in_memory_records_of_one_source_file_share_one_genbank_resource(
    tmp_path: Path,
) -> None:
    """The Web shape: one file is one resource named after it, records by ID."""

    def record(record_id: str, source: str | None) -> SeqRecord:
        item = SeqRecord(Seq("ATGC"), id=record_id, annotations={"molecule_type": "DNA"})
        if source is not None:
            # Where the planner read the record (a file no longer at hand).
            item.annotations[RECORD_ORIGIN_ANNOTATION] = RecordOrigin(
                RecordContent(item), "genbank", (source,), 0, 1, record_id, True
            )
        return item

    records = (
        record("A1", "in/a.gbk"),
        record("B1", "in/b.gbk"),
        record("A2", "in/a.gbk"),
        record("M1", None),
        record("D", "in/d.gbk"),
        record("D", "in/d.gbk"),
    )
    encoded = encode_canonical_request(
        LinearDiagramRequest(
            records=tuple(RecordInput(source=InMemoryRecordSource(item)) for item in records)
        )
    )

    # Record IDs bind the records of one file; a duplicated ID falls back to
    # the record index, as the Web does for one uploaded multi-record file.
    assert [
        (item["source"]["resourceId"], item["selector"]) for item in encoded.payload["records"]
    ] == [
        ("record-1-genbank", {"kind": "recordId", "value": "A1"}),
        ("record-2-genbank", None),
        ("record-1-genbank", {"kind": "recordId", "value": "A2"}),
        ("record-4-genbank", None),
        ("record-5-genbank", {"kind": "recordIndex", "index": 0}),
        ("record-5-genbank", {"kind": "recordIndex", "index": 1}),
    ]
    resources = {resource.resource_id: resource for resource in encoded.resources}
    assert sorted(resources) == [
        "record-1-genbank", "record-2-genbank", "record-4-genbank", "record-5-genbank"
    ]
    assert resources["record-1-genbank"].name == "a.gbk"
    assert resources["record-2-genbank"].name == "record-2.gbk"
    assert resources["record-5-genbank"].name == "d.gbk"
    assert [
        line.split()[1]
        for line in (resources["record-1-genbank"].content or b"").decode().splitlines()
        if line.startswith("LOCUS")
    ] == ["A1", "A2"]

    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "materialized"),
        output_directory=tmp_path / "output",
    )
    assert decoded.records[0].source == decoded.records[2].source
    assert [
        (item.selector.record_id, item.selector.record_index)
        if item.selector is not None else None
        for item in decoded.records
    ] == [("A1", None), None, ("A2", None), None, (None, 0), (None, 1)]


def _identity_request(source: Path) -> LinearDiagramRequest:
    from gbdraw.annotations import FeatureIdentitySpan
    from gbdraw.features.overrides import FeatureOverride

    return LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(source), record_key="k"),),
        options=LinearDiagramOptions(
            feature_overrides=(
                FeatureOverride("k", "fbbbbbbbb~1", label_visibility="on", label_text="B"),
                FeatureOverride("k", "faaaaaaaa", feature_visibility="exclude_matching"),
            ),
            annotations=AnnotationOptions(sets=(AnnotationSet(
                id="marks",
                annotations=(RegionAnnotation(
                    id="a", target=FeatureIdentitySpan("k", "faaaaaaaa", envelope="segments"),
                ),),
            ),)),
        ),
    )


def test_schema9_round_trips_feature_overrides_and_identity_annotation_targets(
    tmp_path: Path,
) -> None:
    request = _identity_request(_source_file(tmp_path / "source.gbk"))
    encoded = encode_canonical_request(request)

    assert encoded.payload["schema"] == CANONICAL_REQUEST_SCHEMA == 10
    assert encoded.payload["diagramOptions"]["featureOverrides"] == [
        {"recordKey": "k", "biologicalFeatureId": "faaaaaaaa",
         "featureVisibility": "exclude_matching", "labelVisibility": None, "labelText": None},
        {"recordKey": "k", "biologicalFeatureId": "fbbbbbbbb~1",
         "featureVisibility": None, "labelVisibility": "on", "labelText": "B"},
    ]
    target = encoded.payload["diagramOptions"]["annotations"]["sets"][0]["annotations"][0]["target"]
    assert target == {"kind": "featureIdentity", "recordKey": "k", "biologicalFeatureId": "faaaaaaaa",
                      "envelope": "segments", "circularPath": "shortest"}
    decoded = decode_canonical_request(
        encoded.payload,
        resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
        output_directory=tmp_path / "output",
    )
    assert decoded.options.feature_overrides == request.options.feature_overrides
    assert decoded.options.annotations == request.options.annotations


def test_schema8_request_reads_without_feature_overrides_and_writes_schema9(
    tmp_path: Path,
) -> None:
    source = _source_file(tmp_path / "source.gbk")
    encoded = encode_canonical_request(
        LinearDiagramRequest(records=(RecordInput(source=GenBankInputSource(source)),))
    )
    resources = _materialize_resources(encoded, tmp_path / "resources")
    decoded = decode_canonical_request(
        _payload_for_schema(encoded, 8), resource_paths=resources, output_directory=tmp_path / "output",
    )
    assert decoded.options.feature_overrides == ()
    promoted = encode_canonical_request(decoded).payload
    assert promoted["schema"] == CANONICAL_REQUEST_SCHEMA
    assert promoted["diagramOptions"]["featureOverrides"] == []


@pytest.mark.parametrize(
    "schema,change,message",
    [
        (8, lambda options: options.update(featureOverrides=[]), "Unknown field"),
        (9, lambda options: options.pop("featureOverrides"), "featureOverrides must be an array"),
        (9, lambda options: options["featureOverrides"][0].update(extra=1), "feature override fields"),
        (9, lambda options: options["featureOverrides"][0].update(
            featureVisibility=None, labelVisibility=None, labelText=None
        ), "at least one edit"),
        (9, lambda options: options["featureOverrides"].append(
            dict(options["featureOverrides"][0], labelText="again")
        ), "Duplicate feature override identity"),
        (9, lambda options: options["featureOverrides"][0].update(labelText="a\tb"), "one non-blank line"),
        (8, lambda options: options.pop("featureOverrides"), "Unsupported annotation target kind"),
    ],
)
def test_feature_overrides_require_schema9_and_the_current_row_shape(
    tmp_path: Path, schema: int, change, message: str
) -> None:
    encoded = encode_canonical_request(_identity_request(_source_file(tmp_path / "source.gbk")))
    payload = copy.deepcopy(encoded.payload)
    payload["schema"] = schema
    _windows_as_region(payload, schema)
    change(payload["diagramOptions"])
    with pytest.raises(CanonicalRequestDecodingError, match=message):
        decode_canonical_request(
            payload,
            resource_paths=_materialize_resources(encoded, tmp_path / "resources"),
            output_directory=tmp_path / "output",
        )


def test_typed_tree_codec_resolves_type_hints_once_per_class(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import typing

    import gbdraw.session_request_codec as codec_module

    members = tuple(
        OrthogroupMember(
            orthogroup_id=f"og_{index}",
            protein_id=f"p_{index}",
            record_index=0,
            feature_index=index,
            record_id="record",
            label=f"label {index}",
            start=index,
            end=index + 3,
            strand=1,
            feature_svg_id=None,
            source_protein_id=None,
        )
        for index in range(200)
    )
    hint = tuple[OrthogroupMember, ...]
    hint_calls = 0
    real_get_type_hints = typing.get_type_hints

    def count_hints(*args, **kwargs):
        nonlocal hint_calls
        hint_calls += 1
        return real_get_type_hints(*args, **kwargs)

    monkeypatch.setattr(codec_module, "get_type_hints", count_hints)

    encoded = codec_module._encode_typed_tree(members)
    decoded = codec_module._decode_typed_tree(
        encoded, hint, path="resource", resource_schema=3
    )
    codec_module._validate_dataclass_contract(
        members[0], path="resource", error="decode"
    )

    assert decoded == members
    assert hint_calls <= 1  # One class, however many nodes.


# The contract check is compiled once per type hint. The expected values below were
# recorded from the interpreting checker it replaced (base a86dd2d74), so they pin
# its semantics: bool is not int, floats are finite, Literal compares the exact
# type, str and bytes are not sequences, and every item of a tuple is checked
# against its first argument, also for tuple[X, Y].
_CONTRACT_HINT_GOLDENS: tuple[tuple[str, object, tuple[object, ...], tuple[bool, ...]], ...] = (
    ("any", Any, (None, 1, "x", pd.DataFrame()), (True, True, True, True)),
    ("object", object, (None, 1, "x"), (True, True, True)),
    ("bool", bool, (True, False, 1, 0, None), (True, True, False, False, False)),
    ("int", int, (1, 0, -3, True, 1.0, "1", None), (True, True, True, False, False, False, False)),
    (
        "float",
        float,
        (1, 1.5, -0.0, True, math.nan, math.inf, -math.inf, "1.5", None),
        (True, True, True, False, False, False, False, False, False),
    ),
    ("str", str, ("", "x", b"x", 1, None), (True, True, False, False, False)),
    ("none", type(None), (None, 0, "", False), (True, False, False, False)),
    (
        "literal-int-str",
        Literal[1, "a"],
        (1, True, 1.0, "a", "b", 2),
        (True, False, False, True, False, False),
    ),
    ("literal-true", Literal[True], (True, 1, 1.0, False), (True, False, False, False)),
    ("literal-float", Literal[0.5], (0.5, 1, "0.5"), (True, False, False)),
    ("optional-int-pipe", int | None, (None, 1, True, 1.5, "1"), (True, True, False, False, False)),
    (
        "optional-float-typing",
        Optional[float],
        (None, 1, 1.5, math.nan, True),
        (True, True, True, False, False),
    ),
    ("union-int-str", Union[int, str], (1, "x", True, 1.5, None), (True, True, False, False, False)),
    (
        "union-literal-float",
        Literal["auto"] | float,
        ("auto", "Auto", 2.0, 2, math.inf, True),
        (True, False, True, True, False, False),
    ),
    (
        "tuple-ellipsis-str",
        tuple[str, ...],
        ((), ("a", "b"), ["a"], ("a", 1), "ab", b"ab", {"a": 1}, None),
        (True, True, True, False, False, False, False, False),
    ),
    ("tuple-int-str", tuple[int, str], ((1, 2), (1, "x"), (1,), ()), (True, False, True, True)),
    ("tuple-bare-typing", Tuple, ((), (1, "x"), [1], "x"), (True, True, True, False)),
    (
        "list-int",
        list[int],
        ([], [1, 2], (1, 2), [1, True], [1.0], "12"),
        (True, True, True, False, False, False),
    ),
    (
        "sequence-float",
        Sequence[float],
        ([1, 2.5], (math.nan,), [True], range(3), bytearray(b"ab")),
        (True, False, False, True, False),
    ),
    ("sequence-abc-int", SequenceABC[int], ([1], [1.0], (True,)), (True, False, False)),
    ("sequence-bare", Sequence, ([], (1,), "x"), (True, True, False)),
    (
        "dict-str-int",
        dict[str, int],
        ({}, {"a": 1}, {"a": True}, {1: 1}, [("a", 1)], None),
        (True, True, False, False, False, False),
    ),
    ("mapping-bare", Mapping, ({}, {"a": object()}, []), (True, True, False)),
    (
        "mapping-abc-str-float",
        MappingABC[str, float],
        ({"a": 1}, {"a": math.nan}, {"a": "1"}),
        (True, False, False),
    ),
    (
        "nested-dict",
        dict[str, dict[str, tuple[float, ...]]],
        (
            {},
            {"a": {}},
            {"a": {"b": (1.0, 2)}},
            {"a": {"b": (1.0, True)}},
            {"a": {"b": [math.inf]}},
            {"a": []},
        ),
        (True, True, True, False, False, False),
    ),
    (
        "tuple-of-optional-literal",
        tuple[Literal["x", "y"] | None, ...],
        ((), ("x", None), ("x", "z"), (None,)),
        (True, True, False, True),
    ),
    ("path", Path, (Path("a"), "a", None), (True, False, False)),
    ("string-hint", "int", (1, "int"), (False, False)),
)


@pytest.mark.parametrize(
    ("hint", "values", "expected"),
    [pytest.param(hint, values, expected, id=name) for name, hint, values, expected in _CONTRACT_HINT_GOLDENS],
)
def test_contract_type_check_keeps_the_recorded_answers(
    hint: object, values: tuple[object, ...], expected: tuple[bool, ...]
) -> None:
    import gbdraw.session_request_codec as codec_module

    assert tuple(codec_module._matches_type(value, hint) for value in values) == expected
    # A second call answers from the compiled checker and must not differ.
    assert tuple(codec_module._matches_type(value, hint) for value in values) == expected


@pytest.mark.parametrize(
    ("hint", "value", "error"),
    [
        pytest.param(Literal["a"], pd.DataFrame({"a": [1]}), ValueError, id="dataframe-literal"),
        pytest.param(float, 10**400, OverflowError, id="huge-int-float"),
    ],
)
def test_contract_type_check_raises_where_it_raised(
    hint: object, value: object, error: type[BaseException]
) -> None:
    import gbdraw.session_request_codec as codec_module

    with pytest.raises(error):
        codec_module._matches_type(value, hint)


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        ({"a": [1, 2]}, {"a": (1, 2)}),
        ({"a": "b"}, {"a": "b"}),
        ({"a": [1, "b"]}, None),
    ],
)
def test_typed_tree_union_selects_the_recorded_branch(
    value: object, expected: object
) -> None:
    import gbdraw.session_request_codec as codec_module

    hint = dict[str, tuple[int, ...]] | dict[str, str]
    if expected is None:
        with pytest.raises(CanonicalRequestDecodingError, match="union contract"):
            codec_module._decode_typed_tree(value, hint, path="p", resource_schema=3)
        return
    decoded = codec_module._decode_typed_tree(value, hint, path="p", resource_schema=3)
    assert decoded == expected
    assert type(decoded["a"]) is type(expected["a"])


def test_typed_tree_decoding_does_not_interpret_hints_per_item(monkeypatch) -> None:
    import gbdraw.session_request_codec as codec_module

    calls = 0
    real_get_origin = typing.get_origin

    def count_get_origin(hint: object) -> object:
        nonlocal calls
        calls += 1
        return real_get_origin(hint)

    monkeypatch.setattr(codec_module, "get_origin", count_get_origin)
    hint = dict[str, tuple[int | None, ...]]

    def count_for(size: int) -> int:
        nonlocal calls
        calls = 0
        value = {"a": [*range(size), None]}
        decoded = codec_module._decode_typed_tree(value, hint, path="p", resource_schema=3)
        assert decoded == {"a": (*range(size), None)}
        return calls

    count_for(3)
    assert count_for(1_000) == count_for(10)
    assert count_for(1_000) < 10


def test_typed_tree_union_keeps_its_branch_order_across_equal_hints() -> None:
    import gbdraw.session_request_codec as codec_module

    # The two unions are equal, but the first branch that takes a list decodes it.
    with pytest.raises(CanonicalRequestDecodingError, match="invalid type"):
        codec_module._decode_typed_tree(
            ["a"], list[int] | tuple[str, ...], path="p", resource_schema=3
        )
    decoded = codec_module._decode_typed_tree(
        ["a"], tuple[str, ...] | list[int], path="p", resource_schema=3
    )
    assert decoded == ("a",)


@dataclass(frozen=True)
class _ContractLongTuple:
    values: tuple[int, ...]


def test_contract_validation_does_not_interpret_hints_per_item(monkeypatch) -> None:
    import gbdraw.session_request_codec as codec_module

    calls = 0
    real_get_origin = typing.get_origin

    def count_get_origin(hint: object) -> object:
        nonlocal calls
        calls += 1
        return real_get_origin(hint)

    monkeypatch.setattr(codec_module, "get_origin", count_get_origin)

    def count_for(size: int) -> int:
        nonlocal calls
        calls = 0
        codec_module._validate_dataclass_contract(
            _ContractLongTuple(tuple(range(size))), path="value", error="decode"
        )
        return calls

    count_for(3)
    assert count_for(1_000) == count_for(10)
    assert count_for(1_000) < 10


def _reachable_contract_hints() -> list[tuple[str, object]]:
    import dataclasses

    import gbdraw.session_request_codec as codec_module

    roots: list[object] = [
        CircularDiagramRequest,
        LinearDiagramRequest,
        CircularBatchRequest,
        *codec_module._TYPED_TREE_CLASSES.values(),
    ]
    seen: set[int] = set()
    found: list[tuple[str, object]] = []
    stack: list[tuple[str, object]] = [(getattr(root, "__name__", repr(root)), root) for root in roots]
    while stack:
        where, hint = stack.pop()
        if id(hint) in seen:
            continue
        seen.add(id(hint))
        found.append((where, hint))
        if isinstance(hint, type) and dataclasses.is_dataclass(hint):
            for name, field_hint in codec_module._class_type_hints(hint).items():
                stack.append((f"{hint.__name__}.{name}", field_hint))
        for arg in typing.get_args(hint):
            if not isinstance(arg, (str, int, float, bool, type(None), type(Ellipsis))):
                stack.append((where, arg))
    return found


def test_every_reachable_contract_hint_is_hashable() -> None:
    hints = _reachable_contract_hints()
    assert len(hints) > 50
    unhashable = []
    for where, hint in hints:
        try:
            hash(hint)
        except TypeError:
            unhashable.append(where)
    assert unhashable == []


def _reencoded(text: str, tmp_path: Path) -> str:
    from gbdraw.session_request_codec import _read_canonical_table, encode_canonical_table

    path = tmp_path / "table.tsv"
    path.write_text(text, encoding="utf-8", newline="")
    return encode_canonical_table(_read_canonical_table(path, context="test"))


def test_canonical_table_read_keeps_floats_exact(tmp_path: Path) -> None:
    # OV-1110: pandas' default float parser reads 2.7300000000000002e-64 as 2.73e-64.
    text = "evalue\tbitscore\n2.7300000000000002e-64\t283.0\n1.81e-82\t1.5\n"
    assert _reencoded(text, tmp_path) == text


@pytest.mark.parametrize(
    "name",
    [
        "BGC0000708-BGC0000713.gbdraw",
        "hepatoplasmataceae_orthogroup.gbdraw",
        "majanivirus_orthogroup.gbdraw",
    ],
)
def test_gallery_comparison_tables_survive_a_read_unchanged(name: str, tmp_path: Path) -> None:
    from gbdraw.session import load_session_document

    path = Path(__file__).resolve().parents[1] / "gbdraw/web/gallery/sessions" / name
    resources = load_session_document(path).resources
    tables = [
        resources.read(resource_id).decode("utf-8")
        for resource_id in resources.descriptors
        if resource_id.startswith("comparison-protein-")
    ]
    assert tables
    for text in tables:
        assert _reencoded(text, tmp_path) == text


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_schema9_region_whose_start_is_greater_than_its_end_is_the_reversed_span(tmp_path: Path, mode: str) -> None:
    # OV-2746: before request schema 10 a region with the larger number first was the reversed span, as the Web read
    # it (v0.14.5); only a schema 10 window whose start is after its end crosses the origin.
    source = _source_file(tmp_path / "record.gbk")
    request_type = LinearDiagramRequest if mode == "linear" else CircularDiagramRequest
    encoded = encode_canonical_request(
        request_type(records=(RecordInput(source=GenBankInputSource(source), region=parse_region_spec("50-300")),))
    )
    resource_paths = _materialize_resources(encoded, tmp_path / "resources")
    payload = _payload_for_schema(encoded, 9)
    payload["records"][0]["region"].update(start=300, end=50, reverseComplement=False)
    decoded = decode_canonical_request(payload, resource_paths=resource_paths, output_directory=tmp_path / "out")
    assert decoded.records[0].windows == (RecordWindow(50, 300, True),)
    # The reader of stored spans that is not a decode (receipts, hashes) reads it the same way, as the Web's promoter
    # writes it.
    assert stored_record_windows(payload["records"][0]) == [
        {"start": 50, "end": 300, "reverseComplement": True, "column": None}
    ]
    windowed = copy.deepcopy(encoded.payload)
    windowed["records"][0]["windows"][0].update(start=300, end=50, reverseComplement=False)
    decoded = decode_canonical_request(windowed, resource_paths=resource_paths, output_directory=tmp_path / "out")
    assert decoded.records[0].windows == (RecordWindow(300, 50, False),)
    assert stored_record_windows(windowed["records"][0]) == [
        {"start": 300, "end": 50, "reverseComplement": False, "column": None}
    ]


_REGION_WINDOW_VECTORS = json.loads(
    (Path(__file__).parent / "fixtures" / "record-region-windows-vectors.json").read_text(encoding="utf-8")
)["cases"]


@pytest.mark.parametrize("case", _REGION_WINDOW_VECTORS, ids=lambda case: case["name"])
def test_a_stored_region_reads_as_the_windows_the_web_promotion_writes(case: dict[str, Any]) -> None:
    """The stored-region twin (tools/twins.json): tests/web/session-request.test.mjs reads the same vectors (OV-2957)."""
    region = case["record"].get("region")
    if case.get("refused"):
        # The Web refuses this stored form at Load as Python refuses it (OV-3000, OV-3057).
        with pytest.raises((ValidationError, CanonicalRequestDecodingError), match=case["pythonRefusal"]):
            RecordInput(
                source=GenBankInputSource(Path("record.gbk")),
                selector=_decode_selector(case["record"]["selector"], path="selector"),
                region=_decode_region(region, path="region"),
            )
        return
    assert stored_record_windows(case["record"]) == case["windows"]
    if (
        isinstance(region, dict)
        and type(region.get("start")) is int
        and type(region.get("end")) is int
        and isinstance(region.get("reverseComplement"), bool)
    ):
        decoded = _decode_region(region, path="region")
        assert decoded is not None
        # The record's selector once decoded: its own, or the region's, which RecordInput lifts onto the record.
        # RecordInput refuses a start or end below 1; those vectors carry no selector.
        if decoded.start >= 1 and decoded.end >= 1:
            selector = RecordInput(
                source=GenBankInputSource(Path("record.gbk")),
                selector=_decode_selector(case["record"].get("selector"), path="selector"),
                region=decoded,
            ).selector
            assert (
                None
                if selector is None
                else {"kind": "recordId", "value": selector.record_id}
                if selector.record_id is not None
                else {"kind": "recordIndex", "index": selector.record_index}
            ) == case["promotedSelector"]
        else:
            assert case["promotedSelector"] is None
        window = case["windows"][0]
        assert (decoded.start, decoded.end, decoded.reverse_complement) == (
            window["start"], window["end"], window["reverseComplement"]
        )
