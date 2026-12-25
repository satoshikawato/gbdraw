from __future__ import annotations

import base64
import copy
import gzip
import json
import re
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame

from gbdraw.session_io import CURRENT_FEATURE_CATALOG_SCHEMA
from gbdraw.analysis.collinearity import (
    CollinearityAnchor,
    CollinearityBlock,
    CollinearityResult,
)
from gbdraw.analysis.protein_colinearity import OrthogroupMember, OrthogroupResult
from gbdraw.circular import circular_main
from gbdraw.linear import linear_main
import gbdraw.session_migration as session_migration
from gbdraw.api.request_render import (
    CurrentRequestArtifacts,
    PreparedDiagramRequest,
    RequestRenderResult,
)
from gbdraw.api.requests import (
    CircularBatchOutputPolicy,
    CircularBatchRequest,
    CircularDiagramRequest,
    GenBankInputSource,
    InMemoryRecordSource,
    LinearDiagramRequest,
    RecordInput,
    RenderOutputRequest,
)
from gbdraw.api.session_compat import (
    adapt_session_request,
    canonical_payload_for_session_decode,
    render_session_compatible_request,
    rewrite_protein_artifact_references,
)
from gbdraw.exceptions import ValidationError
from tests.utils.session_drawing_view import build_mode_scoped_session_document, drawing_view, session_view
from tests.test_session_request_codec import _windows_as_region
from gbdraw.session import (
    SessionConversionError,
    SessionDocument,
    SessionDrawingSpec,
    build_session_document,
    drawings_document_from_legacy,
    load_session_document,
    materialize_session,
    render_session,
    save_session_document,
    session_drawing_artifacts,
    session_to_request,
    upgrade_session_document,
)
from gbdraw.session_io import (
    _SLICE_LEGEND_ROW_LISTS,
    CURRENT_SESSION_VERSION,
    SessionResources,
    split_resource_bytes,
    migrate_persisted_web_state_field_names,
    migrate_session_annotation_targets,
    migrate_session_feature_edits,
    migrate_session_hash_rules,
    source_hash_selector_value,
)
from tests.utils.session_files import (
    embedded_session,
    load_session_mapping,
    read_session_payload,
    write_session_file,
    write_unchecked_session_file,
)
from gbdraw.session_request_codec import (
    CANONICAL_REQUEST_SCHEMA,
    CanonicalRequestEncodingError,
    encode_canonical_request,
)

_RELEASED_SCHEMA_V2_SESSION = (
    Path(__file__).parent
    / "fixtures"
    / "sessions"
    / "BGC0000708-BGC0000713.schema-v2.gbdraw-session.json.gz"
)
_FEATURE_EDITS_V44_SESSION = (
    Path(__file__).parent
    / "fixtures"
    / "sessions"
    / "feature-edits-crop-rc.v44.gbdraw-session.json.gz"
)
_VERSION_39_SESSION = (
    Path(__file__).parent
    / "fixtures"
    / "sessions"
    / "BGC0000708-BGC0000713.v39.gbdraw-session.json.gz"
)
_VERSION_40_LEGACY_ALIGNMENT_SESSION = (
    Path(__file__).parent
    / "fixtures"
    / "sessions"
    / "BGC0000708-BGC0000713.v40-schema5.json"
)
_RELEASE_0_13_0_SESSION = (
    Path(__file__).parent
    / "fixtures"
    / "sessions"
    / "BGC0000708-BGC0000713.v30.gbdraw-session.json.gz"
)
# Record group x translations in the SVG that release 0.13.0 wrote for
# `gbdraw linear --session <_RELEASE_0_13_0_SESSION> -o replay -f svg`
# (`git archive 0.13.0 gbdraw`, run with PYTHONPATH). Record 5 is reverse
# complemented and aligned on its og_1 member like records 2-4.
_RELEASE_0_13_0_RECORD_X = (
    895.3450243728452,
    677.0,
    1015.6834700590497,
    687.4823049181628,
    907.333293702691,
)
# Session 48 of the released v0.14.0 Web app with both modes used, Linear shown.
_TWO_MODE_V48_SESSION = (
    Path(__file__).parent
    / "fixtures"
    / "sessions"
    / "two-mode-linear-shown.v48.gbdraw-session.json.gz"
)
_SYNTHETIC_CONSERVATION_SESSION = (
    Path(__file__).parent
    / "fixtures"
    / "sessions"
    / "synthetic_conservation.gbdraw-session.json.gz"
)


def test_released_session_44_schema_7_catalog_4_is_typed_readable(
    tmp_path: Path,
) -> None:
    source = (
        Path(__file__).parent
        / "fixtures"
        / "sessions"
        / "HmmtDNA_basic_circular.v44-schema7.json.gz"
    )
    document = load_session_document(source)
    assert document.version == 44
    assert document.to_dict()["renderRequest"]["schema"] == 7
    assert document.to_dict()["editorState"]["featureCatalog"]["schema"] == 4
    with materialize_session(document, output_directory=tmp_path) as materialized:
        assert isinstance(session_to_request(materialized), CircularDiagramRequest)


def test_cli_writer_projects_released_web_config_to_session_46_mode_slices() -> None:
    source = {
        "version": 41,
        "ui": {"mode": "circular"},
        "config": {
            "adv": {
                "linear_show_accession": True,
                "linear_show_length": False,
            },
            "recordDisplayDrafts": [
                {
                    "scope": "circular",
                    "sourceUid": "source-1",
                    "selector": "#1",
                    "recordId": "record-1",
                    "topologyOverride": None,
                    "startCoordinate": 3,
                }
            ],
        }
    }

    adjunct, web_file_inventory = (
        session_migration.project_session_adjunct_for_current_write(
            source,
            SessionResources({}, {}),
            source_version=41,
        )
    )

    assert web_file_inventory is None
    assert "config" not in adjunct
    circular = adjunct["modes"]["circular"]["config"]
    linear = adjunct["modes"]["linear"]["config"]
    # The renamed Linear-only fields go to the Linear slice.
    assert linear["adv"] == {
        "linear_accession_visibility": "show",
        "linear_length_visibility": "hide",
    }
    # A draft without a pairwise match style drew ribbons in its shown mode.
    assert circular["adv"] == {"pairwise_match_style": "ribbon"}
    # A record display row goes to the slice of its mode, without the mode.
    assert circular["recordDisplayDrafts"] == [
        {
            "sourceUid": "source-1",
            "selector": "#1",
            "recordId": "record-1",
            "topologyOverride": None,
            "startCoordinate": 3,
            "reverseComplementOverride": None,
            "anchorIntent": None,
        }
    ]
    assert linear["recordDisplayDrafts"] == []
    assert "reverseComplementOverride" not in source["config"][
        "recordDisplayDrafts"
    ][0]


def test_version_39_multiline_conservation_labels_expand_at_compat_boundary() -> None:
    payload = {
        "diagramOptions": {
            "conservationBlastFiles": [
                {"resourceId": "comparison-1", "representation": "file"},
                {"resourceId": "comparison-2", "representation": "file"},
            ],
            "conservationLabels": ["First comparison\nSecond comparison"],
        }
    }

    migrated = canonical_payload_for_session_decode(39, payload)

    assert migrated["diagramOptions"]["conservationLabels"] == [
        "First comparison",
        "Second comparison",
    ]
    assert payload["diagramOptions"]["conservationLabels"] == [
        "First comparison\nSecond comparison"
    ]


@pytest.mark.parametrize("version", (33, CURRENT_SESSION_VERSION))
def test_multiline_conservation_label_migration_is_version_39_only(
    version: int,
) -> None:
    labels = ["First comparison\nSecond comparison"]
    payload = {
        "diagramOptions": {
            "conservationBlastFiles": [
                {"resourceId": "comparison-1", "representation": "file"},
                {"resourceId": "comparison-2", "representation": "file"},
            ],
            "conservationLabels": labels,
        }
    }

    migrated = canonical_payload_for_session_decode(version, payload)

    assert migrated["diagramOptions"]["conservationLabels"] == labels


def test_version_39_multiline_conservation_label_count_mismatch_stays_strict() -> None:
    labels = ["First comparison\nSecond comparison"]
    payload = {
        "diagramOptions": {
            "conservationBlastFiles": [
                {"resourceId": "comparison-1", "representation": "file"},
                {"resourceId": "comparison-2", "representation": "file"},
                {"resourceId": "comparison-3", "representation": "file"},
            ],
            "conservationLabels": labels,
        }
    }

    migrated = canonical_payload_for_session_decode(39, payload)

    assert migrated["diagramOptions"]["conservationLabels"] == labels


@pytest.mark.parametrize(
    "fixture_path",
    (_VERSION_39_SESSION, _VERSION_40_LEGACY_ALIGNMENT_SESSION),
    ids=("legacy-feature-groups", "current-feature-catalog"),
)
def test_released_legacy_alignment_session_promotes_to_current_typed_state(
    fixture_path: Path,
    tmp_path: Path,
) -> None:
    document = load_session_document(fixture_path)
    current_path = tmp_path / f"{fixture_path.stem}.current.gbdraw"

    with materialize_session(document, output_directory=tmp_path) as materialized:
        request = session_to_request(materialized)
        assert isinstance(request, LinearDiagramRequest)
        assert not hasattr(request.options, "align_orthogroup_feature")
        assert request._legacy_similarity_alignment is not None
        assert request._legacy_similarity_alignment.target == "og_1"
        assert request.similarity_alignment is not None
        assert request.similarity_alignment.group_id == "og_1"
        assert request.similarity_alignment.schema == 2
        assert request.layout is not None
        assert [
            (item.record_key, item.x, item.y)
            for item in request.layout.record_translations
        ] == [
            (record.record_key, 0.0, 0.0)
            for record in request.records
        ]
        adapted = adapt_session_request(request, session_drawing_artifacts(document))
        assert not hasattr(adapted.request.options, "align_orthogroup_feature")
        assert adapted.request.similarity_alignment == request.similarity_alignment
        save_session_document(current_path, request)

    current = load_session_document(current_path)
    payload = drawing_view(current.to_dict(), mode="linear")
    serialized = json.dumps(payload)
    assert current.version == CURRENT_SESSION_VERSION
    assert payload["renderRequest"]["schema"] == CANONICAL_REQUEST_SCHEMA
    typed_plan = payload["renderRequest"]["layout"]["similarityAlignment"]
    assert typed_plan["schema"] == 2
    assert "mode" not in typed_plan
    assert all(
        set(decision) == {"recordKey", "status", "rationale", "anchor"}
        for decision in typed_plan["records"]
    )
    assert "alignOrthogroupFeature" not in serialized
    assert "align_orthogroup_feature" not in serialized
    assert "selectedOrthogroupAlignmentFeature" not in serialized
    with materialize_session(current, output_directory=tmp_path) as materialized:
        reloaded = session_to_request(materialized)
    assert isinstance(reloaded, LinearDiagramRequest)
    assert reloaded._legacy_similarity_alignment is None
    assert reloaded.similarity_alignment == request.similarity_alignment
    assert reloaded.layout is not None
    assert reloaded.layout.record_translations == request.layout.record_translations


def test_released_legacy_alignment_session_rejects_conflicting_owners(
    tmp_path: Path,
) -> None:
    payload = json.loads(_VERSION_40_LEGACY_ALIGNMENT_SESSION.read_text())
    payload["orthogroupState"]["selectedOrthogroupAlignmentFeature"] = "og-conflict"
    document = load_session_document(payload)

    with materialize_session(document, output_directory=tmp_path) as materialized:
        with pytest.raises(
            ValidationError,
            match="conflicting similarity alignment owners",
        ):
            session_to_request(materialized)


def test_released_legacy_alignment_cli_writes_current_typed_sidecar(
    tmp_path: Path,
) -> None:
    output_prefix = tmp_path / "legacy-aligned"
    sidecar_path = tmp_path / "legacy-aligned.gbdraw"
    rerendered_prefix = tmp_path / "legacy-aligned-rerendered"

    linear_main(
        [
            "--session",
            str(_VERSION_40_LEGACY_ALIGNMENT_SESSION),
            "--output",
            str(output_prefix),
            "--format",
            "svg",
            "--session_output",
            str(sidecar_path),
        ]
    )

    assert output_prefix.with_suffix(".svg").is_file()
    saved = load_session_document(sidecar_path)
    payload = drawing_view(saved.to_dict(), mode="linear")
    serialized = json.dumps(payload)
    assert saved.version == CURRENT_SESSION_VERSION
    assert payload["renderRequest"]["schema"] == CANONICAL_REQUEST_SCHEMA
    assert payload["renderRequest"]["layout"]["similarityAlignment"]["groupId"] == "og_1"
    assert payload["editorState"]["alignmentResetReceipt"] is None
    assert len(payload["renderRequest"]["layout"]["recordTranslations"]) == 5
    assert "alignOrthogroupFeature" not in serialized
    assert "align_orthogroup_feature" not in serialized
    assert "selectedOrthogroupAlignmentFeature" not in serialized

    linear_main(
        [
            "--session",
            str(sidecar_path),
            "--output",
            str(rerendered_prefix),
            "--format",
            "svg",
        ]
    )

    assert (
        rerendered_prefix.with_suffix(".svg").read_bytes()
        == output_prefix.with_suffix(".svg").read_bytes()
    )


def test_release_0_13_0_session_replays_its_reverse_complemented_alignment(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    session_path = tmp_path / "bgc.gbdraw"
    with gzip.open(_RELEASE_0_13_0_SESSION, "rt", encoding="utf-8") as handle:
        session_path.write_text(handle.read(), encoding="utf-8")
    monkeypatch.chdir(tmp_path)

    linear_main(
        ["--session", str(session_path), "-o", "replay", "-f", "svg", "--save_session"]
    )

    svg = (tmp_path / "replay.svg").read_text(encoding="utf-8")
    record_groups = re.findall(
        r'<g [^>]*data-gbdraw-record-index="(\d+)"[^>]*'
        r'data-record-translation-x="[^"]*"[^>]*transform="([^"]*)"',
        svg,
    )
    assert [int(index) for index, _ in record_groups] == [0, 1, 2, 3, 4]
    record_x = [
        float(re.findall(r"translate\(([-0-9.e]+),", transform)[-1])
        for _, transform in record_groups
    ]
    # Renderer changes since 0.13.0 move the canvas and scale, so compare the
    # offsets between records as fractions of one offset (scale free).
    def relative(values) -> list[float]:
        return [(value - values[0]) / (values[1] - values[0]) for value in values]

    assert relative(record_x) == pytest.approx(
        relative(_RELEASE_0_13_0_RECORD_X), abs=1e-9
    )

    def anchors(request: LinearDiagramRequest) -> list[tuple[object, ...]]:
        assert request.similarity_alignment is not None
        assert request.similarity_alignment.group_id == "og_1"
        return [
            (
                decision.status,
                decision.anchor.biological_feature_id,
                decision.anchor.source_feature_index,
                decision.anchor.stable_feature_svg_id,
            )
            for decision in request.similarity_alignment.records
        ]

    saved = load_session_document(tmp_path / "replay.gbdraw")
    with materialize_session(saved, output_directory=tmp_path) as materialized:
        replayed = session_to_request(materialized, drawing="linear")
    with materialize_session(
        load_session_document(_VERSION_39_SESSION), output_directory=tmp_path
    ) as materialized:
        version_39 = session_to_request(materialized)
    # The 0.13.0 display-frame ID of record 5 binds to the same source feature
    # the version 39 Session of this Gallery diagram names.
    assert anchors(replayed) == anchors(version_39)
    assert anchors(replayed)[4][1] == "f20e4885e"


def test_released_legacy_alignment_session_rejects_ambiguous_group_metadata(
    tmp_path: Path,
) -> None:
    payload = _embedded(load_session_document(_VERSION_39_SESSION))
    target = "ambiguous-legacy-target"
    payload["orthogroupState"]["selectedOrthogroupAlignmentFeature"] = target
    payload["orthogroupState"]["groups"][0]["members"][0]["label"] = target
    payload["orthogroupState"]["groups"][1]["members"][0]["label"] = target
    for comparison in payload["renderRequest"]["comparisons"]:
        settings = comparison.get("settings", {})
        if settings.get("alignOrthogroupFeature") is not None:
            settings["alignOrthogroupFeature"] = target
    document = load_session_document(payload)

    with materialize_session(document, output_directory=tmp_path) as materialized:
        with pytest.raises(
            ValidationError,
            match="absent or ambiguous",
        ):
            session_to_request(materialized)


def _linear_request(
    tmp_path: Path,
    *,
    output_prefix: str = "session-compatible",
) -> LinearDiagramRequest:
    record = SeqRecord(
        Seq("ATGCGCAT"),
        id="record",
        annotations={"molecule_type": "DNA"},
    )
    return LinearDiagramRequest(
        records=(
            RecordInput(
                source=InMemoryRecordSource(record),
                record_key="record-1",
            ),
        ),
        output=RenderOutputRequest(
            output_prefix=output_prefix,
            output_directory=tmp_path,
        ),
    )


def test_session_adapter_passes_plain_prepared_request_to_current_renderer(
    tmp_path: Path,
    monkeypatch,
) -> None:
    request = _linear_request(tmp_path)
    session_artifacts = build_session_document(request)
    captured: list[type[PreparedDiagramRequest]] = []

    def fake_render(
        prepared: PreparedDiagramRequest,
        **_kwargs,
    ) -> RequestRenderResult:
        captured.append(type(prepared))
        return RequestRenderResult(
            mode=prepared.mode,
            request=prepared.request,
            records=prepared.records,
            drawing=prepared.drawing,
            output_paths=(),
            linear_metadata=prepared.linear_metadata,
            losat_cache_entries=prepared.losat_cache_entries,
            losat_derived_cache_entries=prepared.losat_derived_cache_entries,
            protein_identity_manifest=prepared.protein_identity_manifest,
        )

    monkeypatch.setattr(
        "gbdraw.api.session_compat.render_prepared_request",
        fake_render,
    )

    result = render_session_compatible_request(request, _drawing(session_artifacts))

    assert captured == [PreparedDiagramRequest]
    assert isinstance(result, RequestRenderResult)


def _released_canonical_session(
    tmp_path: Path,
    *,
    version: int,
    request_schema: int,
) -> dict[str, object]:
    data = build_mode_scoped_session_document(
        _linear_request(tmp_path, output_prefix=f"released-v{version}")
    )
    data["version"] = version
    payload = data["renderRequest"]
    assert isinstance(payload, dict)
    payload["schema"] = request_schema
    _windows_as_region(payload, request_schema)
    payload["diagramOptions"].pop("featureOverrides", None)
    if request_schema < 7:
        for record in payload["records"]:
            record.pop("display", None)
        payload["diagramOptions"].pop("featurePlacements", None)
    payload.pop("grouping", None)
    records = payload["records"]
    assert isinstance(records, list)
    for record in records:
        assert isinstance(record, dict)
        record.pop("cardinality", None)
    if request_schema == 1:
        records[0].pop("recordKey", None)
    nested_output = payload["diagramOptions"].get("output")
    if isinstance(nested_output, dict):
        nested_output["outputPrefix"] = "ignored-legacy-prefix"
    return data


def _embedded(document: SessionDocument) -> dict[str, Any]:
    """``document`` as a payload with its resources' bytes embedded."""

    return embedded_session(document.to_dict(), document.resources.sources)


def _with_bytes(entry: dict[str, Any], content: bytes) -> dict[str, Any]:
    """An embedded resource entry holding ``content`` instead of its bytes."""

    return {
        **{key: value for key, value in entry.items() if key != "checksum"},
        "size": len(content),
        "encoding": "base64",
        "data": base64.b64encode(content).decode("ascii"),
    }


def _split_for_resources(payload: dict[str, Any]) -> tuple[Any, Any]:
    """The descriptors and byte sources of an embedded payload, as ``SessionResources`` takes them."""

    document, sources = split_resource_bytes(payload)
    return document["resources"], sources


def _drawing(data: dict[str, Any] | SessionDocument):
    """The only drawing of a validated Session, as the adapter reads it."""

    return session_drawing_artifacts(load_session_document(data))


def _released_cli_session(
    tmp_path: Path,
    *,
    version: int,
) -> dict[str, object]:
    source_path = tmp_path / f"released-v{version}.gb"
    record = SeqRecord(
        Seq("ATGCGCAT"),
        id=f"released-v{version}",
        annotations={"molecule_type": "DNA"},
    )
    SeqIO.write(record, source_path, "genbank")
    source_bytes = source_path.read_bytes()
    embedded = {
        "name": source_path.name,
        "type": "application/octet-stream",
        "size": len(source_bytes),
        "lastModified": 0,
        "data": base64.b64encode(source_bytes).decode("ascii"),
    }
    return {
        "format": "gbdraw-session",
        "version": version,
        "createdAt": "2026-07-30T00:00:00Z",
        "config": {
            "form": {"prefix": f"released-v{version}"},
            "adv": {},
        },
        "ui": {"mode": "linear", "lInputType": "gb"},
        "files": {"linearSeqs": [{"gb": embedded}]},
        "cliInvocation": {
            "schema": 1,
            "mode": "linear",
            "args": [
                "--gbk",
                source_path.name,
                "--format",
                "svg",
                "--no-gc",
                "--no-skew",
                "--legend",
                "none",
            ],
            "renderFormats": ["svg"],
            "fileBindings": [
                {
                    "argIndex": 1,
                    "slot": "files.linearSeqs[0].gb",
                    "name": source_path.name,
                }
            ],
            "generatedBy": "gbdraw",
        },
    }


def _orthogroup_result_with_reference(reference: str) -> OrthogroupResult:
    member = OrthogroupMember(
        orthogroup_id="OG1",
        protein_id=reference,
        record_index=0,
        feature_index=0,
        record_id="record",
        label="Protein",
        start=0,
        end=8,
        strand=1,
        feature_svg_id="feature-1",
        source_protein_id=reference,
    )
    return OrthogroupResult(
        orthogroups={"OG1": [member]},
        member_by_protein_id={reference: member},
    )


def _collinearity_result_with_reference(reference: str) -> CollinearityResult:
    anchor = CollinearityAnchor(
        query_protein_id=reference,
        subject_protein_id="current-protein",
        query_record_index=0,
        subject_record_index=0,
        query_order=0,
        subject_order=1,
        query_start=0,
        query_end=3,
        subject_start=4,
        subject_end=7,
        identity=95.0,
        evalue=1e-20,
        bitscore=100.0,
        alignment_length=3,
        query_feature_svg_id="feature-1",
        subject_feature_svg_id="feature-2",
        source="precomputed",
        query_unit_id="unit-1",
        subject_unit_id="unit-2",
        query_unit_kind="cds",
        subject_unit_kind="cds",
        query_locus_id=None,
        subject_locus_id=None,
        query_display_name="Query",
        subject_display_name="Subject",
    )
    return CollinearityResult(
        blocks=(
            CollinearityBlock(
                block_id="block-1",
                query_record_index=0,
                subject_record_index=0,
                orientation="plus",
                score=100.0,
                anchors=(anchor,),
            ),
        ),
    )


def test_unresolved_session_batch_preflights_all_resolved_outputs(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = tuple(
        SeqRecord(
            Seq("ATGCGCAT"),
            id=record_id,
            annotations={"molecule_type": "DNA"},
        )
        for record_id in ("first", "second")
    )
    output_prefix = tmp_path / "diagram"
    request = CircularBatchRequest(
        records=tuple(
            RecordInput(
                source=InMemoryRecordSource(record),
                record_key=f"record-{index}",
            )
            for index, record in enumerate(records, start=1)
        ),
        output_policy=CircularBatchOutputPolicy(output_prefix=output_prefix),
    )
    session_artifacts = build_session_document(request)
    second_output = tmp_path / "diagram_2.svg"
    second_output.write_text("occupied", encoding="utf-8")
    monkeypatch.setattr(
        "gbdraw.api.session_compat._build_request_plan_diagram",
        lambda _plan, **_kwargs: pytest.fail(
            "resolved session batch outputs must be preflighted before building"
        ),
    )

    with pytest.raises(ValidationError, match="already exist"):
        render_session_compatible_request(request, _drawing(session_artifacts))

    assert not (tmp_path / "diagram_1.svg").exists()
    assert second_output.read_text(encoding="utf-8") == "occupied"


def test_rewrite_protein_artifact_references_rejects_key_collisions() -> None:
    with pytest.raises(ValidationError, match="duplicate key"):
        rewrite_protein_artifact_references(
            {"legacy-a": 1, "legacy-b": 2},
            {"legacy-a": "h_same", "legacy-b": "h_same"},
        )


def test_rewrite_protein_artifact_references_updates_compound_ids() -> None:
    query_id = "p_r_old_0_9_1_deadbeefdead"
    subject_id = "p_r_other_10_19_1_cafebabecafe"

    rewritten = rewrite_protein_artifact_references(
        {
            "query_protein_id": f"{query_id};{subject_id}",
            "supporting_edge": f"{query_id}->{subject_id}:rbh",
        },
        {
            query_id: "h_aaaaaaaaaaaaaaaaaaaaaaaaaa",
            subject_id: "h_bbbbbbbbbbbbbbbbbbbbbbbbbb",
        },
    )

    assert rewritten == {
        "query_protein_id": (
            "h_aaaaaaaaaaaaaaaaaaaaaaaaaa;h_bbbbbbbbbbbbbbbbbbbbbbbbbb"
        ),
        "supporting_edge": (
            "h_aaaaaaaaaaaaaaaaaaaaaaaaaa->h_bbbbbbbbbbbbbbbbbbbbbbbbbb:rbh"
        ),
    }


@pytest.mark.parametrize("compound", [False, True], ids=["exact", "compound"])
def test_feature_analysis_ids_fail_closed_across_protein_request_artifacts(
    compound: bool,
    tmp_path: Path,
) -> None:
    base_request = _linear_request(tmp_path)
    # Two records, so the ordered protein table has its pair (OV-977).
    second = SeqRecord(Seq("ATGCGCAT"), id="second", annotations={"molecule_type": "DNA"})
    base_request = replace(
        base_request,
        records=(
            *base_request.records,
            RecordInput(source=InMemoryRecordSource(second), record_key="record-2"),
        ),
    )
    session = build_mode_scoped_session_document(base_request)
    session["version"] = 33
    feature_analysis_id = f"f_{'a' * 64}"
    value = (
        f"record@instance|alias~{feature_analysis_id}"
        if compound
        else feature_analysis_id
    )
    options = replace(
        base_request.options,
        protein_comparisons=(
            DataFrame({"query_protein_id": [value]}),
        ),
    )
    request = replace(base_request, options=options)

    with pytest.raises(
        ValidationError,
        match="no verified session artifact resolved",
    ):
        adapt_session_request(request, _drawing(session))


def test_session_adaptation_scans_each_protein_artifact_string_once(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    import gbdraw.api.session_compat as session_compat

    base_request = _linear_request(tmp_path)
    # Two records, so the protein table has its pair (OV-977).
    second = SeqRecord(Seq("ATGCGCAT"), id="second", annotations={"molecule_type": "DNA"})
    base_request = replace(
        base_request,
        records=(
            *base_request.records,
            RecordInput(source=InMemoryRecordSource(second), record_key="record-2"),
        ),
    )
    # A Session 33 holds the one-request layout of 46-48, not the drawings of 49.
    session = build_mode_scoped_session_document(base_request)
    session["version"] = 33
    # Each string holds both prefixes and matches neither pattern.
    texts = [f"p_f_{index}" for index in range(20)]
    request = replace(
        base_request,
        options=replace(
            base_request.options,
            protein_comparisons=(DataFrame({"query_protein_id": texts}),),
        ),
    )
    scans: dict[str, int] = {}

    class CountingPattern:
        def __init__(self, pattern: re.Pattern[str]) -> None:
            self._pattern = pattern

        def search(self, text: str) -> re.Match[str] | None:
            scans[text] = scans.get(text, 0) + 1
            return self._pattern.search(text)

        def finditer(self, text: str) -> Any:
            scans[text] = scans.get(text, 0) + 1
            return self._pattern.finditer(text)

    for name in ("_LEGACY_PROTEIN_REFERENCE_RE", "_FEATURE_ANALYSIS_REFERENCE_RE"):
        monkeypatch.setattr(
            session_compat, name, CountingPattern(getattr(session_compat, name))
        )

    adapt_session_request(request, _drawing(session))

    # One scan reads each string with each pattern once; the check for
    # unresolved IDs reuses it when no ID is rewritten.
    assert scans == {text: 2 for text in texts}


@pytest.mark.parametrize("compound", [False, True], ids=["exact", "compound"])
@pytest.mark.parametrize(
    "owner",
    ["orthogroup-result", "collinearity-result"],
)
def test_typed_protein_results_fail_closed_for_unresolved_analysis_ids(
    owner: str,
    compound: bool,
    tmp_path: Path,
) -> None:
    base_request = _linear_request(tmp_path)
    session = _released_canonical_session(
        tmp_path,
        version=33,
        request_schema=2,
    )
    feature_analysis_id = f"f_{'b' * 64}"
    reference = (
        f"record@instance|alias~{feature_analysis_id}"
        if compound
        else feature_analysis_id
    )
    if owner == "orthogroup-result":
        options = replace(
            base_request.options,
            orthogroups=_orthogroup_result_with_reference(reference),
        )
    else:
        options = replace(
            base_request.options,
            collinearity_blocks=_collinearity_result_with_reference(reference),
        )
    request = replace(base_request, options=options)

    with pytest.raises(
        ValidationError,
        match="no verified session artifact resolved",
    ):
        adapt_session_request(request, _drawing(session))


@pytest.mark.parametrize(
    ("version", "request_schema"),
    (
        (27, None),
        (28, None),
        (29, None),
        (30, None),
        (31, 1),
        (32, 2),
        (33, 2),
    ),
    ids=lambda value: f"v{value}" if isinstance(value, int) else "cli",
)
def test_released_session_versions_write_current_reloadable_sidecars(
    tmp_path: Path,
    version: int,
    request_schema: int | None,
) -> None:
    source_session = (
        _released_cli_session(tmp_path, version=version)
        if request_schema is None
        else _released_canonical_session(
            tmp_path,
            version=version,
            request_schema=request_schema,
        )
    )
    session_path = tmp_path / f"released-v{version}.gbdraw"
    session_path.write_text(json.dumps(source_session), encoding="utf-8")
    output_prefix = tmp_path / f"rendered-v{version}"
    sidecar_path = tmp_path / f"rendered-v{version}.gbdraw"

    linear_main(
        [
            "--session",
            str(session_path),
            "--output",
            str(output_prefix),
            "--format",
            "svg",
            "--session_output",
            str(sidecar_path),
        ]
    )

    assert output_prefix.with_suffix(".svg").is_file()
    saved = load_session_document(sidecar_path)
    assert saved.version == CURRENT_SESSION_VERSION
    assert drawing_view(saved.to_dict(), mode="linear")["renderRequest"]["schema"] == CANONICAL_REQUEST_SCHEMA

    replay_directory = tmp_path / "replay"
    with materialize_session(saved, output_directory=replay_directory) as materialized:
        replayed = render_session(materialized)

    assert replayed.output_paths == (
        replay_directory / f"rendered-v{version}.svg",
    )
    assert replayed.output_paths[0].is_file()


def test_supported_v32_session_replays_through_compatibility_adapter(
    tmp_path: Path,
) -> None:
    legacy_raw = {
        "schema": 2,
        "kind": "raw-losat",
        "key": "legacy-protein-key",
        "text": "p_r_old\tp_r_other\n",
        "program": "blastp",
        "outfmt": "6",
        "args": [],
        "queryCanonicalHash": "old-query",
        "subjectCanonicalHash": "old-subject",
    }
    legacy_derived = {
        "schema": 1,
        "kind": "derived-losatp-payload",
        "key": "legacy-derived-key",
        "mode": "orthogroup",
        "payload": {"groups": []},
    }
    data = build_mode_scoped_session_document(_linear_request(tmp_path))
    data["version"] = 32
    data["losatCache"] = {"entries": [legacy_raw]}
    data["losatDerivedCache"] = {"entries": [legacy_derived]}
    document = load_session_document(data)

    with materialize_session(document, output_directory=tmp_path) as materialized:
        result = render_session(materialized)

    assert isinstance(result, RequestRenderResult)
    assert result.output_paths == (tmp_path / "session-compatible.svg",)
    assert result.output_paths[0].is_file()
    assert result.migration_report.protein_raw_candidates
    # OV-1143: a request without a LOSATP search tries no candidate, which stays pending.
    assert result.migration_report.protein_raw_candidates[0]["state"] == "pending"
    assert result.migration_report.protein_derived_evidence == (legacy_derived,)
    assert not result.migration_report.protein_id_map


def test_released_schema_v2_fixture_promotes_to_current_typed_artifacts(
    tmp_path: Path,
) -> None:
    document = load_session_document(_RELEASED_SCHEMA_V2_SESSION)

    with materialize_session(document, output_directory=tmp_path) as materialized:
        adapted = adapt_session_request(
            session_to_request(materialized),
            session_drawing_artifacts(document),
        )

    protein_entries = tuple(
        entry
        for entry in adapted.artifacts.losat_cache_entries
        if entry.get("identityKind") == "protein"
    )
    assert document.version == 33
    assert len(protein_entries) == 25
    assert {entry["schema"] for entry in protein_entries} == {4}
    assert adapted.migration_report.protein_id_map
    # OV-3561: the other 9 candidates are second copies of searches these answer; they leave, as after a Web
    # Generate, and the legacy derived evidence with them.
    assert adapted.migration_report.protein_raw_candidates == ()
    assert adapted.migration_report.protein_derived_evidence == ()


def test_released_schema_v2_typed_alignment_survives_protein_artifact_promotion(
    tmp_path: Path,
) -> None:
    document = load_session_document(_RELEASED_SCHEMA_V2_SESSION)

    with materialize_session(document, output_directory=tmp_path) as materialized:
        request = session_to_request(materialized)
        adapted = adapt_session_request(request, session_drawing_artifacts(document))

    adapted_options = adapted.request.options
    assert adapted.request.similarity_alignment == request.similarity_alignment
    assert adapted_options.orthogroups is not None
    assert adapted_options.linear_comparisons
    assert adapted.migration_report.protein_id_map


# Rows (zero-based) of records 1-5, out of record order and with two records in a row: records 2 and 3 share the top
# row, records 1 and 4 the next. A Session 33 writer could save them: its stored comparisons (#1-#2, #3-#4, #4-#5; the
# fixture's #2-#3 is dropped, as two records of one row have none) each join two adjacent rows.
_ROWS_OUT_OF_RECORD_ORDER = (1, 0, 0, 1, 2)


class _StopBeforeSearch(Exception):
    pass


@pytest.mark.parametrize("mode", ["pairwise", "collinear"])
def test_legacy_losatp_candidates_are_tried_on_the_row_pairs_the_run_searches(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, mode: str
) -> None:
    """OV-3883: the released Session 33 (every directed record pair has a legacy candidate) with rows that do not
    hold one record each in record order, in the Linear layout shape the Session 33 writer wrote (``recordGapPx`` and
    ``multiRecordPositions``, ``_encode_layout`` of 6b89c7814 on main, #307). The candidates promote on exactly the
    searches a LOSATP run in the Session's mode plans on these rows, not on the consecutive records, so the next run
    reads them instead of searching again. The Session still renders."""

    import gbdraw.analysis.collinearity as collinearity_module
    import gbdraw.analysis.protein_colinearity as protein_module
    from gbdraw.api import LinearDiagramOptions, LosatSearchOptions
    from gbdraw.api.request_render import build_request_plan_diagram, plan_request

    planned: list[tuple[int, int]] = []

    def stop_before_search(
        _records: object, _extraction: object, specs: tuple[tuple[int, int], ...], **_kwargs: object
    ) -> None:
        planned.extend((int(query), int(subject)) for query, subject in specs)
        raise _StopBeforeSearch

    monkeypatch.setattr(protein_module, "_search_losatp_record_pairs", stop_before_search)
    monkeypatch.setattr(collinearity_module, "_search_losatp_record_pairs", stop_before_search)

    session = read_session_payload(_RELEASED_SCHEMA_V2_SESSION)
    session["config"]["losat"]["blastp"]["mode"] = mode
    session["renderRequest"]["comparisons"] = [
        comparison
        for comparison in session["renderRequest"]["comparisons"]
        if (comparison.get("queryRecordIndex"), comparison.get("subjectRecordIndex")) != (1, 2)
    ]
    session["renderRequest"]["layout"] = {
        "recordGapPx": 24.0,
        "multiRecordPositions": [f"#{index + 1}@{row + 1}" for index, row in enumerate(_ROWS_OUT_OF_RECORD_ORDER)],
    }
    path = tmp_path / "rows.gbdraw"
    write_unchecked_session_file(path, session)
    document = load_session_document(path)
    with materialize_session(document, output_directory=tmp_path) as materialized:
        adapted = adapt_session_request(session_to_request(materialized), session_drawing_artifacts(document))
        replayed = adapted.request
        assert isinstance(replayed, LinearDiagramRequest)
        run = LinearDiagramRequest(
            records=replayed.records,
            options=LinearDiagramOptions(
                losat_search=LosatSearchOptions(program="losatp", losatp_mode=mode),
                collinear_infer_orthogroups=replayed.options.collinear_infer_orthogroups,
                collinearity_search_scope=replayed.options.collinearity_search_scope,
            ),
            layout=replayed.layout,
        )
        with pytest.raises(_StopBeforeSearch):
            build_request_plan_diagram(plan_request(run))
        render_session(materialized)

    promoted = {
        (entry["queryRecordInstanceKey"], entry["subjectRecordInstanceKey"])
        for entry in adapted.artifacts.losat_cache_entries
        if entry.get("identityKind") == "protein"
    }
    assert promoted == {(f"record-{query + 1}", f"record-{subject + 1}") for query, subject in planned}
    # The rows are not the record order: the run searches pairs of records that are not consecutive.
    assert any(abs(query - subject) > 1 for query, subject in planned)


def test_released_schema_v2_fixture_cli_sidecar_is_current_and_rerenders(
    tmp_path: Path,
) -> None:
    output_prefix = tmp_path / "released-replay"
    sidecar_path = tmp_path / "released-replay.gbdraw"

    linear_main(
        [
            "--session",
            str(_RELEASED_SCHEMA_V2_SESSION),
            "--output",
            str(output_prefix),
            "--format",
            "svg",
            "--session_output",
            str(sidecar_path),
        ]
    )

    assert output_prefix.with_suffix(".svg").is_file()
    saved = load_session_document(sidecar_path)
    # The drawings that the move lists: the Linear one, and a Circular one only
    # when its settings differ from the defaults.
    views = {drawing["mode"]: drawing_view(saved.to_dict(), drawing["id"]) for drawing in saved.to_dict()["drawings"]}
    payload = views["linear"]
    assert saved.version == CURRENT_SESSION_VERSION
    assert payload["renderRequest"]["schema"] == CANONICAL_REQUEST_SCHEMA
    assert "config" not in payload
    for mode, view in views.items():
        adv = view["modes"][mode]["config"]["adv"]
        assert "depth_tick_interval" not in adv
        assert all("tick_interval" not in track for track in adv["depth_tracks"])
    assert (
        "collinearMaxGeneGap"
        not in payload["modes"]["linear"]["config"]["losat"]["blastp"]
    )

    rerendered_prefix = tmp_path / "released-rerender"
    linear_main(
        [
            "--session",
            str(sidecar_path),
            "--output",
            str(rerendered_prefix),
            "--format",
            "svg",
        ]
    )
    assert rerendered_prefix.with_suffix(".svg").is_file()


def test_version_39_typed_replay_retains_dormant_comparison_resource(
    tmp_path: Path,
) -> None:
    source_document = load_session_document(_VERSION_39_SESSION)
    source_payload = _embedded(source_document)
    record_uids = [
        str(row["uid"])
        for row in source_payload["config"]["linearRecordLayout"]["rows"]
    ]
    sequence_files = []
    for uid, record in zip(
        record_uids,
        source_payload["renderRequest"]["records"],
        strict=True,
    ):
        resource_id = str(record["source"]["resourceId"])
        entry = dict(source_payload["resources"][resource_id])
        entry["name"] = f"{uid}.gb"
        sequence_files.append({"uid": uid, "gb": entry})
    dormant_bytes = b"query\tsubject\t97\n"
    dormant_file = {
        "name": "retained-non-adjacent.tsv",
        "type": "text/tab-separated-values",
        "size": len(dormant_bytes),
        "lastModified": 0,
        "encoding": "base64",
        "data": base64.b64encode(dormant_bytes).decode("ascii"),
    }
    migration_source = {
        "config": source_payload["config"],
        "ui": source_payload["ui"],
        "webFiles": source_payload["webFiles"],
        "resources": source_payload["resources"],
        "files": {
            "linearSeqs": sequence_files,
            "linearComparisons": [
                {
                    "id": "dormant-v39-upload",
                    "queryUid": record_uids[0],
                    "subjectUid": record_uids[2],
                    "source": "upload",
                    "file": dormant_file,
                }
            ],
        },
    }
    split_source, split_sources = split_resource_bytes(migration_source)
    adjunct, web_file_inventory = (
        session_migration.project_session_adjunct_for_current_write(
            migration_source,
            SessionResources(split_source["resources"], split_sources),
            source_version=39,
        )
    )
    # The projection of a Session 39 splits its flat draft into both modes'
    # slices (Session 48's layout). A Session 49 drawing holds its own mode's
    # slice and input type only, so the Linear replay takes the Linear ones;
    # the dormant comparison lives in that slice's plan and in the Web file
    # inventory.
    linear_state = {
        **adjunct,
        "modes": {"linear": adjunct["modes"]["linear"]},
        "ui": {key: value for key, value in adjunct["ui"].items() if key != "cInputType"},
    }

    with materialize_session(source_document, output_directory=tmp_path) as materialized:
        rewritten = build_session_document(
            drawings=[SessionDrawingSpec(session_to_request(materialized), state=linear_state)],
            web_file_inventory=web_file_inventory,
        )

    rewritten = drawing_view(_embedded(rewritten), mode="linear")
    assert rewritten["modes"]["linear"]["config"]["linearComparisonPlan"]["edges"] == [
        {
            "id": "dormant-v39-upload",
            "queryUid": record_uids[0],
            "subjectUid": record_uids[2],
            "included": False,
            "fileActive": False,
            "losatFilenameActive": False,
            "source": "upload",
            "losatFilename": "",
        }
    ]
    comparison_bindings = rewritten["webFiles"]["bindings"]["linearComparisons"]
    assert [set(binding) for binding in comparison_bindings] == [{"id", "file"}]
    retained_resource_id = comparison_bindings[0]["file"]["resourceId"]
    assert base64.b64decode(
        rewritten["resources"][retained_resource_id]["data"]
    ) == dormant_bytes
    assert sum(
        base64.b64decode(resource["data"]) == dormant_bytes
        for resource in rewritten["resources"].values()
    ) == 1


def test_current_typed_replay_retains_web_only_conservation_fastas(
    tmp_path: Path,
) -> None:
    # The CLI re-save upgrades first and replays each drawing's own view.
    source_document = upgrade_session_document(
        load_session_document(_SYNTHETIC_CONSERVATION_SESSION), temporary_directory=tmp_path
    ).document
    source_payload = drawing_view(_embedded(source_document), mode="circular")
    source_web_files = source_payload["webFiles"]
    source_resources = source_payload["resources"]
    source_ids = source_web_files["conservationLosatFastaSources"]
    expected_data = [source_resources[resource_id]["data"] for resource_id in source_ids]
    expected_names = [
        source_web_files["resourceOriginalNames"][resource_id]
        for resource_id in source_ids
    ]

    adjunct, web_file_inventory = (
        session_migration.project_session_adjunct_for_current_write(
            source_payload,
            SessionResources(*_split_for_resources(source_payload)),
            source_version=source_document.version,
        )
    )
    assert web_file_inventory is not None

    with materialize_session(source_document, output_directory=tmp_path) as materialized:
        rewritten = _embedded(build_session_document(
            drawings=[SessionDrawingSpec(session_to_request(materialized, drawing="circular"), state=adjunct)],
            web_file_inventory=web_file_inventory,
        ))

    rewritten = drawing_view(rewritten, mode="circular")
    rewritten_web_files = rewritten["webFiles"]
    rewritten_resources = rewritten["resources"]
    assert rewritten["editorState"]["featureCatalog"]["schema"] == CURRENT_FEATURE_CATALOG_SCHEMA
    assert all(
        "anchorProfile" in feature
        for item in rewritten["editorState"]["featureCatalog"]["items"]
        for feature in item["biologicalFeatures"]
    )
    rewritten_ids = rewritten_web_files["conservationLosatFastaSources"]
    fasta_bindings = rewritten_web_files["bindings"]["c_conservation_fastas"]
    assert rewritten_ids == [binding["resourceId"] for binding in fasta_bindings]
    assert [rewritten_resources[resource_id]["data"] for resource_id in rewritten_ids] == (
        expected_data
    )
    assert [
        rewritten_web_files["resourceOriginalNames"][resource_id]
        for resource_id in rewritten_ids
    ] == expected_names


def test_released_schema_v2_fixture_sidecar_collision_is_atomic(
    tmp_path: Path,
) -> None:
    output_prefix = tmp_path / "released-replay"
    sidecar_path = tmp_path / "occupied.gbdraw"
    sidecar_path.write_text("keep this session", encoding="utf-8")

    with pytest.raises(ValidationError, match="Session output already exists"):
        linear_main(
            [
                "--session",
                str(_RELEASED_SCHEMA_V2_SESSION),
                "--output",
                str(output_prefix),
                "--format",
                "svg",
                "--session_output",
                str(sidecar_path),
            ]
        )

    assert sidecar_path.read_text(encoding="utf-8") == "keep this session"
    assert not output_prefix.with_suffix(".svg").exists()


def test_session_adapter_reads_only_drawings_of_validated_sessions(tmp_path: Path) -> None:
    request = _linear_request(tmp_path)
    data: Any = build_mode_scoped_session_document(request)

    with pytest.raises(ValidationError, match="drawing of a loaded SessionDocument"):
        adapt_session_request(request, data)
    data["version"] = 38
    with pytest.raises(ValidationError, match="Unsupported session version"):
        load_session_document(data)


def test_current_artifact_type_rejects_legacy_cache_schema() -> None:
    with pytest.raises(ValidationError, match="Unsupported current LOSAT artifact"):
        CurrentRequestArtifacts(
            losat_cache_entries=(
                {
                    "schema": 2,
                    "kind": "raw-losat",
                    "key": "legacy-protein-key",
                    "text": "",
                    "program": "blastp",
                },
            )
        )


def test_released_noncanonical_linear_cli_replay_promotes_current_sidecar(
    tmp_path: Path,
) -> None:
    source_path = tmp_path / "legacy-source.gb"
    record = SeqRecord(
        Seq("ATGCGCAT"),
        id="legacy-record",
        annotations={"molecule_type": "DNA"},
    )
    SeqIO.write(record, source_path, "genbank")
    source_bytes = source_path.read_bytes()
    embedded = {
        "name": source_path.name,
        "type": "application/octet-stream",
        "size": len(source_bytes),
        "lastModified": 0,
        "data": base64.b64encode(source_bytes).decode("ascii"),
    }
    legacy_raw = {
        "schema": 2,
        "kind": "raw-losat",
        "key": "legacy-protein-key",
        "text": "p_r_old\tp_r_other\n",
        "program": "blastp",
        "outfmt": "6",
        "args": [],
        "queryCanonicalHash": "old-query",
        "subjectCanonicalHash": "old-subject",
    }
    session = {
        "format": "gbdraw-session",
        "version": 30,
        "createdAt": "2026-07-30T00:00:00Z",
        "config": {
            "form": {"prefix": "legacy"},
            "adv": {
                "depth_tick_interval": 10,
                "depth_tracks": [{"tick_interval": 5}],
            },
            "losat": {"blastp": {"collinearMaxGeneGap": 2}},
        },
        "ui": {"mode": "linear", "lInputType": "gb"},
        "files": {"linearSeqs": [{"gb": embedded}]},
        "losatCache": {"entries": [legacy_raw]},
        "cliInvocation": {
            "schema": 1,
            "mode": "linear",
            "args": [
                "--gbk",
                source_path.name,
                "--format",
                "svg",
                "--no-gc",
                "--no-skew",
                "--legend",
                "none",
            ],
            "renderFormats": ["svg"],
            "fileBindings": [
                {
                    "argIndex": 1,
                    "slot": "files.linearSeqs[0].gb",
                    "name": source_path.name,
                }
            ],
            "generatedBy": "gbdraw",
        },
    }
    session_path = tmp_path / "legacy-v30.gbdraw"
    session_path.write_text(json.dumps(session), encoding="utf-8")
    output_prefix = tmp_path / "legacy-replay"
    sidecar_path = tmp_path / "legacy-replay.gbdraw"

    linear_main(
        [
            "--session",
            str(session_path),
            "--output",
            str(output_prefix),
            "--format",
            "svg",
            "--session_output",
            str(sidecar_path),
        ]
    )

    assert output_prefix.with_suffix(".svg").is_file()
    saved = load_session_document(sidecar_path)
    views = {drawing["mode"]: drawing_view(saved.to_dict(), drawing["id"]) for drawing in saved.to_dict()["drawings"]}
    payload = views["linear"]
    assert saved.version == CURRENT_SESSION_VERSION
    assert payload["renderRequest"]["schema"] == CANONICAL_REQUEST_SCHEMA
    assert "config" not in payload
    for mode, view in views.items():
        adv = view["modes"][mode]["config"]["adv"]
        assert "depth_tick_interval" not in adv
        assert adv["depth_large_tick_interval"] == 10
        assert adv["depth_tracks"] == [{"large_tick_interval": 5}]
        assert view["modes"][mode]["config"]["form"] == {"prefix": "legacy"}
    blastp = payload["modes"]["linear"]["config"]["losat"]["blastp"]
    assert blastp["collinearMaxUnitGap"] == 2
    assert "collinearMaxGeneGap" not in blastp
    assert "losat" not in views.get("circular", {"modes": {"circular": {"config": {}}}})["modes"]["circular"]["config"]

    rerendered_prefix = tmp_path / "legacy-rerender"
    linear_main(
        [
            "--session",
            str(sidecar_path),
            "--output",
            str(rerendered_prefix),
            "--format",
            "svg",
        ]
    )
    assert rerendered_prefix.with_suffix(".svg").is_file()


def test_main_schema1_binding_witness_reads_without_promotion():
    fixture = Path(__file__).parent / 'fixtures/sessions/single.v41-bindings1.json'
    from gbdraw.api import load_session_document
    document = load_session_document(fixture)
    assert document.version == 41
    assert document.to_dict()['webFiles']['bindings']['schema'] == 1
    assert document.to_dict()['renderRequest']['schema'] == 7


_PLACEMENT_VECTOR = json.loads(
    (Path(__file__).parent / "fixtures" / "feature-placement-migration.json").read_text(
        encoding="utf-8"
    )
)


def test_session_41_44_placement_drafts_migrate_to_the_vector_shared_with_the_web_reader() -> None:
    # tests/web/feature-edit-migration.test.mjs checks the same vector against
    # migrateSessionFeaturePlacements.
    source = {"featurePlacementOverrides": json.loads(json.dumps(_PLACEMENT_VECTOR["input"]))}

    migrated = migrate_persisted_web_state_field_names(source)

    assert migrated["featurePlacementOverrides"] == _PLACEMENT_VECTOR["expected"]
    assert source["featurePlacementOverrides"] == _PLACEMENT_VECTOR["input"]
    # A second pass leaves the scoped rows alone.
    assert (
        migrate_persisted_web_state_field_names(migrated)["featurePlacementOverrides"]
        == _PLACEMENT_VECTOR["expected"]
    )


def test_cli_replay_validates_the_sidecar_drafts_before_it_renders(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    session = json.loads(gzip.decompress(_FEATURE_EDITS_V44_SESSION.read_bytes()))
    session["config"]["featurePlacementOverrides"] = {
        key: row
        for key, row in _PLACEMENT_VECTOR["input"].items()
        if row["placement"]["kind"] == "main" or row["placement"]["side"] in {"above", "below"}
    }
    source = tmp_path / "placements.v44.json"
    source.write_text(json.dumps(session), encoding="utf-8")
    split = session_migration.split_draft_into_modes

    def split_without_scopes(draft: Any, **context: Any) -> dict[str, Any]:
        # A split that puts every row in the Circular slice: the sidecar the
        # CLI would write is invalid, so the run fails before any diagram exists.
        result = split(draft, **context)
        result["modes"]["circular"]["config"]["featurePlacementOverrides"] = {
            key: row
            for slice_ in result["modes"].values()
            for key, row in slice_["config"]["featurePlacementOverrides"].items()
        }
        return result

    monkeypatch.setattr(session_migration, "split_draft_into_modes", split_without_scopes)
    sidecar = tmp_path / "out.gbdraw"

    with pytest.raises(ValidationError):
        linear_main(
            [
                "--session", str(source),
                "--output", str(tmp_path / "diagram"),
                "--format", "svg",
                "--session_output", str(sidecar),
            ]
        )

    assert not sidecar.exists()
    assert not (tmp_path / "diagram.svg").exists()


# Sessions saved by main (feature-placements.provenance.json): ND1 on a lane, ND2 Main.
@pytest.mark.parametrize(
    ("mode", "main", "lane_side"),
    [("circular", circular_main, "outward"), ("linear", linear_main, "above")],
)
def test_session_44_placement_drafts_survive_the_cli_sidecar(
    tmp_path: Path, mode: str, main: Any, lane_side: str
) -> None:
    fixture = (
        Path(__file__).parent
        / "fixtures"
        / "sessions"
        / f"feature-placements-{mode}.v44.gbdraw-session.json.gz"
    )
    source = json.loads(gzip.decompress(fixture.read_bytes()))
    assert source["version"] == 44
    record_key = source["renderRequest"]["records"][0]["recordKey"]
    sidecar = tmp_path / "replay.gbdraw"

    main(
        [
            "--session", str(fixture),
            "--output", str(tmp_path / "replay"),
            "--format", "svg",
            "--session_output", str(sidecar),
        ]
    )

    assert (tmp_path / "replay.svg").is_file()
    saved = load_session_document(sidecar)
    assert saved.version == CURRENT_SESSION_VERSION

    def key(feature: str) -> str:
        return json.dumps([record_key, feature], separators=(",", ":"))

    lane = {
        "recordKey": record_key,
        "biologicalFeatureId": "f406d90f1",
        "placement": {"kind": "lane", "side": lane_side, "level": 1},
    }
    main_row = {
        "recordKey": record_key,
        "biologicalFeatureId": "fbe3a7c0c",
        "placement": {"kind": "main"},
    }
    # A lane keeps only its own mode's slice. The other mode's slice holds only
    # the Main row, which its mode settings do not make a drawing (PD-OI-090).
    document = saved.to_dict()
    assert [drawing["mode"] for drawing in document["drawings"]] == [mode]
    assert drawing_view(document, mode=mode)["modes"][mode]["config"]["featurePlacementOverrides"] == {
        key("f406d90f1"): lane,
        key("fbe3a7c0c"): main_row,
    }
    assert drawing_view(document, mode=mode)["renderRequest"]["diagramOptions"]["featurePlacements"] == [
        lane,
        main_row,
    ]


def _rename_resource(session: dict[str, Any], old: str, new: str) -> None:
    """Give one resource another ID, as a Web or multi-drawing writer may."""

    def rename(value: Any) -> Any:
        if isinstance(value, list):
            return [rename(item) for item in value]
        if isinstance(value, dict):
            return {
                key: new if key.endswith("esourceId") and item == old else rename(item)
                for key, item in value.items()
            }
        return value

    session["renderRequest"] = rename(session["renderRequest"])
    session["resources"] = {
        new if resource_id == old else resource_id: entry
        for resource_id, entry in session["resources"].items()
    }


def _python_session_with_renamed_ids(tmp_path: Path) -> dict[str, Any]:
    request = CircularDiagramRequest(
        records=(
            RecordInput(
                source=GenBankInputSource(
                    Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
                )
            ),
        ),
        output=RenderOutputRequest(output_prefix="stored"),
    )
    session = build_mode_scoped_session_document(request)
    _rename_resource(session, "record-1-genbank", "genbank-1")
    return session


def _gallery_session(_tmp_path: Path) -> dict[str, Any]:
    # Written by the Web: its table resources keep their uploaded file names.
    path = (
        Path(__file__).parents[1]
        / "gbdraw"
        / "web"
        / "gallery"
        / "sessions"
        / "tobacco-chloroplast.gbdraw"
    )
    return read_session_payload(path)


@pytest.mark.parametrize(
    "make_session",
    [_python_session_with_renamed_ids, _gallery_session],
    ids=["renamed-ids", "web-names"],
)
def test_cli_resave_keeps_the_ids_and_names_of_unchanged_resources(
    tmp_path: Path, make_session: Any
) -> None:
    written = make_session(tmp_path)
    # The Web writes a Session 49 (one drawing); the Python helper builds the 48 view.
    source = session_view(written)
    assert source["renderRequest"]["mode"] == "circular"
    source_path = tmp_path / "source.gbdraw"
    write_session_file(source_path, written)
    sidecar = tmp_path / "resaved.gbdraw"

    circular_main(
        [
            "--session", str(source_path),
            "--output", str(tmp_path / "replay"),
            "--format", "svg",
            "--session_output", str(sidecar),
        ]
    )

    saved = drawing_view(read_session_payload(sidecar))
    # Every input's bytes are unchanged, so every resource keeps its ID,
    # file name and metadata, and the request names the same resources.
    assert saved["resources"] == source["resources"]
    assert saved["renderRequest"]["records"][0]["source"] == (
        source["renderRequest"]["records"][0]["source"]
    )


_FEATURE_EDIT_VECTORS = json.loads(
    (Path(__file__).parent / "fixtures" / "feature-edit-migration-vectors.json").read_text(
        encoding="utf-8"
    )
)["cases"]
_MAIN_FEATURE_EDIT_VECTORS = {
    case["fixture"]: case for case in _FEATURE_EDIT_VECTORS if "fixture" in case
}


@pytest.mark.parametrize(
    "case", _FEATURE_EDIT_VECTORS, ids=[case["name"] for case in _FEATURE_EDIT_VECTORS]
)
def test_rendered_id_feature_edits_migrate_to_the_vectors_shared_with_the_web_reader(
    case: dict[str, Any],
) -> None:
    # Only Python runs these vectors (the Web twin was removed).
    source = json.loads(json.dumps(case["input"]))

    migration = migrate_session_feature_edits(
        source["features"],
        mode=source["mode"],
        catalog=source["catalog"],
        legacy=source.get("legacy"),
    )

    assert {
        "features": migration.features,
        "droppedCount": migration.dropped_count,
        "narrowedVisibilityCount": migration.narrowed_visibility_count,
    } == case["expected"]
    assert source == case["input"]


@pytest.mark.parametrize(
    "fixture",
    sorted(
        fixture
        for fixture, case in _MAIN_FEATURE_EDIT_VECTORS.items()
        if case["input"]["catalog"] is not None
    ),
)
def test_feature_edit_vectors_hold_the_maps_of_the_sessions_saved_by_main(
    fixture: str,
) -> None:
    case = _MAIN_FEATURE_EDIT_VECTORS[fixture]
    session = json.loads(gzip.decompress((Path(__file__).parent / "fixtures" / fixture).read_bytes()))
    assert session["version"] == 44
    assert case["input"]["features"] == session["features"]
    assert case["input"]["mode"] == session["renderRequest"]["mode"]
    # The vector keeps only the catalog fields the readers use: the full saved
    # catalog gives the same result.
    migration = migrate_session_feature_edits(
        session["features"],
        mode=session["renderRequest"]["mode"],
        catalog=session["editorState"]["featureCatalog"],
    )
    assert migration.features == case["expected"]["features"]


_LEGACY_FEATURE_FIELDS = ("fileIdx", "record_idx", "feature_index", "stable_feature_id", "svg_id")


@pytest.mark.parametrize(
    "fixture",
    sorted(
        fixture
        for fixture, case in _MAIN_FEATURE_EDIT_VECTORS.items()
        if case["input"]["catalog"] is None
    ),
)
def test_feature_edit_vectors_hold_the_source_reads_of_sessions_31_39(
    fixture: str, tmp_path: Path
) -> None:
    # A Session 31-39 saved no catalog: the CLI reads its sources again with the
    # arguments Web Load uses (recorded from a Web Load of the fixture), and the
    # features read are the vector's legacy input.
    case = _MAIN_FEATURE_EDIT_VECTORS[fixture]
    path = Path(__file__).parent / "fixtures" / fixture
    session = json.loads(gzip.decompress(path.read_bytes()))
    assert session["version"] == 33
    source = case["input"]
    assert source["features"] == {key: session["features"][key] for key in source["features"]}
    assert source["mode"] == session["renderRequest"]["mode"]
    assert [record["recordKey"] for record in source["legacy"]["records"]] == [
        record["recordKey"] for record in session["renderRequest"]["records"]
    ]
    assert [
        read._asdict()
        for read in session_migration.legacy_source_reads(session["renderRequest"])
    ] == [
        {
            "resource_id": read["resourceId"],
            "region_spec": read["regionSpec"],
            "record_selector": read["recordSelector"],
            "reverse": read["reverse"],
        }
        for read in case["sourceReads"]
    ]
    with materialize_session(
        load_session_document(path), output_directory=tmp_path, temporary_directory=tmp_path
    ) as materialized:
        read_again = session_migration.read_legacy_source_features(
            session, materialized.resource_paths
        )
    assert read_again is not None

    def projected(features: list[dict[str, Any]]) -> list[dict[str, Any]]:
        return [
            {
                **{field: feature[field] for field in _LEGACY_FEATURE_FIELDS if field in feature},
                **(
                    {"drawn_selector": {"hash": feature["drawn_selector"]["hash"]}}
                    if "drawn_selector" in feature
                    else {}
                ),
            }
            for feature in features
        ]

    assert projected(read_again["extractedFeatures"]) == source["legacy"]["features"]
    assert projected(read_again["biologicalFeatures"]) == source["legacy"]["biologicalFeatures"]


@pytest.mark.parametrize(
    "case",
    json.loads(
        (Path(__file__).parent / "fixtures" / "feature-edit-migration-vectors.json").read_text(encoding="utf-8")
    )["sourceReadCases"],
    ids=lambda case: case["name"],
)
def test_legacy_source_reads_match_the_reads_web_load_makes(case: dict[str, Any]) -> None:
    # The same vectors pin the Web's derivation (tests/web/session-request.test.mjs).
    assert [
        read._asdict()
        for read in session_migration.legacy_source_reads({"mode": "linear", "records": case["records"]})
    ] == [
        {
            "resource_id": read["resourceId"],
            "region_spec": read["regionSpec"],
            "record_selector": read["recordSelector"],
            "reverse": read["reverse"],
        }
        for read in case["sourceReads"]
    ]


def test_a_schema_2_linear_card_with_two_records_keys_its_edits_by_record(tmp_path: Path) -> None:
    # OV-149 with OV-133: the CLI indexes the request records as Web Load
    # promotes them. feature-edits-linear-crop-rc.v33 with a two-record GenBank
    # file as its second card (no selector or region, so `all`): the edit of the
    # third drawn record (TESTB, reverse-complemented; drawn hash f10b226a6)
    # names TESTB's source feature f8d05c32c in record `<card>:2`.
    session = json.loads(gzip.decompress(
        (Path(__file__).parent / "fixtures" / "sessions" / "feature-edits-linear-crop-rc.v33.gbdraw-session.json.gz")
        .read_bytes()
    ))
    two_records = (Path(__file__).parent / "fixtures" / "web_batch_two_records.gb").read_bytes()
    session["resources"]["record-2-genbank"].update(
        data=base64.b64encode(two_records).decode("ascii"), size=len(two_records)
    )
    for field in ("featureVisibilityOverrides", "labelTextFeatureOverrides",
                  "labelTextFeatureOverrideSources", "labelVisibilityOverrides"):
        session["features"][field] = {}
    session["features"]["featureVisibilityOverrides"] = {"f10b226a6_record_3": "off"}
    card = session["renderRequest"]["records"][1]["recordKey"]

    upgraded = upgrade_session_document(session, temporary_directory=tmp_path).document.to_dict()

    assert list(drawing_view(upgraded, mode="linear")["modes"]["linear"]["features"]["featureOverrides"]) == [
        json.dumps([f"{card}:2", "f8d05c32c"], separators=(",", ":"))
    ]


def test_upgrade_keeps_the_group_names_a_session_39_held_in_orthogroup_state(
    tmp_path: Path,
) -> None:
    # A Session 27-44 holds its group names in ``orthogroupState`` (as Web
    # Load read them, OV-1929 d); Session 46 keeps them in the Linear
    # drawing's ``config.webEdits``, so the upgrade moves them there.
    session = json.loads(gzip.decompress(_VERSION_39_SESSION.read_bytes()))
    session["orthogroupState"]["orthogroupNameOverrides"] = {"og_1": "renamed"}
    session["orthogroupState"]["orthogroupDescriptionOverrides"] = {"og_2": "about"}
    assert session["config"]["webEdits"]["orthogroupNameOverrides"] == {}

    upgraded = upgrade_session_document(session, temporary_directory=tmp_path).document.to_dict()

    linear = next(entry for entry in upgraded["drawings"] if entry["id"] == "linear")
    assert linear["config"]["webEdits"]["orthogroupNameOverrides"] == {"og_1": "renamed"}
    assert linear["config"]["webEdits"]["orthogroupDescriptionOverrides"] == {"og_2": "about"}


def test_upgrade_keeps_the_current_derived_losat_entries_a_session_39_held(
    tmp_path: Path,
) -> None:
    # OV-1966 (D-15-146): the old Web Load kept a Session 27-44's current
    # derived LOSATP entries (the newest 16; the Web reader caps them), so
    # Python's conversion keeps every one the replay's validation admits.
    session = json.loads(gzip.decompress(_VERSION_39_SESSION.read_bytes()))
    [derived] = session["losatDerivedCache"]["entries"]
    assert derived["schema"] == 3 and derived["idEncoding"] == "runtime-handle-v1"
    session["losatDerivedCache"]["entries"] = [
        derived,
        *({**derived, "key": f"{derived['key']}-{index}"} for index in range(16)),
    ]

    upgraded = upgrade_session_document(session, temporary_directory=tmp_path).document.to_dict()

    linear = next(entry for entry in upgraded["drawings"] if entry["id"] == "linear")
    assert linear["losatDerivedCache"]["entries"] == session["losatDerivedCache"]["entries"]


def test_a_request_less_session_30_keeps_its_alignment_target_in_its_drawings(
    tmp_path: Path,
) -> None:
    # OV-2006 (D-15-147): with no request, the target has no typed request
    # to move into; the old Web Load kept it ("og_1"), so the drawings keep it
    # in ``orthogroupState``. A Session with a request still moves it.
    session = json.loads(gzip.decompress(_RELEASE_0_13_0_SESSION.read_bytes()))
    assert "renderRequest" not in session
    assert session["orthogroupState"]["selectedOrthogroupAlignmentFeature"] == "og_1"

    converted = drawings_document_from_legacy(
        session, temporary_directory=tmp_path, legend_rows={
            store: rows for store, rows in session.get("editorState", {}).get("legend", {}).items()
            if store in _SLICE_LEGEND_ROW_LISTS
        },
    ).document

    assert {
        drawing["id"]: drawing["orthogroupState"].get("selectedOrthogroupAlignmentFeature")
        for drawing in converted["drawings"]
    } == {"linear": "og_1", "circular": "og_1"}


def test_kept_derived_losat_entries_take_the_rewritten_protein_ids() -> None:
    # A legacy protein ID the migration resolved is rewritten in the derived
    # entries the drawing keeps, as in every other artifact (D-15-146).
    entry = {
        "schema": 3,
        "kind": "derived-losatp-payload",
        "idEncoding": "runtime-handle-v1",
        "key": "derived-key",
        "mode": "orthogroup",
        "payload": {"members": ["p_r_0_1"]},
    }

    state = session_migration.with_current_artifacts(
        {},
        losat_cache_entries=(),
        protein_identity_manifest=None,
        losat_derived_cache_entries=(entry,),
        protein_id_map={"p_r_0_1": "handle-1"},
    )

    assert state["losatDerivedCache"]["entries"] == [
        {**entry, "payload": {"members": ["handle-1"]}}
    ]


@pytest.mark.parametrize("index", ["x", None, "missing"])
def test_a_malformed_record_index_fails_the_upgrade_as_without_edits(
    index: object, tmp_path: Path
) -> None:
    # The source reads run before the request decode; a record index that is
    # not an integer must give the decode's error, edits or not.
    session = json.loads(gzip.decompress(
        (Path(__file__).parent / "fixtures" / "sessions" / "feature-edits-linear-crop-rc.v33.gbdraw-session.json.gz")
        .read_bytes()
    ))
    selector: dict[str, Any] = {"kind": "recordIndex"} if index == "missing" else {"kind": "recordIndex", "index": index}
    session["renderRequest"]["records"][1]["selector"] = selector
    without_edits = copy.deepcopy(session)
    without_edits["features"] = {}

    errors = []
    for document in (session, without_edits):
        with pytest.raises(SessionConversionError) as error:
            upgrade_session_document(document, temporary_directory=tmp_path)
        errors.append(str(error.value))
    assert errors[0] == errors[1]


# Sessions saved by main (feature-edits.provenance.json) with Feature visibility,
# Label visibility, and label text edits keyed by rendered feature ID.
@pytest.mark.parametrize(
    ("fixture", "main"),
    [
        ("sessions/feature-edits-crop-rc.v44.gbdraw-session.json.gz", linear_main),
        ("sessions/feature-edits-circular-copies.v44.gbdraw-session.json.gz", circular_main),
    ],
)
def test_session_44_rendered_id_feature_edits_survive_the_cli_sidecar(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, fixture: str, main: Any
) -> None:
    case = _MAIN_FEATURE_EDIT_VECTORS[fixture]
    sidecar = tmp_path / "replay.gbdraw"

    main(
        [
            "--session", str(Path(__file__).parent / "fixtures" / fixture),
            "--output", str(tmp_path / "replay"),
            "--format", "svg",
            "--session_output", str(sidecar),
        ]
    )

    assert (tmp_path / "replay.svg").is_file()
    saved = load_session_document(sidecar)
    assert saved.version == CURRENT_SESSION_VERSION
    # The edits become identity drafts in the slice of the Session diagram's
    # mode (R1-3), as the Web app moves them on Load; shared edits reach both.
    expected = case["expected"]["features"]
    document = saved.to_dict()
    [mode] = [drawing["mode"] for drawing in document["drawings"] if drawing.get("renderRequest")]
    modes = {drawing["mode"]: drawing_view(document, drawing["id"])["modes"][drawing["mode"]] for drawing in document["drawings"]}
    assert modes[mode]["features"]["featureOverrides"] == {
        json.dumps([row["recordKey"], row["biologicalFeatureId"]], separators=(",", ":")): {
            field: value for field, value in row.items() if field != "scope"
        }
        for row in expected["featureOverrides"].values()
    }
    assert modes[mode]["features"]["featureOverrides"]
    assert modes[mode]["features"]["featureColorOverrides"] == expected["featureColorOverrides"]
    # The other mode is a drawing only when its settings differ from the defaults.
    for other_mode, other_slice in modes.items():
        if other_mode != mode:
            assert {"featureOverrides", "featureColorOverrides"}.isdisjoint(other_slice.get("features", {}))
    for shared in ("featureVisibilityManualRules", "labelOverrideRows", "labelTextBulkOverrides"):
        assert all(
            slice_["features"][shared] == expected[shared] for slice_ in modes.values()
        )
    narrowed = case["expected"]["narrowedVisibilityCount"]
    assert [
        record.getMessage()
        for record in caplog.records
        if record.name == session_migration.__name__
    ] == (
        [
            f"{narrowed} Feature visibility edit(s) from Session version 44 "
            "hid every feature with the same hash; in the written Session each "
            "applies only to the feature that was edited."
        ]
        if narrowed
        else []
    )


# OV-133: a Session 31-39 saved no catalog; the CLI re-save reads its sources
# again, as Web Load does, so its rendered-ID edits are kept.
@pytest.mark.parametrize(
    ("fixture", "main"),
    [
        ("sessions/feature-edits-linear-crop-rc.v33.gbdraw-session.json.gz", linear_main),
        ("sessions/feature-edits-circular.v33.gbdraw-session.json.gz", circular_main),
    ],
)
def test_session_33_rendered_id_feature_edits_survive_the_cli_sidecar(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, fixture: str, main: Any
) -> None:
    case = _MAIN_FEATURE_EDIT_VECTORS[fixture]
    sidecar = tmp_path / "replay.gbdraw"

    main(
        [
            "--session", str(Path(__file__).parent / "fixtures" / fixture),
            "--output", str(tmp_path / "replay"),
            "--format", "svg",
            "--session_output", str(sidecar),
        ]
    )

    document = load_session_document(sidecar).to_dict()
    [mode] = [drawing["mode"] for drawing in document["drawings"] if drawing.get("renderRequest")]
    saved = drawing_view(document, mode=mode)
    expected = case["expected"]["features"]["featureOverrides"]
    assert expected and case["expected"]["droppedCount"] == 0
    assert saved["modes"][mode]["features"]["featureOverrides"] == {
        json.dumps([row["recordKey"], row["biologicalFeatureId"]], separators=(",", ":")): {
            field: value for field, value in row.items() if field != "scope"
        }
        for row in expected.values()
    }
    assert not [
        record.getMessage()
        for record in caplog.records
        if record.name == session_migration.__name__ and "dropped" in record.getMessage()
    ]


_ANNOTATION_TARGET_VECTORS = json.loads(
    (Path(__file__).parent / "fixtures" / "annotation-target-migration-vectors.json").read_text(
        encoding="utf-8"
    )
)["cases"]
_MAIN_ANNOTATION_TARGET_VECTOR = next(
    case for case in _ANNOTATION_TARGET_VECTORS if "fixture" in case
)


@pytest.mark.parametrize(
    "case", _ANNOTATION_TARGET_VECTORS, ids=[case["name"] for case in _ANNOTATION_TARGET_VECTORS]
)
def test_hash_annotation_targets_migrate_to_the_vectors_shared_with_the_web_reader(
    case: dict[str, Any],
) -> None:
    # Python alone migrates annotation targets at Load; the Web reads the result.
    source = json.loads(json.dumps(case["input"]))

    migration = migrate_session_annotation_targets(
        source["annotationSets"],
        mode=source["mode"],
        catalog=source["catalog"],
        records=source["records"],
    )

    assert {
        "annotationSets": migration.annotation_sets,
        "migratedCount": migration.migrated_count,
    } == case["expected"]
    assert source == case["input"]


def test_annotation_target_vector_holds_the_sets_of_the_session_saved_by_main() -> None:
    case = _MAIN_ANNOTATION_TARGET_VECTOR
    session = json.loads(
        gzip.decompress((Path(__file__).parent / "fixtures" / case["fixture"]).read_bytes())
    )
    assert session["version"] == 44
    assert case["input"]["annotationSets"] == session["config"]["annotationSets"]
    assert case["input"]["mode"] == session["renderRequest"]["mode"]
    assert case["input"]["records"] == session["renderRequest"]["records"]
    # The vector keeps only the catalog fields the readers use: the full saved
    # catalog gives the same result.
    migration = migrate_session_annotation_targets(
        session["config"]["annotationSets"],
        mode=session["renderRequest"]["mode"],
        catalog=session["editorState"]["featureCatalog"],
        records=session["renderRequest"]["records"],
    )
    assert migration.annotation_sets == case["expected"]["annotationSets"]


# The Session saved by main (selected-feature-annotations.provenance.json) with
# three hash= annotation targets made from selected features.
def test_session_44_hash_annotation_targets_move_in_the_cli_sidecar(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    case = _MAIN_ANNOTATION_TARGET_VECTOR
    fixture = Path(__file__).parent / "fixtures" / case["fixture"]
    source = json.loads(gzip.decompress(fixture.read_bytes()))
    sidecar = tmp_path / "replay.gbdraw"
    caplog.set_level("INFO", logger=session_migration.__name__)

    linear_main(
        [
            "--session", str(fixture),
            "--output", str(tmp_path / "replay"),
            "--format", "svg",
            "--session_output", str(sidecar),
        ]
    )

    assert (tmp_path / "replay.svg").is_file()
    document = load_session_document(sidecar).to_dict()
    assert document["version"] == CURRENT_SESSION_VERSION
    saved = {
        "modes": {
            drawing["mode"]: drawing_view(document, drawing["id"])["modes"][drawing["mode"]]
            for drawing in document["drawings"]
        }
    }
    # The draft names the certain feature by its source identity, as the Web
    # app moves it on Load; the other two targets stay as saved. Each target is
    # bound to a Linear record, so the annotations stay in the Linear slice,
    # whose rows name no mode.
    expected_sets = copy.deepcopy(case["expected"]["annotationSets"])
    for annotation_set in expected_sets:
        for annotation in annotation_set["annotations"]:
            annotation["target"].pop("scope", None)
    assert saved["modes"]["linear"]["config"]["annotationSets"] == expected_sets
    assert saved["modes"]["circular"]["config"]["annotationSets"] == [
        {**annotation_set, "annotations": []} for annotation_set in expected_sets
    ]
    # The request is the one that drew the saved figure. As after a Web Load,
    # it keeps the hash= targets until the next Generate sends the draft.
    assert (
        drawing_view(document, mode="linear")["renderRequest"]["diagramOptions"]["annotations"]
        == source["renderRequest"]["diagramOptions"]["annotations"]
    )
    assert [
        record.getMessage()
        for record in caplog.records
        if record.name == session_migration.__name__
    ] == [
        # feature_3 names TESTB_0006 by its source hash, which main wrote: it
        # matches that feature now, without a reader or a warning.
        "1 annotation(s) from Session version 44 named a feature by hash=; "
        "in the written Session each names that feature by its source.",
    ]


_HASH_RULE_VECTORS = json.loads(
    (Path(__file__).parent / "fixtures" / "hash-rule-migration-vectors.json").read_text(encoding="utf-8")
)


@pytest.mark.parametrize(
    "case",
    _HASH_RULE_VECTORS["selectorCases"],
    ids=[case["name"] for case in _HASH_RULE_VECTORS["selectorCases"]],
)
def test_hash_selector_values_read_the_vectors_shared_with_the_web_reader(case: dict[str, Any]) -> None:
    # One mapper serves the Session draft and the CLI replay of a request.
    drawn = [tuple(feature) for feature in _HASH_RULE_VECTORS["drawnFeatures"]]

    value, source_count = source_hash_selector_value(case["value"], drawn)

    assert {"value": value, "sourceCount": source_count} == case["expected"]


@pytest.mark.parametrize(
    "case", _HASH_RULE_VECTORS["cases"], ids=[case["name"] for case in _HASH_RULE_VECTORS["cases"]]
)
def test_hash_rules_migrate_to_the_vectors_shared_with_the_web_reader(case: dict[str, Any]) -> None:
    # Python alone migrates hash rules at Load; the Web reads the result.
    source = json.loads(json.dumps(case["input"]))

    migration = migrate_session_hash_rules(
        source["rules"],
        mode=source["mode"],
        catalog=source["catalog"],
        legacy=source.get("legacy"),
        records=source["records"],
    )

    assert {"rules": migration.rules, "unmappedCount": migration.unmapped_count} == case["expected"]
    assert source == case["input"]


_UNMAPPED_HASH_WARNING = (
    "{count} hash= value(s) from Session version {version} could not be renamed "
    "to the hash of a feature in its source record: the saved diagram drew a "
    "cropped or reverse-complemented record, and the value names features of "
    "several source hashes there, or the sources were not read again. hash= now "
    "names a feature by its hash in the source record, so each may now match "
    "another feature or none."
)


def test_session_44_drawn_hash_color_rule_replays_on_its_reverse_complemented_feature(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # main matched hash= in the drawn record, so its color table names the
    # reverse-complemented misc_feature of TESTB by its drawn hash ffb26b768
    # (feature-edits.provenance.json). hash= names the source hash now, so the
    # replay reads that row in the source frame (S6, release D-39).
    fixture = Path(__file__).parent / "fixtures" / "sessions" / "feature-edits-crop-rc.v44.gbdraw-session.json.gz"
    caplog.set_level("INFO")

    linear_main(["--session", str(fixture), "--output", str(tmp_path / "replay"), "--format", "svg"])

    svg = (tmp_path / "replay.svg").read_text(encoding="utf-8")
    fills = re.findall(r'<path [^>]*data-gbdraw-feature-id="fcecf4036_record_2"[^>]*fill="([^"]+)"', svg)
    assert fills and set(fills) == {"#c83366"}
    # Its Feature visibility rows name source hashes, which main wrote: they
    # match those features now, without a reader or a warning.
    assert not [message for message in caplog.messages if "could not be renamed" in message]


def test_session_44_request_tables_name_drawn_hash_rows_by_source_hash(tmp_path: Path) -> None:
    # main filled the color table from the specific color rules (drawn hash
    # ffb26b768) and the label override table from the label text edit of the
    # reverse-complemented tRNA, which has no unique qualifier (rendered ID
    # f64320c02_record_2); its Feature visibility table names source hashes
    # (feature-edits.provenance.json). The replay renames only the drawn ones.
    fixture = Path(__file__).parent / "fixtures" / "sessions" / "feature-edits-crop-rc.v44.gbdraw-session.json.gz"
    document = load_session_document(fixture)

    with materialize_session(document, output_directory=tmp_path) as materialized:
        request = session_to_request(materialized)
        adapted = adapt_session_request(request, session_drawing_artifacts(document))
        options = adapted.request.options

    def hash_rows(frame: Any, qualifier: str) -> list[str]:
        assert frame is not None
        return list(frame.loc[frame[qualifier] == "hash", "value"])

    assert options.colors is not None
    assert hash_rows(options.colors.color_table, "qualifier_key") == ["fcecf4036"]
    assert hash_rows(options.label_override_table, "qualifier") == ["^f88047061$"]
    assert hash_rows(options.feature_visibility_table, "qualifier") == ["^fb5977f81$", "^f88047061$"]
    assert adapted.migration_report.warnings == ()


def test_session_30_rendered_id_color_rule_is_named_in_the_cli_sidecar(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # Release 0.13.0 wrote a "This feature only" color rule with the rendered
    # ID of the reverse-complemented TESTB_0006 (f2869b912_record_2,
    # hash-color-rule-linear-rc.provenance.json). The conversion reads the
    # cards' sources again, as Web Load does, so the written Session names it
    # by its source hash fbc76b20f (OV-416, OV-2043) and nothing is reported.
    fixture = Path(__file__).parent / "fixtures" / "sessions" / "hash-color-rule-linear-rc.v30.gbdraw-session.json.gz"
    source = json.loads(gzip.decompress(fixture.read_bytes()))
    sidecar = tmp_path / "replay.gbdraw"
    caplog.set_level("INFO")

    linear_main(
        [
            "--session", str(fixture),
            "--output", str(tmp_path / "replay"),
            "--format", "svg",
            "--session_output", str(sidecar),
        ]
    )

    saved = drawing_view(load_session_document(sidecar).to_dict(), mode="linear")
    assert saved["modes"]["linear"]["config"]["rules"] == [{**source["config"]["rules"][0], "val": "fbc76b20f"}]
    assert _UNMAPPED_HASH_WARNING.format(count=1, version=30) not in caplog.messages


def test_session_30_replay_draws_the_draft_colors(tmp_path: Path) -> None:
    # OV-2055 (Owner R17-22): the replay of a Session 27-30 passes the draft's
    # palette, colors and specific color rules, so it draws what a Web
    # Generate of the file draws: TESTB_0006 in the rule's #ff0000, and the
    # written Session's request carries that rule and the palette.
    fixture = Path(__file__).parent / "fixtures" / "sessions" / "hash-color-rule-linear-rc.v30.gbdraw-session.json.gz"
    sidecar = tmp_path / "replay.gbdraw"

    linear_main(
        [
            "--session", str(fixture),
            "--output", str(tmp_path / "replay"),
            "--format", "svg",
            "--session_output", str(sidecar),
        ]
    )

    assert "#ff0000" in (tmp_path / "replay.svg").read_text(encoding="utf-8").lower()
    saved = read_session_payload(sidecar)
    colors = drawing_view(saved, mode="linear")["renderRequest"]["diagramOptions"]["colors"]
    assert colors["defaultColorsPalette"] == "default"
    table = saved["resources"][colors["colorTable"]["resourceId"]]
    rows = [line.split("\t") for line in base64.b64decode(table["data"]).decode("utf-8").splitlines()]
    assert rows[-1] == ["CDS", "hash", "fbc76b20f", "#ff0000", "CDS (1)"]


def test_session_30_linear_replay_draws_the_draft_plot_title(tmp_path: Path) -> None:
    # OV-2521: the replay of a Linear Session 27-30 without an invocation
    # passed no plot title, which the Circular replay and a Web Generate of
    # the file draw.
    fixture = Path(__file__).parent / "fixtures" / "sessions" / "hash-color-rule-linear-rc.v30.gbdraw-session.json.gz"
    source = json.loads(gzip.decompress(fixture.read_bytes()))
    assert "cliInvocation" not in source
    source["config"]["form"]["plot_title"] = "Replayed plot title"
    source["config"]["adv"]["plot_title_position"] = "top"
    session_path = tmp_path / "titled.v30.gbdraw-session.json"
    session_path.write_text(json.dumps(source), encoding="utf-8")

    linear_main(["--session", str(session_path), "--output", str(tmp_path / "replay"), "--format", "svg"])

    svg = (tmp_path / "replay.svg").read_text(encoding="utf-8")
    assert "Replayed plot title" in svg


def test_cli_resave_keeps_an_empty_label_text_and_draws_no_label(tmp_path: Path) -> None:
    # A row with an empty label text hides the label, as the Web app draws it.
    # The canonical TSV round trip used to read the empty cell as a missing
    # value, which replayed the label as the text "nan" (OV-138).
    fixture = Path(__file__).parent / "fixtures" / "sessions" / "feature-edits-circular.v33.gbdraw-session.json.gz"
    first = tmp_path / "first.gbdraw"
    second = tmp_path / "second.gbdraw"

    circular_main(
        ["--session", str(fixture), "--output", str(tmp_path / "first"),
         "--format", "svg", "--session_output", str(first)]
    )
    circular_main(
        ["--session", str(first), "--output", str(tmp_path / "second"),
         "--format", "svg", "--session_output", str(second)]
    )

    for sidecar in (first, second):
        table = read_session_payload(sidecar)["resources"]["label-override-table"]
        rows = base64.b64decode(table["data"]).decode("utf-8").splitlines()
        assert rows[1].split("\t") == ["NC_012920.1", "CDS", "hash", "^f48b7bf2f$", ""]
    first_svg = (tmp_path / "first.svg").read_text(encoding="utf-8")
    second_svg = (tmp_path / "second.svg").read_text(encoding="utf-8")
    assert ">nan<" not in second_svg
    # The replay of the re-saved Session draws the figure the first replay drew.
    assert second_svg == first_svg


# OV-1145: Sessions up to 47 stored the protein results of a reverse-
# complemented Linear record in the drawn frame; Session 48 stores them in the
# search frame. Each fixture is a Session 47 that main wrote, with the SVG the
# base code draws for it (`.v47.provenance.json`).
_V47_PROTEIN_SESSIONS = ("BGC0000708-BGC0000713", "majanivirus_collinear-rc")
_SESSION_FIXTURES = Path(__file__).parent / "fixtures" / "sessions"


def _v47_protein_session(name: str, tmp_path: Path, resource_id: str = "", edit=None) -> Path:
    data = json.loads(gzip.decompress((_SESSION_FIXTURES / f"{name}.v47.gbdraw-session.json.gz").read_bytes()))
    if edit is not None:
        typed = json.loads(base64.b64decode(data["resources"][resource_id]["data"]))
        edit(typed["value"]["fields"])
        data["resources"][resource_id] = _with_bytes(
            data["resources"][resource_id], json.dumps(typed, separators=(",", ":")).encode("utf-8"),
        )
    path = tmp_path / f"{name}.gbdraw"
    path.write_text(json.dumps(data), encoding="utf-8")
    return path


def _protein_results(options) -> tuple[object, ...]:
    tables = tuple(
        (comparison.query_record_index, comparison.subject_record_index, comparison.matches.to_dict("records"))
        for comparison in (*(options.linear_comparisons or ()), *(options.protein_comparisons or ()))
    )
    return tables, repr(options.orthogroups), repr(options.collinearity_blocks)


def _replay(session: Path, tmp_path: Path, prefix: str, *extra: str) -> str:
    linear_main(["--session", str(session), "-o", str(tmp_path / prefix), "-f", "svg", *extra])
    return (tmp_path / f"{prefix}.svg").read_text(encoding="utf-8")


@pytest.mark.linear
@pytest.mark.parametrize("name", _V47_PROTEIN_SESSIONS)
def test_session_47_protein_results_of_a_reversed_record_move_to_the_search_frame(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, name: str,
) -> None:
    from gbdraw.api.record_planning import comparison_record_bindings, project_source_bound_results
    from gbdraw.api.request_render import plan_request
    from gbdraw.api.session_compat import drawn_frame_protein_results_to_search_frame

    monkeypatch.chdir(tmp_path)
    source = _v47_protein_session(name, tmp_path)
    document = load_session_document(source)
    assert document.version == 47
    with materialize_session(document, output_directory=tmp_path) as materialized:
        stored = session_to_request(materialized)
        adapted = adapt_session_request(stored, session_drawing_artifacts(document))
        converted = adapted.request
        assert adapted.migration_report.unconverted_protein_results == ()
        assert _protein_results(converted.options) != _protein_results(stored.options)
        plan = plan_request(converted)
        # F -> F is the same request; F -> V gives the results the base drew.
        assert drawn_frame_protein_results_to_search_frame(plan, converted) == (converted, ())
        drawn = comparison_record_bindings(plan.records, plan.provenance, search_frame=False)
        assert _protein_results(project_source_bound_results(converted.options, drawn).options) == (
            _protein_results(project_source_bound_results(stored.options, drawn).options)
        )

    expected = (_SESSION_FIXTURES / f"{name}.v47.replay.svg").read_text(encoding="utf-8")
    resaved = tmp_path / "resaved.gbdraw"
    assert _replay(source, tmp_path, "replay", "--session_output", str(resaved)) == expected
    saved = load_session_document(resaved)
    assert saved.version == CURRENT_SESSION_VERSION
    with materialize_session(saved, output_directory=tmp_path) as materialized:
        written = session_to_request(materialized, drawing="linear")
        assert _protein_results(written.options) == _protein_results(converted.options)
    # The re-save is read as F: no second conversion, the same drawing.
    assert _replay(resaved, tmp_path, "resaved") == expected


# OV-1183: main's Web writers of Session 39, and of Session 40 before
# `3bca0e8d9`, stored a reversed record's drawn-frame feature ID in
# `*_feature_svg_id` and wrote no `*_view_feature_svg_id`. Each fixture is such
# a Session that main's writer laid out (`cdd310134` and `7aad9e3e0`;
# `tools/build_main_pairwise_rc_fixture.py`); its record 2 is reversed.
_DRAWN_ID_SESSIONS = {39: "v39", 40: "v40-early"}


@pytest.mark.linear
@pytest.mark.parametrize("version", sorted(_DRAWN_ID_SESSIONS))
def test_early_session_drawn_feature_ids_of_a_reversed_record_are_read_as_view_ids(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, version: int,
) -> None:
    from gbdraw.api.record_planning import comparison_record_bindings, project_source_bound_results
    from gbdraw.api.request_render import plan_request

    monkeypatch.chdir(tmp_path)
    source = _SESSION_FIXTURES / f"BGC0000708-BGC0000709-rc.{_DRAWN_ID_SESSIONS[version]}.gbdraw-session.json.gz"
    document = load_session_document(source)
    assert document.version == version
    direct = tmp_path / "direct.gbdraw"
    with materialize_session(document, output_directory=tmp_path) as materialized:
        stored = session_to_request(materialized)
        # A direct save writes the tables in the search frame, as an upgrade does.
        save_session_document(direct, stored)
        [table] = stored.options.linear_comparisons
        assert table.drawn_feature_ids
        rows = table.matches
        assert "subject_view_feature_svg_id" not in rows.columns
        adapted = adapt_session_request(stored, session_drawing_artifacts(document))
        assert adapted.migration_report.unconverted_protein_results == ()
        [converted] = adapted.request.options.linear_comparisons
        assert not converted.drawn_feature_ids
        # A writer that skips the move is refused.
        with pytest.raises(CanonicalRequestEncodingError, match="drawn-frame feature IDs"):
            encode_canonical_request(plan_request(stored).request)
        plan = plan_request(adapted.request)
        length = len(plan.records[1])
        # Search frame: the reversed record's sides flip; each side names its
        # source feature and its view; the forward record's side stays.
        assert list(converted.matches["sstart"]) == [length + 1 - value for value in rows["sstart"]]
        assert list(converted.matches["qstart"]) == list(rows["qstart"])
        assert list(converted.matches["query_feature_svg_id"]) == list(rows["query_feature_svg_id"])
        assert not set(converted.matches["subject_feature_svg_id"]) & set(rows["subject_feature_svg_id"])
        # Drawn again, the rows are the ones main stored and drew.
        drawn = comparison_record_bindings(plan.records, plan.provenance, search_frame=False)
        [projected] = project_source_bound_results(adapted.request.options, drawn).options.linear_comparisons
        for column in ("qstart", "qend", "sstart", "send"):
            assert list(projected.matches[column]) == list(rows[column])
        assert list(projected.matches["subject_view_feature_svg_id"]) == list(rows["subject_feature_svg_id"])
        # Without the Session 40 reading the same rows are refused, and a
        # table with view IDs is read strictly.
        with pytest.raises(ValidationError, match="conflicts with its source feature ID"):
            plan_request(replace(stored, options=replace(
                stored.options, linear_comparisons=(replace(table, drawn_feature_ids=False),))))
        tagged = rows.assign(subject_view_feature_svg_id=rows["subject_feature_svg_id"])
        with pytest.raises(ValidationError, match="conflicts with its source feature ID"):
            plan_request(replace(stored, options=replace(
                stored.options, linear_comparisons=(replace(table, matches=tagged),))))

    resaved = tmp_path / "resaved.gbdraw"
    first = _replay(source, tmp_path, "replay", "--session_output", str(resaved))
    saved = load_session_document(resaved)
    assert saved.version == CURRENT_SESSION_VERSION
    with materialize_session(saved, output_directory=tmp_path) as materialized:
        [written] = session_to_request(materialized, drawing="linear").options.linear_comparisons
        assert not written.drawn_feature_ids
        assert list(written.matches["sstart"]) == list(converted.matches["sstart"])
    # The re-save is read as F: no second conversion, the same drawing.
    assert _replay(resaved, tmp_path, "resaved") == first
    with materialize_session(load_session_document(direct), output_directory=tmp_path) as materialized:
        [written] = session_to_request(materialized).options.linear_comparisons
        for column in ("qstart", "sstart", "subject_feature_svg_id", "subject_view_feature_svg_id"):
            assert list(written.matches[column]) == list(converted.matches[column])
    assert _replay(direct, tmp_path, "direct") == first
    # The Web Worker helper returns the table the upgrade writes (OV-1181).
    from gbdraw.web_support.stored_protein_frames import stored_protein_results_to_search_frame_json

    upgraded = _embedded(upgrade_session_document(document, temporary_directory=tmp_path).document)
    with materialize_session(document, output_directory=tmp_path) as materialized:
        helper = json.loads(stored_protein_results_to_search_frame_json(
            json.dumps({"version": version, "renderRequest": document.to_dict()["renderRequest"]}),
            json.dumps({key: str(path) for key, path in materialized.resource_paths.items()}),
            str(tmp_path),
        ))["resources"]
    assert [entry["data"] for entry in helper.values()] == [upgraded["resources"]["comparison-explicit-1"]["data"]]


@pytest.mark.linear
def test_early_session_table_with_only_a_header_is_written_as_stored(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    # A Session 40 table without rows holds no feature IDs to read, so it is
    # not marked, and every Session writer takes it as before.
    monkeypatch.chdir(tmp_path)
    data = json.loads(gzip.decompress(
        (_SESSION_FIXTURES / "BGC0000708-BGC0000709-rc.v39.gbdraw-session.json.gz").read_bytes()))
    entry = data["resources"]["comparison-resolved-1"]
    header = base64.b64decode(entry["data"]).split(b"\n", 1)[0] + b"\n"
    assert b"subject_feature_svg_id" in header
    data["resources"]["comparison-resolved-1"] = _with_bytes(entry, header)
    source = tmp_path / "header-only.v39.gbdraw-session.json"
    source.write_text(json.dumps(data), encoding="utf-8")
    document = load_session_document(source)
    with materialize_session(document, output_directory=tmp_path) as materialized:
        request = session_to_request(materialized)
        save_session_document(tmp_path / "direct.gbdraw", request)
        [table] = request.options.linear_comparisons
        assert table.matches.empty and not table.drawn_feature_ids
    assert upgrade_session_document(source).document.version == CURRENT_SESSION_VERSION


@pytest.mark.linear
def test_untagged_session_39_anchors_of_a_reversed_record_follow_their_record(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Session 39 anchors carry neither view IDs nor feature indexes; the
    # record-level rule of gbdraw.linear_comparison decides them: V up to
    # Session 47, which the migrator turns to F, and F in a request, which the
    # planner turns to V. A schema 3 resource requires the tags, so the
    # untagged anchors are built from the fixture's typed result.
    from gbdraw.api.record_planning import comparison_record_bindings, project_source_bound_results
    from gbdraw.api.request_render import plan_request
    from gbdraw.api.session_compat import drawn_frame_protein_results_to_search_frame

    def untag(result):
        def anchor(item):
            return replace(item, query_view_feature_svg_id="", subject_view_feature_svg_id="",
                           query_feature_index=None, subject_feature_index=None)

        return replace(
            result,
            blocks=tuple(replace(block, anchors=tuple(map(anchor, block.anchors))) for block in result.blocks),
            unblocked_anchors=tuple(map(anchor, result.unblocked_anchors)),
        )

    def spans(result) -> list[tuple[object, ...]]:
        return [
            (anchor.query_record_index, anchor.query_start, anchor.query_end, anchor.query_strand,
             anchor.subject_record_index, anchor.subject_start, anchor.subject_end, anchor.subject_strand)
            for block in result.blocks for anchor in block.anchors
        ] + [(block.block_id, block.orientation) for block in result.blocks]

    monkeypatch.chdir(tmp_path)
    document = load_session_document(_v47_protein_session("majanivirus_collinear-rc", tmp_path))
    with materialize_session(document, output_directory=tmp_path) as materialized:
        stored = session_to_request(materialized)
        assert isinstance(stored, LinearDiagramRequest)
        untagged = replace(stored, options=replace(
            stored.options, collinearity_blocks=untag(stored.options.collinearity_blocks),
        ))
        plan = plan_request(untagged)
        converted, unmatched = drawn_frame_protein_results_to_search_frame(plan, untagged)
        tagged, _ = drawn_frame_protein_results_to_search_frame(plan_request(stored), stored)
    assert unmatched == ()
    # The untagged anchors land where the tagged ones do (F) ...
    assert spans(converted.options.collinearity_blocks) == spans(tagged.options.collinearity_blocks)
    assert spans(converted.options.collinearity_blocks) != spans(untagged.options.collinearity_blocks)
    # ... and the planner draws them as stored.
    drawn = project_source_bound_results(
        converted.options, comparison_record_bindings(plan.records, plan.provenance, search_frame=False),
    ).options
    assert spans(drawn.collinearity_blocks) == spans(untagged.options.collinearity_blocks)


@pytest.mark.linear
def test_a_session_47_result_matching_neither_frame_draws_but_is_not_written(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Re-review finding 1: a replay keeps the item and draws as stored; only a
    # writer of Session 48 refuses it.
    # A member of the reversed record (#5) whose span matches neither strand.
    def corrupt(fields: dict[str, Any]) -> None:
        member = next(
            member["fields"] for members in fields["orthogroups"].values() for member in members
            if member["fields"]["recordIndex"] == 4
        )
        for stored in (member, fields["memberByProteinId"][member["proteinId"]]["fields"]):
            stored["start"] += 1

    monkeypatch.chdir(tmp_path)
    source = _v47_protein_session("BGC0000708-BGC0000713", tmp_path, "comparison-canonical-orthogroups-1", corrupt)
    document = load_session_document(source)
    with materialize_session(document, output_directory=tmp_path) as materialized:
        adapted = adapt_session_request(session_to_request(materialized), session_drawing_artifacts(document))
    unconverted = adapted.migration_report.unconverted_protein_results
    assert unconverted and "member" in unconverted[0] and "record #5" in unconverted[0]

    assert "<svg" in _replay(source, tmp_path, "replay")
    with pytest.raises(SessionConversionError, match="matches neither strand"):
        _replay(source, tmp_path, "written", "--session_output", str(tmp_path / "out.gbdraw"))
    assert not (tmp_path / "out.gbdraw").exists()
    with pytest.raises(SessionConversionError):
        upgrade_session_document(source, temporary_directory=tmp_path)


def test_the_worker_helper_converts_a_session_47_drawing_like_the_upgrade(tmp_path: Path) -> None:
    # The Web boundary of the conversion returns the bytes the upgrade writes,
    # by stored resource ID, and nothing for a Session 48.
    from gbdraw.web_support.stored_protein_frames import stored_protein_results_to_search_frame_json

    source = _v47_protein_session("BGC0000708-BGC0000713", tmp_path)
    document = load_session_document(source)
    data = document.to_dict()
    upgraded = _embedded(upgrade_session_document(document, temporary_directory=tmp_path).document)
    with materialize_session(document, output_directory=tmp_path) as materialized:
        paths = json.dumps({key: str(path) for key, path in materialized.resource_paths.items()})

        def convert(version: int) -> dict[str, Any]:
            payload = json.dumps({"version": version, "renderRequest": data["renderRequest"]})
            return json.loads(stored_protein_results_to_search_frame_json(payload, paths, str(tmp_path)))["resources"]

        converted = convert(47)
        assert convert(48) == {}
    assert sorted(converted) == ["comparison-canonical-orthogroups-1", "comparison-canonical-protein-4"]
    for key, value in converted.items():
        assert value["data"] == upgraded["resources"][key]["data"]
        assert value["size"] == upgraded["resources"][key]["size"]

    # A result matching neither strand is a bounded conversion error (design section 4).
    def corrupt(fields: dict[str, Any]) -> None:
        member = next(
            member["fields"] for members in fields["orthogroups"].values() for member in members
            if member["fields"]["recordIndex"] == 4
        )
        for stored in (member, fields["memberByProteinId"][member["proteinId"]]["fields"]):
            stored["start"] += 1

    (tmp_path / "corrupt").mkdir()
    broken = load_session_document(_v47_protein_session(
        "BGC0000708-BGC0000713", tmp_path / "corrupt", "comparison-canonical-orthogroups-1", corrupt,
    ))
    with materialize_session(broken, output_directory=tmp_path) as materialized:
        with pytest.raises(SessionConversionError, match="matches neither strand"):
            stored_protein_results_to_search_frame_json(
                json.dumps({"version": 47, "renderRequest": broken.to_dict()["renderRequest"]}),
                json.dumps({key: str(path) for key, path in materialized.resource_paths.items()}),
                str(tmp_path),
            )


def test_an_upgrade_of_a_session_40_refuses_a_result_matching_neither_frame(tmp_path: Path) -> None:
    # Review finding 2: the 31-44 upgrade path writes Session 48 too, so it
    # refuses an unconverted item as the Session 46/47 path does.
    data = json.loads(_VERSION_40_LEGACY_ALIGNMENT_SESSION.read_text(encoding="utf-8"))
    resource_id = "comparison-canonical-orthogroups-1"
    typed = json.loads(base64.b64decode(data["resources"][resource_id]["data"]))
    fields = typed["value"]["fields"]
    member = next(
        member["fields"] for members in fields["orthogroups"].values() for member in members
        if member["fields"]["recordIndex"] == 4
    )
    for stored in (member, fields["memberByProteinId"][member["proteinId"]]["fields"]):
        stored["start"] += 1
    data["resources"][resource_id] = _with_bytes(
        data["resources"][resource_id], json.dumps(typed, separators=(",", ":")).encode("utf-8"),
    )
    with pytest.raises(SessionConversionError, match="matches neither strand"):
        upgrade_session_document(data, temporary_directory=tmp_path)


def test_two_mode_session_48_moves_to_drawings_with_no_saved_value_lost() -> None:
    from gbdraw.session_io import WEB_BINDING_CARD_SLOTS, WEB_BINDING_MODE_SLOTS, drawings_document_of_mode_scoped

    with gzip.open(_TWO_MODE_V48_SESSION, "rt", encoding="utf-8") as handle:
        source = json.load(handle)
    document, facts, _rekeys = drawings_document_of_mode_scoped(source, legend_rows="document")
    load_session_mapping(document)

    linear, circular = document["drawings"]
    # Linear was shown at Save; Circular is kept because its genome binding
    # and its settings are used, although Session 48 kept no Circular Result.
    assert [(drawing["id"], drawing["name"], drawing["mode"]) for drawing in (linear, circular)] == [
        ("linear", "Linear", "linear"),
        ("circular", "Circular", "circular"),
    ]
    assert document["ui"]["activeDrawingId"] == "linear"
    assert facts == {"cardRowsAreFileRows": False, "proteinResultsInDrawnFrame": False}
    assert linear["renderRequest"] == source["renderRequest"]
    assert linear["results"] == source["results"]
    assert circular["renderRequest"] is None and circular["results"] == []
    for drawing in (linear, circular):
        mode_slice = source["modes"][drawing["mode"]]
        # The one Circular genome becomes the File card record-1, so the `#1` selector reads as that record.
        moved_config = copy.deepcopy(mode_slice["config"])
        if drawing["mode"] == "circular":
            for row in moved_config["adv"]["multi_record_positions"]:
                assert row["selector"] == "#1"
                row["selector"] = "record-1"
        assert drawing["config"] == moved_config
        assert drawing["features"] == mode_slice["features"]
        for key, value in mode_slice["editorState"]["legend"].items():
            assert drawing["editorState"]["legend"][key] == value
        assert drawing["editorState"]["featureStrokes"] == mode_slice["editorState"]["featureStrokes"]
        assert {key: drawing["ui"][key] for key in mode_slice["ui"]} == mode_slice["ui"]
        # Each drawing keeps the LOSAT entry; its next Generate prunes it.
        assert drawing["losatCache"] == source["losatCache"]
        assert len(drawing["losatCache"]["entries"]) == 1
    assert circular["config"]["fileImports"] == {"d_color": {
        "CDS": {"color": "#123456", "handColor": None}, "tRNA": {"color": "#654321", "handColor": None},
    }}
    bindings = source["webFiles"]["bindings"]
    for drawing in (linear, circular):
        slots = {"schema"} | WEB_BINDING_CARD_SLOTS | WEB_BINDING_MODE_SLOTS[drawing["mode"]]
        kept = {key: value for key, value in bindings.items() if key in slots}
        if drawing["mode"] == "circular":
            # c_gb, c_gff and c_fasta become one File card per file.
            assert (bindings["c_gb"]["resourceId"], bindings["c_gff"], bindings["c_fasta"]) == (
                "record-2-genbank", None, None,
            )
            kept["circularSources"] = [
                {"uid": "record-1", "gb": bindings["c_gb"], "gff": None, "fasta": None}
            ]
        assert drawing["webFiles"]["bindings"] == kept
    assert set(linear["webFiles"]["bindings"]) | set(circular["webFiles"]["bindings"]) == (
        set(bindings) - {"c_gb", "c_gff", "c_fasta"} | {"circularSources"}
    )
    assert linear["webFiles"]["linearRecordMetadata"] == source["webFiles"]["linearRecordMetadata"]
    assert document["webFiles"] == {"resourceOriginalNames": source["webFiles"]["resourceOriginalNames"]}
    assert document["resources"] == source["resources"]
    assert document["ui"]["losatExecution"] == source["ui"]["losatExecution"]


def test_two_mode_session_48_linear_drawing_replays_as_the_old_session(tmp_path: Path) -> None:
    # OIC-030: the first drawing renders as the old Session replays.
    upgraded = upgrade_session_document(_TWO_MODE_V48_SESSION, temporary_directory=tmp_path).document
    assert upgraded.version == CURRENT_SESSION_VERSION
    with materialize_session(_TWO_MODE_V48_SESSION, output_directory=tmp_path / "v48") as materialized:
        old = render_session(materialized)
    with materialize_session(upgraded, output_directory=tmp_path / "v49") as materialized:
        new = render_session(materialized, drawing="linear")
    assert len(old.output_paths) == len(new.output_paths) == 1
    assert new.output_paths[0].read_text(encoding="utf-8") == old.output_paths[0].read_text(encoding="utf-8")


def test_upgrade_to_session_49_moves_a_session_47_after_its_current_upgrade(tmp_path: Path) -> None:
    source = Path(__file__).parent / "fixtures" / "sessions" / "cli-linear-blacklist-file.v47.gbdraw-session.json.gz"
    current = upgrade_session_document(source, temporary_directory=tmp_path).document
    assert current.version == CURRENT_SESSION_VERSION
    upgraded = upgrade_session_document(source, temporary_directory=tmp_path).document
    data = upgraded.to_dict()
    assert data["version"] == CURRENT_SESSION_VERSION
    assert [drawing["id"] for drawing in data["drawings"]] == ["linear"]
    assert data["drawings"][0]["renderRequest"] == drawing_view(current.to_dict())["renderRequest"]
    assert upgrade_session_document(upgraded).document.to_dict() == data


def test_binding_names_read_the_web_bindings_as_the_web_walker_does() -> None:
    # The vector tests/web/session-resources.test.mjs pins `boundResourceFileNames` with
    # (gbdraw/web/js/services/loaded-resource-names.js): document order at any depth (composites included), the first named
    # binding of a resource wins, and a binding without a name gives none.
    names: dict[str, str] = {}
    session_migration._binding_names(
        {
            "schema": 2,
            "c_depth": [{"resourceId": "r1", "name": "x.bed~"}, {"resourceId": "r2", "name": ""}],
            "circularSources": [
                {"uid": "card-1", "gb": {"resourceId": "r3", "name": "a.gb", "components": [{"resourceId": "r4", "name": "b.gb"}]}}
            ],
            "d_color": {"resourceId": "r1", "name": "later.tsv"},
            "t_color": {"resourceId": "r2", "name": "Default colors file.tsv"},
            "blacklist": None,
        },
        names,
    )
    assert list(names.items()) == [("r1", "x.bed~"), ("r3", "a.gb"), ("r4", "b.gb"), ("r2", "Default colors file.tsv")]
    empty: dict[str, str] = {}
    session_migration._binding_names(None, empty)
    assert empty == {}


def _released_linear_blast_session(
    tmp_path: Path, *, cli: bool, format_first: bool = False, nameless_table: bool = False
) -> dict[str, object]:
    """A Session 30 of two records and the BLAST table between them, as its CLI (``cliInvocation``; ``format_first``:
    the command gave ``--format`` before its files) or Web (``files.linearSeqs[0].blast``) wrote it;
    ``nameless_table``: the table's entry has no name."""

    def embedded(path: Path, *, named: bool = True) -> dict[str, object]:
        content = path.read_bytes()
        entry: dict[str, object] = {"type": "text/plain", "size": len(content), "lastModified": 0,
                                    "data": base64.b64encode(content).decode("ascii")}
        return {"name": path.name, **entry} if named else entry

    rows = []
    for index, record_id in enumerate(("query-a", "subject-b")):
        sequence = "".join("ACGT"[(position * (index + 3)) % 4] for position in range(600))
        SeqIO.write(SeqRecord(Seq(sequence), id=record_id, annotations={"molecule_type": "DNA"}),
                    tmp_path / f"{record_id}.gb", "genbank")
    rows.append("query-a\tsubject-b\t95.0\t200\t10\t0\t101\t300\t151\t350\t1e-50\t300\n")
    (tmp_path / "pair hits.tsv").write_text("".join(rows), encoding="utf-8")
    seqs = [
        {"uid": "cli-seq-1", "gb": embedded(tmp_path / "query-a.gb"),
         "blast": embedded(tmp_path / "pair hits.tsv", named=not nameless_table)},
        {"uid": "cli-seq-2", "gb": embedded(tmp_path / "subject-b.gb"), "blast": None},
    ]
    session: dict[str, object] = {
        "format": "gbdraw-session",
        "version": 30,
        "createdAt": "2026-07-30T00:00:00Z",
        "config": {"form": {"prefix": "released-blast"}, "adv": {}},
        "ui": {"mode": "linear", "lInputType": "gb"},
        "files": {"linearSeqs": seqs},
    }
    if cli:
        files = ["--gbk", "query-a.gb", "subject-b.gb", "-b", "pair hits.tsv"]
        shift = 2 if format_first else 0
        session["cliInvocation"] = {
            "schema": 1,
            "mode": "linear",
            "args": ["--format", "svg", *files] if format_first else [*files, "--format", "svg"],
            "renderFormats": ["svg"],
            "fileBindings": [
                {"argIndex": 1 + shift, "slot": "files.linearSeqs[0].gb", "name": "query-a.gb"},
                {"argIndex": 2 + shift, "slot": "files.linearSeqs[1].gb", "name": "subject-b.gb"},
                {"argIndex": 4 + shift, "slot": "files.linearSeqs[0].blast", "name": "pair hits.tsv"},
            ],
            "generatedBy": "gbdraw",
        }
    return session


@pytest.mark.parametrize(
    ("cli", "format_first"), ((True, False), (True, True), (False, False)),
    ids=("cli-invocation", "cli-invocation-format-first", "web-form"),
)
def test_a_replayed_session_30_names_its_comparison_and_files_by_their_names_not_their_copies(
    tmp_path: Path, cli: bool, format_first: bool, caplog: pytest.LogCaptureFixture
) -> None:
    # OV-4161: a Session 27-30 replays from copies named '<role>-<file>' ('arg4-pair hits.tsv'); the Session the
    # replay writes names the comparison and every file by the name the Session gave it, and keeps it on.
    # OV-4425: so also when the command gave --format before its files, where the replay adds the old repeat shape.
    session_path = tmp_path / "released-blast.json"
    session_path.write_text(
        json.dumps(_released_linear_blast_session(tmp_path, cli=cli, format_first=format_first)), encoding="utf-8"
    )
    first, second = tmp_path / "first.gbdraw", tmp_path / "second.gbdraw"
    for source, sidecar in ((session_path, first), (first, second)):
        caplog.clear()
        with caplog.at_level("INFO"):
            linear_main(["--session", str(source), "--output", str(tmp_path / sidecar.stem), "--format", "svg",
                         "--session_output", str(sidecar)])
        # The log and the input summary name each file so too (S2d), not 'arg1-query-a.gb' / 'arg4-pair_hits.tsv'.
        logged = [record.getMessage() for record in caplog.records]
        assert [line.partition(" (")[2].partition(")")[0] for line in logged if line.startswith("Record ")
                and ", record 1 of 1" in line] == ["query-a.gb", "subject-b.gb"]
        assert [line.partition(" (record #")[0] for line in logged if line.startswith("Comparison table ")] == [
            "Comparison table pair hits.tsv"
        ]
        saved = load_session_document(sidecar)
        request = drawing_view(saved.to_dict(), mode="linear")["renderRequest"]
        assert [item.get("sourceName") for item in request["comparisons"] if item["kind"] == "nucleotideBlast"] == [
            "pair hits.tsv"
        ]
        # Each file is one resource, stored under its name as a fresh run of the same files stores it (the writer
        # keeps a file-safe name, 'pair_hits.tsv'), not under its copy's name.
        assert sorted(descriptor["name"] for descriptor in saved.resources.descriptors.values()) == [
            "pair_hits.tsv", "query-a.gb", "subject-b.gb"
        ]
        # Each file binding of the command the Session keeps points at its file's argument (OV-4425).
        (drawing,) = saved.to_dict()["drawings"]
        invocation = drawing["cliInvocation"]
        bindings = invocation["fileBindings"]
        assert [invocation["args"][binding["argIndex"]] for binding in bindings] == (
            ["query-a.gb", "subject-b.gb", "pair hits.tsv"] if cli else [binding["name"] for binding in bindings]
        )
    assert (tmp_path / "first.svg").read_bytes() == (tmp_path / "second.svg").read_bytes()


def test_a_replayed_session_30_crops_a_region_named_by_its_file_as_a_fresh_run_does(tmp_path: Path) -> None:
    # OV-4162: a Session 27-30 replays from copies named '<role>-<file>' ('arg1-query-a.gb'); a saved
    # '--region query-a.gb:...' selects the record by the name the Session gave its file, as the fresh run did.
    region = "query-a.gb:query-a:100-400"
    legacy = _released_linear_blast_session(tmp_path, cli=True)
    invocation = legacy["cliInvocation"]
    assert isinstance(invocation, dict)
    invocation["args"] = [*invocation["args"], "--region", region]
    session_path = tmp_path / "released-blast.json"
    session_path.write_text(json.dumps(legacy), encoding="utf-8")
    fresh, first, second = tmp_path / "fresh.gbdraw", tmp_path / "first.gbdraw", tmp_path / "second.gbdraw"
    linear_main(["--gbk", str(tmp_path / "query-a.gb"), str(tmp_path / "subject-b.gb"), "-b", str(tmp_path / "pair hits.tsv"),
                 "--region", region, "--output", str(tmp_path / "fresh"), "--format", "svg", "--session_output", str(fresh)])
    # The legacy replay, then the canonical replay of the Session it writes.
    for source, sidecar in ((session_path, first), (first, second)):
        linear_main(["--session", str(source), "--output", str(tmp_path / sidecar.stem), "--format", "svg",
                     "--session_output", str(sidecar)])
    windows = [
        [record["windows"] for record in drawing_view(load_session_document(path).to_dict(), mode="linear")[
            "renderRequest"]["records"]]
        for path in (fresh, first, second)
    ]
    assert windows[0] == [[{"start": 100, "end": 400, "reverseComplement": False, "column": None}], []]
    assert windows[1] == windows[0] and windows[2] == windows[0]
    assert (tmp_path / "first.svg").read_bytes() == (tmp_path / "fresh.svg").read_bytes()
    assert (tmp_path / "second.svg").read_bytes() == (tmp_path / "fresh.svg").read_bytes()


def test_a_replayed_session_30_names_a_file_entry_without_a_name_as_web_load_does(tmp_path: Path) -> None:
    # Review r1 L-1: a stored file entry without a name is the File Web Load names 'file'; the replay's Session
    # stores it so, once (not as 'embedded-file' beside a second copy of its bytes).
    session_path = tmp_path / "released-blast.json"
    session_path.write_text(
        json.dumps(_released_linear_blast_session(tmp_path, cli=False, nameless_table=True)), encoding="utf-8"
    )
    sidecar = tmp_path / "first.gbdraw"
    linear_main(["--session", str(session_path), "--output", str(tmp_path / "first"), "--format", "svg",
                 "--session_output", str(sidecar)])
    saved = load_session_document(sidecar)
    request = drawing_view(saved.to_dict(), mode="linear")["renderRequest"]
    assert [item.get("sourceName") for item in request["comparisons"] if item["kind"] == "nucleotideBlast"] == ["file"]
    assert sorted(descriptor["name"] for descriptor in saved.resources.descriptors.values()) == [
        "file", "query-a.gb", "subject-b.gb"
    ]


def test_a_replayed_session_30_names_the_files_of_its_cli_tables_as_a_fresh_run_does(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # OV-4438: a Session 30 that main wrote for '--records_table ... --conservation_table ...' (#282 up to #293) holds
    # each file a table names under files.cliTables; the replay reads them from copies ('files_cliInputs_1-query-a.gb')
    # and names them, in the ring label, the log and the Session it writes, as a fresh run of the same files does.
    sequence = "".join("ACGT"[(position * 3) % 4] for position in range(600))
    SeqIO.write(SeqRecord(Seq(sequence), id="query-a", annotations={"molecule_type": "DNA"}),
                tmp_path / "query-a.gb", "genbank")
    hits = "".join(f"query-a\tsubject-b\t9{index}.0\t100\t5\t0\t{start}\t{start + 99}\t1\t100\t1e-30\t180\n"
                   for index, start in enumerate((1, 201, 401)))
    files = {
        "records.tsv": b"gbk\nquery-a.gb\n",
        "query-a.gb": (tmp_path / "query-a.gb").read_bytes(),
        "conservation.tsv": b"blast\nringB.tsv\n",
        "ringB.tsv": hits.encode(),
    }
    for name, content in files.items():
        (tmp_path / name).write_bytes(content)
    session = {
        "format": "gbdraw-session", "version": 30, "createdAt": "2026-07-12T00:00:00Z",
        "config": {"form": {"prefix": "old"}, "adv": {}},
        "ui": {"mode": "circular"},
        "files": {
            "cliInputs": [
                {"name": name, "type": "text/plain", "size": len(content), "lastModified": 0,
                 "data": base64.b64encode(content).decode("ascii")}
                for name, content in files.items()
            ],
            "cliTables": [
                {"argIndex": 1, "kind": "records", "slot": "files.cliInputs[0]", "dependencies": [
                    {"rowIndex": 0, "rowNumber": 2, "column": "gbk", "slot": "files.cliInputs[1]"}]},
                {"argIndex": 3, "kind": "conservation", "slot": "files.cliInputs[2]", "dependencies": [
                    {"rowIndex": 0, "rowNumber": 2, "column": "blast", "slot": "files.cliInputs[3]"}]},
            ],
        },
        "cliInvocation": {
            "schema": 1, "mode": "circular",
            "args": ["--records_table", "records.tsv", "--conservation_table", "conservation.tsv", "-f", "svg"],
            "renderFormats": ["svg"],
            "fileBindings": [{"argIndex": 1, "slot": "files.cliInputs[0]", "name": "records.tsv"},
                             {"argIndex": 3, "slot": "files.cliInputs[2]", "name": "conservation.tsv"}],
            "generatedBy": "gbdraw",
        },
    }
    session_path = tmp_path / "old.json"
    session_path.write_text(json.dumps(session), encoding="utf-8")

    def drawn(arguments: list[str], name: str) -> tuple[list[str], list[str], list[str], object]:
        caplog.clear()
        with caplog.at_level("INFO"):
            circular_main([*arguments, "--output", str(tmp_path / name), "--format", "svg",
                           "--session_output", str(tmp_path / f"{name}.gbdraw")])
        svg = (tmp_path / f"{name}.svg").read_text(encoding="utf-8")
        records = [message.partition(" (")[2].partition(")")[0] for message in caplog.messages
                   if message.startswith("Record ")]
        saved = load_session_document(tmp_path / f"{name}.gbdraw")
        request = drawing_view(saved.to_dict(), mode="circular")["renderRequest"]
        return (
            sorted(set(re.findall(r'data-track-label="([^"]*)"', svg))),
            records,
            sorted(descriptor["name"] for descriptor in saved.resources.descriptors.values()),
            request["diagramOptions"].get("conservationLabels"),
        )

    fresh = drawn(["--records_table", str(tmp_path / "records.tsv"),
                   "--conservation_table", str(tmp_path / "conservation.tsv")], "fresh")
    assert fresh[:3] == (["ringB"], ["query-a.gb", "query-a.gb"], ["query-a.gb", "ringB.tsv"])
    assert drawn(["--session", str(session_path)], "replay") == fresh


def _released_circular_depth_session(tmp_path: Path, depth_name: str, depth_text: str) -> dict[str, object]:
    """A Session 30 whose CLI drew one record with one depth file, which it stored as ``depth_name``."""

    def entry(name: str, content: bytes) -> dict[str, object]:
        return {"name": name, "type": "text/plain", "size": len(content), "lastModified": 0,
                "data": base64.b64encode(content).decode("ascii")}

    sequence = "".join("ACGT"[(position * 3) % 4] for position in range(600))
    SeqIO.write(SeqRecord(Seq(sequence), id="query-a", annotations={"molecule_type": "DNA"}),
                tmp_path / "query-a.gb", "genbank")
    return {
        "format": "gbdraw-session", "version": 30, "createdAt": "2026-07-30T00:00:00Z",
        "config": {"form": {"prefix": "released-depth"}, "adv": {}},
        "ui": {"mode": "circular"},
        "files": {"c_gb": entry("query-a.gb", (tmp_path / "query-a.gb").read_bytes()),
                  "c_depth": [entry(depth_name, depth_text.encode())]},
        "cliInvocation": {
            "schema": 1, "mode": "circular",
            "args": ["--gbk", "query-a.gb", "--depth_track", depth_name, "--format", "svg"],
            "renderFormats": ["svg"],
            "fileBindings": [{"argIndex": 1, "slot": "files.c_gb", "name": "query-a.gb"},
                             {"argIndex": 3, "slot": "files.c_depth[0]", "name": depth_name}],
            "generatedBy": "gbdraw",
        },
    }


def test_a_replayed_session_30_names_its_depth_file_by_its_name_not_its_copy(tmp_path: Path) -> None:
    # OV-4426: the replay's Session stores the depth file once, as 'cov.tsv' as a fresh run of the same files does,
    # not as its copy 'arg3-cov.tsv' beside a second copy of its bytes.
    session_path = tmp_path / "released-depth.json"
    depth_text = "".join(f"query-a\t{position}\t{position % 7}\n" for position in range(1, 601))
    session_path.write_text(json.dumps(_released_circular_depth_session(tmp_path, "cov.tsv", depth_text)))
    first, second = tmp_path / "first.gbdraw", tmp_path / "second.gbdraw"
    for source, sidecar in ((session_path, first), (first, second)):
        circular_main(["--session", str(source), "--output", str(tmp_path / sidecar.stem), "--format", "svg",
                       "--session_output", str(sidecar)])
        saved = load_session_document(sidecar)
        assert sorted(descriptor["name"] for descriptor in saved.resources.descriptors.values()) == [
            "cov.tsv", "query-a.gb"
        ]


def test_a_replayed_session_30_reads_its_depth_file_by_its_name_as_a_fresh_run_does(tmp_path: Path) -> None:
    # OV-4426: a depth file stored as 'peaks.bed\x07' is no BED file by its name (a fresh run, and Web Load, read its
    # columns); its replay copy 'arg3-peaks.bed' must not make the replay read it as BED and draw another axis.
    name = "peaks.bed\x07"
    depth_text = "query-a\t100\t400\nquery-a\t300\t600\nquery-a\t500\t590\n"
    session_path = tmp_path / "released-depth.json"
    session_path.write_text(json.dumps(_released_circular_depth_session(tmp_path, name, depth_text)))
    circular_main(["--session", str(session_path), "-o", str(tmp_path / "replay"), "-f", "svg"])
    (tmp_path / name).write_text(depth_text)
    circular_main(["--gbk", str(tmp_path / "query-a.gb"), "--depth_track", str(tmp_path / name),
                   "-o", str(tmp_path / "fresh"), "-f", "svg"])

    def axis(path: Path) -> list[str]:
        return re.findall(r">(\[[^<]*\])<", path.read_text(encoding="utf-8"))

    assert axis(tmp_path / "replay.svg") == axis(tmp_path / "fresh.svg") != []
