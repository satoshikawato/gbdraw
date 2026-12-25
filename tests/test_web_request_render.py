from __future__ import annotations

import base64

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import pandas as pd
import pytest

from gbdraw.web_support.feature_catalog import FEATURE_CATALOG_SCHEMA
from gbdraw.api import (
    CircularBatchRequest,
    CircularDiagramRequest,
    InMemoryRecordSource,
    LinearDiagramOptions,
    LinearDiagramRequest,
    RecordInput,
    RenderOutputRequest,
)
from gbdraw.exceptions import ValidationError
from gbdraw.session import build_session_document
from tests.utils.session_files import embedded_session
from tests.utils.session_drawing_view import drawing_view
import gbdraw.web_support.request_render as web_request_render
from tests.utils.web_render_result import web_result_svg
from gbdraw.web_support.request_render import (
    render_embedded_canonical_web_request,
    render_staged_canonical_web_request,
)


def _embedded_document(document):
    return embedded_session(document.to_dict(), document.resources.sources)


def test_embedded_web_request_renders_through_typed_api(tmp_path) -> None:
    record = SeqRecord(Seq("ATGC" * 25), id="web-record")
    record.annotations["molecule_type"] = "DNA"
    document = drawing_view(_embedded_document(build_session_document(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            output=RenderOutputRequest(
                output_prefix="web-result",
                formats=("svg",),
            ),
        )
    )))

    workspace = tmp_path / "render-workspace"
    result = render_embedded_canonical_web_request(
        document["renderRequest"],
        resources=document["resources"],
        workspace=workspace,
    )

    assert [item["name"] for item in result["results"]] == ["web-result.svg"]
    assert web_result_svg(result["results"][0]).startswith("<svg")
    assert not workspace.exists()



def test_a_web_render_never_joins_the_svg_body(tmp_path, monkeypatch) -> None:
    """OV-3027: the Web render built the whole SVG text as one string three times (the written file, the reply's
    ``content`` and its prolog copy); a second human chromosome 1 render ran out of memory joining 133 MB. The
    Worker sends the pieces, so neither the reply nor the file it writes joins them."""

    from gbdraw.render.document import DocumentParts

    def joined(_parts: DocumentParts) -> str:
        raise AssertionError("the Web render joined the SVG body")

    monkeypatch.setattr(DocumentParts, "body", joined)
    record = SeqRecord(Seq("ATGC" * 250), id="no-join-record")
    record.annotations["molecule_type"] = "DNA"
    record.features.append(SeqFeature(FeatureLocation(10, 400, strand=1), type="CDS", qualifiers={"product": ["p"]}))
    document = drawing_view(_embedded_document(build_session_document(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            output=RenderOutputRequest(output_prefix="no-join", formats=("svg",)),
        )
    )))
    result = render_embedded_canonical_web_request(
        document["renderRequest"], resources=document["resources"], workspace=tmp_path / "render-workspace"
    )

    (item,) = result["results"]
    assert set(item) == {"name", "document"}
    assert web_result_svg(item).startswith("<svg")
    assert result["featureCatalog"]["items"][0]["features"]


def test_staged_web_request_renders_and_cleans_worker_workspace(tmp_path) -> None:
    record = SeqRecord(Seq("ATGC" * 25), id="staged-web-record")
    record.annotations["molecule_type"] = "DNA"
    document = drawing_view(_embedded_document(build_session_document(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            output=RenderOutputRequest(
                output_prefix="staged-web-result",
                formats=("svg",),
            ),
        )
    )))
    workspace = tmp_path / "gbdraw-web-render-1"
    resources_directory = workspace / "resources"
    resources_directory.mkdir(parents=True)
    (workspace / ".gbdraw-worker-render-workspace").touch()
    resource_paths = {}
    for index, (resource_id, entry) in enumerate(document["resources"].items(), start=1):
        path = resources_directory / f"{index:04d}.bin"
        path.write_bytes(base64.b64decode(entry["data"], validate=True))
        resource_paths[resource_id] = path

    diagnostics = {"timingsMs": {}, "metrics": {}}
    result = render_staged_canonical_web_request(
        document["renderRequest"],
        resource_paths=resource_paths,
        workspace=workspace,
        _diagnostics=diagnostics,
    )

    assert [item["name"] for item in result["results"]] == [
        "staged-web-result.svg"
    ]
    assert web_result_svg(result["results"][0]).startswith("<svg")
    assert not workspace.exists()
    metrics = diagnostics["metrics"]
    assert {
        name: metrics[name]
        for name in (
            "featureCatalogSvgParseCount",
            "featureCatalogFullDomTraversalCount",
            "featureCatalogRenderedFeatureCollectionCount",
            "featureCatalogCatalogOnlyDomMutationCount",
            "featureCatalogFeatureCandidateCount",
            "featureCatalogUniqueRenderedFeatureCount",
            "featureCatalogMatchCandidateCount",
            "featureCatalogAnnotationCandidateCount",
        )
    } == {
        "featureCatalogSvgParseCount": 1,
        "featureCatalogFullDomTraversalCount": 1,
        "featureCatalogRenderedFeatureCollectionCount": 1,
        "featureCatalogCatalogOnlyDomMutationCount": 0,
        "featureCatalogFeatureCandidateCount": 0,
        "featureCatalogUniqueRenderedFeatureCount": 0,
        "featureCatalogMatchCandidateCount": 0,
        "featureCatalogAnnotationCandidateCount": 0,
    }
    assert metrics["featureCatalogDomElementCount"] > 0

    repeated = render_embedded_canonical_web_request(
        document["renderRequest"],
        resources=document["resources"],
        workspace=workspace,
    )

    assert repeated["results"] == result["results"]
    assert not workspace.exists()

    linked_workspace = tmp_path / "gbdraw-web-render-2"
    linked_resources = linked_workspace / "resources"
    linked_resources.mkdir(parents=True)
    (linked_workspace / ".gbdraw-worker-render-workspace").touch()
    cache_directory = tmp_path / "gbdraw-web-render-resource-cache"
    cache_directory.mkdir()
    linked_paths = {}
    cache_paths = []
    for index, (resource_id, entry) in enumerate(document["resources"].items(), start=1):
        cache_path = cache_directory / f"render-resource-{index}.bin"
        cache_path.write_bytes(base64.b64decode(entry["data"], validate=True))
        linked_path = linked_resources / f"{index:04d}.bin"
        linked_path.symlink_to(cache_path)
        linked_paths[resource_id] = linked_path
        cache_paths.append(cache_path)

    linked = render_staged_canonical_web_request(
        document["renderRequest"],
        resource_paths=linked_paths,
        workspace=linked_workspace,
    )

    assert linked["results"] == result["results"]
    assert not linked_workspace.exists()
    assert all(path.is_file() for path in cache_paths)


def test_staged_web_request_rejects_an_overlong_output_prefix_before_rendering(tmp_path) -> None:
    from gbdraw.web_support.error_adapter import serialize_web_error

    record = SeqRecord(Seq("ATGC" * 25), id="staged-web-record")
    record.annotations["molecule_type"] = "DNA"
    document = drawing_view(_embedded_document(build_session_document(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            output=RenderOutputRequest(output_prefix="staged", formats=("svg",)),
        )
    )))
    workspace = tmp_path / "gbdraw-web-render-1"
    resources_directory = workspace / "resources"
    resources_directory.mkdir(parents=True)
    (workspace / ".gbdraw-worker-render-workspace").touch()
    resource_paths = {}
    for index, (resource_id, entry) in enumerate(document["resources"].items(), start=1):
        path = resources_directory / f"{index:04d}.bin"
        path.write_bytes(base64.b64decode(entry["data"], validate=True))
        resource_paths[resource_id] = path
    request = dict(document["renderRequest"])
    # Longer than a file name may be, so writing the outputs would fail.
    request["output"] = {**request["output"], "prefix": "x" * 300}

    with pytest.raises(ValidationError) as caught:
        render_staged_canonical_web_request(
            request,
            resource_paths=resource_paths,
            workspace=workspace,
        )

    payload = serialize_web_error(
        caught.value, operation="generate", stage="resource-staging"
    )
    assert payload["code"] == "INPUT_INVALID"
    assert payload["stage"] == "request-validation"
    assert payload["context"] == {"field": "output_prefix", "reason": "FILENAME_LENGTH"}
    assert "secondary" not in payload
    assert not workspace.exists()


def test_staged_web_request_preserves_workspace_without_worker_marker(tmp_path) -> None:
    workspace = tmp_path / "gbdraw-web-render-1"
    resources_directory = workspace / "resources"
    resources_directory.mkdir(parents=True)
    sentinel = workspace / "owner-data.txt"
    sentinel.write_text("preserve", encoding="utf-8")

    with pytest.raises(
        ValidationError,
        match="staged Web render workspace is incomplete",
    ):
        render_staged_canonical_web_request(
            {},
            resource_paths={},
            workspace=workspace,
        )

    assert sentinel.read_text(encoding="utf-8") == "preserve"


def test_embedded_web_request_rejects_duplicate_materialized_names(tmp_path) -> None:
    record = SeqRecord(Seq("ATGC" * 25), id="web-record")
    record.annotations["molecule_type"] = "DNA"
    document = drawing_view(_embedded_document(build_session_document(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
        )
    )))
    resources = dict(document["resources"])
    resource_id, entry = next(iter(resources.items()))
    resources["duplicate-resource"] = dict(entry)

    workspace = tmp_path / "failed-render-workspace"
    try:
        render_embedded_canonical_web_request(
            document["renderRequest"],
            resources=resources,
            workspace=workspace,
        )
    except Exception as exc:
        assert "Duplicate Web render resource filename" in str(exc)
    else:  # pragma: no cover - defensive assertion.
        raise AssertionError("Duplicate materialized names must be rejected.")
    assert not workspace.exists()


def test_embedded_web_request_refuses_and_preserves_preexisting_workspace(
    tmp_path,
) -> None:
    record = SeqRecord(Seq("ATGC" * 25), id="web-record")
    record.annotations["molecule_type"] = "DNA"
    document = drawing_view(_embedded_document(build_session_document(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
        )
    )))
    workspace = tmp_path / "preexisting-workspace"
    workspace.mkdir()
    sentinel = workspace / "owner-data.txt"
    sentinel.write_text("preserve", encoding="utf-8")

    with pytest.raises(
        ValidationError,
        match="Web render workspace must not already exist",
    ):
        render_embedded_canonical_web_request(
            document["renderRequest"],
            resources=document["resources"],
            workspace=workspace,
        )

    assert sentinel.read_text(encoding="utf-8") == "preserve"


def test_embedded_web_request_reports_cleanup_failure_after_success(
    tmp_path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    record = SeqRecord(Seq("ATGC" * 25), id="web-record")
    record.annotations["molecule_type"] = "DNA"
    document = drawing_view(_embedded_document(build_session_document(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
        )
    )))
    workspace = tmp_path / "cleanup-failure-workspace"

    def fail_cleanup(_path) -> None:
        raise OSError("cleanup blocked")

    monkeypatch.setattr(web_request_render.shutil, "rmtree", fail_cleanup)

    with pytest.raises(
        ValidationError,
        match="temporary Web render workspace could not be cleaned up",
    ) as exc_info:
        render_embedded_canonical_web_request(
            document["renderRequest"],
            resources=document["resources"],
            workspace=workspace,
        )

    assert isinstance(exc_info.value.__cause__, OSError)
    assert workspace.exists()


def test_embedded_web_request_preserves_render_error_when_cleanup_fails(
    tmp_path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    record = SeqRecord(Seq("ATGC" * 25), id="web-record")
    record.annotations["molecule_type"] = "DNA"
    document = drawing_view(_embedded_document(build_session_document(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
        )
    )))
    resources = dict(document["resources"])
    _, entry = next(iter(resources.items()))
    resources["duplicate-resource"] = dict(entry)
    workspace = tmp_path / "render-and-cleanup-failure-workspace"

    def fail_cleanup(_path) -> None:
        raise OSError("cleanup blocked")

    monkeypatch.setattr(web_request_render.shutil, "rmtree", fail_cleanup)

    with pytest.raises(
        ValidationError,
        match="Duplicate Web render resource filename",
    ) as exc_info:
        render_embedded_canonical_web_request(
            document["renderRequest"],
            resources=resources,
            workspace=workspace,
        )

    assert any(
        "workspace cleanup also failed: cleanup blocked" in note
        for note in getattr(exc_info.value, "__notes__", ())
    )
    assert workspace.exists()


def test_cleanup_diagnostic_is_attached_without_baseexception_add_note() -> None:
    class LegacyStyleError(RuntimeError):
        add_note = None

    error = LegacyStyleError("primary")

    web_request_render._attach_exception_note(error, "cleanup failed")

    assert error.__notes__ == ["cleanup failed"]


def test_embedded_web_request_preserves_in_memory_comparison_metadata(
    tmp_path,
) -> None:
    records = [
        SeqRecord(Seq("ATGC" * 250), id=record_id)
        for record_id in ("query-record", "subject-record")
    ]
    for record in records:
        record.annotations["molecule_type"] = "DNA"
    comparison = pd.DataFrame.from_records(
        [
            {
                "query": "query-record",
                "subject": "subject-record",
                "identity": 91.0,
                "alignment_length": 95,
                "mismatches": 0,
                "gap_opens": 0,
                "qstart": 10,
                "qend": 105,
                "sstart": 20,
                "send": 115,
                "evalue": 1e-20,
                "bitscore": 180,
                "orthogroup_id": "og-web",
                "group_kind": "orthogroup",
                "group_scope": "cross_record",
            }
        ]
    )
    document = drawing_view(_embedded_document(build_session_document(
        LinearDiagramRequest(
            records=tuple(
                RecordInput(source=InMemoryRecordSource(record))
                for record in records
            ),
            options=LinearDiagramOptions(protein_comparisons=(comparison,)),
            output=RenderOutputRequest(
                output_prefix="web-comparison",
                formats=("svg",),
            ),
        )
    )))

    workspace = tmp_path / "comparison-workspace"
    result = render_embedded_canonical_web_request(
        document["renderRequest"],
        resources=document["resources"],
        workspace=workspace,
    )
    svg = web_result_svg(result["results"][0])

    assert not workspace.exists()
    assert 'data-group-kind="orthogroup"' in svg
    assert 'data-group-scope="cross_record"' in svg
    assert 'data-orthogroup-id="og-web"' in svg


def test_web_request_carries_unmatched_comparison_table_id_warnings(tmp_path) -> None:
    """PD-OI-074: browser execution discards logging, so the warning rides on metadata."""

    from gbdraw.api import LinearComparison
    from gbdraw.io.comparisons import COMPARISON_COLUMNS

    def render(query: str, subject: str) -> dict:
        records = [SeqRecord(Seq("ATGC" * 750), id=record_id) for record_id in ("R2", "R3")]
        for record in records:
            record.annotations["molecule_type"] = "DNA"
        hits = pd.DataFrame(
            [[query, subject, 99.0, 1000, 0, 0, 2001, 3000, 1, 1000, 1e-100, 1800.0]],
            columns=COMPARISON_COLUMNS,
        )
        document = drawing_view(_embedded_document(build_session_document(
            LinearDiagramRequest(
                records=tuple(
                    RecordInput(source=InMemoryRecordSource(record)) for record in records
                ),
                options=LinearDiagramOptions(linear_comparisons=(LinearComparison(0, 1, hits),)),
                output=RenderOutputRequest(output_prefix="web-ids", formats=("svg",)),
            )
        )))
        return render_embedded_canonical_web_request(
            document["renderRequest"],
            resources=document["resources"],
            workspace=tmp_path / f"workspace-{query}",
        )

    unmatched = render("contig_A", "contig_B")
    assert unmatched["metadata"]["comparisonWarnings"] == [
        {
            "code": "comparison_record_id_unmatched",
            "queryRecordIndex": 0,
            "subjectRecordIndex": 1,
            "queryRecordId": "R2",
            "subjectRecordId": "R3",
            "rowCount": 1,
            "exampleIds": ["contig_A", "contig_B"],
            "message": (
                "Comparison between query record #1 'R2' and subject record #2 'R3': "
                "1 row(s) use sequence IDs that match no displayed record "
                "('contig_A', 'contig_B'); these rows are drawn on the records "
                "assigned by position."
            ),
            "resultIndex": 0,
            "resultName": "web-ids.svg",
        }
    ]
    assert 'data-query-record-id="R2"' in web_result_svg(unmatched["results"][0])
    assert render("R2", "R3")["metadata"]["comparisonWarnings"] == []


@pytest.mark.parametrize(
    ("formats", "output_prefix"),
    [
        (("svg",), "catalog-result"),
        (("interactive_svg",), "catalog-result.interactive"),
    ],
)
def test_web_request_returns_one_base_svg_and_compact_catalog(
    tmp_path,
    formats,
    output_prefix,
) -> None:
    record = SeqRecord(
        Seq("ATGAAATAAGGG"),
        id="catalog-record",
        annotations={"molecule_type": "DNA"},
        features=[
            SeqFeature(
                FeatureLocation(0, 12, strand=1),
                type="source",
                qualifiers={"organism": ["Catalog organism"]},
            ),
            SeqFeature(
                FeatureLocation(0, 9, strand=1),
                type="CDS",
                qualifiers={
                    "locus_tag": ["CATALOG_001"],
                    "product": ["catalog protein"],
                    "translation": ["MK"],
                },
            ),
        ],
    )
    document = drawing_view(_embedded_document(build_session_document(
        CircularDiagramRequest(
            records=(
                RecordInput(
                    source=InMemoryRecordSource(record),
                    record_key="catalog-record-key",
                ),
            ),
            output=RenderOutputRequest(
                output_prefix=output_prefix,
                formats=formats,
            ),
        )
    )))

    response = render_embedded_canonical_web_request(
        document["renderRequest"],
        resources=document["resources"],
        workspace=tmp_path / f"catalog-{'-'.join(formats)}",
    )

    assert [result["name"] for result in response["results"]] == [
        f"{output_prefix}.svg"
    ]
    catalog = response["featureCatalog"]
    assert catalog["schema"] == FEATURE_CATALOG_SCHEMA
    assert len(catalog["items"]) == 1
    item = catalog["items"][0]
    assert item["resultIndex"] == 0
    assert item["resultName"] == f"{output_prefix}.svg"
    assert item["recordKeys"] == ["catalog-record-key"]
    assert item["comparisonMatches"] == []
    assert "sequenceSources" not in item

    assert [feature["type"] for feature in item["biologicalFeatures"]] == ["CDS"]
    biological = item["biologicalFeatures"][0]
    assert biological["recordKey"] == "catalog-record-key"
    # The stored catalog holds no sequence (D5): /translation stays a qualifier.
    assert not {"nucleotide_sequence", "amino_acid_sequence", "sequence_warnings"} & set(biological)
    assert biological["qualifiers"]["translation"] == ["MK"]

    assert len(item["features"]) == 1
    rendered = item["features"][0]
    assert rendered["recordKey"] == biological["recordKey"]
    assert (
        rendered["biologicalFeatureId"]
        == biological["biologicalFeatureId"]
    )
    assert rendered["svgId"]
    assert "qualifiers" not in rendered
    assert "nucleotide_sequence" not in rendered
    assert "amino_acid_sequence" not in rendered


def test_web_circular_batch_has_one_catalog_item_per_logical_result(tmp_path) -> None:
    records = []
    for index in range(2):
        record = SeqRecord(
            Seq("ATGAAATAA"),
            id=f"batch-catalog-{index + 1}",
            annotations={"molecule_type": "DNA"},
            features=[
                SeqFeature(
                    FeatureLocation(0, 9, strand=1),
                    type="CDS",
                    qualifiers={"locus_tag": [f"BATCH_{index + 1:03d}"]},
                )
            ],
        )
        records.append(
            RecordInput(
                source=InMemoryRecordSource(record),
                record_key=f"batch-record-key-{index + 1}",
            )
        )
    document = drawing_view(_embedded_document(build_session_document(
        CircularBatchRequest(
            records=tuple(records),
            outputs=tuple(
                RenderOutputRequest(
                    output_prefix=f"batch-catalog-{index + 1}",
                    formats=("interactive_svg",),
                )
                for index in range(2)
            ),
        )
    )))

    response = render_embedded_canonical_web_request(
        document["renderRequest"],
        resources=document["resources"],
        workspace=tmp_path / "batch-catalog-workspace",
    )

    assert [result["name"] for result in response["results"]] == [
        "batch-catalog-1.svg",
        "batch-catalog-2.svg",
    ]
    items = response["featureCatalog"]["items"]
    assert [
        (item["resultIndex"], item["resultName"], item["recordKeys"])
        for item in items
    ] == [
        (0, "batch-catalog-1.svg", ["batch-record-key-1"]),
        (1, "batch-catalog-2.svg", ["batch-record-key-2"]),
    ]


@pytest.mark.parametrize("mode", ["single", "batch", "linear"])
def test_web_warning_metadata_reuses_one_resolution_and_one_load_per_source(
    mode, monkeypatch, tmp_path
):
    from gbdraw.annotations import (
        AnnotationOptions,
        AnnotationSet,
        FeatureSpan,
        RegionAnnotation,
    )
    from gbdraw.api import CircularDiagramOptions
    from gbdraw.io.record_select import parse_record_selector
    import gbdraw.annotations.resolve as resolver
    import gbdraw.api.request_render as request_renderer

    records = [
        SeqRecord(
            Seq("ACGT" * 100),
            id="same",
            annotations={"molecule_type": "DNA", "topology": "circular"},
        )
        for _ in range(1 if mode == "single" else 2)
    ]
    inputs = tuple(
        RecordInput(source=InMemoryRecordSource(record)) for record in records
    )
    rows = (
        RegionAnnotation(
            "missing",
            FeatureSpan(
                parse_record_selector("#1" if mode == "single" else "#2"),
                ("gene=PRIVATE-MISSING", "gene=PRIVATE-MISSING"),
            ),
        ),
    )
    options = (LinearDiagramOptions if mode == "linear" else CircularDiagramOptions)(
        annotations=AnnotationOptions(sets=(AnnotationSet("s", rows),))
    )
    output = RenderOutputRequest(output_prefix="web-warning", formats=("svg",))
    if mode == "batch":
        from dataclasses import replace

        request = CircularBatchRequest(
            records=inputs,
            options=options,
            outputs=tuple(
                replace(output, output_prefix=f"web-warning-{i}") for i in range(2)
            ),
        )
    else:
        request = (
            LinearDiagramRequest if mode == "linear" else CircularDiagramRequest
        )(records=inputs, options=options, output=output)
    document = drawing_view(_embedded_document(build_session_document(request)))
    loads = 0
    resolutions = 0
    original_load = request_renderer.load_gbks
    original_resolve = resolver.resolve_annotation_set

    def load(*args, **kwargs):
        nonlocal loads
        loads += 1
        return original_load(*args, **kwargs)

    def resolve(*args, **kwargs):
        nonlocal resolutions
        resolutions += 1
        return original_resolve(*args, **kwargs)

    monkeypatch.setattr(request_renderer, "load_gbks", load)
    monkeypatch.setattr(resolver, "resolve_annotation_set", resolve)
    result = render_embedded_canonical_web_request(
        document["renderRequest"],
        resources=document["resources"],
        workspace=tmp_path / "render",
    )
    assert loads == len(records) and resolutions == 1
    warnings = result["metadata"]["annotationWarnings"]
    assert len(warnings) == 1
    warning = warnings[0]
    assert set(warning) == {
        "code",
        "setId",
        "annotationId",
        "recordId",
        "recordIndex",
        "missingCount",
        "message",
        "resultIndex",
        "resultName",
    }
    assert warning["recordIndex"] == (0 if mode == "single" else 1)
    assert warning["resultIndex"] == (1 if mode == "batch" else 0)
    assert warning["resultName"] == result["results"][warning["resultIndex"]]["name"]
    assert warning["missingCount"] == 1
    assert warning["code"] == "feature_selector_unmatched"
    assert "PRIVATE-MISSING" not in repr(warnings)
    assert all(
        "data-gbdraw-annotation-id" not in web_result_svg(item) for item in result["results"]
    )


def test_a_linear_annotation_warning_counts_the_drawn_units_the_result_catalog_names(tmp_path) -> None:
    """OV-4225, OV-4172: a Linear warning's ``recordIndex`` is the place of its unit among the drawn units, the list
    the Result's catalog names in ``recordKeys``: the Web reads it there (``catalogUnitSides``) to name the record as
    its card does. A record drawn in two windows before the warned record moves it to unit 3 of 2 request records."""

    from gbdraw.annotations import AnnotationOptions, AnnotationSet, FeatureSpan, RegionAnnotation
    from gbdraw.io.record_select import parse_record_selector
    from gbdraw.io.regions import RecordWindow

    first, warned = (
        SeqRecord(Seq("ACGT" * 300), id=record_id, annotations={"molecule_type": "DNA", "topology": "linear"})
        for record_id in ("WINDOWED", "WARNED")
    )
    request = LinearDiagramRequest(
        records=(
            RecordInput(
                InMemoryRecordSource(first),
                windows=(RecordWindow(1, 400), RecordWindow(600, 1000)),
                record_key="windowed",
            ),
            RecordInput(InMemoryRecordSource(warned), record_key="warned"),
        ),
        options=LinearDiagramOptions(annotations=AnnotationOptions(sets=(AnnotationSet("s", (
            RegionAnnotation("missing", FeatureSpan(parse_record_selector("WARNED"), ("gene=MISSING",))),
        )),))),
        output=RenderOutputRequest(output_prefix="unit-warning", formats=("interactive_svg",)),
    )
    document = drawing_view(_embedded_document(build_session_document(request)))
    result = render_embedded_canonical_web_request(
        document["renderRequest"], resources=document["resources"], workspace=tmp_path / "render",
    )
    [warning] = result["metadata"]["annotationWarnings"]
    [item] = result["featureCatalog"]["items"]
    assert item["recordKeys"] == ["windowed~w1", "windowed~w2", "warned"]
    assert item["windowOf"] == {"windowed~w1": "windowed", "windowed~w2": "windowed"}
    assert (warning["recordIndex"], warning["recordId"]) == (2, "WARNED")
    assert item["recordKeys"][warning["recordIndex"]] == "warned"


@pytest.mark.parametrize("grouping", ["batch", "grid"])
def test_a_circular_annotation_warning_counts_the_records_of_the_request_across_results(grouping, tmp_path) -> None:
    """OV-4371: a Circular warning's ``recordIndex`` is the place of its record among the records the request draws,
    whatever the grouping; the Results' catalog items list those records in turn (separate diagrams: one each, in
    Result order). The Web reads the record there (``requestRecordKeyOf`` in app/circular-record-panel.js)."""

    from dataclasses import replace

    from gbdraw.annotations import AnnotationOptions, AnnotationSet, FeatureSpan, RegionAnnotation
    from gbdraw.api import CircularDiagramOptions, CircularMultiRecordOptions
    from gbdraw.io.record_select import parse_record_selector

    inputs = tuple(
        RecordInput(
            InMemoryRecordSource(
                SeqRecord(Seq("ACGT" * 100), id=record_id, annotations={"molecule_type": "DNA", "topology": "circular"})
            ),
            record_key=f"key-{record_id}",
        )
        for record_id in ("A", "B", "C")
    )
    options = CircularDiagramOptions(annotations=AnnotationOptions(sets=(AnnotationSet("s", tuple(
        RegionAnnotation(f"missing-{record_id}", FeatureSpan(parse_record_selector(record_id), ("gene=MISSING",)))
        for record_id in ("B", "C")
    )),)))
    output = RenderOutputRequest(output_prefix="circular-warning", formats=("interactive_svg",))
    request = (
        CircularBatchRequest(
            records=inputs, options=options,
            outputs=tuple(replace(output, output_prefix=f"circular-warning-{i}") for i in range(3)),
        )
        if grouping == "batch"
        else CircularDiagramRequest(
            records=inputs, options=options, output=output, layout=CircularMultiRecordOptions(), grouping="grid"
        )
    )
    document = drawing_view(_embedded_document(build_session_document(request)))
    result = render_embedded_canonical_web_request(
        document["renderRequest"], resources=document["resources"], workspace=tmp_path / "render",
    )
    items = result["featureCatalog"]["items"]
    assert [item["resultIndex"] for item in items] == list(range(len(result["results"])))
    request_keys = [key for item in items for key in item["recordKeys"]]
    assert request_keys == ["key-A", "key-B", "key-C"]
    warnings = sorted(
        (warning["recordId"], warning["resultIndex"], warning["recordIndex"])
        for warning in result["metadata"]["annotationWarnings"]
    )
    assert warnings == (
        [("B", 1, 1), ("C", 2, 2)] if grouping == "batch" else [("B", 0, 1), ("C", 0, 2)]
    )
    for record_id, result_index, record_index in warnings:
        assert request_keys[record_index] == f"key-{record_id}"
        assert request_keys[record_index] in items[result_index]["recordKeys"]


_RECORDED_PROTEIN_REPLY_DIGESTS = {
    # Recorded at the base (a86dd2d74), where the Web build still built the
    # derived LOSAT entries: the reply does not change when it stops. Updated
    # when the composition metadata recorded the Linear scale bounds: the
    # reply differs from the earlier one only by that key.
    # Updated again when the Legend took the drawn text width (Owner V-D03,
    # 2026-10-24): only the Legend group, its composition bounds and the canvas
    # width moved.
    # Updated again when every path number took 3 decimals and track paths
    # were simplified (perf-audit D-13 D2, OV-1230): only path data moved.
    # Updated again when the duplicate match attribute stopped being written
    # (perf-audit D-41): only that attribute and the segment byte counts and
    # revision hashes derived from the segment text moved.
    # Updated again when the reply took the `linearWrap` key (Linear wrap
    # length): an empty list for a figure with nothing cut, no other change.
    # Updated again when the reply took the `inputSummaries` key (the input
    # summary of each Result): no other key moved.
    # Updated again when a protein pair's summary line counted the protein
    # matches drawn, with no threshold: only `inputSummaries` moved.
    # Updated again when the rows a Result drew moved from the `linearWrap`
    # list into each input summary (`linearWrap: null` here): with that key
    # removed and the empty list put back, the reply has the earlier digest.
    # Updated again when each input summary took the drawn record lengths
    # (`recordLengths`): with that key removed, the reply has the earlier
    # digest.
    # Updated again when each input summary named its drawn records with their
    # source length and requested region (`records`, review 3 F2): with each
    # entry mapped back to its drawn length as `recordLengths`, the reply has
    # the earlier digest.
    # Updated again when the records dropped `drawnLength`, which Python now
    # derives from the source length and region (D-71): with `drawnLength` put
    # back on each record (no region here), the reply has the earlier digest.
    # Updated again when each record's track-slot geometry took its
    # `recordKey` and `axis` (Select region): with those two keys removed, the
    # reply has the earlier digest.
    # Updated again when each axis source took `isCircular` (Select region, a
    # drag may cross the origin only of a circular record): with that key
    # removed, the reply has the earlier digest.
    # Updated again when a one-gradient Legend block left a gap between its title and bar (OV-2982): only that block, the Legend bounds and the canvas height moved.
    # Updated again when each Result dropped `content`, its joined SVG text (OV-3027): with `content` put back as
    # the prolog and the joined pieces, the reply has the earlier digest.
    # Updated again when every Linear slot group took its slot id and slot tags (OV-3012, OV-3083): only those
    # group ids and tags moved, in the SVG and in the document pieces' start tags.
    # Updated again when the stored catalog left its sequences (D5, catalog schema 6): with schema 5, each CDS row's
    # amino_acid_sequence, sequenceSourceIndex and translationFromAminoAcidSequence in place of its /translation
    # qualifier, and the item's sequenceSources put back, the reply has the earlier digest.
    # Updated again when a block at a record's first base started at that base (OV-3527): each record's CDS at
    # 1..120 is drawn one base wider to the left; nothing else in the reply moves.
    # Updated again when each input summary took the inputs one circle does not draw (`oneCircleOmitted`, OV-4086):
    # with that key removed, the reply has the earlier digest.
    # Updated again when the reply took the rule rows revision (`ruleRowsRevision`, null here: this render has no
    # prepared input cache): with that key removed, the reply has the earlier digest.
    # Updated again when the composition metadata recorded the Legend's planner box (`legendLocalBounds`, OV-4291)
    # and the Legend's `localBounds` came from that box: only the metadata moved, by that key and one ulp of the
    # Legend's `localBounds` size; the rest of the reply is unchanged.
    "similarity_groups": "e2507400ec39ae9242c1a51f282bbb2d2010f1820de8e4035f1a0d4cd09f4030",
    "collinear": "cdedeb410bd3157f2a7eb64f1a5f6b33fce0fdc5d8e436c8ba9ecd16720ce840",
}


def _reply_digest(reply: object) -> str:
    import hashlib
    import json

    body = {key: value for key, value in dict(reply).items() if key != "_diagnostics"}
    return hashlib.sha256(json.dumps(body, sort_keys=True, default=str).encode()).hexdigest()


@pytest.mark.parametrize("mode", sorted(_RECORDED_PROTEIN_REPLY_DIGESTS))
def test_web_request_does_not_build_derived_losat_entries(
    monkeypatch: pytest.MonkeyPatch, tmp_path, mode: str
) -> None:
    from contextlib import nullcontext

    import gbdraw.analysis.protein_colinearity as protein_colinearity_module
    import gbdraw.api.request_render as api_request_render
    from tests.test_render_stage_protein_analysis import _fake_losatp, _request

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", _fake_losatp)
    request, _identities = _request(mode, tmp_path)
    document = drawing_view(_embedded_document(build_session_document(request)))

    def render(workspace: str) -> object:
        return render_embedded_canonical_web_request(
            document["renderRequest"],
            resources=document["resources"],
            workspace=tmp_path / workspace,
        )

    def fail(*_args, **_kwargs):
        raise AssertionError("a Web Generate must not build derived payloads")

    with monkeypatch.context() as patch:
        patch.setattr(api_request_render, "derived_losatp_identity", fail)
        patch.setattr(api_request_render, "derived_pair_payload", fail)
        reply = render("web")
    assert _reply_digest(reply) == _RECORDED_PROTEIN_REPLY_DIGESTS[mode]

    # The same request with the entries built gives the same reply.
    with monkeypatch.context() as patch:
        patch.setattr(web_request_render, "_without_derived_losat_entries", nullcontext)
        assert _reply_digest(render("built")) == _reply_digest(reply)


def test_web_wrapper_resets_the_derived_entry_switch_after_a_failure(
    monkeypatch: pytest.MonkeyPatch, tmp_path
) -> None:
    import gbdraw.analysis.protein_colinearity as protein_colinearity_module
    import gbdraw.api.request_render as api_request_render
    from gbdraw.api.request_render import build_request_diagram
    from tests.test_render_stage_protein_analysis import _fake_losatp, _request

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", _fake_losatp)
    request, _identities = _request("collinear", tmp_path)
    expected = build_request_diagram(request).losat_derived_cache_entries
    assert len(expected) == 1

    seen: list[bool] = []

    def fail_inside(*_args, **_kwargs):
        seen.append(api_request_render._DERIVED_LOSAT_ENTRIES_WANTED.get())
        raise ValidationError("render failed")

    monkeypatch.setattr(web_request_render, "_render_canonical_web_request", fail_inside)
    with pytest.raises(ValidationError, match="render failed"):
        web_request_render.render_canonical_web_request(
            {}, resource_paths={}, output_directory=tmp_path / "out"
        )

    assert seen == [False]
    assert api_request_render._DERIVED_LOSAT_ENTRIES_WANTED.get() is True
    assert build_request_diagram(request).losat_derived_cache_entries == expected
