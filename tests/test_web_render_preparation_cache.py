from __future__ import annotations

import base64
import copy
import hashlib
import json
from collections import OrderedDict
from dataclasses import replace
from pathlib import Path
from typing import Callable, cast

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import numpy as np
import pandas as pd
import pytest

from tests.utils.session_drawing_view import drawing_view
from tests.utils.web_render_result import web_result_svg

from gbdraw.analysis.protein_colinearity import OrthogroupMember, OrthogroupResult
from gbdraw.analysis.depth import DEPTH_COLUMNS, DepthCoverage, DepthFileFormat, _read_depth_tsv_cached, clear_depth_tsv_cache
import gbdraw.analysis.depth as depth_module
from gbdraw.api import (
    CircularBatchRequest,
    CircularDiagramOptions,
    CircularDiagramRequest,
    CircularOutputOptions,
    DepthTrackInput,
    GenBankInputSource,
    GffFastaInputSource,
    LinearDiagramOptions,
    LinearDiagramRequest,
    RecordCardinality,
    RecordInput,
    RecordPresentation,
    RenderOutputRequest,
)
from gbdraw.api.options import CircularMultiRecordOptions
from gbdraw.api.prepared import (
    PreparedBiologicalInputCache,
    PreparedInputRetention,
    PreparedResourceIdentity,
    get_or_build_decoded_resource,
    get_or_build_parsed_source,
    register_prepared_value_identity,
)
from gbdraw.render_stages import render_stage
from gbdraw.annotations import (
    AnnotationOptions,
    AnnotationSet,
    CoordinateSpan,
    RegionAnnotation,
)
from gbdraw.exceptions import LabelsDoNotFitError, ValidationError
from gbdraw.labels.fit import SEPARATE_FEATURES_PATH
import gbdraw.api.prepared as prepared_module
from gbdraw.io import record_sequences
import gbdraw.api.request_render as request_render_module
import gbdraw.web_support.request_render as web_request_render_module
from gbdraw.api.request_render import normalize_request_records, plan_request, resolve_request_records
from gbdraw.features.overrides import FeatureOverride
from gbdraw.io.regions import parse_region_spec
from gbdraw.io.record_select import parse_record_selector
from gbdraw.session import build_session_document
from tests.utils.session_files import embedded_session, read_session_payload
from gbdraw.web_support.request_render import (
    _render_staged_canonical_web_request_with_prepared_inputs as
    render_staged_canonical_web_request,
)



def _embedded(document) -> dict[str, object]:
    return embedded_session(document.to_dict(), document.resources.sources)

def _record(record_id: str, *, product: str = "cache target") -> SeqRecord:
    record = SeqRecord(
        Seq("ATG" * 240),
        id=record_id,
        name=record_id,
        description=f"{record_id} preparation cache fixture",
    )
    record.annotations["molecule_type"] = "DNA"
    record.features = [
        SeqFeature(
            FeatureLocation(30, 180, strand=1),
            type="CDS",
            qualifiers={
                "locus_tag": [f"{record_id}_0001"],
                "product": [product],
                "translation": ["M" * 49],
            },
        ),
        SeqFeature(
            FeatureLocation(240, 330, strand=-1),
            type="rRNA",
            qualifiers={"locus_tag": [f"{record_id}_r01"]},
        ),
    ]
    return record


def _write_genbank(path: Path, records: tuple[SeqRecord, ...]) -> None:
    SeqIO.write(records, path, "genbank")


def _document(
    source: Path,
    *,
    title: str | None = None,
    selected_features: tuple[str, ...] | None = None,
    region: str | None = None,
    reverse: bool = False,
    annotations: AnnotationOptions | None = None,
    feature_visibility_table: pd.DataFrame | None = None,
) -> dict[str, object]:
    request = CircularDiagramRequest(
        records=(
            RecordInput(
                source=GenBankInputSource(source),
                region=parse_region_spec(region) if region else None,
                presentation=RecordPresentation(reverse_complement=reverse),
                record_key="record-1",
            ),
        ),
        options=CircularDiagramOptions(
            plot_title=title,
            selected_features_set=selected_features,
            output=CircularOutputOptions(plot_title_position="top"),
            annotations=annotations,
            feature_visibility_table=feature_visibility_table,
        ),
        output=RenderOutputRequest(
            output_prefix="prepared-cache",
            formats=("svg",),
        ),
    )
    return drawing_view(_embedded(build_session_document(request)))


def _render(
    tmp_path: Path,
    cache: PreparedBiologicalInputCache | None,
    document: dict[str, object],
    *,
    request_id: int,
    token_generation: int = 1,
    token_numbers: dict[str, int] | None = None,
    held_revision: str | None = None,
    held_segments: frozenset[str] = frozenset(),
    retention: dict[str, object] | None = None,
) -> tuple[dict[str, object], dict[str, object]]:
    resources = document["resources"]
    assert isinstance(resources, dict)
    workspace = tmp_path / f"gbdraw-web-render-{request_id}"
    resource_directory = workspace / "resources"
    resource_directory.mkdir(parents=True)
    (workspace / ".gbdraw-worker-render-workspace").touch()
    cache_directory = tmp_path / "gbdraw-web-render-resource-cache"
    cache_directory.mkdir(exist_ok=True)
    resource_paths: dict[str, Path] = {}
    identities: dict[str, dict[str, object]] = {}
    for index, (resource_id, entry) in enumerate(resources.items(), start=1):
        assert isinstance(entry, dict)
        content = base64.b64decode(str(entry["data"]), validate=True)
        token_number = (token_numbers or {}).get(
            resource_id,
            token_generation * 100 + index,
        )
        # A distinct stand-in for the sha256 hex token the Worker sends.
        cache_token = f"{token_number:064x}"
        cache_path = cache_directory / f"{cache_token}.bin"
        if cache_path.exists():
            assert cache_path.read_bytes() == content
        else:
            cache_path.write_bytes(content)
        request_path = resource_directory / f"{index:04d}.bin"
        request_path.symlink_to(cache_path)
        resource_paths[resource_id] = request_path
        identities[resource_id] = {
            "cacheToken": cache_token,
            "size": len(content),
        }
    diagnostics: dict[str, object] = {"timingsMs": {}, "metrics": {}}
    result = render_staged_canonical_web_request(
        document["renderRequest"],
        resource_paths=resource_paths,
        workspace=workspace,
        _diagnostics=diagnostics,
        _prepared_input_cache=cache,
        _resource_identities=identities if cache is not None else None,
        _held_feature_catalog_revision=held_revision,
        _held_segments=held_segments,
        _prepared_input_retention=retention,
    )
    return dict(result), diagnostics


def _metrics(diagnostics: dict[str, object]) -> dict[str, int]:
    metrics = diagnostics["metrics"]
    assert isinstance(metrics, dict)
    return {str(key): int(value) for key, value in metrics.items()}


def test_decoded_resource_cache_reuses_only_the_same_worker_identity(
    tmp_path: Path,
) -> None:
    path = tmp_path / "typed.json"
    path.write_text('{"schema":1}', encoding="utf-8")
    cache = PreparedBiologicalInputCache()
    identity = PreparedResourceIdentity("typed", "render-resource-1", path.stat().st_size)
    value = {"decoded": True}
    with cache.transaction(resource_paths={path: identity}, diagnostics=None):
        assert get_or_build_decoded_resource(
            path,
            ("canonical-typed-json", "result"),
            lambda: value,
        ) is value

    warm_diagnostics: dict[str, object] = {"metrics": {}}
    with cache.transaction(resource_paths={path: identity}, diagnostics=warm_diagnostics):
        assert get_or_build_decoded_resource(
            path,
            ("canonical-typed-json", "result"),
            lambda: pytest.fail("the unchanged typed resource was decoded twice"),
        ) is value
    assert _metrics(warm_diagnostics)["decodedResourceCacheHitCount"] == 1

    changed = PreparedResourceIdentity("typed", "render-resource-2", path.stat().st_size)
    replacement = {"decoded": "replacement"}
    changed_diagnostics: dict[str, object] = {"metrics": {}}
    with cache.transaction(resource_paths={path: changed}, diagnostics=changed_diagnostics):
        assert get_or_build_decoded_resource(
            path,
            ("canonical-typed-json", "result"),
            lambda: replacement,
        ) is replacement
    changed_metrics = _metrics(changed_diagnostics)
    assert changed_metrics["decodedResourceCacheMissCount"] == 1
    assert changed_metrics["decodedResourceBuildCount"] == 1
    assert changed_metrics["preparedInputCacheEvictionCount"] == 1


def test_decoded_resource_cache_reuses_the_same_bytes_under_another_resource_id(
    tmp_path: Path,
) -> None:
    """A decoded value depends only on the resource bytes and the decoder: a sequence read after a Session Load
    decodes the saved request's comparison table (``comparison-protein-1``), and the Generate after it names the same
    bytes as the Web compile does (``comparison-canonical-protein-1``), so it decodes nothing again."""

    path = tmp_path / "typed.json"
    path.write_text('{"schema":1}', encoding="utf-8")
    cache = PreparedBiologicalInputCache()
    size = path.stat().st_size
    saved = PreparedResourceIdentity("comparison-protein-1", "render-resource-1", size)
    compiled = PreparedResourceIdentity("comparison-canonical-protein-1", "render-resource-1", size)
    value = {"decoded": True}
    with cache.transaction(resource_paths={path: saved}, diagnostics=None, read_only=True, publish_inputs=True):
        assert get_or_build_decoded_resource(path, ("canonical-typed-json", "result"), lambda: value) is value

    diagnostics: dict[str, object] = {"metrics": {}}
    retention = PreparedInputRetention(drawing="drawing-1", resource_tokens=frozenset(), held_tokens=frozenset())
    with cache.transaction(resource_paths={path: compiled}, diagnostics=diagnostics, retention=retention):
        assert get_or_build_decoded_resource(
            path,
            ("canonical-typed-json", "result"),
            lambda: pytest.fail("the same bytes under another resource id were decoded again"),
        ) is value
    assert _metrics(diagnostics)["decodedResourceCacheHitCount"] == 1


def test_warm_and_render_only_generates_reuse_biological_preparation(
    tmp_path: Path,
) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("cache-record"),))
    cache = PreparedBiologicalInputCache()
    cold_document = _document(source, title="Cold title")

    cold, cold_diagnostics = _render(
        tmp_path,
        cache,
        cold_document,
        request_id=1,
    )
    warm, warm_diagnostics = _render(
        tmp_path,
        cache,
        cold_document,
        request_id=2,
    )
    render_only, render_only_diagnostics = _render(
        tmp_path,
        cache,
        _document(source, title="Render-only title change"),
        request_id=3,
    )

    cold_metrics = _metrics(cold_diagnostics)
    assert cold_metrics["parsedSourceCacheMissCount"] == 1
    assert cold_metrics["parsedSourceParseCount"] == 1
    assert cold_metrics["resolvedRecordCacheMissCount"] == 1
    assert cold_metrics["resolvedRecordBuildCount"] == 1
    assert cold_metrics["renderStageBuild:interactive_context"] == 1
    assert cold_metrics["interactiveFeatureTraversalCount"] == 1
    assert cold_metrics["preparedInputCacheRetainedBytes"] > 0
    assert cold_metrics["preparedInputCacheMutationViolationCount"] == 0
    assert cold_metrics["preparedInputCacheFullCheckCount"] > 0

    for diagnostics in (warm_diagnostics, render_only_diagnostics):
        metrics = _metrics(diagnostics)
        assert metrics["parsedSourceCacheHitCount"] == 1
        assert metrics["parsedSourceParseCount"] == 0
        assert metrics["resolvedRecordCacheHitCount"] == 1
        assert metrics["resolvedRecordBuildCount"] == 0
        # Every counter of these stages, so a build would show as a second key.
        # The catalog item is a hit, so the normalization it reads is not asked for.
        for stage in ("interactive_context", "catalog_item"):
            assert {
                name: count for name, count in metrics.items() if name.endswith(f":{stage}")
            } == {f"renderStageHit:{stage}": 1}
        assert metrics["interactiveFeatureTraversalCount"] == 0
        assert metrics["preparedInputCacheRetainedBytes"] > 0
        assert metrics["preparedInputCacheMutationViolationCount"] == 0
        # O-2: neither request builds a stage that takes a record, so the
        # violation count above comes from the structure check only.
        assert metrics["preparedInputCacheFullCheckCount"] == 0

    assert warm["results"] == cold["results"]
    assert warm["metadata"] == cold["metadata"]
    assert warm["featureCatalog"] == cold["featureCatalog"]
    assert render_only["results"] != cold["results"]
    # Every top-level Circular group is a content (the plot title too), so the
    # catalog item is reused and no Generate after the first reads the SVG.
    assert _metrics(cold_diagnostics)["featureCatalogSvgParseCount"] == 1
    for diagnostics in (warm_diagnostics, render_only_diagnostics):
        metrics = _metrics(diagnostics)
        assert metrics.get("featureCatalogSvgParseCount", 0) == 0
        assert metrics.get("featureCatalogFullDomTraversalCount", 0) == 0
    assert not [name for name in _metrics(warm_diagnostics) if name.startswith("renderStageBuild:")]
    # A title change builds its own content and the composition plan, nothing else.
    assert {
        name for name in _metrics(render_only_diagnostics) if name.startswith("renderStageBuild:")
    } == {"renderStageBuild:circular_plot_title_content", "renderStageBuild:composition_plan"}
    assert render_only["featureCatalog"] == cold["featureCatalog"]


@pytest.mark.parametrize("kind", ["genbank", "gff3"])
def test_a_record_left_out_names_its_rows_from_the_cached_parse(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, kind: str
) -> None:
    """The record a selection leaves out (a record the Web draws OFF) reports its rows suppressed in every
    Generate, from the parse the record load cached: a warm Generate parses nothing, builds no stage and
    flattens no left-out GFF3 record."""
    import gbdraw.legend.row_facts as row_facts

    flattened: list[str] = []
    original = row_facts.filter_features_by_type
    monkeypatch.setattr(
        row_facts, "filter_features_by_type", lambda record, types: (flattened.append(record.id), original(record, types))[1]
    )
    if kind == "genbank":
        left_out = _record("off-record")
        left_out.features.append(SeqFeature(FeatureLocation(400, 470, strand=1), type="tRNA", qualifiers={}))
        _write_genbank(tmp_path / "two-records.gbk", (_record("on-record"), left_out))
        source: GenBankInputSource | GffFastaInputSource = GenBankInputSource(tmp_path / "two-records.gbk")
    else:
        sequence = "ATG" * 240
        (tmp_path / "two.fasta").write_text(f">on\n{sequence}\n>off\n{sequence}\n", encoding="utf-8")
        (tmp_path / "two.gff3").write_text(
            "##gff-version 3\non\t.\tCDS\t31\t180\t.\t+\t0\tID=c1\n"
            "off\t.\tCDS\t31\t180\t.\t+\t0\tID=c2\noff\t.\ttRNA\t401\t470\t.\t+\t.\tID=t1\n",
            encoding="utf-8",
        )
        source = GffFastaInputSource(tmp_path / "two.gff3", tmp_path / "two.fasta")
    request = CircularDiagramRequest(
        records=(RecordInput(source=source, selector=parse_record_selector("#1"), record_key="record-1"),),
        output=RenderOutputRequest(output_prefix="left-out", formats=("svg",)),
    )
    document = drawing_view(_embedded(build_session_document(request)))
    cache = PreparedBiologicalInputCache()
    cold, _cold_diagnostics = _render(tmp_path, cache, document, request_id=1)
    cold_flattened = len(flattened)
    warm, warm_diagnostics = _render(tmp_path, cache, document, request_id=2)

    for result in (cold, warm):
        [rows] = result["metadata"]["legendRows"]
        assert "tRNA" in rows["suppressed"] and "tRNA" not in rows["drawn"]
        assert "CDS" in rows["drawn"]
    assert warm["results"] == cold["results"]
    assert cold_flattened == (1 if kind == "gff3" else 0)
    assert len(flattened) == cold_flattened
    metrics = _metrics(warm_diagnostics)
    assert metrics["parsedSourceParseCount"] == 0
    assert metrics["resolvedRecordCacheHitCount"] == 1
    assert metrics["renderStageHit:legend_table"] >= 1
    assert not [name for name in metrics if name.startswith("renderStageBuild:")]
    assert metrics["preparedInputCacheMutationViolationCount"] == 0


# OV-4679: record BROKEN has a byte that is not UTF-8 in a feature qualifier; record CHOSEN reads.
_SEQUENCE_LINES = b"ORIGIN\n        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt\n//\n"
_ONE_RECORD_UNREADABLE = (
    b"LOCUS       BROKEN                 60 bp    DNA     linear   UNK 01-JAN-2020\n"
    b"FEATURES             Location/Qualifiers\n"
    b"     tRNA            1..10\n"
    b'                     /note="caf\xe9"\n' + _SEQUENCE_LINES
    + b"LOCUS       CHOSEN                 60 bp    DNA     linear   UNK 01-JAN-2020\n"
    b"FEATURES             Location/Qualifiers\n"
    b"     CDS             5..40\n"
    b'                     /locus_tag="B1"\n' + _SEQUENCE_LINES
)


def test_a_record_left_out_whose_features_cannot_be_read_names_no_row_and_warns(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """The Web draws the record a selection keeps; the record it leaves out, whose features cannot be read,
    names no Legend row (it cannot be drawn either) and a warning says so (OV-4679)."""

    source = tmp_path / "two.gb"
    source.write_bytes(_ONE_RECORD_UNREADABLE)
    request = CircularDiagramRequest(
        records=(RecordInput(
            source=GenBankInputSource(source), selector=parse_record_selector("#2"), record_key="record-1",
        ),),
        output=RenderOutputRequest(output_prefix="left-out-unreadable", formats=("svg",)),
    )
    document = drawing_view(_embedded(build_session_document(request)))

    with caplog.at_level("WARNING", logger="gbdraw.api.request_render"):
        result, _diagnostics = _render(tmp_path, PreparedBiologicalInputCache(), document, request_id=1)

    [rows] = result["metadata"]["legendRows"]
    assert "CDS" in rows["drawn"]
    assert "tRNA" not in rows["suppressed"]
    assert [
        message.split(":")[0]
        for record in caplog.records
        if record.name == "gbdraw.api.request_render" and "cannot be read" in (message := record.getMessage())
    ] == [
        "Record BROKEN (#1 of its file) is not drawn and its features cannot be read, so its Legend rows are not listed"
    ]


def test_a_record_selected_later_from_the_cached_parse_is_built_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A Generate that selects another record of the same file reuses the cached parse, and each record's features
    are built once across both Generates (the left-out record's rows built the second record's in the first)."""

    _write_genbank(tmp_path / "two-records.gbk", (_record("first-record"), _record("second-record")))
    source = GenBankInputSource(tmp_path / "two-records.gbk")
    documents = [
        drawing_view(_embedded(build_session_document(CircularDiagramRequest(
            records=(RecordInput(source=source, selector=parse_record_selector(selector), record_key="record-1"),),
            output=RenderOutputRequest(output_prefix="selected-later", formats=("svg",)),
        ))))
        for selector in ("#1", "#2")
    ]
    built: list[str] = []
    original = record_sequences._read_features

    def counted(source, fmt, record, *args, **kwargs):
        built.append(str(record.id))
        return original(source, fmt, record, *args, **kwargs)

    monkeypatch.setattr(record_sequences, "_read_features", counted)
    cache = PreparedBiologicalInputCache()
    first, _first_diagnostics = _render(tmp_path, cache, documents[0], request_id=1)
    built_by_first = sorted(built)
    later, later_diagnostics = _render(tmp_path, cache, documents[1], request_id=2)

    assert built_by_first == ["first-record", "second-record"]
    assert sorted(built) == built_by_first
    metrics = _metrics(later_diagnostics)
    assert metrics["parsedSourceParseCount"] == 0
    assert metrics["parsedSourceCacheHitCount"] == 1
    assert metrics["preparedInputCacheMutationViolationCount"] == 0
    assert later["results"] != first["results"]


def _linear_document(source: Path, *, title: str) -> dict[str, object]:
    request = LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(source), record_key="record-1"),),
        options=LinearDiagramOptions(plot_title=title),
        output=RenderOutputRequest(output_prefix="prepared-linear", formats=("svg",)),
    )
    return drawing_view(_embedded(build_session_document(request)))


def test_a_linear_title_change_reuses_the_catalog_item(tmp_path: Path) -> None:
    """The catalog item reads the feature, comparison and annotation contents only."""

    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("linear-record"),))
    cache = PreparedBiologicalInputCache()
    document = _linear_document(source, title="Cold title")
    cold, cold_diagnostics = _render(tmp_path, cache, document, request_id=1)
    warm, warm_diagnostics = _render(tmp_path, cache, document, request_id=2)
    retitled, retitled_diagnostics = _render(
        tmp_path, cache, _linear_document(source, title="Render-only title change"), request_id=3
    )

    cold_metrics = _metrics(cold_diagnostics)
    assert cold_metrics["renderStageBuild:catalog_item"] == 1
    assert cold_metrics["featureCatalogSvgParseCount"] == 1
    assert cold_metrics["featureCatalogFeatureCandidateCount"] > 0
    for diagnostics in (warm_diagnostics, retitled_diagnostics):
        metrics = _metrics(diagnostics)
        assert metrics["renderStageHit:catalog_item"] == 1
        assert metrics.get("featureCatalogSvgParseCount", 0) == 0
        assert metrics.get("featureCatalogFullDomTraversalCount", 0) == 0
    assert not [name for name in _metrics(warm_diagnostics) if name.startswith("renderStageBuild:")]
    # A title change builds its own content and the composition plan, nothing else.
    assert {
        name for name in _metrics(retitled_diagnostics) if name.startswith("renderStageBuild:")
    } == {"renderStageBuild:plot_title_content", "renderStageBuild:composition_plan"}

    assert warm["results"] == cold["results"]
    assert warm["metadata"] == cold["metadata"]
    assert warm["featureCatalog"] == cold["featureCatalog"]
    assert retitled["results"] != cold["results"]
    assert retitled["featureCatalog"] == cold["featureCatalog"]


def _multi_record_document(source: Path, *, title: str) -> dict[str, object]:
    request = CircularDiagramRequest(
        records=(
            RecordInput(
                source=GenBankInputSource(source), record_key="records-1", cardinality=RecordCardinality.ALL
            ),
        ),
        options=CircularDiagramOptions(
            plot_title=title,
            output=CircularOutputOptions(plot_title_position="top"),
        ),
        output=RenderOutputRequest(output_prefix="prepared-multi-record", formats=("svg",)),
    )
    return drawing_view(_embedded(build_session_document(request)))


def test_a_multi_record_circular_title_change_reuses_the_merged_records(tmp_path: Path) -> None:
    """The merged records and the catalog item read no title: a title change builds neither."""

    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("multi-a"), _record("multi-b")))
    cache = PreparedBiologicalInputCache()
    cold, cold_diagnostics = _render(tmp_path, cache, _multi_record_document(source, title="Cold title"), request_id=1)
    retitled, retitled_diagnostics = _render(
        tmp_path, cache, _multi_record_document(source, title="Render-only title change"), request_id=2
    )

    cold_metrics = _metrics(cold_diagnostics)
    assert cold_metrics["renderStageBuild:record_merge"] == 2
    assert cold_metrics["renderStageBuild:catalog_item"] == 1
    retitled_metrics = _metrics(retitled_diagnostics)
    assert retitled_metrics["renderStageHit:record_merge"] == 2
    assert retitled_metrics["renderStageHit:catalog_item"] == 1
    assert retitled_metrics.get("featureCatalogSvgParseCount", 0) == 0
    assert {name for name in retitled_metrics if name.startswith("renderStageBuild:")} == {
        "renderStageBuild:circular_plot_title_content",
        "renderStageBuild:composition_plan",
    }
    assert retitled["results"] != cold["results"]
    assert retitled["featureCatalog"] == cold["featureCatalog"]


def test_a_render_without_a_cache_always_returns_the_catalog_without_a_revision(tmp_path: Path) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("uncached-catalog"),))
    document = _document(source, title="Uncached")
    uncached, _ = _render(tmp_path, None, document, request_id=1, held_revision="e:1")
    cached, _ = _render(tmp_path, PreparedBiologicalInputCache(), document, request_id=2)

    assert uncached["featureCatalogRevision"] is None
    assert uncached["featureCatalog"] == cached["featureCatalog"]
    assert isinstance(cached["featureCatalogRevision"], str)
    assert "featureCatalog" not in uncached["metadata"]


def test_public_render_request_remains_uncached_by_default(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("public-record"),))
    request = CircularDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(source)),),
        output=RenderOutputRequest(
            output_prefix="public-uncached",
            output_directory=tmp_path,
            formats=("svg",),
            overwrite=True,
        ),
    )
    original_loader = request_render_module.load_gbks
    load_count = 0

    def counting_loader(paths: list[str]) -> list[SeqRecord]:
        nonlocal load_count
        load_count += 1
        return original_loader(paths)

    monkeypatch.setattr(request_render_module, "load_gbks", counting_loader)

    first = request_render_module.render_request(request)
    second = request_render_module.render_request(request)

    assert load_count == 2
    assert second is not first


def test_gallery_genbank_preparation_owner_remains_read_only(tmp_path: Path) -> None:
    session_path = (
        Path(__file__).parents[1]
        / "gbdraw"
        / "web"
        / "gallery"
        / "sessions"
        / "HmmtDNA_basic_circular.gbdraw"
    )
    document = drawing_view(read_session_payload(session_path))
    cache = PreparedBiologicalInputCache()

    first, first_diagnostics = _render(
        tmp_path,
        cache,
        document,
        request_id=1,
    )
    second, second_diagnostics = _render(
        tmp_path,
        cache,
        document,
        request_id=2,
    )

    assert second["results"] == first["results"]
    assert _metrics(first_diagnostics)["preparedInputCacheMutationViolationCount"] == 0
    assert _metrics(second_diagnostics)["parsedSourceCacheHitCount"] == 1


def test_annotation_change_invalidates_interactive_context_only(
    tmp_path: Path,
) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("cache-record"),))
    first_annotations = AnnotationOptions(
        sets=(
            AnnotationSet(
                "regions",
                (
                    RegionAnnotation(
                        "focus",
                        CoordinateSpan(None, 20, 80),
                        label="First",
                    ),
                ),
            ),
        )
    )
    changed_annotations = AnnotationOptions(
        sets=(
            AnnotationSet(
                "regions",
                (
                    RegionAnnotation(
                        "focus",
                        CoordinateSpan(None, 40, 100),
                        label="Changed",
                    ),
                ),
            ),
        )
    )
    cache = PreparedBiologicalInputCache()
    document = _document(source, annotations=first_annotations)
    first, _first_diagnostics = _render(tmp_path, cache, document, request_id=1)
    _warm, warm_diagnostics = _render(
        tmp_path,
        cache,
        document,
        request_id=2,
    )
    changed, changed_diagnostics = _render(
        tmp_path,
        cache,
        _document(source, annotations=changed_annotations),
        request_id=3,
    )

    assert _metrics(warm_diagnostics)["renderStageHit:interactive_context"] == 1
    changed_metrics = _metrics(changed_diagnostics)
    assert changed_metrics["parsedSourceCacheHitCount"] == 1
    assert changed_metrics["resolvedRecordCacheHitCount"] == 1
    assert changed_metrics["renderStageBuild:interactive_context"] == 1
    assert changed["featureCatalog"] != first["featureCatalog"]


def test_visibility_resource_invalidates_context_but_not_genbank_records(
    tmp_path: Path,
) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("cache-record"),))
    cache = PreparedBiologicalInputCache()
    first, _first_diagnostics = _render(
        tmp_path,
        cache,
        _document(source),
        request_id=1,
    )
    visibility = pd.DataFrame(
        [["*", "CDS", "product", ".*", "off"]],
        columns=["record_id", "feature_type", "qualifier", "value", "action"],
    )

    result, diagnostics = _render(
        tmp_path,
        cache,
        _document(source, feature_visibility_table=visibility),
        request_id=2,
    )
    metrics = _metrics(diagnostics)
    assert metrics["parsedSourceCacheHitCount"] == 1
    assert metrics["resolvedRecordCacheHitCount"] == 1
    assert metrics["renderStageBuild:interactive_context"] == 1
    assert result["results"] != first["results"]


def _orthogroup_document(source: Path, group_id: str) -> dict[str, object]:
    protein_id = "cache-record_0001"
    member = OrthogroupMember(
        orthogroup_id=group_id,
        protein_id=protein_id,
        record_index=0,
        feature_index=0,
        record_id="cache-record",
        label=group_id,
        start=30,
        end=180,
        strand=1,
        feature_svg_id=None,
        source_protein_id=protein_id,
    )
    orthogroups = OrthogroupResult(
        orthogroups={group_id: [member]},
        member_by_protein_id={protein_id: member},
    )
    request = LinearDiagramRequest(
        records=(
            RecordInput(
                source=GenBankInputSource(source),
                record_key="record-1",
            ),
        ),
        options=LinearDiagramOptions(orthogroups=orthogroups),
        output=RenderOutputRequest(
            output_prefix="prepared-orthogroups",
            formats=("svg",),
        ),
    )
    return drawing_view(_embedded(build_session_document(request)))


def test_orthogroup_resource_invalidates_interactive_context_only(
    tmp_path: Path,
) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("cache-record"),))
    first_document = _orthogroup_document(source, "OG-A")
    changed_document = _orthogroup_document(source, "OG-B")
    changed_resources = changed_document["resources"]
    assert isinstance(changed_resources, dict)
    orthogroup_resource_id = next(
        resource_id
        for resource_id in changed_resources
        if "orthogroup" in resource_id
    )
    cache = PreparedBiologicalInputCache()

    first, _first_diagnostics = _render(
        tmp_path,
        cache,
        first_document,
        request_id=1,
    )
    changed, changed_diagnostics = _render(
        tmp_path,
        cache,
        changed_document,
        request_id=2,
        token_numbers={orthogroup_resource_id: 999},
    )

    metrics = _metrics(changed_diagnostics)
    assert metrics["parsedSourceCacheHitCount"] == 1
    assert metrics["parsedSourceParseCount"] == 0
    assert metrics["resolvedRecordCacheHitCount"] == 1
    assert metrics["resolvedRecordBuildCount"] == 0
    assert metrics["renderStageBuild:interactive_context"] == 1
    assert changed["featureCatalog"] != first["featureCatalog"]
    changed_payload = json.dumps(changed, sort_keys=True)
    assert "OG-B" in changed_payload
    assert "OG-A" not in changed_payload


def test_gff_fasta_type_filter_is_part_of_the_resolved_key_not_the_parsed_key(tmp_path: Path) -> None:
    fixture_root = Path(__file__).parent / "test_inputs"
    gff_path = fixture_root / "NC_013668.gff3"
    fasta_path = fixture_root / "NC_013668.fasta"
    identities = {
        gff_path: PreparedResourceIdentity(
            "record-1-gff3",
            "render-resource-1",
            gff_path.stat().st_size,
        ),
        fasta_path: PreparedResourceIdentity(
            "record-1-fasta",
            "render-resource-2",
            fasta_path.stat().st_size,
        ),
    }
    cache = PreparedBiologicalInputCache()

    def request(selected_features: tuple[str, ...], **options) -> CircularDiagramRequest:
        return CircularDiagramRequest(
            records=(
                RecordInput(
                    source=GffFastaInputSource(gff_path, fasta_path),
                    record_key="record-1",
                ),
            ),
            options=CircularDiagramOptions(
                selected_features_set=selected_features,
                **options,
            ),
        )

    cold_diagnostics: dict[str, object] = {"metrics": {}}
    with cache.transaction(resource_paths=identities, diagnostics=cold_diagnostics):
        assert len(normalize_request_records(request(("CDS",)))) == 1
    warm_diagnostics: dict[str, object] = {"metrics": {}}
    with cache.transaction(resource_paths=identities, diagnostics=warm_diagnostics):
        assert len(normalize_request_records(request(("CDS",)))) == 1
    changed_diagnostics: dict[str, object] = {"metrics": {}}
    with cache.transaction(resource_paths=identities, diagnostics=changed_diagnostics):
        assert len(normalize_request_records(request(("rRNA",)))) == 1

    assert _metrics(cold_diagnostics)["parsedSourceParseCount"] == 1
    assert _metrics(warm_diagnostics)["parsedSourceCacheHitCount"] == 1
    assert _metrics(warm_diagnostics)["resolvedRecordCacheHitCount"] == 1
    assert _metrics(changed_diagnostics)["parsedSourceCacheHitCount"] == 1
    assert _metrics(changed_diagnostics)["parsedSourceParseCount"] == 0
    assert _metrics(changed_diagnostics)["resolvedRecordBuildCount"] == 1

    # An override row that shows a type the filter dropped reloads from the
    # same parse: the type filter is applied in memory.
    gene = next(
        entry.biological_feature_id
        for entry in plan_request(request(("CDS",))).provenance[0].source_feature_catalog
        if entry.feature_type == "gene"
    )
    shown_diagnostics: dict[str, object] = {"metrics": {}}
    with cache.transaction(resource_paths=identities, diagnostics=shown_diagnostics):
        [record] = normalize_request_records(request(
            ("CDS",), feature_overrides=(FeatureOverride("record-1", gene, feature_visibility="on"),),
        ))
    assert "gene" in {feature.type for feature in record.features}
    assert _metrics(shown_diagnostics)["parsedSourceCacheHitCount"] == 1
    assert _metrics(shown_diagnostics)["parsedSourceParseCount"] == 0


def test_comparison_fasta_cache_reuses_only_nonempty_sources(tmp_path: Path) -> None:
    fasta_path = tmp_path / "comparison.fasta"
    fasta_path.write_text(">comparison\nATGATGATG\n", encoding="utf-8")
    identity = PreparedResourceIdentity(
        "comparison-1-fasta",
        "render-resource-1",
        fasta_path.stat().st_size,
    )
    cache = PreparedBiologicalInputCache()
    diagnostics: dict[str, object] = {"metrics": {}}
    with cache.transaction(
        resource_paths={fasta_path: identity},
        diagnostics=diagnostics,
    ):
        assert request_render_module._ComparisonSequenceSources(
            ((str(fasta_path),),), {}
        ).load()[0][0].id == "comparison"
    warm_diagnostics: dict[str, object] = {"metrics": {}}
    with cache.transaction(
        resource_paths={fasta_path: identity},
        diagnostics=warm_diagnostics,
    ):
        assert request_render_module._ComparisonSequenceSources(
            ((str(fasta_path),),), {}
        ).load()[0][0].id == "comparison"
    assert _metrics(warm_diagnostics)["parsedSourceCacheHitCount"] == 1
    assert _metrics(warm_diagnostics)["parsedSourceParseCount"] == 0

    empty_path = tmp_path / "empty.fasta"
    empty_path.touch()
    empty_identity = PreparedResourceIdentity(
        "comparison-1-fasta",
        "render-resource-2",
        0,
    )
    for _request_index in range(2):
        empty_diagnostics: dict[str, object] = {"metrics": {}}
        with cache.transaction(
            resource_paths={empty_path: empty_identity},
            diagnostics=empty_diagnostics,
        ):
            assert request_render_module._ComparisonSequenceSources(
                ((str(empty_path),),), {}
            ).load() == ((),)
        assert _metrics(empty_diagnostics)["parsedSourceCacheMissCount"] == 1
        assert _metrics(empty_diagnostics)["parsedSourceParseCount"] == 1


def test_selector_and_cardinality_changes_rebuild_resolved_records_only(
    tmp_path: Path,
) -> None:
    source = tmp_path / "multi-record.gbk"
    _write_genbank(source, (_record("first"), _record("second")))
    identity = PreparedResourceIdentity(
        "record-1-genbank",
        "render-resource-1",
        source.stat().st_size,
    )
    cache = PreparedBiologicalInputCache()

    def request(
        cardinality: RecordCardinality,
        selector: str | None = None,
    ) -> CircularDiagramRequest:
        return CircularDiagramRequest(
            records=(
                RecordInput(
                    source=GenBankInputSource(source),
                    cardinality=cardinality,
                    selector=parse_record_selector(selector),
                    record_key="record-1",
                ),
            ),
        )

    with cache.transaction(resource_paths={source: identity}, diagnostics=None):
        assert len(normalize_request_records(request(RecordCardinality.FIRST))) == 1
    all_diagnostics: dict[str, object] = {"metrics": {}}
    with cache.transaction(
        resource_paths={source: identity},
        diagnostics=all_diagnostics,
    ):
        assert len(normalize_request_records(request(RecordCardinality.ALL))) == 2
    selected_diagnostics: dict[str, object] = {"metrics": {}}
    with cache.transaction(
        resource_paths={source: identity},
        diagnostics=selected_diagnostics,
    ):
        records = normalize_request_records(
            request(RecordCardinality.EXACTLY_ONE, "#2")
        )
        assert [record.id for record in records] == ["second"]

    for diagnostics in (all_diagnostics, selected_diagnostics):
        metrics = _metrics(diagnostics)
        assert metrics["parsedSourceCacheHitCount"] == 1
        assert metrics["parsedSourceParseCount"] == 0
        assert metrics["resolvedRecordCacheMissCount"] == 1
        assert metrics["resolvedRecordBuildCount"] == 1


@pytest.mark.parametrize(
    ("kwargs", "expected_parse_hits"),
    [
        ({"region": "20-400"}, 1),
        ({"reverse": True}, 1),
        ({"selected_features": ("rRNA",)}, 1),
    ],
)
def test_semantic_changes_invalidate_only_the_dependent_layers(
    tmp_path: Path,
    kwargs: dict[str, object],
    expected_parse_hits: int,
) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("cache-record"),))
    cache = PreparedBiologicalInputCache()
    document = _document(source)
    _render(tmp_path, cache, document, request_id=1)
    changed_document = copy.deepcopy(document)
    render_request = changed_document["renderRequest"]
    assert isinstance(render_request, dict)
    records = render_request["records"]
    assert isinstance(records, list)
    record = records[0]
    assert isinstance(record, dict)
    if "region" in kwargs:
        record["windows"] = [{"start": 20, "end": 400, "reverseComplement": False, "column": None}]
    if "reverse" in kwargs:
        presentation = record["presentation"]
        assert isinstance(presentation, dict)
        presentation["reverseComplement"] = True
    if "selected_features" in kwargs:
        options = render_request["diagramOptions"]
        assert isinstance(options, dict)
        options["selectedFeaturesSet"] = ["rRNA"]

    result, diagnostics = _render(
        tmp_path,
        cache,
        changed_document,
        request_id=2,
    )
    metrics = _metrics(diagnostics)
    assert metrics["parsedSourceCacheHitCount"] == expected_parse_hits
    assert metrics["parsedSourceParseCount"] == 0
    if "selected_features" in kwargs:
        assert metrics["resolvedRecordCacheHitCount"] == 1
        assert metrics["resolvedRecordBuildCount"] == 0
    else:
        assert metrics["resolvedRecordCacheMissCount"] == 1
        assert metrics["resolvedRecordBuildCount"] == 1
    assert metrics["renderStageBuild:interactive_context"] == 1
    assert metrics["interactiveFeatureTraversalCount"] == 1


def test_source_token_replacement_invalidates_every_layer(tmp_path: Path) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("cache-record"),))
    cache = PreparedBiologicalInputCache()
    original, _original_diagnostics = _render(
        tmp_path,
        cache,
        _document(source),
        request_id=1,
    )
    _write_genbank(source, (_record("cache-record", product="replacement"),))

    result, diagnostics = _render(
        tmp_path,
        cache,
        _document(source),
        request_id=2,
        token_generation=2,
    )
    metrics = _metrics(diagnostics)
    assert metrics["parsedSourceCacheMissCount"] == 1
    assert metrics["parsedSourceParseCount"] == 1
    assert metrics["resolvedRecordCacheMissCount"] == 1
    assert metrics["resolvedRecordBuildCount"] == 1
    assert metrics["renderStageBuild:interactive_context"] == 1
    assert metrics["preparedInputCacheEvictionCount"] >= 3
    assert result != original
    replacement_payload = json.dumps(result, sort_keys=True)
    assert "replacement" in replacement_payload
    assert "cache target" not in replacement_payload


def _token(number: int) -> str:
    return f"{number:064x}"


def test_each_drawing_keeps_the_prepared_inputs_of_its_last_request(tmp_path: Path) -> None:
    # A4b: two drawings alternate in one Worker. Each keeps the parsed and
    # resolved inputs of its own last request while the page retains its
    # resources; the render stages stay the last successful render's.
    first = tmp_path / "first.gbk"
    second = tmp_path / "second.gbk"
    _write_genbank(first, (_record("first-record"),))
    _write_genbank(second, (_record("second-record"),))
    cache = PreparedBiologicalInputCache()
    first_token, second_token = _token(101), _token(201)

    def render(
        document: dict[str, object],
        request_id: int,
        drawing: str,
        retained: tuple[str, ...],
    ) -> dict[str, int]:
        _result, diagnostics = _render(
            tmp_path,
            cache,
            document,
            request_id=request_id,
            # The first drawing's file has token 101, the second's 201.
            token_generation=1 if drawing == "circular" else 2,
            retention={"drawing": drawing, "resourceTokens": list(retained), "heldTokens": []},
        )
        return _metrics(diagnostics)

    first_document = _document(first)
    render(_document(first, region="20-400"), 1, "circular", ())
    render(first_document, 2, "circular", ())
    second_metrics = render(_document(second), 3, "linear", (first_token,))
    assert second_metrics["parsedSourceParseCount"] == 1
    returned = render(first_document, 4, "circular", (second_token,))
    assert returned["parsedSourceCacheHitCount"] == 1
    assert returned["parsedSourceParseCount"] == 0
    assert returned["resolvedRecordCacheHitCount"] == 1
    assert returned["resolvedRecordBuildCount"] == 0
    # The render stages of the other drawing's request were not kept.
    assert returned["renderStageBuild:interactive_context"] == 1
    # A drawing keeps only its last request's inputs: its earlier region
    # variant was dropped when its next request committed.
    variant = render(_document(first, region="20-400"), 5, "circular", (second_token,))
    assert variant["parsedSourceCacheHitCount"] == 1
    assert variant["resolvedRecordBuildCount"] == 1
    # A token no request retains any more releases its drawing's inputs.
    render(_document(second), 6, "linear", ())
    released = render(first_document, 7, "circular", ())
    assert released["parsedSourceParseCount"] == 1


@pytest.mark.parametrize("kept_by", ["its drawing's last request", "another drawing", "a held file"])
def test_an_entry_whose_input_file_was_written_again_is_parsed_again(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, kept_by: str
) -> None:
    """Kept records read their sequences from the input file; a file written again under them is parsed again.

    The Worker may release a token's cache file and stage the same bytes again
    (a new file at the same path), and a long-lived caller may rewrite an input.
    The cache owner then parses the input again instead of handing out records
    whose file no longer holds the bytes they indexed (which a read refuses).
    """

    # Every read opens its file and no decoded block is kept: as after other inputs took their places.
    monkeypatch.setattr(record_sequences, "_OPEN_FILES", 0)
    monkeypatch.setattr(record_sequences, "_CACHE_BYTES", 0)
    first = tmp_path / "first.gbk"
    second = tmp_path / "second.gbk"
    _write_genbank(first, (_record("first-record"),))
    _write_genbank(second, (_record("second-record"),))
    cache = PreparedBiologicalInputCache()
    first_token, second_token = _token(101), _token(201)

    def render(document: dict[str, object], request_id: int, drawing: str, retained: tuple[str, ...], held: tuple[str, ...] = ()):
        return _render(
            tmp_path, cache, document, request_id=request_id, token_numbers={"record-1-genbank": int(_token_number(document))},
            retention={"drawing": drawing, "resourceTokens": list(retained), "heldTokens": list(held)},
        )

    def _token_number(document: dict[str, object]) -> int:
        return 101 if document is first_document or document is first_region else 201

    first_document, first_region, second_document = _document(first), _document(first, region="20-400"), _document(second)
    render(first_document, 1, "circular", ())
    if kept_by == "another drawing":
        render(second_document, 2, "linear", (first_token,))
    elif kept_by == "a held file":
        render(second_document, 2, "circular", (first_token,), (first_token,))
    cached = tmp_path / "gbdraw-web-render-resource-cache" / f"{first_token}.bin"
    data = cached.read_bytes()
    cached.unlink()
    cached.write_bytes(data)
    result, diagnostics = render(first_region, 3, "circular", (second_token,))
    assert "error" not in result
    metrics = _metrics(diagnostics)
    assert metrics["parsedSourceCacheHitCount"] == 0
    assert metrics["parsedSourceParseCount"] == 1


@pytest.mark.parametrize(
    "retention",
    [
        {"drawing": "circular"},
        {"drawing": "Circular!", "resourceTokens": []},
        {"drawing": "circular", "resourceTokens": ["render-resource-1"]},
        {"drawing": "circular", "resourceTokens": "f" * 64},
        {"drawing": "circular", "resourceTokens": [], "extra": True},
    ],
)
def test_a_malformed_retention_is_rejected(
    tmp_path: Path,
    retention: dict[str, object],
) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("cache-record"),))
    with pytest.raises(ValidationError, match="retention"):
        _render(
            tmp_path,
            PreparedBiologicalInputCache(),
            _document(source),
            request_id=1,
            retention=retention,
        )


def test_identity_validation_rejects_paths_and_size_mismatches(tmp_path: Path) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("cache-record"),))
    document = _document(source)
    resources = document["resources"]
    assert isinstance(resources, dict)
    workspace = tmp_path / "gbdraw-web-render-1"
    resource_directory = workspace / "resources"
    resource_directory.mkdir(parents=True)
    (workspace / ".gbdraw-worker-render-workspace").touch()
    resource_paths: dict[str, Path] = {}
    identities: dict[str, dict[str, object]] = {}
    for index, (resource_id, entry) in enumerate(resources.items(), start=1):
        assert isinstance(entry, dict)
        content = base64.b64decode(str(entry["data"]), validate=True)
        path = resource_directory / f"{index:04d}.bin"
        path.write_bytes(content)
        resource_paths[resource_id] = path
        identities[resource_id] = {
            "cacheToken": f"{index:064x}",
            "size": len(content) + 1,
            "path": str(path),
        }

    with pytest.raises(ValidationError, match="Invalid prepared resource identity"):
        render_staged_canonical_web_request(
            document["renderRequest"],
            resource_paths=resource_paths,
            workspace=workspace,
            _prepared_input_cache=PreparedBiologicalInputCache(),
            _resource_identities=identities,
        )
    assert not workspace.exists()


def _assert_running_total_matches_a_recount(cache: PreparedBiologicalInputCache) -> None:
    assert cache._retained_total == sum(
        entry.retained_bytes for entries in cache._layers.values() for entry in entries.values()
    )
    assert {
        identity
        for entries in cache._layers.values()
        for entry in entries.values()
        for identity in entry.resource_identities
    } <= cache._held_identities


def test_a_failed_render_publishes_its_input_layers_but_no_failed_build_or_render_stage(
    tmp_path: Path,
) -> None:
    # OV-1575 (Owner D-07 B): decoded and parsed inputs are functions of the
    # resource bytes, so a render that fails late keeps them; a build that
    # failed is never kept, and resolved records and render stages publish
    # only with a successful render. Entries committed before survive.
    path = tmp_path / "resource.bin"
    path.write_bytes(b"resource")
    identity = PreparedResourceIdentity(
        resource_id="record-1",
        cache_token="render-resource-1",
        size=8,
    )
    identities = frozenset({identity})
    cache = PreparedBiologicalInputCache()
    original = (_record("original"),)
    with cache.transaction(resource_paths={path: identity}, diagnostics=None):
        assert get_or_build_parsed_source(
            ("source", identity),
            identities,
            lambda: original,
        ) is original

    parsed = (_record("parsed-in-the-failed-render"),)
    decoded = {"decoded": "in the failed render"}
    with pytest.raises(RuntimeError, match="render failed"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=None):
            assert get_or_build_parsed_source(
                ("source", identity),
                identities,
                lambda: pytest.fail("the committed source should be reused"),
            ) is original
            assert get_or_build_parsed_source(
                ("parsed", identity), identities, lambda: parsed
            ) is parsed
            assert get_or_build_decoded_resource(
                path, ("decoded",), lambda: decoded
            ) is decoded
            with pytest.raises(RuntimeError, match="fill failed"):
                get_or_build_parsed_source(
                    ("replacement", identity),
                    identities,
                    lambda: (_ for _ in ()).throw(RuntimeError("fill failed")),
                )
            cache.get_or_build("resolved", ("resolved", identity), identities, object)
            _read_in_a_record_stage(parsed[0], "failed-render")
            raise RuntimeError("render failed")
    assert set(cache._layers["parsed"]) == {("source", identity), ("parsed", identity)}
    assert set(cache._layers["decoded"]) == {(identity.cache_token, identity.size, ("decoded",))}
    assert not cache._layers["resolved"]
    assert not cache._layers["render_stage"]
    _assert_running_total_matches_a_recount(cache)

    diagnostics: dict[str, object] = {"metrics": {}}
    rebuilt = (_record("rebuilt"),)
    with cache.transaction(resource_paths={path: identity}, diagnostics=diagnostics):
        assert get_or_build_parsed_source(
            ("source", identity),
            identities,
            lambda: pytest.fail("the prior committed source was poisoned"),
        ) is original
        assert get_or_build_parsed_source(
            ("parsed", identity),
            identities,
            lambda: pytest.fail("the source parsed by the failed render was parsed again"),
        ) is parsed
        assert get_or_build_decoded_resource(
            path,
            ("decoded",),
            lambda: pytest.fail("the resource decoded by the failed render was decoded again"),
        ) is decoded
        assert get_or_build_parsed_source(
            ("replacement", identity), identities, lambda: rebuilt
        ) is rebuilt
        cache.get_or_build("resolved", ("resolved", identity), identities, object)
        _read_in_a_record_stage(parsed[0], "failed-render")
    metrics = _metrics(diagnostics)
    assert metrics["parsedSourceCacheHitCount"] == 2
    assert metrics["parsedSourceParseCount"] == 1
    assert metrics["decodedResourceCacheHitCount"] == 1
    assert metrics["resolvedRecordBuildCount"] == 1
    assert metrics["renderStageBuildCount"] == 1
    assert metrics.get("renderStageHitCount", 0) == 0
    assert metrics["preparedInputCacheRetainedBytes"] == cache._retained_total
    _assert_running_total_matches_a_recount(cache)


def test_a_failed_render_does_not_keep_an_input_it_changed(tmp_path: Path) -> None:
    # A value changed while the render ran is not a function of its bytes any
    # more: the next request parses it again instead of failing on it.
    path = tmp_path / "resource.bin"
    path.write_bytes(b"resource")
    identity = PreparedResourceIdentity("record-1", "render-resource-1", 8)
    cache = PreparedBiologicalInputCache()
    changed = (_record("changed"),)
    with pytest.raises(RuntimeError, match="render failed"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=None):
            get_or_build_parsed_source(("source", identity), frozenset({identity}), lambda: changed)
            _replace_first_feature(changed)
            raise RuntimeError("render failed")
    assert not cache._layers["parsed"]
    _assert_running_total_matches_a_recount(cache)

    rebuilt = (_record("rebuilt"),)
    with cache.transaction(resource_paths={path: identity}, diagnostics=None):
        assert get_or_build_parsed_source(
            ("source", identity), frozenset({identity}), lambda: rebuilt
        ) is rebuilt


def test_an_input_the_commit_rejected_is_checked_and_counted_once(tmp_path: Path) -> None:
    # The commit check rejects the changed input and fails the request; keeping
    # the failed request's inputs does not check (or count) that input again.
    path = tmp_path / "resource.bin"
    path.write_bytes(b"resource")
    identity = PreparedResourceIdentity("record-1", "render-resource-1", 8)
    cache = PreparedBiologicalInputCache()
    diagnostics: dict[str, object] = {"metrics": {}}
    changed = (_record("changed"),)
    with pytest.raises(ValidationError, match="ownership was mutated"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=diagnostics):
            get_or_build_parsed_source(("source", identity), frozenset({identity}), lambda: changed)
            _replace_first_feature(changed)
    metrics = diagnostics["metrics"]
    assert isinstance(metrics, dict)
    assert metrics["preparedInputCacheMutationViolationCount"] == 1
    assert metrics["preparedInputCacheFullCheckCount"] == 1
    assert not cache._layers["parsed"]
    _assert_running_total_matches_a_recount(cache)


def _label_fit_document(source: Path, overrides: dict[str, object]) -> dict[str, object]:
    return drawing_view(_embedded(build_session_document(
        CircularDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(source), record_key="record-1"),),
            options=CircularDiagramOptions(
                config_overrides={"labels.circular.scope": "outer", **overrides}
            ),
            output=RenderOutputRequest(output_prefix="label-fit", formats=("svg",)),
        )
    )))


def test_the_generate_after_a_label_fit_failure_parses_no_source_again(
    tmp_path: Path,
) -> None:
    # OV-1575: SARS-CoV-2 with outer labels at defaults stops with the Label
    # fit dialog after its source was parsed; the Generate with the chosen
    # setting reuses that parse and builds every render stage itself.
    source = tmp_path / "SARS-CoV-2.gbk"
    source.write_bytes(
        (Path(__file__).parent / "test_inputs" / "SARS-CoV-2.gbk").read_bytes()
    )
    cache = PreparedBiologicalInputCache()
    with pytest.raises(LabelsDoNotFitError):
        _render(tmp_path, cache, _label_fit_document(source, {}), request_id=1)
    kept = {layer: len(entries) for layer, entries in cache._layers.items()}
    _assert_running_total_matches_a_recount(cache)

    retry, diagnostics = _render(
        tmp_path,
        cache,
        _label_fit_document(source, {SEPARATE_FEATURES_PATH: True}),
        request_id=2,
    )
    assert retry["results"]
    metrics = _metrics(diagnostics)
    assert metrics["parsedSourceParseCount"] == 0
    assert kept == {"decoded": 0, "parsed": 1, "resolved": 0, "render_stage": 0}
    assert metrics["parsedSourceCacheHitCount"] == 1
    assert metrics["resolvedRecordBuildCount"] == 1
    # No render stage was kept, so each one is built here (a hit is a stage
    # this Generate built and called again).
    assert metrics["renderStageBuild:interactive_context"] == 1
    assert metrics["preparedInputCacheRetainedBytes"] == cache._retained_total
    _assert_running_total_matches_a_recount(cache)


def test_a_source_that_fails_to_parse_keeps_nothing_and_parses_again(
    tmp_path: Path,
) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("parse-failure"),))
    document = _document(source)
    resources = document["resources"]
    assert isinstance(resources, dict)
    for entry in resources.values():
        assert isinstance(entry, dict)
        entry["data"] = base64.b64encode(b"LOCUS broken\nORIGIN\n  this is not a record\n").decode()
    cache = PreparedBiologicalInputCache()
    for request_id in (1, 2):
        with pytest.raises(ValidationError, match="is not a GenBank, DDBJ or EMBL flat file"):
            _render(tmp_path, cache, document, request_id=request_id)
        assert not cache._layers["parsed"]
        assert not cache._layers["resolved"]
        _assert_running_total_matches_a_recount(cache)


def test_mutation_guard_rejects_changed_cached_owners(tmp_path: Path) -> None:
    path = tmp_path / "resource.bin"
    path.write_bytes(b"resource")
    identity = PreparedResourceIdentity(
        resource_id="record-1",
        cache_token="render-resource-1",
        size=8,
    )
    identities = frozenset({identity})
    cache = PreparedBiologicalInputCache()
    records = (_record("mutable"),)
    with cache.transaction(resource_paths={path: identity}, diagnostics=None):
        get_or_build_parsed_source(("source", identity), identities, lambda: records)
    records[0].features.append(
        SeqFeature(FeatureLocation(400, 450), type="misc_feature")
    )

    diagnostics: dict[str, object] = {"metrics": {}}
    with pytest.raises(ValidationError, match="ownership was mutated"):
        with cache.transaction(
            resource_paths={path: identity},
            diagnostics=diagnostics,
        ):
            get_or_build_parsed_source(
                ("source", identity),
                identities,
                lambda: pytest.fail("a mutated owner must not be reused"),
            )
    assert _metrics(diagnostics)["preparedInputCacheMutationViolationCount"] == 1


def _parsed_source_cache(
    tmp_path: Path,
    sources: dict[str, tuple[SeqRecord, ...]],
) -> tuple[PreparedBiologicalInputCache, Path, PreparedResourceIdentity]:
    path = tmp_path / "resource.bin"
    path.write_bytes(b"resource")
    identity = PreparedResourceIdentity(
        resource_id="record-1",
        cache_token="render-resource-1",
        size=8,
    )
    cache = PreparedBiologicalInputCache()
    with cache.transaction(resource_paths={path: identity}, diagnostics=None):
        for name, records in sources.items():
            get_or_build_parsed_source(
                (name, identity),
                frozenset({identity}),
                lambda records=records: records,
            )
    return cache, path, identity


def _feature_count(record: SeqRecord, _salt: str) -> int:
    return len(record.features)


def _read_in_a_record_stage(record: SeqRecord, salt: str) -> None:
    """Build a render stage that takes ``record`` (a new ``salt`` builds again): the commit checks owners in full."""

    register_prepared_value_identity(record, (prepared_module.RECORD_IDENTITY_TAG, "test", salt))
    render_stage("gc_skew_data", _feature_count, record, salt)


def _replace_first_feature(records: tuple[SeqRecord, ...]) -> None:
    """Change a cached record without changing its feature count (D-05)."""

    records[0].features[0] = SeqFeature(
        FeatureLocation(33, 180, strand=1),
        type="CDS",
        qualifiers={"locus_tag": ["replacement"]},
    )


def test_a_read_only_lookup_hits_and_never_publishes_prunes_or_reorders(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    # A Worker helper's lookup (OV-1550): the entries a Generate stored are
    # read under the same keys; a miss builds once for the call and is not
    # kept; an entry the lookup does not name, and its order, stay.
    first = (_record("first"),)
    second = (_record("second"),)
    cache, path, identity = _parsed_source_cache(tmp_path, {"first": first, "second": second})
    stage_key = ("render-stage", "test", identity)
    with cache.transaction(resource_paths={path: identity}, diagnostics=None):
        get_or_build_parsed_source(("first", identity), frozenset({identity}), lambda: first)
        get_or_build_parsed_source(("second", identity), frozenset({identity}), lambda: second)
        transaction = prepared_module.active_render_stage_transaction()
        assert transaction is not None
        prepared_module.store_render_stage(transaction, stage_key, object(), frozenset())
    before = {layer: list(entries.items()) for layer, entries in cache._layers.items()}

    other_path = tmp_path / "other.bin"
    other_path.write_bytes(b"other")
    other = PreparedResourceIdentity("record-2", "render-resource-2", 5)
    builds: list[str] = []
    with cache.transaction(
        resource_paths={other_path: other, path: identity}, diagnostics=None, read_only=True,
    ):
        # The first entry was stored before the second; a hit does not reorder.
        assert get_or_build_parsed_source(
            ("first", identity), frozenset({identity}), lambda: pytest.fail("a stored source was parsed again"),
        ) is first
        miss = get_or_build_parsed_source(
            ("new", other), frozenset({other}), lambda: builds.append("new") or (_record("new"),),
        )
        assert get_or_build_parsed_source(("new", other), frozenset({other}), lambda: pytest.fail("parsed twice")) is miss
        transaction = prepared_module.active_render_stage_transaction()
        assert transaction is not None
        # A stage result is not kept, so its key is not walked for identities.
        with monkeypatch.context() as patch:
            patch.setattr(prepared_module, "_key_resource_identities", lambda key: pytest.fail("key walked"))
            prepared_module.store_render_stage(transaction, ("render-stage", "helper", other), object(), frozenset())
    assert builds == ["new"]
    assert {layer: list(entries.items()) for layer, entries in cache._layers.items()} == before


def test_a_read_only_lookup_checks_the_owners_it_read(tmp_path: Path) -> None:
    records = (_record("guarded"),)
    cache, path, identity = _parsed_source_cache(tmp_path, {"source": records})
    with pytest.raises(ValidationError, match="ownership was mutated"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=None, read_only=True):
            cached = get_or_build_parsed_source(
                ("source", identity), frozenset({identity}), lambda: pytest.fail("parsed again"),
            )
            # A record built in the lookup makes the end check walk every feature.
            get_or_build_parsed_source(("built", identity), frozenset({identity}), lambda: (_record("built"),))
            _replace_first_feature(cached)
    # The changed entry is dropped, and the next Generate checks in full.
    assert ("source", identity) not in cache._layers["parsed"]
    assert cache._previous_transaction_failed is True


def test_structural_stamp_rejects_a_resized_feature_list_at_entry(
    tmp_path: Path,
) -> None:
    records = (_record("resized"),)
    cache, path, identity = _parsed_source_cache(tmp_path, {"source": records})
    records[0].features.append(SeqFeature(FeatureLocation(400, 450), type="misc_feature"))

    diagnostics: dict[str, object] = {"metrics": {}}
    reached_render = False
    with pytest.raises(ValidationError, match="ownership was mutated .*feature count"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=diagnostics):
            get_or_build_parsed_source(
                ("source", identity),
                frozenset({identity}),
                lambda: pytest.fail("a mutated owner must not be reused"),
            )
            reached_render = True
    assert reached_render is False
    assert _metrics(diagnostics)["preparedInputCacheMutationViolationCount"] == 1


def test_feature_replaced_at_the_same_length_fails_at_commit_of_the_same_request(
    tmp_path: Path,
) -> None:
    # D-05 (R2-8): the structural check at entry passes, the render runs, and
    # the full check at commit (a record stage built) fails the same request.
    records = (_record("replaced"),)
    cache, path, identity = _parsed_source_cache(tmp_path, {"source": records})
    _replace_first_feature(records)

    diagnostics: dict[str, object] = {"metrics": {}}
    reached_render = False
    with pytest.raises(ValidationError, match="ownership was mutated .*feature 0"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=diagnostics):
            assert get_or_build_parsed_source(
                ("source", identity),
                frozenset({identity}),
                lambda: pytest.fail("the entry check is structural"),
            ) is records
            _read_in_a_record_stage(records[0], "same-request")
            reached_render = True
    assert reached_render is True
    assert _metrics(diagnostics)["preparedInputCacheMutationViolationCount"] == 1
    assert _metrics(diagnostics)["preparedInputCacheFullCheckCount"] == 1

    rebuilt = (_record("rebuilt"),)
    with cache.transaction(resource_paths={path: identity}, diagnostics=None):
        assert get_or_build_parsed_source(
            ("source", identity),
            frozenset({identity}),
            lambda: rebuilt,
        ) is rebuilt


def test_a_request_without_a_record_stage_skips_the_walk_and_the_next_record_stage_finds_the_write(
    tmp_path: Path,
) -> None:
    # O-2 (D-07): a request that builds no record entry and no stage that
    # takes a record checks structure only; the change is found at the commit
    # of the next request that runs a record stage.
    records = (_record("skipped"),)
    cache, path, identity = _parsed_source_cache(tmp_path, {"source": records})
    _replace_first_feature(records)

    skipped: dict[str, object] = {"metrics": {}}
    with cache.transaction(resource_paths={path: identity}, diagnostics=skipped):
        assert get_or_build_parsed_source(
            ("source", identity),
            frozenset({identity}),
            lambda: pytest.fail("the entry check is structural"),
        ) is records
    assert _metrics(skipped)["preparedInputCacheFullCheckCount"] == 0
    assert _metrics(skipped)["preparedInputCacheMutationViolationCount"] == 0

    diagnostics: dict[str, object] = {"metrics": {}}
    with pytest.raises(ValidationError, match="ownership was mutated .*feature 0"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=diagnostics):
            get_or_build_parsed_source(
                ("source", identity),
                frozenset({identity}),
                lambda: pytest.fail("the entry check is structural"),
            )
            _read_in_a_record_stage(records[0], "next-request")
    assert _metrics(diagnostics)["preparedInputCacheFullCheckCount"] == 1
    assert _metrics(diagnostics)["preparedInputCacheMutationViolationCount"] == 1


def test_a_request_that_builds_a_record_entry_checks_it_in_full_without_a_record_stage(
    tmp_path: Path,
) -> None:
    """O-2 (D-07): a new entry that holds records is walked at its commit, with no stage run."""

    cache, path, identity = _parsed_source_cache(tmp_path, {})
    diagnostics: dict[str, object] = {"metrics": {}}
    with cache.transaction(resource_paths={path: identity}, diagnostics=diagnostics):
        get_or_build_parsed_source(
            ("source", identity),
            frozenset({identity}),
            lambda: (_record("built"),),
        )
    assert _metrics(diagnostics)["preparedInputCacheFullCheckCount"] == 1
    assert _metrics(diagnostics).get("renderStageBuildCount", 0) == 0


def test_an_uncacheable_stage_checks_owners_in_full(tmp_path: Path) -> None:
    """A stage without a key may take a record without an identity: the commit walks."""

    records = (_record("uncacheable"),)
    cache, path, identity = _parsed_source_cache(tmp_path, {"source": records})
    _replace_first_feature(records)

    diagnostics: dict[str, object] = {"metrics": {}}
    with pytest.raises(ValidationError, match="ownership was mutated .*feature 0"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=diagnostics):
            get_or_build_parsed_source(
                ("source", identity),
                frozenset({identity}),
                lambda: pytest.fail("the entry check is structural"),
            )
            # No identity is registered for this record: the stage is uncacheable.
            render_stage("gc_skew_data", _feature_count, records[0], "no-identity")
    assert _metrics(diagnostics)["renderStageUncacheableCount"] == 1
    assert _metrics(diagnostics)["preparedInputCacheFullCheckCount"] == 1


def test_request_after_a_mutation_error_checks_every_owner_in_full_at_entry(
    tmp_path: Path,
) -> None:
    first = (_record("first"),)
    second = (_record("second"),)
    cache, path, identity = _parsed_source_cache(
        tmp_path,
        {"first": first, "second": second},
    )
    _replace_first_feature(first)
    _replace_first_feature(second)

    with pytest.raises(ValidationError, match="ownership was mutated"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=None):
            for name in ("first", "second"):
                get_or_build_parsed_source(
                    (name, identity),
                    frozenset({identity}),
                    lambda: pytest.fail("the entry check is structural"),
                )
            _read_in_a_record_stage(first[0], "mutation-error")

    # The commit stopped at the first changed owner; the other is still cached
    # and is now found before the render.
    reached_render = False
    with pytest.raises(ValidationError, match="ownership was mutated .*feature 0"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=None):
            for name in ("first", "second"):
                # The evicted owner is rebuilt; the other one fails at entry.
                get_or_build_parsed_source(
                    (name, identity),
                    frozenset({identity}),
                    lambda: (_record("rebuilt"),),
                )
            reached_render = True
    assert reached_render is False


def test_request_after_a_failed_render_checks_owners_in_full_at_entry(
    tmp_path: Path,
) -> None:
    # D-05 (R2-8): when the render fails for another reason first, that request
    # shows the render's error, and the next request finds the change at entry.
    records = (_record("failed-render"),)
    cache, path, identity = _parsed_source_cache(tmp_path, {"source": records})
    _replace_first_feature(records)

    failed_diagnostics: dict[str, object] = {"metrics": {}}
    with pytest.raises(RuntimeError, match="render failed"):
        with cache.transaction(
            resource_paths={path: identity},
            diagnostics=failed_diagnostics,
        ):
            get_or_build_parsed_source(
                ("source", identity),
                frozenset({identity}),
                lambda: pytest.fail("the entry check is structural"),
            )
            raise RuntimeError("render failed")
    assert _metrics(failed_diagnostics)["preparedInputCacheMutationViolationCount"] == 0

    diagnostics: dict[str, object] = {"metrics": {}}
    reached_render = False
    with pytest.raises(ValidationError, match="ownership was mutated .*feature 0"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=diagnostics):
            get_or_build_parsed_source(
                ("source", identity),
                frozenset({identity}),
                lambda: pytest.fail("a mutated owner must not be reused"),
            )
            reached_render = True
    assert reached_render is False
    metrics = _metrics(diagnostics)
    assert metrics["preparedInputCacheMutationViolationCount"] == 1
    assert metrics["preparedInputCacheEvictionCount"] == 1

    # After a successful transaction the entry check is structural again.
    rebuilt = (_record("rebuilt"),)
    with cache.transaction(resource_paths={path: identity}, diagnostics=None):
        get_or_build_parsed_source(
            ("source", identity),
            frozenset({identity}),
            lambda: rebuilt,
        )
    _replace_first_feature(rebuilt)
    reached_render = False
    with pytest.raises(ValidationError, match="ownership was mutated .*feature 0"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=None):
            get_or_build_parsed_source(
                ("source", identity),
                frozenset({identity}),
                lambda: pytest.fail("the entry check is structural"),
            )
            _read_in_a_record_stage(rebuilt[0], "after-success")
            reached_render = True
    assert reached_render is True


def test_a_request_compares_each_cached_feature_once_only_when_a_record_stage_builds(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("walk-record"),))
    cache = PreparedBiologicalInputCache()
    document = _document(source, title="Walk count")
    _render(tmp_path, cache, document, request_id=1)

    walked: list[int] = []
    original = prepared_module._feature_hash_bytes

    def counting(feature: object) -> object:
        walked.append(id(feature))
        return original(feature)

    def whole_stamp(value: object, *, walk_features: bool) -> object:
        pytest.fail("a check of a cached entry built its whole stamp")

    monkeypatch.setattr(prepared_module, "_feature_hash_bytes", counting)
    # The checks compare each part with the stored stamp; only a build stamps a value whole.
    monkeypatch.setattr(prepared_module, "_owner_stamp", whole_stamp)
    # O-2: a warm repeat builds no record entry and no stage that takes a record.
    _result, diagnostics = _render(tmp_path, cache, document, request_id=2)
    metrics = _metrics(diagnostics)
    assert metrics["parsedSourceCacheHitCount"] == 1
    assert metrics["resolvedRecordCacheHitCount"] == 1
    assert metrics["preparedInputCacheMutationViolationCount"] == 0
    assert metrics["preparedInputCacheFullCheckCount"] == 0
    assert walked == []

    # A feature selection change builds the feature layers, which take the
    # record: one full check per cached entry that holds records, at commit.
    # The parsed and resolved entries hold the same feature objects, and the
    # commit compares each feature object once.
    _result, diagnostics = _render(
        tmp_path, cache, _document(source, title="Walk count", selected_features=("CDS",)), request_id=3
    )
    metrics = _metrics(diagnostics)
    assert metrics["renderStageBuild:feature_layers"] == 1
    assert metrics["preparedInputCacheMutationViolationCount"] == 0
    record_entries = [
        entry
        for entries in cache._layers.values()
        for entry in entries.values()
        if prepared_module._records_from_value(entry.value) is not None
    ]
    assert metrics["preparedInputCacheFullCheckCount"] == len(record_entries) > 0
    # A parse holds its records' features in the records it built (its headers hold none).
    cached_features = [
        id(feature)
        for entry in record_entries
        for record in (
            tuple(built.record for built in entry.value._built.values())
            if isinstance(entry.value, prepared_module.ParsedRecordInputs)
            else prepared_module._records_from_value(entry.value) or ()
        )
        for feature in record.features
    ]
    assert len(cached_features) > len(set(cached_features)) > 0
    assert sorted(walked) == sorted(set(cached_features))


def test_the_full_owner_stamp_keeps_a_fixed_size_per_feature() -> None:
    """The full stamp keeps one hash per feature field, not a tuple per feature (L2-03)."""

    import tracemalloc

    record = _record("stamp-size")
    record.features = [
        SeqFeature(
            FeatureLocation(index, index + 30, strand=1),
            type="CDS",
            qualifiers={
                "locus_tag": [f"tag_{index}"],
                "product": ["hypothetical protein"],
                "note": ["a note"],
                "translation": ["M" * 9],
            },
        )
        for index in range(2000)
    ]
    records = (record,)
    tracemalloc.start()
    try:
        before = tracemalloc.get_traced_memory()[0]
        stamp = prepared_module._owner_stamp(records, walk_features=True)
        held = tracemalloc.get_traced_memory()[0] - before
    finally:
        tracemalloc.stop()
    assert stamp == prepared_module._owner_stamp(records, walk_features=True)
    assert held / len(record.features) < 100


@pytest.mark.parametrize(
    ("mutate", "detail"),
    [
        (lambda feature: setattr(feature, "type", "gene"), "feature 1 type"),
        (lambda feature: setattr(feature, "location", FeatureLocation(240, 330, strand=-1)), "feature 1 location owner"),
        (lambda feature: setattr(feature, "location", FeatureLocation(240, 331, strand=-1)), "feature 1 location owner"),
        (lambda feature: feature.qualifiers.__setitem__("locus_tag", ["changed"]), "feature 1 qualifiers"),
        (lambda feature: feature.qualifiers.__setitem__("note", ["added"]), "feature 1 qualifiers"),
    ],
)
def test_a_full_check_names_the_changed_feature_and_field(
    tmp_path: Path, mutate: object, detail: str,
) -> None:
    records = (_record("named"),)
    cache, path, identity = _parsed_source_cache(tmp_path, {"source": records})
    assert callable(mutate)
    mutate(records[0].features[1])
    with pytest.raises(ValidationError, match=f"ownership was mutated \\(record 0 {detail}\\)"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=None):
            get_or_build_parsed_source(
                ("source", identity), frozenset({identity}), lambda: pytest.fail("the entry check is structural"),
            )
            _read_in_a_record_stage(records[0], "named")


class _NoSourceFeatures:
    captured = ()


class _GuardedOrigin:
    """One record's provenance item; the guard stamps it by identity."""

    source_features = _NoSourceFeatures()


class _GuardedRecords:
    """A cached value that holds records and their provenance, as a resolved record collection does."""

    def __init__(self, records: tuple[SeqRecord, ...], provenance: object) -> None:
        self.records = records
        self.provenance = provenance


def _guarded_records(qualifiers: Callable[[], dict[object, object]] | None = None) -> _GuardedRecords:
    def feature(index: int) -> SeqFeature:
        return SeqFeature(
            FeatureLocation(10 * index, 10 * index + 9, strand=1 if index % 2 else -1),
            type="CDS",
            qualifiers=(
                qualifiers()
                if qualifiers is not None
                else {"locus_tag": [f"T{index}"], "product": ["p"], "note": ["a", "b"]}
            ),
        )

    records = tuple(
        SeqRecord(
            Seq("ACGT" * 50),
            id=f"r{number}",
            name=f"R{number}",
            annotations={"molecule_type": "DNA", "refs": [1, 2]},
            features=[feature(index) for index in range(4)],
        )
        for number in range(2)
    )
    return _GuardedRecords(records, (_GuardedOrigin(), _GuardedOrigin()))


def _guarded_feature(value: _GuardedRecords) -> SeqFeature:
    return value.records[1].features[2]


def _feature_listed_twice() -> _GuardedRecords:
    value = _guarded_records()
    value.records[1].features[3] = value.records[1].features[2]
    return value


def _nan_atoms() -> _GuardedRecords:
    value = _guarded_records(lambda: {"locus_tag": ["T"], "score": float("nan")})
    value.records[1].annotations["score"] = float("nan")
    return value


def _swap_int_key_for_its_str(value: _GuardedRecords) -> None:
    qualifiers = _guarded_feature(value).qualifiers
    qualifiers.pop("1")
    qualifiers["1"] = qualifiers.pop(1)


def _shift_location(value: _GuardedRecords, end: str, by: int) -> None:
    location = _guarded_feature(value).location
    position = getattr(location, end)
    setattr(location, end, type(position)(int(position) + by))


_QUALIFIERS = "record 1 feature 2 qualifiers"
# (fixture, write, detail of the full check, detail of the structure check);
# None: the check passes.
_OWNER_WRITES = [
    pytest.param(_guarded_records, lambda v: None, None, None, id="none"),
    pytest.param(
        _guarded_records, lambda v: _guarded_feature(v).qualifiers["note"].append("c"), _QUALIFIERS, None,
        id="append to a qualifier value",
    ),
    pytest.param(
        _guarded_records, lambda v: _guarded_feature(v).qualifiers.__setitem__("note", ["a", "b"]), _QUALIFIERS, None,
        id="replace a qualifier value",
    ),
    pytest.param(
        _guarded_records, lambda v: _guarded_feature(v).qualifiers.__setitem__("gene", ["g"]), _QUALIFIERS, None,
        id="add a qualifier",
    ),
    pytest.param(
        _guarded_records, lambda v: _guarded_feature(v).qualifiers.pop("product"), _QUALIFIERS, None,
        id="delete a qualifier",
    ),
    pytest.param(
        _guarded_records,
        lambda v: setattr(_guarded_feature(v), "qualifiers", dict(_guarded_feature(v).qualifiers)),
        _QUALIFIERS, None, id="replace the qualifier dict by a copy",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(_guarded_feature(v), "qualifiers", None), _QUALIFIERS, None,
        id="qualifiers to None",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(_guarded_feature(v), "location", _guarded_feature(v).location + 1),
        "record 1 feature 2 location owner", None, id="move the location",
    ),
    pytest.param(
        _guarded_records, lambda v: _shift_location(v, "_start", 1), "record 1 feature 2 start", None,
        id="in-place location start",
    ),
    pytest.param(
        _guarded_records, lambda v: _shift_location(v, "_end", 1), "record 1 feature 2 end", None,
        id="in-place location end",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(_guarded_feature(v).location, "strand", 1), "record 1 feature 2 strand",
        None, id="in-place location strand",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(_guarded_feature(v), "type", "gene"), "record 1 feature 2 type", None,
        id="change the type",
    ),
    pytest.param(
        _guarded_records,
        lambda v: v.records[1].features.append(SeqFeature(FeatureLocation(0, 5), type="misc")),
        "record 1 feature count", "record 1 feature count", id="append a feature",
    ),
    pytest.param(
        _guarded_records,
        lambda v: v.records[1].features.__setitem__(2, copy.copy(_guarded_feature(v))),
        "record 1 feature 2 owner", None, id="replace a feature",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(v.records[1], "features", list(v.records[1].features)),
        "record 1 feature-list owner", "record 1 feature-list owner", id="replace the feature list by a copy",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(v.records[1], "id", "zz"), "record 1 id", "record 1 id",
        id="change the record id",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(v.records[1], "name", "ZZ"), "record 1 name", "record 1 name",
        id="change the record name",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(v.records[1], "seq", Seq("ACGT" * 50)),
        "record 1 sequence owner", "record 1 sequence owner", id="replace the sequence",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(v, "records", v.records[:1] + (copy.copy(v.records[1]),)),
        "record 1 owner", "record 1 owner", id="replace a record object",
    ),
    pytest.param(
        _guarded_records, lambda v: v.records[1].annotations.__setitem__("topology", "circular"),
        "record 1 annotations", "record 1 annotations", id="add an annotation",
    ),
    pytest.param(
        _guarded_records, lambda v: v.records[1].annotations["refs"].append(3),
        "record 1 annotations", "record 1 annotations", id="append to an annotation list",
    ),
    pytest.param(
        _guarded_records, lambda v: v.records[1].annotations.__setitem__("refs", [1, 2]),
        "record 1 annotations", "record 1 annotations", id="replace an annotation value",
    ),
    pytest.param(
        _guarded_records, lambda v: v.records[1].annotations.pop("molecule_type"),
        "record 1 annotations", "record 1 annotations", id="delete an annotation",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(v, "provenance", (v.provenance[0], _GuardedOrigin())),
        "record provenance", "record provenance", id="replace a provenance item",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(v, "provenance", v.provenance[:1]),
        "record provenance", "record provenance", id="drop a provenance item",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(v, "provenance", None),
        "record provenance", "record provenance", id="provenance to None",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(v, "records", v.records[:1]), "record count", "record count",
        id="drop a record",
    ),
    pytest.param(
        _guarded_records, lambda v: setattr(v, "records", ("a", "b")), "owner structure", "owner structure",
        id="replace the records by a non-record",
    ),
    pytest.param(
        _guarded_records,
        lambda v: (
            v.records[0].annotations.__setitem__("topology", "linear"),
            setattr(_guarded_feature(v), "type", "gene"),
        ),
        "record 0 annotations", "record 0 annotations", id="two writes: an earlier record's annotations first",
    ),
    pytest.param(
        _guarded_records,
        lambda v: (
            setattr(_guarded_feature(v), "type", "gene"),
            v.records[1].annotations.__setitem__("topology", "linear"),
        ),
        "record 1 feature 2 type", "record 1 annotations", id="two writes in one record: features before annotations",
    ),
    pytest.param(_feature_listed_twice, lambda v: None, None, None, id="a feature listed twice: none"),
    pytest.param(
        _feature_listed_twice, lambda v: _guarded_feature(v).qualifiers["note"].append("c"), _QUALIFIERS, None,
        id="a feature listed twice: append to its qualifier",
    ),
    pytest.param(
        lambda: _guarded_records(lambda: OrderedDict([("locus_tag", ["T"]), ("product", ["p"])])),
        lambda v: _guarded_feature(v).qualifiers["product"].append("q"), _QUALIFIERS, None,
        id="OrderedDict qualifiers: append to a value",
    ),
    pytest.param(
        lambda: _guarded_records(lambda: {1: ["a"], "1": ["a"], "product": ["p"]}),
        lambda v: None, None, None, id="two keys with one str(): none",
    ),
    pytest.param(
        lambda: _guarded_records(lambda: {1: ["a"], "1": ["a"], "product": ["p"]}),
        lambda v: _guarded_feature(v).qualifiers.__setitem__(1, ["b"]), _QUALIFIERS, None,
        id="two keys with one str(): replace the int key's value",
    ),
    pytest.param(
        lambda: _guarded_records(lambda: {1: ["a"], "1": ["a"], "product": ["p"]}),
        _swap_int_key_for_its_str, _QUALIFIERS, None, id="two keys with one str(): swap the int key for its str",
    ),
    pytest.param(_nan_atoms, lambda v: None, None, None, id="NaN atoms: none"),
    pytest.param(
        _nan_atoms, lambda v: v.records[1].annotations.__setitem__("score", float("nan")),
        "record 1 annotations", "record 1 annotations", id="NaN atoms: another NaN in an annotation",
    ),
    pytest.param(
        _nan_atoms, lambda v: _guarded_feature(v).qualifiers.__setitem__("score", float("nan")), _QUALIFIERS, None,
        id="NaN atoms: another NaN in a qualifier",
    ),
]


def _guarded_cache(
    tmp_path: Path, values: dict[str, object],
) -> tuple[PreparedBiologicalInputCache, Path, PreparedResourceIdentity]:
    path = tmp_path / "resource.bin"
    path.write_bytes(b"resource")
    identity = PreparedResourceIdentity("record-1", "render-resource-1", 8)
    cache = PreparedBiologicalInputCache()
    with cache.transaction(resource_paths={path: identity}, diagnostics=None):
        for name, value in values.items():
            get_or_build_parsed_source(
                (name, identity), frozenset({identity}), lambda value=value: value,
            )
    return cache, path, identity


@pytest.mark.parametrize("full_check", [True, False], ids=["full", "structure"])
@pytest.mark.parametrize(("make", "write", "full_detail", "structure_detail"), _OWNER_WRITES)
def test_the_owner_guard_names_the_first_changed_part_of_a_cached_entry(
    tmp_path: Path,
    make: Callable[[], _GuardedRecords],
    write: Callable[[_GuardedRecords], object],
    full_detail: str | None,
    structure_detail: str | None,
    full_check: bool,
) -> None:
    """D-05: the verdict and the message of each check, for every kind of write to a cached value."""

    value = make()
    stored = prepared_module._owner_stamp(value, walk_features=full_check)
    cache, path, identity = _guarded_cache(tmp_path, {"source": value})
    write(value)
    detail = full_detail if full_check else structure_detail
    # The verdict is the stamp's: the check passes exactly when a new stamp equals the stored one.
    assert (detail is None) == (prepared_module._owner_stamp(value, walk_features=full_check) == stored)
    # After a transaction that did not commit, the entry check is the full one.
    cache._previous_transaction_failed = full_check
    diagnostics: dict[str, object] = {"metrics": {}}
    key = ("source", identity)
    if detail is None:
        with cache.transaction(resource_paths={path: identity}, diagnostics=diagnostics):
            assert get_or_build_parsed_source(key, frozenset({identity}), lambda: pytest.fail("rebuilt")) is value
        assert _metrics(diagnostics)["preparedInputCacheMutationViolationCount"] == 0
        return
    with pytest.raises(ValidationError) as raised:
        with cache.transaction(resource_paths={path: identity}, diagnostics=diagnostics):
            get_or_build_parsed_source(key, frozenset({identity}), lambda: pytest.fail("a changed owner was reused"))
    assert str(raised.value) == f"Cached parsed biological input ownership was mutated ({detail})."
    assert _metrics(diagnostics)["preparedInputCacheMutationViolationCount"] == 1
    assert key not in cache._layers["parsed"]


@pytest.mark.parametrize("stale_layer", ["parsed", "resolved"])
def test_a_commit_finds_a_write_in_either_entry_that_shares_the_feature_objects(
    tmp_path: Path, stale_layer: str,
) -> None:
    """Two entries hold the same feature objects, as the parsed and resolved layers do.

    The one stamped before a write fails at commit whichever layer is checked
    first, also after the other entry compared the same features unchanged.
    """

    first = _guarded_records()
    second = _GuardedRecords(first.records, (_GuardedOrigin(),))
    layer_values = {"parsed": first, "resolved": second}
    fresh_layer = "resolved" if stale_layer == "parsed" else "parsed"
    path = tmp_path / "resource.bin"
    path.write_bytes(b"resource")
    identity = PreparedResourceIdentity("record-1", "render-resource-1", 8)
    identities = frozenset({identity})
    key = ("source", identity)
    cache = PreparedBiologicalInputCache()
    with cache.transaction(resource_paths={path: identity}, diagnostics=None):
        cache.get_or_build(stale_layer, key, identities, lambda: layer_values[stale_layer])
    _guarded_feature(first).qualifiers["note"].append("c")
    diagnostics: dict[str, object] = {"metrics": {}}
    with pytest.raises(ValidationError) as raised:
        with cache.transaction(resource_paths={path: identity}, diagnostics=diagnostics):
            # Built after the write: stamped as it is now; it takes records, so the commit checks in full.
            cache.get_or_build(fresh_layer, key, identities, lambda: layer_values[fresh_layer])
            assert cache.get_or_build(stale_layer, key, identities, lambda: pytest.fail("rebuilt")) is (
                layer_values[stale_layer]
            )
    assert str(raised.value) == (
        f"Cached {stale_layer} biological input ownership was mutated (record 1 feature 2 qualifiers)."
    )
    # The commit checks each entry up to the first failure; a failed request then
    # checks the parsed entry it built before it keeps it.
    assert _metrics(diagnostics)["preparedInputCacheFullCheckCount"] == (3 if stale_layer == "resolved" else 1)


class _UnreadableLocation:
    """A location whose start cannot be read: the feature's stamp cannot be built."""

    strand = 1

    @property
    def start(self) -> int:
        raise RuntimeError("location start cannot be read")

    end = start


class _UnsizedValue:
    """An annotation or provenance item whose length cannot be read: its entry stamp cannot be built."""

    def __len__(self) -> int:
        raise RuntimeError("length cannot be read")


def _unreadable_feature_after_an_earlier_record(value: _GuardedRecords) -> None:
    value.records[0].annotations["topology"] = "linear"
    value.records[1].features[3].location = _UnreadableLocation()


def _unsized_annotation_after_a_feature(value: _GuardedRecords) -> None:
    value.records[0].features[0].type = "gene"
    value.records[0].annotations["refs"] = _UnsizedValue()


def _unsized_provenance_after_a_feature(value: _GuardedRecords) -> None:
    _guarded_feature(value).type = "gene"
    value.provenance = (value.provenance[0], _UnsizedValue())


@pytest.mark.parametrize(
    ("write", "detail"),
    [
        pytest.param(_unreadable_feature_after_an_earlier_record, "record 0 annotations", id="feature"),
        pytest.param(_unsized_annotation_after_a_feature, "record 0 feature 0 type", id="annotations"),
        pytest.param(_unsized_provenance_after_a_feature, "record 1 feature 2 type", id="provenance"),
    ],
)
def test_a_check_reports_a_write_in_an_earlier_part_before_a_stamp_it_cannot_build(
    tmp_path: Path, write: Callable[[_GuardedRecords], None], detail: str,
) -> None:
    """The checks compare part by part in stamp order: record count, then each record (its head, features and
    annotations), then the provenance.

    When a part's stamp cannot be built (a feature, a record's annotations or
    the provenance) and a part before it differs, that part is reported and
    the entry evicted; the next request builds the entry again. (A check that
    built the whole stamp first raised the builder's error instead, kept the
    entry, and every later request raised it again.)
    """

    value = _guarded_records()
    cache, path, identity = _guarded_cache(tmp_path, {"source": value})
    write(value)
    cache._previous_transaction_failed = True
    key = ("source", identity)
    with pytest.raises(ValidationError, match=rf"ownership was mutated \({detail}\)"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=None):
            get_or_build_parsed_source(key, frozenset({identity}), lambda: pytest.fail("a changed owner was reused"))
    assert key not in cache._layers["parsed"]
    rebuilt = _guarded_records()
    with cache.transaction(resource_paths={path: identity}, diagnostics=None):
        assert get_or_build_parsed_source(key, frozenset({identity}), lambda: rebuilt) is rebuilt


def test_a_check_raises_the_error_of_a_feature_stamp_it_cannot_build_after_an_earlier_feature_of_its_record_changed(
    tmp_path: Path,
) -> None:
    """A record's features are compared together: an unreadable feature raises its builder's error, also when
    an earlier feature of that record changed, and the entry stays."""

    value = _guarded_records()
    cache, path, identity = _guarded_cache(tmp_path, {"source": value})
    value.records[1].features[1].type = "gene"
    value.records[1].features[3].location = _UnreadableLocation()
    cache._previous_transaction_failed = True
    key = ("source", identity)
    with pytest.raises(RuntimeError, match="location start cannot be read"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=None):
            get_or_build_parsed_source(key, frozenset({identity}), lambda: pytest.fail("a changed owner was reused"))
    assert key in cache._layers["parsed"]


def test_a_failed_request_keeps_the_unchanged_inputs_it_built_besides_one_it_changed(tmp_path: Path) -> None:
    """OV-1350: the failed request's own error surfaces, the input it changed is dropped, and the other is kept."""

    cache, path, identity = _guarded_cache(tmp_path, {})
    identities = frozenset({identity})
    first = (_record("first"),)
    second = (_record("second"),)
    with pytest.raises(RuntimeError, match="render failed"):
        with cache.transaction(resource_paths={path: identity}, diagnostics=None):
            get_or_build_parsed_source(("first", identity), identities, lambda: first)
            get_or_build_parsed_source(("second", identity), identities, lambda: second)
            _replace_first_feature(first)
            raise RuntimeError("render failed")
    assert ("first", identity) not in cache._layers["parsed"]
    assert cache._layers["parsed"][("second", identity)].value is second


# Step 3a: the feature catalog revision (gbdraw/web/CLAUDE.md, Runtime data
# flow). A held revision equal to this render's gives featureCatalog None; the
# page then keeps the catalog it admitted for that revision.


def _rewrite_genbank(path: Path, records: tuple[SeqRecord, ...]) -> None:
    path.unlink()
    _write_genbank(path, records)


def test_a_held_revision_is_answered_unchanged_while_its_catalog_builds_are_reused(tmp_path: Path) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("held-linear"),))
    cache = PreparedBiologicalInputCache()
    cold, _ = _render(tmp_path, cache, _linear_document(source, title="Cold"), request_id=1)
    revision = cold["featureCatalogRevision"]
    assert isinstance(revision, str) and cold["featureCatalog"] is not None
    warm, _ = _render(tmp_path, cache, _linear_document(source, title="Cold"), request_id=2, held_revision=revision)
    retitled, _ = _render(
        tmp_path, cache, _linear_document(source, title="Render-only title"), request_id=3, held_revision=revision
    )
    unheld, _ = _render(tmp_path, cache, _linear_document(source, title="Render-only title"), request_id=4)

    for reply in (warm, retitled):
        assert reply["featureCatalog"] is None
        assert reply["featureCatalogRevision"] == revision
    assert retitled["results"] != cold["results"]
    assert unheld["featureCatalogRevision"] == revision
    assert unheld["featureCatalog"] == cold["featureCatalog"]


def test_a_feature_change_sends_a_new_revision_and_a_rebuilt_equal_input_is_sent_again(tmp_path: Path) -> None:
    """Inputs A, B (a feature change), A: three revisions; A's first revision held at the third is not reused."""

    source = tmp_path / "records.gbk"
    cache = PreparedBiologicalInputCache()
    _write_genbank(source, (_record("change-a"),))
    first, _ = _render(tmp_path, cache, _document(source), request_id=1, token_generation=1)
    _rewrite_genbank(source, (_record("change-a", product="changed product"),))
    changed, _ = _render(
        tmp_path, cache, _document(source), request_id=2, token_generation=2,
        held_revision=str(first["featureCatalogRevision"]),
    )
    _rewrite_genbank(source, (_record("change-a"),))
    again, _ = _render(
        tmp_path, cache, _document(source), request_id=3, token_generation=1,
        held_revision=str(first["featureCatalogRevision"]),
    )

    revisions = [reply["featureCatalogRevision"] for reply in (first, changed, again)]
    assert None not in revisions and len(set(revisions)) == 3
    assert changed["featureCatalog"] is not None and changed["featureCatalog"] != first["featureCatalog"]
    assert again["featureCatalog"] == first["featureCatalog"]


def test_two_caches_never_share_a_revision(tmp_path: Path) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("two-caches"),))
    document = _linear_document(source, title="Same")
    one, _ = _render(tmp_path, PreparedBiologicalInputCache(), document, request_id=1)
    two, _ = _render(
        tmp_path, PreparedBiologicalInputCache(), document, request_id=2,
        held_revision=str(one["featureCatalogRevision"]),
    )
    assert two["featureCatalogRevision"] != one["featureCatalogRevision"]
    assert two["featureCatalog"] == one["featureCatalog"]


def test_a_cache_without_a_random_source_always_sends_the_catalog(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def no_random_source(_size: int) -> str:
        raise NotImplementedError("no random source")

    monkeypatch.setattr(prepared_module.secrets, "token_hex", no_random_source)
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("no-epoch"),))
    cache = PreparedBiologicalInputCache()
    document = _linear_document(source, title="Same")
    cold, _ = _render(tmp_path, cache, document, request_id=1)
    warm, _ = _render(tmp_path, cache, document, request_id=2, held_revision="x:1")
    for reply in (cold, warm):
        assert reply["featureCatalogRevision"] is None
        assert reply["featureCatalog"] is not None


def test_a_linear_revision_held_for_a_circular_request_is_not_reused(tmp_path: Path) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("other-mode"),))
    cache = PreparedBiologicalInputCache()
    linear, _ = _render(tmp_path, cache, _linear_document(source, title="Linear"), request_id=1)
    circular, _ = _render(
        tmp_path, cache, _document(source), request_id=2, held_revision=str(linear["featureCatalogRevision"])
    )
    assert circular["featureCatalog"] is not None
    assert circular["featureCatalogRevision"] not in (None, linear["featureCatalogRevision"])


def test_a_failed_render_publishes_no_build_and_keeps_the_held_revision_current(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import gbdraw.web_support.request_render as web_request_render

    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("failed-render"),))
    cache = PreparedBiologicalInputCache()
    document = _linear_document(source, title="Same")
    cold, _ = _render(tmp_path, cache, document, request_id=1)
    revision = str(cold["featureCatalogRevision"])
    original = web_request_render.collect_legend_row_facts

    def fail_once(*args: object, **kwargs: object) -> object:
        monkeypatch.setattr(web_request_render, "collect_legend_row_facts", original)
        raise RuntimeError("render failed after the catalog stage")

    monkeypatch.setattr(web_request_render, "collect_legend_row_facts", fail_once)
    with pytest.raises(RuntimeError, match="after the catalog stage"):
        _render(tmp_path, cache, document, request_id=2, held_revision=revision)
    after, _ = _render(tmp_path, cache, document, request_id=3, held_revision=revision)
    assert after["featureCatalog"] is None
    assert after["featureCatalogRevision"] == revision


def _circular_batch_document(first: Path, second: Path) -> dict[str, object]:
    request = CircularBatchRequest(
        records=tuple(
            RecordInput(source=GenBankInputSource(path), record_key=f"batch-{index}")
            for index, path in enumerate((first, second), start=1)
        ),
        outputs=tuple(
            RenderOutputRequest(output_prefix=f"batch-{index}", formats=("svg",)) for index in (1, 2)
        ),
    )
    return drawing_view(_embedded(build_session_document(request)))


def test_a_circular_batch_revision_names_each_result_and_one_changed_record_sends_the_whole_catalog(
    tmp_path: Path,
) -> None:
    first = tmp_path / "first.gbk"
    second = tmp_path / "second.gbk"
    _write_genbank(first, (_record("batch-a"),))
    _write_genbank(second, (_record("batch-b"),))
    cache = PreparedBiologicalInputCache()
    cold, _ = _render(tmp_path, cache, _circular_batch_document(first, second), request_id=1)
    revision = str(cold["featureCatalogRevision"])
    assert len(revision.split(":")[1].split(".")) == 2
    resource_ids = list(_circular_batch_document(first, second)["resources"])
    _rewrite_genbank(second, (_record("batch-b", product="changed product"),))
    changed, _ = _render(
        tmp_path, cache, _circular_batch_document(first, second), request_id=2,
        token_numbers={resource_ids[0]: 101, resource_ids[1]: 202}, held_revision=revision,
    )

    assert changed["featureCatalogRevision"] not in (None, revision)
    assert str(changed["featureCatalogRevision"]).split(":")[1].split(".")[0] == revision.split(":")[1].split(".")[0]
    catalog = changed["featureCatalog"]
    cold_catalog = cold["featureCatalog"]
    assert isinstance(catalog, dict) and isinstance(cold_catalog, dict)
    assert [item["resultName"] for item in catalog["items"]] == ["batch-1.svg", "batch-2.svg"]
    assert catalog["items"][0] == cold_catalog["items"][0]
    assert catalog["items"][1] != cold_catalog["items"][1]


def _cw04_document(source: Path, overrides: tuple[FeatureOverride, ...]) -> dict[str, object]:
    request = LinearDiagramRequest(
        records=tuple(
            RecordInput(source=GenBankInputSource(source), record_key=f"record-{index}") for index in (1, 2)
        ),
        # The Web default: Show Labels None, so only a label set On is drawn.
        options=LinearDiagramOptions(
            config_overrides={"labels.linear.scope": "none"}, feature_overrides=overrides
        ),
        output=RenderOutputRequest(output_prefix="cw04", formats=("svg",)),
    )
    return drawing_view(_embedded(build_session_document(request)))


def test_cw04_each_generate_leaves_the_catalog_a_fresh_cache_gives(tmp_path: Path) -> None:
    """Py-9, the oracle of the CW-04 loop (tests/web/computation-ownership.playwright.spec.js).

    The three requests of CW-04 on two Linear copies of one GenBank file, with
    the browser's Show Labels None and the rows it commits (observed on this
    branch, 2026-10-15): no row; then ``label_visibility="on"`` on the
    tRNA-Phe feature of ``record-1`` (the feature popup); then only
    ``label_text="CW_BULK_LABEL"`` on that feature (the Label TSV import
    replaces the label edits, so the visibility row goes, and its
    ``* * label`` row reaches the one label shown). Outcome on this code: the
    catalog reads no label edit, so no edit builds the catalog item again (one
    revision throughout; a page that holds it is not sent the catalog again),
    and every catalog equals a fresh cache's. In the browser each edit's
    automatic label reflow is that render; the CW-04 loop pins that it and the
    Generates after it keep the catalog.
    """

    source = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    plan = plan_request(LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(source), record_key="record-1"),),
        output=RenderOutputRequest(output_prefix="cw04", formats=("svg",)),
    ))
    trna = next(
        entry.biological_feature_id
        for entry in plan.provenance[0].source_feature_catalog or ()
        if entry.feature_type == "tRNA"
    )
    steps: tuple[tuple[FeatureOverride, ...], ...] = (
        (),
        (FeatureOverride("record-1", trna, label_visibility="on"),),
        (FeatureOverride("record-1", trna, label_text="CW_BULK_LABEL"),),
    )
    cache = PreparedBiologicalInputCache()
    replies = []
    for index, rows in enumerate(steps, start=1):
        # No held revision: every reply carries its catalog, so content is compared.
        reply, _ = _render(tmp_path, cache, _cw04_document(source, rows), request_id=index)
        fresh, _ = _render(
            tmp_path, PreparedBiologicalInputCache(), _cw04_document(source, rows), request_id=10 + index
        )
        assert reply["featureCatalog"] is not None
        assert reply["featureCatalog"] == fresh["featureCatalog"]
        replies.append(reply)
    # The rule (CW-04): a reused revision means an equal catalog.
    for earlier, later in zip(replies, replies[1:]):
        if later["featureCatalogRevision"] == earlier["featureCatalogRevision"]:
            assert later["featureCatalog"] == earlier["featureCatalog"]
    # The outcome recorded above, which the CW-04 loop pins.
    revisions = [reply["featureCatalogRevision"] for reply in replies]
    assert None not in revisions and len(set(revisions)) == 1
    # Holding the latest revision, a repeat of the last request keeps the catalog.
    repeat, _ = _render(
        tmp_path, cache, _cw04_document(source, steps[-1]), request_id=4, held_revision=revisions[-1]
    )
    assert repeat["featureCatalog"] is None
    assert repeat["featureCatalogRevision"] == revisions[-1]


# What the features read and what the labels read (OV-3733): a label text or
# Label visibility edit rebuilds only the stages that read labels.
# Each is looked up and hit; ``catalog_normalization`` runs only inside a
# ``catalog_item`` build, so it is not built and not looked up.
_FEATURE_STAGES = ("feature_layers", "interactive_context", "catalog_item", "legend_table")
_UNBUILT_STAGES = frozenset((*_FEATURE_STAGES, "catalog_normalization"))


def _label_edit_documents(
    mode: str, source: Path, feature_id: str
) -> tuple[dict[str, object], dict[str, object], dict[str, object]]:
    """The documents of a Generate, a text edit of one shown label, and that label's hide.

    Circular shows every outer label (other labels stay after the hide);
    Linear is the Web default, Show Labels None, on two records, where the
    Generate shows the label of ``feature_id`` on the first record only.
    """

    def document(*edits: FeatureOverride) -> dict[str, object]:
        if mode == "linear":
            return _cw04_document(source, edits)
        request = CircularDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(source), record_key="record-1"),),
            options=CircularDiagramOptions(
                config_overrides={"labels.circular.scope": "outer"}, feature_overrides=edits
            ),
            output=RenderOutputRequest(output_prefix="label-edit", formats=("svg",)),
        )
        return drawing_view(_embedded(build_session_document(request)))

    shown = "on" if mode == "linear" else None
    return (
        document(*([FeatureOverride("record-1", feature_id, label_visibility="on")] if shown else [])),
        document(FeatureOverride("record-1", feature_id, label_visibility=shown, label_text="EDITED_LABEL")),
        document(FeatureOverride("record-1", feature_id, label_visibility="off")),
    )


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_label_edit_rebuilds_no_feature_stage_and_keeps_the_catalog(tmp_path: Path, mode: str) -> None:
    """A label text edit and a label hide, in one cache: no feature, interactive
    context, catalog or legend stage is built again (each is looked up and hit),
    the held catalog is not sent again, and each drawing equals a fresh cache's.
    Linear draws two records, so the other record's feature stages hit too."""

    source = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    shown, edited, hidden = _label_edit_documents(mode, source, _feature_ids(source, "tRNA")[0])
    cache = PreparedBiologicalInputCache()
    generated, _ = _render(tmp_path, cache, shown, request_id=1)
    revision = generated["featureCatalogRevision"]
    assert isinstance(revision, str)
    previous = generated
    for request_id, document in ((2, edited), (3, hidden)):
        reply, diagnostics = _render(tmp_path, cache, document, request_id=request_id, held_revision=revision)
        metrics = _metrics(diagnostics)
        built = {name.removeprefix("renderStageBuild:") for name in metrics if name.startswith("renderStageBuild:")}
        assert built, "the edit draws again"
        assert not built & _UNBUILT_STAGES, sorted(built & _UNBUILT_STAGES)
        for stage in _FEATURE_STAGES:
            assert metrics.get(f"renderStageHit:{stage}", 0) >= 1, stage
        if mode == "linear":
            assert metrics["renderStageHit:feature_layers"] >= 2
        assert reply["featureCatalog"] is None
        assert reply["featureCatalogRevision"] == revision
        fresh, _ = _render(tmp_path, PreparedBiologicalInputCache(), document, request_id=10 + request_id)
        # The page keeps its catalog, and the rule matches it holds on its features: that catalog
        # is the one a fresh render of the edit builds.
        assert fresh["featureCatalog"] == generated["featureCatalog"]
        assert _drawings(reply) == _drawings(fresh)
        assert _drawings(reply) != _drawings(previous)
        previous = reply


def _feature_ids(source: Path, feature_type: str) -> list[str]:
    plan = plan_request(LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(source), record_key="record"),),
        output=RenderOutputRequest(output_prefix="ids", formats=("svg",)),
    ))
    return [
        entry.biological_feature_id
        for entry in plan.provenance[0].source_feature_catalog or ()
        if entry.feature_type == feature_type
    ]


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_each_records_label_edits_are_drawn_on_its_own_record(tmp_path: Path, mode: str) -> None:
    """Two different records, a label edit on each: each record's labels read
    that record's edits. Circular draws them on one circle, from merged feature
    layers built from the feature part; Linear gives each record's label
    placement its own record's edits, found by drawing position."""

    inputs = Path(__file__).parent / "test_inputs"
    first, second = inputs / "HmmtDNA.gbk", inputs / "NZ_CP065372.1.gbk"
    edits = (
        FeatureOverride("record-1", _feature_ids(first, "tRNA")[0], label_visibility="on", label_text="FIRST_EDIT"),
        FeatureOverride("record-2", _feature_ids(second, "CDS")[5], label_visibility="on", label_text="SECOND_EDIT"),
    )
    records = (
        RecordInput(source=GenBankInputSource(first), record_key="record-1"),
        RecordInput(source=GenBankInputSource(second), record_key="record-2"),
    )
    output = RenderOutputRequest(output_prefix="record-labels", formats=("svg",))
    request: CircularDiagramRequest | LinearDiagramRequest
    if mode == "circular":
        request = CircularDiagramRequest(
            records=records,
            layout=CircularMultiRecordOptions(record_layout="one_circle"),
            options=CircularDiagramOptions(config_overrides={"labels.circular.scope": "both"}, feature_overrides=edits),
            output=output,
        )
    else:
        request = LinearDiagramRequest(
            records=records, options=LinearDiagramOptions(feature_overrides=edits), output=output
        )
    reply, _ = _render(
        tmp_path, PreparedBiologicalInputCache(), drawing_view(_embedded(build_session_document(request))), request_id=1
    )
    (drawing,) = _drawings(reply)
    assert "FIRST_EDIT" in drawing
    assert "SECOND_EDIT" in drawing


def test_a_stage_key_is_walked_once_and_a_key_that_takes_its_result_reads_its_walk() -> None:
    """The key walk (resource identities, whether a record is taken) runs once
    per key; a key that takes another stage's result reads that key's walk
    instead of walking it again."""

    resource = PreparedResourceIdentity("record-1", "render-resource-1", 3)
    record = ("identity", (prepared_module.RECORD_IDENTITY_TAG, resource))
    inner = prepared_module.RenderStageKey(("render-stage", "inner", (record,)))
    outer = prepared_module.RenderStageKey(("render-stage", "outer", ("identity", ("field", inner, "rows"))))
    assert prepared_module.key_names_record(inner) and inner.facts is not None
    assert not prepared_module.key_names_record(outer)
    assert prepared_module._key_resource_identities(outer) == {resource}
    # Reached outside an identity, a nested key's own record counts, as a plain tuple's would.
    plain = prepared_module.RenderStageKey(("render-stage", "plain", (inner,)))
    assert prepared_module.key_names_record(plain)
    assert prepared_module.key_names_record(("render-stage", "plain", (tuple(inner),)))
    # A kept walk is read, never repeated: a stand-in set shows it.
    marker = PreparedResourceIdentity("marker", "render-resource-2", 1)
    inner.facts = replace(inner.facts, resource_identities=frozenset({marker}))
    assert prepared_module._key_resource_identities(inner) == {marker}
    taker = prepared_module.RenderStageKey(("render-stage", "taker", ("identity", inner)))
    assert prepared_module._key_resource_identities(taker) == {marker}


def test_a_stage_key_that_hits_is_never_walked_and_a_built_one_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Over a Generate and a label edit in one cache, each built stage's key is
    walked once, and a key that hits is not walked: it takes its walk from the
    stored entry, which a later key that takes its result reads, and what it
    takes equals a walk of an equal fresh key."""

    source = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    shown, edited, _hidden = _label_edit_documents("circular", source, _feature_ids(source, "tRNA")[0])
    hits: list[object] = []
    walked: list[object] = []
    lookup, walk = prepared_module.lookup_render_stage, prepared_module._key_facts

    def counted_lookup(transaction, key):
        entry = lookup(transaction, key)
        if entry is not None:
            hits.append(key)
        return entry

    def counted_walk(key):
        if type(key) is prepared_module.RenderStageKey and key.facts is None:
            walked.append(key)
        return walk(key)

    monkeypatch.setattr(prepared_module, "lookup_render_stage", counted_lookup)
    monkeypatch.setattr(prepared_module, "_key_facts", counted_walk)
    cache = PreparedBiologicalInputCache()
    for request_id, document in ((1, shown), (2, edited)):
        hits.clear()
        walked.clear()
        _reply, diagnostics = _render(tmp_path, cache, document, request_id=request_id)
        metrics = _metrics(diagnostics)
        builds = sum(count for name, count in metrics.items() if name.startswith("renderStageBuild:"))
        assert len(walked) == len({id(key) for key in walked}) == builds
        assert not {id(key) for key in hits} & {id(key) for key in walked}
        # What the hit took from the entry is what a walk of an equal key finds.
        for key in hits:
            assert type(key) is prepared_module.RenderStageKey and key.facts is not None
            assert key.facts == walk(prepared_module.RenderStageKey(key)), key[:2]
        assert any(key.facts.names_record for key in hits)
        assert any(key.facts.resource_identities for key in hits)
    assert hits and builds, "the edit hits some stages and builds others"


def _drawings(reply: dict[str, object]) -> list[str]:
    results = reply["results"]
    assert isinstance(results, list)
    return [web_result_svg(result) for result in results]


# The rule rows revision: the rows the page's color, visibility and label rules
# are matched over (catalog_sequences.evaluate_catalog_rules) stay the rows of
# the reply's revision while the request draws the same records.


def _rows_request(
    source: Path,
    *,
    overrides: tuple[FeatureOverride, ...] = (),
    selector: str | None = None,
    region: str | None = None,
    reverse: bool = False,
) -> LinearDiagramRequest:
    return LinearDiagramRequest(
        records=(
            RecordInput(
                source=GenBankInputSource(source),
                selector=parse_record_selector(selector) if selector else None,
                region=parse_region_spec(region) if region else None,
                presentation=RecordPresentation(reverse_complement=reverse),
                record_key="record-1",
            ),
        ),
        options=LinearDiagramOptions(config_overrides={"labels.linear.scope": "all"}, feature_overrides=overrides),
        output=RenderOutputRequest(output_prefix="rule-rows", formats=("svg",)),
    )


def test_the_rule_rows_revision_names_the_rows_rules_are_matched_over(tmp_path: Path) -> None:
    """D-103: a label text edit or a Feature Edits table that changes no record keeps the revision (the
    rows are equal); another record, crop, orientation or source file gives another (the rows differ)."""

    from gbdraw.web_support.catalog_sequences import _rule_rows

    source = tmp_path / "records.gbk"
    other = tmp_path / "other.gbk"
    _write_genbank(source, (_record("rows-a"), _record("rows-b")))
    _write_genbank(other, (_record("rows-a", product="another product"), _record("rows-b")))

    def rows_of(request: LinearDiagramRequest) -> object:
        return _rule_rows(resolve_request_records(request))

    base = _rows_request(source, selector="#1")
    cds, rrna = list(cast("dict[tuple[str, str], object]", rows_of(base)))
    label_text = (FeatureOverride(*cds, label_text="Renamed CDS"),)
    feature_table = (
        FeatureOverride(*cds, label_visibility="on", label_text="Table label"),
        FeatureOverride(*rrna, feature_visibility="off"),
    )
    same = {
        "base": base,
        "label text": _rows_request(source, selector="#1", overrides=label_text),
        "feature edits table": _rows_request(source, selector="#1", overrides=feature_table),
    }
    changed = {
        "record selection": _rows_request(source, selector="#2"),
        "crop": _rows_request(source, region="rows-a:1-300"),
        "orientation": _rows_request(source, selector="#1", reverse=True),
    }
    cache = PreparedBiologicalInputCache()
    revisions: dict[str, object] = {}
    for index, (name, request) in enumerate({**same, **changed}.items(), start=1):
        reply, _ = _render(
            tmp_path, cache, drawing_view(_embedded(build_session_document(request))), request_id=index
        )
        revisions[name] = reply["ruleRowsRevision"]
    other_reply, _ = _render(
        tmp_path, cache, drawing_view(_embedded(build_session_document(_rows_request(other, selector="#1")))),
        request_id=20, token_generation=2,
    )
    revisions["resource"] = other_reply["ruleRowsRevision"]

    assert all(isinstance(revision, str) for revision in revisions.values()), revisions
    assert {revisions[name] for name in same} == {revisions["base"]}
    assert len({revisions["base"], *(revisions[name] for name in (*changed, "resource"))}) == 5
    # The claim the revision makes: equal revisions, equal rows; the changed inputs change the rows.
    assert all(rows_of(request) == rows_of(base) for request in same.values())
    assert all(rows_of(request) != rows_of(base) for request in changed.values())
    assert rows_of(_rows_request(other, selector="#1")) != rows_of(base)


def test_a_render_without_a_prepared_cache_names_no_rule_rows_revision(tmp_path: Path) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("rows-uncached"),))
    reply, _ = _render(tmp_path, None, _document(source), request_id=1)
    assert reply["ruleRowsRevision"] is None


# Document pieces (STEP3B stage S): the reply names every children text and
# carries it only when the page does not hold its revision.


def _content_pieces(reply: dict[str, object]) -> list[dict[str, object]]:
    results = reply["results"]
    assert isinstance(results, list)
    return [
        piece
        for result in results
        for piece in result["document"]["pieces"]
        if piece["kind"] == "content"
    ]


def test_the_reply_document_joins_to_the_drawing_svgwrite_writes(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    drawings: list[object] = []
    original = web_request_render_module.document_parts

    def capture(drawing, **kwargs):  # type: ignore[no-untyped-def]
        drawings.append(drawing)
        return original(drawing, **kwargs)

    monkeypatch.setattr(web_request_render_module, "document_parts", capture)
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("pieces-record"),))
    reply, _ = _render(tmp_path, PreparedBiologicalInputCache(), _document(source, title="Pieces"), request_id=1)

    (result,) = reply["results"]
    (drawing,) = drawings
    assert set(result) == {"name", "document"}
    assert web_result_svg(result) == drawing.tostring()  # type: ignore[attr-defined]
    pieces = _content_pieces(reply)
    assert pieces
    for piece in pieces:
        data = piece["children"].encode("utf-8")
        assert piece["revision"] == hashlib.sha256(data).hexdigest()
        assert piece["bytes"] == len(data)
    assert {piece["kind"] for piece in result["document"]["pieces"]} == {"content", "raw"}


def test_held_revisions_are_named_without_their_text(tmp_path: Path) -> None:
    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("held-record"),))
    cache = PreparedBiologicalInputCache()
    cold, _ = _render(tmp_path, cache, _document(source, title="Held"), request_id=1)
    empty_held, _ = _render(tmp_path, cache, _document(source, title="Held"), request_id=2)
    assert empty_held["results"] == cold["results"]

    revisions = [piece["revision"] for piece in _content_pieces(cold)]
    held = frozenset(revisions[:1])
    partial, _ = _render(tmp_path, cache, _document(source, title="Held"), request_id=3, held_segments=held)
    for cold_piece, piece in zip(_content_pieces(cold), _content_pieces(partial)):
        assert {key: value for key, value in piece.items() if key != "children"} == {
            key: value for key, value in cold_piece.items() if key != "children"
        }
        assert ("children" in piece) == (piece["revision"] not in held)
    assert [partial["results"][0]["document"][key] for key in ("head", "tail")] == [
        cold["results"][0]["document"][key] for key in ("head", "tail")
    ]


def test_a_title_position_change_sends_no_children_text(tmp_path: Path) -> None:
    """Moving the title changes start tags only, so every children text is held."""

    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("moved-title"),))
    cache = PreparedBiologicalInputCache()
    document = _document(source, title="Moved title")
    cold, _ = _render(tmp_path, cache, document, request_id=1)
    held = frozenset(piece["revision"] for piece in _content_pieces(cold))
    moved_document = copy.deepcopy(document)
    output = moved_document["renderRequest"]["diagramOptions"]["output"]
    assert output["plotTitlePosition"] == "top"
    output["plotTitlePosition"] = "bottom"
    moved, _ = _render(tmp_path, cache, moved_document, request_id=2, held_segments=held)

    assert moved["results"][0]["document"] != cold["results"][0]["document"]
    assert _content_pieces(moved)
    assert not [piece for piece in _content_pieces(moved) if "children" in piece]


def _gc_percent_calls(monkeypatch: pytest.MonkeyPatch) -> tuple[list[int], list[int]]:
    """The GC percent calls of the definition, and the bytes counted into count rows (by the parse pass or for
    bases in memory)."""

    import gbdraw.io.record_sequences as record_sequences
    import gbdraw.render.groups.circular.definition as definition_module

    calls: list[int] = []
    counted: list[int] = []
    real = definition_module.calculate_gc_percent
    real_count_rows = record_sequences.count_rows

    def counted_gc_percent(seq: Seq) -> float:
        calls.append(1)
        return real(seq)

    def count_rows(data: bytes, *args: object) -> object:
        counted.append(len(data))
        return real_count_rows(data, *args)  # type: ignore[arg-type]

    monkeypatch.setattr(definition_module, "calculate_gc_percent", counted_gc_percent)
    monkeypatch.setattr(record_sequences, "count_rows", count_rows)
    return calls, counted


def test_a_circular_title_change_counts_no_base_for_the_gc_percent_of_any_record(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Each Generate takes each record's GC percent once (OV-3043), as a sum of the counts the parse pass made: a
    warm Generate counts no base again, and replaced records are counted by their own parse pass."""

    calls, counted = _gc_percent_calls(monkeypatch)
    source = tmp_path / "records.gbk"
    records = (_record("gc-a"), _record("gc-b"), _record("gc-c"))
    records[2].seq = Seq("ATGC" * 180)
    _write_genbank(source, records)
    cache = PreparedBiologicalInputCache()

    cold, _ = _render(tmp_path, cache, _multi_record_document(source, title="Cold"), request_id=1)
    assert len(calls) == len(records)
    assert counted

    warm = _multi_record_document(source, title="Warm")  # building the document parses the source itself
    calls.clear()
    counted.clear()
    retitled, retitled_diagnostics = _render(tmp_path, cache, warm, request_id=2)
    assert len(calls) == len(records)
    assert counted == []
    assert _metrics(retitled_diagnostics).get("renderStageUncacheableCount", 0) == 0
    assert retitled["featureCatalog"] == cold["featureCatalog"]

    # Replaced records are other records: each is parsed and counted again.
    calls.clear()
    replaced, _ = _render(tmp_path, cache, warm, request_id=3, token_generation=2)
    assert len(calls) == len(records)
    assert sum(counted) >= sum(len(record.seq) for record in records)
    assert replaced["results"] == retitled["results"]


def test_a_single_record_title_change_counts_no_base_for_the_gc_percent(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    calls, counted = _gc_percent_calls(monkeypatch)
    source = tmp_path / "record.gbk"
    _write_genbank(source, (_record("gc-single"),))
    cache = PreparedBiologicalInputCache()
    _render(tmp_path, cache, _document(source, title="Cold"), request_id=1)
    assert len(calls) == 1

    warm = _document(source, title="Warm")  # building the document parses the source itself
    calls.clear()
    counted.clear()
    _warm, diagnostics = _render(tmp_path, cache, warm, request_id=2)
    assert len(calls) == 1
    assert counted == []
    assert _metrics(diagnostics).get("renderStageUncacheableCount", 0) == 0


def test_a_region_crop_title_change_reads_no_edge_row_for_the_gc_percent(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """A warm Generate of a region crop reads no base for its GC percent: the prepared cache keeps the crop's view,
    and the view keeps the counts its edge rows gave (F1: a warm Generate read both edge rows from the file again)."""

    import gbdraw.io.record_sequences as record_sequences

    calls, counted = _gc_percent_calls(monkeypatch)
    edge_reads: list[int] = []
    real_row_bases = record_sequences._SequenceTable.row_bases

    def row_bases(self: object, row: int, size: int) -> bytes:
        edge_reads.append(row)
        return real_row_bases(self, row, size)  # type: ignore[arg-type]

    monkeypatch.setattr(record_sequences._SequenceTable, "row_bases", row_bases)
    source = tmp_path / "record.gbk"
    record = _record("gc-crop")
    record.seq = Seq("ATGCGGCATT" * 4_000)
    _write_genbank(source, (record,))
    cache = PreparedBiologicalInputCache()
    _render(tmp_path, cache, _document(source, title="Cold", region="1234-31111"), request_id=1)
    assert len(calls) == 1
    assert edge_reads  # the crop's edges fall inside rows

    warm = _document(source, title="Warm", region="1234-31111")  # building the document parses the source itself
    calls.clear()
    counted.clear()
    edge_reads.clear()
    _warm, diagnostics = _render(tmp_path, cache, warm, request_id=2)
    assert len(calls) == 1
    assert counted == []
    assert edge_reads == []
    assert _metrics(diagnostics).get("renderStageUncacheableCount", 0) == 0


def test_a_feature_stamp_has_one_entry_per_named_field() -> None:
    feature = SeqFeature(FeatureLocation(1, 9, strand=1), type="gene", qualifiers={"locus_tag": ["a"]})
    assert len(prepared_module._feature_hash_bytes(feature)) == 8 * len(prepared_module._FEATURE_STAMP_FIELDS)


def test_a_feature_hash_reads_a_qualifier_dict_without_its_sorted_stamp(monkeypatch: pytest.MonkeyPatch) -> None:
    """OV-2087: a dict of str keys (every GenBank qualifier mapping) hashes pair by pair, in any key order."""

    feature = SeqFeature(
        FeatureLocation(1, 9, strand=1), type="CDS", qualifiers={"locus_tag": ["a"], "product": ["p"], "pseudo": ""}
    )
    before = prepared_module._feature_field_hashes([feature], {})
    feature.qualifiers["locus_tag"] = feature.qualifiers.pop("locus_tag")

    def sorted_stamp(value: object) -> object:
        pytest.fail("a qualifier dict of str keys built its sorted stamp")

    monkeypatch.setattr(prepared_module, "_shallow_value_stamp", sorted_stamp)
    # As the sorted stamp, the hash does not see the key order.
    assert prepared_module._feature_field_hashes([feature], {}) == before
    feature.qualifiers["product"].append("q")
    assert prepared_module._feature_field_hashes([feature], {})[-8:] != before[-8:]


def test_a_web_render_hashes_each_source_feature_at_most_twice_and_a_warm_one_never(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Source hashes are computed when the source loads and read back after (L1-03).

    The interactive context also hashes each feature once in its drawn frame;
    no render builds a source catalog entry, and a warm Generate hashes nothing.
    """
    import types

    import gbdraw.features.ids as ids_module
    from gbdraw.features.source import SourceFeatureIdentity

    counts = {"md5": 0, "entries": 0}

    def md5(data: bytes) -> object:
        counts["md5"] += 1
        return hashlib.md5(data)

    monkeypatch.setattr(ids_module, "hashlib", types.SimpleNamespace(md5=md5))
    init = SourceFeatureIdentity.__init__

    def counted_init(self: SourceFeatureIdentity, *args: object, **kwargs: object) -> None:
        counts["entries"] += 1
        init(self, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(SourceFeatureIdentity, "__init__", counted_init)
    record = _record("hash-once")
    source = tmp_path / "records.gbk"
    _write_genbank(source, (record,))
    cache = PreparedBiologicalInputCache()
    document = _document(source)  # Writing the Session plans the request once.
    counts["md5"] = 0
    _cold, cold_diagnostics = _render(tmp_path, cache, document, request_id=1)
    assert 0 < counts["md5"] <= 2 * len(record.features)
    assert counts["entries"] == 0
    counts["md5"] = 0
    _warm, warm_diagnostics = _render(tmp_path, cache, document, request_id=2)
    assert counts == {"md5": 0, "entries": 0}
    for diagnostics in (cold_diagnostics, warm_diagnostics):
        metrics = _metrics(diagnostics)
        assert metrics["preparedInputCacheMutationViolationCount"] == 0
        assert metrics.get("renderStageUncacheableCount", 0) == 0
        assert metrics.get("renderStageUndeclaredReadCount", 0) == 0


# The catalog is kept while what it reads is unchanged: a change that rebuilds
# a content without changing a catalog read (ids and fills) keeps the
# ``catalog_item`` build, so the page keeps the catalog it holds, and that
# catalog equals an empty cache's. A changed read still sends the catalog.


def _catalog_bytes(reply: dict[str, object]) -> str:
    return json.dumps(reply["featureCatalog"], ensure_ascii=False, separators=(",", ":"))


def _assert_the_held_catalog_is_kept(
    reply: dict[str, object],
    diagnostics: dict[str, object],
    *,
    held: dict[str, object],
    fresh: dict[str, object],
) -> None:
    """The reply keeps the held catalog, which equals an empty cache's catalog."""

    assert reply["featureCatalog"] is None
    assert reply["featureCatalogRevision"] == held["featureCatalogRevision"]
    metrics = _metrics(diagnostics)
    assert metrics["renderStageHit:catalog_item"] == 1
    assert "renderStageBuild:catalog_item" not in metrics
    assert _catalog_bytes(held) == _catalog_bytes(fresh)


def _comparison_document(
    sources: tuple[Path, Path, Path],
    *,
    overrides: dict[str, object],
    record_gap_px: float = 24.0,
) -> dict[str, object]:
    """Three Linear records, the second and third in one row, one comparison from the first to the second."""

    from gbdraw.api import LinearComparison, LinearMultiRecordOptions
    from gbdraw.io.comparisons import COMPARISON_COLUMNS

    hits = pd.DataFrame(
        [["kept-a", "kept-b", 99.0, 150, 0, 0, 31, 180, 31, 180, 1e-50, 300.0]],
        columns=COMPARISON_COLUMNS,
    )
    request = LinearDiagramRequest(
        records=tuple(
            RecordInput(source=GenBankInputSource(source), record_key=f"record-{index}")
            for index, source in enumerate(sources, start=1)
        ),
        options=LinearDiagramOptions(
            linear_comparisons=(LinearComparison(0, 1, hits),), config_overrides=overrides
        ),
        layout=LinearMultiRecordOptions(
            record_gap_px=record_gap_px, multi_record_positions=("#1@1", "#2@2", "#3@2")
        ),
        output=RenderOutputRequest(output_prefix="catalog-kept", formats=("svg",)),
    )
    return drawing_view(_embedded(build_session_document(request)))


def test_a_change_that_keeps_every_catalog_read_keeps_the_catalog_build(tmp_path: Path) -> None:
    """A feature stroke, a comparison height and a record gap rebuild contents, never a catalog read."""

    sources = (tmp_path / "a.gbk", tmp_path / "b.gbk", tmp_path / "c.gbk")
    for source, record_id in zip(sources, ("kept-a", "kept-b", "kept-c")):
        _write_genbank(source, (_record(record_id),))
    cache = PreparedBiologicalInputCache()
    held, _ = _render(tmp_path, cache, _comparison_document(sources, overrides={}), request_id=1)
    assert held["featureCatalog"] is not None
    steps: tuple[tuple[str, dict[str, object], float, str], ...] = (
        ("stroke", {"objects.features.block_stroke_width.short": 4.0}, 24.0, "record_content"),
        (
            "comparison height",
            {"objects.features.block_stroke_width.short": 4.0, "canvas.linear.comparison_height": 90},
            24.0,
            "comparison_content",
        ),
        (
            "record gap",
            {"objects.features.block_stroke_width.short": 4.0, "canvas.linear.comparison_height": 90},
            80.0,
            "comparison_content",
        ),
    )
    previous = held
    for index, (name, overrides, gap, rebuilt) in enumerate(steps, start=2):
        document = _comparison_document(sources, overrides=overrides, record_gap_px=gap)
        reply, diagnostics = _render(
            tmp_path, cache, document, request_id=index, held_revision=str(held["featureCatalogRevision"])
        )
        fresh, _ = _render(tmp_path, PreparedBiologicalInputCache(), document, request_id=10 + index)
        assert reply["results"] != previous["results"], name
        assert _metrics(diagnostics)[f"renderStageBuild:{rebuilt}"] >= 1, name
        _assert_the_held_catalog_is_kept(reply, diagnostics, held=held, fresh=fresh)
        previous = reply


def _merged_record_document(source: Path, *, radius: int) -> dict[str, object]:
    request = CircularDiagramRequest(
        records=(
            RecordInput(
                source=GenBankInputSource(source), record_key="records-1", cardinality=RecordCardinality.ALL
            ),
        ),
        options=CircularDiagramOptions(config_overrides={"canvas.circular.radius": radius}),
        output=RenderOutputRequest(output_prefix="catalog-kept-merged", formats=("svg",)),
    )
    return drawing_view(_embedded(build_session_document(request)))


def test_a_circular_radius_change_keeps_the_merged_record_catalog_build(tmp_path: Path) -> None:
    """A radius change rebuilds every merged Multi-Record Circular record, not what the catalog reads."""

    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("merged-a"), _record("merged-b")))
    cache = PreparedBiologicalInputCache()
    held, _ = _render(tmp_path, cache, _merged_record_document(source, radius=390), request_id=1)
    document = _merged_record_document(source, radius=300)
    reply, diagnostics = _render(
        tmp_path, cache, document, request_id=2, held_revision=str(held["featureCatalogRevision"])
    )
    fresh, _ = _render(tmp_path, PreparedBiologicalInputCache(), document, request_id=3)

    assert reply["results"] != held["results"]
    assert _metrics(diagnostics)["renderStageBuild:record_merge"] == 2
    _assert_the_held_catalog_is_kept(reply, diagnostics, held=held, fresh=fresh)


def _styled_annotations(fill: str) -> AnnotationOptions:
    from gbdraw.annotations.models import RegionAnnotationStyle

    return AnnotationOptions(
        sets=(
            AnnotationSet(
                "regions",
                (
                    RegionAnnotation(
                        "focus",
                        CoordinateSpan(None, 20, 80),
                        label="Focus",
                        mark="band",
                        style=RegionAnnotationStyle(fill=fill),
                    ),
                ),
            ),
        )
    )


def test_an_annotation_style_change_keeps_the_interactive_context_and_the_catalog(tmp_path: Path) -> None:
    """The context reads no annotation style: a fill change rebuilds only what draws it."""

    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("styled-annotation"),))
    cache = PreparedBiologicalInputCache()
    held, _ = _render(tmp_path, cache, _document(source, annotations=_styled_annotations("#ff0000")), request_id=1)
    document = _document(source, annotations=_styled_annotations("#00ff00"))
    reply, diagnostics = _render(
        tmp_path, cache, document, request_id=2, held_revision=str(held["featureCatalogRevision"])
    )
    fresh, _ = _render(tmp_path, PreparedBiologicalInputCache(), document, request_id=3)

    assert reply["results"] != held["results"]
    metrics = _metrics(diagnostics)
    assert metrics["renderStageHit:interactive_context"] == 1
    assert "renderStageBuild:interactive_context" not in metrics
    assert "renderStageBuild:catalog_normalization" not in metrics
    _assert_the_held_catalog_is_kept(reply, diagnostics, held=held, fresh=fresh)


def test_a_feature_fill_change_sends_the_catalog(tmp_path: Path) -> None:
    """A changed read (the drawn feature fill) sends the catalog, equal to an empty cache's."""

    from gbdraw.api import ColorOptions

    def document(palette: str) -> dict[str, object]:
        request = LinearDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(source), record_key="record-1"),),
            options=LinearDiagramOptions(colors=ColorOptions(default_colors_palette=palette)),
            output=RenderOutputRequest(output_prefix="catalog-fill", formats=("svg",)),
        )
        return drawing_view(_embedded(build_session_document(request)))

    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("fill-change"),))
    cache = PreparedBiologicalInputCache()
    held, _ = _render(tmp_path, cache, document("default"), request_id=1)
    reply, diagnostics = _render(
        tmp_path, cache, document("mint"), request_id=2, held_revision=str(held["featureCatalogRevision"])
    )
    fresh, _ = _render(tmp_path, PreparedBiologicalInputCache(), document("mint"), request_id=3)

    assert _metrics(diagnostics)["renderStageBuild:catalog_item"] == 1
    assert reply["featureCatalogRevision"] not in (None, held["featureCatalogRevision"])
    assert reply["featureCatalog"] is not None
    assert reply["featureCatalog"] != held["featureCatalog"]
    assert _catalog_bytes(reply) == _catalog_bytes(fresh)


def _metadata_annotations(metadata: dict[str, str]) -> AnnotationOptions:
    return AnnotationOptions(
        sets=(
            AnnotationSet(
                "regions",
                (RegionAnnotation("focus", CoordinateSpan(None, 20, 80), label="Focus", metadata=metadata),),
            ),
        )
    )


def test_an_annotation_metadata_order_change_rebuilds_the_context_and_sends_the_catalog(tmp_path: Path) -> None:
    """OV-1346: the context payload keeps the metadata key order, so another order is another context."""

    source = tmp_path / "records.gbk"
    _write_genbank(source, (_record("metadata-order"),))
    cache = PreparedBiologicalInputCache()
    held, _ = _render(
        tmp_path, cache, _document(source, annotations=_metadata_annotations({"a": "2", "b": "1"})), request_id=1
    )
    document = _document(source, annotations=_metadata_annotations({"b": "1", "a": "2"}))
    reply, diagnostics = _render(
        tmp_path, cache, document, request_id=2, held_revision=str(held["featureCatalogRevision"])
    )
    fresh, _ = _render(tmp_path, PreparedBiologicalInputCache(), document, request_id=3)

    assert _catalog_bytes(fresh) != _catalog_bytes(held)
    assert _metrics(diagnostics)["renderStageBuild:interactive_context"] == 1
    assert reply["featureCatalog"] is not None
    assert _catalog_bytes(reply) == _catalog_bytes(fresh)


# Depth part 1 (OV-1226..OV-1228): in the Worker, the decoded layer owns a
# Depth file's parsed table, one per resource identity, shared read-only by
# every record; each record selects its rows without copying the table.

_DEPTH_RESOURCE = "depth-tracks-1-source"
# Two records with no crop and no reverse complement.
_PLAIN_PRESENTATIONS: tuple[tuple[str | None, bool], ...] = ((None, False), (None, False))


def _depth_documents(
    tmp_path: Path,
    presentations: tuple[tuple[str | None, bool], ...] = _PLAIN_PRESENTATIONS,
) -> tuple[dict[str, object], dict[str, object]]:
    """A Circular document of one record per (region, reverse) with Show Depth on, and the request the page sends with it off.

    One Depth file holds the rows of every record.
    """

    inputs = []
    rows = []
    for index, (region, reverse) in enumerate(presentations, start=1):
        record_id = f"record-{index}"
        source = tmp_path / f"depth-source-{index}.gb"
        _write_genbank(source, (_record(record_id),))
        inputs.append(
            RecordInput(
                source=GenBankInputSource(source),
                region=parse_region_spec(region) if region else None,
                presentation=RecordPresentation(reverse_complement=reverse),
                record_key=record_id,
            )
        )
        rows += [f"{record_id}\t{position}\t{(position * index) % 17}\n" for position in range(1, 721)]
    depth_path = tmp_path / "depth.tsv"
    depth_path.write_text("".join(rows), encoding="utf-8")
    request = CircularDiagramRequest(
        records=tuple(inputs),
        options=CircularDiagramOptions(
            depth_tracks=(DepthTrackInput(source=str(depth_path), label="Depth"),),
        ),
        output=RenderOutputRequest(output_prefix="prepared-depth", formats=("svg",)),
    )
    shown = drawing_view(_embedded(build_session_document(request)))
    assert _DEPTH_RESOURCE in shown["resources"]
    hidden = copy.deepcopy(shown)
    del hidden["resources"][_DEPTH_RESOURCE]
    del hidden["renderRequest"]["diagramOptions"]["depthTracks"]
    return shown, hidden


def _depth_entries(cache: PreparedBiologicalInputCache) -> list[object]:
    return [
        entry.value
        for key, entry in cache._layers["decoded"].items()
        if any(identity.resource_id == _DEPTH_RESOURCE for identity in entry.resource_identities)
    ]


def test_worker_depth_table_skips_the_process_cache(
    tmp_path: Path, request: pytest.FixtureRequest
) -> None:
    clear_depth_tsv_cache()
    request.addfinalizer(clear_depth_tsv_cache)
    shown, hidden = _depth_documents(tmp_path)
    cache = PreparedBiologicalInputCache()

    _render(tmp_path, cache, shown, request_id=1)
    _render(tmp_path, cache, hidden, request_id=2)
    # The page sends the file again under a new token after a hide.
    _render(tmp_path, cache, shown, request_id=3, token_numbers={_DEPTH_RESOURCE: 900})

    info = _read_depth_tsv_cached.cache_info()
    assert (info.currsize, info.misses) == (0, 0)
    assert len(_depth_entries(cache)) == 1


def test_hiding_depth_releases_its_parsed_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, request: pytest.FixtureRequest
) -> None:
    import gc
    import weakref

    clear_depth_tsv_cache()
    request.addfinalizer(clear_depth_tsv_cache)
    parsed: list[weakref.ref[DepthCoverage]] = []
    real_parse = depth_module._parse_depth_file

    def recording_parse(resolved_path: str, file_format: DepthFileFormat = "auto") -> DepthCoverage:
        coverage = real_parse(resolved_path, file_format)
        parsed.append(weakref.ref(coverage))
        return coverage

    monkeypatch.setattr(depth_module, "_parse_depth_file", recording_parse)
    shown, hidden = _depth_documents(tmp_path)
    cache = PreparedBiologicalInputCache()

    _render(tmp_path, cache, shown, request_id=1)
    assert len(parsed) == 1 and parsed[0]() is not None
    _render(tmp_path, cache, hidden, request_id=2)
    gc.collect()

    assert parsed[0]() is None


def test_a_shown_depth_render_copies_no_depth_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, request: pytest.FixtureRequest
) -> None:
    """The first render parses once and copies nothing; a repeat neither parses nor copies.

    Before, the first render copied the table once from the process cache and
    once more for each record (OV-1227, OV-1228), and a repeat copied it again.
    """

    clear_depth_tsv_cache()
    request.addfinalizer(clear_depth_tsv_cache)
    shown, _hidden = _depth_documents(tmp_path)
    cache = PreparedBiologicalInputCache()
    counts = {"parse": 0, "copy": 0}
    real_read_csv = depth_module.pd.read_csv
    real_copy = pd.DataFrame.copy

    def counting_read_csv(*args: object, **kwargs: object) -> pd.DataFrame:
        counts["parse"] += 1
        return real_read_csv(*args, **kwargs)

    def counting_copy(self: pd.DataFrame, *args: object, **kwargs: object) -> pd.DataFrame:
        if len(self) > 1 and list(self.columns) == DEPTH_COLUMNS:
            counts["copy"] += 1
        return real_copy(self, *args, **kwargs)

    monkeypatch.setattr(depth_module.pd, "read_csv", counting_read_csv)
    monkeypatch.setattr(pd.DataFrame, "copy", counting_copy)

    _render(tmp_path, cache, shown, request_id=1)
    assert counts == {"parse": 1, "copy": 0}
    _render(tmp_path, cache, shown, request_id=2)
    assert counts == {"parse": 1, "copy": 0}


def test_the_shared_depth_table_is_unchanged_by_the_renders_that_select_from_it(tmp_path: Path) -> None:
    """A crop and a reverse complement read the one parsed file; it stays equal to a fresh parse."""

    from gbdraw.analysis.depth import parse_depth_tsv

    plain, _hidden = _depth_documents(tmp_path)
    cache = PreparedBiologicalInputCache()
    depth_token = {_DEPTH_RESOURCE: 900}
    _render(tmp_path, cache, plain, request_id=1, token_numbers=depth_token)
    [table] = _depth_entries(cache)
    # The Session holds each cropped record's own GenBank bytes; the Depth file is the same resource.
    transformed, _hidden = _depth_documents(tmp_path, (("101-600", True), ("201-500", False)))

    _, diagnostics = _render(
        tmp_path, cache, transformed, request_id=2, token_generation=2, token_numbers=depth_token
    )

    metrics = _metrics(diagnostics)
    assert metrics["renderStageBuild:depth_frame"] == 2
    assert _depth_entries(cache) == [table]
    assert isinstance(table, DepthCoverage)
    fresh = parse_depth_tsv(str(tmp_path / "depth.tsv"))
    assert list(table.depths) == list(fresh.depths)
    for name, depths in fresh.depths.items():
        assert table.depths[name].dtype == depths.dtype
        assert np.array_equal(table.depths[name], depths)


# The Depth file's token in the held-resource tests; the GenBank files keep theirs.
_HELD_DEPTH = {_DEPTH_RESOURCE: 900}
_HELD_DEPTH_TOKEN = _token(900)
# The Depth stages whose keys name the file. ``depth_track_config`` (style, window and
# step) names none, so it is no held entry; it builds once per style on the show.
_DEPTH_STAGES = ("depth_frame", "depth_content")


def _drawing_retention(
    drawing: str = "circular",
    *,
    retained: tuple[str, ...] = (),
    held: tuple[str, ...] = (),
) -> dict[str, object]:
    """The retention the Worker sends: ``held`` are the drawing's hidden files, also retained."""

    return {"drawing": drawing, "resourceTokens": list(retained + held), "heldTokens": list(held)}


def _depth_parse_counter(monkeypatch: pytest.MonkeyPatch) -> dict[str, int]:
    counts = {"parse": 0}
    real_parse = depth_module._parse_depth_file

    def counting_parse(resolved_path: str, file_format: DepthFileFormat = "auto") -> DepthCoverage:
        counts["parse"] += 1
        return real_parse(resolved_path, file_format)

    monkeypatch.setattr(depth_module, "_parse_depth_file", counting_parse)
    return counts


def _entries_naming(cache: PreparedBiologicalInputCache, token: str) -> set[tuple[str, object]]:
    return {
        (layer, key)
        for layer, entries in cache._layers.items()
        for key, entry in entries.items()
        if any(identity.cache_token == token for identity in entry.resource_identities)
    }


def _svg(reply: dict[str, object]) -> str:
    (result,) = reply["results"]
    return web_result_svg(result)


def _with_block_stroke(document: dict[str, object]) -> dict[str, object]:
    edited = copy.deepcopy(document)
    edited["renderRequest"]["diagramOptions"]["configOverrides"]["objects.features.block_stroke_width.short"] = 1.0
    return edited


def test_a_held_depth_resource_keeps_its_table_and_stages_across_a_hidden_render(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, request: pytest.FixtureRequest
) -> None:
    """Show Depth after a hide reuses the parsed table and every Depth stage of the last show."""

    clear_depth_tsv_cache()
    request.addfinalizer(clear_depth_tsv_cache)
    counts = _depth_parse_counter(monkeypatch)
    shown, hidden = _depth_documents(tmp_path)
    cache = PreparedBiologicalInputCache()

    first, _ = _render(tmp_path, cache, shown, request_id=1, token_numbers=_HELD_DEPTH, retention=_drawing_retention())
    _render(tmp_path, cache, hidden, request_id=2, retention=_drawing_retention(held=(_HELD_DEPTH_TOKEN,)))
    again, diagnostics = _render(
        tmp_path, cache, shown, request_id=3, token_numbers=_HELD_DEPTH, retention=_drawing_retention()
    )

    metrics = _metrics(diagnostics)
    assert counts["parse"] == 1
    assert {stage: metrics.get(f"renderStageBuild:{stage}", 0) for stage in _DEPTH_STAGES} == dict.fromkeys(
        _DEPTH_STAGES, 0
    )
    assert metrics["renderStageHit:depth_frame"] == 2
    assert _svg(again) == _svg(first)


def test_show_depth_after_a_hidden_edit_matches_a_fresh_generate(
    tmp_path: Path, request: pytest.FixtureRequest
) -> None:
    clear_depth_tsv_cache()
    request.addfinalizer(clear_depth_tsv_cache)
    shown, hidden = _depth_documents(tmp_path)
    cache = PreparedBiologicalInputCache()
    held = _drawing_retention(held=(_HELD_DEPTH_TOKEN,))

    _render(tmp_path, cache, shown, request_id=1, token_numbers=_HELD_DEPTH, retention=_drawing_retention())
    _render(tmp_path, cache, hidden, request_id=2, retention=held)
    _render(tmp_path, cache, _with_block_stroke(hidden), request_id=3, retention=held)
    reply, diagnostics = _render(
        tmp_path, cache, _with_block_stroke(shown), request_id=4, token_numbers=_HELD_DEPTH,
        retention=_drawing_retention(),
    )
    fresh, _ = _render(
        tmp_path, PreparedBiologicalInputCache(), _with_block_stroke(shown), request_id=5,
        token_numbers=_HELD_DEPTH, retention=_drawing_retention(),
    )

    assert _metrics(diagnostics).get("renderStageBuild:depth_frame", 0) == 0
    assert hashlib.sha256(_svg(reply).encode()).hexdigest() == hashlib.sha256(_svg(fresh).encode()).hexdigest()
    assert _catalog_bytes(reply) == _catalog_bytes(fresh)


def test_a_format_change_reads_the_depth_file_in_the_new_format_in_one_page(
    tmp_path: Path, request: pytest.FixtureRequest
) -> None:
    """Format Auto, then BED, then Auto again in one page draws what three fresh Generates draw (review r6a M-1).

    One file read in two formats is two decoded values; a stage that takes one is not a hit for the other. A Generate
    with the Format unchanged still reuses every ``depth_frame`` of the last.
    """

    clear_depth_tsv_cache()
    request.addfinalizer(clear_depth_tsv_cache)
    source = tmp_path / "record.gb"
    _write_genbank(source, (_record("record-1"),))
    # Three columns: Auto reads them as position and depth, BED as intervals; the name says neither.
    depth = tmp_path / "depth.txt"
    depth.write_text("".join(f"record-1\t{start}\t{start + 60}\n" for start in range(20, 660, 20)), encoding="utf-8")
    auto = drawing_view(_embedded(build_session_document(CircularDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(source), record_key="record-1"),),
        options=CircularDiagramOptions(depth_tracks=(DepthTrackInput(source=str(depth), label="Depth"),)),
        output=RenderOutputRequest(output_prefix="depth-format", formats=("svg",)),
    ))))
    bed = copy.deepcopy(auto)
    bed["renderRequest"]["diagramOptions"]["depthTracks"][0]["format"] = "bed"
    cache = PreparedBiologicalInputCache()

    in_page = [_svg(_render(tmp_path, cache, document, request_id=index)[0])
               for index, document in enumerate((auto, bed, auto), start=1)]
    fresh = [_svg(_render(tmp_path, None, document, request_id=index)[0])
             for index, document in enumerate((auto, bed, auto), start=4)]
    _, unchanged = _render(tmp_path, cache, auto, request_id=7)

    assert fresh[0] != fresh[1]
    assert in_page == fresh
    metrics = _metrics(unchanged)
    assert (metrics.get("renderStageBuild:depth_frame", 0), metrics["renderStageHit:depth_frame"]) == (0, 1)


def test_held_entries_are_bounded_by_the_last_render_that_used_them(tmp_path: Path) -> None:
    shown, hidden = _depth_documents(tmp_path)
    cache = PreparedBiologicalInputCache()
    held = _drawing_retention(held=(_HELD_DEPTH_TOKEN,))
    shown_entries: list[set[tuple[str, object]]] = []
    hidden_entries: list[set[tuple[str, object]]] = []
    retained_bytes: dict[str, list[int]] = {"shown": [], "hidden": []}

    request_id = 0
    for _cycle in range(4):
        request_id += 1
        _, diagnostics = _render(
            tmp_path, cache, shown, request_id=request_id, token_numbers=_HELD_DEPTH, retention=_drawing_retention()
        )
        shown_entries.append(_entries_naming(cache, _HELD_DEPTH_TOKEN))
        retained_bytes["shown"].append(_metrics(diagnostics)["preparedInputCacheRetainedBytes"])
        request_id += 1
        _, diagnostics = _render(tmp_path, cache, hidden, request_id=request_id, retention=held)
        hidden_entries.append(_entries_naming(cache, _HELD_DEPTH_TOKEN))
        retained_bytes["hidden"].append(_metrics(diagnostics)["preparedInputCacheRetainedBytes"])
    _render(tmp_path, cache, _with_block_stroke(hidden), request_id=request_id + 1, retention=held)

    assert shown_entries[0]
    # Every entry naming the file is one the last show used, and each later cycle holds the same ones.
    assert shown_entries == [shown_entries[0]] * 4
    assert hidden_entries == [shown_entries[0]] * 4
    assert _entries_naming(cache, _HELD_DEPTH_TOKEN) == shown_entries[0]
    assert len(set(retained_bytes["shown"])) == 1
    assert len(set(retained_bytes["hidden"])) == 1


def test_dropping_a_held_token_releases_its_entries(tmp_path: Path) -> None:
    shown, hidden = _depth_documents(tmp_path)
    cache = PreparedBiologicalInputCache()
    _render(tmp_path, cache, shown, request_id=1, token_numbers=_HELD_DEPTH, retention=_drawing_retention())
    _render(tmp_path, cache, hidden, request_id=2, retention=_drawing_retention(held=(_HELD_DEPTH_TOKEN,)))
    assert _entries_naming(cache, _HELD_DEPTH_TOKEN)

    _, diagnostics = _render(tmp_path, cache, hidden, request_id=3, retention=_drawing_retention())
    _, fresh = _render(tmp_path, PreparedBiologicalInputCache(), hidden, request_id=4, retention=_drawing_retention())

    assert _entries_naming(cache, _HELD_DEPTH_TOKEN) == set()
    assert (
        _metrics(diagnostics)["preparedInputCacheRetainedBytes"]
        == _metrics(fresh)["preparedInputCacheRetainedBytes"]
    )


@pytest.mark.parametrize(
    "retention",
    [
        {"drawing": "circular", "resourceTokens": [], "heldTokens": [_HELD_DEPTH_TOKEN]},
        {"drawing": "circular", "resourceTokens": [_HELD_DEPTH_TOKEN], "heldTokens": _HELD_DEPTH_TOKEN},
        {"drawing": "circular", "resourceTokens": [_HELD_DEPTH_TOKEN], "heldTokens": [[_HELD_DEPTH_TOKEN]]},
        {"drawing": "circular", "resourceTokens": [_HELD_DEPTH_TOKEN]},
    ],
)
def test_a_held_token_outside_the_retained_set_is_rejected(
    tmp_path: Path,
    retention: dict[str, object],
) -> None:
    _shown, hidden = _depth_documents(tmp_path)
    with pytest.raises(ValidationError, match="retention"):
        _render(tmp_path, PreparedBiologicalInputCache(), hidden, request_id=1, retention=retention)


def test_another_drawings_render_releases_held_tables_and_stages(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, request: pytest.FixtureRequest
) -> None:
    """Held entries are the rendering drawing's: another drawing's render keeps the file's bytes only."""

    clear_depth_tsv_cache()
    request.addfinalizer(clear_depth_tsv_cache)
    counts = _depth_parse_counter(monkeypatch)
    shown, hidden = _depth_documents(tmp_path)
    other = tmp_path / "other.gbk"
    _write_genbank(other, (_record("other-record"),))
    cache = PreparedBiologicalInputCache()
    circular_tokens = (_token(101), _token(102))

    _render(tmp_path, cache, shown, request_id=1, token_numbers=_HELD_DEPTH, retention=_drawing_retention())
    _render(tmp_path, cache, hidden, request_id=2, retention=_drawing_retention(held=(_HELD_DEPTH_TOKEN,)))
    # The page retains the circular drawing's files and its held Depth file for the other drawing's render.
    _render(
        tmp_path, cache, _document(other), request_id=3, token_generation=2,
        retention=_drawing_retention("linear", retained=circular_tokens + (_HELD_DEPTH_TOKEN,)),
    )

    assert _entries_naming(cache, _HELD_DEPTH_TOKEN) == set()
    _, diagnostics = _render(
        tmp_path, cache, shown, request_id=4, token_numbers=_HELD_DEPTH,
        retention=_drawing_retention(retained=(_token(201),)),
    )
    assert counts["parse"] == 2
    assert _metrics(diagnostics)["renderStageBuild:depth_frame"] == 2
