from __future__ import annotations

import base64
import copy
from collections import Counter
from collections.abc import Callable
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import shlex
import subprocess
import sys
from typing import Any
import zipfile
from xml.etree import ElementTree as ET

import pytest
import gbdraw.web_support.feature_catalog as feature_catalog_module
from gbdraw.exceptions import ValidationError
from gbdraw.features.ids import compute_feature_hash_from_parts
from gbdraw.session_io import (
    CURRENT_FEATURE_CATALOG_SCHEMA,
    CURRENT_SESSION_VERSION,
    LOSAT_DERIVED_CACHE_SCHEMA,
    NUCLEOTIDE_LOSAT_CACHE_SCHEMA,
    PROTEIN_IDENTITY_MANIFEST_SCHEMA,
    PROTEIN_LOSAT_CACHE_SCHEMA,
    load_session,
)
from gbdraw.session_request_codec import CANONICAL_REQUEST_SCHEMA
from tests.utils.session_files import read_session_payload
from tests.utils.session_drawing_view import drawing_view, drawings_document_of_view, session_view
import tools.prepare_interactive_gallery_assets as gallery_assets_module
import tools.refresh_gallery_sessions as refresh_gallery_sessions_module
from tools.prepare_interactive_gallery_assets import (
    DECODED_METADATA_HARD_LIMIT,
    DECODED_METADATA_REGRESSION_CEILING,
    EXAMPLES,
    INTERACTIVE_SVG_HARD_LIMIT,
    _catalog_location_parts,
    _catalog_nucleotide_sequence,
    _interactive_svg_measurements,
    _migrate_legacy_multipart_feature_ids,
    _session_interactive_context,
    _session_result_svg,
    _validate_interactive_svg_size,
    _validate_interactive_orthogroup_payload,
    _validate_catalog_feature_ids,
    _validate_source_feature_ids,
)
from tools.refresh_gallery_sessions import (
    TEST_INPUT_SESSION_FILES,
    TEST_INPUT_SESSION_ROOT,
    VIBRIO_EXPANDED_HARD_LIMIT,
    VIBRIO_EXPANDED_REGRESSION_CEILING,
    VIBRIO_EXPECTED_RAW_PAIRS,
    VIBRIO_FILE_HARD_LIMIT,
    VIBRIO_FILE_REGRESSION_CEILING,
    VIBRIO_RAW_ENTRY_COUNT,
    _gallery_file_transaction,
    _public_gallery_session_files,
    _refresh_one_session,
    _reopen_for_publication,
    _refresh_session_paths,
    _session_artifact_measurements,
    _session_path,
    _validate_current_session_catalog_structure,
    _validate_gallery_session_inventory,
    _validate_staged_gallery_session as _validate_staged_gallery_session_49,
    stored_protein_result_differences,
)


pytestmark = pytest.mark.gallery

BUNDLED_REQUEST_SCHEMAS = frozenset({CANONICAL_REQUEST_SCHEMA})
BUNDLED_SESSION_VERSIONS = frozenset({CURRENT_SESSION_VERSION})


def test_default_refresh_inventory_covers_gallery_and_test_input_sessions() -> None:
    paths = _refresh_session_paths(None)

    assert len(paths) == 15
    assert len(_public_gallery_session_files()) == 14
    assert len(TEST_INPUT_SESSION_FILES) == 1
    assert {path.name for path in paths} >= set(TEST_INPUT_SESSION_FILES)


def test_gallery_file_transaction_restores_all_outputs_on_failure(
    tmp_path: Path,
) -> None:
    first = tmp_path / "first.svg"
    second = tmp_path / "second.json"
    created = tmp_path / "created.webp"
    first.write_text("first-original", encoding="utf-8")
    second.write_text("second-original", encoding="utf-8")

    with pytest.raises(RuntimeError, match="synthetic asset failure"):
        with _gallery_file_transaction((first, second, created)):
            first.write_text("first-partial", encoding="utf-8")
            second.write_text("second-partial", encoding="utf-8")
            created.write_bytes(b"partial")
            raise RuntimeError("synthetic asset failure")

    assert first.read_text(encoding="utf-8") == "first-original"
    assert second.read_text(encoding="utf-8") == "second-original"
    assert not created.exists()


def test_prepare_gallery_assets_help_imports_without_circular_dependency() -> None:
    repo_root = Path(__file__).parents[1]
    completed = subprocess.run(
        [
            sys.executable,
            str(repo_root / "tools" / "prepare_interactive_gallery_assets.py"),
            "--help",
        ],
        cwd=repo_root,
        check=False,
        capture_output=True,
        text=True,
    )

    assert completed.returncode == 0, completed.stderr
    assert "Regenerate interactive Gallery SVGs" in completed.stdout
    assert "circular import" not in completed.stderr.lower()


def test_session_path_names_the_gallery_session_file() -> None:
    path = _session_path("vibrio-harveyi-group-collinear")

    assert path.name == "vibrio-harveyi-group-collinear.gbdraw"


def test_gallery_artifact_limits_match_phase_two_targets() -> None:
    assert INTERACTIVE_SVG_HARD_LIMIT == 41_943_040
    assert DECODED_METADATA_HARD_LIMIT == 200_000_000
    assert DECODED_METADATA_HARD_LIMIT <= DECODED_METADATA_REGRESSION_CEILING
    assert DECODED_METADATA_REGRESSION_CEILING == 220_000_000
    assert VIBRIO_FILE_HARD_LIMIT == 90_000_000
    assert VIBRIO_FILE_HARD_LIMIT <= VIBRIO_FILE_REGRESSION_CEILING
    assert VIBRIO_FILE_REGRESSION_CEILING == 95_000_000
    assert VIBRIO_EXPANDED_HARD_LIMIT == 400_000_000
    assert (
        VIBRIO_EXPANDED_HARD_LIMIT
        <= VIBRIO_EXPANDED_REGRESSION_CEILING
    )
    assert VIBRIO_EXPANDED_REGRESSION_CEILING == 420_000_000


def test_interactive_svg_measurements_decode_compressed_schema_four() -> None:
    payload = {
        "schema": 4,
        "items": [
            {
                "resultIndex": 0,
                "resultName": "result",
                "recordKeys": ["record-key"],
                "features": [
                    {
                        "svgId": "rendered",
                        "recordKey": "record-key",
                        "biologicalFeatureId": "biological",
                    }
                ],
                "biologicalFeatures": [
                    {
                        "recordKey": "record-key",
                        "biologicalFeatureId": "biological",
                    }
                ],
                "orthogroups": [],
                "annotations": [],
                "comparisonMatches": [],
            }
        ],
    }
    decoded = json.dumps(
        payload,
        ensure_ascii=False,
        separators=(",", ":"),
    ).encode("utf-8")
    compressed = gzip.compress(decoded, compresslevel=9, mtime=0)
    output = (
        '<svg xmlns="http://www.w3.org/2000/svg">'
        '<metadata id="gbdraw-interactive-feature-metadata" '
        'data-schema="4" data-encoding="gzip-base64">'
        f"{base64.b64encode(compressed).decode('ascii')}"
        "</metadata></svg>"
    )

    measurements = _interactive_svg_measurements(output)

    assert measurements["totalInteractiveSvgBytes"] == len(
        output.encode("utf-8")
    )
    assert measurements["compressedMetadataBytes"] == len(compressed)
    assert measurements["decodedMetadataBytes"] == len(decoded)
    assert measurements["renderedFeatureCount"] == 1
    assert measurements["biologicalFeatureCount"] == 1
    assert _validate_interactive_svg_size(EXAMPLES[0], output) == measurements


def test_vibrio_gallery_interactive_svg_meets_regenerated_targets() -> None:
    example = next(
        example
        for example in EXAMPLES
        if example.id == "vibrio-harveyi-group-collinear"
    )
    output = example.gallery_svg_path.read_text(encoding="utf-8")

    measurements = _interactive_svg_measurements(output)

    assert measurements["totalInteractiveSvgBytes"] < INTERACTIVE_SVG_HARD_LIMIT
    assert (
        measurements["decodedMetadataBytes"]
        <= DECODED_METADATA_HARD_LIMIT
        <= DECODED_METADATA_REGRESSION_CEILING
    )
    assert (
        0
        < measurements["compressedMetadataBytes"]
        < measurements["decodedMetadataBytes"]
    )
    assert measurements["renderedFeatureCount"] == 9_375
    assert measurements["biologicalFeatureCount"] == 18_782


def test_session_artifact_measurements_report_component_bytes(
    tmp_path: Path,
) -> None:
    session = {
        "results": [{"name": "result", "content": "<svg/>"}],
        "resources": {"record": {"data": "QUJD", "encoding": "base64"}},
        "webFiles": {"files": []},
        "editorState": {
            "featureCatalog": {"schema": 4, "items": []},
            "legend": {"entries": []},
        },
        "losatCache": {"entries": []},
        "losatDerivedCache": {"entries": []},
    }
    document = json.dumps(session, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    artifact_path = tmp_path / "session.gbdraw"
    with zipfile.ZipFile(artifact_path, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("gbdraw-session.json", document)
        archive.writestr("resources/record", b"ABC")

    measurements = _session_artifact_measurements(session, artifact_path)

    assert measurements["sessionFileBytes"] == artifact_path.stat().st_size
    assert measurements["sessionExpandedBytes"] == len(document) + 3
    for key in (
        "resultsBytes",
        "resourcesBytes",
        "webFilesBytes",
        "featureCatalogBytes",
        "editorStateBytes",
        "losatCacheBytes",
        "losatDerivedCacheBytes",
    ):
        assert measurements[key] > 0


def _stored_protein_session(cli_args: list[str] | None) -> dict[str, object]:
    session: dict[str, object] = {
        "renderRequest": {
            "comparisons": [
                {"kind": "precomputedProteinComparison", "resourceId": "table-1"},
                {"kind": "orthogroupResult", "resourceId": "groups"},
                {"kind": "generatedProteinComparison", "mode": "none", "pairs": [], "settings": {}},
            ]
        },
        "resources": {"table-1": {"data": "x"}, "groups": {"data": "y"}, "record-1": {"data": "z"}},
        "modes": {"linear": {"config": {"losat": {"blastp": {"mode": "orthogroup"}}}}},
    }
    if cli_args is not None:
        session["cliInvocation"] = {"schema": 1, "mode": "linear", "args": cli_args}
    return session


def test_raw_losat_lookups_records_each_key_once_in_first_lookup_order_and_restores_the_lookup() -> None:
    # One recorder of the store's lookup serves the refresh and guard A (tests/test_gallery_losat_raw_keys.py),
    # which reports the planned keys in the order the planner asks for them.
    from gbdraw.comparisons.losat_runtime import LosatRawCache

    lookup = LosatRawCache._cached_entry
    order = [f"raw-key-{index:02d}" for index in (7, 3, 19, 0, 12, 5, 16, 1, 9, 14, 2, 18, 6, 11, 4, 17, 8, 13, 10, 15)]
    cache = LosatRawCache()
    with refresh_gallery_sessions_module._raw_losat_lookups() as looked_up:
        for key in [*order, *reversed(order)]:
            assert cache.cached_entry(key) is None
    assert list(looked_up) == order
    assert LosatRawCache._cached_entry is lookup


def test_refresh_reopens_stored_protein_results_in_the_declared_mode() -> None:
    """A refresh computes stored protein results again (D-65, OV-1031, OV-1048).

    The stored comparisons and their resources leave the request, and the
    pipeline marker and the Web draft both take the mode of the recorded CLI
    invocation, so the Web rebuilds in the mode the Gallery declares.
    """

    session = _stored_protein_session(
        ["--losat", "losatp", "--losatp_mode", "collinear", "--gbk", "a.gb", "b.gb"]
    )
    gallery_path = Path("hepatoplasmataceae_collinear.gbdraw")

    assert _reopen_for_publication(gallery_path, session) == 1
    assert session["renderRequest"]["comparisons"] == [
        {"kind": "generatedProteinComparison", "mode": "collinear", "pairs": [], "settings": {}}
    ]
    assert set(session["resources"]) == {"record-1"}
    assert session["modes"]["linear"]["config"]["losat"]["blastp"]["mode"] == "collinear"
    assert _reopen_for_publication(gallery_path, session) == 0

    web_saved = _stored_protein_session(None)
    assert _reopen_for_publication(gallery_path, web_saved) == 1
    assert web_saved["renderRequest"]["comparisons"][0]["mode"] == "orthogroup"

    test_input = _stored_protein_session(None)
    assert _reopen_for_publication(TEST_INPUT_SESSION_ROOT / TEST_INPUT_SESSION_FILES[0], test_input) == 0

    # A public Gallery Session that shares the test input's file name is
    # refreshed like any other: the exemption is the test input folder's.
    same_name = _stored_protein_session(None)
    assert _reopen_for_publication(gallery_path.parent / TEST_INPUT_SESSION_FILES[0], same_name) == 1


def test_refresh_reopens_the_web_bindings_of_stored_protein_results() -> None:
    """A Web-saved Session's adopted comparison bindings follow the reopened request (OV-4205).

    The Web saves, next to each stored protein comparison of the request, a
    ``linearCanonicalComparisons`` binding naming its resource. The reopen
    removes those resources, so the bindings that name them leave too, and the
    pipeline marker's binding takes the declared mode; otherwise the
    publication bridge refuses the Session (INPUT_INVALID/FIELDS).
    """

    session = _stored_protein_session(None)
    session["webFiles"] = {
        "bindings": {
            "schema": 2,
            "linearCanonicalComparisons": [
                {"kind": "precomputedProteinComparison", "encoding": "canonicalTsv",
                 "file": {"resourceId": "table-1", "name": "t.tsv", "type": "", "lastModified": 0}},
                {"kind": "orthogroupResult", "encoding": "canonicalJson",
                 "file": {"resourceId": "groups", "name": "g.json", "type": "", "lastModified": 0}},
                {"kind": "generatedProteinComparison", "mode": "none", "pairs": [], "settings": {}},
            ],
        }
    }

    assert _reopen_for_publication(Path("hepatoplasmataceae_orthogroup.gbdraw"), session) == 1
    assert session["webFiles"]["bindings"]["linearCanonicalComparisons"] == [
        {"kind": "generatedProteinComparison", "mode": "orthogroup", "pairs": [], "settings": {}}
    ]


@pytest.mark.slow
@pytest.mark.parametrize(
    "session_path",
    [example.session_path for example in EXAMPLES],
    ids=lambda path: path.name,
)
def test_gallery_protein_results_equal_a_rebuild_from_the_raw_cache(
    session_path: Path,
) -> None:
    """The first Generate draws what a changed setting would compute (OV-1031).

    The Web reuses a Session's stored protein results only while its filters
    are unchanged; any other value computes them from the raw LOSATP cache.
    A stored result older than the current code would make a filter round
    trip change the drawing.
    """

    session = session_view(read_session_payload(session_path))
    assert stored_protein_result_differences(session) == []


def test_current_session_catalog_structure_rejects_duplicate_payloads(
    tmp_path: Path,
) -> None:
    session_path = tmp_path / "duplicate.gbdraw"
    item = {
        "resultIndex": 0,
        "resultName": "result",
        "recordKeys": ["record-key"],
        "features": [
            {
                "svgId": "rendered",
                "recordKey": "record-key",
                "biologicalFeatureId": "biological",
            }
        ],
        "biologicalFeatures": [
            {
                "recordKey": "record-key",
                "biologicalFeatureId": "biological",
                "qualifiers": {"product": ["example"]},
                "nucleotide_sequence": "ATG",
            }
        ],
        "orthogroups": [],
        "annotations": [],
        "comparisonMatches": [],
    }
    session = {
        "resources": {
            "first": {"data": "QUJD", "encoding": "base64"},
            "second": {"data": "QUJD", "encoding": "base64"},
        },
        "editorState": {
            "featureCatalog": {"schema": 4, "items": [item]}
        },
    }

    with pytest.raises(ValueError, match="duplicates one resource payload"):
        _validate_current_session_catalog_structure(session_path, session)

    session["resources"].pop("second")
    item["features"][0]["qualifiers"] = {"product": ["duplicate"]}
    with pytest.raises(
        ValueError,
        match="rendered feature duplicates biological fields",
    ):
        _validate_current_session_catalog_structure(session_path, session)


def test_current_session_catalog_structure_accepts_drawn_selector(
    tmp_path: Path,
) -> None:
    session_path = tmp_path / "current.gbdraw"
    session = {
        "resources": {},
        "editorState": {
            "featureCatalog": {
                "schema": 5,
                "items": [
                    {
                        "resultIndex": 0,
                        "resultName": "result",
                        "recordKeys": ["record-key"],
                        "features": [
                            {
                                "svgId": "rendered",
                                "recordKey": "record-key",
                                "biologicalFeatureId": "biological",
                                "fillColor": "#000000",
                                "drawnSelector": {"hash": "abc"},
                            }
                        ],
                        "biologicalFeatures": [
                            {
                                "recordKey": "record-key",
                                "biologicalFeatureId": "biological",
                            }
                        ],
                        "orthogroups": [],
                        "annotations": [],
                        "comparisonMatches": [],
                    }
                ],
            }
        },
    }

    _validate_current_session_catalog_structure(session_path, session)


def test_vibrio_gallery_session_stores_resolved_comparisons_and_raw_cache(
    load_cached_gallery_session: Callable[[Path], dict[str, object]],
) -> None:
    """Load and the first Generate reuse the stored result (Owner, 2026-10-09).

    The request carries the collinear result and the marker that reuses it, so
    the first Generate after Load does not compute the comparisons again. The
    raw LOSATP cache stays, so a changed setting recomputes without LOSATP.
    """

    path = _session_path("vibrio-harveyi-group-collinear")
    session = session_view(load_cached_gallery_session(path))

    request = session["renderRequest"]
    assert request["schema"] in BUNDLED_REQUEST_SCHEMAS
    comparisons = request["comparisons"]
    assert [comparison["kind"] for comparison in comparisons] == [
        "collinearityResult",
        "generatedProteinComparison",
    ]
    assert comparisons[1]["mode"] == "none"
    assert session["resources"][comparisons[0]["resourceId"]]["kind"] == (
        "collinearity-result"
    )
    assert session["modes"]["linear"]["config"]["losat"]["blastp"]["mode"] == (
        "collinear"
    )
    assert session["losatDerivedCache"]["entries"] == []

    protein_entries = [
        entry
        for entry in session["losatCache"]["entries"]
        if entry.get("schema") == PROTEIN_LOSAT_CACHE_SCHEMA
    ]
    assert len(protein_entries) == VIBRIO_RAW_ENTRY_COUNT
    assert {
        (
            entry["queryRecordInstanceKey"],
            entry["subjectRecordInstanceKey"],
        )
        for entry in protein_entries
    } == VIBRIO_EXPECTED_RAW_PAIRS


_GALLERY_ROOT = Path(__file__).parents[1] / "gbdraw" / "web" / "gallery"
_GALLERY_ENTRIES = json.loads(
    (_GALLERY_ROOT / "examples.json").read_text(encoding="utf-8")
)
# The flags whose values are record input files.
_RECORD_INPUT_FLAGS = frozenset({"--gbk", "--gff", "--fasta"})


def _command_input_names(entry: dict[str, object]) -> set[str]:
    """The record input files a Gallery card's command reads: the values of
    its record input flags and the files of its records table. A command that
    replays a Session reads none of them."""

    declared: set[str] = set()
    args = shlex.split(str(entry["command"]))
    flag = None
    for arg in args:
        if arg.startswith("-"):
            flag = arg
        elif flag in _RECORD_INPUT_FLAGS:
            declared.add(Path(arg).name)
    for flag, value in zip(args, args[1:]):
        if flag != "--records_table":
            continue
        table = Path(__file__).parents[1] / value
        with table.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                declared.update(
                    Path(row[column]).name
                    for column in ("gbk", "gff", "fasta")
                    if row.get(column)
                )
    return declared


def _record_source_original_names(session: dict[str, object]) -> list[str]:
    resources = session["resources"]
    original_names = (session.get("webFiles") or {}).get("resourceOriginalNames") or {}
    resource_ids: list[str] = []
    for record in session["renderRequest"]["records"]:
        for field in ("resourceId", "gffResourceId", "fastaResourceId"):
            resource_id = record["source"].get(field)
            if resource_id and resource_id not in resource_ids:
                resource_ids.append(resource_id)
    names = []
    for resource_id in resource_ids:
        name = original_names.get(resource_id)
        if name is None:
            name = str(resources[resource_id].get("name") or "")
            name = name.removeprefix(f"{resource_id}-")
        names.append(name)
    return names


@pytest.mark.parametrize(
    "entry", [pytest.param(entry, id=entry["id"]) for entry in _GALLERY_ENTRIES]
)
def test_gallery_session_record_sources_are_the_declared_input_files(
    entry: dict[str, object],
    load_cached_gallery_session: Callable[[Path], dict[str, object]],
) -> None:
    """One input file is one Session resource with its own name.

    A Session that stores each record of a multi-record file as its own
    resource names resources that no input file has, or repeats one. The
    card lists these files, and a command that reads input files reads them.
    """

    session = session_view(load_cached_gallery_session(_GALLERY_ROOT / str(entry["session"])))
    names = _record_source_original_names(session)

    assert names
    assert len(names) == len(set(names)), names
    assert sorted(entry["featureSources"]) == sorted(names), names
    command_inputs = _command_input_names(entry)
    if "--session" not in shlex.split(str(entry["command"])):
        assert set(names) <= command_inputs, names


def test_gallery_session_inventory_matches_files_and_examples() -> None:
    _validate_gallery_session_inventory()


def test_all_bundled_sessions_use_supported_request_and_current_artifact_schemas(
    load_cached_gallery_session: Callable[[Path], dict[str, object]],
) -> None:
    repo_root = Path(__file__).parents[1]
    paths = sorted(
        (repo_root / "gbdraw" / "web" / "gallery" / "sessions").glob("*.gbdraw")
    )
    paths.extend(sorted((repo_root / "tests" / "test_inputs").glob("*.gbdraw")))

    assert len(paths) == 15
    for path in paths:
        session = session_view(load_cached_gallery_session(path))
        assert session["version"] in BUNDLED_SESSION_VERSIONS, path
        assert session["renderRequest"]["schema"] in BUNDLED_REQUEST_SCHEMAS, path
        assert (
            session["proteinIdentityManifest"]["schema"]
            == PROTEIN_IDENTITY_MANIFEST_SCHEMA
        ), path
        assert not (
            session.get("legacyArtifacts", {})
            .get("proteinRawCandidates", {})
            .get("entries", [])
        ), path
        for entry in session.get("losatCache", {}).get("entries", []):
            if entry.get("identityKind") == "protein":
                assert entry["schema"] == PROTEIN_LOSAT_CACHE_SCHEMA, path
            else:
                assert entry["schema"] == NUCLEOTIDE_LOSAT_CACHE_SCHEMA, path
        assert all(
            entry["schema"] == LOSAT_DERIVED_CACHE_SCHEMA
            for entry in session.get("losatDerivedCache", {}).get("entries", [])
        ), path


def test_bundled_gallery_sources_match_current_session_results(
    load_cached_gallery_session: Callable[[Path], dict[str, object]],
) -> None:
    for example in EXAMPLES:
        if not example.sync_result_svg:
            continue
        session = session_view(load_cached_gallery_session(example.session_path))
        assert (
            example.source_svg_path.read_text(encoding="utf-8")
            == _session_result_svg(session, example)
        ), example.id


def _validate_staged_gallery_session(session_path: Path, session: dict[str, object], **kwargs: Any) -> None:
    """The tool's validator on a staged Session 49: a one-drawing view is written as one by the production writer."""

    if session.get("version") == CURRENT_SESSION_VERSION:
        session = drawings_document_of_view({"createdAt": "2026-01-02T00:00:00Z", **session})
    _validate_staged_gallery_session_49(session_path, session, **kwargs)


def _staged_geometry_session(
    *,
    mode: str,
    records: list[dict[str, object]] | None,
    tracks: dict[str, object] | None = None,
) -> dict[str, object]:
    request: dict[str, object] = {
        "schema": CANONICAL_REQUEST_SCHEMA,
        "mode": mode,
    }
    options: dict[str, object] = {}
    if mode == "linear":
        options["config"] = {
            "canvas": {
                "linear": {
                    "vertical_padding": 8.0,
                }
            }
        }
    if tracks is not None:
        options["tracks"] = tracks
    if options:
        request["diagramOptions"] = options
    session: dict[str, object] = {
        "format": "gbdraw-session",
        "version": CURRENT_SESSION_VERSION,
        "renderRequest": request,
        "resources": {},
        "results": [{"name": "result", "content": "<svg></svg>"}],
        "editorState": {
            "featureCatalog": {
                "schema": CURRENT_FEATURE_CATALOG_SCHEMA,
                "items": [
                    {
                        "resultIndex": 0,
                        "resultName": "result",
                        "recordKeys": [],
                        "features": [],
                        "biologicalFeatures": [],
                        "orthogroups": [],
                        "annotations": [],
                        "comparisonMatches": [],
                    }
                ],
            }
        },
        "losatCache": {"entries": []},
        "losatDerivedCache": {"entries": []},
        "proteinIdentityManifest": {
            "schema": PROTEIN_IDENTITY_MANIFEST_SCHEMA,
            "proteinSets": {},
            "recordAnalyses": {},
            "recordInstances": {},
        },
    }
    if records is not None:
        session["runMetadata"] = {
            "trackSlotGeometry": {
                "schema": 1,
                "mode": mode,
                "source": "resolved",
                "records": records,
            }
        }
    return session


def _linear_geometry_record(
    *,
    feature_to_gc_gap: float = 0.0,
    gc_to_skew_gap: float = 0.0,
    feature_spacing: float = 0.0,
    gc_spacing: float = 0.0,
    skew_spacing: float = 0.0,
) -> dict[str, object]:
    local_top = -10.4
    local_bottom = 10.4
    feature_bottom = 12.5
    gc_origin = feature_bottom + feature_to_gc_gap - local_top
    gc_bottom = gc_origin + local_bottom
    skew_origin = gc_bottom + gc_to_skew_gap - local_top
    return {
        "recordIndex": 0,
        "recordId": "record",
        "slots": [
            {
                "slotIndex": 0,
                "slotId": "features",
                "renderer": "features",
                "side": "overlay",
                "heightPx": 25.0,
                "spacingAfterPx": feature_spacing,
                "baseYOffsetPx": 0.0,
                "resolvedOriginPx": 0.0,
                "dataAvailable": True,
                "paintBand": {"topPx": -12.0, "bottomPx": 12.0},
                "reserveBand": {"topPx": -12.5, "bottomPx": 12.5},
            },
            {
                "slotIndex": 1,
                "slotId": "gc_content",
                "renderer": "dinucleotide_content",
                "side": "below",
                "heightPx": 20.0,
                "spacingAfterPx": gc_spacing,
                "baseYOffsetPx": 18.0,
                "resolvedOriginPx": gc_origin,
                "dataAvailable": True,
                "paintBand": {
                    "topPx": gc_origin + local_top,
                    "bottomPx": gc_origin + local_bottom,
                },
                "reserveBand": {
                    "topPx": gc_origin + local_top,
                    "bottomPx": gc_origin + local_bottom,
                },
            },
            {
                "slotIndex": 2,
                "slotId": "gc_skew",
                "renderer": "dinucleotide_skew",
                "side": "below",
                "heightPx": 20.0,
                "spacingAfterPx": skew_spacing,
                "baseYOffsetPx": 36.0,
                "resolvedOriginPx": skew_origin,
                "dataAvailable": True,
                "paintBand": {
                    "topPx": skew_origin + local_top,
                    "bottomPx": skew_origin + local_bottom,
                },
                "reserveBand": {
                    "topPx": skew_origin + local_top,
                    "bottomPx": skew_origin + local_bottom,
                },
            },
        ],
    }


def test_staged_gallery_validator_requires_fresh_track_geometry(
    tmp_path: Path,
) -> None:
    session_path = tmp_path / "missing-geometry.gbdraw"
    session = _staged_geometry_session(mode="linear", records=None)

    with pytest.raises(ValueError, match="no resolved track-slot run metadata"):
        _validate_staged_gallery_session(
            session_path,
            session,
            require_track_geometry=True,
        )


def test_staged_gallery_validator_rejects_circular_feature_lane_regression(
    tmp_path: Path,
) -> None:
    session_path = tmp_path / "circular-geometry.gbdraw"
    tracks = {
        "circularTrackSlots": [
            "features:features@lane_direction=split",
        ],
        "circularTrackAxisIndex": 0,
    }

    valid_record = {
        "recordIndex": 0,
        "recordId": "record",
        "axisRadiusPx": 100.0,
        "slots": [
            {
                "slotIndex": 0,
                "slotId": "features",
                "renderer": "features",
                "side": "overlay",
                "widthPx": 20.0,
                "radiusFactor": 1.0,
            }
        ],
    }
    _validate_staged_gallery_session(
        session_path,
        _staged_geometry_session(
            mode="circular",
            records=[valid_record],
            tracks=tracks,
        ),
        require_track_geometry=True,
    )

    inside_record = {
        **valid_record,
        "slots": [
            {
                **valid_record["slots"][0],
                "radiusFactor": 0.85,
            }
        ],
    }
    with pytest.raises(ValueError, match="circular Feature lane geometry"):
        _validate_staged_gallery_session(
            session_path,
            _staged_geometry_session(
                mode="circular",
                records=[inside_record],
                tracks=tracks,
            ),
            require_track_geometry=True,
        )


def test_staged_gallery_validator_rejects_linear_spacing_regression(
    tmp_path: Path,
) -> None:
    session_path = tmp_path / "linear-geometry.gbdraw"
    _validate_staged_gallery_session(
        session_path,
        _staged_geometry_session(
            mode="linear",
            records=[_linear_geometry_record()],
        ),
        require_track_geometry=True,
    )

    for corrupt_record in (
        _linear_geometry_record(feature_to_gc_gap=23.6),
        _linear_geometry_record(gc_to_skew_gap=12.0),
    ):
        with pytest.raises(ValueError, match="default adjacent reserve gap"):
            _validate_staged_gallery_session(
                session_path,
                _staged_geometry_session(
                    mode="linear",
                    records=[corrupt_record],
                ),
                require_track_geometry=True,
            )

    corrupt_metadata = _linear_geometry_record(
        feature_to_gc_gap=23.6,
        gc_to_skew_gap=12.0,
    )
    corrupt_metadata["slots"][0]["spacingAfterPx"] = 23.6
    corrupt_metadata["slots"][1]["spacingAfterPx"] = 12.0
    with pytest.raises(ValueError, match="default spacing metadata"):
        _validate_staged_gallery_session(
            session_path,
            _staged_geometry_session(
                mode="linear",
                records=[corrupt_metadata],
            ),
            require_track_geometry=True,
        )


def test_staged_gallery_validator_skips_empty_feature_before_numeric_tracks(
    tmp_path: Path,
) -> None:
    session_path = tmp_path / "linear-featureless-geometry.gbdraw"
    valid_record = _linear_geometry_record(feature_to_gc_gap=9.0)
    feature = valid_record["slots"][0]
    assert isinstance(feature, dict)
    feature.update(
        {
            "dataAvailable": False,
            "paintBand": None,
            "reserveBand": {"topPx": 0.0, "bottomPx": 0.0},
        }
    )

    _validate_staged_gallery_session(
        session_path,
        _staged_geometry_session(
            mode="linear",
            records=[valid_record],
        ),
        require_track_geometry=True,
    )

    invalid_record = _linear_geometry_record(
        feature_to_gc_gap=9.0,
        gc_to_skew_gap=12.0,
    )
    invalid_feature = invalid_record["slots"][0]
    assert isinstance(invalid_feature, dict)
    invalid_feature.update(feature)
    with pytest.raises(ValueError, match="default adjacent reserve gap"):
        _validate_staged_gallery_session(
            session_path,
            _staged_geometry_session(
                mode="linear",
                records=[invalid_record],
            ),
            require_track_geometry=True,
        )


def test_staged_gallery_validator_allows_custom_extra_spacing(
    tmp_path: Path,
) -> None:
    session_path = tmp_path / "linear-custom-geometry.gbdraw"
    _validate_staged_gallery_session(
        session_path,
        _staged_geometry_session(
            mode="linear",
            records=[
                _linear_geometry_record(
                    feature_to_gc_gap=10.0,
                    gc_to_skew_gap=8.0,
                    feature_spacing=4.0,
                    gc_spacing=4.0,
                )
            ],
            tracks={"linearTrackSlots": []},
        ),
        require_track_geometry=True,
    )

    with pytest.raises(ValueError, match="overlap or violate declared spacing"):
        _validate_staged_gallery_session(
            session_path,
            _staged_geometry_session(
                mode="linear",
                records=[
                    _linear_geometry_record(
                        gc_to_skew_gap=2.0,
                        feature_spacing=4.0,
                        gc_spacing=4.0,
                    )
                ],
                tracks={"linearTrackSlots": []},
            ),
            require_track_geometry=True,
        )


def test_refresh_leaves_a_test_input_pipeline_unresolved(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The Generate-pipeline specs load this input, so its orthogroup pipeline
    # stays; only public Gallery Sessions store resolved comparisons.
    name = TEST_INPUT_SESSION_FILES[0]
    monkeypatch.setattr(refresh_gallery_sessions_module, "TEST_INPUT_SESSION_ROOT", tmp_path)
    source = tmp_path / name
    destination = tmp_path / "refreshed" / name
    destination.parent.mkdir()
    source.write_bytes((TEST_INPUT_SESSION_ROOT / name).read_bytes())

    def pipelines(path: Path) -> list[tuple[str, object]]:
        return [
            (item["kind"], item.get("mode"))
            for item in _published_drawing(path)["renderRequest"]["comparisons"]
        ]

    before = pipelines(source)
    assert ("generatedProteinComparison", "orthogroup") in before

    _refresh_one_session(source, destination_path=destination)

    assert pipelines(destination) == before


def test_refresh_records_resolved_track_geometry(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source.gbdraw"
    destination = tmp_path / "refreshed.gbdraw"
    source.write_bytes(
        _session_path("HmmtDNA_basic_circular").read_bytes()
    )

    _refresh_one_session(source, destination_path=destination)

    refreshed = _published_drawing(destination)
    assert refreshed["version"] == CURRENT_SESSION_VERSION
    assert refreshed["renderRequest"]["schema"] == CANONICAL_REQUEST_SCHEMA
    assert refreshed["renderRequest"]["output"]["interactiveMetadataPolicy"] == "auto"
    assert (
        "outputPrefix"
        not in refreshed["renderRequest"]["diagramOptions"].get("output", {})
    )
    geometry = refreshed["runMetadata"]["trackSlotGeometry"]
    assert geometry["schema"] == 1
    assert geometry["mode"] == "circular"
    assert geometry["source"] == "resolved"
    assert geometry["records"][0]["axisRadiusPx"] > 0


@pytest.mark.parametrize(
    "example",
    [
        pytest.param(example, id=example.id)
        for example in gallery_assets_module.EXAMPLES
        if "Multi-record" in example.tags and example.session_from_command
    ],
)
def test_multi_record_gallery_sessions_are_built_from_their_declared_commands(
    example: gallery_assets_module.GallerySessionExample,
) -> None:
    """Refresh rebuilds a multi-record example from its command and inputs.

    Replaying a stored Session keeps whatever resources it holds, so a Session
    once split per record would stay split. The declared command reads each
    input file as one source, and its inputs resolve in ``command_dir``.
    """

    declared = refresh_gallery_sessions_module._declared_session_example(
        example.session_path
    )
    assert declared is example
    args = shlex.split(example.command)
    inputs = [
        value
        for flag, value in zip(args, args[1:])
        if flag in {"--gbk", "--gff", "--fasta", "--records_table"}
    ]
    assert inputs
    for value in inputs:
        assert example.command_input(value).is_file(), value


def _declared_input_files(example: gallery_assets_module.GallerySessionExample) -> list[Path]:
    args = shlex.split(example.command)
    files = []
    for flag, value in zip(args, args[1:]):
        if flag in {"--gbk", "--gff", "--fasta"}:
            files.append(example.command_input(value))
        elif flag == "--records_table":
            table = example.command_input(value)
            with table.open(encoding="utf-8", newline="") as handle:
                files.extend(
                    table.parent / row[column]
                    for row in csv.DictReader(handle, delimiter="\t")
                    for column in ("gbk", "gff", "fasta")
                    if row.get(column)
                )
    return files


@pytest.mark.parametrize(
    "example",
    [
        pytest.param(example, id=example.id)
        for example in gallery_assets_module.EXAMPLES
        if example.session_from_command
    ],
)
def test_declared_command_gallery_sessions_store_their_input_files_unchanged(
    example: gallery_assets_module.GallerySessionExample,
    load_cached_gallery_session: Callable[[Path], dict[str, object]],
) -> None:
    """Each record source holds its declared input file byte for byte.

    The CLI stores an input file whose records it draws unchanged as that
    file, so Web Load binds the same bytes the Result was drawn from.
    """

    declared = {
        hashlib.sha256(path.read_bytes()).hexdigest(): path.name
        for path in _declared_input_files(example)
    }
    session = session_view(load_cached_gallery_session(example.session_path))
    resource_ids = {
        record["source"][field]
        for record in session["renderRequest"]["records"]
        for field in ("resourceId", "gffResourceId", "fastaResourceId")
        if record["source"].get(field)
    }
    stored = {
        resource_id: declared.get(
            hashlib.sha256(base64.b64decode(session["resources"][resource_id]["data"])).hexdigest()
        )
        for resource_id in resource_ids
    }
    assert None not in stored.values(), stored
    assert sorted(stored.values()) == sorted(set(declared.values()))


def test_replayed_gallery_sessions_have_no_declared_command_example() -> None:
    assert (
        refresh_gallery_sessions_module._declared_session_example(
            _session_path("lambda_basic_linear")
        )
        is None
    )


def test_refresh_embeds_the_files_the_tutorial_gives_the_reader() -> None:
    """A stored Session takes the bytes of each file its tutorial gives under the same name (OV-4191).

    A canonical TSV table is the request's encoding of a table, not a file, and stays.
    """

    embed = refresh_gallery_sessions_module._embed_reader_files
    lambda_session = refresh_gallery_sessions_module._read_session_file(_session_path("lambda_basic_linear"))
    lambda_session["resources"]["record-1-genbank"]["data"] = base64.b64encode(b"LOCUS older copy\n").decode()
    assert embed(lambda_session, "lambda_basic_linear") == 1
    record = lambda_session["resources"]["record-1-genbank"]
    reader_file = (_GALLERY_ROOT.parent / "tutorial-data/lambda/NC_001416.gb").read_bytes()
    assert base64.b64decode(record["data"]) == reader_file
    assert record["size"] == len(reader_file)
    assert embed(lambda_session, "lambda_basic_linear") == 0

    tobacco = refresh_gallery_sessions_module._read_session_file(_session_path("tobacco-chloroplast"))
    table = tobacco["resources"]["qualifier-priority-table"]
    assert table["kind"] == "canonical-tsv"
    assert embed(tobacco, "tobacco-chloroplast") == 0
    assert tobacco["resources"]["qualifier-priority-table"] == table


@pytest.mark.linear
def test_declared_command_refresh_keeps_one_file_as_one_resource(
    tmp_path: Path,
) -> None:
    """A Gallery Session built from a records table keeps two Files.

    Each multi-record GenBank file is one resource named after it, and its
    records are bound by record ID on the rows the table declares.
    """

    from tests.test_losatp_source_batching import _fake_losat

    inputs = Path(__file__).parent / "test_inputs"
    for name, members in (
        ("left.gbk", ("BGC0000708.gbk", "BGC0000709.gbk")),
        ("right.gbk", ("BGC0000711.gbk", "BGC0000712.gbk")),
    ):
        (tmp_path / name).write_text(
            "".join((inputs / member).read_text(encoding="utf-8") for member in members),
            encoding="utf-8",
        )
    table = tmp_path / "records.tsv"
    table.write_text(
        "gbk\trecord_id\ttopology\tdisplay_start\trow\n"
        "left.gbk\tBGC0000708\tcircular\t1001\t1\nleft.gbk\tBGC0000709\t\t\t1\n"
        "right.gbk\tBGC0000711\t\t\t2\nright.gbk\tBGC0000712\t\t\t2\n",
        encoding="utf-8",
    )
    # A headerless colour table and a label table, which the Vibrio command no
    # longer declares but the Session builder must still read as one resource each.
    colors = tmp_path / "colors.tsv"
    colors.write_text("CDS\tprotein_id\tCAG38690\t#6a3d9a\tFirst CDS\n", encoding="utf-8")
    labels = tmp_path / "labels.tsv"
    labels.write_text(
        "record\tfeature_selector\tlabel_visibility\tlabel_text\n"
        "BGC0000708\tprotein_id=CAG38690.1\ton\tFirst\n",
        encoding="utf-8",
    )
    from tools.prepare_interactive_gallery_assets import (
        VIBRIO_HARVEYI_GROUP_COMMAND,
    )

    # The Vibrio command with these inputs and a fake LOSAT runtime.
    losat, _log = _fake_losat(tmp_path)
    argv = shlex.split(VIBRIO_HARVEYI_GROUP_COMMAND)
    for flag, value in (
        ("--records_table", str(table)),
        ("--losat_threads", "1"),
        ("-o", "declared"),
    ):
        argv[argv.index(flag) + 1] = value
    command = shlex.join(
        [
            *argv,
            "-t",
            str(colors),
            "--feature_override_table",
            str(labels),
            "--losat_bin",
            losat,
        ]
    )
    declared = tmp_path / "stage" / "declared.gbdraw"
    declared.parent.mkdir()
    destination = tmp_path / "published.gbdraw"

    refresh_gallery_sessions_module._declared_command_session(
        command, declared, env=refresh_gallery_sessions_module._cli_env()
    )
    _refresh_one_session(
        declared, destination_path=destination, declared_command=True
    )
    refresh_gallery_sessions_module._assert_declared_figure(declared, destination)

    session = _published_drawing(destination)
    assert session["cliInvocation"]["args"] == shlex.split(command)[2:]
    assert _stored_output_prefixes(session) == ("declared", "declared")
    # The Session stores the collinear result its command computed, with the
    # marker that reuses it, as the Web writes it after a Generate.
    comparisons = session["renderRequest"]["comparisons"]
    assert [(item["kind"], item.get("mode")) for item in comparisons] == [
        ("collinearityResult", None),
        ("generatedProteinComparison", "none"),
    ]
    # The Web's configuration overrides, so Session Load needs no Worker.
    options = session["renderRequest"]["diagramOptions"]
    assert options.get("config") is None
    assert options["configOverrides"]["objects.scale.interval"] == 750000
    # The tables publish as the declared command wrote them (OV-215, OV-216).
    assert [
        (row["recordKey"], row["labelVisibility"], row["labelText"])
        for row in options["featureOverrides"]
    ] == [("record-1", "on", "First")]
    color_table = options["colors"]["colorTable"] or options["colors"]["colorTableFile"]
    assert "CAG38690\t#6a3d9a\tFirst CDS" in base64.b64decode(
        session["resources"][color_table["resourceId"]]["data"]
    ).decode("utf-8")
    records = session["renderRequest"]["records"]
    assert records[0]["display"] == {"isCircular": True, "startCoordinate": 1001}
    assert [
        (
            record["source"]["resourceId"],
            record["selector"],
            record["presentation"]["gridRow"],
        )
        for record in records
    ] == [
        ("record-1-genbank", {"kind": "recordId", "value": "BGC0000708"}, 1),
        ("record-1-genbank", {"kind": "recordId", "value": "BGC0000709"}, 1),
        ("record-3-genbank", {"kind": "recordId", "value": "BGC0000711"}, 2),
        ("record-3-genbank", {"kind": "recordId", "value": "BGC0000712"}, 2),
    ]
    assert _record_source_original_names(session) == ["left.gbk", "right.gbk"]
    genbank = [
        base64.b64decode(resource["data"]).decode("utf-8")
        for resource in session["resources"].values()
        if resource["kind"] == "genbank"
    ]
    assert [text.count("\nLOCUS ") + text.startswith("LOCUS ") for text in genbank] == [2, 2]


@pytest.mark.circular
def test_declared_circular_command_refresh_keeps_one_file_as_one_resource(
    tmp_path: Path,
) -> None:
    """The Vnig command builds a Session with one resource for its one file.

    The command names its input by file name, so it runs in the directory that
    holds the input; the published Session binds both records of the file by
    record ID and draws the figure of the declared command. The qualifier
    priority table the command reads keeps the name of its file.
    """

    from tools.prepare_interactive_gallery_assets import VNIG_COMMAND

    source = Path(__file__).parent / "fixtures" / "web_batch_two_records.gb"
    (tmp_path / "two-records.gbff").write_bytes(source.read_bytes())
    argv = shlex.split(VNIG_COMMAND)
    argv[argv.index("--gbk") + 1] = "two-records.gbff"
    argv[argv.index("-o") + 1] = "declared"
    # Keep the positions of the two records the file holds.
    for position in ("#3@2", "#4@2", "#5@2", "#6@2"):
        index = argv.index(position)
        del argv[index - 1 : index + 1]
    qualifier_priority = tmp_path / "qp.tsv"
    qualifier_priority.write_text("CDS\tgene,old_locus_tag\n", encoding="utf-8")
    argv += ["--qualifier_priority", str(qualifier_priority)]
    command = shlex.join(argv)
    declared = tmp_path / "stage" / "declared.gbdraw"
    declared.parent.mkdir()
    destination = tmp_path / "published.gbdraw"

    refresh_gallery_sessions_module._declared_command_session(
        command, declared, env=refresh_gallery_sessions_module._cli_env(), cwd=tmp_path
    )
    _refresh_one_session(
        declared, destination_path=destination, declared_command=True
    )
    refresh_gallery_sessions_module._assert_declared_figure(declared, destination)

    session = _published_drawing(destination)
    assert session["cliInvocation"]["args"] == argv[2:]
    assert _stored_output_prefixes(session) == ("declared", "declared")
    assert [
        (record["source"]["resourceId"], record["selector"])
        for record in session["renderRequest"]["records"]
    ] == [
        ("record-1-genbank", {"kind": "recordId", "value": "TESTA"}),
        ("record-1-genbank", {"kind": "recordId", "value": "TESTB"}),
    ]
    assert _record_source_original_names(session) == ["two-records.gbff"]
    assert [
        resource_id
        for resource_id, resource in session["resources"].items()
        if resource["kind"] == "genbank"
    ] == ["record-1-genbank"]
    table_id = session["renderRequest"]["diagramOptions"]["qualifierPriorityTable"]["resourceId"]
    assert session["webFiles"]["resourceOriginalNames"][table_id] == "qp.tsv"


def test_gallery_refresh_refuses_a_session_27_44(
    tmp_path: Path, capfd: pytest.CaptureFixture[str]
) -> None:
    # Gallery publication admits Sessions 46-50; Python converts a Session
    # 27-44 when the app loads it.
    source = tmp_path / "source.gbdraw"
    destination = tmp_path / "refreshed.gbdraw"
    source.write_bytes(
        (Path(__file__).parent / "fixtures/sessions/lambda_basic_linear.v40-schema5.json").read_bytes()
    )

    with pytest.raises(subprocess.CalledProcessError):
        _refresh_one_session(source, destination_path=destination)

    assert "Gallery publication supports Sessions 46-51" in capfd.readouterr().err
    assert not destination.exists()


def test_staged_gallery_validator_accepts_current_artifact_schemas(
    tmp_path: Path,
) -> None:
    session_path = tmp_path / "synthetic.gbdraw"
    session = {
        "format": "gbdraw-session",
        "version": CURRENT_SESSION_VERSION,
        "renderRequest": {"schema": CANONICAL_REQUEST_SCHEMA, "mode": "linear"},
        "resources": {},
        "results": [{"name": "result", "content": "<svg></svg>"}],
        "editorState": {
            "featureCatalog": {
                "schema": CURRENT_FEATURE_CATALOG_SCHEMA,
                "items": [
                    {
                        "resultIndex": 0,
                        "resultName": "result",
                        "recordKeys": [],
                        "features": [],
                        "biologicalFeatures": [],
                        "orthogroups": [],
                        "annotations": [],
                        "comparisonMatches": [],
                    }
                ],
            }
        },
        "losatCache": {"entries": []},
        "losatDerivedCache": {"entries": []},
        "proteinIdentityManifest": {
            "schema": 2,
            "proteinSets": {},
            "recordAnalyses": {},
            "recordInstances": {},
        },
    }

    _validate_staged_gallery_session(session_path, session)

    # The catalog stores no sequence (D5): the Session check refuses a Gallery Session that stores one.
    for key, value in (("nucleotide_sequence", "ATG"), ("sequenceSourceIndex", 0), ("sequenceSources", [])):
        stored = json.loads(json.dumps(session))
        item = stored["editorState"]["featureCatalog"]["items"][0]
        if key == "sequenceSources":
            item[key] = value
        else:
            item["biologicalFeatures"] = [{"recordKey": "record-1", "biologicalFeatureId": "f1", key: value}]
        with pytest.raises(ValidationError, match="schema 6 stores no sequences"):
            _validate_staged_gallery_session(session_path, stored)

    # A Gallery Session stores its protein comparison results; a pipeline that
    # the first Generate would run again is rejected (perf-014x D-17 /
    # docs-restructure D-20). A test input keeps its pipeline.
    def with_protein_mode(mode: str) -> dict[str, object]:
        request = dict(
            session["renderRequest"],
            comparisons=[
                {
                    "kind": "generatedProteinComparison",
                    "mode": mode,
                    "pairs": [],
                    "settings": {},
                }
            ],
        )
        return dict(session, renderRequest=request)

    _validate_staged_gallery_session(session_path, with_protein_mode("none"))
    with pytest.raises(ValueError, match="resolved protein comparison results"):
        _validate_staged_gallery_session(session_path, with_protein_mode("collinear"))
    _validate_staged_gallery_session(
        TEST_INPUT_SESSION_ROOT / TEST_INPUT_SESSION_FILES[0],
        with_protein_mode("orthogroup"),
    )
    with pytest.raises(ValueError, match="resolved protein comparison results"):
        _validate_staged_gallery_session(
            session_path.parent / TEST_INPUT_SESSION_FILES[0],
            with_protein_mode("orthogroup"),
        )
    _validate_staged_gallery_session(
        session_path, with_protein_mode("none")
    )

    stale_version = dict(session, version=33)
    with pytest.raises(ValueError, match=f"expected {CURRENT_SESSION_VERSION}"):
        _validate_staged_gallery_session(session_path, stale_version)

    stale_reference = dict(session, orthogroupState={"proteinId": "p_r_old"})
    with pytest.raises(ValueError, match="legacy protein identifiers"):
        _validate_staged_gallery_session(session_path, stale_reference)


def test_gallery_session_refresh_does_not_partially_replace_on_failure(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    first = tmp_path / "first.gbdraw"
    second = tmp_path / "second.gbdraw"
    first_original = '{"createdAt":"first-original"}'
    second_original = '{"createdAt":"second-original"}'
    first.write_text(first_original, encoding="utf-8")
    second.write_text(second_original, encoding="utf-8")

    monkeypatch.setattr(refresh_gallery_sessions_module, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(refresh_gallery_sessions_module, "SESSION_ROOT", tmp_path)
    monkeypatch.setattr(
        refresh_gallery_sessions_module,
        "_session_path",
        lambda name: tmp_path / name,
    )
    monkeypatch.setattr(
        refresh_gallery_sessions_module,
        "load_session",
        lambda path: {"path": str(path)},
    )

    def fake_refresh(session_path: Path, *, destination_path: Path | None = None) -> None:
        assert destination_path is not None
        if session_path == second:
            raise RuntimeError("synthetic render failure")
        destination_path.write_text('{"createdAt":"first-refreshed"}', encoding="utf-8")

    monkeypatch.setattr(
        refresh_gallery_sessions_module,
        "_refresh_one_session",
        fake_refresh,
    )
    monkeypatch.setattr(
        refresh_gallery_sessions_module,
        "_validate_staged_gallery_session",
        lambda *_args, **_kwargs: None,
    )

    with pytest.raises(RuntimeError, match="synthetic render failure"):
        refresh_gallery_sessions_module.refresh_gallery_sessions(
            (first.name, second.name)
        )

    assert first.read_text(encoding="utf-8") == first_original
    assert second.read_text(encoding="utf-8") == second_original


def test_prepare_gallery_assets_preserves_existing_source_svgs() -> None:
    source = Path("tools/prepare_interactive_gallery_assets.py").read_text(
        encoding="utf-8"
    )

    assert "def _read_or_create_source_svg(" in source
    assert "existing_source = (" in source
    assert "elif existing_source is not None:" in source
    assert "if migrated != existing_source:" in source
    assert "test_data.replace_file(example.source_svg_path, migrated" in source
    assert "_validate_source_feature_ids(example, session, migrated)" in source
    assert "def _sync_session_result_svg(" in source
    assert "_gallery_document(document, session, _gallery_view(document)[1])" in source
    assert "_sync_session_result_svg(example, session, source)" in source
    assert "_write_gallery_svg(example, session, source)" in source
    assert 'entry["tutorial"] = f"./tutorials/{example.id}.json"' in source
    assert 'entry["tutorialStatus"] = "ready"' in source


def test_gallery_result_sync_updates_track_geometry_result_name(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    example = EXAMPLES[0]
    session = {
        "title": "out",
        "resources": {},
        "renderRequest": {"mode": "circular"},
        "results": [{"name": "out", "content": "<svg id='old'/>"}],
        "runMetadata": {
            "trackSlotGeometry": {
                "records": [
                    {"resultIndex": 0, "resultName": "out"},
                    {"resultIndex": 1, "resultName": "other"},
                ]
            }
        },
    }
    writes: list[Path] = []
    monkeypatch.setattr(
        refresh_gallery_sessions_module,
        "_write_session_file",
        lambda path, _payload: writes.append(path),
    )

    gallery_assets_module._sync_session_result_svg(
        example,
        session,
        "<svg id='fresh'/>",
    )

    assert session["title"] == example.id
    assert session["results"][0] == {
        "name": example.id,
        "content": "<svg id='fresh'/>",
    }
    records = session["runMetadata"]["trackSlotGeometry"]["records"]
    assert records[0]["resultName"] == example.id
    assert records[1]["resultName"] == "other"
    assert writes == [example.session_path]


def test_gallery_source_refresh_replaces_existing_svg_from_session(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    monkeypatch.setattr(gallery_assets_module, "SOURCE_ROOT", tmp_path)
    example = gallery_assets_module.GallerySessionExample(
        id="refresh-source",
        title="Refresh source",
        tags=(),
        description="",
        workflow="",
        input_summary="",
        display_order=1,
        command_kind="",
        command_note="",
        interactive_svg=False,
    )
    stale = '<svg xmlns="http://www.w3.org/2000/svg"><text>stale</text></svg>'
    current = '<svg xmlns="http://www.w3.org/2000/svg"><text>current</text></svg>'
    example.source_svg_path.write_text(stale, encoding="utf-8")

    source = gallery_assets_module._read_or_create_source_svg(
        example,
        {"results": [{"content": current}]},
        refresh_from_session=True,
    )

    assert source == current
    assert example.source_svg_path.read_text(encoding="utf-8") == current


def test_gallery_source_migrates_legacy_multipart_feature_ids() -> None:
    feature = {
        "svg_id": "fcurrent_record_1",
        "stable_svg_id": "fcurrent",
        "record_id": "record-1",
        "type": "CDS",
        "start": 10,
        "end": 40,
        "qualifiers": {},
        "nucleotide_sequence": "ATGC",
        "amino_acid_sequence": "M",
        "location_parts": [
            {"start": 10, "end": 20, "strand": "+"},
            {"start": 30, "end": 40, "strand": "+"},
        ],
    }
    legacy_id = compute_feature_hash_from_parts(
        "CDS",
        10,
        20,
        1,
        record_id="record-1",
    )
    session = {"features": {"extractedFeatures": [feature]}}
    source = (
        f'<svg><path id="{legacy_id}__part1" '
        f'data-gbdraw-feature-id="{legacy_id}" /></svg>'
    )

    migrated = _migrate_legacy_multipart_feature_ids(source, session)

    assert legacy_id not in migrated
    assert 'id="fcurrent__part1"' in migrated
    assert 'data-gbdraw-feature-id="fcurrent"' in migrated

    _validate_source_feature_ids(EXAMPLES[0], session, migrated)
    _validate_source_feature_ids(
        EXAMPLES[0],
        session,
        migrated.replace("fcurrent", "fcurrent_record_1"),
    )
    with pytest.raises(ValueError, match="without session metadata"):
        _validate_source_feature_ids(
            EXAMPLES[0], session, source.replace(legacy_id, "forphan")
        )


def test_gallery_source_rejects_feature_metadata_without_popup_details() -> None:
    session = {
        "features": {
            "extractedFeatures": [
                {"svg_id": "fcurrent_record_1", "stable_svg_id": "fcurrent"}
            ]
        }
    }
    source = (
        '<svg><path id="fcurrent_record_1" '
        'data-gbdraw-feature-id="fcurrent_record_1" /></svg>'
    )

    with pytest.raises(ValueError, match="without popup details"):
        _validate_source_feature_ids(EXAMPLES[0], session, source)


def _export_profile(item: dict[str, object]) -> dict[str, object]:
    """A schema-4 item with its sequences, as the export profile (schema 5) that the validators read."""

    return feature_catalog_module.promote_legacy_feature_catalog(
        {"schema": 4, "items": [item]},
        schema=feature_catalog_module.INTERACTIVE_EMBED_SCHEMA,
    )["items"][0]


def test_gallery_validators_materialize_catalog_sequence_references() -> None:
    feature = {
        "recordKey": "record-1",
        "biologicalFeatureId": "f-iupac",
        "record_id": "record-1",
        "type": "CDS",
        "start": 0,
        "end": 15,
        "location_parts": [
            {"start": 0, "end": 4, "strand": "+"},
            {"start": 4, "end": 15, "strand": "-"},
        ],
        "qualifiers": {},
        "sequenceSourceIndex": 1,
        "anchorProfile": {
            "precision": "unavailable",
            "operator": "unknown",
            "partOrder": "ambiguous",
            "strand": "mixed",
        },
    }
    item = {
        "resultIndex": 0,
        "resultName": "result",
        "recordKeys": ["record-1"],
        "features": [
            {
                "svgId": "f-iupac_record_1",
                "recordKey": "record-1",
                "biologicalFeatureId": "f-iupac",
            }
        ],
        "biologicalFeatures": [feature],
        "orthogroups": [
            {
                "id": "og-1",
                "members": [
                    {
                        "recordKey": "record-1",
                        "biologicalFeatureId": "f-iupac",
                    }
                ],
            }
        ],
        "annotations": [],
        "comparisonMatches": [],
        "sequenceSources": [
            {
                "key": "linear:record:0:reference",
                "origin": "linear-record",
                "recordIndex": 0,
                "sequence": "AAGCTTTTTTTTTTT",
            },
            {
                "key": "linear:record:0:iupac",
                "origin": "linear-record",
                "recordIndex": 0,
                "sequence": "ACGTRYSWKMBDHVN",
            },
        ],
    }
    source = (
        '<svg><path id="f-iupac_record_1" '
        'data-gbdraw-feature-id="f-iupac_record_1" /></svg>'
    )
    item = _export_profile(item)

    assert _catalog_nucleotide_sequence(feature, item) == "ACGTNBDHVKMWSRY"
    assert _catalog_nucleotide_sequence(
        {
            "recordKey": "record-1",
            "start": 0,
            "end": 4,
            "strand": "-",
            "sequenceSourceIndex": 0,
        },
        item,
    ) == "GCTT"
    assert _catalog_location_parts(
        {"start": 0, "end": 4, "strand": "-"}
    ) == [
        {"start": 0, "end": 4, "strand": "-", "display": "1..4"}
    ]
    assert _catalog_nucleotide_sequence(
        {
            "nucleotide_sequence": "ATG",
            "sequenceSourceIndex": 99,
        },
        item,
    ) == ""
    # The validators read a catalog item in the export profile, as the producer embeds it (D5).
    _validate_catalog_feature_ids(EXAMPLES[0], item, source)
    _validate_interactive_orthogroup_payload(EXAMPLES[0], item)

    simple_item = json.loads(json.dumps(item))
    simple_feature = simple_item["biologicalFeatures"][0]
    simple_feature.pop("location_parts")
    simple_feature["strand"] = "+"
    _validate_catalog_feature_ids(EXAMPLES[0], simple_item, source)

    broken_item = json.loads(json.dumps(item))
    broken_item["biologicalFeatures"][0]["location_parts"][1]["end"] = 16
    with pytest.raises(
        ValueError,
        match="invalid nucleotide sequence source reference",
    ):
        _validate_catalog_feature_ids(EXAMPLES[0], broken_item, source)
    with pytest.raises(ValueError, match="has no nucleotide sequence"):
        _validate_interactive_orthogroup_payload(EXAMPLES[0], broken_item)

    unreferenced_invalid_item = json.loads(json.dumps(item))
    unreferenced_invalid_item["sequenceSources"].append(
        {
            "key": "linear:record:invalid",
            "origin": "linear-record",
            "recordIndex": 0,
            "sequence": "ACGT RYSW",
        }
    )
    with pytest.raises(
        ValueError,
        match="invalid nucleotide sequence source reference",
    ):
        _validate_catalog_feature_ids(
            EXAMPLES[0],
            unreferenced_invalid_item,
            source,
        )
    with pytest.raises(
        ValueError,
        match="invalid nucleotide sequence source",
    ):
        _validate_interactive_orthogroup_payload(
            EXAMPLES[0],
            unreferenced_invalid_item,
        )


def test_gallery_sequence_source_validation_is_bounded_by_source_count(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    feature_count = 256
    source_sequence = "ATG" + ("A" * 100_000)
    biological_features = [
        {
            "recordKey": "record-1",
            "biologicalFeatureId": f"feature-{index}",
            "record_id": "record-1",
            "type": "CDS",
            "start": 0,
            "end": 3,
            "strand": "+",
            "qualifiers": {},
            "sequenceSourceIndex": 0,
            "anchorProfile": {
                "precision": "exact",
                "operator": "single",
                "partOrder": "biological",
                "strand": "+",
            },
        }
        for index in range(feature_count)
    ]
    rendered_features = [
        {
            "svgId": f"rendered-{index}",
            "recordKey": "record-1",
            "biologicalFeatureId": f"feature-{index}",
        }
        for index in range(feature_count)
    ]
    item = {
        "resultIndex": 0,
        "resultName": "result",
        "recordKeys": ["record-1"],
        "features": rendered_features,
        "biologicalFeatures": biological_features,
        "orthogroups": [
            {
                "id": "og-all",
                "members": [
                    {
                        "recordKey": "record-1",
                        "biologicalFeatureId": f"feature-{index}",
                    }
                    for index in range(feature_count)
                ],
            }
        ],
        "annotations": [],
        "comparisonMatches": [],
        "sequenceSources": [
            {
                "key": "linear:record:0",
                "origin": "linear-record",
                "recordIndex": 0,
                "sequence": source_sequence,
            }
        ],
    }
    source = "<svg>" + "".join(
        (
            f'<path id="rendered-{index}" '
            f'data-gbdraw-feature-id="rendered-{index}" />'
        )
        for index in range(feature_count)
    ) + "</svg>"
    item = _export_profile(item)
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
    _validate_catalog_feature_ids(EXAMPLES[0], item, source)
    assert validation_calls == 1

    validation_calls = 0
    _validate_interactive_orthogroup_payload(EXAMPLES[0], item)
    assert validation_calls == 1


def test_gallery_payload_requires_complete_resolvable_orthogroups() -> None:
    feature = {
        "svg_id": "fstable",
        "orthogroup_id": "og_1",
        "nucleotide_sequence": "ATGAAATAA",
        "amino_acid_sequence": "MK*",
    }
    group = {
        "id": "og_1",
        "member_count": 1,
        "members": [{"feature_svg_id": "fstable"}],
    }

    _validate_interactive_orthogroup_payload(
        EXAMPLES[0],
        {"features": [feature], "orthogroups": [group]},
    )

    with pytest.raises(ValueError, match="missing 1 orthogroup"):
        _validate_interactive_orthogroup_payload(
            EXAMPLES[0],
            {"features": [feature], "orthogroups": []},
        )

    with pytest.raises(ValueError, match="unresolved member"):
        _validate_interactive_orthogroup_payload(
            EXAMPLES[0],
            {
                "features": [feature],
                "orthogroups": [
                    {"id": "og_1", "members": [{"feature_svg_id": "wrong"}]}
                ],
            },
        )

    with pytest.raises(ValueError, match="unresolved member"):
        _validate_interactive_orthogroup_payload(
            EXAMPLES[0],
            {
                "features": [],
                "biological_features": [
                    {
                        "svg_id": "fstable",
                        "stable_svg_id": "fstable",
                        "record_idx": 0,
                        "nucleotide_sequence": "ATGAAATAA",
                    }
                ],
                "orthogroups": [
                    {
                        "id": "og_1",
                        "members": [
                            {"feature_svg_id": "wrong", "record_index": 0}
                        ],
                    }
                ],
            },
        )


def test_gallery_payload_keeps_hidden_orthogroup_members_in_biological_catalog() -> None:
    visible = {
        "recordKey": "record-1",
        "biologicalFeatureId": "fvisible",
        "nucleotide_sequence": "ATGAAATAA",
        "amino_acid_sequence": "MK*",
    }
    hidden = {
        "recordKey": "record-2",
        "biologicalFeatureId": "fhidden",
        "nucleotide_sequence": "ATGCCCTAA",
        "amino_acid_sequence": "MP*",
    }
    group = {
        "id": "og_1",
        "member_count": 2,
        "members": [
            {
                "recordKey": "record-1",
                "biologicalFeatureId": "fvisible",
            },
            {
                "recordKey": "record-2",
                "biologicalFeatureId": "fhidden",
            },
        ],
    }

    _validate_interactive_orthogroup_payload(
        EXAMPLES[0],
        {
            "features": [
                {
                    "svgId": "fvisible_record_1",
                    "recordKey": "record-1",
                    "biologicalFeatureId": "fvisible",
                }
            ],
            "biologicalFeatures": [visible, hidden],
            "orthogroups": [group],
        },
    )

    broken_hidden = dict(hidden, nucleotide_sequence="")
    with pytest.raises(ValueError, match="fhidden has no nucleotide sequence"):
        _validate_interactive_orthogroup_payload(
            EXAMPLES[0],
            {
                "features": [
                    {
                        "svgId": "fvisible_record_1",
                        "recordKey": "record-1",
                        "biologicalFeatureId": "fvisible",
                    }
                ],
                "biologicalFeatures": [visible, broken_hidden],
                "orthogroups": [group],
            },
        )


def test_gallery_session_features_seed_biological_catalog() -> None:
    feature = {
        "svgId": "fstable_record_1",
        "recordKey": "record-1",
        "biologicalFeatureId": "fstable",
    }
    biological = {
        "recordKey": "record-1",
        "biologicalFeatureId": "fstable",
        "stableFeatureId": "fstable",
        "anchorProfile": {
            "precision": "unavailable",
            "operator": "unknown",
            "partOrder": "ambiguous",
            "strand": "unstranded",
        },
    }
    hidden = {
        "recordKey": "record-2",
        "biologicalFeatureId": "fhidden",
        "stableFeatureId": "fhidden",
        "anchorProfile": {
            "precision": "unavailable",
            "operator": "unknown",
            "partOrder": "ambiguous",
            "strand": "unstranded",
        },
    }

    context = _session_interactive_context(
        {
            "results": [{"name": "result", "content": "<svg/>"}],
            "editorState": {
                "featureCatalog": {
                    "schema": 4,
                    "items": [
                        {
                            "resultIndex": 0,
                            "resultName": "result",
                            "recordKeys": ["record-1", "record-2"],
                            "features": [feature],
                            "biologicalFeatures": [biological, hidden],
                            "orthogroups": [],
                            "annotations": [],
                            "comparisonMatches": [],
                        }
                    ],
                }
            },
        }
    )

    # A schema-4 catalog reads as schema 5 without drawn selector values.
    assert list(context.features) == [{**feature, "drawnSelector": None}]
    assert list(context.biological_features) == [biological, hidden]


@pytest.mark.parametrize(
    (
        "example_id",
        "expected_groups",
        "expected_members",
        "expected_hidden_members",
    ),
    [
        # 576 groups and 2566 members: the Session as the current derivation stores it, after
        # the self-hit and normalization changes of #1497 (OV-2306).
        ("hepatoplasmataceae_orthogroup", 576, 2566, 0),
        ("majanivirus_orthogroup", 152, 826, 0),
    ],
)
def test_orthogroup_gallery_preserves_session_members_and_rendered_ids(
    example_id: str,
    expected_groups: int,
    expected_members: int,
    expected_hidden_members: int,
    load_cached_gallery_session: Callable[[Path], dict[str, object]],
    load_cached_svg_root: Callable[[Path], ET.Element],
) -> None:
    example = next(item for item in EXAMPLES if item.id == example_id)
    session = session_view(load_cached_gallery_session(example.session_path))
    root = load_cached_svg_root(example.gallery_svg_path)
    metadata = next(
        element
        for element in root.iter()
        if element.get("id") == "gbdraw-interactive-feature-metadata"
    )
    payload = json.loads(metadata.text or "{}")
    assert payload["schema"] == feature_catalog_module.INTERACTIVE_EMBED_SCHEMA
    assert len(payload["items"]) == 1
    item = payload["items"][0]
    session_catalog = session["editorState"]["featureCatalog"]
    assert session_catalog["schema"] == feature_catalog_module.FEATURE_CATALOG_SCHEMA
    session_item = session_catalog["items"][0]
    # The embed keeps the sequences (schema 5); without them it is the stored item.
    promoted = feature_catalog_module.promote_legacy_feature_catalog({**payload, "items": [item]})
    assert promoted["items"][0] == session_item

    features = item["features"]
    biological_features = item["biologicalFeatures"]
    svg_groups = item["orthogroups"]
    session_groups = session_item["orthogroups"]
    svg_members = [member for group in svg_groups for member in group["members"]]

    assert features
    assert biological_features
    assert len(svg_groups) == expected_groups == len(session_groups)
    assert len(svg_members) == expected_members

    def member_keys(
        groups: list[dict[str, object]],
    ) -> Counter[tuple[str, str, str]]:
        return Counter(
            (
                str(group["id"]),
                str(member["recordKey"]),
                str(member["biologicalFeatureId"]),
            )
            for group in groups
            for member in group["members"]  # type: ignore[index]
        )

    assert member_keys(svg_groups) == member_keys(session_groups)

    biological_by_key = {
        (
            str(feature["recordKey"]),
            str(feature["biologicalFeatureId"]),
        ): feature
        for feature in biological_features
    }
    assert len(biological_by_key) == len(biological_features)
    assert all(
        (
            str(member["recordKey"]),
            str(member["biologicalFeatureId"]),
        )
        in biological_by_key
        for member in svg_members
    )
    assert all(
        _catalog_nucleotide_sequence(
            biological_by_key[
                (
                    str(member["recordKey"]),
                    str(member["biologicalFeatureId"]),
                )
            ],
            item,
        )
        for member in svg_members
    )

    rendered_keys = {
        (
            str(feature["recordKey"]),
            str(feature["biologicalFeatureId"]),
        )
        for feature in features
    }
    hidden_members = [
        member
        for member in svg_members
        if (
            str(member["recordKey"]),
            str(member["biologicalFeatureId"]),
        )
        not in rendered_keys
    ]
    assert len(hidden_members) == expected_hidden_members
    dom_ids = {
        value
        for element in root.iter()
        for value in (element.get("id"), element.get("data-gbdraw-feature-id"))
        if value
    }
    assert all(
        str(feature["svgId"]) in dom_ids for feature in features
    )



def test_refresh_rewrites_retired_flags_in_the_recorded_cli_invocation(
    tmp_path: Path,
) -> None:
    invocation = {
        "schema": 1,
        "mode": "linear",
        "args": [
            "--protein_blastp_mode",
            "orthogroup",
            "--gbk",
            "A.gb",
            "--align_orthogroup_feature",
            "P1",
            "--losatp_threads",
            "2",
        ],
        "fileBindings": [{"argIndex": 3, "slot": "files.linearSeqs[0].gb", "name": "A.gb"}],
    }
    # A staged file the publication bridge wrote.
    path = _write_staged(tmp_path / "s.gbdraw", {"keep": [1, 2], "cliInvocation": invocation})

    refresh_gallery_sessions_module._canonicalize_recorded_cli_invocation(
        path, mode="linear", gallery_id="s"
    )

    session = refresh_gallery_sessions_module._read_session_file(path)
    assert session["keep"] == [1, 2]
    args = session["cliInvocation"]["args"]
    assert args == [
        "--losat",
        "losatp",
        "--losatp_mode",
        "similarity_groups",
        "--gbk",
        "A.gb",
        "--similarity_alignment_feature",
        "P1",
        "--losat_threads",
        "2",
    ]
    (binding,) = session["cliInvocation"]["fileBindings"]
    assert args[binding["argIndex"]] == "A.gb"


def _published_drawing(path: Path) -> dict[str, Any]:
    """The drawing a refreshed Session shows, as its one-drawing view: a
    Session 49 holds one drawing; a tracked Session 46-48 is its own view."""

    document = read_session_payload(path)
    return drawing_view(document) if "drawings" in document else document


def _stored_output_prefixes(session: dict[str, object]) -> tuple[object, object]:
    """The Output Prefix as the form field of the Result's mode slice and the
    render request store it."""

    mode = session["renderRequest"]["mode"]  # type: ignore[index]
    return (
        session["modes"][mode]["config"]["form"]["prefix"],  # type: ignore[index]
        session["renderRequest"]["output"]["prefix"],  # type: ignore[index]
    )


def _recorded_output(args: list[str]) -> str:
    (value,) = [
        args[index + 1] for index, arg in enumerate(args) if arg in {"-o", "--output"}
    ]
    return value


@pytest.mark.parametrize(
    "gallery_id",
    ["HmmtDNA_basic_circular", "HmmtDNA_ATskew", "lambda_basic_linear"],
)
def test_stored_session_refresh_publishes_gallery_id_and_input_file_names(
    gallery_id: str,
    tmp_path: Path,
) -> None:
    """The stored-Session route names the output and the inputs for the Gallery.

    A Generate after Load names its files after the stored Output Prefix, so the
    prefix is the Gallery id the card command uses, in the form field and the
    render request. The recorded invocation uses the id for ``-o`` and no
    maintainer-local path for an input.
    """

    source = _session_path(gallery_id)
    staged = tmp_path / source.name
    staged.write_bytes(source.read_bytes())
    destination = tmp_path / "published" / source.name
    destination.parent.mkdir()

    _refresh_one_session(staged, destination_path=destination)

    session = _published_drawing(destination)
    assert _stored_output_prefixes(session) == (gallery_id, gallery_id)
    args = session["cliInvocation"]["args"]
    assert _recorded_output(args) == gallery_id
    assert not [arg for arg in args if arg.startswith(("/", "~"))], args
    for binding in session["cliInvocation"]["fileBindings"]:
        assert args[binding["argIndex"]] == binding["name"]


def test_refresh_sets_every_stored_output_prefix() -> None:
    session = {
        "modes": {
            "circular": {"config": {"form": {"prefix": "out", "species": "kept"}}},
            "linear": {"config": {"form": {"prefix": "out"}}},
        },
        "renderRequest": {"mode": "circular", "output": {"prefix": "out", "format": "svg"}},
    }

    assert refresh_gallery_sessions_module._set_output_prefix(session, "card-id") == 3
    assert _stored_output_prefixes(session) == ("card-id", "card-id")
    assert session["modes"]["linear"]["config"]["form"]["prefix"] == "card-id"
    assert session["modes"]["circular"]["config"]["form"]["species"] == "kept"
    assert refresh_gallery_sessions_module._set_output_prefix(session, "card-id") == 0


def test_refresh_stores_one_record_sources_as_exactly_one() -> None:
    # The Web writes `all` for a Linear GenBank file without selector; the CLI
    # replay materializes a one-record file as `exactly_one`, and `finalize`
    # compares the two (OV-376). A file with more records keeps `all`.
    one = Path("tests/test_inputs/NC_001416.gb").read_bytes()

    def record(index: int) -> dict[str, object]:
        return {"recordKey": f"record-{index}", "cardinality": "all", "selector": None, "windows": [],
                "source": {"kind": "genbank", "resourceId": f"record-{index}-genbank"}}

    session = {
        "renderRequest": {"mode": "linear", "records": [record(1), record(2), {**record(3), "selector": {"kind": "recordIndex", "index": 0}}]},
        "resources": {
            f"record-{index}-genbank": {"encoding": "base64", "data": base64.b64encode(payload).decode()}
            for index, payload in ((1, one), (2, one + one), (3, one))
        },
    }

    assert refresh_gallery_sessions_module._materialize_one_record_sources(session) == 1
    assert [entry["cardinality"] for entry in session["renderRequest"]["records"]] == ["exactly_one", "all", "all"]
    assert refresh_gallery_sessions_module._materialize_one_record_sources(session) == 0


def test_refresh_stores_the_only_record_of_a_circular_source_without_selector() -> None:
    # The Web names the only record of a Circular GenBank file by its ID; the CLI
    # replay, which selects nothing, writes no selector, and `finalize` compares
    # the two. A selector of a file with more records, or of another ID, stays.
    one = Path("tests/test_inputs/NC_001416.gb").read_bytes()

    def record(index: int, value: str) -> dict[str, object]:
        return {"recordKey": f"record-{index}", "cardinality": "exactly_one",
                "selector": {"kind": "recordId", "value": value}, "windows": [],
                "source": {"kind": "genbank", "resourceId": f"record-{index}-genbank"}}

    session = {
        "renderRequest": {"mode": "circular", "records": [record(1, "NC_001416.1"), record(2, "NC_001416.1"), record(3, "other")]},
        "resources": {
            f"record-{index}-genbank": {"encoding": "base64", "data": base64.b64encode(payload).decode()}
            for index, payload in ((1, one), (2, one + one), (3, one))
        },
    }

    assert refresh_gallery_sessions_module._materialize_one_record_sources(session) == 1
    assert [entry["selector"] for entry in session["renderRequest"]["records"]] == [
        None, {"kind": "recordId", "value": "NC_001416.1"}, {"kind": "recordId", "value": "other"}
    ]
    assert refresh_gallery_sessions_module._materialize_one_record_sources(session) == 0


def _write_staged(path: Path, payload: dict[str, Any]) -> Path:
    """A staged Session file of the refresh holding ``payload`` and no resources."""

    refresh_gallery_sessions_module._write_staged_session(path, {**payload, "resources": {}})
    return path


def _write_invocation(tmp_path: Path, args: list[str], bindings: list[dict[str, object]]) -> Path:
    return _write_staged(
        tmp_path / "session.gbdraw",
        {"cliInvocation": {"schema": 1, "mode": "circular", "args": args, "fileBindings": bindings}},
    )


def test_recorded_invocation_uses_gallery_id_and_input_file_names(
    tmp_path: Path,
) -> None:
    root = Path(refresh_gallery_sessions_module.REPO_ROOT)
    inside = root / "tests" / "test_inputs" / "HmmtDNA.gbk"
    # Recorded in another checkout of the repository (a maintainer's machine).
    foreign = "/mnt/c/Users/someone/GitHub/gbdraw/tests/test_inputs/NC_001416.gb"
    path = _write_invocation(
        tmp_path,
        ["--gbk", str(inside), foreign, "-o", "/tmp/work/old", "--labels", "out"],
        [
            {"argIndex": 1, "slot": "files.c_gb", "name": "HmmtDNA.gbk"},
            {"argIndex": 2, "slot": "files.c_gb2", "name": "NC_001416.gb"},
        ],
    )

    refresh_gallery_sessions_module._canonicalize_recorded_cli_invocation(
        path, mode="circular", gallery_id="card-id"
    )

    assert refresh_gallery_sessions_module._read_session_file(path)["cliInvocation"]["args"] == [
        "--gbk",
        "HmmtDNA.gbk",
        "NC_001416.gb",
        "-o",
        "card-id",
        "--labels",
        "out",
    ]


def test_recorded_invocation_keeps_relative_inputs(tmp_path: Path) -> None:
    path = _write_invocation(
        tmp_path,
        ["--output=old", "--gbk", "HmmtDNA.gbk"],
        [{"argIndex": 2, "slot": "files.c_gb", "name": "HmmtDNA.gbk"}],
    )

    refresh_gallery_sessions_module._canonicalize_recorded_cli_invocation(
        path, mode="circular", gallery_id="card-id"
    )

    assert refresh_gallery_sessions_module._read_session_file(path)["cliInvocation"]["args"] == [
        "--output=card-id",
        "--gbk",
        "HmmtDNA.gbk",
    ]


@pytest.mark.parametrize(
    "outside",
    ["/tmp/elsewhere/HmmtDNA.gbk", "/home/someone/data/gbdraw/tests/missing.gbk", "C:\\data\\HmmtDNA.gbk"],
)
def test_recorded_invocation_rejects_an_input_outside_the_repository(
    outside: str,
    tmp_path: Path,
) -> None:
    path = _write_invocation(
        tmp_path,
        ["--gbk", outside, "-o", "x"],
        [{"argIndex": 1, "slot": "files.c_gb", "name": "HmmtDNA.gbk"}],
    )

    with pytest.raises(ValueError, match="outside the repository"):
        refresh_gallery_sessions_module._canonicalize_recorded_cli_invocation(
            path, mode="circular", gallery_id="card-id"
        )


def test_declared_command_invocation_keeps_its_declared_inputs(tmp_path: Path) -> None:
    path = _write_invocation(
        tmp_path,
        ["--gbk", "/elsewhere/in.gbk", "-o", "old"],
        [{"argIndex": 1, "slot": "files.c_gb", "name": "in.gbk"}],
    )

    refresh_gallery_sessions_module._canonicalize_recorded_cli_invocation(
        path, mode="circular", gallery_id="card-id", declared_command=True
    )

    assert refresh_gallery_sessions_module._read_session_file(path)["cliInvocation"]["args"] == [
        "--gbk",
        "/elsewhere/in.gbk",
        "-o",
        "card-id",
    ]


def test_feature_sources_of_a_session_come_from_its_record_resources() -> None:
    # A card lists the files its records read, found by each record's source
    # resource IDs and named as the user chose them
    # (webFiles.resourceOriginalNames), whatever their suffix: a gzip-compressed
    # GenBank file, a .genbank file, and a GFF3 file with its FASTA. A file two
    # records read is listed once; a table no record reads is not listed.
    session = {
        "renderRequest": {
            "records": [
                {"recordKey": "record-1", "source": {"kind": "genbank", "resourceId": "record-1-genbank"}},
                {"recordKey": "record-2", "source": {"kind": "genbank", "resourceId": "record-2-genbank"}},
                {"recordKey": "record-3", "source": {"kind": "genbank", "resourceId": "record-3-genbank"}},
                {"recordKey": "record-4", "source": {"kind": "genbank", "resourceId": "record-3-genbank"}},
                {
                    "recordKey": "record-5",
                    "source": {"kind": "gff_fasta", "gffResourceId": "record-5-gff", "fastaResourceId": "record-5-fasta"},
                },
            ]
        },
        "webFiles": {
            "resourceOriginalNames": {
                "colors-default-colors-file": "colors-default-colors.tsv",
                "record-2-genbank": "second.genbank",
                "record-1-genbank": "first.gbk",
                "record-3-genbank": "draft_genomic.gbff.gz",
                "record-5-gff": "annotation.gff3",
                "record-5-fasta": "genome.fna",
            }
        },
    }

    assert gallery_assets_module._session_feature_sources(session) == [
        "first.gbk",
        "second.genbank",
        "draft_genomic.gbff.gz",
        "genome.fna",
        "annotation.gff3",
    ]


def test_gallery_session_refresh_keeps_the_session_created_at(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    tracked = tmp_path / "kept.gbdraw"
    original = {"format": "gbdraw-session", "createdAt": "2026-01-02T03:04:05+00:00", "title": "old"}
    tracked.write_bytes(gzip.compress(json.dumps(original).encode("utf-8"), mtime=0))

    monkeypatch.setattr(refresh_gallery_sessions_module, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(refresh_gallery_sessions_module, "SESSION_ROOT", tmp_path)
    monkeypatch.setattr(refresh_gallery_sessions_module, "_session_path", lambda name: tmp_path / name)
    monkeypatch.setattr(refresh_gallery_sessions_module, "load_session", lambda path: {"path": str(path)})
    monkeypatch.setattr(
        refresh_gallery_sessions_module, "_validate_staged_gallery_session", lambda *_args, **_kwargs: None
    )
    refresh_count = 0

    def fake_refresh(session_path: Path, *, destination_path: Path | None = None) -> None:
        # Each replay stamps the time it ran, as the CLI Session writer does.
        nonlocal refresh_count
        refresh_count += 1
        assert destination_path is not None
        refreshed = {**original, "createdAt": f"2026-10-19T00:00:0{refresh_count}+00:00", "title": "new"}
        destination_path.write_bytes(
            gzip.compress(json.dumps(refreshed).encode("utf-8"), mtime=refresh_count)
        )

    monkeypatch.setattr(refresh_gallery_sessions_module, "_refresh_one_session", fake_refresh)

    refresh_gallery_sessions_module.refresh_gallery_sessions((tracked.name,))
    first_run = tracked.read_bytes()
    refresh_gallery_sessions_module.refresh_gallery_sessions((tracked.name,))

    refreshed = refresh_gallery_sessions_module._read_session_file(tracked)
    assert refreshed["createdAt"] == original["createdAt"]
    assert refreshed["title"] == "new"
    assert tracked.read_bytes() == first_run


def test_staged_gallery_validator_requires_one_drawn_drawing(tmp_path: Path) -> None:
    """The staged Session is checked against the one-drawn-drawing rule the Web reads from the generator."""

    from gbdraw.session_drawings import _drawings_document

    view = {"createdAt": "2026-01-02T00:00:00Z", **_staged_geometry_session(mode="linear", records=None)}
    # The last drawing is open, so the shown drawing has one answer and the count rule speaks.
    two_drawn = _drawings_document(
        [view, view], ids=["linear", "linear-2"], names=["Linear", "Linear 2"], active=1, project_views=[view, view]
    )

    with pytest.raises(ValueError, match="shows 1 drawn drawing; this one has 2"):
        _validate_staged_gallery_session_49(tmp_path / "two-drawn.gbdraw", two_drawn)


def test_gallery_session_keeps_a_render_only_for_its_shown_drawing() -> None:
    """A tutorial that creates its shown drawing from another keeps that one undrawn.

    The refresh leaves every drawing but the one the Web app opens without a
    render, as the Web leaves a drawing without a Result set, so the Session
    meets the one-drawn-drawing rule; a Session that meets it is left as it is.
    """

    from gbdraw.session_drawings import _drawings_document

    view = {
        "createdAt": "2026-01-02T00:00:00Z",
        **_staged_geometry_session(mode="linear", records=None),
        "runMetadata": {"tool": "gbdraw"},
        "cliInvocation": {"argv": ["gbdraw", "linear"]},
    }
    document = _drawings_document(
        [view, view], ids=["linear", "linear-2"], names=["Linear", "Linear 2"], active=1, project_views=[view, view]
    )
    shown_before = copy.deepcopy(document["drawings"][1])

    assert refresh_gallery_sessions_module._keep_render_of_shown_drawing(document) == 1

    reference, shown = document["drawings"]
    assert reference["renderRequest"] is None
    assert reference["results"] == []
    assert reference["editorState"]["featureCatalog"] is None
    assert "runMetadata" not in reference and "cliInvocation" not in reference
    assert shown == shown_before
    assert refresh_gallery_sessions_module._gallery_view(document)[1] == "linear-2"
    assert refresh_gallery_sessions_module._keep_render_of_shown_drawing(document) == 0


def test_refreshed_gallery_session_keeps_the_drawing_its_tutorial_starts_in() -> None:
    """The publication writes the shown drawing alone; the refresh puts the others back, undrawn.

    A Find in other files tutorial starts in a reference drawing and creates
    the shown one from it; its capture replays the steps in the reference
    drawing, so the refreshed Session keeps it, without a render, in its place.
    A Session of one drawing is the finalized Session as it is.
    """

    from gbdraw.session_drawings import _drawings_document

    view = {
        "createdAt": "2026-01-02T00:00:00Z",
        **_staged_geometry_session(mode="linear", records=None),
        "runMetadata": {"tool": "gbdraw"},
    }
    source = _drawings_document(
        [view, view], ids=["linear", "linear-2"], names=["Linear", "Linear 2"], active=1, project_views=[view, view]
    )
    finalized_view = {**view, "runMetadata": {"tool": "gbdraw", "refreshed": True}}
    finalized = _drawings_document(
        [finalized_view], ids=["linear-2"], names=["Linear 2"], active=0, project_views=[finalized_view]
    )

    refreshed = refresh_gallery_sessions_module._with_source_drawings(finalized, source)

    assert [drawing["id"] for drawing in refreshed["drawings"]] == ["linear", "linear-2"]
    assert refreshed["ui"]["activeDrawingId"] == "linear-2"
    reference, shown = refreshed["drawings"]
    assert reference["renderRequest"] is None and reference["results"] == []
    assert shown["runMetadata"] == {"tool": "gbdraw", "refreshed": True}
    one = _drawings_document([view], ids=["linear"], names=["Linear"], active=0, project_views=[view])
    assert refresh_gallery_sessions_module._with_source_drawings(finalized, one) is finalized


def test_refreshed_gallery_session_keeps_the_resources_only_a_kept_drawing_names(tmp_path: Path) -> None:
    """The publication writes the shown drawing's resources alone; the refresh
    brings back, by resource ID, those only the kept reference drawing names,
    and keeps no resource that no drawing names."""

    from gbdraw.session_drawings import _drawing_view, write_session_drawings
    from gbdraw.session_resources import drawing_resource_ids

    read = refresh_gallery_sessions_module._read_session_file
    source = read(_session_path("vibrio_parahaemolyticus_pva1"))
    reference, shown = source["drawings"]
    # The reference drawing's File 1 reads a file the created drawing does not use.
    source["resources"]["record-9-genbank"] = copy.deepcopy(source["resources"]["record-1-genbank"])
    source["webFiles"]["resourceOriginalNames"]["record-9-genbank"] = "reference-only.gbk"
    reference["webFiles"]["bindings"]["linearSeqs"][0]["gb"]["resourceId"] = "record-9-genbank"
    finalized_view = _drawing_view(source, shown)
    refresh_gallery_sessions_module._keep_resources(finalized_view, drawing_resource_ids(finalized_view))
    finalized = write_session_drawings([finalized_view], ids=[shown["id"]], names=[shown["name"]])
    assert "record-9-genbank" not in finalized["resources"]
    # A resource no drawing names, with its original name, in both documents.
    for document in (source, finalized):
        document["resources"]["unnamed-table"] = copy.deepcopy(source["resources"]["colors-color-table-file"])
        document["webFiles"]["resourceOriginalNames"]["unnamed-table"] = "unnamed.tsv"

    refreshed = refresh_gallery_sessions_module._with_source_drawings(finalized, source)

    assert refreshed["webFiles"]["resourceOriginalNames"]["record-9-genbank"] == "reference-only.gbk"
    assert "unnamed-table" not in refreshed["resources"]
    assert "unnamed-table" not in refreshed["webFiles"]["resourceOriginalNames"]
    named = set().union(*(drawing_resource_ids(_drawing_view(refreshed, drawing)) for drawing in refreshed["drawings"]))
    assert set(refreshed["resources"]) == named
    assert set(refreshed["webFiles"]["resourceOriginalNames"]) <= named
    refresh_gallery_sessions_module._write_session_file(tmp_path / "refreshed.gbdraw", refreshed)


def test_refreshed_gallery_session_stores_written_file_metadata_in_a_kept_drawing() -> None:
    """The refresh gives a kept drawing's files the metadata gbdraw's writer
    stores, as it does the shown drawing's: the Web saved the reference
    drawing with each upload's media type guess and modification time."""

    from gbdraw.session_drawings import _drawing_view, write_session_drawings
    from tests.test_gallery_session_file_metadata import machine_file_metadata

    source = refresh_gallery_sessions_module._read_session_file(_session_path("vibrio_parahaemolyticus_pva1"))
    reference, shown = source["drawings"]
    reference["webFiles"]["bindings"]["linearSeqs"][0]["gb"].update(type="", lastModified=1794337444533)
    finalized = write_session_drawings([_drawing_view(source, shown)], ids=[shown["id"]], names=[shown["name"]])
    assert machine_file_metadata(source)

    refreshed = refresh_gallery_sessions_module._with_source_drawings(finalized, source)

    assert machine_file_metadata(refreshed) == []


@pytest.mark.parametrize(
    ("active", "drawn", "message"),
    [
        # Both drawn and the reference open: the Gallery would show the whole reference.
        (0, ("linear", "linear-2"), "linear-2 after it is drawn too"),
        # The opened drawing has no render; another one has.
        (1, ("linear",), "but it has no render"),
    ],
    ids=["reference-open-both-drawn", "opened-drawing-undrawn"],
)
def test_gallery_refresh_refuses_a_session_without_one_shown_drawing(
    active: int, drawn: tuple[str, ...], message: str
) -> None:
    """One rule names the drawing a refresh shows and keeps drawn: the drawing
    the Web app opens, with a render and no drawn drawing after it."""

    from gbdraw.session_drawings import _drawings_document

    view = _staged_geometry_session(mode="linear", records=None)
    undrawn = {**view, "renderRequest": None, "results": [], "ui": {**view.get("ui", {}), "mode": "linear"}}
    views = [view if drawing_id in drawn else undrawn for drawing_id in ("linear", "linear-2")]
    document = _drawings_document(
        views, ids=["linear", "linear-2"], names=["Linear", "Linear 2"], active=active, project_views=views
    )

    for reader in (
        refresh_gallery_sessions_module._keep_render_of_shown_drawing,
        refresh_gallery_sessions_module._gallery_view,
    ):
        with pytest.raises(ValueError, match=message):
            reader(copy.deepcopy(document))


def test_staged_gallery_validator_requires_the_linear_comparison_plan_through_validate_session(
    tmp_path: Path,
) -> None:
    """A staged Linear draft without ``linearComparisonPlan`` is refused by the Session validator itself."""

    session = _staged_geometry_session(mode="linear", records=None)
    session["modes"] = {"linear": {"config": {"linearRecordLayout": {}}}}

    from gbdraw.exceptions import ValidationError

    with pytest.raises(ValidationError, match="Current Web comparison draft requires config.linearComparisonPlan"):
        _validate_staged_gallery_session(tmp_path / "no-plan.gbdraw", session)


def test_publication_bridge_reads_and_writes_session_files(
    tmp_path: Path,
) -> None:
    """The Node bridge reads a Session file and writes one; the tool checks it
    when it writes the Session file it publishes."""

    import os

    source = _session_path("HmmtDNA_basic_circular")
    output = tmp_path / "prepared.gbdraw"
    refresh_gallery_sessions_module._run_publication_bridge("prepare", source, output, env=dict(os.environ))

    assert output.read_bytes().startswith(b"PK\x03\x04")
    session_file = tmp_path / "published.gbdraw"
    refresh_gallery_sessions_module._write_session_file(
        session_file, refresh_gallery_sessions_module._read_session_file(output)
    )
    assert session_file.read_bytes().startswith(b"PK\x03\x04")
    assert load_session(session_file)["resources"] == load_session(source)["resources"]


def test_every_gallery_session_writer_writes_one_number_text(tmp_path: Path) -> None:
    """OV-3370: the bridge's write and the tools' Python edits give a Session one JSON text.

    The bridge wrote the text of `JSON.stringify` (`0.00001`) and a later edit through Python
    (`1e-05`), so a Session's bytes depended on which step wrote it last. Both write the Session
    file through `_write_staged_session`.
    """

    import os

    from tests.utils.session_files import read_session_text

    output = tmp_path / "prepared.gbdraw"
    refresh_gallery_sessions_module._run_publication_bridge(
        "prepare",
        _session_path("HmmtDNA_basic_circular"),
        output,
        env=dict(os.environ),
    )
    text = read_session_text(output)

    # The Session's E-value cutoff, 0.00001, in Python's text.
    assert '"evalue":1e-05' in text and '"evalue":0.00001' not in text
    edited = tmp_path / "edited.gbdraw"
    refresh_gallery_sessions_module._write_staged_session(
        edited, refresh_gallery_sessions_module._read_session_file(output)
    )
    assert read_session_text(edited) == text


def _losat_result(query: str, subject: str, runtime: dict[str, object] | None, text: str) -> dict[str, object]:
    from gbdraw.comparisons.losat_jobs import losat_fasta_text, sha256_text

    return {
        "kind": "raw-losat", "schema": 2, "identityKind": "nucleotide", "program": "blastn",
        "flow": "circular-conservation", "outfmt": "6", "args": ["--task", "megablast"],
        "key": f"{query[:4]}-{subject[:4]}", "filename": f"{query[:4]}-{subject[:4]}.tsv", "text": text,
        "queryCanonicalHash": sha256_text(losat_fasta_text("q1", query)),
        "subjectCanonicalHash": sha256_text(losat_fasta_text("s1", subject)),
        **({} if runtime is None else {"runtime": runtime}),
    }


def _shipped_losat_version() -> str:
    """The version the Web app records beside a search (its LOSAT build record)."""

    build = json.loads((Path(__file__).parents[1] / "gbdraw" / "web" / "wasm" / "losat" / "losat-build.json").read_text())
    return str(build["version"])


def test_refresh_searches_again_every_losat_result_the_shipped_losat_did_not_make(tmp_path: Path) -> None:
    """D5, D6: a result with no runtime record, of another build, or of a CLI LOSAT is searched again,
    protein results included; one the shipped LOSAT made is not."""

    import os

    from tools.refresh_gallery_sessions import _losat_results_to_search

    shipped = _shipped_losat_version()
    runtimes: list[dict[str, object] | None] = [
        None,
        {"kind": "losat", "source": "wasm", "version": None, "program": "blastp"},
        {"kind": "losat", "source": "wasm", "version": "0.2.0+000000000000", "program": "blastp"},
        {"kind": "losat", "source": "wasm", "version": shipped, "program": "blastp"},
        {"kind": "losat", "source": "managed", "version": "0.2.0", "program": "blastp"},
        {"kind": "losat", "source": "explicit", "version": shipped, "program": "blastp"},
    ]
    entries = [
        {"program": "blastp", "key": str(index), **({} if runtime is None else {"runtime": runtime})}
        for index, runtime in enumerate(runtimes)
    ]
    searched = _losat_results_to_search({"losatCache": {"entries": entries}}, tmp_path, env=dict(os.environ))
    assert [entry["key"] for entry in searched] == ["0", "1", "2", "4", "5"]


_STUB_SHIPPED_LOSAT = """#!{python}
import json, sys
args = sys.argv[1:]
if args == ["--version"]:
    print("losat stub")
    sys.exit(0)
if len(args) == 2 and args[1] == "-help":
    sys.exit(0)
def ids(path):
    with open(path, encoding="utf-8") as handle:
        return [line[1:].split()[0] for line in handle if line.startswith(">")]
query, subject = ids(args[args.index("-query") + 1]), ids(args[args.index("-subject") + 1])
with open({log!r}, "a", encoding="utf-8") as handle:
    handle.write(json.dumps({{"program": args[0], "runtime": json.loads({runtime!r}), "query": query, "subject": subject}}) + "\\n")
for query_id in query:
    for subject_id in subject:
        print("\\t".join([query_id, subject_id, "90.000", "10", "2", "0", "1", "10", "1", "10", "1e-20", "90"]))
"""


def _cli_protein_session(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> tuple[dict[str, Any], list[tuple[list[str], list[str]]], Path, dict[str, str]]:
    """A Session's one drawing whose protein results an older LOSAT made (two 2-record files, batched), the
    CLI planner's batch jobs, and the log and runtime record of a stub shipped LOSAT the refresh then runs."""

    import gbdraw.comparisons.losat_runtime as runtime_module
    from gbdraw.linear import linear_main
    from tests.test_losatp_source_batching import INPUTS, _fake_losat, _fasta_ids, _searches
    from tools.refresh_gallery_sessions import _gallery_view

    for cache in ("_RUNTIME_VERSIONS", "_HELP_TEXTS", "_TASK_VALUES"):
        monkeypatch.setattr(runtime_module, cache, {})
    for name, records in (("two.gbk", ("BGC0000708", "BGC0000709")), ("other.gbk", ("BGC0000711", "BGC0000712"))):
        (tmp_path / name).write_text("".join((INPUTS / f"{record}.gbk").read_text() for record in records))
    table = tmp_path / "records.tsv"
    table.write_text(
        "gbk\trecord_id\n"
        + "".join(f"{tmp_path / name}\t{record}\n" for name, record in (
            ("two.gbk", "BGC0000708"), ("two.gbk", "BGC0000709"),
            ("other.gbk", "BGC0000711"), ("other.gbk", "BGC0000712"),
        ))
    )
    old_losat, old_log = _fake_losat(tmp_path / "old")
    prefix = tmp_path / "old" / "out"
    linear_main([
        "--records_table", str(table), "--losat", "losatp", "--losatp_mode", "similarity_groups",
        "--losat_bin", old_losat, "--losat_threads", "1", "-o", str(prefix), "-f", "svg", "--save_session",
    ])
    planner_jobs = sorted(
        (_fasta_ids(search["query"]), _fasta_ids(search["subject"])) for search in _searches(old_log)
    )
    session = _gallery_view(read_session_payload(prefix.with_suffix(".gbdraw")))[0]
    _reopen_for_publication(Path("protein.gbdraw"), session)
    assert any(entry.get("searchContext") for entry in session["losatCache"]["entries"])

    log = tmp_path / "shipped.jsonl"
    shipped = {"kind": "losat", "source": "wasm", "version": "0.2.0+stub", "program": "blastp"}
    stub = tmp_path / "shipped" / "losat"
    stub.parent.mkdir()
    stub.write_text(_STUB_SHIPPED_LOSAT.format(python=sys.executable, log=str(log), runtime=json.dumps(shipped)))
    stub.chmod(0o755)
    monkeypatch.setattr(
        refresh_gallery_sessions_module, "_shipped_losat_executable", lambda directory: (stub, log), raising=False
    )
    return session, planner_jobs, log, shipped


def test_refresh_searches_a_protein_result_again_through_the_protein_planner(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """D-273: protein results of another LOSAT are searched again by the protein planner's replay, with the
    LOSAT the Web app ships: its batch jobs (two records per side), its split rows, under the stored keys,
    with the runtime record the shipped LOSAT writes. Under that same runtime, other rows are refused."""

    import os

    from tools.refresh_gallery_sessions import _search_stale_losat_results

    session, planner_jobs, log, shipped = _cli_protein_session(tmp_path, monkeypatch)
    entries = session["losatCache"]["entries"]
    stored = [(entry["key"], entry["text"]) for entry in entries]
    env = dict(os.environ)
    (tmp_path / "update").mkdir()
    assert _search_stale_losat_results(session, tmp_path / "update", env=env) == len(entries)

    jobs = [json.loads(line) for line in log.read_text().splitlines()]
    # The planner's batch jobs, not one search per stored pair.
    assert sorted((job["query"], job["subject"]) for job in jobs) == planner_jobs
    assert len(jobs) < len(entries)
    assert any(len(job["query"]) > 1 and len(job["subject"]) > 1 for job in jobs)
    # Each stored key holds its own pair's rows of the new batch output.
    assert [(entry["key"], entry["text"]) for entry in entries] == [
        (key, text.replace("\t80.000\t", "\t90.000\t")) for key, text in stored
    ]
    assert all(entry["runtime"] == shipped for entry in entries)

    # Under the version that made them, other rows are a defect, for protein rows too.
    entries[0]["text"] = "other rows\n"
    (tmp_path / "same").mkdir()
    with pytest.raises(ValueError, match="than the same version stored"):
        _search_stale_losat_results(session, tmp_path / "same", env=env)


def test_refresh_leaves_out_a_protein_result_no_plan_reads(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """D-274: a stored protein result of another setting (other args beside the same pair), which no plan of
    the Session looks up, is left out of the refreshed Session and printed; the plan's results are searched."""

    import os

    from tools.refresh_gallery_sessions import _search_stale_losat_results

    session, _planner_jobs, _log, shipped = _cli_protein_session(tmp_path, monkeypatch)
    entries = session["losatCache"]["entries"]
    planned = [entry["key"] for entry in entries]
    unread = {
        **copy.deepcopy(entries[0]),
        "key": f"{entries[0]['key']}-max-hsps",
        "filename": "unread.losatp.tsv",
        "args": ["--max-hsps-per-subject", "1", *entries[0]["args"]],
    }
    entries.append(unread)
    (tmp_path / "update").mkdir()
    assert _search_stale_losat_results(session, tmp_path / "update", env=dict(os.environ)) == len(planned)

    assert [entry["key"] for entry in session["losatCache"]["entries"]] == planned
    assert all(entry["runtime"] == shipped for entry in session["losatCache"]["entries"])
    printed = [line for line in capsys.readouterr().out.splitlines() if line.startswith("left out")]
    assert printed == [
        f"left out LOSAT result {unread['key']} (unread.losatp.tsv, args {unread['args']}): no plan reads it"
    ]


def test_refresh_refuses_a_protein_result_the_plan_looks_up_but_does_not_store(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """D-274: a stored protein key the replay's plan looks up, but under which it stores no result, is
    refused, never left out: which keys a plan reads comes from its lookups, not from the rows it returns."""

    import os

    from gbdraw.comparisons.losat_runtime import LosatRawCache
    from tools.refresh_gallery_sessions import _search_stale_losat_results

    session, *_ = _cli_protein_session(tmp_path, monkeypatch)
    lost = session["losatCache"]["entries"][0]
    store = LosatRawCache._store_entry

    def store_all_but_lost(cache: LosatRawCache, key: str, entry: dict[str, object]) -> None:
        if key != lost["key"]:
            store(cache, key, entry)

    monkeypatch.setattr(LosatRawCache, "_store_entry", store_all_but_lost)
    (tmp_path / "update").mkdir()
    with pytest.raises(ValueError, match=rf"looks up {re.escape(lost['filename'])} but stores no result under it"):
        _search_stale_losat_results(session, tmp_path / "update", env=dict(os.environ))


def test_the_shipped_losat_answers_the_protein_planner_as_a_losat_command_line(tmp_path: Path) -> None:
    """The replay's LOSAT (D-273) is the Wasm the Web app ships: it names its build, lists the search options
    Generate passes (the planner then gives each subject genome its database size), prints only rows, and
    logs the runtime record Generate writes beside them."""

    from tools.refresh_gallery_sessions import _shipped_losat_executable

    executable, log = _shipped_losat_executable(tmp_path)
    shipped = {"kind": "losat", "source": "wasm", "version": _shipped_losat_version(), "program": "blastp"}

    def run(*args: str) -> str:
        return subprocess.run([str(executable), *args], check=True, capture_output=True, text=True).stdout

    assert run("--version") == f"losat {shipped['version']}\n"
    assert "  -dbsize\n" in run("blastp", "-help")
    protein = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRL"
    (tmp_path / "q.fa").write_text(f">a\n{protein}\n")
    (tmp_path / "s.fa").write_text(f">b\n{protein[5:]}\n")
    rows = run(
        "blastp", "-query", str(tmp_path / "q.fa"), "-subject", str(tmp_path / "s.fa"),
        "-outfmt", "6 qseqid sseqid pident", "-dbsize", "1000", "-num_threads", "2",
    )
    assert rows == "a\tb\t100.000\n"
    assert [json.loads(line) for line in log.read_text().splitlines()] == [{"program": "blastp", "runtime": shipped}]


def test_refresh_takes_the_rows_of_a_losat_update(tmp_path: Path) -> None:
    """A stored result the shipped LOSAT did not make is searched with it again. Rows of another LOSAT
    version are replaced (D5) unless a resource holds them; rows of the same version must stay."""

    import os
    import random

    from tools.refresh_gallery_sessions import _search_stale_losat_results

    bases = random.Random(1893)
    subject = "".join(bases.choice("ACGT") for _ in range(2000))
    query = subject[500:1100]
    old_build = {"kind": "losat", "source": "wasm", "version": "0.2.0+000000000000", "program": "blastn"}
    cli = {"kind": "losat", "source": "explicit", "version": "0.2.0", "program": "blastn"}
    session: dict[str, Any] = {
        "resources": {
            "query": {"name": "q.fna", "data": f">q1\n{query}\n"},
            "subject": {"name": "s.fna", "data": base64.b64encode(f">s1 x\n{subject}\n".encode()).decode(), "encoding": "base64"},
            "poly-a": {"name": "a.fna", "data": f">q1\n{'A' * 40}\n"},
            "poly-c": {"name": "c.fna", "data": f">s1\n{'C' * 40}\n"},
        },
        "losatCache": {"entries": [
            _losat_result(query, subject, old_build, "q1\ts1\told rows\n"),
            _losat_result("A" * 40, "C" * 40, cli, "kept"),
        ]},
    }
    env = dict(os.environ)

    # A resource drawn from the old rows (a ring's table) cannot follow new ones.
    held = copy.deepcopy(session)
    held["resources"]["ring"] = {"name": "ring.tsv", "data": "q1\ts1\told rows\n"}
    (tmp_path / "held").mkdir()
    name = re.escape(str(session["losatCache"]["entries"][0]["filename"]))
    with pytest.raises(ValueError, match=rf"for {name}, and the Session draws ring from the old rows"):
        _search_stale_losat_results(held, tmp_path / "held", env=env)
    # A result stored without a runtime record names no version, never "None".
    del held["losatCache"]["entries"][0]["runtime"]
    (tmp_path / "held-unversioned").mkdir()
    with pytest.raises(ValueError, match=rf"than the stored rows \(no LOSAT version recorded\) for {name}, and"):
        _search_stale_losat_results(held, tmp_path / "held-unversioned", env=env)

    (tmp_path / "update").mkdir()
    assert _search_stale_losat_results(session, tmp_path / "update", env=env) == 2
    updated, cli_made = session["losatCache"]["entries"]
    shipped = {"kind": "losat", "source": "wasm", "version": _shipped_losat_version(), "program": "blastn"}
    assert updated["runtime"] == cli_made["runtime"] == shipped
    assert updated["text"].startswith("q1\ts1\t100.000\t600\t")
    # A CLI LOSAT made it, and the shipped one finds nothing between these sequences.
    assert cli_made["text"] == ""

    # Under the version that made them, other rows are a defect.
    updated["runtime"] = {**shipped, "source": "explicit"}
    updated["text"] = "q1\ts1\tother rows\n"
    (tmp_path / "same").mkdir()
    with pytest.raises(ValueError, match=rf"gives other rows for {name} than the same version stored"):
        _search_stale_losat_results(session, tmp_path / "same", env=env)

    # A searched sequence that no resource holds whole cannot be searched again.
    updated["runtime"] = old_build
    updated["queryCanonicalHash"] = "0" * 64
    (tmp_path / "missing").mkdir()
    with pytest.raises(ValueError, match="no whole file or record"):
        _search_stale_losat_results(session, tmp_path / "missing", env=env)


def test_refresh_gives_every_gallery_file_the_writers_metadata() -> None:
    """OV-3331: a Web-saved Gallery Session kept each upload's browser metadata (a media type
    guessed from the name, the file's modification time); the refresh stores the writer's."""

    session = {
        "resources": {
            "record-1-genbank": {"kind": "genbank", "type": "application/x-gameboy-rom", "lastModified": 1792769561077},
            "depth": {"kind": "depth-track-file", "type": "text/tab-separated-values", "lastModified": 1794131353048},
            "table": {"kind": "canonical-tsv", "type": "text/tab-separated-values", "lastModified": 0},
        },
        "webFiles": {"bindings": {"linearSeqs": [{"gb": {
            "resourceId": "record-1-genbank", "name": "AP027078.gb",
            "type": "application/x-gameboy-rom", "lastModified": 1792769561077,
        }}]}},
    }

    changed = refresh_gallery_sessions_module._store_written_file_metadata(session)

    assert changed == 3
    resources = session["resources"]
    assert {key: (value["type"], value["lastModified"]) for key, value in resources.items()} == {
        "record-1-genbank": ("application/octet-stream", 0),
        "depth": ("application/octet-stream", 0),
        "table": ("text/tab-separated-values", 0),
    }
    binding = session["webFiles"]["bindings"]["linearSeqs"][0]["gb"]
    assert (binding["type"], binding["lastModified"], binding["name"]) == ("application/octet-stream", 0, "AP027078.gb")
    assert refresh_gallery_sessions_module._store_written_file_metadata(session) == 0
