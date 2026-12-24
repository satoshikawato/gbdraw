from __future__ import annotations

import ast
from dataclasses import replace
import inspect
from pathlib import Path
from types import SimpleNamespace

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame
from svgwrite import Drawing

import gbdraw.api.request_render as request_render_module
import gbdraw.api.diagram as diagram_module
import gbdraw.api.io as api_io_module
import gbdraw.configurators.features as feature_configurator_module
import gbdraw.render.interactive_context as interactive_context_module
from gbdraw.analysis.collinearity import CollinearityResult, LosslessCollinearityParameters
from gbdraw.analysis.protein_colinearity import (
    OrthogroupMember,
    OrthogroupResult,
    ProteinBlastpResult,
    build_protein_losat_cache_key,
    build_protein_losat_pair_identity,
    extract_web_stable_cds_proteins,
)
from gbdraw.api.options import (
    CircularDiagramOptions,
    CircularMultiRecordOptions,
    ColorOptions,
    LinearDiagramOptions,
    LinearMultiRecordOptions,
    LosatSearchOptions,
)
from gbdraw.api.request_render import (
    CircularBatchRenderResult,
    CurrentRequestArtifacts,
    PreparedCircularBatchRequest,
    CircularRequestPlan,
    LinearRequestPlan,
    PreparedDiagramRequest,
    build_request_plan_diagram,
    build_prepared_interactive_context,
    build_request_diagram,
    normalize_request_records,
    resolve_request_records,
    plan_request,
    plan_circular_request,
    plan_circular_batch_request,
    plan_linear_request,
    render_request,
)
from gbdraw.api.requests import (
    CircularBatchOutputPolicy,
    CircularBatchRequest,
    CircularDiagramRequest,
    GenBankInputSource,
    GffFastaInputSource,
    InMemoryRecordSource,
    LinearDiagramRequest,
    RecordCardinality,
    RecordInput,
    RecordPresentation,
    RenderOutputRequest,
)
from gbdraw.exceptions import ExportError, ValidationError
from gbdraw.io.record_select import parse_record_selector
from gbdraw.io.regions import RecordWindow, parse_region_spec
from gbdraw.layout.record_placement import resolve_record_row_positions
from gbdraw.session_io import validate_current_session_artifacts
from gbdraw.session_request_codec import CanonicalRequestEncodingError


def _seqrecord(record_id: str, sequence: str = "AACCGG") -> SeqRecord:
    return SeqRecord(
        Seq(sequence),
        id=record_id,
        annotations={"molecule_type": "DNA"},
    )


def _memory_input(
    record_id: str,
    *,
    presentation: RecordPresentation | None = None,
) -> RecordInput:
    return RecordInput(
        source=InMemoryRecordSource(_seqrecord(record_id)),
        presentation=presentation or RecordPresentation(),
    )


def _protein_record(record_id: str, protein_id: str) -> SeqRecord:
    record = _seqrecord(record_id, "ATGAAATAG" * 4)
    record.features = [
        SeqFeature(
            FeatureLocation(0, 9, strand=1),
            type="CDS",
            qualifiers={
                "translation": ["MK"],
                "protein_id": [protein_id],
            },
        )
    ]
    return record


# OV-1063: one owner (gbdraw.analysis.protein_artifacts) computes the identity,
# key, provenance and pair payloads of a derived LOSATP entry. The Web lookup
# key (the `buildProteinLosatCacheKeys` reply), the Web converter and the
# Python API give one entry for one run.


def _load_web_helpers() -> dict[str, object]:
    helpers_js = Path("gbdraw/web/js/app/python-helpers.js").read_text(encoding="utf-8")
    namespace: dict[str, object] = {}
    exec(helpers_js.split("`", 1)[1].rsplit("`", 1)[0], namespace)
    return namespace


def _grid_request(request: LinearDiagramRequest, rows: tuple[int, ...]) -> LinearDiagramRequest:
    """The request with each record in one canonical grid cell (a CLI row grid)."""

    columns: dict[int, int] = {}
    placed = []
    for record_input, row in zip(request.records, rows, strict=True):
        columns[row] = columns.get(row, 0) + 1
        placed.append(
            replace(
                record_input,
                presentation=RecordPresentation(grid_row=row, grid_column=columns[row]),
            )
        )
    return replace(request, records=tuple(placed), layout=LinearMultiRecordOptions())


def _web_derived_settings(request: LinearDiagramRequest, mode: str, explicit: bool) -> dict[str, object]:
    """The converter settings as the Web options form sends them (camelCase)."""

    options = request.options
    params = options.collinearity_params or LosslessCollinearityParameters()
    return {
        "mode": mode,
        "maxHits": 5,
        "bitscore": options.bitscore,
        "evalue": options.evalue,
        "identity": options.identity,
        "alignmentLength": options.alignment_length,
        "collinearMinAnchors": params.min_anchors,
        "collinearMaxUnitGap": params.max_unit_gap,
        "collinearUnitMode": str(options.collinearity_unit_mode),
        "collinearColorMode": str(options.collinearity_color_mode),
        "collinearAnchorMode": str(options.collinearity_anchor_mode),
        "collinearMergeOrientation": str(params.merge_orientation),
        "collinearMaxDiagonalDrift": params.max_diagonal_drift,
        "collinearMaxConflictsInMergeGap": params.max_conflicts,
        "collinearMaxParalogLinksPerOrthogroup": options.collinear_max_paralog_links_per_orthogroup,
        "collinearSearchScope": str(options.collinearity_search_scope),
        "collinearInferOrthogroups": options.collinear_infer_orthogroups,
        "orthogroupMembershipMode": str(options.orthogroup_membership_mode),
        "orthogroupMemberMaxHits": None,
        "explicitDisplayPairs": explicit,
    }


_CONVERTER_ARGUMENTS = (
    ("mode", "mode"), ("max_hits", "maxHits"), ("bitscore", "bitscore"), ("evalue", "evalue"),
    ("identity", "identity"), ("alignment_length", "alignmentLength"),
    ("collinear_min_anchors", "collinearMinAnchors"), ("collinear_max_unit_gap", "collinearMaxUnitGap"),
    ("collinear_unit_mode", "collinearUnitMode"), ("collinear_color_mode", "collinearColorMode"),
    ("collinear_anchor_mode", "collinearAnchorMode"),
    ("collinear_max_diagonal_drift", "collinearMaxDiagonalDrift"),
    ("collinear_max_conflicts_in_merge_gap", "collinearMaxConflictsInMergeGap"),
    ("collinear_max_paralog_links_per_orthogroup", "collinearMaxParalogLinksPerOrthogroup"),
    ("collinear_search_scope", "collinearSearchScope"),
    ("orthogroup_membership_mode", "orthogroupMembershipMode"),
    ("orthogroup_member_max_hits", "orthogroupMemberMaxHits"),
    ("collinear_merge_orientation", "collinearMergeOrientation"),
    ("collinear_infer_orthogroups", "collinearInferOrthogroups"),
    ("explicit_display_pairs", "explicitDisplayPairs"),
)


_GRID_2X2_VECTOR = Path(__file__).parent / "fixtures" / "losat_job_plan_cases.json"


@pytest.mark.parametrize(
    ("mode", "rows", "display", "reversed_record", "without_cds"),
    (
        # Similarity groups on the default chain: the edges number the pairs.
        ("similarity_groups", None, {(0, 1): 0, (1, 2): 1}, None, None),
        # Collinear on a CLI row grid with search scope 'all': the grid
        # displays (0, 1) and (0, 2), each numbered by its own adjacent-row edge.
        ("collinear", (1, 2, 2), {(0, 1): 0, (0, 2): 1}, None, None),
        # Similarity groups on the same grid displays the same adjacent-row
        # pairs (OV-2297).
        ("similarity_groups", (1, 2, 2), {(0, 1): 0, (0, 2): 1}, None, None),
        # A 2x2 grid: the search order and the numbers come from the vector
        # that the Web test checks too (tests/web/linear-comparisons.test.mjs).
        ("collinear", None, None, None, None),
        # A reverse-complemented record: both payloads hold its results in the
        # search frame (OV-1145).
        ("similarity_groups", None, {(0, 1): 0, (1, 2): 1}, 1, None),
        ("collinear", None, {(0, 1): 0, (1, 2): 1}, 1, None),
        # The last record has no CDS protein (OV-3493): both paths draw the
        # first pair and give its pairs no rows.
        ("similarity_groups", None, {(0, 1): 0, (1, 2): 1}, None, 2),
        ("collinear", None, {(0, 1): 0, (1, 2): 1}, None, 2),
    ),
    ids=(
        "orthogroup", "collinear-grid", "orthogroup-grid", "collinear-grid-2x2", "orthogroup-reversed",
        "collinear-reversed", "orthogroup-without-cds", "collinear-without-cds",
    ),
)
def test_web_lookup_converter_and_api_build_one_derived_entry(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stage_web_losatp_transport,
    mode: str,
    rows: tuple[int, ...] | None,
    display: dict[tuple[int, int], int] | None,
    reversed_record: int | None,
    without_cds: int | None,
) -> None:
    import json

    from Bio import SeqIO

    import gbdraw.analysis.protein_colinearity as protein_colinearity_module
    from gbdraw.comparisons.losat_jobs import losatp_job_specs
    from tests.test_render_stage_protein_analysis import _fake_losatp, _record, _request

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", _fake_losatp)
    request, _identities = _request(mode, tmp_path)
    if without_cds is not None:
        contig = _record(without_cds)
        contig.features = []
        SeqIO.write(contig, tmp_path / f"rec{without_cds}.gbk", "genbank")
    vector = None
    if display is None:
        vector = json.loads(_GRID_2X2_VECTOR.read_text(encoding="utf-8"))["proteinGridCases"][0]
        fourth = tmp_path / "rec3.gbk"
        SeqIO.write(_record(3), fourth, "genbank")
        request = replace(
            request,
            records=(*request.records, RecordInput(source=GenBankInputSource(fourth), record_key="record-3")),
        )
        rows = tuple(row for row, _column in vector["grid"])
        display = {(query, subject): number for query, subject, shown, number in vector["searches"] if shown}
    if rows is not None:
        request = replace(
            _grid_request(request, rows),
            options=replace(request.options, collinearity_search_scope="all"),
        )
        if vector is not None:
            assert [
                [record.presentation.grid_row, record.presentation.grid_column] for record in request.records
            ] == vector["grid"]
    if reversed_record is not None:
        request = replace(request, records=tuple(
            replace(record, presentation=replace(record.presentation, reverse_complement=True))
            if index == reversed_record else record
            for index, record in enumerate(request.records)
        ))
    source_mode = "orthogroup" if mode == "similarity_groups" else mode
    explicit = rows is not None

    # The Python API path.
    built = build_request_diagram(request)
    (api_entry,) = built.losat_derived_cache_entries
    manifest = built.protein_identity_manifest
    raw_by_pair = {
        (entry["queryRecordInstanceKey"], entry["subjectRecordInstanceKey"]): entry
        for entry in built.losat_cache_entries
    }

    # The Web inputs: the records as `extractCdsProteinFasta` reads them, and
    # the searches in the order of `buildLosatJobSpecs` (the twin of losatp_job_specs).
    helpers = _load_web_helpers()
    web_records = []
    for index, record_input in enumerate(request.records):
        extracted = json.loads(str(helpers["extract_cds_protein_fasta"](
            str(record_input.source.path), "genbank", None, None, None, "0", index, f"record-{index}",
        )))
        web_records.append({
            "recordIndex": index,
            "recordId": extracted["record_id"],
            "recordInstanceKey": extracted["record_instance_key"],
            "proteinMap": extracted["protein_map"],
            "runtimeBindingHash": extracted["runtime_binding_hash"],
            "displayBindingHash": extracted["display_binding_hash"],
            "viewTransform": {"length": extracted["record_length"], "reverse": index == reversed_record},
        })
    specs = losatp_job_specs(
        source_mode,
        record_count=len(request.records),
        pairs=tuple(display),
        infer_orthogroups=request.options.collinear_infer_orthogroups,
        search_scope=str(request.options.collinearity_search_scope),
    )
    searches = [raw_by_pair[(f"record-{query}", f"record-{subject}")] for query, subject in specs]
    numbers = [
        {"displayPair": (query, subject) in display, "pairIndex": display.get((query, subject), min(query, subject))}
        for query, subject in specs
    ]
    if vector is not None:
        assert [[*spec, number["displayPair"]] for spec, number in zip(specs, numbers, strict=True)] == [
            [query, subject, shown] for query, subject, shown, _number in vector["searches"]
        ]
        numbers = [{"displayPair": shown, "pairIndex": number} for _q, _s, shown, number in vector["searches"]]
    settings = _web_derived_settings(request, source_mode, explicit)

    # The Web lookup key: the derived key of the raw-key reply.
    reply = json.loads(str(helpers["build_protein_losat_cache_keys_json"](
        json.dumps(manifest),
        json.dumps([
            {
                "queryRecordInstanceKey": entry["queryRecordInstanceKey"],
                "subjectRecordInstanceKey": entry["subjectRecordInstanceKey"],
                "expectedOptions": {"program": entry["program"], "outfmt": entry["outfmt"], "args": entry["args"]},
            }
            for entry in searches
        ]),
        json.dumps({
            "settings": settings,
            "records": [
                {key: record[key] for key in ("recordIndex", "recordInstanceKey", "viewTransform")}
                for record in web_records
            ],
            "pairs": numbers,
        }),
    )))
    assert "error" not in reply, reply
    assert reply["keys"] == [entry["key"] for entry in searches]

    # The Web converter.
    pairs_path, raw_tsv_path = stage_web_losatp_transport(tmp_path, {
        "records": [
            {key: value for key, value in record.items() if key != "recordInstanceKey"}
            for record in web_records
        ],
        "pairs": [
            {
                **number,
                "queryIndex": query,
                "subjectIndex": subject,
                "cacheKey": entry["key"],
                "blastText": entry["text"],
            }
            for (query, subject), number, entry in zip(specs, numbers, searches, strict=True)
        ],
    })
    canonical_path = tmp_path / "canonical.json"
    converted = json.loads(str(helpers["convert_losatp_blastp_pairs_to_genomic_payload"](
        str(pairs_path),
        str(raw_tsv_path),
        canonical_resource_path=str(canonical_path),
        **{argument: settings[name] for argument, name in _CONVERTER_ARGUMENTS},
    )))
    assert "error" not in converted, converted

    api_payload = api_entry["payload"]
    typed_name = "collinearityResult" if source_mode == "collinear" else "orthogroupResult"
    assert converted["pairs"] == api_payload["pairs"]
    if reversed_record is not None:
        # Rows of the reversed record start and end at its CDS ends in the
        # search frame (F); a collinear block may span several CDS.
        proteins = web_records[reversed_record]["proteinMap"].values()
        starts = {int(protein["start"]) + 1 for protein in proteins}
        stops = {int(protein["end"]) for protein in proteins}
        ends = [
            tuple(sorted(int(value) for value in columns[start:start + 2]))
            for pair in api_payload["pairs"]
            for row in pair["tsv"].splitlines()
            for columns in [row.split("\t")]
            for index, start in ((pair["query_index"], 6), (pair["subject_index"], 8))
            if index == reversed_record
        ]
        assert ends and all(start in starts and stop in stops for start, stop in ends)
    assert converted["identity"] == api_payload["identity"]
    assert reply["derived"]["key"] == converted["identityKey"] == api_entry["key"]
    assert converted["provenance"] == api_payload["provenance"]
    assert [(pair["pair_index"], pair["query_index"], pair["subject_index"]) for pair in api_payload["pairs"]] == [
        (number, query, subject) for (query, subject), number in display.items()
    ]
    assert json.loads(canonical_path.read_text(encoding="utf-8")) == api_payload[typed_name]
    assert set(api_payload) == {"identity", "provenance", "pairs", typed_name}
    if without_cds is not None:
        rows_by_pair = {(pair["query_index"], pair["subject_index"]): pair["tsv"] for pair in api_payload["pairs"]}
        assert all(not tsv for pair, tsv in rows_by_pair.items() if without_cds in pair)
        assert all(entry["text"] == "" for (query, subject), entry in raw_by_pair.items()
                   if f"record-{without_cds}" in (query, subject))


def _derived_settings_key(options: LinearDiagramOptions, mode: str) -> str:
    from gbdraw.analysis.protein_artifacts import (
        DerivedLosatpPair,
        DerivedLosatpRecord,
        derived_losatp_cache_key,
        derived_losatp_identity,
    )

    request = LinearDiagramRequest(
        records=(_memory_input("a"), _memory_input("b")),
        options=options,
    )
    settings = request_render_module._request_derived_settings(request, mode, (0, 1))
    return derived_losatp_cache_key(derived_losatp_identity(
        settings,
        [DerivedLosatpRecord(index, f"runtime-{index}", f"display-{index}", 6, False) for index in (0, 1)],
        [DerivedLosatpPair(0, 1, "raw-0-1", True, 0), DerivedLosatpPair(1, 0, "raw-1-0", False)],
    ))


@pytest.mark.parametrize(
    "changed_options",
    (
        LinearDiagramOptions(
            losat_search=LosatSearchOptions(
                program="losatp",
                losatp_mode="collinear",
                losatp_member_max_hits=6,
            )
        ),
        LinearDiagramOptions(collinearity_params=LosslessCollinearityParameters(min_anchors=2)),
        LinearDiagramOptions(collinearity_params=LosslessCollinearityParameters(max_unit_gap=1)),
        LinearDiagramOptions(collinearity_params=LosslessCollinearityParameters(max_diagonal_drift=1)),
        LinearDiagramOptions(collinearity_params=LosslessCollinearityParameters(max_conflicts=0)),
        LinearDiagramOptions(collinearity_params=LosslessCollinearityParameters(merge_orientation="order")),
        LinearDiagramOptions(collinearity_unit_mode="cds"),
        LinearDiagramOptions(collinearity_anchor_mode="all"),
        LinearDiagramOptions(collinearity_search_scope="all"),
        LinearDiagramOptions(collinearity_color_mode="orientation_identity"),
        LinearDiagramOptions(collinear_max_paralog_links_per_orthogroup=3),
        LinearDiagramOptions(collinear_infer_orthogroups=True),
        LinearDiagramOptions(bitscore=60),
        LinearDiagramOptions(evalue=1e-6),
        LinearDiagramOptions(identity=71),
        LinearDiagramOptions(alignment_length=30),
    ),
    ids=(
        "member-hits", "min-anchors", "max-unit-gap", "max-diagonal-drift", "max-conflicts",
        "merge-orientation", "unit-mode", "anchor-mode", "search-scope", "color-mode",
        "paralog-links", "inference", "bitscore", "evalue", "identity", "alignment-length",
    ),
)
def test_each_active_request_option_reaches_the_derived_identity(
    changed_options: LinearDiagramOptions,
) -> None:
    assert _derived_settings_key(changed_options, "collinear") != _derived_settings_key(
        LinearDiagramOptions(), "collinear"
    )


def test_the_web_adapter_reads_js_null_and_blank_settings_as_unset() -> None:
    from gbdraw.analysis.protein_artifacts import normalize_derived_losatp_settings

    class JsUndefined:  # The name Pyodide gives a JS undefined.
        pass

    web_settings = _load_web_helpers()["_web_derived_settings"]
    assert web_settings({
        "mode": "collinear", "collinearMinAnchors": "", "collinearMaxUnitGap": "null",
        "collinearMaxConflictsInMergeGap": None, "collinearUnitMode": "undefined",
        "orthogroupMemberMaxHits": JsUndefined(), "collinearMaxParalogLinksPerOrthogroup": " ",
        "collinearInferOrthogroups": False,
    }) == normalize_derived_losatp_settings(mode="collinear", infer_orthogroups=False)


def test_the_paralog_link_limit_reaches_a_similarity_groups_identity() -> None:
    # Review F1: the Python pipeline limits paralog links in Similarity groups too.
    assert _derived_settings_key(
        LinearDiagramOptions(collinear_max_paralog_links_per_orthogroup=1), "orthogroup"
    ) != _derived_settings_key(LinearDiagramOptions(), "orthogroup")


def test_inactive_and_render_only_request_options_keep_the_derived_identity() -> None:
    collinear = _derived_settings_key(LinearDiagramOptions(), "collinear")
    assert _derived_settings_key(LinearDiagramOptions(collinearity_params=LosslessCollinearityParameters()), "collinear") == collinear
    assert _derived_settings_key(
        LinearDiagramOptions(
            losat_search=LosatSearchOptions(program="losatp", losatp_mode="collinear", losatp_max_hits=99),
            pairwise_match_style="curve",
        ),
        "collinear",
    ) == collinear
    orthogroup = _derived_settings_key(LinearDiagramOptions(), "orthogroup")
    assert _derived_settings_key(
        LinearDiagramOptions(
            losat_search=LosatSearchOptions(program="losatp", losatp_mode="similarity_groups", losatp_max_hits=99),
            collinearity_unit_mode="cds",
            collinearity_anchor_mode="all",
            collinearity_search_scope="all",
        ),
        "orthogroup",
    ) == orthogroup


def test_a_grid_drawing_reads_as_explicit_display_pairs_whatever_wrote_its_rows() -> None:
    """One rule, whatever wrote the rows (OV-3248): a drawing whose rows hold several records displays every pair of
    records in adjacent rows (``grid_display_pairs``), so its derived payload is computed with those pairs. A grid
    arranged in the Web writes rows without columns; a records table writes both; the windows of a record share its
    row. A drawing whose rows hold one record each, in record order, joins consecutive records."""

    def explicit(records: tuple[RecordInput, ...], mode: str = "collinear") -> bool:
        plan = plan_request(LinearDiagramRequest(
            records=records, options=LinearDiagramOptions(), layout=LinearMultiRecordOptions()
        ))
        assert isinstance(plan, LinearRequestPlan)
        rows = resolve_record_row_positions(
            plan.records, plan.layout.multi_record_positions if plan.layout is not None else None
        )[1]
        return request_render_module._request_derived_settings(plan.request, mode, rows).explicit_display_pairs

    def placed(*cells: tuple[str, int, int | None]) -> tuple[RecordInput, ...]:
        return tuple(
            _memory_input(name, presentation=RecordPresentation(grid_row=row, grid_column=column))
            for name, row, column in cells
        )

    table_grid = placed(("a", 1, 1), ("b", 1, 2), ("c", 2, 1))
    web_grid = placed(("a", 1, None), ("b", 1, None), ("c", 2, None))
    assert explicit(table_grid) is True
    assert explicit(web_grid) is True
    assert explicit(web_grid, "orthogroup") is False
    windows = (
        RecordInput(
            source=InMemoryRecordSource(_seqrecord("a", "ATGAAATAG" * 4)),
            windows=(RecordWindow(1, 9), RecordWindow(19, 27)),
        ),
        _memory_input("b"),
    )
    assert explicit(windows) is True
    assert explicit(placed(("a", 1, 1), ("b", 2, 1))) is False
    # One record per row, rows out of record order: the records of adjacent rows are not consecutive.
    assert explicit(placed(("a", 3, 1), ("b", 1, 1), ("c", 2, 1))) is True
    assert explicit(placed(("a", 1, None), ("b", 2, None))) is False
    assert explicit((_memory_input("a"), _memory_input("b"))) is False


@pytest.mark.parametrize("mode", ("similarity_groups", "collinear"))
def test_api_builds_no_derived_entry_without_one_raw_entry_per_search(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, mode: str
) -> None:
    import gbdraw.analysis.protein_colinearity as protein_colinearity_module
    from tests.test_render_stage_protein_analysis import _fake_losatp, _request

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", _fake_losatp)
    request, _identities = _request(mode, tmp_path)
    plan = plan_request(request)
    built = build_request_diagram(request)
    linear_artifacts = request_render_module._prepare_linear_artifacts(
        plan.request, plan.records, CurrentRequestArtifacts(), plan.inputs, plan.provenance, plan.transforms,
        extraction=None,
    )
    raw = tuple(built.losat_cache_entries)

    def build(raw_entries: tuple[object, ...]) -> tuple[object, ...]:
        return request_render_module._build_current_derived_entries(
            built.linear_metadata, plan.request, plan.records, plan.layout, linear_artifacts, raw_entries,
        )

    (entry,) = build(raw)
    assert entry["key"] == built.losat_derived_cache_entries[0]["key"]
    # A hidden search (the reverse direction) enters the identity by its raw key.
    reverse = next(item for item in raw if (item["queryRecordInstanceKey"], item["subjectRecordInstanceKey"]) == ("record-1", "record-0"))
    (changed,) = build(tuple({**item, "key": "rerun"} if item is reverse else item for item in raw))
    assert changed["key"] != entry["key"]
    # Without that raw entry, or with two for one search, the payload was not
    # computed from these raw results: no entry.
    assert build(tuple(item for item in raw if item is not reverse)) == ()
    assert build((*raw, {**reverse, "key": "other"})) == ()


@pytest.mark.parametrize("mode", ("similarity_groups", "collinear"))
def test_a_zero_hit_api_entry_holds_header_only_tables(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, mode: str
) -> None:
    import gbdraw.analysis.protein_colinearity as protein_colinearity_module
    from gbdraw.analysis.protein_colinearity import parse_losatp_outfmt6
    from tests.test_render_stage_protein_analysis import _request

    def no_hits(_query_fasta, _subject_fasta, **kwargs):
        kwargs["raw_output_callback"]("")
        kwargs["runtime_callback"]({"kind": "losat", "version": "test", "program": "blastp"})
        return parse_losatp_outfmt6("")

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", no_hits)
    request, _identities = _request(mode, tmp_path)
    (entry,) = build_request_diagram(request).losat_derived_cache_entries

    # D-66: the pair holds the canonical table text, header only for zero hits.
    for pair in entry["payload"]["pairs"]:
        assert "rows" not in pair
        assert pair["canonicalTsv"].startswith("\t".join(request_render_module.COMPARISON_COLUMNS))
        assert pair["canonicalTsv"].count("\n") == 1
        assert pair["tsv"] == ""
        assert pair["hit_count"] == 0


# OV-1127: a zero-hit entry names no protein; its empty typed result is admitted.
@pytest.mark.parametrize("mode", ("similarity_groups", "collinear"))
def test_a_zero_hit_api_entry_is_admitted(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, mode: str) -> None:
    import gbdraw.analysis.protein_colinearity as protein_colinearity_module
    from gbdraw.analysis.protein_colinearity import parse_losatp_outfmt6
    from tests.test_render_stage_protein_analysis import _request

    def no_hits(_query_fasta, _subject_fasta, **kwargs):
        kwargs["raw_output_callback"]("")
        kwargs["runtime_callback"]({"kind": "losat", "version": "test", "program": "blastp"})
        return parse_losatp_outfmt6("")

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", no_hits)
    request, _identities = _request(mode, tmp_path)
    built = build_request_diagram(request)
    CurrentRequestArtifacts(
        losat_cache_entries=built.losat_cache_entries,
        losat_derived_cache_entries=built.losat_derived_cache_entries,
        protein_identity_manifest=built.protein_identity_manifest,
    )


def test_current_request_artifacts_validate_the_manifest_once_for_many_raw_entries(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.analysis.protein_colinearity as protein_colinearity_module

    records = (
        _protein_record("source-a", "protein-a"),
        _protein_record("source-b", "protein-b"),
    )
    extraction = extract_web_stable_cds_proteins(
        records,
        record_instance_keys=("record-1", "record-2"),
        record_source_ids=tuple(record.id for record in records),
    )
    manifest = extraction.identity_manifest
    assert manifest is not None
    pair_identity = build_protein_losat_pair_identity(
        manifest,
        query_record_instance_key="record-1",
        subject_record_instance_key="record-2",
    )
    entries = []
    for index in range(5):
        args = ["--max-hsps-per-subject", str(index + 1)]
        entries.append(
            {
                "schema": 4,
                "kind": "raw-losat",
                "identityKind": "protein",
                "idEncoding": "runtime-handle-v1",
                "key": build_protein_losat_cache_key(pair_identity, args=args),
                "text": "",
                "program": "blastp",
                "outfmt": "6",
                "args": args,
                "queryProteinSetHash": pair_identity.query_protein_set_hash,
                "subjectProteinSetHash": pair_identity.subject_protein_set_hash,
                "queryRuntimeBindingHash": pair_identity.query_runtime_binding_hash,
                "subjectRuntimeBindingHash": pair_identity.subject_runtime_binding_hash,
                "queryRecordInstanceKey": "record-1",
                "subjectRecordInstanceKey": "record-2",
            }
        )

    # Full checks; the readers of the proof call the validator, which returns it.
    validation_calls = 0
    real_check = protein_colinearity_module._check_protein_identity_manifest

    def count_validation(value):
        nonlocal validation_calls
        validation_calls += 1
        return real_check(value)

    monkeypatch.setattr(
        protein_colinearity_module,
        "_check_protein_identity_manifest",
        count_validation,
    )

    artifacts = CurrentRequestArtifacts(
        losat_cache_entries=tuple(entries),
        protein_identity_manifest=manifest.to_dict(),
    )

    assert len(artifacts.losat_cache_entries) == 5
    assert validation_calls == 1


def test_current_derived_artifacts_require_resolved_manifest_handles() -> None:
    record = _protein_record("source", "protein")
    extraction = extract_web_stable_cds_proteins(
        (record,),
        record_instance_keys=("record-1",),
        record_source_ids=(record.id,),
    )
    manifest = extraction.identity_manifest
    assert manifest is not None
    unresolved_handle = "h_" + ("a" * 26)
    assert all(
        unresolved_handle not in binding["runtimeIds"].values()
        for binding in manifest.record_instances.values()
    )
    entry = {
        "schema": 3,
        "kind": "derived-losatp-payload",
        "idEncoding": "runtime-handle-v1",
        "key": "unresolved-derived",
        "mode": "orthogroup",
        "payload": {
            "orthogroups": [
                {
                    "proteinIds": [unresolved_handle],
                }
            ]
        },
    }

    with pytest.raises(
        ValidationError,
        match="require protein_identity_manifest",
    ):
        CurrentRequestArtifacts(
            losat_derived_cache_entries=(entry,),
        )
    with pytest.raises(
        ValidationError,
        match="unresolved protein references",
    ):
        validate_current_session_artifacts(
            {
                "losatCache": {"entries": []},
                "losatDerivedCache": {"entries": [entry]},
            }
        )
    with pytest.raises(
        ValidationError,
        match="unresolved protein references",
    ):
        CurrentRequestArtifacts(
            losat_derived_cache_entries=(entry,),
            protein_identity_manifest=manifest.to_dict(),
        )
    with pytest.raises(
        ValidationError,
        match="unresolved protein references",
    ):
        validate_current_session_artifacts(
            {
                "losatCache": {"entries": []},
                "losatDerivedCache": {"entries": [entry]},
                "proteinIdentityManifest": manifest.to_dict(),
            }
        )


def test_request_render_module_does_not_import_cli_or_session_owners() -> None:
    source_path = Path(request_render_module.__file__)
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


def test_fresh_request_render_has_no_session_compatibility_path(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.api.session_compat as session_compat

    def fail_if_called(*_args, **_kwargs):
        raise AssertionError("fresh rendering entered session compatibility")

    monkeypatch.setattr(
        session_compat,
        "_read_session_artifact_source",
        fail_if_called,
    )
    request = CircularDiagramRequest(records=(_memory_input("fresh"),))

    prepared = build_request_diagram(
        request,
        artifacts=CurrentRequestArtifacts(),
    )

    assert prepared.mode == "circular"
    source = Path(request_render_module.__file__).read_text(encoding="utf-8").lower()
    assert "legacy" not in source
    assert "session_artifacts" not in source
    assert "session_compat" not in source
    assert "protein_id_map" not in source
    assert "session_artifacts" not in inspect.signature(build_request_diagram).parameters
    assert "session_artifacts" not in inspect.signature(render_request).parameters
    fresh_adapter_paths = (
        Path(request_render_module.__file__).parents[1] / "circular.py",
        Path(request_render_module.__file__).parents[1] / "interface.py",
    )
    for adapter_path in fresh_adapter_paths:
        adapter_source = adapter_path.read_text(encoding="utf-8")
        assert "legacy_protein_raw_candidates" not in adapter_source
        assert "legacy_protein_derived_evidence" not in adapter_source
        assert "session_artifacts" not in adapter_source
    linear_source = (
        Path(request_render_module.__file__).parents[1] / "linear.py"
    ).read_text(encoding="utf-8")
    assert 'getattr(render_result, "legacy_protein_raw_candidates"' not in linear_source
    assert (
        'getattr(render_result, "legacy_protein_derived_evidence"'
        not in linear_source
    )
    assert "session_artifacts" not in linear_source


def test_current_request_artifacts_reject_unsupported_schema() -> None:
    from gbdraw.api import CurrentRequestArtifacts as ExportedCurrentRequestArtifacts

    assert ExportedCurrentRequestArtifacts is CurrentRequestArtifacts
    with pytest.raises(ValidationError, match="Unsupported current LOSAT artifact"):
        CurrentRequestArtifacts(
            losat_cache_entries=(
                {
                    "schema": 99,
                    "kind": "raw-losat",
                    "key": "future",
                    "text": "",
                },
            )
        )
    with pytest.raises(
        ValidationError,
        match="Unsupported current derived LOSATP artifact",
    ):
        CurrentRequestArtifacts(
            losat_derived_cache_entries=(
                {
                    "schema": 99,
                    "kind": "derived-losatp-payload",
                    "key": "future",
                    "payload": {},
                },
            )
        )


def test_build_request_diagram_rejects_falsey_untyped_artifacts() -> None:
    request = CircularDiagramRequest(records=(_memory_input("fresh"),))

    with pytest.raises(ValidationError, match="CurrentRequestArtifacts"):
        build_request_diagram(request, artifacts={})  # type: ignore[arg-type]


@pytest.mark.parametrize("module_name", ("circular.py", "linear.py"))
def test_cli_renderers_do_not_call_assemblers_or_export_directly(
    module_name: str,
) -> None:
    source = (Path(request_render_module.__file__).parents[1] / module_name).read_text(
        encoding="utf-8"
    )
    tree = ast.parse(source)
    called_names = {
        node.func.id
        for node in ast.walk(tree)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
    }

    assert "render_request" in called_names
    assert "save_figure" not in called_names
    assert not any(name.startswith("assemble_") for name in called_names)


def test_normalize_in_memory_record_applies_region_and_presentation_without_mutation() -> None:
    source_record = _seqrecord("record-a")
    request = LinearDiagramRequest(
        records=(
            RecordInput(
                source=InMemoryRecordSource(source_record),
                region=parse_region_spec("1-4:rc"),
                presentation=RecordPresentation(label=" Label A ", subtitle=" Sub A "),
            ),
        )
    )

    resolved = resolve_request_records(request)
    (normalized,) = resolved.records

    assert str(normalized.seq) == "GGTT"
    assert resolved.provenance[0].presentation.label == "Label A"
    assert resolved.provenance[0].presentation.subtitle == "Sub A"
    assert "gbdraw_record_label" not in normalized.annotations
    assert "gbdraw_record_subtitle" not in normalized.annotations
    assert str(source_record.seq) == "AACCGG"
    assert "gbdraw_record_label" not in source_record.annotations


def test_normalize_in_memory_record_validates_selector() -> None:
    request = LinearDiagramRequest(
        records=(
            RecordInput(
                source=InMemoryRecordSource(_seqrecord("record-a")),
                selector=parse_record_selector("missing"),
            ),
        )
    )

    with pytest.raises(ValidationError, match="did not match"):
        normalize_request_records(request)


def test_normalize_gff_fasta_source_uses_selector() -> None:
    fixture_dir = (
        Path(__file__).parents[1] / "gbdraw" / "web" / "tutorial-data" / "lambda-gff3"
    )
    request = LinearDiagramRequest(
        records=(
            RecordInput(
                source=GffFastaInputSource(
                    fixture_dir / "NC_001416.gff3",
                    fixture_dir / "NC_001416.fna",
                ),
                selector=parse_record_selector("NC_001416.1"),
            ),
        ),
    )

    (record,) = normalize_request_records(request)

    assert record.id == "NC_001416.1"
    assert len(record) == 48_502
    assert any(feature.type == "CDS" for feature in record.features)


def test_normalize_single_record_gff_fasta_source_without_selector() -> None:
    fixture_dir = (
        Path(__file__).parents[1] / "gbdraw" / "web" / "tutorial-data" / "lambda-gff3"
    )
    request = LinearDiagramRequest(
        records=(
            RecordInput(
                source=GffFastaInputSource(
                    fixture_dir / "NC_001416.gff3",
                    fixture_dir / "NC_001416.fna",
                )
            ),
        )
    )

    (record,) = normalize_request_records(request)

    assert record.id == "NC_001416.1"


def test_linear_record_first_cardinality_is_explicit_with_comparisons() -> None:
    fixture_dir = (
        Path(__file__).parents[1] / "gbdraw" / "web" / "tutorial-data" / "lambda-gff3"
    )
    request = LinearDiagramRequest(
        records=(
            RecordInput(
                source=GffFastaInputSource(
                    fixture_dir / "NC_001416.gff3",
                    fixture_dir / "NC_001416.fna",
                ),
                cardinality=RecordCardinality.FIRST,
            ),
        ),
        options=LinearDiagramOptions(blast_files=("comparison.tsv",)),
    )

    assert normalize_request_records(request)[0].id == "NC_001416.1"


@pytest.mark.linear
def test_prepared_request_resolves_feature_inputs_once_for_gff_and_metadata(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    fixture_dir = (
        Path(__file__).parents[1] / "gbdraw" / "web" / "tutorial-data" / "lambda-gff3"
    )
    color_file = tmp_path / "colors.tsv"
    color_file.write_text(
        "CDS\tproduct\t.*\t#123456\tCoding sequence\n",
        encoding="utf-8",
    )
    visibility_file = tmp_path / "visibility.tsv"
    visibility_file.write_text(
        "*\tCDS\tproduct\t.*\tshow\n",
        encoding="utf-8",
    )
    request = LinearDiagramRequest(
        records=(
            RecordInput(
                source=GffFastaInputSource(
                    fixture_dir / "NC_001416.gff3",
                    fixture_dir / "NC_001416.fna",
                ),
                selector=parse_record_selector("NC_001416.1"),
            ),
        ),
        options=LinearDiagramOptions(
            colors=ColorOptions(color_table_file=str(color_file)),
            feature_visibility_table_file=str(visibility_file),
            selected_features_set=("CDS",),
        ),
    )
    calls = {
        "color_reader": 0,
        "visibility_reader": 0,
        "default_colors": 0,
        "candidate_resolver": 0,
        "visibility_compiler": 0,
        "color_compiler": 0,
    }
    real_color_reader = request_render_module.read_color_table
    real_visibility_reader = request_render_module.read_feature_visibility_file
    real_default_colors = diagram_module.merge_default_colors
    real_candidate_resolver = request_render_module.resolve_candidate_feature_types
    real_visibility_compiler = diagram_module.compile_feature_visibility_rules
    real_color_compiler = diagram_module.build_specific_color_rules

    def count(name, function):
        def wrapped(*args, **kwargs):
            calls[name] += 1
            return function(*args, **kwargs)

        return wrapped

    def unexpected(*_args, **_kwargs):
        pytest.fail("resolved feature input was recomputed downstream")

    monkeypatch.setattr(
        request_render_module,
        "read_color_table",
        count("color_reader", real_color_reader),
    )
    monkeypatch.setattr(
        request_render_module,
        "read_feature_visibility_file",
        count("visibility_reader", real_visibility_reader),
    )
    monkeypatch.setattr(
        diagram_module,
        "merge_default_colors",
        count("default_colors", real_default_colors),
    )
    monkeypatch.setattr(
        request_render_module,
        "resolve_candidate_feature_types",
        count("candidate_resolver", real_candidate_resolver),
    )
    monkeypatch.setattr(
        diagram_module,
        "compile_feature_visibility_rules",
        count("visibility_compiler", real_visibility_compiler),
    )
    monkeypatch.setattr(
        diagram_module,
        "build_specific_color_rules",
        count("color_compiler", real_color_compiler),
    )
    monkeypatch.setattr(diagram_module, "read_color_table", unexpected)
    monkeypatch.setattr(diagram_module, "read_feature_visibility_file", unexpected)
    monkeypatch.setattr(diagram_module, "read_default_color_overrides", unexpected)
    monkeypatch.setattr(
        feature_configurator_module,
        "compile_feature_visibility_rules",
        unexpected,
    )
    monkeypatch.setattr(
        feature_configurator_module,
        "preprocess_color_tables",
        unexpected,
    )
    monkeypatch.setattr(
        interactive_context_module,
        "compile_feature_visibility_rules",
        unexpected,
    )
    monkeypatch.setattr(
        interactive_context_module,
        "preprocess_color_tables",
        unexpected,
    )
    monkeypatch.setattr(
        api_io_module,
        "resolve_candidate_feature_types",
        unexpected,
    )

    prepared = build_request_diagram(request)
    assert isinstance(prepared, PreparedDiagramRequest)
    context = build_prepared_interactive_context(prepared)

    assert context is not None
    assert calls == {
        "color_reader": 1,
        "visibility_reader": 1,
        "default_colors": 1,
        "candidate_resolver": 1,
        "visibility_compiler": 1,
        "color_compiler": 1,
    }


def test_option_resolution_clears_shadowed_file_inputs_without_reading(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    direct = DataFrame()

    def unexpected(*_args, **_kwargs):
        pytest.fail("an in-memory table must take precedence over its file fallback")

    for name in (
        "read_color_table",
        "read_default_color_overrides",
        "read_feature_visibility_file",
        "read_filter_list_file",
        "read_qualifier_priority_file",
        "read_label_override_file",
    ):
        monkeypatch.setattr(request_render_module, name, unexpected)

    resolved = request_render_module._resolve_request_option_tables(
        LinearDiagramOptions(
            colors=ColorOptions(
                color_table=direct,
                color_table_file="unused-colors.tsv",
                default_colors=direct,
                default_colors_file="unused-defaults.tsv",
            ),
            feature_visibility_table=direct,
            feature_visibility_table_file="unused-visibility.tsv",
        ),
        mode="linear",
    )

    assert resolved.colors is not None
    assert resolved.colors.color_table is direct
    assert resolved.colors.color_table_file is None
    assert resolved.colors.default_colors is direct
    assert resolved.colors.default_colors_file is None
    assert resolved.feature_visibility_table is direct
    assert resolved.feature_visibility_table_file is None


@pytest.mark.parametrize(
    ("topology", "warning"),
    (("circular", None), (None, None), ("linear", "is linear"), ("unknown", "not available")),
)
def test_circular_planner_owns_topology_warnings(
    caplog: pytest.LogCaptureFixture,
    topology: str | None,
    warning: str | None,
) -> None:
    record = _seqrecord("topology")
    if topology is not None:
        record.annotations["topology"] = topology

    plan_circular_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
        )
    )

    assert (warning is not None) == (warning in caplog.text if warning else False)


def test_mode_planners_return_validated_plan_types(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    circular_record = _seqrecord("circular")
    linear_record = _seqrecord("linear")
    circular_request = CircularDiagramRequest(
        records=(_memory_input("circular"),),
        options=CircularDiagramOptions(),
        layout=CircularMultiRecordOptions(
            multi_record_positions=("#1@1",),
        ),
    )
    linear_request = LinearDiagramRequest(
        records=(_memory_input("linear"),),
        options=LinearDiagramOptions(),
        layout=LinearMultiRecordOptions(),
    )

    monkeypatch.setattr(
        request_render_module,
        "_normalize_request_records",
        lambda request, _inputs: (
            circular_record
            if isinstance(request, CircularDiagramRequest)
            else linear_record,
        ),
    )

    circular_plan = plan_circular_request(circular_request)
    linear_plan = plan_linear_request(linear_request)

    assert isinstance(circular_plan, CircularRequestPlan)
    assert circular_plan.mode == "circular"
    assert circular_plan.records == (circular_record,)
    assert circular_plan.layout == circular_request.layout
    assert isinstance(linear_plan, LinearRequestPlan)
    assert linear_plan.mode == "linear"
    assert linear_plan.records == (linear_record,)
    assert linear_plan.layout == linear_request.layout


def test_public_plan_values_reject_inconsistent_construction() -> None:
    circular_request = CircularDiagramRequest(records=(_memory_input("circular"),))
    circular_record = _seqrecord("circular")
    linear_record = _seqrecord("linear")

    with pytest.raises(ValidationError, match="record count"):
        CircularRequestPlan(
            request=circular_request,
            records=(circular_record, _seqrecord("extra")),
            layout=None,
        )
    with pytest.raises(ValidationError, match="layout presence"):
        CircularRequestPlan(
            request=circular_request,
            records=(circular_record,),
            layout=CircularMultiRecordOptions(),
        )
    with pytest.raises(ValidationError, match="LinearDiagramRequest"):
        LinearRequestPlan(
            request=circular_request,  # type: ignore[arg-type]
            records=(linear_record,),
            layout=None,
        )


def test_build_circular_request_derives_row_and_column_order(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = (_seqrecord("a"), _seqrecord("b"), _seqrecord("c"))
    request = CircularDiagramRequest(
        records=(
            _memory_input("a", presentation=RecordPresentation(grid_row=2, grid_column=1)),
            _memory_input("b", presentation=RecordPresentation(grid_row=1, grid_column=2)),
            _memory_input("c", presentation=RecordPresentation(grid_row=1, grid_column=1)),
        )
    )
    captured: dict[str, object] = {}
    drawing = Drawing("out.svg")

    monkeypatch.setattr(
        request_render_module,
        "_normalize_request_records",
        lambda _request, _inputs: records,
    )

    def fake_build(loaded_records, *, options, layout, **_kwargs):
        captured["records"] = loaded_records
        captured["options"] = options
        captured["layout"] = layout
        return drawing

    monkeypatch.setattr(request_render_module, "build_circular_multi_diagram", fake_build)

    prepared = build_request_diagram(request)

    assert prepared.drawing is drawing
    assert prepared.mode == "circular"
    assert captured["records"] == records
    assert captured["layout"].multi_record_positions == ("#3@1", "#2@1", "#1@2")


def test_build_linear_request_uses_typed_result_builder(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = (_seqrecord("a"), _seqrecord("b"))
    request = LinearDiagramRequest(records=(_memory_input("a"), _memory_input("b")))
    drawing = Drawing("out.svg")
    captured: dict[str, object] = {}

    monkeypatch.setattr(
        request_render_module,
        "_normalize_request_records",
        lambda _request, _inputs: records,
    )

    def fake_build(loaded_records, *, options, **_kwargs):
        captured["records"] = loaded_records
        captured["options"] = options
        return drawing

    monkeypatch.setattr(
        request_render_module,
        "build_linear_diagram_result",
        fake_build,
    )

    prepared = build_request_diagram(request)

    assert prepared.mode == "linear"
    assert prepared.drawing is drawing
    assert captured == {"records": records, "options": request.options}


def test_resolved_plan_can_be_built_without_planning_again(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    request = CircularDiagramRequest(records=(_memory_input("planned"),))
    plan = plan_request(request)

    def unexpected_replan(*_args, **_kwargs):
        raise AssertionError("resolved plan was planned again")

    monkeypatch.setattr(
        request_render_module,
        "plan_circular_request",
        unexpected_replan,
    )

    prepared = build_request_plan_diagram(plan)

    assert isinstance(prepared, PreparedDiagramRequest)
    assert prepared.request is plan.request
    assert prepared.records is plan.records


def test_computed_orthogroups_flow_through_typed_metadata_to_interactive_context(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = (
        _protein_record("source-a", "protein-a"),
        _protein_record("source-b", "protein-b"),
    )
    request = LinearDiagramRequest(
        records=tuple(
            RecordInput(
                source=InMemoryRecordSource(record),
                record_key=f"record-{index + 1}",
            )
            for index, record in enumerate(records)
        ),
        options=LinearDiagramOptions(
            losat_search=LosatSearchOptions(
                program="losatp",
                losatp_mode="similarity_groups",
            )
        ),
    )
    computed: dict[str, OrthogroupResult] = {}

    def fake_analysis(
        _records,
        *,
        protein_extraction,
        **_kwargs,
    ) -> ProteinBlastpResult:
        members = [
            OrthogroupMember(
                orthogroup_id="OG0001",
                protein_id=protein.protein_id,
                record_index=protein.record_index,
                feature_index=protein.feature_index,
                record_id=protein.record_id,
                label=protein.label,
                start=protein.start,
                end=protein.end,
                strand=protein.strand,
                feature_svg_id=protein.feature_svg_id,
                source_protein_id=protein.source_protein_id,
            )
            for record_proteins in protein_extraction.proteins_by_record
            for protein in record_proteins
        ]
        orthogroups = OrthogroupResult(
            orthogroups={"OG0001": members},
            member_by_protein_id={
                member.protein_id: member
                for member in members
            },
        )
        computed["value"] = orthogroups
        return ProteinBlastpResult(
            comparisons=[
                DataFrame(columns=request_render_module.COMPARISON_COLUMNS)
            ],
            orthogroups=orthogroups,
        )

    monkeypatch.setattr(
        diagram_module,
        "build_rbh_orthogroup_protein_blastp_comparisons",
        fake_analysis,
    )

    prepared = build_request_diagram(request)
    assert isinstance(prepared, PreparedDiagramRequest)
    context = build_prepared_interactive_context(prepared)

    assert prepared.linear_metadata is not None
    assert prepared.linear_metadata.orthogroups is computed["value"]
    assert [group["id"] for group in context.orthogroups] == ["OG0001"]
    assert {
        member["recordIndex"]
        for member in context.orthogroups[0]["members"]
    } == {0, 1}
    assert not hasattr(prepared.drawing, "_gbdraw_orthogroups")


def test_circular_batch_items_share_prepared_feature_inputs(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    request = CircularBatchRequest(
        records=(_memory_input("batch-a"), _memory_input("batch-b")),
        outputs=(
            RenderOutputRequest(output_prefix="batch-a"),
            RenderOutputRequest(output_prefix="batch-b"),
        ),
    )
    received = []

    def fake_build(_record, **kwargs):
        received.append(kwargs["_resolved_feature_inputs"])
        return Drawing("out.svg")

    monkeypatch.setattr(
        request_render_module,
        "build_circular_diagram",
        fake_build,
    )

    plan = plan_circular_batch_request(request)
    item_plans = plan.item_plans()
    prepared = build_request_diagram(request)

    assert all(item.inputs is plan.inputs for item in item_plans)
    assert isinstance(prepared, PreparedCircularBatchRequest)
    assert all(item.inputs is prepared.inputs for item in prepared.items)
    assert received == [prepared.inputs.features, prepared.inputs.features]


def test_circular_batch_commits_each_item_all_or_nothing(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # D-04: each batch item writes all its formats or none; a failing item
    # leaves the items before it committed and its own old files unchanged.
    import gbdraw.render.export as export_module

    for name in ("batch-a", "batch-b"):
        (tmp_path / f"{name}.svg").write_text("old svg", encoding="utf-8")
        (tmp_path / f"{name}.pdf").write_bytes(b"old pdf")
    request = CircularBatchRequest(
        records=(_memory_input("batch-a"), _memory_input("batch-b")),
        outputs=tuple(
            RenderOutputRequest(
                output_prefix=name,
                output_directory=tmp_path,
                formats=("svg", "pdf"),
                overwrite=True,
            )
            for name in ("batch-a", "batch-b")
        ),
    )
    conversions = []

    class SecondPdfFails:
        @staticmethod
        def svg2pdf(*, bytestring, write_to):
            conversions.append("pdf")
            if len(conversions) == 2:
                raise RuntimeError("converter failed")
            write_to.write(b"new pdf")

    monkeypatch.setattr(request_render_module, "build_circular_diagram", lambda _record, **_kwargs: Drawing("out.svg"))
    monkeypatch.setattr(export_module, "get_cairosvg", lambda: SecondPdfFails)

    with pytest.raises(ExportError, match="Failed to generate PDF"):
        render_request(request)

    assert (tmp_path / "batch-a.svg").read_text(encoding="utf-8") != "old svg"
    assert (tmp_path / "batch-a.pdf").read_bytes() == b"new pdf"
    assert (tmp_path / "batch-b.svg").read_text(encoding="utf-8") == "old svg"
    assert (tmp_path / "batch-b.pdf").read_bytes() == b"old pdf"
    assert sorted(path.name for path in tmp_path.iterdir()) == [
        "batch-a.pdf",
        "batch-a.svg",
        "batch-b.pdf",
        "batch-b.svg",
    ]


def test_render_request_passes_output_policy_and_returns_existing_paths(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    request = LinearDiagramRequest(
        records=(_memory_input("a"),),
        output=RenderOutputRequest(
            output_prefix="diagram",
            output_directory=tmp_path,
            formats=("svg", "interactive_svg"),
            overwrite=True,
            embed_fonts=False,
        ),
    )
    records = (_seqrecord("a"),)
    drawing = Drawing("out.svg")
    prepared = PreparedDiagramRequest(
        mode="linear",
        request=request,
        records=records,
        drawing=drawing,
    )
    expected_paths = [tmp_path / "diagram.svg", tmp_path / "diagram.interactive.svg"]
    captured: dict[str, object] = {}
    context = object()

    monkeypatch.setattr(
        request_render_module,
        "build_request_plan_diagram",
        lambda _, **__: prepared,
    )
    monkeypatch.setattr(
        request_render_module,
        "_interactive_context",
        lambda _, **__: context,
    )

    def fake_save(canvas, formats, **kwargs):
        captured["canvas"] = canvas
        captured["formats"] = formats
        captured.update(kwargs)
        return [str(path) for path in expected_paths]

    monkeypatch.setattr(request_render_module, "save_figure_to", fake_save)

    result = render_request(request)

    assert result.mode == "linear"
    assert result.output_paths == tuple(expected_paths)
    assert result.interactive_context is context
    assert captured == {
        "canvas": drawing,
        "formats": ("svg", "interactive_svg"),
        "output_dir": str(tmp_path),
        "output_prefix": "diagram",
        "overwrite": True,
        "interactive_context": context,
        "embed_fonts": False,
        "dpi": None,
    }


def test_render_request_plain_svg_retains_catalog_context_only_when_opted_in(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    request = LinearDiagramRequest(
        records=(_memory_input("catalog-record"),),
        output=RenderOutputRequest(
            output_prefix="catalog-diagram",
            output_directory=tmp_path,
            formats=("svg",),
        ),
    )
    prepared = PreparedDiagramRequest(
        mode="linear",
        request=request,
        records=(_seqrecord("catalog-record"),),
        drawing=Drawing("out.svg"),
    )
    context = object()
    captured: dict[str, object] = {}
    monkeypatch.setattr(
        request_render_module,
        "build_request_plan_diagram",
        lambda _, **__: prepared,
    )
    monkeypatch.setattr(
        request_render_module,
        "build_prepared_interactive_context",
        lambda *_args, **_kwargs: context,
    )

    def fake_save(_canvas, _formats, **kwargs):
        captured.update(kwargs)
        return [str(tmp_path / "catalog-diagram.svg")]

    monkeypatch.setattr(request_render_module, "save_figure_to", fake_save)

    result = render_request(request, include_feature_catalog=True)

    assert result.interactive_context is context
    assert captured["interactive_context"] is None


def test_render_request_plain_svg_skips_catalog_context_by_default(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    stub_typed_request_export,
) -> None:
    request = LinearDiagramRequest(
        records=(_memory_input("default-record"),),
        output=RenderOutputRequest(
            output_prefix="default-diagram",
            output_directory=tmp_path,
            formats=("svg",),
        ),
    )
    prepared = PreparedDiagramRequest(
        mode="linear",
        request=request,
        records=(_seqrecord("default-record"),),
        drawing=Drawing("out.svg"),
    )
    monkeypatch.setattr(
        request_render_module,
        "build_request_plan_diagram",
        lambda _, **__: prepared,
    )
    monkeypatch.setattr(
        request_render_module,
        "build_prepared_interactive_context",
        lambda *_args, **_kwargs: pytest.fail(
            "plain SVG must not build feature context without an explicit opt-in"
        ),
    )
    result = render_request(request)

    assert result.interactive_context is None


def test_render_request_fails_when_interactive_metadata_generation_fails(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    request = LinearDiagramRequest(
        records=(_memory_input("a"),),
        output=RenderOutputRequest(
            output_prefix="diagram",
            output_directory=tmp_path,
            formats=("interactive_svg",),
        ),
    )
    prepared = PreparedDiagramRequest(
        mode="linear",
        request=request,
        records=(_seqrecord("a"),),
        drawing=Drawing("out.svg"),
    )
    monkeypatch.setattr(
        request_render_module,
        "build_request_plan_diagram",
        lambda _, **__: prepared,
    )

    def fail_context(*_args, **_kwargs):
        raise RuntimeError("metadata exploded")

    monkeypatch.setattr(
        request_render_module,
        "interactive_svg_context",
        fail_context,
    )

    with pytest.raises(
        ExportError,
        match="Interactive SVG metadata generation failed: metadata exploded",
    ):
        render_request(request)

    assert not list(tmp_path.iterdir())


@pytest.mark.circular
def test_render_request_circular_smoke_creates_svg(tmp_path: Path) -> None:
    record = _seqrecord("request-smoke", "ATGCGC" * 200)
    record.annotations["topology"] = "circular"
    request = CircularDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(record)),),
        output=RenderOutputRequest(
            output_prefix="request-smoke",
            output_directory=tmp_path,
            formats=("svg",),
        ),
    )

    result = render_request(request)

    assert result.mode == "circular"
    assert result.output_paths == (tmp_path / "request-smoke.svg",)
    assert result.output_paths[0].is_file()


@pytest.mark.circular
def test_render_request_circular_consumes_record_title_presentation(
    tmp_path: Path,
) -> None:
    record = _seqrecord("record-title", "ATGCGC" * 200)
    record.annotations["topology"] = "circular"
    request = CircularDiagramRequest(
        records=(
            RecordInput(
                source=InMemoryRecordSource(record),
                presentation=RecordPresentation(
                    label="長い <i>環状ゲノム</i> ラベル",
                    subtitle="Selected record subtitle",
                ),
            ),
        ),
        output=RenderOutputRequest(
            output_prefix="record-title",
            output_directory=tmp_path,
            formats=("svg",),
        ),
    )

    result = render_request(request)
    svg = result.output_paths[0].read_text(encoding="utf-8")

    assert "長い " in svg
    assert "環状ゲノム" in svg
    assert "Selected record subtitle" in svg
    assert 'font-style="italic"' in svg


@pytest.mark.circular
def test_render_request_preserves_dotted_output_prefix(tmp_path: Path) -> None:
    record = _seqrecord("dotted-prefix", "ATGCGC" * 200)
    record.annotations["topology"] = "circular"
    request = CircularDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(record)),),
        output=RenderOutputRequest(
            output_prefix="sample.v1",
            output_directory=tmp_path,
            formats=("svg",),
        ),
    )

    result = render_request(request)

    assert result.output_paths == (tmp_path / "sample.v1.svg",)
    assert result.output_paths[0].is_file()
    assert not (tmp_path / "sample.svg").exists()


@pytest.mark.circular
def test_render_request_circular_batch_creates_one_output_per_record(
    tmp_path: Path,
) -> None:
    records = tuple(
        RecordInput(source=InMemoryRecordSource(_seqrecord(record_id, "ATGCGC" * 50)))
        for record_id in ("batch-a", "batch-b")
    )
    request = CircularBatchRequest(
        records=records,
        outputs=tuple(
            RenderOutputRequest(
                output_prefix=prefix,
                output_directory=tmp_path,
            )
            for prefix in ("batch-a", "batch-b")
        ),
    )

    result = render_request(request)

    assert isinstance(result, CircularBatchRenderResult)
    assert result.output_paths == (
        tmp_path / "batch-a.svg",
        tmp_path / "batch-b.svg",
    )
    assert all(path.is_file() for path in result.output_paths)


@pytest.mark.circular
@pytest.mark.parametrize(
    ("formats", "include_feature_catalog"),
    [
        (("interactive_svg",), False),
        (("svg",), True),
    ],
)
def test_render_request_circular_batch_loads_needed_comparison_fasta_once(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    formats: tuple[str, ...],
    include_feature_catalog: bool,
) -> None:
    comparison_fasta = tmp_path / "comparison.fna"
    comparison_fasta.write_text(">comparison\nAACCGG\n", encoding="utf-8")
    parse_calls: list[object] = []
    parse = request_render_module.read_comparison_sequence_file

    def counting_parse(source, **kwargs):
        parse_calls.append(source)
        return parse(source, **kwargs)

    monkeypatch.setattr(request_render_module, "read_comparison_sequence_file", counting_parse)
    request = CircularBatchRequest(
        records=(_memory_input("batch-a"), _memory_input("batch-b")),
        options=CircularDiagramOptions(
            conservation_sequence_files=(str(comparison_fasta),),
        ),
        outputs=tuple(
            RenderOutputRequest(
                output_prefix=prefix,
                output_directory=tmp_path,
                formats=formats,
            )
            for prefix in ("batch-a", "batch-b")
        ),
    )

    result = render_request(
        request,
        include_feature_catalog=include_feature_catalog,
    )

    from gbdraw.web_support.feature_catalog import match_sequence_sources

    assert isinstance(result, CircularBatchRenderResult)
    assert parse_calls == [str(comparison_fasta)]
    assert all(
        any(
            source["origin"] == "homology-comparison"
            for source in match_sequence_sources(context.sequence_records)
        )
        for context in result.interactive_contexts
        if context is not None and context.sequence_records is not None
    )


def test_prepared_request_memoizes_comparison_fasta_records(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    comparison_fasta = tmp_path / "comparison.fna"
    comparison_fasta.write_text(">comparison\nAACCGG\n", encoding="utf-8")
    parse_calls: list[object] = []
    parse = request_render_module.read_comparison_sequence_file

    def counting_parse(source, **kwargs):
        parse_calls.append(source)
        return parse(source, **kwargs)

    monkeypatch.setattr(request_render_module, "read_comparison_sequence_file", counting_parse)
    request = CircularDiagramRequest(
        records=(_memory_input("record"),),
        options=CircularDiagramOptions(
            conservation_sequence_files=(str(comparison_fasta),),
        ),
        output=RenderOutputRequest(formats=("interactive_svg",)),
    )
    prepared = build_request_diagram(request)
    assert isinstance(prepared, PreparedDiagramRequest)

    first = request_render_module._comparison_sequence_records(prepared)
    second = request_render_module._comparison_sequence_records(prepared)

    assert first is second
    assert parse_calls == [str(comparison_fasta)]


@pytest.mark.parametrize(
    "formats",
    [("svg",), ("interactive_svg",)],
)
def test_render_request_only_requires_comparison_fasta_for_interactive_output(
    tmp_path: Path,
    formats: tuple[str, ...],
) -> None:
    request = CircularDiagramRequest(
        records=(_memory_input("record"),),
        options=CircularDiagramOptions(
            conservation_sequence_files=(str(tmp_path / "missing.fna"),),
        ),
        output=RenderOutputRequest(
            output_prefix="diagram",
            output_directory=tmp_path,
            formats=formats,
        ),
    )

    if "interactive_svg" in formats:
        with pytest.raises(
            ExportError,
            match="Interactive SVG metadata generation failed",
        ):
            render_request(request)
        assert not list(tmp_path.iterdir())
    else:
        result = render_request(request)
        assert result.output_paths


@pytest.mark.circular
def test_render_request_circular_batch_preflights_existing_outputs(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    existing = tmp_path / "batch-b.svg"
    existing.write_text("keep", encoding="utf-8")
    request = CircularBatchRequest(
        records=(_memory_input("batch-a"), _memory_input("batch-b")),
        outputs=tuple(
            RenderOutputRequest(
                output_prefix=prefix,
                output_directory=tmp_path,
            )
            for prefix in ("batch-a", "batch-b")
        ),
    )
    monkeypatch.setattr(
        request_render_module,
        "build_request_plan_diagram",
        lambda _plan: pytest.fail(
            "batch outputs must be preflighted before building"
        ),
    )

    with pytest.raises(ValidationError, match="already exist"):
        render_request(request)

    assert not (tmp_path / "batch-a.svg").exists()
    assert existing.read_text(encoding="utf-8") == "keep"


@pytest.mark.circular
def test_render_request_circular_batch_rejects_aliased_output_paths_before_build(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    nested = tmp_path / "nested"
    request = CircularBatchRequest(
        records=(_memory_input("batch-a"), _memory_input("batch-b")),
        outputs=(
            RenderOutputRequest(
                output_prefix="diagram",
                output_directory=nested / "..",
            ),
            RenderOutputRequest(
                output_prefix="diagram",
                output_directory=tmp_path,
            ),
        ),
    )
    monkeypatch.setattr(
        request_render_module,
        "build_request_plan_diagram",
        lambda _plan: pytest.fail(
            "aliased batch outputs must be rejected before building"
        ),
    )

    with pytest.raises(ValidationError, match="duplicate file paths"):
        render_request(request)

    assert not (tmp_path / "diagram.svg").exists()


@pytest.mark.circular
def test_render_request_preflights_resolved_batch_policy_before_build(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    occupied = tmp_path / "diagram_2.svg"
    occupied.write_text("keep", encoding="utf-8")
    request = CircularBatchRequest(
        records=(_memory_input("batch-a"), _memory_input("batch-b")),
        output_policy=CircularBatchOutputPolicy(
            output_prefix=tmp_path / "diagram",
        ),
    )
    monkeypatch.setattr(
        request_render_module,
        "build_request_plan_diagram",
        lambda _plan: pytest.fail(
            "resolved batch policy outputs must be preflighted before building"
        ),
    )

    with pytest.raises(ValidationError, match="already exist"):
        render_request(request)

    assert not (tmp_path / "diagram_1.svg").exists()
    assert occupied.read_text(encoding="utf-8") == "keep"


@pytest.mark.circular
@pytest.mark.parametrize("target_kind", ("directory", "file-parent"))
def test_render_request_rejects_nonreplaceable_batch_target_before_build(
    target_kind: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    if target_kind == "directory":
        blocked_directory = tmp_path / "blocked.svg"
        blocked_directory.mkdir()
        blocked_output = RenderOutputRequest(
            output_prefix="blocked",
            output_directory=tmp_path,
            overwrite=True,
        )
        expected = "not replaceable files"
    else:
        blocked_parent = tmp_path / "blocked-parent"
        blocked_parent.write_text("not a directory", encoding="utf-8")
        blocked_output = RenderOutputRequest(
            output_prefix="blocked",
            output_directory=blocked_parent,
            overwrite=True,
        )
        expected = "parent path.*not directories"
    request = CircularBatchRequest(
        records=(_memory_input("batch-a"), _memory_input("batch-b")),
        outputs=(
            RenderOutputRequest(
                output_prefix="first",
                output_directory=tmp_path,
                overwrite=True,
            ),
            blocked_output,
        ),
    )
    monkeypatch.setattr(
        request_render_module,
        "build_request_plan_diagram",
        lambda _plan: pytest.fail(
            "nonreplaceable batch targets must be rejected before building"
        ),
    )

    with pytest.raises(ValidationError, match=expected):
        render_request(request)

    assert not (tmp_path / "first.svg").exists()


@pytest.mark.circular
def test_render_request_rejects_implicit_record_path_through_symlink(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    outside = tmp_path / "outside"
    outside.mkdir()
    linked_parent = tmp_path / "linked"
    try:
        linked_parent.symlink_to(outside, target_is_directory=True)
    except OSError as exc:
        pytest.skip(f"directory symlinks are unavailable: {exc}")
    monkeypatch.chdir(tmp_path)
    request = CircularBatchRequest(
        records=(_memory_input("linked/escaped"),),
        output_policy=CircularBatchOutputPolicy(),
    )
    monkeypatch.setattr(
        request_render_module,
        "build_request_plan_diagram",
        lambda _plan: pytest.fail(
            "unsafe implicit output must be rejected before building"
        ),
    )

    with pytest.raises(
        ValidationError,
        match="cannot be used as an implicit output filename prefix",
    ):
        render_request(request)

    assert not (outside / "escaped.svg").exists()


@pytest.mark.parametrize("mode", ("circular", "linear"))
def test_render_request_preflights_every_single_request_format_before_build(
    mode: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    svg_path = tmp_path / "diagram.svg"
    svg_path.write_text("keep", encoding="utf-8")
    blocked_png = tmp_path / "diagram.png"
    blocked_png.mkdir()
    output = RenderOutputRequest(
        output_prefix="diagram",
        output_directory=tmp_path,
        formats=("png",),
        overwrite=True,
    )
    request = (
        CircularDiagramRequest(
            records=(_memory_input("record"),),
            output=output,
        )
        if mode == "circular"
        else LinearDiagramRequest(
            records=(_memory_input("record"),),
            output=output,
        )
    )
    monkeypatch.setattr(
        request_render_module,
        "build_request_plan_diagram",
        lambda _plan: pytest.fail(
            "single-request outputs must be preflighted before building"
        ),
    )

    with pytest.raises(ValidationError, match="not replaceable files"):
        render_request(request)

    assert svg_path.read_text(encoding="utf-8") == "keep"
    assert blocked_png.is_dir()


@pytest.mark.parametrize("mode", ["single", "grid", "batch", "linear"])
@pytest.mark.parametrize("all_missed", [False, True])
def test_annotation_resolution_is_once_and_batch_indices_remain_global(
    mode, all_missed, monkeypatch, tmp_path
):
    from dataclasses import FrozenInstanceError
    from gbdraw.annotations import (
        AnnotationOptions,
        AnnotationSet,
        FeatureSpan,
        RegionAnnotation,
    )
    import gbdraw.annotations.resolve as resolver

    records = [_seqrecord("same", "ACGT" * 100), _seqrecord("same", "ACGT" * 100)]
    for record in records:
        record.annotations["topology"] = "circular"
        record.features = [
            SeqFeature(
                FeatureLocation(10, 20), type="CDS", qualifiers={"gene": ["present"]}
            )
        ]
    if mode == "single":
        records = records[:1]
    binding = parse_record_selector("#1" if mode == "single" else "#2")
    rows = (
        RegionAnnotation(
            "missing",
            FeatureSpan(
                binding,
                ("gene=present", "gene=PRIVATE-MISSING", "gene=PRIVATE-MISSING"),
            ),
            label="SKIPPED",
            legend_label="SKIPPED LEGEND",
        ),
    )
    if not all_missed:
        rows += (
            RegionAnnotation(
                "matched", FeatureSpan(binding, ("gene=present",)), label="MATCHED"
            ),
        )
    annotations = AnnotationOptions(sets=(AnnotationSet("s", rows),))
    options = (LinearDiagramOptions if mode == "linear" else CircularDiagramOptions)(
        annotations=annotations
    )
    inputs = tuple(RecordInput(InMemoryRecordSource(record)) for record in records)
    output = RenderOutputRequest(
        output_prefix=mode, output_directory=tmp_path, formats=("svg",)
    )
    if mode == "batch":
        request = CircularBatchRequest(
            records=inputs,
            options=options,
            outputs=tuple(replace_output(output, f"batch-{i}") for i in range(2)),
        )
    elif mode == "linear":
        request = LinearDiagramRequest(records=inputs, options=options, output=output)
    else:
        request = CircularDiagramRequest(
            records=inputs,
            options=options,
            output=output,
            layout=CircularMultiRecordOptions() if mode == "grid" else None,
            grouping=mode,
        )
    count = 0
    original = resolver.resolve_annotation_set

    def counted(*args, **kwargs):
        nonlocal count
        count += 1
        return original(*args, **kwargs)

    monkeypatch.setattr(resolver, "resolve_annotation_set", counted)
    plan = plan_request(request)
    prepared = build_request_plan_diagram(plan)
    rendered = request_render_module.render_prepared_request(
        prepared, include_feature_catalog=True
    )
    items = rendered.items if mode == "batch" else (rendered,)
    prepared_items = prepared.items if mode == "batch" else (prepared,)
    assert count == 1
    warnings = tuple(w for item in items for w in item.annotation_warnings)
    assert len(warnings) == 1
    warning = warnings[0]
    assert (warning.record_index, warning.record_id, warning.missing_count) == (
        0 if mode == "single" else 1,
        "same",
        1,
    )
    with pytest.raises(FrozenInstanceError):
        warning.missing_count = 10
    if mode == "batch":
        assert items[0].annotation_warnings == ()
        assert items[1].annotation_warnings == warnings
        assert all(
            mark.record_index == 0
            for mark in prepared_items[1].resolved_annotations.annotations
        )
    for item, built in zip(items, prepared_items, strict=True):
        svg = item.output_paths[0].read_text()
        assert "SKIPPED" not in svg
        assert "PRIVATE-MISSING" not in svg
        if all_missed:
            assert not built.resolved_annotations.annotations
        assert item.annotation_warnings is built.resolved_annotations.warnings
    assert request.options.annotations.sets[0].annotations == rows


def replace_output(output, prefix):
    from dataclasses import replace

    return replace(output, output_prefix=prefix)


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("transform", ["crop", "reverse", "rotation"])
def test_selector_skip_preserves_source_local_and_transformed_geometry(mode, transform):
    from gbdraw.annotations import (
        AnnotationOptions,
        AnnotationSet,
        CoordinateSpan,
        FeatureSpan,
        RegionAnnotation,
    )
    from gbdraw.api.requests import RecordDisplayOptions

    record = _seqrecord("r", "ACGT" * 100)
    record.annotations["topology"] = "circular"
    record.features = [
        SeqFeature(
            FeatureLocation(110, 120), type="CDS", qualifiers={"gene": ["present"]}
        )
    ]
    region = (
        parse_region_spec("101-300:rc" if transform == "reverse" else "101-300")
        if transform != "rotation"
        else None
    )
    source = RecordInput(
        InMemoryRecordSource(record),
        region=region,
        display=RecordDisplayOptions(start_coordinate=350)
        if transform == "rotation"
        else RecordDisplayOptions(),
    )
    expected = (
        ((110, 120),)
        if transform == "rotation"
        else (((180, 190),) if transform == "reverse" else ((10, 20),))
    )
    local_start, local_end = expected[0]
    rows = (
        RegionAnnotation("feature", FeatureSpan(None, ("gene=present",))),
        RegionAnnotation("source", CoordinateSpan(None, 111, 120)),
        RegionAnnotation(
            "local",
            CoordinateSpan(None, local_start + 1, local_end, coordinate_space="local"),
        ),
        RegionAnnotation(
            "missing", FeatureSpan(None, ("gene=present", "gene=missing"))
        ),
    )
    options = (CircularDiagramOptions if mode == "circular" else LinearDiagramOptions)(
        annotations=AnnotationOptions(sets=(AnnotationSet("s", rows),))
    )
    request = (CircularDiagramRequest if mode == "circular" else LinearDiagramRequest)(
        records=(source,), options=options
    )
    plan = plan_request(request)
    assert [mark.segments for mark in plan.resolved_annotations.annotations] == [
        expected
    ] * 3
    assert len(plan.resolved_annotations.warnings) == 1
    from gbdraw.annotations.planning import prepare_annotation_track_slots
    from gbdraw.tracks import CircularTrackSlot, LinearTrackSlot

    _, projected, _ = prepare_annotation_track_slots(
        plan.resolved_annotations,
        plan.records,
        None,
        mode=mode,
        default_slots=list,
        slot_factory=CircularTrackSlot if mode == "circular" else LinearTrackSlot,
        record_transforms=plan.transforms,
    )
    assert len({mark.geometry_segments for mark in projected.annotations}) == 1
    assert projected.warnings is plan.resolved_annotations.warnings


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_cli_reports_each_successful_annotation_warning_once(mode, tmp_path, caplog):
    from Bio import SeqIO
    from gbdraw.circular import circular_main
    from gbdraw.linear import linear_main

    record = _seqrecord("cli-warning", "ACGT" * 100)
    record.annotations["topology"] = "circular"
    source = tmp_path / "genome.gbk"
    SeqIO.write(record, source, "genbank")
    table = tmp_path / "annotations.tsv"
    table.write_text(
        "set_id\tid\tmark\tfeature_selector\nregions\tskipped\tline\tgene=PRIVATE-MISSING;gene=PRIVATE-MISSING\n"
    )
    (circular_main if mode == "circular" else linear_main)(
        [
            "--gbk",
            str(source),
            "-o",
            str(tmp_path / mode),
            "-f",
            "svg",
            "--annotation_table",
            str(table),
        ]
    )
    warnings = [
        record.message
        for record in caplog.records
        if "feature_selector_unmatched" in record.message
    ]
    assert len(warnings) == 1
    assert "regions/skipped" in warnings[0] and "record #1 (cli-warning)" in warnings[0]
    assert "1 feature selector(s) unmatched" in warnings[0]
    assert "PRIVATE-MISSING" not in caplog.text
    assert (tmp_path / f"{mode}.svg").is_file()


# Item B: the Web wrapper enters a private switch under which a linear build
# keeps the derived-entry checks (identity manifest, canonical columns, the
# canonical encoding of the computed result) but does not build the payloads.
# The CLI and the Python API never enter it.
_RECORDED_DERIVED_ENTRIES = {
    # Recorded at the base (a86dd2d74) from the three-record protein fixture;
    # re-recorded when each pair's `rows` became `canonicalTsv` (D-66), and when
    # one owner built the identity, key and pairs (OV-1063: semantics v2, the
    # write-only `orthogroups` member gone, the paralog-link limit in the
    # orthogroup block), and when stored results moved to the search frame
    # (OV-1145: semantics v3), and when Collinear blocks became longest chains
    # and the block E-value column went (OV-2294..2296, OV-2300: semantics v4),
    # and when the default merge orientation became "strand", which "either"
    # was a spelling of (OV-2301), and when the Web began to carry a CDS's arc
    # across the origin (OV-2368: semantics v5), and when score ties began to
    # follow the CDS order (OV-2370: semantics v6; these bytes change only by the token).
    "similarity_groups": (
        "e0545e9b7d1b28a8610ad993ecf8b95bd1be1d712463866636fb60ab4c687fd5",
        "037eefa5685fd55a2eb4eeda3b20c511ae3a57dd0a2cba0c98d18f11d52fc8b3",
    ),
    "collinear": (
        "975e84731ddc149abc8b6024c11300e76ee516c78c0c415bd69659058830a1df",
        "1a22f3f688db43bffed21dacf6f1ac40266242372096c19e047889aa58914b8f",
    ),
}


def _derived_entries_digest(entries: object) -> str:
    import hashlib
    import json

    return hashlib.sha256(
        json.dumps([dict(entry) for entry in entries], sort_keys=True).encode()
    ).hexdigest()


def _derived_identity_test_context(*, source_mode: str = "orthogroup") -> SimpleNamespace:
    """Two records, one displayed table, a typed result and one raw entry per search."""

    records = (_seqrecord("a"), _seqrecord("b"))
    request = LinearDiagramRequest(
        records=tuple(
            RecordInput(source=InMemoryRecordSource(record), record_key=f"record-{index + 1}")
            for index, record in enumerate(records)
        ),
        options=LinearDiagramOptions(),
    )
    metadata = diagram_module.LinearDiagramMetadata(
        protein_comparisons=(DataFrame(columns=request_render_module.COMPARISON_COLUMNS),),
        orthogroups=OrthogroupResult({}, {}),
    )
    manifest = SimpleNamespace(
        record_instances={
            f"record-{index}": {
                "runtimeBindingHash": f"sha256:runtime-{index}",
                "displayBindingHash": f"sha256:display-{index}",
            }
            for index in (1, 2)
        }
    )
    artifacts = request_render_module._PreparedLinearArtifacts(
        cache=None,
        extraction=SimpleNamespace(identity_manifest=manifest),
        nucleotide_entries=(),
        passthrough_derived_entries=(),
        source_mode=source_mode,
    )
    raw_entries = tuple(
        {
            "schema": 4,
            "kind": "raw-losat",
            "identityKind": "protein",
            "idEncoding": "runtime-handle-v1",
            "program": "blastp",
            "text": "",
            "key": f"raw-{query}-{subject}",
            "queryProteinSetHash": "sha256:proteins",
            "subjectProteinSetHash": "sha256:proteins",
            "queryRuntimeBindingHash": f"sha256:runtime-{query}",
            "subjectRuntimeBindingHash": f"sha256:runtime-{subject}",
            "queryRecordInstanceKey": f"record-{query}",
            "subjectRecordInstanceKey": f"record-{subject}",
        }
        for query, subject in ((1, 1), (1, 2), (2, 1), (2, 2))
    )
    return SimpleNamespace(
        records=records,
        request=request,
        metadata=metadata,
        artifacts=artifacts,
        raw_entries=raw_entries,
    )


def _build_derived_entries(context: SimpleNamespace) -> tuple[object, ...]:
    return request_render_module._build_current_derived_entries(
        context.metadata,
        context.request,
        context.records,
        None,
        context.artifacts,
        context.raw_entries,
    )


@pytest.mark.parametrize("mode", sorted(_RECORDED_DERIVED_ENTRIES))
def test_derived_entries_are_built_outside_the_web_switch_only(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, mode: str
) -> None:
    import gbdraw.analysis.protein_colinearity as protein_colinearity_module
    from tests.test_render_stage_protein_analysis import _fake_losatp, _request

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", _fake_losatp)
    request, _identities = _request(mode, tmp_path)

    built = build_request_diagram(request)
    key, digest = _RECORDED_DERIVED_ENTRIES[mode]
    assert [entry["key"] for entry in built.losat_derived_cache_entries] == [key]
    assert _derived_entries_digest(built.losat_derived_cache_entries) == digest

    def fail(*_args, **_kwargs):
        raise AssertionError("the Web build must not build derived payloads")

    with request_render_module._without_derived_losat_entries():
        with monkeypatch.context() as patch:
            patch.setattr(request_render_module, "derived_losatp_identity", fail)
            patch.setattr(request_render_module, "derived_pair_payload", fail)
            skipped = build_request_diagram(request)

    assert skipped.losat_derived_cache_entries == ()
    assert skipped.drawing.tostring() == built.drawing.tostring()
    assert skipped.losat_cache_entries == built.losat_cache_entries
    assert skipped.protein_identity_manifest == built.protein_identity_manifest
    assert request_render_module._DERIVED_LOSAT_ENTRIES_WANTED.get() is True


def _missing_manifest(context: SimpleNamespace) -> None:
    from dataclasses import replace

    context.artifacts = replace(
        context.artifacts, extraction=SimpleNamespace(identity_manifest=None)
    )


def _missing_direct_column(context: SimpleNamespace) -> None:
    context.metadata = diagram_module.LinearDiagramMetadata(
        protein_comparisons=(
            DataFrame(columns=request_render_module.COMPARISON_COLUMNS[:-1]),
        ),
    )


def _missing_explicit_column(context: SimpleNamespace) -> None:
    context.metadata = diagram_module.LinearDiagramMetadata(
        protein_comparisons=(),
        linear_comparisons=(
            SimpleNamespace(
                matches=DataFrame(columns=["query_protein_id", "subject_protein_id"]),
                query_record_index=0,
                subject_record_index=1,
            ),
        ),
    )


def _unencodable_result(context: SimpleNamespace) -> None:
    import gbdraw.session_request_codec as codec_module

    def refuse(*_args, **_kwargs):
        raise codec_module.CanonicalRequestEncodingError("not encodable")

    context.monkeypatch.setattr(codec_module, "encode_canonical_typed_resource", refuse)
    context.metadata = diagram_module.LinearDiagramMetadata(
        protein_comparisons=context.metadata.protein_comparisons,
        orthogroups=SimpleNamespace(orthogroups={}),
    )


@pytest.mark.parametrize("inside_switch", [False, True], ids=["outside", "inside"])
@pytest.mark.parametrize(
    ("break_input", "error", "message"),
    [
        pytest.param(_missing_manifest, ValidationError, "identity manifest", id="manifest"),
        pytest.param(_missing_direct_column, ValidationError, "canonical column", id="direct-column"),
        pytest.param(_missing_explicit_column, ValidationError, "canonical column", id="explicit-column"),
        pytest.param(
            _unencodable_result, CanonicalRequestEncodingError, "not encodable", id="encode"
        ),
    ],
)
def test_derived_entry_checks_raise_inside_and_outside_the_web_switch(
    monkeypatch: pytest.MonkeyPatch,
    break_input,
    error: type[Exception],
    message: str,
    inside_switch: bool,
) -> None:
    context = _derived_identity_test_context(source_mode="orthogroup")
    context.monkeypatch = monkeypatch
    break_input(context)

    with pytest.raises(error, match=message):
        if inside_switch:
            with request_render_module._without_derived_losat_entries():
                _build_derived_entries(context)
        else:
            _build_derived_entries(context)
    assert request_render_module._DERIVED_LOSAT_ENTRIES_WANTED.get() is True


@pytest.mark.parametrize("inside_switch", [False, True], ids=["outside", "inside"])
@pytest.mark.parametrize("mode", ["pairwise", "orthogroup", "collinear"])
def test_ordered_protein_table_past_the_last_record_is_refused_in_every_mode(
    mode: str,
    inside_switch: bool,
) -> None:
    # OV-977 (D-67 A): table n joins records n and n + 1, so two records take
    # one table. Pairwise used to render and drop the second table; with no
    # raw LOSAT entry this also pins the OV-976 refusal (#1129 review F-1).
    frame = DataFrame(columns=request_render_module.COMPARISON_COLUMNS)
    request = LinearDiagramRequest(
        records=(_memory_input("a"), _memory_input("b")),
        options=LinearDiagramOptions(
            protein_comparisons=(frame, frame.copy()),
            orthogroups=OrthogroupResult({}, {}) if mode == "orthogroup" else None,
            # The stored results give the mode (stored_protein_result_mode).
            collinearity_blocks=CollinearityResult(blocks=()) if mode == "collinear" else None,
        ),
    )
    artifacts = CurrentRequestArtifacts()

    with pytest.raises(
        ValidationError,
        match="Protein comparison table 2 has no adjacent record pair: the request has 2 records",
    ) as raised:
        if inside_switch:
            with request_render_module._without_derived_losat_entries():
                build_request_diagram(request, artifacts=artifacts)
        else:
            build_request_diagram(request, artifacts=artifacts)
    assert raised.value.diagnostic == {"code": "COMPARISON_INPUT"}


def test_derived_entry_switch_returns_nothing_when_there_is_nothing_to_build(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.session_request_codec as codec_module

    def refuse(*_args, **_kwargs):
        raise AssertionError("an empty derivation encodes nothing")

    monkeypatch.setattr(codec_module, "encode_canonical_typed_resource", refuse)
    context = _derived_identity_test_context(source_mode="orthogroup")
    context.metadata = diagram_module.LinearDiagramMetadata(
        protein_comparisons=(),
        orthogroups=SimpleNamespace(orthogroups={}),
    )

    assert _build_derived_entries(context) == ()
    with request_render_module._without_derived_losat_entries():
        assert _build_derived_entries(context) == ()


def test_derived_entry_switch_is_reset_after_an_exception() -> None:
    context = _derived_identity_test_context(source_mode="orthogroup")
    (expected,) = _build_derived_entries(context)

    with pytest.raises(KeyboardInterrupt):
        with request_render_module._without_derived_losat_entries():
            assert request_render_module._DERIVED_LOSAT_ENTRIES_WANTED.get() is False
            raise KeyboardInterrupt

    assert request_render_module._DERIVED_LOSAT_ENTRIES_WANTED.get() is True
    assert _build_derived_entries(context) == (expected,)


@pytest.mark.parametrize("mode", ["similarity_groups", "collinear"])
def test_a_session_stores_the_protein_results_of_a_reversed_record_in_its_search_frame(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, mode: str,
) -> None:
    # OV-1145: the stored results do not depend on the drawn strand.
    import gbdraw.analysis.protein_colinearity as protein_colinearity_module
    from gbdraw.api.request_render import stored_protein_result_request
    from tests.test_render_stage_protein_analysis import _fake_losatp, _request

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", _fake_losatp)
    forward, _identities = _request(mode, tmp_path)
    reversed_request = replace(forward, records=tuple(
        replace(record, presentation=replace(record.presentation, reverse_complement=index == 1))
        for index, record in enumerate(forward.records)
    ))

    def spans(orthogroups, collinearity, tables) -> dict[tuple[str, str], set[tuple[object, ...]]]:
        """Each protein's spans by item kind (the fake search pairs by rank, so pairs differ)."""

        found: dict[tuple[str, str], set[tuple[object, ...]]] = {}
        groups = orthogroups.orthogroups.values() if orthogroups is not None else ()
        for member in (member for group in groups for member in group):
            found.setdefault(("member", member.protein_id), set()).add((member.start, member.end, member.strand))
        blocks = collinearity.blocks if collinearity is not None else ()
        for anchor in (anchor for block in blocks for anchor in block.anchors):
            for role in ("query", "subject"):
                found.setdefault(("anchor", getattr(anchor, f"{role}_protein_id")), set()).add(tuple(
                    getattr(anchor, f"{role}_{field}") for field in ("start", "end", "strand", "view_feature_svg_id")
                ))
        for table in tables or ():
            for row in table.to_dict("records"):
                for role, prefix in (("query", "q"), ("subject", "s")):
                    found.setdefault(("row", row[role]), set()).add((row[f"{prefix}start"], row[f"{prefix}end"]))
        return found

    def stored(request: LinearDiagramRequest) -> tuple[dict, dict]:
        built = build_request_diagram(request)
        assert built.linear_metadata is not None
        drawn = built.linear_metadata
        options = stored_protein_result_request(request, drawn).options
        return (
            spans(options.orthogroups, options.collinearity_blocks, options.protein_comparisons),
            spans(drawn.orthogroups, drawn.collinearity_result, drawn.protein_comparisons),
        )

    expected, forward_drawn = stored(forward)
    actual, reversed_drawn = stored(reversed_request)
    # Forward records: the stored results are the drawn ones (Collinear stores no members).
    assert expected and all(forward_drawn[key] == value for key, value in expected.items())
    assert any(reversed_drawn[key] != value for key, value in expected.items())  # drawn is V
    assert all(actual[key] <= expected[key] for key in actual if key in expected)
    assert actual.keys() <= expected.keys()
    assert {kind for kind, _protein in actual} == {kind for kind, _protein in expected}
