"""The input summary: what a render read and drew, logged by the CLI and carried to the Web.

A record with no feature to draw and a comparison table whose rows the thresholds
all leave out draw nothing; the run still draws and says why (one owner,
``gbdraw.api.input_summary``). A UTF-8 byte order mark no longer hides a file's
first record (OV-2354).
"""

from __future__ import annotations

import base64
import gzip
import json
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path

import pytest
from Bio.SeqRecord import SeqRecord

import gbdraw
from gbdraw.api import (
    GenBankInputSource,
    LinearDiagramOptions,
    LinearDiagramRequest,
    RecordInput,
    RenderOutputRequest,
    render_request,
)
from gbdraw.api.input_summary import InputSummary, input_summary_lines, input_warnings
from gbdraw.comparisons.losat_fasta import LosatFasta
from gbdraw.io.comparisons import ComparisonRowTally
from gbdraw.linear_comparison import ComparisonTableTally
from gbdraw.io.genome import parse_gff_fasta, read_flat_file_records
from gbdraw.session import SessionDocument, build_session_document
from tests.utils.session_files import embedded_session, load_session_mapping
from tests.test_web_helper_prepared_lookup import (  # noqa: F401 - the Worker's Python helpers fixture
    helpers,
)
from gbdraw.web_support.request_render import (
    _render_staged_canonical_web_request_with_prepared_inputs,
    render_embedded_canonical_web_request,
)

ROOT = Path(__file__).resolve().parents[1]
VARIANTS = ROOT / "tests" / "fixtures" / "input_variants"
ZERO_FEATURES = VARIANTS / "zero_features_record.gb"
QUERY = VARIANTS / "prokka_locus_tag_only.gb"
WITH_REPEATS = ROOT / "tests" / "test_inputs" / "NC_001879.gbk"
SUBJECT = VARIANTS / "rast_seed_dbxref.gb"
ROWS_BELOW_IDENTITY = VARIANTS / "blast_rows_below_identity.tsv"
BOM = b"\xef\xbb\xbf"

ZERO_FEATURES_WARNING = (
    "WARNING: Record EMPTY001.1 (zero_features_record.gb) has no feature to draw: it has no features."
)
FILTERED_OUT_WARNING = (
    "WARNING: Comparison table blast_rows_below_identity.tsv (record #1 PROKKA01.1 and record #2 RAST0001.1): "
    "the thresholds leave out all 5 rows, so no match is drawn: 5 rows below identity 70% (best 65.2%)."
)


def _gbdraw(*args: str, cwd: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-c", "import sys; from gbdraw.cli import main; sys.argv[0] = 'gbdraw'; sys.exit(main())", *args],
        cwd=cwd, capture_output=True, text=True, env={"PYTHONPATH": str(ROOT), "PATH": ""}, check=False,
    )


def _lines(run: subprocess.CompletedProcess[str]) -> list[str]:
    """The CLI's log lines: every level goes to stderr, and stdout stays empty."""
    assert run.stdout == ""
    return run.stderr.splitlines()


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_cli_warns_about_a_record_with_no_feature_and_still_draws(tmp_path: Path, mode: str) -> None:
    run = _gbdraw(mode, "--gbk", str(ZERO_FEATURES), "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    lines = _lines(run)
    assert "INFO: Record EMPTY001.1 (zero_features_record.gb), record 1 of 1, 1,000 bp: drew 0 features." in lines
    assert ZERO_FEATURES_WARNING in lines
    assert (tmp_path / "out.svg").is_file()


def test_one_circle_summary_says_a_record_left_off_the_circle_is_not_drawn(tmp_path: Path) -> None:
    """A record shorter than the one-circle minimum is not drawn: its line says so, and it gets no
    no-feature warning (OV-3160)."""
    run = _gbdraw(
        "circular", "--gbk", str(QUERY), str(ZERO_FEATURES), "--one_circle", "--one_circle_min_length", "2000",
        "-o", "out", "-f", "svg", cwd=tmp_path,
    )

    assert run.returncode == 0, run.stderr
    lines = _lines(run)
    assert (
        "INFO: Record EMPTY001.1 (zero_features_record.gb), record 1 of 1, 1,000 bp: not drawn, "
        "shorter than 2,000 bp, the shortest record drawn on one circle."
    ) in lines
    assert ZERO_FEATURES_WARNING not in lines
    assert any(line.startswith("INFO: Record PROKKA01.1 (prokka_locus_tag_only.gb), record 1 of 1, 3,000 bp: drew ")
               for line in lines)


def test_cli_names_the_types_a_record_has_when_none_is_drawn(tmp_path: Path) -> None:
    run = _gbdraw("circular", "--gbk", str(QUERY), "-k", "misc_RNA", "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    assert (
        "WARNING: Record PROKKA01.1 (prokka_locus_tag_only.gb) has no feature to draw: its 2 CDS, 1 rRNA, "
        "1 source, 1 tRNA features are of types not drawn; add a type to the feature types to draw "
        "(-k/--features) to draw it."
    ) in _lines(run)


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_cli_says_a_track_stack_without_a_features_slot_draws_no_feature(tmp_path: Path, mode: str) -> None:
    """The stack draws no feature, so the line claims none and no input warning is raised (OV-2797)."""
    slot = f"--{mode}_track_slot"
    run = _gbdraw(
        mode, "--gbk", str(QUERY), slot, "gc:gc_content", slot, "skew:gc_skew", "-o", "out", "-f", "svg", cwd=tmp_path
    )

    assert run.returncode == 0, run.stderr
    lines = _lines(run)
    assert (
        "INFO: Record PROKKA01.1 (prokka_locus_tag_only.gb), record 1 of 1, 3,000 bp: "
        "drew no features (no enabled features track slot)."
    ) in lines
    assert not any(line.startswith("WARNING:") for line in lines), lines


REGION_SET_TABLE = "set_id\tid\tmark\tstart\tend\tlabel\nislands\tisland1\tbracket\t500\t1500\tIsland 1\n"
REGION_SET_LEFT_OUT_WARNING = (
    "WARNING: Region annotation set islands is not drawn: no annotations track slot names it. "
    "Add an annotations track slot for it (set_id=islands) to draw it."
)


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_cli_warns_once_about_a_region_set_the_track_stack_leaves_out(tmp_path: Path, mode: str) -> None:
    """A custom stack draws only the sets its annotations slots name; the run says which set it leaves out and how
    to draw it, once (OV-3007)."""
    table = tmp_path / "regions.tsv"
    table.write_text(REGION_SET_TABLE, encoding="utf-8")
    slot = f"--{mode}_track_slot"
    run = _gbdraw(
        mode, "--gbk", str(QUERY), "--annotation_table", str(table), slot, "features:features",
        "-o", "out", "-f", "svg", cwd=tmp_path,
    )

    assert run.returncode == 0, run.stderr
    assert [line for line in _lines(run) if line.startswith("WARNING:")] == [REGION_SET_LEFT_OUT_WARNING]
    assert (tmp_path / "out.svg").is_file()


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("slots", [(), ("features:features", "islands:annotations@set_id=islands")])
def test_cli_keeps_quiet_when_every_region_set_is_drawn(tmp_path: Path, mode: str, slots: tuple[str, ...]) -> None:
    """Without a stack every set gets its automatic slot; a stack that names the set draws it (OV-3007)."""
    table = tmp_path / "regions.tsv"
    table.write_text(REGION_SET_TABLE, encoding="utf-8")
    extra = [arg for spec in slots for arg in (f"--{mode}_track_slot", spec)]
    run = _gbdraw(
        mode, "--gbk", str(QUERY), "--annotation_table", str(table), *extra, "-o", "out", "-f", "svg", cwd=tmp_path,
    )

    assert run.returncode == 0, run.stderr
    assert not any(line.startswith("WARNING:") for line in _lines(run)), run.stderr


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_cli_draws_a_stack_without_a_features_slot_for_a_record_with_underlays(tmp_path: Path, mode: str) -> None:
    """repeat_region is drawn as an underlay by default; a stack without a features slot draws it no more than the
    other features, and the run succeeds (OV-2801)."""
    slot = f"--{mode}_track_slot"
    run = _gbdraw(mode, "--gbk", str(WITH_REPEATS), slot, "gc:gc_content", "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    lines = _lines(run)
    assert (
        "INFO: Record NC_001879.2 (NC_001879.gbk), record 1 of 1, 155,943 bp: "
        "drew no features (no enabled features track slot)."
    ) in lines
    assert not any(line.startswith("WARNING:") for line in lines), lines
    svg = (tmp_path / "out.svg").read_text()
    assert 'data-gbdraw-auto-feature-underlay="true"' not in svg
    assert 'data-legend-key="repeat_region"' not in svg


def test_cli_warns_when_the_thresholds_leave_out_every_comparison_row(tmp_path: Path) -> None:
    run = _gbdraw(
        "linear", "--gbk", str(QUERY), str(SUBJECT), "-b", str(ROWS_BELOW_IDENTITY), "--identity", "70",
        "-o", "out", "-f", "svg", cwd=tmp_path,
    )

    assert run.returncode == 0, run.stderr
    lines = _lines(run)
    assert (
        "INFO: Comparison table blast_rows_below_identity.tsv (record #1 PROKKA01.1 and record #2 RAST0001.1): "
        "kept 0 of 5 rows; 5 rows below identity 70% (best 65.2%)."
    ) in lines
    assert FILTERED_OUT_WARNING in lines
    assert (tmp_path / "out.svg").is_file()


def test_cli_reports_each_threshold_and_keeps_quiet_when_rows_remain(tmp_path: Path) -> None:
    run = _gbdraw(
        "linear", "--gbk", str(QUERY), str(SUBJECT), "-b", str(ROWS_BELOW_IDENTITY), "--identity", "60",
        "--bitscore", "100", "-o", "out", "-f", "svg", cwd=tmp_path,
    )

    assert run.returncode == 0, run.stderr
    assert (
        "INFO: Comparison table blast_rows_below_identity.tsv (record #1 PROKKA01.1 and record #2 RAST0001.1): "
        "kept 1 of 5 rows; 4 rows below bitscore 100 (best 90); 3 rows below identity 60% (best 58.4%)."
    ) in _lines(run)
    assert not any(line.startswith("WARNING: Comparison table") for line in _lines(run))


def test_cli_stops_with_an_error_when_a_file_has_no_record(tmp_path: Path) -> None:
    empty = tmp_path / "empty.gb"
    empty.write_text("")
    run = _gbdraw("circular", "--gbk", str(empty), "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 1
    assert f"ERROR: {empty} is empty: it has no GenBank, DDBJ or EMBL flat file record." in _lines(run)
    assert not (tmp_path / "out.svg").exists()


def test_gff3_summary_counts_the_types_the_type_filter_left_out(tmp_path: Path) -> None:
    run = _gbdraw(
        "circular", "--gff", str(VARIANTS / "ncbi_gene_mrna_cds.gff3"), "--fasta", str(VARIANTS / "ncbi_gene_mrna_cds.fasta"),
        "-o", "out", "-f", "svg", cwd=tmp_path,
    )

    assert run.returncode == 0, run.stderr
    assert (
        "INFO: Record ctg1 (ncbi_gene_mrna_cds.gff3), record 1 of 1, 3,000 bp: drew 2 features (2 CDS); "
        "left out 3 exon, 2 gene, 1 mRNA, 1 region (types not drawn)."
    ) in _lines(run)


def test_cli_summary_names_a_cropped_region(tmp_path: Path) -> None:
    run = _gbdraw("linear", "--gbk", str(QUERY), "--region", "PROKKA01.1:1001-2000", "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    assert (
        "INFO: Record PROKKA01.1 (prokka_locus_tag_only.gb), record 1 of 1, 1,001..2,000 of 3,000 bp: "
        "drew 3 features (1 CDS, 1 rRNA, 1 tRNA); left out 1 source (type not drawn)."
    ) in _lines(run)


def _embedded(document: SessionDocument) -> dict:
    return embedded_session(document.to_dict(), document.resources.sources)


def test_web_reply_carries_the_lines_and_warnings_the_cli_logs(tmp_path: Path) -> None:
    """Parity: the Web shows the summary the CLI logs, from the same owner."""

    request = LinearDiagramRequest(
        records=tuple(RecordInput(source=GenBankInputSource(path)) for path in (QUERY, SUBJECT)),
        options=LinearDiagramOptions(blast_files=(str(ROWS_BELOW_IDENTITY),), identity=70.0),
        output=RenderOutputRequest(output_prefix="summary", formats=("svg",), output_directory=tmp_path / "cli"),
    )
    rendered = render_request(request)

    document = _embedded(build_session_document(request))
    reply = render_embedded_canonical_web_request(
        document["drawings"][0]["renderRequest"], resources=document["resources"], workspace=tmp_path / "web",
    )
    summary = rendered.input_summary
    assert reply["metadata"]["inputSummaries"] == [{
        "resultIndex": 0,
        "resultName": "summary.svg",
        "lines": list(input_summary_lines(summary)),
        "warnings": [{"code": "comparison_rows_filtered_out", "message": FILTERED_OUT_WARNING.removeprefix("WARNING: ")}],
        "records": [{"sourceLength": record.source_length, "region": None}
                    for record in summary.records],
        "linearWrap": None,
        "oneCircleOmitted": [],
    }]
    assert [item.code for item in input_warnings(summary)] == ["comparison_rows_filtered_out"]

    # The Worker stages each resource under its content token; the summary names the file the page read.
    workspace = tmp_path / "gbdraw-web-render-1"
    (workspace / "resources").mkdir(parents=True)
    (workspace / ".gbdraw-worker-render-workspace").touch()
    cache = tmp_path / "gbdraw-web-render-resource-cache"
    cache.mkdir()
    paths, names = {}, {}
    for index, (resource_id, entry) in enumerate(document["resources"].items(), start=1):
        token = cache / f"{index:064x}.bin"
        token.write_bytes(base64.b64decode(entry["data"], validate=True))
        paths[resource_id] = workspace / "resources" / f"{index:04d}.bin"
        paths[resource_id].symlink_to(token)
        names[resource_id] = entry["name"]
    staged = _render_staged_canonical_web_request_with_prepared_inputs(
        document["drawings"][0]["renderRequest"], resource_paths=paths, workspace=workspace, _resource_names=names,
    )
    assert staged["metadata"]["inputSummaries"] == reply["metadata"]["inputSummaries"]


_PAIR = "record #1 PROKKA01.1 and record #2 RAST0001.1"


def _staged_reply(payload: dict, resources: dict, folder: Path, names: dict[str, str] | None = None) -> dict:
    """The Worker's reply: each resource staged under a content token, named by the page's ``resourceManifest``
    name (``names``; else the Session's name, as after a Load)."""

    workspace = folder / "gbdraw-web-render-1"
    (workspace / "resources").mkdir(parents=True)
    (workspace / ".gbdraw-worker-render-workspace").touch()
    cache = folder / "gbdraw-web-render-resource-cache"
    cache.mkdir()
    paths, manifest = {}, {}
    for index, (resource_id, entry) in enumerate(resources.items(), start=1):
        token = cache / f"{index:064x}.bin"
        token.write_bytes(base64.b64decode(entry["data"], validate=True))
        paths[resource_id] = workspace / "resources" / f"{index:04d}.bin"
        paths[resource_id].symlink_to(token)
        manifest[resource_id] = (names or {}).get(resource_id, entry["name"])
    return _render_staged_canonical_web_request_with_prepared_inputs(
        payload, resource_paths=paths, workspace=workspace, _resource_names=manifest,
    )


def _comparison_names(texts: list[str]) -> list[str | None]:
    """The name each comparison line gives its table, or None for a comparison named by its records."""

    names: list[str | None] = []
    for text in texts:
        if text.startswith("Comparison table "):
            names.append(text.removeprefix("Comparison table ").partition(" (record #")[0])
        elif text.startswith("Comparison of "):
            names.append(None)
    return names


def _blast_request(folder: Path, files: list[tuple[str, bytes]]) -> LinearDiagramRequest:
    """QUERY and SUBJECT compared by each of ``files`` (name, bytes): one as a BLAST file, more as tables given
    without their files' text, as a Python caller gives them."""

    paths = []
    for index, (name, content) in enumerate(files, start=1):
        path = folder / "in" / str(index) / name
        path.parent.mkdir(parents=True)
        path.write_bytes(content)
        paths.append(path)
    return LinearDiagramRequest(
        records=tuple(RecordInput(source=GenBankInputSource(path)) for path in (QUERY, SUBJECT)),
        options=LinearDiagramOptions(
            linear_comparisons=tuple(
                _blast_comparison(path) for path in paths
            ) if len(paths) > 1 else None,
            blast_files=(str(paths[0]),) if len(paths) == 1 else None,
            identity=70.0,
        ),
        output=RenderOutputRequest(output_prefix="summary", formats=("svg",), output_directory=folder / "fresh"),
    )


def _blast_document(folder: Path, files: list[tuple[str, bytes]]) -> dict:
    return _embedded(build_session_document(_blast_request(folder, files)))


def _blast_comparison(path: Path) -> object:
    from gbdraw.io.comparisons import read_comparison_table
    from gbdraw.linear_comparison import LinearComparison

    return LinearComparison(0, 1, read_comparison_table(path), source_name=path.name)


def _older_entry(document: dict, resource_id: str, name: str, *, data: bytes | None = None) -> dict:
    """``document`` as a writer before the stored name wrote it: the comparison resource under ``resource_id``
    and ``name``, the entry without ``sourceName``."""

    payload = document["drawings"][0]["renderRequest"]
    (comparison,) = [item for item in payload["comparisons"] if item["kind"] == "nucleotideBlast"]
    entry = document["resources"].pop(comparison["resourceId"])
    if data is not None:
        entry = {**entry, "data": base64.b64encode(data).decode("ascii"), "size": len(data)}
    document["resources"][resource_id] = {**entry, "name": name}
    comparison["resourceId"] = resource_id
    comparison.pop("sourceName", None)
    return document


def _reencoded(document: dict, folder: Path) -> dict:
    """``document`` decoded by the Python API and written again (OV-3557 review M2)."""

    from gbdraw.session import materialize_session, session_to_request

    with materialize_session(load_session_mapping(document), output_directory=folder / "decoded") as materialized:
        request = session_to_request(materialized)
        return _embedded(build_session_document(request))


def _cli_replay_names(document: dict, folder: Path) -> list[str | None]:
    """The comparison names the CLI replay (`gbdraw render --session`) of ``document`` logs."""

    from gbdraw.session import materialize_session, render_session

    with materialize_session(load_session_mapping(document), output_directory=folder / "replay") as materialized:
        summary = render_session(materialized).input_summary
    return _comparison_names(list(input_summary_lines(summary)))


_ROWS = ROWS_BELOW_IDENTITY.read_bytes()
_HITS = [("hits.tsv", _ROWS)]
# Each case: the Session, the names the page's manifest gives its resources (None: the Session's names, as after a
# Load), and the names the CLI replay and the Web show.
_NAMING_CASES = {
    "plain": (lambda folder: _blast_document(folder, _HITS), None, ["hits.tsv"]),
    "empty": (lambda folder: _blast_document(folder, [("hits.tsv", b"")]), None, ["hits.tsv"]),
    "sanitized": (lambda folder: _blast_document(folder, [("my hits.tsv", _ROWS)]), None, ["my hits.tsv"]),
    "two-of-one-name": (
        lambda folder: _blast_document(folder, [("hits.tsv", _ROWS), ("hits.tsv", _ROWS + _ROWS.splitlines(keepends=True)[-1])]),
        None, ["hits.tsv", "hits.tsv"],
    ),
    "re-encoded": (lambda folder: _reencoded(_blast_document(folder, _HITS), folder), None, ["hits.tsv"]),
    # The Web writes the File's name and names the resource "<id>-<sanitized name>"; Generate sends the File.
    "web-upload": (
        lambda folder: _with_source_name(_older_entry(
            _blast_document(folder, _HITS), "comparison-nucleotide-1", "comparison-nucleotide-1-my_hits.tsv",
        ), "my hits.tsv"),
        {"comparison-nucleotide-1": "my hits.tsv"}, ["my hits.tsv"],
    ),
    "gbdraw-made": (
        lambda folder: _with_source_name(_older_entry(
            _blast_document(folder, _HITS), "comparison-losat-1", "comparison-losat-1.tsv",
        ), None),
        None, [None],
    ),
    # OV-3580: a Web LOSATN Generate stores its result as a table gbdraw made; the page stages it under its resource
    # name, which never names the comparison.
    "web-losat-generate": (
        lambda folder: _with_source_name(_older_entry(
            _blast_document(folder, _HITS), "comparison-resolved-1", "comparison-resolved-1-comparison-resolved-1.tsv",
        ), None),
        {"comparison-resolved-1": "comparison-resolved-1-comparison-resolved-1.tsv"}, [None],
    ),
    # Sessions written before the stored name: the name is read from the resource's name.
    "older-web-upload": (
        lambda folder: _older_entry(_blast_document(folder, _HITS), "comparison-nucleotide-1", "comparison-nucleotide-1-hits.tsv"),
        None, ["hits.tsv"],
    ),
    "older-web-losat": (
        lambda folder: _older_entry(
            _blast_document(folder, _HITS), "comparison-resolved-1", "comparison-resolved-1-comparison-resolved-1.tsv",
        ),
        None, [None],
    ),
    "older-cli-losat": (
        lambda folder: _older_entry(_blast_document(folder, _HITS), "comparison-losat-1", "comparison-losat-1.tsv"),
        None, [None],
    ),
    "older-renamed-losat": (
        lambda folder: _older_entry(
            _blast_document(folder, _HITS), "resource-0001",
            "resource-0001-comparison-resolved-1-comparison-resolved-1.tsv",
        ),
        None, [None],
    ),
    "older-renamed-upload": (
        lambda folder: _older_entry(
            _blast_document(folder, _HITS), "resource-0001", "resource-0001-comparison-nucleotide-1-hits.tsv",
        ),
        None, ["hits.tsv"],
    ),
    "older-gzip-ordinal": (
        lambda folder: _older_entry(
            _blast_document(folder, _HITS), "comparison-losat-1-2", "comparison-losat-1.tsv.2.gz",
            data=gzip.compress(_ROWS, mtime=0),
        ),
        None, [None],
    ),
}


def _with_source_name(document: dict, name: str | None) -> dict:
    for item in document["drawings"][0]["renderRequest"]["comparisons"]:
        if item["kind"] == "nucleotideBlast":
            item["sourceName"] = name
    return document


@pytest.mark.parametrize("case", list(_NAMING_CASES))
def test_a_stored_comparison_is_named_alike_by_the_cli_replay_and_the_web(tmp_path: Path, case: str) -> None:
    """OV-3557 (review H2, M1, M2, L1): one stored owner names a comparison. The Session stores the name of the
    file the user gave (none for a table gbdraw made); the CLI replay and the Web Worker read it through one
    function, and the page's manifest name never overrides it. Older Sessions are read by their resource names."""

    build, manifest, shown = _NAMING_CASES[case]
    document = build(tmp_path / "build")
    payload = document["drawings"][0]["renderRequest"]
    reply = _staged_reply(payload, document["resources"], tmp_path / "web", manifest)
    (summary,) = reply["metadata"]["inputSummaries"]
    web = _comparison_names(summary["lines"])
    cli = _cli_replay_names(document, tmp_path / "cli")
    assert (cli, web) == (shown, shown)


def _record_names(texts: list[str]) -> list[str]:
    """The file name each record line gives its record."""

    return [text.partition(" (")[2].partition("), ")[0] for text in texts if text.startswith("Record ")]


def test_a_web_saved_record_is_named_by_its_file_by_the_cli_replay_and_the_web(tmp_path: Path) -> None:
    """OV-3591: a Web Save names each record resource "<id>-<file>" and stores the file the user chose in
    ``webFiles.resourceOriginalNames``. The CLI replay names each record by that stored name, as its fresh render
    did. The Web half supplies the manifest names itself (the stored names, as the page sends them after a Load), so
    it checks only that the Worker names records by the manifest; the page side, which takes the manifest name
    from the Session resource view, is pinned by tests/web/diagram-resource-staging.test.mjs (OV-3591 case)."""

    request = _blast_request(tmp_path / "build", [("hits.tsv", _ROWS)])
    document = _embedded(build_session_document(request))
    fresh = _record_names(list(input_summary_lines(render_request(request).input_summary)))
    assert fresh == [QUERY.name, SUBJECT.name]
    stored = {}
    for record in document["drawings"][0]["renderRequest"]["records"]:
        resource_id = record["source"]["resourceId"]
        entry = document["resources"][resource_id]
        stored[resource_id] = entry["name"]
        entry["name"] = f"{resource_id}-{entry['name']}"
    document.setdefault("webFiles", {})["resourceOriginalNames"] = stored
    payload = document["drawings"][0]["renderRequest"]
    reply = _staged_reply(payload, document["resources"], tmp_path / "web", stored)
    (summary,) = reply["metadata"]["inputSummaries"]
    from gbdraw.session import materialize_session, render_session

    with materialize_session(load_session_mapping(document), output_directory=tmp_path / "replay") as materialized:
        cli = _record_names(list(input_summary_lines(render_session(materialized).input_summary)))
    assert (cli, _record_names(summary["lines"])) == (fresh, fresh)


_SESSIONS = ROOT / "tests" / "fixtures" / "sessions"
# OV-3660: each fixture and the names Web Load gives its record files (logs of origin/dev 3377d9a7e, through
# config.js importSession and Python's upgrade). The rule that names each: a binding name (Session 41), a CLI file
# binding's slot (Sessions 31-33, CLI 42, and a Circular composite's components of CLI 44), the "<resource ID>-"
# prefix (Session 33), and a stored name (Session 50).
_LOADED_RECORD_NAMES = {
    "single.v41-bindings1.json": ["original.gb"],
    "lambda_basic_linear.v31-schema1.gbdraw-session.json.gz": ["NC_001416.gb"],
    "se08-main-linear-cli.v42.gbdraw-session.json.gz": ["record.gb"],
    "feature-edits-linear-crop-rc.v33.gbdraw-session.json.gz": ["record-0.gb", "record-1.gb"],
    "BGC0000708-BGC0000713.schema-v2.gbdraw-session.json.gz": [
        "BGC0000708.gbk", "BGC0000709.gbk", "BGC0000711.gbk", "BGC0000712.gbk", "BGC0000713.gbk",
    ],
    "HmmtDNA-wrap-5kb.v50-web0145.gbdraw-session.json.gz": ["HmmtDNA.gbk"],
    "composite-circular-three-files.v44-schema8.gbdraw-session.json.gz": [
        "SARS-CoV-1.gbk", "SARS-CoV-2.gbk", "MERS-CoV.gbk",
    ],
}


@pytest.mark.parametrize("fixture", list(_LOADED_RECORD_NAMES))
def test_the_cli_replay_names_an_older_sessions_records_as_web_load_does(tmp_path: Path, fixture: str) -> None:
    """OV-3660: `gbdraw render --session` names each record by the file Web Load shows for it, for a Session that
    stores no name: Python's Session migration names the files once, for both."""

    completed = _gbdraw("render", "--session", str(_SESSIONS / fixture), "-o", "out", "-f", "svg", cwd=tmp_path)
    assert completed.returncode == 0, completed.stderr[-2000:]
    lines = [line.removeprefix("INFO: ") for line in completed.stderr.splitlines() if line.startswith("INFO: Record ")]
    assert _record_names(lines) == _LOADED_RECORD_NAMES[fixture]


# The CLI Sessions of the ``linear_tables`` case written by Sessions 39 (first-parent ``main``; it binds its tables
# only in ``cliInvocation.fileBindings``) to 44, and the file each table option read: the request's table refs, by
# option. The README of tests/fixtures/sessions names the writer of each.
_CLI_TABLE_SESSIONS = [
    f"cli-linear-tables.{version}.gbdraw-session.json.gz" for version in ("v39", "v40-early", "v40", "v41", "v42", "v44")
]
_CLI_TABLE_FILES = {
    ("colors", "defaultColors"): "default_colors.tsv",
    ("colors", "colorTable"): "colors.tsv",
    ("labelWhitelistTable",): "whitelist.tsv",
    ("qualifierPriorityTable",): "priority.tsv",
}


@pytest.mark.parametrize("fixture", _CLI_TABLE_SESSIONS)
def test_an_older_cli_session_names_each_table_by_the_file_the_cli_read(fixture: str) -> None:
    """A CLI Session 31-44 bound the file of each table option (``-d``, ``-t``, ``--label_whitelist``,
    ``--qualifier_priority``) in ``cliInvocation.fileBindings``; Python's move to the current writer names the table
    the request reads by that file, which Web Load, a Save and a Gallery publication show, not by its resource ID."""

    from gbdraw.session import upgrade_session_document

    document = upgrade_session_document(_SESSIONS / fixture).document.to_dict()
    options = document["drawings"][0]["renderRequest"]["diagramOptions"]
    names = document["webFiles"]["resourceOriginalNames"]
    expected: dict[str, str] = {}
    for path, name in _CLI_TABLE_FILES.items():
        ref = options
        for key in path:
            ref = ref[key]
        expected[ref["resourceId"]] = name
    assert {resource_id: names.get(resource_id) for resource_id in expected} == expected


def test_a_cli_session_names_a_table_as_its_file_card_names_the_file_the_command_read(tmp_path: Path) -> None:
    """A table option's file keeps the name it was given ("my priority.tsv"), as its File card shows it, not the
    name its CLI file binding stores sanitized for a file path ("my_priority.tsv"): one file, one name."""

    from tests.utils.session_files import read_session_payload

    (tmp_path / "my priority.tsv").write_text("CDS\tproduct\n", encoding="utf-8")
    run = _gbdraw("circular", "--gbk", str(QUERY), "--qualifier_priority", "my priority.tsv", "-o", "out", "-f", "svg",
                  "--session_output", "s.gbdraw", cwd=tmp_path)
    assert run.returncode == 0, run.stderr[-2000:]
    payload = read_session_payload(tmp_path / "s.gbdraw")
    drawing = payload["drawings"][0]
    table_id = drawing["renderRequest"]["diagramOptions"]["qualifierPriorityTable"]["resourceId"]
    assert [binding["name"] for binding in drawing["cliInvocation"]["fileBindings"][1:]] == ["my_priority.tsv"]
    assert (payload["webFiles"]["resourceOriginalNames"][table_id],
            drawing["webFiles"]["bindings"]["qualifier_priority"]["name"]) == ("my priority.tsv", "my priority.tsv")


@pytest.mark.parametrize(
    ("argument", "binding", "card", "shown"),
    [
        # The File card holds the file the command read, under the name it was given.
        ("my priority.tsv", "my_priority.tsv", {"resourceId": "resource-0004", "name": "my priority.tsv"}, "my priority.tsv"),
        ("C:\\data\\my priority.tsv", "my_priority.tsv", {"resourceId": "resource-0004", "name": "my priority.tsv"},
         "my priority.tsv"),
        # v0.14.5 sanitized "優先.tsv" to "tsv" for the binding; the card still holds the command's file.
        ("in/優先.tsv", "tsv", {"resourceId": "resource-0004", "name": "優先.tsv"}, "優先.tsv"),
        # The File card holds another file (picked after the command): it names the card only, also when its name
        # sanitizes as the command's file does.
        ("my priority.tsv", "my_priority.tsv", {"resourceId": "resource-0005", "name": "B.tsv"}, "my_priority.tsv"),
        ("my priority.tsv", "my_priority.tsv", {"resourceId": "resource-0005", "name": "my?priority.tsv"},
         "my_priority.tsv"),
        # No File card (a CLI Session 39 or older): the CLI file binding is the one name stored.
        ("my priority.tsv", "my_priority.tsv", None, "my_priority.tsv"),
        ("C:my priority.tsv", "my_priority.tsv", {"resourceId": "resource-0004", "name": "my priority.tsv"},
         "my priority.tsv"),
        ("in/a\\b.tsv", "b.tsv", {"resourceId": "resource-0004", "name": "a\\b.tsv"}, "a\\b.tsv"),
    ],
)
def test_a_cli_table_is_named_by_its_file_card_only_when_the_card_holds_the_file_the_command_read(
    argument: str, binding: str, card: dict[str, str] | None, shown: str,
) -> None:
    from gbdraw.session_migration import cli_table_file_names

    session = {
        "cliInvocation": {
            "args": ["--gbk", "q.gb", "--qualifier_priority", argument],
            "fileBindings": [{"argIndex": 3, "slot": "files.qualifier_priority", "name": binding}],
        },
        "renderRequest": {"diagramOptions": {"qualifierPriorityTable": {"resourceId": "qualifier-priority-table"}}},
        "webFiles": {"bindings": {"schema": 2, "qualifier_priority": card}},
    }
    assert cli_table_file_names(session) == {"qualifier-priority-table": shown}


@pytest.mark.parametrize(
    ("card", "shown"),
    [({"resourceId": "resource-0004", "name": "b c.tsv"}, "b c.tsv"), (None, "b_c.tsv")],
)
def test_a_cli_table_given_twice_is_named_by_the_file_the_command_read_last(
    card: dict[str, str] | None, shown: str,
) -> None:
    """argparse keeps the last value of a repeated table option, and the CLI writer binds the File card to that file."""

    from gbdraw.session_migration import cli_table_file_names

    session = {
        "cliInvocation": {
            "args": ["--gbk", "q.gb", "--qualifier_priority", "a.tsv", "--qualifier_priority", "b c.tsv"],
            "fileBindings": [
                {"argIndex": 3, "slot": "files.qualifier_priority", "name": "a.tsv"},
                {"argIndex": 5, "slot": "files.qualifier_priority", "name": "b_c.tsv"},
            ],
        },
        "renderRequest": {"diagramOptions": {"qualifierPriorityTable": {"resourceId": "qualifier-priority-table"}}},
        "webFiles": {"bindings": {"schema": 2, "qualifier_priority": card}},
    }
    assert cli_table_file_names(session) == {"qualifier-priority-table": shown}


_RESOURCE_ID_PREFIX_VECTORS = json.loads(
    (ROOT / "tests" / "fixtures" / "resource-id-prefix-vectors.json").read_text(encoding="utf-8")
)["cases"]


@pytest.mark.parametrize("case", _RESOURCE_ID_PREFIX_VECTORS, ids=lambda case: case["case"])
def test_python_names_a_resource_that_stores_no_name_as_the_shared_vector_says(case: dict[str, str]) -> None:
    """OV-3660: Python's prefix strip gives each case the name the Web's ``withoutResourceIdPrefix`` gives it
    (tests/web/resource-id-prefix.test.mjs reads the same vector; tools/twins.json registers the twin)."""

    from gbdraw.session_migration import _without_resource_id_prefix

    assert _without_resource_id_prefix(case["resourceId"], case["name"]) == case["shown"]


@pytest.mark.parametrize(
    ("binding_name", "stored", "shown"),
    [
        # A binding's name comes first, as in Web Load (``resolveResourceFile``), then the stored name.
        ("a.gb", {"resource-0001": "b.gb"}, "a.gb"),
        (None, {"resource-0001": "b.gb"}, "b.gb"),
        # A schema 1 binding without a name: the file is named as a resource that stores none.
        ("", {}, "x.gb"),
        (None, {}, "x.gb"),
    ],
)
def test_loaded_names_follow_web_loads_order(binding_name: str | None, stored: dict[str, str], shown: str) -> None:
    """OV-3660, review r1 LOW 2: Python names a loaded file in the order Web Load does."""

    from gbdraw.session_migration import loaded_resource_display_names

    binding = {"resourceId": "resource-0001", **({} if binding_name is None else {"name": binding_name})}
    session = {
        "resources": {"resource-0001": {"kind": "web-file", "name": "resource-0001-x.gb"}},
        "webFiles": {"bindings": {"c_gb": binding}, "resourceOriginalNames": stored},
    }
    assert loaded_resource_display_names(session, cli_file_bindings=False) == {"resource-0001": shown}


def test_the_cli_replay_names_two_files_of_one_name_as_its_fresh_render(tmp_path: Path) -> None:
    """OV-3686: a CLI Save renames the second of two files named alike ("record.2.gb") and binds it by the name
    given, which Web Load shows; the replay names it so too, as the render that saved it did."""

    for folder, source in (("a", QUERY), ("b", SUBJECT)):
        (tmp_path / folder).mkdir()
        (tmp_path / folder / "record.gb").write_bytes(source.read_bytes())
    saved = _gbdraw("linear", "--gbk", "a/record.gb", "b/record.gb", "-o", "dup", "-f", "svg", "--save_session",
                    cwd=tmp_path)
    replayed = _gbdraw("render", "--session", "dup.gbdraw", "-o", "replay", "-f", "svg", cwd=tmp_path)
    assert (saved.returncode, replayed.returncode) == (0, 0), saved.stderr[-2000:] + replayed.stderr[-2000:]
    names = [
        _record_names([line.removeprefix("INFO: ") for line in run.stderr.splitlines() if line.startswith("INFO: Record ")])
        for run in (saved, replayed)
    ]
    assert names == [["record.gb", "record.gb"]] * 2


@pytest.mark.parametrize("name", ["hits.tsv", "my hits.tsv"])
def test_a_session_stores_the_name_its_fresh_render_shows(tmp_path: Path, name: str) -> None:
    """The fresh render names a comparison file by its name as given, unsanitized, and the Session stores that name
    on the comparison (review L1)."""

    request = _blast_request(tmp_path, [(name, _ROWS)])
    summary = render_request(request).input_summary
    assert _comparison_names([item.message for item in input_warnings(summary)]) == [name]
    document = _embedded(build_session_document(request))
    (comparison,) = [
        item for item in document["drawings"][0]["renderRequest"]["comparisons"] if item["kind"] == "nucleotideBlast"
    ]
    assert comparison["sourceName"] == name


def test_web_reply_warns_about_a_record_with_no_feature(tmp_path: Path) -> None:
    from gbdraw.api import CircularDiagramRequest

    document = _embedded(build_session_document(CircularDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(ZERO_FEATURES)),),
        output=RenderOutputRequest(output_prefix="empty", formats=("svg",)),
    )))
    reply = render_embedded_canonical_web_request(
        document["drawings"][0]["renderRequest"], resources=document["resources"], workspace=tmp_path / "web",
    )

    assert reply["metadata"]["inputSummaries"][0]["warnings"] == [
        {"code": "no_drawable_features", "message": ZERO_FEATURES_WARNING.removeprefix("WARNING: ")}
    ]



@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_python_api_logs_a_region_set_the_track_stack_leaves_out(
    tmp_path: Path, mode: str, caplog: pytest.LogCaptureFixture
) -> None:
    """``draw_circular`` and ``draw_linear`` log the input summary's warnings, as the CLI does (OV-3007)."""
    from gbdraw import CircularOptions, CircularTrackOptions, LinearOptions, LinearTrackOptions, read_genbank
    from gbdraw.interface import AnnotationOptions

    table = tmp_path / "regions.tsv"
    table.write_text(REGION_SET_TABLE, encoding="utf-8")
    records = read_genbank(str(QUERY))
    annotations = AnnotationOptions(table_file=str(table))
    with caplog.at_level("WARNING", logger="gbdraw.api.input_summary"):
        if mode == "circular":
            gbdraw.draw_circular(records, options=CircularOptions(
                annotations=annotations, tracks=CircularTrackOptions(slots=("features:features",))))
        else:
            gbdraw.draw_linear(records, options=LinearOptions(
                annotations=annotations, tracks=LinearTrackOptions(slots=("features:features",))))

    assert [record.getMessage() for record in caplog.records if record.levelname == "WARNING"] == [
        REGION_SET_LEFT_OUT_WARNING.removeprefix("WARNING: ")
    ]


def test_one_file_given_twice_warns_once_in_the_web_reply(tmp_path: Path) -> None:
    """The Web reply carries one warning of one input, as ``gbdraw linear`` logs it."""
    document = _embedded(build_session_document(LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(ZERO_FEATURES)),) * 2,
        output=RenderOutputRequest(output_prefix="twice", formats=("svg",)),
    )))
    reply = render_embedded_canonical_web_request(
        document["drawings"][0]["renderRequest"], resources=document["resources"], workspace=tmp_path / "web",
    )

    assert reply["metadata"]["inputSummaries"][0]["warnings"] == [
        {"code": "no_drawable_features", "message": ZERO_FEATURES_WARNING.removeprefix("WARNING: ")}
    ]



def test_a_run_log_writes_each_warning_once_per_input_and_text(caplog: pytest.LogCaptureFixture) -> None:
    """A run writes each warning of an input once: a later Result that repeats it (one file every Result reads) writes
    nothing, and one whose warning of that input reads otherwise (its record drawn at another scale) writes its own."""
    import logging

    from gbdraw.api.input_summary import InputWarning, RecordInputSummary, log_input_warnings
    from gbdraw.render.group_content import DrawnScaleMarksThinned, ScaleMarksThinned

    def figure(length: int, drawn: int) -> InputSummary:
        record = RecordInputSummary(
            0, "WIN1.1", "w.gb", ("w.gb",), 0, 1, length, 200_000, (1, length), (), source_subject=("0", "", "w.gb")
        )
        return InputSummary((record,), scale_marks_thinned=(DrawnScaleMarksThinned(0, ScaleMarksThinned(10, drawn)),))

    warned: set[InputWarning] = set()
    with caplog.at_level(logging.WARNING):
        for summary in (figure(150_000, 500), figure(20_000, 50), figure(150_000, 500)):
            log_input_warnings(summary, warned=warned)

    assert [record.getMessage() for record in caplog.records if "the scale" in record.getMessage()] == [
        f"Record WIN1.1 (w.gb): the scale draws its marks every {drawn} bp, not every 10 bp, so that neighbouring "
        "marks keep a gap of one mark width."
        for drawn in (500, 50)
    ]

def test_records_without_a_file_each_warn_in_the_python_api(caplog: pytest.LogCaptureFixture) -> None:
    """A record held in memory has no file to name it: each one drawn is its own input and warns, naming its place in
    the drawing, so the two lines do not read the same."""
    from gbdraw import read_genbank

    records = read_genbank(str(ZERO_FEATURES))
    with caplog.at_level("WARNING", logger="gbdraw.api.input_summary"):
        gbdraw.draw_linear(records + records)

    warning = ZERO_FEATURES_WARNING.removeprefix("WARNING: ").replace("(zero_features_record.gb)", "(in-memory record)")
    assert [record.getMessage() for record in caplog.records if record.levelname == "WARNING"] == [
        warning.replace("Record ", f"Record #{place} ", 1) for place in (1, 2)
    ]


def test_two_comparison_tables_of_one_name_and_record_pair_each_warn() -> None:
    """Two empty tables of one base name (two folders) for one record pair are two inputs: each warns and names its
    place among the comparisons, so the two lines do not read the same. A table alone keeps its line without one."""
    empty = ComparisonTableTally("hits.tsv", 0, 1, ComparisonRowTally(rows_read=0, rows_kept=0, thresholds=()))
    other = ComparisonTableTally("other.tsv", 1, 2, ComparisonRowTally(rows_read=0, rows_kept=0, thresholds=()))

    warnings = input_warnings(InputSummary(records=(), comparisons=(empty, other, empty)))

    assert [item.message for item in warnings] == [
        "Comparison table #1 hits.tsv (record #1 and record #2) has no rows, so no match is drawn.",
        "Comparison table other.tsv (record #2 and record #3) has no rows, so no match is drawn.",
        "Comparison table #3 hits.tsv (record #1 and record #2) has no rows, so no match is drawn.",
    ]


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_web_reply_names_a_region_set_the_track_stack_leaves_out(tmp_path: Path, mode: str) -> None:
    """The Web shows the warning the CLI logs, from the same owner (OV-3007)."""
    from gbdraw.api import (
        AnnotationOptions,
        CircularDiagramOptions,
        CircularDiagramRequest,
        CircularRequestTrackOptions,
        LinearRequestTrackOptions,
    )

    table = tmp_path / "regions.tsv"
    table.write_text(REGION_SET_TABLE, encoding="utf-8")
    annotations = AnnotationOptions(table_file=str(table))
    records = (RecordInput(source=GenBankInputSource(QUERY)),)
    output = RenderOutputRequest(output_prefix="stack", formats=("svg",))
    request = (
        CircularDiagramRequest(
            records=records, output=output,
            options=CircularDiagramOptions(
                annotations=annotations, tracks=CircularRequestTrackOptions(circular_track_slots=("features:features",)),
            ),
        )
        if mode == "circular"
        else LinearDiagramRequest(
            records=records, output=output,
            options=LinearDiagramOptions(
                annotations=annotations, tracks=LinearRequestTrackOptions(linear_track_slots=("features:features",)),
            ),
        )
    )
    document = _embedded(build_session_document(request))
    reply = render_embedded_canonical_web_request(
        document["drawings"][0]["renderRequest"], resources=document["resources"], workspace=tmp_path / "web",
    )

    assert reply["metadata"]["inputSummaries"][0]["warnings"] == [
        {"code": "annotation_set_not_drawn", "message": REGION_SET_LEFT_OUT_WARNING.removeprefix("WARNING: ")}
    ]


# OV-2354: Biopython reads a leading U+FEFF as text before the first record and skips it.
def test_a_byte_order_mark_keeps_the_first_genbank_record(tmp_path: Path) -> None:
    text = (VARIANTS / "cgview7_multi_record.gbff").read_bytes()
    path = tmp_path / "bom.gbff"
    path.write_bytes(BOM + text)

    assert [record.id for record in read_flat_file_records(str(path))] == ["MULTI001.1", "MULTI002.1", "MULTI003.1"]
    assert [record.id for record in gbdraw.read_genbank(str(path))] == ["MULTI001.1", "MULTI002.1", "MULTI003.1"]


def test_a_byte_order_mark_keeps_an_embl_file_embl(tmp_path: Path) -> None:
    path = tmp_path / "bom.embl"
    path.write_bytes(BOM + (VARIANTS / "easyfig72_embl.embl").read_bytes())

    assert [record.id for record in read_flat_file_records(str(path))] == [
        record.id for record in read_flat_file_records(str(VARIANTS / "easyfig72_embl.embl"))
    ]


def test_a_byte_order_mark_keeps_the_first_fasta_entry_and_gff3_line(tmp_path: Path) -> None:
    gff = tmp_path / "bom.gff3"
    fasta = tmp_path / "bom.fasta"
    gff.write_bytes(BOM + (VARIANTS / "ncbi_gene_mrna_cds.gff3").read_bytes())
    fasta.write_bytes(BOM + (VARIANTS / "ncbi_gene_mrna_cds.fasta").read_bytes())

    plain = parse_gff_fasta(str(VARIANTS / "ncbi_gene_mrna_cds.gff3"), str(VARIANTS / "ncbi_gene_mrna_cds.fasta"))
    marked = parse_gff_fasta(str(gff), str(fasta))
    assert [(record.id, len(record), len(record.features)) for record in marked] == [
        (record.id, len(record), len(record.features)) for record in plain
    ]


def test_a_protein_comparison_counts_the_matches_drawn_and_no_threshold(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path,
) -> None:
    """LOSATP hits are filtered before they reach the drawing (OV-2389): the summary says so."""

    from dataclasses import replace

    import gbdraw.analysis.protein_colinearity as protein_colinearity_module
    from tests.test_render_stage_protein_analysis import _fake_losatp, _request

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", _fake_losatp)
    request, _identities = _request("pairwise", tmp_path)
    request = replace(request, options=replace(request.options, identity=99.0), output=RenderOutputRequest(
        output_prefix="protein", formats=("svg",), output_directory=tmp_path / "out",
    ))
    summary = render_request(request).input_summary

    lines = [line for line in input_summary_lines(summary) if line.startswith("Protein comparison")]
    assert lines and all(line.endswith(": drew 0 protein matches.") for line in lines), lines
    assert {item.code for item in input_warnings(summary)} == {"comparison_table_empty"}
    assert all(item.message.endswith("has no protein match to draw.") for item in input_warnings(summary))


@pytest.mark.parametrize("mode", ["pairwise", "similarity_groups"])
def test_web_reply_words_a_stored_protein_pair_without_a_match_as_the_cli(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, mode: str,
) -> None:
    """OV-3512: after a Generate the Web sends each LOSATP pair as a stored
    protein comparison table; a pair without a match is a protein comparison
    with no protein match to draw, as the CLI's fresh render says."""

    from dataclasses import replace

    import gbdraw.analysis.protein_colinearity as protein_colinearity_module
    from gbdraw.api.request_render import stored_protein_result_request
    from tests.test_render_stage_protein_analysis import _no_hit_losatp, _no_search, _request

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", _no_hit_losatp)
    request, _identities = _request(mode, tmp_path)
    request = replace(request, output=RenderOutputRequest(
        output_prefix="protein", formats=("svg",), output_directory=tmp_path / "out",
    ))
    rendered = render_request(request)
    fresh = [item.message for item in input_warnings(rendered.input_summary)]
    assert fresh and all(message.endswith("has no protein match to draw.") for message in fresh), fresh

    stored = stored_protein_result_request(rendered.request, rendered.linear_metadata)
    document = _embedded(build_session_document(stored))
    comparisons = document["drawings"][0]["renderRequest"]["comparisons"]
    assert "precomputedProteinComparison" in {comparison["kind"] for comparison in comparisons}
    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", _no_search)
    reply = render_embedded_canonical_web_request(
        document["drawings"][0]["renderRequest"], resources=document["resources"], workspace=tmp_path / "web",
    )
    (summary,) = reply["metadata"]["inputSummaries"]
    assert [warning["message"] for warning in summary["warnings"]] == fresh
    assert summary["lines"] == list(input_summary_lines(rendered.input_summary))


def test_a_protein_comparison_of_listed_record_pairs_keeps_its_protein_wording(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path,
) -> None:
    """LOSATP Pairwise with listed pairs: the pair comparisons are protein comparisons, one with no match."""

    from dataclasses import replace

    import gbdraw.analysis.protein_colinearity as protein_colinearity_module
    from tests.test_render_stage_protein_analysis import _fake_losatp, _request

    def search(query_fasta: LosatFasta, subject_fasta: LosatFasta, **kwargs) -> object:
        # Record #3 (rec2) shares no protein with record #2: that pair finds nothing.
        if "rec2_" in subject_fasta.text():
            kwargs["raw_output_callback"]("")
            kwargs["runtime_callback"]({"kind": "losat", "version": "test", "program": "blastp"})
            return protein_colinearity_module.parse_losatp_outfmt6("")
        return _fake_losatp(query_fasta, subject_fasta, **kwargs)

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", search)
    request, _identities = _request("pairwise", tmp_path)
    options = replace(
        request.options,
        losat_search=replace(request.options.losat_search, pairs=((0, 1), (1, 2))),
    )
    request = replace(request, options=options, output=RenderOutputRequest(
        output_prefix="pairs", formats=("svg",), output_directory=tmp_path / "out",
    ))
    summary = render_request(request).input_summary

    lines = [line for line in input_summary_lines(summary) if "omparison of" in line]
    assert "Protein comparison of record #1 rec0 and record #2 rec1: drew 3 protein matches." in lines, lines
    assert "Protein comparison of record #2 rec1 and record #3 rec2: drew 0 protein matches." in lines, lines
    warnings = [item.message for item in input_warnings(summary)]
    assert len(warnings) == 1 and warnings[0].endswith("has no protein match to draw."), warnings


def test_a_cropped_record_with_nothing_to_draw_names_its_region() -> None:
    from gbdraw.api.input_summary import FeatureTypeTally, InputSummary, RecordInputSummary

    record = RecordInputSummary(
        record_index=0, record_id="ctg1", source_name="genes.gff3", source_paths=("genes.gff3",), source_record_index=0,
        source_record_count=1, drawn_length=101, source_length=3000, region=(2900, 3000),
        features=(FeatureTypeTally("exon", 0, 0, 0, 3),),
    )
    assert [item.message for item in input_warnings(InputSummary((record,)))] == [
        "Record ctg1 (genes.gff3) has no feature to draw: its region 2,900..3,000 holds no feature of a type drawn."
    ]
    # The GFF3 load counts the whole record, before the crop, so the line says so.
    assert input_summary_lines(InputSummary((record,))) == (
        "Record ctg1 (genes.gff3), record 1 of 1, 2,900..3,000 of 3,000 bp: drew 0 features; "
        "the whole record has 3 exon of type not drawn.",
    )


def test_a_byte_order_mark_on_a_line_of_its_own_is_not_text(tmp_path: Path) -> None:
    from gbdraw.io.genome import genbank_absence_diagnostic

    path = tmp_path / "marked.gb"
    path.write_bytes(BOM + b"\n>s1\nACGT\n")
    assert genbank_absence_diagnostic(str(path)) == {"code": "NO_RECORDS", "reason": "FASTA_IN_GENBANK"}


def test_a_window_across_the_origin_names_its_span_and_its_export_check_reads_it() -> None:
    # A window across the origin of a circular record: the summary names the source span the drawing draws, start
    # after end, and the wrapped export check reads the drawn bases of that span (670 bp), not an ordered pair.
    import json

    from gbdraw.api.input_summary import input_summary_payload, summarize_inputs
    from gbdraw.api.request_render import resolve_request_records
    from gbdraw.io.regions import RecordWindow
    from gbdraw.web_support.export_limit import check_web_export_limit_json

    request = LinearDiagramRequest(records=(
        RecordInput(GenBankInputSource(ROOT / "tests/test_inputs/HmmtDNA.gbk"), windows=(RecordWindow(16000, 100),),
                    record_key="mito"),
    ))
    resolved = resolve_request_records(request)
    summary = summarize_inputs(resolved.records, resolved.provenance, selected_features=["CDS"],
                               feature_visibility_rules=None, specific_color_rules=None)
    assert summary.records[0].region == (16000, 100)
    assert input_summary_lines(summary)[0].startswith(
        "Record NC_012920.1 (HmmtDNA.gbk), record 1 of 1, 16,000..100 across the origin of 16,569 bp:"
    )
    records = input_summary_payload(summary, result_index=0, result_name="x")["records"]
    reply = json.loads(check_web_export_limit_json(json.dumps(
        {"format": "png", "width": 1000.0, "height": 500.0, "dpi": 96, "linearWrap": {"requested": 500, "records": records}}
    )))
    assert reply["ok"] is True


def _genbank_text(name: str, topology: str, locations: Sequence[tuple[str, str]]) -> str:
    """A 100 bp GenBank record whose CDS features have ``locations``, each with a ``locus_tag`` or a ``product``."""

    features = "".join(
        f"     CDS             {location}\n                     /{qualifier}\n" for location, qualifier in locations
    )
    sequence = "acgtgcatgc" * 10
    origin = "".join(
        f"{start + 1:>9} " + " ".join(sequence[at:at + 10] for at in range(start, min(start + 60, 100), 10)) + "\n"
        for start in range(0, 100, 60)
    )
    return (
        f"LOCUS       {name:<16}         100 bp    DNA     {topology} UNK 01-JAN-1980\n"
        f"DEFINITION  .\nACCESSION   {name}\nVERSION     {name}\nKEYWORDS    .\nSOURCE      .\n  ORGANISM  .\n"
        f"            .\nFEATURES             Location/Qualifiers\n     source          1..100\n{features}"
        f"ORIGIN\n{origin}//\n"
    )


# OV-3678: a 100 bp circular record with a CDS that fits and one that starts after the record's end.
OUTSIDE_RECORD = (("21..90", 'product="p"'), ("121..240", 'product="q"'))
OUTSIDE_RECORD_WARNING = (
    "WARNING: Record tiny (tiny.gb): left out 1 feature that does not fit in the record's 100 bp: CDS 121..240 (q)."
)


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_cli_leaves_out_a_feature_outside_its_record_and_names_it(tmp_path: Path, mode: str) -> None:
    """A feature that does not fit in its record is left out with a warning that names it (OV-3678): Circular
    stopped with "A circle arc spans at most 360 degrees", Linear drew it past the end of the record."""
    (tmp_path / "tiny.gb").write_text(_genbank_text("tiny", "circular", OUTSIDE_RECORD), encoding="utf-8")

    run = _gbdraw(mode, "--gbk", "tiny.gb", "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    lines = _lines(run)
    assert OUTSIDE_RECORD_WARNING in lines
    assert "INFO: Record tiny (tiny.gb), record 1 of 1, 100 bp: drew 1 feature (1 CDS); left out 1 source (type not drawn)." in lines


def test_web_reply_names_a_feature_outside_its_record(tmp_path: Path) -> None:
    from gbdraw.api import CircularDiagramRequest

    path = tmp_path / "tiny.gb"
    path.write_text(_genbank_text("tiny", "circular", OUTSIDE_RECORD), encoding="utf-8")
    document = _embedded(build_session_document(CircularDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(path)),),
        output=RenderOutputRequest(output_prefix="tiny", formats=("svg",)),
    )))
    reply = render_embedded_canonical_web_request(
        document["drawings"][0]["renderRequest"], resources=document["resources"], workspace=tmp_path / "web",
    )

    assert reply["metadata"]["inputSummaries"][0]["warnings"] == [
        {"code": "feature_outside_record", "message": OUTSIDE_RECORD_WARNING.removeprefix("WARNING: ")}
    ]


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_python_api_names_a_feature_outside_its_record(
    tmp_path: Path, mode: str, caplog: pytest.LogCaptureFixture
) -> None:
    from gbdraw import read_genbank

    path = tmp_path / "tiny.gb"
    path.write_text(_genbank_text("tiny", "circular", OUTSIDE_RECORD), encoding="utf-8")
    records = read_genbank(str(path))
    with caplog.at_level("WARNING", logger="gbdraw.api.input_summary"):
        diagram = (gbdraw.draw_circular if mode == "circular" else gbdraw.draw_linear)(records)

    assert [record.getMessage() for record in caplog.records if record.levelname == "WARNING"] == [
        OUTSIDE_RECORD_WARNING.removeprefix("WARNING: ").replace("(tiny.gb)", "(in-memory record)")
    ]
    assert diagram is not None


def test_the_warning_names_each_feature_by_its_type_name_and_location(tmp_path: Path) -> None:
    """Up to three features are named, by locus_tag (else gene, label, product), the rest counted."""
    path = tmp_path / "many.gb"
    path.write_text(_genbank_text("many", "linear", (
        ("1..10", 'locus_tag="in1"'),
        ("complement(101..110)", 'locus_tag="out1"'),
        ("join(1..10,150..160)", 'gene="out2"'),
        ("1..150", 'label="out3"'),
        ("200..210", 'note="no name"'),
    )), encoding="utf-8")

    run = _gbdraw("linear", "--gbk", "many.gb", "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    assert (
        "WARNING: Record many (many.gb): left out 4 features that do not fit in the record's 100 bp: "
        "CDS complement(101..110) (out1), CDS join(1..10,150..160) (out2), CDS 1..150 (out3), and 1 more."
    ) in _lines(run)


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_features_that_fit_their_record_are_drawn_and_none_warns(tmp_path: Path, mode: str) -> None:
    """Joins over the origin, partial ends, and a span over a circular record's origin written past its end (the
    GFF3 way) all fit: each is drawn and nothing warns."""
    path = tmp_path / "fit.gb"
    path.write_text(_genbank_text("fit", "circular", (
        ("join(91..100,1..10)", 'locus_tag="join"'),
        ("<1..30", 'locus_tag="partial5"'),
        ("70..>100", 'locus_tag="partial3"'),
        ("81..110", 'locus_tag="past_end"'),
        ("1..100", 'locus_tag="whole"'),
    )), encoding="utf-8")

    run = _gbdraw(mode, "--gbk", "fit.gb", "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    lines = _lines(run)
    assert not [line for line in lines if line.startswith("WARNING")]
    assert "INFO: Record fit (fit.gb), record 1 of 1, 100 bp: drew 5 features (5 CDS); left out 1 source (type not drawn)." in lines


def test_features_after_one_left_out_keep_their_source_identity(tmp_path: Path) -> None:
    """Leaving out a feature that does not fit moves no other feature's source index or hash: edits and colors that
    name a later feature still find it."""
    from gbdraw.api.request_render import resolve_request_records
    from gbdraw.core.record_metadata import _feature_source_index_map
    from gbdraw.features.ids import compute_source_feature_hash

    path = tmp_path / "tiny.gb"
    path.write_text(_genbank_text("tiny", "circular", (("121..240", 'locus_tag="out"'), ("21..90", 'locus_tag="in"'))),
                    encoding="utf-8")
    (source,) = read_flat_file_records(str(path))
    resolved = resolve_request_records(LinearDiagramRequest(records=(RecordInput(GenBankInputSource(path)),)))

    (record,) = resolved.records
    indexes = _feature_source_index_map(record.features)
    assert [(feature.qualifiers.get("locus_tag"), indexes[id(feature)]) for feature in record.features] == [
        (None, 0), (["in"], 2),
    ]
    assert compute_source_feature_hash(record.features[1], record) == compute_source_feature_hash(
        source.features[2], source
    )
    assert [item.location for item in resolved.provenance[0].features_outside_record] == ["121..240"]


def _path_data(svg: Path) -> list[str]:
    """Every path's ``d`` attribute in drawing order (not the IDs, which carry a feature's hash)."""
    import re

    return re.findall(r' d="([^"]*)"', svg.read_text(encoding="utf-8"))


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("strand", ["", "complement"])
def test_a_part_past_the_end_of_a_circular_record_draws_as_the_join_over_its_origin(
    tmp_path: Path, mode: str, strand: str
) -> None:
    """``81..110`` on a 100 bp circular record is the GFF3 way to write ``join(81..100,1..10)``: both modes draw it
    with exactly the join's paths, and nothing warns (OV-3724: Linear drew it past the axis end)."""
    def location(text: str) -> str:
        return f"complement({text})" if strand else text

    (tmp_path / "past.gb").write_text(
        _genbank_text("rec", "circular", (("21..40", 'locus_tag="in"'), (location("81..110"), 'locus_tag="x"'))),
        encoding="utf-8")
    (tmp_path / "join.gb").write_text(
        _genbank_text("rec", "circular", (("21..40", 'locus_tag="in"'), (location("join(81..100,1..10)"), 'locus_tag="x"'))),
        encoding="utf-8")

    runs = [_gbdraw(mode, "--gbk", f"{name}.gb", "-o", name, "-f", "svg", cwd=tmp_path) for name in ("past", "join")]

    for run in runs:
        assert run.returncode == 0, run.stderr
        assert not [line for line in _lines(run) if line.startswith("WARNING")]
    assert _path_data(tmp_path / "past.svg") == _path_data(tmp_path / "join.svg")


@pytest.mark.parametrize("source", ["genbank", "gff3"])
def test_a_part_past_the_end_of_a_record_not_drawn_circular_is_left_out_in_linear(tmp_path: Path, source: str) -> None:
    """A linear record, or a GFF3 record whose landmark does not say ``Is_circular=true`` (so it is not drawn
    circular), has no origin to cross: Linear leaves the feature out with the warning (OV-3724). Circular draws every
    record as a circle and keeps it over the origin, as before."""
    if source == "genbank":
        (tmp_path / "rec.gb").write_text(
            _genbank_text("rec", "linear", (("21..40", 'locus_tag="in"'), ("81..110", 'locus_tag="past"'))),
            encoding="utf-8")
        inputs, name = ("--gbk", "rec.gb"), "rec.gb"
    else:
        (tmp_path / "rec.gff").write_text(
            "##gff-version 3\nrec\t.\tCDS\t21\t40\t.\t+\t0\tID=in;locus_tag=in\n"
            "rec\t.\tCDS\t81\t110\t.\t+\t0\tID=past;locus_tag=past\n", encoding="utf-8")
        (tmp_path / "rec.fa").write_text(">rec\n" + "acgtgcatgc" * 10 + "\n", encoding="utf-8")
        inputs, name = ("--gff", "rec.gff", "--fasta", "rec.fa"), "rec.gff"

    linear = _gbdraw("linear", *inputs, "-o", "linear", "-f", "svg", cwd=tmp_path)
    circular = _gbdraw("circular", *inputs, "-o", "circular", "-f", "svg", cwd=tmp_path)

    assert linear.returncode == 0, linear.stderr
    assert (
        f"WARNING: Record rec ({name}): left out 1 feature that does not fit in the record's 100 bp: CDS 81..110 (past)."
    ) in _lines(linear)
    assert circular.returncode == 0, circular.stderr
    assert not [line for line in _lines(circular) if line.startswith("WARNING: Record rec")]
    assert any("drew 2 features (2 CDS)" in line for line in _lines(circular))


@pytest.mark.parametrize("source", ["genbank", "gff3"])
def test_a_part_past_the_end_on_one_circle_reads_as_its_record_is_drawn(tmp_path: Path, source: str) -> None:
    """On one circle (``--one_circle``) each record is an arc of the circle, not a circle of its own: a part past the
    end of a record not drawn circular (a linear LOCUS, or a GFF3 landmark without ``Is_circular=true``) is left out
    with the warning that names it, as in Linear, and the figure draws; a record drawn circular keeps the part as a
    span over its own origin. The command stopped with "Source interval end must be an integer" (OV-4930)."""
    if source == "genbank":
        (tmp_path / "recs.gb").write_text(
            _genbank_text("rec", "linear", (("21..40", 'locus_tag="in"'), ("81..110", 'locus_tag="past"')))
            + _genbank_text("circ", "circular", (("21..40", 'locus_tag="c_in"'), ("complement(71..120)", 'locus_tag="over"'))),
            encoding="utf-8")
        inputs, name = ("--gbk", "recs.gb"), "recs.gb"
    else:
        (tmp_path / "recs.gff").write_text(
            "##gff-version 3\n##sequence-region rec 1 100\n##sequence-region circ 1 100\n"
            "rec\t.\tCDS\t21\t40\t.\t+\t0\tID=in;locus_tag=in\n"
            "rec\t.\tCDS\t81\t110\t.\t+\t0\tID=past;locus_tag=past\n"
            "circ\t.\tregion\t1\t100\t.\t+\t.\tID=circ;Is_circular=true\n"
            "circ\t.\tCDS\t21\t40\t.\t+\t0\tID=c_in;locus_tag=c_in\n"
            "circ\t.\tCDS\t71\t120\t.\t-\t0\tID=over;locus_tag=over\n", encoding="utf-8")
        (tmp_path / "recs.fa").write_text(
            ">rec\n" + "acgtgcatgc" * 10 + "\n>circ\n" + "acgtgcatgc" * 10 + "\n", encoding="utf-8")
        inputs, name = ("--gff", "recs.gff", "--fasta", "recs.fa"), "recs.gff"

    run = _gbdraw(
        "circular", *inputs, "--one_circle", "--one_circle_min_length", "0", "-o", "one", "-f", "svg", cwd=tmp_path,
    )

    assert run.returncode == 0, run.stderr
    lines = _lines(run)
    assert (
        f"WARNING: Record rec ({name}): left out 1 feature that does not fit in the record's 100 bp: CDS 81..110 (past)."
    ) in lines
    assert not [line for line in lines if line.startswith("WARNING: Record circ")]
    assert any(line.startswith("INFO: Record circ") and "drew 2 features (2 CDS)" in line for line in lines)
    assert (tmp_path / "one.svg").is_file()


def _gff3_one_turn_on(topology: str, past: tuple[int, int], strand: str = "+") -> str:
    """A 100 bp GFF3 record with a CDS that fits and a two-part CDS ``x`` whose second part is ``past``, as NCBI
    writes a part of a feature over the origin of a circular sequence one turn on (OV-4798)."""
    circular = ";Is_circular=true" if topology == "circular" else ""
    return (
        f"##gff-version 3\n##sequence-region rec 1 100\nrec\t.\tregion\t1\t100\t.\t+\t.\tID=rec{circular}\n"
        "rec\t.\tCDS\t41\t50\t.\t+\t0\tID=in;locus_tag=in\n"
        f"rec\t.\tCDS\t61\t80\t.\t{strand}\t0\tID=x;locus_tag=x\n"
        f"rec\t.\tCDS\t{past[0]}\t{past[1]}\t.\t{strand}\t0\tID=x;locus_tag=x\n"
    )


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("strand", ["+", "-"])
def test_a_gff3_part_one_turn_past_a_circular_record_draws_as_the_genbank_join(
    tmp_path: Path, mode: str, strand: str
) -> None:
    """NCBI writes a part of a feature over the origin of a circular sequence one turn on, so the location stays in
    increasing order (``121..130`` for ``21..30`` on 100 bp). On a circular record that part is the same bases one
    turn back: the fit keeps the feature as written (the record itself, so its identity and selectors read the
    location as written), it reads as the GenBank file's join, and nothing warns (OV-4798: it was left out as not
    fitting the record). The rule follows the record, not the file kind: a circular GenBank record written the same
    way draws the same paths, and both modes draw the GenBank join's paths (its blocks and connector lines, which
    read the parts' positions, ``connector_gaps``, not the order the location writes them in)."""
    from gbdraw.core.record_metadata import location_over_origin
    from gbdraw.layout.record_transform import fit_as_drawn

    (tmp_path / "rec.gff").write_text(_gff3_one_turn_on("circular", (121, 130), strand), encoding="utf-8")
    (tmp_path / "rec.fa").write_text(">rec\n" + "acgtgcatgc" * 10 + "\n", encoding="utf-8")
    join = "join(61..80,21..30)" if strand == "+" else "complement(join(61..80,21..30))"
    turn = join.replace("21..30", "121..130")
    for name, location in (("join", join), ("turn", turn)):
        (tmp_path / f"{name}.gb").write_text(
            _genbank_text("rec", "circular", (("41..50", 'locus_tag="in"'), (location, 'locus_tag="x"'))),
            encoding="utf-8")
    (record,) = parse_gff_fasta(str(tmp_path / "rec.gff"), str(tmp_path / "rec.fa"))
    (genbank,) = read_flat_file_records(str(tmp_path / "join.gb"))

    fitted = fit_as_drawn(record, circle_diagram=True, is_circular=None, source_kind="gff_fasta")

    assert fitted.outside == ()
    assert fitted.record is record
    assert fit_as_drawn(fitted.record, circle_diagram=True, is_circular=None, source_kind="gff_fasta").record is record
    (kept,) = [feature for feature in record.features if feature.qualifiers.get("locus_tag") == ["x"]]
    (expected,) = [feature for feature in genbank.features if feature.qualifiers.get("locus_tag") == ["x"]]
    assert str(location_over_origin(kept.location, 100)) == str(expected.location)

    gff = _gbdraw(mode, "--gff", "rec.gff", "--fasta", "rec.fa", "-o", "gff", "-f", "svg", cwd=tmp_path)
    gb = _gbdraw(mode, "--gbk", "join.gb", "-o", "genbank", "-f", "svg", cwd=tmp_path)
    gb_turn = _gbdraw(mode, "--gbk", "turn.gb", "-o", "turn", "-f", "svg", cwd=tmp_path)

    for run in (gff, gb, gb_turn):
        assert run.returncode == 0, run.stderr
        assert not [line for line in _lines(run) if line.startswith("WARNING")]
        assert any("drew 2 features (2 CDS)" in line for line in _lines(run))
    drawn = _path_data(tmp_path / "gff.svg")
    assert drawn == _path_data(tmp_path / "genbank.svg")
    assert drawn == _path_data(tmp_path / "turn.svg")


@pytest.mark.parametrize(("topology", "past", "mode", "written"), [
    ("circular", (221, 230), "circular", "join(61..80,221..230)"),
    ("circular", (221, 230), "linear", "join(61..80,221..230)"),
    ("linear", (121, 130), "linear", "join(61..80,121..130)"),
    ("linear", (121, 130), "circular", "join(61..80,121..130)"),
], ids=["two-turns-circular", "two-turns-linear", "not-drawn-circular", "not-circular-in-a-circular-diagram"])
def test_a_gff3_part_further_out_or_past_a_record_not_drawn_circular_is_left_out(
    tmp_path: Path, topology: str, past: tuple[int, int], mode: str, written: str
) -> None:
    """Only a part one turn on reads one turn back, and only where the record itself is circular, not where the
    diagram draws it as a circle: a part two turns on, or past the end of a record not stated circular, also in a
    Circular diagram, is still left out with the warning (OV-4798, D-199's rejected option C)."""
    (tmp_path / "rec.gff").write_text(_gff3_one_turn_on(topology, past), encoding="utf-8")
    (tmp_path / "rec.fa").write_text(">rec\n" + "acgtgcatgc" * 10 + "\n", encoding="utf-8")

    run = _gbdraw(mode, "--gff", "rec.gff", "--fasta", "rec.fa", "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    assert (
        f"WARNING: Record rec (rec.gff): left out 1 feature that does not fit in the record's 100 bp: CDS {written} (x)."
    ) in _lines(run)


@pytest.mark.parametrize("form", [
    "gff3-longer-landmark-circular", "gff3-longer-landmark", "gff3-no-landmark", "genbank-linear", "longer-than-a-turn",
])
def test_a_part_past_the_end_is_left_out_in_a_circular_diagram_unless_the_record_is_circular(
    tmp_path: Path, form: str
) -> None:
    """A Circular diagram draws every record as a circle, but only a record that is itself circular reads a part one
    turn on as the same bases one turn back: a GFF3 whose landmark is longer than its FASTA (with or without
    ``Is_circular=true``, which then states nothing), a GFF3 without a landmark, a GenBank record whose LOCUS says
    linear, and on a circular record a location that covers more than one turn from its first base to its last all
    keep dev's warning, never a feature drawn over other genes at a place modulo the length (OV-4798 review H1,
    D-199's rejected option C)."""
    (tmp_path / "rec.fa").write_text(">rec\n" + "acgtgcatgc" * 10 + "\n", encoding="utf-8")
    rows = (
        "rec\t.\tCDS\t41\t50\t.\t+\t0\tID=in;locus_tag=in\n"
        "rec\t.\tCDS\t61\t80\t.\t+\t0\tID=x;locus_tag=x\nrec\t.\tCDS\t121\t130\t.\t+\t0\tID=x;locus_tag=x\n"
    )
    landmark = {
        "gff3-longer-landmark-circular": "##sequence-region rec 1 150\nrec\t.\tregion\t1\t150\t.\t+\t.\tID=rec;Is_circular=true\n",
        "gff3-longer-landmark": "##sequence-region rec 1 150\nrec\t.\tregion\t1\t150\t.\t+\t.\tID=rec\n",
        "gff3-no-landmark": "",
    }
    written = "join(61..80,121..130)"
    if form in landmark:
        (tmp_path / "rec.gff").write_text("##gff-version 3\n" + landmark[form] + rows, encoding="utf-8")
        inputs: tuple[str, ...] = ("--gff", "rec.gff", "--fasta", "rec.fa")
    else:
        topology, written = ("linear", written) if form == "genbank-linear" else ("circular", "join(1..80,101..160)")
        (tmp_path / "rec.gb").write_text(
            _genbank_text("rec", topology, (("41..50", 'locus_tag="in"'), (written, 'locus_tag="x"'))),
            encoding="utf-8")
        inputs = ("--gbk", "rec.gb")

    run = _gbdraw("circular", *inputs, "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    assert [
        line for line in _lines(run)
        if line.startswith("WARNING: Record rec") and line.endswith(f"CDS {written} (x).")
    ], _lines(run)
    assert any("drew 1 feature (1 CDS)" in line for line in _lines(run)), _lines(run)


def test_a_site_at_the_end_of_a_circular_record_stays_where_it_is_written(tmp_path: Path) -> None:
    """GenBank's ``100^1`` on a 100 bp circular record is a site between the last base and the first (Biopython reads
    ``[100:100]``): it holds no base past the end, so it fits as written, nothing moves it to the start, and a second
    fit returns the record itself (OV-4798 review M1: each fit flipped it between ``[100:100]`` and ``[0:0]``)."""
    from gbdraw.core.record_metadata import location_over_origin
    from gbdraw.layout.record_transform import fit_as_drawn

    (tmp_path / "rec.gb").write_text(
        _genbank_text("rec", "circular", (("41..50", 'locus_tag="in"'), ("100^1", 'locus_tag="site"'))),
        encoding="utf-8")
    (record,) = read_flat_file_records(str(tmp_path / "rec.gb"))
    (site,) = [feature for feature in record.features if feature.qualifiers.get("locus_tag") == ["site"]]

    for circle_diagram in (False, True):
        fitted = fit_as_drawn(record, circle_diagram=circle_diagram, is_circular=None, source_kind="genbank")
        assert fitted.record is record
        assert fitted.outside == ()
        assert fit_as_drawn(fitted.record, circle_diagram=circle_diagram, is_circular=None, source_kind="genbank").record is record
    assert (int(site.location.start), int(site.location.end)) == (100, 100)
    assert location_over_origin(site.location, 100) is site.location


@pytest.mark.parametrize("regions", [("1-30",), ("1-100",), ("1-30", "41-70"), ("1-30", "71-100")])
def test_a_linear_crop_leaves_out_a_part_past_the_end_of_a_linear_record_with_the_warning(
    tmp_path: Path, regions: tuple[str, ...]
) -> None:
    """Linear leaves the part past the end of a linear record out of a crop with the warning, as out of the whole
    record (OV-3724), never cut at the end (OV-3867). Two crops of the record warn once. A crop that holds no
    feature and no part of the left-out one gives the reason a crop of the record without that feature gives (review
    r2 of OV-3867); one that holds part of it says that its feature does not fit (review r3)."""
    features = (("21..40", 'locus_tag="in"'), ("81..110", 'locus_tag="past"'))
    (tmp_path / "rec.gb").write_text(_genbank_text("rec", "linear", features), encoding="utf-8")
    (tmp_path / "fits.gb").write_text(_genbank_text("rec", "linear", features[:1]), encoding="utf-8")

    def warnings(name: str) -> list[str]:
        (tmp_path / f"{name}.tsv").write_text(
            "gbk\tregion\n" + "".join(f"{name}.gb\t{region}\n" for region in regions), encoding="utf-8")
        run = _gbdraw("linear", "--records_table", f"{name}.tsv", "-o", name, "-f", "svg", cwd=tmp_path)
        assert run.returncode == 0, run.stderr
        assert any("drew 1 feature (1 CDS)" in line for line in _lines(run))
        return [line.replace(f"({name}.gb)", "(FILE)") for line in _lines(run) if line.startswith("WARNING: Record rec")]

    empty = warnings("fits")
    if "71-100" in regions:
        assert len(empty) == 1
        empty = ["WARNING: Record rec (FILE) has no feature to draw: its 1 feature does not fit in the record."]
    assert warnings("rec") == [
        *empty,
        "WARNING: Record rec (FILE): left out 1 feature that does not fit in the record's 100 bp: CDS 81..110 (past).",
    ]


def _api_record(topology: str, location: str | None) -> SeqRecord:
    """A 100 bp record with ``CDS 21..40`` and, unless ``location`` is ``None``, a CDS ``x`` at ``location``."""
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature

    record = SeqRecord(Seq("acgtgcatgc" * 10), id="rec", name="rec",
                       annotations={"topology": topology, "molecule_type": "DNA"})
    record.features = [SeqFeature(FeatureLocation(20, 40, 1), type="CDS", qualifiers={"locus_tag": ["in"]})]
    if location == "past":
        record.features.append(SeqFeature(FeatureLocation(80, 110, 1), type="CDS", qualifiers={"locus_tag": ["x"]}))
    elif location == "join":
        record.features.append(SeqFeature(
            CompoundLocation([FeatureLocation(80, 100, 1), FeatureLocation(0, 10, 1)]), type="CDS",
            qualifiers={"locus_tag": ["x"]}))
    return record


@pytest.mark.parametrize("draw", ["draw_linear", "draw_circular"])
@pytest.mark.parametrize("topology", ["linear", "circular"])
@pytest.mark.parametrize("regions", [("1-30",), ("1-100",), ("rec:1-30", "rec:41-70"), ("rec:1-30", "rec:71-100")])
def test_a_crop_by_apply_region_specs_reads_a_part_past_the_end_as_its_record_is_drawn(
    caplog: pytest.LogCaptureFixture, draw: str, topology: str, regions: tuple[str, ...]
) -> None:
    """A crop by ``apply_region_specs`` is fitted by the drawing as the record it was cut from: where the record is
    drawn as a circle (a Circular diagram, or a circular record) the crop draws its share of the span over the origin,
    as of ``join(81..100,1..10)``; a linear record drawn by Linear leaves the part past its end out with the warning,
    as of the whole record (OV-3867: the crop cut the part at the end with no warning; OV-4051: Circular left the share
    of a linear record out, unlike a window of it). Two windows of one record warn once about it. The
    window that holds no feature and no part of the left-out one says so, not that its feature does not fit (review
    r2 of OV-3867); the window that holds part of it says that it does not fit (review r3)."""
    import logging
    import re

    from gbdraw.api import apply_region_specs, parse_region_specs

    def drawn(location: str | None) -> list[str]:
        crop = apply_region_specs([_api_record(topology, location)], parse_region_specs(list(regions)))
        svg = getattr(gbdraw, draw)(crop).to_svg()
        return re.findall(r' d="([^"]*)"', svg)

    def empty_windows() -> list[str]:
        messages = [record.getMessage() for record in caplog.records if "has no feature to draw" in record.getMessage()]
        caplog.clear()
        return messages

    with caplog.at_level(logging.WARNING):
        past = drawn("past")
        warned = [record.getMessage() for record in caplog.records
                  if "left out 1 feature that does not fit in the record's 100 bp: CDS 81..110 (x)" in record.getMessage()]
        past_empty = empty_windows()
        wraps = topology == "circular" or draw == "draw_circular"
        expected = drawn("join" if wraps else None)
        expected_empty = empty_windows()

    assert past == expected
    assert len(warned) == (0 if wraps else 1)
    if not wraps and "rec:71-100" in regions:
        assert len(expected_empty) == 1
        assert past_empty == [
            "Record rec (in-memory record) has no feature to draw: its 1 feature does not fit in the record."
        ]
    else:
        assert past_empty == expected_empty
        assert len(past_empty) == (1 if "rec:41-70" in regions else 0)


@pytest.mark.parametrize("draw", ["draw_linear", "draw_circular"])
def test_a_feature_added_to_a_crop_after_its_share_of_a_left_out_feature_is_removed_is_drawn(
    caplog: pytest.LogCaptureFixture, draw: str
) -> None:
    """A feature added to a crop is drawn, even when the caller first removed the crop's share of a feature that the
    fit of its record leaves out (CDS ``81..110`` of a 100 bp linear record): it carries no source feature index, so
    the fit does not read it as that feature's share (OV-4051 review r1: it took the removed feature's index and
    Linear dropped it without a warning). The only left-out warning names that feature, in Linear."""
    import logging
    import re

    from Bio.SeqFeature import FeatureLocation, SeqFeature

    from gbdraw.api import apply_region_specs, parse_region_specs

    def drawn(location: str | None) -> list[str]:
        [crop] = apply_region_specs([_api_record("linear", location)], parse_region_specs(["rec:1-30"]))
        crop.features = [feature for feature in crop.features if feature.qualifiers.get("locus_tag") != ["x"]]
        crop.features.append(SeqFeature(FeatureLocation(12, 18, 1), type="CDS", qualifiers={"locus_tag": ["added"]}))
        return re.findall(r' d="([^"]*)"', getattr(gbdraw, draw)([crop]).to_svg())

    with caplog.at_level(logging.WARNING):
        past = drawn("past")
        warned = [record.getMessage() for record in caplog.records if "left out" in record.getMessage()]
        caplog.clear()
        expected = drawn(None)

    assert past == expected
    assert warned == (
        ["Record rec (in-memory record): left out 1 feature that does not fit in the record's 100 bp: CDS 81..110 (x)."]
        if draw == "draw_linear" else []
    )


@pytest.mark.parametrize("draw", ["draw_linear", "draw_circular"])
@pytest.mark.parametrize(("region", "start"), [("rec:1-30", 2), ("rec:71-100", 82)])
def test_a_crop_s_share_of_a_left_out_feature_moved_since_the_cut_is_drawn_at_its_place(
    caplog: pytest.LogCaptureFixture, draw: str, region: str, start: int
) -> None:
    """A crop's share of a feature that the fit of its record leaves out (CDS ``81..110`` of a 100 bp linear record),
    moved by the caller since the cut, is a feature of the crop at its new place: it is drawn there, as the record
    with the feature moved draws it (the Session of the edited crop writes it so, D-84), and no warning names the
    feature (OV-4051 review r1 L3: Linear left it out and named ``81..110``, a place the crop no longer has). A crop
    that does not start at base 1 reads the moved share's source facts from its new place before the fit
    (``_settle_source_location``)."""
    import logging
    import re

    from Bio.SeqFeature import FeatureLocation, SeqFeature

    from gbdraw.api import apply_region_specs, parse_region_specs

    def drawn(record: SeqRecord, move: bool) -> list[str]:
        [crop] = apply_region_specs([record], parse_region_specs([region]))
        offset = int(region.split(":")[1].split("-")[0]) - 1
        for feature in crop.features:
            if move and feature.qualifiers.get("locus_tag") == ["x"]:
                feature.location = FeatureLocation(start - offset, start - offset + 6, 1)
        return re.findall(r' d="([^"]*)"', getattr(gbdraw, draw)([crop]).to_svg())

    moved = _api_record("linear", None)
    moved.features.append(SeqFeature(FeatureLocation(start, start + 6, 1), type="CDS", qualifiers={"locus_tag": ["x"]}))
    with caplog.at_level(logging.WARNING):
        past = drawn(_api_record("linear", "past"), move=True)
        warned = [record.getMessage() for record in caplog.records if "left out" in record.getMessage()]
        expected = drawn(moved, move=False)

    assert past == expected
    assert expected != drawn(_api_record("linear", None), move=False)
    assert warned == []


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_crop_in_memory_draws_what_a_window_of_its_record_draws_on_every_surface(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, mode: str
) -> None:
    """One request draws one figure on every surface (OV-4051): window 1..30 of a 100 bp linear record with a CDS at
    ``81..110`` cut by ``apply_region_specs`` draws, in Circular, its share ``1..10`` of the span over the origin, as
    the CLI records table and a typed ``RecordInput`` window draw it; in Linear the feature is left out with the
    warning, as before. Before, the in-memory crop was fitted by the record's topology before any drawing, so Circular
    left the share out."""
    import logging

    from gbdraw.api import (
        CircularDiagramOptions, CircularDiagramRequest, InMemoryRecordSource, apply_region_specs, parse_region_specs,
    )
    from gbdraw.io.regions import RecordWindow

    (tmp_path / "rec.gb").write_text(
        _genbank_text("rec", "linear", (("21..40", 'locus_tag="in"'), ("81..110", 'locus_tag="x"'))), encoding="utf-8")
    (tmp_path / "rec.tsv").write_text("gbk\tregion\nrec.gb\t1-30\n", encoding="utf-8")
    left_out = "Record rec ({}): left out 1 feature that does not fit in the record's 100 bp: CDS 81..110 (x)."

    run = _gbdraw(mode, "--records_table", "rec.tsv", "-o", "cli", "-f", "svg", cwd=tmp_path)
    request, options = (
        (CircularDiagramRequest, CircularDiagramOptions()) if mode == "circular" else (LinearDiagramRequest, LinearDiagramOptions())
    )
    render_request(request(
        records=(RecordInput(InMemoryRecordSource(gbdraw.read_genbank(tmp_path / "rec.gb")[0]),
                             windows=(RecordWindow(1, 30),)),),
        options=options,  # type: ignore[arg-type]
        output=RenderOutputRequest(output_prefix="typed", output_directory=tmp_path),
    ))
    with caplog.at_level(logging.WARNING):
        crop = apply_region_specs(gbdraw.read_genbank(tmp_path / "rec.gb"), parse_region_specs(["rec:1-30"]))
        api = getattr(gbdraw, f"draw_{mode}")(crop).to_svg()

    assert run.returncode == 0, run.stderr
    (tmp_path / "api.svg").write_text(api, encoding="utf-8")
    assert _path_data(tmp_path / "api.svg") == _path_data(tmp_path / "typed.svg") == _path_data(tmp_path / "cli.svg")
    warned = [record.getMessage() for record in caplog.records if "left out" in record.getMessage()]
    cli_warned = [line for line in _lines(run) if line.startswith("WARNING") and "left out" in line]
    if mode == "circular":
        assert warned == cli_warned == []
    else:
        assert warned == [left_out.format("in-memory record")]
        assert cli_warned == ["WARNING: " + left_out.format("rec.gb")]


@pytest.mark.parametrize("surface", ["api", "cli"])
def test_two_windows_of_one_linear_record_warn_once_that_it_is_linear(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, surface: str
) -> None:
    """The Circular warning that a record's annotation says it is linear is written once per source record, keyed as
    the left-out warning is, not once per window (OV-4052). Two records read from two files are two."""
    import logging

    from gbdraw.api import apply_region_specs, parse_region_specs

    text = _genbank_text("rec", "linear", (("21..40", 'locus_tag="in"'), ("81..110", 'locus_tag="x"')))
    (tmp_path / "a.gb").write_text(text, encoding="utf-8")
    (tmp_path / "b.gb").write_text(text.replace("acgtgcatgc", "ttgtgcatgc", 1), encoding="utf-8")
    message = "The annotation indicates that record rec is linear. Are you sure you want to visualize it as circular?"
    windows = (("a.gb", "1-30"), ("a.gb", "41-70"), ("b.gb", "1-30"), ("a.gb", "51-60"))

    if surface == "cli":
        (tmp_path / "rec.tsv").write_text(
            "gbk\tregion\n" + "".join(f"{name}\t{region}\n" for name, region in windows), encoding="utf-8")
        run = _gbdraw("circular", "--records_table", "rec.tsv", "-o", "cli", "-f", "svg", cwd=tmp_path)
        assert run.returncode == 0, run.stderr
        warned = [line.removeprefix("WARNING: ") for line in _lines(run) if message in line]
    else:
        records = [*gbdraw.read_genbank(tmp_path / "a.gb"), *gbdraw.read_genbank(tmp_path / "b.gb")]
        specs = [f"#{1 if name == 'a.gb' else 2}:{region}" for name, region in windows]
        with caplog.at_level(logging.WARNING):
            gbdraw.draw_circular(apply_region_specs(records, parse_region_specs(specs)))
        warned = [record.getMessage() for record in caplog.records if message in record.getMessage()]

    assert warned == [message] * 2


@pytest.mark.parametrize("regions", [(), ("#1:1-30", "#2:1-30")])
def test_two_records_in_memory_alike_but_for_their_bases_each_warn_about_their_left_out_feature(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, regions: tuple[str, ...]
) -> None:
    """Two records read into memory from two files, with one ID, length and left-out feature but other bases, are
    two inputs: each warns (review r3 of OV-3867: they shared one warning). A record in memory is known by the
    content of its source record (a crop's is the record it was cut from), so two crops of one record still warn once
    (above)."""
    import logging

    from gbdraw.api import apply_region_specs, parse_region_specs

    features = (("21..40", 'locus_tag="in"'), ("81..110", 'locus_tag="past"'))
    text = _genbank_text("rec", "linear", features)
    (tmp_path / "a.gb").write_text(text, encoding="utf-8")
    (tmp_path / "b.gb").write_text(text.replace("acgtgcatgc", "ttgtgcatgc", 1), encoding="utf-8")
    records = [*gbdraw.read_genbank(tmp_path / "a.gb"), *gbdraw.read_genbank(tmp_path / "b.gb")]
    if regions:
        records = apply_region_specs(records, parse_region_specs(list(regions)))

    with caplog.at_level(logging.WARNING):
        gbdraw.draw_linear(records)

    assert [record.getMessage() for record in caplog.records if "left out 1 feature" in record.getMessage()] == [
        f"Record #{place} rec (in-memory record): left out 1 feature that does not fit in the record's 100 bp: "
        "CDS 81..110 (past)."
        for place in (1, 2)
    ]


@pytest.mark.parametrize("copies", [1, 2])
def test_a_record_in_memory_drawn_whole_and_cropped_warns_once_about_its_left_out_feature(
    caplog: pytest.LogCaptureFixture, copies: int
) -> None:
    """A whole record in memory and its crops are one source record: its left-out feature warns once, as a file's
    whole row and window rows do in the CLI records table (review r4 of OV-3867: the API warned twice). Two
    identical copies of one record are one source record too; their warnings would read the same."""
    import logging

    from gbdraw.api import apply_region_specs, parse_region_specs

    record = _api_record("linear", "past")
    records = [record] * copies + apply_region_specs([record], parse_region_specs(["rec:1-30", "rec:51-100"]))

    with caplog.at_level(logging.WARNING):
        gbdraw.draw_linear(records)

    assert [record.getMessage() for record in caplog.records if "left out" in record.getMessage()] == [
        "Record rec (in-memory record): left out 1 feature that does not fit in the record's 100 bp: CDS 81..110 (x)."
    ]


@pytest.mark.parametrize("cut", [(None, None), ("rec:1-30", "rec:1-30"), (None, "rec:51-100")])
def test_records_in_memory_that_leave_out_other_features_each_warn(
    caplog: pytest.LogCaptureFixture, cut: tuple[str | None, str | None]
) -> None:
    """Two records in memory with one ID, the same bases and the same kept feature, but other features left out,
    are two source records: each names its own left-out feature, whole or cropped (review r5 of OV-3867: the second
    warning was lost; dev wrote both for whole records), and its place, as the two lines share a label."""
    import logging

    from Bio.SeqFeature import FeatureLocation, SeqFeature

    from gbdraw.api import apply_region_specs, parse_region_specs

    first = _api_record("linear", "past")
    second = _api_record("linear", None)
    second.features.append(SeqFeature(FeatureLocation(80, 120, 1), type="CDS", qualifiers={"locus_tag": ["y"]}))
    records = [
        part
        for record, region in zip((first, second), cut, strict=True)
        for part in ([record] if region is None else apply_region_specs([record], parse_region_specs([region])))
    ]

    with caplog.at_level(logging.WARNING):
        gbdraw.draw_linear(records)

    assert [record.getMessage() for record in caplog.records if "left out" in record.getMessage()] == [
        "Record #1 rec (in-memory record): left out 1 feature that does not fit in the record's 100 bp: CDS 81..110 (x).",
        "Record #2 rec (in-memory record): left out 1 feature that does not fit in the record's 100 bp: CDS 81..120 (y).",
    ]


def test_one_record_in_memory_drawn_circular_and_linear_names_each_place(tmp_path: Path) -> None:
    """One record in memory drawn on two rows of a typed request, circular and then linear, leaves out other features
    on each. The two warnings share a label, so each names its record's place, as a file's records do: the place is
    decided by the label the reader sees, not by the input's identity (which for a record in memory reads the
    left-out features, so it differs whenever the texts do)."""
    from Bio.SeqFeature import FeatureLocation, SeqFeature

    from gbdraw.api.requests import InMemoryRecordSource, RecordDisplayOptions

    record = _api_record("linear", None)
    record.features.extend(
        SeqFeature(FeatureLocation(start, end, 1), type="CDS", qualifiers={"locus_tag": [tag]})
        for start, end, tag in ((90, 110, "wrap"), (120, 240, "past"))
    )
    request = LinearDiagramRequest(
        records=tuple(
            RecordInput(source=InMemoryRecordSource(record), display=RecordDisplayOptions(is_circular=circular))
            for circular in (True, False)
        ),
        output=RenderOutputRequest(output_prefix="rec", formats=("svg",), output_directory=tmp_path),
    )

    assert [warning.message for warning in input_warnings(render_request(request).input_summary)] == [
        f"Record #{place} rec (in-memory record): {LEFT_OUT_BY_TOPOLOGY[topology]}"
        for place, topology in ((1, "circular"), (2, "linear"))
    ]


# One 100 bp linear record with a CDS that fits, one past its end that a record drawn circular reads over its origin,
# and one that starts after its end (OV-4321).
TOPOLOGY_DECIDES_FIT = (("21..40", 'locus_tag="in"'), ("91..110", 'locus_tag="wrap"'), ("121..240", 'locus_tag="past"'))
LEFT_OUT_BY_TOPOLOGY = {
    "circular": "left out 1 feature that does not fit in the record's 100 bp: CDS 121..240 (past).",
    "linear": "left out 2 features that do not fit in the record's 100 bp: CDS 91..110 (wrap), CDS 121..240 (past).",
}


@pytest.mark.parametrize("topologies", [("circular", "linear"), ("linear", "circular"), ("linear", "linear")])
def test_cli_names_each_drawn_record_of_one_file_that_leaves_out_other_features(
    tmp_path: Path, topologies: tuple[str, str]
) -> None:
    """One file on two rows of a Linear records table, drawn circular on one and linear on the other, leaves out
    other features on each: each row's warning is written and names its record by its place in the drawing, as a
    comparison names its records (OV-4321: the second row's warning was dropped). Two rows that leave out the same
    features warn once, without a place."""
    (tmp_path / "rec.gb").write_text(_genbank_text("rec", "linear", TOPOLOGY_DECIDES_FIT), encoding="utf-8")
    (tmp_path / "rec.tsv").write_text(
        "gbk\ttopology\n" + "".join(f"rec.gb\t{topology}\n" for topology in topologies), encoding="utf-8")

    run = _gbdraw("linear", "--records_table", "rec.tsv", "-o", "rec", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    warned = [line for line in _lines(run) if line.startswith("WARNING:")]
    if topologies[0] == topologies[1]:
        assert warned == [f"WARNING: Record rec (rec.gb): {LEFT_OUT_BY_TOPOLOGY['linear']}"]
    else:
        assert warned == [
            f"WARNING: Record #{place} rec (rec.gb): {LEFT_OUT_BY_TOPOLOGY[topology]}"
            for place, topology in enumerate(topologies, start=1)
        ]


def test_web_reply_names_each_drawn_record_of_one_file_that_leaves_out_other_features(tmp_path: Path) -> None:
    """The Web reply's ``input_warnings`` carry the warning of each drawn record of one file that leaves out other
    features, each naming its record's place (OV-4321), from the owner the CLI log reads."""
    from gbdraw.api.requests import RecordDisplayOptions

    path = tmp_path / "rec.gb"
    path.write_text(_genbank_text("rec", "linear", TOPOLOGY_DECIDES_FIT), encoding="utf-8")
    document = _embedded(build_session_document(LinearDiagramRequest(
        records=tuple(
            RecordInput(source=GenBankInputSource(path), display=RecordDisplayOptions(is_circular=circular))
            for circular in (True, False)
        ),
        output=RenderOutputRequest(output_prefix="rec", formats=("svg",)),
    )))
    reply = render_embedded_canonical_web_request(
        document["drawings"][0]["renderRequest"], resources=document["resources"], workspace=tmp_path / "web",
    )

    assert reply["metadata"]["inputSummaries"][0]["warnings"] == [
        {"code": "feature_outside_record", "message": f"Record #{place} rec (rec.gb): {LEFT_OUT_BY_TOPOLOGY[topology]}"}
        for place, topology in ((1, "circular"), (2, "linear"))
    ]


# A 100 bp record with a CDS that fits and one that starts in the record and is longer than it: read over the
# origin (a circular record, or any record in Circular), it covers 61..100 and 1..70, so it does not fit.
LONGER_THAN_RECORD = (("41..50", 'locus_tag="in"'), ("61..170", 'locus_tag="longer"'))


@pytest.mark.parametrize(("mode", "topology"), [
    ("linear", "circular"), ("circular", "circular"), ("circular", "linear"), ("linear", "linear"),
])
def test_a_window_over_the_wrapped_part_of_a_left_out_feature_says_it_does_not_fit(
    tmp_path: Path, mode: str, topology: str
) -> None:
    """Where the record is read over the origin, a left-out part past its end runs on through the record's start:
    a window there holds part of it and says that its feature does not fit (review r4 of OV-3867: the window
    1..30 said that its region holds no feature of a type drawn). A linear record in Linear has no origin to cross:
    1..30 holds none of the feature, and the reason of the record without it is true. In Linear the two windows are
    two drawn records under one label, so each line names its window's place, also where the lines read the same
    (review r3 of OV-4320: they were two identical lines)."""
    (tmp_path / "rec.gb").write_text(_genbank_text("rec", topology, LONGER_THAN_RECORD), encoding="utf-8")
    (tmp_path / "rec.tsv").write_text("gbk\tregion\nrec.gb\t1-30\nrec.gb\t71-90\n", encoding="utf-8")

    run = _gbdraw(mode, "--records_table", "rec.tsv", "-o", "rec", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    wraps = mode == "circular" or topology == "circular"
    # Circular draws each window as its own figure, with one record each, so its lines come in another order.
    place = ("", "") if mode == "circular" else ("#1 ", "#2 ")
    assert sorted(line for line in _lines(run) if line.startswith("WARNING: Record ")) == sorted([
        f"WARNING: Record {place[0]}rec (rec.gb) has no feature to draw: "
        + ("its 1 feature does not fit in the record." if wraps else "its 1 source feature is of a type not drawn; "
           "add a type to the feature types to draw (-k/--features) to draw it."),
        f"WARNING: Record {place[1]}rec (rec.gb) has no feature to draw: its 1 feature does not fit in the record.",
        "WARNING: Record rec (rec.gb): left out 1 feature that does not fit in the record's 100 bp: "
        "CDS 61..170 (longer).",
    ])


@pytest.mark.parametrize("draw", ["draw_linear", "draw_circular"])
def test_a_crop_over_the_wrapped_part_of_a_left_out_feature_says_it_does_not_fit(
    caplog: pytest.LogCaptureFixture, draw: str
) -> None:
    """The same in the Python API: a crop by ``apply_region_specs`` of a circular record, at 1..30, holds the part
    of the left-out feature that runs over the origin."""
    import logging

    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature

    from gbdraw.api import apply_region_specs, parse_region_specs

    record = SeqRecord(Seq("acgtgcatgc" * 10), id="rec", name="rec",
                       annotations={"topology": "circular", "molecule_type": "DNA"})
    record.features = [
        SeqFeature(FeatureLocation(40, 50, 1), type="CDS", qualifiers={"locus_tag": ["in"]}),
        SeqFeature(FeatureLocation(60, 170, 1), type="CDS", qualifiers={"locus_tag": ["longer"]}),
    ]
    with caplog.at_level(logging.WARNING):
        getattr(gbdraw, draw)(apply_region_specs([record], parse_region_specs(["rec:1-30", "rec:71-90"])))

    assert [record.getMessage() for record in caplog.records if "has no feature to draw" in record.getMessage()] == [
        f"Record #{place} rec (in-memory record) has no feature to draw: its 1 feature does not fit in the record."
        for place in (1, 2)
    ]


def test_the_reason_for_one_feature_of_a_type_not_drawn_is_in_the_singular(tmp_path: Path) -> None:
    """OV-4057: the reason read "its 1 source features are of types not drawn" (and "its 1 CDS features are
    hidden")."""
    from gbdraw.api.input_summary import FeatureTypeTally, RecordInputSummary

    def reason(tally: FeatureTypeTally) -> str:
        record = RecordInputSummary(0, "rec", "a.gb", ("a.gb",), 0, 1, 100, 100, None, (tally,))
        return input_warnings(InputSummary((record,)))[0].message

    assert reason(FeatureTypeTally("CDS", 0, 0, 1, 0)) == (
        "Record rec (a.gb) has no feature to draw: its 1 CDS feature is hidden by a visibility rule or a feature edit."
    )
    assert reason(FeatureTypeTally("CDS", 0, 2, 0, 0)) == (
        "Record rec (a.gb) has no feature to draw: its 2 CDS features are of a type not drawn; add a type to the "
        "feature types to draw (-k/--features) to draw it."
    )
    (tmp_path / "rec.gb").write_text(_genbank_text("rec", "linear", ()), encoding="utf-8")

    run = _gbdraw("linear", "--gbk", "rec.gb", "-o", "rec", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    assert [line for line in _lines(run) if line.startswith("WARNING")] == [
        "WARNING: Record rec (rec.gb) has no feature to draw: its 1 source feature is of a type not drawn; add a type "
        "to the feature types to draw (-k/--features) to draw it."
    ]


def test_setting_a_gff3_record_circular_draws_a_part_past_its_end_over_the_origin(tmp_path: Path) -> None:
    (tmp_path / "rec.gff").write_text(
        "##gff-version 3\nrec\t.\tCDS\t81\t110\t.\t+\t0\tID=past;locus_tag=past\n", encoding="utf-8")
    (tmp_path / "rec.fa").write_text(">rec\n" + "acgtgcatgc" * 10 + "\n", encoding="utf-8")

    run = _gbdraw("linear", "--gff", "rec.gff", "--fasta", "rec.fa", "--record_topology", "circular",
                  "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    assert not [line for line in _lines(run) if line.startswith("WARNING: Record rec")]
    assert any("drew 1 feature (1 CDS)" in line for line in _lines(run))


@pytest.mark.parametrize(("past", "join"), [
    ("81..(105.110)", "join(81..100,1..(5.10))"),
    ("81..one-of(105,110)", "join(81..100,1..one-of(5,10))"),
    ("81..>110", "join(81..100,1..>10)"),
    ("<81..110", "join(<81..100,1..10)"),
    ("81..<110", "join(81..100,1..<10)"),
])
def test_a_fuzzy_end_past_a_circular_record_draws_as_its_join_in_linear(tmp_path: Path, past: str, join: str) -> None:
    """Writing the part over the origin keeps each end's kind and fuzz: Linear draws the join's paths, and neither mode
    stops on the position (a WithinPosition or OneOfPosition end raised TypeError, review r1 HIGH-1)."""
    for name, location in (("past", past), ("join", join)):
        (tmp_path / f"{name}.gb").write_text(
            _genbank_text("rec", "circular", ((location, 'locus_tag="x"'),)), encoding="utf-8")
    for mode in ("linear", "circular"):
        runs = [_gbdraw(mode, "--gbk", f"{name}.gb", "-o", f"{mode}-{name}", "-f", "svg", cwd=tmp_path)
                for name in ("past", "join")]
        for run in runs:
            assert run.returncode == 0, run.stderr
    assert _path_data(tmp_path / "linear-past.svg") == _path_data(tmp_path / "linear-join.svg")


_REVERSED = (("reverse_complement",), ("1",))
# Circular figures of features with a part past the record's end, as dev 1daeb52db drew them (one arc each; a
# reversal keeps the span as written). tests/fixtures/circular_past_end_dev_paths.json holds dev's feature paths,
# written by the step's make_dev_fixture.py from this table, for the cases not in _JOINS_OVER_ORIGIN.
CIRCULAR_PAST_END_CASES: dict[str, tuple[str, tuple[tuple[str, ...], tuple[str, ...]] | None]] = {
    "past-end": ("51..150", None),
    "join": ("join(81..110,20..30)", None),
    "complement-join": ("complement(join(81..110,20..30))", None),
    "short": ("81..110", None),
    "past-end-reversed": ("51..150", _REVERSED),
    "join-reversed": ("join(81..110,20..30)", _REVERSED),
    "complement-join-reversed": ("complement(join(81..110,20..30))", _REVERSED),
    "short-reversed": ("81..110", _REVERSED),
}
# A join with a part past the end draws as the same join written over the origin in a GenBank file. Dev drew its
# connector line from the origin, under the block ``1..10``, which no pixel shows (OV-4798).
_JOINS_OVER_ORIGIN = {
    "join(81..110,20..30)": "join(81..100,1..10,20..30)",
    "complement(join(81..110,20..30))": "complement(join(81..100,1..10,20..30))",
}


def _feature_paths(svg: Path) -> list[list[str]]:
    """The ``id`` and ``d`` of every feature path (ids ``f<hash>``, with ``__part``/``__line`` suffixes), sorted."""
    import re
    import xml.etree.ElementTree as ET

    pattern = re.compile(r"f[0-9a-f]{6,}(__\w+)?")
    return sorted(
        [element.get("id", ""), element.get("d", "")]
        for element in ET.parse(svg).iter()
        if element.get("d") is not None and pattern.fullmatch(element.get("id", ""))
    )


@pytest.mark.parametrize("case", sorted(CIRCULAR_PAST_END_CASES))
def test_circular_draws_a_part_past_the_end_as_dev_did(tmp_path: Path, case: str) -> None:
    """Circular draws a part past the end as dev does, also on a reversed record: ``51..150`` on 100 bp stays one
    block over the whole circle with no seam at the origin, and the joins keep their blocks (review r1 MEDIUM-1, r2
    HIGH-1). The feature paths equal dev's; a join draws the paths of the same join written over the origin."""
    import json

    location, rows = CIRCULAR_PAST_END_CASES[case]
    names = ("rec", "over") if location in _JOINS_OVER_ORIGIN else ("rec",)
    for name, written in zip(names, (location, _JOINS_OVER_ORIGIN.get(location))):
        (tmp_path / f"{name}.gb").write_text(
            _genbank_text("rec", "circular", ((written, 'locus_tag="x"'),)), encoding="utf-8")
    runs = []
    for name in names:
        args: tuple[str, ...] = ("--gbk", f"{name}.gb")
        if rows:
            (tmp_path / f"{name}.tsv").write_text(
                "gbk\t" + "\t".join(rows[0]) + f"\n{name}.gb\t" + "\t".join(rows[1]) + "\n", encoding="utf-8")
            args = ("--records_table", f"{name}.tsv")
        runs.append(_gbdraw("circular", *args, "-o", name, "-f", "svg", cwd=tmp_path))

    for run in runs:
        assert run.returncode == 0, run.stderr
    if location in _JOINS_OVER_ORIGIN:
        assert [d for _, d in _feature_paths(tmp_path / "rec.svg")] == [d for _, d in _feature_paths(tmp_path / "over.svg")]
        return
    expected = json.loads((ROOT / "tests" / "fixtures" / "circular_past_end_dev_paths.json").read_text(encoding="utf-8"))
    assert _feature_paths(tmp_path / "rec.svg") == expected["cases"][case]


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_location_color_rule_matches_a_part_past_the_end_as_written(tmp_path: Path, mode: str) -> None:
    """Selectors read the location as written (``80..110``), in both modes: drawing the part over the origin changes
    no rule match (review r1 MEDIUM-2)."""
    (tmp_path / "rec.gb").write_text(_genbank_text("rec", "circular", (("81..110", 'locus_tag="x"'),)), encoding="utf-8")
    (tmp_path / "colors.tsv").write_text("CDS\tlocation\t80..110\t#ff0000\tmine\n", encoding="utf-8")

    run = _gbdraw(mode, "--gbk", "rec.gb", "-t", "colors.tsv", "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    svg = (tmp_path / "out.svg").read_text(encoding="utf-8")
    assert "#ff0000" in svg and ">mine<" in svg


def test_web_selector_values_keep_a_part_past_the_end_as_written(tmp_path: Path) -> None:
    from gbdraw.api import CircularDiagramRequest

    path = tmp_path / "rec.gb"
    path.write_text(_genbank_text("rec", "circular", (("81..110", 'locus_tag="x"'),)), encoding="utf-8")
    for request_type in (CircularDiagramRequest, LinearDiagramRequest):
        document = _embedded(build_session_document(request_type(
            records=(RecordInput(source=GenBankInputSource(path)),),
            output=RenderOutputRequest(output_prefix="rec", formats=("svg",)),
        )))
        reply = render_embedded_canonical_web_request(
            document["drawings"][0]["renderRequest"], resources=document["resources"], workspace=tmp_path / "web",
        )
        (item,) = reply["featureCatalog"]["items"]
        (feature,) = item["features"]
        assert feature["drawnSelector"]["location"] == "80..110"
        assert feature["drawnSelector"]["recordLocation"] == "rec:80..110:+"
        (biological,) = item["biologicalFeatures"]
        assert (biological["start"], biological["end"]) == (80, 110)


GFF3_CIRCULAR = (
    "##gff-version 3\n##sequence-region rec 1 100\nrec\t.\tregion\t1\t100\t.\t+\t.\tID=rec;Is_circular=true\n"
    "rec\t.\tCDS\t81\t110\t.\t+\t0\tID=over;locus_tag=over\n"
)


def test_a_gff3_record_stated_circular_draws_a_gene_over_its_origin_in_linear(tmp_path: Path) -> None:
    """``Is_circular=true`` on a GFF3 landmark states a circular record, as a GenBank LOCUS line does, so Linear draws
    its gene written past the end as the join over the origin (review r1 MEDIUM-3)."""
    from gbdraw.io.genome import parse_gff_fasta
    from gbdraw.layout.record_transform import detected_topology

    (tmp_path / "rec.gff").write_text(GFF3_CIRCULAR, encoding="utf-8")
    (tmp_path / "rec.fa").write_text(">rec\n" + "acgtgcatgc" * 10 + "\n", encoding="utf-8")
    (tmp_path / "join.gb").write_text(
        _genbank_text("rec", "circular", (("join(81..100,1..10)", 'locus_tag="over"'),)), encoding="utf-8")
    (record,) = parse_gff_fasta(str(tmp_path / "rec.gff"), str(tmp_path / "rec.fa"))
    assert detected_topology(record, "gff_fasta") == "circular"

    gff = _gbdraw("linear", "--gff", "rec.gff", "--fasta", "rec.fa", "-k", "CDS", "-o", "gff", "-f", "svg", cwd=tmp_path)
    genbank = _gbdraw("linear", "--gbk", "join.gb", "-k", "CDS", "-o", "genbank", "-f", "svg", cwd=tmp_path)

    assert gff.returncode == 0, gff.stderr
    assert genbank.returncode == 0, genbank.stderr
    assert not [line for line in _lines(gff) if line.startswith("WARNING")]
    assert _path_data(tmp_path / "gff.svg") == _path_data(tmp_path / "genbank.svg")


def test_a_record_whose_features_all_do_not_fit_says_so(tmp_path: Path) -> None:
    """The no-feature reason names the features that did not fit, not a feature type to add (review r1 LOW-1)."""
    (tmp_path / "rec.gb").write_text(_genbank_text("rec", "linear", (("121..240", 'locus_tag="out"'),)), encoding="utf-8")

    run = _gbdraw("linear", "--gbk", "rec.gb", "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    assert "WARNING: Record rec (rec.gb) has no feature to draw: its 1 feature does not fit in the record." in _lines(run)


def test_the_warning_writes_each_location_as_the_file_does(tmp_path: Path) -> None:
    """Strands of each part, partial ends and fuzzy positions as a GenBank file writes them (review r1 LOW-2)."""
    (tmp_path / "rec.gb").write_text(_genbank_text("rec", "linear", (
        ("complement(join(20..30,150..160))", 'locus_tag="a"'),
        ("join(20..30,complement(150..160))", 'locus_tag="b"'),
        ("<95..>120", 'locus_tag="c"'),
    )), encoding="utf-8")

    run = _gbdraw("linear", "--gbk", "rec.gb", "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    assert (
        "WARNING: Record rec (rec.gb): left out 3 features that do not fit in the record's 100 bp: "
        "CDS complement(join(20..30,150..160)) (a), CDS join(20..30,complement(150..160)) (b), CDS <95..>120 (c)."
    ) in _lines(run)


@pytest.mark.parametrize(("mode", "options"), [
    ("linear", ("--region", "1-100:rc")),
    ("linear", ("--display_start_coordinate", "50")),
    ("circular", ("--display_start_coordinate", "50")),
])
def test_a_part_past_the_end_reads_as_its_join_in_a_crop_a_reversal_and_a_new_start(
    tmp_path: Path, mode: str, options: tuple[str, ...]
) -> None:
    """A crop, a reversal and a moved display start read a part past the end of a circular record through the same
    owner as the Linear axis (``location_over_origin``): the figure equals the join's. Before, a reversal drew only the
    part up to the end and a moved start stopped the run."""
    for name, location in (("past", "81..110"), ("join", "join(81..100,1..10)")):
        (tmp_path / f"{name}.gb").write_text(
            _genbank_text("rec", "circular", ((location, 'locus_tag="x"'),)), encoding="utf-8")
    runs = [_gbdraw(mode, "--gbk", f"{name}.gb", *options, "-o", name, "-f", "svg", cwd=tmp_path)
            for name in ("past", "join")]

    for run in runs:
        assert run.returncode == 0, run.stderr
    assert _path_data(tmp_path / "past.svg") == _path_data(tmp_path / "join.svg")


@pytest.mark.parametrize(("region", "reverse"), [(None, None), ("rec:1-50", None), (None, "1"), ("rec:1-50", "1")])
def test_the_web_feature_listing_leaves_out_what_does_not_fit_as_the_drawing_does(
    tmp_path: Path, region: str | None, reverse: str | None
) -> None:
    """The Worker's feature listing (feature table, Session recovery) reads records through the same fit owner as the
    planner: a feature outside its record is not listed, and a crop or a reversal no longer stops on it."""
    from gbdraw.web_support.feature_metadata import extract_features_from_genbank_payload

    path = tmp_path / "rec.gb"
    path.write_text(_genbank_text("rec", "linear", (
        ("121..240", 'locus_tag="out"'), ("1..250", 'locus_tag="long"'), ("10..20", 'locus_tag="ok"'),
    )), encoding="utf-8")

    payload = extract_features_from_genbank_payload(path, region, None, reverse, include_biological_features=True)

    tags = [tag for feature in payload["features"] for tag in feature.get("qualifiers", {}).get("locus_tag", ())]
    assert tags == ["ok"]


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_the_web_feature_listing_holds_a_part_one_turn_on_that_a_record_drawn_circular_draws(
    tmp_path: Path, mode: str
) -> None:
    """The listing knows neither the mode nor the record card's topology, and a record card can draw any record
    circular (its topology option, ``--record_topology`` here): a part one turn past the end of a record whose file
    says linear is drawn there, so the listing holds that feature, as it holds every feature a drawing of the record
    may draw (OV-4798). Without the option the drawing leaves it out with the warning (the ``genbank-linear`` case)."""
    from gbdraw.web_support.feature_metadata import extract_features_from_genbank_payload

    path = tmp_path / "rec.gb"
    path.write_text(_genbank_text("rec", "linear", (
        ("41..50", 'locus_tag="in"'), ("join(61..80,121..130)", 'locus_tag="x"'),
    )), encoding="utf-8")

    payload = extract_features_from_genbank_payload(path, None, None, None, include_biological_features=True)
    run = _gbdraw(mode, "--gbk", "rec.gb", "--record_topology", "circular", "-o", "out", "-f", "svg", cwd=tmp_path)

    tags = [tag for feature in payload["features"] for tag in feature.get("qualifiers", {}).get("locus_tag", ())]
    assert tags == ["in", "x"]
    assert run.returncode == 0, run.stderr
    assert not [line for line in _lines(run) if line.startswith("WARNING: Record rec")]
    assert any("drew 2 features (2 CDS)" in line for line in _lines(run))


def _group_paths(svg: Path, suffix: str) -> list[str]:
    """The ``d`` of every path inside the groups whose id ends with ``suffix``, in drawing order."""
    import xml.etree.ElementTree as ET

    return [
        element.get("d", "")
        for group in ET.parse(svg).iter()
        if group.get("id", "").endswith(suffix)
        for element in group.iter()
        if element.get("d") is not None
    ]


def test_circular_density_counts_a_part_past_the_end_as_its_join(tmp_path: Path) -> None:
    """Feature density reads a part past the end of a circular record as the join it is: ``81..110`` covers windows
    1..10 as ``join(81..100,1..10)`` does (dev clipped it at the end, so those windows counted nothing; r2 MEDIUM-1 a,
    an intended correction)."""
    for name, location in (("past", "81..110"), ("join", "join(81..100,1..10)")):
        (tmp_path / f"{name}.gb").write_text(
            _genbank_text("rec", "circular", ((location, 'locus_tag="x"'),)), encoding="utf-8")
        run = _gbdraw("circular", "--gbk", f"{name}.gb", "--feature_density_track", "id=d", "type=CDS",
                      "metric=coverage", "window=10", "step=5", "-o", name, "-f", "svg", cwd=tmp_path)
        assert run.returncode == 0, run.stderr

    past = _group_paths(tmp_path / "past.svg", "_density_d")
    assert past and past == _group_paths(tmp_path / "join.svg", "_density_d")


@pytest.mark.parametrize("topology", ["circular", "linear"])
@pytest.mark.parametrize("region", ["1-100", "1-30"])
def test_a_circular_crop_keeps_both_blocks_of_a_part_past_the_end(tmp_path: Path, topology: str, region: str) -> None:
    """A records-table region keeps the share of the span over the origin that the whole record draws: ``81..110``
    draws as ``join(81..100,1..10)`` does, over the whole record one block from 81 round to 10, and in ``1-30`` the
    block ``1..10`` (dev drew only 81..100 with a cut end; r2 MEDIUM-1 b, an intended correction). Circular draws every
    record as a circle, so a linear record's crop draws the same and nothing warns (OV-3867: it cut the part at the end
    and left ``1..10`` out)."""
    for name, location in (("past", "81..110"), ("join", "join(81..100,1..10)")):
        (tmp_path / f"{name}.gb").write_text(
            _genbank_text("rec", topology, ((location, 'locus_tag="x"'),)), encoding="utf-8")
        (tmp_path / f"{name}.tsv").write_text(f"gbk\tregion\n{name}.gb\t{region}\n", encoding="utf-8")
        run = _gbdraw("circular", "--records_table", f"{name}.tsv", "-o", name, "-f", "svg", cwd=tmp_path)
        assert run.returncode == 0, run.stderr
        assert not [line for line in _lines(run) if line.startswith("WARNING: Record rec")]

    paths = [[d for _id, d in _feature_paths(tmp_path / f"{name}.svg")] for name in ("past", "join")]
    assert paths[0] and paths[0] == paths[1]


def _gff3_text(*landmarks: tuple[str, str, int, int, str], cds: tuple[str, int, int] | None = ("rec", 81, 110)) -> str:
    lines = ["##gff-version 3"]
    for seqid, feature_type, start, end, attributes in landmarks:
        lines.append(f"{seqid}\t.\t{feature_type}\t{start}\t{end}\t.\t+\t.\t{attributes}")
    if cds is not None:
        lines.append(f"{cds[0]}\t.\tCDS\t{cds[1]}\t{cds[2]}\t.\t+\t0\tID=over;locus_tag=over")
    return "\n".join(lines) + "\n"


@pytest.mark.parametrize(("landmarks", "expected"), [
    ((("rec", "region", 1, 100, "ID=rec;Is_circular=true"),), "circular"),
    ((("rec", "chromosome", 1, 100, "ID=rec;Is_circular=TRUE"),), "circular"),
    ((("rec", "region", 1, 100, "ID=rec;Is_circular=false"),), "unknown"),
    ((("rec", "region", 1, 100, "ID=rec"),), "unknown"),
    ((("rec", "gene", 1, 50, "ID=g;Is_circular=true"),), "unknown"),
    ((("rec", "region", 2, 100, "ID=rec;Is_circular=true"),), "unknown"),
], ids=["region", "other-type-any-case", "false", "absent", "not-the-landmark", "not-whole"])
def test_gff3_states_a_circular_sequence_only_on_its_landmark(
    tmp_path: Path, landmarks: tuple[tuple[str, str, int, int, str], ...], expected: str
) -> None:
    """``Is_circular=true`` counts only on the feature that covers the whole sequence (r2 MEDIUM-2)."""
    from gbdraw.layout.record_transform import detected_topology

    (tmp_path / "rec.gff").write_text(_gff3_text(*landmarks, cds=None), encoding="utf-8")
    (tmp_path / "rec.fa").write_text(">rec\n" + "acgtgcatgc" * 10 + "\n", encoding="utf-8")

    (record,) = parse_gff_fasta(str(tmp_path / "rec.gff"), str(tmp_path / "rec.fa"))

    assert detected_topology(record, "gff_fasta") == expected


def test_gff3_reads_each_sequence_by_its_own_landmark(tmp_path: Path) -> None:
    from gbdraw.layout.record_transform import detected_topology

    (tmp_path / "two.gff").write_text(_gff3_text(
        ("a", "region", 1, 100, "ID=a;Is_circular=true"), ("b", "region", 1, 100, "ID=b"), cds=None,
    ), encoding="utf-8")
    (tmp_path / "two.fa").write_text(">a\n" + "acgtgcatgc" * 10 + "\n>b\n" + "acgtgcatgc" * 10 + "\n", encoding="utf-8")

    records = parse_gff_fasta(str(tmp_path / "two.gff"), str(tmp_path / "two.fa"))

    assert [detected_topology(record, "gff_fasta") for record in records] == ["circular", "unknown"]


def test_a_set_linear_topology_wins_over_gff3_is_circular(tmp_path: Path) -> None:
    """``--record_topology linear`` still wins: the past-end CDS of an ``Is_circular=true`` record is left out."""
    (tmp_path / "rec.gff").write_text(
        _gff3_text(("rec", "region", 1, 100, "ID=rec;Is_circular=true")), encoding="utf-8")
    (tmp_path / "rec.fa").write_text(">rec\n" + "acgtgcatgc" * 10 + "\n", encoding="utf-8")

    run = _gbdraw("linear", "--gff", "rec.gff", "--fasta", "rec.fa", "-k", "CDS", "--record_topology", "linear",
                  "-o", "out", "-f", "svg", cwd=tmp_path)

    assert run.returncode == 0, run.stderr
    assert any("CDS 81..110 (over)" in line for line in _lines(run) if line.startswith("WARNING"))


@pytest.mark.parametrize(("mode", "tracks"), [("circular", ()), ("linear", ("--gc", "--skew"))])
def test_gc_of_a_gff3_record_stated_circular_wraps_as_genbank_circular(
    tmp_path: Path, mode: str, tracks: tuple[str, ...]
) -> None:
    """GC content and skew windows of a GFF3 record whose landmark says ``Is_circular=true`` wrap over the origin as
    those of the same sequence in a circular GenBank record, in both modes (r2 MEDIUM-1 c and r3 MEDIUM-2, an
    intended correction: dev read the record as not circular)."""
    sequence = ("gggggcccccaaaaattttt" * 3) + ("atatatatgc" * 4)
    (tmp_path / "rec.gff").write_text(
        _gff3_text(("rec", "region", 1, 100, "ID=rec;Is_circular=true"), cds=("rec", 10, 30)), encoding="utf-8")
    (tmp_path / "rec.fa").write_text(f">rec\n{sequence}\n", encoding="utf-8")
    origin = "".join(
        f"{start + 1:>9} " + " ".join(sequence[i:i + 10] for i in range(start, min(start + 60, 100), 10)) + "\n"
        for start in range(0, 100, 60)
    )
    (tmp_path / "rec.gb").write_text(
        "LOCUS       rec                      100 bp    DNA     circular UNK 01-JAN-1980\n"
        "FEATURES             Location/Qualifiers\n     CDS             10..30\n"
        f"                     /locus_tag=\"over\"\nORIGIN\n{origin}//\n", encoding="utf-8")

    gff = _gbdraw(mode, "--gff", "rec.gff", "--fasta", "rec.fa", "-k", "CDS", "-o", "gff", "-f", "svg", *tracks,
                  cwd=tmp_path)
    genbank = _gbdraw(mode, "--gbk", "rec.gb", "-o", "genbank", "-f", "svg", *tracks, cwd=tmp_path)

    assert gff.returncode == 0, gff.stderr
    assert genbank.returncode == 0, genbank.stderr
    for track in ("_gc_content", "_gc_skew"):
        drawn = _group_paths(tmp_path / "gff.svg", track)
        assert drawn and drawn == _group_paths(tmp_path / "genbank.svg", track)


def test_a_past_end_cds_translates_and_extracts_its_whole_join(tmp_path: Path) -> None:
    """Protein extraction and the feature popup read a past-end CDS as its join: 30 nt, as ``join(81..100,1..10)``
    (dev read 20 nt; r2 LOW-1)."""
    from gbdraw.analysis.protein_colinearity import _translate_cds_feature
    from gbdraw.web_support.feature_metadata import feature_sequence_payload

    read = []
    for name, location in (("past", "81..110"), ("join", "join(81..100,1..10)")):
        (tmp_path / f"{name}.gb").write_text(
            _genbank_text("rec", "circular", ((location, 'locus_tag="x"'),)), encoding="utf-8")
        (record,) = read_flat_file_records(str(tmp_path / f"{name}.gb"))
        (feature,) = [item for item in record.features if item.type == "CDS"]
        read.append((feature_sequence_payload(feature, record)["nucleotideSequence"],
                     _translate_cds_feature(record, feature)))

    assert len(read[0][0]) == 30 and read[0] == read[1]


@pytest.mark.parametrize(("location", "expected"), [
    (("81..110", 1), "join{[80:100](+), [0:10](+)}"),
    (("81..110", -1), "join{[0:10](-), [80:100](-)}"),
    # A past-end part once reversed (``reverse_records`` flips the location as written).
    (("-9..20", 1), "join{[90:100](+), [0:20](+)}"),
    (("121..240", 1), "[120:240](+)"),
    # A part one turn on (NCBI's way to keep a location over the origin in increasing order) reads one turn back,
    # and so does that part once reversed (OV-4798); a part two turns on does not fit.
    (("101..110", 1), "[0:10](+)"),
    (("191..210", 1), "join{[90:100](+), [0:10](+)}"),
    (("-29..-20", 1), "[70:80](+)"),
    (("-109..-90", 1), "join{[90:100](+), [0:10](+)}"),
    (("201..210", 1), "[200:210](+)"),
    (("51..200", 1), "[50:200](+)"),
    (("21..90", 1), "[20:90](+)"),
], ids=["past-plus", "past-minus", "reversed", "outside", "one-turn-on", "one-turn-on-past", "one-turn-on-reversed",
        "one-turn-on-past-reversed", "two-turns-on", "longer", "inside"])
def test_only_a_location_that_fits_over_the_origin_reads_as_its_join(location: tuple[str, int], expected: str) -> None:
    """``location_over_origin`` splits a part at the origin only when it fits the record over its origin, as written
    or reversed, and reads a part one turn on one turn back; a location further out than one turn or longer than the
    record stays as it is, so no reader takes a feature that does not fit at a place modulo the record's length
    (r3 MEDIUM-1 a, D-199's rejected option C)."""
    from Bio.SeqFeature import SimpleLocation

    from gbdraw.core.record_metadata import location_over_origin

    text, strand = location
    start, end = (int(value) for value in text.split(".."))
    assert str(location_over_origin(SimpleLocation(start - 1, end, strand), 100)) == expected


def test_a_part_of_another_sequence_never_reads_one_turn_back() -> None:
    """A part that names another sequence (``J00194.1:121..130``) lies on no turn of the record: it does not fit one
    turn back, and no reader moves it (OV-4798; ``_shift`` refuses such a part)."""
    from Bio.SeqFeature import CompoundLocation, SimpleLocation

    from gbdraw.core.record_metadata import location_fits_record, location_over_origin

    location = CompoundLocation([SimpleLocation(60, 80, 1), SimpleLocation(120, 130, 1, ref="J00194.1")])

    assert not location_fits_record(location.parts, 100, over_origin=True, circular=True)
    assert location_over_origin(location, 100) is location


# r3 MEDIUM-1: linear records with a CDS that fits and one that does not (wholly outside; past the end), and a
# circular record whose past-end CDS reads over its origin.
_PROTEIN_RECORDS = {
    "tiny3": ("linear", (("1..30", 'locus_tag="in"'), ("121..240", 'locus_tag="out"'))),
    "wrapl": ("linear", (("21..40", 'locus_tag="in"'), ("81..110", 'locus_tag="past"'))),
    "overc": ("circular", (("21..40", 'locus_tag="in"'), ("81..110", 'locus_tag="past"'))),
}
# The letters of each protein the drawing takes: 1..30, 21..40, and the 30 bases of the join over the origin.
_DRAWN_PROTEINS = {"tiny3": [10], "wrapl": [6], "overc": [6, 10]}


def _proteins(records: Sequence[object]) -> list[tuple[int, int, str]]:
    from gbdraw.analysis.protein_colinearity import extract_cds_proteins

    extraction = extract_cds_proteins(list(records), prefer_source_ids=False)  # type: ignore[arg-type]
    return [(p.start, p.end, p.sequence) for proteins in extraction.proteins_by_record for p in proteins]


@pytest.mark.parametrize("region", [None, "rec:1-100"], ids=["whole", "crop"])
@pytest.mark.parametrize("name", sorted(_PROTEIN_RECORDS))
def test_the_web_losatp_proteins_are_those_of_the_drawn_features(
    tmp_path: Path, helpers: dict[str, object], name: str, region: str | None,  # noqa: F811 - the fixture
) -> None:
    """The Web LOSATP protein reader takes the features the Linear drawing takes: none for a CDS outside its linear
    record or past its end, with or without a crop, and the CLI plan extracts the same proteins (r3 MEDIUM-1 b, c).
    Before, the Web searched a protein of ``121..240`` read at 21..140 and the join of a linear record's ``81..110``."""
    from gbdraw.api import plan_linear_request
    from gbdraw.io.regions import RecordWindow

    topology, locations = _PROTEIN_RECORDS[name]
    path = tmp_path / f"{name}.gb"
    path.write_text(_genbank_text("rec", topology, locations), encoding="utf-8")
    load = helpers["_load_single_linear_record_for_proteins"]
    web = _proteins([load(str(path), "genbank", region_spec=region)])  # type: ignore[operator]
    plan = plan_linear_request(LinearDiagramRequest(
        records=(RecordInput(GenBankInputSource(path), windows=(RecordWindow(1, 100),) if region else ()),),
        options=LinearDiagramOptions(),
    ))

    assert [len(sequence) for *_span, sequence in web] == _DRAWN_PROTEINS[name]
    assert web == _proteins(plan.records)


def test_the_losatp_database_counts_only_the_proteins_of_the_drawn_features(tmp_path: Path) -> None:
    """A LOSATP search's database size counts the proteins of the features the drawing takes, so a CDS outside its
    record adds no letters and the e-values stay those of the drawn proteins (r3 MEDIUM-1 b). Before, ``121..240``
    added 40 letters and a linear record's ``81..110`` 4 more."""
    from gbdraw.api import LinearMultiRecordOptions, RecordPresentation, plan_linear_request
    from gbdraw.api.options import LosatSearchOptions

    records = []
    for row, name in enumerate(("tiny3", "wrapl", "overc"), start=1):
        topology, locations = _PROTEIN_RECORDS[name]
        path = tmp_path / f"{name}.gb"
        path.write_text(_genbank_text(name, topology, locations), encoding="utf-8")
        records.append(RecordInput(GenBankInputSource(path), record_key=name, presentation=RecordPresentation(grid_row=row)))
    plan = plan_linear_request(LinearDiagramRequest(
        records=tuple(records),
        layout=LinearMultiRecordOptions(),
        options=LinearDiagramOptions(losat_search=LosatSearchOptions(program="losatp", losatp_mode="pairwise")),
    ))
    sizes = plan.losatp_database_sizes
    assert sizes is not None
    letters = [sum(len(sequence) for *_span, sequence in _proteins([record])) for record in plan.records]

    # Each record is its own genome; ``proteins`` is what a search of a cropped or windowed genome passes LOSAT.
    assert list(sizes.proteins) == letters == [10, 6, 16]


def _copied(folder: Path, source: Path, name: str, copies: dict[str, str], given: str) -> Path:
    """``source`` copied to ``folder/name``, given as ``given`` in ``copies`` (a request's ``file_names``)."""

    path = folder / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(source.read_bytes())
    copies[str(path)] = given
    return path


@pytest.mark.parametrize("comparison", ["blast", "comparisons_table"])
def test_a_replay_names_each_file_by_the_name_it_was_given_as_not_by_its_copy(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, comparison: str
) -> None:
    """A Session 27-30 replays its CLI arguments from copies named '<role>-<file>' (OV-202); the request's
    ``file_names`` give, by path, the name each file was given as, and the log and the input summary name every file
    by it (S2d): each record by its own path, so two copies of one base name keep their two names, and the comparison
    read from a ``-b`` file or a comparisons table row."""

    from gbdraw.linear import _get_args, run_linear_from_namespace

    copies: dict[str, str] = {}
    query = _copied(tmp_path / "a", QUERY, "record.gb", copies, "query.gb")
    subject = _copied(tmp_path / "b", SUBJECT, "record.gb", copies, "subject.gb")
    blast = _copied(tmp_path, ROWS_BELOW_IDENTITY, "arg4-hits.tsv", copies, "my hits.tsv")
    if comparison == "blast":
        words = ["-b", str(blast)]
    else:
        table = tmp_path / "arg5-table.tsv"
        table.write_text(f"blast\tquery\tsubject\n{blast.name}\t#1\t#2\n", encoding="utf-8")
        words = ["--comparisons_table", str(table)]
    args = _get_args(["--gbk", str(query), str(subject), *words, "-o", str(tmp_path / "out"), "-f", "svg"])
    with caplog.at_level("INFO"):
        run_linear_from_namespace(args, file_names=copies)
    lines = [record.getMessage() for record in caplog.records]
    assert _record_names([line for line in lines if line.startswith("Record ") and " record 1 of 1" in line]) == [
        "query.gb", "subject.gb",
    ]
    assert _comparison_names(lines) == ["my hits.tsv"]


@pytest.mark.parametrize("kind", ["depth", "repeated record IDs"])
def test_a_replay_names_a_circular_input_by_the_name_it_was_given_as_not_by_its_copy(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, kind: str
) -> None:
    """S2d: a depth file one circle leaves out and a comparison sequence file whose record IDs repeat are named, in
    the log, by the name the request's ``file_names`` give their copies."""

    from gbdraw.circular import _get_args, run_circular_from_namespace
    from tests.test_circular_one_circle import _one_circle_input_files
    from tests.test_ring_genome_files import DANIO_FASTA, DANIO_TSV, HUMAN

    copies: dict[str, str] = {}
    if kind == "depth":
        source, words = _one_circle_input_files(tmp_path)
        depth = _copied(tmp_path, Path(words["depth"][1]), "arg3-cover.depth.tsv", copies, "cover.depth.tsv")
        argv = ["--gbk", source, "--one_circle", "--depth_track", str(depth), "-f", "svg"]
        expected = "cover.depth.tsv: Depth tracks are not drawn when several records share one circle."
    else:
        repeated = tmp_path / "repeated.fna"
        repeated.write_bytes(DANIO_FASTA.read_bytes() * 2)
        copy = _copied(tmp_path, repeated, "arg6-repeated.fna", copies, "repeated.fna")
        argv = [
            "--gbk", str(HUMAN), "--conservation_blast", str(DANIO_TSV), "--conservation_reference", "subject",
            "--conservation_sequence", str(copy), "-f", "interactive_svg",
        ]
        expected = (
            "Comparison sequence file repeated.fna: record ID NC_002333.2 names more than one record. The ring draws "
            "every record, but the hover popup and the span export show the first record with that ID."
        )
    with caplog.at_level("WARNING"):
        run_circular_from_namespace(_get_args([*argv, "-o", str(tmp_path / "out" / "ring")]), file_names=copies)
    assert [record.getMessage() for record in caplog.records if record.levelname == "WARNING"].count(expected) == 1


def test_a_linear_result_names_a_comparison_table_read_from_a_copy_as_its_input_summary_does(tmp_path: Path) -> None:
    # Review r2b L-1: the public Linear metadata and the input summary name a -b table read from a copy (a replay, a
    # Web render) by one value, the name the request gave the file, not by its copy's name and the given name.
    from gbdraw.api.request_render import render_request
    from gbdraw.linear import _get_args, _linear_request, _read_linear_inputs

    variants = Path(__file__).parent / "fixtures" / "input_variants"
    names: dict[str, str] = {}

    def copied(name: str, source: str, given: str) -> Path:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes((variants / source).read_bytes())
        names[str(path)] = given
        return path

    query = copied("a/record.gb", "prokka_locus_tag_only.gb", "query.gb")
    subject = copied("b/record.gb", "rast_seed_dbxref.gb", "subject.gb")
    hits = copied("arg4-hits.tsv", "blast_rows_below_identity.tsv", "my hits.tsv")
    args = _get_args(["--gbk", str(query), str(subject), "-b", str(hits), "-o", str(tmp_path / "out"), "-f", "svg"])
    result = render_request(_linear_request(args, _read_linear_inputs(args, names), None, names))
    assert result.linear_metadata is not None
    assert [tally.source_name for tally in result.linear_metadata.comparison_tallies] == ["my hits.tsv"]
    assert [tally.source_name for tally in result.input_summary.comparisons] == ["my hits.tsv"]
