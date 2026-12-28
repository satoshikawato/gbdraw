"""A Web render, a Session replay and the CLI name each file by one owner: ``given_file_name`` of the request's
``file_names`` (D-79). The Worker stages each resource under its content token and Python reads that token's file;
nothing renames a summary, a refusal or a warning after the render."""

from __future__ import annotations

import errno
import gzip
import io
import logging
import shutil
from dataclasses import replace
from pathlib import Path

import pytest

from gbdraw.api import (
    CircularDiagramOptions,
    CircularDiagramRequest,
    GenBankInputSource,
    LinearDiagramOptions,
    LinearDiagramRequest,
    LosatSearchOptions,
    RecordInput,
)
from gbdraw.api.options import LinearOutputOptions
from gbdraw.api.prepared import PreparedBiologicalInputCache
from gbdraw.api.request_render import plan_circular_request, plan_linear_request, render_request
from gbdraw.api.requests import RecordCardinality
from gbdraw.exceptions import InputFileError
from gbdraw.io import input_text, record_sequences
from gbdraw.session_request_codec import decode_canonical_request, encode_canonical_request
from gbdraw.web_support.error_adapter import serialize_web_error
from gbdraw.web_support.request_render import (
    _render_staged_canonical_web_request_with_prepared_inputs as render_staged,
)
from tests.test_genome_search_space import _DE3_CROP, _LAM, _captured_cli_request, _fresh_probe_caches, _run, _table
from tests.test_ring_genome_evalue import _fasta, _genbank, ring_searches
from tests.test_web_helper_prepared_lookup import _Stage

__all__ = ["_fresh_probe_caches", "ring_searches"]  # fixtures this module uses from the modules it shares cases with

INPUTS = Path(__file__).parent / "test_inputs"


def _record_lines(reply: dict[str, object]) -> list[str]:
    summaries = reply["metadata"]["inputSummaries"]  # type: ignore[index]
    return [line for summary in summaries for line in summary["lines"] if line.startswith("Record ")]


def test_a_second_generate_from_the_caches_names_the_files_as_the_page_read_them_this_time(tmp_path: Path) -> None:
    """The same bytes chosen under other names: the second Generate takes every parse and record from the Worker's
    caches and its summary names the files by the names of this Generate's manifest."""

    request = LinearDiagramRequest(
        records=(RecordInput(GenBankInputSource(INPUTS / "AP027131.gb")), RecordInput(GenBankInputSource(INPUTS / "AP027132.gb"))),
        options=LinearDiagramOptions(output=LinearOutputOptions(legend="none")),
    )
    encoded = encode_canonical_request(request)
    stage = _Stage(tmp_path / "worker", {item.resource_id: Path(str(item.source_path)) for item in encoded.resources})
    cache = PreparedBiologicalInputCache()
    seen = []
    for prefix in ("first", "second"):
        workspace, paths = stage.workspace("render")
        diagnostics: dict[str, object] = {"timingsMs": {}, "metrics": {}}
        reply = render_staged(
            encoded.payload, resource_paths=paths, workspace=workspace, _diagnostics=diagnostics,
            _prepared_input_cache=cache, _resource_identities=stage.identities,
            _resource_names={resource_id: f"{prefix} {index}.gb" for index, resource_id in enumerate(sorted(paths))},
        )
        seen.append((_record_lines(reply), diagnostics["metrics"]))
    (first, _), (second, metrics) = seen
    assert [line.split(" (", 1)[1].split(")", 1)[0] for line in first] == ["first 0.gb", "first 1.gb"]
    assert [line.split(" (", 1)[1].split(")", 1)[0] for line in second] == ["second 0.gb", "second 1.gb"]
    assert [line.split(")", 1)[1] for line in second] == [line.split(")", 1)[1] for line in first]
    assert metrics["parsedSourceCacheHitCount"] == 2 and metrics["parsedSourceCacheMissCount"] == 0  # type: ignore[index]
    assert metrics["resolvedRecordCacheHitCount"] == 1  # type: ignore[index]


@pytest.fixture
def small_cap(monkeypatch: pytest.MonkeyPatch) -> int:
    monkeypatch.setattr(input_text, "MAX_EXPANDED_INPUT_BYTES", 64)
    return 64


def test_a_replay_refuses_a_gzip_file_past_the_cap_by_the_name_it_was_given(small_cap: int, tmp_path: Path) -> None:
    """A replay reads a copy of each file (Session ``arg``/resource copies, the Worker's token files); a gzip input
    past the expanded cap is refused by the name the request gave that copy, in the message and ``inputName``, as
    the CLI names the file it was given."""

    copy = tmp_path / "0001.bin"
    copy.write_bytes(gzip.compress((INPUTS / "NC_001416.gb").read_bytes()))
    encoded = encode_canonical_request(CircularDiagramRequest(records=(RecordInput(GenBankInputSource(INPUTS / "NC_001416.gb")),)))
    (resource_id,) = (item.resource_id for item in encoded.resources)
    request = decode_canonical_request(
        encoded.payload, resource_paths={resource_id: copy}, output_directory=tmp_path / "out",
        resource_names={resource_id: "PRIVATE genome.gbff.gz"},
    )
    with pytest.raises(InputFileError) as caught:
        render_request(request)
    assert str(caught.value).startswith("PRIVATE genome.gbff.gz: this gzip file expands to more than")
    assert serialize_web_error(caught.value, operation="generate", stage="render")["context"] == {
        "reason": "GZIP_EXPANDED_SIZE", "limit": 0, "inputName": "PRIVATE genome.gbff.gz",
    }


def _replayed(request, tmp_path: Path, prefix: str):  # type: ignore[no-untyped-def]
    """``request`` as a replay reads it: each resource copied to a token file and decoded with the name the user gave
    it (``prefix`` + its own name), so the request's ``file_names`` alone tell a copy's name. A canonical request
    carries no LOSATN search (the Web resolves it before it renders): the replay keeps ``request``'s."""

    search = request.options.losat_search
    encoded = encode_canonical_request(replace(request, options=replace(request.options, losat_search=None)))
    staged = tmp_path / "staged"
    staged.mkdir()
    paths: dict[str, Path] = {}
    for index, resource in enumerate(encoded.resources, start=1):
        paths[resource.resource_id] = staged / f"{index:04d}.bin"
        shutil.copyfile(str(resource.source_path), paths[resource.resource_id])
    replayed = decode_canonical_request(
        encoded.payload, resource_paths=paths, output_directory=tmp_path / "out",
        resource_names={resource.resource_id: f"{prefix}{resource.name}" for resource in encoded.resources},
    )
    return replace(replayed, options=replace(replayed.options, losat_search=search))


def _per_file_warnings(caplog: pytest.LogCaptureFixture) -> list[str]:
    return [record.getMessage() for record in caplog.records if "computed per file" in record.getMessage()]


@pytest.mark.circular
def test_a_replayed_ring_search_names_its_genome_files_by_the_names_they_were_given(
    tmp_path: Path, ring_searches: list[dict[str, object]], monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
) -> None:
    """OV-4533, Circular: the ``-searchsp`` per-file warning of a ring search names the reference and ring files of a
    replay's copies by the names the request's ``file_names`` give them, as the input summary does."""

    import gbdraw.comparisons.losat_jobs as jobs_module

    monkeypatch.setattr(jobs_module, "LOSAT_SEARCH_SPACE_LIMIT", 10)
    reference, ring = _genbank(tmp_path / "reference.gb", "REF1", "REF2"), _fasta(tmp_path / "ring.fasta", "RINGA")
    request = _replayed(CircularDiagramRequest(
        records=(RecordInput(GenBankInputSource(reference), cardinality=RecordCardinality.ALL),),
        options=CircularDiagramOptions(
            losat_search=LosatSearchOptions(program="losatn"), conservation_sequence_files=[[str(ring)]],
        ),
    ), tmp_path, "PRIVATE ")
    with caplog.at_level(logging.WARNING):
        plan_circular_request(request)
    assert [message.split(" (", 1)[0] for message in _per_file_warnings(caplog)] == [
        "The search space of genomes PRIVATE reference.gb and PRIVATE ring.fasta"
    ]


@pytest.mark.linear
def test_a_replayed_linear_search_names_its_genome_files_by_the_names_they_were_given(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
) -> None:
    """OV-4533, Linear: the ``-searchsp`` per-file warning of a genome pair names a replay's copies by the names the
    request's ``file_names`` give them (``source_file_name``), as the input summary does."""

    from gbdraw.api import request_render

    captured = _captured_cli_request(monkeypatch)
    _run(tmp_path, ["--records_table", str(_table(tmp_path, [_LAM, _DE3_CROP]))])
    request = _replayed(captured[0], tmp_path, "PRIVATE ")
    monkeypatch.setattr(request_render, "_source_genome_lengths", lambda collection: [2**31, 2**32])
    with caplog.at_level(logging.WARNING):
        plan_linear_request(request)
    assert {message.split(" (", 1)[0] for message in _per_file_warnings(caplog)} == {
        "The search space of genomes PRIVATE NC_001416.gb and PRIVATE NC_042057.1.gb",
    }


def test_the_web_ring_planner_refuses_a_reference_past_the_cap_by_the_name_the_page_gave_it(
    small_cap: int, tmp_path: Path
) -> None:
    """The Worker's ring planner reads the reference staged under its token: a gzip reference past the expanded cap is
    refused by the name the page read it under, in the message and ``inputName``, as a Generate's render refuses it."""

    from gbdraw.web_support.comparison_sequences import plan_ring_scales

    staged = tmp_path / "0001.bin"
    staged.write_bytes(gzip.compress((INPUTS / "NC_001416.gb").read_bytes()))
    with pytest.raises(InputFileError) as caught:
        plan_ring_scales(
            "losatn", [{"kind": "genbank", "resourceId": "record-1-genbank"}], {"record-1-genbank": str(staged)},
            {"record-1-genbank": "PRIVATE genome.gbff.gz"}, [{"names": ["ring.fasta"], "files": [{"length": 30, "recordLengths": [30]}]}],
        )
    assert str(caught.value).startswith("PRIVATE genome.gbff.gz: this gzip file expands to more than")
    assert serialize_web_error(caught.value, operation="generate", stage="render")["context"]["inputName"] == "PRIVATE genome.gbff.gz"


class _StopsReading(io.FileIO):
    """An input whose reads stop after its first ``READS``, as a Web copy deleted under the page stops (EIO, the
    Worker's placed input) or a disk that fails."""

    READS = 1
    reads = 0

    def read(self, size: int = -1) -> bytes:
        self.reads += 1
        if self.reads > self.READS:
            raise OSError(errno.EIO, "I/O error")
        return super().read(size)


class _GoneBeforeItsFirstRead(_StopsReading):
    """An input whose copy is gone before gbdraw reads it: it opens, and its first read fails."""

    READS = 0


@pytest.mark.parametrize("when", ["during the parse", "before its first read"])
@pytest.mark.parametrize(
    "case", ["genbank", "fasta", "fasta.gz", "gff3 of a pair", "fasta of a pair", "a helper's genbank"]
)
def test_a_file_that_stops_reading_during_the_parse_is_unreadable_by_the_name_it_was_given(
    case: str, when: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Every loader Generate and the helpers use refuses a file that stops reading during its parse, or whose
    first read fails, as ``INPUT_UNREADABLE``, naming it ``inputName`` by the name the request gave its copy, never
    ``RENDER_FAILED``."""

    from gbdraw.io.filenames import given_input_names
    from gbdraw.io.genome import load_fasta, load_gbks, load_gff_fasta, read_sequence_file_records

    copies = {"genbank": "NC_001416.gb", "fasta": "NC_013668.fasta", "gff3": "NC_013668.gff3"}
    staged = {kind: tmp_path / f"{kind}.bin" for kind in copies}
    for kind, name in copies.items():
        shutil.copyfile(INPUTS / name, staged[kind])
    gzipped = tmp_path / "fasta-gz.bin"
    gzipped.write_bytes(gzip.compress((INPUTS / "NC_013668.fasta").read_bytes()))
    given = {str(staged[kind]): f"PRIVATE {name}" for kind, name in copies.items()} | {
        str(gzipped): "PRIVATE NC_013668.fasta.gz"
    }
    dying = {
        "genbank": staged["genbank"], "fasta": staged["fasta"], "fasta.gz": gzipped, "gff3 of a pair": staged["gff3"],
        "fasta of a pair": staged["fasta"], "a helper's genbank": staged["genbank"],
    }[case]
    if when == "during the parse":
        opener = record_sequences.open_input_bytes
        monkeypatch.setattr(
            record_sequences, "open_input_bytes",
            lambda path: _StopsReading(path) if Path(path) == dying else opener(path),
        )
    else:
        # Every read of the file's bytes fails, also the one that tells whether it is gzip.
        def opened(path: object, mode: str = "r", *args: object, **kwargs: object) -> object:
            if "b" in mode and Path(str(path)) == dying:
                return _GoneBeforeItsFirstRead(str(path))
            return open(path, mode, *args, **kwargs)  # type: ignore[call-overload]

        monkeypatch.setattr(input_text, "open", opened, raising=False)
    load = {
        "genbank": lambda: load_gbks([str(staged["genbank"])]),
        "fasta": lambda: load_fasta([str(staged["fasta"])]),
        "fasta.gz": lambda: load_fasta([str(gzipped)]),
        "gff3 of a pair": lambda: load_gff_fasta([str(staged["gff3"])], [str(staged["fasta"])]),
        "fasta of a pair": lambda: load_gff_fasta([str(staged["gff3"])], [str(staged["fasta"])]),
        "a helper's genbank": lambda: read_sequence_file_records(str(staged["genbank"]), "genbank"),
    }[case]
    with pytest.raises(InputFileError) as caught, given_input_names(given):
        load()
    for stage in ("render", "helper"):
        assert serialize_web_error(caught.value, operation="generate", stage=stage)["code"] == "INPUT_UNREADABLE"
    assert serialize_web_error(caught.value, operation="generate", stage="render")["context"] == {
        "inputName": given[str(dying)]
    }
    assert given[str(dying)] in str(caught.value)
