"""The ribbons between the records of one circle in a stored request and in a Session file."""

from __future__ import annotations

import gzip
import hashlib
import json
from collections.abc import Mapping
from dataclasses import astuple, replace
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.api import CircularDiagramOptions, LinearComparison, LinearDiagramOptions, plan_circular_request
from gbdraw.api.requests import (
    CircularDiagramRequest,
    DiagramRequest,
    GenBankInputSource,
    InMemoryRecordSource,
    LinearDiagramRequest,
    RecordDisplayOptions,
    RecordInput,
    RecordPresentation,
)
from gbdraw.core.record_metadata import _write_coord_map
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.session_request_codec import (
    CanonicalRequestDecodingError,
    CanonicalRequestEncodingError,
    EncodedCanonicalRequest,
    decode_canonical_request,
    encode_canonical_request,
)

_VECTORS = json.loads(
    (Path(__file__).parent / "fixtures" / "circular-ribbon-request-vectors.json").read_text(encoding="utf-8")
)
_RECORD_LENGTH = 8_000
_ROW = "a\tb\t95.0\t2000\t10\t1\t1\t2000\t3001\t5000\t0.0\t900.0\n"


def _record(name: str, *, reversed_sequence: bool = False) -> SeqRecord:
    record = SeqRecord(Seq("ACGTTGCA" * (_RECORD_LENGTH // 8)), id=name, name=name, description=name)
    record.annotations.update(molecule_type="DNA", topology="circular")
    if reversed_sequence:
        # The reversed 1,001..9,000 of a longer source record that is not at hand: it can only be stored as it is.
        _write_coord_map(record, base=_RECORD_LENGTH + 1_000, step=-1)
    return record


def _inputs(*, reversed_subject: bool = False) -> tuple[RecordInput, ...]:
    return (
        RecordInput(InMemoryRecordSource(_record("a"))),
        RecordInput(InMemoryRecordSource(_record("b", reversed_sequence=reversed_subject))),
    )


def _table(query: str = "a", subject: str = "b") -> pd.DataFrame:
    row = (query, subject, 95.0, 2_000, 10, 1, 1, 2_000, 3_001, 5_000, 0.0, 900.0)
    return pd.DataFrame([row], columns=list(COMPARISON_COLUMNS))


def _ribbon_request(records: tuple[RecordInput, ...], *comparisons: LinearComparison, **values: Any) -> CircularDiagramRequest:
    from gbdraw.api import CircularRibbonOptions

    ribbons = CircularRibbonOptions(comparisons=comparisons, **values)
    return CircularDiagramRequest(records=records, options=CircularDiagramOptions(ribbons=ribbons))


def _contents(encoded: EncodedCanonicalRequest) -> dict[str, bytes]:
    return {
        item.resource_id: item.content if item.content is not None else Path(str(item.source_path)).read_bytes()
        for item in encoded.resources
    }


def _decoded(payload: Mapping[str, Any], contents: Mapping[str, bytes], directory: Path) -> Any:
    directory.mkdir(exist_ok=True)
    paths = {}
    for resource_id, content in contents.items():
        paths[resource_id] = directory / resource_id
        paths[resource_id].write_bytes(content)
    return decode_canonical_request(payload, resource_paths=paths, output_directory=directory)


def _stored_rows(encoded: EncodedCanonicalRequest) -> list[list[int]]:
    """The query and subject coordinates of each stored row of the ribbons, in the order of the comparisons."""

    contents = _contents(encoded)
    return [
        [int(cell) for cell in line.split("\t")[6:10]]
        for item in encoded.payload["diagramOptions"]["ribbons"]["comparisons"]
        for line in contents[item["resourceId"]].decode("utf-8").splitlines()
    ]


def test_a_circular_session_without_ribbons_reads_back(tmp_path: Path) -> None:
    # A field of the options without a stored shape refused every Session, with or without ribbons.
    from gbdraw.session import load_session_document, materialize_session, save_session_document, session_to_request

    session = tmp_path / "plain.gbdraw"
    save_session_document(session, CircularDiagramRequest(records=_inputs()))
    with materialize_session(load_session_document(session), output_directory=tmp_path / "read") as materialized:
        request = session_to_request(materialized)
        assert isinstance(request, CircularDiagramRequest) and request.options.ribbons is None


def _ribbonless_requests() -> tuple[DiagramRequest, ...]:
    """Requests without ribbons: a Circular one, and Linear ones with each form of a nucleotide comparison."""

    def linear(comparison: LinearComparison, *, reversed_subject: bool = False) -> LinearDiagramRequest:
        return LinearDiagramRequest(
            records=_inputs(reversed_subject=reversed_subject),
            options=LinearDiagramOptions(linear_comparisons=(comparison,)),
        )

    given = LinearComparison(0, 1, _table(), source_name="hits.tsv")
    searched = LinearComparison(0, 1, _table(), search_frame_text=_ROW, source_name="hits.tsv")
    compressed = replace(searched, search_frame_gzip=gzip.compress(_ROW.encode(), mtime=0))
    return (
        CircularDiagramRequest(records=_inputs(), options=CircularDiagramOptions(evalue=1e-3, identity=80.0)),
        *(linear(item) for item in (given, searched, compressed)),
        *(linear(item, reversed_subject=True) for item in (given, searched, compressed)),
    )


def _request_digest(request: DiagramRequest) -> str:
    """The digest of a stored request and its comparison tables, without the schema number and the GenBank text, which
    change for other reasons."""

    encoded = encode_canonical_request(request)
    payload = {key: value for key, value in encoded.payload.items() if key != "schema"}
    digest = hashlib.sha256(json.dumps(payload, ensure_ascii=False).encode())
    for item in encoded.resources:
        digest.update(f"{item.resource_id}|{item.kind}|{item.name}|".encode())
        if item.kind != "genbank":
            digest.update(item.content or b"")
    return digest.hexdigest()[:16]


def test_a_request_without_ribbons_is_stored_with_the_bytes_it_had_before_them() -> None:
    # Made by _request_digest at 951823ead, before the option and its codec. A change that means to store such a
    # request differently (a new default of a mode, for one) makes them again.
    assert [_request_digest(request) for request in _ribbonless_requests()] == [
        "191e9e6da94d9b5e", "c5888c8ea14e664c", "8e6df2e132f32f28", "2233440b57761b1e",
        "b2cc6a0fb3b4a5ae", "7309be482adfb4ff", "7309be482adfb4ff",
    ]


def _vector_payload(ribbons: Mapping[str, Any]) -> tuple[dict[str, Any], dict[str, bytes]]:
    encoded = encode_canonical_request(CircularDiagramRequest(records=_inputs()))
    payload = json.loads(json.dumps(encoded.payload))
    payload["diagramOptions"]["ribbons"] = dict(ribbons)
    return payload, {**_contents(encoded), **{key: text.encode() for key, text in _VECTORS["tables"].items()}}


@pytest.mark.parametrize("case", _VECTORS["cases"], ids=lambda case: case["name"])
def test_stored_ribbons_read_as_their_options_and_are_written_again_as_stored(case: dict[str, Any], tmp_path: Path) -> None:
    from gbdraw.api import CircularRibbonOptions

    payload, contents = _vector_payload(case["ribbons"])
    request = _decoded(payload, contents, tmp_path / "read")
    ribbons = request.options.ribbons
    assert isinstance(ribbons, CircularRibbonOptions)
    reads = case["reads"]
    assert [
        [item.query_record_index, item.subject_record_index, item.source_name] for item in ribbons.comparisons
    ] == reads["comparisons"]
    for item, stored in zip(ribbons.comparisons, case["ribbons"]["comparisons"], strict=True):
        lines = _VECTORS["tables"][stored["resourceId"]].splitlines()
        assert item.matches["qstart"].tolist() == [int(line.split("\t")[6]) for line in lines]
        assert item.matches["send"].tolist() == [int(line.split("\t")[9]) for line in lines]
    assert (ribbons.thresholds and list(astuple(ribbons.thresholds))) == reads["thresholds"]
    assert (ribbons.colored_records and list(ribbons.colored_records)) == reads["colored_records"]
    for name in ("color", "color_genome", "opacity", "min_length", "max_count"):
        assert getattr(ribbons, name) == reads[name], name

    again = encode_canonical_request(request)
    assert again.payload["diagramOptions"]["ribbons"] == case["ribbons"]
    written = _contents(again)
    for stored in case["ribbons"]["comparisons"]:
        assert written[stored["resourceId"]] == contents[stored["resourceId"]]


@pytest.mark.parametrize("case", _VECTORS["refused"], ids=lambda case: case["name"])
def test_a_bad_stored_ribbon_value_is_refused_with_its_path(case: dict[str, Any], tmp_path: Path) -> None:
    payload, contents = _vector_payload({**_VECTORS["cases"][0]["ribbons"], **case["change"]})
    with pytest.raises(CanonicalRequestDecodingError) as caught:
        _decoded(payload, contents, tmp_path / "read")
    assert case["message"] in str(caught.value)
    if "code" in case:  # An unknown field has no diagnostic of its own, here as anywhere in a stored request.
        assert caught.value.diagnostic["code"] == case["code"]


def test_a_session_file_keeps_the_drawn_ribbons_and_the_names_of_their_tables(tmp_path: Path) -> None:
    # The container's own names of the tables differ from the names given; the reader must return the given ones.
    from gbdraw.session import load_session_document, materialize_session, save_session_document, session_to_request
    from tests.utils.session_files import read_session_payload

    compressed = gzip.compress(_ROW.encode(), mtime=0)
    session, again = tmp_path / "ribbons.gbdraw", tmp_path / "again.gbdraw"
    save_session_document(session, _ribbon_request(
        _inputs(),
        LinearComparison(
            0, 1, _table(), search_frame_text=_ROW, search_frame_gzip=compressed, source_name="a vs b.tsv.gz"
        ),
        LinearComparison(1, 0, _table("b", "a"), source_name="hits.tsv"),
        LinearComparison(1, 1, _table("b", "b"), source_name="hits.tsv"),
    ))
    with materialize_session(load_session_document(session), output_directory=tmp_path / "read") as materialized:
        request = session_to_request(materialized)
        assert isinstance(request, CircularDiagramRequest) and request.options.ribbons is not None
        comparisons = request.options.ribbons.comparisons
        assert [(item.query_record_index, item.subject_record_index, item.source_name) for item in comparisons] == [
            (0, 1, "a vs b.tsv.gz"), (1, 0, "hits.tsv"), (1, 1, "hits.tsv")
        ]
        # The Session stores the rows the figure draws, as the planner selected them, not the bytes of the table read.
        assert comparisons[0].matches["qend"].tolist() == [2_000]
        save_session_document(again, request)

    def stored(path: Path) -> list[tuple[int, int, str, str]]:
        payload = read_session_payload(path)
        items = payload["drawings"][0]["renderRequest"]["diagramOptions"]["ribbons"]["comparisons"]
        return [
            (item["queryRecordIndex"], item["subjectRecordIndex"], item["sourceName"],
             payload["resources"][item["resourceId"]]["data"])
            for item in items
        ]

    assert stored(again) == stored(session)


def test_files_of_ribbons_that_were_not_read_yet_are_refused() -> None:
    with pytest.raises(CanonicalRequestEncodingError, match=r"ribbons\.blast_files comparison tables"):
        encode_canonical_request(_ribbon_request(_inputs(), blast_files=("hits.tsv",)))


def test_a_table_without_the_blast_columns_is_refused() -> None:
    table = _table().drop(columns=["bitscore"])
    with pytest.raises(CanonicalRequestEncodingError, match=r"ribbons\.comparisons\[0\] must hold the 12 columns") as caught:
        encode_canonical_request(_ribbon_request(_inputs(), LinearComparison(0, 1, table)))
    assert caught.value.diagnostic == {"code": "COMPARISON_INPUT"}


@pytest.mark.parametrize("text", [None, _ROW], ids=["table", "read text"])
def test_a_record_drawn_reversed_or_from_a_display_start_keeps_the_rows_as_given(text: str | None, tmp_path: Path) -> None:
    # The rows name positions of the source record, whatever way the circle draws it.
    paths = []
    for name in ("a", "b"):
        paths.append(tmp_path / f"{name}.gb")
        SeqIO.write(_record(name), paths[-1], "genbank")
    records = (
        RecordInput(GenBankInputSource(paths[0]), display=RecordDisplayOptions(is_circular=True, start_coordinate=501)),
        RecordInput(GenBankInputSource(paths[1]), presentation=RecordPresentation(reverse_complement=True)),
    )
    request = _ribbon_request(records, LinearComparison(0, 1, _table(), search_frame_text=text))
    for stored in (request, plan_circular_request(request).request):
        encoded = encode_canonical_request(stored)
        assert _stored_rows(encoded) == [[1, 2_000, 3_001, 5_000]]
        first, second = encoded.payload["records"]
        assert first["display"]["startCoordinate"] == 501
        assert second["presentation"]["reverseComplement"] is True


@pytest.mark.parametrize("text", [None, _ROW], ids=["table", "read text"])
def test_the_rows_of_a_record_stored_as_its_reversed_sequence_are_mapped_onto_it(text: str | None) -> None:
    # As a Linear request stores them: such a record's stored sequence is the one it is drawn with.
    records = _inputs(reversed_subject=True)
    encoded = encode_canonical_request(_ribbon_request(
        records,
        LinearComparison(0, 1, _table(), search_frame_text=text),
        LinearComparison(1, 1, _table("b", "b"), search_frame_text=text),
    ))
    assert _stored_rows(encoded) == [[1, 2_000, 5_000, 3_001], [8_000, 6_001, 5_000, 3_001]]


def test_a_stored_linear_comparison_inside_one_record_is_refused_when_it_is_drawn(tmp_path: Path) -> None:
    # A comparison may name one record twice, as a ribbon of one circle does; a Linear figure draws none of these,
    # also when a stored Session holds one.
    from gbdraw.exceptions import ValidationError
    from gbdraw.session import load_session_document, materialize_session, render_session, save_session_document
    from tests.utils.session_files import read_session_payload, write_session_file

    session, inside = tmp_path / "linear.gbdraw", tmp_path / "inside.gbdraw"
    save_session_document(session, LinearDiagramRequest(
        records=_inputs(), options=LinearDiagramOptions(linear_comparisons=(LinearComparison(0, 1, _table()),))
    ))
    payload = read_session_payload(session)
    [item] = payload["drawings"][0]["renderRequest"]["comparisons"]
    item["queryRecordIndex"] = 1
    write_session_file(inside, payload)
    with materialize_session(load_session_document(inside), output_directory=tmp_path / "read") as materialized:
        with pytest.raises(ValidationError, match="A Linear comparison must connect two different records") as caught:
            render_session(materialized)
    assert getattr(caught.value.__cause__, "diagnostic", None) == {"code": "COMPARISON_INPUT"}
