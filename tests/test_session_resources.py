"""The Session resource table: one allocator for every Python Session writer."""

from __future__ import annotations

import base64
import hashlib
import json
import os
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pytest

from gbdraw.api.options import CircularDiagramOptions, ColorOptions
from gbdraw.api.request_render import resolve_request
from gbdraw.api.requests import (
    CircularDiagramRequest,
    GenBankInputSource,
    RecordInput,
    RenderOutputRequest,
)
from gbdraw.session import (
    SessionResourceError,
    _build_session_document_from_resolved_request,
    _mode_scoped_document_of_request,
    build_session_document,
    load_session_document,
    materialize_session,
    session_to_request,
)
from gbdraw.session_request_codec import CanonicalRequestResource, encode_canonical_request
from gbdraw.io.filenames import safe_embedded_filename
from gbdraw.session_io import SessionResources, split_resource_bytes
from gbdraw.session_resources import SessionResourceTable, _resource_descriptor, canonical_resource_ids
from tests.utils.session_files import embedded_session, read_session_text

FIXTURES = Path(__file__).parent / "fixtures" / "sessions"
GENBANK = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
RING_ROW = "q\ts\t90\t100\t0\t0\t1\t100\t1\t100\t1e-10\t200\n"


def _descriptor(name: str, content: bytes, *, kind: str = "web-file") -> dict[str, Any]:
    return {
        "kind": kind,
        "name": name,
        "type": "text/plain",
        "size": len(content),
        "lastModified": 0,
        "encoding": "base64",
        "data": base64.b64encode(content).decode("ascii"),
    }


def _held(entries: dict[str, dict[str, Any]]) -> SessionResources:
    """The resources of embedded ``entries``, as a Session read them."""

    document, sources = split_resource_bytes({"resources": entries})
    return SessionResources(document["resources"], sources)


def _request(*ring_files: Path) -> CircularDiagramRequest:
    return CircularDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(GENBANK)),),
        options=CircularDiagramOptions(
            conservation_blast_files=tuple(map(str, ring_files)) or None,
        ),
        output=RenderOutputRequest(output_prefix="stored"),
    )


def _ring(directory: Path, name: str = "ring.tsv", row: str = RING_ROW) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / name
    path.write_text(row, encoding="utf-8")
    return path


def _rings(payload: dict[str, Any]) -> list[str]:
    return [ref["resourceId"] for ref in payload["diagramOptions"]["conservationBlastFiles"]]


@pytest.mark.parametrize(
    ("name", "stored"),
    [
        # A stem with no safe character keeps its extension behind "_" (OV-3889): a reader may read the format
        # from the extension (a depth file named .bed reads as BED, D-36).
        ("サイト.bed", "_.bed"),
        ("サイト.bed.gz", "_.bed.gz"),
        ("data/サ イト.tsv", "_.tsv"),
        ("_.bed", "_.bed"),
        # A name that kept a stem is stored as before.
        ("a サイト.bed", "a_.bed"),
        ("_x.bed", "x.bed"),
        ("サx.bed", "x.bed"),
        ("sites.bed", "sites.bed"),
        (".bed", "bed"),
        ("._bed", "bed"),
        # A name with no safe character at all takes the fallback.
        ("サイト", "resource.dat"),
        ("サイト.", "resource.dat"),
        ("", "resource.dat"),
    ],
)
def test_a_stored_name_keeps_the_extension_of_a_stem_without_a_safe_character(name: str, stored: str) -> None:
    assert safe_embedded_filename(name, fallback="resource.dat") == stored


def test_equal_bytes_and_name_take_the_held_resource() -> None:
    held = _held({"genbank-1": _descriptor("HmmtDNA.gbk", GENBANK.read_bytes(), kind="genbank")})
    table = SessionResourceTable(held)

    encoded = encode_canonical_request(_request(), table=table)

    assert encoded.payload["records"][0]["source"] == {
        "kind": "genbank",
        "resourceId": "genbank-1",
    }
    assert encoded.resources == ()
    assert table.resources().descriptors == held.descriptors


def test_a_held_id_with_other_bytes_takes_the_next_number() -> None:
    table = SessionResourceTable(_held({
        "record-1-genbank": _descriptor("other.gbk", b"other bytes", kind="genbank"),
    }))

    encoded = encode_canonical_request(_request(), table=table)

    assert encoded.payload["records"][0]["source"]["resourceId"] == "record-1-genbank-2"
    assert [(item.resource_id, item.name) for item in encoded.resources] == [
        ("record-1-genbank-2", "HmmtDNA.gbk"),
    ]
    assert list(table.resources().descriptors) == ["record-1-genbank", "record-1-genbank-2"]


def test_a_held_name_with_other_bytes_numbers_the_name_and_pins_ring_labels(
    tmp_path: Path,
) -> None:
    ring = _ring(tmp_path)
    alone = encode_canonical_request(_request(ring))
    # D-03: every precomputed ring stores its drawn label (the file stem).
    assert alone.payload["diagramOptions"]["conservationLabels"] == ["ring"]
    table = SessionResourceTable(_held({"ring-1": _descriptor("ring.tsv", b"other rows\n")}))

    encoded = encode_canonical_request(_request(ring), table=table)

    assert _rings(encoded.payload) == ["conservation-blast-files-1"]
    assert table.resources().descriptors["conservation-blast-files-1"]["name"] == "ring.2.tsv"
    # The stored label keeps the drawn one although the resource is renamed.
    assert encoded.payload["diagramOptions"]["conservationLabels"] == ["ring"]


def test_equal_bytes_under_another_name_take_a_resource_of_their_own_and_pin_ring_labels(tmp_path: Path) -> None:
    """D-44: Web Load gives every file of a resource one name, which the reader rules read, so a file shares a held
    resource only under one of its names."""

    ring = _ring(tmp_path)
    table = SessionResourceTable(_held({"ring-1": _descriptor("first-upload.tsv", ring.read_bytes())}))

    encoded = encode_canonical_request(_request(ring), table=table)

    assert _rings(encoded.payload) == ["conservation-blast-files-1"]
    assert encoded.payload["diagramOptions"]["conservationLabels"] == ["ring"]


def _named_by(**web_files: object) -> tuple[dict[str, object], ...]:
    """One Session whose ``webFiles`` are ``web_files``."""

    return ({"webFiles": web_files},)


def _in_drawings(**web_files: object) -> tuple[dict[str, object], ...]:
    """One Session 51 whose drawings (by ID) have the ``webFiles`` ``web_files``."""

    return ({"drawings": [
        {"id": drawing_id, "mode": "circular", "webFiles": files} for drawing_id, files in web_files.items()
    ]},)


_BINDING = {"schema": 2, "d_color": {"resourceId": "ring-1", "name": "ring.tsv", "type": "", "lastModified": 0}}


@pytest.mark.parametrize(
    ("stored", "named_by", "shared"),
    [
        # The name Web Load gives a request's reference to the file: its original name, apart from its stored name.
        ("resource-0001-first.tsv", _named_by(resourceOriginalNames={"ring-1": "ring.tsv"}), True),
        # D-53: the Web file binding name of the drawing written (a one-drawing view's, or its own in a Session 51).
        ("resource-0001-first.tsv", _named_by(bindings=_BINDING), True),
        ("resource-0001-first.tsv", _in_drawings(d={"bindings": _BINDING}), True),
        # Review r8b N-1 (Web twin in tests/web/session-resources.test.mjs): 'd' is the second drawing, whose own
        # binding names a resource that its request does not read.
        ("resource-0001-first.tsv", _in_drawings(other={}, d={"bindings": _BINDING}), True),
        # Review r5b B-2: not another drawing's binding name, which names the file of that drawing only.
        ("resource-0001-first.tsv", _in_drawings(other={"bindings": _BINDING}), False),
        # The stored name without the "<ID>-" prefix of the Web writer: the name Web Load gives a request's reference
        # to a file that stores no original name.
        ("ring-1-ring.tsv", (), True),
        # Web twin (review r8b N-2): another drawing's binding does not stop this drawing's Load name from sharing.
        ("ring-1-ring.tsv", _in_drawings(other={"bindings": _BINDING}), True),
        # D-53: not where the drawing's own binding gives it another name, which Web Load gives it instead.
        ("ring-1-ring.tsv", _named_by(bindings={**_BINDING, "d_color": {**_BINDING["d_color"], "name": "x.tsv"}}), False),
        # Review r4b M-1: not where the Session stores another original name, which Web Load gives it instead.
        ("ring-1-ring.tsv", _named_by(resourceOriginalNames={"ring-1": "リング.tsv"}), False),
        # OV-4124: not the name of the copy a replay reads (its safe stored name), which Load does not give it.
        ("ring .tsv", _named_by(resourceOriginalNames={"ring-1": "ring~.tsv"}), False),
        # OV-4124 (D-45's form): stored '<ID>-' + a safe name, read as another name; a new file named like the
        # stored name (and its copy) is another file.
        ("ring-1-ring_.tsv", _named_by(resourceOriginalNames={"ring-1": "ring~.tsv"}), False),
    ],
)
def test_equal_bytes_share_a_held_resource_only_under_a_name_load_gives_it(
    tmp_path: Path, stored: str, named_by: tuple[dict[str, object], ...], shared: bool,
) -> None:
    # A new file named like the copy a replay reads: 'ring_.tsv' of 'ring .tsv', 'ring-1-ring_.tsv' of itself.
    ring = _ring(tmp_path, {"ring .tsv": "ring_.tsv", "ring-1-ring_.tsv": "ring-1-ring_.tsv"}.get(stored, "ring.tsv"))
    # The request is the drawing 'd''s.
    table = SessionResourceTable(_held({"ring-1": _descriptor(stored, ring.read_bytes())}), named_by).for_drawing("d")

    encoded = encode_canonical_request(_request(ring), table=table)

    assert _rings(encoded.payload) == ["ring-1" if shared else "conservation-blast-files-1"]
    assert ("conservation-blast-files-1" in table.resources().descriptors) is not shared


def test_equal_bytes_under_a_name_two_resources_answer_to_take_the_one_load_names_so(tmp_path: Path) -> None:
    """Review r4b M-2: 'peaks.bed~' is stored 'peaks.bed', so its copy is named like the file 'peaks.bed' whose own
    resource holds equal bytes; a file 'peaks.bed' takes the resource Web Load names 'peaks.bed'."""

    ring = _ring(tmp_path, "peaks.bed")
    content = ring.read_bytes()
    table = SessionResourceTable(_held({
        "ring-1": _descriptor("peaks.bed", content), "ring-2": _descriptor("peaks.2.bed", content),
    }), _named_by(resourceOriginalNames={"ring-1": "peaks.bed~", "ring-2": "peaks.bed"}))

    assert table.bind(_descriptor("peaks.bed", content)) == "ring-2"
    assert table.bind(_descriptor("peaks.bed~", content)) == "ring-1"


def test_a_new_file_named_like_a_python_stored_name_is_another_file(tmp_path: Path) -> None:
    """OV-4124 (N-1): the Python writer stores 'peaks.bed~' as 'peaks.bed' with its original name; Load reads the
    resource as 'peaks.bed~', so a new file 'peaks.bed' of equal bytes is another file and takes its own resource."""

    built = build_session_document(_request(_ring(tmp_path / "old", "peaks.bed~")))
    session = built.to_dict()
    (ring_id,) = _rings(session["drawings"][0]["renderRequest"])
    assert session["resources"][ring_id]["name"] == "peaks.bed"
    assert session["webFiles"]["resourceOriginalNames"][ring_id] == "peaks.bed~"
    table = SessionResourceTable(built.resources, (session,))

    encoded = encode_canonical_request(_request(_ring(tmp_path / "new", "peaks.bed")), table=table)

    assert _rings(encoded.payload) != [ring_id]


@pytest.mark.parametrize("read_name", ["dir/ring.tsv", "ring\x07.tsv", "ring.tsv~"])
def test_a_replay_keeps_its_resources_under_any_read_name_and_its_copy_name_is_no_name_of_them(
    tmp_path: Path, read_name: str,
) -> None:
    """OV-4124 (N-C, D-72): the decoder keeps the name each file was read by on the request, so a replay saved again
    keeps every resource (ID and name), also under a foreign read name with a folder or a control character; a new
    file named like the replay's copy, with equal bytes, is another file."""

    from gbdraw.session import replace_drawing_request

    built = build_session_document(_request(_ring(tmp_path / "old")))
    session = built.to_dict()
    (ring_id,) = _rings(session["drawings"][0]["renderRequest"])
    session.setdefault("webFiles", {}).setdefault("resourceOriginalNames", {})[ring_id] = read_name
    document = load_session_document(session, resources=built.resources)
    drawing_id = session["drawings"][0]["id"]

    with materialize_session(document, output_directory=tmp_path / "out") as materialized:
        replayed = replace_drawing_request(document, drawing_id, session_to_request(materialized)).document.to_dict()
        copy = materialized.resource_paths[ring_id]
        twin = tmp_path / "new" / copy.name
        twin.parent.mkdir()
        shutil.copyfile(copy, twin)

    assert replayed["resources"] == session["resources"]
    assert _rings(replayed["drawings"][0]["renderRequest"]) == [ring_id]
    added = replace_drawing_request(document, drawing_id, _request(twin)).document.to_dict()
    assert _rings(added["drawings"][0]["renderRequest"]) != [ring_id]


def test_a_decoded_request_written_anew_names_every_file_by_its_read_name(tmp_path: Path) -> None:
    """OV-4124 (N-C, one rule for every input kind): a decoded request written as a new Session gives each file the
    name it was read by, the record file (stored from its bytes) as the BLAST and FASTA files (stored from their
    paths), never the name of the copy a replay reads."""

    from gbdraw.session_migration import held_resource_names

    with materialize_session(FIXTURES / "synthetic_conservation.gbdraw-session.json.gz", output_directory=tmp_path) as m:
        request = session_to_request(m)
        written = build_session_document(request).to_dict()
    read_names = set((request.file_names or {}).values())

    drawing_id = written["drawings"][0]["id"]
    loaded = held_resource_names(written["resources"], written, drawing_id=drawing_id)
    assert {name for names in loaded.values() for name in names} == read_names
    assert "reference-a.gb" in read_names


@pytest.mark.parametrize(
    "fixture",
    [
        # Records read from their stored files (the record file's own bytes, read by its name).
        "q-frame-main-web-upload.v42.gbdraw-session.json.gz",
        # Records gbdraw encodes itself, one per file.
        "composite-circular-three-files.v44-schema8.gbdraw-session.json.gz",
    ],
)
def test_a_replay_saved_again_keeps_its_record_resources(fixture: str, tmp_path: Path) -> None:
    """OV-4124 (one rule for every input kind): a record file a replay reads from its copy is named, as every other
    file, by the name it was read by, so the replay saved again keeps the record's resource."""

    from gbdraw.session import replace_drawing_request, upgrade_session_document

    document = upgrade_session_document(FIXTURES / fixture).document
    before = {resource_id: dict(descriptor) for resource_id, descriptor in document.resources.descriptors.items()}
    for index, drawing in enumerate(document.drawings):
        with materialize_session(document, output_directory=tmp_path / str(index)) as materialized:
            request = session_to_request(materialized, drawing=drawing.id)
            document = replace_drawing_request(document, drawing.id, request, keep_result=True).document

    assert {resource_id: dict(descriptor) for resource_id, descriptor in document.resources.descriptors.items()} == before


def test_inputs_of_one_request_keep_resources_of_their_own(tmp_path: Path) -> None:
    rings = (_ring(tmp_path / "a"), _ring(tmp_path / "b"))
    table = SessionResourceTable(_held({"ring-1": _descriptor("ring.tsv", rings[0].read_bytes())}))

    encoded = encode_canonical_request(_request(*rings), table=table)

    # Equal bytes are still two inputs: the first takes the held resource and
    # the second keeps its own, as when the request is encoded alone.
    assert _rings(encoded.payload) == ["ring-1", "conservation-blast-files-2"]
    assert table.resources().descriptors["conservation-blast-files-2"]["name"] == "ring.2.tsv"
    assert _rings(encode_canonical_request(_request(*rings)).payload) == [
        "conservation-blast-files-1",
        "conservation-blast-files-2",
    ]


def test_a_web_binding_shares_a_resource_of_equal_bytes_only_under_its_name() -> None:
    table = SessionResourceTable(_held({
        "record-1-genbank": _descriptor("record-1-genbank-HmmtDNA.gbk", b"LOCUS same\n", kind="genbank"),
    }))

    assert table.bind(_descriptor("HmmtDNA.gbk", b"LOCUS same\n")) == "record-1-genbank"
    assert table.bind(_descriptor("HmmtDNA.gbk", b"LOCUS same\n"), preferred_id="genbank-1") == (
        "record-1-genbank"
    )
    assert table.bind(_descriptor("new.gb", b"LOCUS new\n")) == "resource-0001"
    assert table.resources().descriptors["resource-0001"]["name"] == "resource-0001-new.gb"
    # D-44: equal bytes under another name are another file to Web Load.
    assert table.bind(_descriptor("other.gbk", b"LOCUS same\n")) == "resource-0002"
    assert table.bind(_descriptor("other.gbk", b"LOCUS same\n")) == "resource-0002"


def test_a_web_file_binding_keeps_its_own_resource_by_id_under_any_name() -> None:
    """Review r5b B-1, B-2: a binding keeps the resource it is known to be (its binding's in the Session read, its
    own track's in a CLI run) while that resource holds equal bytes, whatever names Load gives the resource."""

    content = b"feature\tcolor\n"
    table = SessionResourceTable(_held({"ring-1": _descriptor("resource-0001-first.tsv", content)}))

    assert table.bind(_descriptor("Default colors file.tsv", content), preferred_id="ring-1") == "ring-1"
    assert table.bind(_descriptor("Default colors file.tsv", b"other\n"), preferred_id="ring-1") == "resource-0001"
    assert table.bind(_descriptor("Default colors file.tsv", content)) == "resource-0002"


@pytest.mark.parametrize(
    ("selector", "shared", "regenerated"),
    [
        ("circular", True, False),
        ("circular-2", False, False),
        # Review r9b B-1 (Web twin: the "first is generated again" case of the r7b F-1 block in
        # tests/web/session-resources.test.mjs): 'circular-2''s request is replaced first, and 'circular''s own binding
        # name still shares the resource it binds with no reference.
        ("circular", True, True),
    ],
)
def test_a_new_file_shares_a_resource_only_under_the_binding_name_of_its_own_drawing(
    tmp_path: Path, selector: str, shared: bool, regenerated: bool,
) -> None:
    """D-53 (review r6b N-2, r5b B-2): the drawing 'circular' binds its card file 'Default colors file.tsv' to
    resource-0001, stored as 'resource-0001-Default_colors_file.tsv' with no resourceOriginalNames entry; the drawing
    'circular-2' binds none. Web Load gives 'circular''s reference to resource-0001 its binding's name, and
    'circular-2''s reference the stored name without its prefix, 'Default_colors_file.tsv'. A new file of equal bytes
    named 'Default colors file.tsv' written for 'circular' shares resource-0001; written for 'circular-2' it keeps a
    resource of its own, since another drawing's binding name is not that drawing's."""

    from gbdraw.session import replace_drawing_request

    document = load_session_document(FIXTURES / "drawings-per-drawing-cards.v51.gbdraw")
    if regenerated:
        document = replace_drawing_request(document, "circular-2", _request()).document
    colors = tmp_path / "Default colors file.tsv"
    colors.write_bytes(document.resources.read("resource-0001"))
    request = _request()
    request = CircularDiagramRequest(
        records=request.records,
        options=CircularDiagramOptions(colors=ColorOptions(default_colors_file=str(colors))),
        output=request.output,
    )

    replaced = replace_drawing_request(document, selector, request).document.to_dict()

    drawings = {drawing["id"]: drawing for drawing in replaced["drawings"]}
    references = json.dumps(drawings[selector]["renderRequest"])
    added = set(replaced["resources"]) - set(document.resources.descriptors) - {"record-1-genbank"}
    if shared:
        assert '"resource-0001"' in references
        assert not added
    else:
        assert '"resource-0001"' not in references
        (own,) = added
        assert f'"{own}"' in references
    assert drawings["circular"]["webFiles"]["bindings"]["d_color"]["resourceId"] == "resource-0001"


@pytest.mark.parametrize(
    ("name", "shared"),
    [
        # Web twin: the case 'another ID, the same Load name' (review r10a S1) of the r7b F-1 block in
        # tests/web/session-resources.test.mjs.
        ("Default_colors_file.tsv", True),
        # Web twins: the cases 'the same ID, another name' (S3) and its referenced form (S8) of that block.
        ("other colors.tsv", False),
    ],
)
def test_a_file_of_equal_bytes_shares_a_resource_another_drawing_binds_only_under_its_load_name(
    tmp_path: Path, name: str, shared: bool,
) -> None:
    """Review r10a N-1: 'circular' binds resource-0001 with no reference; 'circular-2' is generated again from a file
    of equal bytes. Under the name Load gives 'circular-2''s view of resource-0001 the file shares it; under another
    name it gets a resource of its own, while 'circular' keeps its binding."""

    from gbdraw.session import replace_drawing_request

    document = load_session_document(FIXTURES / "drawings-per-drawing-cards.v51.gbdraw")
    colors = tmp_path / name
    colors.write_bytes(document.resources.read("resource-0001"))
    request = _request()
    request = CircularDiagramRequest(
        records=request.records,
        options=CircularDiagramOptions(colors=ColorOptions(default_colors_file=str(colors))),
        output=request.output,
    )

    replaced = replace_drawing_request(document, "circular-2", request).document.to_dict()

    drawings = {drawing["id"]: drawing for drawing in replaced["drawings"]}
    references = json.dumps(drawings["circular-2"]["renderRequest"])
    added = set(replaced["resources"]) - set(document.resources.descriptors) - {"record-1-genbank"}
    assert ('"resource-0001"' in references) is shared
    assert len(added) == (0 if shared else 1)
    assert drawings["circular"]["webFiles"]["bindings"]["d_color"]["resourceId"] == "resource-0001"


def test_the_python_writer_stores_the_own_names_of_record_files(tmp_path: Path) -> None:
    """Review r4a N-1: the Python writer stored the record files 'a/genome.gbk' and 'b/genome.gbk' as 'genome.gbk'
    and 'genome.2.gbk', and 'my genome.gb' as 'my_genome.gb', with no original names, so Web Load and the replay's
    input summary named them by their stored names. The Web writer stores each file's own name."""

    records = []
    for folder, name, source in (("a", "genome.gbk", GENBANK), ("b", "genome.gbk", GENBANK.parent / "MERS-CoV.gbk"),
                                 ("c", "my genome.gb", GENBANK.parent / "SARS-CoV-1.gbk")):
        (tmp_path / folder).mkdir()
        records.append(tmp_path / folder / name)
        shutil.copyfile(source, records[-1])

    session = build_session_document(drawings=[
        CircularDiagramRequest(records=(RecordInput(source=GenBankInputSource(path)),)) for path in records
    ]).to_dict()

    stored = {resource_id: descriptor["name"] for resource_id, descriptor in session["resources"].items()}
    references = [drawing["renderRequest"]["records"][0]["source"]["resourceId"] for drawing in session["drawings"]]
    assert [stored[resource_id] for resource_id in references] == ["genome.gbk", "genome.2.gbk", "my_genome.gb"]
    original = session["webFiles"]["resourceOriginalNames"]
    assert {resource_id: original[resource_id] for resource_id in references[1:]} == {
        references[1]: "genome.gbk", references[2]: "my genome.gb",
    }


def test_a_resave_drops_the_resources_nothing_names() -> None:
    built = build_session_document(_request())
    source = built.to_dict()
    orphan = _held({"orphan": _descriptor("orphan.txt", b"orphan")})
    resources = SessionResources(
        {**built.resources.descriptors, **orphan.descriptors},
        {**built.resources.sources, **orphan.sources},
    )

    document = _build_session_document_from_resolved_request(
        resolve_request(_request()),
        adjunct={"webFiles": {"resourceOriginalNames": {
            "record-1-genbank": "HmmtDNA.gbk",
            "orphan": "orphan.txt",
        }}},
        resources=resources,
    ).to_dict()

    assert document["resources"] == source["resources"]
    assert document["webFiles"]["resourceOriginalNames"] == {"record-1-genbank": "HmmtDNA.gbk"}


def test_reference_walker_reads_the_three_reference_keys_at_any_depth() -> None:
    payload = {
        "records": [
            {"source": {"kind": "genbank", "resourceId": "genbank-1"}},
            {"source": {
                "kind": "gffFasta",
                "gffResourceId": "gff-1",
                "fastaResourceId": "fasta-1",
            }},
        ],
        "diagramOptions": {
            "depthTracks": [[{"resourceId": "depth-1", "representation": "file"}, None]],
            "label": {"resource": "not-a-reference", "id": "not-a-reference"},
            "blank": {"resourceId": "  "},
        },
    }

    assert canonical_resource_ids(payload) == {"genbank-1", "gff-1", "fasta-1", "depth-1"}
    assert canonical_resource_ids(None) == set()


def test_a_request_reference_must_resolve() -> None:
    session = build_session_document(_request()).to_dict()
    session["resources"] = {}

    with pytest.raises(SessionResourceError, match="missing canonical resource.*record-1-genbank"):
        load_session_document(session)


# SHA-256 of build_session_document(request) for each fixture's decoded
# request, written by the per-request allocator before the Session resource
# table existed (3522c0bc): a table without seed resources must reproduce the
# single-request writer byte for byte. A codec change that changes a fixture's
# single-request output updates its digest here; so does a Session version
# bump (46, 47, 48, 49, 50: only the version field changed; this checked document
# is the mode-scoped Session the writer produced before drawings, so it stays at
# the last mode-scoped version, 50, when the writer moves on to 51) and a change of the packaged
# config a stored full config is completed with (the label style keys, LP-D98;
# the Linear box default, LP-D106; the Circular track narrowing leaves, PD-OI-078;
# the Circular definition show leaf, PD-OI-109; the ring colour scheme leaf, PD-OI-110;
# the italic gene label leaves; the identity colour scale leaves; the figure size leaves, #1427;
# the unused Linear leaf canvas.linear.canvas_padding, removed; the scalar axis label
# style leaves, which a stored full config or configOverrides without them reads as
# numbered; request schema 10 writing record windows and each similarity ring's comparison
# genome as a list of files, so that fixture's three rings are lists of one file each; the file
# metadata gbdraw writes, a media type by resource kind and lastModified 0, OV-2964; each file
# of the decoded request stored under the name it was read by, not its replay copy's, so only
# the resources' names moved and the replayed figure is the same, OV-4124).
_SINGLE_REQUEST_DIGESTS = {
    "synthetic_conservation.gbdraw-session.json.gz":
        "b8609d6bcba295c82161753377ec8f0b6391222acc0bbe2e0008cf7f25f72842",
    "q-frame-main-web-upload.v42.gbdraw-session.json.gz":
        "bcf15e2bdd3e791445d9f7ba4fad14852ace3faac83b636c02709e1595c27ea5",
    "composite-circular-three-files.v44-schema8.gbdraw-session.json.gz":
        "7ccc4e245e4f958c04625d72fc7171adf1779b59abffe00c8809159a7b3f7a0f",
    "feature-edits-crop-rc.v44.gbdraw-session.json.gz":
        "ac0127729710577978885b07302b32aa33f0c8f7adb314349f98d003ec4c2346",
    "selected-feature-annotations.v44.gbdraw-session.json.gz":
        "8bfc59f7dcb8c5dad4539cfbd630300023fa8d13913c62cf0af1d515d50a03ca",
}


@pytest.mark.parametrize("fixture", sorted(_SINGLE_REQUEST_DIGESTS))
def test_a_single_request_session_is_byte_identical(fixture: str, tmp_path: Path) -> None:
    with materialize_session(FIXTURES / fixture, output_directory=tmp_path) as materialized:
        request = session_to_request(materialized)
        # The checked mode-scoped Session 48, before the move to drawings.
        document = _mode_scoped_document_of_request(
            request,
            resolved=False,
            created_at=datetime(2026, 1, 2, tzinfo=timezone.utc),
        )
        # The document as the writer held it before Session files: each resource's bytes embedded.
        embedded = embedded_session(document.to_dict(), document.resources.sources)
    text = json.dumps(embedded, sort_keys=True, separators=(",", ":"))

    assert hashlib.sha256(text.encode("utf-8")).hexdigest() == _SINGLE_REQUEST_DIGESTS[fixture]


class _FixedNow(datetime):
    @classmethod
    def now(cls, tz: Any = None) -> "_FixedNow":
        return cls(2026, 1, 2, tzinfo=timezone.utc)


def _file_leaves(value: object) -> list[dict[str, Any]]:
    """Every ordinary file binding (a leaf with a ``resourceId``) under ``value``."""

    if isinstance(value, list):
        return [leaf for item in value for leaf in _file_leaves(item)]
    if not isinstance(value, dict):
        return []
    if "resourceId" in value:
        return [value]
    return [leaf for item in value.values() for leaf in _file_leaves(item)]


def test_a_cli_session_does_not_depend_on_its_inputs_file_metadata(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """OV-2964: the CLI writes the same Session bytes whatever its inputs' modification times and the
    machine's media type guesses; each file binding says of its file what its resource says."""

    from gbdraw.circular import circular_main
    import gbdraw.cli_utils.session as cli_session

    monkeypatch.setattr(cli_session, "datetime", _FixedNow)
    genbank = tmp_path / "inputs" / "record.gb"
    genbank.parent.mkdir()
    genbank.write_bytes(GENBANK.read_bytes())
    written = []
    for index, modified in enumerate((1_700_000_000, 1_800_000_000)):
        os.utime(genbank, (modified, modified))
        shutil.rmtree(tmp_path / "out", ignore_errors=True)
        session = tmp_path / f"run-{index}.gbdraw"
        circular_main([
            "--gbk", str(genbank), "-o", str(tmp_path / "out" / "fig"),
            "--session_output", str(session),
        ])
        written.append(session.read_bytes())

    assert written[0] == written[1]
    document = json.loads(read_session_text(tmp_path / "run-0.gbdraw"))
    resources = document["resources"]
    assert {(resource["type"], resource["lastModified"]) for resource in resources.values()} == {
        ("application/octet-stream", 0)
    }
    leaves = [leaf for drawing in document["drawings"] for leaf in _file_leaves(drawing.get("webFiles", {}))]
    assert leaves
    for leaf in leaves:
        assert (leaf["type"], leaf["lastModified"]) == (
            resources[leaf["resourceId"]]["type"], resources[leaf["resourceId"]]["lastModified"]
        )


@pytest.mark.parametrize(
    ("kind", "media_type"),
    [
        ("genbank", "application/octet-stream"),
        ("nucleotide-blast", "application/octet-stream"),
        ("canonical-tsv", "text/tab-separated-values"),
        ("collinearity-result", "application/json"),
        ("orthogroup-result", "application/json"),
    ],
)
def test_a_resource_gbdraw_writes_has_the_media_type_of_its_kind(kind: str, media_type: str) -> None:
    """OV-2964: a resource of a kind gbdraw makes itself has the media type the Web writers write for it,
    any input file ``application/octet-stream``, and no modification time."""

    resource = CanonicalRequestResource("resource-1", kind, "resource-1.json", content=b"{}")

    descriptor = _resource_descriptor(resource)

    assert (descriptor["type"], descriptor["lastModified"]) == (media_type, 0)
