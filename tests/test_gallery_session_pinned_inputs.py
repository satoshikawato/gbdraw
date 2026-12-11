"""Every Gallery Session draws from the files its tutorial gives the reader (OV-4190, OV-4193).

A tutorial names the reader's inputs in its ``downloads`` rows (the Files list)
and the ``upload`` actions of its replay; ``tools/gallery_reader_files.py``
resolves them. Where a Session embeds an input (a record file, a color table,
a label or qualifier table, any resource) under the name of a file the
tutorial gives, the two must agree; otherwise the Gallery figure and a
reader's own run come from different inputs. A file resource must be that
file byte for byte. A table the request stores as canonical TSV (the codec's
``encode_canonical_table``) is the reader's file as gbdraw reads a table
(``read_literal_table``) under the stored table's columns, then encoded.

Tutorials that offer the same tutorial-data file are hand-written copies of
one row: they must offer it from the same source (``source`` and ``href``),
and an ``href`` to a tutorial-data file names its pinned revision.
"""

from __future__ import annotations

import hashlib
import io
import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any, TypedDict

import pytest

from gbdraw.io.table_text import read_literal_table
from gbdraw.session_container import read_session_container
from gbdraw.session_request_codec import encode_canonical_table
from tools.capture_gallery_tutorial_screenshots import resolve_gallery_reference
from tools.gallery_reader_files import (
    GALLERY_ROOT,
    REPO_ROOT,
    ReaderFile,
    gallery_tutorial,
    reader_files,
    tutorial_data_file,
)


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


EXAMPLES = [
    example
    for example in json.loads((GALLERY_ROOT / "examples.json").read_text(encoding="utf-8"))
    if example.get("session") and example.get("tutorial")
]


class SessionInput(TypedDict):
    """One resource a Session embeds: its kind and its bytes."""

    resource_id: str
    kind: str
    data: bytes


def session_inputs(session_path: Path) -> dict[str, list[SessionInput]]:
    """Every resource of a Session, by the name it was uploaded or read as."""

    container = read_session_container(session_path)
    document = container.document
    original_names = document["webFiles"]["resourceOriginalNames"]
    found: dict[str, list[SessionInput]] = {}
    for resource_id, name in sorted(original_names.items()):
        with container.resource(resource_id).open_bytes() as stream:
            data = stream.read()
        found.setdefault(name, []).append(
            {"resource_id": resource_id, "kind": document["resources"][resource_id]["kind"], "data": data}
        )
    return found


def _as_session_stores(reader: ReaderFile, stored: SessionInput) -> bytes:
    """The reader's file as the Session would store it: its bytes, or a canonical table of them."""

    data = (REPO_ROOT / reader["path"]).read_bytes()
    if stored["kind"] != "canonical-tsv":
        return data
    columns = stored["data"].decode("utf-8").split("\n", 1)[0].split("\t")
    frame = read_literal_table(io.StringIO(data.decode("utf-8")), names=columns, label=reader["path"])
    return encode_canonical_table(frame).encode("utf-8")


@pytest.mark.parametrize("example", EXAMPLES, ids=[example["id"] for example in EXAMPLES])
def test_gallery_session_inputs_are_the_files_its_tutorial_gives(example: Mapping[str, Any]) -> None:
    offered = reader_files(gallery_tutorial(example["id"]))
    stored = session_inputs(GALLERY_ROOT / example["session"])

    mismatches = [
        f"{name} ({item['resource_id']}, {item['kind']}): Session sha256 {_sha256(item['data'])[:12]} "
        f"!= {reader['path']} ({reader['named_by']}) {reader['sha256'][:12]}"
        for name, items in stored.items()
        for item in items
        for reader in offered.get(name, [])
        if _as_session_stores(reader, item) != item["data"]
    ]
    assert mismatches == []


def test_tutorials_offer_each_tutorial_data_record_from_one_source() -> None:
    rows: dict[str, list[tuple[str, dict[str, object]]]] = {}
    for example in EXAMPLES:
        tutorial = gallery_tutorial(example["id"])
        for row in tutorial.get("downloads") or []:
            if resolve_gallery_reference(str(row.get("href") or "")) is not None:
                continue
            match = tutorial_data_file(row)
            if match is None:
                continue
            file_id, entry = match
            href = row.get("href")
            if href:
                pinned = entry["provenance"].get("mirrorVerification", {}).get("authoritativeRequestUrl")
                assert href == pinned, (example["id"], file_id, href, pinned)
            source = {key: row.get(key) for key in ("source", "href")}
            rows.setdefault(file_id, []).append((example["id"], source))

    differing = {
        file_id: offers
        for file_id, offers in rows.items()
        if len({json.dumps(source, sort_keys=True) for _, source in offers}) > 1
    }
    assert differing == {}
