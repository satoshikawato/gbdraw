"""Every Gallery Session draws from the record files its tutorial gives the reader (OV-4190).

A tutorial names the reader's inputs twice: its ``downloads`` rows (the Files
list) and the ``upload`` actions of its replay. Where either names a file the
repository holds, the Session's record file of that name must be that file,
byte for byte; otherwise the Gallery figure and a reader's own run come from
different inputs. A download row resolves the way the Gallery and the capture
tool resolve it: a local ``href`` (``resolve_gallery_reference``), else the
``gbdraw/web/tutorial-data`` file with the row's file name and accession; an
upload resolves with the capture tool's ``resolve_upload_file``.

Tutorials that offer the same tutorial-data file are hand-written copies of
one row: they must offer it from the same source (``source`` and ``href``),
and an ``href`` to a tutorial-data file names its pinned revision.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Iterator, Mapping
from pathlib import Path
from typing import Any, TypedDict

import pytest

from gbdraw.session_container import read_session_container
from gbdraw.session_request_codec import describe_record_source_files
from tools.capture_gallery_tutorial_screenshots import resolve_gallery_reference, resolve_upload_file

REPO_ROOT = Path(__file__).resolve().parents[1]
GALLERY_ROOT = REPO_ROOT / "gbdraw" / "web" / "gallery"
TUTORIAL_DATA_ROOT = REPO_ROOT / "gbdraw" / "web" / "tutorial-data"


class ReaderFile(TypedDict):
    """A file the tutorial gives the reader: where the tutorial names it, and its bytes' digest."""

    named_by: str
    path: str
    sha256: str
    tutorial_data_id: str | None


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


EXAMPLES = [
    example
    for example in _load_json(GALLERY_ROOT / "examples.json")
    if example.get("session") and example.get("tutorial")
]
MANIFEST = _load_json(TUTORIAL_DATA_ROOT / "manifest.json")


def _accessions(value: object) -> set[str]:
    """An accession with and without its version (``NZ_CP006932.1`` -> also ``NZ_CP006932``)."""

    text = str(value or "").strip()
    return {text, text.split(".", 1)[0]} - {""}


def _tutorial_data_file(row: Mapping[str, Any]) -> tuple[str, Mapping[str, Any]] | None:
    """The tutorial-data file a download row without a local ``href`` names: same file name, same accession."""

    wanted = _accessions(row.get("accession"))
    matches = [
        (file_id, entry)
        for file_id, entry in MANIFEST["files"].items()
        if Path(entry["relativePath"]).name == row.get("targetName")
        and wanted
        & {
            accession
            for record in entry.get("records", [])
            for key in ("id", "accession")
            for accession in _accessions(record.get(key))
        }
    ]
    assert len(matches) <= 1, (row, [file_id for file_id, _ in matches])
    return matches[0] if matches else None


def _iter_upload_actions(value: object) -> Iterator[Mapping[str, Any]]:
    if isinstance(value, Mapping):
        if value.get("type") == "upload" and "path" in value:
            yield value
        for item in value.values():
            yield from _iter_upload_actions(item)
    elif isinstance(value, list):
        for item in value:
            yield from _iter_upload_actions(item)


def reader_files(tutorial: Mapping[str, Any]) -> dict[str, list[ReaderFile]]:
    """The repository files a tutorial gives the reader, by the file name the reader keeps."""

    found: dict[str, list[ReaderFile]] = {}
    for index, row in enumerate(tutorial.get("downloads") or []):
        name = str(row.get("targetName") or "")
        local = resolve_gallery_reference(str(row.get("href") or ""))
        if local is not None:
            path, file_id = local, None
        else:
            match = _tutorial_data_file(row)
            if match is None:
                continue
            file_id, entry = match
            path = TUTORIAL_DATA_ROOT / entry["relativePath"]
            assert _sha256(path.read_bytes()) == entry["sha256"], file_id
        found.setdefault(name, []).append(
            {
                "named_by": f"downloads[{index}]",
                "path": path.relative_to(REPO_ROOT).as_posix(),
                "sha256": _sha256(path.read_bytes()),
                "tutorial_data_id": file_id,
            }
        )
    for action in _iter_upload_actions(tutorial):
        path = resolve_upload_file(action)
        found.setdefault(path.name, []).append(
            {
                "named_by": f"upload {action['path']}",
                "path": path.relative_to(REPO_ROOT).as_posix(),
                "sha256": _sha256(path.read_bytes()),
                "tutorial_data_id": None,
            }
        )
    return found


def session_record_files(session_path: Path) -> dict[str, str]:
    """The sha256 of each record file of a Session, by the name it was uploaded as.

    Record files are the resources the drawings' records read, through the
    source fields ``describe_record_source_files`` owns.
    """

    container = read_session_container(session_path)
    document = container.document
    source_fields = describe_record_source_files()
    original_names = document["webFiles"]["resourceOriginalNames"]
    resource_ids: set[str] = set()
    for drawing in document["drawings"]:
        request = drawing["renderRequest"]
        if request is None:  # a drawing never generated reads no file
            continue
        for record in request["records"]:
            source = record["source"]
            resource_ids.update(source[file["field"]] for file in source_fields[source["kind"]])
    digests: dict[str, str] = {}
    for resource_id in sorted(resource_ids):
        with container.resource(resource_id).open_bytes() as stream:
            digests[original_names[resource_id]] = _sha256(stream.read())
    return digests


@pytest.mark.parametrize("example", EXAMPLES, ids=[example["id"] for example in EXAMPLES])
def test_gallery_session_records_are_the_files_its_tutorial_gives(example: Mapping[str, Any]) -> None:
    tutorial = _load_json(GALLERY_ROOT / example["tutorial"])
    offered = reader_files(tutorial)
    records = session_record_files(GALLERY_ROOT / example["session"])

    mismatches = [
        f"{name}: Session sha256 {digest[:12]} != {reader['path']} ({reader['named_by']}) {reader['sha256'][:12]}"
        for name, digest in records.items()
        for reader in offered.get(name, [])
        if reader["sha256"] != digest
    ]
    assert mismatches == []


def test_tutorials_offer_each_tutorial_data_record_from_one_source() -> None:
    rows: dict[str, list[tuple[str, dict[str, object]]]] = {}
    for example in EXAMPLES:
        tutorial = _load_json(GALLERY_ROOT / example["tutorial"])
        for row in tutorial.get("downloads") or []:
            if resolve_gallery_reference(str(row.get("href") or "")) is not None:
                continue
            match = _tutorial_data_file(row)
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
