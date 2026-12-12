"""The files a Gallery tutorial gives the reader: the one resolver of its Files rows and uploads.

A tutorial names the reader's inputs twice: its ``downloads`` rows (the Files
list) and the ``upload`` actions of its replay. A download row resolves the
way the Gallery and the capture tool resolve it: a local ``href``
(``resolve_gallery_reference``), else the ``gbdraw/web/tutorial-data`` file
with the row's file name and accession; an upload resolves with the capture
tool's ``resolve_upload_file``. The Session refresh embeds these files
(``tools/refresh_gallery_sessions.py``) and
``tests/test_gallery_session_pinned_inputs.py`` checks that every Session
does.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Iterator, Mapping
from functools import cache
from pathlib import Path
from typing import TypedDict

from tools.capture_gallery_tutorial_screenshots import resolve_gallery_reference, resolve_upload_file

REPO_ROOT = Path(__file__).resolve().parents[1]
GALLERY_ROOT = REPO_ROOT / "gbdraw" / "web" / "gallery"
TUTORIAL_DATA_ROOT = REPO_ROOT / "gbdraw" / "web" / "tutorial-data"


class ReaderFile(TypedDict):
    """A file the tutorial gives the reader: where the tutorial names it, the file, and its bytes' digest."""

    named_by: str
    path: str
    sha256: str
    tutorial_data_id: str | None


class DownloadRow(TypedDict):
    """The fields of a tutorial ``downloads`` row the resolver reads; an absent text field is ``None``."""

    targetName: str
    accession: str | None
    href: str | None
    source: str | None


class UploadAction(TypedDict):
    """A tutorial ``upload`` action: the file under gbdraw/web it chooses and the button that opens the chooser."""

    type: str
    path: str
    selector: str


class ReaderTutorial(TypedDict):
    """What a tutorial gives the reader: its Files rows and the uploads of its replay, in document order."""

    downloads: list[DownloadRow]
    uploads: list[UploadAction]


class TutorialDataFile(TypedDict):
    """A ``gbdraw/web/tutorial-data`` file: its manifest id, path, digest, record accessions and pinned URL."""

    file_id: str
    relative_path: str
    sha256: str
    accessions: frozenset[str]
    pinned_request_url: str | None


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _mapping(value: object, where: str) -> Mapping[str, object]:
    if not isinstance(value, Mapping):
        raise ValueError(f"{where} must be a JSON object, not {type(value).__name__}.")
    return value


def _text(container: Mapping[str, object], key: str, where: str) -> str:
    value = container.get(key)
    if not isinstance(value, str):
        raise ValueError(f"{where}.{key} must be a string, not {type(value).__name__}.")
    return value


def _optional_text(container: Mapping[str, object], key: str, where: str) -> str | None:
    value = container.get(key)
    if value is not None and not isinstance(value, str):
        raise ValueError(f"{where}.{key} must be a string or absent, not {type(value).__name__}.")
    return value


def _list(value: object, where: str) -> list[object]:
    if not isinstance(value, list):
        raise ValueError(f"{where} must be a JSON array, not {type(value).__name__}.")
    return value


def _accessions(value: str | None) -> set[str]:
    """An accession with and without its version (``NZ_CP006932.1`` -> also ``NZ_CP006932``)."""

    text = (value or "").strip()
    return {text, text.split(".", 1)[0]} - {""}


def _tutorial_data_file(file_id: str, value: object) -> TutorialDataFile:
    where = f"tutorial-data manifest files.{file_id}"
    entry = _mapping(value, where)
    accessions: set[str] = set()
    for index, item in enumerate(_list(entry.get("records", []), f"{where}.records")):
        record = _mapping(item, f"{where}.records[{index}]")
        for key in ("id", "accession"):
            accessions |= _accessions(_optional_text(record, key, f"{where}.records[{index}]"))
    provenance = _mapping(entry.get("provenance") or {}, f"{where}.provenance")
    mirror = _mapping(provenance.get("mirrorVerification") or {}, f"{where}.provenance.mirrorVerification")
    return {
        "file_id": file_id,
        "relative_path": _text(entry, "relativePath", where),
        "sha256": _text(entry, "sha256", where),
        "accessions": frozenset(accessions),
        "pinned_request_url": _optional_text(mirror, "authoritativeRequestUrl", f"{where}.provenance.mirrorVerification"),
    }


@cache
def tutorial_data_files() -> tuple[TutorialDataFile, ...]:
    """Every file of the tutorial-data manifest, checked for the fields the resolver reads."""

    manifest = _mapping(json.loads((TUTORIAL_DATA_ROOT / "manifest.json").read_text(encoding="utf-8")), "manifest")
    files = _mapping(manifest.get("files"), "tutorial-data manifest files")
    return tuple(_tutorial_data_file(file_id, entry) for file_id, entry in files.items())


def _iter_upload_actions(value: object, where: str) -> Iterator[UploadAction]:
    if isinstance(value, Mapping):
        if value.get("type") == "upload" and "path" in value:
            yield {"type": "upload", "path": _text(value, "path", where), "selector": _text(value, "selector", where)}
        for key, item in value.items():
            yield from _iter_upload_actions(item, f"{where}.{key}")
    elif isinstance(value, list):
        for index, item in enumerate(value):
            yield from _iter_upload_actions(item, f"{where}[{index}]")


def read_reader_tutorial(value: object, where: str) -> ReaderTutorial:
    """The Files rows and uploads of a tutorial's JSON, checked for the fields the resolver reads."""

    tutorial = _mapping(value, where)
    downloads: list[DownloadRow] = []
    for index, item in enumerate(_list(tutorial.get("downloads") or [], f"{where}.downloads")):
        row_where = f"{where}.downloads[{index}]"
        row = _mapping(item, row_where)
        downloads.append(
            {
                "targetName": _text(row, "targetName", row_where),
                "accession": _optional_text(row, "accession", row_where),
                "href": _optional_text(row, "href", row_where),
                "source": _optional_text(row, "source", row_where),
            }
        )
    return {"downloads": downloads, "uploads": list(_iter_upload_actions(tutorial, where))}


def gallery_tutorial(gallery_id: str) -> ReaderTutorial:
    """The tutorial of a Gallery example, at the path ``examples.json`` gives it."""

    path = GALLERY_ROOT / "tutorials" / f"{gallery_id}.json"
    return read_reader_tutorial(json.loads(path.read_text(encoding="utf-8")), path.relative_to(REPO_ROOT).as_posix())


def tutorial_data_file(row: DownloadRow) -> TutorialDataFile | None:
    """The tutorial-data file a download row without a local ``href`` names: same file name, same accession."""

    wanted = _accessions(row["accession"])
    matches = [
        entry
        for entry in tutorial_data_files()
        if Path(entry["relative_path"]).name == row["targetName"] and wanted & entry["accessions"]
    ]
    if len(matches) > 1:
        raise ValueError(f"Download row {row['targetName']!r} names {len(matches)} tutorial-data files.")
    return matches[0] if matches else None


def reader_files(tutorial: ReaderTutorial) -> dict[str, list[ReaderFile]]:
    """The repository files a tutorial gives the reader, by the file name the reader keeps."""

    found: dict[str, list[ReaderFile]] = {}
    for index, row in enumerate(tutorial["downloads"]):
        file_id: str | None
        local = resolve_gallery_reference(row["href"] or "")
        if local is not None:
            path, file_id = local, None
        else:
            match = tutorial_data_file(row)
            if match is None:
                continue
            file_id = match["file_id"]
            path = TUTORIAL_DATA_ROOT / match["relative_path"]
            if _sha256(path.read_bytes()) != match["sha256"]:
                raise ValueError(f"{path} does not have the sha256 of tutorial-data file {file_id}.")
        found.setdefault(row["targetName"], []).append(
            {
                "named_by": f"downloads[{index}]",
                "path": path.relative_to(REPO_ROOT).as_posix(),
                "sha256": _sha256(path.read_bytes()),
                "tutorial_data_id": file_id,
            }
        )
    for action in tutorial["uploads"]:
        path = resolve_upload_file(dict(action))
        found.setdefault(path.name, []).append(
            {
                "named_by": f"upload {action['path']}",
                "path": path.relative_to(REPO_ROOT).as_posix(),
                "sha256": _sha256(path.read_bytes()),
                "tutorial_data_id": None,
            }
        )
    return found


def reader_file_bytes(tutorial: ReaderTutorial) -> dict[str, bytes]:
    """The bytes of each file a tutorial gives the reader, by its name; one name must give one file."""

    files: dict[str, bytes] = {}
    for name, offers in reader_files(tutorial).items():
        digests = {offer["sha256"] for offer in offers}
        if len(digests) != 1:
            raise ValueError(f"The tutorial gives {name!r} as {len(digests)} different files: {offers}")
        files[name] = (REPO_ROOT / offers[0]["path"]).read_bytes()
    return files
