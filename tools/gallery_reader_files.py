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
from typing import Any, TypedDict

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


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


@cache
def tutorial_data_manifest() -> Mapping[str, Any]:
    return json.loads((TUTORIAL_DATA_ROOT / "manifest.json").read_text(encoding="utf-8"))


def gallery_tutorial(gallery_id: str) -> Mapping[str, Any]:
    """The tutorial of a Gallery example, at the path ``examples.json`` gives it."""

    return json.loads((GALLERY_ROOT / "tutorials" / f"{gallery_id}.json").read_text(encoding="utf-8"))


def _accessions(value: object) -> set[str]:
    """An accession with and without its version (``NZ_CP006932.1`` -> also ``NZ_CP006932``)."""

    text = str(value or "").strip()
    return {text, text.split(".", 1)[0]} - {""}


def tutorial_data_file(row: Mapping[str, Any]) -> tuple[str, Mapping[str, Any]] | None:
    """The tutorial-data file a download row without a local ``href`` names: same file name, same accession."""

    wanted = _accessions(row.get("accession"))
    matches = [
        (file_id, entry)
        for file_id, entry in tutorial_data_manifest()["files"].items()
        if Path(entry["relativePath"]).name == row.get("targetName")
        and wanted
        & {
            accession
            for record in entry.get("records", [])
            for key in ("id", "accession")
            for accession in _accessions(record.get(key))
        }
    ]
    if len(matches) > 1:
        raise ValueError(f"Download row {row.get('targetName')!r} names {len(matches)} tutorial-data files.")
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
            match = tutorial_data_file(row)
            if match is None:
                continue
            file_id, entry = match
            path = TUTORIAL_DATA_ROOT / entry["relativePath"]
            if _sha256(path.read_bytes()) != entry["sha256"]:
                raise ValueError(f"{path} does not have the sha256 of tutorial-data file {file_id}.")
        found.setdefault(name, []).append(
            {
                "named_by": f"downloads[{index}]",
                "path": path.relative_to(REPO_ROOT).as_posix(),
                "sha256": _sha256(path.read_bytes()),
                "tutorial_data_id": file_id,
            }
        )
    for action in _iter_upload_actions(tutorial):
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


def reader_file_bytes(tutorial: Mapping[str, Any]) -> dict[str, bytes]:
    """The bytes of each file a tutorial gives the reader, by its name; one name must give one file."""

    files: dict[str, bytes] = {}
    for name, offers in reader_files(tutorial).items():
        digests = {offer["sha256"] for offer in offers}
        if len(digests) != 1:
            raise ValueError(f"The tutorial gives {name!r} as {len(digests)} different files: {offers}")
        files[name] = (REPO_ROOT / offers[0]["path"]).read_bytes()
    return files
