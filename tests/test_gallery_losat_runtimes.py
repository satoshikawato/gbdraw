"""Each stored LOSAT result of a Gallery Session was made by the LOSAT this gbdraw ships.

A Session a declared command builds stores the results of the managed LOSAT
the command ran: its runtime record names the managed LOSAT and the version of
the packaged release lock (``read_release_lock``). Every other Gallery Session
was saved from the Web app, whose results the refresh searches again with the
LOSAT the Web app ships: the publication bridge's ``stale-losat`` selection
(``madeByShippedLosat``), which the refresh runs through
``_losat_results_to_search``, selects none of them. A LOSAT update that the
Gallery has not been refreshed for fails here, whether or not it changes a key
(``tests/test_gallery_losat_raw_keys.py`` compares keys and arguments only).
"""

from __future__ import annotations

import tempfile
from collections.abc import Mapping
from pathlib import Path

import pytest

from gbdraw.losat_setup import read_release_lock
from gbdraw.session import load_session_document, session_drawing_artifacts
from tools import test_data
from tools.refresh_gallery_sessions import (
    SESSION_ROOT,
    _cli_env,
    _declared_session_example,
    _losat_results_to_search,
)


pytestmark = pytest.mark.gallery

REPO_ROOT = Path(__file__).resolve().parent.parent
REFRESH_HINT = "run python tools/refresh_gallery_sessions.py to refresh the Session"


def _gallery_session_paths() -> list[Path]:
    return sorted(
        REPO_ROOT / entry.path
        for entry in test_data.release_files()
        if entry.path.endswith(".gbdraw") and (REPO_ROOT / entry.path).parent == SESSION_ROOT
    )


def _describe(entry: Mapping[str, object]) -> str:
    return f"  {entry.get('filename') or entry.get('key')}: runtime {entry.get('runtime')}"


@pytest.mark.parametrize("session_path", _gallery_session_paths(), ids=lambda path: path.name)
def test_every_gallery_losat_result_was_made_by_the_shipped_losat(session_path: Path) -> None:
    if not session_path.is_file():
        pytest.skip(f"{session_path.name} is missing: run python tools/test_data.py fetch")
    document = load_session_document(session_path)
    declared = _declared_session_example(session_path) is not None
    managed = {"kind": "losat", "source": "managed", "version": read_release_lock()["version"]}
    for drawing_entry in document.drawings:
        cache = session_drawing_artifacts(document, drawing_entry.id).fields.get("losatCache")
        entries = [entry for entry in (cache or {}).get("entries") or () if isinstance(entry, Mapping)]
        if not entries:
            continue
        if declared:
            other = [
                entry
                for entry in entries
                if not isinstance(entry.get("runtime"), Mapping)
                or any(entry["runtime"].get(field) != value for field, value in managed.items())
            ]
            made_by = f"the managed LOSAT {managed['version']} its declared command runs"
        else:
            with tempfile.TemporaryDirectory(prefix="gbdraw-losat-runtimes-") as directory:
                other = _losat_results_to_search({"losatCache": {"entries": entries}}, Path(directory), env=_cli_env())
            made_by = "the LOSAT the Web app ships"
        assert not other, (
            f"{session_path.name} drawing {drawing_entry.id}: {len(other)} of {len(entries)} stored LOSAT "
            f"results were not made by {made_by}; {REFRESH_HINT}.\n"
            + "\n".join(map(_describe, other))
        )
