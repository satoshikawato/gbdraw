"""Each search the CLI plans for a CLI-made Session finds its stored raw LOSAT entry.

A Session made by ``gbdraw linear ... --session_output`` keeps its command in
``cliInvocation.args`` and the raw LOSAT results of its searches in
``losatCache``. When a planner, a cache key or the search arguments change, the
stored entries no longer answer the searches the command plans, and the next
Generate searches again (OV-3667: entries stored without ``--dbsize``). This
test rebuilds each such drawing's request from its recorded arguments with the
CLI's own parser and request builder, hands the drawing's stored artifacts to
the Session planner, and fails on each planned key that has no stored entry or
whose stored entry holds other arguments.

Which keys are planned comes from the store's one lookup,
``LosatRawCache._cached_entry``; the keys and arguments come from the
planners themselves. No LOSAT binary runs: ``run_losat_search`` returns no
hits and the subprocess entry raises. The stub assumes the pinned LOSAT v0.2.0
and the Web's Wasm modules, which both take ``--dbsize``
(``losat_takes_genome_scale`` returns True). A search that misses returns no
hits, so a plan that depends on earlier hits is checked only up to the first
miss; the first miss already fails the test.

Not covered here: drawings the Web made (no ``cliInvocation``), whose searches
the Web plans from its own state; Python's Session replay draws their stored
results and plans no search.
"""

from __future__ import annotations

import sys
from collections.abc import Iterator, Mapping, Sequence
from pathlib import Path
from typing import TypedDict

import pytest

import gbdraw.comparisons.losat_runtime as losat_runtime
import gbdraw.linear as linear_cli
from gbdraw.api.request_render import PreparedDiagramRequest
from gbdraw.api.session_compat import build_session_compatible_request_diagram
from gbdraw.comparisons.losat_runtime import LosatRawCache
from gbdraw.session import (
    SessionDocument,
    SessionDrawingArtifacts,
    load_session_document,
    session_drawing_artifacts,
)
from tools import test_data
from tools.prepare_interactive_gallery_assets import EXAMPLES


pytestmark = pytest.mark.gallery

REPO_ROOT = Path(__file__).resolve().parent.parent
REFRESH_HINT = "run python tools/refresh_gallery_sessions.py to refresh the Session"
# The fields that name the two sides of a search in a raw entry: protein
# entries carry record instance keys, nucleotide entries sequence hashes.
_PAIR_FIELDS = (
    "queryRecordInstanceKey",
    "subjectRecordInstanceKey",
    "queryCanonicalHash",
    "subjectCanonicalHash",
)
# Fields that differ between two runs of the same search.
_RUN_FIELDS = frozenset({"key", "text", "runtime", "filename", "display"})


class RawEntryView(TypedDict):
    """The fields of a stored or planned raw LOSAT entry that this test reads."""

    key: str
    program: str
    args: list[str]
    fields: dict[str, str]


def _session_paths() -> list[Path]:
    """Every Gallery Session of the test-data manifest and each Session among the test inputs."""

    gallery = [
        REPO_ROOT / entry.path
        for entry in test_data.release_files()
        if entry.path.endswith(".gbdraw")
    ]
    return sorted({*gallery, *(REPO_ROOT / "tests" / "test_inputs").glob("*.gbdraw")})


def _entry_view(entry: object) -> RawEntryView:
    assert isinstance(entry, Mapping), entry
    key, program, args = entry.get("key"), entry.get("program"), entry.get("args")
    assert isinstance(key, str) and isinstance(program, str), entry
    assert isinstance(args, list) and all(isinstance(arg, str) for arg in args), entry
    return RawEntryView(
        key=key,
        program=program,
        args=list(args),
        fields={
            name: value
            for name, value in entry.items()
            if name not in _RUN_FIELDS and isinstance(value, str)
        },
    )


def _stored_entries(drawing: SessionDrawingArtifacts) -> dict[str, RawEntryView]:
    cache = drawing.fields.get("losatCache")
    entries = cache.get("entries") if isinstance(cache, Mapping) else None
    return {view["key"]: view for view in map(_entry_view, entries or ())}


def _recorded_args(drawing: SessionDrawingArtifacts) -> tuple[str, list[str]] | None:
    invocation = drawing.fields.get("cliInvocation")
    if not isinstance(invocation, Mapping) or not invocation:
        return None
    mode, args = invocation.get("mode"), invocation.get("args")
    assert isinstance(mode, str), invocation
    assert isinstance(args, list) and all(isinstance(arg, str) for arg in args), invocation
    return mode, list(args)


def _command_cwd(session_path: Path) -> Path:
    """The folder a Gallery command runs in, as the refresh runs it; else the repository root."""

    for example in EXAMPLES:
        if example.session_path.resolve() == session_path.resolve():
            return example.command_cwd
    return REPO_ROOT


def _no_search(*_args: object, **_kwargs: object) -> str:
    return ""


def _takes_genome_scale(*_args: object, **_kwargs: object) -> bool:
    return True


def _no_subprocess(*_args: object, **_kwargs: object) -> None:
    raise AssertionError("the guard must not run a LOSAT binary")


@pytest.fixture
def stubbed_losat(monkeypatch: pytest.MonkeyPatch) -> Iterator[list[str]]:
    """Stub LOSAT in every loaded gbdraw module and yield the raw keys the run looks up, in order."""

    search, takes_scale = losat_runtime.run_losat_search, losat_runtime.losat_takes_genome_scale
    for name, module in list(sys.modules.items()):
        if not name.startswith("gbdraw") or module is None:
            continue
        if getattr(module, "run_losat_search", None) is search:
            monkeypatch.setattr(module, "run_losat_search", _no_search)
        if getattr(module, "losat_takes_genome_scale", None) is takes_scale:
            monkeypatch.setattr(module, "losat_takes_genome_scale", _takes_genome_scale)
    monkeypatch.setattr(losat_runtime, "_run_losat_subprocess", _no_subprocess)

    looked_up: list[str] = []
    lookup = LosatRawCache._cached_entry

    def recording_lookup(cache: LosatRawCache, key: str) -> dict[str, object] | None:
        looked_up.append(key)
        return lookup(cache, key)

    monkeypatch.setattr(LosatRawCache, "_cached_entry", recording_lookup)
    yield looked_up


def _planned_entries(
    drawing: SessionDrawingArtifacts,
    args: Sequence[str],
    cwd: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> dict[str, RawEntryView]:
    """The raw entries the Session planner holds after planning the recorded Linear command."""

    monkeypatch.chdir(cwd)
    namespace = linear_cli._get_args(list(args))
    inputs = linear_cli._read_linear_inputs(namespace, None)
    request = linear_cli._linear_request(namespace, inputs, drawing)
    prepared = build_session_compatible_request_diagram(request, drawing)
    # A Linear request prepares one diagram, never a Circular batch.
    assert isinstance(prepared, PreparedDiagramRequest), type(prepared).__name__
    return {view["key"]: view for view in map(_entry_view, prepared.losat_cache_entries)}


def _pair(view: RawEntryView) -> tuple[str, ...]:
    return (view["program"], *(view["fields"].get(name, "") for name in _PAIR_FIELDS))


def _describe_miss(
    planned: RawEntryView | None,
    key: str,
    stored: Mapping[str, RawEntryView],
) -> str:
    if planned is None:
        return f"  key {key}: looked up, but the plan keeps no entry under it"
    same_pair = [view for view in stored.values() if _pair(view) == _pair(planned)]
    pair = ", ".join(
        f"{name}={planned['fields'][name]}" for name in _PAIR_FIELDS if name in planned["fields"]
    )
    lines = [f"  key {key} ({planned['program']}; {pair}): planned args {planned['args']}"]
    if not same_pair:
        lines.append("    no stored entry for this pair")
    for view in same_pair:
        differs = sorted(
            name
            for name in {*view["fields"], *planned["fields"]}
            if view["fields"].get(name) != planned["fields"].get(name)
        )
        lines.append(
            f"    stored key {view['key']}: args {view['args']}; other fields that differ: {differs or 'none'}"
        )
    return "\n".join(lines)


def _document(session_path: Path) -> SessionDocument:
    if not session_path.is_file():
        pytest.skip(f"{session_path.name} is missing: run python tools/test_data.py fetch")
    return load_session_document(session_path)


@pytest.mark.parametrize(
    "session_path",
    _session_paths(),
    ids=lambda path: path.relative_to(REPO_ROOT).as_posix(),
)
def test_cli_made_session_stores_every_planned_losat_search(
    session_path: Path,
    stubbed_losat: list[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    document = _document(session_path)
    checked = 0
    for drawing_entry in document.drawings:
        drawing = session_drawing_artifacts(document, drawing_entry.id)
        stored = _stored_entries(drawing)
        recorded = _recorded_args(drawing)
        if not stored or recorded is None:
            continue
        mode, args = recorded
        assert mode == "linear", (
            f"{session_path.name} drawing {drawing_entry.id}: a CLI-made {mode} drawing stores "
            f"{len(stored)} raw LOSAT entries, but `gbdraw {mode}` takes no stored entries; "
            "this guard has no planner for it"
        )
        stubbed_losat.clear()
        planned = _planned_entries(drawing, args, _command_cwd(session_path), monkeypatch)
        looked_up = list(dict.fromkeys(stubbed_losat))
        assert looked_up, (
            f"{session_path.name} drawing {drawing_entry.id}: the recorded command plans no LOSAT search, "
            f"but the drawing stores {len(stored)} raw entries; {REFRESH_HINT}"
        )
        misses = [
            key
            for key in looked_up
            if key not in stored or stored[key]["args"] != (planned[key]["args"] if key in planned else None)
        ]
        assert not misses, (
            f"{session_path.name} drawing {drawing_entry.id}: {len(misses)} of {len(looked_up)} planned "
            f"LOSAT searches have no stored raw entry with the planned arguments "
            f"({len(stored)} stored); {REFRESH_HINT}.\n"
            + "\n".join(_describe_miss(planned.get(key), key, stored) for key in misses)
        )
        checked += 1
    if not checked:
        pytest.skip(
            f"{session_path.name} has no CLI-made drawing with stored raw LOSAT entries"
        )
