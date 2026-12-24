"""The Worker's garbage collection after each reply (gbdraw/web_support/worker_heap.py).

The Diagram Worker runs ``settle_web_worker_heap()`` once a message's reply is
posted (diagram-generation-worker.js). These tests count the objects the
collector would walk and the full walks, not time: after the step, no
collection inside the next request walks the objects that were alive before
it, and a full walk comes, by CPython's rule, once the settles have frozen a
quarter of the objects the last one left, however many of them were freed.
"""

from __future__ import annotations

import gc
import weakref
from collections.abc import Callable, Iterator
from pathlib import Path

import pytest

from gbdraw.web_support import worker_heap
from gbdraw.web_support.worker_heap import WorkerHeap

PYTHON_HELPERS_PATH = (
    Path(__file__).resolve().parents[1]
    / "gbdraw"
    / "web"
    / "js"
    / "app"
    / "python-helpers.js"
)


class _Node:
    def __init__(self) -> None:
        self.other: _Node | None = None


def _cycles(count: int) -> list[_Node]:
    nodes = []
    for _ in range(count):
        a, b = _Node(), _Node()
        a.other, b.other = b, a
        nodes.append(a)
    return nodes


def _walked_by_older_collections() -> int:
    """The objects a generation 1 or 2 collection would walk now (the list get_objects returns is not one)."""

    return len(gc.get_objects(generation=1)) + len(gc.get_objects(generation=2))


@pytest.fixture
def heap() -> Iterator[WorkerHeap]:
    gc.unfreeze()
    gc.collect()
    yield WorkerHeap()
    gc.unfreeze()
    gc.collect()


@pytest.fixture
def worker_settle() -> Iterator[Callable[[], None]]:
    """The step the Worker runs after each reply, from the helpers the Worker runs."""

    source = PYTHON_HELPERS_PATH.read_text(encoding="utf-8")
    helper_source = source.split("export const PYTHON_HELPERS = `", 1)[1].rsplit(
        "\n`;", 1
    )[0]
    namespace: dict[str, object] = {}
    exec(helper_source, namespace)
    settle = namespace["settle_web_worker_heap"]
    assert callable(settle)
    gc.unfreeze()
    gc.collect()
    yield settle
    gc.unfreeze()
    gc.collect()


def test_repeated_edits_never_walk_the_state_alive_before_them(
    worker_settle: Callable[[], None],
) -> None:
    # The drawn figure's state, then edits that each replace it, as label edits do.
    state = _cycles(20_000)
    worker_settle()
    for _ in range(4):
        # What the collections inside this request walk beyond its own objects: nothing.
        assert _walked_by_older_collections() == 0
        state = _cycles(20_000)
        worker_settle()
    assert len(state) == 20_000


def test_settle_collects_the_request_garbage_and_freezes_the_survivors(
    heap: WorkerHeap,
) -> None:
    heap.settle()
    kept = _cycles(100)
    garbage = _cycles(100)
    del garbage  # a request's cyclic garbage
    heap.settle()
    assert _walked_by_older_collections() == 0
    gc.unfreeze()
    # The settle collected the request's garbage and froze only live objects.
    assert gc.collect() == 0
    assert len(kept) == 100


class _CountingGc:
    """The gc module, counting the full walks: a collection reaches frozen objects only after gc.unfreeze()."""

    def __init__(self) -> None:
        self.full_walks = 0

    def __getattr__(self, name: str) -> object:
        return getattr(gc, name)

    def unfreeze(self) -> None:
        self.full_walks += 1
        gc.unfreeze()


@pytest.fixture
def walks(monkeypatch: pytest.MonkeyPatch) -> _CountingGc:
    counting = _CountingGc()
    monkeypatch.setattr(worker_heap, "gc", counting)
    return counting


def _tracked(count: int) -> list[list[object]]:
    """Exactly ``count`` new objects the collector tracks: empty lists in one list."""

    return [[] for _ in range(count - 1)]


def test_full_walk_comes_when_the_newly_frozen_objects_reach_a_quarter(
    heap: WorkerHeap, walks: _CountingGc
) -> None:
    kept: list[object] = []
    # A tracer (coverage.py's sys.monitoring core on Python 3.14) records each code
    # object the first time it runs. Running the helpers before the first settle
    # freezes those records with the rest, so the test counts only the objects it adds.
    _tracked(2)
    _cycles(1)
    heap.settle()  # the first settle walks everything; it is not counted as a growth
    base = gc.get_freeze_count()
    # CPython's rule (Python/gc.c): no full walk while the objects added since the
    # last one are fewer than a quarter of the objects it left.
    kept.append(_tracked(base // 4 - 1))
    _cycles(100)  # cyclic garbage the settle's collect frees before it counts
    heap.settle()
    assert walks.full_walks == 0
    kept.append(_tracked(1))
    _cycles(100)  # cyclic garbage the settle's collect frees before it counts
    heap.settle()
    assert walks.full_walks == 1
    # The walk starts the count again, from the objects it left.
    base = gc.get_freeze_count()
    kept.append(_tracked(base // 4 - 1))
    _cycles(100)  # cyclic garbage the settle's collect frees before it counts
    heap.settle()
    assert walks.full_walks == 1
    kept.append(_tracked(1))
    _cycles(100)  # cyclic garbage the settle's collect frees before it counts
    heap.settle()
    assert walks.full_walks == 2


def test_the_cyclic_garbage_of_a_replaced_large_state_is_freed_by_the_quarter_rule(
    heap: WorkerHeap, walks: _CountingGc
) -> None:
    heap.settle()
    boot = gc.get_freeze_count()
    # A large figure whose state holds cycles; freezing it walks everything.
    cycles = _cycles(boot // 4)
    held = weakref.ref(cycles[0])
    state: object = (cycles, _tracked(boot))
    del cycles
    heap.settle()
    assert walks.full_walks == 1
    after_large = gc.get_freeze_count()
    # Small figures replace it, each edit freezing ``edit`` new objects. Reference
    # counting frees the large state's acyclic part, so the frozen set shrinks,
    # while its cycles stay frozen until a full walk. That walk comes once the
    # edits have frozen a quarter of what the last walk left, as CPython's own
    # counter would bring it, however much the frozen set shrank.
    edit = max(1, after_large // 40)
    expected_edits = -(-(after_large // 4) // edit)
    edits = 0
    while walks.full_walks == 1 and edits < expected_edits:
        assert held() is not None
        state = _tracked(edit)
        heap.settle()
        edits += 1
    assert (edits, walks.full_walks) == (expected_edits, 2)
    assert held() is None
    assert isinstance(state, list) and len(state) == edit - 1
