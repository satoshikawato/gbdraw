"""The Web Worker's garbage collection between requests.

CPython's cyclic collector runs a full collection, a walk over every tracked
object, inside whatever code is running once the objects that survived into the
oldest generation since the last full collection reach a quarter of the objects
that collection left. In the Diagram Worker those are the loaded modules and the
drawn figure's state (about 0.7 million objects for a 409-label Circular figure,
0.77 million for a 4,713-label Linear one), so that walk takes hundreds of
milliseconds inside the request a label edit waits for.

After each reply the Worker calls ``WorkerHeap.settle``: it collects the
objects made since the last settle and freezes the survivors, so the collections
inside the next request walk only that request's own objects. The full walk
runs by CPython's own rule, with the objects each settle newly freezes in place
of those promoted into the oldest generation, but after a reply, where no
request waits for it. Frozen objects that reference counting frees are freed as
before, and do not lower the count; only cyclic garbage waits for the full
walk, as it does without freezing.
"""

from __future__ import annotations

import gc

# CPython (Python/gc.c) skips a full collection while long_lived_pending, the
# objects promoted into the oldest generation since the last full collection,
# is below long_lived_total / 4, the objects that collection left. Here the
# pending count is the objects the settles froze since the last full walk.
_FULL_COLLECTION_GROWTH_DIVISOR = 4


class WorkerHeap:
    """When the Worker last walked all of its objects, and the settle step."""

    __slots__ = ("_frozen_after_full", "_frozen_since_full")

    def __init__(self) -> None:
        # None until the first settle, which walks everything: nothing is frozen yet.
        self._frozen_after_full: int | None = None
        # Objects the settles froze since the last full walk. Only grows: frees
        # by reference counting do not lower it, as in CPython's counter.
        self._frozen_since_full = 0

    def settle(self) -> None:
        """Collect the objects made since the last settle and freeze the survivors.

        The Worker calls it after it has posted a reply, never inside a request.
        """
        gc.collect()
        base = self._frozen_after_full
        if base is None:
            gc.freeze()
        else:
            # What gc.freeze() moves: get_objects lists every object outside the
            # frozen set but its own list, and nothing is freed before the freeze.
            # It walks only those objects, not the frozen set.
            self._frozen_since_full += len(gc.get_objects())
            gc.freeze()
            if self._frozen_since_full < base // _FULL_COLLECTION_GROWTH_DIVISOR:
                return
            gc.unfreeze()
            gc.collect()
            gc.freeze()
        self._frozen_after_full = gc.get_freeze_count()
        self._frozen_since_full = 0
