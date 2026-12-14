"""Where an annotation label goes along its region when its default place conflicts (OV-845, both modes).

A label keeps its default place when nothing conflicts there. Otherwise it
takes the candidate place with the fewest conflicts, nearest the default,
the smaller one on a tie. Each mode supplies its candidates (places that keep
the label's centre over one of its own marks) and its conflict count: one
number, or counts ranked in order (Circular: the labels its letters meet, then
the other marks, then how much of its letters other labels cover, then the
region labels close beside it on its ring), compared rank by rank.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable
from typing import TypeVar

_Count = TypeVar("_Count", int, tuple[int, int, float, int])


def _clear(count: int | tuple[int, int, float, int]) -> bool:
    return count == 0 if isinstance(count, int) else not any(count)


def nearest_fewest_conflicts(default: float, candidates: Iterable[float], conflicts: Callable[[float], _Count]) -> float:
    """``default`` when it has no conflict; else the candidate with the fewest conflicts, nearest ``default``,
    the smaller on a tie. Candidates are tried nearest first, so the search stops at the first clear one."""

    best_count: _Count | None = None
    best = default
    for value in sorted({default, *candidates}, key=lambda value: (abs(value - default), value)):
        count = conflicts(value)
        if _clear(count):
            return value
        if best_count is None or count < best_count:
            best_count, best = count, value
    return best


__all__ = ["nearest_fewest_conflicts"]
