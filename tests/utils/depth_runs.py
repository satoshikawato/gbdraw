"""Depth coverage in tests: a reference's runs as one value per position, and such values as runs."""

from __future__ import annotations

import numpy as np

from gbdraw.analysis.depth import DepthArray, DepthRuns


def dense(runs: DepthRuns) -> DepthArray:
    """The value of every position from 1 to the last one the runs cover (0 where none does)."""

    out = np.zeros(runs.end, dtype=runs.values.dtype)
    runs.read(0, out)
    return out


def per_base_runs(values: DepthArray) -> DepthRuns:
    """One run holding ``values`` for positions 1 to ``values.size``."""

    size = int(values.size)
    return DepthRuns(np.array([0]), np.array([size]), np.array([0, size]), values)
