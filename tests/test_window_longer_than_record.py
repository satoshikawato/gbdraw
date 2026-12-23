"""A record shorter than its GC window reads the whole record once in every window (OV-4256).

On one circle every record takes the circle's window (``circle_sliding_window``), and on a Linear drawing the longest
record's, so a short record there can be shorter than its window. Its windows read the whole record, each base once:
a circular record's windows no longer wrap round it and read bases twice, and a linear record's no longer stop at
one end only. The record then draws one value, a constant arc, instead of the small differences of overlapping
windows that its deviation scale stretched into full-height spikes.
"""

from __future__ import annotations

import re

import numpy as np
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.skew import deviation_scale, deviation_spread, skew_df
from gbdraw.analysis.windows import sliding_windows
from gbdraw.layout.record_coordinates import RecordDisplayTransform
from gbdraw.layout.scalar_axis import deviation_samples
from gbdraw.svg.circular_tracks import CircularTrackPlace, circular_series_line
from gbdraw.svg.linear_tracks import LinearTrackFrame, linear_series_path_desc

LENGTH = 8_500
WINDOW = 10_000
STEP = 1_000


def _record(topology: str) -> SeqRecord:
    rng = np.random.default_rng(4256)
    bases = "".join(rng.choice(list("ACGT"), size=LENGTH, p=[0.3, 0.15, 0.25, 0.3]))
    return SeqRecord(Seq(bases), id="short", annotations={"topology": topology, "molecule_type": "DNA"})


@pytest.mark.parametrize("topology", ["circular", "linear"])
@pytest.mark.parametrize("window", [WINDOW, LENGTH], ids=["longer", "equal"])
def test_every_window_of_a_record_no_longer_than_it_reads_the_whole_record_once(topology: str, window: int) -> None:
    windows = sliding_windows(_record(topology), window, STEP, circular=topology == "circular")
    assert windows.starts.tolist() == [0] * len(windows.samples)
    assert windows.ends.tolist() == [LENGTH] * len(windows.samples)


@pytest.mark.parametrize("topology", ["circular", "linear"])
def test_a_record_shorter_than_its_window_has_one_skew_and_content(topology: str) -> None:
    record = _record(topology)
    frame = skew_df(record, WINDOW, STEP, "GC", circular=topology == "circular")
    sequence = str(record.seq)
    g, c = sequence.count("G"), sequence.count("C")
    assert frame["GC skew"].to_numpy() == pytest.approx([(g - c) / (g + c)] * len(frame))
    assert frame["GC content"].to_numpy() == pytest.approx([(g + c) / LENGTH] * len(frame))


def test_a_window_shorter_than_the_record_is_unchanged() -> None:
    windows = sliding_windows(_record("linear"), LENGTH - 1, STEP, circular=False)
    half = (LENGTH - 1) // 2
    assert windows.starts.tolist() == [max(0, s - half) for s in range(0, LENGTH, STEP)]
    assert windows.ends.tolist() == [min(LENGTH, s - half + LENGTH - 1) for s in range(0, LENGTH, STEP)]


# A step of 300 gives 29 windows of one GC content, whose mean differs from it in the last bit.
_FINE_STEP = 300
_POINT = re.compile(r"[ML](-?[\d.e+-]+)[ ,](-?[\d.e+-]+)")


@pytest.mark.parametrize("column", ["GC content", "GC skew"])
@pytest.mark.parametrize("topology", ["circular", "linear"])
def test_a_series_of_one_value_draws_on_its_baseline(topology: str, column: str) -> None:
    """A record shorter than its window has one value; its deviation from the mean is rounding only, so it draws
    on the baseline, not stretched to the band's edge (OV-4256)."""

    frame = skew_df(_record(topology), WINDOW, _FINE_STEP, "GC", circular=topology == "circular")
    assert frame[column].nunique() == 1
    scale = deviation_scale(deviation_spread(frame[column]))
    assert scale is not None and scale.max_diff == 0.0
    samples = deviation_samples(
        frame[column], closes_at_record_end=column == "GC content", spread=deviation_spread(frame[column])
    )
    assert samples is not None
    transform = RecordDisplayTransform(LENGTH, 1, 1, None, True)
    line = circular_series_line(samples, CircularTrackPlace(100.0, LENGTH, 20.0, 1.0, transform))
    assert line is not None and np.all(line.radii == 100.0)
    desc = linear_series_path_desc(samples, LinearTrackFrame(0.0, 0.0, LENGTH, 1_000.0, 100.0))
    assert np.all(np.array([float(y) for _x, y in _POINT.findall(desc)]) == 0.0)
