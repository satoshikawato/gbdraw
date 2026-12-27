"""GC content and GC skew count only the known bases A, C, G and T (OV-2799).

N and the other IUPAC codes are unknown bases. A window's content is the share of G and C among its known bases and
its skew their difference over their sum; a window with no known base has no value, so its tracks break there (they
lie on the baseline), and the deviation baseline and scale read only the windows with a value. A record of unknown
bases only draws no GC track.
"""

from __future__ import annotations

import math
import random
import re
import warnings
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.gc import calculate_gc_percent, gc_content_percent_df
from gbdraw.analysis.skew import deviation_spread, skew_df
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.options import CircularDiagramOptions, LinearDiagramOptions
from gbdraw.api.request_render import plan_request
from gbdraw.api.requests import CircularDiagramRequest, InMemoryRecordSource, LinearDiagramRequest, RecordInput
from gbdraw.io.regions import RegionSpec, crop_record_to_region
from gbdraw.layout.record_coordinates import RecordDisplayTransform
from gbdraw.layout.scalar_axis import band_samples, deviation_samples
from gbdraw.svg.circular_tracks import CircularTrackPlace, circular_series_line
from gbdraw.svg.linear_tracks import LinearTrackFrame, linear_series_path_desc

WINDOW = 1_000
STEP = 100
# Bases 3,000 .. 5,999 are unknown: the windows centred on 3,500 .. 5,500 read no known base.
GAP = (3_000, 6_000)
_POINT = re.compile(r"[ML](-?[\d.e+-]+)[ ,](-?[\d.e+-]+)")
_ARC_RADIUS = re.compile(r"A ([\d.]+),")


def _known(length: int, seed: int) -> str:
    rng = random.Random(seed)
    # GC-rich and AT-rich stretches, so the content and the skew vary along the record.
    return "".join(rng.choice("GGGCCA" if (i // 700) % 2 else "AATTGC") for i in range(length))


def _gapped_sequence(unknown: str = "N") -> str:
    return _known(GAP[0], 1) + unknown * (GAP[1] - GAP[0]) + _known(10_000 - GAP[1], 2)


def _record(sequence: str, topology: str = "circular") -> SeqRecord:
    return SeqRecord(Seq(sequence), id="gap", annotations={"topology": topology, "molecule_type": "DNA"})


def _expected(
    sequence: str, *, circular: bool, pair: str = "GC", first_base: int = 0, length: int | None = None
) -> pd.DataFrame:
    """Content and skew of each sample's window, counted base by base over the known bases (A, C, G, T; U as T), as
    the track reference states them. The drawn bases are ``length`` bases of ``sequence`` from ``first_base`` (a
    region of it; by default the whole of it): a window reads the bases beyond them from ``sequence``, and only the
    ends of ``sequence`` wrap (circular) or clip (linear)."""

    letters = set(pair.replace("U", "T"))  # A pair of one letter counts that letter once.
    first, second = pair.replace("U", "T")
    rows = {}
    size = len(sequence)
    for p in range(0, size if length is None else length, STEP):
        indices = range(first_base + p - WINDOW // 2, first_base + p - WINDOW // 2 + WINDOW)
        bases = "".join(sequence[i % size] for i in indices if circular or 0 <= i < size).upper().replace("U", "T")
        n1, n2 = bases.count(first), bases.count(second)
        paired = sum(bases.count(letter) for letter in letters)
        known = sum(bases.count(base) for base in "ACGT")
        content = math.nan if known == 0 else paired / known
        skew = math.nan if known == 0 else 0.0 if paired == 0 else (n1 - n2) / paired
        rows[p] = (content, skew)
    return pd.DataFrame.from_dict(rows, orient="index", columns=[f"{pair} content", f"{pair} skew"])


@pytest.mark.parametrize("topology", ["circular", "linear"])
@pytest.mark.parametrize("unknown", ["N", "n", "RYKMSWBDHV", "-"])
def test_a_window_counts_only_its_known_bases(topology: str, unknown: str) -> None:
    sequence = _known(GAP[0], 1) + (unknown * 3_000)[: GAP[1] - GAP[0]] + _known(10_000 - GAP[1], 2).lower()
    frame = skew_df(_record(sequence, topology), WINDOW, STEP, "GC", circular=topology == "circular")
    expected = _expected(sequence, circular=topology == "circular")

    pd.testing.assert_frame_equal(frame, expected, check_exact=False, rtol=1e-12)
    no_value = frame.index[frame["GC content"].isna()]
    assert list(no_value) == list(range(3_500, 5_501, STEP))
    assert frame.loc[no_value].isna().all().all()


@pytest.mark.parametrize("topology", ["circular", "linear"])
@pytest.mark.parametrize("pair", ["GC", "CG", "AT", "TA", "AU", "gc"])
def test_content_and_skew_of_each_pair_match_the_base_by_base_count(topology: str, pair: str) -> None:
    # Soft-masked bases, U and unknown codes in one record; each pair follows the same formulas, and a reversed pair
    # reverses the skew and keeps the content.
    sequence = _gapped_sequence().replace("T", "U", 400).lower()[:6_000] + _known(4_000, 5).replace("T", "U")
    circular = topology == "circular"
    frame = skew_df(_record(sequence, topology), WINDOW, STEP, pair, circular=circular)
    expected = _expected(sequence, circular=circular, pair=pair.upper())
    expected.columns = frame.columns

    pd.testing.assert_frame_equal(frame, expected, check_exact=False, rtol=1e-12)
    if pair in ("GC", "AT"):
        reversed_frame = skew_df(_record(sequence, topology), WINDOW, STEP, pair[::-1], circular=circular)
        np.testing.assert_allclose(reversed_frame.iloc[:, 0], frame.iloc[:, 0], rtol=1e-12)
        np.testing.assert_allclose(reversed_frame.iloc[:, 1], -frame.iloc[:, 1], rtol=1e-12)


@pytest.mark.parametrize("topology", ["circular", "linear"])
@pytest.mark.parametrize("pair", ["GG", "AA", "TU", "UT"])
def test_a_pair_of_one_letter_counts_that_letter_once(topology: str, pair: str) -> None:
    # 40 % G, 60 % A, with T for some A and U for some of those: a one-letter pair's content is that letter's share
    # of the known bases (at most 1) and its skew is 0.
    sequence = ("GGGGAAAAAA" * 1_000).replace("A", "T", 2_000).replace("T", "U", 1_000)
    circular = topology == "circular"
    frame = skew_df(_record(sequence, topology), WINDOW, STEP, pair, circular=circular)
    expected = _expected(sequence, circular=circular, pair=pair)

    pd.testing.assert_frame_equal(frame, expected, check_exact=False, rtol=1e-12)
    assert frame[f"{pair} content"].between(0.0, 1.0).all()
    assert (frame[f"{pair} skew"] == 0.0).all()


def test_a_linear_region_reads_the_bases_beyond_its_ends_from_its_record() -> None:
    # Bases 5,001-10,000 of G x 5,000, C x 5,000, A x 5,000: the first windows read G before the region, so they
    # are not clipped at the region's start; only the record's own ends clip.
    sequence = "G" * 5_000 + "C" * 5_000 + "A" * 5_000
    region = crop_record_to_region(
        _record(sequence, "linear"), RegionSpec("gap:5001-10000", None, "gap", None, 5_001, 10_000, False), circular=False
    )
    frame = skew_df(region, WINDOW, STEP, "GC", circular=False)
    expected = _expected(sequence, circular=False, first_base=5_000, length=5_000)

    pd.testing.assert_frame_equal(frame, expected, check_exact=False, rtol=1e-12)
    assert (frame.loc[0, "GC content"], frame.loc[0, "GC skew"]) == (1.0, 0.0)
    assert frame.loc[4_900, "GC content"] == pytest.approx(0.6)


def test_a_window_of_known_bases_without_g_or_c_has_skew_zero() -> None:
    frame = skew_df(_record("AT" * 2_000 + "N" * 2_000), WINDOW, STEP, "GC", circular=False)

    assert frame.loc[1_000, "GC content"] == 0.0
    assert frame.loc[1_000, "GC skew"] == 0.0
    assert math.isnan(frame.loc[5_000, "GC skew"])


def _transform(length: int) -> RecordDisplayTransform:
    return RecordDisplayTransform(length, 1, 1, None, True)


# GC content closes its line at the record's end; GC skew closes it in its path.
_CLOSES = {"GC content": True, "GC skew": False}


def _linear_desc(frame, column: str, record_len: int) -> str:
    samples = deviation_samples(
        frame[column], closes_at_record_end=_CLOSES[column], spread=deviation_spread(frame[column])
    )
    assert samples is not None
    return linear_series_path_desc(samples, LinearTrackFrame(0.0, 0.0, record_len, 1_000.0, 100.0))


@pytest.mark.parametrize("column", ["GC content", "GC skew"])
def test_the_circular_deviation_scale_reads_only_windows_with_a_value(column: str) -> None:
    # The windows without a value are set here, so the drawing is checked apart from the counting.
    frame = skew_df(_record(_known(10_000, 3)), WINDOW, STEP, "GC", circular=True)
    frame.loc[3_500:5_500] = np.nan
    valued = frame[column].notna()

    def line(df):
        samples = deviation_samples(
            df[column], closes_at_record_end=_CLOSES[column], spread=deviation_spread(df[column])
        )
        assert samples is not None
        return circular_series_line(samples, CircularTrackPlace(100.0, 10_000, 20.0, 1.0, _transform(10_000)))

    gapped = line(frame)
    alone = line(frame[valued])
    radii = dict(zip(gapped.positions, gapped.radii))
    # The windows with a value draw as if the windows without one were not there; those lie on the baseline.
    np.testing.assert_allclose([radii[p] for p in alone.positions], alone.radii, rtol=1e-12)
    assert all(radii[float(p)] == 100.0 for p in frame.index[~valued])
    assert max(abs(r - 100.0) for r in gapped.radii) == pytest.approx(10.0)


def _line_points(desc: str) -> np.ndarray:
    return np.array([(float(x), float(y)) for x, y in _POINT.findall(desc)])


@pytest.mark.parametrize("track", ["content", "skew"])
def test_the_linear_deviation_path_lies_on_its_baseline_where_windows_have_no_value(track: str) -> None:
    frame = skew_df(_record(_gapped_sequence(), "linear"), WINDOW, STEP, "GC", circular=False)
    desc = _linear_desc(frame, f"GC {track}", 10_000)
    points = _line_points(desc)[1:]  # After the move to the baseline start.

    # x is a tenth of the position: the windows centred on 3,500 .. 5,500 have no value.
    inside = (points[:, 0] >= 350.0) & (points[:, 0] <= 550.0)
    assert inside.any()
    assert np.all(points[inside, 1] == 0.0)
    assert np.abs(points[:, 1]).max() == pytest.approx(50.0, abs=1e-3)


def test_a_record_of_unknown_bases_only_draws_no_gc_track() -> None:
    record = _record("N" * 5_000)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        frame = skew_df(record, WINDOW, STEP, "GC", circular=True)
        assert frame.isna().all().all() and len(frame) == 50
        for column in ("GC content", "GC skew"):
            # No samples: neither drawer writes a path (``test_a_diagram_of_unknown_bases_only_draws_no_gc_track``).
            spread = deviation_spread(frame[column])
            assert spread is None
            assert deviation_samples(frame[column], closes_at_record_end=_CLOSES[column], spread=spread) is None
        percent = gc_content_percent_df(frame, dinucleotide="GC")
        assert percent.empty
        assert band_samples(percent, "value_normalized", closes_at_record_end=True) is None


def test_the_percent_track_draws_a_window_without_value_on_its_axis_minimum() -> None:
    frame = skew_df(_record(_gapped_sequence()), WINDOW, STEP, "GC", circular=True)
    percent = gc_content_percent_df(frame, dinucleotide="GC", min_percent=20.0, max_percent=80.0)
    no_value = frame["GC content"].isna()

    assert percent["percent"][no_value].isna().all()
    assert (percent["value_normalized"][no_value] == 0.0).all()
    assert percent["value_normalized"][~no_value].between(0.0, 1.0).all()


@pytest.mark.parametrize(
    ("sequence", "expected"),
    [("GCNN", 100.0), ("gcatRYNN", 50.0), ("NNNN", 0.0), ("GCAUUUN", 33.33), ("GAT" * 3, 33.33)],
)
def test_the_record_gc_percent_reads_its_known_bases(sequence: str, expected: float) -> None:
    assert calculate_gc_percent(Seq(sequence)) == expected


@pytest.mark.parametrize("pair", ["GC", "AT"])
def test_the_circular_definition_line_counts_g_and_c_whatever_pair_the_tracks_use(pair: str) -> None:
    # 40 % G and C (soft-masked and N included); the definition line is drawn through the whole writer.
    record = _record(("GGcCAAtTaA" * 1_000) + "N" * 500)
    request = CircularDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(record)),),
        options=CircularDiagramOptions(dinucleotide=pair, window=WINDOW, step=STEP),
    )
    root = ET.fromstring(plan_request(request).build().tostring())
    texts = ["".join(node.itertext()) for node in root.iter() if node.tag.endswith("text")]

    assert [text for text in texts if text.endswith("% GC")] == ["40.0% GC"]


def _drawn_tracks(mode: str, record: SeqRecord) -> dict[str, list[str]]:
    config = apply_config_overrides(None, {"canvas.show_gc": True, "canvas.show_skew": True})
    request_type, options_type = (
        (CircularDiagramRequest, CircularDiagramOptions) if mode == "circular"
        else (LinearDiagramRequest, LinearDiagramOptions)
    )
    request = request_type(
        records=(RecordInput(InMemoryRecordSource(record)),),
        options=options_type(config=config, window=WINDOW, step=STEP),
    )
    result = plan_request(request).build()
    root = ET.fromstring((result.drawing if hasattr(result, "drawing") else result).tostring())
    tracks: dict[str, list[str]] = {}
    for group in root.iter():
        # Found by the slot tag both modes write on every GC group (OV-3012, OV-3084).
        renderer = group.get("data-gbdraw-slot-renderer") or ""
        track = {"dinucleotide_content": "GC content", "dinucleotide_skew": "GC skew"}.get(renderer)
        if track is not None:
            tracks[track] = [node.get("d", "") for node in group.iter() if node.tag.endswith("path")]
    return tracks


def test_a_circular_diagram_draws_the_gap_on_the_baseline_circle() -> None:
    tracks = _drawn_tracks("circular", _record(_gapped_sequence()))
    assert set(tracks) == {"GC content", "GC skew"}
    for track, descs in tracks.items():
        desc = max(descs, key=lambda d: len(_POINT.findall(d)))
        baseline = float(_ARC_RADIUS.findall(desc)[-1])
        points = _line_points(desc)
        heights = np.hypot(points[:, 0], points[:, 1])
        positions = (np.arctan2(points[:, 0], -points[:, 1]) % (2.0 * math.pi)) / (2.0 * math.pi) * 10_000
        inside = (positions > 3_500) & (positions < 5_500)
        assert inside.any(), track
        np.testing.assert_allclose(heights[inside], baseline, atol=0.01, err_msg=track)


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_diagram_of_unknown_bases_only_draws_no_gc_track(mode: str) -> None:
    # The whole writer: the series builders, the drawers and their path writers.
    tracks = _drawn_tracks(mode, _record("N" * 5_000, mode))
    assert set(tracks) == {"GC content", "GC skew"}
    assert all(not any(_POINT.findall(d) for d in descs) for descs in tracks.values()), tracks
