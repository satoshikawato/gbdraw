"""A GC content or GC skew track that draws nothing in a figure is left out of its Legend (OV-4259, D-112).

A record no longer than its GC window has one value in every window, so its deviation track lies flat on its
baseline and paints nothing (OV-4256). The figure's Legend then leaves out the track's rows and one INFO line says
so. When another record of the same figure draws the track (One circle, Multi-Record Canvas, a Linear figure), or
the track paints its baseline with a visible stroke, or it is drawn about a set baseline other than its one value, or
it is drawn in percent, the rows stay. The ring keeps its
place, so the figure changes only in its Legend.
"""

from __future__ import annotations

import logging
import re
from collections.abc import Callable
from xml.etree import ElementTree as ET

import numpy as np
import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.api.assembly_inputs import CircularAssemblyInputs, LinearAssemblyInputs
from gbdraw.api.config import apply_config_overrides
import gbdraw.api.diagram as diagram_module
from gbdraw.api.diagram import (
    assemble_circular_diagram_from_record,
    assemble_circular_diagram_from_records,
    assemble_linear_diagram_from_records,
)
from gbdraw.api.options import CircularMultiRecordOptions
from gbdraw.legend.row_facts import collect_legend_row_facts

SHORT = 8_500
LONG = 60_000
WINDOW = 10_000
STEP = 1_000
GC_ROWS = ("GC content", "GC skew (+)", "GC skew (-)")
CONTENT_OUT = (
    "GC content track is left out of the Legend: in each drawn record its windows have one value (or none), "
    "so it draws nothing."
)
SKEW_OUT = (
    "GC skew track is left out of the Legend: in each drawn record its windows have one value (or none), "
    "so it draws nothing."
)
_KEY = re.compile(r'data-legend-key="([^"]*)"')
_SVG = "{http://www.w3.org/2000/svg}"


def _record(record_id: str, length: int, seed: int) -> SeqRecord:
    rng = np.random.default_rng(seed)
    # Two halves of different composition, so a window shorter than the record sees GC content and skew vary.
    half = length // 2
    bases = "".join(rng.choice(list("ACGT"), size=half, p=[0.3, 0.15, 0.25, 0.3])) + "".join(
        rng.choice(list("ACGT"), size=length - half, p=[0.2, 0.35, 0.15, 0.3])
    )
    record = SeqRecord(Seq(bases), id=record_id, name=record_id, description=f"{record_id} record")
    record.annotations.update({"topology": "circular", "molecule_type": "DNA"})
    record.features = [
        SeqFeature(SimpleLocation(0, length, strand=1), type="source"),
        SeqFeature(SimpleLocation(100, 1600, strand=1), type="CDS", qualifiers={"product": ["protein"]}),
    ]
    return record


def _keys(drawing: object) -> list[str]:
    return _KEY.findall(getattr(drawing, "drawing", drawing).tostring())  # type: ignore[attr-defined]


def _gc_rows(drawing: object) -> list[str]:
    # A Linear figure writes each Legend key twice.
    return list(dict.fromkeys(key for key in _keys(drawing) if key.startswith("GC ")))


def _left_out_lines(caplog: pytest.LogCaptureFixture) -> list[str]:
    return [record.getMessage() for record in caplog.records if "left out of the Legend" in record.getMessage()]


def _circular(record: SeqRecord, window: int = WINDOW, step: int = STEP, **overrides: object) -> object:
    cfg = apply_config_overrides(None, {"canvas.show_skew": True, **overrides})
    return assemble_circular_diagram_from_record(record, CircularAssemblyInputs(cfg=cfg, window=window, step=step))


def _circular_records(records: list[SeqRecord], layout: str, legend: str = "right") -> object:
    cfg = apply_config_overrides(None, {"canvas.show_skew": True})
    return assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(cfg=cfg, window=WINDOW, step=STEP, legend=legend),
        layout=CircularMultiRecordOptions(record_layout=layout),  # type: ignore[arg-type]
    )


def test_a_record_no_longer_than_its_window_leaves_the_gc_rows_out(caplog: pytest.LogCaptureFixture) -> None:
    with caplog.at_level(logging.INFO):
        drawing = _circular(_record("short", SHORT, 1))
    assert _gc_rows(drawing) == []
    assert "CDS" in _keys(drawing)
    assert _left_out_lines(caplog) == [CONTENT_OUT, SKEW_OUT]


def test_a_window_shorter_than_the_record_keeps_the_gc_rows(caplog: pytest.LogCaptureFixture) -> None:
    with caplog.at_level(logging.INFO):
        drawing = _circular(_record("short", SHORT, 1), window=1_000, step=100)
    assert _gc_rows(drawing) == list(GC_ROWS)
    assert _left_out_lines(caplog) == []


def test_a_flat_track_with_a_visible_stroke_draws_its_baseline_and_keeps_its_row(
    caplog: pytest.LogCaptureFixture,
) -> None:
    with caplog.at_level(logging.INFO):
        drawing = _circular(
            _record("short", SHORT, 1),
            **{"objects.gc_content.stroke_color": "#000000", "objects.gc_content.stroke_width": 1.0},
        )
    assert _gc_rows(drawing) == ["GC content"]
    assert _left_out_lines(caplog) == [SKEW_OUT]


@pytest.mark.parametrize(
    ("override", "kept", "left_out"),
    [
        ({"objects.gc_skew.baseline": 0.5}, ["GC skew (+)", "GC skew (-)"], [CONTENT_OUT]),
        ({"objects.gc_skew.baseline": "auto"}, [], [CONTENT_OUT, SKEW_OUT]),
        ({"objects.gc_skew.baseline": "mean"}, [], [CONTENT_OUT, SKEW_OUT]),
        ({"objects.gc_content.baseline": 90}, ["GC content"], [SKEW_OUT]),
        ({"objects.gc_content.baseline": "auto"}, [], [CONTENT_OUT, SKEW_OUT]),
        ({"objects.gc_content.baseline": "mean"}, [], [CONTENT_OUT, SKEW_OUT]),
    ],
)
def test_a_flat_track_drawn_about_a_set_baseline_draws_its_band_and_keeps_its_rows(
    override: dict[str, object], kept: list[str], left_out: list[str], caplog: pytest.LogCaptureFixture
) -> None:
    """A set baseline other than a flat track's one value draws the whole band (its scale is the distance between
    them), so its rows stay; drawn about its mean (``auto``, ``mean``) the track lies on its baseline and draws
    nothing."""

    with caplog.at_level(logging.INFO):
        drawing = _circular(_record("short", SHORT, 1), **override)
    assert _gc_rows(drawing) == kept
    assert _left_out_lines(caplog) == left_out


def test_gc_content_in_percent_draws_its_band_and_keeps_its_row() -> None:
    drawing = _circular(_record("short", SHORT, 1), **{"objects.gc_content.mode": "percent"})
    assert _gc_rows(drawing) == ["GC content"]


def test_gc_content_in_percent_without_a_value_draws_nothing_and_leaves_its_row_out(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """A record of unknown bases only has no value in any window: in percent its band draws nothing (OV-2799), so
    its row is left out like a flat deviation track's."""

    record = _record("unknown", SHORT, 1)
    record.seq = Seq("N" * SHORT)
    with caplog.at_level(logging.INFO):
        drawing = _circular(record, window=1_000, step=100, **{"objects.gc_content.mode": "percent"})
    assert _gc_rows(drawing) == []
    assert _left_out_lines(caplog) == [CONTENT_OUT, SKEW_OUT]


def test_explicit_slots_leave_out_their_flat_gc_rows() -> None:
    cfg = apply_config_overrides(None, {"canvas.show_skew": True})
    drawing = assemble_circular_diagram_from_record(
        _record("short", SHORT, 1),
        CircularAssemblyInputs(
            cfg=cfg,
            window=WINDOW,
            step=STEP,
            circular_track_slots=[
                "features:features",
                "gc_content:dinucleotide_content@nt=GC,legend_label=GC ring",
                "gc_skew:dinucleotide_skew@nt=GC",
            ],
        ),
    )
    assert [key for key in _keys(drawing) if key.startswith("GC")] == []


def test_the_left_out_rows_are_suppressed_not_stale() -> None:
    """The Web keeps a Legend edit of a left-out row: the row facts name it as suppressed, like a switched-off
    track's."""

    facts = collect_legend_row_facts(_circular(_record("short", SHORT, 1)), result_index=0, result_name="short")
    assert not set(GC_ROWS) & set(facts["drawn"])
    assert set(GC_ROWS) <= set(facts["suppressed"])


@pytest.mark.parametrize("layout", ["one_circle", "grid"])
def test_a_figure_keeps_the_gc_rows_when_one_of_its_records_draws_them(
    layout: str, caplog: pytest.LogCaptureFixture
) -> None:
    with caplog.at_level(logging.INFO):
        drawing = _circular_records([_record("short", SHORT, 1), _record("long", LONG, 2)], layout)
    assert _gc_rows(drawing) == list(GC_ROWS)
    assert _left_out_lines(caplog) == []


def test_a_multi_record_canvas_computes_each_records_gc_frames_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """The shared Legend and each record's drawing read one set of GC frames per record."""

    calls: list[str] = []
    original = diagram_module._circular_gc_frames

    def counting(record: SeqRecord, **kwargs: object) -> object:
        calls.append(record.id)
        return original(record, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(diagram_module, "_circular_gc_frames", counting)
    _circular_records([_record("short", SHORT, 1), _record("long", LONG, 2)], "grid")
    assert calls == ["short", "long"]


def _same_record(record_id: str) -> SeqRecord:
    """A copy of the record of seed 1 under another id: its one window has the same GC content and skew."""

    record = _record("short", SHORT, 1)
    return SeqRecord(record.seq, id=record_id, name=record_id, description=f"{record_id} record",
                     features=record.features, annotations=dict(record.annotations))


def _motif_record(record_id: str, motif: str, length: int) -> SeqRecord:
    """A record repeating one motif: every window, however many, has the same GC content and skew."""

    record = SeqRecord(Seq(motif * (length // len(motif))), id=record_id, name=record_id, description=record_id)
    record.annotations.update({"topology": "circular", "molecule_type": "DNA"})
    record.features = [SeqFeature(SimpleLocation(0, len(record.seq), strand=1), type="source")]
    return record


def test_a_multi_record_canvas_whose_records_all_draw_flat_leaves_the_gc_rows_out(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """Each record of a Multi-Record Canvas draws about its own windows' mean, so one window each draws nothing."""

    with caplog.at_level(logging.INFO):
        drawing = _circular_records([_record("short1", SHORT, 1), _record("short2", SHORT + 500, 3)], "grid")
    assert _gc_rows(drawing) == []
    assert _left_out_lines(caplog) == [CONTENT_OUT, SKEW_OUT]


@pytest.mark.parametrize(
    "records",
    [
        pytest.param(lambda: [_record("short1", SHORT, 1), _record("short2", SHORT + 500, 3)], id="one-window-each"),
        pytest.param(
            lambda: [_motif_record("motif", "AGGC", LONG), _record("short", SHORT, 1)], id="flat-at-another-value"
        ),
    ],
)
def test_one_circle_keeps_the_gc_rows_when_its_flat_records_differ_from_the_circle_mean(
    records: Callable[[], list[SeqRecord]], caplog: pytest.LogCaptureFixture
) -> None:
    """On one circle every record draws about the mean and scale of all its records' windows (one shared
    baseline), so records that are each flat at different values draw bands off the baseline: the rows stay."""

    with caplog.at_level(logging.INFO):
        drawing = _circular_records(records(), "one_circle")
    assert _gc_rows(drawing) == list(GC_ROWS)
    assert _left_out_lines(caplog) == []


def test_one_circle_leaves_the_gc_rows_out_when_every_window_equals_the_circle_mean(
    caplog: pytest.LogCaptureFixture,
) -> None:
    with caplog.at_level(logging.INFO):
        drawing = _circular_records([_same_record("copy1"), _same_record("copy2")], "one_circle")
    assert _gc_rows(drawing) == []
    assert _left_out_lines(caplog) == [CONTENT_OUT, SKEW_OUT]


def _skew_fills(drawing: object, record_suffix: str) -> list[str]:
    """The fill colours of the skew paths of one record's GC skew slot (its clip path's white fill left out)."""

    root = ET.fromstring(getattr(drawing, "drawing", drawing).tostring())  # type: ignore[attr-defined]
    (slot,) = [
        group for group in root.iter(f"{_SVG}g")
        if group.get("data-gbdraw-slot-id") == "gc_skew" and group.get("id", "").endswith(f"_gc_skew{record_suffix}")
    ]
    return [str(path.get("fill")) for path in slot.iter(f"{_SVG}path") if path.get("fill") != "white"]


def test_one_circle_draws_nothing_for_a_record_whose_windows_all_hold_the_circle_mean(
    caplog: pytest.LogCaptureFixture,
) -> None:
    """The skew of ``varied`` is +1/3 then -1/3, so the circle's mean is 0, and every window of ``flat`` is 0: on the
    shared baseline ``flat`` draws nothing (PD-OI-2266), where it painted fills of no height, a faint arc. ``varied``
    draws, so the Legend keeps the rows and no INFO line is written."""

    varied = _motif_record("varied", "GGCAT", 5_000)
    varied.seq = Seq("GGCAT" * 1_000 + "GCCAT" * 1_000)
    records = [varied, _motif_record("flat", "AT", 5_000)]
    cfg = apply_config_overrides(None, {"canvas.show_skew": True})
    with caplog.at_level(logging.INFO):
        drawing = assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(cfg=cfg, window=500, step=500, legend="right"),
            layout=CircularMultiRecordOptions(record_layout="one_circle"),
        )
    assert _skew_fills(drawing, "") == ["#6dded3", "#ad72e3"]
    assert _skew_fills(drawing, "__record_2") == []
    assert _gc_rows(drawing) == list(GC_ROWS)
    assert _left_out_lines(caplog) == []


@pytest.mark.parametrize("layout", ["one_circle", "grid"])
@pytest.mark.parametrize("legend", ["right", "none"])
def test_the_info_lines_are_written_only_when_a_legend_is_drawn(
    layout: str, legend: str, caplog: pytest.LogCaptureFixture
) -> None:
    """The INFO lines say what a drawn Legend leaves out: with no Legend a figure writes none, whether its records
    share a circle or a Multi-Record Canvas, as a figure of one record does."""

    with caplog.at_level(logging.INFO):
        _circular_records([_same_record("copy1"), _same_record("copy2")], layout, legend)
    assert _left_out_lines(caplog) == ([CONTENT_OUT, SKEW_OUT] if legend == "right" else [])


def test_a_record_without_a_legend_writes_no_info_line(caplog: pytest.LogCaptureFixture) -> None:
    cfg = apply_config_overrides(None, {"canvas.show_skew": True})
    with caplog.at_level(logging.INFO):
        assemble_circular_diagram_from_record(
            _record("short", SHORT, 1), CircularAssemblyInputs(cfg=cfg, window=WINDOW, step=STEP, legend="none")
        )
    assert _left_out_lines(caplog) == []


def _linear(records: list[SeqRecord]) -> object:
    cfg = apply_config_overrides(None, {"canvas.show_gc": True, "canvas.show_skew": True})
    return assemble_linear_diagram_from_records(records, LinearAssemblyInputs(cfg=cfg, window=WINDOW, step=STEP))


def test_linear_leaves_out_the_gc_rows_of_a_flat_figure(caplog: pytest.LogCaptureFixture) -> None:
    with caplog.at_level(logging.INFO):
        drawing = _linear([_record("short", SHORT, 1)])
    assert _gc_rows(drawing) == []
    assert _left_out_lines(caplog) == [CONTENT_OUT, SKEW_OUT]


def test_linear_keeps_the_gc_rows_when_one_record_draws_them(caplog: pytest.LogCaptureFixture) -> None:
    with caplog.at_level(logging.INFO):
        drawing = _linear([_record("long", LONG, 2), _record("short", SHORT, 1)])
    assert _gc_rows(drawing) == list(GC_ROWS)
    assert _left_out_lines(caplog) == []
