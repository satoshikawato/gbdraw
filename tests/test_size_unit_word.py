"""Font sizes and stroke widths are SVG px; every message and help line that gives one names the unit with the word of
its one owner, ``SVG_SIZE_UNIT`` (OV-4125, Owner confirmation of 2026-12-12 on PD-OI-097)."""

from __future__ import annotations

import argparse
import re
from collections.abc import Callable

import pytest

from gbdraw import circular, linear
from gbdraw.cli_utils import common
from gbdraw.core.figure_length import SVG_SIZE_UNIT
from gbdraw.exceptions import ValidationError
from gbdraw.labels.fit import (
    LabelCapacityRecord,
    LabelFit,
    LabelFitRecord,
    LabelFitReport,
    format_label_fit_report,
    label_capacity_sentence,
)
from gbdraw.layout import linear_multi_record
from gbdraw.web_support.label_fit import (
    CENTER_RESERVED_RADIUS_PATH,
    DEFINITION_FONT_PATH,
    FONT_SIZE_PATHS,
    SPACING_PATH,
    _SETTING_NAMES,
)

_SIZE_OPTION = re.compile(r"(?:font_size|stroke_width)$")
_UNIT = re.compile(rf"\b{SVG_SIZE_UNIT}\b")
_POINT = re.compile(r"\bpt\b")


def test_the_size_unit_is_the_svg_px() -> None:
    assert SVG_SIZE_UNIT == "px"


@pytest.mark.parametrize(
    ("parser", "least"),
    [(circular._circular_parser, 11), (linear._linear_parser, 13)],
    ids=["circular", "linear"],
)
def test_every_font_size_and_stroke_width_help_names_the_size_unit(
    parser: Callable[[], argparse.ArgumentParser], least: int
) -> None:
    actions = [action for action in parser()._actions if _SIZE_OPTION.search(action.dest)]
    assert len(actions) >= least, [action.dest for action in actions]
    for action in actions:
        assert action.help is not None, action.dest
        assert _UNIT.search(action.help), (action.dest, action.help)
        assert not _POINT.search(action.help), (action.dest, action.help)


def _first_line(*records: LabelFitRecord) -> str:
    return format_label_fit_report(LabelFitReport(records=records, rows=(), drawn=True)).splitlines()[0]


@pytest.mark.parametrize(
    "line",
    [
        # One record.
        _first_line(LabelFitRecord("A", "circular_outer", 3, 14.0, LabelFit(1, 0))),
        # Several records, one kind.
        _first_line(
            LabelFitRecord("A", "circular_outer", 3, 14.0, LabelFit(1, 0)),
            LabelFitRecord("B", "circular_outer", 3, 14.0, LabelFit(1, 0)),
        ),
        # Several records, mixed kinds.
        _first_line(
            LabelFitRecord("A", "circular_outer", 3, 14.0, LabelFit(1, 0)),
            LabelFitRecord("A", "circular_inner", 3, 14.0, LabelFit(1, 0)),
        ),
        label_capacity_sentence(
            "A", "circular_outer", LabelCapacityRecord(label_count=3, font_size=14.0, ratio=2.0, remedies=()), placed=False
        ),
    ],
    ids=["one-record", "records-one-kind", "records-mixed-kinds", "capacity"],
)
def test_every_label_fit_sentence_names_the_size_unit(line: str) -> None:
    assert f"at 14 {SVG_SIZE_UNIT}" in line, line
    assert not _POINT.search(line), line


def test_the_web_rows_name_the_size_unit_of_each_size_setting() -> None:
    for path in (*FONT_SIZE_PATHS, DEFINITION_FONT_PATH, SPACING_PATH, CENTER_RESERVED_RADIUS_PATH):
        assert _SETTING_NAMES[path][1] == SVG_SIZE_UNIT, path


# The figure length options list the units a figure length takes (``FIGURE_LENGTH_UNITS``), px among them: a different
# value from the unit word of a size.
_FIGURE_LENGTH_OPTIONS = {"figure_width", "figure_height"}


@pytest.mark.parametrize("parser", [circular._circular_parser, linear._linear_parser], ids=["circular", "linear"])
def test_every_help_line_that_says_px_takes_the_word_from_its_owner(
    parser: Callable[[], argparse.ArgumentParser], monkeypatch: pytest.MonkeyPatch
) -> None:
    # With the owner's word swapped, no help line still writes px by hand.
    for module in (circular, linear, common):
        monkeypatch.setattr(module, "SVG_SIZE_UNIT", "zz")
    written = [
        (action.dest, action.help)
        for action in parser()._actions
        if action.help and action.dest not in _FIGURE_LENGTH_OPTIONS and re.search(r"\bpx\b", action.help)
    ]
    assert written == []


def test_the_canvas_padding_refusal_takes_the_word_from_its_owner(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(common, "SVG_SIZE_UNIT", "zz")
    with pytest.raises(argparse.ArgumentTypeError, match=r"expected four zz numbers"):
        common.argparse_canvas_padding("1,2")


@pytest.mark.parametrize("record_gap_px", (None, 5.0))
def test_the_linear_record_gap_refusal_takes_the_word_from_its_owner(
    monkeypatch: pytest.MonkeyPatch, record_gap_px: float | None
) -> None:
    """The Auto gap refusal and the set gap refusal name the gap and the gap that fits in the owner's word."""
    monkeypatch.setattr(linear_multi_record, "SVG_SIZE_UNIT", "zz", raising=False)
    measurements = tuple(
        linear_multi_record.LinearRecordMeasurement(
            index, linear_multi_record.RecordKey(f"key-{index}"), 10, left_inset=0.0, right_inset=inset
        )
        for index, inset in enumerate((45.0, 0.0, 0.0))
    )
    with pytest.raises(ValidationError) as refused:
        linear_multi_record.solve_linear_horizontal_layout(
            measurements, (0, 0, 0), available_width=50.0, record_gap_px=record_gap_px
        )
    message = str(refused.value)
    assert "record gap smaller than 5 zz" in message, message
    assert re.search(r"\d px\b", message) is None, message
