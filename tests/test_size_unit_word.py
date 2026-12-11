"""Font sizes and stroke widths are SVG px; every message and help line that gives one names the unit with the word of
its one owner, ``SVG_SIZE_UNIT`` (OV-4125, Owner confirmation of 2026-12-12 on PD-OI-097)."""

from __future__ import annotations

import argparse
import re
from collections.abc import Callable

import pytest

from gbdraw import circular, linear
from gbdraw.core.figure_length import SVG_SIZE_UNIT
from gbdraw.labels.fit import (
    LabelCapacityRecord,
    LabelFit,
    LabelFitRecord,
    LabelFitReport,
    format_label_fit_report,
    label_capacity_sentence,
)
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
