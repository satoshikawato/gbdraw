"""The order-preserving packer of Circular horizontal labels (CP-D04, CP-D05) and the counts it reads."""

from __future__ import annotations

import copy
import functools
import json
import math
import warnings
from collections.abc import Mapping, Sequence
from pathlib import Path
from types import MappingProxyType
from typing import cast

import pytest
from Bio import SeqIO

import gbdraw.api.diagram as diagram_module
import gbdraw.diagrams.circular.assemble as assemble_module
import gbdraw.labels.circular_packer as packer_module
import gbdraw.labels.fit as fit_module
from gbdraw.api import (
    CircularDiagramOptions,
    CircularDiagramRequest,
    InMemoryRecordSource,
    RecordInput,
    RenderOutputRequest,
)
from gbdraw.circular import circular_main
from gbdraw.exceptions import LabelLeadersCrossWarning, LabelsDoNotFitError
from gbdraw.config.models import GbdrawConfig
from gbdraw.config.toml import load_config_toml
from gbdraw.layout.figure_size import BaseLengthFit
from gbdraw.layout.spatial import Aabb
from gbdraw.session import build_session_document
from gbdraw.session_io import materialize_embedded_file
from tests.utils.session_drawing_view import drawing_view
from tests.utils.render_stage_equivalence import EquivalenceHarness
from tests.utils.session_files import embedded_session
from gbdraw.web_support.request_render import render_canonical_web_request
import gbdraw.labels.circular as circular_module
import gbdraw.labels.circular_repair as repair_module
from gbdraw.labels.circular import (
    DrawnLabelPass,
    _count_label_overlaps,
    _packer_side_rules,
    calculate_coordinates,
    PlacedCircularLabels,
    circular_label_defects,
    circular_label_fits,
)
from gbdraw.labels.circular_fit import CircularLabelLayout
from gbdraw.labels.circular_capacity import PACKABLE_RATIO, LabelArc, circular_label_capacity, sides_packable
from gbdraw.labels.circular_packer import PACKER_LOOKS, PackerLook, SideRules, pack_side
from gbdraw.labels.circular_repair import (
    MAX_DEFECTS,
    record_defects,
    repair_circular_labels,
    too_close_on_one_line,
)
from gbdraw.labels.circular_leaders import leader_crossing_count, leader_polyline
from gbdraw.labels.circular_types import CircularLabel, PackerSkip
from gbdraw.labels.fit import Polyline, crossing_pairs, iter_crossing_pairs, polylines_cross

TEST_INPUTS = Path(__file__).parent / "test_inputs"


def _box_label(start_x: float, start_y: float, width: float, **extra: float | bool) -> CircularLabel:
    """An outer label at 3 o'clock (middle baseline) whose text box runs from ``start_x`` to ``start_x + width``."""

    label = {
        "middle": 250.0,
        "start_x": start_x,
        "start_y": start_y,
        "width_px": width,
        "height_px": 10.0,
        "is_inner": False,
        **extra,
    }
    return cast(CircularLabel, label)


# ---- OV-730: the min-gap overlap count pads its broad phase by the largest pair gap ----------------------


def test_min_gap_overlap_count_finds_a_pair_wider_than_any_single_label_gap() -> None:
    """Labels 1 and 3 (not list neighbours) are 8 px apart; their pair gap is 9.2 px (5 px spacing + 4.2 px).

    Each label alone needs at most 5 px, so a broad phase padded by the single-label gap puts the two boxes in
    different grid cells and never tests the pair (OV-730). The pair-correct pad finds it.
    """

    spaced = {"_enforce_spacing_px": True, "_spacing_px": 5.0}
    labels = [
        _box_label(1000.0, 1000.0, 10.0, **spaced),
        _box_label(57.0, 0.0, 50.0, min_outer_start_radius_px=10.0),
        _box_label(2000.0, 1000.0, 10.0, **spaced),
        _box_label(115.0, 0.0, 50.0, **spaced),
    ]
    assert _count_label_overlaps(labels, 1000, use_min_gap=True) == 1


# ---- the fit check's crossing test, stopping at the first pair --------------------------------------------


REPAIR_FIXTURES = ("c_tobacco_both_f14", "o_lambda_f14", "o_n4_default", "o_plasmid37_f14")


def _external_repair_labels(name: str) -> list[CircularLabel]:
    """The horizontal external labels of a repair fixture (a final layout as ``prepare_label_list`` gives it)."""

    data = json.loads((TEST_INPUTS / "label_repair" / f"{name}.json").read_text())
    return [label for label in data["labels"] if not label.get("is_embedded")]


@pytest.mark.parametrize("name", REPAIR_FIXTURES)
def test_iter_crossing_pairs_yields_every_crossing_pair_in_index_order(name: str) -> None:
    polylines = [leader_polyline(label) for label in _external_repair_labels(name)]
    every_pair = [
        (left, right)
        for left in range(len(polylines))
        for right in range(left + 1, len(polylines))
        if polylines_cross(polylines[left], polylines[right])
    ]
    assert every_pair
    assert list(iter_crossing_pairs(polylines)) == every_pair == crossing_pairs(polylines)


@pytest.mark.parametrize("name", REPAIR_FIXTURES)
def test_leader_crossing_count_stops_at_its_limit(
    name: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    labels = _external_repair_labels(name)
    calls = 0
    original = fit_module.polylines_cross

    def counting(first: Polyline, second: Polyline) -> bool:
        nonlocal calls
        calls += 1
        return original(first, second)

    monkeypatch.setattr(fit_module, "polylines_cross", counting)
    total = leader_crossing_count(labels)
    every_call, calls = calls, 0
    assert leader_crossing_count(labels, limit=1) == 1
    assert calls < every_call
    assert leader_crossing_count(labels, limit=total + 1) == total
    assert leader_crossing_count(labels, limit=0) == 0

    # Without one label of each crossing pair, nothing crosses.
    polylines = [leader_polyline(label) for label in labels]
    dropped = {right for _left, right in crossing_pairs(polylines)}
    kept = [label for index, label in enumerate(labels) if index not in dropped]
    assert leader_crossing_count(kept) == leader_crossing_count(kept, limit=1) == 0


# ---- the packer on one side (fixtures: outer labels as `rearrange_labels_fc` receives them) ---------------


PACKER_FIXTURES = TEST_INPUTS / "label_packer"
# The three records need look 1: none packs with every label on its genome half. P1 14 px's fewest crossings: 7.
PACKINGS = ["p1_f13", "tobacco_f12", "p1_f14"]


def _packer_fixture(name: str, every: int = 1) -> tuple[list[CircularLabel], int, LabelArc, float]:
    """The fixture's labels (every ``every``-th in genome order), genome length, ellipse and spacing."""

    data = json.loads((PACKER_FIXTURES / f"{name}.json").read_text())
    labels = sorted(data["labels"], key=lambda label: float(label["middle"]))[::every]
    return labels, int(data["total_length"]), LabelArc(*data["arc"]), float(data["spacing_px"])


def _outer_rules(total_length: int, spacing: float, max_crossings: int = MAX_DEFECTS) -> SideRules:
    """The placement's packer rules for the outer side, as `prepare_label_list` passes them."""

    return _packer_side_rules(total_length, spacing, is_outer=True, max_crossings=max_crossings)


def _off_their_half(labels: list[CircularLabel], total_length: int) -> list[str]:
    """The labels whose anchor is not on their feature's genome half (first half right of the axis)."""

    return [
        str(label["label_text"])
        for label in labels
        if (float(label["start_x"]) > 0) != (float(label["middle"]) < total_length / 2)
    ]


@functools.cache
def _shared_packing(name: str, look: PackerLook) -> list[CircularLabel] | None:
    labels, total_length, arc, spacing = _packer_fixture(name)
    return pack_side(labels, arc, look, _outer_rules(total_length, spacing))


def _clockwise(label: CircularLabel) -> float:
    """The angle of a label's anchor, clockwise from 12 o'clock."""

    return math.atan2(float(label["start_x"]), -float(label["start_y"])) % (2 * math.pi)


@pytest.mark.circular
@pytest.mark.parametrize("name", PACKINGS)
def test_a_packed_side_keeps_genome_order_and_its_boxes_apart(name: str) -> None:
    """Cyclic genome order kept; no overlap by the fit check (with its own box margins, ``LABEL_FIT_*_MARGIN_PX``).

    The gaps the packer keeps are tested below: a row gap between rows and ``LINE_GAP_EM`` on one text line."""

    labels, total_length, _arc, _spacing = _packer_fixture(name)
    before = copy.deepcopy(labels)
    packed = _shared_packing(name, "pole")
    assert labels == before  # the input is not changed
    assert packed is not None and len(packed) == len(labels)
    assert [label["middle"] for label in packed] == sorted(label["middle"] for label in labels)
    angles = [_clockwise(label) for label in packed]
    assert sum(1 for k in range(len(angles)) if angles[k] < angles[k - 1]) <= 1  # one turn, no label out of order
    (fit,) = circular_label_fits(packed, total_length).values()
    assert fit.overlap_pairs == 0
    assert fit.crossing_pairs == leader_crossing_count(packed) == (7 if name == "p1_f14" else 0)


@pytest.mark.circular
@pytest.mark.parametrize(
    ("name", "passing"),
    [
        ("p1_f13", ["SimB", "SimA", "ImcB", "ImcA"]),
        ("tobacco_f12", [
            "tRNA-His", "photosystem II protein D1", "photosystem II protein T", "photosystem II protein N",
            "photosystem II protein H",
        ]),
    ],
)
def test_look_1_moves_only_whole_end_runs_across_a_pole(name: str, passing: list[str]) -> None:
    """Look 1 first moves whole runs at the ends of a genome half; the labels right of the axis stay one run."""

    labels, total_length, arc, spacing = _packer_fixture(name)
    assert pack_side(labels, arc, "half", _outer_rules(total_length, spacing)) is None
    packed = _shared_packing(name, "pole")
    assert packed is not None
    right = [float(label["start_x"]) > 0 for label in packed]
    assert sum(1 for k in range(len(right)) if right[k] != right[k - 1]) == 2
    assert _off_their_half(packed, total_length) == passing


@pytest.mark.circular
@pytest.mark.parametrize("name", PACKINGS)
def test_look_2_keeps_every_label_on_its_genome_half(name: str) -> None:
    """Look 2 on every other label of the dense records: packed, nothing crosses, no label passes a pole."""

    labels, total_length, arc, spacing = _packer_fixture(name, every=2)
    packed = pack_side(labels, arc, "half", _outer_rules(total_length, spacing, 0))
    assert packed is not None and len(packed) == len(labels)
    assert _off_their_half(packed, total_length) == []
    (fit,) = circular_label_fits(packed, total_length).values()
    assert (fit.overlap_pairs, fit.crossing_pairs) == (0, 0)


def _same_line_gaps(labels: list[CircularLabel], total_length: int) -> list[tuple[float, int, int]]:
    """Per pair of labels whose boxes overlap vertically (one text line): the side gap of their boxes in px, indices."""

    boxes = [
        (circular_module._label_x_bounds(label, 0.0), circular_module._label_y_bounds(label, total_length, 0.0))
        for label in labels
    ]
    gaps: list[tuple[float, int, int]] = []
    for i, (first_x, first_y) in enumerate(boxes):
        for j in range(i + 1, len(boxes)):
            second_x, second_y = boxes[j]
            if min(first_y[1], second_y[1]) > max(first_y[0], second_y[0]):
                gap = max(second_x[0] - first_x[1], first_x[0] - second_x[1])
                gaps.append((gap, i, j))
    return gaps


@pytest.mark.circular
@pytest.mark.parametrize(("name", "look"), [("p1_f13", "pole"), ("tobacco_f12", "pole"), ("p1_f13", "half")])
def test_packed_labels_on_one_text_line_keep_a_readable_gap(name: str, look: PackerLook) -> None:
    """Two packed labels on one line, on one side or on both sides of 12 or 6 o'clock, stay ``LINE_GAP_EM`` apart.

    With a 1 px side gap, "Bor-like outer membrane protein" and "head protein" read as one phrase (OV-2036).
    """

    labels, total_length, arc, spacing = _packer_fixture(name, every=1 if look == "pole" else 2)
    packed = pack_side(labels, arc, look, _outer_rules(total_length, spacing, 0 if look == "half" else MAX_DEFECTS))
    assert packed is not None
    gaps = _same_line_gaps(packed, total_length)
    font_size = float(labels[0]["font_size"])
    assert {float(label["font_size"]) for label in labels} == {font_size}
    # Labels share lines on one side, and across the vertical axis at a pole.
    assert any((float(packed[i]["start_x"]) > 0) != (float(packed[j]["start_x"]) > 0) for _gap, i, j in gaps)
    gap, i, j = min(gaps)
    assert gap >= packer_module.LINE_GAP_EM * font_size - 1e-6, (gap, packed[i]["label_text"], packed[j]["label_text"])


@pytest.mark.circular
def test_the_run_splits_are_the_splits_whose_both_sides_fit() -> None:
    """The prefix tables of ``_HalfLook.states`` give the splits a check of every split by ``excess`` gives."""

    labels, total_length, arc, spacing = _packer_fixture("p1_f13")
    items = [packer_module._item(label, arc, _outer_rules(total_length, spacing)) for label in labels]
    line_gap = packer_module.line_gap_px(item.label for item in items)
    look = packer_module._HalfLook(items, arc, total_length, line_gap)
    ring = packer_module._Ring(_outer_rules(total_length, spacing).arc_point(arc), 0.1, line_gap)
    shifts = [shift for shift in range(-packer_module.MAX_RUN_SHIFT, packer_module.MAX_RUN_SHIFT + 1) if look.valid(shift)]
    every_split: list[tuple[int, int]] = []
    for top in shifts:
        bottom = next((bottom for bottom in sorted(shifts, key=abs) if look.excess(ring, top, bottom) <= 0), None)
        if bottom is not None:
            every_split.append((top, bottom))
    every_split.sort(key=lambda state: abs(state[0]) + abs(state[1]))
    assert look.states(ring) == every_split and every_split


def test_the_packers_point_on_the_ellipse_is_the_placements_and_the_packer_inverts_it() -> None:
    """The packer's anchor at an angle is today's start point (``calculate_coordinates``) at that angle less 90
    degrees; its two inverses, the side limits and a label's target, give angles whose points are where they say."""

    labels, total_length, arc, spacing = _packer_fixture("p1_f13")
    rules = _outer_rules(total_length, spacing)
    point = rules.arc_point(arc)
    for degrees in (-90.0, -30.0, 0.0, 45.0, 90.0, 180.0, 250.0):
        today = calculate_coordinates(arc.center_x, 0, arc.x_radius, arc.y_radius, degrees, 0.0, total_length)
        assert point(math.radians(degrees + 90.0)) == pytest.approx(today, abs=1e-9)
    line_gap = 14.0
    (right_low, right_high), (left_low, left_high) = packer_module._side_limits(arc, line_gap)
    for psi, x in ((right_low, 7.0), (right_high, 7.0), (left_low, -7.0), (left_high, -7.0)):
        assert point(psi)[0] == pytest.approx(x, abs=1e-9)
    for label in labels:
        x, y = point(packer_module._item(label, arc, rules).target)
        feature_x, feature_y = float(label["feature_middle_x"]), float(label["feature_middle_y"])
        assert x * feature_y - y * feature_x == pytest.approx(0.0, abs=1e-6) and x * feature_x + y * feature_y > 0


@pytest.mark.circular
@pytest.mark.parametrize("name", PACKINGS)
def test_a_side_over_the_packable_ratio_has_no_packing(name: str) -> None:
    """``PACKABLE_RATIO`` is a lower bound: on the fixture's ellipse shrunk until its labels need just over the room,
    no look packs, so skipping the packer there (``sides_packable``) loses no placement."""

    labels, total_length, arc, spacing = _packer_fixture(name)
    font_size = float(labels[0]["font_size"])

    def shrunk(scale: float) -> tuple[LabelArc, float]:
        smaller = LabelArc(arc.x_radius * scale, arc.y_radius * scale, arc.center_x)
        (capacity,) = circular_label_capacity(
            labels, (), outer_arc=smaller, inner_arc=smaller, outer_offsets=(1.0, 1.0), font_size=font_size
        )
        assert sides_packable([capacity]) == (capacity.record.ratio <= PACKABLE_RATIO)
        return smaller, capacity.record.ratio

    low, high = 0.3, 1.0  # the ratio falls as the ellipse grows
    for _ in range(30):
        middle = 0.5 * (low + high)
        low, high = (middle, high) if shrunk(middle)[1] > PACKABLE_RATIO else (low, middle)
    smaller, ratio = shrunk(low)
    assert PACKABLE_RATIO < ratio < PACKABLE_RATIO + 1e-3
    rules = _outer_rules(total_length, spacing)
    assert [pack_side(labels, smaller, look, rules) for look in PACKER_LOOKS] == [None, None]


def test_the_packer_is_deterministic() -> None:
    labels, total_length, arc, spacing = _packer_fixture("tobacco_f12")
    first = pack_side(labels, arc, "pole", _outer_rules(total_length, spacing, 0))
    second = pack_side(labels, arc, "pole", _outer_rules(total_length, spacing, 0))
    assert first is not None and first == second == _shared_packing("tobacco_f12", "pole")


def test_a_look_without_a_packing_under_the_crossing_limit_gives_none() -> None:
    """P1 14 px: look 1's fewest crossings are 7 pairs, so with at most 6 allowed the look has no placement."""

    labels, total_length, arc, spacing = _packer_fixture("p1_f14")
    assert pack_side(labels, arc, "pole", _outer_rules(total_length, spacing, 6)) is None


# ---- a record that does not fit today tries the packer (CP-D04, CP-D05) -----------------------------------


DENSE = ["--separate_strands", "--track_type", "tuckin", "--labels", "out", "--legend", "right"]
P1 = ["--gbk", str(TEST_INPUTS / "NC_005856.1.gb"), *DENSE]
TOBACCO = ["--gbk", str(TEST_INPUTS / "NC_001879.gbk"), *DENSE]
T5 = ["--gbk", str(TEST_INPUTS / "NC_005859.1.gb"), *DENSE]


@pytest.fixture
def looks(monkeypatch: pytest.MonkeyPatch) -> list[tuple[PackerLook, bool]]:
    """The looks the packer tried, each with whether it gave a placement."""

    tried: list[tuple[PackerLook, bool]] = []

    def spy(labels: list[CircularLabel], arc: LabelArc, look: PackerLook, rules: SideRules) -> list[CircularLabel] | None:
        packed = pack_side(labels, arc, look, rules)
        if labels:  # an empty side (no inner labels) is packed as it is
            tried.append((look, packed is not None))
        return packed

    monkeypatch.setattr(circular_module, "pack_side", spy)
    return tried


def _draw(tmp_path: Path, args: list[str]) -> Path:
    """Draw with a leader-crossing warning turned into an error (a figure that does not fit stops)."""

    output = tmp_path / "out"
    with warnings.catch_warnings():
        warnings.simplefilter("error", LabelLeadersCrossWarning)
        circular_main([*args, "-o", str(output), "-f", "svg"])
    return output.with_suffix(".svg")


@pytest.mark.circular
@pytest.mark.parametrize(
    "args",
    [
        pytest.param([*P1, "--label_font_size", "14"], id="p1_14pt_stopped_today"),
        pytest.param([*P1, "--label_font_size", "13"], id="p1_13pt_one_crossing_today"),
        pytest.param([*TOBACCO, "--label_font_size", "12"], id="tobacco_12pt_68_crossings_today"),
    ],
)
def test_a_record_that_does_not_fit_today_is_drawn_packed_in_look_1(
    tmp_path: Path, args: list[str], looks: list[tuple[PackerLook, bool]]
) -> None:
    """Today P1 14 px stops (5 overlaps, 12 crossings) and P1 13 px and tobacco 12 px warn of crossings.

    Look 2 is tried first and has no placement (no packing keeps every label on its genome half); look 1
    then packs them without overlaps or crossings.
    """

    assert _draw(tmp_path, args).is_file()
    assert looks == [("half", False), ("pole", True)]


def test_a_packed_pair_on_one_text_line_closer_than_its_line_gap_is_too_close() -> None:
    """The rule every pass after the packer reads from the labels (``line_gap_px``): the repair and the defect count of
    a packed placement, region labels' make-way and the overlay legend's shift (OV-2037). Today's labels carry no gap."""

    packed = {"line_gap_px": 14.0}
    first = _box_label(100.0, 0.0, 40.0, **packed)
    assert too_close_on_one_line(first, _box_label(150.0, 0.0, 40.0, **packed), 1000)  # 10 px apart
    assert not too_close_on_one_line(first, _box_label(154.0, 0.0, 40.0, **packed), 1000)  # 14 px apart
    assert not too_close_on_one_line(first, _box_label(150.0, 10.0, 40.0, **packed), 1000)  # the next text line
    assert not too_close_on_one_line(first, _box_label(150.0, 0.0, 40.0, is_inner=True, **packed), 1000)
    assert not too_close_on_one_line(_box_label(100.0, 0.0, 40.0), _box_label(150.0, 0.0, 40.0), 1000)


@pytest.mark.circular
def test_the_repair_of_a_packed_record_keeps_the_line_gap(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """P1 14 px is packed with 7 crossing pairs and repaired; two drawn labels on one line stay ``LINE_GAP_EM`` apart.

    With the repair's 1 px side gap, two "anti-repressor" labels at 6 o'clock ended 0.58 em apart (OV-2037).
    """

    drawn: list[tuple[int, list[CircularLabel]]] = []
    prepare = assemble_module.prepare_label_list

    def recording(feature_dict: object, total_length: int, *args: object, **kwargs: object) -> PlacedCircularLabels:
        placed = prepare(feature_dict, total_length, *args, **kwargs)  # type: ignore[arg-type]
        if kwargs.get("label_pass") != "probe":
            drawn.append((int(total_length), placed.labels))
        return placed

    monkeypatch.setattr(assemble_module, "prepare_label_list", recording)
    assert _draw(tmp_path, [*P1, "--label_font_size", "14"]).is_file()
    total_length, labels = drawn[-1]
    external = [label for label in labels if not label.get("is_embedded")]
    font_size = float(external[0]["font_size"])
    assert {float(label["font_size"]) for label in external} == {font_size}
    gap, i, j = min(_same_line_gaps(external, total_length))
    assert gap >= packer_module.LINE_GAP_EM * font_size - 1e-6, (gap, external[i]["label_text"], external[j]["label_text"])


@pytest.mark.slow
@pytest.mark.circular
def test_t5_keeps_todays_placement_and_warning_when_no_look_packs(
    tmp_path: Path, looks: list[tuple[PackerLook, bool]]
) -> None:
    """T5 at the Auto size: no look packs under the crossing limit, so it is drawn as today, with today's counts."""

    with pytest.warns(LabelLeadersCrossWarning, match=r"0 label pairs overlap, 1713 leader pairs cross"):
        circular_main([*T5, "-o", str(tmp_path / "out"), "-f", "svg"])
    assert looks == [("half", False), ("pole", False)]


@pytest.mark.slow
@pytest.mark.circular
def test_t5_at_12pt_needs_more_room_than_its_ellipse_so_the_packer_is_not_tried(
    tmp_path: Path, looks: list[tuple[PackerLook, bool]]
) -> None:
    with pytest.raises(LabelsDoNotFitError):
        _draw(tmp_path, [*T5, "--label_font_size", "12"])
    assert looks == []


@pytest.mark.circular
def test_a_record_the_packer_cannot_fit_keeps_todays_placement_and_stop(
    tmp_path: Path, looks: list[tuple[PackerLook, bool]]
) -> None:
    """P1 15 px on one strand: "half" has no placement, and "pole"'s placement keeps more defects (69 crossing pairs)
    than today's (15 overlapping pairs, 12 crossing pairs) after the clearance chain and the repair, so the record keeps
    today's placement and stops with today's counts (CP-D48: the fewest defects)."""

    args = ["--gbk", str(TEST_INPUTS / "NC_005856.1.gb"), *DENSE[1:], "--label_font_size", "15"]
    with pytest.raises(LabelsDoNotFitError, match=r"15 label pairs overlap, 12 leader pairs cross"):
        _draw(tmp_path, args)
    assert looks == [("half", False), ("pole", True)]


@pytest.mark.circular
def test_a_record_stopped_by_embedded_labels_names_only_them_once_the_packer_clears_its_crossings(
    tmp_path: Path, looks: list[tuple[PackerLook, bool]]
) -> None:
    """SARS-CoV-2 with its outer labels: two embedded labels overlap, and today its outer leaders cross. The packer and
    the repair move only the horizontal labels, so no look clears the embedded pair; but it still runs for the
    crossings, and "half" packs the outer labels with none (OV-4449). The record stops for its embedded labels only,
    with no outer-label line and no outer-label fix (they cannot help); before, the one embedded pair kept today's
    placement for the whole record, and the message named 15 crossing pairs the packer removes."""

    args = ["--gbk", str(TEST_INPUTS / "SARS-CoV-2.gbk"), "--separate_strands", "--labels", "out", "--label_blacklist", ""]
    with pytest.raises(LabelsDoNotFitError) as stopped:
        _draw(tmp_path, args)
    assert str(stopped.value) == (
        "NC_045512.2: 3 embedded labels do not fit at 14 px (1 label pair overlaps, 0 leader pairs cross). "
        "Nothing was drawn.\n"
        "Run again with one of:\n"
        "  --resolve_overlaps   (separate overlapping features)\n"
        "A smaller font and radial labels do not fit this map."
    )
    assert looks and all(look == ("half", True) for look in looks)


_SARS_REFUSED_FOR_EMBEDDED_LABELS = (
    "NC_045512.2: {count} embedded labels do not fit at 14 px (1 label pair overlaps, 0 leader pairs cross). "
    "Nothing was drawn.\n"
    "Run again with one of:\n"
    "  --resolve_overlaps   (separate overlapping features)\n"
    "A smaller font and radial labels do not fit this map."
)


@pytest.mark.circular
@pytest.mark.parametrize(
    ("width", "searched", "message"),
    [
        pytest.param(
            "1000px",
            8,
            "Labels do not fit: NC_045512.2: 3 embedded labels at 14 px (1 label pair overlaps, 0 leader pairs cross); "
            "NC_045512.2: 1 definition line at 18 px (1 line overlaps a track). Nothing was drawn.\n"
            "Run again with one of:\n"
            "  --resolve_overlaps   (separate overlapping features)\n"
            "A smaller font and radial labels do not fit this map.\n"
            "Or shorten the definition text with --species or --strain (for example, an abbreviation).",
            id="1000px_outer_labels_fit",
            marks=pytest.mark.slow,
        ),
        pytest.param("1200px", 3, _SARS_REFUSED_FOR_EMBEDDED_LABELS.format(count=3), id="1200px_outer_leaders_cross"),
        pytest.param("2000px", 4, _SARS_REFUSED_FOR_EMBEDDED_LABELS.format(count=5), id="2000px_outer_labels_fit"),
    ],
)
def test_a_size_search_stopped_by_embedded_labels_searches_as_today_and_names_the_packed_labels(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, width: str, searched: int, message: str
) -> None:
    """OV-4449 with a requested size: SARS-CoV-2 with its outer labels stops for two overlapping embedded labels at
    every radius its search draws. The search draws today's passes only, the radii it drew before (the outer labels
    that skip the packer there sit beside the embedded overlap, so packing them cannot let the figure draw), and
    the refusal is that of the kept radius. At 1200 px the kept radius's outer leaders cross today, so that radius
    is drawn once more with the packer, and the refusal names only the embedded labels, as without a size; before,
    it named 15 crossing pairs the packer removes and seven outer-label settings that cannot help. At 1000 and 2000 px the
    outer labels fit today: no pass is added and the refusal is today's."""

    passes: list[tuple[float, DrawnLabelPass]] = []
    real_pass = diagram_module._circular_pass

    def recorded_pass(
        assemble: diagram_module._CircularAssemble, cfg: GbdrawConfig, label_pass: DrawnLabelPass
    ) -> diagram_module._CircularPass:
        passes.append((float(cfg.canvas.circular.radius), label_pass))
        return real_pass(assemble, cfg, label_pass)

    monkeypatch.setattr(diagram_module, "_circular_pass", recorded_pass)
    args = ["--gbk", str(TEST_INPUTS / "SARS-CoV-2.gbk"), "--separate_strands", "--labels", "out", "--label_blacklist", ""]
    with pytest.raises(LabelsDoNotFitError) as stopped:
        _draw(tmp_path, [*args, "--figure_width", width])
    assert str(stopped.value) == message
    today = passes[:searched]
    assert [label_pass for _radius, label_pass in today] == ["todays"] * searched
    assert passes[searched:] == ([(today[-1][0], "packed")] if width == "1200px" else [])


@pytest.mark.circular
@pytest.mark.usefixtures("todays_label_placement_only")
def test_the_stage_report_of_a_placement_that_skipped_the_packer_reaches_the_label_layout(
    tmp_path: Path, looks: list[tuple[PackerLook, bool]], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Under the ``todays_label_placement_only`` fixture (it forces the "todays" pass in the placement) P1 13 px is drawn
    as today, with its one crossing, and the placement's stage report reaches ``CircularLabelLayout.packer_skipped``
    (what a figure-size search reads, CP-D11). The production "todays" label pass is covered by the cached tests below."""

    layouts: list[CircularLabelLayout] = []
    attach = diagram_module._attach_circular_label_layouts

    def recording(drawing: object, found: list[CircularLabelLayout | None]) -> None:
        layouts.extend(layout for layout in found if layout is not None)
        attach(drawing, found)  # type: ignore[arg-type]

    monkeypatch.setattr(diagram_module, "_attach_circular_label_layouts", recording)
    with pytest.warns(LabelLeadersCrossWarning, match=r"1 leader pairs? cross"):
        circular_main([*P1, "--label_font_size", "13", "-o", str(tmp_path / "out"), "-f", "svg"])
    assert looks == [] and layouts[0].packer_skipped == "fit"


# ---- a requested figure size searches with today's placement first (CP-D11) --------------------------------


class _SearchedFigure:
    """What one fake size search drew at a base: the search, the base, the label pass, its labels' outcome and what
    its labels skipped the packer for. The size search reads it as the drawing, its composition plan and its one
    label layout."""

    def __init__(self, search: int, base: int, label_pass: str, outcome: str, packer_skipped: str | None) -> None:
        self.search = search
        self.base = base
        self.label_pass = label_pass
        self.outcome = outcome
        self.packer_skipped = packer_skipped


class _FakeSizeSearch:
    """``fit_base_length`` and ``_circular_pass`` of the size search, faked: each search draws ``bases`` (offsets from
    the first base) and keeps the last, with ``kept[search]`` (fits the box, labels' outcome; a pass after the
    searches has the last search's outcome); a pass skips the packer at the offsets in ``skipping``, for the skip
    given there, unless its label pass packs that skip. ``drawn`` lists every pass assembled, with its label pass."""

    def __init__(self, monkeypatch: pytest.MonkeyPatch, kept: list[tuple[bool, str]], *, bases: tuple[int, ...] = (0,),
                 skipping: Mapping[int, PackerSkip] = MappingProxyType({0: "fit"})) -> None:
        self.kept, self.bases, self.skipping = kept, bases, skipping
        self.searches = 0
        self.first_base = 0
        self.drawn: list[tuple[int, str]] = []
        self.cfg = GbdrawConfig.from_dict(load_config_toml("gbdraw.data", "config.toml"))
        monkeypatch.setattr(diagram_module, "fit_base_length", self.search)
        monkeypatch.setattr(diagram_module, "_circular_pass", self.circular_pass)
        monkeypatch.setattr(diagram_module, "_circular_label_layouts", lambda drawing: (drawing,))
        monkeypatch.setattr(diagram_module, "applied_composition_plan", lambda drawing: drawing)
        monkeypatch.setattr(diagram_module, "figure_size_excess", lambda plan, size: -1.0)
        monkeypatch.setattr(diagram_module, "figure_size_parts", lambda plan: ())
        monkeypatch.setattr(diagram_module, "labels_not_placed", lambda layouts: False)
        monkeypatch.setattr(diagram_module, "circular_label_outcome", lambda layouts: layouts[0].outcome)
        monkeypatch.setattr(diagram_module, "figure_size_refusal", lambda *args, **kwargs: AssertionError("refused"))

    def search(self, measure: object, *, first_base: int, slope: float) -> BaseLengthFit[object]:
        index, self.first_base = self.searches, first_base
        measured = [measure(first_base + offset) for offset in self.bases]  # type: ignore[operator]
        self.searches += 1
        warnings.warn(f"search {index}", UserWarning)
        fits = self.kept[index][0]
        return BaseLengthFit(first_base, -1.0, measured[-1].built, fits)

    def circular_pass(self, assemble: object, cfg: GbdrawConfig, label_pass: str) -> object:
        offset = round(float(cfg.canvas.circular.radius)) - self.first_base
        self.drawn.append((offset, label_pass))
        warnings.warn(f"pass {offset} {label_pass}", UserWarning)
        skipped = self.skipping.get(offset)
        packs = circular_module.PACKED_SKIPS[label_pass]  # type: ignore[index]
        outcome = self.kept[min(self.searches, len(self.kept) - 1)][1]
        figure = _SearchedFigure(self.searches, offset, label_pass, outcome, None if skipped in packs else skipped)
        return diagram_module._CircularPass(cfg, figure)  # type: ignore[arg-type]

    def run(self) -> tuple[_SearchedFigure, list[str]]:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            drawn = diagram_module._fitted_circular_pass(
                lambda *args: None, self.cfg, self.cfg.canvas.figure_size, map_item="map"  # type: ignore[arg-type, return-value]
            )
        return drawn.drawing, [str(warning.message) for warning in caught]  # type: ignore[return-value]


@pytest.mark.parametrize(
    ("searches", "skipping", "passes", "kept"),
    [
        pytest.param([(True, "fits")], {0: "fit"}, ["todays"], 0, id="labels_fit_today"),
        pytest.param([(True, "warn"), (True, "fits")], {0: "fit"}, ["todays", "packed_to_fit"], 1, id="packed_search_fits"),
        pytest.param([(True, "stop"), (True, "warn")], {0: "fit"}, ["todays", "packed_to_fit"], 0, id="packed_search_does_not_fit"),
        pytest.param([(True, "stop"), (False, "fits")], {0: "fit"}, ["todays", "packed_to_fit"], 0, id="packed_search_over_the_box"),
        pytest.param([(False, "fits"), (True, "fits")], {0: "fit"}, ["todays", "packed_to_fit"], 1, id="today_over_the_box"),
        pytest.param([(True, "warn")], {}, ["todays"], 0, id="no_pass_skipped_the_packer"),
    ],
)
def test_the_size_search_keeps_todays_figure_unless_the_packed_search_fits(
    monkeypatch: pytest.MonkeyPatch,
    searches: list[tuple[bool, str]],
    skipping: dict[int, PackerSkip],
    passes: list[str],
    kept: int,
) -> None:
    """The search draws with today's label pass first; a second search, with the packer where it may make labels fit,
    runs only when today's figure does not fit (the box or the labels) and a pass skipped the packer that way (its
    label layout says "fit"), and is kept only when it fits both. Only the kept search's warnings reach the caller."""

    fake = _FakeSizeSearch(monkeypatch, searches, skipping=skipping)
    drawn, caught = fake.run()
    assert [label_pass for _offset, label_pass in fake.drawn] == passes
    assert drawn.search == kept and caught == [f"pass 0 {passes[kept]}", f"search {kept}"]


def test_a_size_search_over_the_box_beside_an_overlap_among_embedded_labels_is_refused_for_its_size(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A skip beside an overlap among embedded labels ("refusal") starts no second search, and a kept pass over the
    box is refused for the requested size without a packed pass: the packer cannot change that refusal."""

    fake = _FakeSizeSearch(monkeypatch, [(False, "stop")], skipping={0: "refusal"})
    with pytest.raises(AssertionError, match="refused"):
        fake.run()
    assert fake.drawn == [(0, "todays")]


def test_the_packed_search_keeps_todays_passes_that_did_not_skip_the_packer(monkeypatch: pytest.MonkeyPatch) -> None:
    """A today's pass that did not skip the packer is the packed pass at its radius: the packed search keeps it,
    with its warnings, and draws only the radii where today's placement skipped the packer."""

    fake = _FakeSizeSearch(monkeypatch, [(True, "warn"), (True, "fits")], bases=(1, 0), skipping={0: "fit"})
    drawn, caught = fake.run()
    assert fake.drawn == [(1, "todays"), (0, "todays"), (0, "packed_to_fit")]
    assert drawn.search == 1 and caught == ["pass 1 todays", "pass 0 packed_to_fit", "search 1"]


@pytest.mark.parametrize(
    ("skipping", "passes"),
    [
        pytest.param({0: "refusal"}, [(1, "todays"), (0, "todays"), (0, "packed")], id="refusal_only"),
        pytest.param(
            {1: "fit", 0: "refusal"},
            [(1, "todays"), (0, "todays"), (1, "packed_to_fit"), (0, "packed")],
            id="fit_at_another_radius",
        ),
    ],
)
def test_a_size_search_refused_beside_an_overlap_among_embedded_labels_names_the_packed_labels(
    monkeypatch: pytest.MonkeyPatch, skipping: dict[int, PackerSkip], passes: list[tuple[int, str]]
) -> None:
    """OV-4449 with a requested size: a kept pass whose labels skipped the packer beside an overlap among embedded
    labels stops whatever the packer does, so neither search packs them (each draws its radii as before); only the
    kept radius is drawn again with "packed", as a figure without a size is, and only that pass's warnings reach the
    caller, so the refusal names the labels the packer leaves."""

    fake = _FakeSizeSearch(monkeypatch, [(True, "stop"), (True, "stop")], bases=(1, 0), skipping=skipping)
    drawn, caught = fake.run()
    assert fake.drawn == passes
    assert (drawn.base, drawn.label_pass, drawn.packer_skipped) == (0, "packed", None) and caught == ["pass 0 packed"]


@pytest.mark.slow
@pytest.mark.circular
def test_a_figure_whose_size_search_fits_today_is_drawn_as_today(tmp_path: Path, request: pytest.FixtureRequest) -> None:
    """P1 12 px at 1500 px wide: today's search ends in a radius whose labels fit (no warning, 900.12 px tall). Its
    passes at smaller radii do not fit; packing them changed the search and the figure (875.13 px tall)."""

    args = [*P1, "--label_font_size", "12", "--figure_width", "1500px"]
    drawn = _draw(tmp_path / "drawn", args).read_bytes()
    request.getfixturevalue("todays_label_placement_only")
    today = _draw(tmp_path / "today", args).read_bytes()
    assert drawn == today and b'height="900.1174px"' in drawn


@pytest.mark.slow
@pytest.mark.circular
@pytest.mark.timeout(900)
def test_the_packed_search_draws_the_same_figure_with_and_without_reusing_todays_passes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """P1 11 px at 1400 px wide: the packed search reuses today's pass at the configured radius, whose placement did not
    skip the packer. With ``_packer_skipped`` always true for "fit" that radius is drawn again with the packer: the pass drawn
    again is the same drawing as the one reused, and the figure's SVG bytes are the same.
    No smaller case both draws and reuses one of today's passes (P1 at 10-14 px and 1200-1800 px, tobacco, lambda, mito,
    epifagus were tried), and two P1 draws take about six minutes on a loaded machine, hence the longer timeout."""

    args = [*P1, "--label_font_size", "11", "--figure_width", "1400px"]
    real_pass = diagram_module._circular_pass
    drawn: dict[tuple[str, float, DrawnLabelPass], str] = {}
    run = ["reused"]

    def recorded_pass(
        assemble: diagram_module._CircularAssemble, cfg: GbdrawConfig, label_pass: DrawnLabelPass
    ) -> diagram_module._CircularPass:
        built = real_pass(assemble, cfg, label_pass)
        drawn[(run[0], float(cfg.canvas.circular.radius), label_pass)] = built.drawing.tostring()
        return built

    monkeypatch.setattr(diagram_module, "_circular_pass", recorded_pass)
    reused = _draw(tmp_path / "reused", args).read_bytes()
    real_skipped = diagram_module._packer_skipped
    kept: set[float] = set()

    def always_skipped(built: diagram_module._CircularPass, skipped: Sequence[PackerSkip]) -> bool:
        if "fit" not in skipped:
            return real_skipped(built, skipped)
        if not real_skipped(built, skipped):
            kept.add(float(built.cfg.canvas.circular.radius))
        return True

    monkeypatch.setattr(diagram_module, "_packer_skipped", always_skipped)
    run[0] = "measured_again"
    measured_again = _draw(tmp_path / "measured_again", args).read_bytes()
    assert kept  # a radius whose pass the reuse keeps was drawn again with the packer
    for radius in kept:
        assert ("reused", radius, "packed_to_fit") not in drawn
        assert drawn[("reused", radius, "todays")] == drawn[("measured_again", radius, "packed_to_fit")]
    assert reused == measured_again


@pytest.mark.slow
@pytest.mark.circular
def test_a_packed_figure_keeps_the_requested_width(tmp_path: Path, looks: list[tuple[PackerLook, bool]]) -> None:
    """P1 14 px at 1700 px wide stops today (6 overlaps, 11 crossings); the packed search draws it 1700 px wide."""

    svg = _draw(tmp_path, [*P1, "--label_font_size", "14", "--figure_width", "1700px"]).read_text()
    assert ("pole", True) in looks and 'width="1700px"' in svg


def _plasmid37_f14() -> tuple[list[CircularLabel], int, tuple[Aabb, ...]]:
    """The repair fixture with one crossing between two horizontal labels (23 and 24)."""

    data = json.loads((TEST_INPUTS / "label_repair" / "o_plasmid37_f14.json").read_text())
    # Recorded before a label carried its font style (as in test_circular_label_repair.py); drawn upright.
    labels = [cast(CircularLabel, {"font_style": "normal", **label}) for label in data["labels"]]
    return labels, int(data["total_length"]), tuple(Aabb(*box) for box in data["definition_text"])


def test_the_repair_takes_the_callers_defect_count() -> None:
    labels, total_length, definition = _plasmid37_f14()
    defects = record_defects(labels, total_length, definition)
    assert defects == (1, 0, 0)
    assert repair_circular_labels(labels, total_length, definition_text=definition, defects=defects) == (
        repair_circular_labels(labels, total_length, definition_text=definition)
    )


def _embedded_pair_and_one_crossing() -> tuple[list[CircularLabel], int, tuple[Aabb, ...]]:
    """The repair fixture (one crossing between two horizontal labels) after two embedded labels drawn over each other
    on a feature inside the outer labels' ring."""

    labels, total_length, definition = _plasmid37_f14()
    embedded = {key: value for key, value in labels[0].items() if not key.startswith("leader")}
    embedded.update(is_embedded=True, feature_center_radius_px=200.0, middle=total_length / 2)
    return [cast(CircularLabel, dict(embedded)), cast(CircularLabel, dict(embedded)), *labels], total_length, definition


def test_the_packer_runs_for_movable_defects_next_to_an_overlap_among_embedded_labels(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """OV-4449: one overlap among embedded labels no look clears (``unmovable``) does not keep the packer from the
    record's other defects; a look whose only defects left are unmovable is drawn. A record whose only defects are
    unmovable still tries no look (OV-2038: no look could clear them, and each costs a full placement).
    Such a record stops whatever the packer does, so only "packed" (a drawn figure, or the refusal of a size search)
    packs it; "packed_to_fit" (a size search) and "todays" place it as today and say why ("refusal"). A record
    without the embedded pair, whose crossing the repair is made to leave, is packed by "packed_to_fit" too, and
    "todays" says it skipped it ("fit")."""

    labels, total_length, definition = _embedded_pair_and_one_crossing()
    defects = record_defects(labels, total_length, definition)
    assert defects == (2, 1, 1)
    repaired = repair_circular_labels(labels[2:], total_length, definition_text=definition)
    assert repaired is not None
    cleared = [*labels[:2], *repaired]
    assert record_defects(cleared, total_length, definition) == (1, 1, 1)
    packed: list[PackerLook] = []

    def pack(look: PackerLook, _max_crossings: int) -> circular_module.PackedSides:
        packed.append(look)
        return ([], [])

    def placement(labels: list[CircularLabel], label_pass: DrawnLabelPass = "packed") -> PlacedCircularLabels:
        return circular_module._drawn_placement(
            labels, total_length, definition, (), pack=pack, place=lambda _sides: cleared, label_pass=label_pass
        )

    drawn = placement(labels).labels
    assert packed == [PACKER_LOOKS[0]] and drawn is cleared
    packed.clear()
    assert placement(cleared).labels is cleared and packed == []
    for label_pass in ("packed_to_fit", "todays"):
        assert placement(labels, label_pass) == PlacedCircularLabels(labels, "refusal") and packed == []
    one_crossing = labels[2:]
    monkeypatch.setattr(repair_module, "repair_circular_labels", lambda *args, **kwargs: None)
    assert placement(one_crossing, "todays") == PlacedCircularLabels(one_crossing, "fit") and packed == []
    assert placement(one_crossing, "packed_to_fit").labels is cleared and packed == [PACKER_LOOKS[0]]


@pytest.mark.parametrize(
    ("todays", "looks", "drawn"),
    [
        # A placement with overlapping labels stops the figure: it never replaces one without, whatever its total.
        ((0, 5), {"half": (1, 2), "pole": (0, 4)}, "pole"),
        ((1, 2), {"half": (0, 9), "pole": (1, 1)}, "pole"),
        ((1, 9), {"half": (0, 8), "pole": (1, 1)}, "half"),
        # Among placements alike in overlaps, the fewest defects; a tie keeps today's placement, then the earlier look.
        ((0, 5), {"half": (0, 4), "pole": (0, 4)}, "half"),
        ((0, 3), {"half": (0, 3), "pole": (0, 3)}, "todays"),
        ((1, 3), {"half": (1, 4), "pole": (1, 3)}, "todays"),
        # A look without a packing is no candidate.
        ((0, 5), {"half": None, "pole": (0, 6)}, "todays"),
    ],
)
def test_no_clean_look_draws_the_placement_with_the_fewest_defects(
    monkeypatch: pytest.MonkeyPatch,
    todays: tuple[int, int],
    looks: dict[PackerLook, tuple[int, int] | None],
    drawn: str,
) -> None:
    """CP-D48 (the Owner's choice D): when neither today's placement, a packer look nor the repair of either is clean,
    the drawn placement is the one with the fewest fit-check defects, one without overlapping labels before one with
    them (overlaps stop the figure, crossings and covers only warn), then by total; a tie keeps today's placement or
    the earlier look. Each placement is (overlapping pairs, total defects)."""

    import gbdraw.labels.circular_repair as repair_module

    placements: dict[str, list[CircularLabel]] = {
        name: [cast(CircularLabel, {"text": name}) for _ in range(12)] for name in ("todays", *PACKER_LOOKS)
    }
    counts = {"todays": todays, **looks}

    def defects(labels: list[CircularLabel], _total_length: int, _definition: object) -> set[tuple[str, int, int]]:
        overlaps, total = cast(tuple[int, int], counts[str(labels[0]["text"])])
        return {("overlap" if at < overlaps else "crossing", at, at + 1) for at in range(total)}

    monkeypatch.setattr(repair_module, "_record_defects", defects)
    monkeypatch.setattr(repair_module, "repair_circular_labels", lambda *_args, **_kwargs: None)

    def pack(look: PackerLook, _max_crossings: int) -> circular_module.PackedSides | None:
        return None if counts[look] is None else ([cast(CircularLabel, {"text": look})], [])

    placed = circular_module._drawn_placement(
        placements["todays"],
        1000,
        (),
        (),
        pack=pack,
        place=lambda sides: placements[str(sides[0][0]["text"])],
        label_pass="packed",
    )
    assert placed.labels is placements[drawn] and not placed.packer_skipped


def test_the_defects_name_their_labels_past_labels_too_small_to_draw() -> None:
    """OV-2039: an embedded label whose feature centre lies within half its height draws nothing and has no defect,
    but it keeps its place in the labels: the defects name labels by their own indices. Counted by the drawn shapes
    instead, the crossing of the two horizontal labels read as one between two embedded labels, ``unmovable``, and the
    record was left unrepaired."""

    labels, total_length, definition = _plasmid37_f14()
    too_small = {key: value for key, value in labels[0].items() if key not in ("leader_points", "oriented_corners")}
    too_small.update(is_embedded=True, feature_center_radius_px=1.0)
    padded = [cast(CircularLabel, dict(too_small)) for _ in labels] + labels
    shift = len(labels)

    assert circular_label_defects(padded, total_length, definition_text=definition) == tuple(
        defect._replace(first=defect.first + shift, second=defect.second + shift)
        for defect in circular_label_defects(labels, total_length, definition_text=definition)
    )
    assert record_defects(padded, total_length, definition) == (1, 0, 0)
    repaired = repair_circular_labels(padded, total_length, definition_text=definition)
    assert repaired is not None
    assert repaired[shift:] == repair_circular_labels(labels, total_length, definition_text=definition)

    # An overlap is found among the drawn shapes only; it too names its labels past the ones too small to draw.
    def box(left: float, right: float) -> tuple[tuple[float, float], ...]:
        return ((left, 0.0), (right, 0.0), (right, 5.0), (left, 5.0))

    nothing = fit_module.LabelShape("circular_embedded", ())
    overlapping = [fit_module.LabelShape("circular_outer", (box(0.0, 10.0),)), fit_module.LabelShape("circular_outer", (box(8.0, 18.0),))]
    assert fit_module.label_defects([nothing, nothing, *overlapping]) == (fit_module.LabelDefect("overlap", 2, 3),)


@pytest.mark.circular
def test_the_web_render_draws_p1_at_13pt_packed_without_a_fit_report(
    tmp_path: Path, looks: list[tuple[PackerLook, bool]]
) -> None:
    """Generate in the Web runs the same placement: P1 13 px (one crossing today) is drawn with no label fit report, and
    its SVG is the CLI's for the same settings."""

    record = SeqIO.read(str(TEST_INPUTS / "NC_005856.1.gb"), "genbank")
    overrides: dict[str, object] = {
        "canvas.strandedness": True,
        "canvas.circular.track_type": "tuckin",
        "labels.circular.scope": "outer",
        "labels.font_size.short": 13.0,
        "labels.font_size.long": 13.0,
    }
    built = build_session_document(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(config_overrides=overrides),
            output=RenderOutputRequest(output_prefix="p1", formats=("svg",)),
        )
    )
    document = drawing_view(embedded_session(built.to_dict(), built.resources.sources))
    resources = tmp_path / "resources"
    resources.mkdir()
    resource_paths = {
        resource_id: materialize_embedded_file(entry, temp_dir=resources, role=resource_id, prefix_role=False)
        for resource_id, entry in document["resources"].items()
    }
    with warnings.catch_warnings():
        warnings.simplefilter("error", LabelLeadersCrossWarning)
        response = render_canonical_web_request(
            document["renderRequest"], resource_paths=resource_paths, output_directory=tmp_path / "out"
        )
    assert response["results"] and not response["metadata"].get("labelFitReports")
    assert looks == [("half", False), ("pole", True)]
    cli = _draw(tmp_path / "cli", ["--gbk", str(TEST_INPUTS / "NC_005856.1.gb"), *DENSE[:5], "--label_font_size", "13"])
    assert (tmp_path / "out" / "p1.svg").read_bytes() == cli.read_bytes()


# ---- the render-stage cache keys the label pass (Worker and Session replay = CLI) ---------------------------


# Sized figures today's search keeps with labels that do not fit and the packed search draws: 14 px at 1700 px stops
# today (6 overlaps, 11 crossings), 13 px at 1000 px warns (9 crossings).
SIZED_PACKED = {
    "p1_14pt_1700px_wide": [*P1, "--label_font_size", "14", "--figure_width", "1700px"],
    "p1_13pt_1000px_tall": [*P1, "--label_font_size", "13", "--figure_height", "1000px"],
}


@pytest.mark.circular
def test_a_sized_figure_the_packer_draws_is_the_clis_with_the_render_stage_cache(tmp_path: Path) -> None:
    """A Worker transaction reuses ``circular_labels`` results by key. Its key holds the label pass, so the packed
    search does not reuse today's placements (it drew today's figure with 9 crossings), and a later render that reuses
    the stored placements reads from them that today's skipped the packer."""

    harness = EquivalenceHarness("circular", tmp_path)
    args = SIZED_PACKED["p1_13pt_1000px_tall"]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        cli = harness.uncached(args)
    assert cli.error is None and 'height=\\"1000px\\"' in json.dumps(cli.reply)
    assert not [w for w in caught if issubclass(w.category, LabelLeadersCrossWarning)]  # the packed figure
    first = harness.warm(args)
    again = harness.warm(args)
    assert first == cli and again == cli
    assert again.stages.hits.get("circular_labels") and not again.stages.builds.get("circular_labels")


@pytest.mark.slow
@pytest.mark.circular
@pytest.mark.parametrize("case", sorted(SIZED_PACKED))
def test_a_sized_figure_the_packer_draws_replays_from_its_session_and_the_worker_as_the_cli(
    tmp_path: Path, case: str
) -> None:
    """The CLI's figure, its Session replayed by ``gbdraw circular --session`` (a cache transaction) and the Worker's
    staged render with the cache are one figure."""

    args = SIZED_PACKED[case]
    session = tmp_path / "cli.gbdraw"
    cli = _draw(tmp_path / "cli", [*args, "--session_output", str(session)])
    replay = _draw(tmp_path / "replay", ["--session", str(session)])
    assert replay.read_bytes() == cli.read_bytes()
    harness = EquivalenceHarness("circular", tmp_path / "worker")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        uncached = harness.uncached(args)
    assert not [w for w in caught if issubclass(w.category, LabelLeadersCrossWarning)]  # the packed figure
    assert harness.cold(args) == uncached
