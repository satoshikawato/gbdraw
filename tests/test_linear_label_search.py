"""The Linear label row search gives the placement of a plain row-by-row scan (OV-3734).

``place_linear_label_row`` finds each external label's lowest free row with an index over x. These tests
compare it with a brute-force reference written here: try the rows from 1 up, and take the first where the
label overlaps no label of that row, lies above the rows that the leaders of the records drawn after it pass
through inside its span, and covers no keep-clear box.
"""

from __future__ import annotations

import copy
import math
import random
import sys
import weakref
from collections.abc import Callable, Sequence
from types import FrameType

import pytest

from gbdraw.canvas.linear import LinearCanvasGeometry
from gbdraw.config.models import GbdrawConfig, LinearRenderProfile
from gbdraw.config.modify import modify_config_dict
from gbdraw.config.toml import load_config_toml
from gbdraw.features.objects import FeatureLocationPart, FeatureObject
from gbdraw.labels.linear import (
    LinearLabel,
    LinearRecordLabels,
    _RowsByX,
    _label_covers_keep_clear,
    _leaders_over_earlier_labels,
    _row_label_margin_px,
    linear_label_shapes,
    linear_record_labels,
    linear_row_y,
    place_linear_label_row,
    place_wrapped_record_labels,
)
import gbdraw.labels.fit as fit
import gbdraw.labels.linear as linear
from gbdraw.labels.fit import LabelShape, crossing_pairs, iter_crossing_pairs, polylines_cross
from gbdraw.layout.spatial import Aabb
from gbdraw.layout.text_geometry import annular_sector_parts, segment_intersects_polygon
from tests.utils.linear_label_rows import labels_share_row_room

GENOME_LENGTH = 20_000


def _profile() -> LinearRenderProfile:
    config = modify_config_dict(
        load_config_toml("gbdraw.data", "config.toml"),
        {"labels.filtering.blacklist_keywords": [], "labels.linear.scope": "all"},
    )
    return LinearRenderProfile(GbdrawConfig.from_dict(config))


def _record(rng: random.Random, profile: LinearRenderProfile, count: int, width: float) -> LinearRecordLabels:
    """``count`` features of random place, length and label text on a record drawn ``width`` px wide."""

    spans = []
    for _ in range(count):
        start = rng.randrange(1, GENOME_LENGTH - 400)
        end = start + rng.randrange(20, 400)
        strand = rng.choice(("positive", "negative"))
        spans.append((start, end, strand, "".join(rng.choice("abcdefgh") for _ in range(rng.randrange(1, 14)))))
    record = _record_of(profile, spans, width)
    for label in record.labels:
        # Both sides: the rows above the features and those below them.
        label["secondary_below"] = rng.random() < 0.4
    return record


def _record_of(
    profile: LinearRenderProfile, spans: Sequence[tuple[int, int, str, str]], width: float
) -> LinearRecordLabels:
    """The labels of features ``(start, end, strand, label text)`` on a record drawn ``width`` px wide."""

    features: dict[str, FeatureObject] = {}
    for number, (start, end, strand, text) in enumerate(spans):
        location = [FeatureLocationPart("block", "001", strand, start, end, True)]
        features[f"f{number}"] = FeatureObject(
            feature_id=f"f{number}", location=location, is_directional=True, color="#54bcf8", note="",
            label_text=text, coordinates=location, type="CDS", qualifiers={"product": [text]},
        )
    geometry = LinearCanvasGeometry(
        alignment_width=width, longest_genome=GENOME_LENGTH, length_param="short", cds_height=20.0,
        arrow_length=0.0, track_axis_gap=None, normalize_length=False,
    )
    return linear_record_labels(features, GENOME_LENGTH, width, geometry, True, "middle", profile)


def _keep_clear(rng: random.Random, record: LinearRecordLabels, width: float) -> tuple[Aabb, ...]:
    """Boxes over the first label rows above the features, where a record's definition text lies."""

    boxes = []
    for _ in range(rng.randrange(1, 4)):
        min_x = rng.uniform(-50.0, width)
        min_y = record.top_feature_y - rng.uniform(0.0, 6.0) * record.max_label_height
        boxes.append(Aabb(min_x, min_y, min_x + rng.uniform(5.0, 120.0), min_y + rng.uniform(1.0, 40.0)))
    return tuple(boxes)


def _reference_rows(records: list[tuple[LinearRecordLabels, float]], profile: LinearRenderProfile) -> list[list[int]]:
    """Each external label's row by trying the rows one by one, per record in the order they are given."""

    spacing = float(profile.config.labels.spacing.linear)
    labelled = [record for record, _x in records if record.labels]
    pitch = max((record.max_label_height for record in labelled), default=0.0) + spacing
    top = min((record.top_feature_y for record in labelled), default=0.0)
    bottom = max((record.bottom_feature_y for record in labelled), default=0.0)
    keep_clear = [box.translated(x, 0.0) for record, x in records for box in record.keep_clear]
    by_row: dict[int, list[LinearLabel]] = {}
    leaders: list[tuple[bool, float, int]] = []
    rows: dict[int, int] = {}
    for record, x in reversed(records):
        stacked = []
        for label in record.labels:
            if label["is_embedded"]:
                continue
            framed: LinearLabel = {**label, "start": float(label["start"]) + x, "end": float(label["end"]) + x}
            below = label["secondary_below"]
            origin, step = (bottom, pitch) if below else (top, -pitch)
            row = 1
            while (
                any(labels_share_row_room(framed, other) for other in by_row.get(row, ()))
                or any(
                    leader_below == below and framed["start"] - _row_label_margin_px(label) < leader_x < framed["end"] + _row_label_margin_px(label)
                    and row < leader_row
                    for leader_below, leader_x, leader_row in leaders
                )
                or _label_covers_keep_clear(
                    {**label, "middle_x": float(label["middle_x"]) + x, "middle_y": linear_row_y(origin, step, row)},
                    keep_clear,
                )
            ):
                row += 1
            by_row.setdefault(row, []).append(framed)
            rows[id(label)] = row
            stacked.append((below, float(label["middle"]) + x, row))
        leaders.extend(stacked)
    return [[rows[id(label)] for label in record.labels if not label["is_embedded"]] for record, _x in records]


def _rows(placed: list[LinearLabel], record: LinearRecordLabels) -> list[int]:
    by_id = {id(label): int(label["track_id"].split("_")[1]) for label in placed if not label["is_embedded"]}
    return [by_id[id(label)] for label in record.labels if not label["is_embedded"]]


@pytest.mark.linear
@pytest.mark.parametrize("seed", range(12))
def test_row_search_matches_brute_force_reference(seed: int) -> None:
    rng = random.Random(seed)
    profile = _profile()
    width = rng.choice((150.0, 300.0, 600.0))
    records = []
    x = 0.0
    for _ in range(rng.randrange(1, 4)):
        record = _record(rng, profile, rng.randrange(20, 160), width)
        if rng.random() < 0.6:
            record = record._replace(keep_clear=_keep_clear(rng, record, width))
        records.append((record, x))
        # Records of one row side by side, some overlapping in x (their leaders pass by later labels).
        x += rng.uniform(0.3, 1.1) * width
    expected = _reference_rows(copy.deepcopy(records), profile)
    assert any(max(rows, default=0) > 3 for rows in expected)

    placed = place_linear_label_row(records, profile=profile, track_layout="middle")

    assert [_rows(labels, record) for labels, (record, _x) in zip(placed, records)] == expected


def _placed_at(label: LinearLabel, start: float, end: float, middle: float) -> None:
    label["start"], label["end"], label["middle"] = start, end, middle


@pytest.mark.linear
@pytest.mark.parametrize("end", ("start", "end"))
def test_leader_on_an_earlier_span_end_leaves_its_rows_free(end: str) -> None:
    # Two records at one x. The later record stacks first: two labels beside the earlier record's label span, then
    # a third above both, whose leader comes down from row 3 exactly on one end of the earlier span (the label's text
    # with the room it keeps). A leader passes behind a label only inside its span, so the earlier label still
    # takes row 1; a leader that blocked the rows at a span end would push it to row 4 (OV-3734).
    profile = _profile()
    earlier = _record_of(profile, [(5000, 5100, "positive", "x" * 15)], 1000.0)
    later = _record_of(profile, [(6000, 6100, "positive", "y" * 15)] * 3, 1000.0)
    (label,) = earlier.labels
    margin = _row_label_margin_px(label)
    first, second, third = later.labels
    if end == "end":
        leader_x = float(label["end"]) + margin
        beside = (leader_x + margin + 5.0, leader_x + margin + 95.0)
    else:
        leader_x = float(label["start"]) - margin
        beside = (leader_x - margin - 95.0, leader_x - margin - 5.0)
    _placed_at(first, *beside, sum(beside) / 2)
    _placed_at(second, *beside, sum(beside) / 2)
    _placed_at(third, leader_x - 20.0, leader_x + 20.0, leader_x)
    for shape in (label, first, second, third):
        assert not shape["is_embedded"] and not shape["secondary_below"]
    records = [(earlier, 0.0), (later, 0.0)]
    assert _reference_rows(copy.deepcopy(records), profile) == [[1], [1, 2, 3]]

    placed = place_linear_label_row(records, profile=profile, track_layout="middle")

    assert [_rows(labels, record) for labels, (record, _x) in zip(placed, records)] == [[1], [1, 2, 3]]


@pytest.mark.linear
@pytest.mark.parametrize("seed", range(4))
def test_wrapped_row_search_matches_brute_force_reference(seed: int) -> None:
    rng = random.Random(100 + seed)
    profile = _profile()
    width = 200.0
    record = _record(rng, profile, 200, width)
    record = record._replace(keep_clear=_keep_clear(rng, record, width))
    row_count = 3
    for label in record.labels:
        label["wrap_row"] = rng.randrange(row_count)
    expected: dict[int, int] = {}
    for row in range(row_count):
        labels = [label for label in record.labels if label["wrap_row"] == row]
        if not labels:
            continue
        alone = record._replace(
            labels=copy.deepcopy(labels),
            max_label_height=max(float(label["height_px"]) for label in labels),
            keep_clear=record.keep_clear if row == 0 else (),
        )
        external = [label for label in labels if not label["is_embedded"]]
        expected.update(zip(map(id, external), _reference_rows([(alone, 10.0)], profile)[0]))

    placed = place_wrapped_record_labels(record, 10.0, row_count, profile=profile, track_layout="middle")

    rows = {id(label): int(label["track_id"].split("_")[1]) for label in placed if not label["is_embedded"]}
    assert rows == expected


@pytest.mark.linear
@pytest.mark.parametrize("seed", range(6))
def test_rows_by_x_answers_as_a_scan_over_held_spans(seed: int) -> None:
    # Integer ends on a short line, so that spans often touch or share an end. The index answers by its points:
    # the rows of the held spans that hold one of its points in the query, both ends included (``rows_meeting``)
    # or both left out (``rows_inside``). For a query whose ends are points, as the row search asks, that is
    # whether the spans meet, touching included.
    rng = random.Random(seed)
    spans = [(start, start + rng.randrange(0, 6), rng.randrange(1, 40)) for start in (rng.randrange(0, 30) for _ in range(80))]
    points = sorted({end for start, stop, _row in spans for end in (start, stop)})
    index = _RowsByX(points)
    held: list[tuple[int, int, int]] = []

    def rows_at(low: int, high: int, *, closed: bool) -> int:
        inside = (lambda point: low <= point <= high) if closed else (lambda point: low < point < high)
        return sum({1 << other for a, b, other in held if any(a <= point <= b and inside(point) for point in points)})

    for start, stop, row in spans:
        assert index.rows_meeting(start, stop) == sum({1 << other for a, b, other in held if a <= stop and start <= b})
        for low, high in ((start, stop), (start - 1, start), (stop, stop + 2), (start + 1, stop - 1)):
            if low > high:
                continue
            assert index.rows_meeting(low, high) == rows_at(low, high, closed=True)
            assert index.rows_inside(low, high) == rows_at(low, high, closed=False)
        index.hold(start, stop, 1 << row)
        held.append((start, stop, row))


def _python_lines(run: Callable[[], object]) -> int:
    """The Python lines ``run`` executes, each pass of a loop counted: the work it does, counted the same on every
    machine."""

    lines = 0

    def count(_frame: FrameType, event: str, _arg: object) -> object:
        nonlocal lines
        lines += event == "line"
        return count

    previous = sys.gettrace()
    sys.settrace(count)
    try:
        run()
    finally:
        sys.settrace(previous)
    return lines


@pytest.mark.linear
def test_row_search_work_grows_less_than_quadratically(monkeypatch: pytest.MonkeyPatch) -> None:
    # Two records side by side in one row, 1,000 px wide: the label rows grow with the label count, so a search
    # that tries the rows one by one does work that grows with its square (OV-3734). The index over x answers
    # each label in a walk of its tree; at four times the labels the work must stay under labels^1.5. So must the
    # points of the trees it builds: a tree over every leader built again for each label grows with the square too.
    profile = _profile()
    work: dict[int, int] = {}
    points: dict[int, int] = {}
    build = _RowsByX.__init__

    def counted_build(tree: _RowsByX, tree_points: Sequence[float]) -> None:
        points[total] += len(tree_points)
        build(tree, tree_points)

    monkeypatch.setattr(_RowsByX, "__init__", counted_build)
    for total in (1250, 5000):
        rng = random.Random(7)
        records = [(_record(rng, profile, total // 2, 1000.0), 0.0), (_record(rng, profile, total // 2, 1000.0), 500.0)]
        points[total] = 0
        work[total] = _python_lines(lambda: place_linear_label_row(records, profile=profile, track_layout="middle"))

    assert math.log(work[5000] / work[1250], 4) < 1.5, work
    assert math.log(points[5000] / points[1250], 4) < 1.5, points


def _label_shapes(rng: random.Random, count: int, x: float) -> list[LabelShape]:
    """Row labels and their leaders on integer points from ``x``: boxes in rows that touch end to end, some tilted,
    with straight, slanted, bent, one-point and missing leaders that reach across the rows."""

    shapes: list[LabelShape] = []
    for _ in range(count):
        left, row, width = x + rng.randrange(0, 40), rng.randrange(1, 8), rng.randrange(1, 12)
        bottom = -10.0 * row
        corners = [(left, bottom), (left + width, bottom), (left + width, bottom - 10.0), (left, bottom - 10.0)]
        if rng.random() < 0.2:
            corners = [(px + (bottom - py) * 0.3, py) for px, py in corners]
        anchor = float(left + rng.randrange(-2, width + 3))
        kind = rng.randrange(5)
        if kind == 0:
            leader: tuple[tuple[float, float], ...] = ((anchor, 0.0), (anchor, bottom))
        elif kind == 1:
            leader = ((anchor, 0.0), (anchor + rng.randrange(-8, 9), bottom - rng.randrange(0, 11)))
        elif kind == 2:
            bend = -float(rng.randrange(0, 80))
            leader = ((anchor, 0.0), (anchor, bend), (anchor + rng.randrange(-10, 11), bend - rng.randrange(0, 30)))
        elif kind == 3:
            leader = ((anchor, bottom),)
        else:
            leader = ()
        shapes.append(LabelShape("linear", (tuple((float(px), float(py)) for px, py in corners),), leader))
    return shapes


@pytest.mark.linear
@pytest.mark.parametrize("seed", range(12))
def test_leaders_over_earlier_labels_are_every_such_pair(seed: int) -> None:
    rng = random.Random(seed)
    records = [_label_shapes(rng, rng.randrange(0, 60), float(rng.randrange(0, 30))) for _ in range(2 + seed % 2)]

    expected = [
        position
        for position, record in enumerate(records)
        for shape in record
        for earlier in records[:position]
        for label in earlier
        if any(
            segment_intersects_polygon(segment, label.parts[0], touching=False)
            for segment in zip(shape.leader, shape.leader[1:])
        )
    ]

    assert expected
    shapes = [shape for record in records for shape in record]
    owners = [position for position, record in enumerate(records) for _shape in record]
    assert sorted(_leaders_over_earlier_labels(shapes, owners)) == expected


def _leaders(rng: random.Random, count: int) -> list[tuple[tuple[float, float], ...]]:
    """Leaders as both modes draw them: Linear columns (many at one x, on integer points so that ends touch and
    segments lie on one line), Linear leaders with a bend, Circular radial lines, and a few empty ones."""

    leaders: list[tuple[tuple[float, float], ...]] = []
    for _ in range(count):
        kind = rng.randrange(4)
        if kind == 0:
            x = float(rng.randrange(0, 40))
            leaders.append(((x, 0.0), (x, -float(rng.randrange(1, 60)))))
        elif kind == 1:
            x, bend = float(rng.randrange(0, 40)), float(rng.randrange(-20, 0))
            leaders.append(((x, 0.0), (x, bend), (x + rng.uniform(-30.0, 30.0), bend - rng.uniform(0.0, 30.0))))
        elif kind == 2:
            angle, inner = rng.uniform(0.0, 6.283), rng.uniform(100.0, 300.0)
            outer = inner + rng.uniform(5.0, 150.0)
            turn = angle + rng.uniform(-0.2, 0.2)
            leaders.append(
                (
                    (inner * math.cos(angle), inner * math.sin(angle)),
                    (outer * math.cos(angle), outer * math.sin(angle)),
                    ((outer + 10.0) * math.cos(turn), (outer + 10.0) * math.sin(turn)),
                )
            )
        else:
            leaders.append(() if rng.random() < 0.5 else ((rng.uniform(0.0, 40.0), rng.uniform(-60.0, 0.0)),))
    return leaders


@pytest.mark.parametrize("seed", range(8))
def test_crossing_pairs_are_every_crossing_pair_in_index_order(seed: int) -> None:
    leaders = _leaders(random.Random(seed), 300)

    expected = [
        (left, right)
        for left in range(len(leaders))
        for right in range(left + 1, len(leaders))
        if len(leaders[left]) >= 2 and len(leaders[right]) >= 2 and polylines_cross(leaders[left], leaders[right])
    ]

    assert expected
    assert crossing_pairs(leaders) == expected


def _fan(count: int, arc: float) -> list[tuple[tuple[float, float], ...]]:
    """``count`` Circular leaders on ``arc`` radians of a circle of 300 px: a radial line out of the circle and a
    short turn, as the packer draws them."""

    rng = random.Random(1)
    leaders = []
    for _ in range(count):
        angle = rng.uniform(0.0, arc)
        turn = angle + rng.uniform(-0.03, 0.03)
        leaders.append(
            (
                (300.0 * math.cos(angle), 300.0 * math.sin(angle)),
                (330.0 * math.cos(angle), 330.0 * math.sin(angle)),
                (345.0 * math.cos(turn), 345.0 * math.sin(turn)),
            )
        )
    return leaders


@pytest.mark.circular
def test_first_crossing_pair_costs_no_search_of_the_others() -> None:
    # The Circular packer counts crossings only up to a bound (leader_crossing_count's limit), so iter_crossing_pairs
    # finds a leader's partners only at its turn. On one arc the leader pairs grow with the square of the leaders; a
    # search that finds them all before the first yields does too. At four times the leaders, the work to the first
    # crossing must stay under leaders^1.5.
    work = {}
    for count in (500, 2000):
        fan = _fan(count, 0.5)
        work[count] = _python_lines(lambda: next(iter_crossing_pairs(fan), None))

    assert math.log(work[2000] / work[500], 4) < 1.5, work


def _row_leader_search_work(
    monkeypatch: pytest.MonkeyPatch, row: list[tuple[LinearRecordLabels, float]]
) -> dict[str, int]:
    """The Python lines that the fit count's two leader searches run on the placed ``row`` (the crossing search and
    the leaders-over-earlier-labels search), and the leader and label pairs whose boxes the second one meets."""

    starts = [x for _record, x in row]
    drawn = list(zip(place_linear_label_row(row, profile=_profile(), track_layout="middle"), starts))
    shapes = [shape for labels, x in drawn for shape in linear_label_shapes(labels, x)]
    owners = [position for position, (labels, _x) in enumerate(drawn) for _label in labels]
    work = {"leader-label pairs": 0}
    meeting = getattr(linear, "meeting_box_owners", None)

    def counted(*args: object, **kwargs: object) -> object:
        for pair in meeting(*args, **kwargs):  # type: ignore[misc]
            work["leader-label pairs"] += 1
            yield pair

    with monkeypatch.context() as patch:
        # A search without the box sweep does its work in lines alone.
        patch.setattr(linear, "meeting_box_owners", counted, raising=False)
        work["crossing lines"] = _python_lines(lambda: crossing_pairs([shape.leader for shape in shapes]))
        work["leader-label lines"] = _python_lines(lambda: _leaders_over_earlier_labels(shapes, owners))
    return work


@pytest.mark.linear
def test_row_leader_searches_grow_less_than_quadratically(monkeypatch: pytest.MonkeyPatch) -> None:
    # Two records in one row, 1,000 px wide. Linear leaders stand on the feature track and reach their label's row,
    # so they grow longer as the label rows grow with the labels, and the leaders of one column of the row stand
    # side by side. A search over fixed-size cells a leader passes through makes every two leaders of one column
    # candidates and works in proportion to their length: both grow with the square of the labels (OV-4300). At
    # four times the labels, the lines each leader search runs must stay under labels^1.5.
    profile = _profile()
    work: dict[int, dict[str, int]] = {}
    for total in (1250, 5000):
        rng = random.Random(7)
        row = [(_record(rng, profile, total // 2, 1000.0), 0.0), (_record(rng, profile, total // 2, 1000.0), 500.0)]
        work[total] = _row_leader_search_work(monkeypatch, row)

    for kind in ("crossing lines", "leader-label lines"):
        assert math.log(work[5000][kind] / work[1250][kind], 4) < 1.5, work


@pytest.mark.linear
def test_leaders_beside_earlier_labels_are_not_paired_with_them(monkeypatch: pytest.MonkeyPatch) -> None:
    # Two records at one x: the later record's labels stand on features at one place, a column of leaders, and the
    # earlier record's long labels on features 2,300 bp to the right, beside that column. Both stack into rows that
    # grow with the labels. No leader meets a label's box, so the search pairs none of them, and its work stays
    # under labels^1.5 at four times the labels.
    profile = _profile()
    work: dict[int, dict[str, int]] = {}
    for total in (200, 800):
        earlier = _record_of(profile, [(8300 + i % 7, 8310 + i % 7, "positive", "x" * 15) for i in range(total // 2)], 1000.0)
        later = _record_of(profile, [(6000 + i % 3, 6005 + i % 3, "positive", "ab") for i in range(total // 2)], 1000.0)
        for label in (*earlier.labels, *later.labels):
            label["secondary_below"] = False
        work[total] = _row_leader_search_work(monkeypatch, [(earlier, 0.0), (later, 0.0)])

    assert work[800]["leader-label pairs"] == 0, work
    assert math.log(work[800]["leader-label lines"] / work[200]["leader-label lines"], 4) < 1.5, work


def test_open_overlap_count_measures_each_label_part_once(monkeypatch: pytest.MonkeyPatch) -> None:
    # overlapping_pairs without touching measures each shape's box once and each part's box at most once, not once
    # for each pair the grid makes of them (OV-3734); a one-part shape's box is its part's.
    rng = random.Random(3)
    shapes = [shape.parts for shape in _label_shapes(rng, 200, 0.0)]
    shapes = [
        (*parts, tuple((x + 3.0, y) for x, y in parts[0])) if number % 3 == 0 else parts
        for number, parts in enumerate(shapes)
    ]
    calls = 0
    extent = fit._extent

    def counted(points: Sequence[tuple[float, float]]) -> Aabb:
        nonlocal calls
        calls += 1
        return extent(points)

    monkeypatch.setattr(fit, "_extent", counted)

    assert fit.overlapping_pairs(shapes, touching=False)
    assert calls <= len(shapes) + sum(len(parts) for parts in shapes if len(parts) > 1), calls


def test_open_overlap_count_measures_only_the_parts_a_pair_test_reaches(monkeypatch: pytest.MonkeyPatch) -> None:
    # Two equal sectors of eight parts (embedded labels) overlap at their first parts, so each pair test stops there.
    # The search measures each shape's box and those two part boxes, never the other parts of the sectors, which
    # would also keep them in memory for the whole search.
    sector = annular_sector_parts(290.0, 310.0, 30.0, 20.0)
    assert len(sector) == 8
    shapes = [tuple(tuple((x + 2000.0 * pair, y) for x, y in part) for part in sector) for pair in range(10) for _ in range(2)]
    calls = 0
    extent = fit._extent

    def counted(points: Sequence[tuple[float, float]]) -> Aabb:
        nonlocal calls
        calls += 1
        return extent(points)

    monkeypatch.setattr(fit, "_extent", counted)

    assert fit.overlapping_pairs(shapes, touching=False) == [(2 * pair, 2 * pair + 1) for pair in range(10)]
    assert calls == len(shapes) + 2 * 10, calls


def test_part_boxes_of_shapes_already_passed_are_released(monkeypatch: pytest.MonkeyPatch) -> None:
    # The search drops a shape's part boxes once its pair tests are done (`pending.pop`), so only the boxes of the
    # shape being tested stay alive: with ten far-apart pairs of eight-part sectors, at most one earlier part box is
    # alive at each measurement, not the boxes of every shape passed.
    sector = annular_sector_parts(290.0, 310.0, 30.0, 20.0)
    shapes = [tuple(tuple((x + 2000.0 * pair, y) for x, y in part) for part in sector) for pair in range(10) for _ in range(2)]
    extent = fit._extent
    earlier: list[weakref.ref[Aabb]] = []
    most_alive = 0

    def counted(points: Sequence[tuple[float, float]]) -> Aabb:
        nonlocal most_alive
        pts = list(points)
        box = extent(pts)
        if len(pts) <= 4:  # a part (a quadrilateral), not a shape's box
            most_alive = max(most_alive, sum(ref() is not None for ref in earlier))
            earlier.append(weakref.ref(box))
        return box

    monkeypatch.setattr(fit, "_extent", counted)

    assert fit.overlapping_pairs(shapes, touching=False) == [(2 * pair, 2 * pair + 1) for pair in range(10)]
    assert most_alive <= 1, most_alive
