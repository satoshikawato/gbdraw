from __future__ import annotations

import math
import random

import pytest

from gbdraw.layout.spatial import (
    Box,
    OwnedBox,
    Aabb,
    AabbIndex,
    Interval,
    IntervalIndex,
    TouchingAabbIndex,
    bounding_aabb,
    candidate_aabb_partners,
    cell_partners,
    finite_aabb,
    meeting_box_owners,
    polyline_boxes,
    segment_cells,
    split_circular_interval,
    touching_aabb_indices,
)


def _partner_pairs(bboxes: list[Aabb], padding: float = 0.0, bucket_size: float = 128.0) -> set[tuple[int, int]]:
    return {
        (idx, jdx)
        for idx, partners in enumerate(candidate_aabb_partners(bboxes, padding=padding, bucket_size=bucket_size))
        for jdx in partners
    }


def _intervals_overlap(left: Interval, right: Interval, padding: float = 0.0) -> bool:
    padded_left = Interval(left.start - padding, left.end + padding)
    return not (padded_left.end < right.start or right.end < padded_left.start)


def _bboxes_overlap(left: Aabb, right: Aabb, padding: float = 0.0) -> bool:
    return not (
        left.max_x + padding < right.min_x
        or right.max_x + padding < left.min_x
        or left.max_y + padding < right.min_y
        or right.max_y + padding < left.min_y
    )


def test_interval_and_aabb_normalize_reversed_bounds() -> None:
    assert Interval(10, 2) == Interval(2, 10)
    assert Aabb(10, 20, 1, 3) == Aabb(1, 3, 10, 20)


@pytest.mark.parametrize("position", range(4))  # min_x, min_y, max_x, max_y
@pytest.mark.parametrize("value", [float("nan"), float("inf"), float("-inf")])
def test_finite_aabb_reads_any_non_finite_bound_as_unknown(position: int, value: float) -> None:
    bounds = [0.0, 0.0, 1.0, 1.0]
    bounds[position] = value
    assert finite_aabb(*bounds) is None


def test_finite_aabb_reorders_bounds_and_keeps_a_zero_size_box() -> None:
    assert finite_aabb(3.0, 4.0, 1.0, 2.0) == Aabb(1.0, 2.0, 3.0, 4.0)
    assert finite_aabb(1.0, 1.0, 1.0, 1.0) == Aabb(1.0, 1.0, 1.0, 1.0)
    assert bounding_aabb([(1.0, 2.0), (3.0, 0.5)], 1.0) == finite_aabb(0.0, -0.5, 4.0, 3.0)
    assert bounding_aabb([(1.0, float("inf"))]) is None


@pytest.mark.parametrize("bad_bucket_size", [0, -1, float("inf")])
def test_indexes_require_positive_finite_bucket_size(bad_bucket_size: float) -> None:
    with pytest.raises(ValueError):
        IntervalIndex(bucket_size=bad_bucket_size)
    with pytest.raises(ValueError):
        AabbIndex(bucket_size=bad_bucket_size)


def test_interval_index_query_padding_and_duplicate_suppression() -> None:
    index = IntervalIndex(bucket_size=10)
    index.insert("wide", Interval(0, 25))
    index.insert("near", Interval(31, 33))
    index.insert("far", Interval(80, 90))

    assert index.query(Interval(26, 28)) == ["wide"]
    assert index.query(Interval(28, 29), padding=3) == ["wide", "near"]


def test_aabb_index_query_padding_and_duplicate_suppression() -> None:
    index = AabbIndex(bucket_size=10)
    index.insert("wide", Aabb(0, 0, 25, 25))
    index.insert("near", Aabb(31, 0, 35, 10))
    index.insert("far", Aabb(80, 80, 90, 90))

    assert index.query(Aabb(26, 3, 28, 8)) == ["wide"]
    assert index.query(Aabb(28, 3, 29, 8), padding=3) == ["wide", "near"]


def test_split_circular_interval_splits_origin_spanning_ranges() -> None:
    assert split_circular_interval(10, 20, 100) == [Interval(10, 20)]
    assert split_circular_interval(90, 12, 100) == [Interval(90, 100), Interval(0, 12)]


def test_interval_index_candidates_do_not_miss_overlapping_intervals() -> None:
    intervals = [
        Interval(0, 10),
        Interval(8, 12),
        Interval(30, 40),
        Interval(39, 45),
        Interval(-5, -1),
    ]
    index = IntervalIndex(bucket_size=7)
    for item_idx, interval in enumerate(intervals):
        index.insert(item_idx, interval)

    for query_idx, query_interval in enumerate(intervals):
        candidates = set(index.query(query_interval))
        expected = {
            item_idx
            for item_idx, interval in enumerate(intervals)
            if item_idx != query_idx and _intervals_overlap(query_interval, interval)
        }
        assert expected <= candidates - {query_idx}


def test_aabb_candidate_pairs_do_not_miss_overlapping_bboxes() -> None:
    bboxes = [
        Aabb(0, 0, 10, 10),
        Aabb(8, 2, 12, 6),
        Aabb(30, 30, 35, 35),
        Aabb(34, 34, 40, 40),
        Aabb(-5, -5, -1, -1),
    ]

    candidates = _partner_pairs(bboxes, bucket_size=7)
    expected = {
        (idx, jdx)
        for idx in range(len(bboxes))
        for jdx in range(idx + 1, len(bboxes))
        if _bboxes_overlap(bboxes[idx], bboxes[jdx])
    }

    assert expected <= candidates


def test_candidate_aabb_partners_respect_padding() -> None:
    bboxes = [
        Aabb(0, 0, 10, 10),
        Aabb(12, 0, 20, 10),
        Aabb(30, 0, 40, 10),
    ]

    assert (0, 1) not in _partner_pairs(bboxes, bucket_size=1)
    assert (0, 1) in _partner_pairs(bboxes, padding=2, bucket_size=1)
    assert (1, 2) not in _partner_pairs(bboxes, padding=2, bucket_size=1)


def test_candidate_aabb_partners_are_the_pairs_that_share_a_bucket() -> None:
    """Pair (i, j), i < j, is a candidate exactly when a bucket holds box i and meets box j grown by the padding."""
    rng = random.Random(5)
    for _ in range(300):
        bboxes = [
            Aabb(rng.uniform(-60, 60), rng.uniform(-60, 60), rng.uniform(-60, 60), rng.uniform(-60, 60))
            for _ in range(rng.randint(0, 25))
        ]
        padding = rng.choice([0.0, 1.0, 2.5, 9.0])
        size = rng.choice([1.0, 7.0, 16.0, 64.0])

        def buckets(low: float, high: float) -> range:
            return range(math.floor(low / size), math.floor(high / size) + 1)

        expected = {
            (i, j)
            for i, box in enumerate(bboxes)
            for j in range(i + 1, len(bboxes))
            if set(buckets(box.min_x, box.max_x)) & set(buckets(bboxes[j].min_x - padding, bboxes[j].max_x + padding))
            and set(buckets(box.min_y, box.max_y)) & set(buckets(bboxes[j].min_y - padding, bboxes[j].max_y + padding))
        }
        partners = list(candidate_aabb_partners(bboxes, padding=padding, bucket_size=size))
        assert len(partners) == len(bboxes)
        assert {(i, j) for i, later in enumerate(partners) for j in later} == expected


def test_aabb_index_remove_takes_an_item_out() -> None:
    index = AabbIndex(bucket_size=2.0)
    first, second = Aabb(0, 0, 5, 5), Aabb(3, 3, 9, 9)
    index.insert("a", first)
    index.insert("b", second)
    index.remove("a", first)
    assert index.query(Aabb(0.5, 0.5, 0.5, 0.5)) == []
    assert index.query(Aabb(4, 4, 4, 4)) == ["b"]
    index.insert("a", Aabb(8, 8, 8, 8))
    assert index.query(Aabb(8, 8, 8, 8)) == ["a", "b"]


def test_touching_aabb_index_equals_the_scan_as_boxes_change() -> None:
    rng = random.Random(7)

    def box() -> Aabb | None:
        if rng.random() < 0.05:
            return None
        x, y = rng.uniform(-300.0, 300.0), rng.uniform(-300.0, 300.0)
        return finite_aabb(x, y, x + rng.uniform(0.0, 40.0), y + rng.uniform(0.0, 20.0))

    index = TouchingAabbIndex.of([box() for _ in range(120)])
    for _ in range(400):
        idx = rng.randrange(len(index.boxes))
        index.replace(idx, box())
        query = box()
        if query is not None and rng.random() < 0.1:
            query = finite_aabb(-400.0, -400.0, 400.0, 400.0)
        skip = rng.choice([None, idx])
        assert index.touching(query, skip=skip) == touching_aabb_indices(index.boxes, query, skip=skip)


def test_touching_aabb_index_keeps_index_order_after_an_unknown_box_becomes_finite() -> None:
    """A box that enters the grid after later ones (unknown, then finite) still comes back in index order."""
    index = TouchingAabbIndex.of(
        [None, finite_aabb(0, 0, 1, 1), finite_aabb(2, 0, 3, 1)]
        + [finite_aabb(1000 + i * 50, 1000, 1001 + i * 50, 1001) for i in range(10)]
    )
    index.replace(0, finite_aabb(0.5, 0, 2.5, 1))
    query = finite_aabb(0, 0, 3, 1)
    assert index.touching(query) == touching_aabb_indices(index.boxes, query) == [0, 1, 2]
    assert index.touching(query, skip=1) == [0, 2]


def _cell_of(point: tuple[float, float], size: float) -> tuple[int, int]:
    return (math.floor(point[0] / size), math.floor(point[1] / size))


def test_segment_cells_cover_every_point_of_the_segment() -> None:
    rng = random.Random(11)
    for _ in range(400):
        scale = rng.choice([1.0, 64.0, 1000.0, 20000.0])
        size = rng.choice([1.0, 7.0, 64.0])
        start = (rng.uniform(-scale, scale), rng.uniform(-scale, scale))
        end = (rng.uniform(-scale, scale), rng.uniform(-scale, scale))
        if rng.random() < 0.3:  # end points on bucket lines
            start = (round(start[0] / size) * size, round(start[1] / size) * size)
            end = (round(end[0] / size) * size, end[1])
        cells = segment_cells(start, end, size)
        length = math.hypot(end[0] - start[0], end[1] - start[1])
        for step in range(0, 2001):
            t = step / 2000
            point = (start[0] + (end[0] - start[0]) * t, start[1] + (end[1] - start[1]) * t)
            assert _cell_of(point, size) in cells
        # A long segment covers a band along itself, not its whole box.
        assert len(cells) <= 4 * (length / size + 1)


def test_segment_cells_of_a_point_and_of_non_finite_points() -> None:
    assert segment_cells((64.0, 10.0), (64.0, 10.0), 64.0) == {(0, 0), (1, 0)}
    with pytest.raises(ValueError, match="finite"):
        segment_cells((0.0, 0.0), (float("nan"), 1.0), 64.0)


def _meet(first: Box | OwnedBox, second: Box | OwnedBox, clearance: float) -> bool:
    return (
        first[0] <= second[2] + clearance
        and second[0] <= first[2] + clearance
        and first[1] <= second[3] + clearance
        and second[1] <= first[3] + clearance
    )


def _random_owned_boxes(rng: random.Random, owners: int) -> list[OwnedBox]:
    boxes: list[OwnedBox] = []
    for _ in range(rng.randint(0, 40)):
        x, y = rng.choice([rng.uniform(0.0, 300.0), float(rng.randrange(0, 300, 20))]), rng.uniform(0.0, 300.0)
        width = rng.choice([0.0, rng.uniform(0.0, 40.0), rng.uniform(0.0, 300.0)])
        height = rng.choice([0.0, rng.uniform(0.0, 40.0)])
        boxes.append((x, y, x + width, y + height, rng.randrange(owners)))
    return boxes


def test_meeting_box_owners_yield_every_pair_whose_boxes_meet_once() -> None:
    rng = random.Random(17)
    for _ in range(300):
        clearance = rng.choice([0.0, 1e-9, 5.0])
        first = _random_owned_boxes(rng, 12)
        second = _random_owned_boxes(rng, 6) if rng.random() < 0.5 else None
        found = list(meeting_box_owners(first, second, clearance))
        assert len(found) == len(set(found))
        boxes = [*first, *(second or ())]
        reach = max([min(box[2] - box[0], box[3] - box[1]) for box in boxes], default=0.0) + clearance
        if second is None:
            meeting = {(min(a[4], b[4]), max(a[4], b[4])) for a in first for b in first if a[4] != b[4] and _meet(a, b, clearance)}
            assert all(left < right for left, right in found)
        else:
            meeting = {(a[4], b[4]) for a in first for b in second if _meet(a, b, clearance)}
        assert meeting <= set(found)
        # Every other pair yielded has boxes that overlap in x and whose bottoms lie within the reach.
        near = {
            (a[4], b[4])
            for a in first
            for b in (first if second is None else second)
            if _meet(a, b, clearance) or (_meet(a, (b[0], a[1], b[2], a[3]), clearance) and abs(a[1] - b[1]) <= reach)
        }
        assert all(pair in near or pair[::-1] in near for pair in found)


def test_polyline_boxes_are_small_one_way_and_cover_every_point_of_the_polyline() -> None:
    rng = random.Random(19)
    for _ in range(300):
        scale = rng.choice([1.0, 64.0, 1000.0, 20000.0])
        side = rng.choice([1.0, 7.0, 64.0] if scale <= 1000.0 else [64.0])
        points = [(rng.uniform(-scale, scale), rng.uniform(-scale, scale)) for _ in range(rng.randint(2, 5))]
        boxes = polyline_boxes(points, side)
        tol = 1e-12 * scale
        assert all(min(box[2] - box[0], box[3] - box[1]) <= side + 3e-6 for box in boxes)
        for start, end in zip(points, points[1:]):
            for step in range(0, 101):
                t = step / 100
                x, y = start[0] + (end[0] - start[0]) * t, start[1] + (end[1] - start[1]) * t
                # Up to the rounding of the point here (the boxes take the end points as given).
                assert any(box[0] - tol <= x <= box[2] + tol and box[1] - tol <= y <= box[3] + tol for box in boxes)
    assert polyline_boxes([(1.0, 2.0)], 64.0) == []
    assert polyline_boxes([(0.0, 0.0), (5.0, 10.0), (500.0, 20.0)], 64.0) == [(0.0, 0.0, 500.0, 20.0)]
    # A straight vertical leader is one box, however long.
    assert polyline_boxes([(3.0, 0.0), (3.0, -900.0), (3.0, -2000.0)], 64.0) == [(3.0, -2000.0, 3.0, 0.0)]
    with pytest.raises(ValueError, match="finite"):
        polyline_boxes([(0.0, 0.0), (float("nan"), 1.0)], 64.0)


def test_cell_partners_are_the_later_items_that_share_a_cell() -> None:
    rng = random.Random(13)
    for _ in range(200):
        inserted = [{(rng.randint(0, 5), rng.randint(0, 5)) for _ in range(rng.randint(0, 4))} for _ in range(rng.randint(0, 12))]
        queried = [{(rng.randint(0, 5), rng.randint(0, 5)) for _ in range(rng.randint(0, 4))} for _ in inserted]
        expected = [
            {j for j in range(i + 1, len(inserted)) if queried[i] & inserted[j]} for i in range(len(inserted))
        ]
        assert list(cell_partners(iter(inserted), iter(queried))) == expected


def test_aabb_index_query_segment_returns_the_boxes_along_the_segment() -> None:
    index = AabbIndex(bucket_size=10.0)
    index.insert("on", Aabb(48, 48, 52, 52))
    index.insert("corner", Aabb(90, 0, 99, 9))  # inside the segment's box, far from the segment
    index.insert("start", Aabb(0, 0, 1, 1))
    assert index.query(Aabb(0, 0, 100, 100)) == ["on", "corner", "start"]
    assert index.query_segment((0.0, 0.0), (100.0, 100.0)) == ["on", "start"]
