import copy
import math
import random
from collections.abc import Callable, Iterator
from pathlib import Path
from types import SimpleNamespace
from typing import TypeVar

import pandas as pd
import pytest
from Bio import SeqIO
from svgwrite.container import Group

import gbdraw.diagrams.circular.assemble as circular_assemble_module
import gbdraw.labels.circular as circular_labels_module
from gbdraw.api.diagram import assemble_circular_diagram_from_record
from gbdraw.canvas.circular import CircularCanvasConfigurator
from gbdraw.config.models import CircularRenderProfile, GbdrawConfig
from gbdraw.config.modify import modify_config_dict
from gbdraw.config.toml import load_config_toml
from gbdraw.auto_sizes import determine_length_parameter
from gbdraw.features.coordinates import get_strand
from gbdraw.features.colors import preprocess_color_tables
from gbdraw.features.factory import create_feature_dict
from gbdraw.features.objects import FeatureLocationPart, FeatureObject
from gbdraw.io.colors import load_default_colors, read_color_table
from gbdraw.layout.circular import calculate_feature_position_factors_circular
from gbdraw.layout.common import calculate_cds_ratio
from gbdraw.layout.spatial import Aabb, TouchingAabbIndex, touching_aabb_indices
from gbdraw.svg.circular_arcs import position_angle
from gbdraw.labels.circular import (
    angle_from_middle,
    improved_label_placement_fc,
    minimum_bbox_gap_px,
    place_labels_on_arc_fc,
    prepare_label_list,
    rearrange_labels_fc,
    x_overlap,
    y_overlap,
)
from gbdraw.labels.filtering import get_label_text, preprocess_label_filtering
from gbdraw.labels.fit import crossing_pairs
from gbdraw.labels.circular_types import CircularLabelCandidate
from gbdraw.labels.label_ink import circular_label_ink, segment_through_box
from gbdraw.labels.label_style import FeatureLabelStyle
from gbdraw.render.drawers.label_backing import feature_label_drawn_parts
from gbdraw.render.drawers.circular.features import FeaturePathGenerator
from gbdraw.render.drawers.circular.labels import LabelDrawer as CircularLabelDrawer
from gbdraw.svg.arrows import calculate_circular_arrow_length, resolve_circular_arrow_head_length_bp
from gbdraw.svg.circular_features import circular_feature_edge_radii
from gbdraw.api.assembly_inputs import CircularAssemblyInputs


def _angle_of_label(label: dict) -> float:
    return math.degrees(math.atan2(label["start_y"], label["start_x"])) % 360.0


def _angle_diff(a: float, b: float) -> float:
    return abs(((a - b + 180.0) % 360.0) - 180.0)


def _make_label(middle: float, width_px: float = 80.0, height_px: float = 14.0) -> dict:
    return {
        "middle": middle,
        "width_px": width_px,
        "height_px": height_px,
        "is_inner": False,
        "feature_middle_x": 0.0,
        "feature_middle_y": 0.0,
    }


def _count_overlaps(labels: list[dict], total_length: int) -> int:
    overlaps = 0
    for i in range(len(labels)):
        for j in range(i + 1, len(labels)):
            if y_overlap(labels[i], labels[j], total_length, 0.1) and x_overlap(labels[i], labels[j], 1):
                overlaps += 1
    return overlaps


def _count_overlaps_with_min_gap(labels: list[dict], total_length: int) -> int:
    overlaps = 0
    for i in range(len(labels)):
        for j in range(i + 1, len(labels)):
            min_gap_px = minimum_bbox_gap_px(labels[i], labels[j], base_margin_px=0.0)
            if y_overlap(labels[i], labels[j], total_length, min_gap_px) and x_overlap(labels[i], labels[j], min_gap_px):
                overlaps += 1
    return overlaps


@pytest.mark.circular
def test_circular_label_drawer_uses_label_entry_font_size() -> None:
    config_dict = load_config_toml("gbdraw.data", "config.toml")
    cfg = GbdrawConfig.from_dict(config_dict)
    label = {
        "feature_id": "circular-label-font-size",
        "label_text": "drawer_font_size_label",
        "middle": 250,
        "start_x": 100.0,
        "start_y": 0.0,
        "is_embedded": False,
        "is_inner": False,
        "font_size": 31.0,
        "font_family": "Courier New",
        "font_style": "normal",
    }

    group = CircularLabelDrawer(profile=CircularRenderProfile(cfg)).draw(
        label,
        Group(id="test"),
        int(cfg.labels.length_threshold.circular) - 1,
    )
    text = group.elements[-1]

    assert float(text.attribs["font-size"]) == pytest.approx(31.0)
    assert text.attribs["font-family"] == "Courier New"


def test_circular_label_overlap_count_index_matches_full_scan() -> None:
    total_length = 1000
    labels = [
        {
            "middle": 250,
            "start_x": 0.0,
            "start_y": 0.0,
            "width_px": 40.0,
            "height_px": 12.0,
            "is_inner": False,
        },
        {
            "middle": 252,
            "start_x": 5.0,
            "start_y": 1.0,
            "width_px": 40.0,
            "height_px": 12.0,
            "is_inner": False,
        },
        {
            "middle": 750,
            "start_x": 180.0,
            "start_y": 180.0,
            "width_px": 40.0,
            "height_px": 12.0,
            "is_inner": False,
        },
        {
            "middle": 755,
            "start_x": 183.0,
            "start_y": 183.0,
            "width_px": 40.0,
            "height_px": 12.0,
            "is_inner": False,
        },
    ]

    assert circular_labels_module._count_label_overlaps(
        labels,
        total_length,
        use_min_gap=False,
    ) == _count_overlaps(labels, total_length)
    assert circular_labels_module._count_label_overlaps(
        labels,
        total_length,
        use_min_gap=True,
    ) == _count_overlaps_with_min_gap(labels, total_length)


def _random_label_set(
    seed: int,
    *,
    max_labels: int = 12,
    widths: tuple[float, ...] = (20.0, 45.5, 80.0, 150.0, 235.2),
    heights: tuple[float, ...] = (8.0, 14.0, 17.5),
) -> tuple[list[dict], int, float]:
    """A clustered outer/inner label set with leader geometry, spacing and resolve keys."""
    rng = random.Random(seed)
    total_length = rng.choice([20000, 16569, 100000])
    radius = rng.uniform(250.0, 450.0)
    feature_radius = radius * 0.8
    centers = [rng.uniform(0, total_length) for _ in range(rng.randint(1, 4))]
    labels = []
    for _ in range(rng.randint(4, max_labels)):
        middle = (rng.choice(centers) + rng.gauss(0, total_length * 0.02)) % total_length
        is_inner = rng.random() < 0.15
        angle = math.radians(360 * middle / total_length - 90)
        label_radius = (feature_radius * 0.7 if is_inner else radius) * rng.uniform(0.97, 1.06)
        jitter = math.radians(rng.gauss(0, 4))
        feature_x, feature_y = feature_radius * math.cos(angle), feature_radius * math.sin(angle)
        middle_radius = feature_radius * 0.75 if is_inner else radius * 0.95
        label = {
            "label_text": "x",
            "middle": middle,
            "start_x": label_radius * math.cos(angle + jitter),
            "start_y": label_radius * math.sin(angle + jitter),
            "middle_x": middle_radius * math.cos(angle + rng.gauss(0, 0.03)),
            "middle_y": middle_radius * math.sin(angle + rng.gauss(0, 0.03)),
            "feature_middle_x": feature_x,
            "feature_middle_y": feature_y,
            "feature_anchor_x": feature_x + rng.gauss(0, 3),
            "feature_anchor_y": feature_y + rng.gauss(0, 3),
            "width_px": rng.choice(widths),
            "height_px": rng.choice(heights),
            "is_inner": is_inner,
            "is_embedded": False,
        }
        if rng.random() < 0.5:
            label["_spacing_px"] = rng.choice([0.0, 1.5, 3.0, 8.0])
            label["_enforce_spacing_px"] = rng.random() < 0.8
        if rng.random() < 0.4 and not is_inner:
            label["min_outer_start_radius_px"] = radius * 0.9
        labels.append(label)
    labels.sort(key=lambda label: label["middle"])
    return labels, total_length, radius


def _touching_everything(bboxes, query, *, skip=None, candidates=None) -> list[int]:
    return [idx for idx in (range(len(bboxes)) if candidates is None else candidates) if idx != skip]


def _all_index_pairs(bboxes) -> list[tuple[int, int]]:
    return [(idx, jdx) for idx in range(len(bboxes)) for jdx in range(idx + 1, len(bboxes))]


def _every_later_partner(bboxes, padding=0.0, bucket_size=128.0) -> Iterator[set[int]]:
    count = len(bboxes)
    return iter([set(range(idx + 1, count)) for idx in range(count)])


def _every_kept_index(index: TouchingAabbIndex, query, *, skip=None) -> list[int]:
    return [idx for idx in range(len(index.boxes)) if idx != skip]


@pytest.mark.circular
def test_circular_label_reach_boxes_keep_every_overlapping_peer() -> None:
    """Overlap counts over the reach-box peers equal full scans, also for tiny labels at the margins."""
    module = circular_labels_module
    checked = 0
    for seed in range(60):
        labels, total_length, _ = _random_label_set(seed, max_labels=40, widths=(0.5, 2.0, 6.0), heights=(0.5, 2.0, 5.0))
        pad = module._label_reach_pad(labels, extra_margin_px=module.LEADER_LABEL_COLLISION_MARGIN_PX)
        boxes = [module._label_reach_box(label, pad) for label in labels]
        for idx, label in enumerate(labels):
            peers = touching_aabb_indices(boxes, module._label_reach_box(label, pad), skip=idx)
            for use_min_gap in (False, True):
                full = module._count_local_label_overlaps(labels, total_length, idx, label, use_min_gap=use_min_gap)
                checked += full
                assert module._count_local_label_overlaps(
                    labels, total_length, idx, label, use_min_gap=use_min_gap, peers=peers
                ) == full
    assert checked > 0


def _dense_arc_labels(seed: int, count: int) -> tuple[list[dict], int]:
    """A dense outer label set as the legacy packer leaves it: many labels for little arc."""
    rng = random.Random(seed)
    total_length = 600000
    labels = []
    for _ in range(count):
        middle = rng.uniform(0, total_length)
        angle = math.radians(360 * middle / total_length - 90)
        labels.append(
            {
                "middle": middle,
                "feature_middle_x": 300.0 * math.cos(angle),
                "feature_middle_y": 300.0 * math.sin(angle),
                "width_px": rng.choice([20.0, 45.5, 80.0]),
                "height_px": rng.choice([8.0, 9.94]),
                "is_inner": False,
            }
        )
    arc = (0.0, 0.0, 420.0, 430.0, 0, 360, total_length)
    placed = circular_labels_module._legacy_place_labels_on_arc_fc(
        sorted(labels, key=lambda label: label["middle"]), *arc, spacing_px=0.1
    )
    return placed, total_length


@pytest.mark.circular
@pytest.mark.parametrize("seed, count", [(1, 60), (2, 150), (3, 400)])
def test_circular_legacy_optimizer_equals_its_full_passes(seed: int, count: int) -> None:
    """Visiting only labels whose own or neighbours' positions changed gives the full passes' result."""
    module = circular_labels_module
    labels, total_length = _dense_arc_labels(seed, count)
    arc = dict(center_x=0.0, center_y=0.0, x_radius=420.0, y_radius=430.0)

    def optimize(label_list: list[dict], max_iterations: int) -> list[dict]:
        return module._legacy_improved_label_placement_fc(
            label_list,
            module._LabelEllipse(total_length, arc["center_x"], arc["center_y"], arc["x_radius"], arc["y_radius"]),
            0,
            360,
            y_margin=0.1,
            max_iterations=max_iterations,
        )

    # One pass of the optimizer visits every label, so repeating single passes until one moves
    # nothing is the full-pass loop.
    full = copy.deepcopy(labels)
    for passes in range(10000):
        before = [(label["start_x"], label["start_y"]) for label in full]
        full = optimize(full, 1)
        if [(label["start_x"], label["start_y"]) for label in full] == before:
            break
    assert passes > 2
    fast = optimize(copy.deepcopy(labels), 10000)
    assert [(label["start_x"], label["start_y"]) for label in fast] == [
        (label["start_x"], label["start_y"]) for label in full
    ]


@pytest.mark.circular
def test_circular_local_overlap_count_equals_the_pair_test() -> None:
    """`_count_local_label_overlaps` (with or without kept peer bounds) counts what `_labels_overlap` says."""
    module = circular_labels_module
    for seed in range(4):
        labels, total_length = _dense_arc_labels(seed, 120)
        peer_bounds: dict = {}
        rng = random.Random(seed)
        for _ in range(40):
            idx = rng.randrange(len(labels))
            candidate = dict(labels[idx], start_x=labels[idx]["start_x"] + rng.uniform(-30.0, 30.0))
            for use_min_gap in (False, True):
                expected = sum(
                    module._labels_overlap(candidate, other, total_length, use_min_gap=use_min_gap)
                    for other_idx, other in enumerate(labels)
                    if other_idx != idx
                )
                for kept in (None, peer_bounds):
                    count = module._count_local_label_overlaps(
                        labels, total_length, idx, candidate, use_min_gap=use_min_gap, peer_bounds=kept
                    )
                    assert count == expected


@pytest.mark.circular
def test_circular_label_bounds_test_equals_the_pair_test() -> None:
    """The box test of the counts (`_label_bounds_overlap`, a twin kept for speed) equals `_labels_overlap_at`."""
    module = circular_labels_module
    agreed = {True: 0, False: 0}
    for seed in range(60):
        rng = random.Random(seed)
        labels, total_length, _ = _random_label_set(seed, max_labels=30)
        for label in labels:
            label["start_x"] += rng.choice([0.0, rng.uniform(-40.0, 40.0)])
        for _ in range(200):
            label_a, label_b = rng.choice(labels), rng.choice(labels)
            margins = rng.choice([module.PLAIN_OVERLAP_MARGINS, (rng.uniform(0.0, 12.0), rng.uniform(0.0, 12.0))])
            expected = module._labels_overlap_at(label_a, label_b, total_length, margins)
            assert (
                module._label_bounds_overlap(
                    module._label_bounds(label_a, total_length, margins),
                    module._label_bounds(label_b, total_length, margins),
                )
                == expected
            )
            agreed[expected] += 1
    assert min(agreed.values()) > 100


@pytest.mark.circular
def test_circular_pair_gaps_equal_the_pair_minimum_gap() -> None:
    """`_PairGaps` answers `minimum_bbox_gap_px` for every pair, with one spacing and with mixed spacings."""
    module = circular_labels_module
    mixed_sets = 0
    for seed in range(120):
        labels, _, _ = _random_label_set(seed, max_labels=14)
        if seed % 2 == 0:
            for label in labels:
                label["_spacing_px"], label["_enforce_spacing_px"] = 1.5, True
        for base in (None, 0.1, 2.5):
            # Without a base, the labels' own spacings decide; `_random_label_set` mixes them.
            mixed_sets += base is None and len({module._resolve_label_spacing_px(label) for label in labels}) > 1
            gaps = module._PairGaps(labels, base_margin_px=base)
            table = {
                (i, j): minimum_bbox_gap_px(labels[i], labels[j], base_margin_px=base)
                for i in range(len(labels))
                for j in range(i + 1, len(labels))
            }
            for (i, j), gap in table.items():
                assert gaps.gap(i, j) == gap
                assert gaps.gap(j, i) == gap
            assert gaps.largest == max(table.values(), default=0.0)
            # The one-pass bound pads the min-gap count (OV-730): never short, exact for one spacing.
            assert gaps.bound >= gaps.largest
            if len({module._resolve_label_spacing_px(label, base_margin_px=base) for label in labels}) <= 1:
                assert gaps.bound == gaps.largest
    assert mixed_sets > 20


@pytest.mark.circular
def test_circular_min_gap_count_of_mixed_spacings_takes_no_gap_per_pair(monkeypatch: pytest.MonkeyPatch) -> None:
    """With mixed spacings the min-gap count asks for the gaps of its candidate pairs only, not of all pairs.

    Outer labels from the legacy packer carry no spacing and inner ones from the improved
    placement carry theirs; the largest pair gap, which visits every pair, is not needed.
    """
    module = circular_labels_module
    count = 600
    labels = []
    for idx in range(count):
        angle = 2 * math.pi * idx / count
        label = {
            "middle": idx * 1000.0,
            "start_x": 2000 * math.cos(angle),
            "start_y": 2000 * math.sin(angle),
            "width_px": 30.0,
            "height_px": 8.0,
            "is_inner": idx % 2 == 1,
        }
        if idx % 2:
            label["_spacing_px"], label["_enforce_spacing_px"] = 1.5, True
        labels.append(label)
    gaps = 0
    original = module.minimum_bbox_gap_px

    def counting(*args: object, **kwargs: object) -> float:
        nonlocal gaps
        gaps += 1
        return original(*args, **kwargs)

    monkeypatch.setattr(module, "minimum_bbox_gap_px", counting)
    overlaps = module._count_label_overlaps(labels, count * 1000, use_min_gap=True)
    monkeypatch.setattr(module, "minimum_bbox_gap_px", original)
    assert overlaps == sum(
        module._labels_overlap(labels[i], labels[j], count * 1000, use_min_gap=True)
        for i in range(count)
        for j in range(i + 1, count)
    )
    assert gaps < count * (count - 1) // 2 // 10


def _pile_label_set(seed: int, count: int, center: float, spread: float) -> tuple[list[dict], int, float]:
    """`_random_label_set` with every feature moved into `center` +/- `spread` (fractions of the record)."""
    rng = random.Random(seed)
    labels, total_length, radius = _random_label_set(seed, max_labels=count)
    feature_radius = radius * 0.8
    for label in labels:
        label["middle"] = ((center + rng.uniform(-spread, spread)) % 1.0) * total_length
        angle = math.radians(360 * label["middle"] / total_length - 90)
        label_radius = (feature_radius * 0.7 if label["is_inner"] else radius) * rng.uniform(0.97, 1.06)
        label["start_x"], label["start_y"] = label_radius * math.cos(angle), label_radius * math.sin(angle)
        label["feature_middle_x"] = label["feature_anchor_x"] = feature_radius * math.cos(angle)
        label["feature_middle_y"] = label["feature_anchor_y"] = feature_radius * math.sin(angle)
    labels.sort(key=lambda label: label["middle"])
    return labels, total_length, radius


# Label sets for the comparisons with direct computations: clustered sets, a dense pile, and a pile across the origin.
_PLACEMENT_CASES = [
    *((seed, lambda seed: _random_label_set(seed, max_labels=12)) for seed in range(4)),
    (11, lambda seed: _pile_label_set(seed, 10, 0.4, 0.01)),
    (12, lambda seed: _pile_label_set(seed, 14, 0.0, 0.01)),
    (18, lambda seed: _random_label_set(seed, max_labels=8)),  # moves a single label between two requests
]


def _placement_runs(seed: int, make: Callable[[int], tuple[list[dict], int, float]]) -> tuple[list[dict], ...]:
    """Arc placement, improved placement and the hemisphere refinement of one label set."""
    module = circular_labels_module
    rng = random.Random(seed)
    labels, total_length, radius = make(seed)
    x_radius, y_radius = radius * 1.05, radius * 1.1
    arc = (0.0, 0.0, x_radius, y_radius, 0, 360, total_length)
    placed = module.place_labels_on_arc_fc(copy.deepcopy(labels), *arc, spacing_px=rng.choice([None, 0.5, 2.0]))
    improved = module.improved_label_placement_fc(
        copy.deepcopy(placed),
        module._LabelEllipse(total_length, 0.0, 0.0, x_radius, y_radius),
        0,
        360,
        max_iterations=rng.choice([3, 60]),
        spacing_px=rng.choice([None, 1.0]),
    )
    refined = module._refine_labels_to_preferred_hemisphere(
        copy.deepcopy(labels), module._LabelEllipse(total_length, 0.0, 0.0, x_radius, y_radius)
    )
    return placed, improved, refined


@pytest.mark.circular
def test_circular_improved_placement_skips_only_evaluations_that_move_nothing(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Skipping settled label evaluations gives the result of evaluating every label in every pass."""
    module = circular_labels_module
    original = module._SettledEvaluations.needs_evaluation
    skipped = 0

    def counting(self: object, label_idx: int) -> bool:
        nonlocal skipped
        needed = original(self, label_idx)
        skipped += not needed
        return needed

    monkeypatch.setattr(module._SettledEvaluations, "needs_evaluation", counting)
    skipping = [_placement_runs(*case)[1] for case in _PLACEMENT_CASES]
    monkeypatch.setattr(module._SettledEvaluations, "needs_evaluation", lambda self, label_idx: True)
    assert [_placement_runs(*case)[1] for case in _PLACEMENT_CASES] == skipping
    assert skipped > 0


@pytest.mark.circular
def test_circular_improved_placement_pair_cache_equals_recounts(monkeypatch: pytest.MonkeyPatch) -> None:
    """At every request, the overlapping pairs kept for unchanged positions equal a fresh recount."""
    module = circular_labels_module
    positions = module._label_positions
    count_pairs = module._overlapping_label_pairs
    recounts: list[list[tuple[int, int]]] = []
    call: list[tuple[int, dict]] = []  # the arguments of the last recount (same for every request of one run)
    requests: list[tuple[int, list[tuple[int, int]] | None]] = []  # (recounts so far, fresh recount of that moment)
    keys: list[tuple[tuple[float, float], ...]] = []

    def counting(labels: list[dict], total_length: int, **kwargs: object) -> Iterator[tuple[int, int]]:
        pairs = list(count_pairs(labels, total_length, **kwargs))  # type: ignore[arg-type]
        if getattr(kwargs["margins"], "__name__", "") == "pair_margins":  # improved placement's own request
            call[:] = [(total_length, kwargs)]
            recounts.append(pairs)
        return iter(pairs)

    def recording(labels: list[dict]) -> tuple[tuple[float, float], ...]:
        # `overlapping_pairs` is the only reader, so this runs once per request, before it answers from its cache.
        fresh = list(count_pairs(labels, call[0][0], **call[0][1])) if call else None  # type: ignore[arg-type]
        requests.append((len(recounts), fresh))
        keys.append(positions(labels))
        return keys[-1]

    monkeypatch.setattr(module, "_label_positions", recording)
    monkeypatch.setattr(module, "_overlapping_label_pairs", counting)
    results = []
    for case in _PLACEMENT_CASES:
        call.clear()
        first = len(requests)
        results.append(_placement_runs(*case)[1])
        run = requests[first:]
        for (_, fresh), (answered, _) in zip(run, [*run[1:], (len(recounts), None)]):
            assert fresh is None or recounts[answered - 1] == fresh  # the answer after this request's recount, if any
    assert any(key == before for before, key in zip(keys, keys[1:]))  # some request was answered from the cache
    moved = [
        sum(a != b for a, b in zip(before, key)) for before, key in zip(keys, keys[1:]) if len(before) == len(key)
    ]
    assert 1 in moved  # one label moved between two requests
    monkeypatch.setattr(module, "_label_positions", lambda labels: (object(),))  # never equal: always recount
    assert [_placement_runs(*case)[1] for case in _PLACEMENT_CASES] == results


@pytest.mark.circular
def test_circular_placement_peer_lookups_equal_full_scans(monkeypatch: pytest.MonkeyPatch) -> None:
    """The placement passes give the same labels when every peer lookup (`_LabelPeers.near`) returns every label."""
    module = circular_labels_module
    pruned = [_placement_runs(*case) for case in _PLACEMENT_CASES]
    monkeypatch.setattr(
        module._LabelPeers,
        "near",
        lambda self, box, *, skip=None: [idx for idx in range(len(self._index.boxes)) if idx != skip],
    )
    scanned = [_placement_runs(*case) for case in _PLACEMENT_CASES]
    assert scanned == pruned


@pytest.mark.circular
def test_circular_label_peers_follow_moved_labels() -> None:
    """Counts over `_LabelPeers.near` equal full scans while labels move and join."""
    module = circular_labels_module
    checked = 0
    for seed in range(40):
        rng = random.Random(seed)
        labels, total_length, _ = _random_label_set(seed, max_labels=40)
        pad = module._reach_pad(module._PairGaps(labels).largest)
        peers = module._LabelPeers.of(labels[:-3], pad)
        for label in labels[-3:]:
            peers.add(label)
        for _ in range(30):
            idx = rng.randrange(len(labels))
            labels[idx] = dict(labels[idx], start_x=labels[idx]["start_x"] + rng.gauss(0, 20))
            if rng.random() < 0.05:
                labels[idx]["start_y"] = float("nan")
            peers.move(idx, labels[idx])
            probe = labels[rng.randrange(len(labels))]
            near = peers.near(peers.box(probe))
            for use_min_gap in (False, True):
                full = module._count_local_label_overlaps(labels, total_length, -1, probe, use_min_gap=use_min_gap)
                checked += full
                assert module._count_local_label_overlaps(
                    labels, total_length, -1, probe, use_min_gap=use_min_gap, peers=near
                ) == full
    assert checked > 0


@pytest.mark.circular
@pytest.mark.parametrize("use_min_gap", [False, True])
def test_circular_overlap_count_holds_no_pair_set(use_min_gap: bool) -> None:
    """Counting a pile of labels holds neither all pairs nor a box per pair margin (OV-1937).

    The widths differ, so the min-gap margin differs from pair to pair.
    """
    import tracemalloc

    module = circular_labels_module
    labels = [
        {
            "middle": float(idx),
            "start_x": 300.0 + (idx % 7),
            "start_y": float(idx % 11),
            "width_px": 400.0 + 0.37 * (idx % 97),
            "height_px": 9.0,
        }
        for idx in range(900)
    ]
    module._count_label_overlaps(labels, 10000, use_min_gap=use_min_gap)  # fills the bounded offset caches
    tracemalloc.start()
    try:
        count = module._count_label_overlaps(labels, 10000, use_min_gap=use_min_gap)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert count == sum(
        module._labels_overlap(labels[i], labels[j], 10000, use_min_gap=use_min_gap)
        for i in range(len(labels))
        for j in range(i + 1, len(labels))
    )
    assert peak < 4 * 2**20


@pytest.mark.circular
def test_circular_moved_label_overlap_count_equals_the_full_recount() -> None:
    """The cluster relaxation counts a candidate from the current pairs; it must equal a full recount."""
    module = circular_labels_module
    checked = 0
    for seed in range(80):
        rng = random.Random(1000 + seed)
        # Odd seeds use tiny labels, where only the reach pad keeps a margin-wide gap covered.
        sizes = {"widths": (0.5, 2.0, 6.0), "heights": (0.5, 2.0, 5.0)} if seed % 2 else {}
        labels, total_length, _ = _random_label_set(seed, max_labels=40, **sizes)
        margins = {
            (i, j): module.minimum_bbox_gap_px(labels[i], labels[j], base_margin_px=rng.choice([0.1, 1.5, 4.0]))
            for i in range(len(labels))
            for j in range(i + 1, len(labels))
        }
        max_margin = max(margins.values(), default=0.0)

        def overlaps(label_i: dict, label_j: dict, i: int, j: int) -> bool:
            margin = margins[(i, j)]
            return module.y_overlap(label_i, label_j, total_length, margin) and module.x_overlap(
                label_i, label_j, minimum_margin=margin
            )

        def pairs(label_list: list[dict]) -> list[tuple[int, int]]:
            candidates = module._candidate_label_pairs(label_list, total_length, padding=max_margin)
            return [(i, j) for i, j in sorted(candidates) if overlaps(label_list[i], label_list[j], i, j)]

        counter = module._MovedLabelOverlaps(labels, pairs(labels), overlaps, module._reach_pad(max_margin))
        for _ in range(12):
            start = rng.randrange(len(labels))
            span = range(start, min(len(labels), start + rng.randint(1, 8)))
            picked = set(span) | {rng.randrange(len(labels)) for _ in range(rng.randint(0, 2))}
            moved = {}
            for idx in picked:
                label = dict(labels[idx])
                shift = 25.0 if seed % 2 == 0 else 4.0
                label["start_x"] += rng.gauss(0, shift)
                label["start_y"] += rng.gauss(0, shift)
                if rng.random() < 0.03:
                    label["start_x"] = float("nan")
                moved[idx] = label
            full = len(pairs([moved.get(idx, label) for idx, label in enumerate(labels)]))
            checked += full
            assert counter.count_after_move(moved) == full
            for cap in {0, max(full - 1, 0), full, full + 1}:
                capped = counter.count_after_move(moved, cap=cap)
                assert capped == full if full <= cap else capped > cap
    assert checked > 0


@pytest.mark.circular
@pytest.mark.parametrize(("seed", "max_labels"), [(0, 12), (1, 12), (2, 12), (9, 12), (5, 24)])
def test_circular_label_peer_pruning_keeps_every_count(
    seed: int, max_labels: int, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The reach-box peer pruning must not change a count: same placements as scanning every label.

    The unpruned run replaces every grid lookup of these stages with all labels: the module's box
    scans and pair broad phase, and the leader collision grid (`TouchingAabbIndex.touching`, kept
    up to date by `_LeaderReachIndexes.moved`), so a stale leader grid shows (seed 5 with 24 labels
    moves a label whose old grid boxes miss a peer). The hemisphere refinement's grid has its own
    test below.
    """
    labels, total_length, radius = _random_label_set(seed, max_labels=max_labels)
    spacing_px = random.Random(seed).choice([None, 0.0, 1.5, 4.0])
    module = circular_labels_module

    def place() -> str:
        resolved = module._resolve_label_leader_line_collisions(
            module.assign_leader_start_points(copy.deepcopy(labels), total_length),
            total_length,
            margin_px=module.LEADER_LABEL_COLLISION_MARGIN_PX,
            step_deg=module.LEADER_LABEL_SHIFT_STEP_DEG,
            max_shift_deg=module.LEADER_LABEL_MAX_SHIFT_DEG,
            max_passes=module.LEADER_LABEL_MAX_PASSES,
            min_order_gap_deg=module.LABEL_MIN_ORDER_GAP_DEG,
        )
        improved = improved_label_placement_fc(
            copy.deepcopy(labels),
            module._LabelEllipse(total_length, 0.0, 0.0, radius, radius),
            0,
            360,
            spacing_px=spacing_px,
        )
        polish_input = copy.deepcopy(labels)
        for label in polish_input:
            label["angle_unwrapped"] = math.degrees(math.atan2(label["start_y"], label["start_x"]))
        polished = module._polish_total_leader_distance(
            polish_input, module._LabelEllipse(total_length, 0.0, 0.0, radius, radius)
        )
        return repr((resolved, improved, polished))

    pruned = place()
    monkeypatch.setattr(module, "touching_aabb_indices", _touching_everything)
    monkeypatch.setattr(module, "touching_aabb_pairs", _all_index_pairs)
    monkeypatch.setattr(module, "candidate_aabb_partners", _every_later_partner)
    monkeypatch.setattr(TouchingAabbIndex, "touching", _every_kept_index)
    assert place() == pruned


@pytest.mark.circular
@pytest.mark.parametrize(("seed", "max_labels"), [(36, 12), (5, 24), (36, 24), (16, 40)])
def test_circular_hemisphere_refinement_peer_grid_keeps_every_peer(
    seed: int, max_labels: int, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The hemisphere refinement's kept peer grid, updated as labels move, equals scanning every label.

    Each case moves at least two labels, so a grid left stale by `_LabelPeers.move` changes the result.
    """
    module = circular_labels_module
    labels, total_length, radius = _random_label_set(seed, max_labels=max_labels)
    placed = module.place_labels_on_arc_fc(copy.deepcopy(labels), 0.0, 0.0, radius, radius, 0, 360, total_length)
    moves = 0
    original = module._HemisphereRefine._apply_shift

    def counting(self: object, focus: object, shift: object) -> None:
        nonlocal moves
        moves += 1
        original(self, focus, shift)

    monkeypatch.setattr(module._HemisphereRefine, "_apply_shift", counting)

    def refine() -> str:
        refined = module._refine_labels_to_preferred_hemisphere(
            copy.deepcopy(placed), module._LabelEllipse(total_length, 0.0, 0.0, radius, radius)
        )
        return repr(refined)

    pruned = refine()
    assert moves >= 2
    monkeypatch.setattr(TouchingAabbIndex, "touching", _every_kept_index)
    assert refine() == pruned


@pytest.mark.circular
def test_circular_fixed_radius_overlap_pass_keeps_order_reach_and_radii() -> None:
    """Seven crowded labels whose start points lie past the 22-degree cap of the inner fallback.

    The order clamp lifts labels past their reach to keep the order gap, and a neighbour move stops
    at the order gap; the positions pin both. A non-neighbour move also stops at its bounds here,
    where it could not have moved either label.
    """
    module = circular_labels_module
    total_length, radius, cap = 100000, 400.0, 22.0
    # (middle, start angle in degrees, width, height)
    plain = [
        (43892.9, 95.9, 150.0, 14.0),
        (43898.6, 95.9, 150.0, 14.0),
        (43903.2, 96.0, 40.0, 8.0),
        (43907.0, 96.0, 40.0, 14.0),
        (43908.9, 96.0, 40.0, 8.0),
        (43911.4, 96.0, 150.0, 14.0),
        (43918.7, 96.0, 80.0, 14.0),
    ]
    labels = []
    for middle, start_deg, width, height in plain:
        label = _make_label(middle, width, height)
        label["start_x"] = radius * math.cos(math.radians(start_deg))
        label["start_y"] = radius * math.sin(math.radians(start_deg))
        labels.append(label)
    keys = [sorted(label) for label in labels]

    result = module._resolve_outer_label_overlaps_with_fixed_radii(list(labels), total_length, max_angle_shift_deg=cap)

    assert [id(label) for label in result] == [id(label) for label in labels]
    assert [sorted(label) for label in result] == keys
    angles = [math.degrees(math.atan2(label["start_y"], label["start_x"])) for label in result]
    for previous, angle in zip(angles, angles[1:]):
        assert angle - previous >= module.LABEL_MIN_ORDER_GAP_DEG - 1e-9
    for label, angle in zip(result, angles):
        assert abs(angle - position_angle(label["middle"], total_length)) <= cap + 1e-9
        assert math.hypot(label["start_x"], label["start_y"]) == pytest.approx(radius, abs=1e-9)
    assert [value for label in result for value in (label["start_x"], label["start_y"])] == pytest.approx(
        [
            179.0134895652219,
            357.70682206757283,
            143.5789187946314,
            373.34313182080183,
            105.4519793918566,
            385.84955622928925,
            65.62432836013859,
            394.58009013035706,
            1.345157625673596,
            399.99773818230784,
            -0.40016902414597094,
            399.99979983089,
            -0.7492345031864699,
            399.9992983089586,
        ],
        rel=1e-12,
        abs=1e-9,
    )


@pytest.mark.circular
def test_circular_fixed_radius_overlap_pass_stops_when_a_pass_leaves_every_angle_unchanged(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Three labels in a 5-degree reach whose moves cancel out within the fourth pass.

    Every later pass would repeat that pass, so the run stops there instead of at the 120-pass cap,
    with the start points that the 120 passes gave.
    """
    module = circular_labels_module
    total_length, radius, cap = 100000, 150.0, 5.0
    labels = []
    for middle, width, height in [(56970.5, 150.0, 8.0), (57820.1, 40.0, 14.0), (58952.6, 150.0, 14.0)]:
        label = _make_label(middle, width, height)
        label["start_x"] = radius * math.cos(math.radians(position_angle(middle, total_length)))
        label["start_y"] = radius * math.sin(math.radians(position_angle(middle, total_length)))
        labels.append(label)
    passes = 0
    candidate_pairs = module._candidate_label_pairs

    def counting(labels: list[dict], total_length: int, padding: float) -> Iterator[tuple[int, int]]:
        nonlocal passes
        passes += 1  # once per pass, for its non-neighbour pairs
        return candidate_pairs(labels, total_length, padding=padding)

    monkeypatch.setattr(module, "_candidate_label_pairs", counting)

    result = module._resolve_outer_label_overlaps_with_fixed_radii(labels, total_length, max_angle_shift_deg=cap)

    assert passes == 4
    assert [value for label in result for value in (label["start_x"], label["start_y"])] == pytest.approx(
        [
            -51.53371091944852,
            140.86971512312613,
            -70.77267299157299,
            132.25440921809707,
            -90.75108003464531,
            119.43299993111367,
        ],
        rel=1e-12,
        abs=1e-9,
    )


def test_segments_through_rect_interior_counts_every_crossing_segment() -> None:
    box = (0.0, 0.0, 10.0, 10.0)
    crossing = [((-5.0, 5.0), (15.0, 5.0)), ((5.0, -5.0), (5.0, 15.0))]  # two leader segments, both through
    on_edges = [((-5.0, 0.0), (15.0, 0.0)), ((10.0, -5.0), (10.0, 15.0))]  # along the bottom and right edges

    assert circular_labels_module._segments_through_rect_interior(crossing, box) == 2
    assert circular_labels_module._segments_through_rect_interior(crossing + on_edges, box) == 2
    assert circular_labels_module._segments_through_rect_interior(on_edges, box) == 0
    assert circular_labels_module._segments_through_rect_interior(crossing, (5.0, 5.0, 5.0, 5.0)) == 0
    assert circular_labels_module._segment_intersects_rect_interior(*crossing[0], box)
    assert not circular_labels_module._segment_intersects_rect_interior(*on_edges[0], box)


def test_circular_leader_crossing_count_keeps_pairs_with_non_finite_points() -> None:
    """A non-finite leader coordinate must not drop a crossing pair from the broad phase."""
    # A NaN sort key used to leave this order unsorted, so the x sweep stopped at the far
    # segment before reaching the one that crosses the first.
    segments = [
        ((0.0, 0.0), (10.0, 10.0)),
        ((50.0, 0.0), (60.0, 10.0)),
        ((float("nan"), 5.0), (6.0, 7.0)),
        ((5.0, 10.0), (8.0, 0.0)),
    ]
    expected = sum(
        circular_labels_module._segments_properly_intersect(segments[idx], segments[jdx])
        for idx in range(len(segments))
        for jdx in range(idx + 1, len(segments))
    )

    assert circular_labels_module._count_leader_line_intersections([], primary_segments=segments) == expected


def _sum_leader_length(labels: list[dict]) -> float:
    return sum(
        math.hypot(
            float(label.get("leader_start_x", label["start_x"])) - float(label["middle_x"]),
            float(label.get("leader_start_y", label["start_y"])) - float(label["middle_y"]),
        )
        for label in labels
    )


def _bbox_clearance_between_labels(label1: dict, label2: dict, total_length: int) -> float:
    min_x1, max_x1 = circular_labels_module._label_x_bounds(label1, minimum_margin=0.0)
    min_y1, max_y1 = circular_labels_module._label_y_bounds(label1, total_length, minimum_margin=0.0)
    min_x2, max_x2 = circular_labels_module._label_x_bounds(label2, minimum_margin=0.0)
    min_y2, max_y2 = circular_labels_module._label_y_bounds(label2, total_length, minimum_margin=0.0)
    gap_x = max(0.0, min_x2 - max_x1, min_x1 - max_x2)
    gap_y = max(0.0, min_y2 - max_y1, min_y1 - max_y2)
    if gap_x > 0.0 and gap_y > 0.0:
        return math.hypot(gap_x, gap_y)
    return max(gap_x, gap_y)


def _minimum_pair_bbox_clearance(labels: list[dict], total_length: int) -> float:
    min_clearance = float("inf")
    for idx in range(len(labels)):
        for jdx in range(idx + 1, len(labels)):
            min_clearance = min(
                min_clearance,
                _bbox_clearance_between_labels(labels[idx], labels[jdx], total_length),
            )
    return min_clearance


def _label_bbox_min_radius(label: dict, total_length: int) -> float:
    min_x, max_x = circular_labels_module._label_x_bounds(label, minimum_margin=0.0)
    min_y, max_y = circular_labels_module._label_y_bounds(label, total_length, minimum_margin=0.0)
    closest_x = min(max(0.0, min_x), max_x)
    closest_y = min(max(0.0, min_y), max_y)
    return math.hypot(closest_x, closest_y)


def _label_bbox_boundary_min_clearance_against_features(
    label: dict,
    total_length: int,
    feature_intervals: list[tuple[float, float, float]],
    *,
    samples_per_edge: int = 25,
) -> float:
    min_x, max_x = circular_labels_module._label_x_bounds(label, minimum_margin=0.0)
    min_y, max_y = circular_labels_module._label_y_bounds(label, total_length, minimum_margin=0.0)
    if max_x <= min_x + 1e-9 or max_y <= min_y + 1e-9:
        return float("inf")

    min_clearance = float("inf")
    sample_count = max(3, int(samples_per_edge))
    for idx in range(sample_count):
        t = float(idx) / float(sample_count - 1)
        x = min_x + ((max_x - min_x) * t)
        y = min_y + ((max_y - min_y) * t)
        boundary_points = ((x, min_y), (x, max_y), (min_x, y), (max_x, y))

        for point_x, point_y in boundary_points:
            point_radius = math.hypot(point_x, point_y)
            point_position = ((math.degrees(math.atan2(point_y, point_x)) + 90.0) % 360.0) / 360.0 * float(total_length)
            required_feature_outer = circular_labels_module._max_outer_feature_radius_at_position(
                feature_intervals,
                point_position,
                total_length,
            )
            required_radius = required_feature_outer + circular_labels_module.MIN_OUTER_LABEL_TEXT_CLEARANCE_PX
            min_clearance = min(min_clearance, point_radius - required_radius)

    return min_clearance


def _count_half_plane_mismatches(labels: list[dict], total_length: int, axis_neutral_deg: float = 8.0) -> int:
    mismatch_count = 0
    for label in labels:
        feature_middle_x = float(label.get("feature_middle_x", 0.0))
        if abs(feature_middle_x) > 1e-6:
            preferred_half = 1 if feature_middle_x > 0 else -1
        else:
            target_angle = (360.0 * (label["middle"] / total_length) - 90.0) % 360.0
            vertical_axis_distance = min(_angle_diff(target_angle, 90.0), _angle_diff(target_angle, 270.0))
            if vertical_axis_distance <= axis_neutral_deg:
                continue
            preferred_half = 1 if math.cos(math.radians(target_angle)) >= 0 else -1

        start_x = float(label["start_x"])
        if abs(start_x) <= 1.0:
            continue
        actual_half = 1 if start_x > 0 else -1
        if actual_half != preferred_half:
            mismatch_count += 1
    return mismatch_count


def _target_delta_unwrapped(label: dict, total_length: int) -> float:
    angle = label.get("angle_unwrapped")
    if angle is None:
        angle = _angle_of_label(label)
    target = label.get("target_angle_unwrapped", 360.0 * (label["middle"] / total_length) - 90.0)
    return abs(angle - target)


def _label_unwrapped_angle_for_order_test(label: dict, total_length: int) -> float:
    angle = math.atan2(label["start_y"], label["start_x"])
    target = (2.0 * math.pi * (label["middle"] / total_length)) - (0.5 * math.pi)
    return angle + (2.0 * math.pi) * round((target - angle) / (2.0 * math.pi))


def _load_mjenmv_external_labels_with_config(
    *,
    strandedness: bool = True,
    resolve_overlaps: bool = False,
    track_type: str = "tuckin",
    allow_inner_labels: bool = False,
    label_blacklist: str = "",
) -> tuple[list[dict], int, GbdrawConfig]:
    input_path = Path(__file__).parent / "test_inputs" / "MjeNMV.gbk"
    record = SeqIO.read(str(input_path), "genbank")

    config_dict = load_config_toml("gbdraw.data", "config.toml")
    config_dict = modify_config_dict(
        config_dict,
        {
            "labels.circular.scope": (
                "both" if allow_inner_labels else "outer"
            ),
            "canvas.strandedness": strandedness,
            "canvas.circular.track_type": track_type,
            "canvas.resolve_overlaps": resolve_overlaps,
            "labels.filtering.blacklist_keywords": [item.strip() for item in str(label_blacklist).split(',') if item.strip()],
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)

    default_colors = load_default_colors("", "default")
    color_table = None
    color_table, default_colors = preprocess_color_tables(color_table, default_colors)
    label_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())

    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        label_filtering,
    )

    labels = prepare_label_list(
        feature_dict,
        len(record.seq),
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
    ).labels
    external_labels = [label for label in labels if not label.get("is_embedded")]
    return external_labels, len(record.seq), cfg


def _load_mjenmv_external_labels_without_blacklist() -> tuple[list[dict], int]:
    external_labels, total_length, _ = _load_mjenmv_external_labels_with_config(
        strandedness=True,
        resolve_overlaps=False,
        track_type="tuckin",
        label_blacklist="",
    )
    return external_labels, total_length


_Loaded = TypeVar("_Loaded")


def _with_pair_overlap_calls(load: Callable[[], _Loaded]) -> tuple[_Loaded, int]:
    """Run ``load`` and count the label pair overlap tests it makes.

    Counts the axis tests ``x_overlap`` and ``y_overlap`` and the box test ``_label_bounds_overlap``,
    which inlines its interval tests (OV-870), so a pair test counts once or twice.
    """
    calls = 0
    originals = {
        name: getattr(circular_labels_module, name) for name in ("x_overlap", "y_overlap", "_label_bounds_overlap")
    }

    def counting(original):
        def wrapper(*args, **kwargs):
            nonlocal calls
            calls += 1
            return original(*args, **kwargs)

        return wrapper

    for name, original in originals.items():
        setattr(circular_labels_module, name, counting(original))
    try:
        loaded = load()
    finally:
        for name, original in originals.items():
            setattr(circular_labels_module, name, original)
    return loaded, calls


# The crowded MjeNMV inner fixture kept one overlapping pair (hypothetical protein / tyrosine
# recombinase next to the origin) from OV-1366, when it could no longer spread by wrapping past the
# origin, until its labels were laid out in their drawn boxes (OV-165): none now, drawn or modelled.
MJENMV_INNER_TUCKIN_OVERLAPS = 0


@pytest.fixture(scope="module")
def mjenmv_inner_tuckin_labels() -> tuple[list[dict], int, GbdrawConfig, int]:
    (external_labels, total_length, cfg), pair_overlap_calls = _with_pair_overlap_calls(
        lambda: _load_mjenmv_external_labels_with_config(
            strandedness=True,
            resolve_overlaps=False,
            track_type="tuckin",
            allow_inner_labels=True,
            label_blacklist="",
        )
    )
    return external_labels, total_length, cfg, pair_overlap_calls


@pytest.mark.parametrize(
    ("head_length_ratio", "shaft_width_ratio", "expected_short"),
    # The 1 kb record's Auto head is capped at half the thickness, so only a narrow shaft's extension makes it
    # longer than the 20 bp segment (1.4 x the thickness, where ratio 1.0 is 1.0 x).
    [(1.0, 1.0, False), (2.0, 1.0, True), ("auto", 0.1, True)],
)
def test_circular_label_fit_uses_drawer_head_span_and_anchors_on_its_outline(
    monkeypatch: pytest.MonkeyPatch,
    head_length_ratio: str | float,
    shaft_width_ratio: float,
    expected_short: bool,
) -> None:
    total_length = 1000
    segment_start = 100
    segment_end = 120
    config_dict = modify_config_dict(
        load_config_toml("gbdraw.data", "config.toml"),
        {
            "canvas.strandedness": False,
            "canvas.resolve_overlaps": True,
            "canvas.circular.track_type": "middle",
            "labels.circular.scope": "outer",
            "objects.features.arrow_geometry.head_length_ratio": head_length_ratio,
            "objects.features.arrow_geometry.shaft_width_ratio": shaft_width_ratio,
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)
    radius = float(cfg.canvas.circular.radius)
    track_ratio = float(cfg.canvas.circular.track_ratio)
    length_param = determine_length_parameter(
        total_length,
        cfg.labels.length_threshold.circular,
    )
    track_ratio_factor = float(
        cfg.canvas.circular.track_ratio_factors[length_param][0]
    )
    cds_ratio, offset = calculate_cds_ratio(
        track_ratio,
        length_param,
        track_ratio_factor,
    )
    drawer = FeaturePathGenerator(
        radius=radius,
        total_length=total_length,
        track_ratio=track_ratio,
        cds_ratio=cds_ratio,
        offset=offset,
        track_type="middle",
        strandedness=False,
        track_id=0,
        head_length_ratio=head_length_ratio,
        shaft_width_ratio=shaft_width_ratio,
    )
    drawer_head_span = drawer._resolved_arrow_length("positive", None)
    assert ((segment_end - segment_start) < drawer_head_span) is expected_short

    feature = FeatureObject(
        feature_id="feature_000000001",
        location=[
            FeatureLocationPart(
                "block",
                "001",
                "positive",
                segment_start,
                segment_end,
                True,
            )
        ],
        is_directional=None,
        color="#cccccc",
        note="",
        label_text="head span",
        coordinates=[],
        type="CDS",
        qualifiers={},
        glyph_kind="arrow",
    )
    candidate = CircularLabelCandidate(
        stable_id=feature.feature_id,
        input_order=0,
        text="head span",
        font_family=cfg.objects.text.font_family,
        font_size=10.0,
        font_style="normal",
        width_px=100.0,
        height_px=10.0,
        feature_type="CDS",
        strand="positive",
        track_id=0,
        directional=True,
        segment_start_bp=float(segment_start),
        segment_end_bp=float(segment_end),
        segment_middle_bp=0.5 * (segment_start + segment_end),
        segment_span_bp=float(segment_end - segment_start),
        feature_coordinates=((float(segment_start), float(segment_end)),),
    )
    resolved_label_spans: list[float] = []
    real_resolver = circular_labels_module.resolve_circular_arrow_head_length_bp

    def recording_resolver(*args, **kwargs) -> float:
        resolved = real_resolver(*args, **kwargs)
        resolved_label_spans.append(resolved)
        return resolved

    monkeypatch.setattr(
        circular_labels_module,
        "resolve_circular_arrow_head_length_bp",
        recording_resolver,
    )
    labels = prepare_label_list(
        {feature.feature_id: feature},
        total_length,
        radius,
        track_ratio,
        CircularRenderProfile(cfg),
        _candidate_cache={"candidates": (candidate,)},
    ).labels

    assert resolved_label_spans == pytest.approx([drawer_head_span])
    assert len(labels) == 1
    label = labels[0]
    anchor_radius = math.hypot(
        float(label["feature_anchor_x"]),
        float(label["feature_anchor_y"]),
    )
    # The leader starts on the outline the drawer draws at the label's angle: inside the head, which narrows toward
    # its tip, that lies between the centre and the lane's outer edge (OV-3641), whether the arrow is all head or not.
    from tests.test_circular_outside_features_slot import _outline

    (_kind, path_d, *_rest), = drawer.generate_circular_gene_path(feature)
    outline = _outline(path_d)
    anchor = (float(label["feature_anchor_x"]), float(label["feature_anchor_y"]))
    assert min(
        math.hypot(x1 + t * (x2 - x1) - anchor[0], y1 + t * (y2 - y1) - anchor[1])
        for (x1, y1), (x2, y2) in zip(outline, outline[1:] + outline[:1])
        for t in [max(0.0, min(1.0, ((anchor[0] - x1) * (x2 - x1) + (anchor[1] - y1) * (y2 - y1)) / (((x2 - x1) ** 2 + (y2 - y1) ** 2) or 1.0)))]
    ) < 0.05
    assert float(label["feature_center_radius_px"]) < anchor_radius < float(label["feature_outer_radius_px"])


def _load_hmmtdna_external_labels(*, label_font_size: float = 22.0) -> tuple[list[dict], int]:
    external_labels, total_length, _ = _load_hmmtdna_external_labels_with_config(
        label_font_size=label_font_size,
        strandedness=True,
        resolve_overlaps=False,
        track_type="tuckin",
    )
    return external_labels, total_length


def _load_hmmtdna_external_labels_with_config(
    *,
    label_font_size: float = 22.0,
    strandedness: bool = True,
    resolve_overlaps: bool = False,
    track_type: str = "tuckin",
) -> tuple[list[dict], int, GbdrawConfig]:
    input_path = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    record = SeqIO.read(str(input_path), "genbank")

    config_dict = load_config_toml("gbdraw.data", "config.toml")
    config_dict = modify_config_dict(
        config_dict,
        {
            "labels.circular.scope": "outer",
            "canvas.strandedness": strandedness,
            "canvas.circular.track_type": track_type,
            "canvas.resolve_overlaps": resolve_overlaps,
            "labels.font_size.short": label_font_size,
            "labels.font_size.long": label_font_size,
            "labels.font_size.linear.short": label_font_size,
            "labels.font_size.linear.long": label_font_size,
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)

    default_colors = load_default_colors("", "default")
    color_table = None
    color_table, default_colors = preprocess_color_tables(color_table, default_colors)
    label_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())

    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        label_filtering,
    )

    labels = prepare_label_list(
        feature_dict,
        len(record.seq),
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
    ).labels
    external_labels = [label for label in labels if not label.get("is_embedded")]
    return external_labels, len(record.seq), cfg


def _load_hmmtdna_external_labels_with_feature_width(
    *,
    feature_width: float,
    label_font_size: float = 14.0,
    strandedness: bool = False,
    resolve_overlaps: bool = True,
    track_type: str = "middle",
) -> tuple[list[dict], int, GbdrawConfig, float]:
    input_path = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    record = SeqIO.read(str(input_path), "genbank")

    config_dict = load_config_toml("gbdraw.data", "config.toml")
    config_dict = modify_config_dict(
        config_dict,
        {
            "labels.circular.scope": "outer",
            "canvas.strandedness": strandedness,
            "canvas.circular.track_type": track_type,
            "canvas.resolve_overlaps": resolve_overlaps,
            "labels.font_size.short": label_font_size,
            "labels.font_size.long": label_font_size,
            "labels.font_size.linear.short": label_font_size,
            "labels.font_size.linear.long": label_font_size,
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)

    default_colors = load_default_colors("", "default")
    color_table = None
    color_table, default_colors = preprocess_color_tables(color_table, default_colors)
    label_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())

    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        label_filtering,
    )

    canvas_config = CircularCanvasConfigurator(
        output_prefix="tmp",
        profile=CircularRenderProfile(cfg),
        legend="left",
        gb_record=record,
    )

    feature_track_ratio_factor_override = float(feature_width) / (
        float(canvas_config.radius) * float(canvas_config.track_ratio)
    )
    default_anchor_px, default_arc_outer_px = circular_assemble_module._default_outer_label_arena(
        geometry=canvas_config.geometry(),
        cfg=canvas_config.profile.config,
        strandedness=canvas_config.profile.strandedness,
    )
    if default_arc_outer_px < default_anchor_px:
        default_anchor_px, default_arc_outer_px = default_arc_outer_px, default_anchor_px
    outer_arena = (default_anchor_px, default_arc_outer_px)

    labels = prepare_label_list(
        feature_dict,
        len(record.seq),
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
        outer_arena=outer_arena,
        feature_track_ratio_factor_override=feature_track_ratio_factor_override,
    ).labels
    external_labels = [label for label in labels if not label.get("is_embedded")]
    return external_labels, len(record.seq), cfg, feature_track_ratio_factor_override


def _load_nc001879_external_labels_with_priority_and_color_table(
    *,
    allow_inner_labels: bool = False,
    strandedness: bool = True,
    resolve_overlaps: bool = False,
    track_type: str = "tuckin",
) -> tuple[list[dict], int, GbdrawConfig]:
    input_path = Path(__file__).parent / "test_inputs" / "NC_001879.gbk"
    color_table_path = Path(__file__).parent / "test_inputs" / "2025-09-19_chloroplast.tsv"
    record = SeqIO.read(str(input_path), "genbank")

    qualifier_priority_df = pd.DataFrame(
        [
            {"feature_type": "CDS", "priorities": "gene,product,locus_tag,protein_id,old_locus_tag,note"},
            {"feature_type": "rRNA", "priorities": "gene,product,locus_tag,note"},
            {"feature_type": "tRNA", "priorities": "gene,product,locus_tag,note"},
            {"feature_type": "tmRNA", "priorities": "gene,product,locus_tag,note"},
            {"feature_type": "ncRNA", "priorities": "gene,product,locus_tag,note"},
        ],
        columns=["feature_type", "priorities"],
    )

    config_dict = load_config_toml("gbdraw.data", "config.toml")
    config_dict = modify_config_dict(
        config_dict,
        {
            "labels.circular.scope": (
                "both" if allow_inner_labels else "outer"
            ),
            "canvas.strandedness": strandedness,
            "canvas.circular.track_type": track_type,
            "canvas.resolve_overlaps": resolve_overlaps,
        },
    )
    config_dict["labels"]["filtering"]["qualifier_priority_df"] = qualifier_priority_df
    cfg = GbdrawConfig.from_dict(config_dict)

    default_colors = load_default_colors("", "default")
    color_table_df = read_color_table(str(color_table_path))
    color_table, default_colors = preprocess_color_tables(color_table_df, default_colors)
    label_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())

    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        label_filtering,
    )

    labels = prepare_label_list(
        feature_dict,
        len(record.seq),
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
    ).labels
    external_labels = [label for label in labels if not label.get("is_embedded")]
    return external_labels, len(record.seq), cfg


def _load_nc001879_outer_labels_with_priority_and_color_table(
    *,
    allow_inner_labels: bool = False,
    strandedness: bool = True,
    resolve_overlaps: bool = False,
    track_type: str = "tuckin",
) -> tuple[list[dict], int, GbdrawConfig]:
    external_labels, total_length, cfg = _load_nc001879_external_labels_with_priority_and_color_table(
        allow_inner_labels=allow_inner_labels,
        strandedness=strandedness,
        resolve_overlaps=resolve_overlaps,
        track_type=track_type,
    )
    outer_labels = [label for label in external_labels if not label.get("is_inner")]
    return outer_labels, total_length, cfg


def _load_nc001454_labels_with_inner_resolve(
    *,
    label_font_size: float = 14.0,
    strandedness: bool = False,
    resolve_overlaps: bool = True,
    track_type: str = "tuckin",
) -> tuple[list[dict], int, GbdrawConfig, dict]:
    input_path = Path(__file__).parent / "test_inputs" / "NC_001454.1.gbk"
    record = SeqIO.read(str(input_path), "genbank")

    config_dict = load_config_toml("gbdraw.data", "config.toml")
    config_dict = modify_config_dict(
        config_dict,
        {
            "labels.circular.scope": "both",
            "canvas.strandedness": strandedness,
            "canvas.circular.track_type": track_type,
            "canvas.resolve_overlaps": resolve_overlaps,
            "labels.font_size.short": label_font_size,
            "labels.font_size.long": label_font_size,
            "labels.font_size.linear.short": label_font_size,
            "labels.font_size.linear.long": label_font_size,
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)

    default_colors = load_default_colors("", "default")
    color_table = None
    color_table, default_colors = preprocess_color_tables(color_table, default_colors)
    label_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())

    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        label_filtering,
    )

    labels = prepare_label_list(
        feature_dict,
        len(record.seq),
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
    ).labels
    return labels, len(record.seq), cfg, feature_dict


def _load_nc001454_external_labels_with_inner_resolve(
    *,
    label_font_size: float = 14.0,
    strandedness: bool = False,
    resolve_overlaps: bool = True,
    track_type: str = "tuckin",
) -> tuple[list[dict], int, GbdrawConfig, dict]:
    labels, total_length, cfg, feature_dict = _load_nc001454_labels_with_inner_resolve(
        label_font_size=label_font_size,
        strandedness=strandedness,
        resolve_overlaps=resolve_overlaps,
        track_type=track_type,
    )
    external_labels = [label for label in labels if not label.get("is_embedded")]
    return external_labels, total_length, cfg, feature_dict


def _load_nc001454_outer_labels_without_inner_resolve(
    *,
    label_font_size: float = 14.0,
    strandedness: bool = True,
    resolve_overlaps: bool = False,
    track_type: str = "tuckin",
) -> tuple[list[dict], int, GbdrawConfig]:
    input_path = Path(__file__).parent / "test_inputs" / "NC_001454.1.gbk"
    record = SeqIO.read(str(input_path), "genbank")

    config_dict = load_config_toml("gbdraw.data", "config.toml")
    config_dict = modify_config_dict(
        config_dict,
        {
            "labels.circular.scope": "outer",
            "canvas.strandedness": strandedness,
            "canvas.circular.track_type": track_type,
            "canvas.resolve_overlaps": resolve_overlaps,
            "labels.font_size.short": label_font_size,
            "labels.font_size.long": label_font_size,
            "labels.font_size.linear.short": label_font_size,
            "labels.font_size.linear.long": label_font_size,
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)

    default_colors = load_default_colors("", "default")
    color_table = None
    color_table, default_colors = preprocess_color_tables(color_table, default_colors)
    label_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())

    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        label_filtering,
    )

    labels = prepare_label_list(
        feature_dict,
        len(record.seq),
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
    ).labels
    external_labels = [label for label in labels if not label.get("is_embedded")]
    outer_labels = [label for label in external_labels if not label.get("is_inner")]
    return outer_labels, len(record.seq), cfg


def _make_legend_collision_fixture() -> tuple[list[dict], int, SimpleNamespace, SimpleNamespace]:
    total_length = 4000
    labels = [
        {
            "middle": 1000,
            "start_x": 250.0,
            "start_y": 0.0,
            "middle_x": 180.0,
            "middle_y": 0.0,
            "feature_middle_x": 120.0,
            "feature_middle_y": 0.0,
            "width_px": 80.0,
            "height_px": 20.0,
            "is_inner": False,
            "is_embedded": False,
        }
    ]
    canvas_config = SimpleNamespace(
        legend_position="upper_right",
        legend_offset_x=760.0,
        legend_offset_y=460.0,
        total_width=1000.0,
        total_height=1000.0,
        offset_x=500.0,
        offset_y=500.0,
    )
    legend_config = SimpleNamespace(
        legend_width=120.0,
        legend_height=120.0,
        color_rect_size=20.0,
        local_bounds=Aabb(0.0, 0.0, 120.0, 120.0),
    )
    return labels, total_length, canvas_config, legend_config


def _make_order_sensitive_legend_collision_fixture() -> tuple[list[dict], int, SimpleNamespace, SimpleNamespace]:
    total_length = 4000
    radius = 250.0
    labels = [
        {
            "middle": 1000,
            "start_x": radius * math.cos(0.0),
            "start_y": radius * math.sin(0.0),
            "middle_x": 180.0,
            "middle_y": 0.0,
            "feature_middle_x": 120.0,
            "feature_middle_y": 0.0,
            "width_px": 30.0,
            "height_px": 14.0,
            "is_inner": False,
            "is_embedded": False,
        },
        {
            "middle": 1051,
            "start_x": radius * math.cos(0.08),
            "start_y": radius * math.sin(0.08),
            "middle_x": 180.0,
            "middle_y": 0.0,
            "feature_middle_x": 120.0,
            "feature_middle_y": 0.0,
            "width_px": 30.0,
            "height_px": 14.0,
            "is_inner": False,
            "is_embedded": False,
        },
    ]
    canvas_config = SimpleNamespace(
        legend_position="upper_right",
        legend_offset_x=730.0,
        legend_offset_y=520.0,
        total_width=1000.0,
        total_height=1000.0,
        offset_x=500.0,
        offset_y=500.0,
    )
    legend_config = SimpleNamespace(
        legend_width=120.0,
        legend_height=60.0,
        color_rect_size=20.0,
        local_bounds=Aabb(0.0, 0.0, 120.0, 60.0),
    )
    return labels, total_length, canvas_config, legend_config


def _fixture_legend_bounds(
    canvas_config: SimpleNamespace,
    legend_config: SimpleNamespace,
) -> Aabb:
    return legend_config.local_bounds.translated(
        canvas_config.legend_offset_x,
        canvas_config.legend_offset_y,
    )


def _make_label_leader_collision_fixture() -> tuple[list[dict], int]:
    """Return a minimal pair with a reproducible label-vs-leader collision."""
    total_length = 16569
    labels = [
        {
            "label_text": "tRNA-Gly",
            "middle": 10024.0,
            "start_x": -283.0202696366569,
            "start_y": 377.70662320104606,
            "middle_x": -281.28144819583736,
            "middle_y": 362.69543300936743,
            "feature_middle_x": -266.2517031780199,
            "feature_middle_y": 343.3154848747775,
            "feature_anchor_x": -266.2517031780199,
            "feature_anchor_y": 343.3154848747775,
            "width_px": 67.2,
            "height_px": 14.0,
            "is_inner": False,
            "is_embedded": False,
        },
        {
            "label_text": "NADH dehydrogenase subunit 3",
            "middle": 10231.0,
            "start_x": -355.20979826148726,
            "start_y": 374.414669818108,
            "middle_x": -338.77430088295495,
            "middle_y": 372.40950724473345,
            "feature_middle_x": -262.435772218122,
            "feature_middle_y": 288.4917077842585,
            "feature_anchor_x": -274.9014713984828,
            "feature_anchor_y": 302.1950639040108,
            "width_px": 235.2,
            "height_px": 14.0,
            "is_inner": False,
            "is_embedded": False,
        },
    ]
    return labels, total_length


def test_place_labels_stays_near_feature_angle_for_sparse_labels() -> None:
    total_length = 16569
    labels = [
        _make_label(100),
        _make_label(3000),
        _make_label(6000),
        _make_label(10000),
        _make_label(14000),
        _make_label(16000),
    ]

    placed = place_labels_on_arc_fc(
        labels,
        center_x=0.0,
        center_y=0.0,
        x_radius=430.0,
        y_radius=430.0,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
    )

    for label in placed:
        expected = angle_from_middle(label["middle"], total_length)
        actual = _angle_of_label(label)
        assert _angle_diff(actual, expected) <= 5.0


def test_improved_label_placement_limits_angle_drift_under_density() -> None:
    total_length = 16569
    label_radius = 430.0
    feature_radius = 390.0
    labels = [_make_label(11800 + i * 110, width_px=92.0) for i in range(8)]

    for label in labels:
        angle = angle_from_middle(label["middle"], total_length)
        label["feature_middle_x"] = feature_radius * math.cos(math.radians(angle))
        label["feature_middle_y"] = feature_radius * math.sin(math.radians(angle))

    placed = place_labels_on_arc_fc(
        labels,
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
    )
    improved = improved_label_placement_fc(
        placed,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
    )

    for label in improved:
        expected = angle_from_middle(label["middle"], total_length)
        actual = _angle_of_label(label)
        assert _angle_diff(actual, expected) <= 26.0


def test_improved_label_placement_resolves_dense_cluster_overlaps() -> None:
    total_length = 16569
    label_radius = 430.0
    feature_radius = 390.0
    labels = [_make_label(3600 + i * 85, width_px=82.0) for i in range(7)]

    for label in labels:
        angle = angle_from_middle(label["middle"], total_length)
        label["feature_middle_x"] = feature_radius * math.cos(math.radians(angle))
        label["feature_middle_y"] = feature_radius * math.sin(math.radians(angle))

    placed = place_labels_on_arc_fc(
        labels,
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
    )
    improved = improved_label_placement_fc(
        placed,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
    )

    assert _count_overlaps(improved, total_length) == 0


def test_circular_label_spacing_override_increases_bbox_clearance() -> None:
    total_length = 16569
    label_radius = 430.0
    feature_radius = 390.0
    labels = [_make_label(3600 + i * 85, width_px=82.0) for i in range(7)]

    for label in labels:
        angle = angle_from_middle(label["middle"], total_length)
        label["feature_middle_x"] = feature_radius * math.cos(math.radians(angle))
        label["feature_middle_y"] = feature_radius * math.sin(math.radians(angle))

    placed_default = place_labels_on_arc_fc(
        copy.deepcopy(labels),
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
        spacing_px=3.0,
    )
    improved_default = improved_label_placement_fc(
        placed_default,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
        spacing_px=3.0,
    )

    placed_wide = place_labels_on_arc_fc(
        copy.deepcopy(labels),
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
        spacing_px=12.0,
    )
    improved_wide = improved_label_placement_fc(
        placed_wide,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
        spacing_px=12.0,
    )

    assert {label["_spacing_px"] for label in placed_wide} == {12.0}
    assert {label["_spacing_px"] for label in improved_wide} == {12.0}
    assert _count_overlaps(improved_default, total_length) == 0
    assert _count_overlaps(improved_wide, total_length) == 0
    assert _minimum_pair_bbox_clearance(improved_wide, total_length) >= _minimum_pair_bbox_clearance(
        improved_default,
        total_length,
    )


def test_circular_inner_label_spacing_override_increases_bbox_clearance() -> None:
    total_length = 16569
    label_radius = 320.0
    feature_radius = 360.0
    labels = [_make_label(3600 + i * 85, width_px=82.0) for i in range(7)]

    for label in labels:
        label["is_inner"] = True
        angle = angle_from_middle(label["middle"], total_length)
        label["feature_middle_x"] = feature_radius * math.cos(math.radians(angle))
        label["feature_middle_y"] = feature_radius * math.sin(math.radians(angle))

    placed_default = place_labels_on_arc_fc(
        copy.deepcopy(labels),
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
        spacing_px=3.0,
    )
    improved_default = improved_label_placement_fc(
        placed_default,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
        spacing_px=3.0,
    )

    placed_wide = place_labels_on_arc_fc(
        copy.deepcopy(labels),
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
        spacing_px=12.0,
    )
    improved_wide = improved_label_placement_fc(
        placed_wide,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
        spacing_px=12.0,
    )

    assert {label["_spacing_px"] for label in placed_wide} == {12.0}
    assert {label["_spacing_px"] for label in improved_wide} == {12.0}
    assert _count_overlaps(improved_default, total_length) == 0
    assert _count_overlaps(improved_wide, total_length) == 0
    assert _minimum_pair_bbox_clearance(improved_wide, total_length) >= _minimum_pair_bbox_clearance(
        improved_default,
        total_length,
    )


def test_improved_label_placement_preserves_feature_order() -> None:
    total_length = 16569
    label_radius = 430.0
    feature_radius = 390.0
    labels = [_make_label(2200 + i * 70, width_px=84.0) for i in range(10)]

    for label in labels:
        angle = angle_from_middle(label["middle"], total_length)
        label["feature_middle_x"] = feature_radius * math.cos(math.radians(angle))
        label["feature_middle_y"] = feature_radius * math.sin(math.radians(angle))

    placed = place_labels_on_arc_fc(
        labels,
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
    )
    improved = improved_label_placement_fc(
        placed,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
    )

    unwrapped_angles = [label["angle_unwrapped"] for label in improved]
    assert all(unwrapped_angles[i] < unwrapped_angles[i + 1] for i in range(len(unwrapped_angles) - 1))


def test_improved_label_placement_prefers_same_half_plane_when_overlap_tied() -> None:
    total_length = 20000
    label_radius = 430.0
    feature_radius = 390.0
    n = 12
    width_px = 120.0
    height_px = 24.0
    center = 18402
    spread = 60
    middles = [(center + int((idx - (n // 2)) * spread / n)) % total_length for idx in range(n)]
    labels = [_make_label(middle, width_px=width_px, height_px=height_px) for middle in middles]

    for label in labels:
        angle = angle_from_middle(label["middle"], total_length)
        label["feature_middle_x"] = feature_radius * math.cos(math.radians(angle))
        label["feature_middle_y"] = feature_radius * math.sin(math.radians(angle))

    placed = place_labels_on_arc_fc(
        labels,
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
    )
    improved = improved_label_placement_fc(
        placed,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
    )

    assert _count_overlaps(improved, total_length) == 0
    assert _count_half_plane_mismatches(improved, total_length) <= 2


def test_improved_label_placement_prefers_shorter_leaders_when_overlap_tied() -> None:
    total_length = 20000
    label_radius = 430.0
    feature_radius = 390.0
    middles = [2500, 2700, 2900]
    labels: list[dict] = []
    for middle in middles:
        target_angle = angle_from_middle(middle, total_length)
        shifted_angle = target_angle + 8.0
        labels.append(
            {
                "middle": middle,
                "width_px": 68.0,
                "height_px": 16.0,
                "is_inner": False,
                "middle_x": label_radius * math.cos(math.radians(target_angle)),
                "middle_y": label_radius * math.sin(math.radians(target_angle)),
                "start_x": label_radius * math.cos(math.radians(shifted_angle)),
                "start_y": label_radius * math.sin(math.radians(shifted_angle)),
                "feature_middle_x": feature_radius * math.cos(math.radians(target_angle)),
                "feature_middle_y": feature_radius * math.sin(math.radians(target_angle)),
            }
        )

    before_overlaps = _count_overlaps(labels, total_length)
    before_sum = _sum_leader_length(labels)
    improved = improved_label_placement_fc(
        [label.copy() for label in labels],
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
    )

    after_overlaps = _count_overlaps(improved, total_length)
    after_sum = _sum_leader_length(improved)
    unwrapped_angles = [label["angle_unwrapped"] for label in improved]

    assert after_overlaps <= before_overlaps
    assert all(unwrapped_angles[i] < unwrapped_angles[i + 1] for i in range(len(unwrapped_angles) - 1))
    assert after_sum < before_sum


def test_rearrange_labels_legacy_prefers_same_half_plane_when_overlap_tied() -> None:
    total_length = 200000
    feature_radius = 390.0
    n = 80
    width_px = 220.0
    height_px = 22.0
    center = 100000
    spread = 6000
    middles = [(center + int((idx - (n // 2)) * spread / n)) % total_length for idx in range(n)]
    labels: list[dict] = []
    for middle in middles:
        angle = angle_from_middle(middle, total_length)
        labels.append(
            {
                "middle": middle,
                "width_px": width_px,
                "height_px": height_px,
                "is_inner": False,
                "feature_middle_x": feature_radius * math.cos(math.radians(angle)),
                "feature_middle_y": feature_radius * math.sin(math.radians(angle)),
            }
        )

    config_dict = load_config_toml("gbdraw.data", "config.toml")
    cfg = GbdrawConfig.from_dict(config_dict)
    rearranged = rearrange_labels_fc(
        labels,
        feature_radius,
        total_length,
        "long",
        cfg,
        strands="separate",
        is_outer=True,
        inner_labels_enabled=False,
    )

    assert _count_overlaps(rearranged, total_length) == 0
    assert _count_half_plane_mismatches(rearranged, total_length) <= 1


def test_dense_triplet_keeps_center_label_closest_to_feature() -> None:
    total_length = 16569
    label_radius = 430.0
    feature_radius = 390.0
    labels = [
        _make_label(2450, width_px=92.0),
        _make_label(2520, width_px=92.0),
        _make_label(2590, width_px=92.0),
    ]

    for label in labels:
        angle = angle_from_middle(label["middle"], total_length)
        label["feature_middle_x"] = feature_radius * math.cos(math.radians(angle))
        label["feature_middle_y"] = feature_radius * math.sin(math.radians(angle))

    placed = place_labels_on_arc_fc(
        labels,
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
    )
    improved = improved_label_placement_fc(
        placed,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
    )

    left_delta = _target_delta_unwrapped(improved[0], total_length)
    middle_delta = _target_delta_unwrapped(improved[1], total_length)
    right_delta = _target_delta_unwrapped(improved[2], total_length)
    assert middle_delta <= left_delta + 0.05
    assert middle_delta <= right_delta + 0.05


def test_dense_mito_triplet_respects_minimum_bbox_gap() -> None:
    total_length = 16569
    label_radius = 430.0
    feature_radius = 390.0
    labels = [
        _make_label(12160, width_px=86.0),
        _make_label(12205, width_px=86.0),
        _make_label(12250, width_px=86.0),
    ]

    for label in labels:
        angle = angle_from_middle(label["middle"], total_length)
        label["feature_middle_x"] = feature_radius * math.cos(math.radians(angle))
        label["feature_middle_y"] = feature_radius * math.sin(math.radians(angle))

    placed = place_labels_on_arc_fc(
        labels,
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
    )
    improved = improved_label_placement_fc(
        placed,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
    )

    assert _count_overlaps_with_min_gap(improved, total_length) == 0


def test_dense_wide_labels_expand_search_beyond_default_shift() -> None:
    total_length = 16569
    label_radius = 430.0
    feature_radius = 390.0
    labels = [
        _make_label(7500, width_px=260.0, height_px=24.0),
        _make_label(7560, width_px=260.0, height_px=24.0),
        _make_label(7620, width_px=260.0, height_px=24.0),
    ]

    for label in labels:
        angle = angle_from_middle(label["middle"], total_length)
        label["feature_middle_x"] = feature_radius * math.cos(math.radians(angle))
        label["feature_middle_y"] = feature_radius * math.sin(math.radians(angle))

    placed = place_labels_on_arc_fc(
        labels,
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
    )
    improved = improved_label_placement_fc(
        placed,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
        max_angle_shift_deg=25.0,
    )

    deltas = [_target_delta_unwrapped(label, total_length) for label in improved]
    assert max(deltas) > 0.5
    assert _count_overlaps_with_min_gap(improved, total_length) == 0


def test_dense_chain_cluster_moves_neighbor_labels_together() -> None:
    total_length = 16569
    label_radius = 430.0
    feature_radius = 390.0
    labels = [
        _make_label(1585, width_px=180.0, height_px=24.0),
        _make_label(1625, width_px=260.0, height_px=28.0),
        _make_label(1665, width_px=180.0, height_px=20.0),
        _make_label(1705, width_px=320.0, height_px=16.0),
        _make_label(1745, width_px=260.0, height_px=16.0),
        _make_label(1785, width_px=320.0, height_px=20.0),
        _make_label(1825, width_px=220.0, height_px=24.0),
        _make_label(1865, width_px=120.0, height_px=20.0),
        _make_label(1905, width_px=220.0, height_px=24.0),
    ]

    for label in labels:
        angle = angle_from_middle(label["middle"], total_length)
        label["feature_middle_x"] = feature_radius * math.cos(math.radians(angle))
        label["feature_middle_y"] = feature_radius * math.sin(math.radians(angle))

    placed = place_labels_on_arc_fc(
        labels,
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
    )
    improved = improved_label_placement_fc(
        placed,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
        max_angle_shift_deg=25.0,
    )

    assert _count_overlaps_with_min_gap(improved, total_length) == 0


def test_wraparound_dense_cluster_resolves_after_target_reset_retry() -> None:
    total_length = 16569
    label_radius = 430.0
    feature_radius = 390.0
    middles = [146, 182, 320, 367, 446, 460, 16136, 16215, 16347, 16429, 16500, 16505]
    widths = [174.4, 192.1, 91.3, 159.4, 217.5, 188.7, 105.9, 112.3, 170.8, 199.2, 100.4, 197.7]
    heights = [26.7, 22.9, 28.7, 27.7, 26.5, 24.8, 29.4, 24.0, 25.9, 26.4, 20.8, 20.1]
    labels = [_make_label(m, width_px=w, height_px=h) for m, w, h in zip(middles, widths, heights)]

    for label in labels:
        angle = angle_from_middle(label["middle"], total_length)
        label["feature_middle_x"] = feature_radius * math.cos(math.radians(angle))
        label["feature_middle_y"] = feature_radius * math.sin(math.radians(angle))

    placed = place_labels_on_arc_fc(
        labels,
        center_x=0.0,
        center_y=0.0,
        x_radius=label_radius,
        y_radius=label_radius,
        start_angle=0.0,
        end_angle=360.0,
        total_length=total_length,
    )
    improved = improved_label_placement_fc(
        placed,
        circular_labels_module._LabelEllipse(total_length, 0.0, 0.0, label_radius, label_radius),
        start_angle=0.0,
        end_angle=360.0,
        max_angle_shift_deg=25.0,
    )

    assert _count_overlaps_with_min_gap(improved, total_length) == 0


def test_mjenmv_dense_labels_without_blacklist_have_no_outer_overlaps() -> None:
    external_labels, total_length = _load_mjenmv_external_labels_without_blacklist()
    assert len(external_labels) == 108
    assert _count_overlaps(external_labels, total_length) == 0


def test_mjenmv_inner_dense_keeps_y_overlap_calls_under_regression_cap(
    mjenmv_inner_tuckin_labels: tuple[list[dict], int, GbdrawConfig, int],
) -> None:
    external_labels, total_length, _, y_overlap_calls = mjenmv_inner_tuckin_labels

    inner_labels = [label for label in external_labels if label.get("is_inner")]
    assert len(inner_labels) >= circular_labels_module.DENSE_INNER_RELAX_MIN_LABELS
    assert _count_overlaps(inner_labels, total_length) == MJENMV_INNER_TUCKIN_OVERLAPS
    assert y_overlap_calls < 8000000


def test_mjenmv_external_labels_with_inner_are_middle_sorted(
    mjenmv_inner_tuckin_labels: tuple[list[dict], int, GbdrawConfig, int],
) -> None:
    external_labels, _total_length, _, _y_overlap_calls = mjenmv_inner_tuckin_labels

    assert external_labels
    assert any(label.get("is_inner") for label in external_labels)
    assert any(not label.get("is_inner") for label in external_labels)
    assert all(
        float(external_labels[idx]["middle"]) <= float(external_labels[idx + 1]["middle"])
        for idx in range(len(external_labels) - 1)
    )


def test_mjenmv_inner_dense_wsv209_stays_near_wsv267_after_refine(
    mjenmv_inner_tuckin_labels: tuple[list[dict], int, GbdrawConfig, int],
) -> None:
    external_labels, total_length, _, _y_overlap_calls = mjenmv_inner_tuckin_labels
    inner_labels = [label for label in external_labels if label.get("is_inner")]
    assert inner_labels
    assert _count_overlaps(inner_labels, total_length) == MJENMV_INNER_TUCKIN_OVERLAPS

    wsv267 = next((label for label in inner_labels if label.get("label_text") == "wsv267-like protein"), None)
    wsv209 = next((label for label in inner_labels if label.get("label_text") == "wsv209-like protein"), None)
    assert wsv267 is not None
    assert wsv209 is not None

    angle_diff = _angle_diff(_angle_of_label(wsv267), _angle_of_label(wsv209))
    assert angle_diff <= 40.0


def test_mjenmv_inner_strict_rebalance_keeps_current_hemisphere_mismatch_cap(
    mjenmv_inner_tuckin_labels: tuple[list[dict], int, GbdrawConfig, int],
) -> None:
    external_labels, total_length, _, _y_overlap_calls = mjenmv_inner_tuckin_labels
    inner_labels = [label for label in external_labels if label.get("is_inner")]
    assert inner_labels
    assert _count_overlaps(inner_labels, total_length) == MJENMV_INNER_TUCKIN_OVERLAPS

    mismatch_count, _ = circular_labels_module._hemisphere_mismatch_metrics(inner_labels, total_length)
    # 9 before OV-1366; 0 since the solver chain also keeps the labels within one turn (OV-1376).
    assert mismatch_count == 0


def test_mjenmv_inner_wsv136_wsv192_keep_feature_order_with_current_min_gap_overlap(
    mjenmv_inner_tuckin_labels: tuple[list[dict], int, GbdrawConfig, int],
) -> None:
    """Before OV-1366 the pair had room because labels next to the origin wrapped past their neighbours.

    With every label kept between its neighbours across the origin, this crowded inner fixture keeps
    wsv136 before wsv192 and leaves them closer than the minimum gap (the CLI stops this figure before
    and after the fix)."""
    external_labels, total_length, _, _y_overlap_calls = mjenmv_inner_tuckin_labels
    inner_labels = [label for label in external_labels if label.get("is_inner")]
    assert inner_labels

    wsv192 = next((label for label in inner_labels if label.get("label_text") == "wsv192-like protein"), None)
    wsv136 = next((label for label in inner_labels if label.get("label_text") == "wsv136-like protein"), None)
    assert wsv192 is not None
    assert wsv136 is not None

    min_gap_px = minimum_bbox_gap_px(wsv192, wsv136, base_margin_px=0.0)
    overlap = y_overlap(wsv192, wsv136, total_length, min_gap_px) and x_overlap(
        wsv192,
        wsv136,
        minimum_margin=min_gap_px,
    )
    assert overlap
    assert _angle_of_label(wsv136) < _angle_of_label(wsv192)


def test_mjenmv_inner_labels_keep_feature_order(
    mjenmv_inner_tuckin_labels: tuple[list[dict], int, GbdrawConfig, int],
) -> None:
    external_labels, total_length, _, _y_overlap_calls = mjenmv_inner_tuckin_labels
    inner_labels = sorted(
        [label for label in external_labels if label.get("is_inner")],
        key=lambda label: float(label["middle"]),
    )
    assert len(inner_labels) >= 2

    unwrapped_angles = [_label_unwrapped_angle_for_order_test(label, total_length) for label in inner_labels]
    deltas = [unwrapped_angles[idx + 1] - unwrapped_angles[idx] for idx in range(len(unwrapped_angles) - 1)]
    # 6 backtracking steps before OV-1366 and OV-1376, when labels next to the origin could wrap past their neighbours.
    assert min(deltas) > 0.0


def test_mjenmv_wsv209_hypothetical_leader_lines_do_not_cross(
    mjenmv_inner_tuckin_labels: tuple[list[dict], int, GbdrawConfig, int],
) -> None:
    external_labels, _total_length, _, _y_overlap_calls = mjenmv_inner_tuckin_labels
    inner_labels = [label for label in external_labels if label.get("is_inner")]
    assert inner_labels

    wsv209 = next((label for label in inner_labels if label.get("label_text") == "wsv209-like protein"), None)
    near_hypothetical = next(
        (
            label
            for label in inner_labels
            if label.get("label_text") == "hypothetical protein" and 295954.0 <= float(label["middle"]) <= 296589.0
        ),
        None,
    )
    assert wsv209 is not None
    assert near_hypothetical is not None

    # They crossed while the labels were laid out in point-mode boxes; in their drawn boxes they do not (OV-165).
    assert not circular_labels_module._segments_properly_intersect(
        circular_labels_module._primary_leader_segment(wsv209),
        circular_labels_module._primary_leader_segment(near_hypothetical),
    )


def test_mjenmv_wsv209_sits_in_its_preferred_left_hemisphere(
    mjenmv_inner_tuckin_labels: tuple[list[dict], int, GbdrawConfig, int],
) -> None:
    external_labels, total_length, _, _y_overlap_calls = mjenmv_inner_tuckin_labels
    inner_labels = sorted(
        [label for label in external_labels if label.get("is_inner")],
        key=lambda label: float(label["middle"]),
    )
    assert inner_labels
    assert _count_overlaps(inner_labels, total_length) == MJENMV_INNER_TUCKIN_OVERLAPS

    wsv209 = next((label for label in inner_labels if label.get("label_text") == "wsv209-like protein"), None)
    assert wsv209 is not None

    preferred_half = circular_labels_module._preferred_half_for_label(wsv209, total_length)
    current_half = circular_labels_module._current_half_from_x(
        float(wsv209["start_x"]),
        axis_eps_px=circular_labels_module.HEMISPHERE_AXIS_EPS_PX,
    )
    # Right half before OV-1376, when the solver chain could span more than a full circle.
    assert preferred_half == -1
    assert current_half == -1


def test_nc001879_outer_only_dense_skips_improved_solver_and_keeps_plain_overlaps_zero() -> None:
    improved_calls = 0
    original_improved = circular_labels_module.improved_label_placement_fc

    def counting_improved(*args, **kwargs):
        nonlocal improved_calls
        improved_calls += 1
        return original_improved(*args, **kwargs)

    circular_labels_module.improved_label_placement_fc = counting_improved
    try:
        outer_labels, total_length, _ = _load_nc001879_outer_labels_with_priority_and_color_table(
            allow_inner_labels=False,
        )
    finally:
        circular_labels_module.improved_label_placement_fc = original_improved

    assert len(outer_labels) >= circular_labels_module.LEGACY_PLACEMENT_LABEL_THRESHOLD
    assert improved_calls == 0
    assert _count_overlaps(outer_labels, total_length) == 0


def test_rearrange_dense_labels_50_to_70_always_compares_legacy_and_current_candidates() -> None:
    total_length = 200000
    feature_radius = 390.0
    labels = [_make_label(50000 + idx * 500, width_px=140.0, height_px=20.0) for idx in range(60)]

    config_dict = load_config_toml("gbdraw.data", "config.toml")
    config_dict = modify_config_dict(
        config_dict,
        {
            "labels.circular.scope": "both",
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)

    scores_seen: list[str] = []
    legacy_improved_calls = 0

    original_legacy_place = circular_labels_module._legacy_place_labels_on_arc_fc
    original_legacy_improved = circular_labels_module._legacy_improved_label_placement_fc
    original_place = circular_labels_module.place_labels_on_arc_fc
    original_improved = circular_labels_module.improved_label_placement_fc
    original_refine = circular_labels_module._refine_labels_to_preferred_hemisphere
    original_assign = circular_labels_module._assign_leader_start_points
    original_score = circular_labels_module._placement_score

    def _tag_source(label_list: list[dict], source: str) -> list[dict]:
        for label in label_list:
            label["_candidate_source"] = source
            label.setdefault("start_x", 0.0)
            label.setdefault("start_y", 0.0)
        return label_list

    def fake_legacy_place(label_list, *_args, **_kwargs):
        return _tag_source(label_list, "legacy")

    def fake_legacy_improved(label_list, *_args, **_kwargs):
        nonlocal legacy_improved_calls
        legacy_improved_calls += 1
        return _tag_source(label_list, "legacy")

    def fake_place(label_list, *_args, **_kwargs):
        return _tag_source(label_list, "current")

    def fake_improved(label_list, *_args, **_kwargs):
        return _tag_source(label_list, "current")

    def fake_score(label_list: list[dict], _total_length: int):
        source = str(label_list[0].get("_candidate_source", "unknown"))
        scores_seen.append(source)
        if source == "legacy":
            return (0, 1, 1, 0.0, 120.0, 30.0, 120.0, 30.0)
        if source == "current":
            return (1, 1, 0, 0.0, 20.0, 10.0, 20.0, 10.0)
        return (9, 9, 9, 9.0, 9.0, 9.0, 9.0, 9.0)

    circular_labels_module._legacy_place_labels_on_arc_fc = fake_legacy_place
    circular_labels_module._legacy_improved_label_placement_fc = fake_legacy_improved
    circular_labels_module.place_labels_on_arc_fc = fake_place
    circular_labels_module.improved_label_placement_fc = fake_improved
    circular_labels_module._refine_labels_to_preferred_hemisphere = lambda label_list, *_args, **_kwargs: label_list
    circular_labels_module._assign_leader_start_points = lambda label_list, _total_length: label_list
    circular_labels_module._placement_score = fake_score
    try:
        rearranged = rearrange_labels_fc(
            labels,
            feature_radius,
            total_length,
            "long",
            cfg,
            strands="separate",
            is_outer=True,
            inner_labels_enabled=True,
        )
    finally:
        circular_labels_module._legacy_place_labels_on_arc_fc = original_legacy_place
        circular_labels_module._legacy_improved_label_placement_fc = original_legacy_improved
        circular_labels_module.place_labels_on_arc_fc = original_place
        circular_labels_module.improved_label_placement_fc = original_improved
        circular_labels_module._refine_labels_to_preferred_hemisphere = original_refine
        circular_labels_module._assign_leader_start_points = original_assign
        circular_labels_module._placement_score = original_score

    assert legacy_improved_calls == 1
    assert scores_seen.count("legacy") == 1
    assert scores_seen.count("current") == 1
    assert rearranged
    assert all(label.get("_candidate_source") == "legacy" for label in rearranged)


def test_rearrange_dense_labels_over_70_reuses_single_legacy_candidate() -> None:
    total_length = 200000
    feature_radius = 390.0
    labels = [_make_label(50000 + idx * 300, width_px=160.0, height_px=20.0) for idx in range(80)]

    config_dict = load_config_toml("gbdraw.data", "config.toml")
    config_dict = modify_config_dict(
        config_dict,
        {
            "labels.circular.scope": "both",
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)

    scores_seen: list[str] = []
    legacy_improved_calls = 0

    original_legacy_place = circular_labels_module._legacy_place_labels_on_arc_fc
    original_legacy_improved = circular_labels_module._legacy_improved_label_placement_fc
    original_place = circular_labels_module.place_labels_on_arc_fc
    original_improved = circular_labels_module.improved_label_placement_fc
    original_refine = circular_labels_module._refine_labels_to_preferred_hemisphere
    original_assign = circular_labels_module._assign_leader_start_points
    original_score = circular_labels_module._placement_score

    def _tag_source(label_list: list[dict], source: str) -> list[dict]:
        for label in label_list:
            label["_candidate_source"] = source
            label.setdefault("start_x", 0.0)
            label.setdefault("start_y", 0.0)
        return label_list

    def fake_legacy_place(label_list, *_args, **_kwargs):
        return _tag_source(label_list, "legacy")

    def fake_legacy_improved(label_list, *_args, **_kwargs):
        nonlocal legacy_improved_calls
        legacy_improved_calls += 1
        return _tag_source(label_list, "legacy")

    def fake_place(label_list, *_args, **_kwargs):
        return _tag_source(label_list, "current")

    def fake_improved(label_list, *_args, **_kwargs):
        return _tag_source(label_list, "current")

    def fake_score(label_list: list[dict], _total_length: int):
        source = str(label_list[0].get("_candidate_source", "unknown"))
        scores_seen.append(source)
        if source == "legacy":
            return (0, 1, 1, 0.0, 120.0, 30.0, 120.0, 30.0)
        if source == "current":
            return (1, 1, 0, 0.0, 20.0, 10.0, 20.0, 10.0)
        return (9, 9, 9, 9.0, 9.0, 9.0, 9.0, 9.0)

    circular_labels_module._legacy_place_labels_on_arc_fc = fake_legacy_place
    circular_labels_module._legacy_improved_label_placement_fc = fake_legacy_improved
    circular_labels_module.place_labels_on_arc_fc = fake_place
    circular_labels_module.improved_label_placement_fc = fake_improved
    circular_labels_module._refine_labels_to_preferred_hemisphere = lambda label_list, *_args, **_kwargs: label_list
    circular_labels_module._assign_leader_start_points = lambda label_list, _total_length: label_list
    circular_labels_module._placement_score = fake_score
    try:
        rearranged = rearrange_labels_fc(
            labels,
            feature_radius,
            total_length,
            "long",
            cfg,
            strands="separate",
            is_outer=True,
            inner_labels_enabled=True,
        )
    finally:
        circular_labels_module._legacy_place_labels_on_arc_fc = original_legacy_place
        circular_labels_module._legacy_improved_label_placement_fc = original_legacy_improved
        circular_labels_module.place_labels_on_arc_fc = original_place
        circular_labels_module.improved_label_placement_fc = original_improved
        circular_labels_module._refine_labels_to_preferred_hemisphere = original_refine
        circular_labels_module._assign_leader_start_points = original_assign
        circular_labels_module._placement_score = original_score

    assert legacy_improved_calls == 1
    assert scores_seen.count("legacy") == 1
    assert scores_seen.count("current") == 1
    assert rearranged
    assert all(label.get("_candidate_source") == "legacy" for label in rearranged)


def test_nc001879_outer_only_dense_keeps_y_overlap_calls_under_regression_cap() -> None:
    (outer_labels, total_length, _), y_overlap_calls = _with_pair_overlap_calls(
        lambda: _load_nc001879_outer_labels_with_priority_and_color_table(allow_inner_labels=False)
    )

    assert len(outer_labels) >= circular_labels_module.LEGACY_PLACEMENT_LABEL_THRESHOLD
    assert _count_overlaps(outer_labels, total_length) == 0
    assert y_overlap_calls < 1000000


def test_nc001879_inner_dense_keeps_y_overlap_calls_under_regression_cap() -> None:
    (external_labels, total_length, _), y_overlap_calls = _with_pair_overlap_calls(
        lambda: _load_nc001879_external_labels_with_priority_and_color_table(allow_inner_labels=True)
    )

    inner_labels = [label for label in external_labels if label.get("is_inner")]
    assert len(inner_labels) >= circular_labels_module.LEGACY_PLACEMENT_LABEL_THRESHOLD
    assert _count_overlaps(inner_labels, total_length) == 0
    assert y_overlap_calls < 2500000


def test_nc001879_inner_dense_keeps_the_legacy_inner_layout_without_leader_collisions() -> None:
    improved_calls = 0
    original_improved = circular_labels_module.improved_label_placement_fc

    def counting_improved(*args, **kwargs):
        nonlocal improved_calls
        improved_calls += 1
        return original_improved(*args, **kwargs)

    circular_labels_module.improved_label_placement_fc = counting_improved
    try:
        external_labels, total_length, _ = _load_nc001879_external_labels_with_priority_and_color_table(
            allow_inner_labels=True,
        )
    finally:
        circular_labels_module.improved_label_placement_fc = original_improved

    inner_labels = [label for label in external_labels if label.get("is_inner")]
    assert len(inner_labels) >= circular_labels_module.LEGACY_PLACEMENT_LABEL_THRESHOLD
    # OV-165: in their drawn boxes the dense inner labels' legacy layout has no leader collision, so it is kept
    # and only the outer side runs the current solver (before, the point-mode boxes left 1 collision and both
    # sides ran it).
    assert improved_calls == 1
    assert _count_overlaps(inner_labels, total_length) == 0
    assert (
        circular_labels_module._count_label_leader_line_collisions(
            inner_labels,
            total_length,
            margin_px=circular_labels_module.LEADER_LABEL_COLLISION_MARGIN_PX,
        )
        == 0
    )


def test_nc001879_inner_dense_bottom_cluster_spreads_across_both_halves() -> None:
    external_labels, _total_length, _ = _load_nc001879_external_labels_with_priority_and_color_table(
        allow_inner_labels=True,
    )
    inner_labels = [label for label in external_labels if label.get("is_inner")]
    assert len(inner_labels) >= circular_labels_module.LEGACY_PLACEMENT_LABEL_THRESHOLD

    # Regression guard: avoid one-sided drift near the lower inner cluster.
    bottom_cluster = [label for label in inner_labels if float(label["start_y"]) > 220.0]
    assert len(bottom_cluster) >= 12

    left_count = sum(1 for label in bottom_cluster if float(label["start_x"]) < 0.0)
    right_count = sum(1 for label in bottom_cluster if float(label["start_x"]) > 0.0)
    mean_x = sum(float(label["start_x"]) for label in bottom_cluster) / float(len(bottom_cluster))

    assert left_count >= 8
    assert right_count >= 8
    assert abs(mean_x) <= 25.0


def test_inner_labels_on_left_half_use_left_bbox_edge_for_leader_start() -> None:
    total_length = 20000
    label = {
        "middle": 12000,
        "start_x": -220.0,
        "start_y": 120.0,
        "middle_x": -170.0,
        "middle_y": 120.0,
        "width_px": 90.0,
        "height_px": 16.0,
        "is_inner": True,
    }

    meta = circular_labels_module._leader_start_meta(label, total_length)
    assert meta is not None
    side, _, _, _, _ = meta
    assert side == "left"

    leader_x, _ = circular_labels_module._leader_start_point(label, total_length)
    min_x, _ = circular_labels_module._label_x_bounds(label, minimum_margin=0.0)
    assert math.isclose(leader_x, min_x, abs_tol=1e-9)


def test_effective_outer_middle_anchor_clearance_scales_with_feature_width_and_caps() -> None:
    base_clearance = float(circular_labels_module.MIN_OUTER_LABEL_ANCHOR_CLEARANCE_PX)

    zero_width_clearance = circular_labels_module._effective_outer_middle_anchor_clearance_px(
        resolve_overlaps=True,
        strandedness=False,
        lane_direction="split",
        feature_band_width_px=0.0,
    )
    assert math.isclose(zero_width_clearance, base_clearance + 2.0, rel_tol=1e-9, abs_tol=1e-9)

    small_width_clearance = circular_labels_module._effective_outer_middle_anchor_clearance_px(
        resolve_overlaps=True,
        strandedness=False,
        lane_direction="split",
        feature_band_width_px=10.0,
    )
    assert math.isclose(small_width_clearance, base_clearance + 3.0, rel_tol=1e-9, abs_tol=1e-9)

    capped_width_clearance = circular_labels_module._effective_outer_middle_anchor_clearance_px(
        resolve_overlaps=True,
        strandedness=False,
        lane_direction="split",
        feature_band_width_px=80.0,
    )
    assert math.isclose(capped_width_clearance, base_clearance + 4.0, rel_tol=1e-9, abs_tol=1e-9)

    non_middle_clearance = circular_labels_module._effective_outer_middle_anchor_clearance_px(
        resolve_overlaps=True,
        strandedness=False,
        lane_direction="inside",
        feature_band_width_px=80.0,
    )
    assert math.isclose(non_middle_clearance, base_clearance, rel_tol=1e-9, abs_tol=1e-9)

    stranded_clearance = circular_labels_module._effective_outer_middle_anchor_clearance_px(
        resolve_overlaps=True,
        strandedness=True,
        lane_direction="split",
        feature_band_width_px=80.0,
    )
    assert math.isclose(stranded_clearance, base_clearance, rel_tol=1e-9, abs_tol=1e-9)

    no_resolve_clearance = circular_labels_module._effective_outer_middle_anchor_clearance_px(
        resolve_overlaps=False,
        strandedness=False,
        lane_direction="split",
        feature_band_width_px=80.0,
    )
    assert math.isclose(no_resolve_clearance, base_clearance, rel_tol=1e-9, abs_tol=1e-9)


def test_effective_outer_text_clearance_scales_with_feature_width_and_caps() -> None:
    base_clearance = float(circular_labels_module.MIN_OUTER_LABEL_TEXT_CLEARANCE_PX)

    zero_width_clearance = circular_labels_module._effective_outer_text_clearance_px(
        resolve_overlaps=True,
        strandedness=False,
        lane_direction="split",
        feature_band_width_px=0.0,
    )
    assert math.isclose(zero_width_clearance, base_clearance + 1.0, rel_tol=1e-9, abs_tol=1e-9)

    small_width_clearance = circular_labels_module._effective_outer_text_clearance_px(
        resolve_overlaps=True,
        strandedness=False,
        lane_direction="split",
        feature_band_width_px=10.0,
    )
    assert math.isclose(small_width_clearance, base_clearance + 1.5, rel_tol=1e-9, abs_tol=1e-9)

    capped_width_clearance = circular_labels_module._effective_outer_text_clearance_px(
        resolve_overlaps=True,
        strandedness=False,
        lane_direction="split",
        feature_band_width_px=80.0,
    )
    assert math.isclose(capped_width_clearance, base_clearance + 2.0, rel_tol=1e-9, abs_tol=1e-9)

    non_middle_clearance = circular_labels_module._effective_outer_text_clearance_px(
        resolve_overlaps=True,
        strandedness=False,
        lane_direction="inside",
        feature_band_width_px=80.0,
    )
    assert math.isclose(non_middle_clearance, base_clearance, rel_tol=1e-9, abs_tol=1e-9)

    stranded_clearance = circular_labels_module._effective_outer_text_clearance_px(
        resolve_overlaps=True,
        strandedness=True,
        lane_direction="split",
        feature_band_width_px=80.0,
    )
    assert math.isclose(stranded_clearance, base_clearance, rel_tol=1e-9, abs_tol=1e-9)

    no_resolve_clearance = circular_labels_module._effective_outer_text_clearance_px(
        resolve_overlaps=False,
        strandedness=False,
        lane_direction="split",
        feature_band_width_px=80.0,
    )
    assert math.isclose(no_resolve_clearance, base_clearance, rel_tol=1e-9, abs_tol=1e-9)


def test_mjenmv_resolve_overlaps_middle_has_no_outer_overlaps() -> None:
    external_labels, total_length, _ = _load_mjenmv_external_labels_with_config(
        strandedness=False,
        resolve_overlaps=True,
        track_type="middle",
        label_blacklist="",
    )

    assert len(external_labels) == 108
    assert _count_overlaps(external_labels, total_length) == 0
    assert _count_overlaps_with_min_gap(external_labels, total_length) == 0


def test_mjenmv_resolve_overlaps_middle_keeps_current_wsv134_wsv133_radial_gap() -> None:
    external_labels, total_length, cfg = _load_mjenmv_external_labels_with_config(
        strandedness=False,
        resolve_overlaps=True,
        track_type="middle",
        label_blacklist="",
    )
    assert external_labels

    wsv134_label = next((label for label in external_labels if label.get("label_text") == "wsv134-like protein"), None)
    wsv133_label = next((label for label in external_labels if label.get("label_text") == "wsv133-like protein"), None)
    assert wsv134_label is not None
    assert wsv133_label is not None

    length_param = determine_length_parameter(total_length, cfg.labels.length_threshold.circular)
    track_ratio_factor = float(cfg.canvas.circular.track_ratio_factors[length_param][0])
    cds_ratio, _ = calculate_cds_ratio(cfg.canvas.circular.track_ratio, length_param, track_ratio_factor)
    feature_band_width_px = float(cfg.canvas.circular.radius) * float(cds_ratio)
    expected_anchor_clearance = circular_labels_module._effective_outer_middle_anchor_clearance_px(
        resolve_overlaps=bool(cfg.canvas.resolve_overlaps),
        strandedness=bool(cfg.canvas.strandedness),
        lane_direction="split",
        feature_band_width_px=feature_band_width_px,
    )

    wsv134_middle_radius = math.hypot(float(wsv134_label["middle_x"]), float(wsv134_label["middle_y"]))
    wsv133_outer_radius = math.hypot(
        float(wsv133_label.get("feature_anchor_x", wsv133_label["feature_middle_x"])),
        float(wsv133_label.get("feature_anchor_y", wsv133_label["feature_middle_y"])),
    )
    radial_gap = wsv134_middle_radius - wsv133_outer_radius
    required_gap = expected_anchor_clearance + float(circular_labels_module.OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX)

    # OV-479: with 3 px rows the dense packer leaves wsv134's elbow clear of wsv133's anchor.
    assert required_gap == pytest.approx(12.8525, abs=1e-6)
    assert radial_gap >= required_gap - 1e-6


def test_mjenmv_resolve_overlaps_middle_keeps_current_top_bottom_leader_anchor_selection() -> None:
    external_labels, total_length, _ = _load_mjenmv_external_labels_with_config(
        strandedness=False,
        resolve_overlaps=True,
        track_type="middle",
        label_blacklist="",
    )
    labels = sorted((label.copy() for label in external_labels), key=lambda label: float(label["middle"]))
    assert labels

    global_collisions = circular_labels_module._count_label_leader_line_collisions(
        labels,
        total_length,
        margin_px=circular_labels_module.LEADER_LABEL_COLLISION_MARGIN_PX,
    )
    assert global_collisions == 0

    top_bottom_count = 0
    midpoint_preferred_count = 0
    fallback_count = 0

    for idx, label in enumerate(labels):
        meta = circular_labels_module._leader_start_meta(label, total_length)
        if meta is None:
            continue
        side, fixed_coord, lower, upper, _ = meta
        if side not in ("top", "bottom"):
            continue

        top_bottom_count += 1
        lower_bound = min(float(lower), float(upper))
        upper_bound = max(float(lower), float(upper))
        edge_y = float(fixed_coord)
        midpoint_x = 0.5 * (lower_bound + upper_bound)
        projected_x = min(
            max(float(label.get("middle_x", midpoint_x)), lower_bound),
            upper_bound,
        )
        chosen_x = min(
            max(float(label.get("leader_start_x", label["start_x"])), lower_bound),
            upper_bound,
        )
        chosen_y = float(label.get("leader_start_y", label["start_y"]))
        assert math.isclose(chosen_y, edge_y, abs_tol=1e-9)

        def local_collision(candidate_x: float) -> int:
            candidate = label.copy()
            candidate["leader_start_x"] = float(candidate_x)
            candidate["leader_start_y"] = edge_y
            return circular_labels_module._count_local_leader_line_collisions(
                labels,
                total_length,
                idx,
                margin_px=circular_labels_module.LEADER_LABEL_COLLISION_MARGIN_PX,
                candidate=candidate,
            )

        midpoint_collisions = local_collision(midpoint_x)
        projected_collisions = local_collision(projected_x)
        chosen_collisions = local_collision(chosen_x)
        best_collision = min(midpoint_collisions, projected_collisions, chosen_collisions)

        if midpoint_collisions == best_collision and midpoint_collisions <= projected_collisions:
            assert math.isclose(chosen_x, midpoint_x, abs_tol=1e-9)
            midpoint_preferred_count += 1

        if midpoint_collisions > min(projected_collisions, chosen_collisions):
            assert not math.isclose(chosen_x, midpoint_x, abs_tol=1e-9)
            assert chosen_collisions <= midpoint_collisions
            assert not math.isclose(chosen_x, lower_bound, abs_tol=1e-9)
            assert not math.isclose(chosen_x, upper_bound, abs_tol=1e-9)
            fallback_count += 1

    assert top_bottom_count > 0
    assert midpoint_preferred_count > 0
    assert fallback_count == 0


def test_hmmtdna_resolve_overlaps_middle_keeps_trna_lys_text_outside_feature_tracks() -> None:
    external_labels, total_length, cfg = _load_hmmtdna_external_labels_with_config(
        label_font_size=14.0,
        strandedness=False,
        resolve_overlaps=True,
        track_type="middle",
    )
    assert external_labels

    trna_lys = next((label for label in external_labels if label.get("label_text") == "tRNA-Lys"), None)
    assert trna_lys is not None

    input_path = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    record = SeqIO.read(str(input_path), "genbank")
    default_colors = load_default_colors("", "default")
    color_table = None
    color_table, default_colors = preprocess_color_tables(color_table, default_colors)
    label_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())
    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        label_filtering,
    )

    feature_intervals = circular_labels_module._build_outer_feature_radius_intervals(
        feature_dict,
        total_length,
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
    )
    assert feature_intervals

    label_intervals = circular_labels_module._label_genome_intervals_for_clearance(trna_lys, total_length)
    assert label_intervals
    local_outer_radius = circular_labels_module._max_outer_feature_radius_for_intervals(
        feature_intervals,
        label_intervals,
        total_length,
    )

    length_param = determine_length_parameter(total_length, cfg.labels.length_threshold.circular)
    track_ratio_factor = float(cfg.canvas.circular.track_ratio_factors[length_param][0])
    cds_ratio, _ = calculate_cds_ratio(cfg.canvas.circular.track_ratio, length_param, track_ratio_factor)
    feature_band_width_px = float(cfg.canvas.circular.radius) * float(cds_ratio)
    text_clearance_px = circular_labels_module._effective_outer_text_clearance_px(
        resolve_overlaps=bool(cfg.canvas.resolve_overlaps),
        strandedness=bool(cfg.canvas.strandedness),
        lane_direction="split",
        feature_band_width_px=feature_band_width_px,
    )

    bbox_min_radius = circular_labels_module._label_bbox_min_radius(
        trna_lys,
        total_length,
        minimum_margin=0.0,
    )
    required_radius = (
        local_outer_radius
        + text_clearance_px
        + float(circular_labels_module.OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX)
    )
    assert bbox_min_radius >= required_radius - 1.0


def test_hmmtdna_font22_labels_remain_close_without_overlaps() -> None:
    (external_labels, total_length), y_overlap_calls = _with_pair_overlap_calls(
        lambda: _load_hmmtdna_external_labels(label_font_size=22.0)
    )

    assert len(external_labels) > 0
    assert _count_overlaps(external_labels, total_length) == 0
    assert _count_overlaps_with_min_gap(external_labels, total_length) <= 2
    assert y_overlap_calls < 500000

    max_target_delta = max(_target_delta_unwrapped(label, total_length) for label in external_labels)
    assert max_target_delta <= 30.0

    max_leader_length = max(
        math.hypot(
            float(label.get("leader_start_x", label["start_x"])) - float(label["middle_x"]),
            float(label.get("leader_start_y", label["start_y"])) - float(label["middle_y"]),
        )
        for label in external_labels
    )
    assert max_leader_length <= 220.0
    assert _sum_leader_length(external_labels) <= 1910.0

    trna_lys_lengths = [
        math.hypot(
            float(label.get("leader_start_x", label["start_x"])) - float(label["middle_x"]),
            float(label.get("leader_start_y", label["start_y"])) - float(label["middle_y"]),
        )
        for label in external_labels
        if label.get("label_text") == "tRNA-Lys"
    ]
    assert trna_lys_lengths
    assert min(trna_lys_lengths) <= 145.0


def test_hmmtdna_resolve_overlaps_keeps_outer_labels_outside_feature_tracks() -> None:
    external_labels, total_length, cfg = _load_hmmtdna_external_labels_with_config(
        label_font_size=22.0,
        strandedness=False,
        resolve_overlaps=True,
        track_type="middle",
    )

    assert external_labels
    assert any(int(label.get("track_id", 0)) > 0 for label in external_labels)
    assert _count_overlaps(external_labels, total_length) == 0
    # Longest-segment label anchoring for multipart features can shift dense clusters
    # while still preserving zero plain overlaps and feature-track clearances.
    assert _count_overlaps_with_min_gap(external_labels, total_length) <= 3

    length_param = determine_length_parameter(total_length, cfg.labels.length_threshold.circular)
    track_ratio_factor = cfg.canvas.circular.track_ratio_factors[length_param][0]
    cds_ratio, offset = calculate_cds_ratio(cfg.canvas.circular.track_ratio, length_param, track_ratio_factor)

    min_middle_clearance = float("inf")
    min_start_clearance = float("inf")
    for label in external_labels:
        track_id = int(label.get("track_id", 0))
        factors = calculate_feature_position_factors_circular(
            total_length,
            str(label.get("strand", "positive")),
            cfg.canvas.circular.track_ratio,
            cds_ratio,
            offset,
            cfg.canvas.circular.track_type,
            cfg.canvas.strandedness,
            track_id,
        )
        feature_outer_radius = float(cfg.canvas.circular.radius) * float(factors[2])
        middle_radius = math.hypot(float(label["middle_x"]), float(label["middle_y"]))
        start_radius = math.hypot(float(label["start_x"]), float(label["start_y"]))

        min_middle_clearance = min(min_middle_clearance, middle_radius - feature_outer_radius)
        min_start_clearance = min(min_start_clearance, start_radius - feature_outer_radius)

    assert min_middle_clearance >= circular_labels_module.MIN_OUTER_LABEL_ANCHOR_CLEARANCE_PX - 1.0
    assert min_start_clearance >= circular_labels_module.MIN_OUTER_LABEL_TEXT_CLEARANCE_PX - 1.0


def test_hmmtdna_resolve_overlaps_feature_width_keeps_middle_anchor_outside_feature_tracks() -> None:
    external_labels, total_length, cfg, feature_track_ratio_factor_override = (
        _load_hmmtdna_external_labels_with_feature_width(feature_width=75.0)
    )
    assert external_labels
    assert any(int(label.get("track_id", 0)) > 0 for label in external_labels)
    assert _count_overlaps(external_labels, total_length) == 0
    assert _count_overlaps_with_min_gap(external_labels, total_length) == 0

    length_param = determine_length_parameter(total_length, cfg.labels.length_threshold.circular)
    cds_ratio, offset = calculate_cds_ratio(
        cfg.canvas.circular.track_ratio,
        length_param,
        feature_track_ratio_factor_override,
    )

    min_middle_clearance = float("inf")
    for label in external_labels:
        track_id = int(label.get("track_id", 0))
        factors = calculate_feature_position_factors_circular(
            total_length,
            str(label.get("strand", "positive")),
            cfg.canvas.circular.track_ratio,
            cds_ratio,
            offset,
            cfg.canvas.circular.track_type,
            cfg.canvas.strandedness,
            track_id,
        )
        feature_outer_radius = float(cfg.canvas.circular.radius) * float(factors[2])
        middle_radius = math.hypot(float(label["middle_x"]), float(label["middle_y"]))
        min_middle_clearance = min(min_middle_clearance, middle_radius - feature_outer_radius)

    assert min_middle_clearance >= circular_labels_module.MIN_OUTER_LABEL_ANCHOR_CLEARANCE_PX - 1.0


def test_hmmtdna_resolve_overlaps_feature_width_keeps_middle_anchor_outside_local_feature_tracks() -> None:
    external_labels, total_length, cfg, feature_track_ratio_factor_override = (
        _load_hmmtdna_external_labels_with_feature_width(feature_width=75.0)
    )
    assert external_labels

    input_path = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    record = SeqIO.read(str(input_path), "genbank")
    default_colors = load_default_colors("", "default")
    color_table = None
    color_table, default_colors = preprocess_color_tables(color_table, default_colors)
    label_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())
    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        label_filtering,
    )

    feature_intervals = circular_labels_module._build_outer_feature_radius_intervals(
        feature_dict,
        total_length,
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
        feature_track_ratio_factor_override=feature_track_ratio_factor_override,
    )
    assert feature_intervals

    min_middle_clearance = float("inf")
    for label in external_labels:
        label_intervals = circular_labels_module._label_genome_intervals_for_clearance(label, total_length)
        assert label_intervals

        local_outer = circular_labels_module._max_outer_feature_radius_for_intervals(
            feature_intervals,
            label_intervals,
            total_length,
        )
        required_middle_radius = local_outer + circular_labels_module.MIN_OUTER_LABEL_ANCHOR_CLEARANCE_PX
        middle_radius = math.hypot(float(label["middle_x"]), float(label["middle_y"]))
        min_middle_clearance = min(min_middle_clearance, middle_radius - required_middle_radius)

    assert min_middle_clearance >= -1.0


def test_hmmtdna_resolve_overlaps_feature_width_font22_keeps_current_bbox_margin_from_local_feature_tracks() -> None:
    external_labels, total_length, cfg, feature_track_ratio_factor_override = (
        _load_hmmtdna_external_labels_with_feature_width(feature_width=75.0, label_font_size=22.0)
    )
    assert external_labels

    input_path = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    record = SeqIO.read(str(input_path), "genbank")
    default_colors = load_default_colors("", "default")
    color_table = None
    color_table, default_colors = preprocess_color_tables(color_table, default_colors)
    label_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())
    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        label_filtering,
    )

    feature_intervals = circular_labels_module._build_outer_feature_radius_intervals(
        feature_dict,
        total_length,
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
        feature_track_ratio_factor_override=feature_track_ratio_factor_override,
    )
    assert feature_intervals

    min_bbox_clearance = float("inf")
    for label in external_labels:
        bbox_clearance = _label_bbox_boundary_min_clearance_against_features(
            label,
            total_length,
            feature_intervals,
        )
        min_bbox_clearance = min(min_bbox_clearance, bbox_clearance)

    assert min_bbox_clearance >= -6.0


def test_hmmtdna_resolve_overlaps_short_directional_features_anchor_on_their_outline() -> None:
    """An arrow shorter than one head is all head: its leader starts on the head's edge at the label's angle, between
    the centre and the lane's edge, not at the centre (which drew the leader over the head) nor at the lane's edge
    (white space beside it, OV-3641)."""
    external_labels, total_length, cfg = _load_hmmtdna_external_labels_with_config(
        label_font_size=14.0,
        strandedness=False,
        resolve_overlaps=True,
        track_type="middle",
    )
    assert external_labels

    input_path = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    record = SeqIO.read(str(input_path), "genbank")
    default_colors = load_default_colors("", "default")
    color_table = None
    color_table, default_colors = preprocess_color_tables(color_table, default_colors)
    label_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())
    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        label_filtering,
    )

    length_param = determine_length_parameter(total_length, cfg.labels.length_threshold.circular)
    track_ratio_factor = cfg.canvas.circular.track_ratio_factors[length_param][0]
    cds_ratio, offset = calculate_cds_ratio(cfg.canvas.circular.track_ratio, length_param, track_ratio_factor)
    circular_arrow_length_bp = calculate_circular_arrow_length(total_length)

    short_directional_feature_keys: set[tuple[float, float, float]] = set()
    non_short_feature_keys: set[tuple[float, float, float]] = set()
    for feature_object in feature_dict.values():
        if get_label_text(feature_object, label_filtering) == "":
            continue

        longest_segment_length = 0
        longest_segment_start = 0
        longest_segment_end = 0
        longest_segment_middle = 0.0
        coordinate_strand = "undefined"
        for coordinate in feature_object.coordinates:
            coordinate_start = int(coordinate.start)
            coordinate_end = int(coordinate.end)
            coordinate_strand = get_strand(coordinate.strand)
            interval_length = abs(int(coordinate_end - coordinate_start) + 1)
            interval_middle = float(coordinate_end + coordinate_start) / 2.0
            if interval_length > longest_segment_length:
                longest_segment_start = coordinate_start
                longest_segment_end = coordinate_end
                longest_segment_middle = interval_middle
                longest_segment_length = interval_length

        track_id = int(getattr(feature_object, "feature_track_id", 0))
        factors = calculate_feature_position_factors_circular(
            total_length,
            coordinate_strand,
            cfg.canvas.circular.track_ratio,
            cds_ratio,
            offset,
            cfg.canvas.circular.track_type,
            cfg.canvas.strandedness,
            track_id,
        )
        feature_middle_x = (float(cfg.canvas.circular.radius) * float(factors[1])) * math.cos(
            math.radians(360.0 * (longest_segment_middle / total_length) - 90)
        )
        feature_middle_y = (float(cfg.canvas.circular.radius) * float(factors[1])) * math.sin(
            math.radians(360.0 * (longest_segment_middle / total_length) - 90)
        )
        key = (round(feature_middle_x, 6), round(feature_middle_y, 6), round(longest_segment_middle, 6))
        longest_segment_bp = abs(int(longest_segment_end - longest_segment_start))
        is_short_directional = bool(getattr(feature_object, "is_directional", False)) and (
            longest_segment_bp < circular_arrow_length_bp
        )
        if is_short_directional:
            short_directional_feature_keys.add(key)
        else:
            non_short_feature_keys.add(key)

    assert short_directional_feature_keys

    short_anchors_checked = 0
    shifted_non_short_anchors = 0
    for label in external_labels:
        key = (
            round(float(label["feature_middle_x"]), 6),
            round(float(label["feature_middle_y"]), 6),
            round(float(label["middle"]), 6),
        )
        anchor_x = float(label.get("feature_anchor_x", label["feature_middle_x"]))
        anchor_y = float(label.get("feature_anchor_y", label["feature_middle_y"]))
        middle_x = float(label["feature_middle_x"])
        middle_y = float(label["feature_middle_y"])

        if key in short_directional_feature_keys:
            short_anchors_checked += 1
            inner, center, outer = (
                float(label["feature_inner_radius_px"]),
                float(label["feature_center_radius_px"]),
                float(label["feature_outer_radius_px"]),
            )
            drawn = circular_feature_edge_radii(
                feature_dict[label["stable_id"]],
                total_length,
                circular_arrow_length_bp,
                (inner, center, outer),
                float(cfg.objects.features.arrow_geometry.shaft_width_ratio),
            ).radii_at(float(label["middle"]))
            anchor_radius = math.hypot(anchor_x, anchor_y)
            assert math.isclose(anchor_radius, drawn[0] if label.get("is_inner") else drawn[1], abs_tol=1e-6)
            assert min(inner, outer) + 0.5 < anchor_radius < max(inner, outer) - 0.5
            assert not math.isclose(anchor_radius, center, abs_tol=0.5)
        elif key in non_short_feature_keys:
            if math.hypot(anchor_x - middle_x, anchor_y - middle_y) > 0.5:
                shifted_non_short_anchors += 1

    assert short_anchors_checked > 0
    assert shifted_non_short_anchors > 0


def test_hmmtdna_resolve_overlaps_default_font_keeps_label_bboxes_outside_local_feature_tracks() -> None:
    external_labels, total_length, cfg = _load_hmmtdna_external_labels_with_config(
        label_font_size=14.0,
        strandedness=False,
        resolve_overlaps=True,
        track_type="middle",
    )
    assert external_labels
    assert _count_overlaps(external_labels, total_length) == 0
    assert _count_overlaps_with_min_gap(external_labels, total_length) <= 1

    input_path = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    record = SeqIO.read(str(input_path), "genbank")
    default_colors = load_default_colors("", "default")
    color_table = None
    color_table, default_colors = preprocess_color_tables(color_table, default_colors)
    label_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())
    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        label_filtering,
    )

    feature_intervals = circular_labels_module._build_outer_feature_radius_intervals(
        feature_dict,
        total_length,
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
    )
    assert feature_intervals

    min_bbox_clearance = float("inf")
    for label in external_labels:
        label_intervals = circular_labels_module._label_genome_intervals_for_clearance(
            label,
            total_length,
        )
        assert label_intervals

        required_feature_outer = circular_labels_module._max_outer_feature_radius_for_intervals(
            feature_intervals,
            label_intervals,
            total_length,
        )
        required_radius = required_feature_outer + circular_labels_module.MIN_OUTER_LABEL_TEXT_CLEARANCE_PX
        bbox_clearance = _label_bbox_min_radius(label, total_length) - required_radius
        min_bbox_clearance = min(min_bbox_clearance, bbox_clearance)

    assert min_bbox_clearance >= -1.0


def test_hmmtdna_resolve_overlaps_middle_has_no_label_leader_line_collisions() -> None:
    external_labels, total_length, _ = _load_hmmtdna_external_labels_with_config(
        label_font_size=14.0,
        strandedness=False,
        resolve_overlaps=True,
        track_type="middle",
    )
    assert external_labels

    collision_count = circular_labels_module._count_label_leader_line_collisions(
        external_labels,
        total_length,
        margin_px=circular_labels_module.LEADER_LABEL_COLLISION_MARGIN_PX,
    )
    assert collision_count == 0


def test_hmmtdna_resolve_overlaps_middle_draws_no_leader_through_another_label() -> None:
    """OV-1823: no drawn leader runs through another label's letters (the ATP8 leader under tRNA-Lys)."""
    external_labels, total_length, _ = _load_hmmtdna_external_labels_with_config(
        label_font_size=14.0,
        strandedness=False,
        resolve_overlaps=True,
        track_type="middle",
    )
    assert external_labels

    inks = [circular_label_ink(label, total_length, FeatureLabelStyle("none", "none", False)) for label in external_labels]
    through = [
        (label["label_text"], other["label_text"])
        for label, own_ink in zip(external_labels, inks)
        for other, ink in zip(external_labels, inks)
        if other is not label
        and any(
            segment_through_box(ink.to_label_frame(start), ink.to_label_frame(end), ink.ink)
            for start, end in zip(own_ink.leader, own_ink.leader[1:])
        )
    ]
    assert through == []


def test_resolve_label_leader_line_collisions_reduces_fixture_collisions() -> None:
    labels, total_length = _make_label_leader_collision_fixture()
    labels = [label.copy() for label in labels]
    labels = circular_labels_module.assign_leader_start_points(labels, total_length)

    before_collisions = circular_labels_module._count_label_leader_line_collisions(
        labels,
        total_length,
        margin_px=circular_labels_module.LEADER_LABEL_COLLISION_MARGIN_PX,
    )
    before_overlaps = _count_overlaps_with_min_gap(labels, total_length)
    assert before_collisions > 0

    optimized = circular_labels_module._resolve_label_leader_line_collisions(
        labels,
        total_length,
        margin_px=circular_labels_module.LEADER_LABEL_COLLISION_MARGIN_PX,
        step_deg=circular_labels_module.LEADER_LABEL_SHIFT_STEP_DEG,
        max_shift_deg=circular_labels_module.LEADER_LABEL_MAX_SHIFT_DEG,
        max_passes=circular_labels_module.LEADER_LABEL_MAX_PASSES,
        min_order_gap_deg=circular_labels_module.LABEL_MIN_ORDER_GAP_DEG,
    )

    after_collisions = circular_labels_module._count_label_leader_line_collisions(
        optimized,
        total_length,
        margin_px=circular_labels_module.LEADER_LABEL_COLLISION_MARGIN_PX,
    )
    after_overlaps = _count_overlaps_with_min_gap(optimized, total_length)
    unwrapped_angles = circular_labels_module._derive_monotonic_unwrapped_angles(optimized, total_length)

    assert after_collisions < before_collisions
    assert after_collisions == 0
    assert after_overlaps <= before_overlaps
    assert all(unwrapped_angles[i] < unwrapped_angles[i + 1] for i in range(len(unwrapped_angles) - 1))


def test_leader_start_lies_on_bbox_perimeter_without_corner_snap() -> None:
    external_labels, total_length = _load_hmmtdna_external_labels(label_font_size=22.0)
    assert external_labels

    for label in external_labels:
        assert "leader_start_x" in label
        assert "leader_start_y" in label

        leader_x = float(label["leader_start_x"])
        leader_y = float(label["leader_start_y"])
        min_x, max_x = circular_labels_module._label_x_bounds(label, minimum_margin=0.0)
        min_y, max_y = circular_labels_module._label_y_bounds(label, total_length, minimum_margin=0.0)

        assert min_x - 1e-9 <= leader_x <= max_x + 1e-9
        assert min_y - 1e-9 <= leader_y <= max_y + 1e-9

        on_vertical_edge = math.isclose(leader_x, min_x, abs_tol=1.0) or math.isclose(leader_x, max_x, abs_tol=1.0)
        on_horizontal_edge = math.isclose(leader_y, min_y, abs_tol=1.0) or math.isclose(leader_y, max_y, abs_tol=1.0)
        assert on_vertical_edge or on_horizontal_edge


def test_hmmtdna_resolve_overlaps_recomputes_leader_start_after_label_shifts() -> None:
    external_labels, total_length, _ = _load_hmmtdna_external_labels_with_config(
        label_font_size=14.0,
        strandedness=False,
        resolve_overlaps=True,
        track_type="middle",
    )
    assert external_labels

    for label in external_labels:
        assert "leader_start_x" in label
        assert "leader_start_y" in label

        leader_x = float(label["leader_start_x"])
        leader_y = float(label["leader_start_y"])
        min_x, max_x = circular_labels_module._label_x_bounds(label, minimum_margin=0.0)
        min_y, max_y = circular_labels_module._label_y_bounds(label, total_length, minimum_margin=0.0)

        assert min_x - 1e-9 <= leader_x <= max_x + 1e-9
        assert min_y - 1e-9 <= leader_y <= max_y + 1e-9

        on_vertical_edge = math.isclose(leader_x, min_x, abs_tol=1.0) or math.isclose(leader_x, max_x, abs_tol=1.0)
        on_horizontal_edge = math.isclose(leader_y, min_y, abs_tol=1.0) or math.isclose(leader_y, max_y, abs_tol=1.0)
        assert on_vertical_edge or on_horizontal_edge


def test_nc001454_longest_coordinate_segment_drives_label_middle_and_embedding() -> None:
    labels, total_length, _cfg, _feature_dict = _load_nc001454_labels_with_inner_resolve(
        label_font_size=14.0,
        strandedness=False,
        resolve_overlaps=True,
        track_type="middle",
    )

    dna_polymerase_label = next(
        (label for label in labels if label.get("label_text") == "DNA polymerase"),
        None,
    )
    assert dna_polymerase_label is not None
    assert math.isclose(float(dna_polymerase_label["middle"]), 6528.0, abs_tol=1e-6)
    assert bool(dna_polymerase_label["is_embedded"])

    iva2_label = next(
        (label for label in labels if label.get("label_text") == "encapsidation protein IVa2"),
        None,
    )
    assert iva2_label is not None
    assert math.isclose(float(iva2_label["middle"]), 4313.0, abs_tol=1e-6)
    assert not bool(iva2_label["is_embedded"])

    feature_middle_angle_deg = (
        math.degrees(
            math.atan2(
                float(iva2_label["feature_middle_y"]),
                float(iva2_label["feature_middle_x"]),
            )
        )
        + 90.0
    ) % 360.0
    feature_middle_from_xy = (feature_middle_angle_deg / 360.0) * float(total_length)
    assert math.isclose(feature_middle_from_xy, 4313.0, abs_tol=0.5)


def test_nc001454_tuckin_wraparound_guard_prevents_first_label_overtake() -> None:
    outer_labels, total_length, _cfg = _load_nc001454_outer_labels_without_inner_resolve(
        label_font_size=14.0,
        strandedness=True,
        resolve_overlaps=False,
        track_type="tuckin",
    )
    assert outer_labels

    labels = sorted((label.copy() for label in outer_labels), key=lambda label: float(label["middle"]))
    unwrapped_angles = circular_labels_module._derive_monotonic_unwrapped_angles(labels, total_length)
    assert all(unwrapped_angles[idx] < unwrapped_angles[idx + 1] for idx in range(len(unwrapped_angles) - 1))

    max_allowed_span = 360.0 - circular_labels_module.LABEL_MIN_ORDER_GAP_DEG
    span = unwrapped_angles[-1] - unwrapped_angles[0]
    assert span <= max_allowed_span + 1e-6

    e1a_idx = next(
        (idx for idx, label in enumerate(labels) if label.get("label_text") == "control protein E1A"),
        None,
    )
    e4orf2_idx = next(
        (idx for idx, label in enumerate(labels) if label.get("label_text") == "control protein E4orf2"),
        None,
    )
    assert e1a_idx is not None
    assert e4orf2_idx is not None

    e1a_unwrapped = float(unwrapped_angles[e1a_idx])
    e4orf2_unwrapped = float(unwrapped_angles[e4orf2_idx])
    assert e4orf2_unwrapped <= e1a_unwrapped + max_allowed_span + 1e-6


def test_nc001454_tuckin_resolve_overlaps_inner_labels_keep_bbox_inside_local_feature_tracks() -> None:
    external_labels, total_length, cfg, feature_dict = _load_nc001454_external_labels_with_inner_resolve(
        label_font_size=14.0,
        strandedness=False,
        resolve_overlaps=True,
        track_type="tuckin",
    )
    inner_labels = [label for label in external_labels if label.get("is_inner")]
    assert inner_labels

    feature_inner_intervals = circular_labels_module._build_inner_feature_radius_intervals(
        feature_dict,
        total_length,
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
    )
    assert feature_inner_intervals

    min_bbox_clearance = float("inf")
    for label in inner_labels:
        label_intervals = circular_labels_module._label_genome_intervals_for_clearance(label, total_length)
        assert label_intervals

        local_inner_radius = circular_labels_module._min_inner_feature_radius_for_intervals(
            feature_inner_intervals,
            label_intervals,
            total_length,
        )
        if local_inner_radius <= 0.0:
            continue

        required_max_radius = (
            local_inner_radius
            - circular_labels_module.MIN_OUTER_LABEL_TEXT_CLEARANCE_PX
            - circular_labels_module.OUTER_LABEL_FEATURE_CLEARANCE_SAFETY_PX
        )
        bbox_max_radius = circular_labels_module._label_bbox_max_radius(
            label,
            total_length,
            minimum_margin=0.0,
        )
        min_bbox_clearance = min(min_bbox_clearance, required_max_radius - bbox_max_radius)

    assert math.isfinite(min_bbox_clearance)
    assert min_bbox_clearance >= -1.5


def test_nc001454_tuckin_resolve_overlaps_inner_middle_to_label_segments_avoid_feature_annulus() -> None:
    external_labels, total_length, cfg, feature_dict = _load_nc001454_external_labels_with_inner_resolve(
        label_font_size=14.0,
        strandedness=False,
        resolve_overlaps=True,
        track_type="tuckin",
    )
    inner_labels = [label for label in external_labels if label.get("is_inner")]
    assert inner_labels

    feature_inner_intervals = circular_labels_module._build_inner_feature_radius_intervals(
        feature_dict,
        total_length,
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
    )
    feature_outer_intervals = circular_labels_module._build_outer_feature_radius_intervals(
        feature_dict,
        total_length,
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
    )
    assert feature_inner_intervals
    assert feature_outer_intervals

    def segment_crosses_feature_annulus(
        p1: tuple[float, float],
        p2: tuple[float, float],
        *,
        samples: int = 96,
    ) -> bool:
        x1, y1 = p1
        x2, y2 = p2
        for sample_idx in range(1, samples):
            t = float(sample_idx) / float(samples)
            point_x = x1 + (x2 - x1) * t
            point_y = y1 + (y2 - y1) * t
            point_radius = math.hypot(point_x, point_y)
            point_position = (
                ((math.degrees(math.atan2(point_y, point_x)) + 90.0) % 360.0) / 360.0
            ) * float(total_length)
            local_inner_radius = circular_labels_module._min_inner_feature_radius_at_position(
                feature_inner_intervals,
                point_position,
                total_length,
            )
            local_outer_radius = circular_labels_module._max_outer_feature_radius_at_position(
                feature_outer_intervals,
                point_position,
                total_length,
            )
            if local_inner_radius <= 0.0 or local_outer_radius <= 0.0:
                continue
            if (local_inner_radius + 0.5) < point_radius < (local_outer_radius - 0.5):
                return True
        return False

    for label in inner_labels:
        middle_point = (float(label["middle_x"]), float(label["middle_y"]))
        leader_start = (
            float(label.get("leader_start_x", label["start_x"])),
            float(label.get("leader_start_y", label["start_y"])),
        )
        assert not segment_crosses_feature_annulus(middle_point, leader_start)


def test_nc001454_tuckin_resolve_overlaps_inner_labels_anchor_on_the_feature_inner_outline() -> None:
    """Inner leaders of a displaced lane start on the inner edge their feature is drawn with at the label's angle:
    the lane's inner edge on a shaft, the head's edge inside an arrowhead (OV-3641; arrows shorter than one head
    anchored at the centre before)."""
    external_labels, total_length, cfg, feature_dict = _load_nc001454_external_labels_with_inner_resolve(
        label_font_size=14.0,
        strandedness=False,
        resolve_overlaps=True,
        track_type="tuckin",
    )
    inner_labels = [label for label in external_labels if label.get("is_inner")]
    assert inner_labels

    shaft_width_ratio = float(cfg.objects.features.arrow_geometry.shaft_width_ratio)
    automatic_head_bp = calculate_circular_arrow_length(total_length)
    in_head = 0
    for label in inner_labels:
        feature_object = feature_dict[label["stable_id"]]
        inner, center, outer = (
            float(label["feature_inner_radius_px"]),
            float(label["feature_center_radius_px"]),
            float(label["feature_outer_radius_px"]),
        )
        head_bp = resolve_circular_arrow_head_length_bp(
            cfg.objects.features.arrow_geometry.head_length_ratio,
            outer - inner,
            automatic_head_bp,
            total_length,
            center,
            shaft_width_ratio,
        )
        drawn_inner, _drawn_outer = circular_feature_edge_radii(
            feature_object, total_length, head_bp, (inner, center, outer), shaft_width_ratio
        ).radii_at(float(label["middle"]))
        anchor_radius = math.hypot(float(label["feature_anchor_x"]), float(label["feature_anchor_y"]))
        assert math.isclose(anchor_radius, drawn_inner, abs_tol=1e-6)
        assert inner - 1e-6 <= anchor_radius <= center - 0.5
        in_head += int(anchor_radius > inner + 0.5)

    assert in_head > 0


def test_circular_assembly_reuses_precalculated_labels_once() -> None:
    input_path = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    record = SeqIO.read(str(input_path), "genbank")
    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]

    config_dict = load_config_toml("gbdraw.data", "config.toml")
    config_dict = modify_config_dict(
        config_dict,
        {
            "labels.circular.scope": "outer",
            "canvas.strandedness": True,
            "canvas.circular.track_type": 'tuckin',
            "canvas.resolve_overlaps": False,
            "labels.font_size.short": 22.0,
            "labels.font_size.long": 22.0,
            "labels.font_size.linear.short": 22.0,
            "labels.font_size.linear.long": 22.0,
        },
    )

    counts = {"assemble": 0}
    original_assemble_prepare = circular_assemble_module.prepare_label_list

    def wrap_counter(counter_key: str, original_func):
        def wrapped(*args, **kwargs):
            counts[counter_key] += 1
            return original_func(*args, **kwargs)

        return wrapped

    circular_assemble_module.prepare_label_list = wrap_counter("assemble", original_assemble_prepare)
    try:
        _ = assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=GbdrawConfig.from_dict(config_dict),
                selected_features_set=selected_features,
                output_prefix="tmp",
                legend="left",
            ),
        )
    finally:
        circular_assemble_module.prepare_label_list = original_assemble_prepare

    assert counts["assemble"] == 1


@pytest.mark.parametrize(
    ("placement", "expected"),
    (
        ("upper_left", Aabb(100.0, 200.0, 220.0, 260.0)),
        ("upper_right", Aabb(380.0, 200.0, 500.0, 260.0)),
        ("lower_left", Aabb(100.0, 540.0, 220.0, 600.0)),
        ("lower_right", Aabb(380.0, 540.0, 500.0, 600.0)),
    ),
)
def test_overlay_collision_bounds_come_from_composition_plan(
    placement: str,
    expected: Aabb,
) -> None:
    bounds = circular_assemble_module._overlay_legend_bounds_for_collision(
        legend_measurement=SimpleNamespace(
            local_bounds=Aabb(-10.0, -5.0, 110.0, 55.0)
        ),
        primary_bounds=Aabb(100.0, 200.0, 500.0, 600.0),
        placement=circular_assemble_module.LegendPlacement(placement),
        record_obstacles=(Aabb(250.0, 350.0, 350.0, 450.0),),
    )

    assert bounds == expected


def test_overlay_collision_bounds_are_none_when_the_record_takes_the_corner() -> None:
    """OV-4461: a Legend that slides off its corner moves no labels."""
    bounds = circular_assemble_module._overlay_legend_bounds_for_collision(
        legend_measurement=SimpleNamespace(
            local_bounds=Aabb(-10.0, -5.0, 110.0, 55.0)
        ),
        primary_bounds=Aabb(100.0, 200.0, 500.0, 600.0),
        placement=circular_assemble_module.LegendPlacement("upper_left"),
        record_obstacles=(Aabb(100.0, 200.0, 150.0, 250.0),),
    )

    assert bounds is None


def test_label_legend_collision_prefers_label_shift() -> None:
    labels, total_length, canvas_config, legend_config = _make_legend_collision_fixture()
    legend_bounds = _fixture_legend_bounds(canvas_config, legend_config)
    original_legend_x = canvas_config.legend_offset_x
    original_legend_y = canvas_config.legend_offset_y
    original_radius = math.hypot(labels[0]["start_x"], labels[0]["start_y"])

    circular_assemble_module._resolve_label_legend_collisions(labels, total_length, canvas_config, legend_bounds)

    assert not circular_assemble_module._labels_collide_with_legend(labels, total_length, canvas_config, legend_bounds)
    assert canvas_config.legend_offset_x == original_legend_x
    assert canvas_config.legend_offset_y == original_legend_y
    shifted_radius = math.hypot(labels[0]["start_x"], labels[0]["start_y"])
    assert math.isclose(shifted_radius, original_radius, abs_tol=0.5)
    assert abs(labels[0]["start_y"]) > 0.1


def test_docked_legend_collision_does_not_mutate_labels_or_canvas() -> None:
    labels, total_length, canvas_config, legend_config = _make_legend_collision_fixture()
    legend_bounds = _fixture_legend_bounds(canvas_config, legend_config)
    canvas_config.legend_position = "right"
    original_labels = copy.deepcopy(labels)
    original_canvas = vars(canvas_config).copy()

    circular_assemble_module._resolve_label_legend_collisions(
        labels,
        total_length,
        canvas_config,
        legend_bounds,
    )

    assert labels == original_labels
    assert vars(canvas_config) == original_canvas
    assert circular_assemble_module._labels_collide_with_legend(
        labels,
        total_length,
        canvas_config,
        legend_bounds,
    )


def test_label_legend_collision_keeps_feature_order_by_moving_neighbor_block() -> None:
    labels, total_length, canvas_config, legend_config = _make_order_sensitive_legend_collision_fixture()
    legend_bounds = _fixture_legend_bounds(canvas_config, legend_config)
    initial_low_y = labels[0]["start_y"]
    initial_high_y = labels[1]["start_y"]

    assert circular_assemble_module._legend_collision_indices(labels, total_length, canvas_config, legend_bounds) == [1]

    circular_assemble_module._resolve_label_legend_collisions(labels, total_length, canvas_config, legend_bounds)

    assert not circular_assemble_module._labels_collide_with_legend(labels, total_length, canvas_config, legend_bounds)

    low_unwrapped = _label_unwrapped_angle_for_order_test(labels[0], total_length)
    high_unwrapped = _label_unwrapped_angle_for_order_test(labels[1], total_length)
    assert low_unwrapped < high_unwrapped

    # Neighbor label should move together to preserve order during legend avoidance.
    assert abs(labels[0]["start_y"] - initial_low_y) > 0.1
    assert abs(labels[1]["start_y"] - initial_high_y) > 0.1


@pytest.mark.circular
@pytest.mark.parametrize(
    ("track_type", "separate_strands", "refuses"),
    (("tuckin", False, True), ("tuckin", True, True), ("middle", True, False)),
)
def test_corner_legend_shift_adds_no_crossing_leaders(
    track_type: str, separate_strands: bool, refuses: bool, monkeypatch: pytest.MonkeyPatch
) -> None:
    """OV-4451: moving labels off a corner Legend never makes leaders cross.

    HmmtDNA packs its outer labels without a crossing; the label shift away from a lower-left Legend moved the
    text of a block of labels along its circle, kept their elbows, and so made three leaders cross. Where
    ``refuses`` is set, the shift runs and refuses at least one candidate for the defects it would add. On the
    separate-strands middle map "NADH dehydrogenase subunit 4" fits inside its feature, so the first shift adds no
    defect and is kept; that figure is checked for overlaps and crossings only.
    """

    defect_counts: list[int] = []
    count_defects = circular_assemble_module._drawn_defect_count

    def counting_defects(labels, total_length, moved=None):
        count = count_defects(labels, total_length, moved)
        if moved is not None:
            defect_counts.append(count)
        return count

    refused_for_defects: list[bool] = []
    keeps_order_and_fit = circular_assemble_module._shift_keeps_order_and_fit

    def recording_shift(labels, total_length, side_indices, moved, allowed_defects):
        counted = len(defect_counts)
        kept = keeps_order_and_fit(labels, total_length, side_indices, moved, allowed_defects)
        refused_for_defects.append(len(defect_counts) > counted and defect_counts[-1] > allowed_defects)
        return kept

    monkeypatch.setattr(circular_assemble_module, "_drawn_defect_count", counting_defects)
    monkeypatch.setattr(circular_assemble_module, "_shift_keeps_order_and_fit", recording_shift)

    from gbdraw.api.diagram import _circular_label_layouts, build_circular_diagram
    from gbdraw.api.options import CircularDiagramOptions, CircularOutputOptions

    record = SeqIO.read(str(Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"), "genbank")
    cfg = GbdrawConfig.from_dict(
        modify_config_dict(
            load_config_toml("gbdraw.data", "config.toml"),
            {
                "labels.filtering.blacklist_keywords": [],
                "labels.circular.scope": "outer",
                "canvas.strandedness": separate_strands,
                "canvas.circular.track_type": track_type,
            },
        )
    )

    diagram = build_circular_diagram(
        record, options=CircularDiagramOptions(config=cfg, output=CircularOutputOptions(legend="lower_left"))
    )

    (layout,) = _circular_label_layouts(diagram)
    assert layout.fit.overlap_pairs == 0
    assert layout.fit.crossing_pairs == 0
    if refuses:
        assert any(refused_for_defects)


@pytest.mark.parametrize(
    "style",
    [FeatureLabelStyle(line="none", protection="none", italic_gene_labels=False), FeatureLabelStyle(line="under", protection="box", italic_gene_labels=False)],
    ids=["plain", "underline_box"],
)
def test_external_label_fitting_returns_paint_bounds_without_mutating_canvas(style: FeatureLabelStyle) -> None:
    total_length = 4000
    labels = [
        {
            "label_text": "hypothetical protein",
            "font_family": "Liberation Sans",
            "font_style": "normal",
            "middle": 1000,
            "start_x": 470.0,
            "start_y": 0.0,
            "middle_x": 460.0,
            "middle_y": 0.0,
            "leader_start_x": 470.0,
            "leader_start_y": 0.0,
            "feature_anchor_x": 390.0,
            "feature_anchor_y": 0.0,
            "width_px": 120.0,
            "height_px": 20.0,
            "is_inner": False,
            "is_embedded": False,
            # The leader is 0.07 em wide: 1.4 px at 20 px.
            "font_size": 20.0,
        }
    ]
    canvas_config = SimpleNamespace(
        total_width=1000.0,
        total_height=1000.0,
        offset_x=500.0,
        offset_y=500.0,
        legend_offset_x=0.0,
        legend_offset_y=0.0,
        length_param="short",
        profile=SimpleNamespace(label_style=style),
    )
    original_canvas = vars(canvas_config).copy()
    original_labels = copy.deepcopy(labels)

    obstacles = circular_assemble_module._external_label_obstacles_on_canvas(
        labels,
        total_length,
        canvas_config,
    )

    # The letters' ink (and what the style draws with them), not the layout box, bounds the label.
    ink = circular_label_ink(labels[0], total_length, style)
    drawn = [point for part in feature_label_drawn_parts(ink, style) for point in part]
    assert len(obstacles) == 1
    assert obstacles[0].max_x == pytest.approx(500.0 + max([ink.ink.max_x, *(x for x, _y in drawn)]))
    assert obstacles[0].min_y == pytest.approx(500.0 + min([ink.ink.min_y, *(y for _x, y in drawn)]))
    assert obstacles[0].max_x != pytest.approx(500.0 + 470.0 + 120.0)
    assert obstacles[0].min_x == pytest.approx(889.3)
    assert obstacles[0].max_x > canvas_config.total_width
    assert vars(canvas_config) == original_canvas
    assert labels == original_labels
    # The layout box does not reach the paint bounds.
    resized = [{**labels[0], "width_px": 999.0, "height_px": 99.0}]
    assert circular_assemble_module._external_label_obstacles_on_canvas(resized, total_length, canvas_config) == obstacles


def test_hmmtdna_label_override_keeps_current_embedded_flags() -> None:
    input_path = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    record = SeqIO.read(str(input_path), "genbank")

    config_dict = load_config_toml("gbdraw.data", "config.toml")
    config_dict = modify_config_dict(
        config_dict,
        {
            "labels.circular.scope": "outer",
            "canvas.strandedness": True,
            "canvas.circular.track_type": 'tuckin',
            "canvas.resolve_overlaps": False,
        },
    )
    override_template_config = copy.deepcopy(config_dict)
    cfg = GbdrawConfig.from_dict(config_dict)

    default_colors = load_default_colors("", "default")
    color_table = None
    color_table, default_colors = preprocess_color_tables(color_table, default_colors)

    baseline_filtering = preprocess_label_filtering(cfg.labels.filtering.as_dict())
    selected_features = ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "misc_RNA", "repeat_region"]
    baseline_feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        cfg.canvas.strandedness,
        cfg.canvas.resolve_overlaps,
        baseline_filtering,
    )
    baseline_labels = prepare_label_list(
        baseline_feature_dict,
        len(record.seq),
        cfg.canvas.circular.radius,
        cfg.canvas.circular.track_ratio,
        CircularRenderProfile(cfg),
    ).labels

    nd4_baseline = next(
        label for label in baseline_labels if label.get("label_text") == "NADH dehydrogenase subunit 4"
    )
    srna_baseline = next(label for label in baseline_labels if label.get("label_text") == "s-rRNA")
    assert not bool(nd4_baseline["is_embedded"])
    assert bool(srna_baseline["is_embedded"])

    override_df = pd.DataFrame(
        [
            ["*", "*", "label", "^NADH dehydrogenase subunit 4$", "ND4"],
            ["*", "*", "label", "^s-rRNA$", "12S rRNA"],
        ],
        columns=["record_id", "feature_type", "qualifier", "value", "label_text"],
    )
    override_config_dict = copy.deepcopy(override_template_config)
    override_config_dict["labels"]["filtering"]["label_override_df"] = override_df
    override_cfg = GbdrawConfig.from_dict(override_config_dict)
    override_filtering = preprocess_label_filtering(override_cfg.labels.filtering.as_dict())
    override_feature_dict, _ = create_feature_dict(
        record,
        color_table,
        selected_features,
        default_colors,
        override_cfg.canvas.strandedness,
        override_cfg.canvas.resolve_overlaps,
        override_filtering,
    )
    override_labels = prepare_label_list(
        override_feature_dict,
        len(record.seq),
        override_cfg.canvas.circular.radius,
        override_cfg.canvas.circular.track_ratio,
        CircularRenderProfile(override_cfg),
    ).labels

    nd4_override = next(label for label in override_labels if label.get("label_text") == "ND4")
    # "12S ribosomal RNA" does not fit s-rRNA at the lane centre it is drawn on, inside the axis (OV-3646).
    srna_override = next(label for label in override_labels if label.get("label_text") == "12S rRNA")
    assert bool(nd4_override["is_embedded"])
    assert bool(srna_override["is_embedded"])


def _tobacco_cli_default_cfg(label_font_size: float) -> GbdrawConfig:
    """``gbdraw circular --separate_strands --track_type tuckin --labels out`` defaults.

    The CLI's default label blacklist is empty, unlike the packaged config.
    """

    config_dict = modify_config_dict(
        load_config_toml("gbdraw.data", "config.toml"),
        {
            "labels.filtering.blacklist_keywords": [],
            "labels.circular.scope": "outer",
            "canvas.strandedness": True,
            "canvas.circular.track_type": "tuckin",
            "labels.font_size.short": label_font_size,
            "labels.font_size.long": label_font_size,
        },
    )
    return GbdrawConfig.from_dict(config_dict)


def _drawn_external_labels(monkeypatch: pytest.MonkeyPatch, *, inner: bool = False) -> list[list[dict]]:
    """Capture the outer (or ``inner``) label list each assembly hands to the label drawer."""

    drawn: list[list[dict]] = []
    original = circular_assemble_module.add_labels_group_on_canvas

    def capture(canvas, *args, **kwargs):
        if kwargs.get("phase") == "leaders":
            drawn.append(
                [
                    label
                    for label in kwargs["precalculated_labels"]
                    if not label.get("is_embedded") and bool(label.get("is_inner")) == inner
                ]
            )
        return original(canvas, *args, **kwargs)

    monkeypatch.setattr(circular_assemble_module, "add_labels_group_on_canvas", capture)
    return drawn


@pytest.mark.circular
def test_tobacco_14pt_outer_labels_that_overlap_are_not_drawn() -> None:
    """OV-456 / LP-D42: overlapping outer labels are never drawn; the error offers a fitting row."""

    from gbdraw.api.diagram import build_circular_diagram
    from gbdraw.api.options import CircularDiagramOptions
    from gbdraw.config.modify import with_config_overrides
    from gbdraw.api.diagram import _circular_label_layouts
    from gbdraw.exceptions import LabelsDoNotFitError
    from gbdraw.labels.fit import LabelFit

    record = SeqIO.read(str(Path(__file__).parent / "test_inputs" / "NC_001879.gbk"), "genbank")
    cfg = _tobacco_cli_default_cfg(14.0)

    with pytest.raises(LabelsDoNotFitError) as raised:
        build_circular_diagram(record, options=CircularDiagramOptions(config=cfg))

    report = raised.value.report
    assert not report.drawn
    (failing,) = report.records
    assert failing.label_count == 140
    assert failing.font_size == pytest.approx(14.0)
    assert failing.fit.overlap_pairs > 0
    assert raised.value.diagnostic == {
        "code": "LABEL_LAYOUT",
        "labelFitCounts": (
            f"Overlapping label pairs: {failing.fit.overlap_pairs}."
            f" Crossing leader pairs: {failing.fit.crossing_pairs}."
        ),
    }
    assert [row.kind for row in report.rows] == [
        "outward_both",
        "outward_vertical",
        "outward_horizontal",
        "smaller_font",
        "tighter_rows",
        "combination",
    ]
    vertical = report.rows[1]
    assert vertical.values is not None
    assert vertical.canvas_size is not None
    assert str(raised.value).startswith(
        f"NC_001879.2: 140 outer labels do not fit at 14 px ({failing.fit.overlap_pairs} label pairs overlap,"
    )
    assert "Nothing was drawn.\nRun again with one of:\n" in str(raised.value)

    fitted = build_circular_diagram(
        record,
        options=CircularDiagramOptions(config=with_config_overrides(cfg, vertical.values)),
    )
    (layout,) = _circular_label_layouts(fitted)
    assert layout.label_counts["circular_outer"] == 140
    assert layout.fit == LabelFit(overlap_pairs=0, crossing_pairs=0)


def _smallest_row_gap_px(labels: list[dict], total_length: int) -> float:
    """Smallest vertical gap between two labels whose boxes share an x range."""

    smallest = math.inf
    for index, first in enumerate(labels):
        first_x = circular_labels_module._label_x_bounds(first, 0.0)
        first_y = circular_labels_module._label_y_bounds(first, total_length, 0.0)
        for second in labels[index + 1:]:
            second_x = circular_labels_module._label_x_bounds(second, 0.0)
            if first_x[1] <= second_x[0] or second_x[1] <= first_x[0]:
                continue
            second_y = circular_labels_module._label_y_bounds(second, total_length, 0.0)
            smallest = min(smallest, max(second_y[0] - first_y[1], first_y[0] - second_y[1]))
    return smallest


@pytest.mark.circular
def test_dense_outer_label_rows_follow_circular_label_spacing(monkeypatch: pytest.MonkeyPatch) -> None:
    """OV-479: maps with 50 or more outer labels keep ``labels.spacing.circular`` between rows."""

    record = SeqIO.read(str(Path(__file__).parent / "test_inputs" / "MjeNMV.gbk"), "genbank")
    total_length = len(record.seq)
    drawn = _drawn_external_labels(monkeypatch)
    gaps: dict[float, float] = {}
    for spacing in (0.5, 3.0):
        config_dict = modify_config_dict(
            load_config_toml("gbdraw.data", "config.toml"),
            {
                "labels.circular.scope": "outer",
                "canvas.strandedness": True,
                "labels.spacing.circular": spacing,
            },
        )
        assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=GbdrawConfig.from_dict(config_dict),
                legend="none",
            ),
        )
        assert len(drawn[-1]) >= circular_labels_module.LEGACY_PLACEMENT_LABEL_THRESHOLD
        gaps[spacing] = _smallest_row_gap_px(drawn[-1], total_length)

    assert gaps[3.0] > gaps[0.5] + 1.0


_METAZOAN_MITOCHONDRIA = Path(__file__).parent.parent / "gbdraw" / "web" / "tutorial-data" / "metazoan-mitochondria-four"


def _cli_external_labels(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    tmp_path: Path,
    gbk: Path,
    *extra: str,
    scope: str = "out",
    inner: bool = False,
) -> tuple[list[dict], str]:
    """Run ``gbdraw circular --labels <scope>`` in-process; return the drawn outer (or ``inner``) labels and stderr."""

    import sys

    from gbdraw import cli

    drawn = _drawn_external_labels(monkeypatch, inner=inner)
    output = tmp_path / gbk.stem
    monkeypatch.setattr(
        sys,
        "argv",
        ["gbdraw", "circular", "--gbk", str(gbk), "--labels", scope, *extra, "-o", str(output), "-f", "svg"],
    )
    cli.main()
    return drawn[-1], capsys.readouterr().err


def _clockwise_label_order(labels: list[dict]) -> list[str]:
    """Label texts in the order their anchors appear clockwise from the top of the circle."""

    def clockwise_from_top(label: dict) -> float:
        return (math.degrees(math.atan2(float(label["start_y"]), float(label["start_x"]))) + 90.0) % 360.0

    return [str(label["label_text"]) for label in sorted(labels, key=clockwise_from_top)]


def _is_cyclic_rotation(order: list[str], expected: list[str]) -> bool:
    return len(order) == len(expected) and any(order[i:] + order[:i] == expected for i in range(len(order)))


def _feature_order(labels: list[dict]) -> list[str]:
    return [str(label["label_text"]) for label in sorted(labels, key=lambda label: float(label["middle"]))]


@pytest.mark.circular
@pytest.mark.parametrize("font_size", [None, "16"])
def test_drosophila_outer_labels_keep_feature_order_across_the_origin(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    tmp_path: Path,
    font_size: str | None,
) -> None:
    """OV-1366 (Owner D-25 A): tRNA-Ile, the first feature after the origin, keeps its place before
    tRNA-Gln and tRNA-Met; it was moved past ND2, its leader crossed three others, and the CLI warned."""

    extra = () if font_size is None else ("--label_font_size", font_size)
    labels, stderr = _cli_external_labels(
        monkeypatch, capsys, tmp_path, _METAZOAN_MITOCHONDRIA / "NC_024511.2.gb", *extra
    )

    order = _clockwise_label_order(labels)
    assert _is_cyclic_rotation(order, _feature_order(labels)), order
    ile = order.index("tRNA-Ile")
    assert order[(ile + 1) % len(order)] == "tRNA-Gln"
    assert order[(ile + 2) % len(order)] == "tRNA-Met"
    total_length = len(SeqIO.read(str(_METAZOAN_MITOCHONDRIA / "NC_024511.2.gb"), "genbank").seq)
    shapes = circular_labels_module.circular_label_shapes(labels, total_length)
    assert crossing_pairs([shape.leader for shape in shapes]) == []
    assert "do not fit" not in stderr


def _clockwise_descents(labels: list[dict]) -> int:
    """How often a label in list (feature) order sits counter-clockwise of the one before it, cyclically."""

    angles = [(math.degrees(math.atan2(float(label["start_y"]), float(label["start_x"]))) + 90.0) % 360.0 for label in labels]
    return sum(1 for index, angle in enumerate(angles) if angle > angles[(index + 1) % len(angles)])


@pytest.mark.circular
def test_zebrafish_outer_labels_near_the_origin_stay_at_their_features(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    tmp_path: Path,
) -> None:
    """OV-1366 (Owner D-25 A): the hemisphere pass moved tRNA-Pro, the last label, across the origin
    and out of order; the later passes restored the order by pushing tRNA-Thr and tRNA-Pro 10-17 degrees
    counter-clockwise of their features. The pass now keeps the cyclic order, so both stay at their features."""

    refine = circular_labels_module._refine_labels_to_preferred_hemisphere
    added_descents: list[int] = []

    def checked_refine(labels, *args, **kwargs):
        before = _clockwise_descents(labels)
        refined = refine(labels, *args, **kwargs)
        added_descents.append(_clockwise_descents(refined) - before)
        return refined

    monkeypatch.setattr(circular_labels_module, "_refine_labels_to_preferred_hemisphere", checked_refine)
    gbk = _METAZOAN_MITOCHONDRIA / "NC_002333.2.gb"
    labels, _ = _cli_external_labels(monkeypatch, capsys, tmp_path, gbk)

    assert added_descents and max(added_descents) <= 0
    order = _clockwise_label_order(labels)
    assert _is_cyclic_rotation(order, _feature_order(labels)), order
    assert order[(order.index("tRNA-Thr") + 1) % len(order)] == "tRNA-Pro"
    total_length = len(SeqIO.read(str(gbk), "genbank").seq)
    for label in labels:
        if label["label_text"] in {"tRNA-Thr", "tRNA-Pro"}:
            anchor = math.degrees(math.atan2(float(label["start_y"]), float(label["start_x"])))
            assert _angle_diff(anchor, angle_from_middle(float(label["middle"]), total_length)) < 2.0, label["label_text"]


_EXAMPLES = Path(__file__).parent.parent / "examples"


@pytest.mark.circular
@pytest.mark.parametrize("genome", ["MelaMJNV", "MellatMJNV"])
def test_dense_inner_labels_keep_feature_order_across_the_origin(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    tmp_path: Path,
    genome: str,
) -> None:
    """OV-1376 (D-26): the label solver kept the inner labels in a straight chain from the seam, which
    could span more than a full circle; with every pass bounded across the origin, both figures draw
    with the inner labels in feature order and nothing that needs a notice."""

    labels, stderr = _cli_external_labels(
        monkeypatch, capsys, tmp_path, _EXAMPLES / f"{genome}.gb", scope="both", inner=True
    )

    order = _clockwise_label_order(labels)
    assert _is_cyclic_rotation(order, _feature_order(labels)), order
    assert "do not fit" not in stderr


def test_cyclic_order_is_stable_once_kept() -> None:
    """A chain already in cyclic order reports no move, so the label optimizer can stop early."""
    angles = [0.9, 0.9, 0.9, 30.9]
    assert circular_labels_module._keep_cyclic_order(angles, 0.05) is True
    assert [circular_labels_module._keep_cyclic_order(angles, 0.05) for _ in range(3)] == [False, False, False]

    wrapped = [10.0, 200.0, 365.0, 369.98]
    circular_labels_module._keep_cyclic_order(wrapped, 0.05)
    circular_labels_module._keep_cyclic_order(wrapped, 0.05)
    assert circular_labels_module._keep_cyclic_order(wrapped, 0.05) is False
    assert wrapped[-1] <= wrapped[0] + 360.0 - 0.05 + 1e-9


def _at_skew_recipe_label_text(tmp_path: Path, legend: str, *extra: str) -> list[tuple[str, ...]]:
    """The AT skew Gallery recipe's feature label text, in the labels' own (record-centred) coordinates."""
    import xml.etree.ElementTree as ET

    import gbdraw.circular as circular_cli_module

    inputs = Path("tests/test_inputs")
    gallery = Path("gbdraw/web/gallery/files")
    output = tmp_path / f"atskew_{legend}"
    circular_cli_module.circular_main(
        [
            "--gbk", str(inputs / "HmmtDNA.gbk"), "--species", "<i>Homo sapiens</i>",
            "-k", "CDS,rRNA,tRNA,tmRNA,ncRNA,repeat_region", "-p", "ajisai", "--window", "500", "--step", "50",
            "--definition_font_size", "28", "--label_font_size", "20", "--track_type", "middle", "--labels",
            "--qualifier_priority", str(gallery / "HmmtDNA_qualifier_priority.tsv"),
            "--circular_track_axis_index", "0",
            "--circular_track_slot", "features:features@lane_direction=split",
            "--circular_track_slot", "gc_content:dinucleotide_content@w=0.1",
            "--circular_track_slot", "gc_skew:dinucleotide_skew@w=0.1",
            "--circular_track_slot",
            "a_skew_2:dinucleotide_skew@w=0.1,nt=AT,positive_color=#deaf6e,negative_color=#7294e3,legend_label=AT skew",
            "--circular_track_slot", "ticks:ticks@tick_label_layout=label_in_tick_out",
            "-l", legend, *extra, "-f", "svg", "-o", str(output),
        ]
    )
    root = ET.parse(f"{output}.svg").getroot()
    group = root.find(".//{http://www.w3.org/2000/svg}g[@id='label_text']")
    assert group is not None
    return [
        (str(element.text), *(element.attrib.get(name, "") for name in ("x", "y", "transform")))
        for element in group.iter("{http://www.w3.org/2000/svg}text")
    ]


@pytest.mark.circular
def test_corner_legend_that_grows_the_canvas_does_not_move_labels(tmp_path: Path) -> None:
    """OV-1609: the corner the label pass clears is the one the final plan can take.

    Upper Right does not fit beside the AT skew recipe's circle, so the Legend
    grows the canvas; the labels stay where Legend Right leaves them.
    """
    assert _at_skew_recipe_label_text(tmp_path, "upper_right") == _at_skew_recipe_label_text(tmp_path, "right")


@pytest.mark.circular
def test_corner_legend_that_fits_beside_the_circle_still_moves_labels(tmp_path: Path) -> None:
    """The Legend takes the corner the label pass freed for it (C-MT-upper_left, on the tuckin lanes).

    On the middle lanes ND4's label fits inside ND4 since OV-3649, the figure's left edge moves in, and Upper Left
    no longer fits beside the circle: the canvas widens (OV-3905, to be pinned on the middle lanes when it is
    fixed)."""
    import json
    import xml.etree.ElementTree as ET

    import gbdraw.circular as circular_cli_module

    def render(legend: str) -> tuple[list[tuple[str, ...]], dict]:
        output = tmp_path / f"mt_{legend}"
        circular_cli_module.circular_main(
            [
                "--gbk", "tests/test_inputs/HmmtDNA.gbk", "--separate_strands", "--track_type", "tuckin",
                "--labels", "out", "--species", "<i>Homo sapiens</i>", "-l", legend,
                "-f", "svg", "-o", str(output),
            ]
        )
        root = ET.parse(f"{output}.svg").getroot()
        group = root.find(".//{http://www.w3.org/2000/svg}g[@id='label_text']")
        assert group is not None
        labels = [
            (str(element.text), *(element.attrib.get(name, "") for name in ("x", "y")))
            for element in group.iter("{http://www.w3.org/2000/svg}text")
        ]
        return labels, json.loads(root.attrib["data-gbdraw-composition"])

    corner_labels, corner = render("upper_left")
    side_labels, _ = render("right")
    assert corner_labels != side_labels
    primary = corner["primary"]["finalBounds"]
    legend = corner["legend"]
    legend_x = legend["localBounds"]["x"] + legend["automaticTranslation"][0]
    legend_y = legend["localBounds"]["y"] + legend["automaticTranslation"][1]
    assert (legend_x, legend_y) == pytest.approx((primary["x"], primary["y"]))


@pytest.mark.circular
def test_corner_legend_that_slides_leaves_the_labels_where_they_are(tmp_path: Path) -> None:
    """OV-4461: the label pass clears only a Legend that sits at its corner.

    In this figure the record takes the corner, so the Legend moves sideways
    at its corner's height (PD-OI-2224). The labels stay where a docked Legend
    leaves them, and the final plan places the Legend clear of them.
    """
    import json
    import xml.etree.ElementTree as ET

    import gbdraw.circular as circular_cli_module

    def render(legend: str) -> tuple[list[tuple[str, ...]], dict]:
        output = tmp_path / f"mt_spreadout_{legend}"
        circular_cli_module.circular_main(
            [
                "--gbk", "tests/test_inputs/HmmtDNA.gbk", "--separate_strands", "--track_type", "spreadout",
                "--labels", "out", "-l", legend, "-f", "svg", "-o", str(output),
            ]
        )
        root = ET.parse(f"{output}.svg").getroot()
        group = root.find(".//{http://www.w3.org/2000/svg}g[@id='label_text']")
        assert group is not None
        labels = [
            (str(element.text), *(element.attrib.get(name, "") for name in ("x", "y")))
            for element in group.iter("{http://www.w3.org/2000/svg}text")
        ]
        return labels, json.loads(root.attrib["data-gbdraw-composition"])

    corner_labels, corner = render("upper_left")
    side_labels, _ = render("right")
    assert corner_labels == side_labels
    primary = corner["primary"]["finalBounds"]
    legend = corner["legend"]
    local = legend["localBounds"]
    dx, dy = legend["automaticTranslation"]
    legend_box = (local["x"] + dx, local["y"] + dy, local["x"] + local["width"] + dx, local["y"] + local["height"] + dy)
    assert legend_box[1] == pytest.approx(primary["y"])
    for obstacle in corner["overlayObstacles"]:
        assert not (
            legend_box[0] < obstacle["x"] + obstacle["width"]
            and legend_box[2] > obstacle["x"]
            and legend_box[1] < obstacle["y"] + obstacle["height"]
            and legend_box[3] > obstacle["y"]
        ), obstacle


def test_labels_stay_put_for_a_corner_legend_taller_than_the_circle_figure(tmp_path: Path) -> None:
    """OV-4584: a corner Legend taller than the circle figure never stays at its corner.

    With one Legend row per gene the Legend is taller than the circle figure,
    so the final plan places it beside the figure at its corner's height. The
    label pass predicts it from the same rule and moves no label: the labels
    are those of the figure with the Legend on the right, and no leader runs
    through another label's text.
    """
    import colorsys
    import xml.etree.ElementTree as ET

    import gbdraw.circular as circular_cli_module
    from gbdraw.core.text import calculate_svg_bbox_dimensions

    record = SeqIO.read("tests/test_inputs/HmmtDNA.gbk", "genbank")
    genes = list(
        dict.fromkeys(
            feature.qualifiers["gene"][0]
            for feature in record.features
            if feature.type in {"CDS", "tRNA", "rRNA"} and "gene" in feature.qualifiers
        )
    )
    rows = []
    for index, gene in enumerate(genes):
        red, green, blue = colorsys.hsv_to_rgb(index / len(genes), 0.55, 0.85)
        color = f"#{round(red * 255):02x}{round(green * 255):02x}{round(blue * 255):02x}"
        rows.extend(f"{kind}\tgene\t^{gene}$\t{color}\t{gene}" for kind in ("CDS", "tRNA", "rRNA"))
    table = tmp_path / "per_gene.tsv"
    table.write_text("\n".join(rows) + "\n", encoding="utf-8")
    svg = "{http://www.w3.org/2000/svg}"

    def render(legend: str) -> tuple[list[tuple[str, ...]], ET.Element]:
        output = tmp_path / f"mt_middle_{legend}"
        circular_cli_module.circular_main(
            [
                "--gbk", "tests/test_inputs/HmmtDNA.gbk", "--track_type", "middle", "--labels", "out",
                "-l", legend, "-t", str(table), "-f", "svg", "-o", str(output),
            ]
        )
        root = ET.parse(f"{output}.svg").getroot()
        group = root.find(f".//{svg}g[@id='label_text']")
        assert group is not None
        labels = [
            (str(element.text), *(element.attrib.get(name, "") for name in ("x", "y")))
            for element in group.iter(f"{svg}text")
        ]
        return labels, root

    corner_labels, root = render("upper_left")
    side_labels, _ = render("right")
    assert len(genes) > 30
    assert corner_labels == side_labels

    texts = root.find(f".//{svg}g[@id='label_text']")
    leaders = root.find(f".//{svg}g[@id='label_leaders']")
    assert texts is not None and leaders is not None
    boxes = []
    for element in texts.iter(f"{svg}text"):
        width, height = calculate_svg_bbox_dimensions(
            str(element.text), element.attrib["font-family"], float(element.attrib["font-size"])
        )
        x, y = float(element.attrib["x"]), float(element.attrib["y"])
        anchor = element.attrib.get("text-anchor", "start")
        min_x = x if anchor == "start" else x - width if anchor == "end" else x - 0.5 * width
        boxes.append(
            (element.attrib["data-label-feature-id"], (min_x, y - 0.5 * height, min_x + width, y + 0.5 * height))
        )
    lines = list(leaders.iter(f"{svg}line"))
    assert lines
    for line in lines:
        start = (float(line.attrib["x1"]), float(line.attrib["y1"]))
        end = (float(line.attrib["x2"]), float(line.attrib["y2"]))
        for feature_id, box in boxes:
            if feature_id != line.attrib["data-label-feature-id"]:
                assert not circular_labels_module._segment_intersects_rect_interior(start, end, box), (
                    feature_id,
                    line.attrib["data-label-feature-id"],
                )
