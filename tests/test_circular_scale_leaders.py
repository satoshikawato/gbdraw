"""OV-3301: feature labels, their leader lines and the scale's numbers.

With a scale standing between the feature track and the outer labels (a ticks slot outside the features, its labels
outside the ticks), the outer labels and their leader elbows stood on the numbers, and the leaders ran through them
("8 kbp", "9 kbp" of NC_002333.2 in docs H-CLI-03). The figures here are drawn by the command line and measured
from the SVG alone: each number's letters as an annular sector (its label path's radius and the letters' measured
ink), each label's letters as a box, each leader as its two lines, each backing as the sector its path draws.
"""

from __future__ import annotations

import math
import re
from pathlib import Path

import pytest

from gbdraw import circular as circular_cli_module
from gbdraw.core.text import text_ink, text_ink_offsets

TUTORIAL_DATA = Path(__file__).resolve().parents[1] / "gbdraw" / "web" / "tutorial-data"
ZEBRAFISH = TUTORIAL_DATA / "metazoan-mitochondria-four" / "NC_002333.2.gb"
HUMAN = TUTORIAL_DATA / "human-mitochondrion" / "HmmtDNA.gbk"
PRIORITY = TUTORIAL_DATA / "shared" / "cds_gene_qualifier_priority.tsv"
SCALE_FIRST = ["--circular_track_order", "ticks,features,gc_content,gc_skew", "--circular_track_axis_index", "1"]
EXPLICIT_OUT = [
    "--circular_track_slot", "ticks:ticks@tick_label_layout=label_out_tick_in",
    "--circular_track_slot", "features:features",
    "--circular_track_slot", "gc_content:dinucleotide_content",
    "--circular_track_axis_index", "1",
]


def _draw(tmp_path: Path, gbk: Path, *args: str) -> str:
    out = tmp_path / "figure"
    circular_cli_module.circular_main(
        ["--gbk", str(gbk), "--qualifier_priority", str(PRIORITY), *args, "-o", str(out), "-f", "svg"]
    )
    return (tmp_path / "figure.svg").read_text(encoding="utf-8")


def _group(svg: str, marker: str) -> tuple[str, str]:
    start = svg.index(marker)
    tag_start = svg.rindex("<g ", 0, start)
    tag_end = svg.index(">", start) + 1
    depth, at = 1, tag_end
    while depth:
        opening, closing = svg.find("<g", at), svg.find("</g>", at)
        if opening != -1 and opening < closing:
            depth, at = depth + 1, opening + 2
        else:
            depth, at = depth - 1, closing + 4
    return svg[tag_start:tag_end], svg[tag_end:at]


def _wrapped(angle: float) -> float:
    return (angle + math.pi) % (2.0 * math.pi) - math.pi


class _Sector:
    """An annular sector around the circle centre: ``inner`` to ``outer`` radius, ``middle`` +/- ``half`` radians."""

    def __init__(self, inner: float, outer: float, low: float, high: float) -> None:
        self.inner, self.outer = inner, outer
        self.middle = math.atan2(math.sin(low) + math.sin(high), math.cos(low) + math.cos(high))
        self.half = 0.5 * abs(_wrapped(high - low))

    def holds(self, point: tuple[float, float], pad: float = 0.0) -> bool:
        radius = math.hypot(*point)
        if not self.inner - pad <= radius <= self.outer + pad:
            return False
        return abs(_wrapped(math.atan2(point[1], point[0]) - self.middle)) * radius <= self.half * radius + pad

    def covers(self, other: _Sector) -> bool:
        return (
            self.inner <= other.inner + 1e-6
            and self.outer >= other.outer - 1e-6
            and abs(_wrapped(other.middle - self.middle)) + other.half <= self.half + 1e-6
        )


def _numbers(ticks_body: str) -> list[tuple[str, _Sector]]:
    """Each scale number's letters: its path's radius and ends, the text centred on it, the ink measured."""

    numbers = []
    for match in re.finditer(
        r'<path d="M ([-\d.]+),([-\d.]+) A ([\d.]+),[\d.]+ 0 0 \d ([-\d.]+),([-\d.]+)"[^>]*'
        r'id="circular_tick_label_path_[^"]+"[^>]*/><text[^>]*><textPath dominant-baseline="([^"]+)" '
        r'font-family="([^"]+)" font-size="([\d.]+)"[^>]*>([^<]+)<',
        ticks_body,
    ):
        x1, y1, radius, x2, y2 = map(float, match.group(1, 2, 3, 4, 5))
        baseline, family, size, text = match.group(6), match.group(7).replace("&apos;", "'"), float(match.group(8)), match.group(9)
        ink = text_ink(text, family)
        offsets = text_ink_offsets(text, family, size, dominant_baseline=baseline, text_anchor="middle")
        assert ink is not None and offsets is not None
        _left, _right, top, bottom = offsets
        # The letters stand outward of the path on both halves: above an upper path, below a reversed lower one.
        inner, outer = (radius - bottom, radius - top) if baseline == "text-after-edge" else (radius + top, radius + bottom)
        middle = math.atan2(math.sin(math.atan2(y1, x1)) + math.sin(math.atan2(y2, x2)), math.cos(math.atan2(y1, x1)) + math.cos(math.atan2(y2, x2)))
        half = 0.5 * (ink.right - ink.left) * size / radius
        centre = middle + (0.5 * (ink.left + ink.right) - 0.5 * ink.advance) * size / radius * (1 if baseline == "text-after-edge" else -1)
        numbers.append((text, _Sector(inner, outer, centre - half, centre + half)))
    return numbers


def _backings(ticks_body: str) -> list[_Sector]:
    sectors = []
    for match in re.finditer(
        r'<path d="M ([-\d.]+),([-\d.]+) A ([\d.]+),[\d.]+ 0 \d 1 ([-\d.]+),([-\d.]+) L [-\d.]+,[-\d.]+ '
        r'A ([\d.]+),[\d.]+ 0 \d 0 [-\d.]+,[-\d.]+ Z" fill="#ffffff" fill-opacity="[\d.]+"',
        ticks_body,
    ):
        x1, y1, outer, x2, y2, inner = map(float, match.groups())
        sectors.append(_Sector(inner, outer, math.atan2(y1, x1), math.atan2(y2, x2)))
    return sectors


def _leaders(svg: str) -> list[tuple[tuple[float, float], tuple[float, float]]]:
    _tag, body = _group(svg, 'id="label_leaders"')
    lines = []
    for match in re.finditer(r"<line ([^>]*)/>", body):
        attrs = dict(re.findall(r'([\w-]+)="([^"]*)"', match.group(1)))
        lines.append(((float(attrs["x1"]), float(attrs["y1"])), (float(attrs["x2"]), float(attrs["y2"]))))
    return lines


def _label_boxes(svg: str) -> list[tuple[str, tuple[float, float, float, float]]]:
    _tag, body = _group(svg, 'id="label_text"')
    boxes = []
    for match in re.finditer(r"<text ([^>]*)>([^<]*)</text>", body):
        attrs = dict(re.findall(r'([\w-]+)="([^"]*)"', match.group(1)))
        offsets = text_ink_offsets(
            match.group(2), attrs["font-family"].replace("&apos;", "'"), float(attrs["font-size"]),
            dominant_baseline=attrs.get("dominant-baseline", "auto"), text_anchor=attrs.get("text-anchor", "start"),
        )
        assert offsets is not None
        x, y = float(attrs["x"]), float(attrs["y"])
        boxes.append((match.group(2), (x + offsets[0], y + offsets[2], x + offsets[1], y + offsets[3])))
    return boxes


def _meets(sector: _Sector, start: tuple[float, float], end: tuple[float, float], pad: float) -> bool:
    steps = max(2, int(math.hypot(end[0] - start[0], end[1] - start[1]) * 4))
    return any(
        sector.holds((start[0] + (end[0] - start[0]) * i / steps, start[1] + (end[1] - start[1]) * i / steps), pad)
        for i in range(steps + 1)
    )


def _scale_and_labels(svg: str) -> dict[str, object]:
    """What the leaders and labels do to the numbers: the numbers a leader crosses or touches without a backing, the labels
    whose letters meet a number, the leader elbows in the numbers' band, and the clearances kept."""

    ticks_tag, ticks_body = _group(svg, 'data-gbdraw-slot-renderer="ticks"')
    leaders_tag, _ = _group(svg, 'id="label_leaders"')
    assert re.findall(r"translate\([^)]*\)", ticks_tag) == re.findall(r"translate\([^)]*\)", leaders_tag)
    numbers = _numbers(ticks_body)
    assert numbers
    backings = _backings(ticks_body)
    leaders = _leaders(svg)
    # A leader (1 px wide) whose stroke reaches the letters or comes within a backing's padding (0.18 em) of them.
    pad = 0.5 + 0.18 * float(re.findall(r'font-size="([\d.]+)"', ticks_body)[0])
    crossed = {text for text, sector in numbers for start, end in leaders if _meets(sector, start, end, pad)}
    unbacked = sorted(
        text for text, sector in numbers if text in crossed and not any(backing.covers(sector) for backing in backings)
    )
    on_numbers = sorted(
        {
            (label, text)
            for label, (x0, y0, x1, y1) in _label_boxes(svg)
            for text, sector in numbers
            if any(sector.holds((x0 + (x1 - x0) * i / 12, y0 + (y1 - y0) * j / 4)) for i in range(13) for j in range(5))
        }
    )
    band = (min(sector.inner for _t, sector in numbers), max(sector.outer for _t, sector in numbers))
    elbows = [start for start, _end in leaders[::2]]
    return {
        "unbacked": unbacked,
        "crossed": sorted(crossed),
        "on_numbers": on_numbers,
        "elbows_in_band": sum(band[0] <= math.hypot(*point) <= band[1] for point in elbows),
        "band": band,
    }


@pytest.mark.circular
@pytest.mark.parametrize(
    ("gbk", "args"),
    [
        (ZEBRAFISH, [*SCALE_FIRST, "--labels", "out", "--label_font_size", "10"]),
        (HUMAN, [*SCALE_FIRST, "--labels", "out"]),
        (ZEBRAFISH, [*EXPLICIT_OUT, "--labels", "out", "--scale_interval", "2000"]),
        (HUMAN, [*EXPLICIT_OUT, "--labels", "out", "--label_font_size", "10", "--scale_interval", "500"]),
    ],
    ids=["zebrafish-scale-first", "human-scale-first", "zebrafish-explicit-out-2kbp", "human-explicit-out-500bp"],
)
def test_outer_labels_and_their_leaders_keep_clear_of_a_scale_outside_the_features(tmp_path, gbk, args) -> None:
    """OV-3301: outer labels and their leader elbows stand past the numbers of a scale outside the features, and a
    number a leader runs through is drawn in front of it on a backing, as a region label is (CIR-RGN-FRONT)."""

    measured = _scale_and_labels(_draw(tmp_path, gbk, *args))

    assert measured["on_numbers"] == []
    assert measured["elbows_in_band"] == 0
    assert measured["unbacked"] == []


@pytest.mark.circular
def test_inner_leaders_through_the_default_scale_pass_behind_backed_numbers(tmp_path) -> None:
    """The same rule inside the features: with ``--labels both`` the inner labels' leaders cross the default scale
    ("5 kbp" and "8 kbp" of NC_002333.2), and the numbers they cross are backed."""

    measured = _scale_and_labels(_draw(tmp_path, ZEBRAFISH, "--labels", "both"))

    assert measured["crossed"]
    assert measured["unbacked"] == []
    assert measured["on_numbers"] == []


def _tick_group_renders(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """The tick group of NC_002333.2 (``--labels both``) as the Circular assembler asked for it, its leaders, and a
    render of it with other leaders in one prepared-input cache. Each render returns its stage metrics, its children
    and how many leader-to-number tests it ran (``stroke_meets_ink`` in the tick module)."""

    from gbdraw.api.prepared import PreparedBiologicalInputCache, register_prepared_value_identity
    from gbdraw.diagrams.circular import builders
    from gbdraw.render.drawers.circular.annotations import LeaderSegment
    from gbdraw.render.groups.circular import ticks

    calls: list[tuple[tuple, dict]] = []
    drawn = builders.tick_group_content

    def recording(*args, **kwargs):
        calls.append((args, kwargs))
        return drawn(*args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(builders, "tick_group_content", recording)
        _draw(tmp_path, ZEBRAFISH, "--labels", "both")
    [(args, kwargs)] = calls
    leaders: tuple[LeaderSegment, ...] = kwargs.pop("feature_leaders")
    assert leaders
    tests = [0]
    meets = ticks.stroke_meets_ink

    def counted(*meet_args, **meet_kwargs):
        tests[0] += 1
        return meets(*meet_args, **meet_kwargs)

    monkeypatch.setattr(ticks, "stroke_meets_ink", counted)
    cache = PreparedBiologicalInputCache()

    def render(feature_leaders: tuple[LeaderSegment, ...]) -> tuple[dict[str, int], str, int]:
        diagnostics: dict[str, object] = {}
        tests[0] = 0
        with cache.transaction(resource_paths={}, diagnostics=diagnostics):
            register_prepared_value_identity(args[0], ("test-record", "NC_002333.2"))
            content = builders.tick_group_content(*args, **kwargs, feature_leaders=feature_leaders)
        metrics = diagnostics["metrics"]
        assert isinstance(metrics, dict)
        return metrics, "".join(child.tostring() for child in content.children), tests[0]

    return leaders, render


@pytest.mark.circular
def test_the_tick_group_is_built_again_only_when_its_backed_numbers_change(tmp_path, monkeypatch) -> None:
    """The ticks read the leaders only for the numbers they back: a leader that meets no number (one that moves
    with the arrow shape of another record on the circle, case C2 of the render-stage universe) reuses the tick
    group of an earlier render, and a change of the backed numbers builds it again."""

    from gbdraw.render.drawers.circular.annotations import LeaderSegment

    leaders, render = _tick_group_renders(tmp_path, monkeypatch)
    # A leader inside the numbers' circle, across from nothing they print.
    clear = (*leaders, LeaderSegment((0.0, 0.0), (1.0, 0.0), 0.5))
    _cold, backed, _tests = render(leaders)
    warm, same, _tests = render(clear)
    assert warm.get("renderStageBuild:ticks_content", 0) == 0
    assert warm.get("renderStageHit:ticks_content", 0) >= 1
    assert same == backed
    changed, unbacked, _tests = render(())
    assert changed.get("renderStageBuild:ticks_content", 0) >= 1
    assert "fill-opacity" in backed and "fill-opacity" not in unbacked


@pytest.mark.circular
def test_a_render_with_the_same_leaders_tests_no_leader_against_the_numbers_again(tmp_path, monkeypatch) -> None:
    """OV-3628: which numbers the leaders back is a cached step keyed by the leaders. A later render whose leaders
    are the same (a Show Depth toggle on the Web that moves no label) reuses it; before, every render tested each
    leader against each number again (1044 tests here, about 2 s of a live redraw in CPython)."""

    leaders, render = _tick_group_renders(tmp_path, monkeypatch)
    _cold, backed, cold_tests = render(leaders)
    assert cold_tests > 0
    warm, same, warm_tests = render(leaders)
    assert warm_tests == 0
    assert warm.get("renderStageBuild:ticks_content", 0) == 0
    assert same == backed


@pytest.mark.circular
@pytest.mark.parametrize("gbk", [ZEBRAFISH, HUMAN], ids=["NC_002333.2", "HmmtDNA"])
def test_a_leader_is_tested_against_a_number_only_when_its_radii_reach_the_numbers_band(
    tmp_path, monkeypatch, gbk
) -> None:
    """OV-3736: the exact leader-to-number test runs only for a pair whose leader's radii (``stroke_radial_reach``)
    reach the number's band, and the backed numbers are those the exact test of every pair gives."""

    from gbdraw.diagrams.circular import builders
    from gbdraw.layout.circular_ink import stroke_meets_ink, stroke_radial_reach
    from gbdraw.render.groups.circular import ticks

    calls = []
    real = builders.backed_tick_numbers

    def recording(layout, feature_leaders):
        calls.append((layout, tuple(feature_leaders)))
        return real(layout, feature_leaders)

    with monkeypatch.context() as patch:
        patch.setattr(builders, "backed_tick_numbers", recording)
        _draw(tmp_path, gbk, "--labels", "both")
    assert calls
    tests = [0]

    def counted(*args, **kwargs):
        tests[0] += 1
        return stroke_meets_ink(*args, **kwargs)

    monkeypatch.setattr(ticks, "stroke_meets_ink", counted)
    pairs = reaching = 0
    for layout, leaders in calls:
        every_pair = tuple(
            index
            for index, number in enumerate(layout.numbers)
            if any(
                stroke_meets_ink(leader.start, leader.end, leader.half_width + layout.pad_px, number.letters)
                for leader in leaders
            )
        )
        assert real(layout, leaders) == every_pair
        reach = [stroke_radial_reach(leader.start, leader.end, leader.half_width + layout.pad_px) for leader in leaders]
        pairs += len(layout.numbers) * len(leaders)
        reaching += sum(
            1
            for number in layout.numbers
            for nearest, farthest in reach
            if nearest - ticks._REACH_SLACK_PX <= number.letters.band.outer_px
            and farthest + ticks._REACH_SLACK_PX >= number.letters.band.inner_px
        )
    # Each number stops at the first leader that backs it, so a pair after it is not tested.
    # Here 113 and 125 of 768 pairs; without the radii check, 671 and 740.
    assert 0 < tests[0] <= reaching < pairs


def _painted_outer_radius(svg: str, slot_id: str) -> float:
    """The farthest point from the centre that the paths of track slot ``slot_id`` draw (their M and L points)."""

    _tag, body = _group(svg, f'data-gbdraw-slot-id="{slot_id}"')
    radii = [
        math.hypot(float(x), float(y))
        for d in re.findall(r' d="([^"]+)"', body)
        for x, y in re.findall(r"[ML]\s*([-\d.]+)[ ,]([-\d.]+)", d)
    ]
    assert radii
    return max(radii)


def _nearest_radius(start: tuple[float, float], end: tuple[float, float]) -> float:
    steps = max(2, int(math.hypot(end[0] - start[0], end[1] - start[1]) * 4))
    return min(
        math.hypot(start[0] + (end[0] - start[0]) * i / steps, start[1] + (end[1] - start[1]) * i / steps)
        for i in range(steps + 1)
    )


@pytest.mark.circular
@pytest.mark.parametrize(
    ("gbk", "order"),
    [
        (ZEBRAFISH, "gc_content,features,ticks,gc_skew"),
        (HUMAN, "gc_content,features,ticks,gc_skew"),
        (ZEBRAFISH, "gc_skew,gc_content,features,ticks"),
    ],
    ids=["zebrafish-gc-content-outside", "human-gc-content-outside", "zebrafish-two-rings-outside"],
)
def test_outer_labels_and_their_elbows_keep_clear_of_a_ring_outside_the_features(tmp_path, gbk, order) -> None:
    """OV-3320: a plot ring standing outside the features holds the outer labels off as a scale there does
    (OV-3301): every label's letters and every leader's run from its elbow to its label stay past what the ring
    paints. The leader's radial part from the feature to the elbow crosses the ring, as it crosses a scale."""

    svg = _draw(
        tmp_path, gbk, "--circular_track_order", order, "--circular_track_axis_index", "1",
        "--labels", "out", "--label_font_size", "10",
    )
    rings = [slot for slot in order.split(",")[: order.split(",").index("features")]]
    ring_outer = max(_painted_outer_radius(svg, slot) for slot in rings)
    on_ring = sorted(
        label
        for label, (x0, y0, x1, y1) in _label_boxes(svg)
        if min(math.hypot(x0 + (x1 - x0) * i / 12, y0 + (y1 - y0) * j / 4) for i in range(13) for j in range(5))
        <= ring_outer
    )
    runs_on_ring = sum(_nearest_radius(start, end) <= ring_outer for start, end in _leaders(svg)[::2])

    assert on_ring == []
    assert runs_on_ring == 0


@pytest.mark.circular
@pytest.mark.parametrize(
    ("slots", "floor_slot"),
    [
        (("regions", "features", "ticks", "gc_content"), None),
        (("regions", "gc_content", "features", "ticks"), "gc_content"),
        (("space", "features", "ticks", "gc_content"), None),
        (("space", "gc_content", "features", "ticks"), "gc_content"),
        (("gc_content", "features", "ticks", "regions_on_ring"), "gc_content"),
    ],
    ids=[
        "band-alone-outside",
        "band-and-ring-outside",
        "spacer-alone-outside",
        "spacer-and-ring-outside",
        "band-on-ring-outside",
    ],
)
def test_a_region_band_or_spacer_outside_the_features_does_not_hold_the_outer_labels_off(
    tmp_path, monkeypatch, slots, floor_slot
) -> None:
    """A region annotation slot outside the features is not a track the outer labels keep past: its labels share
    the outer label space with the feature labels, which make way for them (CIR-RGN-YIELD). Counting its band
    (with its labels' room) pushed every outer label past the region labels and refused figures that fit. A
    spacer draws nothing, so no label lands on ink there; counting it moved the labels of figures that had no
    defect. The floor still keeps past a plot ring outside the features (OV-3320), at the ring's own edge: a region
    band drawn over that ring reserves its labels' room past the ring's band, and that room is not the ring's ink."""

    import gbdraw.diagrams.circular.assemble as assemble_module

    seen = []
    radii_of = assemble_module.circular_label_radii

    def recording(radial_layout):
        seen.append((radial_layout, radii_of(radial_layout)))
        return seen[-1][1]

    monkeypatch.setattr(assemble_module, "circular_label_radii", recording)
    band = tmp_path / "band.tsv"
    band.write_text("set_id\tid\tmark\tstart\tend\tlabel\ns\ta\tband\t2000\t4000\tcontrol region\n", encoding="utf-8")
    specs = {
        "regions": "regions:annotations@set_id=s,side=outside",
        "regions_on_ring": "regions:annotations@side=overlay,set_id=s,anchor_slot=gc_content,cover_anchor=true,z=5",
        "features": "features:features",
        "ticks": "ticks:ticks",
        "gc_content": "gc_content:dinucleotide_content",
        "space": "space:spacer@w=20px",
    }
    _draw(
        tmp_path, HUMAN, *(arg for slot in slots for arg in ("--circular_track_slot", specs[slot])),
        "--circular_track_axis_index", str(slots.index("features")),
        *(("--annotation_table", str(band)) if {"regions", "regions_on_ring"} & set(slots) else ()),
        "--labels", "out", "--label_font_size", "10",
    )

    radial_layout, radii = seen[-1]
    features = radial_layout.label_lanes.outer
    assert features is not None
    left_out = [slot for slot in radial_layout.slots if slot.id in {"regions", "space"} and slot.side != "overlay"]
    assert all(
        slot.renderer in {"annotations", "spacer"}
        and slot.reserved_band_px is not None
        and float(slot.reserved_band_px.inner_px) >= float(features.all_band_px.outer_px) - 1e-6
        for slot in left_out
    )
    expected = 0.0
    if floor_slot is not None:
        ring = next(slot for slot in radial_layout.slots if slot.id == floor_slot)
        own_band = ring.own_reserved_band_px
        assert own_band is not None
        expected = float(own_band.outer_px)
        # The band drawn over the ring reserves its labels' room past the ring's own band.
        assert ("regions_on_ring" in slots) == (ring.span_label_room_px > 0.0)
    assert radii.outer_floor_px == pytest.approx(expected)


def test_a_ring_across_the_top_paints_on_its_arc_of_rays() -> None:
    """OV-4581: a ring of paint across the top (a tick number centred on 0, ``start_turn`` 0.99 and ``end_turn`` 0.01)
    paints on the rays from 0.99 past the top to 0.01. Its arc was read as starting at 0.99 with a negative length, so
    a window of rays just past the top found no paint there."""

    from gbdraw.layout.circular import RadialBand
    from gbdraw.layout.circular_ink import CircularInkRing, InkArcs

    ring = CircularInkRing(RadialBand(100.0, 110.0), 0.99, 0.01)

    assert InkArcs([ring]).near(0.004, 0.006) == [0]
    assert InkArcs([ring]).near(0.02, 0.98) == []


def test_a_leader_skips_the_ray_test_only_against_paint_its_rays_cannot_meet(monkeypatch) -> None:
    """OV-4188: ``stroke_meets_ink`` answers False before sampling rays when the paint's arc of rays (``_turn_arc``)
    shares no ray with the stroke's, and gives every stroke the answer of the full ray test, rings across the top
    included."""

    import random

    from gbdraw.layout import circular_ink
    from gbdraw.layout.circular import RadialBand
    from gbdraw.layout.circular_ink import CircularInkPolygon, CircularInkRing, stroke_meets_ink

    rng = random.Random(4188)
    across_top = CircularInkRing(RadialBand(95.0, 105.0), 0.99, 0.01)
    inks = [
        CircularInkRing(RadialBand(95.0, 105.0), start % 1.0, (start + length) % 1.0)
        for start, length in [(rng.uniform(0.0, 1.0), rng.uniform(0.001, 0.2)) for _ in range(40)]
    ] + [across_top, CircularInkPolygon.segment((-3.0, -100.0), (3.0, -100.0), 2.0)]
    # A stroke just past the top (display turn 0.005), through the ring across the top.
    top = 2.0 * math.pi * 0.005
    strokes = [((90.0 * math.sin(top), -90.0 * math.cos(top)), (110.0 * math.sin(top), -110.0 * math.cos(top)))]
    assert stroke_meets_ink(*strokes[0], 0.5, across_top)
    for _ in range(200):
        angle, turn, radius = rng.uniform(0.0, 2.0 * math.pi), rng.uniform(-0.05, 0.05), rng.uniform(80.0, 120.0)
        strokes.append(
            ((radius * math.cos(angle), radius * math.sin(angle)),
             ((radius + 15.0) * math.cos(angle + turn), (radius + 15.0) * math.sin(angle + turn)))
        )
    fast = [stroke_meets_ink(start, end, 0.5, ink) for start, end in strokes for ink in inks]
    monkeypatch.setattr(circular_ink, "_turn_arc", lambda ink: None)
    full = [stroke_meets_ink(start, end, 0.5, ink) for start, end in strokes for ink in inks]

    assert fast == full
    assert 0 < sum(full) < len(full)
