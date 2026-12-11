"""Issue 464 Session 4: typed plans through the final consumer SVG."""
from __future__ import annotations

import copy
import math
import re
from dataclasses import replace
from xml.etree import ElementTree as ET

import pytest
import pandas as pd
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.api.config import apply_config_overrides
from gbdraw.api.options import CircularDiagramOptions, LinearDiagramOptions
from gbdraw.api.request_render import plan_request
from tests.utils.svg_compare import PATH_ROUNDING
from gbdraw.api.requests import (
    CircularDiagramRequest, InMemoryRecordSource, LinearDiagramRequest,
    RecordDisplayOptions, RecordInput, RecordPresentation,
)


def _record(length=10000):
    record = SeqRecord(Seq("AAAACCGTGG" * (length // 10)), id="duplicate",
                       annotations={"topology": "circular", "molecule_type": "DNA"})
    record.features = [SeqFeature(SimpleLocation(2000, 3000, strand=1), type="CDS",
                                  qualifiers={"product": ["anchor enzyme"], "locus_tag": ["anchor"]})]
    return record


def _request(mode, record, start, reverse=False, overrides=None):
    config = apply_config_overrides(None, {
        "labels.circular.scope": "outer", "labels.linear.scope": "all",
        "canvas.show_gc": False, "canvas.show_skew": False,
        **(overrides or {}),
    })
    request_type, options_type = ((CircularDiagramRequest, CircularDiagramOptions)
                                 if mode == "circular" else
                                 (LinearDiagramRequest, LinearDiagramOptions))
    return request_type(records=(RecordInput(
        InMemoryRecordSource(record), display=RecordDisplayOptions(start_coordinate=start),
        presentation=RecordPresentation(reverse_complement=reverse),
    ),), options=options_type(config=config))


def _svg(request):
    plan = plan_request(request)
    result = plan.build()
    drawing = result.drawing if hasattr(result, "drawing") else result
    return plan, ET.fromstring(drawing.tostring())


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_plan_rotation_moves_final_label_without_changing_source(mode):
    record = _record()
    before = copy.deepcopy(record)
    roots = [_svg(_request(mode, record, start))[1] for start in (None, 4001, None)]
    def label(root):
        return [ET.tostring(n) for n in root.iter()
                if n.tag.endswith("}text") and "anchor enzyme" in "".join(n.itertext())]
    assert len(label(roots[0])) == len(label(roots[1])) == 1
    assert label(roots[0]) != label(roots[1])
    assert label(roots[0]) == label(roots[2])
    assert record.seq == before.seq
    assert record.features == before.features
    assert record.annotations == before.annotations


def _xy(path):
    return [(float(x), float(y)) for x, y in re.findall(
        r"[ML]\s*([-+\d.eE]+)[ ,]+([-+\d.eE]+)", path)]


def _group(root, name):
    """A slot group by its slot id (OV-3012, OV-3084), or another group by its id."""

    return next(node for node in root.iter() if name in (node.get("id"), node.get("data-gbdraw-slot-id")))


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("start", [None, 1, 10000, 4001])
def test_source_tick_text_position_and_record_length_definition(mode, reverse, start):
    plan, root = _svg(_request(mode, _record(), start, reverse, {
        "canvas.linear.ruler_on_axis": True, "objects.scale.interval": 1000,
        "objects.scale.style": "ruler",
        "canvas.linear.track_layout": "above",
    }))
    definition = next(n for n in root.iter() if n.get("data-gbdraw-role") == "record-definition")
    text = " ".join(definition.itertext())
    # The length line is the record length whatever the display start or
    # direction (OV-1694); only rulers and ticks carry source coordinates.
    assert "10,000 bp" in text and "[" not in text
    if mode == "linear":
        record_group = next(n for n in root.iter() if n.get("data-gbdraw-record-id") == "duplicate"
                            and n.get("data-gbdraw-role") is None)
        axis = next(n for n in record_group if n.tag.endswith("}line") and n.get("y1") == n.get("y2"))
        width = float(axis.get("x2"))
        tick = next(n for n in record_group if n.tag.endswith("}text") and "".join(n.itertext()) == "2 kbp")
        if start is not None:
            index = ((start - 2000) if reverse else (2000 - start)) % 10000
            assert float(tick.get("x")) == pytest.approx(width * index / 10000)
    else:
        ticks = _group(root, "ticks")
        labels = [n for n in ticks.iter() if n.tag.endswith("}textPath")]
        assert any("".join(n.itertext()) == "2 kbp" for n in labels)
        if start is not None:
            points = _xy([n for n in ticks if n.tag.endswith("}path")][2].get("d"))
            angle = math.radians(360 * (((start - 2000) if reverse else (2000 - start)) % 10000) / 10000 - 90)
            radius = math.hypot(*points[0])
            assert points[0] == pytest.approx((radius * math.cos(angle), radius * math.sin(angle)), abs=PATH_ROUNDING)
    assert plan.transforms[0].start_coordinate == start


@pytest.mark.parametrize("start", [None, 4001])
def test_circular_and_linear_definitions_read_the_same_length(start):
    """Both modes take the length line from one owner (OV-1694)."""
    def length(mode):
        _, root = _svg(_request(mode, _record(), start))
        definition = next(n for n in root.iter() if n.get("data-gbdraw-role") == "record-definition")
        return [t for t in definition.itertext() if t.strip().endswith(" bp")]
    assert length("circular") == length("linear") == ["10,000 bp"]


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("reverse", [False, True])
def test_rotated_record_definition_matches_unrotated(mode, reverse):
    """A display start changes no definition line, size, or place (OV-1694)."""
    def definition(start):
        _, root = _svg(_request(mode, _record(), start, reverse))
        return ET.tostring(next(n for n in root.iter() if n.get("data-gbdraw-role") == "record-definition"))
    assert definition(4001) == definition(None)


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("start", [1, 4001, 5001, 10000])
def test_plan_series_preserve_samples_and_open_svg_seam(mode, reverse, start, monkeypatch):
    import gbdraw.api.diagram as api_owner
    import gbdraw.diagrams.linear.assemble as linear_owner
    import gbdraw.layout.scalar_axis as scalar_axis
    frame = pd.DataFrame({"GC content": [.1, .3, .8, .6], "GC skew": [.4, -.6, .2, -.2]},
                         index=[0, 2500, 5000, 7500])
    before = frame.copy(deep=True)
    monkeypatch.setattr(api_owner, "skew_df", lambda *a, **k: frame)
    monkeypatch.setattr(api_owner, "_build_circular_dinucleotide_dataframes", lambda *a, **k: {"GC": frame})
    monkeypatch.setattr(linear_owner, "skew_df", lambda *a, **k: frame)
    project = scalar_axis.project_scalar_samples
    observed = []
    def capture(positions, values, transform):
        values = list(values)
        result = project(positions, values, transform)
        observed.append((list(positions), values, result))
        return result
    monkeypatch.setattr(scalar_axis, "project_scalar_samples", capture)
    depth = pd.DataFrame({"reference_name": ["duplicate"] * 10000,
                          "position": range(1, 10001),
                          "depth": [10.] * 2500 + [30.] * 2500 + [80.] * 2500 + [60.] * 2500})
    depth_before = depth.copy(deep=True)
    # A 12 pt definition stays clear of the tracks, so no fit row draws the figure again with other radii.
    request = _request(mode, _record(), start, reverse, {"canvas.show_gc": True, "canvas.show_skew": True,
                                                         "objects.definition.circular.font_size": 12})
    request = replace(request, options=replace(request.options, depth_table=depth, depth_window=2500, depth_step=2500))
    _, root = _svg(request)
    # Three series (GC content, GC skew, depth); the Circular definition check reads the GC content and skew
    # lines again through the same owner (D-18).
    assert len({(tuple(positions), tuple(values)) for positions, values, _ in observed}) == 3
    for positions, values, segments in observed:
        segment, = segments
        assert positions == [0, 2500, 5000, 7500]
        assert segment.points[0].position == 0
        assert segment.points[-1].position == 10000
        assert segment.points[0].value == segment.points[-1].value
        assert all(a.position < b.position for a, b in zip(segment.points, segment.points[1:]))
        seen = set()
        for sample, index in zip(segment.points, segment.source_indices, strict=True):
            if index is not None:
                assert sample.value == values[index]
                seen.add(index)
        assert seen == {0, 1, 2, 3}
        # Independent boundary oracle: GC and Depth are record-local after RC;
        # depth_df maps the 1-based source positions through the coordinate map.
        cut = (10000 - start) if reverse else start - 1
        sampled = cut % 2500 == 0
        assert segment.seam_sampled == sampled
        left = (cut // 2500) % 4
        fraction = (cut % 2500) / 2500
        assert segment.points[0].value == pytest.approx(values[left] * (1-fraction) + values[(left+1) % 4] * fraction)
        assert (segment.source_indices[0] is None) == (not sampled)
    for name in ("gc_content", "gc_skew", "depth"):
        paths = [n for n in _group(root, name) if n.tag.endswith("}path")]
        assert paths
        for path in paths:
            points = _xy(path.get("d"))
            assert len(points) >= 5
            cut = (10000 - start) if reverse else start - 1
            offsets = sorted({0, 10000, *[(p - cut) % 10000 for p in (0, 2500, 5000, 7500)]})
            if mode == "linear":
                # Only baseline closure returns from the right edge to the left.
                assert all(b[0] >= a[0] or a[1] == pytest.approx(b[1])
                           for a, b in zip(points, points[1:]))
                width = max(x for x, _ in points)
                # The path keeps both ends of the drawn segment and the corners at the samples and depth steps
                # (2500, 5000, 7500 moved by the seam). A sample within 1 px of an end may go: dropping it moves the
                # outline by less than the 0.02 px track paths allow.
                kept = [offset for offset in offsets if min(offset, 10000 - offset) * width / 10000 >= 1 or
                        offset in (0, 10000)]
                assert len(kept) >= 5
                for offset in kept:
                    assert any(x == pytest.approx(offset * width / 10000, abs=PATH_ROUNDING) for x, _ in points)
            elif name != "depth":
                # The outer ring meets itself at the duplicated seam value.
                outer = _xy(path.get("d").split("z")[0])
                assert outer[0] == pytest.approx(outer[-1], abs=1e-7)
                for offset in offsets:
                    angle = math.radians(360 * offset / 10000 - 90)
                    assert any((x / math.hypot(x, y), y / math.hypot(x, y)) == pytest.approx(
                        (math.cos(angle), math.sin(angle)), abs=PATH_ROUNDING) for x, y in outer)
    pd.testing.assert_frame_equal(frame, before)
    pd.testing.assert_frame_equal(depth, depth_before)


@pytest.mark.parametrize("mode,placement", [("circular", "horizontal"), ("circular", "radial"),
                                          ("linear", "auto"), ("linear", "above_feature")])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("shape", ["ordinary", "cut", "multipart", "origin", "tie", "empty"])
def test_plan_labels_select_projected_coverage_and_connect_leaders(mode, placement, reverse, shape, monkeypatch):
    from Bio.SeqFeature import CompoundLocation
    import gbdraw.diagrams.circular.assemble as circular
    import gbdraw.diagrams.linear.precalc as linear
    owner = circular if mode == "circular" else linear
    symbol = "prepare_label_list" if mode == "circular" else "linear_record_labels"
    prepare = getattr(owner, symbol)
    captured = []
    def capture(*args, **kwargs):
        result = prepare(*args, **kwargs)
        # A Linear record's labels are placed in their row in place, after this returns.
        captured.append((args[0], result if mode == "circular" else result.labels))
        return result
    monkeypatch.setattr(owner, symbol, capture)
    intervals = {"ordinary": [(2000, 3000)], "cut": [(2000, 7000)],
                 "multipart": [(2000, 3000), (6000, 8000)], "origin": [(9000, 10000), (0, 1000)],
                 "tie": [(2000, 6000)], "empty": [(4000, 4000)]}[shape]
    record = _record()
    parts = [SimpleLocation(a, b, strand=1) for a, b in intervals]
    record.features[0].location = parts[0] if len(parts) == 1 else CompoundLocation(parts)
    before = copy.deepcopy(record)
    overrides = {f"labels.{mode}.placement": placement}
    if mode == "linear" and placement == "above_feature":
        overrides["labels.linear.rotation"] = 45
    elif shape == "ordinary":
        overrides["labels.rendering"] = "external_only"
    plan, root = _svg(_request(mode, record, 4001, reverse, overrides))
    features, labels = captured[-1]
    feature = next(iter(features.values()))
    blocks = [p.fragment for p in feature.display_parts if p.kind == "block"]
    # "empty" is a between position (4000^4001) at the display axis: one 0 bp point with its label, as in the whole view.
    assert len(labels) == 1
    label, = labels
    if mode == "linear":
        expected = {
            (False, "ordinary"): 8500, (True, "ordinary"): 1501,
            (False, "cut"): 1500, (True, "cut"): 8500.5,
            (False, "multipart"): 3000, (True, "multipart"): 7001,
            # "origin" touches over the record's origin: one block 5000..7000 with its label in the middle (D-232).
            (False, "origin"): 6000, (True, "origin"): 4001,
            (False, "tie"): 1000, (True, "tie"): 1000.5,
            (False, "empty"): 0, (True, "empty"): 1,
        }[reverse, shape]
        record_group = next(n for n in root.iter() if n.get("data-gbdraw-record-id") == "duplicate"
                            and n.get("data-gbdraw-role") is None)
        axis = next(n for n in record_group if n.tag.endswith("}line") and n.get("y1") == n.get("y2"))
        scale = float(axis.get("x2")) / 10000
        assert label["feature_anchor_x"] == pytest.approx(expected * scale)
        assert any(f.display_start <= expected <= f.display_end for f in blocks)
        from gbdraw.labels.linear import calculate_label_bounds
        left, right, top, bottom = calculate_label_bounds(label)
        assert left < right and top < bottom
    else:
        expected = {"ordinary": 8500, "cut": 500, "multipart": 3000, "origin": 6000, "tie": 0, "empty": 0}[shape]
        if reverse:
            expected = (1 - expected) % 10000
        assert label["middle"] == pytest.approx(expected)
        assert any(f.display_start <= expected <= f.display_end for f in blocks)
        if not label["is_embedded"]:
            assert any(n.tag.endswith("}line") or (n.tag.endswith("}path") and "L" in n.get("d", ""))
                       for n in root.iter())
    assert sum("anchor enzyme" in "".join(n.itertext()) for n in root.iter() if n.tag.endswith("}text")) == 1
    assert record.seq == before.seq and record.features == before.features and record.annotations == before.annotations
    assert plan.records[0].id == record.id


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_consumer_cache_a_b_a_preserves_parse_identity_and_entire_svg(mode, monkeypatch, tmp_path):
    from Bio import SeqIO
    from gbdraw.api.prepared import PreparedBiologicalInputCache, PreparedResourceIdentity
    from gbdraw.api.requests import GenBankInputSource
    import gbdraw.api.request_render as owner
    path = tmp_path / "source.gb"
    SeqIO.write(_record(), path, "genbank")
    cache = PreparedBiologicalInputCache()
    identity = PreparedResourceIdentity("source", "source-resource", path.stat().st_size)
    load = owner.load_gbks
    calls = []
    def capture(*args, **kwargs):
        calls.append(1)
        return load(*args, **kwargs)
    monkeypatch.setattr(owner, "load_gbks", capture)
    snapshots, plans = [], []
    for start in (2001, 4001, 2001):
        request = _request(mode, _record(), start, overrides={"canvas.show_gc": True, "canvas.show_skew": True,
            "canvas.linear.ruler_on_axis": True, "canvas.linear.track_layout": "above", "objects.scale.style": "ruler"})
        request = replace(request, records=(replace(request.records[0], source=GenBankInputSource(path)),))
        with cache.transaction(resource_paths={path: identity}, diagnostics=None):
            plan, root = _svg(request)
            plans.append(plan)
            snapshots.append(ET.tostring(root))
    assert calls == [1]
    assert plans[0].records[0] is plans[1].records[0] is plans[2].records[0]
    assert snapshots[0] != snapshots[1]
    assert snapshots[0] == snapshots[2]


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("percent", [False, True])
def test_rotation_preserves_physical_and_value_axes_and_definition_visibility(mode, percent):
    overrides = {"canvas.show_gc": True, "canvas.show_skew": True,
                 "objects.gc_content.mode": "percent" if percent else "deviation"}
    roots = [_svg(_request(mode, _record(), start, overrides=overrides))[1] for start in (1, 4001)]
    def axes(root):
        return [[ET.tostring(child) for child in n] for n in root.iter()
                if n.get("id", "").endswith("_axis") or n.get("id") == "length_bar"]

    assert axes(roots[0]) == axes(roots[1])
    if mode == "linear":
        _, root = _svg(_request(mode, _record(), 4001, overrides={"objects.definition.linear.show_length": False}))
        assert not any(n.get("data-definition-line-kind") == "length" for n in root.iter())


@pytest.mark.parametrize("mode,layout_kind", [("circular", "grid"), ("circular", "batch"),
                                            ("linear", "rows"), ("linear", "multi")])
def test_multi_record_consumers_keep_instance_order_and_sparse_depth(mode, layout_kind, monkeypatch, tmp_path):
    from gbdraw.api.options import CircularMultiRecordOptions, LinearMultiRecordOptions
    import gbdraw.render.drawers.circular.numeric_series as circular_series
    import gbdraw.render.drawers.linear.numeric_series as linear_series
    import gbdraw.layout.scalar_axis as scalar_axis
    project = scalar_axis.project_scalar_samples
    depth_owner, depth_name = ((circular_series, "circular_series_path_desc") if mode == "circular"
                               else (linear_series, "linear_series_path_desc"))
    draw_depth = getattr(depth_owner, depth_name)
    drawing_depth = []
    observed = []
    def capture_depth(*args, **kwargs):
        # The figure's GC tracks draw deviations; its depth tracks are the band series.
        drawing_depth.append(args[0].deviation is None)
        try:
            return draw_depth(*args, **kwargs)
        finally:
            drawing_depth.pop()
    def capture(positions, values, transform):
        observed.append((transform.length, transform.start_coordinate, transform.source_step, any(drawing_depth)))
        return project(positions, values, transform)
    monkeypatch.setattr(depth_owner, depth_name, capture_depth)
    monkeypatch.setattr(scalar_axis, "project_scalar_samples", capture)
    first = _request(mode, _record(), 4001, overrides={"canvas.show_gc": True, "canvas.show_skew": True})
    second = replace(first.records[0], source=InMemoryRecordSource(_record(12000)), record_key="second",
                     display=RecordDisplayOptions(start_coordinate=12000), presentation=RecordPresentation(reverse_complement=True))
    tables = [pd.DataFrame({"reference_name": ["duplicate"], "position": [1], "depth": [value]}) for value in (20., 80.)]
    options = replace(first.options, depth_track_tables=((tables[0], None), (None, tables[1])),
                      depth_track_colors=("#123456", "#654321"), depth_track_labels=("first depth", "second depth"),
                      depth_window=1000, depth_step=1000)
    layout = (CircularMultiRecordOptions() if mode == "circular" else
              (LinearMultiRecordOptions(multi_record_positions=("#1@1", "#2@1")) if layout_kind == "multi" else None))
    kwargs = {"grouping": layout_kind} if mode == "circular" else {}
    if layout_kind == "batch":
        from gbdraw.api.requests import CircularBatchRequest, CircularBatchOutputPolicy
        request = CircularBatchRequest(records=(first.records[0], second), options=options,
                                       output_policy=CircularBatchOutputPolicy(output_prefix=tmp_path / "batch"))
    else:
        request = replace(first, records=(first.records[0], second), options=options, layout=layout, **kwargs)
    plan = plan_request(request)
    built = ([p.build() for p in plan.item_plans()] if layout_kind == "batch" else [plan.build()])
    roots = [ET.fromstring((item.drawing if hasattr(item, "drawing") else item).tostring()) for item in built]
    assert {(length, start, step) for length, start, step, _ in observed} == {(10000, 4001, 1), (12000, 12000, -1)}
    depth = [row for row in observed if row[3]]
    assert depth == [(10000, 4001, 1, True), (12000, 12000, -1, True)]
    defs = [n for root in roots for n in root.iter() if n.get("data-gbdraw-role") == "record-definition"]
    assert any("10,000 bp" in " ".join(n.itertext()) for n in defs)
    assert any("12,000 bp" in " ".join(n.itertext()) for n in defs)
    assert not any("[" in " ".join(n.itertext()) for n in defs)
    paths = [n for root in roots for n in root.iter() if n.tag.endswith("}path")]
    assert any(n.get("fill") == "#123456" for n in paths)
    assert any(n.get("fill") == "#654321" for n in paths)
    assert len(plan.records) == len(plan.transforms) == 2


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_empty_gc_series_pass_through_real_plan_without_phantom_data(mode, monkeypatch):
    import gbdraw.api.diagram as api_owner
    import gbdraw.diagrams.linear.assemble as linear_owner
    empty = pd.DataFrame({"GC content": [], "GC skew": []})
    monkeypatch.setattr(api_owner, "_build_circular_dinucleotide_dataframes", lambda *a, **k: {"GC": empty})
    monkeypatch.setattr(linear_owner, "skew_df", lambda *a, **k: empty)
    _, root = _svg(_request(mode, _record(), 4001, overrides={"canvas.show_gc": True, "canvas.show_skew": True}))
    assert all("nan" not in n.get("d", "").lower() for n in root.iter())
    gc_groups = [n for n in root.iter() if n.get("data-gbdraw-slot-renderer") in {"dinucleotide_content", "dinucleotide_skew"}]
    assert gc_groups and all(not list(n) for n in gc_groups)


@pytest.mark.parametrize("mode,placement", [("circular", "horizontal"), ("circular", "radial"), ("linear", "auto")])
def test_dense_rotated_labels_keep_collision_bounds_and_actual_leader_endpoints(mode, placement, monkeypatch):
    import gbdraw.diagrams.circular.assemble as circular
    import gbdraw.diagrams.linear.precalc as linear
    from gbdraw.labels.circular import _count_label_overlaps
    from gbdraw.labels.linear import calculate_label_bounds
    owner = circular if mode == "circular" else linear
    symbol = "prepare_label_list" if mode == "circular" else "linear_record_labels"
    real = getattr(owner, symbol)
    captured = []
    def capture(*args, **kwargs):
        result = real(*args, **kwargs)
        captured.append(result if mode == "circular" else result.labels)
        return result
    monkeypatch.setattr(owner, symbol, capture)
    record = _record()
    record.features = [SeqFeature(SimpleLocation(300 + 500*i, 510 + 500*i, strand=1), type="CDS",
                                  qualifiers={"product": [f"enzyme {i:02d}"], "locus_tag": [f"cds{i}"]})
                       for i in range(18)]
    _, root = _svg(_request(mode, record, 4001, overrides={
        f"labels.{mode}.placement": placement, "labels.rendering": "external_only",
        "canvas.show_gc": True, "canvas.show_skew": True,
    }))
    labels = captured[-1]
    assert len(labels) == 18
    lines = [((float(n.get("x1")), float(n.get("y1"))), (float(n.get("x2")), float(n.get("y2"))))
             for n in root.iter() if n.tag.endswith("}line")]
    if mode == "circular":
        assert _count_label_overlaps(labels, 10000, use_min_gap=False) == 0
        # Leader groups stay in record-local coordinates before canvas translation.
        endpoints = [p for n in _group(root, "label_leaders").iter() if n.tag.endswith("}path")
                     for p in _xy(n.get("d", ""))] + [p for pair in lines for p in pair]
        for label in labels:
            expected = (label["feature_anchor_x"], label["feature_anchor_y"])
            assert any(point == pytest.approx(expected) for point in endpoints)
    else:
        boxes = [calculate_label_bounds(label) for label in labels]
        for i, (left, right, top, bottom) in enumerate(boxes):
            assert all(right <= a or left >= b or bottom <= c or top >= d
                       for a, b, c, d in boxes[i+1:])
        for label in labels:
            expected = (label["feature_anchor_x"], label["feature_middle_y"])
            assert any(point == pytest.approx(expected) for pair in lines for point in pair)


def test_circular_tick_radial_reservation_is_rotation_invariant():
    from gbdraw.svg.circular_ticks import resolve_circular_tick_label_geometry
    # The baseline/path direction change cancels radially. Existing radial
    # reservations therefore remain valid for every mapped source tick angle.
    bounds = []
    for tick in (0, 1, 2499, 2500, 5000, 7499, 7500, 9999):
        geometry = resolve_circular_tick_label_geometry(center_radius_px=300, total_len=10000,
            size="large", tick=tick, label_text="2 kbp", font_size=14, font_family="Arial",
            track_type="tuckin", strandedness=False,
            length_threshold=int(apply_config_overrides(None, None).labels.length_threshold.circular))
        bounds.append((geometry.radial_inner_px, geometry.radial_outer_px))
    assert all(bound == pytest.approx(bounds[0]) for bound in bounds)
