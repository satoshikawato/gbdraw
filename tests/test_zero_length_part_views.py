"""A zero-length feature part (a between position, 500^501) looks the same from a display start as in the whole view.

OV-4058: the whole view draws a 0 bp part as a radial stroke (Circular) or a 0 px block (Linear); from a display start
the shared display projection dropped it. Each reader of the projection gets from a display start what it gets in the
whole view: a 0 bp point where the whole view has one, no empty span where the whole view has none.
"""
from __future__ import annotations

import math
import re
from collections import Counter
from types import SimpleNamespace
from xml.etree import ElementTree as ET

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.feature_density import feature_density_display_cells
from gbdraw.annotations.feature_underlays import _feature_segments
from gbdraw.annotations.models import RegionDisplayParts
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.options import CircularDiagramOptions, LinearDiagramOptions
from gbdraw.api.request_render import plan_request
from gbdraw.api.requests import (
    CircularDiagramRequest, InMemoryRecordSource, LinearDiagramRequest, RecordDisplayOptions, RecordInput,
)
from gbdraw.features.coordinates import get_exon_and_intron_coordinates, project_feature_parts
from gbdraw.features.factory import FeatureLayerMode, create_feature_layers
from gbdraw.layout.record_coordinates import RecordDisplayTransform, SourceInterval
from gbdraw.linear_comparison import project_match_endpoints
from gbdraw.render.drawers.circular.conservation import _hit_parts

_LENGTH = 2000
# The display starts of the brief: away from the point, and with the point at the axis end and at its start.
_STARTS = (1001, 500, 501)


def _record() -> SeqRecord:
    """2,000 bp circular: CDS 101..400, misc_feature 500^501, join(1001..1003,1005^1006,1008..1010),
    join(1201..1300,1350^1351) (an empty last part) and CDS complement(901..1500)."""
    record = SeqRecord(Seq(("ACGTTGCA" * 250)[:_LENGTH]), id="zl", name="zl", annotations={
        "topology": "circular", "molecule_type": "DNA",
    })

    def feature(location, kind: str, name: str) -> SeqFeature:
        return SeqFeature(location, type=kind, qualifiers={"locus_tag": [name], "product": [name]})

    record.features = [
        feature(SimpleLocation(100, 400, strand=1), "CDS", "first"),
        feature(SimpleLocation(500, 500, strand=1), "misc_feature", "between"),
        feature(CompoundLocation([SimpleLocation(1000, 1003, 1), SimpleLocation(1005, 1005, 1),
                                  SimpleLocation(1007, 1010, 1)]), "misc_feature", "joined"),
        feature(CompoundLocation([SimpleLocation(1200, 1300, 1), SimpleLocation(1350, 1350, 1)]),
                "misc_feature", "lastempty"),
        feature(SimpleLocation(900, 1500, strand=-1), "CDS", "second"),
    ]
    return record


def _transform(start: int | None, wrap: int | None = None) -> RecordDisplayTransform:
    transform = RecordDisplayTransform(_LENGTH, 1, 1, start, True)
    return transform if wrap is None else transform.with_wrap(wrap, _LENGTH)


def _svg(mode: str, start: int | None, wrap: int | None = None) -> ET.Element:
    overrides: dict[str, object] = {
        "labels.circular.scope": "both", "labels.linear.scope": "all",
        "canvas.show_gc": False, "canvas.show_skew": False,
    }
    if wrap is not None:
        overrides.update({
            "canvas.linear.wrap_length": wrap, "canvas.linear.track_layout": "above", "objects.scale.style": "ruler",
        })
    cfg = apply_config_overrides(None, overrides)
    request_type, options_type = (
        (CircularDiagramRequest, CircularDiagramOptions) if mode == "circular"
        else (LinearDiagramRequest, LinearDiagramOptions)
    )
    result = plan_request(request_type(
        records=(RecordInput(InMemoryRecordSource(_record()), display=RecordDisplayOptions(start_coordinate=start)),),
        options=options_type(config=cfg, selected_features_set=("CDS", "misc_feature")),
    )).build()
    svg = result.drawing if hasattr(result, "drawing") else result
    return ET.fromstring(svg.tostring())


def _parts(root: ET.Element) -> dict[str, list[tuple[str, str]]]:
    """The feature parts the drawing draws, by feature id: each part's kind and path."""
    parts: dict[str, list[tuple[str, str]]] = {}
    for node in root.iter():
        if node.get("data-gbdraw-feature-part") and not node.get("id", "").endswith("__outline"):
            parts.setdefault(node.get("data-gbdraw-feature-id", ""), []).append(
                (node.get("data-gbdraw-feature-part", ""), node.get("d", ""))
            )
    return parts


def _labels(root: ET.Element) -> set[str]:
    texts = {"first", "between", "joined", "lastempty", "second"}
    return {node.text.strip() for node in root.iter() if node.tag.endswith("text") and (node.text or "").strip() in texts}


def _points(d: str) -> list[tuple[float, float]]:
    return [(float(x), float(y)) for x, y in re.findall(r"([-+\d.eE]+),([-+\d.eE]+)", d)]


# --- The shared projection ------------------------------------------------------------------------------------


@pytest.mark.parametrize("start", _STARTS)
def test_a_zero_length_interval_is_one_point_where_the_whole_view_has_it(start):
    transform = _transform(start)
    (fragment,) = transform.project_interval(SourceInterval(500, 500))
    offset = transform.source_boundary_to_display_offset(500)
    assert (fragment.display_start, fragment.display_end) == (offset, offset)
    assert (fragment.source_start, fragment.source_end) == (500, 500)
    assert fragment.biological_start and fragment.biological_end


@pytest.mark.parametrize(("start", "boundary", "row", "at"), [
    (None, 500, 0, 500),   # on a row boundary: at the end of the row before it
    (None, 250, 0, 250),
    (None, 0, 0, 0),       # at the start of the first row
    (None, 2000, 3, 500),  # at the end of the last row
    (501, 500, 0, 0),      # the display start puts the point at the axis start
    (1001, 500, 2, 500),
])
def test_linear_row_splitting_keeps_a_zero_length_fragment_as_one_point(start, boundary, row, at):
    fragments = _transform(start, wrap=500).project_interval(SourceInterval(boundary, boundary))
    assert [(f.row, f.display_start, f.display_end) for f in fragments] == [(row, at, at)]


@pytest.mark.parametrize("start", _STARTS)
def test_feature_parts_from_a_display_start_are_the_whole_view_parts(start):
    # join(1201..1300,1350^1351): the whole view marks its empty last part last (the arrowhead part).
    for location in (SimpleLocation(500, 500, 1), _record().features[2].location, _record().features[3].location):
        exons = list(location.parts)
        whole = get_exon_and_intron_coordinates(exons, origin_length=_LENGTH)
        projected = project_feature_parts(exons, _transform(start), origin_length=_LENGTH)
        whole_blocks = [(part.end - part.start, part.is_last) for part in whole if part.kind == "block"]
        projected_blocks = [
            (part.fragment.display_end - part.fragment.display_start, part.location.is_last)
            for part in projected if part.kind == "block"
        ]
        assert projected_blocks == whole_blocks
        assert sum(p.fragment.display_end - p.fragment.display_start for p in projected if p.kind == "line") == sum(
            part.end - part.start for part in whole if part.kind == "line"
        )


def test_project_parts_marks_the_first_and_last_parts_terminal_even_when_empty():
    parts = (SourceInterval(1200, 1300), SourceInterval(1350, 1350))
    fragments = _transform(1001).project_parts(parts)
    assert [(f.part_index, f.biological_start, f.biological_end) for f in fragments] == [(0, True, False), (1, False, True)]


# --- The Circular and Linear drawers and labels ---------------------------------------------------------------


@pytest.mark.parametrize("start", _STARTS)
def test_the_circular_drawer_draws_the_whole_views_radial_stroke_from_a_display_start(start):
    whole, rotated = _svg("circular", None), _svg("circular", start)
    whole_parts, rotated_parts = _parts(whole), _parts(rotated)
    assert {key: Counter(kind for kind, _ in parts) for key, parts in rotated_parts.items()} == {
        key: Counter(kind for kind, _ in parts) for key, parts in whole_parts.items()
    }
    # "M inner A r,r ... inner_end L outer A R,R ... outer_end z": the arc endpoints are points 0, 2, 3 and 5.
    def stroke(d: str) -> list[tuple[float, float]]:
        points = _points(d)
        return [points[0], points[2], points[3], points[5]]

    between = next(
        key for key, parts in whole_parts.items()
        if len(parts) == 1 and stroke(parts[0][1])[0] == stroke(parts[0][1])[1]
    )
    for root, view in ((whole, None), (rotated, start)):
        ((kind, d),) = _parts(root)[between]
        inner, inner_end, outer, outer_end = stroke(d)
        assert kind == "block"
        assert inner == inner_end and outer == outer_end  # a 0 bp block: a radial stroke
        offset = _transform(view).source_boundary_to_display_offset(500)
        angle = math.radians(360 * offset / _LENGTH - 90)
        for x, y in (inner, outer):
            assert math.atan2(y, x) == pytest.approx(math.atan2(math.sin(angle), math.cos(angle)), abs=1e-3)


@pytest.mark.parametrize(("start", "wrap"), [(1001, None), (500, None), (501, None), (None, 500), (501, 500)])
def test_the_linear_drawer_draws_the_whole_views_zero_width_blocks_from_a_display_start(start, wrap):
    whole, view = _parts(_svg("linear", None)), _parts(_svg("linear", start, wrap))

    def zero_width_blocks(parts: dict[str, list[tuple[str, str]]]) -> Counter[str]:
        return Counter({
            key: sum(kind == "block" and len({x for x, _y in _points(d)}) == 1 for kind, d in items)
            for key, items in parts.items()
        })

    assert zero_width_blocks(view) == zero_width_blocks(whole)
    assert sum(zero_width_blocks(whole).values()) == 3


@pytest.mark.parametrize(("mode", "start"), [(mode, start) for mode in ("circular", "linear") for start in _STARTS])
def test_labels_from_a_display_start_are_the_whole_views(mode, start):
    whole = _labels(_svg(mode, None))
    assert "between" in whole
    assert _labels(_svg(mode, start)) == whole


# --- Readers that cover bases: no empty span where the whole view has none -------------------------------------


def _features(start: int | None):
    cfg = apply_config_overrides(None, {"labels.circular.scope": "none", "canvas.show_gc": False, "canvas.show_skew": False})
    plan = plan_request(CircularDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(_record()), display=RecordDisplayOptions(start_coordinate=start)),),
        options=CircularDiagramOptions(config=cfg),
    ))
    result = create_feature_layers(
        plan.records[0], {}, ["CDS", "misc_feature"], {"CDS": "gray", "misc_feature": "gray"}, False, True, {},
        layer_mode=FeatureLayerMode(joins_over_origin=True), record_transform=plan.transforms[0],
    )
    return {feature.qualifiers["locus_tag"][0]: feature for feature in result.foreground_features.values()}, plan.transforms[0]


@pytest.mark.parametrize("start", _STARTS)
def test_feature_underlays_from_a_display_start_cover_the_whole_views_segments(start):
    features, transform = _features(start)
    whole, _ = _features(None)
    for name in ("joined", "lastempty"):
        # An underlay is the region its feature covers, projected as every region is (merge_feature_underlays).
        parts = RegionDisplayParts.of_segments(_feature_segments(features[name]), transform)
        assert parts is not None
        spans = [fragment.display_end - fragment.display_start for fragment in parts.fragments]
        assert all(span > 0 for span in spans)
        assert sorted(spans) == sorted(
            part.end - part.start for part in whole[name].location if part.kind == "block" and part.end > part.start
        )


@pytest.mark.parametrize("start", _STARTS)
def test_annotation_regions_keep_no_empty_span(start):
    transform = _transform(start)
    # annotations/planning.py projects an annotation's segments; a region is never empty, and the region
    # boundary drops a 0 bp fragment that a feature's between position adds.
    fragments = transform.project_local_parts((SourceInterval(480, 520), SourceInterval(500, 500)))
    region = RegionDisplayParts.projected(fragments, transform)  # type: ignore[arg-type]
    assert all(f.display_end > f.display_start for f in region.fragments)
    assert sum(f.display_end - f.display_start for f in region.fragments) == 40


@pytest.mark.parametrize("start", _STARTS)
def test_feature_density_cells_keep_no_empty_span(start):
    layer = SimpleNamespace(runs=lambda: ((0, 500, 1), (500, 1000, 2), (1000, 2000, 1)))
    cells = feature_density_display_cells(layer, _transform(start))  # type: ignore[arg-type]
    assert all(cell.end > cell.start for cell in cells)
    assert sum(cell.end - cell.start for cell in cells) == _LENGTH


@pytest.mark.parametrize("start", _STARTS)
def test_linear_comparison_endpoints_keep_no_empty_span(start):
    transforms = (_transform(start), _transform(start))
    for endpoints in ((499, 501, 499, 501), (500, 500, 500, 500), (1, 500, 501, 2000)):
        for t0, t1, _x0, _x1 in project_match_endpoints(endpoints, transforms):
            assert t1 > t0


@pytest.mark.parametrize("start", _STARTS)
def test_conservation_hits_keep_no_empty_span(start):
    for draw_start, draw_end in ((0, 500), (499, 501), (500, 501)):
        row = SimpleNamespace(draw_start=float(draw_start), draw_end=float(draw_end))
        spans = _hit_parts(row, _LENGTH, _transform(start))
        assert all(end > begin for begin, end, _whole in spans)
        assert sum(end - begin for begin, end, _whole in spans) == draw_end - draw_start
