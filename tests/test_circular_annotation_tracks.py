import math
import random
import re
import sys
import warnings
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import NamedTuple

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import pytest
from tests.utils.session_drawing_view import drawing_view
from tests.utils.session_files import read_session_payload
from xml.etree import ElementTree

from gbdraw.api import (
    AnnotationOptions,
    AnnotationSet,
    CircularBatchOutputPolicy,
    CircularBatchRequest,
    CircularDiagramOptions,
    CircularRequestTrackOptions,
    CoordinateSpan,
    GenBankInputSource,
    RecordCardinality,
    RecordInput,
    RegionAnnotation,
    RegionAnnotationStyle,
    parse_record_selector,
    render_request,
)
from gbdraw.api.options import DepthTrackInput
import gbdraw.api.render as api_render
from gbdraw.exceptions import LabelLeadersCrossWarning, ValidationError
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from tests.utils.svg_compare import assert_nested_approx
from tests.utils.count_boundaries import record as count_boundary_record, write_genbank
from gbdraw.api.diagram import build_circular_diagram, build_circular_multi_diagram
from gbdraw.core.text import dominant_baseline_shift_em, get_font_vertical_metrics, text_ink, text_runs_glyph_outlines
from gbdraw.tracks import (
    CircularTrackSlot,
    normalize_circular_track_slots,
    parse_circular_track_slot,
)
from gbdraw.web_support.request_render import render_embedded_canonical_web_request


def _half_stroke_reach(_annotation, style, _lane_width: float) -> float:
    # The packer tests' own mark paint (``LabelSizing.reach``): half the stroke past the lane's edge.
    return 0.5 * float(style.stroke_width)



def test_circular_annotation_renderer_parses_width() -> None:
    slot = parse_circular_track_slot("regions:annotations@set_id=s,w=28px")
    assert slot.renderer == "annotations"
    assert slot.width is not None and slot.width.value == 28


def test_circular_annotation_overlay_rejects_unknown_anchor_in_complete_list() -> None:
    annotation = CircularTrackSlot(
        "a",
        "annotations",
        side="overlay",
        z=1,
        params={"set_id": "s", "anchor_slot": "missing", "layer": "foreground"},
    )

    with pytest.raises(ValueError, match="unknown anchor_slot='missing'"):
        normalize_circular_track_slots([annotation])


def test_circular_annotation_overlay_rejects_annotation_anchor() -> None:
    anchor = CircularTrackSlot(
        "base_notes",
        "annotations",
        side="outside",
        z=0,
        params={"set_id": "base"},
    )
    annotation = CircularTrackSlot(
        "overlay_notes",
        "annotations",
        side="overlay",
        z=1,
        params={
            "set_id": "overlay",
            "anchor_slot": "base_notes",
            "layer": "foreground",
        },
    )

    with pytest.raises(ValueError, match="cannot use annotation slot 'base_notes' as anchor"):
        normalize_circular_track_slots([anchor, annotation])


def test_circular_annotation_overlay_rejects_spacer_anchor() -> None:
    spacer = CircularTrackSlot(
        "space",
        "spacer",
        side="inside",
    )
    annotation = CircularTrackSlot(
        "overlay_notes",
        "annotations",
        side="overlay",
        z=1,
        params={
            "set_id": "overlay",
            "anchor_slot": "space",
            "layer": "foreground",
        },
    )

    with pytest.raises(ValueError, match="anchor 'space' has no drawable band"):
        normalize_circular_track_slots([spacer, annotation])


def test_circular_annotation_overlay_allows_split_feature_anchor() -> None:
    feature = CircularTrackSlot("features", "features", side="overlay", z=0)
    annotation = CircularTrackSlot(
        "overlay_notes",
        "annotations",
        side="overlay",
        z=1,
        params={
            "set_id": "overlay",
            "anchor_slot": "features",
            "layer": "foreground",
        },
    )

    normalized = normalize_circular_track_slots([feature, annotation])

    assert normalized[0].side == "overlay"
    assert normalized[0].reserve is True
    assert normalized[1].annotation is not None


def test_circular_annotation_cover_anchor_uses_feature_band_width() -> None:
    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    annotation_options = AnnotationOptions(
        sets=(
            AnnotationSet(
                "regions",
                (
                    RegionAnnotation(
                        "band",
                        CoordinateSpan(None, 100, 300),
                        mark="band",
                    ),
                ),
            ),
        )
    )

    def resolved_widths(cover_anchor: bool) -> tuple[float, float]:
        drawing = build_circular_diagram(
            record,
            options=CircularDiagramOptions(
                annotations=annotation_options,
                tracks=CircularRequestTrackOptions(
                    circular_track_slots=(
                        "features:features@side=inside,lane_direction=inside,r=0.75",
                        (
                            "regions:annotations@side=overlay,w=14px,set_id=regions,"
                            "anchor_slot=features,layer=foreground,padding_px=0,z=1,"
                            f"cover_anchor={'true' if cover_anchor else 'false'}"
                        ),
                    ),
                ),
            ),
        )
        slots = {
            slot["slotId"]: slot
            for slot in drawing._gbdraw_track_slot_geometry["records"][0]["slots"]
        }
        return float(slots["features"]["widthPx"]), float(slots["regions"]["widthPx"])

    feature_width, uncovered_width = resolved_widths(False)
    covered_feature_width, covered_width = resolved_widths(True)
    assert uncovered_width == pytest.approx(14.0)
    assert covered_feature_width == pytest.approx(feature_width)
    assert covered_width == pytest.approx(feature_width)


def test_circular_overlay_annotation_can_share_an_on_axis_feature_anchor() -> None:
    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    annotation_options = AnnotationOptions(
        sets=(
            AnnotationSet(
                "regions",
                (
                    RegionAnnotation(
                        "band",
                        CoordinateSpan(None, 100, 300),
                        mark="band",
                    ),
                ),
            ),
        )
    )
    drawing = build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=annotation_options,
            tracks=CircularRequestTrackOptions(
                circular_track_slots=(
                    "features:features@side=overlay,lane_direction=split",
                    (
                        "regions:annotations@side=overlay,w=14px,set_id=regions,"
                        "anchor_slot=features,layer=foreground,padding_px=0,"
                        "cover_anchor=true,z=1"
                    ),
                ),
            ),
        ),
    )
    slots = {
        slot["slotId"]: slot
        for slot in drawing._gbdraw_track_slot_geometry["records"][0]["slots"]
    }
    assert slots["regions"]["radiusFactor"] == pytest.approx(
        slots["features"]["radiusFactor"]
    )
    assert slots["regions"]["widthPx"] == pytest.approx(
        slots["features"]["widthPx"]
    )


def _span_annotations(record_count: int = 1) -> AnnotationOptions:
    return AnnotationOptions(
        sets=(
            AnnotationSet(
                "regions",
                tuple(
                    RegionAnnotation(
                        f"span{index}",
                        CoordinateSpan(parse_record_selector(f"#{index}"), 100, 300),
                        mark="highlight",
                    )
                    for index in range(1, record_count + 1)
                ),
            ),
        )
    )


def _span_slot(spec: str = "anchor_slot=features,to_slot=gc,layer=underlay,z=-1") -> str:
    return f"regions:annotations@side=overlay,set_id=regions,padding_px=0,{spec}"


def _circular_bands(drawing, record_index: int = 0, span_id: str | None = None) -> dict[str, tuple[float, float]]:
    """Each slot's resolved band, and the radii of the drawn ``span`` sector (``span_id``, by default the span of
    record ``record_index``)."""

    record = drawing._gbdraw_track_slot_geometry["records"][record_index]
    bands = {
        slot["slotId"]: (
            float(slot["radiusFactor"]) * float(record["axisRadiusPx"]) - 0.5 * float(slot["widthPx"]),
            float(slot["radiusFactor"]) * float(record["axisRadiusPx"]) + 0.5 * float(slot["widthPx"]),
        )
        for slot in record["slots"]
    }
    root = ElementTree.fromstring(drawing.tostring())
    sector = next(
        path
        for element in root.iter()
        if element.attrib.get("data-gbdraw-annotation-id") == (span_id or f"span{record_index + 1}")
        for path in element
    )
    radii = sorted(float(value) for value in re.findall(r"A ([0-9.]+),", sector.attrib["d"]))
    bands["drawn"] = (radii[0], radii[-1])
    return bands


def _build_circular_span(
    *slots: str | CircularTrackSlot,
    features: tuple[tuple[int, int], ...] = (),
    strands: tuple[int, ...] = (1,),
    **overrides: bool,
):
    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    record.features = [
        SeqFeature(FeatureLocation(start, end, strand=strand), type="CDS")
        for strand in strands
        for start, end in features
    ]
    return build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=_span_annotations(),
            config_overrides=overrides,
            tracks=CircularRequestTrackOptions(circular_track_slots=slots),
        ),
    )


_SPAN_STACK = ("features:features", "gc:dinucleotide_content", "skew:dinucleotide_skew")


def test_circular_annotation_to_slot_spans_the_hull_of_both_slots() -> None:
    bands = _circular_bands(_build_circular_span(*_SPAN_STACK, _span_slot()))

    hull = (bands["gc"][0], bands["features"][1])
    assert bands["gc"][1] < bands["features"][0]
    assert bands["regions"] == pytest.approx(hull)
    assert bands["drawn"] == pytest.approx(hull, abs=1e-3)

    across = _circular_bands(
        _build_circular_span(
            *_SPAN_STACK, _span_slot("anchor_slot=features,to_slot=skew,layer=underlay,z=-1")
        )
    )
    assert across["drawn"] == pytest.approx((across["skew"][0], across["features"][1]), abs=1e-3)


@pytest.mark.parametrize(
    "spec",
    [
        "anchor_slot=gc,to_slot=features,layer=underlay,z=-1",
        "anchor_slot=features,to_slot=gc,layer=underlay,z=-1,cover_anchor=true",
        "anchor_slot=features,to_slot=gc,layer=underlay,z=-1,w=3px",
        "anchor_slot=features,to_slot=gc,layer=underlay,z=-1,w=200px,r=0.3",
        "anchor_slot=features,to_slot=gc,layer=foreground,z=1",
    ],
)
def test_circular_annotation_to_slot_ignores_order_cover_anchor_and_own_width(spec: str) -> None:
    reference = _circular_bands(_build_circular_span(*_SPAN_STACK, _span_slot()))
    bands = _circular_bands(_build_circular_span(*_SPAN_STACK, _span_slot(spec)))

    assert bands["drawn"] == reference["drawn"]
    assert bands["regions"] == reference["regions"]


def _painted_slot_ids(drawing) -> list[str]:
    """The slot ids in the order their groups paint (SVG document order)."""

    painted: list[str] = []
    for element in ElementTree.fromstring(drawing.tostring()).iter():
        slot_id = element.attrib.get("data-gbdraw-slot-id")
        if slot_id is not None and slot_id not in painted:
            painted.append(slot_id)
    return painted


@pytest.mark.parametrize(
    ("slots", "painted"),
    [
        # A foreground overlay written before a row of its z that it covers paints over it (OV-3184).
        (
            ("features:features", _span_slot("anchor_slot=features,to_slot=skew,layer=foreground,z=1"),
             "gc:dinucleotide_content@z=1", "skew:dinucleotide_skew"),
            ["features", "skew", "gc", "regions"],
        ),
        # An underlay written after a row of its z that it covers paints under it.
        (
            ("features:features@z=1", "gc:dinucleotide_content",
             _span_slot("anchor_slot=features,to_slot=skew,layer=underlay,z=0"), "skew:dinucleotide_skew@z=1"),
            ["regions", "gc", "features", "skew"],
        ),
    ],
)
def test_circular_overlay_paints_on_its_layer_side_of_every_row_of_its_z(slots, painted) -> None:
    assert _painted_slot_ids(_build_circular_span(*slots)) == painted


def test_circular_annotation_to_slot_padding_shrinks_both_edges() -> None:
    bands = _circular_bands(
        _build_circular_span(
            *_SPAN_STACK,
            "regions:annotations@side=overlay,set_id=regions,padding_px=4,"
            "anchor_slot=features,to_slot=gc,layer=underlay,z=-1",
        )
    )

    assert bands["drawn"] == pytest.approx(
        (bands["gc"][0] + 4.0, bands["features"][1] - 4.0), abs=1e-3
    )


@pytest.mark.parametrize(
    ("spec", "message"),
    [
        ("anchor_slot=features,to_slot=missing,layer=underlay,z=-1", "references unknown to_slot='missing'"),
        ("anchor_slot=features,to_slot=off,layer=underlay,z=-1", "references unknown to_slot='off'"),
        ("anchor_slot=features,to_slot=space,layer=underlay,z=-1", "to_slot 'space' has no drawable band"),
        ("anchor_slot=features,to_slot=ticks,layer=underlay,z=-1", "to_slot 'ticks' has no drawable band"),
        ("anchor_slot=features,to_slot=notes,layer=underlay,z=-1", "cannot use annotation slot 'notes' as to_slot"),
        ("anchor_slot=features,to_slot=gc,layer=underlay,z=0", "must have z less than anchor 'features'"),
        ("anchor_slot=features,to_slot=low,layer=underlay,z=-1", "must have z less than to_slot 'low'"),
        ("anchor_slot=low,to_slot=features,layer=underlay,z=-1", "must have z less than anchor 'low'"),
        ("anchor_slot=features,to_slot=high,layer=foreground,z=1", "must have z greater than to_slot 'high'"),
        ("anchor_slot=features,to_slot=,layer=underlay,z=-1", "to_slot cannot be empty"),
        ("anchor_slot=features,to_slot=features,layer=underlay,z=-1", "to_slot must name a slot other than its anchor_slot 'features'"),
    ],
)
def test_circular_annotation_to_slot_reference_errors(spec: str, message: str) -> None:
    slots = [
        parse_circular_track_slot(text)
        for text in (
            "features:features",
            "gc:dinucleotide_content",
            "off:dinucleotide_skew@enabled=false",
            "space:spacer@w=8px",
            "ticks:ticks",
            "notes:annotations@set_id=regions",
            "low:depth@z=-2",
            "high:dinucleotide_skew@nt=AT,z=2",
        )
    ]

    with pytest.raises(ValueError, match=f"annotation .*slot 'regions'.*{message}|^{message}"):
        normalize_circular_track_slots([*slots, parse_circular_track_slot(_span_slot(spec))])


def _ring_frames(count: int) -> list[pd.DataFrame]:
    row = ("query1", "r1", 95.0, 20, 0, 0, 1, 20, 5, 24, 1e-20, 100.0)
    return [pd.DataFrame([row], columns=COMPARISON_COLUMNS) for _ in range(count)]


def _build_circular_span_with_rings(*slots: str, ring_count: int = 3):
    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    return build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=_span_annotations(),
            conservation_dataframes=_ring_frames(ring_count),
            conservation_reference="subject",
            tracks=CircularRequestTrackOptions(circular_track_slots=slots),
        ),
    )


def test_circular_annotation_reaches_a_comparison_ring_the_drawing_adds() -> None:
    """OV-2810: a ring the drawing adds to a slot list without ring slots is a slot an overlay may name."""

    bands = _circular_bands(
        _build_circular_span_with_rings(
            "features:features",
            _span_slot("anchor_slot=features,to_slot=conservation_3,layer=foreground,z=5"),
        )
    )

    assert bands["conservation_3"][1] < bands["features"][0]
    assert bands["drawn"] == pytest.approx((bands["conservation_3"][0], bands["features"][1]), abs=1e-3)


def test_circular_annotation_reference_to_a_ring_the_drawing_lacks_is_refused() -> None:
    with pytest.raises(ValidationError, match="references unknown to_slot='conservation_4'"):
        _build_circular_span_with_rings(
            "features:features",
            _span_slot("anchor_slot=features,to_slot=conservation_4,layer=foreground,z=5"),
        )


def test_cli_annotation_reaches_a_comparison_ring_the_drawing_adds(tmp_path, monkeypatch) -> None:
    import sys

    from Bio import SeqIO

    from gbdraw import cli

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1", annotations={"molecule_type": "DNA"})
    gbk = tmp_path / "r1.gb"
    SeqIO.write([record], str(gbk), "genbank")
    blasts = []
    for index, frame in enumerate(_ring_frames(3), start=1):
        path = tmp_path / f"ring{index}.tsv"
        frame.to_csv(path, sep="\t", header=False, index=False)
        blasts.append(str(path))
    table = tmp_path / "regions.tsv"
    table.write_text("set_id\tid\tmark\trecord\tstart\tend\nregions\tspan1\thighlight\tr1\t100\t300\n")
    output = tmp_path / "out"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "gbdraw", "circular", "--gbk", str(gbk), "--conservation_blast", *blasts,
            "--conservation_reference", "subject", "--annotation_table", str(table),
            "--circular_track_slot", "features:features",
            "--circular_track_slot",
            _span_slot("anchor_slot=features,to_slot=conservation_3,layer=foreground,z=5"),
            "-o", str(output), "-f", "svg",
        ],
    )

    cli.main()

    root = ElementTree.fromstring(output.with_suffix(".svg").read_text())
    assert any(element.attrib.get("data-gbdraw-annotation-id") == "span1" for element in root.iter())


def test_circular_annotation_to_slot_requires_overlay_side() -> None:
    slot = CircularTrackSlot(
        "regions", "annotations", side="outside", params={"set_id": "regions", "to_slot": "gc"}
    )

    with pytest.raises(ValueError, match="annotation slot 'regions' uses to_slot without side=overlay"):
        normalize_circular_track_slots([parse_circular_track_slot("gc:dinucleotide_content"), slot])


@pytest.mark.parametrize("spanning", [False, True])
def test_circular_overlay_annotation_reads_slot_references_in_any_key_case(spanning: bool) -> None:
    def bands(anchor_key: str, to_key: str) -> dict[str, tuple[float, float]]:
        params: dict[str, object] = {
            "set_id": "regions",
            "layer": "underlay",
            "padding_px": 0,
            anchor_key: "gc",
        }
        if spanning:
            params[to_key] = "skew"
        overlay = CircularTrackSlot("regions", "annotations", side="overlay", z=-1, params=params)
        return _circular_bands(
            _build_circular_span(*(parse_circular_track_slot(text) for text in _SPAN_STACK), overlay)
        )

    assert bands("Anchor_Slot", "To_Slot") == bands("anchor_slot", "to_slot")


@pytest.mark.parametrize(
    ("features_slot", "gc_slot", "stranded"),
    [
        pytest.param("features:features@side=overlay,lane_direction=split", "gc:dinucleotide_content", True, id="split"),
        pytest.param("features:features@lane_direction=outside", "gc:dinucleotide_content", False, id="outside"),
        pytest.param("features:features", "gc:dinucleotide_content", False, id="inside"),
        pytest.param(
            "features:features@side=overlay,lane_direction=split",
            "gc:dinucleotide_content@side=outside",
            True,
            id="split-to-an-outer-slot",
        ),
    ],
)
def test_circular_annotation_to_slot_covers_every_feature_lane(
    features_slot: str, gc_slot: str, stranded: bool
) -> None:
    def build(overlay: str):
        return _build_circular_span(
            features_slot,
            gc_slot,
            overlay,
            features=((100, 900), (500, 1500), (700, 1700)),
            strands=(1, -1) if stranded else (1,),
            **{"canvas.resolve_overlaps": True, "canvas.strandedness": stranded},
        )

    drawing = build(_span_slot())
    bands = _circular_bands(drawing)
    lane_radii = [
        float(value)
        for element in ElementTree.fromstring(drawing.tostring()).iter()
        if "data-gbdraw-feature-id" in element.attrib
        for value in re.findall(r"A ?([0-9.]+),", element.attrib.get("d", ""))
    ]
    lanes = (min(lane_radii), max(lane_radii))

    # Overlap resolution gave the slot more lanes than its first one.
    assert lanes[1] - lanes[0] > bands["features"][1] - bands["features"][0] + 1
    assert bands["drawn"] == pytest.approx(
        (min(lanes[0], bands["gc"][0]), max(lanes[1], bands["gc"][1])), abs=1e-3
    )
    # cover_anchor alone keeps the first lane of each strand, not every lane.
    covered = _circular_bands(
        build(_span_slot("anchor_slot=features,cover_anchor=true,layer=underlay,z=-1"))
    )["drawn"]
    assert lanes[0] <= covered[0] + 1e-3 and covered[1] <= lanes[1] + 1e-3
    assert covered[1] - covered[0] < lanes[1] - lanes[0] - 1


def _rec1_depth_only_canvas(spec: str):
    """A Multi-Record Canvas of rec1 and rec2 whose Depth track has data for rec1 only, with the track slots
    features, depth and the annotation slot ``spec``."""

    records = [
        SeqRecord(Seq("ACGT" * 600), id=f"rec{index}", name=f"rec{index}") for index in (1, 2)
    ]
    depth = pd.DataFrame(
        {
            "reference_name": ["rec1"] * 2400,
            "position": list(range(1, 2401)),
            "depth": [20.0] * 2400,
        }
    )
    return build_circular_multi_diagram(
        records,
        options=CircularDiagramOptions(
            annotations=_span_annotations(record_count=2),
            depth_track_tables=[[depth], []],
            depth_window=100,
            depth_step=100,
            tracks=CircularRequestTrackOptions(
                circular_track_slots=("features:features", "depth:depth@track_index=0", _span_slot(spec)),
            ),
        ),
    )


def test_circular_annotation_to_slot_spans_only_the_anchor_of_a_record_without_depth_data() -> None:
    drawing = _rec1_depth_only_canvas("anchor_slot=features,to_slot=depth,layer=underlay,z=-1")

    # A record without depth data draws no Depth ring and keeps no room for one, so the span that reaches the
    # Depth slot on rec1 covers its anchor alone on rec2.
    rec1, rec2 = (_circular_bands(drawing, record_index) for record_index in (0, 1))
    assert rec1["drawn"] == pytest.approx((rec1["depth"][0], rec1["features"][1]), abs=1e-3)
    assert "depth" not in rec2
    assert rec2["drawn"] == pytest.approx(rec2["features"], abs=1e-3)
    assert drawing.tostring().count('data-gbdraw-slot-renderer="depth"') == 1


def test_circular_span_anchored_on_a_depth_slot_keeps_to_its_other_end_on_a_record_without_depth_data() -> None:
    drawing = _rec1_depth_only_canvas("anchor_slot=depth,to_slot=features,layer=underlay,z=-1")

    # OV-4328: the order of a span's two ends does not matter. Where the Depth slot has no ring, the span anchored on
    # it keeps to its other end, as the same span anchored on the features slot does.
    swapped = _rec1_depth_only_canvas("anchor_slot=features,to_slot=depth,layer=underlay,z=-1")
    assert 'data-gbdraw-annotation-id="span2"' in drawing.tostring()
    for record_index in (0, 1):
        assert _circular_bands(drawing, record_index) == _circular_bands(swapped, record_index)
    rec2 = _circular_bands(drawing, 1)
    assert rec2["drawn"] == pytest.approx(rec2["features"], abs=1e-3)


def test_circular_annotation_anchored_on_a_depth_slot_is_hidden_on_a_record_without_depth_data() -> None:
    drawing = _rec1_depth_only_canvas("anchor_slot=depth,layer=foreground,z=1")

    # rec1 draws the annotation on its Depth ring; rec2 has no Depth ring to draw it on.
    rec1 = _circular_bands(drawing, 0)
    assert rec1["depth"][0] - 1e-3 <= rec1["drawn"][0] < rec1["drawn"][1] <= rec1["depth"][1] + 1e-3
    svg = drawing.tostring()
    assert 'data-gbdraw-annotation-id="span2"' not in svg
    assert svg.count('data-gbdraw-slot-renderer="depth"') == 1


def test_circular_batch_figure_of_a_record_without_depth_rows_draws_a_span_named_to_its_depth_slot(
    tmp_path: Path,
) -> None:
    """One Circular figure per record, the Depth rows naming rec1 only, track slots whose annotation spans to the
    Depth slot: rec2's figure is drawn, its span covering its features slot alone."""

    write_genbank(tmp_path / "two.gb", [count_boundary_record(1), count_boundary_record(2)])
    (tmp_path / "rec1.tsv").write_text(
        "".join(f"rec1\t{position}\t20\n" for position in range(1, 3001)), encoding="utf-8"
    )
    render_request(
        CircularBatchRequest(
            records=(RecordInput(GenBankInputSource(tmp_path / "two.gb"), cardinality=RecordCardinality.ALL),),
            options=CircularDiagramOptions(
                annotations=_span_annotations(record_count=2),
                depth_tracks=(DepthTrackInput(source=str(tmp_path / "rec1.tsv")),),
                tracks=CircularRequestTrackOptions(
                    circular_track_slots=(
                        "features:features",
                        "depth:depth@track_index=0",
                        _span_slot("anchor_slot=features,to_slot=depth,layer=underlay,z=-1"),
                    ),
                ),
            ),
            output_policy=CircularBatchOutputPolicy(output_prefix=tmp_path / "fig"),
        )
    )

    figures = [(tmp_path / name).read_text(encoding="utf-8") for name in ("fig_1.svg", "fig_2.svg")]
    assert ['data-gbdraw-slot-renderer="depth"' in svg for svg in figures] == [True, False]
    assert [f'data-gbdraw-annotation-id="span{index}"' in svg for index, svg in enumerate(figures, 1)] == [True, True]


def _stranded_depth_figures(tmp_path: Path, path: str, depth_slot: str) -> list[dict[str, tuple[float, float]]]:
    """rec1 and rec2, each with a CDS on either strand, drawn with the strands apart and a '+' region on each that
    spans from the features slot to the Depth slot; the Depth rows name rec1 only. ``path`` draws them on one
    Multi-Record Canvas or as a Circular batch, one figure per record. Each record's bands (``_circular_bands``), with
    ``lanes``: the radii the drawing's feature arrows span, both strand lanes (the same on both records)."""

    records = [count_boundary_record(index) for index in (1, 2)]
    for item in records:
        item.features.append(SeqFeature(FeatureLocation(1500, 2400, strand=-1), type="CDS"))
    annotations = AnnotationOptions(
        sets=(
            AnnotationSet(
                "regions",
                tuple(
                    RegionAnnotation(
                        f"span{index}",
                        CoordinateSpan(parse_record_selector(f"#{index}"), 100, 300),
                        mark="highlight",
                        strand="+",
                    )
                    for index in (1, 2)
                ),
            ),
        )
    )
    (tmp_path / "rec1.tsv").write_text(
        "".join(f"rec1\t{position}\t20\n" for position in range(1, 3001)), encoding="utf-8"
    )
    options = CircularDiagramOptions(
        annotations=annotations,
        config_overrides={"canvas.strandedness": True},
        depth_tracks=(DepthTrackInput(source=str(tmp_path / "rec1.tsv")),),
        tracks=CircularRequestTrackOptions(
            circular_track_slots=(
                "features:features",
                depth_slot,
                _span_slot("anchor_slot=features,to_slot=depth,layer=underlay,z=-1"),
            ),
        ),
    )
    if path == "canvas":
        drawing = build_circular_multi_diagram(records, options=options)
        return [{**_circular_bands(drawing, record_index), "lanes": _feature_lanes(drawing)} for record_index in (0, 1)]
    write_genbank(tmp_path / "two.gb", records)
    result = render_request(
        CircularBatchRequest(
            records=(RecordInput(GenBankInputSource(tmp_path / "two.gb"), cardinality=RecordCardinality.ALL),),
            options=options,
            output_policy=CircularBatchOutputPolicy(output_prefix=tmp_path / "fig"),
        )
    )
    return [
        {**_circular_bands(drawing, span_id=f"span{index}"), "lanes": _feature_lanes(drawing)}
        for index, drawing in enumerate(result.drawings, 1)
    ]


def _feature_lanes(drawing) -> tuple[float, float]:
    radii = [
        float(value)
        for element in ElementTree.fromstring(drawing.tostring()).iter()
        if "data-gbdraw-feature-id" in element.attrib
        for value in re.findall(r"A ?([0-9.]+),", element.attrib.get("d", ""))
    ]
    return min(radii), max(radii)


@pytest.mark.parametrize("path", ["canvas", "batch"])
def test_circular_stranded_span_to_a_depth_slot_covers_the_whole_anchor_of_a_record_without_depth_data(
    tmp_path: Path, path: str
) -> None:
    """With the strands apart, a '+' region spanning from the features slot to the Depth slot covers both strand
    lanes and the Depth band on rec1, and on rec2, which has no depth data, the same span without its Depth part:
    rec2's whole features band, both strand lanes."""

    rec1, rec2 = _stranded_depth_figures(tmp_path, path, "depth:depth@track_index=0")

    assert rec2["lanes"] == pytest.approx(rec1["lanes"], abs=1e-3)
    assert rec1["drawn"] == pytest.approx((rec1["depth"][0], rec1["lanes"][1]), abs=1e-3)
    assert "depth" not in rec2
    assert rec2["drawn"] == pytest.approx(rec2["lanes"], abs=1e-3)


def test_circular_span_to_a_depth_slot_the_user_turned_off_is_refused(tmp_path: Path) -> None:
    """A Depth slot turned off in the stack is not drawn on any record, so a to_slot naming it stays an unknown
    reference, also when depth data is missing for some records."""

    with pytest.raises(ValidationError, match="references unknown to_slot='depth'"):
        _stranded_depth_figures(tmp_path, "canvas", "depth:depth@track_index=0,enabled=false")


def test_circular_origin_annotation_renders_two_safe_paths() -> None:
    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    record.annotations["topology"] = "circular"
    annotation = RegionAnnotation(
        "origin",
        CoordinateSpan(None, 900, 100, wraps_origin=True),
        label="Origin",
        mark="bracket",
        style=RegionAnnotationStyle(stroke="#225588"),
    )
    drawing = build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=AnnotationOptions(sets=(AnnotationSet("regions", (annotation,)),))
        ),
    )
    svg = drawing.tostring()
    assert 'data-gbdraw-annotation-id="origin"' in svg
    assert ">Origin<" in svg
    assert svg.count("A ") >= 2


def test_circular_highlight_automatically_renders_behind_features() -> None:
    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    annotation = RegionAnnotation(
        "highlighted",
        CoordinateSpan(None, 100, 300),
        label="Highlighted region",
        mark="highlight",
    )
    drawing = build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=AnnotationOptions(
                sets=(AnnotationSet("regions", (annotation,)),)
            )
        ),
    )
    svg = drawing.tostring()
    slots = {
        slot["slotId"]: slot
        for slot in drawing._gbdraw_track_slot_geometry["records"][0]["slots"]
    }

    assert slots["annotations_1"]["side"] == "overlay"
    assert slots["annotations_1"]["radiusFactor"] == slots["features"]["radiusFactor"]
    assert slots["annotations_1"]["widthPx"] == pytest.approx(
        slots["features"]["widthPx"]
    )
    assert 'data-gbdraw-annotation-mark="highlight"' in svg
    assert 'fill="#94a3b8"' in svg
    root = ElementTree.fromstring(svg)
    elements = list(root.iter())
    highlight_group = next(
        element
        for element in elements
        if element.attrib.get("data-gbdraw-annotation-id") == "highlighted"
    )
    record_group = next(
        element
        for element in root
        if element.attrib.get("data-gbdraw-record-id") == "r1"
    )
    assert elements.index(highlight_group) < elements.index(record_group)


def test_circular_automatic_annotation_slots_respect_hidden_scale() -> None:
    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    annotation = RegionAnnotation(
        "highlighted",
        CoordinateSpan(None, 100, 300),
        mark="highlight",
    )

    drawing = build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            config_overrides={"objects.scale.show": False},
            annotations=AnnotationOptions(
                sets=(AnnotationSet("regions", (annotation,)),)
            ),
        ),
    )
    svg = drawing.tostring()
    renderers = {
        slot["renderer"]
        for slot in drawing._gbdraw_track_slot_geometry["records"][0]["slots"]
    }

    assert "ticks" not in renderers
    assert 'data-gbdraw-annotation-id="highlighted"' in svg
    assert 'id="Axis"' in svg


def test_circular_multi_record_annotations_bind_by_record_index() -> None:
    records = [
        SeqRecord(Seq("A" * 1000), id="duplicate", name="duplicate"),
        SeqRecord(Seq("A" * 1200), id="duplicate", name="duplicate"),
    ]
    annotations = AnnotationSet(
        "regions",
        (
            RegionAnnotation(
                "first",
                CoordinateSpan(parse_record_selector("#1"), 100, 200),
            ),
            RegionAnnotation(
                "second",
                CoordinateSpan(parse_record_selector("#2"), 300, 500),
            ),
        ),
    )
    options = CircularDiagramOptions(
        annotations=AnnotationOptions(sets=(annotations,))
    )

    multi_svg = build_circular_multi_diagram(records, options=options).tostring()
    single_svg = build_circular_multi_diagram(records[:1], options=CircularDiagramOptions(
        annotations=AnnotationOptions(
            sets=(AnnotationSet("regions", (annotations.annotations[0],)),)
        )
    )).tostring()

    assert multi_svg.count('data-gbdraw-annotation-id="') == 2
    assert 'data-gbdraw-annotation-id="first"' in single_svg


def test_circular_multi_record_curved_labels_follow_their_own_records_paths() -> None:
    records = [
        SeqRecord(Seq("A" * 1000), id="one", name="one"),
        SeqRecord(Seq("A" * 1600), id="two", name="two"),
    ]
    # A labelled region on each record, each in its record's copy of the slot group.
    regions = tuple(
        RegionAnnotation(f"r{record[1]}", CoordinateSpan(parse_record_selector(record), 100, 300), label="Region")
        for record in ("#1", "#2")
    )
    options = CircularDiagramOptions(
        annotations=AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
        tracks=CircularRequestTrackOptions(
            circular_track_slots=("features:features", "regions:annotations@side=outside,set_id=regions,w=20px")
        ),
    )

    root = ElementTree.fromstring(build_circular_multi_diagram(records, options=options).tostring())
    hrefs = [
        element.attrib["{http://www.w3.org/1999/xlink}href"].removeprefix("#")
        for element in root.iter()
        if element.tag.endswith("}textPath") and element.text == "Region"
    ]
    paths = {element.attrib["id"]: element.attrib["d"] for element in root.iter() if element.attrib.get("id") in hrefs}
    # Each record's label follows its own path, at its own region's middle (OV-1210).
    assert len(set(hrefs)) == 2 and len(paths) == 2 and len(set(paths.values())) == 2


_PAIR = re.compile(r"(-?[0-9.]+(?:e-?[0-9]+)?),(-?[0-9.]+(?:e-?[0-9]+)?)")


def _mark_radii(group) -> tuple[float, float]:
    """The radial band an annotation's drawn mark paints, stroke included."""

    low, high = math.inf, -math.inf
    for element in group:
        if element.tag.rsplit("}", 1)[-1] != "path":
            continue
        stroked = element.attrib.get("stroke", "none") != "none"
        half_stroke = 0.5 * float(element.attrib.get("stroke-width", 0.0)) if stroked else 0.0
        d = element.attrib["d"]
        # A path with an arc is half its stroke thick each way; a straight butt-capped radial cap ends at its ends.
        pad = half_stroke if "A" in d else 0.0
        # Skip an arc's radii and flags ("A rx,ry rotation large sweep"); keep its end point.
        points = _PAIR.findall(re.sub(r"A \S+ \S+ \S+ \S+ ", "A ", d))
        radii = [math.hypot(float(x), float(y)) for x, y in points]
        low, high = min(low, min(radii) - pad), max(high, max(radii) + pad)
    return low, high


class _DrawnLabel(NamedTuple):
    """A drawn annotation label's painted letters, in the annotation track's frame: convex ``parts``, how near the
    circle centre and how far from it they come, and the label's middle (``x``, ``y``)."""

    parts: list[list[tuple[float, float]]]
    near: float
    far: float
    x: float
    y: float


_ARC_START = re.compile(r"M (\S+),(\S+)")
_ARC_PIECE = re.compile(r" A (\S+),(\S+) 0 ([01]) ([01]) (\S+),(\S+)")


def _drawn_label(text, root) -> _DrawnLabel:
    """A drawn label read back from the SVG: straight text by its anchor and turn, curved text by its text path."""

    family = text.attrib["font-family"].split(",")[0].strip("'\" ")
    size = float(text.attrib["font-size"])
    assert text.attrib["text-anchor"] == "middle"
    text_path = next((child for child in text if child.tag.endswith("}textPath")), None)
    if text_path is None:
        corners = _label_ink_corners(text)
        x, y = float(text.attrib["x"]), float(text.attrib["y"])
        return _DrawnLabel([corners], _nearest_distance(corners), max(math.hypot(px, py) for px, py in corners), x, y)
    href = text_path.attrib.get("{http://www.w3.org/1999/xlink}href") or text_path.attrib["href"]
    (path,) = [element for element in root.iter() if element.attrib.get("id") == href.removeprefix("#")]
    d = path.attrib["d"]
    head = _ARC_START.match(d)
    assert head is not None, d
    pieces = [tuple(float(value) for value in piece.groups()) for piece in _ARC_PIECE.finditer(d, head.end())]
    # The text path is one circle arc, drawn in pieces by gbdraw.svg.circular_arcs (each with its own flags).
    assert pieces and "".join(piece.group(0) for piece in _ARC_PIECE.finditer(d, head.end())) == d[head.end():], d
    x1, y1 = float(head.group(1)), float(head.group(2))
    radius = pieces[0][0]
    assert all(piece[0] == piece[1] == radius for piece in pieces) and math.hypot(x1, y1) == pytest.approx(radius, rel=1e-5)
    flipped = pieces[0][3] == 0.0
    assert all((piece[3] == 0.0) == flipped for piece in pieces)
    start, span, previous = math.atan2(y1, x1), 0.0, math.atan2(y1, x1)
    for _rx, _ry, large, _sweep, x2, y2 in pieces:
        angle = math.atan2(y2, x2)
        step = ((previous - angle) if flipped else (angle - previous)) % (2.0 * math.pi)
        assert (step > math.pi) == (large == 1.0)
        span, previous = span + step, angle
    middle = start - 0.5 * span if flipped else start + 0.5 * span
    assert text_path.attrib["startOffset"] == "50%"
    ink = text_ink(text_path.text or "", family)
    assert ink is not None
    # The whole advance lies on the path, so every glyph is drawn.
    assert radius * span >= ink.advance * size
    # The middle of the advance sits at the middle of the path, on the alphabetic baseline; tops face out unless the
    # text reads anticlockwise.
    left, right = (ink.left - 0.5 * ink.advance) * size / radius, (ink.right - 0.5 * ink.advance) * size / radius
    low, high = (middle - right, middle - left) if flipped else (middle + left, middle + right)
    # Each glyph stands upright and unbent where the middle of its advance meets the path (OV-2979): a point x across
    # the ray there and y up from the baseline stands hypot(x, radius +- y) from the centre, whatever its turn.
    outlines = text_runs_glyph_outlines(((text_path.text or "", "normal"),), family, size)
    placed = [(x, radius + (-y if flipped else y)) for x, y in outlines.points.tolist()]
    near = min(
        _nearest_distance([placed[index], placed[following]])
        for index, following in enumerate(outlines.next_index.tolist())
    )
    far = max(math.hypot(x, y) for x, y in placed)
    steps = max(1, math.ceil(math.degrees(high - low) / 0.5))
    angles = [low + (high - low) * index / steps for index in range(steps + 1)]
    parts = [
        [(near * math.cos(a), near * math.sin(a)), (far * math.cos(a), far * math.sin(a)),
         (far * math.cos(b), far * math.sin(b)), (near * math.cos(b), near * math.sin(b))]
        for a, b in zip(angles, angles[1:])
    ]
    return _DrawnLabel(parts, near, far, radius * math.cos(middle), radius * math.sin(middle))


def _label_ink_corners(text) -> list[tuple[float, float]]:
    """The four corners of a drawn label's painted letters, in the annotation track's frame."""

    family = text.attrib["font-family"].split(",")[0].strip("'\" ")
    size = float(text.attrib["font-size"])
    ink = text_ink(text.text or "", family)
    metrics = get_font_vertical_metrics(family)
    assert ink is not None and metrics is not None
    shift = dominant_baseline_shift_em(text.attrib["dominant-baseline"], metrics)
    assert shift is not None
    x, y = float(text.attrib["x"]), float(text.attrib["y"])
    origin = -0.5 * ink.advance * size
    left, right = origin + ink.left * size, origin + ink.right * size
    top, bottom = (shift - ink.top) * size, (shift - ink.bottom) * size
    match = re.search(r"rotate\(([-0-9.e]+),([-0-9.e]+),([-0-9.e]+)\)", text.attrib.get("transform", ""))
    angle = math.radians(float(match.group(1))) if match else 0.0
    if match:
        assert (float(match.group(2)), float(match.group(3))) == pytest.approx((x, y))
    cos, sin = math.cos(angle), math.sin(angle)
    return [
        (x + cx * cos - cy * sin, y + cx * sin + cy * cos)
        for cx, cy in ((left, top), (right, top), (right, bottom), (left, bottom))
    ]


def _nearest_distance(corners: list[tuple[float, float]]) -> float:
    """The distance from the circle centre to the nearest point of a polygon's edges (a convex quadrilateral that
    excludes it, or one edge of a glyph outline as its two ends)."""

    best = math.inf
    for (x1, y1), (x2, y2) in zip(corners, corners[1:] + corners[:1]):
        dx, dy = x2 - x1, y2 - y1
        length = dx * dx + dy * dy
        # A glyph contour may repeat a point.
        t = max(0.0, min(1.0, -(x1 * dx + y1 * dy) / length)) if length > 0.0 else 0.0
        best = min(best, math.hypot(x1 + t * dx, y1 + t * dy))
    return best


def _circular_label_gaps(drawing) -> dict[str, tuple[str, float]]:
    """Each drawn annotation label: the side of its mark it is on and the gap from the mark's paint to its ink."""

    root = ElementTree.fromstring(drawing.tostring())
    gaps: dict[str, tuple[str, float]] = {}
    for group in root.iter():
        if not group.attrib.get("data-gbdraw-annotation-label"):
            continue
        inner, outer = _mark_radii(group)
        for text in (element for element in group if element.tag.rsplit("}", 1)[-1] == "text"):
            drawn = _drawn_label(text, root)
            if math.hypot(drawn.x, drawn.y) > 0.5 * (inner + outer):
                gaps[group.attrib["data-gbdraw-annotation-id"]] = ("outside", drawn.near - outer)
            else:
                gaps[group.attrib["data-gbdraw-annotation-id"]] = ("inside", inner - drawn.far)
    assert gaps, "no annotation labels drawn"
    return gaps


@pytest.mark.parametrize("side", ["outside", "inside"])
@pytest.mark.parametrize("orientation", ["auto", "tangent", "arc", "radial", "horizontal"])
@pytest.mark.parametrize(
    ("mark", "line_cap"),
    [("highlight", "tick"), ("band", "tick"), ("bracket", "tick"), ("bracket", "none"), ("line", "tick")],
)
def test_circular_annotation_label_ink_keeps_label_offset_clear_of_its_mark(
    mark: str, line_cap: str, orientation: str, side: str
) -> None:
    style = RegionAnnotationStyle(
        stroke_width=1.5, label_offset=4.0, label_orientation=orientation, line_cap=line_cap
    )
    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    record.annotations["topology"] = "circular"
    # Regions around the circle, so tangent labels turn over and horizontal ones meet the ring at every slant.
    regions = tuple(
        RegionAnnotation(f"r{index}", CoordinateSpan(None, start, start + 700), label=text, mark=mark, style=style)
        for index, (start, text) in enumerate(
            ((300, "Region gyp"), (1900, "IRb"), (3500, "rRNA genes"), (5600, "Wide region label"), (8000, "LSC"))
        )
    )
    drawing = build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
            config_overrides={"labels.circular.scope": "none"},
            tracks=CircularRequestTrackOptions(
                circular_track_slots=(
                    "features:features",
                    f"regions:annotations@side={side},set_id=regions,w=20px",
                )
            ),
        ),
    )

    gaps = _circular_label_gaps(drawing)
    assert set(gaps) == {region.id for region in regions}
    for annotation_id, (drawn_side, gap) in gaps.items():
        # The painted letters keep label_offset clear of the mark's paint (OV-849), on the slot's side.
        assert drawn_side == side, annotation_id
        # Mark paths carry six significant digits (``:g``), about 1e-3 px at these radii.
        assert gap == pytest.approx(4.0, abs=1e-3), annotation_id


@pytest.mark.parametrize("side", ["outside", "inside"])
@pytest.mark.parametrize("orientation", ["auto", "arc", "tangent"])
def test_circular_annotation_labels_curve_along_the_circle_and_stay_upright(orientation: str, side: str) -> None:
    style = RegionAnnotationStyle(label_offset=4.0, label_orientation=orientation)
    record = SeqRecord(Seq("ACGT" * 3000), id="r1", name="r1")
    record.annotations["topology"] = "circular"
    # Labels at 12, 6 o'clock and just either side of 3 and 9 o'clock; a long label on a short region.
    regions = tuple(
        RegionAnnotation(f"r{index}", CoordinateSpan(None, centre - 100, centre + 100), label=text, mark="bracket", style=style)
        for index, (centre, text) in enumerate(
            ((150, "A"), (2850, "IRb"), (3150, "LSC"), (6000, "Mitochondrial control region"), (8850, "SSC"), (9150, "IRa"))
        )
    )
    drawing = build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
            config_overrides={"labels.circular.scope": "none"},
            tracks=CircularRequestTrackOptions(
                circular_track_slots=("features:features", f"regions:annotations@side={side},set_id=regions,w=20px")
            ),
        ),
    )

    root = ElementTree.fromstring(drawing.tostring())
    texts = {
        group.attrib["data-gbdraw-annotation-id"]: next(child for child in group if child.tag.endswith("}text"))
        for group in root.iter()
        if group.attrib.get("data-gbdraw-annotation-label")
    }
    assert set(texts) == {region.id for region in regions}
    for region in regions:
        text = texts[region.id]
        text_path = next((child for child in text if child.tag.endswith("}textPath")), None)
        if orientation == "tangent":
            # Tangent labels stay straight text turned to the tangent (OV-1210).
            assert text_path is None and "rotate(" in text.attrib["transform"]
            continue
        # Auto and arc labels follow the circle (OV-1210), the whole text drawn, centred over the region's middle.
        assert text_path is not None and _text_of(text) == region.label
        drawn = _drawn_label(text, root)
        middle = (region.target.start + region.target.end) / 2.0
        angle = math.degrees(math.atan2(drawn.y, drawn.x))
        assert (angle - (360.0 * middle / 12000 - 90.0) + 180.0) % 360.0 - 180.0 == pytest.approx(0.0, abs=0.05)
        # Text in the lower half reads anticlockwise so that it stays upright, as embedded feature labels do.
        href = text_path.attrib["{http://www.w3.org/1999/xlink}href"].removeprefix("#")
        (path,) = [element for element in root.iter() if element.attrib.get("id") == href]
        sweep = _ARC_PIECE.search(path.attrib["d"]).group(4)
        assert (sweep == "0") == (0.0 < angle % 360.0 < 180.0), (region.label, angle)
    gaps = _circular_label_gaps(drawing)
    assert all(drawn_side == side and gap == pytest.approx(4.0, abs=1e-3) for drawn_side, gap in gaps.values()), gaps


def test_circular_region_label_longer_than_its_circle_is_cut_and_warns() -> None:
    from gbdraw.api.diagram import label_fit_report
    from gbdraw.labels.fit import label_fit_notice_counts
    from gbdraw.web_support.label_fit import label_fit_report_payload

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    record.annotations["topology"] = "circular"
    text = " ".join(f"segment{index}" for index in range(40))
    regions = (
        RegionAnnotation("long", CoordinateSpan(None, 2000, 2500), label=text, style=RegionAnnotationStyle(label_font_size=14)),
        RegionAnnotation("short", CoordinateSpan(None, 7000, 7500), label="IRb"),
    )
    with pytest.warns(LabelLeadersCrossWarning, match=r"1 region label cut"):
        drawing = build_circular_diagram(
            record,
            options=CircularDiagramOptions(
                annotations=AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
                config_overrides={"labels.circular.scope": "none"},
                # 60 px hold the two lanes and the room of the long label, which would cross the short one's lane.
                tracks=CircularRequestTrackOptions(
                    circular_track_slots=("features:features", "regions:annotations@side=inside,set_id=regions,r=0.5,w=60px")
                ),
            ),
        )

    root = ElementTree.fromstring(drawing.tostring())
    texts = {
        group.attrib["data-gbdraw-annotation-id"]: next(child for child in group if child.tag.endswith("}text"))
        for group in root.iter()
        if group.attrib.get("data-gbdraw-annotation-label")
    }
    # A label longer than its circle keeps its start, ends with an ellipsis, and lies whole on its path (LP-D87).
    shown = _text_of(texts["long"])
    assert shown.endswith("\u2026") and text.startswith(shown[:-1].rstrip()) and len(shown) < len(text)
    _drawn_label(texts["long"], root)
    assert _text_of(texts["short"]) == "IRb"
    # The cut is counted in the label fit warning, the one region label report the command line and the Web read;
    # it offers no fix.
    report = label_fit_report(drawing)
    assert report is not None and report.drawn and report.region_cuts == 1 and report.rows == ()
    assert label_fit_notice_counts(report) == (("region_cuts", 1),)
    payload = label_fit_report_payload(report, "circular")
    assert payload["notice"] == [{"field": "region_cuts", "count": 1}]
    ((record_payload),) = payload["records"]
    assert record_payload["labelKind"] == "circular_region"
    assert record_payload["counts"] == [{"field": "region_cuts", "count": 1}]
    assert record_payload["labelCount"] == 2 and record_payload["fontSize"] == 14.0


@pytest.mark.parametrize("text", ("Region", "<i>Region</i>"))
def test_circular_region_label_keeps_a_letter_or_is_left_out(text: str) -> None:
    # A label cut to fit its circle (LP-D87) is drawn while it keeps at least one letter, its start and an ellipsis;
    # one cut so far that only the ellipsis is left is not drawn and is returned as left out (RGN-CUT-EMPTY-OMIT,
    # OV-2804), for the label fit warning to count. Labels along the circle of an inside slot nearer and nearer the
    # centre, in plain and in italic letters.
    from gbdraw.annotations import LabelExtent, LabelSizing, annotation_track_params_from_mapping, layout_annotation_track, resolve_annotations
    from gbdraw.render.drawers.circular.annotations import circular_annotation_labels

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    region = RegionAnnotation("r0", CoordinateSpan(None, 2000, 3000), label=text, style=RegionAnnotationStyle(label_orientation="auto"))
    bundle = resolve_annotations((AnnotationSet("s", (region,)),), [record], mode="circular")
    params = annotation_track_params_from_mapping({"set_id": "s"})
    track = layout_annotation_track(
        "s", "s", bundle.annotations, record_lengths={0: 10000}, params=params,
        labels=LabelSizing(reach=_half_stroke_reach, font_size=10.0, extent=lambda *_: LabelExtent(0.0, 0.0, 10.0, drawn=True)), join_origin=True,
    )
    seen: dict[str, tuple[bool, bool]] = {}
    for step in range(200, 0, -1):
        inner = 0.25 * step
        labels = circular_annotation_labels(
            track, record_index=0, record_length=10000, inner_radius_px=inner, outer_radius_px=inner + 10.0,
            side="inside", font_family="Liberation Sans", params=params,
        )
        ((label, drawn),) = [(label, True) for label in labels.drawn] + [(label, False) for label in labels.without_letters]
        seen.setdefault("".join(run for run, _style in label.runs), (drawn, label.cut))
    assert seen["Region"] == (True, False)
    assert seen["R\u2026"] == (True, True)
    assert seen["\u2026"] == (False, True)


@pytest.mark.parametrize(("text", "start"), (("Region 3 xxx", 2184), ("Region 3 xxx", 8990), ("<i>Region</i>", 2000)))
@pytest.mark.parametrize("font_size", (10.0, 60.0))
def test_circular_region_label_letters_fit_their_innermost_circle(text: str, start: int, font_size: float) -> None:
    # OV-2806: a label along a circle about as small as its letters keeps only the letters that fit along the
    # circle its letters come nearest the centre on, and stays off its mark; with no such letter it is left out
    # (RGN-CUT-EMPTY-OMIT). Labels of an inside slot nearer and nearer the centre, tops toward the centre (lower
    # half) and away from it.
    from gbdraw.annotations import LabelExtent, LabelSizing, annotation_track_params_from_mapping, layout_annotation_track, resolve_annotations
    from gbdraw.core.text import text_runs_glyph_outlines
    from gbdraw.layout.text_geometry import glyphs_along_circle
    from gbdraw.render.drawers.circular.annotations import _MAX_HALF_PATH_DEG, _label_ink, circular_annotation_labels

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    style = RegionAnnotationStyle(label_orientation="auto", label_font_size=font_size)
    region = RegionAnnotation("r0", CoordinateSpan(None, start, start + 1000), label=text, style=style)
    bundle = resolve_annotations((AnnotationSet("s", (region,)),), [record], mode="circular")
    params = annotation_track_params_from_mapping({"set_id": "s"})
    track = layout_annotation_track(
        "s", "s", bundle.annotations, record_lengths={0: 10000}, params=params,
        labels=LabelSizing(reach=_half_stroke_reach, font_size=10.0, extent=lambda *_: LabelExtent(0.0, 0.0, 10.0, drawn=True)), join_origin=True,
    )
    ink = _label_ink("Liberation Sans", font_size, "auto")
    kept: set[bool] = set()
    for step in range(400, 0, -1):
        inner = 0.5 * step
        labels = circular_annotation_labels(
            track, record_index=0, record_length=10000, inner_radius_px=inner, outer_radius_px=inner + 10.0,
            side="inside", font_family="Liberation Sans", params=params,
        )
        kept.add(bool(labels.drawn))
        for label in labels.drawn:
            near, far = label.ink_radii
            left, right, _top, _bottom = ink(label.runs)
            # Off its mark, and along the circle its letters come nearest the centre on, one em short of each end.
            assert far <= inner, (inner, label.runs, label.ink_radii)
            assert max(-left, right) + font_size <= math.radians(_MAX_HALF_PATH_DEG) * near + 1e-6, (inner, label.runs, near)
            # And no two of its letters' ink overlaps where they stand.
            glyphs = text_runs_glyph_outlines(label.runs, "Liberation Sans", font_size)
            assert not glyphs_along_circle(glyphs, label.arc.radius, tops_in=label.arc.flipped).meet(), (inner, label.runs)
            # Its ink radii hold every point of its letters' outlines, each glyph upright and unbent where it stands
            # (OV-2979): a corner off the ray through a glyph's middle stands farther out than its height says.
            # Nearest at a point of an edge, farthest at a corner.
            side = -1.0 if label.arc.flipped else 1.0
            placed = [(x, label.arc.radius + side * y) for x, y in glyphs.points.tolist()]
            nearest = min(
                _nearest_distance([placed[index], placed[following]])
                for index, following in enumerate(glyphs.next_index.tolist())
            )
            assert near == pytest.approx(nearest, abs=1e-6), (inner, label.runs, near)
            assert far == pytest.approx(max(math.hypot(x, y) for x, y in placed), abs=1e-6), (inner, label.runs, far)
    assert kept == {True, False}


def test_a_curved_region_label_whose_letters_close_up_on_its_circle_is_cut_before_they_meet() -> None:
    # The x's of "Region 3 xxxxxxxx" at 60 pt stand apart on a line, but along a circle of about 200 px with their
    # tops toward the centre (lower half) the top corners of each x cross the next one's: the label keeps the start
    # whose letters stand apart. With their tops away from the centre (upper half) the whole label is drawn.
    from gbdraw.annotations import LabelExtent, LabelSizing, annotation_track_params_from_mapping, layout_annotation_track, resolve_annotations
    from gbdraw.render.drawers.circular.annotations import circular_annotation_labels

    texts = {}
    for start in (2184, 7184):
        record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
        style = RegionAnnotationStyle(label_orientation="auto", label_font_size=60.0)
        region = RegionAnnotation("r0", CoordinateSpan(None, start, start + 1000), label="Region 3 xxxxxxxx", style=style)
        bundle = resolve_annotations((AnnotationSet("s", (region,)),), [record], mode="circular")
        params = annotation_track_params_from_mapping({"set_id": "s"})
        track = layout_annotation_track(
            "s", "s", bundle.annotations, record_lengths={0: 10000}, params=params,
            labels=LabelSizing(reach=_half_stroke_reach, font_size=10.0, extent=lambda *_: LabelExtent(0.0, 0.0, 10.0, drawn=True)), join_origin=True,
        )
        labels = circular_annotation_labels(
            track, record_index=0, record_length=10000, inner_radius_px=260.0, outer_radius_px=270.0,
            side="inside", font_family="Liberation Sans", params=params,
        )
        ((label,),) = [labels.drawn]
        texts[start] = "".join(run for run, _style in label.runs)

    assert texts[7184] == "Region 3 xxxxxxxx"
    assert texts[2184].startswith("Region 3 x") and texts[2184].endswith("\u2026") and "xx" not in texts[2184], texts


@pytest.mark.parametrize("start", [2184, 7184])
@pytest.mark.parametrize("inner", [85.0, 100.0, 140.0, 260.0])
def test_a_curved_region_labels_shape_turns_as_far_as_its_glyph_ink(start: int, inner: float) -> None:
    # OV-2851: a glyph stands upright and unbent along the circle, so nearer the centre than its baseline its ink
    # spans a wider turn than the text's arc on the baseline. The label's shape (``parts``), which the packer, the
    # drawer's placement and later slots read, turns as far each way as its glyphs' outlines as the textPath sets them.
    from gbdraw.annotations import LabelExtent, LabelSizing, annotation_track_params_from_mapping, layout_annotation_track, resolve_annotations
    from gbdraw.core.text import text_runs_glyph_outlines, text_runs_ink_offsets
    from gbdraw.render.drawers.circular.annotations import circular_annotation_labels

    font_size = 60.0
    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    style = RegionAnnotationStyle(label_orientation="auto", label_font_size=font_size)
    region = RegionAnnotation("r0", CoordinateSpan(None, start, start + 1000), label="Region 3 xx", style=style)
    bundle = resolve_annotations((AnnotationSet("s", (region,)),), [record], mode="circular")
    params = annotation_track_params_from_mapping({"set_id": "s"})
    track = layout_annotation_track(
        "s", "s", bundle.annotations, record_lengths={0: 10000}, params=params,
        labels=LabelSizing(reach=_half_stroke_reach, font_size=10.0, extent=lambda *_: LabelExtent(0.0, 0.0, 10.0, drawn=True)), join_origin=True,
    )
    labels = circular_annotation_labels(
        track, record_index=0, record_length=10000, inner_radius_px=inner, outer_radius_px=inner + 10.0,
        side="inside", font_family="Liberation Sans", params=params,
    )
    ((label,),) = [labels.drawn]
    arc = label.arc
    assert arc is not None
    runs = label.runs
    start_left = text_runs_ink_offsets(runs, "Liberation Sans", font_size, dominant_baseline="alphabetic", text_anchor="start")
    middle_left = text_runs_ink_offsets(runs, "Liberation Sans", font_size, dominant_baseline="alphabetic", text_anchor="middle")
    assert start_left is not None and middle_left is not None
    advance = 2.0 * (start_left[0] - middle_left[0])
    # Along the reading direction: clockwise with tops out, anticlockwise with tops toward the centre.
    sign, tops = (-1.0, -1.0) if arc.flipped else (1.0, 1.0)

    def turn_from_anchor(point: tuple[float, float]) -> float:
        return (math.atan2(point[1], point[0]) - math.radians(arc.angle) + math.pi) % (2 * math.pi) - math.pi

    corners = [turn_from_anchor(corner) for part in label.parts for corner in part]
    ink = []
    outlines = text_runs_glyph_outlines(runs, "Liberation Sans", font_size)
    for middle, (x, y) in zip(outlines.middles.tolist(), outlines.points.tolist()):
        turn = math.radians(arc.angle) + sign * (middle - advance / 2.0) / arc.radius
        radial = (math.cos(turn), math.sin(turn))
        along = (-sign * radial[1], sign * radial[0])
        ink.append(turn_from_anchor((
            (arc.radius + tops * y) * radial[0] + x * along[0],
            (arc.radius + tops * y) * radial[1] + x * along[1],
        )))
    assert min(corners) - 1e-3 <= min(ink) and max(ink) <= max(corners) + 1e-3, (inner, start, runs, min(ink), max(ink), min(corners), max(corners))


def test_circular_region_labels_count_an_earlier_curved_label_as_one_obstacle(monkeypatch: pytest.MonkeyPatch) -> None:
    import gbdraw.diagrams.circular.assemble as assemble
    from gbdraw.render.drawers.circular.annotations import _ObstacleIndex, _cost

    calls: list = []
    original = assemble.circular_annotation_labels

    def record_call(layout, **kwargs):
        labels = original(layout, **kwargs)
        calls.append((layout.set_id, kwargs["obstacles"], labels))
        return labels

    monkeypatch.setattr(assemble, "circular_annotation_labels", record_call)
    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    record.annotations["topology"] = "circular"
    build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=AnnotationOptions(sets=(
                AnnotationSet("a", (RegionAnnotation("r0", CoordinateSpan(None, 2000, 3000), label="An earlier region"),)),
                AnnotationSet("b", (RegionAnnotation("r1", CoordinateSpan(None, 7000, 8000), label="A later region"),)),
            )),
            config_overrides={"labels.circular.scope": "none"},
            tracks=CircularRequestTrackOptions(
                circular_track_slots=("features:features", "a:annotations@set_id=a", "b:annotations@set_id=b")
            ),
        ),
    )

    first = next(call for call in calls if call[0] == "a")
    later = next(call for call in calls if call[0] == "b")
    (earlier,) = first[2].drawn
    assert len(earlier.parts) > 1
    # The slot hand-off gives the later slot the earlier curved label as one shape (F-4).
    assert _ObstacleIndex(first[1], outward=True).conflicts(earlier) == 0
    # Its letters stay drawn over the later label's: what stays ranks before the count (OV-4448).
    assert _ObstacleIndex(later[1], outward=True).conflicts(earlier) == _cost(1, 1)


def test_circular_annotation_labels_of_the_tobacco_gallery_figure_keep_their_label_offset(
    tmp_path, monkeypatch: pytest.MonkeyPatch
) -> None:
    session = read_session_payload(
        Path(__file__).parents[1] / "gbdraw" / "web" / "gallery" / "sessions" / "tobacco-chloroplast.gbdraw"
    )
    session = drawing_view(session)
    drawings: list = []
    original = api_render.write_svg_document

    def capture(drawing):
        drawings.append(drawing)
        return original(drawing)

    monkeypatch.setattr(api_render, "write_svg_document", capture)
    render_embedded_canonical_web_request(
        session["renderRequest"], resources=session["resources"], workspace=tmp_path / "workspace"
    )

    (drawing,) = drawings
    gaps = _circular_label_gaps(drawing)
    assert set(gaps) == {"lsc", "irb", "ssc", "ira"}
    for annotation_id, (side, gap) in gaps.items():
        # The figure's region lines draw their labels inside with label_offset 7.
        assert side == "inside", annotation_id
        assert gap == pytest.approx(7.0, abs=1e-3), annotation_id


def test_circular_annotation_label_clears_the_axis_circle_on_its_way() -> None:
    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    record.features = [SeqFeature(FeatureLocation(100, 900, strand=1), type="CDS")]
    tint = RegionAnnotation("tint", CoordinateSpan(None, 300, 2000), label="rRNA genes", mark="highlight")
    # The automatic highlight covers the feature band, just inside the axis circle.
    drawing = build_circular_diagram(
        record,
        options=CircularDiagramOptions(annotations=AnnotationOptions(sets=(AnnotationSet("regions", (tint,)),))),
    )

    root = ElementTree.fromstring(drawing.tostring())
    axis = next(element for element in root.iter() if element.attrib.get("id") == "Axis")[0]
    axis_outer = float(axis.attrib["r"]) + 0.5 * float(axis.attrib["stroke-width"])
    text = next(
        element for element in root.iter() if element.tag.rsplit("}", 1)[-1] == "text" and _text_of(element) == "rRNA genes"
    )
    (side, mark_gap), = _circular_label_gaps(drawing).values()
    assert side == "outside"
    # The letters keep label_offset beyond the axis paint, so they keep more than that from the tint. A text path
    # carries six significant digits (``:g``), about 1e-3 px at this radius.
    assert _drawn_label(text, root).near - axis_outer == pytest.approx(4.0, abs=1e-3)
    assert mark_gap > 4.0


def _text_of(text) -> str:
    """The characters a ``<text>`` draws, in a ``<textPath>`` or not."""

    return "".join(text.itertext())


def _ink_radii(text, root) -> tuple[float, float]:
    """How near the circle centre and how far from it a drawn label's painted letters come."""

    drawn = _drawn_label(text, root)
    return drawn.near, drawn.far


@pytest.mark.parametrize("side", ["outside", "inside"])
@pytest.mark.parametrize("orientation", ["auto", "tangent", "radial", "horizontal"])
@pytest.mark.parametrize("pinned", [False, True], ids=["auto", "pinned-annotations"])
def test_circular_annotation_labels_keep_label_offset_from_automatic_rings(
    side: str, orientation: str, pinned: bool
) -> None:
    style = RegionAnnotationStyle(label_font_size=14, label_offset=4.0, label_orientation=orientation)
    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    record.features = [SeqFeature(FeatureLocation(100, 900, strand=1), type="CDS")]
    regions = tuple(
        RegionAnnotation(f"r{index}", CoordinateSpan(None, start, start + 900), label=text, mark="bracket", style=style)
        for index, (start, text) in enumerate(((300, "Region gyp"), (3500, "rRNA genes"), (6500, "Wide region label")))
    )
    radius = ",r=0.8" if side == "inside" and pinned else ",r=1.2" if pinned else ""
    rings_beyond = (f"gc:dinucleotide_content@side={side}", f"skew:dinucleotide_skew@side={side}")
    annotations = f"regions:annotations@side={side},set_id=regions,w=20px{radius}"
    # Slots are listed from the outermost ring inward, so the GC rings lie on the labels' side.
    slots = (*rings_beyond, annotations) if side == "outside" else (annotations, *rings_beyond)
    drawing = build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
            config_overrides={"labels.circular.scope": "none"},
            tracks=CircularRequestTrackOptions(circular_track_slots=("features:features", *slots)),
        ),
    )

    geometry = drawing._gbdraw_track_slot_geometry["records"][0]
    rings = {
        slot["slotId"]: (
            float(slot["radiusFactor"]) * float(geometry["axisRadiusPx"]) - 0.5 * float(slot["widthPx"]),
            float(slot["radiusFactor"]) * float(geometry["axisRadiusPx"]) + 0.5 * float(slot["widthPx"]),
        )
        for slot in geometry["slots"]
        if slot["slotId"] in {"gc", "skew"}
    }
    root = ElementTree.fromstring(drawing.tostring())
    texts = [element for element in root.iter() if element.tag.rsplit("}", 1)[-1] == "text" and _text_of(element) in {
        region.label for region in regions
    }]
    assert len(texts) == len(regions)
    for text in texts:
        near, far = _ink_radii(text, root)
        for slot_id, (inner, outer) in rings.items():
            # The automatic rings keep out of the labels' room: label_offset beyond the letters (OV-1192); a curved
            # label's text path carries six significant digits.
            gap = max(inner - far, near - outer)
            assert gap >= 4.0 - 1e-3, (_text_of(text), slot_id, gap)


def _feature_label_corners(text) -> list[tuple[float, float]]:
    """The four corners of a drawn (horizontal) feature label's painted letters."""

    family = text.attrib["font-family"].split(",")[0].strip("'\" ")
    size = float(text.attrib["font-size"])
    ink = text_ink(text.text or "", family)
    metrics = get_font_vertical_metrics(family)
    assert ink is not None and metrics is not None
    shift = dominant_baseline_shift_em(text.attrib.get("dominant-baseline", "alphabetic"), metrics)
    assert shift is not None and "transform" not in text.attrib
    x, y = float(text.attrib["x"]), float(text.attrib["y"])
    origin = x - {"start": 0.0, "middle": 0.5, "end": 1.0}[text.attrib.get("text-anchor", "start")] * ink.advance * size
    left, right = origin + ink.left * size, origin + ink.right * size
    top, bottom = y + (shift - ink.top) * size, y + (shift - ink.bottom) * size
    return [(left, top), (right, top), (right, bottom), (left, bottom)]


def _annotation_label_crossings(drawing) -> dict[str, int]:
    """For each annotation label, how many feature leaders and feature labels its painted letters meet."""

    from gbdraw.layout.text_geometry import convex_polygons_intersect, segment_intersects_polygon

    root = ElementTree.fromstring(drawing.tostring())
    groups = {element.attrib.get("id"): element for element in root.iter() if element.tag.endswith("}g")}
    # The plot groups share one frame: the annotation track, the leaders and the feature labels.
    assert len({groups[name].attrib["transform"] for name in ("label_leaders", "label_text")}) == 1
    leaders = [
        ((float(line.attrib["x1"]), float(line.attrib["y1"])), (float(line.attrib["x2"]), float(line.attrib["y2"])))
        for line in groups["label_leaders"]
    ]
    # The letters, not their halos.
    feature_labels = [_feature_label_corners(text) for text in groups["label_text"] if text.tag.endswith("}text")]
    crossings: dict[str, int] = {}
    for element in root.iter():
        label = element.attrib.get("data-gbdraw-annotation-label")
        if not label:
            continue
        (text,) = [child for child in element if child.tag.endswith("}text")]
        parts = _drawn_label(text, root).parts
        crossings[label] = sum(
            any(segment_intersects_polygon(leader, part, touching=False) for part in parts) for leader in leaders
        ) + sum(any(convex_polygons_intersect(part, box) for part in parts) for box in feature_labels)
    return crossings


def _hmmtdna_with_brackets(*regions: tuple[str, int, int]):
    from Bio import SeqIO

    record = SeqIO.read(Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk", "genbank")
    style = RegionAnnotationStyle(label_font_size=14)
    annotations = tuple(
        RegionAnnotation(f"r{index}", CoordinateSpan(None, start, end), label=text, mark="bracket", style=style)
        for index, (text, start, end) in enumerate(regions)
    )
    return build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=AnnotationOptions(sets=(AnnotationSet("regions", annotations),)),
            config_overrides={"labels.circular.scope": "outer"},
        ),
    )


def test_circular_annotation_labels_move_along_their_region_off_feature_leaders() -> None:
    drawing = _hmmtdna_with_brackets(("rRNA genes", 648, 3229), ("ND1 region", 3307, 4262), ("COX block", 5904, 9207))

    # Feature leaders crossed "ND1 region" and "COX block" at their midpoints (OV-1173); each label now moves
    # along its own region to the clear place nearest its midpoint (the Linear rule of OV-845).
    assert _annotation_label_crossings(drawing) == {"rRNA genes": 0, "ND1 region": 0, "COX block": 0}
    root = ElementTree.fromstring(drawing.tostring())
    for element in root.iter():
        label = element.attrib.get("data-gbdraw-annotation-label")
        if label:
            (text,) = [child for child in element if child.tag.endswith("}text")]
            drawn = _drawn_label(text, root)
            # The label's centre stays over its own region.
            angle = math.degrees(math.atan2(drawn.y, drawn.x)) + 90.0
            position = (angle % 360.0) / 360.0 * 16569
            start, end = {"rRNA genes": (648, 3229), "ND1 region": (3307, 4262), "COX block": (5904, 9207)}[label]
            assert start - 1 <= position <= end + 1, label


def _feature_label_drawings(root) -> list[tuple[str, str, tuple[tuple[float, float], ...]]]:
    """What the label style draws with each feature label's letters, in the frame of the annotation labels: its
    white box (a rect bound to the label) and its underline (a horizontal line bound to it, with its stroke and
    caps)."""

    (text_layer,) = [element for element in root.iter() if element.attrib.get("id") == "label_text"]
    drawn = []
    for element in text_layer:
        feature = element.attrib.get("data-label-feature-id")
        if feature and element.tag.endswith("}rect"):
            assert "transform" not in element.attrib
            x, y, w, h = (float(element.attrib[key]) for key in ("x", "y", "width", "height"))
            drawn.append(("box", feature, ((x, y), (x + w, y), (x + w, y + h), (x, y + h))))
        elif feature and element.tag.endswith("}line") and element.attrib["y1"] == element.attrib["y2"]:
            x1, x2, y = float(element.attrib["x1"]), float(element.attrib["x2"]), float(element.attrib["y1"])
            half = 0.5 * float(element.attrib["stroke-width"])
            cap = half if element.attrib.get("stroke-linecap") in ("round", "square") else 0.0
            left, right = min(x1, x2) - cap, max(x1, x2) + cap
            if x1 != x2:
                drawn.append(("underline", feature, ((left, y - half), (right, y - half), (right, y + half), (left, y + half))))
    return drawn


@pytest.mark.parametrize(("line", "protection"), [("under", "box"), ("none", "box"), ("under", "halo"), ("none", "halo")])
def test_circular_annotation_labels_keep_off_what_the_feature_label_style_draws(
    line: str, protection: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """OV-1358: what an annotation label keeps off is everything drawn for a feature label, its letters and, by
    its style, its underline and its white box (the Linear rule, OV-1357): each drawn underline and box is one of
    the obstacle parts (a halo adds none)."""

    from Bio import SeqIO

    import gbdraw.diagrams.circular.assemble as circular_assemble

    seen = []
    original = circular_assemble._feature_label_obstacles

    def spy(*args):
        seen.append(original(*args))
        return seen[-1]

    monkeypatch.setattr(circular_assemble, "_feature_label_obstacles", spy)
    record = SeqIO.read(Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk", "genbank")
    region = RegionAnnotation("r0", CoordinateSpan(None, 8900, 9800), label="Control region", mark="bracket")
    drawing = build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=AnnotationOptions(sets=(AnnotationSet("regions", (region,)),)),
            config_overrides={
                "labels.circular.scope": "outer", "labels.circular.line": line, "labels.circular.protection": protection,
            },
        ),
    )
    drawn = _feature_label_drawings(ElementTree.fromstring(drawing.tostring()))
    expected = ({"box"} if protection == "box" else set()) | ({"underline"} if line == "under" else set())
    assert {kind for kind, _feature, _polygon in drawn} == expected
    # The feature labels as drawn: the last obstacles, after any made way for the region label (CIR-RGN-YIELD).
    obstacles = seen[-1]
    parts = [part for label in obstacles.labels for part in label.parts]
    for kind, feature, polygon in drawn:
        assert any(
            len(part) == 4 and all(math.dist(a, b) < 1e-6 for a, b in zip(sorted(part), sorted(polygon))) for part in parts
        ), (kind, feature)


def test_circular_annotation_label_without_a_clear_place_takes_the_fewest_conflicts() -> None:
    from gbdraw.annotations import LabelExtent, LabelSizing, annotation_track_params_from_mapping, layout_annotation_track, resolve_annotations
    from gbdraw.layout.text_geometry import convex_polygons_intersect
    from gbdraw.layout.text_geometry import grown_convex_polygon
    from gbdraw.render.drawers.circular.annotations import CircularLabelObstacles, CircularObstacleLabel, circular_annotation_labels

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    region = RegionAnnotation("r0", CoordinateSpan(None, 2000, 3000), label="Region", mark="bracket")
    bundle = resolve_annotations((AnnotationSet("s", (region,)),), [record], mode="circular")
    params = annotation_track_params_from_mapping({"set_id": "s"})
    track = layout_annotation_track(
        "s", "s", bundle.annotations, record_lengths={0: 10000}, params=params,
        labels=LabelSizing(reach=_half_stroke_reach, font_size=10.0, extent=lambda *_: LabelExtent(0.0, 0.0, 10.0, drawn=True)), join_origin=True,
    )

    def labels(*polygons):
        return circular_annotation_labels(
            track,
            record_index=0,
            record_length=10000,
            inner_radius_px=300.0,
            outer_radius_px=320.0,
            side="outside",
            font_family="Liberation Sans",
            params=params,
            obstacles=CircularLabelObstacles(labels=tuple(CircularObstacleLabel((polygon,)) for polygon in polygons), clearance=3.0)
            if polygons
            else None,
        ).drawn

    (default,) = labels()
    everywhere = ((-1000.0, -1000.0), (1000.0, -1000.0), (1000.0, 1000.0), (-1000.0, 1000.0))
    # Nothing is clear anywhere: the label stays at its midpoint, drawn.
    assert labels(everywhere) == (default,)
    # One more obstacle on the midpoint: the label moves to the nearest place with one conflict, over its region.
    box = default.ink_bounds
    on_midpoint = ((box.min_x, box.min_y), (box.max_x, box.min_y), (box.max_x, box.max_y), (box.min_x, box.max_y))
    (moved,) = labels(everywhere, on_midpoint)
    assert (moved.x, moved.y) != (default.x, default.y)
    assert not any(convex_polygons_intersect(part, on_midpoint) for part in moved.parts)
    position = (math.degrees(math.atan2(moved.y, moved.x)) + 90.0) % 360.0 / 360.0 * 10000
    assert 2000 <= position <= 3000
    # The nearest such place, sampled every pixel of arc: the letters keep the clearance and less than a pixel more.
    assert not any(convex_polygons_intersect(grown_convex_polygon(part, 3.0), on_midpoint) for part in moved.parts)
    assert any(convex_polygons_intersect(grown_convex_polygon(part, 4.0), on_midpoint) for part in moved.parts)



def _draw_region_overlay(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    length: int,
    regions: tuple[tuple[int, int, str, str], ...],
    args: tuple[str, ...],
    slots: tuple[str, ...] = ("features:features",),
    overlay: str = "",
) -> Path:
    """Draw with ``gbdraw circular`` a record of ``length`` bp without features, with the track ``slots`` (outermost
    first), ``regions`` (start, end, mark, label) as an overlay on the features slot after them (more slot options in
    ``overlay``), and the other options ``args``; the SVG drawn."""

    import sys

    from gbdraw import cli

    record = SeqRecord(Seq(("ACGT" * (length // 4 + 1))[:length]), id="r1", name="r1")
    record.annotations.update(molecule_type="DNA", topology="circular")
    gbk = tmp_path / "r1.gb"
    SeqIO.write(record, gbk, "genbank")
    table = tmp_path / "regions.tsv"
    table.write_text(
        "set_id\tid\trecord\tstart\tend\twraps_origin\tmark\tlabel\n"
        + "".join(
            f"regions\tregion{number}\tr1\t{start}\t{end}\t{'true' if start > end else 'false'}\t{mark}\t{label}\n"
            for number, (start, end, mark, label) in enumerate(regions, start=1)
        )
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "gbdraw", "circular", "--gbk", str(gbk), "-o", str(tmp_path / "figure"), "-f", "svg",
            "--labels", "none", "--no-gc", "--no-skew", "--hide_definition", "--annotation_table", str(table),
            *(arg for slot in slots for arg in ("--circular_track_slot", slot)),
            "--circular_track_slot", "regions:annotations@set_id=regions,side=overlay,anchor_slot=features,layer=foreground,z=1" + overlay,
            *args,
        ],
    )
    cli.main()
    return tmp_path / "figure.svg"


def _region_label_overlap_warnings(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    length: int,
    regions: tuple[tuple[int, int, str, str], ...],
) -> list[str]:
    """The region label overlap warnings ``gbdraw circular`` prints for a record of ``length`` bp without features
    drawn with ``regions`` (start, end, mark, label) as an overlay on the features slot."""

    capsys.readouterr()
    _draw_region_overlay(
        tmp_path, monkeypatch, length, regions,
        ("--track_type", "tuckin", "--hide_scale", "--circular_track_axis_index", "1"),
    )
    return [line for line in capsys.readouterr().err.splitlines() if "region label overlap" in line]


def test_circular_region_label_moves_an_earlier_label_it_cannot_clear(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """OV-4108: "oper" (a region across the origin, placed first) stood at its midpoint and "terC", whose region is
    too short to move along, was drawn over it. The earlier label moves along its own region, the later one an
    obstacle: both are drawn clear and nothing warns."""

    regions = ((3727, 68, "line", "oper"), (3742, 3747, "line", "terC"))
    assert _region_label_overlap_warnings(tmp_path, monkeypatch, capsys, 3762, regions) == []
    svg = ElementTree.parse(tmp_path / "figure.svg").getroot()
    drawn = ["".join(text.itertext()) for text in svg.iter("{http://www.w3.org/2000/svg}text")]
    assert drawn.count("oper") == drawn.count("terC") == 1


def _draw_alternating_bands(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, numbers: Iterable[int]) -> Path:
    """Draw with ``gbdraw circular`` HmmtDNA with its feature labels outside and, for each of ``numbers``, a band
    "region <i>" from bp 100 + 120 i, 600 bp long for an even i and 4 bp for an odd one, as an overlay on the
    features; the SVG drawn."""

    from gbdraw import cli

    table = tmp_path / "regions.tsv"
    table.write_text(
        "set_id\tid\trecord\tstart\tend\twraps_origin\tmark\tlabel\n"
        + "".join(
            f"regions\tregion{i}\tNC_012920.1\t{100 + 120 * i}\t{100 + 120 * i + (600 if i % 2 == 0 else 4)}\tfalse\tband\tregion {i}\n"
            for i in numbers
        )
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "gbdraw", "circular", "--gbk", str(Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"),
            "-o", str(tmp_path / "figure"), "-f", "svg", "--labels", "out", "--annotation_table", str(table),
            "--circular_track_slot", "features:features",
            "--circular_track_slot", "regions:annotations@set_id=regions,side=overlay,anchor_slot=features,layer=foreground,z=1",
        ],
    )
    cli.main()
    return tmp_path / "figure.svg"


def test_circular_region_label_cleared_off_a_mark_never_overlaps_a_label_placed_after_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Bands of 600 bp and of 4 bp alternate on HmmtDNA with its feature labels outside. "region 12", moved along its
    band off a feature label, was cleared off the 4 bp marks it then stood on, two rows out, onto the row where the
    label of "region 17" (a 4 bp band, placed after it, with nowhere to move) stands: 4 overlaps were drawn where 2
    are drawn without clearing. Clearing a mark is never bought with a label overlap: the 2 overlaps."""

    capsys.readouterr()
    _draw_alternating_bands(tmp_path, monkeypatch, (8, 9, 11, 12, 13, 14, 15, 16, 17))
    (message,) = [line for line in capsys.readouterr().err.splitlines() if "region label overlap" in line]
    assert "(2 region label overlaps)" in message


def test_circular_region_label_that_no_place_clears_is_drawn_and_warned(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """OV-3008: a label too long to clear "terC" anywhere along its own region stays drawn over it, and the label
    fit warning counts the one overlap."""

    regions = ((3727, 68, "line", "operon terC region"), (3742, 3747, "line", "terC"))
    (message,) = _region_label_overlap_warnings(tmp_path, monkeypatch, capsys, 3762, regions)
    assert "(1 region label overlap)" in message


def test_circular_region_label_moves_an_earlier_label_off_a_later_labels_backing() -> None:
    """A later label whose letters meet only a feature label's leader is drawn in front of it on a backing; an
    earlier label whose letters stand within that backing's padding kept it off, so the later label counted the
    leader as an overlap though no letters met (the drawn letters crossed by the line). The later label marks one
    base, so it has no place where it is backed (a later label with one takes it, OV-4448): the earlier
    label moves along its own region clear of the backing, and the later one is drawn on it: nothing overlaps."""

    from gbdraw.annotations import LabelExtent, LabelSizing, annotation_track_params_from_mapping, layout_annotation_track, resolve_annotations
    from gbdraw.render.drawers.circular.annotations import (
        CircularLabelObstacles,
        CircularObstacleLabel,
        LeaderSegment,
        circular_annotation_labels,
    )

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    regions = (
        RegionAnnotation("a", CoordinateSpan(None, 3060, 3640), label="Region A"),
        RegionAnnotation("b", CoordinateSpan(None, 3652, 3652), label="Region B"),
    )
    bundle = resolve_annotations((AnnotationSet("s", regions),), [record], mode="circular")
    params = annotation_track_params_from_mapping({"set_id": "s"})
    track = layout_annotation_track(
        "s", "s", bundle.annotations, record_lengths={0: 10000}, params=params,
        labels=LabelSizing(reach=_half_stroke_reach, font_size=10.0, extent=lambda *_: LabelExtent(0.0, 0.0, 10.0, drawn=True)), join_origin=True,
    )

    def placed(obstacles):
        return circular_annotation_labels(
            track, record_index=0, record_length=10000, inner_radius_px=200.0, outer_radius_px=210.0,
            side="outside", font_family="Liberation Sans", params=params, obstacles=obstacles,
        )

    alone_a, alone_b = placed(CircularLabelObstacles(clearance=2.0)).drawn
    (_a_start, a_end), (b_start, b_end) = _turns_of_label(alone_a), _turns_of_label(alone_b)
    near = alone_b.ink_radii[0]
    # The letters stand apart, closer than a backing's padding.
    assert 0.0 < (b_start - a_end) * near < 2.0
    middle = 0.5 * (b_start + b_end)
    leader = LeaderSegment(
        (math.cos(middle) * (near - 5.0), math.sin(middle) * (near - 5.0)),
        (math.cos(middle) * (near + 20.0), math.sin(middle) * (near + 20.0)),
        0.5,
    )
    labels = placed(CircularLabelObstacles((CircularObstacleLabel((), (leader,), feature=True),), clearance=2.0))

    label_a, label_b = labels.drawn
    assert [label.annotation_id for label in labels.drawn] == ["a", "b"]
    assert labels.overlaps == 0
    assert label_b.backing
    assert _turns_of_label(label_a)[1] < a_end


def _region_overlay_svg(svg: Path) -> tuple[ElementTree.Element, dict[str, ElementTree.Element]]:
    """A drawn figure's root and its annotation items by annotation id."""

    root = ElementTree.parse(svg).getroot()
    return root, {group.attrib["data-gbdraw-annotation-id"]: group for group in root.iter() if "data-gbdraw-annotation-id" in group.attrib}


def _turns_of_label(label: _DrawnLabel) -> tuple[float, float]:
    """The angles (radians, clockwise from 3 o'clock) a drawn label's letters span, around its middle."""

    middle = math.atan2(label.y, label.x)
    turns = [
        (math.atan2(y, x) - middle + math.pi) % (2.0 * math.pi) - math.pi for part in label.parts for x, y in part
    ]
    return middle + min(turns), middle + max(turns)


def test_circular_region_label_keeps_off_the_mark_of_a_region_it_stands_over(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """OV-4109: "o" labels a short line inside the span of a band on the next lane. The features lane and the axis
    circle push its letters outward past them, where they stood on the band's outline. The letters keep
    ``label_offset`` (4 px) beyond the band's paint, as they keep it beyond the rings."""

    regions = ((38422, 82775, "line", ""), (85908, 87518, "line", "o"), (75503, 94103, "band", ""))
    svg = _draw_region_overlay(
        tmp_path, monkeypatch, 120896, regions,
        ("--track_type", "tuckin", "--hide_scale", "--circular_track_axis_index", "0"),
    )

    root, items = _region_overlay_svg(svg)
    (text,) = [element for element in items["region2"] if element.tag.rsplit("}", 1)[-1] == "text"]
    label = _drawn_label(text, root)
    inner, outer = _mark_radii(items["region3"])
    assert max(inner - label.far, label.near - outer) >= 4.0 - 1e-3


def test_circular_region_label_pushed_past_a_ring_stays_out_of_a_band_outline(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """In an overlay 60 px wide the band on the next lane is wider than "o" and its gaps. The axis circle
    pushes "o" past it, into the band's unfilled outline, where it touched neither edge and read as the band's label.
    A band's whole area is an obstacle, as its paint: the letters keep ``label_offset`` (4 px) beyond it."""

    regions = ((38422, 82775, "line", ""), (85908, 87518, "line", "o"), (75503, 94103, "band", ""))
    svg = _draw_region_overlay(
        tmp_path, monkeypatch, 120896, regions,
        ("--track_type", "tuckin", "--hide_scale", "--circular_track_axis_index", "0"),
        slots=("features:features",),
        overlay=",w=60px",
    )

    root, items = _region_overlay_svg(svg)
    (text,) = [element for element in items["region2"] if element.tag.rsplit("}", 1)[-1] == "text"]
    label = _drawn_label(text, root)
    inner, outer = _mark_radii(items["region3"])
    assert max(inner - label.far, label.near - outer) >= 4.0 - 1e-3


def test_circular_region_labels_in_a_wide_overlay_keep_the_ticks_off(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """R-T: an overlay drawn wider than the features lane it is anchored to holds its labels past the axis circle
    but inside its own band. The ticks row outside the axis stood under the letters of the label at the origin and
    of "repeat cluster IS": the features slot reserved no room for letters that end inside the overlay's band. The
    ticks keep ``label_offset`` (4 px) beyond every region label's letters."""

    regions = (
        (21879, 95937, "highlight", ""),
        (16406, 63652, "line", "IS"),
        (119892, 250, "line", "a oriC cluster operon cluster prophage"),
        (3938, 78688, "highlight", "repeat cluster IS"),
    )
    svg = _draw_region_overlay(
        tmp_path, monkeypatch, 119922, regions,
        ("--track_type", "spreadout", "--circular_track_axis_index", "1"),
        slots=("ticks:ticks", "features:features"),
    )

    root, items = _region_overlay_svg(svg)
    slots = {group.attrib["data-gbdraw-slot-id"]: group for group in root.iter() if "data-gbdraw-slot-id" in group.attrib}
    # The ticks and the regions are drawn around the same centre.
    assert slots["ticks"].attrib["transform"] == slots["regions"].attrib["transform"]
    ticks = [
        [(float(x), float(y)) for x, y in _PAIR.findall(element.attrib["d"])]
        for element in slots["ticks"]
        if element.tag.rsplit("}", 1)[-1] == "path" and " L" in element.attrib["d"] and element.attrib.get("stroke")
    ]
    assert ticks
    labels = [
        _drawn_label(element, root)
        for item in items.values()
        for element in item
        if element.tag.rsplit("}", 1)[-1] == "text"
    ]
    assert len(labels) == 3
    met = 0
    for label in labels:
        low, high = _turns_of_label(label)
        for points in ticks:
            radii = [math.hypot(x, y) for x, y in points]
            turn = math.atan2(sum(y for _x, y in points), sum(x for x, _y in points))
            # The tick is 2 px wide: half of it reaches past its line on each side.
            half = 1.0 / min(radii)
            if (turn - low + half) % (2.0 * math.pi) <= high - low + 2.0 * half:
                met += 1
                assert max(min(radii) - label.far, label.near - max(radii)) >= 4.0 - 1e-3
    # The label at the origin stands over the first tick.
    assert met >= 1


def test_circular_region_label_over_a_feature_label_and_its_leader_counts_one_overlap() -> None:
    """OV-3016: a feature label and its leader line are one obstacle, as in Linear (one owner per label): a region
    label whose letters meet both counts one overlap, and two labels met count two."""

    from gbdraw.annotations import LabelExtent, LabelSizing, annotation_track_params_from_mapping, layout_annotation_track, resolve_annotations
    from gbdraw.render.drawers.circular.annotations import (
        CircularLabelObstacles,
        CircularObstacleLabel,
        LeaderSegment,
        circular_annotation_labels,
    )

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    region = RegionAnnotation("r0", CoordinateSpan(None, 2000, 3000), label="Region", mark="bracket")
    bundle = resolve_annotations((AnnotationSet("s", (region,)),), [record], mode="circular")
    params = annotation_track_params_from_mapping({"set_id": "s"})
    track = layout_annotation_track(
        "s", "s", bundle.annotations, record_lengths={0: 10000}, params=params,
        labels=LabelSizing(reach=_half_stroke_reach, font_size=10.0, extent=lambda *_: LabelExtent(0.0, 0.0, 10.0, drawn=True)), join_origin=True,
    )
    # A label and a leader over the whole circle (a line every 2 px): no place along the region is clear of either.
    everywhere = ((-1000.0, -1000.0), (1000.0, -1000.0), (1000.0, 1000.0), (-1000.0, 1000.0))
    leader = tuple(LeaderSegment((-1000.0, float(y)), (1000.0, float(y)), 0.5) for y in range(-400, 401, 2))

    def overlaps(*labels: CircularObstacleLabel) -> int:
        return circular_annotation_labels(
            track, record_index=0, record_length=10000, inner_radius_px=300.0, outer_radius_px=320.0,
            side="outside", font_family="Liberation Sans", params=params,
            obstacles=CircularLabelObstacles(labels=labels, clearance=3.0),
        ).overlaps

    assert overlaps(CircularObstacleLabel((everywhere,), leader)) == 1
    assert overlaps(CircularObstacleLabel((everywhere,)), CircularObstacleLabel((), leader)) == 2

    # The placer's cost still weighs a place over a label's letters and its leader above one over its leader alone,
    # so a region label keeps off feature label letters where it can (figures unchanged).
    from gbdraw.render.drawers.circular.annotations import _ObstacleIndex, _cost

    feature = CircularObstacleLabel(
        (((5.0, 5.0), (20.0, 5.0), (20.0, 8.0), (5.0, 8.0)),), (LeaderSegment((12.0, 8.0), (12.0, 30.0), 0.5),), feature=True
    )
    index = _ObstacleIndex(CircularLabelObstacles(labels=(feature,), clearance=0.0), outward=True)
    over_both = _straight_region_label(8.0, 0.0, 15.0, 20.0)
    over_leader = _straight_region_label(8.0, 15.0, 15.0, 20.0)
    assert (index.conflicts(over_both), len(index.overlaps(over_both).met)) == (_cost(0, 2), 1)
    assert (index.conflicts(over_leader), len(index.overlaps(over_leader).met)) == (_cost(0, 1), 1)


def _straight_region_label(x0: float, y0: float, x1: float, y1: float):
    """A 10 px straight region label whose letters fill the box (x0, y0)-(x1, y1) outside its mark, 2 px off it; its
    backing reaches 1.8 px beyond the letters."""

    from gbdraw.render.drawers.circular.annotations import CircularAnnotationLabel

    corners = ((x0, y0), (x1, y0), (x1, y1), (x0, y1))
    radii = [math.hypot(x, y) for x, y in corners]
    return CircularAnnotationLabel(
        "r0", (), (x0 + x1) / 2.0, (y0 + y1) / 2.0, 0.0, 10.0, "#000000", (corners,), (min(radii), max(radii)), 2.0, y1 - y0
    )


def test_circular_region_label_place_where_it_is_backed_ranks_before_one_where_its_backing_is_refused() -> None:
    """OV-4448, CIR-RGN-FRONT: the placer's cost counted every leader segment a region label's letters meet, those
    its backing would hide included, so a place over one leader line with a feature label's letters within the
    backing (drawn unbacked over the leader and warned) ranked before a place over three leader lines only (drawn
    backed in front of them, clean). A place where the drawer refuses the backing ranks after one where it backs the
    label."""

    from gbdraw.layout.text_geometry import convex_polygons_intersect
    from gbdraw.render.drawers.circular.annotations import (
        CircularLabelObstacles,
        CircularObstacleLabel,
        LeaderSegment,
        _backed,
        _ObstacleIndex,
    )

    def feature(letters, *xs: float, y0: float, y1: float) -> CircularObstacleLabel:
        return CircularObstacleLabel(letters, tuple(LeaderSegment((x, y0), (x, y1), 0.5) for x in xs), feature=True)

    # Place A: a leader through the letters and a feature label's letters 1 px beyond them, within the backing.
    at_a = _straight_region_label(290.0, 100.0, 310.0, 107.0)
    beside_a = ((295.0, 108.0), (305.0, 108.0), (305.0, 110.0), (295.0, 110.0))
    # Place B: three leaders through the letters, their labels' letters far off.
    at_b = _straight_region_label(290.0, 200.0, 310.0, 207.0)
    far_off = ((600.0, 600.0), (610.0, 600.0), (610.0, 605.0), (600.0, 605.0))
    index = _ObstacleIndex(
        CircularLabelObstacles(
            labels=(
                feature((beside_a,), 300.0, y0=95.0, y1=108.0),
                feature((far_off,), 295.0, y0=190.0, y1=215.0),
                feature((far_off,), 300.0, y0=190.0, y1=215.0),
                feature((far_off,), 305.0, y0=190.0, y1=215.0),
            ),
            clearance=0.0,
        ),
        outward=True,
    )
    # Only leader lines run behind both labels' letters; the drawer refuses A's backing (it covers the feature
    # letters) and backs B.
    assert index.overlaps(at_a).only_leaders and index.overlaps(at_b).only_leaders
    assert any(convex_polygons_intersect(part, beside_a) for part in _backed(at_a, outward=True).backing)
    assert not any(convex_polygons_intersect(part, far_off) for part in _backed(at_b, outward=True).backing)
    assert index.conflicts(at_b) < index.conflicts(at_a)


def test_circular_region_label_place_over_one_label_ranks_after_a_backed_place_over_leader_lines_only() -> None:
    """OV-4448, CIR-RGN-FRONT: the placer ranks a place by what stays drawn over the letters first: the parts of
    labels that do not make way for them (all but feature labels), and leader lines behind letters the drawer does
    not back; then by the count of labels and leader segments met. A place whose letters meet one region label's
    letters ranks after one over two leader lines the label is backed in front of (it ranked before it while every
    leader segment weighed as much as a label), and a place that meets nothing ranks before both."""

    from gbdraw.render.drawers.circular.annotations import (
        CircularLabelObstacles,
        CircularObstacleLabel,
        LeaderSegment,
        _ObstacleIndex,
    )

    far_off = ((600.0, 600.0), (610.0, 600.0), (610.0, 605.0), (600.0, 605.0))
    over_letters = _straight_region_label(290.0, 100.0, 310.0, 107.0)
    over_leaders = _straight_region_label(290.0, 200.0, 310.0, 207.0)
    clear = _straight_region_label(290.0, 300.0, 310.0, 307.0)
    index = _ObstacleIndex(
        CircularLabelObstacles(
            labels=(
                CircularObstacleLabel((((295.0, 104.0), (305.0, 104.0), (305.0, 110.0), (295.0, 110.0)),)),
                *(
                    CircularObstacleLabel((far_off,), (LeaderSegment((x, 190.0), (x, 215.0), 0.5),), feature=True)
                    for x in (295.0, 305.0)
                ),
            ),
            clearance=0.0,
        ),
        outward=True,
    )
    assert index.overlaps(over_letters).region_letters and index.overlaps(over_leaders).only_leaders
    assert index.conflicts(clear) < index.conflicts(over_leaders) < index.conflicts(over_letters)


def test_circular_region_label_drawn_unbacked_over_one_leader_ranks_before_a_place_over_two_labels() -> None:
    """OV-4448, CIR-RGN-FRONT: a place where the drawer refuses a region label's backing ranked after every place
    where it would not, even one whose letters meet other labels' letters (an earlier track's region labels, which
    nothing makes way for). A 20 px label whose default place has one feature leader through its letters, that
    feature label's letters 3.3 px beyond them (within the backing), moved to a place over the letters of two
    other labels. One leader line crossing unbacked letters is one visible overlap, two labels' letters are two:
    the label stays at its default place, unbacked over the leader."""

    from gbdraw.annotations import LabelExtent, LabelSizing, annotation_track_params_from_mapping, layout_annotation_track, resolve_annotations
    from gbdraw.layout.text_geometry import annular_sector_parts, convex_polygons_intersect
    from gbdraw.render.drawers.circular.annotations import (
        CircularLabelObstacles,
        CircularObstacleLabel,
        LeaderSegment,
        _backed,
        circular_annotation_labels,
    )

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    region = RegionAnnotation("r0", CoordinateSpan(None, 2000, 3000), label="Region", mark="bracket")
    bundle = resolve_annotations((AnnotationSet("s", (region,)),), [record], mode="circular")
    params = annotation_track_params_from_mapping({"set_id": "s"})
    track = layout_annotation_track(
        "s", "s", bundle.annotations, record_lengths={0: 10000}, params=params,
        labels=LabelSizing(reach=_half_stroke_reach, font_size=20.0, extent=lambda *_: LabelExtent(0.0, 0.0, 20.0, drawn=True)), join_origin=True,
    )

    def labels(obstacles: CircularLabelObstacles | None):
        return circular_annotation_labels(
            track, record_index=0, record_length=10000, inner_radius_px=300.0, outer_radius_px=320.0,
            side="outside", font_family="Liberation Sans", params=params, obstacles=obstacles,
        )

    (default,) = labels(None).drawn
    middle = math.atan2(default.y, default.x)
    turns = [(math.atan2(y, x) - middle + math.pi) % (2.0 * math.pi) - math.pi for part in default.parts for x, y in part]
    low, high = middle + min(turns), middle + max(turns)
    near, far = default.ink_radii
    # The feature label: tiny letters 3.3 px beyond the letters' far side at their middle, its leader radial
    # through the letters.
    fx, fy = (far + 3.3) * math.cos(middle), (far + 3.3) * math.sin(middle)
    feature_letters = ((fx - 0.05, fy - 0.05), (fx + 0.05, fy - 0.05), (fx + 0.05, fy + 0.05), (fx - 0.05, fy + 0.05))
    leader = LeaderSegment(((near - 20.0) * math.cos(middle), (near - 20.0) * math.sin(middle)), (fx, fy), 0.5)
    assert not any(convex_polygons_intersect(part, feature_letters) for part in default.parts)
    assert any(convex_polygons_intersect(part, feature_letters) for part in _backed(default, outward=True).backing)

    # Two other labels' letters over every other place: from just past the default place's spacing to beyond the
    # region, on both sides.
    def wall(start: float, end: float):
        return tuple(
            tuple(part)
            for part in annular_sector_parts(
                near - 10.0, far + 10.0, math.degrees((start + end) / 2.0), math.degrees((end - start) / 2.0)
            )
        )

    walls = (*wall(high + 0.0115, high + 1.2), *wall(low - 1.2, low - 0.0115))
    placed = labels(
        CircularLabelObstacles(
            labels=(
                CircularObstacleLabel((feature_letters,), (leader,), feature=True),
                CircularObstacleLabel(walls),
                CircularObstacleLabel(walls),
            ),
            clearance=3.0,
        )
    )
    (label,) = placed.drawn
    assert (label.x, label.y) == (default.x, default.y)
    assert not label.backed
    assert placed.overlapped["r0"] == frozenset({0})


def test_circular_region_label_place_over_a_label_and_leader_lines_ranks_after_one_over_two_labels() -> None:
    """OV-4448, CIR-RGN-FRONT: where a region label's letters meet another region label's letters, the drawer does
    not back it, so the leader lines behind its letters stay drawn over them as the other label's letters do. The
    placer counted them as staying only where the backing was refused: a place over one region label's letters and
    three leader lines (four overlaps warned) ranked before a place over two region labels' letters (two warned)."""

    from gbdraw.render.drawers.circular.annotations import (
        CircularLabelObstacles,
        CircularObstacleLabel,
        LeaderSegment,
        _cost,
        _ObstacleIndex,
    )

    def box(x0: float, y0: float, x1: float, y1: float):
        return ((x0, y0), (x1, y0), (x1, y1), (x0, y1))

    far_off = box(600.0, 600.0, 610.0, 605.0)
    over_label_and_leaders = _straight_region_label(290.0, 100.0, 310.0, 107.0)
    over_two_labels = _straight_region_label(290.0, 200.0, 310.0, 207.0)
    index = _ObstacleIndex(
        CircularLabelObstacles(
            labels=(
                CircularObstacleLabel((box(295.0, 104.0, 305.0, 110.0),)),
                *(
                    CircularObstacleLabel((far_off,), (LeaderSegment((x, 90.0), (x, 115.0), 0.5),), feature=True)
                    for x in (293.0, 300.0, 307.0)
                ),
                CircularObstacleLabel((box(292.0, 204.0, 299.0, 210.0),)),
                CircularObstacleLabel((box(301.0, 204.0, 308.0, 210.0),)),
            ),
            clearance=0.0,
        ),
        outward=True,
    )
    assert len(index.overlaps(over_label_and_leaders).met) == 4 and len(index.overlaps(over_two_labels).met) == 2
    assert index.conflicts(over_label_and_leaders) == _cost(4, 4)
    assert index.conflicts(over_two_labels) == _cost(2, 2)


@pytest.mark.parametrize("bent", [False, True])
def test_circular_region_label_cost_counts_a_leader_line_staying_over_its_letters_once(bent: bool) -> None:
    """OV-4448, CIR-RGN-FRONT: a leader line drawn over unbacked letters is one overlap, as the warning counts it,
    whether one or both of its segments (anchor to elbow, elbow to label) meet the letters. What stays counted each
    segment, so a place where the backing is refused over one leader bent inside the letters weighed as two labels'
    letters; the segments still count after what stays."""

    from gbdraw.render.drawers.circular.annotations import (
        CircularLabelObstacles,
        CircularObstacleLabel,
        LeaderSegment,
        _cost,
        _ObstacleIndex,
    )

    refused = _straight_region_label(290.0, 200.0, 310.0, 207.0)
    leader = (
        (LeaderSegment((300.0, 190.0), (300.0, 203.0), 0.5), LeaderSegment((300.0, 203.0), (304.0, 215.0), 0.5))
        if bent
        else (LeaderSegment((300.0, 190.0), (300.0, 215.0), 0.5),)
    )
    # The feature label's letters 0.6 px beyond the region label's letters: within its 1.8 px backing.
    beside = ((298.0, 207.6), (302.0, 207.6), (302.0, 208.2), (298.0, 208.2))
    index = _ObstacleIndex(
        CircularLabelObstacles(labels=(CircularObstacleLabel((beside,), leader, feature=True),), clearance=0.0),
        outward=True,
    )
    assert index.backing_kept_off(refused, index.overlaps(refused)) == frozenset({0})
    assert index.conflicts(refused) == _cost(1, len(leader))


def test_circular_region_label_place_whose_backing_a_region_label_refuses_once_feature_labels_make_way_ranks_after_a_backed_place() -> None:
    """OV-4448, CIR-RGN-YIELD, CIR-RGN-FRONT: where a region label's letters meet a feature label's letters, the
    feature labels make way off its letters and its backing, and the drawer then backs it by what is left: a region
    label's letters within the backing (beyond the clearance) stay and refuse it, so the leader line behind the
    letters stays drawn over them. The placer decided before the make-way, where the feature letters keep the label
    unbacked anyway, and counted the leader as made way for: a place over a feature label's letters and one leader
    line (drawn unbacked over the leader, warned) ranked before a place backed over three leader lines (clean)."""

    from gbdraw.render.drawers.circular.annotations import (
        CircularLabelObstacles,
        CircularObstacleLabel,
        LeaderSegment,
        _cost,
        _ObstacleIndex,
    )

    def box(x0: float, y0: float, x1: float, y1: float):
        return ((x0, y0), (x1, y0), (x1, y1), (x0, y1))

    far_off = box(600.0, 600.0, 610.0, 605.0)

    def index(*, feature_letters: bool) -> _ObstacleIndex:
        return _ObstacleIndex(
            CircularLabelObstacles(
                labels=(
                    # Over place A's letters: the feature labels make way off them.
                    *((CircularObstacleLabel((box(305.0, 202.0, 315.0, 205.0),), feature=True),) if feature_letters else ()),
                    CircularObstacleLabel((far_off,), (LeaderSegment((295.0, 190.0), (295.0, 215.0), 0.5),), feature=True),
                    # A region label's letters 0.6 px beyond place A's letters: within its 1.8 px backing only.
                    CircularObstacleLabel((box(298.0, 207.6, 302.0, 208.2),)),
                    # Three leader lines behind place D's letters, nothing within its backing.
                    *(
                        CircularObstacleLabel((far_off,), (LeaderSegment((x, 390.0), (x, 415.0), 0.5),), feature=True)
                        for x in (293.0, 300.0, 307.0)
                    ),
                ),
                clearance=0.0,
            ),
            outward=True,
        )

    at_a = _straight_region_label(290.0, 200.0, 310.0, 207.0)
    at_d = _straight_region_label(290.0, 400.0, 310.0, 407.0)
    before, after = index(feature_letters=True), index(feature_letters=False)
    # Once the feature labels made way, the region label refuses A's backing: drawn unbacked over the leader.
    assert before.overlaps(at_a).feature_letters and not before.overlaps(at_a).region_letters
    assert after.backing_kept_off(at_a, after.overlaps(at_a)) == frozenset({1})
    assert before.leaders_stay(at_a) and after.leaders_stay(at_a)
    assert (before.conflicts(at_a), before.conflicts(at_d)) == (_cost(1, 2), _cost(0, 3))
    assert before.conflicts(at_d) < before.conflicts(at_a)


def test_circular_region_label_curved_letters_outside_their_backing_keep_the_leader_lines_behind_them() -> None:
    """OV-4448, CIR-RGN-FRONT: curved letters and their backing are cut into chords of up to 5 degrees, so with no
    gap to the mark (``label_offset`` 0) a letter part can reach a fraction of a pixel past the backing. A region
    label's letters there keep the label unbacked, and the leader line behind its letters stays drawn over them; the
    placer took a backing that meets nothing for letters that meet nothing and counted the leader as hidden."""

    from gbdraw.layout.text_geometry import annular_sector_parts
    from gbdraw.render.drawers.circular.annotations import (
        CircularAnnotationLabel,
        CircularLabelArc,
        CircularLabelObstacles,
        CircularObstacleLabel,
        LeaderSegment,
        _backing,
        _cost,
        _ObstacleIndex,
    )

    near, far, centre, half = 300.0, 308.0, 37.0, 11.0
    parts = annular_sector_parts(near, far, centre, half)
    label = CircularAnnotationLabel(
        "r0", (), near * math.cos(math.radians(centre)), near * math.sin(math.radians(centre)), 0.0, 10.0, "#000000",
        parts, (near, far), 0.0, far - near,
        arc=CircularLabelArc(radius=near + 2.0, angle=centre, half_span=half + 2.0, flipped=False),
    )
    backing = _backing(label, outward=True).parts

    def inside(point, polygon) -> bool:
        crosses = [
            (x2 - x1) * (point[1] - y1) - (y2 - y1) * (point[0] - x1)
            for (x1, y1), (x2, y2) in zip(polygon, (*polygon[1:], polygon[0]))
        ]
        return all(cross >= 0.0 for cross in crosses) or all(cross <= 0.0 for cross in crosses)

    # The point of the letters' inner chords nearest the centre that no backing part holds.
    outside = [
        point
        for part in parts
        for point in (
            (part[0][0] + step / 200.0 * (part[3][0] - part[0][0]), part[0][1] + step / 200.0 * (part[3][1] - part[0][1]))
            for step in range(201)
        )
        if not any(inside(point, polygon) for polygon in backing)
    ]
    px, py = min(outside, key=lambda point: math.hypot(*point))
    sliver = ((px - 1e-4, py - 1e-4), (px + 1e-4, py - 1e-4), (px + 1e-4, py + 1e-4), (px - 1e-4, py + 1e-4))
    turn = math.radians(centre)
    leader = LeaderSegment((290.0 * math.cos(turn), 290.0 * math.sin(turn)), (320.0 * math.cos(turn), 320.0 * math.sin(turn)), 0.5)
    behind = CircularObstacleLabel((((900.0, 900.0), (910.0, 900.0), (910.0, 905.0), (900.0, 905.0)),), (leader,), feature=True)

    def index_over(letters: CircularObstacleLabel, *, make_way: bool = True) -> _ObstacleIndex:
        return _ObstacleIndex(
            CircularLabelObstacles(labels=(letters, behind), clearance=0.0, feature_labels_make_way=make_way), outward=True
        )

    index = index_over(CircularObstacleLabel((sliver,)))
    assert index.overlaps(label).region_letters and not index._backing_meets(label, None)
    assert index.leaders_stay(label)
    assert index.conflicts(label) == _cost(2, 2)
    # A feature label's letters there stay only where the feature labels cannot make way (CIR-RGN-YIELD).
    feature_letters = CircularObstacleLabel((sliver,), feature=True)
    assert index_over(feature_letters, make_way=False).leaders_stay(label)
    assert not index_over(feature_letters).leaders_stay(label)


def test_circular_region_label_place_over_feature_letters_that_cannot_make_way_ranks_after_one_over_one_label() -> None:
    """OV-4448, CIR-RGN-YIELD: radial and turned feature labels do not make way for a region label
    (``feature_labels_make_way``), so their letters stay drawn over it, it is drawn unbacked, and the leader lines
    behind its letters stay too. The placer took every feature label to make way: a place over two feature labels'
    letters and a leader line ranked before a place over one region label's letters, where dev ranks it after."""

    from gbdraw.labels.circular_repair import feature_labels_can_move
    from gbdraw.render.drawers.circular.annotations import (
        CircularLabelObstacles,
        CircularObstacleLabel,
        LeaderSegment,
        _cost,
        _ObstacleIndex,
    )

    def box(x0: float, y0: float, x1: float, y1: float):
        return ((x0, y0), (x1, y0), (x1, y1), (x0, y1))

    labels = (
        # Two feature labels' letters over place P's letters, and a leader line behind them.
        CircularObstacleLabel((box(292.0, 202.0, 296.0, 205.0),), feature=True),
        CircularObstacleLabel((box(304.0, 202.0, 308.0, 205.0),), feature=True),
        CircularObstacleLabel((box(600.0, 600.0, 610.0, 605.0),), (LeaderSegment((300.0, 190.0), (300.0, 215.0), 0.5),), feature=True),
        # A region label's letters over place R's letters.
        CircularObstacleLabel((box(298.0, 402.0, 302.0, 405.0),)),
    )

    def index(make_way: bool) -> _ObstacleIndex:
        return _ObstacleIndex(
            CircularLabelObstacles(labels=labels, clearance=0.0, feature_labels_make_way=make_way), outward=True
        )

    at_p = _straight_region_label(290.0, 200.0, 310.0, 207.0)
    at_r = _straight_region_label(290.0, 400.0, 310.0, 407.0)
    radial, horizontal = index(False), index(True)
    assert radial.leaders_stay(at_p) and not horizontal.leaders_stay(at_p)
    assert (radial.conflicts(at_p), radial.conflicts(at_r)) == (_cost(3, 3), _cost(1, 1))
    assert (horizontal.conflicts(at_p), horizontal.conflicts(at_r)) == (_cost(0, 3), _cost(1, 1))
    # How much of the letters stays covered reads the same rule: the feature letters that stay cover P's letters.
    assert radial.covered(at_p) > 0.0 and horizontal.covered(at_p) == 0.0
    assert radial.covered(at_p, skip=0) < radial.covered(at_p)
    # The one rule the repair and the obstacles read.
    assert feature_labels_can_move([{"placement": "horizontal"}]) and not feature_labels_can_move(
        [{"placement": "horizontal"}, {"placement": "radial"}]
    )
    assert not feature_labels_can_move([{"placement": "horizontal", "oriented_corners": ((0.0, 0.0),)}])


def _region_label_beside_feature_letters(*, leaders: bool):
    """A 20 px region label placed along its region with a feature label's letters 3.3 px beyond the middle of its
    letters' far side, past the 3 px spacing and within its 3.6 px backing; with ``leaders``, feature leader lines
    everywhere (one every 2 px), so every place along the region meets them. Returns the label at its default place,
    the feature letters and the labels placed among the obstacles."""

    from gbdraw.annotations import LabelExtent, LabelSizing, annotation_track_params_from_mapping, layout_annotation_track, resolve_annotations
    from gbdraw.layout.text_geometry import convex_polygons_intersect
    from gbdraw.render.drawers.circular.annotations import (
        CircularLabelObstacles,
        CircularObstacleLabel,
        _backed,
        circular_annotation_labels,
    )

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    region = RegionAnnotation("r0", CoordinateSpan(None, 2000, 3000), label="Region", mark="bracket")
    bundle = resolve_annotations((AnnotationSet("s", (region,)),), [record], mode="circular")
    params = annotation_track_params_from_mapping({"set_id": "s"})
    track = layout_annotation_track(
        "s", "s", bundle.annotations, record_lengths={0: 10000}, params=params,
        labels=LabelSizing(reach=_half_stroke_reach, font_size=20.0, extent=lambda *_: LabelExtent(0.0, 0.0, 20.0, drawn=True)), join_origin=True,
    )

    def labels(obstacles: CircularLabelObstacles | None):
        return circular_annotation_labels(
            track, record_index=0, record_length=10000, inner_radius_px=300.0, outer_radius_px=320.0,
            side="outside", font_family="Liberation Sans", params=params, obstacles=obstacles,
        )

    (default,) = labels(None).drawn
    letters = default.parts[0]
    edges = list(zip(letters, (*letters[1:], letters[0])))
    (x1, y1), (x2, y2) = max(edges, key=lambda edge: math.hypot(*((a + b) / 2.0 for a, b in zip(*edge))))
    mx, my = (x1 + x2) / 2.0, (y1 + y2) / 2.0
    out = math.hypot(mx, my)
    cx, cy = mx + 3.3 * mx / out, my + 3.3 * my / out
    near = ((cx - 0.05, cy - 0.05), (cx + 0.05, cy - 0.05), (cx + 0.05, cy + 0.05), (cx - 0.05, cy + 0.05))
    assert not any(convex_polygons_intersect(part, near) for part in default.parts)
    assert any(convex_polygons_intersect(part, near) for part in _backed(default, outward=True).backing)
    obstacles = [CircularObstacleLabel((near,), feature=True)]
    if leaders:
        obstacles.append(CircularObstacleLabel((), _leaders_everywhere(), feature=True))
    return default, near, labels(CircularLabelObstacles(labels=tuple(obstacles), clearance=3.0))


def _leaders_everywhere():
    """Feature leader lines across the whole figure, one every 2 px."""

    from gbdraw.render.drawers.circular.annotations import LeaderSegment

    return tuple(LeaderSegment((-1000.0, float(y)), (1000.0, float(y)), 0.5) for y in range(-400, 401, 2))


def test_circular_region_label_placed_along_its_region_keeps_the_room_of_its_backing_where_it_is_backed() -> None:
    """OV-4317, CIR-RGN-FRONT: a region label whose letters meet only leader lines is backed in front of them unless
    its backing, 0.18 em beyond the letters, covers a feature label's letters. Where the backing reaches past the 3 px
    spacing the placer kept (from 17 px up for a straight label), a 20 px label stayed where feature letters stood
    3.3 px from its letters and was drawn unbacked over the leaders. Where the drawer backs the label, the placer keeps
    the room of its backing (``_kept_letters``): the label moves along its region to a place where it is backed."""

    from gbdraw.layout.text_geometry import convex_polygons_intersect

    _default, near, placed = _region_label_beside_feature_letters(leaders=True)
    (label,) = placed.drawn
    assert label.backed
    assert not any(convex_polygons_intersect(part, near) for part in label.backing)
    assert placed.overlaps == 0


def test_circular_feature_labels_that_make_way_for_a_region_label_keep_clear_of_its_backing() -> None:
    """OV-4317, CIR-RGN-YIELD, CIR-RGN-FRONT: the feature labels that make way for a region label kept clear of its
    letters grown by the 3 px spacing only, so on lambda a 20 px "Lysis" over "tail protein" left "head closure Hc1"
    standing within its backing, 0.18 em (3.6 px) beyond its letters: the drawer refused the backing and drew the
    label unbacked over the leader lines. They keep clear of the room the placer gives (``letters``): the letters
    grown by the spacing and the backing, so no label's letters stand within the backing after the make-way."""

    import json

    from gbdraw.annotations import (
        LabelExtent,
        LabelSizing,
        RegionAnnotationStyle,
        annotation_track_params_from_mapping,
        layout_annotation_track,
        resolve_annotations,
    )
    from gbdraw.labels.circular import circular_label_shape
    from gbdraw.labels.circular_leaders import label_ink_box
    from gbdraw.labels.circular_repair import make_way_for_region_labels
    from gbdraw.layout.spatial import Aabb
    from gbdraw.layout.text_geometry import convex_polygons_intersect
    from gbdraw.render.drawers.circular.annotations import (
        CircularLabelObstacles,
        _backed,
        _grown_label_parts,
        circular_annotation_labels,
    )

    data = json.loads((Path(__file__).parent / "test_inputs" / "label_repair" / "o_lambda_f14.json").read_text())
    labels = [{"font_style": "normal", **label} for label in data["labels"]]
    length, definition = int(data["total_length"]), tuple(Aabb(*box) for box in data["definition_text"])
    box = label_ink_box(labels[12], length)
    assert labels[12]["label_text"] == "tail protein" and box is not None
    # A region over the feature label "tail protein", its 20 px label 10 px inside that label's letters.
    x, y = (box.min_x + box.max_x) / 2.0, (box.min_y + box.max_y) / 2.0
    bp = int((math.degrees(math.atan2(y, x)) + 90.0) % 360.0 / 360.0 * length)
    record = SeqRecord(Seq("A" * length), id="r1", name="r1")
    region = RegionAnnotation(
        "r0", CoordinateSpan(None, bp - 100, bp + 100), label="Lysis", mark="bracket",
        style=RegionAnnotationStyle(label_orientation="horizontal"),
    )
    bundle = resolve_annotations((AnnotationSet("s", (region,)),), [record], mode="circular")
    params = annotation_track_params_from_mapping({"set_id": "s"})
    track = layout_annotation_track(
        "s", "s", bundle.annotations, record_lengths={0: length}, params=params,
        labels=LabelSizing(reach=_half_stroke_reach, font_size=20.0, extent=lambda *_: LabelExtent(0.0, 0.0, 20.0, drawn=True)),
        join_origin=True,
    )
    outer = math.hypot(x, y) - 10.0
    placed = circular_annotation_labels(
        track, record_index=0, record_length=length, inner_radius_px=outer - 20.0, outer_radius_px=outer,
        side="outside", font_family="Liberation Sans", params=params, obstacles=CircularLabelObstacles(clearance=3.0),
    )
    (label,) = placed.drawn
    backing = _backed(label, outward=True).backing

    def within_backing(moved: list[dict]) -> list[str]:
        return [
            each["label_text"] for each in moved if not each.get("is_embedded")
            and any(convex_polygons_intersect(a, b) for a in backing for b in circular_label_shape(each, length).parts)
        ]

    # "head closure Hc1" stands within the backing, past the letters' spacing.
    spacing = [part for _box, part in _grown_label_parts(label.parts, 3.0)]
    (hc1,) = (each for each in labels if each["label_text"] == "head closure Hc1")
    assert within_backing([hc1]) and not any(
        convex_polygons_intersect(a, b) for a in spacing for b in circular_label_shape(hc1, length).parts
    )
    made_way = make_way_for_region_labels(
        labels, length, [placed.letters["r0"]], [0], overlapped=(), region_overlaps=lambda *_: (), definition_text=definition
    )
    assert made_way is not None and made_way.cleared == (0,)
    assert within_backing(list(made_way.labels)) == []


def test_circular_region_label_with_no_leaders_behind_it_keeps_the_room_of_its_letters() -> None:
    """OV-4317: a region label with no leader line behind its letters is never backed, so the placer keeps only its
    letters' spacing from feature letters: a 20 px label with feature letters 3.3 px off stays at its default place,
    unbacked, as before."""

    default, _near, placed = _region_label_beside_feature_letters(leaders=False)
    (label,) = placed.drawn
    assert not label.backed
    assert (label.x, label.y, label.parts) == (default.x, default.y, default.parts)
    assert placed.overlaps == 0


def test_circular_region_label_cost_builds_no_backing_past_most_and_asks_the_letters_only_where_the_backing_meets_a_label(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """OV-4317, OV-4448: where the drawer would refuse a region label's backing (feature letters 3.3 px off, within
    it), the leader lines behind its letters stay drawn over them, each counted once (here one label's leader
    segments everywhere), and the place ranks by those first. Where the letters' count is already above ``most``
    (the place cannot be taken), the cost is returned without building the backing, at the many places along a
    region over leader lines; and where the backing meets no label, what the letters overlap (the drawer's rule,
    ``overlaps``) is not measured again."""

    import gbdraw.render.drawers.circular.annotations as drawer
    from gbdraw.render.drawers.circular.annotations import CircularLabelObstacles, CircularObstacleLabel, _ObstacleIndex, _cost

    default, near, _placed = _region_label_beside_feature_letters(leaders=True)
    leaders = CircularObstacleLabel((), _leaders_everywhere(), feature=True)
    letters = _ObstacleIndex(CircularLabelObstacles(labels=(leaders,), clearance=3.0), outward=True).conflicts(default)
    index = _ObstacleIndex(
        CircularLabelObstacles(labels=(CircularObstacleLabel((near,), feature=True), leaders), clearance=3.0), outward=True
    )
    assert index.conflicts(default) == index.conflicts(default, most=letters) == _cost(1, letters)
    built: list[object] = []
    backing = drawer._backing
    monkeypatch.setattr(drawer, "_backing", lambda label, **kwargs: built.append(label) or backing(label, **kwargs))
    assert index.conflicts(default, most=letters - 1) == letters
    assert built == []
    asked: list[object] = []
    overlaps = _ObstacleIndex.overlaps
    monkeypatch.setattr(_ObstacleIndex, "overlaps", lambda self, label, *args: asked.append(label) or overlaps(self, label, *args))
    leaders_only = _ObstacleIndex(CircularLabelObstacles(labels=(leaders,), clearance=3.0), outward=True)
    assert leaders_only.conflicts(default) == letters
    assert built == [default]
    assert asked == []
    assert index.conflicts(default) == _cost(1, letters)
    assert asked == [default]


_LAMBDA_REGIONS = (
    ("head", 1, 9500, "Head genes"),
    ("tail", 9600, 19000, "Tail genes"),
    ("b2", 22000, 27000, "b2 region"),
    ("int", 27500, 29500, "Integration"),
    ("early", 33000, 38000, "Early left"),
    ("repl", 38500, 40500, "Replication"),
    ("lysis", 44000, 46500, "Lysis"),
)


def _lambda_region_passes(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    labels: str,
    rows: tuple[tuple[str, int, int, str, int, str], ...],
    arguments: Sequence[str] | None = None,
) -> tuple[list[tuple], list]:
    """Each placement of the region labels when lambda is drawn with ``rows`` (id, start, end, label, font size,
    orientation) as outside region labels, or with the command line ``arguments`` instead: the feature labels as
    obstacles, the drawn region labels by slot, and what they could not draw clear (``_RecordRegionLabels.place``);
    and the warnings."""

    import gbdraw.api.diagram as api_diagram
    import gbdraw.diagrams.circular.assemble as circular_assemble
    from gbdraw.circular import _get_args, run_circular_from_namespace

    passes: list[tuple] = []
    original_place = circular_assemble._RecordRegionLabels.place
    original_fit_check = api_diagram.check_circular_label_fit
    searching = [False]

    def place_spy(self, feature_labels):
        placed = original_place(self, feature_labels)
        if not searching[0]:
            obstacles = circular_assemble._feature_label_obstacles(feature_labels, self.record_length, self.canvas_config)
            passes.append((obstacles, placed[0], placed[2]))
        return placed

    def fit_check_spy(*args, **kwargs):
        # The rows of a warned figure are searched with other settings, as long as a wall-clock deadline allows:
        # only the drawn figure's passes count.
        searching[0] = True
        try:
            return original_fit_check(*args, **kwargs)
        finally:
            searching[0] = False

    monkeypatch.setattr(circular_assemble._RecordRegionLabels, "place", place_spy)
    monkeypatch.setattr(api_diagram, "check_circular_label_fit", fit_check_spy)
    table = tmp_path / "regions.tsv"
    table.write_text(
        "set_id\tid\tmark\tstart\tend\tlabel\tlabel_orientation\tlabel_font_size\n"
        + "".join(
            f"regions\t{id_}\tline\t{start}\t{end}\t{label}\t{orientation}\t{size}\n"
            for id_, start, end, label, size, orientation in rows
        )
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        run_circular_from_namespace(
            _get_args(
                [
                    "--gbk", str(Path(__file__).parent / "test_inputs" / "NC_001416.gb"),
                    "--labels", labels,
                    *(
                        arguments
                        if arguments is not None
                        else (
                            "--annotation_table", str(table),
                            "--circular_track_slot", "features:features",
                            "--circular_track_slot", "regions:annotations@set_id=regions,side=outside",
                        )
                    ),
                    "-f", "svg", "-o", str(tmp_path / "lambda"),
                ]
            )
        )
    return passes, caught


def _region_label_overlaps(pass_: tuple) -> dict[str, frozenset[int]]:
    """What each region label of one placement overlaps, as its warning counts it (its letters, or leader lines
    behind them), by annotation id."""

    return {annotation_id: met for (_slot_id, annotation_id), met in pass_[2].overlapped.items()}


@pytest.mark.parametrize(
    ("labels", "font_size", "overlaps"),
    [("out", 14, 0), pytest.param("both", 20, 0, marks=pytest.mark.slow)],
)
def test_circular_feature_labels_make_way_for_region_labels_over_their_letters(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, labels: str, font_size: int, overlaps: int
) -> None:
    """OV-3017, CIR-RGN-YIELD: on lambda with outside regions, "Integration" was drawn over "integrase" and
    "Replication" over other feature labels, with no letter-free place along their regions. The feature labels make
    way (side and order kept): no drawn region label's letters meet a feature label's letters, and no region label
    overlaps a label it did not overlap before the feature labels made way. OV-3156, CIR-RGN-FRONT: a region label with
    only leader lines behind its letters is drawn in front of them on a backing, as in Linear, unless the backing would
    cover a feature label's letters; a backed label is not warned, so lambda warns of no region label overlap with
    either --labels out or --labels both."""

    from gbdraw.layout.text_geometry import convex_polygons_intersect

    rows = tuple((id_, start, end, label, font_size, "horizontal") for id_, start, end, label in _LAMBDA_REGIONS)
    passes, caught = _lambda_region_passes(tmp_path, monkeypatch, labels, rows)
    assert len(passes) >= 2
    # The one annotation slot keeps off the feature labels only: every obstacle is a feature label.
    obstacles, drawn_by_slot, not_clear = passes[-1]
    letters = [part for label in obstacles.labels for part in label.parts]
    (slot_labels,) = drawn_by_slot.values()
    drawn = {label.annotation_id: label for label in slot_labels}
    assert drawn.keys() == {id_ for id_, *_rest in _LAMBDA_REGIONS}
    covering = sorted(
        id_ for id_, label in drawn.items() if any(convex_polygons_intersect(a, b) for a in label.parts for b in letters)
    )
    assert covering == []
    assert not not_clear.over_feature_letters
    # The region labels with only leader lines behind their letters are backed and drawn in front of them; a backing
    # covers no feature label's letters.
    assert {id_ for id_, label in drawn.items() if label.backed} == (
        {"repl", "lysis"} if labels == "out" else {"head", "repl", "lysis"}
    )
    assert not any(convex_polygons_intersect(a, b) for label in slot_labels for a in label.backing for b in letters)
    # A backed label is drawn once, in front of the leader lines on its backing (Linear's rounded box, turned with the
    # letters), in a group that names its annotation's item group (as in Linear); its item group keeps the mark only.
    svg = ElementTree.parse(tmp_path / "lambda.svg").getroot()
    ns = "{http://www.w3.org/2000/svg}"
    groups = {group.get("id"): group for group in svg.iter(f"{ns}g") if group.get("id")}
    (front,) = (group for id_, group in groups.items() if id_.endswith("-front"))
    fronted = {item.get("data-gbdraw-region-label-for"): item for item in front.findall(f"{ns}g")}
    assert {groups[item_id].get("data-gbdraw-annotation-id") for item_id in fronted} == {
        id_ for id_, label in drawn.items() if label.backed
    }
    for item_id, item in fronted.items():
        assert [child.tag for child in item] == [f"{ns}rect", f"{ns}text"]
        assert item[0].get("fill-opacity") == "0.7"
        assert float(item[0].get("rx")) == float(item[0].get("ry")) == pytest.approx(0.18 * font_size)
        assert groups[item_id].find(f"{ns}text") is None
    # Making way adds no label to what a region label overlaps, the region labels not drawn over feature letters
    # included. (With --labels out, "Replication" still meets the two labels whose letters left its letters, by
    # their leader lines.)
    first, drawn_counts = _region_label_overlaps(passes[0]), _region_label_overlaps(passes[-1])
    assert all(drawn_counts[id_] <= first[id_] for id_ in first), (first, drawn_counts)
    messages = [str(warning.message) for warning in caught]
    if overlaps:
        assert any(f"({overlaps} region label overlap" in message for message in messages), messages
    else:
        assert not any("region label overlap" in message for message in messages), messages


@pytest.mark.parametrize("gap", [4.0, 1.0])
@pytest.mark.parametrize("outward", [True, False])
@pytest.mark.parametrize("curved", [False, True])
def test_circular_region_label_backing_pads_the_letters_and_stops_before_the_mark(
    outward: bool, curved: bool, gap: float
) -> None:
    """CIR-RGN-FRONT (OV-3156): a backed Circular region label's backing covers its letters, padded 0.18 em beyond
    them as Linear's, but never reaches past the gap the letters keep from their mark: a turned box for straight text,
    an annular sector for curved text. A straight box is Linear's, rounded and turned with the letters. With a gap
    of 1 px the far corners of a long straight box on an inside slot would reach the mark with their padding along
    the circle; that padding gives way too."""

    from gbdraw.layout.text_geometry import annular_sector_parts, convex_polygons_intersect
    from gbdraw.render.drawers.label_backing import SectorBacking, TurnedBacking
    from gbdraw.render.drawers.circular.annotations import (
        CircularAnnotationLabel,
        CircularLabelArc,
        _backed,
        _origin_distance,
    )

    font_size, turn = 20.0, 1.1
    middle = 308.0 if outward else 192.0
    if curved:
        near, far = middle - 8.0, middle + 8.0
        parts = tuple(tuple(part) for part in annular_sector_parts(near, far, math.degrees(turn), 6.0))
        arc = CircularLabelArc(middle, math.degrees(turn), 6.0, False)
        rotation = 0.0
    else:
        # A box 160 px long and 16 px tall standing across the radius at ``turn``, turned with it; its radii are
        # its nearest edge and farthest corner, as ``_ink_extent`` measures them.
        rotation = math.degrees(turn) + 90.0
        c, s_ = math.cos(math.radians(rotation)), math.sin(math.radians(rotation))
        x0, y0 = middle * math.cos(turn), middle * math.sin(turn)
        corners = ((-80, -8), (80, -8), (80, 8), (-80, 8))
        parts = (tuple((x0 + dx * c - dy * s_, y0 + dx * s_ + dy * c) for dx, dy in corners),)
        near, far = middle - 8.0, max(math.hypot(x, y) for x, y in parts[0])
        arc = None
    label = CircularAnnotationLabel(
        "r", (), middle * math.cos(turn), middle * math.sin(turn), rotation, font_size, "#000000", parts, (near, far),
        gap, far - near, arc,
    )
    backed = _backed(label, outward=outward)
    assert isinstance(backed.backing_shape, SectorBacking if curved else TurnedBacking)
    # How near the centre the drawn backing comes and how far from it: a straight box's nearest edge, or the radii of
    # a sector's arcs (its parts' corners lie on them).
    nearest = (
        min(math.hypot(x, y) for part in backed.backing for x, y in part)
        if curved
        else _origin_distance(backed.backing[0])
    )
    farthest = max(math.hypot(x, y) for part in backed.backing for x, y in part)
    pad = 0.18 * font_size
    if outward:
        assert nearest >= near - gap - 1e-6
    else:
        assert farthest <= far + gap + 1e-6
    # Beyond the letters, on the side away from the mark, the full padding, as long as the mark lets the box keep it.
    if gap == 4.0 or curved or outward:
        assert (farthest >= far + pad - 1e-6) if outward else (nearest <= near - pad + 1e-6)
    # The letters lie within the backing: each letter part meets it, and every corner lies within its turn.
    assert all(any(convex_polygons_intersect(part, backing) for backing in backed.backing) for part in parts)
    turns = [math.atan2(y, x) for part in backed.backing for x, y in part]
    assert all(min(turns) - 1e-9 <= math.atan2(y, x) <= max(turns) + 1e-9 for part in parts for x, y in part)


@pytest.mark.parametrize("outward", [True, False])
@pytest.mark.parametrize("text", ["tangent", "radial"])
def test_circular_region_label_backing_of_straight_text_keeps_every_side_padded_but_the_one_toward_its_mark(
    text: str, outward: bool
) -> None:
    """OV-4450, CIR-RGN-FRONT: where the full backing of a straight region label would reach its mark, only the
    side that faces the mark gives way. The sides along the radius (the long sides of radial text, the short ends of
    tangent text) face neither the mark nor away from it, but the direction of the mark in the letters' own frame has
    a component across them that is 0 but for rounding error, and its sign chose one of them to give way as if it
    faced the mark: on a 20 px label 1 px off its mark, a long side of radial text (125 of 360 angles outward) or an
    end of tangent text (322 of 360 outward, 330 inward) was padded 1.0 px or less instead of 3.6 px."""

    from gbdraw.render.drawers.circular.annotations import CircularAnnotationLabel, _backed, _origin_distance, _upright_ink

    font_size, half_length, half_height = 20.0, 40.0, 8.0
    middle = 308.0 if outward else 192.0
    pad = round(0.18 * font_size, 2)
    sides: dict[tuple[bool, bool], int] = {}
    for degrees in range(360):
        turn = math.radians(degrees + 0.37)
        rotation = math.degrees(turn) + (90.0 if text == "tangent" else 0.0)
        c, s_ = math.cos(math.radians(rotation)), math.sin(math.radians(rotation))
        x0, y0 = middle * math.cos(turn), middle * math.sin(turn)
        corners = (
            (-half_length, -half_height), (half_length, -half_height), (half_length, half_height), (-half_length, half_height)
        )
        part = tuple((x0 + dx * c - dy * s_, y0 + dx * s_ + dy * c) for dx, dy in corners)
        label = CircularAnnotationLabel(
            "r", (), x0, y0, rotation, font_size, "#000000", (part,),
            (_origin_distance(part), max(math.hypot(x, y) for x, y in part)), 1.0, 2.0 * half_height,
        )
        box = _backed(label, outward=outward).backing_shape.box
        ink = _upright_ink(label)
        # Each side's outward normal in the letters' frame, and the padding the backing keeps beyond the ink there.
        padding = {
            (-1.0, 0.0): ink.min_x - box.min_x,
            (0.0, -1.0): ink.min_y - box.min_y,
            (1.0, 0.0): box.max_x - ink.max_x,
            (0.0, 1.0): box.max_y - ink.max_y,
        }
        mark = (-x0, -y0) if outward else (x0, y0)
        for (nx, ny), padded in padding.items():
            faces_mark = (nx * c - ny * s_) * mark[0] + (nx * s_ + ny * c) * mark[1] > 0.5 * middle
            key = (faces_mark, round(padded, 2) == pad)
            sides[key] = sides.get(key, 0) + 1
    # Every side but the one toward the mark keeps its full padding; that one gives way (the full box would reach
    # the mark).
    assert sides == {(False, True): 3 * 360, (True, False): 360}


@pytest.mark.parametrize("outward", [True, False])
@pytest.mark.parametrize("text", ["curved", "tangent", "radial"])
def test_circular_region_label_room_stands_as_tall_as_its_letters_and_backing_reach(outward: bool, text: str) -> None:
    """CIR-RGN-YIELD, CIR-RGN-FRONT: the feature labels that make way for a region label keep clear of its letters
    grown by the spacing and of its backing, which reaches 0.18 em beyond the letters (3.6 px at 20 px) but toward
    the mark no further than the letters' gap from it (1 px here), and a feature label moves by at most 24 px plus
    the height of that room. The height was the letters' grown by the spacing alone (dev), then grown by the padding
    on both sides, also on the mark side where the backing stops short. It is how tall the room stands across the
    baseline (radially for curved text): for straight text along the letters' own vertical, for curved text, tangent
    or radial straight text, on either side."""

    from gbdraw.layout.text_geometry import annular_sector_parts
    from gbdraw.render.drawers.circular.annotations import (
        CircularAnnotationLabel,
        CircularLabelArc,
        _kept_letters,
        _origin_distance,
    )

    clearance, turn, font_size, half = 3.0, 1.1, 20.0, 8.0
    middle = 308.0 if outward else 192.0
    if text == "curved":
        near, far = middle - half, middle + half
        parts = tuple(tuple(part) for part in annular_sector_parts(near, far, math.degrees(turn), 6.0))
        arc, rotation = CircularLabelArc(middle, math.degrees(turn), 6.0, False), 0.0
    else:
        rotation = math.degrees(turn) + (90.0 if text == "tangent" else 0.0)
        c, s_ = math.cos(math.radians(rotation)), math.sin(math.radians(rotation))
        x0, y0 = middle * math.cos(turn), middle * math.sin(turn)
        corners = ((-40.0, -half), (40.0, -half), (40.0, half), (-40.0, half))
        parts = (tuple((x0 + dx * c - dy * s_, y0 + dx * s_ + dy * c) for dx, dy in corners),)
        # The letters' nearest point to the centre (a side's middle for tangent text), as the drawer measures it.
        near, far = _origin_distance(parts[0]), max(math.hypot(x, y) for x, y in parts[0])
        arc = None
    label = CircularAnnotationLabel(
        "r", (), middle * math.cos(turn), middle * math.sin(turn), rotation, font_size, "#000000", parts, (near, far),
        1.0, 2.0 * half, arc,
    )
    kept = _kept_letters(label, clearance, outward=outward)
    points = [point for _box, polygon in kept.parts for point in polygon]
    if text == "curved":
        across = [math.hypot(x, y) for x, y in points]
    else:
        across = [-x * math.sin(math.radians(rotation)) + y * math.cos(math.radians(rotation)) for x, y in points]
    # The corners of a curved room's parts lie within 0.15 px of its arcs; the old heights were 0.6 px off.
    assert kept.height == pytest.approx(max(across) - min(across), abs=0.15 if text == "curved" else 0.05)


# Region labels on lambda (found by a seeded search) where clearing "cos" (r12) and "Head genes" (r10) of feature
# letters lets "Recombination" (r11), over no feature letters, take another place along its region when the region
# labels are placed again, over "cos".
_LAMBDA_CROWDED_REGIONS = (
    ("r0", 784, 3403, "Integration", 10, "horizontal"),
    ("r1", 3549, 3943, "cos", 20, "horizontal"),
    ("r2", 4443, 6254, "Recombination", 10, "horizontal"),
    ("r3", 7200, 8479, "Late", 16, "horizontal"),
    ("r4", 9279, 10080, "Replication", 24, "horizontal"),
    ("r5", 10215, 12884, "Recombination", 20, "horizontal"),
    ("r6", 12648, 14866, "Late", 20, "horizontal"),
    ("r7", 24522, 26347, "Ori", 16, "horizontal"),
    ("r8", 25405, 26303, "cos", 12, "horizontal"),
    ("r9", 25768, 26875, "Recombination", 12, "horizontal"),
    ("r10", 31461, 33725, "Head genes", 24, "horizontal"),
    ("r11", 32781, 35253, "Recombination", 10, "horizontal"),
    ("r12", 33338, 33820, "cos", 24, "horizontal"),
    ("r13", 43019, 45806, "Ori", 24, "horizontal"),
)


def test_circular_feature_labels_keep_no_way_that_moves_another_region_label_over_a_label(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """CIR-RGN-YIELD: a way is judged where the region labels are drawn after it, not where they were drawn before
    it. Region labels the feature labels did not make way for are placed again, along their regions, off the moved
    feature labels; a way that lets one of them take a place over a label it did not overlap is not kept, so no
    region label overlaps a label it did not overlap before."""

    passes, _caught = _lambda_region_passes(tmp_path, monkeypatch, "out", _LAMBDA_CROWDED_REGIONS)
    assert len(passes) >= 2
    first, drawn_counts = _region_label_overlaps(passes[0]), _region_label_overlaps(passes[-1])
    assert all(drawn_counts[id_] <= first[id_] for id_ in first), (first, drawn_counts)


def test_circular_region_label_takes_a_place_of_its_fewest_conflicts_where_the_feature_labels_make_way(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """OV-2041, CIR-RGN-YIELD: on lambda with an inside region track under the inner labels, every place along "Late
    region" meets one inner label's letters. At the place nearest its midpoint the feature labels could not make way
    ("AAA family ATPase" can move neither inward, onto "Early", nor outward, onto "HNH endonuclease"), so the label
    was drawn over "AAA family ATPase" and warned. Another place along its region with as few conflicts lets the
    feature labels make way: the label is drawn there, clear of every feature label's letters, and nothing warns."""

    from gbdraw.layout.text_geometry import convex_polygons_intersect

    inputs = Path(__file__).parent / "test_inputs"
    passes, caught = _lambda_region_passes(
        tmp_path,
        monkeypatch,
        "both",
        (),
        (
            "--annotation_table", str(inputs / "lambda_wrap_regions.tsv"), "--track_type", "spreadout",
            "--circular_track_slot", "features:features", "--circular_track_slot", "ticks:ticks@side=inside",
            "--circular_track_slot", "regions:annotations@set_id=regions,side=inside,overflow=compress",
            "--circular_track_slot", "gc_content:dinucleotide_content@side=inside",
        ),
    )
    first = {label.annotation_id: label for labels in passes[0][1].values() for label in labels}
    first_over = {place.annotation_id: place.place_bp for over in passes[0][2].over_feature_letters.values() for place in over}
    # First drawn near its midpoint, over "AAA family ATPase"; the feature labels cannot make way there.
    assert first_over.keys() == {"late"} and abs(first_over["late"] - 26_130) < 50, first_over
    obstacles, drawn_by_slot, not_clear = passes[-1]
    letters = [part for label in obstacles.labels for part in label.parts]
    drawn = {label.annotation_id: label for labels in drawn_by_slot.values() for label in labels}
    assert drawn.keys() == {"late", "early", "third"}
    assert not not_clear.over_feature_letters
    # It is drawn at another place along its region, not where it was first drawn with the feature labels moved
    # further away from it.
    assert math.dist((drawn["late"].x, drawn["late"].y), (first["late"].x, first["late"].y)) > 1.0
    assert not any(convex_polygons_intersect(a, b) for label in drawn.values() for a in label.parts for b in letters)
    messages = [str(warning.message) for warning in caught]
    assert not any("region label overlap" in message for message in messages), messages


# Curved region labels on lambda (found by a seeded search): "Early left" (r6, arc) is drawn over feature letters on
# the left of the circle, where one part of its letters reaches 24 px up and down, though the letters stand 13 px
# tall across their baseline with the spacing.
_LAMBDA_CURVED_REGIONS = (
    ("r0", 10263, 10599, "b2 region", 20, "arc"),
    ("r1", 10944, 11551, "Replication", 20, "arc"),
    ("r2", 11771, 12524, "Tail genes", 10, "arc"),
    ("r3", 17082, 19853, "Early left", 16, "arc"),
    ("r4", 19145, 19701, "Late", 10, "auto"),
    ("r5", 32106, 33297, "Early left", 10, "arc"),
    ("r6", 33103, 35509, "Early left", 16, "arc"),
    ("r7", 44568, 46341, "Lysis", 24, "arc"),
)


def test_circular_feature_labels_make_way_for_a_curved_region_label_by_its_height(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """CIR-RGN-YIELD: a feature label moves at most 24 px plus the height of the region labels it makes way for,
    their letters' height across their baseline with the spacing, for curved labels too (not the reach of one part
    of their letters along the screen's vertical)."""

    import gbdraw.diagrams.circular.assemble as circular_assemble
    import gbdraw.labels.circular_repair as repair_module

    made_way: list[tuple] = []
    repairs: list[tuple[list[dict], object]] = []
    original_make_way = circular_assemble.make_way_for_region_labels
    original_repair = repair_module._Repair

    def make_way_spy(labels, total_length, regions, blocked, **kwargs):
        repairs.clear()
        result = original_make_way(labels, total_length, regions, blocked, **kwargs)
        made_way.append((list(labels), list(regions), result, list(repairs)))
        return result

    class Recorded(original_repair):
        def __init__(self, labels, *args, **kwargs) -> None:
            super().__init__(labels, *args, **kwargs)
            repairs.append(([label.copy() for label in labels], kwargs.get("target")))

    monkeypatch.setattr(circular_assemble, "make_way_for_region_labels", make_way_spy)
    monkeypatch.setattr(repair_module, "_Repair", Recorded)
    _lambda_region_passes(tmp_path, monkeypatch, "out", _LAMBDA_CURVED_REGIONS)

    labels, regions, result, steps = made_way[0]
    assert result is not None
    moved = result.labels
    # The region label each repair cleared, and the labels it moved: those that differ from the next repair's start.
    starts = [start for start, _target in steps] + [moved]
    tallest = [0.0] * len(labels)
    for (start, target), after in zip(steps, starts[1:]):
        height = next(region.height for region in regions if region.parts is target)
        for at, (old, new) in enumerate(zip(start, after)):
            if old != new:
                tallest[at] = max(tallest[at], height)
    for old, new, height in zip(labels, moved, tallest):
        if old.get("is_embedded"):
            continue
        shift = math.hypot(float(new["start_x"]) - float(old["start_x"]), float(new["start_y"]) - float(old["start_y"]))
        assert shift <= 24.0 + height + 1e-6, (old["label_text"], shift, height)


def _draw_span_regions(
    slots: tuple[str, ...],
    style: RegionAnnotationStyle,
    *,
    mark: str = "bracket",
    center_reserved_radius: float | None = None,
):
    """Two labelled regions over a record whose GC plots reach their band edges (REVIEW-1192 F1): GC 10 % on the
    first half and 90 % on the second."""

    rng = random.Random(7)
    sequence = "".join(
        rng.choice("GC") if rng.random() < (0.1 if (index // 5000) == 0 else 0.9) else rng.choice("AT")
        for index in range(10000)
    )
    record = SeqRecord(Seq(sequence), id="r1", name="r1")
    record.features = [
        SeqFeature(FeatureLocation(start, start + 600, strand=1 if index % 2 else -1), type="CDS")
        for index, start in enumerate(range(100, 9500, 900))
    ]
    regions = (
        RegionAnnotation("a", CoordinateSpan(None, 1000, 3000), label="Region gyp", mark=mark, style=style),
        RegionAnnotation("b", CoordinateSpan(None, 6000, 7500), label="IRb", mark=mark, style=style),
    )
    return build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
            config_overrides={"labels.circular.scope": "none"},
            tracks=CircularRequestTrackOptions(
                circular_track_slots=slots, center_reserved_radius=center_reserved_radius
            ),
        ),
    )


def _slot_bands(drawing) -> dict[str, tuple[float, float]]:
    """Each slot's inner and outer radius, from the drawing's track slot geometry."""

    geometry = drawing._gbdraw_track_slot_geometry["records"][0]
    return {
        slot["slotId"]: (
            float(slot["radiusFactor"]) * float(geometry["axisRadiusPx"]) - 0.5 * float(slot["widthPx"]),
            float(slot["radiusFactor"]) * float(geometry["axisRadiusPx"]) + 0.5 * float(slot["widthPx"]),
        )
        for slot in geometry["slots"]
    }


def _annotation_letter_radii(drawing) -> list[tuple[float, float]]:
    """How near the centre and how far from it each annotation label's painted letters come."""

    root = ElementTree.fromstring(drawing.tostring())
    return [
        _ink_radii(next(child for child in element if child.tag.endswith("}text")), root)
        for element in root.iter()
        if element.attrib.get("data-gbdraw-annotation-label")
    ]


@pytest.mark.parametrize(
    ("style", "center_reserved_radius"),
    [
        (RegionAnnotationStyle(label_offset=4.0), None),
        # The 40 pt letters need more room than the rings leave above the centre; a center reservation (which the
        # definition text no longer makes, DF-D02) keeps the GC ring off the centre, so the rings pack against it.
        (RegionAnnotationStyle(label_offset=4.0, label_font_size=40, label_orientation="radial"), 76.5),
    ],
    ids=["14px", "40px-radial"],
)
def test_circular_span_label_room_moves_its_ring_by_the_room_and_keeps_the_features_on_the_axis(
    style: RegionAnnotationStyle,
    center_reserved_radius: float | None,
) -> None:
    # A span on an automatic inside ring, with an automatic ring between it and the features (REVIEW-1192 delta D1).
    def draw(cover_anchor: str):
        return _draw_span_regions(
            (
                "features:features",
                "skew:dinucleotide_skew@side=inside",
                "gc:dinucleotide_content@side=inside",
                f"regions:annotations@side=overlay,set_id=regions,anchor_slot=gc,cover_anchor={cover_anchor},z=5",
            ),
            style,
            center_reserved_radius=center_reserved_radius,
        )

    plain, span = _slot_bands(draw("false")), draw("true")
    bands = _slot_bands(span)
    # The span's room never moves the features off the axis.
    assert bands["features"] == pytest.approx(plain["features"], abs=1e-6)
    # The letters keep label_offset from the ring beyond them, and gc moves in no further than they need: they keep
    # less than the rings' facing gap (1 % of the axis radius) more.
    facing_gap = 0.01 * float(span._gbdraw_track_slot_geometry["records"][0]["axisRadiusPx"])
    letters = _annotation_letter_radii(span)
    assert len(letters) == 2
    gap = bands["skew"][0] - max(far for _near, far in letters)
    assert 4.0 - 1e-3 <= gap <= 4.0 + facing_gap + 1e-3, gap
    assert min(near for near, _far in letters) - bands["gc"][1] >= 4.0 - 1e-3


def test_circular_span_label_room_keeps_a_pinned_ring_and_moves_the_automatic_rings() -> None:
    # REVIEW-1192 delta D2: a ring pinned outside the axis keeps its radius and width (GX-17); the automatic
    # features ring under it moves in, so the letters keep label_offset from it.
    def draw(cover_anchor: str):
        return _draw_span_regions(
            (
                "outer_gc:dinucleotide_content@side=outside,r=1.08",
                "features:features",
                "gc:dinucleotide_content@side=inside",
                f"regions:annotations@side=overlay,set_id=regions,anchor_slot=features,cover_anchor={cover_anchor},z=5",
            ),
            RegionAnnotationStyle(label_offset=4.0),
            mark="line",
        )

    plain, span = _slot_bands(draw("false")), draw("true")
    bands = _slot_bands(span)
    assert bands["outer_gc"] == pytest.approx(plain["outer_gc"], abs=1e-6)
    letters = _annotation_letter_radii(span)
    assert letters and all(bands["outer_gc"][0] - far >= 4.0 - 1e-3 for _near, far in letters), letters


def test_circular_rings_keep_their_places_when_they_cannot_make_the_label_room() -> None:
    # OV-1207: a ring pinned below an annotation slot, already at its smallest width, cannot make the labels' room;
    # the layout keeps the places it takes without the room (explicit radii win) instead of failing.
    def bands(show_labels: str) -> dict[str, tuple[float, float]]:
        slots = (
            "features:features",
            f"regions:annotations@side=inside,set_id=regions,w=20px,show_labels={show_labels}",
            "gc:dinucleotide_content@side=inside,r=0.8",
        )
        return _slot_bands(_draw_span_regions(slots, RegionAnnotationStyle(label_offset=4.0)))

    assert_nested_approx(bands("true"), bands("false"), abs=1e-6)


def test_circular_span_label_room_on_an_inside_ring_leaves_the_outside_rows_in_place() -> None:
    # REVIEW-1192 delta D3: a span on an inside ring moves that ring by its room; the tick ring outside and the
    # features keep the places they have without the span.
    def draw(cover_anchor: str):
        return _draw_span_regions(
            (
                "ticks:ticks@side=outside",
                "features:features",
                "gc:dinucleotide_content@side=inside",
                f"regions:annotations@side=overlay,set_id=regions,anchor_slot=gc,cover_anchor={cover_anchor},z=5",
            ),
            RegionAnnotationStyle(label_offset=4.0),
        )

    plain, span = _slot_bands(draw("false")), draw("true")
    bands = _slot_bands(span)
    for slot_id in ("ticks", "features"):
        assert bands[slot_id] == pytest.approx(plain[slot_id], abs=1e-6), slot_id
    letters = _annotation_letter_radii(span)
    assert letters and all(bands["features"][0] - far >= 4.0 - 1e-3 for _near, far in letters), letters


@pytest.mark.parametrize(
    "style",
    [RegionAnnotationStyle(label_offset=4.0), RegionAnnotationStyle(label_offset=4.0, label_font_size=40, label_orientation="radial")],
    ids=["14px", "40px-radial"],
)
def test_circular_span_label_room_past_the_axis_moves_the_outside_rows(style: RegionAnnotationStyle) -> None:
    # A span on the features, the inside row next to the axis: its room reaches past the axis, so the features stay
    # on the axis and the automatic outside rings move out of the letters' way (REVIEW-1192 F1, delta D3).
    def draw(cover_anchor: str):
        return _draw_span_regions(
            (
                "o2:dinucleotide_skew@side=outside",
                "o1:dinucleotide_content@side=outside",
                "features:features",
                "gc:dinucleotide_content@side=inside",
                f"regions:annotations@side=overlay,set_id=regions,anchor_slot=features,cover_anchor={cover_anchor},z=5",
            ),
            style,
        )

    plain, span = _slot_bands(draw("false")), draw("true")
    bands = _slot_bands(span)
    assert bands["features"] == pytest.approx(plain["features"], abs=1e-6)
    letters = _annotation_letter_radii(span)
    assert letters and all(bands["o1"][0] - far >= 4.0 - 1e-3 for _near, far in letters), letters


@pytest.mark.parametrize(
    ("slots", "ring"),
    [
        # OV-1360: a span over split feature lanes holds its room past them, so the automatic ring outside moves out.
        (
            (
                "features:features@lane_direction=split",
                "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,cover_anchor=true,z=5",
                "gc:dinucleotide_content@side=outside",
            ),
            "gc",
        ),
        # OV-1360: a span from split feature lanes to an inside ring keys its room to the features, where its labels go.
        (
            (
                "o1:dinucleotide_content@side=outside",
                "features:features@lane_direction=split",
                "gc:dinucleotide_content@side=inside",
                "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,to_slot=gc,z=5",
            ),
            "o1",
        ),
        # OV-1359: an overlay that spans nothing measures its room from its own band and keeps it past its anchor.
        (
            (
                "o2:dinucleotide_skew@side=outside",
                "o1:dinucleotide_content@side=outside",
                "features:features",
                "gc:dinucleotide_content@side=inside",
                "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,cover_anchor=false,z=5",
            ),
            "o1",
        ),
        # OV-1360: a span from split feature lanes to an outside ring keys its room to that ring, which lies beyond the
        # features, so the automatic ring outside it moves out.
        (
            (
                "o2:dinucleotide_skew@side=outside",
                "o1:dinucleotide_content@side=outside",
                "features:features@lane_direction=split",
                "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,to_slot=o1,z=5",
                "gc:dinucleotide_content@side=inside",
            ),
            "o2",
        ),
    ],
    ids=["span-over-split-features", "span-from-split-features", "overlay-spanning-nothing", "span-to-an-outside-ring"],
)
def test_circular_overlay_labels_keep_their_room_from_the_automatic_ring_outside(
    slots: tuple[str, ...], ring: str
) -> None:
    drawing = _draw_span_regions(slots, RegionAnnotationStyle(label_offset=4.0))
    bands = _slot_bands(drawing)
    letters = _annotation_letter_radii(drawing)
    assert len(letters) == 2 and all(bands[ring][0] - far >= 4.0 - 1e-3 for _near, far in letters), (letters, bands)


@pytest.mark.parametrize(
    ("slots", "dev_width", "dev_bands"),
    [
        (
            ("o1:dinucleotide_content@side=outside", "features:features",
             "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,w=60px,show_labels=false,z=5",
             "gc:dinucleotide_content@side=inside"),
            1136.876,
            {"o1": (393.9, 468.0), "features": (349.05, 386.1), "regions": (337.575, 397.575), "gc": (271.05, 345.15)},
        ),
        (
            ("features:features",
             "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,w=80px,show_labels=false,z=5"),
            921.941,
            {"features": (349.05, 386.1), "regions": (327.575, 407.575)},
        ),
        (
            ("o1:dinucleotide_content@side=outside", "features:features", "gc:dinucleotide_content@side=inside",
             "regions:annotations@side=overlay,set_id=regions,anchor_slot=gc,w=120px,show_labels=false,z=5",
             "sk:dinucleotide_skew@side=inside"),
            1147.394,
            {"o1": (393.9, 468.0), "features": (349.05, 386.1), "gc": (271.05, 345.15), "regions": (248.1, 368.1),
             "sk": (193.05, 267.15)},
        ),
    ],
    ids=["under-an-outside-ring", "outermost", "on-an-inside-ring"],
)
def test_circular_label_less_overlay_wider_than_its_anchor_keeps_every_band(
    slots: tuple[str, ...], dev_width: float, dev_bands: dict[str, tuple[float, float]]
) -> None:
    # OV-1359: an overlay that spans nothing and has no labels needs no room, so a tint wider than its anchor leaves
    # every band and the canvas where they were before the labels' room (dev dc1fae14a).
    # The canvas widths include the Legend, laid out at the drawn text width since Owner V-D03 (2026-10-24).
    drawing = _draw_span_regions(slots, RegionAnnotationStyle(label_offset=4.0))
    bands = _slot_bands(drawing)
    assert {slot: (round(inner, 3), round(outer, 3)) for slot, (inner, outer) in bands.items()} == dev_bands
    assert float(str(drawing["width"]).removesuffix("px")) == pytest.approx(dev_width, abs=1e-3)


def test_circular_rings_that_cannot_make_the_room_of_split_lanes_draw_and_warn() -> None:
    # OV-1360: split feature lanes hold the span's room, which reaches outside the axis; the pinned ring leaves the
    # automatic ring between it and the features no space for it, so that room is dropped, the figure is drawn, and
    # the labels on the ring are counted.
    slots = (
        "og:dinucleotide_content@side=outside,r=1.36,w=60px",
        "o1:dinucleotide_content@side=outside",
        "features:features@lane_direction=split",
        "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,cover_anchor=true,z=5",
        "gc:dinucleotide_content@side=inside",
    )
    with pytest.warns(LabelLeadersCrossWarning, match=r"\(2 region labels on other tracks\)\. The figure is drawn\."):
        drawing = _draw_span_regions(slots, RegionAnnotationStyle(label_offset=4.0))
    bands = _slot_bands(drawing)
    axis = float(drawing._gbdraw_track_slot_geometry["records"][0]["axisRadiusPx"])
    assert sum(bands["og"]) / 2.0 == pytest.approx(1.36 * axis, abs=1e-6)
    letters = _annotation_letter_radii(drawing)
    assert len(letters) == 2 and all(far > bands["o1"][0] for _near, far in letters), (letters, bands)


def test_circular_rings_that_cannot_make_one_sides_label_room_keep_the_other_sides_room() -> None:
    # REVIEW-1192 delta D4: the pinned GC ring inside cannot make the inside slot's room (OV-1207); the outside
    # annotation slot still keeps its room, so the automatic ring beyond it keeps label_offset from its letters.
    drawing = _draw_span_regions(
        (
            "ring:dinucleotide_content@side=outside",
            "out:annotations@side=outside,set_id=regions,w=20px",
            "features:features",
            "in:annotations@side=inside,set_id=regions,w=20px",
            "gc:dinucleotide_content@side=inside,r=0.8",
        ),
        RegionAnnotationStyle(label_offset=4.0),
    )
    bands = _slot_bands(drawing)
    axis = float(drawing._gbdraw_track_slot_geometry["records"][0]["axisRadiusPx"])
    outside = [(near, far) for near, far in _annotation_letter_radii(drawing) if near > axis]
    assert outside and all(bands["ring"][0] - far >= 4.0 - 1e-3 for _near, far in outside), outside
    assert sum(bands["gc"]) / 2.0 == pytest.approx(0.8 * axis, abs=1e-6)


def test_circular_region_labels_left_no_room_by_set_radii_warn() -> None:
    # LP-D86 (OV-1208): the GC ring set to r=0.8 leaves the inside slot's labels no room, so they are drawn on it;
    # the label fit warning counts them, the one report the command line and the Web read, and offers no fix.
    from gbdraw.api.diagram import label_fit_report
    from gbdraw.labels.fit import label_fit_notice_counts
    from gbdraw.web_support.label_fit import label_fit_report_payload

    slots = (
        "ring:dinucleotide_content@side=outside",
        "out:annotations@side=outside,set_id=regions,w=20px",
        "features:features",
        "in:annotations@side=inside,set_id=regions,w=20px",
        "gc:dinucleotide_content@side=inside,r=0.8",
    )
    with pytest.warns(LabelLeadersCrossWarning, match=r"\(2 region labels on other tracks\)\. The figure is drawn\."):
        drawing = _draw_span_regions(slots, RegionAnnotationStyle(label_offset=4.0))
    gc_inner, gc_outer = _slot_bands(drawing)["gc"]
    axis = float(drawing._gbdraw_track_slot_geometry["records"][0]["axisRadiusPx"])
    inside = [(near, far) for near, far in _annotation_letter_radii(drawing) if far < axis]
    assert len(inside) == 2 and all(far > gc_inner and near < gc_outer for near, far in inside), inside
    report = label_fit_report(drawing)
    assert report is not None and report.drawn and report.region_track_overlaps == 2 and report.rows == ()
    assert label_fit_notice_counts(report) == (("region_track_overlaps", 2),)
    payload = label_fit_report_payload(report, "circular")
    assert payload["notice"] == [{"field": "region_track_overlaps", "count": 2}]
    ((record_payload),) = payload["records"]
    assert record_payload["labelKind"] == "circular_region" and record_payload["labelCount"] == 4
    assert record_payload["counts"] == [{"field": "region_track_overlaps", "count": 2}]


@pytest.mark.parametrize(
    "slots",
    [
        # A split features slot is an overlay but takes its band: the span's letters lie on its feature lanes.
        ("features:features@lane_direction=split", "gc:dinucleotide_content@side=inside,r=0.91,w=18px",
         "regions:annotations@side=overlay,set_id=regions,anchor_slot=gc,cover_anchor=true,z=5"),
        # A ticks slot takes its tick labels' band too: the letters lie on the scale numbers (labels inside the
        # ticks, toward the region row; a scale above the features without a layout draws them outside, OV-3189;
        # r=1.13: at 1.14 the labels stand clear of them since labels inside stand closer to the ticks, OV-3300).
        ("ticks:ticks@side=outside,r=1.13,tick_label_layout=label_in_tick_out", "out:annotations@side=outside,set_id=regions,w=20px", "features:features"),
        # A span to an overlay plot inside it keeps its room past the skew ring, so the set radius takes it.
        ("features:features", "skew:dinucleotide_skew@side=inside,r=0.86,w=18px",
         "ov:dinucleotide_content@side=overlay,r=0.6,w=10px",
         "regions:annotations@side=overlay,set_id=regions,anchor_slot=skew,to_slot=ov,z=5"),
        # A span over split feature lanes keeps its room past them, so a ring set on the letters takes it (OV-1360).
        ("features:features@lane_direction=split",
         "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,cover_anchor=true,z=5",
         "gc:dinucleotide_content@side=outside,r=1.16"),
        # An overlay that spans nothing keeps its room past its anchor, so a ring set on the letters takes it when the
        # set ring inside holds the features on the axis (OV-1359).
        ("o1:dinucleotide_content@side=outside,r=1.11", "features:features", "gc:dinucleotide_content@side=inside,r=0.85",
         "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,cover_anchor=false,z=5"),
    ],
    ids=["split-features", "tick-labels", "span-to-an-overlay-plot", "span-over-split-features",
         "overlay-spanning-nothing"],
)
def test_circular_region_labels_on_the_band_a_track_takes_warn(slots: tuple[str, ...]) -> None:
    with pytest.warns(LabelLeadersCrossWarning, match=r"\(2 region labels on other tracks\)\. The figure is drawn\."):
        _draw_span_regions(slots, RegionAnnotationStyle(label_offset=4.0))


@pytest.mark.parametrize(
    "slots",
    [
        ("ring:dinucleotide_content@side=outside", "out:annotations@side=outside,set_id=regions,w=20px", "features:features",
         "in:annotations@side=inside,set_id=regions,w=20px", "gc:dinucleotide_content@side=inside"),
        ("features:features@lane_direction=split", "gc:dinucleotide_content@side=inside,w=18px",
         "regions:annotations@side=overlay,set_id=regions,anchor_slot=gc,cover_anchor=true,z=5"),
        ("ticks:ticks@side=outside", "out:annotations@side=outside,set_id=regions,w=20px", "features:features"),
        ("features:features", "skew:dinucleotide_skew@side=inside,w=18px", "ov:dinucleotide_content@side=overlay,r=0.6,w=10px",
         "regions:annotations@side=overlay,set_id=regions,anchor_slot=skew,to_slot=ov,z=5"),
        # An overlay that spans nothing, or covers split feature lanes, keeps a room past its anchor (OV-1359, OV-1360).
        ("o1:dinucleotide_content@side=outside", "features:features", "gc:dinucleotide_content@side=inside",
         "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,cover_anchor=false,z=5"),
        ("features:features@lane_direction=split",
         "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,cover_anchor=true,z=5",
         "gc:dinucleotide_content@side=outside"),
        ("o1:dinucleotide_content@side=outside", "features:features@lane_direction=split",
         "gc:dinucleotide_content@side=inside",
         "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,to_slot=gc,z=5"),
    ],
    ids=["automatic-radii", "split-features-automatic", "tick-labels-automatic", "span-to-an-overlay-plot-automatic",
         "overlay-spanning-nothing", "span-over-split-features", "span-from-split-features"],
)
def test_circular_region_labels_with_their_room_do_not_warn(slots: tuple[str, ...]) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error", LabelLeadersCrossWarning)
        _draw_span_regions(slots, RegionAnnotationStyle(label_offset=4.0))


def test_circular_span_label_room_past_the_axis_is_dropped_when_an_outside_row_cannot_make_it() -> None:
    # REVIEW-1192 E1: a span on the features reaches past the axis; when the automatic outside ring under a pinned
    # one cannot make that room, the retry drops it and the figure renders as on dev (explicit radii win).
    drawing = _draw_span_regions(
        (
            "og:dinucleotide_content@side=outside,r=1.3,w=60px",
            "o1:dinucleotide_content@side=outside",
            "features:features",
            "gc:dinucleotide_content@side=inside",
            "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,cover_anchor=true,z=5",
        ),
        RegionAnnotationStyle(label_offset=4.0),
    )
    bands = _slot_bands(drawing)
    axis = float(drawing._gbdraw_track_slot_geometry["records"][0]["axisRadiusPx"])
    assert sum(bands["og"]) / 2.0 == pytest.approx(1.3 * axis, abs=1e-6)
    assert bands["og"][1] - bands["og"][0] == pytest.approx(60.0, abs=1e-6)
    assert len(_annotation_letter_radii(drawing)) == 2


@pytest.mark.parametrize("mark", ["highlight", "band", "bracket", "line"])
@pytest.mark.parametrize(
    "span",
    [
        "anchor_slot=features,cover_anchor=true",
        "anchor_slot=features,to_slot=gc",
        "anchor_slot=features,to_slot=outer_gc",
    ],
    ids=["cover_anchor", "to_slot-inside", "to_slot-outside"],
)
def test_circular_span_labels_keep_label_offset_beyond_every_covered_ring(span: str, mark: str) -> None:
    drawing = _draw_span_regions(
        (
            "outer_gc:dinucleotide_content@side=outside",
            "features:features",
            "gc:dinucleotide_content@side=inside",
            f"regions:annotations@side=overlay,set_id=regions,{span},z=5",
        ),
        RegionAnnotationStyle(),
        mark=mark,
    )

    bands = _slot_bands(drawing)
    span_outer = bands["regions"][1]
    gaps = _circular_label_gaps(drawing)
    letters = _annotation_letter_radii(drawing)
    assert len(letters) == 2
    for near, far in letters:
        # The letters keep label_offset beyond the span's outer edge, off every ring it covers (OD-R1174 F1),
        # and beyond their own mark's paint.
        assert near - span_outer >= 4.0 - 1e-3, near - span_outer
        if "to_slot=outer_gc" not in span:
            # The span reserves that room beyond itself, so the automatic ring beyond it keeps label_offset too.
            assert bands["outer_gc"][0] - far >= 4.0 - 1e-3, bands["outer_gc"][0] - far
    assert gaps and all(gap >= 4.0 - 1e-3 for _side, gap in gaps.values()), gaps


def _islands_drawing(*regions: tuple[str, int, int, str], orientation: str, legend: str = "none", records: int = 1):
    """Line regions with labels on each of ``records`` 10 kb circular records (one canvas), in the default outside
    annotation slot."""

    import gbdraw

    drawn = [
        SeqRecord(
            Seq("ACGT" * 2500), id=f"r{index}", name=f"r{index}",
            annotations={"topology": "circular", "molecule_type": "DNA"},
        )
        for index in range(1, records + 1)
    ]
    style = RegionAnnotationStyle(label_orientation=orientation, label_font_size=22)
    annotations = tuple(
        RegionAnnotation(
            f"{identity}{index}", CoordinateSpan(parse_record_selector(f"#{index}"), start, end),
            label=text, mark="line", style=style,
        )
        for index in range(1, records + 1)
        for identity, start, end, text in regions
    )
    return gbdraw.draw_circular(
        drawn,
        options=gbdraw.CircularOptions(
            legend=legend, annotations=AnnotationOptions(sets=(AnnotationSet("regions", annotations),))
        ),
    )._drawing


@pytest.mark.parametrize("records", (1, 2))
def test_circular_region_labels_reach_past_the_rings_only_where_they_are_drawn(records: int) -> None:
    """OV-2809: a horizontal label at 3 o'clock widens the figure on its side only; the room the slot keeps for its
    labels does not become a margin on every side (one record, and two on one canvas)."""

    text = "A rather long region label"
    bare = _islands_drawing(("a", 2400, 2600, ""), orientation="horizontal", records=records)
    labelled = _islands_drawing(("a", 2400, 2600, text), orientation="horizontal", records=records)
    root = ElementTree.fromstring(labelled.tostring())
    drawn = [element for element in root.iter() if element.tag.endswith("}text") and element.text == text]
    corners = _label_ink_corners(drawn[0])
    label_width = max(x for x, _y in corners) - min(x for x, _y in corners)

    def size(drawing, key: str) -> float:
        return float(drawing[key].removesuffix("px"))

    assert len(drawn) == records
    assert size(labelled, "height") == pytest.approx(size(bare, "height"))
    assert size(labelled, "width") < size(bare, "width") + records * (label_width + 20.0)


def test_circular_region_labels_of_two_lanes_do_not_cross() -> None:
    """OV-2811: a label whose letters would cross the letters of a label in the next lane parts the lanes as for its
    mark, so the outer label stands clear of it (A3c: "Stx2 phage" and "Tellurite resistance island")."""

    from gbdraw.layout.text_geometry import convex_polygons_intersect

    drawing = _islands_drawing(
        ("stx2", 2281, 2376, "Stx2 phage"), ("ter", 2556, 2578, "Tellurite resistance island"), orientation="arc"
    )
    root = ElementTree.fromstring(drawing.tostring())
    labels = {
        element.attrib["data-gbdraw-annotation-id"]: _drawn_label(
            next(child for child in element if child.tag.endswith("}text")), root
        )
        for element in root.iter()
        if element.attrib.get("data-gbdraw-annotation-id")
    }

    assert not any(
        convex_polygons_intersect(part, other) for part in labels["stx21"].parts for other in labels["ter1"].parts
    )


def _islands_with_rings(record_count: int) -> tuple[list[SeqRecord], CircularDiagramOptions]:
    """Records with a highlight set and a labelled bracket set, one comparison ring, and no track stack (OV-2820)."""

    from gbdraw.io.comparisons import COMPARISON_COLUMNS

    records = [SeqRecord(Seq("ACGT" * 2500), id=f"r{index}", name=f"r{index}") for index in range(1, record_count + 1)]
    hits = pd.DataFrame(
        [("q", record.id, 90.0, 4000, 0, 0, 1, 4000, 1, 4000, 1e-20, 500.0) for record in records],
        columns=COMPARISON_COLUMNS,
    )
    options = CircularDiagramOptions(
        annotations=AnnotationOptions(
            sets=tuple(
                AnnotationSet(
                    set_id,
                    tuple(
                        RegionAnnotation(
                            f"{set_id}{index}",
                            CoordinateSpan(parse_record_selector(f"#{index}"), 5000, 6000),
                            label=f"island {index}",
                            mark=mark,
                        )
                        for index in range(1, record_count + 1)
                    ),
                )
                for set_id, mark in (("tint", "highlight"), ("islands", "bracket"))
            )
        ),
        conservation_dataframes=[hits],
        conservation_reference="subject",
    )
    return records, options


@pytest.mark.parametrize("record_count", [1, 2])
def test_circular_region_sets_are_drawn_with_comparison_rings_and_no_stack(record_count: int) -> None:
    """Rings make the engine build the track list; the sets still get their slots, as without rings (OV-2820)."""

    records, options = _islands_with_rings(record_count)
    if record_count == 1:
        drawing = build_circular_diagram(records[0], options=options)
    else:
        drawing = build_circular_multi_diagram(records, options=options)

    root = ElementTree.fromstring(drawing.tostring())
    drawn = {element.attrib.get("data-gbdraw-annotation-id") for element in root.iter()} - {None}
    expected = {f"{set_id}{index}" for set_id in ("tint", "islands") for index in range(1, record_count + 1)}
    assert expected <= drawn
    ring_ids = {
        slot["slotId"] for slot in drawing._gbdraw_track_slot_geometry["records"][0]["slots"]
    }
    assert "conservation_1" in ring_ids


def test_circular_region_sets_are_drawn_with_two_depth_tracks_and_no_stack() -> None:
    """Two depth tracks also make the engine build the track list; the sets keep their slots (OV-2820)."""

    from gbdraw.api.options import DepthTrackInput

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    depth = pd.DataFrame({"record": ["r1"] * 10000, "pos": range(1, 10001), "depth": [20] * 10000})
    drawing = build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=_islands_with_rings(1)[1].annotations,
            depth_tracks=(DepthTrackInput(source=depth, label="a"), DepthTrackInput(source=depth, label="b")),
            depth_window=100,
            depth_step=100,
        ),
    )

    root = ElementTree.fromstring(drawing.tostring())
    drawn = {element.attrib.get("data-gbdraw-annotation-id") for element in root.iter()} - {None}
    assert {"tint1", "islands1"} <= drawn


def _pinned_region_labels(made_way: tuple, obstacle_parts: tuple = (), *, start: int = 2000, end: int = 5000):
    """One horizontal region label outside a 10 kbp record, placed with feature label letters ``obstacle_parts``
    and the places the feature labels made way at (``made_way``)."""

    from gbdraw.annotations import LabelExtent, LabelSizing, annotation_track_params_from_mapping, layout_annotation_track, resolve_annotations
    from gbdraw.render.drawers.circular.annotations import CircularLabelObstacles, CircularObstacleLabel, circular_annotation_labels

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    region = RegionAnnotation("r0", CoordinateSpan(None, start, end), label="Region", style=RegionAnnotationStyle(label_orientation="horizontal"))
    bundle = resolve_annotations((AnnotationSet("s", (region,)),), [record], mode="circular")
    params = annotation_track_params_from_mapping({"set_id": "s"})
    track = layout_annotation_track(
        "s", "s", bundle.annotations, record_lengths={0: 10000}, params=params,
        labels=LabelSizing(reach=_half_stroke_reach, font_size=10.0, extent=lambda *_: LabelExtent(0.0, 0.0, 10.0, drawn=True)), join_origin=True,
    )
    obstacles = CircularLabelObstacles(
        labels=tuple(CircularObstacleLabel((part,), feature=True) for part in obstacle_parts), clearance=2.0, made_way=made_way
    )
    (label,) = circular_annotation_labels(
        track, record_index=0, record_length=10000, inner_radius_px=200.0, outer_radius_px=210.0,
        side="outside", font_family="Liberation Sans", params=params, obstacles=obstacles,
    ).drawn
    return label


def test_circular_region_label_is_drawn_where_the_feature_labels_made_way() -> None:
    """CIR-RGN-YIELD: a region label is drawn at the place the feature labels made way at (``made_way``), not at
    the place its own search would take, while its letters there meet no feature label's letters."""

    from gbdraw.render.drawers.circular.annotations import RegionLabelPlace

    def apart(first, second) -> float:
        return math.dist(first.parts[0][0], second.parts[0][0])

    at_4500 = _pinned_region_labels((), start=4000, end=5000)
    searched = _pinned_region_labels(())
    pinned = _pinned_region_labels((RegionLabelPlace("r0", 4500.0),))
    assert apart(searched, at_4500) > 20.0
    assert apart(pinned, at_4500) < 1.0


def test_circular_region_label_leaves_a_made_way_place_that_meets_feature_letters_again() -> None:
    """A place the feature labels made way at is checked again when the labels are placed (a legend may move
    feature labels after they made way): where its letters meet a feature label's letters there, the region label
    moves along its region as it would without the place."""

    from gbdraw.render.drawers.circular.annotations import RegionLabelPlace

    at_4500 = _pinned_region_labels((), start=4000, end=5000)
    over = _pinned_region_labels((RegionLabelPlace("r0", 4500.0),), at_4500.parts)
    assert over.parts != at_4500.parts
    assert over.parts == _pinned_region_labels((), at_4500.parts).parts


# OV-3220 (the Circular mirror of OV-3078, OV-3219; Owner D-65, C1): a region overlay that spans nothing (no
# cover_anchor, no to_slot) anchored to a features slot keeps its labels off that slot's glyphs. The lambda phage
# repro: seven 20 pt labels on line marks.
_OVERLAY_REGIONS = (
    ("head", 1, 9500, "Head genes"),
    ("tail", 9600, 19000, "Tail genes"),
    ("b2", 22000, 27000, "b2 region"),
    ("int", 27500, 29500, "Integration"),
    ("early", 33000, 38000, "Early left"),
    ("repl", 38500, 40500, "Replication"),
    ("lysis", 44000, 46500, "Lysis"),
)
_OVERLAY_FOREGROUND = "layer=foreground,z=1"
_OVERLAY_UNDERLAY = "layer=underlay,z=0"
# Each layout: the track type, the features slot and the overlay's own params.
_CIRCULAR_OVERLAY_LAYOUTS = {
    # Labels on the glyphs on dev: the lanes reach past the axis circle, which the labels cleared alone ...
    "spreadout-foreground": ("spreadout", "features:features", _OVERLAY_FOREGROUND),
    "middle-foreground": ("middle", "features:features", _OVERLAY_FOREGROUND),
    "tuckin-lanes-outside": ("tuckin", "features:features@lanes=outside", _OVERLAY_FOREGROUND),
    # ... or hidden under them.
    "spreadout-underlay": ("spreadout", "features:features@z=1", _OVERLAY_UNDERLAY),
    "middle-underlay": ("middle", "features:features@z=1", _OVERLAY_UNDERLAY),
    # Already off the glyphs on dev (the lanes lie inside the axis circle): unchanged.
    "tuckin-foreground": ("tuckin", "features:features", _OVERLAY_FOREGROUND),
    "tuckin-underlay": ("tuckin", "features:features@z=1", _OVERLAY_UNDERLAY),
    "spreadout-cover": ("spreadout", "features:features", f"{_OVERLAY_FOREGROUND},cover_anchor=true"),
}


def _lambda_circular_overlay(layout: str):
    track_type, features, overlay = _CIRCULAR_OVERLAY_LAYOUTS[layout]
    style = RegionAnnotationStyle(label_font_size=20, label_orientation="horizontal")
    regions = tuple(
        RegionAnnotation(key, CoordinateSpan(None, start, end), label=text, mark="line", style=style)
        for key, start, end, text in _OVERLAY_REGIONS
    )
    record = SeqIO.read(Path(__file__).parent / "test_inputs" / "NC_001416.gb", "genbank")
    return build_circular_diagram(
        record,
        options=CircularDiagramOptions(
            annotations=AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
            config_overrides={"canvas.circular.track_type": track_type},
            tracks=CircularRequestTrackOptions(
                circular_track_slots=(
                    features,
                    f"regions:annotations@set_id=regions,side=overlay,anchor_slot=features,{overlay}",
                )
            ),
        ),
    )


def _feature_glyph_outer_radii(root) -> tuple[float, float]:
    """How far from the circle centre the drawn feature glyphs reach: their outline, and their paint (stroke
    included)."""

    outline = paint = -math.inf
    for path in root.iter():
        if not path.tag.endswith("path") or not path.attrib.get("data-gbdraw-feature-id"):
            continue
        points = _PAIR.findall(re.sub(r"A \S+ \S+ \S+ \S+ ", "A ", path.attrib["d"]))
        reach = max(math.hypot(float(x), float(y)) for x, y in points)
        outline = max(outline, reach)
        paint = max(paint, reach + 0.5 * float(path.attrib.get("stroke-width", 0.0)))
    assert outline > 0.0, "no feature glyphs drawn"
    return outline, paint


@pytest.mark.parametrize("layout", list(_CIRCULAR_OVERLAY_LAYOUTS))
def test_circular_overlay_region_labels_stay_off_the_anchored_feature_glyphs(layout: str) -> None:
    root = ElementTree.fromstring(_lambda_circular_overlay(layout).tostring())
    slot_frames = {
        group.attrib["data-gbdraw-slot-id"]: group.attrib.get("transform")
        for group in root.iter()
        if group.attrib.get("data-gbdraw-slot-id")
    }
    # Both slots are drawn around the same centre, so their radii compare.
    assert slot_frames["features"] == slot_frames["regions"]
    outline, paint = _feature_glyph_outer_radii(root)
    labels = [
        (_text_of(text), _drawn_label(text, root))
        for group in root.iter()
        if group.attrib.get("data-gbdraw-annotation-label")
        for text in group
        if text.tag.endswith("}text")
    ]

    assert len(labels) == len(_OVERLAY_REGIONS)
    for text, drawn in labels:
        # The letters stand clear of the glyphs' paint: never on a CDS (foreground) or under one (underlay). They keep
        # at least label_offset beyond the edge of the lanes, as the letters of an overlay that covers its anchor do.
        assert drawn.near > paint, text
        assert drawn.near - outline >= 4.0 - 1e-3, (text, drawn.near - outline)


# The layouts whose labels were already off the glyphs keep every label where dev drew it (values read on dev
# before OV-3078): the canvas, the overlay's slot frame and each label's anchor point in it.
_TUCKIN_OVERLAY_PLACES = (
    "0.0 0.0 1073.5958802084717 838.6425781251512",
    "translate(-14.692982214507367,-91.5) translate(500.0,500.0)",
    {
        "Head genes": (249.98, -353.632),
        "Tail genes": (423.041, 122.395),
        "b2 region": (-12.98, 403.059),
        "Integration": (-221.966, 361.735),
        "Early left": (-432.046, 49.297),
        "Replication": (-408.203, -174.788),
        "Lysis": (-169.399, -377.966),
    },
)
_CLEAN_CIRCULAR_OVERLAY_PLACES = {
    "tuckin-foreground": _TUCKIN_OVERLAY_PLACES,
    "tuckin-underlay": _TUCKIN_OVERLAY_PLACES,
    "spreadout-cover": (
        "0.0 0.0 1150.6913693999918 919.0425781251482",
        "translate(24.503799007763575,-50.55000000000007) translate(500.0,500.0)",
        {
            "Head genes": (272.84, -385.97),
            "Tail genes": (460.94, 133.359),
            "b2 region": (-14.25, 442.509),
            "Integration": (-242.674, 395.481),
            "Early left": (-471.243, 53.77),
            "Replication": (-444.477, -190.32),
            "Lysis": (-185.545, -413.99),
        },
    ),
}


@pytest.mark.parametrize("layout", list(_CLEAN_CIRCULAR_OVERLAY_PLACES))
def test_circular_overlay_region_labels_already_off_the_glyphs_keep_their_places(layout: str) -> None:
    root = ElementTree.fromstring(_lambda_circular_overlay(layout).tostring())
    view_box, slot_frame, anchors = _CLEAN_CIRCULAR_OVERLAY_PLACES[layout]
    (slot,) = [group for group in root.iter() if group.attrib.get("data-gbdraw-slot-id") == "regions"]
    drawn = {
        text.text: (float(text.attrib["x"]), float(text.attrib["y"]))
        for group in slot.iter()
        if group.attrib.get("data-gbdraw-annotation-label")
        for text in group.iter()
        if text.tag.endswith("text")
    }

    assert root.attrib["viewBox"] == view_box
    assert slot.attrib["transform"] == slot_frame
    assert drawn == {text: pytest.approx(anchor, abs=1e-3) for text, anchor in anchors.items()}


def _region_labels_close_on_one_ring(svg: str) -> list[tuple[str, str]]:
    """The pairs of region labels a drawn figure sets end to end on one ring, read as one phrase
    (``region_labels_close_on_one_ring``, one em of the larger font): each label's letters taken around its record's
    circle centre, the middle of its axis circle."""

    from gbdraw.render.drawers.circular.annotations import region_labels_close_on_one_ring
    from tests.utils.svg_figure import read_figure

    root = ElementTree.fromstring(svg)
    # A label is drawn in its annotation's group, or in front of the tracks in a group for that annotation.
    font_sizes = {
        group.attrib.get("data-gbdraw-region-label-for", group.attrib.get("id")): float(text.attrib["font-size"])
        for group in root.iter()
        if "data-gbdraw-region-label-for" in group.attrib or "data-gbdraw-annotation-mark" in group.attrib
        for text in group.iter("{http://www.w3.org/2000/svg}text")
    }
    figure = read_figure(svg)
    centres: dict[int | None, tuple[float, float]] = {}
    for paint in figure.paints:
        if paint.kind == "axis" and paint.record_index not in centres:
            xs = [x for outline in paint.outlines for x, _y in outline]
            ys = [y for outline in paint.outlines for _x, y in outline]
            centres[paint.record_index] = (0.5 * (min(xs) + max(xs)), 0.5 * (min(ys) + max(ys)))
    labels = [text for text in figure.texts if text.kind == "region-label"]

    def around(label, centre: tuple[float, float]):
        return [tuple((x - centre[0], y - centre[1]) for x, y in part) for part in label.parts]

    close: list[tuple[str, str]] = []
    for at, first in enumerate(labels):
        for second in labels[at + 1:]:
            if first.record_index != second.record_index:
                continue
            centre = centres.get(first.record_index) or centres[None if len(centres) != 1 else next(iter(centres))]
            em = max(font_sizes[first.key], font_sizes[second.key])
            if region_labels_close_on_one_ring(around(first, centre), around(second, centre), em):
                close.append((first.text, second.text))
    return close


@pytest.mark.parametrize("seed", [111, 146])
def test_generated_figures_set_no_two_region_labels_end_to_end_on_a_ring(seed: int) -> None:
    """Generated figures (``tests.utils.svg_figure_configs``) where two region labels stood end to end on one ring,
    less than an em apart, and read as one phrase ("operon CRISPR repeat island island" on seed 111, where clearing
    a mark had moved one beside the other). A place beside fewer such labels ranks before a nearer one, after the
    label overlaps and the marks met; the labels are drawn clear of each other's marks and letters too."""

    from tests.test_figure_invariants import _sub_area_violations
    from tests.utils.svg_figure import read_figure
    from tests.utils.svg_figure_configs import circular_figure_config, render_figure

    outcome = render_figure(circular_figure_config(seed))
    assert outcome.svg is not None, outcome.refusal_code
    assert _region_labels_close_on_one_ring(outcome.svg) == []
    assert _sub_area_violations("region labels", read_figure(outcome.svg)) == ()


def test_circular_region_labels_moved_along_their_bands_keep_a_reading_gap(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Ten bands of 600 bp and of 4 bp alternate on HmmtDNA: "region 4", moved along its band off the feature
    labels, stood end to end with "region 8" on its ring. It takes a place an em or more from every region label
    on its ring when one is as clear of labels and marks."""

    svg = _draw_alternating_bands(tmp_path, monkeypatch, range(10))
    assert _region_labels_close_on_one_ring(svg.read_text(encoding="utf-8")) == []


def test_a_filled_band_counts_the_stroke_past_its_drawn_ends_as_its_paint() -> None:
    """A filled band's outline is stroked all round, so past each drawn end it paints half the stroke. A label moved
    along its region stood 0.5 px on that stroke of a 4 bp band's end while the placer counted no mark met: the
    band's paint, which the labels keep off, reaches past both ends as far as it is drawn."""

    import numpy as np

    from gbdraw.annotations import LabelExtent, LabelSizing, annotation_track_params_from_mapping, layout_annotation_track, resolve_annotations
    from gbdraw.layout.circular_ink import CircularInkRing
    from gbdraw.render.drawers.circular.annotations import AnnotationRing, circular_annotation_track_ink

    record = SeqRecord(Seq("ACGT" * 2500), id="r1", name="r1")
    regions = (
        RegionAnnotation("a", CoordinateSpan(None, 3000, 3004), mark="band", style=RegionAnnotationStyle(fill="#cccccc")),
    )
    bundle = resolve_annotations((AnnotationSet("s", regions),), [record], mode="circular")
    params = annotation_track_params_from_mapping({"set_id": "s"})
    track = layout_annotation_track(
        "s", "s", bundle.annotations, record_lengths={0: 10000}, params=params,
        labels=LabelSizing(reach=_half_stroke_reach, font_size=10.0, extent=lambda *_: LabelExtent(0.0, 0.0, 10.0, drawn=True)), join_origin=True,
    )
    inks = circular_annotation_track_ink(
        track, record_index=0, record_length=10000, ring=AnnotationRing(200.0, 210.0, "outside"), params=params
    )

    (band,) = [ink for ink in inks if isinstance(ink, CircularInkRing)]
    middle = 0.5 * (band.band.inner_px + band.band.outer_px)
    # A quarter of a pixel of arc past each drawn end, inside the half stroke.
    past = 0.25 / (2.0 * math.pi * middle)
    for turn in (band.start_turn - past, band.end_turn + past):
        spans = [ink.spans(np.array([turn])) for ink in inks]
        assert any(inner[0] <= middle <= outer[0] for inner, outer in spans), turn


def test_a_place_less_covered_by_the_label_it_meets_ranks_before_one_beside_fewer_labels() -> None:
    """Of two places whose letters meet as many labels and as many other marks, the one whose letters the labels
    met cover less is taken, though it stands close beside more region labels on its ring: a label set on top of
    another reads as one label, or with it as a false one, worse than two labels end to end. Before, the place
    beside fewer labels was taken, and "region 20" was drawn over most of "region 16"."""

    from gbdraw.render.drawers.circular.annotations import _Cleared, _fewest, _Ranks

    covered = {"under": 50.0, "beside": 10.0}
    close = {"under": 0, "beside": 2}
    ranks = _Ranks(lambda label, *, most=None: 1, covered.__getitem__, lambda label, *, most=None: close[label])

    assert _fewest([_Cleared("under", 0)], ranks) == ((1, 0, 50.0, 0), _Cleared("under", 0))
    # A later place is kept only below the counts of the place found before it.
    assert _fewest([_Cleared("beside", 0)], ranks, below=(1, 0, 50.0, 0)) == ((1, 0, 10.0, 2), _Cleared("beside", 0))
    assert _fewest([_Cleared("under", 0)], ranks, below=(1, 0, 10.0, 2))[0] >= (1, 0, 10.0, 2)
    # As covered, the place beside fewer labels is taken.
    covered["beside"] = 50.0
    assert _fewest([_Cleared("beside", 0)], ranks, below=(1, 0, 50.0, 0))[0] >= (1, 0, 50.0, 0)


def test_circular_region_label_is_never_drawn_over_most_of_another(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Twenty-six bands of 600 bp and of 4 bp alternate on HmmtDNA with its feature labels outside. "region 20" had
    two places that met one label and no mark: one beside "region 16" with some of the letters overlapping, one on
    top of it, beside fewer labels; the second was taken, 94.5 % of the letters of "region 16" and 92.9 % of those
    of "region 20" were covered, and the two read as one label. No region label has 90 % or more of its letters
    under other labels."""

    from gbdraw.layout.text_geometry import convex_polygons_overlap_area
    from gbdraw.render.drawers.circular.annotations import label_ink_covered
    from tests.utils.svg_figure import read_figure

    svg = _draw_alternating_bands(tmp_path, monkeypatch, range(26))
    texts = read_figure(svg.read_text(encoding="utf-8")).texts
    shares = {}
    for label in texts:
        if label.kind != "region-label":
            continue
        area = sum(convex_polygons_overlap_area(part, part) for part in label.parts)
        under = label_ink_covered(label.parts, (part for other in texts if other is not label for part in other.parts))
        shares[label.text] = under / area
    assert len(shares) == 26
    assert max(shares.values()) < 0.9, max(shares.items(), key=lambda item: item[1])
