import re
import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import pytest
from xml.etree import ElementTree

from gbdraw.api import (
    AnnotationOptions,
    AnnotationSet,
    CoordinateSpan,
    HatchStyle,
    LinearDiagramOptions,
    LinearTrackOptions,
    RegionAnnotation,
    RegionAnnotationStyle,
    LinearMultiRecordOptions,
    LinearOutputOptions,
    parse_record_selector,
)
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.diagram import assemble_linear_diagram_from_records, build_linear_diagram
from gbdraw.core.text import dominant_baseline_shift_em, get_font_vertical_metrics, text_ink
from gbdraw.tracks import (
    LinearTrackSlot,
    normalize_linear_track_slots,
    parse_linear_track_slot,
)
from gbdraw.api.assembly_inputs import LinearAssemblyInputs


def test_linear_annotation_renderer_parses_typed_params() -> None:
    slot = parse_linear_track_slot("regions:annotations@set_id=s,h=24px,overflow=clip")
    assert slot.renderer == "annotations"
    assert slot.height is not None and slot.height.value == 24


def test_linear_annotation_track_renders_metadata_and_hatch() -> None:
    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    annotation = RegionAnnotation(
        "region",
        CoordinateSpan(None, 100, 300),
        label="Region",
        mark="band",
        style=RegionAnnotationStyle(fill="#88aaff", hatch=HatchStyle(cross=True)),
    )
    drawing = build_linear_diagram(
        [record],
        options=LinearDiagramOptions(
            annotations=AnnotationOptions(sets=(AnnotationSet("regions", (annotation,)),))
        ),
    )
    svg = drawing.tostring()
    assert 'data-gbdraw-annotation-id="region"' in svg
    assert "gbdraw-hatch-" in svg
    assert ">Region<" in svg


def test_linear_highlight_automatically_renders_behind_features() -> None:
    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    record.features = [
        SeqFeature(FeatureLocation(120, 250, strand=1), type="CDS")
    ]
    annotation = RegionAnnotation(
        "highlighted",
        CoordinateSpan(None, 100, 300),
        label="Highlighted region",
        mark="highlight",
    )
    drawing = build_linear_diagram(
        [record],
        options=LinearDiagramOptions(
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
        for element in elements
        if element.attrib.get("data-gbdraw-record-id") == "r1"
        and element.attrib.get("data-gbdraw-slot-renderer") == "features"
    )
    assert elements.index(highlight_group) < elements.index(record_group)
    highlight_rect = next(element for element in highlight_group if element.tag.endswith("rect"))
    assert float(highlight_rect.attrib["height"]) >= 14.0


def test_linear_mixed_annotation_set_splits_highlight_from_lane_marks() -> None:
    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    annotations = (
        RegionAnnotation("highlighted", CoordinateSpan(None, 100, 300), mark="highlight"),
        RegionAnnotation("bracketed", CoordinateSpan(None, 400, 600), mark="bracket"),
    )
    drawing = build_linear_diagram(
        [record],
        options=LinearDiagramOptions(
            annotations=AnnotationOptions(
                sets=(AnnotationSet("regions", annotations),)
            )
        ),
    )
    slots = {
        slot["slotId"]: slot
        for slot in drawing._gbdraw_track_slot_geometry["records"][0]["slots"]
    }

    assert slots["annotations_1"]["side"] == "above"
    assert slots["annotations_1_highlight"]["side"] == "overlay"


def test_linear_annotation_overlay_requires_anchor_and_consistent_z() -> None:
    annotation = LinearTrackSlot(
        "a", "annotations", side="overlay", z=1,
        params={"set_id": "s", "anchor_slot": "features", "layer": "foreground"},
    )
    feature = LinearTrackSlot("features", "features", side="overlay", z=0)
    normalized = normalize_linear_track_slots([feature, annotation])

    assert normalized[0].side == "overlay"
    assert normalized[0].reserve is True
    assert normalized[1].annotation is not None


def test_linear_annotation_overlay_rejects_unknown_anchor_in_complete_list() -> None:
    annotation = LinearTrackSlot(
        "a",
        "annotations",
        side="overlay",
        z=1,
        params={"set_id": "s", "anchor_slot": "missing", "layer": "foreground"},
    )

    with pytest.raises(ValueError, match="unknown anchor_slot='missing'"):
        normalize_linear_track_slots([annotation])


def test_linear_annotation_overlay_rejects_annotation_anchor() -> None:
    anchor = LinearTrackSlot(
        "base_notes",
        "annotations",
        side="above",
        z=0,
        params={"set_id": "base"},
    )
    annotation = LinearTrackSlot(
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
        normalize_linear_track_slots([anchor, annotation])


def test_linear_annotation_overlay_rejects_spacer_anchor() -> None:
    spacer = parse_linear_track_slot("space:spacer@side=above,h=12px")
    annotation = LinearTrackSlot(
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
        normalize_linear_track_slots([spacer, annotation])


def test_linear_annotation_cover_anchor_expands_overlay_to_feature_band() -> None:
    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    record.features = [
        SeqFeature(FeatureLocation(120, 250, strand=1), type="CDS")
    ]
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

    def band_height(cover_anchor: bool) -> float:
        drawing = assemble_linear_diagram_from_records(
            [record],
            LinearAssemblyInputs(
                cfg=apply_config_overrides(None, None),
                legend="none",
                selected_features_set=["CDS"],
                linear_track_slots=[
                    "features:features@side=overlay",
                    (
                        "regions:annotations@side=overlay,h=14px,set_id=regions,"
                        "anchor_slot=features,layer=foreground,padding_px=0,z=1,"
                        f"cover_anchor={'true' if cover_anchor else 'false'}"
                    ),
                ],
                linear_track_axis_index=0,
                annotation_options=annotation_options,
            ),
        )
        root = ElementTree.fromstring(drawing.tostring())
        group = next(
            element
            for element in root.iter()
            if element.attrib.get("data-gbdraw-annotation-id") == "band"
        )
        rect = next(element for element in group if element.tag.endswith("rect"))
        return float(rect.attrib["height"])

    uncovered_height = band_height(False)
    covered_height = band_height(True)
    assert uncovered_height == pytest.approx(11.76)
    assert covered_height > uncovered_height


# The region label font the placement scenarios below were laid out with. A region label without its own
# font takes the feature label font of the drawing (24 px on these short records).
_SCENARIO_LABEL_STYLE = RegionAnnotationStyle(label_font_size=10.0)


def _cover_anchor_drawing(
    track_layout: str, *, highlight: bool = True, slots: tuple[str, ...] = (), label: str | None = None
):
    record = SeqRecord(Seq("ACGT" * 600), id="rec1", name="rec1")
    record.features = [
        SeqFeature(FeatureLocation(120, 250, strand=1), type="CDS"),
        SeqFeature(FeatureLocation(400, 700, strand=-1), type="CDS"),
    ]
    tint = RegionAnnotation(
        "tint", CoordinateSpan(None, 100, 300), label=label, mark="highlight", style=_SCENARIO_LABEL_STYLE
    )
    return assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(
                None,
                {"labels.linear.scope": "none", "canvas.linear.track_layout": track_layout},
            ),
            legend="none",
            selected_features_set=["CDS"],
            annotation_options=AnnotationOptions(sets=(AnnotationSet("regions", (tint,)),)) if highlight else None,
            **{
                    "linear_track_slots": list(slots),
                    "linear_track_axis_index": sum("@side=above" in slot for slot in slots),
                }
                if slots
                else {},
        ),
    )


def _cover_anchor_geometry(drawing) -> dict[str, tuple[float, float] | float]:
    """Feature lanes, features origin, record body, and the drawn tint from the axis."""

    record = drawing._gbdraw_track_slot_geometry["records"][0]
    slots = {slot["slotId"]: slot for slot in record["slots"]}
    features = next(slot for slot in slots.values() if slot["renderer"] == "features")
    geometry: dict[str, tuple[float, float] | float] = {
        "lanes": (features["paintBand"]["topPx"], features["paintBand"]["bottomPx"]),
        "origin": float(features["resolvedOriginPx"]),
        "body": (record["recordBodyBand"]["topPx"], record["recordBodyBand"]["bottomPx"]),
    }
    root = ElementTree.fromstring(drawing.tostring())
    marks = [e for e in root.iter() if e.attrib.get("data-gbdraw-annotation-id") == "tint"]
    if not marks:
        return geometry
    overlay = next(slot for slot in slots.values() if slot["renderer"] == "annotations")
    geometry["plan"] = (overlay["paintBand"]["topPx"], overlay["paintBand"]["bottomPx"])
    parents = {child: parent for parent in root.iter() for child in parent}
    rect = next(element for element in marks[0].iter() if element.tag.endswith("rect"))
    top, element = float(rect.attrib["y"]), rect
    while element is not None:
        top += sum(
            float(value)
            for value in re.findall(r"translate\([^,]+,\s*([^)]+)\)", element.attrib.get("transform", ""))
        )
        element = parents.get(element)
    top -= float(record["axisYpx"])
    geometry["drawn"] = (top, top + float(rect.attrib["height"]))
    return geometry


_COVER_ANCHOR_SLOTS = (
    "features:features@side=below",
    "gc:dinucleotide_content@side=below",
    "regions:annotations@side=overlay,set_id=regions,padding_px=0,show_labels=false,"
    "anchor_slot=features,cover_anchor=true,layer=underlay,z=-1",
)


@pytest.mark.parametrize(
    ("track_layout", "slots"),
    [
        pytest.param("below", (), id="highlight-below"),
        pytest.param("above", (), id="highlight-above"),
        pytest.param("middle", (), id="highlight-middle"),
        pytest.param("middle", _COVER_ANCHOR_SLOTS, id="slot-list-features-below"),
        pytest.param(
            "middle",
            (_COVER_ANCHOR_SLOTS[0].replace("below", "above"), *_COVER_ANCHOR_SLOTS[1:]),
            id="slot-list-features-above",
        ),
        pytest.param(
            "middle",
            (_COVER_ANCHOR_SLOTS[0].replace("below", "overlay"), *_COVER_ANCHOR_SLOTS[1:]),
            id="slot-list-features-overlay",
        ),
    ],
)
def test_linear_cover_anchor_covers_the_feature_lanes_and_moves_nothing(
    track_layout: str, slots: tuple[str, ...]
) -> None:
    plain_slots = tuple(slot for slot in slots if not slot.startswith("regions:"))
    plain = _cover_anchor_geometry(
        _cover_anchor_drawing(track_layout, highlight=False, slots=plain_slots)
    )
    covered = _cover_anchor_geometry(_cover_anchor_drawing(track_layout, slots=slots))

    shift = covered["origin"] - plain["origin"]
    lanes = (plain["lanes"][0] + shift, plain["lanes"][1] + shift)
    # The tint covers the lanes as drawn (OV-474), and the plan records that band (OV-476).
    assert covered["drawn"] == pytest.approx(lanes, abs=1e-6)
    assert covered["plan"] == pytest.approx(lanes, abs=1e-6)
    # Its own nominal band reserves nothing: the lanes and the record stay where they were.
    assert shift == pytest.approx(0.0, abs=1e-6)
    assert covered["lanes"] == pytest.approx(plain["lanes"], abs=1e-6)
    assert covered["body"] == pytest.approx(plain["body"], abs=1e-6)


def _label_room(text: str, *, stroke_width: float = 1.5, label_offset: float = 4.0, font_size: float = 10.0) -> float:
    """The room a highlight's label takes beyond its lane: half the stroke, label_offset, the letters,
    and label_offset again beyond them (OV-844, review 1170 F1)."""

    ink = text_ink(text, "Arial")
    assert ink is not None
    return 0.5 * stroke_width + 2.0 * label_offset + (ink.top - ink.bottom) * font_size


@pytest.mark.parametrize(
    ("show_labels", "label", "room"),
    [
        pytest.param(False, "Region", 0.0, id="labels-off"),
        # Above an underlay, as for a span: the label's letters and their gap to the tint.
        pytest.param(True, "Region", _label_room("Region"), id="labelled"),
        # No label text, no room (OV-842).
        pytest.param(True, None, 0.0, id="no-label-text"),
    ],
)
def test_linear_cover_anchor_labels_keep_room_beyond_the_lanes(
    show_labels: bool, label: str | None, room: float
) -> None:
    slots = (
        "features:features@side=above",
        "gc:dinucleotide_content@side=below",
        _COVER_ANCHOR_SLOTS[2].replace("show_labels=false", f"show_labels={str(show_labels).lower()}"),
    )
    geometry = _cover_anchor_geometry(_cover_anchor_drawing("middle", slots=slots, label=label))

    assert geometry["drawn"] == pytest.approx(geometry["lanes"], abs=1e-6)
    assert geometry["body"][0] == pytest.approx(geometry["lanes"][0] - room)


@pytest.mark.parametrize("track_layout", ["below", "above"])
@pytest.mark.parametrize("tint", ["repeat_region", "highlight"])
def test_linear_cover_anchor_on_a_record_without_lane_features_stays_off_the_axis(
    track_layout: str, tint: str
) -> None:
    records = []
    for index, features in enumerate(([("CDS", 100, 900)], [])):
        record = SeqRecord(Seq("ACGT" * 600), id=f"r{index + 1}", name=f"r{index + 1}")
        record.annotations["molecule_type"] = "DNA"
        if tint == "repeat_region":
            features = [*features, ("repeat_region", 1000, 1400)]
        record.features = [SeqFeature(FeatureLocation(a, b, strand=1), type=kind) for kind, a, b in features]
        records.append(record)
    regions = tuple(
        RegionAnnotation(f"t{index}", CoordinateSpan(parse_record_selector(f"#{index}"), 50, 1200),
                         label="Reg", mark="highlight")
        for index in (1, 2)
    )
    drawing = assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            cfg=apply_config_overrides(
                None, {"labels.linear.scope": "none", "canvas.linear.track_layout": track_layout}
            ),
            legend="none",
            selected_features_set=["CDS", "repeat_region"],
            annotation_options=AnnotationOptions(sets=(AnnotationSet("regions", regions),)) if tint == "highlight" else None,
        ),
    )
    bands = [
        {slot["renderer"]: slot["paintBand"] for slot in record["slots"] if slot["paintBand"] is not None}
        for record in drawing._gbdraw_track_slot_geometry["records"]
    ]
    tints = [(band["annotations"]["topPx"], band["annotations"]["bottomPx"]) for band in bands]
    if tint == "repeat_region":
        # An underlay feature keeps the nominal lanes, so its tint covers them as on the first record.
        assert tints[1] == pytest.approx(tints[0])
        # ... and the tint is drawn there, not only planned there.
        root = ElementTree.fromstring(drawing.tostring())
        parents = {child: parent for parent in root.iter() for child in parent}
        for rect in root.iter():
            if rect.attrib.get("data-gbdraw-auto-feature-underlay") != "true":
                continue
            top, element = float(rect.attrib["y"]), rect
            while element is not None:
                top += sum(
                    float(value)
                    for value in re.findall(r"translate\([^,]+,\s*([^)]+)\)", element.attrib.get("transform", ""))
                )
                element = parents.get(element)
            top -= float(drawing._gbdraw_track_slot_geometry["records"][int(rect.attrib["data-gbdraw-record-index"])]["axisYpx"])
            drawn = (top, top + float(rect.attrib["height"]))
            assert drawn == pytest.approx((9.5, 54.5) if track_layout == "below" else (-54.5, -9.5))
    # Without lanes the tint keeps its own band on its side of the axis, clear of GC.
    if track_layout == "below":
        assert 0.0 < tints[1][0] and tints[1][1] <= bands[1]["dinucleotide_content"]["topPx"]
    else:
        assert tints[1][1] < 0.0


def test_linear_to_slot_span_covers_the_nominal_lanes_of_an_underlay_only_record() -> None:
    records = []
    for index, features in enumerate((("CDS", "repeat_region"), ("repeat_region",), ())):
        record = SeqRecord(Seq("ACGT" * 600), id=f"r{index + 1}", name=f"r{index + 1}")
        record.annotations["molecule_type"] = "DNA"
        record.features = [
            SeqFeature(FeatureLocation(100 + 900 * offset, 900 + 500 * offset, strand=1), type=kind)
            for offset, kind in enumerate(features)
        ]
        records.append(record)
    regions = tuple(
        RegionAnnotation(f"span{index}", CoordinateSpan(parse_record_selector(f"#{index}"), 50, 1200), mark="highlight")
        for index in (1, 2, 3)
    )
    drawing = assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            cfg=apply_config_overrides(None, {"labels.linear.scope": "none"}),
            legend="none",
            selected_features_set=["CDS", "repeat_region"],
            annotation_options=AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
            linear_track_slots=["features:features@side=below", "gc:dinucleotide_content@side=below", _span_slot()],
            linear_track_axis_index=0,
        ),
    )
    spans = [
        next((slot["paintBand"]["topPx"], slot["paintBand"]["bottomPx"]) for slot in record["slots"] if slot["slotId"] == "regions")
        for record in drawing._gbdraw_track_slot_geometry["records"]
    ]
    gc_top = next(
        slot["paintBand"]["topPx"]
        for slot in drawing._gbdraw_track_slot_geometry["records"][2]["slots"]
        if slot["slotId"] == "gc"
    )
    assert spans[1] == pytest.approx(spans[0])
    # A record without any lanes: the span keeps to the GC slot, from its top.
    assert spans[2][0] == pytest.approx(gc_top)


_MARKS = ("highlight", "band", "bracket", "line")


@pytest.mark.parametrize("layer", ["underlay", "foreground"])
@pytest.mark.parametrize("mark", _MARKS)
def test_linear_cover_anchor_without_lanes_keeps_the_label_rule_of_its_mark(mark: str, layer: str) -> None:
    def build(cover_anchor: bool):
        return _build_linear_span(
            *_FEATURES_BELOW_STACK,
            "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,"
            f"cover_anchor={str(cover_anchor).lower()},layer={layer},z={-1 if layer == 'underlay' else 1}",
            features=(),
            mark=mark,
        )

    covering, plain = build(True), build(False)
    (label,) = _span_label_marks(covering)

    # Without lanes there is nothing to span (OV-1158): the overlay keeps its own band, and its label
    # keeps label_offset from its own painted mark on its layer's side ...
    assert _ink_gap_to_mark(label) == pytest.approx(4.0, abs=1e-6)
    (plain_label,) = _span_label_marks(plain)
    above = label["ink"][3] <= label["mark"][0]
    assert above == (layer == "underlay")
    # ... as on an overlay that covers nothing, which stands its labels on its marks' side away from the lanes
    # below the axis (OV-3078): above them. A foreground overlay that covers its anchor keeps them below.
    assert plain_label["ink"][3] <= plain_label["mark"][0]
    if layer == "underlay":
        assert label["ink"] == pytest.approx(plain_label["ink"], abs=1e-9)
        assert _record_body(covering) == pytest.approx(_record_body(plain), abs=1e-9)


@pytest.mark.parametrize("layer", ["underlay", "foreground"])
@pytest.mark.parametrize("mark", _MARKS)
def test_linear_to_slot_span_without_bodies_keeps_the_label_rule_of_its_mark(mark: str, layer: str) -> None:
    depth = pd.DataFrame({"reference_name": ["rec1"] * 2400, "position": list(range(1, 2401)), "depth": [20.0] * 2400})
    drawing = _build_linear_span(
        "features:features@side=overlay",
        "depth:depth@side=below,track_index=0",
        "gc:dinucleotide_content@side=below",
        "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,to_slot=depth,"
        f"layer={layer},z={-1 if layer == 'underlay' else 1}",
        record_count=2,
        features=(),
        mark=mark,
        depth_track_tables=[[depth], [None]],
        depth_window=100,
        depth_step=100,
        layout=LinearMultiRecordOptions(multi_record_positions=("#1@1", "#2@2")),
    )
    labels = {label["text"]: label for label in _span_label_marks(drawing)}
    bands = _linear_bands(drawing, 0)

    # Record 1 has a Depth plot to span: its label keeps label_offset beyond it (OV-1156).
    box = _label_box(drawing, record_index=0)
    assert bands["depth"] is not None
    gap = bands["depth"][0] - box[1] if layer == "underlay" else box[0] - bands["depth"][1]
    assert gap == pytest.approx(4.0, abs=1e-6)
    # Record 2 has neither lanes nor depth: no span (OV-1158), the label follows its own mark.
    assert _linear_bands(drawing, 1)["depth"] is None
    assert _ink_gap_to_mark(labels["Span 2"]) == pytest.approx(4.0, abs=1e-6)


@pytest.mark.parametrize("layer", ["underlay", "foreground"])
@pytest.mark.parametrize("mark", _MARKS)
def test_linear_to_slot_span_without_bodies_reserves_its_label_room(mark: str, layer: str) -> None:
    depth = pd.DataFrame({"reference_name": ["rec1"] * 2400, "position": list(range(1, 2401)), "depth": [20.0] * 2400})

    def build(span: str, label_text: bool = True):
        return _build_linear_span(
            "features:features@side=overlay",
            "depth:depth@side=below,track_index=0",
            "gc:dinucleotide_content@side=below",
            f"regions:annotations@side=overlay,set_id=regions,anchor_slot=features,{span}"
            f"layer={layer},z={-1 if layer == 'underlay' else 1}",
            record_count=2,
            features=(),
            mark=mark,
            label_text=label_text,
            depth_track_tables=[[depth], [None]],
            depth_window=100,
            depth_step=100,
        )

    drawing = build("to_slot=depth,")
    gc = _linear_bands(drawing, 1)["gc"]

    # OV-1159 (Owner LP-D64, LP-D42): record 2 has nothing to span, so the overlay keeps its place and
    # its labels keep their room: no letters on the GC plot ...
    _assert_clear(_label_box(drawing, record_index=1), gc, "gc")
    # ... the same room as an overlay that covers nothing (OV-1171), on the side with label text only.
    if layer == "foreground":
        assert gc == pytest.approx(_linear_bands(build(""), 1)["gc"], abs=1e-9)
    else:
        assert gc == pytest.approx(_linear_bands(build("to_slot=depth,", label_text=False), 1)["gc"], abs=1e-9)


_DEPTH_ON_RECORD_1 = pd.DataFrame(
    {"reference_name": ["rec1"] * 2400, "position": list(range(1, 2401)), "depth": [20.0] * 2400}
)


def _bodyless_span(spec: str, *stack: str, label_text: bool = True, **kwargs: object):
    """Two records; record 2 has neither feature lanes nor depth, so the span has no body there."""

    return _build_linear_span(
        *stack,
        f"regions:annotations@side=overlay,set_id=regions,{spec}",
        record_count=2,
        features=(),
        label_text=label_text,
        depth_track_tables=[[_DEPTH_ON_RECORD_1], [None]],
        depth_window=100,
        depth_step=100,
        **kwargs,
    )


def _paint_band(drawing, slot_id: str, record_index: int) -> tuple[float, float]:
    """A slot's painted band from its record axis (a GC plot's includes its stroke)."""

    record = drawing._gbdraw_track_slot_geometry["records"][record_index]
    band = next(slot for slot in record["slots"] if slot["slotId"] == slot_id)["paintBand"]
    return band["topPx"], band["bottomPx"]


@pytest.mark.parametrize("mark", _MARKS)
def test_linear_underlay_span_without_bodies_keeps_its_labels_off_the_slot_on_their_side(mark: str) -> None:
    drawing = _bodyless_span(
        "anchor_slot=features,to_slot=depth,layer=underlay,z=-1",
        "gc:dinucleotide_content@side=above",
        "depth:depth@side=above,track_index=0",
        "features:features@side=overlay",
        mark=mark,
        axis_index=2,
    )
    box = _label_box(drawing, record_index=1)
    bands = _linear_bands(drawing, 1)

    # The labels lie above the overlay, where the GC plot is: it moves out to label_offset beyond them
    # (OV-1159 on the side above the axis).
    assert bands["depth"] is None
    assert box[0] - _paint_band(drawing, "gc", 1)[1] == pytest.approx(4.0, abs=1e-6)


_DEPTH_ANCHOR_STACK = (
    "features:features@side=overlay",
    "depth:depth@side=below,track_index=0",
    "gc:dinucleotide_content@side=below",
    "skew:dinucleotide_skew@side=below",
)


@pytest.mark.parametrize("layer", ["underlay", "foreground"])
@pytest.mark.parametrize("mark", _MARKS)
def test_linear_span_anchored_on_a_slot_without_data_keeps_its_labels_clear(mark: str, layer: str) -> None:
    z = f"layer={layer},z={-1 if layer == 'underlay' else 1}"
    drawing = _bodyless_span(f"anchor_slot=depth,to_slot=features,{z}", *_DEPTH_ANCHOR_STACK, mark=mark)
    swapped = _bodyless_span(f"anchor_slot=features,to_slot=depth,{z}", *_DEPTH_ANCHOR_STACK, mark=mark)
    box = _label_box(drawing, record_index=1)
    bands = _linear_bands(drawing, 1)

    # Record 2 has no depth: the span keeps to the features slot, and its letters stand where those of the span
    # anchored on that slot stand (OV-4328; the order of the two ids does not matter), label_offset from the GC plot.
    assert bands["depth"] is None
    assert box == _label_box(swapped, record_index=1)
    _assert_clear(box, bands["gc"], "gc")


_ABOVE_DEPTH_STACK = (
    "skew:dinucleotide_skew@side=above",
    "gc:dinucleotide_content@side=above",
    "depth:depth@side=above,track_index=0",
    "features:features@side=overlay",
)


@pytest.mark.parametrize("label_text", [True, False], ids=["labels", "no-text"])
@pytest.mark.parametrize("layer", ["underlay", "foreground"])
@pytest.mark.parametrize("mark", _MARKS)
@pytest.mark.parametrize("ends", [("features", "depth"), ("depth", "features")], ids=["features-depth", "depth-features"])
@pytest.mark.parametrize(
    ("stack", "axis_index"),
    [pytest.param(_DEPTH_ANCHOR_STACK, 0, id="below"), pytest.param(_ABOVE_DEPTH_STACK, 3, id="above")],
)
def test_linear_span_with_nothing_to_cover_reserves_its_mark_like_a_plain_overlay(
    stack: tuple[str, ...], axis_index: int, ends: tuple[str, str], mark: str, layer: str, label_text: bool
) -> None:
    anchor, to_slot = ends
    z = f"layer={layer},z={-1 if layer == 'underlay' else 1}"

    def build(spec: str):
        return _bodyless_span(spec, *stack, mark=mark, label_text=label_text, axis_index=axis_index)

    span, plain = build(f"anchor_slot={anchor},to_slot={to_slot},{z}"), build(f"anchor_slot={anchor},{z}")

    def slots(drawing) -> dict[str, dict[str, object]]:
        record = drawing._gbdraw_track_slot_geometry["records"][1]
        def local(value: object) -> object:
            # Record-axis-local values only: record 1 differs (its span has a body there).
            return {k: v for k, v in value.items() if not k.startswith("absolute")} if isinstance(value, dict) else value

        keys = ("resolvedOriginPx", "heightPx", "paintBand", "reserveBand")
        return {slot["slotId"]: {key: local(slot[key]) for key in keys} for slot in record["slots"]}

    if anchor == "depth":
        # Record 2 has no Depth row: a span anchored there keeps to its other end, the features slot, and is drawn
        # on record 2 exactly as the span anchored on that slot (OV-4328; the order of the two ids does not matter),
        # label room included. The checks below then hold for it as for that span.
        anchor, to_slot = to_slot, anchor
        swapped = build(f"anchor_slot={anchor},to_slot={to_slot},{z}")
        assert slots(span) == slots(swapped)
        plain = build(f"anchor_slot={anchor},{z}")
    # OV-1171: record 2 has neither lanes nor depth, so the span has nothing to cover there. It keeps its own
    # band and reserves it, with its labels, as a plain overlay on its anchor does ...
    if anchor == "features" and layer == "underlay" and label_text:
        # ... except that a plain overlay on the features slot drawn on the axis stands its labels below it on
        # either layer (OV-3223), while a span keeps its layer's side, above: each reserves the same label room
        # on its own side of the same band.
        own, plain_own = slots(span)["regions"], slots(plain)["regions"]
        assert (own["resolvedOriginPx"], own["heightPx"]) == (plain_own["resolvedOriginPx"], plain_own["heightPx"])
        band_top = float(own["resolvedOriginPx"])
        band_bottom = band_top + float(own["heightPx"])
        above, below = own["reserveBand"], plain_own["reserveBand"]
        assert (above["bottomPx"], below["topPx"]) == pytest.approx((band_bottom, band_top), abs=1e-9)
        assert band_top - above["topPx"] == pytest.approx(below["bottomPx"] - band_bottom, abs=1e-9)
        assert band_top - above["topPx"] > 0.0
    else:
        assert slots(span) == slots(plain)
    # ... so its mark lies over no slot but its anchor (no line across the GC or skew plot).
    regions = slots(span)["regions"]
    top = float(regions["resolvedOriginPx"])
    bottom = top + float(regions["heightPx"])
    for slot_id, slot in slots(span).items():
        band = slot["paintBand"]
        if slot_id in {"regions", anchor} or band is None:
            continue
        assert band["bottomPx"] <= top + 1e-6 or band["topPx"] >= bottom - 1e-6, (slot_id, band, (top, bottom))


def _depth_row_figure(annotation: str | None, features: tuple[tuple[int, int], ...], depth_on_record_2: bool = False):
    """Two records with a features and a Depth slot below the axis, depth rows for record 1 (and record 2 when
    ``depth_on_record_2``), and a highlight on each record in an overlay annotation slot of ``annotation`` (none
    without it)."""

    records = []
    for index in (1, 2):
        record = SeqRecord(Seq("ACGT" * 600), id=f"rec{index}", name=f"rec{index}")
        record.features = [SeqFeature(FeatureLocation(start, end, strand=1), type="CDS") for start, end in features]
        records.append(record)
    regions = tuple(
        RegionAnnotation(f"span{index}", CoordinateSpan(parse_record_selector(f"#{index}"), 100, 300), mark="highlight")
        for index in (1, 2)
    )
    depth_on_2 = _DEPTH_ON_RECORD_1.assign(reference_name="rec2") if depth_on_record_2 else None
    return assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            cfg=apply_config_overrides(None, {"labels.linear.scope": "none"}),
            legend="none",
            selected_features_set=["CDS"],
            linear_track_slots=[
                "features:features@side=below",
                "depth:depth@side=below,track_index=0",
                *(() if annotation is None else (f"regions:annotations@side=overlay,set_id=regions,padding_px=0,{annotation}",)),
            ],
            annotation_options=None if annotation is None else AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
            depth_track_tables=[[_DEPTH_ON_RECORD_1], [depth_on_2]],
            depth_window=100,
            depth_step=100,
        ),
    )


def _record_slot_geometry(drawing, record_index: int, *, without: str = "") -> dict[str, object]:
    """One record's body and each slot's place and bands from its axis (all but ``without``)."""

    record = drawing._gbdraw_track_slot_geometry["records"][record_index]
    keys = ("resolvedOriginPx", "heightPx", "paintBand", "reserveBand", "dataAvailable")

    def local(value: object) -> object:
        # Record-axis-local values only: the records lie at different places on the canvas.
        return {k: v for k, v in value.items() if not k.startswith("absolute")} if isinstance(value, dict) else value

    return {
        "body": local(record["recordBodyBand"]),
        **{
            slot["slotId"]: {key: local(slot[key]) for key in keys}
            for slot in record["slots"]
            if slot["slotId"] != without
        },
    }


def _drawn_highlight_and_band(drawing, record_index: int, slot_id: str) -> tuple[tuple[float, float], tuple[float, float]]:
    """A record's drawn ``regions`` highlight and the paint band of ``slot_id``, each (top, bottom) from its axis: the
    highlight from its ``<rect>`` on the canvas, moved to the axis by the band's own absolute and axis-local tops."""

    record = drawing._gbdraw_track_slot_geometry["records"][record_index]
    band = {slot["slotId"]: slot for slot in record["slots"]}[slot_id]["paintBand"]
    root = ElementTree.fromstring(drawing.tostring())
    span = [element for element in root.iter() if element.attrib.get("data-gbdraw-slot-id") == "regions"][record_index]
    rect = next(element for element in span.iter() if element.tag.endswith("rect"))
    canvas_y = sum(float(y) for y in re.findall(r"translate\([^,]+,([^)]+)\)", span.attrib["transform"]))
    top = canvas_y + float(rect.attrib["y"]) - (float(band["absoluteTopPx"]) - float(band["topPx"]))
    return (top, top + float(rect.attrib["height"])), (band["topPx"], band["bottomPx"])


def _drawn_annotation_ids(drawing) -> set[str]:
    root = ElementTree.fromstring(drawing.tostring())
    return {element.attrib["data-gbdraw-annotation-id"] for element in root.iter() if "data-gbdraw-annotation-id" in element.attrib}


@pytest.mark.parametrize("features", [((120, 250),), ()], ids=["features", "no-features"])
def test_linear_annotation_anchored_on_a_depth_slot_draws_nothing_on_a_record_without_its_rows(
    features: tuple[tuple[int, int], ...]
) -> None:
    drawing = _depth_row_figure("anchor_slot=depth,layer=underlay,z=-1", features)

    # OV-4328 (as in Circular): record 2 has no row of the Depth slot, so the annotation slot anchored on it has
    # nothing to draw on there: no mark, and no room (record 2 lies as in the figure without the annotation slot).
    assert _drawn_annotation_ids(drawing) == {"span1"}
    assert _record_slot_geometry(drawing, 1, without="regions") == _record_slot_geometry(
        _depth_row_figure(None, features), 1
    )
    # Record 1 has the row: its highlight is drawn on its Depth slot.
    drawn, depth = _drawn_highlight_and_band(drawing, 0, "depth")
    assert drawn[0] == pytest.approx(depth[0], abs=0.5) and drawn[1] == pytest.approx(depth[1], abs=0.5)


@pytest.mark.parametrize("annotation", ["anchor_slot=depth,layer=underlay,z=-1", "anchor_slot=features,to_slot=depth,layer=underlay,z=-1"])
def test_linear_annotation_naming_a_depth_slot_draws_on_every_record_with_its_rows(annotation: str) -> None:
    drawing = _depth_row_figure(annotation, ((120, 250),), depth_on_record_2=True)

    assert _drawn_annotation_ids(drawing) == {"span1", "span2"}
    assert _record_slot_geometry(drawing, 1) == _record_slot_geometry(drawing, 0)


def test_linear_span_to_a_depth_slot_covers_its_anchor_alone_on_a_record_without_its_rows() -> None:
    drawing = _depth_row_figure("anchor_slot=features,to_slot=depth,layer=underlay,z=-1", ((120, 250),))

    # The to_slot is dropped on record 2 (OV-4328): the highlight spans the feature lanes, top to bottom.
    assert _record_slot_geometry(drawing, 1)["depth"]["dataAvailable"] is False
    drawn, features = _drawn_highlight_and_band(drawing, 1, "features")
    assert drawn == pytest.approx(features, abs=1e-6)
    # Without lanes there either, it is drawn as the same annotation without to_slot (OV-1158).
    spanless = _depth_row_figure("anchor_slot=features,to_slot=depth,layer=underlay,z=-1", ())
    plain = _depth_row_figure("anchor_slot=features,layer=underlay,z=-1", ())
    assert _record_slot_geometry(spanless, 1) == _record_slot_geometry(plain, 1)


def _depth_frame(name: str) -> pd.DataFrame:
    return _DEPTH_ON_RECORD_1.assign(reference_name=name)


def _regions_figure(
    annotation: str | None,
    regions_by_record: dict[int, tuple[tuple[int, int], ...]],
    *,
    depth_on: tuple[int, ...] = (1,),
    padding: str = "0",
    labels: bool = False,
    legend_label: str | None = None,
    depth_slots: int = 1,
    side: str = "overlay",
):
    """Two records with one CDS each, a features slot and ``depth_slots`` Depth slots below the axis (tracks 0, 1,
    ...), depth rows of every track on the records ``depth_on`` (1-based), and the highlights ``regions_by_record`` in
    an annotation slot on ``side`` of ``annotation`` (none without it)."""

    records = []
    for index in (1, 2):
        record = SeqRecord(Seq("ACGT" * 600), id=f"rec{index}", name=f"rec{index}")
        record.features = [SeqFeature(FeatureLocation(120, 250, strand=1), type="CDS")]
        records.append(record)
    regions = tuple(
        RegionAnnotation(
            f"r{record}_{k}",
            CoordinateSpan(parse_record_selector(f"#{record}"), start, end),
            mark="highlight",
            label=f"L{record}{k}" if labels else "",
            legend_label=legend_label,
        )
        for record, spans in regions_by_record.items()
        for k, (start, end) in enumerate(spans)
    )
    depth_ids = ["depth", *(f"depth{track}" for track in range(1, depth_slots))]
    return assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            cfg=apply_config_overrides(None, {"labels.linear.scope": "none"}),
            legend="none" if legend_label is None else "right",
            selected_features_set=["CDS"],
            linear_track_slots=[
                "features:features@side=below",
                *(f"{slot_id}:depth@side=below,track_index={track}" for track, slot_id in enumerate(depth_ids)),
                *(
                    ()
                    if annotation is None
                    else (
                        "regions:annotations@side="
                        + f"{side},set_id=regions,padding_px={padding}"
                        + (f",{annotation}" if annotation else ""),
                    )
                ),
            ],
            annotation_options=None if annotation is None else AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
            depth_track_tables=[
                [_depth_frame(f"rec{index}") if index in depth_on else None for _track in depth_ids] for index in (1, 2)
            ],
            depth_window=100,
            depth_step=100,
        ),
    )


_ON_DEPTH = "anchor_slot=depth,layer=underlay,z=-1"
_OVERLAPPING_ON_RECORD_2 = {1: ((100, 300),), 2: ((100, 300), (150, 350), (200, 400))}


@pytest.mark.parametrize(
    ("padding", "labels"), [("0", False), ("2", True)], ids=["padding-0", "labels"]
)
def test_linear_regions_of_a_record_without_the_anchor_rows_keep_the_other_records_as_they_are(
    padding: str, labels: bool
) -> None:
    drawing = _regions_figure(_ON_DEPTH, _OVERLAPPING_ON_RECORD_2, padding=padding, labels=labels)
    with_rows = _regions_figure(_ON_DEPTH, _OVERLAPPING_ON_RECORD_2, padding=padding, labels=labels, depth_on=(1, 2))

    # Record 2 has no Depth row: its three regions are drawn nowhere, but the slot's lanes, label room and height
    # are packed with them, as where record 2 has the row, so record 1 is drawn the same (OV-4328).
    assert _drawn_annotation_ids(drawing) == {"r1_0"}
    assert _record_slot_geometry(drawing, 0) == _record_slot_geometry(with_rows, 0)
    assert _record_slot_geometry(drawing, 1, without="regions") == _record_slot_geometry(
        _regions_figure(None, {}), 1
    )


@pytest.mark.parametrize("padding", ["0", "2"])
def test_linear_annotation_slot_whose_regions_all_lie_on_records_without_the_anchor_rows_draws(padding: str) -> None:
    drawing = _regions_figure(_ON_DEPTH, {2: ((100, 300),)}, padding=padding)

    # The figure draws (OV-4328: with padding 0 it stopped with a ValueError); record 2 draws no mark.
    assert _drawn_annotation_ids(drawing) == set()
    assert _record_slot_geometry(drawing, 1, without="regions") == _record_slot_geometry(
        _regions_figure(None, {}), 1
    )


def test_linear_legend_lists_a_region_only_where_some_record_draws_it() -> None:
    def legend_text(drawing) -> str:
        root = ElementTree.fromstring(drawing.tostring())
        return " ".join(element.text or "" for element in root.iter() if element.tag.endswith("text"))

    # A region on a record without rows of its anchor is drawn nowhere: the Legend has no row for it ...
    assert "Island XYZ" not in legend_text(_regions_figure(_ON_DEPTH, {2: ((100, 300),)}, legend_label="Island XYZ"))
    # ... while one of the same label that record 1 draws keeps it.
    both = _regions_figure(_ON_DEPTH, {1: ((100, 300),), 2: ((100, 300),)}, legend_label="Island XYZ")
    assert "Island XYZ" in legend_text(both)


def test_linear_span_between_two_depth_slots_without_rows_draws_nothing_on_that_record() -> None:
    spec = "anchor_slot=depth,to_slot=depth1,layer=underlay,z=-1"
    drawing = _regions_figure(spec, {1: ((100, 300),), 2: ((100, 300),)}, depth_slots=2)

    # Neither end has rows on record 2 (OV-4328): nothing to draw on, as an overlay on one empty Depth slot.
    assert _drawn_annotation_ids(drawing) == {"r1_0"}
    regions = _record_slot_geometry(drawing, 1)["regions"]
    assert regions["paintBand"] is None
    assert regions["reserveBand"]["topPx"] == regions["reserveBand"]["bottomPx"]
    assert _record_slot_geometry(drawing, 1, without="regions") == _record_slot_geometry(
        _regions_figure(None, {}, depth_slots=2), 1
    )


@pytest.mark.parametrize("depth_on", [(1,), (1, 2)], ids=["one-record", "both-records"])
@pytest.mark.parametrize(
    ("annotation", "side"),
    [
        (_ON_DEPTH, "overlay"),
        ("anchor_slot=features,layer=underlay,z=-1", "overlay"),
        ("anchor_slot=depth,to_slot=features,layer=underlay,z=-1", "overlay"),
        ("", "below"),
    ],
    ids=["on-depth", "on-features", "span", "below"],
)
def test_linear_auto_height_annotation_slot_with_no_extent_reserves_nothing(
    annotation: str, side: str, depth_on: tuple[int, ...]
) -> None:
    drawing = _regions_figure(annotation, {}, depth_on=depth_on, side=side)

    # OV-4631: an empty set with padding_px=0 needs no height; the figure draws as without the slot.
    without = _regions_figure(None, {}, depth_on=depth_on)
    for record_index in (0, 1):
        assert _record_slot_geometry(drawing, record_index, without="regions") == _record_slot_geometry(
            without, record_index
        )


def _span_slot(
    spec: str = "anchor_slot=features,to_slot=gc,layer=underlay,z=-1",
    *,
    labels: bool = False,
    padding_px: float | None = 0,
) -> str:
    """An annotation overlay slot; ``padding_px=None`` keeps the default padding (2)."""

    padding = "" if padding_px is None else f"padding_px={padding_px},"
    return (
        f"regions:annotations@side=overlay,set_id=regions,{padding}"
        f"show_labels={str(labels).lower()},{spec}"
    )


_SPAN_STACK = (
    "features:features@side=overlay",
    "gc:dinucleotide_content@side=below",
    "skew:dinucleotide_skew@side=below",
)


def _build_linear_span(
    *slots: str | LinearTrackSlot,
    record_count: int = 1,
    features: tuple[tuple[int, int], ...] = ((120, 250),),
    overrides: dict[str, object] | None = None,
    label_text: bool = True,
    mark: str = "highlight",
    style: RegionAnnotationStyle | None = None,
    axis_index: int = 0,
    layout: LinearMultiRecordOptions | None = None,
    **kwargs: object,
):
    records = []
    for index in range(1, record_count + 1):
        record = SeqRecord(Seq("ACGT" * 600), id=f"rec{index}", name=f"rec{index}")
        record.features = [
            SeqFeature(FeatureLocation(start, end, strand=1), type="CDS")
            for start, end in features
        ]
        records.append(record)
    annotations = AnnotationOptions(
        sets=(
            AnnotationSet(
                "regions",
                tuple(
                    RegionAnnotation(
                        f"span{index}",
                        CoordinateSpan(parse_record_selector(f"#{index}"), 100, 300),
                        label=f"Span {index}" if label_text else None,
                        mark=mark,
                        style=style or _SCENARIO_LABEL_STYLE,
                    )
                    for index in range(1, record_count + 1)
                ),
            ),
        )
    )
    return assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            cfg=apply_config_overrides(None, {"labels.linear.scope": "none", **(overrides or {})}),
            legend="none",
            selected_features_set=["CDS"],
            linear_track_slots=list(slots),
            linear_track_axis_index=axis_index,
            annotation_options=annotations,
            **kwargs,
        ),
        layout=layout,
    )


@pytest.mark.parametrize(
    ("slots", "painted"),
    [
        # A foreground overlay written before a row of its z that it covers paints over it (OV-3184).
        (
            ("features:features@side=overlay", _span_slot("anchor_slot=features,to_slot=skew,layer=foreground,z=1"),
             "gc:dinucleotide_content@side=below,z=1", "skew:dinucleotide_skew@side=below"),
            ["features", "skew", "gc", "regions"],
        ),
        # An underlay written after a row of its z that it covers paints under it.
        (
            ("features:features@side=overlay,z=1", "gc:dinucleotide_content@side=below",
             _span_slot("anchor_slot=features,to_slot=skew,layer=underlay,z=0"),
             "skew:dinucleotide_skew@side=below,z=1"),
            ["regions", "gc", "features", "skew"],
        ),
    ],
)
def test_linear_overlay_paints_on_its_layer_side_of_every_row_of_its_z(slots, painted) -> None:
    root = ElementTree.fromstring(_build_linear_span(*slots).tostring())
    ids: list[str] = []
    for element in root.iter():
        slot_id = element.attrib.get("data-gbdraw-slot-id")
        if slot_id is not None and slot_id not in ids:
            ids.append(slot_id)
    assert ids == painted


def _linear_bands(drawing, record_index: int = 0) -> dict[str, tuple[float, float] | None]:
    """Each slot's band from its record axis, and the drawn ``span`` rectangle.

    The band of a features slot is its lanes; of a GC content or skew slot, the
    plot height around its baseline; of a Depth slot, the plot below its origin.
    """

    record = drawing._gbdraw_track_slot_geometry["records"][record_index]
    slots = {slot["slotId"]: slot for slot in record["slots"]}
    bands: dict[str, tuple[float, float] | None] = {}
    for slot_id, slot in slots.items():
        origin, height = float(slot["resolvedOriginPx"]), float(slot["heightPx"])
        if not slot["dataAvailable"]:
            bands[slot_id] = None
        elif slot["renderer"] == "features":
            bands[slot_id] = (slot["paintBand"]["topPx"], slot["paintBand"]["bottomPx"])
        elif slot["renderer"] in {"depth", "annotations"}:
            bands[slot_id] = (origin, origin + height)
        else:
            bands[slot_id] = (origin - 0.5 * height, origin + 0.5 * height)

    def group_y(element) -> float:
        return float(re.findall(r"translate\([^,]+,([^)]+)\)", element.attrib["transform"])[-1])

    # Every record draws its regions and gc groups, in record order.
    root = ElementTree.fromstring(drawing.tostring())
    span_group, gc_group = (
        [element for element in root.iter() if element.attrib.get("data-gbdraw-slot-id") == slot_id][
            record_index
        ]
        for slot_id in ("regions", "gc")
    )
    rect = next((element for element in span_group.iter() if element.tag.endswith("rect")), None)
    if rect is not None:
        axis_y = group_y(gc_group) - float(slots["gc"]["resolvedOriginPx"])
        top = group_y(span_group) + float(rect.attrib["y"]) - axis_y
        bands["drawn"] = (top, top + float(rect.attrib["height"]))
    return bands


def test_linear_annotation_to_slot_spans_from_one_slot_band_to_the_other() -> None:
    bands = _linear_bands(_build_linear_span(*_SPAN_STACK, _span_slot()))

    hull = (bands["features"][0], bands["gc"][1])
    # The GC slot lies below the feature lanes (they meet: a deviation GC track keeps no room past its band).
    assert bands["features"][1] <= bands["gc"][0]
    assert bands["regions"] == pytest.approx(hull)
    assert bands["drawn"] == pytest.approx(hull)

    across = _linear_bands(
        _build_linear_span(
            *_SPAN_STACK, _span_slot("anchor_slot=gc,to_slot=skew,layer=underlay,z=-1")
        )
    )
    assert across["drawn"] == pytest.approx((across["gc"][0], across["skew"][1]))


@pytest.mark.parametrize(
    "spec",
    [
        "anchor_slot=gc,to_slot=features,layer=underlay,z=-1",
        "anchor_slot=features,to_slot=gc,layer=underlay,z=-1,cover_anchor=true",
        "anchor_slot=features,to_slot=gc,layer=underlay,z=-1,h=3px",
        "anchor_slot=features,to_slot=gc,layer=underlay,z=-1,h=200px",
        "anchor_slot=features,to_slot=gc,layer=foreground,z=1",
    ],
)
def test_linear_annotation_to_slot_ignores_order_cover_anchor_and_own_height(spec: str) -> None:
    reference = _linear_bands(_build_linear_span(*_SPAN_STACK, _span_slot()))
    bands = _linear_bands(_build_linear_span(*_SPAN_STACK, _span_slot(spec)))

    assert bands["drawn"] == pytest.approx(reference["drawn"])
    assert {key: bands[key] for key in ("features", "gc", "skew")} == {
        key: reference[key] for key in ("features", "gc", "skew")
    }


def test_linear_annotation_to_slot_padding_shrinks_both_edges() -> None:
    bands = _linear_bands(
        _build_linear_span(
            *_SPAN_STACK,
            "regions:annotations@side=overlay,set_id=regions,padding_px=4,show_labels=false,"
            "anchor_slot=features,to_slot=gc,layer=underlay,z=-1",
        )
    )

    assert bands["drawn"] == pytest.approx((bands["features"][0] + 4.0, bands["gc"][1] - 4.0))


@pytest.mark.parametrize(
    ("spec", "message"),
    [
        ("anchor_slot=features,to_slot=missing,layer=underlay,z=-1", "references unknown to_slot='missing'"),
        ("anchor_slot=features,to_slot=off,layer=underlay,z=-1", "references unknown to_slot='off'"),
        ("anchor_slot=features,to_slot=space,layer=underlay,z=-1", "to_slot 'space' has no drawable band"),
        ("anchor_slot=features,to_slot=notes,layer=underlay,z=-1", "cannot use annotation slot 'notes' as to_slot"),
        ("anchor_slot=features,to_slot=gc,layer=underlay,z=0", "must have z less than anchor 'features'"),
        ("anchor_slot=features,to_slot=low,layer=underlay,z=-1", "must have z less than to_slot 'low'"),
        ("anchor_slot=low,to_slot=features,layer=underlay,z=-1", "must have z less than anchor 'low'"),
        ("anchor_slot=features,to_slot=high,layer=foreground,z=1", "must have z greater than to_slot 'high'"),
        ("anchor_slot=features,to_slot=,layer=underlay,z=-1", "to_slot cannot be empty"),
        ("anchor_slot=features,to_slot=features,layer=underlay,z=-1", "to_slot must name a slot other than its anchor_slot 'features'"),
    ],
)
def test_linear_annotation_to_slot_reference_errors(spec: str, message: str) -> None:
    slots = [
        parse_linear_track_slot(text)
        for text in (
            "features:features@side=overlay",
            "gc:dinucleotide_content",
            "off:dinucleotide_skew@enabled=false",
            "space:spacer@h=8px",
            "notes:annotations@set_id=regions",
            "low:depth@z=-2",
            "high:dinucleotide_skew@nt=AT,z=2",
        )
    ]

    with pytest.raises(ValueError, match=f"annotation .*slot 'regions'.*{message}|^{message}"):
        normalize_linear_track_slots([*slots, parse_linear_track_slot(_span_slot(spec))])


def test_linear_annotation_to_slot_requires_overlay_side() -> None:
    slot = LinearTrackSlot(
        "regions", "annotations", side="above", params={"set_id": "regions", "to_slot": "gc"}
    )

    with pytest.raises(ValueError, match="annotation slot 'regions' uses to_slot without side=overlay"):
        normalize_linear_track_slots([parse_linear_track_slot("gc:dinucleotide_content"), slot])


@pytest.mark.parametrize("spanning", [False, True])
def test_linear_overlay_annotation_reads_slot_references_in_any_key_case(spanning: bool) -> None:
    def bands(anchor_key: str, to_key: str) -> dict[str, tuple[float, float] | None]:
        params: dict[str, object] = {
            "set_id": "regions",
            "layer": "underlay",
            "show_labels": False,
            anchor_key: "gc",
        }
        if spanning:
            params[to_key] = "skew"
        overlay = LinearTrackSlot("regions", "annotations", side="overlay", z=-1, params=params)
        return _linear_bands(
            _build_linear_span(*(parse_linear_track_slot(text) for text in _SPAN_STACK), overlay)
        )

    assert bands("Anchor_Slot", "To_Slot") == bands("anchor_slot", "to_slot")


def test_linear_annotation_to_slot_covers_every_feature_lane() -> None:
    overlapping = ((100, 900), (500, 1500), (700, 1700))
    slots = (*_SPAN_STACK, _span_slot())
    flat = _linear_bands(_build_linear_span(*slots, features=overlapping))
    stacked = _linear_bands(
        _build_linear_span(
            *slots,
            features=overlapping,
            overrides={"canvas.resolve_overlaps": True, "canvas.strandedness": False},
        )
    )

    assert stacked["features"][1] - stacked["features"][0] > flat["features"][1] - flat["features"][0]
    assert stacked["drawn"] == pytest.approx((stacked["features"][0], stacked["gc"][1]))


def test_linear_annotation_to_slot_follows_a_features_slot_off_the_axis() -> None:
    stack = ("features:features@side=below", "gc:dinucleotide_content@side=below")
    # A second overlay on the features slot reserves its own band and pushes that slot away from the axis.
    pushing = (
        "pin:annotations@side=overlay,set_id=regions,show_labels=false,h=40px,"
        "anchor_slot=features,layer=underlay,z=-2"
    )

    def features_origin(drawing) -> float:
        slots = drawing._gbdraw_track_slot_geometry["records"][0]["slots"]
        return float(next(slot for slot in slots if slot["slotId"] == "features")["resolvedOriginPx"])

    plain = _build_linear_span(*stack, _span_slot())
    pushed = _build_linear_span(*stack, pushing, _span_slot())
    shift = features_origin(pushed) - features_origin(plain)
    bands = _linear_bands(pushed)

    assert shift > 0
    assert bands["drawn"] == pytest.approx((_linear_bands(plain)["features"][0] + shift, bands["gc"][1]))


def _label_box(drawing, slot_id: str = "regions", record_index: int = 0) -> tuple[float, float]:
    """The vertical box of a slot's drawn labels' painted letters from the record axis."""

    record = drawing._gbdraw_track_slot_geometry["records"][record_index]
    root = ElementTree.fromstring(drawing.tostring())
    parents = {child: parent for parent in root.iter() for child in parent}
    axis_y = float(record["axisYpx"])
    boxes = [
        (ink[1] - axis_y, ink[3] - axis_y)
        for group in root.iter()
        if group.attrib.get("data-gbdraw-annotation-track-id") == slot_id
        and group.attrib.get("data-gbdraw-record-index") == str(record_index)
        for text in group.iter()
        if text.tag.endswith("text") and (text.text or "").strip()
        for ink in (_text_ink_box(text, parents),)
    ]
    assert boxes, f"no {slot_id} labels drawn on record {record_index}"
    return min(top for top, _ in boxes), max(bottom for _, bottom in boxes)


def _assert_clear(box: tuple[float, float], band: tuple[float, float], name: str, gap: float = 4.0) -> None:
    """The letters keep at least ``gap`` (label_offset) from ``band``; touching fails."""

    assert box[1] <= band[0] - gap + 1e-6 or box[0] >= band[1] + gap - 1e-6, (
        f"labels {box} within {gap} of {name} {band}"
    )


def _record_body(drawing, record_index: int = 0) -> tuple[float, float]:
    band = drawing._gbdraw_track_slot_geometry["records"][record_index]["recordBodyBand"]
    return band["topPx"], band["bottomPx"]


_FEATURES_BELOW_STACK = (
    "features:features@side=below",
    "gc:dinucleotide_content@side=below",
    "skew:dinucleotide_skew@side=below",
)

_LABELLED_SPANS = [
    # Review F4: labels below the lanes, where GC starts.
    pytest.param(
        _FEATURES_BELOW_STACK,
        "anchor_slot=features,cover_anchor=true,layer=foreground,z=1",
        ("features",),
        id="cover-anchor-labels-before-gc",
    ),
    # Labels above the lanes, where the axis line is.
    pytest.param(
        _FEATURES_BELOW_STACK,
        "anchor_slot=features,cover_anchor=true,layer=underlay,z=-1",
        (),
        id="cover-anchor-labels-before-axis",
    ),
    pytest.param(
        _SPAN_STACK,
        "anchor_slot=features,to_slot=gc,layer=foreground,z=1",
        ("features", "gc"),
        id="to-slot-labels-before-skew",
    ),
    pytest.param(
        _SPAN_STACK,
        "anchor_slot=gc,to_slot=skew,layer=underlay,z=-1",
        ("features",),
        id="to-slot-labels-before-lanes",
    ),
]


@pytest.mark.parametrize(("stack", "spec", "unmoved"), _LABELLED_SPANS)
def test_linear_span_labels_keep_clear_of_the_next_slot_and_the_axis(
    stack: tuple[str, ...], spec: str, unmoved: tuple[str, ...]
) -> None:
    plain = _build_linear_span(*stack, _span_slot(spec))
    labelled = _build_linear_span(*stack, _span_slot(spec, labels=True))
    box = _label_box(labelled)
    bands = _linear_bands(labelled)
    plain_bands = _linear_bands(plain)

    # The next slot, or the axis line, moves out of the labels (OV-843).
    covered = {
        value for key, value in (part.split("=") for part in spec.split(",")) if key in {"anchor_slot", "to_slot"}
    }
    for slot_id, band in bands.items():
        if slot_id not in {"regions", "drawn", *covered} and band is not None:
            _assert_clear(box, band, slot_id)
    if "features:features@side=below" in stack:
        # Nothing lies above the axis line there without labels: the record body starts at the line.
        axis_top = _record_body(plain)[0]
        _assert_clear(box, (axis_top, -axis_top), "axis")
    # Only on the side with label text; the span still covers its slots.
    for slot_id in unmoved:
        assert bands[slot_id] == pytest.approx(plain_bands[slot_id])
    assert bands["drawn"] == pytest.approx(bands["regions"])
    assert _record_body(labelled)[0] <= box[0] and box[1] <= _record_body(labelled)[1]


@pytest.mark.parametrize(("stack", "spec", "unmoved"), _LABELLED_SPANS)
def test_linear_span_without_label_text_keeps_no_label_room(
    stack: tuple[str, ...], spec: str, unmoved: tuple[str, ...]
) -> None:
    del unmoved
    labels_off = _build_linear_span(*stack, _span_slot(spec))
    no_text = _build_linear_span(*stack, _span_slot(spec, labels=True), label_text=False)

    assert _linear_bands(no_text) == _linear_bands(labels_off)
    assert _record_body(no_text) == pytest.approx(_record_body(labels_off))


def test_linear_plain_overlay_labels_keep_their_room_on_the_anchor() -> None:
    spec = "anchor_slot=gc,layer=foreground,z=1"
    plain = _linear_bands(_build_linear_span(*_SPAN_STACK, _span_slot(spec)))
    drawing = _build_linear_span(*_SPAN_STACK, _span_slot(spec, labels=True))
    labelled = _linear_bands(drawing)

    # An overlay that spans nothing reserves its labels on its anchor, as before: GC stays, skew moves.
    assert labelled["gc"] == pytest.approx(plain["gc"])
    assert labelled["skew"][0] > plain["skew"][0]
    _assert_clear(_label_box(drawing), labelled["skew"], "skew")


def test_linear_highlight_labels_keep_off_the_axis_in_the_below_layout() -> None:
    record = SeqIO.read(Path(__file__).parent / "test_inputs" / "AP027078.gb", "genbank")

    def build(label: str | None):
        crispr = RegionAnnotation("crispr", CoordinateSpan(None, 20000, 40000), label=label, mark="highlight")
        return assemble_linear_diagram_from_records(
            [record],
            LinearAssemblyInputs(
                cfg=apply_config_overrides(
                    None, {"labels.linear.scope": "none", "canvas.linear.track_layout": "below"}
                ),
                legend="none",
                selected_features_set=["CDS", "rRNA", "tRNA"],
                annotation_options=AnnotationOptions(sets=(AnnotationSet("regions", (crispr,)),)),
            ),
        )

    # Without label text nothing lies above the axis line, so the record body starts at the line.
    axis_top = _record_body(build(None))[0]
    box = _label_box(build("CRISPR-Cas"), slot_id="annotations_1")

    # The label sits below the axis line with label_offset (4) between them, and the lanes move only
    # that far (default CLI path, OV-843; far side of OV-844).
    assert box[0] == pytest.approx(-axis_top + 4.0)


@pytest.mark.parametrize(
    ("spec", "moved"),
    [
        pytest.param("anchor_slot=features,to_slot=gc,layer=underlay,z=-1", (), id="ends-at-record-top"),
        pytest.param("anchor_slot=gc,to_slot=skew,layer=underlay,z=-1", ("gc", "skew"), id="ends-inside-record"),
    ],
)
def test_linear_annotation_to_slot_labels_keep_room_beyond_the_outermost_slot(
    spec: str, moved: tuple[str, ...]
) -> None:
    def build(labels: bool):
        drawing = _build_linear_span(*_SPAN_STACK, _span_slot(spec, labels=labels), record_count=2)
        return drawing, [_linear_bands(drawing, index) for index in range(2)]

    plain, plain_bands = build(False)
    labelled, labelled_bands = build(True)

    for index in range(2):
        box = _label_box(labelled, record_index=index)
        plain_top, plain_bottom = _record_body(plain, index)
        top, bottom = _record_body(labelled, index)
        shift = labelled_bands[index]["skew"][0] - plain_bands[index]["skew"][0]
        if moved:
            # The labels lie between the lanes and GC: the slots below them move out, the lanes stay.
            assert 0.0 < shift <= _label_room("Span 1")
            for slot_id in moved:
                assert labelled_bands[index][slot_id] == pytest.approx(
                    (plain_bands[index][slot_id][0] + shift, plain_bands[index][slot_id][1] + shift)
                )
            assert labelled_bands[index]["features"] == pytest.approx(plain_bands[index]["features"])
            _assert_clear(box, labelled_bands[index]["features"], "features")
            assert labelled_bands[index]["drawn"] == pytest.approx(
                (labelled_bands[index]["gc"][0], labelled_bands[index]["skew"][1])
            )
            assert (top, bottom) == pytest.approx((plain_top, plain_bottom + shift))
        else:
            # At the record top no slot moves; the label room beyond the lane edge (padding_px 0)
            # joins the record body above an underlay span.
            assert labelled_bands[index].keys() == plain_bands[index].keys()
            for slot_id, band in plain_bands[index].items():
                # Float noise only: the record moves by the room, the bands come back to the same place.
                assert labelled_bands[index][slot_id] == (None if band is None else pytest.approx(band, abs=1e-9))
            assert (top, bottom) == pytest.approx((plain_top - _label_room("Span 1"), plain_bottom))


def _translation(element, parents) -> tuple[float, float]:
    x = y = 0.0
    while element is not None:
        for dx, dy in re.findall(r"translate\(([^,)]+),\s*([^)]+)\)", element.attrib.get("transform", "")):
            x, y = x + float(dx), y + float(dy)
        element = parents.get(element)
    return x, y


def _text_ink_box(text, parents) -> tuple[float, float, float, float]:
    """The box of a drawn text's painted letters (min x, min y, max x, max y) in canvas units."""

    family = text.attrib["font-family"].split(",")[0].strip("'\" ")
    size = float(text.attrib.get("font-size", 10.0))
    ink = text_ink(text.text or "", family)
    metrics = get_font_vertical_metrics(family)
    assert ink is not None and metrics is not None
    shift = dominant_baseline_shift_em(text.attrib.get("dominant-baseline", "auto"), metrics)
    assert shift is not None
    dx, dy = _translation(text, parents)
    share = {"start": 0.0, "middle": 0.5, "end": 1.0}[text.attrib.get("text-anchor", "start")]
    origin = dx + float(text.attrib["x"]) - share * ink.advance * size
    baseline = dy + float(text.attrib["y"]) + shift * size
    return (
        origin + ink.left * size,
        baseline - ink.top * size,
        origin + ink.right * size,
        baseline - ink.bottom * size,
    )


def _span_label_marks(drawing) -> list[dict[str, object]]:
    """Each drawn annotation label: its ink box, its mark's painted band and x range, and the feature
    labels' ink boxes and leader lines of the figure, all in canvas units."""

    root = ElementTree.fromstring(drawing.tostring())
    parents = {child: parent for parent in root.iter() for child in parent}

    def tag(element) -> str:
        return element.tag.rsplit("}", 1)[-1]

    feature_inks = [
        (text.text, _text_ink_box(text, parents))
        for text in root.iter()
        if tag(text) == "text" and text.attrib.get("data-label-feature-id")
    ]
    leaders = []
    for line in root.iter():
        if tag(line) == "line" and line.attrib.get("data-label-feature-id"):
            dx, dy = _translation(line, parents)
            leaders.append(
                (
                    dx + float(line.attrib["x1"]),
                    dy + float(line.attrib["y1"]),
                    dx + float(line.attrib["x2"]),
                    dy + float(line.attrib["y2"]),
                )
            )
    labels: list[dict[str, object]] = []
    for group in root.iter():
        if not group.attrib.get("data-gbdraw-annotation-label"):
            continue
        dx, dy = _translation(group, parents)
        tops: list[float] = []
        bottoms: list[float] = []
        spans: list[tuple[float, float]] = []
        for element in group:
            name = tag(element)
            stroked = element.attrib.get("stroke", "none") != "none"
            half_stroke = 0.5 * float(element.attrib.get("stroke-width", 0.0)) if stroked else 0.0
            if name == "rect":
                x, y = float(element.attrib["x"]), float(element.attrib["y"])
                tops.append(dy + y - half_stroke)
                bottoms.append(dy + y + float(element.attrib["height"]) + half_stroke)
                spans.append((dx + x, dx + x + float(element.attrib["width"])))
            elif name == "line":
                x1, x2 = float(element.attrib["x1"]), float(element.attrib["x2"])
                y1, y2 = float(element.attrib["y1"]), float(element.attrib["y2"])
                # A horizontal stroke is half its width thick each way; a vertical butt-capped one ends at its ends.
                pad = half_stroke if y1 == y2 or element.attrib.get("stroke-linecap") in {"round", "square"} else 0.0
                tops.append(dy + min(y1, y2) - pad)
                bottoms.append(dy + max(y1, y2) + pad)
                if y1 == y2:
                    spans.append((dx + min(x1, x2), dx + max(x1, x2)))
            elif name == "path":
                ys = [float(value) for value in re.findall(r"[-0-9.eE]+,([-0-9.eE]+)", element.attrib["d"])]
                tops.append(dy + min(ys) - half_stroke)
                bottoms.append(dy + max(ys) + half_stroke)
        for text in (element for element in group if tag(element) == "text"):
            labels.append(
                {
                    "text": text.text,
                    "ink": _text_ink_box(text, parents),
                    "mark": (min(tops), max(bottoms)),
                    "spans": sorted(spans),
                    "span": (min(start for start, _ in spans), max(end for _, end in spans)),
                    "feature_inks": feature_inks,
                    "leaders": leaders,
                }
            )
    assert labels, "no annotation labels drawn"
    return labels


def _ink_gap_to_mark(label: dict[str, object]) -> float:
    left, top, right, bottom = label["ink"]
    mark_top, mark_bottom = label["mark"]
    return mark_top - bottom if bottom <= 0.5 * (mark_top + mark_bottom) else top - mark_bottom


@pytest.mark.parametrize("text", ["rRNA genes", "IRb"])
@pytest.mark.parametrize(
    ("track_layout", "slots"),
    [
        # Labels above an underlay highlight: the descender side faces the tint.
        pytest.param("above", (), id="highlight-above"),
        # Labels above the tint, toward the axis line.
        pytest.param("below", (), id="highlight-below"),
        # Labels below a foreground span: the cap side faces the tint.
        pytest.param(
            "middle",
            (*_SPAN_STACK, _span_slot("anchor_slot=features,to_slot=gc,layer=foreground,z=1", labels=True)),
            id="to-slot-foreground",
        ),
    ],
)
def test_linear_span_label_ink_keeps_label_offset_clear_of_its_mark(
    track_layout: str, slots: tuple[str, ...], text: str
) -> None:
    style = RegionAnnotationStyle(stroke_width=0.6, label_offset=4.0)
    record = SeqRecord(Seq("ACGT" * 600), id="rec1", name="rec1")
    record.features = [SeqFeature(FeatureLocation(120, 250, strand=1), type="CDS")]
    tint = RegionAnnotation("tint", CoordinateSpan(None, 100, 1300), label=text, mark="highlight", style=style)
    drawing = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(
                None, {"labels.linear.scope": "none", "canvas.linear.track_layout": track_layout}
            ),
            legend="none",
            selected_features_set=["CDS"],
            annotation_options=AnnotationOptions(sets=(AnnotationSet("regions", (tint,)),)),
            **{"linear_track_slots": list(slots), "linear_track_axis_index": 0} if slots else {},
        ),
    )

    (label,) = _span_label_marks(drawing)
    # The painted letters keep label_offset clear of the tint's stroke (OV-844), descenders included.
    assert _ink_gap_to_mark(label) == pytest.approx(4.0, abs=1e-6)


def _product_drawing(
    records: list[SeqRecord],
    overrides: dict[str, object],
    regions: tuple[RegionAnnotation, ...],
    layout: LinearMultiRecordOptions | None = None,
):
    """CDS-only records with their region annotations, assembled as the CLI and the Web assemble them
    (``build_linear_diagram``: once more when a region label asks a feature label for a new row)."""

    return build_linear_diagram(
        records,
        options=LinearDiagramOptions(
            config_overrides=overrides,
            selected_features_set=["CDS"],
            annotations=AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
            output=LinearOutputOptions(legend="none"),
        ),
        layout=layout,
    )


def _leader_zone_drawing(*, feature_names: tuple[str, ...], track_layout: str = "above"):
    """A tint over features whose labels sit in rows above the lanes, with leaders under the tint label."""

    record = SeqRecord(Seq("ACGT" * 1500), id="rec1", name="rec1")
    record.features = [
        SeqFeature(
            FeatureLocation(2800 + 90 * index, 2830 + 90 * index, strand=1),
            type="CDS",
            qualifiers={"product": [name]},
        )
        for index, name in enumerate(feature_names)
    ]
    tint = RegionAnnotation(
        "tint",
        CoordinateSpan(None, 1000, 5000),
        label="Region of interest",
        mark="highlight",
        style=_SCENARIO_LABEL_STYLE,
    )
    return _product_drawing([record], {"labels.linear.scope": "all", "canvas.linear.track_layout": track_layout}, (tint,))


def test_linear_span_label_moves_along_its_span_off_feature_leaders_and_labels() -> None:
    (label,) = _span_label_marks(
        _leader_zone_drawing(feature_names=("hypothetical protein", "ribosomal protein S7", "tRNA-Leu"))
    )
    left, top, right, bottom = label["ink"]

    # No leader runs through the label's letters and no feature label overlaps them (OV-845).
    assert not [
        leader
        for leader in label["leaders"]
        if min(leader[0], leader[2]) <= right
        and max(leader[0], leader[2]) >= left
        and min(leader[1], leader[3]) < bottom
        and max(leader[1], leader[3]) > top
    ]
    assert not [
        name
        for name, box in label["feature_inks"]
        if box[0] < right and box[2] > left and box[1] < bottom and box[3] > top
    ]
    # It stays over its own span.
    assert label["span"][0] <= left and right <= label["span"][1]


def test_linear_span_label_without_conflicts_stays_at_its_label_position() -> None:
    (label,) = _span_label_marks(_leader_zone_drawing(feature_names=()))
    left, _top, right, _bottom = label["ink"]

    # Centred on its span, as before (LP-D41: placements without a defect stay).
    assert 0.5 * (left + right) == pytest.approx(0.5 * sum(label["span"]), abs=0.5)


@pytest.mark.parametrize("track_layout", ["above", "below"])
@pytest.mark.parametrize(
    "style",
    [
        pytest.param(RegionAnnotationStyle(), id="bracket-tick"),
        pytest.param(RegionAnnotationStyle(line_cap="none"), id="bracket-no-cap"),
        pytest.param(RegionAnnotationStyle(stroke_width=3.0), id="bracket-thick"),
    ],
)
@pytest.mark.parametrize("mark", ["highlight", "band", "bracket", "line"])
def test_linear_annotation_label_keeps_label_offset_from_the_painted_mark(
    mark: str, style: RegionAnnotationStyle, track_layout: str
) -> None:
    """Every mark kind: label_offset from its painted edge (rect and stroke, caps, line stroke) to the letters."""

    record = SeqRecord(Seq("ACGT" * 600), id="rec1", name="rec1")
    record.features = [SeqFeature(FeatureLocation(120, 250, strand=1), type="CDS")]
    region = RegionAnnotation("region", CoordinateSpan(None, 100, 1300), label="rRNA genes", mark=mark, style=style)
    drawing = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(
                None, {"labels.linear.scope": "none", "canvas.linear.track_layout": track_layout}
            ),
            legend="none",
            selected_features_set=["CDS"],
            annotation_options=AnnotationOptions(sets=(AnnotationSet("regions", (region,)),)),
        ),
    )

    (label,) = _span_label_marks(drawing)
    assert _ink_gap_to_mark(label) == pytest.approx(style.label_offset, abs=1e-6)


def _slot_paint(drawing, slot_id: str, record_index: int = 0) -> tuple[float, float]:
    slot = next(
        slot
        for slot in drawing._gbdraw_track_slot_geometry["records"][record_index]["slots"]
        if slot["slotId"] == slot_id
    )
    return slot["paintBand"]["topPx"], slot["paintBand"]["bottomPx"]


def _real_record_tint(file_name: str, start: int, end: int, label: str | None, track_layout: str):
    record = SeqIO.read(Path(__file__).parent / "test_inputs" / file_name, "genbank")
    tint = RegionAnnotation("tint", CoordinateSpan(None, start, end), label=label, mark="highlight")
    return assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(
                None, {"labels.linear.scope": "none", "canvas.linear.track_layout": track_layout}
            ),
            legend="none",
            selected_features_set=["CDS", "rRNA", "tRNA"],
            annotation_options=AnnotationOptions(sets=(AnnotationSet("regions", (tint,)),)),
        ),
    )


@pytest.mark.parametrize("track_layout", ["above", "below"])
@pytest.mark.parametrize(
    ("file_name", "start", "end", "label"),
    [
        pytest.param("NC_001879.gbk", 86687, 112029, "IRb", id="tobacco-IRb"),
        pytest.param("AP027078.gb", 20000, 40000, "CRISPR-Cas", id="hepatoplasma-CRISPR"),
    ],
)
def test_linear_highlight_label_keeps_label_offset_on_both_sides(
    file_name: str, start: int, end: int, label: str, track_layout: str
) -> None:
    labelled = _real_record_tint(file_name, start, end, label, track_layout)
    (drawn,) = _span_label_marks(labelled)
    box = _label_box(labelled, slot_id="annotations_1")

    # Own side: the tint's stroke (OV-844).
    assert _ink_gap_to_mark(drawn) == pytest.approx(4.0, abs=1e-6)
    # Far side (review 1170 F1): the axis line in `below` (the record body of the unlabelled figure starts
    # at its lower edge, mirrored), the record's top edge in `above`.
    if track_layout == "below":
        axis_bottom = -_record_body(_real_record_tint(file_name, start, end, None, track_layout))[0]
        assert box[0] - axis_bottom == pytest.approx(4.0, abs=1e-6)
    else:
        assert box[0] - _record_body(labelled)[0] == pytest.approx(4.0, abs=1e-6)


@pytest.mark.parametrize(
    ("stack", "spec", "next_slot"),
    [
        pytest.param(
            _SPAN_STACK, "anchor_slot=features,to_slot=gc,layer=foreground,z=1", "skew", id="to-slot-then-skew"
        ),
        pytest.param(
            _FEATURES_BELOW_STACK,
            "anchor_slot=features,cover_anchor=true,layer=foreground,z=1",
            "gc",
            id="cover-anchor-then-gc",
        ),
    ],
)
def test_linear_span_label_keeps_label_offset_from_the_next_slot(
    stack: tuple[str, ...], spec: str, next_slot: str
) -> None:
    drawing = _build_linear_span(*stack, _span_slot(spec, labels=True))
    (drawn,) = _span_label_marks(drawing)
    box = _label_box(drawing)

    assert _ink_gap_to_mark(drawn) == pytest.approx(4.0, abs=1e-6)
    # The next slot's paint starts label_offset beyond the letters (review 1170 F1).
    assert _slot_paint(drawing, next_slot)[0] - box[1] == pytest.approx(4.0, abs=1e-6)


_COVERING_SPANS = [
    pytest.param(_SPAN_STACK, "anchor_slot=features,to_slot=gc,layer=foreground,z=1", "skew", id="to-slot-below"),
    pytest.param(_SPAN_STACK, "anchor_slot=gc,to_slot=skew,layer=underlay,z=-1", "features", id="to-slot-above"),
    pytest.param(
        _FEATURES_BELOW_STACK, "anchor_slot=features,cover_anchor=true,layer=foreground,z=1", "gc", id="cover-below"
    ),
    pytest.param(
        _FEATURES_BELOW_STACK, "anchor_slot=features,cover_anchor=true,layer=underlay,z=-1", None, id="cover-above"
    ),
]


@pytest.mark.parametrize(
    ("padding_px", "stroke_width"),
    [
        # The default padding holds the default stroke: the letters keep label_offset from the span edge.
        pytest.param(None, 1.5, id="default-padding"),
        # Without padding a highlight's stroke passes the span edge by half its width.
        pytest.param(0, 1.5, id="no-padding"),
        # A stroke wider than twice the padding: a highlight passes the edge; a band only once the stroke
        # is wider than 2 * padding_px + 0.16 lane heights, a bracket or line only once it is wider than
        # a lane plus 2 * padding_px, which these spans' lanes are too tall for.
        pytest.param(None, 10.0, id="wide-stroke"),
    ],
)
@pytest.mark.parametrize("mark", _MARKS)
@pytest.mark.parametrize(("stack", "spec", "next_slot"), _COVERING_SPANS)
def test_linear_span_label_stays_outside_every_slot_it_covers(
    stack: tuple[str, ...],
    spec: str,
    next_slot: str | None,
    mark: str,
    padding_px: float | None,
    stroke_width: float,
) -> None:
    def build(labels: bool):
        return _build_linear_span(
            *stack,
            _span_slot(spec, labels=labels, padding_px=padding_px),
            mark=mark,
            style=RegionAnnotationStyle(stroke_width=stroke_width),
        )

    drawing = build(True)
    box = _label_box(drawing)
    bands = _linear_bands(drawing)
    covered = {
        value for key, value in (part.split("=") for part in spec.split(",")) if key in {"anchor_slot", "to_slot"}
    }
    (label,) = _span_label_marks(drawing)
    axis_y = float(drawing._gbdraw_track_slot_geometry["records"][0]["axisYpx"])
    mark_top, mark_bottom = (edge - axis_y for edge in label["mark"])
    span_top, span_bottom = bands["regions"]
    above = box[1] <= span_top

    # Whatever the mark, the letters keep label_offset outside every covered slot (OV-1156) ...
    for slot_id in covered:
        _assert_clear(box, bands[slot_id], slot_id)
    # ... from the span edge, or from the mark's paint where it really passes that edge (review 1176):
    # a highlight's stroke beyond the padding; a bracket or line on these tall lanes stays inside.
    edge_gap = span_top - box[1] if above else box[0] - span_bottom
    paint_gap = mark_top - box[1] if above else box[0] - mark_bottom
    assert min(edge_gap, paint_gap) == pytest.approx(4.0, abs=1e-6)
    if mark in {"bracket", "line"}:
        assert edge_gap == pytest.approx(4.0, abs=1e-6)
    if mark == "highlight":
        passes = max(0.0, 0.5 * stroke_width - (2.0 if padding_px is None else padding_px))
        assert edge_gap == pytest.approx(4.0 + passes, abs=1e-6)
    # And label_offset from what lies beyond them.
    if next_slot is not None:
        far = _slot_paint(drawing, next_slot)
        assert min(abs(far[0] - box[1]), abs(box[0] - far[1])) == pytest.approx(4.0, abs=1e-6)
    else:
        # Below the axis line: without label text the record body starts at the line.
        axis_top = _record_body(build(False))[0]
        assert box[0] == pytest.approx(-axis_top + 4.0, abs=1e-6)


def test_linear_hmmtdna_highlight_span_labels_keep_label_offset_from_the_covered_gc_plot() -> None:
    """The figure of review 1174: rRNA genes and Control region below a features-to-GC highlight span."""

    record = SeqIO.read(Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk", "genbank")
    style = RegionAnnotationStyle(stroke_width=0.6)
    regions = (
        RegionAnnotation("rrna", CoordinateSpan(None, 648, 3229), label="rRNA genes", mark="highlight", style=style),
        RegionAnnotation(
            "control", CoordinateSpan(None, 16024, 16569), label="Control region", mark="highlight", style=style
        ),
    )
    drawing = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(None, {"labels.linear.scope": "all"}),
            legend="none",
            selected_features_set=["CDS", "rRNA", "tRNA"],
            annotation_options=AnnotationOptions(sets=(AnnotationSet("regions", regions),)),
            linear_track_slots=[
                *_SPAN_STACK,
                _span_slot("anchor_slot=features,to_slot=gc,layer=foreground,z=5", labels=True, padding_px=None),
            ],
            linear_track_axis_index=0,
        ),
    )
    gc_bottom = _linear_bands(drawing)["gc"][1]
    axis_y = float(drawing._gbdraw_track_slot_geometry["records"][0]["axisYpx"])

    # Before OV-1156 the letters kept label_offset from the tint inside the span, 2.3 px from the GC plot.
    for label in _span_label_marks(drawing):
        assert label["ink"][1] - axis_y - gc_bottom == pytest.approx(4.0, abs=1e-6), label["text"]


@pytest.mark.parametrize("mark", ["band", "bracket"])
def test_linear_span_label_place_ignores_the_overlays_own_height(mark: str) -> None:
    spec = "anchor_slot=features,to_slot=gc,layer=foreground,z=1"
    plain = _build_linear_span(*_SPAN_STACK, _span_slot(spec, labels=True), mark=mark)
    tall = _build_linear_span(*_SPAN_STACK, _span_slot(f"{spec},h=150", labels=True), mark=mark)

    # With to_slot the overlay's own h is not read: not for the label, not for its room (OV-1156).
    assert _label_box(tall) == pytest.approx(_label_box(plain), abs=1e-6)
    assert _slot_paint(tall, "skew") == pytest.approx(_slot_paint(plain, "skew"), abs=1e-6)


def _six_kb_drawing(
    region: RegionAnnotation, features: tuple[tuple[int, int, str], ...], overrides: dict[str, object] | None = None
):
    record = SeqRecord(Seq("ACGT" * 1500), id="rec1", name="rec1", annotations={"topology": "circular"})
    record.features = [
        SeqFeature(FeatureLocation(start, end, strand=1), type="CDS", qualifiers={"product": [name]})
        for start, end, name in features
    ]
    return _product_drawing(
        [record], {"labels.linear.scope": "all", "canvas.linear.track_layout": "above", **(overrides or {})}, (region,)
    )


def _leaders_through(label: dict[str, object]) -> list[tuple[float, float, float, float]]:
    left, top, right, bottom = label["ink"]
    return [
        leader
        for leader in label["leaders"]
        if min(leader[0], leader[2]) <= right
        and max(leader[0], leader[2]) >= left
        and min(leader[1], leader[3]) < bottom
        and max(leader[1], leader[3]) > top
    ]


def test_linear_label_of_an_origin_wrapping_region_stays_over_its_marks() -> None:
    region = RegionAnnotation(
        "origin", CoordinateSpan(None, 5800, 300, wraps_origin=True), label="Origin region", mark="highlight"
    )
    features = (
        (20, 50, "photosystem II protein D1"),
        (60, 90, "ribosomal protein S7"),
        (5850, 5880, "tRNA-Leu"),
        (5900, 5930, "maturase K"),
    )
    (label,) = _span_label_marks(_six_kb_drawing(region, features))
    centre = 0.5 * (label["ink"][0] + label["ink"][2])

    # Its centre stays over one of its two marks, never over the sequence between them (review 1170 F4).
    assert len(label["spans"]) == 2
    assert any(start <= centre <= end for start, end in label["spans"])


def test_linear_label_wider_than_its_region_moves_off_a_leader() -> None:
    region = RegionAnnotation(
        "narrow",
        CoordinateSpan(None, 2900, 3200),
        label="A long label for a short region",
        mark="highlight",
        style=_SCENARIO_LABEL_STYLE,
    )
    (label,) = _span_label_marks(_six_kb_drawing(region, ((2905, 2925, "tRNA-Leu"),)))
    centre = 0.5 * (label["ink"][0] + label["ink"][2])

    # Wider than its mark, it still moves off the leader under its default place, centre over the mark (F5).
    assert label["ink"][2] - label["ink"][0] > label["span"][1] - label["span"][0]
    assert not _leaders_through(label)
    assert label["span"][0] <= centre <= label["span"][1]


def _leader_rise(svg: str, text: str) -> float:
    """How far the leader of the feature label ``text`` reaches from its feature (its lines' y extent)."""

    root = ElementTree.fromstring(svg)
    feature = next(item.attrib["data-label-feature-id"] for item in root.iter() if item.tag.endswith("text") and item.text == text)
    ys = [
        float(line.attrib[key])
        for line in root.iter()
        if line.tag.endswith("line") and line.attrib.get("data-label-feature-id") == feature
        and line.attrib["y1"] != line.attrib["y2"]
        for key in ("y1", "y2")
    ]
    return max(ys) - min(ys)


def test_linear_label_without_a_clear_place_moves_the_feature_label_off_it_and_comes_in_front() -> None:
    """The only places clear of the tRNA-Leu leader put the letters on the record name (OV-1157). At the
    default place they meet the tRNA-Leu underline, which belongs to its letters and which no backing may
    cover: tRNA-Leu moves to a new row (LP-D82 (b)), and the label, then over its leader only, is drawn above
    the record's leader lines on a white rounded box at 70 % opacity, where the leader behind it is no conflict."""

    # 18 px: since labels hold their drawn box, a 10 px label without the underline sits 7.7 px under the
    # tRNA-Leu letters, so its box clears them and the plain variant below would have no conflict to keep.
    region = RegionAnnotation(
        "control",
        CoordinateSpan(None, 1, 300),
        label="Mitochondrial control region",
        mark="highlight",
        style=RegionAnnotationStyle(label_font_size=18.0),
    )
    drawing = _six_kb_drawing(region, ((190, 210, "tRNA-Leu"),))
    svg = drawing.tostring()
    root = ElementTree.fromstring(svg)
    parents = {child: parent for parent in root.iter() for child in parent}
    name = _text_ink_box(next(text for text in root.iter() if text.tag.endswith("text") and text.text == "rec1"), parents)

    assert not drawing._gbdraw_linear_label_fit.records and _region_label_crossings(svg) == []
    ((target, rect, text),) = _front_labels(svg)
    left, top, right, bottom = _text_ink_box(text, parents)
    assert text.text == "Mitochondrial control region" and text.attrib["font-size"] == "18.0"
    assert right <= name[0] or left >= name[2] or bottom <= name[1] or top >= name[3]
    # tRNA-Leu took a row above the one it has with the region far from it.
    far = _six_kb_drawing(
        RegionAnnotation(
            "control",
            CoordinateSpan(None, 4000, 4300),
            label="Mitochondrial control region",
            mark="highlight",
            style=RegionAnnotationStyle(label_font_size=18.0),
        ),
        ((190, 210, "tRNA-Leu"),),
    )
    assert _leader_rise(svg, "tRNA-Leu") > _leader_rise(far.tostring(), "tRNA-Leu")
    # Without an underline or a box (OV-1357) "Region B with a very long label0" keeps its default place and
    # tRNA-Ser long name 3 takes a new row off its letters, as in the default figure, but lower; "Ra label1" then
    # comes in front, where it moves tRNA-Ser long name 1 to row 1. Measured where its backing is drawn, it now
    # finds that row, so the taller figure has no conflict where the one without it drew letters over letters.
    default, messages = _region_case("no_clear_place_without_a_box", style=RegionAnnotationStyle())
    plain, plain_messages = _region_case(
        "no_clear_place_without_a_box",
        {"labels.linear.line": "none", "labels.linear.protection": "halo"},
        style=RegionAnnotationStyle(),
    )
    assert messages == [] and [text.text for _target, _rect, text in _front_labels(default.tostring())] == ["Ra label1"]
    assert [record.fit.region_overlaps for record in plain._gbdraw_linear_label_fit.records] == []
    assert plain_messages == [] and _region_label_crossings(plain.tostring()) == []
    assert [text.text for _target, _rect, text in _front_labels(plain.tostring())] == ["Ra label1"]
    assert _leader_rise(default.tostring(), "tRNA-Ser long name 3") > _leader_rise(plain.tostring(), "tRNA-Ser long name 3")
    assert (rect.attrib["fill"], rect.attrib["fill-opacity"]) == ("#ffffff", "0.7")
    assert float(rect.attrib["rx"]) == pytest.approx(0.18 * 18.0)
    # The annotation's own group keeps its box and draws no second copy of the letters.
    (item,) = [group for group in root.iter() if group.attrib.get("id") == target]
    assert item.attrib["data-gbdraw-annotation-label"] == "Mitochondrial control region"
    assert not [child for child in item.iter() if child.tag.endswith("text")]
    # The front layer comes after every leader line of the record.
    order = list(root.iter())
    front = next(element for element in order if element.attrib.get("data-gbdraw-region-label-for"))
    leaders = [element for element in order if element.tag.endswith("line") and element.attrib.get("data-label-feature-id")]
    assert leaders and all(order.index(line) < order.index(front) for line in leaders)


_REGION_STYLE = RegionAnnotationStyle(stroke="#7b68b5", stroke_width=0.6, fill="#7b68b5", fill_opacity=0.2)
# OV-1155 cases (Step 0, LP-D80 study): (start, end, product, strand) features and (start, end, label) regions.
_REGION_CASES = {
    # Two region labels around 1230-1260: drawn with the plain region style, "Ra label0" comes in front over the
    # cytochrome b 0 leader only, and cytochrome b 0, which "Region B with a very long label1" meets, moves to a new
    # row on top, not under that backing.
    "backing_over_an_underline": (((1250, 1265, "cytochrome b 0", 1), (1750, 1765, "NADH dehydrogenase subunit 4L 1", 1),
                                   (1775, 1790, "cytochrome b 2", 1), (2525, 2540, "NADH dehydrogenase subunit 4L 3", 1),
                                   (3000, 3300, "photosystem II protein D1", 1)),
                                  ((1230, 1250, "Ra label0", {"label_offset": 6}),
                                   (1240, 1260, "Region B with a very long label1", {"label_offset": 60})), 10.0),
    # Two region labels around 1550-1900; only the cytochrome b 2 leader runs through the letters of "Region B with a
    # very long label1", whose backing would reach the top of the cytochrome b 0 white box just under them.
    "backing_over_a_box": (((1125, 1140, "cytochrome b 0", 1), (1275, 1290, "NADH dehydrogenase subunit 4L 1", 1),
                            (1700, 1715, "cytochrome b 2", 1), (3000, 3300, "photosystem II protein D1", 1)),
                           ((1880, 1900, "Rc0", {"label_offset": 24}),
                            (1550, 1570, "Region B with a very long label1", {"label_offset": 45})), 10.0),
    # Two region labels around 1550-1860; with an underline, feature labels move to other rows and "Ra label1" comes
    # in front; without one or a box, a label keeps its conflict.
    "no_clear_place_without_a_box": (((875, 890, "tRNA-Ser long name 0", 1), (1125, 1140, "tRNA-Ser long name 1", 1),
                                      (1275, 1290, "tRNA-Leu with a long product name 2", 1),
                                      (1525, 1540, "tRNA-Ser long name 3", 1),
                                      (2225, 2240, "tRNA-Leu with a long product name 4", 1), (2350, 2365, "cytochrome b 5", 1),
                                      (3000, 3300, "photosystem II protein D1", 1)),
                                     ((1840, 1860, "Region B with a very long label0", {"label_offset": 36}),
                                      (1550, 1570, "Ra label1", {"label_offset": 60})), 10.0),
    # Five region labels around 1180-1570; with a halo and no label spacing, "Ra label3" is drawn behind the feature
    # labels with its letters just under those of cytochrome b 1, within the reach of its halo.
    "letters_under_a_halo": (((825, 840, "NADH dehydrogenase subunit 4L 0", 1), (1100, 1115, "cytochrome b 1", 1),
                              (1475, 1490, "tRNA-Leu with a long product name 2", 1),
                              (1625, 1640, "tRNA-Pro with a long product name 3", 1), (2000, 2015, "tRNA-Ser long name 4", 1),
                              (2375, 2390, "cytochrome b 5", 1), (2475, 2490, "cytochrome b 6", 1),
                              (3000, 3300, "photosystem II protein D1", 1)),
                             ((1380, 1400, "Rc0", {"label_offset": 60}), (1510, 1530, "Ra label1", {"label_offset": 6}),
                              (1550, 1570, "Rc2", {"label_offset": 0}), (1400, 1420, "Ra label3", {"label_offset": 36}),
                              (1180, 1200, "A long region label here4", {"label_offset": 12})), 10.0),
    # Five region labels around 1380-1880; with a halo and the default label spacing, "Region B with a very long
    # label4" has no place over its mark that keeps the label spacing from the letters of NADH dehydrogenase subunit
    # 4L 1, only one with its letters at the edge of that label's halo.
    "letters_by_a_halo": (((500, 515, "tRNA-Ser long name 0", 1), (700, 715, "NADH dehydrogenase subunit 4L 1", 1),
                           (1175, 1190, "tRNA-Leu with a long product name 2", 1),
                           (3000, 3300, "photosystem II protein D1", 1)),
                          ((1680, 1700, "Ra label0", {"label_offset": 60}), (1840, 1860, "Ra label1", {"label_offset": 45}),
                           (1670, 1690, "Rc2", {"label_offset": 24}),
                           (1380, 1400, "A long region label here3", {"label_offset": 24}),
                           (1470, 1490, "Region B with a very long label4", {"label_offset": 45})), 10.0),
    # One region label over the first feature label's row, with a halo: "tRNA-Ser long name 0" makes way for "A long
    # region label here1", and the room in the row above holds it with its letters clear of the label by the label
    # spacing and only its halo within that spacing.
    "letters_beside_a_halo": (((625, 640, "tRNA-Ser long name 0", 1), (1925, 1940, "tRNA-Pro with a long product name 2", 1),
                               (2050, 2065, "tRNA-Ser long name 3", 1), (3000, 3300, "photosystem II protein D1", 1)),
                              ((1010, 1030, "A long region label here1", {"label_offset": 36}),), 10.0),
    # One region label on the leader of tRNA-Leu with a long product name 2, just under that label: wherever along
    # its span it is drawn in front, its backing would reach the halo round those letters.
    "backing_under_a_halo": (((1100, 1115, "cytochrome b 1", 1), (1400, 1415, "tRNA-Leu with a long product name 2", 1),
                              (3000, 3300, "photosystem II protein D1", 1)),
                             ((1400, 1420, "Ra label3", {"label_offset": 7}),), 10.0),
    # Two close regions with long labels: they overlap each other.
    "adjacent": (((3000, 3300, "photosystem II protein D1", 1),),
                 ((1000, 1100, "First region with a long label"), (1120, 1220, "Second region with a long label")), 10.0),
    # The same regions with a feature label at the first one: drawn with the plain region style, the first label
    # asks for that feature label's row, and the second label moves past the backing the next figure draws it on.
    "adjacent_feature": (((1000, 1015, "tRNA-Leu with a long product name", 1), (3000, 3300, "photosystem II protein D1", 1)),
                         ((1000, 1100, "First region with a long label"), (1120, 1220, "Second region with a long label")), 10.0),
    # Three overlapping highlights with long labels: each label's letters meet those of the labels before it.
    "three_overlap": (((3000, 3300, "photosystem II protein D1", 1),),
                      ((1000, 1300, "First region with a long label"), (1100, 1400, "Second region with a long label"),
                       (1200, 1500, "Third region with a long label")), 10.0),
    # The "adjacent_feature" pair and a pair far from it whose labels meet each other only.
    "pair_plus_feature_pair": (((1000, 1015, "tRNA-Leu with a long product name", 1), (3000, 3300, "photosystem II protein D1", 1)),
                               ((1000, 1100, "First region with a long label"), (1120, 1220, "Second region with a long label"),
                                (4000, 4100, "Third region with a long label"), (4120, 4220, "Fourth region with a long label")), 10.0),
    # The tRNA-Pro letters and the tRNA-Leu leader meet the 20 px label.
    "combo20": (((150, 170, "tRNA-Leu", 1), (420, 440, "tRNA-Pro", 1), (3000, 3300, "photosystem II protein D1", 1)),
                ((1, 500, "Mitochondrial control region"),), 20.0),
    # The "adjacent_feature" pair and a third label whose letters meet the second's.
    "adjacent_feature_third": (((1000, 1015, "tRNA-Leu with a long product name", 1), (3000, 3300, "photosystem II protein D1", 1)),
                               ((1000, 1100, "First region with a long label"), (1120, 1220, "Second region with a long label"),
                                (1200, 1300, "Third region with a long label")), 10.0),
    # Two short labels drawn higher (their ``label_offset``), each over one of two stacked feature labels, which
    # both need a new row; and a pair far from them whose labels meet.
    "two_rows_far_pair": (((1000, 1015, "tRNA-Leu with a long product name", 1), (1300, 1315, "tRNA-Pro with a long product name", 1),
                           (3000, 3300, "photosystem II protein D1", 1)),
                          ((700, 720, "Ra label", {"label_offset": 12}), (1500, 1520, "Rb label", {"label_offset": 45}),
                           (4000, 4100, "Third region with a long label"), (4120, 4220, "Fourth region with a long label")), 10.0),
    # Three labels drawn higher, whose feature labels need new rows: the second label's request moves two, the
    # second of them to a row the first label's request moves a feature label to.
    "three_requests_one_row": (((875, 890, "tRNA-Pro with a long product name 0", 1), (925, 940, "tRNA-Leu with a long product name 1", 1),
                                (1425, 1440, "tRNA-Leu with a long product name 2", 1), (1525, 1540, "tRNA-Ser long name 3", 1),
                                (2025, 2040, "tRNA-Ser long name 4", 1), (2225, 2240, "tRNA-Pro with a long product name 5", 1),
                                (3000, 3300, "photosystem II protein D1", 1)),
                               ((2330, 2350, "A long region label here0", {"label_offset": 45}),
                                (1460, 1480, "Region B with a very long label1", {"label_offset": 60}),
                                (550, 570, "Rc2", {"label_offset": 24})), 10.0),
    # The third label's request moves "cytochrome b 1" to a new row; the fourth label meets that feature label's
    # letters only where the figure draws it now, not in the row the third label asks for.
    "request_then_request": (((1050, 1065, "cytochrome b 0", 1), (1125, 1140, "cytochrome b 1", 1),
                              (1550, 1565, "tRNA-Leu with a long product name 2", 1), (1650, 1665, "tRNA-Pro with a long product name 3", 1),
                              (1675, 1690, "NADH dehydrogenase subunit 4L 4", 1), (1900, 1915, "tRNA-Pro with a long product name 5", 1),
                              (2000, 2015, "NADH dehydrogenase subunit 4L 6", 1), (2050, 2065, "NADH dehydrogenase subunit 4L 7", 1),
                              (3000, 3300, "photosystem II protein D1", 1)),
                             ((1350, 1370, "A long region label here0", {"label_offset": 60}),
                              (1390, 1410, "A long region label here1", {"label_offset": 24}),
                              (1380, 1400, "Ra label2", {"label_offset": 6}), (1600, 1620, "Ra label3", {"label_offset": 6})), 10.0),
    # The second label moves the first feature label to another row of the figure; the third label's request
    # moves it on from there to a new row.
    "move_then_request": (((700, 715, "NADH dehydrogenase subunit 4L 0", 1), (1125, 1140, "NADH dehydrogenase subunit 4L 1", 1),
                           (1450, 1465, "tRNA-Leu with a long product name 2", 1), (1825, 1840, "cytochrome b 3", 1),
                           (1900, 1915, "tRNA-Pro with a long product name 4", 1), (2500, 2515, "tRNA-Ser long name 5", 1),
                           (3000, 3300, "photosystem II protein D1", 1)),
                          ((1060, 1080, "Region B with a very long label0", {"label_offset": 12}),
                           (920, 940, "Rc1", {"label_offset": 12}), (950, 970, "Ra label2", {"label_offset": 45})), 10.0),
    # The two "Region B" labels meet each other and "A long region label here3"; the later ones move on past the
    # letters of the labels before them, where "tRNA-Leu with a long product name 3" stands over their place.
    "shift_meets_feature_label": (((525, 540, "cytochrome b 0", 1), (875, 890, "NADH dehydrogenase subunit 4L 1", 1),
                                   (1750, 1765, "tRNA-Ser long name 2", 1), (1850, 1865, "tRNA-Leu with a long product name 3", 1),
                                   (2300, 2315, "tRNA-Leu with a long product name 4", 1), (3000, 3300, "photosystem II protein D1", 1)),
                                  ((750, 770, "Rc0", {"label_offset": 36}),
                                   (1210, 1230, "Region B with a very long label1", {"label_offset": 6}),
                                   (1200, 1220, "Region B with a very long label2", {"label_offset": 0}),
                                   (1030, 1050, "A long region label here3", {"label_offset": 0}),
                                   (670, 690, "Ra label4", {"label_offset": 60})), 10.0),
    # "Ra label1" is placed under the white casing of a feature label's underline, which "Region B with a very
    # long label2", placed after "Rc0", moves to another row in the same figure.
    "cleared_by_a_later_move": (((650, 665, "NADH dehydrogenase subunit 4L 0", 1), (1175, 1190, "NADH dehydrogenase subunit 4L 1", -1),
                                 (1200, 1215, "tRNA-Pro with a long product name 2", 1), (1750, 1765, "tRNA-Ser long name 3", 1),
                                 (1850, 1865, "tRNA-Ser long name 4", 1), (1875, 1890, "NADH dehydrogenase subunit 4L 5", 1),
                                 (2100, 2115, "tRNA-Ser long name 6", 1), (2150, 2165, "NADH dehydrogenase subunit 4L 7", 1),
                                 (2400, 2415, "NADH dehydrogenase subunit 4L 8", 1),
                                 (2425, 2440, "tRNA-Pro with a long product name 9", 1),
                                 (2450, 2465, "tRNA-Pro with a long product name 10", -1), (3000, 3300, "photosystem II protein D1", 1)),
                                ((1380, 1400, "Rc0", {"label_offset": 60}), (830, 850, "Ra label1", {"label_offset": 6}),
                                 (1060, 1080, "Region B with a very long label2", {"label_offset": 24}),
                                 (910, 930, "A long region label here3", {"label_offset": 45})), 10.0),
    # "A long region label here2" asks for rows for the feature labels it meets; the nearest row holds
    # "NADH dehydrogenase subunit 4L 0", which "Region B with a very long label3", placed later, moved there.
    "row_a_later_move_took": (((750, 765, "NADH dehydrogenase subunit 4L 0", 1), (825, 840, "cytochrome b 1", 1),
                               (1375, 1390, "NADH dehydrogenase subunit 4L 2", -1), (1450, 1465, "cytochrome b 3", -1),
                               (1500, 1515, "tRNA-Leu with a long product name 4", 1), (1725, 1740, "tRNA-Ser long name 5", -1),
                               (1775, 1790, "tRNA-Ser long name 6", 1), (1825, 1840, "cytochrome b 7", -1),
                               (2075, 2090, "tRNA-Pro with a long product name 8", 1), (2125, 2140, "tRNA-Ser long name 9", -1),
                               (2175, 2190, "tRNA-Ser long name 10", -1), (2475, 2490, "cytochrome b 11", -1),
                               (3000, 3300, "photosystem II protein D1", 1)),
                              ((1070, 1090, "Region B with a very long label0", {"label_offset": 0}),
                               (1090, 1110, "Region B with a very long label1", {"label_offset": 12}),
                               (1040, 1060, "A long region label here2", {"label_offset": 36}),
                               (760, 780, "Region B with a very long label3", {"label_offset": 60}),
                               (720, 740, "Rc4", {"label_offset": 0})), 10.0),
    # "Region B with a very long label1" asks for a row for "tRNA-Pro with a long product name 2"; the nearest row
    # holds "tRNA-Ser long name 3", which "A long region label here2", placed later, moved there.
    "move_again_that_does_not_fit": (((1000, 1015, "NADH dehydrogenase subunit 4L 0", 1), (1500, 1515, "cytochrome b 1", 1),
                                      (1525, 1540, "tRNA-Pro with a long product name 2", 1),
                                      (2150, 2165, "tRNA-Ser long name 3", 1), (3000, 3300, "photosystem II protein D1", 1)),
                                     ((1800, 1820, "Rc0", {"label_offset": 24}),
                                      (1720, 1740, "Region B with a very long label1", {"label_offset": 45}),
                                      (2110, 2130, "A long region label here2", {"label_offset": 24})), 10.0),
    # "Rc0" asks for a new row for "tRNA-Pro with a long product name 2" and "Region B with a very long label2"
    # moves on past "Rc0"; "A long region label here1", which then asks for nothing, still meets both moves.
    "two_moves_one_conflict": (((725, 740, "tRNA-Ser long name 0", 1), (1025, 1040, "tRNA-Ser long name 1", 1),
                                (1350, 1365, "tRNA-Pro with a long product name 2", 1),
                                (1525, 1540, "tRNA-Leu with a long product name 3", 1), (2325, 2340, "cytochrome b 4", 1),
                                (2575, 2590, "tRNA-Leu with a long product name 5", 1), (3000, 3300, "photosystem II protein D1", 1)),
                               ((1180, 1200, "Rc0", {"label_offset": 24}),
                                (1190, 1210, "A long region label here1", {"label_offset": 12}),
                                (900, 920, "Region B with a very long label2", {"label_offset": 0}),
                                (910, 930, "Rc3", {"label_offset": 0}), (640, 660, "Ra label4", {"label_offset": 0})), 10.0),
    # "Ra label0" stays over feature labels the later labels ask to move; the next figure backs it in place.
    "backed_in_place_after_requests": (((500, 515, "cytochrome b 0", 1), (1050, 1065, "tRNA-Leu with a long product name 1", 1),
                                        (1200, 1215, "cytochrome b 2", 1), (1475, 1490, "tRNA-Ser long name 3", 1),
                                        (3000, 3300, "photosystem II protein D1", 1)),
                                       ((1490, 1510, "Ra label0", {"label_offset": 36}),
                                        (1100, 1120, "Ra label1", {"label_offset": 24}),
                                        (1350, 1370, "A long region label here2", {"label_offset": 36})), 10.0),
    # The same with four region labels over seven feature labels.
    "backed_in_place_four_labels": (((725, 740, "NADH dehydrogenase subunit 4L 0", 1),
                                     (1025, 1040, "tRNA-Leu with a long product name 1", 1),
                                     (1450, 1465, "tRNA-Pro with a long product name 2", 1), (1700, 1715, "cytochrome b 3", 1),
                                     (1725, 1740, "cytochrome b 4", 1), (2375, 2390, "NADH dehydrogenase subunit 4L 5", 1),
                                     (2400, 2415, "tRNA-Leu with a long product name 6", 1),
                                     (3000, 3300, "photosystem II protein D1", 1)),
                                    ((2030, 2050, "Rc0", {"label_offset": 60}),
                                     (1770, 1790, "Region B with a very long label1", {"label_offset": 24}),
                                     (1730, 1750, "Ra label2", {"label_offset": 24}),
                                     (1510, 1530, "Region B with a very long label3", {"label_offset": 36})), 10.0),
    # Five region labels around 2000-2480; later ones move on past earlier ones and are backed in the next figure.
    "moved_past_backed": (((675, 690, "tRNA-Leu with a long product name 0", 1), (1000, 1015, "tRNA-Ser long name 1", 1),
                           (1600, 1615, "cytochrome b 2", 1), (1650, 1665, "cytochrome b 3", 1),
                           (1675, 1690, "tRNA-Leu with a long product name 4", 1), (1975, 1990, "cytochrome b 5", 1),
                           (2125, 2140, "NADH dehydrogenase subunit 4L 6", 1), (3000, 3300, "photosystem II protein D1", 1)),
                          ((2230, 2250, "A long region label here0", {"label_offset": 6}),
                           (1990, 2010, "Rc1", {"label_offset": 24}),
                           (2460, 2480, "Region B with a very long label2", {"label_offset": 60}),
                           (2250, 2270, "Rc3", {"label_offset": 24}),
                           (2310, 2330, "Region B with a very long label4", {"label_offset": 6})), 10.0),
    # Four region labels around 1610-1840; one left in conflict is drawn unbacked by the next figure, on no leader.
    "unbacked_in_next": (((1150, 1165, "tRNA-Ser long name 0", 1), (1525, 1540, "tRNA-Ser long name 1", 1),
                          (1800, 1815, "cytochrome b 2", 1), (2475, 2490, "tRNA-Leu with a long product name 3", 1),
                          (2500, 2515, "tRNA-Leu with a long product name 4", 1), (3000, 3300, "photosystem II protein D1", 1)),
                         ((1610, 1630, "Rc0", {"label_offset": 45}),
                          (1810, 1830, "Region B with a very long label1", {"label_offset": 36}),
                          (1710, 1730, "Rc2", {"label_offset": 0}),
                          (1820, 1840, "Region B with a very long label3", {"label_offset": 36})), 10.0),
    # Five region labels around 1030-1630; an earlier one is drawn backed once a later request shifts another off it.
    "backed_once_shifted": (((575, 590, "tRNA-Ser long name 0", 1), (850, 865, "tRNA-Leu with a long product name 1", 1),
                             (1100, 1115, "tRNA-Ser long name 2", 1), (1400, 1415, "tRNA-Leu with a long product name 3", 1),
                             (1475, 1490, "tRNA-Leu with a long product name 4", 1),
                             (1975, 1990, "tRNA-Pro with a long product name 5", 1), (2550, 2565, "tRNA-Ser long name 6", 1),
                             (3000, 3300, "photosystem II protein D1", 1)),
                            ((1330, 1350, "A long region label here0", {"label_offset": 12}),
                             (1470, 1490, "A long region label here1", {"label_offset": 60}),
                             (1610, 1630, "A long region label here2", {"label_offset": 12}),
                             (1030, 1050, "Ra label3", {"label_offset": 12}),
                             (1190, 1210, "Region B with a very long label4", {"label_offset": 6})), 10.0),
    # Three region labels around 1740-2110; the last is drawn backed once its own request moves the letters it meets.
    "backed_once_made_way": (((525, 540, "tRNA-Pro with a long product name 0", 1), (850, 865, "tRNA-Leu with a long product name 1", 1),
                              (1075, 1090, "tRNA-Pro with a long product name 2", 1), (1250, 1265, "cytochrome b 3", 1),
                              (1375, 1390, "cytochrome b 4", 1), (2000, 2015, "tRNA-Pro with a long product name 5", 1),
                              (2250, 2265, "tRNA-Ser long name 6", 1), (2425, 2440, "tRNA-Leu with a long product name 7", 1),
                              (3000, 3300, "photosystem II protein D1", 1)),
                             ((2090, 2110, "Ra label0", {"label_offset": 36}),
                              (2040, 2060, "A long region label here1", {"label_offset": 45}),
                              (1740, 1760, "Region B with a very long label2", {"label_offset": 12})), 10.0),
    # Four region labels around 1690-1910; a later one's request meets an earlier one only where the next figure moves it.
    "met_at_next_place": (((650, 665, "NADH dehydrogenase subunit 4L 0", 1), (775, 790, "cytochrome b 1", 1),
                           (1225, 1240, "tRNA-Pro with a long product name 2", 1), (1575, 1590, "tRNA-Ser long name 3", 1),
                           (1625, 1640, "tRNA-Leu with a long product name 4", 1), (1650, 1665, "tRNA-Ser long name 5", 1),
                           (2000, 2015, "tRNA-Leu with a long product name 6", 1), (2075, 2090, "cytochrome b 7", 1),
                           (3000, 3300, "photosystem II protein D1", 1)),
                          ((1890, 1910, "Region B with a very long label0", {"label_offset": 36}),
                           (1700, 1720, "A long region label here1", {"label_offset": 12}),
                           (1860, 1880, "Region B with a very long label2", {"label_offset": 24}),
                           (1690, 1710, "Region B with a very long label3", {"label_offset": 6})), 10.0),
    # Five region labels around 1580-1910; one request leaves a label on leader lines, its backing meeting another's.
    "backed_in_next_view": (((1150, 1165, "cytochrome b 0", 1), (1475, 1490, "tRNA-Leu with a long product name 1", 1),
                             (1825, 1840, "tRNA-Ser long name 2", 1), (1850, 1865, "NADH dehydrogenase subunit 4L 3", 1),
                             (1925, 1940, "tRNA-Leu with a long product name 4", 1),
                             (2150, 2165, "tRNA-Leu with a long product name 5", 1), (3000, 3300, "photosystem II protein D1", 1)),
                            ((1630, 1650, "Region B with a very long label0", {"label_offset": 36}),
                             (1750, 1770, "Rc1", {"label_offset": 24}), (1780, 1800, "Ra label2", {"label_offset": 45}),
                             (1580, 1600, "Region B with a very long label3", {"label_offset": 6}),
                             (1890, 1910, "A long region label here4", {"label_offset": 60})), 10.0),
    # Two region labels around 1790-2070 on the "cytochrome b 2" leader whose backings overlap about 1 px while
    # neither backing reaches the other's letters.
    "backing_on_backing": (((1400, 1415, "cytochrome b 0", 1), (1575, 1590, "tRNA-Pro with a long product name 1", 1),
                            (1925, 1940, "cytochrome b 2", 1), (2575, 2590, "tRNA-Pro with a long product name 3", 1),
                            (3000, 3300, "photosystem II protein D1", 1)),
                           ((2050, 2070, "A long region label here0", {"label_offset": 0}),
                            (1790, 1810, "A long region label here1", {"label_offset": 12})), 10.0),
    # This figure draws "Ra label0" clear, backed on leader lines; the request of "Region B with a very long
    # label1", placed before it, moves that label up onto it where the next figure draws them.
    "clear_here_request_lands_on_it": (((500, 515, "NADH dehydrogenase subunit 4L 0", 1),
                                        (550, 565, "tRNA-Leu with a long product name 1", -1),
                                        (650, 665, "tRNA-Leu with a long product name 2", 1),
                                        (825, 840, "tRNA-Leu with a long product name 3", 1),
                                        (1075, 1090, "tRNA-Pro with a long product name 4", -1),
                                        (1200, 1215, "tRNA-Ser long name 5", 1),
                                        (1725, 1740, "tRNA-Pro with a long product name 6", 1),
                                        (1950, 1965, "NADH dehydrogenase subunit 4L 7", 1),
                                        (2175, 2190, "NADH dehydrogenase subunit 4L 8", 1),
                                        (2375, 2390, "tRNA-Pro with a long product name 9", -1),
                                        (3000, 3300, "photosystem II protein D1", 1)),
                                       ((1920, 1940, "Ra label0", {"label_offset": 24}),
                                        (1740, 1760, "Region B with a very long label1", {"label_offset": 12}),
                                        (1660, 1680, "Region B with a very long label2", {"label_offset": 12}),
                                        (2010, 2030, "Rc3", {"label_offset": 12}),
                                        (2070, 2090, "Ra label4", {"label_offset": 12})), 10.0),
    # "A long region label here1" meets only leader lines, but its backing would meet a feature label's letters.
    "backing_meets_feature_letters": (((500, 515, "NADH dehydrogenase subunit 4L 0", 1),
                                       (1400, 1415, "tRNA-Pro with a long product name 1", 1),
                                       (1475, 1490, "tRNA-Pro with a long product name 2", 1),
                                       (1750, 1765, "cytochrome b 3", 1),
                                       (2025, 2040, "tRNA-Pro with a long product name 4", -1),
                                       (2150, 2165, "cytochrome b 5", -1),
                                       (3000, 3300, "photosystem II protein D1", 1)),
                                      ((1540, 1560, "A long region label here0", {"label_offset": 24}),
                                       (1630, 1650, "A long region label here1", {"label_offset": 36}),
                                       (1290, 1310, "Region B with a very long label2", {"label_offset": 0})), 10.0),
    # Five region labels around 1830-2180 beside the "cytochrome b 2" leader: "A long region label here0" is placed
    # right of "A long region label here1" in this figure, and back at its own x in the next, on here1's backing.
    "next_place_from_own_x": (((1300, 1315, "NADH dehydrogenase subunit 4L 0", 1),
                               (1550, 1565, "NADH dehydrogenase subunit 4L 1", 1), (1925, 1940, "cytochrome b 2", 1),
                               (2100, 2115, "NADH dehydrogenase subunit 4L 3", 1), (2150, 2165, "tRNA-Ser long name 4", 1),
                               (3000, 3300, "photosystem II protein D1", 1)),
                              ((2160, 2180, "A long region label here0", {"label_offset": 24}),
                               (1830, 1850, "A long region label here1", {"label_offset": 24}),
                               (1930, 1950, "A long region label here2", {"label_offset": 12}),
                               (1970, 1990, "Region B with a very long label3", {"label_offset": 36}),
                               (1980, 2000, "Rc4", {"label_offset": 12})), 10.0),
    # Three region labels around 720-970: the last moves up past the second (backed) and comes to rest within the label
    # spacing of the first, whose request draws it backed in the next figure.
    "past_from_own_x": (((525, 540, "cytochrome b 0", 1), (675, 690, "tRNA-Pro with a long product name 1", 1),
                         (850, 865, "tRNA-Ser long name 2", 1), (900, 915, "tRNA-Pro with a long product name 3", 1),
                         (1775, 1790, "tRNA-Pro with a long product name 4", 1), (3000, 3300, "photosystem II protein D1", 1)),
                        ((720, 740, "Ra label0", {"label_offset": 24}), (900, 920, "Ra label1", {"label_offset": 12}),
                         (950, 970, "A long region label here2", {"label_offset": 12})), 10.0),
    # Five region labels around 1290-1710; at no label spacing a move past others is requested where its backing fails.
    "past_unbacked_at_no_spacing": (((1450, 1465, "cytochrome b 0", 1), (1600, 1615, "NADH dehydrogenase subunit 4L 1", 1),
                                     (1725, 1740, "tRNA-Leu with a long product name 2", 1),
                                     (2500, 2515, "tRNA-Pro with a long product name 3", 1),
                                     (3000, 3300, "photosystem II protein D1", 1)),
                                    ((1290, 1310, "Rc0", {"label_offset": 36}), (1690, 1710, "Rc1", {"label_offset": 60}),
                                     (1380, 1400, "A long region label here2", {"label_offset": 12}),
                                     (1360, 1380, "Region B with a very long label3", {"label_offset": 0}),
                                     (1550, 1570, "A long region label here4", {"label_offset": 12})), 10.0),
    # Four region labels around 1150-1290; no try is kept, and the refused one has fewer overlaps than the first.
    "refused_with_fewer": (((1475, 1490, "tRNA-Ser long name 0", 1), (1650, 1665, "cytochrome b 1", 1),
                            (1800, 1815, "tRNA-Pro with a long product name 2", 1),
                            (2200, 2215, "NADH dehydrogenase subunit 4L 3", 1), (2250, 2265, "tRNA-Ser long name 4", 1),
                            (2325, 2340, "tRNA-Ser long name 5", 1), (2425, 2440, "tRNA-Leu with a long product name 6", 1),
                            (3000, 3300, "photosystem II protein D1", 1)),
                           ((1270, 1290, "Rc0", {"label_offset": 45}), (1210, 1230, "Ra label1", {"label_offset": 12}),
                            (1260, 1280, "A long region label here2", {"label_offset": 12}),
                            (1150, 1170, "A long region label here3", {"label_offset": 24})), 10.0),
    # Five region labels around 1830-2050; the one try is refused, with fewer overlaps than the first figure.
    "refused_with_fewer_in_place": (((900, 915, "tRNA-Pro with a long product name 0", 1),
                                     (1050, 1065, "tRNA-Leu with a long product name 1", 1), (1075, 1090, "tRNA-Ser long name 2", 1),
                                     (2150, 2165, "cytochrome b 3", 1), (3000, 3300, "photosystem II protein D1", 1)),
                                    ((1830, 1850, "Ra label0", {"label_offset": 12}),
                                     (1850, 1870, "A long region label here1", {"label_offset": 45}),
                                     (2030, 2050, "Rc2", {"label_offset": 45}), (1950, 1970, "Ra label3", {"label_offset": 6}),
                                     (1840, 1860, "Ra label4", {"label_offset": 45})), 10.0),
    # Two region labels around 940-1180; the first one's request moves a feature label to a new row and leaves the
    # label on that label's leader, where the next figure backs it 1.3 px into the feature label row above.
    "new_row_backing": (((575, 590, "tRNA-Leu with a long product name 0", 1), (975, 990, "tRNA-Leu with a long product name 1", 1),
                         (1300, 1315, "tRNA-Pro with a long product name 2", 1), (1400, 1415, "cytochrome b 3", 1),
                         (2300, 2315, "tRNA-Leu with a long product name 4", 1), (3000, 3300, "photosystem II protein D1", 1)),
                        ((940, 960, "Region B with a very long label0", {"label_offset": 36}),
                         (1160, 1180, "Rc1", {"label_offset": 6})), 10.0),
    # Four region labels around 1480-1810; the request of "Region B with a very long label3" that moves a feature label
    # to a new row leaves its backing over another region label, which the next figure refuses.
    "new_row_backing_on_region": (((875, 890, "tRNA-Pro with a long product name 0", 1), (1775, 1790, "cytochrome b 1", 1),
                                   (2025, 2040, "tRNA-Pro with a long product name 2", 1),
                                   (3000, 3300, "photosystem II protein D1", 1)),
                                  ((1480, 1500, "Rc0", {"label_offset": 12}), (1660, 1680, "Rc1", {"label_offset": 24}),
                                   (1670, 1690, "Ra label2", {"label_offset": 36}),
                                   (1790, 1810, "Region B with a very long label3", {"label_offset": 45})), 10.0),
    # Two region labels around 1430-1810; the request of "Ra label1" moves tRNA-Leu 2 to a new row, so the letters of
    # the other label meet only its leader where the next figure draws it, and the backing there meets tRNA-Pro 1.
    "new_row_backing_letters_on_leader": (((600, 615, "tRNA-Leu with a long product name 0", 1),
                                           (1475, 1490, "tRNA-Pro with a long product name 1", 1),
                                           (1750, 1765, "tRNA-Leu with a long product name 2", 1),
                                           (3000, 3300, "photosystem II protein D1", 1)),
                                          ((1790, 1810, "A long region label here0", {"label_offset": 36}),
                                           (1430, 1450, "Ra label1", {"label_offset": 12})), 10.0),
    # Five region labels around 2190-2710; the first figure has three region label overlaps.
    "cleared_in_the_first_try": (((800, 815, "cytochrome b 0", 1), (1850, 1865, "tRNA-Leu with a long product name 1", 1),
                                  (2075, 2090, "tRNA-Ser long name 2", 1), (2250, 2265, "NADH dehydrogenase subunit 4L 3", 1),
                                  (3000, 3300, "photosystem II protein D1", 1)),
                                 ((2190, 2210, "A long region label here0", {"label_offset": 60}),
                                  (2420, 2440, "A long region label here1", {"label_offset": 0}),
                                  (2270, 2290, "A long region label here2", {"label_offset": 0}),
                                  (2690, 2710, "A long region label here3", {"label_offset": 0}),
                                  (2660, 2680, "Region B with a very long label4", {"label_offset": 24})), 10.0),
    # Five region labels around 1830-2050; a later try is kept with more region label overlaps than an earlier
    # refused try has.
    "kept_after_fewer_refused": (((900, 915, "tRNA-Pro with a long product name 0", 1),
                                  (1050, 1065, "tRNA-Leu with a long product name 1", 1),
                                  (1075, 1090, "tRNA-Ser long name 2", 1), (2150, 2165, "cytochrome b 3", 1),
                                  (3000, 3300, "photosystem II protein D1", 1)),
                                 ((1830, 1850, "Ra label0", {"label_offset": 12}),
                                  (1850, 1870, "A long region label here1", {"label_offset": 45}),
                                  (2030, 2050, "Rc2", {"label_offset": 0}),
                                  (1950, 1970, "Ra label3", {"label_offset": 6}),
                                  (1840, 1860, "Ra label4", {"label_offset": 45})), 10.0),
    # Four region labels around 2120-2340; a retry two rows taller than the first figure is kept.
    "kept_two_rows_taller": (((675, 690, "cytochrome b 0", 1), (975, 990, "tRNA-Ser long name 1", 1),
                              (1250, 1265, "NADH dehydrogenase subunit 4L 2", 1),
                              (2175, 2190, "NADH dehydrogenase subunit 4L 3", 1), (2400, 2415, "cytochrome b 4", 1),
                              (2475, 2490, "cytochrome b 5", 1), (2525, 2540, "tRNA-Leu with a long product name 6", 1),
                              (3000, 3300, "photosystem II protein D1", 1)),
                             ((2160, 2180, "Region B with a very long label0", {"label_offset": 0}),
                              (2140, 2160, "A long region label here1", {"label_offset": 6}),
                              (2120, 2140, "Region B with a very long label2", {"label_offset": 0}),
                              (2320, 2340, "Rc3", {"label_offset": 6})), 10.0),
    # Five region labels around 550-980 over three feature labels; the request of the fourth placed moves two feature
    # labels to new rows, where the first and third placed labels stand over the lower new row.
    "new_row_under_region": (((525, 540, "cytochrome b 0", 1), (1075, 1090, "cytochrome b 1", 1),
                              (1750, 1765, "cytochrome b 2", 1), (3000, 3300, "photosystem II protein D1", 1)),
                             ((960, 980, "Region B with a very long label0", {"label_offset": 24}),
                              (550, 570, "A long region label here1", {"label_offset": 45}),
                              (570, 590, "Region B with a very long label2", {"label_offset": 45}),
                              (840, 860, "Region B with a very long label3", {"label_offset": 12}),
                              (820, 840, "Rc4", {"label_offset": 6})), 10.0),
    # One short region label over the tRNA-Leu leader, placed inside its wide highlight instead.
    "inside_at_negative_spacing": (((1000, 1015, "tRNA-Leu", 1), (3000, 3300, "photosystem II protein D1", 1)),
                                   ((925, 1075, "Rx"),), 10.0),
    # Five region labels around 1700-2120 over ten feature labels on both strands; the last one moves past the
    # others, where the place past their letters needs a new row and the place past their backings does not.
    "past_backings_no_new_row": (((500, 515, "tRNA-Leu with a long product name 0", 1),
                                  (850, 865, "NADH dehydrogenase subunit 4L 1", 1),
                                  (1250, 1265, "tRNA-Leu with a long product name 2", 1),
                                  (1350, 1365, "NADH dehydrogenase subunit 4L 3", -1),
                                  (1575, 1590, "NADH dehydrogenase subunit 4L 4", 1),
                                  (1700, 1715, "NADH dehydrogenase subunit 4L 5", -1), (1925, 1940, "tRNA-Ser long name 6", 1),
                                  (2000, 2015, "cytochrome b 7", -1), (2225, 2240, "cytochrome b 8", -1),
                                  (2275, 2290, "cytochrome b 9", 1), (3000, 3300, "photosystem II protein D1", 1)),
                                 ((1700, 1720, "Ra label0", {"label_offset": 6}), (2100, 2120, "Ra label1", {"label_offset": 60}),
                                  (2100, 2120, "A long region label here2", {"label_offset": 24}),
                                  (2030, 2050, "Ra label3", {"label_offset": 45}),
                                  (1830, 1850, "A long region label here4", {"label_offset": 12})), 10.0),
    # One region label and five features: tRNA-Ser long name 0 / 3, NADH dehydrogenase subunit 4L 1 and tRNA-Pro with a
    # long product name 2 around it; a feature label ends 2 px off the region label's backing without meeting it.
    "backing_two_px_off": (((625, 640, "tRNA-Ser long name 0", 1), (1125, 1140, "NADH dehydrogenase subunit 4L 1", 1),
                            (1925, 1940, "tRNA-Pro with a long product name 2", 1), (2050, 2065, "tRNA-Ser long name 3", 1),
                            (3000, 3300, "photosystem II protein D1", 1)),
                           ((1010, 1030, "A long region label here1", {"label_offset": 36}),), 10.0),
    # "Ra label0" meets the letters of tRNA-Ser long name 0, which moves up a row; its leader then runs under
    # "Ra label0", which comes in front on its backing, and that backing would cover the tRNA-Ser underline.
    "letters_then_backing": (((825, 840, "tRNA-Ser long name 0", 1), (2125, 2140, "NADH dehydrogenase subunit 4L 1", 1),
                              (2300, 2315, "cytochrome b 2", 1), (3000, 3300, "photosystem II protein D1", 1)),
                             ((790, 810, "Ra label0", {"label_offset": 36}),
                              (1010, 1030, "A long region label here1", {"label_offset": 45})), 10.0),
    # "A long region label here1" moves past "Rc2"; a later request moves "NADH dehydrogenase subunit 4L 5" to a row
    # whose leader runs under that place, so the next figure backs the label there, 1 px into those letters.
    "past_place_backing": (((675, 690, "cytochrome b 0", -1), (950, 965, "tRNA-Pro with a long product name 1", 1),
                            (1125, 1140, "cytochrome b 2", 1), (1375, 1390, "NADH dehydrogenase subunit 4L 3", 1),
                            (1625, 1640, "NADH dehydrogenase subunit 4L 4", 1),
                            (1675, 1690, "NADH dehydrogenase subunit 4L 5", 1), (1800, 1815, "tRNA-Ser long name 6", -1),
                            (2250, 2265, "cytochrome b 7", -1), (3000, 3300, "photosystem II protein D1", 1)),
                           ((2550, 2570, "Region B with a very long label0", {"label_offset": 12}),
                            (2170, 2190, "A long region label here1", {"label_offset": 60}),
                            (2080, 2100, "Rc2", {"label_offset": 60}),
                            (2470, 2490, "A long region label here3", {"label_offset": 60})), 10.0),
    # "A long region label here1" meets the letters of "NADH dehydrogenase subunit 4L 4" and rests on a leader line;
    # its backing would meet "photosystem II protein D1" too, but only once that feature label moved off the letters.
    "letters_before_backing": (((675, 690, "cytochrome b 0", 1), (1125, 1140, "tRNA-Ser long name 1", 1),
                                (1350, 1365, "NADH dehydrogenase subunit 4L 2", 1),
                                (1575, 1590, "tRNA-Pro with a long product name 3", 1),
                                (2550, 2565, "NADH dehydrogenase subunit 4L 4", 1), (3000, 3300, "photosystem II protein D1", 1)),
                               ((2380, 2400, "Region B with a very long label0", {"label_offset": 24}),
                                (2710, 2730, "A long region label here1", {"label_offset": 45}),
                                (2240, 2260, "Rc2", {"label_offset": 12}),
                                (2300, 2320, "Region B with a very long label3", {"label_offset": 24}),
                                (2550, 2570, "Rc4", {"label_offset": 36})), 10.0),
}


def _region_case(name: str, overrides: dict[str, object] | None = None, style: RegionAnnotationStyle = _REGION_STYLE):
    import warnings

    features, regions, font = _REGION_CASES[name]
    record = SeqRecord(Seq("ACGT" * 1500), id=name, name=name, description=name, annotations={"topology": "linear"})
    record.features = [
        SeqFeature(FeatureLocation(start - 1, end, strand=strand), type="CDS", qualifiers={"product": [product]})
        for start, end, product, strand in features
    ]
    style = RegionAnnotationStyle(**{**style.__dict__, "label_font_size": font})
    # A region may give style fields of its own after its label.
    annotations = tuple(
        RegionAnnotation(
            f"r{index}",
            CoordinateSpan(None, start, end),
            label=label,
            mark="highlight",
            style=RegionAnnotationStyle(**{**style.__dict__, **(own[0] if own else {})}),
        )
        for index, (start, end, label, *own) in enumerate(regions)
    )
    options = LinearDiagramOptions(
        config_overrides={"labels.linear.scope": "all", "canvas.linear.track_layout": "above", **(overrides or {})},
        annotations=AnnotationOptions(sets=(AnnotationSet("regions", annotations),)),
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        drawing = build_linear_diagram([record], options=options)
    return drawing, [str(item.message) for item in caught if "region label" in str(item.message)]


def _feature_label_ys(svg: str) -> dict[str, float]:
    root = ElementTree.fromstring(svg)
    parents = {child: parent for parent in root.iter() for child in parent}
    return {
        text.text: _text_ink_box(text, parents)[1]
        for text in root.iter()
        if text.tag.endswith("text") and text.attrib.get("data-label-feature-id")
    }


def _front_labels(svg: str) -> list[tuple[str, ElementTree.Element, ElementTree.Element]]:
    """Each region label drawn in front (LP-D82): the annotation group id it names, its backing and its text."""

    root = ElementTree.fromstring(svg)
    found = []
    for group in root.iter():
        target = group.attrib.get("data-gbdraw-region-label-for")
        if target:
            (rect,) = [child for child in group if child.tag.endswith("rect")]
            (text,) = [child for child in group if child.tag.endswith("text")]
            found.append((target, rect, text))
    return found


def test_a_region_label_whose_backing_would_cover_a_white_box_moves_that_feature_label_to_another_row() -> None:
    """The letters of "Region B with a very long label1" meet only the cytochrome b 2 leader, but a backing there
    would cover the top of the cytochrome b 0 white box just under them, which belongs to its letters (only leader
    lines may be behind a backing, RGN-FRONT): cytochrome b 0 moves to a row the figure has (RGN-YIELD-ROW), and
    the label is drawn in front on its backing. Without an underline or a white box it is drawn in front on its
    backing too (LP-D82 (e'))."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("backing_over_a_box")
    svg = drawing.tostring()
    plain, plain_messages = _region_case(
        "backing_over_a_box", {"labels.linear.line": "none", "labels.linear.protection": "none"}
    )
    ys = _feature_label_ys(svg)

    # Better than keeping the label over the leader with an overlap warned: the same height, nothing to warn about.
    assert messages == [] and label_fit_report(drawing) is None
    assert _region_label_crossings(svg) == []
    assert [text.text for _target, _rect, text in _front_labels(svg)] == ["Region B with a very long label1"]
    assert ys["cytochrome b 0"] == ys["cytochrome b 2"]
    view_box = re.search(r'viewBox="([^"]+)"', svg)
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(280.671, abs=0.01)
    assert plain_messages == [] and label_fit_report(plain) is None
    assert [text.text for _target, _rect, text in _front_labels(plain.tostring())] == ["Region B with a very long label1"]


def test_a_feature_label_moved_off_a_region_labels_letters_keeps_off_the_backing_it_draws() -> None:
    """The region label "Ra label0" meets the letters of tRNA-Ser long name 0. The row that clears its letters puts
    the tRNA-Ser leader under it, so the figure draws it there in front on its backing, which would cover the
    tRNA-Ser underline (only leader lines may be behind a backing, RGN-FRONT). The way is measured off that
    backing, not off the letters alone: tRNA-Ser long name 0 moves to a row clear of the backing (RGN-YIELD-ROW),
    and the figure is drawn with no overlap and no message."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("letters_then_backing")
    svg = drawing.tostring()
    view_box = re.search(r'viewBox="([^"]+)"', svg)

    assert messages == [] and label_fit_report(drawing) is None
    assert _region_label_crossings(svg) == []
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(247.834, abs=0.01)


@pytest.mark.parametrize(("name", "height"), [("past_place_backing", 412.0165), ("letters_before_backing", 280.6705)])
def test_a_region_labels_way_is_measured_by_the_backing_the_next_figure_lays(name: str, height: float) -> None:
    """With no line under the feature labels (``labels.linear.line`` none), a region label that moves past another region label
    ("past_place_backing") is measured at that place by the backing the next figure may lay there, whose letters'
    feature label then moves a row (RGN-PAST-RGN); a region label whose letters meet a feature label
    ("letters_before_backing") has that one move first, then those its backing meets where it still rests on leader
    lines (RGN-YIELD-ROW). Both figures are drawn with no overlap and no message, no taller than before."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case(name, {"labels.linear.line": "none"})
    svg = drawing.tostring()
    view_box = re.search(r'viewBox="([^"]+)"', svg)

    assert messages == [] and label_fit_report(drawing) is None
    assert _region_label_crossings(svg) == []
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(height, abs=0.01)


def test_a_feature_label_two_px_off_a_region_labels_backing_keeps_its_row() -> None:
    """A feature label 2 px off a region label's backing, with no overlap, keeps its row: the label spacing counts
    from the letters only, not from the backing."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case(
        "backing_two_px_off", {"labels.linear.line": "none", "labels.linear.protection": "halo"}
    )
    svg = drawing.tostring()
    view_box = re.search(r'viewBox="([^"]+)"', svg)

    assert messages == [] and label_fit_report(drawing) is None
    assert _region_label_crossings(svg) == []
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(247.834, abs=0.01)


def test_a_feature_label_moved_for_a_later_region_label_keeps_its_letters_off_an_earlier_backing() -> None:
    """With the default region style, cytochrome b 0 moves up a row for "Ra label0", which then comes in front on
    its backing, over the cytochrome b 0 leader only. "Region B with a very long label1" meets cytochrome b 0 there;
    the row below is under that backing, where only the leader ran before. A backing never covers a feature label's
    letters or underline, so the letters do not move there: the later label asks for a new row on top instead, and
    the figure is drawn with no backing over an underline and no message."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("backing_over_an_underline", style=RegionAnnotationStyle())
    svg = drawing.tostring()
    ys = _feature_label_ys(svg)

    assert _region_label_crossings(svg) == []
    assert messages == [] and label_fit_report(drawing) is None
    assert ys["cytochrome b 0"] < min(y for name, y in ys.items() if name != "cytochrome b 0")


def test_a_region_label_drawn_behind_keeps_its_letters_off_an_underline_casing() -> None:
    """With the default region style, "Region B with a very long label0" is drawn behind the feature labels, just
    under the tRNA-Leu with a long product name 4 underline. The white casing under that underline is drawn over
    the region labels behind the record, so the region label keeps its letters off it as off the underline: that
    feature label moves to another row, and the figure is drawn with no letters under a casing and no message."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("no_clear_place_without_a_box", style=RegionAnnotationStyle())
    svg = drawing.tostring()

    assert _region_label_crossings(svg) == []
    assert messages == [] and label_fit_report(drawing) is None
    assert [text.text for _target, _rect, text in _front_labels(svg)] == ["Ra label1"]


def test_a_region_label_drawn_behind_keeps_its_letters_off_a_feature_label_halo() -> None:
    """With a halo round the feature labels and no label spacing, the letters of "Ra label3", drawn behind the
    feature labels, would stand just under those of cytochrome b 1, within the reach of its halo, which is drawn
    over them. The region label keeps its letters off the halo as off the casing of an underline: the figure is
    drawn with no letters under a halo and no message."""

    from gbdraw.api.diagram import label_fit_report

    overrides = {"labels.linear.line": "none", "labels.linear.protection": "halo", "labels.spacing.linear": 0}
    drawing, messages = _region_case("letters_under_a_halo", overrides, style=RegionAnnotationStyle())
    svg = drawing.tostring()

    assert "<use" in svg and "Ra label3" not in [text.text for _target, _rect, text in _front_labels(svg)]
    assert _region_label_crossings(svg) == []
    assert messages == [] and label_fit_report(drawing) is None


def test_a_region_label_keeps_the_label_spacing_from_a_feature_label_halo() -> None:
    """With a halo round the feature labels and the default label spacing, the letters of "Region B with a very
    long label4" find no place over their mark that keeps the label spacing from the letters of NADH dehydrogenase
    subunit 4L 1; the only place that touches neither stands at the edge of its halo, which is drawn as part of
    the letters. The region label keeps the label spacing from a halo's edge as from letters: the feature label
    makes way, and the figure is drawn with every region label's letters the label spacing clear of every halo and
    no message."""

    from gbdraw.api.diagram import label_fit_report

    spacing = 3.0
    overrides = {"labels.linear.line": "none", "labels.linear.protection": "halo", "labels.spacing.linear": spacing}
    drawing, messages = _region_case("letters_by_a_halo", overrides, style=RegionAnnotationStyle())
    svg = drawing.tostring()
    root = ElementTree.fromstring(svg)
    parents = {child: parent for parent in root.iter() for child in parent}
    by_id = {element.attrib["id"]: element for element in root.iter() if "id" in element.attrib}
    halos = []
    for use in root.iter():
        if use.tag.endswith("use") and use.attrib.get("stroke") == "#ffffff":
            reach = 0.5 * float(use.attrib["stroke-width"])
            left, top, right, bottom = _text_ink_box(by_id[use.attrib["{http://www.w3.org/1999/xlink}href"].lstrip("#")], parents)
            halos.append((left - reach - spacing, top - reach - spacing, right + reach + spacing, bottom + reach + spacing))
    regions = [
        _text_ink_box(text, parents)
        for group in root.iter()
        if group.attrib.get("data-gbdraw-annotation-label")
        for text in group
        if text.tag.endswith("text")
    ]

    assert halos and len(regions) == 5
    assert [region for region in regions for halo in halos if _boxes_overlap(region, halo)] == []
    assert _region_label_crossings(svg) == []
    assert messages == [] and label_fit_report(drawing) is None


def test_a_feature_label_makes_way_into_a_row_where_only_its_halo_is_within_the_label_spacing_of_a_region_label() -> None:
    """With a halo round the feature labels and the default label spacing, "tRNA-Ser long name 0" makes way for "A
    long region label here1" to the row of tRNA-Pro with a long product name 2: there its letters are the label
    spacing clear of the region label's letters and only its halo, which the region label does not overlap, is
    within that spacing. The halo is not an obstacle of the label spacing, so the feature label does not go on to a
    new row, and the figure is drawn with no message."""

    from gbdraw.api.diagram import label_fit_report

    spacing = 3.0
    overrides = {"labels.linear.line": "none", "labels.linear.protection": "halo", "labels.spacing.linear": spacing}
    drawing, messages = _region_case("letters_beside_a_halo", overrides, style=RegionAnnotationStyle())
    svg = drawing.tostring()
    root = ElementTree.fromstring(svg)
    parents = {child: parent for parent in root.iter() for child in parent}
    letters = [
        _text_ink_box(text, parents) for text in root.iter() if text.tag.endswith("text") and "data-label-feature-id" in text.attrib
    ]
    regions = [
        _text_ink_box(text, parents)
        for group in root.iter()
        if group.attrib.get("data-gbdraw-annotation-label")
        for text in group
        if text.tag.endswith("text")
    ]

    assert len(letters) == 4 and len(regions) == 1
    assert [
        region
        for region in regions
        for left, top, right, bottom in letters
        if _boxes_overlap(region, (left - spacing, top - spacing, right + spacing, bottom + spacing))
    ] == []
    assert _leader_rise(svg, "tRNA-Ser long name 0") <= _leader_rise(svg, "tRNA-Pro with a long product name 2")
    assert _region_label_crossings(svg) == []
    assert messages == [] and label_fit_report(drawing) is None


def test_a_region_label_backing_never_covers_a_feature_label_halo() -> None:
    """With a halo round the feature labels and the default label spacing, "Ra label3" stands on the leader of
    tRNA-Leu with a long product name 2, just under its letters, and every place along its span where it could be
    drawn in front puts its backing over the halo round those letters. A backing covers no white part of a feature
    label, as it covers no letters (``RGN-FRONT``): that feature label moves to another row of its side
    (``RGN-YIELD-ROW``), and the label is drawn in front over the leader only, with no message."""

    from gbdraw.api.diagram import label_fit_report

    overrides = {"labels.linear.line": "none", "labels.linear.protection": "halo"}
    drawing, messages = _region_case("backing_under_a_halo", overrides, style=RegionAnnotationStyle())
    svg = drawing.tostring()
    ys = _feature_label_ys(svg)

    assert [text.text for _target, _rect, text in _front_labels(svg)] == ["Ra label3"]
    assert _region_label_crossings(svg) == []
    assert ys["tRNA-Leu with a long product name 2"] < ys["cytochrome b 1"]
    assert messages == [] and label_fit_report(drawing) is None


def test_feature_labels_that_a_region_label_meets_move_to_another_row_and_both_ways_combine() -> None:
    """LP-D82 (b) with (e'): the tRNA-Pro letters move to a new row on top (the figure is assembled
    again with it), and the label, then over the leader lines only, comes in front on its backing."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("combo20")
    svg = drawing.tostring()
    ys = _feature_label_ys(svg)

    assert messages == [] and label_fit_report(drawing) is None
    assert [text.text for _target, _rect, text in _front_labels(svg)] == ["Mitochondrial control region"]
    # tRNA-Pro took the row above tRNA-Leu's; the font and the line count never change.
    assert ys["tRNA-Pro"] < ys["tRNA-Leu"] < ys["photosystem II protein D1"]


def _hmmtdna_render(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], font: str):
    """A renderer of HmmtDNA (``above``) with its rRNA and control regions as highlights, their labels at
    ``font`` px (``""``: the default region label font, the feature label size): name -> (SVG, stderr)."""

    from gbdraw import cli

    column, cell = ("\tlabel_font_size", f"\t{font}") if font else ("", "")
    table = tmp_path / "regions.tsv"
    table.write_text(
        f"set_id\tid\tmark\tstart\tend\tlabel\tfill\tfill_opacity\tstroke\tstroke_width\tlegend_label{column}\n"
        f"regions\trrna\thighlight\t648\t3229\trRNA genes\t#7b68b5\t0.2\t#7b68b5\t0.6\trRNA genes{cell}\n"
        f"regions\tcontrol\thighlight\t16024\t16569\tControl region\t#d98e04\t0.25\t#d98e04\t0.6\tControl region{cell}\n"
    )

    def render(name: str) -> tuple[str, str]:
        output = tmp_path / name
        monkeypatch.setattr(sys, "argv", [
            "gbdraw", "linear", "--gbk", str(Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"),
            "--annotation_table", str(table), "--track_layout", "above", "--separate_strands", "--show_labels", "all",
            "--legend", "right", "--gc", "-o", str(output), "-f", "svg",
        ])
        cli.main()
        return output.with_suffix(".svg").read_text(), capsys.readouterr().err

    return render


def test_cli_moves_the_hmmtdna_trna_pro_label_off_the_control_region_label(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """HmmtDNA with 20 px region labels (OV-1155 Step 0): "rRNA genes" goes into its box (LP-D75), and
    tRNA-Pro, whose letters the "Control region" label meets, moves to another row (LP-D82 (b))."""

    from gbdraw.diagrams.linear import annotation_labels

    render = _hmmtdna_render(tmp_path, monkeypatch, capsys, "20")
    svg, err = render("moved")
    assert "WARNING" not in err and _front_labels(svg) == []
    assert _label_candidates(svg) == {"rRNA genes": "inside", "Control region": "normal"}
    # With no warning, no region label lies over a feature label's letters or underline (none over tRNA-Val).
    assert _region_label_crossings(svg) == []

    # Without the move, the label keeps its overlap and warns, with no fix offered (LP-D77).
    monkeypatch.setattr(annotation_labels, "_make_way", lambda *args, **kwargs: None)
    kept, err = render("kept")
    assert "WARNING: NC_012920.1: 2 region labels do not fit at 20 px (1 region label overlap). The figure is drawn." in err
    assert "Run again" not in err
    assert _feature_label_ys(svg)["tRNA-Pro"] < _feature_label_ys(kept)["tRNA-Pro"]


def test_cli_draws_the_hmmtdna_control_region_label_in_front_at_the_default_region_font(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """OV-1290: at the default region font (24 px) "Control region" meets the tRNA-Pro letters; tRNA-Pro
    moves to row 5, above "NADH dehydrogenase subunit 6" (row 4), and the label, then over the tRNA-Pro
    and tRNA-Thr leaders only, comes in front on its backing. The backing stops at its mark's edge, so its
    padding (0.18 em, past the 4 px ``label_offset`` at 24 px) does not reach the tRNA-Thr glyph below."""

    svg, err = _hmmtdna_render(tmp_path, monkeypatch, capsys, "")("default")
    ys = _feature_label_ys(svg)

    assert "WARNING" not in err and _region_label_crossings(svg) == []
    assert [(text.text, text.attrib["font-size"]) for _target, _rect, text in _front_labels(svg)] == [
        ("Control region", "24.0")
    ]
    assert ys["tRNA-Pro"] < ys["NADH dehydrogenase subunit 6"] < ys["cytochrome b"] < ys["tRNA-Thr"]


@pytest.mark.parametrize("font", ["", "20"], ids=["front-region-label", "region-labels-behind"])
def test_the_default_feature_label_boxes_lie_under_every_label(
    font: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """The default Linear feature label box (LP-D106) is drawn after the leaders and under every feature
    label's casing, underline and letters, and under every region label drawn in front (backing and letters).
    A region label drawn behind the record keeps its letters off every box."""

    svg, _err = _hmmtdna_render(tmp_path, monkeypatch, capsys, font)("boxes")
    root = ElementTree.fromstring(svg)
    parents = {child: parent for parent in root.iter() for child in parent}
    order = {id(element): index for index, element in enumerate(root.iter())}

    def tag(element) -> str:
        return element.tag.rsplit("}", 1)[-1]

    bound = [element for element in root.iter() if element.attrib.get("data-label-feature-id")]
    boxes = [element for element in bound if tag(element) == "rect"]
    texts = [element for element in bound if tag(element) == "text"]
    flat = [element for element in bound if tag(element) == "line" and element.attrib["y1"] == element.attrib["y2"]]
    assert boxes and texts and flat
    top_box = max(order[id(box)] for box in boxes)
    assert top_box < min(order[id(element)] for element in texts + flat)
    front = [group for group in root.iter() if group.attrib.get("data-gbdraw-region-label-for")]
    assert bool(front) == (font == "")
    assert all(top_box < order[id(group)] for group in front)
    behind = [
        element
        for group in root.iter()
        if group.attrib.get("data-gbdraw-annotation-label")
        for element in group
        if tag(element) == "text"
    ]
    assert behind
    for box in boxes:
        dx, dy = _translation(box, parents)
        x, y = dx + float(box.attrib["x"]), dy + float(box.attrib["y"])
        area = (x, y, x + float(box.attrib["width"]), y + float(box.attrib["height"]))
        assert not [text.text for text in behind if _boxes_overlap(_text_ink_box(text, parents), area)]


def test_a_backing_stops_at_its_own_marks_edge() -> None:
    """OV-1290: the backing (0.18 em past the letters) does not cross ``mark_edge``, where the paint of
    the label's mark (or the slot it keeps clear of) begins, ``label_offset`` from the letters, on either
    side; where the padding fits before that edge, it is the full padding."""

    from gbdraw.layout.spatial import Aabb
    from gbdraw.render.drawers.linear.annotations import LinearAnnotationLabel

    def backing(ink: Aabb, font_size: float, mark_edge: float) -> tuple[float, float, float, float]:
        box = LinearAnnotationLabel(
            "a", "Label", 0.0, 0.0, "middle", font_size, "#000", ink, ((0.0, 100.0),), mark_edge, backed=True
        ).backing
        return box.min_x, box.min_y, box.max_x, box.max_y

    above, below = Aabb(0.0, -26.7, 148.0, -4.3), Aabb(0.0, 101.3, 148.0, 123.7)
    assert backing(above, 24.0, -0.3) == pytest.approx((-4.32, -31.02, 152.32, -0.3))
    assert backing(below, 24.0, 97.6) == pytest.approx((-4.32, 97.6, 152.32, 128.02))
    assert backing(above, 10.0, -0.3) == pytest.approx((-1.8, -28.5, 149.8, -2.5))
    assert backing(below, 10.0, 97.6) == pytest.approx((-1.8, 99.5, 149.8, 125.5))
    # Letters inside their slot (a thin mark in a tall lane): the edge is the mark's, not the slot's.
    inside = Aabb(0.0, -17.2, 148.0, 4.3)
    assert backing(inside, 24.0, 8.3) == pytest.approx((-4.32, -21.52, 152.32, 8.3))


def test_a_region_label_over_another_region_labels_letters_moves_a_row_away_from_its_mark() -> None:
    """Two adjacent highlights whose long labels meet: the second label moves on away from its mark (up, as the
    labels stand above their marks), past the first label's letters, and the figure makes room. Both labels are
    drawn clear of each other, each over its own mark, and the figure does not warn."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("adjacent")
    labels = _region_labels_with_their_marks(drawing)

    assert messages == [] and label_fit_report(drawing) is None
    # Ink boxes (left, top, right, bottom): the second label's letters end above the first label's.
    assert labels["r1"][0][3] <= labels["r0"][0][1]
    for annotation_id in ("r0", "r1"):
        (left, _top, right, _bottom), spans = labels[annotation_id]
        assert any(left < end and right > start for start, end in spans), annotation_id
    assert _front_labels(drawing.tostring()) == []


def test_a_region_label_moves_past_the_backing_the_label_before_it_gets_in_the_next_figure() -> None:
    """The first label meets "tRNA-Leu with a long product name" and asks for a row for it; the next figure draws
    the first label in place on its backing, in front of that feature label's leader line. The second label's
    move passes that backing, not the first label's letters, so the next figure keeps the move: both labels
    read clear over their marks, at the same height, and the figure does not warn (before, the move passed the
    letters only, its backing met the first label's backing, and the figure was drawn with 2 overlaps)."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("adjacent_feature", style=RegionAnnotationStyle())
    labels = _region_labels_with_their_marks(drawing)

    assert messages == [] and label_fit_report(drawing) is None
    # Ink boxes (left, top, right, bottom): the second label stands above the first.
    assert labels["r1"][0][3] <= labels["r0"][0][1]
    for annotation_id in ("r0", "r1"):
        (left, _top, right, _bottom), spans = labels[annotation_id]
        assert any(left < end and right > start for start, end in spans), annotation_id
    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(214.998, abs=0.01)


def _ink_boxes_meet(left: tuple[float, float, float, float], right: tuple[float, float, float, float]) -> bool:
    return left[0] < right[2] and right[0] < left[2] and left[1] < right[3] and right[1] < left[3]


def test_three_region_labels_whose_letters_meet_each_move_past_the_labels_before_them() -> None:
    """Three overlapping highlights: the second label moves past the first label's letters, and the third
    moves past the first label's letters and the place the second label moves to, so each stands in a row of
    its own, over its own mark, and the figure does not warn."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("three_overlap")
    labels = _region_labels_with_their_marks(drawing)

    assert messages == [] and label_fit_report(drawing) is None
    # Ink boxes (left, top, right, bottom): each label stands above the one placed before it.
    assert labels["r2"][0][3] <= labels["r1"][0][1] and labels["r1"][0][3] <= labels["r0"][0][1]
    for annotation_id in ("r0", "r1", "r2"):
        (left, _top, right, _bottom), spans = labels[annotation_id]
        assert any(left < end and right > start for start, end in spans), annotation_id


def test_region_label_moves_of_two_pairs_are_kept_together() -> None:
    """The pair at 1000 clears as in "adjacent_feature" (the second label moves past the backing the first gets),
    and the fourth label's move past the third label's letters clears too: the figure keeps both moves and does
    not warn."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("pair_plus_feature_pair", style=RegionAnnotationStyle())
    labels = _region_labels_with_their_marks(drawing)

    assert labels["r3"][0][3] <= labels["r2"][0][1]
    (left, _top, right, _bottom), spans = labels["r3"]
    assert any(left < end and right > start for start, end in spans)
    assert not _ink_boxes_meet(labels["r0"][0], labels["r1"][0])
    assert messages == [] and label_fit_report(drawing) is None


def test_a_region_label_move_that_puts_its_letters_over_another_label_is_left_out_and_the_others_are_kept() -> None:
    """A region label that requested nothing and is left over the letters of a region label that moved past other
    letters names that label's request to leave out, and the other requests are kept. This is a direct test of
    ``FeatureLabelRows.left_out_by``: each request is measured in the view the next figure draws, so no generated
    figure reaches this rule any more, but the receipt for region label room states it, and it stays pinned here.
    A label met that requested nothing names no request."""

    from gbdraw.annotations.layout import RegionLabelShift
    from gbdraw.labels.linear import FeatureLabelRows, LabelRoomRequest, RegionLabelConflict

    rows = FeatureLabelRows(
        (),
        (
            # The label placed second moves past the first label's letters; the fifth moves past the fourth's.
            LabelRoomRequest((0, 1), 1, shift=RegionLabelShift("regions", 0, "r1", -12.0)),
            LabelRoomRequest((0, 4), 1, shift=RegionLabelShift("regions", 0, "r4", -12.0)),
        ),
    )

    # The label placed third now meets the moved label's letters: that move is left out, the other kept.
    assert rows.left_out_by((RegionLabelConflict((0, 2), frozenset({(0, 1)}), frozenset()),)) == {(0, 1)}
    # Met by a label that requested nothing: no request is left out.
    assert rows.left_out_by((RegionLabelConflict((0, 2), frozenset({(0, 0)}), frozenset()),)) == frozenset()


def test_a_third_region_label_moves_past_the_places_the_next_figure_draws_the_two_before_it() -> None:
    """The third label's letters meet the second label's. The second label moves past the backing the first
    gets (as in "adjacent_feature"), and the third moves past the second's proposed place: each of the three
    stands clear above the one before it, over its own mark, less than its own height above it (no empty row),
    and the figure does not warn."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("adjacent_feature_third", style=RegionAnnotationStyle())
    labels = _region_labels_with_their_marks(drawing)

    # Ink boxes (left, top, right, bottom).
    for upper, lower in (("r2", "r1"), ("r1", "r0")):
        top, bottom = labels[upper][0][1], labels[upper][0][3]
        assert 0.0 <= labels[lower][0][1] - bottom < bottom - top, upper
        (left, _top, right, _bottom), spans = labels[upper]
        assert any(left < end and right > start for start, end in spans), upper
    assert messages == [] and label_fit_report(drawing) is None


def test_two_region_labels_whose_feature_labels_need_new_rows_put_them_in_rows_of_their_own() -> None:
    """The short labels each meet one of two stacked feature labels, which move to new rows. The second move is
    measured with the first feature label in the row the first move asks for, so the two feature labels do not
    meet there: the figure keeps both moves and the far pair's move past each other, and does not warn."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("two_rows_far_pair", style=RegionAnnotationStyle())
    labels = _region_labels_with_their_marks(drawing)
    root = ElementTree.fromstring(drawing.tostring())
    parents = {child: parent for parent in root.iter() for child in parent}
    feature_labels = [
        _text_ink_box(text, parents)
        for text in root.iter()
        if text.tag.endswith("text") and text.attrib.get("data-label-feature-id") and (text.text or "").startswith("tRNA")
    ]

    assert labels["r3"][0][3] <= labels["r2"][0][1]
    for annotation_id in ("r2", "r3"):
        (left, _top, right, _bottom), spans = labels[annotation_id]
        assert any(left < end and right > start for start, end in spans), annotation_id
    assert len(feature_labels) == 2 and not _ink_boxes_meet(*feature_labels)
    assert messages == [] and label_fit_report(drawing) is None


def test_every_feature_label_move_of_a_request_is_measured_with_the_moves_requested_before_it() -> None:
    """The second label's request moves two feature labels to new rows; the second of them, measured with the
    first move only, would go to the row where the first label's request puts another feature label, over its
    letters. Measured with that move too, it goes one row further: the figure keeps every request and does not
    warn."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("three_requests_one_row", style=RegionAnnotationStyle())

    assert messages == [] and label_fit_report(drawing) is None


def _proposed_rows(monkeypatch: pytest.MonkeyPatch) -> list[dict[tuple[int, int], list[int]]]:
    """Every row each proposal of the next figures asks for, by feature label (record, source feature)."""

    import gbdraw.api.diagram as diagram
    from gbdraw.labels.linear import LinearLabelFit

    proposals: list[dict[tuple[int, int], list[int]]] = []
    keeps = diagram.keeps_feature_label_rows

    def recorded(before: LinearLabelFit, after: LinearLabelFit) -> bool:
        assert before.new_rows is not None
        rows: dict[tuple[int, int], list[int]] = {}
        for row in (*before.new_rows.moved, *(row for request in before.new_rows.requests for row in request.rows)):
            rows.setdefault((row.record_index, row.source_feature_index), []).append(row.row)
        proposals.append(rows)
        return keeps(before, after)

    monkeypatch.setattr(diagram, "keeps_feature_label_rows", recorded)
    return proposals


def test_a_request_meets_a_feature_label_another_request_moved_in_the_row_it_asks_for(monkeypatch: pytest.MonkeyPatch) -> None:
    """The third label's request moves "cytochrome b 1" to a new row, 8 (the first label's request moves two
    feature labels into one new row, 7, and the second's asks for 8). The fourth label's letters meet it where the
    figure draws it now, but not in that row: its request leaves the feature label there, one row per feature
    label, and the figure stands one row lower than with the label moved again."""

    from gbdraw.api.diagram import label_fit_report

    proposals = _proposed_rows(monkeypatch)
    drawing, messages = _region_case("request_then_request", style=RegionAnnotationStyle())

    assert proposals and all(len(rows) == 1 for proposal in proposals for rows in proposal.values())
    assert proposals[-1][(0, 1)] == [8]
    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(412.017, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None


def test_a_feature_label_a_request_moves_to_a_new_row_lands_clear_of_the_region_labels_placed_before(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The request of "Region B with a very long label3" moves "cytochrome b 1" and "cytochrome b 0" to new rows. In
    the lower new row, "cytochrome b 0" would stand under "A long region label here1" and "Region B with a very long
    label2", which the next figure keeps in place, and that figure would move it back under the requesting label
    (four region label overlaps drawn, warned, at 249.2988). Measured where it lands there, it goes one row further
    up: the first try asks for rows 2 and 3, and the next figure clears every region label at the same height."""

    from gbdraw.api.diagram import label_fit_report

    proposals = _proposed_rows(monkeypatch)
    drawing, messages = _region_case("new_row_under_region", style=RegionAnnotationStyle())

    assert proposals == [{(0, 1): [2], (0, 0): [3]}]
    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(249.2988, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None


def test_cli_a_new_row_lands_clear_of_a_region_label_whose_slot_the_next_figure_moves_out(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Lambda (``above``, both strands): the highlight label's request moves the "ea8.5" label to a new row 19. Where
    this figure draws it, "No cap bracket" (a slot stacked above the feature labels) covers that row; the next figure's
    plan moves that slot out with the feature labels' room, so the move stands and no region label overlap is left."""

    from gbdraw import cli

    table = tmp_path / "regions.tsv"
    table.write_text(
        "set_id\tid\tmark\tstart\tend\tlabel\n"
        "regions\th1\thighlight\t27000\t31000\tHighlight label\n"
        "regions\tk3\tbracket\t25000\t33000\tNo cap bracket\n"
    )
    proposals = _proposed_rows(monkeypatch)
    monkeypatch.setattr(sys, "argv", [
        "gbdraw", "linear", "--gbk", str(Path(__file__).parent / "test_inputs" / "NC_001416.gb"),
        "--annotation_table", str(table), "--track_layout", "above", "--separate_strands", "--show_labels", "all",
        "-o", str(tmp_path / "lambda"), "-f", "svg",
    ])
    cli.main()

    assert "region label" not in capsys.readouterr().err
    assert proposals and proposals[0][(0, 95)] == [19]


def test_a_request_moves_a_feature_label_on_from_the_row_another_label_moved_it_to(monkeypatch: pytest.MonkeyPatch) -> None:
    """The second label moves the first feature label to another row of the figure, and the third label's request
    moves it on from there: the next figure is asked for one row of that feature label, the request's."""

    from gbdraw.api.diagram import label_fit_report

    proposals = _proposed_rows(monkeypatch)
    drawing, messages = _region_case("move_then_request", style=RegionAnnotationStyle())

    assert proposals and all(len(rows) == 1 for proposal in proposals for rows in proposal.values())
    assert proposals[-1][(0, 0)] == [5]
    assert messages == [] and label_fit_report(drawing) is None


def test_a_region_label_moved_past_other_region_labels_asks_room_for_the_feature_labels_it_meets_there(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A region label that moves on past the letters of the region labels before it meets the letters of
    "tRNA-Leu with a long product name 3" at that place. Its request moves that feature label to the nearest row
    the other requests leave free (rows 3 and 4 hold the feature labels they move), so the next figure keeps every
    request and clears every region label, and does not warn."""

    from gbdraw.api.diagram import label_fit_report

    proposals = _proposed_rows(monkeypatch)
    drawing, messages = _region_case("shift_meets_feature_label", style=RegionAnnotationStyle())

    assert proposals and all(len(rows) == 1 for proposal in proposals for rows in proposal.values())
    assert proposals[-1][(0, 3)] == [5]
    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(313.507, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None


def test_two_requests_whose_labels_meet_are_kept_when_each_is_measured_past_the_one_before(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """"A long region label here1" meets "Region B with a very long label2", moved past "Rc0", and the feature
    label "Rc0" asks a new row for. Each request is measured where the next figure draws the earlier labels (it
    kept 4 overlaps before), so the figure that keeps the requests of "Rc0" and "A long region label here1", two
    rows more than the first figure (6 region label overlaps), reads clear with no backing over a white part."""

    proposals = _proposed_rows(monkeypatch)
    drawing, messages = _region_case("two_moves_one_conflict", style=RegionAnnotationStyle())

    # One row more than dev's 313.507, where "A long region label here1" was backed over a halo (RGN-FRONT).
    assert proposals[-1] == {(0, 2): [5], (0, 1): [6]}
    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(346.3435, abs=0.01)
    assert messages == []


def test_a_conflict_a_later_way_clears_is_neither_counted_nor_requested() -> None:
    """"Ra label1" is placed under the white casing of a feature label's underline. "Region B with a very long
    label2", placed later, moves that feature label to another row in the same figure, which clears "Ra label1".
    The figure counts each label's conflicts, and makes its requests, once every label is placed, so "Ra label1"
    asks for nothing and "Rc0" moves its feature label within the figure: no row is added and every region label
    reads clear. Before, "Ra label1" asked a new row for that feature label when it was placed, the row it asked
    for kept "Rc0" from moving its own feature label in the figure, and the figure was drawn one row taller
    (444.853)."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("cleared_by_a_later_move")

    svg = drawing.tostring()
    view_box = re.search(r'viewBox="([^"]+)"', svg)
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(412.017, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None and _region_label_crossings(svg) == []


@pytest.mark.parametrize("style", [RegionAnnotationStyle(), _REGION_STYLE], ids=["plain", "region"])
def test_a_request_moves_on_a_feature_label_a_later_region_label_moved_into_the_row_it_needs(
    style: RegionAnnotationStyle,
) -> None:
    """"A long region label here2" asks for rows for the feature labels it meets. The nearest row holds
    "NADH dehydrogenase subunit 4L 0", which "Region B with a very long label3", placed later, moved there in the
    same figure. The request moves that feature label on by one more row, where "Region B with a very long label3"
    still reads clear, so it needs no new row: the figure is drawn at 412.017 with every region label clear and
    no message. Without that move, the request put its feature labels into a new row (444.853)."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("row_a_later_move_took", style=style)

    svg = drawing.tostring()
    view_box = re.search(r'viewBox="([^"]+)"', svg)
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(412.017, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None and _region_label_crossings(svg) == []


@pytest.mark.parametrize(("style", "height"), [(RegionAnnotationStyle(), 280.6705), (_REGION_STYLE, 313.507)], ids=["plain", "region"])
def test_a_request_whose_move_again_does_not_fit_keeps_the_way_with_that_label_in_place(
    style: RegionAnnotationStyle, height: float
) -> None:
    """"Region B with a very long label1" asks for a row for "tRNA-Pro with a long product name 2". The nearest row
    holds "tRNA-Ser long name 3", which "A long region label here2", placed later, moved there in the same figure;
    moving it on again would make the feature labels fit worse, so that way is refused. The request then takes the
    way it finds with "tRNA-Ser long name 3" left where it was moved: "tRNA-Pro with a long product name 2" goes to
    a new row, and every region label reads clear with no message. Refusing the whole request there drew the figure
    one row shorter (247.834), with "Region B with a very long label1" over a feature label and a warning."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("move_again_that_does_not_fit", style=style)

    svg = drawing.tostring()
    view_box = re.search(r'viewBox="([^"]+)"', svg)
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(height, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None and _region_label_crossings(svg) == []


@pytest.mark.parametrize(
    ("name", "rows", "height"),
    [
        ("backed_in_place_after_requests", {(0, 3): [4], (0, 2): [5]}, 313.507),
        ("backed_in_place_four_labels", {(0, 4): [6], (0, 6): [7], (0, 1): [3]}, 379.18),
    ],
)
def test_a_later_region_label_moves_clear_of_the_backing_an_earlier_label_left_in_conflict_may_get(
    monkeypatch: pytest.MonkeyPatch, name: str, rows: dict[tuple[int, int], list[int]], height: float
) -> None:
    """A region label left in conflict over feature labels that later labels ask to move may be drawn in place on
    its backing by the next figure. The later labels' moves pass that backing, not its letters, so the next figure
    keeps the first proposal and every region label reads clear. Before, they passed its letters only, a later
    label's backing met its backing in the next figure, the proposals were refused, and the first figure was drawn
    with 6 region label overlaps in both cases.

    "backed_in_place_after_requests" moves "cytochrome b 2" and "tRNA-Ser long name 3" to two new rows: 313.507,
    two rows taller than the first figure (247.834). "backed_in_place_four_labels" moves three feature labels into
    rows the first figure already has, so its height stays 379.18."""

    from gbdraw.api.diagram import label_fit_report

    proposals = _proposed_rows(monkeypatch)
    drawing, messages = _region_case(name, style=RegionAnnotationStyle())

    assert proposals == [rows]
    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(height, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None


def test_a_region_label_moved_past_others_keeps_its_backing_clear_of_them() -> None:
    """A region label moved on past other region labels is drawn by the next figure on its backing where it still
    meets leader lines. Its move, and the feature labels that make way for it, are measured by what it covers there:
    its letters keep the gap and its backing meets nothing but leaders, so the next figure accepts it and every
    region label reads clear (379.18; a feature label takes one row more, so that no backing covers the white
    casing under its underline). Before, the move was measured by its letters, its backing in the next figure met
    another label, and the figure kept 2 region label overlaps."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("moved_past_backed", style=RegionAnnotationStyle())
    svg = drawing.tostring()

    view_box = re.search(r'viewBox="([^"]+)"', svg)
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(379.18, abs=0.01)
    assert _region_label_crossings(svg) == []
    assert messages == [] and label_fit_report(drawing) is None


@pytest.mark.parametrize(
    ("case", "height"),
    [("unbacked_in_next", 313.507), ("backed_once_shifted", 379.18), ("backed_once_made_way", 346.3435)],
)
def test_a_proposed_region_label_is_measured_backed_only_where_the_next_figure_backs_it(case: str, height: float) -> None:
    """The later labels' moves pass each earlier region label where the next figure draws it, backed only where
    the next figure backs it: on the record's leader lines once the feature labels its letters meet make way,
    measured with the feature labels where the requests so far put them and the region labels placed before it
    where the next figure draws them. ``unbacked_in_next``: a label left in conflict meets no leader in the next
    figure, so a later one moves past its letters, and the figure needs no extra row (313.507; before, it was
    entered at its backing, the later label moved 1 px higher into a feature label, and the figure took a row
    more). ``backed_once_shifted`` and ``backed_once_made_way``: a label the next figure backs only once a later
    request shifts another region label off it, or once its own request moves the feature letters it meets, is
    passed at its backing, so every region label reads clear."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case(case, style=RegionAnnotationStyle())

    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(height, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None


def test_a_later_region_label_request_meets_the_earlier_labels_where_the_next_figure_draws_them() -> None:
    """Every way a later region label requests is measured where the next figure draws the earlier labels: the
    feature labels where the requests so far put them, the region labels at the places the requests move them to.
    Here an earlier label's request moves it past another, and a later label's request is clear of it only at its
    first place; measured at its next place, the later label moves past it too, and every region label reads clear
    (412.0165). Before, only a move past other region labels read the next places, the later request asked for
    nothing, the next figure left two labels over others, and the figure kept the first one, 14 overlaps."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("met_at_next_place", style=RegionAnnotationStyle())

    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(412.0165, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None


def test_a_request_that_leaves_a_region_label_in_place_on_leader_lines_is_made_only_where_its_backing_clears() -> None:
    """A request that does not move a region label past other region labels and leaves it on leader lines of the
    next figure (here the requests placed before it moved the feature labels it met off it, so it moves none itself)
    is made only where that figure's backing test passes there: the next assembly backs the label only then, so a
    request whose backing meets another label's next backing would leave it over that label. Here such a request
    is not made, another way is taken, and every region label reads clear (379.18). Before, the request was made,
    the next figure left the label in conflict with the other's backing, and the figure kept three region labels
    over others. (A move past other region labels whose backing test fails is still requested, of the label only:
    ``test_a_move_past_region_labels_is_requested_of_the_label_only_where_its_backing_would_not_clear``.)"""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("backed_in_next_view", style=RegionAnnotationStyle())

    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(379.18, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None


def test_a_request_with_a_new_row_is_measured_with_the_backing_the_next_figure_draws() -> None:
    """The first region label's letters meet one feature label; its request moves that label to a new row and leaves
    the region label on its leader, where the next figure draws it in front on its backing. The backing reaches
    1.8 px further up than the letters, 1.3 px into the feature label in the row above: the request measures the
    label with that backing and moves that feature label too, and the next figure draws the region label backed on the
    leader, with every region label clear (346.3435). Measured with the letters only, the request left that feature
    label in place, the next figure refused the backing and left the label over the leader (one overlap, drawn as
    the refused figure at 313.507)."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("new_row_backing", style=RegionAnnotationStyle())
    svg = drawing.tostring()

    assert [text.text for _target, _rect, text in _front_labels(svg)] == ["Region B with a very long label0"]
    view_box = re.search(r'viewBox="([^"]+)"', svg)
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(346.3435, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None


def test_a_move_past_region_labels_goes_past_their_backings_where_that_spares_a_new_row(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """"A long region label here2" moves past the region labels before it. Just past their letters, its backing
    overlapping theirs, it meets "cytochrome b 9", which only a new row clears; past their backings it meets no
    feature label. The request takes that farther place and asks no row for "cytochrome b 9": every region label
    reads clear in a figure with one new row only (379.18, the row "cytochrome b 8" needs), not two (412.0165).
    (With a halo round the feature labels, that place puts its backing over the halo of a feature label, which no
    backing covers, so that figure takes the second row.)"""

    from gbdraw.api.diagram import label_fit_report

    proposals = _proposed_rows(monkeypatch)
    drawing, messages = _region_case("past_backings_no_new_row", {"labels.linear.line": "none"}, style=RegionAnnotationStyle())

    svg = drawing.tostring()
    assert proposals and all((0, 9) not in proposal for proposal in proposals)
    view_box = re.search(r'viewBox="([^"]+)"', svg)
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(379.18, abs=0.01)
    assert _region_label_crossings(svg) == []
    assert messages == [] and label_fit_report(drawing) is None


def test_a_new_row_request_whose_backing_meets_a_region_label_gives_way_to_a_move_past_it() -> None:
    """The request of "Region B with a very long label3" that moves a feature label to a new row leaves the region
    label on a leader, where its backing would meet another region label. The next figure refuses that backing, so
    this is no request and the label asks to move past the other region labels instead, which moves cytochrome b 1 to
    a higher row: every region label is clear, and "Region B with a very long label3" is drawn in front on its backing
    (280.6705). A request that kept its moves for the letters there left the label over the cytochrome b 1 letters
    (one overlap, drawn at 247.834)."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("new_row_backing_on_region", style=RegionAnnotationStyle())

    svg = drawing.tostring()
    view_box = re.search(r'viewBox="([^"]+)"', svg)
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(280.6705, abs=0.01)
    assert [text.text for _target, _rect, text in _front_labels(svg)] == ["Region B with a very long label3"]
    assert _region_label_crossings(svg) == []
    assert messages == [] and label_fit_report(drawing) is None


def test_a_request_measures_the_backing_where_its_letters_meet_only_a_leader_the_requests_before_left() -> None:
    """The request of "Ra label1" moves tRNA-Leu 2 to a new row. Where the next figure draws it, the letters of
    "A long region label here0" meet only tRNA-Leu 2's leader, and the backing drawn behind them there reaches
    1.3 px into tRNA-Pro 1 in the row above. The request of "A long region label here0" measures that backing too
    and moves tRNA-Pro 1 to a new row: the next figure draws both region labels backed on leaders, with every
    region label clear (313.507). Measured with the letters only, it asked for nothing, and the figure left that
    label over the leader (one overlap, warned, at 280.6705)."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("new_row_backing_letters_on_leader", style=RegionAnnotationStyle())
    svg = drawing.tostring()

    assert sorted(text.text for _target, _rect, text in _front_labels(svg)) == ["A long region label here0", "Ra label1"]
    view_box = re.search(r'viewBox="([^"]+)"', svg)
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(313.507, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None


def test_requests_measured_in_the_drawn_figure_clear_its_region_labels_in_the_first_try() -> None:
    """The first figure has three region label overlaps. Each request is measured in the figure as drawn, after
    the moves of every label, so the first try clears every region label, one row taller (313.507), and is kept
    with no message. Before, the first try left one region label overlap and was refused, a later try left two,
    and the refused try was drawn with a warning (280.6705)."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("cleared_in_the_first_try", style=RegionAnnotationStyle())

    svg = drawing.tostring()
    view_box = re.search(r'viewBox="([^"]+)"', svg)
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(313.507, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None and _region_label_crossings(svg) == []


def test_a_kept_try_gives_way_to_an_earlier_refused_try_with_fewer_region_label_overlaps() -> None:
    """The first figure has three region label overlaps. The first try leaves one and is refused; the next try is
    kept, but two region labels overlap there. A kept try is drawn only when no earlier try that may be drawn has
    fewer region label overlaps, so the refused try is drawn (247.834), and the warning counts its one overlap."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("kept_after_fewer_refused", style=RegionAnnotationStyle())

    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(247.834, abs=0.01)
    report = label_fit_report(drawing)
    assert report is not None and sum(record.fit.region_overlaps for record in report.records) == 1
    assert messages == [
        "kept_after_fewer_refused: 5 region labels do not fit at 10 px (1 region label overlap). The figure is drawn."
    ]


def test_a_move_past_region_labels_is_requested_of_the_label_only_where_its_backing_would_not_clear() -> None:
    """With no label spacing (``labels.spacing.linear`` 0, below the backing's pad), a region label moved past
    others can rest on leader lines where its backing would meet another label; the move is still requested, of
    the label only, and the next figure places it again: every region label reads clear (298.507), with no
    warning. Requesting nothing there instead leaves one region label overlap at the same height."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("past_unbacked_at_no_spacing", {"labels.spacing.linear": 0}, style=RegionAnnotationStyle())

    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(298.507, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None


def test_a_region_label_on_leader_lines_is_backed_where_its_backing_meets_only_another_backing() -> None:
    """Two region labels meet where one's backing or letters meet the other's letters; backing on backing alone is
    no meeting (white over white hides no letters). Here both labels rest on the "cytochrome b 2" leader line and
    their backings overlap about 1 px while each set of letters stays clear of the other's backing: both are drawn
    in front on their backings and no region label overlap is counted. Before, the second label's backing test
    counted the first label's backing as ink, the label was drawn unbacked over the leader, and the figure warned
    of one region label overlap."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("backing_on_backing", style=RegionAnnotationStyle())
    root = ElementTree.fromstring(drawing.tostring())
    parents = {child: parent for parent in root.iter() for child in parent}

    def backing_ys(rect) -> tuple[float, float]:
        top = _translation(rect, parents)[1] + float(rect.attrib["y"])
        return top, top + float(rect.attrib["height"])

    assert messages == [] and label_fit_report(drawing) is None
    (upper, upper_text), (lower, lower_text) = sorted(
        ((backing_ys(rect), text) for _target, rect, text in _front_labels(drawing.tostring())), key=lambda item: item[0]
    )
    # The backings overlap; neither reaches the other's letters.
    assert upper[1] > lower[0]
    assert upper[1] <= _text_ink_box(lower_text, parents)[1]
    assert _text_ink_box(upper_text, parents)[3] <= lower[0]


def test_a_region_label_request_is_measured_where_the_next_figure_places_it_from_its_own_x() -> None:
    """A region label's request for room is measured where the next figure places it, from its own x, not at the x
    this figure gave it. Here "A long region label here0" is placed a few px right of its own x in this figure,
    beside the unbacked letters of "A long region label here1"; the next figure places it from its own x, where
    its letters stand on here1's backing. Measured at this figure's x, its request was accepted with no move, the
    next figure drew it unbacked over that backing and the leader lines of two feature labels, and the figure
    warned of three overlaps."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("next_place_from_own_x", style=RegionAnnotationStyle())
    assert messages == [] and label_fit_report(drawing) is None


@pytest.mark.parametrize(
    ("case", "height"), [("clear_here_request_lands_on_it", 346.3435), ("backing_meets_feature_letters", 346.3435)]
)
def test_a_region_label_requests_room_where_the_next_figure_places_it_in_conflict(case: str, height: float) -> None:
    """A region label that may request room is measured where the next figure places it, also where this figure
    clears it. In "clear_here_request_lands_on_it" this figure draws "Ra label0" clear, backed on leader lines,
    and the request of "Region B with a very long label1", placed before it, moves that label up onto it: it
    requested nothing, and the figure drew two region label overlaps. In "backing_meets_feature_letters" the
    letters of "A long region label here1" meet only leader lines, and the backing behind them would meet a
    feature label's letters: this figure cannot clear it without moving that feature label for the backing, which
    only a request does, so it requested nothing and the figure drew two overlaps."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case(case, style=RegionAnnotationStyle())
    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None and float(view_box.group(1).split()[3]) == pytest.approx(height, abs=0.01)
    assert messages == [] and label_fit_report(drawing) is None


def test_a_move_past_region_labels_places_the_label_along_its_span_from_its_own_x() -> None:
    """A region label moved past other region labels is placed along its span from its own x, as the next figure
    places it there, so the place the request is measured at is the place drawn. Here "A long region label here2"
    moves up past "Ra label1"; along its span every x comes within the label spacing of the backing "Ra label0" has
    in the next figure, and of those the one nearest its own x puts its letters on that backing: the move passes
    "Ra label0" too, and the figure keeps that try with no overlap. Placed from the x it had before the move, the
    request rested beside that backing, the next figure placed the label on it, and three overlaps were drawn."""

    from gbdraw.api.diagram import label_fit_report

    drawing, messages = _region_case("past_from_own_x", style=RegionAnnotationStyle())
    assert messages == [] and label_fit_report(drawing) is None


def test_a_refused_figure_leaves_out_the_request_of_a_region_label_met_that_moved_only_feature_labels() -> None:
    """A region label that requested nothing and is left over a region label in the next figure names that label's
    request to leave out, though the request moved only feature labels (no move of its own): those moves let the
    next figure draw the label backed where the first drew it unbacked, and its backing is what the other label now
    meets. This is a direct test of ``FeatureLabelRows.left_out_by``: each request is measured in the view the next
    figure draws, so no generated figure reaches this rule any more, but the receipt for region label room states it,
    and it stays pinned here. Met through feature labels alone, the last placed of the requests that moved them is
    named."""

    from gbdraw.annotations.layout import RegionLabelShift
    from gbdraw.labels.linear import FeatureLabelRow, FeatureLabelRows, LabelRoomRequest, RegionLabelConflict

    rows = FeatureLabelRows(
        (),
        (
            # The label placed second moves feature label 3 to another row and does not move itself.
            LabelRoomRequest((0, 1), 1, (FeatureLabelRow(0, 3, 4),)),
            LabelRoomRequest((0, 3), 1, shift=RegionLabelShift("regions", 0, "r3", -12.0)),
            LabelRoomRequest((0, 4), 1, (FeatureLabelRow(0, 6, 2),)),
        ),
    )

    # The label placed third meets the second region label (its backing), not the feature label it moved.
    assert rows.left_out_by((RegionLabelConflict((0, 2), frozenset({(0, 1)}), frozenset()),)) == {(0, 1)}
    # Met through the feature labels the second and the fifth labels moved: the fifth, placed last, is named.
    assert rows.left_out_by((RegionLabelConflict((0, 2), frozenset(), frozenset({(0, 3), (0, 6)})),)) == {(0, 4)}


def test_a_figure_that_keeps_no_try_draws_the_refused_try_with_fewer_region_label_overlaps() -> None:
    """When no try is kept, the refused try with the fewest region label overlaps is drawn if it makes no count
    the keep rule checks larger than the first figure's. Here the one try moves a feature label to another row for
    the label that asked for room, and leaves one region label overlap where the first figure has two, but is
    refused; with that request left out, no label asks again. The try is drawn in the rows of the first figure
    (2470.3725 x 247.834), and the warning counts its one overlap. Before, the first figure was drawn with two
    overlaps although that try had been built."""

    drawing, messages = _region_case("refused_with_fewer_in_place", style=RegionAnnotationStyle())

    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None
    assert [float(value) for value in view_box.group(1).split()[2:]] == pytest.approx([2470.3725, 247.834], abs=0.01)
    assert messages == [
        "refused_with_fewer_in_place: 5 region labels do not fit at 10 px (1 region label overlap). The figure is drawn."
    ]


@pytest.mark.parametrize(
    ("case", "height", "size", "content", "message"),
    [
        (
            "refused_with_fewer",
            "330px",
            [2367.9975, 330.0],
            313.507,
            "refused_with_fewer: 4 region labels do not fit at 10 px (2 region label overlaps). The figure is drawn.",
        ),
        (
            "kept_two_rows_taller",
            "281px",
            [2385.1635, 281.0],
            280.6705,
            "kept_two_rows_taller: 4 region labels do not fit at 10 px (10 region label overlaps). The figure is drawn.",
        ),
    ],
)
def test_a_try_taller_than_a_requested_figure_height_is_not_drawn(
    case: str, height: str, size: list[float], content: float, message: str
) -> None:
    """A try is drawn, kept or refused, only when it fits a requested figure height; otherwise the first figure is
    drawn at that height, as before the tries. ``refused_with_fewer`` at 330 px: its refused try with one overlap
    is 346.3435 px tall, so the first figure (313.507 px, two overlaps) is drawn. ``kept_two_rows_taller`` at
    281 px: the try kept without a requested height is 346.3435 px tall, so the first figure (280.6705 px, ten
    overlaps) is drawn. Before, the taller try was chosen and the requested height was refused with an error."""

    from gbdraw.render.composition import applied_composition_plan

    drawing, messages = _region_case(case, {"canvas.figure_height": height}, style=RegionAnnotationStyle())

    view_box = re.search(r'viewBox="([^"]+)"', drawing.tostring())
    assert view_box is not None
    assert [float(value) for value in view_box.group(1).split()[2:]] == pytest.approx(size, abs=0.01)
    assert applied_composition_plan(drawing).content_bounds.height == pytest.approx(content, abs=0.01)
    assert messages == [message]


@pytest.mark.timeout(60)
@pytest.mark.parametrize("spacing", [-2.0, 0.0])
def test_a_linear_label_spacing_that_is_not_positive_still_draws_the_figure(spacing: float) -> None:
    """``labels.spacing.linear`` is the gap a moved label keeps from the letters it passes. The Python API
    accepts a gap of 0 or less as on dev (PD-OI-081 keeps the accepted range), and the region label move with
    such a gap ends: the figure is returned (it hung before)."""

    drawing, _messages = _region_case("adjacent", {"labels.spacing.linear": spacing})

    assert "<svg" in drawing.tostring()


@pytest.mark.timeout(60)
@pytest.mark.parametrize("may_back", [False, True])
@pytest.mark.parametrize("gap", [-2.0, 0.0, 3.0])
def test_a_region_label_move_ends_past_the_labels_it_meets_whatever_the_gap(gap: float, may_back: bool) -> None:
    """The move past other region labels passes each label it meets once, so it ends after as many moves as there
    are such labels, also with a gap that gives a move no room (a caller that does not read the config). Its
    letters end ``gap`` past the label it met, and what it covers in the next figure clear of it too: its backing
    (padded 1.8 px at 10 px) in a track that may back it, else its letters."""

    from gbdraw.diagrams.linear.annotation_labels import LabelObstacle, _past_region_labels
    from gbdraw.layout.spatial import Aabb
    from gbdraw.render.drawers.linear.annotations import LinearAnnotationLabel

    label = LinearAnnotationLabel(
        "a", "Label", 50.0, -10.0, "middle", 10.0, "#000", Aabb(10.0, -15.0, 90.0, -5.0), ((0.0, 100.0),), -0.3
    )
    obstacles = [LabelObstacle(Aabb(0.0, -14.0, 100.0, -4.0), (0, "region", 0))]
    moved = _past_region_labels(
        label, 0.0, obstacles, gap, above=True, may_back=may_back, record_index=0, own_x=label.x
    )

    # One move up past the label it met (ink boxes are slot-local; the origin is 0).
    assert moved is not None and moved.ink.max_y == pytest.approx(-14.0 - max(gap, 1.8 if may_back else 0.0))


def _region_label_crossings(svg: str) -> list[tuple[str, str]]:
    """Each (region label, feature id) whose drawn letters, or backing when it is drawn in front, meet that
    feature label's letters, its underline (a horizontal line bound to the label, with its stroke) or its white
    box (a rect bound to the label, OV-1357), and each whose letters drawn behind the record's labels, or backing
    when it is drawn in front, meet that label's underline casing (the white line under its underline) or its halo
    (a white stroke round its letters, reaching half its width beyond their ink): drawn over the first, covered by
    the second (``RGN-FRONT``)."""

    root = ElementTree.fromstring(svg)
    parents = {child: parent for parent in root.iter() for child in parent}

    def tag(element) -> str:
        return element.tag.rsplit("}", 1)[-1]

    features: list[tuple[str, tuple[float, float, float, float]]] = []
    casings: list[tuple[str, tuple[float, float, float, float]]] = []
    by_id = {element.attrib["id"]: element for element in root.iter() if "id" in element.attrib}
    for element in root.iter():
        feature = element.attrib.get("data-label-feature-id")
        if feature and tag(element) == "text":
            features.append((feature, _text_ink_box(element, parents)))
        elif feature and tag(element) == "rect":
            dx, dy = _translation(element, parents)
            x, y = dx + float(element.attrib["x"]), dy + float(element.attrib["y"])
            features.append((feature, (x, y, x + float(element.attrib["width"]), y + float(element.attrib["height"]))))
        elif feature and tag(element) == "line" and element.attrib["y1"] == element.attrib["y2"]:
            dx, dy = _translation(element, parents)
            x1, x2, y = float(element.attrib["x1"]), float(element.attrib["x2"]), float(element.attrib["y1"])
            half = 0.5 * float(element.attrib["stroke-width"])
            if x1 != x2:
                # An underline's white casing is drawn after the region labels behind the record and before those
                # in front: it hides the letters of the first only.
                (casings if element.attrib["stroke"] == "#ffffff" else features).append(
                    (feature, (dx + min(x1, x2), dy + y - half, dx + max(x1, x2), dy + y + half))
                )
        elif tag(element) == "use" and element.attrib.get("stroke") == "#ffffff":
            text = by_id[element.attrib["{http://www.w3.org/1999/xlink}href"].lstrip("#")]
            if text.attrib.get("data-label-feature-id"):
                reach = 0.5 * float(element.attrib["stroke-width"])
                left, top, right, bottom = _text_ink_box(text, parents)
                casings.append((text.attrib["data-label-feature-id"], (left - reach, top - reach, right + reach, bottom + reach)))
    regions: list[tuple[str, tuple[float, float, float, float]]] = []
    behind: list[tuple[str, tuple[float, float, float, float]]] = []
    for group in root.iter():
        if not (group.attrib.get("data-gbdraw-annotation-label") or group.attrib.get("data-gbdraw-region-label-for")):
            continue
        for element in group:
            if tag(element) == "text":
                regions.append((element.text or "", _text_ink_box(element, parents)))
                if not group.attrib.get("data-gbdraw-region-label-for"):
                    behind.append(regions[-1])
            elif tag(element) == "rect" and group.attrib.get("data-gbdraw-region-label-for"):
                dx, dy = _translation(element, parents)
                x, y = dx + float(element.attrib["x"]), dy + float(element.attrib["y"])
                text = next(child for child in group if tag(child) == "text")
                regions.append((text.text or "", (x, y, x + float(element.attrib["width"]), y + float(element.attrib["height"]))))
                behind.append(regions[-1])
    return sorted(
        {(name, feature) for name, box in regions for feature, ink in features if _boxes_overlap(box, ink)}
        | {(name, feature) for name, box in behind for feature, line in casings if _boxes_overlap(box, line)}
    )


def _six_kb(start: int, end: int, label: str, features: tuple[tuple[int, int, str], ...], font_size: float = 10.0):
    region = RegionAnnotation(
        "r", CoordinateSpan(None, start, end), label=label, mark="highlight", style=RegionAnnotationStyle(label_font_size=font_size)
    )
    return _six_kb_drawing(region, features)


@pytest.mark.parametrize(
    "build",
    [
        *(pytest.param(lambda name=name: _region_case(name)[0], id=name) for name in _REGION_CASES),
        pytest.param(lambda: _six_kb(2900, 3200, "A long label for a short region", ((2905, 2925, "tRNA-Leu"),)), id="wider-than-region"),
        pytest.param(lambda: _six_kb(1, 300, "Mitochondrial control region", ((190, 210, "tRNA-Leu"),)), id="six-kb-left-end"),
        pytest.param(lambda: _six_kb(5701, 6000, "Mitochondrial control region", ((5790, 5810, "tRNA-Leu"),)), id="hang-past-end"),
        pytest.param(lambda: _six_kb(1, 450, "Mitochondrial control region", ((320, 340, "tRNA-Leu"),)), id="hang-past-start"),
        pytest.param(
            lambda: _six_kb(1, 900, "Mitochondrial control region", ((440, 460, "tRNA-Leu"), (650, 680, "tRNA-Ser")), 24.0),
            id="hang-past-start-24pt",
        ),
        *(
            pytest.param(
                lambda layout=layout: _leader_zone_drawing(
                    feature_names=("hypothetical protein", "ribosomal protein S7", "tRNA-Leu"), track_layout=layout
                ),
                id=f"leader-zone-{layout}",
            )
            for layout in ("above", "below")
        ),
        *(
            pytest.param(lambda args=args: _row_drawing(*args), id="next-record-" + "-".join(map(str, args)))
            for args in [(layout, separate, both) for layout in ("above", "middle") for separate in (False, True) for both in (False, True)]
        ),
    ],
)
def test_a_region_label_over_a_feature_label_or_its_underline_is_counted(build) -> None:
    """A Linear feature label's underline belongs to its letters for the region labels: a region label is
    placed off it, its backing may not cover it (only leader lines may be behind a backing), and a region
    label still drawn over letters or an underline counts as a region label overlap (the fit warns)."""

    drawing = build()
    crossing = {name for name, _feature in _region_label_crossings(drawing.tostring())}
    counted = sum(record.fit.region_overlaps for record in drawing._gbdraw_linear_label_fit.records)

    assert len(crossing) <= counted


def test_a_region_label_keeps_off_a_feature_label_box() -> None:
    """OV-1357: at 24 px a feature label's box reaches 0.18 em (4.32 px) past its letters, beyond the 3 px a
    region label keeps from them. The box belongs to what the label draws, so the "Control region" label,
    drawn behind the record, keeps off it as off the letters, and nothing is left to count."""

    drawing = _six_kb(200, 900, "Control region", ((100, 120, "tRNA-Leu"), (300, 330, "tRNA-Ser")), 24.0)
    svg = drawing.tostring()

    assert [element for element in ElementTree.fromstring(svg).iter() if element.tag.endswith("rect") and element.attrib.get("data-label-feature-id")]
    assert _region_label_crossings(svg) == []
    assert [record.fit.region_overlaps for record in drawing._gbdraw_linear_label_fit.records] in ([], [0])


def _label_candidates(svg: str) -> dict[str, str]:
    """Each region label's drawn place: ``inside`` when its letters lie within its own mark's
    rectangle, else ``normal``."""

    root = ElementTree.fromstring(svg)
    found = {}
    for group in root.iter():
        label = group.attrib.get("data-gbdraw-annotation-label")
        texts = [child for child in group if child.tag.endswith("text")]
        if not label or not texts:
            continue
        y = float(texts[0].attrib["y"])
        rects = [child for child in group if child.tag.endswith("rect")]
        inside = any(float(rect.attrib["y"]) <= y <= float(rect.attrib["y"]) + float(rect.attrib["height"]) for rect in rects)
        found[label] = "inside" if inside else "normal"
    return found


@pytest.mark.parametrize("stranded", [True, False], ids=["separated", "shared"])
@pytest.mark.parametrize("track_layout", ["middle", "above", "below"])
@pytest.mark.parametrize("mark", ["highlight", "band"])
def test_a_label_box_is_the_rectangle_its_mark_draws(
    monkeypatch: pytest.MonkeyPatch, mark: str, track_layout: str, stranded: bool
) -> None:
    """The box a label may sit in (LP-D75) is its band's or highlight's drawn rectangle, also where a region
    with a strand is drawn in its strand's lane of the feature track it covers (PD-OI-117)."""

    from gbdraw.diagrams.linear import annotation_labels

    record = SeqRecord(Seq("ACGT" * 2500), id="rec1", name="rec1")
    record.features = [
        SeqFeature(FeatureLocation(300, 1500, strand=1), type="CDS"),
        SeqFeature(FeatureLocation(5000, 6200, strand=-1), type="CDS"),
    ]
    style = RegionAnnotationStyle(fill="#c8607e", stroke="#c8607e", label_font_size=10.0)
    rows = (
        RegionAnnotation("p", CoordinateSpan(None, 401, 1400), label="plus hit", mark=mark, style=style, strand="+"),
        RegionAnnotation("m", CoordinateSpan(None, 5101, 6100), label="minus hit", mark=mark, style=style, strand="-"),
        RegionAnnotation("n", CoordinateSpan(None, 8000, 9000), label="no strand", mark=mark, style=style),
    )
    boxes: dict[str, tuple] = {}
    labels_of = annotation_labels.linear_annotation_labels

    def recorded(*args, **kwargs):
        labels = labels_of(*args, **kwargs)
        boxes.update({label.annotation_id: label.boxes for label in labels})
        return labels

    monkeypatch.setattr(annotation_labels, "linear_annotation_labels", recorded)
    drawing = build_linear_diagram([record], options=LinearDiagramOptions(
        annotations=AnnotationOptions(sets=(AnnotationSet("hits", rows),)),
        config_overrides={"canvas.strandedness": stranded, "canvas.linear.track_layout": track_layout},
        tracks=LinearTrackOptions(linear_track_slots=(
            "features:features",
            "hits:annotations@side=overlay,set_id=hits,anchor_slot=features,cover_anchor=true,z=5",
        )),
    ))
    root = ElementTree.fromstring(drawing.tostring())
    drawn = {}
    for group in root.iter():
        annotation_id = group.attrib.get("data-gbdraw-annotation-id")
        if annotation_id in {"p", "m", "n"}:
            rect = next(child for child in group if child.tag.endswith("rect"))
            x, y, width, height = (float(rect.attrib[key]) for key in ("x", "y", "width", "height"))
            drawn[annotation_id] = (x, y, x + width, y + height)

    assert set(drawn) == {"p", "m", "n"}
    for annotation_id, rect in drawn.items():
        assert [(box.min_x, box.min_y, box.max_x, box.max_y) for box in boxes[annotation_id]] == [
            pytest.approx(rect, abs=1e-3)
        ], annotation_id
    if stranded:  # The strands' lanes lie apart, so the boxes do too.
        assert drawn["p"][3] <= drawn["m"][1] or drawn["m"][3] <= drawn["p"][1]


@pytest.mark.parametrize("track_layout", ["middle", "below"])
@pytest.mark.parametrize("slots", ["auto", "cover"])
@pytest.mark.parametrize("strands", [(None, None), ("+", "-")], ids=["no-strand", "both-strands"])
@pytest.mark.parametrize("mark", ["highlight", "band"])
def test_labels_of_two_marks_at_one_span_are_drawn_apart_by_their_marks(
    mark: str, strands: tuple[str | None, str | None], slots: str, track_layout: str
) -> None:
    """Two labelled highlights (or bands) over one span of one track, as Sequence search hits on both strands
    give: their labels' normal places coincide (a highlight track packs every mark into one lane, a cover
    overlay puts every label at the slot's edge). Both labels are drawn, their letters do not meet, each stands
    over its own mark, and the figure does not warn."""

    import warnings

    record = SeqIO.read(Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk", "genbank")
    style = RegionAnnotationStyle(fill="#c8607e", stroke="#c8607e", label_font_size=12.0)
    plus, minus = strands
    rows = (
        RegionAnnotation("nd2", CoordinateSpan(None, 4470, 5511), label="hit ND2", mark=mark, style=style, strand=plus),
        RegionAnnotation(
            "anti", CoordinateSpan(None, 4470, 5511), label="antisense hit", mark=mark, style=style, strand=minus
        ),
        RegionAnnotation("nd6", CoordinateSpan(None, 14149, 14673), label="hit ND6", mark=mark, style=style, strand=minus),
    )
    tracks = (
        LinearTrackOptions(linear_track_slots=(
            "features:features",
            "hits:annotations@side=overlay,set_id=Search 1,anchor_slot=features,cover_anchor=true,z=5",
        ))
        if slots == "cover"
        else None
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        drawing = build_linear_diagram([record], options=LinearDiagramOptions(
            annotations=AnnotationOptions(sets=(AnnotationSet("Search 1", rows, keep_highlight_overlay=slots == "auto"),)),
            config_overrides={
                "canvas.strandedness": True, "canvas.linear.track_layout": track_layout, "labels.linear.scope": "all",
            },
            **({"tracks": tracks} if tracks is not None else {}),
        ))
    labels = _region_labels_with_their_marks(drawing)

    assert {"nd2", "anti"} <= set(labels)
    first, second = labels["nd2"][0], labels["anti"][0]
    assert first[2] <= second[0] or second[2] <= first[0] or first[3] <= second[1] or second[3] <= first[1], (
        first, second
    )
    for annotation_id in ("nd2", "anti"):
        (left, _top, right, _bottom), spans = labels[annotation_id]
        assert any(left < end and right > start for start, end in spans), annotation_id
    assert [str(item.message) for item in caught if "region label" in str(item.message)] == []


def _region_labels_with_their_marks(drawing) -> dict[str, tuple[tuple[float, float, float, float], list[tuple[float, float]]]]:
    """Each drawn region label by its annotation id: its letters' ink box and the x ranges of its own mark's
    rectangles, in canvas units; a label drawn in front of the record names its mark's group
    (``data-gbdraw-region-label-for``)."""

    root = ElementTree.fromstring(drawing.tostring())
    parents = {child: parent for parent in root.iter() for child in parent}
    marks = {group.attrib["id"]: group for group in root.iter() if group.attrib.get("data-gbdraw-annotation-id")}
    found = {}
    for group in root.iter():
        mark = marks.get(group.attrib.get("data-gbdraw-region-label-for", group.attrib.get("id", "")))
        texts = [child for child in group if child.tag.endswith("text")]
        if mark is None or not texts:
            continue
        dx, _dy = _translation(mark, parents)
        spans = [
            (dx + float(rect.attrib["x"]), dx + float(rect.attrib["x"]) + float(rect.attrib["width"]))
            for rect in mark
            if rect.tag.endswith("rect")
        ]
        found[mark.attrib["data-gbdraw-annotation-id"]] = (_text_ink_box(texts[0], parents), spans)
    return found


# The OV-1155 matrix drew these region labels at 10 px (their size before they took the feature label size).
_HMMTDNA_REGIONS = (
    "set_id\tid\tmark\tstart\tend\tlabel\tfill\tfill_opacity\tstroke\tstroke_width\tlegend_label\tlabel_font_size\n"
    "regions\trrna\t{mark}\t648\t3229\trRNA genes\t#7b68b5\t0.2\t#7b68b5\t0.6\trRNA genes\t10\n"
    "regions\tcontrol\t{mark}\t16024\t16569\tControl region\t#d98e04\t0.25\t#d98e04\t0.6\tControl region\t10\n"
)


@pytest.mark.parametrize(
    ("mark", "extra", "conflict"),
    [
        ("highlight", ["--gc", "--track_layout", "above"], True),
        ("highlight", ["--gc", "--track_layout", "below"], False),
        ("bracket", ["--gc", "--track_layout", "below"], False),
        ("highlight", ["--linear_track_slot", "features:features@side=overlay",
                       "--linear_track_slot", "gc:dinucleotide_content@side=below",
                       "--linear_track_slot",
                       "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,to_slot=gc,layer=foreground,z=5",
                       "--linear_track_axis_index", "0"], False),
    ],
)
def test_linear_region_label_candidates_change_nothing_without_a_conflict(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, mark: str, extra: list[str], conflict: bool
) -> None:
    """PD-OI-097 Must preserve: where the normal one-line place is clear, the figure is byte-identical
    to the one placed without the other candidates (the OV-1155 matrix: HmmtDNA cases). Highlighted above the GC
    track, the normal place puts the "Control region" letters under the white casing of a feature label's
    underline, a conflict: there the candidates clear it."""

    from gbdraw import cli
    from gbdraw.diagrams.linear import annotation_labels

    table = tmp_path / "regions.tsv"
    table.write_text(_HMMTDNA_REGIONS.format(mark=mark))
    gbk = str(Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk")

    def render(name: str) -> bytes:
        output = tmp_path / name
        monkeypatch.setattr(sys, "argv", [
            "gbdraw", "linear", "--gbk", gbk, "--annotation_table", str(table), "--separate_strands", "--show_labels",
            "all", "--legend", "right", *extra, "-o", str(output), "-f", "svg",
        ])
        cli.main()
        return output.with_suffix(".svg").read_bytes()

    drawn = render("candidates")
    place = annotation_labels._place_along_span

    def normal_only(label, *, origin_y, obstacles, gap, **_rest):
        return label.moved_to(place(label, origin_y, obstacles, gap))

    monkeypatch.setattr(annotation_labels, "_choose_candidate", normal_only)
    monkeypatch.setattr(annotation_labels, "_make_way", lambda *args, **kwargs: None)
    normal = render("normal")
    if conflict:
        assert [name for name, _feature in _region_label_crossings(normal.decode())] == ["Control region"]
        assert _region_label_crossings(drawn.decode()) == []
    else:
        assert drawn == normal



def _six_kb_label_and_name(region: RegionAnnotation, features: tuple[tuple[int, int, str], ...]):
    drawing = _six_kb_drawing(region, features)
    (label,) = _span_label_marks(drawing)
    root = ElementTree.fromstring(drawing.tostring())
    parents = {child: parent for parent in root.iter() for child in parent}
    name = _text_ink_box(next(text for text in root.iter() if text.tag.endswith("text") and text.text == "rec1"), parents)
    record = drawing._gbdraw_track_slot_geometry["records"][0]
    bar = (float(record["axisXpx"]), float(record["axisXpx"]) + float(record["sequenceWidthPx"]))
    view_x, _view_y, view_width, _view_height = (float(value) for value in root.attrib["viewBox"].split())
    return label, name, bar, (view_x, view_x + view_width), drawing


@pytest.mark.parametrize(
    ("start", "end", "features", "past", "font_size"),
    [
        # The leader of a tRNA crosses the label's default place; the nearest clear place puts its
        # letters about 58 px past the bar end.
        pytest.param(5701, 6000, ((5790, 5810, "tRNA-Leu"),), "end", 10.0, id="bar-end"),
        # Next to the record name: the letters hang before the bar start, clear of the name.
        pytest.param(1, 450, ((320, 340, "tRNA-Leu"),), "start", 10.0, id="bar-start"),
        # At the 24 px feature label size the letters begin left of the record name (OV-1185 review LOW-1),
        # so only the figure's left edge, not the name, decides whether they fit.
        pytest.param(1, 900, ((440, 460, "tRNA-Leu"), (650, 680, "tRNA-Ser")), "start", 24.0, id="bar-start-left-of-name"),
    ],
)
def test_linear_moved_label_may_hang_past_the_bar_end(
    start: int, end: int, features: tuple[tuple[int, int, str], ...], past: str, font_size: float
) -> None:
    region = RegionAnnotation(
        "control",
        CoordinateSpan(None, start, end),
        label="Mitochondrial control region",
        mark="highlight",
        style=RegionAnnotationStyle(label_font_size=font_size),
    )
    label, name, (bar_start, bar_end), (view_left, view_right), drawing = _six_kb_label_and_name(region, features)
    left, top, right, bottom = label["ink"]
    centre = 0.5 * (left + right)

    # Owner decision on OV-1157: the letters may hang past either bar end (only the record name and
    # definition text stop them), the centre stays over the region, and the figure grows to hold them.
    assert not _leaders_through(label)
    assert (right > bar_end) if past == "end" else (left < bar_start)
    assert label["span"][0] <= centre <= label["span"][1]
    # 0.5 px: the measured name box starts about 0.34 px above the label's ink bottom (an offset of the measurement).
    assert right <= name[0] or left >= name[2] + 3.0 or bottom <= name[1] + 0.5 or top >= name[3]
    assert view_left <= left and right <= view_right
    assert font_size < 20.0 or left < name[0]
    # The PNG holds them too: no painted pixel in its first or last column.
    cairosvg = pytest.importorskip("cairosvg")
    from io import BytesIO

    from PIL import Image

    image = Image.open(BytesIO(cairosvg.svg2png(bytestring=drawing.tostring().encode()))).convert("RGBA")
    alpha = image.getchannel("A")
    for column in (0, image.width - 1):
        assert alpha.crop((column, 0, column + 1, image.height)).getextrema()[1] == 0


def _row_drawing(track_layout: str, separate_strands: bool, regions_of_b: bool):
    """Two 6 kb records side by side in one row: a region at the right end of the first, whose label's default
    place lies within the label gap of a tRNA leader, and labelled features at the left end of the second."""

    def record(name: str, features: tuple[tuple[int, int, str, int], ...]) -> SeqRecord:
        item = SeqRecord(Seq("ACGT" * 1500), id=name, name=name, annotations={"topology": "linear"})
        item.features = [
            SeqFeature(FeatureLocation(start - 1, end, strand=strand), type="CDS", qualifiers={"product": [product]})
            for start, end, product, strand in features
        ]
        return item

    first = record("recA2", ((5540, 5560, "tRNA-Leu", 1), (3000, 3300, "photosystem II protein D1", -1)))
    second = record(
        "recB",
        (
            (20, 60, "ribosomal protein S7", 1),
            (80, 120, "maturase K", -1),
            (200, 230, "tRNA-Gly", 1),
            (3000, 3300, "ATP synthase subunit", 1),
        ),
    )
    regions = [RegionAnnotation("a", CoordinateSpan(parse_record_selector("#1"), 5101, 6000), label="Mitochondrial control region", mark="highlight", style=_SCENARIO_LABEL_STYLE)]
    if regions_of_b:
        regions.append(
            RegionAnnotation("b", CoordinateSpan(parse_record_selector("#2"), 1, 400), label="Left end region of B", mark="highlight", style=_SCENARIO_LABEL_STYLE)
        )
    return _product_drawing(
        [first, second],
        {"labels.linear.scope": "all", "canvas.linear.track_layout": track_layout, "canvas.strandedness": separate_strands},
        tuple(regions),
        LinearMultiRecordOptions(multi_record_positions=("#1@1", "#2@1")),
    )


def _boxes_overlap(a: tuple[float, float, float, float], b: tuple[float, float, float, float]) -> bool:
    return a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]


@pytest.mark.parametrize("regions_of_b", [True, False], ids=["both-regions", "first-region"])
@pytest.mark.parametrize(
    ("track_layout", "separate_strands"),
    [("above", False), ("middle", False), ("above", True), ("middle", True)],
    ids=["above", "middle", "above-separate", "middle-separate"],
)
def test_linear_moved_label_keeps_off_the_next_record_in_its_row(
    track_layout: str, separate_strands: bool, regions_of_b: bool
) -> None:
    drawing = _row_drawing(track_layout, separate_strands, regions_of_b)
    labels = _span_label_marks(drawing)
    (moved,) = (label for label in labels if label["text"] == "Mitochondrial control region")
    records = {record["recordId"]: record for record in drawing._gbdraw_track_slot_geometry["records"]}
    second = records["recB"]
    left, top, right, bottom = moved["ink"]

    # OV-1172 (LP-D42 with LP-D69): past its bar end the label may hang into empty space only. The other record
    # in the row (its bar, its feature labels and leaders, its region label) is an obstacle too.
    others = [ink for _text, ink in moved["feature_inks"]] + [
        label["ink"] for label in labels if label is not moved
    ]
    assert not any(_boxes_overlap(moved["ink"], ink) for ink in others)
    assert not [
        leader
        for leader in moved["leaders"]
        if min(leader[0], leader[2]) < right and max(leader[0], leader[2]) > left
        and min(leader[1], leader[3]) < bottom and max(leader[1], leader[3]) > top
    ]
    assert right <= float(second["axisXpx"])


def test_a_feature_label_moved_for_a_region_label_keeps_off_the_row_neighbours_labels_as_counted() -> None:
    """LP-D82 with OV-1188: a region label at the right end of record A meets A's tRNA-Pro label. Record B,
    in the same row, is dragged 300 px right (a stored translation), so where it is drawn, the row above
    tRNA-Pro is clear; where the label fit counts it (B's frame in the row as solved), B's first label
    hangs left into that row. The move is checked as the fit counts it, so it is not made and the figure
    is drawn, with the region label's overlap warned about, as before the row count (review N1). Record A
    is the second record, drawn last, so its labels keep the rows they have alone and record B's labels
    stack around them (OV-2892)."""

    import warnings

    from gbdraw.api.options import LinearRecordTranslation
    from gbdraw.diagrams.linear.assemble import stable_record_keys

    def record(name: str, features: tuple[tuple[int, int, str], ...]) -> SeqRecord:
        item = SeqRecord(Seq("ACGT" * 1500), id=name, name=name, description=name, annotations={"topology": "linear"})
        item.features = [
            SeqFeature(FeatureLocation(start - 1, end, strand=1), type="CDS", qualifiers={"product": [product]})
            for start, end, product in features
        ]
        return item

    records = [
        record("recB", (
            (1, 40, "a very long hanging product label"),
            (41, 80, "another very long hanging label"),
            (81, 120, "yet another long hanging label"),
        )),
        record("recA", (
            (5830, 5850, "tRNA-Leu"),
            (5560, 5580, "tRNA-Pro"),
            (3000, 3020, "first middle protein"),
            (3030, 3050, "second middle protein"),
            (3060, 3080, "third middle protein"),
        )),
    ]
    style = RegionAnnotationStyle(**{**_REGION_STYLE.__dict__, "label_font_size": 20.0})
    region = RegionAnnotation(
        "r0", CoordinateSpan(parse_record_selector("recA"), 5501, 6000),
        label="Mitochondrial control region", mark="highlight", style=style,
    )
    options = LinearDiagramOptions(
        config_overrides={"labels.linear.scope": "all", "canvas.linear.track_layout": "above"},
        annotations=AnnotationOptions(sets=(AnnotationSet("regions", (region,)),)),
    )
    layout = LinearMultiRecordOptions(
        record_gap_px=5.0,
        multi_record_positions=("#2@1", "#1@1"),
        record_translations=(LinearRecordTranslation(str(stable_record_keys(records)[0]), 300.0, 0.0),),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        drawing = build_linear_diagram(records, options=options, layout=layout)

    label_fit = drawing._gbdraw_linear_label_fit
    assert [(record.record_id, record.label_kind) for record in label_fit.records] == [("recA", "linear_region")]


@pytest.mark.parametrize(
    ("x", "segment", "hanging", "placed"),
    [
        # A feature label hangs past the bar start over the label's default letters (-10 to 30): the
        # label moves to the nearest clear place (x = 15), its letters past the bar start.
        pytest.param(10.0, (0.0, 60.0), (-40.0, -8.0), 15.0, id="bar-start"),
        # The same at the bar end (1000): the nearest clear place is x = 985.
        pytest.param(990.0, (940.0, 1000.0), (1008.0, 1040.0), 985.0, id="bar-end"),
    ],
)
def test_linear_moved_label_letters_may_pass_the_bar_end(
    x: float, segment: tuple[float, float], hanging: tuple[float, float], placed: float
) -> None:
    from gbdraw.diagrams.linear.annotation_labels import LabelObstacle, _place_along_span
    from gbdraw.layout.spatial import Aabb
    from gbdraw.render.drawers.linear.annotations import LinearAnnotationLabel

    label = LinearAnnotationLabel("a", "Label", x, 0.0, "middle", 10.0, "#000", Aabb(x - 20, -4, x + 20, 4), (segment,), 8.0)
    feature_label = Aabb(hanging[0], -6.0, hanging[1], 6.0)

    moved = label.moved_to(_place_along_span(label, 0.0, [LabelObstacle(feature_label, (0, "feature", 0))], 3.0))
    # Moved off the feature label with no stop at the bar end (Owner decision on OV-1157).
    assert moved.x == pytest.approx(placed)
    assert (moved.ink.min_x, moved.ink.max_x) == pytest.approx((-5.0, 35.0) if x < 500 else (965.0, 1005.0))
    assert moved.ink.min_x >= feature_label.max_x + 3.0 or moved.ink.max_x <= feature_label.min_x - 3.0


def test_a_negative_label_spacing_lets_a_region_label_come_that_far_into_what_it_keeps_clear_of() -> None:
    """``labels.spacing.linear`` below 0 means for a region label what it means for feature label rows, which it
    pitches closer than their labels' height so that they overlap that much: the label may come that far into what
    it keeps clear of. Here "Rx" sits inside its highlight, clear of the tRNA-Leu leader; each step of the spacing
    below 0 takes its letters that far further toward the box edge and the leader, and the figure is drawn with
    no warning. Before, any spacing below 0 stopped the region label placement with a ``ValueError``."""

    from gbdraw.api.diagram import label_fit_report

    def letters(spacing: float) -> tuple[float, float, float, float]:
        drawing, messages = _region_case("inside_at_negative_spacing", {"labels.spacing.linear": spacing}, style=RegionAnnotationStyle())
        assert messages == [] and label_fit_report(drawing) is None
        return _region_labels_with_their_marks(drawing)["r0"][0]

    left, top, right, bottom = letters(0.0)
    for spacing in (-0.5, -1.0):
        assert letters(spacing) == pytest.approx((left - spacing, top + spacing, right - spacing, bottom + spacing), abs=1e-6)


@pytest.mark.parametrize("gap", [-8.0, -4.0, -2.0, 0.0, 3.0])
def test_linear_label_search_finds_no_conflict_where_a_negative_gap_leaves_none(gap: float) -> None:
    """With a gap below 0, a narrow label beside a thin, tall leader is clear where ``Aabb.intersects`` with that
    clearance says so, and stays at its own x there. The anchor x that would bring it within the gap is empty once
    the gap is more negative than the two boxes are wide; before, that empty range counted as a conflict closed
    before it opened, a count below 0, and the label moved off its own x to that place."""

    from gbdraw.diagrams.linear.annotation_labels import LabelObstacle, _place_along_span
    from gbdraw.layout.spatial import Aabb
    from gbdraw.render.drawers.linear.annotations import LinearAnnotationLabel

    x = 500.0
    label = LinearAnnotationLabel("a", "1", x, 0.0, "middle", 10.0, "#000", Aabb(x - 2, -4, x + 2, 4), ((x - 10, x + 10),), 8.0)
    leader = Aabb(x + 3, -20.0, x + 4, 20.0)
    placed = label.moved_to(_place_along_span(label, 0.0, [LabelObstacle(leader, (0, "feature", 0), leader=True)], gap))
    if label.ink.intersects(leader, gap):
        assert not placed.ink.intersects(leader, gap)
    else:
        assert placed.x == pytest.approx(x)


def test_linear_label_search_matches_a_full_scan() -> None:
    """The sorted sweep gives the place a scan of every candidate gives (review 1170 F6)."""

    import random

    from gbdraw.diagrams.linear.annotation_labels import LabelObstacle, _place_along_span
    from gbdraw.layout.spatial import Aabb
    from gbdraw.render.drawers.linear.annotations import LinearAnnotationLabel

    generator = random.Random(1170)
    for _ in range(200):
        segments = tuple(
            sorted(
                (start, start + generator.uniform(5.0, 120.0))
                for start in (generator.uniform(0.0, 900.0) for _ in range(generator.randint(1, 3)))
            )
        )
        x = generator.uniform(segments[0][0], segments[0][1])
        label = LinearAnnotationLabel("a", "Label", x, 0.0, "middle", 10.0, "#000", Aabb(x - 20, -4, x + 20, 4), segments, 8.0)
        obstacles = [
            Aabb(left, generator.uniform(-12, 2), left + generator.uniform(0.0, 40.0), generator.uniform(3, 12))
            for left in (generator.uniform(-50.0, 1000.0) for _ in range(generator.randint(0, 40)))
        ]
        gap = 3.0
        blocked = [
            (box.min_x - gap - 20, box.max_x + gap + 20)
            for box in obstacles
            if box.min_y < 4 + gap and box.max_y > -4 - gap
        ]

        def conflicts(value: float) -> int:
            return sum(1 for start, end in blocked if start < value < end)

        if conflicts(x) == 0:
            expected = x
        else:
            candidates = {x}
            for low, high in segments:
                candidates |= {low, high, *(v for interval in blocked for v in interval if low <= v <= high)}
            expected = min(sorted(candidates), key=lambda value: (conflicts(value), abs(value - x)))
        owned = [LabelObstacle(box, (0, "feature", index)) for index, box in enumerate(obstacles)]
        assert _place_along_span(label, 0.0, owned, gap) == pytest.approx(expected, abs=1e-9)


def test_linear_annotation_to_slot_uses_the_bands_each_record_has() -> None:
    depth = pd.DataFrame(
        {
            "reference_name": ["rec1"] * 2400,
            "position": list(range(1, 2401)),
            "depth": [20.0] * 2400,
        }
    )
    drawing = _build_linear_span(
        "features:features@side=overlay",
        "depth:depth@side=below,track_index=0",
        "gc:dinucleotide_content@side=below",
        _span_slot("anchor_slot=features,to_slot=depth,layer=underlay,z=-1"),
        record_count=2,
        depth_track_tables=[[depth], [None]],
        depth_window=100,
        depth_step=100,
        layout=LinearMultiRecordOptions(multi_record_positions=("#1@1", "#2@2")),
    )

    with_depth = _linear_bands(drawing, 0)
    without_depth = _linear_bands(drawing, 1)
    assert with_depth["drawn"] == pytest.approx((with_depth["features"][0], with_depth["depth"][1]))
    # A Depth slot without data for a record has no band there: the span keeps to the other slot.
    assert without_depth["depth"] is None
    assert without_depth["drawn"] == pytest.approx(without_depth["features"])


def test_linear_annotation_clip_policy_creates_clip_path() -> None:
    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    annotations = (
        RegionAnnotation("one", CoordinateSpan(None, 100, 300), lane=0),
        RegionAnnotation("two", CoordinateSpan(None, 400, 600), lane=1),
    )
    drawing = build_linear_diagram(
        [record],
        options=LinearDiagramOptions(
            annotations=AnnotationOptions(
                sets=(AnnotationSet("regions", annotations),)
            ),
            tracks=LinearTrackOptions(
                linear_track_slots=(
                    "regions:annotations@set_id=regions,h=8px,overflow=clip",
                ),
                linear_track_axis_index=1,
            ),
        ),
    )
    svg = drawing.tostring()
    assert 'data-gbdraw-annotation-clipped="true"' in svg
    root = ElementTree.fromstring(svg)
    clipped_group = next(
        element
        for element in root.iter()
        if element.attrib.get("data-gbdraw-annotation-clipped") == "true"
    )
    clip_reference = clipped_group.attrib["clip-path"]
    assert clip_reference.startswith("url(#annotation_clip_")
    clip_id = clip_reference.removeprefix("url(#").removesuffix(")")
    assert any(element.attrib.get("id") == clip_id for element in root.iter())


def test_annotation_hatch_is_used_in_shared_legend_preview() -> None:
    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    annotation = RegionAnnotation(
        "region",
        CoordinateSpan(None, 100, 300),
        mark="band",
        legend_label="Reviewed region",
        style=RegionAnnotationStyle(hatch=HatchStyle(cross=True)),
    )
    drawing = build_linear_diagram(
        [record],
        options=LinearDiagramOptions(
            annotations=AnnotationOptions(
                sets=(AnnotationSet("regions", (annotation,)),)
            )
        ),
    )
    svg = drawing.tostring()
    assert 'data-legend-key="Reviewed region"' in svg
    assert 'fill="url(#gbdraw-hatch-' in svg


@pytest.mark.linear
def test_multi_record_annotation_lanes_use_final_sequence_width() -> None:
    records = [
        SeqRecord(Seq("A" * 1000), id="r1", name="r1"),
        SeqRecord(Seq("A" * 1000), id="r2", name="r2"),
    ]
    annotations = AnnotationOptions(
        sets=(
            AnnotationSet(
                "regions",
                (
                    RegionAnnotation(
                        "left",
                        CoordinateSpan(parse_record_selector("#1"), 100, 140),
                        label="Extremely long annotation label at final record width",
                    ),
                    RegionAnnotation(
                        "right",
                        CoordinateSpan(parse_record_selector("#1"), 300, 340),
                        label="Extremely long annotation label at final record width",
                    ),
                ),
            ),
        )
    )

    drawing = assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            cfg=apply_config_overrides(
                None,
                {
                    "labels.linear.scope": "none",
                    "canvas.show_gc": False,
                    "canvas.show_skew": False,
                },
            ),
            annotation_options=annotations,
            legend="none",
        ),
        layout=LinearMultiRecordOptions(
            multi_record_positions=("#1@1", "#2@1"),
        ),
    )
    slots = {
        slot["slotId"]: slot
        for slot in drawing._gbdraw_track_slot_geometry["records"][0]["slots"]
    }

    # Two lanes (35 px), and room between them for the right label, which stands above lane 1 over the left
    # region's mark in lane 0 (PD-OI-119): its letters, its label offset on each side of them, and how far each of
    # the two brackets paints past its lane (the drawer's measure, as the packer reads it) at the lanes' drawn width.
    from gbdraw.annotations import AnnotationTrackParams, ResolvedRegionAnnotation
    from gbdraw.annotations.layout import lane_width_px
    from gbdraw.render.drawers.annotation_marks import label_ink_offsets
    from gbdraw.render.drawers.linear.annotations import linear_annotation_mark_past_lane

    root = ElementTree.fromstring(drawing.tostring())
    (text,) = (
        element
        for group in root.iter("{http://www.w3.org/2000/svg}g")
        if group.get("data-gbdraw-annotation-id") == "right"
        for element in group.iter("{http://www.w3.org/2000/svg}text")
    )
    _left, _right, top, bottom = label_ink_offsets(
        (("".join(text.itertext()), "normal"),), text.get("font-family", ""), float(text.get("font-size", "nan")), "middle"
    )
    style = RegionAnnotationStyle()
    bracket = ResolvedRegionAnnotation(
        id="left", set_id="regions", record_index=0, segments=((100, 140),), midpoint_bp=120.0, span_bp=40,
        label="", mark="bracket", lane=0, style=style,
    )
    width = lane_width_px(35.0, padding_px=AnnotationTrackParams(set_id="regions").padding_px, room_px=0.0, lane_count=2)
    paint = linear_annotation_mark_past_lane(bracket, style, width)
    assert slots["annotations_1"]["heightPx"] == pytest.approx(
        35.0 + bottom - top + 2.0 * style.label_offset + 2.0 * paint
    )


@pytest.mark.linear
def test_linear_region_set_without_a_stack_tags_its_slot_as_the_written_stack_does() -> None:
    """The automatic Annotations row of a region set is tagged and named as the same stack written out (OV-3012)."""

    record = SeqRecord(Seq("A" * 1000), id="r1", name="r1")
    record.features = [SeqFeature(FeatureLocation(120, 250, strand=1), type="CDS")]
    annotations = AnnotationOptions(
        sets=(AnnotationSet("regions", (RegionAnnotation("region", CoordinateSpan(None, 100, 300), label="Region"),)),)
    )
    cfg = apply_config_overrides(None, {"labels.linear.scope": "none"})

    def draw(slots: list[LinearTrackSlot] | None) -> str:
        return assemble_linear_diagram_from_records(
            [record],
            LinearAssemblyInputs(cfg=cfg, legend="none", annotation_options=annotations, linear_track_slots=slots),
        ).tostring()

    default_svg = draw(None)
    explicit_svg = draw(
        [
            LinearTrackSlot(
                id="annotations_1", renderer="annotations", side="above", params={"set_id": "regions", "marks": ("band",)}
            ),
            LinearTrackSlot(id="features", renderer="features", side="overlay"),
            LinearTrackSlot(id="gc_content", renderer="dinucleotide_content", side="below", params={"nt": "GC"}),
            LinearTrackSlot(id="gc_skew", renderer="dinucleotide_skew", side="below", params={"nt": "GC"}),
        ]
    )

    def slot_groups(svg: str) -> list[tuple[str, str, str]]:
        return [
            (element.attrib["data-gbdraw-slot-id"], element.attrib["data-gbdraw-slot-renderer"], element.attrib["id"])
            for element in ElementTree.fromstring(svg).iter()
            if "data-gbdraw-slot-id" in element.attrib
        ]

    # The automatic row fits its height to its marks, so only the tags and ids are compared.
    assert [slot_id for slot_id, _renderer, _id in slot_groups(default_svg)] == [
        "annotations_1",
        "features",
        "gc_content",
        "gc_skew",
    ]
    assert slot_groups(default_svg) == slot_groups(explicit_svg)


# OV-3078, OV-3219 (Owner D-65, C1): a region overlay that spans nothing (no cover_anchor, no to_slot) anchored to a
# features slot keeps its labels off that slot's glyphs. The lambda phage repro: seven 20 px labels on line marks.
_OVERLAY_REGIONS_TSV = """set_id\tid\tmark\tstart\tend\tlabel\tlabel_orientation\tlabel_font_size
regions\thead\tline\t1\t9500\tHead genes\thorizontal\t20
regions\ttail\tline\t9600\t19000\tTail genes\thorizontal\t20
regions\tb2\tline\t22000\t27000\tb2 region\thorizontal\t20
regions\tint\tline\t27500\t29500\tIntegration\thorizontal\t20
regions\tearly\tline\t33000\t38000\tEarly left\thorizontal\t20
regions\trepl\tline\t38500\t40500\tReplication\thorizontal\t20
regions\tlysis\tline\t44000\t46500\tLysis\thorizontal\t20
"""

# Each layout: the features slot, the overlay's own params, and where its labels stand: "above" or "below" their
# marks, or "beyond" the feature lanes on that side.
_OVERLAY_LAYOUTS = {
    # Labels on the glyphs on dev: the marks lie between the axis and the lanes below it ...
    "below-foreground": ("features:features@side=below", "layer=foreground,z=1", "above"),
    # ... or on the lanes of features drawn on the axis (the default middle layout), where they stand below the
    # lanes on either layer, as a covering overlay's do there (OV-3223) ...
    "middle-foreground": ("features:features@side=overlay", "layer=foreground,z=1", "beyond below"),
    "middle-underlay": ("features:features@side=overlay", "layer=underlay,z=-1", "beyond below"),
    # ... or between the lanes above the axis and the axis, hidden under the glyphs (OV-3219).
    "above-underlay": ("features:features@side=above,z=1", "layer=underlay,z=0", "below"),
    # Already off the glyphs on dev: unchanged.
    "below-underlay": ("features:features@side=below,z=1", "layer=underlay,z=0", "above"),
    "above-foreground": ("features:features@side=above", "layer=foreground,z=1", "below"),
    "cover-foreground": ("features:features@side=below", "layer=foreground,z=1,cover_anchor=true", "beyond below"),
    "cover-underlay": ("features:features@side=below,z=1", "layer=underlay,z=0,cover_anchor=true", "beyond above"),
    # A covering overlay on lanes drawn on the axis stands its labels below them on either layer (OV-3223): an
    # underlay one, such as the automatic row of labelled highlights, no longer above them.
    "middle-cover-foreground": (
        "features:features@side=overlay", "layer=foreground,z=1,cover_anchor=true", "beyond below"
    ),
    "middle-cover-underlay": ("features:features@side=overlay", "layer=underlay,z=-1,cover_anchor=true", "beyond below"),
}


def _lambda_overlay(
    tmp_path: Path,
    layout: str,
    *,
    tsv: str = _OVERLAY_REGIONS_TSV,
    overrides=None,
    slots: tuple[str, ...] = (),
    params: str = "",
):
    features, overlay, _side = _OVERLAY_LAYOUTS[layout]
    table = tmp_path / "regions.tsv"
    table.write_text(tsv, encoding="utf-8")
    record = SeqIO.read(Path(__file__).parent / "test_inputs" / "NC_001416.gb", "genbank")
    return assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            cfg=apply_config_overrides(None, dict(overrides or {})),
            legend="none",
            linear_track_slots=[
                parse_linear_track_slot(features),
                *(parse_linear_track_slot(slot) for slot in slots),
                parse_linear_track_slot(
                    f"regions:annotations@set_id=regions,side=overlay,anchor_slot=features,{overlay}{params}"
                ),
            ],
            annotation_options=AnnotationOptions(table_file=str(table)),
        ),
    )


def _feature_glyph_boxes(drawing) -> list[tuple[float, float, float, float]]:
    """The box of every drawn feature glyph (min x, min y, max x, max y) in canvas units, stroke included."""

    root = ElementTree.fromstring(drawing.tostring())
    parents = {child: parent for parent in root.iter() for child in parent}
    boxes = []
    for path in root.iter():
        if not path.tag.endswith("path") or not path.attrib.get("data-gbdraw-feature-id"):
            continue
        dx, dy = _translation(path, parents)
        points = [(float(x), float(y)) for x, y in re.findall(r"([-0-9.eE]+),([-0-9.eE]+)", path.attrib["d"])]
        half = 0.5 * float(path.attrib.get("stroke-width", 0.0))
        xs, ys = [x for x, _ in points], [y for _, y in points]
        boxes.append((dx + min(xs) - half, dy + min(ys) - half, dx + max(xs) + half, dy + max(ys) + half))
    assert boxes, "no feature glyphs drawn"
    return boxes


def _region_label_inks(drawing) -> list[tuple[str, tuple[float, float, float, float]]]:
    """Each drawn region label and the box of its letters, in canvas units (on every row of a wrapped record)."""

    root = ElementTree.fromstring(drawing.tostring())
    parents = {child: parent for parent in root.iter() for child in parent}
    return [
        (str(text.text), _text_ink_box(text, parents))
        for group in root.iter()
        if group.attrib.get("data-gbdraw-annotation-label")
        for text in group.iter()
        if text.tag.endswith("text")
    ]


def _overlapping(a: tuple[float, float, float, float], b: tuple[float, float, float, float]) -> bool:
    return a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]


def _labels_on_glyphs(drawing) -> list[str]:
    glyphs = _feature_glyph_boxes(drawing)
    return [text for text, ink in _region_label_inks(drawing) if any(_overlapping(ink, glyph) for glyph in glyphs)]


@pytest.mark.parametrize("layout", list(_OVERLAY_LAYOUTS))
def test_linear_overlay_region_labels_stay_off_the_anchored_feature_glyphs(tmp_path: Path, layout: str) -> None:
    drawing = _lambda_overlay(tmp_path, layout)
    labels = _span_label_marks(drawing)
    glyphs = _feature_glyph_boxes(drawing)
    lanes = (min(box[1] for box in glyphs), max(box[3] for box in glyphs))
    expected = _OVERLAY_LAYOUTS[layout][2]

    assert len(labels) == 7
    # No letter of a region label on a CDS glyph (OV-3078) or under one (OV-3219).
    assert _labels_on_glyphs(drawing) == []
    for label in labels:
        _left, top, _right, bottom = label["ink"]
        mark_top, mark_bottom = label["mark"]
        if expected == "above":
            # On the marks' side away from the lanes, label_offset from the mark.
            assert bottom <= mark_top and _ink_gap_to_mark(label) == pytest.approx(4.0, abs=1e-6), label["text"]
        elif expected == "below":
            assert top >= mark_bottom and _ink_gap_to_mark(label) == pytest.approx(4.0, abs=1e-6), label["text"]
        elif expected == "beyond below":
            # Past the lanes on the layer's side, as cover_anchor puts them: label_offset (4) beyond the lanes' band,
            # which ends 1.5 px past the glyphs' stroke.
            assert top - lanes[1] == pytest.approx(5.5, abs=0.05), label["text"]
        else:
            assert lanes[0] - bottom == pytest.approx(5.5, abs=0.05), label["text"]


@pytest.mark.parametrize("layout", ["below-foreground", "above-underlay", "below-underlay", "above-foreground"])
def test_linear_overlay_region_labels_stay_off_the_glyphs_on_every_row_of_a_wrapped_record(
    tmp_path: Path, layout: str
) -> None:
    drawing = _lambda_overlay(
        tmp_path,
        layout,
        overrides={
            "canvas.linear.wrap_length": "20kb",
            "canvas.linear.track_layout": "below",
            "objects.scale.style": "ruler",
        },
    )

    assert len(drawing._gbdraw_track_slot_geometry["records"][0]["wrap"]["rowOffsets"]) == 3
    assert len(_region_label_inks(drawing)) == 7
    assert _labels_on_glyphs(drawing) == []


@pytest.mark.parametrize("layout", ["below-foreground", "middle-foreground", "middle-underlay", "above-underlay"])
def test_linear_overlay_region_labels_of_two_lanes_stay_off_the_glyphs_and_each_other(tmp_path: Path, layout: str) -> None:
    # "cos to tail" overlaps Head genes and Tail genes: a second lane, whose labels stand on the same side.
    drawing = _lambda_overlay(
        tmp_path, layout, tsv=_OVERLAY_REGIONS_TSV + "regions\tcos\tline\t4000\t15000\tcos to tail\thorizontal\t20\n"
    )
    inks = [ink for _text, ink in _region_label_inks(drawing)]

    assert len(inks) == 8
    assert _labels_on_glyphs(drawing) == []
    assert not any(_overlapping(a, b) for index, a in enumerate(inks) for b in inks[index + 1 :])
    above = [label["ink"][3] <= label["mark"][0] for label in _span_label_marks(drawing)]
    assert len(set(above)) == 1


def test_linear_span_from_lanes_on_the_axis_keeps_its_labels_on_its_layer_side(tmp_path: Path) -> None:
    # An underlay that spans from the lanes on the axis to the GC plot above them stands its labels above the GC
    # plot, on its layer's side, as before: only overlays that span nothing go below the lanes (OV-3223).
    drawing = _lambda_overlay(
        tmp_path, "middle-underlay", slots=("gc:dinucleotide_content@side=above",), params=",to_slot=gc"
    )
    glyphs = _feature_glyph_boxes(drawing)

    assert len(_region_label_inks(drawing)) == 7
    assert _labels_on_glyphs(drawing) == []
    for label in _span_label_marks(drawing):
        assert label["ink"][3] <= label["mark"][0], label["text"]
        assert label["ink"][3] <= min(box[1] for box in glyphs), label["text"]
    assert _label_box(drawing)[1] <= _slot_paint(drawing, "gc")[0]


def test_linear_highlight_labels_stand_below_lanes_drawn_on_the_axis() -> None:
    # The default figure: the labelled highlights' automatic row covers the lanes drawn on the axis (the default
    # middle layout). Its labels stand below the tint, label_offset from it, where feature labels do not stand
    # (OV-3223); dev stood them above the lanes.
    drawing = _real_record_tint("NC_001416.gb", 27500, 29500, "Integration", "middle")
    (label,) = _span_label_marks(drawing)

    assert label["text"] == "Integration"
    assert label["ink"][1] >= label["mark"][1] and _ink_gap_to_mark(label) == pytest.approx(4.0, abs=1e-6)
    assert label["ink"][1] > max(box[3] for box in _feature_glyph_boxes(drawing))


# The layouts whose labels were already off the glyphs keep every label where dev drew it (values read on dev
# before OV-3078): the letters' box (left, top, right, bottom) and the canvas height.
_CLEAN_LABEL_XS = {
    "Head genes": (328.135, 433.633),
    "Tail genes": (729.622, 818.509),
    "b2 region": (1154.393, 1235.204),
    "Integration": (1314.335, 1405.702),
    "Early left": (1611.132, 1687.148),
    "Replication": (1765.503, 1861.509),
    "Lysis": (2029.667, 2072.128),
}
_CLEAN_OVERLAY_PLACES = {
    "below-underlay": (27.5, 46.143, 173.611),
    "above-foreground": (82.062, 100.705, 171.111),
    "cover-foreground": (79.5, 98.143, 163.549),
    "cover-underlay": (27.5, 46.143, 163.361),
}


@pytest.mark.parametrize("layout", list(_CLEAN_OVERLAY_PLACES))
def test_linear_overlay_region_labels_already_off_the_glyphs_keep_their_places(tmp_path: Path, layout: str) -> None:
    drawing = _lambda_overlay(tmp_path, layout)
    top, bottom, height = _CLEAN_OVERLAY_PLACES[layout]

    assert float(drawing.attribs["viewBox"].split()[3]) == pytest.approx(height, abs=1e-3)
    assert dict(_region_label_inks(drawing)) == {
        text: pytest.approx((left, top, right, bottom), abs=1e-3) for text, (left, right) in _CLEAN_LABEL_XS.items()
    }
