from __future__ import annotations

import xml.etree.ElementTree as ET

import pandas as pd
import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.annotations.feature_underlays import (
    AUTO_FEATURE_UNDERLAY_FILL,
    merge_feature_underlays,
)
from gbdraw.annotations.models import ResolvedAnnotationBundle
from gbdraw.api import LinearMultiRecordOptions
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.diagram import (
    assemble_circular_diagram_from_record,
    assemble_linear_diagram_from_records,
)
from gbdraw.exceptions import ValidationError
from gbdraw.features.colors import compute_feature_hash
from gbdraw.features.objects import FeatureLocationPart, FeatureObject
from gbdraw.io.colors import load_default_colors
from gbdraw.web_support.error_adapter import serialize_web_error
from gbdraw.web_support.feature_metadata import extract_features_from_records_payload
from gbdraw.api.assembly_inputs import CircularAssemblyInputs, LinearAssemblyInputs


SVG_NS = {"svg": "http://www.w3.org/2000/svg"}
PRIVATE_SLOT_ID = "__gbdraw_auto_feature_underlay_slot__"
_DEFAULT_CFG = apply_config_overrides(None, None)
_LINEAR_CFG = apply_config_overrides(
    None,
    {
        "labels.linear.scope": "none",
        "canvas.show_gc": False,
        "canvas.show_skew": False,
    },
)


def _record(
    *,
    record_id: str = "record_1",
    length: int = 400,
    compound_repeat: bool = False,
    include_cds: bool = True,
) -> SeqRecord:
    record = SeqRecord(Seq("A" * length), id=record_id, name=record_id)
    repeat_location = (
        CompoundLocation(
            [
                FeatureLocation(20, 80, strand=1),
                FeatureLocation(140, 180, strand=1),
            ]
        )
        if compound_repeat
        else FeatureLocation(20, 180, strand=1)
    )
    record.features = [
        SeqFeature(
            repeat_location,
            type="repeat_region",
            qualifiers={"rpt_family": ["family-a"], "rpt_type": ["direct"]},
        )
    ]
    if include_cds:
        record.features.append(
            SeqFeature(
                FeatureLocation(50, 120, strand=1),
                type="CDS",
                qualifiers={"product": ["overlapping protein"]},
            )
        )
    return record


def _depth_table(record_id: str, record_length: int) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "reference_name": [record_id] * 4,
            "position": [1, record_length // 3, 2 * record_length // 3, record_length],
            "depth": [10, 30, 20, 40],
        }
    )


def _underlay_shapes(svg_text: str) -> list[ET.Element]:
    root = ET.fromstring(svg_text)
    return [
        element
        for element in root.findall(".//*")
        if element.attrib.get("data-gbdraw-auto-feature-underlay") == "true"
    ]


@pytest.mark.linear
@pytest.mark.parametrize(
    ("axis_index", "slot_specs", "expected_depth_side"),
    [
        (
            0,
            [
                "features:features@side=overlay",
                "depth_3:depth@side=below,track_index=0",
            ],
            "below",
        ),
        (
            1,
            [
                "depth_3:depth@side=above,track_index=0",
                "features:features@side=overlay",
            ],
            "above",
        ),
        (
            2,
            [
                "depth_3:depth@side=above,track_index=0",
                "features:features@side=above",
            ],
            "above",
        ),
    ],
    ids=["axis-start", "axis-middle-incident", "axis-end"],
)
def test_linear_underlay_preserves_public_axis_sides(
    axis_index: int,
    slot_specs: list[str],
    expected_depth_side: str,
) -> None:
    record = _record(include_cds=False)
    drawing = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            cfg=_LINEAR_CFG,
            selected_features_set=["repeat_region"],
            depth_track_tables=[[_depth_table(record.id, len(record.seq))]],
            linear_track_slots=slot_specs,
            linear_track_axis_index=axis_index,
            legend="none",
        ),
    )
    svg = drawing.tostring()
    slots = drawing._gbdraw_track_slot_geometry["records"][0]["slots"]
    depth = next(slot for slot in slots if slot["slotId"] == "depth_3")
    depth_band = depth["paintBand"]

    assert [slot["slotId"] for slot in slots] == [
        PRIVATE_SLOT_ID,
        *(spec.split(":", 1)[0] for spec in slot_specs),
    ]
    assert depth["side"] == expected_depth_side
    assert depth_band is not None
    if expected_depth_side == "above":
        assert depth_band["bottomPx"] < 0
    else:
        assert depth_band["topPx"] > 0
    assert svg.index(f'data-gbdraw-slot-id="{PRIVATE_SLOT_ID}"') < svg.index(
        'data-gbdraw-slot-id="features"'
    )


@pytest.mark.linear
def test_linear_underlay_with_axis_omitted_keeps_explicit_sides() -> None:
    record = _record(include_cds=False)
    drawing = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            cfg=_LINEAR_CFG,
            selected_features_set=["repeat_region"],
            depth_track_tables=[[_depth_table(record.id, len(record.seq))]],
            linear_track_slots=[
                "depth_3:depth@side=above,track_index=0",
                "features:features@side=overlay",
            ],
            legend="none",
        ),
    )
    slots = drawing._gbdraw_track_slot_geometry["records"][0]["slots"]

    assert [slot["slotId"] for slot in slots] == [
        PRIVATE_SLOT_ID,
        "depth_3",
        "features",
    ]
    assert next(slot for slot in slots if slot["slotId"] == "depth_3")[
        "side"
    ] == "above"


@pytest.mark.linear
def test_linear_multi_record_underlay_keeps_axis_during_final_relayout() -> None:
    records = [
        _record(record_id="record_1", length=400, include_cds=False),
        _record(record_id="record_2", length=700, include_cds=False),
    ]
    drawing = assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            cfg=_LINEAR_CFG,
            selected_features_set=["repeat_region"],
            depth_track_tables=[
                [_depth_table(record.id, len(record.seq))] for record in records
            ],
            linear_track_slots=[
                "depth_3:depth@side=above,track_index=0",
                "features:features@side=overlay",
            ],
            linear_track_axis_index=1,
            legend="none",
        ),
        layout=LinearMultiRecordOptions(
            multi_record_positions=("#1@1", "#2@1"),
        ),
    )
    resolved_records = drawing._gbdraw_track_slot_geometry["records"]

    assert len(resolved_records) == 2
    assert resolved_records[0]["axisYpx"] == pytest.approx(
        resolved_records[1]["axisYpx"]
    )
    for resolved_record in resolved_records:
        assert [slot["slotId"] for slot in resolved_record["slots"]] == [
            PRIVATE_SLOT_ID,
            "depth_3",
            "features",
        ]
        depth = next(
            slot for slot in resolved_record["slots"] if slot["slotId"] == "depth_3"
        )
        assert depth["side"] == "above"
        assert depth["paintBand"]["bottomPx"] < 0


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_default_repeat_underlay_has_feature_identity_and_paints_first(mode: str) -> None:
    record = _record()
    repeat = record.features[0]
    feature_id = compute_feature_hash(repeat, record_id=record.id)
    default_colors = load_default_colors("", "default")
    expected_fill = default_colors.loc[
        default_colors["feature_type"] == "repeat_region", "color"
    ].iloc[0]
    drawing = (
        assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=_DEFAULT_CFG,
                default_colors=default_colors,
                selected_features_set=["repeat_region", "CDS"],
                legend="none",
            ),
        )
        if mode == "circular"
        else assemble_linear_diagram_from_records(
            [record],
            LinearAssemblyInputs(
                cfg=_DEFAULT_CFG,
                default_colors=default_colors,
                selected_features_set=["repeat_region", "CDS"],
                legend="none",
            ),
        )
    )
    svg = drawing.tostring()
    shapes = _underlay_shapes(svg)

    assert len(shapes) == 1
    assert shapes[0].attrib["id"] == feature_id
    assert shapes[0].attrib["data-gbdraw-feature-id"] == feature_id
    assert shapes[0].attrib["data-gbdraw-feature-part"] == "block"
    assert shapes[0].attrib["data-gbdraw-record-id"] == record.id
    assert shapes[0].attrib["data-gbdraw-record-index"] == "0"
    assert shapes[0].attrib["fill"] == expected_fill
    assert shapes[0].attrib["fill-opacity"] == "0.2"
    assert shapes[0].attrib["stroke"] == "none"
    assert shapes[0].attrib["stroke-width"] == "0"
    assert "data-gbdraw-annotation-id" not in svg
    # Both modes find both groups by their slot tags (OV-3012, OV-3084).
    assert svg.index(f'data-gbdraw-slot-id="{PRIVATE_SLOT_ID}"') < svg.index(
        'data-gbdraw-slot-id="features"'
    )
    if mode == "linear":
        assert shapes[0].attrib["data-gbdraw-stable-feature-id"] == feature_id

    metadata = extract_features_from_records_payload(
        [record], selected_features=["repeat_region", "CDS"]
    )
    repeat_metadata = next(
        feature for feature in metadata["features"] if feature["svg_id"] == feature_id
    )
    assert repeat_metadata["type"] == "repeat_region"
    assert repeat_metadata["qualifiers"]["rpt_family"] == ["family-a"]
    assert repeat_metadata["qualifiers"]["rpt_type"] == ["direct"]


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_underlays_keep_each_specific_color_rule_fill(mode: str) -> None:
    record = _record(include_cds=False)
    record.features.append(
        SeqFeature(
            FeatureLocation(220, 320, strand=1),
            type="repeat_region",
            qualifiers={"rpt_family": ["family-b"], "rpt_type": ["inverted"]},
        )
    )
    color_table = pd.DataFrame(
        [
            ["repeat_region", "rpt_family", "^family-a$", "#ff00aa", "Family A"],
            ["repeat_region", "rpt_family", "^family-b$", "#00aaff", "Family B"],
        ],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )
    drawing = (
        assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=_DEFAULT_CFG,
                color_table=color_table,
                selected_features_set=["repeat_region"],
                legend="none",
            ),
        )
        if mode == "circular"
        else assemble_linear_diagram_from_records(
            [record],
            LinearAssemblyInputs(
                cfg=_DEFAULT_CFG,
                color_table=color_table,
                selected_features_set=["repeat_region"],
                legend="none",
            ),
        )
    )
    fills_by_feature_id = {
        shape.attrib["id"]: shape.attrib["fill"]
        for shape in _underlay_shapes(drawing.tostring())
    }

    assert fills_by_feature_id == {
        compute_feature_hash(record.features[0], record_id=record.id): "#ff00aa",
        compute_feature_hash(record.features[1], record_id=record.id): "#00aaff",
    }


def test_empty_feature_color_keeps_defensive_underlay_fill() -> None:
    record = _record(include_cds=False)
    coordinates = [
        FeatureLocationPart("block", "001", "positive", 20, 180, True)
    ]
    feature = FeatureObject(
        feature_id="feature_without_color",
        location=coordinates,
        is_directional=False,
        color="",
        note="",
        label_text="",
        coordinates=coordinates,
        type="repeat_region",
        qualifiers={},
        record_id=record.id,
    )

    merged, _set_id = merge_feature_underlays(
        ResolvedAnnotationBundle(()),
        [[feature]],
        [record],
        mode="linear",
        record_transforms=[None],
    )

    assert merged.annotations[0].style.fill == AUTO_FEATURE_UNDERLAY_FILL


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_compound_underlay_preserves_blocks_without_connector(mode: str) -> None:
    record = _record(compound_repeat=True, include_cds=False)
    repeat_id = compute_feature_hash(record.features[0], record_id=record.id)
    drawing = (
        assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=_DEFAULT_CFG,
                selected_features_set=["repeat_region"],
                legend="none",
            ),
        )
        if mode == "circular"
        else assemble_linear_diagram_from_records(
            [record],
            LinearAssemblyInputs(
                cfg=_DEFAULT_CFG,
                selected_features_set=["repeat_region"],
                legend="none",
            ),
        )
    )
    shapes = _underlay_shapes(drawing.tostring())

    assert [shape.attrib["id"] for shape in shapes] == [
        f"{repeat_id}__part1",
        f"{repeat_id}__part2",
    ]
    assert {shape.attrib["data-gbdraw-feature-part"] for shape in shapes} == {"block"}
    if mode == "linear":
        first_x = float(shapes[0].attrib["x"])
        first_end = first_x + float(shapes[0].attrib["width"])
        second_x = float(shapes[1].attrib["x"])
        assert first_end < second_x


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_underlay_uses_actual_custom_feature_slot(mode: str) -> None:
    record = _record(include_cds=False)
    drawing = (
        assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=_DEFAULT_CFG,
                selected_features_set=["repeat_region"],
                circular_track_slots=["genes:features@side=overlay,z=5"],
                legend="none",
            ),
        )
        if mode == "circular"
        else assemble_linear_diagram_from_records(
            [record],
            LinearAssemblyInputs(
                cfg=_DEFAULT_CFG,
                selected_features_set=["repeat_region"],
                linear_track_slots=["genes:features@side=overlay,z=5"],
                legend="none",
            ),
        )
    )
    geometry = drawing._gbdraw_track_slot_geometry
    slots = geometry["records"][0]["slots"]

    assert [slot["slotId"] for slot in slots] == [PRIVATE_SLOT_ID, "genes"]
    assert len(_underlay_shapes(drawing.tostring())) == 1
    if mode == "circular":
        assert slots[0]["widthPx"] == pytest.approx(slots[1]["widthPx"])


def _assemble_without_feature_slot(mode: str, record: SeqRecord):
    if mode == "circular":
        return assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=_DEFAULT_CFG,
                selected_features_set=["CDS", "repeat_region"],
                circular_track_slots=["axis:ticks"],
                legend="none",
            ),
        )
    return assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            cfg=_DEFAULT_CFG,
            selected_features_set=["CDS", "repeat_region"],
            linear_track_slots=["gap:spacer@side=above"],
            legend="none",
        ),
    )


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_stack_without_a_features_slot_draws_no_underlay(mode: str) -> None:
    """A stack without a features slot draws no feature one by one, underlays included (OV-2801)."""
    svg = _assemble_without_feature_slot(mode, _record(include_cds=False)).tostring()
    assert _underlay_shapes(svg) == []
    assert PRIVATE_SLOT_ID not in svg


def test_two_features_slots_refuse_an_underlay_and_name_the_way_out() -> None:
    """With two features slots the underlay has no one slot to lie under: the refusal names the types and the way out."""
    record = _record(include_cds=False)
    record.features.append(SeqFeature(FeatureLocation(200, 260, strand=1), type="misc_feature"))
    with pytest.raises(ValidationError) as raised:
        assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=_DEFAULT_CFG,
                selected_features_set=["repeat_region", "misc_feature"],
                feature_shapes={"misc_feature": "underlay"},
                circular_track_slots=["inner:features@side=inside", "outer:features@side=outside"],
                legend="none",
            ),
        )
    assert str(raised.value) == (
        "Feature types drawn as underlay (misc_feature, repeat_region) need exactly one enabled features track "
        "slot; 2 are enabled. Keep one features slot, or draw those types as arrow or rectangle "
        "(--feature_shape TYPE=rectangle)."
    )
    payload = serialize_web_error(raised.value, operation="generate", stage="render")
    assert (payload["code"], payload["context"]) == ("TRACK_INVALID", {"reason": "UNDERLAY_FEATURE_SLOTS"})


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_record_without_underlay_features_needs_no_feature_slot(mode: str) -> None:
    """Underlay types are configured, but the record has none of them (TK-13)."""
    record = _record()
    record.features = [feature for feature in record.features if feature.type != "repeat_region"]
    assert _assemble_without_feature_slot(mode, record).tostring()


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_explicit_repeat_rectangle_disables_private_underlay(mode: str) -> None:
    record = _record(include_cds=False)
    drawing = (
        assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                cfg=_DEFAULT_CFG,
                selected_features_set=["repeat_region"],
                feature_shapes={"repeat_region": "rectangle"},
                legend="none",
            ),
        )
        if mode == "circular"
        else assemble_linear_diagram_from_records(
            [record],
            LinearAssemblyInputs(
                cfg=_DEFAULT_CFG,
                selected_features_set=["repeat_region"],
                feature_shapes={"repeat_region": "rectangle"},
                legend="none",
            ),
        )
    )
    svg = drawing.tostring()

    assert PRIVATE_SLOT_ID not in svg
    assert not _underlay_shapes(svg)
    assert compute_feature_hash(record.features[0], record_id=record.id) in svg


@pytest.mark.linear
def test_linear_underlay_lays_each_annotation_track_out_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """With feature underlays, the annotation tracks laid out before the underlay slot keep their
    layout: each slot is laid out once (the underlay set is a new set no other slot reads)."""

    import gbdraw.diagrams.linear.assemble as assemble_module
    from gbdraw.api import AnnotationOptions, AnnotationSet, CoordinateSpan, RegionAnnotation

    calls: list[str] = []
    original = assemble_module.layout_annotation_track

    def counting(slot_id, *args, **kwargs):
        calls.append(str(slot_id))
        return original(slot_id, *args, **kwargs)

    monkeypatch.setattr(assemble_module, "layout_annotation_track", counting)
    drawing = assemble_linear_diagram_from_records(
        [_record()],
        LinearAssemblyInputs(
            cfg=_LINEAR_CFG,
            selected_features_set=["repeat_region", "CDS"],
            annotation_options=AnnotationOptions(
                sets=(AnnotationSet("regions", (RegionAnnotation("r1", CoordinateSpan(None, 10, 90), label="R"),)),)
            ),
            legend="none",
        ),
    )

    assert _underlay_shapes(drawing.tostring())
    assert sorted(calls) == sorted(set(calls))
    assert PRIVATE_SLOT_ID in calls and len(calls) >= 2


@pytest.mark.circular
def test_circular_underlay_is_laid_out_once_and_each_annotation_track_twice(monkeypatch: pytest.MonkeyPatch) -> None:
    """Circular twin of the Linear case: the underlay pass lays out only the underlay slot and keeps the
    layouts of the annotation tracks laid out before it. Each of those is packed once more where the radial
    layout draws it (its labels measured there), and the underlay, which covers its anchor, is not."""

    import gbdraw.diagrams.circular.assemble as assemble_module
    from gbdraw.api import AnnotationOptions, AnnotationSet, CoordinateSpan, RegionAnnotation

    calls: list[str] = []
    original = assemble_module.layout_annotation_track

    def counting(slot_id, *args, **kwargs):
        calls.append(str(slot_id))
        return original(slot_id, *args, **kwargs)

    monkeypatch.setattr(assemble_module, "layout_annotation_track", counting)
    drawing = assemble_circular_diagram_from_record(
        _record(),
        CircularAssemblyInputs(
            cfg=_DEFAULT_CFG,
            selected_features_set=["repeat_region", "CDS"],
            annotation_options=AnnotationOptions(
                sets=(AnnotationSet("regions", (RegionAnnotation("r1", CoordinateSpan(None, 10, 90), label="R"),)),)
            ),
            legend="none",
        ),
    )

    assert _underlay_shapes(drawing.tostring())
    assert calls.count(PRIVATE_SLOT_ID) == 1
    assert len(calls) >= 3 and all(calls.count(slot_id) == 2 for slot_id in calls if slot_id != PRIVATE_SLOT_ID)


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_annotation_slot_without_sets_draws_the_same_with_underlays(mode: str) -> None:
    """With no annotation sets, an annotation slot is not laid out; feature underlays do not change that
    (Circular raised "unknown set_id" only when features had underlays)."""

    slots = ["genes:features", "a:annotations@set_id=x"]
    for features in (["CDS"], ["repeat_region", "CDS"]):
        drawing = (
            assemble_circular_diagram_from_record(
                _record(),
                CircularAssemblyInputs(
                    cfg=_DEFAULT_CFG,
                    selected_features_set=features,
                    legend="none",
                    circular_track_slots=slots,
                ),
            )
            if mode == "circular"
            else assemble_linear_diagram_from_records(
                [_record()],
                LinearAssemblyInputs(
                    cfg=_LINEAR_CFG,
                    selected_features_set=features,
                    legend="none",
                    linear_track_slots=slots,
                ),
            )
        )
        assert 'data-gbdraw-slot-id="a"' not in drawing.tostring()


# A feature's underlay shades the region the feature covers: the union of its parts, across the origin where the
# record closes its circle, the same in every view; a display cut of that region rejoins where the drawing meets
# its pieces, by the run rule the feature blocks read (features.objects.runs). OV-4054.
_REGION_LENGTH = 2000
_REGION_CASES = {
    # A join over the origin: one stretch of the circle.
    "over": ((1800, 2000), (0, 200)),
    # Parts that touch in order: one stretch.
    "inord": ((200, 500), (500, 800)),
    # Parts that overlap: their union.
    "overlap": ((0, 50), (49, 100)),
    # A connector over the origin: two stretches with a gap.
    "conn": ((1800, 1950), (50, 200)),
    # One part across the axis end of a display start 1001.
    "axis": ((800, 1200),),
}


def _region_record(strand: int, record_id: str = "rec") -> SeqRecord:
    record = SeqRecord(Seq(("ACGTTGCA" * 250)[:_REGION_LENGTH]), id=record_id, name=record_id, annotations={
        "topology": "circular", "molecule_type": "DNA",
    })
    record.features = []
    for tag, parts in _REGION_CASES.items():
        ordered = parts if strand == 1 else parts[::-1]
        locations = [FeatureLocation(start, end, strand=strand) for start, end in ordered]
        location = locations[0] if len(locations) == 1 else CompoundLocation(locations)
        record.features.append(SeqFeature(location, type="repeat_region", qualifiers={"locus_tag": [tag]}))
    return record


def _underlay_fills(svg_text: str, record: SeqRecord) -> dict[str, int]:
    """How many underlay fills each feature of ``record`` draws, by its locus tag."""

    hashes = {
        feature.qualifiers["locus_tag"][0]: compute_feature_hash(feature, record_id=record.id)
        for feature in record.features
    }
    shapes = _underlay_shapes(svg_text)
    return {
        tag: sum(1 for shape in shapes if feature_hash in shape.attrib["data-gbdraw-feature-id"])
        for tag, feature_hash in hashes.items()
    }


def _region_drawing(mode: str, record: SeqRecord, start: int | None, *, shared: bool = False) -> str:
    from gbdraw.api.options import CircularDiagramOptions, CircularMultiRecordOptions, LinearDiagramOptions
    from gbdraw.api.request_render import plan_request
    from gbdraw.api.requests import (
        CircularDiagramRequest, InMemoryRecordSource, LinearDiagramRequest, RecordDisplayOptions, RecordInput,
    )

    cfg = apply_config_overrides(None, {
        f"labels.{mode}.scope": "none", "canvas.show_gc": False, "canvas.show_skew": False,
    })
    display = RecordDisplayOptions(is_circular=True, start_coordinate=start) if start else RecordDisplayOptions()
    inputs = (RecordInput(InMemoryRecordSource(record), display=display),)
    if mode == "linear":
        request = LinearDiagramRequest(records=inputs, options=LinearDiagramOptions(config=cfg))
    elif shared:
        other = SeqRecord(Seq(("ACGTTGCA" * 250)[:_REGION_LENGTH]), id="other", name="other", annotations={
            "topology": "circular", "molecule_type": "DNA",
        })
        request = CircularDiagramRequest(
            records=(*inputs, RecordInput(InMemoryRecordSource(other))),
            options=CircularDiagramOptions(config=cfg),
            layout=CircularMultiRecordOptions(record_layout="one_circle"),
        )
    else:
        request = CircularDiagramRequest(records=inputs, options=CircularDiagramOptions(config=cfg))
    result = plan_request(request).build()
    drawing = result.drawing if hasattr(result, "drawing") else result
    return drawing.tostring()


@pytest.mark.circular
@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("start", [None, 1, 101, 1001, 1901])
def test_an_underlay_shades_the_union_of_the_parts_in_every_circular_view(strand: int, start: int | None) -> None:
    record = _region_record(strand)

    fills = _underlay_fills(_region_drawing("circular", record, start), record)

    assert fills == {"over": 1, "inord": 1, "overlap": 1, "conn": 2, "axis": 1}


@pytest.mark.circular
@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    ("start", "expected"),
    [
        # The record's arc ends at its origin: the two sides of the join over it do not meet.
        (None, {"over": 2, "inord": 1, "overlap": 1, "conn": 2, "axis": 1}),
        # The origin inside the arc: the join over it is one stretch; the arc ends cut the part across them.
        (1001, {"over": 1, "inord": 1, "overlap": 1, "conn": 2, "axis": 2}),
        # The arc ends cut the side of the join and the connector's part that run across them.
        (1901, {"over": 2, "inord": 1, "overlap": 1, "conn": 3, "axis": 1}),
    ],
)
def test_an_underlay_on_a_shared_circle_is_cut_only_where_the_record_arc_ends(
    strand: int, start: int | None, expected: dict[str, int]
) -> None:
    record = _region_record(strand)

    fills = _underlay_fills(_region_drawing("circular", record, start, shared=True), record)

    assert fills == expected


@pytest.mark.linear
@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(
    ("start", "expected"),
    [
        # The Linear axis ends at the origin: the join over it lies at both ends.
        (None, {"over": 2, "inord": 1, "overlap": 1, "conn": 2, "axis": 1}),
        # The origin inside the axis: one stretch; the axis ends cut the part across them.
        (1001, {"over": 1, "inord": 1, "overlap": 1, "conn": 2, "axis": 2}),
    ],
)
def test_a_linear_underlay_shades_the_union_of_the_parts(strand: int, start: int | None, expected: dict[str, int]) -> None:
    record = _region_record(strand)

    fills = _underlay_fills(_region_drawing("linear", record, start), record)

    assert fills == expected
