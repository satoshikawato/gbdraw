from __future__ import annotations

import json
import re
from tests.utils.session_files import embedded_session, load_session_mapping
from collections.abc import Iterator
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.annotations.models import (
    AnnotationOptions,
    AnnotationSet,
    CoordinateSpan,
    FeatureIdentitySpan,
    RegionAnnotation,
)
from gbdraw.api import (
    CircularDiagramOptions,
    CircularDiagramRequest,
    DepthTrackInput,
    GenBankInputSource,
    LinearDiagramOptions,
    LinearDiagramRequest,
    LinearMultiRecordOptions,
    MaterializedSession,
    RecordCardinality,
    RecordInput,
    RecordPresentation,
    RegionSelection,
    SessionDrawing,
    SessionDrawingSelectionError,
    SessionFormatError,
    build_session_document,
    derive_region_drawing,
    load_session_document,
    materialize_session,
    render_request,
)
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.region_drawing import CopyRefused, derive_region_request
from gbdraw.api.request_render import resolve_request_records
from gbdraw.api.requests import DiagramRequest
from gbdraw.auto_sizes import (
    SIZE_CLASSES,
    CircleLengths,
    DrawnExtent,
    adapt_explicit_settings,
    auto_setting_values,
    record_auto_values,
)
from gbdraw.exceptions import ValidationError
from gbdraw.features.overrides import FeatureOverride
from gbdraw.io.record_select import RecordSelector
from gbdraw.io.regions import RecordWindow
from gbdraw.layout.record_units import circle_lengths, circle_units, record_units
from tests.utils.session_drawing_view import drawing_view
from tests.utils.svg_compare import assert_nested_approx
from tests.utils.two_mode_session import two_mode_session

REPO = Path(__file__).resolve().parents[1]
VECTORS = json.loads((REPO / "tests" / "fixtures" / "auto_size_vectors.json").read_text(encoding="utf-8"))
MITO = REPO / "tests" / "test_inputs" / "HmmtDNA.gbk"
TWO_RECORDS = REPO / "tests" / "fixtures" / "web_batch_two_records.gb"


def _circle(lengths: list[int], one_circle: dict[str, Any]) -> CircleLengths | None:
    return circle_lengths(lengths, gap_degrees=one_circle["gapDegrees"], min_length_bp=one_circle["minLength"])


def _extent(payload: dict[str, Any], *, density: bool = False) -> DrawnExtent:
    one_circle = payload.get("oneCircle")
    return DrawnExtent(
        payload["mode"],
        tuple(payload["recordLengths"]),
        density_window_settings=("window", "step") if density else (),
        circle=None if one_circle is None else _circle(payload["recordLengths"], one_circle),
    )


@pytest.fixture(scope="module")
def cfg():
    return apply_config_overrides(None, None)


@pytest.mark.parametrize("case", VECTORS["autoValues"], ids=lambda case: case["name"])
def test_auto_value_vectors(cfg, case: dict[str, Any]) -> None:
    values = auto_setting_values(_extent(case), cfg)
    for setting, expected in case["expected"].items():
        assert values[setting] == pytest.approx(expected, abs=1e-9), setting
    if "recordValues" in case:
        # A setting is the drawing's Auto value only when every record takes it.
        for setting in case["recordValues"][0]:
            shared = {record[setting] for record in case["recordValues"]}
            assert values.get(setting) == (shared.pop() if len(shared) == 1 else None), setting
        records = record_auto_values(_extent(case), cfg)
        assert [dict(record) for record in records] == case["recordValues"]
    if "featureDensity" in case:
        # What a feature density track that sets no window draws: the Web's Feature density Window and Step notes.
        density = [
            {setting: record[f"feature_density.{setting}"] for setting in ("window", "step")}
            for record in record_auto_values(_extent(case, density=True), cfg)
        ]
        assert density == case["featureDensity"]


@pytest.mark.parametrize(
    "case",
    VECTORS["oneCircleLengths"],
    ids=lambda case: f"{case['lengths']} gap {case['gapDegrees']} min {case['minLength']}",
)
def test_one_circle_length_vectors(case: dict[str, Any]) -> None:
    circle = _circle(case["lengths"], case)
    expected = case["expected"]
    if expected is None:
        assert circle is None
        return
    assert circle == CircleLengths(expected["drawnBases"], expected["displayLength"], expected["scaleLength"])
    # The renderer's circle and the Auto values' circle are one layout.
    records = [SeqRecord(Seq("A" * length), id=f"r{index}") for index, length in enumerate(case["lengths"])]
    layout = circle_units(record_units(records, None), gap_degrees=case["gapDegrees"], min_length_bp=case["minLength"])
    assert layout.lengths == circle
    assert layout.display_length == circle.display_length
    assert {place.scale_length for _unit, place in layout.placed} == {circle.scale_length}


@pytest.mark.parametrize("case", VECTORS["adaptations"], ids=lambda case: case["name"])
def test_size_rule_vectors(cfg, case: dict[str, Any]) -> None:
    # A vector's hand-set values hold no short/long pair with different values: each size class draws them.
    adaptation = adapt_explicit_settings(
        {setting: dict.fromkeys(SIZE_CLASSES, value) for setting, value in case["explicit"].items()}, source=_extent(case["source"]), target=_extent(case["target"]), cfg=cfg
    )
    assert dict(adaptation.kept) == case["expected"]["kept"]
    reset = [
        {
            "setting": item.setting,
            "explicit": item.explicit,
            "sourceAuto": item.source_auto,
            "targetAuto": item.target_auto,
        }
        for item in adaptation.reset
    ]
    assert_nested_approx(reset, case["expected"]["reset"], abs=1e-9)


@pytest.fixture
def materialize(tmp_path: Path) -> Iterator[Any]:
    """Build a Session from a request and materialize it for the test's lifetime."""
    contexts = []

    def open_session(request: DiagramRequest) -> MaterializedSession:
        context = materialize_session(build_session_document(request), output_directory=tmp_path / "out")
        contexts.append(context)
        return context.__enter__()

    yield open_session
    for context in reversed(contexts):
        context.__exit__(None, None, None)


def _mito_circular(**options: Any) -> CircularDiagramRequest:
    return CircularDiagramRequest(
        records=[RecordInput(GenBankInputSource(MITO), record_key="mito", **options.pop("record", {}))],
        options=CircularDiagramOptions(**options),
    )


@pytest.mark.parametrize("case", VECTORS["regions"], ids=lambda case: case["name"])
def test_region_vectors(materialize, case: dict[str, Any]) -> None:
    materialized = materialize(_mito_circular())
    selection = RegionSelection("mito", case["start"], case["end"])
    expected = case["expected"]
    if "error" in expected:
        with pytest.raises(ValidationError, match="is outside 1..16569"):
            derive_region_drawing(materialized, [selection], margin=case["margin"])
        return
    region = derive_region_drawing(materialized, [selection], margin=case["margin"])
    [record] = region.drawing.request.records
    if expected["whole"]:
        assert record.windows == ()
        assert region.drawing.mode == "circular"
    else:
        assert (record.windows[0].start, record.windows[0].end) == (expected["start"], expected["end"])
        assert region.drawing.mode == "linear"


def test_region_of_a_circular_drawing_is_linear_with_adapted_sizes(materialize, tmp_path: Path) -> None:
    source = _mito_circular(
        config_overrides={
            "labels.font_size.short": 16,
            "labels.font_size.long": 16,
            "objects.legends.font_size.short": 18,
            "objects.legends.font_size.long": 18,
            "canvas.circular.track_type": "middle",
            "objects.depth.tick_font_size": 6,
        },
        window=500,
        step=50,
        evalue=1e-9,
    )
    materialized = materialize(source)
    region = derive_region_drawing(
        materialized, [RegionSelection("mito", 12337, 14148)], margin=600, name="ND5 region"
    )

    assert (region.drawing.mode, region.drawing.name, region.drawing.state) == ("linear", "ND5 region", None)
    request = region.drawing.request
    assert isinstance(request, LinearDiagramRequest)
    [record] = request.records
    assert (record.record_key, record.windows[0].start, record.windows[0].end) == ("mito", 11737, 14748)
    assert record.windows[0].reverse_complement is False
    # The Auto GC window of the 3,012 bp region is a tenth of its length, not the mitogenome's 1 kb: the hand-set
    # window and step return to Auto, as every size whose Auto differs does.
    assert {item.setting for item in region.adaptation.reset} == {
        "labels.font_size", "objects.depth.tick_font_size", "window", "step"
    }
    assert region.adaptation.kept == {"objects.legends.font_size": 18}
    overrides = request.options.config_overrides
    assert overrides["objects.legends.font_size.short"] == 18
    assert not any(path.startswith(("labels.font_size.s", "labels.font_size.l", "canvas.circular")) for path in overrides)
    assert "objects.depth.tick_font_size" not in overrides
    assert region.dropped == ("Circular-only settings: canvas.circular.track_type.",)
    assert (request.options.window, request.options.step) == (None, None)
    # Comparison thresholds start from the Linear defaults.
    assert request.options.evalue == pytest.approx(1e-2)

    rendered = render_request(request)
    assert all(path.is_file() for path in rendered.output_paths)
    document = build_session_document(request)
    assert drawing_view(document.to_dict())["renderRequest"]["records"][0]["windows"] == [{
        "start": 11737,
        "end": 14748,
        "reverseComplement": False,
        "column": None,
    }]


def test_a_region_drawing_is_written_through_the_drawings_api(materialize) -> None:
    materialized = materialize(_mito_circular())
    region = derive_region_drawing(materialized, [RegionSelection("mito", 100, 900)])

    assert (region.drawing.id, region.drawing.name, region.drawing.state) == (None, None, None)
    document = build_session_document(drawings=[region.drawing])
    assert document.drawings == (SessionDrawing("linear", "Linear", "linear", True),)
    # The current Session version names each drawing by its mode.
    named = derive_region_drawing(materialized, [RegionSelection("mito", 100, 900)], name="ND5 region")
    with pytest.raises(SessionFormatError, match="names each drawing by its mode"):
        build_session_document(drawings=[named.drawing])


def test_the_source_drawing_is_selected_by_id_or_name(tmp_path: Path) -> None:
    # Both drawings name their record "record-1": HmmtDNA (16,569 bp) in the
    # Circular drawing and lambda (48,502 bp) in the Linear drawing.
    document = load_session_document(two_mode_session())
    region = RegionSelection("record-1", 20000, 30000)
    with materialize_session(document, output_directory=tmp_path / "out") as materialized:
        with pytest.raises(SessionDrawingSelectionError, match="2 drawings"):
            derive_region_drawing(materialized, [region])
        with pytest.raises(ValidationError, match=r"outside 1\.\.16569"):
            derive_region_drawing(materialized, [region], drawing="circular")
        derived = derive_region_drawing(materialized, [region], drawing="Linear")
        [record] = derived.drawing.request.records
        assert record.source.path.name.endswith("NC_001416.gb")
    assert (record.windows[0].start, record.windows[0].end) == (20000, 30000)


def test_adapt_sizes_off_keeps_every_size(materialize) -> None:
    materialized = materialize(
        _mito_circular(config_overrides={"objects.legends.font_size.short": 30, "objects.legends.font_size.long": 30})
    )
    region = derive_region_drawing(
        materialized, [RegionSelection("mito", 1, 40)], mode="circular", adapt_sizes=False
    )
    assert region.adaptation.reset == ()
    assert region.adaptation.kept == {"objects.legends.font_size": 30}
    assert region.drawing.request.options.config_overrides["objects.legends.font_size.long"] == 30


def test_whole_record_keeps_the_mode_orientation_and_display(materialize) -> None:
    materialized = materialize(_mito_circular(record={"presentation": RecordPresentation(reverse_complement=True)}))
    region = derive_region_drawing(materialized, [RegionSelection("mito", 1, 16569)])
    [record] = region.drawing.request.records
    assert region.drawing.mode == "circular"
    assert isinstance(region.drawing.request, CircularDiagramRequest)
    assert record.windows == () and record.presentation.reverse_complement is True
    assert region.adaptation.reset == ()


def test_a_crop_keeps_the_orientation_in_source_coordinates(materialize) -> None:
    materialized = materialize(_mito_circular(record={"presentation": RecordPresentation(reverse_complement=True)}))
    [record] = derive_region_drawing(materialized, [RegionSelection("mito", 100, 900)]).drawing.request.records
    assert (record.windows[0].start, record.windows[0].end, record.windows[0].reverse_complement) == (100, 900, True)
    assert record.presentation.reverse_complement is False
    [forward] = derive_region_drawing(
        materialized, [RegionSelection("mito", 100, 900)], reverse_complement=False
    ).drawing.request.records
    assert forward.windows[0].reverse_complement is False


def test_regions_of_several_records_follow_source_order(materialize, tmp_path: Path) -> None:
    depth = tmp_path / "depth.tsv"
    depth.write_text("".join(f"TESTB\t{position}\t{position % 7}\n" for position in range(1, 4001)), encoding="utf-8")
    source = LinearDiagramRequest(
        records=[RecordInput(GenBankInputSource(TWO_RECORDS), record_key="pair", cardinality=RecordCardinality.ALL)],
        options=LinearDiagramOptions(depth_tracks=(DepthTrackInput(source=(None, str(depth))),)),
    )
    materialized = materialize(source)
    collection = resolve_request_records(source)
    keys = [item.record_key for item in collection.provenance]
    assert keys == ["pair:1", "pair:2"]
    lengths = [len(record) for record in collection.records]
    region = derive_region_drawing(
        materialized,
        [RegionSelection("pair:2", 1, min(50, lengths[1])), RegionSelection("pair:1", 1, min(50, lengths[0]))],
    )
    records = region.drawing.request.records
    assert [record.record_key for record in records] == ["pair:1", "pair:2"]
    # The source rows' own selectors (the Session stores each record by its ID).
    assert [record.selector.record_id for record in records] == ["TESTA", "TESTB"]
    assert all(record.cardinality is RecordCardinality.EXACTLY_ONE for record in records)
    [track] = region.drawing.request.options.depth_tracks
    assert track.source[0] is None and str(track.source[1]).endswith("depth.tsv")

    assert derive_region_drawing(materialized, [RegionSelection("pair:1", 1, 20)]).drawing.request.options.depth_tracks is None


def test_a_region_carries_compatibility_depth_inputs_in_their_canonical_form(tmp_path: Path) -> None:
    # OV-2934: per-record depth_track_files followed the request unchanged, a row per source record, so the new
    # drawing of one record was refused at Generate. The region carries them as depth_tracks, as a Session stores them.
    first, second = tmp_path / "a.tsv", tmp_path / "b.tsv"
    first.write_text("".join(f"TESTA\t{position}\t{position % 5}\n" for position in range(1, 3001)))
    second.write_text("".join(f"TESTB\t{position}\t{position % 7}\n" for position in range(1, 3001)))
    source = LinearDiagramRequest(
        records=[RecordInput(GenBankInputSource(TWO_RECORDS), record_key="pair", cardinality=RecordCardinality.ALL)],
        options=LinearDiagramOptions(depth_track_files=[[str(first)], [str(second)]], depth_track_heights=[12]),
    )
    region = derive_region_request(source, [RegionSelection("pair:2", 1, 50)])
    options = region.request.options
    assert options.depth_track_files is None and options.depth_track_heights is None
    [track] = options.depth_tracks
    assert (track.source, track.height) == ((str(second),), 12)
    output = replace(region.request.output, output_directory=tmp_path / "out")
    assert all(path.is_file() for path in render_request(replace(region.request, output=output)).output_paths)


def test_a_row_of_every_record_of_a_file_is_pinned_by_index(tmp_path: Path) -> None:
    built = build_session_document(
        LinearDiagramRequest(
            records=[RecordInput(GenBankInputSource(TWO_RECORDS), selector=RecordSelector("#1", None, 0), record_key="pair")]
        )
    )
    document = embedded_session(built.to_dict(), built.resources.sources)
    document["drawings"][0]["renderRequest"]["records"][0].update(cardinality="all", selector=None)
    with materialize_session(load_session_mapping(document), output_directory=tmp_path / "out") as materialized:
        region = derive_region_drawing(materialized, [RegionSelection("pair:2", 1, 20)])
    [record] = region.drawing.request.records
    assert (record.record_key, record.selector.record_index) == ("pair:2", 1)


def test_a_crop_of_a_record_of_a_file_is_stated_as_the_web_writes_it() -> None:
    # A card of a file of two records, with a record gap: each crop names its
    # record in its selector, and the drawing, whose records take a row each,
    # states no layout (OV-2464).
    source = LinearDiagramRequest(
        records=[RecordInput(GenBankInputSource(TWO_RECORDS), record_key="pair", cardinality=RecordCardinality.ALL)],
        layout=LinearMultiRecordOptions(record_gap_px=40),
    )
    request = derive_region_request(source, [RegionSelection("pair:1", 2, 30), RegionSelection("pair:2", 5, 40)]).request
    assert request.layout is None
    assert [record.selector.record_index for record in request.records] == [0, 1]
    stated = build_session_document(request).to_dict()["drawings"][0]["renderRequest"]
    assert stated["layout"] == {}
    assert [(record["selector"] is not None, len(record["windows"])) for record in stated["records"]] == [
        (True, 1),
        (True, 1),
    ]


def test_feature_edits_and_annotations_inside_the_region_are_carried(materialize) -> None:
    plain = _mito_circular()
    catalog = resolve_request_records(plain).provenance[0].source_feature_catalog
    assert catalog
    inside = next(feature for feature in catalog if feature.location_parts[0][0] >= 1000 and feature.location_parts[-1][1] <= 2000)
    outside = next(feature for feature in catalog if feature.location_parts[0][0] >= 10000)
    annotations = AnnotationOptions(
        sets=(
            AnnotationSet(
                id="marks",
                annotations=(
                    RegionAnnotation("in-feature", FeatureIdentitySpan("mito", inside.biological_feature_id)),
                    RegionAnnotation("out-feature", FeatureIdentitySpan("mito", outside.biological_feature_id)),
                    RegionAnnotation("in-span", CoordinateSpan(None, 1200, 1300)),
                    RegionAnnotation("edge-error", CoordinateSpan(None, 500, 1500, out_of_bounds="error")),
                    RegionAnnotation("wrap", CoordinateSpan(None, 16000, 100, wraps_origin=True)),
                    RegionAnnotation("by-id", CoordinateSpan(RecordSelector("NC_012920.1", "NC_012920.1", None), 1100, 1150)),
                ),
            ),
        )
    )
    source = _mito_circular(
        annotations=annotations,
        feature_overrides=(
            FeatureOverride("mito", inside.biological_feature_id, label_text="kept"),
            FeatureOverride("mito", outside.biological_feature_id, label_text="dropped"),
        ),
    )
    region = derive_region_drawing(materialize(source), [RegionSelection("mito", 1000, 2000)])
    options = region.drawing.request.options
    assert [row.label_text for row in options.feature_overrides] == ["kept"]
    [marks] = options.annotations.sets
    assert [item.id for item in marks.annotations] == ["in-feature", "in-span", "by-id"]
    assert marks.annotations[2].target.record.record_id == "NC_012920.1"
    assert "Annotation 'wrap' (crosses the origin)." in region.dropped
    assert "2 annotation(s) outside the regions." in region.dropped


def test_comparison_tables_are_not_carried(materialize) -> None:
    examples = REPO / "examples"
    source = LinearDiagramRequest(
        records=[
            RecordInput(GenBankInputSource(examples / "MjeNMV.gb"), record_key="a"),
            RecordInput(GenBankInputSource(examples / "MelaMJNV.gb"), record_key="b"),
        ],
        options=LinearDiagramOptions(blast_files=[str(examples / "MjeNMV.MelaMJNV.tblastx.out")]),
    )
    region = derive_region_drawing(
        materialize(source), [RegionSelection("a", 1, 30000), RegionSelection("b", 1, 30000)]
    )
    assert region.drawing.request.options.blast_files is None
    assert region.drawing.request.options.linear_comparisons is None
    assert "The comparison tables (they use the coordinates of the whole records)." in region.dropped


def test_a_losat_search_pairs_the_windows_of_the_drawn_records() -> None:
    from gbdraw.api import LosatSearchOptions

    examples = REPO / "examples"
    source = LinearDiagramRequest(
        records=[
            RecordInput(GenBankInputSource(examples / "MjeNMV.gb"), record_key="a"),
            RecordInput(GenBankInputSource(examples / "MelaMJNV.gb"), record_key="b"),
        ],
        options=LinearDiagramOptions(losat_search=LosatSearchOptions(program="tlosatx", pairs=[(0, 1)])),
    )
    request = derive_region_request(
        source, [RegionSelection("a", 1, 3000), RegionSelection("a", 9001, 12000), RegionSelection("b", 1, 3000)]
    ).request
    # Record a is drawn in two windows (units 0 and 1); each is searched against record b (unit 2).
    assert list(request.options.losat_search.pairs) == [(0, 2), (1, 2)]


@pytest.mark.parametrize(
    ("selections", "options", "message"),
    [
        ([], {}, "at least one region"),
        ([RegionSelection("other", 1, 10)], {}, "no record 'other'"),
        ([RegionSelection("mito", 1, 10)], {"margin": -1}, "margin"),
    ],
)
def test_invalid_regions_are_refused(materialize, selections, options, message) -> None:
    with pytest.raises(ValidationError, match=message):
        derive_region_drawing(materialize(_mito_circular()), selections, **options)


def test_a_circular_region_drawing_takes_whole_records_or_one_range(materialize) -> None:
    source = LinearDiagramRequest(
        records=[RecordInput(GenBankInputSource(TWO_RECORDS), record_key="pair", cardinality=RecordCardinality.ALL)]
    )
    with pytest.raises(CopyRefused, match="several whole records, or one record or range alone") as refused:
        derive_region_drawing(
            materialize(source),
            [RegionSelection("pair:1", 1, 10), RegionSelection("pair:2", 1, 10)],
            mode="circular",
        )
    assert refused.value.reason == "CIRCULAR_WHOLE_RECORDS"


def _circular_records(tmp_path: Path, big: int, small: int) -> list[RecordInput]:
    """Two circular records, BIG and SMALL (record keys ``pair:1`` and ``pair:2``), in one GenBank file."""
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

    path = tmp_path / f"records_{big}_{small}.gb"
    SeqIO.write(
        [
            SeqRecord(
                Seq("ACGTTGCA" * (length // 8)), id=name, name=name, description=name,
                annotations={"molecule_type": "DNA", "topology": "circular"},
            )
            for name, length in (("BIG", big), ("SMALL", small))
        ],
        path,
        "genbank",
    )
    return [RecordInput(GenBankInputSource(path), record_key="pair", cardinality=RecordCardinality.ALL)]


def _circular_canvas_of_50_and_5_kb(tmp_path: Path, **options: Any) -> CircularDiagramRequest:
    """A Circular drawing of two circular records, 50 kb and 5 kb: each draws its GC content and ticks at its own
    length (Auto window 1,000 and 500 bp, scale interval 5,000 and 1,000 bp)."""
    return CircularDiagramRequest(
        records=_circular_records(tmp_path, 50_000, 5_000), options=CircularDiagramOptions(**options)
    )


def test_a_circular_record_compares_its_own_auto_window_and_scale_interval(tmp_path: Path) -> None:
    # Each record of a Circular drawing draws at its own length: the 5 kb record with Auto window 500 bp and scale
    # interval 1,000 bp, not the 50 kb record's 1,000 bp and 5,000 bp. A drawing of the whole 5 kb record has the same
    # Auto values, so its hand-set values stay (OV-3231: the scale interval follows the same rule).
    source = _circular_canvas_of_50_and_5_kb(
        tmp_path, window=300, step=30, config_overrides={"objects.scale.interval": 2_000}
    )
    region = derive_region_request(source, [RegionSelection("pair:2", 1, 5_000)])
    assert region.mode == "circular"
    assert region.adaptation.reset == ()
    assert {key: region.adaptation.kept[key] for key in ("window", "step", "objects.scale.interval")} == {
        "window": 300, "step": 30, "objects.scale.interval": 2_000,
    }
    assert (region.request.options.window, region.request.options.step) == (300, 30)

    # The 50 kb record's own Auto values change at 4 kb: they return to Auto, the 4 kb record's values shown.
    region = derive_region_request(source, [RegionSelection("pair:1", 1, 4_000)], mode="circular")
    assert {item.setting: (item.source_auto, item.target_auto) for item in region.adaptation.reset} == {
        "window": (1_000, 400), "step": (100, 40), "objects.scale.interval": (5_000, 1_000),
    }


def _gene_density() -> tuple[Any, ...]:
    from gbdraw.analysis.feature_density import FeatureDensityTrack
    from gbdraw.features.query import FeatureQuery

    return (FeatureDensityTrack("d", FeatureQuery("gene")),)


def test_a_circular_region_compares_the_feature_density_window_of_the_canvas(tmp_path: Path) -> None:
    # The records of one Circular canvas share one feature density window, the longest record's (1,000 bp); the
    # whole 5 kb record drawn alone takes 500 bp, so a hand-set window and step the density track reads return to
    # Auto, and the reset names the density track's values.
    source = _circular_canvas_of_50_and_5_kb(tmp_path, window=300, step=30, feature_density_tracks=_gene_density())
    region = derive_region_request(source, [RegionSelection("pair:2", 1, 5_000)])
    assert region.mode == "circular"
    assert {item.setting: (item.source_auto, item.target_auto) for item in region.adaptation.reset} == {
        "window": (1_000, 500), "step": (100, 50),
    }
    # A track with its own window and step reads neither: the hand-set values stay.
    from gbdraw.analysis.feature_density import FeatureDensityTrack
    from gbdraw.features.query import FeatureQuery

    own = (FeatureDensityTrack("d", FeatureQuery("gene"), window=2_000, step=200),)
    source = _circular_canvas_of_50_and_5_kb(tmp_path, window=300, step=30, feature_density_tracks=own)
    assert derive_region_request(source, [RegionSelection("pair:2", 1, 5_000)]).adaptation.reset == ()


@pytest.mark.parametrize(("enabled", "reset"), [(True, {"window": (1_000, 500), "step": (100, 50)}), (False, {})])
def test_a_circular_region_compares_the_density_window_only_of_drawn_density_tracks(
    tmp_path: Path, enabled: bool, reset: dict[str, tuple[int, int]]
) -> None:
    # A stated stack draws only the feature density tracks its enabled slots name: with the slot disabled, no track
    # reads the canvas's shared density window, so the hand-set window and step stay (the GC content window of the
    # 5 kb record is 500 bp in both drawings).
    from gbdraw.api import CircularRequestTrackOptions, CircularTrackSlot

    slots = (
        CircularTrackSlot("features", "features"),
        CircularTrackSlot("density_d", "feature_density", enabled=enabled, params={"track": "d"}),
        CircularTrackSlot("gc_content", "gc_content"),
    )
    source = _circular_canvas_of_50_and_5_kb(
        tmp_path, window=300, step=30, feature_density_tracks=_gene_density(),
        tracks=CircularRequestTrackOptions(circular_track_slots=slots),
    )
    region = derive_region_request(source, [RegionSelection("pair:2", 1, 5_000)])
    assert {item.setting: (item.source_auto, item.target_auto) for item in region.adaptation.reset} == reset


def test_a_region_of_a_circular_batch_compares_each_diagrams_own_size_class(tmp_path: Path) -> None:
    # OV-3253: each diagram of a batch takes the size class of its own record. The 5 kb diagram's Auto label font is
    # the short one, as is that of a drawing of the whole 5 kb record, so the hand-set font stays; the 300 kb
    # diagram's is the long one, so a drawing of 5 kb of it returns the font to Auto.
    from gbdraw.api.requests import CircularBatchOutputPolicy, CircularBatchRequest

    batch = CircularBatchRequest(
        records=_circular_records(tmp_path, 300_000, 5_000),
        options=CircularDiagramOptions(config_overrides={"labels.font_size.short": 11, "labels.font_size.long": 11}),
        output_policy=CircularBatchOutputPolicy(output_prefix=str(tmp_path / "o")),
    )
    region = derive_region_request(batch, [RegionSelection("pair:2", 1, 5_000)])
    assert region.adaptation.reset == ()
    overrides = region.request.options.config_overrides
    assert {key: overrides[key] for key in ("labels.font_size.short", "labels.font_size.long")} == {
        "labels.font_size.short": 11, "labels.font_size.long": 11,
    }
    region = derive_region_request(batch, [RegionSelection("pair:1", 1, 5_000)], mode="circular")
    assert [(item.setting, item.source_auto, item.target_auto) for item in region.adaptation.reset] == [
        ("labels.font_size", 8.0, 14.0)
    ]


@pytest.mark.parametrize("kind", ["batch", "canvas"])
@pytest.mark.parametrize(
    "leaves",
    [
        {"labels.font_size.short": 10, "labels.font_size.long": 6},
        {"labels.font_size.long": 6},
        {"labels.font_size.short": 10},
    ],
    ids=["both", "long-only", "short-only"],
)
def test_a_size_reset_names_the_hand_set_value_of_the_compared_diagrams_size_class(
    tmp_path: Path, kind: str, leaves: dict[str, int]
) -> None:
    # OV-3254: the 5 kb diagram of a batch draws the label font of the short size class, the 300 kb one that of the
    # long class; a canvas of both draws the long class's. A new drawing names the hand-set value the diagram it comes
    # from drew, whether the font returns to Auto or is kept, in the Python API and in the Web's Returned-to-Auto
    # list; with sizes not adapted, that value is kept. OV-3263: where only one class is set by hand, the diagram of
    # the other drew its Auto value, and the one hand-set value is named, never an Auto value.
    from gbdraw.api.requests import CircularBatchRequest, RenderOutputRequest

    # One input and one output per record, as the Web holds a batch.
    path = _circular_records(tmp_path, 300_000, 5_000)[0].source.path
    records = [
        RecordInput(GenBankInputSource(path), selector=RecordSelector(f"#{index + 1}", None, index), record_key=key)
        for index, key in enumerate(("big", "small"))
    ]
    options = CircularDiagramOptions(config_overrides=leaves)
    source: DiagramRequest = (
        CircularBatchRequest(records=records, options=options, outputs=(RenderOutputRequest("o1"), RenderOutputRequest("o2")))
        if kind == "batch"
        else CircularDiagramRequest(records=records, options=options)
    )
    only = next(iter(leaves.values()))
    hand_set_long = leaves.get("labels.font_size.long", only)
    hand_set = leaves.get("labels.font_size.short", only) if kind == "batch" else hand_set_long
    small = [RegionSelection("small", 1, 5_000)]
    region = derive_region_request(source, small, mode="linear")
    assert [(item.setting, item.explicit) for item in region.adaptation.reset] == [("labels.font_size", hand_set)]
    kept = derive_region_request(source, small, mode="linear", adapt_sizes=False).adaptation
    assert (kept.reset, kept.kept["labels.font_size"]) == ((), hand_set)
    # The Web draws part of a Circular record in Linear.
    reply = _web_region(source, [{"recordKey": "small", "start": 1, "end": 4_000}], tmp_path)[2]
    assert reply["mode"] == "linear"
    assert [(item["setting"], item["explicit"]) for item in reply["returnedToAuto"]] == [("labels.font_size", hand_set)]
    # The whole 5 kb record in Circular: kept from the batch (its diagram's Auto is the new drawing's), returned to
    # Auto from the canvas; either way the hand-set value is named.
    circular = derive_region_request(source, small, mode="circular").adaptation
    named = {**circular.kept, **{item.setting: item.explicit for item in circular.reset}}
    assert (bool(circular.reset), named["labels.font_size"]) == (kind == "canvas", hand_set)
    # From both diagrams of the batch, which may draw different values: the first diagram's, in the source's order.
    both = derive_region_request(source, [RegionSelection("big", 1, 5_000), *small], mode="linear")
    assert [(item.setting, item.explicit) for item in both.adaptation.reset] == [("labels.font_size", hand_set_long)]


def test_each_diagram_of_a_circular_batch_draws_its_density_track_at_its_own_window(cfg, tmp_path: Path) -> None:
    # The renderer's side of the batch comparison of the density window (the test below): the 50 kb diagram samples
    # per 1 kb, the 5 kb one per 500 bp (the window record_auto_values gives each record of a batch); a canvas of both
    # samples per 1 kb.
    import re

    from gbdraw.api import render_request
    from gbdraw.api.requests import CircularBatchOutputPolicy, CircularBatchRequest, RenderOutputRequest

    records = _circular_records(tmp_path, 50_000, 5_000)
    options = CircularDiagramOptions(feature_density_tracks=_gene_density())
    batch = CircularBatchRequest(
        records=records, options=options, output_policy=CircularBatchOutputPolicy(output_prefix=str(tmp_path / "batch"))
    )
    canvas = CircularDiagramRequest(
        records=records,
        options=options,
        output=RenderOutputRequest("canvas", output_directory=str(tmp_path), formats=("svg",)),
    )
    windows = [
        set(re.findall(r"gene per ([0-9.]+ k?bp)", Path(path).read_text()))
        for request in (batch, canvas)
        for path in render_request(request).output_paths
    ]
    extent = DrawnExtent("circular", (50_000, 5_000), density_window_settings=("window",), separate_records=True)
    assert [values["feature_density.window"] for values in record_auto_values(extent, cfg)] == [1_000, 500]
    assert windows == [{"1 kbp"}, {"500 bp"}, {"1 kbp"}]


def test_a_region_of_a_circular_batch_compares_each_diagrams_own_density_window(tmp_path: Path) -> None:
    # In separate diagrams each record draws its feature density track at its own length (500 bp for 5 kb): the
    # hand-set window and step stay.
    from gbdraw.api.requests import CircularBatchOutputPolicy, CircularBatchRequest

    canvas = _circular_canvas_of_50_and_5_kb(tmp_path, window=300, step=30, feature_density_tracks=_gene_density())
    batch = CircularBatchRequest(
        records=canvas.records, options=canvas.options, output_policy=CircularBatchOutputPolicy(output_prefix=str(tmp_path / "o"))
    )
    region = derive_region_request(batch, [RegionSelection("pair:2", 1, 5_000)])
    assert region.adaptation.reset == ()
    assert (region.request.options.window, region.request.options.step) == (300, 30)


def test_a_linear_region_of_circular_records_compares_each_records_own_auto_window(tmp_path: Path) -> None:
    # The records of a Linear drawing share the longest record's Auto window (1,000 bp at 20 kb); the 5 kb record
    # drew its GC content with 500 bp in the Circular source, so a hand-set window returns to Auto.
    source = _circular_canvas_of_50_and_5_kb(tmp_path, window=300, step=30)
    region = derive_region_request(source, [RegionSelection("pair:1", 1, 20_000), RegionSelection("pair:2", 1, 5_000)])
    assert region.mode == "linear"
    reset = {item.setting: (item.source_auto, item.target_auto) for item in region.adaptation.reset}
    # The two source records differ: no one source value to name.
    assert reset == {"window": (None, 1_000), "step": (None, 100)}
    # From the 50 kb record alone the Auto window is the same.
    region = derive_region_request(source, [RegionSelection("pair:1", 1, 20_000)])
    assert region.adaptation.reset == ()


def test_circular_track_widths_follow_the_rule(materialize) -> None:
    from gbdraw.api import CircularRequestTrackOptions, CircularTrackSlot, ScalarSpec

    slots = (
        CircularTrackSlot("features", "features", width=ScalarSpec(30.0, "px")),
        CircularTrackSlot("gc_content", "gc_content", width=ScalarSpec(60.0, "px")),
    )
    source = _mito_circular(tracks=CircularRequestTrackOptions(circular_track_slots=slots))
    region = derive_region_drawing(materialize(source), [RegionSelection("mito", 1, 16000)], mode="circular")
    assert region.adaptation.reset == ()
    kept_slots = region.drawing.request.options.tracks.circular_track_slots
    # The request encoder writes a renderer by the planner's name, so the alias
    # gc_content reads back as dinucleotide_content (OV-653), and each row with
    # the placement the Tuck-in track type draws it with, as the Web writes it
    # (the features row inside, in the inside lane); the widths stay.
    assert [replace(slot) for slot in kept_slots] == [
        replace(slots[0], side="inside", params={"lane_direction": "inside"}),
        replace(slots[1], renderer="dinucleotide_content", side="inside"),
    ]


def _mito_depth_source(tmp_path: Path, *depth_slots: Any, **depth_track: Any) -> CircularDiagramRequest:
    """The human mtDNA drawn in Circular with one Depth series and a Percent GC axis whose tick font is set by hand,
    as the Web and the CLI state the Percent mode: a config override."""
    from gbdraw.api import CircularRequestTrackOptions, CircularTrackSlot

    depth = tmp_path / "depth.tsv"
    depth.write_text("".join(f"NC_012920.1\t{position}\t{position % 9}\n" for position in range(1, 16570)))
    slots = (
        CircularTrackSlot("features", "features"),
        *depth_slots,
        CircularTrackSlot("gc_content", "gc_content"),
    )
    return _mito_circular(
        depth_tracks=(DepthTrackInput(source=str(depth), **depth_track),),
        config_overrides={"objects.gc_content.mode": "percent", "objects.gc_content.tick_font_size": 7},
        tracks=CircularRequestTrackOptions(circular_track_slots=slots) if depth_slots else None,
    )


def _gc_font_adaptation(region: Any) -> tuple[Any, ...]:
    kept = region.adaptation.kept.get("objects.gc_content.tick_font_size")
    reset = [
        (item.explicit, item.source_auto, item.target_auto)
        for item in region.adaptation.reset
        if item.setting == "objects.gc_content.tick_font_size"
    ]
    return ("kept", kept) if kept is not None else ("reset", *reset)


def test_a_region_compares_the_gc_axis_font_the_source_draws_beside_a_narrow_depth_row(tmp_path: Path) -> None:
    # OV-2877: a Percent GC axis without its own font is drawn in the font of the first Depth row
    # (CircularScalarAxes.gc_tick_font_size); a 20 px row draws 5 px, the Linear GC axis 8 px, so the hand-set 7 px
    # returns to Auto. The Percent mode and the row's width come from the source's own settings.
    from gbdraw.api import CircularTrackSlot, ScalarSpec

    source = _mito_depth_source(tmp_path, CircularTrackSlot("depth", "depth", width=ScalarSpec(20.0, "px")))
    region = derive_region_request(source, [RegionSelection("mito", 12337, 14148)])
    assert _gc_font_adaptation(region) == ("reset", (7, 5.0, 8.0))


def test_a_region_compares_the_gc_axis_font_of_the_depth_series_own_font(tmp_path: Path) -> None:
    # A Depth series' own tick font is the font the Percent GC axis takes, at any row width.
    source = _mito_depth_source(tmp_path, tick_font_size=12)
    linear = derive_region_request(source, [RegionSelection("mito", 12337, 14148)])
    assert _gc_font_adaptation(linear) == ("reset", (7, 12.0, 8.0))
    # A whole-record Circular drawing draws the same Depth series beside its GC axis: the size is kept.
    whole = derive_region_request(source, [RegionSelection("mito", 1, 16569)])
    assert whole.mode == "circular"
    assert _gc_font_adaptation(whole) == ("kept", 7)


def test_a_region_compares_the_gc_axis_font_of_the_first_depth_row_of_the_stack(tmp_path: Path) -> None:
    # The first Depth row of the stack draws series 1 at a share of the radius (0.05 of 390 px: 19.5 px draws 5 px);
    # the Depth row of series 0 after it (60 px) would draw 8 px, the Linear GC axis's size.
    from gbdraw.api import CircularTrackSlot, ScalarSpec

    source = _mito_depth_source(
        tmp_path,
        CircularTrackSlot("depth_2", "depth", width=ScalarSpec(0.05, "factor"), params={"track_index": 1}),
        CircularTrackSlot("depth", "depth", width=ScalarSpec(60.0, "px")),
    )
    [series] = source.options.depth_tracks
    source = replace(source, options=replace(source.options, depth_tracks=(series, series)))
    region = derive_region_request(source, [RegionSelection("mito", 12337, 14148)])
    assert _gc_font_adaptation(region) == ("reset", (7, 5.0, 8.0))


def _adaptation_of(region: Any) -> tuple[Any, ...]:
    reset = [(item.setting, item.explicit, item.source_auto, item.target_auto) for item in region.adaptation.reset]
    return (dict(region.adaptation.kept), reset)


def test_circular_track_slots_given_as_strings_adapt_like_typed_slots(tmp_path: Path) -> None:
    # OV-2935: the CLI spelling of a slot ("id:renderer@width=20px") and the typed slot are one drawing; the Depth row's
    # hand-set width is reset in a Linear drawing, and the widths are kept in a whole-record Circular one, in both.
    from gbdraw.api import CircularRequestTrackOptions, CircularTrackSlot, ScalarSpec

    typed = (
        CircularTrackSlot("features", "features", width=ScalarSpec(30.0, "px")),
        CircularTrackSlot("depth", "depth", width=ScalarSpec(20.0, "px")),
        CircularTrackSlot("gc_content", "gc_content", width=ScalarSpec(60.0, "px")),
    )
    strings = ("features:features@width=30px", "depth:depth@width=20px", "gc_content:gc_content@width=60px")
    depth = tmp_path / "depth.tsv"
    depth.write_text("".join(f"NC_012920.1\t{position}\t{position % 9}\n" for position in range(1, 16570)))

    def derive(slots: Any, selection: RegionSelection, mode: str) -> Any:
        source = _mito_circular(
            depth_tracks=(DepthTrackInput(source=str(depth)),),
            tracks=CircularRequestTrackOptions(circular_track_slots=slots),
        )
        return derive_region_request(source, [selection], mode=mode)

    for selection, mode in ((RegionSelection("mito", 12337, 14148), "linear"), (RegionSelection("mito", 1, 16000), "circular")):
        from_typed = derive(typed, selection, mode)
        from_strings = derive(strings, selection, mode)
        assert _adaptation_of(from_strings) == _adaptation_of(from_typed)
        assert from_typed.adaptation.kept or from_typed.adaptation.reset
    linear = derive(strings, *(RegionSelection("mito", 12337, 14148), "linear"))
    assert {item.setting for item in linear.adaptation.reset} >= {"circularSlot.depth.width", "circularSlot.features.width"}
    whole = derive(strings, RegionSelection("mito", 1, 16000), "circular")
    assert whole.adaptation.kept["circularSlot.features.width"] == 30.0
    slots = whole.request.options.tracks.circular_track_slots
    assert [(slot.id, slot.width) for slot in slots] == [(slot.id, slot.width) for slot in typed]


# The request-level core and the Worker helper of New drawing from a region.


def test_the_drawing_derivation_is_the_request_core(materialize) -> None:
    from gbdraw.session import session_to_request

    source = _mito_circular(config_overrides={"canvas.circular.track_type": "middle"})
    materialized = materialize(source)
    selection = [RegionSelection("mito", 100, 900)]
    drawing = derive_region_drawing(materialized, selection)
    core = derive_region_request(session_to_request(materialized), selection)
    assert (core.request, core.mode, core.adaptation) == (drawing.drawing.request, "linear", drawing.adaptation)
    assert [(item.kind, item.items) for item in core.not_carried] == [
        ("OTHER_MODE_SETTINGS", ("canvas.circular.track_type",))
    ]
    assert drawing.dropped == ("Circular-only settings: canvas.circular.track_type.",)


@pytest.mark.parametrize(("start", "end"), [(16000, 16570), (0, 200)])
def test_a_region_outside_the_record_names_the_record_bounds(materialize, start: int, end: int) -> None:
    from gbdraw.web_support.error_adapter import serialize_web_error

    with pytest.raises(ValidationError, match=r"is outside 1\.\.16569") as refusal:
        derive_region_drawing(materialize(_mito_circular()), [RegionSelection("mito", start, end)])
    assert refusal.value.diagnostic == {"code": "REGION_INVALID", "field": "region", "reason": "RECORD_BOUNDS"}
    shown = serialize_web_error(refusal.value, operation="deriveRegionDrawing", stage="helper")
    assert (shown["code"], shown["context"]) == ("REGION_INVALID", {"field": "region", "reason": "RECORD_BOUNDS"})


def test_a_region_across_the_origin_of_a_circular_record_is_one_window(materialize) -> None:
    # D-34: a region whose start is after its end runs across the origin of a circular record; it is drawn as one window.
    from gbdraw.io.regions import RecordWindow

    [record] = derive_region_request(_mito_circular(), [RegionSelection("mito", 16000, 200)]).request.records
    assert record.windows == (RecordWindow(16000, 200),)
    assert record.display.is_circular is True
    derived = derive_region_drawing(materialize(_mito_circular()), [RegionSelection("mito", 16000, 200)])
    assert derived.drawing is not None


@pytest.mark.parametrize(
    ("regions", "margin", "windows"),
    [
        ([(16000, 200)], 100, [(15900, 300)]),
        ([(16000, 200), (150, 400)], 0, [(16000, 400)]),
        ([(16000, 200), (16400, 16569), (1, 100)], 0, [(16000, 200)]),
        ([(16000, 200), (5000, 6000)], 0, [(16000, 200), (5000, 6000)]),
        ([(16000, 200)], 8500, []),
        ([(1, 100), (16400, 16569)], 0, [(1, 100), (16400, 16569)]),
    ],
    ids=["margin", "joined-after", "inside", "two-windows", "whole-turn", "no-crossing-stays-apart"],
)
def test_regions_across_the_origin_join_round_the_circle(regions, margin: int, windows) -> None:
    from gbdraw.io.regions import RecordWindow

    [record] = derive_region_request(
        _mito_circular(), [RegionSelection("mito", start, end) for start, end in regions], margin=margin
    ).request.records
    assert [(window.start, window.end) for window in record.windows] == windows
    assert all(isinstance(window, RecordWindow) for window in record.windows)


ORIGIN_CROSSING = json.loads(
    (REPO / "tests" / "fixtures" / "region_origin_crossing_vectors.json").read_text(encoding="utf-8")
)["cases"]


@pytest.mark.parametrize("case", ORIGIN_CROSSING, ids=lambda case: case["name"])
def test_python_draws_across_the_origin_exactly_the_spans_the_web_says_cross_it(case: dict[str, Any]) -> None:
    """The origin-crossing twin (tools/twins.json): tests/web/region-axis.test.mjs reads the same vectors."""
    from gbdraw.api import RecordDisplayOptions
    from gbdraw.api.request_render import plan_request

    axis = case["axisSource"]
    request = _mito_circular(record={
        "display": RecordDisplayOptions(start_coordinate=axis["anchorBase"]),
        "presentation": RecordPresentation(reverse_complement=axis["step"] == -1),
    })
    # The vector's axis is the one Python writes for this record and display.
    [drawn] = plan_request(request).build()._gbdraw_track_slot_geometry["records"]
    assert drawn["axis"]["source"] == axis
    span = case["sourceSpan"]
    selection = [RegionSelection("mito", span["start"], span["end"])]
    [record] = derive_region_request(request, selection).request.records
    if case["pythonOutcome"] == "acrossOrigin":
        # D-34: Python draws the span the Web says crosses the origin as one window across it.
        assert (record.windows[0].start, record.windows[0].end) == (span["start"], span["end"])
        assert record.windows[0].crosses_origin
        return
    assert case["pythonOutcome"] == "withinRecord"
    whole = (span["start"], span["end"]) == (1, axis["sourceLength"])
    assert (record.windows == ()) if whole else ((record.windows[0].start, record.windows[0].end) == (span["start"], span["end"]))


def test_a_start_after_the_end_of_a_linear_record_is_worded_without_the_origin(tmp_path: Path) -> None:
    """A linear record has no origin to cross: its refusal names the order only."""
    from gbdraw.api import RecordDisplayOptions
    from gbdraw.api.region_drawing import StartAfterEndRegion

    linear = _mito_circular(record={"display": RecordDisplayOptions(is_circular=False)})
    with pytest.raises(StartAfterEndRegion) as refusal:
        derive_region_request(linear, [RegionSelection("mito", 16000, 200)])
    assert refusal.value.diagnostic == {"code": "REGION_INVALID", "field": "region", "reason": "START_AFTER_END"}
    assert "origin" not in str(refusal.value)
    reply = _web_region(linear, [{"recordKey": "mito", "start": 16000, "end": 200}], tmp_path)[2]
    assert reply == {"status": "refused", "reason": "START_AFTER_END", "recordKey": "mito", "start": 16000, "end": 200}


def _web_source(request: DiagramRequest) -> tuple[dict[str, Any], dict[str, str]]:
    from gbdraw.session_request_codec import encode_canonical_request

    encoded = encode_canonical_request(request)
    return encoded.payload, {resource.resource_id: str(resource.source_path) for resource in encoded.resources}


def _web_region(request: DiagramRequest, regions: list[dict[str, Any]], tmp_path: Path, *, adapt_sizes: bool = True):
    from gbdraw.web_support.region_drawing import derive_web_region_drawing_json

    payload, paths = _web_source(request)
    reply = json.loads(derive_web_region_drawing_json(
        json.dumps(payload), json.dumps(paths), str(tmp_path / "out"), json.dumps(regions), json.dumps(adapt_sizes),
        json.dumps(NEW_DRAWING),
    ))
    return payload, paths, reply


# The copy the Web's dialog sends by default: a new drawing, keeping the settings, of the mode Python chooses.
NEW_DRAWING = {"into": "new", "settings": "keep", "mode": None}


def test_the_web_helper_derives_one_record_of_a_circular_drawing(tmp_path: Path) -> None:
    from gbdraw.session_request_codec import decode_canonical_request

    source = _mito_circular(config_overrides={"labels.font_size.short": 16, "labels.font_size.long": 16})
    payload, paths, reply = _web_region(source, [{"recordKey": "mito", "start": 100, "end": 900}], tmp_path)
    assert (reply["status"], reply["mode"]) == ("derived", "linear")
    request = reply["renderRequest"]
    # The new drawing names the source's resource: the same file, no new upload.
    assert request["records"][0]["source"] == payload["records"][0]["source"]
    assert request["records"][0]["windows"][0]["start"] == 100
    assert [item["setting"] for item in reply["returnedToAuto"]] == ["labels.font_size"]
    assert reply["returnedToAuto"][0]["explicit"] == 16
    decoded = decode_canonical_request(request, resource_paths=paths, output_directory=tmp_path / "out")
    assert isinstance(decoded, LinearDiagramRequest)
    kept = _web_region(
        source, [{"recordKey": "mito", "start": 100, "end": 900}], tmp_path, adapt_sizes=False
    )[2]
    assert kept["returnedToAuto"] == []


def test_the_web_helper_keeps_a_whole_circular_record_circular(tmp_path: Path) -> None:
    reply = _web_region(_mito_circular(), [{"recordKey": "mito", "start": 1, "end": 16569}], tmp_path)[2]
    assert (reply["status"], reply["mode"], reply["renderRequest"]["mode"]) == ("derived", "circular", "circular")


def test_the_web_helper_draws_two_records_in_one_linear_drawing(tmp_path: Path) -> None:
    source = LinearDiagramRequest(
        records=[RecordInput(GenBankInputSource(TWO_RECORDS), record_key="pair", cardinality=RecordCardinality.ALL)],
    )
    payload, _paths, reply = _web_region(
        source, [{"recordKey": "pair:1", "start": 1, "end": 40}, {"recordKey": "pair:2", "start": 1, "end": 40}], tmp_path
    )
    assert (reply["status"], reply["mode"]) == ("derived", "linear")
    records = reply["renderRequest"]["records"]
    assert [record["recordKey"] for record in records] == ["pair:1", "pair:2"]
    # The records of one file name one resource, the source's, as the Web writes the records of one File (OV-3533).
    source_id = payload["records"][0]["source"]["resourceId"]
    assert [record["source"]["resourceId"] for record in records] == [source_id, source_id]
    assert reply["resourceSources"] == {source_id: source_id}


def test_the_web_helper_copies_the_records_of_one_file_onto_one_circular_card(tmp_path: Path) -> None:
    # OV-3533: a Circular copy of whole records of one file names that file once, so the Web reads one File card (its
    # records drawn as the source drew them), not a card per record.
    whole = [{"recordKey": "pair:1", "start": 1, "end": 4000}, {"recordKey": "pair:2", "start": 1, "end": 4000}]
    payload, _paths, reply = _web_copy(_vnig_like_canvas(), whole, tmp_path, NEW_DRAWING)
    assert (reply["status"], reply["mode"]) == ("derived", "circular")
    source_id = payload["records"][0]["source"]["resourceId"]
    assert {record["source"]["resourceId"] for record in reply["renderRequest"]["records"]} == {source_id}
    assert reply["resourceSources"] == {source_id: source_id}


def _six_record_file(tmp_path: Path) -> Path:
    """One GenBank file of six circular 4 kb records, RECD1..RECD6."""
    text = TWO_RECORDS.read_text().split("//\n")[0] + "//\n"
    path = tmp_path / "six.gb"
    path.write_text("".join(text.replace("TESTA", f"RECD{number}") for number in range(1, 7)))
    return path


@pytest.mark.parametrize(
    ("positions", "chosen", "expected"),
    [
        # Places of its own, as the Gallery's Vnig canvas names them: #3 and #4 share its second row.
        (("#1@1", "#2@1", "#3@2", "#4@2", "#5@2", "#6@2"), (3, 4), ("#1@1", "#2@1")),
        (("#1@1", "#2@1", "#3@2", "#4@2", "#5@2", "#6@2"), (1, 3), ("#1@1", "#2@2")),
        # No places: the drawer's own grid of six (three a row) draws #3 and #4 on two rows, #1 and #2 on one.
        (None, (3, 4), ("#1@1", "#2@2")),
        (None, (1, 2), ("#1@1", "#2@1")),
    ],
)
def test_a_circular_copy_of_whole_records_keeps_the_rows_the_source_draws_them_on(
    tmp_path: Path, positions: tuple[str, ...] | None, chosen: tuple[int, ...], expected: tuple[str, ...]
) -> None:
    # OV-3533: the copy looks as the source drew those records, its empty rows left out.
    from gbdraw.api import CircularMultiRecordOptions

    source = CircularDiagramRequest(
        records=[
            RecordInput(GenBankInputSource(_six_record_file(tmp_path)), record_key="six", cardinality=RecordCardinality.ALL)
        ],
        layout=CircularMultiRecordOptions(multi_record_positions=positions),
    )
    derived = derive_region_request(source, [RegionSelection(f"six:{number}", 1, 4000) for number in chosen])
    assert derived.request.layout.multi_record_positions == expected


@pytest.mark.parametrize(
    ("chosen", "source_auto", "target_auto"),
    [
        # One record alone draws at its own 4,000 bp; the circle drew 24,000 bp of bases.
        ((1,), (1000, 100), (400, 40)),
        # Two whole records are a circle of their own: 8,000 bp of bases.
        ((1, 2), (1000, 100), (800, 80)),
    ],
)
def test_a_copy_from_one_circle_compares_the_window_the_circle_draws(
    tmp_path: Path, chosen: tuple[int, ...], source_auto: tuple[int, int], target_auto: tuple[int, int]
) -> None:
    # OV-3294: one circle draws GC content with the window of all the bases it draws, so a hand-set window there
    # differs from the circle's Auto window, not from each record's own.
    from gbdraw.api import CircularMultiRecordOptions

    source = CircularDiagramRequest(
        records=[
            RecordInput(GenBankInputSource(_six_record_file(tmp_path)), record_key="six", cardinality=RecordCardinality.ALL)
        ],
        options=CircularDiagramOptions(window=700, step=70),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )
    derived = derive_region_request(source, [RegionSelection(f"six:{number}", 1, 4000) for number in chosen])
    reset = {item.setting: (item.source_auto, item.target_auto) for item in derived.adaptation.reset}
    assert (reset["window"], reset["step"]) == tuple(zip(source_auto, target_auto, strict=True))
    assert (derived.request.options.window, derived.request.options.step) == (None, None)


def test_a_paste_into_a_circular_canvas_without_places_keeps_its_records_where_they_are_drawn(tmp_path: Path) -> None:
    from gbdraw.api import CircularMultiRecordOptions
    from gbdraw.api.region_drawing import paste_region_request

    target = CircularDiagramRequest(
        records=[
            RecordInput(GenBankInputSource(_six_record_file(tmp_path)), record_key="six", cardinality=RecordCardinality.ALL)
        ],
        layout=CircularMultiRecordOptions(),
    )
    pasted = paste_region_request(_vnig_like_canvas(), [RegionSelection("pair:1", 1, 4000)], target)
    # The drawer's grid of six (three a row), then the pasted record on a new row below.
    assert pasted.request.layout.multi_record_positions == (
        "#1@1", "#2@1", "#3@1", "#4@2", "#5@2", "#6@2", "#7@3"
    )


def test_the_web_helper_names_only_the_resources_the_derived_request_reads(tmp_path: Path) -> None:
    examples = REPO / "examples"
    source = LinearDiagramRequest(
        records=[
            RecordInput(GenBankInputSource(examples / "MjeNMV.gb"), record_key="a"),
            RecordInput(GenBankInputSource(examples / "MelaMJNV.gb"), record_key="b"),
        ],
        options=LinearDiagramOptions(blast_files=[str(examples / "MjeNMV.MelaMJNV.tblastx.out")]),
    )
    payload, paths, reply = _web_region(
        source, [{"recordKey": "a", "start": 1, "end": 30000}, {"recordKey": "b", "start": 1, "end": 30000}], tmp_path
    )
    assert reply["status"] == "derived"
    # The comparison table is not carried, so the one-drawing document holds no copy of it.
    [table_id] = [resource_id for resource_id, path in paths.items() if path.endswith(".tblastx.out")]
    named = {record["source"]["resourceId"] for record in reply["renderRequest"]["records"]}
    assert table_id not in reply["resourceSources"].values()
    assert set(reply["resourceSources"]) == named


def test_the_web_helper_takes_an_origin_crossing_region(tmp_path: Path) -> None:
    reply = _web_region(_mito_circular(), [{"recordKey": "mito", "start": 16000, "end": 200}], tmp_path)[2]
    assert reply["status"] == "derived"
    [record] = reply["renderRequest"]["records"]
    assert record["windows"] == [{"start": 16000, "end": 200, "reverseComplement": False, "column": None}]


def test_the_web_helper_refuses_a_start_after_the_end_of_a_linear_record(tmp_path: Path) -> None:
    from gbdraw.api import RecordDisplayOptions

    linear = _mito_circular(record={"display": RecordDisplayOptions(is_circular=False)})
    reply = _web_region(linear, [{"recordKey": "mito", "start": 16000, "end": 200}], tmp_path)[2]
    assert reply == {"status": "refused", "reason": "START_AFTER_END", "recordKey": "mito", "start": 16000, "end": 200}


def _origin_record(tmp_path: Path) -> Path:
    """A 1000 bp circular record with a CDS at 101..400 and a CDS across the origin."""
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord

    record = SeqRecord(Seq("ACGT" * 250), id="orig", name="orig", description="origin test")
    record.annotations.update({"molecule_type": "DNA", "topology": "circular"})
    record.features = [
        SeqFeature(FeatureLocation(100, 400, strand=1), type="CDS", qualifiers={"locus_tag": ["inside"]}),
        SeqFeature(
            CompoundLocation([FeatureLocation(900, 1000, strand=1), FeatureLocation(0, 50, strand=1)]),
            type="CDS", qualifiers={"locus_tag": ["across"]},
        ),
    ]
    path = tmp_path / "origin.gb"
    SeqIO.write(record, path, "genbank")
    return path


def _feature_id(request: DiagramRequest, locus_tag: str) -> str:
    catalog = resolve_request_records(request).provenance[0].source_feature_catalog
    return next(
        feature.biological_feature_id for feature in catalog
        if dict(feature.qualifiers).get("locus_tag") == (locus_tag,)
    )


def test_a_feature_region_is_the_span_of_its_location(tmp_path: Path) -> None:
    from gbdraw.api.region_drawing import FeatureRegionSelection

    source = CircularDiagramRequest(records=[RecordInput(GenBankInputSource(_origin_record(tmp_path)), record_key="o")])
    by_feature = derive_region_request(source, [FeatureRegionSelection("o", _feature_id(source, "inside"))])
    by_coordinates = derive_region_request(source, [RegionSelection("o", 101, 400)])
    assert by_feature == by_coordinates
    assert by_feature.mode == "linear"


def test_a_feature_across_the_origin_is_one_window_across_it(tmp_path: Path) -> None:
    from gbdraw.api.region_drawing import FeatureRegionSelection
    from gbdraw.io.regions import RecordWindow

    source = CircularDiagramRequest(records=[RecordInput(GenBankInputSource(_origin_record(tmp_path)), record_key="o")])
    [record] = derive_region_request(
        source, [FeatureRegionSelection("o", _feature_id(source, "across"))]
    ).request.records
    assert record.windows == (RecordWindow(901, 50),)


def test_an_unknown_feature_is_refused(tmp_path: Path) -> None:
    from gbdraw.api.region_drawing import FeatureRegionSelection

    source = CircularDiagramRequest(records=[RecordInput(GenBankInputSource(_origin_record(tmp_path)), record_key="o")])
    with pytest.raises(ValidationError, match="no feature 'missing'"):
        derive_region_request(source, [FeatureRegionSelection("o", "missing")])


def test_the_web_helper_takes_a_feature_region(tmp_path: Path) -> None:
    source = CircularDiagramRequest(records=[RecordInput(GenBankInputSource(_origin_record(tmp_path)), record_key="o")])
    inside, across = _feature_id(source, "inside"), _feature_id(source, "across")
    reply = _web_region(source, [{"recordKey": "o", "featureId": inside}], tmp_path)[2]
    assert reply["status"] == "derived"
    assert reply["renderRequest"]["records"][0]["windows"][0]["start"] == 101
    across_reply = _web_region(source, [{"recordKey": "o", "featureId": across}], tmp_path)[2]
    assert across_reply["status"] == "derived"
    assert [(w["start"], w["end"]) for w in across_reply["renderRequest"]["records"][0]["windows"]] == [(901, 50)]


# Copy to another drawing (#1384): a new drawing with the mode's defaults, the mode rule, and a paste into an
# existing drawing.

def _vnig_like_canvas(path: Path = TWO_RECORDS, **options: Any) -> CircularDiagramRequest:
    """A Circular Multi-Record Canvas of the two circular records of one file, placed on two rows, as the Gallery's
    Vnig_TUMSAT-TG-2018 Session states its canvas."""
    from gbdraw.api import CircularMultiRecordOptions

    return CircularDiagramRequest(
        records=[RecordInput(GenBankInputSource(path), record_key="pair", cardinality=RecordCardinality.ALL)],
        options=CircularDiagramOptions(**options),
        layout=CircularMultiRecordOptions(multi_record_size_mode="equal", multi_record_positions=("#1@1", "#2@2")),
    )


def _catalog_id(request: DiagramRequest, record_key: str, locus_tag: str) -> str:
    collection = resolve_request_records(request)
    item = next(item for item in collection.provenance if item.record_identity_key == record_key)
    record = collection.records[item.resolved_index]
    [feature] = [
        feature for feature in record.features if feature.qualifiers.get("locus_tag") == [locus_tag]
    ]
    start = int(feature.location.start)
    return next(
        entry.biological_feature_id for entry in item.source_feature_catalog if entry.location_parts[0][0] == start
    )


def test_mode_defaults_drop_every_carried_setting_and_edit() -> None:
    from gbdraw.api import RecordDisplayOptions

    plain = _mito_circular()
    feature = resolve_request_records(plain).provenance[0].source_feature_catalog[3].biological_feature_id
    source = _mito_circular(
        config_overrides={"labels.font_size.short": 16, "labels.font_size.long": 16},
        feature_overrides=(FeatureOverride("mito", feature, label_text="edited"),),
        annotations=AnnotationOptions(
            sets=(AnnotationSet(id="marks", annotations=(RegionAnnotation("a", CoordinateSpan(None, 1, 500)),)),)
        ),
        record={
            "presentation": RecordPresentation(label="Mito", reverse_complement=True),
            "display": RecordDisplayOptions(start_coordinate=100),
        },
    )
    whole = derive_region_request(source, [RegionSelection("mito", 1, 16569)], settings="defaults")
    assert whole.mode == "circular"
    assert whole.request == CircularDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="mito")])
    assert (whole.adaptation.reset, whole.adaptation.kept, whole.not_carried) == ((), {}, ())

    cropped = derive_region_request(source, [RegionSelection("mito", 100, 900)], settings="defaults")
    assert cropped.request == LinearDiagramRequest(
        records=[RecordInput(GenBankInputSource(MITO), record_key="mito", windows=(RecordWindow(100, 900),))]
    )
    assert cropped.not_carried == ()
    # Keep (the default) still carries them.
    kept = derive_region_request(source, [RegionSelection("mito", 100, 900)])
    assert [row.label_text for row in kept.request.options.feature_overrides] == ["edited"]


@pytest.mark.parametrize(
    ("selections", "expected"),
    [
        ([("pair:1", 1, 4000), ("pair:2", 1, 4000)], ("circular", "grid")),
        ([("pair:1", 1, 4000)], ("circular", "single")),
        ([("pair:1", 1, 4000), ("pair:2", 1, 400)], ("linear", None)),
        ([("pair:2", 1, 400)], ("linear", None)),
    ],
)
def test_the_mode_of_a_new_drawing_follows_whole_records(materialize, selections, expected) -> None:
    region = derive_region_drawing(
        materialize(_vnig_like_canvas()), [RegionSelection(*selection) for selection in selections]
    )
    request = region.drawing.request
    assert (region.drawing.mode, getattr(request, "grouping", None)) == expected
    # A Linear source of whole records stays Linear.
    linear = LinearDiagramRequest(records=_vnig_like_canvas().records)
    assert derive_region_request(linear, [RegionSelection("pair:1", 1, 4000)]).mode == "linear"


def test_a_circular_drawing_of_whole_records_is_a_canvas_as_the_web_stores_it(materialize) -> None:
    from gbdraw.api import CircularMultiRecordOptions
    from gbdraw.session_request_codec import encode_canonical_request

    region = derive_region_drawing(
        materialize(_vnig_like_canvas()), [RegionSelection("pair:2", 1, 4000), RegionSelection("pair:1", 1, 4000)]
    )
    request = region.drawing.request
    assert isinstance(request, CircularDiagramRequest)
    assert [record.record_key for record in request.records] == ["pair:1", "pair:2"]
    # The canvas keeps the source's layout, each record on the row the source draws it on (OV-3533).
    assert request.layout == CircularMultiRecordOptions(
        multi_record_size_mode="equal", multi_record_positions=("#1@1", "#2@2")
    )
    payload = encode_canonical_request(request).payload
    assert (payload["mode"], payload["grouping"]) == ("circular", "grid")
    assert payload["layout"]["multiRecordPositions"] == ["#1@1", "#2@2"]
    assert resolve_request_records(request).records[1].id == "TESTB"
    defaults = derive_region_drawing(
        materialize(_vnig_like_canvas()),
        [RegionSelection("pair:1", 1, 4000), RegionSelection("pair:2", 1, 4000)],
        settings="defaults",
    )
    assert defaults.drawing.request.layout == CircularMultiRecordOptions()


def test_a_range_is_refused_into_a_circular_drawing_with_other_records(materialize) -> None:
    with pytest.raises(CopyRefused) as refused:
        derive_region_drawing(
            materialize(_vnig_like_canvas()),
            [RegionSelection("pair:1", 1, 4000), RegionSelection("pair:2", 1, 400)],
            mode="circular",
        )
    assert refused.value.reason == "CIRCULAR_WHOLE_RECORDS"
    # One range alone is a Circular drawing of that range (today's rule).
    alone = derive_region_drawing(materialize(_vnig_like_canvas()), [RegionSelection("pair:2", 1, 400)], mode="circular")
    assert alone.drawing.request.records[0].windows[0].start == 1


def _linear_target(**options: Any) -> LinearDiagramRequest:
    return LinearDiagramRequest(
        records=[RecordInput(GenBankInputSource(MITO), record_key="pair:2")],
        options=LinearDiagramOptions(**options),
    )


def test_a_paste_appends_after_the_targets_records_with_their_edits_rebound(tmp_path: Path) -> None:
    from gbdraw.api.region_drawing import paste_region_request

    plain = _vnig_like_canvas()
    inside = _catalog_id(plain, "pair:2", "TESTB_0001")
    source = _vnig_like_canvas(
        feature_overrides=(FeatureOverride("pair:2", inside, label_text="copied", feature_visibility="off"),),
        annotations=AnnotationOptions(
            sets=(AnnotationSet(id="marks", annotations=(RegionAnnotation("a", CoordinateSpan(RecordSelector("#2", None, 1), 1, 500)),)),)
        ),
        config_overrides={"labels.font_size.short": 20, "labels.font_size.long": 20},
    )
    mito_feature = resolve_request_records(_linear_target()).provenance[0].source_feature_catalog[3].biological_feature_id
    target = _linear_target(
        config_overrides={"objects.legends.font_size.short": 9, "objects.legends.font_size.long": 9},
        feature_overrides=(FeatureOverride("pair:2", mito_feature, label_text="target's own"),),
    )
    pasted = paste_region_request(source, [RegionSelection("pair:2", 1, 4000)], target)
    request = pasted.request
    assert pasted.mode == "linear" and isinstance(request, LinearDiagramRequest)
    # The target's own record keeps its key; the pasted record takes a key of its own.
    assert [record.record_key for record in request.records] == ["pair:2", "pair:2-2"]
    assert pasted.pasted_record_keys == ("pair:2-2",)
    # The target keeps its settings; the pasted record's edit is rebound to its new key.
    assert request.options.config_overrides == target.options.config_overrides
    assert [(row.record_key, row.label_text) for row in request.options.feature_overrides] == [
        ("pair:2", "target's own"), ("pair:2-2", "copied")
    ]
    assert [(item.kind, item.count) for item in pasted.not_carried] == [("ANNOTATIONS", 1)]
    assert pasted.already_present == ()
    # Neither request changed (frozen values), and the result resolves.
    assert target == _linear_target(
        config_overrides={"objects.legends.font_size.short": 9, "objects.legends.font_size.long": 9},
        feature_overrides=(FeatureOverride("pair:2", mito_feature, label_text="target's own"),),
    )
    assert [str(record.id) for record in resolve_request_records(request).records] == ["NC_012920.1", "TESTB"]


def test_a_records_only_paste_brings_nothing_else() -> None:
    from gbdraw.api.region_drawing import paste_region_request

    inside = _catalog_id(_vnig_like_canvas(), "pair:2", "TESTB_0001")
    source = LinearDiagramRequest(
        records=[RecordInput(
            GenBankInputSource(TWO_RECORDS), record_key="pair", cardinality=RecordCardinality.ALL,
            presentation=RecordPresentation(reverse_complement=True),
        )],
        options=LinearDiagramOptions(feature_overrides=(FeatureOverride("pair:2", inside, label_text="copied"),)),
    )
    pasted = paste_region_request(source, [RegionSelection("pair:2", 1, 400)], _linear_target(), edits="records")
    added = pasted.request.records[1]
    assert added.presentation == RecordPresentation() and added.windows[0].reverse_complement is False
    assert pasted.request.options.feature_overrides == ()
    assert pasted.not_carried == ()
    with_edits = paste_region_request(source, [RegionSelection("pair:2", 1, 400)], _linear_target())
    assert with_edits.request.records[1].windows[0].reverse_complement is True
    assert [row.label_text for row in with_edits.request.options.feature_overrides] == ["copied"]


def test_a_record_already_drawn_is_reported_and_skipped_or_added(tmp_path: Path) -> None:
    import shutil

    from gbdraw.api.region_drawing import paste_region_request

    # The target reads its own copy of the file (each drawing of a Session stages its own): the record is the same
    # by file content and place, not by its key there ("other") or its caption.
    copy = tmp_path / "copy.gb"
    shutil.copyfile(TWO_RECORDS, copy)
    target = LinearDiagramRequest(records=[
        RecordInput(GenBankInputSource(copy), selector=RecordSelector("TESTA", "TESTA", None), record_key="other",
                    presentation=RecordPresentation(label="Renamed")),
        RecordInput(GenBankInputSource(copy), selector=RecordSelector("TESTB", "TESTB", None), record_key="b-range",
                    windows=(RecordWindow(100, 300),)),
    ])
    source = _vnig_like_canvas()
    selections = [RegionSelection("pair:1", 1, 4000), RegionSelection("pair:2", 100, 300), RegionSelection("pair:2", 1000, 1200)]
    skipped = paste_region_request(source, selections, target)
    assert [(item.record_key, item.start, item.end, item.whole, item.target_record_key) for item in skipped.already_present] == [
        ("pair:1", 1, 4000, True, "other"), ("pair:2", 100, 300, False, "b-range")
    ]
    # Skip: only the span the target does not draw (a different span of the same record) is pasted.
    assert [record.record_key for record in skipped.request.records] == ["other", "b-range", "pair:2"]
    assert [(window.start, window.end) for window in skipped.request.records[2].windows] == [(1000, 1200)]
    added = paste_region_request(source, selections, target, duplicates="add")
    assert added.already_present == skipped.already_present
    assert [record.record_key for record in added.request.records] == ["other", "b-range", "pair:1", "pair:2"]
    assert len(added.request.records[3].windows) == 2
    # Everything already there and skipped: the target is unchanged.
    nothing = paste_region_request(source, [RegionSelection("pair:1", 1, 4000)], target)
    assert (nothing.request, nothing.pasted_record_keys) == (target, ())


def test_a_paste_into_a_circular_drawing_takes_whole_records_on_a_new_row() -> None:
    from gbdraw.api.region_drawing import paste_region_request

    target = CircularDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="mito")])
    source = _vnig_like_canvas()
    pasted = paste_region_request(source, [RegionSelection("pair:1", 1, 4000)], target)
    assert (pasted.request.grouping, len(pasted.request.records)) == ("grid", 2)
    # A drawing that names no places keeps the rows the drawer gives its records; the pasted records take one new
    # row after them, so they are added below its records, not beside them.
    both = paste_region_request(source, [RegionSelection("pair:1", 1, 4000), RegionSelection("pair:2", 1, 4000)], target)
    assert both.request.layout.multi_record_positions == ("#1@1", "#2@2", "#3@2")
    with pytest.raises(CopyRefused) as refused:
        paste_region_request(source, [RegionSelection("pair:1", 1, 400)], target)
    assert refused.value.reason == "CIRCULAR_WHOLE_RECORDS"
    ranged = CircularDiagramRequest(records=[
        RecordInput(GenBankInputSource(MITO), record_key="mito", windows=(RecordWindow(1, 500),))
    ])
    with pytest.raises(CopyRefused) as refused:
        paste_region_request(source, [RegionSelection("pair:1", 1, 4000)], ranged)
    assert refused.value.reason == "CIRCULAR_RANGE_TARGET"
    # A canvas that places its records by row takes the pasted records on one new row.
    canvas = replace(_vnig_like_canvas(), records=[
        RecordInput(GenBankInputSource(TWO_RECORDS), record_key="pair", cardinality=RecordCardinality.ALL)
    ])
    onto = paste_region_request(
        CircularDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="mito")]),
        [RegionSelection("mito", 1, 16569)],
        canvas,
    )
    assert onto.request.layout.multi_record_positions == ("#1@1", "#2@2", "#3@3")
    assert len(resolve_request_records(onto.request).records) == 3


def test_a_paste_into_a_linear_drawing_placed_by_rows_takes_a_new_row() -> None:
    from gbdraw.api.region_drawing import paste_region_request

    target = LinearDiagramRequest(
        records=[RecordInput(GenBankInputSource(MITO), record_key="mito", presentation=RecordPresentation(grid_row=2))],
        layout=LinearMultiRecordOptions(),
    )
    pasted = paste_region_request(_vnig_like_canvas(), [RegionSelection("pair:1", 1, 400)], target)
    assert [record.presentation.grid_row for record in pasted.request.records] == [2, 3]


def test_a_paste_lists_the_rows_the_targets_comparisons_lack() -> None:
    from gbdraw.api import LosatSearchOptions
    from gbdraw.api.region_drawing import paste_region_request

    examples = REPO / "examples"
    target = LinearDiagramRequest(
        records=[
            RecordInput(GenBankInputSource(examples / "MjeNMV.gb"), record_key="a"),
            RecordInput(GenBankInputSource(examples / "MelaMJNV.gb"), record_key="b"),
        ],
        options=LinearDiagramOptions(blast_files=[str(examples / "MjeNMV.MelaMJNV.tblastx.out")]),
    )
    pasted = paste_region_request(_vnig_like_canvas(), [RegionSelection("pair:1", 1, 400)], target)
    assert pasted.request.options.blast_files == target.options.blast_files
    assert [(item.kind, item.count) for item in pasted.not_carried] == [("NO_COMPARISON_ROWS", 1)]
    # A search without pairs compares adjacent rows, the pasted one too.
    searched = replace(target, options=LinearDiagramOptions(losat_search=LosatSearchOptions(program="tlosatx")))
    assert paste_region_request(_vnig_like_canvas(), [RegionSelection("pair:1", 1, 400)], searched).not_carried == ()


def test_a_paste_into_an_aligned_linear_drawing_keeps_its_alignment_and_moves_no_pasted_record() -> None:
    from gbdraw.api import LinearRecordTranslation
    from gbdraw.api.region_drawing import paste_region_request
    from gbdraw.layout.similarity_alignment import (
        AlignmentAnchorIdentity,
        AlignmentDecisionStatus,
        AlignmentRecordDecision,
        AlignmentResolutionRationale,
        SimilarityAlignmentPlan,
    )

    # Placed by hand (Align at feature): the translations name the target's own records only.
    shifted = LinearDiagramRequest(
        records=[RecordInput(GenBankInputSource(MITO), record_key="mito")],
        layout=LinearMultiRecordOptions(record_translations=(LinearRecordTranslation("mito", 120.0, 0.0),)),
    )
    pasted = paste_region_request(_vnig_like_canvas(), [RegionSelection("pair:1", 1, 400)], shifted)
    assert pasted.request.layout.record_translations == (
        LinearRecordTranslation("mito", 120.0, 0.0), LinearRecordTranslation("pair:1", 0.0, 0.0)
    )
    assert [record.record_key for record in pasted.request.records] == ["mito", "pair:1"]
    # A Similarity alignment plan names every record it draws: the pasted ones as records it leaves where they are.
    feature = resolve_request_records(shifted).provenance[0].source_feature_catalog[3].biological_feature_id
    anchor = AlignmentAnchorIdentity(record_key="mito", biological_feature_id=feature)
    plan = SimilarityAlignmentPlan(group_id="g1", reference=anchor, records=(AlignmentRecordDecision(
        "mito", AlignmentDecisionStatus.REFERENCE, AlignmentResolutionRationale.REFERENCE, anchor
    ),))
    aligned = replace(shifted, similarity_alignment=plan)
    request = paste_region_request(
        _vnig_like_canvas(), [RegionSelection("pair:1", 1, 400), RegionSelection("pair:2", 1, 400)], aligned
    ).request
    assert request.similarity_alignment.reference == anchor
    assert [(item.record_key, item.status, item.rationale) for item in request.similarity_alignment.records] == [
        ("mito", AlignmentDecisionStatus.REFERENCE, AlignmentResolutionRationale.REFERENCE),
        ("pair:1", AlignmentDecisionStatus.SKIPPED, AlignmentResolutionRationale.SKIPPED_NO_CANDIDATE),
        ("pair:2", AlignmentDecisionStatus.SKIPPED, AlignmentResolutionRationale.SKIPPED_NO_CANDIDATE),
    ]
    assert [item.x for item in request.layout.record_translations] == [120.0, 0.0, 0.0]


def test_separate_circular_diagrams_take_whole_records_as_diagrams_of_their_own() -> None:
    from gbdraw.api import CircularBatchOutputPolicy, CircularBatchRequest, RenderOutputRequest
    from gbdraw.api.region_drawing import paste_region_request

    named = CircularBatchRequest(
        records=[RecordInput(GenBankInputSource(MITO), record_key="mito")],
        output_policy=CircularBatchOutputPolicy(output_prefix="out"),
    )
    pasted = paste_region_request(_vnig_like_canvas(), [RegionSelection("pair:1", 1, 4000)], named)
    assert isinstance(pasted.request, CircularBatchRequest) and pasted.request.output_policy == named.output_policy
    assert [record.record_key for record in pasted.request.records] == ["mito", "pair:1"]
    assert all(record.presentation.grid_row is None for record in pasted.request.records)
    # Diagrams named one by one (as the Web states them): each pasted diagram takes its record ID, made unique.
    each = CircularBatchRequest(
        records=[RecordInput(GenBankInputSource(TWO_RECORDS), selector=RecordSelector("TESTA", "TESTA", None),
                             record_key="a")],
        outputs=[RenderOutputRequest(output_prefix="TESTA")],
    )
    both = paste_region_request(
        _vnig_like_canvas(), [RegionSelection("pair:1", 1, 4000), RegionSelection("pair:2", 1, 4000)], each,
        duplicates="add",
    ).request
    assert [output.output_prefix for output in both.outputs] == ["TESTA", "TESTA_2", "TESTB"]
    assert [str(record.id) for record in resolve_request_records(both).records] == ["TESTA", "TESTA", "TESTB"]
    with pytest.raises(CopyRefused) as refused:
        paste_region_request(_vnig_like_canvas(), [RegionSelection("pair:1", 1, 400)], named)
    assert refused.value.reason == "CIRCULAR_WHOLE_RECORDS"
    cropped = replace(named, records=[
        RecordInput(GenBankInputSource(MITO), record_key="mito", windows=(RecordWindow(1, 500),))
    ])
    with pytest.raises(CopyRefused) as refused:
        paste_region_request(_vnig_like_canvas(), [RegionSelection("pair:1", 1, 4000)], cropped)
    assert refused.value.reason == "CIRCULAR_RANGE_TARGET"


def _catalog_entry(request: DiagramRequest, record_key: str, locus_tag: str) -> Any:
    identity = _catalog_id(request, record_key, locus_tag)
    item = next(item for item in resolve_request_records(request).provenance if item.record_identity_key == record_key)
    return next(entry for entry in item.source_feature_catalog if entry.biological_feature_id == identity)


def _colored_canvas(rules_file: Path | None = None, hash_key: str = "hash") -> CircularDiagramRequest:
    """The canvas with a color of its own on three features of TESTB and a rule for every CDS: two features inside
    1..1000 (one by its instance, one by an older row naming its stable hash), one outside. With ``rules_file``
    the rules are a file, as the Web sends its rule list; ``hash_key`` is the key of the rows naming a feature, as
    the user wrote it."""
    from pandas import DataFrame

    from gbdraw.api import ColorOptions
    from gbdraw.features.ids import exact_value_pattern, feature_instance

    plain = _vnig_like_canvas()
    first, second, outside = (_catalog_entry(plain, "pair:2", tag) for tag in ("TESTB_0001", "TESTB_0002", "TESTB_0005"))
    rows = [
        ("CDS", "product", ".*", "#999999", "every CDS"),
        ("CDS", hash_key, exact_value_pattern(feature_instance(first.biological_feature_id, "pair:2")), "#ff0000", "mine"),
        ("CDS", hash_key, str(second.stable_feature_id), "#00ff00", "older"),
        ("CDS", hash_key, exact_value_pattern(feature_instance(outside.biological_feature_id, "pair:2")), "#0000ff", ""),
    ]
    if rules_file is not None:
        rules_file.write_text("".join("\t".join(row) + "\n" for row in rows), encoding="utf-8")
        return _vnig_like_canvas(colors=ColorOptions(color_table_file=str(rules_file)))
    table = DataFrame(rows, columns=["feature_type", "qualifier_key", "value", "color", "caption"])
    return _vnig_like_canvas(colors=ColorOptions(color_table=table))


def test_a_paste_brings_the_colors_of_the_features_inside_its_regions() -> None:
    from pandas import DataFrame

    from gbdraw.api import ColorOptions
    from gbdraw.api.region_drawing import paste_region_request
    from gbdraw.features.colors import build_specific_color_rules
    from gbdraw.features.ids import feature_instances
    from gbdraw.features.selector_values import find_specific_color_rule

    own = DataFrame([("CDS", "gene", "ND1", "#123456", "own")],
                    columns=["feature_type", "qualifier_key", "value", "color", "caption"])
    target = _linear_target(colors=ColorOptions(color_table=own, default_colors_palette="forest"))
    pasted = paste_region_request(_colored_canvas(), [RegionSelection("pair:2", 1, 1000)], target)
    request = pasted.request
    assert pasted.pasted_record_keys == ("pair:2-2",)
    colors = request.options.colors
    # The target keeps its palette and its rows, first; the two colored features inside follow, named in the
    # pasted record; the rule for every CDS and the feature outside stay behind.
    assert colors.default_colors_palette == "forest" and colors.color_table_file is None
    table = colors.color_table
    assert table.iloc[:1].values.tolist() == own.values.tolist()
    assert table.iloc[1:][["color", "caption"]].values.tolist() == [["#ff0000", "mine"], ["#00ff00", "older"]]
    assert all(value.endswith("@pair:2-2$") for value in table.iloc[1:]["value"])
    # The renderer colors the pasted features, and only them, with those rows.
    rules = build_specific_color_rules(table.iloc[1:])
    resolved = resolve_request_records(request).records
    drawn = {
        (record.id, feature.qualifiers.get("locus_tag", [""])[0]): find_specific_color_rule(
            feature, rules, record_id=record.id, instance=feature_instances(record)(feature)
        )
        for record in resolved
        for feature in record.features
        if feature.type == "CDS"
    }
    assert {key: value for key, value in drawn.items() if value is not None} == {
        ("TESTB", "TESTB_0001"): ("#ff0000", "mine"), ("TESTB", "TESTB_0002"): ("#00ff00", "older")
    }
    # Without a color table of its own the target takes one; the records only, or no colored feature inside,
    # leave its colors as they are.
    plain = paste_region_request(_colored_canvas(), [RegionSelection("pair:2", 1, 1000)], _linear_target())
    assert plain.request.options.colors.color_table.iloc[:, 3].tolist() == ["#ff0000", "#00ff00"]
    only = paste_region_request(_colored_canvas(), [RegionSelection("pair:2", 1, 1000)], target, edits="records")
    assert only.request.options.colors == target.options.colors
    elsewhere = paste_region_request(_colored_canvas(), [RegionSelection("pair:2", 3000, 3500)], target)
    assert elsewhere.request.options.colors == target.options.colors


def test_colors_carried_by_a_derive_or_a_paste_read_no_qualifiers_of_the_source_catalog(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Carrying the ``hash`` rows of a derived or pasted region reads each source feature's type, location, hash and
    ID, not the feature catalog's entries, whose qualifiers no hash row reads: building them cost a derive of
    MG1655 with one hash row about half a second of CPU (N4). The colors are carried as before."""

    import gbdraw.features.source as source_module
    from gbdraw.api.region_drawing import derive_region_request, paste_region_request

    source = _colored_canvas()
    built: list[object] = []

    class CountedIdentity(source_module.SourceFeatureIdentity):  # type: ignore[misc]
        def __init__(self, *args: Any, **kwargs: Any) -> None:
            built.append(kwargs.get("biological_feature_id"))
            super().__init__(*args, **kwargs)

    monkeypatch.setattr(source_module, "SourceFeatureIdentity", CountedIdentity)
    derived = derive_region_request(source, [RegionSelection("pair:2", 1, 1000)])
    pasted = paste_region_request(source, [RegionSelection("pair:2", 1, 1000)], _linear_target())
    assert built == []
    assert derived.request.options.colors is not None
    assert pasted.request.options.colors.color_table.iloc[:, 3].tolist() == ["#ff0000", "#00ff00"]


@pytest.mark.parametrize("hash_key", ["Hash", " HASH "])
def test_a_paste_brings_the_colors_of_rows_whose_key_is_written_in_another_letter_case(hash_key: str) -> None:
    from gbdraw.api.region_drawing import paste_region_request

    pasted = paste_region_request(
        _colored_canvas(hash_key=hash_key), [RegionSelection("pair:2", 1, 1000)], _linear_target()
    )
    table = pasted.request.options.colors.color_table
    assert table[["qualifier_key", "color", "caption"]].values.tolist() == [
        ["hash", "#ff0000", "mine"], ["hash", "#00ff00", "older"]
    ]


def _blast_pair() -> LinearDiagramRequest:
    examples = REPO / "examples"
    return LinearDiagramRequest(
        records=[
            RecordInput(GenBankInputSource(examples / "MjeNMV.gb"), record_key="a"),
            RecordInput(GenBankInputSource(examples / "MelaMJNV.gb"), record_key="b"),
        ],
        options=LinearDiagramOptions(blast_files=[str(examples / "MjeNMV.MelaMJNV.tblastx.out")]),
    )


def test_every_copy_lists_the_uploaded_comparison_tables() -> None:
    from gbdraw.api.region_drawing import paste_region_request

    source = _blast_pair()
    length = len(resolve_request_records(source).records[0])
    whole = [RegionSelection("a", 1, length)]
    kinds = lambda copy: [item.kind for item in copy.not_carried]  # noqa: E731
    assert "COMPARISON_TABLES" in kinds(derive_region_request(source, whole))
    assert kinds(derive_region_request(source, whole, settings="defaults")) == ["COMPARISON_TABLES"]
    for target in (_linear_target(), CircularDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="m")])):
        for edits in ("edits", "records"):
            pasted = paste_region_request(source, whole, target, edits=edits)
            assert [(item.kind, item.count) for item in pasted.not_carried] == [("COMPARISON_TABLES", 1)]


def test_a_paste_lists_annotations_placements_and_depth_whatever_it_brings(tmp_path: Path) -> None:
    from gbdraw.api.region_drawing import paste_region_request
    from gbdraw.features.placement import FeaturePlacementOverride, FeaturePlacementTarget

    depth = tmp_path / "depth.tsv"
    depth.write_text("".join(f"TESTA\t{position}\t3\n" for position in range(1, 4001)), encoding="utf-8")
    plain = _vnig_like_canvas()
    inside, outside = (_catalog_id(plain, "pair:1", tag) for tag in ("TESTA_0001", "TESTA_0006"))
    source = _vnig_like_canvas(
        feature_placements=(
            FeaturePlacementOverride("pair:1", inside, FeaturePlacementTarget("main")),
            FeaturePlacementOverride("pair:1", outside, FeaturePlacementTarget("main")),
        ),
        feature_overrides=(
            FeatureOverride("pair:1", inside, label_text="inside"),
            FeatureOverride("pair:1", outside, label_text="outside"),
        ),
        depth_tracks=(DepthTrackInput(source=(str(depth), None)),),
        annotations=AnnotationOptions(
            sets=(AnnotationSet(id="marks", annotations=(RegionAnnotation("a", CoordinateSpan(RecordSelector("#1", None, 0), 1, 500)),)),)
        ),
    )
    # A Linear target, whose mode differs from the source's, with the edits or the records only.
    for edits in ("edits", "records"):
        pasted = paste_region_request(source, [RegionSelection("pair:1", 1, 1000)], _linear_target(), edits=edits)
        assert [(item.kind, item.count) for item in pasted.not_carried] == [
            ("ANNOTATIONS", 1), ("FEATURE_PLACEMENTS", 1), ("DEPTH", 1)
        ]
    # The edit outside the pasted range stays behind; the one inside comes along.
    pasted = paste_region_request(source, [RegionSelection("pair:1", 1, 1000)], _linear_target())
    assert [row.label_text for row in pasted.request.options.feature_overrides] == ["inside"]
    # Nothing of pair:1 is listed for a paste of pair:2.
    assert paste_region_request(source, [RegionSelection("pair:2", 1, 1000)], _linear_target()).not_carried == ()


def test_a_circular_drawing_takes_the_whole_records_of_a_mixed_paste_and_lists_the_ranges() -> None:
    from gbdraw.api.region_drawing import LeftOut, paste_region_request

    target = CircularDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="mito")])
    pasted = paste_region_request(
        _vnig_like_canvas(), [RegionSelection("pair:1", 1, 4000), RegionSelection("pair:2", 5, 400)], target
    )
    assert [record.record_key for record in pasted.request.records] == ["mito", "pair:1"]
    assert pasted.pasted_record_keys == ("pair:1",)
    assert pasted.left_out == (LeftOut("pair:2", 5, 400, "CIRCULAR_WHOLE_RECORDS"),)
    # A Linear drawing takes both.
    linear = paste_region_request(
        _vnig_like_canvas(), [RegionSelection("pair:1", 1, 4000), RegionSelection("pair:2", 5, 400)], _linear_target()
    )
    assert linear.left_out == () and len(linear.pasted_record_keys) == 2


def test_a_paste_through_the_drawings_api_keeps_the_target_drawing_and_the_session(tmp_path: Path) -> None:
    from gbdraw.api import SessionDrawingSpec, paste_region_drawing
    from gbdraw.session import session_to_request
    from tests.utils.session_drawing_view import drawing_view
    from tests.utils.session_files import read_session_payload

    # The target is the Gallery's HmmtDNA drawing as the Web saved it: a Result, its catalog and the view state.
    gallery = drawing_view(read_session_payload(REPO / "gbdraw" / "web" / "gallery" / "sessions" / "HmmtDNA_basic_circular.gbdraw"))
    state = {
        "results": gallery["results"], "editorState": gallery["editorState"],
        "ui": {"mode": "circular", "zoom": 1.75}, "runMetadata": gallery["runMetadata"],
    }
    document = build_session_document(
        drawings=[
            SessionDrawingSpec(request=_vnig_like_canvas()),
            SessionDrawingSpec(request=CircularDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="mito")]),
                               state=state),
            SessionDrawingSpec(request=LinearDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="m")])),
        ],
        title="Two drawings",
    )
    with materialize_session(document, output_directory=tmp_path / "out") as materialized:
        with pytest.raises(CopyRefused) as refused:
            paste_region_drawing(materialized, [RegionSelection("pair:1", 1, 4000)], drawing="circular", target="circular")
        assert refused.value.reason == "SAME_DRAWING"
        source_keys = [record.record_key for record in session_to_request(materialized, drawing="circular").records]
        pasted = paste_region_drawing(
            materialized, [RegionSelection("pair:1", 1, 4000)], drawing="circular", target="circular-2"
        )
        assert (pasted.drawing.id, pasted.drawing.name, pasted.drawing.mode) == ("circular-2", "Circular 2", "circular")
        assert [record.record_key for record in pasted.drawing.request.records] == ["mito", "pair:1"]
        # The drawing keeps its Web state; its Result drew the old request and is dropped.
        assert pasted.result_dropped is True
        assert pasted.drawing.state["ui"]["zoom"] == 1.75 and pasted.drawing.state["results"] == []
        assert "runMetadata" not in pasted.drawing.state
        # Nothing pasted (the record is there already): the Result stays.
        again = paste_region_drawing(materialized, [RegionSelection("m", 1, 16569)], drawing="linear", target="circular-2")
        assert (again.pasted_record_keys, again.result_dropped) == ((), False)
        assert len(again.drawing.state["results"]) == 1
    # The Session holds the drawing in its place, with its state, and every other drawing as it was.
    result = pasted.document
    assert [drawing.id for drawing in result.drawings] == ["circular", "circular-2", "linear"]
    data = result.to_dict()
    assert data["title"] == "Two drawings"
    assert [drawing.get("ui", {}).get("zoom") for drawing in data["drawings"]] == [None, 1.75, None]
    with materialize_session(result, output_directory=tmp_path / "out2") as materialized:
        assert len(session_to_request(materialized, drawing="circular-2").records) == 2
        assert [record.record_key for record in session_to_request(materialized, drawing="circular").records] == source_keys


def _web_copy(
    source: DiagramRequest, regions: list[dict[str, Any]], tmp_path: Path, copy: dict[str, Any]
) -> tuple[dict[str, Any], dict[str, str], dict[str, Any]]:
    from gbdraw.web_support.region_drawing import derive_web_region_drawing_json

    payload, paths = _web_source(source)
    arguments = [json.dumps(payload), json.dumps(paths), str(tmp_path / "out"), json.dumps(regions), json.dumps(True),
                 json.dumps(copy)]
    return payload, paths, json.loads(derive_web_region_drawing_json(*arguments))


def _staged(request: DiagramRequest, folder: Path) -> tuple[dict[str, Any], dict[str, str]]:
    """A draft projection whose resources are staged in ``folder`` (each drawing's files in their own folder)."""
    import shutil

    payload, paths = _web_source(request)
    folder.mkdir()
    staged = {}
    for resource_id, path in paths.items():
        staged[resource_id] = str(folder / Path(path).name)
        shutil.copyfile(path, staged[resource_id])
    return payload, staged


def test_the_web_helper_copies_into_a_new_drawing_of_the_chosen_settings_and_mode(tmp_path: Path) -> None:
    whole = [{"recordKey": "pair:1", "start": 1, "end": 4000}, {"recordKey": "pair:2", "start": 1, "end": 4000}]
    # The Web always sends its copy choice.
    with pytest.raises(ValidationError):
        _web_copy(_vnig_like_canvas(), whole, tmp_path, None)
    copied = _web_copy(_vnig_like_canvas(), whole, tmp_path, {"into": "new", "settings": "keep", "mode": None})[2]
    assert (copied["status"], copied["mode"], copied["renderRequest"]["grouping"]) == ("derived", "circular", "grid")
    assert copied["renderRequest"]["layout"]["multiRecordSizeMode"] == "equal"
    defaults = _web_copy(_vnig_like_canvas(), whole, tmp_path, {"into": "new", "settings": "defaults", "mode": "linear"})[2]
    assert (defaults["mode"], defaults["returnedToAuto"], defaults["notCarried"]) == ("linear", [], [])
    refused = _web_copy(
        _vnig_like_canvas(), [whole[0], {"recordKey": "pair:2", "start": 1, "end": 400}], tmp_path,
        {"into": "new", "settings": "keep", "mode": "circular"},
    )[2]
    assert refused == {"status": "refused", "reason": "CIRCULAR_WHOLE_RECORDS"}


def test_the_web_helper_pastes_with_the_resources_of_both_drawings(tmp_path: Path) -> None:
    from gbdraw.session_request_codec import decode_canonical_request
    from gbdraw.web_support.region_drawing import derive_web_region_drawing_json

    # Both drawings name a resource of the same ID for different files, and the target reads its own copy of the
    # source's file: each resource reads the file of the drawing the reply names it in.
    source_payload, source_paths = _staged(_vnig_like_canvas(), tmp_path / "source")
    target_request = LinearDiagramRequest(records=[
        RecordInput(GenBankInputSource(MITO), record_key="mito"),
        RecordInput(GenBankInputSource(TWO_RECORDS), selector=RecordSelector("TESTA", "TESTA", None), record_key="a"),
    ])
    target_payload, target_paths = _staged(target_request, tmp_path / "target")
    assert set(source_paths) & set(target_paths)
    copy = {
        "into": "existing",
        "target": {"renderRequest": target_payload, "resourcePaths": target_paths},
        "edits": "edits",
        "duplicates": "skip",
    }
    regions = [{"recordKey": "pair:1", "start": 1, "end": 4000}, {"recordKey": "pair:2", "start": 1, "end": 400}]
    reply = json.loads(derive_web_region_drawing_json(
        json.dumps(source_payload), json.dumps(source_paths), str(tmp_path / "out"), json.dumps(regions),
        json.dumps(True), json.dumps(copy),
    ))
    assert (reply["status"], reply["mode"], reply["pastedRecordKeys"]) == ("pasted", "linear", ["pair:2"])
    assert reply["alreadyPresent"] == [
        {"recordKey": "pair:1", "start": 1, "end": 4000, "whole": True, "targetRecordKey": "a"}
    ]
    assert reply["leftOut"] == [] and reply["addedResources"] == []
    request = reply["renderRequest"]
    named = {record["source"]["resourceId"] for record in request["records"]}
    assert set(reply["resourceSources"]) | set(reply["targetResourceSources"]) == named
    assert not set(reply["resourceSources"]) & set(reply["targetResourceSources"])
    # The target's records keep their resources; the pasted record reads the source drawing's file.
    assert [record["source"]["resourceId"] for record in request["records"][:2]] == [
        record["source"]["resourceId"] for record in target_payload["records"]
    ]
    pasted_id = request["records"][2]["source"]["resourceId"]
    assert reply["resourceSources"][pasted_id] == source_payload["records"][0]["source"]["resourceId"]
    paths = {
        **{rid: target_paths[tid] for rid, tid in reply["targetResourceSources"].items()},
        **{rid: source_paths[sid] for rid, sid in reply["resourceSources"].items()},
    }
    decoded = decode_canonical_request(request, resource_paths=paths, output_directory=tmp_path / "out")
    assert [str(record.id) for record in resolve_request_records(decoded).records] == ["NC_012920.1", "TESTA", "TESTB"]


def test_the_web_helper_pastes_the_records_of_one_file_as_one_resource_of_their_own(tmp_path: Path) -> None:
    from gbdraw.web_support.region_drawing import derive_web_region_drawing_json

    # OV-3533: the pasted records of one file name one resource; a pasted record never takes a resource the target's
    # own records name, even when both drawings read the same staged file.
    source_payload, source_paths = _web_source(_vnig_like_canvas())
    for target_request, regions, expected in (
        (LinearDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="mito")]),
         [{"recordKey": "pair:1", "start": 1, "end": 4000}, {"recordKey": "pair:2", "start": 1, "end": 400}],
         ["pair:1", "pair:2"]),
        (LinearDiagramRequest(records=[
            RecordInput(GenBankInputSource(TWO_RECORDS), selector=RecordSelector("TESTA", "TESTA", None), record_key="a"),
        ]), [{"recordKey": "pair:2", "start": 1, "end": 400}], ["pair:2"]),
    ):
        target_payload, target_paths = _web_source(target_request)
        copy = {"into": "existing", "target": {"renderRequest": target_payload, "resourcePaths": target_paths},
                "edits": "edits", "duplicates": "skip"}
        reply = json.loads(derive_web_region_drawing_json(
            json.dumps(source_payload), json.dumps(source_paths), str(tmp_path / "out"), json.dumps(regions),
            json.dumps(True), json.dumps(copy),
        ))
        assert reply["pastedRecordKeys"] == expected
        records = {record["recordKey"]: record["source"]["resourceId"] for record in reply["renderRequest"]["records"]}
        pasted = {records[key] for key in expected}
        own = {records[record["recordKey"]] for record in target_payload["records"]}
        assert len(pasted) == 1 and not pasted & own
        assert set(reply["resourceSources"]) | set(reply["targetResourceSources"]) == set(records.values())


def test_a_paste_keeps_the_target_records_on_the_resources_the_target_names(tmp_path: Path) -> None:
    from gbdraw.api import CircularMultiRecordOptions
    from gbdraw.web_support.region_drawing import derive_web_region_drawing_json

    # A paste keeps the target's own records on the resources the target's request names (its one File card of the
    # six-record file stays one card), and gives the pasted records of one file one resource of their own: two groups
    # of the one-resource-per-file rule (review finding 1 of #2047).
    six = _six_record_file(tmp_path)
    source = CircularDiagramRequest(
        records=[RecordInput(GenBankInputSource(six), record_key="six", cardinality=RecordCardinality.ALL)],
        layout=CircularMultiRecordOptions(),
    )
    source_payload, source_paths = _web_source(source)

    def derive(regions: list[dict[str, Any]], copy: dict[str, Any], out: str) -> dict[str, Any]:
        return json.loads(derive_web_region_drawing_json(
            json.dumps(source_payload), json.dumps(source_paths), str(tmp_path / out), json.dumps(regions),
            json.dumps(True), json.dumps(copy),
        ))

    whole = [{"recordKey": f"six:{number}", "start": 1, "end": 4000} for number in range(1, 7)]
    new = derive(whole[:2], {"into": "new", "settings": "keep", "mode": None}, "new")
    target_payload = new["renderRequest"]
    assert len({record["source"]["resourceId"] for record in target_payload["records"]}) == 1
    target_paths = {rid: source_paths[sid] for rid, sid in new["resourceSources"].items()}
    copy = {"into": "existing", "target": {"renderRequest": target_payload, "resourcePaths": target_paths},
            "edits": "edits", "duplicates": "skip"}
    reply = derive(whole[2:4], copy, "paste")
    assert reply["status"] == "pasted"
    records = reply["renderRequest"]["records"]
    own = {record["recordKey"]: record["source"] for record in target_payload["records"]}
    assert {record["recordKey"]: record["source"] for record in records if record["recordKey"] in own} == own
    pasted = {record["source"]["resourceId"] for record in records if record["recordKey"] in reply["pastedRecordKeys"]}
    assert len(reply["pastedRecordKeys"]) == 2 and len(pasted) == 1
    assert not pasted & {source["resourceId"] for source in own.values()}
    assert set(reply["resourceSources"]) | set(reply["targetResourceSources"]) == {
        record["source"]["resourceId"] for record in records
    }


def test_the_web_helper_returns_the_color_table_with_the_pasted_colors(tmp_path: Path) -> None:
    from gbdraw.features.ids import exact_value_pattern, feature_instance
    from gbdraw.session_request_codec import decode_canonical_request
    from gbdraw.web_support.region_drawing import derive_web_region_drawing_json

    source_payload, source_paths = _staged(_colored_canvas(tmp_path / "rules.tsv"), tmp_path / "source")
    target_payload, target_paths = _staged(
        LinearDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="mito")]), tmp_path / "target"
    )
    copy = {
        "into": "existing",
        "target": {"renderRequest": target_payload, "resourcePaths": target_paths},
        "edits": "edits",
        "duplicates": "skip",
    }
    reply = json.loads(derive_web_region_drawing_json(
        json.dumps(source_payload), json.dumps(source_paths), str(tmp_path / "out"),
        json.dumps([{"recordKey": "pair:2", "start": 1, "end": 1000}]), json.dumps(True), json.dumps(copy),
    ))
    [added] = reply["addedResources"]
    assert reply["renderRequest"]["diagramOptions"]["colors"]["colorTable"]["resourceId"] == added["resourceId"]
    assert added["resourceId"] not in {**reply["resourceSources"], **reply["targetResourceSources"]}
    first = _catalog_entry(_vnig_like_canvas(), "pair:2", "TESTB_0001")
    lines = added["text"].splitlines()
    assert lines[0] == "feature_type\tqualifier_key\tvalue\tcolor\tcaption"
    assert lines[1] == "\t".join(
        ["CDS", "hash", exact_value_pattern(feature_instance(first.biological_feature_id, "pair:2")), "#ff0000", "mine"]
    )
    staged = tmp_path / added["name"]
    staged.write_text(added["text"], encoding="utf-8")
    paths = {
        **{rid: target_paths[tid] for rid, tid in reply["targetResourceSources"].items()},
        **{rid: source_paths[sid] for rid, sid in reply["resourceSources"].items()},
        added["resourceId"]: str(staged),
    }
    decoded = decode_canonical_request(reply["renderRequest"], resource_paths=paths, output_directory=tmp_path / "out")
    assert decoded.options.colors.color_table["color"].tolist() == ["#ff0000", "#00ff00"]
    # Records only: the target's colors stay, and nothing is added.
    copy["edits"] = "records"
    records_only = json.loads(derive_web_region_drawing_json(
        json.dumps(source_payload), json.dumps(source_paths), str(tmp_path / "out"),
        json.dumps([{"recordKey": "pair:2", "start": 1, "end": 1000}]), json.dumps(True), json.dumps(copy),
    ))
    assert records_only["addedResources"] == []
    assert records_only["renderRequest"]["diagramOptions"].get("colors") == target_payload["diagramOptions"].get("colors")


def test_the_web_helper_names_the_ranges_a_circular_drawing_leaves_out(tmp_path: Path) -> None:
    target_payload, target_paths = _staged(
        CircularDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="mito")]), tmp_path / "target"
    )
    copy = {
        "into": "existing",
        "target": {"renderRequest": target_payload, "resourcePaths": target_paths},
        "edits": "edits",
        "duplicates": "skip",
    }
    regions = [{"recordKey": "pair:1", "start": 1, "end": 4000}, {"recordKey": "pair:2", "start": 5, "end": 400}]
    reply = _web_copy(_vnig_like_canvas(), regions, tmp_path, copy)[2]
    assert (reply["status"], reply["pastedRecordKeys"]) == ("pasted", ["pair:1"])
    assert reply["leftOut"] == [{"recordKey": "pair:2", "start": 5, "end": 400, "reason": "CIRCULAR_WHOLE_RECORDS"}]
    only_ranges = _web_copy(_vnig_like_canvas(), regions[1:], tmp_path, copy)[2]
    assert only_ranges == {"status": "refused", "reason": "CIRCULAR_WHOLE_RECORDS"}


@pytest.mark.parametrize(
    "copy",
    [
        {"into": "new", "settings": "keep"},
        {"into": "new", "settings": "mine", "mode": None},
        {"into": "existing", "edits": "edits", "duplicates": "skip"},
        {"into": "elsewhere"},
    ],
)
def test_the_web_helper_refuses_an_unknown_copy(tmp_path: Path, copy: dict[str, Any]) -> None:
    with pytest.raises(ValidationError, match="A copy goes into a new drawing") as refused:
        _web_copy(_mito_circular(), [{"recordKey": "mito", "start": 1, "end": 100}], tmp_path, copy)
    assert refused.value.diagnostic["code"] == "HELPER_PROTOCOL"


def test_a_paste_gives_the_pasted_records_no_depth_or_genetic_code_of_the_target(tmp_path: Path) -> None:
    from gbdraw.api import LosatSearchOptions
    from gbdraw.api.region_drawing import paste_region_request

    depth = tmp_path / "depth.tsv"
    depth.write_text("".join(f"NC_012920.1\t{position}\t3\n" for position in range(1, 101)), encoding="utf-8")
    target = LinearDiagramRequest(
        records=[
            RecordInput(GenBankInputSource(MITO), record_key="mito"),
            RecordInput(GenBankInputSource(MITO), record_key="mito-b"),
        ],
        options=LinearDiagramOptions(
            depth_track_files=[[str(depth)], [None]],
            losat_search=LosatSearchOptions(program="tlosatx", record_gencodes=(2, 2)),
        ),
    )
    pasted = paste_region_request(_vnig_like_canvas(), [RegionSelection("pair:1", 1, 400)], target)
    # The compatibility input in its canonical form, with no Depth for the pasted record.
    [track] = pasted.request.options.depth_tracks
    assert track.source == (str(depth), None, None)
    assert pasted.request.options.depth_track_files is None
    assert tuple(pasted.request.options.losat_search.record_gencodes) == (2, 2, None)
    assert len(resolve_request_records(pasted.request).records) == 3


def test_a_paste_into_a_target_with_an_anchor_feature_aligns_the_pasted_records_too() -> None:
    from gbdraw.api.region_drawing import paste_region_request
    from gbdraw.api.request_render import plan_linear_request

    # `anchor_feature` acts on every record a request draws; a paste keeps the target's option, so the pasted record
    # is aligned with the others (only stored translations and a Similarity alignment plan leave it where it is).
    target = LinearDiagramRequest(
        records=[RecordInput(GenBankInputSource(MITO), record_key="mito")],
        options=LinearDiagramOptions(anchor_feature="gene=COX1"),
    )
    source = LinearDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="m")])
    pasted = paste_region_request(source, [RegionSelection("m", 1, 16569)], target, duplicates="add")
    assert pasted.request.options.anchor_feature == target.options.anchor_feature
    assert plan_linear_request(pasted.request).feature_anchor.statuses == ("rotated", "rotated")


def test_same_file_contents_reads_sizes_first_and_hashes_only_files_of_equal_size(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from gbdraw.api.record_planning import SourceFileContents

    first, second, third = (tmp_path / name for name in ("a.gbk", "b.gbk", "c.gbk"))
    first.write_bytes(b"LOCUS one\n")
    second.write_bytes(b"LOCUS two, longer\n")
    third.write_bytes(b"LOCUS one\n")
    contents = SourceFileContents()
    hashed: list[str] = []
    digests = contents.digests
    monkeypatch.setattr(contents, "digests", lambda paths: (hashed.extend(paths), digests(paths))[1])
    assert not contents.same([str(first)], [str(second)])
    assert hashed == []
    assert contents.same([str(first)], [str(third)])
    assert hashed == [str(first), str(third)]
    # One file under two spellings, or through a link, is the same without a read.
    (tmp_path / "link.gbk").symlink_to(second)
    hashed.clear()
    assert contents.same([str(second), str(second)], [str(tmp_path / "." / "b.gbk"), str(tmp_path / "link.gbk")])
    assert hashed == []
    # One fingerprint for files on disk and for bytes held in memory, however they are chunked.
    assert SourceFileContents.fingerprint((b"LOCUS ", b"one\n")) == digests([str(first)])[0]


def test_a_pasted_drawing_is_saved_through_the_public_session_writer(tmp_path: Path) -> None:
    from gbdraw.api import SessionDrawingSpec, paste_region_drawing, save_session_document
    from gbdraw.session import SessionFormatError, session_to_request

    document = build_session_document(drawings=[
        SessionDrawingSpec(request=_vnig_like_canvas()),
        SessionDrawingSpec(request=LinearDiagramRequest(records=[RecordInput(GenBankInputSource(MITO), record_key="m")])),
    ], title="Copy")
    with materialize_session(document, output_directory=tmp_path / "out") as materialized:
        pasted = paste_region_drawing(materialized, [RegionSelection("pair:1", 1, 400)], drawing="circular", target="linear")
    with pytest.raises(SessionFormatError, match="alone"):
        save_session_document(tmp_path / "x.gbdraw", document=pasted.document, title="Other")
    written = save_session_document(tmp_path / "copy.gbdraw", document=pasted.document)
    assert written is pasted.document
    loaded = load_session_document(tmp_path / "copy.gbdraw")
    assert loaded.to_dict()["title"] == "Copy"
    with materialize_session(loaded, output_directory=tmp_path / "out2") as materialized:
        assert [record.record_key for record in session_to_request(materialized, drawing="linear").records] == ["m", "pair:1"]


_SOURCE_SPAN = re.compile(r'data-gbdraw-record-source-end="(\d+)" data-gbdraw-record-source-start="(\d+)"')


def _sixty_kb_record(record_id: str = "w") -> SeqRecord:
    from Bio.SeqFeature import FeatureLocation, SeqFeature

    record = SeqRecord(Seq("GGCATCGATTAC" * 5000), id=record_id, name=record_id, annotations={"molecule_type": "DNA"})
    record.features = [
        SeqFeature(FeatureLocation(start, start + 1000, 1), type="CDS", qualifiers={"locus_tag": [f"X{start}"]})
        for start in (6000, 12000, 42000)
    ]
    return record


def _given_back_unit(
    tmp_path: Path, windows: tuple[RecordWindow, ...] | None = None, record: SeqRecord | None = None
) -> SeqRecord:
    """The first unit ``resolve_request`` gives back for windows 5001-15000 and 40001-52000 of a 60 kb record (or for
    ``windows`` of ``record``): still a window of that record when there are several, drawing its bases 5001-15000."""

    import copy

    from gbdraw.api import InMemoryRecordSource, resolve_request

    planned = resolve_request(_unit_request(tmp_path, [RecordInput(
        InMemoryRecordSource(record or _sixty_kb_record()), record_key="w",
        windows=windows or (RecordWindow(5001, 15000), RecordWindow(40001, 52000)),
    )]))
    return copy.deepcopy(planned.records[0].source.record)  # type: ignore[union-attr]


# Records whose axis draws the source bases 5001-15000 of the 60 kb record: a unit given back while it is still one
# of several windows, that unit edited since, a lone window given back, and ``apply_region_specs`` crops, forward
# and reverse-complemented (the axis then runs from 15000 down to 5001).
CUT_RECORDS = ("given-back", "edited", "lone-window", "crop", "reversed-crop")


def _record_of_kind(kind: str, tmp_path: Path) -> SeqRecord:
    from gbdraw.api import apply_region_specs, parse_region_specs
    from gbdraw.io.record_select import reverse_records

    if kind in ("crop", "reversed-crop"):
        spec = "w:5001-15000" + (":rc" if kind == "reversed-crop" else "")
        return apply_region_specs([_sixty_kb_record()], parse_region_specs([spec]))[0]
    if kind == "lone-window":
        return _given_back_unit(tmp_path, (RecordWindow(5001, 15000),))
    if kind == "whole":
        return _sixty_kb_record()
    if kind == "reversed-whole":
        return reverse_records([_sixty_kb_record()], True)[0]
    unit = _given_back_unit(tmp_path)
    if kind == "edited":
        unit.features[0].qualifiers["product"] = ["edited"]
    return unit


def _unit_request(tmp_path: Path, records: list[RecordInput], **options: Any) -> LinearDiagramRequest:
    from gbdraw.api import RenderOutputRequest

    layout = options.pop("layout", None) or LinearMultiRecordOptions()
    return LinearDiagramRequest(
        records=tuple(records), options=LinearDiagramOptions(**options), layout=layout,
        output=RenderOutputRequest(output_prefix="live", output_directory=tmp_path, overwrite=True),
    )


def _held(record: SeqRecord, key: str) -> RecordInput:
    from gbdraw.api import InMemoryRecordSource

    return RecordInput(InMemoryRecordSource(record), record_key=key)


def _drawn_source_spans(request: LinearDiagramRequest, tmp_path: Path) -> set[tuple[int, int]]:
    """The source bases each record of ``request`` draws, read from the figure."""

    render_request(request)
    return {(int(start), int(end)) for end, start in _SOURCE_SPAN.findall((tmp_path / "live.svg").read_text())}


@pytest.mark.parametrize("kind", [*CUT_RECORDS, "reversed-whole", "whole"])
def test_a_region_of_a_record_is_read_in_the_source_bases_its_axis_draws(kind: str, tmp_path: Path) -> None:
    """A record cut from another draws the bases of that record on its axis, and a region of it names those bases:
    region 6001-8000 of a record drawing 5001-15000 draws 6001-8000, not its own bases 6001-8000 (11001-13000 of the
    source) (OV-4860, OV-4862). A reversed record keeps its axis running down; a whole record reverse-complemented
    in memory draws its source bases from 60000 down to 1 and reads them too. A whole record names its own bases
    (guard)."""

    source = _unit_request(tmp_path, [_held(_record_of_kind(kind, tmp_path), "a")])
    derived = derive_region_request(source, [RegionSelection("a", 6001, 8000)]).request
    assert _drawn_source_spans(derived, tmp_path) == {(6001, 8000)}
    reversed_axis = 'data-gbdraw-record-source-step="-1"' in (tmp_path / "live.svg").read_text()
    assert reversed_axis == kind.startswith("reversed")


@pytest.mark.parametrize(
    ("kind", "aligned"),
    [*((kind, False) for kind in CUT_RECORDS), ("given-back", True)],
    ids=[*(f"{kind}-plain" for kind in CUT_RECORDS), "given-back-aligned"],
)
def test_a_region_of_a_cut_record_pastes_the_bases_its_axis_draws(kind: str, aligned: bool, tmp_path: Path) -> None:
    """Pasted into another drawing, plain or with records placed by hand, the region draws the bases it names in the
    record it was cut from (OV-4860, OV-4862)."""

    from gbdraw.api import LinearRecordTranslation
    from gbdraw.api.region_drawing import paste_region_request

    source = _unit_request(tmp_path, [_held(_record_of_kind(kind, tmp_path), "a")])
    others = [_held(_sixty_kb_record("other"), "x")]
    layout = None
    if aligned:
        others.append(_held(_sixty_kb_record("third"), "z"))
        layout = LinearMultiRecordOptions(
            record_translations=(LinearRecordTranslation("x", x=30.0), LinearRecordTranslation("z", x=0.0))
        )
    target = _unit_request(tmp_path, others, layout=layout)
    pasted = paste_region_request(source, [RegionSelection("a", 6001, 8000)], target).request
    drawn = _drawn_source_spans(pasted, tmp_path)
    assert (6001, 8000) in drawn
    assert (11001, 13000) not in drawn


@pytest.mark.parametrize("kind", CUT_RECORDS)
@pytest.mark.parametrize(("start", "end"), [(1001, 4000), (14001, 16000), (20001, 30000)])
def test_a_region_of_a_cut_record_outside_the_bases_it_draws_is_refused(
    start: int, end: int, kind: str, tmp_path: Path
) -> None:
    """A region naming bases the record does not draw is refused when it is chosen, in the coordinates it was given
    in, not measured against its own 10,000 bases or the 60 kb record it was cut from (OV-4860, OV-4862)."""

    source = _unit_request(tmp_path, [_held(_record_of_kind(kind, tmp_path), "a")])
    with pytest.raises(ValidationError, match=r"is outside 5001\.\.15000") as refusal:
        derive_region_request(source, [RegionSelection("a", start, end)])
    assert refusal.value.diagnostic == {"code": "REGION_INVALID", "field": "region", "reason": "RECORD_BOUNDS"}


def test_a_region_across_the_origin_of_a_reversed_whole_record_is_refused_when_chosen(tmp_path: Path) -> None:
    """A circular record reverse-complemented in memory reads its regions in its source bases, but no window of it
    crosses the origin: region 58001-2000 is refused when it is chosen, as one that ends before it starts, not after
    it was accepted, when the window is cut (OV-4862)."""

    from gbdraw.api.region_drawing import StartAfterEndRegion

    record = _record_of_kind("reversed-whole", tmp_path)
    record.annotations["topology"] = "circular"
    source = _unit_request(tmp_path, [_held(record, "a")])
    with pytest.raises(StartAfterEndRegion) as refusal:
        derive_region_request(source, [RegionSelection("a", 58001, 2000)])
    assert refusal.value.diagnostic == {"code": "REGION_INVALID", "field": "region", "reason": "START_AFTER_END"}


@pytest.mark.parametrize("kind", CUT_RECORDS)
def test_an_annotation_of_a_cut_record_is_kept_by_the_region_that_holds_it(kind: str, tmp_path: Path) -> None:
    """An annotation span in the bases the record draws is carried by a region that holds it in those bases
    (OV-4860, OV-4862)."""

    annotations = AnnotationOptions(sets=(AnnotationSet(id="marks", annotations=(
        RegionAnnotation("in-span", CoordinateSpan(None, 11500, 12000)),
        RegionAnnotation("out-span", CoordinateSpan(None, 6000, 7000)),
    )),))
    source = _unit_request(tmp_path, [_held(_record_of_kind(kind, tmp_path), "a")], annotations=annotations)
    derived = derive_region_request(source, [RegionSelection("a", 11001, 14000)])
    [marks] = derived.request.options.annotations.sets
    assert [item.id for item in marks.annotations] == ["in-span"]
    assert _drawn_source_spans(derived.request, tmp_path) == {(11001, 14000)}


def _circular_sixty_kb_record() -> SeqRecord:
    record = _sixty_kb_record()
    record.annotations["topology"] = "circular"
    return record


def _cut_record(kind: str, tmp_path: Path) -> SeqRecord:
    """A record of ``kind`` (``_record_of_kind``), or a unit given back reversed, or one drawing 45001..15000 across
    the origin of a circular 60 kb record."""

    if kind == "reversed-unit":
        return _given_back_unit(tmp_path, (RecordWindow(5001, 15000, True), RecordWindow(40001, 52000, True)))
    if kind == "across-origin":
        return _given_back_unit(
            tmp_path, (RecordWindow(45001, 15000), RecordWindow(20001, 22000)), _circular_sixty_kb_record()
        )
    return _record_of_kind(kind, tmp_path)


def _source_feature(request: DiagramRequest, record_key: str, source_start: int) -> tuple[str, str]:
    """The biological feature ID and stable hash of the feature of ``record_key`` that starts at ``source_start``
    (0-based) in the record the source feature catalog reads (the source of a cut record)."""

    collection = resolve_request_records(request)
    item = next(item for item in collection.provenance if item.record_identity_key == record_key)
    entry = next(entry for entry in item.source_feature_catalog if entry.location_parts[0][0] == source_start)
    return entry.biological_feature_id, entry.stable_feature_id


_FEATURE_KINDS = (*CUT_RECORDS, "reversed-unit", "across-origin", "reversed-whole", "whole")


@pytest.mark.parametrize("operation", ["derive", "paste"])
@pytest.mark.parametrize("kind", _FEATURE_KINDS)
def test_a_feature_of_a_cut_record_draws_the_bases_it_spans_in_the_source(
    kind: str, operation: str, tmp_path: Path
) -> None:
    """The feature catalog of a cut record holds the bases of the record it was cut from, and a region chosen by
    feature reads them as a region given by coordinates does: the feature at 6001-7000 of a record drawing
    5001-15000 draws 6001-7000, not its own bases 6001-7000 (11001-12000 of the source), and the feature at
    12001-13000 is drawn, not refused as outside its 10,000 bases. A whole record reads its own bases (guard)."""

    from gbdraw.api.region_drawing import FeatureRegionSelection, paste_region_request

    source = _unit_request(tmp_path, [_held(_cut_record(kind, tmp_path), "a")])
    target = _unit_request(tmp_path, [_held(_sixty_kb_record("other"), "x")])
    for start in (6000, 12000):
        selection = [FeatureRegionSelection("a", _source_feature(source, "a", start)[0])]
        if operation == "derive":
            drawn = _drawn_source_spans(derive_region_request(source, selection).request, tmp_path)
        else:
            drawn = _drawn_source_spans(paste_region_request(source, selection, target).request, tmp_path) - {(1, 60000)}
        assert drawn == {(start + 1, start + 1000)}


@pytest.mark.parametrize(("spec", "margin", "drawn"), [
    ("w:6501-15000", 0, (6501, 7000)),
    ("w:6501-15000", 500, (6501, 7500)),
    ("w:6501-15000:rc", 500, (6501, 7500)),
    ("w:4001-6500", 500, (5501, 6500)),
    ("w:1-6500", 0, (6001, 6500)),
    ("w:1-6500", 500, (5501, 6500)),
])
def test_a_feature_cut_by_the_edge_of_a_record_draws_the_part_the_record_draws(
    spec: str, margin: int, drawn: tuple[int, int], tmp_path: Path
) -> None:
    """A feature that the record's edge cuts gives the part of it the record draws, and the margin around it stops at
    the bases the record draws: chosen on a record drawing 6501-15000, the feature at 6001-7000 draws 6501-7000."""

    from gbdraw.api import apply_region_specs, parse_region_specs
    from gbdraw.api.region_drawing import FeatureRegionSelection

    record = apply_region_specs([_sixty_kb_record()], parse_region_specs([spec]))[0]
    source = _unit_request(tmp_path, [_held(record, "a")])
    selection = [FeatureRegionSelection("a", _source_feature(source, "a", 6000)[0])]
    derived = derive_region_request(source, selection, margin=margin).request
    assert _drawn_source_spans(derived, tmp_path) == {drawn}


def _edited_cut_source(kind: str, tmp_path: Path) -> tuple[LinearDiagramRequest, str, str]:
    """A drawing of the cut record ``kind`` with a label on the features at 6001-7000 and 12001-13000, an identity
    annotation on the first, and a color row naming the first by its stable hash; with the two feature IDs."""

    from pandas import DataFrame

    from gbdraw.api import ColorOptions

    record = _cut_record(kind, tmp_path)
    plain = _unit_request(tmp_path, [_held(record, "a")])
    (first, stable), (second, _stable) = (_source_feature(plain, "a", start) for start in (6000, 12000))
    table = DataFrame([("CDS", "hash", stable, "#ff00ff", "mine")],
                      columns=["feature_type", "qualifier_key", "value", "color", "caption"])
    source = _unit_request(
        tmp_path, [_held(record, "a")],
        feature_overrides=(FeatureOverride("a", first, label_text="FIRST"), FeatureOverride("a", second, label_text="SECOND")),
        annotations=AnnotationOptions(sets=(AnnotationSet(id="marks", annotations=(
            RegionAnnotation("on-first", FeatureIdentitySpan("a", first)),
        )),)),
        colors=ColorOptions(color_table=table),
    )
    return source, first, second


@pytest.mark.parametrize("kind", [*CUT_RECORDS, "reversed-unit", "across-origin"])
def test_a_region_of_a_cut_record_keeps_the_edits_of_the_features_it_draws(kind: str, tmp_path: Path) -> None:
    """A region given in the source bases a cut record draws keeps the label, identity annotation and color of the
    features it draws, read in those bases: region 5501-8500 keeps those of the feature at 6001-7000, and region
    11501-14000 carries only the label of the feature at 12001-13000, which it draws."""

    from gbdraw.api.region_drawing import paste_region_request

    source, first, second = _edited_cut_source(kind, tmp_path)
    target = _unit_request(tmp_path, [_held(_sixty_kb_record("other"), "x")])
    for (start, end), feature, label, annotated in (((5501, 8500), first, "FIRST", True), ((11501, 14000), second, "SECOND", False)):
        derived = derive_region_request(source, [RegionSelection("a", start, end)])
        assert [(row.biological_feature_id, row.label_text) for row in derived.request.options.feature_overrides] == [
            (feature, label)
        ]
        [marks] = derived.request.options.annotations.sets
        assert [item.id for item in marks.annotations] == (["on-first"] if annotated else [])
        assert ("ANNOTATIONS_OUTSIDE" in [item.kind for item in derived.not_carried]) is not annotated
        pasted = paste_region_request(source, [RegionSelection("a", start, end)], target).request
        assert [row.label_text for row in pasted.options.feature_overrides] == [label]
        colors = pasted.options.colors
        rows = [] if colors is None or colors.color_table is None else colors.color_table["color"].tolist()
        assert rows == (["#ff00ff"] if annotated else [])


@pytest.mark.parametrize("reverse", [False, True])
def test_a_region_across_the_cut_of_a_whole_turn_crop_is_refused_as_crossing_it(reverse: bool, tmp_path: Path) -> None:
    """A crop of a whole circular record from 30001 round to 30000 draws every base, cut between 30000 and 30001: a
    region across that cut is refused with words that say so, not as outside the bases it draws."""

    from gbdraw.api import apply_region_specs, parse_region_specs

    spec = "w:30001-30000:origin" + (":rc" if reverse else "")
    record = apply_region_specs([_circular_sixty_kb_record()], parse_region_specs([spec]))[0]
    source = _unit_request(tmp_path, [_held(record, "a")])
    with pytest.raises(ValidationError, match=r"runs across the cut between bases 30000 and 30001") as refusal:
        derive_region_request(source, [RegionSelection("a", 29000, 31000)])
    assert "outside" not in str(refusal.value)
    assert refusal.value.diagnostic == {"code": "REGION_INVALID", "field": "region", "reason": "RECORD_BOUNDS"}


@pytest.mark.parametrize(("start", "end"), [(5001, 15000), (5501, 8500)])
def test_a_pasted_unit_keeps_the_color_of_a_feature_named_by_the_key_it_draws_under(
    start: int, end: int, tmp_path: Path
) -> None:
    """A unit given back while it is still a window of record ``w`` draws its features as instances of ``w``, and a
    color row names them so (OV-4863). Pasted whole, it still draws under ``w``; pasted in part, under its new key:
    either way the pasted rows name its features by the key it draws under there, and they keep their color."""

    from pandas import DataFrame

    from gbdraw.api import ColorOptions
    from gbdraw.api.region_drawing import paste_region_request
    from gbdraw.features.ids import exact_value_pattern, feature_instance

    unit = _given_back_unit(tmp_path)
    plain = _unit_request(tmp_path, [_held(unit, "a")])
    first, _stable = _source_feature(plain, "a", 6000)
    table = DataFrame([("CDS", "hash", exact_value_pattern(feature_instance(first, "w")), "#ff00ff", "mine")],
                      columns=["feature_type", "qualifier_key", "value", "color", "caption"])
    source = _unit_request(tmp_path, [_held(unit, "a")], colors=ColorOptions(color_table=table))
    render_request(source)
    assert "#ff00ff" in (tmp_path / "live.svg").read_text()
    target = _unit_request(tmp_path, [_held(_sixty_kb_record("other"), "x")])
    pasted = paste_region_request(source, [RegionSelection("a", start, end)], target).request
    render_request(pasted)
    assert "#ff00ff" in (tmp_path / "live.svg").read_text()


@pytest.mark.parametrize(("start", "end"), [(5001, 15000), (5501, 8500), (6001, 7000)])
def test_a_derived_part_of_a_unit_keeps_the_color_of_a_feature_named_by_the_key_it_draws_under(
    start: int, end: int, tmp_path: Path
) -> None:
    """A color row names a feature of a unit still a window of record ``w`` as an instance of ``w``. A drawing of the
    whole unit still draws under ``w``; a drawing of part of it draws under the unit's own key: either way the feature
    keeps its color (OV-4920)."""

    from pandas import DataFrame

    from gbdraw.api import ColorOptions
    from gbdraw.features.ids import exact_value_pattern, feature_instance

    unit = _given_back_unit(tmp_path)
    plain = _unit_request(tmp_path, [_held(unit, "a")])
    first, _stable = _source_feature(plain, "a", 6000)
    table = DataFrame([("CDS", "hash", exact_value_pattern(feature_instance(first, "w")), "#ff00ff", "mine")],
                      columns=["feature_type", "qualifier_key", "value", "color", "caption"])
    source = _unit_request(tmp_path, [_held(unit, "a")], colors=ColorOptions(color_table=table))
    derived = derive_region_request(source, [RegionSelection("a", start, end)]).request
    render_request(derived)
    assert "#ff00ff" in (tmp_path / "live.svg").read_text()


def _origin_feature_record() -> SeqRecord:
    """The circular 60 kb record with a feature across its origin, 59501-60000 and 1-500."""

    from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature

    record = _circular_sixty_kb_record()
    location = CompoundLocation([FeatureLocation(59500, 60000, 1), FeatureLocation(0, 500, 1)])
    record.features.append(SeqFeature(location, type="CDS", qualifiers={"locus_tag": ["ORIGIN"]}))
    return record


@pytest.mark.parametrize("kind", ["crop", "unit"])
@pytest.mark.parametrize(("source_start", "drawn"), [(6000, (6001, 6500)), (59500, (1, 500))])
def test_a_feature_cut_by_the_edge_of_a_record_cut_from_base_1_draws_the_part_the_record_draws(
    kind: str, source_start: int, drawn: tuple[int, int], tmp_path: Path
) -> None:
    """A record cut from base 1 of another draws the same bases as its own, but a feature its edge cuts still gives
    the part it draws: on a crop or a unit given back drawing 1-6500, the feature at 6001-7000 draws 6001-6500, and
    the feature across the origin of the circular record draws 1-500; neither is refused as outside its 6,500
    bases."""

    from gbdraw.api import apply_region_specs, parse_region_specs
    from gbdraw.api.region_drawing import FeatureRegionSelection

    if kind == "crop":
        record = apply_region_specs([_origin_feature_record()], parse_region_specs(["w:1-6500"]))[0]
    else:
        record = _given_back_unit(tmp_path, (RecordWindow(1, 6500), RecordWindow(40001, 52000)), _origin_feature_record())
    source = _unit_request(tmp_path, [_held(record, "a")])
    selection = [FeatureRegionSelection("a", _source_feature(source, "a", source_start)[0])]
    [derived] = derive_region_request(source, selection).request.records
    # The record's own bases are its source bases, so the window names them (the figure writes no source span then).
    assert [(window.start, window.end) for window in derived.windows] == [drawn]


_FEATURE_GROUP = re.compile(r'<g [^>]*data-gbdraw-slot-id="features"[^>]*>')
_FEATURE_FILL = re.compile(r'<path [^>]*data-gbdraw-feature-id="[^"]*"[^>]*data-gbdraw-record-index="(\d+)"[^>]*fill="([^"]*)"')


def _feature_groups(svg: str) -> list[tuple[str | None, str, int, int]]:
    """Each record's feature group in ``svg``: its record key (none in a drawing of one record), the height it is
    drawn at (its row), and how many of its features are filled magenta and green."""

    fills = _FEATURE_FILL.findall(svg)
    groups = []
    for tag in _FEATURE_GROUP.findall(svg):
        key = re.search(r'data-record-key="([^"]*)"', tag)
        index = re.search(r'data-gbdraw-record-index="(\d+)"', tag)
        height = re.findall(r"translate\([^,]*,([^)]*)\)", tag)
        assert index is not None and height
        colors = [color for record, color in fills if record == index.group(1)]
        groups.append((key and key.group(1), height[-1], colors.count("#ff00ff"), colors.count("#00ff00")))
    return groups


@pytest.mark.parametrize("unit_key", ["a", "w"])
@pytest.mark.parametrize("edits", ["edits", "records"])
@pytest.mark.parametrize("own_color", [None, "#00ff00"])
def test_a_pasted_whole_unit_draws_under_its_own_key_beside_the_record_it_is_a_window_of(
    unit_key: str, edits: str, own_color: str | None, tmp_path: Path
) -> None:
    """A unit given back whole while it is still a window of record ``w`` draws under ``w``'s key in its source.
    Pasted whole into a drawing of ``w`` itself, it draws under the key the paste gives it, in a row of its own: its
    color comes with it by that key, and ``w``'s own feature keeps its color, none or the target's own row. So it
    does when the unit was given back under ``w``, its record's own key, too (DL-114 (7))."""

    from pandas import DataFrame

    from gbdraw.api import ColorOptions
    from gbdraw.api.region_drawing import paste_region_request
    from gbdraw.features.ids import exact_value_pattern, feature_instance

    unit = _given_back_unit(tmp_path)
    plain = _unit_request(tmp_path, [_held(unit, "a")])
    first, _stable = _source_feature(plain, "a", 6000)

    def colors(color: str) -> ColorOptions:
        return ColorOptions(color_table=DataFrame(
            [("CDS", "hash", exact_value_pattern(feature_instance(first, "w")), color, "mine")],
            columns=["feature_type", "qualifier_key", "value", "color", "caption"],
        ))

    source = _unit_request(tmp_path, [_held(unit, unit_key)], colors=colors("#ff00ff"))
    target = _unit_request(
        tmp_path, [_held(_sixty_kb_record(), "w")], **({} if own_color is None else {"colors": colors(own_color)})
    )
    render_request(target)
    [(_key, _row, _magenta, green)] = _feature_groups((tmp_path / "live.svg").read_text())
    pasted = paste_region_request(source, [RegionSelection(unit_key, 5001, 15000)], target, edits=edits)
    render_request(pasted.request)
    [(w_key, w_row, w_magenta, w_green), (a_key, a_row, a_magenta, a_green)] = _feature_groups(
        (tmp_path / "live.svg").read_text()
    )
    assert (w_key, a_key) == ("w", *pasted.pasted_record_keys)
    assert a_key != "w"
    assert w_row != a_row
    assert (w_magenta, w_green) == (0, green)
    assert (a_magenta, a_green) == ((1, 0) if edits == "edits" else (0, 0))


@pytest.mark.parametrize("edits", ["edits", "records"])
def test_a_whole_unit_pasted_beside_another_planning_s_unit_of_its_record_is_refused_at_save_with_a_code(
    edits: str, tmp_path: Path
) -> None:
    """A unit of ``w`` given back under ``w`` and pasted whole into a drawing that holds a unit of another planning
    of ``w`` under ``a`` draws under ``w`` with a window of its own, beside ``a`` in their row. No Session form
    replays the two as drawn (the base wrote one that drew another figure), so the save is refused with a code
    (DL-114 (7))."""

    import copy

    from gbdraw.api import InMemoryRecordSource, resolve_request, save_session_document
    from gbdraw.api.region_drawing import paste_region_request
    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.session import SessionConversionError

    planned = resolve_request(_unit_request(tmp_path, [RecordInput(
        InMemoryRecordSource(_sixty_kb_record()), record_key="w",
        windows=(RecordWindow(5001, 15000), RecordWindow(40001, 52000)),
    )]))
    other = copy.deepcopy(planned.records[1].source.record)  # type: ignore[union-attr]
    source = _unit_request(tmp_path, [_held(_given_back_unit(tmp_path), "w")])
    pasted = paste_region_request(
        source, [RegionSelection("w", 5001, 15000)], _unit_request(tmp_path, [_held(other, "a")]), edits=edits
    ).request
    assert [record.record_key for record in pasted.records] == ["a", "w"]
    render_request(pasted)
    with pytest.raises(SessionConversionError, match="cannot hold this drawing") as caught:
        save_session_document(tmp_path / "saved.gbdraw", pasted)
    assert stated_diagnostic(caught.value) == {"code": "INPUT_INVALID", "field": "records"}


@pytest.mark.parametrize("batch", [False, True])
def test_a_circular_drawing_that_took_a_whole_unit_takes_another_whole_record(batch: bool, tmp_path: Path) -> None:
    """A whole unit pasted into a Circular drawing draws its one window, all of its bases, under its own key: the
    drawing still draws whole records, so a second paste of a whole record goes in too (DL-114 (7))."""

    from gbdraw.api import CircularBatchRequest, RenderOutputRequest
    from gbdraw.api.region_drawing import paste_region_request

    unit = _given_back_unit(tmp_path)
    host = _held(_sixty_kb_record("host"), "h")
    target: CircularDiagramRequest | CircularBatchRequest = (
        CircularBatchRequest(records=(host,), outputs=(
            RenderOutputRequest(output_prefix="c0", output_directory=tmp_path, overwrite=True),
        ))
        if batch else CircularDiagramRequest(records=(host,))
    )
    first = paste_region_request(_unit_request(tmp_path, [_held(unit, "a")]), [RegionSelection("a", 5001, 15000)], target)
    third = _unit_request(tmp_path, [_held(_sixty_kb_record("third"), "z")])
    second = paste_region_request(third, [RegionSelection("z", 1, 60000)], first.request)
    assert [record.record_key for record in second.request.records] == ["h", "a", "z"]
    # A window that draws less of its record is a range: the drawing takes nothing more.
    ranged = CircularDiagramRequest(records=(replace(host, windows=(RecordWindow(1, 59999),)),))
    with pytest.raises(CopyRefused) as refused:
        paste_region_request(third, [RegionSelection("z", 1, 60000)], ranged)
    assert refused.value.reason == "CIRCULAR_RANGE_TARGET"
