"""The axis geometry each record's track-slot metadata carries (Select region).

Python writes, per drawn record, where its axis lies in the frame of the
record's drawn group and which source base each drawn base shows
(``gbdraw.render.track_slot_metadata``). The Web's pointer converter
(``gbdraw/web/js/services/region-axis.js``) reads the same vectors
(``tests/web/region-axis.test.mjs``): each probe is a point in the record's
frame and the display index and source base Python says it shows.

Rewrite the vectors with ``python tests/test_region_axis_geometry.py`` after an
intended change.
"""

from __future__ import annotations

import json
import math
import re
from functools import cache
from pathlib import Path
from typing import Any
from xml.etree import ElementTree

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, Location, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.api.config import apply_config_overrides
from gbdraw.api.options import CircularDiagramOptions, LinearDiagramOptions
from gbdraw.api.request_render import plan_request
from gbdraw.api.requests import (
    CircularDiagramRequest,
    CircularMultiRecordOptions,
    FastaInputSource,
    GenBankInputSource,
    InMemoryRecordSource,
    LinearDiagramRequest,
    RecordDisplayOptions,
    RecordInput,
    RecordPresentation,
)
from gbdraw.features.factory import FeatureLayerMode, create_feature_layers
from gbdraw.features.tracks import get_feature_ends
from gbdraw.io.regions import parse_region_spec
from gbdraw.layout.record_coordinates import CirclePlace
from gbdraw.web_support.feature_metadata import extract_features_from_records_payload

INPUTS = Path(__file__).parent / "test_inputs"
LAMBDA = INPUTS / "NC_001416.gb"
MITO = INPUTS / "HmmtDNA.gbk"
FASTA = INPUTS / "NC_013668.fasta"
VECTORS = Path(__file__).parent / "fixtures" / "region_axis_geometry_vectors.json"
SVG = "{http://www.w3.org/2000/svg}"


def _linear(*records: RecordInput, overrides: dict[str, object] | None = None) -> Any:
    return plan_request(
        LinearDiagramRequest(records=records, options=LinearDiagramOptions(config_overrides=overrides or {}))
    ).build().drawing


def _circular_plan(*records: RecordInput, grid: bool = False, one_circle: bool = False) -> Any:
    layout = CircularMultiRecordOptions(record_layout="one_circle" if one_circle else "grid")
    return plan_request(CircularDiagramRequest(records=records, layout=layout if grid or one_circle else None))


def _circular(*records: RecordInput, grid: bool = False, one_circle: bool = False) -> Any:
    return _circular_plan(*records, grid=grid, one_circle=one_circle).build()


# Circular mode draws every record as a circle; only a circular record (its
# display option, else its file's topology) with no region applied has an
# origin a span may cross (the annotation resolver's rule).
NOT_CIRCULAR = {
    # lambda's LOCUS line says linear.
    "circular-linear-topology": (RecordInput(GenBankInputSource(str(LAMBDA)), record_key="lambda"),),
    # A FASTA record has no topology, and "Circular record" is off by default.
    "circular-fasta-only": (RecordInput(FastaInputSource(str(FASTA)), record_key="fasta"),),
    # A crop that keeps every base of a circular record still has no origin (OV-2486).
    "circular-whole-crop": (
        RecordInput(GenBankInputSource(str(MITO)), record_key="crop", region=parse_region_spec("NC_012920.1:1-16569")),
    ),
}


def _drawings() -> dict[str, Any]:
    return {
        "linear-single": _linear(RecordInput(GenBankInputSource(str(LAMBDA)), record_key="lambda")),
        "linear-wrap-reverse": _linear(
            RecordInput(
                GenBankInputSource(str(LAMBDA)),
                record_key="lambda",
                presentation=RecordPresentation(reverse_complement=True),
            ),
            overrides={"canvas.linear.wrap_length": 20_000},
        ),
        "linear-two-records-crop-reverse": _linear(
            RecordInput(
                GenBankInputSource(str(LAMBDA)),
                record_key="crop",
                region=parse_region_spec("NC_001416.1:1001-9000:rc"),
            ),
            RecordInput(GenBankInputSource(str(LAMBDA)), record_key="whole"),
        ),
        "circular-display-start": _circular(
            RecordInput(
                GenBankInputSource(str(MITO)),
                record_key="mito",
                display=RecordDisplayOptions(start_coordinate=16_000),
            )
        ),
        "circular-multi-record-canvas": _circular(
            RecordInput(GenBankInputSource(str(MITO)), record_key="mito"),
            RecordInput(GenBankInputSource(str(LAMBDA)), record_key="lambda", display=RecordDisplayOptions(is_circular=True)),
            grid=True,
        ),
        # Records that share one circle: each holds a sector of it (OV-4085).
        "circular-one-circle": _circular(
            RecordInput(GenBankInputSource(str(MITO)), record_key="mito"),
            RecordInput(GenBankInputSource(str(LAMBDA)), record_key="lambda"),
            RecordInput(
                GenBankInputSource(str(MITO)), record_key="crop", region=parse_region_spec("NC_012920.1:2001-6000")
            ),
            one_circle=True,
        ),
        **{name: _circular(*records) for name, records in NOT_CIRCULAR.items()},
    }


def _source_base(source: dict[str, int], index: int) -> int:
    """The payload's documented map from a display index to a source base."""

    return (source["anchorBase"] - 1 + source["step"] * index) % source["sourceLength"] + 1


def _record_offset(source: dict[str, int], base: int) -> int:
    """The 0-based base of the drawn record (its feature coordinates) that shows source ``base``."""

    return (source["step"] * (base - source["recordBase"])) % source["sourceLength"]


def _probe_indexes(drawn_length: int) -> list[int]:
    return sorted({0, 1, drawn_length // 3, drawn_length // 2, drawn_length - 1})


def _probes(axis: dict[str, Any]) -> list[dict[str, Any]]:
    """Points at the middle of a few drawn bases, with the base each shows."""

    source = axis["source"]
    probes: list[dict[str, Any]] = []
    for index in _probe_indexes(source["drawnLength"]):
        if axis["kind"] == "circular":
            radius = (axis["bandInnerPx"] + axis["bandOuterPx"]) / 2
            angle = math.radians(axis["startAngleDeg"] + axis["degreesPerBp"] * (index + 0.5))
            point = [radius * math.cos(angle), radius * math.sin(angle)]
        else:
            row = next(row for row in axis["rows"] if row["displayStart"] <= index < row["displayEnd"])
            px_per_bp = (row["xEndPx"] - row["xStartPx"]) / (row["displayEnd"] - row["displayStart"])
            point = [row["xStartPx"] + px_per_bp * (index - row["displayStart"] + 0.5), row["yPx"]]
        base = _source_base(source, index)
        probes.append(
            {
                "point": [round(value, 6) for value in point],
                "displayIndex": index,
                "sourceBase": base,
                "recordOffset": _record_offset(source, base),
            }
        )
    return probes


# A 3,000 bp circular record whose features are drawn in more than one piece in some views: joins over the
# origin, minus-strand joins in GenBank order, parts written in reverse order, three-part joins, and joins inside
# the window rec:2601-400:origin (OV-4229, OV-4230).
FEATURE_RECORD_LENGTH = 3_000


def _join(*parts: tuple[int, int], strand: int = 1) -> CompoundLocation:
    return CompoundLocation([SimpleLocation(start, end, strand=strand) for start, end in parts])


FEATURES: dict[str, Location] = {
    "early": SimpleLocation(200, 300, 1),
    "late": SimpleLocation(2700, 2800, 1),
    "overOrigin": _join((2900, 3000), (0, 100)),
    "overOriginMinus": _join((0, 100), (2900, 3000), strand=-1),
    "splicedPlus": _join((1000, 1100), (1200, 1300)),
    # complement(join(1501..1600,1701..1800)) as GenBank reads it.
    "splicedMinus": _join((1700, 1800), (1500, 1600), strand=-1),
    "minusAscending": _join((2000, 2050), (2100, 2150), strand=-1),
    "threePart": _join((2200, 2250), (2300, 2350), (2400, 2450)),
    "threePartMinus": _join((1950, 1980), (1900, 1930), (1850, 1880), strand=-1),
    "ends": _join((0, 50), (2950, 3000)),
    "transOrder": _join((600, 650), (400, 450)),
    "windowSpliced": _join((2620, 2650), (2660, 2690)),
    "windowMinus": _join((340, 370), (300, 330), strand=-1),
}


def _feature_view(region: str | None = None, *, rc: bool = False, start: int | None = None) -> RecordInput:
    record = SeqRecord(
        Seq(("ACGTTGCA" * 400)[:FEATURE_RECORD_LENGTH]), id="rec", name="rec", description="features",
        annotations={"molecule_type": "DNA", "topology": "circular"},
    )
    record.features = [
        SeqFeature(location, type="CDS", qualifiers={"locus_tag": [tag]}) for tag, location in FEATURES.items()
    ]
    return RecordInput(
        InMemoryRecordSource(record), record_key="rec",
        region=parse_region_spec(region) if region else None,
        presentation=RecordPresentation(reverse_complement=rc),
        display=RecordDisplayOptions(start_coordinate=start),
    )


FEATURE_VIEWS: dict[str, dict[str, Any]] = {
    "whole": {},
    "whole-rc": {"rc": True},
    "display-start": {"start": 1_001},
    "window": {"region": "rec:2601-400:origin"},
    "window-rc": {"region": "rec:2601-400:origin:rc"},
    "crop-rc": {"region": "rec:101-2900:rc"},
}


def _feature_plans() -> dict[str, tuple[str, Any]]:
    """Each feature case's mode and plan: every view in both modes, and the record on a circle it shares (mode
    ``one-circle``)."""

    no_labels = CircularDiagramOptions(config=apply_config_overrides(None, {"labels.circular.scope": "none"}))
    plans: dict[str, tuple[str, Any]] = {}
    for view, options in FEATURE_VIEWS.items():
        plans[f"features-circular-{view}"] = ("circular", plan_request(
            CircularDiagramRequest(records=(_feature_view(**options),), options=no_labels)
        ))
        plans[f"features-linear-{view}"] = ("linear", plan_request(
            LinearDiagramRequest(records=(_feature_view(**options),), options=LinearDiagramOptions())
        ))
    other = SeqRecord(
        Seq("ACGT" * 500), id="other", name="other", annotations={"molecule_type": "DNA", "topology": "circular"}
    )
    for view in ("whole", "whole-rc"):
        plans[f"features-one-circle-{view}"] = ("one-circle", plan_request(CircularDiagramRequest(
            records=(_feature_view(**FEATURE_VIEWS[view]), RecordInput(InMemoryRecordSource(other), record_key="other")),
            options=no_labels, layout=CircularMultiRecordOptions(record_layout="one_circle"),
        )))
    return plans


def _expected_midpoints(mode: str, plan: Any, source: dict[str, Any]) -> dict[str, float]:
    """The display position of the middle of what Python draws for each feature of the plan's first record: its
    drawn blocks and connector lines (``get_feature_ends``, over the origin only on an axis whose spans may cross
    it), mapped by the payload's documented map from a record offset to a display index."""

    layer_mode = FeatureLayerMode(joins_over_origin=True) if mode != "linear" else FeatureLayerMode(past_end_as_join=True)
    transform = plan.transforms[0]
    if mode == "one-circle":
        # Its arc ends next to the gaps to the other records, not at its own first base (``meets_at_origin``).
        length = len(plan.records[0].seq)
        transform = transform.with_circle(CirclePlace(0, 2 * length, length), length)
    built = create_feature_layers(
        plan.records[0], {}, ["CDS"], {"CDS": "gray"}, False, True, {},
        layer_mode=layer_mode, record_transform=transform,
    )
    length = source["sourceLength"]
    origin = len(plan.records[0].seq) if source["isCircular"] else None
    shift = source["step"] * (source["recordBase"] - source["anchorBase"])
    middles: dict[str, float] = {}
    for feature in built.foreground_features.values():
        start, end, _ = get_feature_ends(feature, origin)
        middle = (start + end) / 2 if start <= end else (start + end + int(origin or 0)) / 2
        middles[str(feature.feature_hash)] = (middle + shift) % length
    return middles


def _feature_rows(mode: str, plan: Any, source: dict[str, Any]) -> list[dict[str, Any]]:
    """The catalog rows of the plan's first record (stable id, parts) with the middle Python draws."""

    expected = _expected_midpoints(mode, plan, source)
    return [
        {
            "tag": row["locus_tag"],
            "stable_feature_id": row["stable_feature_id"],
            "location_parts": [{"start": part["start"], "end": part["end"]} for part in row["location_parts"]],
            "expectedMidpoint": expected[row["stable_feature_id"]],
        }
        for row in extract_features_from_records_payload([plan.records[0]])["features"]
        if row["stable_feature_id"] in expected
    ]


def _vector_record(record: dict[str, Any]) -> dict[str, Any]:
    return {
        "recordIndex": record["recordIndex"],
        "recordKey": record["recordKey"],
        "axis": record["axis"],
        "probes": _probes(record["axis"]),
    }


def compute_vectors() -> list[dict[str, Any]]:
    cases = []
    for name, drawing in _drawings().items():
        records = drawing._gbdraw_track_slot_geometry["records"]
        cases.append({"name": name, "records": [_vector_record(record) for record in records]})
    for name, (mode, plan) in _feature_plans().items():
        built = plan.build()
        drawing = built.drawing if mode == "linear" else built
        records = [_vector_record(record) for record in drawing._gbdraw_track_slot_geometry["records"]]
        records[0]["features"] = _feature_rows(mode, plan, records[0]["axis"]["source"])
        cases.append({"name": name, "records": records})
    return cases


@cache
def _vectors() -> tuple[dict[str, Any], ...]:
    return tuple(compute_vectors())


def _case(name: str) -> list[dict[str, Any]]:
    return next(case["records"] for case in _vectors() if case["name"] == name)


def test_axis_vectors_match_python() -> None:
    stored = json.loads(VECTORS.read_text(encoding="utf-8"))["cases"]
    assert stored == list(_vectors()), (
        "Python's axis geometry changed; rewrite the vectors with `python tests/test_region_axis_geometry.py`"
    )


def test_source_bases_are_the_input_file_coordinates() -> None:
    """Domain facts: the source base each end of the drawn axis shows."""

    def ends(name: str) -> list[tuple[str, int, int]]:
        return [
            (
                record["recordKey"],
                _source_base(record["axis"]["source"], 0),
                _source_base(record["axis"]["source"], record["axis"]["source"]["drawnLength"] - 1),
            )
            for record in _case(name)
        ]

    assert ends("linear-single") == [("lambda", 1, 48_502)]
    # A reverse-complemented record reads from its last base.
    assert ends("linear-wrap-reverse") == [("lambda", 48_502, 1)]
    assert ends("linear-two-records-crop-reverse") == [("crop", 9_000, 1_001), ("whole", 1, 48_502)]
    # Display start 16,000: the drawn axis wraps through the origin.
    assert ends("circular-display-start") == [("mito", 16_000, 15_999)]
    mito = _case("circular-display-start")[0]["axis"]["source"]
    assert _source_base(mito, 569) == 16_569 and _source_base(mito, 570) == 1
    # The record's own bases count from its first base: display start moves the
    # drawing, not the feature coordinates; a crop counts from its first base.
    assert _record_offset(mito, 16_000) == 15_999
    crop = _case("linear-two-records-crop-reverse")[0]["axis"]["source"]
    assert _record_offset(crop, 9_000) == 0 and _record_offset(crop, 1_001) == 7_999


def test_the_axis_says_whether_the_record_is_circular() -> None:
    """The axis carries the circularity of the record's one owner, so the Web wraps a drag only on a circular record."""

    circular = {name: [record["axis"]["source"]["isCircular"] for record in _case(name)] for name in (
        "circular-display-start", "circular-multi-record-canvas", *NOT_CIRCULAR
    )}
    assert circular == {
        "circular-display-start": [True],
        "circular-multi-record-canvas": [True, True],
        "circular-linear-topology": [False],
        "circular-fasta-only": [False],
        "circular-whole-crop": [False],
    }
    whole_crop = _case("circular-whole-crop")[0]["axis"]["source"]
    assert whole_crop["drawnLength"] == whole_crop["sourceLength"] == 16_569
    for name, records in NOT_CIRCULAR.items():
        if name != "circular-whole-crop":
            assert [item.is_circular for item in _circular_plan(*records).provenance] == circular[name]
    # A crop draws part of the record: its drawn axis has no origin to cross.
    assert [record["axis"]["source"]["isCircular"] for record in _case("linear-two-records-crop-reverse")] == [False, False]


def _feature_case(name: str) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
    record = _case(name)[0]
    return record["axis"], {row["tag"]: row for row in record["features"]}


def test_the_axis_lists_the_drawn_middle_of_each_feature_drawn_from_more_than_one_part() -> None:
    """Python writes, by stable feature id, the display position of the middle of what it draws for every feature
    whose catalog row has more than one part (OV-4229, OV-4230), so the Web needs no rule of its own for them."""

    for case in _vectors():
        for record in case["records"]:
            axis = record["axis"]
            middles = axis.get("drawnMiddles", {})
            source = axis["source"]
            bound = source["sourceLength"] if source["isCircular"] else source["drawnLength"]
            assert all(0 <= middle < bound for middle in middles.values()), case["name"]
            if "features" not in record:
                continue
            listed = {row["stable_feature_id"]: row["expectedMidpoint"] for row in record["features"]
                      if len(row["location_parts"]) > 1}
            assert middles == listed, case["name"]


def test_drawn_middles_are_the_middles_python_draws() -> None:
    """Concrete middles from the drawing (the OV-4229 probe): a join over the source origin drawn as one block in a
    reverse-complemented window, a minus-strand join in GenBank order, and a join written in reverse order."""

    for mode in ("circular", "linear"):
        axis, rows = _feature_case(f"features-{mode}-window-rc")
        # join(2901..3000,1..100) is drawn at [300:500] of the 800-base window (M2 in the OV-4228 review).
        assert axis["drawnMiddles"][rows["overOrigin"]["stable_feature_id"]] == 400
        axis, rows = _feature_case(f"features-{mode}-whole")
        middles = axis["drawnMiddles"]
        # complement(join(1501..1600,1701..1800)): its connector runs between its parts, 1500..1800.
        assert middles[rows["splicedMinus"]["stable_feature_id"]] == 1_650
        # join(601..650,401..450): parts of one strand in the other order draw no connector, 400..650.
        assert middles[rows["transOrder"]["stable_feature_id"]] == 525
        # A one-part feature is not listed: the Web places it from its part.
        assert rows["early"]["stable_feature_id"] not in middles
    axis, rows = _feature_case("features-circular-whole")
    # A join over the origin is drawn as one block there: its middle is the origin.
    assert axis["drawnMiddles"][rows["overOrigin"]["stable_feature_id"]] == 0


def _translate(element: ElementTree.Element) -> tuple[float, float]:
    total = [0.0, 0.0]
    for x, y in re.findall(r"translate\(\s*([-0-9.e]+)[ ,]+([-0-9.e]+)\s*\)", element.get("transform", "")):
        total[0] += float(x)
        total[1] += float(y)
    return total[0], total[1]


def test_linear_rows_lie_on_the_drawn_axis_lines() -> None:
    drawing = _drawings()["linear-wrap-reverse"]
    root = ElementTree.fromstring(drawing.tostring())
    rows = drawing._gbdraw_track_slot_geometry["records"][0]["axis"]["rows"]
    drawn = []
    for group in root.iter(f"{SVG}g"):
        if "data-gbdraw-wrap-row" not in group.attrib:
            continue
        line = next(group.iter(f"{SVG}line"), None)
        if line is not None and line.get("y1") == "0":
            drawn.append((_translate(group)[1], float(line.get("x2", "nan"))))
    assert sorted(set(drawn)) == [(row["yPx"], row["xEndPx"]) for row in rows]
    assert [(row["displayStart"], row["displayEnd"]) for row in rows] == [(0, 20_000), (20_000, 40_000), (40_000, 48_502)]


def test_circular_axis_radius_is_the_drawn_axis_circle() -> None:
    drawing = _drawings()["circular-multi-record-canvas"]
    root = ElementTree.fromstring(drawing.tostring())
    radii = sorted(
        float(circle.get("r", "nan"))
        for circle in root.iter(f"{SVG}circle")
        if circle.get("stroke") == "gray" and circle.get("cx") == "0"
    )
    records = drawing._gbdraw_track_slot_geometry["records"]
    assert sorted(record["axis"]["radiusPx"] for record in records) == radii
    assert [record["recordKey"] for record in records] == ["mito", "lambda"]
    for record in records:
        axis = record["axis"]
        assert axis["bandInnerPx"] < axis["bandOuterPx"]
        assert axis["startAngleDeg"] == -90.0


if __name__ == "__main__":
    VECTORS.write_text(json.dumps({"cases": compute_vectors()}, indent=1) + "\n", encoding="utf-8")
