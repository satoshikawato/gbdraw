"""The Auto size of Circular feature labels follows the room (Product Contract, ROOM-14).

When no surface sets the label size, the labels of a record of 75 kb or more are drawn at the short records' 14 px
where they have room: the capacity ratio of each side is at most ``LARGER_LABEL_ROOM_RATIO`` and the labels, as one brief
search places them, have no overlap, no crossing and none on the centre text, and when the figure ends without a label warning. Otherwise they are
drawn as with a set 8 px. A set size, the tracks and the region labels do not follow the room, and neither do the
labels of a figure with a requested width or height, which are drawn at 8 px.
"""

from __future__ import annotations

import json
import re
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.annotations import AnnotationSet, CoordinateSpan, RegionAnnotation
from gbdraw.api.assembly_inputs import CircularAssemblyInputs
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.diagram import (
    assemble_circular_diagram_from_record,
    build_circular_diagram,
    build_circular_multi_diagram,
    label_fit_row,
)
from gbdraw.api.options import (
    AnnotationOptions,
    CircularDiagramOptions,
    CircularMultiRecordOptions,
    CircularRequestTrackOptions,
)
from gbdraw.circular import circular_main
from gbdraw.exceptions import LabelLayoutError, LabelLeadersCrossWarning, LabelsDoNotFitError
from gbdraw.labels import circular as circular_placement
from gbdraw.labels import circular_repair
from gbdraw.labels.circular_capacity import (
    LARGER_LABEL_ROOM_RATIO,
    CircularLabelCapacityExceeded,
    LabelArc,
    check_larger_labels_room,
    circular_label_capacity,
)
from gbdraw.labels.circular_types import CircularLabel, CircularLabelLayoutResult
from gbdraw.render.document import drawing_size
from tests.utils.render_stage_equivalence import EquivalenceHarness

pytestmark = pytest.mark.circular

GENOME_BP = 200_000
OUTER = {"labels.circular.scope": "outer"}
PLAIN = {"canvas.show_gc": False, "canvas.show_skew": False}
_LABEL = re.compile(r'<text[^>]*font-size="([0-9.]+)[^>]*>(?:<textPath[^>]*>)?\s*label\d')


def _genome(starts: Sequence[int], *, length: int = GENOME_BP, record_id: str = "genome", strand: int = 1) -> SeqRecord:
    """A record with one 300 bp gene at each start, named ``label1``, ``label2``, ..."""

    record = SeqRecord(Seq("ACGT" * (length // 4)), id=record_id, name=record_id)
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "circular"
    record.features = [
        SeqFeature(FeatureLocation(start, start + 300, strand=strand), type="CDS", qualifiers={"product": [f"label{number}"]})
        for number, start in enumerate(starts, 1)
    ]
    return record


def _spread(count: int, *, length: int = GENOME_BP) -> list[int]:
    return [round(index * length / count) for index in range(count)]


def _options(overrides: Mapping[str, object] | None = None, **fields: object) -> CircularDiagramOptions:
    return CircularDiagramOptions(config_overrides={**OUTER, **PLAIN, **(overrides or {})}, **fields)  # type: ignore[arg-type]


def _label_sizes(svg: str) -> set[float]:
    return {float(size) for size in _LABEL.findall(svg)}


def _drawn_sizes(record: SeqRecord, overrides: Mapping[str, object] | None = None) -> set[float]:
    return _label_sizes(build_circular_diagram(record, options=_options(overrides)).tostring())


# --- one record ------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("starts", "size"),
    [
        (_spread(9), 14.0),
        (_spread(60), 14.0),
        # A full ring: the ratio is over the bound.
        (_spread(140), 8.0),
        # 40 neighbours: the ratio of the whole side stays under the bound, but the labels meet one another at 14 px.
        ([1_000 + 400 * index for index in range(40)], 8.0),
    ],
    ids=["9-spread", "60-spread", "140-spread", "40-neighbours"],
)
def test_labels_nobody_sized_take_14_px_where_they_have_room(starts: list[int], size: float) -> None:
    assert _drawn_sizes(_genome(starts)) == {size}


def test_labels_without_room_are_drawn_as_a_set_8_px() -> None:
    record = _genome(_spread(140))
    set_8 = {"labels.font_size.short": 14.0, "labels.font_size.long": 8.0}
    assert (
        build_circular_diagram(record, options=_options()).tostring()
        == build_circular_diagram(record, options=_options(set_8)).tostring()
    )


def test_a_short_record_keeps_14_px_with_any_number_of_labels() -> None:
    assert _drawn_sizes(_genome(_spread(50, length=70_000), length=70_000)) == {14.0}


@pytest.mark.parametrize("size", [8.0, 11.0])
def test_a_set_size_is_kept(size: float) -> None:
    overrides = {"labels.font_size.short": size, "labels.font_size.long": size}
    assert _drawn_sizes(_genome(_spread(9)), overrides) == {size}
    # In the full config too, except the packaged pair itself, which no config can tell from a size nobody set.
    config = apply_config_overrides(None, overrides)
    drawing = build_circular_diagram(_genome(_spread(9)), options=_options(config=config))
    assert _label_sizes(drawing.tostring()) == {size}


def test_a_full_config_with_a_pair_of_its_own_sets_the_size() -> None:
    config = apply_config_overrides(None, {"labels.font_size.short": 12.0, "labels.font_size.long": 9.0})
    drawing = build_circular_diagram(_genome(_spread(9)), options=_options(config=config))
    assert _label_sizes(drawing.tostring()) == {9.0}


def test_the_low_level_assembler_draws_the_size_its_config_holds() -> None:
    cfg = apply_config_overrides(None, {**OUTER, **PLAIN})
    drawing = assemble_circular_diagram_from_record(
        _genome(_spread(9)), CircularAssemblyInputs(cfg=cfg, selected_features_set=["CDS"])
    )
    assert _label_sizes(drawing.tostring()) == {8.0}


@pytest.mark.parametrize(
    ("count", "scope", "strand", "size"),
    [(9, "outer", 1, 14.0), (120, "outer", 1, 14.0), (220, "outer", 1, 8.0), (9, "both", -1, 8.0)],
    ids=["9-outer", "120-outer", "220-outer-ring-pushed-out", "9-inner-larger-circle"],
)
def test_radial_labels_take_14_px_on_the_ring_with_the_shortest_leaders(
    count: int, scope: str, strand: int, size: float
) -> None:
    """Outer labels too many for the ring next to the map would push it outward; inner ones of 14 px need a larger
    circle here. Such figures are the ones a set 8 px draws."""

    radial = {"labels.circular.placement": "radial", "labels.circular.scope": scope}
    record = _genome(_spread(count), strand=strand)
    assert _drawn_sizes(record, radial) == {size}
    if size == 8.0:
        set_8 = {**radial, "labels.font_size.short": 14.0, "labels.font_size.long": 8.0}
        assert (
            build_circular_diagram(record, options=_options(radial)).tostring()
            == build_circular_diagram(record, options=_options(set_8)).tostring()
        )


def test_labels_the_engine_cannot_place_at_14_px_are_drawn_at_8_px(monkeypatch: pytest.MonkeyPatch) -> None:
    """A figure that can be drawn at 8 px is never refused because of the try at the larger size."""

    real = circular_placement.place_radial_labels
    tried: list[float] = []

    def place(outer: Sequence[CircularLabel], *args: object, **kwargs: object) -> CircularLabelLayoutResult:
        tried.append(outer[0]["font_size"])
        if tried[-1] == 14.0:
            raise LabelLayoutError("radial label packing did not converge")
        return real(outer, *args, **kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(circular_placement, "place_radial_labels", place)
    assert _drawn_sizes(_genome(_spread(9)), {"labels.circular.placement": "radial"}) == {8.0}
    assert tried == [14.0, 8.0]


@pytest.mark.parametrize(
    "starts", [[GENOME_BP // 3 + 400 * index for index in range(40)], _spread(80)], ids=["40-neighbours", "80-spread"]
)
def test_the_try_at_14_px_never_runs_the_long_searches(starts: list[int], monkeypatch: pytest.MonkeyPatch) -> None:
    """A dense map took up to 16 times as long as at 8 px while the repair worked on 14 px labels that were then thrown
    away. The try is one brief search: the repair, the cluster moves and the packer never see labels of 14 px."""

    sizes: list[tuple[str, float]] = []

    def watched(module: Any, name: str, labels_of: Callable[[Any], Sequence[CircularLabel]]) -> None:
        search = getattr(module, name)

        def run(first: Any, *args: Any, **kwargs: Any) -> Any:
            sizes.extend((name, float(label["font_size"])) for label in labels_of(first)[:1])
            return search(first, *args, **kwargs)

        monkeypatch.setattr(module, name, run)

    watched(circular_repair, "repair_circular_labels", lambda labels: labels)
    watched(circular_placement, "_relax_overlapping_clusters", lambda field: field.labels)
    watched(circular_placement, "pack_side", lambda labels: labels)
    _drawn_sizes(_genome(starts))
    assert [entry for entry in sizes if entry[1] == 14.0] == []


def test_labels_inside_their_features_only_keep_8_px() -> None:
    record = _genome([])
    record.features = [
        SeqFeature(FeatureLocation(start, start + 15_000, strand=1), type="CDS", qualifiers={"product": ["label1"]})
        for start in _spread(5)
    ]
    assert _drawn_sizes(record, {"labels.rendering": "embedded_only"}) == {8.0}
    assert _drawn_sizes(record) == {14.0}


def _with_region(record: SeqRecord, overrides: Mapping[str, object]) -> tuple[str, list[dict[str, object]]]:
    annotations = AnnotationOptions(
        sets=(AnnotationSet(id="regions", annotations=(
            RegionAnnotation("island", CoordinateSpan(None, 20_000, 80_000), label="Island"),
        )),),
    )
    drawing = build_circular_diagram(record, options=_options(overrides, annotations=annotations))
    return drawing.tostring(), drawing._gbdraw_track_slot_geometry["records"]  # type: ignore[attr-defined]


def test_the_region_labels_and_the_tracks_do_not_follow_the_labels() -> None:
    record = _genome(_spread(9))
    auto, (auto_record,) = _with_region(record, {})
    set_8, (set_record,) = _with_region(record, {"labels.font_size.short": 8.0, "labels.font_size.long": 8.0})
    assert _label_sizes(auto) == {14.0} and _label_sizes(set_8) == {8.0}
    region = re.compile(r'<text[^>]*font-size="([0-9.]+)[^>]*>(?:<textPath[^>]*>)?\s*Island')
    assert region.findall(auto) == region.findall(set_8) == ["8.0"]
    assert auto_record["slots"] == set_record["slots"]
    assert auto_record["axisRadiusPx"] == set_record["axisRadiusPx"]


def test_a_14_px_figure_that_ends_with_a_label_warning_is_drawn_at_8_px() -> None:
    """The figure is then the one a set 8 px draws, with its one warning."""

    text = " ".join(f"segment{index}" for index in range(120))
    annotations = AnnotationOptions(sets=(AnnotationSet(id="regions", annotations=(
        RegionAnnotation("long", CoordinateSpan(None, 40_000, 50_000), label=text),
    )),))
    # The label is longer than its circle, whatever size the feature labels have.
    tracks = CircularRequestTrackOptions(
        circular_track_slots=("features:features", "regions:annotations@side=inside,set_id=regions,r=0.5,w=60px")
    )

    def drawn(overrides: Mapping[str, object]) -> str:
        with pytest.warns(LabelLeadersCrossWarning, match="1 region label cut") as caught:
            drawing = build_circular_diagram(
                _genome(_spread(9)), options=_options(overrides, annotations=annotations, tracks=tracks)
            )
        assert len(caught) == 1
        return drawing.tostring()

    auto = drawn({})
    assert _label_sizes(auto) == {8.0}
    assert auto == drawn({"labels.font_size.short": 14.0, "labels.font_size.long": 8.0})


def test_a_notice_about_the_centre_text_leaves_the_labels_at_14_px() -> None:
    """A definition text over a track depends on the map, not on the labels' size (``definition_only``)."""

    record = _genome(_spread(5), record_id="a_record_with_a_long_name")
    tracks = {"canvas.show_gc": True, "canvas.show_skew": True}
    with pytest.warns(LabelLeadersCrossWarning, match="1 definition line does not fit at 40 px"):
        assert _drawn_sizes(record, {**tracks, "objects.definition.circular.font_size": 40.0}) == {14.0}


def test_a_row_offered_with_a_refusal_is_the_figure_its_values_draw() -> None:
    """Rows are verified at the size they would be drawn at. 60 inner labels leave no room for 14 px, and at 8 px two
    labels inside overlapping features meet; outside the map all have room at 14 px, where one feature is too narrow
    for its label. So "--labels out" is offered, and at 8 px it would not be."""

    record = _genome(_spread(60), strand=-1)
    record.features += [
        SeqFeature(FeatureLocation(30_000 - half, 30_000 + half, strand=1), type="CDS", qualifiers={"product": [f"label{half}"]})
        for half in (4_000, 2_000)
    ]
    both = {"labels.circular.scope": "both"}
    with pytest.raises(LabelsDoNotFitError) as raised:
        build_circular_diagram(record, options=_options(both))
    row = label_fit_row(raised.value, "labels_out")
    assert row is not None and row.status == "found" and row.values == OUTER
    drawing = build_circular_diagram(record, options=_options({**both, **row.values}))
    assert _label_sizes(drawing.tostring()) == {14.0} and drawing_size(drawing) == row.canvas_size


# --- where the drawn size is kept ------------------------------------------------------------------


@pytest.mark.parametrize(
    ("count", "overrides", "drawn"),
    [(9, {}, 14.0), (140, {}, 8.0), (9, {"labels.font_size.short": 9.0, "labels.font_size.long": 9.0}, None)],
    ids=["room", "no-room", "set"],
)
def test_the_drawn_auto_size_is_in_the_result(count: int, overrides: dict[str, object], drawn: float | None) -> None:
    """Requested and effective values (OIPC-C02): the Result's geometry holds the size an Auto label was drawn at."""

    drawing = build_circular_diagram(_genome(_spread(count)), options=_options(overrides))
    (geometry,) = drawing._gbdraw_track_slot_geometry["records"]
    assert geometry.get("labelFontSizePx") == drawn


def _write(path: Path, *records: SeqRecord) -> Path:
    SeqIO.write(records, str(path), "genbank")
    return path


def _cli(tmp_path: Path, name: str, *args: str) -> str:
    output = tmp_path / name
    circular_main([*args, "-o", str(output), "-f", "svg"])
    return output.with_suffix(".svg").read_text(encoding="utf-8")


@pytest.mark.parametrize(("extra", "size"), [((), 14.0), (("--label_font_size", "8"), 8.0)], ids=["auto", "set-8"])
def test_a_session_replays_the_auto_or_the_set_size(extra: tuple[str, ...], size: float, tmp_path: Path) -> None:
    genome = _write(tmp_path / "genome.gb", _genome(_spread(9)))
    session = tmp_path / "saved.gbdraw"
    drawn = _cli(tmp_path, "drawn", "--gbk", str(genome), "--labels", *extra, "--session_output", str(session))
    replayed = _cli(tmp_path, "replayed", "--session", str(session))
    assert _label_sizes(drawn) == {size}
    assert drawn == replayed


def test_a_reused_placement_is_drawn_with_the_current_settings(tmp_path: Path) -> None:
    """The label stage's key leaves out what the placement does not read, so its result carries the chosen size, not
    the settings it was placed with."""

    genome = str(_write(tmp_path / "genome.gb", _genome(_spread(9))))
    harness = EquivalenceHarness("circular", tmp_path)
    args = ["--gbk", genome, "--labels", "out"]
    recoloured = [*args, "--axis_stroke_color", "red"]
    harness.warm(args)
    warm = harness.warm(recoloured)
    assert warm.stages.hits.get("circular_labels")
    assert warm == harness.uncached(recoloured)
    assert _label_sizes(json.dumps(warm.reply).replace('\\"', '"')) == {14.0}


# --- several records -------------------------------------------------------------------------------


def _multi(records: Sequence[SeqRecord], layout: str) -> tuple[set[float], list[float | None]]:
    drawing = build_circular_multi_diagram(
        records, options=_options(), layout=CircularMultiRecordOptions(record_layout=layout)  # type: ignore[arg-type]
    )
    geometry = drawing._gbdraw_track_slot_geometry["records"]  # type: ignore[attr-defined]
    return _label_sizes(drawing.tostring()), [record.get("labelFontSizePx") for record in geometry]


def test_a_canvas_draws_one_size_the_one_its_most_crowded_record_has_room_for() -> None:
    few, more = _genome(_spread(9), record_id="few"), _genome(_spread(12), record_id="more")
    crowded = _genome(_spread(140), record_id="crowded")
    assert _multi([few, more], "grid") == ({14.0}, [14.0, 14.0])
    assert _multi([few, crowded], "grid") == ({8.0}, [8.0, 8.0])
    # A short record beside a long one takes the long styles, and the size by room with them.
    short = _genome(_spread(5, length=20_000), length=20_000, record_id="short")
    assert _multi([few, short], "grid") == ({14.0}, [14.0, 14.0])
    assert _multi([crowded, short], "grid") == ({8.0}, [8.0, 8.0])


def test_records_on_one_circle_count_as_one() -> None:
    assert _multi([_genome(_spread(9), record_id="a"), _genome(_spread(9), record_id="b")], "one_circle")[0] == {14.0}
    assert _multi([_genome(_spread(70), record_id="a"), _genome(_spread(70), record_id="b")], "one_circle")[0] == {8.0}


# --- a requested figure size -----------------------------------------------------------------------


@pytest.mark.parametrize(
    "size",
    [{"canvas.figure_width": "300mm"}, {"canvas.figure_height": "200mm"}],
    ids=["width", "height"],
)
@pytest.mark.parametrize("canvas", ["one-map", "two-maps"])
def test_a_figure_with_a_requested_size_draws_the_labels_at_8_px(size: dict[str, object], canvas: str) -> None:
    """Labels of 14 px would leave the figure a smaller map. The Result says that its Auto labels are 8 px."""

    def drawn(overrides: Mapping[str, object]) -> tuple[str, list[float | None]]:
        options = _options({**size, **overrides})
        drawing = (
            build_circular_diagram(_genome(_spread(9)), options=options)
            if canvas == "one-map"
            else build_circular_multi_diagram([_genome(_spread(9), record_id="a"), _genome(_spread(9), record_id="b")], options=options)
        )
        geometry = drawing._gbdraw_track_slot_geometry["records"]  # type: ignore[attr-defined]
        return drawing.tostring(), [record.get("labelFontSizePx") for record in geometry]

    auto, auto_sizes = drawn({})
    set_8, set_sizes = drawn({"labels.font_size.short": 14.0, "labels.font_size.long": 8.0})
    assert auto == set_8 and _label_sizes(auto) == {8.0}
    assert set(auto_sizes) == {8.0} and set(set_sizes) == {None}


SIZE_VECTORS = json.loads(
    (Path(__file__).parent / "fixtures" / "auto_size_vectors.json").read_text(encoding="utf-8")
)["circularLabelSizes"]


@pytest.mark.parametrize("case", SIZE_VECTORS, ids=lambda case: case["name"])
def test_the_size_vectors_are_the_sizes_few_and_many_labels_are_drawn_at(case: Mapping[str, Any]) -> None:
    """The settings under which the room does not count, which the Web's Auto text of the size field reads too
    (tests/web/size-class.test.mjs)."""

    length = case["recordLength"]
    drawn: set[float] = set()
    for count in (0, 140 if length == GENOME_BP else 40):
        record = _genome(_spread(count, length=length), length=length)
        # Features wide enough to hold their labels, for "embedded_only".
        record.features += [
            SeqFeature(FeatureLocation(start + 400, start + 400 + length // 16, strand=1), type="CDS", qualifiers={"product": ["label0"]})
            for start in _spread(5, length=length)
        ]
        drawn |= _drawn_sizes(record, case["config"])
    assert drawn == set(case["expected"])


# --- the bound -------------------------------------------------------------------------------------


@pytest.mark.parametrize("crowded_side", ["outer", "inner"])
def test_each_side_is_read_against_the_bound(crowded_side: str) -> None:
    def labels(count: int) -> list[CircularLabel]:
        return [{"width_px": 500.0, "height_px": 10.0} for _ in range(count)]  # type: ignore[typeddict-item]

    def check(count: int) -> None:
        arc = LabelArc(x_radius=1.0, y_radius=100.0, center_x=0.0)
        outer, inner = (count, 3) if crowded_side == "outer" else (3, count)
        check_larger_labels_room(circular_label_capacity(
            labels(outer), labels(inner), outer_arc=arc, inner_arc=arc, outer_offsets=(1.0, 1.0), font_size=14.0
        ))

    assert LARGER_LABEL_ROOM_RATIO == 0.25
    # 400 px of room: eleven boxes of 10 px need 0.23 of it, twelve 0.26 (two are saved at the poles).
    check(11)
    with pytest.raises(CircularLabelCapacityExceeded):
        check(12)
