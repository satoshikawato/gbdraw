"""Ribbons between the records of one circle, as the figure draws them: where their ends lie, which are drawn and in
which order, how they are painted, and the disc inside the tracks and labels that holds them."""

from __future__ import annotations

import math
from collections.abc import Sequence
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from dataclasses import replace

import pandas as pd
import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.api.diagram import build_circular_diagram, build_circular_multi_diagram
from gbdraw.api.input_summary import (
    RIBBONS_WITHOUT_ROOM,
    InputSummary,
    input_summary_payload,
    input_warnings,
    log_input_warnings,
    log_one_circle_omissions,
)
from gbdraw.api.options import (
    CircularDiagramOptions,
    CircularMultiRecordOptions,
    CircularOutputOptions,
    CircularRibbonOptions,
    CircularTrackOptions,
)
from gbdraw.api import overview_options, plan_circular_request
from gbdraw.api.request_render import PreparedDiagramRequest, build_request_diagram, build_request_plan_diagram
from gbdraw.api.requests import (
    CircularDiagramRequest,
    InMemoryRecordSource,
    RecordDisplayOptions,
    RecordInput,
    RecordPresentation,
)
from gbdraw.diagrams.circular.assemble import RIBBON_DISC_GAP_PX
from gbdraw.exceptions import ValidationError
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.linear_comparison import LinearComparison
from gbdraw.tracks import CircularTrackSlot, ScalarSpec
from tests.utils.svg_figure import read_figure

_SVG = "{http://www.w3.org/2000/svg}"
_NUMBER = r"-?\d+(?:\.\d+)?(?:e-?\d+)?"
_Row = tuple[int, int, int, int]
_LABELS_BOTH = CircularDiagramOptions(config_overrides={"labels.circular.scope": "both"})


def _record(record_id: str, length: int, *spans: tuple[int, int], product: str = "") -> SeqRecord:
    record = SeqRecord(Seq("GATC" * (length // 4)), id=record_id, name=record_id)
    record.annotations.update(molecule_type="DNA", topology="linear")
    record.features = [
        SeqFeature(FeatureLocation(start, end, strand=1), type="CDS", qualifiers={"product": [product]} if product else {})
        for start, end in spans
    ]
    return record


def _comparison(query: int, subject: int, *rows: _Row) -> LinearComparison:
    return LinearComparison(query, subject, pd.DataFrame(
        [("q", "s", 99.0, abs(qend - qstart) + 1, 0, 0, qstart, qend, sstart, send, 1e-50, 900.0)
         for qstart, qend, sstart, send in rows],
        columns=list(COMPARISON_COLUMNS),
    ))


def _svg(
    records: list[SeqRecord],
    *comparisons: LinearComparison,
    options: CircularDiagramOptions | None = None,
    **ribbons: object,
) -> str:
    return build_circular_multi_diagram(
        records,
        options=replace(
            options or CircularDiagramOptions(),
            ribbons=CircularRibbonOptions(comparisons=comparisons, **ribbons),  # type: ignore[arg-type]
        ),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    ).tostring()


def _ribbons(svg: str) -> list[ET.Element]:
    groups = [item for item in ET.fromstring(svg).iter(f"{_SVG}g") if item.get("id") == "ribbons"]
    assert len(groups) <= 1
    return list(groups[0]) if groups else []


def _turn(x: float, y: float) -> float:
    return math.degrees(math.atan2(y, x)) % 360.0


def _corners(ribbon: ET.Element) -> tuple[float, float, float, float, float]:
    """The angles of a one-piece ribbon's query start and end and its subject end and start, as its path meets them,
    and its radius."""

    # An arc may be drawn as several: the last point of a run of them is its end.
    commands = re.findall(r"M[^AQ]*|A[^QZ]*|Q[^AZ]*", ribbon.attrib["d"])
    assert "".join(command[0] for command in commands) == "MAQAQ"
    points = [tuple(map(float, re.findall(rf"({_NUMBER}),({_NUMBER})", command)[-1])) for command in commands]
    radii = [math.hypot(x, y) for x, y in points]
    assert points[4] == points[0] and radii == pytest.approx([radii[0]] * 5, abs=0.01)
    qstart, qend, send, sstart = (_turn(x, y) for x, y in points[:4])
    return qstart, qend, send, sstart, radii[0]


def _feature_angles(svg: str, record_id: str) -> tuple[float, float]:
    """The start and end angles of the one feature of ``record_id``, from its drawn path."""

    group = next(item for item in ET.fromstring(svg).iter(f"{_SVG}g")
                 if item.get("data-gbdraw-slot-id") == "features" and item.get("data-gbdraw-record-id") == record_id)
    path = next(item for item in group.iter(f"{_SVG}path") if item.get("data-gbdraw-feature-part") == "block")
    points = re.findall(rf"[ML] ({_NUMBER}),({_NUMBER})", path.attrib["d"])
    # M is the start, the first L the arrow's tip.
    return _turn(*map(float, points[0])), _turn(*map(float, points[1]))


@pytest.mark.circular
def test_the_ends_of_a_ribbon_lie_at_the_angles_of_features_with_the_same_spans() -> None:
    records = [_record("a", 30_000, (2_000, 9_000)), _record("b", 20_000, (5_000, 12_000))]
    svg = _svg(records, _comparison(0, 1, (2_001, 9_000, 5_001, 12_000)))

    (ribbon,) = _ribbons(svg)
    qstart, qend, send, sstart, _radius = _corners(ribbon)
    assert (qstart, qend) == pytest.approx(_feature_angles(svg, "a"), abs=0.01)
    assert (sstart, send) == pytest.approx(_feature_angles(svg, "b"), abs=0.01)
    assert {name: value for name, value in ribbon.attrib.items() if name.startswith("data-")} == {
        "data-query-record-index": "0", "data-subject-record-index": "1",
        "data-query-record-id": "a", "data-subject-record-id": "b",
        "data-query-record-key": "record-1", "data-subject-record-key": "record-2",
        "data-qstart": "2001", "data-qend": "9000", "data-sstart": "5001", "data-send": "12000",
    }


@pytest.mark.circular
def test_a_row_of_a_record_under_the_shortest_drawn_length_draws_nothing() -> None:
    records = [_record("a", 30_000), _record("tiny", 800), _record("b", 20_000)]
    short = _comparison(0, 1, (1, 700, 1, 700))

    assert _ribbons(_svg(records, short, min_length=0)) == []
    (ribbon,) = _ribbons(_svg(records, short, _comparison(2, 0, (1, 5_000, 1, 5_000))))
    assert (ribbon.get("data-query-record-key"), ribbon.get("data-subject-record-key")) == ("record-3", "record-1")


@pytest.mark.circular
def test_a_comparison_of_a_record_the_figure_does_not_have_is_refused() -> None:
    with pytest.raises(ValidationError, match="names a record that is not drawn: query=#1, subject=#3") as refused:
        _svg([_record("a", 30_000), _record("b", 20_000)], _comparison(0, 2, (1, 5_000, 1, 5_000)))
    assert refused.value.diagnostic["code"] == "COMPARISON_INPUT"


@pytest.mark.circular
def test_ribbons_are_painted_longest_first_in_one_color_and_opacity_without_a_line() -> None:
    records = [_record("a", 30_000), _record("b", 20_000)]
    comparisons = (
        _comparison(0, 1, (1, 2_000, 1, 2_000), (10_001, 16_000, 9_001, 15_000)),
        _comparison(1, 1, (1, 4_000, 19_000, 15_001)),
    )

    drawn = _ribbons(_svg(records, *comparisons, color="#336699", opacity=0.25))
    assert [item.get("data-qend") for item in drawn] == ["16000", "4000", "2000"]
    assert {(item.get("fill"), item.get("fill-opacity"), item.get("stroke")) for item in drawn} == {
        ("#336699", "0.25", "none")
    }
    neutral = _ribbons(_svg(records, *comparisons))
    assert len({item.get("fill") for item in neutral}) == 1
    assert {item.get("fill-opacity") for item in neutral} == {"0.55"}


@pytest.mark.circular
def test_the_ribbons_lie_under_the_tracks_and_over_the_label_leaders() -> None:
    svg = _svg([_record("a", 30_000, (100, 9_000), product="kinase"), _record("b", 20_000)],
               _comparison(0, 1, (1, 5_000, 1, 5_000)), options=_LABELS_BOTH)
    ids = [item.get("id") or "" for item in ET.fromstring(svg)]
    first_track = min(index for index, name in enumerate(ids) if name.startswith("track_slot_"))
    assert ids.index("label_leaders") < ids.index("ribbons") < first_track


def _requested_svg(records: list[RecordInput], *comparisons: LinearComparison) -> str:
    prepared = build_request_diagram(CircularDiagramRequest(
        records=records,
        options=CircularDiagramOptions(ribbons=CircularRibbonOptions(comparisons=comparisons)),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    ))
    assert isinstance(prepared, PreparedDiagramRequest)
    return prepared.drawing.tostring()


@pytest.mark.circular
def test_drawing_a_record_reversed_twists_a_flat_ribbon() -> None:
    # An inverted match is flat: its two edges do not cross.
    match = _comparison(0, 1, (2_001, 9_000, 12_000, 5_001))

    def turns(reverse: bool) -> tuple[float, float, float, float]:
        svg = _requested_svg([
            RecordInput(InMemoryRecordSource(_record("a", 30_000))),
            RecordInput(InMemoryRecordSource(_record("b", 20_000)), presentation=RecordPresentation(reverse_complement=reverse)),
        ], match)
        (ribbon,) = _ribbons(svg)
        return _corners(ribbon)[:4]

    qstart, qend, send, sstart = turns(False)
    # The record's middle, on which the reversed record's ends are mirrored: base 10,000 of 20,000.
    middle = sstart + (send - sstart) * (12_000 - 10_000) / 7_000
    assert (sstart - send) % 360.0 < 180.0
    assert turns(True) == pytest.approx((qstart, qend, 2 * middle - send, 2 * middle - sstart), abs=0.02)


@pytest.mark.circular
def test_a_match_across_the_display_start_of_its_record_is_drawn_as_one_ribbon_of_two_pieces() -> None:
    def drawn(start: int | None) -> ET.Element:
        circular = _record("a", 30_000)
        circular.annotations["topology"] = "circular"
        (ribbon,) = _ribbons(_requested_svg([
            RecordInput(InMemoryRecordSource(circular), display=RecordDisplayOptions(start_coordinate=start)),
            RecordInput(InMemoryRecordSource(_record("b", 20_000))),
        ], _comparison(0, 1, (2_001, 9_000, 5_001, 12_000))))
        return ribbon

    whole, cut = drawn(None), drawn(5_001)
    assert (whole.attrib["d"].count("M "), cut.attrib["d"].count("M ")) == (1, 2)
    assert {name: value for name, value in cut.attrib.items() if name != "d"} == {
        name: value for name, value in whole.attrib.items() if name != "d"
    }


def _nearest_ink(svg: str, kind: str) -> float:
    """The distance from the circle's centre to the nearest ink of the texts of ``kind``."""

    return _nearest(svg, [part for text in read_figure(svg).texts if text.kind == kind for part in text.parts])


def _nearest(svg: str, outlines: Sequence[Sequence[tuple[float, float]]]) -> float:
    """The distance from the circle's centre to the nearest point of ``outlines`` (closed, canvas px)."""

    group = next(item for item in ET.fromstring(svg).iter(f"{_SVG}g") if item.get("id") == "ribbons")
    moves = re.findall(rf"translate\(({_NUMBER}),({_NUMBER})\)", group.attrib["transform"])
    cx, cy = (sum(float(move[axis]) for move in moves) for axis in (0, 1))
    distances = []
    for part in outlines:
        for (x0, y0), (x1, y1) in zip(part, (*part[1:], part[0])):
            dx, dy = x1 - x0, y1 - y0
            along = min(1.0, max(0.0, ((cx - x0) * dx + (cy - y0) * dy) / ((dx * dx + dy * dy) or 1.0)))
            distances.append(math.hypot(x0 + along * dx - cx, y0 + along * dy - cy))
    return min(distances)


@pytest.mark.circular
@pytest.mark.parametrize("kind, options", [("tick-label", CircularDiagramOptions()), ("feature-label", _LABELS_BOTH)])
def test_the_ribbons_keep_their_gap_from_the_inner_labels(kind: str, options: CircularDiagramOptions) -> None:
    records = [_record("a", 30_000, *((start, start + 2_000) for start in range(100, 27_000, 3_000)),
                       product="protein with a long product name")]
    for index, feature in enumerate(records[0].features):
        assert feature.location is not None
        feature.location = FeatureLocation(feature.location.start, feature.location.end, strand=1 if index % 2 else -1)
    svg = _svg([*records, _record("b", 20_000)], _comparison(0, 1, (1, 5_000, 1, 5_000)), options=options)

    radius = _corners(_ribbons(svg)[0])[-1]
    assert 0.0 < radius <= _nearest_ink(svg, kind) - RIBBON_DISC_GAP_PX + 0.01


def _gc_track(width: float) -> CircularDiagramOptions:
    return CircularDiagramOptions(tracks=CircularTrackOptions(circular_track_slots=(
        CircularTrackSlot(id="features", renderer="features"),
        CircularTrackSlot(id="gc", renderer="dinucleotide_content", side="inside", width=ScalarSpec(width, "factor")),
    )))


@pytest.mark.circular
def test_tracks_that_leave_no_room_are_drawn_without_ribbons_and_one_warning(caplog: pytest.LogCaptureFixture) -> None:
    records = [_record("a", 30_000), _record("b", 20_000)]
    match = _comparison(0, 1, (1, 5_000, 1, 5_000))

    def warnings() -> list[str]:
        return [item.getMessage() for item in caplog.records if "ribbons" in item.getMessage()]

    assert len(_ribbons(_svg(records, match, options=_gc_track(0.3)))) == 1
    assert warnings() == []
    svg = _svg(records, match, options=_gc_track(0.95))
    assert _ribbons(svg) == [] and 'id="ribbons"' not in svg
    assert warnings() == ["The tracks leave no room inside the circle for the ribbons, so none is drawn."]


@pytest.mark.circular
def test_the_web_is_told_once_that_the_tracks_leave_the_ribbons_no_room(caplog: pytest.LogCaptureFixture) -> None:
    def summary(width: float) -> InputSummary:
        prepared = build_request_diagram(CircularDiagramRequest(
            records=[RecordInput(InMemoryRecordSource(_record("a", 30_000))),
                     RecordInput(InMemoryRecordSource(_record("b", 20_000)))],
            options=replace(_gc_track(width), ribbons=CircularRibbonOptions(
                comparisons=(_comparison(0, 1, (1, 5_000, 1, 5_000)),))),
            layout=CircularMultiRecordOptions(record_layout="one_circle"),
        ))
        assert isinstance(prepared, PreparedDiagramRequest)
        return prepared.input_summary

    message = "The tracks leave no room inside the circle for the ribbons, so none is drawn."
    assert [item for item in input_warnings(summary(0.3)) if item.code == RIBBONS_WITHOUT_ROOM] == []
    no_room = summary(0.95)
    payload = input_summary_payload(no_room, result_index=0, result_name="a.svg")
    assert {"code": RIBBONS_WITHOUT_ROOM, "message": message} in payload["warnings"]
    caplog.clear()
    log_input_warnings(no_room)
    log_one_circle_omissions(no_room)
    # The build wrote it once already; the summary's loggers do not repeat it.
    assert [item.getMessage() for item in caplog.records if "ribbons" in item.getMessage()] == []


@pytest.mark.circular
def test_the_overview_preset_draws_the_ribbons_inside_its_tracks(caplog: pytest.LogCaptureFixture) -> None:
    records = [_record("a", 30_000, *((start, start + 900) for start in range(100, 29_000, 1_500))),
               _record("b", 20_000, *((start, start + 900) for start in range(100, 19_000, 1_500)))]
    svg = _svg(records, _comparison(0, 1, (1, 5_000, 1, 5_000), (9_001, 12_000, 15_000, 12_001)),
               options=overview_options(CircularDiagramOptions()))
    assert len(_ribbons(svg)) == 2
    assert not [item for item in caplog.records if "ribbons" in item.getMessage()]
    figure = read_figure(svg)
    # The preset's feature density and GC tracks lie outside the ribbons' disc.
    # Each point of the tracks' outlines (sampled to about 0.25 px; an open outline must not be closed by a chord).
    points = [[point] for paint in figure.paints if paint.kind == "track" for outline in paint.outlines for point in outline]
    assert points
    radius = _corners(_ribbons(svg)[0])[-1]
    assert 0.0 < radius <= _nearest(svg, points) - RIBBON_DISC_GAP_PX + 0.01


@pytest.mark.circular
def test_a_session_of_a_ribbon_request_draws_the_same_figure_once_its_table_is_gone(tmp_path: Path) -> None:
    from gbdraw.session import load_session_document, materialize_session, save_session_document, session_to_request

    table = tmp_path / "a_vs_b.tsv"
    table.write_text("a\tb\t99.0\t5000\t0\t0\t1\t5000\t1\t5000\t1e-50\t900\n", encoding="utf-8")
    request = CircularDiagramRequest(
        records=[RecordInput(InMemoryRecordSource(_record("a", 30_000))),
                 RecordInput(InMemoryRecordSource(_record("b", 20_000)))],
        options=CircularDiagramOptions(ribbons=CircularRibbonOptions(blast_files=(str(table),))),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )
    planned = plan_circular_request(request)
    drawn = build_request_plan_diagram(planned).drawing.tostring()
    assert len(_ribbons(drawn)) == 1
    session = tmp_path / "ribbons.gbdraw"
    save_session_document(session, planned.request)
    table.unlink()
    with materialize_session(load_session_document(session), output_directory=tmp_path / "read") as materialized:
        replayed = build_request_diagram(session_to_request(materialized))
    assert isinstance(replayed, PreparedDiagramRequest)
    assert replayed.drawing.tostring() == drawn


@pytest.mark.circular
def test_ribbons_without_a_match_draw_the_figure_without_ribbons() -> None:
    records = [_record("a", 30_000, (100, 9_000)), _record("b", 20_000)]
    layout = CircularMultiRecordOptions(record_layout="one_circle")
    assert _svg(records) == build_circular_multi_diagram(
        records, options=CircularDiagramOptions(), layout=layout
    ).tostring()


_HIDDEN = CircularDiagramOptions(config_overrides={"objects.definition.circular.show": False})


_TITLED = CircularDiagramOptions(plot_title="Two genomes", output=CircularOutputOptions(plot_title_position="top"))


def _without_ribbons_group(svg: str) -> str:
    return re.sub(r'<g[^>]*\bid="ribbons"[^>]*>.*?</g>', "", svg, flags=re.S)


@pytest.mark.circular
def test_a_figure_that_draws_ribbons_has_nothing_in_its_centre_but_keeps_its_plot_title(
    caplog: pytest.LogCaptureFixture,
) -> None:
    records = [_record("a", 30_000), _record("tiny", 800), _record("b", 20_000)]
    match = _comparison(0, 2, (1, 5_000, 1, 5_000))
    with caplog.at_level("INFO", logger="gbdraw.api.diagram"):
        svg = _svg(records, match, options=_TITLED)
    assert len(_ribbons(svg)) == 1
    # Neither the definition nor the count of the records left out: the INFO line counts them.
    assert "not drawn)" not in svg and "50,000 bp" not in svg
    assert "1 of 3 records are under 1,000 bp and not drawn" in caplog.text
    assert "Two genomes" in svg
    # The same figure with the definition hidden: the same bytes.
    assert svg == _svg(records, match, options=replace(_TITLED, config_overrides=_HIDDEN.config_overrides))


@pytest.mark.circular
def test_a_ribbon_figure_is_placed_as_the_figure_with_the_definition_hidden() -> None:
    records = [_record("a", 30_000, (100, 9_000)), _record("b", 20_000, (200, 4_000))]
    layout = CircularMultiRecordOptions(record_layout="one_circle")
    ribbons = _svg(records, _comparison(0, 1, (1, 5_000, 1, 5_000)))
    hidden = build_circular_multi_diagram(records, options=_HIDDEN, layout=layout).tostring()
    shown = build_circular_multi_diagram(records, options=CircularDiagramOptions(), layout=layout).tostring()
    assert len(_ribbons(ribbons)) == 1 and hidden != shown
    assert _without_ribbons_group(ribbons) == hidden


@pytest.mark.circular
def test_without_a_ribbon_drawn_the_centre_keeps_its_definition_and_its_count_line() -> None:
    records = [_record("a", 30_000), _record("tiny", 800), _record("b", 20_000)]
    unmatched = _comparison(0, 1, (1, 700, 1, 700))
    assert "2 records (+1 under 1,000 bp not drawn)" in _svg(records, unmatched)
    hidden = _svg(records, unmatched, options=_HIDDEN)
    assert "2 records (+1 under 1,000 bp not drawn)" in hidden and "50,000 bp" not in hidden


@pytest.mark.circular
@pytest.mark.parametrize("layout", ["one_circle", "grid", None])
def test_a_direct_builder_refuses_ribbon_tables_it_does_not_read(layout: str | None) -> None:
    records = [_record("a", 30_000), _record("b", 20_000)]
    options = CircularDiagramOptions(ribbons=CircularRibbonOptions(blast_files=("hits.tsv",)))
    with pytest.raises(ValidationError, match="ribbons.blast_files") as refused:
        if layout is None:
            build_circular_diagram(records[0], options=options)
        else:
            build_circular_multi_diagram(
                records, options=options, layout=CircularMultiRecordOptions(record_layout=layout)  # type: ignore[arg-type]
            )
    assert refused.value.diagnostic["code"] == "COMPARISON_INPUT"
