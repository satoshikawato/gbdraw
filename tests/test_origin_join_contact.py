"""One exact contact rule for a join drawn as one block over a circular record's origin (OV-3661, OV-3659, OV-3689).

The feature factory decides it once per feature and view (``origin_join_order``, ``FeatureObject.part_contacts``);
the drawers, the label anchors and lane placement read that decision or the parts built from it. Touching parts in
the feature's own order are one block whether they meet over the origin or not (D-232, OV-4050).
"""
from __future__ import annotations

import math
import re
from collections import Counter
from xml.etree import ElementTree as ET

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.api.config import apply_config_overrides
from gbdraw.api.diagram import build_circular_multi_diagram
from gbdraw.api.options import CircularDiagramOptions, CircularMultiRecordOptions
from gbdraw.api.request_render import plan_request
from gbdraw.api.requests import (
    CircularDiagramRequest, GenBankInputSource, GffFastaInputSource, InMemoryRecordSource, RecordDisplayOptions,
    RecordInput,
)
from gbdraw.config.models import CircularRenderProfile, GbdrawConfig
from gbdraw.config.modify import modify_config_dict
from gbdraw.config.toml import load_config_toml
from gbdraw.features.factory import FeatureLayerMode, create_feature_layers
from gbdraw.features.ids import compute_source_feature_hash
from gbdraw.labels.circular import (
    EmbeddedGlyphBox, embedded_label_place, prepare_label_list,
)
from gbdraw.labels.circular_candidates import _candidate_segment
from gbdraw.labels.coordinates import display_label_segment
from gbdraw.features.objects import linear_drawn_parts
from gbdraw.layout.linear_coords import normalize_position_to_linear_track
from gbdraw.layout.circular import feature_block_intervals
from gbdraw.svg.circular_features import _span_bp, circular_feature_parts
from gbdraw.layout.record_coordinates import CirclePlace

_LENGTH = 3000
_SEQUENCE = ("ACGTTGCA" * 400)[:_LENGTH]


def _record(*features: tuple[str, object], topology: str = "circular") -> SeqRecord:
    record = SeqRecord(Seq(_SEQUENCE), id="rec", name="rec", annotations={
        "topology": topology, "molecule_type": "DNA",
    })
    record.features = [
        SeqFeature(location, type="CDS", qualifiers={"locus_tag": [tag]}) for tag, location in features
    ]
    return record


def _join(*parts: tuple[int, int], strand: int = 1) -> CompoundLocation:
    return CompoundLocation([SimpleLocation(start, end, strand=strand) for start, end in parts])


def _plan(source, start: int | None):
    cfg = apply_config_overrides(None, {
        "labels.circular.scope": "none", "canvas.show_gc": False, "canvas.show_skew": False,
    })
    return plan_request(CircularDiagramRequest(
        records=(RecordInput(source, display=RecordDisplayOptions(start_coordinate=start)),),
        options=CircularDiagramOptions(config=cfg),
    ))


def _drawn_parts(source, start: int | None) -> Counter[str]:
    """How many paths of each kind (block, connector) the Circular drawing draws for its features."""
    result = _plan(source, start).build()
    svg = result.drawing if hasattr(result, "drawing") else result
    return Counter(
        node.get("data-gbdraw-feature-part") for node in ET.fromstring(svg.tostring()).iter()
        if node.get("data-gbdraw-feature-part")
    )


def _features(record: SeqRecord, mode: str, start: int | None = None):
    """The feature objects of ``record`` as a ``mode`` ("circular" or "linear") diagram builds them, lanes resolved."""
    plan = _plan(InMemoryRecordSource(record), start)
    layer_mode = (
        FeatureLayerMode(joins_over_origin=True) if mode == "circular" else FeatureLayerMode(past_end_as_join=True)
    )
    result = create_feature_layers(
        plan.records[0], {}, ["CDS"], {"CDS": "gray"}, False, True, {},
        layer_mode=layer_mode, record_transform=plan.transforms[0],
    )
    return {feature.qualifiers["locus_tag"][0]: feature for feature in result.foreground_features.values()}


_IN_ORDER = ("ends", _join((0, 300), (2700, 3000)))
_MID = ("mid", SimpleLocation(1200, 1800, strand=1))


@pytest.mark.parametrize("start", [None, 1001])
def test_a_join_written_in_order_over_both_ends_draws_one_block_over_the_origin_in_every_circular_view(start):
    # OV-3661: the whole view joined the two blocks; a display start drew them with a connector all round the ring.
    parts = _drawn_parts(InMemoryRecordSource(_record(_IN_ORDER)), start)
    assert parts["connector"] == 0
    # Both views draw one block over the origin, with no seam where the parts meet (OV-3866).
    assert parts["block"] == 1


@pytest.mark.parametrize("start", [None, 1001])
def test_sorted_gff3_rows_of_a_gene_over_the_origin_draw_one_block_in_every_circular_view(tmp_path, start):
    gff = tmp_path / "rows.gff3"
    gff.write_text(
        "##gff-version 3\n##sequence-region rows 1 3000\n"
        "rows\t.\tregion\t1\t3000\t.\t+\t.\tID=rows;Is_circular=true\n"
        "rows\t.\tCDS\t1\t300\t.\t+\t0\tID=cds1;locus_tag=rowsorigin\n"
        "rows\t.\tCDS\t2701\t3000\t.\t+\t0\tID=cds1;locus_tag=rowsorigin\n"
    )
    fasta = tmp_path / "rows.fa"
    fasta.write_text(f">rows\n{_SEQUENCE}\n")
    parts = _drawn_parts(GffFastaInputSource(gff, fasta), start)
    assert parts["connector"] == 0


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("start", [None, 1001])
def test_a_join_over_the_origin_reads_one_anchor_and_ends_where_its_strand_does(strand, start):
    features = _features(_record(("ends", _join((0, 300), (2700, 3000), strand=strand))), "circular", start)
    feature = features["ends"]
    assert feature.part_contacts == {0}
    if start is None:
        start_bp, end_bp, _, span, label_strand = _candidate_segment(feature, _LENGTH)
        assert (start_bp, end_bp, span) == (2700, 300, 600)
        # OV-3868: the joined block's label reads the strand it is drawn on (dev read "undefined").
        assert label_strand == ("positive" if strand == 1 else "negative")
        # The arrowhead is at the 3' end over the origin: base 300 on the plus strand, base 2701 on the minus.
        last = next(part for part in feature.location if part.is_last)
        assert (last.start, last.end) == ((0, 300) if strand == 1 else (2700, 3000))
    else:
        segment = display_label_segment(feature, _LENGTH, circular=True)
        assert segment is not None and segment.span == 600
        assert not any(part.kind == "line" for part in feature.display_parts)


@pytest.mark.parametrize("start", [None, 1001])
def test_a_one_base_gap_at_the_first_base_is_drawn_with_its_line_in_every_circular_view(start):
    # OV-3659: join(2901..3000,2..100). The whole view joined the blocks over base 1 (a part from base 2 counted as
    # base 1); the display start drew the gap and its 1-base line.
    record = _record(("gapone", _join((2900, 3000), (1, 100))))
    parts = _drawn_parts(InMemoryRecordSource(record), start)
    assert parts["connector"] == 1
    assert parts["block"] == 2
    feature = _features(record, "circular", start)["gapone"]
    assert not feature.part_contacts
    # The label goes to the longest part, 2901..3000.
    if start is None:
        assert _candidate_segment(feature, _LENGTH)[:2] == (2900, 3000)
    else:
        segment = display_label_segment(feature, _LENGTH, circular=True)
        assert segment is not None and segment.source_span == (2900, 3000)


@pytest.mark.parametrize("topology", ["circular", "linear"])
def test_a_feature_under_the_connector_of_a_join_in_order_takes_its_own_lane_in_linear_mode(topology):
    # OV-3689: Linear mode draws join(1..300,2701..3000) as written, its line across 301..2700.
    features = _features(_record(_IN_ORDER, _MID, topology=topology), "linear")
    assert features["ends"].feature_track_id != features["mid"].feature_track_id
    assert not features["ends"].part_contacts


def test_a_circular_join_that_is_not_one_block_reserves_its_connector_line():
    # Three parts in order over both ends: the Circular view draws them as written, lines across the record.
    record = _record(("three", _join((0, 300), (1000, 1100), (2700, 3000))), ("mid", SimpleLocation(1300, 1800, 1)))
    features = _features(record, "circular")
    assert features["three"].feature_track_id != features["mid"].feature_track_id
    assert not features["three"].part_contacts


def test_a_join_over_the_origin_leaves_the_middle_of_the_record_to_other_features():
    features = _features(_record(_IN_ORDER, _MID), "circular")
    assert features["ends"].part_contacts == {0}
    assert features["ends"].feature_track_id == features["mid"].feature_track_id


def test_a_linear_record_drawn_circular_draws_the_join_as_written():
    # A linear record has no origin to join over: its join keeps the line across the record.
    features = _features(_record(_IN_ORDER, _MID, topology="linear"), "circular")
    assert not features["ends"].part_contacts
    assert any(part.kind == "line" for part in features["ends"].location)


def test_a_two_strand_join_at_both_ends_is_not_one_block():
    features = _features(_record(("mixed", CompoundLocation([
        SimpleLocation(0, 300, strand=-1), SimpleLocation(2700, 3000, strand=1),
    ]))), "circular")
    assert not features["mixed"].part_contacts


def test_a_genbank_join_over_the_origin_keeps_its_coordinates_as_written(tmp_path):
    # The drawing order is the factory's; the feature's coordinates (selectors, comparison hashes) stay as written.
    path = tmp_path / "ends.gb"
    SeqIO.write(_record(_IN_ORDER), path, "genbank")
    assert _drawn_parts(GenBankInputSource(path), None)["connector"] == 0
    feature = _features(_record(_IN_ORDER), "circular")["ends"]
    assert [(int(part.start), int(part.end)) for part in feature.coordinates] == [(0, 300), (2700, 3000)]


def _on_a_shared_circle(record: SeqRecord, start: int | None):
    """The feature objects of ``record`` drawn on a circle it shares with another record (one-circle layout)."""
    plan = _plan(InMemoryRecordSource(record), start)
    place = CirclePlace(offset=100, length=5200, scale_length=_LENGTH)
    result = create_feature_layers(
        plan.records[0], {}, ["CDS"], {"CDS": "gray"}, False, True, {},
        layer_mode=FeatureLayerMode(joins_over_origin=True),
        record_transform=plan.transforms[0].with_circle(place, _LENGTH),
    )
    return {feature.qualifiers["locus_tag"][0]: feature for feature in result.foreground_features.values()}


_OVER = ("over", _join((2700, 3000), (0, 300)))


def test_a_record_on_a_shared_circle_draws_a_join_in_order_as_written_inside_its_arc():
    # Review r1 HIGH 1: the record's ends lie next to the gaps to the other records, so its origin is no point of
    # the drawing. The join keeps its connector inside the record's arc, as on dev, and its label stands on a part.
    features = _on_a_shared_circle(_record(_IN_ORDER, _MID), None)
    ends = features["ends"]
    assert not ends.part_contacts
    assert [part.kind for part in ends.display_parts] == ["block", "line", "block"]
    segment = display_label_segment(ends, 5200, circular=True)
    assert segment is not None and segment.span == 300
    # Its connector line runs under "mid", which takes a lane of its own.
    assert ends.feature_track_id != features["mid"].feature_track_id


def test_the_label_of_a_join_written_over_the_origin_of_a_record_on_a_shared_circle_stands_on_a_part():
    # Review r1: the first head joined this pair on a shared circle and anchored its label at the record's arc end.
    # (OV-3864, the label hidden under the next record's blocks in one-circle drawings, is a paint-order bug in the
    # Circular assembler and is not guarded here.)
    feature = _on_a_shared_circle(_record(_OVER), None)["over"]
    # Its parts touch over the record's origin, but the drawing does not meet them there: two blocks, each open at
    # the cut as one part across it is (OV-4142).
    assert feature.part_contacts == {0}
    assert [part["coord_type"] for part, _ in circular_feature_parts(feature, 5200)] == ["block", "block"]
    assert sorted(_open_ends(feature, 5200)) == [(100, 400), (2800, 3100)]
    segment = display_label_segment(feature, 5200, circular=True)
    assert segment is not None and segment.span == 300
    assert 100 < segment.middle < 3100


@pytest.mark.parametrize("location", [_IN_ORDER, _OVER])
def test_a_display_start_inside_a_record_on_a_shared_circle_joins_over_the_origin_it_draws(location):
    # From display start 1001 the record's origin lies inside its arc: the parts meet there, as on its own circle.
    feature = _on_a_shared_circle(_record(location), 1001)[location[0]]
    assert feature.part_contacts == {0}
    assert not any(part.kind == "line" for part in feature.display_parts)
    segment = display_label_segment(feature, 5200, circular=True)
    assert segment is not None and segment.span == 600
    # One block on the circle, so the label at its middle stands on no seam (OV-3866).
    assert [part["coord_type"] for part, _ in circular_feature_parts(feature, 5200)] == ["block"]


@pytest.mark.parametrize(("location", "start", "contacts", "block"), [
    # OV-4050 review r1 MEDIUM 2: on a shared circle the record's arc is cut at its display start (its origin from
    # the whole view), so parts that touch there are drawn at the two ends of the arc and do not meet. The label
    # stands on the longest drawn block, 1001..1300 or 1201..1650, as on dev, not on a group of parts the drawing
    # does not meet.
    (_join((2800, 3000), (0, 200), (1000, 1300)), None, {0}, (1100, 1400)),
    (_join((1000, 1300), (0, 200), (2800, 3000), strand=-1), None, {1}, (1100, 1400)),
    (_join((200, 500), (500, 900), (1200, 1650)), 501, {0}, (800, 1250)),
    (_join((1200, 1650), (500, 900), (200, 500), strand=-1), 501, {1}, (800, 1250)),
    # OV-4141: one part over the same bases, 201..900, draws the same blocks as the touching pair 201..500 and
    # 501..900; its label stands on the same block, not on the 400 bp piece of the part the cut splits (dev).
    (_join((200, 900), (1200, 1650)), 501, set(), (800, 1250)),
    (_join((1200, 1650), (200, 900), strand=-1), 501, set(), (800, 1250)),
])
def test_the_label_of_a_record_on_a_shared_circle_reads_only_the_blocks_its_drawing_meets(
    location, start, contacts, block,
):
    feature = _on_a_shared_circle(_record(("f", location)), start)["f"]
    segment = display_label_segment(feature, 5200, circular=True)
    assert segment is not None and (segment.start, segment.end) == block
    # The parts touch at the cut (a contact the feature goes on across, open there: OV-4142); the label reads the
    # blocks the drawing meets (``runs``), not that contact.
    assert feature.part_contacts == contacts


@pytest.mark.parametrize("strand", [1, -1])
def test_a_part_across_the_display_start_on_the_record_own_circle_stays_one_label_block(strand):
    # OV-4141: on its own circle the record's display start is no cut of the drawing: one part across it, or two
    # parts that touch there, are one block, 2701..400 (bases 201..900), and hold the label.
    for location in (_join((200, 500), (500, 900), (1200, 1650)), _join((200, 900), (1200, 1650))):
        if strand == -1:
            location = _join(*[(int(part.start), int(part.end)) for part in reversed(location.parts)], strand=-1)
        feature = _features(_record(("f", location)), "circular", 501)["f"]
        segment = display_label_segment(feature, _LENGTH, circular=True)
        assert segment is not None and (segment.start, segment.end, segment.span) == (2700, 400, 700)


_ROUND_THE_RECORD = [("single", SimpleLocation(0, _LENGTH, strand=1)), ("over", _join((1500, 3000), (0, 1500)))]


def _embedded_middle(
    label_bp: float, middle_bp: float, block_bp: tuple[float, float], total_length: int,
    outline_radii_at=lambda _position: (0.0, 1000.0),
) -> float | None:
    """Where the embed decision of label placement (``embedded_label_place``) draws a label ``label_bp`` wide, centred
    on ``middle_bp`` in the block ``block_bp`` (read clockwise round the circle), inside a lane whose outline is
    ``outline_radii_at`` (by default wider than the glyphs); None when it goes outside."""
    radius = 100.0
    half_px = 0.5 * label_bp * 2 * math.pi * radius / total_length
    return embedded_label_place(
        EmbeddedGlyphBox(-half_px, half_px, -1.0, 1.0), radius, 0.0, middle_bp, total_length, outline_radii_at,
        block_bp, 0.0,
    ).middle


@pytest.mark.parametrize(("location", "start", "piece"), [
    (_ROUND_THE_RECORD[0], 1001, (100, 2100)), (_ROUND_THE_RECORD[0], 2001, (1100, 3100)),
    (_ROUND_THE_RECORD[0], 2501, (600, 3100)), (_ROUND_THE_RECORD[1], 1001, (600, 3100)),
    (_ROUND_THE_RECORD[1], 2001, (100, 2600)), (_ROUND_THE_RECORD[1], 2501, (100, 2100)),
    # Two pieces of equal length: the first in the feature's own order holds the label (1..1500 on the plus strand,
    # 3000..1501 on the minus strand).
    (_ROUND_THE_RECORD[0], 1501, (1600, 3100)), (("single", SimpleLocation(0, _LENGTH, strand=-1)), 1501, (100, 1600)),
])
def test_a_label_group_round_the_whole_record_on_a_shared_circle_is_its_longest_piece_on_the_record_arc(
    location, start, piece,
):
    # Review r4 NEW 2, r5 finding 1, r6 finding 1: from a display start the record's display cut splits the group
    # round the record's whole arc ([100, 3100) here) into two pieces that meet only over the cut. The segment read
    # past the arc's end (2100..7300, then 2100..5100), then held the group's traversal middle, which can lie at
    # the cut; it is the longer piece, with the label at its middle.
    feature = _on_a_shared_circle(_record(location), start)[location[0]]
    segment = display_label_segment(feature, 5200, circular=True)
    assert segment is not None and (segment.start, segment.end) == piece
    assert (segment.span, segment.middle) == (piece[1] - piece[0], (piece[0] + piece[1]) / 2)
    # A short label stands inside, as in the whole view.
    assert _label_kinds(_record(location), None)[location[0]] == "inside"
    assert _label_kinds(_record(location), start)[location[0]] == "inside"


@pytest.mark.parametrize(("second", "piece", "fits"), [
    ((1501, 2400), (2100, 3100), 351), ((1501, 2999), (601, 2099), 701), ((1500, 3000), (100, 2100), 951),
])
def test_a_label_group_split_at_its_record_display_cut_on_a_shared_circle_is_its_longest_piece(second, piece, fits):
    # OV-4055: from display start 1001 the first part of join(1..1500,1502..2400) runs from 2100 to the record arc's
    # end at 3100 and goes on from its start at 100. The segment read 2100..600 over the circle's origin, through the
    # other records' arcs, so a label wider than the room left before 3100 embedded past the record's end. The part
    # is two pieces, 1,000 bp at the arc's end and 500 bp at its start; the label stands in the longer one.
    # The label stands on the longest drawn block (OV-4141): the 1,498 bp second part of join(1..1500,1502..2999)
    # is longer than either piece of the first part, which the cut splits (dev: the 1,000 bp piece).
    # join(1..1500,1501..3000) is one block from 1..1500 to 3000 (D-232): its 500 bp piece at the arc's start goes
    # on into the second part, 2,000 bp from 100 to 2100, and the label stands there.
    feature = _on_a_shared_circle(_record(("inord", _join((0, 1500), second))), 1001)["inord"]
    segment = display_label_segment(feature, 5200, circular=True)
    middle = (piece[0] + piece[1]) / 2
    assert segment is not None and (segment.start, segment.end, segment.middle) == (*piece, middle)
    assert _embedded_middle(2 * fits, middle, piece, 5200) == middle
    assert _embedded_middle(2 * (fits + 150), middle, piece, 5200) is None


def _one_circle_drawing(record: SeqRecord, start: int | None, *, alone: bool = False) -> ET.Element:
    """The one-circle drawing of ``record`` (display start ``start``) and a 2,000 bp record (``record`` alone with
    ``alone``), labels outside."""
    other = SeqRecord(Seq(_SEQUENCE[:2000]), id="other", name="other", annotations={
        "topology": "circular", "molecule_type": "DNA",
    })
    other.features = [SeqFeature(SimpleLocation(200, 1800, strand=-1), type="CDS", qualifiers={"locus_tag": ["b1"]})]
    drawing = plan_request(CircularDiagramRequest(
        records=(
            RecordInput(InMemoryRecordSource(record), display=RecordDisplayOptions(start_coordinate=start)),
            *(() if alone else (RecordInput(InMemoryRecordSource(other)),)),
        ),
        options=CircularDiagramOptions(config=apply_config_overrides(None, {"labels.circular.scope": "outer"})),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )).build()
    return ET.fromstring(drawing.tostring())


_SVG = "{http://www.w3.org/2000/svg}"


def _label_kinds(record: SeqRecord, start: int | None) -> dict[str, str]:
    """Each feature label of ``_one_circle_drawing``: "inside" for a label along its block (a text path),
    "outside" for one at the end of a leader."""
    kinds = {}
    for node in _one_circle_drawing(record, start).iter(f"{_SVG}text"):
        if node.get("data-label-feature-id"):
            kinds["".join(node.itertext())] = "inside" if node.find(f"{_SVG}textPath") is not None else "outside"
    return kinds


def _path_points(d: str) -> list[tuple[float, float]]:
    """The end points of the commands of an SVG path of M, L and A commands."""
    points = []
    for _, arguments in re.findall(r"([MLA])\s*([^MLAz]+)", d):
        x, y = arguments.split()[-1].split(",")
        points.append((float(x), float(y)))
    return points


def _turn(point: tuple[float, float], around: float) -> float:
    """The clockwise angle of ``point`` from the top of the circle, in degrees from ``around`` (-180..180)."""
    return (math.degrees(math.atan2(point[0], -point[1])) - around + 180.0) % 360.0 - 180.0


def _inside_label_stands_in_one_block(record: SeqRecord, start: int | None, text: str) -> bool:
    """Whether the label ``text`` of ``_one_circle_drawing`` is drawn inside, along an arc that lies within one
    drawn block of its feature (so it never reaches past its record's arc)."""
    svg = _one_circle_drawing(record, start)
    paths = {node.get("id"): node for node in svg.iter(f"{_SVG}path")}
    (label,) = [node for node in svg.iter(f"{_SVG}text") if "".join(node.itertext()) == text]
    text_path = label.find(f"{_SVG}textPath")
    if text_path is None:
        return False
    reference = text_path.get("{http://www.w3.org/1999/xlink}href") or text_path.get("href") or ""
    ends = _path_points(paths[reference.lstrip("#")].get("d", ""))
    for block in paths.values():
        if (block.get("data-gbdraw-feature-id") == label.get("data-label-feature-id")
                and block.get("data-gbdraw-feature-part") == "block"):
            # Angles read from the block's first point: a block shorter than half the circle does not wrap.
            points = _path_points(block.get("d", ""))
            around = math.degrees(math.atan2(points[0][0], -points[0][1]))
            turns = [_turn(point, around) for point in points]
            if all(min(turns) <= _turn(point, around) <= max(turns) for point in ends):
                return True
    return False


@pytest.mark.parametrize("start", [None, 2001, 2501])
def test_a_short_label_of_a_join_over_the_record_origin_stands_inside_its_block_on_a_shared_circle(start):
    # Review r5 finding 1: dev and the whole view draw "a1" inside its block; head 0d0a2e1c5 drew it outside.
    record = _record(("a1", _join((1500, 3000), (0, 1500))))
    assert _label_kinds(record, start)["a1"] == "inside"


def test_a_long_label_of_a_join_split_at_its_record_display_cut_stays_on_its_record_arc_on_a_shared_circle():
    # OV-4055: the label stood inside past the record arc's end, over the gap to the next record. It now stands in
    # the longest drawn block, 100..2100 (the first part's 500 bp piece at the arc's start and the second part it
    # touches, D-232), which it fits.
    record = _record(("a1", _join((0, 1500), (1500, 3000))))
    record.features[0].qualifiers["product"] = ["replication initiator protein RepA of the plasmid"]
    assert _inside_label_stands_in_one_block(record, 1001, "replication initiator protein RepA of the plasmid")


_OVER_HALVES = _join((1500, 3000), (0, 1500))
_OVER_HALVES_MINUS = _join((0, 1500), (1500, 3000), strand=-1)


@pytest.mark.parametrize(("location", "start"), [
    (_OVER_HALVES, 10), (_OVER_HALVES, 2990), (_OVER_HALVES_MINUS, 10), (_OVER_HALVES_MINUS, 2990),
    (_OVER[1], 3000), (SimpleLocation(0, _LENGTH, strand=1), 1501),
])
def test_a_short_label_of_a_group_cut_at_its_record_display_cut_stands_inside_its_longest_piece(location, start):
    # Review r6 finding 1: from these display starts the group's traversal middle lies next to the record's display
    # cut, at the end of the piece under it, so "rpoB" did not fit there and went outside on a leader. dev drew it
    # inside the longer piece; the label stands at the middle of the group's longest piece. The single CDS from
    # display start 1501 (two 1,500 bp pieces) has it in the first piece of its traversal (dev: outside).
    assert _inside_label_stands_in_one_block(_record(("rpoB", location)), start, "rpoB")


def _drawn_label(record: SeqRecord, start: int | None, *, alone: bool) -> list[tuple]:
    """The feature labels of ``_one_circle_drawing`` as drawn: each text node's attributes (ids and references left
    out, as they name the feature), its text, and the path its text runs along."""
    svg = _one_circle_drawing(record, start, alone=alone)
    paths = {node.get("id"): node.get("d") for node in svg.iter(f"{_SVG}path")}
    drawn = []
    for node in svg.iter(f"{_SVG}text"):
        if node.get("data-label-feature-id"):
            for item in node.iter():
                reference = item.get("{http://www.w3.org/1999/xlink}href") or item.get("href") or ""
                drawn.append((
                    sorted((key, value) for key, value in item.attrib.items()
                           if key != "id" and not key.endswith("href") and not key.startswith("data-label-feature")),
                    (item.text or "").strip(), paths.get(reference.lstrip("#")),
                ))
    return drawn


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("alone", [True, False])
def test_one_geometry_at_the_arc_cut_of_a_record_drawn_on_one_circle_has_one_label(alone, strand):
    # OV-4141: from display start 501 one part 201..900 and two parts 201..500 and 501..900 that touch draw the
    # same blocks at the record's arc ends, with --one_circle alone or beside another record. Their labels are
    # drawn alike, on the longest drawn block 1201..1650 (dev put the one part's label on its 400 bp piece).
    pair, part = _join((200, 500), (500, 900), (1200, 1650)), _join((200, 900), (1200, 1650))
    if strand == -1:
        pair = _join((1200, 1650), (500, 900), (200, 500), strand=-1)
        part = _join((1200, 1650), (200, 900), strand=-1)
    drawn = []
    for location in (pair, part):
        record = _record(("f", location))
        record.features[0].qualifiers["product"] = ["DNA polymerase"]
        drawn.append(_drawn_label(record, 501, alone=alone))
    assert drawn[0] and drawn[0] == drawn[1]


def test_a_one_circle_drawing_keeps_the_connector_of_a_join_in_order_inside_the_record_arc():
    other = SeqRecord(Seq(_SEQUENCE[:2000]), id="other", name="other", annotations={
        "topology": "circular", "molecule_type": "DNA",
    })
    drawing = build_circular_multi_diagram(
        [_record(_IN_ORDER), other], options=CircularDiagramOptions(),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )
    parts = Counter(
        node.get("data-gbdraw-feature-part") for node in ET.fromstring(drawing.tostring()).iter()
        if node.get("data-gbdraw-feature-part")
    )
    assert parts["connector"] == 1


def _seams(feature, total_length: int, origin: int) -> list[tuple[int, int]]:
    """The drawn blocks of ``feature`` that close at display offset ``origin`` (a stroked edge there)."""
    return [
        (int(part["coord_start"]), int(part["coord_end"]))
        for part, _ in circular_feature_parts(feature, total_length)
        if part["coord_type"] == "block"
        and ((int(part["coord_end"]) % total_length == origin and not part["open_end"])
             or (int(part["coord_start"]) % total_length == origin and not part["open_start"]))
    ]


@pytest.mark.parametrize("strand", [1, -1])
def test_a_join_over_the_origin_draws_no_seam_there_from_a_display_start(strand):
    # Review r2 MEDIUM 1: from display start 1001 the two parts met at the origin as two stroked blocks, and the
    # label at the middle of both stood on that seam. The origin lies at display offset 3000 - 1000 = 2000.
    record = _record(("ends", _join((0, 300), (2700, 3000), strand=strand)))
    feature = _features(record, "circular", 1001)["ends"]
    assert _seams(feature, _LENGTH, 2000) == []
    assert [part["coord_type"] for part, _ in circular_feature_parts(feature, _LENGTH)] == ["block"]



def _whole_record(length: int, *parts: tuple[int, int], strand: int = 1) -> SeqRecord:
    """A ``length`` bp circular record with one CDS "whole" of ``parts`` (one part: a simple location)."""
    record = SeqRecord(Seq(_SEQUENCE[:length]), id="short", name="short", annotations={
        "topology": "circular", "molecule_type": "DNA",
    })
    location = _join(*parts, strand=strand) if len(parts) > 1 else SimpleLocation(*parts[0], strand=strand)
    record.features = [SeqFeature(location, type="CDS", qualifiers={"locus_tag": ["whole"]})]
    return record


def _drawn_blocks(feature, total_length: int) -> list[int]:
    """The bases each drawn block of ``feature`` covers, as the Circular drawer reads them (``_span_bp``)."""
    return [
        _span_bp(part, total_length) for part, _ in circular_feature_parts(feature, total_length)
        if part["coord_type"] == "block"
    ]


def test_a_feature_written_over_the_origin_of_a_short_record_draws_no_seam_from_a_display_start():
    # OV-3866: a 100 bp record with join(51..100,1..50) from display start 50 drew a stroked seam at the origin,
    # display offset 100 - 49 = 51; the feature reads round the whole circle.
    feature = _features(_whole_record(100, (50, 100), (0, 50)), "circular", 50)["whole"]
    assert feature.part_contacts == {0}
    assert _seams(feature, 100, 51) == []


def _display_offset(base: int, total_length: int, start: int | None) -> int:
    """The display offset of the boundary before 1-based ``base`` from display start ``start`` (None: whole view)."""
    return (base - 1 - ((start or 1) - 1)) % total_length


def _head_base(feature, total_length: int, start: int | None) -> int:
    """The 1-based base the arrowhead of ``feature`` points at: the end of its last block on the plus strand, the
    start on the minus strand, read back from display offsets."""
    (head, _), = [(part, last) for part, last in circular_feature_parts(feature, total_length) if last]
    offset = int(head["coord_end"]) - 1 if head["coord_strand"] == "positive" else int(head["coord_start"])
    return (offset + (start or 1) - 1) % total_length + 1


_STARTS = [None, 1, 26, 50, 51]


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("start", _STARTS)
def test_a_join_over_the_whole_record_draws_one_block_round_the_circle(strand, start):
    # OV-3866's own case: the parts of join(51..100,1..50) touch at both ends. They join where the feature itself
    # crosses the origin, and the block they make covers the whole circle in every view, with no stroked edge at
    # the origin and its arrowhead at the written 3' end: base 50 on the plus strand, base 51 for
    # complement(join(51..100,1..50)) (review r3 HIGH 1: from display starts 1 and 51 the minus join was merged
    # at base 50|51 and drew its arrowhead and a seam at the origin).
    parts = ((50, 100), (0, 50)) if strand == 1 else ((0, 50), (50, 100))
    feature = _features(_whole_record(100, *parts, strand=strand), "circular", start)["whole"]
    assert feature.part_contacts == {0}
    # From display starts 26 and 50 the display axis also cut the ring; it is one block there too (OV-4053).
    assert _drawn_blocks(feature, 100) == [100]
    assert _seams(feature, 100, _display_offset(1, 100, start)) == []
    assert _head_base(feature, 100, start) == (50 if strand == 1 else 51)


def _open_ends(feature, total_length: int) -> list[tuple[int, int]]:
    """The drawn blocks of ``feature`` left open at an end (no edge stroked there: a cut the drawing goes on past)."""
    return [
        (int(part["coord_start"]), int(part["coord_end"]))
        for part, _ in circular_feature_parts(feature, total_length)
        if part["coord_type"] == "block" and (part["open_start"] or part["open_end"])
    ]


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("start", [None, 1, 41, 50, 60])
def test_a_feature_across_the_display_axis_end_draws_one_block(strand, start):
    # OV-4053: from display start 50, 41..60 on a 100 bp record runs over the display axis end (base 49|50). It was
    # drawn as two fills with open ends there, and a faint light hairline showed between them. It is one block, as
    # in the whole view, with its arrowhead at the written 3' end (base 60; base 41 on the minus strand).
    record = _whole_record(100, (40, 60), strand=strand)
    feature = _features(record, "circular", start)["whole"]
    assert _drawn_blocks(feature, 100) == [20]
    assert _open_ends(feature, 100) == []
    assert _head_base(feature, 100, start) == (60 if strand == 1 else 41)
    assert _drawn_parts(InMemoryRecordSource(record), start)["block"] == 1


@pytest.mark.parametrize(("strand", "parts", "start"), [
    # The display axis cuts the part with the arrowhead: 1..20 from display start 10, 81..100 (minus) from 95.
    (1, ((80, 100), (0, 20)), 10), (-1, ((0, 20), (80, 100)), 95),
    # ... or the part before the origin: 81..100 from display start 95, 1..20 (minus) from 10.
    (1, ((80, 100), (0, 20)), 95), (-1, ((0, 20), (80, 100)), 10),
])
def test_a_join_over_the_origin_cut_by_the_display_axis_draws_one_block(strand, parts, start):
    # OV-4053: the origin contact was joined, but the piece cut at the display axis end stayed a block of its own.
    feature = _features(_whole_record(100, *parts, strand=strand), "circular", start)["whole"]
    assert feature.part_contacts == {0}
    assert _drawn_blocks(feature, 100) == [40]
    assert _open_ends(feature, 100) == []
    assert _head_base(feature, 100, start) == (20 if strand == 1 else 81)


def test_a_connector_across_the_display_axis_end_draws_one_line():
    # OV-4053: the connector line of join(31..40,61..70) over the display axis end from display start 50 was two
    # stroked pieces meeting there.
    record = _whole_record(100, (30, 40), (60, 70))
    lines = [part for part, _ in circular_feature_parts(_features(record, "circular", 50)["whole"], 100)
             if part["coord_type"] == "line"]
    assert [(int(line["coord_start"]), int(line["coord_end"]) % 100) for line in lines] == [(91, 11)]
    assert _drawn_parts(InMemoryRecordSource(record), 50) == Counter({"block": 2, "connector": 1})


@pytest.mark.parametrize(("strand", "parts"), [
    (1, ((90, 95), (5, 10))), (-1, ((5, 10), (90, 95))), (1, ((60, 95), (5, 40))),
])
@pytest.mark.parametrize("start", [None, 1, 50, 93, 98])
def test_a_connector_over_the_origin_draws_one_line_in_every_view(strand, parts, start):
    # Review r1 finding 1: the connector of join(91..95,6..10) runs over the origin in two pieces (96..100, 1..5),
    # which meet there. They are one line, drawn as one path, from every display start (also 98, which cuts the
    # line at the display axis end) and in the whole view, which drew two butt-capped pieces meeting at the origin.
    record = _whole_record(100, *parts, strand=strand)
    feature = _features(record, "circular", start)["whole"]
    assert not feature.part_contacts
    lines = [part for part, _ in circular_feature_parts(feature, 100) if part["coord_type"] == "line"]
    assert [_span_bp(line, 100) for line in lines] == [10]
    assert _drawn_parts(InMemoryRecordSource(record), start) == Counter({"block": 2, "connector": 1})


def test_a_feature_across_its_record_display_cut_on_a_shared_circle_stays_two_pieces():
    # On a circle shared with other records the record's display cut stands at the two ends of its arc ([100, 3100)
    # on a 5,200 bp circle), next to the gaps to the other records: the pieces it cuts do not meet and stay apart,
    # each open at the cut.
    feature = _on_a_shared_circle(_record(("x", SimpleLocation(800, 1200, strand=1))), 1001)["x"]
    assert sorted(_open_ends(feature, 5200)) == [(100, 300), (2900, 3100)]


@pytest.mark.parametrize(("strand", "parts", "head"), [
    (1, ((0, 50), (50, 100)), 100), (1, ((0, 50), (50, 99)), 99), (1, ((20, 50), (50, 100)), 100),
    (1, ((0, 10), (10, 100)), 100), (-1, ((50, 100), (0, 50)), 1), (-1, ((50, 99), (0, 50)), 1),
    (-1, ((50, 100), (20, 50)), 21),
])
@pytest.mark.parametrize("start", _STARTS)
def test_a_touching_join_in_order_draws_one_block_without_a_seam_where_they_meet(strand, parts, head, start):
    # Review r4 NEW 1 kept the seam at 50|51 of join(1..50,51..100), join(1..50,51..99) and join(21..50,51..100).
    # D-232 (OV-4050): touching parts in the feature's own order are one block wherever they meet, as over the
    # origin, in every view: no stroked edge where they meet (base 50|51, or 10|11), and the arrowhead at the
    # written 3' end (base 100 or 99; base 1 or 21 for the complement form).
    feature = _features(_whole_record(100, *parts, strand=strand), "circular", start)["whole"]
    contact = parts[0][1] if strand == 1 else parts[0][0]
    assert _seams(feature, 100, _display_offset(contact + 1, 100, start)) == []
    assert _drawn_blocks(feature, 100) == [sum(end - begin for begin, end in parts)]
    assert _head_base(feature, 100, start) == head
    assert feature.part_contacts == {0}


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("start", _STARTS)
def test_the_label_of_a_touching_join_in_order_over_the_whole_record_stands_inside_its_block(strand, start):
    # s26: dev read join(1..50,51..100) as one 100 bp label group (an order-free merge of its two parts) and put
    # the label outside the circle at the origin, or across the seam at 50|51. The feature is one block round the
    # whole circle (D-232), and its label stands inside it, as for join(51..100,1..50).
    record = _whole_record(100, *(((0, 50), (50, 100)) if strand == 1 else ((50, 100), (0, 50))), strand=strand)
    feature = _features(record, "circular", start)["whole"]
    if start is None:
        span = _candidate_segment(feature, 100)[3]
    else:
        segment = display_label_segment(feature, 100, circular=True)
        assert segment is not None
        span = segment.span
    assert span == 100
    assert _whole_view_labels(record, start)["whole"]["is_embedded"]


@pytest.mark.parametrize("start", [None, 2])
def test_a_two_base_join_over_the_origin_draws_one_block(start):
    # join(2,1) on a 2 bp record: two 1 bp parts that touch at both ends, one block of 2 bp.
    feature = _features(_whole_record(2, (1, 2), (0, 1)), "circular", start)["whole"]
    assert feature.part_contacts == {0}
    assert _drawn_blocks(feature, 2) == [2]


@pytest.mark.parametrize(("length", "parts"), [(100, ((50, 100), (0, 50))), (2, ((1, 2), (0, 1)))])
def test_the_label_of_a_join_over_the_whole_record_stands_inside_the_middle_of_its_block(length, parts):
    # The block round the whole circle holds its label like any block it fits in; its ends read as the whole
    # circle (dev read them as 0 bp and put the label outside the circle, or on one part).
    feature = _features(_whole_record(length, *parts), "circular")["whole"]
    start_bp, end_bp, middle, span, _ = _candidate_segment(feature, length)
    assert (start_bp, end_bp, span, middle) == (parts[0][0], parts[0][0] + length, length, 0)
    labels = _whole_view_labels(_whole_record(length, *parts))
    assert labels["whole"]["is_embedded"]


@pytest.mark.parametrize("start", [1, 26, 50, 51])
def test_the_label_of_a_join_over_the_whole_record_stands_inside_its_block_from_a_display_start(start):
    # Review r3 MEDIUM 2: from display starts 1, 26 and 50 the display label segment of the block round the whole
    # circle began and ended at one offset and read as empty, so the label stood outside the circle; the whole
    # view and display start 51 put it inside. The segment ends a circle's length after it starts.
    record = _whole_record(100, (50, 100), (0, 50))
    segment = display_label_segment(_features(record, "circular", start)["whole"], 100, circular=True)
    assert segment is not None and (segment.span, segment.end - segment.start) == (100, 100)
    assert _whole_view_labels(record, start)["whole"]["is_embedded"]



@pytest.mark.parametrize("start", [1, 2, 26, 50])
def test_a_part_over_the_whole_record_holds_its_label_from_a_display_start_as_in_the_whole_view(start):
    # One representation of a segment round the whole circle (``end_over_origin``): a part over the whole record
    # that the feature does not join (its parts overlap) reads as the whole circle from a display start too.
    record = _whole_record(100, (0, 100), (90, 100))
    segment = display_label_segment(_features(record, "circular", start)["whole"], 100, circular=True)
    assert segment is not None and (segment.span, segment.end - segment.start) == (100, 100)
    assert _whole_view_labels(record)["whole"]["is_embedded"]
    assert _whole_view_labels(record, start)["whole"]["is_embedded"]


def _whole_view_labels(record: SeqRecord, start: int | None = None) -> dict:
    """The label entries of ``record``'s Circular view (labels outside, ``auto`` rendering), by stable id: the
    whole view, or from display start ``start``."""
    cfg = GbdrawConfig.from_dict(modify_config_dict(load_config_toml("gbdraw.data", "config.toml"), {
        "labels.rendering": "auto", "labels.filtering.blacklist_keywords": [], "labels.circular.scope": "outer",
    }))
    features = _features(record, "circular", start)
    transform = _plan(InMemoryRecordSource(record), start).transforms[0] if start is not None else None
    return {
        label["stable_id"]: label
        for label in prepare_label_list(
            features, len(record.seq), 390, 0.19, CircularRenderProfile(cfg), record_transform=transform,
        ).labels
    }


# D-232 (OV-4050): touching parts of a join in the feature's own order are one block without a seam in Circular
# and Linear, wherever they meet, with the arrowhead at the written 3' end and the label on the whole block.
_IN_ORDER_2K = {
    # join(201..500,501..900): one block 201..900, its arrowhead at base 900.
    "plus": (((200, 500), (500, 900)), 1, (200, 900), 900),
    # complement(join(1101..1400,1401..1800)): one block 1101..1800, its arrowhead at base 1101.
    "minus": (((1400, 1800), (1100, 1400)), -1, (1100, 1800), 1101),
}


def _record_2k(parts: tuple[tuple[int, int], ...], strand: int) -> SeqRecord:
    record = SeqRecord(Seq(_SEQUENCE[:2000]), id="rec", name="rec", annotations={
        "topology": "circular", "molecule_type": "DNA",
    })
    record.features = [SeqFeature(_join(*parts, strand=strand), type="CDS", qualifiers={"locus_tag": ["f"]})]
    return record


def _linear(record: SeqRecord, start: int | None, monkeypatch: pytest.MonkeyPatch):
    """The Linear drawing of ``record`` (display start ``start`` on its circle): its root, its one feature as the
    Linear labels read it, its label entry, and the record length and width the labels are placed in."""
    import gbdraw.diagrams.linear.precalc as linear_precalc
    from gbdraw.api.options import LinearDiagramOptions
    from gbdraw.api.requests import LinearDiagramRequest

    prepare = linear_precalc.linear_record_labels
    captured = []

    def capture(feature_dict, genome_length, alignment_width, *args, **kwargs):
        result = prepare(feature_dict, genome_length, alignment_width, *args, **kwargs)
        captured.append((feature_dict, result.labels, float(genome_length), float(alignment_width)))
        return result

    monkeypatch.setattr(linear_precalc, "linear_record_labels", capture)
    display = RecordDisplayOptions(is_circular=True, start_coordinate=start) if start else RecordDisplayOptions()
    result = plan_request(LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(record), display=display),),
        options=LinearDiagramOptions(config=apply_config_overrides(None, {
            "labels.linear.scope": "all", "labels.rendering": "external_only",
            "canvas.show_gc": False, "canvas.show_skew": False,
        })),
    )).build()
    feature_dict, labels, genome_length, width = captured[-1]
    (feature,) = feature_dict.values()
    (label,) = labels
    return ET.fromstring(result.drawing.tostring()), feature, label, genome_length, width


def _block_paths(root: ET.Element) -> int:
    """How many block paths the drawing draws (an outline drawn over a block cut by the display axis not counted)."""
    return len({
        node.get("id") for node in root.iter()
        if node.get("data-gbdraw-feature-part") == "block" and not str(node.get("id")).endswith("__outline")
    })


@pytest.mark.parametrize("name", sorted(_IN_ORDER_2K))
@pytest.mark.parametrize("start", [None, 701, 1301])
def test_touching_parts_in_order_are_one_circular_block_with_its_arrowhead_and_label(name, start):
    # Display start 701 cuts 501..900, and 1301 cuts 1101..1400: the cut rejoins at the axis end (OV-4053).
    parts, strand, block, head = _IN_ORDER_2K[name]
    record = _record_2k(parts, strand)
    assert _drawn_parts(InMemoryRecordSource(record), start) == Counter({"block": 1})
    feature = _features(record, "circular", start)["f"]
    assert _drawn_blocks(feature, 2000) == [block[1] - block[0]]
    assert _open_ends(feature, 2000) == []
    assert _head_base(feature, 2000, start) == head
    assert feature.part_contacts == {0}
    if start is None:
        start_bp, end_bp, middle, span, _ = _candidate_segment(feature, 2000)
        assert (start_bp, end_bp, middle, span) == (*block, sum(block) / 2, block[1] - block[0])
    else:
        segment = display_label_segment(feature, 2000, circular=True)
        assert segment is not None and segment.span == block[1] - block[0]
        # Its middle, read back from the display offset, is the block's.
        assert (segment.middle + start - 1) % 2000 == sum(block) / 2


@pytest.mark.linear
@pytest.mark.parametrize("name", sorted(_IN_ORDER_2K))
def test_touching_parts_in_order_are_one_linear_block_with_its_arrowhead_and_label(name, monkeypatch):
    parts, strand, block, head = _IN_ORDER_2K[name]
    root, feature, label, genome_length, width = _linear(_record_2k(parts, strand), None, monkeypatch)
    assert _block_paths(root) == 1
    (drawn,) = [part.location for part in linear_drawn_parts(feature) if part.location.kind == "block"]
    assert (int(drawn.start), int(drawn.end), drawn.is_last) == (*block, True)
    # The arrowhead is drawn at the 3' end of the last block: its end on the plus strand, its start on the minus.
    assert (int(drawn.end) if strand == 1 else int(drawn.start) + 1) == head

    def x(position: float) -> float:
        return normalize_position_to_linear_track(position, genome_length, width)

    assert (label["feature_start_x"], label["feature_end_x"]) == pytest.approx((x(block[0]), x(block[1])))
    assert label["feature_anchor_x"] == pytest.approx(x(sum(block) / 2))


@pytest.mark.linear
def test_a_display_start_cutting_touching_parts_in_order_cuts_one_linear_block_at_the_axis_ends(monkeypatch):
    # From display start 701 the axis runs 701..2000,1..700: 201..900 is cut at its two ends into 701..900 (with
    # the arrowhead) and 201..700, which is one block over the contact at 500|501; its label stands there.
    parts, strand, _block, _head = _IN_ORDER_2K["plus"]
    root, feature, label, genome_length, width = _linear(_record_2k(parts, strand), 701, monkeypatch)
    assert _block_paths(root) == 2
    blocks = sorted(
        (int(part.location.start), int(part.location.end), part.location.is_last)
        for part in linear_drawn_parts(feature) if part.location.kind == "block"
    )
    assert blocks == [(0, 200, True), (1500, 2000, False)]

    def x(position: float) -> float:
        return normalize_position_to_linear_track(position, genome_length, width)

    assert (label["feature_start_x"], label["feature_end_x"]) == pytest.approx((x(1500), x(2000)))


@pytest.mark.linear
@pytest.mark.parametrize("strand", [1, -1])
def test_a_touching_join_in_order_over_the_whole_record_is_one_linear_block(strand, monkeypatch):
    # join(1..50,51..100) and complement(join(1..50,51..100)) on a 100 bp record: one block 1..100.
    parts = ((0, 50), (50, 100)) if strand == 1 else ((50, 100), (0, 50))
    root, feature, label, genome_length, width = _linear(_whole_record(100, *parts, strand=strand), None, monkeypatch)
    assert _block_paths(root) == 1
    (drawn,) = [part.location for part in linear_drawn_parts(feature) if part.location.kind == "block"]
    assert (int(drawn.start), int(drawn.end), drawn.is_last) == (0, 100, True)
    assert label["feature_anchor_x"] == pytest.approx(normalize_position_to_linear_track(50, genome_length, width))


@pytest.mark.parametrize(("parts", "blocks"), [
    # Overlapping parts and parts with a gap are drawn as before: two blocks.
    (((0, 50), (49, 100)), [50, 51]), (((0, 50), (51, 90)), [50, 39]),
])
@pytest.mark.parametrize("start", [None, 26])
def test_overlapping_or_gapped_parts_stay_two_blocks(parts, blocks, start, monkeypatch):
    record = _whole_record(100, *parts)
    feature = _features(record, "circular", start)["whole"]
    assert sorted(_drawn_blocks(feature, 100)) == sorted(blocks)
    assert not feature.part_contacts
    root, linear_feature, *_ = _linear(record, None, monkeypatch)
    assert _block_paths(root) == 2
    assert sorted(
        int(part.location.end) - int(part.location.start)
        for part in linear_drawn_parts(linear_feature) if part.location.kind == "block"
    ) == sorted(blocks)


@pytest.mark.parametrize(("strand", "parts", "blocks"), [
    # join(91..100,1..100): the parts meet over the origin, but the second covers the whole record again. Drawn as
    # one block, the 110 bases read 10 along the circle (the 1..100 ring vanished; s30 D-202, Gallery input
    # s22 whole.gb "w2"). They stay two blocks, as the parts of any overlapping join do.
    (1, ((90, 100), (0, 100)), [10, 100]),
    (-1, ((0, 100), (90, 100)), [10, 100]),
    # Three parts: the first two meet over the origin and are one block; the third overlaps the first.
    (1, ((80, 100), (0, 50), (50, 90)), [70, 40]),
])
@pytest.mark.parametrize("start", [None, 26])
def test_parts_that_meet_over_the_origin_but_cover_a_base_twice_are_not_one_block(strand, parts, blocks, start):
    feature = _features(_whole_record(100, *parts, strand=strand), "circular", start)["whole"]
    assert sorted(_drawn_blocks(feature, 100)) == sorted(blocks)


def _between_record(location) -> SeqRecord:
    """A 2,000 bp circular record with CDS 101..400 and a misc_feature at ``location``."""
    record = SeqRecord(Seq(_SEQUENCE[:2000]), id="rec", name="rec", annotations={
        "topology": "circular", "molecule_type": "DNA",
    })
    record.features = [
        SeqFeature(SimpleLocation(100, 400, strand=1), type="CDS", qualifiers={"locus_tag": ["cds"]}),
        SeqFeature(location, type="misc_feature", qualifiers={"locus_tag": ["between"]}),
    ]
    return record


def _between(*parts: tuple[int, int]):
    locations = [SimpleLocation(start, end, strand=1) for start, end in parts]
    return locations[0] if len(locations) == 1 else CompoundLocation(locations)


def _between_features(record: SeqRecord, mode: str, start: int | None):
    """The feature objects of a ``_between_record`` as a ``mode`` ("circular" or "linear") diagram builds them."""
    if mode == "circular":
        plan = _plan(InMemoryRecordSource(record), start)
        layer_mode = FeatureLayerMode(joins_over_origin=True)
    else:
        from gbdraw.api.options import LinearDiagramOptions
        from gbdraw.api.requests import LinearDiagramRequest

        display = RecordDisplayOptions(is_circular=True, start_coordinate=start) if start else RecordDisplayOptions()
        plan = plan_request(LinearDiagramRequest(
            records=(RecordInput(InMemoryRecordSource(record), display=display),),
            options=LinearDiagramOptions(config=apply_config_overrides(None, {
                "labels.linear.scope": "all", "canvas.show_gc": False, "canvas.show_skew": False,
            })),
        ))
        layer_mode = FeatureLayerMode(past_end_as_join=True)
    result = create_feature_layers(
        plan.records[0], {}, ["CDS", "misc_feature"], {"CDS": "gray", "misc_feature": "gray"}, False, True, {},
        layer_mode=layer_mode, record_transform=plan.transforms[0],
    )
    return {feature.qualifiers["locus_tag"][0]: feature for feature in result.foreground_features.values()}


@pytest.mark.parametrize("blocks", [
    # 500^501, which Biopython reads as a part with no length; join(1..3,5^6,8..10); 500^501 twice, alone and
    # after the exon 101..400; and join(1..5,5^6,6..10), whose between position touches both its neighbours.
    ((500, 500),),
    ((0, 3), (5, 5), (7, 10)),
    ((500, 500), (500, 500)),
    ((100, 400), (500, 500), (500, 500)),
    ((0, 5), (5, 5), (5, 10)),
])
@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("start", [None, 1001])
def test_a_part_with_no_length_is_not_drawn_round_the_whole_circle(blocks, mode, start):
    # OV-4053 review r2 NEW-1: a one-piece run read its end as one circle after its start (``end_over_origin``), so
    # a between position was a ring over the whole feature track that hid CDS 101..400. OV-4050 review r1 MEDIUM 1:
    # two between positions at one place made a run that ended where it started, the same ring, and a between
    # position merged its neighbours into one block. A part with no length touches nothing: it is a 0 bp block at
    # its own place, as on dev, in both modes and from a display start as in the whole view (OV-4058, D-236).
    record = _between_record(_between(*blocks))
    features = _between_features(record, mode, start)

    def shown(position: int) -> int:
        return (position - (start or 1) + 1) % 2000

    expected = sorted((shown(low), shown(high)) for low, high in blocks)
    between = features["between"]
    if mode == "circular":
        drawn = sorted(
            (int(part["coord_start"]), int(part["coord_end"]))
            for part, _ in circular_feature_parts(between, 2000) if part["coord_type"] == "block"
        )
        assert _drawn_blocks(features["cds"], 2000) == [300]
    else:
        drawn = sorted(
            (int(part.location.start), int(part.location.end))
            for part in linear_drawn_parts(between) if part.location.kind == "block"
        )
    assert drawn == expected
    assert not between.part_contacts
    # The label stands on the longest of those blocks.
    if mode == "circular" and start is None:
        label = _candidate_segment(between, 2000)[:2]
    elif start is not None:
        segment = display_label_segment(between, 2000, circular=mode == "circular")
        assert segment is not None
        label = (segment.start, segment.end)
    else:
        return
    longest = max(high - low for low, high in expected)
    assert label in [(low, high) for low, high in expected if high - low == longest]


def _feature_record(length: int, location, topology: str) -> SeqRecord:
    """A ``length`` bp record (``topology``) with one CDS "f" at ``location``."""
    record = SeqRecord(Seq(_SEQUENCE[:length]), id="cut", name="cut", annotations={
        "topology": topology, "molecule_type": "DNA",
    })
    record.features = [SeqFeature(location, type="CDS", qualifiers={"locus_tag": ["f"]})]
    return record


def _linear_plan(record: SeqRecord, start: int | None, wrap: int | None):
    """The plan of the Linear drawing of ``record`` from display start ``start``, wrapped at ``wrap`` bp, no labels."""
    from gbdraw.api.options import LinearDiagramOptions
    from gbdraw.api.requests import LinearDiagramRequest

    overrides: dict[str, object] = {"labels.linear.scope": "none", "canvas.show_gc": False, "canvas.show_skew": False}
    if wrap is not None:
        overrides.update({
            "canvas.linear.wrap_length": wrap, "canvas.linear.track_layout": "above", "objects.scale.style": "ruler",
        })
    display = RecordDisplayOptions(is_circular=True, start_coordinate=start) if start else RecordDisplayOptions()
    return plan_request(LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(record), display=display),),
        options=LinearDiagramOptions(config=apply_config_overrides(None, overrides)),
    ))


def _linear_paths(record: SeqRecord, start: int | None, wrap: int | None) -> list[tuple[float, float, str, str]]:
    """The paths the Linear drawing of ``record`` draws for its feature: where each is placed (the translations of
    its groups), its kind and its path data, in drawing order."""
    paths: list[tuple[float, float, str, str]] = []

    def walk(node: ET.Element, x: float, y: float) -> None:
        for dx, dy in re.findall(r"translate\(([-\d.eE]+)[,\s]+([-\d.eE]+)\)", node.get("transform", "")):
            x, y = x + float(dx), y + float(dy)
        part = node.get("data-gbdraw-feature-part")
        if part:
            paths.append((round(x, 6), round(y, 6), part, str(node.get("d"))))
        for child in node:
            walk(child, x, y)

    walk(ET.fromstring(_linear_plan(record, start, wrap).build().drawing.tostring()), 0.0, 0.0)
    assert paths
    return paths


def _linear_blocks(record: SeqRecord, start: int | None, wrap: int | None) -> list[tuple[int, int, int, bool, bool, bool]]:
    """The blocks the Linear drawer draws for ``record``'s one feature (``linear_drawn_parts``): (row, start, end,
    open at the start, open at the end, arrowhead), in drawing order."""
    plan = _linear_plan(record, start, wrap)
    transform = plan.transforms[0] if wrap is None else plan.transforms[0].with_wrap(wrap, len(record.seq))
    (feature,) = create_feature_layers(
        plan.records[0], {}, ["CDS"], {"CDS": "gray"}, False, True, {},
        layer_mode=FeatureLayerMode(past_end_as_join=True), record_transform=transform,
    ).foreground_features.values()
    return [
        (part.row, int(part.location.start), int(part.location.end), part.location.open_start,
         part.location.open_end, part.location.is_last)
        for part in linear_drawn_parts(feature) if part.location.kind == "block"
    ]


# OV-4056: touching parts whose contact falls exactly on a Linear cut (a wrap row break, the display cut) drew two
# closed ends there, a stroke that reads as a part boundary, where one part across the same cut is open; the same
# join wrapped elsewhere showed no boundary. The cut opens the ends it makes once, for parts and runs alike.
# Each case: (record length, topology, the join, one part drawn over the same display bases, display start, wrap).
_CUT_CONTACTS = {
    # join(1..100,101..200) on a 1,000 bp linear record wrapped at 100: the contact is the row break.
    "row break": (1000, "linear", ((0, 100), (100, 200)), (0, 200), None, 100),
    # The same join wrapped at 150: the contact is inside row 0, the part 101..200 is cut by the row break.
    "inside a row": (1000, "linear", ((0, 100), (100, 200)), (0, 200), None, 150),
    # join(21..50,51..100) on a 100 bp circular record from display start 51: the contact is the display cut.
    "display cut": (100, "circular", ((20, 50), (50, 100)), (20, 100), 51, None),
    # join(1801..2000,1..200) from display start 1001 wrapped at 1000: the origin contact is the row break. One
    # part over the same display bases: 801..1200 drawn from base 1.
    "origin on a row break": (2000, "circular", ((1800, 2000), (0, 200)), (800, 1200), 1001, 1000),
}


def _cut_join(parts: tuple[tuple[int, int], ...], strand: int) -> CompoundLocation:
    """The join of ``parts`` written in the order its strand reads them."""
    return _join(*(parts if strand == 1 else tuple(reversed(parts))), strand=strand)


@pytest.mark.linear
@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("name", sorted(_CUT_CONTACTS))
def test_touching_parts_whose_contact_is_a_linear_cut_are_drawn_as_one_part_across_that_cut(name, strand):
    length, topology, parts, single, start, wrap = _CUT_CONTACTS[name]
    joined = _feature_record(length, _cut_join(parts, strand), topology)
    one_part = _feature_record(length, SimpleLocation(*single, strand=strand), topology)
    one_part_start = None if name == "origin on a row break" else start
    assert _linear_paths(joined, start, wrap) == _linear_paths(one_part, one_part_start, wrap)
    blocks = _linear_blocks(joined, start, wrap)
    assert blocks == _linear_blocks(one_part, one_part_start, wrap)
    # The arrowhead stays at the written 3' end only: the end of the last part on the plus strand, the start of the
    # first on the minus strand, at its display offset from the display start, in its wrap row.
    boundary = parts[-1][1] if strand == 1 else parts[0][0]
    offset = (boundary - (start or 1) + 1) % length or (length if strand == 1 else 0)
    row = (offset - (strand == 1)) // (wrap or length)
    local = offset - row * (wrap or length)
    assert [(block[0], block[2] if strand == 1 else block[1]) for block in blocks if block[5]] == [(row, local)]


@pytest.mark.linear
@pytest.mark.parametrize("strand", [1, -1])
def test_the_row_break_at_a_contact_leaves_the_two_rows_open_there(strand):
    # join(1..100,101..200) wrapped at 100: row 0 open at its right end, row 1 open at its left end.
    blocks = _linear_blocks(_feature_record(1000, _cut_join(((0, 100), (100, 200)), strand), "linear"), None, 100)
    assert sorted(block[:5] for block in blocks) == [(0, 0, 100, False, True), (1, 0, 100, True, False)]


@pytest.mark.linear
@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(("parts", "start", "wrap"), [
    # join(1..100,102..200) wrapped at 100: the parts leave base 101 between them, so they do not touch at the cut.
    (((0, 100), (101, 200)), None, 100),
    # join(1..90,92..200): base 91 between them inside row 0, the row break cuts the second part.
    (((0, 90), (91, 200)), None, 100),
    # join(21..49,51..100) from display start 51: base 50 between them at the display cut.
    (((20, 49), (50, 100)), 51, None),
])
def test_parts_that_do_not_touch_at_a_linear_cut_keep_their_closed_ends(parts, start, wrap, strand):
    length, topology = (1000, "linear") if start is None else (100, "circular")
    blocks = _linear_blocks(_feature_record(length, _cut_join(parts, strand), topology), start, wrap)
    # Every block end that is a part's own end is closed; only a part the cut itself goes through is open there.
    for row, low, high, open_low, open_high, _last in blocks:
        assert not open_low or low == 0
        assert not open_high or high == (wrap or length)
    assert sum(open_low or open_high for _row, _low, _high, open_low, open_high, _last in blocks) == (
        2 if parts == ((0, 90), (91, 200)) else 0
    )


@pytest.mark.linear
@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("start", [None, 1])
def test_a_join_over_the_origin_is_open_at_the_two_ends_of_the_linear_axis(strand, start):
    # join(1801..2000,1..200) on a 2,000 bp circular record drawn Linear from base 1: the axis cuts the circle at
    # the origin, where the parts meet, so they are open there, as a part across the display cut is from display
    # start 1901; the arrowhead stays at base 200 (base 1801 on the minus strand).
    blocks = _linear_blocks(_feature_record(2000, _cut_join(((1800, 2000), (0, 200)), strand), "circular"), start, None)
    assert sorted(blocks) == [(0, 0, 200, True, False, strand == 1), (0, 1800, 2000, False, True, strand == -1)]
    one_part = _linear_blocks(_feature_record(2000, SimpleLocation(1900, 2000, strand=strand), "circular"), 1951, None)
    assert sorted(block[3:5] for block in one_part) == [(False, True), (True, False)]


def _feature_and_underlay(record: SeqRecord, mode: str, start: int | None, wrap: int | None, monkeypatch):
    """``record``'s one feature (a repeat_region, drawn as an underlay) as the ``mode`` drawing from display start
    ``start`` (wrapped at ``wrap`` bp in Linear) builds it, the underlay it resolves for it
    (``merge_feature_underlays``), and the length of the circle it is drawn on (None in Linear). Mode "one circle"
    draws ``record`` and a 2,000 bp record on one circle."""
    import gbdraw.diagrams.circular.assemble as circular_assemble
    import gbdraw.diagrams.linear.assemble as linear_assemble

    module = linear_assemble if mode == "linear" else circular_assemble
    merge = module.merge_feature_underlays
    captured = []

    def capture(bundle, features_by_record, records, **kwargs):
        result = merge(bundle, features_by_record, records, **kwargs)
        captured.append((features_by_record, kwargs["record_transforms"], result))
        return result

    monkeypatch.setattr(module, "merge_feature_underlays", capture)
    for feature in record.features:
        feature.type = "repeat_region"
    if mode == "one circle":
        _one_circle_drawing(record, start)
    else:
        plan = _plan(InMemoryRecordSource(record), start) if mode == "circular" else _linear_plan(record, start, wrap)
        plan.build()
    features_by_record, transforms, (bundle, set_id) = captured[-1]
    feature = features_by_record[0][0]
    underlay = next(
        annotation for annotation in bundle.annotations
        if annotation.set_id == set_id and annotation.record_index == 0
    )
    place = transforms[0].circle if transforms[0] is not None else None
    circle = None if mode == "linear" else (len(record.seq) if place is None else place.length)
    return feature, underlay, circle


def _open_blocks(record: SeqRecord, mode: str, start: int | None, wrap: int | None, monkeypatch):
    """The blocks the feature draws and the parts its underlay draws (``mark_parts``), each as (row, start, length,
    open at the start, open at the end) on the display axis, sorted."""
    from gbdraw.annotations.models import mark_parts
    from gbdraw.features.objects import feature_runs, run_location

    feature, underlay, circle = _feature_and_underlay(record, mode, start, wrap, monkeypatch)
    length = circle or len(record.seq)
    blocks = []
    for run in feature_runs(feature, circle):
        part = run_location(run, circle)
        if part.kind == "block":
            span = (int(part.end) - int(part.start)) % length or length if circle else int(part.end) - int(part.start)
            blocks.append((run[0].row, int(part.start) % length, span, part.open_start, part.open_end))
    parts = [
        (part.row, part.start % length, part.end - part.start, not part.capped_start, not part.capped_end)
        for part in mark_parts(underlay, join_origin=mode != "linear")
    ]
    return sorted(blocks), sorted(parts)


_ORIGIN_JOIN = (2000, "circular", ((1800, 2000), (0, 200)))


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(("mode", "length", "topology", "parts", "start", "wrap"), [
    *(
        pytest.param("linear", length, topology, parts, start, wrap, id=f"linear {name}")
        for name, (length, topology, parts, _single, start, wrap) in sorted(_CUT_CONTACTS.items())
    ),
    pytest.param("circular", 100, "circular", ((20, 50), (50, 100)), 51, None, id="circular display cut"),
    *(
        pytest.param(mode, *_ORIGIN_JOIN, start, None, id=f"{mode} origin join start {start}")
        for mode in ("circular", "linear") for start in (None, 1, 1001)
    ),
    # OV-4142: on a circle shared with other records the record's arc is cut at its display start (its origin from
    # the whole view); a join whose parts touch there is open at the cut, as its underlay is.
    pytest.param("one circle", *_ORIGIN_JOIN, None, None, id="one circle origin join whole view"),
    pytest.param("one circle", 3000, "circular", ((200, 500), (500, 800)), 501, None, id="one circle arc cut start 501"),
])
def test_an_underlay_is_open_where_its_feature_is(mode, length, topology, parts, start, wrap, strand, monkeypatch):
    # The underlay shades the region its feature covers; where the feature goes on past a cut of the drawing (a
    # row break, the display cut, the origin at the ends of a Linear axis) both are open there, by the one rule
    # (``going_on_ends``), and where the drawing joins the parts both draw one piece.
    record = _feature_record(length, _cut_join(parts, strand), topology)
    blocks, underlay = _open_blocks(record, mode, start, wrap, monkeypatch)
    assert underlay == blocks


def _one_circle_feature_paths(record: SeqRecord, start: int | None) -> dict[str, list[tuple[str, str | None, str | None]]]:
    """The paths ``_one_circle_drawing`` draws for each feature, by feature id: (the path's id after the feature
    id, its part of the feature, its path data), in drawing order."""
    svg = _one_circle_drawing(record, start)
    ids = {
        str(node.get("data-gbdraw-feature-id")) for node in svg.iter(f"{_SVG}path")
        if node.get("data-gbdraw-feature-id")
    }
    return {
        feature_id: [
            (str(node.get("id"))[len(feature_id):], node.get("data-gbdraw-feature-part"), node.get("d"))
            for node in svg.iter(f"{_SVG}path") if str(node.get("id", "")).startswith(feature_id)
        ]
        for feature_id in ids
    }


# OV-4142: at the cut of a record's arc on a circle it shares with other records (its display start; its origin
# from the whole view) touching parts were drawn closed at the cut, where one part across the same cut is open.
# Each case: (the join, its display start, one part drawn over the same display bases, that part's display start).
_ARC_CUT_CONTACTS = {
    # join(201..500,501..800) from display start 501 and 201..800 from the same start: the contact is the cut.
    "display start": (((200, 500), (500, 800)), 501, (200, 800), 501),
    # join(2801..3000,1..200) in the whole view: the origin contact is the cut. One part over the same display
    # bases: 101..500 from display start 301.
    "origin": (((2800, 3000), (0, 200)), None, (100, 500), 301),
}


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("name", sorted(_ARC_CUT_CONTACTS))
def test_touching_parts_whose_contact_is_the_arc_cut_of_a_record_on_a_shared_circle_draw_as_one_part_across_it(
    name, strand
):
    parts, start, single, single_start = _ARC_CUT_CONTACTS[name]
    joined = _feature_record(_LENGTH, _cut_join(parts, strand), "circular")
    one_part = _feature_record(_LENGTH, SimpleLocation(*single, strand=strand), "circular")
    # The paths of "f" (the 2,000 bp record's feature has the same id in both drawings).
    joined_paths, one_part_paths = _one_circle_feature_paths(joined, start), _one_circle_feature_paths(one_part, single_start)
    (joined_id,) = set(joined_paths) - set(one_part_paths)
    (one_part_id,) = set(one_part_paths) - set(joined_paths)
    assert joined_paths[joined_id] == one_part_paths[one_part_id]

    def blocks(record: SeqRecord, display_start: int | None):
        feature = _on_a_shared_circle(record, display_start)["f"]
        return sorted(
            (int(part["coord_start"]), int(part["coord_end"]), part["open_start"], part["open_end"], is_last)
            for part, is_last in circular_feature_parts(feature, 5200) if part["coord_type"] == "block"
        )

    drawn = blocks(joined, start)
    assert drawn == blocks(one_part, single_start)
    # Open at the cut (the two ends of the record's arc, [100, 3100) on the 5,200 bp circle), closed at the
    # feature's own ends, the arrowhead at its written 3' end.
    assert [(block[0], block[1], block[2], block[3]) for block in drawn] == [
        (100, 100 + parts[1][1] - parts[1][0], True, False),
        (3100 - (parts[0][1] - parts[0][0]), 3100, False, True),
    ]
    assert [block[:2] for block in drawn if block[4]] == [drawn[0][:2] if strand == 1 else drawn[1][:2]]


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize(("parts", "start"), [
    # join(201..500,502..800) from display start 501: base 501 lies between the parts at the cut.
    (((200, 500), (501, 800)), 501),
    # join(201..450,551..800) from display start 501: the cut falls in the gap between the parts.
    (((200, 450), (550, 800)), 501),
    # join(2801..2999,1..200) in the whole view: base 3000 lies between the parts at the origin.
    (((2800, 2999), (0, 200)), None),
])
def test_parts_that_do_not_touch_at_the_arc_cut_of_a_record_on_a_shared_circle_keep_their_closed_ends(parts, start, strand):
    feature = _on_a_shared_circle(_feature_record(_LENGTH, _cut_join(parts, strand), "circular"), start)["f"]
    assert not feature.part_contacts
    assert _open_ends(feature, 5200) == []


def _record_axes(record: SeqRecord, start: int | None, *, one_circle: bool) -> dict[str, dict]:
    """The drawn axis of each record (by record ID) in the track-slot geometry of ``record`` drawn on its own circle,
    or on one circle with a 2,000 bp record (``one_circle``), from display start ``start``."""
    other = SeqRecord(Seq(_SEQUENCE[:2000]), id="other", name="other", annotations={
        "topology": "circular", "molecule_type": "DNA",
    })
    drawing = plan_request(CircularDiagramRequest(
        records=(
            RecordInput(InMemoryRecordSource(record), display=RecordDisplayOptions(start_coordinate=start)),
            *((RecordInput(InMemoryRecordSource(other)),) if one_circle else ()),
        ),
        options=CircularDiagramOptions(config=apply_config_overrides(None, {"labels.circular.scope": "none"})),
        layout=CircularMultiRecordOptions(record_layout="one_circle") if one_circle else None,
    )).build()
    return {entry["recordId"]: entry["axis"] for entry in drawing._gbdraw_track_slot_geometry["records"]}


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("written", ["in order", "over the origin"])
@pytest.mark.parametrize(("start", "one_circle"), [(None, False), (1001, False), (1001, True)])
def test_the_record_axis_gives_the_middle_of_a_join_its_drawing_draws_as_one_block_over_the_origin(
    strand, written, start, one_circle
):
    # OV-3865, OV-4230: the Web orders a range selection by the middle of each feature's drawing. It read the written
    # parts, so join(1..300,2701..3000) on 3,000 bp, one block over the origin, measured from base 1501. The axis
    # carries where the factory's drawing draws it: the block 2701..300, its middle base 1 (display 2,000 from 1,001).
    parts = ((0, 300), (2700, 3000)) if written == "in order" else ((2700, 3000), (0, 300))
    record = _record(("ends", _join(*parts, strand=strand)), _MID)
    axis = _record_axes(record, start, one_circle=one_circle)["rec"]
    joined = next(feature for feature in record.features if feature.qualifiers["locus_tag"] == ["ends"])
    assert axis["drawnMiddles"] == {compute_source_feature_hash(joined, record): 0 if start is None else 2000}


def test_a_record_axis_on_a_shared_circle_without_a_display_start_gives_a_join_drawn_as_written_its_line_middle():
    # The record's ends lie next to the gaps to the other record: its origin is no point of the drawing, the join is
    # drawn as written, its line along the record's arc, so its middle is that of the record.
    record = _record(_IN_ORDER, _MID)
    axes = _record_axes(record, None, one_circle=True)
    joined = next(feature for feature in record.features if feature.qualifiers["locus_tag"] == ["ends"])
    assert axes["rec"]["drawnMiddles"] == {compute_source_feature_hash(joined, record): 1500}
    assert "drawnMiddles" not in axes["other"]


def _placed_intervals(feature, total_length: int) -> list[tuple[float, float]]:
    """The intervals label placement keeps clear of (``feature_block_intervals``, without the block)."""
    return [(start, end) for _block, start, end in feature_block_intervals(feature, total_length)]


@pytest.mark.parametrize(("parts", "length", "strand", "start", "intervals"), [
    (((0, 300), (2700, 3000)), _LENGTH, 1, 1001, [(1700.0, 2300.0)]),
    (((0, 300), (2700, 3000)), _LENGTH, -1, 1001, [(1700.0, 2300.0)]),
    (((50, 100), (0, 50)), 100, 1, 26, [(25.0, 100.0), (0.0, 25.0)]),
    (((0, 50), (50, 100)), 100, -1, 26, [(25.0, 100.0), (0.0, 25.0)]),
])
def test_label_placement_avoids_the_intervals_a_join_over_the_origin_is_drawn_over_from_a_display_start(
    parts, length, strand, start, intervals,
):
    # The parts of a join over the origin are drawn as one block (OV-3866). From display start 1001 label placement
    # read them as their two display pieces meeting at the record's origin (offset 2000), split where the drawing has
    # no edge; the block covers 1700..2300 in one interval. From display start 26 the block round the whole circle is
    # drawn in two pieces, split at the display's ends (offset 0), and placement reads the same two intervals.
    feature = _features(_whole_record(length, *parts, strand=strand), "circular", start)["whole"]
    assert feature.part_contacts == {0}
    assert sorted(_placed_intervals(feature, length)) == sorted(intervals)


def test_a_label_round_the_whole_circle_slides_off_its_arrowhead_inside_its_block():
    # The embed decision read the reach of a block round the whole circle (``block_bp`` ending a circle's length
    # after it starts) as 0 bp, so a label whose centred glyphs crossed the arrowhead could not slide and went
    # outside; the block reaches the whole circle (``span_over_origin``).
    def outline(position_bp: float) -> tuple[float, float]:
        # The arrowhead narrows the outline over the last 200 bp of the block 500..1500 of a 1,000 bp circle.
        return (99.5, 100.5) if 300.0 <= position_bp % 1000.0 < 500.0 else (0.0, 1000.0)

    middle = _embedded_middle(700, 0.0, (500, 1500), 1000, outline)
    assert middle is not None and -100.0 <= middle < -50.0
