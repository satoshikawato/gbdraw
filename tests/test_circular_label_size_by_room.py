"""The Auto size of Circular feature labels follows the room (Product Contract, ROOM-14).

When no surface sets the label size, the labels of a record of 75 kb or more are drawn at the short records' 14 px
where they have room: the capacity ratio of each side is at most ``LARGER_LABEL_ROOM_RATIO``; the labels, as one brief
search places them, have no overlap, no crossing and none on the centre text; as the normal search of a drawn figure
then places them, they have none of these either, no label that its leader collision repair took out of its column,
no leader through a label's name (its own included), the order of their features and no inner label past the inner
edge of the features or on a scale number at the angles its text spans; and the figure ends without a label warning. Otherwise they are drawn as with a set 8 px. A set size, the tracks and the region labels do not follow
the room, and neither do the labels of a figure with a requested width or height, which are drawn at 8 px.
"""

from __future__ import annotations

import json
import math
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
from gbdraw.diagrams.circular import assemble as circular_assemble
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
    ("starts", "room"),
    [([GENOME_BP // 3 + 400 * index for index in range(40)], False), (_spread(80), False), (_spread(9), True)],
    ids=["40-neighbours", "80-spread", "9-spread"],
)
def test_only_labels_with_room_reach_the_long_searches_at_14_px(
    starts: list[int], room: bool, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A dense map took up to 16 times as long as at 8 px while the repair worked on 14 px labels that were then thrown
    away. One brief search first answers whether the labels have room at 14 px: only labels with room are placed there
    as a drawn figure places them, by the full search and the repair, and the packer never sees labels of 14 px."""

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
    assert _drawn_sizes(_genome(starts)) == {14.0 if room else 8.0}
    assert {name for name, size in sizes if size == 14.0} == ({"repair_circular_labels"} if room else set())


_INPUTS = Path(__file__).parent / "test_inputs"


def _drawn_neighbours(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    gbk: str,
    names: str,
    options: Sequence[str] = ("--labels", "both", "--qualifier_priority", "CDS=gene"),
) -> tuple[list[CircularLabel], int]:
    """The external labels ``gbdraw circular`` draws with ``options`` (both sides, gene names) for a whitelist of
    neighbouring genes, into ``neighbours.svg``, and the record length."""

    drawn: list[list[CircularLabel]] = []
    original = circular_assemble.add_labels_group_on_canvas

    def capture(canvas: Any, *args: Any, **kwargs: Any) -> Any:
        if kwargs.get("phase") == "leaders":
            drawn.append([label for label in kwargs["precalculated_labels"] if not label.get("is_embedded")])
        return original(canvas, *args, **kwargs)

    monkeypatch.setattr(circular_assemble, "add_labels_group_on_canvas", capture)
    whitelist = tmp_path / "names.tsv"
    whitelist.write_text(f"CDS\tgene\t^({names})$\n", encoding="utf-8")
    _cli(tmp_path, "neighbours", "--gbk", str(_INPUTS / gbk), "--label_whitelist", str(whitelist), *options)
    return drawn[-1], len(SeqIO.read(str(_INPUTS / gbk), "genbank").seq)


def _sizes_of(labels: Sequence[CircularLabel]) -> set[float]:
    return {float(label["font_size"]) for label in labels}


def _leaders_inside_names(labels: Sequence[CircularLabel], total_length: int) -> list[tuple[str, str]]:
    """(leader of, name) for each leader more than 3 px inside another label's name."""

    through = []
    for own in labels:
        leader = circular_placement.circular_label_shape(own, total_length).leader
        for other in labels:
            min_x, min_y, max_x, max_y = circular_placement._label_bbox_rect(other, total_length, 0.0)
            inside = (min_x + 3.0, min_y + 3.0, max_x - 3.0, max_y - 3.0)
            if other is not own and circular_placement._segments_through_rect_interior(zip(leader, leader[1:]), inside):
                through.append((own["label_text"], other["label_text"]))
    return through


def test_a_14_px_leader_runs_through_no_other_name(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """The brief search only says whether the labels have room; the normal search places them. As the brief search
    placed them, the leader of prs ran through the name prmC and that of prmC through glyA. Counted: a leader more
    than 3 px inside another name."""

    labels, total_length = _drawn_neighbours(
        monkeypatch, tmp_path, "AP027078.gb", "nusG|rpmG1|cysS|lgt|secA|upp|glyA|prmC|prs|pyrG"
    )
    assert _sizes_of(labels) == {14.0}
    assert _leaders_inside_names(labels, total_length) == []


def test_labels_whose_14_px_leaders_run_through_names_are_drawn_at_8_px(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """70 names on both sides of S. aureus: at 14 px the normal search leaves the leaders of rnjB and recA through
    ribF and pgsA (no overlap, no crossing), so the figure is drawn at 8 px."""

    names = (
        "mhqD|rpmH|codY|narJ|rplI|rpsF|mnhB2|prfA|pfkB|lrgA|gltB|metC|nsaR|ftsL|ausB|greA|tscA|parE|hprK|pflA|fusA|thiD"
        "|sapep|mnmG|gpG|essA|sbnE|asp2|sroA|ribF|ftsZ|scpB|ptsG|rnjB|nrdG|gatA|pnpS|bioD|rpsC|pcrA|seu|mepR|yqeK|dhaK"
        "|arlR|recA|thrB|infB|hssS|trpD|gmk|hssR|sufU|fabI|adcA|secA|mvaD|sbnB|pheS|rplM|rnmV|ldmS|cntC|rpmD|czrB|truA"
        "|murC|mraZ|pgsA|trpA"
    )
    labels, total_length = _drawn_neighbours(monkeypatch, tmp_path, "NC_002745.gb", names)
    assert _sizes_of(labels) == {8.0}
    assert _leaders_inside_names(labels, total_length) == []


def _leaders_through_own_names(labels: Sequence[CircularLabel], total_length: int) -> list[str]:
    """The labels whose leader reaches the half of their own name away from where it ends (under or through the
    letters); a cut of the corner where it meets the name does not count."""

    through = []
    for label in labels:
        leader = circular_placement.circular_label_shape(label, total_length).leader
        if label.get("oriented_corners") or not leader:
            continue
        min_x, min_y, max_x, max_y = circular_placement._label_bbox_rect(label, total_length, 0.0)
        (end_x, end_y), mid_x, mid_y = leader[-1], (min_x + max_x) / 2, (min_y + max_y) / 2
        if abs(end_x - mid_x) * (max_y - min_y) >= abs(end_y - mid_y) * (max_x - min_x):
            far = (min_x, min_y, mid_x, max_y) if end_x > mid_x else (mid_x, min_y, max_x, max_y)
        else:
            far = (min_x, min_y, max_x, mid_y) if end_y > mid_y else (min_x, mid_y, max_x, max_y)
        if circular_placement._segments_through_rect_interior(zip(leader, leader[1:]), far):
            through.append(label["label_text"])
    return through


def test_a_14_px_leader_through_its_own_name_is_drawn_at_8_px(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Tobacco, both sides: at 14 px the normal search put rpl14 across the vertical axis from its gene, and its
    leader ran under its whole name to the far end (review 4, N3). A leader through its own name counts as through
    any other, so the figure is drawn at 8 px."""

    labels, total_length = _drawn_neighbours(
        monkeypatch, tmp_path, "NC_001879.gbk",
        "rps8|rpl14|rpl16|rps3|rpl22|rps19|rpl2|rpl23|ycf2|ndhB|rps7|ndhF|rpl32|ccsA|ndhD|psaC|ndhE",
    )
    assert _leaders_through_own_names(labels, total_length) == []
    assert _sizes_of(labels) == {8.0}


@pytest.mark.parametrize(
    ("gbk", "names", "options"),
    [
        (
            "MG1655.gbk",
            "ymfA|potD|potC|potB|potA|pepT|roxA|phoQ|phoP|purB|hflD|mnmA|nudJ|rluE",
            ("--labels", "out"),
        ),
        (
            "AP027132.gb",
            "argS|atpA|atpD|atpG|atpH|cas1|copA|deoD|dinP|dnaC|eno|fbaA|ffh|glcK|glpK|glpO|gltX|lacA|lacB|ligA|lysS|nadE"
            "|rpmE|rpsP|rpsR|secA|smpB|ssb|treA|ychF",
            ("--labels", "both", "--track_type", "spreadout"),
        ),
    ],
    ids=["outer", "both-sides"],
)
def test_a_14_px_label_the_leader_repair_takes_out_of_its_column_is_drawn_at_8_px(
    gbk: str, names: str, options: tuple[str, ...], monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """At 14 px the leader collision repair took a label out of its column, so the figure is the one a set 8 px
    draws. E. coli, outer product names: the repair swung the last label of a column 39 degrees away from it, with a
    443 px leader (review 4, N1). AP027132, product names on both sides: the repair moved "NH(3)-dependent NAD(+)
    synthetase" 153 px, 3.3 to 22.6 px from its neighbour on its own side (a line is 15.6 px); its neighbour in the
    arc order stands on the other side (review 5, F1)."""

    for arm in ("auto", "set-8"):
        (tmp_path / arm).mkdir()
    labels, _ = _drawn_neighbours(monkeypatch, tmp_path / "auto", gbk, names, options)
    assert _sizes_of(labels) == {8.0}
    _drawn_neighbours(monkeypatch, tmp_path / "set-8", gbk, names, (*options, "--label_font_size", "8"))
    auto, set_8 = ((tmp_path / arm / "neighbours.svg").read_bytes() for arm in ("auto", "set-8"))
    assert auto == set_8


def test_14_px_labels_keep_the_order_of_their_genes(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """As the brief search placed them, sfaA stood beyond amaP (CIR-ANGLE-ORDER)."""

    labels, total_length = _drawn_neighbours(
        monkeypatch, tmp_path, "NC_002745.gb", "rocF|lmrS|sepA|sdrM|trhA|sfaC|sfaB|sfaA|sfaD|amaP"
    )
    assert _sizes_of(labels) == {14.0}

    def clockwise(label: CircularLabel) -> float:
        return (math.degrees(math.atan2(float(label["start_y"]), float(label["start_x"]))) + 90.0) % 360.0

    for inner in (False, True):
        side = [label for label in labels if bool(label.get("is_inner")) == inner]
        genes = [label["label_text"] for label in sorted(side, key=lambda label: float(label["middle"]))]
        drawn = [label["label_text"] for label in sorted(side, key=clockwise)]
        assert any(drawn[at:] + drawn[:at] == genes for at in range(len(drawn))), drawn
    # The owner the 14 px placement is judged by reads the same order, and a swap of two neighbours breaks it.
    assert circular_placement.labels_keep_feature_order(labels, total_length)
    first, second = sorted(labels, key=lambda label: float(label["middle"]))[:2]
    swapped = [dict(label) for label in labels]
    for label in swapped:
        if label["label_text"] in (first["label_text"], second["label_text"]):
            other = second if label["label_text"] == first["label_text"] else first
            label["start_x"], label["start_y"] = other["start_x"], other["start_y"]
    assert not circular_placement.labels_keep_feature_order(swapped, total_length)  # type: ignore[arg-type]


def test_a_14_px_placement_out_of_feature_order_is_drawn_at_8_px(monkeypatch: pytest.MonkeyPatch) -> None:
    judged: list[float] = []

    def out_of_order(labels: Sequence[CircularLabel], total_length: int) -> bool:
        judged.append(float(labels[0]["font_size"]))
        return False

    monkeypatch.setattr(circular_assemble, "labels_keep_feature_order", out_of_order)
    assert _drawn_sizes(_genome(_spread(9))) == {8.0}
    assert judged == [14.0]


def test_a_14_px_inner_name_over_the_features_on_the_far_side_is_drawn_at_8_px(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Tobacco, six product names on both sides: at 14 px the inner name "ATP-dependent Clp protease proteolytic subunit"
    grows toward the far side of the circle and covers the features there, 31.6 px past their inner edge (review 6,
    S1). An inner label past the inner edge of the features at the angles its text spans has no room, so the figure
    is the one a set 8 px draws."""

    _assert_drawn_as_a_set_8_px(monkeypatch, tmp_path, "NC_001879.gbk", "psaJ|rpl33|rps18|rpl20|clpP|psbB")


def test_a_14_px_inner_name_on_a_scale_number_is_drawn_at_8_px(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """E. coli, eight product names on both sides: at 14 px the inner name "DUF485 domain-containing inner membrane
    protein YjcH" runs over the scale number "0.5 Mbp"; dev's 8 px figure keeps it short of the number (review 6,
    S1). An inner label on a scale number has no room, as the letters of the numbers are drawn."""

    _assert_drawn_as_a_set_8_px(monkeypatch, tmp_path, "MG1655.gbk", "actP|yjcH|acs|ytcB|nrfA|nrfB|nrfC|nrfD")


def test_a_14_px_inner_name_across_the_circle_where_no_feature_is_drawn_is_drawn_at_8_px(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """S. aureus NCTC 8325 with only the named genes drawn (review 7, S1): where no feature is drawn, nothing but the
    axis circle stands for the ring, and at 14 px the inner name "imidazole glycerol phosphate synthase subunit HisH"
    crosses it and ends 51 px outside the map; dev's 8 px stays inside. An inner label past the axis circle, at any
    angle, has no room."""

    names = (
        "asnC|cbiO|era|hemH|hisH|miaA|murB|pgi|pheS|pheT|prfC|pyrG|recA|rnhB|rplB|rplE|rplP|rplT|rpsU|ruvB|sdhA|sdhB"
        "|secE|thrS|trpA|trpD|uvrC"
    )
    visibility = tmp_path / "visibility.tsv"
    visibility.write_text(f"*\tCDS\tgene\t^({names})$\tshow\n*\tCDS\tproduct\t.*\toff\n", encoding="utf-8")
    _assert_drawn_as_a_set_8_px(
        monkeypatch, tmp_path, "NC_007795.gb", names,
        ("--track_type", "middle", "-k", "CDS", "--feature_visibility_table", str(visibility)),
    )


def _assert_drawn_as_a_set_8_px(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, gbk: str, names: str, options: Sequence[str] = ()
) -> None:
    """The figure of product names on both sides is drawn at 8 px, with the bytes a set 8 px draws."""

    for arm in ("auto", "set-8"):
        (tmp_path / arm).mkdir()
    labels, _ = _drawn_neighbours(monkeypatch, tmp_path / "auto", gbk, names, ("--labels", "both", *options))
    assert _sizes_of(labels) == {8.0}
    _drawn_neighbours(
        monkeypatch, tmp_path / "set-8", gbk, names, ("--labels", "both", *options, "--label_font_size", "8")
    )
    auto, set_8 = ((tmp_path / arm / "neighbours.svg").read_bytes() for arm in ("auto", "set-8"))
    assert auto == set_8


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


def test_records_after_one_without_room_do_not_try_14_px(monkeypatch: pytest.MonkeyPatch) -> None:
    """One size per canvas: once a record has no room at 14 px, the records after it are placed at 8 px at once."""

    tried: list[str] = []
    with_room = circular_assemble._larger_labels_with_room

    def watched(state: Any, *args: Any, **kwargs: Any) -> Any:
        tried.append(state.record_id)
        return with_room(state, *args, **kwargs)

    monkeypatch.setattr(circular_assemble, "_larger_labels_with_room", watched)
    few, crowded = _genome(_spread(9), record_id="few"), _genome(_spread(140), record_id="crowded")
    assert _multi([crowded, few], "grid") == ({8.0}, [8.0, 8.0])
    assert tried == ["crowded"]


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
