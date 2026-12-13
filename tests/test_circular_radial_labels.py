from __future__ import annotations

import math
import re
from copy import deepcopy
from pathlib import Path

import pytest

import gbdraw.labels.circular as circular_labels_module
from gbdraw.api.config import apply_config_overrides, load_default_config
from gbdraw.circular import _get_args, run_circular_from_namespace
from gbdraw.exceptions import ValidationError
from gbdraw.labels.circular_leaders import RADIAL_CLEARANCE_PX, leader_polyline, slant_room_px
from gbdraw.labels.circular_radial import place_radial_labels, radial_text_orientation
from gbdraw.labels.circular_types import CircularLabel


def _label(
    index: int, angle_deg: float, *, inner: bool = False, width: float = 80.0, lane: tuple[float, float] = (290.0, 350.0)
) -> dict:
    """A label of a feature on ``lane`` (inner and outer radius) of the feature band from 290 to 350 px."""

    middle = (angle_deg % 360.0) / 360.0 * 10_000.0
    radius = 380.0 if not inner else 270.0
    return {
        "stable_id": f"feature-{index}",
        "input_order": index,
        "label_text": f"label {index}",
        "middle": middle,
        "preferred_middle": middle,
        "width_px": width,
        "height_px": 12.0,
        "middle_x": radius,
        "middle_y": 0.0,
        "feature_anchor_x": 340.0 if not inner else 300.0,
        "feature_anchor_y": 0.0,
        "feature_inner_radius_px": lane[0],
        "feature_center_radius_px": 0.5 * (lane[0] + lane[1]),
        "feature_outer_radius_px": lane[1],
        "band_inner_radius_px": 290.0,
        "band_outer_radius_px": 350.0,
        "is_inner": inner,
    }


@pytest.mark.parametrize("angle", [0.0, 90.0, 180.0, 270.0, 359.999999])
@pytest.mark.parametrize("inner", [False, True])
def test_radial_orientation_is_readable_and_stable(angle: float, inner: bool) -> None:
    rotation, anchor, baseline = radial_text_orientation(angle, is_inner=inner)
    assert -90.0 <= rotation <= 90.0
    assert anchor in {"start", "end"}
    assert baseline == "middle"


def test_radial_dense_seam_cluster_is_collision_free_and_deterministic() -> None:
    labels = [_label(index, angle) for index, angle in enumerate((358.0, 359.0, 0.0, 0.0, 1.0, 2.0))]
    first = place_radial_labels(
        labels,
        (),
        total_length=10_000,
        spacing_px=3.0,
        outer_reserved_radius_px=360.0,
    )
    second = place_radial_labels(
        deepcopy(labels),
        (),
        total_length=10_000,
        spacing_px=3.0,
        outer_reserved_radius_px=360.0,
    )

    assert first.collision_free
    assert len(first.labels) == len(labels)
    assert [label["placed_angle_deg"] for label in first.labels] == [
        label["placed_angle_deg"] for label in second.labels
    ]
    assert all(label["placement"] == "radial" for label in first.labels)
    assert all(len(label["oriented_corners"]) == 4 for label in first.labels)


def _label_on_feature(index: int, angle_deg: float, *, inner: bool, lane: tuple[float, float] | None = None) -> dict:
    """A label whose leader starts on its own feature, at the feature's angle (no shared anchor): on ``lane``'s centre,
    or on the whole band."""

    label = _label(index, angle_deg, inner=inner, lane=lane or (290.0, 350.0))
    direction = math.radians(angle_deg) - 0.5 * math.pi
    anchor_radius, elbow_radius = (300.0, 280.0) if inner else (340.0, 380.0)
    if lane is not None:
        anchor_radius = label["feature_center_radius_px"]
    label["feature_anchor_x"] = anchor_radius * math.cos(direction)
    label["feature_anchor_y"] = anchor_radius * math.sin(direction)
    label["middle_x"] = elbow_radius * math.cos(direction)
    label["middle_y"] = elbow_radius * math.sin(direction)
    return label


@pytest.mark.parametrize("narrow_lane", [False, True], ids=["band", "narrow-lane"])
@pytest.mark.parametrize("inner", [False, True])
def test_radial_crowded_cluster_spreads_to_both_sides_of_its_features(inner: bool, narrow_lane: bool) -> None:
    """A cluster too crowded for its features' angles spreads around them, not one way only (OV-3648).

    Clockwise packing alone keeps the first label on its feature and pushes every other one clockwise, which slants
    the leaders of the whole cluster; whether it ran alone used to depend on whether its leaders crossed, so a small
    change of leader ends turned a cluster by several degrees.

    A leader slants only outside the feature band, over half its lane (OV-3841). On a narrow lane (8 px of a 60 px
    band, on the label's side) that slant is too short for the cluster's spread and its leaders cross: the inner side
    moves its text away from the band, which lengthens every slant, and does not ask the canvas to grow. An outer
    leader leaves the band at its feature's angle and slants only past the band's exit, over at least half its lane;
    the outer side never asks the canvas to grow, so that is not asserted for it.
    """

    angles = [90.0 + 0.25 * index for index in range(9)]
    lane = ((290.0, 298.0) if inner else (342.0, 350.0)) if narrow_lane else None
    labels = [_label_on_feature(index, angle, inner=inner, lane=lane) for index, angle in enumerate(angles)]
    result = place_radial_labels(
        () if inner else labels,
        labels if inner else (),
        total_length=10_000,
        spacing_px=3.0,
        outer_reserved_radius_px=360.0,
        inner_reserved_outer_radius_px=100.0,
    )
    assert result.collision_free
    if inner:
        assert result.required_radius_growth_px == 0.0
    else:
        for label in result.labels:
            _feature, bend, elbow, _contact = leader_polyline(label)
            exit_radius = label["band_outer_radius_px"] + RADIAL_CLEARANCE_PX
            assert math.hypot(*bend) == pytest.approx(exit_radius), label["stable_id"]
            assert math.hypot(*elbow) >= exit_radius + slant_room_px(label) - 1e-9, label["stable_id"]
    offsets = {
        label["stable_id"]: ((label["placed_angle_deg"] - label["preferred_angle_deg"] + 180.0) % 360.0) - 180.0
        for label in result.labels
    }
    spread = max(offsets.values()) - min(offsets.values())
    assert spread > 1.0, offsets  # the cluster had to spread
    assert min(offsets.values()) < -0.25 * spread and max(offsets.values()) > 0.25 * spread, offsets
    assert abs(sum(offsets.values()) / len(offsets)) < 0.1 * spread, offsets


def test_long_inner_label_reports_required_radius_growth_without_truncation() -> None:
    inner = _label(0, 45.0, inner=True, width=500.0)
    result = place_radial_labels(
        (),
        (inner,),
        total_length=10_000,
        spacing_px=3.0,
        inner_reserved_outer_radius_px=100.0,
    )
    assert result.required_radius_growth_px > 0.0
    assert result.labels[0]["label_text"] == inner["label_text"]
    assert result.labels[0]["width_px"] == 500.0


def test_mode_label_config_defaults_and_circular_placement_validation() -> None:
    old_config = load_default_config()
    old_config["labels"].pop("circular")
    old_config["labels"].pop("linear")
    labels = apply_config_overrides(old_config, None).labels
    assert (labels.circular.scope, labels.circular.placement) == ("none", "horizontal")
    assert (labels.linear.scope, labels.linear.placement, labels.linear.rotation) == (
        "none",
        "auto",
        0.0,
    )
    assert apply_config_overrides(
        None,
        {"labels.circular.placement": "radial"},
    ).labels.circular.placement == "radial"
    with pytest.raises(ValidationError, match="horizontal.*radial"):
        apply_config_overrides(
            None,
            {"labels.circular.placement": "diagonal"},
        )


def test_circular_cli_placement_default_and_radial_parse() -> None:
    input_path = Path(__file__).parent / "test_inputs" / "MjeNMV.gbk"
    base_args = ["--gbk", str(input_path)]
    assert _get_args(base_args).label_placement == "horizontal"
    assert _get_args([*base_args, "--label_placement", "radial"]).label_placement == "radial"


def test_radial_solver_keeps_500_labels_without_collisions_or_cutoffs() -> None:
    label_count = 500
    total_length = 100_000
    labels = []
    for index in range(label_count):
        angle_deg = 360.0 * index / label_count
        angle_rad = math.radians(angle_deg - 90.0)
        labels.append(
            {
                "stable_id": f"feature-{index}",
                "input_order": index,
                "label_text": f"label {index}",
                "middle": angle_deg / 360.0 * total_length,
                "preferred_middle": angle_deg / 360.0 * total_length,
                "width_px": 22.0,
                "height_px": 8.0,
                "middle_x": 360.0 * math.cos(angle_rad),
                "middle_y": 360.0 * math.sin(angle_rad),
                "feature_anchor_x": 340.0 * math.cos(angle_rad),
                "feature_anchor_y": 340.0 * math.sin(angle_rad),
                "feature_inner_radius_px": 330.0,
                "feature_center_radius_px": 340.0,
                "feature_outer_radius_px": 350.0,
                "band_inner_radius_px": 330.0,
                "band_outer_radius_px": 350.0,
                "is_inner": False,
            }
        )

    result = place_radial_labels(
        labels,
        (),
        total_length=total_length,
        spacing_px=2.0,
        outer_reserved_radius_px=360.0,
    )

    assert len(result.labels) == label_count
    assert result.collision_free


def test_candidate_extraction_runs_once_across_inner_radius_preflight(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    calls = 0
    original = circular_labels_module.build_circular_label_candidates

    def counted(*args, **kwargs):
        nonlocal calls
        calls += 1
        return original(*args, **kwargs)

    monkeypatch.setattr(circular_labels_module, "build_circular_label_candidates", counted)
    input_path = Path(__file__).parent / "test_inputs" / "MjeNMV.gbk"
    args = _get_args(
        [
            "--gbk",
            str(input_path),
            "--labels",
            "both",
            "--label_placement",
            "radial",
            "--label_rendering",
            "external_only",
            "--legend",
            "none",
            # The full name is drawn over the GC rows on one line (DF-D25), and the definition rows of its warning
            # draw the figure again; the abbreviation keeps this to the one drawing whose preflight is counted.
            "--species",
            "MjeNMV",
            "--format",
            "svg",
            "--output",
            str(tmp_path / "radial-candidate-cache"),
        ]
    )

    run_circular_from_namespace(args)

    assert calls == 1


def _rotated_tobacco_argv(tmp_path: Path, output: Path) -> list[str]:
    """Docs recipe H-CLI-14: the tobacco plastome drawn from bp 5500, one feature placed outward, radial labels."""

    repository = Path(__file__).parents[1]
    placements = tmp_path / "placements.tsv"
    placements.write_text(
        "record\tfeature_selector\tplacement\tlevel\nNC_001879.2\tprotein_id=NP_054479.1\toutward\t1\n",
        encoding="utf-8",
    )
    priority = tmp_path / "qualifier_priority.tsv"
    priority.write_text("CDS\tgene,old_locus_tag\n", encoding="utf-8")
    return [
        "--gbk", str(repository / "tests/test_inputs/NC_001879.gbk"),
        "-t", "builtin:plastid",
        "-k", "CDS,rRNA,tRNA,tmRNA,ncRNA,misc_RNA,rep_origin",
        "--track_type", "tuckin",
        "--display_start_coordinate", "5500",
        "--feature_placement_table", str(placements),
        "--feature_overlap_tolerance_bp", "1",
        "--resolve_overlaps",
        "--gc",
        "--no-skew",
        "--labels", "both",
        "--label_placement", "radial",
        "--outer_label_x_radius_offset", "0.9",
        "--outer_label_y_radius_offset", "0.9",
        "--inner_label_x_radius_offset", "0.975",
        "--inner_label_y_radius_offset", "0.975",
        "--qualifier_priority", str(priority),
        "--annotation_table", str(repository / "examples/nicotiana-tabacum-regions.tsv"),
        "--circular_track_slot", "features:features@side=overlay,lane_direction=split",
        "--circular_track_slot",
        "plastome_regions:annotations@set_id=plastome_regions,side=inside,r=0.65,w=20px,inner_gap_px=1,"
        "outer_gap_px=1,show_labels=true,padding_px=1,overflow=compress",
        "--circular_track_slot",
        "gc_content:dinucleotide_content@side=inside,r=0.56,w=0.08,nt=GC,legend_label=GC content",
        "--legend", "none",
        "--format", "svg",
        "--output", str(output),
    ]


# The ribosomal protein cluster under ycf2 in the rotated tobacco plastome (docs recipe H-CLI-14, OV-3648): rpoA,
# rps11, rpl36, rps8, rpl14, rpl16, rps3, rpl22, rps19, rpl2, rpl23 and tRNA-Ile, by feature id (the inverted-repeat
# copies of rpl2, rpl23, rps19 and tRNA-Ile carry other ids).
_TOBACCO_SOUTH_FEATURE_IDS = {
    "fab2c2b1d", "f46c497f8", "f7cae9638", "fbaf469e4", "ff70975fb", "f2126f55f",
    "f7371cc8d", "f33c446c4", "f3d0f7434", "f2c0d3c71", "f4e9aae7d", "fc77059df",
}


def test_rotated_tobacco_plastome_keeps_its_south_inner_labels_over_their_features(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """H-CLI-14's inner labels below ycf2 spread around their features (OV-3648).

    The recipe places one feature outward, so inner leaders start on each feature's drawn outline; that removed a
    leader crossing from the clockwise packing, and the packing alone then turned the whole cluster up to 12 degrees
    one way, slanting every leader. The cluster spreads to both sides of its features instead.
    """

    results = []
    original = circular_labels_module.place_radial_labels

    def captured(*args, **kwargs):
        result = original(*args, **kwargs)
        results.append(result)
        return result

    monkeypatch.setattr(circular_labels_module, "place_radial_labels", captured)
    args = _get_args(_rotated_tobacco_argv(tmp_path, tmp_path / "rotated_placed_chloroplast"))
    run_circular_from_namespace(args)

    cluster = [
        label for label in results[-1].labels
        if label["feature_id"] in _TOBACCO_SOUTH_FEATURE_IDS
    ]
    assert len(cluster) == len(_TOBACCO_SOUTH_FEATURE_IDS)
    offsets = [
        ((float(label["placed_angle_deg"]) - float(label["preferred_angle_deg"]) + 180.0) % 360.0) - 180.0
        for label in cluster
    ]
    # Before the fix: every offset 0 to +12 degrees, mean +5.6. Spread around the features: -6 to +6, mean 0.
    assert min(offsets) < -2.0 and max(offsets) < 8.0, offsets
    assert abs(sum(offsets) / len(offsets)) < 2.0, offsets


_LAMBDA_TWO_SLOTS = (
    "--circular_track_slot", "outer:features@side=outside,lane_direction=outside",
    "--circular_track_slot", "ticks:ticks",
    "--circular_track_slot", "features:features",
)


def _radial_figure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, gbk: str, *options: str
) -> tuple[str, tuple[CircularLabel, ...]]:
    """The SVG of a radial-label figure and the labels of its last radial placement (the one drawn)."""

    results = []
    original = circular_labels_module.place_radial_labels

    def captured(*args, **kwargs):
        result = original(*args, **kwargs)
        results.append(result)
        return result

    monkeypatch.setattr(circular_labels_module, "place_radial_labels", captured)
    output = tmp_path / "radial"
    args = _get_args(
        [
            "--gbk", str(Path(__file__).parent / "test_inputs" / gbk),
            "--labels", "both",
            "--label_placement", "radial",
            *options,
            "--format", "svg",
            "--output", str(output),
        ]
    )
    run_circular_from_namespace(args)
    return output.with_suffix(".svg").read_text(encoding="utf-8"), results[-1].labels


def _group_translation(svg: str, marker: str) -> list[str]:
    tag = re.search(rf"<g [^>]*{marker}[^>]*>", svg)
    assert tag is not None, marker
    return re.findall(r"translate\([^)]*\)", tag.group(0))


def _drawn_leaders(svg: str) -> dict[str, list[tuple[tuple[float, float], tuple[float, float]]]]:
    """The leader lines of the ``label_leaders`` group, by the feature id they are bound to."""

    body = svg.split('id="label_leaders"', 1)[1].split("</g>", 1)[0]
    leaders: dict[str, list[tuple[tuple[float, float], tuple[float, float]]]] = {}
    for match in re.finditer(r"<line ([^>]*)/>", body):
        attrs = dict(re.findall(r'([\w-]+)="([^"]*)"', match.group(1)))
        leaders.setdefault(attrs["data-label-feature-id"], []).append(
            ((float(attrs["x1"]), float(attrs["y1"])), (float(attrs["x2"]), float(attrs["y2"])))
        )
    return leaders


def _block_outlines(svg_text: str) -> list[list[tuple[float, float]]]:
    """The drawn feature blocks of a Circular SVG as polygons: its arcs (about the circle centre) in 0.25 degree steps."""

    outlines = []
    for element in re.findall(r'<path [^>]*data-gbdraw-feature-part="block"[^>]*/>', svg_text):
        tokens = re.findall(r"[MLAz]|-?[0-9.]+(?:e-?[0-9]+)?", re.search(r' d="([^"]+)"', element).group(1))
        points: list[tuple[float, float]] = []
        index = 0
        while index < len(tokens):
            command = tokens[index]
            if command in {"M", "L"}:
                points.append((float(tokens[index + 1]), float(tokens[index + 2])))
                index += 3
            elif command == "A":
                sweep = tokens[index + 5] == "1"
                end = (float(tokens[index + 6]), float(tokens[index + 7]))
                start_angle = math.atan2(points[-1][1], points[-1][0])
                turn = (math.atan2(end[1], end[0]) - start_angle) % (2 * math.pi)
                if not sweep:
                    turn -= 2 * math.pi
                radius = float(tokens[index + 1])
                steps = max(1, int(abs(math.degrees(turn)) / 0.25))
                points.extend(
                    (radius * math.cos(start_angle + turn * step / steps), radius * math.sin(start_angle + turn * step / steps))
                    for step in range(1, steps)
                )
                points.append(end)
                index += 8
            else:
                index += 1
        outlines.append(points)
    return outlines


def _inside(point: tuple[float, float], polygon: list[tuple[float, float]]) -> bool:
    x, y = point
    inside = False
    for (x1, y1), (x2, y2) in zip(polygon, polygon[1:] + polygon[:1]):
        if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1):
            inside = not inside
    return inside


def _lambda_two_slot_argv(font_size: str, output: Path) -> list[str]:
    return [
        "--gbk", str(Path(__file__).parents[1] / "tests/test_inputs/NC_001416.gb"),
        "--labels", "both",
        "--label_placement", "radial",
        "--label_font_size", font_size,
        *_LAMBDA_TWO_SLOTS,
        "--format", "svg",
        "--output", str(output),
    ]


LAMBDA_AAA_ATPASE = "f53e02f57"


def test_a_label_too_long_for_its_feature_stays_outside_in_the_two_slot_radial_figure(tmp_path: Path) -> None:
    """OV-3646 and OV-3649: in the Owner's lambda figure (two features slots, radial labels on both sides, 8.5 pt),
    "AAA family ATPase" is longer than its feature can hold, at any position along it: it stays outside."""

    output = tmp_path / "radial"
    run_circular_from_namespace(_get_args(_lambda_two_slot_argv("8.5", output)))

    svg_text = output.with_suffix(".svg").read_text(encoding="utf-8")
    texts = re.findall(
        rf'<text [^>]*data-label-feature-id="{LAMBDA_AAA_ATPASE}"[^>]*>(<textPath[^>]*>)?([^<]*)', svg_text
    )
    assert texts == [("", "AAA family ATPase")]


# Feature ids of the lambda genome (NC_001416.gb): orf-401 ("tail fiber protein", 19650..20855), the terminase
# large subunit (plus strand) and the integrase (minus strand).
LAMBDA_ORF401 = "f648a41c8"
LAMBDA_TERMINASE_LARGE = "fae3217df"
LAMBDA_INTEGRASE = "f1713d197"


def _lambda_two_slot_texts(tmp_path: Path, font_size: str) -> str:
    output = tmp_path / "radial"
    run_circular_from_namespace(_get_args(_lambda_two_slot_argv(font_size, output)))
    return output.with_suffix(".svg").read_text(encoding="utf-8")


def test_a_label_stays_outside_where_a_feature_drawn_over_its_own_covers_it(tmp_path: Path) -> None:
    """OV-4182: orf206b (complement(20147..20767)) lies in orf-401's lane and is drawn over it. Its letters fit
    orf-401's own outline, but there they crossed orf206b's outline; the uncovered ends of orf-401 cannot hold them,
    so the label stays outside, as on dev."""

    svg_text = _lambda_two_slot_texts(tmp_path, "8.5")
    texts = re.findall(rf'<text [^>]*data-label-feature-id="{LAMBDA_ORF401}"[^>]*>(<textPath[^>]*>)?([^<]*)', svg_text)

    assert texts == [("", "tail fiber protein")]


def test_each_embedded_label_is_drawn_once_by_the_slot_that_placed_it(tmp_path: Path) -> None:
    """OV-4181: with two features slots drawing the same features, every slot drew every embedded label, all on the
    lane the label was placed in, so each was drawn twice there. Outer labels name the outer slot's features and
    inner labels the inner slot's (``slots_label_lanes``): that slot alone draws the label."""

    import xml.etree.ElementTree as ET

    svg = "{http://www.w3.org/2000/svg}"
    root = ET.fromstring(_lambda_two_slot_texts(tmp_path, "8.5"))
    slots: dict[str, list[str]] = {}
    for group in root.iter(f"{svg}g"):
        if group.get("data-gbdraw-slot-renderer") != "features":
            continue
        for text in group.iter(f"{svg}text"):
            if text.find(f"{svg}textPath") is not None:
                slots.setdefault(str(text.get("data-label-feature-id")), []).append(str(group.get("data-gbdraw-slot-id")))

    assert slots[LAMBDA_TERMINASE_LARGE] == ["outer"]
    assert slots[LAMBDA_INTEGRASE] == ["features"]
    assert {feature_id: ids for feature_id, ids in slots.items() if len(ids) != 1} == {}


def test_label_placement_reads_feature_blocks_where_they_are_drawn(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """The intervals labels keep clear of lie where the blocks are drawn, also from a display start (OV-3861).

    ``feature_block_intervals`` read the record's location; the rotated tobacco plastome draws its blocks 5,500 bp
    on, so the clearance of labels looked at other blocks.
    """

    import gbdraw.diagrams.circular.assemble as assemble_module
    from gbdraw.layout.circular import feature_block_intervals
    from gbdraw.svg.circular_arcs import circle_point, position_angle

    captured = []
    original = assemble_module.prepare_label_list

    def capture(*args, **kwargs):
        captured.append(args[0])
        return original(*args, **kwargs)

    monkeypatch.setattr(assemble_module, "prepare_label_list", capture)
    output = tmp_path / "rotated"
    run_circular_from_namespace(_get_args(_rotated_tobacco_argv(tmp_path, output)))

    svg_text = output.with_suffix(".svg").read_text(encoding="utf-8")
    drawn: dict[str, list[list[tuple[float, float]]]] = {}
    for element in re.findall(r'<path [^>]*data-gbdraw-feature-part="block"[^>]*/>', svg_text):
        feature_id = re.search(r'data-gbdraw-feature-id="([^"]+)"', element).group(1)
        drawn.setdefault(feature_id, []).extend(_block_outlines(element))
    total_length = 155943
    misplaced = []
    for feature in captured[-1].values():
        for _block, start, end in feature_block_intervals(feature, total_length):
            outlines = drawn.get(str(feature.feature_hash), [])
            middle_angle = position_angle((start + end) / 2.0, total_length)
            if not any(
                _inside(circle_point(0.5 * (min(radii) + max(radii)), middle_angle), outline)
                for outline in outlines
                for radii in ([math.hypot(x, y) for x, y in outline],)
            ):
                misplaced.append((feature.feature_hash, start, end))
    assert captured and drawn
    assert not misplaced, misplaced[:5]


def _leader_length_under_other_features(svg: str) -> float:
    """How much leader length (px) runs inside another feature's block and outside its own (OV-3841).

    Leaders are drawn below the feature slots, so that length is hidden under the other feature."""

    assert _group_translation(svg, 'id="label_leaders"') == _group_translation(svg, 'data-gbdraw-slot-renderer="features"')
    blocks: list[tuple[str, list[tuple[float, float]], tuple[float, float, float, float]]] = []
    for match in re.finditer(r'<path ([^>]*data-gbdraw-feature-part="block"[^>]*)/>', svg):
        attrs = dict(re.findall(r'([\w-]+)="([^"]*)"', match.group(1)))
        (outline,) = _block_outlines(match.group(0))
        xs, ys = [x for x, _ in outline], [y for _, y in outline]
        blocks.append((attrs["data-gbdraw-feature-id"], outline, (min(xs), min(ys), max(xs), max(ys))))
    hidden = 0.0
    for feature_id, lines in _drawn_leaders(svg).items():
        for (x1, y1), (x2, y2) in lines:
            length = math.hypot(x2 - x1, y2 - y1)
            steps = max(1, int(length * 4))
            for step in range(steps):
                share = (step + 0.5) / steps
                point = (x1 + (x2 - x1) * share, y1 + (y2 - y1) * share)
                covering = {
                    owner
                    for owner, outline, (min_x, min_y, max_x, max_y) in blocks
                    if min_x <= point[0] <= max_x and min_y <= point[1] <= max_y and _inside(point, outline)
                }
                if covering and feature_id not in covering:
                    hidden += length / steps
    return hidden


@pytest.mark.parametrize(
    ("gbk", "options"),
    [
        pytest.param("NC_001416.gb", (*_LAMBDA_TWO_SLOTS, "--label_font_size", "8"), id="lambda-two-slots-8pt"),
        pytest.param("M16-5.gb", ("--label_font_size", "10"), id="m16-5-10pt"),
    ],
)
def test_radial_leaders_do_not_run_under_other_features(
    gbk: str, options: tuple[str, ...], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A radial leader leaves its feature straight out and bends toward its label outside the feature band (OV-3841).

    A leader that slanted from its feature's centre ran under the neighbouring features' blocks, which hid it: by this
    test's measure, 309 px in lambda with two feature slots at 8 pt and 573 px in M16-5 at 10 pt on dev (c268d8bce).
    What is left is a few pixels where another gene overlaps the leader's own at the same angle.
    """

    svg, _labels = _radial_figure(tmp_path, monkeypatch, gbk, *options)

    assert _leader_length_under_other_features(svg) < 15.0


def test_radial_leaders_are_drawn_as_the_placement_checks_them(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The drawn leader of every radial label is its ``leader_polyline``, the polyline the placement checks for
    crossings and text: one owner of the route, so the checks and the drawing cannot disagree (OV-3841)."""

    svg, labels = _radial_figure(tmp_path, monkeypatch, "NC_001416.gb", *_LAMBDA_TWO_SLOTS, "--label_font_size", "8")
    drawn = _drawn_leaders(svg)

    assert drawn and set(drawn) == {label["feature_id"] for label in labels}
    bent = 0
    for label in labels:
        points = leader_polyline(label)
        bent += len(points) > 3
        expected = sorted(tuple(sorted(segment)) for segment in zip(points, points[1:]))
        found = sorted(tuple(sorted(segment)) for segment in drawn[label["feature_id"]])
        assert len(found) == len(expected), label["feature_id"]
        assert [value for segment in found for point in segment for value in point] == pytest.approx(
            [value for segment in expected for point in segment for value in point], abs=1e-6
        ), label["feature_id"]
        # The last part bound to the feature ends on it: the Web label editor reads the feature end there (OV-4290).
        assert drawn[label["feature_id"]][-1][1] == pytest.approx(points[0], abs=1e-6), label["feature_id"]
    assert bent, "no radial leader bends outside the feature band"
