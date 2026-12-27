"""Several records drawn one after another on one circle (#200): the unit layout, the display mapping, ticks
numbered per record, GC per record and the count of records left out."""

from __future__ import annotations

import math
import re
import xml.etree.ElementTree as ET

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.api.diagram import build_circular_multi_diagram
from gbdraw.api.options import CircularDiagramOptions, CircularMultiRecordOptions
from gbdraw.api.requests import CircularDiagramRequest, InMemoryRecordSource, RecordInput
from gbdraw.exceptions import ValidationError
from gbdraw.layout.record_coordinates import CirclePlace, RecordDisplayTransform, SourceInterval
from gbdraw.layout.record_units import circle_units, record_units
from gbdraw.mode_profiles import ONE_CIRCLE_CONFIG_OVERRIDES


def _record(record_id: str, length: int, *, gc_every: int = 4) -> SeqRecord:
    bases = "".join("G" if index % gc_every == 0 else "A" for index in range(length))
    record = SeqRecord(Seq(bases), id=record_id, name=record_id, description=f"{record_id} test record")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "linear"
    record.annotations["organism"] = "Testus example"
    record.features = [
        SeqFeature(FeatureLocation(0, length, strand=1), type="source"),
        SeqFeature(FeatureLocation(100, 400, strand=1), type="CDS", qualifiers={"product": [f"{record_id} gene"]}),
    ]
    return record


def test_units_lie_one_after_another_with_equal_gaps() -> None:
    records = [_record("a", 30_000), _record("b", 20_000), _record("c", 10_000)]
    layout = circle_units(record_units(records, None), gap_degrees=1.0, min_length_bp=1000)

    gap = layout.gap_bp
    assert gap == math.ceil(1.0 * 60_000 / (360.0 - 3.0))
    assert layout.display_length == 60_000 + 3 * gap
    offsets = [place.offset for _unit, place in layout.placed]
    assert offsets == [gap // 2, gap // 2 + 30_000 + gap, gap // 2 + 50_000 + 2 * gap]
    # The gaps are the asked angle round the circle, the last one across 12 o'clock included.
    assert 360.0 * gap / layout.display_length == pytest.approx(1.0, abs=0.01)
    assert {place.scale_length for _unit, place in layout.placed} == {30_000}


def test_records_under_the_shortest_drawn_length_are_counted_not_drawn() -> None:
    records = [_record("a", 30_000), _record("tiny", 400), _record("b", 5_000)]
    layout = circle_units(record_units(records, None), gap_degrees=1.0, min_length_bp=1000)

    assert [unit.record_id for unit, _place in layout.placed] == ["a", "b"]
    assert [unit.record_id for unit in layout.hidden] == ["tiny"]
    with pytest.raises(ValidationError, match="shorter than 1,000 bp"):
        circle_units(record_units([_record("tiny", 400)], None), gap_degrees=1.0, min_length_bp=1000)
    with pytest.raises(ValidationError, match="no room"):
        circle_units(record_units(records, None), gap_degrees=180.0, min_length_bp=0)


def test_a_record_on_the_circle_maps_its_bases_after_its_offset_reversed_when_drawn_reverse() -> None:
    place = CirclePlace(offset=500, length=10_000, scale_length=2_000)
    forward = RecordDisplayTransform(2_000, 1, 1, None, False).with_circle(place, 2_000)
    reverse = RecordDisplayTransform(2_000, 2_000, -1, None, False).with_circle(place, 2_000)

    assert forward.projects
    assert forward.source_boundary_to_display_offset(0) == 500
    assert forward.source_boundary_to_display_offset(2_000) == 2_500
    assert forward.source_base_to_display_index(1) == 500
    assert forward.display_index_to_source_base(500) == 1
    # Reverse: the record's end comes first on its arc.
    assert reverse.source_boundary_to_display_offset(2_000) == 500
    assert reverse.source_boundary_to_display_offset(0) == 2_500
    (fragment,) = reverse.project_interval(SourceInterval(100, 400, 1))
    assert (fragment.display_start, fragment.display_end) == (500 + 1_600, 500 + 1_900)
    assert (fragment.local_start, fragment.local_end) == (1_600, 1_900)
    assert fragment.orientation == -1
    with pytest.raises(ValidationError, match="must end on it"):
        RecordDisplayTransform(2_000, 1, 1, None, False).with_circle(CirclePlace(9_000, 10_000, 2_000), 2_000)


def _one_circle_svg(records: list[SeqRecord], **layout: object) -> str:
    drawing = build_circular_multi_diagram(
        records,
        options=CircularDiagramOptions(),
        layout=CircularMultiRecordOptions(record_layout="one_circle", **layout),  # type: ignore[arg-type]
    )
    return drawing.tostring()


def _slot_groups(svg: str, renderer: str) -> list[ET.Element]:
    """Each record's group of the slot ``renderer`` draws, in record order: the first record's group keeps the slot's
    id, the N-th record's ends in ``__record_N``."""

    groups = [group for group in ET.fromstring(svg).iter() if group.get("data-gbdraw-slot-renderer") == renderer]

    def position(group: ET.Element) -> int:
        found = re.search(r"__record_(\d+)$", group.get("id", ""))
        return int(found.group(1)) if found else 1

    return sorted(groups, key=position)


def _gc_parts(group: ET.Element) -> tuple[list[ET.Element], list[ET.Element]]:
    """A GC content group's percent background arcs (the configured background colour) and its axis groups (the
    groups that draw the axis ticks or the range label)."""

    from gbdraw.config.toml import load_config_toml

    background = str(load_config_toml("gbdraw.data", "config.toml")["objects"]["gc_content"]["percent_background_color"])
    backgrounds = [path for path in group if path.tag.endswith("path") and path.get("stroke") == background]
    axes = [
        child for child in group
        if child.tag.endswith("g") and any(item.tag.endswith(("line", "textPath")) for item in child.iter())
    ]
    return backgrounds, axes


def _gc_counts(svg: str) -> tuple[int, int]:
    """How many percent background arcs and axis groups the circle's GC content groups draw."""

    parts = [_gc_parts(group) for group in _slot_groups(svg, "dinucleotide_content")]
    return sum(len(backgrounds) for backgrounds, _ in parts), sum(len(axes) for _, axes in parts)


def test_one_circle_draws_each_record_on_its_own_arc_with_one_definition() -> None:
    records = [_record("alpha", 120_000), _record("beta", 80_000), _record("tiny", 500, gc_every=2)]
    svg = _one_circle_svg(records)

    # One feature group per drawn record, each with its own record identity.
    record_ids = re.findall(r'data-gbdraw-record-id="([^"]+)"', svg)
    assert "alpha" in record_ids and "beta" in record_ids and "tiny" not in record_ids
    # The centre definition counts the records it draws and those it leaves out, with their bases and GC.
    assert "2 records (+1 under 1,000 bp not drawn)" in svg
    assert "200,000 bp" in svg
    # Every id stays unique however many records draw the same groups.
    ids = re.findall(r'(?<![-\w])id="([^"]+)"', svg)
    assert len(ids) == len(set(ids))


def test_one_circle_numbers_ticks_from_each_record_start_at_one_interval() -> None:
    records = [_record("alpha", 120_000), _record("beta", 80_000)]
    svg = _one_circle_svg(records)

    labels = re.findall(r">(\d+) kbp<", svg)
    # Both records count from their own start: beta's labels restart below alpha's last one.
    values = [int(value) for value in labels]
    assert values and max(values) < 120 and values != sorted(values)


def test_one_circle_draws_gc_in_percent_without_skew_unless_asked() -> None:
    records = [_record("alpha", 120_000), _record("beta", 80_000)]
    assert dict(ONE_CIRCLE_CONFIG_OVERRIDES) == {"canvas.show_skew": False, "objects.gc_content.mode": "percent"}
    svg = _one_circle_svg(records)
    assert _slot_groups(svg, "dinucleotide_skew") == []
    # One percent axis for the circle, a background arc per record.
    assert _gc_counts(svg) == (2, 1)

    drawing = build_circular_multi_diagram(
        records,
        options=CircularDiagramOptions(config_overrides={"canvas.show_skew": True}),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )
    assert "skew" in drawing.tostring()


def test_a_record_shorter_than_the_gc_window_draws_one_constant_window() -> None:
    # 5 kbp next to 200 kbp: the circle's window (its bases' Auto window) is longer than the short record.
    records = [_record("long", 200_000), _record("short", 5_000, gc_every=2)]
    svg = _one_circle_svg(records)
    assert len(_slot_groups(svg, "dinucleotide_content")) == 2, "the short record draws its own GC content group"


def test_the_request_resolves_one_circle_defaults_and_keeps_the_layout() -> None:
    request = CircularDiagramRequest(
        records=[RecordInput(InMemoryRecordSource(_record(name, 5_000))) for name in ("a", "b")],
        layout=CircularMultiRecordOptions(record_layout="one_circle", one_circle_gap_degrees=2.0),
    )
    assert request.grouping == "grid"
    assert request.layout is not None and request.layout.record_layout == "one_circle"
    overrides = dict(request.options.config_overrides or {})
    assert overrides["canvas.show_skew"] is False
    assert overrides["objects.gc_content.mode"] == "percent"
    with pytest.raises(ValidationError, match="record_layout"):
        CircularMultiRecordOptions(record_layout="ring")  # type: ignore[arg-type]


def test_the_record_band_names_each_drawn_record_where_the_name_fits() -> None:
    from gbdraw.diagrams.circular.one_circle import record_band_names

    named = _record("chr4", 50_000)
    named.features[0].qualifiers["chromosome"] = ["IV"]
    assert record_band_names(named, 4, reverse=False) == ("IV", "4")
    assert record_band_names(named, 4, reverse=True) == ("IV (−)", "4 (−)")
    assert record_band_names(_record("contig", 5_000), 7, reverse=False) == ("7",)

    svg = _one_circle_svg([named, _record("b", 30_000), _record("tiny", 500)])
    band = svg[svg.index('id="record_band_arcs"'):]
    arcs = re.findall(r'<g data-gbdraw-record-id="([^"]+)" data-gbdraw-record-key="[^"]+" id="record_band_\d+">', band)
    assert arcs == ["chr4", "b"]
    assert ">IV</text>" in band and ">2</text>" in band

    without = _one_circle_svg([named, _record("b", 30_000)], one_circle_record_band=False)
    assert "record_band_arcs" not in without



@pytest.mark.parametrize(
    ("words", "shown"),
    [([], True), (["--one_circle"], False), (["--one_circle", "--skew"], True), (["--no-skew"], False)],
)
def test_the_cli_draws_skew_as_typed_else_by_the_layout_default(words: list[str], shown: bool) -> None:
    from gbdraw.circular import _get_args, _shown_skew
    from gbdraw.mode_profiles import CIRCULAR_MODE_PROFILE

    args = _get_args(["--gbk", "a.gb", *words])
    # The parser keeps the profile's default; only a typed toggle notes itself.
    assert args.show_skew is (CIRCULAR_MODE_PROFILE.show_skew if not {"--skew", "--no-skew"} & set(words) else shown)
    assert _shown_skew(args) is shown


@pytest.mark.parametrize("form", ["depth_table", "depth_tables", "depth_files", "depth_tracks"])
def test_one_circle_draws_without_depth_in_every_input_form(form: str, tmp_path) -> None:
    # OV-4086 (A2): one circle draws without its depth tracks instead of refusing the figure (OV-3117 had refused
    # only the singular forms; a table per record reached the first record's depth builder).
    import pandas as pd

    from gbdraw.api.options import DepthTrackInput

    records = [_record("alpha", 30_000), _record("beta", 20_000)]
    tables = [
        pd.DataFrame({"reference_name": record.id, "position": list(range(1, len(record.seq) + 1, 100)), "depth": 10})
        for record in records
    ]
    files = []
    for record, table in zip(records, tables, strict=True):
        path = tmp_path / f"{record.id}.tsv"
        table.to_csv(path, sep="\t", header=False, index=False)
        files.append(str(path))
    given = {
        "depth_table": tables[0], "depth_tables": tables, "depth_files": files,
        "depth_tracks": (DepthTrackInput(files, label="Cover"),),
    }[form]
    with_depth = build_circular_multi_diagram(
        records,
        options=CircularDiagramOptions(**{form: given}),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )
    assert with_depth.tostring() == _one_circle_svg(records)


def test_one_circle_leaves_out_the_slots_of_what_it_does_not_draw_and_keeps_the_axis_between_the_same_slots(
    tmp_path,
) -> None:
    # OV-4086 (A2): a depth slot on one circle refused the figure even with its depth left out ("A circular depth
    # track slot requires ..."); a region slot drew an empty band. One circle draws neither, nor a ring slot.
    from gbdraw.api.options import CircularRequestTrackOptions, DepthTrackInput, drawn_on_one_circle

    records = [_record("alpha", 30_000), _record("beta", 20_000)]
    depth = tmp_path / "cover.tsv"
    depth.write_text("".join(f"alpha\t{position}\t10\n" for position in range(1, 30_001, 100)), encoding="utf-8")

    def tracks(*slots: str, axis: int) -> CircularRequestTrackOptions:
        return CircularRequestTrackOptions(circular_track_slots=list(slots), circular_track_axis_index=axis)

    given = tracks(
        "regions:annotations@set_id=islands", "features:features", "cover:depth", "ticks:ticks", "ring:conservation",
        axis=3,
    )
    drawn = drawn_on_one_circle(CircularDiagramOptions(tracks=given, depth_tracks=(DepthTrackInput(str(depth)),)))
    assert drawn.tracks == tracks("features:features", "ticks:ticks", axis=1)
    layout = CircularMultiRecordOptions(record_layout="one_circle")
    with_slots = build_circular_multi_diagram(
        records, options=CircularDiagramOptions(tracks=given, depth_tracks=(DepthTrackInput(str(depth)),)), layout=layout
    )
    plain = build_circular_multi_diagram(records, options=CircularDiagramOptions(tracks=drawn.tracks), layout=layout)
    assert with_slots.tostring() == plain.tostring()


def _one_circle_input_files(tmp_path) -> tuple[str, dict[str, list[str]]]:
    """Two records in one GenBank file, and for each input one circle does not draw, its command words: a region
    table, a depth table and a conservation BLAST table."""

    from Bio import SeqIO

    source = tmp_path / "two.gb"
    SeqIO.write([_record("alpha", 30_000), _record("beta", 20_000)], source, "genbank")
    regions = tmp_path / "regions.tsv"
    regions.write_text(
        "set_id\tid\tmark\trecord\tstart\tend\tlabel\nislands\tisland\tband\tbeta\t2000\t8000\tIsland A\n",
        encoding="utf-8",
    )
    depth = tmp_path / "cover.depth.tsv"
    depth.write_text(
        "".join(f"{name}\t{position}\t10\n" for name, length in (("alpha", 30_000), ("beta", 20_000))
                for position in range(1, length + 1, 100)),
        encoding="utf-8",
    )
    blast = tmp_path / "ring.blast.tsv"
    blast.write_text("alpha\tbeta\t90.0\t1000\t10\t0\t1\t1000\t1\t1000\t1e-50\t500\n", encoding="utf-8")
    return str(source), {
        "regions": ["--annotation_table", str(regions)],
        "depth": ["--depth_track", str(depth)],
        "conservation": ["--conservation_blast", str(blast)],
    }


# The WARNING line of each input one circle leaves out: the input, then the words of the refusal it replaced.
_ONE_CIRCLE_WARNINGS = {
    "regions": "Region annotation set islands: Region tracks are not drawn when several records share one circle.",
    "depth": "cover.depth.tsv: Depth tracks are not drawn when several records share one circle.",
    "conservation": "ring.blast.tsv: Conservation rings are not drawn when several records share one circle.",
}


def _one_circle_warnings(caplog) -> list[str]:
    return [item.getMessage() for item in caplog.records if item.levelname == "WARNING" and "one circle" in item.getMessage()]


@pytest.mark.parametrize("kind", ["regions", "depth", "conservation"])
def test_the_cli_draws_one_circle_without_regions_depth_or_rings_and_warns_once_each(kind: str, tmp_path, caplog) -> None:
    # OV-4086 (A2): the command drew nothing and refused; it now draws the figure without the input, which it names.
    from gbdraw.circular import circular_main

    source, words = _one_circle_input_files(tmp_path)
    circular_main(["--gbk", source, "--one_circle", "-o", str(tmp_path / "plain"), "-f", "svg"])
    caplog.clear()
    with caplog.at_level("WARNING"):
        circular_main(["--gbk", source, "--one_circle", *words[kind], "-o", str(tmp_path / "with"), "-f", "svg"])

    assert (tmp_path / "with.svg").read_bytes() == (tmp_path / "plain.svg").read_bytes()
    assert _one_circle_warnings(caplog) == [_ONE_CIRCLE_WARNINGS[kind]]


def test_a_session_replay_of_one_circle_keeps_its_inputs_and_draws_without_them(tmp_path, caplog) -> None:
    # OV-4086 (A2): the Session keeps the region table, the depth and the comparison as set; its replay draws the
    # figure without them and names each once.
    from gbdraw.circular import circular_main
    from tests.utils.session_files import read_session_payload

    source, words = _one_circle_input_files(tmp_path)
    circular_main(["--gbk", source, "--one_circle", "-o", str(tmp_path / "plain"), "-f", "svg"])
    every = [word for kind in ("regions", "depth", "conservation") for word in words[kind]]
    circular_main(["--gbk", source, "--one_circle", *every, "-o", str(tmp_path / "one"), "-f", "svg", "--save_session"])
    assert (tmp_path / "one.svg").read_bytes() == (tmp_path / "plain.svg").read_bytes()
    options = read_session_payload(tmp_path / "one.gbdraw")["drawings"][0]["renderRequest"]["diagramOptions"]
    assert options.get("annotations") and options.get("depthTracks") and options.get("conservationBlastFiles")

    caplog.clear()
    with caplog.at_level("WARNING"):
        circular_main(["--session", str(tmp_path / "one.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])
    assert (tmp_path / "replay.svg").read_bytes() == (tmp_path / "plain.svg").read_bytes()
    assert sorted(_one_circle_warnings(caplog)) == sorted(_ONE_CIRCLE_WARNINGS.values())

    # The Web's Generate of the same drawing: its Result names each input (for the notice above it) and warns once.
    from gbdraw.web_support.request_render import render_embedded_canonical_web_request

    payload = read_session_payload(tmp_path / "one.gbdraw")
    reply = render_embedded_canonical_web_request(
        payload["drawings"][0]["renderRequest"], resources=payload["resources"], workspace=tmp_path / "web"
    )
    [summary] = reply["metadata"]["inputSummaries"]
    assert summary["oneCircleOmitted"] == [
        {"kind": "regions", "name": "islands"},
        {"kind": "depth", "name": "cover.depth.tsv"},
        {"kind": "conservation", "name": "ring.blast.tsv"},
    ]
    assert [item["message"] for item in summary["warnings"] if item["code"] == "one_circle_input_not_drawn"] == [
        _ONE_CIRCLE_WARNINGS[kind] for kind in ("regions", "depth", "conservation")
    ]


def test_the_typed_api_draws_one_circle_without_its_depth_and_warns_once(tmp_path, caplog) -> None:
    # OV-4090: the typed request API drew one circle without the depth table and wrote no WARNING line.
    import pandas as pd

    from gbdraw.api import DepthTrackInput, RenderOutputRequest, build_request_diagram, render_request

    depth = pd.DataFrame({"reference_name": "alpha", "position": list(range(1, 30_001, 100)), "depth": 10})
    request = CircularDiagramRequest(
        records=[RecordInput(InMemoryRecordSource(_record("alpha", 30_000))),
                 RecordInput(InMemoryRecordSource(_record("beta", 20_000)))],
        options=CircularDiagramOptions(depth_tracks=(DepthTrackInput(depth, label="Cover"),)),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
        output=RenderOutputRequest(output_prefix="typed", output_directory=tmp_path, formats=("svg",)),
    )
    line = "depth table 1: Depth tracks are not drawn when several records share one circle."
    for draw in (render_request, build_request_diagram):
        caplog.clear()
        with caplog.at_level("WARNING"):
            draw(request)
        assert _one_circle_warnings(caplog) == [line]


def test_a_python_session_replay_of_one_circle_warns_once_each(tmp_path, caplog) -> None:
    # OV-4090: gbdraw.session.render_session drew one circle without the inputs and wrote no WARNING line.
    from gbdraw.circular import circular_main
    from gbdraw.session import load_session_document, materialize_session, render_session

    source, words = _one_circle_input_files(tmp_path)
    every = [word for kind in ("regions", "depth", "conservation") for word in words[kind]]
    circular_main(["--gbk", source, "--one_circle", *every, "-o", str(tmp_path / "one"), "-f", "svg", "--save_session"])
    caplog.clear()
    with caplog.at_level("WARNING"):
        with materialize_session(load_session_document(tmp_path / "one.gbdraw"), output_directory=tmp_path / "replay") as materialized:
            render_session(materialized)
    assert sorted(_one_circle_warnings(caplog)) == sorted(_ONE_CIRCLE_WARNINGS.values())


def test_every_region_depth_and_conservation_field_is_left_out_and_named_by_one_table() -> None:
    # OV-4091: one list cleared the inputs one circle leaves out and another named them; a field added to the first
    # only was dropped without a WARNING line. Each such field is now in the one table, or a setting it keeps.
    import dataclasses

    from gbdraw.api import options as options_module

    kept = {"depth_window", "depth_step", "conservation_reference", "conservation_ring_width", "conservation_ring_gap"}
    fields = {
        item.name for item in dataclasses.fields(CircularDiagramOptions)
        if item.name == "annotations" or item.name.startswith(("depth_", "conservation_", "losat_"))
    }
    assert set(options_module._ONE_CIRCLE_INPUT_FIELDS) == fields - kept


def test_one_circle_runs_no_ring_search(tmp_path, caplog, monkeypatch) -> None:
    # OV-4086 (A2): a ring comparison is not computed on one circle; the figure is drawn without it.
    from gbdraw.api import request_render
    from gbdraw.circular import circular_main

    def refuse(*_args: object, **_kwargs: object) -> object:
        raise AssertionError("a ring LOSAT search ran on one circle")

    monkeypatch.setattr(request_render, "resolve_circular_conservation_losat", refuse)
    source, _words = _one_circle_input_files(tmp_path)
    fasta = tmp_path / "other.fna"
    fasta.write_text(">other\n" + "ACGT" * 500 + "\n", encoding="utf-8")
    circular_main(["--gbk", source, "--one_circle", "-o", str(tmp_path / "plain"), "-f", "svg"])
    caplog.clear()
    with caplog.at_level("WARNING"):
        circular_main([
            "--gbk", source, "--one_circle", "--losat", "losatn", "--conservation_sequence", str(fasta),
            "-o", str(tmp_path / "with"), "-f", "svg",
        ])
    assert (tmp_path / "with.svg").read_bytes() == (tmp_path / "plain.svg").read_bytes()
    assert _one_circle_warnings(caplog) == [
        "other.fna: Conservation rings are not drawn when several records share one circle."
    ]


def test_the_cli_refuses_one_circle_with_the_grid_canvas() -> None:
    from gbdraw.circular import _get_args, _one_circle_layout_fields

    with pytest.raises(ValidationError, match="choose one"):
        _one_circle_layout_fields(_get_args(["--gbk", "a.gb", "--one_circle", "--multi_record_canvas"]))


def test_a_tick_label_that_would_run_past_its_record_is_left_out_and_its_mark_kept() -> None:
    # alpha ends 1 kbp after its 100 kbp tick: that label would reach over the gap into beta.
    svg = _one_circle_svg([_record("alpha", 101_000), _record("beta", 80_000)])

    labels = re.findall(r">(\d+) kbp<", svg)
    assert "100" not in labels and "90" in labels
    # The tick keeps its mark: alpha marks every 10 kbp from 10 to 100 kbp.
    alpha_ticks = _slot_groups(svg, "ticks")[0]
    assert sum(1 for item in alpha_ticks.iter() if item.get("stroke") == "gray") == 10


@pytest.mark.parametrize("cropped_first", [True, False])
def test_a_cropped_record_draws_over_its_cropped_bases_on_one_circle(cropped_first: bool, tmp_path) -> None:
    # A crop's transform keeps the complete source length: read as the drawn length, the cropped record's arc ran
    # past its own into the gap and its neighbour, and a cropped record placed last was refused.
    from Bio import SeqIO

    from gbdraw.circular import circular_main

    SeqIO.write([_record("alpha", 120_000)], tmp_path / "alpha.gb", "genbank")
    SeqIO.write([_record("beta", 80_000)], tmp_path / "beta.gb", "genbank")
    rows = [f"{tmp_path / 'beta.gb'}\t20001-70000", f"{tmp_path / 'alpha.gb'}\t"]
    table = tmp_path / "records.tsv"
    table.write_text("\n".join(["gbk\tregion", *(rows if cropped_first else rows[::-1])]) + "\n", encoding="utf-8")
    circular_main(["--records_table", str(table), "--one_circle", "-o", str(tmp_path / "one"), "-f", "svg"])
    svg = (tmp_path / "one.svg").read_text(encoding="utf-8")

    gap = math.ceil(170_000 / 358.0)
    length = 170_000 + 2 * gap
    start = gap // 2 if cropped_first else gap // 2 + 120_000 + gap
    (background,), _axes = _gc_parts(_slot_groups(svg, "dinucleotide_content")[0 if cropped_first else 1])
    x, y = (float(value) for value in background.get("d", "").split()[-1].split(","))
    end_degrees = math.degrees(math.atan2(x, -y)) % 360.0
    assert end_degrees == pytest.approx(360.0 * (start + 50_000) / length, abs=0.01)


def test_the_gc_axis_draws_no_full_baseline_circle_over_the_gaps() -> None:
    svg = _one_circle_svg([_record("alpha", 120_000), _record("beta", 80_000)])

    (axis,) = _gc_parts(_slot_groups(svg, "dinucleotide_content")[0])[1]
    # Each record's baseline is its own arc (the percent border); a full circle would cross the gaps.
    assert not [item for item in axis.iter() if item.tag.endswith("circle")]


@pytest.mark.parametrize(
    ("words", "percent"),
    [([], True), (["--gc_content_mode", "deviation"], False), (["--gc_content_mode", "percent"], True)],
)
def test_the_cli_draws_one_circle_gc_in_percent_unless_typed(words: list[str], percent: bool, tmp_path) -> None:
    # The CLI writes its whole config itself, so the one-circle profile values must reach it there too: the
    # first PR figures drew GC in deviation form from `gbdraw circular --one_circle`.
    from Bio import SeqIO

    from gbdraw.circular import circular_main

    source = tmp_path / "two.gb"
    SeqIO.write([_record("alpha", 120_000), _record("beta", 80_000)], source, "genbank")
    out = tmp_path / "one"
    circular_main(["--gbk", str(source), "--one_circle", *words, "-o", str(out), "-f", "svg", "--save_session"])
    svg = (tmp_path / "one.svg").read_text(encoding="utf-8")

    assert _slot_groups(svg, "dinucleotide_skew") == []
    assert _gc_counts(svg) == ((2, 1) if percent else (0, 0))
    # The saved Session carries every one-circle profile value the user left unset, so a replay draws the same.
    from tests.utils.session_files import read_session_payload

    session = read_session_payload(tmp_path / "one.gbdraw")
    config = session["drawings"][0]["renderRequest"]["diagramOptions"]["config"]
    for path, value in ONE_CIRCLE_CONFIG_OVERRIDES.items():
        leaf: object = config
        for part in path.split("."):
            assert isinstance(leaf, dict)
            leaf = leaf[part]
        assert leaf == (value if not words else {"canvas.show_skew": False, "objects.gc_content.mode": words[1]}[path])


@pytest.mark.parametrize("style", ["heatmap", "histogram"])
def test_a_feature_density_track_draws_each_record_on_its_own_arc_on_one_shared_scale(style: str) -> None:
    from gbdraw.analysis.feature_density import FeatureDensityTrack, FeatureQuery

    records = [_record("alpha", 120_000), _record("beta", 80_000)]
    drawing = build_circular_multi_diagram(
        records,
        options=CircularDiagramOptions(feature_density_tracks=(FeatureDensityTrack("cds", FeatureQuery("CDS"), style=style),)),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )
    svg = drawing.tostring()
    groups = re.findall(r'<g[^>]*data-gbdraw-slot-id="density_cds"[^>]*>(.*?)</g>', svg)
    assert len(groups) == 2
    # Every point the band paints lies on its own record's arc: alpha in the first 120/200 of the circle, beta after
    # it, neither across the other's arc or the gaps (the band read each record's own length as the circle's).
    for index, group in enumerate(groups):
        angles = [
            math.degrees(math.atan2(float(x), -float(y))) % 360
            for x, y in re.findall(r"(-?[\d.]+),(-?[\d.]+)", re.sub(r"A\s*[\d.]+,[\d.]+", "A", group))
            if math.hypot(float(x), float(y)) > 1
        ]
        assert angles
        inside = [(0.0, 216.0), (216.0, 360.0)][index]
        assert all(inside[0] - 0.5 <= angle <= inside[1] + 0.5 or angle > 359.5 for angle in angles), (index, min(angles), max(angles))


@pytest.mark.parametrize("kind", ["depth", "conservation", "regions"])
def test_each_input_one_circle_leaves_out_is_worded_as_the_web_refuses_it(kind: str) -> None:
    from gbdraw.mode_profiles import ONE_CIRCLE_REFUSALS
    from gbdraw.web_support.mode_profile_data import mode_profiles_payload

    # The Web refuses to add the input in the sentence the generated mode profiles carry (no copy of its own).
    sentence = ONE_CIRCLE_REFUSALS[kind]  # type: ignore[index]
    assert mode_profiles_payload()["oneCircleRefusals"][kind] == sentence  # type: ignore[index]
    assert _ONE_CIRCLE_WARNINGS[kind].endswith(f": {sentence}")


def test_records_left_off_are_logged_and_still_counted_when_the_definition_is_hidden(caplog) -> None:
    records = [_record("alpha", 120_000), _record("beta", 80_000), _record("tiny", 500, gc_every=2)]
    with caplog.at_level("INFO", logger="gbdraw.api.diagram"):
        drawing = build_circular_multi_diagram(
            records,
            options=CircularDiagramOptions(config_overrides={"objects.definition.circular.show": False}),
            layout=CircularMultiRecordOptions(record_layout="one_circle"),
        )
    assert "1 of 3 records are under 1,000 bp and not drawn" in caplog.text
    svg = drawing.tostring()
    # Only the count is drawn where the definition would be: no name, bases or GC line.
    assert "2 records (+1 under 1,000 bp not drawn)" in svg
    assert "200,000 bp" not in svg and "Testus" not in svg
    # Nothing left out: a hidden definition draws nothing.
    hidden = build_circular_multi_diagram(
        records[:2],
        options=CircularDiagramOptions(config_overrides={"objects.definition.circular.show": False}),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    ).tostring()
    assert "records" not in re.sub(r"<[^>]+>", "", hidden).split()


def test_the_centre_names_only_what_every_drawn_record_shares() -> None:
    other = _record("beta", 80_000)
    other.annotations["organism"] = "Otherus example"
    two_species = re.sub(r"<[^>]+>", " ", _one_circle_svg([_record("alpha", 120_000), other]))
    assert "Testus" not in two_species and "Otherus" not in two_species
    assert "2 records" in two_species
    one_species = re.sub(r"<[^>]+>", " ", _one_circle_svg([_record("alpha", 120_000), _record("beta", 80_000)]))
    assert "Testus" in one_species


def _range_label_turns(svg: str) -> list[tuple[float, float]]:
    """Where each "[0–100%]" label's path starts and ends, in turns clockwise from 12 o'clock."""

    found = []
    for href in re.findall(r'<textPath[^>]*href="#([^"]+)"[^>]*>\[0–100%\]</textPath>', svg):
        path = re.search(rf'<path d="([^"]+)"[^>]*id="{re.escape(href)}"', svg) or re.search(
            rf'<path[^>]*id="{re.escape(href)}"[^>]*d="([^"]+)"', svg
        )
        assert path is not None, href
        numbers = [float(value) for value in re.findall(r"-?\d+(?:\.\d+)?(?:e-?\d+)?", path.group(1))]
        (x0, y0), (x1, y1) = numbers[:2], numbers[-2:]
        found.append(tuple(math.atan2(x, -y) / (2.0 * math.pi) % 1.0 for x, y in ((x0, y0), (x1, y1))))
    return found


def test_the_gc_range_label_lies_on_the_first_record_that_holds_it_never_over_a_gap() -> None:
    # D-48: one "[0–100%]" label, on the first record clockwise from 12 o'clock whose arc holds it.
    records = [_record("short", 3_000), _record("long", 400_000)]
    units = circle_units(record_units(records, None), gap_degrees=1.0, min_length_bp=1000).placed
    arcs = [(place.offset / place.length, (place.offset + unit.length) / place.length) for unit, place in units]
    svg = _one_circle_svg(records)
    narrow = _range_label_turns(svg)
    assert len(narrow) == 1
    # The first record (a sliver) cannot hold it: it starts on the second record and ends inside it.
    assert arcs[1][0] < narrow[0][0] < narrow[0][1] <= arcs[1][1] + 1e-6
    # That record draws it after its own band, so no band paints over it.
    second = _slot_groups(svg, "dinucleotide_content")[1]
    (background,), (axis,) = _gc_parts(second)
    drawn = list(second)
    assert drawn.index(background) < drawn.index(axis)
    assert "[0–100%]" in "".join(item.text or "" for item in axis.iter())
    wide = _range_label_turns(_one_circle_svg([_record("long", 400_000), _record("short", 3_000)]))
    assert len(wide) == 1 and wide[0][0] < 0.25
    # No record holds it: no label at all.
    many = [_record(f"r{index}", 4_000) for index in range(60)]
    assert _range_label_turns(_one_circle_svg(many)) == []


def test_a_record_band_name_that_does_not_fit_gives_way_to_a_shorter_one() -> None:
    # OV-3182 (D-51): the full name, else the organelle's standard abbreviation, else the record's number.
    from gbdraw.diagrams.circular.one_circle import record_band_names

    chromosome = _record("chrI", 200_000)
    chromosome.features[0].qualifiers["chromosome"] = ["I"]
    mitochondrion = _record("mito", 3_000)
    mitochondrion.features[0].qualifiers["organelle"] = ["mitochondrion"]
    plasmid = _record("plasmid", 3_000)
    plasmid.features[0].qualifiers["plasmid"] = ["pVeryLongPlasmidName"]
    chloroplast = _record("plastid", 3_000)
    chloroplast.features[0].qualifiers["organelle"] = ["plastid:chloroplast"]
    assert record_band_names(mitochondrion, 2, reverse=False) == ("Mitochondrion", "mt", "2")
    assert record_band_names(chloroplast, 4, reverse=False) == ("Plastid:chloroplast", "cp", "4")
    assert record_band_names(plasmid, 3, reverse=False) == ("pVeryLongPlasmidName", "3")

    svg = _one_circle_svg([chromosome, mitochondrion, plasmid, chloroplast])
    arcs = svg[svg.index('id="record_band_arcs"'):].split('id="record_band_')[2:6]
    assert [re.findall(r">([^<>]+)</text>", arc)[0] for arc in arcs] == ["I", "mt", "3", "cp"]


def test_neighbouring_band_names_keep_apart_where_the_gap_is_narrow() -> None:
    # OV-3183: names that just fit their arcs touched across a 0 degree gap ("12" "13" read as "1213").
    from gbdraw.core.text import drawn_text_box
    from gbdraw.render.drawers.circular.record_band import RecordBandArc, record_band_group

    family, size, radius = "Liberation Sans", 14.0, 400.0
    width, _ = drawn_text_box("13", family, size)
    span = math.degrees((width + 0.5) / radius)

    def drawn(gap_deg: float) -> list[str]:
        arcs = tuple(
            RecordBandArc(f"k{index}", f"r{index}", (str(12 + index),), -90.0 + index * (span + gap_deg), span)
            for index in range(2)
        )
        group = record_band_group(arcs, inner_px=radius - 10.0, outer_px=radius + 10.0, font_family=family, font_size=size)
        return re.findall(r">([^<>]+)</text>", group.tostring())

    assert drawn(0.0) == []
    # Arcs that meet to within rounding read as a 0 degree gap, not as a whole turn.
    assert drawn(-1e-9) == []
    # A gap as wide as the clearance needs no room from the arcs: both names fit.
    assert drawn(math.degrees(2.0 / radius)) == ["12", "13"]


def _range_label_path(svg: str) -> tuple[str, str]:
    """The path data and the ``textPath`` attributes of the one "[0–100%]" label."""

    (href, attributes), = [
        (match.group(2), match.group(1))
        for match in re.finditer(r'<textPath([^>]*href="#([^"]+)"[^>]*)>\[0–100%\]</textPath>', svg)
    ]
    path = re.search(rf'<path d="([^"]+)"[^>]*id="{re.escape(href)}"', svg)
    assert path is not None
    return path.group(1), attributes


def test_the_gc_range_label_reads_upright_on_the_lower_half() -> None:
    # OV-3181 (D-50): where no record before 3 o'clock holds it, the label lies on the lower half; it runs
    # anticlockwise there, from where its text ends back towards 12 o'clock, as the record band names turn there.
    records = [_record(f"r{index + 1}", 3_000) for index in range(40)] + [_record("r41", 300_000)]
    units = circle_units(record_units(records, None), gap_degrees=1.0, min_length_bp=1000).placed
    unit, place = units[-1]
    record_start = place.offset / place.length
    svg = _one_circle_svg(records)
    data, attributes = _range_label_path(svg)
    ((text_end, path_end),) = _range_label_turns(svg)
    assert record_start < text_end < 0.5 and text_end > 0.25
    assert path_end == pytest.approx(0.0, abs=1e-4)
    assert {flags.split()[-1] for flags in re.findall(r"A [^A]*? 0 (\d \d)", data)} == {"0"}
    assert "text-anchor" not in attributes and "startOffset" not in attributes


def test_a_range_label_turned_on_the_lower_half_keeps_its_letters_in_the_same_band() -> None:
    from gbdraw.layout.circular_depth_axis import CircularRangeLabel

    from gbdraw.core.text import calculate_svg_bbox_dimensions

    upper = CircularRangeLabel("[0–100%]", 10.0, 100.0, 109.5, 0.1)
    assert upper.text_path("Liberation Sans") == (100.0, -90.0 + math.degrees(0.1), upper.path_span_deg)
    lower = upper._replace(start_rad=math.pi, path_end_rad=1.5 * math.pi)
    radius, start_deg, span_deg = lower.text_path("Liberation Sans")
    # The letters span the band from 1.2 to 0.2 lines inside the outer edge either way: the baseline mirrored.
    assert radius == pytest.approx(2 * 109.5 - 1.4 * 10.0 - 100.0)
    # From where the text ends, anticlockwise to 12 o'clock: the text ends at the label's start (6 o'clock).
    width, _ = calculate_svg_bbox_dimensions("[0–100%]", "Liberation Sans", 10.0)
    text_end_deg = math.degrees(math.pi + width / radius)
    assert (start_deg, span_deg) == pytest.approx((-90.0 + text_end_deg, -text_end_deg))


def test_neighbouring_record_band_arcs_differ_across_12_oclock_too() -> None:
    from gbdraw.render.drawers.circular.record_band import record_band_fill

    for count in range(2, 8):
        fills = [record_band_fill(index, count) for index in range(count)]
        assert all(fills[index] != fills[index - 1] for index in range(count)), count



def test_a_ring_is_named_once_by_its_table_else_by_its_comparison_sequences() -> None:
    # OV-4082: a ring given as a table with its comparison sequences was named twice (each file); a ring given only
    # as sequences is named by them.
    from gbdraw.api.options import one_circle_omissions

    def names(**rings: object) -> list[str]:
        return [item.name for item in one_circle_omissions(CircularDiagramOptions(**rings), None)]

    sequences = [["a.fna"], ["b1.fna", "b2.fna"]]
    assert names(conservation_blast_files=["a.tsv", "b.tsv"], conservation_sequence_files=sequences) == ["a.tsv", "b.tsv"]
    assert names(conservation_sequence_files=sequences) == ["a.fna", "b1.fna", "b2.fna"]


def test_one_circle_reads_no_comparison_sequence_of_a_ring_it_does_not_draw(tmp_path) -> None:
    # OV-4086 (A2): one circle draws no ring, so the loader of the rings' comparison FASTAs (the interactive SVG and
    # the sequence reads of a shown Result) reads none; a grid drawing of the same rings still reads them.
    from gbdraw.api.request_render import load_comparison_sequence_records

    fasta = tmp_path / "other.fna"
    fasta.write_text(">other\n" + "ACGT" * 50 + "\n", encoding="utf-8")

    def request(record_layout: str) -> CircularDiagramRequest:
        return CircularDiagramRequest(
            records=[RecordInput(InMemoryRecordSource(_record(name, 5_000))) for name in ("a", "b")],
            options=CircularDiagramOptions(conservation_sequence_files=[[str(fasta)]]),
            layout=CircularMultiRecordOptions(record_layout=record_layout),  # type: ignore[arg-type]
        )

    assert [[record.id for record in ring] for ring in load_comparison_sequence_records(request("grid"))] == [["other"]]
    fasta.unlink()
    assert load_comparison_sequence_records(request("one_circle")) == ()


def _skewed_record(record_id: str, length: int, motifs: tuple[str, ...]) -> SeqRecord:
    """A record whose N-th kbp repeats the 10-base ``motifs[N % len(motifs)]``: every window, short ones at its end
    included, reads the GC content and skew of the motifs it spans, so they bound its values."""

    record = _record(record_id, length)
    record.seq = Seq("".join(motifs[index % len(motifs)] * 100 for index in range(length // 1_000)))
    return record


def _series_radii(group: ET.Element) -> tuple[float, list[float]]:
    """A series group's baseline radius (its area's arcs) and the radius of every point its area path draws: the
    filled path that no clip path cuts (a deviation series' low colour is clipped, a percent band frame unfilled)."""

    (path,) = [
        item for item in group
        if item.tag.endswith("path") and item.get("clip-path") is None and item.get("fill") != "none"
    ]
    baselines: set[float] = set()
    radii: list[float] = []
    for command, arguments in re.findall(r"([MLAz])([^MLAz]*)", path.get("d", "")):
        numbers = [float(value) for value in re.findall(r"-?\d*\.?\d+(?:e[-+]?\d+)?", arguments)]
        if command == "A":
            baselines.add(round(numbers[0], 3))
            numbers = numbers[5:]
        radii.extend(math.hypot(x, y) for x, y in zip(numbers[::2], numbers[1::2]))
    (baseline,) = baselines
    return baseline, radii


def _series_ink_extent(track_ink, calls: list[tuple], record_id: str, renderer: str) -> tuple[float, float]:
    """The innermost and outermost radius of the paint that the centre definition check reads for the ``renderer``
    slot of the record ``record_id``: ``track_ink`` (``_record_track_ink``) on that slot alone, with the arguments
    of the last of the ``calls`` that read that record."""

    from gbdraw.layout.circular_ink import CircularInkProfile

    axis, slots, sources, labels = [call for call in calls if call[2].gb_record.id == record_id][-1]
    slot = next(slot for slot in slots if str(slot.renderer) == renderer)
    (profile,) = [ink for ink in track_ink(axis, (slot,), sources, labels) if isinstance(ink, CircularInkProfile)]
    return float(profile.inner_px.min()), float(profile.outer_px.max())


@pytest.mark.parametrize("renderer", ["dinucleotide_skew", "dinucleotide_content"])
def test_one_circle_draws_every_record_from_one_deviation_baseline_and_scale(renderer: str, monkeypatch) -> None:
    # OV-4408: alpha's windows have GC content 0.6 to 0.7 and GC skew 0.14 to 0.43, beta's 0.1 to 0.4 and -1 to -0.33.
    # Read against one baseline (the mean of every drawn window: about 0.506 and -0.036) alpha's skew and content lie
    # wholly above it and beta's wholly below; each record's own mean put part of each on either side.
    import gbdraw.diagrams.circular.assemble as assemble_module

    calls: list[tuple] = []
    track_ink = assemble_module._record_track_ink

    def capture(axis, slots, sources, labels):
        calls.append((axis, slots, sources, labels))
        return track_ink(axis, slots, sources, labels)

    monkeypatch.setattr(assemble_module, "_record_track_ink", capture)
    records = [
        _skewed_record("alpha", 120_000, ("GGGGCCATAT", "GGGGGCCATA", "GGGGCCCATA")),
        _skewed_record("beta", 80_000, ("CATATATATA", "CCGATATATA", "CCCGATATAT")),
    ]
    drawing = build_circular_multi_diagram(
        records,
        options=CircularDiagramOptions(
            config_overrides={"canvas.show_skew": True, "objects.gc_content.mode": "deviation"}
        ),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )
    alpha, beta = _slot_groups(drawing.tostring(), renderer)
    (alpha_base, alpha_radii), (beta_base, beta_radii) = _series_radii(alpha), _series_radii(beta)
    assert alpha_base == pytest.approx(beta_base)
    tolerance = 1e-3
    assert min(alpha_radii) >= alpha_base - tolerance and max(alpha_radii) > alpha_base + 1
    assert max(beta_radii) <= beta_base + tolerance and min(beta_radii) < beta_base - 1
    # The centre definition check reads the track's paint through its own channel (``CircularTrackInkSources``),
    # not the drawn group: that paint spans what each record draws, widened by the same stroke pad on both sides.
    # The SVG writes radii to about 1e-3 px.
    for record_id, radii in (("alpha", alpha_radii), ("beta", beta_radii)):
        inner, outer = _series_ink_extent(track_ink, calls, record_id, renderer)
        below, above = min(radii) - inner, outer - max(radii)
        assert below == pytest.approx(above, abs=0.01) and below > -0.01, (record_id, inner, outer)


def _skewed_circle(monkeypatch, overrides: dict[str, object]) -> tuple[str, list]:
    """The one-circle SVG of the two skewed records of the deviation tests drawn with ``overrides``, and each
    record's ``skew_df`` frame at the window and step the circle reads."""

    import gbdraw.api.diagram as diagram_module
    from gbdraw.analysis.skew import skew_df

    windows: list[tuple[int, int]] = []
    drawing = diagram_module._one_circle_drawing

    def capture(inputs, dinucleotide, window, step, *rest):
        windows.append((window, step))
        return drawing(inputs, dinucleotide, window, step, *rest)

    monkeypatch.setattr(diagram_module, "_one_circle_drawing", capture)
    records = [
        _skewed_record("alpha", 120_000, ("GGGGCCATAT", "GGGGGCCATA", "GGGGCCCATA")),
        _skewed_record("beta", 80_000, ("CATATATATA", "CCGATATATA", "CCCGATATAT")),
    ]
    svg = build_circular_multi_diagram(
        records,
        options=CircularDiagramOptions(config_overrides={"canvas.show_skew": True, **overrides}),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    ).tostring()
    ((window, step),) = set(windows)
    return svg, [skew_df(record, window, step, "GC", circular=False) for record in records]


@pytest.mark.parametrize(
    ("renderer", "column", "baseline"), [("dinucleotide_skew", "GC skew", 0.0), ("dinucleotide_content", "GC content", 0.5)]
)
def test_one_circle_draws_every_record_about_a_set_baseline_on_one_scale(
    renderer: str, column: str, baseline: float, monkeypatch
) -> None:
    # D-99: a set baseline (skew 0, content 50 %) is common to the circle, and so is the scale: alpha's windows lie
    # wholly above it and beta's wholly below, and each record's farthest window lies as far from the baseline,
    # against the other's, as its value does. With each record's own scale both would reach the band's edge.
    svg, frames = _skewed_circle(
        monkeypatch,
        {"objects.gc_content.mode": "deviation", "objects.gc_skew.baseline": 0, "objects.gc_content.baseline": 50},
    )
    alpha, beta = _slot_groups(svg, renderer)
    (alpha_base, alpha_radii), (beta_base, beta_radii) = _series_radii(alpha), _series_radii(beta)
    assert alpha_base == pytest.approx(beta_base)
    tolerance = 1e-3
    assert min(alpha_radii) >= alpha_base - tolerance and max(beta_radii) <= beta_base + tolerance
    farthest = [float((frame[column] - baseline).abs().max()) for frame in frames]
    drawn = [max(alpha_radii) - alpha_base, beta_base - min(beta_radii)]
    assert farthest[0] < farthest[1]
    assert drawn[0] / drawn[1] == pytest.approx(farthest[0] / farthest[1], abs=1e-3)


def test_one_circle_closes_every_gc_content_percent_area_on_the_mean_of_all_drawn_windows(monkeypatch) -> None:
    # D-99: in percent mode the baseline ``mean`` is the mean of the windows of every record on the circle, so alpha
    # (content 0.6 to 0.7) and beta (0.1 to 0.4) close on one radius, where that mean lies between the lowest and
    # the highest window drawn; each record's own mean put each area's foot at its own height.
    import pandas as pd

    svg, frames = _skewed_circle(
        monkeypatch, {"objects.gc_content.mode": "percent", "objects.gc_content.baseline": "mean"}
    )
    alpha, beta = _slot_groups(svg, "dinucleotide_content")
    (alpha_base, alpha_radii), (beta_base, beta_radii) = _series_radii(alpha), _series_radii(beta)
    content = pd.concat([frame["GC content"] for frame in frames], ignore_index=True)
    lowest, highest = min(beta_radii), max(alpha_radii)
    expected = lowest + (content.mean() - content.min()) / (content.max() - content.min()) * (highest - lowest)
    assert alpha_base == pytest.approx(beta_base)
    assert alpha_base == pytest.approx(expected, abs=0.01)
