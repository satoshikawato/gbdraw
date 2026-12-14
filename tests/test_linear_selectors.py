from __future__ import annotations

import random
import re
import xml.etree.ElementTree as ET
from collections.abc import Callable
from pathlib import Path
from typing import cast

import pytest
from svgwrite import Drawing
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

import gbdraw.linear as linear_cli_module
import gbdraw.api.request_render as request_render_module
from gbdraw.exceptions import ValidationError

INPUT_MG1655 = Path(__file__).parent / "test_inputs" / "MG1655.gbk"
SVG_NS = {"svg": "http://www.w3.org/2000/svg"}


def _find_record_group(
    root: ET.Element,
    record_id: str,
    record_index: int,
) -> ET.Element | None:
    return next(
        (
            group
            for group in root.findall(".//svg:g", SVG_NS)
            if group.attrib.get("data-gbdraw-record-id") == record_id
            and group.attrib.get("data-gbdraw-record-index") == str(record_index)
        ),
        None,
    )


def _extract_group_translate_y(root: ET.Element, group_id: str) -> float:
    group = root.find(f".//svg:g[@id='{group_id}']", SVG_NS)
    assert group is not None
    transform = group.attrib.get("transform", "")
    translations = re.findall(
        r"translate\(\s*[-+0-9.eE]+(?:px)?[\s,]+([-+0-9.eE]+)(?:px)?\s*\)",
        transform,
    )
    assert translations
    return sum(float(value) for value in translations)


def _extract_group_font_sizes(root: ET.Element, group_id: str) -> list[float]:
    group = root.find(f".//svg:g[@id='{group_id}']", SVG_NS)
    assert group is not None
    sizes: list[float] = []
    for text in group.findall(".//svg:text", SVG_NS):
        raw_size = text.attrib.get("font-size")
        if raw_size is None:
            continue
        try:
            sizes.append(float(raw_size))
        except ValueError:
            continue
    return sizes


def _extract_group_texts(root: ET.Element, group_id: str) -> list[str]:
    group = root.find(f".//svg:g[@id='{group_id}']", SVG_NS)
    assert group is not None
    texts: list[str] = []
    for text in group.findall(".//svg:text", SVG_NS):
        rendered = "".join(text.itertext()).strip()
        if rendered:
            texts.append(rendered)
    return texts


def _extract_definition_vertical_bounds(root: ET.Element, group_id: str) -> tuple[float, float]:
    group = root.find(f".//svg:g[@id='{group_id}']", SVG_NS)
    assert group is not None
    group_y = _extract_group_translate_y(root, group_id)
    min_top: float | None = None
    max_bottom: float | None = None
    for text in group.findall(".//svg:text", SVG_NS):
        raw_y = text.attrib.get("y")
        raw_font_size = text.attrib.get("font-size")
        assert raw_y is not None
        assert raw_font_size is not None
        y_pos = float(raw_y)
        font_size = float(raw_font_size)
        top = y_pos - (0.5 * font_size)
        bottom = y_pos + (0.5 * font_size)
        min_top = top if min_top is None else min(min_top, top)
        max_bottom = bottom if max_bottom is None else max(max_bottom, bottom)
    assert min_top is not None
    assert max_bottom is not None
    return group_y + min_top, group_y + max_bottom


def _extract_group_italic_tspan_texts(root: ET.Element, group_id: str) -> list[str]:
    group = root.find(f".//svg:g[@id='{group_id}']", SVG_NS)
    assert group is not None
    return [
        "".join(tspan.itertext()).strip()
        for tspan in group.findall(".//svg:tspan[@font-style='italic']", SVG_NS)
        if "".join(tspan.itertext()).strip()
    ]


def _write_multi_record_gbk(path: Path) -> dict[str, int]:
    rec_a_len = 1234
    rec_b_len = 567

    rec_a = SeqRecord(
        Seq("A" * rec_a_len),
        id="RecA",
        name="RecA",
        description="Record A",
    )
    rec_a.annotations["molecule_type"] = "DNA"
    rec_a.features = [
        SeqFeature(
            FeatureLocation(0, rec_a_len),
            type="source",
            qualifiers={
                "organism": ["Organism alpha"],
                "strain": ["Strain A"],
                "chromosome": ["1"],
            },
        ),
        SeqFeature(FeatureLocation(0, 120), type="CDS"),
    ]

    rec_b = SeqRecord(
        Seq("T" * rec_b_len),
        id="RecB",
        name="RecB",
        description="Record B",
    )
    rec_b.annotations["molecule_type"] = "DNA"
    rec_b.features = [
        SeqFeature(
            FeatureLocation(0, rec_b_len),
            type="source",
            qualifiers={
                "organism": ["Organism beta"],
                "strain": ["Strain B"],
                "plasmid": ["pRecB"],
            },
        ),
        SeqFeature(FeatureLocation(0, 80), type="CDS"),
    ]

    SeqIO.write([rec_a, rec_b], path, "genbank")
    return {"RecA": rec_a_len, "RecB": rec_b_len}


@pytest.mark.linear
def test_linear_cli_records_table_regions_follow_sorted_rows(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    table = tmp_path / "records.tsv"
    table.write_text(
        "gbk\tregion\torder\n"
        "b.gbk\t201-400\t2\n"
        "a.gbk\t1-100\t1\n",
        encoding="utf-8",
    )
    source_records = {
        "a.gbk": SeqRecord(Seq("A" * 500), id="record_a"),
        "b.gbk": SeqRecord(Seq("T" * 500), id="record_b"),
    }
    captured: dict[str, object] = {}

    def fake_load(paths, *_args, **_kwargs):
        return [source_records[Path(paths[0]).name]]

    def fake_build(records, **_kwargs):
        captured["records"] = records
        return Drawing(filename=str(tmp_path / "linear.svg"))

    monkeypatch.setattr(request_render_module, "load_gbks", fake_load)
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)
    monkeypatch.setattr(
        request_render_module,
        "build_linear_diagram_result",
        fake_build,
    )
    linear_cli_module.linear_main(
        [
            "--records_table",
            str(table),
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    records = captured["records"]
    assert [record.id for record in records] == ["record_a", "record_b"]
    assert [len(record.seq) for record in records] == [100, 200]


@pytest.mark.linear
def test_linear_cli_rejects_qualified_records_table_region_before_rendering(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    table = tmp_path / "records.tsv"
    table.write_text("gbk\tregion\na.gbk\trecord_b:1-10\n", encoding="utf-8")
    rendered = False

    def fake_render(*_args, **_kwargs):
        nonlocal rendered
        rendered = True

    monkeypatch.setattr(linear_cli_module, "render_request", fake_render)

    with pytest.raises(ValidationError, match=rf"{table}.*row 2, column 'region'"):
        linear_cli_module.linear_main(["--records_table", str(table), "-f", "svg"])
    assert rendered is False


@pytest.mark.linear
def test_linear_record_id_and_label(tmp_path: Path, gbdraw_runner) -> None:
    gbk_path = tmp_path / "multi_records.gbk"
    lengths = _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_record_id_label",
        tmp_path,
        extra_args=["--record_id", "RecB", "--record_label", "CustomLabel", "--legend", "none"],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    svg_content = svg_path.read_text()
    assert "CustomLabel" in svg_content
    assert f"{lengths['RecB']:,} bp" in svg_content
    assert f"{lengths['RecA']:,} bp" not in svg_content


@pytest.mark.linear
def test_linear_region_crop_with_record_selector(tmp_path: Path, gbdraw_runner) -> None:
    gbk_path = tmp_path / "multi_records_region.gbk"
    lengths = _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_region_crop",
        tmp_path,
        extra_args=["--region", "RecA:1-200", "--legend", "none"],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    svg_content = svg_path.read_text()
    assert "1-200" in svg_content
    assert "200 bp" not in svg_content
    assert f"{lengths['RecB']:,} bp" in svg_content
    assert f"{lengths['RecA']:,} bp" not in svg_content


@pytest.mark.linear
def test_linear_region_crop_with_file_prefix(tmp_path: Path, gbdraw_runner) -> None:
    gbk_path = tmp_path / "multi_records_fileprefix.gbk"
    lengths = _write_multi_record_gbk(gbk_path)
    file_selector = gbk_path.name

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_region_fileprefix",
        tmp_path,
        extra_args=["--region", f"{file_selector}:RecA:1-200:rc", "--legend", "none"],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    assert "reverse complement" in output
    svg_content = svg_path.read_text()
    assert "200-1" in svg_content
    assert "200 bp" not in svg_content
    assert f"{lengths['RecB']:,} bp" in svg_content
    assert f"{lengths['RecA']:,} bp" not in svg_content


def _resolved_window(record_input, record_options=None) -> SeqRecord:
    from gbdraw.api.record_planning import resolve_record_inputs

    return resolve_record_inputs(
        (record_input,),
        record_options=record_options,
        gff_candidate_features=None,
        gff_keep_all_features=True,
    ).records[0]


def test_reverse_complement_applies_after_region_crop_in_every_spelling() -> None:
    from gbdraw.api.requests import (
        InMemoryRecordSource,
        RecordCardinality,
        RecordCollectionOptions,
        RecordInput,
        RecordPresentation,
    )
    from gbdraw.io.regions import parse_region_spec

    # Not periodic, so reversing before the crop would give another window.
    rng = random.Random(1279)
    source = SeqRecord(
        Seq("".join(rng.choice("ACGT") for _ in range(60))),
        id="RecA",
        annotations={"molecule_type": "DNA"},
    )
    source.features = [SeqFeature(FeatureLocation(12, 18, strand=1), type="CDS")]
    reverse = RecordPresentation(reverse_complement=True)

    def record_input(**kwargs) -> RecordInput:
        return RecordInput(
            source=InMemoryRecordSource(source),
            cardinality=RecordCardinality.EXACTLY_ONE,
            **kwargs,
        )

    windows = {
        "region rc": _resolved_window(record_input(region=parse_region_spec("11-40:rc"))),
        "region + presentation": _resolved_window(
            record_input(region=parse_region_spec("11-40"), presentation=reverse)
        ),
        "collection region + presentation": _resolved_window(
            record_input(presentation=reverse),
            RecordCollectionOptions(regions=(parse_region_spec("#1:11-40"),)),
        ),
        # D-PYB-1: an rc collection region (the CLI --region) with the
        # presentation flag reverses once; a record's own region refuses both.
        "collection region rc + presentation": _resolved_window(
            record_input(presentation=reverse),
            RecordCollectionOptions(regions=(parse_region_spec("#1:11-40:rc"),)),
        ),
    }
    expected = str(source.seq[10:40].reverse_complement())
    assert expected != str(source.seq.reverse_complement()[10:40])
    for spelling, window in windows.items():
        assert str(window.seq) == expected, spelling
        assert [
            (int(feature.location.start), int(feature.location.end), feature.location.strand)
            for feature in window.features
            if feature.type == "CDS"
        ] == [(22, 28, -1)], spelling


@pytest.mark.linear
def test_linear_cli_reverse_complement_flag_crops_the_region_first(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_region_rc.gbk"
    _write_multi_record_gbk(gbk_path)
    svgs = []
    for name, region_args in (
        ("flag", ["--region", "RecA:101-400", "--reverse_complement", "1"]),
        ("suffix", ["--region", "RecA:101-400:rc"]),
        ("both", ["--region", "#1:101-400:rc", "--reverse_complement", "1"]),  # D-PYB-1: once
    ):
        returncode, output, svg_path = gbdraw_runner.run(
            "linear",
            [gbk_path],
            f"linear_region_rc_{name}",
            tmp_path,
            extra_args=["--record_id", "RecA", *region_args, "--legend", "none"],
        )
        assert returncode == 0, f"gbdraw failed: {output}"
        svgs.append(svg_path.read_text().replace(f"linear_region_rc_{name}", "OUT"))
    assert "400-101" in svgs[0]
    assert svgs[0] == svgs[1] == svgs[2]


@pytest.mark.parametrize(
    ("reverse", "comparison", "warned"),
    [("1", True, True), ("0", True, False), ("1", False, False)],
)
def test_legacy_replay_warns_when_a_reversed_region_has_stored_comparisons(
    reverse: str, comparison: bool, warned: bool, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
) -> None:
    """N-1: a Session 27-30 replay that crops and reverses a record with comparisons now
    draws another window (OV-1279), while its stored matches still load."""
    from types import SimpleNamespace

    from gbdraw.cli_utils.session import SessionCliRequest
    from gbdraw.session import SessionDocument

    inputs = Path(__file__).resolve().parent / "test_inputs"
    args = [
        "--gbk", str(inputs / "AP027078.gb"), str(inputs / "AP027131.gb"),
        "--region", "#1:1-5000", "--reverse_complement", reverse, "-o", "out",
    ]
    if comparison:
        args += ["-b", str(inputs / "AP027078_AP027131.tblastx.out")]
    spec = SimpleNamespace(args=args, cli_invocation_args=args, file_bindings=(), file_names={})
    monkeypatch.setattr(linear_cli_module, "session_to_cli_args", lambda *_, **__: spec)
    monkeypatch.setattr(linear_cli_module, "run_linear_from_namespace", lambda _, **__: None)
    monkeypatch.setattr(linear_cli_module, "save_session_sidecar_if_requested", lambda **_: None)
    request = SessionCliRequest(
        session_path="stored.gbdraw", output=None, format=None,
        overwrite=False, save_session=False, session_output=None,
    )
    document = cast("SessionDocument", SimpleNamespace(_data={}, drawings=(), resources=SimpleNamespace(sources={})))
    linear_cli_module.replay_legacy_session(document, request)
    assert ("re-run the comparison" in caplog.text) is warned


@pytest.mark.linear
def test_linear_reverse_complement_flag(tmp_path: Path, gbdraw_runner) -> None:
    gbk_path = tmp_path / "multi_records_rc.gbk"
    _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_reverse_complement",
        tmp_path,
        extra_args=["--record_id", "RecA", "--reverse_complement", "true", "--legend", "none"],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    assert "Reverse complemented 1 record(s)." in output
    assert svg_path.exists()


@pytest.mark.linear
def test_linear_reverse_complement_without_region_keeps_length_label(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_rc_length.gbk"
    lengths = _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_reverse_complement_keeps_length",
        tmp_path,
        extra_args=["--record_id", "RecA", "--reverse_complement", "true", "--legend", "none"],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    svg_content = svg_path.read_text()
    assert f"{lengths['RecA']:,} bp" in svg_content
    assert "1234-1" not in svg_content


@pytest.mark.linear
def test_linear_region_ruler_on_axis_uses_absolute_coordinates(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_region_axis.gbk"
    _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_region_axis_coords",
        tmp_path,
        extra_args=[
            "--record_id",
            "RecA",
            "--region",
            "RecA:101-300",
            "--track_layout",
            "above",
            "--scale_style",
            "ruler",
            "--ruler_on_axis",
            "--scale_interval",
            "100",
            "--legend",
            "none",
        ],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    svg_content = svg_path.read_text(encoding="utf-8")
    assert 'id="length_bar"' not in svg_content
    assert "101 bp" not in svg_content
    assert "300 bp" not in svg_content
    assert "200 bp" in svg_content


@pytest.mark.linear
def test_linear_region_ruler_on_axis_rc_labels_descend_left_to_right(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_region_axis_rc.gbk"
    _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_region_axis_coords_rc",
        tmp_path,
        extra_args=[
            "--record_id",
            "RecA",
            "--region",
            "RecA:101-300:rc",
            "--track_layout",
            "above",
            "--scale_style",
            "ruler",
            "--ruler_on_axis",
            "--scale_interval",
            "50",
            "--legend",
            "none",
        ],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    svg_content = svg_path.read_text(encoding="utf-8")
    assert 'id="length_bar"' not in svg_content
    assert "300 bp" not in svg_content
    assert "101 bp" not in svg_content
    assert "250 bp" in svg_content
    assert "200 bp" in svg_content
    assert "150 bp" in svg_content
    assert svg_content.index("250 bp") < svg_content.index("200 bp") < svg_content.index("150 bp")


@pytest.mark.linear
def test_linear_region_ruler_on_axis_uses_span_based_units_for_high_coordinates(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [INPUT_MG1655],
        "linear_region_axis_high_coords",
        tmp_path,
        extra_args=[
            "--region",
            "NC_000913.3:1028779-1035047",
            "--track_layout",
            "above",
            "--scale_style",
            "ruler",
            "--ruler_on_axis",
            "--legend",
            "none",
        ],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    svg_content = svg_path.read_text(encoding="utf-8")
    assert 'id="length_bar"' not in svg_content
    assert re.search(r">\d+(?:\.\d+)? kbp<", svg_content) is not None
    assert "Mbp" not in svg_content


@pytest.mark.linear
def test_linear_plot_title_drawn_once_and_coexists_with_record_labels(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_plot_title.gbk"
    _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_plot_title_with_labels",
        tmp_path,
        extra_args=[
            "--plot_title",
            "Global Plot Title",
            "--record_label",
            "Record A Label",
            "--record_label",
            "Record B Label",
            "--legend",
            "none",
        ],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    svg_content = svg_path.read_text(encoding="utf-8")
    root = ET.fromstring(svg_content)
    plot_title_groups = root.findall(".//svg:g[@id='plot_title']", SVG_NS)
    assert len(plot_title_groups) == 1
    assert "Global Plot Title" in "".join(plot_title_groups[0].itertext())
    assert "Record A Label" in svg_content
    assert "Record B Label" in svg_content
    assert _find_record_group(root, "RecA", 0) is not None
    assert _find_record_group(root, "RecB", 1) is not None


@pytest.mark.linear
def test_linear_plot_title_position_changes_vertical_location(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_plot_title_position.gbk"
    _write_multi_record_gbk(gbk_path)

    y_positions: dict[str, float] = {}
    for position in ("top", "center", "bottom"):
        returncode, output, svg_path = gbdraw_runner.run(
            "linear",
            [gbk_path],
            f"linear_plot_title_{position}",
            tmp_path,
            extra_args=[
                "--plot_title",
                "Position Test",
                "--plot_title_position",
                position,
                "--legend",
                "none",
            ],
        )
        assert returncode == 0, f"gbdraw failed: {output}"
        root = ET.fromstring(svg_path.read_text(encoding="utf-8"))
        y_positions[position] = _extract_group_translate_y(root, "plot_title")

    assert y_positions["top"] < y_positions["center"] < y_positions["bottom"]


@pytest.mark.linear
def test_linear_record_label_adds_top_line_without_hiding_accession(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_definition_stack.gbk"
    lengths = _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_definition_record_label_stack",
        tmp_path,
        extra_args=["--record_id", "RecB", "--record_label", "CustomLabel", "--legend", "none"],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    root = ET.fromstring(svg_path.read_text(encoding="utf-8"))
    assert _find_record_group(root, "RecB", 0) is not None
    assert root.find(".//svg:g[@id='RecB_definition']", SVG_NS) is not None
    assert _extract_group_texts(root, "RecB_definition") == ["CustomLabel", "RecB", f"{lengths['RecB']:,} bp"]


@pytest.mark.linear
def test_linear_record_subtitle_renders_between_label_and_accession(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_definition_subtitle.gbk"
    lengths = _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_definition_record_subtitle_stack",
        tmp_path,
        extra_args=[
            "--record_id",
            "RecB",
            "--record_label",
            "CustomLabel",
            "--record_subtitle",
            "Neomycin biosynthetic gene cluster",
            "--legend",
            "none",
        ],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    root = ET.fromstring(svg_path.read_text(encoding="utf-8"))
    assert _extract_group_texts(root, "RecB_definition") == [
        "CustomLabel",
        "Neomycin biosynthetic gene cluster",
        "RecB",
        f"{lengths['RecB']:,} bp",
    ]


@pytest.mark.linear
def test_linear_record_subtitle_preserves_mixed_content_italics(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_definition_subtitle_italic.gbk"
    lengths = _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_definition_record_subtitle_italic",
        tmp_path,
        extra_args=[
            "--record_id",
            "RecA",
            "--record_label",
            "Top Label",
            "--record_subtitle",
            "A <i>neo</i> cluster",
            "--legend",
            "none",
        ],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    root = ET.fromstring(svg_path.read_text(encoding="utf-8"))
    assert _extract_group_texts(root, "RecA_definition") == [
        "Top Label",
        "A neo cluster",
        "RecA",
        f"{lengths['RecA']:,} bp",
    ]
    assert _extract_group_italic_tspan_texts(root, "RecA_definition") == ["neo"]


@pytest.mark.linear
def test_linear_definition_replicon_hidden_by_default_and_shown_on_request(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_replicon.gbk"
    lengths = _write_multi_record_gbk(gbk_path)

    default_returncode, default_output, default_svg = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_definition_replicon_default",
        tmp_path,
        extra_args=["--legend", "none"],
    )
    assert default_returncode == 0, f"gbdraw failed: {default_output}"
    default_root = ET.fromstring(default_svg.read_text(encoding="utf-8"))
    assert _extract_group_texts(default_root, "RecA_definition_record_1") == ["RecA", f"{lengths['RecA']:,} bp"]
    assert _extract_group_texts(default_root, "RecB_definition_record_2") == ["RecB", f"{lengths['RecB']:,} bp"]

    show_returncode, show_output, show_svg = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_definition_replicon_shown",
        tmp_path,
        extra_args=["--show_replicon", "--legend", "none"],
    )
    assert show_returncode == 0, f"gbdraw failed: {show_output}"
    show_root = ET.fromstring(show_svg.read_text(encoding="utf-8"))
    assert _extract_group_texts(show_root, "RecA_definition_record_1") == ["Chromosome 1", "RecA", f"{lengths['RecA']:,} bp"]
    assert _extract_group_texts(show_root, "RecB_definition_record_2") == ["pRecB", "RecB", f"{lengths['RecB']:,} bp"]


@pytest.mark.linear
@pytest.mark.parametrize(
    ("extra_args", "expected_texts"),
    [
        (["--hide_accession"], ["Top Label", "101-200"]),
        (["--hide_length"], ["Top Label", "RecA"]),
    ],
)
def test_linear_definition_hide_flags_preserve_other_lines_and_region_coordinates(
    tmp_path: Path,
    gbdraw_runner,
    extra_args: list[str],
    expected_texts: list[str],
) -> None:
    gbk_path = tmp_path / "multi_records_hide_flags.gbk"
    _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_definition_hide_flags",
        tmp_path,
        extra_args=[
            "--record_id",
            "RecA",
            "--record_label",
            "Top Label",
            "--region",
            "RecA:101-200",
            "--legend",
            "none",
            *extra_args,
        ],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    root = ET.fromstring(svg_path.read_text(encoding="utf-8"))
    assert _extract_group_texts(root, "RecA_definition") == expected_texts


@pytest.mark.linear
def test_linear_definition_group_ids_are_unique_and_multi_line_blocks_do_not_overlap(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_definition_spacing.gbk"
    lengths = _write_multi_record_gbk(gbk_path)

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_definition_spacing",
        tmp_path,
        extra_args=[
            "--record_label",
            "Label A",
            "--record_label",
            "Label B",
            "--show_replicon",
            "--legend",
            "none",
        ],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    root = ET.fromstring(svg_path.read_text(encoding="utf-8"))
    assert _find_record_group(root, "RecA", 0) is not None
    assert _find_record_group(root, "RecB", 1) is not None
    assert root.find(".//svg:g[@id='RecA_definition_record_1']", SVG_NS) is not None
    assert root.find(".//svg:g[@id='RecB_definition_record_2']", SVG_NS) is not None
    assert _extract_group_texts(root, "RecA_definition_record_1") == ["Label A", "Chromosome 1", "RecA", f"{lengths['RecA']:,} bp"]
    assert _extract_group_texts(root, "RecB_definition_record_2") == ["Label B", "pRecB", "RecB", f"{lengths['RecB']:,} bp"]

    rec_a_top, rec_a_bottom = _extract_definition_vertical_bounds(root, "RecA_definition_record_1")
    rec_b_top, _rec_b_bottom = _extract_definition_vertical_bounds(root, "RecB_definition_record_2")
    assert rec_a_bottom < rec_b_top


@pytest.mark.linear
def test_linear_plot_title_font_size_default_and_override(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_plot_title_size.gbk"
    _write_multi_record_gbk(gbk_path)

    default_returncode, default_output, default_svg = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_plot_title_default_size",
        tmp_path,
        extra_args=["--plot_title", "Default Size", "--legend", "none"],
    )
    assert default_returncode == 0, f"gbdraw failed: {default_output}"
    default_root = ET.fromstring(default_svg.read_text(encoding="utf-8"))
    default_sizes = _extract_group_font_sizes(default_root, "plot_title")
    assert default_sizes == [32.0]

    override_returncode, override_output, override_svg = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_plot_title_override_size",
        tmp_path,
        extra_args=[
            "--plot_title",
            "Override Size",
            "--plot_title_font_size",
            "40",
            "--legend",
            "none",
        ],
    )
    assert override_returncode == 0, f"gbdraw failed: {override_output}"
    override_root = ET.fromstring(override_svg.read_text(encoding="utf-8"))
    override_sizes = _extract_group_font_sizes(override_root, "plot_title")
    assert override_sizes == [40.0]


@pytest.mark.linear
def test_linear_plot_title_keeps_plain_text_around_inline_italics(
    tmp_path: Path,
    gbdraw_runner,
) -> None:
    gbk_path = tmp_path / "multi_records_plot_title_mixed_content.gbk"
    _write_multi_record_gbk(gbk_path)
    plot_title = (
        "Erythromycin A biosynthetic gene cluster from "
        "<i>Saccharopolyspora erythraea</i>"
    )

    returncode, output, svg_path = gbdraw_runner.run(
        "linear",
        [gbk_path],
        "linear_plot_title_mixed_content",
        tmp_path,
        extra_args=[
            "--plot_title",
            plot_title,
            "--legend",
            "none",
        ],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    root = ET.fromstring(svg_path.read_text(encoding="utf-8"))
    plot_title_group = root.find(".//svg:g[@id='plot_title']", SVG_NS)
    assert plot_title_group is not None
    assert "".join(plot_title_group.itertext()) == "Erythromycin A biosynthetic gene cluster from Saccharopolyspora erythraea"
    assert _extract_group_italic_tspan_texts(root, "plot_title") == ["Saccharopolyspora erythraea"]


def test_web_helpers_crop_before_reverse_complementing(tmp_path: Path) -> None:
    """N-2: the Web helpers and Session re-reads use the planner's order (OV-1279)."""
    import json

    from gbdraw.web_support.feature_metadata import (
        extract_features_from_genbank_payload,
        extract_features_from_gff_fasta_payload,
    )

    rng = random.Random(350)
    sequence = "".join(rng.choice("ACGT") for _ in range(90))
    record = SeqRecord(Seq(sequence), id="RecA", annotations={"molecule_type": "DNA"})
    record.features = [SeqFeature(FeatureLocation(14, 29, strand=1), type="CDS", qualifiers={"locus_tag": ["a"]})]
    gb_path = tmp_path / "rec.gb"
    SeqIO.write([record], gb_path, "genbank")
    fasta_path = tmp_path / "rec.fa"
    fasta_path.write_text(f">RecA\n{sequence}\n", encoding="utf-8")
    gff_path = tmp_path / "rec.gff3"
    gff_path.write_text("##gff-version 3\nRecA\tt\tCDS\t15\t29\t.\t+\t0\tID=a;locus_tag=a\n", encoding="utf-8")
    helpers_js = (Path(__file__).resolve().parents[1] / "gbdraw/web/js/app/python-helpers.js").read_text(encoding="utf-8")
    helpers: dict[str, object] = {}
    exec(helpers_js.split("`", 1)[1].rsplit("`", 1)[0], helpers)
    extract_first_fasta = cast("Callable[..., str]", helpers["extract_first_fasta"])
    load_for_proteins = cast("Callable[..., SeqRecord]", helpers["_load_single_linear_record_for_proteins"])

    def reads(region: str, reverse: str) -> tuple[object, ...]:
        fasta = json.loads(extract_first_fasta(str(gb_path), "genbank", region, None, reverse))
        loaded = load_for_proteins(str(gff_path), "gff", str(fasta_path), region, None, reverse)
        return (
            fasta["fasta"].split("\n", 1)[1],
            str(loaded.seq),
            extract_features_from_genbank_payload(gb_path, region, None, reverse)["features"],
            extract_features_from_gff_fasta_payload(gff_path, fasta_path, region_spec=region, reverse_flag=reverse)["features"],
        )

    flagged = reads("11-70", "1")
    assert flagged == reads("11-70:rc", "0")
    assert flagged[1] == str(Seq(sequence[10:70]).reverse_complement())
    assert flagged[1] != str(Seq(sequence).reverse_complement()[10:70])
