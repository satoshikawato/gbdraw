"""The Overview preset (``--preset overview``, ``gbdraw.api.overview_options``, beginner ``preset="overview"``): a
chromosome-scale figure of coordinate ticks, a feature density track of genes, repeat_region coverage where the figure
has repeat_region features, and GC content in percent at half width, with no features and no labels. The preset is
written into the drawing's settings; a saved Session replays without it."""

from __future__ import annotations

import logging
import zipfile
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.feature_density import FeatureDensityTrack
from gbdraw.exceptions import ValidationError
from gbdraw.features.query import FeatureQuery
from gbdraw.mode_profiles import ONE_CIRCLE_GC_WIDTH_SHARE, resolve_mode_profile_overrides, with_overview_overrides
from gbdraw.tracks.scalars import ScalarSpec


def _record(record_id: str, *, repeats: bool, length: int = 6000, topology: str = "circular") -> SeqRecord:
    record = SeqRecord(Seq("ACGGT" * (length // 5)), id=record_id, name=record_id, description=f"{record_id} record")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = topology
    features = [
        SeqFeature(SimpleLocation(0, length, strand=1), type="source"),
        SeqFeature(SimpleLocation(100, 400, strand=1), type="gene", qualifiers={"gene": ["abcA"]}),
        SeqFeature(SimpleLocation(100, 400, strand=1), type="CDS", qualifiers={"gene": ["abcA"], "product": ["A"]}),
        SeqFeature(SimpleLocation(900, 1300, strand=-1), type="gene", qualifiers={"gene": ["abcB"]}),
    ]
    if repeats:
        features.append(SeqFeature(SimpleLocation(1500, 1600, strand=1), type="repeat_region"))
    record.features = features
    return record


def _gbk(tmp_path: Path, name: str, records: list[SeqRecord]) -> Path:
    path = tmp_path / f"{name}.gbk"
    SeqIO.write(records, path, "genbank")
    return path


def _run(mode: str, argv: list[str]):
    """Parse a command line and draw it; return the run's result (its canonical request and SVGs)."""

    if mode == "circular":
        from gbdraw.circular import _get_args, run_circular_from_namespace

        return run_circular_from_namespace(_get_args(argv))
    from gbdraw.linear import _get_args as linear_args, run_linear_from_namespace

    return run_linear_from_namespace(linear_args(argv))


def _slot_rows(slots) -> list[tuple[str, str, str | None]]:
    from gbdraw.tracks.circular import CircularTrackSlot

    rows = []
    for slot in slots:
        size = slot.width if isinstance(slot, CircularTrackSlot) else slot.height
        rows.append((slot.id, str(slot.renderer), None if size is None else f"{size.value:.6g}{size.unit}"))
    return rows


def _tracks_of(options) -> list[str]:
    return [f"{track.id}:{track.query.feature_type}:{track.metric}:{track.empty}" for track in options.feature_density_tracks]


# --- (1) the stack, the tracks and the config ---------------------------------------------------------------------


def test_circular_overview_writes_the_stack_tracks_and_settings(tmp_path: Path) -> None:
    gbk = _gbk(tmp_path, "yeastlike", [_record("chrI", repeats=True), _record("chrII", repeats=False)])
    result = _run("circular", ["--gbk", str(gbk), "-o", str(tmp_path / "ov"), "-f", "svg", "--preset", "overview"])
    options = result.canonical_request.options
    share = 0.19 * 1.0 * ONE_CIRCLE_GC_WIDTH_SHARE
    assert _slot_rows(options.tracks.circular_track_slots) == [
        ("ticks", "ticks", None),
        ("density_genes", "feature_density", None),
        ("density_repeats", "feature_density", None),
        ("gc_content", "dinucleotide_content", f"{share:.6g}factor"),
    ]
    assert _tracks_of(options) == ["genes:gene:count:draw", "repeats:repeat_region:coverage:omit"]
    assert options.feature_density_tracks[1].color == "#d8903f"
    config = options.config
    assert config.canvas.show_skew is False
    assert config.canvas.show_gc is True
    assert config.objects.gc_content.mode == "percent"
    assert config.labels.circular.scope == "none"
    svgs = [path.read_text() for path in sorted(tmp_path.glob("ov*.svg"))]
    assert len(svgs) == 2
    # chrI has a repeat_region, chrII none (empty=omit): the repeats ring is drawn on chrI's figure only.
    assert ["density_repeats" in svg for svg in svgs] == [True, False]
    assert all("density_genes" in svg for svg in svgs)


def test_linear_overview_writes_the_stack_tracks_and_settings(tmp_path: Path) -> None:
    gbk = _gbk(tmp_path, "lin", [_record("chrI", repeats=True, topology="linear"), _record("chrII", repeats=False, topology="linear")])
    result = _run("linear", ["--gbk", str(gbk), "-o", str(tmp_path / "ov"), "-f", "svg", "--preset", "overview"])
    options = result.canonical_request.options
    assert _slot_rows(options.tracks.linear_track_slots) == [
        ("density_genes", "feature_density", None),
        ("density_repeats", "feature_density", None),
        ("gc_content", "dinucleotide_content", "10px"),
    ]
    assert all(slot.side == "below" for slot in options.tracks.linear_track_slots)
    assert _tracks_of(options) == ["genes:gene:count:draw", "repeats:repeat_region:coverage:omit"]
    config = options.config
    assert config.canvas.show_gc is True and config.canvas.show_skew is False
    assert config.objects.gc_content.mode == "percent"
    assert config.labels.linear.scope == "none"
    assert config.objects.scale.style == "ruler"
    assert config.canvas.linear.ruler_on_axis is True
    assert config.canvas.linear.track_layout == "below"
    assert config.objects.axis.linear.stroke_color == "dimgray"
    svg = (tmp_path / "ov.svg").read_text()
    assert "density_repeats" in svg and "density_genes" in svg


def test_a_figure_without_repeat_region_draws_no_repeats_row(tmp_path: Path) -> None:
    gbk = _gbk(tmp_path, "coli", [_record("chr", repeats=False)])
    _run("circular", ["--gbk", str(gbk), "-o", str(tmp_path / "ov"), "-f", "svg", "--preset", "overview"])
    svg = (tmp_path / "ov.svg").read_text()
    assert "density_genes" in svg and "density_repeats" not in svg


# --- (2) the refusals ---------------------------------------------------------------------------------------------

_STACK_REFUSAL = "--preset overview writes the track stack; leave out {option}, or write the whole stack without --preset."


@pytest.mark.parametrize(
    ("mode", "extra", "option"),
    [
        ("circular", ["--circular_track_slot", "features:features"], "--circular_track_slot"),
        ("circular", ["--circular_track_order", "features,ticks"], "--circular_track_order"),
        ("circular", ["--circular_track_table", "TABLE"], "--circular_track_table"),
        ("circular", ["--feature_width", "20"], "--feature_width"),
        ("circular", ["--depth_width", "20"], "--depth_width"),
        ("circular", ["--gc_content_width", "20"], "--gc_content_width"),
        ("circular", ["--gc_content_radius", "0.5"], "--gc_content_radius"),
        ("circular", ["--gc_skew_width", "20"], "--gc_skew_width"),
        ("circular", ["--gc_skew_radius", "0.4"], "--gc_skew_radius"),
        ("linear", ["--linear_track_slot", "features:features"], "--linear_track_slot"),
        ("linear", ["--linear_track_order", "features,gc_content"], "--linear_track_order"),
        ("linear", ["--linear_track_axis_index", "0"], "--linear_track_axis_index"),
    ],
)
def test_options_that_write_the_stack_are_refused(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], mode: str, extra: list[str], option: str
) -> None:
    gbk = _gbk(tmp_path, "one", [_record("chr", repeats=False)])
    table = tmp_path / "slots.tsv"
    table.write_text("id\trenderer\nfeatures\tfeatures\n")
    extra = [str(table) if word == "TABLE" else word for word in extra]
    with pytest.raises((ValidationError, SystemExit)) as raised:
        _run(mode, ["--gbk", str(gbk), "-o", str(tmp_path / "x"), "-f", "svg", "--preset", "overview", *extra])
    text = str(raised.value) + capsys.readouterr().err
    assert _STACK_REFUSAL.format(option=option) in text


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_session_is_refused_with_the_preset(tmp_path: Path, capsys: pytest.CaptureFixture[str], mode: str) -> None:
    from gbdraw.circular import circular_main
    from gbdraw.linear import linear_main

    main = circular_main if mode == "circular" else linear_main
    with pytest.raises((ValidationError, SystemExit)) as raised:
        main(["--session", str(tmp_path / "s.gbdraw"), "--preset", "overview"])
    text = str(raised.value) + capsys.readouterr().err
    assert "--preset applies to a new drawing; a Session already holds its tracks." in text


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_another_preset_name_is_refused_with_the_choices(tmp_path: Path, capsys: pytest.CaptureFixture[str], mode: str) -> None:
    gbk = _gbk(tmp_path, "one", [_record("chr", repeats=False)])
    with pytest.raises(SystemExit):
        _run(mode, ["--gbk", str(gbk), "-o", str(tmp_path / "x"), "--preset", "chromosome"])
    assert "overview" in capsys.readouterr().err


# --- (3) typed values win; (4) density tracks by id; depth; toggles -----------------------------------------------


def test_typed_values_win_over_the_preset(tmp_path: Path) -> None:
    gbk = _gbk(tmp_path, "lin", [_record("chr", repeats=True, topology="linear")])
    result = _run("linear", [
        "--gbk", str(gbk), "-o", str(tmp_path / "ov"), "-f", "svg", "--preset", "overview",
        "--show_labels", "all", "--gc_content_mode", "deviation", "--scale_style", "bar", "--track_layout", "middle",
    ])
    config = result.canonical_request.options.config
    assert config.labels.linear.scope == "all"
    assert config.objects.gc_content.mode == "deviation"
    assert config.objects.scale.style == "bar"
    assert config.canvas.linear.track_layout == "middle"
    assert config.objects.axis.linear.stroke_color == "lightgray"
    circular = _run("circular", [
        "--gbk", str(gbk), "-o", str(tmp_path / "c"), "-f", "svg", "--preset", "overview", "--labels", "out",
        "--skew", "--gc_content_mode", "deviation",
    ]).canonical_request.options
    assert circular.config.labels.circular.scope == "outer"
    assert circular.config.objects.gc_content.mode == "deviation"
    assert [slot.id for slot in circular.tracks.circular_track_slots][-2:] == ["gc_content", "gc_skew"]


def test_density_tracks_with_the_preset_ids_replace_and_others_are_added(tmp_path: Path) -> None:
    gbk = _gbk(tmp_path, "one", [_record("chr", repeats=True)])
    options = _run("circular", [
        "--gbk", str(gbk), "-o", str(tmp_path / "ov"), "-f", "svg", "--preset", "overview",
        "--feature_density_track", "id=genes", "type=CDS",
        "--feature_density_track", "id=trna", "type=tRNA",
    ]).canonical_request.options
    assert _tracks_of(options) == [
        "genes:CDS:count:draw", "repeats:repeat_region:coverage:omit", "trna:tRNA:count:draw",
    ]
    assert [slot.id for slot in options.tracks.circular_track_slots] == [
        "ticks", "density_genes", "density_repeats", "density_trna", "gc_content",
    ]


def test_hide_scale_and_no_gc_shape_the_stack(tmp_path: Path) -> None:
    gbk = _gbk(tmp_path, "one", [_record("chr", repeats=False)])
    options = _run("circular", [
        "--gbk", str(gbk), "-o", str(tmp_path / "ov"), "-f", "svg", "--preset", "overview", "--hide_scale", "--no-gc",
    ]).canonical_request.options
    assert [slot.id for slot in options.tracks.circular_track_slots] == ["density_genes", "density_repeats"]


# --- (5) a Session replays without the preset ---------------------------------------------------------------------


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_saved_session_replays_without_the_preset(tmp_path: Path, mode: str) -> None:
    from gbdraw.circular import circular_main
    from gbdraw.linear import linear_main

    main = circular_main if mode == "circular" else linear_main
    gbk = _gbk(tmp_path, "one", [_record("chr", repeats=True, topology="linear" if mode == "linear" else "circular")])
    session = tmp_path / "ov.gbdraw"
    main(["--gbk", str(gbk), "-o", str(tmp_path / "ov"), "-f", "svg", "--preset", "overview", "--session_output", str(session)])
    with zipfile.ZipFile(session) as archive:
        texts = [archive.read(name).decode("utf-8", "replace") for name in archive.namelist() if name.endswith(".json")]
    assert texts and not any("overview" in text.lower() for text in texts)
    main(["--session", str(session), "-o", str(tmp_path / "replay"), "-f", "svg"])
    assert (tmp_path / "replay.svg").read_text() == (tmp_path / "ov.svg").read_text()


# --- (6) one circle -----------------------------------------------------------------------------------------------


def test_one_circle_keeps_the_same_half_gc_width(tmp_path: Path) -> None:
    gbk = _gbk(tmp_path, "two", [_record("chrI", repeats=True), _record("chrII", repeats=False)])
    options = _run("circular", [
        "--gbk", str(gbk), "-o", str(tmp_path / "ov"), "-f", "svg", "--preset", "overview", "--one_circle",
    ]).canonical_request.options
    gc = next(slot for slot in options.tracks.circular_track_slots if slot.id == "gc_content")
    assert gc.width == ScalarSpec(0.19 * ONE_CIRCLE_GC_WIDTH_SHARE, "factor")
    assert (tmp_path / "ov.svg").exists()


# --- (7) the topology warning, (8) the INFO line ------------------------------------------------------------------

_TOPOLOGY = "is linear. Are you sure you want to visualize it as circular?"


def test_the_topology_warning_needs_a_features_slot(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    gbk = _gbk(tmp_path, "lin", [_record("chrI", repeats=False, topology="linear"), _record("chrII", repeats=False, topology="linear")])
    with caplog.at_level(logging.INFO):
        _run("circular", ["--gbk", str(gbk), "-o", str(tmp_path / "ov"), "-f", "svg", "--preset", "overview"])
    assert not [r for r in caplog.records if _TOPOLOGY in r.getMessage()]
    no_features = [r.getMessage() for r in caplog.records if "drew no features (no enabled features track slot)" in r.getMessage()]
    assert len(no_features) == 1, no_features
    caplog.clear()
    with caplog.at_level(logging.INFO):
        _run("circular", ["--gbk", str(gbk), "-o", str(tmp_path / "default"), "-f", "svg"])
    assert len([r for r in caplog.records if _TOPOLOGY in r.getMessage()]) == 2


def test_a_batch_of_separate_figures_logs_the_no_features_line_once(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """Two records drawn as two figures (two Results) share one "drew no features" line, written once at the end."""

    gbk = _gbk(tmp_path, "two", [_record("chrI", repeats=False), _record("chrII", repeats=False)])
    with caplog.at_level(logging.INFO):
        _run("circular", ["--gbk", str(gbk), "-o", str(tmp_path / "ov"), "-f", "svg", "--preset", "overview"])
    assert sorted(path.name for path in tmp_path.glob("ov*.svg")) == ["ov_1.svg", "ov_2.svg"]
    no_features = [r.getMessage() for r in caplog.records if "drew no features" in r.getMessage()]
    assert no_features == ["2 records: drew no features (no enabled features track slot)."]


# --- (9) Python: overview_options = the command line; the beginner preset -----------------------------------------


def test_overview_options_builds_the_command_line_request(tmp_path: Path) -> None:
    from gbdraw.api import CircularDiagramOptions, LinearDiagramOptions, overview_options
    from gbdraw.api.options import resolve_circular_diagram_options, resolve_linear_diagram_options

    for mode, options_type, slots_field in (
        ("circular", CircularDiagramOptions, "circular_track_slots"),
        ("linear", LinearDiagramOptions, "linear_track_slots"),
    ):
        gbk = _gbk(tmp_path, mode, [_record("chr", repeats=True, topology="linear" if mode == "linear" else "circular")])
        cli = _run(mode, ["--gbk", str(gbk), "-o", str(tmp_path / mode), "-f", "svg", "--preset", "overview"]).canonical_request.options
        api = overview_options(options_type())
        resolved = (resolve_circular_diagram_options if mode == "circular" else resolve_linear_diagram_options)(api)
        assert isinstance(api, options_type)
        assert getattr(api.tracks, slots_field) == getattr(cli.tracks, slots_field)
        assert tuple(api.feature_density_tracks) == tuple(cli.feature_density_tracks)
        for path, value in resolve_mode_profile_overrides(mode, with_overview_overrides(mode, None, overview=True)).items():
            head, *rest = path.split(".")
            node = getattr(cli.config, head)
            for part in rest:
                node = getattr(node, part)
            assert node == value, path
            assert resolved.config_overrides[path] == value, path


def test_overview_options_keeps_the_callers_overrides_and_refuses_a_stack() -> None:
    from gbdraw.api import CircularDiagramOptions, CircularRequestTrackOptions, overview_options

    options = overview_options(CircularDiagramOptions(config_overrides={"canvas.show_skew": True}))
    assert options.config_overrides["canvas.show_skew"] is True
    assert [slot.id for slot in options.tracks.circular_track_slots][-1] == "gc_skew"
    given = (FeatureDensityTrack("genes", FeatureQuery("CDS")),)
    assert overview_options(CircularDiagramOptions(feature_density_tracks=given)).feature_density_tracks[0] == given[0]
    with pytest.raises(ValidationError, match="writes the track stack"):
        overview_options(CircularDiagramOptions(tracks=CircularRequestTrackOptions(circular_track_slots=["features:features"])))


def test_the_beginner_preset_draws_the_overview() -> None:
    from gbdraw import CircularOptions, LinearOptions, draw_circular, draw_linear

    record = _record("chr", repeats=True)
    svg = draw_circular([record], options=CircularOptions(preset="overview")).to_svg()
    assert "density_genes" in svg and "density_repeats" in svg
    linear = _record("chr", repeats=False, topology="linear")
    svg = draw_linear([linear], options=LinearOptions(preset="overview")).to_svg()
    assert "density_genes" in svg and "density_repeats" not in svg
    with pytest.raises(ValidationError, match="overview"):
        CircularOptions(preset="chromosome")  # type: ignore[arg-type]


def test_the_preset_values_live_in_the_profile() -> None:
    circular = resolve_mode_profile_overrides("circular", with_overview_overrides("circular", None, overview=True))
    assert circular["canvas.show_skew"] is False and circular["objects.gc_content.mode"] == "percent"
    linear = resolve_mode_profile_overrides("linear", with_overview_overrides("linear", {"objects.scale.style": "bar"}, overview=True))
    assert linear["objects.scale.style"] == "bar"
    assert linear["objects.axis.linear.stroke_color"] == "lightgray"
    assert resolve_mode_profile_overrides("linear", with_overview_overrides("linear", None, overview=True))["objects.axis.linear.stroke_color"] == "dimgray"


# --- (10) a GC height the caller writes is the row height; the refusal sentence; what wins over `config` ----------


def test_a_written_gc_height_is_the_row_height(tmp_path: Path) -> None:
    """``--gc_height`` and a ``config_overrides`` GC height are written by the caller, so they win over the preset's
    half height; a ``config`` the caller passes only sets the usual height the preset halves."""

    from gbdraw.api import LinearDiagramOptions, apply_config_overrides, overview_options

    gbk = _gbk(tmp_path, "lin", [_record("chr", repeats=True, topology="linear")])
    cli = _run("linear", [
        "--gbk", str(gbk), "-o", str(tmp_path / "ov"), "-f", "svg", "--preset", "overview", "--gc_height", "40",
    ]).canonical_request.options
    assert _slot_rows(cli.tracks.linear_track_slots)[-1] == ("gc_content", "dinucleotide_content", "40px")
    api = overview_options(LinearDiagramOptions(config_overrides={"canvas.linear.default_gc_height": 40}))
    assert _slot_rows(api.tracks.linear_track_slots)[-1] == ("gc_content", "dinucleotide_content", "40px")
    config = apply_config_overrides(None, {"canvas.linear.default_gc_height": 30})
    halved = overview_options(LinearDiagramOptions(config=config))
    assert _slot_rows(halved.tracks.linear_track_slots)[-1] == ("gc_content", "dinucleotide_content", "15px")


def test_python_refuses_a_stack_with_the_command_line_sentence() -> None:
    from argparse import Namespace

    from gbdraw import (
        CircularOptions, CircularTrackOptions, LinearOptions, LinearTrackOptions, draw_circular, draw_linear,
    )
    from gbdraw.api import CircularDiagramOptions, CircularRequestTrackOptions, overview_options
    from gbdraw.cli_utils.common import refuse_preset_stack_options

    def sentence(option: str) -> str:
        with pytest.raises(ValidationError) as cli:
            refuse_preset_stack_options(Namespace(preset="overview", given=["x"]), ["--given"])
        return str(cli.value).replace("--given", option)

    with pytest.raises(ValidationError) as api:
        overview_options(CircularDiagramOptions(tracks=CircularRequestTrackOptions(circular_track_slots=["features:features"])))
    assert str(api.value) == sentence("tracks.circular_track_slots")
    for draw, options_type, tracks_type, record in (
        (draw_circular, CircularOptions, CircularTrackOptions, _record("chr", repeats=False)),
        (draw_linear, LinearOptions, LinearTrackOptions, _record("chr", repeats=False, topology="linear")),
    ):
        with pytest.raises(ValidationError) as beginner:
            draw([record], options=options_type(preset="overview", tracks=tracks_type(slots=["features:features"])))
        assert str(beginner.value) == sentence("tracks.slots")


def test_the_preset_is_written_over_a_config_the_caller_passes() -> None:
    """Python's ``config=`` loses to the preset's values (only ``config_overrides`` and the figure size win), and the
    API reference says so."""

    from gbdraw.api import CircularDiagramOptions, apply_config_overrides, overview_options
    from gbdraw.api.options import resolve_circular_diagram_options

    config = apply_config_overrides(None, {"canvas.show_skew": True, "objects.gc_content.mode": "deviation"})
    resolved = resolve_circular_diagram_options(overview_options(CircularDiagramOptions(config=config)))
    drawn = apply_config_overrides(resolved.config, resolved.config_overrides)
    assert drawn.canvas.show_skew is False and drawn.objects.gc_content.mode == "percent"
    reference = (Path(__file__).resolve().parents[1] / "docs" / "REFERENCE" / "python-api.md").read_text(encoding="utf-8")
    section = reference.split("## Chromosome-scale overview", 1)[1].split("\n## ", 1)[0]
    assert "The preset's values are written over a `config` you pass" in " ".join(section.split())
