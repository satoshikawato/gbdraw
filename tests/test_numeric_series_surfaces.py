"""Numeric series settings on every Python surface: the CLI's per-track lists, ``DepthTrackInput``, the beginner
API's ``DepthTrackOptions`` and the canonical request; the per-series axis unit; the global range of a signed series.

Each case goes through the surface a user or a Session reaches (``_get_args``, ``draw_circular``, the request codec,
a whole figure), not through a helper of it.
"""

from __future__ import annotations

import math
import re
from pathlib import Path

import pandas as pd
import pytest

import gbdraw
import gbdraw.circular as circular_cli
import gbdraw.linear as linear_cli
from gbdraw.api import (
    CircularDiagramRequest,
    DepthTrackInput,
    GenBankInputSource,
    RecordInput,
    RenderOutputRequest,
    render_request,
)
from gbdraw.analysis.depth import depth_file_format_of_names
from gbdraw.api.options import CircularDiagramOptions
from gbdraw.cli_utils.common import depth_track_inputs_from_args
from gbdraw.exceptions import ValidationError
from gbdraw.session_request_codec import decode_canonical_request, encode_canonical_request

_INPUTS = Path(__file__).resolve().parent / "test_inputs"
_HMMT = _INPUTS / "HmmtDNA.gbk"
# Every series setting away from its default.
_SETTINGS = dict(
    format="bedgraph",
    agg="max",
    style="line",
    negative_color="#c53030",
    baseline=0.5,
    min_value=-3.0,
    max_value="auto",
    unit="",
)


def _signed_bedgraph(path: Path) -> Path:
    """A log2-ratio-like bedGraph over HmmtDNA (16,569 bp): values from -2.5 to 1.5."""

    rows = ["track type=bedGraph name=ratio"]
    for index, start in enumerate(range(0, 16569, 500)):
        value = 2.0 * math.sin(index / 3.0) - 0.5
        rows.append(f"NC_012920.1\t{start}\t{min(start + 500, 16569)}\t{value:.3f}")
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return path


# --- CLI lists -------------------------------------------------------------------------------------------------------


def _cli_tracks(module, *argv: str) -> tuple[DepthTrackInput, ...] | None:
    return depth_track_inputs_from_args(module._get_args(["--gbk", "x.gb", *argv]))


@pytest.mark.parametrize("module", [circular_cli, linear_cli])
def test_one_cli_value_applies_to_every_track(module) -> None:
    tracks = _cli_tracks(
        module,
        "--depth_track", "a.bg", "--depth_track", "b.bg",
        "--depth_track_format", "bedgraph", "--depth_track_agg", "max", "--depth_track_style", "line",
        "--depth_track_negative_color", "#c53030", "--depth_track_baseline", "0.5",
        "--depth_track_min", "-3", "--depth_track_max", "auto", "--depth_track_unit", "",
    )

    assert tracks == (
        DepthTrackInput(source="a.bg", **_SETTINGS),
        DepthTrackInput(source="b.bg", **_SETTINGS),
    )


@pytest.mark.parametrize("module", [circular_cli, linear_cli])
def test_cli_values_go_to_their_tracks_in_order(module) -> None:
    tracks = _cli_tracks(
        module,
        "--depth_track", "a.tsv", "--depth_track", "b.bed",
        "--depth_track_format", "auto", "bed", "--depth_track_agg", "mean", "sum",
        "--depth_track_style", "area", "line", "--depth_track_baseline", "auto", "mean",
        "--depth_track_min", "-", "auto", "--depth_track_max", "10", "-", "--depth_track_unit", "x", "%",
    )

    assert tracks == (
        DepthTrackInput(source="a.tsv", max_value=10.0),
        DepthTrackInput(
            source="b.bed", format="bed", agg="sum", style="line", baseline="mean", min_value="auto", unit="%"
        ),
    )


def test_cli_series_values_are_checked() -> None:
    with pytest.raises(ValidationError, match="depth_track_units count must be one or equal"):
        _cli_tracks(circular_cli, "--depth_track", "a", "--depth_track", "b", "--depth_track_unit", "x", "y", "z")
    with pytest.raises(SystemExit):
        _cli_tracks(circular_cli, "--depth_track", "a", "--depth_track_baseline", "middle")
    with pytest.raises(SystemExit):
        _cli_tracks(circular_cli, "--depth_track", "a", "--depth_track_style", "bar")


def _refusal(call) -> tuple[str, object]:
    """The message and diagnostic of the error ``call`` raises: the first error of its cause chain with a diagnostic."""

    with pytest.raises(ValidationError) as caught:
        call()
    error: BaseException | None = caught.value
    while error is not None and getattr(error, "diagnostic", None) is None:
        error = error.__cause__
    assert error is not None, caught.value
    return str(error), getattr(error, "diagnostic")


@pytest.mark.parametrize("text", ["0", "-2", "nan", "inf", "x"])
def test_a_per_series_number_is_refused_alike_on_every_surface(tmp_path: Path, text: str) -> None:
    """One rule reads a per-series number (here a large tick interval) wherever it is given as text or a number:
    a finite number > 0, or unset. The low-level list reader took NaN and inf, the CLI's and the beginner API's
    reader inf, and each worded its refusal in its own way (OV-3887)."""

    from gbdraw.analysis.depth_tracks import _expand_track_float_metadata
    from gbdraw.api.record_planning import DepthTrackCliValues, depth_track_inputs_from_cli

    depth = tmp_path / "depth.tsv"
    depth.write_text("NC_012920.1\t1\t5\n")
    surfaces = {
        # The CLI's groups after parsing, as a Session replay reads them too (the parser refuses first, in its words).
        "CLI groups": lambda: depth_track_inputs_from_cli([[str(depth)]], DepthTrackCliValues(large_tick_intervals=[text])),
        "beginner API": lambda: gbdraw.draw_circular(
            gbdraw.read_genbank(_HMMT),
            options=gbdraw.CircularOptions(
                depth_tracks=(gbdraw.DepthTrackOptions(source=depth, large_tick_interval=text),)  # type: ignore[arg-type]
            ),
        ),
        "request option lists": lambda: encode_canonical_request(
            CircularDiagramRequest(
                records=(RecordInput(source=GenBankInputSource(_HMMT)),),
                options=CircularDiagramOptions(depth_track_files=[[str(depth)]], depth_track_large_tick_intervals=[text]),
            )
        ),
        "assembly option lists": lambda: _expand_track_float_metadata(
            [text], track_count=1, field_name="depth_track_large_tick_intervals"
        ),
    }
    expected = (
        "depth_track_large_tick_intervals values must be finite numbers > 0 or auto.",
        {"code": "INPUT_INVALID", "field": "large_tick_interval", "reason": "POSITIVE_OR_AUTO"},
    )

    assert {name: _refusal(call) for name, call in surfaces.items()} == dict.fromkeys(surfaces, expected)


@pytest.mark.parametrize(
    ("module", "option"),
    [
        (circular_cli, "--depth_track_large_tick_interval"),
        (circular_cli, "--depth_track_small_tick_interval"),
        (circular_cli, "--depth_track_tick_font_size"),
        (linear_cli, "--depth_track_large_tick_interval"),
        (linear_cli, "--depth_track_small_tick_interval"),
        (linear_cli, "--depth_track_tick_font_size"),
        (linear_cli, "--depth_track_height"),
    ],
)
@pytest.mark.parametrize("text", ["0", "-2", "nan", "inf", "x"])
def test_the_cli_refuses_a_per_series_number_by_the_same_rule_naming_its_option(
    module, option: str, text: str, capsys: pytest.CaptureFixture[str]
) -> None:
    """The CLI reads each per-series number with the rule every other surface uses and names its own option."""

    assert getattr(module._get_args(["--gbk", "x.gb", f"{option}=auto"]), option[2:]) == ["auto"]
    with pytest.raises(SystemExit):
        module._get_args(["--gbk", "x.gb", f"{option}={text}"])
    assert f"{option} values must be finite numbers > 0 or auto" in capsys.readouterr().err


@pytest.mark.parametrize("module", [circular_cli, linear_cli])
def test_the_global_depth_range_may_be_negative_except_on_a_log_scale(
    module, capsys: pytest.CaptureFixture[str]
) -> None:
    def validated(*argv: str) -> None:
        args = module._get_args(["--gbk", "x.gb", *argv])
        from gbdraw.cli_utils.common import validate_depth_axis_args

        parser = __import__("argparse").ArgumentParser()
        validate_depth_axis_args(parser, args)

    validated("--depth_min", "-2", "--depth_max", "1.5")
    with pytest.raises(SystemExit):
        validated("--depth_min", "2", "--depth_max", "1")
    assert "--depth_min must be <= --depth_max" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        validated("--depth_min", "-2", "--depth_log_scale")
    assert "--depth_min must be >= 0 with --depth_log_scale" in capsys.readouterr().err


def test_a_drawing_refuses_a_global_depth_range_out_of_order_as_the_series_reader_does(tmp_path: Path) -> None:
    """The assembler's check of the global range is the series reader's (``check_depth_range``): one message, which
    the Web reads as the ORDER of min_depth; it had its own wording, which the Web could not classify."""

    from gbdraw.web_support.error_adapter import serialize_web_error

    depth = tmp_path / "depth.tsv"
    depth.write_text("NC_012920.1\t1\t5\n")
    overrides = {"objects.depth.min_depth": 5, "objects.depth.max_depth": 1}
    with pytest.raises(ValidationError, match=r"^min_depth must be <= max_depth; got 5 and 1\.$") as caught:
        gbdraw.draw_circular(
            gbdraw.read_genbank(_HMMT),
            options=gbdraw.CircularOptions(
                depth_tracks=(gbdraw.DepthTrackOptions(source=depth),), config_overrides=overrides
            ),
        ).to_svg()
    payload = serialize_web_error(caught.value, operation="generate", stage="render")
    assert (payload["code"], payload["context"]) == ("INPUT_INVALID", {"field": "min_depth", "reason": "ORDER"})


# --- DepthTrackInput -------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("settings", "message"),
    [
        ({"format": "wig"}, "DepthTrackInput.format must be one of: auto, samtools, bedgraph, bed, position_value"),
        ({"agg": "median"}, "DepthTrackInput.agg must be one of: mean, max, sum"),
        ({"style": "bar"}, "DepthTrackInput.style must be one of: area, line"),
        ({"baseline": "top"}, 'DepthTrackInput.baseline must be a finite number or "auto" or "mean"'),
        ({"baseline": math.nan}, "DepthTrackInput.baseline must be a finite number"),
        ({"min_value": math.inf}, 'DepthTrackInput.min_value must be a finite number or "auto"'),
        ({"max_value": True}, 'DepthTrackInput.max_value must be a finite number or "auto"'),
        ({"min_value": 2, "max_value": 1}, "min_value must be <= max_value; got 2 and 1"),
        ({"unit": None}, "DepthTrackInput.unit must be a string"),
        ({"negative_color": " "}, "DepthTrackInput.negative_color must be a non-empty string or None"),
    ],
)
def test_depth_track_input_refuses_a_setting_out_of_its_kind(settings: dict[str, object], message: str) -> None:
    with pytest.raises(ValidationError, match=re.escape(message)):
        DepthTrackInput(source="a.tsv", **settings)  # type: ignore[arg-type]


def test_a_log_scaled_series_refuses_a_negative_range(tmp_path: Path) -> None:
    track = DepthTrackInput(source=_signed_bedgraph(tmp_path / "s.bg"), min_value=-1.0, max_value=2.0)
    records = gbdraw.read_genbank(_HMMT)
    with pytest.raises(ValidationError, match="A log-scaled depth range must not be negative") as refused:
        _render_api(records, (track,), normalize=True)
    # The series' own bound, named as the series' (review r1 L2: a reason of its own, which names Log Scale).
    assert refused.value.diagnostic == {
        "code": "INPUT_INVALID", "field": "min_value", "reason": "LOG_SCALE_NEGATIVE", "seriesIndex": 0
    }


@pytest.mark.parametrize(
    ("series", "overrides", "field"),
    [
        ({"min_value": 5.0}, {"objects.depth.max_depth": 3}, "min_value"),
        ({"max_value": 3.0}, {"objects.depth.min_depth": 5}, "max_value"),
        ({"min_value": 5.0, "max_value": "auto"}, {"objects.depth.max_depth": 3}, None),
    ],
)
def test_a_series_bound_that_crosses_the_global_bound_is_refused_naming_the_bound_and_the_series(
    tmp_path: Path, series: dict[str, object], overrides: dict[str, object], field: str | None
) -> None:
    """Review r1 M3: a series' Min above the global Depth Max (or its Max below the global Depth Min) was refused
    without a diagnostic, so the Web named neither the field nor the series; ``auto`` takes the series' own bound."""

    from gbdraw.web_support.error_adapter import serialize_web_error

    track = DepthTrackInput(source=_signed_bedgraph(tmp_path / "s.bg"), **series)  # type: ignore[arg-type]
    records = gbdraw.read_genbank(_HMMT)
    if field is None:
        assert "<path" in _render_api(records, (track,), overrides=overrides)
        return
    with pytest.raises(ValidationError, match="must be <=") as refused:
        _render_api(records, (track,), overrides=overrides)
    assert refused.value.diagnostic == {"code": "INPUT_INVALID", "field": field, "reason": "ORDER", "seriesIndex": 0}
    payload = serialize_web_error(refused.value, operation="generate", stage="render")
    assert (payload["code"], payload["context"]) == (
        "INPUT_INVALID", {"field": field, "reason": "ORDER", "seriesIndex": 0}
    )


@pytest.mark.parametrize("module", [circular_cli, linear_cli])
@pytest.mark.parametrize(
    ("argv", "message"),
    [
        (["--depth_max", "3", "--depth_track_min", "5"], "depth track 1: --depth_track_min must be <= --depth_max"),
        (["--depth_min", "5", "--depth_track_max", "3"], "depth track 1: --depth_min must be <= --depth_track_max"),
        (["--depth_track_min", "4", "--depth_track_max", "3"], "--depth_track_min must be <= --depth_track_max"),
        (["--depth_track_min", "abc"], "--depth_track_min values must be finite numbers or auto"),
        (["--depth_track_max", "1e999"], "--depth_track_max values must be finite numbers or auto"),
        (["--depth_track_baseline", "top"], "--depth_track_baseline values must be finite numbers, auto or mean"),
        (["--depth_track_min", "-1", "--depth_log_scale"], "depth track 1: --depth_track_min must be >= 0 with --depth_log_scale"),
    ],
)
def test_the_cli_refuses_a_series_range_by_its_option_names(
    module, argv: list[str], message: str, capsys: pytest.CaptureFixture[str]
) -> None:
    """Review r1 L3 and M3: the series' range options were refused under internal names (depth_track_min_values,
    min_depth) or not at all until the drawing; they are refused by the option names, as the global range is."""

    with pytest.raises(SystemExit):
        module._get_args(["--gbk", "x.gb", "--depth_track", "a.tsv", *argv])
    assert message in capsys.readouterr().err
    # Equal bounds are a flat series, not a refusal; auto is the series' own bound.
    flat = ["--depth_track_min", "3", "--depth_track_max", "3", "--depth_min", "5", "--depth_track_baseline", "mean"]
    assert module._get_args(["--gbk", "x.gb", "--depth_track", "a.tsv", *flat]).depth_track_min == ["3"]
    assert module._get_args(["--gbk", "x.gb", "--depth_track", "a.tsv", "--depth_track_min", "auto", "--depth_max", "-1"])


def test_a_series_word_out_of_its_menu_names_its_field() -> None:
    """Review r1 L1: a format, window value or style out of its words names its field for the Web."""

    for field, value in (("format", "wig"), ("agg", "median"), ("style", "bar")):
        with pytest.raises(ValidationError) as refused:
            DepthTrackInput(source="a.tsv", **{field: value})  # type: ignore[arg-type]
        assert refused.value.diagnostic == {"code": "INPUT_INVALID", "field": field, "reason": "CHOICE"}


def test_a_bed_row_that_ends_before_it_starts_is_refused_in_bed_words(tmp_path: Path) -> None:
    """Review r1 L4: a BED row out of order was refused with the bedGraph and samtools wording."""

    from gbdraw.analysis.depth import parse_depth_tsv

    path = tmp_path / "sites.bed"
    path.write_text("rec1\t20\t10\n", encoding="utf-8")
    message, diagnostic = _refusal(lambda: parse_depth_tsv(str(path), file_format="bed"))
    assert diagnostic == {"code": "DEPTH_INVALID", "reason": "BED_INTERVAL"}
    assert message.startswith("BED rows are a reference name") and "bedGraph" not in message


def _render_api(records, tracks, *, normalize: bool = False, overrides: dict[str, object] | None = None) -> str:
    from gbdraw.api.diagram import assemble_circular_diagram_from_record
    from gbdraw.api.assembly_inputs import CircularAssemblyInputs
    from gbdraw.api.config import apply_config_overrides

    cfg = apply_config_overrides(None, {"objects.depth.normalize": normalize, **(overrides or {})})
    canvas = assemble_circular_diagram_from_record(
        records[0], CircularAssemblyInputs(depth_tracks=tracks, cfg=cfg, legend="right")
    )
    return canvas.tostring()


# --- The surfaces draw one figure ------------------------------------------------------------------------------------


def test_cli_options_and_inputs_draw_the_same_figure(tmp_path: Path) -> None:
    bedgraph = _signed_bedgraph(tmp_path / "signed.bg")
    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg",
        "--depth_track", str(bedgraph), "--depth_track_label", "Ratio", "--depth_track_color", "#2b6cb0",
        *[f"--depth_track_{key}={value}" for key, value in (
            ("format", "bedgraph"), ("agg", "max"), ("style", "line"), ("negative_color", "#c53030"),
            ("baseline", "0.5"), ("min", "-3"), ("max", "auto"), ("unit", ""),
        )],
    ])
    cli_svg = (tmp_path / "cli.svg").read_text(encoding="utf-8")
    records = gbdraw.read_genbank(_HMMT)
    options_svg = gbdraw.draw_circular(
        records,
        options=gbdraw.CircularOptions(
            depth_tracks=(gbdraw.DepthTrackOptions(source=bedgraph, label="Ratio", color="#2b6cb0", **_SETTINGS),),
        ),
    ).to_svg()
    request = CircularDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(_HMMT)),),
        options=CircularDiagramOptions(
            depth_tracks=(DepthTrackInput(source=bedgraph, label="Ratio", color="#2b6cb0", **_SETTINGS),)
        ),
    )
    input_svg = gbdraw.api.build_request_diagram(request).drawing.tostring()

    assert options_svg == input_svg
    assert _figure(cli_svg) == _figure(input_svg)
    # The settings reach the drawing: a line in the series colour, the part below 0.5 in the negative colour, and
    # the range label without a unit.
    assert 'stroke="#c53030"' in input_svg and 'stroke="#2b6cb0"' in input_svg
    assert re.findall(r">(\[[^<]*\])<", input_svg) == ["[-3–1.49]"]


def _figure(svg: str) -> str:
    """The SVG drawing without the XML declaration a file starts with."""

    return svg.removeprefix('<?xml version="1.0" encoding="utf-8" ?>\n')


@pytest.mark.parametrize(("unit", "label"), [("x", "[-2.5–1.49x]"), ("", "[-2.5–1.49]"), (" %", "[-2.5–1.49 %]")])
def test_a_series_axis_reads_its_unit(tmp_path: Path, unit: str, label: str) -> None:
    track = DepthTrackInput(source=_signed_bedgraph(tmp_path / "s.bg"), unit=unit)
    svg = _render_api(gbdraw.read_genbank(_HMMT), (track,))

    assert re.findall(r">(\[[^<]*\])<", svg) == [label]


def test_one_file_read_in_two_formats_is_two_series(tmp_path: Path) -> None:
    # A bedGraph row gives its value to the bases it covers; a BED row without a score adds 1.
    path = tmp_path / "rows.txt"
    path.write_text("NC_012920.1\t0\t16569\t40\n", encoding="utf-8")
    tracks = (
        DepthTrackInput(source=path, format="bedgraph", label="as bedGraph"),
        DepthTrackInput(source=path, format="bed", label="as BED"),
    )
    labels = re.findall(r">(\[[^<]*\])<", _render_api(gbdraw.read_genbank(_HMMT), tracks))

    assert labels == ["[0–40x]", "[0–1x]"]


def test_beginner_depth_tracks_without_label_or_colour_draw_the_defaults(tmp_path: Path) -> None:
    # The beginner API handed [None] lists to the compatibility depth fields, which read them as the text "None":
    # a Legend row "None" and a series with fill="None", which draws nothing (OV-3748).
    depth = tmp_path / "depth.tsv"
    depth.write_text("".join(f"NC_012920.1\t{position}\t{position % 50}\n" for position in range(1, 16570, 7)))
    svg = gbdraw.draw_circular(
        gbdraw.read_genbank(_HMMT),
        options=gbdraw.CircularOptions(depth_tracks=(gbdraw.DepthTrackOptions(source=depth),)),
    ).to_svg()

    assert 'fill="None"' not in svg and ">None<" not in svg
    assert 'data-legend-key="Depth"' in svg


# --- Canonical request -----------------------------------------------------------------------------------------------


def _request(*tracks: DepthTrackInput) -> CircularDiagramRequest:
    return CircularDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(_HMMT)),),
        options=CircularDiagramOptions(depth_tracks=tracks),
    )


def _decoded(payload, encoded, tmp_path: Path):
    directory = tmp_path / "materialized"
    directory.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}
    for resource in encoded.resources:
        if resource.source_path is not None:
            paths[resource.resource_id] = resource.source_path
            continue
        target = directory / resource.name
        target.write_bytes(resource.content or b"")
        paths[resource.resource_id] = target
    return decode_canonical_request(payload, resource_paths=paths, output_directory=tmp_path / "out")


def test_every_series_setting_round_trips_through_the_request(tmp_path: Path) -> None:
    bedgraph = _signed_bedgraph(tmp_path / "s.bg")
    encoded = encode_canonical_request(_request(DepthTrackInput(source=bedgraph, **_SETTINGS)))
    stored = encoded.payload["diagramOptions"]["depthTracks"][0]

    assert {key: stored[key] for key in (
        "format", "agg", "style", "negativeColor", "baseline", "minValue", "maxValue", "unit"
    )} == {
        "format": "bedgraph", "agg": "max", "style": "line", "negativeColor": "#c53030", "baseline": 0.5,
        "minValue": -3.0, "maxValue": "auto", "unit": "",
    }
    decoded = _decoded(encoded.payload, encoded, tmp_path)
    track = decoded.options.depth_tracks[0]
    assert {name: getattr(track, name) for name in _SETTINGS} == _SETTINGS
    assert encode_canonical_request(decoded).payload == encoded.payload


def test_a_track_with_default_settings_writes_no_setting_and_an_older_request_reads_the_defaults(
    tmp_path: Path,
) -> None:
    depth = tmp_path / "depth.tsv"
    depth.write_text("NC_012920.1\t1\t5\n", encoding="utf-8")
    encoded = encode_canonical_request(_request(DepthTrackInput(source=depth, label="Coverage")))
    stored = encoded.payload["diagramOptions"]["depthTracks"][0]

    # The keys a request written before these settings holds, and no more.
    assert set(stored) == {
        "source", "label", "color", "height", "largeTickInterval", "smallTickInterval", "tickFontSize",
    }
    track = _decoded(encoded.payload, encoded, tmp_path).options.depth_tracks[0]
    assert (track.format, track.agg, track.style, track.negative_color, track.baseline) == (
        "auto", "mean", "area", None, "auto"
    )
    assert (track.min_value, track.max_value, track.unit) == (None, None, "x")


def test_a_request_with_an_unknown_depth_track_key_is_refused(tmp_path: Path) -> None:
    depth = tmp_path / "depth.tsv"
    depth.write_text("NC_012920.1\t1\t5\n", encoding="utf-8")
    encoded = encode_canonical_request(_request(DepthTrackInput(source=depth)))
    payload = {**encoded.payload}
    payload["diagramOptions"] = {
        **payload["diagramOptions"],
        "depthTracks": [{**payload["diagramOptions"]["depthTracks"][0], "ymin": 0}],
    }
    with pytest.raises(Exception, match="ymin"):
        _decoded(payload, encoded, tmp_path)


@pytest.mark.parametrize(("key", "value"), [("unit", 3), ("unit", None), ("format", "wig"), ("minValue", "low")])
def test_a_request_with_a_series_setting_out_of_its_kind_is_refused_with_a_diagnostic(
    tmp_path: Path, key: str, value: object
) -> None:
    """A stored request (a hand-edited Session) with a bad series setting is refused with a diagnostic the Web can
    word (a unit that is not text was refused untyped)."""

    depth = tmp_path / "depth.tsv"
    depth.write_text("NC_012920.1\t1\t5\n", encoding="utf-8")
    encoded = encode_canonical_request(_request(DepthTrackInput(source=depth)))
    payload = {**encoded.payload}
    payload["diagramOptions"] = {
        **payload["diagramOptions"],
        "depthTracks": [{**payload["diagramOptions"]["depthTracks"][0], key: value}],
    }
    _message, diagnostic = _refusal(lambda: _decoded(payload, encoded, tmp_path))
    assert isinstance(diagnostic, dict) and diagnostic["code"] == "INPUT_INVALID", diagnostic


def test_the_request_description_declares_the_settings_optional() -> None:
    from gbdraw.session_request_codec import describe_canonical_request

    described = describe_canonical_request()
    depth_track = described["types"]["CanonicalCircularDepthTrack"]
    assert set(depth_track["optional"]) == {
        "format", "agg", "style", "negativeColor", "baseline", "minValue", "maxValue", "unit",
    }


def test_a_table_source_keeps_its_settings(tmp_path: Path) -> None:
    table = pd.DataFrame({"reference_name": ["NC_012920.1"] * 3, "position": [1, 2, 3], "depth": [-1.0, 0.0, 2.0]})
    encoded = encode_canonical_request(_request(DepthTrackInput(source=table, style="line", unit="")))
    track = _decoded(encoded.payload, encoded, tmp_path).options.depth_tracks[0]

    assert (track.style, track.unit) == ("line", "")


# --- One owner of the defaults ---------------------------------------------------------------------------------------

_SERIES_SETTINGS = ("format", "agg", "style", "negative_color", "baseline", "min_value", "max_value", "unit")


def _given_settings(monkeypatch: pytest.MonkeyPatch, module, build) -> list[dict[str, object]]:
    """The series settings each DepthTrackInput that ``build`` makes through ``module`` is given."""

    calls: list[dict[str, object]] = []

    def recording(**kwargs: object) -> DepthTrackInput:
        calls.append({key: value for key, value in kwargs.items() if key in _SERIES_SETTINGS})
        return DepthTrackInput(**kwargs)  # type: ignore[arg-type]

    monkeypatch.setattr(module, "DepthTrackInput", recording)
    build()
    return calls


def test_the_cli_and_the_beginner_api_pass_only_the_settings_given(monkeypatch: pytest.MonkeyPatch) -> None:
    """Review r1 M4: the CLI and gbdraw.DepthTrackOptions wrote every default again, so a change of a default in
    DepthTrackInput (the request, the Session and the Web read it there) would have left them drawing the old one."""

    import gbdraw.api.record_planning as record_planning
    import gbdraw.interface as interface

    assert _given_settings(monkeypatch, record_planning, lambda: _cli_tracks(circular_cli, "--depth_track", "a.tsv")) == [{}]
    assert _given_settings(monkeypatch, record_planning, lambda: _cli_tracks(
        circular_cli, "--depth_track", "a.tsv", "--depth_track_style", "line", "--depth_track_max", "auto",
        "--depth_track_unit", "",
    )) == [{"style": "line", "max_value": "auto", "unit": ""}]
    table = pd.DataFrame({"reference_name": ["NC_012920.1"], "position": [1], "depth": [2]})

    def kwargs(track: gbdraw.DepthTrackOptions) -> None:
        interface._depth_kwargs((track,), record_count=1, mode="circular")

    assert _given_settings(monkeypatch, interface, lambda: kwargs(gbdraw.DepthTrackOptions(source=table))) == [{}]
    assert _given_settings(monkeypatch, interface, lambda: kwargs(
        gbdraw.DepthTrackOptions(source=table, agg="sum", baseline=0.5, unit="")
    )) == [{"agg": "sum", "baseline": 0.5, "unit": ""}]


# --- A file named as BED ---------------------------------------------------------------------------------------------


def _bed3(path: Path) -> Path:
    """Three overlapping BED3 rows: read as BED, two bases hold 2; read by its columns (samtools), the ends 400,
    600 and 900 are values at the positions 100, 300 and 500."""

    import gzip

    text = "NC_012920.1\t100\t400\nNC_012920.1\t300\t600\nNC_012920.1\t500\t900\n"
    if path.name.lower().endswith(".gz"):
        path.write_bytes(gzip.compress(text.encode("utf-8")))
    else:
        path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize("name", ["sites.bed", "Sites.BED.GZ"])
def test_a_file_named_as_bed_reads_as_bed_under_auto_on_the_cli_and_in_python(tmp_path: Path, name: str) -> None:
    """Under auto a BED3 file read as samtools depth by its columns (its ends drawn as values, review r1 M1). D-36:
    ``auto``, given or not, reads a file named .bed or .bed.gz as BED on every surface; only a stated format wins
    (an explicit ``--depth_track_format auto`` read such a file by its columns, review r2)."""

    bed = _bed3(tmp_path / name)
    other = _bed3(tmp_path / "sites.txt")
    assert _cli_tracks(circular_cli, "--depth_track", str(bed))[0].read_format == "bed"
    assert _cli_tracks(circular_cli, "--depth_track", str(bed), "--depth_track_format", "auto")[0].read_format == "bed"
    assert _cli_tracks(circular_cli, "--depth_track", str(bed), "--depth_track_format", "samtools")[0].read_format == (
        "samtools"
    )
    assert _cli_tracks(circular_cli, "--depth_track", str(other))[0].read_format == "auto"
    assert _cli_tracks(linear_cli, "--depth_track", "-", str(bed))[0].read_format == "bed", "a record without a file"
    assert DepthTrackInput(source=bed).read_format == "bed"
    assert DepthTrackInput(source=bed, format="auto").read_format == "bed"
    assert DepthTrackInput(source=[None, str(bed)]).read_format == "bed"

    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg", "--depth_track", str(bed), "--save_session",
    ])
    from gbdraw.api import load_session_document
    from gbdraw.session import session_drawing_artifacts

    stored = session_drawing_artifacts(load_session_document(tmp_path / "cli.gbdraw"), "circular").fields
    # The stated Auto, as the Web writes it (not written: the default); the resource's name says BED.
    assert "format" not in stored["renderRequest"]["diagramOptions"]["depthTracks"][0]
    assert re.findall(r">(\[[^<]*\])<", (tmp_path / "cli.svg").read_text(encoding="utf-8")) == ["[0–2x]"]

    records = gbdraw.read_genbank(_HMMT)

    def labels(track: gbdraw.DepthTrackOptions) -> list[str]:
        svg = gbdraw.draw_circular(records, options=gbdraw.CircularOptions(depth_tracks=(track,))).to_svg()
        return re.findall(r">(\[[^<]*\])<", svg)

    assert labels(gbdraw.DepthTrackOptions(source=bed)) == ["[0–2x]"]
    assert labels(gbdraw.DepthTrackOptions(source=bed, format="auto")) == ["[0–2x]"]
    assert labels(gbdraw.DepthTrackOptions(source=other)) != ["[0–2x]"]


def test_a_replayed_track_given_a_new_file_reads_it_as_a_track_made_from_that_file(tmp_path: Path) -> None:
    """A track saved by the CLI from 'peaks.bed' replays as BED by its stored name, and keeps the stated Auto, so a copy
    given 'data.txt' reads that file by its columns as ``DepthTrackInput('data.txt')`` does (review r6a L-1: the writer
    wrote the read format as the stated one, so the copy read data.txt as BED)."""

    from dataclasses import replace

    from gbdraw.session import materialize_session, session_to_request

    (tmp_path / "in").mkdir()
    peaks = _bed3(tmp_path / "in" / "peaks.bed")
    data = _bed3(tmp_path / "in" / "data.txt")
    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg", "--depth_track", str(peaks), "--save_session",
    ])

    def labels(track: DepthTrackInput) -> list[str]:
        request = CircularDiagramRequest(
            records=(RecordInput(source=GenBankInputSource(_HMMT)),),
            options=CircularDiagramOptions(depth_tracks=(track,)),
            output=RenderOutputRequest(output_directory=tmp_path / f"out-{len(list(tmp_path.glob('out-*')))}"),
        )
        return re.findall(r">(\[[^<]*\])<", render_request(request).drawing.tostring())

    with materialize_session(tmp_path / "cli.gbdraw", output_directory=tmp_path / "materialized") as materialized:
        (replayed,) = session_to_request(materialized).options.depth_tracks
        moved = replace(replayed, source=str(data))
        assert (replayed.format, replayed.read_format) == ("auto", "bed")
        assert labels(replayed) == labels(DepthTrackInput(source=peaks)) == ["[0–2x]"]
        assert (moved.format, moved.read_format) == ("auto", "auto")
        assert labels(moved) == labels(DepthTrackInput(source=data)) != ["[0–2x]"]


@pytest.mark.parametrize("stated", [None, "auto"])
def test_a_stored_request_reads_a_resource_named_as_bed_as_bed_under_auto(tmp_path: Path, stated: str | None) -> None:
    """D-36: the Web records ``auto`` (or nothing) for a series and keeps its file's name with the resource. The
    decoder applies the name rule to the resource's name: the name the page gave it (the Worker stages it under
    another name) or the name of the file a Session replay writes it to."""

    text_file = _bed3(tmp_path / "sites.txt")
    encoded = encode_canonical_request(_request(DepthTrackInput(source=text_file)))
    payload = {**encoded.payload}
    track = dict(payload["diagramOptions"]["depthTracks"][0])
    assert "format" not in track
    if stated is not None:
        track["format"] = stated
    payload["diagramOptions"] = {**payload["diagramOptions"], "depthTracks": [track]}
    (resource,) = [item for item in encoded.resources if item.resource_id == track["source"]["resourceId"]]
    paths = {item.resource_id: item.source_path for item in encoded.resources if item.source_path is not None}
    staged = tmp_path / "staged" / "0001.bin"
    staged.parent.mkdir()
    staged.write_bytes(text_file.read_bytes())
    replayed = tmp_path / "replay" / "depth-0-sites.bed"
    replayed.parent.mkdir()
    replayed.write_bytes(text_file.read_bytes())

    def decoded(path: Path, names: dict[str, str] | None):
        return decode_canonical_request(
            payload, resource_paths={**paths, resource.resource_id: path}, output_directory=tmp_path / "out",
            resource_names=names,
        )

    web = decoded(staged, {resource.resource_id: "sites.bed"})
    assert web.options.depth_tracks[0].read_format == "bed"
    assert decoded(replayed, None).options.depth_tracks[0].read_format == "bed"
    assert decoded(staged, {resource.resource_id: "sites.txt"}).options.depth_tracks[0].read_format == "auto"
    assert decoded(text_file, None).options.depth_tracks[0].read_format == "auto"

    from gbdraw.api import render_request

    (output,) = [path for path in render_request(web).output_paths if path.suffix == ".svg"]
    svg = output.read_text(encoding="utf-8")
    assert re.findall(r">(\[[^<]*\])<", svg) == ["[0–2x]"]


def test_a_resource_named_as_bed_without_a_safe_stem_reads_as_bed_after_a_session_round_trip(tmp_path: Path) -> None:
    """OV-3889: the stored name of 'サイト.bed' dropped its extension ('bed'), so a request that records no format (as
    the Web does) read the file by its columns on Session replay while the drawing that saved it read BED."""

    from tests.utils.session_files import read_session_payload, write_session_file

    bed = _bed3(tmp_path / "サイト.bed")
    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg", "--depth_track", str(bed), "--save_session",
    ])
    payload = read_session_payload(tmp_path / "cli.gbdraw")
    (track,) = payload["drawings"][0]["renderRequest"]["diagramOptions"]["depthTracks"]
    assert payload["resources"][track["source"]["resourceId"]]["name"] == "_.bed"
    assert "format" not in track, "the stated Auto, as the Web writes it"
    write_session_file(tmp_path / "auto.gbdraw", payload)

    circular_cli.circular_main(["--session", str(tmp_path / "auto.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])

    svg = (tmp_path / "replay.svg").read_text(encoding="utf-8")
    assert re.findall(r">(\[[^<]*\])<", svg) == ["[0–2x]"]


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_web_saved_bed_file_reads_as_bed_on_session_replay_by_its_original_name(tmp_path: Path, mode: str) -> None:
    """OV-3889: a Session the Web saves names 'サイト.bed' '<id>-bed' and keeps 'サイト.bed' as the resource's original
    name, which Web Load names the file by; the Session replay read the stored name, so a series that records no
    format read the file by its columns while the Web drew BED."""

    from tests.utils.session_files import read_session_payload, write_session_file

    main = circular_cli.circular_main if mode == "circular" else linear_cli.linear_main
    bed = _bed3(tmp_path / "サイト.bed")
    main(["--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg", "--depth_track", str(bed), "--save_session"])
    payload = read_session_payload(tmp_path / "cli.gbdraw")
    (track,) = payload["drawings"][0]["renderRequest"]["diagramOptions"]["depthTracks"]
    resource_id = track["source"]["resourceId"]
    assert "format" not in track, "the stated Auto, as the Web writes it"
    # As the Web writer stores it: the safe name with the resource ID before it, and the file the user chose.
    payload["resources"][resource_id]["name"] = f"{resource_id}-bed"
    payload["webFiles"] = {**payload.get("webFiles", {}), "resourceOriginalNames": {resource_id: "サイト.bed"}}
    write_session_file(tmp_path / "web.gbdraw", payload)

    main(["--session", str(tmp_path / "web.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])

    svg = (tmp_path / "replay.svg").read_text(encoding="utf-8")
    assert re.findall(r">(\[[^<]*\])<", svg) == ["[0–2x]"]


def _axis_labels(svg: Path) -> list[str]:
    return re.findall(r">(\[[^<]*\])<", svg.read_text(encoding="utf-8"))


# Names that do not end in .bed whose stored name does: the Session's safe name drops a trailing "~", "." or control
# character and keeps '.bed' of a stem with no safe character ('_.bed').
_NAMES_STORED_AS_BED = ["peaks.bed~", "sites.bed.", "サイト.bedファイル", "peaks.bed\x07"]


@pytest.mark.parametrize("name", _NAMES_STORED_AS_BED)
def test_a_file_not_named_as_bed_reads_by_its_columns_after_a_cli_session_round_trip(tmp_path: Path, name: str) -> None:
    """Review r3 M-1: the decoder read the file's own name from its Web file binding (auto), then the series read the
    format again from the name of the copy the replay wrote ('peaks.bed'), so a file the run read by its columns read
    as BED."""

    from tests.utils.session_files import read_session_payload

    data = _bed3(tmp_path / name)
    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg", "--depth_track", str(data), "--save_session",
    ])
    circular_cli.circular_main(["--session", str(tmp_path / "cli.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])

    assert _axis_labels(tmp_path / "cli.svg") == ["[0–9x]"]
    assert _axis_labels(tmp_path / "replay.svg") == ["[0–9x]"]
    payload = read_session_payload(tmp_path / "cli.gbdraw")
    (drawing,) = payload["drawings"]
    resource_id = drawing["renderRequest"]["diagramOptions"]["depthTracks"][0]["source"]["resourceId"]
    assert payload["resources"][resource_id]["name"].endswith(".bed")


@pytest.mark.parametrize("name", _NAMES_STORED_AS_BED)
def test_a_file_not_named_as_bed_reads_by_its_columns_after_a_python_session_round_trip(
    tmp_path: Path, name: str,
) -> None:
    """Review r3 M-1: the Python Session writer stored only the safe name ('peaks.bed'), which the replay and Web Load
    read, so a file the drawing read by its columns read as BED. It stores the file's own name, as the Web writer
    does."""

    from gbdraw.api import save_session_document
    from tests.utils.session_files import read_session_payload

    data = _bed3(tmp_path / name)
    save_session_document(tmp_path / "api.gbdraw", request=_request(DepthTrackInput(source=data)))

    circular_cli.circular_main(["--session", str(tmp_path / "api.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])

    assert _axis_labels(tmp_path / "replay.svg") == ["[0–9x]"]
    payload = read_session_payload(tmp_path / "api.gbdraw")
    (track,) = payload["drawings"][0]["renderRequest"]["diagramOptions"]["depthTracks"]
    resource_id = track["source"]["resourceId"]
    assert payload["resources"][resource_id]["name"].endswith(".bed")
    assert payload["webFiles"]["resourceOriginalNames"] == {resource_id: name}


def _web_load_read_names(tmp_path: Path, views: list[dict[str, object]]) -> list[dict[str, str]]:
    """``committedResourceReadNameMap`` of services/loaded-resource-names.js (the name Web Load gives each resource of
    a drawing's view), run by node on ``views``."""

    import json
    import shutil
    import subprocess

    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not available")
    module = tmp_path / "loaded-resource-names.mjs"
    shutil.copyfile(Path(__file__).resolve().parents[1] / "gbdraw/web/js/services/loaded-resource-names.js", module)
    script = (
        "import { readFileSync } from 'node:fs'; import { pathToFileURL } from 'node:url';"
        "const { committedResourceReadNameMap } = await import(pathToFileURL(process.argv[1]).href);"
        "const views = JSON.parse(readFileSync(0, 'utf8'));"
        "process.stdout.write(JSON.stringify(views.map((view) => committedResourceReadNameMap(view))));"
    )
    completed = subprocess.run(
        [node, "--input-type=module", "-e", script, str(module)],
        input=json.dumps(views), capture_output=True, text=True, check=True, timeout=120,
    )
    return json.loads(completed.stdout)


def test_web_load_reads_each_resource_name_as_stored_as_the_python_replay_does(tmp_path: Path) -> None:
    """OV-4145, OV-4164 (D-72): Web Load and the Python replay read a Session resource's name as the Session stores it
    (binding name, else original name, else stored name without the "<ID>-" prefix); the Web took the base name and
    dropped control characters, so a CLI-written 'peaks.bed\x07' of three columns drew [0–9x] on the CLI replay and
    read as BED ([0–2x]) after Web Load."""

    from gbdraw.session_drawings import drawing_names_view
    from gbdraw.session_migration import drawing_loaded_resource_names
    from tests.utils.session_files import read_session_payload

    data = _bed3(tmp_path / "peaks.bed\x07")
    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg", "--depth_track", str(data), "--save_session",
    ])
    payload = read_session_payload(tmp_path / "cli.gbdraw")
    (drawing,) = payload["drawings"]
    cli_view = dict(drawing_names_view(payload, drawing["id"]))
    depth_id = drawing["renderRequest"]["diagramOptions"]["depthTracks"][0]["source"]["resourceId"]

    def descriptor(name: str) -> dict[str, object]:
        return {"kind": "depth-track-file", "name": name, "type": "text/plain", "size": 1, "lastModified": 0}

    hand_made = {
        "resources": {
            "a": descriptor("peaks.bed\x07"), "b": descriptor("b-peaks.bed"), "c": descriptor("c-c.tsv"),
            "d": descriptor("d- y.bed "), "e": descriptor("e-e.tsv"), "f": descriptor("f-f.tsv"),
            "g": descriptor("g-g.tsv"), "h": descriptor("h-h.tsv"),
        },
        "webFiles": {
            "resourceOriginalNames": {"b": "dir/peaks.bed~", "e": "", "f": ".", "g": 5, "h": "h.bed"},
            "bindings": {"schema": 2, "c_depth": [{"resourceId": "c", "name": "a\\b.bed\x07"}, {"resourceId": "h", "name": ""}]},
        },
    }
    views = [cli_view, hand_made]
    web = _web_load_read_names(tmp_path, views)
    assert web == [drawing_loaded_resource_names(view) for view in views]
    assert web[0][depth_id] == "peaks.bed\x07"
    assert web[1] == {
        "a": "peaks.bed\x07", "b": "dir/peaks.bed~", "c": "a\\b.bed\x07", "d": " y.bed ", "e": "e.tsv", "f": ".",
        "g": "g.tsv", "h": "h.bed",
    }


@pytest.mark.parametrize("bindings", [True, False], ids=["bound", "stored-name-only"])
def test_a_session_with_web_stored_names_passes_the_resource_check_and_replays_by_them(
    tmp_path: Path, bindings: bool,
) -> None:
    """OV-4145, OV-4124 (D-72): the Web writer stores '<ID>-' + the given name, a space and a control character kept
    ('<ID>-a b.gb', '<ID>-x_y.bed', '<ID>-peaks.bed\x07'). Such a Session passes Python's resource check and replays
    under the given names, from its file bindings or, without them, from its stored names (the 'peaks.bed\x07' file
    read by its columns, 'x_y.bed' as BED); saved again, it keeps every resource."""

    import shutil

    from gbdraw.api import load_session_document
    from gbdraw.session import materialize_session, replace_drawing_request, session_to_request
    from tests.utils.session_files import read_session_payload, write_session_file

    record = tmp_path / "a b.gb"
    shutil.copyfile(_HMMT, record)
    columns, bed = _bed3(tmp_path / "peaks.bed\x07"), _bed3(tmp_path / "x_y.bed")
    circular_cli.circular_main([
        "--gbk", str(record), "-o", str(tmp_path / "cli"), "-f", "svg",
        "--depth_track", str(columns), "--depth_track", str(bed), "--save_session",
    ])
    payload = read_session_payload(tmp_path / "cli.gbdraw")
    (drawing,) = payload["drawings"]
    bound = drawing["webFiles"]["bindings"]
    given = {
        entry["resourceId"]: entry["name"] for entry in (*bound["c_depth"], bound["circularSources"][0]["gb"])
    }
    assert sorted(given.values()) == ["a b.gb", "peaks.bed\x07", "x_y.bed"]
    # The Web writer's stored names.
    payload["resources"] = {rid: {**entry, "name": f"{rid}-{given[rid]}"} for rid, entry in payload["resources"].items()}
    if not bindings:
        del drawing["webFiles"]
    write_session_file(tmp_path / "web.gbdraw", payload)

    circular_cli.circular_main(["--session", str(tmp_path / "web.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])

    assert _axis_labels(tmp_path / "replay.svg") == _axis_labels(tmp_path / "cli.svg") == ["[0–9x]", "[0–2x]"]
    document = load_session_document(tmp_path / "web.gbdraw")
    with materialize_session(document, output_directory=tmp_path / "copies") as materialized:
        request = session_to_request(materialized, drawing=drawing["id"])
        assert sorted((request.file_names or {}).values()) == sorted(given.values())
        saved = replace_drawing_request(document, drawing["id"], request, keep_result=True).document
    assert dict(saved.resources.descriptors) == dict(document.resources.descriptors)


def test_a_session_saved_again_names_no_file_it_already_held_by_the_name_of_its_copy(tmp_path: Path) -> None:
    """Review r3 M-1: the Python writer stores the name a new file was given as. A file the Session already holds is
    read from a copy under its safe name ('peaks bed.txt' -> 'peaks_bed.txt'); that is no name the user gave it, so
    saving the Session again stores none for it. OV-4124: the replay's request names the copy by the name it was read
    by, so the copy is that resource; a new file named like the copy is another file
    (tests/test_session_resources.py)."""

    from gbdraw.api import build_session_document, load_session_document
    from gbdraw.session import materialize_session, replace_drawing_request, session_to_request
    from gbdraw.session_io import SessionResources

    data = _bed3(tmp_path / "peaks.txt")
    document = build_session_document(_request(DepthTrackInput(source=data)))
    fields = document.to_dict()
    (resource_id,) = [rid for rid in fields["resources"] if rid.startswith("depth")]
    fields["resources"][resource_id] = {**fields["resources"][resource_id], "name": "peaks bed.txt"}
    held = load_session_document(fields, resources=SessionResources(fields["resources"], document.resources.sources))

    with materialize_session(held, output_directory=tmp_path / "copy") as materialized:
        assert materialized.resource_paths[resource_id].name == "peaks_bed.txt"
        saved = replace_drawing_request(held, "circular", session_to_request(materialized)).document.to_dict()

    assert saved["resources"][resource_id]["name"] == "peaks bed.txt"
    assert "webFiles" not in saved


def test_a_second_bed_file_of_the_same_name_reads_as_bed_after_a_session_round_trip(tmp_path: Path) -> None:
    """Review r3 M-1, the same defect by another stored name: the Python writer stores the second of two files named
    'x.bed.gz' as 'x.bed.2.gz', which states no format, so a request that records none (as the Web's) read it by its
    columns on replay. The writer stores 'x.bed.gz' as its original name."""

    import gzip

    from gbdraw.api import save_session_document
    from tests.utils.session_files import read_session_payload, write_session_file

    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    first = _bed3(tmp_path / "a" / "x.bed.gz")
    second = tmp_path / "b" / "x.bed.gz"
    second.write_bytes(gzip.compress(b"NC_012920.1\t200\t500\nNC_012920.1\t300\t600\n"))
    save_session_document(
        tmp_path / "api.gbdraw", request=_request(DepthTrackInput(source=first), DepthTrackInput(source=second)),
    )
    payload = read_session_payload(tmp_path / "api.gbdraw")
    tracks = payload["drawings"][0]["renderRequest"]["diagramOptions"]["depthTracks"]
    assert [track for track in tracks if "format" in track] == [], "the stated Auto, as the Web writes it"
    write_session_file(tmp_path / "auto.gbdraw", payload)

    circular_cli.circular_main(["--session", str(tmp_path / "auto.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])

    assert _axis_labels(tmp_path / "replay.svg") == ["[0–2x]", "[0–2x]"]
    resource_ids = [track["source"]["resourceId"] for track in tracks]
    assert [payload["resources"][rid]["name"] for rid in resource_ids] == ["x.bed.gz", "x.bed.2.gz"]
    assert payload["webFiles"]["resourceOriginalNames"] == {resource_ids[1]: "x.bed.gz"}


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_web_saved_file_not_named_as_bed_replays_by_its_columns(tmp_path: Path, mode: str) -> None:
    """Review r3 M-1: a Session the Web saves stores 'peaks.bed~' as '<id>-peaks.bed' with its original name; the
    decoder read the original name (auto), then the series read the format again from the copy's name (BED)."""

    from tests.utils.session_files import read_session_payload, write_session_file

    main = circular_cli.circular_main if mode == "circular" else linear_cli.linear_main
    data = _bed3(tmp_path / "peaks.bed~")
    main(["--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg", "--depth_track", str(data), "--save_session"])
    payload = read_session_payload(tmp_path / "cli.gbdraw")
    (track,) = payload["drawings"][0]["renderRequest"]["diagramOptions"]["depthTracks"]
    resource_id = track["source"]["resourceId"]
    assert "format" not in track
    # As the Web writer stores it: the safe name with the resource ID before it, and the file the user chose.
    payload["resources"][resource_id]["name"] = f"{resource_id}-peaks.bed"
    payload["webFiles"] = {**payload.get("webFiles", {}), "resourceOriginalNames": {resource_id: "peaks.bed~"}}
    write_session_file(tmp_path / "web.gbdraw", payload)

    main(["--session", str(tmp_path / "web.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])

    assert _axis_labels(tmp_path / "replay.svg") == _axis_labels(tmp_path / "cli.svg") == ["[0–9x]"]


def test_files_of_equal_bytes_share_a_session_resource_only_under_one_name(tmp_path: Path) -> None:
    """OV-4123 (D-44): the Python Session writer shared one resource between two drawings' files of equal bytes
    named 'a.bed' and 'b.txt', stored as 'a.bed', so drawing 2, which read 'b.txt' by its columns, replayed as BED. A
    resource is shared only by files of one name: 'a.bed' in another folder still shares it."""

    from gbdraw.api import save_session_document
    from tests.utils.session_files import read_session_payload

    for folder in ("one", "two"):
        (tmp_path / folder).mkdir()
    bed, columns, again = _bed3(tmp_path / "one" / "a.bed"), tmp_path / "b.txt", tmp_path / "two" / "a.bed"
    columns.write_bytes(bed.read_bytes())
    again.write_bytes(bed.read_bytes())
    save_session_document(tmp_path / "s.gbdraw", drawings=[
        _request(DepthTrackInput(source=bed)), _request(DepthTrackInput(source=columns)),
        _request(DepthTrackInput(source=again)),
    ])
    payload = read_session_payload(tmp_path / "s.gbdraw")

    labels = []
    for index, drawing in enumerate(payload["drawings"]):
        circular_cli.circular_main([
            "--session", str(tmp_path / "s.gbdraw"), "--drawing", drawing["id"],
            "-o", str(tmp_path / f"replay{index}"), "-f", "svg",
        ])
        labels.append(_axis_labels(tmp_path / f"replay{index}.svg"))
    assert labels == [["[0–2x]"], ["[0–9x]"], ["[0–2x]"]]
    resource_ids = [
        drawing["renderRequest"]["diagramOptions"]["depthTracks"][0]["source"]["resourceId"]
        for drawing in payload["drawings"]
    ]
    assert resource_ids[0] != resource_ids[1]
    assert resource_ids[0] == resource_ids[2]


def test_cli_files_of_equal_bytes_keep_their_own_names_in_the_session(tmp_path: Path) -> None:
    """OV-4123 (D-44), the CLI Session: its Web file bindings shared the resource of 'a.bed' with 'b.txt' of equal
    bytes, so Web Load and the replay named both files of that resource by one name."""

    from tests.utils.session_files import read_session_payload

    bed, columns = _bed3(tmp_path / "a.bed"), tmp_path / "b.txt"
    columns.write_bytes(bed.read_bytes())
    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg",
        "--depth_track", str(bed), "--depth_track", str(columns), "--save_session",
    ])
    circular_cli.circular_main(["--session", str(tmp_path / "cli.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])

    assert _axis_labels(tmp_path / "cli.svg") == _axis_labels(tmp_path / "replay.svg") == ["[0–2x]", "[0–9x]"]
    (drawing,) = read_session_payload(tmp_path / "cli.gbdraw")["drawings"]
    tracks = drawing["renderRequest"]["diagramOptions"]["depthTracks"]
    bindings = drawing["webFiles"]["bindings"]["c_depth"]
    assert [binding["resourceId"] for binding in bindings] == [track["source"]["resourceId"] for track in tracks]


@pytest.mark.parametrize("names", [
    ("peaks.bed~", "peaks.bed"), ("サイト.bedファイル", "_.bed"),
    # Review r5b B-1: two files of one name, stored 'x.bed' and 'x.2.bed'; both bindings took the first resource, and
    # the replay read the unbound second one by its stored name, as BED.
    ("x.bed~", "x.bed~"), ("peaks.bed", "peaks.bed"),
])
def test_cli_files_whose_stored_names_meet_keep_resources_of_their_own(tmp_path: Path, names: tuple[str, str]) -> None:
    """Review r4b M-2 (D-48): two files of equal bytes, the first stored under the second's own name ('peaks.bed~' is
    stored 'peaks.bed'). The CLI Session bound the second file to the first file's resource through that stored
    name, and wrote the second file's resource unbound. Each file is bound to the resource its own track took."""

    from tests.utils.session_files import read_session_payload

    files = []
    for folder, name in zip(("a", "b"), names):
        (tmp_path / folder).mkdir()
        files.append(_bed3(tmp_path / folder / name))
    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg",
        *[argument for path in files for argument in ("--depth_track", str(path))], "--save_session",
    ])

    (drawing,) = read_session_payload(tmp_path / "cli.gbdraw")["drawings"]
    tracks = drawing["renderRequest"]["diagramOptions"]["depthTracks"]
    bindings = drawing["webFiles"]["bindings"]["c_depth"]
    assert [binding["name"] for binding in bindings] == list(names)
    assert [binding["resourceId"] for binding in bindings] == [track["source"]["resourceId"] for track in tracks]
    circular_cli.circular_main(["--session", str(tmp_path / "cli.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])
    assert _axis_labels(tmp_path / "replay.svg") == _axis_labels(tmp_path / "cli.svg")


def test_linear_cli_files_of_one_name_keep_the_resources_of_their_own_records_and_tracks(tmp_path: Path) -> None:
    """Review r5b B-1, Linear: each record file and each depth file of a run is bound to the resource its own record
    or track took, also where two of them have one name and equal bytes."""

    import shutil

    from tests.utils.session_files import read_session_payload

    for folder in ("a", "b"):
        (tmp_path / folder).mkdir()
        shutil.copyfile(_HMMT, tmp_path / folder / "H.gbk")
        _bed3(tmp_path / folder / "x.bed~")
    linear_cli.linear_main([
        "--gbk", str(tmp_path / "a" / "H.gbk"), str(tmp_path / "b" / "H.gbk"),
        "--depth_track", str(tmp_path / "a" / "x.bed~"), str(tmp_path / "b" / "x.bed~"),
        "-o", str(tmp_path / "cli"), "-f", "svg", "--save_session",
    ])

    (drawing,) = read_session_payload(tmp_path / "cli.gbdraw")["drawings"]
    request, sequences = drawing["renderRequest"], drawing["webFiles"]["bindings"]["linearSeqs"]
    (track,) = request["diagramOptions"]["depthTracks"]
    assert [sequence["gb"]["resourceId"] for sequence in sequences] == [
        record["source"]["resourceId"] for record in request["records"]
    ]
    assert [sequence["depth"][0]["resourceId"] for sequence in sequences] == [
        source["resourceId"] for source in track["source"]
    ]


def test_a_file_shares_a_held_resource_only_under_a_name_load_gives_a_request_reference(tmp_path: Path) -> None:
    """Review r5b B-2: drawing 1's Web file binding names its depth file 'peaks.bed~', which the Session stores as
    'peaks.bed' with no original name. Python held that resource under the binding name for every drawing, so a new
    file 'peaks.bed~' of equal bytes in drawing 2 shared it; Load names drawing 2's reference to it 'peaks.bed', and
    the re-saved drawing read the file as BED. Web Load names a request reference by its original name, else by its
    stored name without the "<ID>-" prefix: the new file keeps a resource of its own, as on the Web."""

    from gbdraw.api import save_session_document
    from gbdraw.session import _write_session_document, load_session_document, replace_drawing_request
    from tests.utils.session_files import read_session_payload, write_session_file

    for folder in ("a", "b", "c"):
        (tmp_path / folder).mkdir()
    held, new = _bed3(tmp_path / "a" / "peaks.bed~"), tmp_path / "b" / "peaks.bed~"
    new.write_bytes(held.read_bytes())
    other = tmp_path / "c" / "other.txt"
    other.write_text("NC_012920.1\t1\t50\t7\n", encoding="utf-8")
    save_session_document(tmp_path / "py.gbdraw", drawings=[
        _request(DepthTrackInput(source=held)), _request(DepthTrackInput(source=other)),
    ])
    payload = read_session_payload(tmp_path / "py.gbdraw")
    first, second = payload["drawings"]
    (track,) = first["renderRequest"]["diagramOptions"]["depthTracks"]
    resource_id = track["source"]["resourceId"]
    assert payload["resources"][resource_id]["name"] == "peaks.bed"
    # As a CLI sidecar names it: the binding names the file, and no original name is stored.
    for web_files in (payload.get("webFiles"), first.get("webFiles"), second.get("webFiles")):
        if isinstance(web_files, dict):
            web_files.get("resourceOriginalNames", {}).pop(resource_id, None)
    record = first["renderRequest"]["records"][0]["source"]["resourceId"]
    first["webFiles"] = {**first.get("webFiles", {}), "bindings": {
        "schema": 2,
        "circularSources": [{"uid": "record-1", "gff": None, "fasta": None, "gb": {
            "resourceId": record, "name": "HmmtDNA.gbk", "type": "application/octet-stream", "lastModified": 0,
        }}],
        "c_depth": [{"resourceId": resource_id, "name": "peaks.bed~", "type": "application/octet-stream",
                     "lastModified": 0}],
    }}
    write_session_file(tmp_path / "two.gbdraw", payload)

    replaced = replace_drawing_request(
        load_session_document(tmp_path / "two.gbdraw"), second["id"], _request(DepthTrackInput(source=new)),
    ).document
    _write_session_document(tmp_path / "resaved.gbdraw", replaced, overwrite=True)
    circular_cli.circular_main([
        "--session", str(tmp_path / "resaved.gbdraw"), "--drawing", second["id"], "-o", str(tmp_path / "replay"),
        "-f", "svg",
    ])
    circular_cli.circular_main(["--gbk", str(_HMMT), "-o", str(tmp_path / "direct"), "-f", "svg", "--depth_track", str(new)])

    drawings = read_session_payload(tmp_path / "resaved.gbdraw")["drawings"]
    (resaved,) = drawings[1]["renderRequest"]["diagramOptions"]["depthTracks"]
    assert resaved["source"]["resourceId"] != resource_id
    assert _axis_labels(tmp_path / "replay.svg") == _axis_labels(tmp_path / "direct.svg") == ["[0–9x]"]


@pytest.mark.parametrize("name", ["x.bed~", "サイト.bed"])
@pytest.mark.parametrize("flow", ["api", "cli"])
def test_a_cli_session_saved_again_from_its_own_request_keeps_its_resources(
    tmp_path: Path, name: str, flow: str,
) -> None:
    """Review r6b N-2, r6a M-2: a CLI Session stores 'x.bed~' as 'x.bed', and its Web file binding names the file
    'x.bed~'. The replay reads the drawing's file by that binding name, but the writer held the resource only under
    'x.bed', so the drawing's own request saved again added the file as a second resource; the API flow, written
    after its materialization closed, failed with "Could not write session sidecar". A file written for a drawing
    shares a held resource under the name Load gives that drawing's reference to it."""

    from gbdraw.session import (
        _write_session_document, materialize_session, replace_drawing_request, session_to_request,
        upgrade_session_document,
    )
    from tests.utils.session_files import read_session_payload

    (tmp_path / "in").mkdir()
    depth = _bed3(tmp_path / "in" / name)
    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg", "--depth_track", str(depth), "--save_session",
    ])
    if flow == "api":
        document = upgrade_session_document(tmp_path / "cli.gbdraw").document
        (drawing,) = document.drawings
        with materialize_session(document, output_directory=tmp_path / "materialized") as materialized:
            request = session_to_request(materialized, drawing=drawing.id)
            document = replace_drawing_request(document, drawing.id, request, keep_result=True).document
        _write_session_document(tmp_path / "resaved.gbdraw", document, overwrite=True)
    else:
        circular_cli.circular_main([
            "--session", str(tmp_path / "cli.gbdraw"), "-o", str(tmp_path / "resaved"), "-f", "svg", "--save_session",
        ])
    circular_cli.circular_main(["--session", str(tmp_path / "resaved.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])

    saved, resaved = (read_session_payload(tmp_path / f"{stem}.gbdraw") for stem in ("cli", "resaved"))
    assert resaved["resources"] == saved["resources"]
    (drawing_payload,) = resaved["drawings"]
    (track,) = drawing_payload["renderRequest"]["diagramOptions"]["depthTracks"]
    (binding,) = drawing_payload["webFiles"]["bindings"]["c_depth"]
    assert track["source"]["resourceId"] == binding["resourceId"]
    assert _axis_labels(tmp_path / "replay.svg") == _axis_labels(tmp_path / "cli.svg")


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_cli_record_files_of_several_records_are_bound_to_the_resources_of_their_own_records(
    tmp_path: Path, mode: str,
) -> None:
    """Review r6b N-1: two equal copies of a file of three records expand into six request records. The CLI Session
    bound card i to request record i, so the second file was bound to the first file's resource and the second
    file's resource was bound by nothing. Each file is bound to the resource of the records its own card drew."""

    import shutil

    from gbdraw.api.requests import EXPANDED_RECORD_KEY_SEPARATOR
    from tests.utils.session_files import read_session_payload

    files = []
    for folder, name in (("a", "x.gbk"), ("b", "y.gbk")):
        (tmp_path / folder).mkdir()
        files.append(tmp_path / folder / name)
        shutil.copyfile(_INPUTS / "CAVP11_contigs_79_80_86.gbk", files[-1])
    main = circular_cli.circular_main if mode == "circular" else linear_cli.linear_main
    main(["--gbk", *map(str, files), "-o", str(tmp_path / "cli"), "-f", "svg", "--save_session"])

    (drawing,) = read_session_payload(tmp_path / "cli.gbdraw")["drawings"]
    records = drawing["renderRequest"]["records"]
    assert len(records) == 6
    record_files = {}
    for record in records:
        record_files.setdefault(record["recordKey"].split(EXPANDED_RECORD_KEY_SEPARATOR)[0], record["source"]["resourceId"])
    bindings = drawing["webFiles"]["bindings"]["circularSources" if mode == "circular" else "linearSeqs"]
    assert [binding["gb"]["resourceId"] for binding in bindings] == [record_files["record-1"], record_files["record-2"]]
    assert record_files["record-1"] != record_files["record-2"]


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_the_record_key_of_a_cli_input_is_one_value_for_the_planner_the_card_the_decoder_and_the_binding(
    tmp_path: Path, mode: str,
) -> None:
    """Review r7b F-2: the key of CLI input i was spelled in the planner, the CLI card uid, the request decoder's
    schema 1 default and the Session writer's record-file binding. One input of three records and one of one: the
    four agree, so a file binds to the records of its own input whichever of them writes or reads the key."""

    from gbdraw.api.record_planning import cli_input_record_key
    from gbdraw.api.requests import EXPANDED_RECORD_KEY_SEPARATOR, expanded_record_key
    from gbdraw.session_migration import record_file_resource_id
    from gbdraw.session_request_codec import _decode_record
    from tests.utils.session_files import read_session_payload

    inputs = (_INPUTS / "CAVP11_contigs_79_80_86.gbk", _HMMT)
    main = circular_cli.circular_main if mode == "circular" else linear_cli.linear_main
    main(["--gbk", *map(str, inputs), "-o", str(tmp_path / "cli"), "-f", "svg", "--save_session"])

    (drawing,) = read_session_payload(tmp_path / "cli.gbdraw")["drawings"]
    records = drawing["renderRequest"]["records"]
    keys = [cli_input_record_key(index) for index in range(len(inputs))]
    assert keys == ["record-1", "record-2"]
    # The planner: each record of input i, alone or before ":<k>" when the input's file holds several.
    assert [record["recordKey"] for record in records] == [
        *(expanded_record_key(keys[0], position) for position in (1, 2, 3)), keys[1],
    ]
    firsts = [
        next(record for record in records if record["recordKey"].split(EXPANDED_RECORD_KEY_SEPARATOR)[0] == key)
        for key in keys
    ]
    resource_ids = [record["source"]["resourceId"] for record in firsts]
    # The CLI card uid and the Session writer's binding of each input's file.
    bindings = drawing["webFiles"]["bindings"]["circularSources" if mode == "circular" else "linearSeqs"]
    if mode == "circular":
        assert [card["uid"] for card in bindings] == keys
    assert [record_file_resource_id(records, key, "gb") for key in keys] == resource_ids
    assert [binding["gb"]["resourceId"] for binding in bindings] == resource_ids
    # A schema 1 request stores no record key: the decoder and the binding key its record i as input i.
    schema_1 = [
        {"source": record["source"], "selector": record["selector"], "region": None,
         "presentation": record["presentation"]}
        for record in firsts
    ]
    resource_paths = dict(zip(resource_ids, inputs))
    assert [
        _decode_record(item, index=index, mode=mode, schema=1, resource_paths=resource_paths).record_key
        for index, item in enumerate(schema_1, start=1)
    ] == keys
    assert [record_file_resource_id(schema_1, key, "gb") for key in keys] == resource_ids


def test_a_new_file_shares_a_held_resource_only_under_a_name_load_gives_it(tmp_path: Path) -> None:
    """Review r4b M-1 (D-48): the Web stores 'サイト.bed' as '<id>-bed' with its original name, and Web Load names the
    file 'サイト.bed'. The Python writer also held the resource under 'bed', so a new file 'bed' of equal bytes, which
    gbdraw reads by its columns, shared it, and the re-saved Session replayed it as BED."""

    from gbdraw.session import _write_session_document, load_session_document, replace_drawing_request
    from tests.utils.session_files import read_session_payload, write_session_file

    bed = _bed3(tmp_path / "サイト.bed")
    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg", "--depth_track", str(bed), "--save_session",
    ])
    payload = read_session_payload(tmp_path / "cli.gbdraw")
    (track,) = payload["drawings"][0]["renderRequest"]["diagramOptions"]["depthTracks"]
    resource_id = track["source"]["resourceId"]
    # As the Web writer stores it: the safe name with the resource ID before it, and the file the user chose.
    payload["resources"][resource_id]["name"] = f"{resource_id}-bed"
    payload["webFiles"] = {**payload.get("webFiles", {}), "resourceOriginalNames": {resource_id: "サイト.bed"}}
    write_session_file(tmp_path / "web.gbdraw", payload)
    (tmp_path / "new").mkdir()
    columns = _bed3(tmp_path / "new" / "bed")

    replaced = replace_drawing_request(
        load_session_document(tmp_path / "web.gbdraw"), "circular", _request(DepthTrackInput(source=columns)),
    ).document
    _write_session_document(tmp_path / "resaved.gbdraw", replaced, overwrite=True)
    circular_cli.circular_main(["--session", str(tmp_path / "resaved.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])
    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "direct"), "-f", "svg", "--depth_track", str(columns),
    ])

    (resaved,) = read_session_payload(tmp_path / "resaved.gbdraw")["drawings"][0]["renderRequest"]["diagramOptions"][
        "depthTracks"
    ]
    assert resaved["source"]["resourceId"] != resource_id
    assert _axis_labels(tmp_path / "replay.svg") == _axis_labels(tmp_path / "direct.svg") == ["[0–9x]"]


def test_a_decoded_series_reads_the_format_its_file_names_give_whatever_the_copy_is_named(tmp_path: Path) -> None:
    """Review r3 M-1: the decoder gave auto for the name 'peaks.bed~'; the series then read the format again from the
    path of the copy it reads ('<id>-peaks.bed'), and the Worker's '0001.bin' and a replay's copy disagreed."""

    data = _bed3(tmp_path / "peaks.bed~")
    encoded = encode_canonical_request(_request(DepthTrackInput(source=data)))
    (track,) = encoded.payload["diagramOptions"]["depthTracks"]
    resource_id = track["source"]["resourceId"]
    paths = {item.resource_id: item.source_path for item in encoded.resources if item.source_path is not None}
    formats = []
    for copy in ("0001.bin", f"{resource_id}-peaks.bed"):
        (tmp_path / copy).write_bytes(data.read_bytes())
        request = decode_canonical_request(
            encoded.payload, resource_paths={**paths, resource_id: tmp_path / copy}, output_directory=tmp_path / "out",
            resource_names={resource_id: "peaks.bed~"},
        )
        formats.append(request.options.depth_tracks[0].read_format)
    assert formats == ["auto", "auto"]


def _cli_session_of(tmp_path: Path, name: str, *, web: bool) -> Path:
    """A Circular Session drawn from the 3-column file ``name``: as the CLI saves it, or (``web``) as the Web writer
    stores it ('<id>-<safe name>' with the file the user chose as its original name, no format recorded)."""

    from tests.utils.session_files import read_session_payload, write_session_file

    data = _bed3(tmp_path / name)
    circular_cli.circular_main([
        "--gbk", str(_HMMT), "-o", str(tmp_path / "cli"), "-f", "svg", "--depth_track", str(data), "--save_session",
    ])
    if not web:
        return tmp_path / "cli.gbdraw"
    payload = read_session_payload(tmp_path / "cli.gbdraw")
    (track,) = payload["drawings"][0]["renderRequest"]["diagramOptions"]["depthTracks"]
    track.pop("format", None)
    resource_id = track["source"]["resourceId"]
    payload["resources"][resource_id]["name"] = f"{resource_id}-peaks.bed"
    payload["webFiles"] = {**payload.get("webFiles", {}), "resourceOriginalNames": {resource_id: name}}
    write_session_file(tmp_path / "web.gbdraw", payload)
    return tmp_path / "web.gbdraw"


def _drawn_labels(request, tmp_path: Path, stem: str) -> list[str]:
    from gbdraw.api import render_request

    svg = tmp_path / f"{stem}.svg"
    svg.write_text(render_request(request).drawing.tostring(), encoding="utf-8")
    return _axis_labels(svg)


@pytest.mark.parametrize(
    ("name", "web", "drawn"),
    [("peaks.bed~", False, "[0–9x]"), ("peaks.bed~", True, "[0–9x]"), ("サイト.bedファイル", False, "[0–9x]"),
     ("サイト.bed", False, "[0–2x]")],
    ids=["cli-saved", "web-saved", "non-latin-cli-saved", "bed-cli-saved"],
)
def test_a_region_drawing_reads_a_depth_file_as_its_source_drawing_does(
    tmp_path: Path, name: str, web: bool, drawn: str,
) -> None:
    """Review r4a R-1: a region drawing copies each depth series with ``dataclasses.replace``, which made the series
    again from the path of the copy the Session replay reads ('peaks.bed'), so 'peaks.bed~' turned BED in the derived
    drawing (and its request recorded format 'bed') while the source drawing read it by its columns. A file named
    .bed stays BED."""

    from gbdraw.api import RegionSelection, derive_region_drawing
    from gbdraw.session import materialize_session, session_to_request

    session = _cli_session_of(tmp_path, name, web=web)
    with materialize_session(session, output_directory=tmp_path / "materialized") as materialized:
        source = session_to_request(materialized)
        key = source.records[0].record_key
        derived = derive_region_drawing(materialized, [RegionSelection(record_key=key, start=1, end=16569)])
        (track,) = derived.drawing.request.options.depth_tracks
        expected = "auto" if drawn == "[0–9x]" else "bed"
        assert source.options.depth_tracks[0].read_format == track.read_format == expected
        encoded = encode_canonical_request(derived.drawing.request)
        (written,) = encoded.payload["diagramOptions"]["depthTracks"]
        # The stated Auto, and the file under the name it was read by, which gives the format back.
        assert "format" not in written
        assert depth_file_format_of_names("auto", [encoded.file_names[written["source"]["resourceId"]]]) == expected
        derived_labels = _drawn_labels(derived.drawing.request, tmp_path, "derived")
    assert _axis_labels(tmp_path / "cli.svg") == derived_labels == [drawn]


def test_a_paste_into_a_drawing_of_a_file_not_named_as_bed_reads_it_by_its_columns(tmp_path: Path) -> None:
    """Review r4a R-1, the paste path: a paste adds an empty per-record source for each record it adds
    (``dataclasses.replace``), which read the format again from the copy's name ('peaks.bed'), so the target's
    'peaks.bed~' series turned BED."""

    from gbdraw.api import LinearDiagramOptions, LinearDiagramRequest, RegionSelection, save_session_document
    from gbdraw.api.region_drawing import paste_region_request
    from gbdraw.session import materialize_session, session_to_request

    data = _bed3(tmp_path / "peaks.bed~")
    request = LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(_HMMT)),),
        options=LinearDiagramOptions(depth_tracks=(DepthTrackInput(source=(data,)),)),
    )
    save_session_document(tmp_path / "api.gbdraw", request=request)
    with materialize_session(tmp_path / "api.gbdraw", output_directory=tmp_path / "materialized") as materialized:
        target = session_to_request(materialized)
        key = target.records[0].record_key
        pasted = paste_region_request(target, [RegionSelection(record_key=key, start=1, end=8000)], target)
        (track,) = pasted.request.options.depth_tracks
        assert pasted.pasted_record_keys and isinstance(track.source, tuple) and track.source[-1] is None
        assert target.options.depth_tracks[0].read_format == track.read_format == "auto"
        assert set(_drawn_labels(pasted.request, tmp_path, "pasted")) == {"[0–9x]"}


def test_every_copy_of_a_depth_series_keeps_the_names_its_format_was_read_from(tmp_path: Path) -> None:
    """Review r4a R-1: the name rule applies once, when a series is made; a copy (``dataclasses.replace``) keeps the
    names it was read from, whatever its paths are named, and so keeps its format."""

    from dataclasses import replace

    data = _bed3(tmp_path / "peaks.bed~")
    copy = _bed3(tmp_path / "peaks.bed")
    made = DepthTrackInput(source=(data,))
    named = DepthTrackInput(source=(copy,), file_names={str(copy): "peaks.bed~"})
    for track, path in ((made, data), (named, copy)):
        for moved in (replace(track, source=path), replace(track, source=(path, None)), replace(track, height=10.0)):
            assert moved.read_format == "auto"
            assert moved.file_name(path) == "peaks.bed~"
    assert replace(DepthTrackInput(source=copy), source=data).read_format == "auto"
    assert DepthTrackInput(source=data) == DepthTrackInput(source=data, file_names={str(data): "other.txt"})


@pytest.mark.parametrize(
    "first",
    ["path", "path-and-none", "table"],
)
@pytest.mark.parametrize("new", ["path", "path-and-none"])
def test_a_new_file_given_to_a_copy_of_a_depth_series_is_read_by_its_own_name(
    tmp_path: Path, first: str, new: str,
) -> None:
    """Review r5a A-2: the names a series kept belonged to its old files, so ``replace(track, source=<new.bed>)`` read
    the new file by the old file's name ('data.txt': by its columns) while ``DepthTrackInput(source=<new.bed>)`` reads
    it as BED. The names are kept by path: a new path is read by its own name."""

    from dataclasses import replace

    data = _bed3(tmp_path / "data.txt")
    bed = _bed3(tmp_path / "new.bed")
    source: object = {
        "path": data,
        "path-and-none": (data, None),
        "table": pd.DataFrame({"position": [1, 2], "depth": [1.0, 2.0]}),
    }[first]
    track = DepthTrackInput(source=source)
    assert track.read_format == "auto"
    moved = replace(track, source=bed if new == "path" else (bed, None))
    assert moved.read_format == DepthTrackInput(source=bed).read_format == "bed"
    assert moved.file_name(bed) == "new.bed"


@pytest.mark.parametrize("new", ["path", "path-and-none"])
def test_a_copy_given_a_file_not_named_as_bed_reads_it_as_a_series_made_from_it_does(tmp_path: Path, new: str) -> None:
    """OV-4146 (D-52): the format the name 'peaks.bed' gave was stored in the series' own ``format``, which every copy
    keeps, so ``replace(track, source=<data.txt>)`` read a 3-column data.txt as BED ([0–2x]) while
    ``DepthTrackInput(source=<data.txt>)`` reads it by its columns ([0–9x]). ``format`` holds what the caller stated;
    the format the files are read in is derived from it and the names the files were given as."""

    from dataclasses import replace

    from gbdraw.api import RenderOutputRequest

    bed = _bed3(tmp_path / "peaks.bed")
    data = _bed3(tmp_path / "data.txt")
    new_source: object = data if new == "path" else (data, None)
    track = DepthTrackInput(source=bed)
    assert (track.format, track.read_format) == ("auto", "bed")
    moved = replace(track, source=new_source)
    made = DepthTrackInput(source=new_source)
    assert (moved.format, moved.read_format) == (made.format, made.read_format) == ("auto", "auto")
    stated = replace(DepthTrackInput(source=bed, format="bed"), source=new_source)
    assert (stated.format, stated.read_format) == ("bed", "bed")
    if new != "path":
        return  # one record, one source
    labels = {
        stem: _drawn_labels(
            replace(_request(series), output=RenderOutputRequest(output_directory=tmp_path / stem)), tmp_path, stem,
        )
        for stem, series in (("moved", moved), ("made", made), ("stated", stated))
    }
    assert labels == {"moved": ["[0–9x]"], "made": ["[0–9x]"], "stated": ["[0–2x]"]}


@pytest.mark.parametrize("name", ["peaks.bed~", "サイト.bedファイル"])
@pytest.mark.parametrize("web", [False, True], ids=["cli-saved", "web-saved"])
@pytest.mark.parametrize("saved", ["replayed", "derived"])
def test_a_replayed_or_derived_request_saved_as_a_new_session_draws_as_before_save(
    tmp_path: Path, name: str, web: bool, saved: str,
) -> None:
    """Review r5a A-1: the Python writer named a depth file by its copy's name ('peaks.bed', the file a replay
    reads), so a replayed or region-derived request saved as a new Session stored 'peaks.bed' and its replay drew the
    3-column file as BED. It names the file by the name the track read its format from."""

    from gbdraw.api import RegionSelection, derive_region_drawing, save_session_document
    from gbdraw.session import materialize_session, session_to_request

    session = _cli_session_of(tmp_path, name, web=web)
    with materialize_session(session, output_directory=tmp_path / "materialized") as materialized:
        request = session_to_request(materialized)
        if saved == "derived":
            key = request.records[0].record_key
            request = derive_region_drawing(
                materialized, [RegionSelection(record_key=key, start=1, end=16569)],
            ).drawing.request
        before = _drawn_labels(request, tmp_path, "before")
        save_session_document(tmp_path / "saved.gbdraw", request=request)
    circular_cli.circular_main(["--session", str(tmp_path / "saved.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])
    assert before == _axis_labels(tmp_path / "replay.svg") == _axis_labels(tmp_path / "cli.svg") == ["[0–9x]"]


def test_a_session_file_stored_under_a_name_its_copy_does_not_keep_reads_by_that_name(tmp_path: Path) -> None:
    """Review r4a R-2: a resource Web Load names by its stored name ('peaks.bed~', which no writer of ours stores but a
    Session may hold) was read by the name of the replay's copy ('peaks.bed'), so the replay drew it as BED while the
    Web, which stages the file under 'peaks.bed~', reads it by its columns."""

    from tests.utils.session_files import read_session_payload, write_session_file

    payload = read_session_payload(_cli_session_of(tmp_path, "peaks.bed~", web=False))
    for owner in (payload, *payload["drawings"]):
        owner.pop("webFiles", None)
    (track,) = payload["drawings"][0]["renderRequest"]["diagramOptions"]["depthTracks"]
    track.pop("format", None)
    payload["resources"][track["source"]["resourceId"]]["name"] = "peaks.bed~"
    write_session_file(tmp_path / "stored.gbdraw", payload)

    circular_cli.circular_main(["--session", str(tmp_path / "stored.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])

    assert _axis_labels(tmp_path / "replay.svg") == ["[0–9x]"]


# --- Circular figure bounds ------------------------------------------------------------------------------------------


def test_a_circular_figure_keeps_room_for_a_line_series_stroke() -> None:
    # The stroke safety of a Circular figure read the base Depth paint, whose stroke is the Depth outline (none
    # here); a line series strokes its value line in its colour at the Depth stroke width, so a wide one painted past
    # the figure's bounds (OV-3747).
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

    from gbdraw.api.assembly_inputs import CircularAssemblyInputs
    from gbdraw.api.config import apply_config_overrides
    from gbdraw.api.diagram import assemble_circular_diagram_from_record
    from gbdraw.render.composition import applied_composition_plan

    record = SeqRecord(Seq("ATGC" * 30), id="rec1", name="rec1")
    record.annotations["molecule_type"] = "DNA"
    table = pd.DataFrame({"reference_name": ["rec1"] * 4, "position": [1, 2, 10, 30], "depth": [10, 20, 40, 80]})
    cfg = apply_config_overrides(None, {"objects.depth.stroke_color": "none", "objects.depth.stroke_width": 20.0})

    def primary_width(style: str) -> float:
        canvas = assemble_circular_diagram_from_record(
            record,
            CircularAssemblyInputs(
                depth_tracks=(DepthTrackInput(source=table, style=style),),  # type: ignore[arg-type]
                cfg=cfg,
                legend="none",
                circular_track_slots=["depth:depth", "features:features"],
            ),
        )
        primary = next(item for item in applied_composition_plan(canvas).placements if item.role == "primary")
        return float(primary.final_bounds.width)

    # Half the 20 px line (10 px) past the outer ring on both sides, where the other strokes keep 2.5 px.
    assert primary_width("line") - primary_width("area") == pytest.approx(2 * (10.0 - 2.5))


# --- Session ---------------------------------------------------------------------------------------------------------


SERIES_SESSION = Path(__file__).resolve().parent / "fixtures/sessions/HmmtDNA-depth-series-settings.v51-cli.gbdraw"


def test_a_cli_session_with_series_settings_replays_as_it_was_drawn(tmp_path: Path) -> None:
    from gbdraw.api import load_session_document
    from gbdraw.session import session_drawing_artifacts

    drawing = session_drawing_artifacts(load_session_document(SERIES_SESSION), "circular").fields
    stored = drawing["renderRequest"]["diagramOptions"]["depthTracks"]
    assert [{key: track.get(key) for key in ("format", "agg", "style", "baseline", "minValue", "unit")} for track in stored] == [
        {"format": "bedgraph", "agg": None, "style": None, "baseline": None, "minValue": -3.0, "unit": ""},
        {"format": None, "agg": "max", "style": "line", "baseline": 0.5, "minValue": "auto", "unit": None},
    ]

    circular_cli.circular_main(["--session", str(SERIES_SESSION), "-o", str(tmp_path / "replay"), "-f", "svg"])

    svg = (tmp_path / "replay.svg").read_text(encoding="utf-8")
    assert re.findall(r">(\[[^<]*\])<", svg) == ["[-3–2]", "[-2.5–1.49x]"]
    assert 'stroke="#2f855a"' in svg and 'fill="#c53030"' in svg


_COMPATIBILITY_DEPTH_VALUES = {
    "depth_file": lambda path: str(path),
    "depth_files": lambda path: (str(path),),
    "depth_track_files": lambda path: ((str(path),),),
}


@pytest.mark.parametrize("field", sorted(_COMPATIBILITY_DEPTH_VALUES))
@pytest.mark.parametrize(("name", "drawn"), [("peaks.bed", "[0–2x]"), ("data.txt", "[0–9x]")])
def test_a_compatibility_depth_file_draws_as_its_saved_session_replays(
    tmp_path: Path, field: str, name: str, drawn: str,
) -> None:
    """Review r7a N-2: the renderer read a compatibility depth file (``depth_file``, ``depth_files``,
    ``depth_track_files``) by its columns, while the request writer projected it onto ``DepthTrackInput``, whose
    ``read_format`` reads a file named .bed as BED, so 'peaks.bed' drew [0–9x] directly and [0–2x] after Save and
    replay. One projection reads both; a file not named .bed reads by its columns both ways."""

    from gbdraw.api import save_session_document
    from gbdraw.session import materialize_session, session_to_request

    data = _bed3(tmp_path / name)
    request = CircularDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(_HMMT)),),
        options=CircularDiagramOptions(**{field: _COMPATIBILITY_DEPTH_VALUES[field](data)}),
        output=RenderOutputRequest(output_directory=tmp_path / "direct"),
    )
    direct = render_request(request).drawing.tostring()
    save_session_document(tmp_path / "s.gbdraw", request=request)
    with materialize_session(tmp_path / "s.gbdraw", output_directory=tmp_path / "materialized") as materialized:
        replayed = render_request(session_to_request(materialized)).drawing.tostring()

    assert re.findall(r">(\[[^<]*\])<", direct) == re.findall(r">(\[[^<]*\])<", replayed) == [drawn]
    assert direct == replayed
