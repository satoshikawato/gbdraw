"""The Auto Circular definition font (PD-OI-078 scenario revision 4, AUTO-DEFINITION-FONT-SHRINK, OV-3323).

When no surface sets the definition font and the 18 px definition, after the tracks are placed around it, meets a
drawn track by the notice's own test, the tracks, labels and ticks stay as at 18 px and only the definition is drawn
at the first size from 17.5 px down by 0.5 px (smallest 6 px) at which no line of any record meets a track. A set
size, an explicit ``center_reserved_radius`` and Linear diagrams are unchanged.
"""

from __future__ import annotations

import copy
import re
import sys
from pathlib import Path

import pytest
from Bio import SeqIO

from gbdraw.labels import circular_fit as circular_fit_module

REPO_ROOT = Path(__file__).resolve().parents[1]
TEST_INPUTS = REPO_ROOT / "tests" / "test_inputs"
HMMTDNA = TEST_INPUTS / "HmmtDNA.gbk"
MERS_COV = TEST_INPUTS / "MERS-CoV.gbk"

_DEFINITION_GROUP = re.compile(r'<g [^>]*data-gbdraw-role="record-definition"[^>]*>.*?</g>', re.S)
_FONT_SIZE = re.compile(r'font-size="([0-9.]+)"')


def _draw(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    name: str,
    *args: str,
    mode: str = "circular",
) -> tuple[str, str]:
    """The SVG and the standard error of one ``gbdraw`` run."""

    from gbdraw import cli

    monkeypatch.setattr(circular_fit_module.time, "monotonic", lambda: 0.0)
    output = tmp_path / name
    monkeypatch.setattr(sys, "argv", ["gbdraw", mode, *args, "-o", str(output), "-f", "svg"])
    cli.main()
    return output.with_suffix(".svg").read_text(), capsys.readouterr().err


def _definition_sizes(svg: str) -> list[set[float]]:
    """The font sizes of each drawn definition group, in drawing order."""

    return [{float(size) for size in _FONT_SIZE.findall(group)} for group in _DEFINITION_GROUP.findall(svg)]


def _outside_definitions(svg: str) -> str:
    return _DEFINITION_GROUP.sub("", svg)


def _definition_warnings(err: str) -> list[str]:
    return [line for line in err.splitlines() if "definition line" in line or "Definition lines" in line]


@pytest.mark.circular
@pytest.mark.parametrize(
    ("width", "drawn"),
    [("176mm", 18.0), ("174mm", 17.5), ("130mm", 9.5), ("120mm", 7.5), ("116.6mm", 6.5)],
)
def test_an_auto_definition_over_a_track_is_drawn_at_the_largest_size_that_clears(
    width: str,
    drawn: float,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """HmmtDNA: 18 px lines meet the tracks below 176 mm. Auto draws the first size that clears, with no notice,
    and the figure outside the definition is the one a set 18 draws (today's figure)."""

    auto, auto_err = _draw(tmp_path, monkeypatch, capsys, "auto", "--gbk", str(HMMTDNA), "--figure_width", width)
    set_18, set_err = _draw(
        tmp_path, monkeypatch, capsys, "set18", "--gbk", str(HMMTDNA), "--figure_width", width,
        "--definition_font_size", "18",
    )

    assert _definition_sizes(auto) == [{drawn}]
    assert _definition_warnings(auto_err) == []
    assert _outside_definitions(auto) == _outside_definitions(set_18)
    if drawn == 18.0:
        assert auto == set_18 and _definition_warnings(set_err) == []
    else:
        assert _definition_sizes(set_18) == [{18.0}]
        assert _definition_warnings(set_err) != []


@pytest.mark.circular
def test_a_set_18_keeps_its_size_and_its_notice(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """A size the user set is never changed: a set 18 at 130 mm draws 18 px over the tracks and warns as before."""

    svg, err = _draw(
        tmp_path, monkeypatch, capsys, "set18", "--gbk", str(HMMTDNA), "--figure_width", "130mm",
        "--definition_font_size", "18",
    )

    assert _definition_sizes(svg) == [{18.0}]
    assert _definition_warnings(err) == [
        "WARNING: NC_012920.1: 4 definition lines do not fit at 18 pt (4 lines overlap a track). The figure is drawn."
    ]


@pytest.mark.circular
@pytest.mark.parametrize("extra", [(), ("--no_track_narrowing",)], ids=["default", "no-track-narrowing"])
def test_mers_cov_default_draws_its_definition_at_14_5_px_without_a_notice(
    extra: tuple[str, ...], tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """MERS-CoV's CLI default: the GC rings keep their widths and the definition is drawn at 14.5 px; switching
    narrowing off gives the same figure."""

    auto, err = _draw(tmp_path, monkeypatch, capsys, "auto", "--gbk", str(MERS_COV), *extra)
    set_18, _ = _draw(
        tmp_path, monkeypatch, capsys, "set18", "--gbk", str(MERS_COV), *extra, "--definition_font_size", "18"
    )

    assert _definition_sizes(auto) == [{14.5}]
    assert _definition_warnings(err) == []
    assert _outside_definitions(auto) == _outside_definitions(set_18)


@pytest.mark.circular
def test_an_explicit_center_reserved_radius_keeps_the_auto_font(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """With an explicit ``center_reserved_radius`` the font is not chosen: Auto draws 18 px as a set 18 does."""

    args = ("--gbk", str(HMMTDNA), "--figure_width", "130mm", "--center_reserved_radius", "20")
    auto, auto_err = _draw(tmp_path, monkeypatch, capsys, "auto", *args)
    set_18, set_err = _draw(tmp_path, monkeypatch, capsys, "set18", *args, "--definition_font_size", "18")

    assert _definition_sizes(auto) == [{18.0}]
    assert auto == set_18
    assert _definition_warnings(auto_err) == _definition_warnings(set_err)


@pytest.mark.linear
def test_a_linear_definition_keeps_its_font(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Linear definitions are not chosen: Auto draws what the Linear default sets."""

    auto, _ = _draw(tmp_path, monkeypatch, capsys, "auto", "--gbk", str(HMMTDNA), mode="linear")
    set_default, _ = _draw(
        tmp_path, monkeypatch, capsys, "set", "--gbk", str(HMMTDNA), "--definition_font_size", "24", mode="linear"
    )

    assert auto == set_default


def _two_records(tmp_path: Path, name: str, organism: str) -> Path:
    """HmmtDNA and a copy of it named ``organism`` (another record ID), in one file."""

    first = SeqIO.read(str(HMMTDNA), "genbank")
    second = copy.deepcopy(first)
    second.id = second.name = "COPY_1"
    for feature in second.features:
        if feature.type == "source":
            feature.qualifiers["organism"] = [organism]
    second.annotations["organism"] = organism
    path = tmp_path / f"{name}.gb"
    SeqIO.write([first, second], str(path), "genbank")
    return path


@pytest.mark.circular
def test_every_record_of_a_canvas_draws_one_auto_size(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """One size for every record of a figure: the first size at which no line of any record meets a track, also
    for a record that would clear at a larger size alone."""

    args = ("--multi_record_canvas", "--figure_width", "200mm")
    same, same_err = _draw(
        tmp_path, monkeypatch, capsys, "same", "--gbk", str(_two_records(tmp_path, "same", "Homo sapiens")), *args
    )
    wider, wider_err = _draw(
        tmp_path, monkeypatch, capsys, "wider",
        "--gbk", str(_two_records(tmp_path, "wider", "Homo sapiens neanderthalensis")), *args,
    )

    (same_size,) = set().union(*_definition_sizes(same))
    (wider_size,) = set().union(*_definition_sizes(wider))
    assert len(_definition_sizes(same)) == len(_definition_sizes(wider)) == 2
    assert wider_size < same_size < 18.0
    assert _definition_warnings(same_err) == _definition_warnings(wider_err) == []


@pytest.mark.circular
def test_the_drawn_auto_size_is_in_the_result_and_the_request_keeps_auto() -> None:
    """Requested and effective values (OIPC-C02): the record's track-slot geometry holds the drawn size; the
    config the figure was drawn with keeps the Auto start size."""

    from gbdraw.api.diagram import build_circular_diagram
    from gbdraw.api.options import CircularDiagramOptions

    record = SeqIO.read(str(MERS_COV), "genbank")
    options = CircularDiagramOptions()
    drawing = build_circular_diagram(record, options=options)

    (geometry,) = drawing._gbdraw_track_slot_geometry["records"]
    assert geometry["definitionFontSizePx"] == 14.5
    assert options.config_overrides is None


@pytest.mark.parametrize("interval", [None, 30])
def test_a_font_only_fit_row_config_is_the_config_the_overrides_build(interval: int | None) -> None:
    """The candidate sizes replace the font leaf in place; the config equals the one the overrides build, with
    the interval following the font unless it does not follow the config's own."""

    from gbdraw.api.config import apply_config_overrides
    from gbdraw.config.modify import with_config_overrides, with_fit_row_overrides

    path = "objects.definition.circular.font_size"
    config = apply_config_overrides(
        None, None if interval is None else {"objects.definition.circular.interval": interval}
    )
    expected_overrides: dict[str, object] = {path: 11.5}
    if interval is not None:
        expected_overrides["objects.definition.circular.interval"] = interval
    assert with_fit_row_overrides(config, {path: 11.5}) == with_config_overrides(config, expected_overrides)
