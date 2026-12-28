"""The Auto Circular definition font (PD-OI-078 scenario revision 4, AUTO-DEFINITION-FONT-SHRINK, OV-3323).

When no surface sets the definition font and the 18 px definition, after the tracks are placed around it, meets a
drawn track by the notice's own test, the tracks, labels and ticks stay as at 18 px and only the definition is drawn
at the first size from 17.5 px down by 0.5 px (smallest 6 px) at which no line of any record meets a track. A set
size, an explicit ``center_reserved_radius`` and Linear diagrams are unchanged.
"""

from __future__ import annotations

import copy
import json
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
        "WARNING: NC_012920.1: 4 definition lines do not fit at 18 px (4 lines overlap a track). The figure is drawn."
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


def _two_records(tmp_path: Path, name: str, record_id: str) -> Path:
    """HmmtDNA and a copy of it with the record ID ``record_id`` (a line of its centre definition), in one file."""

    first = SeqIO.read(str(HMMTDNA), "genbank")
    second = copy.deepcopy(first)
    second.id = second.name = record_id
    path = tmp_path / f"{name}.gb"
    SeqIO.write([first, second], str(path), "genbank")
    return path


@pytest.mark.circular
def test_every_record_of_a_canvas_draws_one_auto_size(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """One size for every record of a figure: the first size at which no line of any record meets a track, also
    for a record that would clear at a larger size alone (HmmtDNA's own record draws 11.5 px beside a short ID and
    9.5 px beside a longer one)."""

    args = ("--multi_record_canvas", "--figure_width", "200mm")
    short, short_err = _draw(
        tmp_path, monkeypatch, capsys, "short", "--gbk", str(_two_records(tmp_path, "short", "COPY_1")), *args
    )
    longer, longer_err = _draw(
        tmp_path, monkeypatch, capsys, "longer", "--gbk", str(_two_records(tmp_path, "longer", "NC_012920_C.1")), *args
    )

    assert _definition_sizes(short) == [{11.5}, {11.5}]
    assert _definition_sizes(longer) == [{9.5}, {9.5}]
    assert _definition_warnings(short_err) == _definition_warnings(longer_err) == []


@pytest.mark.circular
def test_the_drawn_auto_size_is_in_the_result_only() -> None:
    """Requested and effective values (OIPC-C02): the record's track-slot geometry holds the drawn size."""

    from gbdraw.api.diagram import build_circular_diagram
    from gbdraw.api.options import CircularDiagramOptions

    record = SeqIO.read(str(MERS_COV), "genbank")
    (geometry,) = build_circular_diagram(record, options=CircularDiagramOptions())._gbdraw_track_slot_geometry["records"]
    assert geometry["definitionFontSizePx"] == 14.5


def _saved_request(path: Path) -> dict[str, object]:
    import zipfile

    with zipfile.ZipFile(path) as archive:
        (drawing,) = json.loads(archive.read("gbdraw-session.json"))["drawings"]
    return drawing["renderRequest"]


@pytest.mark.circular
@pytest.mark.parametrize(("set_size", "drawn"), [(None, 14.5), ("18", 18.0)], ids=["auto", "set-18"])
def test_a_saved_session_keeps_auto_or_the_set_size(
    set_size: str | None,
    drawn: float,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """The Session's request keeps Auto (no definition font, the config at the 18 px start) and replays the Auto
    size; a set 18 is saved as set and replays as 18, not as Auto."""

    session = tmp_path / f"{drawn}.gbdraw"
    extra = () if set_size is None else ("--definition_font_size", set_size)
    svg, _ = _draw(tmp_path, monkeypatch, capsys, "drawn", "--gbk", str(MERS_COV), *extra, "--session_output", str(session))
    replayed, _ = _draw(tmp_path, monkeypatch, capsys, "replayed", "--session", str(session))

    request = _saved_request(session)
    options = request["diagramOptions"]
    assert isinstance(options, dict)
    font = (options.get("configOverrides") or {}).get("objects.definition.circular.font_size")
    assert font == (None if set_size is None else float(set_size))
    assert "14.5" not in json.dumps(request)
    assert _definition_sizes(svg) == _definition_sizes(replayed) == [{drawn}]


# The Python API Session cases Web Load reads too (the twin row of tools/twins.json).
_FULL_CONFIG_CASES = json.loads(
    (REPO_ROOT / "tests" / "fixtures" / "circular-definition-font-set-vectors.json").read_text(encoding="utf-8")
)["cases"]


@pytest.mark.circular
@pytest.mark.parametrize("case", _FULL_CONFIG_CASES, ids=lambda case: f"full-config-{case['fullConfigSize']}")
def test_a_python_api_session_with_a_full_config_replays_its_size_or_auto(
    case: dict[str, float | None],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A Python API Session whose Circular request holds a full config and no override: a size other than the
    packaged start size is set and the CLI replay draws it; the start size is Auto. Web Load reads the same
    (tests/web/session-cli-compatibility.test.mjs, 'Load reads a Python API full-config ...')."""

    from gbdraw.api import CircularDiagramRequest, InMemoryRecordSource, RecordInput, RenderOutputRequest
    from gbdraw.api.diagram import _resolve_diagram_options_config
    from gbdraw.api.options import CircularDiagramOptions
    from gbdraw.config.modify import with_config_overrides
    from gbdraw.session import save_session_document

    size = float(case["fullConfigSize"] or 0)
    drawn = 14.5 if case["set"] is None else float(case["set"])  # MERS-CoV's Auto size
    config = with_config_overrides(
        _resolve_diagram_options_config(CircularDiagramOptions()), {"objects.definition.circular.font_size": size}
    )
    session = tmp_path / "api.gbdraw"
    save_session_document(
        session,
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(SeqIO.read(MERS_COV, "genbank"))),),
            options=CircularDiagramOptions(config=config),
            output=RenderOutputRequest(output_prefix="api", formats=("svg",)),
        ),
    )
    options = _saved_request(session)["diagramOptions"]
    assert isinstance(options, dict)
    assert options["config"]["objects"]["definition"]["circular"]["font_size"] == size
    assert (options.get("configOverrides") or {}).get("objects.definition.circular.font_size") is None
    replayed, _ = _draw(tmp_path, monkeypatch, capsys, "replayed", "--session", str(session))
    assert _definition_sizes(replayed) == [{drawn}]
    # The lines are spaced by the interval the request sets, else by the one that follows the drawn size.
    from gbdraw.config.models.objects import circular_definition_interval_for_font

    interval = case["setInterval"]
    expected = circular_definition_interval_for_font(drawn) if interval is None else float(interval)
    ys = [float(y) for y in _LINE_Y.findall(_DEFINITION_GROUP.search(replayed).group(0))]
    assert {b - a for a, b in zip(ys, ys[1:])} == {2.0 * expected}


V0145_SET_18_SESSION = REPO_ROOT / "tests" / "fixtures" / "sessions" / "MERS-CoV-definition-font-18.v50-cli0145.gbdraw-session.json.gz"


V0145_TWO_MODE_SESSION = (
    REPO_ROOT / "tests" / "fixtures" / "sessions" / "MERS-CoV-two-mode-linear-font-10.v50-cli0145.gbdraw-session.json.gz"
)
_DEFINITION_FONT_PATH = "objects.definition.circular.font_size"


def _v0145_session(path: Path, tmp_path: Path, name: str, flag: str | None = "--definition_font_size") -> Path:
    """The v0.14.5 Session ``path`` as a JSON file; ``flag`` replaces the
    ``--definition_font_size`` of its top-level CLI record, None removes it."""

    import gzip

    data = json.loads(gzip.decompress(path.read_bytes()))
    args = data["cliInvocation"]["args"]
    if "--definition_font_size" in args:
        index = args.index("--definition_font_size")
        args[index : index + 2] = [] if flag is None else [flag, args[index + 1]]
    session = tmp_path / f"{name}.gbdraw-session.json"
    session.write_text(json.dumps(data), encoding="utf-8")
    return session


def _drawing_overrides(document: dict, mode: str) -> dict[str, object]:
    """The config overrides of the ``mode`` drawing of a Session 51 document."""

    (drawing,) = [item for item in document["drawings"] if item["renderRequest"]["mode"] == mode]
    return dict(drawing["renderRequest"]["diagramOptions"].get("configOverrides") or {})


@pytest.mark.circular
@pytest.mark.parametrize(
    ("flag", "drawn"),
    [("--definition_font_size", 18.0), ("--definition_font", 18.0), (None, 14.5)],
    ids=["set-18", "abbreviated-flag", "auto"],
)
def test_a_v0145_cli_session_keeps_the_size_its_command_set(
    flag: str | None,
    drawn: float,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """The v0.14.5 CLI kept ``--definition_font_size`` only in ``cliInvocation.args`` and wrote 18 into the full
    config whether it was set or not. A set 18, also given by an abbreviation argparse took (``--definition_font``),
    is drawn at 18 px with its notice by a replay, a re-save and the Session that re-save and
    ``upgrade_session_document`` write, which keep it as a config override; the same Session without the flag (the
    file that writer wrote without it, or with the abbreviation, but for its names) is drawn at the Auto size."""

    import zipfile

    from gbdraw.session import materialize_session, session_to_request, upgrade_session_document

    session = _v0145_session(V0145_SET_18_SESSION, tmp_path, "v0145", flag)
    expected = None if flag is None else 18.0

    with materialize_session(session, output_directory=tmp_path) as materialized:
        overrides = session_to_request(materialized).options.config_overrides or {}
    replayed, err = _draw(tmp_path, monkeypatch, capsys, "replayed", "--session", str(session))
    resaved = tmp_path / "resaved.gbdraw"
    redrawn, resave_err = _draw(
        tmp_path, monkeypatch, capsys, "redrawn", "--session", str(session), "--session_output", str(resaved)
    )
    with zipfile.ZipFile(resaved) as archive:
        resaved_document = json.loads(archive.read("gbdraw-session.json"))
    replayed_resave, _ = _draw(tmp_path, monkeypatch, capsys, "replayed_resave", "--session", str(resaved))

    assert overrides.get(_DEFINITION_FONT_PATH) == expected
    assert _drawing_overrides(upgrade_session_document(session).document.to_dict(), "circular").get(
        _DEFINITION_FONT_PATH
    ) == expected
    assert _drawing_overrides(resaved_document, "circular").get(_DEFINITION_FONT_PATH) == expected
    assert _definition_sizes(replayed) == _definition_sizes(redrawn) == _definition_sizes(replayed_resave) == [{drawn}]
    assert bool(_definition_warnings(err)) is bool(_definition_warnings(resave_err)) is (flag is not None)


@pytest.mark.circular
@pytest.mark.parametrize("protection", ["box", "halo"])
def test_a_v0145_cli_session_with_a_definition_font_keeps_its_label_protection(
    protection: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A v0.14.5 CLI Session drawn with ``--label_protection box`` (or ``halo``) and ``--definition_font_size`` stores
    the protection only in its full config; the definition font the replay keeps as a config override does not
    turn it into an older writer's ``none``: replay, re-save and ``upgrade_session_document`` keep it."""

    import zipfile

    from gbdraw.api.diagram import _resolve_diagram_options_config
    from gbdraw.session import materialize_session, session_to_request, upgrade_session_document
    from gbdraw.session_legacy_values import CIRCULAR_LABEL_PROTECTION_PATH

    session = _v0145_session(V0145_SET_18_SESSION, tmp_path, "v0145")
    data = json.loads(session.read_text(encoding="utf-8"))
    data["renderRequest"]["diagramOptions"]["config"]["labels"]["circular"]["protection"] = protection
    data["cliInvocation"]["args"][-4:-4] = ["--label_protection", protection]
    session.write_text(json.dumps(data), encoding="utf-8")

    with materialize_session(session, output_directory=tmp_path) as materialized:
        options = session_to_request(materialized).options
    resaved = tmp_path / "resaved.gbdraw"
    _draw(tmp_path, monkeypatch, capsys, "redrawn", "--session", str(session), "--session_output", str(resaved))
    with zipfile.ZipFile(resaved) as archive:
        resaved_document = json.loads(archive.read("gbdraw-session.json"))
    upgraded = _drawing_overrides(upgrade_session_document(session).document.to_dict(), "circular")

    assert (options.config_overrides or {}).get(_DEFINITION_FONT_PATH) == 18.0
    assert _resolve_diagram_options_config(options).labels.circular.protection == protection
    assert _drawing_overrides(resaved_document, "circular")[CIRCULAR_LABEL_PROTECTION_PATH] == protection
    assert upgraded.get(CIRCULAR_LABEL_PROTECTION_PATH, protection) == protection


def test_a_session_reads_the_definition_font_flags_the_circular_parser_reads(capsys: pytest.CaptureFixture[str]) -> None:
    """The Session reader takes each spelling of ``--definition_font_size`` that ``gbdraw circular`` takes (a prefix
    that names no other option, with its value apart or after ``=``) and no other: it cannot call that parser, which
    is above it."""

    from gbdraw.circular import _circular_parser
    from gbdraw.session_migration import _definition_font_values

    parser = _circular_parser()
    option = "--definition_font_size"
    for end in range(2, len(option) + 1):
        for args in ([option[:end], "12"], [f"{option[:end]}=12"]):
            try:
                parsed = parser.parse_known_args(args)[0].definition_font_size
            except SystemExit:
                parsed = None
            capsys.readouterr()
            assert (_definition_font_values(args) == ["12"]) is (parsed == 12.0), args


@pytest.mark.circular
def test_a_v0145_two_mode_session_reads_each_drawing_s_own_cli_record(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """In a v0.14.5 Session whose Linear drawing was drawn with ``--definition_font_size 10`` and whose Circular
    drawing (``otherModeResult``) was drawn without it, the Circular drawing stays Auto: only a drawing's own CLI
    record of a Circular command sets its definition font size."""

    from gbdraw.session import materialize_session, session_to_request, upgrade_session_document

    session = _v0145_session(V0145_TWO_MODE_SESSION, tmp_path, "two-mode")

    with materialize_session(session, output_directory=tmp_path) as materialized:
        overrides = session_to_request(materialized, drawing="circular").options.config_overrides or {}
    replayed, err = _draw(tmp_path, monkeypatch, capsys, "replayed", "--session", str(session), "--drawing", "circular")
    upgraded = upgrade_session_document(session).document.to_dict()

    assert _DEFINITION_FONT_PATH not in overrides
    assert _DEFINITION_FONT_PATH not in _drawing_overrides(upgraded, "circular")
    assert _DEFINITION_FONT_PATH not in _drawing_overrides(upgraded, "linear")
    assert _definition_sizes(replayed) == [{14.5}]
    assert not _definition_warnings(err)


@pytest.mark.parametrize(
    ("source", "flag", "expected"),
    [
        (V0145_SET_18_SESSION, "--definition_font_size", 18.0),
        (V0145_SET_18_SESSION, None, None),
        (V0145_TWO_MODE_SESSION, "--definition_font_size", None),
    ],
    ids=["set-18", "auto", "two-mode"],
)
def test_web_load_of_a_v0145_cli_session_takes_the_size_its_command_set(
    source: Path, flag: str | None, expected: float | None, tmp_path: Path
) -> None:
    """Web Load reads a Session 46-50 itself and asks Python once for each request Python's reader changes: the
    Circular request of a v0.14.5 CLI Session whose command set the definition font size comes back with the size
    as a config override, as every Python reader reads it; a Session whose Circular command did not set it comes
    back with no request, so Load keeps the file's request and the drawing stays Auto."""

    from gbdraw.web_support.legacy_session import saved_protein_results_json

    session = _v0145_session(source, tmp_path, "web-load", flag)
    stored = json.loads(session.read_text(encoding="utf-8"))
    reply = json.loads(saved_protein_results_json(session.read_text(encoding="utf-8")))

    assert "error" not in reply, reply.get("error")
    assert reply["resources"] == {}
    if expected is None:
        assert reply["requests"] == {}
        return
    (circular,) = [stored["renderRequest"]] if stored["renderRequest"]["mode"] == "circular" else []
    assert list(reply["requests"]) == ["circular"]
    returned = reply["requests"]["circular"]
    assert returned["diagramOptions"]["configOverrides"][_DEFINITION_FONT_PATH] == expected
    without_font = copy.deepcopy(returned)
    del without_font["diagramOptions"]["configOverrides"][_DEFINITION_FONT_PATH]
    if not without_font["diagramOptions"]["configOverrides"]:
        del without_font["diagramOptions"]["configOverrides"]
    assert without_font == circular


_LINE_Y = re.compile(r'\sy="([-0-9.]+)"')


@pytest.mark.circular
@pytest.mark.parametrize("interval", [None, 20, 21])
def test_a_set_line_interval_stays_at_the_auto_size(interval: int | None) -> None:
    """The line interval follows the drawn Auto size unless the user set it: a set interval is kept, also one equal
    to the interval the 18 px start size derives (20)."""

    from gbdraw.api.diagram import build_circular_diagram
    from gbdraw.api.options import CircularDiagramOptions
    from gbdraw.config.models.objects import circular_definition_interval_for_font

    record = SeqIO.read(str(MERS_COV), "genbank")
    overrides = None if interval is None else {"objects.definition.circular.interval": interval}
    svg = build_circular_diagram(record, options=CircularDiagramOptions(config_overrides=overrides)).tostring()

    ((size,),) = _definition_sizes(svg)
    ys = [float(y) for y in _LINE_Y.findall(_DEFINITION_GROUP.search(svg).group(0))]
    assert size < 18.0
    expected = circular_definition_interval_for_font(size) if interval is None else interval
    assert {b - a for a, b in zip(ys, ys[1:])} == {2.0 * expected}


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
