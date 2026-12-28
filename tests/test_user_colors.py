"""User colors and SVG keywords are checked once, where gbdraw reads them (P10c, OV-245).

The check accepts what a renderer reads today (svgwrite's ``paint`` values and
the CSS color forms browsers read), except ``currentColor`` and ``inherit``
(OV-272), and rejects the rest with a gbdraw ``ValidationError``, so the SVG
elements need no svgwrite validation.
"""

from __future__ import annotations

import base64
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import pytest
from pandas import DataFrame
from svgwrite.data.colors import colornames as SVGWRITE_COLOR_NAMES
from svgwrite.data.typechecker import Full11TypeChecker

from gbdraw import cli
from gbdraw.analysis.conservation import conservation_track_gradient_colors
from gbdraw.analysis.depth_tracks import clone_depth_config
from gbdraw.api.diagram import resolve_feature_inputs
from gbdraw.api.prepared import ResolvedFeatureInputs
from gbdraw.api.request_render import _prepare_diagram_inputs
from gbdraw.config.modify import validate_config_overrides
from gbdraw.exceptions import ValidationError
from gbdraw.io import colors as color_io
from gbdraw.io.colors import is_user_color, load_default_colors, resolve_color_to_hex
from gbdraw.render.interactive_svg import InteractiveSvgContext
from gbdraw.session import load_session_document, materialize_session, session_to_request
from tests.utils.session_files import read_session_payload

REPO = Path(__file__).resolve().parents[1]
EXAMPLES = REPO / "examples"
GALLERY_SESSIONS = sorted((REPO / "gbdraw" / "web" / "gallery" / "sessions").iterdir())

# The documented user color domain: color keywords and names in any letter
# case, hex colors, and the CSS color functions browsers read.
ACCEPTED = (
    "red", "Red", "RED", " red ", "rebeccapurple", "none", "None",
    "transparent", "#abc", "#AABBCC", "#abcd", "#11223344",
    "rgb(1,2,3)", "rgb( 10 , 20 , 30 )", "rgb(10%,20%,30%)", "RGB(1,2,3)", "rgba(1,2,3,0.5)",
    "rgb(1 2 3 / 50%)", "hsl(120,50%,50%)", "hsla(120deg 50% 50% / .5)",
)
# OV-272 (Owner decision, 2026-10-10): svgwrite's paint type takes these, but
# Default colors and configuration override colors no longer do.
INHERITED_PAINT = ("currentColor", "currentcolor", "CURRENTCOLOR", "inherit", "Inherit")
# svgwrite's paint type also takes a paint reference, an ICC color, and an
# empty value (no paint); none is a documented user color (Owner decision
# 2026-10-10, D-38), so the CLI and the Python API reject them as the web app does.
SVG_PAINT_ONLY = ("url(#g)", "url(#g) red", "icc-color(x,1)")
EMPTY = ("", "   ")
# Values no renderer reads.
REJECTED = (
    "notacolor", "#ab", "#abcde", "#ggg", "#junk", "rgb(1,2)", "rgb(1,2,3,4,5)",
    "rgb(a,b,c)", "hsl(1,2)", "rgb(1,2,3)/", "url(", "nan",
    # OV-272: svgwrite paint keywords whose color the embedding document decides.
    *INHERITED_PAINT,
    *SVG_PAINT_ONLY,
)


def _run_cli(*args: str) -> None:
    argv = sys.argv
    sys.argv = ["gbdraw", *args]
    try:
        cli.main()
    finally:
        sys.argv = argv


def _tsv(tmp_path: Path, name: str, text: str) -> str:
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return str(path)


@pytest.mark.parametrize(
    "line",
    ["gc_content\tnotacolor", "CDS\tnotacolor", "skew_high\t#ggg", "CDS\tcurrentColor", "CDS\tinherit"],
)
def test_invalid_default_color_is_a_gbdraw_error(
    line: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # OV-245: origin/dev stopped with svgwrite's TypeError traceback.
    with pytest.raises(SystemExit) as stopped:
        _run_cli(
            "circular", "--gbk", str(EXAMPLES / "MellatMJNV.gb"),
            "-d", _tsv(tmp_path, "colors.tsv", f"{line}\n"),
            "-o", str(tmp_path / "out"), "-f", "svg",
        )
    assert stopped.value.code == 1
    feature_type, color = line.split("\t")
    assert f"ERROR: Invalid color {color!r} for feature type {feature_type!r} in the default colors" in (
        capsys.readouterr().err
    )
    assert not (tmp_path / "out.svg").exists()


@pytest.mark.parametrize("header", ["feature_type\tcolor", "Feature_Type\tColor"])
def test_default_colors_header_row_is_not_an_override(header: str, tmp_path: Path) -> None:
    # The Web writes `feature_type<TAB>color` above its -d rows (Run Info recipe, Generate request).
    colors = load_default_colors(_tsv(tmp_path, "colors.tsv", f"{header}\nCDS\t#ff0000\n"))
    assert "feature_type" not in set(colors["feature_type"].str.lower())
    assert colors.set_index("feature_type").at["CDS", "color"] == "#ff0000"
    resolve_feature_inputs(color_table=None, default_colors=colors, feature_visibility_table=None)


def _resolve_default_color_file(tmp_path: Path, text: str, *, load_comparison: bool) -> ResolvedFeatureInputs:
    return resolve_feature_inputs(
        color_table=None,
        default_colors=None,
        feature_visibility_table=None,
        default_color_overrides=color_io.read_default_color_overrides(_tsv(tmp_path, "colors.tsv", text)),
        load_comparison_colors=load_comparison,
    )


@pytest.mark.parametrize("load_comparison", [False, True])
def test_a_repeated_default_color_takes_its_last_row_with_and_without_comparisons(
    load_comparison: bool, tmp_path: Path
) -> None:
    # A repeated feature type in -d takes its last row, as the Web import keeps it, in every mode;
    # every reader of the table (the map, the GC and comparison colors) reads that one row.
    resolved = _resolve_default_color_file(
        tmp_path, "CDS\tred\ngene\tblue\nCDS\tgreen\nCDS\t#123456\n", load_comparison=load_comparison
    )
    colors = resolved.default_colors
    assert colors[colors["feature_type"] == "CDS"]["color"].tolist() == ["#123456"]
    assert resolved.default_color_map["CDS"] == "#123456"
    assert colors[colors["feature_type"] == "gene"]["color"].tolist() == ["#0000FF" if load_comparison else "blue"]


@pytest.mark.parametrize("load_comparison", [False, True])
@pytest.mark.parametrize("text", ["CDS\tnotacolor\nCDS\tred\n", "CDS\tred\nCDS\tnotacolor\n"])
def test_every_row_of_a_repeated_default_color_is_checked(load_comparison: bool, text: str, tmp_path: Path) -> None:
    # The Web import refuses a file with an invalid row wherever it stands.
    with pytest.raises(ValidationError, match="'notacolor' for feature type 'CDS'"):
        _resolve_default_color_file(tmp_path, text, load_comparison=load_comparison)


def test_linear_comparison_draws_the_last_row_of_a_repeated_default_color(tmp_path: Path) -> None:
    _run_cli(
        "linear", "--gbk", str(EXAMPLES / "MjeNMV.gb"), str(EXAMPLES / "MelaMJNV.gb"),
        "-b", str(EXAMPLES / "MjeNMV.MelaMJNV.tblastx.out"),
        "-d", _tsv(tmp_path, "colors.tsv", "CDS\tred\nCDS\tgreen\n"),
        "-o", str(tmp_path / "out"), "-f", "svg",
    )
    svg = (tmp_path / "out.svg").read_text(encoding="utf-8")
    assert 'fill="#008000"' in svg
    assert 'fill="#FF0000"' not in svg


# A feature type is read trimmed (``feature_type_text``), so a GFF3 type ` x ` is drawn as type `x` (OV-4833). The
# type cell of a color table and of a default colors table is read with the same trim, as the Web trims every TSV
# cell (``normalizeTsvCell``): a rule or a default color written ` x ` still colors those features (D-111). (The
# ``*`` rule, which no feature takes, makes gbdraw read a GFF3 file's every type, as the build before the trim did.)
@pytest.mark.parametrize(
    ("rule", "default", "fill"),
    [(" x \tproduct\t^Z$\t#ff0000\tRed\n", "", "#ff0000"), ("", " x \t#123456\n", "#123456")],
    ids=["color table rule", "default color"],
)
def test_a_feature_type_cell_with_edge_spaces_still_colors_its_features(
    rule: str, default: str, fill: str, tmp_path: Path
) -> None:
    fasta = _tsv(tmp_path, "edge.fasta", ">edge\n" + "ACGT" * 100 + "\n")
    gff = _tsv(tmp_path, "edge.gff3", "##gff-version 3\n"
               "edge\tprobe\tCDS\t1\t60\t.\t+\t0\tID=c1;product=A\n"
               "edge\tprobe\t x \t100\t160\t.\t+\t0\tID=x1;product=Z\n")
    _run_cli(
        "linear", "--gff", gff, "--fasta", fasta, "-k", "CDS, x ",
        "-t", _tsv(tmp_path, "rules.tsv", rule + "*\tproduct\t^none$\t#00ff00\tGreen\n"),
        *(("-d", _tsv(tmp_path, "defaults.tsv", default)) if default else ()),
        "-o", str(tmp_path / "out"), "-f", "svg",
    )
    svg = (tmp_path / "out.svg").read_text(encoding="utf-8")
    blocks = re.findall(r'<path [^>]*data-gbdraw-feature-part="block"[^>]*fill="(#[0-9a-fA-F]+)"', svg)
    assert blocks == ["#54bcf8", fill]
    if rule:
        assert ">Red</text>" in svg


def test_the_popup_context_reads_a_rule_type_cell_with_edge_spaces_as_the_drawing_does() -> None:
    # RV10f N8: a color table given as a DataFrame (the Python API) is compiled into rules by the drawing and by the
    # popup context (``build_interactive_svg_context``) through one compile, which reads each type cell trimmed
    # (D-111), so the rule ` repeat_region ` colors the feature in both, as the rule `repeat_region` does.
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    from gbdraw.api import build_interactive_svg_context

    record = SeqRecord(Seq("ATGC" * 300), id="r1", annotations={"molecule_type": "DNA"})
    record.features = [SeqFeature(SimpleLocation(10, 310, 1), type="repeat_region", qualifiers={"product": ["A"]})]

    def context_of(feature_type: str) -> object:
        table = DataFrame(
            [[feature_type, "product", "^A$", "#ff0000", "X"]],
            columns=["feature_type", "qualifier_key", "value", "color", "caption"],
        )
        return build_interactive_svg_context(
            [record], selected_features_set=["CDS"], color_table=table, default_colors=load_default_colors("")
        )

    assert context_of(" repeat_region ") == context_of("repeat_region")


def test_the_popup_context_applies_a_color_table_given_without_default_colors() -> None:
    # OV-4874: the drawing compiles a color table into rules whether or not the caller passes default colors (the
    # rules read only the table), and a rule draws a feature of a type the selection leaves out. The popup context
    # compiled the table only when default colors came with it, so without them it named no such feature.
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    from gbdraw.api import build_interactive_svg_context

    record = SeqRecord(Seq("ATGC" * 300), id="r1", annotations={"molecule_type": "DNA"})
    record.features = [SeqFeature(SimpleLocation(10, 310, 1), type="repeat_region", qualifiers={"product": ["A"]})]
    table = DataFrame(
        [["repeat_region", "product", "^A$", "#ff0000", "X"]],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )

    def context_of(default_colors: DataFrame | None) -> InteractiveSvgContext:
        return build_interactive_svg_context(
            [record], selected_features_set=["CDS"], color_table=table, default_colors=default_colors
        )

    without_defaults = context_of(None)
    assert [feature["type"] for feature in without_defaults.features] == ["repeat_region"]
    assert without_defaults == context_of(load_default_colors(""))


@pytest.mark.parametrize("written", [" CDS", "CDS ", "\ufeffCDS\u00a0"])
def test_a_default_color_row_with_edge_spaces_replaces_the_palette_color_of_its_type(
    written: str, tmp_path: Path
) -> None:
    # As the Web reads the row: its type trimmed, so it overrides the palette's row of that type whatever the
    # sort order of the written type (D-111).
    resolved = _resolve_default_color_file(tmp_path, f"{written}\t#123456\n", load_comparison=False)
    assert resolved.default_color_map["CDS"] == "#123456"
    assert resolved.default_colors["feature_type"].tolist().count("CDS") == 1


# A type cell with a byte order mark, a no-break space and U+001C (a space to Python's str.strip, not to JavaScript's
# trim) at its edges. The Web reads a table file's type cell in two steps: ``stripTableCell`` when it imports the file
# (Python's ``strip_table_cell``), then ``normalizeTsvCell`` when it writes the cell into a request (Python's
# ``feature_type_text``, which reads every table a request or the Python API gives as a DataFrame).
_EDGE_TYPE_CELL = "﻿ CDS\u001c"


def _web_type_cells(defaults_text: str, rules_text: str) -> dict[str, str]:
    script = """
import {readFileSync} from 'node:fs';
const {parseColorTable, parseSpecificRules} = await import('./gbdraw/web/js/services/file-imports.js');
const {normalizeTsvCell} = await import('./gbdraw/web/js/utils/tsv-cell.js');
const [defaults, rules] = JSON.parse(readFileSync(0, 'utf8'));
const [defaultType] = Object.keys(parseColorTable(defaults).colors);
const [rule] = parseSpecificRules(rules).rules;
console.log(JSON.stringify({default: normalizeTsvCell(defaultType), rule: normalizeTsvCell(rule.feat),
  typedDefault: normalizeTsvCell(defaults.split('\\t')[0]), typedRule: normalizeTsvCell(rules.split('\\t')[0])}));
"""
    result = subprocess.run(["node", "--input-type=module", "-e", script], cwd=REPO, check=True, text=True,
                            capture_output=True, input=json.dumps([defaults_text, rules_text]))
    return json.loads(result.stdout)


@pytest.mark.skipif(shutil.which("node") is None, reason="needs node to run the Web import")
def test_a_type_cell_with_edge_spaces_keys_one_row_on_the_cli_and_the_web(tmp_path: Path) -> None:
    defaults_text = f"{_EDGE_TYPE_CELL}\t#123456\n"
    rules_text = f"{_EDGE_TYPE_CELL}\tproduct\t^Z$\t#ff0000\tRed\n"
    web = _web_type_cells(defaults_text, rules_text)
    assert web["default"] == web["rule"] == "CDS"
    from_files = resolve_feature_inputs(
        color_table=color_io.read_color_table(_tsv(tmp_path, "rules.tsv", rules_text)),
        default_colors=None,
        feature_visibility_table=None,
        default_color_overrides=color_io.read_default_color_overrides(_tsv(tmp_path, "colors.tsv", defaults_text)),
    )
    # The cells a Web request carries after the import, and the cells as typed into the Web's table editors (no
    # import step: both sides keep U+001C, which JavaScript's trim does not take).
    for default_cell, rule_cell in ((web["default"], web["rule"]), (web["typedDefault"], web["typedRule"])):
        from_frames = resolve_feature_inputs(
            color_table=DataFrame([[f" {rule_cell} ", "product", "^Z$", "#ff0000", "Red"]],
                                  columns=["feature_type", "qualifier_key", "value", "color", "caption"]),
            default_colors=None,
            feature_visibility_table=None,
            default_color_overrides=DataFrame([[f" {default_cell} ", "#123456"]], columns=["feature_type", "color"]),
        )
        assert from_frames.color_table["feature_type"].tolist() == [rule_cell]
        assert from_frames.default_color_map[default_cell] == "#123456"
    assert from_files.color_table["feature_type"].tolist() == [web["rule"]]
    assert from_files.default_color_map[web["default"]] == "#123456"
    assert from_files.default_colors["feature_type"].tolist().count("CDS") == 1


def test_invalid_specific_table_color_stays_a_gbdraw_error(tmp_path: Path) -> None:
    table = _tsv(tmp_path, "table.tsv", "CDS\tproduct\tkinase\tnotacolor\n")
    with pytest.raises(ValidationError, match="Invalid color 'notacolor'"):
        color_io.read_color_table(table)


def test_feature_color_dataframes_are_checked_at_resolve_feature_inputs() -> None:
    # Python API and Web canonical tables reach here as DataFrames; origin/dev
    # wrote fill="notacolor" for a color table without captions.
    defaults = load_default_colors("")
    table = DataFrame(
        [["CDS", "product", "kinase", "notacolor"]],
        columns=["feature_type", "qualifier_key", "value", "color"],
    )
    with pytest.raises(ValidationError, match=r"'CDS' in the color table \(row 1\)") as raised:
        resolve_feature_inputs(color_table=table, default_colors=defaults, feature_visibility_table=None)
    assert raised.value.diagnostic == {"code": "TABLE_INVALID", "field": "color", "reason": "COLOR", "row": 1}

    bad_defaults = defaults.copy()
    bad_defaults.loc[bad_defaults["feature_type"] == "CDS", "color"] = "#12"
    with pytest.raises(ValidationError, match="'CDS' in the default colors"):
        resolve_feature_inputs(color_table=None, default_colors=bad_defaults, feature_visibility_table=None)


@pytest.mark.parametrize("value", ACCEPTED)
def test_accepted_colors_pass_every_entry_point(value: str) -> None:
    assert is_user_color(value)
    validate_config_overrides({"objects.gc_content.stroke_color": value})
    defaults = load_default_colors("")
    defaults.loc[defaults["feature_type"] == "CDS", "color"] = value
    # A color table without captions writes its colors as given; captions need
    # a name or hex color (`_check_color_table_colors`, gbdraw/api/diagram.py).
    table = DataFrame(
        [["CDS", "product", "kinase", value]],
        columns=["feature_type", "qualifier_key", "value", "color"],
    )
    resolve_feature_inputs(color_table=table, default_colors=defaults, feature_visibility_table=None)
    # An empty depth color keeps the configured one; a color is written without the spaces around it.
    expected = value.strip() if value else "#000000"
    assert clone_depth_config(SimpleNamespace(fill_color="#000000"), fill_color=value).fill_color == expected


@pytest.mark.parametrize("color", ["rgb(1,2,3)", "transparent", "hsl(120,50%,50%)", "#junk", "#abcd", "notacolor"])
def test_captioned_color_tables_keep_their_hex_domain(color: str) -> None:
    # Every value outside none / name / #RGB / #RRGGBB carries one diagnostic.
    table = DataFrame(
        [["CDS", "product", "kinase", color, "Kinase"]],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )
    # The values that are no user color stop earlier, at the feature color check.
    message = f"{color!r} in the color table (row 1)" if is_user_color(color) else "(row 1)"
    with pytest.raises(ValidationError, match=re.escape(message)) as raised:
        resolve_feature_inputs(
            color_table=table, default_colors=load_default_colors(""), feature_visibility_table=None
        )
    assert raised.value.diagnostic == {"code": "TABLE_INVALID", "field": "color", "reason": "COLOR", "row": 1}


@pytest.mark.parametrize("color", ["#11223344", "#abcd"])
def test_captioned_color_table_with_alpha_hex_is_a_gbdraw_error(color: str) -> None:
    # OV-260: origin/dev raised a raw ValueError from normalize_hex_color.
    table = DataFrame(
        [["CDS", "product", "kinase", "red", "Kinase"], ["CDS", "product", "ligase", color, "Ligase"]],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )
    with pytest.raises(ValidationError, match=rf"{color!r} in the color table \(row 2\)") as raised:
        resolve_feature_inputs(color_table=table, default_colors=load_default_colors(""), feature_visibility_table=None)
    assert raised.value.diagnostic == {"code": "TABLE_INVALID", "field": "color", "reason": "COLOR", "row": 2}


def test_conservation_default_colors_take_names() -> None:
    # OV-261: origin/dev raised a raw ValueError for a color name in
    # objects.conservation.min_color/max_color.
    assert conservation_track_gradient_colors(
        None, default_min_color="Red", default_max_color="#8B9CC1"
    ) == ("#ff0000", "#8b9cc1")


@pytest.mark.parametrize("bad", ["none", "transparent", "rgba(1,2,3,0.5)", ""])
@pytest.mark.parametrize("leaf", ["min_color", "max_color"])
def test_conservation_default_color_error_names_its_config_path(leaf: str, bad: str) -> None:
    # F7: a COLOR leaf the config accepts (none, transparent, rgba()) but the
    # ring's hex domain rejects stops with a classified error naming the leaf.
    from gbdraw.web_support.error_adapter import serialize_web_error

    defaults = {"default_min_color": "#d6e2f0", "default_max_color": "#8b9cc1", f"default_{leaf}": bad}
    with pytest.raises(ValidationError) as raised:
        conservation_track_gradient_colors(None, **defaults)
    path = f"objects.conservation.{leaf}"
    assert raised.value.diagnostic == {"code": "INPUT_INVALID", "reason": "COLOR", "configPath": path}
    payload = serialize_web_error(raised.value, operation="generate", stage="render")
    assert payload["code"] == "INPUT_INVALID"
    assert payload["context"]["configPath"] == path


@pytest.mark.parametrize("value", REJECTED)
def test_rejected_colors_fail_every_entry_point(value: str) -> None:
    assert not is_user_color(value)
    with pytest.raises(ValidationError) as raised:
        validate_config_overrides({"objects.gc_content.stroke_color": value})
    assert raised.value.diagnostic == {
        "code": "INPUT_INVALID", "configPath": "objects.gc_content.stroke_color", "reason": "COLOR",
    }
    defaults = load_default_colors("")
    defaults.loc[defaults["feature_type"] == "CDS", "color"] = value
    with pytest.raises(ValidationError):
        resolve_feature_inputs(color_table=None, default_colors=defaults, feature_visibility_table=None)
    with pytest.raises(ValidationError):
        clone_depth_config(SimpleNamespace(fill_color="#000000"), fill_color=value)


@pytest.mark.parametrize("value", EMPTY, ids=repr)
def test_an_empty_color_is_not_a_user_color(value: str) -> None:
    # D-38: svgwrite's paint type reads an empty value as no paint; a user color
    # is never empty. A depth track reads an unset color as its default instead.
    assert not is_user_color(value)
    with pytest.raises(ValidationError):
        validate_config_overrides({"objects.gc_content.stroke_color": value})
    defaults = load_default_colors("")
    defaults.loc[defaults["feature_type"] == "CDS", "color"] = value
    with pytest.raises(ValidationError):
        resolve_feature_inputs(color_table=None, default_colors=defaults, feature_visibility_table=None)
    assert clone_depth_config(SimpleNamespace(fill_color="#000000"), fill_color="").fill_color == "#000000"


def test_the_check_accepts_everything_the_older_checks_accepted() -> None:
    svg = Full11TypeChecker()
    left_the_domain = (*INHERITED_PAINT, *SVG_PAINT_ONLY, *EMPTY)
    for value in (*ACCEPTED, *REJECTED, *EMPTY):
        if svg.is_paint(value) and value not in left_the_domain:  # svgwrite's debug check let it through
            assert is_user_color(value), value
        if color_io.is_color_table_color(value):  # the -t file domain
            assert is_user_color(value), value
    for name in SVGWRITE_COLOR_NAMES:
        assert is_user_color(name) and is_user_color(name.upper()), name


@pytest.mark.parametrize(
    ("value", "accepted"),
    [("red", True), ("Red", True), ("#ABC", True), ("#junk", False), ("#12", False)],
)
def test_hex_resolver_rejects_malformed_hex(value: str, accepted: bool) -> None:
    # Track-slot skew colors and comparison default colors resolve through here;
    # origin/dev passed any "#..." text through.
    if accepted:
        assert resolve_color_to_hex(value).startswith("#")
    else:
        with pytest.raises(ValidationError, match="Invalid color"):
            resolve_color_to_hex(value)


@pytest.mark.parametrize(
    ("path", "value"),
    [
        ("objects.scale.font_weight", "heavy"),
        ("objects.legends.font_weight", "1200"),
        ("objects.legends.text_anchor", "left"),
        ("objects.legends.dominant_baseline", "top"),
        ("objects.definition.linear.text_anchor", "left"),
        ("objects.text.font_family", " "),
        ("labels.stroke_color.label_stroke_color", "notacolor"),
        ("objects.definition.linear.fill", "notacolor"),
    ],
)
def test_invalid_svg_keywords_stay_errors(path: str, value: str) -> None:
    # origin/dev raised svgwrite's TypeError at render (or wrote the value
    # silently on the debug=False writers); now a gbdraw error names the path.
    with pytest.raises(ValidationError, match=f"{path!r}: {value!r}") as raised:
        validate_config_overrides({path: value})
    assert raised.value.diagnostic["configPath"] == path


@pytest.mark.parametrize(
    ("path", "value"),
    [
        ("objects.scale.font_weight", "650"),
        ("objects.legends.text_anchor", "middle"),
        ("objects.legends.dominant_baseline", "central"),
        ("objects.definition.linear.line_styles.name.fill", "rgba(0,0,0,0.5)"),
    ],
)
def test_svg_keywords_and_css_colors_are_accepted(path: str, value: str) -> None:
    validate_config_overrides({path: value})


@pytest.mark.parametrize(
    ("path", "value"),
    [
        ("objects.scale.font_weight", "Bold"),
        ("objects.scale.font_weight", "700.0"),
        ("objects.scale.font_weight", " 700"),
        ("objects.scale.font_weight", "7e2"),
        ("objects.scale.font_weight", "0"),
        ("objects.scale.font_weight", "1001"),
        ("objects.legends.text_anchor", "MIDDLE"),
        ("objects.legends.text_anchor", " middle"),
        ("objects.legends.dominant_baseline", "Central"),
    ],
)
def test_svg_keywords_keep_svgwrites_case_sensitive_check(path: str, value: str) -> None:
    # D-20: CairoSVG (PNG/PDF/EPS/PS) compares these keywords case-sensitively
    # and falls back to start/baseline for "MIDDLE", so a case variant stays an
    # error, as it was under svgwrite; a color keeps any letter case.
    with pytest.raises(ValidationError, match=f"{path!r}: {value!r}") as raised:
        validate_config_overrides({path: value})
    assert raised.value.diagnostic["configPath"] == path


def test_cli_color_option_error(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as stopped:
        _run_cli(
            "circular", "--gbk", str(EXAMPLES / "MellatMJNV.gb"),
            "--block_stroke_color", "notacolor",
            "-o", str(tmp_path / "out"), "-f", "svg",
        )
    assert stopped.value.code == 1
    assert "ERROR: Invalid value for config override 'objects.features.block_stroke_color': 'notacolor'" in (
        capsys.readouterr().err
    )


def test_every_built_in_palette_passes() -> None:
    palettes = color_io.tomllib.loads(
        (REPO / "gbdraw" / "data" / "color_palettes.toml").read_text(encoding="utf-8")
    )
    for palette, colors in palettes.items():
        if not isinstance(colors, dict):  # the file's title
            continue
        resolve_feature_inputs(
            color_table=None,
            default_colors=load_default_colors("", palette=palette),
            feature_visibility_table=None,
        )


def test_every_built_in_palette_tells_repeats_misc_features_and_other_types_apart() -> None:
    # OV-3114: repeat_region, misc_feature and ``default`` (the color of every
    # type the palette does not list, ncRNA in most palettes) were one grey.
    palettes = color_io.tomllib.loads(
        (REPO / "gbdraw" / "data" / "color_palettes.toml").read_text(encoding="utf-8")
    )
    same = {
        palette: [colors["repeat_region"], colors["misc_feature"], colors["default"]]
        for palette, colors in palettes.items()
        if isinstance(colors, dict)
        and len({colors["repeat_region"].lower(), colors["misc_feature"].lower(), colors["default"].lower()}) < 3
    }
    assert same == {}


def test_the_earlier_palette_rows_are_the_v0_14_5_rows_each_palette_has_changed_since() -> None:
    # OV-3259: Web Load reads a saved row that still holds its palette's 0.14.5
    # color as the palette's (gbdraw/web/js/utils/color-utils.js
    # `savedColorsOverPalette`); tools/generate_mode_slice_defaults.mjs holds
    # those rows. A shallow clone has no tag to compare with.
    import subprocess

    shown = subprocess.run(
        ["git", "show", "v0.14.5:gbdraw/data/color_palettes.toml"],
        cwd=REPO, capture_output=True, text=True, check=False,
    )
    if shown.returncode != 0:
        pytest.skip("the v0.14.5 tag is not in this clone (a shallow CI checkout)")
    released = color_io.tomllib.loads(shown.stdout)
    current = color_io.tomllib.loads((REPO / "gbdraw" / "data" / "color_palettes.toml").read_text(encoding="utf-8"))
    changed = {
        palette: {key: color for key, color in colors.items() if key in current[palette] and current[palette][key].lower() != color.lower()}
        for palette, colors in released.items()
        if isinstance(colors, dict) and palette in current
    }
    packaged = json.loads((REPO / "gbdraw" / "data" / "mode-slice-defaults.json").read_text(encoding="utf-8"))
    assert packaged["earlierPaletteRows"]["release"] == "0.14.5"
    assert packaged["earlierPaletteRows"]["palettes"] == {palette: rows for palette, rows in changed.items() if rows}


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("palette", ["default", "edelweiss"])
def test_a_type_the_palette_does_not_list_is_drawn_and_listed_in_the_palette_default(
    mode: str, palette: str, tmp_path: Path
) -> None:
    # OV-3114 (review F1): D-loop has no palette entry. Its features were filled
    # with a fixed #d3d3d3 while its Legend row showed the palette's `default`.
    _run_cli(
        mode, "--gbk", str(REPO / "tests" / "test_inputs" / "HmmtDNA.gbk"),
        "-k", "D-loop", "-p", palette, "-o", str(tmp_path / "out"), "-f", "svg",
    )
    svg = (tmp_path / "out.svg").read_text(encoding="utf-8")
    # A block open at a cut (the D-loop over the origin, drawn Linear) is its
    # fill plus an outline path with no fill of its own (id "<part>__outline").
    blocks = re.findall(r'<path [^>]*data-gbdraw-feature-part="block"[^>]*>', svg)
    fills = {
        re.search(r' fill="([^"]+)"', block).group(1)
        for block in blocks
        if not re.search(r' id="[^"]*__outline"', block)
    }
    legend = re.search(r'<g data-legend-key="D-loop">.*?fill="([^"]+)"', svg, re.S)
    expected = load_default_colors("", palette).set_index("feature_type").at["default", "color"]
    assert fills == {expected}
    assert legend is not None and legend.group(1) == expected


@pytest.mark.parametrize("session_path", GALLERY_SESSIONS, ids=lambda path: path.name)
def test_every_gallery_session_passes_request_preparation(session_path: Path) -> None:
    # Decode and input preparation only: the render-time checks (depth, skew
    # slot and conservation default colors) are not reached by this test.
    # Each drawn drawing's request; the drawing a tutorial starts in is kept undrawn, with none.
    drawn = [drawing["id"] for drawing in read_session_payload(session_path)["drawings"] if drawing["renderRequest"]]
    assert drawn
    document = load_session_document(session_path)
    with tempfile.TemporaryDirectory() as output, materialize_session(document, output_directory=output) as live:
        for drawing in drawn:
            _prepare_diagram_inputs(session_to_request(live, drawing=drawing))


@pytest.mark.parametrize(
    "color", ["transparent", "rgba(1,2,3,0.5)", "hsl(120,50%,50%)", "#11223344", "rgb(1 2 3 / 50%)", "Red"]
)
def test_accepted_feature_colors_log_no_error(color: str, caplog: pytest.LogCaptureFixture) -> None:
    # The legend compares rows by color identity; a color the check accepts but
    # the identity cannot resolve to #RRGGBB falls back to its text quietly.
    from gbdraw.legend.table import _legend_fill_identity

    with caplog.at_level("DEBUG"):
        assert _legend_fill_identity(color) == (
            "#ff0000" if color == "Red" else color.lower()
        )
    assert [record.message for record in caplog.records if record.levelname == "ERROR"] == []


def _linear_with_default_colors(tmp_path: Path, row: str, *, blast: bool) -> Path:
    args = ["linear", "--gbk", str(EXAMPLES / "LvMJNV.gb")]
    if blast:
        args += [str(EXAMPLES / "MeenMJNV.gb"), "-b", str(EXAMPLES / "LvMJNV.TrcuMJNV.tblastx.out")]
    _run_cli(*args, "-d", _tsv(tmp_path, "colors.tsv", f"{row}\n"), "-o", str(tmp_path / "out"), "-f", "svg")
    return tmp_path / "out.svg"


@pytest.mark.parametrize(
    ("row", "blast"),
    [
        ("pairwise_match_min\tred", False),
        ("collinear_block_plus\tRed", False),
        ("pairwise_match_min\t#11223344", False),
        ("collinear_block_plus\t#11223344", True),
    ],
)
def test_comparison_gradient_colors_that_are_never_interpolated_still_render(
    row: str, blast: bool, tmp_path: Path
) -> None:
    # P1: origin/dev renders these (the key is unused, or the name is read later);
    # the OV-254 error belongs to the interpolation, not to building the configurator.
    assert _linear_with_default_colors(tmp_path, row, blast=blast).exists()


@pytest.mark.parametrize(
    ("option", "row"), [("-t", "CDS\tproduct\tportal\tDarkGrey\tX"), ("-d", "CDS\tDarkGrey")]
)
def test_color_tables_draw_a_mixed_case_color_name(option: str, row: str, tmp_path: Path) -> None:
    # OV-270: the color check reads a name in any case, and so does drawing.
    _run_cli(
        "linear", "--gbk", str(REPO / "tests" / "test_inputs" / "NC_001416.gb"),
        option, _tsv(tmp_path, "colors.tsv", f"{row}\n"), "-o", str(tmp_path / "out"), "-f", "svg",
    )
    assert 'fill="DarkGrey"' in (tmp_path / "out.svg").read_text(encoding="utf-8")


def test_circular_conservation_ignores_the_linear_comparison_colors(tmp_path: Path) -> None:
    _run_cli(
        "circular", "--gbk", str(EXAMPLES / "LvMJNV.gb"),
        "--conservation_blast", str(EXAMPLES / "LvMJNV.TrcuMJNV.tblastx.out"),
        "-d", _tsv(tmp_path, "colors.tsv", "pairwise_match_min\tred\n"),
        "-o", str(tmp_path / "out"), "-f", "svg",
    )
    assert (tmp_path / "out.svg").exists()


def test_comparison_gradient_color_with_alpha_is_a_table_error_where_it_is_interpolated(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # OV-254: origin/dev raised a raw ValueError from interpolate_color at render.
    with pytest.raises(SystemExit) as stopped:
        _linear_with_default_colors(tmp_path, "pairwise_match_min\t#11223344", blast=True)
    assert stopped.value.code == 1
    assert "ERROR: Invalid color '#11223344' for feature type 'pairwise_match_min'" in capsys.readouterr().err


@pytest.mark.parametrize("color", ["rgb(128, 128, 128)", "transparent"])
def test_linear_comparison_draws_a_default_color_that_is_no_name_or_hex(color: str, tmp_path: Path) -> None:
    # With a comparison only a color name becomes a hex code; every other accepted color is drawn as written,
    # as without one (origin/dev stopped on "Unknown color name").
    svg = _linear_with_default_colors(tmp_path, f"CDS\t{color}", blast=True).read_text(encoding="utf-8")
    assert f'fill="{color}"' in svg


@pytest.mark.parametrize(
    ("color", "named"),
    [("rgb(128, 128, 128)", "rgb(128, 128, 128)"), ("rgb(50%, 128, 128)", "rgb(127.5, 128, 128)")],
)
def test_comparison_gradient_color_that_is_no_hex_is_a_table_error_where_it_is_interpolated(
    color: str, named: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # The gradient check is the one check of a gradient color, and names its feature type; the color is named in
    # the spelling gbdraw draws.
    with pytest.raises(SystemExit) as stopped:
        _linear_with_default_colors(tmp_path, f"pairwise_match_min\t{color}", blast=True)
    assert stopped.value.code == 1
    assert f"ERROR: Invalid color '{named}' for feature type 'pairwise_match_min'" in capsys.readouterr().err


def _random_record(name: str):
    import random

    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

    rng = random.Random(name)
    record = SeqRecord(Seq("".join(rng.choice("ACGT") for _ in range(2000))), id=name, name=name)
    record.annotations["molecule_type"] = "DNA"
    return record


def _comparison_fills(svg: str) -> list[str]:
    import xml.etree.ElementTree as ET

    return [
        str(element.get("fill"))
        for element in ET.fromstring(svg).iter()
        if element.tag.rsplit("}", 1)[-1] == "path" and element.get("data-identity") is not None
    ]


def _python_linear_with_default_colors(blast: Path, table: DataFrame) -> str:
    import gbdraw

    return gbdraw.draw_linear(
        [_random_record("q1"), _random_record("s1")],
        options=gbdraw.LinearOptions(
            features=gbdraw.FeatureOptions(default_colors=table),
            comparisons=gbdraw.LinearComparisonOptions(blast_files=[str(blast)]),
        ),
    ).to_svg()


def _comparison_inputs(tmp_path: Path) -> tuple[list[str], Path]:
    from Bio import SeqIO

    paths = []
    for name in ("q1", "s1"):
        SeqIO.write([_random_record(name)], str(tmp_path / f"{name}.gb"), "genbank")
        paths.append(str(tmp_path / f"{name}.gb"))
    blast = tmp_path / "q1_s1.tsv"
    blast.write_text(
        "".join(
            f"q1\ts1\t{identity}\t400\t0\t0\t{1 + 800 * index}\t{400 + 800 * index}\t"
            f"{1 + 800 * index}\t{400 + 800 * index}\t1e-50\t500.0\n"
            for index, identity in enumerate((60.0, 95.0))
        ),
        encoding="utf-8",
    )
    return paths, blast


def _palette_with(feature_type: str, color: str) -> DataFrame:
    table = load_default_colors("", "default")
    table.loc[table["feature_type"] == feature_type, "color"] = color
    return table


def test_a_python_default_colors_table_draws_a_gradient_color_name_as_the_file_does(tmp_path: Path) -> None:
    # origin/dev refused the name in a table of the Python API ("Invalid color 'red' for feature type ...") while
    # the -d file drew it: only the file's rows became hex codes.
    records, blast = _comparison_inputs(tmp_path)
    _run_cli(
        "linear", "--gbk", *records, "-b", str(blast), "-d", _tsv(tmp_path, "colors.tsv", "pairwise_match_min\tred\n"),
        "-o", str(tmp_path / "out"), "-f", "svg",
    )
    file_fills = _comparison_fills((tmp_path / "out.svg").read_text(encoding="utf-8"))
    assert len(file_fills) == 2
    assert _comparison_fills(_python_linear_with_default_colors(blast, _palette_with("pairwise_match_min", "red"))) == file_fills


def test_a_python_default_colors_table_names_a_refused_gradient_color_by_its_feature_type(tmp_path: Path) -> None:
    _records, blast = _comparison_inputs(tmp_path)
    with pytest.raises(ValidationError, match=re.escape("'rgb(127.5, 128, 128)' for feature type 'pairwise_match_min'")):
        _python_linear_with_default_colors(blast, _palette_with("pairwise_match_min", "rgb(50%, 128, 128)"))


def test_a_refused_conservation_config_color_names_its_config_key() -> None:
    from gbdraw.config.models import GbdrawConfig
    from gbdraw.config.modify import modify_config_dict
    from gbdraw.config.toml import load_config_toml

    config = GbdrawConfig.from_dict(
        modify_config_dict(
            load_config_toml("gbdraw.data", "config.toml"), {"objects.conservation.min_color": "rgb(50%, 128, 128)"}
        )
    ).objects.conservation
    with pytest.raises(ValidationError, match=re.escape("objects.conservation.min_color 'rgb(127.5, 128, 128)'")):
        conservation_track_gradient_colors(
            None, default_min_color=config.min_color, default_max_color=config.max_color
        )


def test_orientation_identity_gradient_names_the_collinear_color_key() -> None:
    from tests.utils.comparison_tables import ribbon_group

    group = ribbon_group(
        [object(), object()],
        min_color="#ffffff",
        collinearity_orientation_colors={"plus": "#112233", "minus": "#445566"},
        collinearity_orientation_min_colors={"plus": "#11223344", "minus": "#ffeeee"},
    )
    row = SimpleNamespace(
        collinearity_block_id="b1",
        collinearity_color_mode="orientation_identity",
        collinearity_orientation="plus",
    )
    with pytest.raises(ValidationError, match=re.escape("'#11223344' for feature type 'collinear_block_plus_min'")) as raised:
        group.resolve_match_fill_color(row, 0.5, "#000000")
    assert raised.value.diagnostic == {"code": "TABLE_INVALID", "field": "color", "reason": "COLOR"}


def test_a_cli_session_stores_only_the_default_colors_rows_the_user_gave(tmp_path: Path) -> None:
    # OV-3302: the CLI saved its Default colors table resolved over the palette,
    # so every palette row became a row of the Session's table and a later
    # palette change never reached the Session. It stores the user's rows.
    from tests.utils.session_drawing_view import session_view

    _run_cli(
        "circular", "--gbk", str(REPO / "tests" / "test_inputs" / "HmmtDNA.gbk"),
        "-d", _tsv(tmp_path, "colors.tsv", "CDS\t#123456\n"),
        "-o", str(tmp_path / "out"), "-f", "svg", "--session_output", str(tmp_path / "out.gbdraw"),
    )
    session = session_view(read_session_payload(tmp_path / "out.gbdraw"))
    colors = session["renderRequest"]["diagramOptions"]["colors"]
    # A file: its rows apply over the palette; a canonical table would be complete.
    assert colors["defaultColors"] is None
    ref = colors["defaultColorsFile"]
    text = base64.b64decode(session["resources"][ref["resourceId"]]["data"]).decode("utf-8")
    assert [line.split("\t") for line in text.splitlines() if line.strip()] == [["CDS", "#123456"]]



@pytest.mark.parametrize("session_path", GALLERY_SESSIONS, ids=lambda path: path.name)
def test_a_gallery_session_stores_no_palette_row_in_its_default_colors(session_path: Path) -> None:
    # OV-3257: the Gallery refresh stored each request's Default colors resolved
    # over the palette, so the palette's rows read as user colors and a later
    # palette change never reached the Session. A stored table holds only the
    # rows that differ from its palette.
    document = read_session_payload(session_path)
    for drawing in document["drawings"]:
        if drawing["renderRequest"] is None:
            continue  # the drawing a tutorial starts in, kept undrawn: it stores no request
        colors = drawing["renderRequest"]["diagramOptions"]["colors"]
        ref = colors.get("defaultColorsFile") or colors.get("defaultColors")
        if not ref:
            continue
        palette = color_io.packaged_color_palettes()[colors.get("defaultColorsPalette") or "default"]
        text = base64.b64decode(document["resources"][ref["resourceId"]]["data"]).decode("utf-8")
        rows = [line.split("\t")[:2] for line in text.splitlines() if "\t" in line]
        rows = [(key.strip(), color.strip().lower()) for key, color in rows if key.strip() != "feature_type"]
        assert rows, drawing["id"]
        assert [key for key, color in rows if color == str(palette.get(key, "")).lower()] == []
