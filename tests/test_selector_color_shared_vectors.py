"""Python side of the JS/Python shared vectors for selector case and table colors."""
from __future__ import annotations

import json
import re
import unicodedata
from pathlib import Path

import pandas as pd
import pytest
from Bio.SeqFeature import FeatureLocation, SeqFeature

from gbdraw.api.diagram import resolve_feature_inputs
from gbdraw.exceptions import ValidationError
from gbdraw.io.colors import DECIMAL_DIGIT_ZEROS, is_user_color, load_default_colors, read_color_table
from gbdraw.labels.filtering import get_label_text, preprocess_label_filtering
from gbdraw.session_io import _append_gui_color_args

FIXTURES = Path(__file__).parent / "fixtures"
SELECTOR_CASES = json.loads(
    (FIXTURES / "selector_case_equivalence_cases.json").read_text(encoding="utf-8")
)["cases"]
COLOR_DOMAIN = json.loads(
    (FIXTURES / "specific_color_domain.json").read_text(encoding="utf-8")
)
DEFAULT_COLOR_DOMAIN = json.loads(
    (FIXTURES / "default_color_domain.json").read_text(encoding="utf-8")
)


def _labelled_ids(vector: dict, qualifier: str, value: str) -> list[str]:
    filtering = preprocess_label_filtering(
        {
            "blacklist_keywords": [],
            "whitelist_df": None,
            "qualifier_priority_df": None,
            "label_override_df": pd.DataFrame(
                [[vector["record_id"], "CDS", qualifier, f"^{re.escape(value)}$", "EDITED"]],
                columns=["record_id", "feature_type", "qualifier", "value", "label_text"],
            ),
        }
    )
    labelled = []
    for feature in vector["features"]:
        seq_feature = SeqFeature(
            FeatureLocation(feature["start"], feature["end"], strand=feature["strand"]),
            type=feature["type"],
            qualifiers=feature["qualifiers"],
        )
        if get_label_text(seq_feature, filtering, record_id=vector["record_id"]) == "EDITED":
            labelled.append(feature["svg_id"])
    return labelled


@pytest.mark.parametrize("vector", SELECTOR_CASES, ids=[case["id"] for case in SELECTOR_CASES])
def test_web_selector_matches_only_its_target_in_python(vector: dict) -> None:
    expected = vector["expected"]
    assert _labelled_ids(vector, expected["qualifier"], expected["value"]) == [vector["target"]]
    for rejected in vector["rejected"]:
        assert len(_labelled_ids(vector, rejected["qualifier"], rejected["value"])) > 1


def _write_table(tmp_path: Path, color: str) -> str:
    path = tmp_path / "specific.tsv"
    path.write_text(f"CDS\tproduct\tfirst\t#123456\tFirst\nCDS\tproduct\tx\t{color}\tcap\n", encoding="utf-8")
    return str(path)


@pytest.mark.parametrize("entry", COLOR_DOMAIN["valid"], ids=lambda entry: entry["value"])
def test_specific_color_table_accepts_the_shared_domain(tmp_path: Path, entry: dict) -> None:
    table = read_color_table(_write_table(tmp_path, entry["value"]))
    assert table is not None
    assert list(table["color"]) == ["#123456", entry["value"]]


@pytest.mark.parametrize("entry", COLOR_DOMAIN["invalid"], ids=lambda entry: entry["value"])
def test_specific_color_table_rejects_colors_outside_the_shared_domain(
    tmp_path: Path, entry: dict
) -> None:
    with pytest.raises(ValidationError, match=r"line 2") as error:
        read_color_table(_write_table(tmp_path, entry["value"]))
    assert repr(entry["value"]) in str(error.value)


@pytest.mark.parametrize("entry", COLOR_DOMAIN["table"], ids=lambda entry: repr(entry["text"]))
def test_specific_color_table_lines_read_as_the_web_import_reads_them(tmp_path: Path, entry: dict) -> None:
    # tests/web/file-imports.test.mjs reads the same texts with the Web import.
    path = tmp_path / "specific.tsv"
    path.write_bytes(entry["text"].encode("utf-8"))
    if entry["colors"] is None:
        with pytest.raises(ValidationError):
            read_color_table(str(path))
        return
    table = read_color_table(str(path))
    assert table is not None
    assert list(table["color"]) == entry["colors"]


def _replayed_color_tables(tmp_path: Path, *, colors: dict, rules: list) -> dict[str, Path]:
    # The tables the CLI replay of a Session 27-30 writes for its draft colors, by option.
    run_args: list[str] = []
    session = {"format": "gbdraw-session", "version": 30, "config": {"palette": "default", "colors": colors, "rules": rules}}
    _append_gui_color_args(run_args, [], session=session, temp_dir=tmp_path)
    return {option: Path(run_args[run_args.index(option) + 1]) for option in ("-d", "-t") if option in run_args}


@pytest.mark.parametrize("entry", COLOR_DOMAIN["session"], ids=lambda entry: repr(entry["value"]))
def test_session_rule_color_replays_as_the_web_load_reads_it(tmp_path: Path, entry: dict) -> None:
    # A Session paint is read with JavaScript's trim and then the table check, as the Web Load and Generate read it
    # (tests/web/color-utils.test.mjs reads the same vectors).
    rule = {"feat": "CDS", "qual": "product", "val": "x", "color": entry["value"], "cap": ""}
    tables = _replayed_color_tables(tmp_path, colors={}, rules=[rule])
    if entry["reads"] == "":
        assert "-t" not in tables
        return
    table = tables["-t"]
    if entry["reads"] is None:
        with pytest.raises(ValidationError, match="Invalid color"):
            read_color_table(str(table))
        return
    colors = read_color_table(str(table))
    assert colors is not None
    assert [color.strip() for color in colors["color"]] == [entry["reads"]]


@pytest.mark.parametrize("entry", DEFAULT_COLOR_DOMAIN["session"], ids=lambda entry: repr(entry["value"]))
def test_session_draft_color_replays_as_the_web_load_reads_it(tmp_path: Path, entry: dict) -> None:
    tables = _replayed_color_tables(tmp_path, colors={"CDS": entry["value"]}, rules=[])
    if entry["reads"] == "":
        assert "-d" not in tables
        return
    table = tables["-d"]
    if entry["reads"] is None:
        with pytest.raises(ValidationError, match="Invalid color"):
            resolve_feature_inputs(color_table=None, default_colors=load_default_colors(str(table)), feature_visibility_table=None)
        return
    assert table.read_text(encoding="utf-8").split("\t")[1].strip() == entry["reads"]
    defaults = load_default_colors(str(table))
    resolve_feature_inputs(color_table=None, default_colors=defaults, feature_visibility_table=None)


@pytest.mark.parametrize("entry", DEFAULT_COLOR_DOMAIN["valid"], ids=lambda entry: entry["value"])
def test_default_colors_accept_the_shared_domain(entry: dict) -> None:
    assert is_user_color(entry["value"])


@pytest.mark.parametrize("entry", DEFAULT_COLOR_DOMAIN["invalid"], ids=lambda entry: repr(entry["value"]))
def test_default_colors_reject_colors_outside_the_shared_domain(entry: dict) -> None:
    # OV-272: currentColor and inherit leave the domain as system colors did;
    # D-38: so do svgwrite's paint references, icc-color(), and the empty value.
    assert not is_user_color(entry["value"])


def test_default_colors_read_every_decimal_digit_the_running_python_reads() -> None:
    # The check and the Web read one set of digits (DECIMAL_DIGIT_ZEROS; the Web from the generated contracts), not
    # their own Unicode version's: it holds each digit the running Python reads, with its value, in runs of ten
    # digits 0 to 9 in a row. tests/web/color-utils.test.mjs checks the digits the JavaScript engine reads.
    digits = {zero + value: value for zero in DECIMAL_DIGIT_ZEROS for value in range(10)}
    assert len(digits) == 10 * len(DECIMAL_DIGIT_ZEROS)
    for code in range(0x110000):
        value = unicodedata.decimal(chr(code), None)
        if value is not None or re.fullmatch(r"\d", chr(code)):
            assert digits.get(code) == value, hex(code)


def _resolve_default_colors(tmp_path: Path, color: str) -> object:
    path = tmp_path / "default_colors.tsv"
    path.write_text(f"tRNA\t#123456\nCDS\t{color}\n", encoding="utf-8")
    # The color the drawing writes: the reader's table goes through the one respell of the default colors.
    defaults = load_default_colors(str(path))
    return resolve_feature_inputs(color_table=None, default_colors=defaults, feature_visibility_table=None).default_color_map["CDS"]


def test_default_colors_file_reads_a_shared_valid_row(tmp_path: Path) -> None:
    entry = next(item for item in DEFAULT_COLOR_DOMAIN["valid"] if item["value"].startswith("rgb("))
    # OV-302: the Web import dropped this row; Python keeps it as written.
    assert _resolve_default_colors(tmp_path, entry["value"]) == entry["normalized"]


@pytest.mark.parametrize(
    "entry", [item for item in DEFAULT_COLOR_DOMAIN["valid"] if item["value"] != item["value"].strip()], ids=lambda entry: repr(entry["value"])
)
def test_default_colors_file_writes_a_color_without_the_spaces_around_it(tmp_path: Path, entry: dict) -> None:
    # The check reads the color without them, as the Web import keeps it; a browser draws no color with them.
    assert _resolve_default_colors(tmp_path, entry["value"]) == entry.get("drawn", entry["normalized"])


@pytest.mark.parametrize(
    "entry", [item for item in DEFAULT_COLOR_DOMAIN["valid"] if "(" in item["value"]], ids=lambda entry: repr(entry["value"])
)
def test_default_colors_file_writes_a_function_a_browser_draws(tmp_path: Path, entry: dict) -> None:
    # A value only CairoSVG reads as written gets a spelling a browser draws too (`drawn`); one a browser
    # draws keeps its spelling, so a figure it does not concern keeps its bytes.
    assert _resolve_default_colors(tmp_path, entry["value"]) == entry.get("drawn", entry["normalized"])


@pytest.mark.parametrize("cell", ["", "   "], ids=repr)
def test_default_colors_file_keeps_the_built_in_color_for_a_blank_cell(tmp_path: Path, cell: str) -> None:
    # A blank or whitespace-only cell is a missing color on both surfaces (the Web
    # import skips it); it is not an empty user color (D-42, REVIEW-6 F1).
    built_in = load_default_colors("").set_index("feature_type").at["CDS", "color"]
    assert _resolve_default_colors(tmp_path, cell) == built_in


def test_default_colors_file_rejects_a_shared_invalid_row(tmp_path: Path) -> None:
    with pytest.raises(ValidationError, match="Invalid color 'currentColor' for feature type 'CDS'") as raised:
        _resolve_default_colors(tmp_path, "currentColor")
    # The file line of the row (OV-4624), through load_default_colors as through the CLI.
    assert raised.value.diagnostic == {"code": "TABLE_INVALID", "field": "color", "reason": "COLOR", "row": 2}



# The inputs that do not pass the Default colors file reader write a value only CairoSVG reads as written
# in the spelling that reader writes (`drawn`), one a browser draws too.
_DRAWN_ROWS = pytest.mark.parametrize(
    "entry", [item for item in DEFAULT_COLOR_DOMAIN["valid"] if "drawn" in item], ids=lambda entry: repr(entry["value"])
)


@_DRAWN_ROWS
def test_python_api_default_colors_write_a_function_a_browser_draws(entry: dict) -> None:
    defaults = load_default_colors("")
    given = defaults.assign(
        color=[entry["value"] if kind == "CDS" else color for kind, color in zip(defaults["feature_type"], defaults["color"])]
    )
    resolved = resolve_feature_inputs(color_table=None, default_colors=given, feature_visibility_table=None)
    assert resolved.default_color_map["CDS"] == entry["drawn"]
    assert given.set_index("feature_type").at["CDS", "color"] == entry["value"]  # the caller's table is not changed


@_DRAWN_ROWS
def test_python_api_default_color_overrides_write_a_function_a_browser_draws(entry: dict) -> None:
    overrides = pd.DataFrame([["CDS", entry["value"]]], columns=["feature_type", "color"])
    resolved = resolve_feature_inputs(
        color_table=None, default_colors=None, feature_visibility_table=None, default_color_overrides=overrides
    )
    assert resolved.default_color_map["CDS"] == entry["drawn"]


@_DRAWN_ROWS
def test_color_table_without_captions_writes_a_function_a_browser_draws(entry: dict) -> None:
    table = pd.DataFrame(
        [["CDS", "product", "kinase", entry["value"]]], columns=["feature_type", "qualifier_key", "value", "color"]
    )
    resolved = resolve_feature_inputs(color_table=table, default_colors=None, feature_visibility_table=None)
    assert [color for _pattern, color, _caption, _selector_id in resolved.specific_color_rules["CDS"]["product"]] == [entry["drawn"]]


@_DRAWN_ROWS
def test_depth_track_color_writes_a_function_a_browser_draws(entry: dict) -> None:
    from types import SimpleNamespace

    from gbdraw.analysis.depth_tracks import clone_depth_config

    assert clone_depth_config(SimpleNamespace(fill_color="#000000"), fill_color=entry["value"]).fill_color == entry["drawn"]


# The config colors (a config file's color leaves and a color config override) are read the same way: the
# typed configuration holds the spelling a browser draws, and the override as given stays what a request stores.
_CONFIG_COLOR_PATH = "objects.scale.stroke_color"


@_DRAWN_ROWS
def test_config_file_color_writes_a_function_a_browser_draws(entry: dict) -> None:
    from gbdraw.config.models import GbdrawConfig
    from gbdraw.config.toml import load_config_toml

    raw = load_config_toml("gbdraw.data", "config.toml")
    raw["objects"]["scale"]["stroke_color"] = entry["value"]
    assert GbdrawConfig.from_dict(raw).objects.scale.stroke_color == entry["drawn"]


@_DRAWN_ROWS
def test_config_override_color_writes_a_function_a_browser_draws(entry: dict) -> None:
    from gbdraw.api.config import apply_config_overrides
    from gbdraw.config.modify import validate_config_overrides

    overrides = {_CONFIG_COLOR_PATH: entry["value"]}
    assert apply_config_overrides(None, overrides).objects.scale.stroke_color == entry["drawn"]
    assert validate_config_overrides(overrides) == ((_CONFIG_COLOR_PATH, entry["value"]),)


@pytest.mark.parametrize(
    "entry", [item for item in DEFAULT_COLOR_DOMAIN["valid"] if "drawn" not in item], ids=lambda entry: repr(entry["value"])
)
def test_config_color_a_browser_draws_stays_as_written(entry: dict) -> None:
    from gbdraw.api.config import apply_config_overrides

    # Without the spaces around it, which no browser reads as CSS whitespace when they are U+3000 or U+00A0.
    assert apply_config_overrides(None, {_CONFIG_COLOR_PATH: entry["value"]}).objects.scale.stroke_color == entry["value"].strip()


# Python's spaces around a color (str.strip(); no browser draws a color with U+3000 or U+00A0 around it): every reader
# writes the color without them, in the spelling a browser draws, as the Default colors file reader does.
_SPACES_AROUND = " 　{} \t"


def _api_default_color(color: str) -> str:
    defaults = load_default_colors("")
    given = defaults.assign(color=[color if kind == "CDS" else value for kind, value in zip(defaults["feature_type"], defaults["color"])])
    return resolve_feature_inputs(color_table=None, default_colors=given, feature_visibility_table=None).default_color_map["CDS"]


def _rule_color(color: str) -> str:
    table = pd.DataFrame([["CDS", "product", "kinase", color]], columns=["feature_type", "qualifier_key", "value", "color"])
    resolved = resolve_feature_inputs(color_table=table, default_colors=None, feature_visibility_table=None)
    return next(color for _pattern, color, _caption, _selector_id in resolved.specific_color_rules["CDS"]["product"])


def _depth_color(color: str) -> str:
    from types import SimpleNamespace

    from gbdraw.analysis.depth_tracks import clone_depth_config

    return clone_depth_config(SimpleNamespace(fill_color="#000000"), fill_color=color).fill_color


def _config_color(color: str) -> str:
    from gbdraw.config.models import GbdrawConfig
    from gbdraw.config.toml import load_config_toml

    raw = load_config_toml("gbdraw.data", "config.toml")
    raw["objects"]["scale"]["stroke_color"] = color
    return GbdrawConfig.from_dict(raw).objects.scale.stroke_color


_READERS = pytest.mark.parametrize(
    "reader", [_api_default_color, _rule_color, _depth_color, _config_color], ids=lambda reader: reader.__name__
)


@_READERS
@pytest.mark.parametrize(
    "entry", [item for item in DEFAULT_COLOR_DOMAIN["valid"] if "(" in item["value"]], ids=lambda entry: repr(entry["value"])
)
def test_a_color_with_spaces_around_it_is_written_without_them_as_a_browser_draws_it(reader, entry: dict) -> None:
    assert reader(_SPACES_AROUND.format(entry["value"].strip())) == entry.get("drawn", entry["normalized"])


@_READERS
@pytest.mark.parametrize("color", ["rgb(128 128 128)", "hsl(120 50% 50%)", "#ABC", "DarkGrey"])
def test_a_color_a_browser_draws_keeps_its_bytes(reader, color: str) -> None:
    assert reader(color) == color
