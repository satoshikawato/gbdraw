"""A character XML 1.0 forbids reads as a space in the text gbdraw draws and writes (OV-4561).

XML 1.0 refuses the C0 controls but tab, line feed and carriage return, lone surrogates, U+FFFE and U+FFFF
(production 2, ``Char``), and has no escape for them: a Result holding one does not open in a browser or in the Web
app. A word processor writes U+000B as its manual line break, so names copied from one can hold it. Each such
character is drawn, measured and written as a space, before measurement, so the drawing, its measurement and its
attributes (``data-legend-key``) agree.
"""

from __future__ import annotations

import json
import unicodedata
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from gbdraw.core.text import calculate_svg_bbox_dimensions, collapse_svg_white_space, italic_markup_runs, xml_safe_text
from gbdraw.features.colors import is_blank_caption
from gbdraw.legend.table import (
    LegendRowEdits,
    LegendRowKey,
    LegendRowName,
    LegendTable,
    apply_legend_row_edits,
    rule_row_id,
    write_legend_row_names,
)
from gbdraw.render.group_content import element_text
from gbdraw.svg.elements import Group, Text

HMMT = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
SVG = "{http://www.w3.org/2000/svg}"
VT = "\x0b"


def _xml_char(code: int) -> bool:
    """XML 1.0 (Fifth Edition) production 2, written out here as the standard states it."""

    return (
        code in (0x9, 0xA, 0xD)
        or 0x20 <= code <= 0xD7FF
        or 0xE000 <= code <= 0xFFFD
        or 0x10000 <= code <= 0x10FFFF
    )


def test_each_character_xml_forbids_reads_as_a_space_and_no_other_changes() -> None:
    codes = [*range(0x10000), 0x10000, 0x1F600, 0x10FFFF]
    text = "".join(chr(code) for code in codes)
    expected = "".join(chr(code) if _xml_char(code) else " " for code in codes)
    assert xml_safe_text(text) == expected
    assert xml_safe_text("plain text") == "plain text"


def test_measurement_reads_the_character_as_the_space_it_is_drawn_as() -> None:
    assert collapse_svg_white_space(f"small{VT}\x0c subunit￾") == "small subunit "
    measured = calculate_svg_bbox_dimensions(f"s-r{VT}RNA", "Arial", 14)
    assert measured == calculate_svg_bbox_dimensions("s-r RNA", "Arial", 14)


def test_the_writer_writes_the_character_as_a_space_in_text_and_attributes() -> None:
    group = Group(**{"data-legend-key": f"small{VT}subunit\ud800rRNA"})
    group.add(Text(f"s-r{VT}RNA￿"))
    markup = element_text(group)
    root = ET.fromstring(markup)
    assert root.get("data-legend-key") == "small subunit rRNA"
    assert "".join(root.itertext()) == "s-r RNA "


def _gbdraw(*args: str, cwd: Path) -> None:
    completed = subprocess.run(
        [sys.executable, "-c", "from gbdraw.cli import main; main()", *args],
        cwd=cwd,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr[-2000:]


@pytest.mark.parametrize(
    "mode, label_args",
    [
        pytest.param("circular", ("--labels", "out"), marks=pytest.mark.circular),
        pytest.param("linear", ("--show_labels", "all"), marks=pytest.mark.linear),
    ],
)
def test_a_name_holding_a_word_line_break_writes_a_result_that_parses(
    tmp_path: Path, mode: str, label_args: tuple[str, ...]
) -> None:
    source = HMMT.read_text(encoding="utf-8")
    assert '/product="s-rRNA"' in source
    (tmp_path / "vt.gbk").write_text(source.replace('/product="s-rRNA"', f'/product="s-r{VT}RNA"'), encoding="utf-8")
    (tmp_path / "table.tsv").write_text(
        f"rRNA\tproduct\ts-r{VT}RNA\t#a4d8a7\tsmall{VT}subunit rRNA\n", encoding="utf-8"
    )
    _gbdraw(mode, "--gbk", "vt.gbk", "-o", "out", *label_args, "-t", "table.tsv", "-f", "svg", cwd=tmp_path)

    root = ET.fromstring((tmp_path / "out.svg").read_bytes())  # expat refuses what XML forbids, as browsers do
    texts = ["".join(element.itertext()) for element in root.iter(f"{SVG}text")]
    assert "s-r RNA" in texts
    assert "small subunit rRNA" in texts
    # The rule's row is keyed by its rule's selector id, whose JSON escapes the character, and named by its caption
    # as drawn (D-44).
    rows = {group.get("data-legend-key"): group.get("data-legend-name") for group in root.iter(f"{SVG}g")
            if group.get("data-legend-key")}
    assert rows['rule:["rRNA","product","s-r\\u000bRNA"]'] == "small subunit rRNA"


def test_a_rule_row_is_written_under_the_id_it_has_in_memory(tmp_path: Path) -> None:
    """OV-4752: a pattern holding U+FFFE or U+FFFF, which ``json.dumps`` writes as they are, gives an id the writer
    does not change (``xml_safe_text`` reads them as spaces), so the row's ``data-legend-key`` is its id and its
    Legend edits bind."""

    pattern = "s-r￾?￿?RNA"
    (tmp_path / "table.tsv").write_text(f"rRNA\tproduct\t{pattern}\t#a4d8a7\tsmall subunit rRNA\n", encoding="utf-8")
    _gbdraw("circular", "--gbk", str(HMMT), "-o", "out", "-t", "table.tsv", "-f", "svg", cwd=tmp_path)

    root = ET.fromstring((tmp_path / "out.svg").read_bytes())
    keys = [group.get("data-legend-key") for group in root.iter(f"{SVG}g") if group.get("data-legend-key")]
    row_id = rule_row_id(("rRNA", "small subunit rRNA", "#a4d8a7", "product", pattern), "rRNA")
    assert row_id == 'rule:["rRNA","product","s-r\\ufffe?\\uffff?RNA"]'
    assert row_id in keys


def test_a_rule_row_of_a_type_holding_the_character_is_written_under_its_id(tmp_path: Path) -> None:
    """D-99: a rule for every type in the type color value draws a row per drawn type, whose id ends in ``@<type>``;
    for a feature type holding U+FFFE that part is written as the type's own row key is (``xml_safe_text``), so the
    writer does not change the id and the row's Legend edits bind."""

    feature_type = "tR\ufffeNA"
    record = HMMT.read_text(encoding="utf-8").replace("     tRNA            ", f"     {feature_type}           ")
    (tmp_path / "in.gbk").write_text(record, encoding="utf-8")
    (tmp_path / "table.tsv").write_text("*\tproduct\ttRNA\tpalette\tHits\n", encoding="utf-8")
    _gbdraw("circular", "--gbk", "in.gbk", "-o", "out", "-t", "table.tsv", "-k", feature_type, "-f", "svg",
            cwd=tmp_path)

    root = ET.fromstring((tmp_path / "out.svg").read_bytes())
    keys = [group.get("data-legend-key") for group in root.iter(f"{SVG}g") if group.get("data-legend-key")]
    row_id = rule_row_id(("*", "Hits", "palette", "product", "tRNA"), feature_type)
    assert row_id in keys
    assert row_id == 'rule:["*","product","tRNA"]@tR NA'


_SOLID = {"type": "solid", "fill": "#a4d8a7", "stroke": "none", "width": 0}


def test_a_legend_row_is_keyed_and_edited_by_the_name_it_is_drawn_with() -> None:
    """The Web stores a Legend edit under the ``data-legend-key`` it reads from the Result, which holds the space."""

    table = LegendTable()
    table.add(f"small{VT}subunit", _SOLID)
    table.add_source(f"GC{VT}content", {**_SOLID, "fill": "#000000"})
    assert list(table) == ["small subunit", "GC content"]
    edits = LegendRowEdits(
        names=((LegendRowKey("small subunit"), LegendRowName("renamed")),), hidden=(LegendRowKey("GC content"),)
    )
    edited = apply_legend_row_edits(table, edits)
    assert edited.names()[LegendRowKey("small subunit")].drawn == "renamed"
    assert LegendRowKey("GC content") not in list(edited)  # a hidden row stays drawn (``drawn_keys``), not shown
    assert edited.hidden_entry(LegendRowKey("GC content")) is not None


def test_a_row_whose_name_is_written_as_its_key_has_no_name_attribute() -> None:
    """A row named with the character is written under its name as drawn, which is its key, so it has no
    ``data-legend-name``, as the Web names a rule row it adds to the live Result."""

    table = LegendTable()
    table.add(f"small{VT}subunit", _SOLID)
    attributes: dict[str, object] = {}
    write_legend_row_names(table)(attributes, LegendRowKey("small subunit"))
    assert attributes == {"data-legend-key": "small subunit"}


def test_names_that_draw_the_same_text_are_one_row_or_numbered() -> None:
    table = LegendTable()
    table.add(f"a{VT}b", _SOLID)
    table.add("a b", _SOLID)
    assert list(table) == ["a b"]
    table.add_source(f"a{VT}b", {**_SOLID, "fill": "#000000"})
    assert [names.drawn for names in table.names().values()] == ["a b (1)", "a b (2)"]


def test_an_italic_caption_holding_the_character_draws_italic() -> None:
    assert italic_markup_runs(f"<i>a{VT}b</i> c\ufffe") == (("a b", "italic"), (" c ", "normal"))


def test_an_interactive_result_keeps_the_value_and_parses(tmp_path: Path) -> None:
    source = HMMT.read_text(encoding="utf-8")
    product = f"s-r{VT}RNA\uffff"
    (tmp_path / "vt.gbk").write_text(source.replace('/product="s-rRNA"', f'/product="{product}"'), encoding="utf-8")
    _gbdraw("circular", "--gbk", "vt.gbk", "-o", "out", "-f", "interactive_svg", cwd=tmp_path)

    (path,) = tmp_path.glob("out*interactive*")
    root = ET.fromstring(path.read_bytes())
    metadata = next(element for element in root.iter(f"{SVG}metadata") if element.get("data-schema"))
    # The metadata is data, not drawn text: its JSON escape keeps the value exact.
    assert product in _strings(json.loads(metadata.text or ""))


def _strings(value: object) -> set[str]:
    if isinstance(value, str):
        return {value}
    if isinstance(value, dict):
        value = list(value.values())
    return set().union(*map(_strings, value)) if isinstance(value, list) else set()


def test_an_interactive_result_named_with_the_character_parses() -> None:
    from gbdraw.render.interactive_svg import enrich_svg

    root = ET.fromstring(enrich_svg('<svg xmlns="http://www.w3.org/2000/svg"/>', result_name=f"a{VT}b\ud800.svg"))
    metadata = next(element for element in root.iter(f"{SVG}metadata") if element.get("data-schema"))
    assert metadata.get("data-result-name") == "a b .svg"


# The characters Unicode names Default_Ignorable_Code_Point (DerivedCoreProperties.txt, unchanged from Unicode 15.1 to
# 17.0): a renderer draws them as nothing. Written out here as the standard lists them.
DEFAULT_IGNORABLE_RANGES = (
    (0x00AD, 0x00AD), (0x034F, 0x034F), (0x061C, 0x061C), (0x115F, 0x1160), (0x17B4, 0x17B5), (0x180B, 0x180F),
    (0x200B, 0x200F), (0x202A, 0x202E), (0x2060, 0x206F), (0x3164, 0x3164), (0xFE00, 0xFE0F), (0xFEFF, 0xFEFF),
    (0xFFA0, 0xFFA0), (0xFFF0, 0xFFF8), (0x1BCA0, 0x1BCA3), (0x1D173, 0x1D17A), (0xE0000, 0xE0FFF),
)
DEFAULT_IGNORABLE = frozenset(code for first, last in DEFAULT_IGNORABLE_RANGES for code in range(first, last + 1))


def test_the_pinned_list_is_unicode_s_derivation_of_default_ignorable() -> None:
    # Default_Ignorable_Code_Point = the format characters (Cf) but the prepended concatenation marks, U+FFF9-U+FFFB and
    # the Egyptian hieroglyph format controls, which draw; with the variation selectors, U+034F, the Hangul fillers and
    # code points Unicode reserves for such characters. Checked against this Python's Unicode data.
    drawn_format = {0x0600, 0x0601, 0x0602, 0x0603, 0x0604, 0x0605, 0x06DD, 0x070F, 0x0890, 0x0891, 0x08E2,
                    0xFFF9, 0xFFFA, 0xFFFB, 0x110BD, 0x110CD, *range(0x13430, 0x13440)}
    formats = {code for code in range(0x110000) if unicodedata.category(chr(code)) == "Cf"}
    assert formats - drawn_format <= DEFAULT_IGNORABLE
    assert {unicodedata.category(chr(code)) for code in DEFAULT_IGNORABLE - formats} <= {"Mn", "Lo", "Cn"}
    assert not any(chr(code).isspace() for code in DEFAULT_IGNORABLE)


def test_a_caption_is_blank_when_it_draws_nothing() -> None:
    # OV-4615, OV-4561 review r1 H1: the one blank rule (``BLANK_CAPTION_PATTERN``, read by the Web from the generated
    # contracts) is Python's ``str.strip`` after the characters XML forbids read as spaces, and the characters a
    # renderer draws as nothing (``DEFAULT_IGNORABLE``): U+0085, U+FEFF and U+200B are blank.
    for code in range(0x110000):
        character = chr(code)
        blank = not xml_safe_text(character * 2).strip() or code in DEFAULT_IGNORABLE
        assert is_blank_caption(character * 2) == blank, hex(code)
    assert is_blank_caption("\x85 \x01\ufeff\u200b\U000e0020") and not is_blank_caption(" a\x0b\u200b")


def test_a_rule_caption_is_read_stripped_as_python_strips_and_empty_when_blank() -> None:
    # OV-4561 review r1 M1: the one reading of a color rule's caption, the Web's ``readRuleCaption``.
    from gbdraw.features.colors import rule_caption

    assert [rule_caption(value) for value in (" Alpha ", "\x85Alpha\u3000", "\ufeff", " \u200b ", None, "a\u200b")] == [
        "Alpha", "Alpha", "", "", "", "a\u200b"]


def test_a_color_table_file_s_captions_are_read_as_the_web_reads_them(tmp_path: Path) -> None:
    # OV-4561 review r1 M1: one caption reading for a file loaded on the CLI and in the Web app
    # (tests/fixtures/saved_rule_captions.json, `color_table_file`; the Web's answer is in tests/web/file-imports.test.mjs).
    from gbdraw.io.colors import read_color_table

    fixture = Path(__file__).parent / "fixtures" / "saved_rule_captions.json"
    case = json.loads(fixture.read_text(encoding="utf-8"))["color_table_file"]
    table = tmp_path / "colors.tsv"
    table.write_text(case["tsv"], encoding="utf-8")
    assert read_color_table(str(table))["caption"].tolist() == case["captions"]


def test_the_legend_order_reads_renderer_rows_as_drawn() -> None:
    # OV-4561 review r1 Left 2: rows of one drawn name and one fill are one row, a renderer row's too (``LegendTable``):
    # the renderer row is keyed as the Result writes it (``type_row``), so the rule captioned like it joins it.
    from gbdraw.web_support.rule_matching import _legend_order

    rules = [{"feat": "tRNA", "qual": "product", "val": "x", "color": "#d3d3d3", "cap": "foo bar"}]
    features = [{"type": f"foo{VT}bar"}, {"type": "tRNA"}]
    order = _legend_order(rules, features, [-1, 0], [0, 1], {"default": "#d3d3d3"})  # type: ignore[arg-type]
    assert order == ["foo bar"]


_NO_SELECTOR = {"hash": None, "record_key": None, "feature_id": None, "location": None, "record_location": None}


@pytest.mark.parametrize("pattern", ["^s-r RNA$", "^s-r\\vRNA$"], ids=["as-drawn", "escape"])
@pytest.mark.parametrize(
    "mode, label_args",
    [
        pytest.param("circular", ("--labels", "out"), marks=pytest.mark.circular),
        pytest.param("linear", ("--show_labels", "all"), marks=pytest.mark.linear),
    ],
)
def test_a_label_table_label_row_matches_the_label_as_drawn_or_as_it_is(
    tmp_path: Path, mode: str, label_args: tuple[str, ...], pattern: str
) -> None:
    # OV-4561 review r2 M1, r3 L2: a Label TSV `label` row reads the label as it is drawn (U+000B as a space), as the
    # Web app writes it, or as it is, as a row written before matched it, on the command line and in Generate.
    source = HMMT.read_text(encoding="utf-8")
    (tmp_path / "vt.gbk").write_text(source.replace('/product="s-rRNA"', f'/product="s-r{VT}RNA"'), encoding="utf-8")
    (tmp_path / "labels.tsv").write_text(f"*\trRNA\tlabel\t{pattern}\tNew name\n", encoding="utf-8")
    _gbdraw(mode, "--gbk", "vt.gbk", "-o", "out", *label_args, "--label_table", "labels.tsv", "-f", "svg", cwd=tmp_path)

    texts = ["".join(element.itertext()) for element in ET.fromstring((tmp_path / "out.svg").read_bytes()).iter(f"{SVG}text")]
    assert "New name" in texts
    assert "s-r RNA" not in texts


def test_label_rules_and_the_blacklist_read_the_label_as_drawn_on_both_surfaces() -> None:
    # OV-4561 review r2 M1, r3 L2: Generate's label text and the Web's rule evaluation (which sends the drawn label
    # text) pick the same row; a row or a blacklist keyword written with the character itself still matches, as before.
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from pandas import DataFrame

    from gbdraw.labels.filtering import _build_label_override_rules, _label_text
    from gbdraw.web_support.rule_matching import evaluate_rules, match_feature

    product = f"foo{VT}bar"
    row = {"record_id": "*", "feature_type": "CDS", "qualifier": "label", "value": "^foo bar$", "label_text": "New name"}
    feature = SeqFeature(FeatureLocation(0, 90, strand=1), type="CDS", qualifiers={"product": [product]})
    filtering = {"priority_map": {}, "whitelist_map": None, "blacklist_keywords": ()}
    rules = _build_label_override_rules(DataFrame([row]))
    assert _label_text(feature, {**filtering, "label_override_rules": rules}, "rec") == ("New name", "product")

    web_row = {"recordId": "*", "featureType": "CDS", "qualifier": "label", "valueRegex": "^foo bar$", "line": 1}
    web = evaluate_rules(
        [match_feature("CDS", "rec", {"product": [product]}, _NO_SELECTOR, label=xml_safe_text(product))], [web_row], "label"
    )  # type: ignore[arg-type]
    assert web["winners"] == [0]

    for raw_pattern in (r"^foo\vbar$", f"^foo{VT}bar$"):
        raw_rules = _build_label_override_rules(DataFrame([{**row, "value": raw_pattern}]))
        assert _label_text(feature, {**filtering, "label_override_rules": raw_rules}, "rec") == ("New name", "product")

    for keyword in ("o b", f"o{VT}b", "O B"):
        assert _label_text(feature, {**filtering, "blacklist_keywords": (keyword,)}, "rec") == ("", "product")
    assert _label_text(feature, {**filtering, "blacklist_keywords": ("o-b",)}, "rec") == (product, "product")


def test_a_color_edit_takes_the_exact_condition_of_a_label_qualifier_drawn_with_a_space() -> None:
    # OV-4561 review r2 M1, r3 L1: the Web sends, for each selected feature, the label it shows and its raw individual
    # label (rule-actions.js `[getDisplayedFeatureLabel, getIndividualFeatureLabel]`). Both are read as drawn, as the
    # qualifier value is, so a value drawn as either is an exact condition, written with the value as it is (color
    # rules match raw values on both surfaces).
    from gbdraw.features.ids import exact_value_pattern
    from gbdraw.web_support.rule_matching import _candidate_conditions, match_feature

    def conditions(labels: list[str], qualifiers: dict[str, list[str]]) -> list[tuple[str, str, str]]:
        request = {"scope": "group", "selected": [0], "labels": [labels], "rules": [], "color": "#ff0000",
                   "caption": "", "joins": None, "drawn": None, "palette": {}}
        features = [match_feature("CDS", "r", qualifiers, _NO_SELECTOR)]  # type: ignore[arg-type]
        return _candidate_conditions(request, features)  # type: ignore[arg-type]

    tag = f"ab{VT}c"
    tag_condition = [("CDS", "locus_tag", exact_value_pattern(tag))]
    assert conditions([xml_safe_text(tag), tag], {"locus_tag": [tag]}) == tag_condition  # drawn
    assert conditions([tag, tag], {"locus_tag": [tag]}) == tag_condition  # label not drawn: both raw
    assert conditions(["X", tag], {"locus_tag": [tag]}) == tag_condition  # label renamed

    # A qualifier drawn under a custom label priority that is not the individual label.
    note = f"n{VT}o"
    assert conditions([xml_safe_text(note), "P"], {"product": ["P"], "note": [note]}) == [
        ("CDS", "product", exact_value_pattern("P")), ("CDS", "note", exact_value_pattern(note)),
    ]
