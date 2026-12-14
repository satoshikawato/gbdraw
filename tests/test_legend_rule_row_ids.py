"""Prototype readings of form 2 option B (stable Legend row identity): a rule row is keyed by its rule's selector
(``rule_row_id``), a request key is read once (``resolve_legend_row_key``: id, else an unedited drawn name, else a
written name), and rows of one drawn name and one swatch are merged after the edits, always."""

from __future__ import annotations

import html
import re
import sys
from pathlib import Path

import pytest

from gbdraw.legend.table import (
    LegendRowEdits,
    LegendRowKey,
    LegendRowName,
    LegendTable,
    apply_legend_row_edits,
    resolve_legend_row_key,
    rule_row_id,
)

RED = {"type": "solid", "fill": "#e63946", "stroke": "none", "width": 0}
TEAL = {"type": "solid", "fill": "#2a9d8f", "stroke": "none", "width": 0}
GREEN = {"type": "solid", "fill": "#6ff07d", "stroke": "none", "width": 0}
BLUE = {"type": "solid", "fill": "#54bcf8", "stroke": "none", "width": 0}
ND1 = rule_row_id(("CDS", "Hits", "#e63946", "gene", "^ND1$"), "CDS")
COX1 = rule_row_id(("CDS", "Hits", "#2a9d8f", "gene", "^COX1$"), "CDS")


def hits_table(cox1_fill=TEAL) -> LegendTable:
    table = LegendTable()
    table.add_rule("Hits", RED, ND1)
    table.add_rule("Hits", cox1_fill, COX1)
    table.add("other proteins", BLUE)
    return table


def edits(*names: tuple[str, str], hidden: tuple[str, ...] = ()) -> LegendRowEdits:
    return LegendRowEdits(names=tuple((LegendRowKey(key), LegendRowName(name)) for key, name in names),
                          hidden=tuple(LegendRowKey(key) for key in hidden))


def drawn(table: LegendTable) -> dict[str, str]:
    return {key: names.drawn for key, names in table.names().items()}


def test_a_rule_row_id_is_its_selector_whatever_its_caption_or_color():
    assert ND1 == 'rule:["CDS","gene","^ND1$"]'
    assert rule_row_id(("CDS", "Other", "#000000", "gene", "^ND1$"), "CDS") == ND1
    # A rule for every type in the type color value draws a row per type.
    assert rule_row_id(("*", "Ribosomal", "palette", "product", "x"), "rRNA") == 'rule:["*","product","x"]@rRNA'


def test_a_request_key_reads_the_id_then_the_unedited_drawn_name_then_the_written_name():
    """V10: the CLI's --legend_rows key (and any request key) is read once."""
    table = hits_table()
    assert resolve_legend_row_key(table, ND1) == (ND1,)
    assert resolve_legend_row_key(table, LegendRowKey("Hits (2)")) == (COX1,)
    assert resolve_legend_row_key(table, LegendRowKey("Hits")) == (ND1, COX1)
    assert resolve_legend_row_key(table, LegendRowKey("No such row")) == ()


def test_a_written_name_renames_every_row_of_it_and_a_drawn_name_one():
    assert drawn(apply_legend_row_edits(hits_table(), edits(("Hits", "Marker")))) == {
        ND1: "Marker (1)", COX1: "Marker (2)", "other proteins": "other proteins"}
    assert drawn(apply_legend_row_edits(hits_table(), edits(("Hits (2)", "Marker 2")))) == {
        ND1: "Hits", COX1: "Marker 2", "other proteins": "other proteins"}


def test_two_rules_of_one_caption_and_color_draw_one_row_and_split_into_two_with_their_own_ids():
    """V8: the rows keep their ids through a recolor, so each keeps its records."""
    same = apply_legend_row_edits(hits_table(RED), LegendRowEdits())
    assert drawn(same) == {ND1: "Hits", "other proteins": "other proteins"}
    assert same.hidden_entry(COX1) is not None
    split = apply_legend_row_edits(hits_table(TEAL), LegendRowEdits())
    assert drawn(split) == {ND1: "Hits (1)", COX1: "Hits (2)", "other proteins": "other proteins"}


def rrna_table() -> tuple[LegendTable, LegendRowKey]:
    """OV-4212: a rule on ND1 in rRNA's color captioned "rRNA", beside the rRNA type row."""
    rule = rule_row_id(("CDS", "rRNA", "#6ff07d", "gene", "^ND1$"), "CDS")
    table = LegendTable()
    table.add("rRNA", GREEN)
    table.add_rule("rRNA", GREEN, rule)
    return table, rule


def test_a_key_of_a_merged_row_reads_every_row_it_stands_for():
    """D-45: the type row rRNA and a rule row "rRNA" in rRNA's color are one row; a key of either names both, as the
    Web writes an edit of the merged row for every row it stands for (``legendRowKeys``)."""
    table, rule = rrna_table()
    assert drawn(apply_legend_row_edits(table, LegendRowEdits())) == {"rRNA": "rRNA"}
    assert resolve_legend_row_key(table, LegendRowKey("rRNA")) == ("rRNA", rule)
    assert resolve_legend_row_key(table, rule) == ("rRNA", rule)
    assert resolve_legend_row_key(hits_table(RED), ND1) == (ND1, COX1)
    assert resolve_legend_row_key(hits_table(RED), COX1) == (ND1, COX1)
    # Rows of one name in two swatches are two rows: a key names its own.
    assert resolve_legend_row_key(hits_table(TEAL), ND1) == (ND1,)


def test_a_renamed_merged_row_is_drawn_once_with_the_new_name():
    table, rule = rrna_table()
    for key in ("rRNA", rule):
        renamed = apply_legend_row_edits(table, edits((key, "ribosomal")))
        assert drawn(renamed) == {"rRNA": "ribosomal"}
        assert renamed.hidden_entry(rule) is not None


def test_a_deleted_merged_row_draws_none_of_its_rows():
    table, rule = rrna_table()
    for key in ("rRNA", rule):
        assert drawn(apply_legend_row_edits(table, edits(hidden=(key,)))) == {}
    for key in (ND1, COX1, "Hits"):
        assert drawn(apply_legend_row_edits(hits_table(RED), edits(hidden=(key,)))) == {
            "other proteins": "other proteins"}


def test_an_ordered_merged_row_moves_with_every_row_it_stands_for():
    table = hits_table(RED)
    moved = apply_legend_row_edits(table, LegendRowEdits(order=(LegendRowKey("other proteins"), COX1)))
    assert list(moved.names()) == ["other proteins", ND1]
    assert moved.drawn_keys() == ("other proteins", ND1, COX1)


def test_one_key_of_a_merged_row_draws_what_the_web_writes_for_every_row():
    """A Web Session lists every row of a merged row (``legendRowKeys``); the CLI's one key draws the same, and the
    Session's keys, each read as the merged row, have no second effect."""
    table, rule = rrna_table()
    for one, every in (
        (edits(hidden=("rRNA",)), edits(hidden=("rRNA", rule))),
        (edits(("rRNA", "ribosomal")), edits(("rRNA", "ribosomal"), (rule, "ribosomal"))),
    ):
        a, b = apply_legend_row_edits(table, one), apply_legend_row_edits(table, every)
        assert (a.names(), a._hidden, a.drawn_keys()) == (b.names(), b._hidden, b.drawn_keys())


INPUTS = Path(__file__).resolve().parent / "test_inputs"
MITO = INPUTS / "HmmtDNA.gbk"
# The rRNA type row's default fill in HmmtDNA's drawing, and a rule captioned "rRNA" in it: the joined form.
JOINED_TABLE = "CDS\tgene\t^ND1$\t#71ee7d\trRNA\n"
JOINED_RULE = rule_row_id(("CDS", "rRNA", "#71ee7d", "gene", "^ND1$"), "CDS")


def _gbdraw(monkeypatch, capsys, *args: str) -> tuple[int, str]:
    from gbdraw import cli

    monkeypatch.setattr(sys, "argv", ["gbdraw", *args])
    try:
        cli.main()
        status = 0
    except SystemExit as exit_:
        status = int(exit_.code or 0)
    return status, capsys.readouterr().err


def _shown_rows(svg: str) -> list[tuple[str, str]]:
    """The shown feature Legend rows of each Legend group (a Linear figure draws two): key and text, once each."""

    rows: dict[tuple[str, str], None] = {}
    for match in re.finditer(r'<g ([^>]*data-legend-key="[^"]*"[^>]*)>(.*?)</g>', svg):
        attributes = dict(re.findall(r'([\w:-]+)="([^"]*)"', match[1]))
        text = re.search(r"<text[^>]*>([^<]*)</text>", match[2])
        if attributes.get("display") != "none":
            rows[html.unescape(attributes["data-legend-key"]), html.unescape(text[1]) if text else ""] = None
    return list(rows)


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_the_cli_key_of_a_merged_row_edits_every_row_it_stands_for(mode: str, tmp_path: Path, monkeypatch, capsys):
    """D-45 through ``gbdraw --legend_rows``: in the joined form, ``rRNA hidden`` draws no rRNA row and ``rRNA
    ribosomal`` draws one; the Web's form of each (every row's key) draws the same SVG."""

    colors = tmp_path / "rules.tsv"
    colors.write_text(JOINED_TABLE, encoding="utf-8")

    def draw(name: str, rows: str) -> str:
        table = tmp_path / f"{name}.tsv"
        table.write_text("key\tname\thidden\tposition\n" + rows, encoding="utf-8")
        status, err = _gbdraw(monkeypatch, capsys, mode, "--gbk", str(MITO), "-t", str(colors), "--legend_rows",
                              str(table), "-o", str(tmp_path / name), "-f", "svg")
        assert status == 0, err
        return (tmp_path / f"{name}.svg").read_text(encoding="utf-8")

    plain = _shown_rows(draw("plain", ""))
    assert [text for _key, text in plain].count("rRNA") == 1
    hidden = draw("hidden", "rRNA\t\ttrue\n")
    assert [row for row in _shown_rows(hidden) if row[1] == "rRNA"] == []
    assert hidden == draw("hidden_web", f"rRNA\t\ttrue\n{JOINED_RULE}\t\ttrue\n")
    renamed = _shown_rows(draw("renamed", "rRNA\tribosomal\n"))
    assert [text for _key, text in renamed].count("ribosomal") == 1
    assert [row for row in renamed if row[1] == "rRNA"] == []
    assert renamed == _shown_rows(draw("renamed_web", f"rRNA\tribosomal\n{JOINED_RULE}\tribosomal\n"))


def test_a_hidden_record_for_each_row_of_a_merged_row_draws_none_of_them_before_and_after_a_split():
    """D-43: the Web writes a delete of a merged row for every row it stands for; Python hides each, so no row of
    the name is drawn, and a recolor that splits the rows leaves both hidden."""
    for cox1_fill in (RED, TEAL):
        assert drawn(apply_legend_row_edits(hits_table(cox1_fill), edits(hidden=(ND1, COX1)))) == {
            "other proteins": "other proteins"}
    table, rule = rrna_table()
    assert drawn(apply_legend_row_edits(table, edits(hidden=("rRNA", rule)))) == {}
