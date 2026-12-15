"""Readings of form 2 option B (stable Legend row identity): a rule row is keyed by its rule's selector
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


def test_a_key_of_a_merged_row_reads_its_own_row():
    """D-64 (OV-4212): the type row rRNA and a rule row "rRNA" in rRNA's color are drawn as one row, yet a key names
    its own row; a drawn name or a written name names every row of it."""
    table, rule = rrna_table()
    assert drawn(apply_legend_row_edits(table, LegendRowEdits())) == {"rRNA": "rRNA"}
    assert resolve_legend_row_key(table, LegendRowKey("rRNA")) == ("rRNA",)
    assert resolve_legend_row_key(table, rule) == (rule,)
    assert resolve_legend_row_key(hits_table(RED), ND1) == (ND1,)
    assert resolve_legend_row_key(hits_table(RED), COX1) == (COX1,)
    assert resolve_legend_row_key(hits_table(RED), LegendRowKey("Hits")) == (ND1, COX1)
    assert resolve_legend_row_key(hits_table(TEAL), ND1) == (ND1,)


def test_a_rename_of_one_key_of_a_merged_row_renames_its_own_row():
    """OV-4212, the rename form: the type row takes the name, the rule row keeps its caption and is drawn alone."""
    table, rule = rrna_table()
    assert drawn(apply_legend_row_edits(table, edits(("rRNA", "ribosomal")))) == {"rRNA": "ribosomal", rule: "rRNA"}
    assert drawn(apply_legend_row_edits(table, edits((rule, "ribosomal")))) == {"rRNA": "rRNA", rule: "ribosomal"}
    every = apply_legend_row_edits(table, edits(("rRNA", "ribosomal"), (rule, "ribosomal")))
    assert drawn(every) == {"rRNA": "ribosomal"}
    assert every.hidden_entry(rule) is not None


def test_a_delete_of_one_key_of_a_merged_row_hides_its_own_row():
    """OV-4212, the deletion form: the rule row is drawn alone with its caption; every key hides the drawn row."""
    table, rule = rrna_table()
    assert drawn(apply_legend_row_edits(table, edits(hidden=("rRNA",)))) == {rule: "rRNA"}
    assert drawn(apply_legend_row_edits(table, edits(hidden=(rule,)))) == {"rRNA": "rRNA"}
    assert drawn(apply_legend_row_edits(table, edits(hidden=("rRNA", rule)))) == {}
    assert drawn(apply_legend_row_edits(hits_table(RED), edits(hidden=(ND1,)))) == {
        COX1: "Hits", "other proteins": "other proteins"}
    for hidden in ((ND1, COX1), ("Hits",)):
        assert drawn(apply_legend_row_edits(hits_table(RED), edits(hidden=hidden))) == {
            "other proteins": "other proteins"}


def test_an_ordered_key_of_a_merged_row_moves_the_row_it_is_drawn_in_after_the_edits():
    """The rows stay one drawn row after the order, so the listed key moves it and draws it."""
    table = hits_table(RED)
    moved = apply_legend_row_edits(table, LegendRowEdits(order=(LegendRowKey("other proteins"), COX1)))
    assert drawn(moved) == {"other proteins": "other proteins", COX1: "Hits"}
    assert moved.drawn_keys() == ("other proteins", COX1, ND1)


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
def test_the_cli_key_of_a_merged_row_edits_its_own_row(mode: str, tmp_path: Path, monkeypatch, capsys):
    """D-64 (OV-4212) through ``gbdraw --legend_rows``: in the joined form, ``rRNA hidden`` hides the type row and
    ``rRNA ribosomal`` renames it, and ND1's rule row is drawn alone as "rRNA"; the Web's form of an edit of the
    merged row (every row's key) hides it or draws it once with the new name."""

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
    hidden = _shown_rows(draw("hidden", "rRNA\t\ttrue\n"))
    assert [row for row in hidden if row[1] == "rRNA"] == [(JOINED_RULE, "rRNA")]
    hidden_web = _shown_rows(draw("hidden_web", f"rRNA\t\ttrue\n{JOINED_RULE}\t\ttrue\n"))
    assert [row for row in hidden_web if row[1] == "rRNA"] == []
    renamed = _shown_rows(draw("renamed", "rRNA\tribosomal\n"))
    assert [row for row in renamed if row[1] in ("rRNA", "ribosomal")] == [("ribosomal", "ribosomal"), (JOINED_RULE, "rRNA")]
    renamed_web = _shown_rows(draw("renamed_web", f"rRNA\tribosomal\n{JOINED_RULE}\tribosomal\n"))
    assert [row for row in renamed_web if row[1] in ("rRNA", "ribosomal")] == [("ribosomal", "ribosomal")]


def test_a_hidden_record_for_each_row_of_a_merged_row_draws_none_of_them_before_and_after_a_split():
    """D-43: the Web writes a delete of a merged row for every row it stands for; Python hides each, so no row of
    the name is drawn, and a recolor that splits the rows leaves both hidden."""
    for cox1_fill in (RED, TEAL):
        assert drawn(apply_legend_row_edits(hits_table(cox1_fill), edits(hidden=(ND1, COX1)))) == {
            "other proteins": "other proteins"}
    table, rule = rrna_table()
    assert drawn(apply_legend_row_edits(table, edits(hidden=("rRNA", rule)))) == {}
