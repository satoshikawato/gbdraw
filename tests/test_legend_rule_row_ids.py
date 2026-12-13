"""Prototype readings of form 2 option B (stable Legend row identity): a rule row is keyed by its rule's selector
(``rule_row_id``), a request key is read once (``resolve_legend_row_key``: id, else an unedited drawn name, else a
written name), and rows of one drawn name and one swatch are merged after the edits, always."""

from __future__ import annotations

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


def test_a_renamed_type_row_leaves_a_rule_row_of_its_caption_in_its_own_row():
    table, rule = rrna_table()
    assert drawn(apply_legend_row_edits(table, LegendRowEdits())) == {"rRNA": "rRNA"}
    assert drawn(apply_legend_row_edits(table, edits(("rRNA", "ribosomal")))) == {"rRNA": "ribosomal", rule: "rRNA"}


def test_a_deleted_type_row_leaves_a_rule_row_of_its_caption_shown():
    table, rule = rrna_table()
    assert drawn(apply_legend_row_edits(table, edits(hidden=("rRNA",)))) == {rule: "rRNA"}


def test_a_hidden_record_for_each_row_of_a_merged_row_draws_none_of_them_before_and_after_a_split():
    """D-43: the Web writes a delete of a merged row for every row it stands for; Python hides each, so no row of
    the name is drawn, and a recolor that splits the rows leaves both hidden."""
    for cox1_fill in (RED, TEAL):
        assert drawn(apply_legend_row_edits(hits_table(cox1_fill), edits(hidden=(ND1, COX1)))) == {
            "other proteins": "other proteins"}
    table, rule = rrna_table()
    assert drawn(apply_legend_row_edits(table, edits(hidden=("rRNA", rule)))) == {}
