"""The records of every GFF3 input, as gbdraw's GFF3 reader reads them, equal dev's BCBio-GFF read (the oracle).

The oracle (``tests/utils/gff3_oracle.py``) is a frozen copy of dev f5d7be14f's
GFF3 feature path: BCBio-GFF's ``GFF.parse`` with gbdraw's repair of mixed
attribute separators, then the type canonicalization and the multipart
normalization. ``gbdraw.io.gff3_records.read_gff3_records`` is given the same
lines (``read_gff3_text``). For each input:

- the records come in the same order with equal id, name, description,
  annotations, dbxrefs and sequence length;
- the feature trees are equal node by node (type, ``str`` and ``repr`` of the
  location, strand, id, qualifier keys in order with their values, children in
  order), and a feature object stands in two places of the port's trees exactly
  when it does in the oracle's;
- the feature table's rows are the oracle's flattened rows (``oracle_gff3_rows``)
  with equal type and parts;
- an input the oracle refuses, the port refuses with the same exception type and
  message, except the refusals the port repairs (``REPAIRED`` section below): a
  "." attribute column, rows that share an ID and hold a child outside each of
  their spans, a row whose start is past its end, a cycle of Parent values
  under a feature. The oracle still refuses those
  files; the port loads them with the features their rows describe.
- the port also repairs four readings of the oracle (``REPAIRED`` too): an ID
  repeated on two sequences, children of one missing parent on two sequences,
  a multipart member under two parents, and a row placed once per missing
  parent (or repeated Parent value) it names. The port resolves ID and Parent
  within a sequence first, joins a group of members once and places a row once
  under each parent it names (top-level once when no parent holds it).

The corpus files do not reach every assembly rule, so constructed inputs
(``ASSEMBLY_CASES``) add them: a feature under two parents, multipart groups,
duplicate parent IDs, orphans, a self-parent and children given first; and
(``LINE_CASES``) GFF2/GTF lines, columns, annotation lines, directives,
attribute values, refusals and the ``##FASTA`` part. Seeded generated attribute
columns (``GENERATED_COLUMNS``) are compared the same way.
"""

from __future__ import annotations

import os
import random
import re
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path
from typing import TypeVar

import pytest
from Bio.SeqFeature import CompoundLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.io.feature_table import GFF3_ROWS_LEFT_OUT_ANNOTATION, FeatureTable, Gff3RowLeftOut
from gbdraw.io.genome import parse_gff_fasta
from gbdraw.io.gff3_records import Gff3Record, read_gff3_records
from gbdraw.io.record_sequences import read_gff3_text
from tests.utils.gff3_oracle import oracle_gff3_records, oracle_gff3_rows

ROOT = Path(__file__).resolve().parents[1]
CORPUS = [
    *sorted((ROOT / "tests" / "fixtures" / "input_variants").glob("*.gff3")),
    ROOT / "tests" / "test_inputs" / "NC_013668.gff3",
    ROOT / "gbdraw" / "web" / "tutorial-data" / "lambda-gff3" / "NC_001416.gff3",
]

_T = TypeVar("_T")


def _outcome(read: Callable[[], _T]) -> tuple[_T | None, Exception | None]:
    try:
        return read(), None
    except Exception as error:  # noqa: BLE001 - the refusal itself is compared
        return None, error


class _Sharing:
    """Pairs each oracle feature with the port's feature in its place; one object pairs with one object."""

    def __init__(self) -> None:
        self.port_of: dict[int, int] = {}
        self.oracle_of: dict[int, int] = {}

    def pair(self, expected: SeqFeature, actual: SeqFeature) -> bool:
        """Record the pair; True when the oracle's feature is met for the first time."""

        first = id(expected) not in self.port_of
        assert self.port_of.setdefault(id(expected), id(actual)) == id(actual)
        assert self.oracle_of.setdefault(id(actual), id(expected)) == id(expected)
        return first


def _assert_tree(expected: list[SeqFeature], actual: list[SeqFeature], sharing: _Sharing, where: str) -> None:
    assert len(actual) == len(expected), where
    for index, (want, got) in enumerate(zip(expected, actual)):
        at = f"{where}/{index}"
        assert (str(got.type), str(got.location), repr(got.location), got.location.strand, got.id) == (
            str(want.type), str(want.location), repr(want.location), want.location.strand, want.id), at
        assert list(got.qualifiers.items()) == list(want.qualifiers.items()), at
        if sharing.pair(want, got):
            _assert_tree(want.sub_features, got.sub_features, sharing, at)


def _table_rows(table: FeatureTable) -> list[tuple[str, int, list[tuple[int, int, int | None]]]]:
    strands = {1: 1, -1: -1, 0: 0, 2: None}
    return [
        (
            table.types[int(table.type_index[row])],
            int(table.operator[row]),
            [
                (int(table.part_start[at]), int(table.part_end[at]), strands[int(table.part_strand[at])])
                for at in range(int(table.first_part[row]), int(table.first_part[row + 1]))
            ],
        )
        for row in range(len(table))
        if row not in table.rare  # a rare row's location is compared as an object
    ]


def _oracle_rows(record: SeqRecord) -> list[tuple[str, int, list[tuple[int, int, int | None]]]]:
    return [
        (
            str(feature.type),
            1 if isinstance(feature.location, CompoundLocation) else 0,
            [(int(part.start), int(part.end), part.strand) for part in feature.location.parts],
        )
        for feature in oracle_gff3_rows(record)
    ]


def _assert_record(expected: SeqRecord, actual: Gff3Record, sharing: _Sharing) -> None:
    record = actual.record
    assert (record.id, record.name, record.description, record.dbxrefs, len(record.seq)) == (
        expected.id, expected.name, expected.description, expected.dbxrefs, len(expected.seq))
    assert record.annotations == expected.annotations
    _assert_tree(expected.features, record.features, sharing, str(expected.id))
    assert _table_rows(actual.table) == _oracle_rows(expected)
    assert not actual.table.rare and actual.table.ids is None and actual.table.qualifiers is None


def test_corpus_holds_the_gff3_inputs() -> None:
    assert len(CORPUS) == 17 and all(path.is_file() for path in CORPUS)


def _assert_equal_reads(path: Path, *, placed_once: bool = False) -> None:
    """The port reads ``path`` as the oracle does, or refuses it with the same exception and message.

    ``placed_once``: the oracle's top-level features count once each (``REPAIRED``: the oracle places a row once per
    missing parent it names, and the port once).
    """

    expected, refusal = _outcome(lambda: oracle_gff3_records(path))
    if placed_once and expected is not None:
        for record in expected:
            record.features = list({id(feature): feature for feature in record.features}.values())
    actual, port_refusal = _outcome(lambda: read_gff3_text(path, read_gff3_records))
    if refusal is not None:
        assert type(port_refusal) is type(refusal), port_refusal
        assert str(port_refusal) == str(refusal)
        return
    assert port_refusal is None, port_refusal
    assert expected is not None and actual is not None
    assert len(actual) == len(expected)
    sharing = _Sharing()
    for want, got in zip(expected, actual):
        _assert_record(want, got, sharing)


@pytest.mark.parametrize("path", CORPUS, ids=lambda path: path.name)
def test_gff3_records_equal_the_oracle(path: Path) -> None:
    _assert_equal_reads(path)


def _gff3(tmp_path: Path, text: str) -> Path:
    """A GFF3 file of ``text``: one row per line, its columns separated by blanks (no blank inside a column)."""

    rows = ["\t".join(line.split()) for line in text.strip().splitlines()]
    path = tmp_path / "case.gff3"
    path.write_text("##gff-version 3\n" + "\n".join(rows) + "\n", encoding="utf-8")
    return path


# Constructed inputs that reach BCBio-GFF's assembly rules and gbdraw's multipart join; one (id, rows) per case.
ASSEMBLY_CASES = [
    # a. one feature under two parents
    ("shared_child_one_record", """
        r1 . gene 1 100 . + . ID=a
        r1 . gene 1 100 . + . ID=b
        r1 . mRNA 10 90 . + . ID=m;Parent=a,b
    """),
    ("shared_child_with_children", """
        r1 . gene 1 100 . + . ID=a
        r1 . gene 1 100 . + . ID=b
        r1 . mRNA 10 90 . + . ID=m;Parent=a,b
        r1 . exon 10 40 . + . ID=e1;Parent=m
        r1 . exon 60 90 . + . ID=e2;Parent=m
    """),
    # b. multipart groups (same type and ID)
    ("group_plus_out_of_file_order", """
        r1 . CDS 50 60 . + 0 ID=c
        r1 . CDS 10 20 . + 0 ID=c
        r1 . CDS 30 40 . + 0 ID=c
    """),
    ("group_minus_out_of_file_order", """
        r1 . CDS 10 20 . - 0 ID=c
        r1 . CDS 50 60 . - 0 ID=c
        r1 . CDS 30 40 . - 0 ID=c
    """),
    ("group_mixed_strands_file_order", """
        r1 . CDS 50 60 . + 0 ID=c
        r1 . CDS 10 20 . - 0 ID=c
        r1 . CDS 30 40 . + 0 ID=c
    """),
    ("group_repeated_phase_per_part", """
        r1 . CDS 10 20 . + 0 ID=c
        r1 . CDS 30 40 . + 2 ID=c
        r1 . CDS 50 60 . + 2 ID=c
    """),
    ("group_qualifiers_merged", """
        r1 . CDS 10 20 . + 0 ID=c;Note=x;product=p
        r1 . CDS 30 40 . + 0 ID=c;Note=y;product=p;gene=g1
        r1 . CDS 50 60 . + 0 ID=c;Note=x,z
    """),
    ("group_nested_under_one_mrna", """
        r1 . gene 1 100 . + . ID=g
        r1 . mRNA 1 100 . + . ID=m;Parent=g
        r1 . CDS 50 60 . + 0 ID=c;Parent=m
        r1 . CDS 10 20 . + 0 ID=c;Parent=m
    """),
    ("group_members_under_two_parents", """
        r1 . mRNA 1 50 . + . ID=m1
        r1 . mRNA 51 100 . + . ID=m2
        r1 . CDS 60 70 . + 0 ID=c;Parent=m2
        r1 . CDS 10 20 . + 0 ID=c;Parent=m1
    """),
    ("group_members_with_children", """
        r1 . gene 50 60 . + . ID=g
        r1 . gene 10 20 . + . ID=g
        r1 . exon 52 58 . + . ID=e2;Parent=g
        r1 . exon 12 18 . + . ID=e1;Parent=g
        r1 . CDS 55 58 . + 0 ID=c;Parent=g
        r1 . CDS 12 15 . + 0 ID=c;Parent=g
    """),
    # rows with equal starts: the shorter first on the plus strand, the longer first on the minus strand
    ("multipart_equal_starts_plus", """
        r1 . CDS 10 30 . + . ID=c
        r1 . CDS 10 20 . + . ID=c
    """),
    ("multipart_equal_starts_minus", """
        r1 . CDS 10 20 . - . ID=c
        r1 . CDS 5 30 . - . ID=c
        r1 . CDS 10 30 . - . ID=c
    """),
    # c. duplicate parent IDs
    ("dup_parent_ids_children_in_each_span", """
        r1 . gene 1 100 . + . ID=g
        r1 . region 200 300 . + . ID=g
        r1 . mRNA 210 290 . + . ID=m2;Parent=g
        r1 . mRNA 10 90 . + . ID=m1;Parent=g
    """),
    ("dup_parent_ids_identical_spans", """
        r1 . gene 1 100 . + . ID=g
        r1 . region 1 100 . + . ID=g
        r1 . mRNA 10 90 . + . ID=m;Parent=g
    """),
    ("one_parent_child_outside_its_span", """
        r1 . gene 1 100 . + . ID=a
        r1 . mRNA 150 160 . + . ID=m;Parent=a
    """),
    ("two_parents_remap_every_id", """
        r1 . gene 1 100 . + . ID=a
        r1 . gene 200 300 . + . ID=b
        r1 . mRNA 150 160 . + . ID=m;Parent=a
    """),
    # d. an ID whose children another node already took
    ("reused_id_gets_no_children", """
        r1 . gene 1 100 . + . ID=g
        r1 . mRNA 10 90 . + . ID=m;Parent=g
        r1 . exon 10 40 . + . ID=e;Parent=m
        r1 . region 10 90 . + . ID=m
    """),
    # e. orphans (children of a missing parent)
    ("one_orphan_stays_top_level", """
        r1 . mRNA 10 90 . + . ID=m;Parent=missing
        r1 . exon 10 40 . + . ID=e;Parent=m
    """),
    ("orphans_one_strand_inferred_parent", """
        r1 . exon 60 90 . - . ID=e2;Parent=missing
        r1 . exon 10 40 . - . ID=e1;Parent=missing
    """),
    ("orphans_mixed_strands_inferred_parent", """
        r1 . exon 60 90 . - . ID=e2;Parent=missing
        r1 . exon 10 40 . + . ID=e1;Parent=missing
    """),
    # f. self-parent, children before their parents
    ("self_parent", """
        r1 . gene 1 100 . + . ID=x;Parent=x;Name=n
    """),
    ("three_levels_children_first", """
        r1 . exon 10 40 . + . ID=e;Parent=m
        r1 . mRNA 10 90 . + . ID=m;Parent=g
        r1 . gene 1 100 . + . ID=g
    """),
    ("parent_cycle_without_root", """
        r1 . mRNA 10 90 . + . ID=a;Parent=b
        r1 . mRNA 10 90 . + . ID=b;Parent=a
    """),
    # g. child rows with "." in column 1: no sequence named, so the row is on its parent's (BCBio looks the Parent up
    # over the whole file); nested "." rows too
    ("dot_seqid_child", """
        r1 . gene 10 100 . + . ID=g
        . . CDS 10 60 . + 0 Parent=g
    """),
    ("dot_seqid_nested_children", """
        r1 . gene 10 200 . + . ID=g
        . . mRNA 10 150 . + . ID=m;Parent=g
        . . CDS 20 60 . + 0 Parent=m
        r1 . CDS 120 180 . + 0 ID=a
    """),
    ("dot_seqid_children_first", """
        . . CDS 20 60 . + 0 Parent=m
        . . mRNA 10 150 . + . ID=m;Parent=g
        r2 . gene 1 50 . + . ID=h
        r1 . gene 10 200 . + . ID=g
    """),
]


@pytest.mark.parametrize("text", [text for _, text in ASSEMBLY_CASES], ids=[case for case, _ in ASSEMBLY_CASES])
def test_assembly_rules_equal_the_oracle(tmp_path: Path, text: str) -> None:
    _assert_equal_reads(_gff3(tmp_path, text))



# --- Line, attribute, directive and FASTA rules ---------------------------------------------------------------------


def _row(attributes: str | None, *, seqid: str = "r1", source: str = ".", kind: str = "gene", start: str = "1",
         end: str = "100", score: str = ".", strand: str = "+", phase: str = ".") -> str:
    """One GFF line; ``attributes`` None gives an 8-column line."""

    columns = [seqid, source, kind, start, end, score, strand, phase]
    return "\t".join(columns if attributes is None else [*columns, attributes])


def _text(*lines: str) -> str:
    return "\n".join(["##gff-version 3", *lines]) + "\n"


def _raw_gff3(tmp_path: Path, text: str) -> Path:
    """A GFF3 file holding exactly ``text`` (blanks, tabs and line ends as given)."""

    path = tmp_path / "case.gff3"
    path.write_bytes(text.encode("utf-8"))
    return path


# Constructed inputs that reach BCBio-GFF's line map, attribute split, directives, annotation lines and FASTA part,
# and gbdraw's separator repair; one (id, file text) per case.
LINE_CASES = [
    # a. GFF2/GTF lines
    ("gtf_transcript_id_is_parent", _text(
        _row('gene_id "g"; transcript_id "t";', kind="exon", start="1", end="50"),
        _row('gene_id "g"; transcript_id "t";', kind="exon", start="60", end="100"))),
    ("gtf_transcriptId_is_parent", _text(_row('transcriptId "t"; name "x"', kind="exon"))),
    ("gtf_proteinId_is_parent", _text(_row('proteinId "p"; name x', kind="CDS"))),
    ("gtf_transcript_id_before_proteinId", _text(_row('proteinId "p"; transcript_id "t"', kind="CDS"))),
    ("gtf_quoted_value_with_spaces", _text(_row('gene_id "g"; note "a b  c"; transcript_id "t"', kind="exon"))),
    ("gtf_unquoted_value_with_spaces", _text(_row("gene_id g; note a b c", kind="exon"))),
    ("gtf_quoted_value_with_semicolon", _text(_row('gene_id "g"; note "a; b"', kind="exon"))),
    ("gtf_id_key", _text(_row('ID "t"; note x', kind="mRNA"), _row('transcript_id "t"', kind="exon"))),
    ("wormbase_transcript_and_exon", _text(
        _row('Transcript "t1"', kind="Transcript"),
        _row('Transcript "t1"', kind="exon", start="10", end="40"),
        _row('Transcript "t1"', kind="mRNA", start="10", end="40"))),
    ("wormbase_cds_and_coding_exon", _text(
        _row('CDS "c1"', kind="CDS"),
        _row('CDS "c1"', kind="coding_exon", start="10", end="40"),
        _row('CDS "c1"', kind="intron", start="41", end="50"))),
    ("wormbase_transcript_with_id", _text(_row('ID "x"; Transcript "t1"', kind="Transcript"))),
    ("wormbase_transcript_id_wins_parent", _text(_row('Transcript "t1"; transcript_id "t2"', kind="exon"))),
    ("gtf_duplicate_parents_remap_transcript_id", _text(
        _row("ID t", kind="mRNA", start="1", end="100"),
        _row("ID t", kind="mRNA", start="200", end="300"),
        _row('transcript_id "t"', kind="exon", start="10", end="20"),
        _row('transcript_id "t"', kind="exon", start="210", end="220"))),
    ("gff3_first_piece_then_gtf_piece", _text(_row('ID=a;note "x y"'))),
    ("gtf_first_piece_then_gff3_piece", _text(_row('gene_id "g"; ID=x', kind="exon"))),
    ("wormbase_transcript_child_types", _text(
        _row('Transcript "t1"', kind="Transcript"),
        *(_row('Transcript "t1"', kind=kind, start="10", end="40") for kind in (
            "three_prime_UTR", "five_prime_UTR", "CDS", "stop_codon", "start_codon", "three_prime_utr", "gene")))),
    ("wormbase_row_with_transcript_and_cds", _text(
        _row('CDS "c1"; Transcript "t1"', kind="CDS"), _row('Transcript "t1"; CDS "c1"', kind="Transcript"))),
    # b. columns
    ("eight_columns", _text(_row(None), _row(None, kind="exon", start="10", end="20"))),
    ("zero_length_row", _text(_row("ID=a", start="5", end="4"))),
    ("source_score_phase_filled", _text(_row("ID=a", source="src", score="1.5", phase="0", strand="-"))),
    ("dot_source", _text(_row("ID=a", score="2", phase="1"))),
    ("dot_score", _text(_row("ID=a", source="s", phase="2"))),
    ("dot_phase", _text(_row("ID=a", source="s", score="3"))),
    ("dot_strand", _text(_row("ID=a", strand="."))),
    ("question_strand", _text(_row("ID=a", strand="?"))),
    ("unknown_strand", _text(_row("ID=a", strand="x"))),
    ("leading_and_trailing_blanks", _text("  " + _row("ID=a"), "\t" + _row("ID=b") + "\t\t", _row("ID=c") + "  ")),
    ("blank_lines", _text("", _row("ID=a"), "   ", "\t", _row("ID=b"), "")),
    ("comments", _text("# a comment", "#!gff-spec-version 1.21", "#\tx\ty", _row("ID=a"), "#")),
    ("ten_columns", _text(_row("ID=a") + "\textra")),
    # c. annotation lines and directives
    ("annotation_line", _text(_row("ID=a;Note=x", start=".", end="."))),
    ("annotation_line_empty_positions", _text(_row("Note=x", start="", end=""))),
    ("annotation_line_one_position", _text(_row("Note=x", start="5", end="."), _row("ID=b", end="50"))),
    ("annotation_lines_extend", _text(
        _row("Note=x;species=s1", start=".", end="."), _row("Note=y", source="src", start=".", end="."),
        "##species s2", _row("ID=a"))),
    ("annotation_line_eight_columns", _text(_row(None, source="src", start=".", end="."))),
    ("annotation_then_directive_record", _text(
        _row("Note=x", seqid="r2", start=".", end="."), "##sequence-region r2 1 500", _row("ID=a"))),
    ("sequence_region_three_values", _text("##sequence-region r1 1 1000", _row("ID=a"))),
    ("sequence_region_two_values", _text("##sequence-region 5 1000", _row("ID=a"))),
    ("sequence_region_one_two_char_value", _text("##sequence-region 12", _row("ID=a"))),
    ("sequence_region_four_values", _text("##sequence-region r1 1 10 20", _row("ID=a"))),
    ("sequence_region_one_long_value", _text("##sequence-region chr1", _row("ID=a"))),
    ("refused_sequence_region_one_two_letter_value", _text("##sequence-region r1", _row("ID=a"))),
    ("species_directive", _text("##species https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=9606",
                                _row("ID=a"))),
    ("unknown_directives", _text("##foo bar baz", "##foo", "##", "##bar  x", _row("ID=a"))),
    ("repeated_directive", _text("##species a", "##species b", _row("ID=a"), "##species c")),
    ("directives_several_records", _text(
        "##sequence-region r1 1 100", "##sequence-region r2 1 200", "##species s",
        _row("ID=a"), _row("ID=b", seqid="r2"), _row("ID=c", seqid="r3"))),
    ("gff_version_only_directives", _text("##gff-version 3.1.26", _row("ID=a"))),
    # d. attribute values
    ("escapes", _text(_row("ID=a;Note=x%3By%2Cz%3Dw%25v%09u;Name=%3B"))),
    ("escape_in_id_and_parent", _text(_row("ID=a%2Cb"), _row("ID=c;Parent=a%2Cb", kind="mRNA"))),
    ("key_without_value", _text(_row("ID=a;flag"))),
    ("key_with_empty_value", _text(_row("ID=a;Note="))),
    ("key_with_empty_value_then_semicolon", _text(_row("ID=a;Note=;Name=x"))),
    ("comma_list", _text(_row("ID=a;Dbxref=x:1,y:2"))),
    ("comma_list_with_empty_items", _text(_row("ID=a;Dbxref=x,,y,;Alias=,"))),
    ("quoted_value_with_commas", _text(_row('ID=a;Note="a,b,c"'))),
    ("quoted_value_empty", _text(_row('ID=a;Note=""'))),
    ("trailing_semicolon", _text(_row("ID=a;Note=x;"))),
    ("double_semicolon", _text(_row("ID=a;;Note=x"))),
    ("semicolon_space_separators", _text(_row("ID=a; Note=x; Name=y"))),
    ("space_semicolon_space_separators", _text(_row("ID=a ; Note=x ; Name=y"))),
    ("mixed_separators_repaired", _text(_row("ID=a ; Note=x;Name=y; Alias=z"))),
    ("space_semicolon_repaired", _text(_row("ID=a ;Note=x"))),
    ("mixed_separators_gtf_not_repaired", _text(_row('gene_id "g" ; note "x";name y', kind="exon"))),
    ("repeated_key", _text(_row("ID=a;Note=x;Note=y,z"))),
    ("repeated_id", _text(_row("ID=a;ID=b"))),
    ("empty_id_list", _text(_row("ID=,;Note=x"))),
    ("empty_parent_list", _text(_row("ID=g"), _row("ID=a;Parent=,", kind="mRNA"))),
    ("quoted_piece_with_semicolon", _text(_row('ID=a;Note="x;y"'))),
    ("piece_ending_in_quote_dropped", _text(_row('ID=a;b"'))),
    ("piece_ending_in_quote_after_value", _text(_row('ID=a;Note=x;y"'))),
    ("is_circular_kept", _text(_row("ID=a;Is_circular=true", kind="region"))),
    ("value_with_spaces", _text(_row("ID=a;Note=a b  c"))),
    ("key_with_space", _text(_row("ID=a;my key=v"))),
    ("first_piece_without_word_key", _text(_row("-x=1;ID=a"))),
    # e. refusals
    ("refused_unescaped_equals", _text(_row("ID=a;Note=x=y"))),
    ("refused_empty_attributes_column", _text(_row("") + "\textra")),
    ("refused_seven_columns", _text("r1\t.\tgene\t1\t100\t.\t+")),
    ("refused_non_integer_start", _text(_row("ID=a", start="1.5"))),
    ("refused_non_integer_end", _text(_row("ID=a", end="x"))),
    ("dot_seqid_next_to_named", _text(_row("ID=a", seqid="."), _row("ID=b"))),
    ("dot_seqids_only", _text(_row("ID=a", seqid="."), _row("ID=b", seqid="."))),
    # f. FASTA and records
    ("fasta_matched", _text(_row("ID=a"), "##FASTA", ">r1 desc", "ACGT", "ACGT")),
    ("fasta_unmatched_added", _text(_row("ID=a"), "##FASTA", ">r1", "ACGT", ">r0 other", "GG")),
    ("fasta_ncbi_id_matched", _text(_row("ID=a", seqid="NC_1.1"), "##FASTA", ">gi|123|ref|NC_1.1|", "ACGT")),
    ("fasta_ncbi_feature_id_matched", _text(_row("ID=a", seqid="gi|123|ref|NC_1.1|"), "##FASTA", ">NC_1.1", "AC")),
    ("ncbi_record_id_then_other_seqids", _text(
        _row("ID=a", seqid="gi|1|ref|NC_1.1|"), _row("ID=b", seqid="NC_2.1"), _row("ID=c", seqid="NC_1.1"),
        _row("ID=d", seqid="|x"), _row("ID=e", seqid="x"))),
    ("fasta_leading_space", _text(_row("ID=a"), " ##FASTA", ">r1", "ACGT", _row("ID=b ; Note=x", seqid="r2"))),
    ("feature_lines_after_fasta", _text(_row("ID=a"), "##FASTA", ">r1", "ACGT", _row("ID=b", seqid="r2"))),
    ("fasta_without_features", _text("##FASTA", ">r1", "ACGT")),
    ("fasta_with_lowercase_directive", _text(_row("ID=a"), "##fasta", ">r1", "ACGT")),
    ("crlf_line_ends", _text(_row("ID=a"), _row("ID=b;Parent=a", kind="mRNA"), "##FASTA", ">r1", "AC")
     .replace("\n", "\r\n")),
    ("lone_cr_ends_a_repaired_row", _text(_row("ID=a ; Note=x") + "\r" + _row("ID=b ; Note=y"))),
    ("lone_cr_at_end", _text(_row("ID=a") + "\r", _row("ID=b"))),
    ("no_feature_lines", _text("# nothing")),
    ("header_only", "##gff-version 3\n"),
    ("records_sorted_by_id", _text(_row("ID=a", seqid="r2"), _row("ID=b", seqid="b"), _row("ID=c", seqid="A"),
                                   _row("ID=d", seqid="a10"), _row("ID=e", seqid="a9"))),
]


@pytest.mark.parametrize("text", [text for _, text in LINE_CASES], ids=[case for case, _ in LINE_CASES])
def test_line_rules_equal_the_oracle(tmp_path: Path, text: str) -> None:
    _assert_equal_reads(_raw_gff3(tmp_path, text))


def _shared_annotations(records: list[SeqRecord]) -> list[tuple[str, int, int]]:
    """(key, i, j) for each annotation list that records i < j hold as one object."""

    return [
        (key, i, j)
        for i, first in enumerate(records)
        for j, second in enumerate(records)
        for key, value in first.annotations.items()
        if i < j and isinstance(value, list) and second.annotations.get(key) is value
    ]


def test_directive_lists_are_shared_alike(tmp_path: Path) -> None:
    path = _raw_gff3(tmp_path, _text(
        "##sequence-region r1 1 100", "##species s", _row("Note=x", seqid="r2", start=".", end="."),
        _row("ID=a"), _row("ID=b", seqid="r2"), _row("ID=c", seqid="r3")))
    expected = oracle_gff3_records(path)
    actual = [record.record for record in read_gff3_text(path, read_gff3_records)]
    shared = _shared_annotations(expected)
    assert shared and _shared_annotations(actual) == shared


def test_position_beyond_int64_goes_to_rare(tmp_path: Path) -> None:
    path = _raw_gff3(tmp_path, _text(_row("ID=b", start="10", end="20"), _row("ID=a", end=str(2**64))))
    (expected,) = oracle_gff3_records(path)
    (actual,) = read_gff3_text(path, read_gff3_records)
    # len() and repr() refuse a length beyond int64; the undefined sequence's own length is compared.
    assert getattr(actual.record.seq._data, "_length") == getattr(expected.seq._data, "_length") == 2**64
    _assert_tree(expected.features, actual.record.features, _Sharing(), "r1")
    assert list(actual.table.rare) == [1] and _table_rows(actual.table) == _oracle_rows(expected)[:1]
    assert str(actual.table.rare[1]) == str(expected.features[1].location)


# --- REPAIRED: files the oracle refuses whole that the port loads (OV-4785, OV-4098) --------------------------------
# Each test states that the oracle refuses the file with dev's error, then pins what the port reads from it.

_Tree = tuple[str, str, list[tuple[int, int, int | None]], dict[str, list[str]], list["_Tree"]]


def _tree(feature: SeqFeature) -> _Tree:
    """A feature as (type, id, parts, qualifiers, children)."""

    parts = [(int(part.start), int(part.end), part.strand) for part in feature.location.parts]
    return (str(feature.type), str(feature.id), parts, dict(feature.qualifiers),
            [_tree(child) for child in feature.sub_features])


def _flat_rows(trees: list[_Tree]) -> list[tuple[str, int, list[tuple[int, int, int | None]]]]:
    """The table rows of trees: one row per feature in preorder."""

    rows = []
    for kind, _, parts, _, children in trees:
        rows.append((kind, int(len(parts) > 1), parts))
        rows.extend(_flat_rows(children))
    return rows


def _assert_oracle_refuses(path: Path, error: type[Exception], message: str) -> None:
    with pytest.raises(error, match=re.escape(message)):
        oracle_gff3_records(path)


def test_dot_attribute_column_reads_as_no_attributes(tmp_path: Path) -> None:
    # "." in column 9 is an empty column (GFF3 specification): the row reads as an 8-column row does.
    rows = [_row(".", source="src"), _row(".", kind="exon", start="20", end="30", strand="-", phase="0"),
            _row("ID=g", start="40", end="90"), _row(".", source=".", start=".", end=".")]
    path = _raw_gff3(tmp_path, _text(*rows))
    _assert_oracle_refuses(path, ValueError, "not enough values to unpack (expected 2, got 0)")
    (record,) = read_gff3_text(path, read_gff3_records)
    assert [_tree(feature) for feature in record.record.features] == [
        ("gene", "", [(0, 100, 1)], {"source": ["src"]}, []),
        ("exon", "", [(19, 30, -1)], {"phase": ["0"]}, []),
        ("gene", "g", [(39, 90, 1)], {"ID": ["g"]}, []),
    ]
    (tmp_path / "eight").mkdir()
    eight_columns = _raw_gff3(tmp_path / "eight", _text(*(row.removesuffix("\t.") for row in rows)))
    (expected,) = oracle_gff3_records(eight_columns)
    _assert_record(expected, record, _Sharing())


# The rows of one gene that share its ID (a trans-spliced gene, as NCBI writes one) and a child outside each of them.
_SPLIT_GENE = """
    ##sequence-region r1 1 2000
    r1 . gene 1601 1700 . + . ID=g;part=1
    r1 . gene 201 300 . - . ID=g;part=2
    r1 . mRNA {mrna} . ? . ID=m;Parent=g
    r1 . exon 1601 1700 . + . ID=e1;Parent=m
    r1 . exon 201 300 . - . ID=e2;Parent=m
    r1 . CDS 1601 1700 . + 0 ID=c;Parent=m
    r1 . CDS 201 300 . - 2 ID=c;Parent=m
    r1 . exon 201 250 . - . ID=x;Parent=g
"""


@pytest.mark.parametrize(("mrna", "part"), [
    ("201 1700", (200, 1700, None)),  # the span of both rows, as chloroplast rps12 is written
    ("1601 2300", (1600, 2300, None)),  # across the origin of the 2000 bp record, as mitochondrial nad2 is written
], ids=["child_spans_the_rows", "child_crosses_the_origin"])
def test_child_outside_each_row_of_its_parent_id_goes_to_the_feature_of_those_rows(
        tmp_path: Path, mrna: str, part: tuple[int, int, None]) -> None:
    path = _gff3(tmp_path, _SPLIT_GENE.format(mrna=mrna))
    first, last = (int(value) for value in mrna.split())
    _assert_oracle_refuses(path, ValueError, (
        f"Did not find remapped ID location: g, [[1600, 1700], [200, 300]], [{first - 1}, {last}]"))
    (record,) = read_gff3_text(path, read_gff3_records)
    cds = ("CDS", "c", [(1600, 1700, 1), (200, 300, -1)], {"ID": ["c"], "Parent": ["m"], "phase": ["0", "2"]}, [])
    mrna_tree = ("mRNA", "m", [part], {"ID": ["m"], "Parent": ["g"]}, [
        ("exon", "e1", [(1600, 1700, 1)], {"ID": ["e1"], "Parent": ["m"]}, []),
        ("exon", "e2", [(200, 300, -1)], {"ID": ["e2"], "Parent": ["m"]}, []),
        cds,
    ])
    # x lies in the second row: BCBio's remap names its parent g_2, as dev reads a file whose children all fit.
    gene = ("gene", "g", [(1600, 1700, 1), (200, 300, -1)], {"ID": ["g"], "part": ["1", "2"]}, [
        mrna_tree, ("exon", "x", [(200, 250, -1)], {"ID": ["x"], "Parent": ["g_2"]}, []),
    ])
    trees = [_tree(feature) for feature in record.record.features]
    assert trees == [gene]
    assert _table_rows(record.table) == _flat_rows(trees)


def test_child_outside_two_rows_of_its_parent_id_of_different_types_goes_to_the_first(tmp_path: Path) -> None:
    path = _gff3(tmp_path, """
        r1 . gene 1 100 . + . ID=g
        r1 . region 200 300 . + . ID=g
        r1 . mRNA 150 160 . + . ID=m;Parent=g
    """)
    _assert_oracle_refuses(path, ValueError, "Did not find remapped ID location: g, [[0, 100], [199, 300]], [149, 160]")
    (record,) = read_gff3_text(path, read_gff3_records)
    # rows of two types are two features (BCBio's remap names the second g_2); the mRNA is the first one's
    trees = [_tree(feature) for feature in record.record.features]
    assert trees == [("gene", "g", [(0, 100, 1)], {"ID": ["g"]}, [
        ("mRNA", "m", [(149, 160, 1)], {"ID": ["m"], "Parent": ["g"]}, [])]),
                     ("region", "g_2", [(199, 300, 1)], {"ID": ["g"]}, [])]
    assert _table_rows(record.table) == _flat_rows(trees)


_CYCLES = {
    # a is b's parent and b is a's, under g: b stays under a, and a under g
    "two_rows_name_each_other": ("""
        r1 . gene 1 100 . + . ID=g
        r1 . mRNA 10 90 . + . ID=a;Parent=g,b
        r1 . mRNA 10 90 . + . ID=b;Parent=a
    """, [("gene", "g", [(0, 100, 1)], {"ID": ["g"]}, [
        ("mRNA", "a", [(9, 90, 1)], {"ID": ["a"], "Parent": ["g", "b"]}, [
            ("mRNA", "b", [(9, 90, 1)], {"ID": ["b"], "Parent": ["a"]}, [])])])]),
    # the same under an inferred parent
    "under_an_inferred_parent": ("""
        r1 . mRNA 10 90 . + . ID=n;Parent=gone
        r1 . mRNA 20 80 . + . ID=a;Parent=gone,b
        r1 . CDS 31 40 . + 0 ID=b;Parent=a
    """, [("inferred_parent", "gone", [(9, 90, 1)], {"ID": ["gone"]}, [
        ("mRNA", "n", [(9, 90, 1)], {"ID": ["n"], "Parent": ["gone"]}, []),
        ("mRNA", "a", [(19, 80, 1)], {"ID": ["a"], "Parent": ["gone", "b"]}, [
            ("CDS", "b", [(30, 40, 1)], {"ID": ["b"], "Parent": ["a"], "phase": ["0"]}, [])])])]),
    # the exon shares its ID with the gene above it: the rows that name c are the gene's, not the exon's again
    "row_shares_an_id_above_it": ("""
        r1 . gene 1 100 . + . ID=c
        r1 . CDS 31 40 . + 0 ID=m;Parent=c
        r1 . exon 21 50 . + . ID=c;Parent=m
    """, [("gene", "c", [(0, 100, 1)], {"ID": ["c"]}, [
        ("CDS", "m", [(30, 40, 1)], {"ID": ["m"], "Parent": ["c"], "phase": ["0"]}, [
            ("exon", "c", [(20, 50, 1)], {"ID": ["c"], "Parent": ["m"]}, [])])])]),
}


@pytest.mark.parametrize("case", list(_CYCLES))
def test_cycle_of_parent_values_is_cut_where_it_meets_a_row_above(tmp_path: Path, case: str) -> None:
    # OV-4869: the oracle nests the rows of a Parent cycle without end (RecursionError); the port places each row once,
    # under the parents that do not close the cycle.
    text, expected = _CYCLES[case]
    path = _gff3(tmp_path, text)
    with pytest.raises(RecursionError):
        oracle_gff3_records(path)
    (record,) = read_gff3_text(path, read_gff3_records)
    trees = [_tree(feature) for feature in record.record.features]
    assert trees == expected
    assert _table_rows(record.table) == _flat_rows(trees)


def _past_end(row: str) -> bool:
    columns = row.split("\t")
    return int(columns[3]) - 1 > int(columns[4])


_FLAT_BAD = _row("Note=flat", kind="region", start="50", end="5")
_CHILD_BAD = _row("Parent=p", kind="exon", start="60", end="6")
_PARENT_BAD = _row("ID=q", kind="gene", start="70", end="7")
# A mitochondrial mRNA written from its first exon's start plus the record length to its last exon's end.
_TAIR_MRNA = [_row("ID=g", end="400"), _row("ID=m;Parent=g", kind="mRNA", start="2050", end="300", strand="?"),
              _row("ID=e1;Parent=m", kind="exon", start="50", end="60", strand="-"),
              _row("ID=e2;Parent=m", kind="exon", start="200", end="300"),
              _row("ID=c;Parent=m", kind="CDS", start="50", end="60", strand="-", phase="0"),
              _row("ID=c;Parent=m", kind="CDS", start="200", end="300", phase="1")]


@pytest.mark.parametrize("rows", [
    [_row("ID=g"), _FLAT_BAD],
    [_row("ID=p"), _CHILD_BAD],
    [_row("ID=g", start="200", end="300"), _PARENT_BAD],
    [_row("ID=p"), _PARENT_BAD, _CHILD_BAD, _FLAT_BAD],
    [_row("ID=p"), _PARENT_BAD, _CHILD_BAD],
    [_row("ID=g"), _row("Parent=missing", kind="exon", start="60", end="6")],
    [_row("ID=p", start="70", end="69"), _row("Parent=p", kind="exon", start="70", end="69")],  # empty spans load
    _TAIR_MRNA,
    [_row("ID=g"), _row("ID=q", seqid="r2", kind="gene", start="70", end="7"),
     _row("ID=w", seqid="r2", kind="exon", start="80", end="8")],
], ids=["flat", "child", "parent", "flat_child_parent", "child_parent", "orphan", "empty_spans_kept", "tair_mrna",
        "every_row_of_a_sequence"])
def test_row_whose_start_is_past_its_end_is_left_out_and_kept_on_its_record(
        tmp_path: Path, caplog: pytest.LogCaptureFixture, rows: list[str]) -> None:
    # The port reads the file as the oracle reads it without those rows; their children are children of a missing
    # parent (one is a top-level feature, several get an inferred parent). Each record keeps its rows left out, in
    # file order, for the input summary to name; a sequence whose rows are all left out is a record without features.
    # The reader logs nothing: the input summary is the one report of them, on every surface.
    left_out = [row for row in rows if _past_end(row)]
    path = _raw_gff3(tmp_path, _text(*rows))
    if left_out:
        _assert_oracle_refuses(path, ValueError, "must be greater than or equal to start location")
    (tmp_path / "kept").mkdir()
    kept = _raw_gff3(tmp_path / "kept", _text(*(row for row in rows if not _past_end(row))))
    expected = {str(record.id): record for record in oracle_gff3_records(kept)}
    with caplog.at_level("DEBUG", logger="gbdraw.io.gff3_records"):
        actual = read_gff3_text(path, read_gff3_records)
    assert not [record for record in caplog.records if record.levelno >= 30]
    seqids = sorted({*expected, *(row.split("\t")[0] for row in left_out)})
    assert [str(read.record.id) for read in actual] == seqids
    sharing = _Sharing()
    for read in actual:
        record_id = str(read.record.id)
        rows_left_out = read.record.annotations.pop(GFF3_ROWS_LEFT_OUT_ANNOTATION, ())
        assert rows_left_out == tuple(
            Gff3RowLeftOut(kind, start, end, found.group(1) if (found := re.match(r"ID=(\w+)", attributes)) else None)
            for seqid, _, kind, start, end, *_, attributes in (row.split("\t") for row in left_out)
            if seqid == record_id
        )
        if record_id in expected:
            _assert_record(expected[record_id], read, sharing)
        else:
            assert (read.record.features, len(read.record.seq), len(read.table)) == ([], 1, 0)


def test_tair_mrna_children_keep_their_parts_under_an_inferred_parent(tmp_path: Path) -> None:
    (record,) = read_gff3_text(_raw_gff3(tmp_path, _text(*_TAIR_MRNA)), read_gff3_records)
    assert [(kind, parts, [child[0] for child in children])
            for kind, _, parts, _, children in map(_tree, record.record.features)] == [
        ("gene", [(0, 400, 1)], []),
        ("inferred_parent", [(49, 300, None)], ["exon", "exon", "CDS"]),
    ]


def test_gff3_and_fasta_pair_with_each_repaired_kind_loads(tmp_path: Path) -> None:
    # dev raises ParseError on this pair at its first refused row.
    gff = _gff3(tmp_path, _SPLIT_GENE.format(mrna="1601 2300") + "r1 . gene 1801 1900 . + . .\n"
                + "r1 . mRNA 2050 300 . ? . ID=n;Parent=g\n")
    fasta = tmp_path / "case.fasta"
    fasta.write_text(">r1\n" + "ACGT" * 500 + "\n", encoding="utf-8")
    (record,) = parse_gff_fasta(str(gff), str(fasta))
    assert len(record.seq) == 2000
    assert [(str(feature.type), str(feature.location)) for feature in record.features] == [
        ("gene", "[1800:1900](+)"), ("gene", "join{[1600:1700](+), [200:300](-)}")]


# --- REPAIRED: readings the oracle gets wrong (OV-4793, OV-4791, OV-4794, OV-4866) ---------------------------------
# BCBio resolves ID and Parent over the whole file and places a row once per Parent value; gbdraw's dev join joined a
# shared member once per parent. Each test states that the oracle reads the file otherwise, then pins what the port
# reads from it.


def _trees_by_record(records: list[SeqRecord]) -> dict[str, list[_Tree]]:
    return {str(record.id): [_tree(feature) for feature in record.features] for record in records}


def _assert_repaired(path: Path, expected: dict[str, list[_Tree]]) -> list[Gff3Record]:
    """The port reads ``expected`` from ``path`` (trees and table rows); the oracle reads something else."""

    assert _trees_by_record(oracle_gff3_records(path)) != expected
    reads = read_gff3_text(path, read_gff3_records)
    assert _trees_by_record([read.record for read in reads]) == expected
    for read in reads:
        assert _table_rows(read.table) == _flat_rows(expected[str(read.record.id)])
    return reads


def _gene_prediction(seqid: str, start: int, end: int) -> list[str]:
    """One gene of a per-contig prediction: gene g1 > mRNA g1.t1 > CDS, numbered from 1 on each sequence."""

    span = {"seqid": seqid, "start": str(start), "end": str(end)}
    return [_row("ID=g1;Name=dnaA", **span), _row("ID=g1.t1;Parent=g1", kind="mRNA", **span),
            _row("Parent=g1.t1;product=replication initiator", kind="CDS", phase="0", **span)]


def _gene_prediction_tree(start: int, end: int) -> _Tree:
    part = [(start - 1, end, 1)]
    cds = ("CDS", "", part, {"Parent": ["g1.t1"], "product": ["replication initiator"], "phase": ["0"]}, [])
    mrna = ("mRNA", "g1.t1", part, {"ID": ["g1.t1"], "Parent": ["g1"]}, [cds])
    return ("gene", "g1", part, {"ID": ["g1"], "Name": ["dnaA"]}, [mrna])


@pytest.mark.parametrize(("c_span", "d_span"), [((1, 50), (1, 50)), ((1, 50), (60, 100)), ((1, 100), (20, 40))],
                         ids=["same_spans", "different_spans", "second_inside_first"])
def test_ids_repeated_on_two_sequences_resolve_within_each_sequence(
        tmp_path: Path, c_span: tuple[int, int], d_span: tuple[int, int]) -> None:
    # OV-4793: concatenated per-contig gene predictions repeat their IDs; each sequence keeps its own gene, mRNA, CDS.
    path = _raw_gff3(tmp_path, _text(*_gene_prediction("c", *c_span), *_gene_prediction("d", *d_span)))
    _assert_repaired(path, {"c": [_gene_prediction_tree(*c_span)], "d": [_gene_prediction_tree(*d_span)]})


def test_dot_seqid_child_of_an_id_on_two_sequences_goes_under_the_row_that_holds_it(tmp_path: Path) -> None:
    # "." in column 1 names no sequence: the row is under the row of its Parent ID whose span holds it, r2's here, as
    # in the oracle, which names that row g_2 (it numbers the rows of an ID over the whole file; OV-4793).
    path = _gff3(tmp_path, """
        r1 . gene 10 100 . + . ID=g
        r2 . gene 200 400 . + . ID=g
        . . CDS 210 260 . + 0 Parent=g
    """)
    cds = ("CDS", "", [(209, 260, 1)], {"Parent": ["g"], "phase": ["0"]}, [])
    _assert_repaired(path, {"r1": [("gene", "g", [(9, 100, 1)], {"ID": ["g"]}, [])],
                            "r2": [("gene", "g", [(199, 400, 1)], {"ID": ["g"]}, [cds])]})


def test_gff3_and_fasta_pair_with_ids_repeated_on_two_sequences_draws_each_sequence_s_own_features(
        tmp_path: Path) -> None:
    gff = _raw_gff3(tmp_path, _text(*_gene_prediction("c", 1, 50), *_gene_prediction("d", 60, 100)))
    fasta = tmp_path / "case.fasta"
    fasta.write_text(">c\n" + "ACGT" * 30 + "\n>d\n" + "ACGT" * 30 + "\n", encoding="utf-8")
    records = parse_gff_fasta(str(gff), str(fasta))
    assert [(record.id, [_tree(feature) for feature in record.features]) for record in records] == [
        ("c", [_gene_prediction_tree(1, 50)]), ("d", [_gene_prediction_tree(60, 100)])]


_ORPHANS_ON_TWO_SEQUENCES = {
    # the probe of OV-4791: one exon of a missing parent p on each sequence
    "one_on_each": (_text(_row("Parent=p", seqid="c", kind="exon", end="5"),
                          _row("Parent=p", seqid="d", kind="exon", end="5"),
                          _row("ID=g", seqid="c", start="7", end="9")), {
        "c": [("gene", "g", [(6, 9, 1)], {"ID": ["g"]}, []), ("exon", "", [(0, 5, 1)], {"Parent": ["p"]}, [])],
        "d": [("exon", "", [(0, 5, 1)], {"Parent": ["p"]}, [])],
    }),
    "two_on_one": (_text(_row("ID=e1;Parent=p", seqid="c", kind="exon", start="10", end="40"),
                         _row("ID=e2;Parent=p", seqid="d", kind="exon", start="60", end="90"),
                         _row("ID=e3;Parent=p", seqid="c", kind="exon", start="50", end="80")), {
        "c": [("inferred_parent", "p", [(9, 80, 1)], {"ID": ["p"]}, [
            ("exon", "e1", [(9, 40, 1)], {"ID": ["e1"], "Parent": ["p"]}, []),
            ("exon", "e3", [(49, 80, 1)], {"ID": ["e3"], "Parent": ["p"]}, []),
        ])],
        "d": [("exon", "e2", [(59, 90, 1)], {"ID": ["e2"], "Parent": ["p"]}, [])],
    }),
    # t1 is on c, an orphan alone (BCBio's rule: it stays top-level without its children), and so is c's CDS that
    # names it; d's CDS names a t1 that d does not have (OV-4867): it stays top-level on d
    "parent_on_one_sequence": (_text(_row("ID=t1;Parent=gone", seqid="c", kind="mRNA", end="50"),
                                     _row("Parent=t1", seqid="c", kind="CDS", start="10", end="20", phase="0"),
                                     _row("Parent=t1", seqid="d", kind="CDS", start="30", end="40", phase="0")), {
        "c": [("mRNA", "t1", [(0, 50, 1)], {"ID": ["t1"], "Parent": ["gone"]}, []),
              ("CDS", "", [(9, 20, 1)], {"Parent": ["t1"], "phase": ["0"]}, [])],
        "d": [("CDS", "", [(29, 40, 1)], {"Parent": ["t1"], "phase": ["0"]}, [])],
    }),
}


@pytest.mark.parametrize("case", ["one_on_each", "two_on_one"])
def test_children_of_one_missing_parent_stay_on_their_own_sequences(tmp_path: Path, case: str) -> None:
    # OV-4791: the missing parent is inferred per sequence (one child stays top-level, several get the parent).
    text, expected = _ORPHANS_ON_TWO_SEQUENCES[case]
    _assert_repaired(_raw_gff3(tmp_path, text), expected)


_READ_IN_SUBPROCESS = """
import sys
from gbdraw.io.gff3_records import read_gff3_records
from gbdraw.io.record_sequences import read_gff3_text
from tests.test_gff3_feature_table_oracle import _trees_by_record
for path in sys.argv[1:]:
    print(repr(_trees_by_record([read.record for read in read_gff3_text(path, read_gff3_records)])))
"""


def test_children_of_one_parent_on_two_sequences_read_alike_under_every_hash_seed(tmp_path: Path) -> None:
    # OV-4791: dev chose the sequence of an inferred parent by string hash (PYTHONHASHSEED decided the figure).
    paths = []
    for case, (text, _) in _ORPHANS_ON_TWO_SEQUENCES.items():
        (tmp_path / case).mkdir()
        paths.append(str(_raw_gff3(tmp_path / case, text)))
    expected = "".join(f"{_ORPHANS_ON_TWO_SEQUENCES[case][1]!r}\n" for case in _ORPHANS_ON_TWO_SEQUENCES)
    for seed in ("1", "2", "3", "4"):
        env = {**os.environ, "PYTHONHASHSEED": seed, "PYTHONPATH": str(ROOT)}
        read = subprocess.run([sys.executable, "-c", _READ_IN_SUBPROCESS, *paths], env=env, cwd=ROOT,
                              capture_output=True, text=True, timeout=300, check=True)
        assert read.stdout == expected, f"PYTHONHASHSEED={seed}"


def _cds_group(parts: list[tuple[int, int, int | None]], parents: list[str], phases: list[str]) -> _Tree:
    return ("CDS", "c", parts, {"ID": ["c"], "Parent": parents, "phase": phases}, [])


def _gene(gene_id: str, children: list[_Tree]) -> _Tree:
    return ("gene", gene_id, [(0, 100, 1)], {"ID": [gene_id]}, children)


_MRNA_M = ("mRNA", "m", [(9, 90, 1)], {"ID": ["m"], "Parent": ["g"]}, [])
_PARENT_ON_ANOTHER_SEQUENCE = {
    "orphan_parent_id_on_another_record": ("""
        r2 . gene 1 100 . + . ID=g
        r1 . mRNA 10 90 . + . ID=m;Parent=g
    """, {"r1": [_MRNA_M], "r2": [("gene", "g", [(0, 100, 1)], {"ID": ["g"]}, [])]}),
    # b is on r2 only: the mRNA is a's alone
    "shared_child_two_records": ("""
        r1 . gene 1 100 . + . ID=a
        r2 . gene 1 100 . + . ID=b
        r1 . mRNA 10 90 . + . ID=m;Parent=a,b
    """, {"r1": [("gene", "a", [(0, 100, 1)], {"ID": ["a"]}, [
        ("mRNA", "m", [(9, 90, 1)], {"ID": ["m"], "Parent": ["a", "b"]}, [])])],
          "r2": [("gene", "b", [(0, 100, 1)], {"ID": ["b"]}, [])]}),
    # per-contig predictions concatenated, where ctgD lost its gene and mRNA rows: its CDS stays on ctgD
    "prediction_that_lost_its_parents": ("""
        ctgC . gene 100 900 . + . ID=g1
        ctgC . mRNA 100 900 . + . ID=g1.t1;Parent=g1
        ctgC . CDS 100 900 . + 0 Parent=g1.t1;product=kinase
        ctgD . CDS 1500 2400 . - 0 Parent=g1.t1;product=transporter
        ctgD . CDS 200 800 . + 0 ID=z
    """, {"ctgC": [("gene", "g1", [(99, 900, 1)], {"ID": ["g1"]}, [
        ("mRNA", "g1.t1", [(99, 900, 1)], {"ID": ["g1.t1"], "Parent": ["g1"]}, [
            ("CDS", "", [(99, 900, 1)], {"Parent": ["g1.t1"], "product": ["kinase"], "phase": ["0"]}, [])])])],
          "ctgD": [("CDS", "z", [(199, 800, 1)], {"ID": ["z"], "phase": ["0"]}, []),
                   ("CDS", "", [(1499, 2400, -1)], {"Parent": ["g1.t1"], "product": ["transporter"], "phase": ["0"]},
                    [])]}),
    # t is on r2 (an orphan alone: top-level without its children); r1's CDS, first in the file, names t too: each
    # CDS stays on its own sequence
    "child_of_another_sequence_first": ("""
        r1 . CDS 10 20 . + 0 Parent=t
        r2 . mRNA 1 100 . + . ID=t;Parent=gone
        r2 . CDS 30 40 . + 0 Parent=t
    """, {"r1": [("CDS", "", [(9, 20, 1)], {"Parent": ["t"], "phase": ["0"]}, [])],
          "r2": [("mRNA", "t", [(0, 100, 1)], {"ID": ["t"], "Parent": ["gone"]}, []),
                 ("CDS", "", [(29, 40, 1)], {"Parent": ["t"], "phase": ["0"]}, [])]}),
    # two piped names that share only the tag "ref", not their accession, are two sequences
    "piped_names_that_share_only_a_tag": ("""
        gi|1|ref|A| . gene 1 100 . + . ID=g
        gi|2|ref|B| . mRNA 10 90 . + . ID=m;Parent=g
    """, {"gi|1|ref|A|": [_gene("g", [])], "gi|2|ref|B|": [_MRNA_M]}),
    # r2's m names b, which r2 does not have: r2's m and its CDS stay on r2, and r1's m joins only r1's CDS rows,
    # in order (dev joined r2's part into it, and joined m's two rows twice)
    "group_member_on_another_sequence": ("""
        r1 . gene 1 100 . + . ID=a
        r1 . gene 1 100 . + . ID=b
        r1 . mRNA 1 100 . + . ID=m;Parent=a,b
        r2 . mRNA 1 100 . + . ID=m;Parent=b
        r1 . CDS 10 20 . + 0 ID=c;Parent=m
        r1 . CDS 50 60 . + 0 ID=c;Parent=m
        r2 . CDS 30 40 . + 0 ID=c;Parent=m
    """, {"r1": [_gene(gene_id, [("mRNA", "m", [(0, 100, 1)], {"ID": ["m"], "Parent": ["a", "b"]}, [
        ("CDS", "c", [(9, 20, 1), (49, 60, 1)], {"ID": ["c"], "Parent": ["m"], "phase": ["0", "0"]}, [])])])
        for gene_id in ("a", "b")],
          "r2": [("mRNA", "m", [(0, 100, 1)], {"ID": ["m"], "Parent": ["b"]}, []),
                 ("CDS", "c", [(29, 40, 1)], {"ID": ["c"], "Parent": ["m"], "phase": ["0"]}, [])]}),
}


@pytest.mark.parametrize("case", list(_PARENT_ON_ANOTHER_SEQUENCE))
def test_parent_is_found_on_the_child_s_own_sequence(tmp_path: Path, case: str) -> None:
    # OV-4867: a GFF3 Parent shares its child's sequence (column 1); dev took a feature of that ID on another sequence
    # and drew the child there. An ID that only another sequence has is a missing parent on the child's own.
    text, expected = _PARENT_ON_ANOTHER_SEQUENCE[case]
    reads = _assert_repaired(_gff3(tmp_path, text), expected)
    # The records keep BCBio's annotations: the rows whose Parent is on another record go beside the record
    # (``Gff3Record.parents_elsewhere``), for the FASTA merge, not into it, so a file dev reads reads as on dev.
    assert [key for read in reads for key in read.record.annotations if key.startswith("gbdraw_")] == []
    if case == "orphan_parent_id_on_another_record":
        assert {str(read.record.id): [row.row.row_id for row in read.parents_elsewhere] for read in reads} == {
            "r1": ["m"], "r2": []}


_LONG = "gi|9626243|ref|NC_001416.1|"
_SHORT = "ref|NC_001416.1|"
_TWO_SPELLINGS = {
    "parents_on_the_long_name": f"""
        {_LONG} . gene 191 736 . + . ID=g
        {_LONG} . mRNA 191 736 . + . ID=m;Parent=g
        NC_001416.1 . CDS 191 300 . + 0 ID=c;Parent=m
        NC_001416.1 . CDS 401 736 . + 0 ID=c;Parent=m
    """,
    "parents_on_the_accession": f"""
        NC_001416.1 . gene 191 736 . + . ID=g
        NC_001416.1 . mRNA 191 736 . + . ID=m;Parent=g
        {_LONG} . CDS 191 300 . + 0 ID=c;Parent=m
        {_LONG} . CDS 401 736 . + 0 ID=c;Parent=m
    """,
    "child_rows_on_both_names": f"""
        {_LONG} . mRNA 191 736 . + . ID=m
        NC_001416.1 . CDS 191 300 . + 0 ID=c;Parent=m
        NC_001416.1 . CDS 401 736 . + 0 ID=c;Parent=m
        {_LONG} . CDS 800 900 . + 0 ID=c;Parent=m
    """,
    "missing_parent_named_on_both_names": f"""
        {_LONG} . gene 1 1000 . + . ID=g
        NC_001416.1 . CDS 191 300 . + 0 ID=c;Parent=gone
        {_LONG} . CDS 401 736 . + 0 ID=d;Parent=gone
    """,
    # Review R4 E1: two piped names that share their accession; BCBio makes two records of them
    "two_piped_names": f"""
        {_LONG} . gene 191 736 . + . ID=g
        {_LONG} . mRNA 191 736 . + . ID=m;Parent=g
        {_SHORT} . CDS 191 300 . + 0 ID=c;Parent=m
        {_SHORT} . CDS 401 736 . + 0 ID=c;Parent=m
    """,
    "parents_on_the_shorter_piped_name": f"""
        {_SHORT} . gene 191 736 . + . ID=g
        {_SHORT} . mRNA 191 736 . + . ID=m;Parent=g
        {_LONG} . CDS 191 300 . + 0 ID=c;Parent=m
    """,
    # an ID on both piped names: the duplicate-ID remap counts the rows of the one sequence
    "id_on_both_piped_names": f"""
        {_LONG} . gene 1 100 . + . ID=g
        {_SHORT} . gene 200 300 . + . ID=g
        {_SHORT} . CDS 210 250 . + 0 ID=c;Parent=g
        {_LONG} . CDS 10 50 . + 0 ID=d;Parent=g
    """,
    # Review R4 N2: top-level rows on both names of one record (pins the top-level index by record)
    "top_level_rows_on_both_names": f"""
        {_LONG} . gene 1 90 . + . ID=g
        NC_001416.1 . mRNA 100 900 . + . ID=m
        {_LONG} . CDS 100 300 . + 0 ID=c;Parent=m
    """,
    # a flat row on the accession first, then parent and child on two piped names (pins the records made before)
    "flat_row_on_the_accession_first": f"""
        NC_001416.1 . exon 1 9 . + .
        {_LONG} . mRNA 100 900 . + . ID=m
        {_SHORT} . CDS 100 300 . + 0 ID=c;Parent=m
    """,
}


@pytest.mark.parametrize("case", list(_TWO_SPELLINGS))
def test_parent_on_another_spelling_of_the_child_s_sequence_is_found(tmp_path: Path, case: str) -> None:
    # Review R3-2: BCBio reads "gi|...|NC_001416.1|" and "NC_001416.1" as one record (_matching_record_id), so a
    # Parent is looked up on the record its row goes to, not by column 1 as written: the file reads as on dev.
    _assert_equal_reads(_gff3(tmp_path, _TWO_SPELLINGS[case]))



# Two missing parents, each with children on both piped names of one sequence (two records in BCBio), the first child
# of one on each name; from fuzz file three-22 B-1297.
_MISSING_PARENTS_ON_TWO_PIPED_NAMES = f"""
    {_SHORT} . CDS 10 20 . + 0 ID=t;Parent=miss
    {_LONG} . gene 1 201 . + . ID=x;Parent=miss,gone
    {_SHORT} . exon 60 260 . + . ID=c;Parent=gone
"""
_GENE_X = ("gene", "x", [(0, 201, 1)], {"ID": ["x"], "Parent": ["miss", "gone"]}, [])
_INFERRED_ON_THE_FIRST_MADE = {_SHORT: [
    ("inferred_parent", "miss", [(0, 201, 1)], {"ID": ["miss"]},
     [("CDS", "t", [(9, 20, 1)], {"ID": ["t"], "Parent": ["miss"], "phase": ["0"]}, []), _GENE_X]),
    ("inferred_parent", "gone", [(0, 260, 1)], {"ID": ["gone"]},
     [_GENE_X, ("exon", "c", [(59, 260, 1)], {"ID": ["c"], "Parent": ["gone"]}, [])])]}
_READ_BOTH_IN_SUBPROCESS = """
import sys
from gbdraw.io.gff3_records import read_gff3_records
from gbdraw.io.record_sequences import read_gff3_text
from tests.test_gff3_feature_table_oracle import _trees_by_record
from tests.utils.gff3_oracle import oracle_gff3_records
print(repr(_trees_by_record(oracle_gff3_records(sys.argv[1]))))
print(repr(_trees_by_record([read.record for read in read_gff3_text(sys.argv[1], read_gff3_records)])))
"""


def test_inferred_parents_of_children_on_two_records_of_one_sequence_go_on_the_earliest_made(tmp_path: Path) -> None:
    # dev puts every inferred parent of the file on one of its children's records chosen by string hash
    # (PYTHONHASHSEED decides it); the port puts each on the earliest-made of them: one of dev's answers, every run.
    path = _gff3(tmp_path, _MISSING_PARENTS_ON_TWO_PIPED_NAMES)
    expected = repr(_INFERRED_ON_THE_FIRST_MADE)
    dev: list[str] = []
    for seed in range(16):  # until dev gives the port's answer
        env = {**os.environ, "PYTHONHASHSEED": str(seed), "PYTHONPATH": str(ROOT)}
        read = subprocess.run([sys.executable, "-c", _READ_BOTH_IN_SUBPROCESS, str(path)], env=env, cwd=ROOT,
                              capture_output=True, text=True, timeout=300, check=True)
        dev_read, port_read = read.stdout.splitlines()
        assert port_read == expected, f"PYTHONHASHSEED={seed}"
        dev.append(dev_read)
        if dev_read == expected:
            break
    assert dev[-1] == expected, dev
    fasta = tmp_path / "case.fasta"
    fasta.write_text(f">{_SHORT}\n" + "ACGT" * 70 + "\n", encoding="utf-8")
    assert [str(record.id) for record in parse_gff_fasta(str(path), str(fasta))] == [_SHORT]

_EMPTY_PARENT_LIST = {
    # Review R4 N4: a row whose Parent list is empty is dropped, as by BCBio, and makes no record
    "piped": """
        gi|1|X| . CDS 1 10 . + 0 Parent=,
        X . CDS 20 30 . + 0 ID=c;Parent=gone
    """,
    "no_sequence": """
        . . CDS 1 10 . + 0 Parent=,
        X . CDS 20 30 . + 0 ID=c;Parent=gone
    """,
}


@pytest.mark.parametrize("case", list(_EMPTY_PARENT_LIST))
def test_a_row_whose_parent_list_is_empty_makes_no_record(tmp_path: Path, case: str) -> None:
    _assert_equal_reads(_gff3(tmp_path, _EMPTY_PARENT_LIST[case]))


_JOINED = [(9, 20, 1), (49, 60, 1)]
_SHARED_MEMBERS = {
    # the rows of CDS c name a and b; b is not on their sequence r2 (OV-4867), so they get an inferred b there; the one
    # feature they make is under a and the inferred b, its parts once each
    "shared_group_two_records": ("""
        r2 . gene 1 100 . + . ID=a
        r1 . gene 1 100 . + . ID=b
        r2 . CDS 50 60 . + 0 ID=c;Parent=a,b
        r2 . CDS 10 20 . + 0 ID=c;Parent=a,b
    """, {"r1": [_gene("b", [])],
          "r2": [_gene("a", [_cds_group(_JOINED, ["a", "b"], ["0", "0"])]),
                 ("inferred_parent", "b", [(9, 60, 1)], {"ID": ["b"]},
                  [_cds_group(_JOINED, ["a", "b"], ["0", "0"])])]}),
    # c 10-20 is a's and b's; each parent's feature c is made of the rows that name it
    "shared_member_of_two_groups": ("""
        r1 . gene 1 100 . + . ID=a
        r1 . gene 1 100 . + . ID=b
        r1 . CDS 50 60 . + 0 ID=c;Parent=a
        r1 . CDS 10 20 . + 0 ID=c;Parent=a,b
        r1 . CDS 30 40 . + 2 ID=c;Parent=b
    """, {"r1": [_gene("a", [_cds_group(_JOINED, ["a", "b"], ["0", "0"])]),
                 _gene("b", [_cds_group([(9, 20, 1), (29, 40, 1)], ["a", "b"], ["0", "2"])])]}),
    # r2's 10-20 names b, which is not on r2 (OV-4867): it is a's alone, and b holds only r1's 30-40
    "shared_member_across_records": ("""
        r2 . gene 1 100 . + . ID=a
        r1 . gene 1 100 . + . ID=b
        r2 . CDS 50 60 . + 0 ID=c;Parent=a
        r2 . CDS 10 20 . + 0 ID=c;Parent=a,b
        r1 . CDS 30 40 . + 2 ID=c;Parent=b
    """, {"r1": [_gene("b", [("CDS", "c", [(29, 40, 1)], {"ID": ["c"], "Parent": ["b"], "phase": ["2"]}, [])])],
          "r2": [_gene("a", [_cds_group(_JOINED, ["a", "b"], ["0", "0"])])]}),
    # two transcripts that share a coding sequence written once, as isoforms with the same CDS are
    "two_transcripts_share_a_cds": ("""
        r1 . gene 1 100 . + . ID=a
        r1 . mRNA 1 100 . + . ID=t1;Parent=a
        r1 . mRNA 1 100 . + . ID=t2;Parent=a
        r1 . CDS 10 20 . + 0 ID=c;Parent=t1,t2
        r1 . CDS 50 60 . + 0 ID=c;Parent=t1,t2
    """, {"r1": [_gene("a", [
        ("mRNA", f"t{n}", [(0, 100, 1)], {"ID": [f"t{n}"], "Parent": ["a"]},
         [_cds_group(_JOINED, ["t1", "t2"], ["0", "0"])]) for n in (1, 2)])]}),
}


@pytest.mark.parametrize("case", list(_SHARED_MEMBERS))
def test_multipart_member_of_two_parents_is_joined_once(tmp_path: Path, case: str) -> None:
    # OV-4794: dev joined the shared first member in place, then joined it again under the second parent.
    text, expected = _SHARED_MEMBERS[case]
    reads = _assert_repaired(_gff3(tmp_path, text), expected)
    if case in ("shared_group_two_records", "two_transcripts_share_a_cds"):
        under = [child for read in reads for gene in read.record.features for child in gene.sub_features]
        cds = [feature.sub_features[0] for feature in under] if case == "two_transcripts_share_a_cds" else under
        assert cds[0] is cds[1]  # one feature under both parents


_CDS_C = ("CDS", "c", [(10, 40, 1)], {"ID": ["c"], "Parent": ["missA", "missB"], "phase": ["0"]}, [])
_EXON_X = ("exon", "", [(10, 40, 1)], {"Parent": ["missA", "missB"]}, [])
_ONE_PLACE = {
    # the rows of a file filtered to CDS or exon rows: each names two isoforms that are not in the file
    "two_missing_parents_with_id": ("r1 . CDS 11 40 . + 0 ID=c;Parent=missA,missB", [_CDS_C]),
    "two_missing_parents_without_id": ("r1 . exon 11 40 . + . Parent=missA,missB", [_EXON_X]),
    # a stays the exon's parent; the missing one adds no second, top-level exon
    "a_feature_and_a_missing_parent": ("""
        r1 . gene 1 100 . + . ID=a
        r1 . exon 11 40 . + . Parent=a,miss
    """, [("gene", "a", [(0, 100, 1)], {"ID": ["a"]}, [("exon", "", [(10, 40, 1)], {"Parent": ["a", "miss"]}, [])])]),
    # missB has two children and is inferred; missA, with the exon alone, adds no top-level copy of it
    "a_missing_parent_with_another_child": ("""
        r1 . exon 11 40 . + . Parent=missA,missB
        r1 . exon 61 90 . + . Parent=missB
    """, [("inferred_parent", "missB", [(10, 90, 1)], {"ID": ["missB"]},
           [_EXON_X, ("exon", "", [(60, 90, 1)], {"Parent": ["missB"]}, [])])]),
    # a Parent value written twice names one parent once
    "a_parent_named_twice": ("""
        r1 . gene 1 100 . + . ID=a
        r1 . exon 11 40 . + . Parent=a,a
    """, [("gene", "a", [(0, 100, 1)], {"ID": ["a"]}, [("exon", "", [(10, 40, 1)], {"Parent": ["a", "a"]}, [])])]),
    "a_missing_parent_named_twice": ("r1 . CDS 11 40 . + 0 ID=c;Parent=x,x",
                                     [("CDS", "c", [(10, 40, 1)], {"ID": ["c"], "Parent": ["x", "x"], "phase": ["0"]},
                                       [])]),
    # m is under an inferred parent: the CDS placed under m there adds no top-level copy for its missing parent (a
    # file filtered to mRNA and CDS rows, a gene with two isoforms)
    "a_parent_under_an_inferred_parent": ("""
        r1 . mRNA 10 90 . + . ID=n;Parent=gone
        r1 . mRNA 20 80 . + . ID=m;Parent=gone
        r1 . CDS 31 40 . + 0 ID=x;Parent=m,miss
    """, [("inferred_parent", "gone", [(9, 90, 1)], {"ID": ["gone"]}, [
        ("mRNA", "n", [(9, 90, 1)], {"ID": ["n"], "Parent": ["gone"]}, []),
        ("mRNA", "m", [(19, 80, 1)], {"ID": ["m"], "Parent": ["gone"]}, [
            ("CDS", "x", [(30, 40, 1)], {"ID": ["x"], "Parent": ["m", "miss"], "phase": ["0"]}, [])])])]),
}


@pytest.mark.parametrize("case", list(_ONE_PLACE))
def test_row_naming_a_missing_parent_is_placed_once(tmp_path: Path, case: str) -> None:
    # OV-4866: dev placed a child once per missing parent it names, on top of the place its other parents give it; a
    # row with an ID was joined with itself, and one without was drawn twice (the figure refused it).
    text, expected = _ONE_PLACE[case]
    _assert_repaired(_gff3(tmp_path, text), {"r1": expected})


def test_gff3_and_fasta_pair_with_a_row_of_two_missing_parents_draws_it_once(tmp_path: Path) -> None:
    gff = _gff3(tmp_path, _ONE_PLACE["two_missing_parents_without_id"][0])
    fasta = tmp_path / "case.fasta"
    fasta.write_text(">r1\n" + "ACGT" * 25 + "\n", encoding="utf-8")
    (record,) = parse_gff_fasta(str(gff), str(fasta))
    assert [_tree(feature) for feature in record.features] == [_EXON_X]


# --- Generated attribute columns ------------------------------------------------------------------------------------

_KEYS = ("ID", "Parent", "Note", "Name", "Dbxref", "Is_circular", "gene_id", "transcript_id", "proteinId", "x y")
_VALUES = ("a", "b c", "x%3By", "%2C", "%3D", "%25", "%09", '"q,r"', '"s', 't"', "1,2", "1,,2", ",", "", "a=b",
           "true", '"u; v"')
_SEPARATORS = (";", "; ", " ; ", " ;", ";;")


def _generated_piece(rng: random.Random) -> str:
    key, value = rng.choice(_KEYS), rng.choice(_VALUES)
    form = rng.randrange(6)
    if form == 0:
        return f"{key}={value}"
    if form == 1:
        return f"{key} {value}"
    if form == 2:
        return f'{key} "{value}"'
    if form == 3:
        return key
    if form == 4:
        return f"{key}="
    return value


def _generated_column(rng: random.Random) -> str:
    pieces = [_generated_piece(rng) for _ in range(rng.randint(1, 4))]
    column = pieces[0]
    for piece in pieces[1:]:
        column += rng.choice(_SEPARATORS) + piece
    return column + rng.choice(("", "", ";", " ;"))


def _generated_columns() -> list[tuple[str, str]]:
    columns: list[tuple[str, str]] = []
    for seed in (1, 2, 3):
        rng = random.Random(seed)
        columns.extend((f"seed{seed}-{index}", _generated_column(rng)) for index in range(100))
    return columns


GENERATED_COLUMNS = _generated_columns()


@pytest.mark.parametrize("column", [column for _, column in GENERATED_COLUMNS],
                         ids=[case for case, _ in GENERATED_COLUMNS])
def test_generated_attribute_columns_equal_the_oracle(tmp_path: Path, column: str) -> None:
    # A column with two Parent values names two missing parents: the row is placed once (OV-4866).
    _assert_equal_reads(_raw_gff3(tmp_path, _text(_row(column))), placed_once=True)


def _is_gff2(column: str) -> bool:
    """BCBio's choice of branch: the GFF3 split when the first piece starts with ``key=``."""

    column = column[:-1] if column.endswith(";") else column
    parts = column.split(" ; ")
    if len(parts) == 1:
        parts = [part.strip() for part in column.split(";")]
    return re.match(r"\w+=", parts[0]) is None


def test_generated_columns_reach_both_outcomes_and_branches(tmp_path: Path) -> None:
    refused, branches, placed_twice = [], [], []
    for _, column in GENERATED_COLUMNS:
        records, refusal = _outcome(lambda: oracle_gff3_records(_raw_gff3(tmp_path, _text(_row(column)))))
        refused.append(refusal is not None)
        branches.append(_is_gff2(column.rstrip()))  # the line strip removes trailing blanks only
        placed_twice.append(records is not None and len(records[0].features) > 1)
    assert len(GENERATED_COLUMNS) == 300 and len(set(column for _, column in GENERATED_COLUMNS)) > 250
    assert {True, False} <= set(refused) and {True, False} <= set(branches)
    assert any(gff2 and not refusal for gff2, refusal in zip(branches, refused))
    assert any(gff2 and twice for gff2, twice in zip(branches, placed_twice))
    assert any(not gff2 and twice for gff2, twice in zip(branches, placed_twice))
