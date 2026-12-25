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
  message.

The corpus files do not reach every assembly rule, so constructed inputs
(``ASSEMBLY_CASES``) add them: a feature under two parents, multipart groups,
duplicate parent IDs, orphans, a self-parent and children given first.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import TypeVar

import pytest
from Bio.SeqFeature import CompoundLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.io.feature_table import FeatureTable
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


def _assert_equal_reads(path: Path, *, message: bool = True) -> None:
    """The port reads ``path`` as the oracle does, or refuses it with the same exception (and message)."""

    expected, refusal = _outcome(lambda: oracle_gff3_records(path))
    actual, port_refusal = _outcome(lambda: read_gff3_text(path, read_gff3_records))
    if refusal is not None:
        assert type(port_refusal) is type(refusal), port_refusal
        assert not message or str(port_refusal) == str(refusal)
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
    ("shared_child_two_records", """
        r1 . gene 1 100 . + . ID=a
        r2 . gene 1 100 . + . ID=b
        r1 . mRNA 10 90 . + . ID=m;Parent=a,b
    """),
    ("shared_child_with_children", """
        r1 . gene 1 100 . + . ID=a
        r1 . gene 1 100 . + . ID=b
        r1 . mRNA 10 90 . + . ID=m;Parent=a,b
        r1 . exon 10 40 . + . ID=e1;Parent=m
        r1 . exon 60 90 . + . ID=e2;Parent=m
    """),
    ("shared_group_two_records", """
        r2 . gene 1 100 . + . ID=a
        r1 . gene 1 100 . + . ID=b
        r2 . CDS 50 60 . + 0 ID=c;Parent=a,b
        r2 . CDS 10 20 . + 0 ID=c;Parent=a,b
    """),
    ("shared_member_of_two_groups", """
        r1 . gene 1 100 . + . ID=a
        r1 . gene 1 100 . + . ID=b
        r1 . CDS 50 60 . + 0 ID=c;Parent=a
        r1 . CDS 10 20 . + 0 ID=c;Parent=a,b
        r1 . CDS 30 40 . + 2 ID=c;Parent=b
    """),
    ("shared_member_across_records", """
        r2 . gene 1 100 . + . ID=a
        r1 . gene 1 100 . + . ID=b
        r2 . CDS 50 60 . + 0 ID=c;Parent=a
        r2 . CDS 10 20 . + 0 ID=c;Parent=a,b
        r1 . CDS 30 40 . + 2 ID=c;Parent=b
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
    ("dup_parent_ids_child_outside_every_span", """
        r1 . gene 1 100 . + . ID=g
        r1 . region 200 300 . + . ID=g
        r1 . mRNA 150 160 . + . ID=m;Parent=g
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
    ("orphans_on_two_records", """
        r1 . exon 10 40 . + . ID=e1;Parent=missing
        r2 . exon 60 90 . + . ID=e2;Parent=missing
    """),
    ("orphan_parent_id_on_another_record", """
        r2 . gene 1 100 . + . ID=g
        r1 . mRNA 10 90 . + . ID=m;Parent=g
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
]


@pytest.mark.parametrize("text", [text for _, text in ASSEMBLY_CASES], ids=[case for case, _ in ASSEMBLY_CASES])
def test_assembly_rules_equal_the_oracle(tmp_path: Path, text: str) -> None:
    _assert_equal_reads(_gff3(tmp_path, text))


def test_parent_cycle_under_a_root_is_refused_alike(tmp_path: Path) -> None:
    # a is b's parent and b is a's: nesting never ends; the refusal's message (its depth) is not compared.
    _assert_equal_reads(_gff3(tmp_path, """
        r1 . gene 1 100 . + . ID=g
        r1 . mRNA 10 90 . + . ID=a;Parent=g,b
        r1 . mRNA 10 90 . + . ID=b;Parent=a
    """), message=False)
