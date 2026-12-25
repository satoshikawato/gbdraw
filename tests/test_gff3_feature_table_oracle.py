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


@pytest.mark.parametrize("path", CORPUS, ids=lambda path: path.name)
def test_gff3_records_equal_the_oracle(path: Path) -> None:
    expected, refusal = _outcome(lambda: oracle_gff3_records(path))
    actual, port_refusal = _outcome(lambda: read_gff3_text(path, read_gff3_records))
    if refusal is not None:
        assert (type(port_refusal), str(port_refusal)) == (type(refusal), str(refusal))
        return
    assert port_refusal is None, port_refusal
    assert expected is not None and actual is not None
    assert len(actual) == len(expected)
    sharing = _Sharing()
    for want, got in zip(expected, actual):
        _assert_record(want, got, sharing)
