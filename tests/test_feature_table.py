"""The feature table (``gbdraw.io.feature_table``) gives back the features Biopython builds, from its columns.

Two builders are checked against the flat-file oracle of
``tests/test_feature_table_oracle.py`` (dev e25d534db's read), over its corpus and
its generated inputs:

- ``from_seq_features`` of the oracle's features: every row's ``seq_feature``
  equals the oracle's feature.
- ``from_flat_region`` of each record's feature region, cut from the lines the
  oracle handed Biopython: every row's ``seq_feature`` and every feature it
  returns equal the oracle's feature, and the warnings of the build together with those of the record's
  header-only read are the oracle's warnings (as a multiset: the builder gives a
  feature's warnings together, Biopython gives a record's feature-loop warnings
  before its location and qualifier warnings).

Equal means ``feature_signature`` of the oracle test. The column tests pin what
the columns hold: 64-bit positions, a strand of None apart from 0, the
locations kept as Biopython's objects, long joins, and the bytes per feature.
"""

from __future__ import annotations

import copy
import io
import itertools
import pickle
import warnings
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Sequence
from pathlib import Path

import numpy as np
import pytest
from Bio.GenBank import _FeatureConsumer
from Bio.GenBank.Scanner import EmblScanner, GenBankScanner, InsdcScanner
from Bio.SeqFeature import (
    AfterPosition,
    BeforePosition,
    CompoundLocation,
    ExactPosition,
    OneOfPosition,
    SeqFeature,
    SimpleLocation,
    UnknownPosition,
    WithinPosition,
)
from Bio.SeqRecord import SeqRecord

from gbdraw.exceptions import ParseError, ValidationError
from gbdraw.io.feature_table import (
    FeatureTable,
    FlatRegion,
    LocationContext,
    RegionPiece,
    attach_feature_table,
    drop_feature_table,
    from_flat_region,
    from_seq_features,
    record_feature_table,
    seq_feature,
)
from gbdraw.io.genome import load_gbks, read_flat_file_records
from gbdraw.io.record_fit import fit_features_to_record
from gbdraw.io.record_select import parse_record_selector
from gbdraw.io import input_text, record_sequences
from gbdraw.io.record_sequences import detached_records
from tests.test_feature_table_oracle import (
    CORPUS,
    GENERATED,
    PROJECT_ROOT,
    FeatureSignature,
    check_reader,
    check_table,
    feature_signature,
    generated_input,  # noqa: F401 - the fixture of the generated inputs
    embl_text,
    genbank_text,
    recorded_warnings,
)
from tests.utils.flat_file_oracle import FlatFileFormat, oracle_flat_lines, oracle_flat_records

WarningCount = Counter[tuple[str, str]]
COLUMNS = ("type_index", "first_part", "part_start", "part_end", "part_strand", "part_flags", "operator", "parent",
           "block_offset", "block_size")


def _count(caught: list[warnings.WarningMessage]) -> WarningCount:
    return Counter((item.category.__name__, str(item.message)) for item in caught)


def _rows(table: FeatureTable, length: int) -> list[FeatureSignature]:
    return [feature_signature(seq_feature(table, row), length) for row in range(len(table))]


# --- Cutting a file into header text and feature regions, as Biopython's scanner does ------------------------------


def _piece(texts: Sequence[str], offset: int = 0, repair: Sequence[bool] | None = None) -> RegionPiece:
    """The lines ``texts`` (as UTF-8 in the input from ``offset`` on) as one piece of a region."""

    starts = list(itertools.accumulate((len(text.encode("utf-8")) for text in texts), initial=offset))
    return RegionPiece(list(texts), starts, [True] * len(texts) if repair is None else list(repair))


class _MemoryBlocks:
    """A block source over a region's lines: it hands back the lines a block covers, and checks that the repair state
    it is asked to start in is the one the block's first line was read in."""

    def __init__(self, region: RegionPiece) -> None:
        self._region = region
        self._at = {start: number for number, start in enumerate(region.starts)}

    def feature_block(self, offset: int, size: int, *, repair: bool) -> Iterable[RegionPiece]:
        assert offset + size in self._at, "a block ends inside a line"
        first, last = self._at[offset], self._at[offset + size]
        lines, starts, states = self._region
        assert repair == states[first], f"block at {offset}: repair {repair}, the line was read with {states[first]}"
        return [RegionPiece(lines[first:last], starts[first:last + 1], states[first:last])]


def _cut(lines: list[tuple[str, bool]], fmt: FlatFileFormat) -> tuple[str, list[RegionPiece | None]]:
    """The text of the file without its feature regions, and each record's region (None: the header ends without a
    feature table). A region is the lines after the start marker lines up to the line that ends the table: a sequence
    header, ``//``, an end marker, or the end of the file."""

    scanner = GenBankScanner if fmt == "genbank" else EmblScanner
    width = scanner.HEADER_WIDTH
    kept: list[str] = []
    regions: list[RegionPiece | None] = []
    region: list[tuple[str, bool]] | None = None
    state, offset, region_start = "out", 0, 0
    for text, repair in lines:
        size = len(text.encode("utf-8"))
        if state == "markers" and text.rstrip() not in scanner.FEATURE_START_MARKERS:
            state, region, region_start = "region", [], offset
        if state == "region":
            assert region is not None, "a region without a list"
            if text[:width].rstrip() in scanner.SEQUENCE_HEADERS or text.rstrip() == "//" or (
                    text.rstrip() in scanner.FEATURE_END_MARKERS):
                regions.append(_piece([text for text, _ in region], region_start, [on for _, on in region]))
                state = "out"
            else:
                region.append((text, repair))
                offset += size
                continue
        elif state == "out" and text[:width] == scanner.RECORD_START:
            state = "header"
        elif state == "header" and text.rstrip() in scanner.FEATURE_START_MARKERS:
            state = "markers"
        elif state == "header" and (text[:width].rstrip() in scanner.SEQUENCE_HEADERS or text.rstrip() == "//"):
            regions.append(None)
            state = "out"
        kept.append(text)
        offset += size
    if state == "region":
        assert region is not None, "a region without a list"
        regions.append(_piece([text for text, _ in region], region_start, [on for _, on in region]))
    return "".join(kept), regions


def _header_contexts(text: str, fmt: FlatFileFormat) -> list[LocationContext]:
    """The location context of each record of ``text`` (a file without its feature regions), as SeqIO.parse reads it."""

    contexts: list[LocationContext] = []
    base = GenBankScanner if fmt == "genbank" else EmblScanner

    class HeaderScanner(base):  # type: ignore[valid-type,misc]
        def _feed_feature_table(self, consumer: _FeatureConsumer, feature_tuples: list[object]) -> None:
            assert not feature_tuples, "the header-only text holds features"
            contexts.append(LocationContext.of_consumer(consumer))

    for _ in HeaderScanner(debug=0).parse_records(io.StringIO(text)):
        pass
    return contexts


def built_tables(path: Path) -> tuple[list[FlatRegion | None], WarningCount, WarningCount]:
    """The table and features of each record of ``path`` built from its feature region, and the warnings of the
    header-only read and of the builds."""

    lines, fmt = oracle_flat_lines(path)
    text, regions = _cut(lines, fmt)
    with recorded_warnings() as header_caught:
        contexts = _header_contexts(text, fmt)
    assert len(contexts) == len(regions), f"{path.name}: records of the header-only read"
    tables: list[FlatRegion | None] = []
    with recorded_warnings() as built_caught:
        for region, context in zip(regions, contexts):
            tables.append(None if region is None else from_flat_region([region], fmt, context, _MemoryBlocks(region)))
    return tables, _count(header_caught), _count(built_caught)


def _oracle(path: Path) -> tuple[list[SeqRecord] | Exception, WarningCount]:
    with recorded_warnings() as caught:
        try:
            records: list[SeqRecord] | Exception = oracle_flat_records(path)
        except Exception as error:  # noqa: BLE001 - the oracle's refusal is compared with the builder's
            records = error
    return records, _count(caught)


# --- Both builders give the oracle's features ----------------------------------------------------------------------


def check_tables(path: Path) -> None:
    expected, expected_warnings = _oracle(path)
    if isinstance(expected, Exception):
        with pytest.raises(type(expected)) as raised:
            built_tables(path)
        assert str(raised.value) == str(expected), f"{path.name}: refusal"
        return
    tables, header_warnings, built_warnings = built_tables(path)
    assert len(tables) == len(expected), f"{path.name}: records"
    assert header_warnings + built_warnings == expected_warnings, f"{path.name}: warnings"
    with recorded_warnings() as caught:
        for number, (record, table) in enumerate(zip(expected, tables)):
            want = [feature_signature(feature, len(record)) for feature in record.features]
            where = f"{path.name} record {number} ({record.id})"
            assert _rows(from_seq_features(record.features), len(record)) == want, f"{where}: from_seq_features"
            assert (_rows(table.table, len(record)) if table is not None else []) == want, f"{where}: from_flat_region"
            assert [feature_signature(feature, len(record)) for feature in (table.features if table else [])] == want, (
                f"{where}: from_flat_region features")
    assert not caught, f"{path.name}: seq_feature warned again: {_count(caught)}"


@pytest.mark.parametrize("path", CORPUS)
def test_tables_give_the_oracle_features(path: Path) -> None:
    check_tables(path)


@pytest.mark.parametrize("generated_input", sorted(GENERATED), indirect=True)
def test_tables_give_the_oracle_features_of_generated_input(generated_input: Path) -> None:  # noqa: F811
    check_tables(generated_input)


@pytest.mark.parametrize("suffix", ["gb", "embl"])
def test_a_qualifier_warning_is_given_by_the_build_once(suffix: str, tmp_path: Path) -> None:
    """Biopython warns of an unescaped quote in a qualifier value as it parses it; the builder parses the qualifiers
    once, so the warning comes with the build and not again from ``seq_feature``."""

    features = [("gene", "1..30", ['/note="an "unescaped" quote"', '/gene="abcA"'])]
    path = tmp_path / f"quote.{suffix}"
    path.write_text((genbank_text if suffix == "gb" else embl_text)("QUOTE", features), encoding="utf-8")
    _, expected = _oracle(path)
    assert any("double-quote" in message for _, message in expected), "the input does not reach the warning"
    check_tables(path)


# --- The columns ---------------------------------------------------------------------------------------------------


def _one(location: object) -> FeatureTable:
    return from_seq_features([SeqFeature(location, type="misc_feature", qualifiers={"note": ["x"]})])


def _round_trip(location: object) -> SeqFeature:
    feature = seq_feature(_one(location), 0)
    assert feature_signature(feature, 10**12) == feature_signature(
        SeqFeature(location, type="misc_feature", qualifiers={"note": ["x"]}), 10**12)
    return feature


def test_positions_past_two_to_the_31_stay_exact() -> None:
    start, end = 2**31 + 5, 2**40 + 7
    table = _one(SimpleLocation(start, end, -1))
    assert table.part_start.dtype == np.int64 and int(table.part_start[0]) == start and int(table.part_end[0]) == end
    assert not table.rare
    _round_trip(SimpleLocation(BeforePosition(start), AfterPosition(end), 1))
    line = f"     gene            <{start + 1}..>{end}\n"
    gene = '                     /gene="far"\n'
    region = _piece([line, gene])
    big = from_flat_region([region], "genbank", LocationContext(2**41, "linear", "DNA"), _MemoryBlocks(region)).table
    location = seq_feature(big, 0).location
    assert (type(location.start), int(location.start), type(location.end), int(location.end)) == (
        BeforePosition, start, AfterPosition, end)


def test_strand_none_stays_apart_from_zero() -> None:
    table = from_seq_features([SeqFeature(SimpleLocation(1, 9, strand), type="gene") for strand in (None, 0, 1, -1)])
    assert table.part_strand.tolist() == [2, 0, 1, -1]
    features = [seq_feature(table, row) for row in range(4)]
    assert [feature.location.strand for feature in features] == [None, 0, 1, -1]
    assert repr(features[0].location) != repr(features[1].location)


@pytest.mark.parametrize("location", [
    pytest.param(SimpleLocation(WithinPosition(3, left=3, right=8), ExactPosition(20), 1), id="within"),
    pytest.param(SimpleLocation(OneOfPosition(3, [ExactPosition(3), ExactPosition(5)]), ExactPosition(20)), id="one-of"),
    pytest.param(SimpleLocation(UnknownPosition(), ExactPosition(20), 1), id="unknown"),
    pytest.param(SimpleLocation(ExactPosition(2**70), ExactPosition(2**70 + 9)), id="past-int64"),
    pytest.param(SimpleLocation(4, 20, 1, ref="AB000001.1"), id="ref"),
    pytest.param(SimpleLocation(4, 20, 1, ref="AB000001.1", ref_db="ddbj"), id="ref-db"),
    pytest.param(CompoundLocation([SimpleLocation(4, 5, 1), SimpleLocation(8, 9, 1)], "bond"), id="bond"),
    pytest.param(CompoundLocation([SimpleLocation(4, 10, 1), SimpleLocation(19, 30, 1, ref="AB000001.1")], "join"),
                 id="join-with-remote-part"),
])
def test_rare_locations_come_back_as_copies_of_biopythons_objects(location: object) -> None:
    table = _one(location)
    assert set(table.rare) == {0}
    assert int(table.first_part[1]) == len(location.parts)  # type: ignore[attr-defined]
    feature = _round_trip(location)
    assert feature.location is not table.rare[0]  # equal: _round_trip compared their signatures


@pytest.mark.parametrize("location", [
    pytest.param(SimpleLocation(4, 5, 1), id="single-position"),
    pytest.param(SimpleLocation(5, 5, 1), id="between"),
    pytest.param(SimpleLocation(BeforePosition(0), AfterPosition(30), -1), id="before-after"),
    pytest.param(CompoundLocation([SimpleLocation(990, 1000, 1), SimpleLocation(0, 10, 1)], "join"), id="join"),
    pytest.param(CompoundLocation([SimpleLocation(20, 30, -1), SimpleLocation(0, 10, -1)], "order"), id="order"),
])
def test_common_locations_live_in_the_columns(location: object) -> None:
    assert not _one(location).rare
    _round_trip(location)


def test_a_join_of_more_than_100_parts() -> None:
    parts = [SimpleLocation(at * 10, at * 10 + 5, -1) for at in range(150)]
    table = _one(CompoundLocation(parts, "join"))
    assert not table.rare and table.first_part.tolist() == [0, 150]
    assert table.part_start.tolist() == [at * 10 for at in range(150)]
    _round_trip(CompoundLocation(parts, "join"))


def test_no_location_is_zero_parts() -> None:
    table = from_seq_features([SeqFeature(None, type="source")])
    assert table.first_part.tolist() == [0, 0] and not table.rare
    assert seq_feature(table, 0).location is None


def test_type_index_widens_past_65536_type_names() -> None:
    features = [SeqFeature(None, type=f"t{number}") for number in range(2**16 + 1)]
    table = from_seq_features(features)
    assert table.type_index.dtype == np.uint32
    assert seq_feature(table, 2**16).type == f"t{2**16}"
    assert from_seq_features(features[:3]).type_index.dtype == np.uint16


def test_the_table_is_immutable_and_hands_out_copies() -> None:
    qualifiers = {"gene": ["abcA"]}
    table = from_seq_features([SeqFeature(SimpleLocation(1, 9, 1), type="gene", id="g1", qualifiers=qualifiers)])
    assert copy.copy(table) is table and copy.deepcopy(table) is table and len(table) == 1
    for name in COLUMNS:
        with pytest.raises(ValueError):
            getattr(table, name)[0] = 0
    feature = seq_feature(table, 0)
    feature.qualifiers["gene"].append("changed")
    assert seq_feature(table, 0).qualifiers == {"gene": ["abcA"]} and seq_feature(table, 0).id == "g1"
    with pytest.raises(IndexError):
        seq_feature(table, 1)
    with pytest.raises(IndexError):
        seq_feature(table, -1)


def test_a_region_holding_a_line_that_ends_the_table_is_refused() -> None:
    lines = ["     gene            1..30\n", "ORIGIN\n", "     gene            40..50\n"]
    region = _piece(lines)
    with pytest.raises(ValueError, match="ends the feature table"):
        from_flat_region([region], "genbank", LocationContext(1000, "linear", "DNA"), _MemoryBlocks(region))


def test_a_block_that_no_longer_holds_its_feature_is_a_parse_error() -> None:
    class Changed:
        def feature_block(self, offset: int, size: int, *, repair: bool) -> Iterable[RegionPiece]:
            return [_piece(["     gene            1..30\n", "     gene            40..50\n"], offset)]

    region = _piece(["     gene            1..30\n"])
    table = from_flat_region([region], "genbank", LocationContext(1000, "linear", "DNA"), Changed()).table
    with pytest.raises(ParseError, match="no longer holds one feature"):
        seq_feature(table, 0)


def test_a_record_carries_its_table() -> None:
    record = SeqRecord(None, id="r1")
    with pytest.raises(LookupError, match="no feature table"):
        record_feature_table(record)
    table = from_seq_features([])
    attach_feature_table(record, table)
    assert record_feature_table(record) is table and len(table) == 0
    drop_feature_table(record)
    drop_feature_table(record)
    with pytest.raises(LookupError):
        record_feature_table(record)


@pytest.mark.parametrize("name", ["tests/test_inputs/MG1655.gbk", "examples/NC_010162.gb"])
def test_bytes_per_feature(name: str) -> None:
    """The columns of the region builder hold a large bacterial genome's features in at most 48 bytes each."""

    path = PROJECT_ROOT / name
    if not path.is_file():
        pytest.skip(f"test data {path.name} is missing: run python tools/test_data.py fetch")
    tables, _, _ = built_tables(path)
    rows = sum(len(table.table) for table in tables if table is not None)
    size = sum(getattr(table.table, column).nbytes for table in tables if table is not None for column in COLUMNS)
    print(f"{path.name}: {rows} features, {size / rows:.2f} B per feature")
    assert rows > 4000 and size / rows <= 48


# --- The reader -----------------------------------------------------------------------------------------------------

_TWO_RECORDS = """\
LOCUS       FIRST                     40 bp    DNA     linear   UNK 01-JAN-1980
DEFINITION  first.
FEATURES             Location/Qualifiers
     gene            1..10
                     /gene="a"
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
//
LOCUS       SECOND                    40 bp    DNA     linear   UNK 01-JAN-1980
DEFINITION  second.
FEATURES             Location/Qualifiers
     gene            {location}
                     /gene="b"
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
//
"""


def _two_records(tmp_path: Path, location: str) -> Path:
    path = tmp_path / "two.gb"
    path.write_text(_TWO_RECORDS.format(location=location), encoding="utf-8")
    return path


def test_a_selector_reads_the_features_of_the_record_it_names_only(tmp_path: Path) -> None:
    """The second record's feature table stops Biopython (a join without its closing parenthesis): the whole file
    is refused, and so is a selector that names that record, but a selector that names the first reads it."""

    path = _two_records(tmp_path, "join(1..10,20..30")
    with pytest.raises(ParseError):
        read_flat_file_records(str(path))
    with pytest.raises(ParseError):
        read_flat_file_records(str(path), selector=parse_record_selector("SECOND"))
    (record,) = read_flat_file_records(str(path), selector=parse_record_selector("#1"))
    assert record.id == "FIRST" and [feature.qualifiers["gene"] for feature in record.features] == [["a"]]
    assert len(record_feature_table(record)) == 1


@pytest.mark.parametrize(("text", "message"), [
    ("#3", "Record selector #3 is out of range (loaded 2 record(s))."),
    ("THIRD", "Record selector 'THIRD' did not match any record ID."),
])
def test_a_selector_that_names_no_record_is_refused_as_a_request(tmp_path: Path, text: str, message: str) -> None:
    path = _two_records(tmp_path, "20..30")
    with pytest.raises(ValidationError) as raised:
        read_flat_file_records(str(path), selector=parse_record_selector(text))
    assert str(raised.value) == message
    with pytest.raises(ValidationError) as loaded:
        load_gbks([str(path)], record_selectors=[text])
    assert str(loaded.value) == message


def test_records_handed_out_hold_no_table(tmp_path: Path) -> None:
    """The reader's records carry a table whose blocks are read from the file; records detached for a caller, and a
    record fitted to its length (a copy with other features), carry none."""

    path = _two_records(tmp_path, "20..50")
    records = read_flat_file_records(str(path))
    second = records[1]
    table = record_feature_table(second)
    assert [seq_feature(table, row).qualifiers for row in range(len(table))] == [{"gene": ["b"]}]
    for detached in detached_records(records):
        with pytest.raises(LookupError):
            record_feature_table(detached)
    assert record_feature_table(second) is table  # the reader's record stays as it was
    fitted = fit_features_to_record(second, over_origin=False).record
    assert fitted is not second
    with pytest.raises(LookupError):
        record_feature_table(fitted)


def test_a_record_the_reader_returns_pickles_with_its_features_and_without_its_table(tmp_path: Path) -> None:
    """A pickle holds a record's features and bases, as before the table (the file its table reads may not exist
    where the pickle is loaded); the loaded record has no table, like a record handed to a caller (OV-4077)."""

    records = read_flat_file_records(str(_two_records(tmp_path, "20..50")))
    loaded = pickle.loads(pickle.dumps(records))
    assert [[(f.type, str(f.location), f.qualifiers) for f in record.features] for record in loaded] == [
        [(f.type, str(f.location), f.qualifiers) for f in record.features] for record in records]
    assert [bytes(record.seq) for record in loaded] == [bytes(record.seq) for record in records]
    for record in loaded:
        with pytest.raises(LookupError):
            record_feature_table(record)
    assert len(record_feature_table(records[1])) == 1  # the pickled records keep theirs


def test_the_reader_parses_each_feature_once(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The read builds each feature's table row and the feature it hands out from one Biopython parse; a feature whose
    location the columns cannot rebuild is held by the table as its own copy, apart from the feature handed out."""

    parse_feature = InsdcScanner.parse_feature
    keys: list[str] = []

    def counted(self: InsdcScanner, feature_key: str, lines: list[str]) -> tuple[str, str, list[tuple[str, str]]]:
        keys.append(feature_key)
        return parse_feature(self, feature_key, lines)

    monkeypatch.setattr(InsdcScanner, "parse_feature", counted)
    records = read_flat_file_records(str(_two_records(tmp_path, "(15.20)..30")))
    assert keys == ["gene", "gene"]
    table = record_feature_table(records[1])
    assert 0 in table.rare and table.rare[0] is not records[1].features[0].location


# --- Reading a region again in pieces ------------------------------------------------------------------------------


def _many_features(letters: str) -> list[tuple[str, str, list[str]]]:
    """Forty features with ``letters`` in a qualifier, the sixth with a note of twenty lines (a block of several
    reads when a read is 512 bytes)."""

    features = [("gene" if number % 2 else "CDS", f"{number * 20 + 1}..{number * 20 + 15}",
                 [f'/gene="g{number}"', f'/product="{letters} protein {number}"', '/note="a note"'])
                for number in range(40)]
    features[5][2].extend(['/note="first line'] + [f"line {line} of a long note {letters}" for line in range(18)] + ['end"'])
    return features


_PIECE_CASES: dict[str, Callable[[], tuple[str, bytes]]] = {
    "utf8_lf": lambda: ("gb", genbank_text("PIECES", _many_features("café β 日本")).encode("utf-8")),
    "utf8_crlf": lambda: ("gb", genbank_text("PIECES", _many_features("café β")).replace("\n", "\r\n").encode("utf-8")),
    "utf8_cr": lambda: ("gb", genbank_text("PIECES", _many_features("café β")).replace("\n", "\r").encode("utf-8")),
    "tab_after_empty_line": lambda: ("gb", genbank_text("PIECES", _many_features("café")).replace(
        "ORIGIN\n", '\n     CDS\t\t5..25\n\t\t\t/note="x é"\nORIGIN\n').encode("utf-8")),
    "unindented_line": lambda: ("gb", genbank_text("PIECES", _many_features("café")).replace(
        "     gene            301..315", "COMMENT     inside\n     CDS\t\t1..9\n     gene            301..315").encode(
            "utf-8")),
    "embl_tabs": lambda: ("embl", embl_text("PIECES", _many_features("café β")).replace(
        "FT   gene            ", "FT   gene\t").replace("FT                   /note", "FT\t\t\t/note").encode("utf-8")),
    "encoding_retry": lambda: ("gb", genbank_text("PIECES", _many_features("café")).encode("cp1252")),
}


@pytest.mark.parametrize("case", sorted(_PIECE_CASES))
def test_a_region_read_again_in_small_pieces_gives_the_oracle_features(
        case: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The reader reads a chosen record's feature region again, and a feature's block when ``seq_feature`` asks, in
    reads of whole lines, each decoded and repaired at once. With reads of 512 bytes, blocks cross from one read to
    the next, both in the region and in a block read again; the features of both equal Biopython's."""

    suffix, data = _PIECE_CASES[case]()
    path = tmp_path / f"{case}.{suffix}"
    path.write_bytes(data)
    monkeypatch.setattr(record_sequences, "_BLOCK_BYTES", 512)
    monkeypatch.setattr(input_text.locale, "getpreferredencoding", lambda _do_setlocale=True: "cp1252")
    region_pieces = record_sequences._region_pieces
    later_starts: list[int] = []

    def recorded(*args: object, **kwargs: object) -> Iterator[RegionPiece]:
        for number, piece in enumerate(region_pieces(*args, **kwargs)):  # type: ignore[arg-type]
            if number:
                later_starts.append(piece.starts[0])
            yield piece

    monkeypatch.setattr(record_sequences, "_region_pieces", recorded)
    check_reader(path)
    check_table(path)
    table = record_feature_table(read_flat_file_records(str(path))[0])
    spans = list(zip(table.block_offset.tolist(), table.block_size.tolist()))
    assert any(offset < start < offset + size for start in later_starts for offset, size in spans), (
        "no block crosses from one read to the next")
    if case == "encoding_retry":
        with pytest.raises(UnicodeDecodeError):
            data.decode("utf-8")
