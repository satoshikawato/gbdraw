"""A record's features as one compact table, read from the feature table of a GenBank, DDBJ or EMBL record.

A ``FeatureTable`` holds one row per feature in file order: the feature type
(an index into the record's type names), the location as columns of parts
(positions, strand, position kinds, operator), and where the feature's text
starts and ends in the input (its block, which a ``FeatureBlockSource`` reads
again). A flat-file region's table keeps no qualifiers and no ``SeqFeature``
objects: its record holds the features; so does a GFF3 file's table, which
``gbdraw.io.gff3_records`` writes through ``FeatureColumns``. A table built from a caller's features
(``from_seq_features``) keeps their qualifiers, and ``seq_feature(table, row)``
builds the feature of a row from it.

Biopython reads every part of the text: its own feature-table loop
(``InsdcScanner.parse_features``) splits the region into features, its
``parse_feature`` splits a feature into its location and qualifiers, and its
``_FeatureConsumer`` parses the location (with the record's length, topology
and residue type) and cleans the qualifier values. The table only records
what Biopython produced, so a feature built from a row equals the feature
Biopython's ``SeqIO.parse`` builds. The read of a region builds each feature
once: ``from_flat_region`` returns the table and the features that one
Biopython parse built.

Locations whose objects the columns cannot rebuild (position kinds other than
exact, before and after; remote references; operators other than join and
order) are kept as Biopython's objects in the small ``rare`` map, and a row's
parts still carry their positions in the columns.
"""

from __future__ import annotations

import copy
import operator
from array import array
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType
from typing import NamedTuple, Protocol

import numpy as np
from Bio.GenBank import _FeatureConsumer
from Bio.GenBank.Scanner import EmblScanner, GenBankScanner
from Bio.GenBank.utils import FeatureValueCleaner
from Bio.SeqFeature import AfterPosition, BeforePosition, CompoundLocation, ExactPosition, Location, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
from numpy.typing import NDArray

from gbdraw.io.input_text import FlatFileFormat, canonical_feature_type

__all__ = [
    "FeatureBlockSource",
    "FeatureColumns",
    "FeatureTable",
    "FlatRegion",
    "GFF3_ROWS_LEFT_OUT_ANNOTATION",
    "Gff3RowLeftOut",
    "Gff3RowOfParentElsewhere",
    "LocationContext",
    "RegionPiece",
    "attach_feature_table",
    "drop_feature_table",
    "from_flat_region",
    "from_seq_features",
    "gff3_rows_left_out",
    "record_feature_table",
    "seq_feature",
]

Qualifiers = dict[str, list[str]]

# Strand codes of ``part_strand``: a strand of None is kept apart from 0, since the two print differently.
_STRAND_CODES: dict[int | None, int] = {1: 1, -1: -1, 0: 0, None: 2}
_STRANDS: dict[int, int | None] = {code: strand for strand, code in _STRAND_CODES.items()}
# Position kinds of ``part_flags``: the start's kind in bits 0-1, the end's in bits 2-3. OTHER: see ``rare``.
_POSITION_KINDS: dict[type, int] = {ExactPosition: 0, BeforePosition: 1, AfterPosition: 2}
_POSITION_CLASSES: tuple[type[ExactPosition], type[BeforePosition], type[AfterPosition]] = (
    ExactPosition, BeforePosition, AfterPosition)
OTHER_POSITION = 3
# Operator codes: a single part, a join or an order of parts; OTHER: see ``rare``.
_OPERATORS: tuple[str | None, ...] = (None, "join", "order")
OTHER_OPERATOR = 3
_INT64 = (-(2**63), 2**63 - 1)
_TABLE_ATTRIBUTE = "_gbdraw_feature_table"


class RegionPiece(NamedTuple):
    """Whole lines of a record's feature region (the lines after the feature table's start marker, up to the line
    that ends the table), as Biopython reads them, with where they are in the input. A region is read as pieces that
    follow each other in the input."""

    lines: list[str]  # decoded, line ends as ``\\n``, tab layout repaired
    starts: list[int]  # where each line starts in the input, in bytes, then where the last one ends


class FeatureBlockSource(Protocol):
    """Reads a feature's block (its key line to its last continuation line) again from the input: its lines with
    the feature table's tab repair on from the block's first line. A GenBank block that the region read parsed after
    an unindented line (with the repair off) comes back repaired."""

    def feature_block(self, offset: int, size: int) -> Iterable[RegionPiece]:
        """The lines of the input bytes ``offset`` to ``offset + size``, decoded, with the feature table's tab
        repair on from the first line."""
        ...


@dataclass(frozen=True, slots=True)
class LocationContext:
    """What Biopython's consumer knows of a record when it parses the record's feature locations."""

    expected_size: int | None  # the length the LOCUS or ID line states
    topology: str  # the "topology" annotation, "" when the header gives none
    seq_type: str  # the residue type of the LOCUS or ID line ("PROTEIN" in it: locations have no strand)

    @classmethod
    def of_consumer(cls, consumer: _FeatureConsumer) -> LocationContext:
        """The context of the record ``consumer`` has read the header of."""

        return cls(consumer._expected_size, consumer.data.annotations.get("topology", ""), consumer._seq_type)


@dataclass(frozen=True, eq=False, slots=True)
class FeatureTable:
    """The features of one record, one row each, in file order. Immutable: a copy is the table itself."""

    types: tuple[str, ...]  # type names, in the order they first appear
    type_index: NDArray[np.unsignedinteger]  # per row: index into ``types``
    first_part: NDArray[np.uint32]  # per row and one more: the row's parts are first_part[row]:first_part[row + 1]
    part_start: NDArray[np.int64]  # per part: 0-based start, as Biopython's int(position)
    part_end: NDArray[np.int64]  # per part: end (exclusive)
    part_strand: NDArray[np.int8]  # per part: 1, -1, 0, or 2 for None
    part_flags: NDArray[np.uint8]  # per part: start kind | end kind << 2 (exact 0, before 1, after 2, other 3)
    operator: NDArray[np.uint8]  # per row: single 0, join 1, order 2, other 3
    block_offset: NDArray[np.int64]  # per row: where the feature's text starts in the input, -1 for none
    block_size: NDArray[np.uint32]  # per row: its length in bytes
    rare: Mapping[int, Location]  # rows whose location the columns cannot rebuild: Biopython's object
    ids: tuple[str, ...] | None  # feature ids of tables built from features; None: the record's features hold them
    qualifiers: tuple[Qualifiers, ...] | None  # of tables built from features; None: the record's features hold them
    # (a flat-file region's or a GFF3 file's read)
    fmt: FlatFileFormat | None
    source: FeatureBlockSource | None

    def __len__(self) -> int:
        return len(self.operator)

    def __copy__(self) -> FeatureTable:
        return self

    def __deepcopy__(self, memo: dict[int, object]) -> FeatureTable:
        return self

    def __reduce__(self) -> tuple[Callable[[], None], tuple[()]]:
        # A pickle holds no table: its blocks are read from a file that may not exist where the pickle is loaded.
        # The record holds its features; a loaded record has no table, as one handed to a caller (OV-4077).
        return _no_table, ()


def _no_table() -> None:
    return None


# --- Writing rows -------------------------------------------------------------------------------------------------


def _position_column(position: object) -> tuple[int, int]:
    """A position as its column value and kind."""

    kind = _POSITION_KINDS.get(type(position), OTHER_POSITION)
    if isinstance(position, int) and _INT64[0] <= position <= _INT64[1]:
        return int(position), kind
    return 0, OTHER_POSITION


class FeatureColumns:
    """The columns of a table while its rows are written: a reader writes its rows here and ``finish`` makes the
    table."""

    def __init__(self) -> None:
        self.type_names: dict[str, int] = {}
        self.type_index = array("I")
        self.first_part = array("I", [0])
        self.part_start = array("q")
        self.part_end = array("q")
        self.part_strand = array("b")
        self.part_flags = array("B")
        self.operator = array("B")
        self.block_offset = array("q")
        self.block_size = array("I")
        self.rare: dict[int, Location] = {}

    def add(self, type_name: str, location: Location | None, block_offset: int = -1, block_size: int = 0) -> None:
        """Write one row of a location (``add_parts`` writes rows of exact parts). A location the columns cannot
        rebuild is kept as a copy (the caller's object may be changed)."""

        row = len(self.operator)
        self.type_index.append(self.type_names.setdefault(type_name, len(self.type_names)))
        self.block_offset.append(block_offset)
        self.block_size.append(block_size)
        if location is None:
            self.operator.append(0)
            self.first_part.append(len(self.part_start))
            return
        if type(location) is SimpleLocation:
            operator = 0
        elif type(location) is CompoundLocation and location.operator in _OPERATORS[1:]:
            operator = _OPERATORS.index(location.operator)
        else:
            operator = OTHER_OPERATOR
        rebuilt = operator != OTHER_OPERATOR
        for part in location.parts if isinstance(location, (SimpleLocation, CompoundLocation)) else ():
            start, start_kind = _position_column(part.start)
            end, end_kind = _position_column(part.end)
            self.part_start.append(start)
            self.part_end.append(end)
            self.part_strand.append(_STRAND_CODES[part.strand])
            self.part_flags.append(start_kind | end_kind << 2)
            rebuilt = rebuilt and type(part) is SimpleLocation and part.ref is None and part.ref_db is None and (
                OTHER_POSITION not in (start_kind, end_kind))
        self.operator.append(operator)
        self.first_part.append(len(self.part_start))
        if not rebuilt:
            self.rare[row] = copy.deepcopy(location)

    def add_parts(self, type_name: str, parts: Sequence[tuple[int, int, int | None]], joined: bool) -> None:
        """Write one row of exact parts ``(start, end, strand)``, no block; ``joined``: a join of the parts, else
        one part. A position beyond the columns' range is written as its location (``add``)."""

        low, high = _INT64
        for start, end, _ in parts:
            if not (low <= start <= high and low <= end <= high):
                locations = [SimpleLocation(start, end, strand) for start, end, strand in parts]
                self.add(type_name, CompoundLocation(locations, "join") if joined else locations[0])
                return
        self.type_index.append(self.type_names.setdefault(type_name, len(self.type_names)))
        self.block_offset.append(-1)
        self.block_size.append(0)
        for start, end, strand in parts:
            self.part_start.append(start)
            self.part_end.append(end)
            self.part_strand.append(_STRAND_CODES[strand])
            self.part_flags.append(0)
        self.operator.append(1 if joined else 0)
        self.first_part.append(len(self.part_start))

    def finish(self, *, ids: tuple[str, ...] | None, qualifiers: tuple[Qualifiers, ...] | None,
               fmt: FlatFileFormat | None, source: FeatureBlockSource | None) -> FeatureTable:
        type_dtype = np.uint16 if len(self.type_names) <= 2**16 else np.uint32
        return FeatureTable(
            types=tuple(self.type_names),
            type_index=_frozen(np.frombuffer(self.type_index, dtype=np.uint32).astype(type_dtype)),
            first_part=_frozen(np.frombuffer(self.first_part, dtype=np.uint32)),
            part_start=_frozen(np.frombuffer(self.part_start, dtype=np.int64)),
            part_end=_frozen(np.frombuffer(self.part_end, dtype=np.int64)),
            part_strand=_frozen(np.frombuffer(self.part_strand, dtype=np.int8)),
            part_flags=_frozen(np.frombuffer(self.part_flags, dtype=np.uint8)),
            operator=_frozen(np.frombuffer(self.operator, dtype=np.uint8)),
            block_offset=_frozen(np.frombuffer(self.block_offset, dtype=np.int64)),
            block_size=_frozen(np.frombuffer(self.block_size, dtype=np.uint32)),
            rare=MappingProxyType(self.rare),
            ids=ids,
            qualifiers=qualifiers,
            fmt=fmt,
            source=source,
        )


def _frozen(column: NDArray[np.generic]) -> NDArray[np.generic]:
    column.flags.writeable = False
    return column


def from_seq_features(features: Sequence[SeqFeature]) -> FeatureTable:
    """The table of ``features`` (a caller's own features). It keeps their qualifier dicts without copying them;
    ``seq_feature`` hands out copies."""

    columns = FeatureColumns()
    for feature in features:
        columns.add(str(feature.type), feature.location)
    return columns.finish(
        ids=tuple(str(feature.id) for feature in features),
        qualifiers=tuple(feature.qualifiers for feature in features),
        fmt=None,
        source=None,
    )


# --- Reading a feature region through Biopython's own feature-table loop -----------------------------------------

_SCANNERS: dict[FlatFileFormat, type[GenBankScanner] | type[EmblScanner]] = {
    "genbank": GenBankScanner, "embl": EmblScanner}


class _RegionHandle:
    """A feature region as the handle Biopython's feature-table loop reads: a blank first line (the loop skips it,
    so a block that starts with a line like the start marker is not skipped as one), the region's lines, then a
    sequence header, which ends the table."""

    def __init__(self, pieces: Iterable[RegionPiece], end: str) -> None:
        self._pieces = iter(pieces)
        self._end = end
        self._lines: Iterator[str] = iter(("\n",))  # the current piece's lines (first the blank line)
        self._base = -1  # the region's number of the current piece's first line
        self._count = 1  # the current piece's number of lines
        # Where the lines from the first one no block has taken yet start in the input, then where the last read
        # ends; ``_first`` is the region's number of the first of them.
        self._starts: list[int] = [0]
        self._first = 0
        self._next = 0  # the region's number of the line after the last block taken
        self.ended = False

    def readline(self) -> str:
        line = next(self._lines, "")
        return line or self._next_piece()

    def _next_piece(self) -> str:
        for piece in self._pieces:
            if not piece.lines:
                continue
            taken = self._next - self._first
            del self._starts[:taken]
            self._first = self._next
            self._starts[-1:] = piece.starts
            self._base += self._count
            self._count = len(piece.lines)
            self._lines = iter(piece.lines)
            return next(self._lines)
        if self.ended:
            return ""
        self.ended = True
        self._base += self._count
        self._count = 0
        return self._end

    def take_block(self, count: int) -> tuple[int, int]:
        """Where the block of ``count`` lines the loop has just read is (its first byte and its length in bytes); the
        loop has read one line past it, unless that was the end of the region."""

        stop = self._base + self._count - operator.length_hint(self._lines) - (0 if self.ended else 1)
        first, self._next = stop - count - self._first, stop
        start = self._starts[first]
        return start, self._starts[stop - self._first] - start


def _consumer(context: LocationContext) -> _FeatureConsumer:
    """Biopython's consumer as ``InsdcScanner.parse`` makes it, knowing the record's ``context``."""

    consumer = _FeatureConsumer(use_fuzziness=1, feature_cleaner=FeatureValueCleaner())
    consumer._expected_size = context.expected_size
    if context.topology:
        consumer.data.annotations["topology"] = context.topology
    consumer._seq_type = context.seq_type
    return consumer


class FlatRegion(NamedTuple):
    """A record's feature region, read: its table and its features, both from one parse of each feature."""

    table: FeatureTable
    features: list[SeqFeature]  # in file order, one per row: the objects Biopython's parse built


def from_flat_region(pieces: Iterable[RegionPiece], fmt: FlatFileFormat, context: LocationContext,
                     source: FeatureBlockSource) -> FlatRegion:
    """The table and the features of one record's feature region. Each feature's location and qualifiers are
    parsed as Biopython's ``SeqIO.parse`` parses them, with its warnings, once; the feature is the object that
    parse built, and the table keeps its location and block (``source`` reads the block again)."""

    columns = FeatureColumns()
    consumer = _consumer(context)
    features: list[SeqFeature] = []
    scanner = _SCANNERS[fmt](debug=0)
    handle = _RegionHandle(pieces, scanner.SEQUENCE_HEADERS[0] + "\n")
    parse_feature, take_block = scanner.parse_feature, handle.take_block
    parse_location, feature_qualifier, add_row = consumer.location, consumer.feature_qualifier, columns.add

    def take(feature_key: str, feature_lines: list[str]) -> None:
        # Biopython's loop hands each feature's lines here in place of ``parse_feature``; the feature is built as
        # ``InsdcScanner._feed_feature_table`` builds it.
        key, location, qualifiers = parse_feature(feature_key, feature_lines)
        type_name = canonical_feature_type(key)
        consumer._cur_feature = feature = SeqFeature(type=type_name)
        parse_location(location)
        for name, value in qualifiers:
            feature_qualifier(name, value if value is None else value.replace("\n", " "))
        add_row(type_name, feature.location, *take_block(len(feature_lines)))
        features.append(feature)

    scanner.parse_feature = take
    scanner.set_handle(handle)
    scanner.line = scanner.FEATURE_START_MARKERS[0]
    scanner.parse_features(skip=False)  # Biopython warns as it reads
    if not handle.ended:
        raise ValueError("a feature region holds a line that ends the feature table")
    return FlatRegion(columns.finish(ids=None, qualifiers=None, fmt=fmt, source=source), features)


# --- Reading rows -------------------------------------------------------------------------------------------------


def _location(table: FeatureTable, row: int) -> Location | None:
    if row in table.rare:
        return copy.deepcopy(table.rare[row])
    first, last = int(table.first_part[row]), int(table.first_part[row + 1])
    if first == last:
        return None
    parts = [
        SimpleLocation(
            _POSITION_CLASSES[int(table.part_flags[at]) & 3](int(table.part_start[at])),
            _POSITION_CLASSES[int(table.part_flags[at]) >> 2](int(table.part_end[at])),
            _STRANDS[int(table.part_strand[at])],
        )
        for at in range(first, last)
    ]
    operator = _OPERATORS[int(table.operator[row])]
    return parts[0] if operator is None else CompoundLocation(parts, operator)


def seq_feature(table: FeatureTable, row: int) -> SeqFeature:
    """The feature of ``row`` of a table built from features, a new object each time."""

    if not 0 <= row < len(table):
        raise IndexError(f"feature row {row} of a table of {len(table)} rows")
    if table.qualifiers is None:
        raise ValueError("a flat-file region's feature table keeps no qualifiers: its record holds the features")
    qualifiers = copy.deepcopy(table.qualifiers[row])
    feature = SeqFeature(_location(table, row), type=table.types[int(table.type_index[row])], qualifiers=qualifiers)
    if table.ids is not None:
        feature.id = table.ids[row]
    return feature


# --- The table of a record ----------------------------------------------------------------------------------------


def attach_feature_table(record: SeqRecord, table: FeatureTable) -> None:
    """Give ``record`` its feature table (the reader does, for each record it reads)."""

    setattr(record, _TABLE_ATTRIBUTE, table)


def drop_feature_table(record: SeqRecord) -> None:
    """Take the table away from ``record`` (a record handed to a public caller holds its features only)."""

    if hasattr(record, _TABLE_ATTRIBUTE):
        delattr(record, _TABLE_ATTRIBUTE)


def record_feature_table(record: SeqRecord) -> FeatureTable:
    """The feature table the reader gave ``record``."""

    table = getattr(record, _TABLE_ATTRIBUTE, None)
    if not isinstance(table, FeatureTable):
        raise LookupError(f"Record {record.id!r} has no feature table: only records gbdraw's flat-file and GFF3 "
                          "readers return have one.")
    return table


# --- The GFF3 rows a record's table cannot hold --------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class Gff3RowLeftOut:
    """A GFF3 row its record leaves out: its start is past its end, so no location holds it (Biopython refuses one);
    or, with ``other_sequence``, its Parent is on this record and its own sequence has no sequence data."""

    feature_type: str  # column 3, in the INSDC spelling (``canonical_feature_type``)
    start: str  # columns 4 and 5, as written (as numbers for a row of another sequence)
    end: str
    row_id: str | None  # the first value of its ID attribute
    other_sequence: str | None = None  # the row's own sequence ("." for none) when it is not this record's


class Gff3RowOfParentElsewhere(NamedTuple):
    """A row of a GFF3 record made only for rows whose Parent is on another record, and that record's id."""

    parent_record: str | None
    row: Gff3RowLeftOut


# The GFF3 rows a record leaves out (``Gff3RowLeftOut``), in file order: the GFF3 reader keeps them on the record, and
# the fitted record and every crop of it carry them, so the input summary names them once per record on every
# surface. It lives only in memory: no writer saves an annotation whose key starts with ``gbdraw_``.
GFF3_ROWS_LEFT_OUT_ANNOTATION = "gbdraw_gff3_rows_left_out"


def gff3_rows_left_out(record: SeqRecord) -> tuple[Gff3RowLeftOut, ...]:
    """The GFF3 rows ``record`` leaves out (``GFF3_ROWS_LEFT_OUT_ANNOTATION``); none for another reader's record."""

    carried = record.annotations.get(GFF3_ROWS_LEFT_OUT_ANNOTATION, ())
    if isinstance(carried, tuple) and all(isinstance(item, Gff3RowLeftOut) for item in carried):
        return carried
    return ()

