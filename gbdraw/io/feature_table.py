"""A record's features as one compact table, read from the feature table of a GenBank, DDBJ or EMBL record.

A ``FeatureTable`` holds one row per feature in file order: the feature type
(an index into the record's type names), the location as columns of parts
(positions, strand, position kinds, operator), and where the feature's text
starts and ends in the input (its block). It keeps no qualifiers and no
``SeqFeature`` objects: ``seq_feature(table, row)`` builds the feature of a row
when asked, its location from the columns and its qualifiers from the block,
which a ``FeatureBlockSource`` reads again.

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
import warnings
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

from gbdraw.exceptions import ParseError
from gbdraw.io.input_text import FlatFileFormat, canonical_feature_type

__all__ = [
    "FeatureBlockSource",
    "FeatureTable",
    "FlatRegion",
    "LocationContext",
    "RegionPiece",
    "attach_feature_table",
    "drop_feature_table",
    "from_flat_region",
    "from_seq_features",
    "record_feature_table",
    "seq_feature",
]

Qualifiers = dict[str, list[str]]
ParsedQualifiers = list[tuple[str, "str | None"]]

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
    repair: list[bool]  # GenBank: the tab repair was on as each line was read (an unindented line turns it off)


class FeatureBlockSource(Protocol):
    """Reads a feature's block (its key line to its last continuation line) again, as the region gave it."""

    def feature_block(self, offset: int, size: int, *, repair: bool) -> Iterable[RegionPiece]:
        """The lines of the input bytes ``offset`` to ``offset + size``, decoded and repaired as the region was, the
        GenBank tab repair starting ``on`` when ``repair`` is true."""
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
    parent: NDArray[np.int32]  # per row: the parent row, -1 for none (always -1 for GenBank and EMBL)
    block_offset: NDArray[np.int64]  # per row: where the feature's text starts in the input, -1 for none
    block_size: NDArray[np.uint32]  # per row: its length in bytes
    rare: Mapping[int, Location]  # rows whose location the columns cannot rebuild: Biopython's object
    repair_off: frozenset[int]  # GenBank rows whose block starts while the tab repair is off
    ids: tuple[str, ...] | None  # feature ids of tables built from features; None: Biopython's default id
    qualifiers: tuple[Qualifiers, ...] | None  # qualifiers of tables built from features; None: read from blocks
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


class _Columns:
    """The columns of a table while its rows are written."""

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
        self.repair_off: list[int] = []

    def add(self, type_name: str, location: Location | None, block_offset: int = -1, block_size: int = 0,
            *, repair: bool = True) -> None:
        """Write one row: the one place a location becomes columns."""

        row = len(self.operator)
        self.type_index.append(self.type_names.setdefault(type_name, len(self.type_names)))
        self.block_offset.append(block_offset)
        self.block_size.append(block_size)
        if not repair:
            self.repair_off.append(row)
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
            self.rare[row] = location

    def finish(self, *, ids: tuple[str, ...] | None, qualifiers: tuple[Qualifiers, ...] | None,
               fmt: FlatFileFormat | None, source: FeatureBlockSource | None) -> FeatureTable:
        rows = len(self.operator)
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
            parent=_frozen(np.full(rows, -1, dtype=np.int32)),
            block_offset=_frozen(np.frombuffer(self.block_offset, dtype=np.int64)),
            block_size=_frozen(np.frombuffer(self.block_size, dtype=np.uint32)),
            rare=MappingProxyType(self.rare),
            repair_off=frozenset(self.repair_off),
            ids=ids,
            qualifiers=qualifiers,
            fmt=fmt,
            source=source,
        )


def _frozen(column: NDArray[np.generic]) -> NDArray[np.generic]:
    column.flags.writeable = False
    return column


def from_seq_features(features: Sequence[SeqFeature]) -> FeatureTable:
    """The table of ``features`` (a caller's own features). It keeps their qualifier dicts and rare locations
    without copying them; ``seq_feature`` hands out copies."""

    columns = _Columns()
    for feature in features:
        columns.add(str(feature.type), feature.location)
    return columns.finish(
        ids=tuple(str(feature.id) for feature in features),
        qualifiers=tuple(feature.qualifiers for feature in features),
        fmt=None,
        source=None,
    )


# --- Reading a feature region through Biopython's own feature-table loop -----------------------------------------

class _Block(NamedTuple):
    """Where a feature's block is in the input."""

    offset: int  # its first byte
    size: int  # its length, in bytes
    repair: bool  # the repair state its first line was read in (``RegionPiece.repair``)


FeatureSink = Callable[[str, str, ParsedQualifiers, _Block], None]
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
        # Where the lines from the first one no block has taken yet start in the input, then where the last read ends,
        # and the repair state each was read in; ``_first`` is the region's number of the first of them.
        self._starts: list[int] = [0]
        self._repair: list[bool] = []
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
            del self._starts[:taken], self._repair[:taken]
            self._first = self._next
            self._starts[-1:] = piece.starts
            self._repair += piece.repair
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

    def take_block(self, count: int) -> _Block:
        """Where the block of ``count`` lines the loop has just read is; it has read one line past it, unless that
        was the end of the region."""

        stop = self._base + self._count - operator.length_hint(self._lines) - (0 if self.ended else 1)
        first, self._next = stop - count - self._first, stop
        start = self._starts[first]
        return _Block(start, self._starts[stop - self._first] - start, self._repair[first])


def _scan_region(pieces: Iterable[RegionPiece], fmt: FlatFileFormat, sink: FeatureSink) -> None:
    """Split a feature region into features with Biopython's loop; ``sink`` gets each feature's key, location
    text, qualifiers (Biopython's ``parse_feature``) and block, in file order. Biopython warns as it reads."""

    scanner = _SCANNERS[fmt](debug=0)
    handle = _RegionHandle(pieces, scanner.SEQUENCE_HEADERS[0] + "\n")
    parse_feature = scanner.parse_feature

    def take(feature_key: str, feature_lines: list[str]) -> None:
        key, location, qualifiers = parse_feature(feature_key, feature_lines)
        sink(key, location, qualifiers, handle.take_block(len(feature_lines)))

    scanner.parse_feature = take
    scanner.set_handle(handle)
    scanner.line = scanner.FEATURE_START_MARKERS[0]
    scanner.parse_features(skip=False)
    if not handle.ended:
        raise ValueError("a feature region holds a line that ends the feature table")


def _consumer(context: LocationContext | None = None) -> _FeatureConsumer:
    """Biopython's consumer as ``InsdcScanner.parse`` makes it, knowing the record's ``context``."""

    consumer = _FeatureConsumer(use_fuzziness=1, feature_cleaner=FeatureValueCleaner())
    if context is not None:
        consumer._expected_size = context.expected_size
        if context.topology:
            consumer.data.annotations["topology"] = context.topology
        consumer._seq_type = context.seq_type
    return consumer


def _feed_qualifiers(consumer: _FeatureConsumer, feature: SeqFeature, qualifiers: ParsedQualifiers) -> None:
    """Give ``feature`` its qualifiers as ``InsdcScanner._feed_feature_table`` does."""

    consumer._cur_feature = feature
    for key, value in qualifiers:
        consumer.feature_qualifier(key, value if value is None else value.replace("\n", " "))


class FlatRegion(NamedTuple):
    """A record's feature region, read: its table and its features, both from one parse of each feature."""

    table: FeatureTable
    features: list[SeqFeature]  # in file order, one per row: the objects Biopython's parse built


def from_flat_region(pieces: Iterable[RegionPiece], fmt: FlatFileFormat, context: LocationContext,
                     source: FeatureBlockSource) -> FlatRegion:
    """The table and the features of one record's feature region. Each feature's location and qualifiers are
    parsed as Biopython's ``SeqIO.parse`` parses them, with its warnings, once; the feature is the object that
    parse built, the table keeps its location and block, and ``seq_feature`` reads a row's qualifiers from
    ``source`` when asked."""

    columns = _Columns()
    consumer = _consumer(context)
    features: list[SeqFeature] = []

    def add(key: str, location: str, qualifiers: ParsedQualifiers, block: _Block) -> None:
        feature = SeqFeature(type=canonical_feature_type(key))
        consumer._cur_feature = feature
        consumer.location(location)
        _feed_qualifiers(consumer, feature, qualifiers)
        row = len(columns.operator)
        columns.add(feature.type, feature.location, block.offset, block.size, repair=block.repair)
        if row in columns.rare:  # the table keeps its own copy: the feature handed out may be changed
            columns.rare[row] = copy.deepcopy(feature.location)
        features.append(feature)

    _scan_region(pieces, fmt, add)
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


def _block_qualifiers(table: FeatureTable, row: int) -> Qualifiers:
    """The qualifiers of a row read from its block, as Biopython read them; its warnings were given when the table
    was built, so they are not given again."""

    if table.source is None or table.fmt is None:
        raise ValueError("a feature table without qualifiers or a block source")
    offset, size = int(table.block_offset[row]), int(table.block_size[row])
    pieces = table.source.feature_block(offset, size, repair=row not in table.repair_off)
    feature = SeqFeature()
    found: list[ParsedQualifiers] = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _scan_region(pieces, table.fmt, lambda key, location, qualifiers, block: found.append(qualifiers))
        if len(found) != 1:
            raise ParseError(f"The feature text at byte {offset} of the input no longer holds one feature; "
                             "was the file changed while it was read?")
        _feed_qualifiers(_consumer(), feature, found[0])
    qualifiers: Qualifiers = feature.qualifiers
    return qualifiers


def seq_feature(table: FeatureTable, row: int) -> SeqFeature:
    """The feature of ``row``, a new object each time."""

    if not 0 <= row < len(table):
        raise IndexError(f"feature row {row} of a table of {len(table)} rows")
    qualifiers = copy.deepcopy(table.qualifiers[row]) if table.qualifiers is not None else _block_qualifiers(table, row)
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
        raise LookupError(f"Record {record.id!r} has no feature table: only records gbdraw's flat-file reader "
                          "returns have one.")
    return table
