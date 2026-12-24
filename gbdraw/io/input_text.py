"""The text the parsers read from an input file, and the feature types they give.

GenBank, DDBJ and EMBL flat files are read with Biopython, GFF3 with BCBio-GFF.
Some writers lay out lines those parsers refuse or misread; this module is the one
owner of the repairs made to the text before they read it, and of the feature-type
spelling after they read it. A line that needs no repair reaches the parser as
written, so the text is streamed, never held twice. An input file may be
gzip-compressed, whatever its name: ``open_input_text`` and ``read_input_bytes``
expand one, told by its first two bytes, and every reader opens its file there;
the record sequence reader opens its files with ``open_input_bytes``, and reads a
gzip one at offsets through the points :class:`GzipExpansion` gives.
:class:`GzipExpansion` is the one expansion of a gzip input: its members, its
trailers, the zeros that may follow a member, and what it refuses, as Python's
``gzip`` module reads them. A gzip input expands to at most
``MAX_EXPANDED_INPUT_BYTES``: a small file can hold gigabytes, so reading stops
past the cap and names the file. A plain file has no cap.
"""

from __future__ import annotations

import codecs
import gzip
import io
import itertools
import locale
import os
import re
import struct
import zlib
from collections.abc import Callable, Iterator
from os import PathLike
from typing import IO, TYPE_CHECKING, Literal, NamedTuple, TextIO, TypeVar

from Bio.SeqFeature import SeqFeature

from gbdraw.exceptions import CopiedInputError, InputFileError

if TYPE_CHECKING:
    from _typeshed import WriteableBuffer

FlatFileFormat = Literal["genbank", "embl"]
FLAT_FILE_FORMAT_NAMES: dict[FlatFileFormat, str] = {"genbank": "GenBank", "embl": "EMBL"}

_BYTE_ORDER_MARK = "\ufeff"
# A GenBank record starts at a LOCUS line, an EMBL record at an ID line.
_EMBL_RECORD_START = "ID   "
# Geneious writes the sequence name, spaces included, as the LOCUS name.
_LOCUS_NAME_AND_LENGTH = re.compile(r"^(LOCUS +)(\S.*?)( +\d+ (?:bp|aa)\b.*)$", re.DOTALL)
# Feature-table columns: the key starts at column 6, a qualifier or location at column 22.
_FEATURE_KEY_INDENT = 5
_FEATURE_QUALIFIER_INDENT = 21
_FEATURE_KEY_AND_LOCATION = re.compile(r"^(\S+)[ \t]+(.*)$", re.DOTALL)
# GenBank: the feature table runs from FEATURES to the first line that starts in column 1.
# EMBL: every feature-table line starts with FT.
_GENBANK_FEATURES = "FEATURES"
_EMBL_FEATURE_LINE = "FT"
# A line of text whose lines end in "\n" (the last may have no ending).
_LINE = re.compile(r"[^\n]*\n|[^\n]+\Z")

# INSDC feature keys (Feature Table Definition, section 7.2). GFF3 writers and some
# GenBank writers spell them in another case (`cds`, `trna`); the readers give each
# feature the INSDC spelling, so type filters, colours and legends find it.
_INSDC_FEATURE_KEYS = (
    "assembly_gap", "C_region", "CDS", "centromere", "D-loop", "D_segment", "exon", "gap",
    "gene", "iDNA", "intron", "J_segment", "mat_peptide", "misc_binding", "misc_difference",
    "misc_feature", "misc_recomb", "misc_RNA", "misc_structure", "mobile_element",
    "modified_base", "mRNA", "ncRNA", "N_region", "old_sequence", "operon", "oriT",
    "polyA_site", "precursor_RNA", "prim_transcript", "primer_bind", "propeptide",
    "protein_bind", "regulatory", "repeat_region", "rep_origin", "rRNA", "S_region",
    "sig_peptide", "source", "stem_loop", "STS", "telomere", "tmRNA", "transit_peptide",
    "tRNA", "unsure", "V_region", "V_segment", "variation", "3'UTR", "5'UTR",
)
_CANONICAL_FEATURE_TYPES = {key.lower(): key for key in _INSDC_FEATURE_KEYS}

# A gzip stream starts with these two bytes (RFC 1952), whatever the file is named.
GZIP_SIGNATURE = b"\x1f\x8b"
# What reading a gzip stream that is cut off or damaged raises, beside the
# ValueError (UnicodeDecodeError) a plain file raises; BadGzipFile is an OSError.
# A reader spreads it into its except tuple: ``except (ValueError, *GZIP_ERRORS)``.
GZIP_ERRORS = (EOFError, zlib.error, gzip.BadGzipFile)

# The most bytes a gzip input file expands to (2 GiB). The Web reads it from the
# generated contracts; its Session caps are separate constants in session-file.js.
MAX_EXPANDED_INPUT_BYTES = 2 * 1024 * 1024 * 1024
_MIB = 1024 * 1024
# Expanded bytes are buffered 128 KiB at a time: with the default 8 KiB, lines read slower than gzip.open's.
_READ_CHUNK = 128 * 1024
# Compressed bytes are read 64 KiB at a time: a read that stops inside them passes the rest to zlib again.
_COMPRESSED_CHUNK = 64 * 1024
# The header flags of a gzip member (RFC 1952) whose fields Python's gzip module reads past.
_FEXTRA, _FNAME, _FCOMMENT, _FHCRC = 4, 8, 16, 2
_CUT_OFF = "Compressed file ended before the end-of-stream marker was reached"

_Read = TypeVar("_Read")


class GzipPoint(NamedTuple):
    """A place in a gzip file's expansion where reading may start again (:meth:`GzipExpansion.point`).

    ``compressed`` is the offset of the next compressed byte to read, counted by the
    expansion, never asked of the file; ``expanded`` the bytes expanded before it.
    Within a member, ``inflate`` is the state of its deflate stream there (a copy of
    about 37 KiB), ``crc`` and ``member_bytes`` its check so far; at a member's start
    ``inflate`` is ``None``.
    """

    compressed: int
    expanded: int
    inflate: zlib._Decompress | None
    crc: int
    member_bytes: int


GZIP_START = GzipPoint(0, 0, None, 0, 0)


class ExpandedSizeError(InputFileError, CopiedInputError):
    """A gzip input file refused because it expands past ``limit`` bytes; the message names it ``name`` (the path
    given), ``inputName`` by its file name, as the Web names it (PD-OI-116; the Web error context cuts it,
    ``error_adapter.INPUT_NAME_CHARACTERS``). A copy is named by the name it was given (``given_input_names``)."""

    source_path: str

    def __init__(self, name: str, limit: int, *, source_path: str) -> None:
        super().__init__(
            f"{name}: this gzip file expands to more than {limit / _MIB:g} MiB "
            f"({limit:,} bytes), the most gbdraw reads. Decompress it and give the plain file.",
            diagnostic={
                "code": "INPUT_UNREADABLE", "reason": "GZIP_EXPANDED_SIZE", "limit": limit // _MIB,
                "inputName": os.path.basename(name),
            },
        )
        self.limit = limit
        self.source_path = source_path

    def with_name(self, name: str) -> ExpandedSizeError:
        named = ExpandedSizeError(name, self.limit, source_path=self.source_path)
        named.diagnostic = {**(self.diagnostic or {}), "inputName": os.path.basename(name)}
        return named


class GzipExpansion:
    """The expanded bytes of a gzip file, in order, from a point of its expansion: the one gzip expansion.

    ``read`` gives the compressed bytes from ``start.compressed`` on, in order. Members,
    trailers, zero padding and refusals are those of Python's ``gzip`` module: a file cut
    off raises ``EOFError``, a damaged stream ``zlib.error``, a wrong check or a member
    that is not gzip ``gzip.BadGzipFile``, with the module's messages. ``limit``
    (``MAX_EXPANDED_INPUT_BYTES``, or ``None``) refuses only a byte past it that a reader
    asks for (``ExpandedSizeError``). ``verify`` False skips the trailer checks, for a
    read of bytes an earlier expansion of the same file checked.
    """

    def __init__(
        self, read: Callable[[int], bytes], path: str, *, start: GzipPoint = GZIP_START,
        limit: int | None = None, verify: bool = True,
    ) -> None:
        self._read = read
        self._path = path
        self._limit = limit
        self._verify = verify
        self._pushed = b""  # compressed bytes read past the end of a member, read again before the file
        self._compressed = start.compressed  # the offset of the next compressed byte the file gives
        self.expanded = start.expanded
        self._inflate = None if start.inflate is None else start.inflate.copy()
        self._crc = start.crc
        self._member_bytes = start.member_bytes
        self._clean = True  # all compressed bytes given to zlib were taken and it holds no output back

    def point(self) -> GzipPoint | None:
        """Where the expansion is, when it can start again there (else ``None``): a copy of its state."""

        if self._pushed or not self._clean or (self._inflate is not None and self._inflate.eof):
            return None
        return GzipPoint(
            self._compressed, self.expanded, None if self._inflate is None else self._inflate.copy(),
            self._crc, self._member_bytes,
        )

    def read(self, size: int) -> bytes:
        """The next expanded bytes, at least one and at most ``size`` (``b""`` at the end)."""

        if self._limit is not None:
            room = self._limit - self.expanded
            if room <= 0:  # a read at the limit asks for one more byte and refuses when it exists
                if self._next(1):
                    raise ExpandedSizeError(self._path, self._limit, source_path=self._path)
                return b""
            size = min(size, room)
        return self._next(size)

    def _take(self, size: int) -> bytes:
        """Up to ``size`` compressed bytes: those read past a member's end first, as ``gzip``'s padded file gives them."""

        data, self._pushed = self._pushed[:size], self._pushed[size:]
        if len(data) < size:
            more = self._read(size - len(data))
            self._compressed += len(more)
            data += more
        return data

    def _exact(self, size: int) -> bytes:
        data = self._take(size)
        while len(data) < size:
            more = self._take(size - len(data))
            if not more:
                raise EOFError(_CUT_OFF)
            data += more
        return data

    def _header(self) -> bool:
        """Read past a member's header (``gzip``'s rule); ``False`` at the end of the file."""

        magic = self._take(2)
        if magic == b"":
            return False
        if magic != GZIP_SIGNATURE:
            raise gzip.BadGzipFile("Not a gzipped file (%r)" % magic)
        method, flag = struct.unpack("<BBIxx", self._exact(8))[:2]
        if method != 8:
            raise gzip.BadGzipFile("Unknown compression method")
        if flag & _FEXTRA:
            self._exact(struct.unpack("<H", self._exact(2))[0])
        for field in (_FNAME, _FCOMMENT):
            if flag & field:
                while (byte := self._take(1)) and byte != b"\0":
                    pass
        if flag & _FHCRC:
            self._exact(2)
        return True

    def _end_member(self) -> None:
        """Check a member's trailer and pass over the zeros after it (``gzip``'s rule)."""

        crc, size = struct.unpack("<II", self._exact(8))
        if self._verify and crc != self._crc:
            raise gzip.BadGzipFile("CRC check failed %s != %s" % (hex(crc), hex(self._crc)))
        if self._verify and size != (self._member_bytes & 0xFFFFFFFF):
            raise gzip.BadGzipFile("Incorrect length of data produced")
        while (byte := self._take(1)) == b"\0":
            pass
        self._pushed = byte + self._pushed
        self._inflate = None

    def _next(self, size: int) -> bytes:
        while True:
            if self._inflate is not None and self._inflate.eof:
                self._end_member()
            if self._inflate is None:
                self._crc, self._member_bytes = 0, 0
                if not self._header():
                    return b""
                self._inflate = zlib.decompressobj(wbits=-zlib.MAX_WBITS)
            compressed = self._inflate.unconsumed_tail or self._take(_COMPRESSED_CHUNK)
            data = self._inflate.decompress(compressed, size)
            self._clean = not self._inflate.unconsumed_tail and len(data) < size
            if self._inflate.eof:
                self._pushed = self._inflate.unused_data + self._pushed
            if data:
                break
            if not compressed:
                raise EOFError(_CUT_OFF)
        if self._verify:
            self._crc = zlib.crc32(data, self._crc)
        self._member_bytes += len(data)
        self.expanded += len(data)
        return data


class _CappedExpansion(io.RawIOBase):
    """A gzip file's expansion (:class:`GzipExpansion`) as a raw file: ``open_input_text`` and ``read_input_bytes``
    read through it, so both stop at the same count."""

    def __init__(self, path: str | PathLike[str], limit: int | None) -> None:
        super().__init__()
        self._file = open(path, "rb")
        self._expansion = GzipExpansion(self._file.read, os.fspath(path), limit=limit)

    def readable(self) -> bool:
        return True

    def readinto(self, buffer: WriteableBuffer) -> int:
        view = memoryview(buffer).cast("B")
        data = self._expansion.read(len(view))
        view[: len(data)] = data
        return len(data)

    def close(self) -> None:
        if not self.closed:
            self._file.close()
        super().close()


def _expanded_gzip(path: str | PathLike[str], capped: bool) -> io.BufferedReader:
    return io.BufferedReader(_CappedExpansion(path, MAX_EXPANDED_INPUT_BYTES if capped else None), buffer_size=_READ_CHUNK)


def open_input_bytes(path: str | PathLike[str]) -> IO[bytes]:
    """An input file opened for its bytes, unbuffered: read in order, or at offsets.

    The record sequence reader (:mod:`gbdraw.io.record_sequences`) opens its files
    here, and expands a gzip one with :class:`GzipExpansion`.
    """

    return open(path, "rb", buffering=0)


def is_gzip_file(path: str | PathLike[str]) -> bool:
    """Whether the file starts with the gzip signature; its name does not count."""

    with open(path, "rb") as handle:
        return handle.read(len(GZIP_SIGNATURE)) == GZIP_SIGNATURE


def open_input_text(
    path: str | PathLike[str],
    *,
    encoding: str = "utf-8",
    newline: str | None = None,
    capped: bool = True,
) -> TextIO:
    """An input file opened as text, expanded when it is gzip-compressed.

    Every reader of an input file (sequence, annotation, table, depth, Session)
    opens it here, so a gzip file reads wherever a plain one does, streamed as a
    plain one is. Reading a gzip stream that is cut off or damaged raises one of
    ``GZIP_ERRORS``; reading past ``MAX_EXPANDED_INPUT_BYTES`` of it raises an
    ``InputFileError`` that names the file. A Session file opts out with
    ``capped=False``: its cap is the Web's. A sequence or annotation file is read
    through :func:`read_sequence_text` instead.
    """

    if is_gzip_file(path):
        return io.TextIOWrapper(_expanded_gzip(path, capped), encoding=encoding, newline=newline)
    return open(path, "r", encoding=encoding, newline=newline)


def read_sequence_text(path: str | PathLike[str], read: Callable[[Iterator[str]], _Read]) -> _Read:
    """What ``read`` makes of the lines (:func:`text_lines`) of a GenBank, EMBL, GFF3 or FASTA file.

    The file is read as UTF-8. One that is not UTF-8 is read again in the
    locale's encoding, so a file a Windows editor saved in its code page (cp1252,
    cp932) still reads there. Where the locale is UTF-8 (Linux, macOS, the Web)
    the UTF-8 error stands. ``read`` takes every line it needs before it returns.
    """

    def read_in(encoding: str) -> _Read:
        with open_input_text(path, encoding=encoding) as handle:
            return read(text_lines(handle))

    return in_sequence_encoding(read_in)


def in_sequence_encoding(read: Callable[[str], _Read]) -> _Read:
    """``read("utf-8")``, else, when that meets text that is not UTF-8, ``read`` in the locale's encoding.

    The one rule of the encoding a sequence or annotation file is read in
    (:func:`read_sequence_text`, :mod:`gbdraw.io.record_sequences`).
    """

    try:
        return read("utf-8")
    except UnicodeDecodeError:
        encoding = locale.getpreferredencoding(False)
        if codecs.lookup(encoding).name == "utf-8":
            raise
        return read(encoding)


def read_input_bytes(path: str | PathLike[str]) -> bytes:
    """The bytes of an input file, expanded when it is gzip-compressed (see ``open_input_text``)."""

    if is_gzip_file(path):
        with _expanded_gzip(path, capped=True) as handle:
            return handle.read()
    with open(path, "rb") as handle:
        return handle.read()


def flat_file_format(first_line: str) -> FlatFileFormat:
    """The flat-file format a file's first non-blank line names: EMBL for an ID line, else GenBank/DDBJ."""

    return "embl" if first_line.startswith(_EMBL_RECORD_START) else "genbank"


def canonical_feature_type(feature_type: str) -> str:
    """The INSDC spelling of a feature key written in another case; any other type as written."""

    return _CANONICAL_FEATURE_TYPES.get(feature_type.lower(), feature_type)


def canonicalize_feature_types(features: list[SeqFeature]) -> None:
    """Give every feature, nested ones included, the INSDC spelling of its type, in place."""

    for feature in features:
        feature.type = canonical_feature_type(str(feature.type))
        sub_features = getattr(feature, "sub_features", None)
        if sub_features:
            canonicalize_feature_types(sub_features)


def _feature_table_line(body: str) -> str:
    """A feature-table line whose layout columns hold tabs, laid out with spaces.

    A tab inside a qualifier value stays: only the indentation, and the gap between
    a feature key and its location, are layout.
    """

    text = body.lstrip(" \t")
    indent = body[: len(body) - len(text)]
    if text.startswith("/") or len(indent.expandtabs(8)) >= _FEATURE_QUALIFIER_INDENT:
        return " " * _FEATURE_QUALIFIER_INDENT + text if "\t" in indent else body
    key_and_location = _FEATURE_KEY_AND_LOCATION.match(text)
    if key_and_location is None:
        return body
    key, location = key_and_location.groups()
    gap = text[len(key): len(text) - len(location)]
    if "\t" not in indent and "\t" not in gap:
        return body
    return " " * _FEATURE_KEY_INDENT + key.ljust(_FEATURE_QUALIFIER_INDENT - _FEATURE_KEY_INDENT - 1) + " " + location


def _locus_line(line: str) -> str:
    """A LOCUS line whose name holds spaces, with each run of them written as one underscore."""

    match = _LOCUS_NAME_AND_LENGTH.match(line)
    if match is None or not any(character.isspace() for character in match.group(2)):
        return line
    prefix, name, rest = match.groups()
    return prefix + "_".join(name.split()) + rest


class FlatLineRepair:
    """The repairs Biopython needs in a flat file's lines, line after line: the one owner of the rule.

    GenBank: a LOCUS line's spaced name, and the tab layout of the feature table,
    which is repaired from a ``FEATURES`` line to the next line that starts with
    neither a space nor a tab (an empty line keeps the repair on, OV-4076) or a
    LOCUS line. EMBL: the tab layout of every ``FT`` line. One repairer follows one
    run of lines in order; ``on`` tells whether the tab repair applies to the next
    line (always for EMBL).
    """

    def __init__(self, fmt: FlatFileFormat, *, on: bool = False) -> None:
        self.fmt = fmt
        self.on = on or fmt == "embl"

    def line(self, line: str) -> str:
        """One line (its ending ``\\n``, or none at the end of the text), repaired."""

        if self.fmt == "embl":
            if "\t" in line and line.startswith(_EMBL_FEATURE_LINE):
                line = _EMBL_FEATURE_LINE + _feature_table_line("  " + line[2:])[2:]
        elif line.startswith("LOCUS"):
            self.on = False
            line = _locus_line(line)
        elif line.startswith(_GENBANK_FEATURES):
            self.on = True
        elif self.on:
            if line[:1] not in (" ", "\t", "\n"):
                self.on = False
            elif "\t" in line:
                line = _feature_table_line(line)
        return line

    def piece(self, piece: str) -> str:
        """Whole lines, repaired. Lines that start with a space and hold no tab are left as they are and leave the
        state as it is, so a piece of only such lines (a feature table or header continuations read as one block)
        passes whole."""

        if _left_as_they_are(piece):
            return piece
        if piece.count("\n") > 1:
            return "".join(self.line(line) for line in _LINE.findall(piece))
        return self.line(piece)

    def lines(self, piece: str) -> tuple[list[str], list[bool]]:
        """The lines of ``piece`` (whole lines), repaired as :meth:`piece` repairs them, and whether the tab repair
        was on as each was read."""

        lines = _LINE.findall(piece)
        if _left_as_they_are(piece):
            return lines, [self.on] * len(lines)
        states: list[bool] = []
        for at, line in enumerate(lines):
            states.append(self.on)
            lines[at] = self.line(line)
        return lines, states


def _left_as_they_are(piece: str) -> bool:
    """Whether every line of ``piece`` starts with a space and none holds a tab: :class:`FlatLineRepair` leaves such
    lines, and its state, as they are."""

    return piece[:1] == " " and "\t" not in piece and piece.count("\n ") >= piece.count("\n", 0, len(piece) - 1)


def _gff3_attributes(column: str) -> str:
    """GFF3 attributes with the spaces around each ``;`` removed.

    BCBio-GFF splits the attribute column at ``" ; "`` when it holds one, else at
    ``";"``, so a column that mixes ``"; "`` and ``" ; "`` (exonerate) stops it with
    an AssertionError. In GFF3 a ``;`` always separates attributes: a value writes
    one as ``%3B``.
    """

    if " ;" not in column or "=" not in column.split(";", 1)[0]:
        return column
    return ";".join(part.strip() for part in column.split(";"))


def _normalized_gff3_lines(lines: Iterator[str]) -> Iterator[str]:
    for line in lines:
        if line.startswith("##FASTA"):
            yield line
            yield from lines
            return
        if not line.startswith("#") and line.count("\t") >= 8:
            columns = line.rstrip("\r\n").split("\t")
            attributes = _gff3_attributes(columns[8])
            if attributes != columns[8]:
                columns[8] = attributes
                line = "\t".join(columns) + "\n"
        yield line


def text_lines(handle: TextIO) -> Iterator[str]:
    """The lines of an open text file, without a UTF-8 byte order mark at its start (OV-2354).

    A file opened as UTF-8 keeps the mark as U+FEFF. Biopython reads it as text
    before the first record and skips that record, its FASTA reader skips the
    first entry, and BCBio-GFF reads it into the first line. Every reader of an
    input file reads its lines here first.
    """

    lines = iter(handle.readline, "")
    first = next(lines, "")
    if first:
        yield first.removeprefix(_BYTE_ORDER_MARK)
        yield from lines


class LineStream:
    """A read-only text handle over pieces of text, as Biopython and BCBio-GFF read one.

    A piece is a line, or whole lines (each ending in ``\\n``): the lines of a piece
    are split at once, so a reader takes each of them from a list.
    """

    def __init__(self, pieces: Iterator[str]) -> None:
        self._pieces = iter(pieces)
        self._lines: Iterator[str] = iter(())

    def __iter__(self) -> Iterator[str]:
        yield from self._lines
        for piece in self._pieces:
            if piece.count("\n") > 1:
                self._lines = iter(_LINE.findall(piece))
                yield from self._lines
            elif piece:
                yield piece

    def __next__(self) -> str:
        line = self.readline()
        if not line:
            raise StopIteration
        return line

    def readline(self) -> str:
        line = next(self._lines, "")
        if line:
            return line
        for piece in self._pieces:
            if piece.count("\n") > 1:
                self._lines = iter(_LINE.findall(piece))
                return next(self._lines)
            if piece:
                return piece
        return ""

    def read(self, size: int = -1) -> str:
        if size == 0:  # Biopython reads nothing to tell a text handle from a binary one.
            return ""
        if size < 0:
            return "".join(itertools.chain(self._lines, self._pieces))
        raise io.UnsupportedOperation("read(size) of a line stream")


def gff3_stream(lines: Iterator[str]) -> LineStream:
    """The GFF3 text BCBio-GFF reads from ``lines``: mixed attribute separators repaired."""

    return LineStream(_normalized_gff3_lines(lines))


__all__ = [
    "ExpandedSizeError",
    "FLAT_FILE_FORMAT_NAMES",
    "FlatFileFormat",
    "FlatLineRepair",
    "GZIP_ERRORS",
    "GZIP_SIGNATURE",
    "GZIP_START",
    "GzipExpansion",
    "GzipPoint",
    "LineStream",
    "MAX_EXPANDED_INPUT_BYTES",
    "canonical_feature_type",
    "canonicalize_feature_types",
    "flat_file_format",
    "gff3_stream",
    "is_gzip_file",
    "open_input_bytes",
    "open_input_text",
    "read_input_bytes",
    "read_sequence_text",
    "in_sequence_encoding",
    "text_lines",
]
