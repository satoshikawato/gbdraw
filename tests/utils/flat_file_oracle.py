"""The features of a GenBank, DDBJ or EMBL flat file as gbdraw read them at dev e25d534db: the test oracle.

A frozen copy, taken from dev e25d534db, of the flat-file feature path:
``gbdraw/io/genome.py`` ``read_flat_file_records`` (``SeqIO.parse`` over
``flat_file_stream`` of the file's lines, then ``canonicalize_feature_types``) and
the ``gbdraw/io/input_text.py`` helpers it ran (``_feature_table_line``,
``_locus_line``, ``_normalized_flat_lines``, ``LineStream``, ``flat_file_stream``,
``canonical_feature_type``, ``canonicalize_feature_types``, ``text_lines`` and
the encoding rule of ``in_sequence_encoding``). The lines come from the file
opened as text (gzip expanded), as the reader's pass handed them to Biopython.

gbdraw does not import this module, and this module imports nothing from
``gbdraw``: the reader it pins may change, the oracle may not. Change it only to
follow a Biopython change, never to follow gbdraw. ``normalized_flat_line`` (one
line of ``_normalized_flat_lines``) and ``oracle_flat_lines`` (the lines Biopython
read, each with the repair state it was read in) only expose steps of the same
read, for tests that feed Biopython part of it.
"""

from __future__ import annotations

import codecs
import gzip
import io
import itertools
import locale
import re
from collections.abc import Callable, Iterator
from os import PathLike
from typing import Literal, TextIO, TypeVar

from Bio import SeqIO
from Bio.SeqFeature import SeqFeature
from Bio.SeqRecord import SeqRecord

FlatFileFormat = Literal["genbank", "embl"]
_T = TypeVar("_T")

_BYTE_ORDER_MARK = "﻿"
_EMBL_RECORD_START = "ID   "
_LOCUS_NAME_AND_LENGTH = re.compile(r"^(LOCUS +)(\S.*?)( +\d+ (?:bp|aa)\b.*)$", re.DOTALL)
_FEATURE_KEY_INDENT = 5
_FEATURE_QUALIFIER_INDENT = 21
_FEATURE_KEY_AND_LOCATION = re.compile(r"^(\S+)[ \t]+(.*)$", re.DOTALL)
_GENBANK_FEATURES = "FEATURES"
_EMBL_FEATURE_LINE = "FT"
_LINE = re.compile(r"[^\n]*\n|[^\n]+\Z")
_GZIP_SIGNATURE = b"\x1f\x8b"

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


def canonical_feature_type(feature_type: str) -> str:
    return _CANONICAL_FEATURE_TYPES.get(feature_type.lower(), feature_type)


def canonicalize_feature_types(features: list[SeqFeature]) -> None:
    for feature in features:
        feature.type = canonical_feature_type(str(feature.type))
        sub_features = getattr(feature, "sub_features", None)
        if sub_features:
            canonicalize_feature_types(sub_features)


def _feature_table_line(body: str) -> str:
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
    match = _LOCUS_NAME_AND_LENGTH.match(line)
    if match is None or not any(character.isspace() for character in match.group(2)):
        return line
    prefix, name, rest = match.groups()
    return prefix + "_".join(name.split()) + rest


def normalized_flat_line(line: str, fmt: FlatFileFormat, in_genbank_features: bool) -> tuple[str, bool]:
    """One line as dev normalized it, and whether the GenBank tab repair is on after it."""

    if fmt == "embl":
        if "\t" in line and line.startswith(_EMBL_FEATURE_LINE):
            line = _EMBL_FEATURE_LINE + _feature_table_line("  " + line[2:])[2:]
    elif line.startswith("LOCUS"):
        in_genbank_features = False
        line = _locus_line(line)
    elif line.startswith(_GENBANK_FEATURES):
        in_genbank_features = True
    elif in_genbank_features:
        # Changed from dev on purpose (OV-4076): an empty line keeps the repair on, as Biopython reads past it.
        if line[:1] not in (" ", "\t", "\n"):
            in_genbank_features = False
        elif "\t" in line:
            line = _feature_table_line(line)
    return line, in_genbank_features


def _normalized_flat_lines(pieces: Iterator[str], fmt: FlatFileFormat) -> Iterator[str]:
    in_genbank_features = False
    for piece in pieces:
        if piece[:1] == " " and "\t" not in piece and piece.count("\n ") + 1 >= piece.count("\n"):
            yield piece
            continue
        for line in _LINE.findall(piece) if piece.count("\n") > 1 else (piece,):
            line, in_genbank_features = normalized_flat_line(line, fmt, in_genbank_features)
            yield line


class LineStream:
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
        if size == 0:
            return ""
        if size < 0:
            return "".join(itertools.chain(self._lines, self._pieces))
        raise io.UnsupportedOperation("read(size) of a line stream")


def flat_file_stream(pieces: Iterator[str], fmt: FlatFileFormat) -> LineStream:
    return LineStream(_normalized_flat_lines(pieces, fmt))


def _open_text(path: str | PathLike[str], encoding: str) -> TextIO:
    with open(path, "rb") as handle:
        compressed = handle.read(len(_GZIP_SIGNATURE)) == _GZIP_SIGNATURE
    if compressed:
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding=encoding)
    return open(path, encoding=encoding)


def _text_lines(handle: TextIO) -> Iterator[str]:
    lines = iter(handle.readline, "")
    first = next(lines, "")
    if first:
        yield first.removeprefix(_BYTE_ORDER_MARK)
        yield from lines


def _head_and_format(lines: Iterator[str]) -> tuple[list[str], FlatFileFormat]:
    head: list[str] = []
    for line in lines:
        head.append(line)
        if line.strip():
            break
    return head, "embl" if head and head[-1].startswith(_EMBL_RECORD_START) else "genbank"


def _read_in(path: str | PathLike[str], encoding: str, first_only: bool) -> list[SeqRecord]:
    with _open_text(path, encoding) as handle:
        lines = _text_lines(handle)
        head, fmt = _head_and_format(lines)
        stream = flat_file_stream(itertools.chain(head, lines), fmt)
        return list(itertools.islice(SeqIO.parse(stream, fmt), 1 if first_only else None))


def _lines_in(path: str | PathLike[str], encoding: str) -> tuple[list[tuple[str, bool]], FlatFileFormat]:
    with _open_text(path, encoding) as handle:
        lines = _text_lines(handle)
        head, fmt = _head_and_format(lines)
        normalized: list[tuple[str, bool]] = []
        repair = False
        for line in itertools.chain(head, lines):
            text, after = normalized_flat_line(line, fmt, repair)
            normalized.append((text, repair or fmt == "embl"))
            repair = after
        return normalized, fmt


def _in_file_encoding(read: Callable[[str], _T]) -> _T:
    try:
        return read("utf-8")
    except UnicodeDecodeError:
        encoding = locale.getpreferredencoding(False)
        if codecs.lookup(encoding).name == "utf-8":
            raise
        return read(encoding)


def oracle_flat_lines(path: str | PathLike[str]) -> tuple[list[tuple[str, bool]], FlatFileFormat]:
    """The lines of ``path`` as dev handed them to Biopython (read one line at a time), each with whether the
    GenBank tab repair was on when it was read (always true for EMBL), and the file's format."""

    return _in_file_encoding(lambda encoding: _lines_in(path, encoding))


def oracle_flat_records(path: str | PathLike[str], *, first_only: bool = False) -> list[SeqRecord]:
    """The records dev e25d534db's flat-file read built from ``path``, feature types in their INSDC spelling.

    A file the parser refuses raises what Biopython (or the decoder, or gzip)
    raised; a file without a record gives ``[]``. dev turned these into
    ``ParseError`` and ``ValidationError``.
    """

    records = _in_file_encoding(lambda encoding: _read_in(path, encoding, first_only))
    for record in records:
        canonicalize_feature_types(record.features)
    return records
