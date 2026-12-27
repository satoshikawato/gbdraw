"""The FASTA given to LOSAT or BLAST+: one value that writes its bytes a span at a time.

A search side's FASTA is the input file of a LOSAT search, and the SHA-256 of its
bytes is the side's identity in the raw cache (``queryCanonicalHash``,
``subjectCanonicalHash``, the raw key). :class:`LosatFasta` is the one owner of
those bytes. It holds its records' sequences, not their text: :meth:`LosatFasta.write`
writes the bytes to a stream and :meth:`LosatFasta.digest` hashes them, each
reading one span of bases at a time (:func:`gbdraw.core.sequence_spans.sequence_spans`),
so neither holds a whole record sequence given as ``Seq`` or bytes. :meth:`LosatFasta.text`
is the one named whole text, for a caller that takes the FASTA as a string: the JSON
replies to the Web page (which hands it to the LOSAT Wasm module) and the ``runner=``
parameter of the Python protein search; ``tests/test_losat_fasta_text_boundary.py``
lists its callers.

FASTA that already exists as text and holds no record sequence enters as
:class:`FastaText`, whose bytes are written unchanged: the LOSAT installation smoke
files, a FASTA given literally, and the protein FASTA of CDS proteins, built once as
text as before.

Layout of a :class:`FastaRecord` (the Web's ``extractLosatFastaFast`` and ``hashText``
write and hash the same bytes): ``>`` and the header, then the bases in lines of 60,
upper-cased, each line ended by ``\\n``; a record without bases writes one empty line.
"""

from __future__ import annotations

import hashlib
from collections.abc import Callable, Iterable, Iterator
from typing import BinaryIO

import numpy as np
from Bio.Seq import MutableSeq, Seq

from gbdraw.core.sequence_spans import sequence_spans

FASTA_LINE_WIDTH = 60
# Lines per span read from a sequence: a span is a whole number of lines, so no line crosses two spans.
_LINES_PER_SPAN = 16384


# The value classes below are plain classes with ``__slots__``, not dataclasses: defining a dataclass costs about a
# millisecond, which every gbdraw process would pay when it imports this module.


class FastaRecord:
    """One ``>header`` entry. ``bases`` are read a span at a time; a ``str`` is already whole.

    Compares by identity: comparing fields would read whole sequences.
    """

    __slots__ = ("header", "bases")

    def __init__(self, header: str, bases: Seq | MutableSeq | bytes | str) -> None:
        self.header = header
        self.bases = bases

    def header_lines(self) -> list[str]:
        return f">{self.header}".splitlines()

    def renamed(self, rename: Callable[[str], str]) -> FastaRecord:
        header = rename(self.header)
        return self if header == self.header else FastaRecord(header, self.bases)

    def chunks(self) -> Iterator[bytes]:
        yield b">" + self.header.encode("utf-8") + b"\n"
        written = False
        for lines in self._line_spans():
            written = True
            yield lines
        if not written:
            yield b"\n"

    def _line_spans(self) -> Iterator[bytes]:
        width = FASTA_LINE_WIDTH
        size = width * _LINES_PER_SPAN
        if isinstance(self.bases, str):
            letters = self.bases.upper()
            for start in range(0, len(letters), size):
                span = letters[start:start + size]
                yield ("\n".join([span[at:at + width] for at in range(0, len(span), width)]) + "\n").encode("utf-8")
            return
        for read in sequence_spans(self.bases, size):
            yield _lines(read.upper(), width)


def _lines(span: bytes, width: int) -> bytes:
    """``span`` (not empty) in lines of ``width``, each ended by ``\\n``: one copy into a grid of ``width + 1`` columns."""

    full = len(span) // width
    rows = -(-len(span) // width)
    out = np.empty(len(span) + rows, np.uint8)
    letters = np.frombuffer(span, np.uint8)
    grid = out[:full * (width + 1)].reshape(full, width + 1)
    grid[:, :width] = letters[:full * width].reshape(full, width)
    grid[:, width] = 10
    # The last, partial line (none when the span is whole lines; then the line feed below is the grid's last).
    out[full * (width + 1):-1] = letters[full * width:]
    out[-1] = 10
    return out.tobytes()


class FastaText:
    """FASTA that already exists as text and holds no record sequence, written as given (UTF-8).

    Each ``>`` line is a header. Used for the LOSAT installation smoke files, a FASTA given literally, the protein
    FASTA of CDS proteins (built once as text, as before), and the empty line that ends an empty batch part.
    """

    __slots__ = ("text",)

    def __init__(self, text: str) -> None:
        self.text = text

    def header_lines(self) -> list[str]:
        return self.text.splitlines()

    def renamed(self, rename: Callable[[str], str]) -> FastaText:
        lines = self.text.split("\n")
        text = "\n".join(f">{rename(line[1:])}" if line.startswith(">") else line for line in lines)
        return self if text == self.text else FastaText(text)

    def chunks(self) -> Iterator[bytes]:
        yield self.text.encode("utf-8")


FastaEntry = FastaRecord | FastaText
# One empty line: it ends a batch part that held no entry (a record without CDS proteins), or that ended without one.
_EMPTY_LINE = FastaText("\n")


class LosatFasta:
    """The FASTA of one search side, as its entries; it writes and hashes its bytes without building its whole text.

    A record's bases are read a span at a time; a :class:`FastaText` entry is already text.

    Compares by identity: a run of searches finds a side again by the value (``LosatInputFiles``) without reading it.
    """

    __slots__ = ("entries", "_digest")

    def __init__(self, entries: tuple[FastaEntry, ...] = ()) -> None:
        self.entries = entries
        self._digest: str | None = None

    def chunks(self) -> Iterator[bytes]:
        """The FASTA bytes, a header or a span of lines at a time."""

        for entry in self.entries:
            yield from entry.chunks()

    def write(self, stream: BinaryIO) -> None:
        for chunk in self.chunks():
            stream.write(chunk)

    def digest(self) -> str:
        """Hex SHA-256 of the FASTA bytes (the Web ``hashText`` of its text), computed once."""

        if self._digest is None:
            hasher = hashlib.sha256()
            for chunk in self.chunks():
                hasher.update(chunk)
            self._digest = hasher.hexdigest()
        return self._digest

    @property
    def ids(self) -> frozenset[str]:
        """The search IDs: the first word of each header line (a header holding a line break gives more lines)."""

        return frozenset(
            line[1:].split()[0]
            for entry in self.entries
            for line in entry.header_lines()
            if line.startswith(">") and line[1:].split()
        )

    def renamed(self, rename: Callable[[str], str]) -> LosatFasta:
        """The same FASTA with each header replaced by ``rename(header)``, in order; itself when no header changes."""

        entries = tuple(entry.renamed(rename) for entry in self.entries)
        return self if all(new is old for new, old in zip(entries, self.entries)) else LosatFasta(entries)

    def line_ended(self) -> LosatFasta:
        """This FASTA ending with a line break: an empty one, or text given without a final one, gains an empty line."""

        last = self.entries[-1] if self.entries else None
        if last is None or (isinstance(last, FastaText) and not last.text.endswith("\n")):
            return LosatFasta((*self.entries, _EMPTY_LINE))
        return self

    def text(self) -> str:
        """The whole FASTA text, for a caller that takes a string: the JSON replies to the Web page and a ``runner=``."""

        return b"".join(self.chunks()).decode("utf-8")

    @staticmethod
    def concat(parts: Iterable[LosatFasta]) -> LosatFasta:
        """The FASTA of ``parts`` one after another; a single part is itself (its digest is reused)."""

        listed = list(parts)
        if len(listed) == 1:
            return listed[0]
        return LosatFasta(tuple(entry for part in listed for entry in part.entries))


def fasta_text(text: str) -> LosatFasta:
    """FASTA that exists only as text (:class:`FastaText`): its bytes are ``text`` unchanged."""

    return LosatFasta((FastaText(text),))


def losat_fasta(header: object, bases: Seq | MutableSeq | bytes | str) -> LosatFasta:
    """The nucleotide FASTA of one record: ``>header``, 60 columns, upper case."""

    return LosatFasta((FastaRecord(str(header), bases),))


__all__ = [
    "FASTA_LINE_WIDTH",
    "FastaEntry",
    "FastaRecord",
    "FastaText",
    "LosatFasta",
    "fasta_text",
    "losat_fasta",
]
