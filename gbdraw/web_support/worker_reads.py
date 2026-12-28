"""The Web Worker's reads of an input file at an offset.

Python's own ``seek`` and ``os.pread`` refuse an offset past 2^31 in Pyodide
(``OverflowError``), so a record sequence could not read the bytes of an input
past 2 GiB. The Worker's range reader moves the file's position through
Emscripten's file system, whose ``llseek`` takes it as a JavaScript number, and
then reads with Python's own unbuffered read, which writes into the heap
wherever the bytes lie. The Worker installs it as it starts its state, on every
boot (``use_worker_range_reads``).
"""

from __future__ import annotations

import importlib
from typing import IO, Protocol, cast

from gbdraw.io.record_sequences import use_range_reader

_SEEK_SET = 0


class _EmscriptenFs(Protocol):
    """The part of Emscripten's ``FS`` the reader calls."""

    def getStream(self, fd: int) -> object: ...

    def llseek(self, stream: object, offset: int, whence: int) -> int: ...


def _read_range(handle: IO[bytes], offset: int, size: int) -> bytes:
    fs = cast(_EmscriptenFs, importlib.import_module("pyodide_js").FS)
    fs.llseek(fs.getStream(handle.fileno()), offset, _SEEK_SET)
    return handle.read(size)


def use_worker_range_reads() -> None:
    """Read every input at its offsets through Emscripten's file system from now on."""

    use_range_reader(_read_range)
