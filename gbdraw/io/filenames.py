"""File names of Session resources and written evidence files."""

from __future__ import annotations

import re
from collections.abc import Iterator, Mapping
from contextlib import contextmanager
from pathlib import Path
from typing import Callable, Collection, Sequence

from gbdraw.exceptions import CopiedInputError

_SAFE_FILENAME_RE = re.compile(r"[^A-Za-z0-9._-]+")


def safe_embedded_filename(name: object, *, fallback: str = "embedded-file") -> str:
    """Return a basename-only filename safe for materializing embedded content.

    Each run of other characters becomes ``_``, and leading and trailing ``.`` and ``_`` go. A stem with no safe
    character is kept as ``_`` with its extension (``サイト.bed`` -> ``_.bed``), which a reader may read the file's
    format from; a name with no safe character at all is ``fallback``.
    """

    raw_name = str(name or "").replace("\\", "/").split("/")[-1].strip()
    sanitized = _SAFE_FILENAME_RE.sub("_", raw_name)
    cleaned = sanitized.strip("._")
    stripped = sanitized[: len(sanitized) - len(sanitized.lstrip("._"))]
    if cleaned and "_" in stripped and stripped.endswith("."):
        return f"_.{cleaned}"
    return cleaned or fallback


def unique_filename(
    name: str,
    used: Collection[str],
    *,
    key: Callable[[str], str] = str,
) -> str:
    """``name``, or ``<stem>.2.<ext>``, ``<stem>.3.<ext>``, ... when ``key(name)`` is used.

    The number goes before the last extension (``X.fna`` -> ``X.2.fna``); a
    name without one gets it at the end (``X`` -> ``X.2``).
    """

    stem, dot, extension = name.rpartition(".")
    candidate, ordinal = name, 1
    while key(candidate) in used:
        ordinal += 1
        candidate = f"{stem}.{ordinal}.{extension}" if dot and stem else f"{name}.{ordinal}"
    return candidate


def unique_filenames(names: Sequence[str], *, reserved: Sequence[str] = ()) -> tuple[str, ...]:
    """Apply :func:`unique_filename` to ``names`` in order, after ``reserved``."""

    used = set(reserved)
    result = []
    for name in names:
        candidate = unique_filename(name, used)
        used.add(candidate)
        result.append(candidate)
    return tuple(result)


def source_path_key(path: str | Path) -> str:
    """The key of a source path in a ``file_names`` map (``DepthTrackInput.file_names``, a request's
    ``file_names``): the same file given as text or as a ``Path`` is one key."""

    return str(Path(path))


def copied_file_name(file_names: Mapping[str, str], path: str | Path) -> str | None:
    """The name a request's ``file_names`` give the copy it reads at ``path`` (by :func:`source_path_key`: a
    replay's or the Web's copy of a file named otherwise), or ``None`` for a file read under its own name.

    A message that names a file by the path the user gave (a comparison table refused) names a copy by this name.
    """

    return file_names.get(source_path_key(path))


def given_file_name(file_names: Mapping[str, str], path: str | Path) -> str:
    """The name the file at ``path`` was given as: :func:`copied_file_name`, else the path's own name.

    The one rule by which every reader names a request's file to the user: the input summary and the log (a record's
    file, a comparison table, a depth or comparison sequence file) and the name a Session stores a resource under.
    """

    copied = copied_file_name(file_names, path)
    return Path(path).name if copied is None else copied


def named_input_error(error: CopiedInputError, file_names: Mapping[str, str]) -> CopiedInputError:
    """``error`` naming the copy it read by the name ``file_names`` give it (:func:`copied_file_name`); ``error``
    itself for a file read under its own name. The one rule by which a refusal of one input file is named."""

    given = None if error.source_path is None else copied_file_name(file_names, error.source_path)
    return error if given is None else error.with_name(given)


@contextmanager
def given_input_names(file_names: Mapping[str, str] | None) -> Iterator[None]:
    """A refusal of one input file raised in the block (:class:`CopiedInputError`) is named by
    :func:`named_input_error` of ``file_names``: a replay's or a Web render's refusal names the file as the input
    summary does."""

    try:
        yield
    except CopiedInputError as exc:
        named = named_input_error(exc, file_names or {})
        if named is exc:
            raise
        raise named from exc.__cause__


__all__ = [
    "copied_file_name", "given_file_name", "given_input_names", "named_input_error", "safe_embedded_filename",
    "source_path_key", "unique_filename", "unique_filenames",
]
