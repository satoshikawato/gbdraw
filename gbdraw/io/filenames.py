"""File names of Session resources and written evidence files."""

from __future__ import annotations

import re
from collections.abc import Iterator, Mapping
from contextlib import contextmanager
from contextvars import ContextVar
from os import PathLike, fspath
from pathlib import Path
from types import MappingProxyType
from typing import Callable, Collection, Sequence

from gbdraw.exceptions import CopiedInputError, GbdrawError, InputFileError, ParseError, ValidationError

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


class FileRefusal(CopiedInputError):
    """A refusal whose message names input files: ``template`` with each file filled in, and ``values``.

    ``files`` gives each file's field and the path it was read from (``path`` alone is the field ``file``). In
    ``template``, ``{<field>}`` shows the path as given and ``{<field>_name}`` its file name; ``given`` names a copy
    by the name its file was given (:func:`named_input_error`), and then both show that name. Every other field is
    one of ``values``, kept as text. The subclasses keep the refusal's kind (:class:`FileParseError`,
    :class:`FileValidationError`, :class:`FileInputError`).
    """

    def __init__(
        self,
        template: str,
        path: str | PathLike[str] | None = None,
        *,
        files: Mapping[str, str | PathLike[str]] | None = None,
        given: Mapping[str, str] | None = None,
        diagnostic: Mapping[str, object] | None = None,
        **values: object,
    ) -> None:
        paths = {**({} if path is None else {"file": fspath(path)}), **{k: fspath(v) for k, v in (files or {}).items()}}
        self._refuse(template, paths, dict(given or {}), {key: str(value) for key, value in values.items()}, diagnostic)

    def _refuse(
        self,
        template: str,
        files: dict[str, str],
        given: dict[str, str],
        values: dict[str, str],
        diagnostic: Mapping[str, object] | None,
    ) -> None:
        shown = {
            **{field: given.get(field, file) for field, file in files.items()},
            **{f"{field}_name": given.get(field, Path(file).name) for field, file in files.items()},
        }
        GbdrawError.__init__(self, template.format(**values, **shown), diagnostic=diagnostic)
        self.template = template
        self.files = files
        self.given = given
        self.values = values
        self.source_path = next(iter(files.values()), None)

    @classmethod
    def _rebuilt(
        cls,
        template: str,
        files: dict[str, str],
        given: dict[str, str],
        values: dict[str, str],
        diagnostic: Mapping[str, object] | None,
    ) -> FileRefusal:
        refusal = cls.__new__(cls)
        refusal._refuse(template, files, given, values, diagnostic)
        return refusal

    def _renamed(self, files: dict[str, str], given: dict[str, str]) -> FileRefusal:
        return self._rebuilt(self.template, files, given, self.values, self.diagnostic)

    def __reduce__(self) -> tuple[Callable[..., FileRefusal], tuple[object, ...], dict[str, object]]:
        # A copy or an unpickled refusal is rebuilt from its data: its message, already formatted, is no template. The
        # state it gained after it was built (``__notes__``, the Web's fields) comes back as the default reduce keeps it.
        return self._rebuilt, (self.template, self.files, self.given, self.values, self.diagnostic), self.__dict__

    def with_names(self, names: Mapping[str, str]) -> FileRefusal:
        """This refusal with each file of ``names`` (by field) shown by its name there."""

        return self._renamed(self.files, {**self.given, **names})

    def read_from(self, path: str | PathLike[str]) -> FileRefusal:
        """This refusal of one file, keyed by ``path``, the path its reader was given (it read the file by another
        path to the same file, its resolved one), and naming the file by it."""

        (field,) = self.files
        return self._renamed({field: fspath(path)}, {})

    def with_name(self, name: str) -> FileRefusal:
        return self.with_names({field: name for field, file in self.files.items() if file == self.source_path})


class FileParseError(ParseError, FileRefusal):
    """A file that cannot be parsed (:class:`FileRefusal`)."""


class FileValidationError(ValidationError, FileRefusal):
    """A file whose content gbdraw refuses (:class:`FileRefusal`)."""


class FileInputError(InputFileError, FileRefusal):
    """A file that is missing or cannot be read (:class:`FileRefusal`)."""


class UnreadableFileError(FileInputError):
    """A file that stopped reading, or changed, while gbdraw read it: ``INPUT_UNREADABLE``, whose ``inputName`` names
    the file as the message does (the name its copy was given, :func:`named_input_error`), so the Web names the file
    the user chose (a Web copy deleted under the page)."""

    def __init__(self, template: str, path: str | PathLike[str], *, reason: str = "") -> None:
        super().__init__(template, path, diagnostic={"code": "INPUT_UNREADABLE"}, reason=reason)

    def _refuse(
        self,
        template: str,
        files: dict[str, str],
        given: dict[str, str],
        values: dict[str, str],
        diagnostic: Mapping[str, object] | None,
    ) -> None:
        ((field, file),) = files.items()
        named = {**(diagnostic or {}), "inputName": given.get(field, Path(file).name)}
        super()._refuse(template, files, given, values, named)


def named_input_error(error: CopiedInputError, file_names: Mapping[str, str]) -> CopiedInputError:
    """``error`` naming each copy it read by the name ``file_names`` give it (:func:`copied_file_name`); ``error``
    itself for files read under their own names. The one rule by which a refusal of input files is named."""

    if isinstance(error, FileRefusal):
        given = {
            field: name
            for field, path in error.files.items()
            if (name := copied_file_name(file_names, path)) is not None
        }
        return error.with_names(given) if given else error
    copied = None if error.source_path is None else copied_file_name(file_names, error.source_path)
    return error if copied is None else error.with_name(copied)


_GIVEN_INPUT_NAMES: ContextVar[Mapping[str, str]] = ContextVar("gbdraw_given_input_names", default=MappingProxyType({}))


def named_input_path(path: str | Path | None) -> str:
    """The text a log line names the input file at ``path`` by: the name the ``file_names`` of the enclosing
    :func:`given_input_names` block give it (:func:`copied_file_name`), else the path as given."""

    shown = str(path)
    return copied_file_name(_GIVEN_INPUT_NAMES.get(), shown) or shown


@contextmanager
def given_input_names(file_names: Mapping[str, str] | None) -> Iterator[None]:
    """A refusal of one input file raised in the block (:class:`CopiedInputError`) is named by
    :func:`named_input_error` of ``file_names``, and a log line names a file by :func:`named_input_path` of them: a
    replay's or a Web render's message names the file as the input summary does. ``None`` keeps the enclosing
    block's names."""

    token = _GIVEN_INPUT_NAMES.set(_GIVEN_INPUT_NAMES.get() if file_names is None else file_names)
    try:
        yield
    except CopiedInputError as exc:
        named = named_input_error(exc, file_names or {})
        if named is exc:
            raise
        raise named from exc.__cause__
    finally:
        _GIVEN_INPUT_NAMES.reset(token)


__all__ = [
    "FileInputError", "FileParseError", "FileRefusal", "FileValidationError", "UnreadableFileError", "copied_file_name",
    "given_file_name", "given_input_names", "named_input_error", "named_input_path", "safe_embedded_filename",
    "source_path_key", "unique_filename", "unique_filenames",
]
