"""Public canonical session document lifecycle.

Canonical sessions carry a CLI-independent ``renderRequest`` and a mapping of
embedded resources. Resource paths exposed by :class:`MaterializedSession` are
temporary and are valid only while the materialization context is active.
"""

from __future__ import annotations

import copy
import json
import logging
import tempfile
from contextlib import AbstractContextManager, contextmanager
from dataclasses import dataclass, field, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import TYPE_CHECKING, Any, Iterator, Literal, Mapping, NamedTuple, Sequence, cast

from gbdraw.core.numeric import JS_WHITESPACE
from gbdraw.exceptions import ExportError, ValidationError
from gbdraw.session_contract import (
    SESSION_ID_RE,
    CanonicalRequestJson,
    GbdrawSession51,
    SessionContainerResource,
    SessionProjectWebFiles,
    SessionResult,
    keys_of,
)
from gbdraw.io.table_text import legacy_table_rows
from gbdraw.render.export_limits import DEFAULT_PNG_DPI
from gbdraw.render.output_paths import OutputExistsError, preflight_output_paths
from gbdraw.session_container import SessionResourceSource
from gbdraw.session_io import (
    CURRENT_FEATURE_CATALOG_SCHEMA,
    SEQUENCE_FEATURE_CATALOG_SCHEMA,
    drawings_document_of_mode_scoped,
    CURRENT_AUTHORITY_SESSION_MIN_VERSION,
    CURRENT_SESSION_VERSION,
    CANONICAL_SESSION_MIN_VERSION,
    DEPTH_FILE_ENCODING,
    DRAWINGS_SESSION_MIN_VERSION,
    FileLegendRowLists,
    LegendRowSource,
    LegendRuleRowRekey,
    MODE_SCOPED_SESSION_MAX_VERSION,
    mode_slice_of_version,
    MODE_SCOPED_SESSION_MIN_VERSION,
    ROW_KEYED_LEGEND_SESSION_MIN_VERSION,
    SESSION_FORMAT,
    SessionResources,
    _read_session_json,
    _attach_current_web_file_bindings,
    _option_all_values,
    CLI_SESSION_ADMISSION,
    WEB_READ_SESSION_ADMISSION,
    SessionAdmission,
    _write_validated_session_file,
    refuse_json_session_output,
    expand_session_feature_catalog,
    materialize_resource,
    missing_resource_bytes_message,
    normalize_current_session_artifacts,
    retired_json_session_message,
    safe_embedded_filename,
    seal_protein_identity_manifest,
    session_legend_edits_by_row_key,
    split_resource_bytes,
    thaw_protein_identity_manifest,
    validate_session_resources,
    EmbeddedResources,
)
from gbdraw.session_drawings import (
    DRAWING_NAMES,
    DrawingMode,
    SessionDrawingArtifacts,
    SessionDrawingParts,
    active_session_drawing,
    allocate_session_drawing,
    other_mode_fields,
    read_session_drawings,
    replace_session_drawings,
    stored_slice_type_colors,
    write_session_drawings,
)

if TYPE_CHECKING:
    from gbdraw.api.migration_report import SessionMigrationReport
    from gbdraw.api.request_render import (
        CircularBatchRenderResult,
        CurrentRequestArtifacts,
        RequestRenderResult,
    )
    from gbdraw.api.requests import DiagramRequest
    from gbdraw.api.session_compat import SearchFrameNucleotideTables
    from gbdraw.session_migration import DraftMigrationRepair, DraftMigrationReport


logger = logging.getLogger(__name__)

# The PNG DPI choices of the Web app's DPI menu, which a Session's
# ``ui.downloadDpi`` names. The Web reads them generated
# (``SESSION_PNG_DPI_CHOICES``) and keeps their labels; the default among them
# is ``DEFAULT_PNG_DPI`` (gbdraw/render/export_limits.py), generated too.
SESSION_PNG_DPI_CHOICES: frozenset[int] = frozenset({72, 96, 150, 300, 600})


def read_session_png_dpi(session: Mapping[str, object]) -> int | None:
    """The PNG DPI a Session saved (``ui.downloadDpi``), or ``None`` without one.

    The one reader of the stored value, as the Web's ``readDownloadDpi``
    reads it: one of :data:`SESSION_PNG_DPI_CHOICES`, as a number or as text
    with outer spaces; unset (missing, null or empty) is ``None``. Any other
    value is ``None`` with a notice. A PNG without a DPI is drawn at
    :data:`~gbdraw.render.export_limits.DEFAULT_PNG_DPI`, as the Web draws
    both (another value with a Load dialog row). Every Session version keeps
    the value in the top-level ``ui`` (Session 51: the project's).
    """

    ui = session.get("ui")
    stored = ui.get("downloadDpi") if isinstance(ui, Mapping) else None
    if stored is None or stored == "":
        return None
    if isinstance(stored, str):
        text = stored.strip(JS_WHITESPACE)
        dpi = next((choice for choice in SESSION_PNG_DPI_CHOICES if text == str(choice)), None)
    elif isinstance(stored, (int, float)) and not isinstance(stored, bool) and stored in SESSION_PNG_DPI_CHOICES:
        dpi = int(stored)
    else:
        dpi = None
    if dpi is None:
        logger.warning(
            "Session: the PNG DPI %s (ui.downloadDpi) is not one of %s; "
            "a PNG is drawn at the default PNG DPI (%s) instead.",
            json.dumps(stored, ensure_ascii=False),
            ", ".join(str(choice) for choice in sorted(SESSION_PNG_DPI_CHOICES)),
            DEFAULT_PNG_DPI,
        )
    return dpi


@dataclass(frozen=True)
class SessionPngDpi:
    """The PNG DPI of a Session render, and whether it is the one the Session saved."""

    dpi: float | None
    from_session: bool


def session_png_dpi(session: Mapping[str, object], dpi: float | None) -> SessionPngDpi:
    """The caller's ``dpi`` (``--dpi``, ``dpi=``), else the PNG DPI the Session saved (D-93, D-94).

    The stored value is read only when the caller gives none. Without either,
    ``dpi`` is ``None``: the export draws the PNG at the default PNG DPI.
    """

    if dpi is not None:
        return SessionPngDpi(dpi, from_session=False)
    saved = read_session_png_dpi(session)
    return SessionPngDpi(saved, from_session=saved is not None)


@contextmanager
def noting_session_png_dpi(png: SessionPngDpi) -> Iterator[None]:
    """A PNG size refusal at the Session's PNG DPI names that source and its override."""

    try:
        yield
    except ExportError as exc:
        if not png.from_session or (exc.diagnostic or {}).get("reason") != "PNG_SIZE":
            raise
        raise ExportError(
            f"{exc} The DPI ({png.dpi:g}) is the PNG DPI the Session saved (ui.downloadDpi); "
            "--dpi on the command line or dpi= in Python overrides it.",
            diagnostic=exc.diagnostic,
        ) from exc


# The fields of a resource descriptor in a document: the Session file's.
_RESOURCE_FIELDS = keys_of(SessionContainerResource)
# The fields of an embedded resource of a JSON Session 27-50, read once
# (:func:`_split_document_resources`).
_EMBEDDED_RESOURCE_REQUIRED_FIELDS = frozenset(
    {"kind", "name", "type", "size", "encoding", "data"}
)
_EMBEDDED_RESOURCE_OPTIONAL_FIELDS = frozenset({"lastModified", "checksum"})
class SessionError(ValidationError):
    """Base error for the public session bridge."""


class SessionFormatError(SessionError):
    """Raised when a session document or canonical envelope is malformed."""


class SessionVersionError(SessionError):
    """Raised when a session version has no requested conversion path."""


class SessionResourceError(SessionError):
    """Raised when an embedded canonical resource cannot be materialized."""


class SessionConversionError(SessionError):
    """Raised when a canonical payload cannot be converted to a typed request."""


class SessionRenderError(SessionError):
    """Raised when canonical session rendering fails."""


def require_search_frame_protein_results(report: SessionMigrationReport) -> None:
    """Refuse to write a Session whose replay kept protein results in the drawn frame.

    A replay draws an item the Session 47 migrator could not place as stored;
    a current Session must hold every protein result in the search frame
    (OV-1145).
    """

    if report.unconverted_protein_results:
        raise SessionConversionError(
            f"Cannot write a version {CURRENT_SESSION_VERSION} Session: "
            f"{report.unconverted_protein_results[0]}"
            + (
                f" (and {len(report.unconverted_protein_results) - 1} more)"
                if len(report.unconverted_protein_results) > 1
                else ""
            )
            + ". Generate the drawing again to compute its protein results."
        )


class SessionDrawingSelectionError(SessionError):
    """Raised when a drawing selector is missing, unknown, or ambiguous.

    The message lists the Session's drawings: ID, mode and name.
    """


@dataclass(frozen=True)
class SessionDrawing:
    """One drawing of a Session (project): an ID, a name and a mode.

    ``has_canonical_request`` is false for a drawing without a committed
    render, such as a settings-only Session. This is not an SVG drawing; see
    ``RequestRenderResult.drawing`` for that.
    """

    id: str
    name: str
    mode: DrawingMode
    has_canonical_request: bool


@dataclass(frozen=True)
class SessionDrawingSpec:
    """One drawing for :func:`build_session_document`.

    ``mode`` is required without a ``request`` and must match it otherwise.
    ``id`` and ``name`` default to the layout's names (``"circular"``,
    ``"Circular"``). ``state`` holds Web-owned drawing fields such as
    ``config``, ``ui``, ``features``, ``results`` or ``editorState``.
    """

    request: DiagramRequest | None = None
    mode: DrawingMode | None = None
    id: str | None = None
    name: str | None = None
    state: Mapping[str, Any] | None = None


def _describe_drawings(drawings: Sequence[SessionDrawingParts]) -> str:
    if not drawings:
        return "no drawing"
    return ", ".join(
        f"{drawing.id} ({drawing.mode}, {drawing.name!r}"
        + ("" if drawing.request is not None else ", no committed render")
        + ")"
        for drawing in drawings
    )


def _select_drawing(
    drawings: Sequence[SessionDrawingParts],
    selector: str | None,
    *,
    mode: str | None = None,
) -> SessionDrawingParts:
    """One drawing by exact ID, else by a unique exact name, else the only one."""

    if selector is not None:
        matches = [drawing for drawing in drawings if drawing.id == selector] or [
            drawing for drawing in drawings if drawing.name == selector
        ]
        if len(matches) != 1:
            raise SessionDrawingSelectionError(
                (
                    f"Session has no drawing {selector!r}"
                    if not matches
                    else f"Session has several drawings named {selector!r}"
                )
                + f"; it has: {_describe_drawings(drawings)}."
            )
        if mode is not None and matches[0].mode != mode:
            raise SessionDrawingSelectionError(
                f"Drawing {matches[0].id!r} is a {matches[0].mode} drawing, not {mode}; "
                f"the Session has: {_describe_drawings(drawings)}."
            )
        return matches[0]
    candidates = [drawing for drawing in drawings if mode is None or drawing.mode == mode]
    if len(candidates) == 1:
        return candidates[0]
    kind = f"{mode} drawing" if mode is not None else "drawing"
    if not candidates:
        raise SessionDrawingSelectionError(
            f"Session has no {kind}; it has: {_describe_drawings(drawings)}."
        )
    raise SessionDrawingSelectionError(
        f"Session has {len(candidates)} {kind}s; select one: {_describe_drawings(candidates)}."
    )


@dataclass(frozen=True)
class SessionDocument:
    """Validated session envelope detached from caller-owned mutable mappings.

    The document is JSON: each resource is a descriptor
    (``SessionContainerResource``). The bytes of each resource stay beside it,
    as a source found by resource ID (a Session file's entry, a file, or bytes
    read from a JSON Session 27-50 once, when it was read). A mapping given
    to the constructor is read so too: an embedded resource of a JSON Session
    gives its bytes, and a descriptor without them is refused.

    ``render_session_drawings_cli`` without a re-save drops the resources'
    bytes (``_release_materialized_resource_data``). After that the
    document, and any drawing artifacts that share its resources, are no
    longer valid for saving or reuse.
    """

    _data: Mapping[str, object]
    source_path: Path | None = None
    _drawings: tuple[SessionDrawingParts, ...] = field(
        init=False, repr=False, compare=False
    )
    _resource_sources: dict[str, SessionResourceSource] = field(
        init=False, repr=False, compare=False
    )

    def __post_init__(self) -> None:
        data = copy.deepcopy(dict(self._data))
        if data.get("version") == CURRENT_SESSION_VERSION and _embeds_resource_bytes(data):
            # A mapping given here is a JSON Session; that form of the current
            # version never reached main (PD-OI-127). Its bytes stay beside it:
            # ``load_session_document(mapping, resources=...)``.
            raise SessionFormatError(retired_json_session_message("<mapping>"))
        self._adopt(data, CLI_SESSION_ADMISSION, None)

    @classmethod
    def _from_parsed(
        cls,
        data: dict[str, object],
        source_path: Path,
        sources: Mapping[str, SessionResourceSource],
    ) -> SessionDocument:
        """Keep a payload just parsed from ``source_path``: no caller holds it."""

        document = object.__new__(cls)
        object.__setattr__(document, "source_path", source_path)
        document._adopt(data, CLI_SESSION_ADMISSION, sources)
        return document

    @classmethod
    def _admitted(
        cls,
        data: Mapping[str, object],
        admission: SessionAdmission,
        sources: Mapping[str, SessionResourceSource] | None = None,
    ) -> SessionDocument:
        """A copy of ``data`` checked with the checks of ``admission``; its
        resources' bytes are embedded or in ``sources``."""

        document = object.__new__(cls)
        object.__setattr__(document, "source_path", None)
        document._adopt(copy.deepcopy(dict(data)), admission, sources)
        return document

    @classmethod
    def _built(
        cls,
        data: Mapping[str, object],
        sources: Mapping[str, SessionResourceSource] | None,
        source_path: Path | None = None,
    ) -> SessionDocument:
        """A checked copy of ``data``, built here, whose resources' bytes are in ``sources``."""

        document = object.__new__(cls)
        object.__setattr__(document, "source_path", source_path)
        document._adopt(copy.deepcopy(dict(data)), CLI_SESSION_ADMISSION, sources)
        return document

    def _adopt(
        self,
        data: dict[str, object],
        admission: SessionAdmission,
        sources: Mapping[str, SessionResourceSource] | None,
    ) -> None:
        expanded = expand_session_feature_catalog(data)
        # Checked once here; every later reader of the document trusts the proof.
        seal_protein_identity_manifest(expanded)
        # A JSON Session 27-50 is checked as that version wrote it, its bytes
        # embedded, before they move beside the document; a Session file's
        # document is checked with its entries.
        embedded = _validate_session_document(expanded, admission, None) if _embeds_resource_bytes(expanded) else None
        if embedded is None:
            _validate_session_document(expanded, admission, sources or {})
            expanded, resource_sources = _split_document_resources(expanded, sources)
        else:
            _check_embedded_resources(expanded)
            if embedded.refused is not None:
                raise SessionResourceError(str(embedded.refused)) from embedded.refused
            expanded, resource_sources = embedded.document, embedded.sources
        _check_resource_descriptors(expanded, resource_sources)
        version = expanded.get("version")
        if isinstance(version, int) and version <= MODE_SCOPED_SESSION_MAX_VERSION:
            from gbdraw.session_migration import session_with_cli_definition_fonts

            # Every reader of a Session 31-50 (replay, the Python API, the
            # upgrade, the re-save, Web Load's Python reader) reads the
            # definition font size its CLI command set as the override it means.
            expanded = session_with_cli_definition_fonts(expanded)
        object.__setattr__(self, "_data", expanded)
        object.__setattr__(self, "_resource_sources", resource_sources)
        object.__setattr__(self, "_drawings", read_session_drawings(expanded))
        if self.source_path is not None:
            object.__setattr__(self, "source_path", Path(self.source_path))

    @classmethod
    def _from_checked_move(
        cls,
        data: Mapping[str, object],
        sources: Mapping[str, SessionResourceSource],
    ) -> SessionDocument:
        """Keep the Session 51 that a checked Session 46-51 document moved to, unchecked.

        Only the CLI re-save keeps one (``_upgraded_session``): the document it
        writes holds every drawing of this one and is checked (OV-1815).
        """

        document = object.__new__(cls)
        object.__setattr__(document, "source_path", None)
        moved = dict(data)
        seal_protein_identity_manifest(moved)
        resources = moved.get("resources")
        object.__setattr__(document, "_data", moved)
        object.__setattr__(document, "_resource_sources", {
            resource_id: sources[resource_id] for resource_id in (resources if isinstance(resources, Mapping) else {})
        })
        object.__setattr__(document, "_drawings", read_session_drawings(moved))
        return document

    @property
    def resources(self) -> SessionResources:
        """The document's resources: each descriptor and the source of its bytes, by ID."""

        descriptors = self._data.get("resources")
        return SessionResources(descriptors if isinstance(descriptors, Mapping) else {}, self._resource_sources)

    @property
    def version(self) -> int:
        """Session envelope version."""

        version = self._data["version"]
        # The Session reader checked it as an integer when the document was adopted.
        assert isinstance(version, int)
        return version

    @property
    def drawings(self) -> tuple[SessionDrawing, ...]:
        """The Session's drawings in document order."""

        return tuple(_public_drawing(drawing) for drawing in self._drawings)

    def drawing(
        self,
        selector: str | None = None,
        *,
        mode: DrawingMode | None = None,
    ) -> SessionDrawing:
        """One drawing by ID or unique name; without one, the only drawing.

        ``mode`` restricts the choice to drawings of that mode. An unknown,
        ambiguous or missing selection raises
        :class:`SessionDrawingSelectionError`, which lists the drawings.
        """

        return _public_drawing(self._drawing_parts(selector, mode=mode))

    @property
    def active_drawing_id(self) -> str:
        """The ID of the drawing the Web app opens."""

        active = active_session_drawing(self._data, self._drawings)
        if active is None:
            raise SessionDrawingSelectionError("Session has no drawing.")
        return active.id

    @property
    def mode(self) -> DrawingMode | None:
        """The mode of the only drawing, or ``None`` without a drawing.

        A Session with several drawings raises
        :class:`SessionDrawingSelectionError`; use :meth:`drawing`.
        """

        if not self._drawings:
            return None
        return self._drawing_parts().mode

    @property
    def has_canonical_request(self) -> bool:
        """Whether the only drawing can enter the canonical typed bridge.

        A Session with several drawings raises
        :class:`SessionDrawingSelectionError`; use :meth:`drawing`.
        """

        if not self._drawings:
            return False
        return self._drawing_parts().request is not None

    def to_dict(self) -> dict[str, Any]:
        """Return a detached JSON copy of the document, without its resources' bytes.

        :attr:`resources` reads the bytes; :func:`save_session_document`
        writes both as a Session file.
        """

        data = copy.deepcopy(dict(self._data))
        thaw_protein_identity_manifest(data)
        return data

    def _drawing_parts(
        self,
        selector: str | None = None,
        *,
        mode: str | None = None,
    ) -> SessionDrawingParts:
        return _select_drawing(self._drawings, selector, mode=mode)


def _public_drawing(drawing: SessionDrawingParts) -> SessionDrawing:
    return SessionDrawing(
        id=drawing.id,
        name=drawing.name,
        mode=drawing.mode,
        has_canonical_request=drawing.request is not None,
    )


def session_drawing_artifacts(
    document: SessionDocument,
    drawing: str | None = None,
) -> SessionDrawingArtifacts:
    """The validated view of one drawing that the compatibility adapter reads."""

    return document._drawing_parts(drawing).artifacts


@dataclass
class _MaterializationLifetime:
    active: bool = True


@dataclass(frozen=True)
class MaterializedSession:
    """Materialized canonical resources with context-bounded path lifetime.

    ``resource_paths`` and any paths stored in a decoded request become invalid
    as soon as the owning ``materialize_session(...)`` context exits.
    """

    document: SessionDocument
    temp_directory: Path
    resource_paths: Mapping[str, Path]
    output_directory: Path
    _lifetime: _MaterializationLifetime

    @property
    def active(self) -> bool:
        """Whether temporary resources are still owned by an active context."""

        return self._lifetime.active


class _SessionMaterializationContext(AbstractContextManager[MaterializedSession]):
    def __init__(
        self,
        document: SessionDocument,
        *,
        output_directory: str | Path,
        temporary_directory: str | Path | None,
    ) -> None:
        raw_output_directory = str(output_directory).strip()
        if not raw_output_directory:
            raise SessionResourceError("A replay output directory is required.")
        self._document = document
        self._output_directory = Path(raw_output_directory)
        self._temporary_directory = (
            Path(temporary_directory) if temporary_directory is not None else None
        )
        self._owner: tempfile.TemporaryDirectory[str] | None = None
        self._materialized: MaterializedSession | None = None
        self._table_rows: AbstractContextManager[None] | None = None

    def __enter__(self) -> MaterializedSession:
        if self._materialized is not None:
            raise SessionResourceError("A session materialization context is single-use.")
        try:
            if self._temporary_directory is not None:
                self._temporary_directory.mkdir(parents=True, exist_ok=True)
            self._owner = tempfile.TemporaryDirectory(
                prefix="gbdraw-session-v31-",
                dir=(
                    str(self._temporary_directory)
                    if self._temporary_directory is not None
                    else None
                ),
            )
            temp_directory = Path(self._owner.name)
            resource_paths = _materialize_resources(
                self._document,
                temp_directory=temp_directory,
            )
            self._materialized = MaterializedSession(
                document=self._document,
                temp_directory=temp_directory,
                resource_paths=resource_paths,
                output_directory=self._output_directory,
                _lifetime=_MaterializationLifetime(),
            )
            # Sessions 31-39 read their Default colors, Label whitelist and
            # Qualifier priority rows as the current writer writes them, as
            # Web Load does (OV-148); the saved resource is not rewritten.
            version = self._document.version
            self._table_rows = legacy_table_rows(
                CANONICAL_SESSION_MIN_VERSION <= version < CURRENT_AUTHORITY_SESSION_MIN_VERSION
            )
            self._table_rows.__enter__()
            return self._materialized
        except SessionError:
            self._cleanup_after_failed_enter()
            raise
        except (OSError, ValidationError) as exc:
            self._cleanup_after_failed_enter()
            raise SessionResourceError(
                f"Canonical session resources could not be materialized: {exc}"
            ) from exc

    def __exit__(self, exc_type, exc_value, traceback) -> Literal[False]:
        if self._materialized is not None:
            self._materialized._lifetime.active = False
        if self._table_rows is not None:
            self._table_rows.__exit__(None, None, None)
        if self._owner is None:
            return False
        try:
            self._owner.cleanup()
        except OSError as cleanup_error:
            if exc_value is not None:
                if hasattr(exc_value, "add_note"):
                    exc_value.add_note(
                        f"Temporary session cleanup also failed: {cleanup_error}"
                    )
                return False
            raise SessionResourceError(
                "Temporary canonical session resources could not be cleaned up."
            ) from cleanup_error
        return False

    def _cleanup_after_failed_enter(self) -> None:
        if self._owner is None:
            return
        try:
            self._owner.cleanup()
        except OSError as cleanup_error:
            raise SessionResourceError(
                "Session materialization failed and temporary resources could not be cleaned up."
            ) from cleanup_error


def load_session_document(
    source: str | Path | Mapping[str, object] | SessionDocument,
    *,
    resources: SessionResources | None = None,
) -> SessionDocument:
    """Load and validate a session document without materializing resources.

    A mapping's resources either embed their bytes (a JSON Session 27-50) or
    are descriptors whose bytes ``resources`` holds: the ``resources`` of the
    document the mapping was read from with ``to_dict()``.
    """

    if isinstance(source, SessionDocument):
        return source
    if isinstance(source, Mapping):
        try:
            if resources is not None:
                return SessionDocument._built(source, resources.sources)
            return SessionDocument(source)
        except SessionError:
            raise
        except ValidationError as exc:
            raise _classify_validation_error(exc) from exc

    path = Path(source)
    try:
        payload, sources = _read_session_json(path)
    except ValidationError as exc:
        raise SessionFormatError(str(exc)) from exc
    if not isinstance(payload, dict):
        raise SessionFormatError("Session JSON must be an object.")
    try:
        return SessionDocument._from_parsed(payload, path, sources)
    except SessionError:
        raise
    except ValidationError as exc:
        raise _classify_validation_error(exc) from exc


def materialize_session(
    document: SessionDocument | Mapping[str, Any] | str | Path,
    *,
    output_directory: str | Path,
    temporary_directory: str | Path | None = None,
) -> AbstractContextManager[MaterializedSession]:
    """Create the sole owner of temporary canonical session resources."""

    return _SessionMaterializationContext(
        load_session_document(document),
        output_directory=output_directory,
        temporary_directory=temporary_directory,
    )


def _release_materialized_resource_data(materialized: MaterializedSession) -> None:
    """Drop each resource's embedded data once its file is materialized.

    Only for a document its caller owns and neither reads nor saves again:
    the CLI render without a re-save. The resource descriptors keep every
    other field, the materialized files hold the bytes, and the Session file
    is untouched. A re-save and the Python API keep the data.
    """

    _active_materialization(materialized)
    for resource_id in materialized.resource_paths:
        materialized.document._resource_sources.pop(resource_id, None)


def _active_materialization(materialized: MaterializedSession) -> None:
    if not isinstance(materialized, MaterializedSession):
        raise SessionConversionError("A MaterializedSession is required.")
    if not materialized.active:
        raise SessionResourceError(
            "Materialized session resources are no longer active; decode inside the context."
        )


def _with_saved_rule_captions(request: DiagramRequest) -> DiagramRequest:
    """The request of a saved Session with the rules of its color table read as saved: their captions, and the
    rules an older Reset fill color wrote, by the type colors of the request (``saved_rule_captions``).

    The color table is the Session's in either form: a table, or a file of the Session (the v0.14.5 Web app saved
    its rules so), which the request then holds as the table read. A color table file given on the CLI is no
    Session's: it is read as written (``read_color_table``).
    """

    from gbdraw.api.request_render import request_type_colors
    from gbdraw.io.colors import read_color_table, rule_captions_as_written
    from gbdraw.legend.table import saved_rule_captions
    from gbdraw.session_drawings import saved_reset_type_colors

    colors = request.options.colors
    if colors is None or (colors.color_table is None and colors.color_table_file is None):
        return request
    saved = colors.color_table
    if saved is None:
        # Read as written here, so the reading below reads each caption once.
        with rule_captions_as_written():
            saved = read_color_table(str(colors.color_table_file))
    if saved is None:
        return request
    color_table = saved_rule_captions(
        saved, lambda: saved_reset_type_colors(request_type_colors(colors), colors.default_colors_palette)
    )
    if color_table is colors.color_table:
        return request
    options = replace(request.options, colors=replace(colors, color_table=color_table, color_table_file=None))
    # Each request type takes its own options type, which mypy cannot pair.
    return cast("DiagramRequest", replace(cast(Any, request), options=options))


def _decode_drawing(
    materialized: MaterializedSession,
    drawing: SessionDrawingParts,
    *,
    stored_request_schema: int | None = None,
) -> DiagramRequest:
    """Decode one drawing's committed request within its resource lifetime.

    ``stored_request_schema`` is the schema of the request the file stored
    (None: the request's own); a schema-2 request takes its record labels
    from the Session's CLI arguments."""

    version = drawing.artifacts.version
    if drawing.request is None:
        if version >= CANONICAL_SESSION_MIN_VERSION:
            raise SessionConversionError("Settings-only Session has no biological render request; load a source in Web before generating.")
        raise SessionVersionError(
            "Sessions version 27 through 30 support internal CLI replay only and do not "
            "have a public typed-request conversion."
        )
    from gbdraw.session_request_codec import CanonicalRequestCodecError
    from gbdraw.api.session_compat import (
        decode_session_request,
        promote_legacy_session_similarity_alignment_request,
    )

    try:
        request = decode_session_request(
            version,
            _with_cli_record_presentations(
                materialized.document._data,
                drawing.request,
                drawing.request.get("schema") if stored_request_schema is None else stored_request_schema,
            ),
            resource_paths=materialized.resource_paths,
            output_directory=materialized.output_directory,
            resource_names=_loaded_file_names(drawing),
        )
        return promote_legacy_session_similarity_alignment_request(
            _with_saved_rule_captions(request),
            drawing.artifacts,
        )
    except (CanonicalRequestCodecError, ValidationError) as exc:
        raise SessionConversionError(str(exc)) from exc


def session_to_request(
    materialized: MaterializedSession,
    *,
    drawing: str | None = None,
) -> DiagramRequest:
    """Decode a canonical request within its resource lifetime.

    ``drawing`` selects a drawing by ID or name; without it the Session must
    have one drawing.
    """

    _active_materialization(materialized)
    return _decode_drawing(
        materialized,
        materialized.document._drawing_parts(drawing),
    )


@dataclass(frozen=True)
class _SessionDrawingRender:
    """One selected drawing and its decoded request with output overrides."""

    drawing: SessionDrawingParts
    request: DiagramRequest
    png_dpi: SessionPngDpi = SessionPngDpi(None, from_session=False)


def _drawing_output_request(
    request: DiagramRequest,
    drawing_id: str,
    *,
    several: bool,
    output_prefix: str | None,
    formats: str | tuple[str, ...] | None,
    overwrite: bool | None,
    embed_fonts: bool | None = None,
    dpi: float | None = None,
) -> DiagramRequest:
    """Apply the output overrides; several drawings get ``<base>_<id>``."""

    from gbdraw.api.requests import CircularBatchRequest

    if several:
        if output_prefix is not None:
            output_prefix = f"{output_prefix}_{drawing_id}"
        elif isinstance(request, CircularBatchRequest):
            request = replace(
                request,
                outputs=tuple(
                    replace(output, output_prefix=f"{output.output_prefix}_{drawing_id}")
                    for output in request.outputs
                ),
            )
        else:
            output_prefix = f"{request.output.output_prefix}_{drawing_id}"
    return with_request_output(
        request,
        output_prefix=output_prefix,
        formats=formats,
        overwrite=overwrite,
        embed_fonts=embed_fonts,
        dpi=dpi,
    )


def _plan_session_drawings(
    materialized: MaterializedSession,
    selectors: Sequence[str] | None,
    *,
    output_prefix: str | None = None,
    formats: str | tuple[str, ...] | None = None,
    overwrite: bool | None = None,
    embed_fonts: bool | None = None,
    dpi: float | None = None,
) -> tuple[_SessionDrawingRender, ...]:
    """Select drawings, decode their requests and name their outputs.

    Without selectors every drawing with a committed render is selected and
    the others are skipped with a notice; a named drawing without one is an
    error. The plan keeps document order. A PNG is drawn at ``dpi``, else at
    the PNG DPI the Session saved (:func:`read_session_png_dpi`), else at the
    default PNG DPI (300).
    """

    _active_materialization(materialized)
    document = materialized.document
    png = session_png_dpi(document._data, dpi)
    if selectors is None:
        selected = [drawing for drawing in document._drawings if drawing.request is not None]
        for drawing in document._drawings:
            if drawing.request is None:
                logger.warning(
                    "Drawing %r (%s) has no committed render and is skipped; "
                    "Generate it in the Web app first.",
                    drawing.id,
                    drawing.mode,
                )
        if not selected:
            raise SessionDrawingSelectionError(
                "Session has no drawing with a committed render; it has: "
                f"{_describe_drawings(document._drawings)}."
            )
    else:
        if isinstance(selectors, str):
            raise SessionDrawingSelectionError(
                "Select drawings with a sequence of IDs or names, not one string."
            )
        if not selectors:
            raise SessionDrawingSelectionError("Select at least one drawing.")
        chosen = [document._drawing_parts(selector) for selector in selectors]
        chosen_ids = [drawing.id for drawing in chosen]
        repeated = sorted({drawing_id for drawing_id in chosen_ids if chosen_ids.count(drawing_id) > 1})
        if repeated:
            raise SessionDrawingSelectionError(
                "Drawing(s) selected more than once: " + ", ".join(repeated) + "."
            )
        for drawing in chosen:
            if drawing.request is None:
                raise SessionDrawingSelectionError(
                    f"Drawing {drawing.id!r} has no committed render; Generate it in the Web app first."
                )
        selected = [drawing for drawing in document._drawings if drawing.id in chosen_ids]
    several = len(selected) > 1
    return tuple(
        _SessionDrawingRender(
            drawing=drawing,
            request=_drawing_output_request(
                _decode_drawing(materialized, drawing),
                drawing.id,
                several=several,
                output_prefix=output_prefix,
                formats=formats,
                overwrite=overwrite,
                embed_fonts=embed_fonts,
                dpi=png.dpi,
            ),
            png_dpi=png,
        )
        for drawing in selected
    )


@contextmanager
def _session_parse_cache(materialized: MaterializedSession) -> Iterator[None]:
    """Parse each materialized resource once for every drawing of one call.

    One ``PreparedBiologicalInputCache`` transaction spans the call, so its
    retention is the selected drawings' resources; the cache ends with the
    call. The callers decode the drawings inside it, as a Worker Generate
    decodes inside its transaction, so a decoded resource is keyed by its
    resource identity instead of by its value. An error of the body keeps its
    own type; opening or committing the cache raises
    :class:`SessionRenderError`.
    """

    from gbdraw.api.prepared import (
        PreparedBiologicalInputCache,
        PreparedResourceIdentity,
    )

    # Before the files are read: a closed materialization is a resource error.
    _active_materialization(materialized)
    body_failed = False
    try:
        identities: dict[str | Path, PreparedResourceIdentity] = {
            path: PreparedResourceIdentity(
                resource_id=resource_id,
                cache_token=f"session-{resource_id}",
                size=path.stat().st_size,
            )
            for resource_id, path in materialized.resource_paths.items()
        }
        with PreparedBiologicalInputCache().transaction(
            resource_paths=identities,
            diagnostics=None,
        ):
            try:
                yield
            except BaseException:
                body_failed = True
                raise
    except SessionError:
        raise
    except Exception as exc:
        if body_failed:
            raise
        raise SessionRenderError(f"Canonical session rendering failed: {exc}") from exc


def _resource_original_names(fields: Mapping[str, object]) -> Mapping[str, object]:
    """``webFiles.resourceOriginalNames`` of a Session or of a drawing's view (``SessionProjectWebFiles``): the file
    the user chose for each resource, by resource ID; empty when the Session stores none."""

    web_files = fields.get("webFiles")
    if not isinstance(web_files, Mapping):
        return {}
    names = cast(SessionProjectWebFiles, web_files).get("resourceOriginalNames")
    return names if isinstance(names, Mapping) else {}


def _loaded_file_names(drawing: SessionDrawingParts) -> dict[str, str]:
    """The name Web Load gives each file of ``drawing``, by resource ID
    (:func:`gbdraw.session_migration.drawing_loaded_resource_names`): the replay's input summary names the file by it,
    and the request decoder reads the file's name rules from it (a depth file named .bed, OV-3889), as the Web Worker reads
    them from the name of the file Web Load made, never from the name of the copy the replay reads (review r4a R-2)."""

    from gbdraw.session_migration import drawing_loaded_resource_names

    return drawing_loaded_resource_names(drawing.artifacts.fields)


def _render_session_drawing_plans(
    materialized: MaterializedSession,
    plans: Sequence[_SessionDrawingRender],
    *,
    include_feature_catalog: bool = False,
) -> dict[str, RequestRenderResult | CircularBatchRenderResult]:
    """Render planned drawings inside the call's :func:`_session_parse_cache`.

    Its callers (``render_session``, ``render_session_drawings`` and the CLI's
    ``render_session_drawings_cli``) open that cache around decoding and
    rendering; without it a decoded resource is keyed by its value and the
    drawings parse their records again.
    """

    from gbdraw.api.input_summary import log_one_circle_omissions
    from gbdraw.api.request_render import CircularBatchRenderResult
    from gbdraw.api.session_compat import render_session_compatible_request

    _active_materialization(materialized)
    results: dict[str, RequestRenderResult | CircularBatchRenderResult] = {}
    try:
        for plan in plans:
            with noting_session_png_dpi(plan.png_dpi):
                result = render_session_compatible_request(
                    plan.request,
                    plan.drawing.artifacts,
                    include_feature_catalog=include_feature_catalog,
                )
            # The decoded request names each file as Web Load does (its file_names), as the build of a request
            # names its own.
            for item in result.items if isinstance(result, CircularBatchRenderResult) else (result,):
                log_one_circle_omissions(item.input_summary)
            results[plan.drawing.id] = result
    except SessionError:
        raise
    except Exception as exc:
        raise SessionRenderError(f"Canonical session rendering failed: {exc}") from exc
    return results


def render_session(
    materialized: MaterializedSession,
    *,
    drawing: str | None = None,
    dpi: float | None = None,
) -> RequestRenderResult | CircularBatchRenderResult:
    """Decode and render a canonical session while its resources are active.

    ``drawing`` selects a drawing by ID or name; without it the Session must
    have one drawing. A PNG is drawn at ``dpi``, else at the PNG DPI the
    Session saved (:func:`read_session_png_dpi`), else at the default PNG
    DPI (300).
    """

    with _session_parse_cache(materialized):
        selected = materialized.document._drawing_parts(drawing)
        png = session_png_dpi(materialized.document._data, dpi)
        plan = _SessionDrawingRender(
            selected,
            with_request_output(_decode_drawing(materialized, selected), dpi=png.dpi),
            png_dpi=png,
        )
        return _render_session_drawing_plans(materialized, (plan,))[selected.id]


def render_session_drawings(
    materialized: MaterializedSession,
    *,
    drawings: Sequence[str] | None = None,
    output_prefix: str | None = None,
    formats: str | tuple[str, ...] | None = None,
    overwrite: bool | None = None,
    dpi: float | None = None,
) -> dict[str, RequestRenderResult | CircularBatchRenderResult]:
    """Render several drawings of a materialized Session together.

    ``drawings`` selects drawings by ID or name. By default every drawing
    with a committed render is rendered and the others are skipped with a
    logged notice; naming a drawing without one raises
    :class:`SessionDrawingSelectionError`.

    One drawing keeps its output names. Several drawings write
    ``<base>_<id>``, where ``<base>`` is ``output_prefix`` or the drawing's
    own prefix; a Circular batch inside still appends ``_<n>``. Every output
    path of every selected drawing is checked before the first file is
    written, and each resource is parsed once for all drawings. The results
    are keyed by drawing ID in document order. A PNG is drawn at ``dpi``,
    else at the PNG DPI the Session saved (:func:`read_session_png_dpi`),
    else at the default PNG DPI (300).
    """

    from gbdraw.api.request_render import preflight_diagram_request_outputs

    with _session_parse_cache(materialized):
        plans = _plan_session_drawings(
            materialized,
            drawings,
            output_prefix=output_prefix,
            formats=formats,
            overwrite=overwrite,
            dpi=dpi,
        )
        try:
            preflight_diagram_request_outputs(tuple(plan.request for plan in plans))
        except ValidationError as exc:
            raise SessionRenderError(f"Canonical session rendering failed: {exc}") from exc
        # A copy typed as the public union (``dict`` is invariant in its values).
        return dict(_render_session_drawing_plans(materialized, plans))


@dataclass(frozen=True)
class _DrawingBuild:
    """One drawing to write: its mode, resolved request and Web-owned fields."""

    mode: str
    request: DiagramRequest | None
    state: Mapping[str, Any]
    id: str | None = None
    name: str | None = None


_RESERVED_DRAWING_FIELDS = frozenset(
    {"format", "version", "createdAt", "renderRequest", "resources"}
)


def _build_session_document_from_drawings(
    drawings: Sequence[_DrawingBuild],
    *,
    base: SessionDocument | None = None,
    title: str | None = None,
    created_at: datetime | None = None,
    active_drawing: str | None = None,
    web_file_inventory: Mapping[str, object] | None = None,
    resources: SessionResources | None = None,
) -> SessionDocument:
    """Build a current (Session 51) document from already-resolved drawings.

    With a ``base`` (a Session 51) the drawings replace its drawings of their
    IDs and the other drawings stay; otherwise the drawings are the
    Session's, in the given order (D-15-125). ``resources`` are the
    resources of the Session being saved again: equal bytes keep their IDs,
    and those that no request or Web file binding names are dropped. A
    drawing's ``state`` holds its own mode's slice only: another mode's
    (the retired ``modes`` key of Sessions 46-50) is refused.
    """

    for drawing in drawings:
        other = other_mode_fields(drawing.state, drawing.mode)
        if other:
            raise SessionFormatError(
                f"A {drawing.mode} drawing's state cannot hold "
                + ", ".join(other)
                + "; give that mode a drawing of its own."
            )
    encoded = _encoded_drawings(
        drawings, allocate=base is None, resources=resources, named_by=() if base is None else (base._data,),
    )
    active = _active_drawing_index(encoded, active_drawing)
    if base is not None:
        if base.version < DRAWINGS_SESSION_MIN_VERSION:
            raise SessionFormatError(
                f"A Session {base.version} moves to drawings before it is saved again."
            )
        return _drawings_session_document(
            base,
            dict(zip(encoded.ids, encoded.views, strict=True)),
            encoded,
            title=title,
            created_at=created_at,
            web_file_inventory=web_file_inventory,
        )
    timestamp = created_at or datetime.now(timezone.utc)
    views = [
        _enveloped(view, DRAWINGS_SESSION_MIN_VERSION, timestamp, encoded.resources)
        for view in encoded.views
    ]
    _finish_views(
        dict(zip(encoded.ids, views, strict=True)), encoded.sources, title=title, web_file_inventory=web_file_inventory,
    )
    if resources:
        from gbdraw.session_resources import drawing_resource_ids

        referenced = set().union(*(drawing_resource_ids(view) for view in views))
        for view in views:
            _keep_resources(view, referenced | (set(encoded.resources) - set(resources.descriptors)))
    try:
        fields = write_session_drawings(views, ids=encoded.ids, names=encoded.names, active=active)
    except ValidationError as exc:
        raise SessionFormatError(str(exc)) from exc
    return SessionDocument._built(fields, encoded.sources)


def _mode_scoped_document(
    drawing: _DrawingBuild,
    *,
    created_at: datetime | None = None,
    web_file_inventory: Mapping[str, object] | None = None,
    resources: SessionResources | None = None,
    source: Mapping[str, object] | None = None,
) -> SessionDocument:
    """The checked mode-scoped (Session 48) document of one drawing upgraded
    from a Session 31-45 (``source``), before its move to drawings."""

    data, sources = _mode_scoped_data(
        drawing, created_at=created_at, web_file_inventory=web_file_inventory, resources=resources, source=source,
    )
    return SessionDocument._built(data, sources)


def _mode_scoped_document_of_request(
    request: DiagramRequest,
    *,
    resolved: bool,
    created_at: datetime | None,
) -> SessionDocument:
    """:func:`_mode_scoped_document` of one request, resolved here unless ``resolved``
    (:func:`gbdraw.session_io.build_session_json` builds on it)."""

    (build,) = (
        (_DrawingBuild(mode=_diagram_request_mode(request), request=request, state={}),)
        if resolved
        else _drawing_builds(request, None)
    )
    return _mode_scoped_document(build, created_at=created_at)


def _mode_scoped_data(
    drawing: _DrawingBuild,
    *,
    created_at: datetime | None = None,
    web_file_inventory: Mapping[str, object] | None = None,
    resources: SessionResources | None = None,
    source: Mapping[str, object] | None = None,
) -> tuple[dict[str, object], dict[str, SessionResourceSource]]:
    """The mode-scoped (Session 48) data of one drawing of an older Session,
    not yet checked, and the sources of its resources' bytes; the move to
    drawings (:func:`gbdraw.session_drawings.drawings_document_from_mode_scoped`)
    reads its ``modes`` and ``ui.mode``. ``resources`` are the source's, and
    answer to the names the ``source`` Session gives them."""

    named_by = () if source is None else (source,)
    encoded = _encoded_drawings((drawing,), allocate=True, resources=resources, named_by=named_by)
    (view,) = encoded.views
    data = _enveloped(
        view, MODE_SCOPED_SESSION_MAX_VERSION, created_at or datetime.now(timezone.utc), encoded.resources,
    )
    # A Session 50 holds no field Session 51 added (an older Session, read by the Web, holds their defaults).
    if "modes" in data:
        data["modes"] = {
            mode: mode_slice_of_version(slice_, MODE_SCOPED_SESSION_MAX_VERSION) for mode, slice_ in data["modes"].items()
        }
    if web_file_inventory is not None:
        _attach_current_web_file_bindings(data, web_file_inventory, encoded.sources, named_by=named_by)
    if resources:
        _drop_unreferenced_resources(data, resources.descriptors)
    normalize_current_session_artifacts(data)
    return data, encoded.sources


@dataclass(frozen=True)
class _EncodedDrawings:
    """Drawings with their requests encoded through one resource table."""

    views: list[dict[str, Any]]
    ids: list[str]
    names: list[str]
    resources: dict[str, Any]
    # The source of each resource's bytes; binding Web files adds to it.
    sources: dict[str, SessionResourceSource]


def _encoded_drawings(
    drawings: Sequence[_DrawingBuild],
    *,
    allocate: bool,
    resources: SessionResources | None,
    named_by: Sequence[Mapping[str, object]] = (),
) -> _EncodedDrawings:
    """The one-drawing view of each drawing, its request encoded through one
    resource table that starts from ``resources``, which answer to the names
    the Sessions ``named_by`` give that drawing's references to them (D-46,
    D-53). New drawings (``allocate``)
    get their IDs and names from their modes; drawings saved again keep
    theirs."""

    from gbdraw.session_request_codec import (
        CanonicalRequestCodecError,
        encode_canonical_request,
    )
    from gbdraw.session_resources import SessionResourceTable
    from gbdraw.api.session_compat import (
        project_legacy_similarity_alignment_for_current_write,
    )

    table = SessionResourceTable(resources, named_by)
    views: list[dict[str, Any]] = []
    taken_ids: list[str] = []
    names: list[str] = []
    file_names: dict[str, str] = {}
    for drawing in drawings:
        if allocate:
            try:
                drawing_id, name = allocate_session_drawing(
                    drawing.mode,
                    requested_id=drawing.id,
                    requested_name=drawing.name,
                    taken_ids=taken_ids,
                )
            except ValidationError as exc:
                raise SessionFormatError(str(exc)) from exc
        else:
            drawing_id, name = drawing.id or drawing.mode, drawing.name or ""
        taken_ids.append(drawing_id)
        names.append(name)
        # The views are assembled from new mappings; SessionDocument(data)
        # detaches the document from ``drawing.state`` with one deep copy.
        state = dict(drawing.state)
        conflicting = _RESERVED_DRAWING_FIELDS & set(state)
        if conflicting:
            raise SessionFormatError(
                "Session drawing state cannot replace canonical field(s): "
                + ", ".join(sorted(conflicting))
                + "."
            )
        try:
            encoded = (
                encode_canonical_request(
                    project_legacy_similarity_alignment_for_current_write(drawing.request),
                    table=table.for_drawing(drawing_id),
                )
                if drawing.request is not None
                else None
            )
        except (CanonicalRequestCodecError, ValidationError) as exc:
            raise SessionConversionError(str(exc)) from exc
        payload = encoded.payload if encoded is not None else None
        if encoded is not None:
            for resource_id, file_name in encoded.file_names.items():
                # A resource of the Session saved again is read from a copy; its own Session names it.
                if resources is None or resource_id not in resources.descriptors:
                    file_names.setdefault(resource_id, file_name)
        view: dict[str, Any] = {
            "renderRequest": payload,
            "results": [],
            "editorState": {"featureCatalog": None},
        }
        view.update(state)
        editor_state = view.get("editorState")
        if isinstance(editor_state, Mapping):
            normalized_editor_state = dict(editor_state)
            normalized_editor_state.setdefault("featureCatalog", None)
            view["editorState"] = normalized_editor_state
        if payload is None:
            view["ui"] = {**dict(view.get("ui") or {}), "mode": drawing.mode}
        views.append(view)
    try:
        held = table.resources()
    except (CanonicalRequestCodecError, ValidationError) as exc:
        raise SessionConversionError(str(exc)) from exc
    _store_original_names(views, file_names, held.descriptors)
    return _EncodedDrawings(views, taken_ids, names, dict(held.descriptors), dict(held.sources))


def _store_original_names(
    views: Sequence[dict[str, object]],
    file_names: Mapping[str, str],
    descriptors: Mapping[str, SessionContainerResource],
) -> None:
    """Store in each view's ``webFiles.resourceOriginalNames`` the name each file was given as, where the Session
    stores it under another (a safe or numbered name), as the Web writer does: Web Load names the file by it, and a
    replay reads the file's name rules from it (a depth file named .bed, D-36). A name the view holds stays, and the
    others follow it; every view gets the same names, as the project holds one map. (The CLI sidecar names its files
    by their Web file bindings, which Web Load and the replay read first.)"""

    original = {
        resource_id: name
        for resource_id, name in file_names.items()
        if resource_id in descriptors and name != descriptors[resource_id]["name"]
    }
    if not original:
        return
    for view in views:
        stored = view.get("webFiles")
        web_files = dict(stored) if isinstance(stored, Mapping) else {}
        held = dict(_resource_original_names(view))
        web_files["resourceOriginalNames"] = {
            **held, **{resource_id: name for resource_id, name in original.items() if resource_id not in held},
        }
        view["webFiles"] = web_files


def _active_drawing_index(encoded: _EncodedDrawings, active_drawing: str | None) -> int | None:
    """The index of the drawing whose ID or name is ``active_drawing``."""

    if active_drawing is None:
        return None
    for index, (drawing_id, name) in enumerate(zip(encoded.ids, encoded.names, strict=True)):
        if active_drawing in (drawing_id, name):
            return index
    raise SessionDrawingSelectionError(
        f"active_drawing {active_drawing!r} names none of the drawings: "
        + ", ".join(encoded.ids)
        + "."
    )


def _enveloped(
    view: Mapping[str, Any],
    version: int,
    created_at: datetime,
    resources: Mapping[str, Any],
) -> dict[str, Any]:
    """``view`` behind the Session envelope, in the written key order."""

    return {
        "format": SESSION_FORMAT,
        "version": version,
        "createdAt": created_at.isoformat(),
        "renderRequest": view["renderRequest"],
        "resources": resources,
        **{key: value for key, value in view.items() if key != "renderRequest"},
    }


def _finish_views(
    views: Mapping[str, dict[str, object]],
    sources: dict[str, SessionResourceSource],
    *,
    title: str | None,
    web_file_inventory: Mapping[str, object] | None,
    named_by: Sequence[Mapping[str, object]] = (),
) -> None:
    """Bind the Web files of each view (by drawing ID; their bytes' sources go
    to ``sources``; held resources answer to the names the Sessions
    ``named_by`` give that drawing's references to them), set the Session
    title and normalize its artifacts."""

    for drawing_id, view in views.items():
        if web_file_inventory is not None:
            _attach_current_web_file_bindings(
                view, web_file_inventory, sources, named_by=named_by, drawing_id=drawing_id,
            )
        if title is not None:
            view["title"] = str(title)
        normalize_current_session_artifacts(view)


def _build_session_document_from_resolved_request(
    request: DiagramRequest,
    *,
    title: str | None = None,
    created_at: datetime | None = None,
    adjunct: Mapping[str, object] | None = None,
    web_file_inventory: Mapping[str, object] | None = None,
    resources: SessionResources | None = None,
) -> SessionDocument:
    """Build a one-drawing current document from an already-resolved request."""

    return _build_session_document_from_drawings(
        (_DrawingBuild(mode=_diagram_request_mode(request), request=request, state=adjunct or {}),),
        title=title,
        created_at=created_at,
        web_file_inventory=web_file_inventory,
        resources=resources,
    )


def _drawings_session_document(
    base: SessionDocument,
    views: dict[str, dict[str, object]],
    encoded: _EncodedDrawings,
    *,
    title: str | None,
    created_at: datetime | None,
    web_file_inventory: Mapping[str, object] | None,
) -> SessionDocument:
    """A Session 51 saved again: each view replaces the base drawing of its ID.

    The resources that no drawing names any more are dropped before the
    writer, which refuses them.
    """

    from gbdraw.session_resources import drawing_resource_ids

    shared = dict(encoded.resources)
    for view in views.values():
        view["resources"] = shared
    _finish_views(
        views, encoded.sources, title=title, web_file_inventory=web_file_inventory,
        named_by=(base._data,),
    )
    kept = [drawing.artifacts.fields for drawing in base._drawings if drawing.id not in views]
    referenced = set().union(*(drawing_resource_ids(fields) for fields in (*views.values(), *kept)))
    for view in views.values():
        _keep_resources(view, referenced)
    try:
        fields = replace_session_drawings(base._data, views)
    except ValidationError as exc:
        raise SessionFormatError(str(exc)) from exc
    return SessionDocument._built({
        "format": SESSION_FORMAT,
        "createdAt": (created_at or datetime.now(timezone.utc)).isoformat(),
        **fields,
    }, encoded.sources)


def _drop_unreferenced_resources(
    data: dict[str, Any],
    previous: Mapping[str, Any],
) -> None:
    """Drop the previous resources that the requests and Web files no longer name."""

    from gbdraw.session_resources import drawing_resource_ids

    referenced = set().union(
        *(drawing_resource_ids(drawing.artifacts.fields) for drawing in read_session_drawings(data))
    )
    _keep_resources(data, referenced | (set(data["resources"]) - set(previous)))


def _keep_resources(data: dict[str, Any], kept: set[str]) -> None:
    """Keep only the resources ``kept`` names in ``data``, and their original names."""

    data["resources"] = {
        resource_id: descriptor
        for resource_id, descriptor in data["resources"].items()
        if resource_id in kept
    }
    original_names = _resource_original_names(data)
    if original_names:
        data["webFiles"] = {
            **data["webFiles"],
            "resourceOriginalNames": {
                resource_id: name
                for resource_id, name in original_names.items()
                if resource_id in data["resources"]
            },
        }


def _diagram_request_mode(request: DiagramRequest) -> str:
    from gbdraw.api.requests import LinearDiagramRequest

    return "linear" if isinstance(request, LinearDiagramRequest) else "circular"


def _drawing_builds(
    request: DiagramRequest | None,
    drawings: Sequence[DiagramRequest | SessionDrawingSpec] | None,
) -> tuple[_DrawingBuild, ...]:
    """Resolve the requests of ``request`` or ``drawings`` (exactly one)."""

    from gbdraw.api.requests import CircularBatchRequest, CircularDiagramRequest, LinearDiagramRequest
    from gbdraw.api.session_compat import resolve_session_write_request

    if (request is None) == (drawings is None):
        raise SessionFormatError("Pass either request or drawings.")
    items: Sequence[DiagramRequest | SessionDrawingSpec] = (
        (request,) if request is not None else tuple(drawings or ())
    )
    builds: list[_DrawingBuild] = []
    for item in items:
        spec = (
            item
            if isinstance(item, SessionDrawingSpec)
            else SessionDrawingSpec(request=item)
        )
        if spec.request is not None and not isinstance(
            spec.request,
            (CircularDiagramRequest, CircularBatchRequest, LinearDiagramRequest),
        ):
            raise SessionFormatError(
                "A Session drawing takes a typed diagram request or a SessionDrawingSpec."
            )
        mode = _diagram_request_mode(spec.request) if spec.request is not None else spec.mode
        if mode is None:
            raise SessionFormatError("A Session drawing without a request needs a mode.")
        if spec.mode is not None and spec.mode != mode:
            raise SessionFormatError(
                f"Session drawing mode {spec.mode!r} does not match its {mode} request."
            )
        try:
            resolved = resolve_session_write_request(spec.request) if spec.request is not None else None
        except ValidationError as exc:
            raise SessionConversionError(str(exc)) from exc
        builds.append(
            _DrawingBuild(
                mode=mode,
                request=resolved,
                state=spec.state or {},
                id=spec.id,
                name=spec.name,
            )
        )
    return tuple(builds)


def build_session_document(
    request: DiagramRequest | None = None,
    *,
    drawings: Sequence[DiagramRequest | SessionDrawingSpec] | None = None,
    title: str | None = None,
    created_at: datetime | None = None,
    active_drawing: str | None = None,
    web_file_inventory: Mapping[str, Any] | None = None,
) -> SessionDocument:
    """Build a current-version document from one request or several drawings.

    Pass ``request`` for a one-drawing Session, or ``drawings`` (typed
    requests or :class:`SessionDrawingSpec` values) in drawing order.
    ``active_drawing`` names the drawing the Web app opens. A drawing's
    ``state`` may contain Web/editor fields such as ``ui`` or ``results``; it
    cannot replace canonical envelope fields, and it holds its own mode's
    draft only: another mode's slice (``state["modes"]["linear"]`` on a
    Circular drawing) raises :class:`SessionFormatError`. The current
    Session version is 51: it keeps the drawings in the given order, any
    number of them, several of one mode, and drawings without a request.
    Each drawing gets its ID and name from its mode (``circular``,
    ``circular-2``; ``Circular``, ``Circular 2``).
    """

    return _build_session_document_from_drawings(
        _drawing_builds(request, drawings),
        title=title,
        created_at=created_at,
        active_drawing=active_drawing,
        web_file_inventory=web_file_inventory,
    )


@dataclass(frozen=True)
class DrawingRequestReplacement:
    """One drawing with a new request: its spec, with its ID, name and Web state, and the Session with it there.

    ``result_dropped`` says that the drawing's saved Result, which drew the
    old request, was dropped; the next Generate draws the drawing again.
    """

    drawing: SessionDrawingSpec
    document: SessionDocument
    result_dropped: bool


def replace_drawing_request(
    document: SessionDocument,
    selector: str,
    request: DiagramRequest,
    *,
    keep_result: bool = False,
) -> DrawingRequestReplacement:
    """``document`` with the request of its drawing ``selector`` replaced and everything else kept.

    The drawing keeps its ID, name and Web state (settings draft, Legend and
    feature edits, ``ui``, editor state); the other drawings, the title and
    the resources stay. Its saved Result drew the old request, so it is
    dropped, unless ``keep_result`` (the request draws the same figure).
    A file the request reads, under the name Web Load gives this drawing's
    reference to a held resource of equal bytes (its own Web file binding
    name, else its original or stored name; a replayed request names each
    copy so, by its ``file_names``), keeps that resource's ID; a file under
    another name, the name of a replay's copy included, takes a resource of
    its own (D-53, OV-4124).
    """

    if document.version < DRAWINGS_SESSION_MIN_VERSION:
        raise SessionFormatError(
            f"A Session {document.version} moves to drawings before a drawing's request is replaced."
        )
    from gbdraw.session_migration import project_session_adjunct_for_current_write

    parts = document._drawing_parts(selector)
    state, web_file_inventory = project_session_adjunct_for_current_write(
        parts.artifacts.fields, document.resources, source_version=CURRENT_SESSION_VERSION
    )
    dropped = not keep_result and bool(parts.results)
    if not keep_result:
        _drop_results(state)
    spec = SessionDrawingSpec(request=request, mode=parts.mode, id=parts.id, name=parts.name, state=state)
    title = parts.artifacts.fields.get("title")
    replaced = _build_session_document_from_drawings(
        _drawing_builds(None, (spec,)),
        base=document,
        title=title if isinstance(title, str) else None,
        web_file_inventory=web_file_inventory,
        resources=document.resources,
    )
    return DrawingRequestReplacement(spec, replaced, dropped)


def _write_session_document(
    path: str | Path,
    document: SessionDocument,
    *,
    overwrite: bool,
) -> SessionDocument:
    """Write one built session document through a staged commit."""

    try:
        _preflight_session_output(path, overwrite=overwrite)
        # The document was validated when it was built.
        _write_validated_session_file(path, document._data, document._resource_sources, overwrite=overwrite)
    except ValidationError as exc:
        raise SessionFormatError(str(exc)) from exc
    return document


def _preflight_session_output(path: str | Path, *, overwrite: bool) -> None:
    """Refuse a Session output path before anything is built or written."""

    output_path = Path(path)
    refuse_json_session_output(output_path)
    preflight_output_paths((output_path,), overwrite=True)
    if (output_path.exists() or output_path.is_symlink()) and not overwrite:
        raise OutputExistsError((output_path,), subject="Session output")


def save_session_document(
    path: str | Path,
    request: DiagramRequest | None = None,
    *,
    drawings: Sequence[DiagramRequest | SessionDrawingSpec] | None = None,
    document: SessionDocument | None = None,
    title: str | None = None,
    created_at: datetime | None = None,
    active_drawing: str | None = None,
    web_file_inventory: Mapping[str, Any] | None = None,
    overwrite: bool = False,
) -> SessionDocument:
    """Build and write a current canonical session through a staged commit.

    Pass ``document`` alone to write a document that is built already (the
    ``document`` of :func:`paste_region_drawing` or of
    :func:`upgrade_session_document`) as it is.
    """

    if document is not None:
        if any(value is not None for value in (request, drawings, title, created_at, active_drawing, web_file_inventory)):
            raise SessionFormatError("A built Session document is saved alone, without a request, drawings or fields.")
        return _write_session_document(path, document, overwrite=overwrite)
    try:
        # A refused output is reported before the drawings are rendered.
        _preflight_session_output(path, overwrite=overwrite)
    except ValidationError as exc:
        raise SessionFormatError(str(exc)) from exc
    document = build_session_document(
        request,
        drawings=drawings,
        title=title,
        created_at=created_at,
        active_drawing=active_drawing,
        web_file_inventory=web_file_inventory,
    )
    return _write_session_document(path, document, overwrite=overwrite)


@dataclass(frozen=True)
class SessionUpgrade:
    """A Session in the current version, from :func:`upgrade_session_document`.

    ``warnings`` has one line per drawing whose Results the upgrade dropped,
    naming each dropped Result; the same lines are logged as warnings.
    Rendering the drawing and saving the Session writes new Results.
    """

    document: SessionDocument
    warnings: tuple[str, ...] = ()


# Why an upgrade drops a drawing's stored Results (:func:`_dropped_results_warning`).
_NO_FEATURE_CATALOG = "Session {version} saved no feature catalog for them"
_RULE_ROWS_MOVED = (
    f"their Legend keys the rows of color rules by caption, and Session {CURRENT_SESSION_VERSION} keys those rows by rule"
)


def _dropped_results_warning(
    source_version: int,
    drawing_id: str,
    results: Any,
    reason: str,
) -> str | None:
    if not isinstance(results, list) or not results:
        return None
    names = ", ".join(
        repr(result.get("name"))
        if isinstance(result, Mapping) and isinstance(result.get("name"), str)
        else f"#{index + 1}"
        for index, result in enumerate(results)
    )
    return (
        f"Upgrading Session {source_version} to {CURRENT_SESSION_VERSION} dropped "
        f"the {drawing_id} drawing's {len(results)} Result(s) {names}: "
        f"{reason.format(version=source_version)}. Render the drawing "
        "and save the Session to write new Results."
    )


# The stored Results of a Session 27-39 that a Session 51 cannot hold, by
# the ID of the Session 51 drawing they belong to (OV-1659).
StoredResults = dict[str, list[SessionResult]]


# Where a Session 27-44 holds its Result set: the top level, its one set (a
# Session before 46 has no ``otherModeResult``).
LegacyResultSetPath = Literal[""]
# The file Result set each Session 51 drawing of a Session 27-44 took, by the
# drawing's ID: the drawing that holds the file's request or its set-aside
# Results (D-15-130). A drawing that took none is not named.
LegacyResultSetSources = dict[str, LegacyResultSetPath]


class LegacyDrawings(NamedTuple):
    """:func:`drawings_document_from_legacy` of a Session 27-44."""

    document: GbdrawSession51
    stored_results: StoredResults
    result_set_sources: LegacyResultSetSources
    repairs: tuple[DraftMigrationRepair, ...]
    moved_annotation_targets: int
    # The document's resources: its descriptors and their bytes' sources.
    resources: SessionResources
    # The moves of the rule rows' Legend edits to the rules' ids, by mode slice (the drawing's mode): the stored
    # Results still key those rows by caption, and Web Load moves them with these (OV-4380).
    rule_row_rekeys: tuple[LegendRuleRowRekey, ...]


def _set_aside_results(stored_results: StoredResults, drawing_id: str, state: dict[str, Any]) -> None:
    """Move the Results a Session 51 cannot hold out of ``state`` (OV-1659).

    Those of a Session 27-30 have no request and those of a Session 31-39 no
    feature catalog; a current Result needs both. Web Load shows them from
    ``stored_results`` and Save refuses them until one Generate.
    """

    results = state.get("results")
    if isinstance(results, list) and results:
        stored_results[drawing_id] = cast(list[SessionResult], results)
    state["results"] = []
    state.pop("runMetadata", None)


def _drop_results(state: dict[str, Any]) -> None:
    """Drop the Results of a drawing's ``state`` that keeps its request, with their catalog, which names their
    features; the drawing waits for its next render."""

    _set_aside_results({}, "", state)
    editor_state = state.get("editorState")
    state["editorState"] = {**(editor_state if isinstance(editor_state, Mapping) else {}), "featureCatalog": None}


def _upgrade_mode_scoped_session(
    loaded: SessionDocument,
    temporary_directory: str | Path | None,
) -> SessionDocument:
    """A Session 46 or 47 as the current version, every drawing kept.

    Session 46 gets the Legend edits of each slice keyed by row key (47).
    The stored protein results of each Linear drawing go to each record's
    search frame (48, OV-1145): only their resources' bytes change, under
    their stored IDs.
    """

    from gbdraw.api.session_compat import (
        describe_unmatched_frame_item,
        drawn_frame_protein_results_to_search_frame,
        search_frame_protein_resources,
        stores_protein_results,
    )

    data = dict(loaded._data)
    if loaded.version < ROW_KEYED_LEGEND_SESSION_MIN_VERSION:
        data, _outcomes = session_legend_edits_by_row_key(data)
    drawings = [
        drawing for drawing in loaded._drawings
        if drawing.mode == "linear" and stores_protein_results(drawing.request)
    ]
    if drawings:
        from gbdraw.api.request_render import plan_request

        replaced: dict[str, bytes] = {}
        with materialize_session(
            loaded, output_directory=Path("."), temporary_directory=temporary_directory,
        ) as materialized:
            for drawing in drawings:
                assert drawing.request is not None  # stores_protein_results
                request = _decode_drawing(materialized, drawing)
                try:
                    converted, unmatched = drawn_frame_protein_results_to_search_frame(
                        plan_request(request), request,
                    )
                    if unmatched:
                        raise SessionConversionError(
                            f"Cannot upgrade drawing {drawing.id!r} to Session {CURRENT_SESSION_VERSION}: "
                            f"{describe_unmatched_frame_item(unmatched[0])}."
                        )
                    for resource_id, content in search_frame_protein_resources(
                        drawing.request, request, converted,
                    ).items():
                        if replaced.get(resource_id, content) != content:
                            raise SessionConversionError(
                                f"Session resource {resource_id!r} holds two different protein results."
                            )
                        replaced[resource_id] = content
                except SessionError:
                    raise
                except ValidationError as exc:
                    raise SessionConversionError(str(exc)) from exc
        resources = _with_resource_bytes(loaded.resources, replaced)
        data["resources"] = dict(resources.descriptors)
        return SessionDocument._built({**data, "version": MODE_SCOPED_SESSION_MAX_VERSION}, resources.sources)
    return SessionDocument._built({**data, "version": MODE_SCOPED_SESSION_MAX_VERSION}, loaded._resource_sources)


def _hold_temporary_sources(document: SessionDocument, directory: Path) -> None:
    """Hold in memory the bytes of ``document``'s resources read from files under ``directory``.

    A document built while its source's resources are materialized may take
    a new resource from a materialized file, which goes with the directory.
    """

    from gbdraw.session_container import BytesResourceSource, FileResourceSource

    for resource_id, source in list(document._resource_sources.items()):
        if isinstance(source, FileResourceSource) and source.path.is_relative_to(directory):
            document._resource_sources[resource_id] = BytesResourceSource(document.resources.read(resource_id))


def _with_resource_bytes(resources: SessionResources, replaced: Mapping[str, bytes]) -> SessionResources:
    """``resources`` with the bytes of ``replaced`` under their stored IDs."""

    from gbdraw.api.session_compat import replace_resource_bytes

    descriptors, sources = dict(resources.descriptors), dict(resources.sources)
    for key, content in replaced.items():
        descriptors[key], sources[key] = replace_resource_bytes(descriptors[key], content)
    return SessionResources(descriptors, sources)


def upgrade_session_document(
    document: SessionDocument | Mapping[str, Any] | str | Path,
    *,
    temporary_directory: str | Path | None = None,
) -> SessionUpgrade:
    """Return a Session in the current version (50) without rendering it.

    A Session 27-47 is upgraded to the mode-scoped Session 48 as below, and a
    Session 46-50 then moves to drawings
    (:func:`gbdraw.session_drawings.drawings_document_from_mode_scoped`).

    A current document is returned unchanged. Every older one holds the
    replacement of each retired Collinear anchor mode, in its requests and its
    drafts, with a logged warning
    (:func:`gbdraw.session_migration.session_with_current_anchor_modes`). A
    Session 46 or 47 keeps its drawings; a Session 46 gets its Legend color and stroke edits keyed by
    row key (:func:`gbdraw.session_io.legend_edits_by_row_key`), and the
    stored protein results of a reverse-complemented Linear record are
    written in its search frame under their resource IDs (OV-1145); a result
    matching neither strand of its record raises
    :class:`SessionConversionError`. A Session 31-44 gets the
    migrations a CLI re-save applies: its request is decoded, adapted to
    current typed state (comparison frames, similarity alignment, LOSAT
    artifacts) and encoded again with the same resource IDs, and its
    Web-owned fields are migrated; the rendered-ID feature edits of a Session
    31-39 are named through its GenBank sources read again with their crops
    and orientations, as Web Load names them, or else through its saved
    feature metadata. Results with a feature catalog (Sessions
    40-44) are kept. Sessions 31-39 saved no catalog, so their Results are
    dropped and the drawing waits for its next render, as do the Results of a
    drawing with a color rule that gives one feature type a Legend name, edited or
    not and whether or not the rule matches a feature (a Session before 51): the
    Results key such rule rows by caption. Each drawing with
    dropped Results gets a warning in :attr:`SessionUpgrade.warnings` that
    names them, and the warning is logged. The resources are materialized
    under ``temporary_directory`` while the request is adapted. Sessions
    27-30 have no canonical request and raise :class:`SessionVersionError`.
    """

    return _upgraded_session(load_session_document(document), temporary_directory, checked=True)


def _upgraded_session(
    document: SessionDocument,
    temporary_directory: str | Path | None,
    *,
    checked: bool,
) -> SessionUpgrade:
    """:func:`upgrade_session_document`. ``checked=False`` (the CLI re-save,
    which checks the document it writes) keeps the move to drawings unchecked."""

    upgrade = _upgrade_to_current(document, temporary_directory)
    if upgrade.document.version >= DRAWINGS_SESSION_MIN_VERSION:
        return upgrade
    # The move reads the document's own data, whose manifest stays sealed
    # (``to_dict`` thaws it), and builds a new document that SessionDocument
    # copies: the manifest is not checked again.
    current_drawings, rule_row_rekeys = _drawings_of_current(upgrade.document._data, legend_rows="document")
    # A stored Result keys its rule rows by caption, while this Session keys them by rule; nothing here redraws it,
    # so the Results of each drawing with a color rule that gives one feature type a Legend name (edited or not, matched
    # or not: the rules alone decide; an older Reset fill rule is one, whose row now has its type's key) are dropped.
    warnings = list(upgrade.warnings)
    moved_slices = {rekey["slice"] for rekey in rule_row_rekeys}
    for drawing in current_drawings["drawings"]:
        if drawing["mode"] not in moved_slices:
            continue
        dropped = _dropped_results_warning(document.version, drawing["id"], drawing["results"], _RULE_ROWS_MOVED)
        if dropped is not None:
            logger.warning("%s", dropped)
            warnings.append(dropped)
        _drop_results(cast(dict[str, Any], drawing))
    drawings = cast(Mapping[str, Any], current_drawings)
    sources = upgrade.document._resource_sources
    moved = (SessionDocument._built(drawings, sources) if checked
             else SessionDocument._from_checked_move(drawings, sources))
    return SessionUpgrade(moved, tuple(warnings))


def _drawings_of_current(
    data: Mapping[str, Any],
    *,
    stored_results: StoredResults | None = None,
    legend_rows: LegendRowSource,
) -> tuple[GbdrawSession51, list[LegendRuleRowRekey]]:
    """A mode-scoped (46-50) document's data moved to drawings, the drawings of
    ``stored_results`` counting as drawings with a Result, its rule rows read in
    each slice's stored type colors (``stored_slice_type_colors``, as Web Load
    reads them) on the Legend row lists ``legend_rows`` names, and the moves
    of those rows; a refusal is a
    :class:`SessionConversionError`."""

    try:
        drawings, _source_facts, rule_row_rekeys = drawings_document_of_mode_scoped(
            data, stored_result_modes=frozenset(stored_results or ()), type_colors_of=stored_slice_type_colors,
            legend_rows=legend_rows,
        )
    except SessionError:
        raise
    except ValidationError as exc:
        raise SessionConversionError(str(exc)) from exc
    return drawings, rule_row_rekeys


def drawings_document_from_legacy(
    data: SessionDocument | Mapping[str, Any],
    *,
    temporary_directory: str | Path | None = None,
    stored_request_schema: int | None = None,
    legend_rows: FileLegendRowLists,
) -> LegacyDrawings:
    """A Session 27-44 as a Session 51, as Web Load reads it, with its stored
    Results, where each drawing's Result set was in the file, Load repairs, and
    the moves of its rule rows' Legend edits to the rules' ids (OV-4380).

    Web Load's readers read the file first and send what they kept; it is
    admitted with :data:`gbdraw.session_io.WEB_READ_SESSION_ADMISSION`, here
    and in the check of the Session 51 (D-15-131).

    The migrations are those of :func:`upgrade_session_document` (the mode
    split, feature edits, annotation targets, hash rules, placements, legacy
    Linear comparison drafts, the sources of a Session 31-39 read again, and
    the request adaptation with its comparison and protein frames), then the
    move of :func:`gbdraw.session_drawings.drawings_document_from_mode_scoped`.
    One step is Web Load's alone: a Linear request whose LOSATP comparison is
    a search takes the results of the LOSAT rows the Session saved
    (:func:`_with_saved_protein_results`, OV-3540), so the browser, which has
    no LOSAT, redraws it before the first Generate; ``upgrade_session_document``
    keeps the search.
    Unlike the CLI re-save, no stored Result is
    dropped: the Results of a Session 40-44 stay in the document with their
    catalog, and those a Session 51 cannot hold (27-30 have no request,
    31-39 no feature catalog) are returned beside it, by the ID of their
    drawing, which keeps ``results: []`` (OV-1659). A Session 27-30
    is a drawing without a request; its document goes to drawings without
    the Session 48 check, which refuses a settings-only file with biological
    sources while Session 51 admits an undrawn drawing with its bindings.
    The returned document is checked as a Session 51. The repairs are what
    the draft migrations could not keep, as Web Load reports them, and
    ``moved_annotation_targets`` the ``hash=`` annotation targets they moved
    to their source feature, which Load's notice names (OV-2072). Other
    versions raise :class:`SessionVersionError`. ``stored_request_schema``
    is the schema of the request the file stored, which Web Load's reader
    read before sending it; None reads it from the request.
    ``legend_rows`` are the row lists of the file's Legend that the mode
    split moves, as the file holds them, which Load's read does not keep (it
    drops the colors of rows of Python's): the move of the rule rows reads
    those in the slice the mode split moved the file's rows to, as the CLI's
    read of the file reads that slice's own, and no other step reads them
    (OV-4762).
    """

    loaded = data if isinstance(data, SessionDocument) else _web_read_document(data)
    if not loaded.version < MODE_SCOPED_SESSION_MIN_VERSION:
        raise SessionVersionError(
            f"Only a Session 27-{MODE_SCOPED_SESSION_MIN_VERSION - 2} moves to drawings "
            f"through this step; this one is {loaded.version}.",
            diagnostic={"code": "INPUT_INVALID", "field": "schema", "reason": "FIELDS"},
        )
    from gbdraw.session_migration import DraftMigrationReport

    report = DraftMigrationReport()
    stored_results: StoredResults = {}
    # A drawing without a request (Session 27-30) was not drawn, and holds no Reset fill color rule: main wrote
    # the first in Session 39 (``is_saved_reset_rule``), so its slices' type colors read none of its rules.
    if loaded._drawing_parts().request is None:
        current, sources = _request_less_data(
            loaded, temporary_directory, report=report, stored_results=stored_results
        )
    else:
        upgraded = _upgrade_to_current(
            loaded, temporary_directory, stored_results=stored_results, report=report,
            stored_request_schema=stored_request_schema,
        ).document
        current, sources = upgraded.to_dict(), upgraded._resource_sources
    drawings, rule_row_rekeys = _drawings_of_current(current, stored_results=stored_results, legend_rows=legend_rows)
    drawing_ids = {drawing["id"] for drawing in drawings["drawings"]}
    if not stored_results.keys() <= drawing_ids:
        raise SessionConversionError(
            "The drawings " + ", ".join(sorted(stored_results.keys() - drawing_ids))
            + " of the stored Results are not in the Session 51."
        )
    checked = _web_read_document(drawings, sources)
    # The file's one set went to the drawing of its request, or was set aside
    # for the drawing of its Results.
    set_sources: LegacyResultSetSources = {
        drawing["id"]: ""
        for drawing in drawings["drawings"]
        if drawing.get("renderRequest") is not None or drawing["id"] in stored_results
    }
    if len(set_sources) > 1:
        raise SessionConversionError(
            "The Result set of a Session 27-44 went to more than one drawing: "
            + ", ".join(sorted(set_sources)) + "."
        )
    return LegacyDrawings(
        drawings, stored_results, set_sources, tuple(report.repairs), report.moved_annotation_targets,
        checked.resources, tuple(rule_row_rekeys),
    )


def _web_read_document(
    data: Mapping[str, object],
    sources: Mapping[str, SessionResourceSource] | None = None,
) -> SessionDocument:
    """``data`` as a document checked as Web Load admits it after its own
    readers (:data:`WEB_READ_SESSION_ADMISSION`); its resources' bytes are
    embedded (a JSON Session as Web Load sends it) or in ``sources``."""

    try:
        return SessionDocument._admitted(data, WEB_READ_SESSION_ADMISSION, sources)
    except SessionError:
        raise
    except ValidationError as exc:
        raise _classify_validation_error(exc) from exc


def _project_adjunct(
    loaded: SessionDocument,
    *,
    report: DraftMigrationReport | None,
    source_features: Mapping[str, Any] | None = None,
    tables: SearchFrameNucleotideTables | None = None,
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    """The current drawing state and Web file inventory of a Session 27-44.

    With ``tables`` (its nucleotide tables in the search frame) its Web file
    cards hold the converted resources, and the Linear comparison card of a
    record pair whose rows moved to a resource of their own names that
    resource, found by the endpoint record keys of the card's edge.
    """

    from gbdraw.session_migration import project_session_adjunct_for_current_write

    try:
        resources = loaded.resources if tables is None else tables.resources
        state, inventory = project_session_adjunct_for_current_write(
            {**loaded._data, "resources": dict(resources.descriptors)},
            resources,
            source_version=loaded.version,
            source_features=source_features,
            report=report,
        )
    except SessionError:
        raise
    except ValidationError as exc:
        raise SessionConversionError(str(exc)) from exc
    if tables is None or not tables.pair_resources or inventory is None:
        return state, inventory
    from gbdraw.session_drawings import drawing_draft_config

    plan = drawing_draft_config(state, "linear").get("linearComparisonPlan")
    edges = plan.get("edges") if isinstance(plan, Mapping) else None
    edge_pairs = {
        edge.get("id"): (edge.get("queryUid"), edge.get("subjectUid"))
        for edge in (edges if isinstance(edges, list) else ())
        if isinstance(edge, Mapping)
    }
    cards = inventory.get("linearComparisons")

    def rebound(card: object) -> object:
        if not isinstance(card, Mapping) or not isinstance(card.get("file"), Mapping):
            return card
        query, subject = edge_pairs.get(card.get("id"), (None, None))
        resource_id = (tables.pair_resources.get((query, subject))
                       if isinstance(query, str) and isinstance(subject, str) else None)
        if resource_id is None:
            return card
        return {**card, "file": {**card["file"], "resourceId": resource_id,
                                 "descriptor": tables.resources.descriptors[resource_id],
                                 "source": tables.resources.source(resource_id)}}

    if isinstance(cards, list):
        inventory["linearComparisons"] = [rebound(card) for card in cards]
    return state, inventory


def _request_less_data(
    loaded: SessionDocument,
    temporary_directory: str | Path | None,
    *,
    report: DraftMigrationReport | None = None,
    stored_results: StoredResults | None = None,
) -> tuple[dict[str, object], dict[str, SessionResourceSource]]:
    """The current data of a Session 27-44 whose drawing has no request, not yet
    checked, and the sources of its resources' bytes.

    A drawing without a request has no Results' catalog (Sessions 48 to 50);
    its Results go to ``stored_results`` when given (Web Load), by the ID of
    the drawing, else stay for the check to refuse. The document keeps the
    mode shown at Save (``ui.mode``), which is a use of that mode,
    so the drawing of a set-aside Result may be another mode. The ``hash``
    color rules of a Session 27-30 are named through its sources read again
    when they need drawn hashes (OV-2043).
    """

    from gbdraw.session_migration import (
        read_request_less_source_features,
        replace_current_derived_feature_state,
    )

    drawing = loaded._drawing_parts()
    state, web_file_inventory = _project_adjunct(
        loaded,
        report=report,
        source_features=read_request_less_source_features(loaded._data, temporary_directory),
    )
    if stored_results is not None:
        _set_aside_results(stored_results, drawing.id, state)
    replace_current_derived_feature_state(state, None)
    ui = state.get("ui")
    shown = ui.get("mode") if isinstance(ui, Mapping) else None
    mode = shown if isinstance(shown, str) and shown in DRAWING_NAMES else drawing.mode
    return _mode_scoped_data(
        _DrawingBuild(mode=mode, request=None, state=state),
        web_file_inventory=web_file_inventory,
        resources=loaded.resources,
        source=loaded._data,
    )


# The CLI options of a record's label and subtitle, by presentation field.
_CLI_RECORD_PRESENTATION_OPTIONS: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("label", ("--record_label", "--record-label")),
    ("subtitle", ("--record_subtitle", "--record-subtitle")),
)


def _with_cli_record_presentations(
    source: Mapping[str, Any],
    request: Mapping[str, Any],
    stored_schema: object,
) -> Mapping[str, Any]:
    """``request`` with the record labels and subtitles of the Session's CLI
    arguments, when the file stored a schema-2 request (OV-2052).

    A CLI-written Session 31-33 with a schema-2 request kept its records'
    labels and subtitles only in ``cliInvocation.args`` (or
    ``config.cliOptions.rawArgs``); the Web's Gallery promotion gave them to
    its records, the n-th value to the n-th record, trimmed, an empty one
    as none. More values than records raise :class:`SessionConversionError`.
    """

    if stored_schema != 2:
        return request
    invocation = source.get("cliInvocation")
    config = source.get("config")
    cli_options = config.get("cliOptions") if isinstance(config, Mapping) else None
    raw_args = (
        invocation.get("args") if isinstance(invocation, Mapping) and isinstance(invocation.get("args"), list)
        else cli_options.get("rawArgs") if isinstance(cli_options, Mapping) else None
    )
    args = [str(value) for value in raw_args] if isinstance(raw_args, list) else []
    stored_records = request.get("records")
    records = [dict(record) for record in stored_records] if isinstance(stored_records, list) else []
    for field_name, names in _CLI_RECORD_PRESENTATION_OPTIONS:
        values = _option_all_values(args, *names)
        if len(values) > len(records):
            raise SessionConversionError("CLI record presentation count exceeds the canonical record count.")
        for record, value in zip(records, values):
            presentation = record.get("presentation")
            record["presentation"] = {
                **(presentation if isinstance(presentation, Mapping) else {}),
                field_name: value.strip() or None,
            }
    return {**request, "records": records} if records else request


def _with_saved_protein_results(
    request: DiagramRequest,
    artifacts: CurrentRequestArtifacts,
) -> DiagramRequest:
    """For Web Load: ``request`` with the protein results of its saved LOSAT rows
    (:func:`gbdraw.api.request_render.saved_protein_result_request`), as a Web
    Generate commits them, so the browser redraws it without a search (OV-3540).

    A search its rows do not answer needs a LOSAT runtime, which the browser's
    Python lacks: the request keeps its search, which Generate runs in the browser.
    """

    from gbdraw.api.request_render import saved_protein_result_request

    try:
        return saved_protein_result_request(request, artifacts)
    except ValidationError as exc:
        if (exc.diagnostic or {}).get("code") != "LOSAT_RUNTIME":
            raise
        return request


class SavedProteinResults(NamedTuple):
    """:func:`mode_scoped_saved_protein_results` of a Session 46-50."""

    # The committed request of each drawing that changed, by drawing ID, naming the file's resources and these.
    requests: dict[str, CanonicalRequestJson]
    # The resources those requests add (the result tables), with their bytes' sources.
    resources: SessionResources
    # The name each file is shown by, by resource ID, where the Session stores none (:func:`mode_scoped_file_names`).
    resource_original_names: dict[str, str]


def mode_scoped_file_names(loaded: SessionDocument) -> dict[str, str]:
    """The name each file of a Session 46-50 that stores no file name (every CLI Session 46-50, whose writer bound
    the file each option read and stored no name; a Web one without stored names gets the names the Web shows it by)
    is shown by, by resource ID: the names :func:`gbdraw.session_migration.loaded_resource_display_names` gives with
    the CLI file bindings (:func:`gbdraw.session_migration.reads_cli_file_bindings`), as the CLI replay names them
    (:func:`_loaded_file_names`). Web Load stores them where the Session stores none
    (:func:`mode_scoped_saved_protein_results`), and so does Gallery publication where it reads a Session file
    (``tools/refresh_gallery_sessions.py``). Empty for a Session 46-50 that stores its names.

    ``loaded`` is a Session 46-50; its callers check the version (:func:`mode_scoped_saved_protein_results` and
    ``_with_mode_scoped_file_names`` in ``tools/refresh_gallery_sessions.py``). A Session 31-45 must not reach it:
    :func:`gbdraw.session_migration.reads_cli_file_bindings` is true for it too.
    """

    from gbdraw.session_migration import loaded_resource_display_names, reads_cli_file_bindings

    names: dict[str, str] = {}
    for drawing in loaded._drawings:
        fields = drawing.artifacts.fields
        if not reads_cli_file_bindings(fields):
            continue
        for resource_id, name in loaded_resource_display_names(fields, cli_file_bindings=True).items():
            if isinstance(name, str):
                names.setdefault(resource_id, name)
    return names


def mode_scoped_saved_protein_results(
    data: SessionDocument | Mapping[str, Any],
    *,
    temporary_directory: str | Path | None = None,
) -> SavedProteinResults:
    """For Web Load of a Session 46-50: each request that Python's reader of
    the file changes, with the resources they add and the name each file is
    shown by where the Session stores none (:func:`mode_scoped_file_names`).
    Each Linear drawing whose committed LOSATP search its saved LOSAT rows
    answer takes the results of those rows
    (:func:`_with_saved_protein_results`, OV-3545), as Web Load of a Session
    31-44 gives them (OV-3540); a request of ``data`` (the file's document as
    it holds it) that the admission changed (the definition font size a
    Circular drawing's CLI command set, OV-3323) is returned as admitted. Web
    Load reads a Session 46-50 itself; it replaces each returned request in the
    drawing that the ID names (a Session 46-50 names a drawing by its mode),
    adds the returned resources, and stores the returned names where it stores
    none. The other resources the requests name keep their IDs.
    """

    loaded = load_session_document(data)
    if not MODE_SCOPED_SESSION_MIN_VERSION <= loaded.version <= MODE_SCOPED_SESSION_MAX_VERSION:
        raise SessionVersionError(
            f"Only a Session {MODE_SCOPED_SESSION_MIN_VERSION}-{MODE_SCOPED_SESSION_MAX_VERSION} "
            f"takes its saved protein results at Web Load; this is Session {loaded.version}."
        )
    stored = {} if isinstance(data, SessionDocument) else {drawing.id: drawing.request for drawing in read_session_drawings(data)}
    admitted = {
        drawing.id: CanonicalRequestJson(dict(drawing.request))
        for drawing in loaded._drawings
        if drawing.request is not None and drawing.id in stored and drawing.request != stored[drawing.id]
    }
    from gbdraw.api.session_compat import adapt_session_request
    from gbdraw.session_migration import session_with_current_anchor_modes

    names = mode_scoped_file_names(loaded)
    repaired = session_with_current_anchor_modes(loaded._data)
    if repaired != loaded._data:
        loaded = SessionDocument._built(repaired, loaded._resource_sources, loaded.source_path)
    written: list[_DrawingBuild] = []
    with materialize_session(
        loaded, output_directory=Path("."), temporary_directory=temporary_directory,
    ) as materialized:
        for drawing in loaded._drawings:
            if drawing.mode != "linear" or drawing.request is None:
                continue
            try:
                adapted = adapt_session_request(_decode_drawing(materialized, drawing), drawing.artifacts)
                request = _with_saved_protein_results(adapted.request, adapted.artifacts)
            except SessionError:
                raise
            except ValidationError as exc:
                raise SessionConversionError(str(exc)) from exc
            if request is not adapted.request:
                written.append(_DrawingBuild(mode=drawing.mode, request=request, state={}, id=drawing.id))
        if not written:
            return SavedProteinResults(admitted, SessionResources({}, {}), names)
        # One table seeded with the Session's resources: unchanged inputs keep their IDs.
        encoded = _encoded_drawings(written, allocate=False, resources=loaded.resources, named_by=(loaded._data,))
    added = {
        resource_id: descriptor
        for resource_id, descriptor in encoded.resources.items()
        if resource_id not in loaded.resources.descriptors
    }
    return SavedProteinResults(
        {
            **admitted,
            **{drawing_id: CanonicalRequestJson(view["renderRequest"]) for drawing_id, view in zip(encoded.ids, encoded.views)},
        },
        SessionResources(added, {resource_id: encoded.sources[resource_id] for resource_id in added}),
        names,
    )


def _with_loaded_resource_names(document: SessionDocument) -> SessionDocument:
    """``document`` (a Session 31-45 moved to the current writer) storing the name each of its files is shown by
    (:func:`gbdraw.session_migration.loaded_resource_display_names`): the CLI replay and Web Load read it."""

    from gbdraw.session_migration import loaded_resource_display_names

    data = document.to_dict()
    names = loaded_resource_display_names(data, cli_file_bindings=True)
    if names == dict(_resource_original_names(data)):
        return document
    web_files = data.get("webFiles")
    data["webFiles"] = {**(web_files if isinstance(web_files, Mapping) else {}), "resourceOriginalNames": names}
    return SessionDocument._built(data, document._resource_sources, document.source_path)


def _upgrade_to_current(
    loaded: SessionDocument,
    temporary_directory: str | Path | None,
    *,
    stored_results: StoredResults | None = None,
    report: DraftMigrationReport | None = None,
    stored_request_schema: int | None = None,
) -> SessionUpgrade:
    """``loaded`` in the newest mode-scoped version (49), or a Session 51
    unchanged. A Session 49 changes only by the anchor-mode replacement that
    every older version gets. With ``stored_results`` (Web Load's reading),
    Results without a feature catalog go there instead of being dropped
    (OV-1659), and a Linear request's LOSATP search takes the results of the
    rows the Session saved (:func:`_with_saved_protein_results`, OV-3540).
    ``stored_request_schema`` is the schema of the request the
    file stored (None: the request's own)."""

    if loaded.version >= DRAWINGS_SESSION_MIN_VERSION:
        return SessionUpgrade(loaded)
    if loaded.version < CANONICAL_SESSION_MIN_VERSION:
        raise SessionVersionError(
            "Sessions version 27 through 30 have no canonical request; replay one with "
            "gbdraw circular or gbdraw linear --session and --session_output to write a "
            "current Session."
        )
    from gbdraw.session_migration import (
        read_legacy_source_features,
        replace_current_derived_feature_state,
        session_with_current_anchor_modes,
        with_current_artifacts,
    )

    repaired = session_with_current_anchor_modes(loaded._data)
    if repaired != loaded._data:
        loaded = SessionDocument._built(repaired, loaded._resource_sources, loaded.source_path)
    if loaded.version == MODE_SCOPED_SESSION_MAX_VERSION:
        return SessionUpgrade(loaded)
    if loaded.version >= MODE_SCOPED_SESSION_MIN_VERSION:
        return SessionUpgrade(_upgrade_mode_scoped_session(loaded, temporary_directory))

    source = loaded._data
    # A Session before the current version holds one drawing.
    drawing = loaded._drawing_parts()
    if drawing.request is None:
        return SessionUpgrade(
            SessionDocument._built(*_request_less_data(loaded, temporary_directory, report=report))
        )
    from gbdraw.api.session_compat import (
        adapt_session_request,
        project_legacy_similarity_alignment_for_current_write,
        search_frame_nucleotide_resources,
    )
    from gbdraw.web_support.feature_catalog import promote_legacy_feature_catalog

    with materialize_session(
        loaded,
        output_directory=Path("."),
        temporary_directory=temporary_directory,
    ) as materialized:
        source_features = read_legacy_source_features(source, materialized.resource_paths)
        request = _decode_drawing(materialized, drawing, stored_request_schema=stored_request_schema)
        try:
            adapted = adapt_session_request(request, drawing.artifacts)
            # The rows a main Session stored in the display frame move to the
            # search frame; the request item and the Web file card of each
            # record pair read that pair's rows (OV-2080, OV-2097).
            tables = search_frame_nucleotide_resources(
                drawing.request, request, adapted.request, loaded.resources,
            )
        except SessionError:
            raise
        except ValidationError as exc:
            raise SessionConversionError(str(exc)) from exc
        require_search_frame_protein_results(adapted.migration_report)
        # Rendered-ID edits without a saved catalog are named through the
        # sources read again, as Web Load reads them.
        state, web_file_inventory = _project_adjunct(
            loaded, report=report, source_features=source_features, tables=tables,
        )
        resources = tables.resources
        state = with_current_artifacts(
            state,
            losat_cache_entries=adapted.artifacts.losat_cache_entries,
            # The Session's own current entries, as the old Web Load kept them
            # (OV-1966); the legacy evidence they supersede is not written.
            losat_derived_cache_entries=adapted.artifacts.losat_derived_cache_entries,
            protein_identity_manifest=adapted.artifacts.protein_identity_manifest,
            legacy_protein_raw_candidates=adapted.migration_report.protein_raw_candidates,
            legacy_protein_derived_evidence=adapted.migration_report.protein_derived_evidence,
            protein_id_map=adapted.migration_report.protein_id_map,
        )
        editor_state = state.get("editorState")
        catalog = (
            editor_state.get("featureCatalog")
            if isinstance(editor_state, Mapping)
            else None
        )
        if isinstance(catalog, Mapping) and catalog.get("schema") in (3, 4):
            # To the Session 46-50 schema: the move to drawings drops the sequences it stored (D5).
            catalog = promote_legacy_feature_catalog(catalog, schema=SEQUENCE_FEATURE_CATALOG_SCHEMA)
        elif isinstance(catalog, Mapping) and catalog.get("schema") == CURRENT_FEATURE_CATALOG_SCHEMA:
            # The Web's reader sends the catalog it promoted to the current schema; holding no sequence, it is a
            # valid Session 46-50 catalog, which the move to drawings brings back to the current schema.
            catalog = {**catalog, "schema": SEQUENCE_FEATURE_CATALOG_SCHEMA}
        warnings: list[str] = []
        if not isinstance(catalog, Mapping):
            catalog = None
        if catalog is None and stored_results is not None:
            _set_aside_results(stored_results, drawing.id, state)
        if catalog is None:
            dropped = _dropped_results_warning(
                loaded.version, drawing.id, state.get("results"), _NO_FEATURE_CATALOG
            )
            if dropped is not None:
                warnings.append(dropped)
            state["results"] = []
            state.pop("runMetadata", None)
        replace_current_derived_feature_state(state, catalog)
        written = project_legacy_similarity_alignment_for_current_write(
            adapted.request,
            legacy_source=request,
        )
        if stored_results is not None:
            written = _with_saved_protein_results(written, adapted.artifacts)
        upgraded = _mode_scoped_document(
            _DrawingBuild(
                mode=drawing.mode,
                request=written,
                state=state,
            ),
            web_file_inventory=web_file_inventory,
            resources=resources,
            source=loaded._data,
        )
        upgraded = _with_loaded_resource_names(upgraded)
        _hold_temporary_sources(upgraded, materialized.temp_directory)
    for warning in warnings:
        logger.warning("%s", warning)
    return SessionUpgrade(upgraded, tuple(warnings))


def with_request_output(
    request: DiagramRequest,
    *,
    output_prefix: str | None = None,
    output_directory: str | Path | None = None,
    formats: str | tuple[str, ...] | None = None,
    overwrite: bool | None = None,
    embed_fonts: bool | None = None,
    dpi: float | None = None,
) -> DiagramRequest:
    """Return a request with caller-owned replay output overrides."""

    from gbdraw.api.requests import CircularBatchRequest, RenderOutputRequest

    def updated(current: RenderOutputRequest, prefix: str) -> RenderOutputRequest:
        return replace(
            current,
            output_prefix=prefix,
            resolve_prefix_from_first_record=False,
            output_directory=(
                output_directory
                if output_directory is not None
                else current.output_directory
            ),
            formats=formats if formats is not None else current.formats,
            overwrite=current.overwrite if overwrite is None else overwrite,
            embed_fonts=current.embed_fonts if embed_fonts is None else embed_fonts,
            dpi=current.dpi if dpi is None else dpi,
        )

    if isinstance(request, CircularBatchRequest):
        item_count = len(request.outputs)
        if output_prefix is None:
            prefixes = tuple(output.output_prefix for output in request.outputs)
        elif item_count == 1:
            prefixes = (output_prefix,)
        else:
            prefixes = tuple(
                f"{output_prefix}_{index}"
                for index in range(1, item_count + 1)
            )
        outputs = tuple(
            updated(current, prefix)
            for prefix, current in zip(
                prefixes,
                request.outputs,
                strict=True,
            )
        )
        return replace(request, outputs=outputs)

    return replace(
        request,
        output=updated(request.output, output_prefix or request.output.output_prefix),
    )


def _split_document_resources(
    data: dict[str, object],
    sources: Mapping[str, SessionResourceSource] | None,
) -> tuple[dict[str, object], dict[str, SessionResourceSource]]:
    """``data`` with JSON descriptors, and each resource's bytes' source (:func:`split_resource_bytes`).

    An embedded resource of a JSON Session 27-50 is checked as that version
    wrote it, then gives its bytes, checked against its size and checksum.
    """

    if _canonical_resources(data) is None:
        return data, {}
    _check_embedded_resources(data)
    try:
        return split_resource_bytes(data, sources)
    except ValidationError as exc:
        raise SessionResourceError(str(exc)) from exc


def _canonical_resources(data: Mapping[str, object]) -> Mapping[object, object] | None:
    """The ``resources`` object of a checked Session 27 or later, else None.

    The version was checked as an integer before this is asked.
    """

    version = data.get("version")
    resources = data.get("resources")
    if isinstance(version, int) and version >= CANONICAL_SESSION_MIN_VERSION and isinstance(resources, Mapping):
        return resources
    return None


def _check_embedded_resources(data: Mapping[str, object]) -> None:
    for resource_id, entry in (_canonical_resources(data) or {}).items():
        if isinstance(entry, Mapping) and ("encoding" in entry or "data" in entry):
            _check_embedded_resource(resource_id, entry)


def _check_embedded_resource(resource_id: object, entry: Mapping[str, object]) -> None:
    """The fields of an embedded resource of a JSON Session 27-50."""

    fields = set(entry)
    missing = _EMBEDDED_RESOURCE_REQUIRED_FIELDS - fields
    unknown = fields - _EMBEDDED_RESOURCE_REQUIRED_FIELDS - _EMBEDDED_RESOURCE_OPTIONAL_FIELDS
    if missing:
        raise SessionResourceError(
            f"Canonical resource {resource_id!r} is missing field(s): " + ", ".join(sorted(missing)) + "."
        )
    if unknown:
        raise SessionResourceError(
            f"Canonical resource {resource_id!r} has unknown field(s): " + ", ".join(sorted(unknown)) + "."
        )
    encoding = entry.get("encoding")
    if encoding not in {"base64", DEPTH_FILE_ENCODING}:
        raise SessionResourceError(
            f"Canonical resource {resource_id!r} has unsupported encoding {encoding!r}."
        )
    if encoding == "base64" and not isinstance(entry.get("data"), str):
        raise SessionResourceError(
            f"Canonical resource {resource_id!r} requires base64 string data."
        )
    if encoding == DEPTH_FILE_ENCODING and not isinstance(entry.get("data"), Mapping):
        raise SessionResourceError(
            f"Canonical depth resource {resource_id!r} requires an object payload."
        )
    size = entry.get("size")
    if not isinstance(size, int) or isinstance(size, bool) or size < 0:
        raise SessionResourceError(
            f"Canonical resource {resource_id!r} has invalid size metadata."
        )


def _embeds_resource_bytes(data: Mapping[str, object]) -> bool:
    """Whether ``data`` is checked as it was stored: a JSON Session 27-50 whose
    resources embed their bytes, or a document without an integer version."""

    version = data.get("version")
    resources = data.get("resources")
    return not isinstance(version, int) or isinstance(version, bool) or (
        isinstance(resources, Mapping)
        and any(isinstance(entry, Mapping) and ("encoding" in entry or "data" in entry) for entry in resources.values())
    )


def _validate_session_document(
    data: Mapping[str, object],
    admission: SessionAdmission,
    sources: Mapping[str, SessionResourceSource] | None,
) -> EmbeddedResources | None:
    """``validate_session_resources``, its refusal classified."""

    try:
        return validate_session_resources(data, admission, sources)
    except ValidationError as exc:
        raise _classify_validation_error(exc) from exc


def _check_resource_descriptors(
    data: Mapping[str, object],
    sources: Mapping[str, SessionResourceSource],
) -> None:
    """Check a checked document's resources: JSON descriptors, their bytes in ``sources``."""

    version = data.get("version")
    # The document was checked: its version is an integer.
    if not isinstance(version, int) or version < CANONICAL_SESSION_MIN_VERSION:
        return
    resources = data.get("resources")
    assert isinstance(resources, Mapping)
    sanitized_names: set[str] = set()
    for resource_id, entry in resources.items():
        if not isinstance(resource_id, str) or not SESSION_ID_RE.fullmatch(resource_id):
            raise SessionResourceError(
                f"Invalid canonical resource ID: {resource_id!r}."
            )
        if not isinstance(entry, Mapping):
            raise SessionResourceError(
                f"Canonical resource {resource_id!r} must be an object."
            )
        fields = set(entry)
        missing = _RESOURCE_FIELDS - fields
        unknown = fields - _RESOURCE_FIELDS
        if missing:
            raise SessionResourceError(
                f"Canonical resource {resource_id!r} is missing field(s): "
                + ", ".join(sorted(missing))
                + "."
            )
        if unknown:
            raise SessionResourceError(
                f"Canonical resource {resource_id!r} has unknown field(s): "
                + ", ".join(sorted(unknown))
                + "."
            )
        if not isinstance(entry.get("kind"), str) or not str(entry["kind"]).strip():
            raise SessionResourceError(
                f"Canonical resource {resource_id!r} requires a kind."
            )
        name = safe_embedded_filename(entry.get("name"), fallback="")
        if not name:
            raise SessionResourceError(
                f"Canonical resource {resource_id!r} requires a safe basename."
            )
        if name in sanitized_names:
            raise SessionResourceError(
                f"Duplicate canonical resource filename after sanitization: {name!r}."
            )
        sanitized_names.add(name)
        if not isinstance(entry.get("type"), str):
            raise SessionResourceError(
                f"Canonical resource {resource_id!r} requires a media type."
            )
        for field_name in ("size", "lastModified"):
            value = entry.get(field_name)
            if not isinstance(value, int) or isinstance(value, bool) or value < 0:
                raise SessionResourceError(
                    f"Canonical resource {resource_id!r} has invalid {field_name} metadata."
                )
        if resource_id not in sources:
            raise SessionResourceError(missing_resource_bytes_message(resource_id))
    for drawing in read_session_drawings(data):
        unresolved = drawing.resource_ids - set(resources)
        if unresolved:
            raise SessionResourceError(
                f"The {drawing.id} drawing's renderRequest references missing canonical resource(s): "
                + ", ".join(sorted(unresolved))
                + "."
            )


def _materialize_resources(
    document: SessionDocument,
    *,
    temp_directory: Path,
) -> dict[str, Path]:
    if document.version < CANONICAL_SESSION_MIN_VERSION:
        return {}
    resources = document.resources
    result: dict[str, Path] = {}
    for resource_id, descriptor in resources.descriptors.items():
        try:
            result[resource_id] = materialize_resource(
                resources, resource_id, temp_dir=temp_directory,
            )
        except ValidationError as exc:
            raise SessionResourceError(
                f"Canonical resource {resource_id!r} could not be materialized: {exc}"
            ) from exc
    return result


def _classify_validation_error(exc: ValidationError) -> SessionError:
    message = str(exc)
    if "version" in message.lower():
        return SessionVersionError(message)
    return SessionFormatError(message)


__all__ = [
    "MaterializedSession",
    "SessionConversionError",
    "SessionDocument",
    "SessionDrawing",
    "SessionDrawingSelectionError",
    "SessionDrawingSpec",
    "SessionError",
    "SessionFormatError",
    "SessionRenderError",
    "SessionResourceError",
    "SessionUpgrade",
    "SessionVersionError",
    "build_session_document",
    "DrawingRequestReplacement",
    "load_session_document",
    "materialize_session",
    "replace_drawing_request",
    "render_session",
    "render_session_drawings",
    "save_session_document",
    "session_to_request",
    "upgrade_session_document",
    "with_request_output",
]
