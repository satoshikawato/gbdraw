"""CLI- and session-independent request value objects.

These models describe unresolved or materialized record inputs and render intent.
They intentionally do not parse session documents or expose CLI argument names.
"""

from __future__ import annotations

import hashlib
import os
import re
from contextlib import contextmanager
from collections.abc import Callable, Collection, Iterable
from contextvars import ContextVar
from dataclasses import dataclass, field, replace
from functools import partial
from enum import Enum
from pathlib import Path, PureWindowsPath
from typing import Iterator, Literal, Mapping, NamedTuple, Sequence, TypeAlias, cast

from Bio.SeqFeature import SeqFeature
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame

from gbdraw.analysis.windows import WINDOW_SOURCE_ANNOTATION, WindowSource
from gbdraw.core.record_metadata import (
    RecordContent, RecordOrigin, RecordSourceKind, held_record_origin, held_window_origin, stated_window_origin,
)
from gbdraw.exceptions import GbdrawError, ValidationError
from gbdraw.features.ids import FEATURE_INSTANCE_SEPARATOR, biological_feature_ids, exact_value_pattern, feature_instance
from gbdraw.features.colors import build_specific_color_rules
from gbdraw.features.selector_values import (
    ColorRuleList, fold_qualifier_key, get_feature_hash, iter_specific_color_rules,
)
from gbdraw.features.source import SourceFeatureCatalog
from gbdraw.io.genome import load_fasta, load_gbks, parse_gff_fasta
from gbdraw.io.record_select import RecordSelector
from gbdraw.io.regions import RecordWindow, RegionSpec, record_read_as
from gbdraw.layout.similarity_alignment import (
    SimilarityAlignmentPlan,
    SimilarityAlignmentReference,
    SimilarityAlignmentReferenceError,
)
from gbdraw.render.export_limits import checked_png_dpi
from gbdraw.render.formats import parse_output_formats
from gbdraw.render.output_paths import is_windows_reserved_filename_component

from .options import (
    CircularDiagramOptions,
    CircularMultiRecordOptions,
    ColorOptions,
    LinearDiagramOptions,
    LinearMultiRecordOptions,
    LinearRecordTranslation,
    checked_file_names,
    resolve_circular_diagram_options,
    resolve_linear_diagram_options,
)


def _request_file_names(request: DiagramRequest, where: str) -> None:
    """Check and key the ``file_names`` of ``request`` (:func:`checked_file_names`).

    A request's ``file_names`` give, by source path, the name a file of the request was given as when the path is a
    copy named otherwise: the request decoder gives the name Web Load gives each file of a Session replay (or the
    name the Web page gave a file the Worker staged), so a writer stores and matches every file of the request under
    that name, never its copy's (OV-4124). A path it does not name was given as its own name. They are not part of
    the request (not written, not compared); a copy of the request with ``dataclasses.replace`` keeps them, and a
    new path is read by its own name. A depth track keeps its own files' names (:attr:`DepthTrackInput.file_names`),
    which its format rule reads.
    """

    object.__setattr__(request, "file_names", checked_file_names(request.file_names, where=where))


@dataclass(frozen=True)
class _LegacySimilarityAlignment:
    """Reader-only alignment value carried only by supported old schemas."""

    target: str
    source_schema: int

    def __post_init__(self) -> None:
        if not isinstance(self.target, str) or not self.target.strip() or "\0" in self.target:
            raise ValidationError(
                "Legacy similarity alignment target must be non-empty text without NUL."
            )
        if (
            isinstance(self.source_schema, bool)
            or not isinstance(self.source_schema, int)
            or self.source_schema < 1
        ):
            raise ValidationError(
                "Legacy similarity alignment source schema must be a positive integer."
            )
        object.__setattr__(self, "target", self.target.strip())


def _with_legacy_similarity_alignment(
    request: "LinearDiagramRequest",
    legacy: _LegacySimilarityAlignment,
) -> "LinearDiagramRequest":
    """Attach old-schema state without exposing it through current construction."""

    if not isinstance(request, LinearDiagramRequest) or not isinstance(
        legacy,
        _LegacySimilarityAlignment,
    ):
        raise ValidationError("Legacy similarity alignment attachment is invalid.")
    object.__setattr__(request, "_legacy_similarity_alignment", legacy)
    return request


def _materialized_path(value: str | Path, *, field_name: str) -> Path:
    if not isinstance(value, (str, Path)):
        raise ValidationError(f"{field_name} must identify a materialized file.")
    raw = str(value).strip()
    if not raw or raw in {".", ".."}:
        raise ValidationError(f"{field_name} must identify a materialized file.")
    path = Path(raw)
    if not path.name:
        raise ValidationError(f"{field_name} must identify a materialized file.")
    return path


@dataclass(frozen=True)
class GenBankInputSource:
    """One materialized GenBank input file."""

    path: str | Path

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "path",
            _materialized_path(self.path, field_name="GenBank path"),
        )


@dataclass(frozen=True)
class GffFastaInputSource:
    """One materialized GFF3/FASTA input pair."""

    gff_path: str | Path
    fasta_path: str | Path

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "gff_path",
            _materialized_path(self.gff_path, field_name="GFF3 path"),
        )
        object.__setattr__(
            self,
            "fasta_path",
            _materialized_path(self.fasta_path, field_name="FASTA path"),
        )


@dataclass(frozen=True)
class FastaInputSource:
    """One materialized FASTA file given without GFF3: records with sequence and no features."""

    fasta_path: str | Path

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "fasta_path",
            _materialized_path(self.fasta_path, field_name="FASTA path"),
        )


@dataclass(frozen=True)
class InMemoryRecordSource:
    """One already-parsed sequence record.

    ``source_features``: the catalog of the record's original source, when the
    record is a planned (cropped or reversed) record of an earlier plan.
    """

    record: SeqRecord
    source_features: SourceFeatureCatalog | None = field(default=None, kw_only=True, repr=False)

    def __post_init__(self) -> None:
        if not isinstance(self.record, SeqRecord):
            raise ValidationError("In-memory record source must contain a SeqRecord.")
        if self.source_features is not None and not isinstance(self.source_features, SourceFeatureCatalog):
            raise ValidationError("source_features must be a SourceFeatureCatalog.")


RecordInputSource: TypeAlias = (
    GenBankInputSource | GffFastaInputSource | FastaInputSource | InMemoryRecordSource
)


class RecordCardinality(str, Enum):
    """How many displayed records one input source is allowed to resolve."""

    EXACTLY_ONE = "exactly_one"
    FIRST = "first"
    ALL = "all"


@dataclass(frozen=True)
class RecordPresentation:
    """Per-record presentation and placement values."""

    label: str | None = None
    subtitle: str | None = None
    reverse_complement: bool = False
    grid_row: int | None = None
    grid_column: int | None = None

    def __post_init__(self) -> None:
        for field_name in ("label", "subtitle"):
            value = getattr(self, field_name)
            if value is not None and not isinstance(value, str):
                raise ValidationError(f"Record {field_name} must be a string or None.")
            if isinstance(value, str):
                object.__setattr__(self, field_name, value.strip() or None)
        if not isinstance(self.reverse_complement, bool):
            raise ValidationError("reverse_complement must be a boolean.")
        for field_name in ("grid_row", "grid_column"):
            value = getattr(self, field_name)
            if value is not None and (
                not isinstance(value, int) or isinstance(value, bool) or value < 1
            ):
                raise ValidationError(f"{field_name} must be a positive integer or None.")
        if self.grid_column is not None and self.grid_row is None:
            raise ValidationError("grid_column requires grid_row.")


@dataclass(frozen=True)
class RecordDisplayOptions:
    """Per-record topology override and optional 1-based source display start."""

    is_circular: bool | None = None
    start_coordinate: int | None = None

    def __post_init__(self) -> None:
        if self.is_circular is not None and not isinstance(self.is_circular, bool):
            raise ValidationError("is_circular must be a boolean or None.")
        if self.start_coordinate is not None:
            if (
                not isinstance(self.start_coordinate, int)
                or isinstance(self.start_coordinate, bool)
                or self.start_coordinate < 1
            ):
                raise ValidationError("start_coordinate must be a positive integer or None.")
            if self.is_circular is False:
                raise ValidationError("An explicit display start requires a circular record.")


# The defaults of ``RecordInput``'s presentation and display: an input left at them gets a new value of its own.
_NEW_PRESENTATION = RecordPresentation()
_NEW_DISPLAY = RecordDisplayOptions()


class _NoRegion:
    """The default of ``RecordInput``'s ``region``: no region was passed, so ``windows`` stand."""


_NO_REGION = _NoRegion()


class _HeldWindows(tuple[RecordWindow, ...]):
    """The windows a ``RecordInput`` holds, which ``dataclasses.replace`` passes back with any region given to it.

    A region given with windows of this type replaces them (OV-2769); a region
    given with windows the caller built conflicts with them.
    """


@dataclass(frozen=True, init=False)
class RecordInput:
    """A record source plus selection, windows, and presentation metadata.

    ``windows`` are the spans of the record drawn, each its own unit of a
    Linear row (D-01); none draws the whole record. A record drawn as one unit
    is placed by its presentation's ``grid_column``; the windows of a record
    with several are placed by their own ``column``. ``region`` is not a
    field: a region given at construction, with its optional record selector,
    is read as one window (D-09); read back, ``region`` is that one window
    named by the record's selector, ``None`` without windows, and an error
    with several (D-20). Windows of one record may overlap (D-18).
    A ``region`` passed explicitly, ``None`` included, is the record's one span
    and replaces the windows the record held, so
    ``dataclasses.replace(record, region=None)`` draws the record whole and
    ``replace(record, region=other)`` crops it again, as before windows
    (OV-2769); without ``region``, ``replace`` copies ``windows``. A region
    given with windows of the caller's own is refused: give one or the other.
    ``source_record_ids`` are the IDs of every record of the file the record
    was read from, when its source holds only some of them (a Session that
    embeds the records a figure drew, OV-4329); empty, they are the source's.
    """

    source: RecordInputSource
    selector: RecordSelector | None = None
    presentation: RecordPresentation = field(default_factory=RecordPresentation)
    record_key: str | None = None
    cardinality: RecordCardinality = RecordCardinality.EXACTLY_ONE
    display: RecordDisplayOptions = field(default_factory=RecordDisplayOptions)
    windows: Sequence[RecordWindow] = ()
    source_record_ids: tuple[str, ...] = ()

    def __init__(
        self,
        source: RecordInputSource,
        selector: RecordSelector | None = None,
        region: RegionSpec | None | _NoRegion = _NO_REGION,
        presentation: RecordPresentation = _NEW_PRESENTATION,
        record_key: str | None = None,
        cardinality: RecordCardinality = RecordCardinality.EXACTLY_ONE,
        display: RecordDisplayOptions = _NEW_DISPLAY,
        windows: Sequence[RecordWindow] = (),
        source_record_ids: Sequence[str] = (),
    ) -> None:
        # The positional order of the fields before windows (D-09): ``region`` stays third. Each input left at its
        # default gets its own presentation and display, as the fields' default factories give.
        presentation = RecordPresentation() if presentation is _NEW_PRESENTATION else presentation
        display = RecordDisplayOptions() if display is _NEW_DISPLAY else display
        # A region passed explicitly is the record's one span: it replaces the windows the record held, which
        # ``replace`` passes back (OV-2769); windows the caller built conflict with it.
        conflict = not isinstance(region, _NoRegion) and bool(windows) and not isinstance(windows, _HeldWindows)
        if isinstance(region, _NoRegion):
            region = None
        else:
            windows = ()
        for name, value in (
            ("source", source), ("selector", selector), ("presentation", presentation),
            ("record_key", record_key), ("cardinality", cardinality), ("display", display), ("windows", windows),
            ("source_record_ids", source_record_ids),
        ):
            object.__setattr__(self, name, value)
        self._validate(region, conflict=conflict)

    @property
    def region(self) -> RegionSpec | None:
        """The one window as the region that gives it, named by the record's selector; ``None`` without windows."""

        if not self.windows:
            return None
        if len(self.windows) > 1:
            raise ValidationError(
                "This record has several windows; read RecordInput.windows instead of region.",
                diagnostic={"code": "INPUT_INVALID"},
            )
        span = self.windows[0].region()
        if self.selector is None:
            return span
        return replace(
            span,
            raw=f"{self.selector.raw}:{span.raw}",
            record_id=self.selector.record_id,
            record_index=self.selector.record_index,
        )

    def _validate(self, region: RegionSpec | None, *, conflict: bool) -> None:
        """Refuse a field of the wrong type first, then a region given with windows (``conflict``), whose refusal
        names the record by its fields (``refusal_name``, OV-4630)."""

        if not isinstance(
            self.source,
            (GenBankInputSource, GffFastaInputSource, FastaInputSource, InMemoryRecordSource),
        ):
            raise ValidationError(
                "Record source must be GenBank, GFF3/FASTA, FASTA, or an in-memory SeqRecord.",
                diagnostic={"code": "INPUT_INVALID"},
            )
        if not isinstance(self.cardinality, RecordCardinality):
            raise ValidationError(
                "Record cardinality must be a RecordCardinality value."
            )
        if not isinstance(self.display, RecordDisplayOptions):
            raise ValidationError("Record display has an unsupported type.")
        if not isinstance(self.presentation, RecordPresentation):
            raise ValidationError("Record presentation has an unsupported type.")
        if self.record_key is not None:
            if not isinstance(self.record_key, str) or not self.record_key.strip():
                raise ValidationError("record_key must be a non-empty string or None.")
            object.__setattr__(self, "record_key", self.record_key.strip())
        if self.selector is not None:
            if not isinstance(self.selector, RecordSelector):
                raise ValidationError("Record selector has an unsupported type.", diagnostic={"code": "INPUT_INVALID"})
            if (self.selector.record_id is None) == (self.selector.record_index is None):
                raise ValidationError("Record selector must identify one record ID or index.")
            if self.selector.record_index is not None and self.selector.record_index < 0:
                raise ValidationError("Record selector index must be non-negative.")
            if self.cardinality is not RecordCardinality.EXACTLY_ONE:
                raise ValidationError(
                    "A record selector identifies one record and therefore requires "
                    "RecordCardinality.EXACTLY_ONE."
                )
        self._validate_source_record_ids()
        if conflict:
            raise ValidationError(
                f"{self.refusal_name()}: give a region or windows, not both.", diagnostic={"code": "INPUT_INVALID"}
            )
        if region is not None:
            if not isinstance(region, RegionSpec):
                raise ValidationError("Record region has an unsupported type.")
            if region.file_selector is not None:
                raise ValidationError(
                    "A materialized RecordInput region must not contain a file selector."
                )
            # A start after the end is a span across the origin (``:origin``); the crop needs a circular record.
            if region.start < 1 or region.end < 1:
                raise ValidationError("Record region coordinates are invalid.")
            if region.record_index is not None and region.record_index < 0:
                raise ValidationError("Record region selector index must be non-negative.")
            region_selects_record = (
                region.record_id is not None or region.record_index is not None
            )
            if self.selector is not None and region_selects_record:
                raise ValidationError(
                    "Specify the record selector either on RecordInput or in its region, not both."
                )
            if (
                region_selects_record
                and self.cardinality is not RecordCardinality.EXACTLY_ONE
            ):
                raise ValidationError(
                    "A selector-qualified region identifies one record and therefore "
                    "requires RecordCardinality.EXACTLY_ONE."
                )
            # The boundary adapter of D-09: a region is one window; a record
            # selector in it selects the record.
            if region_selects_record:
                object.__setattr__(self, "selector", region.record_selector())
            object.__setattr__(self, "windows", (RecordWindow.from_region(region),))
        self._validate_windows()

    @property
    def is_reversed(self) -> bool:
        """Whether the record is drawn reverse-complemented: by its presentation, or by its windows, all reversed."""

        return self.presentation.reverse_complement or (
            bool(self.windows) and all(window.reverse_complement for window in self.windows)
        )

    def oriented(self, reverse: bool) -> RecordInput:
        """This input drawn in the absolute direction ``reverse``: on its windows when it has them, else on the record."""

        if self.windows:
            return replace(
                self,
                windows=tuple(replace(window, reverse_complement=reverse) for window in self.windows),
                presentation=replace(self.presentation, reverse_complement=False),
            )
        return replace(self, presentation=replace(self.presentation, reverse_complement=reverse))

    def refusal_name(self) -> str:
        """How a refusal names this record (PD-OI-122): its selector, else its key, and its file."""

        source = self.source
        if isinstance(source, GenBankInputSource):
            file_name: str | None = Path(source.path).name
        elif isinstance(source, (GffFastaInputSource, FastaInputSource)):
            file_name = Path(source.fasta_path).name
        else:
            file_name = None
        name = (self.selector.raw if self.selector is not None else self.record_key) or (
            str(source.record.id) if isinstance(source, InMemoryRecordSource) else None
        )
        label = f"Record {name!r}" if name else "A record"
        return f"{label} ({file_name})" if file_name else label

    def _validate_source_record_ids(self) -> None:
        # Named by ``refusal_name``, so it runs after the selector's own type check.
        ids: object = self.source_record_ids
        if (
            isinstance(ids, (str, bytes))
            or not isinstance(ids, Sequence)
            or not all(isinstance(record_id, str) and record_id for record_id in ids)
        ):
            raise ValidationError(
                f"{self.refusal_name()}: source_record_ids must be a sequence of non-empty strings.",
                diagnostic={"code": "INPUT_INVALID"},
            )
        object.__setattr__(self, "source_record_ids", tuple(ids))

    def _validate_windows(self) -> None:
        if isinstance(self.windows, (str, bytes)) or not isinstance(self.windows, Sequence):
            raise ValidationError("Record windows must be a sequence of RecordWindow values.", diagnostic={"code": "INPUT_INVALID"})
        windows = _HeldWindows(self.windows)
        if not all(isinstance(window, RecordWindow) for window in windows):
            raise ValidationError("Record windows must contain RecordWindow values.", diagnostic={"code": "INPUT_INVALID"})
        object.__setattr__(self, "windows", windows)
        if not windows:
            return
        if self.selector is None and self.cardinality is RecordCardinality.ALL:
            raise ValidationError(
                "A selectorless per-input region cannot be combined with "
                "RecordCardinality.ALL; use request record_options for "
                "collection-level regions.",
                diagnostic={"code": "INPUT_INVALID"},
            )
        # A record drawn as one unit is placed by its presentation; a record with several windows places each
        # window by its own column (D-08).
        if len(windows) == 1 and windows[0].column is not None:
            raise ValidationError("A record with one window is placed by its presentation's grid_column.", diagnostic={"code": "INPUT_INVALID"})
        if len(windows) > 1 and self.presentation.grid_column is not None:
            raise ValidationError("A record with several windows places each window by its own column.", diagnostic={"code": "INPUT_INVALID"})
        if self.presentation.reverse_complement and (
            len(windows) > 1 or windows[0].reverse_complement
        ):
            raise ValidationError(
                f"{self.refusal_name()}: reverse complement is set in both the region and record presentation."
                if len(windows) == 1
                else f"{self.refusal_name()} has several windows: reverse-complement each window, not the record.",
                diagnostic={"code": "INPUT_INVALID"},
            )


@dataclass(frozen=True)
class RecordCollectionOptions:
    """Transforms applied after all unresolved inputs have expanded."""

    regions: Sequence[RegionSpec] = ()
    labels: Sequence[str] = ()
    subtitles: Sequence[str] = ()

    def __post_init__(self) -> None:
        for field_name in ("regions", "labels", "subtitles"):
            value = getattr(self, field_name)
            if isinstance(value, (str, bytes)) or not isinstance(value, Sequence):
                raise ValidationError(
                    f"Record collection {field_name} must be a sequence."
                )
        regions = tuple(self.regions)
        if not all(isinstance(region, RegionSpec) for region in regions):
            raise ValidationError(
                "Record collection regions must contain RegionSpec values."
            )
        object.__setattr__(self, "regions", regions)
        for field_name in ("labels", "subtitles"):
            raw_values = tuple(getattr(self, field_name))
            if not all(isinstance(value, str) for value in raw_values):
                raise ValidationError(
                    f"Record collection {field_name} must contain strings."
                )
            values = tuple(value.strip() for value in raw_values)
            object.__setattr__(self, field_name, values)


def _normalized_formats(formats: Sequence[str] | str) -> tuple[str, ...]:
    if not isinstance(formats, (str, Sequence)):
        raise ValidationError("formats must be a string or sequence of strings.")
    return parse_output_formats(formats)


def _validate_interactive_metadata_policy(
    policy: object,
    formats: Sequence[str],
) -> None:
    if policy not in {"auto", "required", "omit"}:
        raise ValidationError(
            "interactive_metadata_policy must be 'auto', 'required', or 'omit'."
        )
    if policy == "required" and "interactive_svg" not in formats:
        raise ValidationError(
            "interactive metadata can be required only when interactive_svg is requested."
        )


def _contains_ascii_control(value: str) -> bool:
    return any(ord(character) < 32 or ord(character) == 127 for character in value)


# The CLI Session sidecar "<prefix>.gbdraw" is staged as
# ".<name>.<random>.tmp" (21 bytes more than the prefix); 200 bytes keeps it,
# and "<prefix>.interactive.svg", within the 255-byte file name limit of
# common filesystems.
# A File card (RecordCardinality.ALL) that expands names its records "<card key>:<position>".
EXPANDED_RECORD_KEY_SEPARATOR = ":"


def expanded_record_key(card_key: str, position: int) -> str:
    """The key of the record at ``position`` (from 1) of the file a File card draws whole, when it draws several."""

    return f"{card_key}{EXPANDED_RECORD_KEY_SEPARATOR}{position}"


# The record key of the n-th record input when it names none (`record-<n>`). The Web Source recipe names a CLI
# record by it and by ``EXPANDED_RECORD_KEY_SEPARATOR`` (gbdraw/web/js/contracts/schema.generated.js, read from
# ``gbdraw.api.record_planning``).
CLI_RECORD_KEY_PREFIX = "record-"


def cli_input_record_key(index: int) -> str:
    """The record key of record input ``index`` (from 0) when it names none, ``record-<index + 1>``: the key the
    planner gives each record it draws (alone, or before ":<k>" for one of several records of its file), the uid of
    the CLI's File card ``index``, and the key a request decoder gives a record that stores none (schema 1)."""

    return f"{CLI_RECORD_KEY_PREFIX}{index + 1}"


def fresh_record_keys(keys: Sequence[str], *, inputs: set[str], units: set[str]) -> tuple[str, ...]:
    """A key for each of ``keys`` that names no other record: ``<key>``, else ``<key>-2``, ``<key>-3``, ... The one
    unique-key rule: a pasted record takes it in its drawing, and a record of units apart whose key another record
    draws under takes it in its request (:func:`windows_of_one_record`).

    A key is taken by a record the drawing draws (``units``) and by any key the
    Web reads as one of its records: a member ``<input key>:<n>`` of a record
    input that draws a whole file, or an input key ``<key>:<n>`` of which the
    key would be the File card.
    """
    def taken(key: str) -> bool:
        return key in units or key in inputs or any(
            _expands(key, other) or _expands(other, key) for other in inputs
        )

    fresh: list[str] = []
    for key in keys:
        candidate, number = key, 1
        while taken(candidate) or candidate in fresh:
            number += 1
            candidate = f"{key}-{number}"
        fresh.append(candidate)
    return tuple(fresh)


def _expands(key: str, card: str) -> bool:
    """Whether ``key`` is the key of a member of the File card ``card`` (``expanded_record_key``)."""
    prefix = f"{card}{EXPANDED_RECORD_KEY_SEPARATOR}"
    return key.startswith(prefix) and key[len(prefix):].isdigit() and not key[len(prefix):].startswith("0")


def given_record_key(record_input: RecordInput, index: int) -> str:
    """The key record input ``index`` (from 0) is given with: its own ``record_key``, else
    :func:`cli_input_record_key`. The planner keys the records the input draws by it, and a request's feature
    overrides, placements and feature-identity annotations name the input by it."""

    return record_input.record_key or cli_input_record_key(index)


def _instance_suffix(record_key: str) -> str:
    """How a feature instance of the record ``record_key`` ends (``feature_instance``)."""

    return FEATURE_INSTANCE_SEPARATOR + record_key


def _instance_pattern_suffix(record_key: str) -> str:
    """How the exact pattern of a feature instance of the record ``record_key`` ends (``exact_value_pattern``)."""

    return exact_value_pattern(_instance_suffix(record_key))[1:]


# The exact spellings of a ``hash`` colour row that names a feature instance: the instance, or its exact pattern. The
# Session writer rewrites a row so spelled for a renamed record (``gbdraw.session_request_codec``).
INSTANCE_SPELLINGS: tuple[Callable[[str], str], ...] = (_instance_suffix, _instance_pattern_suffix)

# What the split-key colour check of a Linear request read (:func:`_refuse_colour_rows_of_split_keys`): the position
# of each record input whose feature a ``hash`` row colours under the key its held origin names, with the key the
# input was drawn with then.
ColourRowKeys: TypeAlias = tuple[tuple[int, "str | None"], ...]


def _refuse_colour_rows_of_split_keys(records: Sequence[RecordInput], colors: ColorOptions | None) -> ColourRowKeys:
    """Refuse a colour table whose ``hash`` row colours, under a key ``K``, a feature of a unit that no longer draws
    under ``K`` and does not colour it under the key it draws with (:func:`_refuse_lost_colour_rows`); return what
    the check read. The answer is held once per planning (:func:`drawn_record_keys_held`): a request the planning
    builds draws the planning's records, so its rows are not read again, and it holds the keys the planning holds
    for its inputs; the planning answers them again against the planner's keys when those differ
    (:func:`refuse_colour_rows_of_planned_keys`)."""

    values = _instance_row_values(colors)
    answered = _ANSWERED_INSTANCE_ROWS.get()
    if not values:
        return ()
    if answered is not None and values in answered:
        held = _HELD_DRAWN_RECORD_KEYS.get() or {}
        return tuple(
            (position, found[1]) for position, record_input in enumerate(records)
            if (found := held.get(id(record_input))) is not None and found[0] is record_input
        )
    keys = _refuse_lost_colour_rows(records, colors)
    if answered is not None:
        answered.add(values)
    return keys


def refuse_colour_rows_of_planned_keys(request: LinearDiagramRequest, planned: Mapping[int, str]) -> None:
    """Refuse ``request``'s colour rows as :func:`_refuse_colour_rows_of_split_keys` does, against the key the planner
    draws each record input with (``planned``, by input position), when one differs from the key the request read:
    a record edited since the request was built draws its windows apart (DL-122 (3))."""

    if any(planned.get(position) != key for position, key in request._colour_row_keys):
        _refuse_lost_colour_rows(
            request.records, request.options.colors, [planned.get(position) for position in range(len(request.records))]
        )


def _refuse_lost_colour_rows(
    records: Sequence[RecordInput], colors: ColorOptions | None, drawn: Sequence[str | None] | None = None
) -> ColourRowKeys:
    """Refuse a ``hash`` row of ``colors`` that the renderer's matcher (``iter_specific_color_rules``) matches to a
    feature of a unit under the key ``K`` its held origin names, and not under the key the unit draws with: units of
    different records answered to ``K`` (:func:`windows_of_one_record`), so it draws apart, and the row would colour
    none of it (OV-4838, R6-2). ``drawn``: the key each record draws with, else :func:`drawn_record_identities`. A
    row colouring a feature of the record still drawn under ``K`` colours it as before. Return the position and drawn
    key of each input a row colours under ``K``.

    Origins and drawn keys are read only when a row matches a feature under the key a unit's origin states
    (``stated_window_origin``), so a table that names no unit reads no record content."""

    rules = _hash_colour_rules(colors)
    stated = [_window_origin(record_input, stated_window_origin) for record_input in records]
    coloured = {
        position: found for position, origin in enumerate(stated)
        if rules and origin is not None and (found := _features_coloured(_held_record(records[position]), rules,
                                                                         str(origin.window_of)))
    }
    if not coloured:
        return ()
    origins = [None if origin is None else _window_origin(record_input) for record_input, origin in zip(records, stated)]
    if drawn is None:
        drawn = drawn_record_identities(records, linear=True, origins=origins)
    lost = sorted({
        str(origin.window_of) for position, found in coloured.items()
        if (origin := origins[position]) is not None and drawn[position] != str(origin.window_of)
        and any(rows - _rows_colouring(feature, rules, biological_id, drawn[position], _held_record(records[position]))
                for feature, biological_id, rows in found)
    })
    if lost:
        raise ValidationError(
            f"A colour row names a feature instance of record {lost[0]!r}, which windows of different records were "
            "given under; name the instance by the key each record is drawn with.",
            diagnostic={"code": "INPUT_INVALID", "field": "value"},
        )
    return tuple((position, drawn[position]) for position in coloured if origins[position] is not None)


def _instance_row_values(colors: ColorOptions | None) -> frozenset[str]:
    """The values of the ``hash`` rows of ``colors``' colour table: any of them may name a feature instance (the
    renderer's matcher decides, ``_refuse_lost_colour_rows``)."""

    table = None if colors is None else colors.color_table
    if table is None or table.empty or not {"qualifier_key", "value"} <= set(table.columns):
        return frozenset()
    return frozenset(
        str(value) for qualifier_key, value in zip(table["qualifier_key"], table["value"], strict=True)
        if fold_qualifier_key(qualifier_key) == "hash"
    )


def _held_record(record_input: RecordInput) -> SeqRecord:
    """The record of an in-memory record input (``_window_origin`` read its origin)."""

    return cast(InMemoryRecordSource, record_input.source).record


def _hash_colour_rules(colors: ColorOptions | None) -> dict[str, dict[str, ColorRuleList]]:
    """The ``hash`` rows of ``colors``' colour table compiled as the renderer compiles them
    (``build_specific_color_rules``), each captioned with its row's place; a row whose pattern does not compile is
    left to the renderer, which reports it."""

    table = None if colors is None else colors.color_table
    if table is None or table.empty or not {"feature_type", "qualifier_key", "value"} <= set(table.columns):
        return {}
    rows = [
        (feature_type, "hash", str(value), "#000000", str(place))
        for place, (feature_type, qualifier_key, value)
        in enumerate(zip(table["feature_type"], table["qualifier_key"], table["value"], strict=True))
        if fold_qualifier_key(qualifier_key) == "hash" and _compiles(str(value))
    ]
    return build_specific_color_rules(
        DataFrame(rows, columns=["feature_type", "qualifier_key", "value", "color", "caption"])
    ) if rows else {}


def _compiles(pattern: str) -> bool:
    """Whether ``pattern`` compiles as a colour row's pattern."""

    try:
        re.compile(pattern, re.IGNORECASE)
    except re.error:
        return False
    return True


def _features_coloured(
    record: SeqRecord, rules: Mapping[str, Mapping[str, ColorRuleList]], record_key: str
) -> list[tuple[SeqFeature, str, set[int]]]:
    """Each feature of ``record`` with a biological feature ID whose instance under ``record_key`` a row of
    ``rules`` matches, with the ID and the places of those rows."""

    biological_id = biological_feature_ids(record)
    return [
        (feature, found, rows) for feature in record.features
        if (found := biological_id(feature)) is not None
        and (rows := _rows_colouring(feature, rules, found, record_key, None))
    ]


def _rows_colouring(
    feature: SeqFeature, rules: Mapping[str, Mapping[str, ColorRuleList]], biological_id: str,
    record_key: str | None, record: SeqRecord | None,
) -> set[int]:
    """The places of the rows of ``rules`` the renderer's matcher (``iter_specific_color_rules``) colours ``feature``
    by when it draws under ``record_key``: in its stable hash, read when ``record`` is given, and in its instance."""

    feature_hash = None if record is None else get_feature_hash(feature, str(record.id))
    return {
        int(str(place)) for _color, place, _rank in iter_specific_color_rules(
            feature, rules, selector={"hash": feature_hash},
            instance=None if record_key is None else feature_instance(biological_id, record_key),
        )
    }


class InputPlace(NamedTuple):
    """Where one record input stands in a Linear grid before its records expand: its row, its column (a record drawn
    whole or in one window), the columns of its windows (a record drawn in several), and how many records it draws."""

    row: int | None
    column: int | None
    window_columns: tuple[int | None, ...]
    records: int

    @classmethod
    def at(cls, row: int | None, column: int | None, window_columns: Sequence[int | None], records: int) -> InputPlace:
        """The place of an input at ``row`` and ``column`` whose windows stand at ``window_columns`` (a record drawn
        in one window stands at the input's column) and which draws ``records`` records."""

        return cls(row, column, tuple(window_columns) if len(window_columns) > 1 else (), records)

    @classmethod
    def of(cls, record_input: RecordInput, records: int) -> InputPlace:
        """The place of ``record_input``, which draws ``records`` records."""

        presentation = record_input.presentation
        return cls.at(
            presentation.grid_row, presentation.grid_column, [window.column for window in record_input.windows], records
        )

    def record_column(self, index: int) -> int | None:
        """The column of the input's record ``index`` (from 0, in file order)."""

        return None if self.column is None else self.column + index

    def drawn_columns(self) -> tuple[int | None, ...]:
        """The column of each record or window the input draws, in drawing order: its windows' columns when it draws
        several, else one column per record (``record_column``)."""

        return self.window_columns or tuple(self.record_column(index) for index in range(self.records))


# A record with several windows draws each as a unit keyed "<record key>~w<window number>" (D-01); a record with one
# window draws one unit with the record's own key.
WINDOW_UNIT_KEY_SEPARATOR = "~w"


def window_unit_key(record_key: str, window_index: int, window_count: int) -> str:
    """The key of the drawn unit of one window of the record ``record_key`` (the one owner of that key)."""

    return record_key if window_count == 1 else f"{record_key}{WINDOW_UNIT_KEY_SEPARATOR}{window_index + 1}"


# The drawn record key (``drawn_record_identities``) of each record input one request planning has answered, by the
# input's id, with the input itself so that id stays its own. Set only for the length of one planning
# (:func:`drawn_record_keys_held`): an answer never outlives the planning that holds it.
_HELD_DRAWN_RECORD_KEYS: ContextVar[dict[int, tuple[RecordInput, str | None]] | None] = ContextVar(
    "gbdraw_held_drawn_record_keys", default=None
)


# The ``hash`` colour rows (``_instance_row_values``) one planning of a request has found no split key lost for
# (``_refuse_colour_rows_of_split_keys``). Set only for the length of one planning of a request
# (:func:`drawn_record_keys_held`), whose requests all draw that request's records.
_ANSWERED_INSTANCE_ROWS: ContextVar[set[frozenset[str]] | None] = ContextVar(
    "gbdraw_answered_instance_rows", default=None
)


def _window_origin(
    record_input: RecordInput, origin_of: Callable[[SeqRecord], RecordOrigin | None] = held_window_origin
) -> RecordOrigin | None:
    """The held origin of ``record_input`` when it is an in-memory record given without windows of its own that is
    still a window of a record (``held_window_origin``), else ``None``; ``origin_of`` reads the origin."""

    if record_input.windows or not isinstance(record_input.source, InMemoryRecordSource):
        return None
    return origin_of(record_input.source.record)


def drawn_record_identities(
    records: Sequence[RecordInput], *, linear: bool, origins: Sequence[RecordOrigin | None] | None = None
) -> tuple[str | None, ...]:
    """The key of the record each of ``records`` draws: its own key, or, for an in-memory record that is still one of
    several windows of a record, that record's key, as its held origin says (``held_window_origin``, D-01), while that
    key names windows cut from one record, else the key of the first unit cut from its record
    (:func:`windows_of_one_record`). A planned unit (a projected request) and a unit given again unchanged read the
    same answer; an edited unit and a unit given with windows of its own are records of their own, as the planner
    draws them (``ResolvedRecordProvenance.translation_key``). Inside one planning, the answer that planning holds for each
    input (:func:`drawn_record_keys_held`). A collection region is resolved only with the records it selects: the
    request leaves the coverage of a unit it may select to its plan (``LinearDiagramRequest``).

    Record translations and a Similarity alignment plan are keyed by it: the windows of a record move as one (D-50).
    ``linear``: the records are drawn on a Linear drawing (else on a Circular canvas or in a batch, where each unit
    keeps its origin's answer, :func:`windows_of_one_record`). ``origins``: the records' held origins
    (:func:`_window_origin`) when the caller has read them, so they are not read again.
    """

    held_keys = _HELD_DRAWN_RECORD_KEYS.get() or {}
    held = [
        found if (found := held_keys.get(id(record_input))) is not None and found[0] is record_input else None
        for record_input in records
    ]
    # Read by position: a record of units apart takes the key of its first unit, by its place (``given_record_key``).
    window_origins = [
        None if found is not None else _window_origin(record_input) if origins is None else origins[position]
        for position, (record_input, found) in enumerate(zip(records, held, strict=True))
    ]
    return tuple(
        key if found is None else found[1]
        for found, key in zip(held, drawn_identities_of(records, window_origins, linear=linear), strict=True)
    )


def drawn_identities_of(
    records: Sequence[RecordInput], origins: Sequence[RecordOrigin | None], *, linear: bool
) -> tuple[str | None, ...]:
    """:func:`drawn_record_identities` of ``records`` without the answers a planning holds: ``origins`` are their held
    origins (``None``: none), for a caller that read them once itself. An input with windows of its own is a record
    of its own."""

    return tuple(
        record_input.record_key if record_input.windows or window_of is None else window_of
        for record_input, window_of in zip(
            records, windows_of_one_record(records, origins, linear=linear).window_of, strict=True
        )
    )


class UnitRecords(NamedTuple):
    """Which record each of a request's record inputs is a window of (:func:`windows_of_one_record`)."""

    # By request position, the key of the record the input is a window of, or ``None``: a record of its own.
    window_of: tuple[str | None, ...]


class _CutSource(NamedTuple):
    """One record that units of one key were cut from, and the positions of those units."""

    record: SeqRecord | None  # the record cut from; ``None`` for the record of the request drawn under the key
    units: list[int]
    # The position of the record of the request drawn under the key, when the units may be its windows (OV-4924).
    own: int | None


def source_details(source: RecordInputSource) -> tuple[RecordSourceKind, tuple[str, ...]]:
    """The one reading of a record source: its kind and the paths of its files, in resource order."""
    if isinstance(source, GenBankInputSource):
        return "genbank", (str(source.path),)
    if isinstance(source, GffFastaInputSource):
        return "gff_fasta", (str(source.gff_path), str(source.fasta_path))
    if isinstance(source, FastaInputSource):
        return "fasta", (str(source.fasta_path),)
    if isinstance(source, InMemoryRecordSource):
        return "memory", ()
    raise ValidationError("Unsupported record input source.")


GenBankLoader = Callable[..., list[SeqRecord]]
GffFastaLoader = Callable[..., list[SeqRecord]]
FastaLoader = Callable[..., list[SeqRecord]]


class RecordLoaders(NamedTuple):
    """The readers a record source is parsed with, one per kind of file."""

    genbank: GenBankLoader = load_gbks
    gff_fasta: GffFastaLoader = parse_gff_fasta
    fasta: FastaLoader = load_fasta


def read_file_records(
    source: RecordInputSource, loaders: RecordLoaders, gff_catalogs: list[SourceFeatureCatalog] | None = None
) -> list[SeqRecord]:
    """The records of a record source read from files, as ``loaders`` parse them: the one reading of a file input
    (the planner's, and a request's that must know what a file input draws before it is planned)."""

    if isinstance(source, GenBankInputSource):
        return loaders.genbank([str(source.path)])
    if isinstance(source, FastaInputSource):
        return loaders.fasta([str(source.fasta_path)])
    if isinstance(source, GffFastaInputSource):
        # One parse serves every type filter: the planner applies it in memory.
        return loaders.gff_fasta(
            str(source.gff_path), str(source.fasta_path),
            source_feature_catalogs=[] if gff_catalogs is None else gff_catalogs,
        )
    raise ValidationError("Unsupported record input source.")


def _selected_source_indexes(
    records: Sequence[SeqRecord],
    selector: RecordSelector | None,
) -> list[int]:
    if selector is None:
        return list(range(len(records)))
    if selector.record_index is not None:
        index = selector.record_index
        if index < 0 or index >= len(records):
            raise ValidationError(
                f"Record selector {selector.label()} is out of range "
                f"(loaded {len(records)} record(s))."
            )
        return [index]
    record_id = selector.record_id or ""
    matches = [
        index for index, record in enumerate(records) if record.id == record_id
    ]
    if not matches:
        raise ValidationError(
            f"Record selector '{record_id}' did not match any record ID."
        )
    if len(matches) > 1:
        raise ValidationError(
            f"Record selector '{record_id}' matched multiple records. "
            "Use #index to disambiguate."
        )
    return matches


def _cardinality_indexes(
    indexes: Sequence[int],
    *,
    cardinality: RecordCardinality,
    input_index: int,
) -> tuple[int, ...]:
    selected = tuple(indexes)
    if cardinality is RecordCardinality.EXACTLY_ONE:
        if len(selected) != 1:
            raise ValidationError(
                f"RecordInput #{input_index + 1} requires exactly one record; "
                f"resolved {len(selected)}. Add a selector, use "
                "RecordCardinality.FIRST, or explicitly use RecordCardinality.ALL. "
                "For per-record CLI settings, use --records_table."
            )
        return selected
    if not selected:
        raise ValidationError(
            f"RecordInput #{input_index + 1} resolved no records."
        )
    if cardinality is RecordCardinality.FIRST:
        return selected[:1]
    if cardinality is RecordCardinality.ALL:
        return selected
    raise ValidationError("Unsupported record cardinality.")


def selected_record_indexes(records: Sequence[SeqRecord], record_input: RecordInput, input_index: int) -> tuple[int, ...]:
    """The indexes of the records of its source that ``record_input`` (request position ``input_index``) draws: its
    selector's, then its cardinality's (the one owner, for the planner and a request that reads a file input)."""

    return _cardinality_indexes(
        _selected_source_indexes(records, record_input.selector),
        cardinality=record_input.cardinality,
        input_index=input_index,
    )


class SourceFileContents:
    """The content of record source files, compared across drawings: the one owner of "these records read the same
    file" (a paste's duplicates, the Similarity alignment's source fingerprints).

    Each drawing of a Session stages its own copy of a file, so a file is the
    same by its bytes, not its path. A size is read first; a file is read once,
    in chunks, and only when its SHA-256 is asked for.
    """

    def __init__(self) -> None:
        self._sizes: dict[str, int] = {}
        self._digests: dict[str, str] = {}

    @staticmethod
    def files(source: RecordInputSource) -> tuple[RecordSourceKind, tuple[str, ...]]:
        """The kind of a record source and the paths of its files (none for a record held in memory)."""
        return source_details(source)

    def sizes(self, paths: Sequence[str]) -> tuple[int, ...]:
        for path in paths:
            if path not in self._sizes:
                self._sizes[path] = Path(path).stat().st_size
        return tuple(self._sizes[path] for path in paths)

    @staticmethod
    def fingerprint(chunks: Iterable[bytes]) -> str:
        """The content identity of one source file, given as its bytes in one or more chunks: their SHA-256.

        The one owner of this value for files on disk (:meth:`digests`) and for
        the bytes a Session holds (an alignment reset receipt's binding).
        """
        hasher = hashlib.sha256()
        for chunk in chunks:
            hasher.update(chunk)
        return hasher.hexdigest()

    def digests(self, paths: Sequence[str]) -> tuple[str, ...]:
        for path in paths:
            if path not in self._digests:
                with open(path, "rb") as handle:
                    self._digests[path] = self.fingerprint(iter(lambda: handle.read(1 << 20), b""))
        return tuple(self._digests[path] for path in paths)

    def same(self, first: Sequence[str], second: Sequence[str]) -> bool:
        """Whether two lists of files hold the same bytes, file by file: one file (two spellings of a path, a link)
        without a read, else sizes first, then digests."""
        return len(first) == len(second) and all(
            path == other or os.path.samefile(path, other)
            or (self.sizes((path,)) == self.sizes((other,)) and self.digests((path,)) == self.digests((other,)))
            for path, other in zip(first, second)
        )


# The records a file input at a request position draws, each with its index in its files, in drawing order, as the
# planner reads them (``read_file_records``, ``selected_record_indexes``): several for a File card that draws them
# under its members' keys (``expanded_record_key``); ``None`` where its files cannot be read.
FileRecordReader: TypeAlias = Callable[[int], "tuple[tuple[int, SeqRecord], ...] | None"]


class ReadFrom(NamedTuple):
    """What one record was read from, as the record drawn under a key and the units given under it compare it
    (:func:`windows_of_one_record`, OV-4924): its source files and its record in them, and the record as read."""

    # The files of a record read from files: one file by its bytes (``SourceFileContents``), not its path spelling.
    files: tuple[str, ...]
    # The record's index in ``files``, and the record as read (``RecordOrigin.read_from``); ``None``: read by ``read``.
    record_index: int | None
    content: RecordContent | None
    # The reading of a file input's record (index, content), asked only when an answer needs it; ``None``: no file input.
    read: Callable[[], tuple[int, RecordContent] | None] | None = None

    def _index(self) -> int | None:
        found = self.read() if self.record_index is None and self.read is not None else None
        return self.record_index if found is None else found[0]

    def _content(self) -> RecordContent | None:
        found = self.read() if self.content is None and self.read is not None else None
        return self.content if found is None else found[1]

    def same_as(self, other: ReadFrom, files: SourceFileContents) -> bool:
        """Whether the two were read from one record: of one file (by its bytes), the same record index in it; else
        the same record as read. A record of a file input that cannot be read as one record is taken as the one: its
        planning refuses it or draws it under keys of its own."""

        if self.files and other.files:
            try:
                same_files = self.files == other.files or files.same(self.files, other.files)
            except OSError:  # a file gone since its record was read: its record as read answers
                same_files = False
            if same_files:
                first, second = self._index(), other._index()
                return first is None or second is None or first == second
        content, other_content = self._content(), other._content()
        return content is None or other_content is None or content.same_as(other_content)


def _request_file_record(records: Sequence[RecordInput]) -> FileRecordReader:
    """The records each file input of a request draws, read as its planner reads them (``read_file_records`` with
    the default loaders, ``selected_record_indexes``), for a request that compares one before it is planned."""

    def read(position: int) -> tuple[tuple[int, SeqRecord], ...] | None:
        record_input = records[position]
        try:
            parsed = read_file_records(record_input.source, RecordLoaders())
            indexes = selected_record_indexes(parsed, record_input, position)
        except (OSError, ValueError, GbdrawError):  # its planning refuses it with the reader's error
            return None
        return tuple((index, parsed[index]) for index in indexes)

    return read


def _records_read_from(
    record_input: RecordInput,
    position: int,
    keys: Collection[str],
    content: Callable[[SeqRecord], RecordContent],
    read: Callable[[], tuple[tuple[int, RecordContent], ...] | None],
) -> list[tuple[str, ReadFrom]]:
    """Each record ``record_input`` (request position ``position``) draws under one of ``keys``, as drawn: its key
    and what it was read from. For a record read from files, its files and its record in them (its selector's index,
    else ``read``, the planner's reading of the input's records); a File card that draws several records draws each
    under its member's key (``expanded_record_key``) with its own index in the card's files, and none under the
    card's key. For a record held in memory, what its held origin says the planner read it from
    (``RecordOrigin.read_from``, the one owner: the planner states what it turned, cut or fitted) or, without one,
    the record itself as it is. A request and the request its planning projects (whose records are such cuts and
    turns, and a card's members one input each) read the same answer."""

    key = given_record_key(record_input, position)
    source = record_input.source
    if not isinstance(source, InMemoryRecordSource):
        files = source_details(source)[1]
        if any(_expands(member, key) for member in keys) and (drawn := read()) is not None and len(drawn) > 1:
            return [
                (member, ReadFrom(files, index, found)) for index, found in drawn
                if (member := expanded_record_key(key, index + 1)) in keys
            ]
        if key not in keys:
            return []
        selector = record_input.selector

        def one() -> tuple[int, RecordContent] | None:
            drawn = read()
            return drawn[0] if drawn is not None and len(drawn) == 1 else None

        return [(key, ReadFrom(files, selector.record_index if selector is not None else None, None, one))]
    if key not in keys:
        return []
    origin = held_record_origin(source.record)
    return [(key, _units_read_from(origin, source.record, source.record, content) if origin is not None else ReadFrom(
        (), None, content(record_read_as(source.record))
    ))]


def _units_read_from(
    origin: RecordOrigin, held_by: SeqRecord, record: SeqRecord, content: Callable[[SeqRecord], RecordContent]
) -> ReadFrom:
    """What a record held in memory, or units cut from ``record``, were read from, as the held origin of ``held_by``
    says while ``held_by`` is unchanged since its planning (``RecordOrigin.read_from_of``), else ``record`` as read
    (``record_read_as``)."""

    return ReadFrom(
        origin.source_paths,
        origin.source_record_index if origin.source_paths else None,
        origin.read_from_of(held_by) or content(record_read_as(record)),
    )


def windows_of_one_record(
    records: Sequence[RecordInput],
    origins: Sequence[RecordOrigin | None],
    file_record: FileRecordReader | None = None,
    *,
    linear: bool,
) -> UnitRecords:
    """The key of the record each of ``records`` is a window of, as its held origin (``origins``) names it (D-01),
    or ``None``: a record of its own.

    The one owner of "the same source record" for units given back (OV-4838): units whose origins name one key are
    windows of one record when they were cut from one record, the same object or the same content
    (``RecordContent.same_as``, read once per record cut from, and only where a key's units were cut from several
    objects). A record of the request drawn under that key (its own ``record_key``) is one more record they may be
    cut from (OV-4924): the units read from what it was read from stay its windows, each unit compared on its own,
    so the answer does not hang on the order of the units (:class:`ReadFrom`: one file by its bytes and the record's
    index in it, else the record as read, as the planner states it on the held origin while the record is unchanged
    since its planning (``RecordOrigin.read_from_of``), and a crop unchanged since its cut as the record it was cut
    from (``record_read_as``), so a crop of a record and that record read alike;
    ``file_record`` is the planner's reading of a file input's record; a request not yet planned reads it as the
    planner does, only where the answer needs it, so a request and its planning give one answer). A key whose units were cut from several records
    no longer names one record: the units cut from each other record are drawn and saved as a record of their own,
    under the key of the first of them (``given_record_key``, in request order), the windows of one record still
    drawn as one, and a unit alone in its record still a window of it (a record of one window, as a region is);
    the record drawn under the key keeps it. Such a key is split: a record translation
    or Similarity alignment plan that names it for the units is refused where the request's keys are checked, and a
    colour row naming an instance of it in a unit drawn apart at the request's build (``LinearDiagramRequest``). A
    record of units apart whose key another record draws under, or another input is given with, takes a fresh key
    (:func:`fresh_record_keys`), in request order: the key is the planner's choice, not the caller's. An input with
    windows of its own is a record of its own and keeps its origin's answer, which its own windows replace.

    Only a Linear drawing (``linear``) draws the windows of one record in one row: on a Circular canvas or in a
    batch each unit keeps its origin's answer and no key is split."""

    answers = [None if origin is None else origin.window_of for origin in origins]
    if not linear:
        return UnitRecords(tuple(answers))
    cut_from: dict[str, list[_CutSource]] = {}
    contents: dict[int, RecordContent] = {}

    def content(source: SeqRecord) -> RecordContent:
        found = contents.get(id(source))
        if found is None:
            found = contents[id(source)] = RecordContent(source)
        return found

    def matching(sources: Sequence[_CutSource], record: SeqRecord) -> _CutSource | None:
        return next((source for source in sources if source.record is record), None) or next(
            (source for source in sources if source.record is not None
             and content(record).same_as(content(source.record))), None
        )

    for position, (record_input, key) in enumerate(zip(records, answers, strict=True)):
        if key is None or record_input.windows:
            continue
        stored = cast(InMemoryRecordSource, record_input.source).record.annotations.get(WINDOW_SOURCE_ANNOTATION)
        if not isinstance(stored, WindowSource):
            continue
        sources = cut_from.setdefault(key, [])
        found = matching(sources, stored.record)
        if found is None:
            sources.append(_CutSource(stored.record, [position], None))
        else:
            found.units.append(position)
    # A record drawn under a key that units name (OV-4924): the units cut from it stay its windows. The key is the
    # one it is drawn under (``given_record_key``), so a record given without one is read as the writer reads it.
    files = SourceFileContents()
    reader = file_record or _request_file_record(records)
    read: dict[int, tuple[tuple[int, RecordContent], ...] | None] = {}

    def file_read(position: int) -> tuple[tuple[int, RecordContent], ...] | None:
        if position not in read:  # read once, and held as their content: the records read are not kept
            found = reader(position)
            read[position] = None if found is None else tuple((index, RecordContent(record)) for index, record in found)
        return read[position]

    for position, (record_input, answer) in enumerate(zip(records, answers, strict=True)):
        if answer is not None and not record_input.windows:
            continue
        for key, read_from in _records_read_from(record_input, position, cut_from, content, partial(file_read, position)):
            sources = cut_from[key]
            # Each unit by what it was read from, so the answer does not hang on the order of the units.
            mine = {
                unit for item in sources if item.record is not None for unit in item.units
                if read_from.same_as(_units_read_from(
                    cast(RecordOrigin, origins[unit]), cast(InMemoryRecordSource, records[unit].source).record,
                    item.record, content,
                ), files)
            }
            rest = (item if item.record is None else item._replace(units=[unit for unit in item.units if unit not in mine])
                    for item in sources)
            sources[:] = [
                _CutSource(None, sorted(mine), position), *(item for item in rest if item.record is None or item.units)
            ]
    # Each unit of a key cut from several records: the key of the first unit of its record, its own when it is the
    # only one or not known to be cut from one of them (a record of one window, as a region is: the Session writes
    # it so, D-09); the units of the record drawn under the key keep it. A record of units apart takes a fresh key
    # where another record draws under its key or another input is given with it, in request order.
    groups: list[list[int]] = []
    for key in sorted(key for key, sources in cut_from.items() if len(sources) > 1):
        kept = {unit for source in cut_from[key] if source.own is not None or len(source.units) > 1 for unit in source.units}
        groups.extend(source.units for source in cut_from[key] if source.own is None and len(source.units) > 1)
        groups.extend(
            [position] for position, (record_input, answer) in enumerate(zip(records, answers, strict=True))
            if answer == key and not record_input.windows and position not in kept
        )
    apart = {position: group for group in groups for position in group}
    taken = {
        given_record_key(record_input, position) if record_input.windows or answer is None else answer
        for position, (record_input, answer) in enumerate(zip(records, answers, strict=True)) if position not in apart
    }
    keys: dict[int, str] = {}
    for group in sorted(groups):
        [keys[group[0]]] = fresh_record_keys(
            [given_record_key(records[group[0]], group[0])],
            inputs={given_record_key(record, position) for position, record in enumerate(records) if position != group[0]},
            units=taken,
        )
        taken.add(keys[group[0]])
    window_of = tuple(
        keys[apart[position][0]] if position in apart else answer for position, answer in enumerate(answers)
    )
    return UnitRecords(window_of)


@contextmanager
def drawn_record_keys_held(request: LinearDiagramRequest | None = None) -> Iterator[None]:
    """The block is one planning of ``request``, or, without one, the building of a request. A request built in it
    from ``request``'s record inputs reads the keys ``request`` read when it was built, and one built from the inputs
    the planner projected reads the planner's keys (:func:`hold_planned_record_keys`), or the keys its default
    translations read (:func:`default_record_translations`), so none reads a record's content again. The planner
    reads each record's held origin itself, so a record edited after ``request`` was built is planned as edited, and
    the projected request is checked against the planner's keys. A request built in a planning of ``request`` draws
    its records, so its ``hash`` colour rows are checked against split keys once (``_ANSWERED_INSTANCE_ROWS``),
    ``request``'s own when it was built, and again against the planner's keys when those differ from the keys the
    check read (:func:`refuse_colour_rows_of_planned_keys`)."""

    held = dict(_HELD_DRAWN_RECORD_KEYS.get() or {})
    if request is not None and request._drawn_record_keys:  # read only for a request with record translations or a plan
        held.update(
            (id(record_input), (record_input, key))
            for record_input, key in zip(request.records, request._drawn_record_keys, strict=True)
        )
    token = _HELD_DRAWN_RECORD_KEYS.set(held)
    answered = _ANSWERED_INSTANCE_ROWS.set(
        None if request is None else {_instance_row_values(request.options.colors)}
    )
    try:
        yield
    finally:
        _ANSWERED_INSTANCE_ROWS.reset(answered)
        _HELD_DRAWN_RECORD_KEYS.reset(token)


def hold_planned_record_keys(records: Sequence[RecordInput], keys: Sequence[str | None]) -> None:
    """Hold, for the rest of the planning in progress (:func:`drawn_record_keys_held`), the key the planner gives each
    record input it projected (``ResolvedRecordProvenance.translation_key``), or the key read for it; nothing outside
    a planning."""

    held = _HELD_DRAWN_RECORD_KEYS.get()
    if held is not None:
        held.update((id(record_input), (record_input, key)) for record_input, key in zip(records, keys, strict=True))


def default_record_translations(records: Sequence[RecordInput]) -> tuple[LinearRecordTranslation, ...]:
    """The record translations of ``records`` drawn where they are: one at the base position per record they draw,
    in drawing order, keyed by its drawn key (:func:`drawn_record_identities`; the windows of a record move as one,
    D-50). The one owner of the translations a request that gives none is drawn and stored with; records without a
    stable key take none (a request with translations refuses them). Inside :func:`drawn_record_keys_held`, the
    request built of ``records`` reads the keys read here."""

    keys = drawn_record_identities(records, linear=True)
    hold_planned_record_keys(records, keys)
    return tuple(LinearRecordTranslation(record_key=key) for key in dict.fromkeys(keys) if key is not None)


def with_record_copies(request: LinearDiagramRequest, records: Sequence[RecordInput]) -> LinearDiagramRequest:
    """``request`` with its record inputs replaced one for one by ``records``, inputs that draw what they replace
    (copies of their records that hold their sequences): the copy reads the keys ``request`` read when it was built
    (:func:`drawn_record_keys_held`), not each record's content again, and holds what its colour-row check read
    (``_colour_row_keys``)."""

    with drawn_record_keys_held(request):
        if request._drawn_record_keys:
            hold_planned_record_keys(records, request._drawn_record_keys)
        copy = replace(request, records=tuple(records))
    object.__setattr__(copy, "_colour_row_keys", request._colour_row_keys)
    return copy


_OUTPUT_PREFIX_MAX_BYTES = 200


@dataclass(frozen=True)
class RenderOutputRequest:
    """Output destination and format policy for a typed render request.

    ``embed_fonts``: the SVG and interactive SVG outputs carry a subset of each
    font they use that gbdraw does not bundle. Like ``overwrite``, it belongs
    to the caller and a Session does not store it.
    """

    output_prefix: str = "out"
    output_directory: str | Path | None = None
    formats: Sequence[str] | str = ("svg",)
    overwrite: bool = False
    interactive_metadata_policy: Literal["auto", "required", "omit"] = "auto"
    resolve_prefix_from_first_record: bool = False
    embed_fonts: bool = True
    # PNG pixels per inch (dpi / 96 per SVG pixel); None is the default, 300 (DEFAULT_PNG_DPI in
    # gbdraw/render/export_limits.py). Like ``overwrite``, it is the
    # caller's: a Session's request never stores it. A Session render sets it from ``--dpi``, else from the
    # PNG DPI a Web Session saved (``read_session_png_dpi`` in gbdraw/session.py).
    dpi: float | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.output_prefix, str):
            raise ValidationError("output_prefix must be a string.")
        raw_prefix = str(self.output_prefix)
        prefix = raw_prefix.strip()
        if (
            not prefix
            or Path(prefix).name != prefix
            or PureWindowsPath(prefix).name != prefix
            or prefix in {".", ".."}
            or _contains_ascii_control(raw_prefix)
            or is_windows_reserved_filename_component(prefix)
        ):
            raise ValidationError(
                "output_prefix must be a valid portable filename prefix "
                "without directories.",
                diagnostic={
                    "code": "INPUT_INVALID",
                    "field": "output_prefix",
                    "reason": "FILENAME" if prefix else "REQUIRED",
                },
            )
        if len(prefix.encode("utf-8", "surrogatepass")) > _OUTPUT_PREFIX_MAX_BYTES:
            raise ValidationError(
                f"output_prefix must be at most {_OUTPUT_PREFIX_MAX_BYTES} bytes in UTF-8.",
                diagnostic={
                    "code": "INPUT_INVALID",
                    "field": "output_prefix",
                    "reason": "FILENAME_LENGTH",
                },
            )
        object.__setattr__(self, "output_prefix", prefix)

        if self.output_directory is not None:
            if not isinstance(self.output_directory, (str, Path)):
                raise ValidationError("output_directory must be a path or None.")
            raw_directory = str(self.output_directory)
            directory = raw_directory.strip()
            if not directory:
                raise ValidationError("output_directory must not be empty.")
            if _contains_ascii_control(raw_directory):
                raise ValidationError(
                    "output_directory must not contain control characters."
                )
            object.__setattr__(self, "output_directory", Path(directory))

        normalized_formats = _normalized_formats(self.formats)
        object.__setattr__(self, "formats", normalized_formats)

        if not isinstance(self.overwrite, bool):
            raise ValidationError("overwrite must be a boolean.")
        if not isinstance(self.embed_fonts, bool):
            raise ValidationError(
                "embed_fonts must be a boolean.",
                diagnostic={"code": "INPUT_INVALID", "reason": "BOOLEAN"},
            )
        if not isinstance(self.resolve_prefix_from_first_record, bool):
            raise ValidationError(
                "resolve_prefix_from_first_record must be a boolean."
            )
        checked_png_dpi(self.dpi)
        _validate_interactive_metadata_policy(
            self.interactive_metadata_policy,
            normalized_formats,
        )


@dataclass(frozen=True)
class CircularBatchOutputPolicy:
    """Resolve one collision-free output name per displayed Circular record."""

    output_prefix: str | Path | None = None
    formats: Sequence[str] | str = ("svg",)
    overwrite: bool = False
    interactive_metadata_policy: Literal["auto", "required", "omit"] = "auto"
    embed_fonts: bool = True
    dpi: float | None = None

    def __post_init__(self) -> None:
        checked_png_dpi(self.dpi)
        if self.output_prefix is not None:
            if not isinstance(self.output_prefix, (str, Path)):
                raise ValidationError(
                    "Circular batch output_prefix must be a path or None."
                )
            raw_prefix = str(self.output_prefix)
            prefix = raw_prefix.strip()
            if (
                not prefix
                or prefix in {".", ".."}
                or _contains_ascii_control(raw_prefix)
            ):
                raise ValidationError(
                    "Circular batch output_prefix must identify a filename prefix."
                )
            path = Path(prefix)
            if not path.name:
                raise ValidationError(
                    "Circular batch output_prefix must identify a filename prefix."
                )
            object.__setattr__(self, "output_prefix", path)
        normalized_formats = _normalized_formats(self.formats)
        object.__setattr__(self, "formats", normalized_formats)
        if not isinstance(self.overwrite, bool):
            raise ValidationError("overwrite must be a boolean.")
        if not isinstance(self.embed_fonts, bool):
            raise ValidationError(
                "embed_fonts must be a boolean.",
                diagnostic={"code": "INPUT_INVALID", "reason": "BOOLEAN"},
            )
        _validate_interactive_metadata_policy(
            self.interactive_metadata_policy,
            normalized_formats,
        )


def require_records(records: tuple[object, ...]) -> None:
    """Refuse a diagram of no records (``NO_RECORDS``): the one owner of the rule. A request checks it first, and
    ``gbdraw.draw_circular``/``draw_linear`` before they read an option or a record display, which may need one value
    per record."""

    if not records:
        raise ValidationError(
            "A diagram request requires at least one record input.", diagnostic={"code": "NO_RECORDS"}
        )


def _request_records(records: Sequence[RecordInput]) -> tuple[RecordInput, ...]:
    try:
        normalized = tuple(records)
    except TypeError as exc:
        raise ValidationError("A diagram request requires a record input sequence.") from exc
    require_records(normalized)
    if not all(isinstance(record, RecordInput) for record in normalized):
        raise ValidationError("Diagram request records must be RecordInput values.")
    keys = [record.record_key for record in normalized if record.record_key is not None]
    if len(set(keys)) != len(keys):
        raise ValidationError("Diagram request record keys must be unique.")
    return normalized


def _circular_request_records(records: Sequence[RecordInput]) -> tuple[RecordInput, ...]:
    normalized = _request_records(records)
    windowed = next((record for record in normalized if len(record.windows) > 1), None)
    if windowed is not None:
        # Windows of one record share a Linear row (D-01); a Circular record is drawn whole or as one span.
        raise ValidationError(
            f"{windowed.refusal_name()} has several windows; a Circular diagram draws one window of a record at "
            "most, so several windows are Linear.",
            diagnostic={"code": "INPUT_INVALID"},
        )
    return normalized


def _validate_circular_placements(
    records: Sequence[RecordInput],
    *,
    layout: CircularMultiRecordOptions | None,
) -> None:
    if any(
        record.cardinality is RecordCardinality.ALL
        for record in records
    ) and any(
        record.presentation.grid_row is not None for record in records
    ):
        raise ValidationError(
            "RecordCardinality.ALL cannot use per-input grid placement; "
            "placement is resolved only after record expansion."
        )
    placements = [record.presentation for record in records]
    has_row = any(item.grid_row is not None for item in placements)
    has_column = any(item.grid_column is not None for item in placements)
    if not has_row:
        return
    if layout is None:
        raise ValidationError("Grid placement requires a circular multi-record request.")
    if any(item.grid_row is None for item in placements):
        raise ValidationError("If one circular record has grid_row, every record must have it.")
    if has_column and any(item.grid_column is None for item in placements):
        raise ValidationError("If one circular record has grid_column, every record must have it.")
    occupied = [
        (item.grid_row, item.grid_column)
        for item in placements
        if item.grid_column is not None
    ]
    if len(set(occupied)) != len(occupied):
        raise ValidationError("Circular record grid placements must be unique.")
    if layout.multi_record_positions:
        raise ValidationError(
            "Specify circular placement in RecordPresentation or layout, not both."
        )


def _validate_linear_placements(
    records: Sequence[RecordInput],
    *,
    layout: LinearMultiRecordOptions | None,
) -> None:
    placements = [record.presentation for record in records]
    # The cells a record takes before its records expand (``InputPlace``): one per window of a record with several
    # (D-08), else its own. A File card's column is the first of the consecutive columns its records take when they
    # expand (``numbered_places``, OV-3072).
    cells = [
        (place.row, column)
        for place in (InputPlace.of(record, 1) for record in records)
        for column in place.drawn_columns()
    ]
    has_row = any(item.grid_row is not None for item in placements)
    has_column = any(column is not None for _row, column in cells)
    if not has_row:
        return
    if layout is None:
        raise ValidationError("Grid placement requires a Linear layout.")
    if any(item.grid_row is None for item in placements):
        raise ValidationError("If one Linear record has grid_row, every record must have it.")
    if has_column and any(column is None for _row, column in cells):
        raise ValidationError("If one Linear record has grid_column, every record must have it.")
    occupied = [cell for cell in cells if cell[1] is not None]
    if len(set(occupied)) != len(occupied):
        raise ValidationError("Linear record grid placements must be unique.")
    if layout.multi_record_positions:
        raise ValidationError(
            "Specify Linear placement in RecordPresentation or layout, not both."
        )


def _resolve_circular_request_options(
    options: object,
    layout: object = None,
) -> CircularDiagramOptions:
    if not isinstance(options, CircularDiagramOptions):
        raise ValidationError(
            "Circular request options must be CircularDiagramOptions."
        )
    one_circle = isinstance(layout, CircularMultiRecordOptions) and layout.record_layout == "one_circle"
    return resolve_circular_diagram_options(options, one_circle=one_circle)


@dataclass(frozen=True)
class CircularDiagramRequest:
    """Possibly unresolved record inputs for one Circular diagram.

    ``grouping`` is normalized eagerly so the request states whether the one
    diagram is a regular single-record render or a grid.  A grid may contain
    one record; separate-diagram collections use :class:`CircularBatchRequest`.
    Request planning expands cardinality and returns an exact-one materialized
    projection suitable for canonical exact-one rendering.
    """

    records: Sequence[RecordInput]
    options: CircularDiagramOptions = field(default_factory=CircularDiagramOptions)
    layout: CircularMultiRecordOptions | None = None
    output: RenderOutputRequest = field(default_factory=RenderOutputRequest)
    grouping: Literal["single", "grid"] | None = None
    record_options: RecordCollectionOptions = field(
        default_factory=RecordCollectionOptions
    )
    # By source path, the name each file was given as (:func:`_request_file_names`).
    file_names: Mapping[str, str] | None = field(default=None, compare=False, repr=False)

    def __post_init__(self) -> None:
        _request_file_names(self, "CircularDiagramRequest.file_names")
        records = _circular_request_records(self.records)
        object.__setattr__(self, "records", records)
        object.__setattr__(
            self,
            "options",
            _resolve_circular_request_options(self.options, self.layout),
        )
        if self.layout is not None and not isinstance(
            self.layout, CircularMultiRecordOptions
        ):
            raise ValidationError("Circular request layout has an unsupported type.")
        grouping = self.grouping
        if grouping is None:
            grouping = (
                "grid"
                if self.layout is not None
                or len(records) > 1
                or any(
                    record.cardinality is RecordCardinality.ALL
                    for record in records
                )
                else "single"
            )
        if grouping not in {"single", "grid"}:
            raise ValidationError("Circular request grouping must be 'single' or 'grid'.")
        if grouping == "single" and len(records) != 1:
            raise ValidationError(
                "A single Circular request requires exactly one record."
            )
        if (
            grouping == "single"
            and records[0].cardinality is RecordCardinality.ALL
        ):
            raise ValidationError(
                "A single Circular request cannot use RecordCardinality.ALL."
            )
        if grouping == "single" and self.layout is not None:
            raise ValidationError(
                "A single Circular request cannot define a grid layout."
            )
        if grouping == "grid" and self.layout is None:
            object.__setattr__(self, "layout", CircularMultiRecordOptions())
        object.__setattr__(self, "grouping", grouping)
        if not isinstance(self.output, RenderOutputRequest):
            raise ValidationError("Circular request output has an unsupported type.")
        if not isinstance(self.record_options, RecordCollectionOptions):
            raise ValidationError(
                "Circular request record_options has an unsupported type."
            )
        _validate_circular_placements(records, layout=self.layout)


@dataclass(frozen=True)
class CircularBatchRequest:
    """Possibly unresolved inputs for separate one-record Circular diagrams."""

    records: Sequence[RecordInput]
    options: CircularDiagramOptions = field(default_factory=CircularDiagramOptions)
    outputs: Sequence[RenderOutputRequest] = ()
    output_policy: CircularBatchOutputPolicy | None = None
    record_options: RecordCollectionOptions = field(
        default_factory=RecordCollectionOptions
    )
    # By source path, the name each file was given as (:func:`_request_file_names`).
    file_names: Mapping[str, str] | None = field(default=None, compare=False, repr=False)

    def __post_init__(self) -> None:
        _request_file_names(self, "CircularBatchRequest.file_names")
        records = _circular_request_records(self.records)
        object.__setattr__(self, "records", records)
        object.__setattr__(
            self,
            "options",
            _resolve_circular_request_options(self.options),
        )
        if isinstance(self.outputs, (str, bytes)) or not isinstance(
            self.outputs,
            Sequence,
        ):
            raise ValidationError(
                "Circular batch outputs must be a sequence of RenderOutputRequest values."
            )
        outputs = tuple(self.outputs)
        if bool(outputs) == bool(self.output_policy):
            raise ValidationError(
                "Circular batch requires either explicit outputs or one output_policy."
            )
        if outputs and len(outputs) != len(records):
            raise ValidationError(
                "Circular batch requires one resolved output request per "
                "single-record input."
            )
        if not all(isinstance(output, RenderOutputRequest) for output in outputs):
            raise ValidationError(
                "Circular batch outputs must be RenderOutputRequest values."
            )
        resolved_targets = {
            (
                Path(output.output_directory or "."),
                output.output_prefix,
            )
            for output in outputs
        }
        if len(resolved_targets) != len(outputs):
            raise ValidationError(
                "Circular batch output prefixes must be unique within each directory."
            )
        if outputs and any(
            record.cardinality is RecordCardinality.ALL for record in records
        ):
            raise ValidationError(
                "Circular batch inputs using RecordCardinality.ALL require an "
                "output_policy so outputs can be resolved after expansion."
            )
        if self.output_policy is not None and not isinstance(
            self.output_policy,
            CircularBatchOutputPolicy,
        ):
            raise ValidationError(
                "Circular batch output_policy has an unsupported type."
            )
        if not isinstance(self.record_options, RecordCollectionOptions):
            raise ValidationError(
                "Circular batch record_options has an unsupported type."
            )
        if any(record.presentation.grid_row is not None for record in records):
            raise ValidationError(
                "Circular batch records cannot define grid placement."
            )
        object.__setattr__(self, "outputs", outputs)

    @property
    def grouping(self) -> Literal["batch"]:
        return "batch"


@dataclass(frozen=True)
class LinearDiagramRequest:
    """Possibly unresolved record inputs and options for a Linear render."""

    records: Sequence[RecordInput]
    options: LinearDiagramOptions = field(default_factory=LinearDiagramOptions)
    layout: LinearMultiRecordOptions | None = None
    similarity_alignment: (
        SimilarityAlignmentPlan | SimilarityAlignmentReference | None
    ) = None
    output: RenderOutputRequest = field(default_factory=RenderOutputRequest)
    record_options: RecordCollectionOptions = field(
        default_factory=RecordCollectionOptions
    )
    # By source path, the name each file was given as (:func:`_request_file_names`).
    file_names: Mapping[str, str] | None = field(default=None, compare=False, repr=False)
    _legacy_similarity_alignment: _LegacySimilarityAlignment | None = field(
        default=None,
        init=False,
        repr=False,
    )
    # The key each record input draws (``drawn_record_identities``), read when the request was built with record
    # translations or a Similarity alignment plan; empty otherwise. Only a planning of this request reads it again
    # (:func:`drawn_record_keys_held`).
    _drawn_record_keys: tuple[str | None, ...] = field(default=(), init=False, repr=False, compare=False)
    # What the split-key colour check read when the request was built (``_refuse_colour_rows_of_split_keys``); a
    # planning of this request answers its rows again when the planner's keys differ.
    _colour_row_keys: ColourRowKeys = field(default=(), init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        _request_file_names(self, "LinearDiagramRequest.file_names")
        records = _request_records(self.records)
        object.__setattr__(self, "records", records)
        if not isinstance(self.options, LinearDiagramOptions):
            raise ValidationError(
                "Linear request options must be LinearDiagramOptions."
            )
        object.__setattr__(
            self,
            "options",
            resolve_linear_diagram_options(self.options),
        )
        if self.layout is not None and not isinstance(self.layout, LinearMultiRecordOptions):
            raise ValidationError("Linear request layout has an unsupported type.")
        if self.similarity_alignment is not None and not isinstance(
            self.similarity_alignment,
            (SimilarityAlignmentPlan, SimilarityAlignmentReference),
        ):
            raise ValidationError(
                "Linear request similarity_alignment has an unsupported type."
            )
        if self.similarity_alignment is not None and self.options.anchor_feature is not None:
            # Both decide where records sit along their rows.
            raise ValidationError(
                "anchor_feature cannot be combined with a similarity alignment.",
                diagnostic={"code": "INPUT_INVALID"},
            )
        if (
            isinstance(self.similarity_alignment, SimilarityAlignmentReference)
            and (
                self.options.losat_search is None
                or self.options.losat_search.program != "losatp"
                or self.options.losat_search.losatp_mode != "similarity_groups"
            )
        ):
            raise SimilarityAlignmentReferenceError(
                self.similarity_alignment,
                "requires the Similarity groups analysis that resolves it "
                "(losat_search program 'losatp' with losatp_mode 'similarity_groups').",
            )
        if not isinstance(self.output, RenderOutputRequest):
            raise ValidationError("Linear request output has an unsupported type.")
        if not isinstance(self.record_options, RecordCollectionOptions):
            raise ValidationError(
                "Linear request record_options has an unsupported type."
            )
        if any(record.presentation.grid_row is not None for record in records) and self.layout is None:
            raise ValidationError(
                "Grid placement requires LinearMultiRecordOptions; without it, grid "
                "placement is supported only by circular multi-record requests."
            )
        _validate_linear_placements(records, layout=self.layout)
        object.__setattr__(self, "_colour_row_keys", _refuse_colour_rows_of_split_keys(records, self.options.colors))
        translations = (
            self.layout.record_translations if self.layout is not None else ()
        )
        plan = (
            self.similarity_alignment
            if isinstance(self.similarity_alignment, SimilarityAlignmentPlan)
            else None
        )
        if translations or plan is not None:
            # None keys are rejected just below.
            # The windows of one record share its key (D-50).
            drawn_keys = drawn_record_identities(records, linear=True)
            object.__setattr__(self, "_drawn_record_keys", drawn_keys)
            record_keys = cast("tuple[str, ...]", tuple(dict.fromkeys(drawn_keys)))
            if any(record_key is None for record_key in record_keys):
                raise ValidationError(
                    "Similarity alignment and record translations require stable record keys.",
                    diagnostic={"code": "INPUT_INVALID"},
                )
            # A collection region makes each record it selects a record of its own, and which it selects is known
            # once the records are read: a unit still a window of another record draws under the key its plan gives
            # it, and the plan's projected request, which has no collection regions, checks the coverage.
            planned_coverage = bool(self.record_options.regions) and any(
                key != record.record_key for key, record in zip(drawn_keys, records, strict=True)
            )
            expected = set(record_keys)
            actual = {translation.record_key for translation in translations}
            if translations and actual != expected and not planned_coverage:
                missing = sorted(expected - actual)
                unknown = sorted(actual - expected)
                if any(
                    key.startswith(f"{card}{EXPANDED_RECORD_KEY_SEPARATOR}")
                    for card in unknown
                    for key in record_keys
                ):
                    raise ValidationError(
                        "anchor_feature cannot align a File card that holds several records; "
                        "split the card so each record has its own position.",
                        diagnostic={
                            "code": "INPUT_INVALID",
                            "field": "anchor_feature",
                            "reason": "ANCHOR_RECORD_CARDS",
                        },
                    )
                raise ValidationError(
                    "Linear record translation coverage differs from the displayed "
                    f"records (missing={missing}, unknown={unknown}).",
                    diagnostic={"code": "INPUT_INVALID"},
                )
            if plan is not None:
                if not translations:
                    raise ValidationError(
                        "A similarity alignment plan requires one base translation per record."
                    )
                if not planned_coverage:
                    plan.validate_record_coverage(record_keys)


DiagramRequest: TypeAlias = (
    CircularDiagramRequest | CircularBatchRequest | LinearDiagramRequest
)


__all__ = [
    "CircularBatchRequest",
    "CircularBatchOutputPolicy",
    "CircularDiagramRequest",
    "DiagramRequest",
    "GenBankInputSource",
    "GffFastaInputSource",
    "FastaInputSource",
    "InMemoryRecordSource",
    "LinearDiagramRequest",
    "RecordCardinality",
    "RecordCollectionOptions",
    "RecordDisplayOptions",
    "RecordInput",
    "RecordInputSource",
    "RecordPresentation",
    "RenderOutputRequest",
]
