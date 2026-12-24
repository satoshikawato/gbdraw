"""Shared helpers for depth coverage track inputs and precomputation."""

from __future__ import annotations

import copy
import math
from collections.abc import Sequence as SequenceABC
from dataclasses import dataclass
from numbers import Integral, Real
from pathlib import Path
from typing import TYPE_CHECKING, Callable, Protocol, Sequence, TypeVar

from Bio.SeqRecord import SeqRecord
from pandas import DataFrame

from gbdraw.analysis.depth import (
    DEFAULT_DEPTH_AGGREGATION,
    DEPTH_RANGE_FIELDS,
    DepthAggregation,
    DepthCoverage,
    DepthFileFormat,
    check_depth_range,
    depth_coverage,
    depth_df,
    depth_tables_converted_once,
    parse_depth_tsv,
    read_cached_depth_coverage,
    record_depth_reference,
)
from gbdraw.configurators import DepthConfigurator
from gbdraw.core.numeric import ascii_float
from gbdraw.core.record_metadata import input_record_ids
from gbdraw.exceptions import GbdrawError, ValidationError
from gbdraw.io.colors import browser_color_spelling, check_user_color
from gbdraw.layout.record_coordinates import RecordDisplayTransform
from gbdraw.layout.record_transform import bind_record_transforms
from gbdraw.layout.series_style import (
    DEFAULT_SERIES_BASELINE,
    DEFAULT_SERIES_STYLE,
    DEPTH_UNIT,
    SeriesBaseline,
    SeriesBound,
    SeriesStyle,
)
from gbdraw.legend.sources import DepthLegendSource, LegendSlotSource
from gbdraw.render_stages import render_stage
from gbdraw.tracks.parsing import depth_slot_track_index, slot_legend_label

if TYPE_CHECKING:
    from gbdraw.api.options import DepthTrackInput
    from gbdraw.legend.table import LegendTable


def series_bound(bound: SeriesBound, global_bound: float | None) -> float | None:
    """A series' bound as its drawing config holds it: its own number, None for ``auto``, else the global one."""

    if bound is None:
        return global_bound
    return None if bound == "auto" else float(bound)


def series_range_fields(min_value: SeriesBound, max_value: SeriesBound) -> tuple[str, str]:
    """The fields a series' range bounds come from: its own ``min_value``/``max_value`` when it sets a number,
    else the global ``min_depth``/``max_depth`` (``check_depth_range`` names them in a refusal)."""

    return (
        "min_value" if isinstance(min_value, (int, float)) else DEPTH_RANGE_FIELDS[0],
        "max_value" if isinstance(max_value, (int, float)) else DEPTH_RANGE_FIELDS[1],
    )


@dataclass(frozen=True)
class DepthTrackStyle:
    """The fields of a depth track spec its drawing config reads (not its id, label or source). The fields after
    the ticks default to how every depth track drew before they existed."""

    fill_color: str | None
    large_tick_interval: float | None
    small_tick_interval: float | None
    tick_font_size: float | None
    series_style: SeriesStyle = DEFAULT_SERIES_STYLE
    negative_color: str | None = None
    baseline: SeriesBaseline = DEFAULT_SERIES_BASELINE
    min_value: SeriesBound = None
    max_value: SeriesBound = None
    unit: str = DEPTH_UNIT


@dataclass(frozen=True)
class DepthTrackSpec:
    """One depth source for one displayed record and logical track.

    ``table`` is a parsed file (its reader takes the file format), or an API table that ``depth_df`` converts. ``agg`` is the
    value of a window; ``style``, ``negative_color``, ``baseline``, the value range ``min_value``/``max_value``
    (``SeriesBound``) and ``unit`` (the text after each axis number, empty for none) say how the series draws.
    Every default draws as before these fields existed.
    """

    id: str
    label: str
    table: DepthCoverage | DataFrame
    track_index: int = 0
    fill_color: str | None = None
    height: float | None = None
    large_tick_interval: float | None = None
    small_tick_interval: float | None = None
    tick_font_size: float | None = None
    agg: DepthAggregation = DEFAULT_DEPTH_AGGREGATION
    style: SeriesStyle = DEFAULT_SERIES_STYLE
    negative_color: str | None = None
    baseline: SeriesBaseline = DEFAULT_SERIES_BASELINE
    min_value: SeriesBound = None
    max_value: SeriesBound = None
    unit: str = DEPTH_UNIT

    @property
    def drawing_style(self) -> DepthTrackStyle:
        return DepthTrackStyle(
            fill_color=self.fill_color,
            large_tick_interval=self.large_tick_interval,
            small_tick_interval=self.small_tick_interval,
            tick_font_size=self.tick_font_size,
            series_style=self.style,
            negative_color=self.negative_color,
            baseline=self.baseline,
            min_value=self.min_value,
            max_value=self.max_value,
            unit=self.unit,
        )


@dataclass(frozen=True)
class DepthTrackData:
    """One precomputed depth dataframe and its effective drawing config."""

    id: str
    label: str
    df: DataFrame
    config: DepthConfigurator
    track_index: int = 0
    height: float | None = None


DepthDfBuilder = Callable[..., DataFrame]
DepthTrack = TypeVar("DepthTrack", DepthTrackSpec, DepthTrackData, DepthLegendSource)


def _has_any(values: Sequence[object | None]) -> bool:
    return any(value is not None for value in values)


def _is_nested_row(value: object) -> bool:
    return isinstance(value, SequenceABC) and not isinstance(value, (str, bytes, bytearray))


def _expand_track_metadata(
    values: Sequence[object] | None,
    *,
    track_count: int,
    field_name: str,
) -> list[str | None]:
    if values is None:
        return [None] * track_count
    items = [str(value).strip() or None for value in values]
    if len(items) == 1:
        return items * track_count
    if len(items) != track_count:
        raise ValidationError(
            f"{field_name} count must be one or equal to the number of depth tracks ({track_count})."
        )
    return items


# The words that leave a per-series number unset (automatic).
DEPTH_TRACK_UNSET_WORDS = frozenset({"", "auto", "none", "null", "-"})
# Each per-series number option and the DepthTrackInput field it fills, which a refusal names.
_DEPTH_TRACK_NUMBER_FIELDS = {
    "depth_track_heights": "height",
    "depth_track_large_tick_intervals": "large_tick_interval",
    "depth_track_small_tick_intervals": "small_tick_interval",
    "depth_track_tick_font_sizes": "tick_font_size",
}


def depth_track_number(value: object | None, *, field_name: str) -> float | None:
    """One per-series number of the option ``field_name`` (a height, tick interval or tick font size), given as text
    or a number: None when unset (None or one of ``DEPTH_TRACK_UNSET_WORDS``), else a finite number > 0.

    The one reader of this rule for the option lists, the request encoder, the CLI's groups and the beginner API; a
    refusal is INPUT_INVALID / POSITIVE_OR_AUTO for the DepthTrackInput field, as DepthTrackInput's own refusal.
    """

    if value is None or (isinstance(value, str) and value.strip().lower() in DEPTH_TRACK_UNSET_WORDS):
        return None
    numeric = math.nan
    if isinstance(value, (str, Real)) and not isinstance(value, bool):
        try:
            numeric = ascii_float(value)
        except (ValueError, OverflowError):
            numeric = math.nan
    if not math.isfinite(numeric) or numeric <= 0:
        raise ValidationError(
            f"{field_name} values must be finite numbers > 0 or auto.",
            diagnostic={
                "code": "INPUT_INVALID",
                "field": _DEPTH_TRACK_NUMBER_FIELDS[field_name],
                "reason": "POSITIVE_OR_AUTO",
            },
        )
    return numeric


def _expand_track_float_metadata(
    values: Sequence[float | str | None] | None,
    *,
    track_count: int,
    field_name: str,
) -> list[float | None]:
    if values is None:
        return [None] * track_count
    items = [depth_track_number(value, field_name=field_name) for value in values]
    if len(items) == 1:
        return items * track_count
    if len(items) != track_count:
        raise ValidationError(
            f"{field_name} count must be one or equal to the number of depth tracks ({track_count})."
        )
    return items


def _default_depth_track_ids(track_count: int) -> list[str]:
    if track_count <= 0:
        return []
    if track_count == 1:
        return ["depth"]
    return [f"depth_{index + 1}" for index in range(track_count)]


def _default_depth_track_labels(track_count: int) -> list[str | None]:
    if track_count <= 0:
        return []
    if track_count == 1:
        return ["Depth"]
    return [f"Depth {index + 1}" for index in range(track_count)]


def _read_depth_table(path: str, file_format: DepthFileFormat = "auto") -> DepthCoverage:
    """Read one depth file in ``file_format``; in a Worker transaction, give its coverage its resource identity.

    There the decoded-resource layer owns the coverage, one per resource;
    elsewhere (CLI, Python API) the process cache does. Either way every record
    and render shares it read-only.
    """

    # Deferred: gbdraw.api imports this module.
    from gbdraw.api.prepared import get_or_build_decoded_resource, prepared_resource_identity

    if prepared_resource_identity(path) is None:
        return read_cached_depth_coverage(path, file_format)
    coverage: DepthCoverage = get_or_build_decoded_resource(
        path, ("depth-coverage-v1", file_format), lambda: parse_depth_tsv(path, file_format)
    )
    return coverage


def _name_series(exc: GbdrawError, series_index: int) -> None:
    """Let a failure of one logical series name the series, not its file."""

    if exc.diagnostic is not None:
        exc.diagnostic = {**exc.diagnostic, "seriesIndex": series_index}


@dataclass(frozen=True)
class DepthRowsAbsent:
    """A drawn record whose Depth source holds no rows of it: the track draws nothing for it (the null cell).

    ``source_name`` is the name the file was given as, or empty for a table handed in by the Python API.
    """

    record_index: int
    track_index: int
    source_name: str


@dataclass(frozen=True)
class DepthTrackCells:
    """The record-major specs of the Depth tracks, the records whose sources hold no rows of them, and how many Depth
    tracks the input has (``track_count``: its Depth inputs, whichever records hold rows of them). Every Circular track
    stack of the run counts its Depth tracks by ``track_count``, so a track keeps its slot and its number in every
    figure, and a record without rows of it leaves that slot empty."""

    specs: list[list[DepthTrackSpec]]
    rows_absent: tuple[DepthRowsAbsent, ...]
    track_count: int


@dataclass(frozen=True)
class ResolvedDepthTracks:
    """The cells a builder read once (``freeze_depth_tracks``): the record-major specs, frozen, and the input's Depth
    track count (``DepthTrackCells.track_count``)."""

    rows: tuple[tuple[DepthTrackSpec, ...], ...]
    track_count: int


def _tracks_from_logical_inputs(
    inputs: Sequence[DepthTrackInput],
    *,
    records: Sequence[SeqRecord],
    input_ids: Sequence[str],
) -> DepthTrackCells:
    """Expand canonical logical tracks into sparse record-major specs.

    A record whose source holds no rows of it (``record_depth_reference`` over ``input_ids``) has no cell, as
    a record the track gives no source: the null cell of the record-major matrix, which draws no Depth track. It is
    named in ``rows_absent``, so the run can say why.
    """

    from gbdraw.api.options import DepthTrackInput

    record_count = len(records)
    track_count = len(inputs)
    record_tracks: list[list[DepthTrackSpec]] = [[] for _ in range(record_count)]
    rows_absent: list[DepthRowsAbsent] = []
    # A file read in two formats is two series.
    loaded_files: dict[tuple[str, DepthFileFormat], DepthCoverage] = {}
    track_ids = _default_depth_track_ids(track_count)
    default_labels = _default_depth_track_labels(track_count)

    for track_index, track in enumerate(inputs):
        if not isinstance(track, DepthTrackInput):
            raise ValidationError(
                f"depth_tracks[{track_index}] must be a DepthTrackInput."
            )
        source = track.source
        if isinstance(source, SequenceABC) and not isinstance(
            source,
            (str, bytes, bytearray),
        ) and not isinstance(source, DataFrame):
            source_values = list(source)
            if len(source_values) != record_count:
                raise ValidationError(
                    f"depth_tracks[{track_index}].source must contain one source "
                    f"per displayed record ({record_count}); got {len(source_values)}."
                )
        else:
            source_values = [source for _ in range(record_count)]

        if not any(value is not None for value in source_values):
            raise ValidationError(f"Depth track {track_index + 1} is empty.")

        for record_index, source_value in enumerate(source_values):
            if source_value is None:
                continue
            # The spec keeps an API table as given; ``depth_coverage`` converts it once per run
            # (``depth_tables_converted_once``), for its references here and for ``depth_df`` later.
            table: DepthCoverage | DataFrame
            coverage: DepthCoverage
            try:
                if isinstance(source_value, DataFrame):
                    table, coverage = source_value, depth_coverage(source_value)
                elif isinstance(source_value, (str, Path)):
                    file_key = (str(source_value), track.read_format)
                    if file_key not in loaded_files:
                        loaded_files[file_key] = _read_depth_table(file_key[0], file_key[1])
                    table = coverage = loaded_files[file_key]
                else:
                    raise ValidationError(
                        f"depth_tracks[{track_index}].source[{record_index}] must be "
                        "a path, DataFrame, or None."
                    )
                record = records[record_index]
                if len(record.seq) > 0 and record_depth_reference(str(record.id), coverage, input_ids) is None:
                    source_name = "" if isinstance(source_value, DataFrame) else track.file_name(source_value)
                    rows_absent.append(DepthRowsAbsent(record_index, track_index, Path(source_name).name))
                    continue
            except GbdrawError as exc:
                _name_series(exc, track_index)
                raise
            record_tracks[record_index].append(
                DepthTrackSpec(
                    id=track_ids[track_index],
                    label=str(track.label or default_labels[track_index]),
                    table=table,
                    track_index=track_index,
                    fill_color=track.color,
                    height=track.height,
                    large_tick_interval=track.large_tick_interval,
                    small_tick_interval=track.small_tick_interval,
                    tick_font_size=track.tick_font_size,
                    agg=track.agg,
                    style=track.style,
                    negative_color=track.negative_color,
                    baseline=track.baseline,
                    min_value=track.min_value,
                    max_value=track.max_value,
                    unit=track.unit,
                )
            )

    return DepthTrackCells(record_tracks, tuple(rows_absent), track_count)


class DepthInputs(Protocol):
    """The depth inputs of a request's options or of an assembly: ``depth_tracks``, or the compatibility inputs it
    replaces (``DEPTH_COMPATIBILITY_FIELDS`` but the Linear ``depth_track_heights``, which the caller passes)."""

    @property
    def depth_tracks(self) -> Sequence[DepthTrackInput] | None: ...
    @property
    def depth_table(self) -> DataFrame | None: ...
    @property
    def depth_file(self) -> str | None: ...
    @property
    def depth_tables(self) -> Sequence[DataFrame] | None: ...
    @property
    def depth_files(self) -> Sequence[str] | None: ...
    @property
    def depth_track_tables(self) -> Sequence[Sequence[DataFrame | None]] | None: ...
    @property
    def depth_track_files(self) -> Sequence[Sequence[str | None]] | None: ...
    @property
    def depth_track_labels(self) -> Sequence[str] | None: ...
    @property
    def depth_track_colors(self) -> Sequence[str] | None: ...
    @property
    def depth_track_large_tick_intervals(self) -> Sequence[float | str | None] | None: ...
    @property
    def depth_track_small_tick_intervals(self) -> Sequence[float | str | None] | None: ...
    @property
    def depth_track_tick_font_sizes(self) -> Sequence[float | str | None] | None: ...


def depth_track_inputs(
    given: DepthInputs,
    *,
    record_count: int,
    heights: Sequence[float | str | None] | None = None,
) -> tuple[DepthTrackInput, ...] | None:
    """The logical tracks ``given`` draws: its ``depth_tracks``, else its compatibility inputs as ``DepthTrackInput``
    values, else None (no depth input). ``heights`` is the Linear ``depth_track_heights``.

    The one projection of the compatibility inputs: the renderer reads the tracks it returns and the request writer
    writes them, so each file is read in one format (``DepthTrackInput.read_format``, which reads a file named
    ``.bed`` as BED) whether the request is drawn directly or from its saved Session (review r7a N-2).
    """

    singular_plural_present = _has_any((given.depth_table, given.depth_file, given.depth_tables, given.depth_files))
    matrix_present = _has_any(
        (
            given.depth_track_tables,
            given.depth_track_files,
            given.depth_track_labels,
            given.depth_track_colors,
            heights,
            given.depth_track_large_tick_intervals,
            given.depth_track_small_tick_intervals,
            given.depth_track_tick_font_sizes,
        )
    )
    if given.depth_tracks is not None:
        if singular_plural_present or matrix_present:
            raise ValidationError("depth_tracks cannot be combined with compatibility depth inputs.")
        return tuple(given.depth_tracks)
    if singular_plural_present and matrix_present:
        raise ValidationError(
            "Singular/plural depth inputs cannot be combined with depth_track_* compatibility inputs."
        )
    if singular_plural_present:
        return (_singular_plural_track(given, record_count=record_count),)
    if matrix_present:
        return _matrix_tracks(given, record_count=record_count, heights=heights)
    return None


def _singular_plural_track(given: DepthInputs, *, record_count: int) -> DepthTrackInput:
    """The one track of ``depth_table``/``depth_file``, or of ``depth_tables``/``depth_files`` (one shared source or
    one per record)."""

    from gbdraw.api.options import DepthTrackInput

    if given.depth_table is not None and given.depth_file is not None:
        raise ValidationError("Pass either depth_table or depth_file, not both.")
    singular = given.depth_table if given.depth_table is not None else given.depth_file
    plural = given.depth_tables if given.depth_tables is not None else given.depth_files
    if singular is not None and plural is not None:
        raise ValidationError("Use depth_table/depth_file or depth_tables/depth_files, not both.")
    if given.depth_tables is not None and given.depth_files is not None:
        raise ValidationError("Pass either depth_tables or depth_files, not both.")
    if singular is not None:
        return DepthTrackInput(source=singular)
    sources = tuple(plural or ())
    _check_record_rows(
        sources,
        field_name="depth_tables" if given.depth_tables is not None else "depth_files",
        record_count=record_count,
    )
    return DepthTrackInput(source=sources[0] if len(sources) == 1 else sources)


def _check_record_rows(rows: Sequence[object], *, field_name: str, record_count: int) -> None:
    """Refuse the rows of the record-major ``field_name`` unless there is one shared row or one row per record, an
    empty input as empty; each message names the field the caller gave."""

    if not rows:
        raise ValidationError(f"{field_name} must include at least one logical depth track.")
    if len(rows) not in {1, record_count}:
        raise ValidationError(
            f"{field_name} must contain one record row or one row per record ({record_count}); got {len(rows)}."
        )


def _matrix_tracks(
    given: DepthInputs,
    *,
    record_count: int,
    heights: Sequence[float | str | None] | None,
) -> tuple[DepthTrackInput, ...]:
    """One track per column of the record-major ``depth_track_tables`` or ``depth_track_files`` (one shared row or
    one row per record), with the ``depth_track_*`` metadata of its column."""

    from gbdraw.api.options import DepthTrackInput

    if given.depth_track_tables is not None and given.depth_track_files is not None:
        raise ValidationError("Pass either depth_track_tables or depth_track_files, not both.")
    field_name = "depth_track_tables" if given.depth_track_tables is not None else "depth_track_files"
    raw_rows = given.depth_track_tables if given.depth_track_tables is not None else given.depth_track_files
    if raw_rows is None:
        raise ValidationError("depth_track metadata requires depth_track_tables or depth_track_files.")
    if not all(_is_nested_row(row) for row in raw_rows):
        raise ValidationError(f"{field_name} must be a record-major nested sequence.")
    rows = [tuple(row) for row in raw_rows]
    _check_record_rows(rows, field_name=field_name, record_count=record_count)
    track_count = max((len(row) for row in rows), default=0)
    if track_count <= 0:
        raise ValidationError(f"{field_name} must include at least one logical depth track.")
    labels = _expand_track_metadata(given.depth_track_labels, track_count=track_count, field_name="depth_track_labels")
    colors = _expand_track_metadata(given.depth_track_colors, track_count=track_count, field_name="depth_track_colors")
    numbers = {
        name: _expand_track_float_metadata(values, track_count=track_count, field_name=option)
        for name, option, values in (
            ("height", "depth_track_heights", heights),
            ("large_tick_interval", "depth_track_large_tick_intervals", given.depth_track_large_tick_intervals),
            ("small_tick_interval", "depth_track_small_tick_intervals", given.depth_track_small_tick_intervals),
            ("tick_font_size", "depth_track_tick_font_sizes", given.depth_track_tick_font_sizes),
        )
    }
    tracks: list[DepthTrackInput] = []
    for track_index in range(track_count):
        per_record = tuple(row[track_index] if track_index < len(row) else None for row in rows)
        if all(value is None for value in per_record):
            raise ValidationError(f"Depth track {track_index + 1} is empty.")
        tracks.append(
            DepthTrackInput(
                source=per_record[0] if len(rows) == 1 else per_record,
                label=labels[track_index],
                color=colors[track_index],
                height=numbers["height"][track_index],
                large_tick_interval=numbers["large_tick_interval"][track_index],
                small_tick_interval=numbers["small_tick_interval"][track_index],
                tick_font_size=numbers["tick_font_size"][track_index],
            )
        )
    return tuple(tracks)


def depth_track_cells(
    records: Sequence[SeqRecord],
    given: DepthInputs,
    *,
    depth_track_heights: Sequence[float | str | None] | None = None,
) -> DepthTrackCells | None:
    """The cells of the tracks ``given`` draws (``depth_track_inputs``): their record-major specs and the records their
    sources hold no rows of; None when it has no depth input.

    The records of their input files, drawn or not (``input_record_ids``: the origin the request planner keeps on each
    record; a record without one is its own input), decide which records a shared file has no rows for
    (``record_depth_reference``), whichever records are drawn.
    """

    if not records:
        raise ValidationError("records is empty")
    tracks = depth_track_inputs(given, record_count=len(records), heights=depth_track_heights)
    if tracks is None:
        return None
    if not tracks:
        raise ValidationError("depth_tracks must include at least one logical depth track.")
    with depth_tables_converted_once():
        return _tracks_from_logical_inputs(
            tracks,
            records=records,
            input_ids=input_record_ids(records),
        )


def freeze_depth_tracks(cells: DepthTrackCells | None) -> ResolvedDepthTracks | None:
    """The record-major specs of ``cells`` (``depth_track_cells``), frozen for assembly inputs
    (``_resolved_depth_tracks``), with the input's Depth track count.

    A builder that assembles a figure more than once reads each depth file
    once; on the Web its staged files are gone after the first assembly.
    """

    if cells is None:
        return None
    return ResolvedDepthTracks(tuple(tuple(row) for row in cells.specs), cells.track_count)


def thaw_depth_tracks(resolved: ResolvedDepthTracks | None) -> list[list[DepthTrackSpec]] | None:
    """The builder's resolved specs as an assembly reads them; None when it resolved none.

    An assembly reads the cells its builder resolved, else ``freeze_depth_tracks(depth_track_cells(...))``: a
    resolved value holds a row per record, so it is never empty.
    """

    return None if resolved is None else [list(row) for row in resolved.rows]


def index_depth_track_row(
    row: Sequence[DepthTrack],
    *,
    record_index: int | None = None,
) -> dict[int, DepthTrack]:
    """Index one sparse record row by logical depth track index."""

    indexed: dict[int, DepthTrack] = {}
    record_context = "" if record_index is None else f" for record {record_index}"
    for track in row:
        raw_index = track.track_index
        if isinstance(raw_index, bool) or not isinstance(raw_index, Integral):
            raise ValidationError(
                f"Depth track{record_context} has non-integer track_index={raw_index!r}."
            )
        track_index = int(raw_index)
        if track_index < 0:
            raise ValidationError(
                f"Depth track{record_context} has negative track_index={track_index}."
            )
        if track_index in indexed:
            raise ValidationError(
                f"Depth track row{record_context} contains duplicate track_index={track_index}."
            )
        indexed[track_index] = track
    return indexed


def _logical_depth_track_count(
    record_depth_tracks: Sequence[Sequence[DepthTrack]] | None,
) -> int:
    indices = depth_track_indices(record_depth_tracks)
    return (indices[-1] + 1) if indices else 0


def depth_track_indices(
    record_depth_tracks: Sequence[Sequence[DepthTrack]] | None,
) -> tuple[int, ...]:
    """Return all present logical depth track indices in ascending order."""

    indices: set[int] = set()
    for record_index, row in enumerate(record_depth_tracks or ()):
        indexed = index_depth_track_row(row, record_index=record_index)
        indices.update(indexed)
    return tuple(sorted(indices))


def depth_track_count(record_depth_tracks: Sequence[Sequence[DepthTrackSpec]] | None) -> int:
    return _logical_depth_track_count(record_depth_tracks)


def depth_track_heights(
    record_depth_tracks: Sequence[Sequence[DepthTrackSpec]] | None,
) -> list[float | None]:
    heights: list[float | None] = [None for _ in range(depth_track_count(record_depth_tracks))]
    for record_index, row in enumerate(record_depth_tracks or ()):
        for track_index, spec in index_depth_track_row(row, record_index=record_index).items():
            if heights[track_index] is not None:
                continue
            if spec.height is not None:
                heights[track_index] = float(spec.height)
    return heights


def depth_track_data_count(record_depth_tracks: Sequence[Sequence[DepthTrackData]] | None) -> int:
    return _logical_depth_track_count(record_depth_tracks)


def representative_depth_tracks(
    record_depth_tracks: Sequence[Sequence[DepthTrackData]] | None,
) -> list[DepthTrackData]:
    """Return the first present data item for every logical depth track."""

    representatives: dict[int, DepthTrackData] = {}
    for record_index, row in enumerate(record_depth_tracks or ()):
        for track_index, track in index_depth_track_row(row, record_index=record_index).items():
            representatives.setdefault(track_index, track)
    return [representatives[index] for index in sorted(representatives)]


def _checked_series_color(color: str, field: str) -> str:
    # Every depth track color (CLI, options, Session, slot) is checked here; one only CairoSVG reads as written
    # gets a spelling a browser draws too.
    check_user_color(
        color,
        where="for a depth track",
        diagnostic={"code": "INPUT_INVALID", "field": field, "reason": "COLOR"},
    )
    return browser_color_spelling(str(color))


def clone_depth_config(
    base_config: DepthConfigurator,
    *,
    fill_color: str | None = None,
    window: int | None = None,
    step: int | None = None,
    large_tick_interval: float | None = None,
    small_tick_interval: float | None = None,
    tick_font_size: float | None = None,
) -> DepthConfigurator:
    config = copy.copy(base_config)
    if fill_color:
        config.fill_color = _checked_series_color(fill_color, "color")
    if window is not None:
        config.window = int(window)
    if step is not None:
        config.step = int(step)
    if large_tick_interval is not None:
        config.large_tick_interval = float(large_tick_interval)
    if small_tick_interval is not None:
        config.small_tick_interval = float(small_tick_interval)
    if tick_font_size is not None:
        config.tick_font_size = float(tick_font_size)
    return config


def depth_track_config(
    style: DepthTrackStyle,
    base_config: DepthConfigurator,
    window: int,
    step: int,
    shared_bounds: SharedBounds | None,
) -> DepthConfigurator:
    """Build one track's drawing config (render stage ``depth_track_config``).

    It reads the track's style, not its label, so a label change keeps the
    config and the depth content drawn with it (OV-1229): its colour, ticks,
    value range (``series_bound``), series style, negative colour, baseline and axis unit.
    ``shared_bounds`` are the auto bounds over every record's frame of this
    logical track when the axis is shared (``_shared_bounds``); the config is
    complete when it is returned, so nothing writes into it afterwards (M5).
    """

    config = clone_depth_config(
        base_config,
        fill_color=style.fill_color,
        window=window,
        step=step,
        large_tick_interval=style.large_tick_interval,
        small_tick_interval=style.small_tick_interval,
        tick_font_size=style.tick_font_size,
    )
    config.min_depth = series_bound(style.min_value, base_config.min_depth)
    config.max_depth = series_bound(style.max_value, base_config.max_depth)
    config.series_style = style.series_style
    config.negative_color = (
        None if style.negative_color is None else _checked_series_color(style.negative_color, "negativeColor")
    )
    config.baseline = style.baseline
    config.unit = style.unit
    if shared_bounds is not None:
        shared_min, shared_max = shared_bounds
        if config.min_depth is None and shared_min is not None:
            config.min_depth = shared_min
        if config.max_depth is None:
            config.max_depth = shared_max
    return config


SharedBounds = tuple[float | None, float]


def _shared_bounds(frames: Sequence[Sequence[tuple[DepthTrackSpec, DataFrame]]]) -> dict[int, SharedBounds]:
    """The auto bounds of each logical track over every record's frame: its largest value (0 when none is above
    0), and its smallest value when one is below 0 (else None: the axis starts at 0 as before)."""

    smallest: dict[int, float] = {}
    largest: dict[int, float] = {}
    for row in frames:
        for spec, frame in row:
            if frame.empty or "depth" not in frame.columns:
                continue
            index = spec.track_index
            smallest[index] = min(smallest.get(index, 0.0), float(frame["depth"].min()))
            largest[index] = max(largest.get(index, 0.0), float(frame["depth"].max()))
    return {index: (smallest[index] if smallest[index] < 0 else None, largest[index]) for index in largest}


def _series_frame(
    depth_df_builder: DepthDfBuilder,
    record: SeqRecord,
    spec: DepthTrackSpec,
    window: int,
    step: int,
    *,
    circular: bool,
    base_config: DepthConfigurator,
) -> DataFrame:
    """One series' binned frame of one record (render stage ``depth_frame``); a failure names the series."""

    min_depth = series_bound(spec.min_value, base_config.min_depth)
    max_depth = series_bound(spec.max_value, base_config.max_depth)
    try:
        # The range's refusal names the series' own bound when one of them is (the CLI's names: validate_depth_axis_args).
        check_depth_range(min_depth, max_depth, log_scale=base_config.normalize, fields=series_range_fields(spec.min_value, spec.max_value))
        frame: DataFrame = render_stage(
            "depth_frame",
            depth_df_builder,
            record,
            spec.table,
            window,
            step,
            circular=circular,
            min_depth=min_depth,
            max_depth=max_depth,
            agg=spec.agg,
            log_scale=base_config.normalize,
        )
    except GbdrawError as exc:
        _name_series(exc, spec.track_index)
        raise
    return frame


def build_depth_track_dataframes(
    records: Sequence[SeqRecord],
    record_depth_tracks: Sequence[Sequence[DepthTrackSpec]] | None,
    record_transforms: Sequence[RecordDisplayTransform] | None,
    *,
    base_config: DepthConfigurator | None,
    depth_df_builder: DepthDfBuilder = depth_df,
    window_steps: Sequence[tuple[int, int]] | None = None,
) -> list[list[DepthTrackData]]:
    """Build depth dataframes once for each record/track pair.

    Two render stages per record and track: ``depth_frame`` (the binned
    dataframe: the series' window value ``agg``, clipped to its value range)
    and ``depth_track_config`` (its drawing config, taking the shared axis
    bounds as an argument). A record's windows wrap round its ends when it is
    drawn as circular (its transform, ``record_transforms``). A log-scaled
    track refuses a series with a negative value, naming the series.
    """

    if base_config is None or not record_depth_tracks:
        return [[] for _ in records]
    if len(record_depth_tracks) != len(records):
        raise ValidationError(
            f"Expected depth tracks for {len(records)} record(s); got {len(record_depth_tracks)}."
        )

    record_window_steps: list[tuple[int, int]] = []
    frames: list[list[tuple[DepthTrackSpec, DataFrame]]] = []
    transforms = bind_record_transforms(records, record_transforms)
    for record_index, (record, track_specs) in enumerate(zip(records, record_depth_tracks)):
        index_depth_track_row(track_specs, record_index=record_index)
        if window_steps is not None and record_index < len(window_steps):
            window, step = window_steps[record_index]
        else:
            window, step = int(base_config.window), int(base_config.step)
        record_window_steps.append((int(window), int(step)))
        frames.append(
            [
                (
                    spec,
                    _series_frame(
                        depth_df_builder,
                        record,
                        spec,
                        int(window),
                        int(step),
                        circular=transforms[record_index].is_circular,
                        base_config=base_config,
                    ),
                )
                for spec in track_specs
            ]
        )

    shared_bounds = _shared_bounds(frames) if base_config.share_axis else {}
    return [
        [
            DepthTrackData(
                id=spec.id,
                label=spec.label,
                df=frame,
                config=render_stage(
                    "depth_track_config",
                    depth_track_config,
                    spec.drawing_style,
                    base_config,
                    window,
                    step,
                    shared_bounds.get(spec.track_index),
                ),
                track_index=spec.track_index,
                height=spec.height,
            )
            for spec, frame in row
        ]
        for row, (window, step) in zip(frames, record_window_steps)
    ]


def depth_track_legend_name(track: DepthLegendSource, track_count: int) -> str:
    """The Legend row name of a Depth series without a slot ``legend_label``: its label, else ``Depth`` (one
    series) or ``Depth N``."""

    return str(track.label or ("Depth" if track_count == 1 else f"Depth {int(track.track_index) + 1}"))


def sync_depth_track_legend_entries(
    out: LegendTable,
    depth_tracks: Sequence[DepthLegendSource] | None,
    *,
    slots: Sequence[LegendSlotSource],
) -> LegendTable:
    """Replace the singleton Depth legend with logical-track-aware entries.

    ``slots`` is authoritative: only enabled Depth slots are represented, in
    slot order, and their legend label overrides are honored.
    """

    if not depth_tracks:
        return out
    out.discard_default_track("Depth")
    track_count = _logical_depth_track_count([depth_tracks])
    tracks_by_index = index_depth_track_row(depth_tracks)
    for slot in slots:
        if slot.renderer != "depth":
            continue
        track = tracks_by_index.get(depth_slot_track_index(slot.id, slot.params))
        if track is None:
            continue
        out.add_numeric_source(slot_legend_label(slot, depth_track_legend_name(track, track_count)), track.paint)
    return out


__all__ = [
    "DepthInputs",
    "DepthTrackData",
    "DepthTrackSpec",
    "SeriesBound",
    "DepthTrackStyle",
    "DepthRowsAbsent",
    "DepthTrackCells",
    "ResolvedDepthTracks",
    "build_depth_track_dataframes",
    "clone_depth_config",
    "depth_track_config",
    "depth_track_cells",
    "depth_track_count",
    "depth_track_data_count",
    "depth_track_heights",
    "depth_track_inputs",
    "depth_track_legend_name",
    "depth_track_indices",
    "freeze_depth_tracks",
    "index_depth_track_row",
    "representative_depth_tracks",
    "series_bound",
    "sync_depth_track_legend_entries",
    "thaw_depth_tracks",
]
