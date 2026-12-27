"""Mode-specific typed option bundles used by public requests and builders."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
import math
from numbers import Integral, Real
from pathlib import Path
from types import MappingProxyType
from typing import Annotated, Any, Callable, Literal, Mapping, Sequence, TypeAlias, TypedDict, cast, get_type_hints

from pandas import DataFrame

from gbdraw.features.overrides import FeatureOverride, normalize_feature_override_inputs
from gbdraw.features.placement import FeaturePlacementOverride, normalize_feature_placements

from gbdraw.analysis.collinearity import (
    CollinearityBlock,
    CollinearityAnchorMode,
    CollinearityColorMode,
    CollinearityResult,
    CollinearitySearchScope,
    LosslessCollinearityParameters,
    normalize_collinearity_anchor_mode,
    normalize_collinearity_color_mode,
    normalize_collinearity_search_scope,
)
from gbdraw.analysis.collinearity_units import (
    CollinearityUnitMode,
    normalize_collinearity_unit_mode,
)
from gbdraw.analysis.depth import (
    DEFAULT_DEPTH_AGGREGATION,
    DEPTH_AGGREGATIONS,
    DEPTH_FILE_FORMATS,
    DepthAggregation,
    DepthFileFormat,
    check_depth_range,
    depth_file_format_of_names,
)
from gbdraw.analysis.feature_density import FeatureDensityTrack, unique_feature_density_tracks
from gbdraw.analysis.conservation import (
    ConservationSearchResult,
    normalize_conservation_reference,
)
from gbdraw.analysis.protein_colinearity import (
    OrthogroupResult,
    OrthogroupGraphResult,
    normalize_orthogroup_membership_mode,
)
from gbdraw.analysis.protein_hsp_bands import LOSATP_MATCH_EXTENTS, LosatpMatchExtent
from gbdraw.comparisons.losat_runtime import (
    AUTOMATIC_LOSAT_BIN,
    COMPARISON_LOSAT_PROGRAMS,
    DEFAULT_LOSATN_TASK,
    LOSAT_GENETIC_CODE_TEXT,
    LOSAT_GENETIC_CODES,
    NUCLEOTIDE_LOSAT_PROGRAMS,
)
from gbdraw.config.models import GbdrawConfig
from gbdraw.config.models.objects import (
    normalize_pairwise_match_style,
)
from gbdraw.config.modify import checked_config_overrides
from gbdraw.core.color import normalize_hex_color
from gbdraw.exceptions import ValidationError, stated_diagnostic
from gbdraw.io.colors import current_palette_name, resolve_color_to_hex
from gbdraw.io.filenames import given_file_name, source_path_key
from gbdraw.features.shapes import (
    normalize_feature_shape_overrides,
)
from gbdraw.layout.composition import LegendPlacement
from gbdraw.layout.series_style import (
    DEFAULT_SERIES_BASELINE,
    DEFAULT_SERIES_STYLE,
    DEPTH_UNIT,
    SERIES_STYLES,
    SeriesBaseline,
    SeriesBound,
    SeriesStyle,
)
from gbdraw.linear_comparison import _FEATURE_BINDING_COLUMNS, LinearComparison
from gbdraw.mode_profiles import (
    linear_wrap_default_overrides,
    ComparisonThresholds,
    DiagramMode,
    OneCircleOmission,
    OneCircleRefusedInput,
    get_mode_profile,
    resolve_mode_profile_overrides,
    validate_dinucleotide,
)
from gbdraw.tracks import (
    CircularTrackSlot,
    LinearTrackSlot,
    normalize_listed_circular_track_slots,
    normalize_linear_track_slots_with_axis,
    parse_circular_track_slots,
    parse_linear_track_slots,
)
from gbdraw.annotations import AnnotationOptions
from gbdraw.annotations.models import FeatureSelector, ResolvedAnnotationBundle, parse_feature_selector
from gbdraw.annotations.planning import annotation_sets_with_annotations


# Paths not listed here are shared by both renderers.
_MODE_CONFIG_OVERRIDE_PREFIXES: dict[DiagramMode, tuple[str, ...]] = {
    "circular": (
        "canvas.circular",
        "labels.circular",
        "labels.length_threshold.circular",
        "labels.font_size.short",
        "labels.font_size.long",
        "labels.radius_factor",
        "labels.inner_radius_factor",
        "labels.arc_x_radius_factor",
        "labels.arc_y_radius_factor",
        "labels.arc_center_x",
        "labels.arc_angle",
        "labels.inner_arc_x_radius_factor",
        "labels.inner_arc_y_radius_factor",
        "labels.inner_arc_center_x",
        "labels.inner_arc_angle",
        "labels.unified_adjustment",
        "labels.spacing.circular",
        "objects.axis.circular",
        "objects.conservation",
        "objects.definition.circular",
        "objects.ticks",
    ),
    "linear": (
        "canvas.linear",
        "labels.linear",
        "labels.length_threshold.linear",
        "labels.font_size.linear",
        "labels.spacing.linear",
        "objects.axis.linear",
        "objects.blast_match",
        "objects.definition.linear",
    ),
}


def config_override_mode(path: str) -> DiagramMode | None:
    """Return the only mode that draws config override ``path``; None when both do."""
    for mode, prefixes in _MODE_CONFIG_OVERRIDE_PREFIXES.items():
        if any(path == prefix or path.startswith(f"{prefix}.") for prefix in prefixes):
            return mode
    return None


def _validate_mode_config_overrides(
    overrides: Mapping[str, object] | None,
    *,
    mode: DiagramMode,
) -> None:
    other_mode: DiagramMode = "linear" if mode == "circular" else "circular"
    wrong_paths = sorted(
        path for path in (overrides or {}) if config_override_mode(path) == other_mode
    )
    if not wrong_paths:
        return
    mode_name = mode.title()
    other_name = other_mode.title()
    target = (
        f"{other_name} label settings"
        if all(path.startswith(f"labels.{other_mode}.") for path in wrong_paths)
        else f"{other_name} settings"
    )
    # The Web names the first path and the mode that owns it (OV-130).
    raise ValidationError(
        f"{mode_name} config overrides cannot target {target}: "
        + ", ".join(wrong_paths)
        + ".",
        diagnostic={
            "code": "MODE_SETTING",
            "reason": "CIRCULAR_SETTING" if other_mode == "circular" else "LINEAR_SETTING",
            "configPath": wrong_paths[0],
        },
    )


@dataclass(frozen=True)
class ColorOptions:
    """Color table and palette inputs."""

    color_table: DataFrame | None = None
    color_table_file: str | None = None
    default_colors: DataFrame | None = None
    default_colors_palette: str = "default"
    default_colors_file: str | None = None

    def __post_init__(self) -> None:
        # Every request reaches its palette here (CLI, Python API, a decoded
        # Session or request), so it draws and saves the current name.
        object.__setattr__(self, "default_colors_palette", current_palette_name(self.default_colors_palette))


_DepthTrackSource: TypeAlias = str | Path | DataFrame
# The compatibility depth inputs, which ``depth_tracks`` replaces (``depth_track_inputs`` projects them onto it).
DEPTH_COMPATIBILITY_FIELDS: tuple[str, ...] = (
    "depth_table",
    "depth_file",
    "depth_tables",
    "depth_files",
    "depth_track_tables",
    "depth_track_files",
    "depth_track_labels",
    "depth_track_colors",
    "depth_track_heights",
    "depth_track_large_tick_intervals",
    "depth_track_small_tick_intervals",
    "depth_track_tick_font_sizes",
)
# The DepthTrackInput fields of how a series is read and drawn; each has a default that draws as a depth track
# drew before it existed, and a request writes it only when it differs from that default.
DEPTH_TRACK_SERIES_FIELDS: tuple[str, ...] = (
    "format",
    "agg",
    "style",
    "negative_color",
    "baseline",
    "min_value",
    "max_value",
    "unit",
)
# The DepthTrackInput fields that hold a finite number > 0 or None.
DEPTH_TRACK_POSITIVE_FIELDS: tuple[str, ...] = (
    "height",
    "large_tick_interval",
    "small_tick_interval",
    "tick_font_size",
)


@dataclass(frozen=True)
class DepthTrackInput:
    """Data and styling for one logical depth track (a numeric series) in a typed request.

    ``format`` is how its files are read as the caller stated it (``DEPTH_FILE_FORMATS``; ``auto`` reads a file
    named ``.bed`` or ``.bed.gz`` as ``bed`` and tells the other forms apart by their columns; :attr:`read_format` is
    the format the files are read in),
    ``agg`` the value of a window (``DEPTH_AGGREGATIONS``), ``style`` how it draws (``SERIES_STYLES``),
    ``negative_color`` the colour below its baseline (None: its colour), ``baseline`` the value it is drawn from
    (``auto``, ``mean`` or a number), ``min_value``/``max_value`` its value range (a number or ``auto``; None: the
    global depth range) and ``unit`` the text after each axis number (empty for none). Every default draws as a
    depth track drew before these fields existed.

    ``file_names`` gives, by path, the name a ``source`` file was given as, when that file is a copy named otherwise
    (the request decoder passes them for a Session replay's or the Web's copies); a path it does not name is read by
    its own name. The name rule of ``auto`` reads these names (:attr:`read_format`), and the track keeps them by
    path: a copy made with ``dataclasses.replace`` that keeps a path reads that file by the same name (a region
    drawing, a paste), so a copy's name never decides the format, while a new path is read by its own name; a writer
    names each file by it (:meth:`file_name`). They are not part of the request and do not make two tracks compare
    unequal.
    """

    source: _DepthTrackSource | Sequence[_DepthTrackSource | None]
    label: str | None = None
    color: str | None = None
    height: float | None = None
    large_tick_interval: float | None = None
    small_tick_interval: float | None = None
    tick_font_size: float | None = None
    format: DepthFileFormat = "auto"
    agg: DepthAggregation = DEFAULT_DEPTH_AGGREGATION
    style: SeriesStyle = DEFAULT_SERIES_STYLE
    negative_color: str | None = None
    baseline: SeriesBaseline = DEFAULT_SERIES_BASELINE
    min_value: SeriesBound = None
    max_value: SeriesBound = None
    unit: str = DEPTH_UNIT
    file_names: Mapping[str, str] | None = field(default=None, compare=False, repr=False)

    def __post_init__(self) -> None:
        source = self.source
        if isinstance(source, DataFrame):
            pass
        elif isinstance(source, (str, Path)):
            if not str(source).strip():
                raise ValidationError(
                    "DepthTrackInput.source path must not be empty."
                )
        elif isinstance(source, Sequence) and not isinstance(source, (str, bytes)):
            sources = tuple(source)
            if not sources:
                raise ValidationError(
                    "DepthTrackInput.source must include at least one source."
                )
            for index, item in enumerate(sources):
                if item is None or isinstance(item, DataFrame):
                    continue
                if isinstance(item, (str, Path)) and str(item).strip():
                    continue
                raise ValidationError(
                    "DepthTrackInput.source"
                    f"[{index}] must be a path, DataFrame, or None."
                )
            if not any(item is not None for item in sources):
                raise ValidationError(
                    "DepthTrackInput.source must include at least one non-None source."
                )
            object.__setattr__(self, "source", sources)
        else:
            raise ValidationError(
                "DepthTrackInput.source must be a path, DataFrame, or a sequence "
                "of per-record sources."
            )

        for field_name in ("label", "color", "negative_color"):
            value = getattr(self, field_name)
            if value is None:
                continue
            if not isinstance(value, str) or not value.strip():
                raise ValidationError(
                    f"DepthTrackInput.{field_name} must be a non-empty string or None."
                )
            object.__setattr__(self, field_name, value.strip())

        for field_name in DEPTH_TRACK_POSITIVE_FIELDS:
            object.__setattr__(
                self,
                field_name,
                _validate_positive_real(
                    getattr(self, field_name),
                    field_name=f"DepthTrackInput.{field_name}",
                ),
            )
        self._check_series_settings()
        given_by_key = checked_file_names(self.file_names, where="DepthTrackInput.file_names")
        sources = self.source if isinstance(self.source, tuple) else (self.source,)
        names = {
            key: given_by_key.get(key, Path(item).name)
            for item in sources if isinstance(item, (str, Path))
            for key in (source_path_key(item),)
        }
        # Every surface makes the track with the names it has (D-36), and every copy of the track (dataclasses.replace)
        # carries them by path, so read_format reads a kept file by the same name again (D-48) and a new file by its
        # own (D-51). ``format`` stays as stated: a copy given a new file keeps no format an old name gave (D-52).
        object.__setattr__(self, "file_names", names)

    @property
    def read_format(self) -> DepthFileFormat:
        """The format this track's files are read in: the stated ``format``, or under ``auto`` the one the names its
        files were given as state (``depth_file_format_of_names``, the one name rule, D-36). Every reader reads it; a
        writer writes the stated ``format`` and each file under its name (:meth:`file_name`), which give it back."""

        assert self.file_names is not None
        return depth_file_format_of_names(self.format, self.file_names.values())

    def file_name(self, path: str | Path) -> str:
        """The name the ``source`` file ``path`` was given as, which its format was read from (D-51): a writer stores
        the file under it, so the saved request reads as this track does."""

        assert self.file_names is not None
        return self.file_names[source_path_key(path)]

    def _check_series_settings(self) -> None:
        """Refuse a format, aggregate or style that is not one of its kind, a baseline or range bound that is not
        a finite number (or its word), a range whose minimum is above its maximum, and a unit that is not text."""

        _checked_word(self.format, DEPTH_FILE_FORMATS, "DepthTrackInput.format")
        _checked_word(self.agg, DEPTH_AGGREGATIONS, "DepthTrackInput.agg")
        _checked_word(self.style, SERIES_STYLES, "DepthTrackInput.style")
        object.__setattr__(
            self, "baseline", _finite_or_word(self.baseline, ("auto", "mean"), "DepthTrackInput.baseline")
        )
        for field_name in ("min_value", "max_value"):
            bound = getattr(self, field_name)
            if bound is not None:
                object.__setattr__(self, field_name, _finite_or_word(bound, ("auto",), f"DepthTrackInput.{field_name}"))
        if isinstance(self.min_value, float) and isinstance(self.max_value, float):
            check_depth_range(self.min_value, self.max_value, log_scale=False, fields=("min_value", "max_value"))
        if not isinstance(self.unit, str):
            raise ValidationError("DepthTrackInput.unit must be a string (empty for no unit).")


def checked_file_names(given: object, *, where: str) -> dict[str, str]:
    """``given``, a ``file_names`` map (None: empty) of source path to the name that file was given as, by
    :func:`source_path_key`; anything else is refused with a message naming ``where``.

    A name is kept as given (a folder, a control character, spaces: D-72); an empty name, which names no file, and
    two names for one file are refused here, where the map enters. A path the request does not read
    names nothing."""

    if given is None:
        return {}
    if not isinstance(given, Mapping) or not all(
        isinstance(path, str) and isinstance(name, str) for path, name in given.items()
    ):
        raise ValidationError(f"{where} must map source paths to file names.", diagnostic=_invalid_input(where, "FIELDS"))
    keyed: dict[str, str] = {}
    for path, name in given.items():
        if not name:
            raise ValidationError(
                f"{where}: the name of {path} must not be empty.", diagnostic=_invalid_input(where, "REQUIRED")
            )
        key = source_path_key(path)
        if keyed.setdefault(key, name) != name:
            raise ValidationError(
                f"{where} gives {key} two names, {keyed[key]!r} and {name!r}.", diagnostic=_invalid_input(where, "FIELDS")
            )
    return keyed


class DepthSeriesSettings(TypedDict, total=False):
    """The series settings of a :class:`DepthTrackInput` that a surface was given; one left out is the input's
    default, so the CLI and the beginner API hold no copy of it."""

    format: DepthFileFormat
    agg: DepthAggregation
    style: SeriesStyle
    negative_color: str
    baseline: SeriesBaseline
    min_value: SeriesBound
    max_value: SeriesBound
    unit: str


def given_depth_series_settings(
    *,
    format: DepthFileFormat | None = None,
    agg: DepthAggregation | None = None,
    style: SeriesStyle | None = None,
    negative_color: str | None = None,
    baseline: SeriesBaseline | None = None,
    min_value: SeriesBound = None,
    max_value: SeriesBound = None,
    unit: str | None = None,
) -> DepthSeriesSettings:
    """The settings that were given (not None), for ``DepthTrackInput(..., **settings)``."""

    given = {
        "format": format, "agg": agg, "style": style, "negative_color": negative_color, "baseline": baseline,
        "min_value": min_value, "max_value": max_value, "unit": unit,
    }
    return cast(DepthSeriesSettings, {name: value for name, value in given.items() if value is not None})


def _checked_word(value: object, words: Sequence[str], field_name: str) -> None:
    if not isinstance(value, str) or value not in words:
        raise ValidationError(
            f"{field_name} must be one of: {', '.join(words)}; got {value!r}.",
            diagnostic=_invalid_input(field_name, "CHOICE"),
        )


def _finite_or_word(value: object, words: Sequence[str], field_name: str) -> float | str:
    """``value`` as one of ``words`` or a finite number (a float); anything else is refused."""

    if isinstance(value, str) and value in words:
        return value
    if not isinstance(value, bool) and isinstance(value, Real) and math.isfinite(float(value)):
        return float(value)
    allowed = " or ".join(f'"{word}"' for word in words)
    raise ValidationError(
        f"{field_name} must be a finite number or {allowed}; got {value!r}.",
        diagnostic=_invalid_input(field_name, "FINITE"),
    )


def _validate_track_configuration(
    values: Sequence[object] | None,
    *,
    axis_index: object,
    mode: Literal["circular", "linear"],
    expected_type: type[CircularTrackSlot] | type[LinearTrackSlot],
    slots_field_name: str,
    axis_field_name: str,
) -> int | None:
    """Parse a mode's track slots and check its axis index against them.

    Every refusal is a ``ValidationError`` with a diagnostic, whichever surface
    built the options (Python API, Session replay, the Web Worker's request):
    ``TRACK_INVALID``, except that a refusal whose cause already states a
    diagnostic (the Dinucleotide check, an annotation number) keeps that one.
    """

    if isinstance(values, (str, bytes)) or not isinstance(values, Sequence):
        if values is not None:
            raise ValidationError(f"{slots_field_name} must be a sequence.", diagnostic={"code": "TRACK_INVALID"})
        parsed_slots = None
    else:
        if not all(isinstance(value, (str, expected_type)) for value in values):
            raise ValidationError(
                f"{slots_field_name} must contain strings or "
                f"{expected_type.__name__} values.",
                diagnostic={"code": "TRACK_INVALID"},
            )
        parser: Callable[[Sequence[Any]], Sequence[Any]] = (
            parse_circular_track_slots
            if mode == "circular"
            else parse_linear_track_slots
        )
        try:
            parsed_slots = parser(values)
        except (TypeError, ValueError) as exc:
            raise ValidationError(
                f"{slots_field_name}: {exc}", diagnostic=stated_diagnostic(exc) or {"code": "TRACK_INVALID"}
            ) from exc

    if axis_index is None:
        return None
    if isinstance(axis_index, bool) or not isinstance(axis_index, Integral):
        raise ValidationError(
            f"{axis_field_name} must be an integer.",
            diagnostic={"code": "TRACK_INVALID", "reason": "INTEGER", "field": "axis"},
        )
    if parsed_slots is None:
        raise ValidationError(
            f"{axis_field_name} requires {slots_field_name}.",
            diagnostic={"code": "TRACK_INVALID", "reason": "REQUIRED"},
        )
    normalized_axis_index = int(axis_index)
    normalizer: Callable[[Sequence[Any], int], object] = (
        normalize_listed_circular_track_slots
        if mode == "circular"
        else normalize_linear_track_slots_with_axis
    )
    try:
        normalizer(parsed_slots, normalized_axis_index)
    except (TypeError, ValueError) as exc:
        raise ValidationError(
            f"{axis_field_name}: {exc}",
            diagnostic=stated_diagnostic(exc) or {"code": "TRACK_INVALID", "field": "axis"},
        ) from exc
    return normalized_axis_index


def validate_feature_type_names(value: object, *, field_name: str) -> None:
    """Refuse a feature type selection that is not ``None`` or a sequence of names.

    ``field_name`` is the caller's name for the field (``types`` in
    ``gbdraw.FeatureOptions``).
    """

    if value is None:
        return
    if isinstance(value, (str, bytes)) or not isinstance(value, Sequence):
        raise ValidationError(f"{field_name} must be a sequence of feature names or None.")
    if not all(isinstance(feature_name, str) and feature_name.strip() for feature_name in value):
        raise ValidationError(f"{field_name} must contain non-empty strings.")


def _validate_center_reserved_radius(value: object, *, field_name: str) -> float | None:
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValidationError(f"{field_name} must be a finite number >= 0.")
    try:
        radius = float(value)
    except (OverflowError, TypeError, ValueError) as exc:
        raise ValidationError(f"{field_name} must be a finite number >= 0.") from exc
    if not math.isfinite(radius) or radius < 0:
        raise ValidationError(f"{field_name} must be a finite number >= 0.")
    return radius


def _invalid_input(field_name: str, reason: str) -> dict[str, str]:
    return {
        "code": "INPUT_INVALID",
        "field": field_name.rsplit(".", 1)[-1],
        "reason": reason,
    }


def _validate_positive_real(value: object, *, field_name: str) -> float | None:
    if value is None:
        return None
    normalized = math.nan
    if not isinstance(value, bool) and isinstance(value, Real):
        try:
            normalized = float(value)
        except (OverflowError, TypeError, ValueError):
            normalized = math.nan
    if not math.isfinite(normalized) or normalized <= 0:
        raise ValidationError(
            f"{field_name} must be a finite number > 0 or None.",
            diagnostic=_invalid_input(field_name, "POSITIVE_OR_AUTO"),
        )
    return normalized


def _validate_positive_int(
    value: object,
    *,
    field_name: str,
    allow_none: bool = False,
) -> int | None:
    if value is None and allow_none:
        return None
    if isinstance(value, bool) or not isinstance(value, Integral) or int(value) <= 0:
        suffix = " or None" if allow_none else ""
        raise ValidationError(
            f"{field_name} must be a positive integer{suffix}.",
            diagnostic=_invalid_input(
                field_name,
                "POSITIVE_INTEGER_OR_AUTO" if allow_none else "POSITIVE_INTEGER",
            ),
        )
    return int(value)


def _validate_nonnegative_int(value: object, *, field_name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, Integral) or int(value) < 0:
        raise ValidationError(
            f"{field_name} must be an integer >= 0.",
            diagnostic=_invalid_input(field_name, "NONNEGATIVE_INTEGER"),
        )
    return int(value)


def _validate_genetic_code(value: object, *, field_name: str) -> int:
    """A TLOSATX genetic code: one of the NCBI tables LOSAT reads (``LOSAT_GENETIC_CODES``), the one check of every
    record and ring code before any search (OV-3326)."""

    code = _validate_positive_int(value, field_name=field_name)
    if code not in LOSAT_GENETIC_CODES:
        raise ValidationError(
            f"{field_name} must be an NCBI genetic code that LOSAT reads ({LOSAT_GENETIC_CODE_TEXT}); got {code}.",
            diagnostic={"code": "COMPARISON_INPUT", "reason": "GENETIC_CODE", "field": field_name},
        )
    return cast(int, code)


def _validate_sequence_elements(
    values: object,
    *,
    field_name: str,
    element_type: type,
    allow_none: bool = False,
) -> None:
    if values is None:
        return
    if isinstance(values, (str, bytes)) or not isinstance(values, Sequence):
        raise ValidationError(f"{field_name} must be a sequence.")
    for index, value in enumerate(values):
        if allow_none and value is None:
            continue
        if not isinstance(value, element_type):
            raise ValidationError(
                f"{field_name}[{index}] must be "
                f"{element_type.__name__}{' or None' if allow_none else ''}."
            )


RingGenomeFiles: TypeAlias = tuple[str, ...]
"""The comparison genome files of one similarity ring in the listed order; empty for a ring without one."""


def _ring_genome_files(values: object) -> tuple[RingGenomeFiles, ...] | None:
    """``conservation_sequence_files`` as one tuple of paths per ring (the one normalization).

    A ring takes one path, a sequence of paths (one genome split over several
    files), or ``None``: no comparison genome, as an empty sequence and, as
    before a ring took several files, ``""``.
    """

    if values is None:
        return None
    if isinstance(values, (str, bytes)) or not isinstance(values, Sequence):
        raise ValidationError("conservation_sequence_files must be a sequence.", diagnostic={"code": "INPUT_INVALID"})
    rings: list[RingGenomeFiles] = []
    for index, value in enumerate(values):
        if value is None or value == "":
            rings.append(())
        elif isinstance(value, str):
            rings.append((value,))
        elif (
            isinstance(value, Sequence)
            and not isinstance(value, bytes)
            and all(isinstance(path, str) and path for path in value)
        ):
            rings.append(tuple(value))
        else:
            raise ValidationError(
                f"conservation_sequence_files[{index}] must be a path, a sequence of paths, or None.",
                diagnostic={"code": "INPUT_INVALID"},
            )
    return tuple(rings)


def _validate_nested_sequence_elements(
    rows: object,
    *,
    field_name: str,
    element_type: type,
) -> None:
    if rows is None:
        return
    if isinstance(rows, (str, bytes)) or not isinstance(rows, Sequence):
        raise ValidationError(f"{field_name} must be a nested sequence.")
    for row_index, row in enumerate(rows):
        _validate_sequence_elements(
            row,
            field_name=f"{field_name}[{row_index}]",
            element_type=element_type,
            allow_none=True,
        )


@dataclass(frozen=True)
class CircularRequestTrackOptions:
    """Circular track layout options for typed requests."""

    circular_track_slots: Sequence[str | CircularTrackSlot] | None = None
    circular_track_axis_index: int | None = None
    center_reserved_radius: float | None = None

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "circular_track_axis_index",
            _validate_track_configuration(
                self.circular_track_slots,
                axis_index=self.circular_track_axis_index,
                mode="circular",
                expected_type=CircularTrackSlot,
                slots_field_name="circular_track_slots",
                axis_field_name="circular_track_axis_index",
            ),
        )
        object.__setattr__(
            self,
            "center_reserved_radius",
            _validate_center_reserved_radius(
                self.center_reserved_radius,
                field_name="center_reserved_radius",
            ),
        )


@dataclass(frozen=True)
class LinearRequestTrackOptions:
    """Linear track layout options for typed requests."""

    linear_track_slots: Sequence[str | LinearTrackSlot] | None = None
    linear_track_axis_index: int | None = None

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "linear_track_axis_index",
            _validate_track_configuration(
                self.linear_track_slots,
                axis_index=self.linear_track_axis_index,
                mode="linear",
                expected_type=LinearTrackSlot,
                slots_field_name="linear_track_slots",
                axis_field_name="linear_track_axis_index",
            ),
        )


# Compatibility aliases for the original typed API names. The package-root
# classes with these names are separate beginner-facing option bundles.
CircularTrackOptions = CircularRequestTrackOptions
LinearTrackOptions = LinearRequestTrackOptions


# The legend positions of each mode: the layout's placements, without the
# corner (overlay) ones in Linear. The output options check them, and
# tools/generate_web_contracts.py writes them into the Web's
# contracts/schema.generated.js.
LEGEND_POSITIONS: Mapping[DiagramMode, tuple[str, ...]] = MappingProxyType(
    {
        "circular": tuple(placement.value for placement in LegendPlacement),
        "linear": tuple(placement.value for placement in LegendPlacement if not placement.is_overlay),
    }
)


def _validate_legend_position(legend: object, mode: DiagramMode) -> None:
    positions = LEGEND_POSITIONS[mode]
    if not isinstance(legend, str) or legend not in positions:
        raise ValidationError(
            f"{mode.capitalize()} legend must be one of: {', '.join(positions)}."
        )


# The title side a Circular drawing takes when its output states none
# (``CircularOutputOptions.plot_title_position`` None, or no output at all).
CIRCULAR_DEFAULT_PLOT_TITLE_POSITION: Literal["none", "top", "bottom"] = "none"


@dataclass(frozen=True)
class CircularOutputOptions:
    """Circular legend and title placement options."""

    legend: str = "right"
    plot_title_position: Literal["none", "top", "bottom"] | None = None

    def __post_init__(self) -> None:
        _validate_legend_position(self.legend, "circular")
        if self.plot_title_position not in {None, "none", "top", "bottom"}:
            raise ValidationError(
                "Circular plot_title_position must be one of: none, top, bottom."
            )


# The title side a Linear drawing takes when its output states none
# (``LinearOutputOptions.plot_title_position`` None, or no output at all).
LINEAR_DEFAULT_PLOT_TITLE_POSITION: Literal["center", "top", "bottom"] = "bottom"
# The title sides a Linear drawing can take.
LINEAR_PLOT_TITLE_POSITIONS: frozenset[str] = frozenset({"center", "top", "bottom"})


@dataclass(frozen=True)
class LinearOutputOptions:
    """Linear legend and title placement options."""

    legend: str = "right"
    plot_title_position: Literal["center", "top", "bottom"] | None = None

    def __post_init__(self) -> None:
        _validate_legend_position(self.legend, "linear")
        if self.plot_title_position is not None and self.plot_title_position not in LINEAR_PLOT_TITLE_POSITIONS:
            raise ValidationError(
                "Linear plot_title_position must be one of: center, top, bottom."
            )


# The degrees the gap between two records on one circle may take; the request contract and the CLI read them here.
ONE_CIRCLE_GAP_DEGREES_RANGE: tuple[int, int] = (0, 360)


@dataclass(frozen=True)
class CircularMultiRecordOptions:
    """Layout values used only by circular multi-record canvases.

    ``record_layout`` is how the records are drawn: ``"grid"``, one circle per record on a grid (the
    ``multi_record_*`` values place them), or ``"one_circle"``, every record one after another on one circle,
    ``one_circle_gap_degrees`` apart, records shorter than ``one_circle_min_length`` bp left out and counted,
    and, with ``one_circle_record_band``, a band outside the tracks that tells the records apart and names them.
    """

    multi_record_size_mode: Literal["linear", "auto", "equal"] = "auto"
    multi_record_min_radius_ratio: float = 0.55
    multi_record_column_gap_ratio: float = 0.10
    multi_record_row_gap_ratio: float = 0.05
    multi_record_positions: Sequence[str] | None = None
    record_layout: Literal["grid", "one_circle"] = "grid"
    one_circle_gap_degrees: float = 1.0
    one_circle_min_length: int = 1000
    one_circle_record_band: bool = True

    def __post_init__(self) -> None:
        if self.record_layout not in {"grid", "one_circle"}:
            raise ValidationError(
                "record_layout must be one of: grid, one_circle.", diagnostic={"code": "INPUT_INVALID", "reason": "FIELDS"}
            )
        gap = self.one_circle_gap_degrees
        low, high = ONE_CIRCLE_GAP_DEGREES_RANGE
        if isinstance(gap, bool) or not isinstance(gap, Real) or not math.isfinite(float(gap)) or not low <= float(gap) <= high:
            raise ValidationError(
                f"one_circle_gap_degrees must be a finite number of degrees in [{low:g}, {high:g}].",
                diagnostic={"code": "INPUT_INVALID", "reason": "FINITE"},
            )
        object.__setattr__(self, "one_circle_gap_degrees", float(gap))
        minimum = self.one_circle_min_length
        if isinstance(minimum, bool) or not isinstance(minimum, int) or minimum < 0:
            raise ValidationError(
                "one_circle_min_length must be an integer number of bp >= 0.", diagnostic={"code": "INPUT_INVALID", "reason": "NONNEGATIVE_INTEGER"}
            )
        if not isinstance(self.one_circle_record_band, bool):
            raise ValidationError(
                "one_circle_record_band must be true or false.", diagnostic={"code": "INPUT_INVALID", "reason": "BOOLEAN"}
            )
        if self.multi_record_size_mode not in {"linear", "auto", "equal"}:
            raise ValidationError(
                "multi_record_size_mode must be one of: auto, linear, equal."
            )
        ratio_values = (
            self.multi_record_min_radius_ratio,
            self.multi_record_column_gap_ratio,
            self.multi_record_row_gap_ratio,
        )
        if any(
            isinstance(value, bool) or not isinstance(value, Real)
            for value in ratio_values
        ):
            raise ValidationError(
                "Circular multi-record ratios must be finite numbers."
            )
        try:
            min_radius_ratio = float(self.multi_record_min_radius_ratio)
            column_gap_ratio = float(self.multi_record_column_gap_ratio)
            row_gap_ratio = float(self.multi_record_row_gap_ratio)
        except (OverflowError, TypeError, ValueError) as exc:
            raise ValidationError(
                "Circular multi-record ratios must be finite numbers."
            ) from exc
        if (
            not math.isfinite(min_radius_ratio)
            or min_radius_ratio <= 0
            or min_radius_ratio > 1
        ):
            raise ValidationError(
                "multi_record_min_radius_ratio must be a finite number in (0, 1].",
                diagnostic=_invalid_input("multi_record_min_radius_ratio", "POSITIVE_UNIT_INTERVAL"),
            )
        for field_name, value in (
            ("multi_record_column_gap_ratio", column_gap_ratio),
            ("multi_record_row_gap_ratio", row_gap_ratio),
        ):
            if not math.isfinite(value) or value < 0:
                raise ValidationError(
                    f"{field_name} must be a finite number >= 0."
                )
        object.__setattr__(self, "multi_record_min_radius_ratio", min_radius_ratio)
        object.__setattr__(self, "multi_record_column_gap_ratio", column_gap_ratio)
        object.__setattr__(self, "multi_record_row_gap_ratio", row_gap_ratio)
        if self.multi_record_positions is not None:
            if isinstance(self.multi_record_positions, (str, bytes)) or not isinstance(
                self.multi_record_positions,
                Sequence,
            ):
                raise ValidationError(
                    "multi_record_positions must be a sequence of strings or None."
                )
            positions = tuple(self.multi_record_positions)
            if not all(isinstance(item, str) and item.strip() for item in positions):
                raise ValidationError(
                    "multi_record_positions must contain non-empty strings."
                )
            object.__setattr__(self, "multi_record_positions", positions)


@dataclass(frozen=True)
class LinearRecordTranslation:
    """Persistent base translation for one displayed Linear record."""

    record_key: str
    x: float = 0.0
    y: float = 0.0

    def __post_init__(self) -> None:
        if (
            not isinstance(self.record_key, str)
            or not self.record_key.strip()
            or "\0" in self.record_key
        ):
            raise ValidationError(
                "record_key must be a non-empty string without NUL."
            )
        object.__setattr__(self, "record_key", self.record_key.strip())
        for field_name in ("x", "y"):
            value = getattr(self, field_name)
            if isinstance(value, bool) or not isinstance(value, Real):
                raise ValidationError(
                    f"{field_name} must be a finite number."
                )
            normalized = float(value)
            if not math.isfinite(normalized):
                raise ValidationError(
                    f"{field_name} must be a finite number."
                )
            object.__setattr__(self, field_name, normalized)


def _record_gap_px(value: object) -> float:
    """A record gap the user set, in px: a finite non-negative number."""

    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValidationError("record_gap_px must be a finite non-negative number or None.")
    try:
        gap = float(value)
    except (OverflowError, TypeError, ValueError) as exc:
        raise ValidationError("record_gap_px must be a finite non-negative number or None.") from exc
    if not math.isfinite(gap) or gap < 0:
        raise ValidationError("record_gap_px must be a finite non-negative number or None.")
    return gap


@dataclass(frozen=True)
class LinearMultiRecordOptions:
    """Layout values used only by Linear multi-record rows.

    ``record_gap_px`` is the gap the user set between the records of a row, drawn as set; ``None`` (Auto) draws the
    default gap, narrowed in a row of many records (``solve_linear_horizontal_layout``).
    """

    record_gap_px: float | None = None
    multi_record_positions: Sequence[str] | None = None
    record_translations: Sequence[LinearRecordTranslation] = ()

    def __post_init__(self) -> None:
        if self.record_gap_px is not None:
            object.__setattr__(self, "record_gap_px", _record_gap_px(self.record_gap_px))
        if self.multi_record_positions is not None:
            if isinstance(self.multi_record_positions, (str, bytes)) or not isinstance(
                self.multi_record_positions,
                Sequence,
            ):
                raise ValidationError("multi_record_positions must be a sequence of strings or None.")
            positions = tuple(self.multi_record_positions)
            if not all(isinstance(item, str) and item.strip() for item in positions):
                raise ValidationError("multi_record_positions must contain non-empty strings.")
            object.__setattr__(self, "multi_record_positions", positions)
        if isinstance(self.record_translations, (str, bytes)) or not isinstance(
            self.record_translations,
            Sequence,
        ):
            raise ValidationError(
                "record_translations must be a sequence of LinearRecordTranslation values."
            )
        translations = tuple(self.record_translations)
        if not all(
            isinstance(item, LinearRecordTranslation) for item in translations
        ):
            raise ValidationError(
                "record_translations must contain LinearRecordTranslation values."
            )
        keys = [item.record_key for item in translations]
        if len(set(keys)) != len(keys):
            raise ValidationError(
                "record_translations must not contain duplicate record keys."
            )
        object.__setattr__(self, "record_translations", translations)


LosatProgram = Literal["losatn", "tlosatx", "losatp"]
LosatpMode = Literal["similarity_groups", "collinear", "pairwise"]
LosatnTask = Literal["megablast", "blastn", "dc-megablast"]
LOSATN_TASKS: tuple[str, ...] = ("megablast", "blastn", "dc-megablast")

# The one table between a typed LOSATP display mode and its persisted
# ``generatedProteinComparison.mode`` spelling, which is also the protein
# analysis spelling (design D3, D6). ``"none"`` keeps the search settings of
# protein evidence that a request already carries (a resolved request); no
# search runs.
LOSATP_MODE_WIRE: Mapping[str, str] = MappingProxyType(
    {
        "similarity_groups": "orthogroup",
        "collinear": "collinear",
        "pairwise": "pairwise",
        "none": "none",
    }
)
# The spelling that runs no LOSATP search (``losatp_analysis_mode``); the Web reads it from the generated contracts.
LOSATP_NO_SEARCH_MODE: str = LOSATP_MODE_WIRE["none"]


@dataclass(frozen=True)
class LosatRuntimeOptions:
    """Executable choice and thread count for LOSAT searches.

    ``None`` executables select the runtime automatically. The NCBI BLAST+
    executable is the one for the selected program.
    """

    losat_executable: str | None = None
    ncbi_blast_executable: str | None = None
    threads: int | None = None

    def __post_init__(self) -> None:
        for name in ("losat_executable", "ncbi_blast_executable"):
            value = getattr(self, name)
            if value is None:
                continue
            if not isinstance(value, str) or not value.strip() or "\0" in value:
                raise ValidationError(
                    f"{name} must be a non-empty string or None.",
                    diagnostic={"code": "COMPARISON_INPUT"},
                )
            normalized: str | None = value.strip()
            if name == "losat_executable" and normalized == AUTOMATIC_LOSAT_BIN:
                normalized = None
            object.__setattr__(self, name, normalized)
        if (
            self.losat_executable is not None
            and self.ncbi_blast_executable is not None
        ):
            raise ValidationError(
                "Pass either losat_executable or ncbi_blast_executable, not both.",
                diagnostic={"code": "COMPARISON_INPUT"},
            )
        object.__setattr__(
            self,
            "threads",
            _validate_positive_int(
                self.threads,
                field_name="threads",
                allow_none=True,
            ),
        )


@dataclass(frozen=True)
class LosatSearchOptions:
    """One LOSAT comparison search for a diagram.

    ``losatp_mode`` is required for ``losatp``. ``losatn_task`` applies to
    ``losatn`` (default ``megablast``). ``record_gencodes`` applies to
    ``tlosatx``: empty uses the runtime default table (1) for every record, one
    value applies to every record input, otherwise one value (or ``None``) per
    record input. ``pairs`` lists explicit ``(query, subject)`` record indexes;
    ``None`` compares adjacent rows. ``losatp_match_extent`` applies to
    ``losatp_mode="pairwise"``: ``cds`` (default) draws each match over both
    whole CDSs, ``hsp`` each HSP over the CDS bases of its aligned residues.
    """

    program: LosatProgram
    pairs: Sequence[tuple[int, int]] | None = None
    losatp_mode: LosatpMode | Literal["none"] | None = None
    losatn_task: LosatnTask | None = None
    record_gencodes: Sequence[int | None] = ()
    losatp_max_hits: int = 5
    # Keyword-only, so the positional order of the released fields stays.
    losatp_match_extent: LosatpMatchExtent = field(default="cds", kw_only=True)
    losatp_max_target_seqs: int | None = None
    losatp_member_max_hits: int | None = None
    runtime: LosatRuntimeOptions = field(default_factory=LosatRuntimeOptions)

    def _option_program_error(self, field_name: str) -> ValidationError:
        return ValidationError(
            f"{field_name} does not apply to LOSAT program {self.program!r}.",
            diagnostic={
                "code": "COMPARISON_INPUT",
                "reason": "LOSAT_OPTION_PROGRAM",
                "field": field_name,
                "program": self.program,
            },
        )

    def __post_init__(self) -> None:
        if self.program not in COMPARISON_LOSAT_PROGRAMS:
            raise ValidationError(
                "program must be one of: " + ", ".join(COMPARISON_LOSAT_PROGRAMS) + ".",
                diagnostic={"code": "COMPARISON_INPUT"},
            )
        if self.program == "losatp":
            self._validate_losatp()
        else:
            self._validate_nucleotide()
        if self.pairs is not None:
            object.__setattr__(self, "pairs", _normalize_record_pairs(self.pairs))
            if self.program == "losatp" and self.losatp_mode != "pairwise":
                raise ValidationError(
                    "pairs requires losatp_mode 'pairwise'.",
                    diagnostic={"code": "COMPARISON_INPUT", "reason": "LOSAT_PLAN"},
                )
        if not isinstance(self.runtime, LosatRuntimeOptions):
            raise ValidationError(
                "runtime must be LosatRuntimeOptions.",
                diagnostic={"code": "COMPARISON_INPUT"},
            )

    def _validate_losatp(self) -> None:
        for name in ("losatn_task", "record_gencodes"):
            if getattr(self, name):
                raise self._option_program_error(name)
        object.__setattr__(self, "record_gencodes", ())
        if self.losatp_mode is None:
            raise ValidationError(
                "losatp_mode is required when program is 'losatp'.",
                diagnostic={"code": "COMPARISON_INPUT"},
            )
        if self.losatp_mode not in LOSATP_MODE_WIRE:
            raise ValidationError(
                "losatp_mode must be one of: similarity_groups, collinear, pairwise.",
                diagnostic={"code": "COMPARISON_INPUT"},
            )
        object.__setattr__(
            self,
            "losatp_max_hits",
            _validate_positive_int(self.losatp_max_hits, field_name="losatp_max_hits"),
        )
        self._validate_losatp_match_extent()
        for name in ("losatp_max_target_seqs", "losatp_member_max_hits"):
            object.__setattr__(
                self,
                name,
                _validate_positive_int(
                    getattr(self, name),
                    field_name=name,
                    allow_none=True,
                ),
            )

    def _validate_losatp_match_extent(self) -> None:
        """The check of ``losatp_match_extent`` that the CLI and both Python APIs reach: a value outside
        ``LOSATP_MATCH_EXTENTS``, or ``hsp`` with a searching mode other than Pairwise, is refused. Mode ``"none"``
        keeps the settings of the search whose results a request stores (``_resolved_losat_search``), so the
        request checks it against the mode of those results (``LinearDiagramOptions``)."""

        if self.losatp_match_extent not in LOSATP_MATCH_EXTENTS:
            raise ValidationError(
                "losatp_match_extent must be one of: " + ", ".join(LOSATP_MATCH_EXTENTS) + ".",
                diagnostic={"code": "COMPARISON_INPUT", "reason": "CHOICE", "field": "losatp_match_extent"},
            )
        if self.losatp_mode != "none":
            _require_pairwise_match_extent(self.losatp_match_extent, str(self.losatp_mode))

    def _validate_nucleotide(self) -> None:
        if self.losatp_mode is not None:
            raise self._option_program_error("losatp_mode")
        for name, default in (
            ("losatp_max_hits", 5),
            ("losatp_match_extent", "cds"),
            ("losatp_max_target_seqs", None),
            ("losatp_member_max_hits", None),
        ):
            if getattr(self, name) != default:
                raise self._option_program_error(name)
        if self.program == "losatn":
            if self.record_gencodes:
                raise self._option_program_error("record_gencodes")
            task = DEFAULT_LOSATN_TASK if self.losatn_task is None else self.losatn_task
            if task not in LOSATN_TASKS:
                raise ValidationError(
                    "losatn_task must be one of: " + ", ".join(LOSATN_TASKS) + ".",
                    diagnostic={"code": "COMPARISON_INPUT", "field": "losatn_task"},
                )
            object.__setattr__(self, "losatn_task", task)
            object.__setattr__(self, "record_gencodes", ())
            return
        if self.losatn_task is not None:
            raise self._option_program_error("losatn_task")
        gencodes = self.record_gencodes
        if isinstance(gencodes, (str, bytes)) or not isinstance(gencodes, Sequence):
            raise ValidationError(
                "record_gencodes must be a sequence of positive integers or None.",
                diagnostic={"code": "COMPARISON_INPUT", "field": "record_gencodes"},
            )
        object.__setattr__(
            self,
            "record_gencodes",
            tuple(
                None
                if value is None
                else _validate_genetic_code(value, field_name="record_gencodes")
                for value in gencodes
            ),
        )


def _normalize_record_pairs(
    pairs: object,
) -> tuple[tuple[int, int], ...]:
    if isinstance(pairs, (str, bytes)) or not isinstance(pairs, Sequence):
        raise ValidationError("pairs must contain integer index pairs", diagnostic={"code": "COMPARISON_INPUT"})
    normalized: list[tuple[int, int]] = []
    for pair in pairs:
        if (
            isinstance(pair, (str, bytes))
            or not isinstance(pair, Sequence)
            or len(pair) != 2
            or any(isinstance(item, bool) or not isinstance(item, Integral) for item in pair)
            or any(int(item) < 0 for item in pair)
        ):
            raise ValidationError("pairs must contain integer index pairs", diagnostic={"code": "COMPARISON_INPUT"})
        normalized.append((int(pair[0]), int(pair[1])))
    return tuple(normalized)


def _require_pairwise_match_extent(extent: str, mode: str) -> None:
    """Refuse ``hsp`` with a LOSATP ``mode`` other than Pairwise: ``hsp`` draws each HSP of a Pairwise match.

    ``mode`` is a search's mode, or for a marker of mode ``"none"`` the mode of the results the request stores.
    """

    if extent == "hsp" and mode != "pairwise":
        raise ValidationError(
            "LOSATP match extent hsp applies only to --losatp_mode pairwise (Python: losatp_mode='pairwise'), "
            f"not {mode}.",
            diagnostic={"code": "COMPARISON_INPUT", "reason": "LOSAT_PLAN", "field": "losatp_mode"},
        )


def losatp_analysis_mode(search: LosatSearchOptions | None) -> str:
    """Return the protein-analysis mode a LOSAT search requests.

    ``"none"`` means that no LOSATP search runs.
    """

    if search is None or search.program != "losatp":
        return LOSATP_NO_SEARCH_MODE
    return LOSATP_MODE_WIRE[str(search.losatp_mode)]


def stored_protein_result_mode(options: LinearDiagramOptions) -> LosatpMode:
    """Return the mode of the protein results a Linear request stores.

    Collinear blocks make them collinear, else similarity groups make them similarity groups; tables alone are
    Pairwise. The Web reads a Session's stored results the same way (``storedProteinResultMode``).
    """

    if options.collinearity_blocks is not None:
        return "collinear"
    if options.orthogroups is not None:
        return "similarity_groups"
    return "pairwise"


@dataclass(frozen=True)
class _ModeDiagramOptions:
    """Fields shared by the mode-specific typed request options."""

    config: GbdrawConfig | dict | None = None
    config_overrides: Mapping[str, object] | None = None
    colors: ColorOptions | None = None
    annotations: AnnotationOptions | None = None
    selected_features_set: Sequence[str] | None = None
    feature_visibility_table: DataFrame | None = None
    feature_visibility_table_file: str | None = None
    label_whitelist_table: DataFrame | None = None
    label_whitelist_file: str | None = None
    qualifier_priority_table: DataFrame | None = None
    qualifier_priority_file: str | None = None
    label_override_table: DataFrame | None = None
    label_override_file: str | None = None
    feature_shapes: Mapping[str, str] | None = None
    dinucleotide: str = "GC"
    window: int | None = None
    step: int | None = None
    depth_window: int | None = None
    depth_step: int | None = None
    depth_tracks: Sequence[DepthTrackInput] | None = None
    # Tracks of how many features of a query lie in each window; a ``feature_density`` slot names one by id.
    feature_density_tracks: Sequence[FeatureDensityTrack] | None = None
    depth_table: DataFrame | None = None
    depth_file: str | None = None
    depth_tables: Sequence[DataFrame] | None = None
    depth_files: Sequence[str] | None = None
    depth_track_tables: Sequence[Sequence[DataFrame | None]] | None = None
    depth_track_files: Sequence[Sequence[str | None]] | None = None
    depth_track_labels: Sequence[str] | None = None
    depth_track_colors: Sequence[str] | None = None
    depth_track_large_tick_intervals: Sequence[float | str | None] | None = None
    depth_track_small_tick_intervals: Sequence[float | str | None] | None = None
    depth_track_tick_font_sizes: Sequence[float | str | None] | None = None
    plot_title: str | None = None
    plot_title_font_size: float | None = None
    evalue: float | None = None
    bitscore: float | None = None
    identity: float | None = None
    alignment_length: int | None = None
    feature_placements: tuple[FeaturePlacementOverride, ...] = field(default=(), kw_only=True)
    feature_placement_table: DataFrame | None = field(default=None, kw_only=True)
    feature_placement_table_file: str | Path | None = field(default=None, kw_only=True)
    feature_overrides: tuple[FeatureOverride, ...] = field(default=(), kw_only=True)
    feature_override_table: DataFrame | None = field(default=None, kw_only=True)
    feature_override_table_file: str | Path | None = field(default=None, kw_only=True)

    def __post_init__(self) -> None:
        placements = normalize_feature_placements(self.feature_placements)
        object.__setattr__(self, "feature_placements", placements)
        object.__setattr__(self, "feature_overrides", normalize_feature_override_inputs(
            self.feature_overrides,
            table=self.feature_override_table,
            table_file=self.feature_override_table_file,
        ))
        if sum((bool(placements), self.feature_placement_table is not None,
                self.feature_placement_table_file is not None)) > 1:
            raise ValidationError("Feature placement exact/table/file inputs are mutually exclusive.")
        if self.feature_placement_table is not None and not isinstance(self.feature_placement_table, DataFrame):
            raise ValidationError("feature_placement_table must be a DataFrame or None.")
        if self.feature_placement_table_file is not None and (
            not isinstance(self.feature_placement_table_file, (str, Path))
            or not str(self.feature_placement_table_file).strip()
        ):
            raise ValidationError("feature_placement_table_file must identify a file.")
        nested_types: tuple[tuple[str, object, type], ...] = (
            ("colors", self.colors, ColorOptions),
            ("annotations", self.annotations, AnnotationOptions),
        )
        for field_name, value, expected_type in nested_types:
            if value is not None and not isinstance(value, expected_type):
                raise ValidationError(
                    f"{field_name} must be {expected_type.__name__} or None."
                )
        if self.config is not None and not isinstance(
            self.config,
            (GbdrawConfig, dict),
        ):
            raise ValidationError("config must be GbdrawConfig, dict, or None.")
        if isinstance(self.config, dict):
            try:
                object.__setattr__(
                    self,
                    "config",
                    GbdrawConfig.from_dict(self.config),
                )
            except ValidationError:
                raise
            except (KeyError, TypeError, ValueError) as exc:
                raise ValidationError(f"Invalid configuration: {exc}") from exc
        for field_name, value in (
            ("config_overrides", self.config_overrides),
            ("feature_shapes", self.feature_shapes),
        ):
            if value is not None and not isinstance(value, Mapping):
                raise ValidationError(f"{field_name} must be a mapping or None.")
        object.__setattr__(self, "config_overrides", checked_config_overrides(self.config_overrides))
        if self.feature_shapes is not None:
            try:
                normalized_shapes = normalize_feature_shape_overrides(
                    self.feature_shapes
                )
            except ValueError as exc:
                raise ValidationError(str(exc)) from exc
            object.__setattr__(self, "feature_shapes", normalized_shapes)
        validate_feature_type_names(self.selected_features_set, field_name="selected_features_set")
        if self.feature_density_tracks is not None:
            if isinstance(self.feature_density_tracks, (str, bytes)) or not all(
                isinstance(track, FeatureDensityTrack) for track in self.feature_density_tracks
            ):
                raise ValidationError(
                    "feature_density_tracks must contain FeatureDensityTrack values.",
                    diagnostic={"code": "INPUT_INVALID"},
                )
            object.__setattr__(
                self, "feature_density_tracks", unique_feature_density_tracks(self.feature_density_tracks) or None
            )
        if self.depth_tracks is not None:
            if (
                isinstance(self.depth_tracks, (str, bytes))
                or not isinstance(self.depth_tracks, Sequence)
            ):
                raise ValidationError(
                    "depth_tracks must be a sequence of DepthTrackInput values."
                )
            depth_tracks = tuple(self.depth_tracks)
            if not depth_tracks:
                raise ValidationError(
                    "depth_tracks must include at least one DepthTrackInput."
                )
            if not all(isinstance(track, DepthTrackInput) for track in depth_tracks):
                raise ValidationError(
                    "depth_tracks must contain DepthTrackInput values."
                )
            mixed = [
                field_name
                for field_name in DEPTH_COMPATIBILITY_FIELDS
                if getattr(self, field_name, None) is not None
            ]
            if mixed:
                raise ValidationError(
                    "depth_tracks cannot be combined with compatibility depth "
                    "inputs: "
                    + ", ".join(mixed)
                    + "."
                )
            object.__setattr__(self, "depth_tracks", depth_tracks)
        if self.depth_table is not None and not isinstance(
            self.depth_table,
            DataFrame,
        ):
            raise ValidationError("depth_table must be DataFrame or None.")
        if self.depth_file is not None and not isinstance(self.depth_file, str):
            raise ValidationError("depth_file must be a string or None.")
        _validate_sequence_elements(
            self.depth_tables,
            field_name="depth_tables",
            element_type=DataFrame,
        )
        _validate_sequence_elements(
            self.depth_files,
            field_name="depth_files",
            element_type=str,
        )
        _validate_nested_sequence_elements(
            self.depth_track_tables,
            field_name="depth_track_tables",
            element_type=DataFrame,
        )
        _validate_nested_sequence_elements(
            self.depth_track_files,
            field_name="depth_track_files",
            element_type=str,
        )
        object.__setattr__(
            self,
            "dinucleotide",
            validate_dinucleotide(self.dinucleotide),
        )
        for field_name in ("window", "step", "depth_window", "depth_step"):
            object.__setattr__(
                self,
                field_name,
                _validate_positive_int(
                    getattr(self, field_name),
                    field_name=field_name,
                    allow_none=True,
                ),
            )
        object.__setattr__(
            self,
            "plot_title_font_size",
            _validate_positive_real(
                self.plot_title_font_size,
                field_name="plot_title_font_size",
            ),
        )
        thresholds = ComparisonThresholds(
            evalue=0.0 if self.evalue is None else self.evalue,
            bitscore=0.0 if self.bitscore is None else self.bitscore,
            identity=0.0 if self.identity is None else self.identity,
            alignment_length=(
                0 if self.alignment_length is None else self.alignment_length
            ),
        )
        for field_name in ("evalue", "bitscore", "identity", "alignment_length"):
            if getattr(self, field_name) is not None:
                object.__setattr__(
                    self,
                    field_name,
                    getattr(thresholds, field_name),
                )


CircularRecordOrder: TypeAlias = Literal["file", "length", "reference"]
_CIRCULAR_RECORD_ORDERS: tuple[CircularRecordOrder, ...] = ("file", "length", "reference")


@dataclass(frozen=True)
class CircularRecordOrderOptions:
    """How the records of one Circular figure (one circle or a Multi-Record Canvas) are ordered.

    ``by="file"`` keeps the file order; ``by="length"`` draws the longest record first (its drawn length, so a
    cropped record counts its crop), records of the same length in file order. ``by="reference"`` orders and
    orients the records against the reference genome in ``reference`` (its files, FASTA, GenBank or DDBJ) by the
    hits of ``reference_hits`` (a BLAST outfmt 6/7 table of the drawn records against it;
    :func:`gbdraw.analysis.record_order.decide_reference_order`). The planner resolves the option once into the
    layout's ``multi_record_positions`` and each record's reverse flag; the planned request and its Session carry
    those, not this. ``input_ordered`` says the input already gave the records their order (a records table's
    ``order`` column, which the table reader consumes into the record order); the planner then refuses an order
    other than ``file`` as it refuses record positions or grid rows.
    """

    by: CircularRecordOrder = "file"
    input_ordered: bool = False
    reference: tuple[str, ...] = ()
    reference_hits: str | None = None

    def __post_init__(self) -> None:
        if self.by not in _CIRCULAR_RECORD_ORDERS:
            raise ValidationError(
                f"record_order must be one of {', '.join(_CIRCULAR_RECORD_ORDERS)}.",
                diagnostic={"code": "INPUT_INVALID"},
            )
        if not isinstance(self.input_ordered, bool):
            raise ValidationError("record_order input_ordered must be a boolean.", diagnostic={"code": "INPUT_INVALID"})
        if self.reference is None:
            raise ValidationError("record_order reference must be a sequence.", diagnostic={"code": "INPUT_INVALID"})
        _validate_sequence_elements(self.reference, field_name="record_order reference", element_type=str)
        object.__setattr__(self, "reference", tuple(self.reference))
        if not all(self.reference) or not (
            self.reference_hits is None or (isinstance(self.reference_hits, str) and self.reference_hits)
        ):
            raise ValidationError(
                "record_order reference and reference_hits must be file paths.", diagnostic={"code": "INPUT_INVALID"}
            )
        if self.by == "reference" and not self.reference:
            raise ValidationError(
                "record_order reference needs the files of the order reference genome.",
                diagnostic={"code": "INPUT_INVALID"},
            )
        if self.by != "reference" and (self.reference or self.reference_hits is not None):
            raise ValidationError(
                f"An order reference and its hits table order records only with record_order reference, not "
                f"{self.by}.",
                diagnostic={"code": "INPUT_INVALID"},
            )


def _ribbon_items(values: object, *, field_name: str, noun: str) -> tuple[object, ...]:
    if isinstance(values, (str, bytes)) or not isinstance(values, Sequence):
        raise ValidationError(f"{field_name} must be a sequence of {noun}.", diagnostic={"code": "INPUT_INVALID"})
    return tuple(values)


def _ribbon_comparisons(values: object) -> tuple[LinearComparison, ...]:
    """The given comparisons, each a table of nucleotide hits; rows bound to protein features are refused."""

    name = "ribbons.comparisons"
    comparisons: list[LinearComparison] = []
    for index, value in enumerate(_ribbon_items(values, field_name=name, noun="LinearComparison values")):
        if not isinstance(value, LinearComparison):
            raise ValidationError(
                f"{name}[{index}] must be a LinearComparison.", diagnostic={"code": "INPUT_INVALID"}
            )
        if value.protein_matches or not _FEATURE_BINDING_COLUMNS.isdisjoint(value.matches.columns):
            raise ValidationError(
                f"{name}[{index}] holds the rows of a protein comparison. Ribbons on one circle draw the hits of a "
                "nucleotide comparison.",
                diagnostic={"code": "COMPARISON_INPUT"},
            )
        comparisons.append(value)
    return tuple(comparisons)


def _ribbon_blast_files(values: object) -> tuple[str, ...]:
    name = "ribbons.blast_files"
    paths: list[str] = []
    for value in _ribbon_items(values, field_name=name, noun="file paths"):
        if not isinstance(value, str) or not value:
            raise ValidationError(f"{name} must be file paths.", diagnostic={"code": "INPUT_INVALID"})
        paths.append(value)
    return tuple(paths)


def _ribbon_color(value: object) -> str | None:
    if value is None:
        return None
    try:
        return normalize_hex_color(resolve_color_to_hex(value.strip() if isinstance(value, str) else ""))
    except (ValueError, ValidationError) as error:
        raise ValidationError(
            f"ribbons.color {value!r} is not an SVG color name or a hex of 3 or 6 digits.",
            diagnostic=_invalid_input("ribbons.color", "COLOR"),
        ) from error


def _ribbon_opacity(value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, Real) or value <= 0 or not value <= 1:
        raise ValidationError(
            "ribbons.opacity must be a finite number in (0, 1].",
            diagnostic=_invalid_input("ribbons.opacity", "POSITIVE_UNIT_INTERVAL"),
        )
    return float(value)


@dataclass(frozen=True)
class CircularRibbonOptions:
    """The comparisons between records on one circle, drawn as ribbons across its middle.

    The rows come from ``comparisons`` (tables whose records are already known, by index; both ends may be one
    record) and from ``blast_files`` (BLAST outfmt 6/7 tables, whose sequence IDs name the records). The planner
    reads the files once; the planned request and its Session carry every row in ``comparisons``.

    ``thresholds`` filters the rows. None takes the ``evalue``, ``bitscore``, ``identity`` and ``alignment_length``
    given to :class:`CircularDiagramOptions` and, for those not given, the Linear defaults
    (:func:`resolve_circular_diagram_options`). ``min_length`` is the shortest hit drawn, in bases of its shorter
    end (0 draws every length), and ``max_count`` the most ribbons drawn, the longest first.

    ``color`` gives every ribbon one color. Without it, a ribbon has the color of its record in genome number
    ``color_genome`` (from 1, in file order). ``colored_records`` is the planner's answer to that number, not a
    user's setting: the indexes of the records of that genome in file order, empty when the figure holds one genome,
    None before planning.
    """

    comparisons: tuple[LinearComparison, ...] = ()
    blast_files: tuple[str, ...] = ()
    thresholds: ComparisonThresholds | None = None
    color: str | None = None
    color_genome: int = 1
    colored_records: tuple[int, ...] | None = None
    opacity: float = 0.55
    min_length: int = 1000
    max_count: int = 5000

    def __post_init__(self) -> None:
        if self.thresholds is not None and not isinstance(self.thresholds, ComparisonThresholds):
            raise ValidationError(
                "ribbons.thresholds must be ComparisonThresholds or None.", diagnostic={"code": "INPUT_INVALID"}
            )
        colored_records = self.colored_records
        if colored_records is not None:
            name = "ribbons.colored_records"
            colored_records = tuple(
                _validate_nonnegative_int(index, field_name=name)
                for index in _ribbon_items(colored_records, field_name=name, noun="record indexes")
            )
        for field_name, value in (
            ("comparisons", _ribbon_comparisons(self.comparisons)),
            ("blast_files", _ribbon_blast_files(self.blast_files)),
            ("color", _ribbon_color(self.color)),
            ("color_genome", _validate_positive_int(self.color_genome, field_name="ribbons.color_genome")),
            ("colored_records", colored_records),
            ("opacity", _ribbon_opacity(self.opacity)),
            ("min_length", _validate_nonnegative_int(self.min_length, field_name="ribbons.min_length")),
            ("max_count", _validate_positive_int(self.max_count, field_name="ribbons.max_count")),
        ):
            object.__setattr__(self, field_name, value)


@dataclass(frozen=True)
class CircularDiagramOptions(_ModeDiagramOptions):
    """Options accepted by a Circular typed request.

    ``origin_feature`` rotates each record so that the feature it selects
    (``key=value``, exact; a string is parsed with
    :func:`gbdraw.annotations.models.parse_feature_selector`) starts at 12
    o'clock: its start as drawn (its 5' base when it reads clockwise as drawn,
    else its 3' base) becomes the record's
    ``RecordDisplayOptions.start_coordinate``
    (:func:`gbdraw.api.record_planning.project_origin_feature_starts`). A
    record without the feature keeps its start. The planned request carries
    the starts, not the option. ``record_order`` orders the records of one
    figure (:class:`CircularRecordOrderOptions`); the planned request carries
    the record positions it resolves to. ``ribbons`` are the comparisons
    between records on one circle (:class:`CircularRibbonOptions`).
    """

    tracks: CircularRequestTrackOptions | None = None
    output: CircularOutputOptions | None = None
    conservation_blast_files: Sequence[str] | None = None
    conservation_sequence_files: Sequence[str | Sequence[str] | None] | None = None
    conservation_dataframes: Sequence[DataFrame] | None = None
    conservation_reference: Literal["query", "subject", "auto"] = "auto"
    conservation_labels: Sequence[str] | None = None
    conservation_colors: Sequence[str] | None = None
    conservation_ring_width: float | None = None
    conservation_ring_gap: float | None = None
    keep_full_definition_with_plot_title: bool = False
    species: str | None = None
    strain: str | None = None
    conservation_table_file: str | None = None
    losat_search: LosatSearchOptions | None = None
    conservation_losat_gencodes: Sequence[int] | None = None
    conservation_search_results: Sequence[ConservationSearchResult] | None = None
    origin_feature: FeatureSelector | str | None = None
    record_order: CircularRecordOrderOptions | None = None
    ribbons: CircularRibbonOptions | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        if self.ribbons is not None and not isinstance(self.ribbons, CircularRibbonOptions):
            raise ValidationError(
                "ribbons must be CircularRibbonOptions or None.", diagnostic={"code": "INPUT_INVALID"}
            )
        if self.record_order is not None and not isinstance(self.record_order, CircularRecordOrderOptions):
            raise ValidationError(
                "record_order must be CircularRecordOrderOptions or None.", diagnostic={"code": "INPUT_INVALID"}
            )
        if self.origin_feature is not None:
            if not isinstance(self.origin_feature, (FeatureSelector, str)):
                raise ValidationError(
                    "origin_feature must be a FeatureSelector, a key=value string, or None.",
                    diagnostic={"code": "INPUT_INVALID"},
                )
            object.__setattr__(self, "origin_feature", parse_feature_selector(self.origin_feature))
        for placement in self.feature_placements:
            placement.target.validate_mode("circular")
        if self.depth_tracks is not None and any(
            track.height is not None for track in self.depth_tracks
        ):
            raise ValidationError(
                "DepthTrackInput.height is available only for Linear diagrams."
            )
        _validate_mode_config_overrides(
            self.config_overrides,
            mode="circular",
        )
        if self.tracks is not None and not isinstance(
            self.tracks,
            CircularRequestTrackOptions,
        ):
            raise ValidationError(
                "tracks must be CircularRequestTrackOptions or None."
            )
        if self.output is not None and not isinstance(
            self.output,
            CircularOutputOptions,
        ):
            raise ValidationError(
                "output must be CircularOutputOptions or None."
            )
        _validate_sequence_elements(
            self.conservation_dataframes,
            field_name="conservation_dataframes",
            element_type=DataFrame,
        )
        _validate_sequence_elements(
            self.conservation_blast_files,
            field_name="conservation_blast_files",
            element_type=str,
        )
        object.__setattr__(
            self,
            "conservation_sequence_files",
            _ring_genome_files(self.conservation_sequence_files),
        )
        _validate_sequence_elements(
            self.conservation_labels,
            field_name="conservation_labels",
            element_type=str,
        )
        _validate_sequence_elements(
            self.conservation_colors,
            field_name="conservation_colors",
            element_type=str,
        )
        if self.conservation_table_file is not None:
            if (
                not isinstance(self.conservation_table_file, str)
                or not self.conservation_table_file.strip()
            ):
                raise ValidationError(
                    "conservation_table_file must be a non-empty string or None."
                )
            if any(
                value is not None
                for value in (
                    self.conservation_blast_files,
                    self.conservation_sequence_files,
                    self.conservation_dataframes,
                    self.conservation_labels,
                    self.conservation_colors,
                    self.conservation_losat_gencodes,
                    self.conservation_search_results,
                )
            ):
                raise ValidationError(
                    "conservation_table_file cannot be combined with direct "
                    "Circular comparison inputs."
                )
            object.__setattr__(
                self,
                "conservation_table_file",
                self.conservation_table_file.strip(),
            )
        object.__setattr__(
            self,
            "conservation_reference",
            normalize_conservation_reference(self.conservation_reference),
        )
        for field_name in ("conservation_ring_width", "conservation_ring_gap"):
            object.__setattr__(
                self,
                field_name,
                _validate_positive_real(
                    getattr(self, field_name),
                    field_name=field_name,
                ),
            )

        _validate_sequence_elements(
            self.conservation_search_results,
            field_name="conservation_search_results",
            element_type=ConservationSearchResult,
        )
        if self.conservation_search_results is not None and any(
            value is not None
            for value in (self.conservation_blast_files, self.conservation_dataframes)
        ):
            raise ValidationError(
                "conservation_search_results cannot be combined with "
                "conservation_blast_files or conservation_dataframes.",
                diagnostic={"code": "COMPARISON_INPUT", "field": "conservation_search_results"},
            )
        self._validate_ring_losat()

    @property
    def conservation_genome_files(self) -> tuple[RingGenomeFiles, ...]:
        """The comparison genome files of each ring (``conservation_sequence_files`` as normalized)."""

        # __post_init__ stored the value of _ring_genome_files.
        return cast("tuple[RingGenomeFiles, ...]", self.conservation_sequence_files or ())

    def _validate_ring_losat(self) -> None:
        """Circular LOSATN / TLOSATX ring intent (design 3.3, 3.4)."""

        search = self.losat_search
        gencodes = self.conservation_losat_gencodes
        if gencodes is not None:
            if isinstance(gencodes, (str, bytes)) or not isinstance(gencodes, Sequence):
                raise ValidationError(
                    "conservation_losat_gencodes must be a sequence of positive integers.",
                    diagnostic={"code": "COMPARISON_INPUT", "field": "conservation_losat_gencodes"},
                )
            object.__setattr__(
                self,
                "conservation_losat_gencodes",
                tuple(
                    _validate_positive_int(value, field_name="conservation_losat_gencodes")
                    for value in gencodes
                ),
            )
            gencodes = self.conservation_losat_gencodes
        if search is None:
            if gencodes is not None:
                raise ValidationError(
                    "conservation_losat_gencodes requires losat_search with program 'tlosatx'.",
                    diagnostic={
                        "code": "COMPARISON_INPUT",
                        "reason": "LOSAT_OPTION_PROGRAM",
                        "field": "conservation_losat_gencodes",
                    },
                )
            return
        if not isinstance(search, LosatSearchOptions):
            raise ValidationError(
                "losat_search must be LosatSearchOptions or None.",
                diagnostic={"code": "COMPARISON_INPUT", "field": "losat_search"},
            )
        if search.program not in NUCLEOTIDE_LOSAT_PROGRAMS:
            raise ValidationError(
                "Circular similarity rings run LOSATN or TLOSATX; "
                f"{search.program} is not available for rings.",
                diagnostic={
                    "code": "COMPARISON_INPUT",
                    "reason": "RING_LOSAT_PROGRAM",
                    "field": "program",
                    "program": search.program,
                },
            )
        if search.pairs is not None:
            raise ValidationError(
                "Circular rings compare each comparison genome with the reference "
                "file; losat_search.pairs applies to Linear diagrams only.",
                diagnostic={"code": "COMPARISON_INPUT", "reason": "RING_LOSAT_INPUT", "field": "pairs"},
            )
        if len(tuple(search.record_gencodes)) > 1:
            raise ValidationError(
                "A Circular ring search takes one reference translation table "
                f"(losat_search.record_gencodes); got {len(tuple(search.record_gencodes))}.",
                diagnostic={"code": "COMPARISON_INPUT", "field": "reference_gencode"},
            )
        if gencodes is not None and search.program != "tlosatx":
            raise ValidationError(
                "conservation_losat_gencodes applies to TLOSATX rings only.",
                diagnostic={
                    "code": "COMPARISON_INPUT",
                    "reason": "LOSAT_OPTION_PROGRAM",
                    "field": "conservation_losat_gencodes",
                    "program": search.program,
                },
            )
        # A TLOSATX ring's tables, checked once the search is known to read them (as Linear checks its program first).
        for value in gencodes or ():
            _validate_genetic_code(value, field_name="conservation_losat_gencodes")

        def ring_input_error(message: str, field_name: str) -> ValidationError:
            return ValidationError(
                message,
                diagnostic={
                    "code": "COMPARISON_INPUT",
                    "reason": "RING_LOSAT_INPUT",
                    "field": field_name,
                },
            )

        for field_name in (
            "conservation_blast_files",
            "conservation_dataframes",
            "conservation_search_results",
        ):
            if getattr(self, field_name) is not None:
                raise ring_input_error(
                    f"{field_name} cannot be combined with a ring LOSAT search; the "
                    "search produces the ring rows from conservation_sequence_files.",
                    field_name,
                )
        if self.conservation_reference == "query":
            raise ring_input_error(
                "A ring LOSAT search uses the reference file as the subject; "
                "conservation_reference must be 'auto' or 'subject'.",
                "conservation_reference",
            )
        if self.conservation_table_file is not None:
            return
        sequences = self.conservation_genome_files
        if not sequences or any(not files for files in sequences):
            raise ring_input_error(
                "A ring LOSAT search needs a comparison genome (one or more sequence "
                "files) for every ring (conservation_sequence_files).",
                "conservation_sequence_files",
            )
        for field_name in ("conservation_labels", "conservation_colors"):
            values = getattr(self, field_name)
            if values is not None and len(tuple(values)) != len(sequences):
                raise ring_input_error(
                    f"{field_name} must give one value per comparison genome "
                    f"({len(sequences)}); got {len(tuple(values))}.",
                    field_name,
                )
        if gencodes is not None and len(gencodes) not in {1, len(sequences)}:
            raise ring_input_error(
                "conservation_losat_gencodes must give one translation table for all "
                f"rings or one per comparison genome ({len(sequences)}); got "
                f"{len(gencodes)}.",
                "conservation_losat_gencodes",
            )


@dataclass(frozen=True)
class LinearWrapTrackOrder:
    """A track order whose layout the record lengths decide: its slots under each layout, and the axis index.

    Which slots are valid at that axis index depends on the layout, so they are checked when one is chosen.
    """

    slots_when_cut: Sequence[LinearTrackSlot]
    slots_when_not_cut: Sequence[LinearTrackSlot]
    axis_index: int | None = None

    def tracks(self, *, cut: bool) -> LinearRequestTrackOptions:
        return LinearRequestTrackOptions(self.slots_when_cut if cut else self.slots_when_not_cut, self.axis_index)


@dataclass(frozen=True)
class LinearWrapDefaults:
    """What a request that asks to wrap draws with if a record is cut, for the planner to apply then.

    It holds the leaves and the track order the request left to the wrap defaults, so that "left unset" survives until
    the record lengths are known. The planner consumes it; a Session stores what was drawn, never this.
    """

    config_overrides: Mapping[str, object]
    track_order: LinearWrapTrackOrder | None = None


@dataclass(frozen=True)
class LinearDiagramOptions(_ModeDiagramOptions):
    """Options accepted by a Linear typed request.

    ``auto_orient`` reverse-complements records from their nucleotide hits
    (:func:`gbdraw.linear_comparison.auto_orient_reversed_records`).

    ``anchor_feature`` aligns the records at the start as drawn (its 5' base
    when it reads rightward as drawn, else its 3' base) of the feature it
    selects in each record (``key=value``, exact; a string is
    parsed with :func:`gbdraw.annotations.models.parse_feature_selector`).
    The first record that has the feature keeps its place
    (:func:`gbdraw.api.record_planning.project_anchor_feature_starts`). The
    x of each record it moves replaces that record's own x, explicit
    ``LinearMultiRecordOptions.record_translations`` included, as Similarity
    alignment does; the y is kept.
    """

    tracks: LinearRequestTrackOptions | None = None
    output: LinearOutputOptions | None = None
    depth_track_heights: Sequence[float | str | None] | None = None
    blast_files: Sequence[str] | None = None
    linear_comparisons: Sequence[LinearComparison] | None = None
    protein_comparisons: Sequence[DataFrame] | None = None
    orthogroups: OrthogroupResult | OrthogroupGraphResult | None = None
    losat_search: LosatSearchOptions | None = None
    pairwise_match_style: Literal["ribbon", "curve"] = "ribbon"
    collinearity_blocks: (
        CollinearityResult | Sequence[CollinearityBlock] | None
    ) = None
    collinearity_params: LosslessCollinearityParameters | None = None
    collinearity_unit_mode: CollinearityUnitMode | str = "auto"
    collinearity_anchor_mode: CollinearityAnchorMode | str = "rbh"
    collinearity_search_scope: CollinearitySearchScope | str = "adjacent"
    collinearity_color_mode: CollinearityColorMode | str = "orientation"
    orthogroup_membership_mode: Literal[
        "anchor_core_v1"
    ] | str = "anchor_core_v1"
    collinear_infer_orthogroups: bool = False
    collinear_max_paralog_links_per_orthogroup: int = 2
    comparison_table_file: str | None = None
    wrap_defaults: LinearWrapDefaults | None = None
    auto_orient: bool = False
    anchor_feature: FeatureSelector | str | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        if not isinstance(self.auto_orient, bool):
            raise ValidationError(
                "auto_orient must be a boolean.", diagnostic={"code": "INPUT_INVALID"}
            )
        if self.anchor_feature is not None:
            if not isinstance(self.anchor_feature, (FeatureSelector, str)):
                raise ValidationError(
                    "anchor_feature must be a FeatureSelector, a key=value string, or None.",
                    diagnostic={"code": "INPUT_INVALID"},
                )
            try:
                selector = parse_feature_selector(self.anchor_feature)
            except ValidationError as exc:
                raise ValidationError(
                    f"anchor_feature: {exc}",
                    diagnostic={"code": "INPUT_INVALID", "field": "anchor_feature", "reason": "REQUIRED"},
                ) from exc
            object.__setattr__(self, "anchor_feature", selector)
        for placement in self.feature_placements:
            placement.target.validate_mode("linear")
        _validate_mode_config_overrides(
            self.config_overrides,
            mode="linear",
        )
        if self.tracks is not None and not isinstance(
            self.tracks,
            LinearRequestTrackOptions,
        ):
            raise ValidationError(
                "tracks must be LinearRequestTrackOptions or None."
            )
        if self.output is not None and not isinstance(
            self.output,
            LinearOutputOptions,
        ):
            raise ValidationError(
                "output must be LinearOutputOptions or None."
            )
        _validate_sequence_elements(
            self.linear_comparisons,
            field_name="linear_comparisons",
            element_type=LinearComparison,
        )
        if self.comparison_table_file is not None:
            if (
                not isinstance(self.comparison_table_file, str)
                or not self.comparison_table_file.strip()
            ):
                raise ValidationError(
                    "comparison_table_file must be a non-empty string or None."
                )
            if self.blast_files is not None or self.linear_comparisons is not None:
                raise ValidationError(
                    "comparison_table_file cannot be combined with blast_files or "
                    "linear_comparisons."
                )
            object.__setattr__(
                self,
                "comparison_table_file",
                self.comparison_table_file.strip(),
            )
        _validate_sequence_elements(
            self.protein_comparisons,
            field_name="protein_comparisons",
            element_type=DataFrame,
        )
        if self.collinearity_params is not None and not isinstance(
            self.collinearity_params,
            LosslessCollinearityParameters,
        ):
            raise ValidationError(
                "collinearity_params has an unsupported type."
            )
        if self.collinearity_params is not None:
            self.collinearity_params.validate()
        object.__setattr__(
            self,
            "pairwise_match_style",
            normalize_pairwise_match_style(self.pairwise_match_style),
        )
        if self.losat_search is not None and not isinstance(
            self.losat_search,
            LosatSearchOptions,
        ):
            raise ValidationError(
                "losat_search must be LosatSearchOptions or None.",
                diagnostic={"code": "COMPARISON_INPUT"},
            )
        search = self.losat_search
        if search is not None and search.program == "losatp" and search.losatp_mode == "none":
            _require_pairwise_match_extent(search.losatp_match_extent, stored_protein_result_mode(self))
        object.__setattr__(
            self,
            "collinearity_unit_mode",
            normalize_collinearity_unit_mode(str(self.collinearity_unit_mode)),
        )
        object.__setattr__(
            self,
            "collinearity_anchor_mode",
            normalize_collinearity_anchor_mode(str(self.collinearity_anchor_mode)),
        )
        object.__setattr__(
            self,
            "collinearity_search_scope",
            normalize_collinearity_search_scope(
                str(self.collinearity_search_scope)
            ),
        )
        object.__setattr__(
            self,
            "collinearity_color_mode",
            normalize_collinearity_color_mode(str(self.collinearity_color_mode)),
        )
        object.__setattr__(
            self,
            "orthogroup_membership_mode",
            normalize_orthogroup_membership_mode(
                str(self.orthogroup_membership_mode)
            ),
        )
        if not isinstance(self.collinear_infer_orthogroups, bool):
            raise ValidationError("collinear_infer_orthogroups must be a boolean")
        object.__setattr__(
            self,
            "collinear_max_paralog_links_per_orthogroup",
            _validate_positive_int(
                self.collinear_max_paralog_links_per_orthogroup,
                field_name="collinear_max_paralog_links_per_orthogroup",
            ),
        )


def _given_thresholds(
    options: CircularDiagramOptions | LinearDiagramOptions,
    defaults: ComparisonThresholds,
) -> ComparisonThresholds:
    """The thresholds ``options`` give, with those of ``defaults`` for the ones left unset."""

    return ComparisonThresholds(
        evalue=defaults.evalue if options.evalue is None else options.evalue,
        bitscore=defaults.bitscore if options.bitscore is None else options.bitscore,
        identity=defaults.identity if options.identity is None else options.identity,
        alignment_length=defaults.alignment_length if options.alignment_length is None else options.alignment_length,
    )


def _resolve_options_for_mode(
    options: CircularDiagramOptions | LinearDiagramOptions,
    *,
    mode: DiagramMode,
    one_circle: bool = False,
) -> CircularDiagramOptions | LinearDiagramOptions:
    profile = get_mode_profile(mode)
    thresholds = _given_thresholds(options, profile.comparison)
    config_overrides = options.config_overrides
    if options.config is None:
        config_overrides = resolve_mode_profile_overrides(mode, config_overrides, one_circle=one_circle)

    return replace(
        options,
        config_overrides=config_overrides,
        selected_features_set=(
            profile.feature_types
            if options.selected_features_set is None
            else options.selected_features_set
        ),
        evalue=thresholds.evalue,
        bitscore=thresholds.bitscore,
        identity=thresholds.identity,
        alignment_length=thresholds.alignment_length,
    )


def resolve_circular_diagram_options(
    options: CircularDiagramOptions,
    *,
    one_circle: bool = False,
) -> CircularDiagramOptions:
    """Resolve omitted Circular request values through the Circular profile (``one_circle``: for records drawn
    one after another on one circle). Ribbons without thresholds take the given ones and the Linear profile's: only
    here can a given threshold be told from a Circular default."""

    if not isinstance(options, CircularDiagramOptions):
        raise ValidationError("options must be CircularDiagramOptions.")
    ribbons = options.ribbons
    if ribbons is not None and ribbons.thresholds is None:
        thresholds = _given_thresholds(options, get_mode_profile("linear").comparison)
        options = replace(options, ribbons=replace(ribbons, thresholds=thresholds))
    return cast(
        CircularDiagramOptions,
        _resolve_options_for_mode(options, mode="circular", one_circle=one_circle),
    )


# Each input of the options several records on one circle do not draw, by field: its kind and how
# :func:`one_circle_omissions` names it, in this order ("each": every source it gives; "rings without a table": the
# sequences of each ring that no table draws; None: a setting of those inputs, or the region annotations, which are
# named by their resolved sets). :func:`drawn_on_one_circle` clears them all, :func:`without_depth_inputs` those of
# depth. A depth, conservation or annotation field not here is a setting one circle keeps.
_OneCircleNaming = Literal["each", "rings without a table"]


class _OneCircleInputs(TypedDict, total=False):
    """Each such field, annotated with (its kind, how it is named); set to None it clears the input, and mypy checks
    in :func:`dataclasses.replace` that each field takes None."""

    annotations: Annotated[None, ("regions", None)]
    depth_tracks: Annotated[None, ("depth", "each")]
    depth_table: Annotated[None, ("depth", "each")]
    depth_file: Annotated[None, ("depth", "each")]
    depth_tables: Annotated[None, ("depth", "each")]
    depth_files: Annotated[None, ("depth", "each")]
    depth_track_tables: Annotated[None, ("depth", "each")]
    depth_track_files: Annotated[None, ("depth", "each")]
    depth_track_labels: Annotated[None, ("depth", None)]
    depth_track_colors: Annotated[None, ("depth", None)]
    depth_track_large_tick_intervals: Annotated[None, ("depth", None)]
    depth_track_small_tick_intervals: Annotated[None, ("depth", None)]
    depth_track_tick_font_sizes: Annotated[None, ("depth", None)]
    conservation_blast_files: Annotated[None, ("conservation", "each")]
    conservation_dataframes: Annotated[None, ("conservation", "each")]
    conservation_sequence_files: Annotated[None, ("conservation", "rings without a table")]
    conservation_table_file: Annotated[None, ("conservation", "each")]
    conservation_search_results: Annotated[None, ("conservation", "each")]
    conservation_labels: Annotated[None, ("conservation", None)]
    conservation_colors: Annotated[None, ("conservation", None)]
    losat_search: Annotated[None, ("conservation", None)]
    conservation_losat_gencodes: Annotated[None, ("conservation", None)]


_ONE_CIRCLE_INPUT_FIELDS: Mapping[str, tuple[OneCircleRefusedInput, _OneCircleNaming | None]] = MappingProxyType({
    name: hint.__metadata__[0] for name, hint in get_type_hints(_OneCircleInputs, include_extras=True).items()
})


def _cleared(kinds: frozenset[OneCircleRefusedInput]) -> _OneCircleInputs:
    """The fields of ``_ONE_CIRCLE_INPUT_FIELDS`` of ``kinds``, each set to None, for :func:`dataclasses.replace`."""

    cleared = {name: None for name, (kind, _naming) in _ONE_CIRCLE_INPUT_FIELDS.items() if kind in kinds}
    return cast(_OneCircleInputs, cleared)


def without_depth_inputs(options: CircularDiagramOptions) -> CircularDiagramOptions:
    """``options`` without depth sources: a batch plan normalized them once, or one circle does not draw them."""

    return replace(options, **_cleared(frozenset({"depth"})))


# The slot renderer that draws each input several records on one circle do not draw (``ONE_CIRCLE_REFUSALS``).
_ONE_CIRCLE_LEFT_OUT_RENDERERS: Mapping[str, OneCircleRefusedInput] = MappingProxyType({
    "depth": "depth", "sequence_conservation": "conservation", "annotations": "regions",
})


def _one_circle_drawn_tracks(tracks: CircularRequestTrackOptions | None) -> CircularRequestTrackOptions | None:
    """``tracks`` without the slots one circle does not draw, the Axis kept between the same slots."""

    if tracks is None or tracks.circular_track_slots is None:
        return tracks
    given = list(tracks.circular_track_slots)
    left_out = [
        slot.renderer in _ONE_CIRCLE_LEFT_OUT_RENDERERS for slot in parse_circular_track_slots(given)
    ]
    if not any(left_out):
        return tracks
    axis = tracks.circular_track_axis_index
    return replace(
        tracks,
        circular_track_slots=[slot for slot, out in zip(given, left_out, strict=True) if not out],
        circular_track_axis_index=None if axis is None else axis - sum(left_out[:axis]),
    )


def drawn_on_one_circle(options: CircularDiagramOptions) -> CircularDiagramOptions:
    """What several records on one circle draw of ``options``: no depth, conservation ring or region annotation, nor
    the slots that would draw them. :func:`one_circle_omissions` names what this leaves out."""

    return replace(
        options,
        **_cleared(frozenset({"depth", "conservation", "regions"})),
        tracks=_one_circle_drawn_tracks(options.tracks),
    )


def _given_sources(given: object) -> list[object]:
    """Each source ``given`` holds: a table or a file, every one of a list (of lists), a depth track's, and a search
    result's name."""

    if isinstance(given, DepthTrackInput):
        return _given_sources(given.source)
    if isinstance(given, ConservationSearchResult):
        return [given.name]
    if isinstance(given, Sequence) and not isinstance(given, (str, bytes, DataFrame)):
        return [source for item in given for source in _given_sources(item)]
    return [given]


def _named_sources(sources: Sequence[object], table_noun: str, file_names: Mapping[str, str]) -> list[str]:
    """The name of each source: the name a file was given as (:func:`given_file_name` of ``file_names``), or
    ``"<table_noun> N"`` for the Nth table given in memory."""

    names: list[str] = []
    tables = 0
    for source in sources:
        if isinstance(source, DataFrame):
            tables += 1
            names.append(f"{table_noun} {tables}")
        elif source is not None:
            names.append(given_file_name(file_names, str(source)))
    return names


def one_circle_omissions(
    options: CircularDiagramOptions,
    annotations: ResolvedAnnotationBundle | None,
    file_names: Mapping[str, str] | None = None,
) -> tuple[OneCircleOmission, ...]:
    """The inputs of ``options`` that several records on one circle do not draw (:func:`drawn_on_one_circle`): each
    region annotation set of ``annotations`` that holds annotations, and each depth and conservation source, once,
    in the order of ``_ONE_CIRCLE_INPUT_FIELDS``; a file is named by the name the request's ``file_names`` give it."""

    # The Nth sequence list belongs to the Nth ring: a ring with a table is named by it alone.
    rings_with_a_table = len(options.conservation_blast_files or ()) + len(options.conservation_dataframes or ())
    sources: dict[OneCircleRefusedInput, list[object]] = {"depth": [], "conservation": []}
    for name, (kind, naming) in _ONE_CIRCLE_INPUT_FIELDS.items():
        given = getattr(options, name)
        if naming == "rings without a table":
            given = list(given or ())[rings_with_a_table:]
        if naming is not None:
            sources[kind].extend(_given_sources(given))
    named: dict[tuple[OneCircleRefusedInput, str], None] = {}
    for set_id in annotation_sets_with_annotations(annotations) if annotations is not None else ():
        named[("regions", set_id)] = None
    for kind, table_noun in (("depth", "depth table"), ("conservation", "conservation table")):
        for source_name in _named_sources(sources[kind], table_noun, file_names or {}):
            named[(kind, source_name)] = None
    return tuple(OneCircleOmission(kind, name) for kind, name in named)


def resolve_linear_diagram_options(
    options: LinearDiagramOptions,
) -> LinearDiagramOptions:
    """Resolve omitted Linear request values through the Linear profile."""

    if not isinstance(options, LinearDiagramOptions):
        raise ValidationError("options must be LinearDiagramOptions.")
    resolved = cast(
        LinearDiagramOptions,
        _resolve_options_for_mode(options, mode="linear"),
    )
    if options.config is not None or options.wrap_defaults is not None:
        return resolved
    # Only the request's own overrides say what it left unset; a built config cannot.
    defaults = linear_wrap_default_overrides(options.config_overrides)
    return resolved if defaults is None else replace(resolved, wrap_defaults=LinearWrapDefaults(defaults))


__all__ = [
    "CircularDiagramOptions",
    "CircularMultiRecordOptions",
    "CircularOutputOptions",
    "CircularRecordOrder",
    "CircularRecordOrderOptions",
    "CircularRequestTrackOptions",
    "CircularRibbonOptions",
    "CircularTrackOptions",
    "LinearMultiRecordOptions",
    "LinearRecordTranslation",
    "LinearDiagramOptions",
    "LinearOutputOptions",
    "LinearRequestTrackOptions",
    "LinearWrapDefaults",
    "LinearWrapTrackOrder",
    "LinearTrackOptions",
    "LosatProgram",
    "LosatRuntimeOptions",
    "LosatSearchOptions",
    "LosatpMode",
    "AnnotationOptions",
    "ColorOptions",
    "DepthTrackInput",
    "resolve_circular_diagram_options",
    "resolve_linear_diagram_options",
]
