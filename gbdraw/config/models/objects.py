from __future__ import annotations

import math
from dataclasses import dataclass, field
from functools import partial
from numbers import Real
from types import MappingProxyType
from typing import Any, Literal, Mapping, Optional, TypeVar, get_args

from gbdraw.definition_line_styles import (
    normalize_definition_line_fill,
    normalize_definition_line_font_size,
    normalize_definition_line_font_weight,
)
from gbdraw.comparisons.identity_scale import (
    CIRCULAR_IDENTITY_SCALE_PATH,
    LINEAR_IDENTITY_SCALE_PATH,
    IdentityScale,
    identity_scale_from_config,
)
from gbdraw.core.numeric import UNSET_NUMBER_SPELLINGS, ascii_float, ascii_int, parse_ascii_finite_float
from gbdraw.exceptions import ValidationError

from .canvas import LEAF_VALIDATOR
from .common import ShortLongFloatConfig


PairwiseMatchStyle = Literal["ribbon", "curve"]
_PAIRWISE_MATCH_STYLES: tuple[PairwiseMatchStyle, ...] = ("ribbon", "curve")
GcContentMode = Literal["deviation", "percent"]
_GC_CONTENT_MODES: tuple[GcContentMode, ...] = ("deviation", "percent")
ScaleStyle = Literal["bar", "ruler"]
_SCALE_STYLES: tuple[ScaleStyle, ...] = ("bar", "ruler")
ArrowHeadLengthRatio = Literal["auto"] | float


def normalize_pairwise_match_style(value: Any) -> PairwiseMatchStyle:
    normalized = str(value if value is not None else "ribbon").strip().lower()
    if normalized not in _PAIRWISE_MATCH_STYLES:
        raise ValidationError("pairwise_match_style must be one of: ribbon, curve")
    return normalized


def _normalize_curve_tension(value: Any) -> float:
    tension = ascii_float(0.5 if value is None else value)
    if not math.isfinite(tension) or tension < 0.0 or tension > 1.0:
        raise ValidationError("curve_tension must be a finite number in [0.0, 1.0]")
    return tension


# How a depth or GC Percent axis is labelled: one ``[min–max]`` range label (the default, Owner 2026-11-08), or a
# number on each large tick that keeps one line apart from the others.
ScalarAxisLabelStyle = Literal["range", "numbered"]
SCALAR_AXIS_LABEL_STYLES: tuple[ScalarAxisLabelStyle, ...] = get_args(ScalarAxisLabelStyle)
DEFAULT_SCALAR_AXIS_LABELS: ScalarAxisLabelStyle = "range"


# How a numeric series (GC content, GC skew, depth) draws its values: the area between its line and its baseline,
# or the line alone.
SeriesStyle = Literal["area", "line"]
SERIES_STYLES: tuple[SeriesStyle, ...] = get_args(SeriesStyle)
# Where a series' area closes: ``auto`` (a deviation series: its mean; a series on an axis: 0 when the axis holds it,
# else the axis' lower end), the series' mean, or a value (held within the axis).
SeriesBaselineWord = Literal["auto", "mean"]
SeriesBaseline = SeriesBaselineWord | float
SERIES_BASELINE_WORDS: tuple[SeriesBaselineWord, ...] = get_args(SeriesBaselineWord)
# How a series draws and the value it is drawn from when it does not say.
DEFAULT_SERIES_STYLE: SeriesStyle = "area"
DEFAULT_SERIES_BASELINE: SeriesBaseline = "auto"

_Word = TypeVar("_Word", bound=str)


def _config_word(value: object, words: tuple[_Word, ...], *, path: str) -> _Word:
    """``value`` as one of ``words``, in any case; refused with the leaf's ``path`` otherwise."""

    normalized = str(value).strip().lower()
    for word in words:
        if normalized == word:
            return word
    raise ValidationError(
        f"{path} must be one of: {', '.join(words)}",
        diagnostic={"code": "INPUT_INVALID", "configPath": path},
    )


def parse_series_baseline(value: object) -> SeriesBaseline | None:
    """A series baseline as written in a config, an override or a CLI option: ``auto`` or ``mean`` in any case, or a
    finite number (as text too); None for anything else (a true/false value, infinity and NaN included)."""

    if isinstance(value, bool):
        return None
    if isinstance(value, Real):
        number = float(value)
        return number if math.isfinite(number) else None
    if not isinstance(value, str):
        return None
    text = value.strip().lower()
    for word in SERIES_BASELINE_WORDS:
        if text == word:
            return word
    return parse_ascii_finite_float(text)


GC_CONTENT_BASELINE_PATH = "objects.gc_content.baseline"
GC_SKEW_BASELINE_PATH = "objects.gc_skew.baseline"
# The numbers a GC content baseline (a percent, in both modes) and a GC skew baseline may be, by leaf: no value of
# the series lies outside them, so a baseline outside would draw the series as a flat line at one edge.
SERIES_BASELINE_BOUNDS: Mapping[str, tuple[float, float]] = MappingProxyType({
    GC_CONTENT_BASELINE_PATH: (0.0, 100.0),
    GC_SKEW_BASELINE_PATH: (-1.0, 1.0),
})


def series_baseline_rule(path: str) -> str:
    """What the baseline leaf ``path`` takes, in words, as its refusals say it."""

    lowest, highest = SERIES_BASELINE_BOUNDS[path]
    return f"auto, mean, or a number from {lowest:g} to {highest:g}"


def series_baseline_from_config(value: object, *, path: str) -> SeriesBaseline:
    """The one validator of a GC series' baseline leaf ``path``, for a config, an override and a CLI option alike: a
    word, or a number within the leaf's bounds (``SERIES_BASELINE_BOUNDS``)."""

    baseline = parse_series_baseline(value)
    lowest, highest = SERIES_BASELINE_BOUNDS[path]
    if baseline is None or (not isinstance(baseline, str) and not lowest <= baseline <= highest):
        raise ValidationError(
            f"{path} must be {series_baseline_rule(path)}; got {value!r}",
            diagnostic={"code": "INPUT_INVALID", "configPath": path},
        )
    return baseline


def describe_series_baseline_bounds() -> dict[str, dict[str, float]]:
    """The bounds of each GC series baseline leaf, by its config path: the Web's baseline number fields carry them
    (``SERIES_BASELINE_BOUNDS``, generated)."""

    return {path: {"min": lowest, "max": highest} for path, (lowest, highest) in SERIES_BASELINE_BOUNDS.items()}


def _normalize_gc_content_mode(value: Any) -> GcContentMode:
    normalized = str(value if value is not None else "deviation").strip().lower()
    if normalized not in _GC_CONTENT_MODES:
        raise ValidationError("gc_content_mode must be one of: deviation, percent")
    return normalized


def _normalize_scale_style(value: Any) -> ScaleStyle:
    normalized = str(value if value is not None else "bar").strip().lower()
    if normalized not in _SCALE_STYLES:
        raise ValidationError("scale_style must be one of: bar, ruler")
    return normalized


def _normalize_arrow_head_length_ratio(value: Any) -> ArrowHeadLengthRatio:
    if isinstance(value, str):
        if value.strip().lower() == "auto":
            return "auto"
        raise ValidationError(
            "arrow head_length_ratio must be 'auto' or a positive finite number"
        )
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValidationError(
            "arrow head_length_ratio must be 'auto' or a positive finite number"
        )
    parsed = float(value)
    if not math.isfinite(parsed) or parsed <= 0:
        raise ValidationError(
            "arrow head_length_ratio must be 'auto' or a positive finite number"
        )
    return parsed


def _normalize_arrow_shaft_width_ratio(value: Any) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValidationError(
            "arrow shaft_width_ratio must be a finite number in (0, 1]"
        )
    parsed = float(value)
    if not math.isfinite(parsed) or parsed <= 0 or parsed > 1:
        raise ValidationError(
            "arrow shaft_width_ratio must be a finite number in (0, 1]"
        )
    return parsed


@dataclass(frozen=True)
class ObjectsTextConfig:
    font_family: str

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsTextConfig":
        return cls(font_family=str(d["font_family"]))


@dataclass(frozen=True)
class ObjectsGcContentConfig:
    stroke_color: str
    stroke_width: float
    fill_opacity: float
    mode: GcContentMode
    min_percent: float | None
    max_percent: float | None
    show_axis: bool
    show_ticks: bool
    large_tick_interval: float | None
    small_tick_interval: float | None
    tick_font_size: float | None
    percent_background_color: str
    percent_background_opacity: float
    percent_border_color: str
    percent_border_width: float
    axis_labels: ScalarAxisLabelStyle = DEFAULT_SCALAR_AXIS_LABELS
    style: SeriesStyle = DEFAULT_SERIES_STYLE
    # The fill (an area) or the stroke (a line) of the part below the baseline; None: the series colour.
    negative_color: str | None = None
    baseline: SeriesBaseline = field(
        default=DEFAULT_SERIES_BASELINE,
        metadata={LEAF_VALIDATOR: partial(series_baseline_from_config, path=GC_CONTENT_BASELINE_PATH)},
    )

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsGcContentConfig":
        min_percent = _optional_gc_content_bound(d.get("min_percent", 0))
        max_percent = _optional_gc_content_bound(d.get("max_percent", 100))
        if min_percent is not None and max_percent is not None and min_percent > max_percent:
            raise ValidationError("gc_content_min_percent must be <= gc_content_max_percent")
        return cls(
            stroke_color=str(d["stroke_color"]),
            stroke_width=ascii_float(d["stroke_width"]),
            fill_opacity=ascii_float(d["fill_opacity"]),
            mode=_normalize_gc_content_mode(d.get("mode", "deviation")),
            min_percent=min_percent,
            max_percent=max_percent,
            show_axis=_bool_from_config(d.get("show_axis", True), default=True),
            show_ticks=_bool_from_config(d.get("show_ticks", True), default=True),
            large_tick_interval=_optional_gc_content_positive(d.get("large_tick_interval", 20)),
            small_tick_interval=_optional_gc_content_positive(d.get("small_tick_interval", None)),
            tick_font_size=_optional_gc_content_positive(d.get("tick_font_size", None)),
            axis_labels=_config_word(
                d.get("axis_labels", DEFAULT_SCALAR_AXIS_LABELS), SCALAR_AXIS_LABEL_STYLES, path="objects.gc_content.axis_labels"
            ),
            style=_config_word(d.get("style", DEFAULT_SERIES_STYLE), SERIES_STYLES, path="objects.gc_content.style"),
            negative_color=None if d.get("negative_color") is None else str(d["negative_color"]),
            baseline=series_baseline_from_config(d.get("baseline", DEFAULT_SERIES_BASELINE), path=GC_CONTENT_BASELINE_PATH),
            percent_background_color=str(d.get("percent_background_color", "#e5e5e5")),
            percent_background_opacity=_gc_content_opacity(d.get("percent_background_opacity", 1.0)),
            percent_border_color=str(d.get("percent_border_color", "#4b5563")),
            percent_border_width=_gc_content_nonnegative_float(d.get("percent_border_width", 0.8)),
        )


@dataclass(frozen=True)
class ObjectsGcSkewConfig:
    stroke_color: str
    stroke_width: float
    fill_opacity: float
    style: SeriesStyle = DEFAULT_SERIES_STYLE
    baseline: SeriesBaseline = field(
        default=DEFAULT_SERIES_BASELINE,
        metadata={LEAF_VALIDATOR: partial(series_baseline_from_config, path=GC_SKEW_BASELINE_PATH)},
    )

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsGcSkewConfig":
        return cls(
            stroke_color=str(d["stroke_color"]),
            stroke_width=ascii_float(d["stroke_width"]),
            fill_opacity=ascii_float(d["fill_opacity"]),
            style=_config_word(d.get("style", DEFAULT_SERIES_STYLE), SERIES_STYLES, path="objects.gc_skew.style"),
            baseline=series_baseline_from_config(d.get("baseline", DEFAULT_SERIES_BASELINE), path=GC_SKEW_BASELINE_PATH),
        )


def _optional_depth_bound(value: Any) -> float | None:
    if value is None:
        return None
    if isinstance(value, str):
        normalized = value.strip().lower()
        if normalized in UNSET_NUMBER_SPELLINGS:
            return None
        return ascii_float(normalized)
    return ascii_float(value)


def _optional_gc_content_bound(value: Any) -> float | None:
    if value is None:
        return None
    if isinstance(value, str):
        normalized = value.strip().lower()
        if normalized in UNSET_NUMBER_SPELLINGS:
            return None
        value = normalized
    parsed = ascii_float(value)
    if not math.isfinite(parsed):
        raise ValidationError("gc_content_min_percent/gc_content_max_percent must be finite numbers")
    return parsed


def _optional_gc_content_positive(value: Any) -> float | None:
    if value is None:
        return None
    if isinstance(value, str):
        normalized = value.strip().lower()
        if normalized in UNSET_NUMBER_SPELLINGS:
            return None
        value = normalized
    parsed = ascii_float(value)
    if not math.isfinite(parsed) or parsed <= 0:
        raise ValidationError("gc_content tick intervals and tick_font_size must be positive finite numbers")
    return parsed


def _gc_content_opacity(value: Any) -> float:
    parsed = ascii_float(value)
    if not math.isfinite(parsed) or parsed < 0.0 or parsed > 1.0:
        raise ValidationError("gc_content_percent_background_opacity must be a finite number in [0.0, 1.0]")
    return parsed


def _gc_content_nonnegative_float(value: Any) -> float:
    parsed = ascii_float(value)
    if not math.isfinite(parsed) or parsed < 0.0:
        raise ValidationError("gc_content_percent_border_width must be a finite non-negative number")
    return parsed


def _bool_from_config(value: Any, *, default: bool) -> bool:
    if value is None:
        return default
    if isinstance(value, str):
        normalized = value.strip().lower()
        if normalized in {"false", "0", "no", "off"}:
            return False
        if normalized in {"true", "1", "yes", "on"}:
            return True
    return bool(value)


@dataclass(frozen=True)
class ObjectsDepthConfig:
    fill_color: str
    stroke_color: str
    stroke_width: float
    fill_opacity: float
    normalize: bool
    min_depth: float | None
    max_depth: float | None
    show_axis: bool
    show_ticks: bool
    large_tick_interval: float | None
    small_tick_interval: float | None
    tick_font_size: float | None
    share_axis: bool
    axis_labels: ScalarAxisLabelStyle = DEFAULT_SCALAR_AXIS_LABELS

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsDepthConfig":
        legacy_tick_interval = _optional_depth_bound(d.get("tick_interval", None))
        large_tick_interval = _optional_depth_bound(d.get("large_tick_interval", None))
        if large_tick_interval is None:
            large_tick_interval = legacy_tick_interval
        return cls(
            fill_color=str(d.get("fill_color", "#4A90E2")),
            stroke_color=str(d.get("stroke_color", "none")),
            stroke_width=ascii_float(d.get("stroke_width", 0)),
            fill_opacity=ascii_float(d.get("fill_opacity", 0.8)),
            normalize=_bool_from_config(d.get("normalize", False), default=False),
            min_depth=_optional_depth_bound(d.get("min_depth", None)),
            max_depth=_optional_depth_bound(d.get("max_depth", None)),
            show_axis=_bool_from_config(d.get("show_axis", True), default=True),
            show_ticks=_bool_from_config(d.get("show_ticks", True), default=True),
            large_tick_interval=large_tick_interval,
            small_tick_interval=_optional_depth_bound(d.get("small_tick_interval", None)),
            tick_font_size=_optional_depth_bound(d.get("tick_font_size", None)),
            share_axis=_bool_from_config(d.get("share_axis", False), default=False),
            axis_labels=_config_word(
                d.get("axis_labels", DEFAULT_SCALAR_AXIS_LABELS), SCALAR_AXIS_LABEL_STYLES, path="objects.depth.axis_labels"
            ),
        )


@dataclass(frozen=True)
class ObjectsBlastMatchConfig:
    fill_opacity: float
    stroke_color: str
    stroke_width: float
    style: PairwiseMatchStyle | str
    curve_tension: float
    # A fixed identity colour scale; None colours from the identity threshold to 100%.
    identity_scale: IdentityScale | None = field(
        default=None, metadata={LEAF_VALIDATOR: partial(identity_scale_from_config, path=LINEAR_IDENTITY_SCALE_PATH)}
    )

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsBlastMatchConfig":
        return cls(
            fill_opacity=ascii_float(d["fill_opacity"]),
            stroke_color=str(d["stroke_color"]),
            stroke_width=ascii_float(d["stroke_width"]),
            style=normalize_pairwise_match_style(d.get("style", "ribbon")),
            curve_tension=_normalize_curve_tension(d.get("curve_tension", 0.5)),
            identity_scale=identity_scale_from_config(d.get("identity_scale"), path=LINEAR_IDENTITY_SCALE_PATH),
        )


def _optional_auto_positive_float(value: Any, *, field_name: str) -> float | None:
    if value is None:
        return None
    if isinstance(value, str):
        normalized = value.strip().lower()
        if normalized in UNSET_NUMBER_SPELLINGS:
            return None
        value = normalized
    parsed = ascii_float(value)
    if not math.isfinite(parsed) or parsed <= 0:
        raise ValidationError(f"{field_name} must be a positive finite number or auto")
    return parsed


def _normalize_conservation_reference(value: Any) -> str:
    normalized = str(value if value is not None else "auto").strip().lower()
    if normalized not in {"query", "subject", "auto"}:
        raise ValidationError("conservation reference must be one of: query, subject, auto")
    return normalized


CONSERVATION_COLOR_SCHEME_PATH = "objects.conservation.color_scheme"
# The colour schemes of the rings without a colour of their own (PD-OI-110): the one owner of their names. The
# colours are ``gbdraw.analysis.conservation.CONSERVATION_COLOR_SCHEMES``; the CLI choices are these names.
ConservationColorScheme = Literal["same", "ten", "per_five"]
CONSERVATION_COLOR_SCHEME_NAMES: tuple[ConservationColorScheme, ...] = get_args(ConservationColorScheme)


def _normalize_conservation_color_scheme(value: Any) -> ConservationColorScheme:
    """The colour scheme of the rings without a colour of their own (PD-OI-110)."""

    for scheme in CONSERVATION_COLOR_SCHEME_NAMES:
        if value == scheme:
            return scheme
    raise ValidationError(
        f"{CONSERVATION_COLOR_SCHEME_PATH} must be one of: {', '.join(CONSERVATION_COLOR_SCHEME_NAMES)}",
        diagnostic={"code": "INPUT_INVALID", "configPath": CONSERVATION_COLOR_SCHEME_PATH},
    )


@dataclass(frozen=True)
class ObjectsConservationConfig:
    fill_opacity: float
    stroke_color: str
    stroke_width: float
    min_color: str
    max_color: str
    background_color: str
    background_opacity: float
    show_background: bool
    ring_width: float | None
    ring_gap: float | None
    reference: str
    color_scheme: ConservationColorScheme = "same"
    # A fixed identity colour scale; None colours from the identity threshold to 100%.
    identity_scale: IdentityScale | None = field(
        default=None, metadata={LEAF_VALIDATOR: partial(identity_scale_from_config, path=CIRCULAR_IDENTITY_SCALE_PATH)}
    )

    def __post_init__(self) -> None:
        _normalize_conservation_color_scheme(self.color_scheme)

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsConservationConfig":
        return cls(
            fill_opacity=ascii_float(d.get("fill_opacity", 1.0)),
            stroke_color=str(d.get("stroke_color", "none")),
            stroke_width=ascii_float(d.get("stroke_width", 0)),
            min_color=str(d.get("min_color", "#f0f1f5")),
            max_color=str(d.get("max_color", "#8b9cc1")),
            background_color=str(d.get("background_color", "#f2f2f2")),
            background_opacity=ascii_float(d.get("background_opacity", 0.35)),
            show_background=_bool_from_config(d.get("show_background", True), default=True),
            ring_width=_optional_auto_positive_float(d.get("ring_width", None), field_name="conservation ring_width"),
            ring_gap=_optional_auto_positive_float(d.get("ring_gap", None), field_name="conservation ring_gap"),
            reference=_normalize_conservation_reference(d.get("reference", "auto")),
            color_scheme=_normalize_conservation_color_scheme(d.get("color_scheme", "same")),
            identity_scale=identity_scale_from_config(d.get("identity_scale"), path=CIRCULAR_IDENTITY_SCALE_PATH),
        )


@dataclass(frozen=True)
class ObjectsFeaturesArrowGeometryConfig:
    head_length_ratio: ArrowHeadLengthRatio
    shaft_width_ratio: float

    @classmethod
    def from_dict(
        cls,
        d: Mapping[str, Any],
    ) -> "ObjectsFeaturesArrowGeometryConfig":
        return cls(
            head_length_ratio=_normalize_arrow_head_length_ratio(
                d.get("head_length_ratio", "auto")
            ),
            shaft_width_ratio=_normalize_arrow_shaft_width_ratio(
                d.get("shaft_width_ratio", 1.0)
            ),
        )


@dataclass(frozen=True)
class ObjectsFeaturesConfig:
    features_drawn: list[str]
    block_stroke_color: str
    line_stroke_color: str
    font_weight: str
    block_stroke_width: ShortLongFloatConfig
    line_stroke_width: ShortLongFloatConfig
    arrow_geometry: ObjectsFeaturesArrowGeometryConfig

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsFeaturesConfig":
        return cls(
            features_drawn=list(d.get("features_drawn", [])),
            block_stroke_color=str(d["block_stroke_color"]),
            line_stroke_color=str(d["line_stroke_color"]),
            font_weight=str(d.get("font_weight", "normal")),
            block_stroke_width=ShortLongFloatConfig.from_dict(d["block_stroke_width"]),
            line_stroke_width=ShortLongFloatConfig.from_dict(d["line_stroke_width"]),
            arrow_geometry=ObjectsFeaturesArrowGeometryConfig.from_dict(
                d.get("arrow_geometry", {})
            ),
        )


LEGEND_ROW_NAMES_PATH = "objects.legends.row_names"
LEGEND_HIDDEN_ROWS_PATH = "objects.legends.hidden_rows"
LEGEND_ROW_ORDER_PATH = "objects.legends.row_order"


def _legend_row_text(value: object, *, path: str, what: str) -> str:
    """A Legend row key or name: text that is not blank, kept as written."""

    if not isinstance(value, str) or not value.strip():
        raise ValidationError(
            f"{path} must list Legend rows by {what}, each a text that is not blank; got {value!r}.",
            diagnostic={"code": "INPUT_INVALID", "configPath": path},
        )
    return value


def _legend_row_list(value: object, *, path: str) -> list[object]:
    if value is None:
        return []
    if isinstance(value, (str, bytes)) or not isinstance(value, (list, tuple)):
        raise ValidationError(
            f"{path} must be a list; got {value!r}.", diagnostic={"code": "INPUT_INVALID", "configPath": path}
        )
    return list(value)


def legend_row_keys_from_config(value: object, *, path: str) -> tuple[str, ...]:
    """The one validator of ``objects.legends.hidden_rows`` and ``objects.legends.row_order``: a list of Legend row
    keys (``data-legend-key``), for a config and an override alike. ``None`` is the empty list."""

    return tuple(_legend_row_text(key, path=path, what="their keys") for key in _legend_row_list(value, path=path))


def legend_row_names_from_config(value: object) -> tuple[tuple[str, str], ...]:
    """The one validator of ``objects.legends.row_names``: a list of ``[key, name]`` pairs, each the key of a Legend
    row and the name the row is given, for a config and an override alike. ``None`` is the empty list."""

    path = LEGEND_ROW_NAMES_PATH
    pairs: list[tuple[str, str]] = []
    for pair in _legend_row_list(value, path=path):
        if isinstance(pair, (str, bytes)) or not isinstance(pair, (list, tuple)) or len(pair) != 2:
            raise ValidationError(
                f"{path} must list [key, name] pairs; got {pair!r}.",
                diagnostic={"code": "INPUT_INVALID", "configPath": path},
            )
        pairs.append(
            (_legend_row_text(pair[0], path=path, what="their keys"), _legend_row_text(pair[1], path=path, what="names"))
        )
    return tuple(pairs)


@dataclass(frozen=True)
class ObjectsLegendsConfig:
    font_size: ShortLongFloatConfig
    font_weight: str
    text_anchor: str
    color_rect_size: ShortLongFloatConfig
    dominant_baseline: str
    stroke: str
    fill: str
    # The Legend row edits by row key (``gbdraw.legend.table.apply_legend_row_edits``): the name a row is given, the
    # rows hidden, and the rows' order (empty: Python's). Empty by default; a request carries a leaf only when set.
    row_names: tuple[tuple[str, str], ...] = field(default=(), metadata={LEAF_VALIDATOR: legend_row_names_from_config})
    hidden_rows: tuple[str, ...] = field(
        default=(), metadata={LEAF_VALIDATOR: partial(legend_row_keys_from_config, path=LEGEND_HIDDEN_ROWS_PATH)}
    )
    row_order: tuple[str, ...] = field(
        default=(), metadata={LEAF_VALIDATOR: partial(legend_row_keys_from_config, path=LEGEND_ROW_ORDER_PATH)}
    )

    def __post_init__(self) -> None:
        object.__setattr__(self, "row_names", legend_row_names_from_config(self.row_names))
        object.__setattr__(self, "hidden_rows", legend_row_keys_from_config(self.hidden_rows, path=LEGEND_HIDDEN_ROWS_PATH))
        object.__setattr__(self, "row_order", legend_row_keys_from_config(self.row_order, path=LEGEND_ROW_ORDER_PATH))

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsLegendsConfig":
        return cls(
            font_size=ShortLongFloatConfig.from_dict(d["font_size"]),
            font_weight=str(d["font_weight"]),
            text_anchor=str(d["text_anchor"]),
            color_rect_size=ShortLongFloatConfig.from_dict(d["color_rect_size"]),
            dominant_baseline=str(d["dominant_baseline"]),
            stroke=str(d.get("stroke", "none")),
            fill=str(d.get("fill", "black")),
            row_names=d.get("row_names", ()),
            hidden_rows=d.get("hidden_rows", ()),
            row_order=d.get("row_order", ()),
        )


@dataclass(frozen=True)
class ObjectsSlidingWindowConfig:
    default: tuple[int, int]
    up1m: tuple[int, int]
    up10m: tuple[int, int]
    up100m: tuple[int, int] = (1_000_000, 100_000)

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsSlidingWindowConfig":
        def _pair(v: Any) -> tuple[int, int]:
            a = list(v)
            return ascii_int(a[0]), ascii_int(a[1])

        return cls(
            default=_pair(d["default"]),
            up1m=_pair(d["up1m"]),
            up10m=_pair(d["up10m"]),
            up100m=_pair(d["up100m"]) if "up100m" in d else cls.up100m,
        )


@dataclass(frozen=True)
class ObjectsTickLabelsConfig:
    stroke: str
    fill: str
    font_size: float
    font_weight: str

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsTickLabelsConfig":
        return cls(
            stroke=str(d["stroke"]),
            fill=str(d["fill"]),
            font_size=ascii_float(d["font_size"]),
            font_weight=str(d["font_weight"]),
        )


@dataclass(frozen=True)
class ObjectsTicksConfig:
    tick_width: float
    tick_labels: ObjectsTickLabelsConfig

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsTicksConfig":
        return cls(tick_width=ascii_float(d["tick_width"]), tick_labels=ObjectsTickLabelsConfig.from_dict(d["tick_labels"]))


@dataclass(frozen=True)
class ObjectsAxisCircularConfig:
    stroke_color: str
    stroke_width: ShortLongFloatConfig

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsAxisCircularConfig":
        return cls(stroke_color=str(d["stroke_color"]), stroke_width=ShortLongFloatConfig.from_dict(d["stroke_width"]))


@dataclass(frozen=True)
class ObjectsAxisLinearConfig:
    stroke_color: str
    stroke_width: ShortLongFloatConfig

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsAxisLinearConfig":
        return cls(stroke_color=str(d["stroke_color"]), stroke_width=ShortLongFloatConfig.from_dict(d["stroke_width"]))


@dataclass(frozen=True)
class ObjectsAxisConfig:
    circular: ObjectsAxisCircularConfig
    linear: ObjectsAxisLinearConfig

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsAxisConfig":
        return cls(
            circular=ObjectsAxisCircularConfig.from_dict(d["circular"]),
            linear=ObjectsAxisLinearConfig.from_dict(d["linear"]),
        )


@dataclass(frozen=True)
class DefinitionLineStyleConfig:
    font_size: float | None = None
    font_weight: str | None = None
    fill: str | None = None

    @classmethod
    def from_dict(cls, d: Mapping[str, Any] | None) -> "DefinitionLineStyleConfig":
        if d is None:
            return cls()
        if not isinstance(d, Mapping):
            raise ValidationError("definition line style config must be a mapping")
        try:
            return cls(
                font_size=normalize_definition_line_font_size(d.get("font_size")),
                font_weight=normalize_definition_line_font_weight(d.get("font_weight")),
                fill=normalize_definition_line_fill(d.get("fill")),
            )
        except (TypeError, ValueError) as exc:
            raise ValidationError(str(exc)) from exc


@dataclass(frozen=True)
class DefinitionLineStylesConfig:
    name: DefinitionLineStyleConfig
    subtitle: DefinitionLineStyleConfig
    replicon: DefinitionLineStyleConfig
    accession: DefinitionLineStyleConfig
    length: DefinitionLineStyleConfig

    @classmethod
    def from_dict(cls, d: Mapping[str, Any] | None) -> "DefinitionLineStylesConfig":
        if d is not None and not isinstance(d, Mapping):
            raise ValidationError("definition line_styles config must be a mapping")
        source = d or {}
        return cls(
            name=DefinitionLineStyleConfig.from_dict(source.get("name", {})),
            subtitle=DefinitionLineStyleConfig.from_dict(source.get("subtitle", {})),
            replicon=DefinitionLineStyleConfig.from_dict(source.get("replicon", {})),
            accession=DefinitionLineStyleConfig.from_dict(source.get("accession", {})),
            length=DefinitionLineStyleConfig.from_dict(source.get("length", {})),
        )


@dataclass(frozen=True)
class ObjectsDefinitionLinearConfig:
    stroke: str
    fill: str
    font_weight: str
    text_anchor: str
    dominant_baseline: str
    interval: int
    show_replicon: bool
    show_accession: bool
    show_length: bool
    font_size: ShortLongFloatConfig
    line_styles: DefinitionLineStylesConfig

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsDefinitionLinearConfig":
        return cls(
            stroke=str(d["stroke"]),
            fill=str(d["fill"]),
            font_weight=str(d["font_weight"]),
            text_anchor=str(d["text_anchor"]),
            dominant_baseline=str(d["dominant_baseline"]),
            interval=ascii_int(d["interval"]),
            show_replicon=bool(d.get("show_replicon", False)),
            show_accession=bool(d.get("show_accession", True)),
            show_length=bool(d.get("show_length", True)),
            font_size=ShortLongFloatConfig.from_dict(d["font_size"]),
            line_styles=DefinitionLineStylesConfig.from_dict(d.get("line_styles", {})),
        )


def circular_definition_interval_for_font(font_size: float) -> int:
    """Return the Circular definition line interval that follows its font size.

    The CLI ``--definition_font_size`` and a canonical request that sets
    ``objects.definition.circular.font_size`` without an interval both use it.
    """

    return int(float(font_size) + 2.0)


@dataclass(frozen=True)
class ObjectsDefinitionCircularConfig:
    interval: int
    font_size: float
    plot_title_font_size: float
    # False draws no record's centre definition and keeps no room for it (CLI ``--hide_definition``).
    show: bool = True

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsDefinitionCircularConfig":
        return cls(
            interval=ascii_int(d["interval"]),
            font_size=ascii_float(d["font_size"]),
            plot_title_font_size=ascii_float(d.get("plot_title_font_size", d["font_size"])),
            show=_bool_from_config(d.get("show", True), default=True),
        )


@dataclass(frozen=True)
class ObjectsDefinitionConfig:
    linear: ObjectsDefinitionLinearConfig
    circular: ObjectsDefinitionCircularConfig

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsDefinitionConfig":
        return cls(
            linear=ObjectsDefinitionLinearConfig.from_dict(d["linear"]),
            circular=ObjectsDefinitionCircularConfig.from_dict(d["circular"]),
        )


@dataclass(frozen=True)
class ObjectsScaleConfig:
    style: ScaleStyle
    stroke_color: str
    label_color: str
    stroke_width: float
    font_weight: str
    font_size: ShortLongFloatConfig
    ruler_label_font_size: ShortLongFloatConfig
    interval: Optional[int]
    show: bool = True

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsScaleConfig":
        interval = d.get("interval")
        font_size = ShortLongFloatConfig.from_dict(d["font_size"])
        return cls(
            style=_normalize_scale_style(d.get("style", "bar")),
            stroke_color=str(d["stroke_color"]),
            label_color=str(d.get("label_color", "black")),
            stroke_width=ascii_float(d["stroke_width"]),
            font_weight=str(d["font_weight"]),
            font_size=font_size,
            ruler_label_font_size=(
                ShortLongFloatConfig.from_dict(d["ruler_label_font_size"])
                if "ruler_label_font_size" in d
                else font_size
            ),
            interval=ascii_int(interval) if interval is not None else None,
            show=_bool_from_config(d.get("show", True), default=True),
        )


@dataclass(frozen=True)
class ObjectsConfig:
    scale: ObjectsScaleConfig
    sliding_window: ObjectsSlidingWindowConfig
    text: ObjectsTextConfig
    gc_content: ObjectsGcContentConfig
    gc_skew: ObjectsGcSkewConfig
    depth: ObjectsDepthConfig
    blast_match: ObjectsBlastMatchConfig
    conservation: ObjectsConservationConfig
    features: ObjectsFeaturesConfig
    legends: ObjectsLegendsConfig
    ticks: ObjectsTicksConfig
    axis: ObjectsAxisConfig
    definition: ObjectsDefinitionConfig

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "ObjectsConfig":
        return cls(
            scale=ObjectsScaleConfig.from_dict(d["scale"]),
            sliding_window=ObjectsSlidingWindowConfig.from_dict(d["sliding_window"]),
            text=ObjectsTextConfig.from_dict(d["text"]),
            gc_content=ObjectsGcContentConfig.from_dict(d["gc_content"]),
            gc_skew=ObjectsGcSkewConfig.from_dict(d["gc_skew"]),
            depth=ObjectsDepthConfig.from_dict(d.get("depth", {})),
            blast_match=ObjectsBlastMatchConfig.from_dict(d["blast_match"]),
            conservation=ObjectsConservationConfig.from_dict(d.get("conservation", {})),
            features=ObjectsFeaturesConfig.from_dict(d["features"]),
            legends=ObjectsLegendsConfig.from_dict(d["legends"]),
            ticks=ObjectsTicksConfig.from_dict(d["ticks"]),
            axis=ObjectsAxisConfig.from_dict(d["axis"]),
            definition=ObjectsDefinitionConfig.from_dict(d["definition"]),
        )


__all__ = [
    "DEFAULT_SERIES_BASELINE",
    "DEFAULT_SERIES_STYLE",
    "LEGEND_HIDDEN_ROWS_PATH",
    "LEGEND_ROW_NAMES_PATH",
    "LEGEND_ROW_ORDER_PATH",
    "UNSET_NUMBER_SPELLINGS",
    "ArrowHeadLengthRatio",
    "ObjectsConfig",
    "ObjectsFeaturesArrowGeometryConfig",
    "SERIES_BASELINE_WORDS",
    "SERIES_STYLES",
    "SeriesBaseline",
    "SeriesStyle",
    "legend_row_keys_from_config",
    "legend_row_names_from_config",
    "normalize_pairwise_match_style",
    "parse_series_baseline",
    "series_baseline_from_config",
    "series_baseline_rule",
    "SERIES_BASELINE_BOUNDS",
    "describe_series_baseline_bounds",
]
