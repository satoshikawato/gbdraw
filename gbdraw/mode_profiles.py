"""Versioned defaults and shared validation for Circular and Linear modes."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import math
import re
from numbers import Integral, Real
from types import MappingProxyType
from typing import Literal, Mapping, cast

from gbdraw.config.models.canvas import (
    LINEAR_AXIS_RULER_COLOR_PATHS,
    LINEAR_WRAP_LENGTH_PATH,
    linear_axis_ruler_applies,
    linear_wrap_length_from_config,
)
from gbdraw.config.toml import load_config_toml
from gbdraw.exceptions import ValidationError


DiagramMode = Literal["circular", "linear"]
MODE_PROFILE_VERSION = 1
DEFAULT_FEATURE_TYPES = (
    "CDS",
    "rRNA",
    "tRNA",
    "tmRNA",
    "ncRNA",
    "misc_RNA",
    "repeat_region",
)


@dataclass(frozen=True)
class ComparisonThresholdDomain:
    """Accepted values of one comparison threshold, published to the Web."""

    minimum: float
    maximum: float | None
    integer: bool
    reason: str
    requirement: str


# Owner of the comparison-threshold domains. The Web evaluates the generated
# copy only where it uses a threshold before Python (LOSAT post-processing).
COMPARISON_THRESHOLD_DOMAINS: Mapping[str, ComparisonThresholdDomain] = MappingProxyType({
    "evalue": ComparisonThresholdDomain(0, None, False, "NONNEGATIVE", "a finite number >= 0"),
    "bitscore": ComparisonThresholdDomain(0, None, False, "NONNEGATIVE", "a finite number >= 0"),
    "identity": ComparisonThresholdDomain(0, 100, False, "PERCENT", "a finite number between 0 and 100"),
    "alignment_length": ComparisonThresholdDomain(0, None, True, "NONNEGATIVE_INTEGER", "an integer >= 0"),
})


def validate_comparison_threshold(field_name: str, value: object) -> float | int:
    """Return one threshold normalized by its domain or raise a typed error."""

    domain = COMPARISON_THRESHOLD_DOMAINS[field_name]
    normalized: float | int | None = None
    if domain.integer:
        if not isinstance(value, bool) and isinstance(value, Integral):
            normalized = int(value)
    elif not isinstance(value, bool) and isinstance(value, Real):
        try:
            normalized = float(value)
        except (OverflowError, TypeError, ValueError):
            normalized = None
    if (
        normalized is None
        or not math.isfinite(normalized)
        or normalized < domain.minimum
        or (domain.maximum is not None and normalized > domain.maximum)
    ):
        raise ValidationError(
            f"{field_name} must be {domain.requirement}.",
            diagnostic={"code": "INPUT_INVALID", "field": field_name, "reason": domain.reason},
        )
    return normalized


_DINUCLEOTIDE_BASES = "".join(sorted("ACGTU"))
# Two bases in either case, with outer spaces (the request description names it).
DINUCLEOTIDE_PATTERN = rf"^\s*[{_DINUCLEOTIDE_BASES}{_DINUCLEOTIDE_BASES.lower()}]{{2}}\s*$"


def validate_dinucleotide(value: object, *, field_name: str = "dinucleotide") -> str:
    """Return an upper-case pair from A, C, G, T, and U (U is counted as T)."""

    if not isinstance(value, str) or re.search(DINUCLEOTIDE_PATTERN, value) is None:
        raise ValidationError(
            f"{field_name} must be two letters from A, C, G, T, and U.",
            diagnostic={"code": "INPUT_INVALID", "field": "dinucleotide", "reason": "DINUCLEOTIDE"},
        )
    return value.strip().upper()


@dataclass(frozen=True)
class ComparisonThresholds:
    """Validated comparison and conservation filter thresholds."""

    evalue: float
    bitscore: float
    identity: float
    alignment_length: int = 0

    def __post_init__(self) -> None:
        for field_name in COMPARISON_THRESHOLD_DOMAINS:
            object.__setattr__(
                self,
                field_name,
                validate_comparison_threshold(field_name, getattr(self, field_name)),
            )


@dataclass(frozen=True)
class ModeProfile:
    """Resolved defaults for one fresh drawing request."""

    mode: DiagramMode
    comparison: ComparisonThresholds
    show_gc: bool
    show_skew: bool
    feature_types: tuple[str, ...]
    linear_axis_color: str | None
    linear_ruler_axis_color: str | None

    @property
    def config_overrides(self) -> dict[str, object]:
        overrides: dict[str, object] = {
            "canvas.show_gc": self.show_gc,
            "canvas.show_skew": self.show_skew,
        }
        if self.linear_axis_color is not None:
            overrides["objects.axis.linear.stroke_color"] = self.linear_axis_color
        return overrides


CIRCULAR_MODE_PROFILE = ModeProfile(
    mode="circular",
    comparison=ComparisonThresholds(
        evalue=1e-5,
        bitscore=50.0,
        identity=70.0,
        alignment_length=0,
    ),
    show_gc=True,
    show_skew=True,
    feature_types=DEFAULT_FEATURE_TYPES,
    linear_axis_color=None,
    linear_ruler_axis_color=None,
)

LINEAR_MODE_PROFILE = ModeProfile(
    mode="linear",
    comparison=ComparisonThresholds(
        evalue=1e-2,
        bitscore=50.0,
        identity=0.0,
        alignment_length=0,
    ),
    show_gc=False,
    show_skew=False,
    feature_types=DEFAULT_FEATURE_TYPES,
    linear_axis_color="lightgray",
    linear_ruler_axis_color="dimgray",
)

MODE_PROFILES: dict[DiagramMode, ModeProfile] = {
    "circular": CIRCULAR_MODE_PROFILE,
    "linear": LINEAR_MODE_PROFILE,
}


# What a request that cuts a record and leaves these unset draws (the other values are refused then).
LINEAR_WRAP_DEFAULT_TRACK_LAYOUT = "above"
_LINEAR_WRAP_DEFAULTS: Mapping[str, object] = MappingProxyType({
    "canvas.linear.track_layout": LINEAR_WRAP_DEFAULT_TRACK_LAYOUT,
    "objects.scale.style": "ruler",
})


def get_mode_profile(mode: DiagramMode | str) -> ModeProfile:
    """Return the immutable defaults for a supported drawing mode."""

    normalized_mode = str(mode)
    if normalized_mode not in MODE_PROFILES:
        raise ValidationError(f"Unsupported drawing mode: {mode!r}.")
    try:
        return MODE_PROFILES[cast(DiagramMode, normalized_mode)]
    except KeyError as exc:  # pragma: no cover - guarded above
        raise ValidationError(f"Unsupported drawing mode: {mode!r}.") from exc


# The values several Circular records drawn one after another on one circle take where a request leaves them
# unset (D-08): GC content in percent, without GC skew.
ONE_CIRCLE_CONFIG_OVERRIDES: Mapping[str, object] = MappingProxyType(
    {"canvas.show_skew": False, "objects.gc_content.mode": "percent"}
)


# The inputs several records on one circle do not draw yet, each with the sentence that says so. A request with one
# draws without it and names it (``OneCircleOmission``, one WARNING line each, in its sentence); the Web reads the
# sentences (``oneCircleRefusals`` of the generated mode profiles) to refuse them before they are added.
OneCircleRefusedInput = Literal["depth", "conservation", "regions"]
ONE_CIRCLE_REFUSALS: Mapping[OneCircleRefusedInput, str] = MappingProxyType({
    "depth": "Depth tracks are not drawn when several records share one circle.",
    "conservation": "Conservation rings are not drawn when several records share one circle.",
    "regions": "Region tracks are not drawn when several records share one circle.",
})


@dataclass(frozen=True)
class OneCircleOmission:
    """One input a request whose records share one circle does not draw: its kind and its name (a region
    annotation set's ID, a file's name, or ``"depth table 2"`` for a table given in memory)."""

    kind: OneCircleRefusedInput
    name: str

    @property
    def message(self) -> str:
        """The WARNING line that names it: the input, then the sentence of its kind (``ONE_CIRCLE_REFUSALS``)."""

        subject = f"Region annotation set {self.name}" if self.kind == "regions" else self.name
        return f"{subject}: {ONE_CIRCLE_REFUSALS[self.kind]}"


# The GC content track of several records on one circle and of the Overview preset: as wide (Linear: as high) as
# this share of its usual width (D-12).
ONE_CIRCLE_GC_WIDTH_SHARE = 0.5


@dataclass(frozen=True)
class OverviewPreset:
    """What the Overview preset writes in one mode: config values, which the values a request gives win over, and
    its feature density tracks as track fields (``feature_density_track_from_fields``), in stack order. Its stack
    is the mode's default stack without features (``gbdraw.api.overview``)."""

    config_overrides: Mapping[str, object]
    feature_density_tracks: tuple[Mapping[str, str], ...]


OVERVIEW_PRESET_NAMES = ("overview",)
_OVERVIEW_FEATURE_DENSITY_TRACKS: tuple[Mapping[str, str], ...] = (
    MappingProxyType({"id": "genes", "type": "gene"}),
    MappingProxyType(
        {"id": "repeats", "type": "repeat_region", "metric": "coverage", "color": "#d8903f", "empty": "omit"}
    ),
)
_OVERVIEW_CONFIG_OVERRIDES: Mapping[str, object] = MappingProxyType(
    {"canvas.show_gc": True, "canvas.show_skew": False, "objects.gc_content.mode": "percent"}
)
# The Overview preset (D-33): ticks (Linear: a ruler on each record's axis), the two feature density tracks, GC
# content in percent at half width; no features, no labels, no GC skew.
OVERVIEW_PRESETS: Mapping[DiagramMode, OverviewPreset] = MappingProxyType({
    "circular": OverviewPreset(
        MappingProxyType({**_OVERVIEW_CONFIG_OVERRIDES, "labels.circular.scope": "none"}),
        _OVERVIEW_FEATURE_DENSITY_TRACKS,
    ),
    "linear": OverviewPreset(
        MappingProxyType({
            **_OVERVIEW_CONFIG_OVERRIDES,
            "labels.linear.scope": "none",
            "objects.scale.style": "ruler",
            "canvas.linear.ruler_on_axis": True,
            "canvas.linear.track_layout": "below",
        }),
        _OVERVIEW_FEATURE_DENSITY_TRACKS,
    ),
})


def with_overview_overrides(
    mode: DiagramMode | str, explicit_overrides: Mapping[str, object] | None = None, *, overview: bool
) -> dict[str, object]:
    """The config values a request asks for: ``explicit_overrides`` over the Overview preset's when ``overview``."""

    preset = OVERVIEW_PRESETS[get_mode_profile(mode).mode].config_overrides if overview else {}
    return {**preset, **dict(explicit_overrides or {})}


def resolve_mode_profile_overrides(
    mode: DiagramMode | str,
    explicit_overrides: Mapping[str, object] | None = None,
    *,
    one_circle: bool = False,
) -> dict[str, object]:
    """Merge fresh-request profile values with explicit canonical config overrides (``one_circle``: a Circular
    request that draws its records on one circle, ``ONE_CIRCLE_CONFIG_OVERRIDES``)."""

    profile = get_mode_profile(mode)
    resolved = profile.config_overrides
    if one_circle:
        resolved.update(ONE_CIRCLE_CONFIG_OVERRIDES)
    explicit = dict(explicit_overrides or {})
    if (
        profile.mode == "linear"
        and explicit.get("canvas.linear.ruler_on_axis") is True
        and "objects.axis.linear.stroke_color" not in explicit
    ):
        # A fresh request starts from the packaged config, so its values
        # decide the leaves the request leaves unset.
        decisive = {**_packaged_axis_ruler_leaves(), **explicit}
        if linear_axis_ruler_applies(
            show_scale=decisive["objects.scale.show"],
            scale_style=decisive["objects.scale.style"],
            track_layout=decisive["canvas.linear.track_layout"],
        ):
            resolved["objects.axis.linear.stroke_color"] = profile.linear_ruler_axis_color
    resolved.update(explicit)
    return resolved


def linear_wrap_default_overrides(explicit_overrides: Mapping[str, object] | None = None) -> dict[str, object] | None:
    """What a fresh request that asks to wrap draws with if a record is cut; ``None`` when it does not ask.

    They are overrides for the planner to apply when it knows the record lengths. A figure with nothing to cut
    never reads them, so it draws what the same request without a wrap length draws. The request's own leaves stay
    out: those it names as something rows cannot draw are refused, not defaulted. The scale's colors it names are
    restated, because the axis ruler rule sets the ones its overrides leave out.
    """

    explicit = dict(explicit_overrides or {})
    if linear_wrap_length_from_config(explicit.get(LINEAR_WRAP_LENGTH_PATH)) == "none":
        return None
    defaults: dict[str, object] = {
        **{path: value for path, value in _LINEAR_WRAP_DEFAULTS.items() if path not in explicit},
        # Fixed while wrapping: the option's other value has nothing to draw (the CLI always sends one).
        "canvas.linear.ruler_on_axis": True,
        **{path: explicit[path] for path in LINEAR_AXIS_RULER_COLOR_PATHS if explicit.get(path) is not None},
    }
    if "objects.axis.linear.stroke_color" not in explicit:
        decisive = {**_packaged_axis_ruler_leaves(), **explicit, **defaults}
        if linear_axis_ruler_applies(
            show_scale=decisive["objects.scale.show"],
            scale_style=decisive["objects.scale.style"],
            track_layout=decisive["canvas.linear.track_layout"],
        ):
            defaults["objects.axis.linear.stroke_color"] = LINEAR_MODE_PROFILE.linear_ruler_axis_color
    return defaults


def effective_linear_track_leaves(
    explicit_overrides: Mapping[str, object] | None = None,
) -> tuple[str, str]:
    """The track layout and scale style of a fresh Linear request: explicit, then packaged."""

    decisive = {**_packaged_axis_ruler_leaves(), **dict(explicit_overrides or {})}
    return str(decisive["canvas.linear.track_layout"]), str(decisive["objects.scale.style"])


@lru_cache(maxsize=1)
def circular_definition_auto_start_px() -> float:
    """The packaged Circular definition font size: where an Auto definition starts (AUTO-DEFINITION-FONT-SHRINK).

    A full config whose size differs from it was given a size (an older CLI Session wrote ``--definition_font_size``
    into its config)."""

    raw = load_config_toml("gbdraw.data", "config.toml")
    return float(raw["objects"]["definition"]["circular"]["font_size"])


@lru_cache(maxsize=1)
def circular_label_auto_sizes_px() -> tuple[float, float]:
    """The packaged Circular label sizes, for short and for long records: a config that holds another pair was given
    a size."""

    sizes = load_config_toml("gbdraw.data", "config.toml")["labels"]["font_size"]
    return float(sizes["short"]), float(sizes["long"])


@lru_cache(maxsize=1)
def _packaged_axis_ruler_leaves() -> dict[str, object]:
    raw = load_config_toml("gbdraw.data", "config.toml")
    return {
        "objects.scale.show": raw["objects"]["scale"]["show"],
        "objects.scale.style": raw["objects"]["scale"]["style"],
        "canvas.linear.track_layout": raw["canvas"]["linear"]["track_layout"],
    }


__all__ = [
    "LINEAR_WRAP_DEFAULT_TRACK_LAYOUT",
    "CIRCULAR_MODE_PROFILE",
    "circular_definition_auto_start_px",
    "circular_label_auto_sizes_px",
    "COMPARISON_THRESHOLD_DOMAINS",
    "ComparisonThresholdDomain",
    "ComparisonThresholds",
    "DEFAULT_FEATURE_TYPES",
    "DiagramMode",
    "LINEAR_MODE_PROFILE",
    "MODE_PROFILE_VERSION",
    "MODE_PROFILES",
    "ModeProfile",
    "ONE_CIRCLE_CONFIG_OVERRIDES",
    "ONE_CIRCLE_GC_WIDTH_SHARE",
    "ONE_CIRCLE_REFUSALS",
    "OVERVIEW_PRESETS",
    "OVERVIEW_PRESET_NAMES",
    "OneCircleOmission",
    "OneCircleRefusedInput",
    "OverviewPreset",
    "effective_linear_track_leaves",
    "get_mode_profile",
    "linear_wrap_default_overrides",
    "resolve_mode_profile_overrides",
    "validate_comparison_threshold",
    "validate_dinucleotide",
    "with_overview_overrides",
]
