"""The mode-profile data the Web app reads, generated into ``mode-profiles.generated.js``.

``tools/generate_mode_profiles.py`` writes it; each value comes from its owner module.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import fields
from typing import TypedDict, cast, get_args

from gbdraw.analysis.feature_density import (
    FEATURE_DENSITY_METRICS,
    FEATURE_DENSITY_STYLES,
    FeatureDensityEmpty,
    FeatureDensityMetric,
    FeatureDensityStyle,
    FeatureDensityTrack,
)
from gbdraw.api.overview import overview_preset_tracks, usual_gc_size
from gbdraw.api.region_drawing import CopyRefusalReason, NotCarriedKind, PasteNotCarriedKind, StartAfterEndReason
from gbdraw.auto_sizes import (
    ADAPTABLE_SETTINGS,
    linear_label_size_records,
    scalar_axis_tick_font_rule,
    tick_and_window_tiers,
)
from gbdraw.comparisons.identity_scale import IDENTITY_SCALE_PATHS
from gbdraw.config.models import GbdrawConfig
from gbdraw.config.models.labels import LinearLabelScope
from gbdraw.config.models.objects import GcContentMode, circular_definition_interval_for_font
from gbdraw.config.toml import load_config_toml
from gbdraw.core.figure_length import figure_length_unit_table
from gbdraw.diagrams.circular.presets import circular_auto_slot_sizes, circular_track_preset_table
from gbdraw.features.query import FeatureQuery
from gbdraw.labels.label_style import (
    DEFAULT_ITALIC_GENE_LABELS,
    DEFAULT_LABEL_LINE,
    DEFAULT_LABEL_PROTECTION,
    LABEL_LINES,
    LABEL_PROTECTIONS,
)
from gbdraw.mode_profiles import (
    COMPARISON_THRESHOLD_DOMAINS,
    DEFAULT_FEATURE_TYPES,
    MODE_PROFILE_VERSION,
    MODE_PROFILES,
    ONE_CIRCLE_CONFIG_OVERRIDES,
    ONE_CIRCLE_GC_WIDTH_SHARE,
    ONE_CIRCLE_REFUSALS,
    OVERVIEW_PRESETS,
    DiagramMode,
    circular_definition_auto_start_px,
)
from gbdraw.session_request_codec import _encode_feature_density_tracks
from gbdraw.tracks.circular import CircularTrackRendererName
from gbdraw.tracks.parsing import FEATURE_DENSITY_SLOT_ID_PREFIX
from gbdraw.tracks.linear import LinearTrackRendererName
from gbdraw.tracks.scalars import ScalarUnit

# The track renderers of each mode, in Python's order: the Web's slot models, editors and checks read them.
_TRACK_RENDERERS = {"circular": CircularTrackRendererName, "linear": LinearTrackRendererName}
_FEATURE_DENSITY_DEFAULTS = {field.name: field.default for field in fields(FeatureDensityTrack)}


class EncodedFeatureQuery(TypedDict):
    """A feature density track's query as a Session writes it (``_encode_feature_density_tracks``)."""

    featureType: str
    qualifier: str | None
    value: str | None
    minLength: int | None
    maxLength: int | None


class EncodedFeatureDensityTrack(TypedDict):
    """A feature density track as a Session writes it (``_encode_feature_density_tracks``)."""

    id: str
    query: EncodedFeatureQuery
    metric: FeatureDensityMetric
    style: FeatureDensityStyle
    window: int | None
    step: int | None
    color: str | None
    caption: str | None
    empty: FeatureDensityEmpty


class GcSizePayload(TypedDict):
    """A GC content track size: a factor of the radius (Circular) or px (Linear)."""

    value: float
    unit: ScalarUnit


class OverviewPresetPayload(TypedDict):
    """The Overview preset of one mode (``OVERVIEW_PRESETS``): its config values, its feature density tracks, and
    the share of the GC content track's usual size (packaged config) that it draws the track at."""

    configOverrides: dict[str, object]
    featureDensityTracks: list[EncodedFeatureDensityTrack]
    gcSizeShare: float
    usualGcSize: GcSizePayload


def _overview_presets_payload(packaged_cfg: GbdrawConfig) -> Mapping[DiagramMode, OverviewPresetPayload]:
    payload: dict[DiagramMode, OverviewPresetPayload] = {}
    for mode, preset in OVERVIEW_PRESETS.items():
        usual = usual_gc_size(mode, packaged_cfg)
        payload[mode] = {
            "configOverrides": dict(preset.config_overrides),
            # The codec's encoder returns plain dicts of the keys the TypedDicts above name (a test pins them).
            "featureDensityTracks": cast(
                list[EncodedFeatureDensityTrack], _encode_feature_density_tracks(overview_preset_tracks(mode))
            ),
            "gcSizeShare": ONE_CIRCLE_GC_WIDTH_SHARE,
            "usualGcSize": {"value": usual.value, "unit": usual.unit},
        }
    return payload


def _camel_threshold_name(name: str) -> str:
    head, *tail = name.split("_")
    return head + "".join(part.title() for part in tail)


def mode_profiles_payload() -> dict[str, object]:
    """Return the JSON-compatible profile representation used by the web app."""

    packaged = load_config_toml("gbdraw.data", "config.toml")
    packaged_cfg = GbdrawConfig.from_dict(packaged)
    length_threshold = packaged["labels"]["length_threshold"]
    return {
        "version": MODE_PROFILE_VERSION,
        # The packaged text font list: a resolved config that holds it names no font.
        "defaultFontFamily": str(packaged["objects"]["text"]["font_family"]),
        # The packaged short/long boundary of each mode, the records that set
        # the Auto Linear label font for each label display scope (rules:
        # gbdraw/auto_sizes.py), and the Auto sizes of a Circular row
        # (gbdraw/diagrams/circular/presets.py), the settings of each mode
        # that can return to Auto, by setting ID, and the Auto tick font of a
        # GC content or Depth axis by track thickness, and the size an Auto
        # Circular definition starts at (gbdraw/mode_profiles.py) and the line
        # interval that follows it, and the packaged Linear definition font of
        # short and long records.
        "autoSizes": {
            "adaptableSettings": {mode: list(settings) for mode, settings in ADAPTABLE_SETTINGS.items()},
            "circularDefinitionStartPx": circular_definition_auto_start_px(),
            "circularDefinitionStartInterval": circular_definition_interval_for_font(circular_definition_auto_start_px()),
            "circularSlots": circular_auto_slot_sizes(packaged_cfg),
            "linearDefinitionFontPx": {
                "short": packaged_cfg.objects.definition.linear.font_size.short,
                "long": packaged_cfg.objects.definition.linear.font_size.long,
            },
            "linearLabelSizeRecords": {
                scope: linear_label_size_records(scope) for scope in get_args(LinearLabelScope)
            },
            "scalarAxisTickFont": scalar_axis_tick_font_rule(),
            "sizeClassThresholdBp": {mode: int(length_threshold[mode]) for mode in MODE_PROFILES},
            **tick_and_window_tiers(packaged_cfg),
        },
        # The Circular track presets in menu order and their feature lane directions.
        "circularTrackPresets": circular_track_preset_table(),
        "comparisonDomains": {
            _camel_threshold_name(name): {
                "minimum": domain.minimum,
                "maximum": domain.maximum,
                "integer": domain.integer,
                "reason": domain.reason,
            }
            for name, domain in COMPARISON_THRESHOLD_DOMAINS.items()
        },
        # The id of the slot that draws a feature density track in a stack the reader did not write: this prefix
        # and the track's id (gbdraw/tracks/parsing.py `feature_density_slot_id`).
        "featureDensitySlotIdPrefix": FEATURE_DENSITY_SLOT_ID_PREFIX,
        # The choices of a feature density track's metric and style, and what a track the Web adds starts with: the
        # defaults of gbdraw/analysis/feature_density.py `FeatureDensityTrack` (its metric, style and `empty`) and the
        # type of every feature (gbdraw/features/query.py `FeatureQuery`).
        "featureDensityTrack": {
            "metrics": list(FEATURE_DENSITY_METRICS),
            "styles": list(FEATURE_DENSITY_STYLES),
            "defaultMetric": _FEATURE_DENSITY_DEFAULTS["metric"],
            "defaultStyle": _FEATURE_DENSITY_DEFAULTS["style"],
            "defaultEmpty": _FEATURE_DENSITY_DEFAULTS["empty"],
            "everyFeatureType": FeatureQuery().feature_type,
        },
        "featureTypes": list(DEFAULT_FEATURE_TYPES),
        # The values of objects.gc_content.mode.
        "gcContentModes": list(get_args(GcContentMode)),
        # The values a Circular drawing of records on one circle takes where the user left them unset.
        "oneCircleConfigOverrides": dict(ONE_CIRCLE_CONFIG_OVERRIDES),
        # The inputs one circle does not draw, by kind, and the sentence of the warning Python writes for one: the Web
        # refuses them before they are added, in those words (services/one-circle-layout.js `oneCircleRefusal`).
        "oneCircleRefusals": dict(ONE_CIRCLE_REFUSALS),
        # The units of canvas.figure_width and canvas.figure_height (gbdraw/core/figure_length.py): the Figure size
        # field's unit choices and the size line's conversion and decimals.
        "figureLength": figure_length_unit_table(),
        # The vocabularies of a region drawing's reply (gbdraw/api/region_drawing.py):
        # the kinds of a part the new drawing does not carry and the reasons a
        # region is refused; for Copy to another drawing, the kinds of a part a
        # paste does not bring and the reasons a copy is refused.
        "regionDrawing": {
            "notCarriedKinds": list(get_args(NotCarriedKind)),
            "refusalReasons": list(get_args(StartAfterEndReason)),
            "pasteNotCarriedKinds": list(get_args(PasteNotCarriedKind)),
            "copyRefusalReasons": list(get_args(CopyRefusalReason)),
        },
        # The Overview preset of each mode (gbdraw/mode_profiles.py `OVERVIEW_PRESETS`, gbdraw/api/overview.py): what
        # the Web's Overview action writes, the GC content track at `gcSizeShare` of its usual size (Linear: of the
        # drawing's GC height when it has one).
        "overviewPresets": _overview_presets_payload(packaged_cfg),
        # The values of labels.<mode>.line, and of .protection by mode (``auto`` is Circular's).
        "labelStyleChoices": {
            "line": list(LABEL_LINES),
            "protection": {mode: list(choices) for mode, choices in LABEL_PROTECTIONS.items()},
        },
        "modes": {
            mode: {
                "comparison": {
                    "evalue": profile.comparison.evalue,
                    "bitscore": profile.comparison.bitscore,
                    "identity": profile.comparison.identity,
                    "alignmentLength": profile.comparison.alignment_length,
                },
                "tracks": {
                    "gc": profile.show_gc,
                    "skew": profile.show_skew,
                },
                "linearAxisColor": profile.linear_axis_color,
                "linearRulerAxisColor": profile.linear_ruler_axis_color,
                # The packaged feature label style of the mode (labels.<mode>.line, .protection,
                # .italic_gene_labels).
                "labelStyle": {
                    "line": DEFAULT_LABEL_LINE[mode],
                    "protection": DEFAULT_LABEL_PROTECTION[mode],
                    "italicGeneLabels": DEFAULT_ITALIC_GENE_LABELS[mode],
                },
                # The config leaf of the mode's fixed identity colour scale (an ``[MIN, MAX]`` override).
                "identityScalePath": IDENTITY_SCALE_PATHS[mode],
                # The renderers a track slot of the mode may name (gbdraw/tracks/<mode>.py).
                "trackRenderers": list(get_args(_TRACK_RENDERERS[mode])),
            }
            for mode, profile in MODE_PROFILES.items()
        },
    }


__all__ = ["EncodedFeatureDensityTrack", "EncodedFeatureQuery", "mode_profiles_payload"]
