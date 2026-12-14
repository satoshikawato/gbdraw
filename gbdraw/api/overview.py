"""The Overview preset of a typed request: the track stack and feature density tracks it writes.

The command line (``--preset overview``) and Python (:func:`overview_options`, the beginner ``preset="overview"``)
draw one figure because both take the stack and the tracks from :func:`overview_tracks`. The preset's config values
are in :data:`gbdraw.mode_profiles.OVERVIEW_PRESETS`; a value a request gives wins over them.
"""

from __future__ import annotations

from dataclasses import replace
from typing import TypedDict, TypeVar, cast

from gbdraw.analysis.feature_density import FeatureDensityTrack, feature_density_track_from_fields
from gbdraw.exceptions import ValidationError
from gbdraw.mode_profiles import ONE_CIRCLE_GC_WIDTH_SHARE, OVERVIEW_PRESETS, DiagramMode, with_overview_overrides
from gbdraw.tracks.circular import default_circular_track_slots
from gbdraw.tracks.linear import default_linear_track_slots
from gbdraw.tracks.scalars import ScalarSpec

from .config import GbdrawConfig, apply_config_overrides
from .options import (
    CircularDiagramOptions,
    CircularRequestTrackOptions,
    LinearDiagramOptions,
    LinearRequestTrackOptions,
    resolve_circular_diagram_options,
    resolve_linear_diagram_options,
)

_Options = TypeVar("_Options", CircularDiagramOptions, LinearDiagramOptions)


class _StackShown(TypedDict):
    """The keywords both modes' default stack builders take from the Overview: which tracks the stack shows."""

    show_features: bool
    show_depth: bool
    depth_track_count: int
    show_gc: bool
    show_skew: bool
    dinucleotide: str
    feature_density_track_ids: tuple[str, ...]


def overview_stack_refusal(option: str, *, preset: str = "--preset overview", without: str = "--preset") -> ValidationError:
    """The refusal of an input that writes the track stack the Overview preset writes (``option``)."""

    return ValidationError(
        f"{preset} writes the track stack; leave out {option}, or write the whole stack without {without}.",
        diagnostic={"code": "INPUT_INVALID"},
    )


def _mode(options: CircularDiagramOptions | LinearDiagramOptions) -> DiagramMode:
    return "circular" if isinstance(options, CircularDiagramOptions) else "linear"


def overview_preset_tracks(mode: DiagramMode) -> tuple[FeatureDensityTrack, ...]:
    """The preset's feature density tracks of ``mode``, in stack order. The Web reads them (``overviewPresets``)."""

    return tuple(
        feature_density_track_from_fields(tuple(fields.items()), where="the Overview preset")
        for fields in OVERVIEW_PRESETS[mode].feature_density_tracks
    )


def _overview_feature_density_tracks(
    mode: DiagramMode, given: tuple[FeatureDensityTrack, ...]
) -> tuple[FeatureDensityTrack, ...]:
    """The preset's tracks, a given track of the same id in its place, then the other given tracks."""

    by_id = {track.id: track for track in given}
    preset = overview_preset_tracks(mode)
    preset_ids = {track.id for track in preset}
    return (*(by_id.get(track.id, track) for track in preset), *(track for track in given if track.id not in preset_ids))


def _depth_track_count(options: CircularDiagramOptions | LinearDiagramOptions) -> int:
    """The depth tracks the request draws: one per depth track input, else per column of the per-track inputs,
    else one for a single depth input."""

    if options.depth_tracks:
        return len(options.depth_tracks)
    rows = options.depth_track_tables or options.depth_track_files
    if rows:
        return max(len(row) for row in rows)
    single = (options.depth_table, options.depth_file, options.depth_tables, options.depth_files)
    return int(any(value is not None for value in single))


def _resolved_config(options: CircularDiagramOptions | LinearDiagramOptions) -> GbdrawConfig:
    resolved = (
        resolve_circular_diagram_options(options)
        if isinstance(options, CircularDiagramOptions)
        else resolve_linear_diagram_options(options)
    )
    return apply_config_overrides(resolved.config, resolved.config_overrides)


def usual_gc_size(mode: DiagramMode, cfg: GbdrawConfig) -> ScalarSpec:
    """The size of the GC content track that the Overview preset draws at ``ONE_CIRCLE_GC_WIDTH_SHARE`` of: Circular,
    its width as a factor of the radius (``track_ratio`` x the long records' GC content factor); Linear, its height
    in px (``default_gc_height``). The Web reads it for the packaged config (``overviewPresets``)."""

    if mode == "circular":
        circular = cfg.canvas.circular
        return ScalarSpec(circular.track_ratio * float(circular.track_ratio_factors["long"][1]), "factor")
    return ScalarSpec(float(cfg.canvas.linear.default_gc_height), "px")


def _overview_gc_size(mode: DiagramMode, cfg: GbdrawConfig) -> ScalarSpec:
    usual = usual_gc_size(mode, cfg)
    return ScalarSpec(usual.value * ONE_CIRCLE_GC_WIDTH_SHARE, usual.unit)


def overview_tracks(options: _Options) -> _Options:
    """``options`` with the Overview preset's track stack and feature density tracks: the mode's default stack
    without features, with a slot per feature density track after the ticks (Circular) or at the top (Linear), and
    the GC content track at ``ONE_CIRCLE_GC_WIDTH_SHARE`` of its usual width (Linear: height). The stack follows
    the config the options resolve to (ticks, GC content, GC skew) and their depth inputs."""

    mode = _mode(options)
    tracks = _overview_feature_density_tracks(mode, tuple(options.feature_density_tracks or ()))
    track_ids = tuple(track.id for track in tracks)
    cfg = _resolved_config(options)
    count = _depth_track_count(options)
    shown: _StackShown = {
        "show_features": False,
        "show_depth": count > 0,
        "depth_track_count": max(1, count),
        "show_gc": bool(cfg.canvas.show_gc),
        "show_skew": bool(cfg.canvas.show_skew),
        "dinucleotide": options.dinucleotide,
        "feature_density_track_ids": track_ids,
    }
    if isinstance(options, CircularDiagramOptions):
        slots = default_circular_track_slots(
            show_ticks=bool(cfg.objects.scale.show), gc_width=_overview_gc_size(mode, cfg), **shown
        )
        circular_tracks = replace(options.tracks or CircularRequestTrackOptions(), circular_track_slots=slots)
        return cast(_Options, replace(options, tracks=circular_tracks, feature_density_tracks=tracks))
    linear_slots = default_linear_track_slots(gc_height=_overview_gc_size(mode, cfg), **shown)
    linear_tracks = replace(options.tracks or LinearRequestTrackOptions(), linear_track_slots=linear_slots)
    return cast(_Options, replace(options, tracks=linear_tracks, feature_density_tracks=tracks))


def overview_options(options: _Options) -> _Options:
    """``options`` drawn as the Overview preset draws them (``gbdraw circular|linear --preset overview``): the
    preset's config values under the options' own ``config_overrides``, and the stack and tracks of
    :func:`overview_tracks`. Options that already list track slots are refused: the preset writes the stack."""

    slots_field = "circular_track_slots" if isinstance(options, CircularDiagramOptions) else "linear_track_slots"
    if options.tracks is not None and getattr(options.tracks, slots_field) is not None:
        raise overview_stack_refusal(
            f"tracks.{slots_field}", preset="The Overview preset", without="the preset"
        )
    overrides = with_overview_overrides(_mode(options), options.config_overrides, overview=True)
    return overview_tracks(cast(_Options, replace(options, config_overrides=overrides)))


__all__ = ["overview_options", "overview_preset_tracks", "overview_stack_refusal", "overview_tracks", "usual_gc_size"]
