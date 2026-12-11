"""What a feature density slot draws in either mode: the tracks a figure draws, its layer by the slot's track id,
the histogram's depth frame and settings, its color, and its legend rows."""

from __future__ import annotations

import logging
from collections.abc import Mapping, Sequence
from typing import TypeVar

from Bio.SeqRecord import SeqRecord
from pandas import DataFrame

from ..analysis.feature_density import (
    HEATMAP_LOW_COLOR,
    FeatureDensityLayer,
    FeatureDensityTrack,
    feature_density_layers,
    feature_density_matches,
)
from ..config.models import RenderProfile
from ..configurators import DepthConfigurator
from ..io.colors import resolve_color_to_hex
from ..layout.record_coordinates import RecordDisplayTransform
from ..layout.record_transform import spans_may_cross_origin
from ..legend.sources import FeatureDensityLegendSource
from ..annotations.models import annotation_track_params_from_mapping
from ..exceptions import ValidationError
from ..tracks.parsing import (
    OVERLAY_SLOT_REFERENCES,
    SlotView,
    SlotWithParams,
    feature_density_rows,
    feature_density_slot_track_id,
)

logger = logging.getLogger(__name__)
_Slot = TypeVar("_Slot", bound=SlotView)


def drawn_feature_density_tracks(
    records: Sequence[SeqRecord], tracks: Sequence[FeatureDensityTrack] | None
) -> tuple[FeatureDensityTrack, ...]:
    """The tracks a figure draws, ``records`` being the records it draws together: every track except one with
    ``empty="omit"`` that no feature of those records matches, which the figure leaves out with one INFO line.
    The figure's stack, its layers and its Legend read this one answer."""

    drawn: list[FeatureDensityTrack] = []
    for track in tracks or ():
        if track.empty == "omit" and not any(feature_density_matches(record, track.query) for record in records):
            logger.info(
                "Feature density track '%s' is left out: no feature in the drawn records matches it (empty=omit).",
                track.id,
            )
            continue
        drawn.append(track)
    return tuple(drawn)


def feature_density_figure_slots(
    slots: list[_Slot],
    tracks: Sequence[FeatureDensityTrack] | None,
    drawn: Sequence[FeatureDensityTrack],
    axis_index: int | None,
) -> tuple[list[_Slot], int | None]:
    """The stack a figure draws, in either mode, from its complete stack, the feature density tracks it defines
    (``tracks``) and those it draws (``drawn``, :func:`drawn_feature_density_tracks`): without the slots of the
    tracks it leaves out, and the stack's axis index (``None`` when the stack has none) lowered by the slots it
    leaves out before that index, so the axis stays between the same two drawn rows.

    Refuses a slot that names no defined track (``feature_density_rows``), and a Region Annotation row that starts
    at or extends to the row of an ``empty=omit`` track: such a row would draw on some inputs and not on others, so
    it is refused on every input."""

    omit_ids = {track.id for track in tracks or () if track.empty == "omit"}
    omitted_rows = {
        row: track
        for row, track in feature_density_rows(slots, [track.id for track in tracks or ()]).items()
        if track in omit_ids
    }
    for slot in slots:
        if slot.renderer != "annotations" or not omitted_rows:
            continue
        annotation = annotation_track_params_from_mapping(slot.params)
        for name, role in OVERLAY_SLOT_REFERENCES:
            reference = getattr(annotation, name)
            if reference is not None and reference in omitted_rows:
                raise ValidationError(
                    f"annotation slot '{slot.id}' {role} '{reference}' draws feature density track "
                    f"'{omitted_rows[reference]}', which a figure leaves out when no feature matches it "
                    "(empty=omit). Start and end the annotation row at other rows, or set empty=draw.",
                    diagnostic={"code": "INPUT_INVALID"},
                )
    drawn_ids = {track.id for track in drawn}
    left_out = {row for row, track in omitted_rows.items() if track not in drawn_ids}
    kept = [slot for slot in slots if str(slot.id) not in left_out]
    if axis_index is None:
        return kept, None
    return kept, axis_index - sum(1 for slot in slots[:axis_index] if str(slot.id) in left_out)


def slot_feature_density_layer(
    slot_id: str, slot: SlotWithParams, layers: Mapping[str, FeatureDensityLayer] | None
) -> FeatureDensityLayer | None:
    """The layer a ``feature_density`` slot draws: its track's on this record, ``None`` when the record has none."""

    return (layers or {}).get(feature_density_slot_track_id(slot_id, slot.params))


def feature_density_color(layer: FeatureDensityLayer, profile: RenderProfile) -> str:
    """The track's own color, else the depth track's fill color."""

    return str(layer.track.color or profile.config.objects.depth.fill_color)


def feature_density_histogram_source(
    layer: FeatureDensityLayer, profile: RenderProfile
) -> tuple[DataFrame, DepthConfigurator]:
    """A histogram's values as the depth drawers read them: the window values from 0 to the shared top of the
    scale, without an axis (its Legend row names the top)."""

    frame = DataFrame({"position": layer.values.samples, "depth": layer.values.values})
    config = DepthConfigurator(
        window=layer.window,
        step=layer.step,
        profile=profile,
        fill_color=feature_density_color(layer, profile),
        min_depth=0.0,
        max_depth=float(layer.scale_max),
        normalize=False,
        show_axis=False,
        show_ticks=False,
    )
    return frame, config


def feature_density_legend(
    layers: Mapping[str, FeatureDensityLayer] | None, profile: RenderProfile
) -> tuple[FeatureDensityLegendSource, ...]:
    """The legend rows of a record's feature density tracks, from their drawn layers and colors."""

    depth = profile.config.objects.depth
    return tuple(
        FeatureDensityLegendSource(
            track_id=layer.track.id,
            caption=layer.caption(),
            style=layer.track.style,
            color=resolve_color_to_hex(feature_density_color(layer, profile)),
            low_color=HEATMAP_LOW_COLOR,
            max_value=float(layer.scale_max),
            max_text=layer.scale_text(layer.scale_max),
            stroke_color=depth.stroke_color,
            stroke_width=depth.stroke_width,
        )
        for layer in (layers or {}).values()
    )


def feature_density_record_layers(
    records: Sequence[SeqRecord],
    tracks: Sequence[FeatureDensityTrack] | None,
    *,
    windows: Sequence[tuple[int, int]],
    transforms: Sequence[RecordDisplayTransform],
) -> list[dict[str, FeatureDensityLayer]]:
    """Each record's feature density layers, on the scale the records drawn together share; a record's windows
    wrap round its origin when its spans may (``spans_may_cross_origin``)."""

    if not tracks:
        return [{} for _ in records]
    return feature_density_layers(
        records,
        tracks,
        windows=windows,
        wraps=[spans_may_cross_origin(record, transform) for record, transform in zip(records, transforms)],
    )
