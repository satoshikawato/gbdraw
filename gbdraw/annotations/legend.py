"""Annotation entries for the shared diagram legend."""

from __future__ import annotations

from collections.abc import Collection, Sequence

from gbdraw.annotations.models import (
    ResolvedAnnotationBundle,
    annotation_solid_fill,
    annotation_track_params_from_mapping,
    effective_annotation_style,
)
from gbdraw.legend.sources import LegendSlotSource
from gbdraw.legend.table import LegendTable
from gbdraw.render.patterns import hatch_pattern_paint


# The scale of an annotation gradient's legend bar: the start and the end of what its regions stand for.
GRADIENT_SCALE_LABELS = ("start", "end")


def sync_annotation_legend_entries(
    out: LegendTable,
    bundle: ResolvedAnnotationBundle,
    slots: Sequence[LegendSlotSource] | None,
    regions_left_out: Collection[tuple[str, int]] = (),
) -> LegendTable:
    """Append explicit annotation legend labels, one source per caption and style, for the regions some slot
    draws: none of a slot on a record it draws nothing on (``regions_left_out``: slot id and record index,
    ``LegendSources.regions_left_out``)."""

    if not slots or not bundle.annotations:
        return out
    seen: set[tuple[object, ...]] = set()
    for slot in slots:
        if slot.renderer != "annotations":
            continue
        params = annotation_track_params_from_mapping(slot.params)
        for annotation in bundle.annotations:
            if (
                annotation.set_id != params.set_id
                or (params.marks is not None and annotation.mark not in params.marks)
                or not annotation.legend_label
                or (slot.id, annotation.record_index) in regions_left_out
            ):
                continue
            style = effective_annotation_style(annotation, params)
            gradient = style.gradient if annotation.mark in {"band", "highlight"} else None
            if gradient is not None:
                # One bar per caption and pair of colours, whichever way each region runs.
                gradient_signature = (annotation.legend_label, "gradient", gradient.start_color, gradient.end_color)
                if gradient_signature in seen:
                    continue
                seen.add(gradient_signature)
                out.add_source(str(annotation.legend_label), {
                    "type": "gradient",
                    "min_color": gradient.start_color,
                    "max_color": gradient.end_color,
                    "stroke": "none",
                    "width": 0,
                    "min_label": GRADIENT_SCALE_LABELS[0],
                    "max_label": GRADIENT_SCALE_LABELS[1],
                })
                continue
            hatch = style.hatch
            signature = (
                annotation.legend_label,
                style.stroke,
                style.stroke_width,
                style.fill,
                style.fill_opacity,
                hatch.angle if hatch else None,
                hatch.spacing if hatch else None,
                hatch.color if hatch else None,
                hatch.width if hatch else None,
                hatch.cross if hatch else None,
            )
            if signature in seen:
                continue
            seen.add(signature)
            out.add_source(str(annotation.legend_label), {
                "type": "solid",
                "fill": hatch_pattern_paint(hatch) if hatch else annotation_solid_fill(annotation.mark, style),
                "stroke": style.stroke,
                "width": style.stroke_width,
                "annotation_hatch": hatch,
            })
    return out


__all__ = ["GRADIENT_SCALE_LABELS", "sync_annotation_legend_entries"]
