"""Surface-neutral serialization of resolved track-slot geometry.

Each record's entry also carries its ``recordKey`` and its drawn ``axis``
(``CircularAxisGeometry`` or ``LinearAxisGeometry``): where the axis lies and
which source base each drawn base shows, so the Web maps a pointer on the
drawing to a record position without measuring drawn shapes. The coordinates
are in the local frame of the record's drawn group (the innermost ``g`` that
carries ``data-gbdraw-record-index``, outside any record definition and other
than a drawn annotation's group), so a
Layout edit move of the record keeps them right.
"""

from __future__ import annotations

from collections.abc import MutableMapping
from dataclasses import dataclass, field
from typing import Literal, Mapping, Sequence, TypedDict

from Bio.SeqRecord import SeqRecord

from gbdraw.contract_shapes import ResolvedTrackSlotGeometry
from gbdraw.features.ids import SourceFeatureHash
from gbdraw.features.placement import FeaturePlacementSlot
from gbdraw.layout.record_coordinates import RecordDisplayTransform
from gbdraw.layout.record_transform import spans_may_cross_origin
from gbdraw.svg.circular_arcs import position_angle


class AxisSourceMap(TypedDict):
    """Which source base a drawn base shows.

    The drawn bases are numbered 0 to ``drawnLength - 1`` along the axis (the
    display index); display index ``i`` shows source base
    ``(anchorBase - 1 + step * i) mod sourceLength + 1`` (1-based, the input
    file's coordinates; ``step`` -1 on a reverse-complemented record).
    ``recordBase`` is the source base of the drawn record's first base (its
    feature coordinates count from it): record base ``k`` (0-based) is source
    base ``(recordBase - 1 + step * k) mod sourceLength + 1``.
    ``isCircular`` says whether a span may cross the record's origin (``spans_may_cross_origin``,
    the annotation resolver's rule): the record is drawn as circular (``RecordDisplayTransform.is_circular``,
    which the record planner sets from ``ResolvedRecordProvenance.is_circular``) and no region was
    applied to it.
    """

    anchorBase: int
    recordBase: int
    step: Literal[-1, 1]
    sourceLength: int
    drawnLength: int
    isCircular: bool


class _AxisFeatureFields(TypedDict, total=False):
    """What either kind of axis says about the features its record draws.

    ``drawnMiddles`` maps the stable feature ID (the catalog's ``stable_feature_id``)
    of each feature whose catalog row has more than one part to the display
    position (bases from display index 0, in half bases) of the middle of what the
    record's drawing draws for it: its blocks and connector lines from its first
    drawn base to its last, over the origin only where a span may cross it. It is
    written only when there is one. Both axis kinds carry it, since both modes draw
    a feature in pieces and the Web orders features the same way in both.
    """

    drawnMiddles: dict[str, float]


class _CircularAxisGeometryFields(TypedDict):
    kind: Literal["circular"]
    radiusPx: float
    bandInnerPx: float
    bandOuterPx: float
    startAngleDeg: float
    degreesPerBp: float
    source: AxisSourceMap


class CircularAxisGeometry(_CircularAxisGeometryFields, _AxisFeatureFields):
    """A Circular record's axis: centred on the frame's origin.

    Display offset ``d`` (bp from the drawn start) lies at the angle
    ``startAngleDeg + degreesPerBp * d`` (degrees, SVG orientation). The band
    ``bandInnerPx``..``bandOuterPx`` is the radial extent of the drawn feature
    tracks.
    """


class LinearAxisRow(TypedDict):
    """One drawn row of a Linear record: display offsets ``displayStart``..``displayEnd``
    run from ``xStartPx`` to ``xEndPx`` on the axis at ``yPx``; the feature tracks
    lie between ``bandTopPx`` and ``bandBottomPx``."""

    xStartPx: float
    xEndPx: float
    yPx: float
    bandTopPx: float
    bandBottomPx: float
    displayStart: int
    displayEnd: int


class _LinearAxisGeometryFields(TypedDict):
    kind: Literal["linear"]
    rows: list[LinearAxisRow]
    source: AxisSourceMap


class LinearAxisGeometry(_LinearAxisGeometryFields, _AxisFeatureFields):
    """A Linear record's axis: one row, or one per Wrap Rows row, top to bottom."""


class RadialExtent(TypedDict):
    """A drawn track's radial extent (inner and outer radius, px)."""

    innerPx: float
    outerPx: float


class CircularTrackSlotEntry(TypedDict):
    """One resolved track slot of a Circular record: its identity, renderer, side and radial size."""

    slotIndex: int
    slotId: str
    renderer: str
    side: str
    widthPx: float
    widthFactor: float | None
    radiusFactor: float
    innerGapPx: float
    outerGapPx: float
    compressed: bool
    source: Literal["resolved"]


class _CircularTrackSlotRecordFields(TypedDict):
    recordIndex: int
    recordId: str
    recordLabel: str
    recordKey: str
    axisRadiusPx: float
    axis: CircularAxisGeometry
    slots: list[CircularTrackSlotEntry]


class CircularTrackSlotRecord(_CircularTrackSlotRecordFields, total=False):
    """One drawn Circular record's track-slot geometry. ``featurePlacementTargets`` is present only when the
    drawing has a feature slot (``attach_feature_placement_targets`` writes it); ``definitionFontSizePx`` only
    when an Auto centre definition is drawn smaller than the config's size (the size it is drawn at);
    ``labelFontSizePx`` only when no surface set the feature labels' size (the size they are drawn at)."""

    featurePlacementTargets: list[dict[str, object]]
    definitionFontSizePx: float
    labelFontSizePx: float


@dataclass(frozen=True)
class RecordAxisInput:
    """One drawn record as its axis is built from: the record, its identity in the
    Result (``recordKey``), and the transform it is drawn by (the plan's, or
    ``bind_record_transforms``' for a record no plan bound one to), and the
    record position of the middle of what its drawing draws for each feature whose
    source has more than one part (``FeatureBuildResult.drawn_middles``)."""

    record: SeqRecord
    record_key: str
    transform: RecordDisplayTransform
    drawn_middles: Mapping[SourceFeatureHash, float] = field(default_factory=dict)

    @classmethod
    def of_records(
        cls,
        records: Sequence[SeqRecord],
        record_keys: Sequence[str],
        transforms: Sequence[RecordDisplayTransform],
        drawn_middles: Sequence[Mapping[SourceFeatureHash, float]],
    ) -> list[RecordAxisInput]:
        """One input per drawn record, in drawing order."""

        return [
            cls(record, str(record_key), transform, drawn_middles=middles)
            for record, record_key, transform, middles in zip(
                records, record_keys, transforms, drawn_middles, strict=True
            )
        ]

    def source(self) -> AxisSourceMap:
        """Which source base each drawn base of the record shows."""

        transform = self.transform
        return {
            # The first drawn base (on a circle several records share, at the record's offset on it).
            "anchorBase": transform.display_index_to_source_base(0 if transform.circle is None else transform.circle.offset),
            "recordBase": transform.source_base,
            "step": transform.source_step,
            "sourceLength": int(transform.length),
            "drawnLength": len(self.record.seq),
            "isCircular": spans_may_cross_origin(self.record, transform),
        }

    def display_middles(self) -> dict[str, float]:
        """``drawn_middles`` on the display axis, by stable feature ID (the axis's ``drawnMiddles``): a record
        position maps as the record's base boundaries do (``local_boundary_to_display_offset``), counted from the
        record's first drawn base on a circle it shares."""

        transform = self.transform
        first = 0 if transform.circle is None else transform.circle.offset
        middles: dict[str, float] = {}
        for stable_id, middle in sorted(self.drawn_middles.items()):
            boundary = int(middle)
            display = transform.local_boundary_to_display_offset(boundary) - first + (middle - boundary)
            middles[stable_id] = int(display) if display.is_integer() else display
        return middles


def circular_axis_geometry(
    drawn: RecordAxisInput,
    *,
    radius_px: float,
    feature_bands: Sequence[RadialExtent],
) -> CircularAxisGeometry:
    """The axis of one Circular record; the band spans ``feature_bands`` (the axis alone without one)."""

    source = drawn.source()
    drawn_length = source["drawnLength"]
    start_angle = position_angle(0, drawn_length)
    degrees_per_bp = position_angle(1, drawn_length) - start_angle
    place = drawn.transform.circle
    if place is not None:
        # A record that shares its circle starts at its offset on it, at the circle's scale.
        start_angle = position_angle(place.offset, place.length)
        degrees_per_bp = position_angle(1, place.length) - position_angle(0, place.length)
    axis: CircularAxisGeometry = {
        "kind": "circular",
        "radiusPx": float(radius_px),
        "bandInnerPx": min((band["innerPx"] for band in feature_bands), default=float(radius_px)),
        "bandOuterPx": max((band["outerPx"] for band in feature_bands), default=float(radius_px)),
        "startAngleDeg": start_angle,
        "degreesPerBp": degrees_per_bp,
        "source": source,
    }
    middles = drawn.display_middles()
    if middles:
        axis["drawnMiddles"] = middles
    return axis


def linear_axis_geometry(
    drawn: RecordAxisInput,
    *,
    rows: Sequence[tuple[float, float, float]],
    row_length_bp: int,
    px_per_bp: float,
) -> LinearAxisGeometry:
    """The axis of one Linear record from each row's ``(axis y, band top, band bottom)``.

    Row ``r`` shows the display offsets from ``r * row_length_bp``; every row
    starts at x 0 of the record's frame.
    """

    source = drawn.source()
    drawn_length = source["drawnLength"]
    payload: list[LinearAxisRow] = []
    for row_index, (axis_y, band_top, band_bottom) in enumerate(rows):
        start = row_index * row_length_bp
        end = min(drawn_length, start + row_length_bp)
        payload.append(
            {
                "xStartPx": 0.0,
                "xEndPx": float((end - start) * px_per_bp),
                "yPx": float(axis_y),
                "bandTopPx": float(band_top),
                "bandBottomPx": float(band_bottom),
                "displayStart": int(start),
                "displayEnd": int(end),
            }
        )
    axis: LinearAxisGeometry = {"kind": "linear", "rows": payload, "source": source}
    middles = drawn.display_middles()
    if middles:
        axis["drawnMiddles"] = middles
    return axis


# The attribute a drawing carries its resolved track-slot geometry in.
TRACK_SLOT_GEOMETRY_ATTR = "_gbdraw_track_slot_geometry"


def attach_track_slot_geometry(canvas: object, geometry: Mapping[str, object]) -> None:
    """Record a drawing's resolved track-slot geometry on it, where ``collect_track_slot_geometry_records`` reads it."""

    setattr(canvas, TRACK_SLOT_GEOMETRY_ATTR, geometry)


def note_drawn_label_size(canvas: object, size_px: float) -> None:
    """Write the one size a Circular figure's feature labels are drawn at into its records' geometry, when no surface set
    it: the request and the Session keep Auto (OIPC-C02)."""

    geometry: ResolvedTrackSlotGeometry = getattr(canvas, TRACK_SLOT_GEOMETRY_ATTR)
    for record_geometry in geometry["records"]:
        record_geometry["labelFontSizePx"] = size_px


def attach_feature_placement_targets(
    records: Sequence[CircularTrackSlotRecord] | Sequence[MutableMapping[str, object]],
    slot: FeaturePlacementSlot | None,
) -> None:
    """Give each record's geometry the placement targets its feature slot supports (no slot: none written)."""

    if slot is None:
        return
    targets = slot.supported_targets()
    for record_geometry in records:
        record_geometry["featurePlacementTargets"] = targets


def collect_track_slot_geometry_records(
    canvas: object,
    *,
    result_index: int,
    result_name: str,
) -> list[dict[str, object]]:
    """Copy track-slot geometry from a canvas and add result identity."""

    geometry = getattr(canvas, TRACK_SLOT_GEOMETRY_ATTR, None)
    if not isinstance(geometry, Mapping):
        return []
    records = geometry.get("records")
    if not isinstance(records, Sequence) or isinstance(records, (str, bytes)):
        return []
    copied_records: list[dict[str, object]] = []
    for record in records:
        if not isinstance(record, Mapping):
            continue
        copied_record = dict(record)
        copied_record["resultIndex"] = int(result_index)
        copied_record["resultName"] = str(result_name)
        slots = copied_record.get("slots")
        if isinstance(slots, Sequence) and not isinstance(slots, (str, bytes)):
            copied_record["slots"] = [
                dict(slot) for slot in slots if isinstance(slot, Mapping)
            ]
        else:
            copied_record["slots"] = []
        copied_records.append(copied_record)
    return copied_records


def resolved_track_slot_geometry(
    *,
    mode: Literal["circular", "linear"],
    records: Sequence[Mapping[str, object]],
) -> ResolvedTrackSlotGeometry | None:
    """The geometry of the collected records; ``None`` when no Result has any."""

    if not records:
        return None
    return {
        "schema": 1,
        "mode": mode,
        "source": "resolved",
        "records": [dict(record) for record in records],
    }


__all__ = [
    "AxisSourceMap",
    "CircularAxisGeometry",
    "LinearAxisGeometry",
    "LinearAxisRow",
    "RadialExtent",
    "RecordAxisInput",
    "circular_axis_geometry",
    "linear_axis_geometry",
    "collect_track_slot_geometry_records",
    "resolved_track_slot_geometry",
]
