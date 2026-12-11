#!/usr/bin/env python
# coding: utf-8

"""
Core feature data models.

`FeatureObject.location` is a list of FeatureLocationPart tuples:
  (kind, segment_id, strand, start, end, is_last, open_start, open_end)

- kind: "block" (exon / feature block) or "line" (intron / connector)
- segment_id: zero-padded id string (e.g. "001")
- strand: "positive" / "negative" / "undefined"
- start/end: 0/1-based-ish coordinates depending on upstream parsing (kept as-is for compatibility)
- is_last: True only for the last block when its 3' end is a known biological
  end (not partial); the arrowhead is drawn there
- open_start/open_end: the feature continues past `start`/`end` (a partial end or
  a display seam); the glyph draws no cap or edge stroke there
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, List, Literal, NamedTuple, Optional, cast

from .shapes import FeatureGlyph
from ..svg.arrows import in_drawing_order
from ..layout.record_coordinates import DisplayFragment, end_over_origin


if TYPE_CHECKING:
    from .ids import SourceFeatureHash
    from .overrides import ResolvedFeatureOverride
    from .placement import FeaturePlacementAssignment


FeatureSegmentKind = Literal["block", "line"]
Strand = Literal["positive", "negative", "undefined"]


def _resolve_glyph_kind(
    *,
    is_directional: bool | None,
    glyph_kind: FeatureGlyph | None,
) -> FeatureGlyph:
    if is_directional is not None and not isinstance(is_directional, bool):
        raise ValueError("is_directional must be a Boolean or None")

    if glyph_kind is None:
        if is_directional is None:
            raise ValueError("either glyph_kind or is_directional must be provided")
        return "arrow" if is_directional else "rectangle"

    normalized = str(glyph_kind).strip().lower()
    if normalized not in {"arrow", "rectangle"}:
        raise ValueError("glyph_kind must be 'arrow' or 'rectangle'")
    resolved = cast(FeatureGlyph, normalized)
    if (
        is_directional is not None
        and is_directional != (resolved == "arrow")
    ):
        raise ValueError("glyph_kind contradicts is_directional")
    return resolved


class FeatureLocationPart(NamedTuple):
    """
    A single location segment.

    This is intentionally a NamedTuple so it supports BOTH:
      - tuple-style access: `part[0]`, `part[3]`, ...
      - attribute access: `part.kind`, `part.start`, ...
    """

    kind: FeatureSegmentKind
    segment_id: str
    strand: Strand
    start: int
    end: int
    is_last: bool
    open_start: bool = False
    open_end: bool = False
FeatureLocation = list[FeatureLocationPart]


class FeatureDisplayPart(NamedTuple):
    """Projected geometry attached to one unchanged biological feature."""

    kind: FeatureSegmentKind
    strand: Strand
    fragment: DisplayFragment

    @property
    def location(self) -> FeatureLocationPart:
        fragment = self.fragment
        return FeatureLocationPart(
            self.kind, str(fragment.part_index + 1).zfill(3), self.strand,
            fragment.display_start, fragment.display_end, fragment.biological_end,
            fragment.open_start, fragment.open_end,
        )


class FeatureObject:
    def __init__(
        self,
        feature_id: str,
        location: FeatureLocation,
        is_directional: bool | None,
        color: str,
        note: str,
        label_text: str,
        coordinates: Any,
        type: str,
        qualifiers: dict,
        record_id: Optional[str] = None,
        glyph_kind: FeatureGlyph | None = None,
    ) -> None:
        """
        Represents a general genomic feature.
        """
        self.feature_id: str = feature_id
        # Accept both raw 6-tuples and FeatureLocationPart instances for compatibility.
        self.location: FeatureLocation = [
            part if isinstance(part, FeatureLocationPart) else FeatureLocationPart(*part)
            for part in (location or [])
        ]
        self.glyph_kind: FeatureGlyph = _resolve_glyph_kind(
            is_directional=is_directional,
            glyph_kind=glyph_kind,
        )
        self.coordinates = coordinates
        self.display_parts: tuple[FeatureDisplayPart, ...] | None = None
        # Its two blocks meet over the record's origin in the feature's order and are drawn as one block there, in
        # the view it was built for (``origin_join_order``; set by the feature factory). The Circular drawer and
        # label anchors read it.
        self.joins_over_origin: bool = False
        self.color: str = color
        self.note: str = note
        self.label_text: str = label_text
        self.qualifiers: dict = qualifiers
        self.record_id: Optional[str] = record_id
        self.placement: FeaturePlacementAssignment | None = None
        self.feature_track_id: int = 0
        self.source_feature_index: int | None = None
        # The source-record feature hash that every SVG ID drawn for this
        # feature starts with (`ids.compute_source_feature_hash`).
        self.feature_hash: SourceFeatureHash | None = None
        # The source index that tells this feature from identical features of
        # its record in every rendered ID (`ids.shared_source_feature_hashes`);
        # None when no other feature of the record has its hash.
        self.rendered_instance_index: int | None = None
        # The identity-addressed edits of this feature (features/overrides.py).
        self.feature_override: ResolvedFeatureOverride | None = None
        self._feature_type: str = type
        # Frequently used derived attribute (historically added dynamically elsewhere)
        self.strand: Strand = self.location[0].strand if self.location else "undefined"

    @property
    def feature_type(self) -> str:
        """Preferred name for the feature kind (e.g. CDS, tRNA, repeat_region)."""
        return self._feature_type

    @feature_type.setter
    def feature_type(self, value: str) -> None:
        self._feature_type = value

    @property
    def is_directional(self) -> bool:
        """Backward-compatible directionality derived from the stored glyph."""

        return self.glyph_kind == "arrow"

    @property
    def type(self) -> str:
        """Backward-compatible alias for `feature_type`."""
        return self._feature_type

    @type.setter
    def type(self, value: str) -> None:
        self._feature_type = value

    def __str__(self) -> str:
        lines: List[str] = []
        if self.feature_id:
            lines.append(f"ID: {self.feature_id}")
        if self.feature_type:
            lines.append(f"Type: {self.feature_type}")
        if self.location:
            lines.append(f"Location: {self.location}")
        if self.coordinates:
            lines.append(f"Coordinates: {self.coordinates}")
        if self.is_directional is not None:
            lines.append(f"Is directional: {self.is_directional}")
        if self.color:
            lines.append(f"Color: {self.color}")
        if self.note:
            lines.append(f"Note: {self.note}")
        if self.label_text:
            lines.append(f"Label text: {self.label_text}")
        return "\n".join(lines)

class GeneObject(FeatureObject):
    def __init__(
        self,
        feature_id: str,
        location: FeatureLocation,
        is_directional: bool | None,
        color: str,
        note: str,
        product: str,
        gene_biotype: str,
        gene: str,
        label_text: str,
        coordinates: Any,
        type: str,
        qualifiers: dict,
        record_id: Optional[str] = None,
        glyph_kind: FeatureGlyph | None = None,
    ) -> None:
        """
        Represents a gene, inheriting from FeatureObject.
        """
        super().__init__(
            feature_id,
            location,
            is_directional,
            color,
            note,
            label_text,
            coordinates,
            type,
            qualifiers,
            record_id=record_id,
            glyph_kind=glyph_kind,
        )
        self.gene_biotype: str = gene_biotype
        self.product: str = product
        self.gene: str = gene

    def __str__(self) -> str:
        base_str = super().__str__()
        additional_info = []
        if self.gene_biotype:
            additional_info.append(f"Gene Biotype: {self.gene_biotype}")
        if self.gene:
            additional_info.append(f"Gene: {self.gene}")
        if self.product:
            additional_info.append(f"Product: {self.product}")
        return base_str + "\n" + "\n".join(additional_info) if additional_info else base_str

class RepeatObject(FeatureObject):
    def __init__(
        self,
        feature_id: str,
        location: FeatureLocation,
        is_directional: bool | None,
        color: str,
        note: str,
        rpt_family: str,
        rpt_type: str,
        label_text: str,
        coordinates: Any,
        type: str,
        qualifiers: dict,
        record_id: Optional[str] = None,
        glyph_kind: FeatureGlyph | None = None,
    ) -> None:
        """
        Represents a repeat region, inheriting from FeatureObject.
        """
        super().__init__(
            feature_id,
            location,
            is_directional,
            color,
            note,
            label_text,
            coordinates,
            type,
            qualifiers,
            record_id=record_id,
            glyph_kind=glyph_kind,
        )
        self.rpt_family: str = rpt_family
        self.rpt_type: str = rpt_type

    def __str__(self) -> str:
        base_str = super().__str__()
        additional_info = []
        if self.rpt_family:
            additional_info.append(f"Repeat Family: {self.rpt_family}")
        if self.rpt_type:
            additional_info.append(f"Repeat Type: {self.rpt_type}")
        return base_str + "\n" + "\n".join(additional_info) if additional_info else base_str


class LinearDrawnPart(NamedTuple):
    """One part a Linear feature draws: its location and the wrap row it is drawn in (0 when the record
    does not wrap)."""

    location: FeatureLocationPart
    row: int


def circular_drawn_parts(feature: FeatureObject, total_length: int) -> FeatureLocation:
    """The parts a Circular feature is drawn with, in the drawing's coordinates (a circle of ``total_length``) and in
    drawing order (``in_drawing_order``: lines under blocks): its display parts when the record is projected (a
    display start, a crop, a shared circle), else its location. A feature whose two parts are drawn as one block
    (``FeatureObject.joins_over_origin``) has them as one part, with no split where they meet
    (``_joined_over_origin``). The feature path, the leader anchor, the label candidate and label placement read
    these parts."""

    if feature.display_parts is None:
        parts = _joined_over_origin(feature, total_length) or feature.location
    else:
        parts = _joined_at_origin(feature, total_length)
    return in_drawing_order(parts, lambda part: part.kind)


def _joined(low: FeatureLocationPart, high: FeatureLocationPart, total_length: int) -> FeatureLocationPart:
    """``low`` and the part ``high`` it meets at its end as one block, from the start of ``low`` to the end of
    ``high`` (``end_over_origin``: over the origin, or round the whole circle), so no stroked edge crosses the feature
    where they meet (OV-3866); its arrowhead stays at its 3' end."""

    return low._replace(
        end=end_over_origin(int(low.start), int(high.end), total_length),
        is_last=low.is_last or high.is_last, open_end=high.open_end,
    )


def _joined_over_origin(feature: FeatureObject, total_length: int) -> FeatureLocation | None:
    """The two blocks of an unprojected feature drawn as one block (``FeatureObject.joins_over_origin``, e.g. a D-loop
    as ``join(end..genome,1..start)``) as that block, else None: its location runs in the order ``origin_join_order``
    gives, the first part's 3' end meeting the second part's 5' end, at the first part's end on the plus strand and
    at its start on the minus strand."""

    if not feature.joins_over_origin:
        return None
    first, second = [part for part in feature.location if part.kind == "block"]
    low, high = (second, first) if first.strand == "negative" else (first, second)
    return [_joined(low, high, total_length)]


def _joined_at_origin(feature: FeatureObject, total_length: int) -> FeatureLocation:
    """The display pieces of a projected feature, the two that meet at its contact as one piece when its two parts
    are drawn as one block (``FeatureObject.joins_over_origin``).

    Its parts are built in the order ``origin_join_order`` gives, so in traversal order the last piece of the first
    part ends at its 3' end and the first piece of the second part starts at its 5' end: on the display axis
    (``total_length``, its length; on a whole circle a display start may put the contact at its ends) the first
    meets the second at its high end when the display runs forward (``DisplayFragment.orientation``), at its low
    end when it runs backward."""

    display_parts = feature.display_parts or ()
    coords = [part.location for part in display_parts]
    if not feature.joins_over_origin:
        return coords
    blocks = [index for index, part in enumerate(display_parts) if part.kind == "block"]
    first = [index for index in blocks if display_parts[index].fragment.part_index == 0]
    second = [index for index in blocks if display_parts[index].fragment.part_index == 1]
    if not first or not second:
        return coords
    pair = (coords[first[-1]], coords[second[0]])
    low, high = pair if display_parts[first[-1]].fragment.orientation == 1 else pair[::-1]
    if (int(low.end) - int(high.start)) % total_length:
        return coords
    joined = _joined(low, high, total_length)
    return [joined if coord is low else coord for coord in coords if coord is not high]


def linear_drawn_parts(feature: FeatureObject) -> list[LinearDrawnPart]:
    """The parts a Linear feature draws, in drawing order (``in_drawing_order``: lines under blocks): its
    projected display parts when it has them, else its location."""

    if feature.display_parts is None:
        parts = [LinearDrawnPart(part, 0) for part in feature.location]
    else:
        parts = [LinearDrawnPart(part.location, part.fragment.row) for part in feature.display_parts]
    return in_drawing_order(parts, lambda part: part.location.kind)


__all__ = [
    "FeatureLocation",
    "FeatureLocationPart",
    "FeatureObject",
    "FeatureSegmentKind",
    "GeneObject",
    "LinearDrawnPart",
    "RepeatObject",
    "Strand",
    "circular_drawn_parts",
    "linear_drawn_parts",
]
