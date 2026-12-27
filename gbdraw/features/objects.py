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

from collections.abc import Callable, Sequence, Set
from typing import TYPE_CHECKING, Any, List, Literal, NamedTuple, Optional, TypeVar, cast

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
        # Where its parts, in the order it draws them in the view it was built for, touch in the feature's own
        # order (``part_contacts``; set by the feature factory): the drawers draw them as one block where the
        # drawing meets them (``feature_runs``), and the label anchors read that block.
        self.part_contacts: frozenset[int] = frozenset()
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


class RunPiece(NamedTuple):
    """One drawn piece of a feature as the run rule (``feature_runs``) reads it: its kind, location part
    (``segment_id``) and bounds (``location``), the direction the feature runs along the axis there
    (``orientation``, 1 or -1), and the wrap row it is drawn in."""

    location: FeatureLocationPart
    orientation: int
    row: int = 0

    @property
    def part(self) -> int:
        """The index of its location part in the order the feature draws its parts (``part_contacts``)."""

        return int(self.location.segment_id) - 1


_Piece = TypeVar("_Piece")


def display_run_piece(part: FeatureDisplayPart) -> RunPiece:
    """A display fragment of a projected feature as the run rule reads it: its location part is its
    ``part_index``, its direction the fragment's ``orientation``."""

    return RunPiece(part.location, part.fragment.orientation, part.fragment.row)


def location_run_piece(part: FeatureLocationPart) -> RunPiece:
    """A location part of a feature drawn without a display projection as the run rule reads it: the feature
    runs along its strand."""

    return RunPiece(part, -1 if part.strand == "negative" else 1)


def feature_pieces(feature: FeatureObject) -> list[RunPiece]:
    """The pieces a feature draws, in its traversal order: its display fragments when it is projected, else its
    location parts. Each is open at an end where the feature goes on into the piece next to it (``goes_on``), so a
    run (``runs``) that a cut of the drawing (a Linear wrap row break, the Linear display cut) ends is open there,
    as a part the same cut goes through is (OV-4056)."""

    pieces = (
        [location_run_piece(part) for part in feature.location] if feature.display_parts is None
        else [display_run_piece(part) for part in feature.display_parts]
    )
    return [
        piece._replace(location=piece.location._replace(
            open_start=piece.location.open_start or low, open_end=piece.location.open_end or high,
        ))
        for piece, (low, high) in zip(pieces, going_on_ends(pieces, feature.part_contacts))
    ]


def going_on_ends(pieces: Sequence[RunPiece], contacts: Set[int]) -> list[tuple[bool, bool]]:
    """For each of ``pieces`` (in the feature's traversal order), whether the feature goes on past its low and its
    high end on the display axis: into the piece after it, or from the piece before it (``goes_on``). The one rule
    of the ends a feature's drawing leaves open for its neighbour (OV-4056): its blocks (``feature_pieces``) and the
    parts of a region's mark, its underlay among them (``annotations.models.mark_parts``), read it."""

    links = [goes_on(last, piece, contacts) for last, piece in zip(pieces, pieces[1:])]
    return [
        (entered, left) if piece.orientation == 1 else (left, entered)
        for piece, entered, left in zip(pieces, [False, *links], [*links, False])
    ]


def runs(
    pieces: Sequence[_Piece], read: Callable[[_Piece], RunPiece], contacts: Set[int], circle_length: int | None
) -> list[list[_Piece]]:
    """``pieces`` (in the feature's traversal order, each read by ``read``) in the runs that are drawn as one piece:
    the one rule of which drawn pieces of a feature are one (D-232).

    A piece goes on from the run before it where the feature goes on from that run's last piece into it
    (``goes_on``), in the same wrap row, and it starts where that run ends, read in the feature's direction. On a circle (``circle_length``) it may start there
    over the end of the axis: a part that a display start cuts at the axis end (OV-4053), a connector over the
    record's origin in two pieces (``connector_gaps``), parts that touch over the origin (OV-3866). A Linear axis
    (``circle_length`` None) has two ends, and a wrap row break cuts a run. A record on a circle it shares with other
    records is cut at the two ends of its arc, next to the gaps to the other records: the pieces there do not meet
    and stay apart."""

    result: list[list[_Piece]] = []
    for piece in pieces:
        if result and _continues(read(result[-1][-1]), read(piece), contacts, circle_length):
            result[-1].append(piece)
        else:
            result.append([piece])
    return result


def goes_on(last: RunPiece, piece: RunPiece, contacts: Set[int]) -> bool:
    """Whether the feature goes on from the piece ``last`` into the piece after it in its traversal order: a piece
    of the same kind and of the same location part, or of the next one that its part touches in the feature's own
    order (``contacts``, ``part_contacts``). Where the drawing does not put the two next to each other (``runs``) a
    cut separates them, and the feature goes on past their ends there (``feature_pieces``)."""

    before, after = last.location, piece.location
    return before.kind == after.kind and (
        before.segment_id == after.segment_id or (piece.part == last.part + 1 and last.part in contacts)
    )


def _continues(last: RunPiece, piece: RunPiece, contacts: Set[int], circle_length: int | None) -> bool:
    """Whether ``piece`` goes on from ``last`` as one drawn piece (``runs``): the feature goes on, and the drawing
    puts the two next to each other, on one wrap row."""

    if last.row != piece.row or not goes_on(last, piece, contacts):
        return False
    before, after = last.location, piece.location
    gap = after.start - before.end if last.orientation == 1 else before.start - after.end
    return gap == 0 if circle_length is None else gap % circle_length == 0


def feature_runs(feature: FeatureObject, circle_length: int | None) -> list[list[RunPiece]]:
    """The pieces a feature draws (``feature_pieces``) in the runs drawn as one piece (``runs``): on a circle of
    ``circle_length`` in Circular, on a Linear axis when None."""

    return runs(feature_pieces(feature), _as_read, feature.part_contacts, circle_length)


def _as_read(piece: RunPiece) -> RunPiece:
    return piece


def run_ends(run: Sequence[RunPiece]) -> tuple[RunPiece, RunPiece]:
    """The pieces at the low and the high end of a run (``runs``) on the display axis."""

    return (run[0], run[-1]) if run[0].orientation == 1 else (run[-1], run[0])


def run_span(run: Sequence[RunPiece], circle_length: int | None) -> tuple[int, int]:
    """Where a run (``runs``) starts and ends: at the start of its low end piece and the end of its high one; on a
    circle (``circle_length``) an end before the start for a run over the end of the axis, one circle after the
    start for a run of pieces that meet round the whole circle (``end_over_origin``). A run of one piece keeps its
    own bounds: a part with no length (an INSDC between position, ``500^501``) is not the whole circle."""

    low, high = run_ends(run)
    if len(run) == 1:
        return low.location.start, low.location.end
    start = low.location.start
    end = high.location.end
    return start, end if circle_length is None else end_over_origin(start, end, circle_length)


def run_location(run: Sequence[RunPiece], circle_length: int | None) -> FeatureLocationPart:
    """One run (``runs``) as the one piece it is drawn as (``run_span``): open where its end pieces are, last where
    one of its pieces is (so the arrowhead stays at the feature's 3' end)."""

    low, high = run_ends(run)
    if len(run) == 1:
        return low.location
    start, end = run_span(run, circle_length)
    return low.location._replace(
        start=start, end=end, is_last=any(piece.location.is_last for piece in run),
        open_start=low.location.open_start, open_end=high.location.open_end,
    )


def circular_drawn_parts(feature: FeatureObject, total_length: int) -> FeatureLocation:
    """The parts a Circular feature is drawn with, on a circle of ``total_length`` and in drawing order
    (``in_drawing_order``: lines under blocks): its pieces (``feature_pieces``: its display fragments when the record
    is projected, a display start, a crop or a shared circle, else its location parts), each run of them
    (``feature_runs``) as one part (``run_location``). The feature path, the leader anchor, the label candidate and
    label placement read these parts."""

    parts = [run_location(run, total_length) for run in feature_runs(feature, total_length)]
    return in_drawing_order(parts, lambda part: part.kind)


def linear_drawn_parts(feature: FeatureObject) -> list[LinearDrawnPart]:
    """The parts a Linear feature draws, in drawing order (``in_drawing_order``: lines under blocks): its pieces
    (``feature_pieces``), each run of them (``feature_runs``: touching parts in the feature's own order, on one row)
    as one part."""

    parts = [LinearDrawnPart(run_location(run, None), run[0].row) for run in feature_runs(feature, None)]
    return in_drawing_order(parts, lambda part: part.location.kind)


__all__ = [
    "FeatureLocation",
    "FeatureLocationPart",
    "FeatureObject",
    "FeatureSegmentKind",
    "GeneObject",
    "LinearDrawnPart",
    "RepeatObject",
    "RunPiece",
    "Strand",
    "circular_drawn_parts",
    "display_run_piece",
    "feature_pieces",
    "feature_runs",
    "goes_on",
    "going_on_ends",
    "linear_drawn_parts",
    "location_run_piece",
    "run_ends",
    "run_location",
    "run_span",
    "runs",
]
