"""The parts one Circular record is assembled from, grouped by what they describe.

The API builds them for each record (``gbdraw.api.diagram``): the record and
its data frames, the requested track slots and region annotations, and how the
record's definition is presented. ``CircularPlannedTracks`` is what annotation
planning makes of the track inputs; the drawing reads only it, never the
requested slots.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Callable, Mapping, NamedTuple, Sequence

from Bio.SeqRecord import SeqRecord
from pandas import DataFrame

from ...analysis.conservation import DrawnConservationRing
from ...analysis.depth_tracks import DepthTrackData
from ...analysis.feature_density import FeatureDensityLayer
from ...analysis.skew import DeviationSpreads
from ...annotations import AnnotationOptions, ResolvedAnnotationBundle, ResolvedAnnotationTrack
from ...labels.circular import DrawnLabelPass
from ...layout.record_coordinates import RecordDisplayTransform
from ...render.groups.circular.definition import CircularDefinitionProfile
from ...tracks import CircularTrackSlot

if TYPE_CHECKING:
    from gbdraw.api.requests import RecordPresentation


@dataclass(frozen=True, slots=True)
class CircularRecordData:
    """The record and the data the API computed for it.

    ``gc_df`` is the GC frame of the request's dinucleotide;
    ``dinucleotide_dataframes`` holds one frame per dinucleotide a slot draws,
    read by its content and skew slots alike (``skew_df``).
    ``depth_track_count_value`` is the number of depth tracks the request
    declares (``None``: count ``depth_tracks``).
    """

    gb_record: SeqRecord
    gc_df: DataFrame
    depth_df: DataFrame | None = None
    depth_tracks: Sequence[DepthTrackData] | None = None
    depth_track_count_value: int | None = None
    # The rings the record draws, outermost first (``resolve_drawn_conservation_rings``).
    conservation_rings: Sequence[DrawnConservationRing] | None = None
    conservation_min_identity: float = 0.0
    dinucleotide_dataframes: dict[str, DataFrame] | None = None
    # The record's feature density layers by track id.
    feature_density: Mapping[str, FeatureDensityLayer] | None = None
    # The spread of each GC column over the records drawn on one circle (``shared_deviation_spreads``), which their
    # GC tracks read their mean and deviation scale from; None: the record's own.
    deviation_spreads: DeviationSpreads | None = None


@dataclass(frozen=True, slots=True)
class CircularTrackInputs:
    """The record's requested track slots and region annotations, before annotation planning.

    ``annotation_record_index`` is the record's index on its canvas: its
    record key, its annotation rows and its definition group read it.
    """

    circular_track_slots: list[CircularTrackSlot] | None = None
    # True when the reader gave no stack: ``circular_track_slots`` is then None or the list the
    # engine built (rings, depth tracks; a grid's records get the grid's), and region sets get
    # their slots on it as on the default list (OV-2820).
    implicit_track_stack: bool = False
    circular_track_axis_index: int | None = None
    annotations: AnnotationOptions | ResolvedAnnotationBundle | None = None
    annotation_record_index: int = 0


@dataclass(frozen=True, slots=True)
class CircularCircleUnit:
    """One record drawn on a circle it shares with other records.

    ``transform`` places it there (``RecordDisplayTransform.circle``); ``record_index`` is its index among the
    figure's records, which its record key, its feature inputs and its groups read.
    """

    record: CircularRecordData
    transform: RecordDisplayTransform
    record_index: int


class CircularRibbonEnd(NamedTuple):
    """One end of a ribbon: its record, and its first and last base as the match names them on the drawn record
    (1-based, the first greater than the last on the reverse strand)."""

    record_index: int
    record_key: str
    record_id: str
    start: int
    end: int


@dataclass(frozen=True, slots=True)
class CircularRibbon:
    """One match between two spans of the records on one circle, as angles: the radius is the layout's to give.

    ``pieces`` are the query's start and end and the subject's start and end in degrees (the SVG frame), one piece
    per part of the match that neither end's record cuts.
    """

    query: CircularRibbonEnd
    subject: CircularRibbonEnd
    pieces: tuple[tuple[float, float, float, float], ...]
    fill: str


@dataclass(frozen=True, slots=True)
class CircularOneCircle:
    """Several records drawn one after another on one circle (``gbdraw.layout.record_units.circle_units``).

    ``units`` are the drawn records in drawing order; ``hidden_count`` records shorter than ``min_length_bp``
    are not drawn, and the definition says how many there are. ``display_length`` is the circle's length in
    display bases, records and gaps together. ``record_band``: a band outside the tracks names the records.
    ``ribbons`` are the matches between drawn records, in drawing order, painted at ``ribbon_opacity``.
    ``record_colors`` are the colors of the records that have one, by record index
    (``gbdraw.layout.record_colors.record_colors``): their ribbons and their arcs on the band read them.
    """

    units: tuple[CircularCircleUnit, ...]
    display_length: int
    hidden_count: int
    min_length_bp: int
    record_band: bool
    ribbons: tuple[CircularRibbon, ...]
    ribbon_opacity: float
    record_colors: Mapping[int, str]


class CircularPlannedTracks(NamedTuple):
    """What annotation planning made of one record's track inputs, and what the drawing reads of them.

    ``slots``, ``annotations`` and ``annotation_track_layouts`` are the
    planned ones; ``circular_track_axis_index`` and ``annotation_record_index``
    are the track inputs' (``CircularTrackInputs``).
    """

    slots: list[CircularTrackSlot] | None
    annotations: ResolvedAnnotationBundle
    annotation_track_layouts: dict[str, ResolvedAnnotationTrack]
    circular_track_axis_index: int | None
    annotation_record_index: int


@dataclass(frozen=True, slots=True)
class CircularDefinitionFont:
    """The Circular definition font a figure asks for: a set size (the default) or Auto.

    A set size is drawn as the config gives it. With ``auto`` no surface set
    it: the config's size is the Auto start, and when the definition at that
    size meets a drawn track the record draws it at the first size of the font
    grid at which no line meets one, with the tracks and labels as at the start
    size (AUTO-DEFINITION-FONT-SHRINK). ``figure_px`` is the size a
    multi-record canvas chose for all of its records. ``set_paths`` are the
    config paths the caller set, as the label-fit rows read them
    (``with_fit_row_overrides``): a set line interval stays at every size.
    """

    auto: bool = False
    figure_px: float | None = None
    set_paths: frozenset[str] = frozenset()


class CircularDefinitionFontFit(NamedTuple):
    """An Auto definition as one record drew it: the drawn size, and whether its text at another size meets no
    track, with the tracks and labels as drawn. A multi-record canvas reads it to draw one size on every record."""

    drawn_px: float
    clears: Callable[[float], bool]


@dataclass(frozen=True, slots=True)
class CircularPresentationInputs:
    """How the record is shown: its names, its definition, its centre and its display transform.

    ``species``, ``strain`` and ``plot_title`` are the names the definition
    draws (``None``: none given). ``layout_definition_profile`` is the
    definition the tracks are placed around when it differs from the drawn
    one; ``definition_record_count`` and ``definition_position`` keep the
    values a single-record figure draws unless a caller sets them. ``label_pass`` says which horizontal labels
    may be packed (``DrawnLabelPass``: "packed", "packed_to_fit", or none with "todays", CP-D11).
    """

    species: str | None
    strain: str | None
    plot_title: str | None
    label_pass: DrawnLabelPass
    definition_position: str = "center"
    definition_profile: CircularDefinitionProfile = "full"
    layout_definition_profile: CircularDefinitionProfile | None = None
    definition_group_id: str | None = None
    definition_record_count: int = 1
    center_reserved_radius: float | None = None
    definition_font: CircularDefinitionFont = CircularDefinitionFont()
    record_transform: RecordDisplayTransform | None = None
    record_presentation: RecordPresentation | None = None
