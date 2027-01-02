"""The transform a sequence record is drawn by, read from the record itself.

``record_coordinates`` stays free of record objects; this module reads a
record's coordinate map and annotations. ``detected_topology`` is the one
reading of a record's ``topology`` annotation (the record planner's and this
module's), and ``drawn_circular`` the one decision whether a record is drawn
as circular (the drawing's and the Worker extractions'); ``unset_record_transform``
is the transform the planner binds to a record given in memory with no display
option, the one transform of a record no plan bound one to.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Literal

from Bio.SeqRecord import SeqRecord

from gbdraw.core.record_metadata import _read_coord_map, _source_period
from gbdraw.io.record_fit import FittedRecord, PastEndReading, SourceFits, fit_features_to_record
from gbdraw.layout.record_coordinates import CirclePlace, RecordDisplayTransform

DetectedTopology = Literal["circular", "linear", "unknown"]


def detected_topology(record: SeqRecord, source_kind: str) -> DetectedTopology:
    """The topology a record's file states: a GenBank LOCUS line, or a GFF3 landmark's ``Is_circular=true``
    (circular; a GFF3/FASTA source states nothing else)."""

    value = str(record.annotations.get("topology", "")).strip().lower()
    if source_kind == "gff_fasta":
        return "circular" if value == "circular" else "unknown"
    if value == "circular":
        return "circular"
    if value == "linear":
        return "linear"
    return "unknown"


def drawn_circular(is_circular: bool | None, topology: str) -> bool:
    """Whether a record is drawn as circular: its display option ``is_circular`` (a request record's
    ``display.isCircular``, the card's topology), else the topology its file states (``detected_topology``; D-28).
    Only a record drawn as circular has a window across its origin."""

    return is_circular if is_circular is not None else topology == "circular"


def past_end_reading(
    circle_diagram: bool, is_circular: bool | None, record: SeqRecord, source_kind: str,
) -> PastEndReading:
    """How a feature part past ``record``'s end reads (the ``reading`` of
    ``gbdraw.io.record_fit.fit_features_to_record``): a part that runs past the end is a span over the origin in a
    diagram that draws each record as a circle of its own (``circle_diagram``: Circular, not one circle, where each
    record is an arc of the circle; ``gbdraw.api.request_render._draws_circle_per_record`` decides it for a request),
    or when the record is drawn circular (:func:`drawn_circular`, by its display option ``is_circular``, else the
    topology its file of ``source_kind`` states); so on one circle a part past the end of a record not drawn circular
    does not fit, as in Linear (OV-4930). A part one turn on is the same bases one turn back only on a record drawn
    circular, the record itself and not the diagram (OV-4798; on any other record it does not fit, D-199). The one
    rule for record planning's fit, the prepared-records cache key, the Web feature listing and the protein readers
    that take records outside record planning."""

    circular = drawn_circular(is_circular, detected_topology(record, source_kind))
    return PastEndReading(over_origin=circle_diagram or circular, circular=circular)


def fit_as_drawn(
    record: SeqRecord,
    *,
    circle_diagram: bool,
    is_circular: bool | None,
    source_kind: str = "memory",
    source_fits: SourceFits | None = None,
) -> FittedRecord:
    """``record`` with the features the drawing of its mode reads: those that fit it (``fit_features_to_record``)
    by :func:`past_end_reading`, so in a diagram that draws each record as a circle of its own (``circle_diagram``;
    not one circle), or when the record is drawn circular (its display option ``is_circular``, else the topology its
    file of ``source_kind`` states), a part past its end reads as a span over its origin; otherwise it does not fit. The one fit of record planning and of every reader that takes
    records outside it. ``source_fits`` holds one fit per record that crops were cut from, so N crops of one
    record fit their source once."""

    return fit_features_to_record(
        record, reading=past_end_reading(circle_diagram, is_circular, record, source_kind), source_fits=source_fits,
    )


def records_as_drawn(
    records: Sequence[SeqRecord], transforms: Sequence[RecordDisplayTransform] | None, *, circle_diagram: bool,
) -> list[SeqRecord]:
    """``records`` as the drawing of a mode reads them (:func:`fit_as_drawn`), each by its transform's
    ``is_circular`` (none bound: its unset transform, the file's topology). On records a plan already fitted by
    the same transforms this is the identity (each record returned as it is)."""

    source_fits = SourceFits()
    return [
        fit_as_drawn(
            record, circle_diagram=circle_diagram, is_circular=transform.is_circular, source_fits=source_fits,
        ).record
        for record, transform in zip(records, bind_record_transforms(records, transforms), strict=True)
    ]


def unset_record_transform(record: SeqRecord, *, is_circular: bool | None = None) -> RecordDisplayTransform:
    """The transform of a record no plan bound one to: the one the record planner binds to the record given in
    memory with the display option ``is_circular`` (its coordinate map, the complete source length a crop recorded,
    and circular by that option, else when its file says so: :func:`drawn_circular`); with none, its unset one."""

    base, step = _read_coord_map(record)
    length = len(record.seq)
    is_circular = drawn_circular(is_circular, detected_topology(record, "memory"))
    source_length = record.annotations.get("gbdraw_source_length")
    if record.annotations.get("gbdraw_region_applied") and isinstance(source_length, int):
        return RecordDisplayTransform(
            source_length, base, 1 if step == 1 else -1, None, is_circular, crosses_origin=_source_period(record) is not None
        )
    if step == 1:
        return RecordDisplayTransform(base + length - 1, base, 1, None, is_circular)
    return RecordDisplayTransform(max(base, length), base, -1, None, is_circular)


def bind_record_transforms(
    records: Sequence[SeqRecord], transforms: Sequence[RecordDisplayTransform] | None
) -> Sequence[RecordDisplayTransform]:
    """The transforms records are drawn by: the bound ones, else each record's unset transform."""

    return transforms if transforms is not None else [unset_record_transform(record) for record in records]


def spans_may_cross_origin(record: SeqRecord, transform: RecordDisplayTransform) -> bool:
    """Whether a span of the record may cross its origin: the record is drawn as circular (its bound transform)
    and no region was applied to it (a crop has no origin, even one that keeps every base)."""

    return transform.is_circular and not bool(record.annotations.get("gbdraw_region_applied"))


def circular_display_length(record: SeqRecord, place: RecordDisplayTransform | CirclePlace | None) -> int:
    """The length a Circular drawing reads as the record's: the display length of the circle the record shares
    with other records (``place``, or the transform's ``circle``), else the record's own."""

    circle = place.circle if isinstance(place, RecordDisplayTransform) else place
    return len(record.seq) if circle is None else circle.length
