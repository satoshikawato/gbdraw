"""The fit of a record's features to the record: which features a drawing may read.

``fit_features_to_record`` is the one owner of whether a feature fits its record
(``location_fits_record``); ``gbdraw.layout.record_transform.fit_as_drawn`` calls it with
the reading of the drawing's mode. It lives apart from the readers of ``gbdraw.io.genome``,
so a reader of records as drawn does not import the record loaders and what they import.
"""

from __future__ import annotations

import copy
from dataclasses import dataclass, replace
from typing import NamedTuple

from Bio.SeqFeature import SeqFeature
from Bio.SeqIO.InsdcIO import _insdc_location_string
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.windows import WINDOW_SOURCE_ANNOTATION, WindowSource
from gbdraw.core.record_metadata import (
    RecordContent, _copy_source_feature_identity, _feature_source_index_map, _iter_source_features, _read_coord_map,
    _source_feature_index, _source_location_parts, _source_period, location_fits_record,
)


class PastEndReading(NamedTuple):
    """How a record reads a feature part that lies past its end (``location_fits_record``), decided once per record
    and drawing by ``gbdraw.layout.record_transform.past_end_reading``."""

    # A part that starts in the record and runs past its end is a span over the origin: in a diagram that draws each
    # record as a circle of its own (Circular, not one circle), and on a record drawn circular.
    over_origin: bool
    # The record itself is circular (drawn circular): a part one turn on is the same bases one turn back (OV-4798).
    # Implies ``over_origin``.
    circular: bool


# The qualifiers that name a feature left out of its record, the first one it has.
_FEATURE_NAME_QUALIFIERS = ("locus_tag", "gene", "label", "product")


@dataclass(frozen=True)
class FeatureOutsideRecord:
    """A feature left out because it does not fit in its record (``location_fits_record``)."""

    feature_type: str
    # Its first ``locus_tag``, ``gene``, ``label`` or ``product``, if it has one.
    name: str | None
    # Its location as a GenBank file writes it: strands, partial ends and fuzzy positions included.
    location: str
    # The bases of its parts as the record reads them, 1-based and inclusive, in the coordinates of the record it was
    # left out of. Where that record is read over the origin, a part that starts in it and runs past its end gives two
    # spans, to the end and on from base 1 (at most the whole record); any other part is as written, and may lie past
    # the end. That record is never a crop: a crop keeps only what lies in it.
    spans: tuple[tuple[int, int], ...]


def _spans_as_read(start: int, end: int, length: int, *, over_origin: bool) -> tuple[tuple[int, int], ...]:
    if over_origin and start <= length < end:
        return (start, length), (1, min(end - length, length))
    return ((start, end),)


def _feature_outside_record(feature: SeqFeature, length: int, *, reading: PastEndReading) -> FeatureOutsideRecord:
    qualifiers = feature.qualifiers or {}
    names = (str(value) for key in _FEATURE_NAME_QUALIFIERS for value in qualifiers.get(key, ())[:1])
    return FeatureOutsideRecord(
        str(feature.type), next(names, None), _insdc_location_string(feature.location, length),
        tuple(
            span for part in feature.location.parts
            for span in _spans_as_read(int(part.start) + 1, int(part.end), length, over_origin=reading.over_origin)
        ),
    )


@dataclass(frozen=True)
class FittedRecord:
    """A record with only the features that fit in it (``fit_features_to_record``)."""

    record: SeqRecord
    # The features left out, in source order: first those a fit left out of the record this one was cut from.
    outside: tuple[FeatureOutsideRecord, ...]


# The features a fit left out of a record (``FittedRecord.outside``), carried by the record and by every crop of it,
# so a later fit of a crop made before drawing (``apply_region_specs``) still names them (OV-3867). It lives only in
# memory: no writer saves it, and the planned records returned to the caller carry it.
FEATURES_OUTSIDE_RECORD_ANNOTATION = "gbdraw_features_outside_record"


def _features_left_out_before(record: SeqRecord) -> tuple[FeatureOutsideRecord, ...]:
    carried = record.annotations.get(FEATURES_OUTSIDE_RECORD_ANNOTATION, ())
    if isinstance(carried, tuple) and all(isinstance(item, FeatureOutsideRecord) for item in carried):
        return carried
    return ()


class _SourceFit(NamedTuple):
    """The fit of a record crops were cut from, the source feature indexes it keeps (none read when it keeps the
    record as it is), and the source feature index and source parts (``_source_location_parts``) of each feature it
    leaves out, in the order of the features it adds to ``fitted.outside``."""

    fitted: FittedRecord
    kept: frozenset[int]
    left_out: tuple[tuple[int, tuple[tuple[int, int, int | None], ...]], ...]


class SourceFits:
    """The fit of each record that crops were cut from, made once per record and reading for one plan (the
    planner holds one while it plans a request): the crops of one record then share one fitted record, as the
    windows the planner cuts from one record do, so a Session holds that record once (OV-4051 review r1)."""

    def __init__(self) -> None:
        # Keyed by ``id`` of the source record; the record is kept with its fit, so a key is never reused.
        self._fits: dict[tuple[int, PastEndReading], tuple[SeqRecord, _SourceFit]] = {}

    def of(self, record: SeqRecord, *, reading: PastEndReading) -> _SourceFit:
        key = (id(record), reading)
        held = self._fits.get(key)
        if held is None:
            held = self._fits[key] = (record, _source_fit(record, reading=reading))
        return held[1]


def _source_fit(record: SeqRecord, *, reading: PastEndReading) -> _SourceFit:
    fitted = _fit_record(record, reading=reading)
    if fitted.record is record:
        return _SourceFit(fitted, frozenset(), ())
    # The kept features are copies that carry their source index (``_fit_record``); the others are left out, in the
    # record's order, as ``_fit_record`` lists them.
    kept = frozenset(
        index for feature in _iter_source_features(fitted.record.features)
        if (index := _source_feature_index(feature)) is not None
    )
    indexes = _feature_source_index_map(record.features)
    base, step = _read_coord_map(record)
    period = _source_period(record)
    return _SourceFit(fitted, kept, tuple(
        (index, _source_location_parts(feature, coord_base=base, coord_step=step, period=period))
        for feature in record.features if (index := indexes[id(feature)]) not in kept
    ))


def fit_features_to_record(
    record: SeqRecord, *, reading: PastEndReading, source_fits: SourceFits | None = None,
) -> FittedRecord:
    """``record`` with only the features that fit in it, and the features left out (OV-3678, OV-3724).

    The one owner of whether a feature fits its record (``location_fits_record``): a record is planned through it
    before any crop, so no drawing, label, legend or analysis reads a feature outside its record. Where the record
    is drawn as a circle (``reading.over_origin``) a part that starts in the record and runs past its end is a span
    over the origin (GFF3 writes one so); where the record itself is circular (``reading.circular``) a part one turn
    on is too, as NCBI writes a part over the origin (OV-4798). Both are kept as written; Circular and Linear draw
    them as the join over the origin they are (``location_over_origin``). On any other record such parts do not fit,
    with the warning that names them (D-199): in Linear, and on one circle (``--one_circle``), where each record is
    an arc of the circle and not a circle of its own, a record not drawn circular (OV-4930). A record whose features all fit is returned as it is. Otherwise
    the kept features are copies that carry their source identity (index, location facts and hash), as the GFF3 type
    filter's copies do, so edits and colors still find each one. The record keeps the features left out
    (``FEATURES_OUTSIDE_RECORD_ANNOTATION``), and so do its crops, so a fit of one names them too.

    A crop made before drawing (``apply_region_specs``) is fitted as the record it was cut from (its
    ``WindowSource``): the share of a feature the fit of that record leaves out is left out of the crop too, so the
    crop draws what a window of that record draws by the same ``reading`` (OV-4051). ``source_fits`` holds the
    fits of those records for one plan, so crops of one record read one fitted record.
    """

    stored = record.annotations.get(WINDOW_SOURCE_ANNOTATION)
    if isinstance(stored, WindowSource) and stored.record is not record:
        fits = SourceFits() if source_fits is None else source_fits
        return _fit_crop(record, stored, fits.of(stored.record, reading=reading), reading=reading)
    return _fit_record(record, reading=reading)


def _fit_record(record: SeqRecord, *, reading: PastEndReading) -> FittedRecord:
    before = _features_left_out_before(record)
    length = len(record.seq)
    outside = [
        feature for feature in record.features
        if feature.location is not None
        and not location_fits_record(
            feature.location.parts, length, over_origin=reading.over_origin, circular=reading.circular,
        )
    ]
    if not outside:
        return FittedRecord(record, before)
    left_out = {id(feature) for feature in outside}
    indexes = _feature_source_index_map(record.features)
    base, step = _read_coord_map(record)
    period = _source_period(record)

    def carried(feature: SeqFeature) -> SeqFeature:
        kept = copy.copy(feature)
        _copy_source_feature_identity(
            feature, kept, index=indexes[id(feature)], coord_base=base, coord_step=step, period=period,
        )
        if getattr(feature, "sub_features", None):
            kept.sub_features = [carried(sub_feature) for sub_feature in feature.sub_features]
        return kept

    fitted = copy.copy(record)
    fitted.features = [carried(feature) for feature in record.features if id(feature) not in left_out]
    left = before + tuple(_feature_outside_record(feature, length, reading=reading) for feature in outside)
    fitted.annotations = {**record.annotations, FEATURES_OUTSIDE_RECORD_ANNOTATION: left}
    return FittedRecord(fitted, left)


def _fit_crop(crop: SeqRecord, stored: WindowSource, source: _SourceFit, *, reading: PastEndReading) -> FittedRecord:
    """The fit of ``crop`` cut from ``stored.record`` (whose fit is ``source``): that record's fit decides each
    feature the crop cut from it, then the crop's own fit decides the features added to it. A crop the fit of its
    record changes is cut from the fitted record (its ``WindowSource``), as a window the planner cuts from it is, so
    both read one source record.

    The crop's share of a source feature that fit leaves out is left out with it, and named, only while it is that
    feature's cut as cut: it carries the feature's index as its own (an added feature carries none, or an index an
    earlier feature holds) and the feature's source parts (``_source_location_parts``), which a share moved since
    no longer carries. A share moved since is the crop's own feature at its new place, as the Session of the edited
    crop writes it (D-84): the crop's own fit decides it, and no warning names its source feature."""

    fitted_source = source.fitted
    new = fitted_source.outside[len(_features_left_out_before(stored.record)):]
    if not new:
        return _fit_record(crop, reading=reading)
    removed = stored.cut_indexes.difference(source.kept)
    crop_indexes = _feature_source_index_map(crop.features)
    parts = dict(source.left_out)
    base, step = _read_coord_map(crop)
    period = _source_period(crop)
    shares = {
        index: feature for feature in crop.features
        if (index := crop_indexes[id(feature)]) in removed and _source_feature_index(feature) == index
    }
    moved = {
        index for index, feature in shares.items()
        if _source_location_parts(feature, coord_base=base, coord_step=step, period=period) != parts[index]
    }
    left_out = {id(feature) for index, feature in shares.items() if index not in moved}
    trimmed = copy.copy(crop)
    trimmed.features = [feature for feature in crop.features if id(feature) not in left_out]
    named = tuple(feature for (index, _), feature in zip(source.left_out, new, strict=True) if index not in moved)
    trimmed.annotations = {
        **crop.annotations, FEATURES_OUTSIDE_RECORD_ANNOTATION: _features_left_out_before(crop) + named,
    }
    fitted = _fit_record(trimmed, reading=reading)
    fitted.record.annotations[WINDOW_SOURCE_ANNOTATION] = replace(
        stored,
        record=fitted_source.record,
        crop_content=RecordContent(fitted.record) if stored.holds_for(crop) else None,
        cut_indexes=stored.cut_indexes - removed,
    )
    return fitted


__all__ = [
    "FEATURES_OUTSIDE_RECORD_ANNOTATION",
    "FeatureOutsideRecord",
    "FittedRecord",
    "PastEndReading",
    "SourceFits",
    "fit_features_to_record",
]
