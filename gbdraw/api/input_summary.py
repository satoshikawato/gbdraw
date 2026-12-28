"""What one diagram read from its inputs, and what it drew of them: the input summary.

A render that draws nothing from a file it read, or from a region annotation set it was
given, must say why. This module is the
one owner of that report for every surface: the CLI logs :func:`input_summary_lines`
as INFO and each :class:`InputWarning` as WARNING, and the Web shows the same text,
which the Worker carries as :func:`input_summary_payload` beside its Results.

The feature counts come from the feature-drawing decision
(:func:`gbdraw.features.visibility.should_render_feature`, with the inputs the
drawing reads) and from the GFF3 type filter of record planning; the comparison
counts come from the threshold tests of
:func:`gbdraw.io.comparisons.filter_comparison_dataframe`.
"""

from __future__ import annotations

import hashlib
import logging
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Literal, TypedDict

from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.depth_tracks import DepthRowsAbsent
from gbdraw.analysis.windows import window_source
from gbdraw.auto_sizes import DrawnExtent
from gbdraw.config.models.canvas import LinearWrapLength
from gbdraw.core.record_metadata import RecordContent, _drawn_source_span
from gbdraw.features.ids import feature_instances
from gbdraw.features.overrides import feature_override_lookup
from gbdraw.features.placement import ResolvedRecordFeatureInputs
from gbdraw.features.selector_values import get_feature_type
from gbdraw.features.visibility import should_render_feature
from gbdraw.io.comparison_sequences import RepeatedRecordIds
from gbdraw.io.comparisons import ComparisonThresholdName, ComparisonThresholdTally
from gbdraw.io.filenames import given_file_name
from gbdraw.io.record_fit import FeatureOutsideRecord
from gbdraw.layout.linear import RecordCaptionsLeftOut
from gbdraw.layout.linear_wrap import LinearWrapSummary
from gbdraw.linear_comparison import ComparisonTableTally
from gbdraw.mode_profiles import OneCircleOmission, OneCircleRefusedInput
from gbdraw.render.group_content import DrawnScaleMarksThinned

from .record_planning import ResolvedRecordProvenance

logger = logging.getLogger(__name__)

InputWarningCode = Literal[
    "no_drawable_features",
    "comparison_rows_filtered_out",
    "comparison_table_empty",
    "annotation_set_not_drawn",
    "comparison_record_id_repeated",
    "feature_outside_record",
    "record_captions_overlap",
    "one_circle_input_not_drawn",
    "scale_marks_thinned",
    "depth_rows_not_found",
    "ribbons_not_drawn",
    "ribbons_without_room",
]
NO_DRAWABLE_FEATURES: InputWarningCode = "no_drawable_features"
COMPARISON_ROWS_FILTERED_OUT: InputWarningCode = "comparison_rows_filtered_out"
COMPARISON_TABLE_EMPTY: InputWarningCode = "comparison_table_empty"
ANNOTATION_SET_NOT_DRAWN: InputWarningCode = "annotation_set_not_drawn"
COMPARISON_RECORD_ID_REPEATED: InputWarningCode = "comparison_record_id_repeated"
FEATURE_OUTSIDE_RECORD: InputWarningCode = "feature_outside_record"
# How many features left out of a record its warning names; it counts the rest.
_FEATURES_OUTSIDE_RECORD_NAMED = 3
RECORD_CAPTIONS_OVERLAP: InputWarningCode = "record_captions_overlap"
ONE_CIRCLE_INPUT_NOT_DRAWN: InputWarningCode = "one_circle_input_not_drawn"
SCALE_MARKS_THINNED: InputWarningCode = "scale_marks_thinned"
DEPTH_ROWS_NOT_FOUND: InputWarningCode = "depth_rows_not_found"
RIBBONS_NOT_DRAWN: InputWarningCode = "ribbons_not_drawn"
RIBBONS_WITHOUT_ROOM: InputWarningCode = "ribbons_without_room"
# What the build of a figure on one circle writes, and the Web shows, when its tracks leave the ribbons no room.
RIBBONS_WITHOUT_ROOM_MESSAGE = "The tracks leave no room inside the circle for the ribbons, so none is drawn."
# The warnings of inputs a figure does not draw in its layout: the build of a request writes them where it names
# their sources (``log_one_circle_omissions``), and the builder of records on one circle writes the ribbons it leaves
# without room (``gbdraw.api.diagram.build_circular_multi_diagram``), so ``log_input_warnings`` leaves them out.
_LAYOUT_WARNINGS: frozenset[InputWarningCode] = frozenset(
    {ONE_CIRCLE_INPUT_NOT_DRAWN, RIBBONS_NOT_DRAWN, RIBBONS_WITHOUT_ROOM}
)
# Warnings of inputs drawn in full: the Web does not head them "Part of the input was not drawn".
INPUT_WARNINGS_OF_DRAWN_INPUT: frozenset[InputWarningCode] = frozenset(
    {COMPARISON_RECORD_ID_REPEATED, SCALE_MARKS_THINNED}
)

_THRESHOLD_WORDING: dict[ComparisonThresholdName, tuple[str, str, str]] = {
    # name: (relation of a left-out row, threshold name, unit)
    "evalue": ("above", "e-value", ""),
    "bitscore": ("below", "bitscore", ""),
    "identity": ("below", "identity", "%"),
    "alignment_length": ("below", "alignment length", ""),
}


@dataclass(frozen=True)
class FeatureTypeTally:
    """The features of one type in one drawn record: drawn, and left out by reason."""

    feature_type: str
    drawn: int
    # Its type is not among the feature types to draw.
    type_not_drawn: int
    # Its type is drawn, but a visibility rule or a feature edit hides it.
    hidden: int
    # Left out when the GFF3 file was read (types not drawn), counted over the
    # whole source record: the load filters before a region crops the record.
    not_read: int


@dataclass(frozen=True)
class RecordInputSummary:
    """One drawn record: where it was read, which part is drawn, and its feature tallies."""

    record_index: int
    record_id: str
    source_name: str
    # The files it was read from, as the request named them: with ``source_record_index`` and ``region``, the record's
    # identity, which a batch's log tells apart (two files of one base name in two folders are two inputs).
    source_paths: tuple[str, ...]
    source_record_index: int
    source_record_count: int
    drawn_length: int
    source_length: int
    # The drawn source bases, 1-based and inclusive, when the record is cropped; a crop across the origin starts after
    # it ends.
    region: tuple[int, int] | None
    features: tuple[FeatureTypeTally, ...]
    # The region of the source record the request asked for (1-based, inclusive, as asked: its end may run past the
    # record), ``None`` when it asked for none. The Web compares it with the record's card.
    requested_region: tuple[int, int] | None = None
    # False when the track stack has no features track (``slots_draw_features``): no feature is drawn, and
    # ``features`` is empty.
    features_track: bool = True
    # The shortest record one circle draws, when this record is shorter and so not drawn
    # (``gbdraw.layout.record_units.left_off_circle``); ``features`` is then empty.
    left_off_circle_under_bp: int | None = None
    # The features left out because they do not fit in the source record (``fit_features_to_record``).
    features_outside_record: tuple[FeatureOutsideRecord, ...] = ()
    # For a record that leaves features out, or whose source record draws its scale marks wider apart than asked in
    # one of its drawn records, the identity of its source record (``source_record_subject``), which the whole record
    # and its crops share, so they warn once about those features and those marks; empty for any other record.
    source_subject: tuple[str, ...] = ()

    @property
    def drawn_features(self) -> int:
        return sum(item.drawn for item in self.features)


@dataclass(frozen=True)
class InputWarning:
    """A reason the drawing shows less than its inputs hold, or names part of them ambiguously; the run still draws."""

    code: InputWarningCode
    message: str
    # The input it concerns, by identity: a record's place in its files (in the drawing when it has no file; for the
    # features left out of a record with no file, the content of its source record), a comparison table's place
    # among the Result's comparisons, a region annotation set's ID, a comparison sequence file's path. A Result and a
    # run each give a warning once; one input gives one warning per text (``_unsaid``).
    subject: tuple[str, ...]


@dataclass(frozen=True)
class InputSummary:
    """What one Result read and drew."""

    records: tuple[RecordInputSummary, ...]
    comparisons: tuple[ComparisonTableTally, ...] = ()
    # The region annotation sets with annotations that the explicit track stack draws nothing of
    # (``gbdraw.annotations.planning.annotation_sets_left_out``), in the order the sets were given.
    annotation_sets_left_out: tuple[str, ...] = ()
    # The comparison genome files the render read whose record IDs repeat (OV-2954).
    repeated_comparison_ids: tuple[RepeatedRecordIds, ...] = ()
    # The Linear rows of whole records that left out record captions which would overlap (OV-3521).
    record_captions_left_out: tuple[RecordCaptionsLeftOut, ...] = ()
    # The inputs records on one circle do not draw (``gbdraw.api.options.one_circle_omissions``), in input order.
    one_circle_omitted: tuple[OneCircleOmission, ...] = ()
    # The drawn records, and the scale ruler, whose scale marks the drawing draws wider apart than asked
    # (``drawn_scale_marks_thinned``).
    scale_marks_thinned: tuple[DrawnScaleMarksThinned, ...] = ()
    # The drawn records whose Depth source holds no rows of them, so that track draws nothing for them
    # (``gbdraw.analysis.depth_tracks.depth_track_cells``); ``record_index`` is the place in ``records``.
    depth_rows_absent: tuple[DepthRowsAbsent, ...] = ()
    # The sources of the ribbons a figure keeps but does not draw, as its layout is not one circle: each table's name
    # once, or "the given comparisons" for rows given without one, in the order of the planned comparisons.
    ribbons_not_drawn: tuple[str, ...] = ()
    # The figure draws records on one circle with ribbons, and its tracks leave them no room, so it draws none
    # (``gbdraw.api.diagram.ribbons_without_room``).
    ribbons_without_room: bool = False


class InputWarningPayload(TypedDict):
    code: InputWarningCode
    message: str


class OneCircleOmissionPayload(TypedDict):
    """An input records on one circle do not draw (:class:`OneCircleOmission`): the Web names it by kind."""

    kind: OneCircleRefusedInput
    name: str


class LinearWrapPayload(TypedDict):
    """The rows a wrapped Linear Result drew (:class:`LinearWrapSummary`); the Web reads it as sent."""

    rowLength: int
    rowCount: int
    # What was asked for: ``"auto"`` or a length in bp, never ``"none"`` (nothing is cut then).
    requested: LinearWrapLength
    recordRows: list[int]
    # The bases on the longest drawn axis, which sizes and ticks follow (DrawnExtent.drawn_axis_length).
    drawnAxisLength: int


class RegionPayload(TypedDict):
    start: int
    end: int


class RecordPayload(TypedDict):
    """One drawn record (:class:`RecordInputSummary`): its source record's bases and the region of the source the
    request asked for. Its drawn bases follow from them by the crop rule (``region_slice``), which the Web
    export check applies in Python (D-70)."""

    sourceLength: int
    region: RegionPayload | None


class InputSummaryPayload(TypedDict):
    """The input summary of one Web Result (``metadata.inputSummaries``); not saved in a Session."""

    resultIndex: int
    resultName: str
    lines: list[str]
    warnings: list[InputWarningPayload]
    # Each drawn record, in drawing order: the Web tells from them whether the records its cards ask for now are the
    # ones this Result drew (and a wrapped Result's export check sends them back).
    records: list[RecordPayload]
    # ``None`` when the Result cut no record (a Circular Result, or a Linear one drawn on one row each).
    linearWrap: LinearWrapPayload | None
    # The inputs the Result's records on one circle do not draw; empty for any other Result.
    oneCircleOmitted: list[OneCircleOmissionPayload]


def _record_feature_tallies(
    record: SeqRecord,
    *,
    selected_features: Sequence[str],
    feature_visibility_rules: list[dict[str, object]] | None,
    specific_color_rules: Mapping[str, object] | None,
    record_features: ResolvedRecordFeatureInputs | None,
    types_left_out_at_load: Sequence[tuple[str, int]],
) -> tuple[FeatureTypeTally, ...]:
    selected = set(selected_features)
    drawn: Counter[str] = Counter()
    type_not_drawn: Counter[str] = Counter()
    not_read: Counter[str] = Counter(dict(types_left_out_at_load))
    hidden: Counter[str] = Counter()
    override_of = feature_override_lookup(record, record_features.overrides if record_features else None)
    instance_of = feature_instances(record)
    for feature in record.features:
        feature_type = get_feature_type(feature)
        if should_render_feature(
            feature,
            selected,
            feature_visibility_rules=feature_visibility_rules,
            record_id=record.id,
            specific_color_rules=specific_color_rules,
            feature_override=override_of(feature),
            instance=instance_of(feature),
        ):
            drawn[feature_type] += 1
        elif feature_type in selected:
            hidden[feature_type] += 1
        else:
            type_not_drawn[feature_type] += 1
    return tuple(
        FeatureTypeTally(name, drawn[name], type_not_drawn[name], hidden[name], not_read[name])
        for name in sorted({*drawn, *type_not_drawn, *hidden, *not_read}, key=lambda name: (name.lower(), name))
    )


def _source_content(
    record: SeqRecord, outside: Sequence[FeatureOutsideRecord], digests: dict[int, str]
) -> str:
    """The digest of ``record``'s source record (the record a crop was cut from, else ``record``; each is read once)
    with the features its fit left out, ``outside``. The fit keeps only the features that fit, so the left-out ones
    are added as the warning names each (``_feature_outside_record_text``: type, location and name). Not their spans, which depend on
    whether the record is read over the origin; a whole record and its crops read the same left-out features."""

    source = window_source(record).record
    if id(source) not in digests:
        digests[id(source)] = RecordContent(source).digest
    digest = hashlib.blake2b(digests[id(source)].encode(), digest_size=16)
    for feature in outside:
        digest.update(f"\0{_feature_outside_record_text(feature)}".encode())
    return digest.hexdigest()


def source_record_subject(
    record: SeqRecord, item: ResolvedRecordProvenance, digests: dict[int, str]
) -> tuple[str, ...]:
    """The identity of the source record ``record`` (drawn as ``item`` says) was read or cut from: the one key of a
    warning about a source record, which the whole record and each of its windows share, so it is written once
    (OV-4052). A record with a file is known by its place in its files; a record in memory by the digest of its source
    record with the features left out of it (``_source_content``; ``digests`` reads each source record once): two
    identical copies are one source record, and records whose warnings differ have other identities."""

    if item.source_paths:
        return _file_record_subject(item.source_record_index, "", item.source_paths)
    return ("record in memory", _source_content(record, item.features_outside_record, digests))


def _drawn_region(record: SeqRecord, source_length: int) -> tuple[int, int] | None:
    return None if len(record.seq) >= source_length else _drawn_source_span(record)


def _region_text(region: tuple[int, int]) -> str:
    """A drawn region in the summary's words; a region whose start is after its end runs across the origin."""

    start, end = region
    return f"{start:,}..{end:,}{' across the origin' if start > end else ''}"


def summarize_inputs(
    records: Sequence[SeqRecord],
    provenance: Sequence[ResolvedRecordProvenance],
    *,
    selected_features: Sequence[str],
    feature_visibility_rules: list[dict[str, object]] | None,
    specific_color_rules: Mapping[str, object] | None,
    record_features: Sequence[ResolvedRecordFeatureInputs] = (),
    draws_features: bool = True,
    annotation_sets_left_out: Sequence[str] = (),
    left_off_circle: Mapping[int, int] | None = None,
    file_names: Mapping[str, str] | None = None,
) -> InputSummary:
    """The input summary of the drawn ``records`` (aligned with their ``provenance``).

    ``record_features`` is empty or aligned with ``records``; the other feature
    arguments are the ones the drawing reads. ``draws_features`` is false when
    the track stack has no features track: no feature is counted as drawn.
    ``annotation_sets_left_out`` names the region annotation sets the track
    stack draws nothing of. ``left_off_circle`` maps the index of each record one circle leaves out to the
    shortest record it draws. ``file_names`` are the request's: each record is named by the name its file was given
    as (:func:`given_file_name`), not by the name of a copy it was read from.
    """

    summaries = []
    left_off = left_off_circle or {}
    digests: dict[int, str] = {}
    for index, (record, item) in enumerate(zip(records, provenance, strict=True)):
        source_length = item.source_length if item.source_length is not None else len(record.seq)
        under_bp = left_off.get(index)
        summaries.append(RecordInputSummary(
            record_index=index,
            record_id=str(record.id),
            source_name=given_file_name(file_names or {}, item.source_paths[0]) if item.source_paths else "in-memory record",
            source_paths=item.source_paths,
            source_record_index=item.source_record_index,
            source_record_count=item.source_record_count,
            drawn_length=len(record.seq),
            source_length=source_length,
            region=_drawn_region(record, source_length),
            requested_region=None if item.region is None else (item.region.start, item.region.end),
            features=_record_feature_tallies(
                record,
                selected_features=selected_features,
                feature_visibility_rules=feature_visibility_rules,
                specific_color_rules=specific_color_rules,
                record_features=record_features[index] if record_features else None,
                types_left_out_at_load=item.feature_types_left_out_at_load,
            ) if draws_features and under_bp is None else (),
            features_track=draws_features,
            left_off_circle_under_bp=under_bp,
            features_outside_record=item.features_outside_record,
            # Only a record that leaves features out is warned about by its source record, which reads its bases.
            source_subject=source_record_subject(record, item, digests) if item.features_outside_record else (),
        ))
    return InputSummary(
        records=tuple(summaries),
        annotation_sets_left_out=tuple(annotation_sets_left_out),
    )


def with_scale_marks_thinned(
    summary: InputSummary,
    records: Sequence[SeqRecord],
    provenance: Sequence[ResolvedRecordProvenance],
    thinned: Sequence[DrawnScaleMarksThinned],
) -> InputSummary:
    """``summary`` (of the drawn ``records``, aligned with their ``provenance``) with the scale marks its drawing
    draws wider apart than asked: each drawn record of a source record they concern carries the identity of that
    source record (``source_record_subject``), so the whole record and its windows warn once, and the warning knows
    whether the source record has more than one drawn record."""

    if not thinned:
        return summary
    digests: dict[int, str] = {}
    subjects = [
        record.source_subject
        or source_record_subject(records[record.record_index], provenance[record.record_index], digests)
        for record in summary.records
    ]
    concerned = {subjects[item.record_index] for item in thinned if item.record_index is not None}
    return replace(
        summary,
        records=tuple(
            replace(record, source_subject=subject) if subject in concerned else record
            for record, subject in zip(summary.records, subjects)
        ),
        scale_marks_thinned=tuple(thinned),
    )


def _count(value: int, noun: str, plural: str | None = None) -> str:
    return f"{value:,} {noun}" if value == 1 else f"{value:,} {plural or noun + 's'}"


def _type_counts(counts: Sequence[tuple[str, int]]) -> str:
    return ", ".join(f"{value:,} {name}" for name, value in counts)


def _types_not_drawn(record: RecordInputSummary) -> list[tuple[str, int]]:
    """The features of types not drawn, within the drawn part of the record.

    The GFF3 types left out at load count over the whole record, so a cropped
    record names them apart (``_types_not_read_in_record``).
    """

    whole = 0 if record.region is not None else 1
    counts = [(item.feature_type, item.type_not_drawn + whole * item.not_read) for item in record.features]
    return [(name, value) for name, value in counts if value]


def _types_not_read_in_record(record: RecordInputSummary) -> list[tuple[str, int]]:
    if record.region is None:
        return []
    return [(item.feature_type, item.not_read) for item in record.features if item.not_read]


def _record_subject(record: RecordInputSummary) -> tuple[str, ...]:
    """A drawn record's identity: its place in its files and its region; a record with no file (one built or edited
    in memory) has only its place in the drawing, so two of them are two inputs."""
    region = "" if record.region is None else _region_text(record.region)
    if not record.source_paths:
        return ("drawn record", str(record.record_index), region)
    return _file_record_subject(record.source_record_index, region, record.source_paths)


def _file_record_subject(source_record_index: int, region: str, source_paths: Sequence[str]) -> tuple[str, ...]:
    """The identity of a record with a file: its place in its files and its region (``""`` for the whole record),
    the one form of a warning's subject for it (``_record_subject``, ``source_record_subject``)."""
    return (str(source_record_index), region, *source_paths)


def _record_label(record: RecordInputSummary, *, place: bool = False) -> str:
    """The record's ID and file; with ``place``, also its place in the drawing, as a comparison names its records."""
    return f"Record {f'#{record.record_index + 1} ' if place else ''}{record.record_id} ({record.source_name})"


@dataclass(frozen=True)
class _LabelledWarning:
    """A warning before its line is chosen: the label the reader sees, the same label naming the warned item's place
    in the drawing (a drawn record, a comparison table), that place, the text after the label, and the input it is
    about."""

    code: InputWarningCode
    label: str
    placed_label: str
    # The warned item's place in the drawing, which ``placed_label`` names: a drawn record's index, a comparison
    # table's position among the Result's comparisons.
    place: int
    text: str
    subject: tuple[str, ...]


def _named_apart(warnings: Sequence[_LabelledWarning]) -> Iterator[InputWarning]:
    """Each warning, its line naming its place where the drawn items of its label (drawn records, tables) do not all
    say the same (input, text) pairs: then two lines never read the same for two inputs (two drawn records of one file
    or one record in memory, two tables of one name), nor lines of one label read otherwise for two drawn items
    without saying which is which. The label the reader sees groups the lines, and each line's place decides which
    drawn item it is about. One drawn item with several lines (one per Depth track) keeps them without a place, and
    one input whose drawn items read the same (one file given twice, two windows of one record) keeps its lines
    without a place and gives each once (``_unsaid``)."""

    said_at: dict[str, dict[int, set[tuple[tuple[str, ...], str]]]] = {}
    for warning in warnings:
        said_at.setdefault(warning.label, {}).setdefault(warning.place, set()).add((warning.subject, warning.text))
    apart = {label for label, by_place in said_at.items() if len({frozenset(said) for said in by_place.values()}) > 1}
    for warning in warnings:
        label = warning.placed_label if warning.label in apart else warning.label
        yield InputWarning(warning.code, label + warning.text, warning.subject)


def _record_warnings(
    code: InputWarningCode,
    records: Sequence[RecordInputSummary],
    subject: Callable[[RecordInputSummary], tuple[str, ...]],
    text: Callable[[RecordInputSummary], str],
) -> Iterator[InputWarning]:
    """The warning of each of ``records``: its label, then its ``text``, about its input ``subject``, each naming
    its place in the drawing where lines of its label would not say which drawn record they are for
    (``_named_apart``)."""

    return _named_apart([
        _LabelledWarning(
            code, _record_label(record), _record_label(record, place=True), record.record_index, text(record),
            subject(record),
        )
        for record in records
    ])


def _record_head(record: RecordInputSummary) -> str:
    place = f"record {record.source_record_index + 1:,} of {record.source_record_count:,}"
    extent = (
        f"{_region_text(record.region)} of {record.source_length:,} bp"
        if record.region is not None
        else f"{record.drawn_length:,} bp"
    )
    return f"{_record_label(record)}, {place}, {extent}"


_NO_FEATURES_SLOT = "drew no features (no enabled features track slot)."


def _draws_no_features(record: RecordInputSummary) -> bool:
    """Whether the record is drawn on a track stack without an enabled ``features`` slot: a fact of the drawing, so
    its records share one line (:func:`records_without_features_line`)."""

    return not record.features_track and record.left_off_circle_under_bp is None


def records_without_features_line(records: Sequence[RecordInputSummary]) -> str | None:
    """The one line of the records drawn without a ``features`` slot: the record's own line for one record, their
    count for several; ``None`` for none."""

    if not records:
        return None
    if len(records) == 1:
        return f"{_record_head(records[0])}: {_NO_FEATURES_SLOT}"
    return f"{len(records):,} records: {_NO_FEATURES_SLOT}"


def _record_line(record: RecordInputSummary) -> str:
    head = _record_head(record)
    if record.left_off_circle_under_bp is not None:
        return (
            f"{head}: not drawn, shorter than "
            f"{record.left_off_circle_under_bp:,} bp, the shortest record drawn on one circle."
        )
    drawn = [(item.feature_type, item.drawn) for item in record.features if item.drawn]
    line = f"{head}: drew {_count(record.drawn_features, 'feature')}"
    if drawn:
        line += f" ({_type_counts(drawn)})"
    not_drawn = _types_not_drawn(record)
    hidden = [(item.feature_type, item.hidden) for item in record.features if item.hidden]
    if not_drawn:
        line += f"; left out {_type_counts(not_drawn)} (type{'s' if len(not_drawn) > 1 else ''} not drawn)"
    if not_read := _types_not_read_in_record(record):
        line += f"; the whole record has {_type_counts(not_read)} of type{'s' if len(not_read) > 1 else ''} not drawn"
    if hidden:
        line += f"; hid {_type_counts(hidden)} (visibility rule or feature edit)"
    return line + "."


def _comparison_label(
    table: ComparisonTableTally, records: Sequence[RecordInputSummary], *, position: int | None = None
) -> str:
    """The table's name and record pair; with ``position``, also its place among the drawing's comparisons, as a
    drawn record's label names its place (``_record_label``)."""

    def endpoint(index: int) -> str:
        record_id = records[index].record_id if index < len(records) else ""
        return f"record #{index + 1} {record_id}".rstrip()

    pair = f"{endpoint(table.query_record_index)} and {endpoint(table.subject_record_index)}"
    place = "" if position is None else f" #{position + 1}"
    if table.protein_matches:
        return f"Protein comparison{place} of {pair}"
    if table.source_name:
        return f"Comparison table{place} {table.source_name} ({pair})"
    return f"Comparison{place} of {pair}"


def _threshold_text(item: ComparisonThresholdTally) -> str:
    relation, name, unit = _THRESHOLD_WORDING[item.name]
    return (
        f"{_count(item.rows_left_out, 'row')} {relation} {name} {item.threshold:g}{unit} "
        f"(best {item.best_value:g}{unit})"
    )


def _comparison_line(table: ComparisonTableTally, records: Sequence[RecordInputSummary]) -> str:
    tally = table.tally
    if table.protein_matches:
        # The rows the protein analysis left out are not counted (OV-2389).
        return f"{_comparison_label(table, records)}: drew {_count(tally.rows_kept, 'protein match', 'protein matches')}."
    line = f"{_comparison_label(table, records)}: kept {tally.rows_kept:,} of {_count(tally.rows_read, 'row')}"
    if tally.thresholds:
        line += "; " + "; ".join(_threshold_text(item) for item in tally.thresholds)
    return line + "."


def input_summary_lines(
    summary: InputSummary, *, records_without_features: list[RecordInputSummary] | None = None
) -> tuple[str, ...]:
    """One line per drawn record and per comparison table (the CLI's INFO lines).

    The records drawn without a ``features`` slot share one line. A caller that writes the lines of several Results
    passes ``records_without_features``: those records join it instead, and the caller writes their one line
    (:func:`records_without_features_line`) once for all the Results."""

    without = [record for record in summary.records if _draws_no_features(record)]
    if records_without_features is not None:
        records_without_features.extend(without)
    shared = records_without_features_line(without) if records_without_features is None else None
    return (
        *(_record_line(record) for record in summary.records if not _draws_no_features(record)),
        *(() if shared is None else (shared,)),
        *(_comparison_line(table, summary.records) for table in summary.comparisons),
    )


def _features_are(counts: Sequence[tuple[str, int]]) -> str:
    return f"its {_type_counts(counts)} {'feature is' if sum(value for _, value in counts) == 1 else 'features are'}"


def _left_out_of_drawn_part(record: RecordInputSummary) -> int:
    """How many of the features left out of the record the drawn part would hold: all for a whole record, for a
    region those with a span that meets it (``FeatureOutsideRecord.spans``, as the record reads them; a region whose
    start is after its end runs across the origin)."""

    if record.region is None:
        return len(record.features_outside_record)
    start, end = record.region
    bases = ((start, end),) if start <= end else ((start, record.source_length), (1, end))
    return sum(
        any(first <= high and low <= last for first, last in feature.spans for low, high in bases)
        for feature in record.features_outside_record
    )


def _no_feature_reason(record: RecordInputSummary) -> str:
    hidden = [(item.feature_type, item.hidden) for item in record.features if item.hidden]
    not_drawn = _types_not_drawn(record)
    # The features that did not fit are the reason where the drawn part would hold them; adding a type would draw
    # none of them. A region that holds no part of them has the reason of the record without them; the warning about
    # the features left out names them.
    if outside := _left_out_of_drawn_part(record):
        reasons = [f"its {_count(outside, 'feature')} {'does' if outside == 1 else 'do'} not fit in the record"]
    elif record.region is not None and not hidden and not not_drawn:
        return f"its region {_region_text(record.region)} holds no feature of a type drawn"
    elif not record.features:
        return "it has no features"
    elif not_drawn:
        reasons = [
            f"{_features_are(not_drawn)} of {'a type' if len(not_drawn) == 1 else 'types'} not drawn; add a type to "
            "the feature types to draw (-k/--features) to draw it"
        ]
    else:
        reasons = []
    if hidden:
        reasons.append(f"{_features_are(hidden)} hidden by a visibility rule or a feature edit")
    return "; ".join(reasons)


def _feature_outside_record_text(feature: FeatureOutsideRecord) -> str:
    return f"{feature.feature_type} {feature.location}" + (f" ({feature.name})" if feature.name else "")


def _features_outside_record_text(record: RecordInputSummary) -> str:
    """The warning text after the record's label that names the features left out of it, the first few by name. A
    whole record and its windows read the same; a record drawn circular, which reads a part past its end over its
    origin, may leave out fewer than the same record drawn linear."""

    features = record.features_outside_record
    named = [_feature_outside_record_text(feature) for feature in features[:_FEATURES_OUTSIDE_RECORD_NAMED]]
    if len(features) > len(named):
        named.append(f"and {len(features) - len(named):,} more")
    verb = "does" if len(features) == 1 else "do"
    return (
        f": left out {_count(len(features), 'feature')} that {verb} not fit in the record's "
        f"{record.source_length:,} bp: {', '.join(named)}."
    )


def _scale_marks_thinned_warnings(summary: InputSummary) -> Iterator[InputWarning]:
    """The warnings of scale marks drawn wider apart than asked: one of the ruler, and one per source record, so the
    whole record and its windows warn once. A source record with more than one drawn record (windows, or the record
    drawn twice) names the drawn region of each interval, so the warning is true of every drawn record of it; the
    interval asked is the plan's one scale interval."""

    drawn_records = Counter(record.source_subject for record in summary.records if record.source_subject)
    # subject: (label, interval asked, the drawn intervals with their regions, or with None when none is named)
    by_subject: dict[tuple[str, ...], tuple[str, int, set[tuple[tuple[int, int] | None, int]]]] = {}
    for item in summary.scale_marks_thinned:
        subject: tuple[str, ...]
        region: tuple[int, int] | None = None
        if item.record_index is None:
            subject, label = ("scale ruler",), "The scale ruler"
        else:
            record = summary.records[item.record_index]
            subject, label = record.source_subject, f"{_record_label(record)}: the scale"
            if drawn_records[subject] > 1:
                region = record.region or (1, record.drawn_length)
        by_subject.setdefault(subject, (label, item.marks.asked, set()))[2].add((region, item.marks.drawn))
    for subject, (label, asked, drawn) in by_subject.items():
        intervals = " and ".join(
            f"every {interval:,} bp" + (f" in {_region_text(region)}" if region is not None else "")
            for region, interval in sorted(drawn, key=lambda pair: (pair[0] or (0, 0), pair[1]))
        )
        yield InputWarning(
            SCALE_MARKS_THINNED,
            f"{label} draws its marks {intervals}, not every {asked:,} bp, so that neighbouring marks keep a gap of "
            "one mark width.",
            subject,
        )


def _comparison_warnings(summary: InputSummary) -> Iterator[_LabelledWarning]:
    """The warning of each comparison table that draws no match, before ``_named_apart`` chooses its line."""

    for position, table in enumerate(summary.comparisons):
        tally = table.tally
        # A Linear comparison is one input by its place among the Result's comparisons: two tables of one base name
        # and one record pair are two inputs (the summary keeps the base name only).
        table_subject = (
            "comparison", str(position), table.source_name or "", str(table.query_record_index),
            str(table.subject_record_index),
        )
        code: InputWarningCode
        if table.protein_matches and tally.rows_kept == 0:
            code, text = COMPARISON_TABLE_EMPTY, " has no protein match to draw."
        elif tally.rows_read == 0:
            code, text = COMPARISON_TABLE_EMPTY, " has no rows, so no match is drawn."
        elif tally.rows_kept == 0:
            code, text = COMPARISON_ROWS_FILTERED_OUT, (
                f": the thresholds leave out all {_count(tally.rows_read, 'row')}, so no match is drawn: "
                + "; ".join(_threshold_text(item) for item in tally.thresholds) + "."
            )
        else:
            continue
        yield _LabelledWarning(
            code,
            _comparison_label(table, summary.records),
            _comparison_label(table, summary.records, position=position),
            position,
            text,
            table_subject,
        )


def input_warnings(summary: InputSummary) -> tuple[InputWarning, ...]:
    """The reasons the drawing shows nothing of a record, of a comparison table, of a region annotation set, or of an
    input records on one circle do not draw, and the comparison files whose hover and span export name some records
    ambiguously: each once (``_unsaid``), so one file given twice warns once."""

    warnings = list(_record_warnings(
        NO_DRAWABLE_FEATURES,
        [
            record for record in summary.records
            # A stack without a features track draws none by request, and one circle leaves a short record out (its
            # line says so); the inputs are not the reason.
            if record.features_track and record.left_off_circle_under_bp is None and record.drawn_features == 0
        ],
        _record_subject,
        lambda record: f" has no feature to draw: {_no_feature_reason(record)}.",
    ))
    warnings.extend(_record_warnings(
        FEATURE_OUTSIDE_RECORD,
        # A record one circle leaves out draws nothing; its line says so.
        [
            record for record in summary.records
            if record.features_outside_record and record.left_off_circle_under_bp is None
        ],
        # The source record's identity, so the whole record and its windows warn once.
        lambda record: record.source_subject,
        _features_outside_record_text,
    ))
    warnings.extend(_named_apart(list(_comparison_warnings(summary))))
    warnings.extend(
        InputWarning(
            ANNOTATION_SET_NOT_DRAWN,
            f"Region annotation set {set_id} is not drawn: no annotations track slot names it. "
            f"Add an annotations track slot for it (set_id={set_id}) to draw it.",
            (set_id,),
        )
        for set_id in summary.annotation_sets_left_out
    )
    warnings.extend(
        InputWarning(ONE_CIRCLE_INPUT_NOT_DRAWN, item.message, ("one circle", item.kind, item.name))
        for item in summary.one_circle_omitted
    )
    warnings.extend(
        InputWarning(RIBBONS_NOT_DRAWN, _ribbons_not_drawn_message(name), ("ribbons", name))
        for name in summary.ribbons_not_drawn
    )
    if summary.ribbons_without_room:
        warnings.append(InputWarning(RIBBONS_WITHOUT_ROOM, RIBBONS_WITHOUT_ROOM_MESSAGE, ("ribbons", "room")))
    warnings.extend(
        InputWarning(COMPARISON_RECORD_ID_REPEATED, item.message, (item.source_path,))
        for item in summary.repeated_comparison_ids
    )
    # The row is counted among the drawn rows, from 1 at the top.
    warnings.extend(
        InputWarning(
            RECORD_CAPTIONS_OVERLAP,
            f"{row.left_out:,} of {row.captions:,} record captions in row {row.row + 1:,} were left out because they "
            "overlap; to name the row once instead, give it a name (record_label) and hide Accession and Length.",
            ("record captions of row", str(row.row)),
        )
        for row in summary.record_captions_left_out
    )
    warnings.extend(_scale_marks_thinned_warnings(summary))
    warnings.extend(_depth_rows_not_found_warnings(summary))
    return tuple(_unsaid(warnings, set()))


def _depth_rows_not_found_warnings(summary: InputSummary) -> Iterator[InputWarning]:
    """One warning per Depth track and drawn record its source holds no rows of: that track draws nothing for the
    record (a file given as two tracks warns for each)."""

    warnings: list[_LabelledWarning] = []
    for item in summary.depth_rows_absent:
        record = summary.records[item.record_index]
        source = item.source_name or "its table"
        warnings.append(_LabelledWarning(
            DEPTH_ROWS_NOT_FOUND,
            _record_label(record),
            _record_label(record, place=True),
            record.record_index,
            f": Depth track {item.track_index + 1} draws nothing for it: {source} has no depth rows for this record.",
            ("depth rows", str(item.track_index), source, *_record_subject(record)),
        ))
    return _named_apart(warnings)


def _unsaid(warnings: Iterable[InputWarning], said: set[InputWarning]) -> Iterator[InputWarning]:
    """The warnings of ``warnings`` not in ``said``, each added to it: the one rule of a repeat, inside a Result and
    across a run's Results. A warning is left out only when one of the same code, input and text was given: one file
    given twice, or one comparison file every Result reads, warns once; one input whose drawn records or figures
    read otherwise (a record drawn circular and linear, or at two scales) warns of each; two inputs whose warnings
    read alike (two files of one base name) each warn."""

    for warning in warnings:
        if warning not in said:
            said.add(warning)
            yield warning


def _ribbons_not_drawn_message(name: str) -> str:
    return f"Ribbons from {name} are not drawn: ribbons are drawn only between the records of one circle."


def log_one_circle_omissions(summary: InputSummary) -> None:
    """Write one WARNING line for each input the summary's records on one circle do not draw, and for each source
    of the ribbons a figure in another layout does not draw.

    Every path writes them once, where the summary names its sources as they are shown: the build of a typed request
    (``gbdraw.api.request_render.build_request_plan_diagram``), which the CLI, the typed API and the Python API share,
    and a Session replay, after it names each file by its stored name (``gbdraw.session``).
    """

    for item in summary.one_circle_omitted:
        logger.warning("%s", item.message)
    for name in summary.ribbons_not_drawn:
        logger.warning("%s", _ribbons_not_drawn_message(name))


def log_input_warnings(summary: InputSummary, *, warned: set[InputWarning] | None = None) -> None:
    """Write the summary's warnings as WARNING lines (the Python API's ``draw_circular`` and ``draw_linear``), but
    those of the inputs the figure's layout does not draw, which :func:`log_one_circle_omissions` wrote.

    ``warned`` holds the warnings the earlier Results of a batch wrote: a warning a later Result repeats is written
    once, and the new ones join it (``_unsaid``).
    """

    for warning in _unsaid(input_warnings(summary), set() if warned is None else warned):
        if warning.code not in _LAYOUT_WARNINGS:
            logger.warning("%s", warning.message)


def log_input_summary(
    summary: InputSummary,
    *,
    warned: set[InputWarning] | None = None,
    records_without_features: list[RecordInputSummary] | None = None,
) -> None:
    """Write the summary as CLI INFO lines and its warnings as WARNING lines, each of a batch once (``warned``,
    ``records_without_features``: see :func:`input_summary_lines`)."""

    for line in input_summary_lines(summary, records_without_features=records_without_features):
        logger.info("%s", line)
    log_input_warnings(summary, warned=warned)


def _linear_wrap_payload(wrap: LinearWrapSummary) -> LinearWrapPayload:
    return {
        "rowLength": wrap.row_length,
        "rowCount": wrap.row_count,
        "requested": wrap.requested,
        "recordRows": list(wrap.record_rows),
        "drawnAxisLength": DrawnExtent("linear", wrap.record_lengths, wrap.row_length).drawn_axis_length,
    }


def _record_payload(record: RecordInputSummary) -> RecordPayload:
    region = record.requested_region
    return {
        "sourceLength": record.source_length,
        "region": None if region is None else {"start": region[0], "end": region[1]},
    }


def input_summary_payload(
    summary: InputSummary,
    *,
    result_index: int,
    result_name: str,
    linear_wrap: LinearWrapSummary | None = None,
) -> InputSummaryPayload:
    """The Web's copy of the summary of one Result: the same lines and warnings the CLI logs, and the rows a wrapped
    Linear Result drew (``linear_wrap``, the CLI logs its message)."""

    return {
        "resultIndex": result_index,
        "resultName": result_name,
        "lines": list(input_summary_lines(summary)),
        "warnings": [{"code": item.code, "message": item.message} for item in input_warnings(summary)],
        "records": [_record_payload(record) for record in summary.records],
        "linearWrap": None if linear_wrap is None else _linear_wrap_payload(linear_wrap),
        "oneCircleOmitted": [{"kind": item.kind, "name": item.name} for item in summary.one_circle_omitted],
    }


__all__ = [
    "ANNOTATION_SET_NOT_DRAWN",
    "COMPARISON_RECORD_ID_REPEATED",
    "COMPARISON_ROWS_FILTERED_OUT",
    "COMPARISON_TABLE_EMPTY",
    "FeatureTypeTally",
    "INPUT_WARNINGS_OF_DRAWN_INPUT",
    "InputSummary",
    "InputSummaryPayload",
    "InputWarning",
    "InputWarningCode",
    "InputWarningPayload",
    "LinearWrapPayload",
    "NO_DRAWABLE_FEATURES",
    "ONE_CIRCLE_INPUT_NOT_DRAWN",
    "OneCircleOmissionPayload",
    "RECORD_CAPTIONS_OVERLAP",
    "RecordInputSummary",
    "RecordPayload",
    "RegionPayload",
    "RIBBONS_NOT_DRAWN",
    "RIBBONS_WITHOUT_ROOM",
    "RIBBONS_WITHOUT_ROOM_MESSAGE",
    "SCALE_MARKS_THINNED",
    "input_summary_lines",
    "input_summary_payload",
    "input_warnings",
    "log_input_summary",
    "records_without_features_line",
    "log_input_warnings",
    "log_one_circle_omissions",
    "source_record_subject",
    "summarize_inputs",
    "with_scale_marks_thinned",
]
