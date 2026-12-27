"""Normalized comparison contracts for Linear diagrams."""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Literal, Sequence, cast

import pandas as pd
from pandas import DataFrame

from gbdraw.analysis.record_order import reverse_outweighs, strand_weights
from gbdraw.core.record_metadata import _read_coord_map
from gbdraw.exceptions import ComparisonIdentityError, ValidationError
from gbdraw.io.comparisons import ComparisonFilter, comparison_table_text, filter_comparison_dataframe
from gbdraw.io.comparisons import ComparisonRowTally
from gbdraw.layout.record_coordinates import (
    DisplayFragment,
    RecordDisplayTransform,
    SourceInterval,
    alignment_cut_breakpoints,
)

if TYPE_CHECKING:
    from Bio.SeqRecord import SeqRecord

logger = logging.getLogger(__name__)


def _keeps_record_ends(transform: RecordDisplayTransform) -> bool:
    """Whether a comparison end on this record stays in record-local coordinates: it has neither a display start
    nor a place on a shared circle. Wrapped Linear rows keep them too, so this is not ``transform.projects``."""
    return transform.start_coordinate is None and transform.circle is None


def project_match_endpoints(
    endpoints: tuple[int, int, int, int],
    transforms: tuple[RecordDisplayTransform, RecordDisplayTransform],
) -> tuple[tuple[float, float, float, float], ...]:
    """Split existing record-local, directed inclusive endpoints at common t cuts.

    The source HSP remains untouched. Fractional opposite-side endpoints describe
    endpoint-linear geometry, including gapped hits, and are never sequence data.
    Both unset transforms retain the historical endpoint geometry exactly: the
    1-based inclusive bases as given. Otherwise the ends are display boundaries
    (0-based), counted round the whole circle for a record placed on one.
    """
    if all(map(_keeps_record_ends, transforms)):
        return (endpoints,)
    projected: list[tuple[tuple[float, float, int, int], ...]] = []
    source_spans = []
    for (start, end), transform in zip((endpoints[:2], endpoints[2:]), transforms, strict=True):
        if any(isinstance(value, bool) or int(value) != value for value in (start, end)):
            raise ValidationError("Comparison endpoints must be integer bases.")
        start, end = int(start), int(end)
        if not 1 <= min(start, end) <= max(start, end) <= transform.drawn_length:
            raise ValidationError("Comparison endpoints must lie within their record.")
        strand: Literal[-1, 1] = 1 if start <= end else -1
        span = SourceInterval(min(start, end) - 1, max(start, end), strand)
        if _keeps_record_ends(transform):
            directed = (span.start, span.end) if strand == 1 else (span.end, span.start)
            projected.append(((0.0, 1.0, *directed),))
            continue
        # A transform with a start coordinate or a circle always returns display fragments.
        fragments = cast("tuple[DisplayFragment, ...]", transform.project_local_parts((span,)))
        source_span = SourceInterval(
            min(part.source_start for part in fragments),
            max(part.source_end for part in fragments),
            cast("Literal[-1, 1]", fragments[0].orientation * transform.source_step),
        )
        source_spans.append((transform, source_span))
        intervals: list[tuple[float, float, int, int]] = []
        traversed = 0
        length = span.end - span.start
        for part in fragments:
            width = part.display_end - part.display_start
            directed = ((part.display_start, part.display_end) if part.orientation == 1
                        else (part.display_end, part.display_start))
            intervals.append((traversed / length, (traversed + width) / length, *directed))
            traversed += width
        projected.append(tuple(intervals))
    cuts = (0.0, *alignment_cut_breakpoints(*source_spans), 1.0)
    result: list[tuple[float, float, float, float]] = []
    for left, right in zip(cuts, cuts[1:]):
        coordinates: list[float] = []
        for endpoint_intervals in projected:
            lo, hi, start, end = next(
                part for part in endpoint_intervals if part[0] <= (left + right) / 2 < part[1]
            )
            coordinates.extend(start + (end - start) * (t - lo) / (hi - lo) for t in (left, right))
        result.append(cast("tuple[float, float, float, float]", tuple(coordinates)))
    return tuple(result)


@dataclass(frozen=True)
class LinearComparison:
    """A comparison result with explicit input-record endpoints.

    Both endpoints may be one record; which pairs a Linear diagram draws is
    :func:`validate_linear_comparison_topology`'s to decide.

    ``search_frame_text`` is the raw BLAST outfmt 6 text in the search frame
    when the planner produced ``matches`` from a LOSAT search or the Session
    decoder read them from a ``nucleotideBlast`` resource; the Session persists
    it as a ``nucleotideBlast`` resource, as the Web does.

    ``search_frame_gzip`` is the gzip file the decoder read ``search_frame_text``
    from, when it was gzip: a re-saved Session stores it as it is, as the Web
    does (receipt session.file-container). A writer that changes
    ``search_frame_text`` sets it to None.

    ``source_name`` is the name of the file the decoder read the rows from.

    ``protein_matches`` marks the rows of a LOSATP protein comparison: the
    protein analysis that made them sets it, and the input summary words the
    comparison by it. A Session stores it as the comparison's kind: a protein
    table as ``precomputedProteinComparison``, a BLAST table as ``nucleotideBlast``.

    ``drawn_feature_ids`` marks a table of a Session up to 40 without
    ``*_view_feature_svg_id`` columns: main's writers before ``3bca0e8d9``
    stored the drawn-frame feature ID there in ``*_feature_svg_id``, which is
    read as the view ID (OV-1183).
    """

    query_record_index: int
    subject_record_index: int
    matches: DataFrame
    search_frame_text: str | None = field(default=None, repr=False, compare=False)
    search_frame_gzip: bytes | None = field(default=None, repr=False, compare=False)
    drawn_feature_ids: bool = field(default=False, repr=False, compare=False)
    # The file the rows were read from, when they were (the input summary names it).
    source_name: str | None = field(default=None, repr=False, compare=False)
    protein_matches: bool = field(default=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        for name in ("query_record_index", "subject_record_index"):
            value = getattr(self, name)
            if not isinstance(value, int) or isinstance(value, bool) or value < 0:
                raise ValidationError(f"{name} must be a non-negative integer.")
        if not isinstance(self.matches, DataFrame):
            raise ValidationError("LinearComparison.matches must be a pandas DataFrame.")


@dataclass(frozen=True)
class ProteinComparisonFrames:
    """The protein comparisons a Linear diagram draws.

    ``ordered`` pairs record ``i`` with ``i + 1`` (``None`` when the analysis
    made none); ``pairs`` name their records. A protein analysis or a
    collinearity projection returns one value of this type whole, so the
    render stages that take it can key it by the stage that built it.
    """

    ordered: tuple[DataFrame, ...] | None = None
    pairs: tuple[LinearComparison, ...] = ()


def merge_linear_comparisons(
    comparisons: Sequence[LinearComparison],
) -> tuple[LinearComparison, ...]:
    """Merge multiple sources for the same directed endpoint pair."""

    grouped: dict[tuple[int, int], list[DataFrame]] = {}
    order: list[tuple[int, int]] = []
    for comparison in comparisons:
        if not isinstance(comparison, LinearComparison):
            raise ValidationError("linear_comparisons must contain LinearComparison values.")
        key = (comparison.query_record_index, comparison.subject_record_index)
        if key not in grouped:
            grouped[key] = []
            order.append(key)
        grouped[key].append(comparison.matches)
    return tuple(
        LinearComparison(
            query_record_index=query_index,
            subject_record_index=subject_index,
            matches=(
                frames[0].reset_index(drop=True)
                if len(frames) == 1
                else pd.concat(frames, ignore_index=True)
            ),
        )
        for (query_index, subject_index) in order
        for frames in (grouped[(query_index, subject_index)],)
    )


def validate_linear_comparison_topology(
    comparisons: Sequence[LinearComparison],
    rows_by_record: Sequence[int],
) -> None:
    """Reject same-row, same-record, and non-adjacent-row comparison edges."""

    record_count = len(rows_by_record)
    for comparison in comparisons:
        query_index = comparison.query_record_index
        subject_index = comparison.subject_record_index
        if query_index >= record_count or subject_index >= record_count:
            raise ValidationError(
                "Linear comparison endpoint is outside the loaded records: "
                f"query=#{query_index + 1}, subject=#{subject_index + 1}, "
                f"record_count={record_count}.",
                diagnostic={"code": "COMPARISON_INPUT"},
            )
        if query_index == subject_index:
            raise ValidationError(
                "A Linear comparison must connect two different records.",
                diagnostic={"code": "COMPARISON_INPUT"},
            )
        query_row = int(rows_by_record[query_index])
        subject_row = int(rows_by_record[subject_index])
        if query_row == subject_row:
            raise ValidationError(
                "Linear comparison endpoints must be in different rows: "
                f"query=#{query_index + 1} row={query_row + 1}, "
                f"subject=#{subject_index + 1} row={subject_row + 1}.",
                diagnostic={"code": "COMPARISON_INPUT"},
            )
        if abs(query_row - subject_row) != 1:
            raise ValidationError(
                "Linear comparison endpoints must be in adjacent rows: "
                f"query=#{query_index + 1} row={query_row + 1}, "
                f"subject=#{subject_index + 1} row={subject_row + 1}.",
                diagnostic={"code": "COMPARISON_INPUT"},
            )


_VERSION_SUFFIX = re.compile(r"\.[0-9]+$")
_FEATURE_BINDING_COLUMNS = frozenset(
    f"{role}_{name}" for role in ("query", "subject") for name in ("feature_index", "feature_svg_id")
)


def search_frame_linear_comparisons(
    blast_tables: Sequence[DataFrame],
    protein_comparisons: ProteinComparisonFrames | None,
    linear_comparisons: Sequence[LinearComparison],
    thresholds: ComparisonFilter,
    rows_by_record: Sequence[int],
    multi_record_enabled: bool,
) -> tuple[LinearComparison, ...]:
    """Filter, merge and validate the comparisons of a Linear diagram in the search frame.

    The ordered tables (comparison files, then protein comparisons) pair
    record ``i`` with ``i + 1``; explicit comparisons (given, then protein
    pairs) name their records. The render stage projects the result onto the
    records; ``auto_orient`` reads it without protein comparisons.
    """

    proteins = protein_comparisons or ProteinComparisonFrames()
    sources = [
        [filter_comparison_dataframe(table, thresholds) for table in source]
        for source in (blast_tables, proteins.ordered)
        if source
    ]
    ordered_frames: list[DataFrame] = []
    for index in range(max((len(source) for source in sources), default=0)):
        frames = [source[index] for source in sources if index < len(source)]
        ordered_frames.append(frames[0] if len(frames) == 1 else pd.concat(frames, ignore_index=True))
    normalized = [
        LinearComparison(
            item.query_record_index,
            item.subject_record_index,
            filter_comparison_dataframe(item.matches, thresholds),
        )
        for item in (*linear_comparisons, *proteins.pairs)
    ]
    if ordered_frames:
        if multi_record_enabled:
            raise ValidationError(
                "Ordered comparison tables pair record i with record i + 1, which is "
                "ambiguous when a Linear row holds more than one record. On the command "
                "line, list each table with its query and subject in --comparisons_table "
                "instead of -b/--blast; in Python, pass LinearComparison values."
            )
        # A table past the last record fails the topology check below.
        normalized.extend(
            LinearComparison(index, index + 1, frame)
            for index, frame in enumerate(ordered_frames)
        )
    normalized = list(merge_linear_comparisons(normalized))
    validate_linear_comparison_topology(normalized, rows_by_record)
    return tuple(normalized)


TableIdIndex = tuple[dict[str, list[int]], dict[str, list[int]]]


def table_id_index(names: Sequence[Sequence[str]]) -> TableIdIndex:
    """Index each item's names exactly and without a version suffix (PD-OI-074)."""

    exact: dict[str, list[int]] = {}
    loose: dict[str, list[int]] = {}
    for index, item_names in enumerate(names):
        for name in item_names:
            text = str(name or "").strip()
            if not text or text == "<unknown name>":
                continue
            for keys, key in ((exact, text), (loose, _VERSION_SUFFIX.sub("", text))):
                if index not in keys.setdefault(key, []):
                    keys[key].append(index)
    return exact, loose


def table_id_matches(value: str, index: TableIdIndex) -> list[int]:
    """The items a table's sequence ID names: by the exact ID, else by the ID without a version
    suffix, so that distinct versions stay distinct (PD-OI-074)."""

    exact, loose = index
    return exact.get(value, []) or loose.get(_VERSION_SUFFIX.sub("", value), [])


def _record_id_index(records: Sequence[object]) -> TableIdIndex:
    """Index record IDs and names exactly and without a version suffix."""

    return table_id_index([
        [str(getattr(record, attribute, "") or "") for attribute in ("id", "name")] for record in records
    ])


def _resolve_table_id(
    value: str,
    endpoint: int,
    index: TableIdIndex,
) -> tuple[Literal["match", "conflict", "unknown"], int | None]:
    """Match exact IDs before version-tolerant IDs so distinct versions stay distinct."""

    named = table_id_matches(value, index)
    if endpoint in named:
        return "match", endpoint
    if named:
        return "conflict", named[0]
    return "unknown", None


def _rows_without_feature_binding(frame: DataFrame) -> DataFrame:
    """Return the rows that carry no source-feature binding.

    Sources for one endpoint pair are merged before this check, so uploaded
    rows can share a frame with bound LOSATP or saved protein rows.
    """

    if not _FEATURE_BINDING_COLUMNS <= set(frame.columns):
        return frame
    binding = frame.loc[:, sorted(_FEATURE_BINDING_COLUMNS)]
    present = binding.notna() & binding.astype(str).apply(lambda column: column.str.strip() != "")
    return frame.loc[~present.any(axis=1)]


def project_search_frame_comparisons(
    comparisons: Sequence[LinearComparison],
    records: Sequence[SeqRecord],
) -> tuple[LinearComparison, ...]:
    """Project comparison table rows from the search frame into each record (PD-OI-073).

    Every comparison table (``-b`` files, comparison tables, uploaded and
    generated LOSAT rows) is read in the search frame: the selected and cropped
    record, 1-based, in the source strand. A reverse-complemented record maps a
    coordinate x to L + 1 - x. Rows bound to source features keep the view
    projection of the planner. A row outside 1..L of its record is rejected
    instead of drawn beyond the record. This is the one owner of the projection;
    persisted requests and Sessions keep the search frame.
    """

    projected: list[LinearComparison] = []
    for comparison in comparisons:
        frame = _rows_without_feature_binding(comparison.matches)
        if frame.empty:
            projected.append(comparison)
            continue
        for role, record_index, columns in (
            ("query", comparison.query_record_index, ("qstart", "qend")),
            ("subject", comparison.subject_record_index, ("sstart", "send")),
        ):
            record = records[record_index]
            length = len(record)
            values = frame.loc[:, list(columns)].apply(pd.to_numeric, errors="coerce")
            outside = ~((values >= 1) & (values <= length) & (values == values.round())).all(axis=1)
            if outside.any():
                first = frame.loc[outside].iloc[0]
                raise ValidationError(
                    f"Comparison between query record #{comparison.query_record_index + 1} and subject "
                    f"record #{comparison.subject_record_index + 1}: {int(outside.sum())} row(s) have "
                    f"{role} coordinates outside 1..{length} of record "
                    f"{str(getattr(record, 'id', '')).strip()!r} (for example "
                    f"{first[columns[0]]}..{first[columns[1]]}). Comparison tables use coordinates "
                    "of the selected and cropped record in the source strand.",
                    diagnostic={
                        "code": "COMPARISON_INPUT",
                        "reason": "SEARCH_FRAME",
                        "column": 7 if role == "query" else 9,  # qstart or sstart
                        "queryRecordIndex": comparison.query_record_index,
                        "subjectRecordIndex": comparison.subject_record_index,
                    },
                )
        projected.append(reverse_unbound_endpoint_rows(
            comparison,
            *(_endpoint_frame(records[index]) for index in (comparison.query_record_index, comparison.subject_record_index)),
        ))
    return tuple(projected)


def auto_orient_reversed_records(
    comparisons: Sequence[LinearComparison],
    rows_by_record: Sequence[int],
    reversed_records: Sequence[bool],
) -> frozenset[int]:
    """Return the records that auto-orientation reverse-complements (``auto_orient``).

    ``comparisons`` are the nucleotide comparisons of the diagram in the search
    frame after its match thresholds; rows bound to source features (protein
    results) are not read. ``reversed_records`` marks the records an explicit
    reverse (a reverse flag or a region's ``:rc``) already draws
    reverse-complemented: they keep that orientation.

    Records are decided row by row; the records of the first row keep their
    orientation. For a record R of a later row, every hit between R and a
    record P of the row above weighs its ``alignment_length`` (BLAST column 4).
    The hit is reverse when its strands in the search frame differ
    (:func:`gbdraw.analysis.record_order.strand_weights`), and the other way
    round when P is drawn reverse-complemented. R is reverse-complemented when
    its reverse hits weigh more than half of all its hits against that row
    (:func:`~gbdraw.analysis.record_order.reverse_outweighs`, the rule
    ``record_order`` "reference" reads too); at exactly half, or without hits,
    it keeps its orientation.
    """

    # (record, record of the row above) -> [forward, reverse] weight in the search frame.
    weights: dict[tuple[int, int], list[float]] = {}
    for comparison in comparisons:
        frame = _rows_without_feature_binding(comparison.matches)
        if frame.empty:
            continue
        forward_weight, reverse_weight = strand_weights(frame)
        query, subject = comparison.query_record_index, comparison.subject_record_index
        for record, above in ((query, subject), (subject, query)):
            if rows_by_record[above] == rows_by_record[record] - 1:
                pair = weights.setdefault((record, above), [0.0, 0.0])
                pair[0] += forward_weight
                pair[1] += reverse_weight
    drawn_reversed = [bool(value) for value in reversed_records]
    auto_reversed: set[int] = set()
    for record in sorted(range(len(drawn_reversed)), key=lambda index: (rows_by_record[index], index)):
        if drawn_reversed[record]:
            continue
        total = reverse = 0.0
        for (target, above), (forward_weight, reverse_weight) in weights.items():
            if target == record:
                total += forward_weight + reverse_weight
                reverse += forward_weight if drawn_reversed[above] else reverse_weight
        if reverse_outweighs(reverse, total):
            drawn_reversed[record] = True
            auto_reversed.add(record)
    return frozenset(auto_reversed)


def _endpoint_frame(record: SeqRecord) -> tuple[int, bool]:
    return len(record), _read_coord_map(record)[1] == -1


def reverse_unbound_endpoint_rows(
    comparison: LinearComparison,
    query: tuple[int, bool],
    subject: tuple[int, bool],
) -> LinearComparison:
    """Map the unbound rows of each reversed endpoint ``(L, True)`` x -> L + 1 - x.

    The map is its own inverse: it projects search-frame rows onto a reversed
    record and converts rows of a reversed record back to its search frame.
    """

    frame = _rows_without_feature_binding(comparison.matches)
    if frame.empty or not (query[1] or subject[1]):
        return comparison
    updated = comparison.matches.copy()
    for (length, reverse), columns in ((query, ("qstart", "qend")), (subject, ("sstart", "send"))):
        if reverse:
            for column in columns:
                updated.loc[frame.index, column] = int(length) + 1 - pd.to_numeric(frame[column]).astype(int)
    return replace(comparison, matches=updated)


def reverse_unbound_endpoint_span(
    start: int,
    end: int,
    strand: int | None,
    endpoint: tuple[int, bool],
) -> tuple[int, int, int | None]:
    """Map one 1-based span of a reversed endpoint ``(L, True)`` as its rows map.

    x -> L + 1 - x and the strand negates; the map is its own inverse. A typed
    item without feature tags (a Session 39 collinearity anchor) is decided by
    its record this way, as :func:`reverse_unbound_endpoint_rows` decides rows.
    """

    length, reverse = endpoint
    if not reverse:
        return start, end, strand
    return int(length) + 1 - int(start), int(length) + 1 - int(end), -strand if strand in (-1, 1) else strand


def reverse_endpoint_table_text(
    text: str,
    query: tuple[int, bool],
    subject: tuple[int, bool],
) -> str:
    """Rewrite one nucleotide table between a record's frame and its reverse complement.

    ``query`` and ``subject`` are ``(L, reversed)`` of each endpoint record;
    rows of a reversed endpoint map x -> L + 1 - x, the map of
    :func:`project_search_frame_comparisons`, which is its own inverse. The Web
    Session reader converts origin/main Sessions (version 42 and older, rows
    stored after the reverse complement) once at Load; the Session writer
    converts rows into the frame of a reverse-complemented record it persists
    as a sequence.
    """

    from io import StringIO

    from gbdraw.io.comparisons import read_comparison_table

    frame = read_comparison_table(StringIO(str(text or "")), label="comparison table")
    for (length, reverse), columns in ((query, ("qstart", "qend")), (subject, ("sstart", "send"))):
        values = frame.loc[:, list(columns)].astype(int)
        if reverse and not ((values >= 1) & (values <= int(length))).all(axis=None):
            raise ValidationError(
                f"Comparison rows lie outside 1..{int(length)} of their reverse-complemented record.",
                diagnostic={"code": "COMPARISON_INPUT", "reason": "SEARCH_FRAME"},
            )
    converted = comparison_table_text(reverse_unbound_endpoint_rows(LinearComparison(0, 1, frame), query, subject).matches)
    assert converted is not None  # the 12 columns read_comparison_table returns
    return converted


# The one code of a ``ComparisonRecordIdWarning``; a Session stores it in ``runMetadata.comparisonWarnings``.
ComparisonWarningCode = Literal["comparison_record_id_unmatched"]
COMPARISON_RECORD_ID_UNMATCHED: ComparisonWarningCode = "comparison_record_id_unmatched"


@dataclass(frozen=True)
class ComparisonTableTally:
    """The rows one Linear comparison table had and kept by the thresholds.

    ``source_name`` is the file of a ``-b`` table; a comparison given as a record
    pair (a LOSAT search, a comparison table row) has none.
    """

    source_name: str | None
    query_record_index: int
    subject_record_index: int
    tally: ComparisonRowTally
    # A LOSATP protein comparison. Its rows are what the protein analysis draws
    # (hits, collinearity blocks, or reciprocal best-hit pairs, by mode), after
    # it applied the thresholds itself (OV-2389), so the tally counts no threshold.
    protein_matches: bool = False
    # The ``-b`` file's path as the request named it: its identity, which the shown ``source_name`` is not. The
    # Linear request plan names the tally by it (``given_file_name``), once, for the metadata and the input summary.
    source_path: str | None = None


@dataclass(frozen=True)
class ComparisonRecordIdWarning:
    """Table rows whose sequence IDs name no displayed record (PD-OI-074).

    The rows stay on the endpoint records assigned by position. The CLI logs
    ``message``; the Web adapter carries it in the Run metadata because browser
    execution discards logging.
    """

    query_record_index: int
    subject_record_index: int
    query_record_id: str
    subject_record_id: str
    row_count: int
    example_ids: tuple[str, ...]
    message: str
    code: ComparisonWarningCode = COMPARISON_RECORD_ID_UNMATCHED


def validate_linear_comparison_record_ids(
    comparisons: Sequence[LinearComparison],
    records: Sequence[object],
) -> tuple[ComparisonRecordIdWarning, ...]:
    """Check table query/subject IDs against each comparison's endpoint records.

    A row that names the opposite endpoint or another displayed record raises
    ComparisonIdentityError. IDs that name no displayed record keep positional
    placement; each affected endpoint pair is logged and returned as a warning.
    Version suffixes (``.1``) are tolerated. Rows bound to source features are
    checked by feature identity instead. Every Linear comparison input (``-b``
    files, comparison tables, typed and Web requests) reaches this check beside
    the topology check.
    """

    warnings: list[ComparisonRecordIdWarning] = []
    id_index = _record_id_index(records)
    for comparison in comparisons:
        frame = _rows_without_feature_binding(comparison.matches)
        if frame.empty:
            continue
        endpoints = {
            "query": comparison.query_record_index,
            "subject": comparison.subject_record_index,
        }
        record_ids = {
            role: str(getattr(records[endpoint], "id", "")).strip()
            for role, endpoint in endpoints.items()
        }
        pair = (
            f"query record #{endpoints['query'] + 1} {record_ids['query']!r} and subject record "
            f"#{endpoints['subject'] + 1} {record_ids['subject']!r}"
        )
        unknown_rows = pd.Series(False, index=frame.index)
        unknown_ids: list[str] = []
        for role, endpoint in endpoints.items():
            if role not in frame.columns:
                continue
            table_ids = frame[role].astype(str).str.strip()
            unknown_role_ids: list[str] = []
            for value in table_ids.unique():
                status, named = _resolve_table_id(str(value), endpoint, id_index)
                if status == "unknown":
                    unknown_role_ids.append(str(value))
                elif status == "conflict" and named is not None:
                    other = endpoints["subject" if role == "query" else "query"]
                    target = (
                        f"the {'subject' if role == 'query' else 'query'} record"
                        if named == other
                        else f"record #{named + 1} {str(getattr(records[named], 'id', '')).strip()!r}"
                    )
                    raise ComparisonIdentityError(
                        f"Comparison between {pair}: the {role} column names {str(value)!r}, "
                        f"which is {target}, not the {role} record. Swap the query and subject "
                        "columns of the table or assign the table to the matching record pair.",
                        reason="RECORD_ID",
                        diagnostic={
                            "code": "COMPARISON_INPUT",
                            "reason": "RECORD_ID",
                            "column": 1 if role == "query" else 2,  # BLAST outfmt 6 column
                            "queryRecordIndex": endpoints["query"],
                            "subjectRecordIndex": endpoints["subject"],
                        },
                    )
            unknown_rows |= table_ids.isin(unknown_role_ids)
            unknown_ids.extend(value for value in unknown_role_ids if value not in unknown_ids)
        if unknown_ids:
            row_count = int(unknown_rows.sum())
            example_ids = tuple(unknown_ids[:3])
            message = (
                f"Comparison between {pair}: {row_count} row(s) use sequence IDs that match no "
                f"displayed record ({', '.join(repr(value) for value in example_ids)}); "
                "these rows are drawn on the records assigned by position."
            )
            logger.warning("%s", message)
            warnings.append(
                ComparisonRecordIdWarning(
                    query_record_index=endpoints["query"],
                    subject_record_index=endpoints["subject"],
                    query_record_id=record_ids["query"],
                    subject_record_id=record_ids["subject"],
                    row_count=row_count,
                    example_ids=example_ids,
                    message=message,
                )
            )
    return tuple(warnings)


__all__ = [
    "TableIdIndex",
    "table_id_index",
    "table_id_matches",
    "COMPARISON_RECORD_ID_UNMATCHED",
    "ComparisonWarningCode",
    "ComparisonRecordIdWarning",
    "ComparisonTableTally",
    "LinearComparison",
    "ProteinComparisonFrames",
    "auto_orient_reversed_records",
    "merge_linear_comparisons",
    "project_search_frame_comparisons",
    "reverse_unbound_endpoint_span",
    "search_frame_linear_comparisons",
    "validate_linear_comparison_record_ids",
    "validate_linear_comparison_topology",
]
