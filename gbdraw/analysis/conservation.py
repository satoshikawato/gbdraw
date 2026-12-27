"""Circular conservation-ring input loading and normalization."""

from __future__ import annotations

import hashlib
import io
import logging
from dataclasses import dataclass, replace
from typing import Iterable, Literal, Mapping, Sequence, TypeAlias, cast

import pandas as pd
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame

from gbdraw.config.models.objects import ConservationColorScheme
from gbdraw.core.color import normalize_hex_color, tint_color
from gbdraw.annotations.resolve import _source_interval_to_local
from gbdraw.core.record_metadata import _read_coord_map, _record_frame_base
from gbdraw.exceptions import ValidationError
from gbdraw.io.colors import resolve_color_to_hex
from gbdraw.io.comparison_sequences import comparison_default_label
from gbdraw.io.filenames import given_file_name, named_input_error
from gbdraw.tracks.circular import CircularTrackSlot
from gbdraw.io.comparisons import (
    COMPARISON_COLUMNS,
    ComparisonFileError,
    ComparisonFilter,
    filter_comparison_dataframe,
    normalize_comparison_dataframe,
    read_comparison_resource,
    read_comparison_table,
)

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class ConservationSearchResult:
    """Raw outfmt 6 rows of one similarity ring that a LOSAT search produced.

    The planner sets these in place of the search intent. ``name`` is the raw
    TSV filename (Session resource and ``--losat_output_dir`` file). A Session
    stores them as ``conservationBlastFiles``, so replay reads them as files.
    """

    name: str
    text: str

    def __post_init__(self) -> None:
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValidationError(
                "ConservationSearchResult.name must be a non-empty string.",
                diagnostic={"code": "INPUT_INVALID", "field": "conservation_search_results"},
            )
        if not isinstance(self.text, str):
            raise ValidationError(
                "ConservationSearchResult.text must be a string.",
                diagnostic={"code": "INPUT_INVALID", "field": "conservation_search_results"},
            )


@dataclass(frozen=True, eq=False)
class ConservationTable:
    """One conservation input read once: its parsed rows, or why it could not be read.

    A figure assembled again with other settings (the label fit rows) filters
    these rows instead of reading the file again (OV-720). ``name`` is the
    file path or search result name; ``given_name`` is the name the file was
    given as (:func:`given_file_name` of the request's file names: the Web's or
    a replay's copy reads under another path), which a ring with no label is
    labeled by.
    """

    name: str
    given_name: str
    rows: DataFrame | None
    reason: str | None = None


ConservationInput: TypeAlias = str | ConservationSearchResult | ConservationTable


def _input_name(source: ConservationInput) -> str:
    return source.name if isinstance(source, (ConservationSearchResult, ConservationTable)) else str(source)


def read_conservation_inputs(
    sources: Sequence[ConservationInput] | None, file_names: Mapping[str, str] | None = None
) -> tuple[ConservationTable, ...]:
    """Read every conservation input once, keeping its rows or the reason it was unreadable.

    The reason names a copy of a file (a replay's, the Web's) by the name the request's ``file_names`` give it
    (:func:`gbdraw.io.filenames.named_input_error`).
    """

    return tuple(_read_conservation_input(source, file_names or {}) for source in sources or ())


def _read_conservation_input(source: ConservationInput, file_names: Mapping[str, str]) -> ConservationTable:
    """Read one input; a staged file gives its rows that resource's identity.

    The identity lets the ``conservation_tracks`` render stage that filters
    the rows be reused across requests; rows of a search result are keyed by
    their text.
    """

    if isinstance(source, ConservationTable):
        return source
    given_name = given_file_name(file_names, _input_name(source))
    # Deferred: gbdraw.api imports this module.
    from gbdraw.api.prepared import register_prepared_value_identity

    try:
        if isinstance(source, ConservationSearchResult):
            # Resolved LOSAT rows take the file path's reader (byte-identical rings).
            rows = read_comparison_table(io.StringIO(source.text), label=source.name)
            register_prepared_value_identity(
                rows,
                ("conservation_search_result", source.name, hashlib.sha256(source.text.encode("utf-8")).hexdigest()),
            )
        else:
            rows = read_comparison_resource(source)
    except ComparisonFileError as exc:
        return ConservationTable(_input_name(source), given_name, None, str(named_input_error(exc, file_names)))
    except ValidationError as exc:
        return ConservationTable(_input_name(source), given_name, None, str(exc))
    return ConservationTable(_input_name(source), given_name, rows)


ConservationReferenceSide = Literal["query", "subject"]
ConservationReferenceMode = Literal["query", "subject", "auto"]

NORMALIZED_CONSERVATION_COLUMNS = (
    "source_index",
    "source_hit_index",
    "track_index",
    "track_label",
    "reference_side",
    "reference_match_key",
    "reference_record_id",
    "query",
    "subject",
    "qstart",
    "qend",
    "sstart",
    "send",
    "start",
    "end",
    "draw_start",
    "draw_end",
    "identity",
    "alignment_length",
    "mismatches",
    "gap_opens",
    "evalue",
    "bitscore",
    "orientation",
    "full_reference",
)


@dataclass(frozen=True)
class ConservationSource:
    source_index: int
    label: str
    color: str | None
    dataframe: DataFrame | None
    path: str | None = None
    skipped: bool = False
    skip_reason: str | None = None


@dataclass(frozen=True)
class ConservationTrack:
    source_index: int
    track_index: int
    track_label: str
    track_color: str | None
    reference_side: ConservationReferenceSide | None
    hits: DataFrame


@dataclass(frozen=True)
class DrawnConservationRing:
    """One ring a record draws: the ``conservation_tracks`` stage's own track, unchanged, so its identity keys the
    render stages that read it; the colour the ring draws (``None``: the configured default gradient); and the name
    its Legend row draws (``LegendTable.ring_names``), ``None`` until the assembly names the ring."""

    track: ConservationTrack
    color: str | None
    legend_name: str | None = None


@dataclass(frozen=True)
class ConservationLegendSource:
    """What a legend reads from one drawn conservation track: its label, color, and identity."""

    track_label: str
    track_color: str | None
    source_index: int
    track_index: int

    @classmethod
    def of(cls, track: ConservationTrack, color: str | None) -> ConservationLegendSource:
        return cls(track.track_label, color, int(track.source_index), int(track.track_index))


def conservation_legend_sources(
    rings: Sequence[DrawnConservationRing] | None,
) -> tuple[ConservationLegendSource, ...]:
    """The legend's rings: the drawn rings (``resolve_drawn_conservation_rings``), outermost first."""

    return tuple(ConservationLegendSource.of(ring.track, ring.color) for ring in rings or ())


def named_conservation_rings(
    rings: Sequence[DrawnConservationRing], names: Mapping[int, str]
) -> tuple[DrawnConservationRing, ...]:
    """The rings, each with the name its Legend row draws (``LegendTable.ring_names``, by ``track_index``); a ring
    already named keeps its name (a Multi-Record Canvas names its records' rings from its shared Legend)."""

    return tuple(
        ring if ring.legend_name is not None else replace(ring, legend_name=names.get(int(ring.track.track_index)))
        for ring in rings
    )


@dataclass(frozen=True)
class ConservationLoadResult:
    sources: tuple[ConservationSource, ...]
    skipped_sources: tuple[ConservationSource, ...]


def normalize_conservation_reference(value: object | None) -> ConservationReferenceMode:
    normalized = str(value or "auto").strip().lower()
    if normalized not in {"query", "subject", "auto"}:
        raise ValidationError("conservation_reference must be one of: query, subject, auto")
    return cast(ConservationReferenceMode, normalized)


def empty_normalized_conservation_hits() -> DataFrame:
    return DataFrame(columns=NORMALIZED_CONSERVATION_COLUMNS)


def default_conservation_label(source_index: int, given_name: str | None) -> str:
    """The label of ring ``source_index`` whose file names none: :func:`comparison_default_label` of the name its
    file was given as (D-03, as for a FASTA ring and in the Web), or ``Conservation <n>`` without a file or a name."""

    return comparison_default_label(given_name or "") or f"Conservation {int(source_index) + 1}"


def _given_name(source: ConservationInput) -> str:
    """The name a ring's file was given as: read by :func:`read_conservation_inputs`, else the path's own name."""

    return source.given_name if isinstance(source, ConservationTable) else given_file_name({}, _input_name(source))


def normalize_conservation_color(value: object | None) -> str | None:
    text = str(value or "").strip()
    if not text:
        return None
    try:
        return normalize_hex_color(resolve_color_to_hex(text))
    except Exception as exc:
        raise ValidationError(f"Invalid conservation color {text!r}. Use an SVG color name or #RRGGBB.") from exc


def _default_conservation_color(value: object | None, leaf: str) -> str:
    """A configured default ring color: a config-accepted value this domain rejects names its leaf."""

    path = f"objects.conservation.{leaf}"
    try:
        color = normalize_conservation_color(value)
    except ValidationError as exc:
        raise ValidationError(
            f"{path} {str(value).strip()!r} cannot color a conservation ring. Use an SVG color name or #RRGGBB.",
            diagnostic={"code": "INPUT_INVALID", "reason": "COLOR", "configPath": path},
        ) from exc
    if color is None:
        raise ValidationError(
            f"{path} must be a color.",
            diagnostic={"code": "INPUT_INVALID", "reason": "COLOR", "configPath": path},
        )
    return color


def conservation_track_gradient_colors(
    track_color: object | None,
    *,
    default_min_color: str,
    default_max_color: str,
) -> tuple[str, str]:
    normalized_track_color = normalize_conservation_color(track_color)
    if normalized_track_color is None:
        return (
            _default_conservation_color(default_min_color, "min_color"),
            _default_conservation_color(default_max_color, "max_color"),
        )
    return tint_color(normalized_track_color), normalized_track_color


# The colours of the rings without a colour of their own, by drawn position (outermost first), repeating
# (PD-OI-110). ``same`` draws the configured default gradient (``objects.conservation`` min/max colours).
_PER_FIVE_HUES = ("#8b9cc1", "#c88890", "#62ad9a", "#bf89ab", "#7caa7e", "#bc9464")
CONSERVATION_COLOR_SCHEMES: Mapping[ConservationColorScheme, tuple[str, ...]] = {
    "same": (),
    "ten": (
        "#81a5cc", "#e5a972", "#8fc4c0", "#d38282", "#c6bebb",
        "#7cb075", "#be92b2", "#ead487", "#ae8e7c", "#ffafb7",
    ),
    "per_five": tuple(hue for hue in _PER_FIVE_HUES for _ in range(5)),
}


def _slot_track_index(params: Mapping[str, object] | None) -> int:
    return int(cast("int | str", (params or {}).get("track_index", 0) or 0))


def conservation_slot_track(
    params: Mapping[str, object] | None, tracks: Sequence[ConservationTrack] | None
) -> ConservationTrack | None:
    """The track a ``sequence_conservation`` slot draws: the one its ``track_index`` names."""

    track_index = _slot_track_index(params)
    return next((track for track in (tracks or ()) if int(track.track_index) == track_index), None)


def conservation_slot_ring(
    params: Mapping[str, object] | None, rings: Sequence[DrawnConservationRing] | None
) -> DrawnConservationRing | None:
    """The drawn ring a ``sequence_conservation`` slot draws: the one its ``track_index`` names."""

    track_index = _slot_track_index(params)
    return next((ring for ring in (rings or ()) if int(ring.track.track_index) == track_index), None)


def resolve_drawn_conservation_rings(
    scheme: ConservationColorScheme | str,
    slots: Sequence[CircularTrackSlot] | None,
    tracks: Sequence[ConservationTrack],
) -> tuple[DrawnConservationRing, ...]:
    """The drawn rings, outermost first, each with the colour it draws; the tracks themselves are not copied.

    ``slots`` is the final slot list (stacked outermost first). A ring keeps its own colour; a ring without one
    takes the scheme colour of its drawn position (``None`` under ``same``). Rings no enabled slot draws are left
    out, so the ring groups and the legend read one list. The rings are unnamed (``named_conservation_rings``).
    """

    cycle = CONSERVATION_COLOR_SCHEMES[cast(ConservationColorScheme, scheme)]
    drawn: list[DrawnConservationRing] = []
    drawn_indexes: set[int] = set()
    for slot in slots or ():
        if not slot.enabled or str(slot.renderer) != "sequence_conservation":
            continue
        track = conservation_slot_track(slot.params, tracks)
        if track is None or int(track.track_index) in drawn_indexes:
            continue
        drawn_indexes.add(int(track.track_index))
        drawn.append(
            DrawnConservationRing(track, track.track_color or (cycle[len(drawn) % len(cycle)] if cycle else None))
        )
    return tuple(drawn)


def _filter_normalized_dataframe(dataframe: DataFrame, blast_config: ComparisonFilter) -> DataFrame:
    df = dataframe.copy()
    # Keep the original source-row identity through filtering and paint-order sorting.
    df["source_hit_index"] = range(len(df))
    filtered = filter_comparison_dataframe(df, blast_config)
    return filtered.loc[:, [*COMPARISON_COLUMNS, "source_hit_index"]].reset_index(drop=True)


def _load_conservation_file(
    path: ConservationInput,
    blast_config: ComparisonFilter,
) -> tuple[DataFrame | None, str | None]:
    # A path read here (not by ``read_conservation_inputs``) is named as given.
    table = _read_conservation_input(path, {})
    if table.rows is None:
        return None, table.reason
    try:
        return _filter_normalized_dataframe(table.rows, blast_config), None
    except ValidationError as exc:
        return None, str(exc)


def load_conservation_sources(
    *,
    blast_config: ComparisonFilter,
    conservation_files: Sequence[ConservationInput] | None = None,
    conservation_dataframes: Sequence[DataFrame] | None = None,
    labels: Sequence[str] | None = None,
    colors: Sequence[str] | None = None,
) -> ConservationLoadResult:
    """Load conservation sources while preserving user-visible source indexes."""

    files = list(conservation_files or [])
    dataframes = list(conservation_dataframes or [])
    logical_count = max(len(files), len(dataframes))
    if logical_count == 0:
        return ConservationLoadResult(sources=(), skipped_sources=())
    if labels is not None and len(labels) < logical_count:
        raise ValidationError(
            f"Expected at least {logical_count} conservation label(s); got {len(labels)}."
        )
    if colors is not None and len(colors) < logical_count:
        raise ValidationError(
            f"Expected at least {logical_count} conservation color(s); got {len(colors)}."
        )

    sources: list[ConservationSource] = []
    skipped: list[ConservationSource] = []

    for source_index in range(logical_count):
        path = files[source_index] if source_index < len(files) else None
        label = str(labels[source_index]).strip() if labels is not None else ""
        if not label:
            label = default_conservation_label(source_index, _given_name(path) if path is not None else None)
        color = normalize_conservation_color(colors[source_index]) if colors is not None else None

        valid_frames: list[DataFrame] = []
        skip_reasons: list[str] = []

        if path is not None:
            frame, reason = _load_conservation_file(
                path if isinstance(path, (ConservationSearchResult, ConservationTable)) else str(path),
                blast_config,
            )
            if frame is not None:
                valid_frames.append(frame)
            elif reason:
                logger.warning("Skipping conservation source %s file: %s", source_index, reason)
                skip_reasons.append(reason)

        if source_index < len(dataframes):
            try:
                valid_frames.append(
                    _filter_normalized_dataframe(
                        normalize_comparison_dataframe(dataframes[source_index]),
                        blast_config,
                    )
                )
            except ValidationError as exc:
                reason = f"error parsing conservation dataframe {source_index}: {exc}"
                logger.warning("%s", reason)
                skip_reasons.append(reason)

        if valid_frames:
            merged = (
                pd.concat(valid_frames, ignore_index=True)
                if len(valid_frames) > 1
                else valid_frames[0].copy()
            )
            # DataFrame and file inputs can be merged for one logical source. A
            # single monotonically increasing index keeps IDs unique in that case.
            merged["source_hit_index"] = range(len(merged))
            sources.append(
                ConservationSource(
                    source_index=source_index,
                    label=label,
                    color=color,
                    dataframe=merged.reset_index(drop=True),
                    path=_input_name(path) if path is not None else None,
                )
            )
            continue

        reason = "; ".join(skip_reasons) if skip_reasons else "no valid conservation data"
        skipped_source = ConservationSource(
            source_index=source_index,
            label=label,
            color=color,
            dataframe=None,
            path=_input_name(path) if path is not None else None,
            skipped=True,
            skip_reason=reason,
        )
        sources.append(skipped_source)
        skipped.append(skipped_source)

    return ConservationLoadResult(
        sources=tuple(sources),
        skipped_sources=tuple(skipped),
    )


def _record_match_keys(record: SeqRecord) -> set[str]:
    keys: set[str] = set()

    def add(value: object) -> None:
        text = str(value or "").strip()
        if not text:
            return
        keys.add(text)
        first_token = text.split()[0]
        if first_token:
            keys.add(first_token)

    add(record.id)
    add(record.name)
    annotations = getattr(record, "annotations", {}) or {}
    accessions = annotations.get("accessions")
    if isinstance(accessions, Iterable) and not isinstance(accessions, (str, bytes)):
        for accession in accessions:
            add(accession)
    else:
        add(accessions)
    add(annotations.get("accession"))
    sequence_version = annotations.get("sequence_version")
    if sequence_version is not None and accessions:
        first_accession = next(iter(accessions)) if not isinstance(accessions, str) else accessions
        add(f"{first_accession}.{sequence_version}")
    return keys


def _reference_key_map(records: Sequence[SeqRecord]) -> dict[str, str]:
    mapping: dict[str, str] = {}
    for record in records:
        for key in _record_match_keys(record):
            mapping.setdefault(key, str(record.id))
    return mapping


def drawn_side_of_rows(
    query: pd.Series, subject: pd.Series, drawn_keys: Iterable[str]
) -> ConservationReferenceSide | Literal["both"] | None:
    """The column of comparison rows that names the drawn records, decided once per table.

    ``query`` and ``subject`` are the rows' record names; ``drawn_keys`` the names of the drawn records. The
    drawn side is the column in which drawn names appear: ``"both"`` when both columns name drawn records (the
    side cannot be told), ``None`` when no row names one. A similarity ring's table and a reference order's
    hits table read their drawn side by this one rule.
    """

    keys = set(drawn_keys)
    query_any = bool(query.astype(str).isin(keys).any())
    subject_any = bool(subject.astype(str).isin(keys).any())
    if query_any and subject_any:
        return "both"
    if query_any:
        return "query"
    return "subject" if subject_any else None


def resolve_conservation_reference_side(
    source: ConservationSource,
    displayed_records: Sequence[SeqRecord],
    reference: ConservationReferenceMode | str = "auto",
) -> ConservationReferenceSide | None:
    mode = normalize_conservation_reference(reference)
    if mode in {"query", "subject"}:
        return mode

    df = source.dataframe
    if df is None or df.empty:
        return None

    side = drawn_side_of_rows(df["query"], df["subject"], _reference_key_map(displayed_records))
    if side is None:
        raise ValidationError(
            f"Could not resolve conservation source {source.source_index} reference side. "
            "Set --conservation_reference to query or subject."
        )
    if side != "both":
        return side
    raise ValidationError(
        f"Conservation source {source.source_index} matches displayed records on both BLAST sides. "
        "Set --conservation_reference to query or subject."
    )


def _row_float(row: object, name: str) -> float:
    value = getattr(row, name)
    return float(value)


def _row_text(row: object, name: str) -> str:
    value = getattr(row, name)
    return str(value)


def _normalize_source_hits_for_record(
    source: ConservationSource,
    *,
    track_index: int,
    reference_side: ConservationReferenceSide | None,
    record: SeqRecord,
) -> DataFrame:
    df = source.dataframe
    if df is None or df.empty or reference_side is None:
        return empty_normalized_conservation_hits()

    record_len = len(record.seq)
    if record_len <= 0:
        return empty_normalized_conservation_hits()
    # Rows are in the search frame (PD-OI-073): the drawn record after its
    # crop, on its source strand, 1-based. A reverse complemented record draws
    # them through its coordinate map (OV-1683).
    coord_base, coord_step = _read_coord_map(record)
    # On the map's own axis, which a crop across the origin runs on past the source end (D-28).
    frame_start = _record_frame_base(record)

    start_column, end_column, id_column = (
        ("qstart", "qend", "query")
        if reference_side == "query"
        else ("sstart", "send", "subject")
    )
    record_keys = _record_match_keys(record)
    matched = df[df[id_column].astype(str).isin(record_keys)]
    rows: list[dict[str, object]] = []
    dropped = 0

    for row in matched.itertuples(index=False):
        try:
            raw_start = _row_float(row, start_column)
            raw_end = _row_float(row, end_column)
            if pd.isna(raw_start) or pd.isna(raw_end):
                dropped += 1
                continue
            start = min(raw_start, raw_end)
            end = max(raw_start, raw_end)
            # outfmt 6 positions are whole bases. A row outside the record is
            # reported (PD-OI-073); one that crosses its end is clipped.
            (local_start, local_end), _clipped = _source_interval_to_local(
                frame_start + int(start) - 1,
                frame_start + int(end) - 1,
                coord_base=coord_base,
                coord_step=coord_step,
                record_length=record_len,
            )
            if local_end <= local_start:
                dropped += 1
                continue
            draw_start = float(local_start)
            draw_end = float(local_end)
            orientation = "forward" if raw_start <= raw_end else "reverse"
            rows.append(
                {
                    "source_index": int(source.source_index),
                    "source_hit_index": int(getattr(row, "source_hit_index")),
                    "track_index": int(track_index),
                    "track_label": source.label,
                    "reference_side": reference_side,
                    "reference_match_key": _row_text(row, id_column),
                    "reference_record_id": str(record.id),
                    "query": _row_text(row, "query"),
                    "subject": _row_text(row, "subject"),
                    "qstart": int(_row_float(row, "qstart")),
                    "qend": int(_row_float(row, "qend")),
                    "sstart": int(_row_float(row, "sstart")),
                    "send": int(_row_float(row, "send")),
                    "start": int(start) if float(start).is_integer() else float(start),
                    "end": int(end) if float(end).is_integer() else float(end),
                    "draw_start": float(draw_start),
                    "draw_end": float(draw_end),
                    "identity": _row_float(row, "identity"),
                    "alignment_length": _row_float(row, "alignment_length"),
                    "mismatches": _row_float(row, "mismatches"),
                    "gap_opens": _row_float(row, "gap_opens"),
                    "evalue": _row_float(row, "evalue"),
                    "bitscore": _row_float(row, "bitscore"),
                    "orientation": orientation,
                    "full_reference": bool(
                        draw_start == 0.0 and draw_end == float(record_len)
                    ),
                }
            )
        except Exception:
            dropped += 1

    if dropped:
        logger.warning(
            "Dropped %s invalid conservation hit(s) for source %s and record %s.",
            dropped,
            source.source_index,
            record.id,
        )
    if not rows:
        return empty_normalized_conservation_hits()
    return DataFrame(rows, columns=NORMALIZED_CONSERVATION_COLUMNS)


def normalize_conservation_tracks_for_record(
    load_result: ConservationLoadResult,
    *,
    displayed_records: Sequence[SeqRecord],
    record: SeqRecord,
    conservation_reference: ConservationReferenceMode | str = "auto",
) -> tuple[ConservationTrack, ...]:
    """Create compact render tracks for one displayed circular record."""

    tracks: list[ConservationTrack] = []
    track_index = 0
    for source in load_result.sources:
        if source.skipped:
            continue
        track_index += 1
        reference_side = resolve_conservation_reference_side(
            source,
            displayed_records,
            conservation_reference,
        )
        hits = _normalize_source_hits_for_record(
            source,
            track_index=track_index,
            reference_side=reference_side,
            record=record,
        )
        tracks.append(
            ConservationTrack(
                source_index=int(source.source_index),
                track_index=track_index,
                track_label=source.label,
                track_color=source.color,
                reference_side=reference_side,
                hits=hits,
            )
        )
    return tuple(tracks)


__all__ = [
    "CONSERVATION_COLOR_SCHEMES",
    "ConservationInput",
    "ConservationLegendSource",
    "ConservationLoadResult",
    "ConservationSearchResult",
    "ConservationReferenceMode",
    "ConservationReferenceSide",
    "ConservationSource",
    "ConservationTable",
    "ConservationTrack",
    "DrawnConservationRing",
    "NORMALIZED_CONSERVATION_COLUMNS",
    "conservation_legend_sources",
    "default_conservation_label",
    "named_conservation_rings",
    "conservation_slot_ring",
    "conservation_slot_track",
    "conservation_track_gradient_colors",
    "drawn_side_of_rows",
    "empty_normalized_conservation_hits",
    "load_conservation_sources",
    "normalize_conservation_color",
    "normalize_conservation_reference",
    "normalize_conservation_tracks_for_record",
    "read_conservation_inputs",
    "resolve_conservation_reference_side",
    "resolve_drawn_conservation_rings",
]
