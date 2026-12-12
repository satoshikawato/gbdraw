"""Pure source/local/display coordinates, independent of diagram geometry.

Bases are 1-based integers; intervals and samples use 0-based source boundaries.
``length`` always describes the complete source. The existing affine map is
source_base + source_step * local_base_index. Unset local projection returns its
input directly; source projection supplies provenance when fragments are needed.

A wrapped transform draws one record over rows: row r holds the display offsets
[r * wrap_length, (r + 1) * wrap_length). The display offset already holds the
rotation, the strand step, and the source base, so a row is not a source interval.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from math import ceil, isfinite
from typing import Literal, Mapping, Sequence, TypeVar, cast

from gbdraw.exceptions import ValidationError


_Coordinate = TypeVar("_Coordinate", int, float)


def wrapped_row_count(drawn_length: int, row_length: int) -> int:
    """The rows ``drawn_length`` bases take at ``row_length`` bases per row: the one count of rows."""

    return ceil(drawn_length / row_length)


_DISPLAY_START_DIAGNOSTIC = {
    "code": "INPUT_INVALID",
    "field": "start",
    "reason": "DISPLAY_START_BOUNDS",
}


def _integer(
    value: int,
    name: str,
    lower: int,
    upper: int,
    diagnostic: Mapping[str, object] | None = None,
) -> None:
    if (
        isinstance(value, bool)
        or not isinstance(value, int)
        or not lower <= value <= upper
    ):
        raise ValidationError(
            f"{name} must be an integer in {lower}..{upper}.", diagnostic=diagnostic
        )


def _step(value: int) -> None:
    if isinstance(value, bool) or not isinstance(value, int) or value not in (-1, 1):
        raise ValidationError("Orientation step must be +1 or -1.")


def strand_ordered(first: bool, second: bool, strand: int | None) -> tuple[bool, bool]:
    """Swap a pair of end flags between biological (5', 3') and ascending (low, high) order.

    On the minus strand the 5' end is the high one; any other strand reads low to high.
    The map is its own inverse, so it converts in both directions.
    """
    return (second, first) if strand == -1 else (first, second)


def end_over_origin(start: int, end: int, length: int) -> int:
    """The end of one run from ``start`` to ``end`` on a circle of ``length``: ``end``, before ``start`` for a run over
    the origin, or ``start`` plus ``length`` when the run closes the circle (its ends meet, OV-3866), so that it reads
    as the whole circle instead of nothing (``span_over_origin``)."""
    return end if (end - start) % length else start + length


def span_over_origin(start: _Coordinate, end: _Coordinate, length: int) -> _Coordinate:
    """How far a run from ``start`` to ``end`` on a circle of ``length`` reaches: ``end - start``, plus ``length`` for a
    run over the origin (it ends before it starts). A run round the whole circle ends ``length`` after it starts
    (``end_over_origin``) and reaches ``length``."""
    return end - start if end >= start else end - start + length


@dataclass(frozen=True)
class SourceInterval:
    """Ascending half-open boundaries, with a direction of biological traversal.

    Parts must be supplied in biological order; part_index is the original part
    identity (or the input ordinal when omitted). Terminal flags denote real
    biological ends, not every exon boundary. Partial flags mark a biological end
    that the source location writes as partial (``<``/``>``): the feature
    continues past it, so it is not a terminal either. Empty spans cover no bases.
    """

    start: int
    end: int
    strand: Literal[-1, 1] = 1
    part_index: int | None = None
    biological_start: bool = True
    biological_end: bool = True
    partial_start: bool = False
    partial_end: bool = False

    def __post_init__(self) -> None:
        if isinstance(self.end, bool) or not isinstance(self.end, int) or self.end < 0:
            raise ValidationError("Interval end must be a non-negative integer.")
        _integer(self.start, "Interval start", 0, self.end)
        _step(self.strand)
        if self.part_index is not None:
            if (
                isinstance(self.part_index, bool)
                or not isinstance(self.part_index, int)
                or self.part_index < 0
            ):
                raise ValidationError(
                    "Part index must be a non-negative integer or None."
                )
        if not isinstance(self.biological_start, bool) or not isinstance(
            self.biological_end, bool
        ):
            raise ValidationError("Biological terminal flags must be booleans.")
        if not isinstance(self.partial_start, bool) or not isinstance(
            self.partial_end, bool
        ):
            raise ValidationError(
                "Partial end flags must be booleans.",
                diagnostic={"code": "INPUT_INVALID"},
            )


@dataclass(frozen=True)
class DisplayFragment:
    """One continuous span; all coordinate pairs are ascending half-open bounds.

    orientation is biological strand * display step. biological_start/end refer
    to the biological traversal; artificial_start/end refer to the geometric
    display_start/end. An artificial seam can never create a biological end.
    open_start/open_end also refer to display_start/end: the drawing continues
    past that edge, at an artificial seam or at a partial end of the source
    location, so a glyph draws no arrowhead, cap, or edge stroke there.
    On a wrapped record display_start/end are local to ``row`` and a row boundary
    is one more artificial, open seam; only the true outer ends stay biological.
    """

    source_start: int
    source_end: int
    local_start: int
    local_end: int
    display_start: int
    display_end: int
    orientation: Literal[-1, 1]
    biological_start: bool
    biological_end: bool
    artificial_start: bool
    artificial_end: bool
    part_index: int
    open_start: bool
    open_end: bool
    row: int = 0


@dataclass(frozen=True)
class SeriesPoint:
    """A boundary-domain sample position and value (never a 1-based base)."""

    position: float
    value: float

    def __post_init__(self) -> None:
        for value in (self.position, self.value):
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, float))
                or not isfinite(value)
            ):
                raise ValidationError(
                    "Series positions and values must be finite numbers."
                )


@dataclass(frozen=True)
class DisplaySeries:
    """A continuous segment in display order, opened at the display seam.

    source_indices identify original samples; None denotes interpolation.
    seam_sampled is None on the unset affine path, otherwise it distinguishes
    a duplicated existing sample from an interpolated seam endpoint. On a wrapped
    record positions are local to ``row``; a row boundary opens the segment the same
    way, and seam_sampled still describes the display cut.
    """

    points: tuple[SeriesPoint, ...]
    source_indices: tuple[int | None, ...]
    seam_sampled: bool | None
    row: int = 0


def _line_value(left: tuple[float, float], right: tuple[float, float], position: float) -> float:
    """The value at ``position`` on the line between two (position, value) samples."""
    fraction = (position - left[0]) / (right[0] - left[0])
    return left[1] + fraction * (right[1] - left[1])


@dataclass(frozen=True)
class CirclePlace:
    """Where one record is drawn on a circle it shares with other records: its display axis starts ``offset``
    display bases into the circle, whose display length is ``length`` (records and the gaps between them).
    ``scale_length`` is the record length the circle's scale is spaced and numbered for (its longest record), so
    every record is numbered from its own start at one interval. ``position`` is the record's place in drawing
    order; the first record (position 0, at 12 o'clock) draws the circle's scalar axes. ``record_spans`` holds the
    ``(offset, drawn length)`` of every record drawn on the circle, in drawing order, which the one range label of
    those axes reads to find a record that holds it."""

    offset: int
    length: int
    scale_length: int
    position: int = 0
    record_spans: tuple[tuple[int, int], ...] = ()

    @property
    def draws_scalar_axes(self) -> bool:
        """Whether this record draws the scalar axes of the circle (once, on its first record)."""

        return self.position == 0

    def __post_init__(self) -> None:
        _integer(self.length, "Circle length", 1, self.length)
        _integer(self.offset, "Circle offset", 0, self.length - 1)
        _integer(self.scale_length, "Circle scale length", 1, self.length)


@dataclass(frozen=True)
class RecordDisplayTransform:
    length: int
    source_base: int
    source_step: Literal[-1, 1]
    start_coordinate: int | None
    is_circular: bool
    # Set at the draw boundary (``with_wrap``), never by the planner.
    wrap_length: int | None = None
    # The bases on the display axis when a crop shows fewer than ``length``.
    display_length: int | None = None
    # A crop of a circular record across its origin (D-28): its axis runs from
    # ``source_base`` round the origin, so the source maps onto it modulo ``length``.
    # A crop takes no display start (``resolve_record_display``), so the two never meet.
    crosses_origin: bool = False
    # Set at the draw boundary (``with_circle``) when the record is one of several drawn on one circle.
    circle: CirclePlace | None = None
    _anchor_boundary: int = field(init=False, repr=False)

    def __post_init__(self) -> None:
        if (
            isinstance(self.length, bool)
            or not isinstance(self.length, int)
            or self.length <= 0
        ):
            raise ValidationError("Complete source length must be a positive integer.")
        _step(self.source_step)
        _integer(self.source_base, "Source base", 1, self.length)
        if not isinstance(self.is_circular, bool):
            raise ValidationError("Effective circular topology must be a boolean.")
        anchor = self.source_base
        if self.start_coordinate is not None:
            _integer(
                self.start_coordinate,
                "Display start",
                1,
                self.length,
                _DISPLAY_START_DIAGNOSTIC,
            )
            if not self.is_circular:
                raise ValidationError(
                    "An explicit display start requires a circular record."
                )
            anchor = self.start_coordinate
        object.__setattr__(self, "_anchor_boundary", anchor - (self.source_step == 1))
        if self.wrap_length is not None:
            # Any positive integer draws; the config leaf owns the upper limit of an accepted value.
            _integer(self.wrap_length, "Wrap length", 1, self.wrap_length)
        if self.display_length is not None:
            _integer(self.display_length, "Display length", 1, self.length)
        if self.circle is not None and self.circle.offset + self.drawn_length > self.circle.length:
            raise ValidationError(
                "A record placed on a circle must end on it.",
                diagnostic={"code": "INPUT_INVALID", "reason": "RECORD_BOUNDS"},
            )

    @property
    def _source_extent(self) -> int:
        """The last source boundary: a crop across the origin reads the source on past its end, one turn on."""
        return self.length * (2 if self.crosses_origin else 1)

    @property
    def _rotation(self) -> int | None:
        """The source base at display index 0 when the axis runs round the circle, else ``None`` (affine axis)."""
        if self.start_coordinate is not None:
            return self.start_coordinate
        return self.source_base if self.crosses_origin else None

    def with_wrap(self, wrap_length: int, display_length: int) -> RecordDisplayTransform:
        """This record drawn over rows of ``wrap_length`` bp along its ``display_length`` bases."""
        return replace(self, wrap_length=wrap_length, display_length=display_length)

    def with_circle(self, place: CirclePlace, drawn_length: int) -> RecordDisplayTransform:
        """This record drawn at ``place`` on a circle it shares with other records, over its ``drawn_length``
        bases (a crop draws fewer than its complete source ``length``)."""
        return replace(self, circle=place, display_length=drawn_length)

    @property
    def _circle_offset(self) -> int:
        return 0 if self.circle is None else self.circle.offset

    @property
    def projects(self) -> bool:
        """Whether geometry goes through display fragments, not the unset local path."""
        return self.start_coordinate is not None or self.wrap_length is not None or self.circle is not None

    @property
    def meets_at_origin(self) -> bool:
        """Whether the drawing puts the record's last base next to its first: a record that closes its own circle,
        or one on a circle shared with other records when a display start puts its origin inside its arc (else
        its arc ends there, next to the gaps to the other records)."""
        return self.circle is None or self._anchor_boundary % self.length != 0

    @property
    def drawn_length(self) -> int:
        """The bases on the display axis, over every row."""
        return self.length if self.display_length is None else self.display_length

    @property
    def axis_length(self) -> int:
        """The width of one drawn row in bp: the whole display axis when not wrapped."""
        drawn = self.drawn_length
        return drawn if self.wrap_length is None else min(drawn, self.wrap_length)

    @property
    def row_count(self) -> int:
        return wrapped_row_count(self.drawn_length, self.axis_length)

    def row_length(self, row: int) -> int:
        """The bases on one row: the axis length, or the remainder on the last row."""
        return min(self.axis_length, self.drawn_length - row * self.axis_length)

    def display_index_row(self, index: int) -> tuple[int, int]:
        """The row of a whole-axis display base index, and its index in that row."""
        return (0, index) if self.wrap_length is None else divmod(index, self.wrap_length)

    def source_base_to_display_index(self, base: int) -> int:
        _integer(base, "Source base", 1, self.length)
        rotation = self._rotation
        if rotation is None:
            return self._circle_offset + self.source_step * (base - self.source_base)
        return self._circle_offset + self.source_step * (base - rotation) % self.length

    def source_boundary_to_display_offset(self, boundary: int) -> int:
        _integer(boundary, "Source boundary", 0, self._source_extent)
        return self._boundary_offset(boundary)

    def source_position_to_display_offset(self, position: float) -> float:
        """Project a finite source-boundary position into display coordinates."""
        if (
            isinstance(position, bool)
            or not isinstance(position, (int, float))
            or not isfinite(float(position))
            or not 0.0 <= float(position) <= float(self.length)
        ):
            raise ValidationError(
                "Source position must be finite and inside [0, source length]."
            )
        return float(self._boundary_offset(float(position)))

    def _boundary_offset(self, boundary: _Coordinate) -> _Coordinate:
        offset = self.source_step * (boundary - self._anchor_boundary)
        return self._circle_offset + (offset if self._rotation is None else offset % self.length)

    def display_index_to_source_base(self, index: int) -> int:
        _integer(index, "Display base index", self._circle_offset, self._circle_offset + self.length - 1)
        index -= self._circle_offset
        rotation = self._rotation
        if rotation is None:
            base = self.source_base + self.source_step * index
            _integer(base, "Source base", 1, self.length)
            return base
        return (rotation - 1 + self.source_step * index) % self.length + 1

    def _local_boundary_to_source(self, boundary: _Coordinate) -> _Coordinate:
        # Across the origin the axis reads the source on past its end, one turn on: 0..2 * length.
        lift = self.length if self.crosses_origin and self.source_step == -1 else 0
        return self.source_base - (self.source_step == 1) + lift + self.source_step * boundary

    def local_boundary_to_display_offset(self, boundary: int) -> int:
        _integer(boundary, "Local boundary", 0, self.length)
        if self.start_coordinate is None:
            return self._circle_offset + boundary
        return self.source_boundary_to_display_offset(
            self._local_boundary_to_source(boundary)
        )

    def _validate_interval(self, interval: SourceInterval) -> None:
        if not isinstance(interval, SourceInterval):
            raise ValidationError("Expected a SourceInterval.")
        _integer(interval.end, "Source interval end", 0, self._source_extent)

    def project_interval(self, interval: SourceInterval) -> tuple[DisplayFragment, ...]:
        """Project source coverage, preserving biological traversal order. A zero-length interval (a between
        position, 500^501) is one 0 bp fragment at its boundary, as the record's own axis draws it."""
        self._validate_interval(interval)
        lo, hi = interval.start, interval.end
        cuts = [lo, hi]
        if self._rotation is not None and lo < self._anchor_boundary < hi:
            cuts.insert(1, self._anchor_boundary)
        spans = list(zip(cuts, cuts[1:]))
        if interval.strand == -1:
            spans.reverse()
        local_anchor = self.source_base - (self.source_step == 1)
        # Biological ends lie at the low source boundary on +1 and the high one on -1.
        partial_lo, partial_hi = strand_ordered(
            interval.partial_start, interval.partial_end, interval.strand
        )
        fragments = []
        for index, (start, end) in enumerate(spans):
            leading = start if self.source_step == 1 else end
            display_start = self.source_boundary_to_display_offset(leading)
            # Without a display start the record's own axis is its display axis (also round the origin).
            local_display = display_start - self._circle_offset
            local_start, local_end = (local_display, local_display + end - start) if self.start_coordinate is None else sorted(
                (
                    self.source_step * (start - local_anchor),
                    self.source_step * (end - local_anchor),
                )
            )
            artificial_low, artificial_high = start != lo, end != hi
            open_low = artificial_low or partial_lo
            open_high = artificial_high or partial_hi
            fragments.append(
                DisplayFragment(
                    start,
                    end,
                    local_start,
                    local_end,
                    display_start,
                    display_start + end - start,
                    # Product of two +/-1 steps is +/-1.
                    cast(Literal[-1, 1], interval.strand * self.source_step),
                    interval.biological_start and index == 0,
                    interval.biological_end and index == len(spans) - 1,
                    artificial_low if self.source_step == 1 else artificial_high,
                    artificial_high if self.source_step == 1 else artificial_low,
                    interval.part_index if interval.part_index is not None else 0,
                    open_low if self.source_step == 1 else open_high,
                    open_high if self.source_step == 1 else open_low,
                )
            )
        return self._split_rows(fragments)

    def _split_rows(self, fragments: Sequence[DisplayFragment]) -> tuple[DisplayFragment, ...]:
        """Cut whole-axis fragments at the row boundaries, keeping their traversal order. A 0 bp fragment stays one
        point: on a row boundary, at the end of the row before it (at the start of the first row)."""
        width = self.wrap_length
        if width is None:
            return tuple(fragments)
        result: list[DisplayFragment] = []
        for fragment in fragments:
            last = max((fragment.display_end - 1) // width, 0)
            pieces = [
                self._row_piece(fragment, row, width)
                for row in range(min(fragment.display_start // width, last), last + 1)
            ]
            # Biological traversal runs down the rows on a fragment reading against the display.
            result.extend(pieces if fragment.orientation == 1 else reversed(pieces))
        return tuple(result)

    def _row_piece(self, fragment: DisplayFragment, row: int, width: int) -> DisplayFragment:
        """The part of a whole-axis fragment on one row: only its own outer edges keep their flags."""
        origin = row * width
        start = max(fragment.display_start, origin)
        end = min(fragment.display_end, origin + width)
        at_low, at_high = start == fragment.display_start, end == fragment.display_end
        offset, size = start - fragment.display_start, end - start
        source_start = (
            fragment.source_start + offset if self.source_step == 1 else fragment.source_end - offset - size
        )
        at_biological_start, at_biological_end = (
            (at_low, at_high) if fragment.orientation == 1 else (at_high, at_low)
        )
        return DisplayFragment(
            source_start,
            source_start + size,
            fragment.local_start + offset,
            fragment.local_start + offset + size,
            start - origin,
            end - origin,
            fragment.orientation,
            fragment.biological_start and at_biological_start,
            fragment.biological_end and at_biological_end,
            fragment.artificial_start if at_low else True,
            fragment.artificial_end if at_high else True,
            fragment.part_index,
            fragment.open_start if at_low else True,
            fragment.open_end if at_high else True,
            row,
        )

    def project_parts(
        self, parts: Sequence[SourceInterval]
    ) -> tuple[DisplayFragment, ...]:
        """Preserve input part identities/order; only outer parts have terminals or partial ends. Every part is
        projected, a zero-length one too (``project_interval``): the outer parts are the first and the last, as in
        the record's own axis (``get_exon_and_intron_coordinates``)."""
        for part in parts:
            self._validate_interval(part)
        last = len(parts) - 1
        return tuple(
            fragment
            for i, part in enumerate(parts)
            for fragment in self.project_interval(
                replace(
                    part,
                    part_index=part.part_index if part.part_index is not None else i,
                    biological_start=part.biological_start and i == 0,
                    biological_end=part.biological_end and i == last,
                    partial_start=part.partial_start and i == 0,
                    partial_end=part.partial_end and i == last,
                )
            )
        )

    def project_local_parts(
        self,
        parts: Sequence[SourceInterval],
    ) -> Sequence[SourceInterval] | tuple[DisplayFragment, ...]:
        """Pass through existing validated local geometry when nothing projects it."""
        if not self.projects:
            return parts
        source_parts = []
        for part in parts:
            start, end = sorted(
                (
                    self._local_boundary_to_source(part.start),
                    self._local_boundary_to_source(part.end),
                )
            )
            source_parts.append(
                replace(
                    part,
                    start=start,
                    end=end,
                    # Product of two +/-1 steps is +/-1.
                    strand=cast(Literal[-1, 1], part.strand * self.source_step),
                )
            )
        return self.project_parts(source_parts)

    def project_series(
        self, points: Sequence[SeriesPoint]
    ) -> tuple[DisplaySeries, ...]:
        """Project one periodic track sampled at increasing boundaries in [0,L).

        Explicit projection opens the periodic polyline at the display cut. Both
        edge values match: use the cut sample if present, otherwise interpolate
        linearly between its neighbors, including the source-origin gap. No
        path joins display L back to 0. Unset projection neither closes the track
        nor adds samples. This primitive accepts one continuous periodic track;
        it does not infer missing-data gaps.
        """
        previous: float = -1
        for point in points:
            if (
                not isinstance(point, SeriesPoint)
                or not 0 <= point.position < self.length
            ):
                raise ValidationError(
                    "Source series samples must be in [0, source length)."
                )
            if point.position <= previous:
                raise ValidationError(
                    "Source series samples must be strictly increasing."
                )
            previous = point.position
        if not points:
            return ()
        if not self.projects and self.source_base == 1 and self.source_step == 1:
            return (DisplaySeries(tuple(points), tuple(range(len(points))), None),)
        mapped: list[tuple[float, float, int | None]] = sorted(
            (self._boundary_offset(point.position), point.value, i)
            for i, point in enumerate(points)
        )
        seam_sampled = None
        if self.start_coordinate is not None:
            seam = self._circle_offset
            seam_sampled = mapped[0][0] == seam
            if seam_sampled:
                seam_value, seam_index = mapped[0][1:]
            else:
                left, right = mapped[-1], mapped[0]
                seam_value = _line_value((left[0] - self.length, left[1]), right[:2], seam)
                seam_index = None
                mapped.insert(0, (seam, seam_value, seam_index))
            mapped.append((seam + self.length, seam_value, seam_index))
        return self._split_series_rows(
            DisplaySeries(
                tuple(SeriesPoint(position, value) for position, value, _ in mapped),
                tuple(index for _, _, index in mapped),
                seam_sampled,
            )
        )

    def _split_series_rows(self, series: DisplaySeries) -> tuple[DisplaySeries, ...]:
        """One segment per row that has samples, opened at each row boundary on one shared edge.

        The edge is the sample on the boundary when there is one, otherwise the line between
        its neighbours, as at the display cut. A last sample on a boundary closes its row.
        """
        width = self.wrap_length
        if width is None or not series.points:
            return (series,)
        rows: list[DisplaySeries] = []
        row = int(series.points[0].position // width)
        points: list[SeriesPoint] = []
        indices: list[int | None] = []

        def close(value: float, index: int | None) -> None:
            nonlocal row, points, indices
            points.append(SeriesPoint(width, value))
            indices.append(index)
            rows.append(DisplaySeries(tuple(points), tuple(indices), series.seam_sampled, row))
            row += 1
            points, indices = [SeriesPoint(0, value)], [index]

        last = series.points[-1].position
        previous: tuple[float, float] | None = None
        for point, index in zip(series.points, series.source_indices, strict=True):
            sample = (point.position, point.value)
            while previous is not None and point.position > (row + 1) * width:
                boundary = (row + 1) * width
                close(_line_value(previous, sample, boundary), None)
            if point.position == (row + 1) * width and point.position < last:
                close(point.value, index)
            else:
                points.append(SeriesPoint(point.position - row * width, point.value))
                indices.append(index)
            previous = sample
        rows.append(DisplaySeries(tuple(points), tuple(indices), series.seam_sampled, row))
        return tuple(rows)

    def project_local_series(
        self,
        points: Sequence[SeriesPoint],
    ) -> Sequence[SeriesPoint] | tuple[DisplaySeries, ...]:
        """Keep unset local samples unchanged; otherwise adapt boundaries once."""
        if not self.projects:
            return points
        if self.start_coordinate is None:
            # A local position already is the display offset of an affine axis (on a circle, after the
            # record's offset on it).
            order = sorted(range(len(points)), key=lambda i: points[i].position)
            shift = self._circle_offset
            segments = self._split_series_rows(
                DisplaySeries(
                    tuple(replace(points[i], position=points[i].position + shift) if shift else points[i] for i in order),
                    tuple(range(len(order))),
                    None,
                )
            )
        else:
            source_points = []
            for point in points:
                if not 0 <= point.position < self.length:
                    raise ValidationError(
                        "Local series samples must be in [0, source length)."
                    )
                position = self._local_boundary_to_source(point.position) % self.length
                source_points.append(SeriesPoint(position, point.value))
            order = sorted(
                range(len(source_points)), key=lambda i: source_points[i].position
            )
            segments = self.project_series(tuple(source_points[i] for i in order))
        return tuple(
            replace(
                segment,
                source_indices=tuple(
                    order[i] if i is not None else None for i in segment.source_indices
                ),
            )
            for segment in segments
        )

    def alignment_cut_breakpoints(self, span: SourceInterval) -> tuple[float, ...]:
        """Interior cuts in directed endpoint-linear t, never exact gapped bases."""
        self._validate_interval(span)
        if (
            self.start_coordinate is None
            or not span.start < self._anchor_boundary < span.end
        ):
            return ()
        distance = (
            self._anchor_boundary - span.start
            if span.strand == 1
            else span.end - self._anchor_boundary
        )
        return (distance / (span.end - span.start),)


def alignment_cut_breakpoints(
    *spans: tuple[RecordDisplayTransform, SourceInterval],
) -> tuple[float, ...]:
    """Union query/subject interior cuts on the same endpoint-linear parameter."""
    return tuple(
        sorted(
            {
                cut
                for transform, span in spans
                for cut in transform.alignment_cut_breakpoints(span)
            }
        )
    )
