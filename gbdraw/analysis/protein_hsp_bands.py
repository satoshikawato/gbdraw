"""Bands of one LOSATP HSP over the CDS bases its aligned residues occupy.

The LOSATP Pairwise option ``match extent = hsp`` draws each HSP (local
alignment of two CDS proteins) over the coding bases of its aligned residues,
cut where either CDS crosses a location part boundary or a drawn window edge.
:func:`hsp_bands` is the one owner of that mapping; it reads no file and
returns bands in source-record coordinates.

Coordinates. A side's ``parts`` are its CDS location parts in source-record
coordinates, 0-based half-open ``(start, end, strand)``, in biological
(transcription) order: the order of ``CdsProtein.feature_hash_parts``. A
spliced offset counts the bases of the parts in that order from 0. Residue
``i`` (1-based) of a protein whose reading frame is ``frame`` (codon_start,
:func:`gbdraw.core.sequence._cds_reading_frame`) occupies the spliced offsets
``[(frame - 1) + 3 (i - 1), (frame - 1) + 3 i)``.

Alignment path. The HSP is a monotone path of (query offset, subject offset)
points. Each BTOP column moves 3 bases on each side that has a residue there
(a gap moves 0). An HSP that reaches residue 1 starts at offset 0 (the
codon_start bases); one that reaches the last residue ends at the spliced end
(the stop codon and any trailing partial codon). Such an added stretch of one
side runs linearly against the other side's added stretch (offsets rounded
down to whole bases), or against the other side's end point when that side
adds none.

Cuts. A part boundary or window edge of one side that lies inside the HSP cuts
the path where that side reaches it: inside a codon of the other side at the
same position, or at the gap's position when the other side has a gap there.
When several points of the path reach it (the other side's residues inserted
at that position), the cut is the point that also serves another cut, else
the last such point. Every piece between two cuts lies in one part on each
side; a piece with no base on one side (bases of one side that the alignment
pairs with no base of the other, cut off on both ends) is not drawn, and
neither is a piece outside a side's window.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Literal, NamedTuple, get_args

from gbdraw.exceptions import ValidationError

_BTOP_TOKEN = re.compile(r"(\d+)|([A-Za-z*-])([A-Za-z*-])")
_OUTPUT_DIAGNOSTIC = {"code": "LOSAT_RUNTIME", "reason": "OUTPUT"}

# The LOSATP Pairwise option ``match extent``: ``cds`` draws each kept protein pair over both whole CDSs from the
# pair's best HSP; ``hsp`` draws each kept HSP over the CDS bases of its aligned residues (:func:`hsp_bands`).
LosatpMatchExtent = Literal["cds", "hsp"]
LOSATP_MATCH_EXTENTS: tuple[LosatpMatchExtent, ...] = get_args(LosatpMatchExtent)


class CdsPart(NamedTuple):
    """One CDS location part: 0-based half-open source coordinates and its strand."""

    start: int
    end: int
    strand: Literal[1, -1]


@dataclass(frozen=True)
class HspCdsSide:
    """One protein of an HSP: its CDS parts in biological order, reading frame, and length.

    ``window`` is the part of the source record the drawing shows, as 0-based
    half-open ``(start, end)`` intervals (two for a window across a circular
    record's origin); ``None`` shows the whole record.
    """

    parts: tuple[CdsPart, ...]
    frame: int
    protein_length: int
    window: tuple[tuple[int, int], ...] | None = None

    def __post_init__(self) -> None:
        if not self.parts or self.frame not in (1, 2, 3) or self.protein_length < 1:
            raise ValueError(f"HSP side needs parts, a frame of 1..3 and a protein: {self!r}")
        if any(part.strand not in (1, -1) or part.start > part.end for part in self.parts):
            raise ValueError(f"HSP side parts need a strand of 1 or -1 and start <= end: {self.parts!r}")

    @property
    def spliced_length(self) -> int:
        """Bases of the CDS location, every part counted once."""

        return sum(part.end - part.start for part in self.parts)


@dataclass(frozen=True)
class HspAlignment:
    """One LOSAT blastp HSP: 1-based residue ranges and its BTOP string."""

    qstart: int
    qend: int
    sstart: int
    send: int
    btop: str


class AlignmentRun(NamedTuple):
    """Consecutive BTOP columns of one kind: residues on each side (0 on the side with gaps)."""

    query: int
    subject: int


class HspBand(NamedTuple):
    """A band: directed 1-based endpoints on each record; a minus-strand side runs high to low."""

    qstart: int
    qend: int
    sstart: int
    send: int


class CodonMismatch(NamedTuple):
    """A side whose location does not hold its protein codon for codon."""

    side: Literal["query", "subject"]
    codons: int
    protein_length: int


@dataclass(frozen=True)
class WholeCdsFallback:
    """Draw the HSP over both whole CDSs, as match extent cds does (one side or both mismatch)."""

    mismatches: tuple[CodonMismatch, ...]


class _Point(NamedTuple):
    query: int
    subject: int


def location_codon_count(side: HspCdsSide) -> int:
    """Whole codons of the side's location from its reading frame (a terminal stop included)."""

    return (side.spliced_length - (side.frame - 1)) // 3


def _codon_mismatch(side: HspCdsSide, name: Literal["query", "subject"]) -> CodonMismatch | None:
    codons = location_codon_count(side)
    if codons in (side.protein_length, side.protein_length + 1):
        return None
    return CodonMismatch(name, codons, side.protein_length)


def _invalid_output(message: str) -> ValidationError:
    return ValidationError(message, diagnostic=_OUTPUT_DIAGNOSTIC)


def parse_btop(btop: str) -> tuple[AlignmentRun, ...]:
    """Alignment columns of a BTOP string, adjacent columns of one kind merged.

    A number is a run of identical residues; a letter pair is the query residue
    and the subject residue of one column, ``-`` a gap. Raises
    ``ValidationError`` for anything else.
    """

    runs: list[AlignmentRun] = []
    position = 0
    for token in _BTOP_TOKEN.finditer(btop):
        if token.start() != position or token.group(0) == "--" or token.group(0).startswith("0"):
            break
        position = token.end()
        run = (
            AlignmentRun(int(token.group(1)), int(token.group(1)))
            if token.group(1)
            else AlignmentRun(int(token.group(2) != "-"), int(token.group(3) != "-"))
        )
        if runs and (runs[-1].query > 0, runs[-1].subject > 0) == (run.query > 0, run.subject > 0):
            run = AlignmentRun(runs[-1].query + run.query, runs[-1].subject + run.subject)
            runs.pop()
        runs.append(run)
    if not runs or position != len(btop):
        raise _invalid_output(f"LOSAT output has a malformed BTOP alignment string: {btop[:80]!r}.")
    return tuple(runs)


def _checked_runs(query: HspCdsSide, subject: HspCdsSide, hsp: HspAlignment) -> tuple[AlignmentRun, ...]:
    for name, start, end, length in (
        ("query", hsp.qstart, hsp.qend, query.protein_length),
        ("subject", hsp.sstart, hsp.send, subject.protein_length),
    ):
        if not 1 <= start <= end <= length:
            raise _invalid_output(
                f"LOSAT output places an HSP at {name} residues {start}..{end} of a {length}-residue protein."
            )
    runs = parse_btop(hsp.btop)
    counts = (sum(run.query for run in runs), sum(run.subject for run in runs))
    expected = (hsp.qend - hsp.qstart + 1, hsp.send - hsp.sstart + 1)
    if counts != expected:
        raise _invalid_output(
            f"LOSAT output has a BTOP of {counts[0]} query and {counts[1]} subject residues "
            f"for an HSP of {expected[0]} and {expected[1]}."
        )
    return runs


def _spliced_ends(side: HspCdsSide, first: int, last: int) -> tuple[int, int, int, int]:
    """Outer start, aligned start, aligned end, outer end of residues first..last, as spliced offsets."""

    offset = side.frame - 1
    aligned_start = offset + 3 * (first - 1)
    aligned_end = offset + 3 * last
    return (
        0 if first == 1 else aligned_start,
        aligned_start,
        aligned_end,
        side.spliced_length if last == side.protein_length else aligned_end,
    )


def _alignment_path(
    query: HspCdsSide,
    subject: HspCdsSide,
    hsp: HspAlignment,
    runs: tuple[AlignmentRun, ...],
) -> tuple[_Point, ...]:
    q_outer, q_start, q_end, q_outer_end = _spliced_ends(query, hsp.qstart, hsp.qend)
    s_outer, s_start, s_end, s_outer_end = _spliced_ends(subject, hsp.sstart, hsp.send)
    points = [_Point(q_outer, s_outer), _Point(q_start, s_start)]
    for run in runs:
        points.append(_Point(points[-1].query + 3 * run.query, points[-1].subject + 3 * run.subject))
    assert points[-1] == (q_end, s_end)
    points.append(_Point(q_outer_end, s_outer_end))
    return tuple(point for index, point in enumerate(points) if index == 0 or point != points[index - 1])


def _point_on(start: _Point, end: _Point, axis: int, value: int) -> _Point:
    """The point of segment start..end whose ``axis`` coordinate is ``value`` (the other rounded down)."""

    other = 1 - axis
    step = end[axis] - start[axis]
    coordinates = [0, 0]
    coordinates[axis] = value
    coordinates[other] = start[other] + (end[other] - start[other]) * (value - start[axis]) // step
    return _Point(coordinates[0], coordinates[1])


def _locus(path: tuple[_Point, ...], axis: int, value: int) -> tuple[_Point, _Point]:
    """The first and the last point of the path where ``axis`` reaches ``value`` (strictly inside the path)."""

    segments = list(zip(path, path[1:]))
    first = next(_point_on(a, b, axis, value) for a, b in segments if b[axis] >= value)
    last = next(_point_on(a, b, axis, value) for a, b in reversed(segments) if a[axis] <= value)
    return first, last


def _merged_window(window: tuple[tuple[int, int], ...]) -> list[tuple[int, int]]:
    """Window intervals with overlapping or touching ones joined, so that only a real edge cuts."""

    merged: list[tuple[int, int]] = []
    for start, end in sorted(window):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def _side_boundaries(side: HspCdsSide, low: int, high: int) -> tuple[list[int], list[tuple[int, int]]]:
    """Part starts and window edges strictly inside low..high, and the shown spliced intervals."""

    window = None if side.window is None else _merged_window(side.window)
    shown: list[tuple[int, int]] = []
    cuts: set[int] = set()
    offset = 0
    for part in side.parts:
        cuts.add(offset)
        for window_start, window_end in ((part.start, part.end),) if window is None else window:
            start, end = max(part.start, window_start), min(part.end, window_end)
            if start >= end:
                continue
            if part.strand == 1:
                interval = (offset + start - part.start, offset + end - part.start)
            else:
                interval = (offset + part.end - end, offset + part.end - start)
            shown.append(interval)
            cuts.update(interval)
        offset += part.end - part.start
    return sorted(cut for cut in cuts if low < cut < high), shown


def _cut_points(path: tuple[_Point, ...], query_cuts: list[int], subject_cuts: list[int]) -> list[_Point]:
    """One point per locus, fewest points: greedy by the loci's last points along the path."""

    loci = [_locus(path, 0, value) for value in query_cuts] + [_locus(path, 1, value) for value in subject_cuts]
    chosen: list[_Point] = []
    for first, last in sorted(loci, key=lambda locus: sum(locus[1])):
        if not chosen or sum(chosen[-1]) < sum(first):
            chosen.append(last)
    return chosen


def _genomic_endpoints(side: HspCdsSide, start: int, end: int) -> tuple[int, int]:
    """Directed 1-based endpoints of spliced offsets start..end, which lie in one part."""

    offset = 0
    for part in side.parts:
        length = part.end - part.start
        if offset <= start and end <= offset + length:
            if part.strand == 1:
                return part.start + start - offset + 1, part.start + end - offset
            return part.end - (start - offset), part.end - (end - offset) + 1
        offset += length
    raise AssertionError(f"spliced offsets {start}..{end} cross a part boundary")


def _shown(shown: list[tuple[int, int]], start: int, end: int) -> bool:
    return any(low < end and start < high for low, high in shown)


def hsp_bands(
    query: HspCdsSide,
    subject: HspCdsSide,
    hsp: HspAlignment,
) -> tuple[HspBand, ...] | WholeCdsFallback:
    """The bands of one HSP, in alignment order, or the whole-CDS fallback.

    Raises ``ValidationError`` when the HSP's residue ranges do not fit its
    proteins or its BTOP disagrees with them. A side whose location codon count
    is neither its protein length nor one more (:func:`location_codon_count`)
    gives :class:`WholeCdsFallback`.
    """

    runs = _checked_runs(query, subject, hsp)
    mismatches = tuple(
        mismatch
        for mismatch in (_codon_mismatch(query, "query"), _codon_mismatch(subject, "subject"))
        if mismatch is not None
    )
    if mismatches:
        return WholeCdsFallback(mismatches)
    path = _alignment_path(query, subject, hsp, runs)
    query_cuts, query_shown = _side_boundaries(query, path[0].query, path[-1].query)
    subject_cuts, subject_shown = _side_boundaries(subject, path[0].subject, path[-1].subject)
    points = [path[0], *_cut_points(path, query_cuts, subject_cuts), path[-1]]
    bands: list[HspBand] = []
    for start, end in zip(points, points[1:]):
        if start.query == end.query or start.subject == end.subject:
            continue
        if not (_shown(query_shown, start.query, end.query) and _shown(subject_shown, start.subject, end.subject)):
            continue
        bands.append(HspBand(
            *_genomic_endpoints(query, start.query, end.query),
            *_genomic_endpoints(subject, start.subject, end.subject),
        ))
    return tuple(bands)
