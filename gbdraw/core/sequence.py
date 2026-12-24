#!/usr/bin/env python
# coding: utf-8

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any, List, NamedTuple, Union

from Bio.Data.CodonTable import unambiguous_dna_by_id
from Bio.Seq import Seq
from Bio.SeqFeature import ExactPosition, Location
from Bio.SeqRecord import SeqRecord

from .numeric import parse_ascii_integer
from ..features.ids import feature_instances
from ..features.overrides import feature_override_lookup
from ..features.visibility import should_render_feature
from .record_metadata import _source_feature_anchor_profile


def create_dict_for_sequence_lengths(records: Sequence[SeqRecord]) -> dict[str, int]:
    return {record.id: len(record.seq) for record in records}


def check_feature_presence(
    records: Union[List[SeqRecord], SeqRecord],
    features_list: List[str],
    feature_visibility_rules=None,
    specific_color_rules=None,
    record_features=(),
) -> list[str]:
    if isinstance(records, SeqRecord):
        records = [records]

    features_present: list[str] = []
    seen_feature_types: set[str] = set()

    for index, record in enumerate(records):
        override_of = feature_override_lookup(
            record, record_features[index].overrides if record_features else None
        )
        instance_of = feature_instances(record)
        for feature in record.features:
            if not should_render_feature(
                feature,
                features_list,
                feature_visibility_rules=feature_visibility_rules,
                record_id=record.id,
                specific_color_rules=specific_color_rules,
                feature_override=override_of(feature),
                instance=instance_of(feature),
            ):
                continue
            if feature.type in seen_feature_types:
                continue
            seen_feature_types.add(feature.type)
            features_present.append(feature.type)
    return features_present


def get_coordinates_of_longest_segment(feature_object):
    coords = feature_object.coordinates
    if not coords:
        return None, -1

    longest_segment_info = None
    max_length = -1

    for coord in coords:
        try:
            start, end = int(coord[2]), int(coord[3])
            length = abs(end - start)
            if length > max_length:
                max_length = length
                longest_segment_info = coord
        except (IndexError, TypeError, ValueError):
            continue

    return longest_segment_info, max_length


def _first_qualifier(qualifiers: Mapping[str, object], key: str) -> str | None:
    values = qualifiers.get(key)
    if isinstance(values, (list, tuple)):
        values = values[0] if values else None
    text = "" if values is None else str(values).strip()
    return text or None


CDS_FRAME_QUALIFIERS = ("codon_start", "phase")
"""The qualifiers ``_cds_reading_frame`` reads a CDS's reading frame from."""


class FivePrimeCut(NamedTuple):
    """How a crop cuts a feature's location (``gbdraw.crop_genbank.five_prime_cut``), which moves the reading frame
    of a CDS (``cds_qualifiers_after_five_prime_cut``)."""

    location: Location
    """The location cut: the feature's, read over the record's origin where a part runs past its end."""
    bases_cut: int
    """The bases the crop removes from the 5' end: the parts before the first part it keeps, then the bases of that
    part outside the window on its 5' side, the high end on the minus strand."""
    kept_parts: tuple[int, ...]
    """The indexes of the parts of ``location`` the crop keeps, in biological order."""

    @property
    def part_count(self) -> int:
        return len(self.location.parts)


def cds_qualifiers_after_five_prime_cut(qualifiers: Mapping[str, object], cut: FivePrimeCut) -> Mapping[str, object]:
    """The qualifiers of a CDS cut by ``cut``, with the reading frame moved by the bases it cut at the 5' end
    (OV-4295).

    The frame is written where ``_cds_reading_frame`` reads it: /codon_start, or for a GFF3 CDS without one the phase
    of each kept part, the first moved, then the phases the list holds past the location's parts, which belong to no
    part, as they are. Qualifiers whose frame does not move keep its text, and those whose frame does not parse are
    returned as they are: the reader reports that value where it reads it.
    """

    try:
        frame = _cds_reading_frame(qualifiers)
    except ValueError:
        return qualifiers
    moved = (frame - 1 - cut.bases_cut) % 3 + 1
    if "codon_start" not in qualifiers and isinstance(phases := qualifiers.get("phase"), list):
        written = [*(phases[:1] if moved == frame else [str(moved - 1)]),
                   *(phases[index] for index in cut.kept_parts[1:] if index < len(phases)), *phases[cut.part_count:]]
        return qualifiers if written == phases else {**qualifiers, "phase": written}
    return qualifiers if moved == frame else {**qualifiers, "codon_start": [str(moved)]}


def cds_frame_qualifiers_before_five_prime_cut(
    source: Mapping[str, object], edited: Mapping[str, object], cut: FivePrimeCut,
) -> dict[str, object]:
    """The frame qualifiers (``CDS_FRAME_QUALIFIERS``) to write on ``source``, a CDS, so that
    ``cds_qualifiers_after_five_prime_cut`` through ``cut`` gives the frame of ``edited``, an edit of its cut: the
    inverse of that function (an edit made on a crop, saved on the record the crop was cut from).

    The source's own frame qualifiers when the cut already gives the edited ones. An edited frame that does not parse
    is written as it is, which the cut leaves as it is. A GFF3 phase list is written entry by entry where the cut reads
    it: each later phase at the source part the cut keeps there, a phase for no part the crop keeps past the source's
    parts; a source part the cut never reads keeps its own phase, or is phase 0 (the phase the reader reads for none)
    where the list held none. A frame the cut moves is written as the cut writes it: its number, so a deleted
    /codon_start (frame 1) replays as /codon_start=1.
    """

    def frame_of(qualifiers: Mapping[str, object]) -> dict[str, object]:
        return {key: qualifiers[key] for key in CDS_FRAME_QUALIFIERS if key in qualifiers}

    wanted = frame_of(edited)
    if wanted == frame_of(cds_qualifiers_after_five_prime_cut(source, cut)):
        return frame_of(source)
    try:
        frame = (_cds_reading_frame(edited) - 1 + cut.bases_cut) % 3 + 1
    except ValueError:
        return wanted
    moved = cut.bases_cut % 3 != 0
    phases = edited.get("phase")
    if "codon_start" in edited or not isinstance(phases, list):
        return {**wanted, "codon_start": [str(frame)]} if moved else wanted
    if not phases:
        # An empty list reads frame 1; the cut writes it as it is, or moved as phase 0.
        return {**wanted, "phase": [str(frame - 1)] if moved else []}
    # Where the cut reads each entry of the list it writes: the frame, the kept parts after the first, then the
    # entries past the parts. The cut keeps no entry for a kept part the edited list leaves out.
    kept, extra = cut.kept_parts, max(0, len(phases) - len(cut.kept_parts))
    slots = [0, *kept[1:], *range(cut.part_count, cut.part_count + extra)][:len(phases)]
    end = kept[len(phases)] if len(phases) < len(kept) else cut.part_count + extra
    source_phases = source.get("phase")
    written: list[object] = list(source_phases[:end]) if isinstance(source_phases, list) else []
    written += ["0"] * (max(slots) + 1 - len(written))
    for slot, phase in zip(slots, phases):
        written[slot] = phase
    if moved:
        written[0] = str(frame - 1)
    return {**wanted, "phase": written}


def _cds_reading_frame(qualifiers: Mapping[str, object]) -> int:
    """Return /codon_start, or the GFF3 phase of the 5'-most part plus one."""

    raw = _first_qualifier(qualifiers, "codon_start")
    name, shift = "codon_start", 0
    if raw is None:
        raw = _first_qualifier(qualifiers, "phase")
        name, shift = "phase", 1
    if raw is None:
        return 1
    number = parse_ascii_integer(raw)
    if number is None:
        raise ValueError(f"{name} is invalid: {raw}")
    frame = number + shift
    if frame not in (1, 2, 3):
        raise ValueError(f"{name} is outside {1 - shift}..{3 - shift}: {raw}")
    return frame


def _cds_five_prime_is_complete(feature: Any) -> bool:
    location = feature.location
    first_part = (getattr(location, "parts", None) or [location])[0]
    five_prime = first_part.end if first_part.strand == -1 else first_part.start
    if not isinstance(five_prime, ExactPosition):
        return False
    # GFF3 start_range/end_range name source columns, so use the source strand.
    source_strand = _source_feature_anchor_profile(feature).strand
    range_key = "end_range" if source_strand == "-" else "start_range"
    return range_key not in (feature.qualifiers or {})


def translate_cds(
    feature: Any,
    nucleotide_sequence: object,
    *,
    require_whole_codons: bool = False,
) -> str:
    """Translate a CDS without /translation from its extracted nucleotides.

    The reading frame is /codon_start or, for GFF3, the 5' part phase plus one;
    the table is /transl_table (default 1). As in INSDC /translation, which
    pseudo CDS do not carry, the first residue of a non-pseudo CDS is M when
    its 5' end is complete, the frame is 1, and the first codon is a start
    codon of the table. A trailing partial codon and one terminal stop are
    dropped. Raises ValueError for an invalid frame or table.
    """

    qualifiers = feature.qualifiers or {}
    raw_table = _first_qualifier(qualifiers, "transl_table") or "1"
    table_id = parse_ascii_integer(raw_table)
    table = None if table_id is None else unambiguous_dna_by_id.get(table_id)
    if table is None:
        raise ValueError(f"transl_table is invalid: {raw_table}")
    start_codons = table.start_codons
    frame = _cds_reading_frame(qualifiers)
    coding = str(nucleotide_sequence).upper()[frame - 1 :]
    partial_codon = len(coding) % 3
    if partial_codon and require_whole_codons:
        raise ValueError("coding sequence length is not divisible by 3")
    coding = coding[: len(coding) - partial_codon]
    if not coding:
        raise ValueError("coding sequence has no complete codon")
    # A table id keeps Biopython's ambiguous table, so NNN becomes X.
    protein = str(Seq(coding).translate(table=table_id))
    if (
        frame == 1
        and coding[:3] in start_codons
        and "pseudo" not in qualifiers
        and "pseudogene" not in qualifiers
        and _cds_five_prime_is_complete(feature)
    ):
        protein = "M" + protein[1:]
    return protein[:-1] if protein.endswith("*") else protein


__all__ = [
    "CDS_FRAME_QUALIFIERS",
    "FivePrimeCut",
    "cds_frame_qualifiers_before_five_prime_cut",
    "cds_qualifiers_after_five_prime_cut",
    "check_feature_presence",
    "create_dict_for_sequence_lengths",
    "get_coordinates_of_longest_segment",
    "translate_cds",
]
