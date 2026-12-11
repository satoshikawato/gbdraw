#!/usr/bin/env python
# coding: utf-8

"""Collinearity unit resolution for native block calling."""

from __future__ import annotations

from dataclasses import dataclass
import logging
from typing import Literal, Sequence, cast, get_args

from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.origin_arcs import cover_arcs
from gbdraw.analysis.protein_colinearity import CdsProtein, ProteinExtractionResult
from gbdraw.contract_shapes import Spellings, read_spelling
from gbdraw.exceptions import ValidationError

logger = logging.getLogger(__name__)

CollinearityUnitMode = Literal["auto", "cds", "locus"]
_COLLINEARITY_UNIT_MODES: tuple[CollinearityUnitMode, ...] = get_args(CollinearityUnitMode)
# The other spellings normalize_collinearity_unit_mode reads (gbdraw.contract_shapes.read_spelling).
COLLINEARITY_UNIT_MODE_SPELLINGS: Spellings = {"blank": "auto"}


@dataclass(frozen=True)
class CollinearityUnit:
    """A block-calling unit mapped to one representative CDS feature."""

    unit_id: str
    unit_kind: Literal["locus", "cds"]
    record_index: int
    record_id: str
    order: int
    representative_protein_id: str
    representative_feature_svg_id: str
    start: int
    end: int
    strand: int | None
    locus_id: str | None
    display_name: str
    cds_members: tuple[str, ...]
    aliases: tuple[str, ...]


@dataclass(frozen=True)
class CollinearityUnitIndex:
    """Lookup tables for collinearity units."""

    units_by_record: list[list[CollinearityUnit]]
    unit_by_id: dict[str, CollinearityUnit]
    unit_by_protein_id: dict[str, CollinearityUnit]
    aliases_by_record: list[dict[str, str]]
    ambiguous_aliases_by_record: list[set[str]]


def normalize_collinearity_unit_mode(mode: str | None) -> CollinearityUnitMode:
    normalized = read_spelling(mode, _COLLINEARITY_UNIT_MODES, COLLINEARITY_UNIT_MODE_SPELLINGS)
    if normalized is None:
        raise ValidationError(
            "collinear_unit_mode must be one of: " + ", ".join(_COLLINEARITY_UNIT_MODES)
        )
    return cast(CollinearityUnitMode, normalized)


def _geneid_db_xref(protein: CdsProtein) -> str | None:
    for value in getattr(protein, "db_xref", ()) or ():
        text = str(value).strip()
        if text.startswith("GeneID:") and text != "GeneID:":
            return text
    return None


def strong_locus_id(protein: CdsProtein) -> str | None:
    """Return the stable locus identifier used for locus-level collapse."""

    candidates = (
        getattr(protein, "gene_parent_id", None),
        getattr(protein, "locus_tag", None),
        getattr(protein, "gene_id", None),
        _geneid_db_xref(protein),
    )
    for candidate in candidates:
        text = str(candidate or "").strip()
        if text:
            return text
    return None


def _representative_sort_key(protein: CdsProtein) -> tuple[int, bool, int, int, str]:
    span = max(0, int(protein.end) - int(protein.start))
    return (
        -int(protein.protein_length),
        not bool(protein.source_protein_id),
        -span,
        int(protein.feature_index),
        str(protein.protein_id),
    )


def _unit_sort_key(proteins: Sequence[CdsProtein]) -> tuple[int, int, int, str]:
    return (
        min(int(protein.start) for protein in proteins),
        min(int(protein.end) for protein in proteins),
        min(int(protein.feature_index) for protein in proteins),
        min(str(protein.protein_id) for protein in proteins),
    )


def _unit_strand(proteins: Sequence[CdsProtein]) -> int | None:
    strands = {protein.strand for protein in proteins if protein.strand in {-1, 1}}
    if len(strands) == 1:
        return strands.pop()
    return None


def _add_alias(aliases: dict[str, None], value: object | None) -> None:
    text = str(value or "").strip()
    if text:
        aliases[text] = None


def _unit_aliases(
    *,
    unit_id: str,
    proteins: Sequence[CdsProtein],
    representative: CdsProtein,
    locus_id: str | None,
    display_name: str,
) -> tuple[str, ...]:
    aliases: dict[str, None] = {}
    _add_alias(aliases, unit_id)
    _add_alias(aliases, representative.protein_id)
    _add_alias(aliases, representative.source_protein_id)
    _add_alias(aliases, representative.feature_svg_id)
    _add_alias(aliases, locus_id)
    _add_alias(aliases, display_name)
    for protein in proteins:
        if protein is not representative:
            _add_alias(aliases, protein.protein_id)
            _add_alias(aliases, protein.source_protein_id)
            _add_alias(aliases, protein.feature_svg_id)
        _add_alias(aliases, getattr(protein, "locus_tag", None))
        _add_alias(aliases, getattr(protein, "gene_id", None))
        _add_alias(aliases, getattr(protein, "old_locus_tag", None))
        _add_alias(aliases, getattr(protein, "gene", None))
    return tuple(aliases)


def _record_ids_from_records(
    records: Sequence[SeqRecord] | None,
    extraction: ProteinExtractionResult,
) -> list[str]:
    if records is not None:
        return [str(record.id) for record in records]
    record_ids: list[str] = []
    for record_proteins in extraction.proteins_by_record:
        if record_proteins:
            record_ids.append(str(record_proteins[0].record_id))
        else:
            record_ids.append("")
    return record_ids


_UnitGroup = tuple[Literal["locus", "cds"], str | None, list[CdsProtein]]


def _unit_groups(proteins: Sequence[CdsProtein], mode: CollinearityUnitMode) -> list[_UnitGroup]:
    """One record's CDS proteins as unit groups (kind, locus ID, members), in unit order.

    Mode "cds" makes one unit per CDS. "auto" and "locus" make one unit of the CDSs
    of each strong locus ID; "auto" makes a CDS without one a unit of its own, and
    "locus" refuses it. Each group's members keep the CDS order.
    """

    sorted_proteins = sorted(proteins, key=lambda protein: (int(protein.start), int(protein.end), int(protein.feature_index), str(protein.protein_id)))
    if mode == "cds":
        grouped: list[_UnitGroup] = [("cds", strong_locus_id(protein), [protein]) for protein in sorted_proteins]
    else:
        locus_groups: dict[str, list[CdsProtein]] = {}
        fallback_proteins: list[CdsProtein] = []
        missing_locus_examples: list[str] = []
        for protein in sorted_proteins:
            locus_id = strong_locus_id(protein)
            if locus_id:
                locus_groups.setdefault(locus_id, []).append(protein)
            elif mode == "locus":
                missing_locus_examples.append(f"{protein.record_id}:{protein.protein_id}")
            else:
                fallback_proteins.append(protein)
        if missing_locus_examples:
            examples = ", ".join(missing_locus_examples[:5])
            raise ValidationError(
                "collinear_unit_mode='locus' requires stable locus identifiers for all CDS proteins; "
                f"missing examples: {examples}"
            )
        grouped = [("locus", group_locus_id, members) for group_locus_id, members in locus_groups.items()]
        grouped.extend(("cds", None, [protein]) for protein in fallback_proteins)
    return sorted(grouped, key=lambda item: _unit_sort_key(item[2]))


def _record_units(
    record_index: int,
    record_id: str | None,
    grouped: Sequence[_UnitGroup],
    unit_count: int,
    unit_by_id: dict[str, CollinearityUnit],
    unit_by_protein_id: dict[str, CollinearityUnit],
) -> list[CollinearityUnit]:
    """One record's units in order, each added to the lookups by unit ID and by CDS protein ID.

    The units are numbered after the ``unit_count`` units of the records before. A
    record past the given records (``record_id`` None) takes each unit's record ID
    from its representative CDS.
    """

    record_units: list[CollinearityUnit] = []
    for order, (unit_kind, locus_id, members) in enumerate(grouped):
        representative = min(members, key=_representative_sort_key)
        unit_id = f"gbd_r{record_index + 1:04d}_unit{unit_count + order + 1:06d}"
        display_name = str(locus_id or representative.label or representative.protein_id)
        strand = _unit_strand(members)
        # (start, end) is the arc that covers the unit's CDSs, start > end
        # across the record origin (gbdraw.analysis.origin_arcs); order
        # follows the linear extents. Only a stranded unit can cross the
        # origin: its link endpoints tell it by disagreeing with the strand.
        arc = cover_arcs([protein.arc for protein in members]) if strand is not None else None
        start, end = arc or (
            min(int(protein.start) for protein in members),
            max(int(protein.end) for protein in members),
        )
        unit = CollinearityUnit(
            unit_id=unit_id,
            unit_kind=unit_kind,
            record_index=record_index,
            record_id=representative.record_id if record_id is None else record_id,
            order=order,
            representative_protein_id=representative.protein_id,
            representative_feature_svg_id=str(representative.feature_svg_id or ""),
            start=start,
            end=end,
            strand=strand,
            locus_id=locus_id,
            display_name=display_name,
            # Each group keeps the CDS order (_unit_groups).
            cds_members=tuple(protein.protein_id for protein in members),
            aliases=_unit_aliases(
                unit_id=unit_id,
                proteins=members,
                representative=representative,
                locus_id=locus_id,
                display_name=display_name,
            ),
        )
        record_units.append(unit)
        unit_by_id[unit.unit_id] = unit
        for protein in members:
            unit_by_protein_id[str(protein.protein_id)] = unit
    return record_units


def _alias_lookup(record_units: Sequence[CollinearityUnit]) -> tuple[dict[str, str], set[str]]:
    """One record's aliases: each that names one unit, to its unit ID, and those that name several."""

    unique_aliases: dict[str, str] = {}
    ambiguous_aliases: set[str] = set()
    for unit in record_units:
        for alias in unit.aliases:
            if alias in ambiguous_aliases:
                continue
            previous = unique_aliases.setdefault(alias, unit.unit_id)
            if previous != unit.unit_id:
                del unique_aliases[alias]
                ambiguous_aliases.add(alias)
    return unique_aliases, ambiguous_aliases


def build_collinearity_unit_index(
    extraction: ProteinExtractionResult,
    *,
    records: Sequence[SeqRecord] | None = None,
    mode: CollinearityUnitMode | str = "auto",
) -> CollinearityUnitIndex:
    """Resolve CDS proteins into ordered collinearity units."""

    normalized_mode = normalize_collinearity_unit_mode(str(mode))
    record_ids = _record_ids_from_records(records, extraction)
    units_by_record: list[list[CollinearityUnit]] = []
    unit_by_id: dict[str, CollinearityUnit] = {}
    unit_by_protein_id: dict[str, CollinearityUnit] = {}
    unit_count = 0
    mixed_fallback_counts: list[tuple[str, int]] = []
    collapsed_counts: list[tuple[str, int]] = []

    for record_index, proteins in enumerate(extraction.proteins_by_record):
        grouped = _unit_groups(proteins, normalized_mode)
        # None past the given records: the log names the record by its number.
        record_id = record_ids[record_index] if record_index < len(record_ids) else None
        if normalized_mode == "auto":
            record_name = str(record_index + 1) if record_id is None else record_id
            fallback_count = sum(1 for unit_kind, _locus_id, _members in grouped if unit_kind == "cds")
            collapsed_count = sum(len(members) - 1 for unit_kind, _locus_id, members in grouped if unit_kind == "locus" and len(members) > 1)
            if fallback_count:
                mixed_fallback_counts.append((record_name, fallback_count))
            if collapsed_count:
                collapsed_counts.append((record_name, collapsed_count))
        record_units = _record_units(record_index, record_id, grouped, unit_count, unit_by_id, unit_by_protein_id)
        unit_count += len(record_units)
        units_by_record.append(record_units)

    aliases_by_record: list[dict[str, str]] = []
    ambiguous_aliases_by_record: list[set[str]] = []
    for record_units in units_by_record:
        unique_aliases, ambiguous_aliases = _alias_lookup(record_units)
        aliases_by_record.append(unique_aliases)
        ambiguous_aliases_by_record.append(ambiguous_aliases)

    if mixed_fallback_counts:
        preview = ", ".join(f"{record_id}: {count}" for record_id, count in mixed_fallback_counts[:5])
        logger.warning(
            "collinear_unit_mode auto used CDS units for CDS proteins without stable locus IDs (%s).",
            preview,
        )
    if collapsed_counts:
        preview = ", ".join(f"{record_id}: {count}" for record_id, count in collapsed_counts[:5])
        logger.info(
            "Collapsed multiple CDS proteins into locus collinearity units (%s).",
            preview,
        )

    return CollinearityUnitIndex(
        units_by_record=units_by_record,
        unit_by_id=unit_by_id,
        unit_by_protein_id=unit_by_protein_id,
        aliases_by_record=aliases_by_record,
        ambiguous_aliases_by_record=ambiguous_aliases_by_record,
    )


__all__ = [
    "CollinearityUnit",
    "CollinearityUnitIndex",
    "CollinearityUnitMode",
    "build_collinearity_unit_index",
    "normalize_collinearity_unit_mode",
    "strong_locus_id",
]
