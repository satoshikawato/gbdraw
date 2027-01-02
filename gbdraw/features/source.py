"""Immutable original-source identities for record-aligned request planning."""

from __future__ import annotations

import csv
from collections import defaultdict
from collections.abc import Callable, Collection, Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from functools import cached_property
from pathlib import Path
from typing import Literal, TypeVar, overload

from Bio.SeqFeature import SeqFeature
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame, isna

from gbdraw.core.record_metadata import (
    _SourceFeatureAnchorProfile,
    _feature_source_index_map,
    _iter_source_features,
    _settle_source_location,
    _source_feature_anchor_profile,
    _stamp_source_feature_hash,
    _stamped_biological_feature_id,
    is_window_of,
)
from gbdraw.exceptions import ValidationError
from gbdraw.io.input_text import GZIP_ERRORS, open_input_text
from gbdraw.io.record_select import RecordSelector, drawn_record_units, parse_record_selector, select_record_units
from .ids import (
    HashedSourceFeature,
    SourceFeatureHash,
    compute_source_feature_hash,
    hash_source_features,
    name_source_features,
)
from .selector_values import (
    matches_feature_selector,
    normalize_qualifier_values,
    normalize_strand_token,
)


@dataclass(frozen=True)
class SourceFeatureIdentity:
    biological_feature_id: str
    source_feature_index: int
    feature_type: str
    location_parts: tuple[tuple[int, int, int | None], ...]
    qualifiers: tuple[tuple[str, tuple[str, ...]], ...]
    stable_feature_id: SourceFeatureHash

    def matches(self, *, key: str | None, value: str, record_id: str) -> bool:
        # hash= also names one of identical features by its `<hash>~<n>` ID.
        if key is not None and key.lower() == "hash" and value == self.biological_feature_id:
            return True
        start = min(part[0] for part in self.location_parts)
        end = max(part[1] for part in self.location_parts)
        strand = normalize_strand_token(self.location_parts[0][2])
        location = f"{start}..{end}"
        return matches_feature_selector(
            key=key,
            value=value,
            feature_type=self.feature_type,
            feature_hash=self.stable_feature_id,
            location=location,
            record_location=f"{record_id}:{location}:{strand}",
            qualifiers=dict(self.qualifiers),
        )


@dataclass(frozen=True, eq=False)
class SourceFeatureCatalog:
    """The original-source features of one record, captured when it loads.

    ``source_hashes`` maps each source feature index to its stable feature ID.
    ``biological_feature_ids`` maps it to its biological feature ID: the one
    owner of that ID. Every crop, window and copy of a feature carries it
    (``capture_source_features`` stamps it), and the feature catalog, the
    renderer's feature instances and the identity tables read it by source
    index, so two features whose hashes are equal keep their IDs whichever of
    them a crop or a window draws (OV-4099). ``entries`` (the identities a
    selector or an identity table reads) is built on first read, once.
    """

    record_id: str
    source_hashes: Mapping[int, SourceFeatureHash] = field(repr=False)
    captured: tuple[HashedSourceFeature, ...] = field(repr=False)

    @cached_property
    def biological_feature_ids(self) -> Mapping[int, str]:
        return name_source_features(self.record_id, self.captured)

    @cached_property
    def entries(self) -> tuple[SourceFeatureIdentity, ...]:
        identities = self.biological_feature_ids
        return tuple(
            SourceFeatureIdentity(
                biological_feature_id=identities[item.source_feature_index],
                source_feature_index=item.source_feature_index,
                feature_type=str(item.feature.type),
                location_parts=item.location_parts,
                qualifiers=tuple(
                    (str(key), tuple(normalize_qualifier_values(value)))
                    for key, value in (item.feature.qualifiers or {}).items()
                ),
                stable_feature_id=item.stable_feature_id,
            )
            for item in self.captured
        )

    def stamp_copy(self, record: SeqRecord) -> None:
        """Stamp each source feature of ``record``, gbdraw's own copy of the record this catalog captured without
        stamping it (a caller's record), with the hash and the biological feature ID the catalog gave it, so every
        crop and window of the copy keeps them (OV-4099). A feature that carries an ID already, or whose hash is not
        the one the catalog holds at its source index (a feature changed since the capture), keeps its state."""

        if str(record.id) != self.record_id:
            return
        indexes = _feature_source_index_map(record.features)
        names = self.biological_feature_ids
        for feature in _iter_source_features(record.features):
            index = indexes[id(feature)]
            stable_id = self.source_hashes.get(index)
            if (
                stable_id is not None
                and _stamped_biological_feature_id(feature, record.id) is None
                and compute_source_feature_hash(feature, record, record_id=record.id) == stable_id
            ):
                _stamp_source_feature_hash(feature, record.id, stable_id, names[index])

    @cached_property
    def _captured_by_index(self) -> Mapping[int, HashedSourceFeature]:
        return {item.source_feature_index: item for item in self.captured}

    def anchor_profile(self, source_feature_index: int) -> _SourceFeatureAnchorProfile:
        """The source-location profile of one feature, the one the Web feature metadata carries."""
        return _source_feature_anchor_profile(self._captured_by_index[source_feature_index].feature)


# A feature's type and location parts (start, end, strand): its key without the record ID.
ContinuationKey = tuple[str, tuple[tuple[int, int, int | None], ...]]


def continued_feature_ids(previous: SourceFeatureCatalog, current: SourceFeatureCatalog) -> dict[str, str]:
    """The biological feature ID each feature of ``previous`` has in ``current``, a later version of its record.

    A feature's ID hashes its record ID with its type and location, so a record
    whose ID changes (a new version of its accession) gives every feature a new
    ID. A feature continues as the feature of ``current`` with the same type and
    location (its key without the record ID) when that key names exactly one
    feature of each record; a key shared by identical features, or present on
    one side only, names none, so its feature's edits are not moved (OV-4034).
    Only IDs that change are listed.
    """

    def unique_keys(catalog: SourceFeatureCatalog) -> dict[ContinuationKey, str]:
        ids_by_key: dict[ContinuationKey, list[str]] = defaultdict(list)
        for entry in catalog.entries:
            ids_by_key[(entry.feature_type, entry.location_parts)].append(entry.biological_feature_id)
        return {key: ids[0] for key, ids in ids_by_key.items() if len(ids) == 1}

    after = unique_keys(current)
    return {
        before_id: after[key]
        for key, before_id in unique_keys(previous).items()
        if key in after and after[key] != before_id
    }


def capture_source_features(record: SeqRecord, *, stamp: bool = True) -> SourceFeatureCatalog:
    """Hash each source feature once, before request crop/visibility.

    With ``stamp`` (the default) the hash and the biological feature ID are
    stamped on the feature, so every copy a crop, window, reverse complement or
    type filter makes reads them instead of hashing and naming again. Stamp only records gbdraw owns: a fresh parse or its own
    copy. ``stamp=False`` leaves the features untouched, for a record the
    caller owns. Stamping also settles the source location of a feature moved
    or added since the record's crop or reverse complement
    (``_settle_source_location``).
    """
    # The drawing reads ``record.features`` itself, not the walk that meets each object once: an object listed twice
    # there would be drawn twice under one ID. A record read from a file, or given to ``draw_circular``,
    # ``draw_linear`` or a typed request, is captured here before it is drawn.
    features = record.features
    if len({id(feature) for feature in features}) != len(features):
        raise ValidationError(
            f"Record {record.id!r} lists one feature object more than once in its features. List each feature once;"
            " a copy of a feature is drawn as a feature of its own.",
            diagnostic={"code": "INPUT_INVALID"},
        )
    if stamp:
        for feature in _iter_source_features(features):
            _settle_source_location(feature, record)
    captured, unhashed = hash_source_features(record)
    # One index per feature object: the walk meets each object once (``_iter_source_features``) and
    # ``_feature_source_index_map`` never gives an index twice, so no two captured features share an index.
    source_hashes = {item.source_feature_index: item.stable_feature_id for item in captured}
    catalog = SourceFeatureCatalog(str(record.id), source_hashes, captured)
    if stamp:
        identities = catalog.biological_feature_ids
        for item in captured:
            _stamp_source_feature_hash(
                item.feature, record.id, item.stable_feature_id, identities[item.source_feature_index]
            )
        for feature in unhashed:
            _stamp_source_feature_hash(feature, record.id, None, None)
    return catalog


@dataclass(frozen=True)
class FeatureIdentity:
    """One original-source feature of one request record instance."""

    record_key: str
    biological_feature_id: str

    def __post_init__(self) -> None:
        for name in ("record_key", "biological_feature_id"):
            value = getattr(self, name)
            if not isinstance(value, str) or not value.strip() or "\0" in value:
                raise ValidationError(
                    f"{name} must be a non-empty identity without NUL.",
                    diagnostic={"code": "FEATURE_IDENTITY"},
                )
            object.__setattr__(self, name, value.strip())


@dataclass(frozen=True)
class IdentityBinding:
    """Where a request identity is in the drawn record of its record instance.

    ``present``: the drawn record has the feature. ``crop_excluded``: the drawn
    record is cropped and lacks it (outside the crop, or loading removed it).
    ``absent``: the uncropped drawn record lacks it; loading removed it (for
    example a GFF type filter). ``unresolved``: the original source has no such
    feature.
    """

    record_index: int
    source_feature_index: int | None
    status: Literal["present", "crop_excluded", "absent", "unresolved"]
    # The drawn feature when present, so consumers never resolve it again.
    feature: SeqFeature | None = field(default=None, compare=False, repr=False)


# The bindings of one identity, one per drawn unit of its record that has the feature; a record with windows draws a
# feature inside an overlap, or one cut by a window edge, in several units, as one instance (D-01, D-18). When no
# unit has it, the one binding of the record's first unit says why.
IdentityBindings = tuple[IdentityBinding, ...]

# A feature a binder is asked for: an identity, or a record key with a source feature index.
Wanted = TypeVar("Wanted", FeatureIdentity, tuple[str, int])


def _record_key_indexes(
    records: Sequence[SeqRecord],
    record_keys: Sequence[str],
    *aligned: Sequence[object],
) -> dict[str, tuple[int, ...]]:
    """The drawn units of each record key, in order.

    ``record_keys`` are the records' identity keys (``record_identity_key``):
    the units of a record with windows share theirs; any other key names one
    drawn record.
    """
    if any(len(values) != len(records) for values in (record_keys, *aligned)):
        raise ValidationError(
            "Feature identity context must align with records/provenance.",
            diagnostic={"code": "FEATURE_IDENTITY"},
        )
    indexes: dict[str, list[int]] = defaultdict(list)
    for index, key in enumerate(record_keys):
        indexes[key].append(index)
    if any(
        len(units) > 1 and any(not is_window_of(records[index], key) for index in units)
        for key, units in indexes.items()
    ):
        raise ValidationError(
            "Feature identity context contains duplicate record keys.",
            diagnostic={"code": "FEATURE_IDENTITY"},
        )
    return {key: tuple(units) for key, units in indexes.items()}


def drawn_source_features(record: SeqRecord) -> dict[int, SeqFeature]:
    """The features a drawn record still has, by their source feature index (the ordinal of the input file)."""

    source_indexes = _feature_source_index_map(record.features)
    return {source_indexes[id(feature)]: feature for feature in _iter_source_features(record.features)}


def resolve_feature_identities(
    *,
    records: Sequence[SeqRecord],
    record_keys: Sequence[str],
    source_catalogs: Sequence[tuple[SourceFeatureIdentity, ...]],
    identities: Iterable[FeatureIdentity],
) -> Mapping[FeatureIdentity, IdentityBindings]:
    """Bind identities to the drawn records of one request, aligned with provenance.

    ``record_keys`` are the records' identity keys; an identity binds in every
    drawn unit of its record that has the feature (:data:`IdentityBindings`).

    Only the original-source catalog decides whether an identity exists; the
    runtime source ordinal decides whether the drawn record still has it. A record
    key outside the request is an error.
    """
    indexes = _record_key_indexes(records, record_keys, source_catalogs)
    known: dict[int, dict[str, int]] = {}

    def source_index(record_index: int, identity: FeatureIdentity) -> int | None:
        if record_index not in known:
            known[record_index] = {
                entry.biological_feature_id: entry.source_feature_index for entry in source_catalogs[record_index]
            }
        return known[record_index].get(identity.biological_feature_id)

    return _bind_drawn_features(records, indexes, ((item, item.record_key) for item in identities), source_index)


def bind_source_feature_indexes(
    *,
    records: Sequence[SeqRecord],
    record_keys: Sequence[str],
    features: Iterable[tuple[str, int]],
) -> Mapping[tuple[str, int], IdentityBindings]:
    """Bind features named by record identity key and source feature index (the ordinal of the input file, which a
    catalog row carries) to the drawn units of one request, as ``resolve_feature_identities`` binds an identity: in
    every unit of the record that has the feature, the first one first. A record key outside the request is an
    error."""

    indexes = _record_key_indexes(records, record_keys)
    return _bind_drawn_features(records, indexes, ((item, item[0]) for item in features), lambda _unit, item: item[1])


def _bind_drawn_features(
    records: Sequence[SeqRecord],
    indexes: Mapping[str, tuple[int, ...]],
    wanted: Iterable[tuple[Wanted, str]],
    source_index: Callable[[int, Wanted], int | None],
) -> dict[Wanted, IdentityBindings]:
    """The one binder of features to drawn units: each wanted feature (with its record key) in every unit of its
    record, by the source feature index ``source_index`` gives in that unit; the present units, else the first."""

    by_record: dict[int, list[Wanted]] = defaultdict(list)
    for item, record_key in wanted:
        if record_key not in indexes:
            raise ValidationError(
                f"Unknown feature identity record key {record_key!r}.",
                diagnostic={"code": "FEATURE_IDENTITY"},
            )
        for record_index in indexes[record_key]:
            by_record[record_index].append(item)
    by_unit: dict[Wanted, list[IdentityBinding]] = defaultdict(list)
    for record_index, items in sorted(by_record.items()):
        record = records[record_index]
        drawn = drawn_source_features(record)
        missing: Literal["crop_excluded", "absent"] = (
            "crop_excluded" if record.annotations.get("gbdraw_region_applied") else "absent"
        )
        for item in items:
            index = source_index(record_index, item)
            feature = None if index is None else drawn.get(index)
            status: Literal["present", "crop_excluded", "absent", "unresolved"] = (
                "unresolved" if index is None else "present" if feature is not None else missing
            )
            by_unit[item].append(IdentityBinding(record_index, index, status, feature))
    return {
        item: tuple(binding for binding in units if binding.status == "present") or (units[0],)
        for item, units in by_unit.items()
    }


def _identity_table_cell(value: object, *, verbatim: bool) -> str:
    if value is None or (not isinstance(value, str) and isna(value)):
        return ""
    if isinstance(value, float) and value.is_integer():
        value = int(value)  # pandas promotes an integer column with blank cells to float.
    return str(value) if verbatim else str(value).strip()


def read_identity_table(
    table: DataFrame | str | Path,
    *,
    table_name: str,
    columns: Sequence[str],
    required: Collection[str],
    verbatim: Collection[str] = (),
) -> list[dict[str, str]]:
    """Read an identity-addressed table: UTF-8 TSV (BOM allowed) or a DataFrame.

    Every allowed column is present in each row and a blank cell is ``""``. Cells
    are trimmed except ``verbatim`` columns. Row numbers count the header as 1.
    """
    def invalid(message: str, **context: object) -> ValidationError:
        return ValidationError(message, diagnostic={"code": "TABLE_INVALID", **context})

    if isinstance(table, DataFrame):
        header = list(table.columns)
        raw_rows = table.to_dict("records")
    else:
        try:
            with open_input_text(table, encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                header = list(reader.fieldnames or [])
                raw_rows = list(reader)
        except (OSError, UnicodeDecodeError, csv.Error, *GZIP_ERRORS) as exc:
            raise invalid(f"Cannot read {table_name}: {exc}") from exc
    if len(set(header)) != len(header) or set(header) - set(columns):
        raise invalid(f"{table_name} has duplicate or unknown columns; use {', '.join(columns)}.")
    missing = sorted(set(required) - set(header))
    if missing:
        raise invalid(
            f"{table_name} requires {' and '.join(missing)} column{'s' if len(missing) > 1 else ''}."
        )
    rows = []
    for row_number, raw in enumerate(raw_rows, start=2):
        if None in raw:
            raise invalid(f"{table_name} row {row_number} has more values than columns.", row=row_number)
        if any(isinstance(value, (Mapping, list, tuple, set)) for value in raw.values()):
            raise invalid(f"{table_name} row {row_number}: cells must be scalar values.", row=row_number)
        rows.append({
            column: _identity_table_cell(raw.get(column), verbatim=column in verbatim)
            for column in columns
        })
    return rows


def _selects_no_record(records: Sequence[SeqRecord], selector: RecordSelector | None) -> bool:
    if selector is None:
        return not records
    if selector.record_index is not None:
        return selector.record_index >= len(drawn_record_units(records))
    return all(record.id != selector.record_id for record in records)


@overload
def resolve_identity_table_rows(
    rows: Sequence[tuple[str, str]],
    *,
    table: str,
    records: Sequence[SeqRecord],
    record_keys: Sequence[str],
    source_record_ids: Sequence[str],
    source_catalogs: Sequence[tuple[SourceFeatureIdentity, ...]],
    unmatched: None = None,
) -> tuple[FeatureIdentity, ...]: ...


@overload
def resolve_identity_table_rows(
    rows: Sequence[tuple[str, str]],
    *,
    table: str,
    records: Sequence[SeqRecord],
    record_keys: Sequence[str],
    source_record_ids: Sequence[str],
    source_catalogs: Sequence[tuple[SourceFeatureIdentity, ...]],
    unmatched: list[int] | None = None,
) -> tuple[FeatureIdentity | None, ...]: ...


def resolve_identity_table_rows(
    rows: Sequence[tuple[str, str]],
    *,
    table: str,
    records: Sequence[SeqRecord],
    record_keys: Sequence[str],
    source_record_ids: Sequence[str],
    source_catalogs: Sequence[tuple[SourceFeatureIdentity, ...]],
    unmatched: list[int] | None = None,
) -> tuple[FeatureIdentity | None, ...]:
    """Resolve ``(record, feature_selector)`` cells to one identity per row.

    The record selector must select exactly one record and the feature selector
    exactly one original-source feature of it. Row numbers count the header as 1.
    With ``unmatched`` (the Web's Load Feature Edits TSV, Owner Q3 = A), a row
    that selects no record or no feature adds its row number there and resolves
    to ``None``; every other defect still fails.
    """
    # Deferred: the annotations package imports the feature factory, which uses this module.
    from gbdraw.annotations.models import parse_feature_selector

    _record_key_indexes(records, record_keys, source_record_ids, source_catalogs)
    identities: list[FeatureIdentity | None] = []
    seen: set[FeatureIdentity] = set()
    # hash= rows (Run Info writes one per edited feature) look up an index built
    # once per record instead of scanning the catalog per row; same matches.
    hash_indexes: dict[int, dict[str, list[SourceFeatureIdentity]]] = {}
    for row_number, (record_cell, selector_cell) in enumerate(rows, start=2):
        try:
            record_selector = parse_record_selector(record_cell)
            if unmatched is not None and _selects_no_record(records, record_selector):
                unmatched.append(row_number)
                identities.append(None)
                continue
            # The units of a record with windows share its source catalog: the first names the record.
            index = select_record_units(records, record_selector)[0]
            selector = parse_feature_selector(selector_cell)
            if selector.key is not None and selector.key.lower() == "hash":
                if index not in hash_indexes:
                    by_hash: dict[str, list[SourceFeatureIdentity]] = defaultdict(list)
                    for entry in source_catalogs[index]:
                        for value in dict.fromkeys((entry.biological_feature_id, entry.stable_feature_id)):
                            by_hash[value].append(entry)
                    hash_indexes[index] = by_hash
                matched = hash_indexes[index].get(selector.value, [])
            else:
                matched = [
                    entry
                    for entry in source_catalogs[index]
                    if entry.matches(
                        key=selector.key, value=selector.value, record_id=source_record_ids[index]
                    )
                ]
            if not matched and unmatched is not None:
                unmatched.append(row_number)
                identities.append(None)
                continue
            if len(matched) != 1:
                raise ValueError(
                    "Feature selector must match exactly one source feature; "
                    f"matched {len(matched)}."
                )
            identity = FeatureIdentity(record_keys[index], matched[0].biological_feature_id)
            if identity in seen:
                raise ValueError("Duplicate resolved feature identity.")
        except (ValueError, ValidationError) as exc:
            raise ValidationError(
                f"{table} row {row_number}: {exc}",
                diagnostic={"code": "TABLE_INVALID", "row": row_number},
            ) from exc
        seen.add(identity)
        identities.append(identity)
    return tuple(identities)
