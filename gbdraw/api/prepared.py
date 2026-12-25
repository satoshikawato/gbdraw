"""CLI-independent values shared after request input normalization."""

from __future__ import annotations

import dataclasses
import itertools
import secrets
import sys

from array import array
from collections import OrderedDict
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import (
    Any,
    Callable,
    Hashable,
    Iterable,
    Iterator,
    Mapping,
    MutableMapping,
    NamedTuple,
    Protocol,
    Sized,
    cast,
    runtime_checkable,
)

from Bio.SeqRecord import SeqRecord
from pandas import DataFrame

from gbdraw.core.fonts import registered_fonts
from gbdraw.exceptions import ValidationError
from gbdraw.io.record_sequences import sequence_files_unchanged
from gbdraw.features.source import SourceFeatureCatalog, capture_source_features


class _BuiltRecord(NamedTuple):
    record: SeqRecord
    source_features: SourceFeatureCatalog
    # The record's owner and structure stamps, taken when it was built in a transaction (D-05); None outside one,
    # and for a header that held its features already (the entry's own stamp covers it).
    stamps: tuple[Hashable, Hashable] | None
    # What building it added to the parse's retained bytes (:func:`_built_record_bytes`), counted once here: a commit
    # sums these, O(records), where counting every built feature again costs O(features) per commit (2.86 ms for
    # MG1655's 9,285 features on a loaded machine, so about 1 s for a 3.2 M-feature annotation).
    retained_bytes: int


@dataclass(frozen=True, eq=False)
class ParsedRecordInputs:
    """One parse of a record source, the one shape for every kind of source.

    ``headers`` are its records as the read gives them, in file order: id,
    sequence and annotations, and for a flat file no features. A reader takes
    a record with its features and its pre-transform source feature catalog
    by record index (:meth:`record`, :meth:`source_features`): ``build`` makes
    the record when one is first asked for, with its catalog from ``catalogs``
    when the load made them (a GFF3 parse's, an in-memory record's), else
    captured from it then, and the parse keeps both, so a record
    selected later (another drawing, the next Generate, a Worker helper) is
    built from its own region then, once, and a record no reader takes holds
    no features. The records are shared: a reader must not change them. The
    owner check of a cache entry (D-05) covers the headers by the entry's
    stamp and each record built in a transaction by the stamps taken when it
    was built (:meth:`built_mismatch`).
    """

    headers: tuple[SeqRecord, ...]
    build: Callable[[int], SeqRecord] = field(repr=False)
    # The catalog of each header, by index, when the load made them; None: each is captured from its built record.
    catalogs: tuple[SourceFeatureCatalog, ...] | None = field(repr=False)
    _built: dict[int, _BuiltRecord] = field(default_factory=dict, init=False, repr=False)

    def record(self, index: int) -> SeqRecord:
        """The record at ``index`` with its features."""

        return self._built_record(index).record

    def source_features(self, index: int) -> SourceFeatureCatalog:
        """The source feature catalog of the record at ``index``."""

        return self._built_record(index).source_features

    def all_records(self) -> tuple[SeqRecord, ...]:
        """Every record with its features: for a reader of the whole file, drawn or not."""

        return tuple(self.record(index) for index in range(len(self.headers)))

    def _built_record(self, index: int) -> _BuiltRecord:
        built = self._built.get(index)
        if built is None:
            record = self.build(index)
            catalog = capture_source_features(record) if self.catalogs is None else self.catalogs[index]
            transaction = _ACTIVE_PREPARED_TRANSACTION.get()
            stamps: tuple[Hashable, Hashable] | None = None
            if transaction is not None and record is not self.headers[index]:
                transaction.record_touched = True
                stamps = (
                    _owner_stamp((record,), walk_features=True),
                    _owner_stamp((record,), walk_features=False),
                )
            built = self._built[index] = _BuiltRecord(
                record, catalog, stamps, _built_record_bytes(self, index, record, catalog),
            )
        return built

    def built_mismatch(self, *, walk_features: bool, memo: dict[int, bytes]) -> str | None:
        """The first part of a built record that differs from its stamps (:func:`_owner_mismatch`), else None."""

        for index, built in sorted(self._built.items()):
            if built.stamps is None:
                continue
            detail = _owner_mismatch(
                (built.record,), built.stamps[0 if walk_features else 1], walk_features=walk_features, memo=memo,
            )
            if detail is not None:
                return f"record {index} " + detail.removeprefix("record 0 ")
        return None


@dataclass(frozen=True)
class ResolvedFeatureInputs:
    """Feature tables and compiled rules resolved once for one diagram request."""

    color_table: DataFrame | None
    default_colors: DataFrame
    feature_visibility_table: DataFrame | None
    feature_visibility_rules: list[dict[str, Any]] | None
    specific_color_rules: Mapping[str, Any]
    default_color_map: Mapping[str, str]


@dataclass(frozen=True, order=True)
class PreparedResourceIdentity:
    """Compact identity for one Worker-owned canonical resource."""

    resource_id: str
    cache_token: str
    size: int


@dataclass(frozen=True)
class PreparedInputRetention:
    """The drawings whose prepared inputs one Web render keeps (A4b).

    ``drawing`` names the drawing the request renders. ``resource_tokens`` are
    the content tokens of the resources that the page's drawings have committed
    besides this request's (the Worker's retain set). The cache keeps each
    drawing's decoded, parsed and resolved inputs of its last committed request
    while every resource they name is requested or retained.

    ``held_tokens``, a subset of ``resource_tokens``, are the tokens of the
    files the rendered drawing's draft holds while this request omits them (a
    hidden Depth file; gbdraw/web/CLAUDE.md, Runtime data flow). The commit
    keeps, for this drawing only, every unused entry of any layer that names
    one of them while each resource it names is requested or held.
    """

    drawing: str
    resource_tokens: frozenset[str]
    held_tokens: frozenset[str]


@dataclass(frozen=True)
class _PreparedCacheEntry:
    value: Any
    resource_identities: frozenset[PreparedResourceIdentity]
    # The full stamp walks every feature and keeps one hash per feature field;
    # the structure stamp stops at the feature list (D-05). Both are taken when
    # the entry is built.
    owner_stamp: Hashable
    structure_stamp: Hashable
    retained_bytes: int
    # A parsed source only: what its load holds (:func:`_retained_bytes`), counted at put; no build changes it. A
    # commit or publish counts the entry as these plus its built records' (:func:`_with_built_records`).
    # Stored, not recounted at each commit: a GFF3 parse's headers hold their features, so a recount is proportional
    # to the feature count (measured 2.86 ms for 9,285 features).
    load_bytes: int = 0
    # Render stages only: the keys of the stages its build called, kept when
    # this entry is reused (design 2.3, M10).
    inner_keys: frozenset[Hashable] = frozenset()
    # Render stages only: the build number in its cache (step 3a). A hit
    # keeps it; a rebuild gets a new one, never reused within a cache.
    build_id: int = 0
    # Render stages only: whether the key takes a resolved record itself
    # (``key_names_record``), so an equal key that hits need not walk.
    names_record: bool = False


# The fifth layer holds render-stage results (gbdraw.render_stages). Its stamp
# is a constant: the layer decides that, not the shape of the value.
_RENDER_STAGE_LAYER = "render_stage"
_RENDER_STAGE_STAMP = ("render-stage",)
_LAYERS = ("decoded", "parsed", "resolved", _RENDER_STAGE_LAYER)
# The input layers: their values are functions of the validated resource bytes
# alone, so a write transaction keeps them also when its render fails (OV-1575).
_INPUT_LAYERS = ("decoded", "parsed")


class _NoIdentity:
    """Marks a value that must not be keyed: an unstored render-stage result."""

    __slots__ = ()

    def __repr__(self) -> str:
        return "NO_IDENTITY"


NO_IDENTITY = _NoIdentity()


@dataclass
class _PreparedCacheTransaction:
    cache: "PreparedBiologicalInputCache"
    resource_paths: Mapping[Path, PreparedResourceIdentity]
    active_identities: frozenset[PreparedResourceIdentity]
    diagnostics: MutableMapping[str, Any] | None
    pending: dict[str, OrderedDict[Hashable, _PreparedCacheEntry]] = field(
        default_factory=lambda: {layer: OrderedDict() for layer in _LAYERS}
    )
    used: dict[str, set[Hashable]] = field(
        default_factory=lambda: {layer: set() for layer in _LAYERS}
    )
    accessed: dict[str, dict[Hashable, Any]] = field(
        default_factory=lambda: {layer: {} for layer in _LAYERS}
    )
    # One table maps a value to its identity for this transaction: a decoded
    # resource to its PreparedResourceIdentity and decoder
    # (``register_prepared_resource_value``), a resolved record to its
    # per-record identity, a render-stage result or a direct field of one to
    # the stage key (NO_IDENTITY when the result was not stored).
    value_identities: dict[int, tuple[object, Hashable]] = field(default_factory=dict)
    # The fonts registered when the transaction starts (D-11): text measured
    # inside a render stage depends on them, so every stage key includes them.
    font_environment: tuple[tuple[str, int, bool, str, int], ...] = ()
    # O-2 (D-07): a layer built an entry that holds records, or a render stage
    # that takes a record built (or ran uncacheable). Only then does the commit
    # check every used owner in full.
    record_touched: bool = False
    retention: PreparedInputRetention | None = None
    # A helper's lookup (``transaction(read_only=True)``): entries are read,
    # never published, pruned, evicted or reordered; misses build for the call.
    read_only: bool = False
    # The protein extraction's lookup and the ring search-frame conversion's
    # lookup also publish the input layers they built for the resources they
    # staged, as a Generate does (OV-1595).
    publish_inputs: bool = False


# The first element of a resolved record's identity (``request_render``).
RECORD_IDENTITY_TAG = "record-v1"

_ACTIVE_PREPARED_TRANSACTION: ContextVar[_PreparedCacheTransaction | None] = (
    ContextVar("gbdraw_active_prepared_transaction", default=None)
)

_CACHE_METRICS = (
    "decodedResourceCacheHitCount",
    "decodedResourceCacheMissCount",
    "decodedResourceBuildCount",
    "parsedSourceCacheHitCount",
    "parsedSourceCacheMissCount",
    "parsedSourceParseCount",
    "resolvedRecordCacheHitCount",
    "resolvedRecordCacheMissCount",
    "resolvedRecordBuildCount",
    "interactiveFeatureTraversalCount",
    "preparedInputCacheEvictionCount",
    "preparedInputCacheRetainedBytes",
    "preparedInputCacheMutationViolationCount",
    "preparedInputCacheFullCheckCount",
    "renderStageHitCount",
    "renderStageBuildCount",
    "renderStageUncacheableCount",
    "renderStageUndeclaredReadCount",
)

_LAYER_METRICS = {
    "decoded": (
        "decodedResourceCacheHitCount",
        "decodedResourceCacheMissCount",
        "decodedResourceBuildCount",
    ),
    "parsed": (
        "parsedSourceCacheHitCount",
        "parsedSourceCacheMissCount",
        "parsedSourceParseCount",
    ),
    "resolved": (
        "resolvedRecordCacheHitCount",
        "resolvedRecordCacheMissCount",
        "resolvedRecordBuildCount",
    ),
}


def _record_metric(
    transaction: _PreparedCacheTransaction | None,
    name: str,
    value: int = 1,
) -> None:
    if transaction is None or transaction.diagnostics is None:
        return
    metrics = transaction.diagnostics.setdefault("metrics", {})
    metrics[name] = int(metrics.get(name, 0)) + int(value)


def record_prepared_input_metric(name: str, value: int = 1) -> None:
    """Record a private Web preparation metric when its cache is active."""

    _record_metric(_ACTIVE_PREPARED_TRANSACTION.get(), name, value)


def prepared_input_cache_active() -> bool:
    """Return whether the current call is inside a Worker cache transaction."""

    return _ACTIVE_PREPARED_TRANSACTION.get() is not None


def prepared_resource_identity(
    value: str | Path,
) -> PreparedResourceIdentity | None:
    """Resolve an ephemeral staged path to its compact Worker identity."""

    transaction = _ACTIVE_PREPARED_TRANSACTION.get()
    if transaction is None:
        return None
    try:
        path = Path(value)
        candidates = (path.absolute(), path.resolve(strict=True))
    except (OSError, RuntimeError, ValueError):
        return None
    for candidate in candidates:
        identity = transaction.resource_paths.get(candidate)
        if identity is not None:
            return identity
    return None


def register_prepared_value_identity(value: object, identity: Hashable) -> None:
    """Record the identity of one value for the active transaction.

    The first registration of a value wins, so a decoded resource keeps its
    resource identity when a render stage returns it unchanged.
    """

    transaction = _ACTIVE_PREPARED_TRANSACTION.get()
    if transaction is None or value is None:
        return
    transaction.value_identities.setdefault(id(value), (value, identity))


def prepared_value_identity(value: object) -> Hashable | None:
    """Return the identity registered for ``value`` in the active transaction."""

    transaction = _ACTIVE_PREPARED_TRANSACTION.get()
    if transaction is None or value is None:
        return None
    registered = transaction.value_identities.get(id(value))
    if registered is None or registered[0] is not value:
        return None
    return registered[1]


def register_prepared_resource_value(value: Any, source: str | Path, decoder: Hashable) -> Any:
    """Associate one decoded value with the resource that supplied it and the decoder that read it.

    ``decoder`` names the reader and every setting it read the bytes with (a depth file's format): one resource read
    two ways is two values, so a render stage that takes one is not a hit for the other.
    """

    resource = prepared_resource_identity(source)
    if resource is not None:
        identity = ("decoded", resource, decoder)
        register_prepared_value_identity(value, identity)
        # The fields of a decoded dataclass (an orthogroup or collinearity
        # result) come from the same resource, so a stage keys them by it
        # instead of walking them.
        if dataclasses.is_dataclass(value) and not isinstance(value, type):
            for item in dataclasses.fields(value):
                child = getattr(value, item.name)
                if child is None or isinstance(child, (bool, int, float, str, bytes, Enum)) or (
                    type(child) in (tuple, frozenset) and not child
                ):
                    continue
                register_prepared_value_identity(child, ("field", identity, item.name))
    return value


_STAMP_ATOMS = (bool, int, float, str, bytes, Enum)


def _opaque_stamp(value: object) -> tuple[str, int]:
    return (type(value).__name__, id(value))


def _entry_stamp(entry: object) -> Hashable:
    """One entry of a shallow stamp; a list (every GenBank qualifier value) first."""

    if type(entry) is list:
        return ("list", id(entry), len(entry))
    if entry is None or isinstance(entry, _STAMP_ATOMS):
        return entry
    if hasattr(entry, "__len__"):
        return (type(entry).__name__, id(entry), len(cast(Sized, entry)))
    return _opaque_stamp(entry)


def _shallow_value_stamp(value: Any) -> Hashable:
    if value is None or isinstance(value, _STAMP_ATOMS):
        return value
    if isinstance(value, Mapping):
        return (
            "mapping",
            id(value),
            len(value),
            tuple(sorted([(str(key), _entry_stamp(entry)) for key, entry in value.items()])),
        )
    if isinstance(value, (list, tuple)):
        return (
            type(value).__name__,
            id(value),
            len(value),
            tuple([_entry_stamp(entry) for entry in value]),
        )
    return _opaque_stamp(value)


# The fields of a feature stamp, in order; the mutation message names them.
_FEATURE_STAMP_FIELDS = (
    "owner",
    "type",
    "location owner",
    "start",
    "end",
    "strand",
    "qualifiers",
)


_HASH_WORD = 1 << 64
_HASH_SIGN = 1 << 63


def _qualifiers_hash(qualifiers: object) -> int:
    """The hash of a feature's qualifiers field (``_shallow_value_stamp`` semantics, without building that stamp).

    A dict whose keys are all ``str`` (every GenBank qualifier mapping): the sum,
    mod 2**64, of the hash of its (owner, length) and one hash per (key, entry
    stamp) pair. The sum does not see the key order, as the sorted stamp does
    not, and a change of the owner, the length or one pair changes one term and
    so the sum. Any other value: the hash of its shallow stamp.
    """

    if type(qualifiers) is not dict:
        return hash(_shallow_value_stamp(qualifiers))
    total = hash(("mapping", id(qualifiers), len(qualifiers)))
    for key, entry in qualifiers.items():
        if type(key) is not str:
            return hash(_shallow_value_stamp(qualifiers))
        total += hash((key, entry if entry is None or type(entry) is str else _entry_stamp(entry)))
    total %= _HASH_WORD
    return total - _HASH_WORD if total >= _HASH_SIGN else total


def _feature_hash_bytes(feature: Any) -> bytes:
    """The hash of each field of a feature, in ``_FEATURE_STAMP_FIELDS`` order, 8 bytes each."""

    location = getattr(feature, "location", None)
    return array(
        "q",
        (
            hash(id(feature)),
            hash(str(getattr(feature, "type", "") or "")),
            hash(id(location)),
            hash(int(location.start) if location is not None else None),
            hash(int(location.end) if location is not None else None),
            hash(getattr(location, "strand", None)),
            _qualifiers_hash(getattr(feature, "qualifiers", None)),
        ),
    ).tobytes()


def _feature_field_hashes(features: Iterable[object], memo: dict[int, bytes]) -> bytes:
    """Hash each field of each feature (``_feature_hash_bytes``), in order; the full stamp keeps these.

    Equal fields give equal hashes, and a change of one value in a field
    changes that field's hash (a tuple's hash changes whenever one element's
    hash does; the qualifiers sum changes one term), so a change is missed only
    by a hash collision.

    ``memo`` keeps each feature object's hashes, so one check stamps a feature
    once although the parsed and resolved entries both hold it. It lives for
    one check: nothing runs between the comparisons, and the checked entries
    keep the feature objects, so no id is reused.
    """

    parts = []
    for feature in features:
        hashes = memo.get(id(feature))
        if hashes is None:
            hashes = memo[id(feature)] = _feature_hash_bytes(feature)
        parts.append(hashes)
    return b"".join(parts)


def _changed_feature_field(before: bytes, after: bytes) -> str:
    """Name the first feature field whose hash differs between two full stamps."""

    width = len(_FEATURE_STAMP_FIELDS)
    for slot, (before_hash, after_hash) in enumerate(
        zip(memoryview(before).cast("q"), memoryview(after).cast("q"))
    ):
        if before_hash != after_hash:
            return f"feature {slot // width} {_FEATURE_STAMP_FIELDS[slot % width]}"
    return "features"


class _RecordHead(NamedTuple):
    owner: int
    id: str
    name: str
    sequence_owner: int
    sequence_length: int
    feature_list_owner: int
    feature_count: int


# The mutation message's name of each head field, in field order.
_RECORD_HEAD_LABELS = (
    "owner",
    "id",
    "name",
    "sequence owner",
    "sequence length",
    "feature-list owner",
    "feature count",
)


class _RecordStamp(NamedTuple):
    head: _RecordHead
    # None in a structure stamp.
    feature_hashes: bytes | None
    annotations: Hashable


def _record_head(record: SeqRecord) -> _RecordHead:
    features = getattr(record, "features", ())
    return _RecordHead(
        id(record),
        str(record.id),
        str(record.name),
        id(record.seq),
        len(record.seq),
        id(features),
        len(features),
    )


def _record_stamp(record: SeqRecord, *, walk_features: bool, memo: dict[int, bytes]) -> _RecordStamp:
    return _RecordStamp(
        _record_head(record),
        _feature_field_hashes(getattr(record, "features", ()), memo) if walk_features else None,
        _shallow_value_stamp(getattr(record, "annotations", None)),
    )


def _records_from_value(value: Any) -> tuple[SeqRecord, ...] | None:
    if isinstance(value, ParsedRecordInputs):
        return value.headers or None
    if isinstance(value, tuple) and value and all(
        isinstance(record, SeqRecord) for record in value
    ):
        return value
    records = getattr(value, "records", None)
    if isinstance(records, tuple) and records and all(
        isinstance(record, SeqRecord) for record in records
    ):
        return records
    return None


class _OwnerStamp(NamedTuple):
    """The stamp of a value that holds records; any other value's is its opaque stamp."""

    records: tuple[_RecordStamp, ...]
    provenance: Hashable


def _owner_stamp(value: Any, *, walk_features: bool) -> Hashable:
    """Stamp a cached value when it is built; ``walk_features=False`` gives the structure stamp.

    The structure stamp keeps every record field but the per-feature walk:
    record object, id, name, sequence and feature-list identity and length,
    and the annotations one level deep. Values without records have one stamp.
    """

    records = _records_from_value(value)
    if records is None:
        return _opaque_stamp(value)
    memo: dict[int, bytes] = {}
    return _OwnerStamp(
        tuple(_record_stamp(record, walk_features=walk_features, memo=memo) for record in records),
        _shallow_value_stamp(getattr(value, "provenance", None)),
    )


def _owner_mismatch(
    value: object, stamp: Hashable, *, walk_features: bool, memo: dict[int, bytes],
) -> str | None:
    """Compare a cached value with its stored stamp part by part (D-05).

    The parts are built by the builders that made ``stamp`` and compared in
    its order: the record count; per record its head, its feature hashes
    (``walk_features``) and its annotations; the provenance. Returns None when
    the value is unchanged, else the first part that differs. No whole stamp
    is built: a part whose builder raises is reached only when no part
    before it differs (the features of one record are compared together).
    """

    records = _records_from_value(value)
    if records is None:
        return None if stamp == _opaque_stamp(value) else "owner structure"
    if not isinstance(stamp, _OwnerStamp):
        return "owner structure"
    if len(stamp.records) != len(records):
        return "record count"
    for index, (record, stored) in enumerate(zip(records, stamp.records)):
        head = _record_head(record)
        if head != stored.head:
            return f"record {index} " + next(
                label
                for label, current, kept in zip(_RECORD_HEAD_LABELS, head, stored.head)
                if current != kept
            )
        if walk_features:
            hashes = _feature_field_hashes(getattr(record, "features", ()), memo)
            if hashes != stored.feature_hashes:
                return f"record {index} {_changed_feature_field(stored.feature_hashes or b'', hashes)}"
        if not _same_stamp(_shallow_value_stamp(getattr(record, "annotations", None)), stored.annotations):
            return f"record {index} annotations"
    if not _same_stamp(_shallow_value_stamp(getattr(value, "provenance", None)), stamp.provenance):
        return "record provenance"
    if isinstance(value, ParsedRecordInputs):
        return value.built_mismatch(walk_features=walk_features, memo=memo)
    return None


def _same_stamp(current: Hashable, stored: Hashable) -> bool:
    # As a tuple compares its items: identity first, so a NaN atom equals itself.
    return current is stored or current == stored


# The smallest str object: each object cell of a frame points to one beside its characters.
_STR_OBJECT_BYTES = sys.getsizeof("")


@runtime_checkable
class _HoldsArrays(Protocol):
    """A decoded value that counts the bytes of its arrays (``DepthCoverage``)."""

    @property
    def nbytes(self) -> int: ...


def _retained_bytes(value: object, source_bytes: int) -> int:
    """Estimate the bytes ``value`` holds without walking its rows.

    ``source_bytes`` is the size of the resources it was built from: the text
    in the string cells of a decoded frame, and the estimate of a decoded value
    of another kind (an orthogroup or collinearity result).
    """

    if isinstance(value, DataFrame):
        object_cells = len(value) * sum(1 for dtype in value.dtypes if dtype.kind == "O")
        if not object_cells:
            return int(value.memory_usage(index=True, deep=True).sum())
        return (
            int(value.memory_usage(index=True, deep=False).sum())
            + object_cells * _STR_OBJECT_BYTES
            + source_bytes
        )
    if isinstance(value, str):
        return len(value)
    if isinstance(value, _HoldsArrays):
        # A parsed depth file: its arrays, not the text it was read from.
        return int(value.nbytes)
    records = _records_from_value(value)
    if isinstance(value, tuple) and records is None:
        # A nucleotide edge holds its text beside its frame.
        return sum(_retained_bytes(item, source_bytes) for item in value)
    if isinstance(value, ParsedRecordInputs):
        # What its load holds: its headers and the catalogs it made; each record a reader builds adds its own.
        return sum(len(record.seq) + _feature_bytes(record) for record in value.headers) + sum(
            map(_catalog_bytes, () if value.catalogs is None else value.catalogs)
        )
    if records is not None:
        return sum(len(record.seq) + _feature_bytes(record) for record in records) + sum(
            _catalog_bytes(item.source_features) for item in getattr(value, "provenance", ())
        )
    return source_bytes


def _feature_bytes(record: SeqRecord) -> int:
    # The estimate's read of the features, as before it counted built records (moved here, not a new reader).
    features = getattr(record, "features", ())
    return len(features) * 512 + sum(len(getattr(feature, "qualifiers", None) or {}) * 64 for feature in features)


def _catalog_bytes(catalog: SourceFeatureCatalog) -> int:
    # A catalog holds its captured features; entries are built on demand.
    return sum(128 + len(item.location_parts) * 96 for item in catalog.captured)


def _built_record_bytes(
    parsed: ParsedRecordInputs, index: int, record: SeqRecord, catalog: SourceFeatureCatalog,
) -> int:
    """What building record ``index`` adds to ``parsed``: the features of a record built beside its header (a flat
    file's, which shares the header's sequence; a header that holds its features counted them), and its catalog
    unless the load made it."""

    return (0 if record is parsed.headers[index] else _feature_bytes(record)) + (
        _catalog_bytes(catalog) if parsed.catalogs is None else 0
    )


def _with_built_records(entry: _PreparedCacheEntry) -> _PreparedCacheEntry:
    """``entry`` counted with every record its parse has built: what its load holds and each built record."""

    value = entry.value
    if not isinstance(value, ParsedRecordInputs):
        return entry
    total = entry.load_bytes + sum(built.retained_bytes for built in value._built.values())
    return entry if total == entry.retained_bytes else dataclasses.replace(entry, retained_bytes=total)


class PreparedBiologicalInputCache:
    """One-project Worker cache for decoded, parsed and resolved inputs and render stages.

    The Pyodide Worker owns one instance. Keys contain resource ID, cache token,
    byte size, and the semantic fields for the corresponding preparation layer.
    Values are decoded resources, parsed source records, one resolved record
    collection, and the render-stage results used by the current request,
    including batch items.
    Resolved records and render-stage results are published only when SVG
    generation and catalog construction succeed. Decoded resources and parsed
    sources are functions of the resource bytes, so a write transaction that
    fails publishes the ones it built, unless it changed them; it prunes
    nothing. A build that failed leaves no entry. The Generate after a failed
    one (the Label fit choice, for example) parses no source again.

    A successful transaction discards the entries that the request did not use,
    except, with a ``PreparedInputRetention``, the decoded, parsed and resolved
    entries that another drawing's last committed request used (A4b); render
    stages keep only the last successful render's. The retention's held tokens
    also keep, in every layer, the unused entries that name a held file and
    nothing that is neither requested nor held: the parsed source and stage
    results of the last render that used a hidden Depth file. They stay until
    a render of the drawing uses the file again or no longer holds it; held
    entries do not join the drawing's inputs, so another drawing's render
    releases them. A changed semantic key
    rebuilds its dependent layer; a resource identity that is neither requested
    nor retained evicts every entry that refers to it.
    The retained-byte diagnostic estimates what each entry holds without
    serializing it: sequence lengths, feature and qualifier counts of records
    (a parsed source's record, and its catalog, once a reader builds it: the
    next commit counts it);
    the columns, string cells and text of a comparison frame; the columns and
    names of a parsed depth table; the text of a nucleotide edge; the source
    size of another decoded value. Render-stage
    results are not counted. The total is kept as entries are published and
    removed, so no transaction walks the entries it does not use. Worker
    termination releases the cache with the Python runtime.

    Ownership guard (D-05): a reused entry is checked by structure when it is
    read and in full, every feature, when the transaction commits, so a change
    to a cached record fails the same request. The commit checks in full only
    when the request built an entry that holds records or ran a render stage
    that takes a record (O-2, D-07); otherwise a change is found by the next
    request that does. After a transaction that did not commit, the next one
    checks in full when it reads, too. A check compares each entry with the
    stamp taken when it was built, part by part, and stamps each feature
    object once, also when several entries hold it.

    A Worker helper that plans the request the Worker staged (alignment
    projection, Feature Edits TSV, stored protein frames) reads the cache in a
    read-only transaction: a lookup hits under the same keys, a miss builds a
    value that serves only that call, and nothing is published, pruned,
    evicted or reordered, so the render-stage entries stay for the next
    Generate. The owners it read are checked when it ends, as a commit checks
    them. The blastp protein extraction's lookup and the Circular ring
    search-frame conversion's lookup (``publish_inputs``) also publish the
    decoded resources and parsed sources they built, which the page staged
    under the ids the next Generate names (OV-1595); they prune and evict
    nothing.

    Cancel (D7): the Worker's cache takes the check of its cancel request
    (``cancel_check``). ``cancel_checkpoint`` calls it before each build that
    misses, the input layers here and render stages and the long loops of
    the heaviest stages, so a canceled request stops between builds,
    never inside one or inside a commit. The stop runs the rollback of a
    failed transaction, which also evicts, without raising, a reused entry
    the canceled request changed.
    """

    def __init__(self, *, cancel_check: Callable[[], None] | None = None) -> None:
        # Raises KeyboardInterrupt while the Worker's requests are canceled.
        self._cancel_check = cancel_check
        self._layers: dict[str, OrderedDict[Hashable, _PreparedCacheEntry]] = {
            layer: OrderedDict() for layer in _LAYERS
        }
        # A transaction that did not commit may have changed what it read, so
        # the next one checks owners in full at entry, not only at commit.
        self._previous_transaction_failed = False
        # A render-stage build is named by this cache's random epoch and its
        # build number (gbdraw/web/CLAUDE.md, Runtime data flow). Without a
        # random source there is no epoch and no build is named (D-38 OQ-5).
        self._build_ids = itertools.count(1)
        self._epoch = _new_cache_epoch()
        # A4b: by drawing, the input-layer keys its last committed request used.
        self._drawing_inputs: dict[str, dict[str, frozenset[Hashable]]] = {}
        # The retained bytes of every entry, kept as entries are published
        # and removed (OV-1583).
        self._retained_total = 0
        # Every resource identity an entry names (a superset after an
        # eviction): a manifest that holds them all removes no entry.
        self._held_identities: frozenset[PreparedResourceIdentity] = frozenset()

    def _evict(
        self,
        layer: str,
        key: Hashable,
        transaction: _PreparedCacheTransaction,
    ) -> None:
        # A rejected value this request built is not kept when it fails either.
        transaction.pending[layer].pop(key, None)
        entry = self._layers[layer].pop(key, None)
        if entry is not None:
            self._retained_total -= entry.retained_bytes
            _record_metric(transaction, "preparedInputCacheEvictionCount")

    def _synchronize_resources(
        self,
        transaction: _PreparedCacheTransaction,
    ) -> None:
        if self._held_identities <= transaction.active_identities:
            return
        held: set[PreparedResourceIdentity] = set()
        retention = transaction.retention
        held_tokens = (
            frozenset()
            if retention is None
            else retention.resource_tokens
            | {identity.cache_token for identity in transaction.active_identities}
        )
        for layer, entries in self._layers.items():
            for key, entry in tuple(entries.items()):
                if all(
                    identity in transaction.active_identities
                    or identity.cache_token in held_tokens
                    for identity in entry.resource_identities
                ):
                    held.update(entry.resource_identities)
                else:
                    self._evict(layer, key, transaction)
        self._held_identities = frozenset(held)

    def _set_retained_metric(
        self,
        transaction: _PreparedCacheTransaction,
    ) -> None:
        if transaction.diagnostics is not None:
            metrics = transaction.diagnostics.setdefault("metrics", {})
            metrics["preparedInputCacheRetainedBytes"] = self._retained_total

    @contextmanager
    def transaction(
        self,
        *,
        resource_paths: Mapping[str | Path, PreparedResourceIdentity],
        diagnostics: MutableMapping[str, Any] | None,
        retention: PreparedInputRetention | None = None,
        read_only: bool = False,
        publish_inputs: bool = False,
    ) -> Iterator[None]:
        """Activate one transactional Web render against the active manifest.

        ``read_only`` opens a helper's lookup instead; with it, ``publish_inputs``
        lets that lookup publish the input layers it built (see the class
        docstring). A write transaction publishes them anyway.
        """

        if _ACTIVE_PREPARED_TRANSACTION.get() is not None:
            raise ValidationError("Prepared input cache transactions cannot be nested.")
        normalized_paths: dict[Path, PreparedResourceIdentity] = {}
        for raw_path, identity in resource_paths.items():
            path = Path(raw_path)
            normalized_paths[path.absolute()] = identity
            normalized_paths[path.resolve(strict=True)] = identity
        transaction = _PreparedCacheTransaction(
            cache=self,
            resource_paths=normalized_paths,
            active_identities=frozenset(resource_paths.values()),
            diagnostics=diagnostics,
            read_only=read_only,
            publish_inputs=publish_inputs,
            font_environment=tuple(
                sorted(
                    (font.family, font.weight, font.italic, font.face.content_id, font.face.index)
                    for font in registered_fonts()
                )
            ),
            retention=retention,
        )
        if diagnostics is not None:
            metrics = diagnostics.setdefault("metrics", {})
            for name in _CACHE_METRICS:
                metrics.setdefault(name, 0)
        if not read_only:
            self._synchronize_resources(transaction)
        self._set_retained_metric(transaction)
        token = _ACTIVE_PREPARED_TRANSACTION.set(transaction)
        try:
            yield
            if read_only:
                self._verify_used_owners(transaction)
                if publish_inputs:
                    self._publish_inputs(transaction, verified=True)
            else:
                self._commit(transaction)
        except BaseException as error:
            if isinstance(error, KeyboardInterrupt):
                self._evict_changed_entries(transaction)
            if not read_only or publish_inputs:
                self._publish_inputs(transaction)
            self._previous_transaction_failed = True
            raise
        else:
            # A lookup checked only the owners it read.
            if not read_only:
                self._previous_transaction_failed = False
        finally:
            self._set_retained_metric(transaction)
            _ACTIVE_PREPARED_TRANSACTION.reset(token)

    def _entry(
        self,
        layer: str,
        key: Hashable,
        transaction: _PreparedCacheTransaction,
    ) -> _PreparedCacheEntry | None:
        pending = transaction.pending[layer].get(key)
        if pending is not None:
            return pending
        entry = self._layers[layer].get(key)
        if entry is None:
            return None
        # Records read their sequences from their input files: an entry whose
        # file was removed or written again (the Worker staged its token again,
        # a caller rewrote it) is not a hit. It is built again from the file,
        # and a write transaction drops it (a lookup changes no layer).
        records = _records_from_value(entry.value)
        if records is not None and not sequence_files_unchanged(records):
            if not transaction.read_only:
                self._evict(layer, key, transaction)
            return None
        # D-05: the structure here, every feature at commit; in full here too
        # after a transaction that did not commit. A render-stage entry has no
        # owner to check (one constant stamp).
        if layer != _RENDER_STAGE_LAYER:
            self._verify_owner(
                layer,
                key,
                entry,
                transaction,
                walk_features=self._previous_transaction_failed,
                memo={},
            )
        if not transaction.read_only:
            self._layers[layer].move_to_end(key)
        return entry

    def _verify_owner(
        self,
        layer: str,
        key: Hashable,
        entry: _PreparedCacheEntry,
        transaction: _PreparedCacheTransaction,
        *,
        walk_features: bool,
        memo: dict[int, bytes],
    ) -> None:
        """Check one entry against the stamp taken when it was built (D-05).

        ``memo`` is shared by the entries one check compares (``_feature_field_hashes``).
        """

        if walk_features and _records_from_value(entry.value) is not None:
            _record_metric(transaction, "preparedInputCacheFullCheckCount")
        detail = _owner_mismatch(
            entry.value,
            entry.owner_stamp if walk_features else entry.structure_stamp,
            walk_features=walk_features,
            memo=memo,
        )
        if detail is None:
            return
        _record_metric(
            transaction,
            "preparedInputCacheMutationViolationCount",
        )
        self._evict(layer, key, transaction)
        raise ValidationError(
            f"Cached {layer} biological input ownership was mutated ({detail})."
        )

    def check_cancel(self) -> None:
        """Stop a canceled request here (``cancel_checkpoint``)."""

        if self._cancel_check is not None:
            self._cancel_check()

    def _evict_changed_entries(self, transaction: _PreparedCacheTransaction) -> None:
        """After a stop: drop, without raising, each reused entry the request changed.

        Checked in full, as a commit checks; the next request rebuilds it
        instead of failing on a change the user did not cause.
        """

        memo: dict[int, bytes] = {}
        for layer, current in self._layers.items():
            # A render-stage entry has no owner to check (one constant stamp).
            if layer == _RENDER_STAGE_LAYER:
                continue
            for key in tuple(transaction.used[layer]):
                entry = current.get(key)
                if entry is None or key in transaction.pending[layer]:
                    continue
                try:
                    self._verify_owner(layer, key, entry, transaction, walk_features=True, memo=memo)
                except Exception:
                    # Evicted and counted by the check.
                    continue

    def get_or_build(
        self,
        layer: str,
        key: Hashable,
        resource_identities: frozenset[PreparedResourceIdentity],
        builder: Callable[[], Any],
        *,
        publish: Callable[[Any], bool] | None = None,
    ) -> Any:
        transaction = _ACTIVE_PREPARED_TRANSACTION.get()
        if transaction is None or transaction.cache is not self:
            return builder()
        if key in transaction.accessed[layer]:
            return transaction.accessed[layer][key]
        hit_metric, miss_metric, build_metric = _LAYER_METRICS[layer]
        entry = self._entry(layer, key, transaction)
        if entry is not None:
            _record_metric(transaction, hit_metric)
            transaction.used[layer].add(key)
            transaction.accessed[layer][key] = entry.value
            return entry.value
        self.check_cancel()
        _record_metric(transaction, miss_metric)
        _record_metric(transaction, build_metric)
        value = builder()
        transaction.accessed[layer][key] = value
        if _records_from_value(value) is not None:
            transaction.record_touched = True
        kept = not transaction.read_only or (transaction.publish_inputs and layer in _INPUT_LAYERS)
        if not kept or (publish is not None and not publish(value)):
            return value
        retained_bytes = _retained_bytes(value, sum(identity.size for identity in resource_identities))
        entry = _with_built_records(_PreparedCacheEntry(
            value=value,
            resource_identities=resource_identities,
            owner_stamp=_owner_stamp(value, walk_features=True),
            structure_stamp=_owner_stamp(value, walk_features=False),
            retained_bytes=retained_bytes,
            load_bytes=retained_bytes if isinstance(value, ParsedRecordInputs) else 0,
        ))
        transaction.pending[layer][key] = entry
        transaction.used[layer].add(key)
        return value

    def lookup_render_stage(
        self,
        key: Hashable,
        transaction: _PreparedCacheTransaction,
    ) -> _PreparedCacheEntry | None:
        """Return a stored render-stage entry and mark it and its inner stages used."""

        entry = self._entry(_RENDER_STAGE_LAYER, key, transaction)
        if entry is None:
            return None
        if type(key) is RenderStageKey and key.facts is None:
            # An equal key's walk: a later key that takes this hit's result reads it.
            key.facts = _KeyFacts(entry.resource_identities, entry.names_record)
        used = transaction.used[_RENDER_STAGE_LAYER]
        used.add(key)
        used.update(entry.inner_keys)
        return entry

    def store_render_stage(
        self,
        key: Hashable,
        value: object,
        inner_keys: frozenset[Hashable],
        transaction: _PreparedCacheTransaction,
    ) -> None:
        """Stage one render-stage result; it is published if the render succeeds."""

        # A helper's lookup publishes nothing, so it does not walk the key either.
        if transaction.read_only:
            return
        transaction.pending[_RENDER_STAGE_LAYER][key] = _PreparedCacheEntry(
            value=value,
            resource_identities=_key_resource_identities(key),
            owner_stamp=_RENDER_STAGE_STAMP,
            structure_stamp=_RENDER_STAGE_STAMP,
            retained_bytes=0,
            inner_keys=inner_keys,
            build_id=next(self._build_ids),
            names_record=key_names_record(key),
        )
        transaction.used[_RENDER_STAGE_LAYER].add(key)

    def render_stage_build(
        self,
        key: Hashable,
        transaction: _PreparedCacheTransaction,
    ) -> tuple[str, int] | None:
        """Name the build stored under ``key``: this cache's epoch and its build number.

        Read without verifying or moving the entry: the stage that returned it
        already did.
        """

        if self._epoch is None:
            return None
        entry = transaction.pending[_RENDER_STAGE_LAYER].get(key)
        if entry is None:
            entry = self._layers[_RENDER_STAGE_LAYER].get(key)
        if entry is None:
            return None
        return (self._epoch, entry.build_id)

    def _used_entries(
        self,
        layer: str,
        transaction: _PreparedCacheTransaction,
    ) -> Iterator[tuple[Hashable, _PreparedCacheEntry]]:
        current = self._layers[layer]
        pending = transaction.pending[layer]
        for key in transaction.used[layer]:
            entry = pending.get(key)
            if entry is None:
                entry = current.get(key)
            if entry is not None:
                yield key, entry

    def _verify_used_owners(self, transaction: _PreparedCacheTransaction) -> None:
        # O-2: without a record built or read by a stage, the structure check
        # (made when each entry was read) is repeated, not the feature walk.
        walk_features = transaction.record_touched
        memo: dict[int, bytes] = {}
        for layer in self._layers:
            # A render-stage entry has no owner to check (one constant stamp).
            if layer == _RENDER_STAGE_LAYER:
                continue
            for key, entry in tuple(self._used_entries(layer, transaction)):
                self._verify_owner(
                    layer,
                    key,
                    entry,
                    transaction,
                    walk_features=walk_features,
                    memo=memo,
                )

    def _publish_inputs(
        self, transaction: _PreparedCacheTransaction, *, verified: bool = False,
    ) -> None:
        """Publish the decoded and parsed inputs a transaction built.

        A failed write transaction, and the protein extraction's lookup, call
        it. An entry whose value the request changed is not kept (checked in
        full, as a commit checks; ``verified`` when the lookup's end has just
        checked it). Nothing is pruned: neither is the one-project bound.
        """

        memo: dict[int, bytes] = {}
        for layer in _INPUT_LAYERS:
            current = self._layers[layer]
            # A changed entry is evicted, and so leaves ``pending``, while this walks it (OV-1350).
            for key, entry in tuple(transaction.pending[layer].items()):
                if not verified:
                    try:
                        self._verify_owner(layer, key, entry, transaction, walk_features=True, memo=memo)
                    except Exception:
                        # Changed, or its stamp cannot be built: the request's own
                        # error stays the one it raises.
                        continue
                previous = current.pop(key, None)
                entry = _with_built_records(entry)
                self._retained_total += entry.retained_bytes - (
                    previous.retained_bytes if previous is not None else 0
                )
                current[key] = entry
                self._held_identities |= entry.resource_identities

    def _commit(self, transaction: _PreparedCacheTransaction) -> None:
        self._verify_used_owners(transaction)
        retention = transaction.retention
        # A4b: the other drawings' inputs stay; this drawing's become this request's.
        other_drawings = (
            []
            if retention is None
            else [
                inputs
                for drawing, inputs in self._drawing_inputs.items()
                if drawing != retention.drawing
            ]
        )
        replacements: dict[str, tuple[OrderedDict[Hashable, _PreparedCacheEntry], int]] = {}
        retained_total = 0
        held: set[PreparedResourceIdentity] = set()
        held_tokens = frozenset() if retention is None else retention.held_tokens
        for layer in self._layers:
            current = self._layers[layer]
            retained: OrderedDict[Hashable, _PreparedCacheEntry] = OrderedDict()
            kept = 0
            # Read by no request here, so checked when one reads it (D-05).
            for inputs in other_drawings:
                for key in inputs.get(layer, ()):
                    if key in current and key not in retained and key not in transaction.used[layer]:
                        retained[key] = current[key]
                        held.update(current[key].resource_identities)
                        kept += 1
            # A hidden file's entries of its last render, for this drawing only:
            # each names a held token, and every resource it names is requested
            # or held. Also checked when a request reads them (D-05).
            if held_tokens:
                for key, entry in current.items():
                    if key in retained or key in transaction.used[layer]:
                        continue
                    tokens = {identity.cache_token for identity in entry.resource_identities}
                    if not tokens.isdisjoint(held_tokens) and all(
                        identity in transaction.active_identities or identity.cache_token in held_tokens
                        for identity in entry.resource_identities
                    ):
                        retained[key] = entry
                        held.update(entry.resource_identities)
                        kept += 1
            for key, entry in self._used_entries(layer, transaction):
                retained[key] = entry
                held.update(entry.resource_identities)
                # A pending key is a new entry, not one kept from the layer.
                if key in current:
                    kept += 1
            # A kept parse counts the records a reader built since it was counted.
            for key, entry in retained.items():
                retained[key] = entry = _with_built_records(entry)
                retained_total += entry.retained_bytes
            replacements[layer] = (retained, kept)
        for layer, (replacement, kept) in replacements.items():
            evicted = len(self._layers[layer]) - kept
            if evicted:
                _record_metric(
                    transaction,
                    "preparedInputCacheEvictionCount",
                    evicted,
                )
            self._layers[layer] = replacement
        if retention is None:
            self._drawing_inputs = {}
        else:
            drawing_inputs = dict(self._drawing_inputs)
            drawing_inputs[retention.drawing] = {
                layer: frozenset(transaction.used[layer])
                for layer in self._layers
                if layer != _RENDER_STAGE_LAYER
            }
            # Only keys still stored: an evicted entry leaves its drawing's set.
            stored = {
                drawing: {
                    layer: frozenset(key for key in keys if key in self._layers[layer])
                    for layer, keys in inputs.items()
                }
                for drawing, inputs in drawing_inputs.items()
            }
            self._drawing_inputs = {
                drawing: inputs for drawing, inputs in stored.items() if any(inputs.values())
            }
        self._retained_total = retained_total
        self._held_identities = frozenset(held)
        self._set_retained_metric(transaction)


def _new_cache_epoch() -> str | None:
    """A random epoch per cache, or ``None`` without a random source (never a time or id seed)."""

    try:
        return secrets.token_hex(8)
    except (NotImplementedError, OSError):
        return None


@dataclass(frozen=True)
class _KeyFacts:
    """What one walk of a render-stage key finds: the resource identities it
    names (their removal evicts it) and whether it takes a resolved record."""

    resource_identities: frozenset[PreparedResourceIdentity]
    names_record: bool


class RenderStageKey(tuple[Hashable, ...]):
    """A render-stage key: equal to, and hashed like, the plain tuple; it walks
    itself once (``_key_facts``), so a key that takes another stage's result
    reads that stage's facts instead of walking its key again."""

    facts: _KeyFacts | None

    def __new__(cls, items: Iterable[Hashable]) -> RenderStageKey:
        key = super().__new__(cls, items)
        key.facts = None
        return key


def _key_facts(key: Hashable) -> _KeyFacts:
    """Walk ``key`` once: a ``RenderStageKey`` keeps its facts, and a stage key
    nested in it (another stage's result it takes) gives its own."""

    if type(key) is RenderStageKey and key.facts is not None:
        return key.facts
    identities: set[PreparedResourceIdentity] = set()
    names_record = False
    # Each item with whether it is reached through tuples outside an identity:
    # only there does an identity count as one the key takes itself.
    pending: list[tuple[object, bool]] = [(key, True)]
    while pending:
        item, own = pending.pop()
        if isinstance(item, PreparedResourceIdentity):
            identities.add(item)
        elif type(item) is RenderStageKey and item is not key:
            nested = _key_facts(item)
            identities.update(nested.resource_identities)
            # Reached outside an identity, its own record names count here too.
            names_record = names_record or (own and nested.names_record)
        elif isinstance(item, tuple):
            if own and len(item) == 2 and item[0] == "identity":
                identity = item[1]
                if isinstance(identity, tuple) and identity and identity[0] == RECORD_IDENTITY_TAG:
                    names_record = True
                pending.append((identity, False))
            else:
                pending.extend((child, own) for child in item)
        elif isinstance(item, (list, frozenset)):
            pending.extend((child, False) for child in item)
    facts = _KeyFacts(frozenset(identities), names_record)
    if type(key) is RenderStageKey:
        key.facts = facts
    return facts


def _key_resource_identities(key: Hashable) -> frozenset[PreparedResourceIdentity]:
    """Collect the resource identities a key names, so their removal evicts it."""

    return _key_facts(key).resource_identities


def key_names_record(key: Hashable) -> bool:
    """Whether a render-stage key takes a resolved record itself.

    A stage result a key takes (another stage's key, or a field of one) does
    not count: that stage read the record, this one reads its result.
    """

    return _key_facts(key).names_record


def mark_record_touched(transaction: _PreparedCacheTransaction) -> None:
    """A render stage that may read a record built: the commit checks owners in full (O-2)."""

    transaction.record_touched = True


def cancel_checkpoint() -> None:
    """Stop here when the Worker's requests are canceled; outside a transaction, nothing.

    Call it only between builds whose state is local, before any module-level
    write of the current build: the ``KeyboardInterrupt`` it raises unwinds to
    the transaction's rollback, which keeps no build it stopped.
    """

    transaction = _ACTIVE_PREPARED_TRANSACTION.get()
    if transaction is not None:
        transaction.cache.check_cancel()


def active_render_stage_transaction() -> _PreparedCacheTransaction | None:
    """Return the active transaction for ``gbdraw.render_stages``, if any."""

    return _ACTIVE_PREPARED_TRANSACTION.get()


def lookup_render_stage(
    transaction: _PreparedCacheTransaction,
    key: Hashable,
) -> _PreparedCacheEntry | None:
    """Return the render-stage entry stored under ``key``, if any."""

    return transaction.cache.lookup_render_stage(key, transaction)


def render_stage_build(
    transaction: _PreparedCacheTransaction,
    key: Hashable,
) -> tuple[str, int] | None:
    """Return the cache epoch and build number of the render stage stored under ``key``."""

    return transaction.cache.render_stage_build(key, transaction)


def store_render_stage(
    transaction: _PreparedCacheTransaction,
    key: Hashable,
    value: object,
    inner_keys: frozenset[Hashable],
) -> None:
    """Stage one render-stage result for publication at commit."""

    transaction.cache.store_render_stage(key, value, inner_keys, transaction)


def get_or_build_parsed_source(
    key: Hashable,
    resource_identities: frozenset[PreparedResourceIdentity],
    builder: Callable[[], Any],
    *,
    publish: Callable[[Any], bool] | None = None,
) -> Any:
    """Get or transactionally stage one parsed biological source."""

    transaction = _ACTIVE_PREPARED_TRANSACTION.get()
    if transaction is None:
        return builder()
    return transaction.cache.get_or_build(
        "parsed",
        key,
        resource_identities,
        builder,
        publish=publish,
    )


def get_or_build_decoded_resource(
    source: str | Path,
    key: Hashable,
    builder: Callable[[], Any],
) -> Any:
    """Reuse one decoded immutable value while its Worker resource is unchanged.

    The value depends only on the resource bytes and ``key`` (the decoder), so it is found by the resource's content
    token and size, not by its resource id: a Session's saved request and the Web compile name the same comparison
    table by different ids, and a sequence read after a Load serves the Generate after it.
    """

    transaction = _ACTIVE_PREPARED_TRANSACTION.get()
    identity = prepared_resource_identity(source)
    if transaction is None or identity is None:
        return builder()
    value = transaction.cache.get_or_build(
        "decoded",
        (identity.cache_token, identity.size, key),
        frozenset({identity}),
        builder,
    )
    return register_prepared_resource_value(value, source, key)


def get_or_build_resolved_records(
    key: Hashable,
    resource_identities: frozenset[PreparedResourceIdentity],
    builder: Callable[[], Any],
) -> Any:
    """Get or transactionally stage one resolved record collection."""

    transaction = _ACTIVE_PREPARED_TRANSACTION.get()
    if transaction is None:
        return builder()
    value = transaction.cache.get_or_build(
        "resolved",
        key,
        resource_identities,
        builder,
    )
    return value


__all__ = ["ResolvedFeatureInputs"]
