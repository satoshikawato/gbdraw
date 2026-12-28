from __future__ import annotations

import copy
import hashlib
import re
from collections.abc import Collection, Iterable, Iterator, Sequence
from xml.sax.saxutils import escape
from typing import TYPE_CHECKING, Literal, NamedTuple, TypedDict, TypeVar

from Bio.Seq import Seq, SequenceDataAbstractBaseClass
from Bio.SeqFeature import CompoundLocation, ExactPosition, Location, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.core.sequence_spans import sequence_spans
from gbdraw.core.text import parse_mixed_content_text

if TYPE_CHECKING:
    import numpy as np
    from numpy.typing import NDArray


_COORD_BASE_KEY = "gbdraw_coord_base"
_COORD_STEP_KEY = "gbdraw_coord_step"
_SOURCE_FEATURE_INDEX_ATTR = "_gbdraw_source_feature_index"
_SOURCE_FEATURE_LOCATION_ATTR = "_gbdraw_source_feature_location"
_SOURCE_FEATURE_HASH_ATTR = "_gbdraw_source_feature_hash"
_SourceBase = TypeVar("_SourceBase", int, "NDArray[np.int64]")


RecordSourceKind = Literal["genbank", "gff_fasta", "fasta", "memory"]
RECORD_ORIGIN_ANNOTATION = "gbdraw_record_origin"


# A named tuple: every record a reader returns holds one, so it is built as cheaply as a value can be (OV-4327 review
# r2, fix round 3C); immutable, and a copy of it is itself.
class RecordOrigin(NamedTuple):
    """Where the request planner read a planned record from, kept on the record (``RECORD_ORIGIN_ANNOTATION``).

    Only the planner writes it, on each record it finishes (``record_planning._keep_record_origin``).
    ``content`` is the record's :class:`RecordContent` then: the origin holds only while the record still has that
    content (:func:`held_record_origin`), so a copy of the record keeps it and an edit ends it. An origin that names
    no file (``source_paths`` empty) and no window (``window_of`` None) is read only for the record's names and its
    place in its source, so its content covers the names and the sequence (``features=False``): an edit of its
    features or annotations keeps it, and the record draws and is saved as edited (OV-4327 review r3). An origin
    with a file or a window covers the features too, since its readers write the file's bytes or the source's
    window in place of the record (``ResolvedRecordProvenance.origin``, OV-4327 review r4).
    ``window_of`` is the key of the record whose window the record draws (D-01).
    """

    content: RecordContent
    source_kind: RecordSourceKind
    source_paths: tuple[str, ...]
    source_record_index: int
    source_record_count: int
    source_record_id: str
    source_record_id_unique: bool
    window_of: str | None = None
    # The length of every record of the source, each uncropped: the genome a source file is (OV-3143).
    source_file_length: int | None = None
    # The ID of every record of the source, in source order: the records a depth file given for it may name.
    source_record_ids: tuple[str, ...] = ()
    # What the record was read from, when the planner turned, cut or fitted what it was given: the content of that
    # record as given (the first plan's, for a record planned from a planned record). ``None``: the record is the
    # record it was read from. The planner states it (``ResolvedRecordProvenance.read_from``), so no reader infers it
    # from the coordinate map (``gbdraw.api.requests.windows_of_one_record``). Read by :meth:`read_from_of`.
    read_from: RecordContent | None = None
    # The record's content with its features when the planner stated ``read_from``, where ``content`` covers no
    # features: the statement holds only while the record is unchanged since that planning (:meth:`read_from_of`).
    planned: RecordContent | None = None

    def read_from_of(self, record: SeqRecord) -> RecordContent | None:
        """What the planner read ``record``, the record holding this origin (:func:`held_record_origin`), from
        (``read_from``), while ``record`` is unchanged since that planning, its features too; else ``None``: the
        record is read as it is now. So a record edited after its plan turned, cut or fitted it is a record of its
        own, as the same edit on a record its plan left as given is (OV-4924 review r6)."""

        if self.read_from is None or self.planned is None or self.planned.holds_for(record):
            return self.read_from
        return None

    # A copy of a record keeps its origin itself: the origin holds only values that cannot change, so a drawing that
    # copies k records of an N-record file copies no list of N IDs (OV-4327 review r3).
    def __copy__(self) -> RecordOrigin:
        return self

    def __deepcopy__(self, memo: dict[int, object]) -> RecordOrigin:
        return self


def held_record_origin(record: SeqRecord) -> RecordOrigin | None:
    """Where the planner read ``record`` from, while ``record`` is unchanged since; else ``None`` (OV-2923)."""

    origin = (getattr(record, "annotations", None) or {}).get(RECORD_ORIGIN_ANNOTATION)
    if isinstance(origin, RecordOrigin) and origin.content.holds_for(record):
        return origin
    return None


def held_window_origin(record: SeqRecord) -> RecordOrigin | None:
    """The planner's origin of ``record`` when it names the record whose window ``record`` draws (``window_of``) and
    still holds; else ``None`` (D-01). The held origin is the one owner of this answer for a record given again: an
    edited window is a record of its own, whatever ``WINDOW_OF_ANNOTATION`` it still carries. Only an origin that
    names a window is compared with the record, so a record that is no window reads no content."""

    origin = stated_window_origin(record)
    return origin if origin is not None and origin.content.holds_for(record) else None


def stated_window_origin(record: SeqRecord) -> RecordOrigin | None:
    """The planner's origin of ``record`` when it names the record whose window ``record`` draws (``window_of``),
    whether or not it still holds (:func:`held_window_origin` reads that): it reads no content."""

    origin = (getattr(record, "annotations", None) or {}).get(RECORD_ORIGIN_ANNOTATION)
    return origin if isinstance(origin, RecordOrigin) and origin.window_of is not None else None


def input_record_ids(records: Sequence[SeqRecord]) -> tuple[str, ...]:
    """The ID of every record of the input files of ``records``, drawn or not, in input order and once each: the
    records of each record's source (its held origin), and the record itself (a record without one is its own
    input)."""

    ids: list[str] = []
    sources: set[int] = set()  # the ID tuples taken: records of one file share one (k drawn records cost N, not k x N)
    for record in records:
        origin = held_record_origin(record)
        if origin is not None and id(origin.source_record_ids) not in sources:
            sources.add(id(origin.source_record_ids))
            ids.extend(origin.source_record_ids)
        ids.append(str(record.id))
    return tuple(dict.fromkeys(ids))


class RecordContent:
    """What ``record`` draws at one moment: its names, sequence, features and annotations other than gbdraw's own.

    Its :attr:`digest` (:func:`record_content_digest`) is read only when a reader asks for it. The text is taken
    at once, as a digest of the names, features and annotations, so a content holds no copy of them (OV-4327 review
    r2); with ``features=False`` there is no text (the origin of a record that names no file and no window): the
    content is the names and the sequence. The names are held as they are, since they cannot change, so a content of them hashes
    nothing until its digest is read and adds no object to its record (OV-4327 fix round 3C). A sequence
    that cannot change (a ``Seq`` over bytes or over its input file) is held, not read, so a record planned or cut and
    never compared reads no base for it. Two contents of the same held sequence with the same names and
    text are the same (:meth:`same_as`) without a read; any others compare their digests. Qualifiers are read
    in their order: a copy keeps it, and a reordering that draws alike only ends an origin, which is safe.
    """

    __slots__ = ("_id", "_name", "_description", "_text", "_seq", "_digest")

    def __init__(self, record: SeqRecord, *, features: bool = True) -> None:
        self._id: object = record.id
        self._name: object = record.name
        self._description: object = record.description
        self._text: bytes | None = None  # the digest of the names, features and annotations; None without features
        if features:
            text = self._names_text()
            annotations = getattr(record, "annotations", None) or {}
            for feature in record.features:
                text.update(f"\0{feature.type}\0{feature.location}\0{feature.qualifiers!r}".encode())
            for key in sorted(annotations):
                if not str(key).startswith("gbdraw_"):
                    text.update(f"\0{key}\0{annotations[key]}".encode())
            self._text = text.digest()
        seq = record.seq
        data = getattr(seq, "_data", None)
        # Bytes are always defined; an undefined sequence is a sequence data class whose ``defined`` is false.
        held = isinstance(seq, Seq) and (
            isinstance(data, bytes) or isinstance(data, SequenceDataAbstractBaseClass) and seq.defined
        )
        self._seq = seq if held else None
        self._digest = None if self._seq is not None else self._hash(seq)

    def _hash(self, seq: object) -> str:
        text = self._text if self._text is not None else self._names_text().digest()
        digest = hashlib.blake2b(text, digest_size=16)
        for span in sequence_spans(seq):  # a span at a time: the digest holds no copy of the sequence
            digest.update(span)
        return digest.hexdigest()

    @property
    def digest(self) -> str:
        """The digest of the content: two records with one digest draw alike."""

        if self._digest is None:
            self._digest = self._hash(self._seq)
        return self._digest

    @property
    def reads_features(self) -> bool:
        """Whether this content covers the record's features and annotations, not only its names and sequence."""

        return self._text is not None

    def holds_for(self, record: SeqRecord) -> bool:
        """Whether ``record`` still has this content, read as this content was (with or without its features)."""

        return self.same_as(RecordContent(record, features=self.reads_features))

    def same_as(self, other: RecordContent) -> bool:
        """Whether ``other`` is this content: the same held sequence, names and text, else the same digest. Other
        names, or another text when both have one, give another digest: no sequence is read for them."""

        if self._names() != other._names() or (
            self._text is not None and other._text is not None and self._text != other._text
        ):
            return False
        if (self._seq is not None and other._seq is not None and self._seq._data is other._seq._data
                and self._text == other._text and self._id == other._id and self._name == other._name
                and self._description == other._description):
            return True
        return self.digest == other.digest

    def _names(self) -> str:
        """The record's ID, name and description, as the digest reads them."""

        return f"{self._id}\0{self._name}\0{self._description}\0"

    def _names_text(self) -> hashlib.blake2b:
        """The digest the text starts from: the record's ID, name and description."""

        return hashlib.blake2b(self._names().encode(), digest_size=16)

    def __eq__(self, other: object) -> bool:
        return isinstance(other, RecordContent) and self.same_as(other)

    def __hash__(self) -> int:
        return hash(self.digest)

    def __copy__(self) -> RecordContent:
        return self  # it holds only names, bytes and a sequence, none of which can change

    def __deepcopy__(self, memo: dict[int, object]) -> RecordContent:
        return self


def record_content_digest(record: SeqRecord) -> str:
    """A digest of what ``record`` draws now (:class:`RecordContent`)."""

    return RecordContent(record).digest


class _SourceFeatureAnchorProfile(NamedTuple):
    precision: str
    operator: str
    part_order: str
    strand: str


class _CarriedSourceLocation(NamedTuple):
    """The source location facts a transformation carried onto a feature (``_copy_source_feature_identity``).

    They hold for the location object they were carried onto: a feature moved since (its location replaced)
    is a feature at its new place, whose facts come from that place (OV-3142).
    """

    location: object
    parts: tuple[tuple[int, int, int | None], ...]
    anchor_profile: _SourceFeatureAnchorProfile


class _SourceFeatureHashStamp(NamedTuple):
    """The source hash of a feature, computed once for the record it was loaded in, and the biological feature ID
    the source feature catalog gave it then (``SourceFeatureCatalog.biological_feature_ids``).

    The hash also depends on the feature's type and location, so the stamp keeps
    the type and the location object it was computed for; a reader accepts it
    only for that same type and location object.
    """

    record_id: str | None
    feature_type: str
    location: object
    feature_hash: str
    biological_feature_id: str


def _iter_source_features(features: Iterable[SeqFeature] | None) -> Iterator[SeqFeature]:
    """Yield top-level and nested source features in their original order."""
    for feature in features or ():
        yield feature
        yield from _iter_source_features(getattr(feature, "sub_features", None))


def _feature_source_index_map(features: Iterable[SeqFeature] | None) -> dict[int, int]:
    """The source feature index of each feature, nested ones too, keyed by ``id(feature)``: the one owner of it.

    A feature a transformation copied from its source carries its index there (``_copy_source_feature_identity``).
    Every other feature takes the next index after the largest carried one, in source order, and so does a
    feature whose carried index an earlier feature already holds (a copy of a cut feature, which ``_holder_of``
    makes a feature added at its place): no carried index can be taken twice (OV-3141). A record no transformation touched carries none, so its features take their
    source-order ordinals.
    """
    flat = list(_iter_source_features(features))
    carried = [_source_feature_index(feature) for feature in flat]
    following = max((index for index in carried if index is not None), default=-1) + 1
    indexes: dict[int, int] = {}
    taken: set[int] = set()
    for feature, index in zip(flat, carried, strict=True):
        if index is None or index in taken:
            index, following = following, following + 1
        taken.add(index)
        indexes[id(feature)] = index
    return indexes


def _holder_of(feature: SeqFeature, index: int, cut: Collection[int]) -> SeqFeature:
    """``feature`` of a crop as the holder of ``index``, the source feature index ``_feature_source_index_map`` gave
    it, when the crop cut a feature with that index (``cut``, the crop's ``WindowSource.cut_indexes``).

    A feature that carries another index (a copy of a cut feature whose index an earlier feature holds, OV-3247), or
    an index the crop did not cut (a feature copied from another crop of its source, OV-3256), is a feature added at
    its place: a shallow copy that carries no source identity (index, source location facts, source hash), so every
    reader reads it from its place, as the replay of its saved Session does.
    """

    carried = _source_feature_index(feature)
    if carried is None or (carried == index and carried in cut):
        return feature
    added = copy.copy(feature)
    for name in (_SOURCE_FEATURE_INDEX_ATTR, _SOURCE_FEATURE_LOCATION_ATTR, _SOURCE_FEATURE_HASH_ATTR):
        added.__dict__.pop(name, None)
    return added


def _source_feature_index(feature: object) -> int | None:
    """Return a pre-transform source ordinal attached to a feature, if any."""

    try:
        index = int(getattr(feature, _SOURCE_FEATURE_INDEX_ATTR))
    except (AttributeError, TypeError, ValueError):
        return None
    return index if index >= 0 else None


def _same_location(location: object, other: object) -> bool:
    """Whether two feature locations are one place, as a GenBank file writes it: the one rule for whether a feature
    moved since its source facts were carried onto it (``_carried_source_location``), live and when a Session writes
    an edited crop (``session_request_codec._with_crop_edits``). A location replaced by an equal one has not moved."""

    return location is other or str(location) == str(other)


def _carried_source_location(feature: object) -> _CarriedSourceLocation | None:
    """The source location facts carried onto ``feature``, while it is at the location they were carried onto."""

    carried = getattr(feature, _SOURCE_FEATURE_LOCATION_ATTR, None)
    if not isinstance(carried, _CarriedSourceLocation):
        return None
    return carried if _same_location(carried.location, getattr(feature, "location", None)) else None


def _source_feature_location_parts(
    feature: object,
) -> tuple[tuple[int, int, int | None], ...] | None:
    """Return pre-transform biological location parts, if carried for the feature's location."""

    carried = _carried_source_location(feature)
    return None if carried is None else carried.parts or None


def _location_anchor_profile(
    location: object,
    *,
    coord_step: int,
) -> _SourceFeatureAnchorProfile:
    """Normalize only source-location facts needed by Web anchor resolution."""

    raw_parts = list(getattr(location, "parts", None) or [location])
    parts = [part for part in raw_parts if part is not None]
    exact = bool(parts) and all(
        isinstance(getattr(part, "start", None), ExactPosition)
        and isinstance(getattr(part, "end", None), ExactPosition)
        for part in parts
    )
    if len(parts) == 1:
        operator = "single"
    else:
        raw_operator = str(getattr(location, "operator", "") or "")
        operator = raw_operator if raw_operator in {"join", "order"} else "unknown"

    direction = 1 if int(coord_step) >= 0 else -1
    strands = [
        int(part.strand) * direction if getattr(part, "strand", None) in {-1, 1} else None
        for part in parts
    ]
    if strands and all(strand == 1 for strand in strands):
        strand = "+"
    elif strands and all(strand == -1 for strand in strands):
        strand = "-"
    elif strands and all(strand is None for strand in strands):
        strand = "unstranded"
    else:
        strand = "mixed"

    if operator == "single" and strand in {"+", "-"}:
        part_order = "biological"
    elif operator == "single" and strand == "unstranded":
        part_order = "source-forward"
    elif operator == "join" and strand in {"+", "-"}:
        part_order = "biological"
    elif operator == "join" and strand == "unstranded":
        part_order = "source-forward"
    else:
        part_order = "ambiguous"

    return _SourceFeatureAnchorProfile(
        precision="exact" if exact else "fuzzy",
        operator=operator,
        part_order=part_order,
        strand=strand,
    )


def _source_feature_anchor_profile(
    feature: object,
    *,
    coord_step: int = 1,
) -> _SourceFeatureAnchorProfile:
    """Return pre-transform source facts, computing them before first copy."""

    carried = _carried_source_location(feature)
    if carried is not None:
        return carried.anchor_profile
    return _location_anchor_profile(
        getattr(feature, "location", None),
        coord_step=coord_step,
    )


def _stamp_source_feature_hash(
    feature: object, record_id: str | None, feature_hash: str | None, biological_feature_id: str | None,
) -> None:
    """Store the source hash computed when the feature's source was loaded, with its biological feature ID; a
    feature without them (no source parts) keeps no stamp."""

    if feature_hash is None or biological_feature_id is None:
        if hasattr(feature, _SOURCE_FEATURE_HASH_ATTR):
            delattr(feature, _SOURCE_FEATURE_HASH_ATTR)
        return
    setattr(
        feature,
        _SOURCE_FEATURE_HASH_ATTR,
        _SourceFeatureHashStamp(
            record_id, str(getattr(feature, "type", "") or ""), getattr(feature, "location", None), feature_hash,
            biological_feature_id,
        ),
    )


def _feature_hash_stamp(feature: object) -> _SourceFeatureHashStamp | None:
    """The stamp when it was computed for the feature's current type and location object."""

    stamp = getattr(feature, _SOURCE_FEATURE_HASH_ATTR, None)
    if (
        isinstance(stamp, _SourceFeatureHashStamp)
        and stamp.feature_type == str(getattr(feature, "type", "") or "")
        and stamp.location is getattr(feature, "location", None)
    ):
        return stamp
    return None


def _stamped_source_feature_hash(feature: object, record_id: str | None) -> str | None:
    """The stored source hash when it was computed for ``record_id`` and the feature as it is, else None."""

    stamp = _feature_hash_stamp(feature)
    return stamp.feature_hash if stamp is not None and stamp.record_id == record_id else None


def _stamped_biological_feature_id(feature: object, record_id: str | None) -> str | None:
    """The biological feature ID the source feature catalog gave the feature when its source was loaded, when the
    stamp holds for ``record_id`` and the feature as it is, else None."""

    stamp = _feature_hash_stamp(feature)
    return stamp.biological_feature_id if stamp is not None and stamp.record_id == record_id else None


def _mapped_feature_location_parts(
    feature: object,
    *,
    coord_base: int,
    coord_step: int,
    period: int | None,
) -> tuple[tuple[int, int, int | None], ...]:
    """Map a feature's current parts into its biological source coordinates.

    ``period`` is the source length of a record across the origin (:func:`_source_period`): a part there that runs
    across the source's origin maps to two parts, split there in biological order (:func:`_source_intervals`).
    """

    location = getattr(feature, "location", None)
    raw_parts = list(getattr(location, "parts", None) or [location])
    parts: list[tuple[int, int, int | None]] = []
    for part in raw_parts:
        if part is None:
            continue
        try:
            intervals = _source_intervals(int(part.start), int(part.end), coord_base, coord_step, period)
        except (AttributeError, TypeError, ValueError):
            continue
        strand = getattr(part, "strand", None)
        if strand in {-1, 1}:
            strand = int(strand) * (1 if int(coord_step) >= 0 else -1)
        else:
            strand = None
        parts.extend((start, end, strand) for start, end in (intervals[::-1] if strand == -1 else intervals))
    return tuple(parts)


def _copy_source_feature_identity(
    source: object,
    target: object,
    *,
    index: int,
    coord_base: int,
    coord_step: int,
    period: int | None,
) -> None:
    """Carry source feature index, biological parts and source hash across a transformation.

    ``index`` is the source's source feature index, as ``_feature_source_index_map`` gives it; ``coord_base``,
    ``coord_step`` and ``period`` are the coordinate map of the source's record (``_source_period``).
    """

    setattr(target, _SOURCE_FEATURE_INDEX_ATTR, int(index))
    _carry_source_location(source, target, coord_base=coord_base, coord_step=coord_step, period=period)
    stamp = _feature_hash_stamp(source)
    if stamp is not None:
        _stamp_source_feature_hash(target, stamp.record_id, stamp.feature_hash, stamp.biological_feature_id)


def _carry_source_location(
    source: object, target: object, *, coord_base: int, coord_step: int, period: int | None
) -> None:
    """Carry ``source``'s source location facts onto ``target``'s location; ``source`` maps through
    ``coord_base``, ``coord_step`` and ``period`` when it carries none for its own location."""

    carried = _carried_source_location(source)
    setattr(target, _SOURCE_FEATURE_LOCATION_ATTR, _CarriedSourceLocation(
        getattr(target, "location", None),
        _source_location_parts(source, coord_base=coord_base, coord_step=coord_step, period=period),
        carried.anchor_profile if carried is not None else _location_anchor_profile(
            getattr(source, "location", None), coord_step=coord_step,
        ),
    ))


def _source_location_parts(
    feature: object, *, coord_base: int, coord_step: int, period: int | None
) -> tuple[tuple[int, int, int | None], ...]:
    """The source parts ``feature`` stands for: those carried for its location, else its location mapped through
    ``coord_base``, ``coord_step`` and ``period`` (its record's coordinate map). A transformation carries them onto
    each copy of ``feature`` (``_carry_source_location``), so a copy carries ``feature``'s parts while it stays at
    the place it was copied to, and the parts of its own place once its location was settled
    (``_settle_source_location``)."""

    carried = _carried_source_location(feature)
    if carried is not None:
        return carried.parts
    return _mapped_feature_location_parts(feature, coord_base=coord_base, coord_step=coord_step, period=period)


def _settle_source_location(feature: object, record: object) -> None:
    """Carry the source location facts of a feature moved or added since its record's transformation onto its
    location, read through the record's coordinate map, so every later reader reads the facts of its place."""

    coord_base, coord_step = _read_coord_map(record)
    if (coord_base, coord_step) != (1, 1) and _carried_source_location(feature) is None:
        _carry_source_location(
            feature, feature, coord_base=coord_base, coord_step=coord_step, period=_source_period(record)
        )


# A drawn unit that is one of several windows of a record carries that record's key here (D-01); the unit's own key
# is ``gbdraw_record_key``.
WINDOW_OF_ANNOTATION = "gbdraw_window_of"

# The span of its record a drawn unit with a window shows, as ``(start, end)``; ``start > end`` runs across the
# origin. A comparisons table names a window by it.
WINDOW_SPAN_ANNOTATION = "gbdraw_window_span"


def record_window_span(record: object) -> tuple[int, int] | None:
    """The span of its record ``record`` draws as a window, or ``None`` for a record drawn whole."""

    span = (getattr(record, "annotations", None) or {}).get(WINDOW_SPAN_ANNOTATION)
    return None if span is None else (int(span[0]), int(span[1]))


def record_identity_key(record: object) -> str | None:
    """The key of the record ``record`` draws: the record's own, also for a unit that is one of its windows.

    Feature instances and same-record evidence (which drawn units draw one record) read this key; feature edits and
    feature-identity annotations bind by the key the caller gave the input (``given_record_key``), which the Session
    writer maps to the key it writes the record with. The placement of a drawn unit reads ``gbdraw_record_key``.
    """

    annotations = getattr(record, "annotations", None) or {}
    key = annotations.get(WINDOW_OF_ANNOTATION) or annotations.get("gbdraw_record_key")
    return None if key is None else str(key)


def is_window_of(record: object, record_key: str) -> bool:
    """Whether ``record`` is a drawn unit that is one of several windows of the record ``record_key``."""

    return (getattr(record, "annotations", None) or {}).get(WINDOW_OF_ANNOTATION) == record_key


def _read_coord_map(record: object) -> tuple[int, int]:
    annotations = getattr(record, "annotations", None) or {}
    try:
        base = int(annotations.get(_COORD_BASE_KEY, 1))
    except (TypeError, ValueError):
        base = 1
    try:
        step = int(annotations.get(_COORD_STEP_KEY, 1))
    except (TypeError, ValueError):
        step = 1
    if step == 0:
        step = 1
    return base, (1 if step > 0 else -1)


def _wrap_source_base(value: int, period: int | None) -> int:
    """The source base ``value`` names on a circle of ``period`` bases (``value`` itself without a period)."""

    return value if period is None else (value - 1) % period + 1


def _source_period(record: object) -> int | None:
    """The source length by which the map of a crop across the origin wraps its bases, else ``None`` (D-28).

    A crop across the origin of a circular record maps its bases past the
    source end round to its start: ``source = wrap(base + step * local)``. Any
    other record maps every base inside 1..length, so it has no period.
    """

    annotations = getattr(record, "annotations", None) or {}
    length = annotations.get("gbdraw_source_length")
    sequence = getattr(record, "seq", None)
    if not isinstance(length, int) or sequence is None or not len(sequence):
        return None
    base, step = _read_coord_map(record)
    last = base + step * (len(sequence) - 1)
    return None if 1 <= last <= length else length


def _source_to_local_index(
    source: _SourceBase, coord_base: int, coord_step: int
) -> _SourceBase:
    """Return the 0-based local index of a 1-based source base.

    This inverts the record coordinate map ``source = base + step * local``.
    A numpy integer array of source bases is mapped elementwise. The result is
    outside ``0..len(record) - 1`` when the base is outside a cropped record.
    """

    return (source - coord_base) * coord_step


def _record_source_start(record: SeqRecord) -> int:
    """The 1-based source position of a record's first base on its source strand.

    It is where the record's search frame starts (PD-OI-073): the crop start of
    a cropped record, also after a reverse complement, and 1 for a whole record.
    """

    return _wrap_source_base(_record_frame_base(record), _source_period(record))


def _drawn_source_span(record: SeqRecord) -> tuple[int, int]:
    """The source bases a record draws, 1-based and inclusive, in source order.

    The span of a crop across the origin (D-28) starts after it ends; any other
    record's span is ordered (a reverse complement does not change it). The
    one reader of a drawn record's span from its coordinate map.
    """

    length = len(record.seq)
    period = _source_period(record)
    if period is not None:
        first = _record_source_start(record)
        return first, _wrap_source_base(first + length - 1, period)
    base, step = _read_coord_map(record)
    return (base, base + length - 1) if step > 0 else (base - length + 1, base)


def _record_frame_base(record: SeqRecord) -> int:
    """The coordinate of a record's first base on its source strand, on the axis of its coordinate map.

    It is :func:`_record_source_start` before the wrap: on a crop across the
    origin it may lie past the source end or before 1, where the map's other
    coordinates lie, so a search-frame position ``p`` is ``base + p - 1`` there.
    """

    coord_base, coord_step = _read_coord_map(record)
    return coord_base if coord_step == 1 else coord_base - len(record.seq) + 1


def _write_coord_map(record: SeqRecord, *, base: int, step: int) -> None:
    if getattr(record, "annotations", None) is None:
        record.annotations = {}
    record.annotations[_COORD_BASE_KEY] = int(base)
    record.annotations[_COORD_STEP_KEY] = 1 if int(step) >= 0 else -1


def _absolute_display_interval(
    start: int,
    end: int,
    coord_base: int,
    coord_step: int,
) -> tuple[int, int]:
    if end <= start:
        coord = coord_base + (coord_step * start)
        return coord - 1, coord
    first_coord = coord_base + (coord_step * start)
    last_coord = coord_base + (coord_step * (end - 1))
    return min(first_coord, last_coord) - 1, max(first_coord, last_coord)


def _source_intervals(
    start: int,
    end: int,
    coord_base: int,
    coord_step: int,
    period: int | None,
) -> tuple[tuple[int, int], ...]:
    """The source intervals (0-based start, end) of the drawn interval ``start..end`` of a unit.

    One interval, or two where a unit across the origin of a circular record (``period``, :func:`_source_period`)
    draws the interval across that origin: the part up to the source end, then the part from its start (D-28).
    """

    low, high = _absolute_display_interval(start, end, coord_base, coord_step)
    if period is None:
        return ((low, high),)
    shift = (low // period) * period
    low, high = low - shift, high - shift
    return ((low, high),) if high <= period else ((low, period), (0, high - period))


class RecordSourceFrame(NamedTuple):
    """Where a record's bases lie in the record it was cut from: its coordinate map (``source = base + step *
    local``, local 0-based, source 1-based) and that source's length. A whole record is ``(1, 1, len(record))``."""

    base: int
    step: Literal[1, -1]
    source_length: int

    def shown(self, length: int) -> tuple[tuple[int, int], ...]:
        """The source intervals (0-based, half-open) of a record of ``length`` bases in this frame: one, or two for a
        crop across the origin of a circular source (:func:`_source_intervals`)."""

        return _source_intervals(0, length, self.base, self.step, self.source_length)

    def local_base(self, source_base: int) -> int:
        """The 1-based base of the record that shows the 1-based source base ``source_base``."""

        return (source_base - self.base) * self.step % self.source_length + 1

    def local_span(self, start: int, end: int) -> tuple[int, int]:
        """The 1-based bases of the record that show the source bases ``start`` and ``end``, in the record's order
        (a reversed frame shows ``end`` first)."""

        first, last = self.local_base(start), self.local_base(end)
        return (first, last) if self.step == 1 else (last, first)

    def source_span(self, start: int, end: int) -> tuple[int, int]:
        """The source bases that the 1-based bases ``start..end`` of the record show, in source order: the inverse
        of :meth:`local_span` (start after end runs across the origin of the source)."""

        first, last = (_wrap_source_base(self.base + self.step * (base - 1), self.source_length) for base in (start, end))
        return (first, last) if self.step == 1 else (last, first)

    def reflected(self, length: int) -> RecordSourceFrame:
        """This frame once a record of ``length`` bases in it is reverse complemented."""

        step: Literal[1, -1] = -1 if self.step == 1 else 1
        return RecordSourceFrame(self.base + self.step * (length - 1), step, self.source_length)


def record_source_frame(record: SeqRecord) -> RecordSourceFrame:
    """``record``'s :class:`RecordSourceFrame`, read from its coordinate map and ``gbdraw_source_length``."""

    base, step = _read_coord_map(record)
    source_length = (getattr(record, "annotations", None) or {}).get("gbdraw_source_length")
    return RecordSourceFrame(
        base, 1 if step > 0 else -1, source_length if isinstance(source_length, int) else len(record)
    )


def region_frame(record: SeqRecord) -> RecordSourceFrame | None:
    """The frame of the coordinates a region of ``record`` names: the coordinates its axis draws, read from the same
    coordinate map (:func:`_read_coord_map`). A record cut from another (a planned window, an ``apply_region_specs``
    crop, a unit given back or edited since) draws the bases of that record, so region 6001-9000 of a record drawing
    5001-15000 is its bases 1001-4000 (OV-4860, OV-4862), and a reversed one reads them in its map's direction.
    ``None`` only when the frame is the identity (a whole record: its map starts at base 1 forward and its source is
    the record itself), whose regions name its own bases. A forward cut from base 1 has a frame too: its regions name
    the same bases, but a feature its edge cuts gives the part it draws. Which record a unit is a window of is
    :func:`held_window_origin` (D-01), not this. The one owner of this answer: region drawing reads it."""

    frame = record_source_frame(record)
    return None if frame == (1, 1, len(record)) else frame


def _part_fits(start: int, end: int, length: int, over_origin: bool) -> bool:
    return 0 <= start and (end <= length or over_origin and start < length and end - start <= length)


def location_fits_record(parts: Iterable[Location], length: int, *, over_origin: bool) -> bool:
    """Whether a location fits in a record of ``length`` bases (OV-3678, OV-3724).

    Each part lies in the record. On a record drawn as a circle (``over_origin``) a part may also start in the
    record and run past its end, covering at most all of it: the GFF3 way to write a span over the origin, which
    :func:`location_over_origin` writes as the join it is; or, the location once reversed (a reversal writes
    ``81..110`` on 100 bp as ``[-10:20]``), every part may start before the origin and end in the record, so a
    reversed record fits as the record it was reversed from (OV-4143). A part that starts outside the record
    otherwise, is longer than it, or runs past the end of a record not drawn as a circle cannot be drawn on it.
    """

    spans = [(int(part.start), int(part.end)) for part in parts]
    return all(_part_fits(start, end, length, over_origin) for start, end in spans) or over_origin and all(
        _part_fits(length - end, length - start, length, True) for start, end in spans
    )


def location_on_one_turn(location: Location, length: int) -> Location:
    """``location``, read round a circle of ``length`` bases from a place up to one turn past its origin (or before
    it), on one turn: a part past the origin moves one turn, and a part across it is split there
    (``_source_intervals``) into the part up to the end and the part from the start, in biological order. The cut
    points at the origin are exact; the part's own ends keep their kind and fuzz. ``location`` itself when every
    part lies on the turn. The inverse of ``gbdraw.io.regions._unwrapped_location``, which reads a crop across the
    origin on two turns.

    It moves any part, so it reads only a place known to lie on two turns (a crop across the origin); a feature's
    location goes through :func:`location_over_origin`, which first checks that it fits."""

    if all(0 <= int(part.start) and int(part.end) <= length for part in location.parts):
        return location
    parts: list[Location] = []
    for part in location.parts:
        start = int(part.start)
        intervals = _source_intervals(start, int(part.end), 1, 1, length)
        # A position plus an offset keeps its kind and fuzz (minus gives a plain int).
        shifted = part if intervals[0][0] == start else part._shift(intervals[0][0] - start)
        if len(intervals) == 1:
            parts.append(shifted)
            continue
        pieces = [
            SimpleLocation(shifted.start, ExactPosition(length), strand=part.strand),
            SimpleLocation(ExactPosition(0), shifted.end + (-length), strand=part.strand),
        ]
        parts.extend(reversed(pieces) if part.strand == -1 else pieces)
    if len(parts) == 1:
        return parts[0]
    return CompoundLocation(parts, operator=getattr(location, "operator", None) or "join")


def location_over_origin(location: Location, length: int) -> Location:
    """A feature's ``location`` on a circular record of ``length`` bases: a part that starts in the record and runs
    past its end (at most one turn) is split at the origin into the part up to the end and the part from the start,
    in biological order, as a GenBank file writes ``join(81..100,1..10)`` for GFF3's ``81..110`` on 100 bp; once
    reversed (``[-10:20]``) alike (:func:`location_on_one_turn`). The cut points at the origin are exact; the part's
    own ends keep their kind and fuzz.

    Only a location that fits the record over its origin (:func:`location_fits_record` with ``over_origin``, as
    written or as reversed) is read so; any other location, one that lies in the record or one that does not fit it,
    is returned as it is, so no reader moves a feature outside its record to a place modulo its length (D-199).

    The one owner of reading a part past a record's origin as its join (OV-3724): crops, the Linear axis, display
    projection, feature density and protein extraction read such a part through it. The feature keeps the location
    as written, and so does a reversal, so selectors, hashes and the Circular drawing, which draws a part by its
    angles in one arc, never see this form."""

    spans = [(int(part.start), int(part.end)) for part in location.parts]
    if all(0 <= start and end <= length for start, end in spans) or not location_fits_record(
        location.parts, length, over_origin=True,
    ):
        return location
    return location_on_one_turn(location, length)


class RecordSourceMetadata(NamedTuple):
    organism: str
    strain: str
    replicon: str | None
    organelle: str | None
    # The record's lineage (GenBank ORGANISM lines), highest taxon first.
    lineage: tuple[str, ...] = ()
    # The source feature's ``chromosome`` qualifier as written ("IV"); ``replicon`` names it ("Chromosome IV").
    chromosome: str | None = None


def infer_record_source_metadata(record: SeqRecord) -> RecordSourceMetadata:
    """Extract source-feature metadata used in definition labels."""
    annotations = getattr(record, "annotations", None) or {}
    organism = str(annotations.get("organism", "") or "").strip()
    taxonomy = annotations.get("taxonomy") or []
    lineage = tuple(word for word in (str(taxon).strip() for taxon in taxonomy) if word)
    strain = ""
    replicon: str | None = None
    organelle: str | None = None
    chromosome: str | None = None

    for feature in getattr(record, "features", []):
        if getattr(feature, "type", None) != "source":
            continue

        qualifiers = getattr(feature, "qualifiers", {}) or {}
        if "organism" in qualifiers and qualifiers["organism"]:
            organism = str(qualifiers["organism"][0]).strip()
        if "isolate" in qualifiers and qualifiers["isolate"]:
            strain = str(qualifiers["isolate"][0]).strip()
        elif "strain" in qualifiers and qualifiers["strain"]:
            strain = str(qualifiers["strain"][0]).strip()

        if "chromosome" in qualifiers and qualifiers["chromosome"]:
            chromosome = str(qualifiers["chromosome"][0]).strip()
            replicon = f"Chromosome {chromosome}"
        elif "plasmid" in qualifiers and qualifiers["plasmid"]:
            replicon = str(qualifiers["plasmid"][0]).strip()

        if "organelle" in qualifiers and qualifiers["organelle"]:
            organelle = str(qualifiers["organelle"][0]).strip()

    return RecordSourceMetadata(
        organism=organism,
        strain=strain,
        replicon=replicon,
        organelle=organelle,
        lineage=lineage,
        chromosome=chromosome,
    )


class OrganismLines(NamedTuple):
    """A record's name as a taxon line and a strain line (text with ``<i>``)."""

    taxon: str
    strain: str


_NON_ORGANISM_NAMES = frozenset(
    {
        "synthetic construct",
        "artificial sequence",
        "unidentified",
        "unidentified organism",
        "unknown",
        "unknown organism",
        "vector",
        "cloning vector",
        "unidentified cloning vector",
        "expression vector",
    }
)
_CANDIDATUS_PREFIX = re.compile(r"(?:candidatus|ca\.)\s+", re.IGNORECASE)
# What a Candidatus name is drawn after: an italic "Ca." (OV-1720); the name is upright.
_CANDIDATUS_MARK = "<i>Ca.</i>"
# A name needs a letter: Bakta writes "." when it was given no organism.
_HAS_LETTER = re.compile(r"[A-Za-z]")
_NON_ORGANISM_START = re.compile(
    r"(?:synthetic|artificial|cloning|expression|shuttle|transformation|binary|gene\s+trap|vector|"
    r"unidentified|unknown|unclassified|uncultured|environmental)\b",
    re.IGNORECASE,
)
_SEQUENCE_WORDS = frozenset(
    {"dna", "rna", "molecule", "vector", "construct", "sequence", "sequences", "episomal", "replicon",
     "transposon", "integron", "plasmid"}
)
# A virus word or an ICTV rank ending at the end of a word or before "-" or "["
# ("virus-associated"), never inside a Latin epithet ("Treponema phagedenis").
_VIRUS_WORD = re.compile(
    r"(?:virus|viruses|viroid|viroids|viriform|satellite|satellites|phage|phages|virinae|viridae|virales|"
    r"viricetes|viricetidae|viricota|viricotina|virineae|virites|virae|vira|viria|virid|virids)(?![a-z])",
    re.IGNORECASE,
)
_VIRUS_ACRONYM = re.compile(r"[A-Z]{0,3}NPV")
_ICTV_GENUS = re.compile(r"[A-Z][a-z]*(?:virus|viroid|viriform|satellite)")
_CELLULAR_LINEAGES = frozenset({"Bacteria", "Archaea", "Eukaryota"})
_VIRUS_LINEAGE = "Viruses"
_HYBRID = re.compile(r"(?:^|\s)[x×](?:\s|$)|×")
_GENUS = re.compile(r"[A-Z][a-z]+")
_BRACKETED_GENUS = re.compile(r"\[([A-Z][a-z]+)\]")
# The nomenclature code of a name, from its record's lineage; "any" when the
# lineage names none (other eukaryotes, or no lineage, as for GFF3 input).
_NomenclatureCode = Literal["zoological", "botanical", "prokaryotic", "any"]
_ANY_CODE: _NomenclatureCode = "any"
# Lineage words that name the code.
_CODE_LINEAGES: dict[str, _NomenclatureCode] = {
    "Bacteria": "prokaryotic", "Archaea": "prokaryotic", "Metazoa": "zoological", "Viridiplantae": "botanical",
    "Fungi": "botanical", "Rhodophyta": "botanical", "Ochrophyta": "botanical",
}
# Endings of names above genus under each code: such a first word is no genus.
# "any" takes every ending, so a name of unknown code stays whole and upright.
# The botanical list holds the ICN order ending (-ales) too, so "Helotiales sp.
# EF0021" stays whole (OV-1834). The division ending -phyta is left out: plant
# and insect genera end in it (Xerophyta, Leucophyta, Symphyta; OV-1835).
_ABOVE_GENUS_ENDINGS: dict[_NomenclatureCode, tuple[str, ...]] = {
    "zoological": ("idae", "inae"),
    "botanical": ("aceae", "ineae", "inae", "idae", "opsida", "phyceae", "mycetes", "mycota", "ales"),
    "prokaryotic": ("aceae", "ales", "ineae", "idae"),
}
_ABOVE_GENUS_ENDINGS[_ANY_CODE] = tuple(dict.fromkeys(e for endings in _ABOVE_GENUS_ENDINGS.values() for e in endings))
_ABOVE_GENUS = {
    code: re.compile(rf"[A-Z][a-z]*(?:{'|'.join(endings)})") for code, endings in _ABOVE_GENUS_ENDINGS.items()
}
# The codes that set names above genus in italics (the ICNP and the ICN; the
# ICZN does not), with the endings that make a placeholder's first word such a
# name ("Lachnospiraceae bacterium A4"); -ota is the ICNP phylum ending.
_ITALIC_ABOVE_GENUS_ENDINGS: dict[_NomenclatureCode, tuple[str, ...]] = {
    "prokaryotic": (*_ABOVE_GENUS_ENDINGS["prokaryotic"], "ota"),
    "botanical": _ABOVE_GENUS_ENDINGS["botanical"],
}
_ITALIC_ABOVE_GENUS = {
    code: re.compile(rf"[A-Z][a-z]*(?:{'|'.join(endings)})") for code, endings in _ITALIC_ABOVE_GENUS_ENDINGS.items()
}
# The word before a placeholder's higher-taxon name ("uncultured Lachnospiraceae bacterium").
_PLACEHOLDER_PREFIX = "uncultured"
# Hybrid signs, kept as the record writes them and upright (ICN Rec. H.3A.2
# allows the letter x); the multiplication sign may also stand joined to the
# next word ("Mentha ×piperita").
_HYBRID_SIGNS = frozenset({"x", "×"})
_JOINED_HYBRID_SIGN = "×"
# A word after a sign that starts a parent of a formula, or a nothogenus: a
# capital or a bracketed genus.
_PARENT_START = re.compile(r"\[?[A-Z]")
# A hyphenated genus (ICN Art. 20.3: Pseudo-nitzschia, Sciuro-hypnum), read only
# under the botanical code: "Legionella-like" and "Gram-positive" start
# placeholders elsewhere. Neither part may be a word of _NOT_EPITHETS.
_HYPHEN_GENUS = re.compile(r"([A-Z][a-z]+)-([a-z]{3,})")
_HYPHEN_GENUS_CODE: _NomenclatureCode = "botanical"
# A letter-hyphen epithet ("w-albus", "c-aureum") is an epithet too.
_EPITHET = re.compile(r"(?:[a-z]-)?[a-z]{2,}(?:-[a-z]+)*")
# The word after a genus that names no species ("Bacillus sp."), and the words
# after a host genus that name none ("(Aphis cf. fabae)").
_UNNAMED_SPECIES = "sp."
_UNNAMED_HOST_WORDS = frozenset({_UNNAMED_SPECIES, "cf."})
# The word that starts NCBI's homonym suffix after "sp." ("Bacillus sp. (in: Bacteria)").
_HOMONYM_START = "(in:"
# The two-word rank of a forma specialis ("Fusarium oxysporum f. sp. lycopersici").
_FORMA_SPECIALIS = "f. sp."
# Characters stripped from a word before it is looked up in a word list.
_WORD_STRIP = "()'\",;"
# Rank words before a Latin infraspecific epithet; upright, part of the taxon line.
_LATIN_RANK_WORDS = frozenset({"subsp.", "subsp", "ssp.", "var.", "subvar.", "f.", "forma", "nothosubsp.", "nothovar."})
# Infrasubspecific ranks and designations: they start the strain line.
_STRAIN_LINE_WORDS = frozenset(
    {"str.", "str", "strain", "substr.", "substr", "serovar", "sv.", "ser.", "serotype", "serogroup", "pv.",
     "pathovar", "bv.", "biovar", "biotype", "genomovar", "gv.", "morphovar", "chemovar", "phagovar", "ecotype",
     "cv.", "cultivar", "type", "subtype", "genotype", "isolate", "breed", "race", "pathotype", "phylotype",
     "ribotype", "morphotype", "variant", "mutant", "assemblage"}
)
_NOT_EPITHETS = frozenset(
    {"sp", "spp", "bacterium", "bacteria", "archaeon", "endosymbiont", "symbiont", "symbiote", "phytoplasma",
     "group", "complex", "clade", "subgroup", "cluster", "lineage", "genomosp", "genosp", "genomospecies",
     "genospecies", "x", "hybrid", "vector", "agent", "organism", "eukaryote", "cyanobacterium",
     "proteobacterium", "of", "and", "like", "cf", "aff", "nr", "gen", "nov", "sect", "subsect", "subgen",
     "environmental", "uncultured", "unidentified", "unclassified", "metagenome", "mixed", "culture", "sequence",
     "plasmid", "chromosome", "segment", "satellite", "virus", "phage", "clone", "oral", "cytoform",
     "genogroup", "form", "incertae", "sedis", "ex", "sensu", "hybrids", "icg", "ectomycorrhiza", "archeaon",
     "subcluster", "from", "in", "on", "at", "near", "with", "the", "for", "by", "to", "taxon", "related",
     "species", "subspecies", "unnamed", "fungal", "fungus", "contaminant", "mycorrhizal", "non"}
    | {word.rstrip(".") for word in _STRAIN_LINE_WORDS}
)
# The last part of a word ("S-endosymbiont") that names an organism kind; the
# Latin words before it name a host.
_ORGANISM_NOUN = re.compile(r"(?:phytoplasma|biont|symbiote|bacterium|archaeon|archaeote|archaeum|parasite)$")
# NCBI status and homonym suffixes ("(SeqCode)", "(nom. nud.)", "(in: starfish)").
_STATUS_SUFFIX = re.compile(r"\((?:SeqCode|nom\. [a-z.]+|nomen [a-z]+|in: [^()]+|ex .*\b\d{4})\)")
_DESIGNATION_PART = re.compile(r"[-_/:=;,()\[\]]+")
# A lowercase word after an unranked epithet ("tomato", "sp."): it ends the taxon there.
_LOWERCASE_WORD = re.compile(r"[a-z]+(?:-[a-z]+)*\.?")
# A strain that is one lowercase word ("pneumoniae") names an epithet, not a boundary.
_LOWERCASE_STRAIN = re.compile(r"[a-z]{3,}")
# The separator of the strain's parts ("K-12; MG1655").
_STRAIN_SEPARATOR = re.compile(r"\s*;\s*")


def _letters(text: str) -> str:
    return re.sub(r"[^0-9a-z]+", "", text.lower())


def _names_strain(tokens: list[str], strain: str) -> int | None:
    """Index of the first word where the name spells the strain, else None.

    Letters and digits only: "So ce 56" is named by "So ce56", "Q6390" by
    "Marseille-Q6390", but "7" is not named by "O157:H7".
    """
    target = _letters(strain)
    if not target:
        return None
    for index, token in enumerate(tokens):
        if target in {_letters(part) for part in _DESIGNATION_PART.split(token) if part}:
            return index
        joined = ""
        for later in tokens[index:]:
            joined += _letters(later)
            if joined == target:
                return index
            if not target.startswith(joined):
                break
    return None


def _strain_line(rest: list[str], strain: str, name_tokens: list[str]) -> str:
    """The words after the taxon, then the strain unless the name holds it (OV-1830)."""
    words = " ".join(rest)
    if not _letters(strain) or _names_strain(name_tokens, strain) is not None:
        return words
    parts = [part for part in _STRAIN_SEPARATOR.split(strain) if part]
    missing = [part for part in parts if _names_strain(name_tokens, part) is None]
    return f"{words} {'; '.join(missing)}".strip()


def _is_epithet(token: str) -> bool:
    # The last part also counts: "funestus-like" is not an epithet.
    last = token.rsplit("-", 1)[-1]
    return bool(_EPITHET.fullmatch(token)) and last not in _NOT_EPITHETS and not _ORGANISM_NOUN.search(last)


def _parenthetical_end(tokens: list[str], start: int) -> int:
    if start >= len(tokens) or not tokens[start].startswith("("):
        return start
    depth = 0
    for end in range(start, len(tokens)):
        depth += tokens[end].count("(") - tokens[end].count(")")
        if depth <= 0:
            return end + 1
    return start


def _name_suffix(words: list[str]) -> str | None:
    """A parenthetical that belongs to the taxon line, as text with ``<i>``.

    NCBI's status suffixes are upright; a host name ("Buchnera aphidicola
    (Aphis fabae)") is italic. Anything else ("(ATCC 35973)") is strain text.
    """
    text = " ".join(words)
    if _STATUS_SUFFIX.fullmatch(text):
        return text
    inner = text[1:-1].split() if text.startswith("(") and text.endswith(")") else []
    if len(inner) >= 2 and _GENUS.fullmatch(inner[0]):
        if _is_epithet(inner[1]):
            return f"(<i>{inner[0]} {inner[1]}</i>{''.join(' ' + word for word in inner[2:])})"
        if inner[1] in _UNNAMED_HOST_WORDS:
            return f"(<i>{inner[0]}</i> {' '.join(inner[1:])})"
    return None


def _nomenclature_code(lineage: tuple[str, ...]) -> _NomenclatureCode:
    return next((_CODE_LINEAGES[word] for word in lineage if word in _CODE_LINEAGES), _ANY_CODE)


def _taxon_words(tokens: list[str], strain_at: int, code: _NomenclatureCode) -> tuple[list[str], int] | None:
    """The taxon line's parts and the number of words they take, or None to keep the name whole.

    The taxon is a genus, then "sp." or a species epithet, then Latin
    infraspecific ranks (subsp., var., f., f. sp.) or one unranked zoological
    epithet, then NCBI's status or host suffixes.
    """
    bracketed = _BRACKETED_GENUS.fullmatch(tokens[0])
    genus = bracketed.group(1) if bracketed else tokens[0]
    hyphen = _HYPHEN_GENUS.fullmatch(genus) if code == _HYPHEN_GENUS_CODE else None
    if (
        not (bracketed or _GENUS.fullmatch(genus) or (hyphen and not {hyphen.group(1).lower(), hyphen.group(2)} & _NOT_EPITHETS))
        or _ABOVE_GENUS[code].fullmatch(genus)
    ):
        return None
    parts = [f"[<i>{genus}</i>]" if bracketed else f"<i>{genus}</i>"]
    if len(tokens) == 1:
        return parts, 1
    if tokens[1] == _UNNAMED_SPECIES:
        end = _parenthetical_end(tokens, 2)
        homonym = end > 2 and tokens[2] == _HOMONYM_START
        return parts + [_UNNAMED_SPECIES] + (tokens[2:end] if homonym else []), end if homonym else 2
    if strain_at <= 1 or not _is_epithet(tokens[1]):
        return None
    parts.append(f"<i>{tokens[1]}</i>")
    index = 2
    while index < strain_at and tokens[index] in _LATIN_RANK_WORDS:
        rank = _FORMA_SPECIALIS if " ".join(tokens[index:index + 2]) == _FORMA_SPECIALIS else tokens[index]
        epithet_at = index + len(rank.split())
        if epithet_at >= strain_at or not _is_epithet(tokens[epithet_at]):
            return None
        parts.append(f"{rank} <i>{tokens[epithet_at]}</i>")
        index = epithet_at + 1
    if (
        index == 2
        and index < strain_at
        and _is_epithet(tokens[index])
        and (index + 1 in (len(tokens), strain_at) or not _LOWERCASE_WORD.fullmatch(tokens[index + 1]))
    ):
        parts.append(f"<i>{tokens[index]}</i>")
        index += 1
    while (end := _parenthetical_end(tokens, index)) > index and (suffix := _name_suffix(tokens[index:end])):
        parts.append(suffix)
        index = end
    rest = tokens[index:]
    if rest and index < strain_at and rest[0][:1].islower() and rest[0] not in _STRAIN_LINE_WORDS:
        return None
    if any(_ORGANISM_NOUN.search(word.lower().strip(_WORD_STRIP).split("-")[-1]) for word in rest):
        return None
    return parts, index


def split_organism_lines(metadata: RecordSourceMetadata) -> OrganismLines:
    """Split the source /organism and strain into a taxon line and a strain line.

    The taxon is italic after the codes: genus and epithets italic, rank
    words upright, an italic "Ca." before an upright Candidatus name
    (OV-1720), a virus name upright and an ICTV binomial species italic. A
    name that the rule cannot read as a taxon stays whole on the taxon line,
    upright except for a hybrid's parents and a placeholder's higher-taxon
    name (``_whole_name_line``); a Candidatus name kept whole keeps its italic
    "Ca.". Other text with markup characters stays as written. The strain line
    never repeats what the name already holds.
    """
    strain = _single_spaced(metadata.strain)
    auto = _auto_taxon_line(metadata)
    if auto is None:
        return OrganismLines("", strain)
    strain_line = _strain_line(auto.rest, strain, _single_spaced(metadata.organism).split())
    return OrganismLines(auto.line, escape(strain_line) if auto.escaped else strain_line)


class _AutoTaxonLine(NamedTuple):
    """The Auto rule's line 1, and the /organism words it leaves to line 2."""

    line: str
    rest: list[str]
    # The line escapes markup characters, so line 2 must escape them too.
    escaped: bool = False


def _single_spaced(text: str | None) -> str:
    return " ".join(str(text or "").split())


def _auto_taxon_line(metadata: RecordSourceMetadata) -> _AutoTaxonLine | None:
    """Line 1 of ``split_organism_lines``, or None when the record names no organism."""
    organism = _single_spaced(metadata.organism)
    strain = _single_spaced(metadata.strain)
    prefix = _CANDIDATUS_PREFIX.match(organism)
    name = organism[prefix.end():] if prefix else organism
    tokens = name.split()
    if not _HAS_LETTER.search(name) or name.lower() in _NON_ORGANISM_NAMES:
        return None
    # The lines are markup ("<i>"), so a name with markup characters is kept
    # whole: a Candidatus name keeps its italic "Ca." and escapes the rest
    # (PD-OI-107 keeps the Ca. form); any other name stays plain text as written.
    if re.search(r"[&<>]", organism + strain):
        return _AutoTaxonLine(f"{_CANDIDATUS_MARK} {escape(name)}", [], True) if prefix else _AutoTaxonLine(organism, [])
    # A Candidatus name kept whole: an italic "Ca.", then the upright name.
    candidatus = _AutoTaxonLine(f"{_CANDIDATUS_MARK} {name}", []) if prefix else None
    if _is_virus(tokens, metadata.lineage):
        # An ICTV binomial ("Lambdavirus lambda") is italic; a virus name with a
        # number or letter ("Enterovirus J", "Cypovirus 1") is no species name.
        if prefix is None and len(tokens) == 2 and _ICTV_GENUS.fullmatch(tokens[0]) and _EPITHET.fullmatch(tokens[1]):
            return _AutoTaxonLine(f"<i>{organism}</i>", [])
        return candidatus or _AutoTaxonLine(organism, [])
    taxon = _taxon_of(name, tokens, strain, metadata.lineage)
    if taxon is None:
        return candidatus or _AutoTaxonLine(_whole_name_line(name, tokens, metadata.lineage), [])
    parts, used = taxon
    line = " ".join(parts).replace("</i> <i>", " ")
    if prefix:
        line = f"{_CANDIDATUS_MARK} " + re.sub(r"</?i>", "", line)
    return _AutoTaxonLine(line, tokens[used:])


def _strain_line_under(typed_line: str, metadata: RecordSourceMetadata) -> str:
    """Line 2 under a typed line 1: the Auto strain line read against the typed text.

    The typed text replaces the Auto line 1, so a strain part that only the
    /organism named is drawn here. Nothing is drawn when the typed text names
    the record's strain (PD-OI-107); otherwise the words the Auto rule puts
    after the taxon, then each strain part that neither the typed text nor
    those words name.
    """
    words = "".join(str(part["text"] or "") for part in parse_mixed_content_text(typed_line)).split()
    strain = _single_spaced(metadata.strain)
    if _names_strain(words, strain) is not None:
        return ""
    auto = _auto_taxon_line(metadata)
    rest = auto.rest if auto else []
    return _strain_line(rest, strain, words + rest)


def _hybrid_line(tokens: list[str], code: _NomenclatureCode) -> str | None:
    """A hybrid name or formula as text with ``<i>``, or None when a part is no taxon.

    A sign before a capitalized word starts a parent (a formula, "x
    Triticosecale"); a sign before an epithet belongs to the nothotaxon
    ("Citrus x limon", "subsp. x tunetana"). Each parent is read like a name
    without a strain (``_taxon_words``); its other words stay upright, and so
    does every sign, which must stand before a word of a parent's name
    ("Phytophthora sp. x amnicola" stays upright).
    """
    parents: list[list[tuple[str, str]]] = []  # each parent: (sign before the word, word)
    sign = ""
    for token in tokens:
        if token in _HYBRID_SIGNS:
            if sign:
                return None
            sign = token + " "
            continue
        word = token
        if token.startswith(_JOINED_HYBRID_SIGN) and len(token) > 1:
            if sign:
                return None
            sign, word = _JOINED_HYBRID_SIGN, token[1:]
        if sign and _PARENT_START.match(word):
            parents.append([])
        elif sign and not (parents and _is_epithet(word)):
            return None
        elif not parents:
            parents.append([])
        parents[-1].append((sign, word))
        sign = ""
    if sign or not parents:
        return None
    words: list[str] = []
    for parent in parents:
        plain = [word for _sign, word in parent]
        reading = _taxon_words(plain, len(plain), code)
        if reading is None:
            return None
        parts, used = reading
        marked = " ".join(parts).split(" ")
        # One marked word per word taken (the zip below relies on it), and no
        # sign before the parent's strain or other words.
        if len(marked) != used or any(sign for sign, _word in parent[used:]):
            return None
        words += [sign + text for (sign, _word), text in zip(parent, marked + plain[used:])]
    return " ".join(words).replace("</i> <i>", " ")


def _whole_name_line(name: str, tokens: list[str], lineage: tuple[str, ...]) -> str:
    """A name the rule keeps whole, as text with ``<i>``.

    A hybrid is read part by part (``_hybrid_line``). A placeholder's first
    word, or the word after "uncultured", is italic when the lineage's code
    sets names above genus in italics, the word has that code's ending, and
    the record's lineage holds the word as written (no misspelling, no
    Candidatus name written without its prefix). Any other name stays upright.
    """
    code = _nomenclature_code(lineage)
    if _HYBRID.search(name):
        return _hybrid_line(tokens, code) or name
    higher = _ITALIC_ABOVE_GENUS.get(code)
    at = 1 if len(tokens) > 1 and tokens[0] == _PLACEHOLDER_PREFIX else 0
    if higher is None or not higher.fullmatch(tokens[at]) or tokens[at] not in lineage:
        return name
    return " ".join([*tokens[:at], f"<i>{tokens[at]}</i>", *tokens[at + 1:]])


def _is_virus(tokens: list[str], lineage: tuple[str, ...]) -> bool:
    top = lineage[0] if lineage else None
    return top == _VIRUS_LINEAGE or (
        top not in _CELLULAR_LINEAGES
        and any(_VIRUS_WORD.search(token) or _VIRUS_ACRONYM.fullmatch(token) for token in tokens)
    )


def _taxon_of(name: str, tokens: list[str], strain: str, lineage: tuple[str, ...]) -> tuple[list[str], int] | None:
    """The taxon of a name that is no virus (``_taxon_words``), or None to keep it whole."""
    if (
        _NON_ORGANISM_START.match(name)
        or _HYBRID.search(name)
        or any(token.lower().strip(_WORD_STRIP) in _SEQUENCE_WORDS for token in tokens)
    ):
        return None
    strain_at = _names_strain(tokens, strain)
    # A strain that spells the genus, an epithet ("pneumoniae") or the whole
    # name marks no boundary; the strain line still leaves it out.
    if strain_at is None or strain_at < 2 or _LOWERCASE_STRAIN.fullmatch(strain):
        strain_at = len(tokens)
    return _taxon_words(tokens, strain_at, _nomenclature_code(lineage))


def _markup(parts: list[tuple[str, bool]]) -> str:
    return "".join(f"<i>{escape(text)}</i>" if italic else escape(text) for text, italic in parts if text)


def organism_name_lines(
    metadata: RecordSourceMetadata, typed_taxon: str = "", typed_strain: str = "", *, record_label: str = ""
) -> OrganismLines:
    """The two name lines a Circular definition draws, as text with ``<i>``.

    Without typed text they are the Auto lines (``split_organism_lines``). A
    typed Record label is line 1 as typed and wins over a typed Species;
    line 2 is then the typed Subtitle or Strain, else the record's strain as
    stored, with no check against the label (PD-OI-012: explicit values
    override their lines, empty values keep the inferred output). A typed Strain keeps both lines as typed, with the Auto taxon
    line when no line 1 is typed. A typed Species (``typed_taxon``) without a
    typed Strain is read with the Auto rule, the record's strain and lineage:
    when it reads a taxon and words remain, the typed text is cut there into
    two lines, its words and italics kept as typed (DF-D09). Otherwise the
    typed text is line 1. Under a typed Species and no typed line 2, line 2 is
    the Auto strain line read against the typed text (``_strain_line_under``).
    """
    if record_label:
        return OrganismLines(record_label, typed_strain or metadata.strain)
    if typed_strain:
        return OrganismLines(typed_taxon or split_organism_lines(metadata).taxon, typed_strain)
    if not typed_taxon:
        return split_organism_lines(metadata)
    spans = [(str(part["text"] or ""), bool(part["italic"])) for part in parse_mixed_content_text(typed_taxon)]
    plain = "".join(text for text, _italic in spans)
    strain = _single_spaced(metadata.strain)
    words = plain.split()
    prefix = _CANDIDATUS_PREFIX.match(" ".join(words))
    prefix_words = len(prefix.group(0).split()) if prefix else 0
    name_tokens = words[prefix_words:]
    name = " ".join(name_tokens)
    readable = (
        _HAS_LETTER.search(name)
        and name.lower() not in _NON_ORGANISM_NAMES
        and not _is_virus(name_tokens, metadata.lineage)
        and not _is_virus(str(metadata.organism or "").split(), metadata.lineage)
    )
    taxon = _taxon_of(name, name_tokens, strain, metadata.lineage) if readable else None
    if taxon is not None and prefix_words + taxon[1] < len(words):
        # Cut the spans between the last taxon word and the next word.
        cut = prefix_words + taxon[1]
        bounds = [match.span() for match in re.finditer(r"\S+", plain)]
        line_end, rest_start = bounds[cut - 1][1], bounds[cut][0]
        line: list[tuple[str, bool]] = []
        rest: list[tuple[str, bool]] = []
        offset = 0
        for text, italic in spans:
            span_start, offset = offset, offset + len(text)
            line.append((text[: max(0, line_end - span_start)], italic))
            rest.append((text[max(0, rest_start - span_start):], italic))
        return OrganismLines(_markup(line), _markup(rest))
    return OrganismLines(typed_taxon, _strain_line_under(typed_taxon, metadata))


class NamePatternData(TypedDict):
    """A pattern of the name rule as the Web reads it: its source, and "i" for IGNORECASE."""

    source: str
    flags: Literal["i", ""]


class OrganismNameRuleData(TypedDict):
    """The word lists, words and patterns of ``split_organism_lines``; every field is required."""

    nonOrganismNames: list[str]
    candidatusPrefix: NamePatternData
    candidatusMark: str
    hasLetter: NamePatternData
    nonOrganismStart: NamePatternData
    sequenceWords: list[str]
    virusWord: NamePatternData
    virusAcronym: NamePatternData
    ictvGenus: NamePatternData
    cellularLineages: list[str]
    virusLineage: str
    hybrid: NamePatternData
    genus: NamePatternData
    bracketedGenus: NamePatternData
    hyphenGenus: NamePatternData
    hyphenGenusCode: _NomenclatureCode
    codeLineages: dict[str, _NomenclatureCode]
    anyCode: _NomenclatureCode
    aboveGenus: dict[_NomenclatureCode, NamePatternData]
    italicAboveGenus: dict[_NomenclatureCode, NamePatternData]
    placeholderPrefix: str
    hybridSigns: list[str]
    joinedHybridSign: str
    parentStart: NamePatternData
    epithet: NamePatternData
    unnamedSpecies: str
    unnamedHostWords: list[str]
    homonymStart: str
    formaSpecialis: str
    wordStrip: str
    latinRankWords: list[str]
    strainLineWords: list[str]
    notEpithets: list[str]
    organismNoun: NamePatternData
    statusSuffix: NamePatternData
    designationPart: NamePatternData
    lowercaseWord: NamePatternData
    lowercaseStrain: NamePatternData
    strainSeparator: NamePatternData


def organism_name_rule_data() -> OrganismNameRuleData:
    """The word lists, words and patterns of ``split_organism_lines``, as data for the Web.

    tools/generate_web_contracts.py writes them into the browser, where
    ``formatInferredOrganismStrain`` (services/record-discovery.js) runs the
    same steps without the Worker; tools/twins.json registers that twin.
    """

    def pattern(compiled: re.Pattern[str]) -> NamePatternData:
        return {"source": compiled.pattern, "flags": "i" if compiled.flags & re.IGNORECASE else ""}

    return {
        "nonOrganismNames": sorted(_NON_ORGANISM_NAMES),
        "candidatusPrefix": pattern(_CANDIDATUS_PREFIX),
        "candidatusMark": _CANDIDATUS_MARK,
        "hasLetter": pattern(_HAS_LETTER),
        "nonOrganismStart": pattern(_NON_ORGANISM_START),
        "sequenceWords": sorted(_SEQUENCE_WORDS),
        "virusWord": pattern(_VIRUS_WORD),
        "virusAcronym": pattern(_VIRUS_ACRONYM),
        "ictvGenus": pattern(_ICTV_GENUS),
        "cellularLineages": sorted(_CELLULAR_LINEAGES),
        "virusLineage": _VIRUS_LINEAGE,
        "hybrid": pattern(_HYBRID),
        "genus": pattern(_GENUS),
        "bracketedGenus": pattern(_BRACKETED_GENUS),
        "hyphenGenus": pattern(_HYPHEN_GENUS),
        "hyphenGenusCode": _HYPHEN_GENUS_CODE,
        "codeLineages": dict(_CODE_LINEAGES),
        "anyCode": _ANY_CODE,
        "aboveGenus": {code: pattern(compiled) for code, compiled in _ABOVE_GENUS.items()},
        "italicAboveGenus": {code: pattern(compiled) for code, compiled in _ITALIC_ABOVE_GENUS.items()},
        "placeholderPrefix": _PLACEHOLDER_PREFIX,
        "hybridSigns": sorted(_HYBRID_SIGNS),
        "joinedHybridSign": _JOINED_HYBRID_SIGN,
        "parentStart": pattern(_PARENT_START),
        "epithet": pattern(_EPITHET),
        "unnamedSpecies": _UNNAMED_SPECIES,
        "unnamedHostWords": sorted(_UNNAMED_HOST_WORDS),
        "homonymStart": _HOMONYM_START,
        "formaSpecialis": _FORMA_SPECIALIS,
        "wordStrip": _WORD_STRIP,
        "latinRankWords": sorted(_LATIN_RANK_WORDS),
        "strainLineWords": sorted(_STRAIN_LINE_WORDS),
        "notEpithets": sorted(_NOT_EPITHETS),
        "organismNoun": pattern(_ORGANISM_NOUN),
        "statusSuffix": pattern(_STATUS_SUFFIX),
        "designationPart": pattern(_DESIGNATION_PART),
        "lowercaseWord": pattern(_LOWERCASE_WORD),
        "lowercaseStrain": pattern(_LOWERCASE_STRAIN),
        "strainSeparator": pattern(_STRAIN_SEPARATOR),
    }


def format_inferred_definition(metadata: RecordSourceMetadata) -> str:
    """The record's name on one line: the taxon line, then the strain line."""
    lines = split_organism_lines(metadata)
    return " ".join(line for line in lines if line)


def format_replicon_label(metadata: RecordSourceMetadata) -> str:
    """Name a replicon, falling back to the existing capitalized organelle label."""
    return str(metadata.replicon or "").strip() or str(metadata.organelle or "").strip().capitalize()


__all__ = [
    "OrganismLines",
    "RecordSourceMetadata",
    "format_inferred_definition",
    "format_replicon_label",
    "infer_record_source_metadata",
    "organism_name_lines",
    "split_organism_lines",
]
