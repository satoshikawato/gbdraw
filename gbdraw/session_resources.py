"""The resources of one Session document, allocated by content.

A Session stores input bytes as resources keyed by ID; the canonical request
and the Web file bindings name them. :class:`SessionResourceTable` allocates
those IDs and file names for every Python writer: the request codec, the CLI
re-save of a Session, and the Web file bindings.
"""

from __future__ import annotations

import copy
import hashlib
import itertools
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Callable, Collection, Mapping, Sequence

from gbdraw import session_io
from gbdraw.api.options import source_path_key
from gbdraw.session_io import SessionResourceDescriptor, SessionResources
from gbdraw.io.filenames import safe_embedded_filename, unique_filename
from gbdraw.session_container import BytesResourceSource, FileResourceSource, SessionResourceSource
from gbdraw.session_contract import SESSION_ID_RE, SessionContainerResource
from gbdraw.session_migration import held_resource_names
from gbdraw.session_request_codec import (
    CanonicalRequestEncodingError,
    CanonicalRequestResource,
)

# The keys under which a canonical request or a Web file binding names a
# resource, as the Web reads them (services/canonical-resource-references.js).
_RESOURCE_REFERENCE_FIELDS = frozenset({"resourceId", "gffResourceId", "fastaResourceId"})


def canonical_resource_ids(value: object) -> set[str]:
    """The resource IDs that a canonical request or Web file bindings name."""

    found: set[str] = set()
    pending = [value]
    while pending:
        item = pending.pop()
        if isinstance(item, list):
            pending.extend(item)
        elif isinstance(item, Mapping):
            for key, child in item.items():
                if key in _RESOURCE_REFERENCE_FIELDS and isinstance(child, str) and child.strip():
                    found.add(child)
                else:
                    pending.append(child)
    return found



# The ``webFiles`` keys that list the resource IDs of conservation inputs: one
# list per similarity ring, the files of its comparison genome (a Session
# before ring genomes listed one ID or null per ring).
_RESOURCE_ID_LIST_FIELDS = ("conservationLosatFastaSources", "conservationSequenceSources")
# The parts of a drawing that name resources (:func:`drawing_resource_ids`).
_DRAWING_RESOURCE_FIELDS = ("renderRequest", "webFiles", "results")


def drawing_resource_ids(fields: Mapping[str, object]) -> set[str]:
    """The resource IDs a drawing names: its request, Web files and Results.

    ``fields`` is a Session 51 drawing or a one-drawing view; both name these
    parts alike. A resource no drawing names is not the Session's.
    """

    found = set()
    for field_name in _DRAWING_RESOURCE_FIELDS:
        found |= canonical_resource_ids(fields.get(field_name))
    web_files = fields.get("webFiles")
    for field_name in _RESOURCE_ID_LIST_FIELDS:
        source_ids = web_files.get(field_name) if isinstance(web_files, Mapping) else None
        # One list of IDs per ring: the files of its comparison genome.
        pending: list[object] = [source_ids] if isinstance(source_ids, list) else []
        while pending:
            item = pending.pop()
            if isinstance(item, list):
                pending.extend(item)
            elif isinstance(item, str):
                found.add(item)
    return found

@dataclass
class _HeldResource:
    """A table entry: a Session resource and its bytes' source, or a request resource to serialize."""

    size: int
    name: str
    # The name of the file this table added the resource for, which a file of that name shares. A resource the
    # Session held answers instead to the name Web Load gives the reference to it of the drawing being written
    # (SessionResourceTable.for_drawing, held_resource_names; D-44, D-47, D-48, D-53), and to no other: a replay's
    # copy of it is written under that name, which its decoded request keeps (the request's file_names, OV-4124). A
    # value gbdraw encodes itself answers to no file name.
    names: frozenset[str]
    descriptor: SessionContainerResource | None = None
    source: SessionResourceSource | None = None
    resource: CanonicalRequestResource | None = None
    digest: str | None = None


class SessionResourceTable:
    """The resources of one Session, seeded with the resources it already has.

    Bytes equal to a held resource (equal size, then SHA-256) take that
    resource's ID and file name, so a re-saved Session keeps the IDs of its
    unchanged inputs. A file that a reader reads by its name (a record file,
    a path input, a Web file binding without a resource it is known to be)
    shares a held resource only under one of its names (D-44, D-47): Web
    Load gives each file of a resource a name, and the reader rules read it
    (a depth file named .bed). A value
    gbdraw encodes itself (a canonical table, a typed JSON value, comparison
    rows) is read by no name and shares a held resource of equal bytes
    whatever its names, as the Web keeps a resource for a value it came from.
    A held resource's names are exactly the name Web Load gives the reference
    to it of the drawing being written (``drawing_id``, :meth:`for_drawing`) in
    the Sessions ``named_by``
    (:func:`gbdraw.session_migration.held_resource_names`: that drawing's own
    Web file binding name, else its ``resourceOriginalNames`` entry, else its
    stored name without the "<ID>-" prefix the Web writer gives it), never the
    name of the copy a replay reads, whose decoded request names the copy by
    its Load name (OV-4124); a Web file binding
    keeps the resource it is known to be by its ID (:meth:`bind_resource`),
    not by its name. Equal
    bytes under a name that two resources answer to take the one whose Load
    name it is. A new resource takes its
    preferred ID while it is free,
    else ``<id>-2``, ``<id>-3``, ... A Session materializes its resources side
    by side by sanitized name, so a new name used before (``a/X.fna`` and
    ``b/X.fna``) takes the next number, ``X.2.fna``, the ``--losat_output_dir``
    rule. A table without seed resources gives a request the IDs and names it
    gets alone. :meth:`resources` gives every held resource: its descriptor
    and its bytes' source, by ID.
    """

    def __init__(
        self,
        resources: SessionResources | None = None,
        named_by: Sequence[Mapping[str, object]] = (),
        *,
        drawing_id: str | None = None,
    ) -> None:
        self._held: dict[str, _HeldResource] = {}
        self._names: set[str] = set()
        self._numbers = itertools.count(1)
        self._seed = {} if resources is None else dict(resources.descriptors)
        self._named_by = tuple(named_by)
        self._load_names = held_resource_names(self._seed, *self._named_by, drawing_id=drawing_id)
        if resources is not None:
            for resource_id, descriptor in resources.descriptors.items():
                self._hold_descriptor(resource_id, descriptor, resources.source(resource_id), names=())

    def for_drawing(self, drawing_id: str | None) -> SessionResourceTable:
        """This table, whose held resources answer to the names Web Load gives the drawing ``drawing_id``'s
        references to them: the resources it holds and adds are this table's."""

        table = copy.copy(self)
        table._load_names = held_resource_names(self._seed, *self._named_by, drawing_id=drawing_id)
        return table

    def request(self, *, file_names: Mapping[str, str] | None = None) -> RequestResources:
        """Allocate the resources of one canonical request; ``file_names`` are its ``file_names`` (by source path,
        the name a file was given as when the path is a copy named otherwise)."""

        return RequestResources(self, file_names)

    def bind(self, entry: SessionResourceDescriptor, *, preferred_id: str = "") -> str:
        """The resource of one embedded Web file's bytes (base64 or a depth payload).

        The bytes are decoded once and checked against the entry's size and
        any ``checksum``; :meth:`bind_resource` binds them.
        """

        content = session_io._embedded_resource_bytes(entry)
        descriptor: SessionContainerResource = {
            "kind": str(entry.get("kind") or "web-file"),
            "name": str(entry.get("name") or ""),
            "type": str(entry.get("type") or session_io.INPUT_FILE_MEDIA_TYPE),
            "size": len(content),
            "lastModified": int(entry.get("lastModified") or 0),
        }
        return self.bind_resource(
            descriptor, BytesResourceSource(content), preferred_id=preferred_id, name=descriptor["name"],
        )

    def bind_resource(
        self,
        descriptor: SessionContainerResource,
        source: SessionResourceSource,
        *,
        name: str,
        preferred_id: str = "",
    ) -> str:
        """The resource ID of one Web file's bytes; ``name`` is the file's own name (its Web file binding's).

        ``preferred_id`` is the resource the file is known to be: the resource
        its binding named in the Session it was read from, or the resource its
        own track or record took in a CLI run. The file keeps that resource
        while it holds equal bytes, whatever names Load gives it, as a Web file
        keeps the resource it was loaded from (review r5b B-1, B-2). Else a
        held resource with equal bytes and one of its names is shared. A new resource keeps
        ``preferred_id`` and the descriptor's name when both are free and safe;
        otherwise it is ``resource-NNNN``, named ``resource-NNNN-<name>``, as the
        Web writer names it (``services/session-resources.js``). The file's own
        name stays in the caller's Web file binding, not in the resource name.
        """

        content: list[bytes] = []

        def read() -> bytes:
            if not content:
                content.append(session_io.read_source_bytes(source, descriptor["size"]))
            return content[0]

        digest: list[str] = []

        def entry_digest() -> str:
            if not digest:
                digest.append(hashlib.sha256(read()).hexdigest())
            return digest[0]

        held = self._held.get(preferred_id)
        if held is not None and held.size == descriptor["size"] and (
            held.source is source or self._digest(preferred_id) == entry_digest()
        ):
            return preferred_id
        shared = self._find_equal(descriptor["size"], entry_digest, name=name)
        if shared is not None:
            return shared
        safe_name = safe_embedded_filename(descriptor.get("name"), fallback="resource.dat")
        if (SESSION_ID_RE.fullmatch(preferred_id) and preferred_id not in self._held
                and safe_name == descriptor.get("name") and safe_name not in self._names):
            resource_id, stored_name = preferred_id, safe_name
        else:
            while True:
                resource_id = f"resource-{next(self._numbers):04d}"
                stored_name = f"{resource_id}-{safe_name}"
                if resource_id not in self._held and stored_name not in self._names:
                    break
        self._hold_descriptor(
            resource_id,
            {
                "kind": descriptor["kind"] or "web-file", "name": stored_name,
                "type": descriptor["type"] or session_io.INPUT_FILE_MEDIA_TYPE,
                "size": descriptor["size"], "lastModified": descriptor["lastModified"],
            },
            source,
            names={name},
            digest=digest[0] if digest else None,
        )
        return resource_id

    def resources(self) -> SessionResources:
        """Every held resource, in table order: its descriptor and its bytes' source."""

        descriptors: dict[str, SessionContainerResource] = {}
        sources: dict[str, SessionResourceSource] = {}
        for resource_id, held in self._held.items():
            if held.descriptor is not None and held.source is not None:
                descriptors[resource_id], sources[resource_id] = held.descriptor, held.source
            else:
                resource = _request_resource(held)
                descriptors[resource_id] = _resource_descriptor(resource)
                sources[resource_id] = _resource_source(resource)
        return SessionResources(descriptors, sources)

    def _find_equal(
        self,
        size: object,
        digest: Callable[[], str],
        *,
        name: str | None,
        preferred_id: str = "",
        stored_name: str = "",
        exclude: Collection[str] = (),
    ) -> str | None:
        """A held resource with these bytes and, unless ``name`` is None (a value read by no name), the name
        ``name`` among its names: ``preferred_id``, then one whose Load name ``name`` is, then one stored as
        ``stored_name``, then the first."""

        candidates = [
            resource_id for resource_id, held in self._held.items()
            if held.size == size and resource_id not in exclude
            and (name is None or name in self._answers_to(resource_id))
        ]
        if not candidates:
            return None
        wanted = digest()
        candidates.sort(key=lambda resource_id: (
            resource_id != preferred_id,
            name is not None and name not in self._answers_to(resource_id),
            self._held[resource_id].name != stored_name,
        ))
        return next(
            (resource_id for resource_id in candidates if self._digest(resource_id) == wanted),
            None,
        )

    def _answers_to(self, resource_id: str) -> frozenset[str]:
        """The names a file shares the held resource ``resource_id`` under."""

        return self._held[resource_id].names | self._load_names.get(resource_id, frozenset())

    def _digest(self, resource_id: str) -> str:
        held = self._held[resource_id]
        if held.digest is None:
            held.digest = hashlib.sha256(
                session_io.read_source_bytes(held.source, held.size) if held.source is not None
                else _resource_bytes(_request_resource(held))
            ).hexdigest()
        return held.digest

    def _free_id(self, preferred_id: str) -> str:
        resource_id, ordinal = preferred_id, 1
        while resource_id in self._held:
            ordinal += 1
            resource_id = f"{preferred_id}-{ordinal}"
        return resource_id

    def _hold_descriptor(
        self,
        resource_id: str,
        descriptor: SessionContainerResource,
        source: SessionResourceSource,
        *,
        names: Collection[str],
        digest: str | None = None,
    ) -> None:
        name = safe_embedded_filename(descriptor.get("name"))
        self._held[resource_id] = _HeldResource(
            size=descriptor["size"], name=name, names=frozenset(names), descriptor=descriptor, source=source,
            digest=digest,
        )
        self._names.add(name)

    def _hold_resource(self, resource: CanonicalRequestResource, *, size: int, names: frozenset[str]) -> None:
        name = safe_embedded_filename(resource.name)
        self._held[resource.resource_id] = _HeldResource(size=size, name=name, names=names, resource=resource)
        self._names.add(name)


class RequestResources:
    """The resources one canonical request adds to a :class:`SessionResourceTable`.

    Each input keeps a resource of its own, as when the request is encoded
    alone: the planner reads each source file as one genome
    (``losat_source_ids``), so two inputs never become one file. An input
    takes a held resource with equal bytes that no other input of the request
    took (its preferred ID first, then one that answers to the file's name:
    the name Web Load gives the reference to it of the drawing written, then
    its stored name), else a new resource; a file read by its name takes one
    only under one of the names it answers to.
    """

    def __init__(self, table: SessionResourceTable, file_names: Mapping[str, str] | None = None) -> None:
        self._table = table
        # The request's file_names: by source path, the name a file was given as (OV-4124).
        self._given_names: Mapping[str, str] = file_names or {}
        self._requested: set[str] = set()
        self._taken: set[str] = set()
        self._added: list[CanonicalRequestResource] = []
        self._file_names: dict[str, str] = {}

    def add_path(self, resource_id: str, *, kind: str, value: object, file_name: str | None = None) -> str:
        """The file at ``value``, stored and named as ``file_name``: the name a reader read it by when the path is a
        copy named otherwise (a depth file of a replayed request, D-51); without it, the name the request's
        ``file_names`` give the path (every file of a replayed request, OV-4124), else the path's own name."""

        if not isinstance(value, (str, Path)) or not str(value).strip():
            raise CanonicalRequestEncodingError(
                f"Resource {resource_id!r} must identify a materialized file."
            )
        path = Path(str(value))
        if not path.is_file():
            raise CanonicalRequestEncodingError(
                f"Canonical request resource is not a file: {path}."
            )
        name = self.given_name(path) if file_name is None else file_name
        return self._add(
            CanonicalRequestResource(
                resource_id=resource_id,
                kind=kind,
                name=name,
                source_path=path,
            ),
            file_name=name,
        )

    def given_name(self, path: str | Path) -> str:
        """The name the file at ``path`` was given as: the request's ``file_names`` entry for it (a replay's copy,
        OV-4124), else the path's own name."""

        return self._given_names.get(source_path_key(path), Path(path).name)

    def add_bytes(
        self,
        resource_id: str,
        *,
        kind: str,
        name: str,
        content: bytes,
        file_name: str | None = None,
    ) -> str:
        """``file_name`` is the name of the file whose own bytes ``content`` is, which a reader reads (a record
        file); it is None for a value gbdraw encodes itself, which no reader reads by name (D-47)."""

        return self._add(
            CanonicalRequestResource(
                resource_id=resource_id,
                kind=kind,
                name=name,
                content=content,
            ),
            file_name=file_name,
        )

    def added(self) -> tuple[CanonicalRequestResource, ...]:
        """The new resources of this request, in the order it added them."""

        return tuple(self._added)

    def file_names(self) -> dict[str, str]:
        """The name of the file each input read by its name (a path input, a record file) was given as, by the ID of
        the resource it took."""

        return dict(self._file_names)

    def _add(self, resource: CanonicalRequestResource, *, file_name: str | None) -> str:
        if resource.resource_id in self._requested:
            raise CanonicalRequestEncodingError(
                f"Duplicate canonical resource ID: {resource.resource_id}."
            )
        self._requested.add(resource.resource_id)
        table = self._table
        size = _resource_size(resource)
        resource_id = table._find_equal(
            size,
            lambda: hashlib.sha256(_resource_bytes(resource)).hexdigest(),
            name=file_name,
            preferred_id=resource.resource_id,
            stored_name=safe_embedded_filename(resource.name),
            exclude=self._taken,
        )
        if resource_id is None:
            resource_id = table._free_id(resource.resource_id)
            unique_name = unique_filename(resource.name, table._names, key=safe_embedded_filename)
            if (resource_id, unique_name) != (resource.resource_id, resource.name):
                resource = replace(resource, resource_id=resource_id, name=unique_name)
            table._hold_resource(resource, size=size, names=frozenset(() if file_name is None else (file_name,)))
            self._added.append(resource)
        self._taken.add(resource_id)
        if file_name is not None:
            self._file_names[resource_id] = file_name
        return resource_id


def _request_resource(held: _HeldResource) -> CanonicalRequestResource:
    assert held.resource is not None
    return held.resource


def _resource_size(resource: CanonicalRequestResource) -> int:
    if resource.content is not None:
        return len(resource.content)
    assert resource.source_path is not None
    try:
        return resource.source_path.stat().st_size
    except OSError as exc:
        raise CanonicalRequestEncodingError(
            f"Could not read canonical resource: {resource.source_path}"
        ) from exc


def _resource_bytes(resource: CanonicalRequestResource) -> bytes:
    """A resource's bytes as its file holds them: a gzip input stays gzip, as the Session file stores it."""

    if resource.content is not None:
        return resource.content
    assert resource.source_path is not None
    try:
        return resource.source_path.read_bytes()
    except OSError as exc:
        raise CanonicalRequestEncodingError(
            f"Could not read canonical resource: {resource.source_path}"
        ) from exc


def _resource_descriptor(resource: CanonicalRequestResource) -> SessionContainerResource:
    """The descriptor of a new resource: its size from its file or its bytes, its
    ``type`` and ``lastModified`` from :func:`session_io.written_file_metadata`."""

    if resource.source_path is not None:
        try:
            size = resource.source_path.stat().st_size
        except OSError as exc:
            raise CanonicalRequestEncodingError(
                f"Could not read canonical resource: {resource.source_path}"
            ) from exc
    else:
        assert resource.content is not None
        size = len(resource.content)
    metadata = session_io.written_file_metadata(resource.kind)
    return {
        "kind": resource.kind,
        "name": safe_embedded_filename(resource.name),
        "type": metadata["type"],
        "size": size,
        "lastModified": metadata["lastModified"],
    }


def _resource_source(resource: CanonicalRequestResource) -> SessionResourceSource:
    """The source of a new resource's bytes: its file as it is on disk, or its bytes."""

    if resource.source_path is not None:
        return FileResourceSource(resource.source_path)
    assert resource.content is not None
    return BytesResourceSource(resource.content)


__all__ = ["RequestResources", "SessionResourceTable", "canonical_resource_ids", "drawing_resource_ids"]
