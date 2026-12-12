"""Migrations that bring a saved Session's Web-owned fields to the current writer.

The CLI re-save and :func:`gbdraw.session.upgrade_session_document` share
them: the canonical request is migrated by the typed bridge, and these
functions migrate the fields around it.
"""

from __future__ import annotations

import logging
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath, PureWindowsPath
from typing import Any, Iterator, Literal, Mapping, NamedTuple, Sequence, TypedDict, cast

from gbdraw.api.record_planning import cli_input_record_key
from gbdraw.api.requests import EXPANDED_RECORD_KEY_SEPARATOR
from gbdraw.core.numeric import parse_ascii_float
from gbdraw.exceptions import ValidationError
from gbdraw.labels.fit import DEFINITION_FONT_PATH
from gbdraw.session_drawings import (
    DraftConfig, drawing_names_view, session_with_stored_settings_replaced,
)
from gbdraw.session_request_codec import StoredRecordWindow, stored_record_windows
from gbdraw.session_io import (
    SEQUENCE_FEATURE_CATALOG_SCHEMA,
    CANONICAL_SESSION_MIN_VERSION,
    CURRENT_AUTHORITY_SESSION_MIN_VERSION,
    FLAT_DRAFT_TOP_LEVEL_FIELDS,
    MODE_SCOPED_SESSION_MAX_VERSION,
    MODE_SCOPED_SESSION_MIN_VERSION,
    RECORD_SOURCE_SLOT_FIELDS,
    RETIRED_RENDERED_ID_FEATURE_FIELDS,
    ROW_KEYED_LEGEND_SESSION_MIN_VERSION,
    SessionDraftMigration,
    SessionResources,
    _embedded_entry_bytes,
    _legacy_linear_request_records,
    _project_web_file_binding,
    empty_protein_identity_manifest,
    get_session_slot,
    has_hash_color_rules,
    migrate_legacy_linear_comparison_draft_for_current_writer,
    migrate_session_flat_draft,
    mode_split_palette_colors,
    request_less_hash_rules_need_drawn_hashes,
    session_depth_source_widths,
    session_legend_edits_by_row_key,
    session_mode,
    split_draft_into_modes,
    unmapped_hash_selector_warning,
)

logger = logging.getLogger(__name__)

# The Web reader names a Session it cannot migrate as a Session field error.
_SESSION_INVALID = {"code": "INPUT_INVALID", "field": "schema", "reason": "FIELDS"}


def replace_current_derived_feature_state(
    payload: dict[str, Any],
    feature_catalog: Mapping[str, object] | None,
) -> None:
    """Install the Results' catalog and drop the payloads the writer derives."""

    # The catalog stays at the top level, with the committed set; the draft is
    # in the mode slices (Session 46).
    editor_state = payload.get("editorState")
    editor_state = (
        dict(editor_state) if isinstance(editor_state, Mapping) else {}
    )
    editor_state["featureCatalog"] = (
        dict(feature_catalog) if feature_catalog is not None else None
    )
    payload["editorState"] = editor_state

    orthogroup_state = payload.get("orthogroupState")
    orthogroup_state = (
        dict(orthogroup_state)
        if isinstance(orthogroup_state, Mapping)
        else {}
    )
    orthogroup_state.pop("groups", None)
    payload["orthogroupState"] = orthogroup_state


def _project_web_file_inventory(
    session: Mapping[str, object],
    resources: SessionResources,
) -> dict[str, object] | None:
    web_files = session.get("webFiles")
    if not isinstance(web_files, Mapping) or not isinstance(session.get("resources"), Mapping):
        return None
    bindings = web_files.get("bindings")
    # A drawing without bindings (a Gallery publication) is saved as it is:
    # its conservation resource IDs name the resources the writer keeps
    # (OV-3011; bindings made from those IDs alone had no Circular File cards).
    if not isinstance(bindings, Mapping) or bindings.get("schema") not in (1, 2):
        return None
    direct_source_fields = {
        "conservationLosatFastaSources": "c_conservation_fastas",
        "conservationSequenceSources": "c_conservation_sequence_sources",
    }

    original_names_value = web_files.get("resourceOriginalNames")
    original_names = (
        original_names_value if isinstance(original_names_value, Mapping) else {}
    )

    def restore(value: Any) -> Any:
        return _project_web_file_binding(resources, value, schema=bindings["schema"])

    def restore_resource_id(value: Any) -> Any:
        if isinstance(value, list):
            return [restore_resource_id(item) for item in value]
        resource_id = str(value or "").strip()
        if not resource_id:
            return None
        return _project_web_file_binding(
            resources,
            {
                "resourceId": resource_id,
                "name": original_names.get(resource_id),
            },
            schema=None,
        )

    files: dict[str, Any] = {}
    for slot in (
        "c_gb",
        "c_gff",
        "c_fasta",
        "c_depth",
        "c_conservation_blasts",
        "c_conservation_fastas",
        "c_conservation_sequence_sources",
        "d_color",
        "t_color",
        "blacklist",
        "whitelist",
        "qualifier_priority",
    ):
        if slot in bindings:
            files[slot] = restore(bindings[slot])
    files["c_conservation_blasts_source"] = (
        "losat-cache"
        if bindings.get("c_conservation_blasts_source") == "losat-cache"
        else None
    )

    # A Session 51 Circular drawing's File cards.
    circular_sources = bindings.get("circularSources")
    if isinstance(circular_sources, list):
        files["circularSources"] = [
            {"uid": card.get("uid"), **{key: restore(card.get(key)) for key in ("gb", "gff", "fasta")}}
            for card in circular_sources
            if isinstance(card, Mapping)
        ]
    linear_sequences = bindings.get("linearSeqs")
    if isinstance(linear_sequences, list):
        files["linearSeqs"] = [
            {
                **dict(sequence),
                "gb": restore(sequence.get("gb")),
                "gff": restore(sequence.get("gff")),
                "fasta": restore(sequence.get("fasta")),
                "depth": restore(sequence.get("depth")),
                "blast": restore(sequence.get("blast")),
            }
            for sequence in linear_sequences
            if isinstance(sequence, Mapping)
        ]
    linear_comparisons = bindings.get("linearComparisons")
    if isinstance(linear_comparisons, list):
        files["linearComparisons"] = [
            {**dict(comparison), "file": restore(comparison.get("file"))}
            for comparison in linear_comparisons
            if isinstance(comparison, Mapping)
        ]
    for source_field, slot in direct_source_fields.items():
        source_ids = web_files.get(source_field)
        if isinstance(source_ids, list) and slot not in files:
            files[slot] = restore_resource_id(source_ids)
    return files


# The slots of a CLI file binding (``cliInvocation.fileBindings``) of Sessions 31-44: a Linear record's file, the
# Circular record's file, and the file of the i-th record of a Circular composite (``c_gb.components[i]``).
_LINEAR_FILE_BINDING_SLOT = re.compile(r"(?:files\.)?linearSeqs\[(\d+)\]\.(gb|gff|fasta)")
_CIRCULAR_FILE_BINDING_SLOT = re.compile(r"(?:files\.)?c_(gb|gff|fasta)(?:\.components\[(\d+)\])?")
# The table slots of a CLI file binding and, for each, the ``renderRequest.diagramOptions`` references of the table the
# request reads from that file (the CLI writer stores the table derived from it, under another resource than the file's).
_CLI_TABLE_BINDING_SLOT = re.compile(r"(?:files\.)?(d_color|t_color|whitelist|qualifier_priority)")
_REQUEST_TABLE_REFS: Mapping[str, tuple[tuple[str, ...], ...]] = {
    "d_color": (("colors", "defaultColorsFile"), ("colors", "defaultColors")),
    "t_color": (("colors", "colorTableFile"), ("colors", "colorTable")),
    "whitelist": (("labelWhitelistTable",), ("labelWhitelistFile",)),
    "qualifier_priority": (("qualifierPriorityTable",), ("qualifierPriorityFile",)),
}


def _each_binding_name(value: object) -> Iterator[tuple[str, str]]:
    """Each resource ID and name a Web file binding (schema 1 or 2, composites included) gives, in document order. A
    binding without a name (schema 1) gives none: Web Load names its file as a resource that stores no name."""

    if isinstance(value, list):
        for item in value:
            yield from _each_binding_name(item)
    elif isinstance(value, Mapping):
        resource_id, name = value.get("resourceId"), value.get("name")
        if isinstance(resource_id, str) and isinstance(name, str) and name:
            yield resource_id, name
        for item in value.values():
            if isinstance(item, (list, Mapping)):
                yield from _each_binding_name(item)


def _binding_names(value: object, names: dict[str, str]) -> None:
    """The first name the Web file bindings ``value`` give each resource (:func:`_each_binding_name`)."""

    for resource_id, name in _each_binding_name(value):
        names.setdefault(resource_id, name)


def _request_table_resource_id(request: object, slot: str) -> str | None:
    """The resource of the table the render request ``request`` reads for the CLI table ``slot``, or None."""

    for path in _REQUEST_TABLE_REFS[slot]:
        value: object = request.get("diagramOptions") if isinstance(request, Mapping) else None
        for key in path:
            value = value.get(key) if isinstance(value, Mapping) else None
        resource_id = value.get("resourceId") if isinstance(value, Mapping) else None
        if isinstance(resource_id, str) and resource_id:
            return resource_id
    return None


class _CliFileBinding(NamedTuple):
    """A named CLI file binding of a Session (``cliInvocation.fileBindings[i]``)."""

    slot: str
    # The file name it stores, sanitized for a file path by the writer's release.
    name: str
    # The command's argument it binds (``cliInvocation.args[argIndex]``), as given; "" where none is stored.
    argument: str


def _cli_file_bindings(session: Mapping[str, object]) -> list[_CliFileBinding]:
    """Each named CLI file binding of the Session (``cliInvocation.fileBindings``)."""

    invocation = session.get("cliInvocation")
    bindings = invocation.get("fileBindings") if isinstance(invocation, Mapping) else None
    stored_args = invocation.get("args") if isinstance(invocation, Mapping) else None
    args: list[object] = stored_args if isinstance(stored_args, list) else []

    def argument(index: object) -> str:
        value = args[index] if isinstance(index, int) and 0 <= index < len(args) else None
        return value if isinstance(value, str) else ""

    return [
        _CliFileBinding(str(binding.get("slot") or ""), binding["name"], argument(binding.get("argIndex")))
        for binding in (bindings if isinstance(bindings, list) else ())
        if isinstance(binding, Mapping) and isinstance(binding.get("name"), str) and binding["name"]
    ]


def _names_argument_file(argument: str, name: str) -> bool:
    """Whether ``name`` is the name of the file the command's ``argument`` gives, as the CLI writer named the File
    card of that file (``Path(argument).name`` on the writer's system, POSIX or Windows)."""

    return bool(name) and name in (PurePosixPath(argument).name, PureWindowsPath(argument).name)


def cli_table_file_names(session: Mapping[str, object]) -> dict[str, str]:
    """The file each table option of the Session's command (``-d``, ``-t``, ``--label_whitelist``,
    ``--qualifier_priority``) read, by the resource of the table the request reads from it. The CLI writer stores
    these names in ``webFiles.resourceOriginalNames``, as Web Generate stores the name of a table's card file: a
    later Web Save keeps them, while the slot's Web binding follows the File card.

    A file is named as it was given ("my priority.tsv"): by the Web file binding of its slot, the File card the CLI
    writer binds to that file, when the card holds it, that is, when its name is that of the file the command's
    argument (``cliInvocation.args[argIndex]``) gives, from which the CLI writer named the card. The CLI file binding
    stores the name sanitized for a file path by the writer's release ("my_priority.tsv"; "tsv" for "優先.tsv" before
    0.15), so a sanitized name decides nothing. Else (a CLI Session 39 or older, which binds no card, or a card
    holding a file picked after the command) the file is named by the CLI file binding, the one name stored for it.
    A table option given more than once is named by its last binding: the command reads the last value, and the CLI
    writer binds the File card to that file."""

    request, web_files = session.get("renderRequest"), session.get("webFiles")
    cards = web_files.get("bindings") if isinstance(web_files, Mapping) else None
    names: dict[str, str] = {}
    for binding in _cli_file_bindings(session):
        if (table := _CLI_TABLE_BINDING_SLOT.fullmatch(binding.slot)) and (
            table_id := _request_table_resource_id(request, table.group(1))
        ):
            card = cards.get(table.group(1)) if isinstance(cards, Mapping) else None
            given = card.get("name") if isinstance(card, Mapping) else None
            names[table_id] = (
                given if isinstance(given, str) and _names_argument_file(binding.argument, given) else binding.name
            )
    return names


def _cli_binding_names(session: Mapping[str, object]) -> dict[str, str]:
    """The files a CLI file binding of the Session names by its slot (written by first-parent ``main``
    10d3a3d28, be13a5c03, 6b89c7814 for Sessions 31-33, cdd310134 for Session 39, the CLI writer of Sessions 40-44,
    and the v0.14.5 CLI for Session 50): a record slot's input is the CLI input of that position
    (:func:`cli_input_record_key`), the Circular one the first; a table slot's file is the table the request reads
    (:func:`cli_table_file_names`)."""

    request = session.get("renderRequest")
    records = request.get("records") if isinstance(request, Mapping) else None
    if not isinstance(records, list):
        return {}
    names = cli_table_file_names(session)
    for slot, name, _argument in _cli_file_bindings(session):
        if linear := _LINEAR_FILE_BINDING_SLOT.fullmatch(slot):
            index, field_name = int(linear.group(1)), linear.group(2)
        elif circular := _CIRCULAR_FILE_BINDING_SLOT.fullmatch(slot):
            index, field_name = int(circular.group(2) or 0), circular.group(1)
        else:
            continue
        if resource_id := record_file_resource_id(records, cli_input_record_key(index), field_name):
            names.setdefault(resource_id, name)
    return names


def record_file_resource_id(records: object, record_key: str, field_name: str) -> str:
    """The resource ID of the file ``field_name`` ("gb", "gff" or "fasta": the file of a File card or of a CLI file
    slot) of the input ``record_key`` (a File card's uid) in a canonical request's ``records``: the first record
    keyed ``record_key`` or "<record_key>:<k>" (an input expands into one record per record of its file, review r6b
    N-1); "" where no such record has such a file. A record of a request that stores no record key (schema 1) has
    the key the request decoder gives it, that of the CLI input of its position."""

    record = next((
        item for position, item in enumerate(records if isinstance(records, list) else ())
        if isinstance(item, Mapping) and isinstance(key := item.get("recordKey", cli_input_record_key(position)), str)
        and (key == record_key or key.startswith(f"{record_key}{EXPANDED_RECORD_KEY_SEPARATOR}"))
    ), None)
    source = record.get("source") if isinstance(record, Mapping) else None
    if not isinstance(source, Mapping):
        return ""
    source_field = RECORD_SOURCE_SLOT_FIELDS.get(str(source.get("kind")), {}).get(field_name)
    resource_id = source.get(source_field) if source_field else None
    return resource_id if isinstance(resource_id, str) else ""


def _without_resource_id_prefix(resource_id: str, name: str) -> str:
    """``name`` without each leading "<resource ID>-" while a name remains: the Web writer names a resource
    "<ID>-<file>". Web Load shows a resource that stores no name so: ``withoutResourceIdPrefix`` in
    ``services/loaded-resource-names.js``, which also serves the Sessions 46-51 the Web reads without Python. The
    vector of the tools/twins.json row ``vector:tests/fixtures/resource-id-prefix-vectors.json`` pins both."""

    prefix = f"{resource_id}-"
    while name.startswith(prefix) and len(name) > len(prefix):
        name = name[len(prefix):]
    return name


def loaded_resource_file_name(resource_id: str, stored_name: str, original: object = None, *, cli_name: str = "") -> str:
    """The name Web Load gives the file of a resource where no Web file binding names it (``loadedResourceFileName``
    in ``services/loaded-resource-names.js``): its ``webFiles.resourceOriginalNames`` entry ``original``, else
    (:func:`reads_cli_file_bindings`) ``cli_name``, the CLI file binding of its record or table slot, else its stored
    name without the "<resource ID>-" prefix its writer gave it."""

    return (original if isinstance(original, str) else "") or cli_name or _without_resource_id_prefix(
        resource_id, stored_name,
    )


def held_resource_names(
    resources: Mapping[str, Mapping[str, object]], *sessions: Mapping[str, object], drawing_id: str | None,
) -> dict[str, frozenset[str]]:
    """The name Web Load gives the drawing ``drawing_id``'s reference to each resource of ``resources`` (descriptors,
    by resource ID) in the Sessions ``sessions`` (documents or one drawing's views):
    :func:`drawing_loaded_resource_names` of each one's view of that drawing (:func:`gbdraw.session_drawings.drawing_names_view`), so that drawing's own
    Web file binding name first, else the name Load gives a request's reference. A file written for that drawing
    shares a held resource only under one of them (:class:`gbdraw.session_resources.SessionResourceTable`, D-44,
    D-48, D-53): the file a replay of the drawing reads under that name is the resource's own (review r6b N-2).
    Another drawing's binding names a file of that drawing only (review r5b B-2). Each Session names the resources
    ``resources``, held there or not; with no Sessions, a resource is named by its stored name without the
    "<resource ID>-" prefix its writer gave it."""

    names: dict[str, set[str]] = {resource_id: set() for resource_id in resources}
    for session in sessions:
        # The Session names these resources, whether or not it holds their descriptors itself.
        view = {**drawing_names_view(session, drawing_id), "resources": resources}
        for resource_id, name in drawing_loaded_resource_names(view).items():
            names[resource_id].add(name)
    return {
        resource_id: frozenset(
            names[resource_id] or {loaded_resource_file_name(resource_id, str(descriptor.get("name") or ""))},
        ) - {""}
        for resource_id, descriptor in resources.items()
    }


def reads_cli_file_bindings(view: Mapping[str, object]) -> bool:
    """Whether Web Load names the files of one drawing's view (of a Session 51, or a Session 31-50) by its CLI file
    bindings where no other name is stored (:func:`loaded_resource_names` with ``cli_file_bindings``): a Session 31-45,
    which Python moves to the current writer (OV-3660), and a Session 46-50 that stores no file name (every CLI
    Session 46-50; a Web one without stored names gets the names the Web shows it by), whose Web Load stores the names
    Python gives (:func:`gbdraw.session.mode_scoped_file_names`). The Web names the
    files of any other Session itself, and reads no CLI file binding."""

    version = view.get("version")
    if not isinstance(version, int):
        return False
    return version < MODE_SCOPED_SESSION_MIN_VERSION or (
        version <= MODE_SCOPED_SESSION_MAX_VERSION and not _stored_original_names(view.get("webFiles"))
    )


def drawing_loaded_resource_names(view: Mapping[str, object]) -> dict[str, str]:
    """:func:`loaded_resource_names` of one drawing's view (of a Session 51, or a Session 31-50), with its CLI file
    bindings where Web Load reads them (:func:`reads_cli_file_bindings`)."""

    return loaded_resource_names(view, cli_file_bindings=reads_cli_file_bindings(view))


def loaded_resource_names(session: Mapping[str, object], *, cli_file_bindings: bool) -> dict[str, str]:
    """The name Web Load gives each file of ``session`` (a document or one drawing's view), by resource ID: the name
    the request decoder reads a file's name rules from (a depth file named .bed) and the replay's input summary
    shows (OV-3660, OV-3686).

    Each resource is named in the order Web Load names it (``resolveResourceFile`` and, for a table the request
    reads, ``requestTableFile`` in ``services/session-request.js``): by the name its Web file binding gives it, else
    (:func:`loaded_resource_file_name`) by its ``webFiles.resourceOriginalNames`` entry (the CLI writer stores the
    file each table option read, :func:`cli_table_file_names`), else (``cli_file_bindings``, which the Web never
    reads: a Session 31-45, which Python moves to the current writer for Web Load, storing these names, and a Session
    46-50 that stores no name, whose Web Load stores them, :func:`gbdraw.session.mode_scoped_file_names`;
    :func:`reads_cli_file_bindings`) by the CLI file binding of its record or table slot, else by its stored name
    without the "<resource ID>-" prefix its writer gave it (Sessions 31-33 stored no
    name: 06e131414 added them for Session 34). A resource that gets no name is left out. Both sides read each name as
    stored (``nameAsStored`` in ``services/loaded-resource-names.js``), so a name keeps its folder, spaces and control
    characters; no read name becomes a path (a copy is named apart from it).
    """

    web_files, resources = session.get("webFiles"), session.get("resources")
    if not isinstance(resources, Mapping):
        return {}
    stored = _stored_original_names(web_files)
    bound: dict[str, str] = {}
    _binding_names(web_files.get("bindings") if isinstance(web_files, Mapping) else None, bound)
    cli = _cli_binding_names(session) if cli_file_bindings else {}
    names: dict[str, str] = {}
    for resource_id, descriptor in resources.items():
        if not isinstance(resource_id, str) or not isinstance(descriptor, Mapping):
            continue
        own = descriptor.get("name")
        if name := bound.get(resource_id) or loaded_resource_file_name(
            resource_id, own if isinstance(own, str) else "", stored.get(resource_id),
            cli_name=cli.get(resource_id, ""),
        ):
            names[resource_id] = name
    return names


def _stored_original_names(web_files: object) -> dict[str, object]:
    """``webFiles.resourceOriginalNames`` as stored, by resource ID."""

    value = web_files.get("resourceOriginalNames") if isinstance(web_files, Mapping) else None
    return {
        resource_id: name for resource_id, name in (value.items() if isinstance(value, Mapping) else ())
        if isinstance(resource_id, str)
    }


def loaded_resource_display_names(session: Mapping[str, object], *, cli_file_bindings: bool) -> dict[str, object]:
    """The name each file of ``session`` (a document or one drawing's view) is shown by, as
    ``webFiles.resourceOriginalNames``: what `gbdraw render --session` and Web Load read (OV-3660, OV-3686).

    The names are :func:`loaded_resource_names`; a resource whose own stored name is the one shown gets no entry
    unless it stored one.
    """

    resources = session.get("resources")
    if not isinstance(resources, Mapping):
        return {}
    names: dict[str, object] = _stored_original_names(session.get("webFiles"))
    for resource_id, shown in loaded_resource_names(session, cli_file_bindings=cli_file_bindings).items():
        descriptor = resources[resource_id]
        if shown != str(descriptor.get("name") or "") or resource_id in names:
            names[resource_id] = shown
    return names


# Similarity-alignment flags a projected source session drops from its argv:
# the current flag and the spellings that legacy sessions carry.
_SIMILARITY_ALIGNMENT_FLAGS = frozenset(
    {
        "--similarity_alignment_feature",
        "--align_orthogroup_feature",
        "--align-orthogroup-feature",
    }
)
# Their spellings ``--<flag>=<value>``.
_SIMILARITY_ALIGNMENT_FLAG_PREFIXES = tuple(f"{flag}=" for flag in _SIMILARITY_ALIGNMENT_FLAGS)


class LegacySourceRead(NamedTuple):
    """One source read of a Session without a feature catalog, as the Web reads it."""

    resource_id: str
    region_spec: str | None
    record_selector: str | None
    reverse: bool


def legacy_source_reads(request: Mapping[str, Any]) -> tuple[LegacySourceRead, ...] | None:
    """The source reads that name a catalog-less Session's features again.

    Web Load reads each GenBank source with the crop and orientation of its
    request record (``extractSessionSourceFeatures``): a Circular source whole,
    a Linear one with ``<start>-<end>[:rc]`` and no reverse flag when it is
    cropped, otherwise with the record's reverse flag, and with its record
    selector (``recordId`` value or ``#<index + 1>``). None when a source is
    not GenBank or a crop has one endpoint, where the Web reads nothing, or a
    record index is not an integer, which the request decode rejects.
    """

    records = request.get("records")
    if not isinstance(records, list) or not records:
        return None
    linear = request.get("mode") == "linear"
    reads: list[LegacySourceRead] = []
    for record in records if linear else records[:1]:
        record = record if isinstance(record, Mapping) else {}
        source = record.get("source")
        if not isinstance(source, Mapping) or source.get("kind") != "genbank":
            return None
        if not linear:
            reads.append(LegacySourceRead(str(source.get("resourceId")), None, None, False))
            continue
        windows = stored_record_windows(record)
        if len(windows) > 1:
            return None  # Several windows came after catalogs; the Web reads no source for them.
        region_value = record.get("region")
        # A schema <= 9 region may name its record; schema 10 names it by the record's selector.
        region_selector = region_value.get("selector") if isinstance(region_value, Mapping) else None
        presentation = record.get("presentation")
        presentation = presentation if isinstance(presentation, Mapping) else {}
        selector = region_selector or record.get("selector")
        selector = selector if isinstance(selector, Mapping) else {}
        record_selector = ""
        if selector.get("kind") == "recordId":
            record_selector = str(selector.get("value") or "")
        elif selector.get("kind") == "recordIndex":
            index = selector.get("index")
            if isinstance(index, bool) or not isinstance(index, int):
                return None  # Invalid; the request decode names it.
            record_selector = f"#{index + 1}"
        window = windows[0] if windows else StoredRecordWindow(start=None, end=None, reverseComplement=None, column=None)
        reverse = bool(window["reverseComplement"] or presentation.get("reverseComplement"))
        start, end = window["start"], window["end"]
        if (start is None) != (end is None):
            return None
        reads.append(
            LegacySourceRead(
                str(source.get("resourceId")),
                f"{start}-{end}{':rc' if reverse else ''}" if start is not None else None,
                record_selector or None,
                reverse and start is None,
            )
        )
    return tuple(reads)


def read_legacy_source_features(
    session: Mapping[str, Any], resource_paths: Mapping[str, Path]
) -> dict[str, list[dict[str, Any]]] | None:
    """Read a catalog-less Session's sources again for its rendered-ID edits
    and its ``hash`` color rules.

    The twin of Web Load's source read (``extractSessionSourceFeatures``) with
    the reads of :func:`legacy_source_reads`: ``extractedFeatures`` and
    ``biologicalFeatures`` of every source, each named by its source hash and,
    for Linear, its input (``fileIdx``). None when the Session saved a catalog
    or neither a rendered-ID edit nor a ``hash`` color rule, or a source cannot
    be read; the migrations then use the saved feature metadata. The Web's last
    fallback, the features of the saved SVG (its recovery plan), is not read.
    """

    features = session.get("features")
    config = session.get("config")
    editor_state = session.get("editorState")
    if not (
        isinstance(features, Mapping)
        and any(
            isinstance(features.get(field), Mapping) and features[field]
            for field in RETIRED_RENDERED_ID_FEATURE_FIELDS
        )
    ) and not (isinstance(config, Mapping) and has_hash_color_rules(config.get("rules"))):
        return None
    if isinstance(editor_state, Mapping) and isinstance(editor_state.get("featureCatalog"), Mapping):
        return None
    request = session.get("renderRequest")
    reads = legacy_source_reads(request) if isinstance(request, Mapping) else None
    if reads is None:
        return None
    return _read_sources_again(
        reads, resource_paths, linear=cast(Mapping[str, Any], request).get("mode") == "linear"
    )


def read_request_less_source_features(
    session: Mapping[str, Any], temporary_directory: str | Path | None = None
) -> dict[str, list[dict[str, Any]]] | None:
    """Read a Session 27-30's Linear sources again for its ``hash`` color rules.

    Such a Session (release 0.13.0) has no request: its Linear cards give the
    records (``_legacy_linear_request_records``) and embed their GenBank
    files. Web Load before the Worker route read them again with the cards'
    crops and orientations (``extractSessionSourceFeatures``), so a rule saved
    with a drawn hash took its source hash (OV-2043, D-15-152). They are read
    with the reads of :func:`legacy_source_reads`, in a temporary directory
    under ``temporary_directory``, only when a rule needs a drawn hash
    (:func:`gbdraw.session_io.request_less_hash_rules_need_drawn_hashes`), the
    Session's figure is Linear (``session_mode``: its invocation's mode, else
    the shown mode, whose cards then give the rule's records) and every card is a GenBank one, as the Web read them. None otherwise, or when
    a source cannot be read; the migration then uses the saved feature
    metadata.
    """

    version = session.get("version")
    ui_value = session.get("ui")
    ui: Mapping[str, Any] = ui_value if isinstance(ui_value, Mapping) else {}
    if not (
        isinstance(version, int)
        and version < CANONICAL_SESSION_MIN_VERSION
        and session_mode(session) == "linear"
        and (ui.get("lInputType") or "gb") == "gb"
        and request_less_hash_rules_need_drawn_hashes(session)
    ):
        return None
    reads = legacy_source_reads(
        {"mode": "linear", "records": _legacy_linear_request_records(session.get("files"))}
    )
    if reads is None:
        return None
    with tempfile.TemporaryDirectory(dir=temporary_directory) as directory:
        resource_paths: dict[str, Path] = {}
        for index, read in enumerate(reads):
            entry = get_session_slot(session, read.resource_id)
            data = _embedded_entry_bytes(entry) if isinstance(entry, Mapping) else None
            if data is None:
                return None
            path = Path(directory) / f"seq_{index}.gb"
            path.write_bytes(data)
            resource_paths[read.resource_id] = path
        return _read_sources_again(reads, resource_paths, linear=True)


def _read_sources_again(
    reads: Sequence[LegacySourceRead], resource_paths: Mapping[str, Path], *, linear: bool
) -> dict[str, list[dict[str, Any]]] | None:
    """The features of ``reads`` through the diagram Worker's extraction
    (``extract_features_from_genbank_payload``), each named by its source
    hash and, for Linear, its input (``fileIdx``). None when a source cannot
    be read."""

    from gbdraw.web_support.feature_metadata import extract_features_from_genbank_payload

    read_again: dict[str, list[dict[str, Any]]] = {"extractedFeatures": [], "biologicalFeatures": []}
    for input_index, read in enumerate(reads):
        path = resource_paths.get(read.resource_id)
        if path is None:
            return None
        try:
            payload = extract_features_from_genbank_payload(
                path,
                read.region_spec,
                read.record_selector,
                read.reverse,
                include_biological_features=True,
            )
        except Exception as exc:  # The Web reads no source that fails.
            logger.debug("Session source %s could not be read again: %s", read.resource_id, exc)
            return None
        listed = payload.get("features")
        biological = payload.get("biological_features")
        if not isinstance(listed, list):
            return None
        if not isinstance(biological, list) or not (biological or not listed):
            biological = listed
        for key, entries in (("extractedFeatures", listed), ("biologicalFeatures", biological)):
            for entry in entries:
                feature = dict(entry)
                stable_id = str(
                    next(
                        (
                            feature[field]
                            for field in ("stable_feature_id", "stableFeatureId", "stable_svg_id", "svg_id")
                            if feature.get(field)
                        ),
                        "",
                    )
                ).strip()
                if linear:
                    feature["fileIdx"] = input_index
                feature.update(svg_id=stable_id, stable_svg_id=stable_id, stable_feature_id=stable_id)
                read_again[key].append(feature)
    return read_again


class DraftMigrationRepair(TypedDict):
    """What a draft migration could not keep as stored, as the Web's Load
    repair record (``LoadRepair`` in ``web/js/utils/load-repairs.js``) that
    Web Load reports for the same migration."""

    code: Literal["feature-edit-unmatched", "feature-visibility-narrowed", "hash-selector-unmapped"]
    path: Literal["features", "features.featureVisibilityOverrides", "config.rules"]
    effect: Literal["dropped", "changed"]
    count: int


@dataclass
class DraftMigrationReport:
    """What the draft migrations of a Session 27-44 tell Web Load: the repairs
    it lists before the commit, and how many ``hash=`` annotation targets
    moved to their source feature, which its notice after Load names."""

    repairs: list[DraftMigrationRepair] = field(default_factory=list)
    moved_annotation_targets: int = 0


def session_draft_migration_repairs(migration: SessionDraftMigration) -> tuple[DraftMigrationRepair, ...]:
    """The Load repairs of the draft migrations that
    :func:`log_session_draft_migration` reports as warnings."""

    repairs: list[DraftMigrationRepair] = []
    if migration.dropped_feature_edit_count:
        repairs.append({"code": "feature-edit-unmatched", "path": "features", "effect": "dropped",
                        "count": migration.dropped_feature_edit_count})
    if migration.narrowed_visibility_count:
        repairs.append({"code": "feature-visibility-narrowed", "path": "features.featureVisibilityOverrides",
                        "effect": "changed", "count": migration.narrowed_visibility_count})
    if migration.unmapped_hash_selector_count:
        repairs.append({"code": "hash-selector-unmapped", "path": "config.rules", "effect": "changed",
                        "count": migration.unmapped_hash_selector_count})
    return tuple(repairs)


def log_session_draft_migration(migration: SessionDraftMigration, source_version: int) -> None:
    """Report what the draft migrations of a Session 27-44 changed or could not move."""

    if migration.dropped_feature_edit_count:
        logger.warning(
            "%d feature edit(s) from Session version %d could not "
            "be matched to a feature of its saved diagram and were dropped "
            "from the written Session.",
            migration.dropped_feature_edit_count,
            source_version,
        )
    if migration.narrowed_visibility_count:
        logger.warning(
            "%d Feature visibility edit(s) from Session version %d "
            "hid every feature with the same hash; in the written Session "
            "each applies only to the feature that was edited.",
            migration.narrowed_visibility_count,
            source_version,
        )
    if migration.unmapped_hash_selector_count:
        logger.warning(
            "%s",
            unmapped_hash_selector_warning(
                migration.unmapped_hash_selector_count, source_version
            ),
        )
    if migration.migrated_annotation_count:
        logger.info(
            "%d annotation(s) from Session version %d named a feature "
            "by hash=; in the written Session each names that feature by "
            "its source.",
            migration.migrated_annotation_count,
            source_version,
        )


def _inline_files_at_decoded_size(value: Any) -> Any:
    """A Session 27-30 ``files`` value whose inline files declare the size of
    their decoded bytes.

    The Web reader of these versions read an inline file's bytes and ignored
    its stored ``size`` (OV-1993, D-15-144); the resource it becomes is checked
    against this size. Bytes that do not decode keep the stored size, and
    Sessions 31 and later keep their declared sizes.
    """

    if isinstance(value, list):
        return [_inline_files_at_decoded_size(item) for item in value]
    if not isinstance(value, Mapping):
        return value
    if "data" in value:
        data = _embedded_entry_bytes(value)
        return dict(value) if data is None else {**value, "size": len(data)}
    return {key: _inline_files_at_decoded_size(item) for key, item in value.items()}


def project_session_adjunct_for_current_write(
    session: Mapping[str, object],
    resources: SessionResources,
    *,
    source_version: int,
    source_features: Mapping[str, object] | None = None,
    report: DraftMigrationReport | None = None,
) -> tuple[dict[str, object], dict[str, object] | None]:
    """Detach non-canonical state and migrate released Web-owned field names.

    ``source_features`` are the Session's sources read again
    (:func:`read_legacy_source_features`) for the rendered-ID edits of a
    Session without a feature catalog. What the draft migrations tell Load
    is added to ``report`` when it is given. ``resources`` are the Session's:
    its Web file inventory names their bytes' sources.
    """

    adjunct = {
        key: value
        for key, value in session.items()
        if key not in {"format", "version", "createdAt", "renderRequest", "resources", "files"}
    }
    if source_version < MODE_SCOPED_SESSION_MIN_VERSION:
        _migrate_flat_draft_fields(
            adjunct, session, source_version=source_version, source_features=source_features, report=report
        )
    _drop_legacy_similarity_alignment(adjunct, session)
    _promote_schema_3_feature_catalog(adjunct)
    web_file_inventory = _project_web_file_inventory(session, resources)
    if source_version < CURRENT_AUTHORITY_SESSION_MIN_VERSION:
        web_file_inventory = _project_pre_authority_fields(
            adjunct, session, source_version=source_version, web_file_inventory=web_file_inventory
        )
    return _split_session_adjunct(adjunct, session, source_version), web_file_inventory


def _migrate_flat_draft_fields(
    adjunct: dict[str, object],
    session: Mapping[str, object],
    *,
    source_version: int,
    source_features: Mapping[str, object] | None,
    report: DraftMigrationReport | None,
) -> None:
    """Install in ``adjunct`` the flat draft fields of a Session 27-44 after
    the older draft migrations, logged and added to ``report``.

    The migrations run in Web Load's order: the rendered-ID edit maps become
    identity drafts through the Session's saved catalog (or its sources read
    again, or its saved feature metadata), and a hash= annotation target
    moves to its source feature where that catalog makes the figure certain
    (R-7). The request keeps the targets that drew the figure.
    """

    migration = migrate_session_flat_draft(session, source_features=source_features)
    for key in sorted(FLAT_DRAFT_TOP_LEVEL_FIELDS):
        if key in migration.session:
            adjunct[key] = migration.session[key]
        else:
            adjunct.pop(key, None)
    log_session_draft_migration(migration, source_version)
    if report is not None:
        report.repairs.extend(session_draft_migration_repairs(migration))
        report.moved_annotation_targets += migration.migrated_annotation_count


def _drop_legacy_similarity_alignment(adjunct: dict[str, object], session: Mapping[str, object]) -> None:
    """Remove from ``adjunct`` the similarity alignment that the typed request
    now holds: the drawing's alignment target and the CLI flags that set it.

    The alignment target moves into the typed request; with no request it has
    nowhere to move, so the drawing keeps it, as Web Load did (D-15-147).
    """

    orthogroup_state = adjunct.get("orthogroupState")
    if isinstance(orthogroup_state, Mapping) and isinstance(session.get("renderRequest"), Mapping):
        projected_orthogroup_state = dict(orthogroup_state)
        projected_orthogroup_state.pop("selectedOrthogroupAlignmentFeature", None)
        adjunct["orthogroupState"] = projected_orthogroup_state
    cli_invocation = adjunct.get("cliInvocation")
    if not isinstance(cli_invocation, Mapping):
        return
    projected_invocation = dict(cli_invocation)
    args = cli_invocation.get("args")
    bindings = cli_invocation.get("fileBindings")
    if isinstance(args, list):
        projected_args, retained_indexes = _args_without_similarity_alignment(args)
        projected_invocation["args"] = projected_args
        if isinstance(bindings, list):
            projected_invocation["fileBindings"] = _bindings_of_retained_args(bindings, retained_indexes)
    adjunct["cliInvocation"] = projected_invocation


def _args_without_similarity_alignment(args: list[object]) -> tuple[list[str], dict[int, int]]:
    """``args`` as strings without the similarity-alignment flags and their
    values, and the new index of each argument kept, by its old index."""

    projected_args: list[str] = []
    retained_indexes: dict[int, int] = {}
    index = 0
    while index < len(args):
        token = str(args[index])
        if token in _SIMILARITY_ALIGNMENT_FLAGS:
            index += 2
            continue
        if token.startswith(_SIMILARITY_ALIGNMENT_FLAG_PREFIXES):
            index += 1
            continue
        retained_indexes[index] = len(projected_args)
        projected_args.append(token)
        index += 1
    return projected_args, retained_indexes


def _bindings_of_retained_args(bindings: list[object], retained_indexes: dict[int, int]) -> list[object]:
    """The CLI file bindings with each ``argIndex`` moved to its argument's
    new index; a binding of a dropped argument is refused."""

    projected_bindings: list[object] = []
    for binding in bindings:
        if not isinstance(binding, Mapping):
            projected_bindings.append(binding)
            continue
        arg_index = binding.get("argIndex")
        if arg_index not in retained_indexes:
            raise ValidationError(
                "Legacy similarity alignment cannot own a CLI file binding.",
                diagnostic=_SESSION_INVALID,
            )
        projected_bindings.append({**dict(binding), "argIndex": retained_indexes[arg_index]})
    return projected_bindings


def _promote_schema_3_feature_catalog(adjunct: dict[str, object]) -> None:
    """Promote a schema 3 feature catalog in ``adjunct`` to the Session 46-50
    schema the adjunct moves through (D5)."""

    editor_state_value = adjunct.get("editorState")
    if not isinstance(editor_state_value, Mapping):
        return
    editor_state = dict(editor_state_value)
    catalog = editor_state.get("featureCatalog")
    if isinstance(catalog, Mapping) and catalog.get("schema") == 3:
        from gbdraw.web_support.feature_catalog import (
            promote_legacy_feature_catalog,
        )

        editor_state["featureCatalog"] = promote_legacy_feature_catalog(catalog, schema=SEQUENCE_FEATURE_CATALOG_SCHEMA)
        adjunct["editorState"] = editor_state


def _project_pre_authority_fields(
    adjunct: dict[str, object],
    session: Mapping[str, object],
    *,
    source_version: int,
    web_file_inventory: dict[str, object] | None,
) -> dict[str, object] | None:
    """Move the draft ``config``, ``ui`` and ``webFiles`` of a Session older
    than the current authority to the current writer; returns the Web file
    inventory the written Session keeps."""

    config = adjunct.get("config")
    if isinstance(config, Mapping):
        source_files = (
            session.get("files")
            if source_version >= CANONICAL_SESSION_MIN_VERSION
            else _inline_files_at_decoded_size(session.get("files"))
        )
        has_source_file_inventory = (
            isinstance(source_files, Mapping) and bool(source_files)
        ) or web_file_inventory is not None
        migrated_config, migrated_files = (
            migrate_legacy_linear_comparison_draft_for_current_writer(
                config,
                source_files
                if isinstance(source_files, Mapping)
                else (web_file_inventory or {}),
                force_web_draft=(
                    isinstance(config.get("linearRecordLayout"), Mapping)
                    or not isinstance(config.get("cliOptions"), Mapping)
                ),
            )
        )
        adjunct["config"] = migrated_config
        web_file_inventory = migrated_files if has_source_file_inventory else None
    else:
        adjunct.pop("config", None)
    ui = adjunct.get("ui")
    if isinstance(ui, Mapping):
        adjunct["ui"] = {key: value for key, value in ui.items() if key != "blastSource"}
    else:
        adjunct.pop("ui", None)
    web_files = adjunct.get("webFiles")
    if isinstance(web_files, Mapping):
        adjunct["webFiles"] = _web_files_without_comparison_files(web_files, web_file_inventory)
    return web_file_inventory


def _web_files_without_comparison_files(
    web_files_value: Mapping[str, object], web_file_inventory: dict[str, object] | None
) -> dict[str, object]:
    """``webFiles`` without the comparison files that a Session older than the
    current authority bound: no bindings at all when the written Session keeps
    a Web file inventory."""

    web_files = dict(web_files_value)
    bindings_value = web_files.get("bindings")
    if isinstance(bindings_value, Mapping):
        bindings = dict(bindings_value)
        bindings.pop("linearCanonicalComparisons", None)
        if web_file_inventory is not None:
            bindings = {}
        else:
            linear_sequences = bindings.get("linearSeqs")
            if isinstance(linear_sequences, list):
                bindings["linearSeqs"] = _entries_without_fields(
                    linear_sequences, frozenset({"blast", "losat_filename"})
                )
            bindings["linearComparisons"] = []
        web_files["bindings"] = bindings
    metadata_value = web_files.get("linearRecordMetadata")
    if isinstance(metadata_value, list):
        web_files["linearRecordMetadata"] = _entries_without_fields(
            metadata_value, frozenset({"losatFilename", "losat_filename"})
        )
    return web_files


def _without_fields(mapping: Mapping[str, object], fields: frozenset[str]) -> dict[str, object]:
    """``mapping`` without ``fields``, in its order."""

    return {key: value for key, value in mapping.items() if key not in fields}


def _entries_without_fields(entries: list[object], fields: frozenset[str]) -> list[object]:
    """``entries`` with ``fields`` removed from each mapping; other entries as they are."""

    return [_without_fields(entry, fields) if isinstance(entry, Mapping) else entry for entry in entries]


# The group name and description edits a Session 27-44 holds in
# ``orthogroupState`` (the ones Web Load read, OV-1929 d).
_ORTHOGROUP_STATE_NAME_FIELDS = ("orthogroupNameOverrides", "orthogroupDescriptionOverrides")


def _with_group_names_in_web_edits(adjunct: dict[str, Any]) -> dict[str, Any]:
    """Move the group names a flat draft's ``orthogroupState`` holds into its
    ``config.webEdits``, which the split gives the Linear drawing (Session 46
    keeps them there, ``SessionOrthogroupState``); a field the state holds
    wins over the draft's. A Session without a draft ``config`` has no names.
    """

    state = adjunct.get("orthogroupState")
    config = adjunct.get("config")
    if not isinstance(state, Mapping) or not isinstance(config, Mapping):
        return adjunct
    held = {field: state[field] for field in _ORTHOGROUP_STATE_NAME_FIELDS if field in state}
    if not held:
        return adjunct
    web_edits = config.get("webEdits")
    kept = dict(web_edits) if isinstance(web_edits, Mapping) else {}
    return {**adjunct, "config": {**config, "webEdits": {**kept, **held}}}


def _split_session_adjunct(
    adjunct: dict[str, Any],
    session: Mapping[str, Any],
    source_version: int,
) -> dict[str, Any]:
    """Move an older source's flat draft into the mode slices, with the
    Legend edits keyed by row key (Session 47).

    A Session 46 source keeps its ``modes`` (and ``otherModeResult``); only its
    Legend edits move. Each mode's Depth sources are counted in the source's
    bindings.
    """

    if source_version >= ROW_KEYED_LEGEND_SESSION_MIN_VERSION:
        return adjunct
    if source_version >= MODE_SCOPED_SESSION_MIN_VERSION:
        return session_legend_edits_by_row_key(adjunct)[0]
    web_files = session.get("webFiles")
    bindings = web_files.get("bindings") if isinstance(web_files, Mapping) else None
    return session_legend_edits_by_row_key(split_draft_into_modes(
        _with_group_names_in_web_edits(adjunct),
        committed_mode=session_mode(session),
        depth_sources=session_depth_source_widths(
            bindings if isinstance(bindings, Mapping) else session.get("files")
        ),
        palette_colors=mode_split_palette_colors(adjunct.get("config")),
    ))[0]


def _draft_config_with_current_anchor_mode(config: DraftConfig, path: str) -> DraftConfig:
    """``config`` with the anchor mode the Linear settings bind
    (``losat.blastp.collinearAnchorMode``) read as its replacement."""

    from gbdraw.session_request_codec import read_retired_anchor_mode

    losat = config.get("losat")
    if not isinstance(losat, Mapping):
        return config
    blastp = losat.get("blastp")
    if not isinstance(blastp, Mapping) or "collinearAnchorMode" not in blastp:
        return config
    mode = read_retired_anchor_mode(blastp["collinearAnchorMode"], path=f"{path}.losat.blastp.collinearAnchorMode")
    return {**config, "losat": {**losat, "blastp": {**blastp, "collinearAnchorMode": mode}}}


def session_with_current_anchor_modes(session: Mapping[str, object]) -> dict[str, object]:
    """``session`` with each retired spelling of the Collinear anchor mode
    replaced, in the requests and drafts, each replacement logged as a warning.

    Kept as stored: ``cliInvocation.args``, the identities of derived entries,
    and draft values that are not a retired spelling.
    """

    from gbdraw.session_request_codec import request_with_current_anchor_modes

    return session_with_stored_settings_replaced(
        session,
        request=request_with_current_anchor_modes,
        draft_config=_draft_config_with_current_anchor_mode,
    )


# ``--definition_font_size`` and the other ``gbdraw circular`` option that shares
# a prefix of it longer than "--d" (argparse takes a prefix that names one option);
# the CLI parser is above this layer, and a test compares the two.
_DEFINITION_FONT_OPTION = "--definition_font_size"
_DEFINITION_FONT_OPTION_RIVALS = ("--default_colors",)


def cli_definition_font_spellings() -> frozenset[str]:
    """Each spelling of ``--definition_font_size`` that ``gbdraw circular``
    takes: the full name and each prefix of it that names no other option. Web
    Load asks Python to read a CLI Session's definition font only for a command
    that holds one (generated into the Web's contracts)."""

    return frozenset(
        _DEFINITION_FONT_OPTION[:end]
        for end in range(3, len(_DEFINITION_FONT_OPTION) + 1)
        if not any(rival.startswith(_DEFINITION_FONT_OPTION[:end]) for rival in _DEFINITION_FONT_OPTION_RIVALS)
    )


def _definition_font_values(args: Sequence[object]) -> list[str]:
    """The values that ``args`` gives ``--definition_font_size``, as argparse
    reads them: one of its spellings (``cli_definition_font_spellings``),
    followed by its value or ``=value``."""

    spellings = cli_definition_font_spellings()
    values: list[str] = []
    for index, token in enumerate(args):
        name, equals, value = str(token).partition("=")
        if name not in spellings:
            continue
        if equals:
            values.append(value)
        elif index + 1 < len(args):
            values.append(str(args[index + 1]))
    return values


def _drawing_cli_args(session: Mapping[str, object], path: str) -> list[object] | None:
    """The arguments of the CLI command that drew the request at ``path`` of a
    Session 31-50, when a Circular command drew it: the drawing's own
    ``cliInvocation`` (the top level's, or ``otherModeResult``'s), else, for the
    top-level drawing of a Session without one, ``config.cliOptions.rawArgs``."""

    holder = session.get("otherModeResult") if path.startswith("otherModeResult.") else session
    invocation = holder.get("cliInvocation") if isinstance(holder, Mapping) else None
    if isinstance(invocation, Mapping):
        args = invocation.get("args")
        return args if invocation.get("mode") == "circular" and isinstance(args, list) else None
    if holder is not session:
        return None
    config = session.get("config")
    cli_options = config.get("cliOptions") if isinstance(config, Mapping) else None
    raw_args = cli_options.get("rawArgs") if isinstance(cli_options, Mapping) else None
    return raw_args if isinstance(raw_args, list) else None


def session_with_cli_definition_fonts(session: Mapping[str, object]) -> dict[str, object]:
    """``session`` (a Session 31-50) with the Circular definition font size that
    each drawing's CLI command set, as a config override of that drawing's
    request when its overrides do not set one (OV-3323).

    The CLI writers of those Sessions (released: v0.14.0 to v0.14.5, Sessions
    48-50) kept ``--definition_font_size`` only in the drawing's
    ``cliInvocation.args`` and wrote the font into the full config whether it was
    set or not. As an override, a size the command set, 18 included, reads as
    set; without one the figure is Auto. The last value is the one the command
    drew. A drawing reads only its own CLI record, and only a Circular command's.
    """

    def request_with_font(request: Mapping[str, object], path: str) -> Mapping[str, object]:
        options = request.get("diagramOptions")
        args = _drawing_cli_args(session, path)
        if request.get("mode") != "circular" or not isinstance(options, Mapping) or args is None:
            return request
        values = _definition_font_values(args)
        stored = options.get("configOverrides")
        overrides = dict(stored) if isinstance(stored, Mapping) else {}
        if not values or overrides.get(DEFINITION_FONT_PATH) is not None:
            return request
        size = parse_ascii_float(values[-1])
        if size is None:
            raise ValidationError(
                f"{path}: the CLI --definition_font_size is not a number: {values[-1]!r}.",
                diagnostic=_SESSION_INVALID,
            )
        return {**request, "diagramOptions": {**options, "configOverrides": {**overrides, DEFINITION_FONT_PATH: size}}}

    return session_with_stored_settings_replaced(
        session,
        request=request_with_font,
        draft_config=lambda config, _path: config,
    )


def with_current_artifacts(
    fields: Mapping[str, Any],
    *,
    losat_cache_entries: Sequence[Mapping[str, Any]],
    protein_identity_manifest: Mapping[str, Any] | None,
    losat_derived_cache_entries: Sequence[Mapping[str, Any]] = (),
    legacy_protein_raw_candidates: Sequence[Mapping[str, Any]] = (),
    legacy_protein_derived_evidence: Sequence[Mapping[str, Any]] = (),
    protein_id_map: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """``fields`` with the LOSAT artifacts of a fresh render or migration.

    The legacy protein IDs that the migration resolved are rewritten first,
    in ``fields`` and in the derived entries. The derived cache holds
    ``losat_derived_cache_entries``: a replay and an upgrade of an older
    Session pass the Session's own (validated by ``CurrentRequestArtifacts``),
    and a fresh render passes the ones it built, or none.
    """

    updated = dict(fields)
    if protein_id_map:
        from gbdraw.api.session_compat import rewrite_protein_artifact_references

        updated = rewrite_protein_artifact_references(updated, protein_id_map)
        losat_derived_cache_entries = rewrite_protein_artifact_references(
            list(losat_derived_cache_entries), protein_id_map
        )
    for artifact_key in (
        "losatCache",
        "losatDerivedCache",
        "proteinIdentityManifest",
        "legacyArtifacts",
    ):
        updated.pop(artifact_key, None)
    updated["losatCache"] = {"entries": [dict(entry) for entry in losat_cache_entries]}
    updated["losatDerivedCache"] = {
        "entries": [dict(entry) for entry in losat_derived_cache_entries]
    }
    # A render's manifest is a read-only proof; the writer keeps it as it is.
    updated["proteinIdentityManifest"] = (
        protein_identity_manifest or empty_protein_identity_manifest()
    )
    legacy_artifacts: dict[str, Any] = {}
    if legacy_protein_raw_candidates:
        legacy_artifacts["proteinRawCandidates"] = {
            "schema": 1,
            "entries": [dict(entry) for entry in legacy_protein_raw_candidates],
        }
    if legacy_protein_derived_evidence:
        legacy_artifacts["proteinDerivedEvidence"] = {
            "schema": 1,
            "entries": [dict(entry) for entry in legacy_protein_derived_evidence],
        }
    if legacy_artifacts:
        updated["legacyArtifacts"] = legacy_artifacts
    return updated


__all__ = [
    "DraftMigrationRepair",
    "DraftMigrationReport",
    "LegacySourceRead",
    "cli_table_file_names",
    "drawing_loaded_resource_names",
    "held_resource_names",
    "legacy_source_reads",
    "loaded_resource_display_names",
    "loaded_resource_names",
    "reads_cli_file_bindings",
    "record_file_resource_id",
    "loaded_resource_file_name",
    "log_session_draft_migration",
    "project_session_adjunct_for_current_write",
    "cli_definition_font_spellings",
    "session_with_cli_definition_fonts",
    "session_with_current_anchor_modes",
    "read_legacy_source_features",
    "read_request_less_source_features",
    "replace_current_derived_feature_state",
    "session_draft_migration_repairs",
    "with_current_artifacts",
]
