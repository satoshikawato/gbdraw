#!/usr/bin/env python
# coding: utf-8

"""GUI session JSON loading, validation, materialization, and sidecar building."""

from __future__ import annotations

import base64
import binascii
import copy
import csv
import dataclasses
import functools
import hashlib
import json
import logging
import math
import os
import re
from collections import Counter
from collections.abc import Callable, Collection, Iterable
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import (
    TYPE_CHECKING,
    Any,
    Literal,
    Mapping,
    MutableMapping,
    NamedTuple,
    NoReturn,
    Sequence,
    TypedDict,
    TypeGuard,
    cast,
)

from .analysis.conservation import CONSERVATION_COLOR_SCHEMES
from .analysis.collinearity import (
    COLLINEARITY_MERGE_ORIENTATION_SPELLINGS,
    COLLINEARITY_MERGE_ORIENTATIONS,
    retired_collinearity_anchor_mode_replacement,
)
from .contract_shapes import read_spelling
from .analysis.protein_artifacts import (
    CURRENT_DERIVED_PROTEIN_ARTIFACT_SCHEMA,
    is_current_derived_protein_artifact,
    validate_current_derived_protein_artifacts,
)
from .analysis.protein_colinearity import (
    PROTEIN_IDENTITY_MANIFEST_SCHEMA,
    PROTEIN_LOSAT_CACHE_SCHEMA,
    is_json_exact_protein_identity_manifest,
)
from .comparisons.losat_jobs import (
    NUCLEOTIDE_LOSAT_CACHE_SCHEMA,
    losat_pair_filename,
)
from .core.numeric import (
    ASCII_NONNEGATIVE_INTEGER_PATTERN,
    JS_MAX_SAFE_INTEGER,
    JS_WHITESPACE,
    parse_ascii_nonnegative_integer,
)
from .config.models.root import read_stored_font_size
from .io.input_text import GZIP_ERRORS, open_input_text
from .definition_line_styles import DEFINITION_LINE_KINDS
from .exceptions import GbdrawError, ValidationError
from .features.ids import indexed_feature_id
from .io.cli_tables import COMPARISON_SEQUENCE_SEPARATOR, resolve_table_path
from .io.comparison_sequences import comparison_default_label
from .io.colors import current_palette_name, is_user_color, named_color_hex, packaged_color_palettes
from .io.filenames import _SAFE_FILENAME_RE, safe_embedded_filename, source_path_key, unique_filenames
from .io.regions import region_text
from .features.colors import color_identity, other_feature_row_name
from .legend.table import SavedTypeColors, is_saved_reset_rule, rule_row_id, saved_rule_caption, unique_legend_key
from .render.formats import normalize_format_token
from .session_container import (
    SESSION_FILE_UNREADABLE,
    SESSION_JSON_INVALID,
    SESSION_RESOURCES_INVALID,
    BytesResourceSource,
    FileResourceSource,
    SessionContainer,
    SessionContainerError,
    SessionResourceSource,
    invalid_session_json_message,
    is_session_container,
    parse_session_json,
    read_session_container,
    write_session_container,
)
from .session_legacy_values import (
    LEGACY_FEATURE_SHAPES,
    LEGACY_FEATURE_TYPES,
    LEGACY_MULTI_RECORD_SIZE_MODE_RENAMES,
    LEGACY_SCALAR_AXIS_LABELS,
)
from .session_contract import (
    CURRENT_SESSION_VERSION,
    FeatureOverrideDraftRow,
    SessionContainerResource,
    FlatDraftFields,
    GbdrawSession,
    GbdrawSession51,
    LegacySessionFields,
    SessionOtherModeEditorState,
    SessionOtherModeLegend,
    SessionOtherModeResult,
    SessionAnnotationWarning,
    SessionComparisonWarning,
    SessionFeatureIdentityNotice,
    SessionOtherModeUi,
    SessionRunMetadata,
    keys_of,
    literal_values,
)
from .tracks.circular import _LEGACY_SPACING_PARAM, _migrate_legacy_circular_track_slot_spec
from .web_support.mode_scoped_settings import (
    DIAGRAM_MODES,
    LOSAT_EXECUTION_FIELDS,
    MODE_SCOPED_FIRST_SESSION_VERSION,
    MODE_SCOPED_SETTINGS,
    DiagramMode,
    ModeScopedSetting,
    slice_containers,
    unmanaged_config_override_modes,
)

logger = logging.getLogger(__name__)

if TYPE_CHECKING:
    from .analysis.protein_colinearity import ProteinIdentityManifest
    from .api.requests import DiagramRequest
    from .session_drawings import ModeScopedSourceFacts

SESSION_FORMAT = "gbdraw-session"
# Version 44 is the first with the current active-config and record-display
# draft shapes; version 46 keeps the Web draft of each diagram mode in
# ``modes`` (PD-OI-090) and keys per-feature edits by source identity;
# version 47 keys a slice's Legend color and stroke edits by the row key
# (``originalCaption``) instead of the shown caption (PD-OI-061 revision 5)
# and adds each slice's ``adv.font_family`` (PD-OI-098); version 48 stores
# the protein results of a reverse-complemented Linear record in its search
# frame (OV-1145) and what each file card's file put into a slice, for Remove
# on the card (OV-1280); version 49 adds each Circular slice's
# ``adv.show_definition`` (PD-OI-109); version 50 lists the drawings of a
# project (below) and adds each Linear drawing's ``form.linear_wrap_length``
# and the config leaf ``canvas.linear.wrap_length`` (a record drawn over
# several rows).
TYPED_DRAFT_SESSION_MIN_VERSION = 44
MODE_SCOPED_SESSION_MIN_VERSION = MODE_SCOPED_FIRST_SESSION_VERSION
ROW_KEYED_LEGEND_SESSION_MIN_VERSION = 47
# From version 51 a Legend keys the row a color rule draws by the rule's id
# (``rule_row_id``), not by its caption or ``caption [fill]``
# (:func:`session_legend_edits_by_rule_row_id`).
RULE_ROW_ID_LEGEND_SESSION_MIN_VERSION = 51
# From version 48 a Session without a Web draft (CLI, Python API) holds each
# table only as its file card's file: the Web reads every row as that file's.
FILE_IMPORT_ORIGIN_SESSION_MIN_VERSION = 48
# From version 50 a Session lists its drawings in ``drawings``
# (gbdraw.session_drawings owns the layout).
DRAWINGS_SESSION_MIN_VERSION = 51
# The first Session whose Linear comparison-plan edges may hold `windowLosatFilenames`, the names typed on the
# window pairs of a record pair (OV-2742). The Web drops the field from an older file on Load.
WINDOW_LOSAT_FILENAMES_SESSION_VERSION = 51
# The newest mode-scoped (46-50) layout: a Session 46-50 moves from it to
# drawings, and Python's writers build a new document in it before that move
# (gbdraw.session_drawings.drawings_document_from_mode_scoped).
MODE_SCOPED_SESSION_MAX_VERSION = DRAWINGS_SESSION_MIN_VERSION - 1
# Every mode-scoped (``modes``) version, read without Python.
MODE_SCOPED_SESSION_VERSIONS = frozenset(range(MODE_SCOPED_SESSION_MIN_VERSION, MODE_SCOPED_SESSION_MAX_VERSION + 1))
# From version 41 the record display and feature placement drafts of a flat draft are checked.
DISPLAY_PLACEMENT_DRAFT_SESSION_MIN_VERSION = 41
CURRENT_AUTHORITY_SESSION_MIN_VERSION = 40
CANONICAL_SESSION_MIN_VERSION = 31
SUPPORTED_SESSION_VERSIONS = frozenset(
    {27, 28, 29, 30, 31, 32, 33, 39, 40, 41, 42, 44, DRAWINGS_SESSION_MIN_VERSION} | MODE_SCOPED_SESSION_VERSIONS
)
CURRENT_ARTIFACT_SESSION_MIN_VERSION = 39
LOSAT_DERIVED_CACHE_SCHEMA = CURRENT_DERIVED_PROTEIN_ARTIFACT_SCHEMA
LEGACY_LOSAT_DERIVED_CACHE_SCHEMA = 1
LEGACY_PROTEIN_CANDIDATE_SCHEMA = 1
FEATURE_CATALOG_SCHEMA = 1
FEATURE_CATALOG_ENCODING = "biological-authority-v1"
# Schema 6 stores no sequence: Python reads them when a reader needs them (D5). Schema 5, written by Sessions 46-50,
# stored them; it is promoted when read, and it stays the form an exported Interactive SVG embeds.
CURRENT_FEATURE_CATALOG_SCHEMA = 6
SEQUENCE_FEATURE_CATALOG_SCHEMA = 5
# The catalog schema each current-authority Session version writes.
FEATURE_CATALOG_SCHEMA_BY_SESSION_VERSION = {
    44: 4,
    **{version: SEQUENCE_FEATURE_CATALOG_SCHEMA for version in MODE_SCOPED_SESSION_VERSIONS},
    DRAWINGS_SESSION_MIN_VERSION: CURRENT_FEATURE_CATALOG_SCHEMA,
}
# The fields of a record display draft row (Session 41+), the two that Session
# 44 added, and the fields of its anchor intent.
RECORD_DISPLAY_DRAFT_FIELDS = frozenset({"sourceUid", "selector", "recordId", "topologyOverride", "startCoordinate"})
TYPED_RECORD_DISPLAY_DRAFT_FIELDS = frozenset({"reverseComplementOverride", "anchorIntent"})
RECORD_ANCHOR_INTENT_FIELDS = frozenset(
    {"schema", "recordKey", "biologicalFeatureId", "placement", "anchor", "offsetBp", "orientForward"}
)
# The field sets below are the keys of the Session document's declaration
# (gbdraw.session_contract).
# Every top-level key a Session of a supported version may hold.
CURRENT_SESSION_TOP_LEVEL_FIELDS = keys_of(GbdrawSession) | keys_of(LegacySessionFields)
# The flat Web draft of Sessions 44 and older; Session 46 keeps it per mode in
# ``modes`` (MODE_SCOPED_SETTINGS).
FLAT_DRAFT_TOP_LEVEL_FIELDS = keys_of(FlatDraftFields)
# Session 46 keeps the other diagram mode's Result set in ``otherModeResult``:
# the fields of one committed set, named as at the top level.
OTHER_MODE_RESULT_FIELDS = keys_of(SessionOtherModeResult)
# The per-set part of the shared ``ui`` and ``editorState`` objects.
OTHER_MODE_RESULT_UI_FIELDS = keys_of(SessionOtherModeUi)
OTHER_MODE_RESULT_EDITOR_FIELDS = keys_of(SessionOtherModeEditorState)
OTHER_MODE_RESULT_LEGEND_FIELDS = keys_of(SessionOtherModeLegend)
OTHER_MODE_RESULT_RUN_METADATA_FIELDS = keys_of(SessionRunMetadata)
# The rows of the run notice lists in ``runMetadata``: their keys and the values of their fixed fields, which
# ``_validate_other_mode_run_metadata`` and the Web's validators take.
ANNOTATION_WARNING_FIELDS = keys_of(SessionAnnotationWarning)
ANNOTATION_WARNING_CODES = literal_values(SessionAnnotationWarning, "code")
COMPARISON_WARNING_FIELDS = keys_of(SessionComparisonWarning)
COMPARISON_WARNING_CODES = literal_values(SessionComparisonWarning, "code")
FEATURE_IDENTITY_NOTICE_FIELDS = keys_of(SessionFeatureIdentityNotice)
FEATURE_IDENTITY_NOTICE_STATUSES = literal_values(SessionFeatureIdentityNotice, "status")
FEATURE_IDENTITY_NOTICE_KINDS = literal_values(SessionFeatureIdentityNotice, "kinds")
# Web file binding slots (``webFiles.bindings``, schema 2): the five file
# cards, which every drawing binds, and the slots of each diagram mode's inputs
# in a Session 51 drawing. A Circular drawing's input files are its File cards,
# ``circularSources`` (``{uid, gb, gff, fasta}`` rows, like ``linearSeqs``). A
# Linear drawing's ``linearCanonicalComparisons`` are the comparisons its draft
# adopted from its committed request (:func:`_validate_adopted_comparisons`).
WEB_BINDING_CARD_SLOTS = frozenset({"d_color", "t_color", "blacklist", "whitelist", "qualifier_priority"})
WEB_BINDING_MODE_SLOTS: Mapping[str, frozenset[str]] = {
    "circular": frozenset({
        "circularSources", "c_depth", "c_conservation_blasts",
        "c_conservation_blasts_source", "c_conservation_fastas", "c_conservation_sequence_sources",
    }),
    "linear": frozenset({"linearSeqs", "linearComparisons", "linearCanonicalComparisons"}),
}
# The slot that holds a mode's main input; schema 2 bindings always hold it.
WEB_BINDING_INPUT_SLOT: Mapping[str, str] = {"circular": "circularSources", "linear": "linearSeqs"}
# The one Circular input of Sessions 41-50, in place of ``circularSources``:
# ``c_gb`` (one GenBank file, or a ``composite`` of several) or ``c_gff`` and
# ``c_fasta``. The move to drawings makes File cards of them
# (:func:`gbdraw.session_drawings.circular_sources_of_mode_scoped`).
MODE_SCOPED_CIRCULAR_INPUT_SLOTS = frozenset({"c_gb", "c_gff", "c_fasta"})


class CircularSourceCard(TypedDict):
    """One Circular File card, a ``circularSources`` row: its uid and the
    file of each slot (a binding, or in a Web inventory a file entry) or None."""

    uid: str
    gb: Mapping[str, object] | None
    gff: Mapping[str, object] | None
    fasta: Mapping[str, object] | None


# The fields of one Circular File card (``circularSources`` row).
CIRCULAR_SOURCE_FIELDS = CircularSourceCard.__required_keys__
# The file slots of a Circular File card, every field but its uid, in the
# card's order; the Web reads them from the generated contracts.
CIRCULAR_SOURCE_FILE_SLOTS: tuple[str, ...] = tuple(field for field in CircularSourceCard.__annotations__ if field != "uid")
# The Web reader names an unusable ``otherModeResult`` as a Session field error.
_OTHER_MODE_RESULT_INVALID = {"code": "INPUT_INVALID", "field": "schema", "reason": "FIELDS"}
CURRENT_WRITER_FORBIDDEN_FEATURE_FIELDS = frozenset(
    {
        "extractedFeatures",
        "biologicalFeatures",
        "featureSelectorSafetyScope",
        "featureRecordIds",
        "featureCatalog",
    }
)
# Version 46 replaces the rendered-ID-keyed per-feature edit maps with
# features.featureOverrides (design Q4); its writer never stores them.
RETIRED_RENDERED_ID_FEATURE_FIELDS = frozenset(
    {
        "featureVisibilityOverrides",
        "labelVisibilityOverrides",
        "labelTextFeatureOverrides",
        "labelTextFeatureOverrideSources",
    }
)
# While a Session 41-44 draft is migrated, a draft row names the mode of its
# record key (``scope``), since both modes can use the same record key for the
# same feature; the split then moves each row into that mode's slice, where the
# row has no ``scope`` (Session 46).
DRAFT_SCOPES = ("circular", "linear")
# The fields of a per-feature edit draft row in a Session 46 mode slice.
FEATURE_OVERRIDE_DRAFT_FIELDS = keys_of(FeatureOverrideDraftRow)
# A Session 46 field that names an invalid shape is a Session field error.
_SESSION_FIELDS_INVALID = {"code": "INPUT_INVALID", "field": "schema", "reason": "FIELDS"}
DEPTH_FILE_ENCODING = "gbdraw-depth-table-v1"
DEPTH_FILE_SCHEMA = 1
# The names a stored file entry that holds no name is read by (:func:`stored_file_name`): a Depth payload's, and
# any other's. The Web reads them from the generated contracts.
DEPTH_FILE_DEFAULT_NAME = "depth.tsv"
STORED_FILE_DEFAULT_NAME = "file"

_DEPTH_COLUMNS = ("reference_name", "position", "depth")
_SLOT_PART_RE = re.compile(rf"([^\[\]]+)|\[({ASCII_NONNEGATIVE_INTEGER_PATTERN})\]")
# A Circular source record ``#N`` (N from 1, ASCII digits as the Web reads it,
# OV-611): a record display draft's selector and a slice's OFF record key.
_SOURCE_RECORD_SELECTOR = re.compile(r"#[1-9][0-9]*")


@dataclass(frozen=True)
class SessionAdmission:
    """The admission checks of :func:`validate_session` that a reading runs.

    The CLI runs them all (:data:`CLI_SESSION_ADMISSION`). Web Load of a
    Session 27-44 reads the file with the Web's own readers first, which
    repair or drop the parts they refuse, and Python then converts what they
    kept (:data:`WEB_READ_SESSION_ADMISSION`, D-15-131): it does not check
    again that Results hold their feature catalog (a Result without one is
    set aside) or that protein LOSAT caches resolve through the manifest.
    """

    feature_catalog: bool
    losat_manifest: bool


CLI_SESSION_ADMISSION = SessionAdmission(feature_catalog=True, losat_manifest=True)
WEB_READ_SESSION_ADMISSION = SessionAdmission(feature_catalog=False, losat_manifest=False)


@dataclass(frozen=True)
class SessionFileBinding:
    argIndex: int
    slot: str
    name: str


@dataclass(frozen=True)
class SessionRunSpec:
    mode: Literal["circular", "linear"]
    args: tuple[str, ...]
    source_session: Mapping[str, Any]
    warnings: tuple[str, ...] = ()
    cli_invocation_args: tuple[str, ...] = ()
    file_bindings: tuple[SessionFileBinding, ...] = ()
    # By the path a restored CLI table's cell names (:func:`resolve_table_path`), the name the Session gave the file
    # the replay copied there (:func:`_restore_cli_table_paths`).
    table_file_names: Mapping[str, str] = dataclasses.field(default_factory=dict)

    @property
    def file_names(self) -> dict[str, str]:
        """By the path of the copy the replay reads (``args``, or a cell of a restored CLI table), the name the
        Session gave that file, for a request's ``file_names``: the copy is named '<role>-<file>' (OV-202, OV-4161,
        OV-4438). The name is its slot entry's (:func:`stored_file_name`), not its binding's, which is sanitized for a
        file path ('pair hits.tsv' -> 'pair_hits.tsv'). Every slot entry of a binding is a file object: the replay
        materialized it. Built by the one builder of a request's ``file_names``
        (:func:`gbdraw.session_request_codec.request_file_names`), each copy's path standing as its resource id."""

        from .session_request_codec import request_file_names

        names = {
            **{
                self.args[binding.argIndex]: stored_file_name(get_session_slot(self.source_session, binding.slot))
                for binding in self.file_bindings
            },
            **self.table_file_names,
        }
        return request_file_names({path: path for path in names}, names)


@dataclass(frozen=True)
class SessionBuildContext:
    mode: Literal["circular", "linear"]
    output_prefix: str | None
    render_formats: tuple[str, ...]
    source_session: Mapping[str, Any] | None = None
    # ``None``: the command line is not the drawing's settings (it named a preset that the command wrote into the
    # request), so the Session holds no ``cliInvocation``; its request is the record, and the Web's Source recipe
    # lists the options it holds.
    cli_invocation_args: tuple[str, ...] | None = ()
    file_bindings: tuple[SessionFileBinding | Mapping[str, Any], ...] = ()
    # What the run reported beside its Results (``gbdraw.api.run_metadata``,
    # the producer of what a Web Save writes); the Session keeps it as it is,
    # in place of any ``runMetadata`` a source Session held.
    run_metadata: SessionRunMetadata | None = None
    # The bytes' sources of ``source_session``'s resources.
    source_resources: Mapping[str, SessionResourceSource] | None = None


def _feature_catalog_key(feature: Mapping[str, Any]) -> tuple[int, str] | None:
    record_index = feature.get("record_idx")
    stable_id = (
        feature.get("stable_svg_id")
        or feature.get("stable_feature_id")
        or feature.get("svg_id")
    )
    if (
        not isinstance(record_index, int)
        or isinstance(record_index, bool)
        or not isinstance(stable_id, str)
        or not stable_id
    ):
        return None
    return record_index, stable_id


def _json_values_equal(left: Any, right: Any) -> bool:
    if type(left) is not type(right):
        return False
    if isinstance(left, Mapping):
        return (
            left.keys() == right.keys()
            and all(_json_values_equal(left[key], right[key]) for key in left)
        )
    if isinstance(left, list):
        return len(left) == len(right) and all(
            _json_values_equal(left_value, right_value)
            for left_value, right_value in zip(left, right, strict=True)
        )
    return bool(left == right)


def _first_feature_qualifier(
    qualifiers: Mapping[str, Any],
    key: str,
) -> str:
    values = qualifiers.get(key)
    if not isinstance(values, list):
        return ""
    return next((value for value in values if value != ""), "")


def _feature_qualifiers_are_strings(value: Any) -> bool:
    return isinstance(value, Mapping) and all(
        isinstance(key, str)
        and isinstance(items, list)
        and all(isinstance(item, str) for item in items)
        for key, items in value.items()
    )


def _expand_compact_biological_feature(
    feature: Mapping[str, Any],
    *,
    index: int,
    profile: str,
) -> dict[str, Any]:
    expanded = copy.deepcopy(dict(feature))
    qualifiers = expanded.get("qualifiers")
    selector = expanded.get("selector")
    if not isinstance(qualifiers, Mapping) or not isinstance(selector, Mapping):
        raise ValidationError(
            "Compact session biological features require qualifier and selector objects."
        )
    selector_qualifiers = selector.get("qualifiers")
    if not _feature_qualifiers_are_strings(qualifiers) or (
        "qualifiers" in selector
        and not _feature_qualifiers_are_strings(selector_qualifiers)
    ):
        raise ValidationError(
            "Compact session feature qualifiers must contain string arrays."
        )
    normalized_qualifiers = dict(qualifiers)
    normalized_selector = dict(selector)
    svg_id = expanded.get("svg_id")
    if not isinstance(svg_id, str) or not svg_id:
        raise ValidationError("Compact session biological features require svg_id.")

    expanded.setdefault("id", f"f{index}")
    expanded.setdefault("stable_svg_id", svg_id)
    expanded.setdefault("stable_feature_id", svg_id)
    for field in (
        "protein_id",
        "locus_tag",
        "gene_id",
        "old_locus_tag",
        "gene",
        "product",
    ):
        expanded.setdefault(
            field,
            _first_feature_qualifier(normalized_qualifiers, field),
        )
    expanded.setdefault("source_protein_id", expanded.get("protein_id", ""))
    expanded.setdefault(
        "note",
        _first_feature_qualifier(normalized_qualifiers, "note")[:50],
    )
    expanded.setdefault("sequence_warnings", [])
    normalized_selector.setdefault(
        "qualifiers",
        copy.deepcopy(normalized_qualifiers),
    )
    normalized_selector.setdefault("hash", svg_id)
    expanded["selector"] = normalized_selector

    if profile == "rich-v1":
        translation = _first_feature_qualifier(
            normalized_qualifiers,
            "translation",
        )
        expanded.setdefault("amino_acid_sequence", translation)
        if not isinstance(expanded.get("nucleotide_sequence"), str):
            raise ValidationError(
                "Compact rich biological features require nucleotide sequences."
            )
    elif profile != "sanitized-v1":
        raise ValidationError(
            f"Unsupported compact feature catalog profile: {profile!r}."
        )
    return expanded


def _compact_biological_feature(
    feature: Mapping[str, Any],
    *,
    index: int,
    profile: str,
) -> dict[str, Any] | None:
    compact = copy.deepcopy(dict(feature))
    qualifiers = compact.get("qualifiers")
    selector = compact.get("selector")
    if not isinstance(qualifiers, Mapping) or not isinstance(selector, Mapping):
        return None
    selector_qualifiers = selector.get("qualifiers")
    if not _feature_qualifiers_are_strings(qualifiers) or (
        "qualifiers" in selector
        and not _feature_qualifiers_are_strings(selector_qualifiers)
    ):
        return None
    svg_id = compact.get("svg_id")
    if not isinstance(svg_id, str) or not svg_id:
        return None

    if compact.get("id") == f"f{index}":
        compact.pop("id")
    if compact.get("stable_svg_id") == svg_id:
        compact.pop("stable_svg_id")
    if compact.get("stable_feature_id") == svg_id:
        compact.pop("stable_feature_id")
    if (
        "source_protein_id" in compact
        and compact.get("source_protein_id") == compact.get("protein_id")
    ):
        compact.pop("source_protein_id")
    if compact.get("sequence_warnings") == []:
        compact.pop("sequence_warnings")

    compact_selector = dict(selector)
    if _json_values_equal(compact_selector.get("qualifiers"), qualifiers):
        compact_selector.pop("qualifiers")
    if compact_selector.get("hash") == svg_id:
        compact_selector.pop("hash")
    compact["selector"] = compact_selector

    for field in (
        "protein_id",
        "locus_tag",
        "gene_id",
        "old_locus_tag",
        "gene",
        "product",
    ):
        if compact.get(field) == _first_feature_qualifier(qualifiers, field):
            compact.pop(field)
    if compact.get("note") == _first_feature_qualifier(qualifiers, "note")[:50]:
        compact.pop("note")
    if (
        profile == "rich-v1"
        and compact.get("amino_acid_sequence")
        == _first_feature_qualifier(qualifiers, "translation")
    ):
        compact.pop("amino_acid_sequence")

    try:
        expanded = _expand_compact_biological_feature(
            compact,
            index=index,
            profile=profile,
        )
    except ValidationError:
        return None
    return compact if _json_values_equal(expanded, dict(feature)) else None


def _compact_feature_catalog(features: Mapping[str, Any]) -> Mapping[str, Any]:
    if "featureCatalog" in features:
        return features
    extracted = features.get("extractedFeatures")
    biological = features.get("biologicalFeatures")
    if (
        not isinstance(extracted, list)
        or not extracted
        or not isinstance(biological, list)
        or not biological
        or not all(isinstance(feature, Mapping) for feature in (*extracted, *biological))
    ):
        return features

    has_rich_sequences = [
        "nucleotide_sequence" in feature and "amino_acid_sequence" in feature
        for feature in biological
    ]
    if all(has_rich_sequences):
        profile = "rich-v1"
    elif not any(
        "nucleotide_sequence" in feature or "amino_acid_sequence" in feature
        for feature in biological
    ):
        profile = "sanitized-v1"
    else:
        return features

    biological_indexes: dict[tuple[int, str], int] = {}
    for index, feature in enumerate(biological):
        key = _feature_catalog_key(feature)
        if key is None or key in biological_indexes:
            return features
        biological_indexes[key] = index

    compact_biological: list[dict[str, Any]] = []
    for index, feature in enumerate(biological):
        compact = _compact_biological_feature(
            feature,
            index=index,
            profile=profile,
        )
        if compact is None:
            return features
        compact_biological.append(compact)

    references: list[list[Any]] = []
    referenced_biological_indexes: set[int] = set()
    for feature in extracted:
        key = _feature_catalog_key(feature)
        biological_index = biological_indexes.get(key) if key is not None else None
        feature_id = feature.get("id")
        if biological_index is None or not isinstance(feature_id, str):
            return features
        if biological_index in referenced_biological_indexes:
            return features
        referenced_biological_indexes.add(biological_index)
        projected = copy.deepcopy(dict(biological[biological_index]))
        projected.pop("feature_index", None)
        projected["id"] = feature_id
        rendered_id = feature.get("rendered_feature_svg_id")
        reference: list[Any] = [biological_index, feature_id]
        if isinstance(rendered_id, str):
            projected["rendered_feature_svg_id"] = rendered_id
            reference.append(rendered_id)
        if not _json_values_equal(projected, dict(feature)):
            return features
        references.append(reference)

    compact_features = dict(features)
    compact_features.pop("extractedFeatures", None)
    compact_features["biologicalFeatures"] = compact_biological
    compact_features["featureCatalog"] = {
        "schema": FEATURE_CATALOG_SCHEMA,
        "encoding": FEATURE_CATALOG_ENCODING,
        "profile": profile,
        "extracted": references,
    }
    return compact_features


def compact_session_feature_catalog(
    session: Mapping[str, Any],
) -> Mapping[str, Any]:
    """Compact the released v39 feature representation for compatibility."""

    if session.get("version") != 39:
        return session
    features = session.get("features")
    if not isinstance(features, Mapping):
        return session
    compact_features = _compact_feature_catalog(features)
    if compact_features is features:
        return session
    compact_session = dict(session)
    compact_session["features"] = compact_features
    return compact_session


def expand_session_feature_catalog(
    session: Mapping[str, Any],
) -> dict[str, Any]:
    """Expand the released v39 compact feature representation."""

    expanded_session = dict(session)
    version = expanded_session.get("version")
    # validate_session reports a missing or non-integer version.
    if not isinstance(version, int) or version >= CURRENT_AUTHORITY_SESSION_MIN_VERSION:
        return expanded_session
    features = expanded_session.get("features")
    if not isinstance(features, Mapping):
        return expanded_session
    if "featureCatalog" not in features:
        return expanded_session
    catalog = features.get("featureCatalog")
    if (
        not isinstance(catalog, Mapping)
        or type(catalog.get("schema")) is not int
        or catalog.get("schema") != FEATURE_CATALOG_SCHEMA
        or catalog.get("encoding") != FEATURE_CATALOG_ENCODING
        or catalog.get("profile") not in {"rich-v1", "sanitized-v1"}
        or not isinstance(catalog.get("extracted"), list)
        or "extractedFeatures" in features
    ):
        raise ValidationError("Invalid compact session feature catalog.")
    biological = features.get("biologicalFeatures")
    if not isinstance(biological, list) or not all(
        isinstance(feature, Mapping) for feature in biological
    ):
        raise ValidationError(
            "Compact session feature catalog requires biologicalFeatures."
        )

    references = catalog["extracted"]
    if len(references) > len(biological):
        raise ValidationError("Invalid compact extracted-feature reference.")
    validated_references: list[tuple[int, str, str | None]] = []
    referenced_biological_indexes: set[int] = set()
    for reference in references:
        if (
            not isinstance(reference, list)
            or len(reference) not in {2, 3}
            or not isinstance(reference[0], int)
            or isinstance(reference[0], bool)
            or not 0 <= reference[0] < len(biological)
            or not isinstance(reference[1], str)
            or (len(reference) == 3 and not isinstance(reference[2], str))
        ):
            raise ValidationError("Invalid compact extracted-feature reference.")
        biological_index = reference[0]
        if biological_index in referenced_biological_indexes:
            raise ValidationError("Invalid compact extracted-feature reference.")
        referenced_biological_indexes.add(biological_index)
        validated_references.append(
            (
                biological_index,
                reference[1],
                reference[2] if len(reference) == 3 else None,
            )
        )

    profile = str(catalog["profile"])
    expanded_biological = [
        _expand_compact_biological_feature(
            feature,
            index=index,
            profile=profile,
        )
        for index, feature in enumerate(biological)
    ]
    expanded_extracted: list[dict[str, Any]] = []
    for biological_index, feature_id, rendered_id in validated_references:
        projected = copy.deepcopy(expanded_biological[biological_index])
        projected.pop("feature_index", None)
        projected["id"] = feature_id
        if rendered_id is not None:
            projected["rendered_feature_svg_id"] = rendered_id
        expanded_extracted.append(projected)

    expanded_features = dict(features)
    expanded_features.pop("featureCatalog", None)
    expanded_features["biologicalFeatures"] = expanded_biological
    expanded_features["extractedFeatures"] = expanded_extracted
    expanded_session["features"] = expanded_features
    return expanded_session


def load_session(path: str | Path) -> dict[str, Any]:
    """Load and validate a Session file, or an older JSON Session; return its document.

    It validates the document as ``gbdraw.session.load_session_document`` does,
    canonical resource descriptors included. The document is JSON, without
    its resources' bytes; ``load_session_document`` keeps them.
    """

    from .session import load_session_document

    return load_session_document(path).to_dict()


def _read_session_json(path: str | Path) -> tuple[object, dict[str, SessionResourceSource]]:
    """Parse a Session file and give the sources of its resources' bytes; every
    unreadable file is a ``ValidationError``.

    The content decides, never the name: a ZIP is a Session file
    (``session_container``), whose resources' bytes stay in their entries;
    anything else is a JSON Session, plain or gzip, of a version before the
    current one, whose embedded resources give their bytes where the
    document is read (:func:`split_resource_bytes`). A truncated or corrupt
    gzip stream and text that is not UTF-8 are "not a valid JSON session
    file", as malformed JSON is (OV-1251); a duplicate key raises its own
    ``ValidationError``.
    """

    session_path = Path(path)
    try:
        with open(session_path, "rb") as session_file:
            head = session_file.read(4)
        if is_session_container(head):
            container = read_session_container(session_path)
            check_session_file_version(container)
            return container.document, {
                resource_id: container.resource(resource_id) for resource_id in container.resource_ids()
            }
        payload = parse_session_json(_read_session_text(session_path), session_path)
    except (UnicodeDecodeError, *GZIP_ERRORS) as exc:
        raise ValidationError(invalid_session_json_message(session_path), diagnostic=SESSION_JSON_INVALID) from exc
    except OSError as exc:
        raise ValidationError(f"Could not read session file: {session_path}", diagnostic=SESSION_FILE_UNREADABLE) from exc
    if isinstance(payload, dict) and payload.get("version") == CURRENT_SESSION_VERSION:
        # The current version is written as a Session file only; its JSON form never reached main.
        raise ValidationError(retired_json_session_message(session_path), diagnostic=SESSION_RESOURCES_INVALID)
    return payload, {}


def check_session_file_version(container: SessionContainer) -> None:
    """Refuse a Session file whose document is older than the current version.

    Only the current version was ever written as a Session file, so an older
    document in one is refused as an unsupported version; a newer one is left
    to the Session admission, which refuses it as too new. The Web's twin is
    ``assertSessionFileVersion`` in services/session-authority.js.
    """

    document = container.document
    version = document.get("version") if isinstance(document, dict) else None
    if isinstance(version, int) and not isinstance(version, bool) and version < CURRENT_SESSION_VERSION:
        raise SessionContainerError("unsupported-version", container.path, version=version)


def _read_session_text(path: str | Path) -> str:
    """Read UTF-8 session JSON, plain or gzip (told by its signature, as every input file is), with no size cap."""

    with open_input_text(path, encoding="utf-8", capped=False) as session_file:
        return session_file.read()


def validate_session(
    session: Mapping[str, object],
    admission: SessionAdmission = CLI_SESSION_ADMISSION,
    *,
    resource_sources: Mapping[str, SessionResourceSource] | None = None,
) -> None:
    """Validate the conservative session envelope used by the CLI, with the
    checks of ``admission``.

    ``resource_sources`` hold the bytes of the document's resources; a JSON
    Session 27-50 as it was read (embedded resources) gives its own
    (:func:`split_resource_bytes`).
    """

    embedded = validate_session_resources(session, admission, resource_sources)
    if embedded is not None and embedded.refused is not None:
        raise embedded.refused


class EmbeddedResources(NamedTuple):
    """The resources of a checked JSON Session 27-50, decoded once.

    ``document`` holds JSON descriptors and ``sources`` their bytes
    (:func:`split_resource_bytes`); ``refused`` is the refusal of bytes that do
    not match their descriptor, which the caller raises after its own checks
    of the stored fields. ``document`` is a Session 27-50 as it was stored,
    unvalidated beyond its envelope: a JSON object of that version.
    """

    document: dict[str, object]
    sources: dict[str, SessionResourceSource]
    refused: ValidationError | None


def validate_session_resources(
    session: Mapping[str, object],
    admission: SessionAdmission,
    resource_sources: Mapping[str, SessionResourceSource] | None,
) -> EmbeddedResources | None:
    """:func:`validate_session`, without raising the refusal of embedded bytes;
    for a JSON Session 27-50 whose resources embed their bytes, also those
    resources (:class:`EmbeddedResources`)."""

    if not isinstance(session, Mapping):
        raise ValidationError("Session JSON must be an object.")
    if session.get("format") != SESSION_FORMAT:
        raise ValidationError("Not a gbdraw-session JSON file.")
    version = session.get("version")
    if not isinstance(version, int):
        raise ValidationError("Session version is required and must be an integer.")
    if version > max(SUPPORTED_SESSION_VERSIONS):
        raise ValidationError(
            f"Session version {version} is newer than this gbdraw supports "
            f"({CURRENT_SESSION_VERSION})."
        )
    if version not in SUPPORTED_SESSION_VERSIONS:
        raise ValidationError(f"Unsupported session version: {version}.")
    refused_bytes: ValidationError | None = None
    split: tuple[dict[str, object], dict[str, SessionResourceSource]] = (dict(session), {})
    embeds = False
    declared = session.get("resources")
    if resource_sources is None and isinstance(declared, Mapping) and any(
        isinstance(entry, Mapping) and ("encoding" in entry or "data" in entry)
        for entry in declared.values()
    ):
        embeds = True
        # A JSON Session 27-50 is checked as it was written, its bytes embedded;
        # bytes that do not match their descriptor are refused after the
        # document's own checks, which name the field a reader can fix.
        try:
            split = split_resource_bytes(session)
            resource_sources = split[1]
        except ValidationError as exc:
            refused_bytes = exc
            resource_sources = _decodable_resource_sources(declared)
    sources = resource_sources or {}
    if version >= DRAWINGS_SESSION_MIN_VERSION:
        from .session_drawings import checked_drawing_views

        for view in checked_drawing_views(session):
            _validate_document_body(view, version, admission, sources)
    else:
        _validate_document_body(session, version, admission, sources)
    return EmbeddedResources(split[0], split[1], refused_bytes) if embeds else None


def _validate_document_body(
    session: Mapping[str, object],
    version: int,
    admission: SessionAdmission,
    sources: Mapping[str, SessionResourceSource],
) -> None:
    """Validate a Session 27-50, or one Session 51 drawing seen as one."""

    if "otherModeResult" in session and version < MODE_SCOPED_SESSION_MIN_VERSION:
        raise ValidationError(
            f"Session version {version} cannot contain otherModeResult.", diagnostic=_OTHER_MODE_RESULT_INVALID
        )
    if version >= CANONICAL_SESSION_MIN_VERSION:
        render_request = session.get("renderRequest")
        resources = session.get("resources")
        settings_only = is_settings_only_session(session)
        # A Session 51 drawing not generated yet has no request and no Results.
        undrawn = version >= DRAWINGS_SESSION_MIN_VERSION and render_request is None
        if not settings_only and not undrawn:
            if not isinstance(render_request, Mapping):
                raise ValidationError(
                    f"Session version {version} requires a canonical renderRequest object."
                )
            request_schema = render_request.get("schema")
            if not isinstance(request_schema, int) or isinstance(request_schema, bool):
                raise ValidationError("renderRequest.schema must be an integer.")
            from .session_request_codec import SUPPORTED_CANONICAL_REQUEST_SCHEMAS

            if request_schema not in SUPPORTED_CANONICAL_REQUEST_SCHEMAS:
                raise ValidationError(
                    f"Unsupported canonical renderRequest schema: {request_schema}."
                )
        if not isinstance(resources, Mapping):
            raise ValidationError(
                f"Session version {version} requires a canonical resources object."
            )
        files = session.get("files")
        if version >= CURRENT_AUTHORITY_SESSION_MIN_VERSION and "files" in session:
            raise ValidationError(
                f"Session version {version} cannot contain legacy files; "
                "use resources and webFiles."
            )
        if files is not None and not isinstance(files, Mapping):
            raise ValidationError("Session files must be an object when present.")
    else:
        files = session.get("files")
        if files is None or not isinstance(files, Mapping):
            raise ValidationError("Session files are required for CLI regeneration.")
    _validate_web_file_bindings(session)
    if version >= CURRENT_ARTIFACT_SESSION_MIN_VERSION:
        validate_current_session_artifacts(session, admission)
    if version >= CURRENT_AUTHORITY_SESSION_MIN_VERSION:
        _validate_current_top_level_fields(session)
        _validate_mode_scoped_fields(session, version)
        _validate_current_retired_active_config_paths(session, version)
        _validate_current_comparison_authority(session, version)
        _validate_current_feature_payloads(session, version)
        if admission.feature_catalog:
            _validate_current_feature_catalog_authority(session, version)
        _validate_alignment_reset_receipt(session, sources)
        _validate_other_mode_result(session, version, sources)
    if version >= MODE_SCOPED_SESSION_MIN_VERSION:
        _validate_mode_slices(session, version)
    elif version >= DISPLAY_PLACEMENT_DRAFT_SESSION_MIN_VERSION:
        _validate_display_placement_drafts(session)
    if is_settings_only_session(session):
        _validate_settings_only_session(session)


def _is_web_draft_version(version: object, *older: int) -> bool:
    """Whether ``version`` is one of ``older`` or a mode-scoped (``modes``) version."""
    return not isinstance(version, bool) and (version in older or version in MODE_SCOPED_SESSION_VERSIONS)


def is_settings_only_session(session: Mapping[str, Any]) -> bool:
    """Recognize the explicit document variant, never a missing-resource error."""
    return (
        _is_web_draft_version(session.get("version"), 42, 44)
        and "renderRequest" in session
        and session["renderRequest"] is None
    )


def _validate_settings_only_session(session: Mapping[str, Any]) -> None:
    web_files = session.get("webFiles", {})
    bindings = web_files.get("bindings") if isinstance(web_files, Mapping) else None
    if (not isinstance(bindings, Mapping) or not isinstance(bindings.get("linearSeqs"), list)
            or not {"c_gb", "c_gff", "c_fasta"} <= bindings.keys()):
        raise ValidationError("Settings-only Session requires an explicit Web input inventory.")

    def has_input(value: Any) -> bool:
        return any(map(has_input, value)) if isinstance(value, list) else value is not None

    if (set(web_files) != {"bindings"}
            or any(has_input(bindings.get(key)) for key in (
                "c_gb", "c_gff", "c_fasta", "c_conservation_fastas", "c_conservation_sequence_sources"))
            or any(not isinstance(row, Mapping) or any(has_input(row.get(key))
                for key in ("gb", "gff", "fasta")) for row in bindings["linearSeqs"])):
        raise ValidationError("Settings-only Session cannot contain biological sources.")
    manifest = session.get("proteinIdentityManifest") or {}
    if (session.get("results") != [] or session.get("editorState", {}).get("featureCatalog") is not None
            or session.get("cliInvocation") is not None or session.get("runMetadata")
            or session.get("legacyArtifacts")
            or any((session.get(key) or {}).get("entries") for key in ("losatCache", "losatDerivedCache"))
            or any(manifest.get(key) for key in ("proteinSets", "recordAnalyses", "recordInstances"))
            or bindings.get("c_conservation_blasts_source") == "losat-cache"):
        raise ValidationError("Settings-only Session cannot contain committed render artifacts.")
    ui = session.get("ui")
    mode = ui.get("mode") if isinstance(ui, Mapping) else None
    # Session 46 keeps the shown mode's configuration in its mode slice.
    config = (
        _mode_slice_config(session, mode)
        if session.get("version", 0) >= MODE_SCOPED_SESSION_MIN_VERSION
        else session.get("config")
    )
    if (not isinstance(config, Mapping) or not isinstance(config.get("form"), Mapping)
            or not isinstance(config.get("adv"), Mapping) or mode not in DIAGRAM_MODES):
        raise ValidationError("Settings-only Session requires an active Web configuration and mode.")
    from .session_resources import canonical_resource_ids

    if set(session["resources"]) - canonical_resource_ids(bindings):
        raise ValidationError("Settings-only Session contains an unbound resource.")


def _validate_circular_source_rows(rows: object, leaf: Callable[[object], None]) -> None:
    """A Circular drawing's File cards: a list of ``{uid, gb, gff, fasta}``
    rows with distinct non-empty uids, each file a binding (``leaf``) or null.

    Load admits a card without the file its drawing's input type reads;
    Generate asks for it.
    """

    if not isinstance(rows, list):
        raise ValidationError("Session webFiles.bindings.circularSources must be a list.", diagnostic=_SESSION_FIELDS_INVALID)
    uids: set[str] = set()
    for row in rows:
        if not isinstance(row, Mapping) or set(row) != CIRCULAR_SOURCE_FIELDS:
            raise ValidationError("A Circular File card holds uid, gb, gff and fasta.", diagnostic=_SESSION_FIELDS_INVALID)
        uid = row["uid"]
        if not isinstance(uid, str) or not uid or uid != uid.strip() or uid in uids:
            raise ValidationError("Each Circular File card needs a distinct uid.", diagnostic=_SESSION_FIELDS_INVALID)
        uids.add(uid)
        for key in CIRCULAR_SOURCE_FILE_SLOTS:
            if row[key] is not None:
                leaf(row[key])


def _validate_linear_rows(rows: Iterable[object], value: Callable[[object], None]) -> None:
    """Validate each Linear row's file bindings and its File card id."""

    for sequence in rows:
        if isinstance(sequence, Mapping):
            for slot in ("gb", "gff", "fasta", "depth", "blast"):
                value(sequence.get(slot))
            # The row's Linear File card (OV-3703): a non-empty string, or left out. The Web reader applies the
            # same rule (``webFileBindingFaults``; tests/fixtures/linear-file-uid-vectors.json).
            file_uid = sequence.get("fileUid", "-")
            if not isinstance(file_uid, str) or file_uid == "":
                raise ValidationError("A Linear row's fileUid must be a non-empty string.", diagnostic=_SESSION_FIELDS_INVALID)


def _validate_web_file_bindings(session: Mapping[str, Any]) -> None:
    """Admit the Web draft inventory independently of committed replay."""
    web_files = session.get("webFiles")
    if not isinstance(web_files, Mapping) or "bindings" not in web_files:
        return
    bindings = web_files["bindings"]
    if not isinstance(bindings, Mapping):
        raise ValidationError("Session webFiles.bindings must be an object.")
    schema = bindings.get("schema")
    if isinstance(schema, bool) or schema not in (1, 2):
        raise ValidationError("Unsupported Web file binding schema.")
    current = schema == 2
    version = session.get("version")
    drawing = version == DRAWINGS_SESSION_MIN_VERSION
    if current and not (drawing or _is_web_draft_version(version, 41, 42, 44)):
        raise ValidationError(
            f"Web binding schema 2 requires session 41, 42, 44, or {MODE_SCOPED_SESSION_MIN_VERSION} and later.",
            diagnostic=_SESSION_FIELDS_INVALID,
        )
    # A drawings-layout drawing (its one-drawing view names its mode in
    # ``ui.mode``) binds its own mode's inputs; Sessions 41 to the last
    # mode-scoped version bind both modes', the Circular one in c_gb, c_gff and c_fasta.
    mode = session["ui"]["mode"] if drawing else "circular"
    mode_slots = WEB_BINDING_MODE_SLOTS if drawing else {
        **WEB_BINDING_MODE_SLOTS,
        "circular": WEB_BINDING_MODE_SLOTS["circular"] - {"circularSources"} | MODE_SCOPED_CIRCULAR_INPUT_SLOTS,
    }
    input_slot = WEB_BINDING_INPUT_SLOT[mode] if drawing else "c_gb"
    other_slots = frozenset().union(*(slots for key, slots in mode_slots.items() if key != mode))
    if current and (input_slot not in bindings or (drawing and other_slots & set(bindings))):
        raise ValidationError(
            f"Web binding schema 2 requires {input_slot}"
            + (" and no other mode's input." if drawing else ".")
        )
    resources = session.get("resources", {})

    def metadata(value: Mapping[str, Any]) -> None:
        modified = value.get("lastModified")
        if (not isinstance(value.get("name"), str)
                or not isinstance(value.get("type"), str)
                or isinstance(modified, bool)
                or not isinstance(modified, (int, float))
                or not math.isfinite(modified) or modified < 0):
            raise ValidationError("Invalid Web file binding metadata.")

    def leaf(value: Any) -> None:
        if not isinstance(value, Mapping) or "kind" in value or "components" in value:
            raise ValidationError("A component must be an ordinary Web file binding.")
        resource_id = value.get("resourceId")
        if not isinstance(resource_id, str) or not resource_id.strip():
            raise ValidationError("A Web file binding requires a resourceId.")
        if current and resource_id != resource_id.strip():
            raise ValidationError("A Web file binding requires a canonical resourceId.")
        resource_id = resource_id.strip()
        if resource_id not in resources:
            raise ValidationError(f"Web file binding references a missing resource: {resource_id}.")
        if current:
            if set(value) != {"resourceId", "name", "type", "lastModified"}:
                raise ValidationError("Invalid ordinary Web file binding fields.")
            metadata(value)
            descriptor = resources[resource_id]
            if (not isinstance(descriptor, Mapping)
                    or isinstance(descriptor.get("size"), bool)
                    or not isinstance(descriptor.get("size"), int) or descriptor["size"] < 0):
                raise ValidationError("Invalid Web file binding resource payload.")

    def value(binding: Any, composite_allowed: bool = False) -> None:
        if binding is None:
            return
        if isinstance(binding, list):
            for item in binding:
                value(item)
        elif isinstance(binding, Mapping) and "kind" in binding:
            if not current or not composite_allowed or binding["kind"] != "composite":
                raise ValidationError("Unsupported Web composite file binding.")
            if set(binding) != {"kind", "components", "name", "type", "lastModified"}:
                raise ValidationError("Invalid composite binding fields.")
            metadata(binding)
            components = binding["components"]
            if not isinstance(components, list) or len(components) < 2:
                raise ValidationError("A composite binding requires at least two components.")
            for component in components:
                leaf(component)
        else:
            leaf(binding)

    # Every slot that holds one file binding or a list of them.
    slots = (mode_slots["circular"] | WEB_BINDING_CARD_SLOTS) - {"c_conservation_blasts_source", "circularSources"}
    if current and set(bindings) - {"schema"} - WEB_BINDING_CARD_SLOTS - frozenset().union(*mode_slots.values()):
        raise ValidationError("Unknown Web binding inventory field.")
    for slot in slots:
        # A composite is the c_gb of a Session 41-50 only; the move to
        # drawings makes one File card of each of its components.
        value(bindings.get(slot), slot == "c_gb")
    if "circularSources" in bindings:
        _validate_circular_source_rows(bindings["circularSources"], leaf)
    _validate_linear_rows(bindings.get("linearSeqs", []), value)
    for slot in ("linearComparisons", "linearCanonicalComparisons"):
        entries = bindings.get(slot)
        if isinstance(entries, list):
            for row in entries:
                if isinstance(row, Mapping):
                    value(row.get("file"))


def _validate_display_placement_drafts(session: Mapping[str, Any]) -> None:
    """Validate a flat Session 41-44 draft's editable intent apart from the committed request."""

    config = session.get("config", {})
    if not isinstance(config, Mapping):
        return
    ui = session.get("ui")
    _validate_display_placement_draft_config(
        config,
        mode=(session.get("renderRequest") or {}).get("mode") or (ui.get("mode") if isinstance(ui, Mapping) else None),
        scoped=True,
        current=session.get("version", 0) >= TYPED_DRAFT_SESSION_MIN_VERSION,
    )


def _validate_display_placement_draft_config(
    config: Mapping[str, Any],
    *,
    mode: object,
    scoped: bool,
    current: bool,
) -> None:
    """Validate the record display and feature placement drafts of one Web draft.

    A flat Session 41-44 draft names each record display row's mode
    (``scoped``); a Session 46 mode slice holds the rows of its own mode only.
    Placement rows are keyed by ``[recordKey, biologicalFeatureId]`` in both.
    """
    from .api.requests import RecordDisplayOptions
    from .features.placement import FeaturePlacementOverride, normalize_feature_placements

    drafts = config.get("recordDisplayDrafts", [])
    if not isinstance(drafts, list):
        raise ValidationError("config.recordDisplayDrafts must be an array.")
    expected_fields = set(RECORD_DISPLAY_DRAFT_FIELDS)
    if scoped:
        expected_fields.add("scope")
    if current:
        expected_fields |= TYPED_RECORD_DISPLAY_DRAFT_FIELDS
    keys = set()
    for row in drafts:
        if not isinstance(row, Mapping) or set(row) != expected_fields:
            raise ValidationError("Invalid record display draft fields.")
        if (scoped and row["scope"] not in {"circular", "linear"}) or any(
            not isinstance(row[name], str) or "\0" in row[name]
            for name in ("sourceUid", "selector", "recordId")
        ) or not row["sourceUid"] or not _SOURCE_RECORD_SELECTOR.fullmatch(row["selector"]):
            raise ValidationError("Record display drafts require a source UID and exact selector.")
        RecordDisplayOptions(row["topologyOverride"], None)
        RecordDisplayOptions(None, row["startCoordinate"])
        if current:
            reverse = row["reverseComplementOverride"]
            if reverse is not None and not isinstance(reverse, bool):
                raise ValidationError(
                    "Record display reverse override must be a boolean or null."
                )
            intent = row["anchorIntent"]
            if intent is not None:
                offset = intent.get("offsetBp") if isinstance(intent, Mapping) else None
                if (
                    not isinstance(intent, Mapping)
                    or set(intent) != RECORD_ANCHOR_INTENT_FIELDS
                    or intent.get("schema") != 1
                    or isinstance(intent.get("schema"), bool)
                    or not isinstance(intent.get("recordKey"), str)
                    or not intent["recordKey"]
                    or "\0" in intent["recordKey"]
                    or not isinstance(intent.get("biologicalFeatureId"), str)
                    or not intent["biologicalFeatureId"]
                    or "\0" in intent["biologicalFeatureId"]
                    or intent.get("placement") not in {"anchor", "feature-end"}
                    or (
                        intent.get("anchor") not in {"five-prime", "midpoint", "three-prime"}
                        if intent.get("placement") == "anchor"
                        else intent.get("anchor") is not None
                    )
                    or not isinstance(offset, int)
                    or isinstance(offset, bool)
                    or abs(offset) > JS_MAX_SAFE_INTEGER
                    or not isinstance(intent.get("orientForward"), bool)
                ):
                    raise ValidationError("Invalid record display anchor intent.")
        key = (row.get("scope"), row["sourceUid"], row["selector"])
        if key in keys:
            raise ValidationError("Duplicate record display draft identity.")
        keys.add(key)
    placements = config.get("featurePlacementOverrides", {})
    if not isinstance(placements, Mapping):
        raise ValidationError("config.featurePlacementOverrides must be an object.")
    rows = normalize_feature_placements(
        tuple(FeaturePlacementOverride.from_mapping(row) for row in placements.values())
    )
    if set(placements) != {_draft_pair_key(row.record_key, row.biological_feature_id) for row in rows}:
        raise ValidationError("Feature placement draft keys must encode their exact identity as a JSON pair.")
    for row in rows:
        row.target.validate_mode(mode)
    adv = config.get("adv", {})
    if not isinstance(adv, Mapping):
        raise ValidationError("config.adv must be an object.")
    tolerance = adv.get("feature_overlap_tolerance_bp", 0)
    if isinstance(tolerance, bool) or not isinstance(tolerance, int) or tolerance < 0:
        raise ValidationError("Feature overlap tolerance must be a non-negative integer.")


def _draft_identity_key(scope: str, record_key: str, biological_feature_id: str) -> str:
    return json.dumps([scope, record_key, biological_feature_id], ensure_ascii=False, separators=(",", ":"))


def _draft_pair_key(record_key: str, biological_feature_id: str) -> str:
    return json.dumps([record_key, biological_feature_id], ensure_ascii=False, separators=(",", ":"))


def _validate_feature_override_drafts(features: Mapping[str, Any]) -> None:
    """Validate a Session 46 mode slice's per-feature edit drafts keyed by source identity.

    A draft row is a request ``featureOverrides`` row plus the Web-only
    ``labelSourceText``; a row may hold only that source text (a bulk label
    edit's target). The key encodes the identity as a JSON pair, as placement
    drafts do.
    """
    from .features.overrides import FeatureOverride

    invalid = _SESSION_FIELDS_INVALID
    drafts = features.get("featureOverrides", {})
    if not isinstance(drafts, Mapping):
        raise ValidationError("features.featureOverrides must be an object.", diagnostic=invalid)
    for key, row in drafts.items():
        if not isinstance(row, Mapping) or set(row) != FEATURE_OVERRIDE_DRAFT_FIELDS:
            raise ValidationError("Invalid feature override draft fields.", diagnostic=invalid)
        source_text = row["labelSourceText"]
        if source_text is not None and (
            not isinstance(source_text, str) or not source_text or "\0" in source_text
        ):
            raise ValidationError(
                "Feature override labelSourceText must be text or null.", diagnostic=invalid
            )
        edits = {name: row[name] for name in ("featureVisibility", "labelVisibility", "labelText")}
        if any(value is not None for value in edits.values()):
            override = FeatureOverride.from_mapping(
                {"recordKey": row["recordKey"], "biologicalFeatureId": row["biologicalFeatureId"], **edits}
            )
            identity = (override.record_key, override.biological_feature_id)
        elif source_text is None:
            raise ValidationError(
                "A feature override draft must hold an edit or a label source text.",
                diagnostic=invalid,
            )
        else:
            identity = (row["recordKey"], row["biologicalFeatureId"])
            if any(not isinstance(value, str) or not value or "\0" in value for value in identity):
                raise ValidationError(
                    "Feature override drafts require a record key and feature ID.",
                    diagnostic=invalid,
                )
        if key != _draft_pair_key(*identity):
            raise ValidationError(
                "Feature override draft keys must encode their identity as a JSON pair.",
                diagnostic=invalid,
            )


def _mode_slice(session: Mapping[str, Any], mode: object) -> Mapping[str, Any] | None:
    modes = session.get("modes")
    mode_slice = modes.get(mode) if isinstance(modes, Mapping) and isinstance(mode, str) else None
    return mode_slice if isinstance(mode_slice, Mapping) else None


def _mode_slice_config(session: Mapping[str, Any], mode: object) -> Mapping[str, Any] | None:
    mode_slice = _mode_slice(session, mode)
    config = mode_slice.get("config") if mode_slice is not None else None
    return config if isinstance(config, Mapping) else None


def _session_draft_configs(
    session: Mapping[str, Any],
) -> list[tuple[DiagramMode | None, Mapping[str, Any]]]:
    """Each Web draft config of a Session: its mode slices' (46), else the flat one."""

    if session.get("version", 0) >= MODE_SCOPED_SESSION_MIN_VERSION:
        return [
            (mode, config)
            for mode in DIAGRAM_MODES
            if (config := _mode_slice_config(session, mode)) is not None
        ]
    config = session.get("config")
    return [(None, config)] if isinstance(config, Mapping) else []


# The top-level homes that Session 46 moved into ``modes``: the flat draft,
# and the Legend edit, per-feature stroke, and per-mode ``ui`` keys.
_RETIRED_MODE_SCOPED_FIELDS: dict[str, frozenset[str]] = {
    "": FLAT_DRAFT_TOP_LEVEL_FIELDS,
    "editorState": frozenset({"featureStrokes"}),
    **{
        domain: frozenset(row.path for row in MODE_SCOPED_SETTINGS if row.domain == domain)
        for domain in ("editorState.legend", "ui")
    },
}


def _validate_mode_scoped_fields(session: Mapping[str, Any], version: int) -> None:
    """Admit ``modes`` in Session 46 only, and its draft nowhere else."""

    if version < MODE_SCOPED_SESSION_MIN_VERSION:
        for field in ("modes", "cliOptions"):
            if field in session:
                raise ValidationError(
                    f"Session version {version} cannot contain {field}.", diagnostic=_SESSION_FIELDS_INVALID
                )
        return
    if "cliOptions" in session and not isinstance(session["cliOptions"], Mapping):
        raise ValidationError("Session cliOptions must be an object.", diagnostic=_SESSION_FIELDS_INVALID)
    retired = sorted(
        f"{domain}.{field}" if domain else field
        for domain, fields in _RETIRED_MODE_SCOPED_FIELDS.items()
        if isinstance(container := _container_at(session, domain), Mapping)
        for field in fields & set(container)
    )
    if retired:
        raise ValidationError(
            f"Session version {version} keeps the Web draft of each mode in modes; "
            f"it cannot contain {', '.join(retired)}.",
            diagnostic=_SESSION_FIELDS_INVALID,
        )
    ui = session.get("ui")
    execution = ui.get("losatExecution") if isinstance(ui, Mapping) else None
    if execution is not None and (
        not isinstance(execution, Mapping) or set(execution) - set(LOSAT_EXECUTION_FIELDS)
    ):
        raise ValidationError(
            "ui.losatExecution holds only the LOSAT execution settings.", diagnostic=_SESSION_FIELDS_INVALID
        )


def _container_at(source: Mapping[str, Any], domain: str) -> object:
    current: object = source
    for part in domain.split(".") if domain else ():
        current = current.get(part) if isinstance(current, Mapping) else None
    return current


def _validate_mode_slices(session: Mapping[str, Any], version: int) -> None:
    """Validate each Session 46 mode slice against its own mode.

    A slice holds only the registry fields of its version (``slice_containers``); a missing field
    is that mode's default, and a missing slice is all defaults. Each slice
    runs the draft validators with its own mode, so a lane placement or a
    GUI-unmanaged override of one mode never reaches the other (OV-106).
    """
    from .web_support.config_overrides import validate_and_project_web_config_overrides

    modes = session.get("modes")
    if modes is None:
        return
    if not isinstance(modes, Mapping) or set(modes) - set(DIAGRAM_MODES):
        raise ValidationError(
            "Session modes holds a circular and a linear slice only.", diagnostic=_SESSION_FIELDS_INVALID
        )
    web_files = session.get("webFiles")
    bindings = web_files.get("bindings") if isinstance(web_files, Mapping) else None
    def bound_uids(slot: str) -> set[object]:
        cards = bindings.get(slot) if isinstance(bindings, Mapping) else None
        return {card.get("uid") for card in cards if isinstance(card, Mapping)} if isinstance(cards, list) else set()

    containers = slice_containers(version)
    # A Session 51 Circular drawing names its records by identity, a Session
    # 46-50 by source selector.
    identities = version >= DRAWINGS_SESSION_MIN_VERSION
    for mode, mode_slice in modes.items():
        _validate_mode_slice_fields(mode_slice, mode, containers)
        config = mode_slice.get("config", {})
        if "recordsOff" in config:
            _validate_records_off(
                config["recordsOff"], mode,
                bound_uids("linearSeqs" if mode == "linear" else "circularSources"),
                identities=identities,
            )
        _validate_display_placement_draft_config(config, mode=mode, scoped=False, current=True)
        _validate_feature_override_drafts(mode_slice.get("features", {}))
        overrides = config.get("unmanagedConfigOverrides")
        if overrides:
            validate_and_project_web_config_overrides(mode=mode, overrides=overrides)


def _is_record_identity(key: str, uids: set[object]) -> bool:
    """Whether ``key`` names a record of a bound card: the card uid (a file of
    one record) or ``<uid>:<k>``, ``k`` its 1-based position in the file."""

    base, _sep, position = key.rpartition(":")
    return key in uids or (base in uids and re.fullmatch(r"[1-9][0-9]*", position) is not None)


def _validate_records_off(records_off: object, mode: str, bound_uids: set[object], *, identities: bool) -> None:
    """Validate a slice's OFF records (record selection D-05), as the Web reader does.

    Each key appears once: a Linear card uid bound in ``webFiles``; a
    Circular source selector ``#N``, and in a Session 51 a Circular record
    identity of a bound File card (:func:`_is_record_identity`). A Session 51
    keeps a ``#N`` that the move of a Session 46-50 could not place
    (``circular_sources_of_mode_scoped``, OV-2869) until the Web reads the
    cards' records.
    """

    def names_record(key: str) -> bool:
        if mode == "linear":
            return key in bound_uids
        return (identities and _is_record_identity(key, bound_uids)) or _SOURCE_RECORD_SELECTOR.fullmatch(key) is not None

    if (
        not isinstance(records_off, list)
        or len(set(map(str, records_off))) != len(records_off)
        or not all(
            isinstance(key, str)
            and key
            and key == key.strip()
            and names_record(key)
            for key in records_off
        )
    ):
        raise ValidationError(
            f"Session modes.{mode}.config.recordsOff must list distinct record keys of its mode.",
            diagnostic=_SESSION_FIELDS_INVALID,
        )


def mode_slice_of_version(value: Mapping[str, object], version: int, container: str = "") -> dict[str, object]:
    """``value`` (a slice, or its ``container``) with only the keys a slice of a Session of ``version`` may hold
    (``slice_containers``): what a writer of that version writes from a current slice."""

    containers = slice_containers(version)
    kept: dict[str, object] = {}
    for key, child in value.items():
        if key not in containers[container]:
            continue
        path = f"{container}.{key}" if container else key
        kept[key] = mode_slice_of_version(child, version, path) if path in containers and isinstance(child, Mapping) else child
    return kept


def _validate_mode_slice_fields(
    value: object, mode: str, containers: Mapping[str, frozenset[str]], container: str = ""
) -> None:
    """Reject a slice field that the registry of the Session's version (``containers``) does not name."""

    label = f"modes.{mode}" + (f".{container}" if container else "")
    if not isinstance(value, Mapping):
        raise ValidationError(f"Session {label} must be an object.", diagnostic=_SESSION_FIELDS_INVALID)
    unknown = sorted(str(field) for field in set(value) - containers[container])
    if unknown:
        raise ValidationError(
            f"Session {label} cannot contain {', '.join(unknown)}.", diagnostic=_SESSION_FIELDS_INVALID
        )
    for field, child in value.items():
        child_container = f"{container}.{field}" if container else field
        if child_container in containers:
            _validate_mode_slice_fields(child, mode, containers, child_container)


def _validate_current_retired_active_config_paths(
    session: Mapping[str, Any],
    version: int,
) -> None:
    """Reject the two retired v40 circular-track draft paths."""

    config = session.get("config")
    if not isinstance(config, Mapping):
        return
    advanced = config.get("adv")
    if not isinstance(advanced, Mapping):
        return
    for field in ("cli_circular_track_order", "cli_circular_track_slots"):
        if field in advanced:
            raise ValidationError(
                f"Session version {version} cannot contain config.adv.{field}."
            )


def _validate_comparison_plan_edge(
    edge: object,
    allowed_fields: set[str],
    edge_ids: set[str],
) -> None:
    """Check one edge of a current Web comparison plan and add its ID to ``edge_ids``."""

    if not isinstance(edge, Mapping):
        raise ValidationError(
            "Each config.linearComparisonPlan edge must be an object."
        )
    unknown = sorted(str(field) for field in edge if field not in allowed_fields)
    if unknown:
        raise ValidationError(
            "config.linearComparisonPlan edge contains retired or unknown "
            f"field(s): {', '.join(unknown)}."
        )
    edge_id = str(edge.get("id") or "").strip()
    query_uid = str(edge.get("queryUid") or "").strip()
    subject_uid = str(edge.get("subjectUid") or "").strip()
    if not edge_id or not query_uid or not subject_uid:
        raise ValidationError(
            "Current comparison-plan edges require stable IDs and endpoint UIDs."
        )
    if edge_id in edge_ids:
        raise ValidationError(
            f"Current comparison-plan edge ID is duplicated: {edge_id}."
        )
    edge_ids.add(edge_id)
    if (
        type(edge.get("included")) is not bool
        or type(edge.get("fileActive")) is not bool
        or type(edge.get("losatFilenameActive")) is not bool
        or edge.get("source") not in {"losat", "upload"}
        or not isinstance(edge.get("losatFilename"), str)
    ):
        raise ValidationError(
            "Current comparison-plan edge metadata is invalid."
        )
    # The Web checks an entry with `isWindowLosatFilenameEntry` (services/linear-comparisons.js).
    window_names = edge.get("windowLosatFilenames", {})
    if not isinstance(window_names, Mapping) or not all(
        isinstance(key, str) and key.strip() and isinstance(name, str) and name.strip()
        for key, name in window_names.items()
    ):
        raise ValidationError(
            "config.linearComparisonPlan edge windowLosatFilenames must map "
            "unit edge keys to file names.",
            diagnostic=_SESSION_FIELDS_INVALID,
        )


def _validate_adopted_comparisons(session: Mapping[str, object], version: int, entries: object) -> None:
    """The comparisons a Session 51 Linear drawing's draft adopted from its
    committed request (``webFiles.bindings.linearCanonicalComparisons``, which
    only the Web's Save writes): a list of entries of a ``kind``, each with a
    ``file`` naming the resource that a committed comparison of its kind names;
    an entry with no file (a generated protein pipeline) names none. An older Session binds
    none: its drafts are projected from the committed request."""

    refusal = (
        f"Session version {version} cannot bind comparison artifacts outside "
        "the committed request."
    )
    if version < DRAWINGS_SESSION_MIN_VERSION or not isinstance(entries, list):
        raise ValidationError(refusal)
    request = session.get("renderRequest")
    comparisons = request.get("comparisons") if isinstance(request, Mapping) else None
    committed = {
        (comparison.get("kind"), comparison.get("resourceId"))
        for comparison in (comparisons if isinstance(comparisons, list) else [])
        if isinstance(comparison, Mapping)
        and isinstance(comparison.get("kind"), str) and isinstance(comparison.get("resourceId"), str)
    }
    for entry in entries:
        if not isinstance(entry, Mapping) or not isinstance(entry.get("kind"), str):
            raise ValidationError(refusal)
        file = entry.get("file")
        # ``_validate_web_file_bindings`` checked a file binding's own fields.
        if file is not None and (
            not isinstance(file, Mapping) or (entry["kind"], file.get("resourceId")) not in committed
        ):
            raise ValidationError(refusal)


def _validate_current_comparison_authority(
    session: Mapping[str, Any],
    version: int,
) -> None:
    """Reject retired v40 comparison fields and validate an optional Web draft."""

    config_value = (
        # Session 46 keeps the comparison draft in the Linear slice.
        _mode_slice_config(session, "linear")
        if session.get("version", 0) >= MODE_SCOPED_SESSION_MIN_VERSION
        else session.get("config")
    )
    config = config_value if isinstance(config_value, Mapping) else {}
    ui_value = session.get("ui")
    ui = ui_value if isinstance(ui_value, Mapping) else {}
    web_files_value = session.get("webFiles")
    web_files = web_files_value if isinstance(web_files_value, Mapping) else {}
    bindings_value = web_files.get("bindings")
    bindings = bindings_value if isinstance(bindings_value, Mapping) else {}
    adv_value = config.get("adv")
    adv = adv_value if isinstance(adv_value, Mapping) else {}
    layout_value = config.get("linearRecordLayout")
    layout = layout_value if isinstance(layout_value, Mapping) else None

    if "blastSource" in config or "blastSource" in adv:
        raise ValidationError(
            f"Session version {version} cannot contain retired blastSource state."
        )
    if "blastSource" in ui:
        raise ValidationError(
            f"Session version {version} cannot contain ui.blastSource."
        )
    if layout is not None and "comparisons" in layout:
        raise ValidationError(
            f"Session version {version} cannot contain "
            "config.linearRecordLayout.comparisons."
        )

    linear_sequences = bindings.get("linearSeqs")
    if isinstance(linear_sequences, list):
        for sequence in linear_sequences:
            if not isinstance(sequence, Mapping):
                continue
            if "blast" in sequence:
                raise ValidationError(
                    f"Session version {version} cannot contain per-record BLAST bindings."
                )
            if "losat_filename" in sequence:
                raise ValidationError(
                    f"Session version {version} cannot contain per-record LOSAT filenames."
                )
    linear_metadata = web_files.get("linearRecordMetadata")
    if isinstance(linear_metadata, list):
        for metadata in linear_metadata:
            if not isinstance(metadata, Mapping):
                continue
            if "losatFilename" in metadata or "losat_filename" in metadata:
                raise ValidationError(
                    f"Session version {version} cannot contain per-record LOSAT filenames."
                )
    if "linearCanonicalComparisons" in bindings:
        _validate_adopted_comparisons(session, version, bindings["linearCanonicalComparisons"])

    comparison_bindings_value = bindings.get("linearComparisons")
    if (
        "linearComparisons" in bindings
        and not isinstance(comparison_bindings_value, list)
    ):
        raise ValidationError("Current comparison file bindings must be an array.")
    comparison_bindings = (
        comparison_bindings_value
        if isinstance(comparison_bindings_value, list)
        else []
    )
    has_web_draft = (
        "linearRecordLayout" in config or "linearComparisonPlan" in config
    )
    if not has_web_draft and not comparison_bindings:
        return

    plan = config.get("linearComparisonPlan")
    if not isinstance(plan, Mapping):
        raise ValidationError(
            "Current Web comparison draft requires config.linearComparisonPlan."
        )
    if plan.get("mode") not in {"none", "adjacent", "selected"}:
        raise ValidationError("config.linearComparisonPlan.mode is invalid.")
    if plan.get("defaultSource") not in {"losat", "upload"}:
        raise ValidationError(
            "config.linearComparisonPlan.defaultSource is invalid."
        )
    edges = plan.get("edges")
    if not isinstance(edges, list):
        raise ValidationError("config.linearComparisonPlan.edges must be an array.")
    allowed_edge_fields = {
        "id",
        "queryUid",
        "subjectUid",
        "included",
        "fileActive",
        "losatFilenameActive",
        "source",
        "losatFilename",
        # The names typed on the window pairs of a record pair, by unit edge key (OV-2742).
        *(("windowLosatFilenames",) if version >= WINDOW_LOSAT_FILENAMES_SESSION_VERSION else ()),
    }
    edge_ids: set[str] = set()
    for edge in edges:
        _validate_comparison_plan_edge(edge, allowed_edge_fields, edge_ids)

    bound_ids: set[str] = set()
    for binding in comparison_bindings:
        if not isinstance(binding, Mapping):
            raise ValidationError(
                "Each current comparison file binding must be an object."
            )
        unknown = sorted(
            str(field) for field in binding if field not in {"id", "file"}
        )
        if unknown:
            raise ValidationError(
                "Current comparison file binding duplicates plan metadata: "
                + ", ".join(unknown)
                + "."
            )
        edge_id = str(binding.get("id") or "").strip()
        if not edge_id or edge_id not in edge_ids:
            raise ValidationError(
                "Current comparison file binding must reference a plan edge ID."
            )
        if edge_id in bound_ids:
            raise ValidationError(
                f"Current comparison file binding is duplicated: {edge_id}."
            )
        file_binding = binding.get("file")
        if not isinstance(file_binding, Mapping):
            raise ValidationError(
                "Each current comparison file binding requires a file resource binding."
            )
        bound_ids.add(edge_id)
    for edge in edges:
        if edge.get("fileActive") and str(edge.get("id") or "") not in bound_ids:
            raise ValidationError(
                "Active comparison file is missing its Web file binding: "
                f"{edge.get('id')}."
            )


def _validate_alignment_reset_receipt(
    session: Mapping[str, object],
    sources: Mapping[str, SessionResourceSource],
) -> None:
    """Admit optional artifact restoration history without interpreting render policy."""
    editor = session.get("editorState")
    request = session.get("renderRequest")
    plan = request.get("layout", {}).get("similarityAlignment") if isinstance(request, Mapping) else None
    schema = request.get("schema") if isinstance(request, Mapping) else None
    # One rule with services/session-authority.js: request schema 8 and later.
    if (isinstance(schema, int) and not isinstance(schema, bool) and schema >= 8 and plan
            and isinstance(editor, Mapping) and "alignmentResetReceipt" not in editor):
        raise ValidationError("Current alignment Session requires editorState.alignmentResetReceipt.")
    receipt = editor.get("alignmentResetReceipt") if isinstance(editor, Mapping) else None
    if receipt is None:
        return
    def invalid() -> NoReturn:
        raise ValidationError("Alignment reset receipt is malformed or stale.")

    if (not isinstance(receipt, Mapping)
            or set(receipt) != {"binding", "directions", "referenceDeltaX"}
            or not isinstance(receipt.get("binding"), str)
            or not re.fullmatch(r"[0-9a-f]{64}", receipt["binding"])
            or not isinstance(receipt.get("directions"), list)
            or not isinstance(plan, Mapping) or not isinstance(request, Mapping)
            or request.get("mode") != "linear"):
        invalid()
    eligible = {item["recordKey"] for item in plan["records"] if item["status"] != "skipped"}
    keys: set[str] = set()
    for delta in receipt["directions"]:
        if (not isinstance(delta, Mapping) or set(delta) != {"recordKey", "before", "after"}
                or delta["recordKey"] not in eligible or delta["recordKey"] in keys
                or not isinstance(delta["before"], bool) or not isinstance(delta["after"], bool)
                or delta["before"] == delta["after"]):
            invalid()
        keys.add(delta["recordKey"])
    delta = receipt["referenceDeltaX"]
    if delta is not None and (not isinstance(delta, Mapping)
            or set(delta) != {"recordKey", "deltaX"}
            or delta["recordKey"] != plan["reference"]["recordKey"]
            or isinstance(delta["deltaX"], bool) or not isinstance(delta["deltaX"], (int, float))
            or not math.isfinite(delta["deltaX"]) or delta["deltaX"] == 0):
        invalid()
    fingerprints: dict[str, str] = {}
    from .api.record_planning import SourceFileContents

    def source_identity(source: Mapping[str, Any]) -> dict[str, str]:
        identity = {}
        for key, value in source.items():
            if key == "kind":
                identity[key] = value
            else:
                if value not in fingerprints:
                    descriptors = session.get("resources")
                    if not isinstance(descriptors, Mapping) or not isinstance(descriptors.get(value), Mapping):
                        invalid()
                    try:
                        content = read_resource_bytes(SessionResources(descriptors, sources), value)
                    except (ValidationError, TypeError, KeyError) as exc:
                        raise ValidationError("Alignment reset receipt resource is invalid.") from exc
                    fingerprints[value] = SourceFileContents.fingerprint((content,))
                identity[key] = fingerprints[value]
        return identity

    from .session_request_codec import stored_record_windows

    def region_binding(record: Mapping[str, object]) -> object:
        # One window binds as the region it was before windows (request schema 10), so stored receipts still match.
        spans = [{"start": window["start"], "end": window["end"]} for window in stored_record_windows(record)]
        return spans[0] if len(spans) == 1 else spans or None

    records = [{
        "recordKey": record["recordKey"], "source": source_identity(record["source"]),
        "selector": record["selector"],
        "region": region_binding(record), "display": record["display"],
    } for record in request["records"]]
    binding = {"plan": {**plan, "records": sorted(plan["records"], key=lambda item: item["recordKey"].encode("utf-16be"))},
               "records": sorted(records, key=lambda item: item["recordKey"].encode("utf-16be"))}
    digest = hashlib.sha256(json.dumps(binding, ensure_ascii=False, sort_keys=True,
                                     separators=(",", ":")).encode()).hexdigest()
    if receipt["binding"] != digest:
        raise ValidationError("Alignment reset receipt source or plan binding changed.")


def _validate_current_top_level_fields(session: Mapping[str, Any]) -> None:
    unknown_fields = sorted(
        str(field)
        for field in session
        if field not in CURRENT_SESSION_TOP_LEVEL_FIELDS
    )
    if unknown_fields:
        raise ValidationError(
            "Session contains unclassified top-level field(s): "
            + ", ".join(unknown_fields)
            + "."
        )


def other_mode_result_view(session: Mapping[str, Any]) -> dict[str, Any]:
    """The Session as its ``otherModeResult`` set would be at the top level."""
    other = session.get("otherModeResult")
    if not isinstance(other, Mapping):
        raise ValidationError("Session has no otherModeResult.", diagnostic=_OTHER_MODE_RESULT_INVALID)
    return {**session, **other}


def _validate_other_mode_result(
    session: Mapping[str, object],
    version: int,
    sources: Mapping[str, SessionResourceSource],
) -> None:
    """Admit the other diagram mode's committed Result set (Session 46)."""
    if "otherModeResult" not in session:
        return
    other = session["otherModeResult"]
    if not isinstance(other, Mapping) or set(other) - OTHER_MODE_RESULT_FIELDS:
        raise ValidationError("Session otherModeResult must contain only a committed Result set.", diagnostic=_OTHER_MODE_RESULT_INVALID)
    top_request = session.get("renderRequest")
    request = other.get("renderRequest")
    if (
        not isinstance(top_request, Mapping)
        or not isinstance(request, Mapping)
        or request.get("mode") not in ("circular", "linear")
        or request.get("mode") == top_request.get("mode")
        or request.get("schema") != top_request.get("schema")
    ):
        raise ValidationError("Session otherModeResult requires a committed request of the other mode.", diagnostic=_OTHER_MODE_RESULT_INVALID)
    view = other_mode_result_view(session)
    _validate_current_feature_payloads(view, version)
    _validate_current_feature_catalog_authority(view, version)
    if not other.get("results"):
        raise ValidationError("Session otherModeResult requires a Result.", diagnostic=_OTHER_MODE_RESULT_INVALID)
    _validate_alignment_reset_receipt(view, sources)
    from .session_resources import canonical_resource_ids

    declared = session.get("resources")
    missing = sorted(canonical_resource_ids(request) - set(declared if isinstance(declared, Mapping) else ()))
    if missing:
        raise ValidationError(
            "Session otherModeResult names missing resource(s): " + ", ".join(missing) + ".",
            diagnostic=_OTHER_MODE_RESULT_INVALID,
        )
    editor = other.get("editorState")
    legend = editor.get("legend", {}) if isinstance(editor, Mapping) else None
    ui = other.get("ui", {})
    _validate_other_mode_run_metadata(other.get("runMetadata", {}), other["results"])
    if (
        not isinstance(editor, Mapping)
        or set(editor) - OTHER_MODE_RESULT_EDITOR_FIELDS
        or not isinstance(legend, Mapping)
        or set(legend) - OTHER_MODE_RESULT_LEGEND_FIELDS
        or not isinstance(ui, Mapping)
        or set(ui) - OTHER_MODE_RESULT_UI_FIELDS
    ):
        raise ValidationError("Session otherModeResult editorState and ui hold only that Result set's fields.", diagnostic=_OTHER_MODE_RESULT_INVALID)


def _index(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool) and value >= 0


def _validate_other_mode_run_metadata(run_metadata: Any, results: list[Any]) -> None:
    """The other set's ``runMetadata``, checked as the Web reader checks it."""
    if not isinstance(run_metadata, Mapping) or set(run_metadata) - OTHER_MODE_RESULT_RUN_METADATA_FIELDS:
        raise ValidationError("Session otherModeResult.runMetadata holds only that Result set's metadata.", diagnostic=_OTHER_MODE_RESULT_INVALID)
    for key in ("annotationWarnings", "comparisonWarnings", "featureIdentityNotices"):
        if key in run_metadata and not isinstance(run_metadata[key], list):
            raise ValidationError(f"Session otherModeResult.runMetadata.{key} must be an array.", diagnostic=_OTHER_MODE_RESULT_INVALID)

    def result_named(index: Any, name: Any) -> bool:
        return (
            _index(index) and index < len(results) and isinstance(results[index], Mapping)
            and results[index].get("name") == name
        )

    for warning in run_metadata.get("annotationWarnings", []):
        if (
            not isinstance(warning, Mapping) or set(warning) != ANNOTATION_WARNING_FIELDS
            or warning["code"] not in ANNOTATION_WARNING_CODES
            or not all(isinstance(warning[key], str) for key in ("setId", "annotationId", "recordId", "message", "resultName"))
            or not warning["setId"] or not warning["annotationId"]
            or not all(_index(warning[key]) for key in ("recordIndex", "missingCount", "resultIndex"))
            or (warning["code"] == "feature_selector_unmatched") != (warning["missingCount"] > 0)
            or not result_named(warning["resultIndex"], warning["resultName"])
        ):
            raise ValidationError("Annotation warnings do not match the successful Result metadata schema.", diagnostic=_OTHER_MODE_RESULT_INVALID)
    for warning in run_metadata.get("comparisonWarnings", []):
        if (
            not isinstance(warning, Mapping) or set(warning) != COMPARISON_WARNING_FIELDS
            or warning["code"] not in COMPARISON_WARNING_CODES
            or not all(isinstance(warning[key], str) for key in ("queryRecordId", "subjectRecordId", "message", "resultName"))
            or not warning["message"]
            or not isinstance(warning["exampleIds"], list)
            or not all(isinstance(item, str) for item in warning["exampleIds"])
            or not all(_index(warning[key]) for key in ("queryRecordIndex", "subjectRecordIndex", "resultIndex"))
            or not _index(warning["rowCount"]) or warning["rowCount"] < 1
            or not result_named(warning["resultIndex"], warning["resultName"])
        ):
            raise ValidationError("Comparison warnings do not match the successful Result metadata schema.", diagnostic=_OTHER_MODE_RESULT_INVALID)
    for notice in run_metadata.get("featureIdentityNotices", []):
        if (
            not isinstance(notice, Mapping) or set(notice) != FEATURE_IDENTITY_NOTICE_FIELDS
            or not isinstance(notice["recordKey"], str) or not notice["recordKey"]
            or not isinstance(notice["biologicalFeatureId"], str) or not notice["biologicalFeatureId"]
            or notice["status"] not in FEATURE_IDENTITY_NOTICE_STATUSES
            or not isinstance(notice["kinds"], list) or not notice["kinds"]
            or not all(kind in FEATURE_IDENTITY_NOTICE_KINDS for kind in notice["kinds"])
            or not _index(notice["resultIndex"]) or notice["resultIndex"] >= len(results)
        ):
            raise ValidationError("runMetadata.featureIdentityNotices contains an invalid notice.", diagnostic=_OTHER_MODE_RESULT_INVALID)


def _validate_current_feature_payloads(
    session: Mapping[str, Any],
    version: int,
) -> None:
    """Reject the derived feature payloads a current Session never stores, and
    require its results array."""

    features = session.get("features")
    if isinstance(features, Mapping):
        duplicated = CURRENT_WRITER_FORBIDDEN_FEATURE_FIELDS & set(features)
        if duplicated:
            raise ValidationError(
                f"Session version {version} cannot contain derived feature payloads in "
                f"features: {', '.join(sorted(duplicated))}."
            )
    elif "features" in session:
        raise ValidationError("Session features must be an object when present.")

    orthogroup_state = session.get("orthogroupState")
    if isinstance(orthogroup_state, Mapping):
        if "groups" in orthogroup_state:
            raise ValidationError(
                f"Session version {version} cannot contain derived orthogroupState.groups."
            )
    elif "orthogroupState" in session:
        raise ValidationError(
            "Session orthogroupState must be an object when present."
        )
    if not isinstance(session.get("results"), list):
        raise ValidationError(f"Session version {version} requires a results array.")


def _validate_current_feature_catalog_authority(
    session: Mapping[str, Any],
    version: int,
) -> None:
    """Require the version-owned catalog of the Results, each a named plain SVG."""

    catalog_schema = FEATURE_CATALOG_SCHEMA_BY_SESSION_VERSION.get(version, 3)
    results = session.get("results")
    assert isinstance(results, list)
    editor_state = session.get("editorState")
    if (
        not isinstance(editor_state, Mapping)
        or "featureCatalog" not in editor_state
    ):
        raise ValidationError(
            f"Session version {version} "
            + (
                "Results require editorState.featureCatalog."
                if results
                else "requires editorState.featureCatalog."
            )
        )
    catalog = (
        editor_state.get("featureCatalog")
        if isinstance(editor_state, Mapping)
        else None
    )
    if not results:
        if catalog is not None and (
            not isinstance(catalog, Mapping)
            or catalog.get("schema") != catalog_schema
            or catalog.get("items") != []
        ):
            raise ValidationError(
                "An empty Result set requires an empty feature catalog."
            )
        return
    if not isinstance(catalog, Mapping):
        raise ValidationError(
            f"Session version {version} Results require editorState.featureCatalog."
        )
    items = catalog.get("items")
    if (
        catalog.get("schema") != catalog_schema
        or not isinstance(items, list)
        or len(items) != len(results)
    ):
        raise ValidationError(
            "Session feature catalog must contain one version-compatible item per Result."
        )

    from .web_support.feature_catalog import (
        promote_legacy_feature_catalog,
        select_feature_catalog_item,
    )

    result_names: list[str] = []
    for result in results:
        if not isinstance(result, Mapping):
            raise ValidationError("Session results must contain objects.")
        raw_result_name = result.get("name")
        result_name = (
            raw_result_name.strip()
            if isinstance(raw_result_name, str)
            else ""
        )
        content = result.get("content")
        if (
            not result_name
            or result_name.lower().endswith(".interactive.svg")
            or not isinstance(content, str)
            or "<svg" not in content
        ):
            raise ValidationError(
                "Each current Session Result must be a named plain SVG."
            )
        if (
            "gbdraw-interactive-feature-metadata" in content
            or "gbdraw-interactive-feature-script" in content
        ):
            raise ValidationError(
                "Current Session Results must contain plain SVG only."
            )
        result_names.append(result_name)
    try:
        # A schema 3 catalog is read as promoted, which may infer what the
        # current rules require (OV-269); its promoted form is the one validated.
        if catalog_schema == 3:
            catalog = promote_legacy_feature_catalog(catalog, schema=SEQUENCE_FEATURE_CATALOG_SCHEMA)
            catalog_schema = SEQUENCE_FEATURE_CATALOG_SCHEMA
        for result_index, result_name in enumerate(result_names):
            select_feature_catalog_item(
                catalog,
                result_index=result_index,
                result_name=result_name,
                expected_schema=catalog_schema,
            )
    except GbdrawError as exc:
        raise ValidationError(str(exc)) from exc


def empty_protein_identity_manifest() -> dict[str, Any]:
    """Return an empty, valid protein identity manifest."""

    return {
        "schema": PROTEIN_IDENTITY_MANIFEST_SCHEMA,
        "proteinSets": {},
        "recordAnalyses": {},
        "recordInstances": {},
    }


def classify_raw_losat_cache_entry(entry: object) -> str:
    """Classify a raw LOSAT entry without guessing its schema owner."""

    if (
        not isinstance(entry, Mapping)
        or entry.get("kind") != "raw-losat"
        or not isinstance(entry.get("text"), str)
    ):
        return "invalid"
    schema = entry.get("schema")
    program = str(entry.get("program") or "").lower()
    identity_kind = entry.get("identityKind")
    from .analysis.protein_colinearity import (
        is_legacy_protein_losat_cache_entry,
        is_protein_losat_cache_entry,
    )

    if is_protein_losat_cache_entry(entry):
        return "protein-current"
    if is_legacy_protein_losat_cache_entry(entry):
        return "protein-legacy"
    if (
        schema == NUCLEOTIDE_LOSAT_CACHE_SCHEMA
        and program != "blastp"
        and identity_kind in {None, "nucleotide"}
    ):
        return "nucleotide-current"
    return "invalid"


def validate_current_session_artifacts(
    session: Mapping[str, Any],
    admission: SessionAdmission = CLI_SESSION_ADMISSION,
) -> None:
    """Validate current cache, manifest, and legacy artifact boundaries; the
    manifest resolution of protein caches only with ``admission.losat_manifest``."""

    session_version = session.get("version")
    for _, config in _session_draft_configs(session):
        validate_current_web_state_field_names(
            config,
            include_linear_label_visibility=(
                isinstance(session_version, int)
                and session_version >= TYPED_DRAFT_SESSION_MIN_VERSION
            ),
        )
    cache_entries = _artifact_entries(session, "losatCache")
    protein_entries: list[Mapping[str, Any]] = []
    seen_cache_keys: set[str] = set()
    for index, entry in enumerate(cache_entries):
        classification = classify_raw_losat_cache_entry(entry)
        if classification == "protein-legacy":
            raise ValidationError(
                f"Session version {session_version} cannot store legacy protein "
                "entries in losatCache; "
                "use the matching legacyArtifacts candidate envelope."
            )
        if classification == "invalid":
            raise ValidationError(
                f"Invalid current LOSAT cache entry at losatCache.entries[{index}]."
            )
        assert isinstance(entry, Mapping)
        key = entry.get("key")
        if not isinstance(key, str) or not key:
            raise ValidationError(
                f"LOSAT cache entry at losatCache.entries[{index}] requires a key."
            )
        if key in seen_cache_keys:
            raise ValidationError(f"Duplicate LOSAT cache key: {key!r}.")
        seen_cache_keys.add(key)
        if classification == "protein-current":
            protein_entries.append(entry)

    derived_entries = _artifact_entries(session, "losatDerivedCache")
    seen_derived_keys: set[str] = set()
    for index, entry in enumerate(derived_entries):
        if not _is_current_derived_cache_entry(entry):
            raise ValidationError(
                "Invalid current derived LOSATP cache entry at "
                f"losatDerivedCache.entries[{index}]."
            )
        assert isinstance(entry, Mapping)
        key = str(entry["key"])
        if key in seen_derived_keys:
            raise ValidationError(f"Duplicate derived LOSATP cache key: {key!r}.")
        seen_derived_keys.add(key)

    manifest = session.get("proteinIdentityManifest")
    validated_manifest = (
        _validated_protein_identity_manifest(manifest)
        if manifest is not None
        else None
    )
    if manifest is not None and validated_manifest is None:
        raise ValidationError("Invalid proteinIdentityManifest schema-2 artifact.")
    if admission.losat_manifest:
        if protein_entries and manifest is None:
            raise ValidationError(
                "Current protein LOSATP cache entries require proteinIdentityManifest."
            )
        if protein_entries:
            assert validated_manifest is not None
            for index, entry in enumerate(protein_entries):
                if not _protein_raw_entry_matches_manifest(entry, validated_manifest):
                    raise ValidationError(
                        "Protein LOSATP cache entry does not resolve through the manifest: "
                        f"losatCache.entries[{index}]."
                    )
        if derived_entries:
            try:
                validate_current_derived_protein_artifacts(
                    derived_entries,
                    validated_manifest,
                )
            except ValidationError as exc:
                raise ValidationError(
                    "Current derived LOSATP cache contains unresolved protein references."
                ) from exc

    legacy_artifacts = session.get("legacyArtifacts")
    if legacy_artifacts is None:
        return
    if not isinstance(legacy_artifacts, Mapping):
        raise ValidationError("Session legacyArtifacts must be an object when present.")
    candidates = legacy_artifacts.get("proteinRawCandidates")
    if candidates is not None:
        _validate_legacy_protein_candidate_envelope(candidates)
    derived_evidence = legacy_artifacts.get("proteinDerivedEvidence")
    if derived_evidence is not None:
        _validate_legacy_derived_evidence(derived_evidence)


_PLACEMENT_LANE_MODES = {
    "outward": "circular",
    "inward": "circular",
    "above": "linear",
    "below": "linear",
}


def _migrate_session_feature_placements(placements: object) -> object:
    """Scope the Session 41-44 placement drafts keyed by [recordKey, featureId].

    Such a row reached every request with its record key, so a Main row is kept
    for both modes and a lane row for the mode of its side. A row whose key does
    not encode its identity is kept as is, and the draft check rejects it. This
    is the twin of ``migrateSessionFeaturePlacements`` in the Web
    ``feature-edit-migration.js``; ``tests/fixtures/feature-placement-migration.json``
    pins both.
    """

    if not isinstance(placements, Mapping):
        return placements
    migrated: dict[str, Any] = {}
    for key, row in placements.items():
        fields = row if isinstance(row, Mapping) else {}
        target = fields.get("placement")
        target = target if isinstance(target, Mapping) else {}
        encoded = json.dumps(
            [fields.get("recordKey"), fields.get("biologicalFeatureId")],
            ensure_ascii=False,
            separators=(",", ":"),
        )
        modes: list[str] = []
        if key == encoded:
            if target.get("kind") == "main":
                modes = ["circular", "linear"]
            elif isinstance(target.get("side"), str) and target["side"] in _PLACEMENT_LANE_MODES:
                modes = [_PLACEMENT_LANE_MODES[target["side"]]]
        if not modes:
            migrated[key] = row
        for scope in modes:
            scoped = {"scope": scope, **fields}
            migrated[_feature_identity_key_of(scoped) or key] = scoped
    return migrated


# The Web readers' ``String(value ?? '')`` and ``.trim()`` (JS_WHITESPACE), so
# the twins below read text as the Web does.


def _js_string(value: object) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return value
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return str(int(value)) if value.is_integer() and abs(value) < 1e21 else repr(value)
    if isinstance(value, list):
        return ",".join(_js_string(item) for item in value)
    return "[object Object]"


def _js_text(value: object) -> str:
    return _js_string(value).strip(JS_WHITESPACE)


def _feature_identity_key(scope: object, record_key: object, feature_id: object) -> str:
    """The draft key of one feature in one mode, or ``""`` for an invalid identity.

    The twin of ``featureIdentityKey`` in the Web ``feature-placement.js``.
    """

    if (
        scope in DRAFT_SCOPES
        and isinstance(record_key, str)
        and isinstance(feature_id, str)
        and record_key.strip(JS_WHITESPACE)
        and feature_id.strip(JS_WHITESPACE)
        and "\0" not in record_key + feature_id
    ):
        return _draft_identity_key(str(scope), record_key, feature_id)
    return ""


def _feature_identity_key_of(row: Mapping[str, Any]) -> str:
    record_key = row.get("record_key")
    feature_id = row.get("biological_feature_id")
    return _feature_identity_key(
        row.get("scope"),
        row.get("recordKey") if record_key is None else record_key,
        row.get("biologicalFeatureId") if feature_id is None else feature_id,
    )


# Session 44 and older kept per-feature edits in four maps keyed by rendered SVG
# ID (RETIRED_RENDERED_ID_FEATURE_FIELDS). A rendered ID is
# ``<hash>[_record_<n>][__instance_<s>_<digest>]``, optionally with a part suffix.
_RENDERED_PART_SUFFIX = re.compile(r"__(?:part|line)[0-9]+\Z")
_RENDERED_INSTANCE_SUFFIX = re.compile(r"__instance_([A-Za-z0-9_.-]+?)_[0-9a-f]{16}\Z")
_RENDERED_RECORD_INSTANCE = re.compile(r"record_([1-9][0-9]*)")
_RENDERED_SOURCE_INSTANCE = re.compile(r"0|[1-9][0-9]*")
_RENDERED_LINEAR_RECORD = re.compile(r"([^\n\r\u2028\u2029]*)_record_([1-9][0-9]*)\Z")
_FEATURE_VISIBILITY_EDIT_VALUES = {
    "on": "on",
    "off": "off",
    "exclude_matching": "exclude_matching",
    "suppress": "exclude_matching",
}
_FEATURE_EDIT_DRAFT_FIELDS = ("featureVisibility", "labelVisibility", "labelText", "labelSourceText")


def _rendered_id_without_part(rendered_id: object) -> str:
    return _RENDERED_PART_SUFFIX.sub("", _js_text(rendered_id), count=1)


def _parse_rendered_id(rendered_id: object) -> tuple[str, int | None, int | None]:
    """The stable hash, one-based record position, and source index of a rendered ID."""

    rest = _rendered_id_without_part(rendered_id)
    record_ordinal: int | None = None
    source_index: int | None = None
    match = _RENDERED_INSTANCE_SUFFIX.search(rest)
    while match:
        instance = match.group(1)
        record = _RENDERED_RECORD_INSTANCE.fullmatch(instance)
        if record:
            if record_ordinal is None:
                record_ordinal = int(record.group(1))
        elif _RENDERED_SOURCE_INSTANCE.fullmatch(instance) and source_index is None:
            source_index = int(instance)
        rest = rest[: match.start()]
        match = _RENDERED_INSTANCE_SUFFIX.search(rest)
    linear_record = _RENDERED_LINEAR_RECORD.match(rest)
    if linear_record:
        rest = linear_record.group(1)
        if record_ordinal is None:
            record_ordinal = int(linear_record.group(2))
    return rest, record_ordinal, source_index


def _safe_integer(value: object) -> int | None:
    if isinstance(value, bool):
        return None
    if isinstance(value, float) and value.is_integer():
        value = int(value)
    if isinstance(value, int) and abs(value) <= JS_MAX_SAFE_INTEGER:
        return value
    return None


def _mapping_list(value: object) -> list[Mapping[str, Any]]:
    """The entries of a JSON array, each read as an object (a non-object reads as empty)."""

    return [item if isinstance(item, Mapping) else {} for item in value] if isinstance(value, list) else []


@dataclass(frozen=True)
class FeatureEditMigration:
    """The Session 46 ``features`` of an older Session and what Load would report."""

    features: dict[str, Any]
    dropped_count: int
    narrowed_visibility_count: int


# An identity of the feature index: the draft key, the hash a rendered ID
# names, the source feature index, and the one-based record position.
_IndexedFeature = tuple[str, str, int | None, int]
_LINEAR_RECORD_SUFFIX = re.compile(r"_record_([1-9][0-9]*)(?=__|\Z)")


def _catalog_feature_index(
    catalog: object, mode: object
) -> tuple[dict[str, dict[str, None]], list[_IndexedFeature]]:
    """The rendered IDs and source features of a saved feature catalog (schema 3-5)."""

    rendered_by_id: dict[str, dict[str, None]] = {}
    biological: list[_IndexedFeature] = []
    items = catalog.get("items") if isinstance(catalog, Mapping) else None
    for item in _mapping_list(items):
        record_keys_value = item.get("recordKeys")
        record_keys = (
            [_js_text(record_key) for record_key in record_keys_value]
            if isinstance(record_keys_value, list)
            else []
        )
        for feature in _mapping_list(item.get("features")):
            key = _feature_identity_key(
                mode, _js_text(feature.get("recordKey")), _js_text(feature.get("biologicalFeatureId"))
            )
            svg_id = _rendered_id_without_part(feature.get("svgId"))
            if key and svg_id:
                rendered_by_id.setdefault(svg_id, {})[key] = None
        for feature in _mapping_list(item.get("biologicalFeatures")):
            record_key = _js_text(feature.get("recordKey"))
            feature_id = _js_text(feature.get("biologicalFeatureId"))
            key = _feature_identity_key(mode, record_key, feature_id)
            if key:
                biological.append(
                    (
                        key,
                        _js_text(feature.get("stableFeatureId")) or feature_id,
                        _safe_integer(feature.get("sourceFeatureIndex")),
                        record_keys.index(record_key) + 1 if record_key in record_keys else 0,
                    )
                )
    return rendered_by_id, biological


def _nonnegative_integer(value: object) -> int | None:
    """``Number(value)`` when it is a non-negative safe integer (``null`` and ``''`` are not)."""

    if value is None or value == "":
        return None
    number = _js_number(value)
    if math.isfinite(number) and number.is_integer() and 0 <= number <= JS_MAX_SAFE_INTEGER:
        return int(number)
    return None


def _first(feature: Mapping[str, Any], *fields: str) -> object:
    """The first of ``fields`` that is set (JavaScript ``a ?? b``)."""

    for field in fields:
        value = feature.get(field)
        if value is not None:
            return value
    return None


def _promoted_request_records(request: Mapping[str, Any]) -> object:
    """The request records with the cardinality Web Load promotes schema 1-5 records to (OV-149)."""

    from .session_request_codec import legacy_record_cardinality

    records = request.get("records")
    schema = request.get("schema")
    if not isinstance(records, list) or not isinstance(schema, int) or schema >= 6:
        return records
    return [
        {**record, "cardinality": legacy_record_cardinality(request.get("mode"), record).value}
        if isinstance(record, Mapping)
        else record
        for record in records
    ]


def _legacy_feature_index(legacy: object, mode: object) -> list[_IndexedFeature]:
    """The source features of a Session without a feature catalog (31-33, 39).

    Such a Session keyed an edit by the rendered ID ``<drawn hash>[_record_<n>]
    [__instance_<s>_<digest>]``: the feature's hash in the drawn (cropped,
    reverse-complemented) record and the record's position in the Result.
    ``legacy`` holds the request ``records`` and ``features``: the Session's
    source features read again with its crops and orientations (each with its
    drawn hash beside its source hash) or else its saved feature metadata,
    whose drawn hash serves only records drawn untransformed;
    ``biologicalFeatures`` are every source feature read again. A feature's
    input is its request record (Linear: ``fileIdx``; Circular: one file) and
    ``record_idx`` its record in that input. Identities are the renderer's:
    the record key, ``expanded_record_key`` for each record of an ALL input
    with several records, and the source hash, ``~<source index>`` when the record
    has it twice.
    """
    from .api.requests import expanded_record_key

    fields = legacy if isinstance(legacy, Mapping) else {}
    linear = mode == "linear"
    records_value = fields.get("records")
    records = (
        [record if isinstance(record, Mapping) else {} for record in records_value]
        if isinstance(records_value, list)
        else []
    )

    def describe(feature: Mapping[str, Any]) -> tuple[int | None, int | None, int | None, str, str]:
        ordinal = _LINEAR_RECORD_SUFFIX.search(_js_text(_first(feature, "svg_id", "svgId")))
        svg_ordinal = int(ordinal.group(1)) if ordinal else None
        file_index = _nonnegative_integer(feature.get("fileIdx"))
        if linear:
            input_index = file_index if file_index is not None else (
                svg_ordinal - 1 if svg_ordinal else None
            )
        else:
            input_index = 0
        record_index = (
            0
            if linear and file_index is None
            else _nonnegative_integer(_first(feature, "record_idx", "recordIndex"))
        )
        source_index = next(
            (
                index
                for index in (
                    _nonnegative_integer(feature.get(field))
                    for field in ("source_feature_index", "sourceFeatureIndex", "feature_index")
                )
                if index is not None
            ),
            None,
        )
        drawn_hashes = (
            selector.get("hash") if isinstance(selector, Mapping) else None
            for selector in (feature.get("drawn_selector"), feature.get("drawnSelector"))
        )
        return (
            input_index,
            record_index,
            source_index,
            _js_text(_first(feature, "stable_feature_id", "stableFeatureId", "stable_svg_id")),
            _js_text(next((value for value in drawn_hashes if value is not None), None)),
        )

    def described(value: object) -> list[tuple[int, int, int | None, str, str]]:
        entries: list[tuple[int, int, int | None, str, str]] = []
        for input_index, record_index, source_index, source_hash, drawn_hash in map(
            describe, _mapping_list(value)
        ):
            if input_index is not None and record_index is not None and source_hash:
                entries.append((input_index, record_index, source_index, source_hash, drawn_hash))
        return entries

    listed = described(fields.get("features"))
    biological_value = fields.get("biologicalFeatures")
    sources = (
        described(biological_value)
        if isinstance(biological_value, list) and biological_value
        else listed
    )
    record_counts: dict[int, int] = {}
    for input_index, record_index, *_ in (*listed, *sources):
        record_counts[input_index] = max(record_counts.get(input_index) or 1, record_index + 1)

    def record_of(input_index: int, record_index: int) -> Mapping[str, Any] | None:
        position = input_index if linear else (record_index if len(records) > 1 else 0)
        return records[position] if position < len(records) else None

    def record_key_of(input_index: int, record_index: int) -> str:
        record = record_of(input_index, record_index)
        record_key = _js_text(record.get("recordKey")) if record is not None else ""
        if not record_key:
            return ""
        assert record is not None
        if (
            record.get("cardinality") == "all"
            and (linear or len(records) == 1)
            and record_counts.get(input_index, 0) > 1
        ):
            return expanded_record_key(record_key, record_index + 1)
        return record_key

    offsets: dict[int, int] = {}
    offset = 0
    for input_index in range(len(records)):
        offsets[input_index] = offset
        offset += record_counts.get(input_index) or 1
    hash_counts: dict[tuple[str, str], int] = {}
    for input_index, record_index, _, source_hash, _ in sources:
        identity = (record_key_of(input_index, record_index), source_hash)
        hash_counts[identity] = hash_counts.get(identity, 0) + 1
    biological: list[_IndexedFeature] = []
    seen: set[tuple[str, str, int]] = set()
    for input_index, record_index, source_index, source_hash, drawn_hash in listed:
        record = record_of(input_index, record_index)
        transformed = record is not None and _drawn_transformed(record)
        drawn_hash = drawn_hash or ("" if transformed else source_hash)
        record_key = record_key_of(input_index, record_index)
        if not drawn_hash or not record_key:
            continue
        duplicated = hash_counts.get((record_key, source_hash), 0) > 1
        if duplicated and source_index is None:
            continue
        key = _feature_identity_key(
            mode, record_key, indexed_feature_id(source_hash, source_index) if duplicated else source_hash
        )
        record_ordinal = (
            offsets.get(input_index, 0) + record_index + 1 if linear else record_index + 1
        )
        once = (key, drawn_hash, record_ordinal)
        if not key or once in seen:
            continue
        seen.add(once)
        biological.append((key, drawn_hash, source_index, record_ordinal))
    return biological


# The last Session version whose `hash` color rules a Web writer filled with
# the hash of the drawn feature (release 0.13.0: Session 30, first-parent main:
# Session 44); `hash=` names the source-record hash after it (OV-401, release
# D-39).
DRAWN_HASH_RULE_SESSION_MAX_VERSION = 44

# A feature a saved diagram drew: its source hash, the hash it was drawn with,
# its source index, and its one-based record position in its Result.
DrawnFeature = tuple[str, str, int | None, int]


def _drawn_features_of_index(index: Sequence[_IndexedFeature]) -> list[DrawnFeature]:
    """The features of a feature index (:func:`_legacy_feature_index`,
    :func:`_catalog_drawn_features`) with the source hash of their identity key."""

    return [
        (_SOURCE_INDEX_SUFFIX.sub("", json.loads(key)[2], count=1), drawn_hash, source_index, ordinal)
        for key, drawn_hash, source_index, ordinal in index
    ]


def _catalog_drawn_features(catalog: object, mode: object) -> list[_IndexedFeature]:
    """Each feature a saved catalog (schema 3 or 4) drew, by the hash it was drawn with.

    A catalog row's rendered ID (``svgId``) carries the feature's hash in its
    drawn (cropped, reverse-complemented) record. The record position is the
    rendered ID's or the row's place in its item's records.
    """

    drawn: list[_IndexedFeature] = []
    items = catalog.get("items") if isinstance(catalog, Mapping) else None
    for item in _mapping_list(items):
        record_keys_value = item.get("recordKeys")
        record_keys = (
            [_js_text(record_key) for record_key in record_keys_value]
            if isinstance(record_keys_value, list)
            else []
        )
        for feature in _mapping_list(item.get("features")):
            record_key = _js_text(feature.get("recordKey"))
            key = _feature_identity_key(mode, record_key, _js_text(feature.get("biologicalFeatureId")))
            drawn_hash, record_ordinal, source_index = _parse_rendered_id(feature.get("svgId"))
            if not key or not drawn_hash:
                continue
            if record_ordinal is None:
                record_ordinal = record_keys.index(record_key) + 1 if record_key in record_keys else 0
            drawn.append((key, drawn_hash, source_index, record_ordinal))
    return drawn


_ANCHORED_SELECTOR_VALUE = re.compile(r"\^(.*)\$", re.DOTALL)


def _hash_selector_parts(value: object) -> tuple[bool, str, int | None, int | None]:
    """Whether a ``hash`` value is written ``^<hash>$``, and the hash, record
    position, and source index of its rendered ID (release 0.13.0 wrote the
    rendered ID, record and instance suffixes included)."""

    text = _js_text(value)
    anchored = _ANCHORED_SELECTOR_VALUE.fullmatch(text)
    return (anchored is not None, *_parse_rendered_id(anchored.group(1) if anchored else text))


def source_hash_selector_value(
    value: object, drawn: Sequence[DrawnFeature]
) -> tuple[str | None, int]:
    """Read a ``hash`` value of a Session 44 or older in the source frame.

    Such a Session matched ``hash=`` against the hash of the drawn feature, so
    on a cropped or reverse-complemented record its value is not the source
    hash ``hash=`` names now (OV-401, release D-39). The value, written as
    ``<hash>`` or ``^<hash>$`` and maybe with the rendered ID's record and
    instance suffixes, names the features of ``drawn`` drawn with that hash,
    ignoring case as the matchers do, in the record and with the source index
    its suffixes give. Returns the value naming their one source hash, in the
    same form without the suffixes, and the number of their source hashes.
    The value is ``None`` unless they have one source hash, and when that is
    the value's own hash (a record drawn untransformed) and the value has no
    Linear record suffix ``_record_<n>``, which no matcher reads (OV-416): such
    a value means what it meant and stays as saved. The
    Session draft (:func:`migrate_session_hash_rules`) and the CLI replay of a
    request (``gbdraw.api.session_compat``) read with it.
    """

    anchored, stable_id, record_ordinal, source_index = _hash_selector_parts(value)
    wanted = stable_id.lower()
    sources = {
        source_hash
        for source_hash, drawn_hash, feature_source_index, feature_ordinal in drawn
        if wanted
        and drawn_hash.lower() == wanted
        and (record_ordinal is None or feature_ordinal == record_ordinal)
        and (source_index is None or feature_source_index == source_index)
    }
    if len(sources) != 1:
        return None, len(sources)
    source = sources.pop()
    if source.lower() == wanted and not _LINEAR_RECORD_SUFFIX.search(_js_text(value)):
        return None, 1
    return (f"^{source}$" if anchored else source), 1


def unmapped_hash_selector_warning(count: int, version: object) -> str:
    """The warning for ``hash`` values of an older Session that could not be renamed."""

    return (
        f"{count} hash= value(s) from Session version {version} could not be renamed "
        "to the hash of a feature in its source record: the saved diagram drew a "
        "cropped or reverse-complemented record, and the value names features of "
        "several source hashes there, or the sources were not read again. hash= now "
        "names a feature by its hash in the source record, so each may now match "
        "another feature or none."
    )


def _legacy_linear_request_records(files: object) -> list[dict[str, Any]]:
    """The request records of the Linear cards of a Session before 31.

    Such a Session (release 0.13.0) has no request: each card gives its record
    key, crop, and orientation, as the hash readers read them. For the source
    read of
    :func:`gbdraw.session_migration.read_request_less_source_features`, which
    the Web does not run, a card also gives its GenBank ``source`` (named by
    its slot path) and its record ``selector``.
    """

    linear_seqs = files.get("linearSeqs") if isinstance(files, Mapping) else None
    records: list[dict[str, Any]] = []
    for index, seq in enumerate(_mapping_list(linear_seqs)):
        start = _nonnegative_integer(seq.get("region_start"))
        end = _nonnegative_integer(seq.get("region_end"))
        cropped = start is not None or end is not None
        reverse = bool(seq.get("region_reverse"))
        record_id = _js_text(seq.get("region_record_id")).strip()
        records.append(
            {
                "recordKey": _js_text(seq.get("uid")),
                "cardinality": "exactly_one" if cropped or record_id else "all",
                "region": (
                    {"start": start, "end": end, "reverseComplement": reverse} if cropped else None
                ),
                "presentation": {"reverseComplement": not cropped and reverse},
                "source": (
                    {"kind": "genbank", "resourceId": f"files.linearSeqs[{index}].gb"}
                    if isinstance(seq.get("gb"), Mapping)
                    else None
                ),
                "selector": {"kind": "recordId", "value": record_id} if record_id else None,
            }
        )
    return records


def _hash_frame_changed(record: Mapping[str, Any]) -> bool:
    """Whether a request record is drawn cropped or reverse-complemented, so
    the drawn hashes of its features differ from their source hashes (a
    rotation or a region that only selects a record changes no hash).
    """

    from .session_request_codec import stored_record_windows

    presentation = record.get("presentation")
    return any(
        _nonnegative_integer(window["start"]) is not None
        or _nonnegative_integer(window["end"]) is not None
        or _js_truthy(window["reverseComplement"])
        for window in stored_record_windows(record)
    ) or (isinstance(presentation, Mapping) and _js_truthy(presentation.get("reverseComplement")))


def has_hash_color_rules(rules: object) -> bool:
    """Whether specific color rules (``qual`` and ``val``) hold a ``hash`` rule.
    """

    return isinstance(rules, list) and any(
        isinstance(rule, Mapping) and _js_text(rule.get("qual")).lower() == "hash" for rule in rules
    )


def _drawn_hashes_unknown(records: object, features: object) -> bool:
    """Whether ``features`` cannot name what a ``hash`` value of a request
    record in ``records`` drew: a record is drawn cropped or
    reverse-complemented and no feature carries its drawn hash (they are not
    the sources read again)."""

    return any(_hash_frame_changed(record) for record in _mapping_list(records)) and not any(
        isinstance(feature.get("drawn_selector") or feature.get("drawnSelector"), Mapping)
        for feature in _mapping_list(features)
    )


def request_less_hash_rules_need_drawn_hashes(session: Mapping[str, Any]) -> bool:
    """Whether the ``hash`` color rules of a Session without a request and
    without a saved catalog need its sources read again: one of its Linear
    cards is drawn cropped or reverse-complemented and its saved feature
    metadata holds no drawn hashes, so :func:`migrate_session_hash_rules`
    would count a value it cannot name as unmapped."""

    editor_state = session.get("editorState")
    config = session.get("config")
    features = session.get("features")
    return (
        session.get("renderRequest") is None
        and not (isinstance(editor_state, Mapping) and isinstance(editor_state.get("featureCatalog"), Mapping))
        and isinstance(config, Mapping)
        and has_hash_color_rules(config.get("rules"))
        and _drawn_hashes_unknown(
            _legacy_linear_request_records(session.get("files")),
            _legacy_draft_features({}, features if isinstance(features, Mapping) else {}),
        )
    )


@dataclass(frozen=True)
class HashRuleMigration:
    """The ``hash`` color rules of an older Session and how many stay unrenamed."""

    rules: Any
    unmapped_count: int


def migrate_session_hash_rules(
    rules: object,
    *,
    mode: object,
    catalog: object,
    legacy: object = None,
    records: object = None,
) -> HashRuleMigration:
    """Name the features of the ``hash`` color rules of a Session 44 or older by source hash.

    ``rules`` are the Session's specific color rules (``config.rules``,
    ``qual`` and ``val``), whose ``hash`` values release 0.13.0 and main wrote
    with the drawn feature's hash (its rendered ID in 0.13.0). Each such value
    that names features drawn with that hash (:func:`source_hash_selector_value`,
    through the saved ``catalog`` or else ``legacy``, as
    :func:`migrate_session_feature_edits` reads them) gets their source hash,
    so the rule matches the features it matched (S6 of the one feature-hash
    builder); a value whose features have its own hash as source hash (an
    untransformed record) is kept. A value naming features of several source
    hashes is kept and counted as unmapped; so is a value naming no indexed feature when a
    request record in ``records`` is drawn cropped or reverse-complemented but
    ``legacy`` holds no drawn hashes (its features are not the sources read
    again). Every other value is kept as saved. A list without a change is
    returned as saved.
    """

    if not has_hash_color_rules(rules):
        return HashRuleMigration(rules, 0)
    assert isinstance(rules, list)
    if _js_truthy(catalog):
        drawn = _drawn_features_of_index(_catalog_drawn_features(catalog, mode))
        drawn_hashes_unknown = False
    else:
        drawn = _drawn_features_of_index(_legacy_feature_index(legacy, mode))
        drawn_hashes_unknown = _drawn_hashes_unknown(
            records, legacy.get("features") if isinstance(legacy, Mapping) else None
        )
    unmapped_count = 0
    changed = False
    migrated: list[Any] = []
    for rule in rules:
        value = rule.get("val") if isinstance(rule, Mapping) else None
        if not isinstance(rule, Mapping) or _js_text(rule.get("qual")).lower() != "hash" or not _js_text(value):
            migrated.append(rule)
            continue
        resolved, source_count = source_hash_selector_value(value, drawn)
        if resolved is None:
            unmapped_count += source_count > 1 or (source_count == 0 and drawn_hashes_unknown)
            migrated.append(rule)
        else:
            changed = True
            migrated.append({**rule, "val": resolved})
    return HashRuleMigration(migrated if changed else rules, unmapped_count)


def migrate_session_feature_edits(
    features: object, *, mode: object, catalog: object, legacy: object = None
) -> FeatureEditMigration:
    """Move the rendered-ID edit maps of a Session 44 or older to draft rows.

    Each edit becomes a ``features.featureOverrides`` row keyed by
    ``[mode, recordKey, biologicalFeatureId]`` through the Session's saved
    feature catalog (schema 3, 4, or 5), or, for a Session without one, through
    ``legacy`` (its request records and source features; see
    :func:`_legacy_feature_index`). Rule 1: a rendered ID of the catalog
    names every identity drawn with it. Rule 2: otherwise the hash, record
    position, and source index of its suffixes must name exactly one indexed
    feature: the source hash of a catalog feature, the drawn hash of a feature
    of a Session without a catalog. Any other edit is dropped and counted (a
    label source text is not an edit of its own). A Feature visibility edit
    that now names fewer features than its hash did is counted as narrowed.
    When a label map is migrated the saved label table (``labelOverrideRows``)
    is cleared, as it was built from those maps.

    ``tests/fixtures/feature-edit-migration-vectors.json`` pins it. Without
    a catalog or ``legacy`` every edit is dropped.
    """

    source = features if isinstance(features, Mapping) else {}
    rows: dict[str, dict[str, Any]] = {}
    dropped_count = 0
    narrowed_visibility_count = 0

    def non_empty_map(field: str) -> bool:
        value = source.get(field)
        return isinstance(value, Mapping) and len(value) > 0

    migrated_label_edits = non_empty_map("labelVisibilityOverrides") or non_empty_map(
        "labelTextFeatureOverrides"
    )
    if any(non_empty_map(field) for field in RETIRED_RENDERED_ID_FEATURE_FIELDS):
        rendered_by_id, biological = (
            _catalog_feature_index(catalog, mode)
            if _js_truthy(catalog)
            else ({}, _legacy_feature_index(legacy, mode))
        )
        by_hash: dict[str, dict[str, None]] | None = None

        def resolve(old_key: str) -> list[str]:
            drawn = rendered_by_id.get(_rendered_id_without_part(old_key))
            if drawn:
                return list(drawn)
            stable_id, record_ordinal, source_index = _parse_rendered_id(old_key)
            if not stable_id:
                return []
            candidates = [
                key
                for key, feature_stable_id, feature_source_index, feature_ordinal in biological
                if feature_stable_id == stable_id
                and (record_ordinal is None or feature_ordinal == record_ordinal)
                and (source_index is None or feature_source_index == source_index)
            ]
            return candidates if len(candidates) == 1 else []

        def identities_with_hash(stable_id: str) -> dict[str, None]:
            # Every identity the `hash` row of a Session before 46 reached.
            nonlocal by_hash
            if by_hash is None:
                by_hash = {}
                for svg_id, keys in rendered_by_id.items():
                    by_hash.setdefault(_parse_rendered_id(svg_id)[0], {}).update(keys)
                for key, feature_stable_id, _, _ in biological:
                    by_hash.setdefault(feature_stable_id, {})[key] = None
            return by_hash.get(stable_id, {})

        def row_for(key: str) -> dict[str, Any]:
            if key not in rows:
                scope, record_key, feature_id = json.loads(key)
                rows[key] = {
                    "scope": scope,
                    "recordKey": record_key,
                    "biologicalFeatureId": feature_id,
                    **dict.fromkeys(_FEATURE_EDIT_DRAFT_FIELDS),
                }
            return rows[key]

        def assign_feature_visibility(row: dict[str, Any], value: object) -> bool:
            visibility = _FEATURE_VISIBILITY_EDIT_VALUES.get(_js_text(value).lower())
            if visibility is None:
                return False
            if row["featureVisibility"] is None:
                row["featureVisibility"] = visibility
            return True

        def assign_label_visibility(row: dict[str, Any], value: object) -> bool:
            visibility = _js_text(value).lower()
            if visibility not in ("on", "off"):
                return False
            if row["labelVisibility"] is None:
                row["labelVisibility"] = visibility
            return True

        def assign_label_text(row: dict[str, Any], value: object) -> bool:
            label_text = re.sub(r"[\t\r\n\0]+", " ", _js_string(value))
            if label_text.strip(JS_WHITESPACE):
                if row["labelText"] is None:
                    row["labelText"] = label_text
            elif row["labelVisibility"] != "on":
                # A blank text hid the label (its table row drew an empty label).
                row["labelVisibility"] = "off"
            return True

        def assign_label_source_text(row: dict[str, Any], value: object) -> bool:
            source_text = _js_string(value)
            if not source_text or "\0" in source_text:
                return False
            if row["labelSourceText"] is None:
                row["labelSourceText"] = source_text
            return True

        for field, assign in (
            ("featureVisibilityOverrides", assign_feature_visibility),
            ("labelVisibilityOverrides", assign_label_visibility),
            ("labelTextFeatureOverrides", assign_label_text),
            ("labelTextFeatureOverrideSources", assign_label_source_text),
        ):
            edits = source.get(field)
            for old_key, value in (edits.items() if isinstance(edits, Mapping) else ()):
                keys = resolve(old_key)
                if not keys or not all(assign(row_for(key), value) for key in keys):
                    if field != "labelTextFeatureOverrideSources":
                        dropped_count += 1
                elif field == "featureVisibilityOverrides" and any(
                    key not in keys for key in identities_with_hash(_parse_rendered_id(old_key)[0])
                ):
                    narrowed_visibility_count += 1
        # A source text alone is kept only for a feature a bulk label edit can reach.
        rows = {
            key: row
            for key, row in rows.items()
            if any(row[field] is not None for field in _FEATURE_EDIT_DRAFT_FIELDS)
        }

    migrated = {
        key: value for key, value in source.items() if key not in RETIRED_RENDERED_ID_FEATURE_FIELDS
    }
    migrated["featureOverrides"] = rows
    if migrated_label_edits:
        migrated["labelOverrideRows"] = []
    return FeatureEditMigration(migrated, dropped_count, narrowed_visibility_count)


# A record selector's position is read as a JavaScript array index: the
# canonical decimal text of the value.
_JS_ARRAY_INDEX = re.compile(r"0|[1-9][0-9]*")
_EXPANDED_RECORD_ORDINAL = re.compile(r"[1-9][0-9]*")
_SOURCE_INDEX_SUFFIX = re.compile(r"~[0-9]+\Z")


def _js_truthy(value: object) -> bool:
    if value is None or isinstance(value, bool):
        return bool(value)
    if isinstance(value, (int, float)):
        return value != 0 and value == value
    if isinstance(value, str):
        return value != ""
    # Every JavaScript object and array is true, an empty one too.
    return True


def _drawn_transformed(record: Mapping[str, Any]) -> bool:
    """Whether a request record is drawn cropped, reverse-complemented, or rotated.
    """

    from .session_request_codec import stored_record_windows

    presentation = record.get("presentation")
    display = record.get("display")
    return (
        # A schema <= 9 region counts by JavaScript truthiness, as the Web reader reads it.
        _js_truthy(record.get("region"))
        or bool(stored_record_windows(record))
        or (isinstance(presentation, Mapping) and _js_truthy(presentation.get("reverseComplement")))
        or (isinstance(display, Mapping) and _safe_integer(display.get("startCoordinate")) is not None)
    )


def _record_key_belongs_to_record(record_key: str, record: Mapping[str, Any]) -> bool:
    """Whether a record key names a request record (an ALL record owns ``<key>:<n>``).

    The twin of ``recordKeyBelongsToRequest`` in the Web ``feature-placement.js``
    for a decoded request, whose record keys are strings.
    """

    request_key = record.get("recordKey")
    if not isinstance(request_key, str):
        return False
    return record_key == request_key or (
        record.get("cardinality") == "all"
        and record_key.startswith(f"{request_key}:")
        and _EXPANDED_RECORD_ORDINAL.fullmatch(record_key[len(request_key) + 1 :]) is not None
    )


@dataclass(frozen=True)
class AnnotationTargetMigration:
    """The annotation sets of an older Session and how many targets moved."""

    annotation_sets: Any
    migrated_count: int


def migrate_session_annotation_targets(
    annotation_sets: object, *, mode: object, catalog: object, records: object
) -> AnnotationTargetMigration:
    """Move the certain ``hash=`` annotation targets of a Session 44 or older.

    A Session before 46 named a selected feature in an annotation by
    ``hash=<hash>`` (a featureSpan target with one hash selector), which the
    renderer matches in the drawn record. Such a target becomes a
    featureIdentity target in ``mode`` only when the figure cannot change: the
    record it binds (the saved catalog's records in order, as the renderer
    binds them) is drawn without a crop, reverse complement, or rotation by its
    request record in ``records``, and the hash names exactly one feature of
    the saved ``catalog``, in that record. A moved target keeps the saved
    ``envelope`` and ``circularPath`` it has. Every other target stays as
    saved; when none moves, ``annotation_sets`` is returned as is.

    R-7; ``tests/fixtures/annotation-target-migration-vectors.json`` pins it.
    Without a catalog nothing moves, as in the Web app, which reads no sources
    again for these targets.
    """

    record_ids: dict[str, set[str]] = {}
    features_by_hash: dict[str, dict[tuple[str, str], None]] = {}
    items = catalog.get("items") if isinstance(catalog, Mapping) else None
    for item in _mapping_list(items):
        item_record_keys = item.get("recordKeys")
        for record_key in item_record_keys if isinstance(item_record_keys, list) else ():
            record_ids.setdefault(_js_text(record_key), set())
        for feature in _mapping_list(item.get("biologicalFeatures")):
            record_key = _js_text(feature.get("recordKey"))
            feature_id = _js_text(feature.get("biologicalFeatureId"))
            if not record_key or not feature_id:
                continue
            # A record listed only by a later item has no ID from this feature.
            if record_key in record_ids:
                record_id = feature.get("record_id")
                record_ids[record_key].add(
                    _js_text(feature.get("recordId") if record_id is None else record_id)
                )
            source_hash = _js_text(feature.get("stableFeatureId")) or _SOURCE_INDEX_SUFFIX.sub(
                "", feature_id, count=1
            )
            features_by_hash.setdefault(source_hash, {})[(record_key, feature_id)] = None
    catalog_record_keys = list(record_ids)
    request_records = (
        [record for record in records if isinstance(record, Mapping)] if isinstance(records, list) else []
    )

    def bound_record_key(selector: object) -> str:
        if selector is None:
            return catalog_record_keys[0] if len(catalog_record_keys) == 1 else ""
        if not isinstance(selector, Mapping):
            return ""
        if selector.get("kind") == "recordIndex":
            index = _js_string(selector.get("index"))
            position = int(index) if _JS_ARRAY_INDEX.fullmatch(index) else len(catalog_record_keys)
            return catalog_record_keys[position] if position < len(catalog_record_keys) else ""
        if selector.get("kind") != "recordId":
            return ""
        # A record without catalog features has no known ID, so the binding is not certain.
        if any(len(record_ids[record_key]) != 1 for record_key in catalog_record_keys):
            return ""
        record_id = _js_text(selector.get("value"))
        matches = [record_key for record_key in catalog_record_keys if record_id in record_ids[record_key]]
        return matches[0] if len(matches) == 1 else ""

    def identity_target(target: object) -> dict[str, Any] | None:
        if not isinstance(target, Mapping) or target.get("kind") != "featureSpan":
            return None
        selectors = target.get("selectors")
        selector = selectors[0] if isinstance(selectors, list) and len(selectors) == 1 else None
        if not isinstance(selector, Mapping) or selector.get("key") != "hash":
            return None
        record_key = bound_record_key(target.get("record"))
        matches = list(features_by_hash.get(_js_text(selector.get("value")), {}))
        if not record_key or len(matches) != 1 or matches[0][0] != record_key:
            return None
        request = next(
            (record for record in request_records if _record_key_belongs_to_record(record_key, record)),
            None,
        )
        if request is None or _drawn_transformed(request):
            return None
        migrated: dict[str, Any] = {
            "kind": "featureIdentity",
            "scope": mode,
            "recordKey": matches[0][0],
            "biologicalFeatureId": matches[0][1],
        }
        for field in ("envelope", "circularPath"):
            if field in target:
                migrated[field] = target[field]
        return migrated if _feature_identity_key_of(migrated) else None

    migrated_count = 0
    migrated_sets: list[Any] = []
    for annotation_set in annotation_sets if isinstance(annotation_sets, list) else []:
        annotations = annotation_set.get("annotations") if isinstance(annotation_set, Mapping) else None
        if not isinstance(annotations, list):
            migrated_sets.append(annotation_set)
            continue
        migrated_annotations: list[Any] = []
        for annotation in annotations:
            target = identity_target(annotation.get("target") if isinstance(annotation, Mapping) else None)
            if target is None:
                migrated_annotations.append(annotation)
                continue
            migrated_count += 1
            migrated_annotations.append({**annotation, "target": target})
        migrated_sets.append({**annotation_set, "annotations": migrated_annotations})
    return AnnotationTargetMigration(
        migrated_sets if migrated_count else annotation_sets, migrated_count
    )


def migrate_persisted_web_state_field_names(config: object) -> object:
    """Project released Web config into the current shape without mutation."""

    if not isinstance(config, Mapping):
        return config

    migrated = dict(config)
    adv = config.get("adv")
    if isinstance(adv, Mapping):
        migrated_adv = dict(adv)
        for current, legacy, label in (
            (
                "linear_accession_visibility",
                "linear_show_accession",
                "Linear Accession visibility",
            ),
            (
                "linear_length_visibility",
                "linear_show_length",
                "Linear Length / Coordinates visibility",
            ),
        ):
            if current in migrated_adv:
                value = str(migrated_adv[current]).strip().lower()
                if value not in {"auto", "show", "hide"}:
                    raise ValidationError(
                        f"{label} must be one of: auto, show, hide."
                    )
                migrated_adv[current] = value
            elif legacy in migrated_adv:
                value = migrated_adv[legacy]
                if not isinstance(value, bool):
                    raise ValidationError(f"{label} legacy value must be a boolean.")
                migrated_adv[current] = "show" if value else "hide"
            else:
                migrated_adv[current] = "show"
            migrated_adv.pop(legacy, None)
        if "depth_tick_interval" in migrated_adv:
            migrated_adv.setdefault(
                "depth_large_tick_interval",
                migrated_adv["depth_tick_interval"],
            )
            migrated_adv.pop("depth_tick_interval")
        depth_tracks = migrated_adv.get("depth_tracks")
        if isinstance(depth_tracks, list):
            migrated_tracks: list[Any] = []
            for track in depth_tracks:
                if not isinstance(track, Mapping) or "tick_interval" not in track:
                    migrated_tracks.append(track)
                    continue
                migrated_track = dict(track)
                migrated_track.setdefault(
                    "large_tick_interval",
                    migrated_track["tick_interval"],
                )
                migrated_track.pop("tick_interval")
                migrated_tracks.append(migrated_track)
            migrated_adv["depth_tracks"] = migrated_tracks
        migrated["adv"] = migrated_adv

    losat = config.get("losat")
    if isinstance(losat, Mapping):
        blastp = losat.get("blastp")
        if isinstance(blastp, Mapping) and "collinearMaxGeneGap" in blastp:
            migrated_blastp = dict(blastp)
            migrated_blastp.setdefault(
                "collinearMaxUnitGap",
                migrated_blastp["collinearMaxGeneGap"],
            )
            migrated_blastp.pop("collinearMaxGeneGap")
            migrated_losat = dict(losat)
            migrated_losat["blastp"] = migrated_blastp
            migrated["losat"] = migrated_losat
    if "featurePlacementOverrides" in config:
        migrated["featurePlacementOverrides"] = _migrate_session_feature_placements(
            config["featurePlacementOverrides"]
        )
    drafts = config.get("recordDisplayDrafts")
    if isinstance(drafts, list):
        migrated["recordDisplayDrafts"] = [
            (
                row
                if not isinstance(row, Mapping)
                or "reverseComplementOverride" in row
                or "anchorIntent" in row
                else {
                    **row,
                    "reverseComplementOverride": None,
                    "anchorIntent": None,
                }
            )
            for row in drafts
        ]
    return migrated


# --- Session 46: the split of a Session 27-44 draft into mode slices ---------

# A Session before the pairwise match style existed drew ribbons; the flat
# draft of such a Session holds that value for the active mode (the twin of
# ``withHistoricalPairwiseMatchStyleFallback`` in the Web ``services/config.js``).
_HISTORICAL_FLAT_PROFILE_VALUES = {"pairwise_match_style": "ribbon"}
# A registry value that a Session 44 or older saved elsewhere.
_FLAT_DRAFT_SOURCES = {("ui", "selectedFeatureRecordIdx"): ("features", "selectedFeatureRecordIdx")}
_ANNOTATION_RECORD_BINDING_KEY = "_gbdraw_web_target_record_key"
_JSON_DECODER = json.JSONDecoder()
_ABSENT = object()


def _diagram_mode(value: object) -> DiagramMode | None:
    return cast("DiagramMode", value) if value in DIAGRAM_MODES else None


def _depth_slots(value: object) -> list[Any]:
    # depthFileSlotsFromValue: a list is the series slots; a value is one slot.
    if isinstance(value, list):
        return list(value)
    return [value] if _js_truthy(value) else []


def session_depth_source_widths(bindings: object) -> dict[DiagramMode, int]:
    """Each mode's Depth series count in the Web file bindings, 0 when none is bound.

    Circular reads ``c_depth`` (one row of series slots per record, or one
    row); Linear reads each ``linearSeqs[].depth``. The width is the widest row
    when any slot holds a file, as ``reconcileDepthTrackStateAfterSessionFiles``
    counts it.
    """

    source = bindings if isinstance(bindings, Mapping) else {}
    circular = source.get("c_depth")
    circular_rows = (
        [_depth_slots(row) for row in circular]
        if isinstance(circular, list) and all(isinstance(row, list) for row in circular)
        else [_depth_slots(circular)]
    )
    sequences = source.get("linearSeqs")
    linear_rows = [
        _depth_slots(sequence.get("depth"))
        for sequence in (sequences if isinstance(sequences, list) else [])
        if isinstance(sequence, Mapping)
    ]

    def width(rows: list[list[Any]]) -> int:
        if not any(_js_truthy(slot) for row in rows for slot in row):
            return 0
        return max(len(row) for row in rows)

    return {"circular": width(circular_rows), "linear": width(linear_rows)}


def _mode_profile_values(mode_profiles: object, mode: DiagramMode) -> Mapping[str, Any]:
    profiles = mode_profiles.get("profiles") if isinstance(mode_profiles, Mapping) else None
    profile = profiles.get(mode) if isinstance(profiles, Mapping) else None
    values = profile.get("values") if isinstance(profile, Mapping) else None
    return values if isinstance(values, Mapping) else {}


# The comparison colors every Web palette holds (``DEFAULT_COMPARISON_COLORS``
# in the Web ``utils/color-utils.js``).
_DEFAULT_COMPARISON_COLORS = {
    "pairwise_match": "#d3d3d3",
    "pairwise_match_min": "#FFE7E7",
    "pairwise_match_max": "#FF7272",
    "collinear_block_plus_min": "#f0f1f5",
    "collinear_block_plus": "#8b9cc1",
    "collinear_block_minus_min": "#FFE7E7",
    "collinear_block_minus": "#E15759",
}
_INDEXED_COLLINEAR_BLOCK_COLOR = re.compile(r"collinear_block_[0-9]+\Z")


def _normalize_palette_colors(colors: Mapping[str, Any]) -> dict[str, Any]:
    """The twin of ``normalizePaletteColors`` in the Web ``utils/color-utils.js``."""

    normalized = {key: value for key, value in colors.items() if not _INDEXED_COLLINEAR_BLOCK_COLOR.match(key)}
    if _js_truthy(normalized.get("collinear_block_plus_max")) and not _js_truthy(
        normalized.get("collinear_block_plus")
    ):
        normalized["collinear_block_plus"] = normalized["collinear_block_plus_max"]
    for key, value in _DEFAULT_COMPARISON_COLORS.items():
        if not _js_truthy(normalized.get(key)):
            normalized[key] = value
    return normalized


def _palette_colors(name: object) -> dict[str, Any]:
    """A palette's normalized colors, or none (``paletteColorsFromDefinitions``).

    The Web reads the palettes from ``gallery/palettes/palettes.json``, which
    ``tools/generate_palette_explorer_assets.py`` writes from the same
    ``gbdraw/data/color_palettes.toml``.
    """

    palette = _js_text(name)
    colors = packaged_color_palettes().get(palette)
    if not colors:
        return {}
    return _normalize_palette_colors(dict(colors))


def _merges_override_colors(config: object) -> bool:
    colors = config.get("colors") if isinstance(config, Mapping) else None
    return (
        isinstance(config, Mapping)
        and _js_truthy(config.get("colorsAreOverrides"))
        and isinstance(colors, Mapping)
        and len(colors) > 0
    )


def mode_split_palette_colors(config: object) -> dict[str, Any] | None:
    """The palette colors a draft's override colors merge into, else ``None``.

    The split's ``palette_colors`` context: the draft palette's colors (an
    empty name reads as the ``default`` a fresh Load selects) when the draft
    keeps ``colorsAreOverrides`` with colors after the older migrations.
    """

    if not _merges_override_colors(config):
        return None
    assert isinstance(config, Mapping)
    return _palette_colors(_js_text(config.get("palette")) or "default")


def _with_resolved_override_colors(
    config: Mapping[str, Any], palette_colors: Mapping[str, Any] | None
) -> dict[str, Any]:
    """The draft ``config`` with ``colorsAreOverrides`` resolved and dropped.

    With the flag and colors, the stored colors override ``palette_colors``,
    as Web Load reads them (``services/config.js`` applyConfigData); otherwise
    the stored colors are complete. Named colors stay as saved: Web Load
    resolves them afterwards, as it does for complete colors.
    """

    resolved = {key: value for key, value in config.items() if key != "colorsAreOverrides"}
    if _merges_override_colors(config):
        # ``normalizeColorMap``: each value trimmed (``resolveColorToHex`` keeps
        # a name it cannot resolve without a browser).
        colors = config["colors"]
        overrides = {key: _js_text(value) if _js_truthy(value) else "" for key, value in colors.items()}
        resolved["colors"] = _normalize_palette_colors({**(palette_colors or {}), **overrides})
    return resolved


def _profile_active_mode(draft: Mapping[str, Any], mode_profiles: object) -> DiagramMode | None:
    """The mode whose values a flat draft holds for the mode-profile fields.

    ``ui.mode``, else ``renderRequest.mode``, else ``modeProfiles.activeMode``:
    the twin of the rule of ``withHistoricalPairwiseMatchStyleFallback`` in the
    Web ``services/config.js``.
    """

    ui = draft.get("ui")
    request = draft.get("renderRequest")
    return (
        _diagram_mode(ui.get("mode") if isinstance(ui, Mapping) else None)
        or _diagram_mode(request.get("mode") if isinstance(request, Mapping) else None)
        or _diagram_mode(mode_profiles.get("activeMode") if isinstance(mode_profiles, Mapping) else None)
    )


def _unscoped_rows(rows: object, mode: DiagramMode) -> object:
    """The ``scope``d draft rows of ``mode``, keyed by identity pair and without ``scope``."""

    if not isinstance(rows, Mapping):
        return rows
    unscoped: dict[str, Any] = {}
    for key, row in rows.items():
        if isinstance(row, Mapping) and "scope" in row:
            if row["scope"] != mode:
                continue
            fields = {field: value for field, value in row.items() if field != "scope"}
            record_key, feature_id = fields.get("recordKey"), fields.get("biologicalFeatureId")
            if isinstance(record_key, str) and isinstance(feature_id, str):
                key = _draft_pair_key(record_key, feature_id)
            unscoped[key] = fields
        else:
            unscoped[key] = row
    return unscoped


def _annotation_binding_mode(annotation: object) -> DiagramMode | None:
    """The mode whose record an annotation's target names, if it names one."""

    if not isinstance(annotation, Mapping):
        return None
    target = annotation.get("target")
    if isinstance(target, Mapping) and target.get("kind") == "featureIdentity":
        return _diagram_mode(target.get("scope"))
    metadata = annotation.get("metadata")
    binding = metadata.get(_ANNOTATION_RECORD_BINDING_KEY) if isinstance(metadata, Mapping) else None
    if not isinstance(binding, str):
        return None
    # A record key starts with its source key, a JSON array whose first item
    # is the mode (``annotationSourceKey``).
    try:
        source_key, _ = _JSON_DECODER.raw_decode(binding.strip(JS_WHITESPACE))
    except ValueError:
        return None
    return _diagram_mode(source_key[0]) if isinstance(source_key, list) and source_key else None


def _annotation_sets_of_mode(sets: list[Any], mode: DiagramMode) -> list[Any]:
    result: list[Any] = []
    for annotation_set in sets:
        annotations = annotation_set.get("annotations") if isinstance(annotation_set, Mapping) else None
        if not isinstance(annotations, list):
            result.append(_json_clone(annotation_set))
            continue
        kept = []
        for annotation in annotations:
            bound = _annotation_binding_mode(annotation)
            if bound is not None and bound != mode:
                continue
            annotation = _json_clone(annotation)
            target = annotation.get("target") if isinstance(annotation, dict) else None
            if isinstance(target, dict) and target.get("kind") == "featureIdentity":
                target.pop("scope", None)
            kept.append(annotation)
        result.append({**_json_clone(annotation_set), "annotations": kept})
    return result


def _split_setting(
    row: ModeScopedSetting,
    value: Any,
    *,
    committed: DiagramMode,
    widths: Mapping[DiagramMode, int],
) -> dict[DiagramMode, Any]:
    """The value each slice takes for one saved registry value."""

    if row.migrate == "own":
        return {cast("DiagramMode", row.modes): _json_clone(value)}
    if row.migrate == "result-mode":
        return {committed: _unscoped_rows(_json_clone(value), committed)}
    if row.migrate == "layout":
        slots = value if isinstance(value, Mapping) else {}
        return {mode: _json_clone(slots[mode]) for mode in DIAGRAM_MODES if mode in slots}
    split: dict[DiagramMode, Any] = {}
    for mode in DIAGRAM_MODES:
        if row.migrate == "show-if-source":
            # ``show_depth && hasSource``
            split[mode] = (widths[mode] > 0) if _js_truthy(value) else value
        elif row.migrate == "depth" and isinstance(value, list):
            split[mode] = _json_clone(value[: max(1, widths[mode])])
        elif row.migrate == "by-scope" and isinstance(value, list):
            split[mode] = [
                {field: item for field, item in _json_clone(draft).items() if field != "scope"}
                for draft in value
                if isinstance(draft, Mapping) and draft.get("scope") == mode
            ]
        elif row.migrate == "by-side":
            split[mode] = _unscoped_rows(_json_clone(value), mode)
        elif row.migrate == "by-leaf" and isinstance(value, Mapping):
            split[mode] = {
                path: _json_clone(leaf)
                for path, leaf in value.items()
                if mode in unmanaged_config_override_modes(str(path))
            }
        elif row.migrate == "by-binding" and isinstance(value, list):
            split[mode] = _annotation_sets_of_mode(value, mode)
        else:
            split[mode] = _json_clone(value)
    return split


_SHORT_HEX_COLOR = re.compile(r"#([0-9a-fA-F]{3})")
_LONG_HEX_COLOR = re.compile(r"#[0-9a-fA-F]{6}")


def _optional_hex_color(value: object) -> str | None:
    """``normalizeOptionalHexColor`` of the Web ``services/config.js``.

    A 3- or 6-digit hex code, or a color name through the shared named-color
    table (``gbdraw.io.colors``), becomes lowercase 6-digit hex; anything else
    is ``None`` (OV-160).
    """

    if value is None or value == "":
        return None
    text = _js_text(value)
    if text and not text.startswith("#"):
        text = named_color_hex(text) or text
    short = _SHORT_HEX_COLOR.fullmatch(text)
    if short:
        return "#" + "".join(char * 2 for char in short.group(1)).lower()
    return text.lower() if _LONG_HEX_COLOR.fullmatch(text) else None


def _stroke_color(value: object) -> str | None:
    """``readStrokeColor`` of the Web ``services/style-overrides.js``.

    A color the Web live drawing accepts, as ``readCommittedPaint`` reads it
    (the value without the spaces around it, in the domain of
    :func:`is_user_color`): ``none`` and ``transparent`` in lowercase, a hex
    code or color name as :func:`_optional_hex_color` reads it, any other
    color as written; ``none`` is the None choice of the stroke controls.
    Anything else is ``None``.
    """

    text = _js_text(value)
    if not is_user_color(text):
        return None
    paint = text.strip()
    keyword = paint.lower()
    if keyword in ("none", "transparent"):
        return keyword
    return _optional_hex_color(paint) or paint


def _stroke_width(value: object) -> int | float | None:
    """``normalizeStrokeWidth`` of the Web ``services/config.js``."""

    if value is None or value == "":
        return None
    number = _js_number(value)
    return _js_integral(number) if math.isfinite(number) and number >= 0 else None


def _stroke_override_map(source: object) -> dict[str, Any]:
    """``normalizeStrokeOverrideMap(source, { requireOverride: true })`` of the Web."""

    normalized: dict[str, Any] = {}
    if not isinstance(source, Mapping):
        return normalized
    for key in _js_key_order(source):
        value = source[key]
        name = _js_text(key)
        if not name or not isinstance(value, Mapping):
            continue
        override: dict[str, Any] = {}
        color = _stroke_color(value.get("strokeColor"))
        width = _stroke_width(value.get("strokeWidth"))
        if color is not None:
            override["strokeColor"] = color
        if width is not None:
            override["strokeWidth"] = width
        if not override:
            continue
        if "originalStrokeColor" in value:
            override["originalStrokeColor"] = _optional_hex_color(value["originalStrokeColor"])
        if "originalStrokeWidth" in value:
            override["originalStrokeWidth"] = _stroke_width(value["originalStrokeWidth"])
        normalized[name] = override
    return normalized


def _legend_color_overrides(source: object) -> dict[str, str]:
    """``normalizeLegendColorOverrides`` of the Web ``services/config.js``."""

    normalized: dict[str, str] = {}
    if not isinstance(source, Mapping):
        return normalized
    for key in _js_key_order(source):
        value = source[key]
        caption = _js_text(key)
        color = _optional_hex_color(value)
        if caption and color:
            normalized[caption] = color
    return normalized


def _without_stroke_disclosure(entries: object) -> object:
    """Legend rows without ``showStroke``: the Stroke options disclosure that
    earlier Sessions saved is view state (OV-157), which Web Load drops
    (``normalizeSessionLegendEntries``); other values stay as they are."""

    if not isinstance(entries, list):
        return entries
    return [
        {key: value for key, value in entry.items() if key != "showStroke"}
        if isinstance(entry, Mapping) else entry
        for entry in entries
    ]


def _with_normalized_editor_colors(draft: Mapping[str, Any]) -> Mapping[str, Any]:
    """The draft with the Legend and feature stroke and color edits and the
    original SVG stroke as Web Load reads them (``normalizeEditorStateData``),
    and its Legend rows without the Stroke options disclosure; absent fields
    stay absent."""

    editor = draft.get("editorState")
    if not isinstance(editor, Mapping):
        return draft
    changed = dict(editor)
    legend = editor.get("legend")
    if isinstance(legend, Mapping):
        changed_legend = dict(legend)
        if "strokeOverrides" in legend:
            changed_legend["strokeOverrides"] = _stroke_override_map(legend["strokeOverrides"])
        if "colorOverrides" in legend:
            changed_legend["colorOverrides"] = _legend_color_overrides(legend["colorOverrides"])
        for rows in ("entries", "deletedEntries", "dormantEntries"):
            if rows in legend:
                changed_legend[rows] = _without_stroke_disclosure(legend[rows])
        changed["legend"] = changed_legend
    strokes = editor.get("featureStrokes")
    if isinstance(strokes, Mapping) and "overrides" in strokes:
        changed["featureStrokes"] = {**strokes, "overrides": _stroke_override_map(strokes["overrides"])}
    svg_stroke = editor.get("originalSvgStroke")
    if isinstance(svg_stroke, Mapping):
        changed_stroke = dict(svg_stroke)
        if "color" in svg_stroke:
            changed_stroke["color"] = _optional_hex_color(svg_stroke["color"])
        if "width" in svg_stroke:
            changed_stroke["width"] = _stroke_width(svg_stroke["width"])
        changed["originalSvgStroke"] = changed_stroke
    return {**draft, "editorState": changed}


# How a Session 46 Legend edit is read in Session 47 (``legend_edits_by_row_key``):
# ``moved`` to the key of the row whose caption it was stored under; kept under
# its key as ``unmatched`` (no row shows or holds the key) or as ``unshown``
# (the key of a renamed row that no row shows); or dropped as a ``collision``
# (a later edit reached the same row, ``rowKey``).
LegendEditRekeyOutcome = Literal["moved", "unmatched", "unshown", "collision"]
LegendEditStore = Literal["colorOverrides", "strokeOverrides"]


class _LegendEditRekeyRequired(TypedDict):
    store: LegendEditStore
    fromKey: str
    toKey: str | None
    outcome: LegendEditRekeyOutcome


class LegendEditRekey(_LegendEditRekeyRequired, total=False):
    """One Session 46 Legend edit that did not stay as it was; ``toKey`` is
    ``None`` when it was dropped (a ``collision`` that keeps no stroke field). ``rowKey``: the row a ``collision`` reached;
    ``slice``: the mode slice, or ``"draft"`` (``session_legend_edits_by_row_key``)."""

    rowKey: str
    slice: str


def _js_key_order(record: Mapping[Any, Any]) -> list[Any]:
    """The keys of a JSON object in the order JavaScript lists them: array
    indexes ascending, then the other keys in insertion order."""

    def is_index(key: object) -> bool:
        return isinstance(key, str) and _JS_ARRAY_INDEX.fullmatch(key) is not None and int(key) < 2**32 - 1

    indexes = sorted((key for key in record if is_index(key)), key=int)
    return indexes + [key for key in record if not is_index(key)]


def _session_46_legend_rows(legend: Mapping[str, Any]) -> tuple[dict[str, str], set[str]]:
    """The rows a Session 46 Legend's edits reach, by the caption each shows,
    and the keys of the renamed rows; the twin of ``session46LegendRows`` in
    the Web ``services/session-drawings-upgrade.js``.

    As Session 46 Load read the rows (an entry with a caption and a usable
    color, the first of each caption in its list) and as its compile found
    them (``draftLegendRows`` at 9839de8e): a listed row before a dormant one
    (the later dormant entry of a caption wins), and a deleted row as its
    Restore shows it. A dormant entry that is not renamed, or whose key a
    listed or deleted row holds, is no row.
    """

    def loaded(rows: str) -> list[tuple[str, str, bool]]:
        entries = legend.get(rows)
        captions: set[str] = set()
        found: list[tuple[str, str, bool]] = []
        for entry in entries if isinstance(entries, list) else ():
            if not isinstance(entry, Mapping):
                continue
            caption = _js_text(entry.get("caption") or "")
            if not caption or not is_user_color(_js_text(entry.get("color"))) or caption in captions:
                continue
            captions.add(caption)
            key = _js_text(entry.get("originalCaption") or entry.get("caption") or "")
            found.append((caption, key, entry.get("dormant") is True))
        return found

    entries = loaded("entries")
    listed = [row for row in entries if not row[2]]
    deleted = loaded("deletedEntries")
    listed_keys = {key for _caption, key, _dormant in listed}
    deleted_keys = {key for _caption, key, _dormant in deleted}
    dormant = [
        row for row in [*loaded("dormantEntries"), *(row for row in entries if row[2])]
        if row[0] != row[1] and row[1] not in listed_keys and row[1] not in deleted_keys
    ]
    row_of = {caption: key for caption, key, _dormant in [*dormant, *listed]}
    for caption, key, _dormant in deleted:
        row_of.setdefault(caption, key)
    renamed_keys = {key for caption, key, _dormant in [*listed, *dormant, *deleted] if caption != key}
    return row_of, renamed_keys


def legend_edits_by_row_key(legend: Mapping[str, Any]) -> tuple[dict[str, Any], list[LegendEditRekey]]:
    """A Session 46 Legend (a slice's ``editorState.legend``) read as Session 47,
    and what the reading did to each edit that did not stay as it was.

    Session 46 stored the Legend color and stroke edits (``colorOverrides``,
    ``strokeOverrides``) under the caption a row shows, Session 47 under the
    row key (``originalCaption``, else the caption). Each row key gets the
    value Session 46 applied to that row (the Web compile at 9839de8e,
    ``app/candidate-render.js``):

    - the stores are read as Load reads them
      (:func:`_legend_color_overrides`, :func:`_stroke_override_map`);
    - an edit reaches the row whose caption it is stored under
      (:func:`_session_46_legend_rows`; ``moved`` when the key differs), else
      the row of Python's key of that name: it stays under its key, as
      ``unshown`` when that is the key of a renamed row that no row shows,
      else as ``unmatched``;
    - the color edits apply in their order, then the strokes in the order of
      the color edits' keys and then their own; a later edit paints over an
      earlier one on the same row (``collision``, ``rowKey``), a stroke field
      by field (``strokeColor``, ``strokeWidth``).

    Each outcome is ``{store, fromKey, toKey, outcome}`` (``toKey`` is
    ``None`` when dropped). Other fields are kept as they are.

    The twin of ``legendEditsByRowKey`` in the Web
    ``services/session-drawings-upgrade.js``;
    ``tests/fixtures/sessions/legend-row-key-vectors.json`` pins both.
    """

    row_of, renamed_keys = _session_46_legend_rows(legend)
    colors = _legend_color_overrides(legend.get("colorOverrides"))
    strokes = _stroke_override_map(legend.get("strokeOverrides"))
    changed = dict(legend)
    outcomes: list[LegendEditRekey] = []

    def key_by_row(store: LegendEditStore, edits: Mapping[str, Any], order: list[str], strokes_paint: bool) -> None:
        if not isinstance(legend.get(store), Mapping):
            return
        last_of = {row_of.get(key) or key: key for key in order}

        def fields_of(key: str) -> list[str]:
            return list(edits[key]) if strokes_paint else ["color"]

        field_last_of = {(row_of.get(key) or key, field): key for key in order for field in fields_of(key)}
        keyed: dict[str, Any] = {}
        for key in order:
            row_key = row_of.get(key) or key
            keyed[row_key] = {**keyed.get(row_key, {}), **edits[key]} if strokes_paint else edits[key]
            if last_of[row_key] != key:
                kept = any(field_last_of[(row_key, field)] == key for field in fields_of(key))
                outcomes.append({"store": store, "fromKey": key, "toKey": row_key if kept else None,
                                 "outcome": "collision", "rowKey": row_key})
            elif row_key != key:
                outcomes.append({"store": store, "fromKey": key, "toKey": row_key, "outcome": "moved"})
            elif key not in row_of:
                outcomes.append({"store": store, "fromKey": key, "toKey": key,
                                 "outcome": "unshown" if key in renamed_keys else "unmatched"})
        changed[store] = keyed

    color_keys = _js_key_order(colors)
    key_by_row("colorOverrides", colors, color_keys, False)
    stroke_keys = _js_key_order(strokes)
    key_by_row("strokeOverrides", strokes,
               [key for key in color_keys if key in strokes] + [key for key in stroke_keys if key not in colors], True)
    return changed, outcomes


def session_legend_edits_by_row_key(
    session: Mapping[str, Any],
) -> tuple[dict[str, Any], list[LegendEditRekey]]:
    """The fields of a Session older than 47 with each Legend's edits keyed by
    row key (:func:`legend_edits_by_row_key`): every mode slice's, and the flat
    draft's of a Session before 46; and the outcomes, each naming its
    ``slice`` (the mode, or ``"draft"``)."""

    outcomes: list[LegendEditRekey] = []

    def read(holder: Mapping[str, Any], slice_name: str) -> Mapping[str, Any]:
        editor = holder.get("editorState")
        legend = editor.get("legend") if isinstance(editor, Mapping) else None
        if not isinstance(editor, Mapping) or not isinstance(legend, Mapping):
            return holder
        keyed, found = legend_edits_by_row_key(legend)
        for outcome in found:
            outcome["slice"] = slice_name
        outcomes.extend(found)
        return {**holder, "editorState": {**editor, "legend": keyed}}

    changed = dict(read(session, "draft"))
    modes = changed.get("modes")
    if isinstance(modes, Mapping):
        changed["modes"] = {
            mode: read(value, str(mode)) if isinstance(value, Mapping) else value
            for mode, value in modes.items()
        }
    return changed, outcomes


class _LegendRuleRowRekeyRequired(TypedDict):
    fromKey: str
    toKeys: list[str]
    name: str
    kept: bool


class LegendRuleRowRekey(_LegendRuleRowRekeyRequired, total=False):
    """One row key of a Session 46-50 Legend that a group of color rules drew
    (:func:`legend_rule_row_rekeys`): ``fromKey``, the ids of the rules that
    draw the row now (``toKeys``, in rule order), the rules' caption
    (``name``), and whether ``fromKey`` is also a renderer row of the same fill
    that the rules joined (``kept``); ``slice``: the mode slice
    (:func:`session_legend_edits_by_rule_row_id`)."""

    slice: str


DroppedRuleRowStore = Literal["colorOverrides", "strokeOverrides", "entries", "dormantEntries", "deletedEntries"]


class _DroppedRuleRowRecordRequired(TypedDict):
    store: DroppedRuleRowStore
    fromKey: str
    toKey: str
    name: str


class DroppedRuleRowRecord(_DroppedRuleRowRecordRequired, total=False):
    """A Legend edit or entry of a Session 46-50 that the move to the rule ids
    could not place (:func:`legend_edits_by_rule_row_id`): the ``store`` and
    key it was under (``fromKey``), the id it moved to (``toKey``), which
    already held a record of its own (stored there, or moved there first), and
    the name of that row (``name``: the caption of the record that holds it);
    ``at``: the path of its Legend in the Session
    (:func:`session_legend_edits_by_rule_row_id`). The Web's Load lists each;
    the twin of ``DroppedRuleRowRecord`` in
    gbdraw/web/js/services/session-drawings-upgrade.js."""

    at: str


class SavedLegend(TypedDict, total=False):
    """The Legend (``editorState.legend``) of a Session 46-50 mode slice or
    Result set as it was saved, read by the move of its rule rows to the rule
    ids (:func:`legend_edits_by_rule_row_id`): the lists of drawn rows
    (``entries``, ``dormantEntries``, ``deletedEntries``: records with
    ``caption``, ``originalCaption`` and ``color``), the stores keyed by row
    key (``colorOverrides``, ``strokeOverrides``, ``originalColors``) and the
    lists of row keys (``originalOrder``, ``addedCaptions``). Any of them may
    be absent, and no reader has checked them, so each value is ``object`` and
    the move narrows it; it keeps the Legend's other fields as they are."""

    entries: object
    dormantEntries: object
    deletedEntries: object
    colorOverrides: object
    strokeOverrides: object
    originalColors: object
    originalOrder: object
    addedCaptions: object


# The Legend lists of drawn rows, the lists of row keys, and the stores keyed by row key.
_LegendRowList = Literal["entries", "dormantEntries", "deletedEntries"]
_LEGEND_ROW_LISTS: tuple[_LegendRowList, ...] = ("entries", "dormantEntries", "deletedEntries")
_LEGEND_KEY_LISTS: tuple[Literal["originalOrder", "addedCaptions"], ...] = ("originalOrder", "addedCaptions")


class FileLegendRowLists(TypedDict, total=False):
    """The row lists of a Session 27-44's Legend (``editorState.legend``) that
    the mode split moves into a slice (``_SLICE_LEGEND_ROW_LISTS``), as the
    file holds them, which Web Load sends beside the document it read
    (``legendRowLists``): Load's read keeps no color of a row of Python's and
    gives an editor row its Legend color, while the rule-row move reads each
    shown row's fill as the file stored it, as the CLI's read of the file
    does. Only that move reads them (:func:`session_legend_edits_by_rule_row_id`);
    no reader has checked them, so each value is ``object``."""

    entries: object
    deletedEntries: object


# Where the rule-row move reads a Legend's row lists: each slice's own Legend
# (``"document"``: the CLI's read of a file, a Session 46-50), or the file's
# Legend that Web Load of a Session 27-44 sends (``FileLegendRowLists``).
LegendRowSource = Literal["document"] | FileLegendRowLists
# The row lists the mode split moves into a slice's Legend (``MODE_SCOPED_SETTINGS``).
_SLICE_LEGEND_ROW_LISTS: tuple[_LegendRowList, ...] = tuple(
    store for store in _LEGEND_ROW_LISTS
    if any(row.domain == "editorState.legend" and row.path == store for row in MODE_SCOPED_SETTINGS)
)
_LEGEND_KEYED_STORES: tuple[Literal["colorOverrides", "strokeOverrides", "originalColors"], ...] = (
    "colorOverrides", "strokeOverrides", "originalColors"
)


def _legend_record_key(entry: Mapping[str, object]) -> str:
    return _js_text(entry.get("originalCaption") or entry.get("caption") or "")


def _legend_rows_of(legend: SavedLegend, store: _LegendRowList) -> list[Mapping[str, object]]:
    rows = legend.get(store)
    return [row for row in rows if isinstance(row, Mapping)] if isinstance(rows, list) else []


class _SavedRuleRowLists(NamedTuple):
    """The row lists of a saved Legend that tell the key a color rule's row had
    at Save. ``shown``: the rows the drawing's last listing showed (``entries``
    without ``dormant``), each with its fill identity (the color of the first
    such record of its key in the Legend read; None when that record has
    none); ``deleted``: the ``deletedEntries``; ``dormant``: the dormant
    entries and ``dormantEntries``; ``order``: ``originalOrder``;
    ``original``: the ``originalColors`` fills by key. The callers of the
    two twins hand them the saved file's rows, not the rows Load's read
    keeps: the CLI's read, Web Load of a Session 46-50 and Gallery
    publication the document's own Legend, Web Load of a Session 27-44 the
    row lists it sends beside the document it read (``legendRowLists``) for
    the slice the mode split moved the file's rows to, and its own Legend for
    the other slice."""

    shown: dict[str, str | None]
    deleted: frozenset[str]
    dormant: frozenset[str]
    order: frozenset[str]
    original: dict[str, str]


def _saved_rule_row_lists(legend: SavedLegend) -> _SavedRuleRowLists:
    colors = legend.get("originalColors")
    original = {str(key): color_identity(color) for key, color in colors.items()} if isinstance(colors, Mapping) else {}
    entries = _legend_rows_of(legend, "entries")
    shown: dict[str, str | None] = {}
    for row in entries:
        if row.get("dormant") is not True:
            key = _legend_record_key(row)
            color = row.get("color")
            shown.setdefault(key, color_identity(color) if color is not None else None)
    dormant = [row for row in entries if row.get("dormant") is True] + _legend_rows_of(legend, "dormantEntries")
    order = legend.get("originalOrder")
    return _SavedRuleRowLists(
        shown=shown,
        deleted=frozenset(_legend_record_key(row) for row in _legend_rows_of(legend, "deletedEntries")),
        dormant=frozenset(_legend_record_key(row) for row in dormant),
        order=frozenset(key for key in order if isinstance(key, str)) if isinstance(order, list) else frozenset(),
        original=original,
    )


# The type colors of each mode slice, given its mode, its ``config`` and its mode's committed set (the Session's top
# level or ``otherModeResult``; None when no set is of its mode). The caller owns them: the Web's Load passes the
# colors it reads the saved Results in; a caller without drawn colors passes ``NO_SAVED_TYPE_COLORS``.
SliceTypeColors = Callable[[str, Mapping[str, object], Mapping[str, object] | None], SavedTypeColors]


def _no_saved_type_colors(
    _mode: str, _config: Mapping[str, object], _set: Mapping[str, object] | None
) -> SavedTypeColors:
    return tuple


# No type colors: no rule reads as a reset rule.
NO_SAVED_TYPE_COLORS: SliceTypeColors = _no_saved_type_colors


def _rule_row_groups(rules: object, type_colors: SavedTypeColors) -> dict[str, dict[str, list[str]]]:
    """The color rules of a slice (``config.rules``) by caption as read
    (``saved_rule_caption``) and fill identity, each with the keys of the rows
    its rules draw (``rule_row_id``; none for a rule of every feature type,
    which drew no row). A rule an older Reset fill color wrote
    (``is_saved_reset_rule``) took its part in v0.14.5's keys, but Load reads it
    as a rule of the type color value without a caption, which draws no rule
    row: its features are drawn in their type's row, so its member is its
    feature type's key (D-71)."""

    groups: dict[str, dict[str, list[str]]] = {}
    for rule in rules if isinstance(rules, list) else ():
        if not isinstance(rule, Mapping):
            continue
        color = _js_text(rule.get("color") or "")
        caption = saved_rule_caption(_js_string(rule.get("cap") or ""), color)
        if not _js_text(caption):
            continue
        feature_type = _js_text(rule.get("feat") or "")
        fill = color_identity(color)
        members = groups.setdefault(caption, {}).setdefault(fill, [])
        qualifier = _js_text(rule.get("qual") or "")
        if feature_type == "*":
            continue
        if is_saved_reset_rule(feature_type, qualifier, caption, color, type_colors):
            row_id = feature_type
        else:
            selector = (qualifier, _js_text(rule.get("val") or ""))
            row_id = str(rule_row_id((feature_type, caption, color, *selector), feature_type))
        if row_id not in members:
            members.append(row_id)
    return groups


def _rule_row_bracket_chain(
    reserved: set[str], caption: str, fill: str, present: Collection[str]
) -> tuple[str, str | None]:
    """The first ``caption [fill]`` key the allocation could give (``k1``: not a
    reserved key, else its ``(2)``, ``(3)`` ...), and the last key of its chain
    that ``present`` holds: a row named exactly ``k1`` pushed the rule on to
    the next key, so each next key counts while the one before it is present
    (None when ``k1`` is not)."""

    preferred = f"{caption} [{fill}]"
    taken = set(reserved)
    first = key = str(unique_legend_key(taken, preferred))
    found: str | None = None
    while key in present:
        found = key
        taken.add(key)
        key = str(unique_legend_key(taken, preferred))
    return first, found


def _rule_row_save_key(
    lists: _SavedRuleRowLists, reserved: set[str], caption: str, fill: str, one_fill: bool
) -> str:
    """The key the row of one caption and fill had at Save, read from the saved
    Legend's row lists and its inventory alone (the rows the last listing
    showed, deleted and left dormant, and ``originalOrder``;
    ``originalColors``, the first draw's record, gives no key), in this order
    (the first test that holds gives the key):

    1-2. ``k1`` (``_rule_row_bracket_chain``) is a shown or deleted row: the
         last key of its chain among the shown and deleted rows together (a
         shown renderer row ``k1`` beside a shown or deleted rule row
         ``k1 (2)`` reads ``(2)``);
    3. one fill, and the caption is a shown row in the rule's fill: the caption;
    4. one fill, and the caption is a deleted row: the caption;
    5-6. ``k1`` is a dormant row or in ``originalOrder``: ``k1``;
    7. several fills, or the caption is a shown row of another fill: ``k1``;
    8. else the caption, the key the allocation gives the row on its next draw
       (the caption is neither a shown nor a deleted row; it may be a dormant
       row or in ``originalOrder``)."""

    first, drawn = _rule_row_bracket_chain(reserved, caption, fill, lists.shown.keys() | lists.deleted)
    if drawn is not None:
        return drawn
    if one_fill and caption in lists.shown and lists.shown[caption] in (None, fill):
        return caption
    if one_fill and caption in lists.deleted:
        return caption
    if first in lists.dormant or first in lists.order:
        return first
    if not one_fill or caption in lists.shown:
        return first
    return caption


def legend_rule_row_rekeys(
    legend: SavedLegend, rules: object, type_colors: SavedTypeColors
) -> list[LegendRuleRowRekey]:
    """The row keys a Session 46-50 Legend gave the rows of its color rules,
    each with the ids of the rules that draw that row now (an older Reset fill
    rule's: its type's key, D-71).

    Up to Session 50 the row of a caption and fill took the caption as its key,
    or ``caption [fill]`` (``(2)``, ``(3)`` against the captions, the keys given
    to earlier rows and the renderer rows of that draw) when the caption had
    several fills or named a renderer row of another fill, as the release
    ``v0.14.5`` allocated them (``rule_legend_keys`` there), captions in code
    point order, then fills. The saving build writes the rows its last listing
    showed into the Legend's row lists (``entries``, ``deletedEntries``, the
    dormant rows); the first draw's records (``originalColors``) and the
    inventory (``originalOrder``) can be stale. So each row's Save-time key is
    read from the row lists and the inventory alone (``_rule_row_save_key``,
    the one ordered reading; ``originalColors`` gives no key); the captions and
    the keys already given are reserved, the ``originalColors`` keys are not.
    ``legend`` is a slice's Legend with its set's ``originalOrder`` and
    ``originalColors``. Rules of every feature type drew no row.
    ``type_colors`` are the drawing's type colors, which tell a rule an older
    Reset fill color wrote (``is_saved_reset_rule``). ``kept``: the key is the
    caption, listed in ``originalColors`` in the rule's fill (a renderer row
    the rule row joined, D-53).

    The twin of ``legendRuleRowRekeys`` in the Web
    ``services/session-drawings-upgrade.js``;
    ``tests/fixtures/sessions/legend-rule-row-id-vectors.json`` pins both.
    """

    lists = _saved_rule_row_lists(legend)
    groups = _rule_row_groups(rules, functools.cache(type_colors))
    allocated: set[str] = set()
    rekeys: list[LegendRuleRowRekey] = []
    for caption in sorted(groups):
        fills = groups[caption]
        for fill in sorted(fills):
            key = _rule_row_save_key(lists, {*groups, *allocated}, caption, fill, len(fills) == 1)
            if key != caption:
                allocated.add(key)
            members = fills[fill]
            kept = key == caption and lists.original.get(caption) == fill
            # A row only Reset fill rules drew is its type's row now, named as that row (no rename, D-71); where its
            # key also stays a renderer row (``kept``), that row is the one drawn and nothing moves.
            name = members[0] if len(members) == 1 and other_feature_row_name(members[0]) == caption else caption
            if members and not (kept and name != caption):
                rekeys.append({"fromKey": key, "toKeys": list(members), "name": name, "kept": kept})
    return rekeys


def _rule_row_targets(rekey: LegendRuleRowRekey) -> list[str]:
    return [rekey["fromKey"], *rekey["toKeys"]] if rekey["kept"] else list(rekey["toKeys"])


def legend_edits_by_rule_row_id(
    legend: SavedLegend,
    rekeys: Sequence[LegendRuleRowRekey],
    dropped: list[DroppedRuleRowRecord] | None = None,
) -> SavedLegend:
    """A Legend (a slice's, or its set's) with each row key of ``rekeys`` read
    as the ids of the rules that draw that row now (:func:`legend_rule_row_rekeys`).

    Every store writes the row's edits to each id, as an edit of a merged
    row reaches every member, so the edits stay on each row when a recolor
    splits it: a value keyed by the row (``colorOverrides``,
    ``strokeOverrides``, ``originalColors``) goes to every id; a listed,
    dormant or deleted row is a record per id, named by the rules' caption
    where it showed its key (the Legend tab lists only the rows the shown
    Result draws, so the copies are not listed twice); the key lists
    (``originalOrder``, ``addedCaptions``) list every id in its place. A row
    whose caption also had its fill (``kept``) keeps its key first (D-53):
    the migration cannot tell whether a renderer row joined it. A record or
    value already under an id wins: each edit or entry that could not be
    placed so is dropped and added to ``dropped``; other keys are left as
    they are.
    """

    by_key = {rekey["fromKey"]: rekey for rekey in rekeys}
    changed: SavedLegend = {**legend}

    def named(row: Mapping[str, object], rekey: LegendRuleRowRekey, target: str) -> dict[str, object]:
        caption = rekey["name"] if _js_text(row.get("caption") or "") == rekey["fromKey"] else row.get("caption")
        return {**row, "caption": caption, "originalCaption": target}

    for store in _LEGEND_KEYED_STORES:
        values = legend.get(store)
        listed_store: DroppedRuleRowStore | None = None
        if store != "originalColors":
            listed_store = store
        if isinstance(values, Mapping):
            keyed: dict[str, object] = {}
            holder: dict[str, str] = {}  # the caption of the record each key holds
            for key, value in values.items():
                rekey = by_key.get(key)
                for target in _rule_row_targets(rekey) if rekey else [key]:
                    if (target == key or target not in values) and target not in keyed:
                        keyed[target] = value
                        holder[target] = rekey["name"] if rekey else target
                    elif rekey and listed_store and dropped is not None:
                        dropped.append(DroppedRuleRowRecord(
                            store=listed_store, fromKey=key, toKey=target, name=holder.get(target, target)
                        ))
            changed[store] = keyed
    for row_store in _LEGEND_ROW_LISTS:
        rows = legend.get(row_store)
        if not isinstance(rows, list):
            continue
        held: dict[str, str] = {}  # the caption of each record held under a key
        for row in rows:
            if isinstance(row, Mapping):
                held.setdefault(_legend_record_key(row), _js_text(row.get("caption") or _legend_record_key(row)))
        listed: list[object] = []
        for row in rows:
            key = _legend_record_key(row) if isinstance(row, Mapping) else ""
            rekey = by_key.get(key)
            if not rekey:
                listed.append(row)
                continue
            for target in _rule_row_targets(rekey):
                if target == key or target not in held:
                    record = named(row, rekey, target)
                    listed.append(record)
                    # The record moved here first holds the id (D-47): a later one of another key is dropped.
                    held.setdefault(target, _js_text(record["caption"] or target))
                elif dropped is not None:
                    dropped.append(DroppedRuleRowRecord(store=row_store, fromKey=key, toKey=target, name=held[target]))
        changed[row_store] = listed
    for key_store in _LEGEND_KEY_LISTS:
        keys = legend.get(key_store)
        if not isinstance(keys, list):
            continue
        ordered: list[object] = []
        for key in keys:
            rekey = by_key.get(key) if isinstance(key, str) else None
            for target in _rule_row_targets(rekey) if rekey else [key]:
                if target not in ordered and (target == key or target not in keys):
                    ordered.append(target)
        changed[key_store] = ordered
    return changed


def _editor_legend(holder: object) -> SavedLegend | None:
    editor = holder.get("editorState") if isinstance(holder, Mapping) else None
    legend = editor.get("legend") if isinstance(editor, Mapping) else None
    # A saved object is a SavedLegend: every field of it is optional and an ``object``.
    return cast(SavedLegend, legend) if isinstance(legend, Mapping) else None


def _request_mode_of(holder: object) -> str | None:
    request = holder.get("renderRequest") if isinstance(holder, Mapping) else None
    mode = request.get("mode") if isinstance(request, Mapping) else None
    return mode if mode in {"circular", "linear"} else None


def _with_editor_legend(holder: Mapping[str, object], legend: SavedLegend) -> dict[str, object]:
    editor = holder["editorState"]
    assert isinstance(editor, Mapping)  # _editor_legend read the Legend from it
    return {**holder, "editorState": {**editor, "legend": legend}}


def _committed_set_names(session: Mapping[str, object]) -> dict[str, Literal["top", "otherModeResult"]]:
    """Where a Session 46-50 holds each mode's committed Result set, by mode,
    as :func:`gbdraw.session_drawings.read_session_drawings` finds them: a
    Session without a request holds one, at the top level, of its ``ui`` mode;
    else the top level holds the set of its request's mode and
    ``otherModeResult`` that of its own (the later one of a mode wins, as the
    Web's ``committedViews`` reads them)."""

    if session.get("renderRequest") is None:
        ui = session.get("ui")
        shown = ui.get("mode") if isinstance(ui, Mapping) else None
        return {shown: "top"} if shown in {"circular", "linear"} else {}
    top_mode = _request_mode_of(session)
    if top_mode is None:
        return {}
    names: dict[str, Literal["top", "otherModeResult"]] = {top_mode: "top"}
    other_mode = _request_mode_of(session.get("otherModeResult"))
    if other_mode is not None:
        names[other_mode] = "otherModeResult"
    return names


def session_legend_edits_by_rule_row_id(
    session: Mapping[str, object],
    type_colors_of: SliceTypeColors,
    dropped: list[DroppedRuleRowRecord] | None = None,
    *,
    legend_rows: LegendRowSource,
) -> tuple[dict[str, object], list[LegendRuleRowRekey]]:
    """The fields of a Session 46-50 with each Legend's rule rows keyed by the
    ids of their rules (:func:`legend_edits_by_rule_row_id`), and the rekeys,
    each naming its ``slice``.

    Each mode slice is read against its own rules (``config.rules``) and the
    ``originalOrder`` and ``originalColors`` of its mode's committed set
    (:func:`_committed_set_names`): the ``editorState.legend`` of the top
    level or of ``otherModeResult``; those set Legends move with their slice. ``type_colors_of`` gives each slice's type colors (``SliceTypeColors``).
    Each Legend record the move could not place is added to ``dropped``, with
    the path of its Legend (``at``). ``legend_rows`` names where the move
    reads the row lists (``LegendRowSource``): each slice's own, or the
    lists of the Session 27-44 file Web Load read, for the slice of the mode
    the mode split moved the file's rows and Legend edits to
    (:func:`session_mode`: the request's mode, else ``cliInvocation.mode``,
    else ``ui.mode``), the other slice keeping its own; the edits move in the
    Legends of ``session`` either way.
    The Web's ``sessionLegendEditsByRuleRowId`` is the twin.
    """

    changed = dict(session)
    modes = session.get("modes")
    if not isinstance(modes, Mapping):
        return changed, []
    other = session.get("otherModeResult")
    set_of = _committed_set_names(session)
    rows_mode = session_mode(session)
    outcomes: list[LegendRuleRowRekey] = []
    changed_modes = dict(modes)
    for mode, mode_slice in modes.items():
        config = mode_slice.get("config") if isinstance(mode_slice, Mapping) else None
        slice_legend = _editor_legend(mode_slice)
        set_name = set_of.get(mode)
        set_holder = session if set_name == "top" else other if set_name else None
        set_legend = _editor_legend(set_holder)
        read: SavedLegend = {**(slice_legend or {})}
        if legend_rows != "document" and mode == rows_mode:
            for row_list in _SLICE_LEGEND_ROW_LISTS:
                read.pop(row_list, None)
            read.update(legend_rows)
        for store in ("originalOrder", "originalColors"):
            if set_legend is not None and store in set_legend:
                read[store] = set_legend[store]
        slice_config = config if isinstance(config, Mapping) else {}
        set_fields = set_holder if isinstance(set_holder, Mapping) else None
        rekeys = legend_rule_row_rekeys(
            read, slice_config.get("rules"), type_colors_of(str(mode), slice_config, set_fields)
        )
        if not rekeys:
            continue
        outcomes.extend({**rekey, "slice": str(mode)} for rekey in rekeys)

        def move_at(legend: SavedLegend, at: str, rekeys: list[LegendRuleRowRekey] = rekeys) -> SavedLegend:
            lost: list[DroppedRuleRowRecord] = []
            moved = legend_edits_by_rule_row_id(legend, rekeys, lost)
            if dropped is not None:
                dropped.extend({**record, "at": f"{at}editorState.legend"} for record in lost)
            return moved

        if slice_legend is not None and isinstance(mode_slice, Mapping):
            changed_modes[mode] = _with_editor_legend(mode_slice, move_at(slice_legend, f"modes.{mode}."))
        if set_legend is not None and isinstance(set_holder, Mapping):
            moved_set = _with_editor_legend(set_holder, move_at(set_legend, "" if set_name == "top" else "otherModeResult."))
            if set_name == "top":
                changed["editorState"] = moved_set["editorState"]
            else:
                changed["otherModeResult"] = moved_set
    changed["modes"] = changed_modes
    return changed, outcomes


def split_draft_into_modes(
    draft: Mapping[str, Any],
    *,
    committed_mode: object,
    mode_profiles: object = None,
    depth_sources: Mapping[DiagramMode, int] | Mapping[str, object] | None = None,
    palette_colors: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Split the flat Web draft of a Session 27-44 into Session 46 mode slices.

    ``draft`` holds the Session's ``config``, ``features``, ``editorState``,
    and ``ui`` after the older normalizers (field names and placement rows,
    per-feature edits, annotation targets); other fields are kept as they are.
    The result has ``modes`` instead of the flat draft when the draft has a
    ``config`` (a Session written without one, by the CLI or the Python API,
    gets none, and its slice values are dropped): each registry row
    (MODE_SCOPED_SETTINGS) fills the slices by its ``migrate`` token, a value
    that a slice does not take is absent there (that mode's default), and a
    field that no row names is dropped. App-level settings move to the top
    level: ``config.losat``'s execution settings to ``ui.losatExecution``,
    ``config.adv.rich_feature_popup`` to ``ui.richFeaturePopup``, a boolean
    ``config.paletteInstantPreviewEnabled`` to ``ui`` (over a saved ``ui``
    value, as Load applies it last), and ``config.cliOptions`` to
    ``cliOptions``. ``config.colorsAreOverrides`` is resolved into ``colors``
    over ``palette_colors`` (``mode_split_palette_colors``) and dropped. The
    Legend and feature stroke and color edits are read as Web Load reads them
    (hex colors and color names through the shared table; for a stroke also
    the other colors the live drawing accepts, such as ``none``), and the
    Legend rows lose ``showStroke`` (OV-157).

    ``committed_mode`` is the saved Result's mode (``renderRequest.mode``, else
    ``cliInvocation.mode``, else ``ui.mode``: ``session_mode``). ``mode_profiles`` defaults to ``config.modeProfiles``, and
    ``depth_sources`` (each mode's Depth series count) to the counts in
    ``webFiles.bindings``, else in the legacy ``files``. The draft's own mode
    (``_profile_active_mode``) holds the flat values of the mode-profile fields.

    The Web Load and Gallery publication run this split; Python alone owns it.
    ``tests/fixtures/sessions/mode-split-vectors.json`` pins it.
    """

    committed = _diagram_mode(committed_mode)
    if committed is None:
        raise ValidationError(
            "Splitting a Session draft by mode requires the saved Result's mode.",
            diagnostic=_SESSION_FIELDS_INVALID,
        )
    draft = _with_normalized_editor_colors(draft)
    config_value = draft.get("config")
    if isinstance(config_value, Mapping) and "colorsAreOverrides" in config_value:
        config_value = _with_resolved_override_colors(config_value, palette_colors)
        draft = {**draft, "config": config_value}
    config: Mapping[str, Any] = config_value if isinstance(config_value, Mapping) else {}
    profiles = config.get("modeProfiles") if mode_profiles is None else mode_profiles
    active = _profile_active_mode(draft, profiles) or committed
    if depth_sources is None:
        web_files = draft.get("webFiles")
        bindings = web_files.get("bindings") if isinstance(web_files, Mapping) else draft.get("files")
        widths = session_depth_source_widths(bindings)
    else:
        widths = {mode: _safe_integer(depth_sources.get(mode)) or 0 for mode in DIAGRAM_MODES}
    adv_value = config.get("adv")
    adv: Mapping[str, Any] = adv_value if isinstance(adv_value, Mapping) else {}

    slices: dict[DiagramMode, dict[str, Any]] = {mode: {} for mode in DIAGRAM_MODES}
    for row in MODE_SCOPED_SETTINGS:
        source_domain, source_path = _FLAT_DRAFT_SOURCES.get((row.domain, row.path), (row.domain, row.path))
        container = _container_at(draft, source_domain)
        if not isinstance(container, Mapping):
            continue
        split: dict[DiagramMode, Any]
        if row.migrate == "profile":
            split = {}
            flat = container.get(source_path, _HISTORICAL_FLAT_PROFILE_VALUES.get(source_path, _ABSENT))
            if flat is not _ABSENT:
                split[active] = _json_clone(flat)
            other: DiagramMode = "linear" if active == "circular" else "circular"
            saved = _mode_profile_values(profiles, other)
            if source_path in saved:
                split[other] = _json_clone(saved[source_path])
        elif source_path in container:
            split = _split_setting(row, container[source_path], committed=committed, widths=widths)
        else:
            continue
        for mode, value in split.items():
            target = slices[mode]
            for part in row.domain.split("."):
                target = target.setdefault(part, {})
            target[row.path] = value

    result = {key: value for key, value in draft.items() if key not in FLAT_DRAFT_TOP_LEVEL_FIELDS}
    for domain, fields in _RETIRED_MODE_SCOPED_FIELDS.items():
        if not domain:
            continue
        head, _, rest = domain.partition(".")
        container = _container_at(result, domain)
        if not isinstance(container, Mapping) or not fields & set(container):
            continue
        kept = {key: value for key, value in container.items() if key not in fields}
        if rest:
            parent = dict(result[head])
            if kept:
                parent[rest] = kept
            else:
                parent.pop(rest, None)
            result[head] = parent
        else:
            result[head] = kept
    losat = config.get("losat")
    execution = {
        field: _json_clone(losat[field])
        for field in LOSAT_EXECUTION_FIELDS
        if isinstance(losat, Mapping) and field in losat
    }
    # App-level settings leave the draft: LOSAT execution, the rich feature
    # popup (a missing value reads true), and Instant Preview.
    app_ui: dict[str, Any] = {"losatExecution": execution} if execution else {}
    if "rich_feature_popup" in adv:
        app_ui["richFeaturePopup"] = _json_clone(adv["rich_feature_popup"])
    # Web Load applies ``ui``, then a boolean draft value, which wins.
    preview = config.get("paletteInstantPreviewEnabled")
    if isinstance(preview, bool):
        app_ui["paletteInstantPreviewEnabled"] = preview
    if app_ui:
        result["ui"] = {**(result.get("ui") or {}), **app_ui}
    # Session provenance, written only when the draft has it.
    if "cliOptions" in config:
        result["cliOptions"] = _json_clone(config["cliOptions"])
    if isinstance(config_value, Mapping):
        result["modes"] = {mode: slices[mode] for mode in DIAGRAM_MODES}
    return result


# --- Sessions 27-44: the Web Load value migrations of the draft config ------
#
# Twins of the config steps of ``migrateSessionDataToCurrent`` (Sessions before
# 40) and of the current-writer restore (40-44) in the Web ``services/config.js``.
# ``tools/generate_draft_value_migration_vectors.mjs`` runs the Web functions and
# writes the vectors these twins read.

_CURRENT_CIRCULAR_TRACK_SLOT_SCHEMA = 4
_LEGACY_CIRCULAR_TRACK_SLOT_SCHEMA = 3
_CURRENT_LINEAR_TRACK_SLOT_SCHEMA = 2
_LEGACY_LINEAR_TRACK_SLOT_SCHEMA = 1
# A Session up to this version saved Linear slots with schema-1 meaning,
# whatever schema version it stored (LEGACY_LINEAR_TRACK_SLOT_SESSION_VERSION).
_LEGACY_LINEAR_TRACK_SLOT_SESSION_VERSION = 32
# The Web writers of Sessions 27-33 saved slot and feature-shape forms that
# today's readers fill in (``withoutLegacyNullCircularSlotSpacing`` and
# ``migrateLegacyFeatureRenderingConfig``).
_LEGACY_SLOT_SHAPE_SESSION_VERSION = 33
_LINEAR_TRACK_RENDERERS = (
    "features", "dinucleotide_content", "dinucleotide_skew", "depth", "annotations", "spacer",
)
_LINEAR_TRACK_RENDERER_ALIASES = {
    "gc_content": "dinucleotide_content",
    "content": "dinucleotide_content",
    "gc_skew": "dinucleotide_skew",
    "skew": "dinucleotide_skew",
}


def _js_integer(value: object) -> bool:
    return (isinstance(value, int) and not isinstance(value, bool)) or (
        isinstance(value, float) and value.is_integer()
    )


def _current_option_value(value: object, fallback: str, supported: tuple[str, ...], label: str) -> str:
    """``requireCurrentValue`` in the Web ``services/current-option-values.js``."""

    normalized = ("" if value is None else _js_string(value)).strip(JS_WHITESPACE).lower() or fallback
    if normalized not in supported:
        raise ValidationError(
            f"{label} must be one of: {', '.join(supported)}.", diagnostic=_SESSION_FIELDS_INVALID
        )
    return normalized


def _migrated_linear_track_layout(value: object) -> str:
    normalized = ("" if value is None else _js_string(value)).strip(JS_WHITESPACE).lower() or "middle"
    normalized = {"spreadout": "above", "tuckin": "below"}.get(normalized, normalized)
    return _current_option_value(normalized, "middle", ("above", "middle", "below"), "Linear track layout")


def _migrated_linear_label_placement(value: object) -> str:
    normalized = ("" if value is None else _js_string(value)).strip(JS_WHITESPACE).lower() or "auto"
    return _current_option_value(
        "above_feature" if normalized == "on_feature" else normalized,
        "auto",
        ("auto", "above_feature"),
        "Linear label placement",
    )


def _migrated_circular_multi_record_size_mode(value: object) -> str:
    normalized = ("" if value is None else _js_string(value)).strip(JS_WHITESPACE).lower() or "auto"
    return _current_option_value(
        LEGACY_MULTI_RECORD_SIZE_MODE_RENAMES.get(normalized, normalized),
        "auto",
        ("auto", "linear", "equal"),
        "Circular multi-record size mode",
    )


def migrate_persisted_web_option_values(config: object) -> object:
    """Move a Session 27-39 draft's retired option values to today's.

    Linear track layout ``spreadout``/``tuckin`` becomes ``above``/``below``,
    label placement ``on_feature`` becomes ``above_feature``, and multi-record
    size ``sqrt`` becomes ``auto``; any other value must be a current one. The
    twin of the Web's strict readers (``migratePersisted*`` in
    ``current-option-values.js``); Web Load reads these values with its reader
    table, which reads an unknown one as the default with a row (E-OD02).
    """

    if not isinstance(config, Mapping):
        return config
    migrated = dict(config)
    form = config.get("form")
    if isinstance(form, Mapping) and "linear_track_layout" in form:
        migrated["form"] = {**form, "linear_track_layout": _migrated_linear_track_layout(form["linear_track_layout"])}
    adv = config.get("adv")
    if isinstance(adv, Mapping):
        adv = dict(adv)
        if "label_placement" in adv:
            adv["label_placement"] = _migrated_linear_label_placement(adv["label_placement"])
        if "multi_record_size_mode" in adv:
            adv["multi_record_size_mode"] = _migrated_circular_multi_record_size_mode(adv["multi_record_size_mode"])
        migrated["adv"] = adv
    return migrated


def _require_current_circular_track_slots(config: Mapping[str, Any]) -> None:
    """Refuse Circular slots that the Web would still have to migrate.

    The Web migrates schema-3 Circular slots (``migrateImportedCircularTrackSlots``),
    but no Session 27-44 written by ``main`` or a release has them, so Python
    has no twin of that step and refuses such a draft instead of writing it.
    """

    from .session import SessionFormatError

    adv = config.get("adv")
    if not isinstance(adv, Mapping) or "circular_track_slots" not in adv:
        return
    if not isinstance(adv["circular_track_slots"], list):
        raise ValidationError("Custom Track Slots must be an array.", diagnostic=_SESSION_FIELDS_INVALID)
    schema = adv.get("circular_track_slots_schema_version")
    if _js_integer(schema) and schema == _CURRENT_CIRCULAR_TRACK_SLOT_SCHEMA:
        return
    if _js_integer(schema) and schema == _LEGACY_CIRCULAR_TRACK_SLOT_SCHEMA:
        raise SessionFormatError(
            "Custom Track Slots of Circular slot schema 3 cannot be migrated by Python; "
            "open and save the Session in the Web app first.",
            diagnostic=_SESSION_FIELDS_INVALID,
        )
    raise ValidationError(
        "Custom Track Slots use an obsolete schema. Recreate the slots with schema version "
        f"{_CURRENT_CIRCULAR_TRACK_SLOT_SCHEMA}.",
        diagnostic=_SESSION_FIELDS_INVALID,
    )


def _without_legacy_null_circular_slot_spacing(config: Mapping[str, Any]) -> Mapping[str, Any]:
    """Drop the ``spacing: null`` that Session 27-33 writers saved in each Circular slot.

    Only while Custom Track Slots are off, where the null is lossless. The twin
    of ``withoutLegacyNullCircularSlotSpacing``.
    """

    adv = config.get("adv")
    if (
        not isinstance(adv, Mapping)
        or _js_truthy(adv.get("circular_track_slots_enabled"))
        or not (
            _js_integer(adv.get("circular_track_slots_schema_version"))
            and adv["circular_track_slots_schema_version"] == _CURRENT_CIRCULAR_TRACK_SLOT_SCHEMA
        )
        or not isinstance(adv.get("circular_track_slots"), list)
    ):
        return config
    return {
        **config,
        "adv": {
            **adv,
            "circular_track_slots": [
                {key: value for key, value in slot.items() if key != "spacing"}
                if isinstance(slot, Mapping) and "spacing" in slot and slot["spacing"] is None
                else slot
                for slot in adv["circular_track_slots"]
            ],
        },
    }


def _linear_track_renderer(value: object) -> str:
    text = (_js_string(value) if _js_truthy(value) else "features").strip(JS_WHITESPACE).lower()
    renderer = _LINEAR_TRACK_RENDERER_ALIASES.get(text) or text
    return renderer if renderer in _LINEAR_TRACK_RENDERERS else "features"


def migrate_imported_linear_track_slots(config: object, source_version: object) -> object:
    """Bring a draft's Linear slots to schema 2.

    A Session up to 32 saved them with schema-1 meaning whatever it stored;
    later ones state their schema. A schema-1 features slot loses its height and
    spacing, and every slot gets its own ``params`` object. The twin of
    ``migrateImportedLinearTrackSlots`` and ``migrateLinearTrackSlotsToCurrentSchema``;
    a stack it refuses, Web Load reads with ``readImportedTrackSlots`` (E-OD02).
    """

    adv = config.get("adv") if isinstance(config, Mapping) else None
    if not isinstance(config, Mapping) or not isinstance(adv, Mapping) or "linear_track_slots" not in adv:
        return config
    slots = adv["linear_track_slots"]
    if not isinstance(slots, list):
        raise ValidationError("Custom Track Slots must be an array.", diagnostic=_SESSION_FIELDS_INVALID)
    obsolete = ValidationError(
        "Custom Track Slots use an obsolete schema. Recreate the slots with schema version "
        f"{_CURRENT_LINEAR_TRACK_SLOT_SCHEMA}.",
        diagnostic=_SESSION_FIELDS_INVALID,
    )
    supported = (_LEGACY_LINEAR_TRACK_SLOT_SCHEMA, _CURRENT_LINEAR_TRACK_SLOT_SCHEMA)
    stored = adv.get("linear_track_slots_schema_version", _ABSENT)
    if stored is not _ABSENT and not (_js_integer(stored) and stored in supported):
        raise obsolete
    if _js_integer(source_version) and cast(int, source_version) <= _LEGACY_LINEAR_TRACK_SLOT_SESSION_VERSION:
        schema: object = _LEGACY_LINEAR_TRACK_SLOT_SCHEMA
    else:
        schema = stored
    if schema is _ABSENT or schema not in supported:
        raise obsolete

    def migrated(slot: object) -> object:
        if not isinstance(slot, Mapping):
            return slot
        params = slot.get("params")
        result = {**slot, "params": dict(params) if isinstance(params, Mapping) else {}}
        if schema == _LEGACY_LINEAR_TRACK_SLOT_SCHEMA and _linear_track_renderer(slot.get("renderer")) == "features":
            result.pop("height", None)
            result.pop("spacing", None)
        return result

    return {
        **config,
        "adv": {
            **adv,
            "linear_track_slots_schema_version": _CURRENT_LINEAR_TRACK_SLOT_SCHEMA,
            "linear_track_slots": [migrated(slot) for slot in slots],
        },
    }


def _with_legacy_repeat_region_shape(config: Mapping[str, Any]) -> Mapping[str, Any]:
    """Give a Session 27-33 draft's repeat regions the rectangle they were drawn as.

    The twin of ``migrateLegacyFeatureRenderingConfig`` for a legacy Session.
    """

    adv = config.get("adv")
    if not isinstance(adv, Mapping):
        return config
    features = adv.get("features")
    shapes = adv.get("feature_shapes")
    shapes = shapes if isinstance(shapes, Mapping) else {}
    missing = {
        feature_type: shape
        for feature_type, shape in LEGACY_FEATURE_SHAPES.items()
        if (not isinstance(features, list) or feature_type in features) and feature_type not in shapes
    }
    if not missing:
        return config
    return {**config, "adv": {**adv, "feature_shapes": {**shapes, **missing}}}


def migrate_session_draft_values(config: object, source_version: int) -> object:
    """The Web Load value migrations of a Session 27-44 draft config, in its order.

    Before 40 (``migrateSessionDataToCurrent``): the option values, the
    Circular slot check, the Session 27-33 slot spacing, the Linear slots, and
    the Session 27-33 repeat-region shape. From 40 (the current-writer
    restore): the Circular slot check and the Linear slots, and a stored
    ``colors`` drops ``colorsAreOverrides`` (``restoreCurrentWriterActiveConfig``),
    so such colors load as saved.
    """

    if not isinstance(config, Mapping):
        return config
    if source_version < CURRENT_AUTHORITY_SESSION_MIN_VERSION:
        migrated = migrate_persisted_web_option_values(config)
        assert isinstance(migrated, Mapping)
        config = migrated
    elif "colors" in config:
        config = {key: value for key, value in config.items() if key != "colorsAreOverrides"}
    _require_current_circular_track_slots(config)
    legacy_shapes = source_version <= _LEGACY_SLOT_SHAPE_SESSION_VERSION
    if legacy_shapes:
        config = _without_legacy_null_circular_slot_spacing(config)
    migrated = migrate_imported_linear_track_slots(config, source_version)
    assert isinstance(migrated, Mapping)
    return _with_legacy_repeat_region_shape(migrated) if legacy_shapes else dict(migrated)


_ANNOTATION_MARKS = ("line", "bracket", "band", "highlight")


def _js_number(value: object) -> float:
    """``Number(value)`` for JSON values (NaN for what JavaScript cannot read)."""

    if value is None:
        return 0.0
    if isinstance(value, bool):
        return 1.0 if value else 0.0
    if isinstance(value, (int, float)):
        return float(value)
    if isinstance(value, str):
        text = value.strip(JS_WHITESPACE)
        if not text:
            return 0.0
        try:
            return float(text) if not re.search(r"[^0-9eE.+-]", text) else math.nan
        except ValueError:
            return math.nan
    if isinstance(value, list) and len(value) <= 1:
        return _js_number(value[0]) if value else 0.0
    return math.nan


def _js_integral(value: float) -> int | float:
    return int(value) if value.is_integer() else value


def _clean_id(value: object, fallback: str) -> str:
    return (_js_string(value) if _js_truthy(value) else "").strip(JS_WHITESPACE) or fallback


def _draft_annotation_target(target: object) -> dict[str, Any]:
    source = _json_clone(target) if isinstance(target, Mapping) else {}
    envelope = "segments" if source.get("envelope") == "segments" else "outer_bounds"
    circular_path = source.get("circularPath") if source.get("circularPath") in ("forward", "reverse") else "shortest"
    if source.get("kind") == "featureIdentity":
        if not _feature_identity_key_of(source):
            raise ValidationError("Invalid selected-feature annotation target.", diagnostic=_SESSION_FIELDS_INVALID)
        return {
            "kind": "featureIdentity",
            "scope": source.get("scope"),
            "recordKey": source.get("recordKey"),
            "biologicalFeatureId": source.get("biologicalFeatureId"),
            "envelope": envelope,
            "circularPath": circular_path,
        }
    if source.get("kind") == "featureSpan":
        selectors = source.get("selectors")
        return {
            "kind": "featureSpan",
            "record": source.get("record"),
            "selectors": [
                {
                    "key": None
                    if not isinstance(selector, Mapping) or selector.get("key") in (None, "")
                    else _js_string(selector.get("key")),
                    "value": _js_string(selector.get("value"))
                    if isinstance(selector, Mapping) and _js_truthy(selector.get("value"))
                    else "",
                }
                for selector in selectors
            ]
            if isinstance(selectors, list)
            else [],
            "envelope": envelope,
            "circularPath": circular_path,
        }
    start = max(1.0, _js_number(source.get("start")) or 1.0)
    end = max(1.0, _js_number(source.get("end")) or 1.0)
    return {
        "kind": "coordinateSpan",
        "record": source.get("record"),
        "start": _js_integral(start),
        "end": _js_integral(end),
        "coordinateSpace": "local" if source.get("coordinateSpace") == "local" else "source",
        "wrapsOrigin": start > end,
        "outOfBounds": source.get("outOfBounds") if source.get("outOfBounds") in ("skip", "error") else "clip",
    }


def _draft_annotation_style(style: object) -> dict[str, Any]:
    from .session_request_codec import describe_draft_annotation_style

    return {**describe_draft_annotation_style(), **(_json_clone(style) if isinstance(style, Mapping) else {})}


def _draft_annotation_sets_of_request(sets: object, mode: DiagramMode) -> list[dict[str, Any]]:
    """The Web draft annotation sets of a request's sets, targets in ``mode``.

    The twin of ``draftAnnotationSetsOfRequest`` (``normalizeAnnotationSets``)
    in the Web ``services/annotation-state.js``.
    """

    used_set_ids: set[str] = set()
    result: list[dict[str, Any]] = []
    for set_index, raw_set in enumerate(sets if isinstance(sets, list) else []):
        source = raw_set if isinstance(raw_set, Mapping) else {}
        set_id = _clean_id(_clean_id(source.get("id"), "annotations"), f"annotations_{set_index + 1}")
        while set_id in used_set_ids:
            set_id = f"{set_id}_{set_index + 1}"
        used_set_ids.add(set_id)
        legend_label = source.get("legendLabel")
        used_item_ids: set[str] = set()
        annotations: list[dict[str, Any]] = []
        raw_items = source.get("annotations")
        for item_index, raw_item in enumerate(raw_items if isinstance(raw_items, list) else []):
            item = _json_clone(raw_item) if isinstance(raw_item, Mapping) else {}
            target = item.get("target")
            if isinstance(target, Mapping) and target.get("kind") == "featureIdentity":
                target = {"scope": mode, **target}
            item_id = _clean_id(item.get("id"), f"region_{item_index + 1}")
            while item_id in used_item_ids:
                item_id = f"{item_id}_{item_index + 1}"
            used_item_ids.add(item_id)
            lane = item.get("lane")
            metadata = item.get("metadata")
            annotations.append(
                {
                    "id": item_id,
                    "target": _draft_annotation_target(target),
                    "label": _js_string(item.get("label")) if _js_truthy(item.get("label")) else "",
                    "mark": item.get("mark") if item.get("mark") in _ANNOTATION_MARKS else "bracket",
                    "lane": None
                    if lane is None or lane == ""
                    else _js_integral(max(0.0, _js_number(lane) or 0.0)),
                    "style": None if item.get("style") is None else _draft_annotation_style(item.get("style")),
                    "legendLabel": None if item.get("legendLabel") is None else _js_string(item.get("legendLabel")),
                    "metadata": _json_clone(metadata) if isinstance(metadata, Mapping) else {},
                    **({"strand": item["strand"]} if item.get("strand") in {"+", "-"} else {}),
                }
            )
        result.append(
            {
                "id": set_id,
                "annotations": annotations,
                "defaultStyle": _draft_annotation_style(source.get("defaultStyle")),
                "legendLabel": None if legend_label is None else _js_string(legend_label),
                **({"keepHighlightOverlay": True} if source.get("keepHighlightOverlay") is True else {}),
            }
        )
    return result


# The ``config`` keys the CLI writer of Sessions 40 and 41 derived from its
# options (``_cli_web_config`` on main 8228ffab..4e8c9380; later ones wrote
# ``{"adv": {}}``). The Web writer of those Sessions always added
# ``annotationSets``, ``linearComparisonPlan`` and ``webEdits``, so its draft
# never holds only these keys. Mirrored by ``CLI_WRITER_CONFIG_DOMAINS`` in
# gbdraw/web/js/services/session-active-config-contract.js.
_CLI_WRITER_CONFIG_DOMAINS = frozenset(
    {
        "form", "adv", "losat", "cliOptions", "colors", "palette", "rules",
        "qualifierPriorityRules", "filterMode", "whitelist", "blacklistText",
        "losatProgram", "circularConservation",
    }
)


def _holds_cli_writer_config(session: Mapping[str, Any]) -> bool:
    """A Session 40 or 41 the CLI wrote: its ``config`` is no Web draft (OV-269)."""

    config = session.get("config")
    invocation = session.get("cliInvocation")
    return (
        session.get("version") in (40, 41)
        and isinstance(invocation, Mapping)
        and invocation.get("generatedBy") == "gbdraw"
        and isinstance(config, Mapping)
        and set(config) <= _CLI_WRITER_CONFIG_DOMAINS
    )


@dataclass(frozen=True)
class SessionDraftMigration:
    """A Session 27-44 Web draft after the migrations that Web Load runs.

    ``session`` still has the flat shape (``config``, ``features``); the split
    into mode slices (``split_draft_into_modes``) follows. A config-less
    Session 40-44 whose request names features by ``hash=`` gets the request's
    annotation sets as its draft (OV-135).
    """

    session: dict[str, Any]
    dropped_feature_edit_count: int = 0
    narrowed_visibility_count: int = 0
    migrated_annotation_count: int = 0
    unmapped_hash_selector_count: int = 0


def _legacy_draft_features(read_again: Mapping[str, Any], saved_features: Mapping[str, Any]) -> list[Any]:
    """The features that name a catalog-less Session's edits and ``hash``
    rules: the first non-empty of the sources read again and the saved
    feature metadata."""

    return next(
        (
            candidates
            for candidates in (
                read_again.get("extractedFeatures"),
                saved_features.get("biologicalFeatures"),
                saved_features.get("extractedFeatures"),
            )
            if isinstance(candidates, list) and candidates
        ),
        [],
    )


def migrate_session_flat_draft(
    session: Mapping[str, Any], *, source_features: Mapping[str, Any] | None = None
) -> SessionDraftMigration:
    """Run the Session 27-44 draft migrations in Web Load's order.

    A Session 40 or 41 the CLI wrote first drops its option-derived ``config``
    (``_holds_cli_writer_config``): it holds no Web draft. Then field names
    and placement rows (``migrate_persisted_web_state_field_names``), the
    draft's option values, slots and shapes (``migrate_session_draft_values``),
    then per-feature edits (``migrate_session_feature_edits``) through the
    saved catalog or, without one, through the request records and the first
    non-empty of ``source_features["extractedFeatures"]`` (the sources read
    again, see :func:`gbdraw.session_migration.read_legacy_source_features`
    and, for a Session before 31,
    :func:`gbdraw.session_migration.read_request_less_source_features`) and
    the saved feature metadata, then the ``hash`` color rules of a Session
    44 or older through the same catalog or sources
    (``migrate_session_hash_rules``), then the ``hash=`` annotation targets of
    a Session 40-44 (``migrate_session_annotation_targets``). A Session 40-44
    without a draft takes the annotation sets of its request first, as Web
    Load builds its draft from the request, and keeps them as its draft only
    when a target moved.
    """

    migrated: dict[str, Any] = dict(session)
    if _holds_cli_writer_config(session):
        del migrated["config"]
    version = session.get("version")
    version = version if isinstance(version, int) else 0
    request_value = session.get("renderRequest")
    request: Mapping[str, Any] = request_value if isinstance(request_value, Mapping) else {}
    editor_state = session.get("editorState")
    catalog = editor_state.get("featureCatalog") if isinstance(editor_state, Mapping) else None
    config = migrated.get("config")
    if isinstance(config, Mapping):
        config = migrate_session_draft_values(migrate_persisted_web_state_field_names(config), version)
        migrated["config"] = config
    features = session.get("features")
    dropped = narrowed = 0
    has_catalog = isinstance(catalog, Mapping)
    read_again = source_features if isinstance(source_features, Mapping) else {}
    saved_features = features if isinstance(features, Mapping) else {}
    legacy = None if has_catalog else {
        "records": _promoted_request_records(request),
        "features": _legacy_draft_features(read_again, saved_features),
        "biologicalFeatures": read_again.get("biologicalFeatures") or [],
    }
    if isinstance(features, Mapping):
        edits = migrate_session_feature_edits(
            features, mode=request.get("mode"), catalog=catalog if has_catalog else None, legacy=legacy
        )
        migrated_features = edits.features
        # The Web split keeps no empty draft that the Session did not save.
        for key in ("labelOverrideRows",) if has_catalog else ("labelOverrideRows", "featureOverrides"):
            if key not in features and migrated_features.get(key) in ([], {}):
                migrated_features.pop(key)
        migrated["features"] = migrated_features
        dropped, narrowed = edits.dropped_count, edits.narrowed_visibility_count
    unmapped = 0
    if version <= DRAWN_HASH_RULE_SESSION_MAX_VERSION:
        # The mode of the Session's figure: its request's, else (a Session
        # before 31) its last Generate's invocation's, else ``ui.mode``. A
        # Session before 31 has no request: its Linear cards give the records
        # when that figure is Linear, as the old Web Load read them (OV-2056).
        generated_mode = session_mode(session)
        rule_records = (
            _promoted_request_records(request)
            if request
            else _legacy_linear_request_records(session.get("files")) if generated_mode == "linear" else None
        )
        hash_rules = migrate_session_hash_rules(
            config.get("rules") if isinstance(config, Mapping) else None,
            mode=generated_mode,
            catalog=catalog if has_catalog else None,
            legacy=None if legacy is None else {**legacy, "records": rule_records},
            records=rule_records,
        )
        if isinstance(config, Mapping) and hash_rules.rules is not config.get("rules"):
            config = {**config, "rules": hash_rules.rules}
            migrated["config"] = config
        unmapped = hash_rules.unmapped_count
    moved = 0
    if CURRENT_AUTHORITY_SESSION_MIN_VERSION <= version < MODE_SCOPED_SESSION_MIN_VERSION:
        mode = _diagram_mode(request.get("mode"))
        options = request.get("diagramOptions")
        annotations = options.get("annotations") if isinstance(options, Mapping) else None
        draft_sets: object = (
            config.get("annotationSets")
            if isinstance(config, Mapping)
            else _draft_annotation_sets_of_request(annotations.get("sets"), mode)
            if mode is not None and isinstance(annotations, Mapping)
            else None
        )
        targets = migrate_session_annotation_targets(
            draft_sets, mode=request.get("mode"), catalog=catalog, records=request.get("records")
        )
        moved = targets.migrated_count
        if moved:
            migrated["config"] = {
                **(config if isinstance(config, Mapping) else {}),
                "annotationSets": targets.annotation_sets,
            }
    return SessionDraftMigration(migrated, dropped, narrowed, moved, unmapped)


def validate_current_web_state_field_names(
    config: object,
    *,
    include_linear_label_visibility: bool = True,
) -> None:
    """Reject obsolete Web config names at current session write boundaries."""

    if not isinstance(config, Mapping):
        return
    adv = config.get("adv")
    if isinstance(adv, Mapping):
        if include_linear_label_visibility:
            for field in ("linear_show_accession", "linear_show_length"):
                if field in adv:
                    raise ValidationError(
                        f"Web state field adv.{field} is obsolete; "
                        "use the selected visibility mode."
                    )
        if "depth_tick_interval" in adv:
            raise ValidationError(
                "Web state field adv.depth_tick_interval is obsolete; "
                "use adv.depth_large_tick_interval."
            )
        depth_tracks = adv.get("depth_tracks")
        if isinstance(depth_tracks, list):
            for index, track in enumerate(depth_tracks):
                if isinstance(track, Mapping) and "tick_interval" in track:
                    raise ValidationError(
                        f"Web state field adv.depth_tracks[{index}].tick_interval "
                        "is obsolete; use large_tick_interval."
                    )
    losat = config.get("losat")
    blastp = losat.get("blastp") if isinstance(losat, Mapping) else None
    if isinstance(blastp, Mapping) and "collinearMaxGeneGap" in blastp:
        raise ValidationError(
            "Web state field losat.blastp.collinearMaxGeneGap is obsolete; "
            "use losat.blastp.collinearMaxUnitGap."
        )


def normalize_current_session_artifacts(
    session: dict[str, Any],
    *,
    losat_cache_entries: Sequence[Mapping[str, Any]] | None = None,
    losat_derived_cache_entries: Sequence[Mapping[str, Any]] | None = None,
    protein_identity_manifest: Mapping[str, Any] | None = None,
    legacy_protein_raw_candidates: Sequence[Mapping[str, Any]] | None = None,
    legacy_protein_derived_evidence: Sequence[Mapping[str, Any]] | None = None,
) -> None:
    """Normalize artifacts in-place for a current session writer.

    Legacy protein artifacts are kept outside the current cache maps so a
    save-before-generate round trip is lossless.
    """

    request = session.get("renderRequest")
    editor = session.get("editorState")
    if (isinstance(request, Mapping)
            and request.get("layout", {}).get("similarityAlignment") is not None
            and isinstance(editor, dict)):
        editor.setdefault("alignmentResetReceipt", None)

    source_manifest = (
        protein_identity_manifest
        if protein_identity_manifest is not None
        else session.get("proteinIdentityManifest")
    )
    if source_manifest is None:
        current_manifest = empty_protein_identity_manifest()
    else:
        proof = _validated_protein_identity_manifest(source_manifest)
        if proof is None:
            raise ValidationError("Cannot write an invalid proteinIdentityManifest.")
        # The validator returns a proof unchanged. A read-only proof of plain
        # JSON data is written as it is; anything else as a JSON clone.
        current_manifest = (
            proof
            if proof is source_manifest and is_json_exact_protein_identity_manifest(proof)
            else _json_clone(source_manifest)
        )

    source_raw_entries = (
        list(losat_cache_entries)
        if losat_cache_entries is not None
        else list(_artifact_entries(session, "losatCache"))
    )
    current_raw_entries: list[dict[str, Any]] = []
    imported_legacy_entries: list[dict[str, Any]] = []
    for index, entry in enumerate(source_raw_entries):
        classification = classify_raw_losat_cache_entry(entry)
        if classification in {"protein-current", "nucleotide-current"}:
            clone = _json_clone(entry)
            # As the Web writes it: a shown entry keeps its text name or gets
            # the default `losat_pair_<n>.tsv` (OV-1007); a hidden entry is
            # cache only and has no name (OV-1013).
            clone["filename"] = (
                ""
                if entry.get("display") is False
                else losat_pair_filename(entry, index + 1)
            )
            current_raw_entries.append(clone)
        elif classification == "protein-legacy":
            imported_legacy_entries.append(_json_clone(entry))
        else:
            raise ValidationError(
                f"Cannot write invalid LOSAT cache entry at index {index}."
            )
    source_derived_entries = (
        list(losat_derived_cache_entries)
        if losat_derived_cache_entries is not None
        else list(_artifact_entries(session, "losatDerivedCache"))
    )
    current_derived_entries: list[dict[str, Any]] = []
    imported_derived_evidence: list[dict[str, Any]] = []
    for index, entry in enumerate(source_derived_entries):
        if _is_current_derived_cache_entry(entry):
            current_derived_entries.append(_json_clone(entry))
        elif _is_derived_cache_entry(
            entry, schema=LEGACY_LOSAT_DERIVED_CACHE_SCHEMA
        ):
            imported_derived_evidence.append(_json_clone(entry))
        else:
            raise ValidationError(
                f"Cannot write invalid derived LOSATP cache entry at index {index}."
            )
    session["losatCache"] = {"entries": current_raw_entries}
    session["losatDerivedCache"] = {"entries": current_derived_entries}
    session["proteinIdentityManifest"] = current_manifest

    existing_legacy = session.get("legacyArtifacts")
    normalized_legacy: dict[str, Any] = {}
    existing_candidates = (
        existing_legacy.get("proteinRawCandidates")
        if isinstance(existing_legacy, Mapping)
        else None
    )
    candidate_entries = (
        list(legacy_protein_raw_candidates)
        if legacy_protein_raw_candidates is not None
        else _legacy_candidate_entries(existing_candidates)
    )
    candidate_entries.extend(
        {
            "state": "pending",
            "originalEntry": entry,
            "rejectionReason": None,
        }
        for entry in imported_legacy_entries
    )
    serializable_candidates = _normalize_legacy_candidate_entries(candidate_entries)
    if serializable_candidates:
        normalized_legacy["proteinRawCandidates"] = {
            "schema": LEGACY_PROTEIN_CANDIDATE_SCHEMA,
            "entries": serializable_candidates,
        }
    else:
        normalized_legacy.pop("proteinRawCandidates", None)

    existing_evidence = (
        existing_legacy.get("proteinDerivedEvidence")
        if isinstance(existing_legacy, Mapping)
        else None
    )
    evidence_entries = (
        list(legacy_protein_derived_evidence)
        if legacy_protein_derived_evidence is not None
        else _legacy_derived_entries(existing_evidence)
    )
    evidence_entries.extend(imported_derived_evidence)
    normalized_evidence = _normalize_legacy_derived_entries(evidence_entries)
    if normalized_evidence:
        normalized_legacy["proteinDerivedEvidence"] = {
            "schema": LEGACY_LOSAT_DERIVED_CACHE_SCHEMA,
            "entries": normalized_evidence,
        }
    else:
        normalized_legacy.pop("proteinDerivedEvidence", None)

    if normalized_legacy:
        session["legacyArtifacts"] = normalized_legacy
    else:
        session.pop("legacyArtifacts", None)
    validate_current_session_artifacts(session)


def _artifact_entries(session: Mapping[str, Any], field: str) -> list[Any]:
    container = session.get(field)
    if container is None:
        return []
    if not isinstance(container, Mapping):
        raise ValidationError(f"Session {field} must be an object when present.")
    entries = container.get("entries", [])
    if not isinstance(entries, list):
        raise ValidationError(f"Session {field}.entries must be an array.")
    return entries


def _is_derived_cache_entry(entry: object, *, schema: int) -> bool:
    return (
        isinstance(entry, Mapping)
        and entry.get("schema") == schema
        and entry.get("kind") == "derived-losatp-payload"
        and isinstance(entry.get("key"), str)
        and bool(entry.get("key"))
        and isinstance(entry.get("payload"), Mapping)
    )


def _is_current_derived_cache_entry(entry: object) -> bool:
    return is_current_derived_protein_artifact(entry)


def _validated_protein_identity_manifest(
    manifest: object,
) -> ProteinIdentityManifest | None:
    if not isinstance(manifest, Mapping):
        return None
    try:
        from .analysis.protein_colinearity import (
            validate_protein_identity_manifest,
        )

        return validate_protein_identity_manifest(manifest)
    except (ImportError, ValidationError, TypeError, ValueError):
        return None


def _protein_manifest_holders(
    session: MutableMapping[str, object],
) -> list[MutableMapping[str, object]]:
    """Return the mappings that hold a manifest: each drawing of a 51, else the payload."""

    drawings = session.get("drawings")
    if isinstance(drawings, list):
        return [drawing for drawing in drawings if isinstance(drawing, MutableMapping)]
    return [session]


def seal_protein_identity_manifest(session: MutableMapping[str, object]) -> None:
    """Replace the payload's ``proteinIdentityManifest`` by its checked proof.

    The caller owns ``session``. Every later check of the payload trusts the
    proof. Only a proof of plain JSON data replaces the value: a manifest that
    fails, or one that holds other Python values, stays as it is, so
    ``validate_session`` checks and reports it as it does for a raw payload.
    A Session 51 holds a manifest in each drawing: each is sealed.
    """

    from .analysis.protein_colinearity import validate_protein_identity_manifest

    for holder in _protein_manifest_holders(session):
        manifest = holder.get("proteinIdentityManifest")
        if not isinstance(manifest, Mapping):
            continue
        try:
            proof = validate_protein_identity_manifest(manifest)
        except Exception:
            # validate_session reports the failure itself.
            continue
        if is_json_exact_protein_identity_manifest(proof):
            holder["proteinIdentityManifest"] = proof


def thaw_protein_identity_manifest(session: MutableMapping[str, object]) -> None:
    """Replace each proof in the payload by a plain, mutable copy.

    A Session 51 holds a manifest in each drawing: each is thawed.
    """

    from .analysis.protein_colinearity import ProteinIdentityManifest

    for holder in _protein_manifest_holders(session):
        manifest = holder.get("proteinIdentityManifest")
        if isinstance(manifest, ProteinIdentityManifest):
            holder["proteinIdentityManifest"] = manifest.to_dict()


def _protein_raw_entry_matches_manifest(
    entry: Mapping[str, Any],
    manifest: ProteinIdentityManifest | Mapping[str, Any],
) -> bool:
    from .analysis.protein_colinearity import (
        validate_protein_raw_entry_references,
    )

    return validate_protein_raw_entry_references(entry, manifest)


def _validate_legacy_protein_candidate_envelope(envelope: object) -> None:
    if not isinstance(envelope, Mapping) or envelope.get(
        "schema"
    ) != LEGACY_PROTEIN_CANDIDATE_SCHEMA:
        raise ValidationError("Invalid legacy protein raw candidate envelope.")
    entries = envelope.get("entries")
    if not isinstance(entries, list):
        raise ValidationError("Legacy protein raw candidate entries must be an array.")
    from .analysis.protein_colinearity import (
        validate_legacy_protein_raw_candidate_envelope,
    )

    validate_legacy_protein_raw_candidate_envelope(envelope)
    for index, candidate in enumerate(entries):
        if (
            not isinstance(candidate, Mapping)
            or candidate.get("state") not in {"pending", "promoted", "rejected"}
            or classify_raw_losat_cache_entry(candidate.get("originalEntry"))
            != "protein-legacy"
            or (
                candidate.get("rejectionReason") is not None
                and not isinstance(candidate.get("rejectionReason"), str)
            )
        ):
            raise ValidationError(
                f"Invalid legacy protein raw candidate at entries[{index}]."
            )


def _validate_legacy_derived_evidence(envelope: object) -> None:
    if not isinstance(envelope, Mapping) or envelope.get(
        "schema"
    ) != LEGACY_LOSAT_DERIVED_CACHE_SCHEMA:
        raise ValidationError("Invalid legacy protein derived evidence envelope.")
    entries = envelope.get("entries")
    if not isinstance(entries, list) or not all(
        _is_derived_cache_entry(entry, schema=LEGACY_LOSAT_DERIVED_CACHE_SCHEMA)
        for entry in entries
    ):
        raise ValidationError("Invalid legacy protein derived evidence entries.")


def _legacy_candidate_entries(envelope: object) -> list[Mapping[str, Any]]:
    if envelope is None:
        return []
    _validate_legacy_protein_candidate_envelope(envelope)
    assert isinstance(envelope, Mapping)
    return list(envelope["entries"])


def _normalize_legacy_candidate_entries(
    entries: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    normalized: list[dict[str, Any]] = []
    seen: set[str] = set()
    for candidate in entries:
        if not isinstance(candidate, Mapping) or candidate.get("state") == "promoted":
            continue
        probe = {
            "schema": LEGACY_PROTEIN_CANDIDATE_SCHEMA,
            "entries": [candidate],
        }
        _validate_legacy_protein_candidate_envelope(probe)
        clone = _json_clone(candidate)
        fingerprint = json.dumps(
            clone, ensure_ascii=False, sort_keys=True, separators=(",", ":")
        )
        if fingerprint in seen:
            continue
        seen.add(fingerprint)
        normalized.append(clone)
    return normalized


def _legacy_derived_entries(envelope: object) -> list[Mapping[str, Any]]:
    if envelope is None:
        return []
    _validate_legacy_derived_evidence(envelope)
    assert isinstance(envelope, Mapping)
    return list(envelope["entries"])


def _normalize_legacy_derived_entries(
    entries: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    normalized: list[dict[str, Any]] = []
    seen: set[str] = set()
    for index, entry in enumerate(entries):
        if not _is_derived_cache_entry(
            entry, schema=LEGACY_LOSAT_DERIVED_CACHE_SCHEMA
        ):
            raise ValidationError(
                f"Invalid legacy derived LOSATP evidence at index {index}."
            )
        clone = _json_clone(entry)
        fingerprint = json.dumps(
            clone, ensure_ascii=False, sort_keys=True, separators=(",", ":")
        )
        if fingerprint in seen:
            continue
        seen.add(fingerprint)
        normalized.append(clone)
    return normalized


def session_mode(session: Mapping[str, Any]) -> str | None:
    """Return the declared session mode when available."""

    render_request = session.get("renderRequest")
    if isinstance(render_request, Mapping):
        mode = render_request.get("mode")
        if mode in {"circular", "linear"}:
            return str(mode)

    cli_invocation = session.get("cliInvocation")
    if isinstance(cli_invocation, Mapping):
        mode = cli_invocation.get("mode")
        if mode in {"circular", "linear"}:
            return str(mode)
    ui = session.get("ui")
    if isinstance(ui, Mapping):
        mode = ui.get("mode")
        if mode in {"circular", "linear"}:
            return str(mode)
    return None


def decode_depth_payload(payload: Mapping[str, Any]) -> str:
    """Decode a browser depth-file codec payload into TSV text."""

    if not isinstance(payload, Mapping) or payload.get("schema") != DEPTH_FILE_SCHEMA:
        raise ValidationError("Invalid embedded depth file.")
    records = payload.get("records")
    if not isinstance(records, list):
        raise ValidationError("Invalid embedded depth file records.")
    line_ending = "\r\n" if payload.get("lineEnding") == "\r\n" else "\n"
    lines: list[str] = []
    header = _decode_depth_header(payload.get("header"))
    if header is not None:
        lines.append(header)
    decoded_rows = 0
    for record in records:
        if not isinstance(record, Mapping) or not isinstance(record.get("runs"), list):
            raise ValidationError("Invalid embedded depth record.")
        reference_name = str(record.get("id") or "")
        for run in record["runs"]:
            decoded_rows += _decode_depth_run(reference_name, run, lines)

    declared_rows = payload.get("rowCount")
    if declared_rows is not None and declared_rows != decoded_rows:
        raise ValidationError("Embedded depth file row count does not match payload.")
    if not lines:
        return ""
    body = line_ending.join(lines)
    return body if payload.get("finalNewline") is False else f"{body}{line_ending}"


def file_resource_entry(path: str | Path) -> SessionResourceFile:
    """A local input file as a Web inventory file whose bytes stay in the file.

    The Session file's entry is written from the file, as it is on disk, when
    the Session is saved; nothing is read into memory here. Its ``type`` and
    ``lastModified`` are an input file's (:func:`written_file_metadata`).
    """

    file_path = Path(path)
    try:
        stat = file_path.stat()
    except OSError as exc:
        raise ValidationError(f"Could not read file for the Session: {file_path}") from exc
    name = file_path.name or STORED_FILE_DEFAULT_NAME
    metadata = written_file_metadata()
    descriptor: SessionContainerResource = {
        "kind": "web-file",
        "name": name,
        "type": metadata["type"],
        "size": stat.st_size,
        "lastModified": metadata["lastModified"],
    }
    return {
        "resourceId": "",
        "descriptor": descriptor,
        "source": FileResourceSource(file_path),
        "name": name,
        "type": descriptor["type"],
        "lastModified": descriptor["lastModified"],
    }


def stored_file_name(entry: Mapping[str, object]) -> str:
    """The name a stored file entry (a Session 27-30 slot, a Web file binding's file) was given: its ``name``, else
    ``DEPTH_FILE_DEFAULT_NAME`` for a depth payload and ``STORED_FILE_DEFAULT_NAME`` for any other, the names Web Load
    reads from the generated contracts. The replay's request and the Session writer both name the file by it, so the
    file is one resource under one name."""

    name = entry.get("name")
    if name:
        return str(name)
    return DEPTH_FILE_DEFAULT_NAME if entry.get("encoding") == DEPTH_FILE_ENCODING else STORED_FILE_DEFAULT_NAME


def materialize_embedded_file(
    entry: Mapping[str, Any],
    *,
    temp_dir: Path,
    role: str,
    prefix_role: bool = True,
) -> Path:
    """Decode one embedded session file into temp_dir and return its path."""

    temp_dir.mkdir(parents=True, exist_ok=True)
    if not isinstance(entry, Mapping):
        raise ValidationError(f"Embedded file for {role} is missing or invalid.")
    filename = safe_embedded_filename(entry.get("name"), fallback=f"{role}.dat")
    output_name = (
        f"{safe_embedded_filename(role)}-{filename}" if prefix_role else filename
    )
    output_path = temp_dir / output_name
    output_path = _assert_under_directory(output_path, temp_dir)

    if entry.get("encoding") == DEPTH_FILE_ENCODING:
        data = entry.get("data")
        if not isinstance(data, Mapping):
            raise ValidationError(f"Embedded depth payload for {role} is malformed.")
        text = decode_depth_payload(data)
        payload_bytes = text.encode("utf-8")
    else:
        data = entry.get("data")
        if not isinstance(data, str):
            raise ValidationError(f"Embedded file for {role} has no base64 data.")
        try:
            payload_bytes = base64.b64decode(data, validate=True)
        except (binascii.Error, ValueError) as exc:
            raise ValidationError(f"Embedded file for {role} has invalid base64 data.") from exc

    declared_size = entry.get("size")
    if declared_size is not None:
        try:
            expected_size = int(declared_size)
        except (TypeError, ValueError) as exc:
            raise ValidationError(f"Embedded file for {role} has invalid size metadata.") from exc
        if expected_size >= 0 and expected_size != len(payload_bytes):
            raise ValidationError(
                f"Embedded file size mismatch for {role}: expected {expected_size}, "
                f"decoded {len(payload_bytes)}."
            )
    try:
        output_path.write_bytes(payload_bytes)
    except OSError as exc:
        raise ValidationError(f"Could not materialize embedded file for {role}.") from exc
    return output_path


def materialize_resource(resources: SessionResources, resource_id: str, *, temp_dir: Path) -> Path:
    """Write one Session resource's bytes, streamed from its source, to its file name in ``temp_dir``.

    A Session file's entry is checked by its size and CRC-32 as it is read;
    every source by the size its descriptor declares.
    """

    descriptor = resources.descriptors[resource_id]
    source = resources.source(resource_id)
    temp_dir.mkdir(parents=True, exist_ok=True)
    filename = safe_embedded_filename(descriptor.get("name"), fallback=f"{resource_id}.dat")
    output_path = _assert_under_directory(temp_dir / filename, temp_dir)
    written = 0
    try:
        with source.open_bytes() as stream, open(output_path, "wb") as output:
            while chunk := stream.read(1 << 20):
                output.write(chunk)
                written += len(chunk)
    except OSError as exc:
        raise ValidationError(f"Could not materialize embedded file for {resource_id}.") from exc
    if written != descriptor["size"]:
        raise ValidationError(
            f"Embedded file size mismatch for {resource_id}: expected {descriptor['size']}, decoded {written}.",
            diagnostic=SESSION_RESOURCES_INVALID,
        )
    return output_path


def session_to_cli_args(
    session: Mapping[str, Any],
    *,
    mode: Literal["circular", "linear"],
    temp_dir: Path,
    output_override: str | None,
    format_override: str | None,
) -> SessionRunSpec:
    """Convert a GUI/CLI session into normal CLI arguments and temp files."""

    validate_session(session)
    if int(session.get("version", 0)) >= CANONICAL_SESSION_MIN_VERSION:
        raise ValidationError(
            "Canonical renderRequest sessions cannot be replayed through "
            "legacy CLI arguments."
        )
    if format_override is not None:
        format_override = ",".join(
            normalize_format_token(value) for value in format_override.split(",")
        )
    declared_mode = session_mode(session)
    if declared_mode and declared_mode != mode:
        raise ValidationError(
            f"Session mode is {declared_mode!r}; it cannot be used with the {mode} command."
        )

    cli_invocation = session.get("cliInvocation")
    if isinstance(cli_invocation, Mapping) and cli_invocation:
        return _session_cli_invocation_to_args(
            session,
            cli_invocation=cli_invocation,
            mode=mode,
            temp_dir=temp_dir,
            output_override=output_override,
            format_override=format_override,
        )
    return _gui_session_to_cli_args(
        session,
        mode=mode,
        temp_dir=temp_dir,
        output_override=output_override,
        format_override=format_override,
    )


def _legacy_comparison_source(value: Any, fallback: str = "losat") -> str:
    source = str(value or "").strip().lower()
    if source in {"upload", "files", "file"}:
        return "upload"
    if source == "losat":
        return "losat"
    return fallback


def _stable_migrated_comparison_id(
    prefix: str,
    index: int,
    query_uid: str,
    subject_uid: str,
) -> str:
    def safe(value: str) -> str:
        token = _SAFE_FILENAME_RE.sub("-", value).strip("-")
        return token or "record"

    return (
        f"linear-comparison-migrated-{prefix}-{index + 1}-"
        f"{safe(query_uid)}-{safe(subject_uid)}"
    )


def _legacy_cli_protein_mode(config: Mapping[str, Any]) -> str:
    """The last ``--protein_blastp_mode`` of a legacy draft's ``cliOptions.rawArgs``, else ``none``."""

    cli_options = config.get("cliOptions")
    raw_args = cli_options.get("rawArgs") if isinstance(cli_options, Mapping) else None
    args = [str(arg) for arg in raw_args] if isinstance(raw_args, list) else []
    names = ("--protein_blastp_mode", "--protein-blastp-mode")
    values = [
        value
        for index, token in enumerate(args)
        if token.split("=", 1)[0] in names
        and (value := _option_value(args[index:index + 2], *names)) is not None
    ]
    return (values[-1] if values else "none").strip().lower()


class _LegacyRecordRow(NamedTuple):
    """What one ``linearSeqs`` row of a legacy draft held for its comparisons.

    ``blast`` is the upload compared with the next row, ``losat_filename`` the
    LOSAT result file name of that pair; a row that is not an object holds
    neither and has no uid.
    """

    uid: str
    blast: object
    losat_filename: str


class _LegacyComparisonSetting(NamedTuple):
    """The draft-wide comparison source of a legacy draft and the plan mode it implies."""

    default_source: str
    mode: Literal["none", "adjacent"]


@dataclass(frozen=True)
class _LegacyComparisonFile:
    """A ``linearComparisons`` entry of a legacy draft that binds a file, at its list position."""

    index: int
    comparison: dict[str, object]
    id: str
    query_uid: str
    subject_uid: str
    file: object


@dataclass(frozen=True)
class _MigratedEdgePayload:
    """The source and the result inputs of one migrated comparison edge."""

    source: str
    included: bool
    file: object
    file_active: bool
    losat_filename: str
    losat_filename_active: bool


class _MigratedComparisonEdge(TypedDict):
    id: str
    queryUid: str
    subjectUid: str
    included: bool
    fileActive: bool
    losatFilenameActive: bool
    source: str
    losatFilename: str


class _MigratedComparisonPlan(TypedDict):
    mode: Literal["none", "adjacent", "selected"]
    defaultSource: str
    edges: list[_MigratedComparisonEdge]


class _ComparisonFileBinding(TypedDict):
    """One ``files.linearComparisons`` entry of the current writer: the file of plan edge ``id``."""

    id: str
    file: object


def _take_legacy_record_rows(files: dict[str, object]) -> list[_LegacyRecordRow]:
    """Remove ``blast`` and ``losat_filename`` from each ``linearSeqs`` row of ``files`` and return what they held."""

    sequences_value = files.get("linearSeqs")
    rows: list[_LegacyRecordRow] = []
    sanitized_sequences: list[object] = []
    for sequence in sequences_value if isinstance(sequences_value, list) else []:
        if not isinstance(sequence, Mapping):
            sanitized_sequences.append(sequence)
            rows.append(_LegacyRecordRow(uid="", blast=None, losat_filename=""))
            continue
        row = dict(sequence)
        rows.append(
            _LegacyRecordRow(
                uid=str(row.get("uid") or ""),
                blast=row.pop("blast", None),
                losat_filename=str(row.pop("losat_filename", "") or ""),
            )
        )
        sanitized_sequences.append(row)
    files["linearSeqs"] = sanitized_sequences
    return rows


def _take_legacy_comparison_setting(config: dict[str, object]) -> _LegacyComparisonSetting:
    """Remove ``blastSource`` and ``adv.blastSource`` from ``config`` and return the setting they held."""

    adv_value = config.get("adv")
    adv = dict(adv_value) if isinstance(adv_value, Mapping) else {}
    raw_source = config.get("blastSource", adv.get("blastSource"))
    setting = _LegacyComparisonSetting(
        default_source=_legacy_comparison_source(raw_source),
        mode="none" if str(raw_source or "").strip().lower() == "none" else "adjacent",
    )
    config.pop("blastSource", None)
    adv.pop("blastSource", None)
    config["adv"] = adv
    return setting


def _take_layout_comparisons(config: dict[str, object]) -> list[dict[str, object]] | None:
    """Remove ``linearRecordLayout.comparisons`` from ``config``.

    Return its object items when the layout is enabled and the value is a
    list (the selected comparisons, authoritative even when empty); else None.
    """

    layout_value = config.get("linearRecordLayout")
    if not isinstance(layout_value, Mapping):
        return None
    layout = dict(layout_value)
    explicit_value = layout.pop("comparisons", None)
    config["linearRecordLayout"] = layout
    if not layout.get("enabled") or not isinstance(explicit_value, list):
        return None
    return [dict(item) for item in explicit_value if isinstance(item, Mapping)]


def _carry_existing_comparison_plan(
    existing_plan: Mapping[str, object],
    file_comparisons: list[dict[str, object]],
) -> tuple[dict[str, object], list[_ComparisonFileBinding]]:
    """An existing plan with each edge's ``file`` (or the file bound to its id) moved to a binding."""

    plan = _json_clone(dict(existing_plan))
    edges_value = plan.get("edges")
    file_by_id: dict[str, object] = {
        str(item.get("id") or ""): item.get("file")
        for item in file_comparisons
        if str(item.get("id") or "") and item.get("file")
    }
    bindings: list[_ComparisonFileBinding] = []
    sanitized_edges = []
    for edge in edges_value if isinstance(edges_value, list) else []:
        if not isinstance(edge, Mapping):
            continue
        metadata = dict(edge)
        file_entry = metadata.pop("file", None) or file_by_id.get(str(metadata.get("id") or ""))
        sanitized_edges.append(metadata)
        if file_entry:
            bindings.append({"id": str(metadata.get("id") or ""), "file": file_entry})
    plan["edges"] = sanitized_edges
    return plan, bindings


def _cli_only_comparison_plan(config: Mapping[str, object]) -> _MigratedComparisonPlan | None:
    """The plan of a CLI-only draft: none (No comparison), or the adjacent LOSATP plan.

    A CLI-only draft gains no synthetic Web comparison. A legacy CLI writer
    selected LOSATP exactly when the last ``--protein_blastp_mode`` was not
    ``none``, and compared adjacent records.
    """

    if _legacy_cli_protein_mode(config) == "none":
        return None
    return {"mode": "adjacent", "defaultSource": "losat", "edges": []}


class _LegacyComparisonPlanBuilder:
    """The comparison plan of a legacy Web draft and the files its edges bind.

    The selected comparisons of an enabled layout come first, then each
    adjacent pair whose rows held a file or a LOSAT file name, then each bound
    file no edge took (kept, not included). Each edge takes a draft-unique id.
    """

    def __init__(
        self,
        rows: list[_LegacyRecordRow],
        file_comparisons: list[dict[str, object]],
        setting: _LegacyComparisonSetting,
    ) -> None:
        self.rows = rows
        self.setting = setting
        self.uid_index = {row.uid: index for index, row in enumerate(rows) if row.uid}
        self.comparison_files = [
            _LegacyComparisonFile(
                index=index,
                comparison=comparison,
                id=str(comparison.get("id") or ""),
                query_uid=str(comparison.get("queryUid") or ""),
                subject_uid=str(comparison.get("subjectUid") or ""),
                file=comparison.get("file"),
            )
            for index, comparison in enumerate(file_comparisons)
            if comparison.get("file")
        ]
        self.file_by_id: dict[str, _LegacyComparisonFile] = {}
        self.file_by_pair: dict[tuple[str, str], _LegacyComparisonFile] = {}
        for comparison_file in self.comparison_files:
            if comparison_file.id:
                self.file_by_id.setdefault(comparison_file.id, comparison_file)
            if comparison_file.query_uid and comparison_file.subject_uid:
                pair = (comparison_file.query_uid, comparison_file.subject_uid)
                self.file_by_pair.setdefault(pair, comparison_file)
        self.consumed_indexes: set[int] = set()
        self.used_ids: set[str] = set()
        self.edges: list[_MigratedComparisonEdge] = []
        self.bindings: list[_ComparisonFileBinding] = []

    def build(
        self, explicit: list[dict[str, object]] | None
    ) -> tuple[_MigratedComparisonPlan, list[_ComparisonFileBinding]]:
        mode: Literal["none", "adjacent", "selected"] = self.setting.mode
        used_payload_gaps: set[int] = set()
        if explicit is not None:
            mode = "selected" if explicit else "none"
            used_payload_gaps = self._add_selected_edges(explicit)
        self._add_adjacent_edges(mode, used_payload_gaps)
        self._add_retained_edges()
        plan: _MigratedComparisonPlan = {
            "mode": mode,
            "defaultSource": self.setting.default_source,
            "edges": self.edges,
        }
        return plan, self.bindings

    def _consume(self, comparison_file: _LegacyComparisonFile | None) -> object:
        if comparison_file is None:
            return None
        self.consumed_indexes.add(comparison_file.index)
        return comparison_file.file

    def _positional_file(self, index: int) -> object:
        """The file of the adjacent pair at gap ``index`` (a row with a next row); it consumes the binding of that pair."""

        row = self.rows[index]
        endpoint_binding = self.file_by_pair.get((row.uid, self.rows[index + 1].uid))
        if row.blast:
            # Canonical projection mirrored adjacent uploads into both legacy shapes.
            self._consume(endpoint_binding)
            return row.blast
        return self._consume(endpoint_binding)

    def _selected_endpoint(
        self, comparison: Mapping[str, object], uid_key: str, index_key: str
    ) -> tuple[str, int | None]:
        """A selected comparison's endpoint uid and row index: by uid, else by its stored index."""

        uid = str(comparison.get(uid_key) or "")
        index = self.uid_index.get(uid)
        index_value = comparison.get(index_key)
        if index is None and isinstance(index_value, int):
            index = index_value
            if 0 <= index < len(self.rows):
                uid = self.rows[index].uid
        return uid, index

    def _add_selected_edges(self, explicit: list[dict[str, object]]) -> set[int]:
        """Add the selected comparisons; return the adjacent gaps whose payload they took."""

        used_payload_gaps: set[int] = set()
        for index, comparison in enumerate(explicit):
            query_uid, query_index = self._selected_endpoint(comparison, "queryUid", "queryIndex")
            subject_uid, subject_index = self._selected_endpoint(
                comparison, "subjectUid", "subjectIndex"
            )
            # An adjacent pair is a gap between two rows: its file and LOSAT file name are those of the row.
            adjacent_gap = (
                query_index
                if query_index is not None
                and subject_index == query_index + 1
                and 0 <= query_index < len(self.rows) - 1
                else None
            )
            file_entry = (
                self._consume(self.file_by_id.get(str(comparison.get("id") or "")))
                or self._consume(self.file_by_pair.get((query_uid, subject_uid)))
                or (self._positional_file(adjacent_gap) if adjacent_gap is not None else None)
            )
            losat_filename = (
                self.rows[adjacent_gap].losat_filename if adjacent_gap is not None else ""
            )
            if adjacent_gap is not None and (file_entry or losat_filename):
                used_payload_gaps.add(adjacent_gap)
            self._add_edge(
                comparison.get("id"),
                (query_uid, subject_uid),
                ("selected", index),
                _MigratedEdgePayload(
                    source=_legacy_comparison_source(
                        comparison.get("source"), self.setting.default_source
                    ),
                    included=True,
                    file=file_entry,
                    file_active=bool(file_entry),
                    losat_filename=losat_filename,
                    losat_filename_active=bool(losat_filename),
                ),
            )
        return used_payload_gaps

    def _add_adjacent_edges(self, mode: str, used_payload_gaps: set[int]) -> None:
        """Add each adjacent pair whose rows held a file or a LOSAT file name and no selected edge took."""

        source = self.setting.default_source
        for index, row in enumerate(self.rows[:-1]):
            file_entry = self._positional_file(index)
            if (not file_entry and not row.losat_filename) or index in used_payload_gaps:
                continue
            payload_active = mode == "adjacent"
            file_active = payload_active and source == "upload" and bool(file_entry)
            filename_active = payload_active and source == "losat" and bool(row.losat_filename)
            self._add_edge(
                None,
                (row.uid, self.rows[index + 1].uid),
                ("adjacent", index),
                _MigratedEdgePayload(
                    source=source,
                    included=file_active or filename_active,
                    file=file_entry,
                    file_active=file_active,
                    losat_filename=row.losat_filename,
                    losat_filename_active=filename_active,
                ),
            )

    def _uid_at(self, index_value: object) -> str:
        if isinstance(index_value, int) and 0 <= index_value < len(self.rows):
            return self.rows[index_value].uid
        return ""

    def _add_retained_edges(self) -> None:
        """Keep each bound file no edge took as an edge that is not included."""

        for comparison_file in self.comparison_files:
            if comparison_file.index in self.consumed_indexes:
                continue
            comparison = comparison_file.comparison
            self._add_edge(
                comparison_file.id,
                (
                    comparison_file.query_uid or self._uid_at(comparison.get("queryIndex")),
                    comparison_file.subject_uid or self._uid_at(comparison.get("subjectIndex")),
                ),
                ("retained", comparison_file.index),
                _MigratedEdgePayload(
                    source=_legacy_comparison_source(
                        comparison.get("source"), self.setting.default_source
                    ),
                    included=False,
                    file=comparison_file.file,
                    file_active=False,
                    losat_filename="",
                    losat_filename_active=False,
                ),
            )

    def _add_edge(
        self,
        edge_id: object,
        pair: tuple[str, str],
        fallback: tuple[str, int],
        payload: _MigratedEdgePayload,
    ) -> None:
        """Add an edge between ``pair`` under ``edge_id``, or the stable id of ``fallback``, made unique."""

        query_uid, subject_uid = pair
        if not query_uid or not subject_uid:
            return
        base_id = str(edge_id or "").strip() or _stable_migrated_comparison_id(
            *fallback, query_uid, subject_uid
        )
        unique_id = base_id
        suffix = 2
        while unique_id in self.used_ids:
            unique_id = f"{base_id}-{suffix}"
            suffix += 1
        self.used_ids.add(unique_id)
        self.edges.append(
            {
                "id": unique_id,
                "queryUid": query_uid,
                "subjectUid": subject_uid,
                "included": bool(payload.included),
                "fileActive": bool(payload.file_active),
                "losatFilenameActive": bool(payload.losat_filename_active),
                "source": payload.source,
                "losatFilename": payload.losat_filename,
            }
        )
        if payload.file:
            self.bindings.append({"id": unique_id, "file": payload.file})


def migrate_legacy_linear_comparison_draft_for_current_writer(
    config: Mapping[str, Any],
    files: Mapping[str, Any],
    *,
    force_web_draft: bool,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Project a supported pre-v40 comparison draft into final v40 ownership.

    The draft of a Session 27-39 held its comparisons in ``linearSeqs[].blast`` and
    ``losat_filename``, ``blastSource`` (or ``adv.blastSource``),
    ``linearRecordLayout.comparisons`` and ``linearComparisons``; the result
    holds them as ``config.linearComparisonPlan`` and the files its edges bind
    as ``files.linearComparisons``. An existing plan is carried with its edge
    files moved to bindings. A CLI-only draft (not ``force_web_draft``) gains
    no Web comparison.
    """

    migrated_config = _json_clone(dict(config))
    migrated_files = _json_clone(dict(files))
    rows = _take_legacy_record_rows(migrated_files)
    comparisons_value = migrated_files.get("linearComparisons")
    file_comparisons = (
        [dict(item) for item in comparisons_value if isinstance(item, Mapping)]
        if isinstance(comparisons_value, list)
        else []
    )
    setting = _take_legacy_comparison_setting(migrated_config)
    explicit = _take_layout_comparisons(migrated_config)
    existing_plan = migrated_config.get("linearComparisonPlan")
    plan: Mapping[str, object] | None
    bindings: list[_ComparisonFileBinding]
    if isinstance(existing_plan, Mapping):
        plan, bindings = _carry_existing_comparison_plan(existing_plan, file_comparisons)
    elif not force_web_draft:
        migrated_config.pop("linearRecordLayout", None)
        migrated_config.pop("linearComparisonPlan", None)
        plan, bindings = _cli_only_comparison_plan(migrated_config), []
    else:
        plan, bindings = _LegacyComparisonPlanBuilder(rows, file_comparisons, setting).build(explicit)
    if plan is not None:
        migrated_config["linearComparisonPlan"] = plan
    migrated_files["linearComparisons"] = bindings
    return migrated_config, migrated_files


class _SessionResourceDescriptorRequired(TypedDict):
    size: int
    # Base64 text, or the encoded depth payload under ``DEPTH_FILE_ENCODING``.
    data: str | Mapping[str, object]


class SessionResourceDescriptor(_SessionResourceDescriptorRequired, total=False):
    """An embedded file: a resource of a JSON Session 27-50, or an inline Web file.

    Its bytes are in the JSON. They leave it once, where the document is read
    (:func:`split_resource_bytes`); a Session document in memory and in a
    Session file holds :class:`SessionContainerResource` descriptors only.
    """

    kind: str
    name: str
    type: str
    lastModified: int
    encoding: str
    checksum: str | None


class WrittenFileMetadata(TypedDict):
    """What a file descriptor gbdraw writes says of its file besides its name and bytes."""

    type: str
    lastModified: int


# The media type of each resource kind gbdraw makes itself: canonical TSV
# tables and analysis results. The Web writers read both constants from the
# generated contracts (tools/generate_web_contracts.py).
WRITTEN_RESOURCE_MEDIA_TYPES: Mapping[str, str] = {
    "canonical-tsv": "text/tab-separated-values",
    "collinearity-result": "application/json",
    "orthogroup-result": "application/json",
}
INPUT_FILE_MEDIA_TYPE = "application/octet-stream"


def written_file_metadata(kind: str | None = None) -> WrittenFileMetadata:
    """The ``type`` and ``lastModified`` a Python Session writer stores for a file of resource ``kind``.

    The one owner of that metadata (OV-2964): a kind gbdraw makes itself has
    its media type, any input file (``kind`` None or an input kind) has
    ``application/octet-stream``, and ``lastModified`` is 0, so a Session
    depends only on its inputs' names and bytes and its options, never on the
    machine's media type guess or an input's modification time. A Web upload
    keeps the browser's metadata; its writer is the Web's.
    """

    return {"type": WRITTEN_RESOURCE_MEDIA_TYPES.get(kind or "", INPUT_FILE_MEDIA_TYPE), "lastModified": 0}


def is_session_resource_descriptor(value: Mapping[str, object]) -> TypeGuard[SessionResourceDescriptor]:
    """Whether ``value`` has the required fields of an embedded file.

    Its bytes are checked against them where they are read
    (:func:`_embedded_resource_bytes`).
    """

    return isinstance(value.get("size"), int) and isinstance(value.get("data"), (str, Mapping))


def missing_resource_bytes_message(resource_id: str) -> str:
    """The refusal of a resource whose bytes were not given: what a mapping from
    ``to_dict()`` needs, since the document holds no input bytes."""

    return (
        f"Canonical resource {resource_id!r} has no bytes: pass resources=document.resources with a "
        "document's to_dict(), or save and load the .gbdraw file."
    )


def retired_json_session_message(source: object) -> str:
    """The refusal of a JSON Session of the current version, whose JSON form never reached main;
    ``source`` is the file's path, or ``<mapping>`` for a mapping."""

    return f"A Session version {CURRENT_SESSION_VERSION} file must be a .gbdraw file, not JSON: {source}"


@dataclass(frozen=True)
class SessionResources:
    """The resources of one Session: the document's descriptors and their bytes' sources, by ID.

    The descriptors are JSON (``SessionContainerResource``); the sources stay
    beside the document, never in it. :func:`read_resource_bytes` is the one
    reader of a resource's bytes.
    """

    descriptors: Mapping[str, SessionContainerResource]
    sources: Mapping[str, SessionResourceSource]

    def source(self, resource_id: str) -> SessionResourceSource:
        source = self.sources.get(resource_id)
        if source is None or resource_id not in self.descriptors:
            raise ValidationError(missing_resource_bytes_message(resource_id), diagnostic=SESSION_RESOURCES_INVALID)
        return source

    def read(self, resource_id: str) -> bytes:
        """The bytes of resource ``resource_id`` (:func:`read_resource_bytes`)."""

        return read_resource_bytes(self, resource_id)


class SessionResourceFile(TypedDict):
    """A Web inventory file whose bytes stay at their source until the Session file is written.

    A binding of a read document (:func:`_project_web_file_binding`) or a CLI
    input file (:func:`file_resource_entry`); :func:`_attach_current_web_file_bindings`
    binds it by its descriptor and source. ``resourceId`` is the preferred ID
    (empty for a new file).
    """

    resourceId: str
    descriptor: SessionContainerResource
    source: SessionResourceSource
    name: str
    type: str
    lastModified: int | float


class BoundWebFile(TypedDict):
    """A Web inventory file bound to a resource of the document it is written into
    (``webFiles.bindings``): the resource ID and the file's metadata as the inventory gave it."""

    resourceId: str
    name: str
    type: str
    # As the inventory holds it; the Session reader checks it.
    lastModified: object


def read_resource_bytes(resources: SessionResources, resource_id: str) -> bytes:
    """The bytes of one Session resource, found by its ID and checked against its size."""

    return read_source_bytes(resources.source(resource_id), resources.descriptors[resource_id]["size"])


def read_source_bytes(source: SessionResourceSource, size: int) -> bytes:
    """The bytes of ``source``, refused unless there are exactly ``size`` of them.

    A Session file's entry also checks its CRC-32 (``session_container``).
    """

    try:
        with source.open_bytes() as stream:
            data = stream.read(size + 1)
    except OSError as exc:
        raise ValidationError("Invalid embedded resource bytes or byte size.", diagnostic=SESSION_RESOURCES_INVALID) from exc
    if len(data) != size:
        raise ValidationError("Invalid embedded resource bytes or byte size.", diagnostic=SESSION_RESOURCES_INVALID)
    return data


def split_resource_bytes(
    session: Mapping[str, object],
    sources: Mapping[str, SessionResourceSource] | None = None,
) -> tuple[dict[str, object], dict[str, SessionResourceSource]]:
    """``session`` with JSON descriptors only, and the source of each resource's bytes.

    The one place a document's resources take their in-memory form. A
    descriptor of a JSON Session 27-50 (``encoding`` and ``data``) gives its
    bytes, checked against its size and any ``checksum``, and keeps its file
    metadata; any other descriptor must be a ``SessionContainerResource``
    whose bytes ``sources`` holds (a Session file's entries, or the sources
    of the document it was built from). The descriptors are not checked
    here: the Session reader checks each as a ``SessionContainerResource``
    afterwards, so they stay unchecked JSON values.
    """

    resources = session.get("resources")
    if not isinstance(resources, Mapping):
        return dict(session), {}
    descriptors: dict[str, object] = {}
    split: dict[str, SessionResourceSource] = {}
    for resource_id, entry in resources.items():
        if isinstance(entry, Mapping) and ("encoding" in entry or "data" in entry):
            try:
                content = _embedded_resource_bytes(entry)
            except ValidationError as exc:
                raise ValidationError(f"Canonical resource {resource_id!r} is invalid: {exc}", diagnostic=SESSION_RESOURCES_INVALID) from exc
            modified = entry.get("lastModified", 0)
            descriptors[resource_id] = {
                "kind": entry.get("kind"),
                "name": entry.get("name"),
                "type": entry.get("type"),
                "size": entry.get("size"),
                # A JSON Session may store a fraction of a millisecond; a time
                # it cannot hold is read as 0, as the Web recomputes it.
                "lastModified": (int(modified) if isinstance(modified, (int, float))
                                 and not isinstance(modified, bool) and math.isfinite(modified)
                                 and modified >= 0 else 0),
            }
            split[resource_id] = BytesResourceSource(content)
            continue
        descriptors[resource_id] = entry
        source = (sources or {}).get(resource_id)
        if source is None:
            raise ValidationError(missing_resource_bytes_message(resource_id), diagnostic=SESSION_RESOURCES_INVALID)
        split[resource_id] = source
    return {**session, "resources": descriptors}, split


def _decodable_resource_sources(resources: Mapping[str, object]) -> dict[str, SessionResourceSource]:
    """The sources of the embedded resources whose bytes decode, unchecked against their descriptors."""

    sources: dict[str, SessionResourceSource] = {}
    for resource_id, entry in resources.items():
        content = _embedded_entry_bytes(entry) if isinstance(entry, Mapping) else None
        if content is not None:
            sources[resource_id] = BytesResourceSource(content)
    return sources


def _embedded_entry_bytes(entry: Mapping[str, object]) -> bytes | None:
    encoding = entry.get("encoding")
    data = entry.get("data")
    if encoding in (None, "base64") and isinstance(data, str):
        try:
            return base64.b64decode(data, validate=True)
        except (binascii.Error, ValueError):
            return None
    if encoding == DEPTH_FILE_ENCODING and isinstance(data, Mapping):
        try:
            return decode_depth_payload(data).encode("utf-8")
        except ValidationError:
            return None
    return None


def _embedded_resource_bytes(entry: Mapping[str, object]) -> bytes:
    """The bytes of a resource descriptor, checked against its size and checksum.

    The one check of a declared ``checksum``: the SHA-256 hex digest of the
    bytes, bare or as ``sha256:<hex>``, in any case. Null or empty declares
    none, as in the Web reader (``services/session-resource-backing.js``).
    """

    data = _embedded_entry_bytes(entry)
    if data is None or len(data) != entry.get("size"):
        raise ValidationError("Invalid embedded resource bytes or byte size.", diagnostic=SESSION_RESOURCES_INVALID)
    checksum = entry.get("checksum")
    if checksum not in (None, "") and (
        not isinstance(checksum, str)
        or checksum.strip().lower().removeprefix("sha256:") != hashlib.sha256(data).hexdigest()
    ):
        raise ValidationError("Embedded resource checksum does not match.")
    return data


def _project_web_file_binding(
    resources: SessionResources,
    binding: Any,
    *,
    schema: int | None,
) -> Any:
    """Transport an admitted binding without choosing destination identities.

    Schema None is the existing direct-source metadata-default context.
    Each leaf carries its resource's descriptor and bytes' source, unmodified,
    until assembly (:func:`_attach_current_web_file_bindings`).
    """
    if binding is None:
        return None
    if isinstance(binding, list):
        return [_project_web_file_binding(resources, item, schema=schema) for item in binding]
    if binding.get("kind") == "composite":
        return {
            **binding,
            "components": [
                _project_web_file_binding(resources, part, schema=schema)
                for part in binding["components"]
            ],
        }
    resource_id = binding["resourceId"]
    resource = resources.descriptors.get(resource_id)
    if not isinstance(resource, Mapping):
        raise ValidationError(f"Web file binding references a missing resource: {resource_id}.")
    leaf: SessionResourceFile = {
        "resourceId": resource_id,
        "descriptor": resource,
        "source": resources.source(resource_id),
        "name": binding["name"] if schema == 2 else str(binding.get("name") or resource.get("name") or STORED_FILE_DEFAULT_NAME),
        "type": binding["type"] if schema == 2 else str(binding.get("type") or resource.get("type") or ""),
        "lastModified": (
            binding["lastModified"] if schema == 2
            else int(binding.get("lastModified") or resource.get("lastModified") or 0)
        ),
    }
    return leaf


class _WebLinearRowFields(TypedDict):
    uid: str
    gb: object
    gff: object
    fasta: object
    depth: object
    losat_gencode: object
    definition: str
    record_subtitle: str
    file_definition: str
    file_subtitle: str
    inferred_definition: str
    region_record_id: str
    region_start: object
    region_end: object
    region_reverse: bool
    windows: list[dict[str, object]]


class WebLinearRowBinding(_WebLinearRowFields, total=False):
    """One Linear row binding of a Session 51 (``webFiles.bindings.linearSeqs[i]``), as the Web writes it
    (``WrittenLinearRowBinding`` of ``linearBindings`` in services/session-resources.js): each file slot is a binding
    or null (``add_file``), ``depth`` one or a list (``add_value``).

    ``fileUid`` names the row's File card (OV-3703); a row without one keeps none.
    """

    fileUid: str


# The source field of a request record that names the file of each record file slot (a Linear row's or a File
# card's "gb", "gff", "fasta"), by the record's source kind.
RECORD_SOURCE_SLOT_FIELDS: Mapping[str, Mapping[str, str]] = {
    "genbank": {"gb": "resourceId"},
    "gffFasta": {"gff": "gffResourceId", "fasta": "fastaResourceId"},
    "fasta": {"fasta": "fastaResourceId"},
}


def _web_card_binding(
    sequence: Mapping[str, object],
    add_file: Callable[[object], object],
    add_value: Callable[[object], object],
) -> WebLinearRowBinding:
    """One Linear card's bindings, the card shape the Web writes (``linearBindings`` in services/session-resources.js)."""

    binding: WebLinearRowBinding = {
        "uid": str(sequence.get("uid") or ""),
        "gb": add_file(sequence.get("gb")),
        "gff": add_file(sequence.get("gff")),
        "fasta": add_file(sequence.get("fasta")),
        "depth": add_value(sequence.get("depth")),
        "losat_gencode": sequence.get("losat_gencode", 1),
        "definition": str(sequence.get("definition") or ""),
        "record_subtitle": str(sequence.get("record_subtitle") or ""),
        "file_definition": str(sequence.get("file_definition") or ""),
        "file_subtitle": str(sequence.get("file_subtitle") or ""),
        "inferred_definition": str(sequence.get("inferred_definition") or ""),
        "region_record_id": str(sequence.get("region_record_id") or ""),
        "region_start": sequence.get("region_start"),
        "region_end": sequence.get("region_end"),
        "region_reverse": bool(sequence.get("region_reverse")),
        # The card's window list (several windows, or one across the origin), as the Web writes it.
        "windows": [dict(window) for window in _mapping_list(sequence.get("windows"))],
    }
    file_uid = sequence.get("fileUid")
    if isinstance(file_uid, str) and file_uid:
        binding["fileUid"] = file_uid
    return binding


def _circular_input_bindings(
    files: Mapping[str, object],
    add_file: Callable[[object], Mapping[str, object] | None],
    add_value: Callable[..., object],
) -> dict[str, object]:
    """The Circular input of a Web inventory as bindings: File cards (Session 51,
    and the CLI writer's own mode-scoped payload), or the one input of a Session
    41-50 source, which the move to drawings makes cards of."""

    circular_cards = files.get("circularSources")
    if circular_cards is not None and not isinstance(circular_cards, list):
        raise ValidationError(
            "Web inventory circularSources must be a list.", diagnostic=_SESSION_FIELDS_INVALID
        )
    circular_input: dict[str, object] = (
        {
            "circularSources": [
                CircularSourceCard(
                    uid=str(card.get("uid") or ""),
                    gb=add_file(card.get("gb")),
                    gff=add_file(card.get("gff")),
                    fasta=add_file(card.get("fasta")),
                )
                for card in circular_cards
                if isinstance(card, Mapping)
            ]
        }
        if circular_cards is not None
        else {
            "c_gb": add_value(files.get("c_gb"), composite_allowed=True),
            "c_gff": add_file(files.get("c_gff")),
            "c_fasta": add_file(files.get("c_fasta")),
        }
    )
    if circular_cards is not None and MODE_SCOPED_CIRCULAR_INPUT_SLOTS & set(files):
        raise ValidationError(
            "A Web inventory holds File cards or c_gb, c_gff and c_fasta, not both.", diagnostic=_SESSION_FIELDS_INVALID
        )
    return circular_input


def _attach_current_web_file_bindings(
    payload: dict[str, object],
    files: Mapping[str, object],
    sources: dict[str, SessionResourceSource],
    *,
    named_by: Sequence[Mapping[str, object]] = (),
    drawing_id: str | None = None,
) -> None:
    """Bind the Web files ``files`` to resources of ``payload``, the view of the drawing ``drawing_id``.

    ``sources`` holds the bytes' source of each resource of ``payload``; the
    sources of the resources the bindings add go to it. A file whose entry
    names a resource (``resourceId``: the binding it was read from, or the
    resource its own record or track took in a CLI run) keeps that resource
    by its ID while the bytes are equal, whatever its name
    (:meth:`gbdraw.session_resources.SessionResourceTable.bind_resource`).
    Else it shares a resource of equal bytes only under the name Web Load
    gives that drawing's reference to it in ``payload`` and the Sessions
    ``named_by`` (a Session saved again)
    (:func:`gbdraw.session_migration.held_resource_names`, D-44, D-48, D-53).
    """

    from .session_resources import SessionResourceTable

    resources_value = payload.get("resources")
    if not isinstance(resources_value, dict):
        raise ValidationError("Current session resources must be an object.")
    resources = resources_value
    for resource_id in resources:
        if not isinstance(resource_id, str) or resource_id != resource_id.strip() or not resource_id:
            raise ValidationError("Canonical resource IDs must be unique non-empty strings.")
    table = SessionResourceTable(SessionResources(resources, sources), (payload, *named_by), drawing_id=drawing_id)

    def metadata_of(resource_id: str, metadata: Mapping[str, object]) -> BoundWebFile:
        return {
            "resourceId": resource_id,
            "name": str(metadata.get("name", "file")),
            "type": str(metadata.get("type") or ""),
            "lastModified": metadata.get("lastModified", 0),
        }

    def allocate_file(entry: Mapping[str, object], preferred_id: str, metadata: Mapping[str, object]) -> BoundWebFile:
        if not is_session_resource_descriptor(entry):
            raise ValidationError("Invalid embedded resource bytes or byte size.", diagnostic=SESSION_RESOURCES_INVALID)
        return metadata_of(table.bind(entry, preferred_id=preferred_id), metadata)

    def add_file(value: object) -> BoundWebFile | None:
        if value is None:
            return None
        if not isinstance(value, Mapping) or "components" in value or value.get("kind") == "composite":
            raise ValidationError("Expected an ordinary Web inventory file.")
        if "descriptor" in value:
            if (set(value) != {"descriptor", "source", "resourceId", "name", "type", "lastModified"}
                    or not isinstance(value["descriptor"], Mapping)):
                raise ValidationError("Invalid resource-backed Web inventory file.")
            # The descriptor of a checked document (:func:`_project_web_file_binding`).
            descriptor = cast(SessionContainerResource, value["descriptor"])
            return metadata_of(
                table.bind_resource(
                    descriptor, value["source"], preferred_id=value["resourceId"], name=str(value["name"]),
                ),
                value,
            )
        if "resourceId" in value:
            raise ValidationError("Web inventory source references require a descriptor.")
        return allocate_file(value, "", value)

    def add_value(value: object, *, composite_allowed: bool = False) -> object:
        if isinstance(value, list):
            return [add_value(item) for item in value]
        if isinstance(value, Mapping) and value.get("kind") == "composite":
            if (not composite_allowed
                    or set(value) != {"kind", "components", "name", "type", "lastModified"}
                    or not isinstance(value["components"], list)
                    or len(value["components"]) < 2
                    or any(part is None for part in value["components"])):
                raise ValidationError("Invalid composite Web inventory file.")
            return {**value, "components": [add_file(part) for part in value["components"]]}
        return add_file(value)

    linear_sequences_value = files.get("linearSeqs")
    linear_sequences = (
        linear_sequences_value if isinstance(linear_sequences_value, list) else []
    )
    sequence_bindings = [
        _web_card_binding(sequence, add_file, add_value)
        for sequence in linear_sequences
        if isinstance(sequence, Mapping)
    ]
    comparison_bindings = []
    comparisons_value = files.get("linearComparisons")
    comparisons = comparisons_value if isinstance(comparisons_value, list) else []
    for comparison in comparisons:
        if not isinstance(comparison, Mapping):
            continue
        binding = add_file(comparison.get("file"))
        comparison_id = str(comparison.get("id") or "")
        if comparison_id and binding is not None:
            comparison_bindings.append({"id": comparison_id, "file": binding})

    circular_input = _circular_input_bindings(files, add_file, add_value)
    bindings = {
        "schema": 2,
        **circular_input,
        "c_depth": add_value(files.get("c_depth")),
        "c_conservation_blasts": add_value(
            files.get("c_conservation_blasts")
        ),
        "c_conservation_blasts_source": (
            "losat-cache"
            if files.get("c_conservation_blasts_source") == "losat-cache"
            else None
        ),
        "c_conservation_fastas": add_value(files.get("c_conservation_fastas")),
        "c_conservation_sequence_sources": add_value(
            files.get("c_conservation_sequence_sources")
        ),
        "d_color": add_file(files.get("d_color")),
        "t_color": add_file(files.get("t_color")),
        "blacklist": add_file(files.get("blacklist")),
        "whitelist": add_file(files.get("whitelist")),
        "qualifier_priority": add_file(files.get("qualifier_priority")),
        "linearSeqs": sequence_bindings,
        "linearComparisons": comparison_bindings,
    }
    bound = table.resources()
    resources.update(bound.descriptors)
    sources.update(bound.sources)
    payload["webFiles"] = _with_cli_table_names(
        _rebound_web_files(payload.get("webFiles"), bindings, files, resources), payload
    )


def _with_cli_table_names(web_files: dict[str, object], payload: Mapping[str, object]) -> dict[str, object]:
    """``web_files`` with the name of the file each table option of the payload's command read stored for the table
    the request reads from it (:func:`gbdraw.session_migration.cli_table_file_names`), as Web Generate stores a card
    file's name: a Web Save that binds the File card to another file keeps it. Each is named as its File card in
    ``web_files`` names the file this run read. The file of this run wins."""

    from .session_migration import cli_table_file_names

    if table_names := cli_table_file_names({**payload, "webFiles": web_files}):
        stored = web_files.get("resourceOriginalNames")
        web_files["resourceOriginalNames"] = {**(stored if isinstance(stored, Mapping) else {}), **table_names}
    return web_files


def _rebound_web_files(
    web_files_value: object,
    bindings: dict[str, object],
    files: Mapping[str, object],
    resources: Mapping[str, object],
) -> dict[str, object]:
    """The ``webFiles`` of a payload whose Web files ``files`` were bound to its
    resources as ``bindings``: its source references and original names follow
    the resource IDs the binding gave."""

    web_files = (
        _json_clone(dict(web_files_value))
        if isinstance(web_files_value, Mapping)
        else {}
    )
    web_files.pop("bindings", None)
    metadata_value = web_files.get("linearRecordMetadata")
    if isinstance(metadata_value, list):
        web_files["linearRecordMetadata"] = [
            {
                key: value
                for key, value in metadata.items()
                if key not in {"losatFilename", "losat_filename"}
            }
            if isinstance(metadata, Mapping)
            else metadata
            for metadata in metadata_value
        ]
    resource_aliases: dict[str, str] = {}
    explicit_names: dict[str, str] = {}

    def reference_value(value: object, source: object) -> object:
        if isinstance(value, list):
            parts = source if isinstance(source, list) else []
            return [reference_value(item, parts[index]) for index, item in enumerate(value)]
        if value is None:
            return None
        # A binding that add_file made (BoundWebFile).
        assert isinstance(value, Mapping)
        if isinstance(source, Mapping) and "resourceId" in source:
            resource_aliases[source["resourceId"]] = value["resourceId"]
        explicit_names.setdefault(value["resourceId"], value["name"])
        return value["resourceId"]

    for source_field, binding_field in (
        ("conservationLosatFastaSources", "c_conservation_fastas"),
        ("conservationSequenceSources", "c_conservation_sequence_sources"),
    ):
        if source_field not in web_files:
            continue
        rebound = bindings[binding_field]
        source = files.get(binding_field)
        web_files[source_field] = reference_value(
            rebound if isinstance(rebound, list) else [rebound] if rebound is not None else [],
            source if isinstance(source, list) else [source] if source is not None else [],
        )
    original_names = web_files.get("resourceOriginalNames")
    if isinstance(original_names, Mapping):
        web_files["resourceOriginalNames"] = {
            **{
                resource_aliases.get(str(resource_id), str(resource_id)): name
                for resource_id, name in original_names.items()
                if resource_aliases.get(str(resource_id), str(resource_id)) in resources
            },
            **explicit_names,
        }
    web_files["bindings"] = bindings
    return web_files



def _canonical_session_document(
    canonical_request: DiagramRequest, *, resolved: bool, created_at: datetime
) -> tuple[dict[str, object], dict[str, SessionResourceSource]]:
    """The mode-scoped Session document of a CLI run's canonical request, and the sources of its resources' bytes."""
    from .session import _mode_scoped_document_of_request

    document = _mode_scoped_document_of_request(
        canonical_request, resolved=resolved, created_at=created_at
    )
    return document.to_dict(), dict(document.resources.sources)


def _bind_run_files_to_their_inputs(files: Mapping[str, object], request: object) -> None:
    """Give each input file of a CLI run (:func:`file_resource_entry`, no ``resourceId`` yet) in a record slot or a
    depth track slot of ``files`` the ID of the resource its record or track took in ``request`` (the run's canonical
    request): :func:`_attach_current_web_file_bindings` binds it to that resource by ID, never to another of equal
    name and bytes (review r5b B-1). A File card (``circularSources``) holds the files of the records keyed by its uid,
    and Linear sequence ``i`` those of CLI input ``i`` (:func:`gbdraw.api.record_planning.cli_input_record_key`), by
    record key, as a file of several records expands into one record each (review r6b N-1); ``c_depth[j]`` and
    ``linearSeqs[i].depth[j]`` hold the file of depth track ``j`` (of its record ``i``)."""

    from .api.record_planning import cli_input_record_key
    from .session_migration import record_file_resource_id

    records = request.get("records") if isinstance(request, Mapping) else None
    options = request.get("diagramOptions") if isinstance(request, Mapping) else None
    tracks_value = options.get("depthTracks") if isinstance(options, Mapping) else None
    tracks = tracks_value if isinstance(tracks_value, list) else []

    def track_file(track_index: int, record_index: int) -> str:
        track = tracks[track_index] if track_index < len(tracks) else None
        source = track.get("source") if isinstance(track, Mapping) else None
        if isinstance(source, list):
            source = source[record_index] if record_index < len(source) else None
        resource_id = source.get("resourceId") if isinstance(source, Mapping) else None
        return resource_id if isinstance(resource_id, str) else ""

    def take(entry: object, resource_id: str) -> None:
        if isinstance(entry, dict) and "descriptor" in entry and entry.get("resourceId") == "" and resource_id:
            entry["resourceId"] = resource_id

    def entries(value: object) -> list[object]:
        return value if isinstance(value, list) else []

    for card in entries(files.get("circularSources")):
        if not isinstance(card, Mapping) or not isinstance(card.get("uid"), str):
            continue
        for key in ("gb", "gff", "fasta"):
            take(card.get(key), record_file_resource_id(records, card["uid"], key))
    for track_index, entry in enumerate(entries(files.get("c_depth"))):
        take(entry, track_file(track_index, 0))
    for index, sequence in enumerate(entries(files.get("linearSeqs"))):
        if not isinstance(sequence, Mapping):
            continue
        for key in ("gb", "gff", "fasta"):
            take(sequence.get(key), record_file_resource_id(records, cli_input_record_key(index), key))
        for track_index, entry in enumerate(entries(sequence.get("depth"))):
            take(entry, track_file(track_index, index))


def _write_cli_invocation(payload: dict[str, Any], context: SessionBuildContext) -> None:
    """Write the command line of ``context`` as the Session's ``cliInvocation``; leave none for a command line that is
    not the drawing's settings (``cli_invocation_args`` ``None``)."""

    if context.cli_invocation_args is None:
        payload.pop("cliInvocation", None)
        return
    payload["cliInvocation"] = {
        "schema": 1,
        "mode": context.mode,
        "args": [str(arg) for arg in context.cli_invocation_args],
        "renderFormats": [normalize_format_token(fmt) for fmt in context.render_formats],
        "fileBindings": [_binding_to_json(binding) for binding in context.file_bindings],
        "generatedBy": "gbdraw",
    }


def build_session_json(
    context: SessionBuildContext,
    *,
    svg_results: Sequence[tuple[str, str]],
    embedded_files: Mapping[str, object],
    generated_at: datetime,
    feature_catalog: Mapping[str, object] | None = None,
    losat_cache_entries: Sequence[Mapping[str, object]] | None = None,
    losat_derived_cache_entries: Sequence[Mapping[str, object]] | None = None,
    protein_identity_manifest: Mapping[str, object] | None = None,
    legacy_protein_raw_candidates: Sequence[Mapping[str, object]] | None = None,
    legacy_protein_derived_evidence: Sequence[Mapping[str, object]] | None = None,
    canonical_request: DiagramRequest | None = None,
    _canonical_request_is_resolved: bool = False,
) -> tuple[dict[str, object], dict[str, SessionResourceSource]]:
    """Build a GUI-loadable Session document from a CLI run, and the sources of its resources' bytes."""

    source_version: int | None = None
    if context.source_session is not None:
        validate_session(context.source_session, resource_sources=dict(context.source_resources or {}))
        source_version = int(context.source_session["version"])
        payload: dict[str, Any] = _json_clone(context.source_session)
    else:
        payload = {}

    payload["format"] = SESSION_FORMAT
    # The payload is built in the mode-scoped layout and moved to drawings last.
    payload["version"] = MODE_SCOPED_SESSION_MAX_VERSION
    payload["createdAt"] = generated_at.isoformat()
    if context.output_prefix:
        payload["title"] = Path(str(context.output_prefix)).name
    else:
        payload.setdefault("title", "gbdraw")

    if source_version is not None and source_version < MODE_SCOPED_SESSION_MIN_VERSION:
        from .session_migration import (
            log_session_draft_migration,
            read_request_less_source_features,
        )

        # The migrations read the version of the Session they migrate; the
        # hash rules of a Session 27-30 read its sources again (OV-2043).
        source = {**payload, "version": source_version}
        migration = migrate_session_flat_draft(
            source, source_features=read_request_less_source_features(source)
        )
        log_session_draft_migration(migration, source_version)
        payload = {**migration.session, "version": MODE_SCOPED_SESSION_MAX_VERSION}
    config = payload.get("config")
    if not isinstance(config, dict):
        config = dict(config) if isinstance(config, Mapping) else {}

    ui = payload.get("ui")
    ui = dict(ui) if isinstance(ui, Mapping) else {}
    payload["ui"] = ui
    ui["mode"] = context.mode
    ui.pop("blastSource", None)
    ui.setdefault("zoom", 1)
    ui.setdefault("selectedResultIndex", 0)
    ui.setdefault("canvasPan", {"x": 0, "y": 0})

    payload["files"] = _json_clone(embedded_files)
    payload["results"] = [
        {"name": name or f"Result {index + 1}", "content": content}
        for index, (name, content) in enumerate(svg_results)
    ]
    if context.run_metadata is not None:
        payload["runMetadata"] = _json_clone(context.run_metadata)
    else:
        payload.pop("runMetadata", None)
    editor_state = payload.get("editorState")
    editor_state = (
        dict(editor_state) if isinstance(editor_state, Mapping) else {}
    )
    editor_state["featureCatalog"] = _json_clone(
        feature_catalog
        if feature_catalog is not None
        else {
            "schema": CURRENT_FEATURE_CATALOG_SCHEMA,
            "items": [
                {
                    "resultIndex": index,
                    "resultName": result["name"],
                    "recordKeys": [],
                    "features": [],
                    "biologicalFeatures": [],
                    "orthogroups": [],
                    "annotations": [],
                    "comparisonMatches": [],
                }
                for index, result in enumerate(payload["results"])
            ],
        }
    )
    payload["editorState"] = editor_state

    orthogroup_state = payload.get("orthogroupState")
    orthogroup_state = (
        dict(orthogroup_state)
        if isinstance(orthogroup_state, Mapping)
        else {}
    )
    orthogroup_state.pop("groups", None)
    orthogroup_state.pop("selectedOrthogroupAlignmentFeature", None)
    payload["orthogroupState"] = orthogroup_state
    _write_cli_invocation(payload, context)
    if canonical_request is None:
        raise ValidationError(
            f"A canonical typed request is required to write a version {CURRENT_SESSION_VERSION} session."
        )
    canonical, sources = _canonical_session_document(
        canonical_request, resolved=_canonical_request_is_resolved, created_at=generated_at
    )
    payload["renderRequest"] = canonical["renderRequest"]
    payload["resources"] = canonical["resources"]
    files_value = payload.get("files")
    files_for_web = files_value if isinstance(files_value, Mapping) else {}
    if source_version is not None and source_version < CURRENT_AUTHORITY_SESSION_MIN_VERSION:
        force_web_comparison_draft = (
            isinstance(config.get("linearRecordLayout"), Mapping)
            or isinstance(config.get("linearComparisonPlan"), Mapping)
            or not isinstance(config.get("cliOptions"), Mapping)
        )
        config, files_for_web = migrate_legacy_linear_comparison_draft_for_current_writer(
            config,
            files_for_web,
            force_web_draft=force_web_comparison_draft,
        )
        payload["config"] = config
    if source_version is not None and source_version < MODE_SCOPED_SESSION_MIN_VERSION:
        # The flat draft of an older source goes to the mode slices (Session 46).
        payload = split_draft_into_modes(
            payload,
            committed_mode=context.mode,
            depth_sources=session_depth_source_widths(files_for_web),
            palette_colors=mode_split_palette_colors(payload.get("config")),
        )
    if source_version is not None and source_version < ROW_KEYED_LEGEND_SESSION_MIN_VERSION:
        payload, _outcomes = session_legend_edits_by_row_key(payload)
    # The names the run's files were given as, where they are stored under others; the bindings name the files.
    _bind_run_files_to_their_inputs(files_for_web, canonical["renderRequest"])
    _attach_current_web_file_bindings(payload, files_for_web, sources, named_by=(canonical,))
    payload.pop("files", None)
    normalize_current_session_artifacts(
        payload,
        losat_cache_entries=losat_cache_entries,
        losat_derived_cache_entries=losat_derived_cache_entries,
        protein_identity_manifest=protein_identity_manifest,
        legacy_protein_raw_candidates=legacy_protein_raw_candidates,
        legacy_protein_derived_evidence=legacy_protein_derived_evidence,
    )
    # One check, of the Session 51 returned (OV-1815): the mode-scoped payload
    # is this builder's own and moves unchecked.
    drawings, _source_facts, _rule_row_rekeys = drawings_document_of_mode_scoped(payload, legend_rows="document")
    sources = {resource_id: sources[resource_id] for resource_id in drawings["resources"]}
    validate_session(drawings, resource_sources=sources)
    return dict(drawings), sources


def drawings_document_of_mode_scoped(
    data: Mapping[str, object],
    *,
    stored_result_modes: frozenset[str] = frozenset(),
    type_colors_of: SliceTypeColors = NO_SAVED_TYPE_COLORS,
    legend_rows: LegendRowSource,
) -> tuple[GbdrawSession51, ModeScopedSourceFacts, list[LegendRuleRowRekey]]:
    """A Session 46-50 as the current Session: its move to drawings
    (:func:`gbdraw.session_drawings.drawings_document_from_mode_scoped`, which only restructures the document, as its
    Web twin does), then each catalog promoted from schema 5, which stored the sequences, to the current schema, which
    holds none (D5). ``type_colors_of`` gives each slice's drawn type colors to the move's rule-row reading, whose
    moves come back as the third item; ``legend_rows`` names where that reading takes the Legend row lists
    (``LegendRowSource``)."""

    from .session_drawings import drawings_document_from_mode_scoped
    from .web_support.feature_catalog import promote_legacy_feature_catalog

    document, facts, rule_row_rekeys = drawings_document_from_mode_scoped(
        data, stored_result_modes=stored_result_modes, type_colors_of=type_colors_of, legend_rows=legend_rows
    )
    drawings = document.get("drawings")
    for drawing in drawings if isinstance(drawings, list) else ():
        editor = drawing.get("editorState") if isinstance(drawing, dict) else None
        if not isinstance(editor, dict):
            continue
        catalog = editor.get("featureCatalog")
        if isinstance(catalog, Mapping) and catalog.get("schema") == SEQUENCE_FEATURE_CATALOG_SCHEMA:
            editor["featureCatalog"] = promote_legacy_feature_catalog(catalog)
    return document, facts, rule_row_rekeys


JSON_SESSION_OUTPUT_SUFFIXES = (".json", ".json.gz")


def refuse_json_session_output(path: str | Path) -> None:
    """Refuse a Session output name that says JSON: a Session is written as a Session file only."""

    if str(path).lower().endswith(JSON_SESSION_OUTPUT_SUFFIXES):
        raise ValidationError(
            "A Session is saved as a .gbdraw file. Use a name that ends with .gbdraw, "
            f"not .json or .json.gz: {path}"
        )


def _write_validated_session_file(
    path: str | Path,
    expanded_payload: Mapping[str, object],
    sources: Mapping[str, SessionResourceSource],
    *,
    overwrite: bool,
) -> None:
    """Write a Session 51 that ``validate_session`` already accepted as the Session file ``path``.

    Only writers whose payload cannot have changed since its validation call
    this: a ``SessionDocument`` (validated when it was built) and the CLI
    sidecar, which writes what ``build_session_json`` returned. Each
    resource's bytes go to its entry, read from its source in ``sources``.
    """

    refuse_json_session_output(path)
    serialized_payload = compact_session_feature_catalog(expanded_payload)
    if serialized_payload.get("version") != CURRENT_SESSION_VERSION:
        raise ValidationError(f"A Session file holds a Session version {CURRENT_SESSION_VERSION}.", diagnostic=SESSION_RESOURCES_INVALID)
    resources = serialized_payload.get("resources", {})
    write_session_container(
        serialized_payload,
        {resource_id: SessionResources(resources, sources).source(resource_id) for resource_id in resources},
        path,
        overwrite=overwrite,
    )


def get_session_slot(session: Mapping[str, Any], slot: str) -> Any:
    """Resolve a slot path such as files.linearSeqs[0].gb inside a session."""

    current: Any = session
    for part in _parse_slot(slot):
        if isinstance(part, int):
            if not isinstance(current, Sequence) or isinstance(current, (str, bytes, bytearray)):
                raise ValidationError(f"Session file binding slot is not a list: {slot}")
            if part < 0 or part >= len(current):
                raise ValidationError(f"Session file binding slot index is out of range: {slot}")
            current = current[part]
        else:
            if not isinstance(current, Mapping) or part not in current:
                raise ValidationError(f"Session file binding slot is missing: {slot}")
            current = current[part]
    return current


@dataclass(frozen=True)
class RetiredCliOption:
    """One retired CLI flag (design D4).

    Fresh runs reject the flag and name ``replacement``. Legacy session argv
    is rewritten before replay: ``renamed_to`` keeps the value, and
    ``value_rewrites`` replaces flag and value with zero or more tokens. A flag
    with neither has no legacy rewrite.
    """

    option: str
    modes: tuple[Literal["circular", "linear"], ...]
    replacement: str
    renamed_to: str | None = None
    value_rewrites: Mapping[str, tuple[str, ...]] | None = None
    # argparse nargs of the retired flag, so a fresh run reports the flag
    # itself rather than its extra values. A rename keeps every value.
    nargs: str | None = None

    def rewrite(self, value: str) -> tuple[str, ...] | None:
        if self.renamed_to is not None:
            return (self.renamed_to, value)
        if self.value_rewrites is not None:
            return self.value_rewrites.get(str(value).strip().lower())
        return None

    def message(self, value: object = None) -> str:
        replacement = self.replacement
        if self.value_rewrites is not None and isinstance(value, str):
            tokens = self.value_rewrites.get(value.strip().lower())
            if tokens is not None:
                replacement = (
                    "use " + " ".join(tokens)
                    if tokens
                    else "omit it (no protein comparison)"
                )
        return f"{self.option} was retired; {replacement}."


def _losatp_mode_rewrites() -> dict[str, tuple[str, ...]]:
    from gbdraw.api.options import LOSATP_MODE_WIRE

    rewrites: dict[str, tuple[str, ...]] = {"none": ()}
    for typed_mode, wire_mode in LOSATP_MODE_WIRE.items():
        if typed_mode != "none":
            rewrites[wire_mode] = ("--losat", "losatp", "--losatp_mode", typed_mode)
    return rewrites


# The one old -> new table for retired CLI flags (design 3.5). Both the
# fresh-run rejection and the legacy session argv rewrite read it.
RETIRED_CLI_OPTIONS: Mapping[str, RetiredCliOption] = {
    item.option: item
    for item in (
        RetiredCliOption(
            "--protein_blastp_mode",
            ("linear",),
            "use --losat losatp --losatp_mode {similarity_groups,collinear,pairwise}",
            value_rewrites=_losatp_mode_rewrites(),
        ),
        RetiredCliOption("--losatp_bin", ("linear",), "use --losat_bin", "--losat_bin"),
        RetiredCliOption(
            "--ncbi_blastp_bin", ("linear",), "use --ncbi_blast_bin", "--ncbi_blast_bin"
        ),
        RetiredCliOption(
            "--losatp_threads", ("linear",), "use --losat_threads", "--losat_threads"
        ),
        RetiredCliOption(
            "--protein_blastp_max_hits",
            ("linear",),
            "use --losatp_max_hits",
            "--losatp_max_hits",
        ),
        RetiredCliOption(
            "--protein_blastp_candidate_limit",
            ("linear",),
            "use --losatp_max_target_seqs",
            "--losatp_max_target_seqs",
        ),
        RetiredCliOption(
            "--align_orthogroup_feature",
            ("linear",),
            "use --similarity_alignment_feature",
            "--similarity_alignment_feature",
        ),
        RetiredCliOption(
            "--protein_blastp_output",
            ("linear",),
            "use --losat_output_dir DIR, which writes DIR/losatp.raw.tsv",
        ),
        RetiredCliOption(
            "--conservation_fasta",
            ("circular",),
            "use --conservation_sequence (FASTA, GenBank, or DDBJ)",
            "--conservation_sequence",
            nargs="+",
        ),
    )
}


def _canonicalize_legacy_session_cli_args(
    args: Sequence[str],
    *,
    mode: Literal["circular", "linear"],
) -> tuple[list[str], dict[int, int]]:
    replacements = {
        "--depth": "--depth_track",
        "--depth_tick_interval": "--depth_large_tick_interval",
        "--gc_content_tick_interval": "--gc_content_large_tick_interval",
        "--feature_table": "--feature_visibility_table",
        "--annotation-table": "--annotation_table",
        "--losatp-bin": "--losatp_bin",
        "--ncbi-blastp-bin": "--ncbi_blastp_bin",
        "--losatp-threads": "--losatp_threads",
        "--protein-blastp-mode": "--protein_blastp_mode",
        "--protein-blastp-max-hits": "--protein_blastp_max_hits",
        "--protein-blastp-candidate-limit": "--protein_blastp_candidate_limit",
        "--align-orthogroup-feature": "--align_orthogroup_feature",
        "--collinear-unit-mode": "--collinear_unit_mode",
        "--collinear-search-scope": "--collinear_search_scope",
        "--collinear-min-anchors": "--collinear_min_anchors",
        "--collinear_max_gene_gap": "--collinear_max_unit_gap",
        "--collinear-max-unit-gap": "--collinear_max_unit_gap",
        "--collinear-max-gene-gap": "--collinear_max_unit_gap",
        "--collinear-max-diagonal-drift": "--collinear_max_diagonal_drift",
        "--collinear-max-conflicts-in-merge-gap": "--collinear_max_conflicts_in_merge_gap",
        "--collinear-max-paralog-links-per-orthogroup": (
            "--collinear_max_paralog_links_per_orthogroup"
        ),
        "--collinear-color-mode": "--collinear_color_mode",
        "--keep-definition-left-aligned": "--keep_definition_left_aligned",
        "--pairwise-match-style": "--pairwise_match_style",
        "--definition-line-style": "--definition_line_style",
        "--record-subtitle": "--record_subtitle",
        "--circular-track-slot": "--circular_track_slot",
    }
    if mode == "circular":
        replacements.update(
            {
                "--suppress_gc": "--no-gc",
                "--suppress_skew": "--no-skew",
            }
        )
    else:
        replacements.update(
            {
                "--show_gc": "--gc",
                "--show_skew": "--skew",
            }
        )

    canonical_args: list[str] = []
    source_to_canonical_index: dict[int, int] = {}

    def extend(option_index: int, value_index: int, tokens: Sequence[str]) -> None:
        if not tokens:
            return
        source_to_canonical_index[option_index] = len(canonical_args)
        source_to_canonical_index[value_index] = len(canonical_args) + len(tokens) - 1
        canonical_args.extend(tokens)

    pending_retired: tuple[RetiredCliOption, int] | None = None
    for source_index, raw_token in enumerate(args):
        token = str(raw_token)
        if pending_retired is not None:
            retired, option_index = pending_retired
            pending_retired = None
            rewritten = retired.rewrite(token)
            extend(
                option_index,
                source_index,
                (retired.option, token) if rewritten is None else rewritten,
            )
            continue
        if token == "--show_depth":
            continue
        option, separator, inline_value = (
            token.partition("=")
            if token.startswith("--")
            else (token, "", "")
        )
        option = replacements.get(option, option)
        retired_option = RETIRED_CLI_OPTIONS.get(option)
        if retired_option is not None and mode in retired_option.modes:
            if not separator:
                pending_retired = (retired_option, source_index)
                continue
            rewritten = retired_option.rewrite(inline_value)
            if rewritten is None:
                rewritten = (f"{option}={inline_value}",)
            elif retired_option.renamed_to is not None:
                rewritten = (f"{retired_option.renamed_to}={inline_value}",)
            extend(source_index, source_index, rewritten)
            continue
        if separator:
            if mode == "circular" and option == "--circular_track_slot":
                inline_value = _migrate_legacy_circular_track_slot_spec(inline_value)
            if option == "--multi_record_size_mode":
                inline_value = LEGACY_MULTI_RECORD_SIZE_MODE_RENAMES.get(inline_value, inline_value)
            elif mode == "linear" and option == "--label_placement":
                inline_value = {
                    "on_feature": "above_feature",
                }.get(inline_value, inline_value)
            elif mode == "linear" and option == "--track_layout":
                inline_value = {
                    "spreadout": "above",
                    "tuckin": "below",
                }.get(inline_value, inline_value)
            token = f"{option}={inline_value}"
        else:
            token = option
            if canonical_args:
                previous_option = canonical_args[-1].partition("=")[0]
                if previous_option == "--multi_record_size_mode" and token in LEGACY_MULTI_RECORD_SIZE_MODE_RENAMES:
                    token = LEGACY_MULTI_RECORD_SIZE_MODE_RENAMES[token]
                elif (
                    mode == "linear"
                    and previous_option == "--label_placement"
                    and token == "on_feature"
                ):
                    token = "above_feature"
                elif mode == "linear" and previous_option == "--track_layout":
                    token = {"spreadout": "above", "tuckin": "below"}.get(token, token)
                elif mode == "circular" and previous_option == "--circular_track_slot":
                    token = _migrate_legacy_circular_track_slot_spec(token)
        source_to_canonical_index[source_index] = len(canonical_args)
        canonical_args.append(token)
    if pending_retired is not None:
        retired, option_index = pending_retired
        source_to_canonical_index[option_index] = len(canonical_args)
        canonical_args.append(retired.option)
    return canonical_args, source_to_canonical_index


def canonicalize_cli_invocation(
    args: Sequence[str],
    file_bindings: Sequence[SessionFileBinding],
    *,
    mode: Literal["circular", "linear"],
) -> tuple[list[str], list[SessionFileBinding]]:
    """Rewrite retired CLI flags in a recorded invocation and remap its bindings.

    Legacy session replay and the Gallery session refresh both use this, so a
    recorded ``cliInvocation`` reaches the current flag names the same way.
    """

    canonical_args, index_map = _canonicalize_legacy_session_cli_args(args, mode=mode)
    remapped: list[SessionFileBinding] = []
    for binding in file_bindings:
        if binding.argIndex not in index_map:
            raise ValidationError(
                "cliInvocation.fileBindings cannot reference a removed legacy CLI flag."
            )
        remapped.append(
            SessionFileBinding(
                argIndex=index_map[binding.argIndex],
                slot=binding.slot,
                name=binding.name,
            )
        )
    return canonical_args, remapped


def _keep_recorded_collinear_inference(args: list[str]) -> list[str]:
    """A recorded Collinear command without the inference flag ran with inference on.

    The CLI default became off; the replay keeps what the command drew.
    """

    if any(arg.split("=", 1)[0] == "--collinear_infer_orthogroups" for arg in args):
        return args
    collinear = any(
        arg == "--losatp_mode=collinear"
        or (arg == "--losatp_mode" and index + 1 < len(args) and args[index + 1] == "collinear")
        for index, arg in enumerate(args)
    )
    return [*args, "--collinear_infer_orthogroups", "on"] if collinear else args


def _session_cli_invocation_to_args(
    session: Mapping[str, Any],
    *,
    cli_invocation: Mapping[str, Any],
    mode: Literal["circular", "linear"],
    temp_dir: Path,
    output_override: str | None,
    format_override: str | None,
) -> SessionRunSpec:
    if cli_invocation.get("schema") != 1:
        raise ValidationError("Unsupported cliInvocation schema.")
    invocation_mode = cli_invocation.get("mode")
    if invocation_mode != mode:
        raise ValidationError(
            f"Session cliInvocation mode is {invocation_mode!r}; expected {mode!r}."
        )
    raw_args = cli_invocation.get("args")
    if not isinstance(raw_args, list) or not all(isinstance(arg, str) for arg in raw_args):
        raise ValidationError("Session cliInvocation args must be a string array.")

    invocation_args = [str(arg) for arg in raw_args]
    run_args = list(invocation_args)
    file_bindings = _normalize_file_bindings(cli_invocation.get("fileBindings"))
    for binding in file_bindings:
        if binding.argIndex < 0 or binding.argIndex >= len(run_args):
            raise ValidationError(
                f"cliInvocation.fileBindings argIndex {binding.argIndex} is out of range."
            )
        entry = get_session_slot(session, binding.slot)
        materialized = materialize_embedded_file(
            entry,
            temp_dir=temp_dir,
            role=f"arg{binding.argIndex}",
        )
        run_args[binding.argIndex] = str(materialized)

    session_version = int(session.get("version", 0))
    migrate_legacy_cli = session_version < CURRENT_AUTHORITY_SESSION_MIN_VERSION
    table_file_names = _restore_cli_table_paths(
        session,
        run_args,
        temp_dir=temp_dir,
        migrate_legacy_cli=migrate_legacy_cli,
    )

    if migrate_legacy_cli:
        run_args, _ = _canonicalize_legacy_session_cli_args(run_args, mode=mode)
        invocation_args, file_bindings = canonicalize_cli_invocation(
            invocation_args,
            file_bindings,
            mode=mode,
        )

    run_args = _keep_recorded_collinear_inference(run_args)
    run_args = _apply_option_override(run_args, "-o", "--output", output_override)
    run_args = _apply_option_override(run_args, "-f", "--format", format_override)
    invocation_args = _apply_option_override(invocation_args, "-o", "--output", output_override)
    invocation_args = _apply_option_override(invocation_args, "-f", "--format", format_override)
    run_args = migrate_legacy_repeat_feature_shape_args(
        run_args,
        session_version=session_version,
    )
    invocation_args = migrate_legacy_repeat_feature_shape_args(
        invocation_args,
        session_version=session_version,
    )

    return SessionRunSpec(
        mode=mode,
        args=tuple(run_args),
        source_session=session,
        cli_invocation_args=tuple(invocation_args),
        file_bindings=tuple(file_bindings),
        table_file_names=table_file_names,
    )


def _gui_session_to_cli_args(
    session: Mapping[str, Any],
    *,
    mode: Literal["circular", "linear"],
    temp_dir: Path,
    output_override: str | None,
    format_override: str | None,
) -> SessionRunSpec:
    config = session.get("config")
    if not isinstance(config, Mapping):
        raise ValidationError("GUI session config is required when cliInvocation is absent.")
    files = session.get("files")
    if not isinstance(files, Mapping):
        raise ValidationError("GUI session files are required.")
    ui = session.get("ui")
    if not isinstance(ui, Mapping):
        ui = {}
    form_value = config.get("form")
    form = form_value if isinstance(form_value, Mapping) else {}
    adv_value = config.get("adv")
    adv = dict(adv_value) if isinstance(adv_value, Mapping) else {}
    # A stored font size <= 0 replays as Auto (no option), as Web Load reads it (OV-1282).
    for key in [key for key in adv if str(key).endswith("font_size")]:
        adv[key] = read_stored_font_size(adv[key], path=f"config.adv.{key}")
    if int(session.get("version", 0)) <= 30:
        effective_features = adv.get("features")
        if not isinstance(effective_features, list):
            effective_features = list(LEGACY_FEATURE_TYPES)
        legacy_shapes = [item for item in LEGACY_FEATURE_SHAPES.items() if item[0] in effective_features]
        if legacy_shapes:
            feature_shapes = dict(adv.get("feature_shapes") or {})
            for feature_type, shape in legacy_shapes:
                feature_shapes.setdefault(feature_type, shape)
            adv["feature_shapes"] = feature_shapes

    run_args: list[str] = []
    invocation_args: list[str] = []
    bindings: list[SessionFileBinding] = []

    output_prefix = output_override or _string_or_none(form.get("prefix"))
    if output_prefix:
        _append_pair(run_args, invocation_args, "-o", output_prefix)
    _append_pair(run_args, invocation_args, "-f", format_override or "svg")
    _append_common_gui_args(run_args, invocation_args, form=form, adv=adv)
    _append_gui_color_args(run_args, invocation_args, session=session, temp_dir=temp_dir)

    if mode == "circular":
        _append_circular_gui_args(
            run_args,
            invocation_args,
            bindings,
            session=session,
            files=files,
            ui=ui,
            form=form,
            adv=adv,
            temp_dir=temp_dir,
        )
    else:
        _append_linear_gui_args(
            run_args,
            invocation_args,
            bindings,
            session=session,
            files=files,
            ui=ui,
            config=config,
            form=form,
            adv=adv,
            temp_dir=temp_dir,
        )

    return SessionRunSpec(
        mode=mode,
        args=tuple(run_args),
        source_session=session,
        cli_invocation_args=tuple(invocation_args),
        file_bindings=tuple(bindings),
    )


def _restore_cli_table_paths(
    session: Mapping[str, Any],
    run_args: list[str],
    *,
    temp_dir: Path,
    migrate_legacy_cli: bool = False,
) -> dict[str, str]:
    """Materialize the files each of ``files.cliTables`` names and rewrite its cells to them.

    Returns, by the path the table reader resolves each rewritten cell to, the name the Session gave the file
    (OV-4438): the copy is named '<slot>-<file>'.
    """

    names: dict[str, str] = {}
    files = session.get("files")
    if not isinstance(files, Mapping):
        return names
    cli_tables = files.get("cliTables")
    if not isinstance(cli_tables, list):
        return names

    for table_entry in cli_tables:
        if not isinstance(table_entry, Mapping):
            continue
        try:
            arg_index = int(cast(Any, table_entry.get("argIndex")))
        except (TypeError, ValueError) as exc:
            raise ValidationError("files.cliTables argIndex must be an integer.") from exc
        if arg_index < 0 or arg_index >= len(run_args):
            raise ValidationError("files.cliTables argIndex is out of range.")

        table_path = Path(str(run_args[arg_index]))
        if not table_path.is_file():
            table_slot = str(table_entry.get("slot") or "").strip()
            if not table_slot:
                raise ValidationError("files.cliTables slot is required.")
            table_file_entry = get_session_slot(session, table_slot)
            table_path = materialize_embedded_file(
                table_file_entry,
                temp_dir=temp_dir,
                role=f"arg{arg_index}",
            )
            run_args[arg_index] = str(table_path)

        table_kind = str(table_entry.get("kind") or "").strip()
        preceding_option = (
            str(run_args[arg_index - 1]) if arg_index > 0 else ""
        )
        if (
            migrate_legacy_cli
            and (
                table_kind == "circular_track"
                or preceding_option == "--circular_track_table"
            )
        ):
            _migrate_legacy_circular_track_table(table_path)

        dependencies = table_entry.get("dependencies")
        if not isinstance(dependencies, list) or not dependencies:
            continue
        # A cell's files in the order the writer listed them: one, or the
        # ``;`` separated files of a ring's comparison genome.
        replacements: dict[tuple[int, str], list[str]] = {}
        for dependency in dependencies:
            if not isinstance(dependency, Mapping):
                continue
            try:
                row_index = int(cast(Any, dependency.get("rowIndex")))
            except (TypeError, ValueError) as exc:
                raise ValidationError("files.cliTables dependencies rowIndex must be an integer.") from exc
            column = str(dependency.get("column") or "").strip()
            slot = str(dependency.get("slot") or "").strip()
            if not column or not slot:
                raise ValidationError("files.cliTables dependency entries require column and slot.")
            dependency_entry = get_session_slot(session, slot)
            materialized = materialize_embedded_file(
                dependency_entry,
                temp_dir=temp_dir,
                role=slot.replace(".", "_").replace("[", "_").replace("]", ""),
            )
            cell = _relative_path_for_table(materialized, table_path.parent)
            replacements.setdefault((row_index, column), []).append(cell)
            names[source_path_key(resolve_table_path(table_path, cell))] = stored_file_name(dependency_entry)
        if replacements:
            _rewrite_tsv_path_cells(table_path, replacements)
    return names


def _relative_path_for_table(path: Path, table_dir: Path) -> str:
    try:
        return os.path.relpath(str(path), str(table_dir))
    except ValueError:
        return str(path)


def _read_restored_tsv_rows(table_path: Path, what: str) -> list[list[str]]:
    """The rows of a restored CLI table, read through the gzip-aware input reader.

    A gzip table reads as the plain one, under ``MAX_EXPANDED_INPUT_BYTES``, whose
    refusal names the file; the rewrite after it writes the plain table.
    """

    try:
        with open_input_text(table_path, encoding="utf-8-sig", newline="") as handle:
            return list(csv.reader(handle, delimiter="\t"))
    except (OSError, UnicodeError, *GZIP_ERRORS) as exc:
        raise ValidationError(f"Could not read restored {what}: {table_path}") from exc


def _rewrite_tsv_path_cells(
    table_path: Path,
    replacements: Mapping[tuple[int, str], Sequence[str]],
) -> None:
    rows = _read_restored_tsv_rows(table_path, "TSV table")

    header: list[str] | None = None
    output_rows: list[list[str]] = []
    data_row_index = 0
    for cells in rows:
        if not cells or all(str(cell).strip() == "" for cell in cells):
            continue
        if header is None:
            header = [str(cell).strip() for cell in cells]
            output_rows.append(header)
            continue
        values = [str(cell) for cell in cells]
        while len(values) < len(header):
            values.append("")
        for (target_row_index, column), replacement in replacements.items():
            if target_row_index != data_row_index or column not in header:
                continue
            values[header.index(column)] = COMPARISON_SEQUENCE_SEPARATOR.join(replacement)
        output_rows.append(values[: len(header)])
        data_row_index += 1

    if header is None:
        raise ValidationError(f"Restored TSV table has no header row: {table_path}")
    try:
        with table_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerows(output_rows)
    except OSError as exc:
        raise ValidationError(f"Could not rewrite restored TSV table: {table_path}") from exc


def _migrate_legacy_circular_track_table(table_path: Path) -> None:
    """Move a persisted Circular table's spacing column to reader-only params."""

    rows = _read_restored_tsv_rows(table_path, "Circular track table")
    if not rows:
        return

    header_index = next(
        (
            index
            for index, cells in enumerate(rows)
            if cells and any(str(cell).strip() for cell in cells)
        ),
        None,
    )
    if header_index is None:
        return
    header = [str(cell).strip() for cell in rows[header_index]]
    if "spacing" not in header:
        return

    spacing_index = header.index("spacing")
    if "params" not in header:
        header.append("params")
    params_index = header.index("params")
    migrated_rows: list[list[str]] = []
    for index, cells in enumerate(rows):
        if index < header_index:
            migrated_rows.append([str(cell) for cell in cells])
            continue
        if index == header_index:
            migrated_rows.append(
                [column for column in header if column != "spacing"]
            )
            continue
        values = [str(cell) for cell in cells]
        while len(values) < len(header):
            values.append("")
        values = values[: len(header)]
        spacing = values[spacing_index].strip()
        if spacing:
            legacy_param = f"{_LEGACY_SPACING_PARAM}={spacing}"
            existing_params = values[params_index].strip()
            values[params_index] = (
                f"{existing_params},{legacy_param}"
                if existing_params
                else legacy_param
            )
        migrated_rows.append(
            [
                value
                for column, value in zip(header, values, strict=True)
                if column != "spacing"
            ]
        )
    try:
        with table_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerows(migrated_rows)
    except OSError as exc:
        raise ValidationError(
            f"Could not migrate restored Circular track table: {table_path}"
        ) from exc


def _append_common_gui_args(
    run_args: list[str],
    invocation_args: list[str],
    *,
    form: Mapping[str, Any],
    adv: Mapping[str, Any],
) -> None:
    if _string_or_none(form.get("species")):
        _append_pair(run_args, invocation_args, "--species", str(form.get("species")))
    if _string_or_none(form.get("strain")):
        _append_pair(run_args, invocation_args, "--strain", str(form.get("strain")))
    if form.get("separate_strands") is True:
        _append_flag(run_args, invocation_args, "--separate_strands")
    if form.get("show_scale") is False:
        _append_flag(run_args, invocation_args, "--hide_scale")
    # The figure size as the drawing's form holds it ("180mm"); empty and "auto" are Auto, which writes no flag.
    for key, option in (("figure_width", "--figure_width"), ("figure_height", "--figure_height")):
        length = _string_or_none(form.get(key))
        if length and length.strip().lower() != "auto":
            _append_pair(run_args, invocation_args, option, length)
    features = adv.get("features")
    if isinstance(features, list) and features:
        _append_pair(run_args, invocation_args, "-k", ",".join(str(item) for item in features if item))
    feature_shapes = adv.get("feature_shapes")
    if isinstance(feature_shapes, Mapping):
        for feature_type, rendering in feature_shapes.items():
            _append_pair(
                run_args,
                invocation_args,
                "--feature_shape",
                f"{str(feature_type).strip()}={str(rendering).strip().lower()}",
            )
    for key, option in (
        ("window_size", "--window"),
        ("step_size", "--step"),
        ("nt", "--nt"),
        ("def_font_size", "--definition_font_size"),
        ("label_font_size", "--label_font_size"),
        ("arrow_head_length_ratio", "--arrow_head_length_ratio"),
        ("arrow_shaft_width_ratio", "--arrow_shaft_width_ratio"),
        ("block_stroke_width", "--block_stroke_width"),
        ("block_stroke_color", "--block_stroke_color"),
        ("line_stroke_width", "--line_stroke_width"),
        ("line_stroke_color", "--line_stroke_color"),
        ("axis_stroke_width", "--axis_stroke_width"),
        ("axis_stroke_color", "--axis_stroke_color"),
        ("legend_box_size", "--legend_box_size"),
        ("legend_font_size", "--legend_font_size"),
        ("scale_interval", "--scale_interval"),
        ("font_family", "--font_family"),
    ):
        value = adv.get(key)
        if value not in (None, "", False):
            _append_pair(run_args, invocation_args, option, str(value))
    if adv.get("resolve_overlaps") is True:
        _append_flag(run_args, invocation_args, "--resolve_overlaps")
    if adv.get("gc_content_mode") == "percent":
        _append_pair(run_args, invocation_args, "--gc_content_mode", "percent")
        for key, option in (
            ("gc_content_min_percent", "--gc_content_min_percent"),
            ("gc_content_max_percent", "--gc_content_max_percent"),
            ("gc_content_tick_interval", "--gc_content_large_tick_interval"),
            ("gc_content_small_tick_interval", "--gc_content_small_tick_interval"),
            ("gc_content_tick_font_size", "--gc_content_tick_font_size"),
        ):
            value = adv.get(key)
            if value not in (None, "", False):
                _append_pair(run_args, invocation_args, option, str(value))
        if adv.get("gc_content_show_axis") is False:
            _append_flag(run_args, invocation_args, "--hide_gc_content_axis")
        if adv.get("gc_content_show_ticks") is False:
            _append_flag(run_args, invocation_args, "--hide_gc_content_ticks")
    # A draft without an axis label style drew numbered ticks (D-24); the CLI draws the range label by default.
    for shown, key, option in (
        (form.get("show_depth") is True, "depth_axis_labels", "--depth_axis_labels"),
        (adv.get("gc_content_mode") == "percent", "gc_content_axis_labels", "--gc_content_axis_labels"),
    ):
        if shown:
            _append_pair(run_args, invocation_args, option, str(adv.get(key) or LEGACY_SCALAR_AXIS_LABELS))


def _gui_color_table_cell(value: object) -> str:
    """One cell of a replay color table: tabs and line breaks read as a space."""

    return re.sub(r"[\t\r\n]+", " ", _js_string(value)).strip()


def _gui_paint_cell(value: object) -> str:
    """The color cell of a replay color table, read as Web Load reads a Session paint (``readCommittedPaint``):
    without the spaces JavaScript's trim takes around it, then without those the table's check takes."""

    return _gui_color_table_cell(_js_text(value))


def _append_gui_color_args(
    run_args: list[str],
    invocation_args: list[str],
    *,
    session: Mapping[str, Any],
    temp_dir: Path,
) -> None:
    """Pass a Session 27-30's draft colors: ``-p``, ``-d`` and ``-t`` (OV-2055, Owner R17-22).

    The draft is read as Web Load reads it before a Generate: after the
    Session's draft migrations (:func:`migrate_session_flat_draft`, whose
    ``hash`` rules take their source hashes, with the sources read again when
    a rule needs drawn hashes) and with ``colorsAreOverrides`` resolved over
    the palette (:func:`mode_split_palette_colors`). The palette goes as
    ``-p``, every draft color as a ``-d`` row (a row equal to the palette's
    color draws the same), and each specific color rule with its feature
    type, qualifier, value and color as a ``-t`` row, in the CLI's table
    formats. The files are named as the Web Generate names them.
    """

    from .session_migration import read_request_less_source_features

    migrated = migrate_session_flat_draft(session, source_features=read_request_less_source_features(session))
    config = migrated.session.get("config")
    if not isinstance(config, Mapping):
        return
    config = _with_resolved_override_colors(config, mode_split_palette_colors(config))
    palette = current_palette_name(_js_text(config.get("palette")))
    if palette and palette != "default" and palette in packaged_color_palettes():
        _append_pair(run_args, invocation_args, "-p", palette)
    colors = config.get("colors")
    # Web Load reads a color JavaScript calls false (0, false) as no color (normalizeColorMap), so its type keeps the
    # palette color.
    color_rows = [
        [_gui_color_table_cell(key), _gui_paint_cell(color if _js_truthy(color) else "")]
        for key, color in (colors.items() if isinstance(colors, Mapping) else ())
    ]
    rules = config.get("rules")
    # Web Load reads a rule color JavaScript calls false as black (readColorRules).
    rule_rows = [
        [_gui_color_table_cell(rule.get(field)) for field in ("feat", "qual", "val")]
        + [
            _gui_paint_cell(rule.get("color") if _js_truthy(rule.get("color")) else "#000000"),
            _gui_color_table_cell(rule.get("cap")),
        ]
        for rule in (rules if isinstance(rules, list) else ())
        if isinstance(rule, Mapping)
    ]
    for option, name, rows, required in (
        ("-d", "default-colors.tsv", color_rows, 2),
        ("-t", "specific-colors.tsv", rule_rows, 4),
    ):
        rows = [row for row in rows if all(row[:required])]
        if not rows:
            continue
        path = temp_dir / f"session-{name}"
        path.write_text("".join("\t".join(row) + "\n" for row in rows), encoding="utf-8")
        run_args.extend([option, str(path)])
        invocation_args.extend([option, name])


def _append_gui_plot_title_args(
    run_args: list[str],
    invocation_args: list[str],
    *,
    form: Mapping[str, Any],
    adv: Mapping[str, Any],
    positions: frozenset[str] | None,
) -> None:
    """The draft's plot title, its position (one of ``positions``, if given) and font size."""

    plot_title = _string_or_none(form.get("plot_title"))
    if plot_title:
        _append_pair(run_args, invocation_args, "--plot_title", plot_title)
    position = _string_or_none(adv.get("plot_title_position"))
    if position and (positions is None or position in positions):
        _append_pair(run_args, invocation_args, "--plot_title_position", position)
    if adv.get("plot_title_font_size") not in (None, "", False):
        _append_pair(run_args, invocation_args, "--plot_title_font_size", str(adv.get("plot_title_font_size")))


def _append_circular_gui_args(
    run_args: list[str],
    invocation_args: list[str],
    bindings: list[SessionFileBinding],
    *,
    session: Mapping[str, Any],
    files: Mapping[str, Any],
    ui: Mapping[str, Any],
    form: Mapping[str, Any],
    adv: Mapping[str, Any],
    temp_dir: Path,
) -> None:
    if _string_or_none(form.get("track_type")):
        _append_pair(run_args, invocation_args, "--track_type", str(form.get("track_type")))
    if _string_or_none(form.get("legend")):
        _append_pair(run_args, invocation_args, "-l", str(form.get("legend")))
    _append_gui_plot_title_args(run_args, invocation_args, form=form, adv=adv, positions=None)
    if adv.get("keep_full_definition_with_plot_title") is True:
        _append_flag(run_args, invocation_args, "--keep_full_definition_with_plot_title")
    if adv.get("center_reserved_radius") not in (None, "", False):
        _append_pair(run_args, invocation_args, "--center_reserved_radius", str(adv.get("center_reserved_radius")))
    labels_mode = str(form.get("labels_mode") or "none")
    if labels_mode == "out":
        _append_flag(run_args, invocation_args, "--labels")
    elif labels_mode == "both":
        _append_pair(run_args, invocation_args, "--labels", "both")
    if form.get("suppress_gc") is True:
        _append_flag(run_args, invocation_args, "--no-gc")
    if form.get("suppress_skew") is True:
        _append_flag(run_args, invocation_args, "--no-skew")
    if form.get("multi_record_canvas") is True:
        _append_flag(run_args, invocation_args, "--multi_record_canvas")
    for key, option in (
        ("multi_record_size_mode", "--multi_record_size_mode"),
        ("multi_record_min_radius_ratio", "--multi_record_min_radius_ratio"),
        ("multi_record_column_gap_ratio", "--multi_record_column_gap_ratio"),
        ("multi_record_row_gap_ratio", "--multi_record_row_gap_ratio"),
        ("feature_width_circular", "--feature_width"),
        ("depth_width_circular", "--depth_width"),
        ("gc_content_width_circular", "--gc_content_width"),
        ("gc_content_radius_circular", "--gc_content_radius"),
        ("gc_skew_width_circular", "--gc_skew_width"),
        ("gc_skew_radius_circular", "--gc_skew_radius"),
        ("tick_label_font_size", "--tick_label_font_size"),
        ("circular_label_spacing", "--circular_label_spacing"),
        ("circular_label_placement", "--label_placement"),
    ):
        value = adv.get(key)
        if value not in (None, "", False):
            if key == "multi_record_size_mode":
                value = LEGACY_MULTI_RECORD_SIZE_MODE_RENAMES.get(str(value).strip().lower(), value)
            _append_pair(run_args, invocation_args, option, str(value))

    input_type = str(ui.get("cInputType") or "gb")
    if input_type == "gb":
        _append_materialized_file_option(
            run_args,
            invocation_args,
            bindings,
            session=session,
            slot="files.c_gb",
            option="--gbk",
            temp_dir=temp_dir,
        )
    else:
        _append_materialized_file_option(
            run_args,
            invocation_args,
            bindings,
            session=session,
            slot="files.c_gff",
            option="--gff",
            temp_dir=temp_dir,
        )
        _append_materialized_file_option(
            run_args,
            invocation_args,
            bindings,
            session=session,
            slot="files.c_fasta",
            option="--fasta",
            temp_dir=temp_dir,
        )

    _append_depth_gui_options(
        run_args,
        invocation_args,
        bindings,
        session=session,
        slot_prefix="files.c_depth",
        option="--depth_track",
        temp_dir=temp_dir,
        show_depth=bool(form.get("show_depth")),
    )

    _append_circular_gui_ring_args(
        run_args, invocation_args, bindings, session=session, files=files, adv=adv, temp_dir=temp_dir
    )


class _RingSource(NamedTuple):
    """One comparison file of a Session 27-30 Circular drawing, as ``conservationSourceDescriptors`` of the Web
    ``conservation-series.js`` reads it: its place, its order among the files, its source key (name, size and date,
    then the count of earlier files of those three), its name and its default label."""

    place: int
    order: int
    key: str
    name: str
    default_label: str


class _SessionRing(NamedTuple):
    """A ring of a Session 27-30 Circular drawing: its file's place, its label, its colour (``None``: the colour the
    command line gives a ring without one) and its TLOSATX genetic code."""

    place: int
    label: str
    color: str | None
    losat_gencode: int


def _ring_sources(places: Sequence[object]) -> list[_RingSource]:
    """The files of a Session's ring list, one per place (what 0.12.x and 0.13.0 wrote); a place without one is left
    out."""

    sources: list[_RingSource] = []
    for place, file in enumerate(places):
        if not isinstance(file, Mapping):
            continue
        index = len(sources)
        name = _js_text(file["name"]) if _js_truthy(file.get("name")) else f"source_{index + 1}"
        numbers = (_js_number(file.get(field)) for field in ("size", "lastModified"))
        signature = "|".join([name, *(_js_string(value if math.isfinite(value) else 0.0) for value in numbers)])
        earlier = sum(_source_key_files(source.key) == signature for source in sources)
        given = _js_text(file["name"]) if _js_truthy(file.get("name")) else ""
        default_label = comparison_default_label(given) or f"Series {index + 1}"
        sources.append(_RingSource(place, index, f"{signature}|{earlier}", name, default_label))
    return sources


def _source_key_files(key: str) -> str:
    """A source key less its count of earlier files of the same name, size and date."""

    return re.sub(r"\|\d+$", "", key)


def _stored_ring_place(entry: Mapping[str, object], position: int) -> int:
    """The place a series entry stored (``sourceIndex``), else its own position in the series."""

    value = _js_number(entry["sourceIndex"]) if "sourceIndex" in entry else math.nan
    return int(value) if value.is_integer() else position


def _claim_ring_sources(
    matched: list[_RingSource | None],
    entries: Sequence[Mapping[str, object] | None],
    sources: Sequence[_RingSource],
    fits: Callable[[int, _RingSource], bool],
) -> None:
    """One pass over the series: each entry without a file yet takes the first file no entry took that ``fits``."""

    for position, entry in enumerate(entries):
        if entry is None or matched[position] is not None:
            continue
        taken = {source.key for source in matched if source is not None}
        matched[position] = next(
            (source for source in sources if source.key not in taken and fits(position, source)), None
        )


def _matched_ring_sources(
    entries: Sequence[Mapping[str, object] | None], sources: Sequence[_RingSource]
) -> list[_RingSource | None]:
    """Each series entry's file as the Web's Load reconciles a Session's series (``conservationSourcesOfSeries`` with
    ``storedPlace: 'same name'``), in three passes over every entry: the file of its source key when one file and one
    entry carry those files, then the file of its file name when one file left and one entry left carry that name,
    then the file at the place it stored when that file has its file name."""

    matched: list[_RingSource | None] = [None] * len(entries)
    keys = [_clean_id(entry.get("sourceKey"), "") if entry is not None else "" for entry in entries]
    source_files = Counter(_source_key_files(source.key) for source in sources)
    entry_files = Counter(_source_key_files(key) for key in keys if key)

    def same_key(position: int, source: _RingSource) -> bool:
        files = _source_key_files(keys[position])
        return keys[position] == source.key and source_files[files] == 1 and entry_files[files] == 1

    _claim_ring_sources(matched, entries, sources, same_key)
    names = [_clean_id(entry.get("fileName"), "") if entry is not None else "" for entry in entries]
    taken = {source.key for source in matched if source is not None}
    source_names = Counter(source.name for source in sources if source.key not in taken)
    entry_names = Counter(name for name, entry, source in zip(names, entries, matched) if entry and source is None)

    def same_name(position: int, source: _RingSource) -> bool:
        name = names[position]
        return name != "" and source.name == name and source_names[name] == 1 and entry_names[name] == 1

    _claim_ring_sources(matched, entries, sources, same_name)
    places = [_stored_ring_place(entry, position) if entry is not None else -1 for position, entry in enumerate(entries)]
    _claim_ring_sources(
        matched, entries, sources, lambda position, source: source.place == places[position] and source.name == names[position]
    )
    return matched


def _ring_scheme_index(value: object, fallback: int) -> int:
    """``readSchemeIndex`` of the Web: a stored integer from 0, else ``fallback``."""

    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return fallback
    return int(value) if float(value).is_integer() and value >= 0 else fallback


def _session_ring_series(
    conservation: Mapping[str, object], places: Sequence[object]
) -> tuple[list[_SessionRing], list[int]]:
    """The rings of a Session 27-30 Circular drawing in the order they draw, and the series entries left without a
    file: the Web's Load reconciles the series with the files (``reconcileConservationSeries`` of
    ``conservation-series.js``), then its Generate orders them (``orderedConservationSources``); a twin,
    ``tools/twins.json``, vector ``tests/fixtures/conservation_series_order_vectors.json``, for a list of one file per
    place.

    The matched entries draw in series order with their own label (else their stored name, else ``labels`` at their
    file's place, else their file's default label), colour (else the colour of their scheme index in the stored colour
    scheme) and genetic code; the files no entry took follow, labelled from ``labels`` past the series, else by their
    default label, each with the first scheme index left. A scheme the Session does not name is left to the command
    line's default, which is the Web's too.
    """

    stored = conservation.get("series")
    entries = [entry if isinstance(entry, Mapping) else None for entry in (stored if isinstance(stored, list) else [])]
    sources = _ring_sources(places)
    matched = _matched_ring_sources(entries, sources)
    scheme = conservation.get("colorScheme")
    cycle = next((colors for name, colors in CONSERVATION_COLOR_SCHEMES.items() if name == scheme), ())
    listed = [part.strip(JS_WHITESPACE) for part in re.split(r"[\n,]+", _clean_id(conservation.get("labels"), ""))]
    listed = [part for part in listed if part]
    rings: list[_SessionRing] = []
    indexes: list[int] = []
    for entry, source in [*zip(entries, matched), *((None, source) for source in sources if source not in matched)]:
        if source is None:
            continue
        index = _ring_scheme_index(entry.get("schemeIndex"), len(rings)) if entry is not None else next(
            index for index in range(len(indexes) + 1) if index not in indexes
        )
        listed_label = listed[source.order] if source.order < len(listed) else None
        if entry is None:
            stored_label = listed_label if len(entries) <= source.order else None
        else:
            stored_label = next((entry[key] for key in ("label", "name") if entry.get(key) is not None), listed_label)
        label = _clean_id(stored_label, source.default_label)
        own = _optional_hex_color(entry.get("color")) if entry is not None else None
        gencode = _positive_integer_or(entry.get("losat_gencode"), 1) if entry is not None else 1
        rings.append(_SessionRing(source.place, label, own or (cycle[index % len(cycle)] if cycle else None), gencode))
        indexes.append(index)
    return rings, [position for position, entry in enumerate(entries) if entry is not None and matched[position] is None]


def _positive_integer_or(value: object, fallback: int) -> int:
    """``normalizePositiveInteger`` of the Web."""

    number = _js_number(value)
    return int(number) if number.is_integer() and number > 0 else fallback


def _append_gui_blast_filter_args(run_args: list[str], invocation_args: list[str], adv: Mapping[str, object]) -> None:
    """The BLAST filters a Session stores in its advanced settings, for Circular rings and Linear comparisons. As the
    Web's ``resolveComparisonThresholds``, only a blank field (none, or text that trims to nothing) takes the mode
    default: a stored 0 is passed (the 0.12 and 0.13 Web stored identity 0 by default)."""

    for key, option in (
        ("min_bitscore", "--bitscore"),
        ("evalue", "--evalue"),
        ("identity", "--identity"),
        ("alignment_length", "--alignment_length"),
    ):
        value = adv.get(key)
        if value is not None and not (isinstance(value, str) and value.strip(JS_WHITESPACE) == ""):
            _append_pair(run_args, invocation_args, option, str(value))


def _append_circular_gui_ring_args(
    run_args: list[str],
    invocation_args: list[str],
    bindings: list[SessionFileBinding],
    *,
    session: Mapping[str, object],
    files: Mapping[str, object],
    adv: Mapping[str, object],
    temp_dir: Path,
) -> None:
    """The comparison rings of a Session 27-30 Circular drawing, as the Web's Generate passes them after Load (OV-4435,
    OV-4436): the uploaded tables, or a LOSAT search of the stored comparison sequences (the Web searches a Session
    before 44 again, OV-2377, so its cached rows are not read), in ring order with each ring's label, colour and
    genetic code, the BLAST side, the ring width and gap, and the BLAST filters. A series entry left without a file
    draws no ring and is named in a warning."""

    config = session.get("config")
    stored = config.get("circularConservation") if isinstance(config, Mapping) else None
    conservation: Mapping[str, object] = stored if isinstance(stored, Mapping) else {}
    upload = _js_text(conservation.get("source")).lower() == "upload"
    slot = "c_conservation_blasts" if upload else "c_conservation_fastas"
    listed = _as_list(files.get(slot))
    # The Web drops an empty place from the uploaded tables (normalizeFileList), and keeps it among ring genomes.
    kept = [place for place, file in enumerate(listed) if not upload or _js_truthy(file)]
    rings, without_file = _session_ring_series(conservation, [listed[place] for place in kept])
    series = cast("list[object]", conservation.get("series"))
    for position in without_file:
        entry = cast("Mapping[str, object]", series[position])
        name = _clean_id(entry.get("label"), "") or _clean_id(entry.get("fileName"), "") or f"#{position + 1}"
        logger.warning("Comparison ring %r of the Session matches no stored file; the replay draws no ring for it.", name)
    if not rings:
        return
    _append_circular_gui_ring_files(
        run_args, invocation_args, bindings, session=session, slots=[f"files.{slot}[{kept[ring.place]}]" for ring in rings],
        upload=upload, temp_dir=temp_dir,
    )
    if upload:
        reference = _js_text(conservation.get("reference")).lower()
        if reference in ("query", "subject"):
            _append_pair(run_args, invocation_args, "--conservation_reference", reference)
    else:
        _append_circular_gui_losat_args(run_args, invocation_args, conservation, rings, config)
    _append_circular_gui_ring_labels(run_args, invocation_args, [ring.label for ring in rings])
    if any(ring.color for ring in rings):
        _append_option_values(
            run_args, invocation_args, "--conservation_colors", [ring.color or "auto" for ring in rings]
        )
    for key, option in (("ring_width", "--conservation_ring_width"), ("ring_gap", "--conservation_ring_gap")):
        value = _js_number(conservation[key]) if conservation.get(key) is not None else math.nan
        if math.isfinite(value) and value > 0:
            _append_pair(run_args, invocation_args, option, _js_string(value))
    _append_gui_blast_filter_args(run_args, invocation_args, adv)


def _append_circular_gui_ring_labels(run_args: list[str], invocation_args: list[str], labels: Sequence[str]) -> None:
    """The rings' labels. Among several values of ``--conservation_labels`` the command line reads a label that starts
    with "-", is longer than one character and is not a negative number (or has a space) as an option, and no form of
    the option takes it there: the rings then draw with the labels the command line gives them, as the replay before
    OV-4436 drew them, and a warning names the labels left out."""

    # argparse reads a "-5" or "-.5" value as a value when the parser has no option that looks like a negative number.
    dashed = [
        label
        for label in labels
        if label.startswith("-")
        and len(label) > 1
        and (" " in label or not re.fullmatch(r"-\d+|-\d*\.\d+", label))
    ]
    if len(labels) > 1 and dashed:
        logger.warning(
            "The command line cannot pass the comparison ring labels %s among several rings; the replay draws the "
            "rings with the labels the command line gives them.",
            ", ".join(repr(label) for label in dashed),
        )
        return
    _append_option_values(run_args, invocation_args, "--conservation_labels", labels)


def _append_circular_gui_ring_files(
    run_args: list[str],
    invocation_args: list[str],
    bindings: list[SessionFileBinding],
    *,
    session: Mapping[str, object],
    slots: Sequence[str],
    upload: bool,
    temp_dir: Path,
) -> None:
    """The ring files in ring order: the uploaded tables, or the comparison sequences a LOSAT search reads."""

    _append_flag(run_args, invocation_args, "--conservation_blast" if upload else "--conservation_sequence")
    for slot in slots:
        _append_materialized_value(run_args, invocation_args, bindings, session=session, slot=slot, temp_dir=temp_dir)


def _append_circular_gui_losat_args(
    run_args: list[str],
    invocation_args: list[str],
    conservation: Mapping[str, object],
    rings: Sequence[_SessionRing],
    config: object,
) -> None:
    """The LOSAT search of the rings: TLOSATX with the reference's and each ring's genetic code, else LOSATN with
    the stored task."""

    if _js_text(conservation.get("losat_program")).lower() == "tblastx":
        _append_pair(run_args, invocation_args, "--losat", "tlosatx")
        _append_pair(
            run_args, invocation_args, "--losat_gencode", _positive_integer_or(conservation.get("subject_gencode"), 1)
        )
        _append_option_values(
            run_args, invocation_args, "--conservation_losat_gencode", [ring.losat_gencode for ring in rings]
        )
        return
    losat = config.get("losat") if isinstance(config, Mapping) else None
    blastn = losat.get("blastn") if isinstance(losat, Mapping) else None
    task = _clean_id(blastn.get("task"), "") if isinstance(blastn, Mapping) else ""
    _append_pair(run_args, invocation_args, "--losat", "losatn")
    _append_pair(run_args, invocation_args, "--losatn_task", task or "megablast")


def _append_option_values(run_args: list[str], invocation_args: list[str], option: str, values: Sequence[object]) -> None:
    """``option`` with its values; one value is written as ``_append_pair`` writes it."""

    if len(values) == 1:
        _append_pair(run_args, invocation_args, option, values[0])
        return
    _append_flag(run_args, invocation_args, option)
    for value in values:
        _append_value(run_args, invocation_args, value)


def _append_linear_gui_args(
    run_args: list[str],
    invocation_args: list[str],
    bindings: list[SessionFileBinding],
    *,
    session: Mapping[str, Any],
    files: Mapping[str, Any],
    ui: Mapping[str, Any],
    config: Mapping[str, Any],
    form: Mapping[str, Any],
    adv: Mapping[str, Any],
    temp_dir: Path,
) -> None:
    if _string_or_none(form.get("scale_style")):
        _append_pair(run_args, invocation_args, "--scale_style", str(form.get("scale_style")))
    if form.get("align_center") is True:
        _append_flag(run_args, invocation_args, "--align_center")
    if form.get("show_gc") is True:
        _append_flag(run_args, invocation_args, "--gc")
    if form.get("show_skew") is True:
        _append_flag(run_args, invocation_args, "--skew")
    if form.get("normalize_length") is True:
        _append_flag(run_args, invocation_args, "--normalize_length")
    if _string_or_none(form.get("legend")) and form.get("legend") != "right":
        _append_pair(run_args, invocation_args, "-l", str(form.get("legend")))
    labels_mode = str(form.get("show_labels_linear") or "none")
    if labels_mode == "all":
        _append_flag(run_args, invocation_args, "--show_labels")
    elif labels_mode == "first":
        _append_pair(run_args, invocation_args, "--show_labels", "first")
    elif labels_mode == "orthogroup_top":
        _append_pair(run_args, invocation_args, "--show_labels", "orthogroup_top")
    for key, option in (
        ("feature_height", "--feature_height"),
        ("gc_height", "--gc_height"),
        ("comparison_height", "--comparison_height"),
        ("scale_font_size", "--scale_font_size"),
        ("scale_stroke_width", "--scale_stroke_width"),
        ("scale_stroke_color", "--scale_stroke_color"),
        ("ruler_label_color", "--ruler_label_color"),
        ("pairwise_match_style", "--pairwise_match_style"),
        ("track_axis_gap", "--track_axis_gap"),
        ("label_placement", "--label_placement"),
        ("label_rendering", "--label_rendering"),
        ("label_rotation", "--label_rotation"),
        ("linear_label_spacing", "--linear_label_spacing"),
    ):
        value = adv.get(key)
        if value not in (None, "", False):
            if key == "label_placement" and str(value).strip().lower() == "on_feature":
                value = "above_feature"
            _append_pair(run_args, invocation_args, option, str(value))
    if _string_or_none(form.get("linear_track_layout")):
        layout = str(form.get("linear_track_layout")).strip().lower()
        layout = {"spreadout": "above", "tuckin": "below"}.get(layout, layout)
        _append_pair(run_args, invocation_args, "--track_layout", layout)
    if form.get("linear_ruler_on_axis") is True:
        _append_flag(run_args, invocation_args, "--ruler_on_axis")
    wrap_length = _string_or_none(form.get("linear_wrap_length"))
    if wrap_length and wrap_length != "none":
        _append_pair(run_args, invocation_args, "--wrap_length", wrap_length)
    # OV-2521: a Linear Generate draws the plot title too.
    from gbdraw.api.options import LINEAR_PLOT_TITLE_POSITIONS

    _append_gui_plot_title_args(
        run_args, invocation_args, form=form, adv=adv, positions=LINEAR_PLOT_TITLE_POSITIONS
    )
    _append_linear_definition_line_style_args(run_args, invocation_args, adv)

    linear_seqs = files.get("linearSeqs")
    if not isinstance(linear_seqs, list) or not linear_seqs:
        raise ValidationError("Linear GUI session has no embedded sequence files.")
    input_type = str(ui.get("lInputType") or "gb")
    _append_linear_record_files(
        run_args,
        invocation_args,
        bindings,
        session=session,
        linear_seqs=linear_seqs,
        gff=input_type != "gb",
        temp_dir=temp_dir,
    )
    blast_slots = [
        index for index, seq in enumerate(linear_seqs)
        if isinstance(seq, Mapping) and seq.get("blast")
    ]
    if blast_slots:
        _append_flag(run_args, invocation_args, "-b")
        for index in blast_slots:
            _append_materialized_value(
                run_args,
                invocation_args,
                bindings,
                session=session,
                slot=f"files.linearSeqs[{index}].blast",
                temp_dir=temp_dir,
            )
    elif _gui_linear_losat_program(config, adv) == "blastp":
        _append_linear_gui_blastp_args(
            run_args,
            invocation_args,
            session=session,
            config=config,
            adv=adv,
        )
    _append_linear_gui_sequence_options(
        run_args,
        invocation_args,
        linear_seqs=linear_seqs,
        card_files=_linear_card_files(run_args, bindings, "gb" if input_type == "gb" else "gff"),
    )
    if form.get("show_depth") is True:
        depth_rows = [
            _as_list(seq.get("depth") if isinstance(seq, Mapping) else None)
            for seq in linear_seqs
        ]
        track_count = max((len(row) for row in depth_rows), default=0)
        for track_index in range(track_count):
            _append_flag(run_args, invocation_args, "--depth_track")
            for record_index, row in enumerate(depth_rows):
                if track_index >= len(row) or not row[track_index]:
                    _append_value(run_args, invocation_args, "none")
                    continue
                _append_materialized_value(
                    run_args,
                    invocation_args,
                    bindings,
                    session=session,
                    slot=f"files.linearSeqs[{record_index}].depth"
                    + (f"[{track_index}]" if isinstance(linear_seqs[record_index].get("depth"), list) else ""),
                    temp_dir=temp_dir,
                )


def _append_linear_definition_line_style_args(
    run_args: list[str],
    invocation_args: list[str],
    adv: Mapping[str, Any],
) -> None:
    styles = adv.get("linear_definition_line_styles")
    if not isinstance(styles, Mapping):
        return
    for line_kind in DEFINITION_LINE_KINDS:
        raw_style = styles.get(line_kind)
        if not isinstance(raw_style, Mapping):
            continue
        parts: list[str] = []
        font_size = read_stored_font_size(
            raw_style.get("font_size"),
            path=f"config.adv.linear_definition_line_styles.{line_kind}.font_size",
        )
        if font_size not in (None, "", False):
            parts.append(f"size={font_size}")
        font_weight = str(raw_style.get("font_weight") or "").strip()
        if font_weight.lower() in {"auto", "none", "null", "default", "normal"}:
            font_weight = ""
        if font_weight:
            parts.append(f"weight={font_weight}")
        fill = str(raw_style.get("fill") or "").strip()
        if fill:
            parts.append(f"color={fill}")
        if parts:
            _append_pair(run_args, invocation_args, "--definition_line_style", f"{line_kind}:{','.join(parts)}")


def _append_linear_record_files(
    run_args: list[str],
    invocation_args: list[str],
    bindings: list[SessionFileBinding],
    *,
    session: Mapping[str, Any],
    linear_seqs: Sequence[Any],
    gff: bool,
    temp_dir: Path,
) -> None:
    """The record files of the Linear cards: ``--gbk``, or ``--gff`` and ``--fasta``, one per card in card order."""

    first = len(bindings)
    for option, role in ((("--gff", "gff"), ("--fasta", "fasta")) if gff else (("--gbk", "gb"),)):
        _append_flag(run_args, invocation_args, option)
        for index, seq in enumerate(linear_seqs):
            if isinstance(seq, Mapping) and seq.get(role):
                _append_materialized_value(
                    run_args,
                    invocation_args,
                    bindings,
                    session=session,
                    slot=f"files.linearSeqs[{index}].{role}",
                    temp_dir=temp_dir,
                )
    _name_record_files_apart(invocation_args, bindings, first)


def _name_record_files_apart(
    invocation_args: list[str], bindings: list[SessionFileBinding], first: int
) -> None:
    """Give the record files from ``bindings[first:]`` distinct names on the shown command line (``unique_filenames``).

    A file region names its card's file (``<file>:#1:<span>``); two cards of one file name would both match it.
    """

    record_files = bindings[first:]
    for at, (binding, name) in enumerate(
        zip(record_files, unique_filenames([binding.name for binding in record_files])), start=first
    ):
        if name != binding.name:
            invocation_args[binding.argIndex] = _shown_file_token(name)
            bindings[at] = SessionFileBinding(argIndex=binding.argIndex, slot=binding.slot, name=name)


_LINEAR_CARD_SLOT_RE = re.compile(r"files\.linearSeqs\[(?P<index>\d+)\]\.(?P<role>gb|gff)")


class _CardFile(NamedTuple):
    """A Linear card's record file: its name on the command line run here and on the command line shown."""

    run_name: str
    shown_name: str


def _linear_card_files(
    run_args: Sequence[str], bindings: Sequence[SessionFileBinding], role: str
) -> dict[int, _CardFile]:
    """The record file of each Linear card (its ``gb``, or its ``gff`` beside a FASTA), by card index."""

    files: dict[int, _CardFile] = {}
    for binding in bindings:
        match = _LINEAR_CARD_SLOT_RE.fullmatch(binding.slot)
        if match and match.group("role") == role:
            files[int(match.group("index"))] = _CardFile(
                run_name=Path(run_args[binding.argIndex]).name, shown_name=binding.name
            )
    return files


def _append_linear_gui_sequence_options(
    run_args: list[str],
    invocation_args: list[str],
    *,
    linear_seqs: Sequence[Any],
    card_files: Mapping[int, _CardFile],
) -> None:
    labels = [
        str(seq.get("definition") or "") if isinstance(seq, Mapping) else ""
        for seq in linear_seqs
    ]
    if any(label.strip() for label in labels):
        for label in labels:
            _append_pair(run_args, invocation_args, "--record_label", label)

    subtitles = [
        str(seq.get("record_subtitle") or "") if isinstance(seq, Mapping) else ""
        for seq in linear_seqs
    ]
    if any(subtitle.strip() for subtitle in subtitles):
        for subtitle in subtitles:
            _append_pair(run_args, invocation_args, "--record_subtitle", subtitle)

    record_selectors: list[str] = []
    reverse_flags: list[bool] = []
    # Each region names the first record the CLI reads of its card's file (OV-3634): a bare ``#k`` counts every
    # record the CLI reads, and a card drawn whole reads every record of its file.
    region_specs: list[tuple[str, str]] = []

    def card_region(index: int, span: str) -> tuple[str, str]:
        card_file = card_files.get(index)
        if card_file is None:
            raise ValidationError(f"Linear sequence #{index + 1} has a region but no record file.")
        return f"{card_file.run_name}:#1:{span}", f"{card_file.shown_name}:#1:{span}"

    for index, seq in enumerate(linear_seqs):
        if not isinstance(seq, Mapping):
            record_selectors.append("")
            reverse_flags.append(False)
            continue
        record_selector = str(seq.get("region_record_id") or "").strip()
        record_selectors.append(record_selector)
        card_windows = _mapping_list(seq.get("windows"))
        if card_windows:
            # A card whose windows its crop fields cannot hold: several (D-01), or one across the origin (D-34). One
            # region per window, in order. The CLI places them in that order; the Record Layout columns are not
            # written, as for every other record.
            region_specs.extend(card_region(index, _card_window_span(index, window)) for window in card_windows)
            reverse_flags.append(False)
            continue
        start = seq.get("region_start")
        end = seq.get("region_end")
        has_start = start not in (None, "")
        has_end = end not in (None, "")
        if has_start != has_end:
            raise ValidationError(
                f"Linear sequence #{index + 1} has an incomplete region start/end."
            )
        wants_reverse = bool(seq.get("region_reverse"))
        if has_start and has_end:
            try:
                start_int = int(cast(Any, start))
                end_int = int(cast(Any, end))
            except (TypeError, ValueError) as exc:
                raise ValidationError(
                    f"Linear sequence #{index + 1} has invalid region coordinates."
                ) from exc
            if start_int < 1 or end_int < 1:
                raise ValidationError(
                    f"Linear sequence #{index + 1} region coordinates must be >= 1."
                )
            # The card's crop fields: an End before the Start reverses the span, as a region string without :origin.
            suffix = ":rc" if wants_reverse else ""
            region_specs.append(card_region(index, f"{start_int}-{end_int}{suffix}"))
            reverse_flags.append(False)
        else:
            reverse_flags.append(wants_reverse)

    if any(selector for selector in record_selectors):
        for selector in record_selectors:
            _append_pair(run_args, invocation_args, "--record_id", selector)
    if any(reverse_flags):
        for flag in reverse_flags:
            _append_pair(run_args, invocation_args, "--reverse_complement", "1" if flag else "0")
    for run_spec, shown_spec in region_specs:
        run_args.extend(["--region", run_spec])
        invocation_args.extend(_pair_tokens("--region", shown_spec))


def _card_window_span(index: int, window: Mapping[str, object]) -> str:
    """The span of a ``--region`` of one window of Linear card ``index`` (0-based)."""

    start = _nonnegative_integer(window.get("start"))
    end = _nonnegative_integer(window.get("end"))
    if not start or not end:
        raise ValidationError(f"Linear sequence #{index + 1} has a window without a valid start and end.")
    return region_text(start, end, _js_truthy(window.get('reverseComplement')))


def _gui_linear_losat_program(config: Mapping[str, Any], adv: Mapping[str, Any]) -> str:
    blast_source = str(config.get("blastSource") or adv.get("blastSource") or "").strip().lower()
    losat_program = str(config.get("losatProgram") or adv.get("losatProgram") or "").strip().lower()
    if blast_source != "losat":
        return ""
    return losat_program


def _append_linear_gui_blastp_args(
    run_args: list[str],
    invocation_args: list[str],
    *,
    session: Mapping[str, Any],
    config: Mapping[str, Any],
    adv: Mapping[str, Any],
) -> None:
    losat_cfg = config.get("losat")
    if not isinstance(losat_cfg, Mapping):
        return
    blastp_cfg = losat_cfg.get("blastp")
    if not isinstance(blastp_cfg, Mapping):
        return
    mode = str(blastp_cfg.get("mode") or "none").strip().lower()
    if mode not in {"pairwise", "orthogroup", "collinear"}:
        return
    _append_pair(run_args, invocation_args, "--losat", "losatp")
    _append_pair(
        run_args,
        invocation_args,
        "--losatp_mode",
        _losatp_mode_rewrites()[mode][-1],
    )
    threads_per_job = str(losat_cfg.get("threadsPerJob") or "auto").strip().lower()
    if threads_per_job != "auto":
        try:
            parsed_threads = int(threads_per_job)
        except ValueError:
            parsed_threads = 0
        if parsed_threads >= 1:
            _append_pair(run_args, invocation_args, "--losat_threads", str(parsed_threads))

    max_hits = blastp_cfg.get("maxHits")
    if max_hits not in (None, "", False):
        _append_pair(run_args, invocation_args, "--losatp_max_hits", str(max_hits))
        if mode == "pairwise":
            _append_pair(run_args, invocation_args, "--losatp_max_target_seqs", str(max_hits))
    candidate_limit = blastp_cfg.get("candidateLimit")
    if mode != "pairwise" and candidate_limit not in (None, "", False):
        _append_pair(run_args, invocation_args, "--losatp_max_target_seqs", str(candidate_limit))

    _append_gui_blast_filter_args(run_args, invocation_args, adv)

    if mode == "orthogroup":
        orthogroup_state = session.get("orthogroupState")
        selected_target = (
            str(orthogroup_state.get("selectedOrthogroupAlignmentFeature") or "").strip()
            if isinstance(orthogroup_state, Mapping)
            else ""
        )
        if selected_target:
            _append_pair(run_args, invocation_args, "--similarity_alignment_feature", selected_target)

    if mode != "collinear":
        return
    for key, option in (
        ("collinearMinAnchors", "--collinear_min_anchors"),
        ("collinearMaxUnitGap", "--collinear_max_unit_gap"),
        ("collinearMaxDiagonalDrift", "--collinear_max_diagonal_drift"),
        ("collinearMaxConflictsInMergeGap", "--collinear_max_conflicts_in_merge_gap"),
        ("collinearUnitMode", "--collinear_unit_mode"),
        ("collinearSearchScope", "--collinear_search_scope"),
        ("collinearColorMode", "--collinear_color_mode"),
        ("collinearMaxParalogLinksPerOrthogroup", "--collinear_max_paralog_links_per_orthogroup"),
    ):
        value = blastp_cfg.get(key)
        if (
            key == "collinearMaxUnitGap"
            and value in (None, "")
            and int(session.get("version", 0)) < CURRENT_AUTHORITY_SESSION_MIN_VERSION
        ):
            value = blastp_cfg.get("collinearMaxGeneGap")
        if value not in (None, "", False):
            _append_pair(run_args, invocation_args, option, str(value))
    # Web Load reads a draft without the inference flag as on for a Collinear
    # search (services/config-field-readers.js), and the CLI default is off.
    inference = blastp_cfg.get("collinearInferOrthogroups")
    _append_pair(
        run_args,
        invocation_args,
        "--collinear_infer_orthogroups",
        "off" if inference is False else "on",
    )
    anchor_mode = blastp_cfg.get("collinearAnchorMode")
    if isinstance(anchor_mode, str) and anchor_mode.strip():
        anchor_mode = retired_collinearity_anchor_mode_replacement(anchor_mode) or anchor_mode
        _append_pair(run_args, invocation_args, "--collinear_anchor_mode", str(anchor_mode))
    merge_orientation = blastp_cfg.get("collinearMergeOrientation")
    if isinstance(merge_orientation, str) and merge_orientation.strip():
        # The parameters read the old spelling "either" as "strand".
        merge_orientation = read_spelling(
            merge_orientation, COLLINEARITY_MERGE_ORIENTATIONS, COLLINEARITY_MERGE_ORIENTATION_SPELLINGS
        ) or merge_orientation
        _append_pair(run_args, invocation_args, "--collinear_merge_orientation", merge_orientation)


def _append_depth_gui_options(
    run_args: list[str],
    invocation_args: list[str],
    bindings: list[SessionFileBinding],
    *,
    session: Mapping[str, Any],
    slot_prefix: str,
    option: str,
    temp_dir: Path,
    show_depth: bool,
) -> None:
    if not show_depth:
        return
    entries = _as_list(get_session_slot(session, slot_prefix))
    for index, entry in enumerate(entries):
        if not entry:
            continue
        _append_flag(run_args, invocation_args, option)
        slot = slot_prefix if len(entries) == 1 else f"{slot_prefix}[{index}]"
        _append_materialized_value(
            run_args,
            invocation_args,
            bindings,
            session=session,
            slot=slot,
            temp_dir=temp_dir,
        )


def _append_materialized_file_option(
    run_args: list[str],
    invocation_args: list[str],
    bindings: list[SessionFileBinding],
    *,
    session: Mapping[str, Any],
    slot: str,
    option: str,
    temp_dir: Path,
) -> None:
    _append_flag(run_args, invocation_args, option)
    _append_materialized_value(
        run_args,
        invocation_args,
        bindings,
        session=session,
        slot=slot,
        temp_dir=temp_dir,
    )


def _append_materialized_value(
    run_args: list[str],
    invocation_args: list[str],
    bindings: list[SessionFileBinding],
    *,
    session: Mapping[str, Any],
    slot: str,
    temp_dir: Path,
) -> None:
    entry = get_session_slot(session, slot)
    path = materialize_embedded_file(
        entry,
        temp_dir=temp_dir,
        role=slot.replace(".", "_").replace("[", "_").replace("]", ""),
    )
    arg_index = len(run_args)
    name = safe_embedded_filename(entry.get("name") if isinstance(entry, Mapping) else "")
    run_args.append(str(path))
    invocation_args.append(_shown_file_token(name))
    bindings.append(SessionFileBinding(argIndex=arg_index, slot=slot, name=name))


def _append_flag(run_args: list[str], invocation_args: list[str], option: str) -> None:
    run_args.append(str(option))
    invocation_args.append(str(option))


def _append_pair(
    run_args: list[str],
    invocation_args: list[str],
    option: str,
    value: object,
) -> None:
    """``option`` with its one ``value``. argparse reads a token that starts with "-" as an option, so such a value
    is written as one token ``option=value`` (OV-4121), as Run Info writes it; every caller gives one value."""

    tokens = _pair_tokens(option, str(value))
    run_args.extend(tokens)
    invocation_args.extend(tokens)


def _pair_tokens(option: str, text: str) -> list[str]:
    """``option`` and its one value ``text``: one token ``option=text`` when ``text`` starts with "-"."""

    return [f"{option}={text}"] if text.startswith("-") else [option, text]


def _shown_file_token(name: str) -> str:
    """A file name as the stored invocation shows it: ``./name`` when it starts with "-", which argparse would read
    as an option (OV-4120), as Run Info writes it."""

    return f"./{name}" if name.startswith("-") else name


def _append_value(run_args: list[str], invocation_args: list[str], value: object) -> None:
    run_args.append(str(value))
    invocation_args.append(str(value))


def _apply_option_override(
    args: list[str],
    short_option: str,
    long_option: str,
    value: str | None,
) -> list[str]:
    if value is None:
        return list(args)
    result: list[str] = []
    replaced = False
    replace_index: int | None = None
    for index, token in enumerate(args[:-1]):
        if token in {short_option, long_option}:
            replace_index = index + 1
    for index, token in enumerate(args):
        if replace_index is not None and index == replace_index:
            result.append(str(value))
            replaced = True
        else:
            result.append(token)
    if not replaced:
        result.extend([short_option, str(value)])
    return result


def _normalize_file_bindings(value: Any) -> list[SessionFileBinding]:
    if value is None:
        return []
    if not isinstance(value, list):
        raise ValidationError("cliInvocation.fileBindings must be an array.")
    bindings: list[SessionFileBinding] = []
    for item in value:
        if not isinstance(item, Mapping):
            raise ValidationError("cliInvocation.fileBindings entries must be objects.")
        try:
            arg_index = int(cast(Any, item.get("argIndex")))
        except (TypeError, ValueError) as exc:
            raise ValidationError("cliInvocation.fileBindings argIndex must be an integer.") from exc
        slot = str(item.get("slot") or "").strip()
        if not slot:
            raise ValidationError("cliInvocation.fileBindings slot is required.")
        name = safe_embedded_filename(item.get("name"), fallback="file")
        bindings.append(SessionFileBinding(argIndex=arg_index, slot=slot, name=name))
    return bindings


def _binding_to_json(binding: SessionFileBinding | Mapping[str, Any]) -> dict[str, Any]:
    if isinstance(binding, SessionFileBinding):
        return {
            "argIndex": binding.argIndex,
            "slot": binding.slot,
            "name": binding.name,
        }
    return {
        "argIndex": int(binding.get("argIndex", 0)),
        "slot": str(binding.get("slot", "")),
        "name": safe_embedded_filename(binding.get("name"), fallback="file"),
    }


def _parse_slot(slot: str) -> list[str | int]:
    normalized = str(slot or "").strip()
    if not normalized:
        raise ValidationError("Session slot cannot be empty.")
    parts: list[str | int] = []
    for raw_part in normalized.split("."):
        if not raw_part:
            raise ValidationError(f"Invalid session slot: {slot}")
        position = 0
        for match in _SLOT_PART_RE.finditer(raw_part):
            if match.start() != position:
                raise ValidationError(f"Invalid session slot: {slot}")
            position = match.end()
            key, index = match.groups()
            if key is not None:
                parts.append(key)
            elif index is not None:
                number = parse_ascii_nonnegative_integer(index)
                if number is None:
                    raise ValidationError(f"Invalid session slot: {slot}")
                parts.append(number)
        if position != len(raw_part):
            raise ValidationError(f"Invalid session slot: {slot}")
    return parts


def _assert_under_directory(path: Path, directory: Path) -> Path:
    resolved_directory = directory.resolve()
    resolved_path = path.resolve()
    try:
        resolved_path.relative_to(resolved_directory)
    except ValueError as exc:
        raise ValidationError("Embedded filename cannot be safely materialized.") from exc
    return resolved_path


def _decode_depth_header(header: Any) -> str | None:
    if header is None:
        return None
    if (
        not isinstance(header, list)
        or len(header) != len(_DEPTH_COLUMNS)
    ):
        raise ValidationError("Invalid embedded depth file header.")
    return "\t".join(str(value if value is not None else "") for value in header)


def _decode_depth_run(reference_name: str, run: Any, lines: list[str]) -> int:
    if not isinstance(run, list) or len(run) != 4 or not isinstance(run[3], list):
        raise ValidationError("Invalid embedded depth run.")
    start, step, count, depths = run
    for value in (start, step, count):
        if not isinstance(value, int) or value <= 0 or value > JS_MAX_SAFE_INTEGER:
            raise ValidationError("Invalid embedded depth coordinates.")
    if len(depths) != count:
        raise ValidationError("Invalid embedded depth coordinates.")
    for index, depth_value in enumerate(depths):
        position = start + step * index
        if position > JS_MAX_SAFE_INTEGER:
            raise ValidationError("Invalid embedded depth coordinate overflow.")
        lines.append(f"{reference_name}\t{position}\t{'' if depth_value is None else depth_value}")
    return count


def _json_clone(value: Any) -> Any:
    try:
        return json.loads(json.dumps(value))
    except (TypeError, ValueError):
        return copy.deepcopy(value)


def migrate_legacy_repeat_feature_shape_args(
    args: Sequence[str],
    *,
    session_version: int,
) -> list[str]:
    """Preserve the old repeat rectangle for non-canonical v27-30 replay.

    The shape options go after the recorded arguments, so no recorded argument moves: a file binding keeps pointing
    at its file's argument by its ``argIndex`` (OV-4425).
    """

    migrated = [str(arg) for arg in args]
    if int(session_version) > 30:
        return migrated
    features_raw = _option_value(migrated, "-k", "--features")
    effective_features = (
        {item.strip() for item in features_raw.split(",") if item.strip()}
        if features_raw is not None
        else set(LEGACY_FEATURE_TYPES)
    )
    recorded_shapes = _feature_shapes_from_cli_args(migrated)
    legacy_shapes = [
        f"{feature_type}={shape}"
        for feature_type, shape in LEGACY_FEATURE_SHAPES.items()
        if feature_type in effective_features and feature_type not in recorded_shapes
    ]
    for legacy_shape in legacy_shapes:
        migrated.extend(["--feature_shape", legacy_shape])
    return migrated


def _feature_shapes_from_cli_args(args: Sequence[str]) -> dict[str, str]:
    shapes: dict[str, str] = {}
    for assignment in _option_all_values(args, "--feature_shape", "--feature-shape"):
        feature_type, separator, shape = str(assignment).partition("=")
        feature_type = feature_type.strip()
        shape = shape.strip().lower()
        if separator and feature_type and shape in {
            "arrow",
            "rectangle",
            "underlay",
        }:
            shapes[feature_type] = shape
    return shapes


def _option_all_values(args: Sequence[str], *names: str) -> list[str]:
    values: list[str] = []
    for index, token in enumerate(args):
        text = str(token)
        for name in names:
            if text == name:
                if index + 1 < len(args):
                    values.append(str(args[index + 1]))
                break
            prefix = f"{name}="
            if text.startswith(prefix):
                values.append(text[len(prefix):])
                break
    return values


def _option_value(args: Sequence[str], *names: str) -> str | None:
    for index, token in enumerate(args):
        text = str(token)
        for name in names:
            prefix = f"{name}="
            if text.startswith(prefix):
                return text[len(prefix):]
            if text == name and index + 1 < len(args):
                return str(args[index + 1])
    return None


def _string_or_none(value: object) -> str | None:
    text = str(value or "").strip()
    return text or None


def _as_list(value: Any) -> list[Any]:
    if value is None:
        return []
    if isinstance(value, list):
        return value
    return [value]


__all__ = [
    "AnnotationTargetMigration",
    "HashRuleMigration",
    "CURRENT_SESSION_VERSION",
    "check_session_file_version",
    "RETIRED_RENDERED_ID_FEATURE_FIELDS",
    "CANONICAL_SESSION_MIN_VERSION",
    "DEPTH_FILE_ENCODING",
    "DEPTH_FILE_SCHEMA",
    "FEATURE_CATALOG_ENCODING",
    "FEATURE_CATALOG_SCHEMA",
    "FeatureEditMigration",
    "LEGACY_LOSAT_DERIVED_CACHE_SCHEMA",
    "LEGACY_PROTEIN_CANDIDATE_SCHEMA",
    "LOSAT_DERIVED_CACHE_SCHEMA",
    "NUCLEOTIDE_LOSAT_CACHE_SCHEMA",
    "PROTEIN_IDENTITY_MANIFEST_SCHEMA",
    "PROTEIN_LOSAT_CACHE_SCHEMA",
    "FILE_IMPORT_ORIGIN_SESSION_MIN_VERSION",
    "MODE_SCOPED_SESSION_MAX_VERSION",
    "MODE_SCOPED_SESSION_MIN_VERSION",
    "ROW_KEYED_LEGEND_SESSION_MIN_VERSION",
    "RULE_ROW_ID_LEGEND_SESSION_MIN_VERSION",
    "SESSION_FORMAT",
    "SUPPORTED_SESSION_VERSIONS",
    "SessionBuildContext",
    "SessionFileBinding",
    "SessionRunSpec",
    "build_session_json",
    "canonicalize_cli_invocation",
    "classify_raw_losat_cache_entry",
    "compact_session_feature_catalog",
    "decode_depth_payload",
    "empty_protein_identity_manifest",
    "expand_session_feature_catalog",
    "get_session_slot",
    "load_session",
    "materialize_embedded_file",
    "migrate_legacy_linear_comparison_draft_for_current_writer",
    "migrate_persisted_web_option_values",
    "migrate_persisted_web_state_field_names",
    "migrate_imported_linear_track_slots",
    "migrate_session_draft_values",
    "migrate_session_annotation_targets",
    "migrate_session_hash_rules",
    "request_less_hash_rules_need_drawn_hashes",
    "migrate_session_feature_edits",
    "migrate_legacy_repeat_feature_shape_args",
    "normalize_current_session_artifacts",
    "legend_edits_by_row_key",
    "safe_embedded_filename",
    "session_legend_edits_by_row_key",
    "stored_file_name",
    "file_resource_entry",
    "session_depth_source_widths",
    "session_mode",
    "session_to_cli_args",
    "split_draft_into_modes",
    "mode_split_palette_colors",
    "migrate_session_flat_draft",
    "SessionDraftMigration",
    "validate_session",
    "validate_current_session_artifacts",
    "validate_current_web_state_field_names",
]
