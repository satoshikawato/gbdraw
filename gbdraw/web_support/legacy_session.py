"""Worker entries for Web Load of an older Session.

A Session 27-44: one call returns its Session 51.

The Web shows the stored figure and makes this one call; the migrations
are Python's (:func:`gbdraw.session.drawings_document_from_legacy`). The
stored Results a Session 51 cannot hold (Sessions 27-39) come back beside
the document, by drawing ID; the Web shows them in memory and, as before,
saves none of them until one Generate (PD-OI-079). The reply also names the
file Result set each drawing took (``resultSetSources``), so Load keeps a
set's repair paths the file's own (D-15-130), and how many ``hash=``
annotation targets moved to their source feature, which Load's notice names
(``movedAnnotationTargets``, OV-2072), and the moves of the rule rows' Legend
edits to the rules' ids, by mode slice (``ruleRowRekeys``, OV-4380): the stored
Results still key those rows by caption, and Load moves them with these.

A Session 46-50, which the Web reads itself: a Linear drawing whose
committed LOSATP search its saved LOSAT rows answer takes the results of
those rows, as a Session 27-44's does in its move (OV-3545), so the browser,
which has no LOSAT, redraws it before the first Generate; a Circular drawing
the gbdraw command drew takes the definition font size its command set, as
every Python reader of the file reads it (OV-3323); and a Session that stores
no file name (a CLI Session) takes the name each file is shown by, the file the
command read, as a Session 27-44's move stores it.
"""

from __future__ import annotations

import base64
import json
from typing import TypedDict, cast

from gbdraw.session import (
    LegacyResultSetSources,
    StoredResults,
    drawings_document_from_legacy,
    mode_scoped_saved_protein_results,
)
from gbdraw.session_contract import CanonicalRequestJson, GbdrawSession51
from gbdraw.session_io import FileLegendRowLists, LegendRuleRowRekey, SessionResources
from gbdraw.session_migration import DraftMigrationRepair
from gbdraw.web_support.error_adapter import serialize_web_error

# The Worker operation of this entry. The error adapter reports it as
# ``unknown`` until the Web registers it with its Worker protocol (B2d-4):
# the Python and Web operation lists are checked equal.
UPGRADE_LEGACY_SESSION_OPERATION = "upgradeLegacySession"
STORE_SAVED_PROTEIN_RESULTS_OPERATION = "storeSavedProteinResults"


class LegacySessionDrawings(TypedDict):
    """The Session 51 of a Session 27-44, the stored Results it cannot hold,
    the file Result set each drawing took, the Load repairs, the count of
    moved annotation targets, and the moves of the rule rows' Legend edits."""

    document: GbdrawSession51
    storedResults: StoredResults
    resultSetSources: LegacyResultSetSources
    warnings: list[DraftMigrationRepair]
    movedAnnotationTargets: int
    ruleRowRekeys: list[LegendRuleRowRekey]


def legacy_session_to_drawings_json(
    document_json: str, stored_request_schema_json: str, legend_row_lists_json: str
) -> str:
    """``{"document": <Session 51>, "storedResults": {<drawing ID>: [...]},
    "resultSetSources": {<drawing ID>: ""}, "warnings": [...],
    "movedAnnotationTargets": <count>, "ruleRowRekeys": [...]}`` for a Session
    27-44 as JSON.

    ``stored_request_schema_json`` is the schema of the request the file
    stored (an integer, or ``null`` to read it from the document's request):
    Web Load's reader read the request it sends. ``legend_row_lists_json``
    is the row lists of the file's Legend that the mode split moves, as the
    file holds them (``FileLegendRowLists``, an object of no other key), which
    only the move of the rule rows reads (OV-4762).

    A Session this step cannot move returns ``{"error": ...}`` in the shape
    of :func:`gbdraw.web_support.error_adapter.serialize_web_error`.
    """

    try:
        stored_request_schema = json.loads(stored_request_schema_json)
        if stored_request_schema is not None and type(stored_request_schema) is not int:
            raise ValueError("The stored request schema must be an integer or null.")
        legend_rows = json.loads(legend_row_lists_json)
        if not isinstance(legend_rows, dict) or not legend_rows.keys() <= FileLegendRowLists.__optional_keys__:
            raise ValueError(
                "The Legend row lists must be an object of "
                + ", ".join(sorted(FileLegendRowLists.__optional_keys__)) + "."
            )
        legacy = drawings_document_from_legacy(
            json.loads(document_json), stored_request_schema=stored_request_schema,
            legend_rows=cast(FileLegendRowLists, legend_rows),
        )
    except Exception as exc:
        return json.dumps(
            {"error": serialize_web_error(exc, operation=UPGRADE_LEGACY_SESSION_OPERATION, stage="helper")}
        )
    document = cast(GbdrawSession51, {**legacy.document, "resources": _embedded(legacy.resources)})
    payload: LegacySessionDrawings = {
        "document": document,
        "storedResults": legacy.stored_results,
        "resultSetSources": legacy.result_set_sources,
        "warnings": list(legacy.repairs),
        "movedAnnotationTargets": legacy.moved_annotation_targets,
        "ruleRowRekeys": list(legacy.rule_row_rekeys),
    }
    return json.dumps(payload)


def _embedded(resources: SessionResources) -> dict[str, dict[str, object]]:
    # The Web reads the resources of a reply as it reads a JSON Session's:
    # each with its bytes in base64 (``services/session-resource-backing.js``).
    return {
        resource_id: {**descriptor, "encoding": "base64",
                      "data": base64.b64encode(resources.read(resource_id)).decode("ascii")}
        for resource_id, descriptor in resources.descriptors.items()
    }


class SavedProteinResultRequests(TypedDict):
    """The committed requests of a Session 46-50 that Python's reader changes
    (the results of their saved LOSAT rows, a Circular CLI command's definition
    font size), by drawing ID (the drawing's mode), the resources they add, by
    ID, with their bytes, and the name each file is shown by where the Session
    stores none, by resource ID."""

    requests: dict[str, CanonicalRequestJson]
    resources: dict[str, dict[str, object]]
    resourceOriginalNames: dict[str, str]


def saved_protein_results_json(document_json: str) -> str:
    """``{"requests": {<drawing ID>: <request>}, "resources": {<ID>: ...},
    "resourceOriginalNames": {<ID>: <name>}}`` for a Session 46-50 as JSON
    (:func:`gbdraw.session.mode_scoped_saved_protein_results`): the first two
    empty when no request changes, the names empty when the Session stores its
    own.

    A Session this step cannot read returns ``{"error": ...}`` in the shape
    of :func:`gbdraw.web_support.error_adapter.serialize_web_error`.
    """

    try:
        saved = mode_scoped_saved_protein_results(json.loads(document_json))
    except Exception as exc:
        return json.dumps(
            {"error": serialize_web_error(exc, operation=STORE_SAVED_PROTEIN_RESULTS_OPERATION, stage="helper")}
        )
    payload: SavedProteinResultRequests = {
        "requests": saved.requests,
        "resources": _embedded(saved.resources),
        "resourceOriginalNames": saved.resource_original_names,
    }
    return json.dumps(payload)


__all__ = [
    "LegacySessionDrawings",
    "STORE_SAVED_PROTEIN_RESULTS_OPERATION",
    "SavedProteinResultRequests",
    "UPGRADE_LEGACY_SESSION_OPERATION",
    "legacy_session_to_drawings_json",
    "saved_protein_results_json",
]
