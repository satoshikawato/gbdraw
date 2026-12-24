"""Worker helper that names the features a record keeps across a new version of its file (OV-4034).

A Replace can give a card a file whose records continue the records of its
file then under other record IDs (a new version of the same accession). A
feature's biological feature ID hashes its record ID, so every feature edit
of such a record names IDs the new file does not have. Before a Generate
builds its request, the page sends the file the committed request drew, the
card's file now, and the records that continue one another (by place in each
file, as the page's ``continuedRecordPlaces`` pairs them). Python reads both
files with the loader the render reads them with and answers, for each pair,
the new ID of each feature that continues (``continued_feature_ids``). It
renders nothing.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path
from typing import TypedDict

from gbdraw.api.request_render import load_render_source_records
from gbdraw.exceptions import ValidationError
from gbdraw.features.source import SourceFeatureCatalog, continued_feature_ids
from gbdraw.session_request_codec import decode_record_source, describe_record_source_files


class ContinuedFeatureIdsReply(TypedDict):
    """``maps[k]``: for pair ``k``, each feature ID of the earlier record whose feature continues, with its new ID."""

    maps: list[dict[str, str]]


def _protocol_error(message: str) -> ValidationError:
    return ValidationError(message, diagnostic={"code": "HELPER_PROTOCOL"})


def _source_catalogs(kind: object, paths: object, side: str) -> tuple[SourceFeatureCatalog, ...]:
    """The source feature catalogs of one file's records, in file order, as the render reads the file."""

    files = describe_record_source_files().get(str(kind))
    if files is None or not isinstance(paths, list) or len(paths) != len(files):
        raise _protocol_error(f"The {side} source needs a record source kind and one file per file it reads.")
    resource_paths = {f"{side}-{index}": Path(str(path)) for index, path in enumerate(paths)}
    source = decode_record_source(
        {"kind": kind, **{file["field"]: f"{side}-{index}" for index, file in enumerate(files)}},
        path=side,
        resource_paths=resource_paths,
    )
    parsed = load_render_source_records(source)
    return tuple(parsed.source_features(index) for index in range(len(parsed.headers)))


def continued_feature_ids_of_files(
    previous_kind: str,
    previous_paths: Sequence[str],
    next_kind: str,
    next_paths: Sequence[str],
    pairs: object,
) -> ContinuedFeatureIdsReply:
    """For each ``[previous record index, next record index]`` of ``pairs``, the feature IDs that continue."""

    previous = _source_catalogs(previous_kind, list(previous_paths), "previous")
    current = _source_catalogs(next_kind, list(next_paths), "next")
    if not isinstance(pairs, list) or not all(
        isinstance(pair, list) and len(pair) == 2 and all(type(index) is int for index in pair)
        and 0 <= pair[0] < len(previous) and 0 <= pair[1] < len(current)
        for pair in pairs
    ):
        raise _protocol_error("Each pair names a record of the previous file and one of the next file by index.")
    return {"maps": [continued_feature_ids(previous[before], current[after]) for before, after in pairs]}


def continued_feature_ids_json(
    previous_kind: str,
    previous_paths_json: str,
    next_kind: str,
    next_paths_json: str,
    pairs_json: str,
) -> str:
    """JSON boundary of the diagram Worker."""

    return json.dumps(
        continued_feature_ids_of_files(
            str(previous_kind),
            json.loads(str(previous_paths_json)),
            str(next_kind),
            json.loads(str(next_paths_json)),
            json.loads(str(pairs_json)),
        )
    )


__all__ = [
    "ContinuedFeatureIdsReply",
    "continued_feature_ids_json",
    "continued_feature_ids_of_files",
]
