"""The features of a GFF3 file as gbdraw read them at dev f5d7be14f: the test oracle.

A frozen copy, taken from dev f5d7be14f, of the GFF3 feature path of
``gbdraw/io/genome.py`` ``parse_gff_fasta`` before its FASTA merge: BCBio-GFF's
``GFF.parse`` over ``gff3_stream`` of the lines ``read_gff3_text`` hands its
callback (with the mixed-separator repair ``_normalized_gff3_lines`` and
``_gff3_attributes`` of ``gbdraw/io/input_text.py``), then
``canonicalize_feature_types`` and ``_normalize_gff3_multipart_features`` (with
``_gff3_feature_id``, ``_merge_gff3_qualifiers``, ``_order_gff3_feature_group``
and ``_normalize_gff3_feature_list``) on each record. ``oracle_gff3_rows`` is the
flatten of ``scan_features_recursive(record.features, None)``.

gbdraw does not import this module. It imports from ``gbdraw`` only
``read_gff3_text``, the reader of a GFF3 file's lines, which stays: the parse it
pins may change, the oracle may not. Change it only to follow a BCBio-GFF or
Biopython change, never to follow gbdraw.
"""

from __future__ import annotations

import io
import itertools
import re
from collections.abc import Iterator
from os import PathLike

from BCBio import GFF
from Bio.SeqFeature import CompoundLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.io.record_sequences import read_gff3_text
from tests.utils.flat_file_oracle import canonicalize_feature_types

_LINE = re.compile(r"[^\n]*\n|[^\n]+\Z")


class LineStream:
    def __init__(self, pieces: Iterator[str]) -> None:
        self._pieces = iter(pieces)
        self._lines: Iterator[str] = iter(())

    def __iter__(self) -> Iterator[str]:
        yield from self._lines
        for piece in self._pieces:
            if piece.count("\n") > 1:
                self._lines = iter(_LINE.findall(piece))
                yield from self._lines
            elif piece:
                yield piece

    def __next__(self) -> str:
        line = self.readline()
        if not line:
            raise StopIteration
        return line

    def readline(self) -> str:
        line = next(self._lines, "")
        if line:
            return line
        for piece in self._pieces:
            if piece.count("\n") > 1:
                self._lines = iter(_LINE.findall(piece))
                return next(self._lines)
            if piece:
                return piece
        return ""

    def read(self, size: int = -1) -> str:
        if size == 0:
            return ""
        if size < 0:
            return "".join(itertools.chain(self._lines, self._pieces))
        raise io.UnsupportedOperation("read(size) of a line stream")


def _gff3_attributes(column: str) -> str:
    if " ;" not in column or "=" not in column.split(";", 1)[0]:
        return column
    return ";".join(part.strip() for part in column.split(";"))


def _normalized_gff3_lines(lines: Iterator[str]) -> Iterator[str]:
    for line in lines:
        if line.startswith("##FASTA"):
            yield line
            yield from lines
            return
        if not line.startswith("#") and line.count("\t") >= 8:
            columns = line.rstrip("\r\n").split("\t")
            attributes = _gff3_attributes(columns[8])
            if attributes != columns[8]:
                columns[8] = attributes
                line = "\t".join(columns) + "\n"
        yield line


def gff3_stream(lines: Iterator[str]) -> LineStream:
    return LineStream(_normalized_gff3_lines(lines))


def _gff3_feature_id(feature: SeqFeature) -> str | None:
    raw_id = feature.qualifiers.get("ID")
    if isinstance(raw_id, (list, tuple)):
        raw_id = raw_id[0] if raw_id else None
    feature_id = str(raw_id or "").strip()
    return feature_id or None


def _merge_gff3_qualifiers(features: list[SeqFeature]) -> dict:
    merged: dict = {}
    for feature in features:
        for key, raw_values in feature.qualifiers.items():
            values = list(raw_values) if isinstance(raw_values, (list, tuple)) else [raw_values]
            target_values = merged.setdefault(key, [])
            for value in values:
                if key == "phase" or value not in target_values:
                    target_values.append(value)
    return merged


def _order_gff3_feature_group(features: list[SeqFeature]) -> list[SeqFeature]:
    strands = {
        part.strand
        for feature in features
        for part in feature.location.parts
    }
    if strands not in ({1}, {-1}):
        return features

    def location_key(feature: SeqFeature) -> tuple[int, int]:
        parts = feature.location.parts
        return min(int(part.start) for part in parts), max(int(part.end) for part in parts)

    return sorted(features, key=location_key, reverse=strands == {-1})


def _normalize_gff3_feature_list(features: list[SeqFeature]) -> tuple[list[SeqFeature], int]:
    grouped_features: list[list[SeqFeature]] = []
    group_indexes: dict[tuple[str, str], int] = {}

    for feature in features:
        feature_id = _gff3_feature_id(feature)
        location = getattr(feature, "location", None)
        if feature_id is None or location is None:
            grouped_features.append([feature])
            continue

        key = (str(feature.type), feature_id)
        group_index = group_indexes.get(key)
        if group_index is None:
            group_indexes[key] = len(grouped_features)
            grouped_features.append([feature])
        else:
            grouped_features[group_index].append(feature)

    normalized: list[SeqFeature] = []
    merged_count = 0
    for feature_group in grouped_features:
        feature_group = _order_gff3_feature_group(feature_group)
        feature = feature_group[0]
        if len(feature_group) > 1:
            parts = [
                part
                for grouped_feature in feature_group
                for part in grouped_feature.location.parts
            ]
            feature.location = CompoundLocation(parts, operator="join")
            feature.qualifiers = _merge_gff3_qualifiers(feature_group)
            feature.id = _gff3_feature_id(feature) or feature.id
            feature.sub_features = [
                sub_feature
                for grouped_feature in feature_group
                for sub_feature in (getattr(grouped_feature, "sub_features", None) or [])
            ]
            merged_count += 1

        sub_features = getattr(feature, "sub_features", None) or []
        if sub_features:
            feature.sub_features, child_merge_count = _normalize_gff3_feature_list(sub_features)
            merged_count += child_merge_count
        normalized.append(feature)

    return normalized, merged_count


def _normalize_gff3_multipart_features(record: SeqRecord) -> SeqRecord:
    record.features, _merged_count = _normalize_gff3_feature_list(record.features)
    return record


def oracle_gff3_records(path: str | PathLike[str]) -> list[SeqRecord]:
    """The records of a GFF3 file as dev's ``parse_gff_fasta`` held them before the FASTA merge: BCBio's record
    order (sorted by id), features nested in ``sub_features``. BCBio's errors propagate."""

    gff_records = read_gff3_text(path, lambda lines: list(GFF.parse(gff3_stream(lines))))
    for record in gff_records:
        canonicalize_feature_types(record.features)
        _normalize_gff3_multipart_features(record)
    return gff_records


def _scan_features_recursive(features: list[SeqFeature]) -> list[SeqFeature]:
    filtered_list: list[SeqFeature] = []
    for feature in features:
        new_feature = SeqFeature(
            location=feature.location,
            type=feature.type,
            qualifiers=feature.qualifiers,
            id=feature.id,
        )
        filtered_list.append(new_feature)
        if feature.sub_features:
            filtered_list.extend(_scan_features_recursive(feature.sub_features))
    return filtered_list


def oracle_gff3_rows(record: SeqRecord) -> list[SeqFeature]:
    """A record's features flattened as dev's ``scan_features_recursive(features, None)`` flattens them: depth
    first, each parent before its children, a feature under two parents once under each."""

    return _scan_features_recursive(record.features)
