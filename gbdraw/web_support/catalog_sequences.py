"""Worker helpers that read the sequences the feature catalog does not store (D5, PD-OI for
``web.feature-sequence.on-demand``).

The page sends the request the shown Result was made from (the committed request, with its staged resources), as for
Copy FASTA of Select region (``record_spans.py``). Python resolves the records as the render does and reads:

- ``read_feature_sequences``: the sequences of features named by identity (record key and biological feature ID),
  from ``feature_sequence_payload``, the one producer: the Sequence tab, member Copy and Download, and the sequence
  fields of Feature search.
- ``read_match_sequences``: the bases of match spans, on the displayed strand of a drawn record (named by its record
  key) or of a comparison FASTA record (named by its source and record ID): the Copy and FASTA of a match popup.
- ``read_embed_catalog_item``: a stored catalog item with every sequence an exported Interactive SVG embeds, in the
  export encoding (``embed_catalog_item``); ``read_embed_catalog_part`` reads one part of it (the rows of some records
  and the whole-record sources they own, ``embed_catalog_part``), which the Web export reads in parts of bounded size, as
  the export's text (``read_embed_sequences_json``).
- ``evaluate_catalog_rules``: the color, visibility or label rules each feature of the drawn records matches, over
  every source feature of the request, drawn or not (``rule_matching.evaluate_rules``, the one matcher), answered
  by identity; ``synthesize_catalog_color_rules``: the next color rule table of an edit of features named by
  identity (``rule_matching.synthesize_color_rules``).

Nothing is found by caption, label or display text.
"""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Mapping, Sequence
from typing import Literal, TypedDict, cast, final

from Bio.SeqRecord import SeqRecord

from gbdraw.api.diagram import label_priority_map
from gbdraw.api.prepared import RECORD_IDENTITY_TAG, prepared_value_identity
from gbdraw.api.record_planning import ResolvedRecordCollection
from gbdraw.api.request_render import load_comparison_sequence_records, resolve_request_records
from gbdraw.api.requests import DiagramRequest, LinearDiagramRequest
from gbdraw.contract_shapes import Shape
from gbdraw.core.record_metadata import _iter_source_features
from gbdraw.core.text import xml_safe_text
from gbdraw.exceptions import ValidationError
from gbdraw.features.ids import biological_feature_ids
from gbdraw.features.source import FeatureIdentity, resolve_feature_identities
from gbdraw.labels.filtering import priority_label
from gbdraw.render.interactive_svg import CatalogSequenceRecords
from gbdraw.session_request_codec import decode_canonical_request
from gbdraw.web_support.feature_catalog import (
    ComparisonMatchSpan,
    EmbedCatalogPart,
    MatchSpanInput,
    MatchSpanReason,
    RecordMatchSpan,
    ReferenceMatchSpan,
    SpanCoordinate,
    embed_catalog_item,
    embed_catalog_part,
    embed_json_text,
    match_sequence_sources,
    match_span_source,
    read_match_span,
    registered_match_sources,
    span_reason,
)
from gbdraw.web_support.feature_metadata import feature_selector_values, feature_sequence_payload
from gbdraw.web_support.rule_matching import (
    ColorRuleInput,
    ColorRuleRow,
    JoinedLegendRow,
    LabelRuleRow,
    MatchFeature,
    RuleFeatureSelector,
    SynthesizedColorRules,
    VisibilityRuleRow,
    color_edit,
    describe_rule_helpers,
    evaluate_rules,
    match_feature,
    synthesize_color_rules,
)


@final
class FeatureSequenceInput(TypedDict):
    """One feature, by identity: the record key and the biological feature ID of the catalog row."""

    recordKey: str
    biologicalFeatureId: str


class FeatureSequencesOf(TypedDict):
    """One feature's sequences (``FeatureSequences`` of ``feature_metadata``) with the identity asked."""

    recordKey: str
    biologicalFeatureId: str
    nucleotideSequence: str
    aminoAcidSequence: str
    sequenceWarnings: list[str]


class FeatureSequencesReply(TypedDict):
    """The features in the order asked."""

    features: list[FeatureSequencesOf]


class MatchSpanSequence(TypedDict):
    """The bases of one span, on its strand (``orientation``), or why they cannot be read (``reason``);
    ``sourceLength`` is the length of the record the span reads (0 when no record is found)."""

    status: Literal["ok", "unavailable"]
    reason: MatchSpanReason | None
    recordId: str
    orientation: Literal["+", "-"]
    length: int
    sequence: str
    sourceLength: int


class MatchSequencesReply(TypedDict):
    """The spans in the order asked."""

    spans: list[MatchSpanSequence]


def _protocol_error(message: str) -> ValidationError:
    return ValidationError(message, diagnostic={"code": "HELPER_PROTOCOL"})


def _feature_inputs(value: object) -> list[FeatureSequenceInput]:
    if not isinstance(value, list) or not value:
        raise _protocol_error("A feature sequence read needs a list of features.")
    features: list[FeatureSequenceInput] = []
    for item in value:
        if not (
            isinstance(item, Mapping)
            and set(item) == {"recordKey", "biologicalFeatureId"}
            and all(isinstance(item[key], str) and item[key] for key in ("recordKey", "biologicalFeatureId"))
        ):
            raise _protocol_error("A feature needs a record key and a biological feature ID.")
        features.append({"recordKey": item["recordKey"], "biologicalFeatureId": item["biologicalFeatureId"]})
    if len({(item["recordKey"], item["biologicalFeatureId"]) for item in features}) != len(features):
        raise _protocol_error("A feature sequence read names each feature once.")
    return features


def _span_coordinate(value: object) -> SpanCoordinate:
    """A whole number (JSON writes one of 1e21 or more in exponent form, which reads as a float), or ``None``."""

    if value is None or type(value) is int:
        return value
    if type(value) is float and value.is_integer():
        return int(value)
    raise _protocol_error("A match span needs a start and an end.")


def _span_inputs(value: object) -> list[MatchSpanInput]:
    if not isinstance(value, list) or not value:
        raise _protocol_error("A match sequence read needs a list of spans.")
    spans: list[MatchSpanInput] = []
    for item in value:
        if not isinstance(item, Mapping) or not {"start", "end"} <= set(item):
            raise _protocol_error("A match span needs a start and an end.")
        start, end = _span_coordinate(item["start"]), _span_coordinate(item["end"])
        if (
            set(item) == {"kind", "recordKey", "recordId", "start", "end"}
            and item["kind"] == "record"
            and isinstance(item["recordKey"], str)
            and isinstance(item["recordId"], str)
        ):
            spans.append({
                "kind": "record", "recordKey": item["recordKey"], "recordId": item["recordId"], "start": start, "end": end,
            })
        elif (
            set(item) == {"kind", "recordId", "recordKey", "start", "end"}
            and item["kind"] == "reference"
            and isinstance(item["recordId"], str)
            and (item["recordKey"] is None or isinstance(item["recordKey"], str))
        ):
            spans.append({
                "kind": "reference", "recordId": item["recordId"], "recordKey": item["recordKey"], "start": start, "end": end,
            })
        elif (
            set(item) == {"kind", "sourceIndex", "recordId", "start", "end"}
            and item["kind"] == "comparison"
            and (item["sourceIndex"] is None or type(item["sourceIndex"]) is int)
            and isinstance(item["recordId"], str)
        ):
            spans.append({
                "kind": "comparison", "sourceIndex": item["sourceIndex"], "recordId": item["recordId"],
                "start": start, "end": end,
            })
        else:
            raise _protocol_error(
                "A match span names a drawn record by key or ID, or a comparison record by source and ID."
            )
    return spans


def _committed_records(
    request_payload: Mapping[str, object],
    resource_paths: Mapping[str, str],
    output_directory: str,
) -> tuple[DiagramRequest, ResolvedRecordCollection]:
    request = decode_canonical_request(request_payload, resource_paths=resource_paths, output_directory=output_directory)
    return request, resolve_request_records(request)


def _sequence_records(
    request: DiagramRequest,
    collection: ResolvedRecordCollection,
    unit_keys: Sequence[str] | None = None,
) -> CatalogSequenceRecords:
    """The drawn units (all, or those of ``unit_keys`` in that order) and comparison records of a request."""

    units = {item.record_key: index for index, item in enumerate(collection.provenance)}
    if unit_keys is None:
        indexes = list(range(len(collection.records)))
    else:
        missing = [key for key in unit_keys if key not in units]
        if missing:
            raise ValidationError(
                f"The drawing has no record {missing[0]!r}.",
                diagnostic={"code": "INPUT_INVALID", "field": "record_selector"},
            )
        indexes = [units[key] for key in unit_keys]
    return CatalogSequenceRecords(
        mode="linear" if isinstance(request, LinearDiagramRequest) else "circular",
        records=tuple(collection.records[index] for index in indexes),
        unit_keys=tuple(collection.provenance[index].record_key for index in indexes),
        comparison_records=load_comparison_sequence_records(request),
    )


def read_feature_sequences(
    request_payload: Mapping[str, object],
    resource_paths: Mapping[str, str],
    output_directory: str,
    features: Sequence[FeatureSequenceInput],
) -> FeatureSequencesReply:
    """The sequences of ``features`` of the records that the canonical request ``request_payload`` draws."""

    asked = _feature_inputs(list(features))
    _request, collection = _committed_records(request_payload, resource_paths, output_directory)
    identities = [FeatureIdentity(record_key=item["recordKey"], biological_feature_id=item["biologicalFeatureId"]) for item in asked]
    bindings = resolve_feature_identities(
        records=collection.records,
        record_keys=tuple(item.record_identity_key for item in collection.provenance),
        source_catalogs=tuple(item.source_feature_catalog for item in collection.provenance),
        identities=identities,
    )
    read: list[FeatureSequencesOf] = []
    for item, identity in zip(asked, identities, strict=True):
        # A feature drawn in several windows of its record is one feature: the first unit that has it (D-18).
        binding = bindings[identity][0]
        if binding.status != "present" or binding.feature is None:
            # The code of the binding owner (``resolve_feature_identities``) for a record key outside the request.
            raise ValidationError(
                f"The drawing has no feature {identity.biological_feature_id!r} in {identity.record_key!r}"
                f" ({binding.status.replace('_', ' ')}).",
                diagnostic={"code": "FEATURE_IDENTITY"},
            )
        read.append({**item, **feature_sequence_payload(binding.feature, collection.records[binding.record_index])})
    return {"features": read}


def read_match_sequences(
    request_payload: Mapping[str, object],
    resource_paths: Mapping[str, str],
    output_directory: str,
    spans: Sequence[MatchSpanInput],
) -> MatchSequencesReply:
    """The bases of match ``spans`` of the drawn or comparison records of the canonical request ``request_payload``."""

    asked = _span_inputs(list(spans))
    request, collection = _committed_records(request_payload, resource_paths, output_directory)
    records = _sequence_records(request, collection)
    sources = registered_match_sources(match_sequence_sources(records))
    read: list[MatchSpanSequence] = []
    for span in asked:
        start, end = span["start"], span["end"]
        # A coordinate that is not whole has no strand; the page shows its own for that span.
        orientation: Literal["+", "-"] = "-" if start is not None and end is not None and start > end else "+"
        source, reason = match_span_source(records, sources, span)
        sequence = "" if source is None else cast("str", source["sequence"])
        reason = reason or span_reason(sequence, start, end)
        bases = (
            None if source is None or reason or start is None or end is None
            else read_match_span(sequence, start, end)
        )
        if source is None or bases is None:
            read.append({
                "status": "unavailable", "reason": reason or "OUT_OF_RANGE",
                "recordId": "" if source is None else str(source["recordId"]),
                "orientation": orientation, "length": 0, "sequence": "", "sourceLength": len(sequence),
            })
            continue
        read.append({
            "status": "ok", "reason": None, "recordId": str(source["recordId"]),
            "orientation": orientation, "length": len(bases), "sequence": bases, "sourceLength": len(sequence),
        })
    return {"spans": read}


def read_embed_catalog_item(
    request_payload: Mapping[str, object],
    resource_paths: Mapping[str, str],
    output_directory: str,
    item: Mapping[str, object],
) -> dict[str, object]:
    """The stored catalog ``item`` of a Result of the canonical request, with the sequences an exported Interactive
    SVG embeds, in the export encoding (``embed_catalog_item``, the encoder the CLI export uses)."""

    if not isinstance(item, Mapping) or not isinstance(item.get("recordKeys"), list):
        raise _protocol_error("An embed read needs a stored catalog item.")
    request, collection = _committed_records(request_payload, resource_paths, output_directory)
    unit_keys = [str(key) for key in cast("list[object]", item["recordKeys"])]
    return embed_catalog_item(item, _sequence_records(request, collection, unit_keys))


@final
class EmbedPartInput(TypedDict):
    """Which whole-record sources a part of the export returns: those of the records named by record key
    (``sourcesOf``) and, with ``comparisonSources``, those of the comparison FASTA records."""

    sourcesOf: list[str]
    comparisonSources: bool


@final
class EmbeddedSourceText(TypedDict):
    """A whole-record source of an export part as the export's text, with its place among the item's sources."""

    index: int
    source: str


@final
class EmbedPartText(TypedDict):
    """The reply of one export part (``read_embed_sequences_json``): its rows and sources as the text the file
    embeds (``embed_json_text``), so neither the Worker nor the page parses them; ``biologicalFeatures`` is the rows'
    text joined by commas, ``rowCount`` their number; ``matchSpanReads`` is the text of what the item's match spans
    read, in the part that holds the comparison sources (None in the others and when no match names a span), whose
    ``sourceCount`` also counts the sources only a span reads."""

    biologicalFeatures: str
    rowCount: int
    sequenceSources: list[EmbeddedSourceText]
    sourceCount: int
    matchSpanReads: str | None


def _embed_part_input(value: object) -> EmbedPartInput:
    if not (
        isinstance(value, Mapping)
        and set(value) == {"sourcesOf", "comparisonSources"}
        and isinstance(value["sourcesOf"], list)
        and all(isinstance(key, str) and key for key in value["sourcesOf"])
        and isinstance(value["comparisonSources"], bool)
    ):
        raise _protocol_error("An embed part names the records whose sources it returns.")
    return {"sourcesOf": list(value["sourcesOf"]), "comparisonSources": value["comparisonSources"]}


def read_embed_catalog_part(
    request_payload: Mapping[str, object],
    resource_paths: Mapping[str, str],
    output_directory: str,
    item: Mapping[str, object],
    part: Mapping[str, object],
) -> EmbedCatalogPart:
    """A part of the export encoding of a stored catalog item (``embed_catalog_part``): ``item`` holds the item's
    ``recordKeys``, ``windowOf`` and ``comparisonMatches`` and the ``biologicalFeatures`` of the part; ``part`` names the
    records whose whole-record sources it returns."""

    if not (
        isinstance(item, Mapping)
        and isinstance(item.get("recordKeys"), list)
        and isinstance(item.get("biologicalFeatures"), list)
    ):
        raise _protocol_error("An embed read needs the rows of a stored catalog item.")
    asked = _embed_part_input(part)
    request, collection = _committed_records(request_payload, resource_paths, output_directory)
    unit_keys = [str(key) for key in cast("list[object]", item["recordKeys"])]
    return embed_catalog_part(
        item, _sequence_records(request, collection, unit_keys),
        source_record_keys=asked["sourcesOf"], comparison_sources=asked["comparisonSources"],
    )


# `whitelist` checks a Label whitelist's table text as Generate reads and compiles it, and matches nothing.
RuleKind = Literal["color", "visibility", "label", "whitelist"]
# The rules of one kind, in table order; a Label whitelist is its table text.
CatalogRules = Sequence[ColorRuleInput] | Sequence[VisibilityRuleRow] | Sequence[LabelRuleRow] | str
# A row of the drawn records, by identity: its record key and its biological feature ID.
RowIdentity = tuple[str, str]


@final
class CatalogRuleLabel(TypedDict):
    """The label text a drawn feature shows (its record key and biological feature ID): what a label rule reads."""

    recordKey: str
    biologicalFeatureId: str
    text: str


class RecordRuleMatches(TypedDict):
    """The rule matches of the rows of one record (``recordKey``, the catalog's): for each rule, by its index in the
    rules asked, the biological feature IDs, sorted, of the rows it matches (``matches``: color and visibility), the
    rank of each of those color matches (``priorities``, aligned with ``matches``), and the rows it decides
    (``winners``: the first color rule a row matches, the label rule that gives a row its label). A list the kind
    does not answer is empty."""

    recordKey: str
    matches: list[list[str]]
    priorities: list[list[int]]
    winners: list[list[str]]


class CatalogRuleMatches(TypedDict):
    """Every record of the drawing, in drawn order, with its rows' rule matches."""

    records: list[RecordRuleMatches]


@final
class CatalogColorEdit(TypedDict):
    """A color edit (``rule_matching.ColorEdit``) of rows of the drawn records named by identity: ``selected`` and
    ``drawn`` name them as :class:`FeatureSequenceInput` does; ``labels`` holds the label texts each selected
    feature shows, in the same order."""

    scope: Literal["group", "row", "features", "reset"]
    selected: list[FeatureSequenceInput]
    labels: list[list[str]]
    rules: list[ColorRuleRow]
    color: str
    caption: str
    joins: JoinedLegendRow | None
    drawn: list[FeatureSequenceInput] | None
    palette: dict[str, str]


def _rule_rows(collection: ResolvedRecordCollection) -> dict[RowIdentity, MatchFeature]:
    """Every source feature of the drawn records, drawn or not, by identity, as Generate's matchers read it: its
    qualifiers and source hash as the extractor writes them, and the location values of its drawn record
    (``feature_selector_values``). A feature that several windows of its record draw is one row, from its first
    unit (OV-2717). A feature without a biological feature ID (no source location) has no identity and no row."""

    rows: dict[RowIdentity, MatchFeature] = {}
    for record, provenance in zip(collection.records, collection.provenance, strict=True):
        record_key = provenance.record_identity_key
        biological_id_of = biological_feature_ids(record)
        for feature in _iter_source_features(record.features):
            biological_id = biological_id_of(feature)
            if biological_id is None or (record_key, biological_id) in rows:
                continue
            selector, source_hash, drawn = feature_selector_values(feature, record)
            rows[(record_key, biological_id)] = match_feature(
                str(feature.type), str(record.id or ""), cast("dict[str, list[str]]", selector["qualifiers"]),
                RuleFeatureSelector(hash=source_hash or None, record_key=record_key, feature_id=biological_id,
                                    location=drawn["location"], record_location=drawn["recordLocation"]),
            )
    return rows


def rule_rows_revision(records: Sequence[SeqRecord]) -> str | None:
    """Name the rule rows of the drawn ``records`` (:func:`_rule_rows`), the records a render drew, in drawn order:
    equal revisions name equal rows. A row reads only its record and the key of the unit that draws it, and the
    prepared identity of each resolved record names both: its source content, the record selection, crop, windows,
    orientation and record key that cut it, and the feature types a GFF3 source loads (``request_render``). Label
    text, label visibility and colors shape no record, so they keep the revision; a visibility row changes it only
    when it makes a GFF3 source load another feature type. ``None`` when a record has
    no such identity (a render without the prepared input cache): no revision is named."""

    identities = tuple(prepared_value_identity(record) for record in records)
    if not identities or not all(isinstance(item, tuple) and item[:1] == (RECORD_IDENTITY_TAG,) for item in identities):
        return None
    return hashlib.sha256(repr(identities).encode("utf-8")).hexdigest()


@final
class StoredRuleRow(TypedDict):
    """A row of a Result shown without its request (a Session that cannot Generate), as the Session stores it
    (``feature``, one of its extracted or biological features), under the identity the page names it by in the
    read and its reply (``recordKey``, ``biologicalFeatureId``)."""

    recordKey: str
    biologicalFeatureId: str
    feature: dict[str, object]


def _js_string(value: object) -> str:
    """``String(value)`` of a JSON value, as the page wrote it."""

    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    if isinstance(value, list):
        return ",".join("" if item is None else _js_string(item) for item in value)
    if isinstance(value, Mapping):
        return "[object Object]"
    return str(value)


def _first_text(*values: object) -> str:
    """The first non-empty trimmed text of ``values``, lists read item by item (the page's ``firstText``)."""

    for value in values:
        found = _first_text(*value) if isinstance(value, list) else "" if value is None else _js_string(value).strip()
        if found:
            return found
    return ""


def _stored_qualifiers(feature: Mapping[str, object], selector: Mapping[str, object]) -> dict[str, list[str]]:
    chosen = next((value for value in (selector.get("qualifiers"), feature.get("qualifiers"))
                   if value or isinstance(value, (list, Mapping))), None)
    qualifiers = chosen if isinstance(chosen, Mapping) else {}
    return {str(key): [_js_string(value) for value in (values if isinstance(values, list) else [values])
                       if value is not None] for key, values in qualifiers.items()}


_STRAND_TOKENS = {**dict.fromkeys(("+", "positive", "plus", "forward", "1"), "+"),
                  **dict.fromkeys(("-", "negative", "minus", "reverse", "-1"), "-")}


def _stored_location(feature: Mapping[str, object], selector: Mapping[str, object], record: str) -> tuple[str, str]:
    """The location and record location the stored selector holds, else those of the stored start, end and
    strand (the page's ``normalizeFeatureSelectorMetadata``)."""

    start, end = feature.get("start"), feature.get("end")
    location = _first_text(selector.get("location"), feature.get("location"),
                           f"{_js_string(start)}..{_js_string(end)}" if start is not None and end is not None else "")
    record_location = _first_text(selector.get("record_location"), feature.get("recordLocation"))
    if record_location:
        return location, record_location
    strand = _STRAND_TOKENS.get(_first_text(feature.get("strand")).lower(), "undefined")
    return location, f"{record}:{_first_text(feature.get('position'), f'{location}:{strand}' if location else '')}"


_RENDERED_SUFFIXES = (re.compile(r"__instance_.*\Z"), re.compile(r"_record_[0-9]+\Z", re.IGNORECASE))
_RENDERED_ID_KEYS = ("rendered_svg_id", "renderedSvgId", "rendered_feature_svg_id", "renderedFeatureSvgId", "svg_id",
                     "svgId")
# The page's stable feature ID, ending in its feature ID (``featureId``, ``feature_id``, ``id``; the ``svg_id`` and
# selector hash it reads first are read before these keys).
_STABLE_ID_KEYS = ("stable_svg_id", "stableSvgId", "stableFeatureSvgId", "stable_feature_id", "stableFeatureId",
                   "feature_hash", "hash", "featureId", "feature_id", "id")


def _stored_selector(feature: Mapping[str, object], selector: Mapping[str, object], record: str) -> RuleFeatureSelector:
    """The selector the page read of a stored row (``buildRuleFeaturePayload``): its drawn selector; no location when
    it lost its drawn selector and the hash it was drawn with is not its stored one; else the stored values. Its
    catalog identity is the row's own; a row without one has no instance, as the page matched it."""

    rendered = _first_text(*(feature.get(key) for key in _RENDERED_ID_KEYS))
    for suffix in _RENDERED_SUFFIXES:
        rendered = suffix.sub("", rendered)
    color_hash = _first_text(selector.get("hash")) or rendered
    identity = [value if isinstance(value, str) and value else None
                for value in (feature.get("record_key"), feature.get("biological_feature_id"))]
    drawn = feature.get("drawnSelector")
    if isinstance(drawn, (Mapping, list)) or bool(drawn):  # JavaScript truth: any object
        values = drawn if isinstance(drawn, Mapping) else {}
        found: tuple[str | None, object, object] = (color_hash or None, values.get("location"), values.get("recordLocation"))
    elif "drawnSelector" in feature and drawn is None and rendered != _js_string(selector.get("hash") or ""):
        found = (color_hash or None, None, None)
    else:
        found = (color_hash or _first_text(selector.get("hash"), *(feature.get(key) for key in _STABLE_ID_KEYS)),
                 *_stored_location(feature, selector, record))
    hash_, location, record_location = found
    return RuleFeatureSelector(hash=hash_, record_key=identity[0], feature_id=identity[1],
                               location=location if isinstance(location, str) else None,
                               record_location=record_location if isinstance(record_location, str) else None)


def _stored_rule_rows(value: object) -> dict[RowIdentity, MatchFeature]:
    """The rule rows of the stored rows ``value`` (:class:`StoredRuleRow`), by the identity each is named by, in the
    order given, read as the page read them; the one matcher then reads them as it reads the rows of a request."""

    if value is None:
        return {}
    if not isinstance(value, list):
        raise _protocol_error("Stored rule rows come as a list.")
    rows: dict[RowIdentity, MatchFeature] = {}
    for item in value:
        identity, feature = _identity_of(item, "A stored rule row"), cast("Mapping[str, object]", item).get("feature")
        if not isinstance(feature, Mapping) or identity in rows:
            raise _protocol_error("A stored rule row holds its stored feature, under an identity of its own.")
        stored = feature.get("selector")
        selector = stored if isinstance(stored, Mapping) else {}
        record = _first_text(*(feature.get(key) for key in ("record_id", "recordId", "record", "record_id_text")))
        rows[identity] = match_feature(
            _first_text(*(feature.get(key) for key in ("type", "featureType", "feature_type"))), record,
            _stored_qualifiers(feature, selector), _stored_selector(feature, selector, record))
    return rows


def _rows_of(
    request_payload: Mapping[str, object] | None, resource_paths: Mapping[str, str], output_directory: str,
    stored_rows: Sequence[StoredRuleRow] | None,
) -> tuple[dict[RowIdentity, MatchFeature], list[str], DiagramRequest | None]:
    """The rule rows and the record keys, in drawn order, of the shown Result, and its request: those of the records
    its request draws (:func:`_rule_rows`), else its stored rows (:func:`_stored_rule_rows`, no request); none
    without either."""

    if request_payload is None:
        rows = _stored_rule_rows(stored_rows)
        return rows, list(dict.fromkeys(record_key for record_key, _feature_id in rows)), None
    if stored_rows is not None:
        raise _protocol_error("Rules are read over the rows of the request or over the stored rows, not both.")
    request, collection = _committed_records(request_payload, resource_paths, output_directory)
    return _rule_rows(collection), [provenance.record_identity_key for provenance in collection.provenance], request


def _identity_of(item: object, what: str) -> RowIdentity:
    if not (
        isinstance(item, Mapping)
        and {"recordKey", "biologicalFeatureId"} <= set(item)
        and all(isinstance(item[key], str) and item[key] for key in ("recordKey", "biologicalFeatureId"))
    ):
        raise _protocol_error(f"{what} needs a record key and a biological feature ID.")
    return item["recordKey"], item["biologicalFeatureId"]


def _row_index(rows: Mapping[RowIdentity, int], identity: RowIdentity) -> int:
    if identity not in rows:
        raise ValidationError(
            f"The drawing has no feature {identity[1]!r} in {identity[0]!r}.", diagnostic={"code": "FEATURE_IDENTITY"}
        )
    return rows[identity]


def _label_texts(value: object) -> dict[RowIdentity, str]:
    if not isinstance(value, list):
        raise _protocol_error("A label rule read needs the label texts of the drawn features.")
    texts: dict[RowIdentity, str] = {}
    for item in value:
        identity = _identity_of(item, "A label")
        if set(cast("Mapping[str, object]", item)) != {"recordKey", "biologicalFeatureId", "text"} or not isinstance(
                cast("Mapping[str, object]", item)["text"], str):
            raise _protocol_error("A label names its feature and its text.")
        if identity in texts:
            raise _protocol_error("A label rule read names each feature once.")
        texts[identity] = cast("CatalogRuleLabel", item)["text"]
    return texts


def _rule_label(row: MatchFeature, shown: str, priority: Mapping[str, Sequence[str]] | None) -> str:
    """The label a label rule reads for ``row``, which shows ``shown``: its priority label (``priority_label``, the
    label every diagram draws) when ``shown`` is that label as drawn, else ``shown``."""

    if priority is None:
        return shown
    label, _source = priority_label(row["type"], row["qualifiers"], priority)
    return label if xml_safe_text(label) == shown else shown


def evaluate_catalog_rules(
    request_payload: Mapping[str, object] | None,
    resource_paths: Mapping[str, str],
    output_directory: str,
    rules: CatalogRules,
    kind: RuleKind,
    labels: Sequence[CatalogRuleLabel] | None = None,
    stored_rows: Sequence[StoredRuleRow] | None = None,
) -> CatalogRuleMatches:
    """The ``rules`` of one ``kind``, in table order, that each source feature of the records the canonical request
    ``request_payload`` draws matches, drawn or not (:func:`match_rule_rows` over :func:`_rule_rows`). Without a
    request (``None``: a Result without its request) they are matched over its ``stored_rows``; with none either, the
    rules are read, and refused as Generate refuses them, over no rows. Label rules read the label as the request's
    qualifier priority names it (:func:`match_rule_rows`)."""

    rows, record_keys, request = _rows_of(request_payload, resource_paths, output_directory, stored_rows)
    priority = label_priority_map(request.options) if request is not None and kind == "label" else None
    return match_rule_rows(rows, record_keys, rules, kind, labels, label_priority=priority)


def match_rule_rows(
    rows: Mapping[RowIdentity, MatchFeature],
    record_keys: Sequence[str],
    rules: CatalogRules,
    kind: RuleKind,
    labels: Sequence[CatalogRuleLabel] | None = None,
    *,
    label_priority: Mapping[str, Sequence[str]] | None = None,
) -> CatalogRuleMatches:
    """The ``rules`` of one ``kind``, in table order, that each rule row ``rows`` (by identity, in source order) of the
    records ``record_keys`` (in drawn order) matches, as Generate matches them (``rule_matching.evaluate_rules``), by
    identity. Label rules read the label text each feature shows: they are matched over the features ``labels``
    names. With the qualifier priority Generate names the labels from (``label_priority``, of the request), a feature
    whose text is its priority label as drawn (not renamed or edited) is matched with that label as it is, as
    Generate matches it (OV-4561: a row written with a character XML forbids, which the drawn text shows as a space,
    still picks it); else, and over stored rows, with the text it shows."""

    if kind not in ("color", "visibility", "label", "whitelist"):
        raise _protocol_error("Unknown rule kind.")
    if (labels is None) != (kind != "label"):
        raise _protocol_error("Label texts go with label rules only.")
    if kind == "label":
        texts = _label_texts(list(cast("Sequence[CatalogRuleLabel]", labels)))
        position = {identity: index for index, identity in enumerate(rows)}
        identities = sorted(texts, key=lambda identity: _row_index(position, identity))
        features = [MatchFeature(type=rows[identity]["type"], record=rows[identity]["record"],
                                 qualifiers=rows[identity]["qualifiers"], selector=rows[identity]["selector"],
                                 label=_rule_label(rows[identity], texts[identity], label_priority))
                    for identity in identities]
    else:
        identities, features = list(rows), list(rows.values())
    result = evaluate_rules(features, rules, kind)
    count = 0 if isinstance(rules, str) else len(rules)  # a Label whitelist check names no rule
    by_record: dict[str, RecordRuleMatches] = {}
    for key in record_keys:
        by_record.setdefault(key, RecordRuleMatches(
            recordKey=key,
            matches=[[] for _ in range(count)] if kind != "label" else [],
            priorities=[[] for _ in range(count)] if kind == "color" else [],
            winners=[[] for _ in range(count)] if kind != "visibility" else [],
        ))
    for index, (record_key, biological_id) in enumerate(identities):
        record = by_record[record_key]
        if kind != "label":
            ranks = result["priorities"][index] if kind == "color" else []
            for at, rule in enumerate(result["matches"][index]):
                record["matches"][rule].append(biological_id)
                if kind == "color":
                    record["priorities"][rule].append(ranks[at])
        if kind != "visibility" and result["winners"][index] >= 0:
            record["winners"][result["winners"][index]].append(biological_id)
    for record in by_record.values():
        for rule, ids in enumerate(record["matches"]):
            order = sorted(range(len(ids)), key=ids.__getitem__)
            record["matches"][rule] = [ids[at] for at in order]
            if kind == "color":
                record["priorities"][rule] = [record["priorities"][rule][at] for at in order]
        record["winners"] = [sorted(ids) for ids in record["winners"]]
    return {"records": list(by_record.values())}


def synthesize_catalog_color_rules(
    request_payload: Mapping[str, object] | None,
    resource_paths: Mapping[str, str],
    output_directory: str,
    edit: CatalogColorEdit,
    stored_rows: Sequence[StoredRuleRow] | None = None,
) -> SynthesizedColorRules:
    """The next color rule table of ``edit`` over every source feature of the records the canonical request
    ``request_payload`` draws, drawn or not (:func:`synthesize_rule_rows` over :func:`_rule_rows`); without a request,
    over the Result's ``stored_rows``."""

    rows, _record_keys, _request = _rows_of(request_payload, resource_paths, output_directory, stored_rows)
    return synthesize_rule_rows(rows, edit)


def synthesize_rule_rows(rows: Mapping[RowIdentity, MatchFeature], edit: CatalogColorEdit) -> SynthesizedColorRules:
    """The next color rule table of ``edit`` (``rule_matching.synthesize_color_rules``) over the rule rows ``rows``
    (by identity, in source order; the rows :func:`match_rule_rows` matches): the table leaves the rule that colors
    any other of them as it was."""

    if not isinstance(edit, Mapping):
        raise _protocol_error("A color edit names its features by identity.")
    position = {identity: index for index, identity in enumerate(rows)}
    selected, drawn = edit.get("selected"), edit.get("drawn")
    if not isinstance(selected, list) or not (drawn is None or isinstance(drawn, list)):
        raise _protocol_error("A color edit names its selected and drawn features by identity.")
    indexed = {
        **edit,
        "selected": [_row_index(position, _identity_of(item, "A selected feature")) for item in selected],
        "drawn": None if drawn is None else [_row_index(position, _identity_of(item, "A drawn feature")) for item in drawn],
    }
    features = list(rows.values())
    return synthesize_color_rules(color_edit(indexed, features), features)


def describe_catalog_rule_helpers() -> dict[str, dict[str, Shape]]:
    """The rule helpers' shapes (``rule_matching.describe_rule_helpers``) with the answer of
    :func:`evaluate_catalog_rules_json`, the label texts it reads, the color edit
    :func:`synthesize_catalog_color_rules_json` reads, and the stored rows both read without a request (tools/generate_web_contracts.py)."""

    return describe_rule_helpers(CatalogRuleMatches, CatalogRuleLabel, CatalogColorEdit, StoredRuleRow)


def read_feature_sequences_json(
    request_json: str, resource_paths_json: str, output_directory: str, features_json: str
) -> str:
    """JSON boundary of the diagram Worker."""

    return json.dumps(read_feature_sequences(
        json.loads(str(request_json)), json.loads(str(resource_paths_json)), str(output_directory),
        json.loads(str(features_json)),
    ))


def read_match_sequences_json(request_json: str, resource_paths_json: str, output_directory: str, spans_json: str) -> str:
    """JSON boundary of the diagram Worker."""

    return json.dumps(read_match_sequences(
        json.loads(str(request_json)), json.loads(str(resource_paths_json)), str(output_directory),
        json.loads(str(spans_json)),
    ))


def read_embed_sequences_json(
    request_json: str, resource_paths_json: str, output_directory: str, item_path: str, part_json: str
) -> str:
    """JSON boundary of the diagram Worker: one part of the export encoding, as its text (``EmbedPartText``). The
    part's item comes as the UTF-8 JSON file the Worker staged (``embedItem``)."""

    with open(str(item_path), encoding="utf-8") as file:
        item = json.load(file)
    part = read_embed_catalog_part(
        json.loads(str(request_json)), json.loads(str(resource_paths_json)), str(output_directory),
        item, json.loads(str(part_json)),
    )
    reply: EmbedPartText = {
        "biologicalFeatures": ",".join(embed_json_text(row) for row in part["biologicalFeatures"]),
        "rowCount": len(part["biologicalFeatures"]),
        "sequenceSources": [
            {"index": entry["index"], "source": embed_json_text(entry["source"])} for entry in part["sequenceSources"]
        ],
        "sourceCount": part["sourceCount"],
        "matchSpanReads": None if part["matchSpanReads"] is None else embed_json_text(part["matchSpanReads"]),
    }
    return embed_json_text(reply)


def evaluate_catalog_rules_json(
    request_json: str, resource_paths_json: str, output_directory: str, rules_json: str, kind: str,
    labels_json: str, stored_rows_json: str,
) -> str:
    """JSON boundary of the diagram Worker (:func:`evaluate_catalog_rules`). Every argument is required, so a missing
    one is refused instead of read as "no labels" or "no rows"."""

    return json.dumps(evaluate_catalog_rules(
        json.loads(str(request_json)), json.loads(str(resource_paths_json)), str(output_directory),
        json.loads(str(rules_json)), cast("RuleKind", str(kind)), json.loads(str(labels_json)),
        json.loads(str(stored_rows_json)),
    ))


def synthesize_catalog_color_rules_json(
    request_json: str, resource_paths_json: str, output_directory: str, edit_json: str, stored_rows_json: str,
) -> str:
    """JSON boundary of the diagram Worker (:func:`synthesize_catalog_color_rules`); ``stored_rows_json`` is required,
    so a missing one is refused instead of read as "no rows"."""

    return json.dumps(synthesize_catalog_color_rules(
        json.loads(str(request_json)), json.loads(str(resource_paths_json)), str(output_directory),
        json.loads(str(edit_json)), json.loads(str(stored_rows_json)),
    ))


__all__ = [
    "CatalogColorEdit",
    "CatalogRuleLabel",
    "CatalogRuleMatches",
    "ComparisonMatchSpan",
    "EmbedPartInput",
    "EmbedPartText",
    "EmbeddedSourceText",
    "FeatureSequenceInput",
    "FeatureSequencesOf",
    "FeatureSequencesReply",
    "MatchSequencesReply",
    "MatchSpanSequence",
    "RecordMatchSpan",
    "RecordRuleMatches",
    "ReferenceMatchSpan",
    "StoredRuleRow",
    "describe_catalog_rule_helpers",
    "evaluate_catalog_rules",
    "evaluate_catalog_rules_json",
    "match_rule_rows",
    "read_embed_catalog_item",
    "read_embed_catalog_part",
    "read_embed_sequences_json",
    "read_feature_sequences",
    "read_feature_sequences_json",
    "read_match_sequences",
    "read_match_sequences_json",
    "synthesize_catalog_color_rules",
    "synthesize_catalog_color_rules_json",
    "synthesize_rule_rows",
]
