// @ts-check
export const PYTHON_HELPERS = `
import warnings
warnings.simplefilter('ignore', SyntaxWarning)
import json
from gbdraw.web_support.feature_metadata import (
    extract_features_from_genbank_json,
    extract_features_from_gff_fasta_json,
)
from gbdraw.web_support.request_render import (
    _render_staged_canonical_web_request_with_prepared_inputs as
    render_staged_canonical_web_request,
    prepared_input_lookup,
)
from gbdraw.session_request_codec import encode_canonical_typed_resource
from gbdraw.api import GenBankInputSource
from gbdraw.api.record_planning import prepared_parsed_source
from gbdraw.api.request_render import load_render_source_records
from gbdraw.exceptions import ValidationError
from gbdraw.api.prepared import PreparedBiologicalInputCache
from gbdraw.web_support.error_adapter import private_web_execution, serialize_web_error, web_error_stage
from gbdraw.web_support.config_overrides import validate_web_config_overrides_json
from gbdraw.web_support.similarity_alignment import resolve_similarity_alignment_json
from gbdraw.web_support.stored_protein_frames import stored_protein_results_to_search_frame_json
from gbdraw.web_support.legacy_session import legacy_session_to_drawings_json, saved_protein_results_json
from gbdraw.web_support.comparison_sequences import plan_ring_scales_json, read_comparison_sequence_json
from gbdraw.web_support.feature_override_table import read_feature_override_table_json
from gbdraw.web_support.region_drawing import derive_web_region_drawing_json
from gbdraw.web_support.locate import locate_web_json
from gbdraw.web_support.record_spans import read_record_span_sequences_json
from gbdraw.web_support.continued_features import continued_feature_ids_json
from gbdraw.web_support.catalog_sequences import (
    evaluate_catalog_rules_json,
    read_embed_sequences_json,
    read_feature_sequences_json,
    read_match_sequences_json,
    synthesize_catalog_color_rules_json,
)
from gbdraw.web_support.linear_units import (
    plan_card_windows_json, plan_genome_scales_json, plan_linear_units_json, plan_record_places_json,
)
from gbdraw.web_support.reply_buffers import json_utf8_chunks, text_utf8_chunks, write_reply_buffer
from gbdraw.web_support.sequence_search import read_search_queries_json, sequence_search_annotation_set_json
from gbdraw.web_support.feature_anchor import resolve_feature_anchor_json
from gbdraw.web_support.ring_search_frame import circular_ring_tables_in_search_frame_json
from gbdraw.web_support.auto_orientation import decide_auto_orientation_json
from gbdraw.web_support.label_fit import (
    LabelFitRowSearches,
    label_capacity_notices,
    label_fit_failure,
    label_fit_mode,
)
from gbdraw.web_support.export_fonts import pdf_fonts_json, svg_font_embedding_json
from gbdraw.web_support.export_limit import check_web_export_limit_json
from gbdraw.web_support.worker_cancel import WorkerCancelRequest
from gbdraw.web_support.worker_heap import WorkerHeap

_WEB_LOSATP_CACHE_LIMIT = 64

def _start_web_worker_state():
    """Starts the state each Worker owns: its caches, the prepared-input cache
    epoch, the cancel request and its SIGINT handler, and the random seed. The
    helpers call it when they load; a Worker restored from a Pyodide snapshot
    calls it again, so no two Workers share the state the snapshot froze
    (OV-1000)."""
    global _WEB_LOSATP_HIT_TABLES, _WEB_LOSATP_CONVERTED_PAYLOAD_CACHE, _WEB_LOSATP_CACHE_ORDER
    global _WEB_PREPARED_INPUT_CACHE, _WEB_LABEL_FIT_SEARCHES, _WEB_CANCEL, _WEB_HEAP
    import random
    import signal
    import sys
    random.seed()
    _WEB_LOSATP_HIT_TABLES = {}
    _WEB_LOSATP_CONVERTED_PAYLOAD_CACHE = {}
    _WEB_LOSATP_CACHE_ORDER = []
    # The page's Cancel writes SIGINT into the Worker's interrupt buffer; the
    # handler only records it, and the cache stops at its next checkpoint (D7).
    # Tests run these helpers in a native process, where SIGINT must still stop it.
    _WEB_CANCEL = WorkerCancelRequest()
    if sys.platform == "emscripten":
        signal.signal(signal.SIGINT, _WEB_CANCEL.on_signal)
    _WEB_PREPARED_INPUT_CACHE = PreparedBiologicalInputCache(cancel_check=_WEB_CANCEL.check)
    # The last figure of each mode drawn with crossing label leaders, for the
    # rows the label fit dialog computes later (OD-F14).
    _WEB_LABEL_FIT_SEARCHES = LabelFitRowSearches()
    # The garbage collection the Worker runs after each reply (worker_heap.py).
    _WEB_HEAP = WorkerHeap()

def clear_web_cancel():
    """The Worker's drain step after a Cancel: later requests run again."""
    _WEB_CANCEL.clear()

def settle_web_worker_heap():
    """The Worker's step after each reply: collect what the request left, freeze the rest."""
    _WEB_HEAP.settle()

def _web_losatp_cache_by_name(name):
    if name == "converted":
        return _WEB_LOSATP_CONVERTED_PAYLOAD_CACHE
    raise KeyError(name)

def _web_losatp_cache_get(name, key):
    cache = _web_losatp_cache_by_name(name)
    if key not in cache:
        return None
    marker = (name, key)
    try:
        _WEB_LOSATP_CACHE_ORDER.remove(marker)
    except ValueError:
        pass
    _WEB_LOSATP_CACHE_ORDER.append(marker)
    return cache[key]

def _web_losatp_cache_set(name, key, value):
    cache = _web_losatp_cache_by_name(name)
    marker = (name, key)
    try:
        _WEB_LOSATP_CACHE_ORDER.remove(marker)
    except ValueError:
        pass
    cache[key] = value
    _WEB_LOSATP_CACHE_ORDER.append(marker)
    while len(_WEB_LOSATP_CACHE_ORDER) > _WEB_LOSATP_CACHE_LIMIT:
        old_name, old_key = _WEB_LOSATP_CACHE_ORDER.pop(0)
        _web_losatp_cache_by_name(old_name).pop(old_key, None)

_WEB_LOSATP_CANONICAL_KEYS = {
    "collinearity-result": "collinearityResult",
    "orthogroup-result": "orthogroupResult",
}

def _web_losatp_payload_json(summary_json, canonical, canonical_resource_path):
    # The canonical result stays as its encoded bytes; parsing it back into
    # Python objects only to serialize it again dominated Worker memory.
    if canonical is None:
        return summary_json
    kind, content = canonical
    if canonical_resource_path:
        with open(str(canonical_resource_path), "wb") as handle:
            handle.write(content)
        member = json.dumps({"kind": kind, "size": len(content)})
        return "".join((summary_json[:-1], ', "canonicalResource": ', member, "}"))
    return "".join((summary_json[:-1], ", ", json.dumps(_WEB_LOSATP_CANONICAL_KEYS[kind]),
                    ": ", content.decode("utf-8"), "}"))

def _web_held_segments(held_segments_json):
    # The children-text revisions the page holds (sha256 hex), named by the run message.
    if _is_blank_or_js_nullish(held_segments_json):
        return frozenset()
    revisions = json.loads(str(held_segments_json))
    if not isinstance(revisions, list) or not all(isinstance(item, str) for item in revisions):
        raise ValidationError(
            "Held segments must be a JSON array of revisions.",
            diagnostic={"code": "HELPER_PROTOCOL"},
        )
    return frozenset(revisions)

def _web_result_transport(item, new_reply_buffer):
    # One Result for the Worker: the pieces, and the children texts it sends
    # as one UTF-8 reply buffer that each sent piece addresses by offset and
    # length. Each text is written in chunks as it is encoded; its piece is
    # placed once its length is known.
    document = item["document"]
    pieces = []

    def sent_children():
        offset = 0
        for piece in document["pieces"]:
            children = piece.get("children")
            if children is None:
                pieces.append(piece)
                continue
            length = 0
            for data in text_utf8_chunks(children):
                length += len(data)
                yield data
            sent = {key: value for key, value in piece.items() if key != "children"}
            sent["offset"] = offset
            sent["length"] = length
            offset += length
            pieces.append(sent)

    transported = {"name": item["name"]}
    if any(piece.get("children") is not None for piece in document["pieces"]):
        transported["segments"] = write_reply_buffer(new_reply_buffer, sent_children())
    else:
        pieces.extend(document["pieces"])
    transported["document"] = {"head": document["head"], "tail": document["tail"], "pieces": pieces}
    return transported

def _web_losatp_json_with_cache_stats(cached_payload, *, canonical_resource_path=None, **stats):
    summary_json, canonical = cached_payload
    payload = json.loads(summary_json)
    cache_payload = payload.get("cache")
    if not isinstance(cache_payload, dict):
        cache_payload = {}
    cache_payload.update(stats)
    payload["cache"] = cache_payload
    return _web_losatp_payload_json(json.dumps(payload), canonical, canonical_resource_path)

def _is_blank_or_js_nullish(value):
    if value is None:
        return True
    if type(value).__name__ in {"JsNull", "JsUndefined"}:
        return True
    try:
        return str(value).strip().lower() in {"", "null", "undefined", "none"}
    except Exception:
        return False

@private_web_execution()
def run_canonical_request_wrapper(
    request_json,
    resource_paths_json,
    workspace,
    diagnostics_enabled=False,
    resource_identities_json=None,
    held_feature_catalog_revision=None,
    held_segments_json=None,
    retention_json=None,
    resource_names_json=None,
    notice=None,
    new_reply_buffer=None,
):
    # new_reply_buffer: the Worker's factory of reply buffers (gbdraw.web_support.reply_buffers);
    # the Worker always passes it.
    try:
        with web_error_stage("request-validation"):
            payload = json.loads(str(request_json))
            held_revision = (
                None
                if _is_blank_or_js_nullish(held_feature_catalog_revision)
                else str(held_feature_catalog_revision)
            )
            held_segments = _web_held_segments(held_segments_json)
            resource_paths = json.loads(str(resource_paths_json))
            resource_identities = None
            if resource_identities_json is not None and type(resource_identities_json).__name__ not in {"JsNull", "JsUndefined"}:
                identity_text = str(resource_identities_json).strip()
                if identity_text and identity_text.lower() not in {"null", "undefined", "none"}:
                    resource_identities = json.loads(identity_text)
            # A4b: the drawing it renders and the tokens the page retains ("null": none).
            retention = None if _is_blank_or_js_nullish(retention_json) else json.loads(str(retention_json))
            resource_names = None if _is_blank_or_js_nullish(resource_names_json) else json.loads(str(resource_names_json))
        diagnostics = {"timingsMs": {}, "metrics": {}} if diagnostics_enabled else None
        # Labels near the room around the map: the Worker relays their values (JSON) while the render runs.
        with label_capacity_notices(
            (lambda sentence: None) if _is_blank_or_js_nullish(notice) else notice
        ):
            result = render_staged_canonical_web_request(
                payload,
                resource_paths=resource_paths,
                workspace=str(workspace),
                _diagnostics=diagnostics,
                _prepared_input_cache=(
                    _WEB_PREPARED_INPUT_CACHE
                    if resource_identities is not None
                    else None
                ),
                _resource_identities=resource_identities,
                _prepared_input_retention=retention,
                _label_fit_searches=_WEB_LABEL_FIT_SEARCHES,
                _held_feature_catalog_revision=held_revision,
                _held_segments=held_segments,
                _resource_names=resource_names,
            )
        if diagnostics is not None:
            for name in (
                "decode",
                "artifactCopy",
                "artifactValidation",
                "recordLoad",
                "preparation",
                "comparisonPreparation",
                "drawing",
                "interactivePreparation",
                "svgWrite",
                "svgReadback",
                "featureCatalog",
                "geometryMetadata",
            ):
                diagnostics["timingsMs"].setdefault(name, 0.0)
            for name in (
                "decodedResourceCacheHitCount",
                "decodedResourceCacheMissCount",
                "decodedResourceBuildCount",
                "parsedSourceCacheHitCount",
                "parsedSourceCacheMissCount",
                "parsedSourceParseCount",
                "resolvedRecordCacheHitCount",
                "resolvedRecordCacheMissCount",
                "resolvedRecordBuildCount",
                "interactiveContextCacheHitCount",
                "interactiveContextCacheMissCount",
                "interactiveContextBuildCount",
                "interactiveFeatureTraversalCount",
                "preparedInputCacheEvictionCount",
                "preparedInputCacheRetainedBytes",
                "preparedInputCacheMutationViolationCount",
                "featureCatalogSerializationCount",
            ):
                diagnostics["metrics"].setdefault(name, 0)
            result["_diagnostics"] = diagnostics
        result["results"] = [
            _web_result_transport(item, new_reply_buffer) for item in result.get("results", [])
        ]
        metadata = result.get("metadata")
        if isinstance(metadata, dict):
            result["metadata"] = write_reply_buffer(new_reply_buffer, json_utf8_chunks(metadata))
        # The feature catalog travels as its own buffer; None when the page
        # keeps the catalog it holds for the same revision.
        catalog = result.get("featureCatalog")
        if catalog is not None:
            result["featureCatalog"] = write_reply_buffer(new_reply_buffer, json_utf8_chunks(catalog))
            if diagnostics is not None:
                diagnostics["metrics"]["featureCatalogSerializationCount"] = 1
        return result
    except Exception as e:
        failure = {"error": serialize_web_error(e, operation="generate", stage="render")}
        # Labels that do not fit: the report and its row token travel next to the error.
        label_fit = label_fit_failure(e)
        if label_fit is not None:
            failure["labelFit"] = json.dumps(
                _WEB_LABEL_FIT_SEARCHES.failure_payload(label_fit, label_fit_mode(payload.get("mode"))),
                ensure_ascii=False,
                separators=(",", ":"),
            )
        return failure

def _parse_sequence_file(path, fmt):
    """The records of a GenBank/DDBJ/EMBL file (read_flat_file_records) or of a FASTA file
    (read_sequence_file_records) as the CLI parses them, a gzip file expanded."""
    if fmt == "genbank":
        from gbdraw.io.genome import read_flat_file_records
        return read_flat_file_records(path)
    from gbdraw.io.genome import read_sequence_file_records
    return read_sequence_file_records(path, fmt)

def _web_display_circular(is_circular):
    """The record's display option display.isCircular the page sends with an extraction: true, false, or none
    (the topology its file states). The extraction crops a window across the origin as the drawing does
    (drawn_circular)."""
    if _is_blank_or_js_nullish(is_circular):
        return None
    if isinstance(is_circular, bool):
        return is_circular
    raise ValueError("A record's display topology must be true, false or null.")

def extract_first_fasta(path, fmt, region_spec=None, record_selector=None, reverse_flag=None, is_circular=None):
    """Extract the first record as FASTA for LOSAT input; is_circular is the record's display option."""
    from Bio import SeqIO
    from io import StringIO
    from gbdraw.io.record_select import parse_record_selector, select_record
    from gbdraw.io.regions import crop_then_reverse_records, parse_region_specs
    try:
        fmt_map = {"genbank": "genbank", "fasta": "fasta"}
        if fmt not in fmt_map:
            return json.dumps({'error': serialize_web_error(ValueError(f'Unsupported format: {fmt}'), operation='extractFirstFasta', stage="helper")})
        records = _parse_sequence_file(path, fmt_map[fmt])
        if not records:
            return json.dumps({'error': serialize_web_error(ValueError('No records found'), operation='extractFirstFasta', stage="helper")})
        selector_raw = None
        if record_selector is not None:
            selector_raw = str(record_selector).strip()
            if not selector_raw or selector_raw.lower() in {"none", "null", "jsnull", "undefined", "jsundefined", "-"}:
                selector_raw = None
        selector = parse_record_selector(selector_raw)
        if selector is None:
            records = [records[0]]
        else:
            records = select_record(records, selector)
        reverse = str(reverse_flag).strip().lower() in {"1", "true", "yes", "y", "on"}
        specs = parse_region_specs([region_spec]) if region_spec else []
        cropped = crop_then_reverse_records(
            records, specs, [reverse] * len(records),
            is_circular=_web_display_circular(is_circular), source_kind=fmt_map[fmt],
        )[0]
        record = [unit for units in cropped for unit in units][0]
        handle = StringIO()
        SeqIO.write(record, handle, "fasta")
        return json.dumps({"fasta": handle.getvalue(), "record_id": record.id, "record_length": len(record.seq)})
    except StopIteration:
        return json.dumps({'error': serialize_web_error(ValueError('No records found'), operation='extractFirstFasta', stage="helper")})
    except Exception as error:
        return json.dumps({'error': serialize_web_error(error, operation='extractFirstFasta', stage="helper")})

def _normalize_web_record_selector(record_selector):
    if record_selector is None:
        return None
    selector_raw = str(record_selector).strip()
    if not selector_raw or selector_raw.lower() in {"none", "null", "jsnull", "undefined", "jsundefined", "-"}:
        return None
    return selector_raw

def _normalize_web_view_transform(view_transform):
    if isinstance(view_transform, str):
        text = view_transform.strip()
        if text:
            try:
                view_transform = json.loads(text)
            except Exception:
                view_transform = {}
        else:
            view_transform = {}
    if not isinstance(view_transform, dict):
        view_transform = {}
    raw_length = view_transform.get("length", 0)
    try:
        length = int(raw_length)
    except Exception:
        length = 0
    raw_reverse = view_transform.get("reverse", False)
    if isinstance(raw_reverse, str):
        reverse = raw_reverse.strip().lower() in {"1", "true", "yes", "y", "on"}
    else:
        reverse = bool(raw_reverse)
    if reverse and length <= 0:
        raise ValueError("Reverse display transform requires a positive length.")
    return {"length": max(0, length), "reverse": reverse}

def _web_transform_cds_span(start, end, strand, view_transform):
    normalized = _normalize_web_view_transform(view_transform)
    start = int(start)
    end = int(end)
    if strand in (-1, 1, "-1", "1"):
        strand = int(strand)
    else:
        strand = None
    if not normalized["reverse"]:
        return start, end, strand
    length = int(normalized["length"])
    display_start = length - end
    display_end = length - start
    display_strand = -strand if strand in {-1, 1} else strand
    return display_start, display_end, display_strand

def _web_strand_symbol(strand):
    if strand in (-1, 1, "-1", "1"):
        return "+" if int(strand) == 1 else "-"
    return str(strand or "").strip()

def _web_read_record_coord_map(record):
    annotations = getattr(record, "annotations", {}) or {}
    try:
        base = int(annotations.get("gbdraw_coord_base", 1))
    except Exception:
        base = 1
    try:
        step = int(annotations.get("gbdraw_coord_step", 1))
    except Exception:
        step = 1
    if step == 0:
        step = 1
    return base, (1 if step > 0 else -1)

def _compute_web_feature_svg_id(record_id, feature_type, start, end, strand):
    from gbdraw.features.ids import compute_feature_hash_from_parts

    normalized_record_id = str(record_id or "")
    normalized_type = str(feature_type or "CDS")
    return compute_feature_hash_from_parts(
        normalized_type,
        int(start),
        int(end),
        strand,
        record_id=normalized_record_id or None,
    )

def _compute_web_feature_svg_id_from_parts(record_id, feature_type, parts):
    from gbdraw.features.ids import compute_feature_hash_from_location_parts

    normalized_record_id = str(record_id or "")
    normalized_type = str(feature_type or "CDS")
    return compute_feature_hash_from_location_parts(
        normalized_type,
        parts,
        record_id=normalized_record_id or None,
    )

def _normalize_web_feature_hash_parts(raw_parts):
    if raw_parts is None or raw_parts == "":
        return ()
    if isinstance(raw_parts, str):
        try:
            raw_parts = json.loads(raw_parts)
        except Exception:
            return ()
    if not isinstance(raw_parts, (list, tuple)):
        return ()
    parts = []
    for item in raw_parts:
        if isinstance(item, dict):
            start = item.get("start")
            end = item.get("end")
            strand = item.get("strand")
        elif isinstance(item, (list, tuple)) and len(item) >= 3:
            start, end, strand = item[0], item[1], item[2]
        else:
            continue
        try:
            start = int(start)
            end = int(end)
        except Exception:
            continue
        if strand in (-1, 1, "-1", "1"):
            strand = int(strand)
        else:
            strand = None
        parts.append((start, end, strand))
    return tuple(parts)

def _display_feature_svg_id_from_data(data, display_start, display_end, display_strand, view_transform):
    normalized = _normalize_web_view_transform(view_transform)
    if not normalized["reverse"]:
        existing = data.get("view_feature_svg_id")
        if existing:
            return existing
    view_hash_parts = _normalize_web_feature_hash_parts(
        data.get("view_feature_hash_parts")
    )
    if view_hash_parts:
        display_hash_parts = [
            _web_transform_cds_span(start, end, strand, normalized)
            for start, end, strand in view_hash_parts
        ]
        return _compute_web_feature_svg_id_from_parts(
            data.get("record_id"),
            data.get("feature_type") or "CDS",
            display_hash_parts,
        )
    hash_start = data.get("start", display_start)
    hash_end = data.get("end", display_end)
    hash_strand = data.get("strand", display_strand)
    display_hash_start, display_hash_end, display_hash_strand = _web_transform_cds_span(
        hash_start,
        hash_end,
        hash_strand,
        normalized,
    )
    return _compute_web_feature_svg_id(
        data.get("record_id"),
        data.get("feature_type") or "CDS",
        display_hash_start,
        display_hash_end,
        display_hash_strand,
    )

def _web_feature_view_hash_parts_index(record):
    if record is None:
        return {}
    from gbdraw.analysis.protein_colinearity import _location_parts
    from gbdraw.core.record_metadata import _feature_source_index_map, _iter_source_features, location_over_origin

    # Each feature's source feature index comes from its one owner, which the protein manifest reads too. Its parts
    # are the location as the Linear drawing draws it, read as protein extraction reads it: a part past the origin is
    # the join over it (location_over_origin, OV-3863).
    source_indexes = _feature_source_index_map(record.features)
    length = len(record.seq)
    return {
        source_indexes[id(feature)]: (
            () if feature.location is None else _location_parts(location_over_origin(feature.location, length))
        )
        for feature in _iter_source_features(record.features)
    }

def _web_feature_view_hash_parts(record, source_feature_position):
    if source_feature_position is None:
        return ()
    return _web_feature_view_hash_parts_index(record).get(
        int(source_feature_position),
        (),
    )

def _load_single_linear_record_for_proteins(path, fmt, fasta_path=None, region_spec=None, record_selector=None, reverse_flag=None, source_feature_catalogs=None, is_circular=None):
    from gbdraw.features.source import capture_source_features
    from gbdraw.io.record_select import parse_record_selector, select_record
    from gbdraw.io.regions import crop_then_reverse_records, parse_region_specs

    selector = parse_record_selector(_normalize_web_record_selector(record_selector))
    reverse = str(reverse_flag).strip().lower() in {"1", "true", "yes", "y", "on"}
    if fmt == "genbank":
        # The records a Generate parses from this staged file (OV-1555, OV-1595),
        # shared and read only; for a file sent as is, this reader's own parse.
        prepared = prepared_parsed_source(GenBankInputSource(path), load_render_source_records)
        source_records = _parse_sequence_file(path, "genbank") if prepared is None else list(prepared.records)
        if not source_records:
            raise ValueError("No records found")
        records = select_record(source_records, selector) if selector is not None else [source_records[0]]
        if source_feature_catalogs is not None:
            if prepared is None:
                source_feature_catalogs.extend(capture_source_features(record) for record in records)
            else:
                catalogs = {id(record): catalog for record, catalog in zip(prepared.records, prepared.source_features)}
                source_feature_catalogs.extend(catalogs[id(record)] for record in records)
    elif fmt == "gff":
        if not fasta_path:
            raise ValueError("GFF3 protein extraction requires a FASTA path.")
        from gbdraw.io.genome import load_gff_fasta
        records = load_gff_fasta(
            [path],
            [fasta_path],
            selected_features_set=["CDS"],
            keep_all_features=True,
            record_selectors=[_normalize_web_record_selector(record_selector) or ""],
            source_feature_catalogs=source_feature_catalogs,
        )
        records = records[:1]
    else:
        raise ValueError(f"Unsupported format: {fmt}")
    from gbdraw.layout.record_transform import fit_as_drawn

    # The features the Linear drawing takes: none outside its record (OV-3678), by record planning's fit.
    display_circular = _web_display_circular(is_circular)
    source_kind = "genbank" if fmt == "genbank" else "gff_fasta"
    records = [
        fit_as_drawn(record, circle_diagram=False, is_circular=display_circular, source_kind=source_kind).record
        for record in records
    ]
    specs = parse_region_specs([region_spec]) if region_spec else []
    cropped = crop_then_reverse_records(
        records, specs, [reverse] * len(records), is_circular=display_circular, source_kind=source_kind,
    )[0]
    records = [unit for units in cropped for unit in units]
    if not records:
        raise ValueError("No records found")
    return records[0]

def _serialize_cds_protein(protein, record=None, view_hash_parts_index=None):
    coord_base, coord_step = _web_read_record_coord_map(record)
    source_feature_position = getattr(
        protein,
        "source_feature_position",
        protein.feature_index,
    )
    view_feature_hash_parts = (
        ()
        if source_feature_position is None
        else (
            _web_feature_view_hash_parts(record, source_feature_position)
            if view_hash_parts_index is None
            else view_hash_parts_index.get(int(source_feature_position), ())
        )
    )
    from gbdraw.analysis.protein_colinearity import cds_protein_json

    # Every field of the protein (Python's writer), and what the display transform reads.
    return {
        **cds_protein_json(protein),
        "view_feature_hash_parts": [list(part) for part in view_feature_hash_parts],
        "coord_base": coord_base,
        "coord_step": coord_step,
    }

def extract_cds_protein_fasta(path, fmt, fasta_path=None, region_spec=None, record_selector=None, reverse_flag=None, record_index=None, record_instance_key=None, feature_visibility_table_path=None, feature_overrides_json=None, window_of=None, is_circular=None):
    """Extract CDS proteins and coordinate metadata for LOSATP blastp.

    feature_overrides_json holds this record's canonical featureOverrides rows;
    the shared resolver binds them as Generate does (R4). window_of names the
    record when this unit is one of several windows of it (the unit plan,
    gbdraw/web_support/linear_units.py): its edits bind to that record, and
    its proteins carry it as the render's do (D-01). is_circular is the
    record's display option, by which a window across the origin is cropped
    as the drawing crops it.
    """
    try:
        from gbdraw.analysis.protein_colinearity import (
            extract_protein_identity_manifest,
            search_frame_protein_fasta,
        )
        from gbdraw.features.visibility import compile_feature_visibility_rules, read_feature_visibility_file
        from gbdraw.layout.record_transform import unset_record_transform

        override_rows = [] if _is_blank_or_js_nullish(feature_overrides_json) else json.loads(feature_overrides_json)
        source_feature_catalogs = [] if override_rows else None
        record = _load_single_linear_record_for_proteins(
            path,
            fmt,
            fasta_path=fasta_path,
            region_spec=region_spec,
            record_selector=record_selector,
            reverse_flag=reverse_flag,
            source_feature_catalogs=source_feature_catalogs,
            is_circular=is_circular,
        )
        if not _is_blank_or_js_nullish(window_of):
            from gbdraw.core.record_metadata import WINDOW_OF_ANNOTATION

            record.annotations[WINDOW_OF_ANNOTATION] = str(window_of)
        feature_visibility_rules = None
        if not _is_blank_or_js_nullish(feature_visibility_table_path):
            feature_visibility_rules = compile_feature_visibility_rules(
                read_feature_visibility_file(feature_visibility_table_path)
            )
        record_index_offset = int(record_index) if record_index is not None else 0
        stable_record_key = record_instance_key
        if _is_blank_or_js_nullish(stable_record_key):
            stable_record_key = f"record-{record_index_offset + 1}"
        normalized_selector = _normalize_web_record_selector(record_selector) or None
        normalized_region = None if _is_blank_or_js_nullish(region_spec) else str(region_spec)
        feature_overrides = None
        if override_rows:
            from gbdraw.features.overrides import FeatureOverride
            from gbdraw.features.placement import resolve_record_feature_inputs

            resolution = resolve_record_feature_inputs(
                records=[record],
                record_keys=[str(window_of) if not _is_blank_or_js_nullish(window_of) else str(stable_record_key)],
                source_catalogs=[catalog.entries for catalog in source_feature_catalogs[:1]],
                placements=(),
                mode="linear",
                feature_overrides=[FeatureOverride.from_mapping(row) for row in override_rows],
                selected_features=(),
                feature_visibility_rules=None,
                specific_color_rules={},
                feature_shapes=None,
            )
            feature_overrides = [resolution.records[0].overrides]
        result = extract_protein_identity_manifest(
            [record],
            record_instance_keys=[str(stable_record_key)],
            record_source_ids=[str(record.id)],
            record_selectors=[normalized_selector],
            regions=[normalized_region],
            record_index_offset=record_index_offset,
            feature_visibility_rules=feature_visibility_rules,
            feature_overrides=feature_overrides,
            # Read as the Linear drawing reads the record: drawn circular by its display option, else its file.
            record_transforms=[unset_record_transform(record, is_circular=_web_display_circular(is_circular))],
        )
        # A record without a CDS protein extracts no proteins: it adds nothing to a search (OV-3493), and Python's
        # analysis refuses only a comparison with nothing to compare (require_comparable_proteins).
        proteins = result.proteins_by_record[0] if result.proteins_by_record else []
        view_hash_parts_index = _web_feature_view_hash_parts_index(record)
        protein_map = {
            protein.protein_id: _serialize_cds_protein(
                protein,
                record,
                view_hash_parts_index,
            )
            for protein in proteins
        }
        return json.dumps({
            "fasta": search_frame_protein_fasta(record, proteins),
            "record_id": record.id,
            "record_length": len(record.seq),
            "protein_count": len(proteins),
            "protein_map": protein_map,
            "identity_manifest": result.identity_manifest,
            "protein_set_hash": result.protein_set_hashes[0],
            "record_analysis_id": result.record_analysis_ids[0],
            "record_instance_key": result.record_instance_keys[0],
            "runtime_binding_hash": result.runtime_binding_hashes[0],
            "display_binding_hash": result.display_binding_hashes[0],
        })
    except Exception as error:
        return json.dumps({'error': serialize_web_error(error, operation='extractCdsProteinFasta', stage="helper")})

def _build_web_cds_protein_map(raw_map):
    """The proteins of a map that _serialize_cds_protein wrote (Python's reader, cds_protein_from_json); each
    protein's sequence is read from its FASTA (_web_ordered_proteins_from_fasta)."""
    from gbdraw.analysis.protein_colinearity import cds_protein_from_json

    if not isinstance(raw_map, dict):
        return {}
    return {
        str(protein_id): cds_protein_from_json(data, sequence=str(data.get("sequence") or ""))
        for protein_id, data in raw_map.items()
        if isinstance(data, dict)
    }


def _web_ordered_proteins_from_fasta(raw_map, fasta_text):
    from Bio import SeqIO
    from dataclasses import replace
    from io import StringIO

    protein_map = _build_web_cds_protein_map(raw_map)
    records = list(SeqIO.parse(StringIO(str(fasta_text or "")), "fasta"))
    record_ids = [str(record.id) for record in records]
    if len(record_ids) != len(set(record_ids)):
        raise ValueError("Protein FASTA contains duplicate transport IDs.")
    if set(record_ids) != set(protein_map):
        raise ValueError("Protein FASTA and protein map contain different transport IDs.")
    return [
        replace(protein_map[str(record.id)], sequence=str(record.seq))
        for record in records
    ]

def promote_legacy_losatp_cache_candidates(
    candidates_json,
    query_fasta,
    subject_fasta,
    query_protein_map_json,
    subject_protein_map_json,
    identity_manifest_json,
    expected_options_json,
):
    """Verify and copy one legacy schema-2 protein entry into schema 4.

    expected_options_json names the search (program, outfmt, args) and, as
    answeredKeys, its key when it has a current entry; the reply's duplicates
    are the candidates to retire (OV-3561)."""
    try:
        from gbdraw.analysis.protein_colinearity import (
            promote_legacy_protein_raw_cache_entries,
        )

        raw_candidates = json.loads(str(candidates_json))
        query_map = json.loads(str(query_protein_map_json))
        subject_map = json.loads(str(subject_protein_map_json))
        manifest = json.loads(str(identity_manifest_json))
        options = json.loads(str(expected_options_json))
        candidate_indexes = []
        entries = []
        for relative_index, candidate in enumerate(raw_candidates if isinstance(raw_candidates, list) else []):
            if not isinstance(candidate, dict) or not isinstance(candidate.get("entry"), dict):
                continue
            candidate_indexes.append(int(candidate.get("candidateIndex", relative_index)))
            entries.append(candidate["entry"])

        scan = promote_legacy_protein_raw_cache_entries(
            entries,
            query_proteins=_web_ordered_proteins_from_fasta(query_map, query_fasta),
            subject_proteins=_web_ordered_proteins_from_fasta(subject_map, subject_fasta),
            query_fasta=str(query_fasta),
            subject_fasta=str(subject_fasta),
            identity_manifest=manifest,
            expected_args=options.get("args") or [],
            expected_program=str(options.get("program") or "blastp"),
            expected_outfmt=str(options.get("outfmt") or "6"),
            answered_keys=frozenset(str(key) for key in options.get("answeredKeys") or []),
        )
        duplicates = [candidate_indexes[index] for index in scan.duplicates]
        rejections = [
            {
                "candidateIndex": candidate_indexes[rejection.candidate_index],
                "reason": rejection.reason,
            }
            for rejection in scan.rejections
        ]
        if scan.promotion is None:
            return json.dumps({"status": "no-match", "rejections": rejections, "duplicates": duplicates})
        promotion = scan.promotion
        return json.dumps({
            "status": "promoted",
            "candidateIndex": candidate_indexes[promotion.candidate_index],
            "entry": promotion.entry,
            "text": promotion.rewritten_tsv,
            "rejections": rejections,
            "duplicates": duplicates,
        })
    except Exception as error:
        return json.dumps({'status': 'error', 'error': serialize_web_error(error, operation='promoteLegacyLosatpCache', stage="helper")})

def resolve_legacy_protein_reference_map_json(
    protein_records_json,
    identity_manifest_json,
    reference_ids_json,
):
    """Resolve legacy Web p_r_ artifact references through current identity."""
    try:
        from gbdraw.analysis.protein_colinearity import (
            build_legacy_protein_reference_map,
            validate_protein_identity_manifest,
        )

        raw_records = json.loads(str(protein_records_json))
        if not isinstance(raw_records, list):
            raise ValueError("Protein records must be a JSON array.")
        manifest = validate_protein_identity_manifest(
            json.loads(str(identity_manifest_json))
        )
        reference_ids = json.loads(str(reference_ids_json))
        if not isinstance(reference_ids, list):
            raise ValueError("Legacy protein references must be a JSON array.")
        protein_maps = []
        for raw_record in raw_records:
            if not isinstance(raw_record, dict):
                raise ValueError("Protein record payloads must be JSON objects.")
            proteins = _web_ordered_proteins_from_fasta(
                raw_record.get("proteinMap") or {},
                raw_record.get("fasta") or "",
            )
            protein_maps.append({
                protein.protein_id: protein
                for protein in proteins
            })
        extraction = _build_web_protein_extraction(
            protein_maps,
            identity_manifest=manifest,
        )
        protein_id_map = build_legacy_protein_reference_map(
            extraction,
            [str(reference) for reference in reference_ids],
        )
        return json.dumps({
            "status": "resolved",
            "proteinIdMap": protein_id_map,
        })
    except Exception as error:
        return json.dumps({'status': 'error', 'error': serialize_web_error(error, operation='resolveLegacyProteinReferences', stage="helper")})

# The converter settings of a Web request, by the names of the owner's normalizer.
_WEB_DERIVED_SETTING_NAMES = {
    "mode": "mode",
    "maxHits": "max_hits",
    "bitscore": "bitscore",
    "evalue": "evalue",
    "identity": "identity",
    "alignmentLength": "alignment_length",
    "orthogroupMembershipMode": "membership_mode",
    "orthogroupMemberMaxHits": "member_max_hits",
    "collinearMinAnchors": "min_anchors",
    "collinearMaxUnitGap": "max_unit_gap",
    "collinearMaxDiagonalDrift": "max_diagonal_drift",
    "collinearMaxConflictsInMergeGap": "max_conflicts",
    "collinearMergeOrientation": "merge_orientation",
    "collinearUnitMode": "unit_mode",
    "collinearColorMode": "color_mode",
    "collinearAnchorMode": "anchor_mode",
    "collinearSearchScope": "search_scope",
    "collinearMaxParalogLinksPerOrthogroup": "max_paralog_links",
    "collinearInferOrthogroups": "infer_orthogroups",
    "explicitDisplayPairs": "explicit_display_pairs",
}

def _normalize_web_derived_settings(**values):
    """The owner's settings from Web values: JS null, undefined, or blank text is unset."""
    from gbdraw.analysis.protein_artifacts import normalize_derived_losatp_settings

    return normalize_derived_losatp_settings(**{
        name: None if _is_blank_or_js_nullish(value) else value for name, value in values.items()
    })

def _web_derived_settings(settings):
    if not isinstance(settings, dict):
        raise ValueError("Derived LOSATP settings must be an object.")
    unknown = sorted(set(settings).difference(_WEB_DERIVED_SETTING_NAMES))
    if unknown:
        raise ValueError(f"Unknown derived LOSATP settings: {', '.join(unknown)}")
    return _normalize_web_derived_settings(**{
        _WEB_DERIVED_SETTING_NAMES[name]: value for name, value in settings.items()
    })

# The last valid protein identity manifest, by its exact JSON text (OV-1553): Generate's key request and every
# table of Download all send the same manifest, and its validation reads nothing else. A manifest that fails is not
# kept, and the helpers that read the kept one do not change it.
_web_validated_protein_manifest = (None, None)

def _validated_web_protein_manifest(identity_manifest_json):
    global _web_validated_protein_manifest
    from gbdraw.analysis.protein_colinearity import validate_protein_identity_manifest

    text = str(identity_manifest_json)
    held_text, held_manifest = _web_validated_protein_manifest
    if held_text == text:
        return held_manifest
    manifest = validate_protein_identity_manifest(json.loads(text))
    _web_validated_protein_manifest = (text, manifest)
    return manifest

def build_protein_losat_cache_keys_json(
    identity_manifest_json,
    pairs_json,
    derived_json=None,
):
    """Build directional schema-4 keys after validating the manifest once.

    With derived (one entry per pair: displayPair, pairIndex; the
    converter settings; the records with their view transforms), the reply also
    holds the key of the derived payload those raw results convert to.
    """
    try:
        from gbdraw.analysis.protein_artifacts import (
            DerivedLosatpPair,
            DerivedLosatpRecord,
            derived_losatp_cache_key,
            derived_losatp_identity,
        )
        from gbdraw.analysis.protein_colinearity import (
            build_protein_losat_cache_key,
            build_protein_losat_pair_identity,
        )

        manifest = _validated_web_protein_manifest(identity_manifest_json)
        pairs = json.loads(str(pairs_json))
        keys = []
        for pair in pairs:
            pair_identity = build_protein_losat_pair_identity(
                manifest,
                query_record_instance_key=str(pair["queryRecordInstanceKey"]),
                subject_record_instance_key=str(pair["subjectRecordInstanceKey"]),
            )
            options = pair["expectedOptions"]
            keys.append(build_protein_losat_cache_key(
                pair_identity,
                args=options.get("args") or [],
                program=str(options.get("program") or "blastp"),
                outfmt=str(options.get("outfmt") or "6"),
                search_context=options.get("searchContext"),
            ))
        reply = {"keys": keys}
        derived = None if derived_json is None else json.loads(str(derived_json))
        if derived is not None and not isinstance(derived, dict):
            raise ValueError("Derived LOSATP key request must be an object.")
        if derived is not None:
            settings = _web_derived_settings(derived.get("settings"))
            records = []
            record_indexes = {}
            for record in derived["records"]:
                instance_key = str(record["recordInstanceKey"])
                binding = manifest.binding_for(instance_key)
                transform = _normalize_web_view_transform(record.get("viewTransform") or {})
                record_indexes[instance_key] = int(record["recordIndex"])
                records.append(DerivedLosatpRecord(
                    index=int(record["recordIndex"]),
                    runtime_binding_hash=str(binding["runtimeBindingHash"]),
                    display_binding_hash=str(binding["displayBindingHash"]),
                    length=int(transform["length"]),
                    reverse=bool(transform["reverse"]),
                ))
            derived_pairs = derived["pairs"]
            if not isinstance(derived_pairs, list) or len(derived_pairs) != len(pairs):
                raise ValueError("Derived LOSATP pairs must match the requested pairs.")
            identity = derived_losatp_identity(settings, records, [
                DerivedLosatpPair(
                    query_index=record_indexes[str(pair["queryRecordInstanceKey"])],
                    subject_index=record_indexes[str(pair["subjectRecordInstanceKey"])],
                    raw_key=key,
                    display_pair=item.get("displayPair") is True,
                    pair_index=item.get("pairIndex"),
                )
                for pair, key, item in zip(pairs, keys, derived_pairs)
            ])
            reply["derived"] = {"key": derived_losatp_cache_key(identity)}
        return json.dumps(reply)
    except Exception as error:
        return json.dumps({'error': serialize_web_error(error, operation='buildProteinLosatCacheKeys', stage="helper")})

def hydrate_protein_losat_tsv_json(entry_json, identity_manifest_json):
    """Hydrate one internal schema-4 protein TSV for user download."""
    try:
        from gbdraw.analysis.protein_colinearity import hydrate_protein_losat_tsv

        entry = json.loads(str(entry_json))
        text = hydrate_protein_losat_tsv(entry, _validated_web_protein_manifest(identity_manifest_json))
        return json.dumps({
            "status": "ok",
            "text": text,
            "utf8Bytes": len(text.encode("utf-8")),
        })
    except Exception as error:
        return json.dumps({'status': 'error', 'error': serialize_web_error(error, operation='hydrateProteinLosatTsv', stage="helper")})

def _build_display_web_cds_protein_map(raw_map, view_transform):
    from gbdraw.analysis.origin_arcs import reversed_arc

    normalized = _normalize_web_view_transform(view_transform)
    if not normalized["reverse"]:
        return _build_web_cds_protein_map(raw_map)
    display_map = {}
    if not isinstance(raw_map, dict):
        return {}
    for protein_id, data in raw_map.items():
        if not isinstance(data, dict):
            continue
        display_data = dict(data)
        start, end, strand = _web_transform_cds_span(
            display_data.get("start", 0),
            display_data.get("end", 0),
            display_data.get("strand"),
            normalized,
        )
        view_feature_svg_id = _display_feature_svg_id_from_data(
            data,
            start,
            end,
            strand,
            normalized,
        )
        display_data["start"] = start
        display_data["end"] = end
        display_data["strand"] = strand
        display_data["view_feature_svg_id"] = view_feature_svg_id
        if data.get("origin_arc") is not None:
            display_data["origin_arc"] = reversed_arc(data["origin_arc"], normalized["length"])
        display_map[str(protein_id)] = display_data
    return _build_web_cds_protein_map(display_map)

def _web_protein_map_bindings(record_payloads):
    """Each record's search-frame binding, built from its Web protein map (OV-1145).

    The raw map holds the search frame (F) and the display map the drawn
    frame of a reversed record: the binding the planner makes from the
    record for its CDS keys, with no second plan. A forward record draws
    its search frame, so its binding has no other strand.
    """
    from gbdraw.api.record_planning import ComparisonRecordBinding

    by_index = {}
    for record in record_payloads:
        raw_map = record["protein_map"] if isinstance(record["protein_map"], dict) else {}
        transform = record["view_transform"]
        reverse = bool(transform["reverse"])
        length = int(transform["length"]) or next(
            (int(data.get("record_length") or 0) for data in raw_map.values() if isinstance(data, dict)), 0
        )
        flipped = {"length": length, "reverse": True}
        source, current, opposite, current_spans, opposite_spans = {}, {}, {}, {}, {}
        for data in raw_map.values():
            if not isinstance(data, dict):
                continue
            index = int(data.get("feature_index") or 0)
            span = _web_transform_cds_span(data.get("start", 0), data.get("end", 0), data.get("strand"), {})
            source[index] = data.get("feature_svg_id")
            current[index] = data.get("view_feature_svg_id") or data.get("feature_svg_id")
            current_spans[index] = span
            if reverse:
                flipped_span = _web_transform_cds_span(*span, flipped)
                opposite[index] = _display_feature_svg_id_from_data(data, *flipped_span, flipped)
                opposite_spans[index] = flipped_span
        by_index[int(record["record_index"])] = ComparisonRecordBinding(
            source, current, opposite, length, current_spans, opposite_spans, reverse,
        )
    empty = ComparisonRecordBinding({}, {}, {}, 0, {}, {}, False)
    return tuple(by_index.get(index, empty) for index in range(max(by_index, default=-1) + 1))

def _web_search_frame_results(bindings, pairs, typed=None):
    """The pairs ((pair, query, subject, table)) and typed result in each record's
    search frame, as every Session writer stores them (R5, OV-1145)."""
    from gbdraw.analysis.collinearity import CollinearityResult
    from gbdraw.api.options import LinearDiagramOptions
    from gbdraw.api.record_planning import project_source_bound_results
    from gbdraw.linear_comparison import LinearComparison

    collinear = isinstance(typed, CollinearityResult)
    stored = project_source_bound_results(LinearDiagramOptions(
        linear_comparisons=tuple(LinearComparison(query, subject, table) for _, query, subject, table in pairs),
        orthogroups=None if collinear else typed,
        collinearity_blocks=typed if collinear else None,
    ), bindings).options
    return (
        [(pair[0], pair[1], pair[2], comparison.matches)
         for pair, comparison in zip(pairs, stored.linear_comparisons or (), strict=True)],
        stored.collinearity_blocks if collinear else stored.orthogroups,
    )

def _build_web_protein_extraction(protein_maps, identity_manifest=None, record_count=0):
    """The extraction of the proteins of protein_maps; it holds at least record_count records, as a record
    without a CDS protein has none to count (OV-3493)."""
    from gbdraw.analysis.protein_colinearity import ProteinExtractionResult

    combined = {}
    max_record_index = int(record_count) - 1
    for protein_map in protein_maps:
        combined.update(protein_map)
        for protein in protein_map.values():
            max_record_index = max(max_record_index, int(protein.record_index))
    proteins_by_record = [[] for _ in range(max_record_index + 1)]
    for protein in combined.values():
        proteins_by_record[int(protein.record_index)].append(protein)
    for record_proteins in proteins_by_record:
        record_proteins.sort(key=lambda protein: (int(protein.start), int(protein.end), int(protein.feature_index), str(protein.protein_id)))
    return ProteinExtractionResult(
        proteins_by_record=proteins_by_record,
        protein_map=combined,
        identity_manifest=identity_manifest,
    )

def convert_losatp_blastp_pairs_to_genomic_payload(
    pairs_path,
    raw_tsv_path,
    mode="pairwise",
    max_hits=5,
    bitscore=50,
    evalue="1e-2",
    identity=0,
    alignment_length=0,
    collinear_min_anchors=1,
    collinear_max_unit_gap=0,
    collinear_unit_mode="auto",
    collinear_color_mode="orientation",
    collinear_anchor_mode="rbh",
    collinear_max_diagonal_drift=0,
    collinear_max_conflicts_in_merge_gap=1,
    collinear_max_paralog_links_per_orthogroup=2,
    collinear_search_scope="adjacent",
    orthogroup_membership_mode="anchor_core_v1",
    orthogroup_member_max_hits=None,
    collinear_merge_orientation=None,
    collinear_infer_orthogroups=None,
    canonical_resource_path=None,
    explicit_display_pairs=False,
):
    """Convert LOSATP blastp outputs for pairwise display or orthogroups."""
    try:
        from gbdraw.analysis.collinearity import (
            RecordExtent,
            build_orthogroup_collinearity_blocks_from_hits,
        )
        from gbdraw.analysis.protein_artifacts import (
            DerivedLosatpPair,
            DerivedLosatpRecord,
            derived_losatp_cache_key,
            derived_losatp_identity,
            derived_losatp_provenance,
            derived_pair_payload,
            effective_collinearity_unit_kinds,
        )
        from gbdraw.api.diagram import project_collinearity_frames
        from gbdraw.analysis.protein_colinearity import (
            convert_pair_protein_hits_to_genomic_links,
            filter_protein_hits_by_thresholds,
            parse_losatp_outfmt6,
            require_comparable_proteins,
            select_rbh_orthogroup_edges_from_directional_hits,
            select_top_hits_per_query,
        )
        from gbdraw.io.comparisons import losat_outfmt

        with open(str(pairs_path), "r", encoding="utf-8") as pairs_handle:
            raw_payload = json.load(pairs_handle)
        if not isinstance(raw_payload, dict):
            raise ValueError("LOSATP blastp conversion payload must be an object with 'records' and 'pairs' lists.")
        raw_records = raw_payload.get("records")
        raw_pairs = raw_payload.get("pairs")
        if not isinstance(raw_records, list) or not isinstance(raw_pairs, list):
            raise ValueError("LOSATP blastp conversion payload must contain 'records' and 'pairs' lists.")
        settings = _normalize_web_derived_settings(
            mode=mode,
            max_hits=max_hits,
            bitscore=bitscore,
            evalue=evalue,
            identity=identity,
            alignment_length=alignment_length,
            membership_mode=orthogroup_membership_mode,
            member_max_hits=orthogroup_member_max_hits,
            min_anchors=collinear_min_anchors,
            max_unit_gap=collinear_max_unit_gap,
            max_diagonal_drift=collinear_max_diagonal_drift,
            max_conflicts=collinear_max_conflicts_in_merge_gap,
            merge_orientation=collinear_merge_orientation,
            unit_mode=collinear_unit_mode,
            color_mode=collinear_color_mode,
            anchor_mode=collinear_anchor_mode,
            search_scope=collinear_search_scope,
            max_paralog_links=collinear_max_paralog_links_per_orthogroup,
            infer_orthogroups=collinear_infer_orthogroups,
            explicit_display_pairs=explicit_display_pairs,
        )
        normalized_mode = settings.mode

        record_payloads = []
        for idx, record in enumerate(raw_records):
            if not isinstance(record, dict):
                raise ValueError(f"LOSATP record payload #{idx + 1} must be an object.")
            try:
                record_index = int(record["recordIndex"])
            except Exception as exc:
                raise ValueError(f"LOSATP record payload #{idx + 1} is missing a valid recordIndex.") from exc
            record_payloads.append(
                {
                    "record_index": record_index,
                    "record_id": str(record.get("recordId") or ""),
                    "protein_map": record.get("proteinMap") or {},
                    "runtime_binding_hash": str(record.get("runtimeBindingHash") or ""),
                    "display_binding_hash": str(record.get("displayBindingHash") or ""),
                    "view_transform": _normalize_web_view_transform(record.get("viewTransform") or {}),
                }
            )

        pair_payloads = []
        with open(str(raw_tsv_path), "rb") as raw_tsv_handle:
            raw_tsv_handle.seek(0, 2)
            raw_tsv_size = raw_tsv_handle.tell()
        for idx, item in enumerate(raw_pairs):
            if not isinstance(item, dict):
                raise ValueError(f"LOSATP pair payload #{idx + 1} must be an object.")
            try:
                query_index = int(item["queryIndex"])
            except Exception as exc:
                raise ValueError(f"LOSATP pair payload #{idx + 1} is missing a valid queryIndex.") from exc
            try:
                subject_index = int(item["subjectIndex"])
            except Exception as exc:
                raise ValueError(f"LOSATP pair payload #{idx + 1} is missing a valid subjectIndex.") from exc
            try:
                raw_offset = int(item["rawTsvOffset"])
                raw_bytes = int(item["rawTsvBytes"])
            except Exception as exc:
                raise ValueError(f"LOSATP pair payload #{idx + 1} is missing a valid raw TSV range.") from exc
            if raw_offset < 0 or raw_bytes < 0 or raw_offset + raw_bytes > raw_tsv_size:
                raise ValueError(f"LOSATP pair payload #{idx + 1} has an invalid raw TSV range.")
            pair_index = int(item.get("pairIndex", min(query_index, subject_index)))
            cache_key = str(item.get("cacheKey") or "").strip()
            if not cache_key:
                raise ValueError(f"LOSATP pair payload #{idx + 1} is missing cacheKey.")
            pair_payloads.append(
                {
                    "pair_index": pair_index,
                    "query_index": query_index,
                    "subject_index": subject_index,
                    "display_pair": item.get("displayPair") is True,
                    "cache_key": cache_key,
                    # The outfmt of the search that wrote the raw TSV, as its raw entry stores it.
                    "outfmt": losat_outfmt(item.get("outfmt", "6")),
                    "raw_tsv_offset": raw_offset,
                    "raw_tsv_bytes": raw_bytes,
                }
            )

        raw_tsv_stats = {
            "rawTsvEntryCount": len(pair_payloads),
            "rawTsvBytes": raw_tsv_size,
            "rawTsvLargestEntryBytes": max(
                (item["raw_tsv_bytes"] for item in pair_payloads),
                default=0,
            ),
        }
        identity = derived_losatp_identity(
            settings,
            [
                DerivedLosatpRecord(
                    index=item["record_index"],
                    runtime_binding_hash=item["runtime_binding_hash"],
                    display_binding_hash=item["display_binding_hash"],
                    length=int(item["view_transform"]["length"]),
                    reverse=bool(item["view_transform"]["reverse"]),
                )
                for item in record_payloads
            ],
            [
                DerivedLosatpPair(
                    query_index=item["query_index"],
                    subject_index=item["subject_index"],
                    raw_key=item["cache_key"],
                    display_pair=item["display_pair"],
                    pair_index=item["pair_index"] if item["display_pair"] else None,
                )
                for item in pair_payloads
            ],
        )
        # The key the Web looked this payload up by; it checks the two are equal.
        conversion_cache_key = derived_losatp_cache_key(identity)
        cached_payload = _web_losatp_cache_get("converted", conversion_cache_key)
        if cached_payload is not None:
            return _web_losatp_json_with_cache_stats(
                cached_payload,
                canonical_resource_path=canonical_resource_path,
                convertedPayloadHit=True,
                filteredHitCacheHits=0,
                filteredHitCacheMisses=0,
                simultaneousParsedTables=0,
                **raw_tsv_stats,
            )

        protein_maps_by_record = {}
        for record in record_payloads:
            record_index = int(record["record_index"])
            if record_index in protein_maps_by_record:
                raise ValueError(f"LOSATP record payload contains duplicate recordIndex {record_index}.")
            protein_maps_by_record[record_index] = _build_display_web_cds_protein_map(
                record["protein_map"],
                record["view_transform"],
            )
        combined_protein_map = {}
        for protein_map in protein_maps_by_record.values():
            combined_protein_map.update(protein_map)
        extraction = _build_web_protein_extraction(
            protein_maps_by_record.values(), record_count=max(protein_maps_by_record, default=-1) + 1
        )
        # The command line's refusal of a comparison with nothing to compare, from its one owner (OV-3493).
        record_ids = [""] * len(extraction.proteins_by_record)
        for record in record_payloads:
            record_ids[int(record["record_index"])] = record["record_id"]
        require_comparable_proteins(
            record_ids,
            extraction,
            sorted({(item["query_index"], item["subject_index"]) for item in pair_payloads if item["display_pair"]}),
            option_name=f"protein_blastp_mode='{normalized_mode}'",
        )

        # The tables of the last conversion, by raw key: the parsed hits and the hits the last thresholds kept
        # (OV-1579). A threshold change filters again without reading or parsing a table, and only this
        # conversion's tables stay, so the hold does not depend on a count limit the tables can exceed.
        global _WEB_LOSATP_HIT_TABLES
        thresholds = (
            str(settings.bitscore),
            str(settings.evalue),
            str(settings.identity),
            str(settings.alignment_length),
        )
        kept_tables = {}
        filtered_cache_hits = 0
        filtered_cache_misses = 0
        pair_items = []
        for idx, item in enumerate(pair_payloads):
            query_index = int(item["query_index"])
            subject_index = int(item["subject_index"])
            if query_index not in protein_maps_by_record:
                raise ValueError(f"LOSATP pair payload #{idx + 1} references missing queryIndex {query_index}.")
            if subject_index not in protein_maps_by_record:
                raise ValueError(f"LOSATP pair payload #{idx + 1} references missing subjectIndex {subject_index}.")
            table = kept_tables.get(item["cache_key"]) or _WEB_LOSATP_HIT_TABLES.get(item["cache_key"])
            if table is None:
                with open(str(raw_tsv_path), "rb") as raw_tsv_handle:
                    raw_tsv_handle.seek(item["raw_tsv_offset"])
                    blast_text = raw_tsv_handle.read(item["raw_tsv_bytes"]).decode("utf-8")
                table = {"hits": parse_losatp_outfmt6(blast_text, item["outfmt"]), "thresholds": None, "filtered": None}
            if table["thresholds"] == thresholds:
                filtered_cache_hits += 1
            else:
                # The filter copies the parsed hits, so the kept ones stay unchanged.
                table = {
                    "hits": table["hits"],
                    "thresholds": thresholds,
                    "filtered": filter_protein_hits_by_thresholds(
                        table["hits"],
                        evalue=settings.evalue,
                        bitscore=settings.bitscore,
                        identity=settings.identity,
                        alignment_length=settings.alignment_length,
                    ),
                }
                filtered_cache_misses += 1
            kept_tables[item["cache_key"]] = table
            filtered = table["filtered"].copy()
            pair_items.append(
                {
                    "pair_index": item["pair_index"],
                    "query_index": query_index,
                    "subject_index": subject_index,
                    "hits": filtered,
                    "query_map": protein_maps_by_record[query_index],
                    "subject_map": protein_maps_by_record[subject_index],
                }
            )

        _WEB_LOSATP_HIT_TABLES = kept_tables
        cache_stats = {
            "convertedPayloadHit": False,
            "filteredHitCacheHits": filtered_cache_hits,
            "filteredHitCacheMisses": filtered_cache_misses,
            "simultaneousParsedTables": len(pair_items),
            **raw_tsv_stats,
        }

        def _finalize_losatp_payload(payload, *, collinearity_result=None, canonical_content=None, canonical_kind=None):
            payload["identity"] = identity
            payload["provenance"] = derived_losatp_provenance(
                identity,
                settings,
                effective_unit_kinds=effective_collinearity_unit_kinds(collinearity_result),
            )
            payload["identityKey"] = conversion_cache_key
            payload["cache"] = cache_stats
            cached_payload = (
                json.dumps(payload),
                None if canonical_content is None else (canonical_kind, canonical_content),
            )
            _web_losatp_cache_set("converted", conversion_cache_key, cached_payload)
            return _web_losatp_payload_json(*cached_payload, canonical_resource_path)

        if normalized_mode == "collinear":
            # Each record by its payload (its ID and length), also one without a CDS protein (OV-3493).
            extents = {
                int(record["record_index"]): RecordExtent(record["record_id"], int(record["view_transform"]["length"]))
                for record in record_payloads
            }
            records = [extents.get(index, RecordExtent("", 0)) for index in range(len(extraction.proteins_by_record))]
            anchor_mode = settings.anchor_mode
            search_scope = settings.search_scope
            max_paralog_links = settings.max_paralog_links
            directional_tables = {}
            for item in pair_items:
                query_index = int(item["query_index"])
                subject_index = int(item["subject_index"])
                directional_tables[(query_index, subject_index)] = item["hits"]
            display_pairs = tuple(sorted({
                tuple(sorted((
                    int(item["query_index"]),
                    int(item["subject_index"]),
                )))
                for item in pair_payloads
                if item["display_pair"]
                and int(item["query_index"]) != int(item["subject_index"])
            }))
            use_display_pairs = bool(display_pairs) and (
                search_scope == "adjacent" or settings.explicit_display_pairs
            )
            collinearity_result = build_orthogroup_collinearity_blocks_from_hits(
                directional_tables,
                extraction,
                params=settings.collinearity_params(),
                unit_mode=settings.unit_mode,
                edge_mode=anchor_mode,
                search_scope=search_scope,
                infer_orthogroups=settings.infer_orthogroups,
                orthogroup_membership_mode=settings.membership_mode,
                orthogroup_member_max_hits=settings.member_max_hits,
                max_paralog_links_per_orthogroup=max_paralog_links,
                comparison_pairs=(
                    display_pairs
                    if use_display_pairs
                    else None
                ),
            )
            frames = project_collinearity_frames(
                collinearity_result,
                records,
                color_mode=settings.color_mode,
                search_scope=search_scope,
                comparison_pairs=display_pairs if use_display_pairs else None,
            )
            if use_display_pairs:
                display_pair_indices = {
                    tuple(sorted((
                        int(item["query_index"]),
                        int(item["subject_index"]),
                    ))): int(item["pair_index"])
                    for item in pair_payloads
                    if item["display_pair"]
                }
                drawn_pairs = sorted(
                    (
                        (
                            display_pair_indices[(pair.query_record_index, pair.subject_record_index)],
                            pair.query_record_index,
                            pair.subject_record_index,
                            pair.matches,
                        )
                        for pair in frames.pairs
                    ),
                    key=lambda drawn: drawn[1:3],
                )
            else:
                drawn_pairs = [
                    (pair_index, pair_index, pair_index + 1, converted)
                    for pair_index, converted in enumerate(frames.ordered)
                ]
            stored_pairs, collinearity_result = _web_search_frame_results(
                _web_protein_map_bindings(record_payloads), drawn_pairs, collinearity_result,
            )
            converted_pairs = [derived_pair_payload(*pair) for pair in stored_pairs]
            canonical_content = encode_canonical_typed_resource("result", collinearity_result)
            return _finalize_losatp_payload({"pairs": converted_pairs},
               collinearity_result=collinearity_result,
               canonical_content=canonical_content, canonical_kind="collinearity-result")

        if normalized_mode == "pairwise":
            drawn_pairs = []
            for item in pair_items:
                display_hits = select_top_hits_per_query(
                    item["hits"],
                    max_hits=settings.max_hits,
                    protein_map={**item["query_map"], **item["subject_map"]},
                )
                converted = convert_pair_protein_hits_to_genomic_links(
                    display_hits,
                    item["query_map"],
                    item["subject_map"],
                    orthogroups=None,
                )
                drawn_pairs.append((item["pair_index"], item["query_index"], item["subject_index"], converted))
            stored_pairs, _ = _web_search_frame_results(_web_protein_map_bindings(record_payloads), drawn_pairs)
            converted_pairs = [derived_pair_payload(*pair) for pair in stored_pairs]
            return _finalize_losatp_payload({"pairs": converted_pairs, "orthogroups": []})

        hits_by_direction = {
            (item["query_index"], item["subject_index"]): item
            for item in pair_items
        }
        directional_tables = {
            pair: item["hits"]
            for pair, item in hits_by_direction.items()
        }
        display_pair_indices = {
            (item["query_index"], item["subject_index"]): item["pair_index"]
            for item in pair_payloads if item["display_pair"]
        }
        edge_selection = select_rbh_orthogroup_edges_from_directional_hits(
            directional_tables,
            combined_protein_map,
            orthogroup_membership_mode=settings.membership_mode,
            orthogroup_member_max_hits=settings.member_max_hits,
            max_related_edges_per_orthogroup=settings.max_paralog_links,
            comparison_pairs=tuple(display_pair_indices),
        )
        orthogroups = edge_selection.orthogroups

        drawn_pairs = []
        for query_index, subject_index in sorted(edge_selection.adjacent_display_edges_by_pair):
            display_hits = edge_selection.adjacent_display_edges_by_pair[(query_index, subject_index)]
            forward = hits_by_direction.get((query_index, subject_index))
            if forward is None:
                continue
            converted = convert_pair_protein_hits_to_genomic_links(
                display_hits,
                forward["query_map"],
                forward["subject_map"],
                orthogroups=orthogroups,
            )
            drawn_pairs.append((display_pair_indices[(query_index, subject_index)], query_index, subject_index, converted))
        stored_pairs, orthogroups = _web_search_frame_results(
            _web_protein_map_bindings(record_payloads), drawn_pairs, orthogroups,
        )
        converted_pairs = [derived_pair_payload(*pair) for pair in stored_pairs]
        canonical_content = encode_canonical_typed_resource("orthogroupResult", orthogroups)
        return _finalize_losatp_payload({"pairs": converted_pairs},
            canonical_content=canonical_content, canonical_kind="orthogroup-result")
    except Exception as error:
        return json.dumps({'error': serialize_web_error(error, operation='convertLosatpPairsToGenomicPayload', stage="helper")})

def get_record_length(path, fmt, record_id=None, record_index=None):
    """Return record length for a GenBank/FASTA file."""
    try:
        fmt_map = {"genbank": "genbank", "fasta": "fasta"}
        if fmt not in fmt_map:
            return json.dumps({'error': serialize_web_error(ValueError(f'Unsupported format: {fmt}'), operation='unknown', stage="helper")})
        records = _parse_sequence_file(path, fmt_map[fmt])
        if not records:
            return json.dumps({'error': serialize_web_error(ValueError('No records found'), operation='unknown', stage="helper")})
        if record_id:
            for idx, record in enumerate(records):
                if record.id == record_id:
                    return json.dumps({"length": len(record.seq), "record_id": record.id, "record_index": idx})
            return json.dumps({'error': serialize_web_error(ValueError(f'Record ID not found: {record_id}'), operation='unknown', stage="helper")})
        if record_index is not None:
            idx = int(record_index)
            if idx < 0 or idx >= len(records):
                return json.dumps({'error': serialize_web_error(ValueError(f'Record index out of range: {idx + 1}'), operation='unknown', stage="helper")})
            record = records[idx]
            return json.dumps({"length": len(record.seq), "record_id": record.id, "record_index": idx})
        record = records[0]
        return json.dumps({"length": len(record.seq), "record_id": record.id, "record_index": 0})
    except Exception as error:
        return json.dumps({'error': serialize_web_error(error, operation='unknown', stage="helper")})

def list_sequence_records(path, format):
    """List record selectors, IDs, and lengths of a GenBank file, or of a FASTA file given without GFF3."""
    from gbdraw.layout.record_transform import detected_topology
    from gbdraw.core.record_metadata import (
        format_inferred_definition,
        infer_record_source_metadata,
    )
    from gbdraw.io.genome import load_fasta, require_record_sequence
    try:
        if format not in {"genbank", "fasta"}:
            return json.dumps({'error': serialize_web_error(ValueError(f'Unsupported format: {format}'), operation='listSequenceRecords', stage="helper")})
        if format == "fasta":
            # The records Generate draws of a FASTA-only input, refused unless nucleotide (the one loader).
            records = load_fasta([path])
        else:
            # A GenBank/DDBJ/EMBL file the parser refuses, or one without a record, raises its diagnostic here.
            records = _parse_sequence_file(path, "genbank")
            # OV-1258: a record without sequence cannot be drawn; the inspection says so.
            for record in records:
                require_record_sequence(record, path)
        if not records:
            return json.dumps({'error': serialize_web_error(ValueError('No records found'), operation='listSequenceRecords', stage="helper")})
        payload = []
        for idx, record in enumerate(records):
            organism = ""
            strain = ""
            inferred_def = ""
            if format == "genbank":
                meta = infer_record_source_metadata(record)
                organism = meta.organism or ""
                strain = meta.strain or ""
                inferred_def = format_inferred_definition(meta)

            payload.append(
                {
                    "selector": f"#{idx + 1}",
                    "record_id": str(record.id or f"Record_{idx + 1}"),
                    "record_length": len(record.seq),
                    "topology": detected_topology(record, format),
                    "organism": organism,
                    "strain": strain,
                    "inferred_definition": inferred_def,
                }
            )
        return json.dumps({"records": payload})
    except Exception as error:
        return json.dumps({'error': serialize_web_error(error, operation='listSequenceRecords', stage="helper")})

def list_gff_fasta_records(gff_path, fasta_path):
    """List the records load_gff_fasta reads: GFF3 records the FASTA names, in FASTA order."""
    try:
        from gbdraw.io.genome import load_gff_fasta
        from gbdraw.layout.record_transform import detected_topology
        records = load_gff_fasta([gff_path], [fasta_path])
        payload = [
            {
                "selector": f"#{idx + 1}",
                "record_id": str(record.id or f"Record_{idx + 1}"),
                "record_length": len(record.seq),
                "topology": detected_topology(record, "gff_fasta"),
            }
            for idx, record in enumerate(records)
        ]
        return json.dumps({"records": payload})
    except Exception as error:
        return json.dumps({'error': serialize_web_error(error, operation='listGffFastaRecords', stage="helper")})

def read_all_sequence_records(path, fmt):
    """Every record of a sequence file, in file order, as the CLI reads it (read_sequence_file_records,
    the reader of the CLI ring database). The page reads it when its own reader declines the file (a
    UTF-8 byte order mark, OV-1599). A record without a sequence (a CON record) has none."""
    try:
        from gbdraw.io.genome import read_sequence_file_records, record_sequence_text
        records = read_sequence_file_records(path, fmt)
        payload = []
        for record in records:
            names = (
                [record.id, *(record.annotations.get("accessions") or [])[:1], record.name]
                if fmt == "genbank" else [record.id, record.description]
            )
            payload.append({
                "id": str(record.id),
                "aliases": list(dict.fromkeys(str(name) for name in names if name)),
                "sequence": record_sequence_text(record),
            })
        return json.dumps({"records": payload})
    except Exception as error:
        return json.dumps({'error': serialize_web_error(error, operation='readAllSequenceRecords', stage="helper")})

def register_web_fonts_json(fonts_json="[]"):
    """Register font files written into the Worker's file system (custom fonts, PR-2).

    Each entry is {identity, path}; the reply lists, in order, what Python read
    from each file, the stored font-family list of its family
    (font_family_list_for), and the face's metrics table for the Web Legend
    layout. A call registers all of its files or none of them.
    """
    try:
        from gbdraw.core.fonts import font_family_list_for, register_font_file_batch
        from gbdraw.core.text import font_metrics_table
        entries = json.loads(str(fonts_json))
        # All or none: every file is checked before the registry changes (S5).
        fonts = register_font_file_batch([str(entry["path"]) for entry in entries])
        registered = [{
            "identity": str(entry["identity"]),
            "family": font.family,
            "fontFamily": font_family_list_for(font.family, font.generic),
            "weight": font.weight,
            "italic": font.italic,
            "generic": font.generic,
            "measurementName": font.face.measurement_name,
            "metrics": font_metrics_table(font.face),
        } for entry, font in zip(entries, fonts)]
        return json.dumps({"fonts": registered})
    except Exception as error:
        return json.dumps({'error': serialize_web_error(error, operation='registerFonts', stage="helper")})

def extract_features_from_genbank(gb_path, region_spec=None, record_selector=None, reverse_flag=None, selected_features=None, feature_visibility_table_path=None, include_biological_features=False):
    """Extract feature info from GenBank file for UI display."""
    return extract_features_from_genbank_json(
        gb_path,
        region_spec=region_spec,
        record_selector=record_selector,
        reverse_flag=reverse_flag,
        selected_features=selected_features,
        feature_visibility_table_path=feature_visibility_table_path,
        include_biological_features=include_biological_features,
    )

def extract_features_from_gff_fasta(gff_path, fasta_path, region_spec=None, record_selector=None, reverse_flag=None, selected_features=None, feature_visibility_table_path=None, include_biological_features=False):
    """Extract feature info from paired GFF3 and FASTA files for UI display."""
    return extract_features_from_gff_fasta_json(
        gff_path,
        fasta_path,
        region_spec=region_spec,
        record_selector=record_selector,
        reverse_flag=reverse_flag,
        selected_features=selected_features,
        feature_visibility_table_path=feature_visibility_table_path,
        include_biological_features=include_biological_features,
    )


def compute_label_fit_row_json(row_token, kind):
    return json.dumps({"row": _WEB_LABEL_FIT_SEARCHES.row(str(row_token), str(kind))}, ensure_ascii=False)


def _with_prepared_input_lookup(helper, paths_argument=None, publish_inputs=False):
    """A helper that reads the resources the Worker staged for it reads the inputs
    the last Generate prepared (read-only: nothing is published, pruned or
    evicted, except, with publish_inputs, the decoded and parsed inputs it built
    for them). The Worker passes the identities of the helper's resource
    manifest after the helper's own arguments; paths_argument is the place
    of its resource paths among them, or None when the Worker passes them
    just before the identities, outside the helper's arguments."""
    def run(*arguments):
        *helper_arguments, identities_json = arguments
        if paths_argument is None:
            *helper_arguments, paths_json = helper_arguments
        else:
            paths_json = helper_arguments[paths_argument]
        with prepared_input_lookup(
            _WEB_PREPARED_INPUT_CACHE,
            resource_paths=json.loads(str(paths_json)),
            resource_identities=json.loads(str(identities_json)),
            publish_inputs=publish_inputs,
        ):
            return helper(*helper_arguments)
    return run


def _replied_in_utf8(helper):
    """A helper whose reply can hold megabases replies in UTF-8 through a reply
    buffer (gbdraw.web_support.reply_buffers), not as a str: Pyodide makes a
    JavaScript string of a long str with many times its size of Worker heap.
    The Worker passes its factory of reply buffers first; an error still
    returns as a str (call_web_json_helper)."""
    def run(new_reply_buffer, *arguments):
        return write_reply_buffer(new_reply_buffer, text_utf8_chunks(helper(*arguments)))
    return run


_WEB_JSON_HELPERS = {
    "compute_label_fit_row_json": (compute_label_fit_row_json, "computeLabelFitRow"),
    "resolve_similarity_alignment_json": (
        _with_prepared_input_lookup(resolve_similarity_alignment_json, 2), "resolveSimilarityAlignment"
    ),
    # The drain after a Cancel: part of the Generate it stopped.
    "clear_web_cancel": (clear_web_cancel, "generate"),
    # The heap settle after each reply (worker_heap.py); the vocabulary has no operation of its own for it.
    "settle_web_worker_heap": (settle_web_worker_heap, "generate"),
    # The color rules of a group color edit, over the rows the rule reads match (E6): its parse is kept as theirs is.
    "synthesize_catalog_color_rules_json": (
        _with_prepared_input_lookup(synthesize_catalog_color_rules_json, 1, publish_inputs=True),
        "synthesizeColorRules"
    ),
    "svg_font_embedding_json": (svg_font_embedding_json, "embedFonts"),
    "pdf_fonts_json": (pdf_fonts_json, "pdfFonts"),
    # A PNG or PDF over its format's limit refuses before the browser draws it (EXPORT_LIMIT).
    "check_web_export_limit_json": (check_web_export_limit_json, "checkExportLimit"),
    "validate_web_config_overrides_json": (validate_web_config_overrides_json, "validateConfigOverrides"),
    "extract_first_fasta": (extract_first_fasta, "extractFirstFasta"),
    # The page stages a new upload under the id the next Generate names: the parse is kept for it (OV-1595).
    "extract_cds_protein_fasta": (
        _with_prepared_input_lookup(extract_cds_protein_fasta, publish_inputs=True), "extractCdsProteinFasta"
    ),
    "build_protein_losat_cache_keys_json": (build_protein_losat_cache_keys_json, "buildProteinLosatCacheKeys"),
    "promote_legacy_losatp_cache_candidates": (promote_legacy_losatp_cache_candidates, "promoteLegacyLosatpCache"),
    "resolve_legacy_protein_reference_map_json": (resolve_legacy_protein_reference_map_json, "resolveLegacyProteinReferences"),
    "convert_losatp_blastp_pairs_to_genomic_payload": (convert_losatp_blastp_pairs_to_genomic_payload, "convertLosatpPairsToGenomicPayload"),
    "stored_protein_results_to_search_frame_json": (
        _with_prepared_input_lookup(stored_protein_results_to_search_frame_json, 1), "convertStoredProteinResultFrames"
    ),
    # Load of a Session 27-44: Python moves it to a Session 51 once (DESIGN 4.3).
    "legacy_session_to_drawings_json": (legacy_session_to_drawings_json, "upgradeLegacySession"),
    # Load of a Session 46-50: a Linear LOSATP search takes the results of its saved rows (OV-3545).
    "saved_protein_results_json": (saved_protein_results_json, "storeSavedProteinResults"),
    "hydrate_protein_losat_tsv_json": (hydrate_protein_losat_tsv_json, "hydrateProteinLosatTsv"),
    "list_sequence_records": (list_sequence_records, "listSequenceRecords"),
    "list_gff_fasta_records": (list_gff_fasta_records, "listGffFastaRecords"),
    "read_all_sequence_records": (read_all_sequence_records, "readAllSequenceRecords"),
    "read_comparison_sequence_json": (read_comparison_sequence_json, "readComparisonSequence"),
    # A Circular Generate's ring searches pass the search space Python plans for their genomes (PD-OI-018 revision 6);
    # the reference's parse is kept for that Generate's render.
    "plan_ring_scales_json": (
        _with_prepared_input_lookup(plan_ring_scales_json, 2, publish_inputs=True), "planRingScales"
    ),
    "read_feature_override_table_json": (
        _with_prepared_input_lookup(read_feature_override_table_json, 2), "readFeatureOverrideTable"
    ),
    "resolve_feature_anchor_json": (
        _with_prepared_input_lookup(resolve_feature_anchor_json, 2), "resolveFeatureAnchor"
    ),
    # Generate converts its ring search output against the records it draws: the parse is kept for its render.
    "circular_ring_tables_in_search_frame_json": (
        _with_prepared_input_lookup(circular_ring_tables_in_search_frame_json, 2, publish_inputs=True),
        "convertRingTablesToSearchFrame"
    ),
    # The Orient records button plans the last Generate's request: it reads the inputs that Generate prepared.
    "decide_auto_orientation_json": (
        _with_prepared_input_lookup(decide_auto_orientation_json, 1), "decideAutoOrientation"
    ),
    # New drawing from a region reads the source drawing's inputs that Generate prepared.
    "derive_web_region_drawing_json": (
        _with_prepared_input_lookup(derive_web_region_drawing_json, 1), "deriveRegionDrawing"
    ),
    # Copy FASTA of Select region reads the records of the shown Result's request that Generate prepared.
    "locate_web_json": (_with_prepared_input_lookup(locate_web_json, 1), "findInOtherFiles"),
    "read_record_span_sequences_json": (
        _with_prepared_input_lookup(read_record_span_sequences_json, 1), "readRecordSpanSequences"
    ),
    # Generate's LOSAT searches pass the E-value scale Python plans for the drawing's request: its parse is kept for
    # the render (PD-OI-018 revision 6).
    "plan_genome_scales_json": (
        _with_prepared_input_lookup(plan_genome_scales_json, 1, publish_inputs=True), "planGenomeScales"
    ),
    # The sequences the catalog no longer stores (D5): the first read after a Session Load publishes the parsed
    # inputs, so the next read and the next Generate parse nothing again. Their replies cross in UTF-8.
    "read_feature_sequences_json": (
        _replied_in_utf8(_with_prepared_input_lookup(read_feature_sequences_json, 1, publish_inputs=True)),
        "readFeatureSequences",
    ),
    # The rules each row of the committed request matches, by identity (E6): its parse is kept as the reads' is.
    "evaluate_catalog_rules_json": (
        _with_prepared_input_lookup(evaluate_catalog_rules_json, 1, publish_inputs=True), "evaluateCatalogRules"
    ),
    "read_match_sequences_json": (
        _replied_in_utf8(_with_prepared_input_lookup(read_match_sequences_json, 1, publish_inputs=True)),
        "readMatchSequences",
    ),
    "read_embed_sequences_json": (
        _replied_in_utf8(_with_prepared_input_lookup(read_embed_sequences_json, 1, publish_inputs=True)),
        "readEmbedSequences",
    ),
    # Generate's comparison searches run over the drawn units Python plans (D-01, D-37).
    "plan_linear_units_json": (plan_linear_units_json, "planLinearUnits"),
    # The numbers and omitted lengths a Linear card shows beside its windows, as the drawing writes them (PD-OI-124).
    "plan_card_windows_json": (plan_card_windows_json, "planCardWindows"),
    # The columns a Source recipe's records table gives a placed file drawn whole, one per record (OV-3072).
    "plan_record_places_json": (plan_record_places_json, "planRecordPlaces"),
    # The feature IDs a record keeps in a new version of its file, which a Generate moves feature edits to (OV-4034).
    "continued_feature_ids_json": (continued_feature_ids_json, "continuedFeatureIds"),
    # Sequence search: the queries, and one search's rows as an annotation set (PD-OI-117).
    "read_search_queries_json": (read_search_queries_json, "readSearchQueries"),
    "sequence_search_annotation_set_json": (sequence_search_annotation_set_json, "searchHitAnnotationSet"),
    "register_web_fonts_json": (register_web_fonts_json, "registerFonts"),
    "extract_features_from_genbank": (extract_features_from_genbank, "feature-extraction"),
    "extract_features_from_gff_fasta": (extract_features_from_gff_fasta, "feature-extraction"),
}

@private_web_execution()
def call_web_json_helper(helper_name, *args):
    operation = "unknown"
    try:
        helper, operation = _WEB_JSON_HELPERS[helper_name]
        return helper(*args)
    except Exception as error:
        return json.dumps({"error": serialize_web_error(error, operation=operation, stage="helper")})


_start_web_worker_state()
`;
