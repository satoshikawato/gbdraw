from __future__ import annotations

import json
import os
import re
import tempfile
from collections.abc import Callable
from pathlib import Path
from typing import cast

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import BeforePosition, CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.features.ids import compute_feature_hash
from gbdraw.io.genome import load_gff_fasta
from gbdraw.io.regions import apply_region_specs, parse_region_specs
from gbdraw.io.record_select import reverse_records
from gbdraw.web_support.feature_metadata import _source_anchor_profile
from gbdraw.web_support.feature_metadata import extract_features_from_genbank_json
from gbdraw.web_support.feature_metadata import extract_features_from_genbank_payload
from gbdraw.web_support.feature_metadata import extract_features_from_gff_fasta_payload
from gbdraw.web_support.feature_metadata import extract_features_from_records_payload
from gbdraw.web_support.feature_metadata import feature_sequence_payload
from gbdraw.features.source import drawn_source_features
from gbdraw.io.genome import read_flat_file_records
from gbdraw.features.visibility import compile_feature_visibility_rules, should_render_feature


REPO_ROOT = Path(__file__).resolve().parents[1]
PYTHON_HELPERS_PATH = REPO_ROOT / "gbdraw" / "web" / "js" / "app" / "python-helpers.js"
MG1655_START_CODON_SUBSET = (
    REPO_ROOT / "tests" / "fixtures" / "cds_translation" / "mg1655_start_codon_subset.gb"
)


@pytest.fixture(scope="module")
def python_helpers_namespace() -> dict[str, object]:
    source = PYTHON_HELPERS_PATH.read_text(encoding="utf-8")
    helper_source = source.split("export const PYTHON_HELPERS = `", 1)[1].rsplit("\n`;", 1)[0]
    namespace: dict[str, object] = {}
    exec(helper_source, namespace)
    return namespace


def _write_genbank(tmp_path: Path, record: SeqRecord) -> Path:
    record.annotations["molecule_type"] = "DNA"
    path = tmp_path / "input.gb"
    SeqIO.write(record, path, "genbank")
    return path


def _write_gff_fasta(tmp_path: Path) -> tuple[Path, Path]:
    gff_path = tmp_path / "input.gff3"
    fasta_path = tmp_path / "input.fasta"
    gff_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "##sequence-region GffRecord 1 30",
                "GffRecord\ttest\tgene\t1\t12\t.\t+\t.\tID=gene1;Name=example",
                "GffRecord\ttest\tCDS\t1\t12\t.\t+\t0\tID=cds1;Parent=gene1;gene=example;product=example%20protein",
                "",
            ]
        ),
        encoding="utf-8",
    )
    fasta_path.write_text(">GffRecord\nATGAAATAAGGGCCCCCCCCCCCCCCCCCC\n", encoding="utf-8")
    return gff_path, fasta_path


def _extract_features(namespace: dict[str, object], path: Path) -> list[dict[str, object]]:
    extract = namespace["extract_features_from_genbank"]
    result = extract(str(path))  # type: ignore[operator]
    payload = json.loads(result)
    assert "error" not in payload
    return payload["features"]


def _sequences_of(records: list[SeqRecord], row: dict[str, object]) -> dict[str, object]:
    """The sequences the on-demand read gives a catalog row: by its record and source feature index."""

    record = records[row["record_idx"]]  # type: ignore[index]
    feature = drawn_source_features(record)[row["feature_index"]]  # type: ignore[index]
    return dict(feature_sequence_payload(feature, record))


def _genbank_sequences(path: Path, row: dict[str, object]) -> dict[str, object]:
    return _sequences_of(list(read_flat_file_records(str(path))), row)


def _gff_sequences(gff_path: Path, fasta_path: Path, row: dict[str, object]) -> dict[str, object]:
    records = load_gff_fasta([str(gff_path)], [str(fasta_path)], keep_all_features=True)
    return _sequences_of(list(records), row)


class _ReplyBuffer:
    """The Worker's reply buffer (createReplyBuffer) in Python: the chunks it took from its file."""

    made: list[_ReplyBuffer] = []

    def __init__(self) -> None:
        self.chunks: list[bytes] = []
        descriptor, self.path = tempfile.mkstemp(prefix="gbdraw-reply-")
        os.close(descriptor)
        _ReplyBuffer.made.append(self)

    def take(self) -> None:
        file = Path(self.path)
        self.chunks.append(file.read_bytes())
        file.unlink()

    # As finishReplyBuffers joins it: equal to the bytes of its chunks in order.
    def __eq__(self, other: object) -> bool:
        joined = other.chunks if isinstance(other, _ReplyBuffer) else [other]
        return b"".join(self.chunks) == b"".join(joined)  # type: ignore[arg-type]

    __hash__ = None  # type: ignore[assignment]


class JsNull:
    pass


class JsUndefined:
    pass


def test_python_helpers_blank_or_js_nullish_accepts_pyodide_sentinels(
    python_helpers_namespace: dict[str, object],
) -> None:
    is_blank = python_helpers_namespace["_is_blank_or_js_nullish"]

    for value in (None, JsNull(), JsUndefined(), "", "null", "undefined", "none"):
        assert is_blank(value) is True  # type: ignore[operator]

    for value in ("0", "12.5", "font"):
        assert is_blank(value) is False  # type: ignore[operator]


def test_canonical_request_wrapper_rejects_invalid_request_without_monkeypatching(
    tmp_path: Path,
    python_helpers_namespace: dict[str, object],
) -> None:
    from gbdraw.io import comparisons

    marker = tmp_path / "keep.svg"
    marker.write_text("<svg />", encoding="utf-8")
    original_loader = comparisons.read_comparison_table
    wrapper = python_helpers_namespace["run_canonical_request_wrapper"]

    payload = wrapper("{}", "{}", str(tmp_path / "render"))  # type: ignore[operator]

    assert payload["error"]["code"] == "RESOURCE_INVALID"
    assert payload["error"]["stage"] == "resource-staging"
    assert set(payload["error"]) == {"code", "operation", "stage", "context"}
    assert comparisons.read_comparison_table is original_loader
    assert marker.exists()


def test_canonical_request_wrapper_returns_svg_pieces_and_segment_bytes(
    tmp_path: Path,
    python_helpers_namespace: dict[str, object],
) -> None:
    """Metadata, catalog and children texts travel as UTF-8 reply buffers; Results carry no content (step 3b S).

    Python writes each buffer into one the Worker makes (`new_reply_buffer`), in chunks.
    """

    wrapper = python_helpers_namespace["run_canonical_request_wrapper"]
    original_renderer = python_helpers_namespace["render_staged_canonical_web_request"]
    held: list[object] = []
    held_segments: list[object] = []
    retentions: list[object] = []
    sent_revision, held_revision = "a" * 64, "b" * 64

    def renderer(*_args: object, **kwargs: object) -> dict[str, object]:
        held.append(kwargs["_held_feature_catalog_revision"])
        held_segments.append(kwargs["_held_segments"])
        retentions.append(kwargs["_prepared_input_retention"])
        unchanged = kwargs["_held_feature_catalog_revision"] == "e:1"
        pieces = [
            {"kind": "raw", "text": "<defs />"},
            {"kind": "content", "start": "<g>", "revision": sent_revision, "bytes": 15, "children": "<text>µ</text>"},
            {"kind": "content", "start": '<g id="h">', "revision": held_revision, "bytes": 9},
            {"kind": "content", "start": "<g>", "revision": sent_revision, "bytes": 15, "children": "<text>µ</text>"},
        ]
        return {
            "results": [{
                "name": "diagram.svg",
                "content": "unsent",
                "document": {"head": "<svg>", "tail": "</svg>", "pieces": pieces},
            }],
            "metadata": {},
            "featureCatalog": None if unchanged else {"schema": 1, "items": ["µ"]},
            "featureCatalogRevision": "e:1",
        }

    python_helpers_namespace["render_staged_canonical_web_request"] = renderer
    buffers = {"new_reply_buffer": _ReplyBuffer}
    _ReplyBuffer.made.clear()
    try:
        sent = wrapper("{}", "{}", str(tmp_path / "render"), **buffers)  # type: ignore[operator]
        sent_buffers = list(_ReplyBuffer.made)
        sent_null = wrapper("{}", "{}", str(tmp_path / "render"), True, None, "null", **buffers)  # type: ignore[operator]
        unchanged = wrapper(  # type: ignore[operator]
            "{}", "{}", str(tmp_path / "render"), True, None, "e:1", json.dumps([held_revision]), **buffers
        )
        malformed = wrapper(  # type: ignore[operator]
            "{}", "{}", str(tmp_path / "render"), False, None, None, json.dumps([1]), **buffers
        )
        retained = wrapper(  # type: ignore[operator]
            "{}", "{}", str(tmp_path / "render"), False, "{}", None, None,
            json.dumps({"drawing": "linear", "resourceTokens": [held_revision]}), **buffers
        )
    finally:
        python_helpers_namespace["render_staged_canonical_web_request"] = original_renderer

    assert held == [None, None, "e:1", None]
    # A4b: the drawing and the retained tokens reach the staged render.
    assert retentions == [None, None, None, {"drawing": "linear", "resourceTokens": [held_revision]}]
    assert "error" not in retained
    assert held_segments == [frozenset(), frozenset(), frozenset({held_revision}), frozenset()]
    children = "<text>µ</text>".encode()
    assert sent == {
        "results": [{
            "name": "diagram.svg",
            "document": {"head": "<svg>", "tail": "</svg>", "pieces": [
                {"kind": "raw", "text": "<defs />"},
                {"kind": "content", "start": "<g>", "revision": sent_revision, "bytes": 15,
                 "offset": 0, "length": 15},
                {"kind": "content", "start": '<g id="h">', "revision": held_revision, "bytes": 9},
                {"kind": "content", "start": "<g>", "revision": sent_revision, "bytes": 15,
                 "offset": 15, "length": 15},
            ]},
            "segments": children + children,
        }],
        "metadata": b"{}",
        "featureCatalog": '{"schema":1,"items":["µ"]}'.encode(),
        "featureCatalogRevision": "e:1",
    }
    # One buffer each for the segments, the metadata and the catalog; the two texts are two chunks.
    assert [buffer.chunks for buffer in sent_buffers] == [
        [children, children], [b"{}"], ['{"schema":1,"items":["µ"]}'.encode()],
    ]
    assert sent_null["featureCatalog"] == sent["featureCatalog"]
    assert sent_null["_diagnostics"]["metrics"]["featureCatalogSerializationCount"] == 1
    assert unchanged["featureCatalog"] is None
    assert unchanged["featureCatalogRevision"] == "e:1"
    assert unchanged["_diagnostics"]["metrics"]["featureCatalogSerializationCount"] == 0
    assert malformed["error"]["code"] == "HELPER_PROTOCOL"
    assert malformed["error"]["stage"] == "request-validation"


def test_canonical_request_wrapper_reports_a_piece_that_is_not_an_element_as_a_render_error(
    tmp_path: Path,
    python_helpers_namespace: dict[str, object],
) -> None:
    from svgwrite import Drawing
    from svgwrite.container import Style

    from gbdraw.render.document import document_parts

    wrapper = python_helpers_namespace["run_canonical_request_wrapper"]
    original_renderer = python_helpers_namespace["render_staged_canonical_web_request"]

    def renderer(*_args: object, **_kwargs: object) -> dict[str, object]:
        drawing = Drawing(debug=False)
        drawing.add(Style("rect { fill: red; }"))
        document_parts(drawing)
        raise AssertionError("document_parts accepted CDATA")

    python_helpers_namespace["render_staged_canonical_web_request"] = renderer
    try:
        failure = wrapper("{}", "{}", str(tmp_path / "render"))  # type: ignore[operator]
    finally:
        python_helpers_namespace["render_staged_canonical_web_request"] = original_renderer

    assert failure["error"]["code"] == "RENDER_FAILED"
    assert failure["error"]["stage"] == "render"
    assert failure["error"]["context"] == {"exceptionType": "ExportError"}


def test_importable_feature_metadata_matches_pyodide_wrapper(
    tmp_path: Path,
    python_helpers_namespace: dict[str, object],
) -> None:
    record = SeqRecord(Seq("ATGAAATAA"), id="NC_000000", name="Importable")
    record.features.append(
        SeqFeature(
            FeatureLocation(0, 9, strand=1),
            type="CDS",
            qualifiers={
                "locus_tag": ["ABC_0000"],
                "product": ["importable protein"],
                "translation": ["MK"],
            },
        )
    )
    path = _write_genbank(tmp_path, record)
    wrapper_payload = json.loads(python_helpers_namespace["extract_features_from_genbank"](str(path)))  # type: ignore[operator]

    assert wrapper_payload == extract_features_from_genbank_payload(path)


def test_gff_fasta_feature_metadata_includes_nested_rendered_features(
    tmp_path: Path,
    python_helpers_namespace: dict[str, object],
) -> None:
    gff_path, fasta_path = _write_gff_fasta(tmp_path)

    payload = extract_features_from_gff_fasta_payload(
        gff_path,
        fasta_path,
        selected_features=["CDS"],
    )
    features = payload["features"]

    assert len(features) == 1
    assert features[0]["type"] == "CDS"
    assert features[0]["record_id"] == "GffRecord"
    assert features[0]["gene"] == "example"
    assert features[0]["product"] == "example protein"
    assert "nucleotide_sequence" not in features[0]
    assert _gff_sequences(gff_path, fasta_path, features[0])["nucleotideSequence"] == "ATGAAATAAGGG"

    rendered_records = load_gff_fasta(
        [str(gff_path)],
        [str(fasta_path)],
        selected_features_set={"CDS"},
    )
    assert features[0]["svg_id"] == compute_feature_hash(
        rendered_records[0].features[0],
        record_id=rendered_records[0].id,
    )

    wrapper_payload = json.loads(
        python_helpers_namespace["extract_features_from_gff_fasta"](  # type: ignore[operator]
            str(gff_path),
            str(fasta_path),
            None,
            None,
            None,
            json.dumps(["CDS"]),
        )
    )
    assert wrapper_payload == payload


def test_web_feature_extraction_includes_qualifiers_locations_and_translation(
    tmp_path: Path,
    python_helpers_namespace: dict[str, object],
) -> None:
    record = SeqRecord(Seq("ATGAAATAAGGGCCC"), id="NC_000001", name="TestRecord")
    record.annotations["organism"] = "Example organism"
    record.features.append(
        SeqFeature(
            FeatureLocation(0, 9, strand=1),
            type="CDS",
            qualifiers={
                "locus_tag": ["ABC_0001"],
                "product": ["example protein"],
                "note": ["first note", "second note"],
                "translation": ["MK"],
            },
        )
    )

    path = _write_genbank(tmp_path, record)
    features = _extract_features(python_helpers_namespace, path)
    feature = features[0]

    assert feature["record_id"] == "NC_000001"
    assert feature["organism"] == "Example organism"
    assert feature["type"] == "CDS"
    assert feature["start"] == 0
    assert feature["end"] == 9
    assert feature["strand"] == "+"
    assert feature["qualifiers"]["note"] == ["first note", "second note"]
    assert feature["selector"]["hash"] == feature["svg_id"]
    assert feature["selector"]["location"] == "0..9"
    assert feature["selector"]["record_location"] == "NC_000001:0..9:+"
    assert feature["selector"]["qualifiers"]["locus_tag"] == ["ABC_0001"]
    assert feature["location_parts"] == [{"start": 0, "end": 9, "strand": "+", "display": "1..9"}]
    assert feature["anchorProfile"] == {
        "precision": "exact",
        "operator": "single",
        "partOrder": "biological",
        "strand": "+",
    }
    assert feature["qualifiers"]["translation"] == ["MK"]
    assert _genbank_sequences(path, feature) == {
        "nucleotideSequence": "ATGAAATAA",
        "aminoAcidSequence": "MK",
        "sequenceWarnings": [],
    }


def test_web_feature_extraction_translates_simple_cds_without_translation(
    tmp_path: Path,
    python_helpers_namespace: dict[str, object],
) -> None:
    record = SeqRecord(Seq("ATGAAA"), id="NC_000002", name="Fallback")
    record.features.append(
        SeqFeature(
            FeatureLocation(0, 6, strand=1),
            type="CDS",
            qualifiers={"locus_tag": ["ABC_0002"], "codon_start": ["1"], "transl_table": ["11"]},
        )
    )

    path = _write_genbank(tmp_path, record)
    feature = _extract_features(python_helpers_namespace, path)[0]
    sequences = _genbank_sequences(path, feature)

    assert sequences == {"nucleotideSequence": "ATGAAA", "aminoAcidSequence": "MK", "sequenceWarnings": []}


def test_web_feature_extraction_reports_invalid_translation_warning(
    tmp_path: Path,
    python_helpers_namespace: dict[str, object],
) -> None:
    record = SeqRecord(Seq("ATGAA"), id="NC_000003", name="Invalid")
    record.features.append(
        SeqFeature(
            FeatureLocation(0, 5, strand=1),
            type="CDS",
            qualifiers={"locus_tag": ["ABC_0003"]},
        )
    )

    path = _write_genbank(tmp_path, record)
    feature = _extract_features(python_helpers_namespace, path)[0]
    sequences = _genbank_sequences(path, feature)

    assert sequences["nucleotideSequence"] == "ATGAA"
    assert sequences["aminoAcidSequence"] == ""
    assert any("not divisible by 3" in warning for warning in sequences["sequenceWarnings"])


def _write_gff3_cds_rows(
    tmp_path: Path,
    sequence: str,
    rows: list[tuple[int, int, str, str, str]],
) -> tuple[Path, Path]:
    """Write one GFF3 contig whose rows are (start, end, strand, phase, attributes)."""

    gff_path = tmp_path / "cds.gff3"
    fasta_path = tmp_path / "cds.fasta"
    lines = ["##gff-version 3", f"##sequence-region ctg1 1 {len(sequence)}"]
    lines.extend(
        f"ctg1\ttest\tCDS\t{start}\t{end}\t.\t{strand}\t{phase}\t{attributes}"
        for start, end, strand, phase, attributes in rows
    )
    gff_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    fasta_path.write_text(f">ctg1\n{sequence}\n", encoding="utf-8")
    return gff_path, fasta_path


@pytest.mark.parametrize(
    ("sequence", "transl_table", "expected"),
    [
        ("GTGAAATAA", "11", "MK"),
        ("TTGAAATAA", "11", "MK"),
        ("ATTAAATAA", "11", "MK"),
        ("TTGAAATAA", None, "MK"),
        ("CTGAAATAA", None, "MK"),
        ("GTGAAATAA", None, "VK"),
        ("ATTAAATAA", None, "IK"),
    ],
)
def test_web_feature_extraction_translates_table_start_codon_as_methionine(
    tmp_path: Path,
    python_helpers_namespace: dict[str, object],
    sequence: str,
    transl_table: str | None,
    expected: str,
) -> None:
    qualifiers = {"locus_tag": ["START_0001"]}
    if transl_table is not None:
        qualifiers["transl_table"] = [transl_table]
    record = SeqRecord(Seq(sequence), id="NC_000010", name="Start")
    record.features.append(
        SeqFeature(FeatureLocation(0, len(sequence), strand=1), type="CDS", qualifiers=qualifiers)
    )

    path = _write_genbank(tmp_path, record)
    feature = _extract_features(python_helpers_namespace, path)[0]
    sequences = _genbank_sequences(path, feature)

    assert sequences["aminoAcidSequence"] == expected
    assert sequences["sequenceWarnings"] == []


def test_web_feature_extraction_translates_offset_or_five_prime_partial_cds_literally(
    tmp_path: Path,
    python_helpers_namespace: dict[str, object],
) -> None:
    record = SeqRecord(Seq("AGTGAAATAA"), id="NC_000011", name="Offset")
    record.features.append(
        SeqFeature(
            FeatureLocation(0, 10, strand=1),
            type="CDS",
            qualifiers={"locus_tag": ["OFFSET_0001"], "codon_start": ["2"], "transl_table": ["11"]},
        )
    )
    offset_path = _write_genbank(tmp_path, record)
    offset_feature = _extract_features(python_helpers_namespace, offset_path)[0]
    assert _genbank_sequences(offset_path, offset_feature)["aminoAcidSequence"] == "VK"

    # The 5' end of a plus-strand GFF3 CDS is its start column; of a minus-strand
    # CDS, its end column. Only an incomplete 5' end keeps the first codon literal.
    gff_path, fasta_path = _write_gff3_cds_rows(
        tmp_path,
        "GTGAAATAA" + "TTATTTCAC" + "GTGAAACCC" + "GGGTTTCAC",
        [
            (1, 9, "+", "0", "ID=plus5;transl_table=11;partial=true;start_range=.,1"),
            (10, 18, "-", "0", "ID=minus5;transl_table=11;partial=true;end_range=18,."),
            (19, 27, "+", "0", "ID=plus3;transl_table=11;partial=true;end_range=27,."),
            (28, 36, "-", "0", "ID=minus3;transl_table=11;partial=true;start_range=.,28"),
        ],
    )
    payload = extract_features_from_gff_fasta_payload(
        gff_path,
        fasta_path,
        selected_features=["CDS"],
    )

    assert {
        feature["qualifiers"]["id"][0]: _gff_sequences(gff_path, fasta_path, feature)["aminoAcidSequence"]
        for feature in payload["features"]
    } == {"plus5": "VK", "minus5": "VK", "plus3": "MKP", "minus3": "MKP"}


def test_web_feature_extraction_uses_gff3_phase_as_reading_frame(tmp_path: Path) -> None:
    gff_path, fasta_path = _write_gff3_cds_rows(
        tmp_path,
        "CATGAAACCCGGGTAA" + "TTATTTCACGC",
        [
            (1, 16, "+", "1", "ID=plus;transl_table=11;partial=true;start_range=.,1"),
            (17, 27, "-", "2", "ID=minus;transl_table=11;partial=true;end_range=27,."),
        ],
    )

    payload = extract_features_from_gff_fasta_payload(
        gff_path,
        fasta_path,
        selected_features=["CDS"],
    )

    features = {
        feature["qualifiers"]["id"][0]: _gff_sequences(gff_path, fasta_path, feature)
        for feature in payload["features"]
    }
    assert features["plus"]["aminoAcidSequence"] == "MKPG"
    assert features["minus"]["aminoAcidSequence"] == "VK"
    assert features["plus"]["sequenceWarnings"] == []
    assert features["minus"]["sequenceWarnings"] == []


def test_web_feature_extraction_matches_mg1655_translation_without_the_qualifier() -> None:
    record = SeqIO.read(MG1655_START_CODON_SUBSET, "genbank")
    expected: dict[str, str] = {}
    for feature in record.features:
        if feature.type == "CDS":
            expected[feature.qualifiers["locus_tag"][0]] = feature.qualifiers.pop("translation")[0]

    payload = extract_features_from_records_payload([record], selected_features=["CDS"])

    assert {
        feature["locus_tag"]: _sequences_of([record], feature)["aminoAcidSequence"]
        for feature in payload["features"]
        if feature["type"] == "CDS"
    } == expected


def test_web_feature_extraction_adds_compound_location_parts(
    tmp_path: Path,
    python_helpers_namespace: dict[str, object],
) -> None:
    record = SeqRecord(Seq("AAACCCGGGTTT"), id="NC_000004", name="Compound")
    record.features.append(
        SeqFeature(
            CompoundLocation([
                FeatureLocation(0, 3, strand=1),
                FeatureLocation(6, 9, strand=1),
            ]),
            type="misc_feature",
            qualifiers={"note": ["joined feature"]},
        )
    )

    path = _write_genbank(tmp_path, record)
    feature = _extract_features(python_helpers_namespace, path)[0]
    sequences = _genbank_sequences(path, feature)

    assert feature["location_parts"] == [
        {"start": 0, "end": 3, "strand": "+", "display": "1..3"},
        {"start": 6, "end": 9, "strand": "+", "display": "7..9"},
    ]
    assert sequences["nucleotideSequence"] == "AAAGGG"


@pytest.mark.parametrize(
    ("location", "expected"),
    [
        (
            FeatureLocation(2, 8, strand=1),
            {"precision": "exact", "operator": "single", "partOrder": "biological", "strand": "+"},
        ),
        (
            FeatureLocation(2, 8, strand=-1),
            {"precision": "exact", "operator": "single", "partOrder": "biological", "strand": "-"},
        ),
        (
            CompoundLocation(
                [FeatureLocation(90, 100, strand=1), FeatureLocation(0, 5, strand=1)],
                operator="join",
            ),
            {"precision": "exact", "operator": "join", "partOrder": "biological", "strand": "+"},
        ),
        (
            CompoundLocation(
                [FeatureLocation(40, 50, strand=-1), FeatureLocation(10, 20, strand=-1)],
                operator="join",
            ),
            {"precision": "exact", "operator": "join", "partOrder": "biological", "strand": "-"},
        ),
        (
            FeatureLocation(2, 8, strand=None),
            {"precision": "exact", "operator": "single", "partOrder": "source-forward", "strand": "unstranded"},
        ),
        (
            CompoundLocation(
                [FeatureLocation(2, 8, strand=None), FeatureLocation(12, 16, strand=None)],
                operator="join",
            ),
            {"precision": "exact", "operator": "join", "partOrder": "source-forward", "strand": "unstranded"},
        ),
    ],
)
def test_source_anchor_profile_classifies_exact_source_paths(
    location: object,
    expected: dict[str, str],
) -> None:
    assert _source_anchor_profile(SeqFeature(location, type="misc_feature")) == expected


@pytest.mark.parametrize(
    ("location", "expected"),
    [
        (
            CompoundLocation(
                [FeatureLocation(2, 8, strand=1), FeatureLocation(12, 16, strand=-1)],
                operator="join",
            ),
            {"precision": "exact", "operator": "join", "partOrder": "ambiguous", "strand": "mixed"},
        ),
        (
            FeatureLocation(BeforePosition(2), 8, strand=1),
            {"precision": "fuzzy", "operator": "single", "partOrder": "biological", "strand": "+"},
        ),
        (
            CompoundLocation(
                [FeatureLocation(2, 8, strand=1), FeatureLocation(12, 16, strand=1)],
                operator="order",
            ),
            {"precision": "exact", "operator": "order", "partOrder": "ambiguous", "strand": "+"},
        ),
        (
            CompoundLocation(
                [FeatureLocation(2, 8, strand=1), FeatureLocation(12, 16, strand=1)],
                operator="bond",
            ),
            {"precision": "exact", "operator": "unknown", "partOrder": "ambiguous", "strand": "+"},
        ),
    ],
)
def test_source_anchor_profile_classifies_unsafe_locations_conservatively(
    location: object,
    expected: dict[str, str],
) -> None:
    assert _source_anchor_profile(SeqFeature(location, type="misc_feature")) == expected


def test_source_anchor_profile_survives_reverse_coordinate_mapping() -> None:
    record = SeqRecord(Seq("A" * 100), id="NC_ANCHOR_PROFILE")
    record.features.append(
        SeqFeature(
            CompoundLocation(
                [FeatureLocation(90, 100, strand=1), FeatureLocation(0, 5, strand=1)],
                operator="join",
            ),
            type="misc_feature",
        )
    )

    reversed_feature = reverse_records([record], True)[0].features[0]

    assert reversed_feature.location.strand == -1
    assert _source_anchor_profile(reversed_feature) == {
        "precision": "exact",
        "operator": "join",
        "partOrder": "biological",
        "strand": "+",
    }


def test_web_feature_extraction_region_uses_absolute_display_coordinates(
    tmp_path: Path,
) -> None:
    record = SeqRecord(Seq("A" * 60), id="NC_REGION", name="Region")
    record.features.append(
        SeqFeature(
            FeatureLocation(9, 20, strand=1),
            type="misc_feature",
            qualifiers={"note": ["visible in cropped region"]},
        )
    )
    path = _write_genbank(tmp_path, record)

    payload = extract_features_from_genbank_payload(path, region_spec="10-30")
    feature = payload["features"][0]
    cropped_record = apply_region_specs([record], parse_region_specs(["10-30"]))[0]

    assert feature["start"] == 9
    assert feature["end"] == 20
    assert feature["location_parts"] == [
        {"start": 9, "end": 20, "strand": "+", "display": "10..20"}
    ]
    assert feature["svg_id"] == compute_feature_hash(
        record.features[0],
        record_id=record.id,
    )
    # A cropped record draws the feature with its source hash (OV-401).
    assert feature["rendered_feature_svg_id"] == feature["svg_id"]
    assert feature["drawn_selector"]["hash"] == compute_feature_hash(
        cropped_record.features[0],
        record_id=cropped_record.id,
    )


@pytest.mark.parametrize("topology", ["linear", "circular"])
@pytest.mark.parametrize(("region", "parts"), [("1-30", ["1..10"]), ("1-100", ["81..100", "1..10"])])
def test_web_feature_extraction_of_a_crop_lists_its_share_of_a_part_past_the_end(
    tmp_path: Path, topology: str, region: str, parts: list[str]
) -> None:
    """The listing holds every feature a drawing may draw, and Circular draws a part past the end of any record over
    its origin: a crop lists its share of that span, of a linear record as of a circular one (OV-3867: the crop of a
    linear record left ``1..10`` out and cut the feature at the end)."""
    record = SeqRecord(Seq("ACGTGCATGC" * 10), id="rec", name="rec", annotations={"topology": topology})
    record.features.append(SeqFeature(FeatureLocation(80, 110, strand=1), type="CDS", qualifiers={"locus_tag": ["x"]}))

    payload = extract_features_from_genbank_payload(_write_genbank(tmp_path, record), region_spec=region)

    assert [[part["display"] for part in feature["location_parts"]] for feature in payload["features"]] == [parts]


def test_web_feature_extraction_region_reverse_uses_absolute_display_coordinates(
    tmp_path: Path,
) -> None:
    record = SeqRecord(Seq("A" * 120), id="NC_REGION_RC", name="RegionRc")
    record.features.append(
        SeqFeature(
            FeatureLocation(89, 99, strand=1),
            type="misc_feature",
            qualifiers={"note": ["visible in reverse-complement region"]},
        )
    )
    path = _write_genbank(tmp_path, record)

    payload = extract_features_from_genbank_payload(path, region_spec="80-100:rc")
    feature = payload["features"][0]

    assert feature["start"] == 89
    assert feature["end"] == 99
    assert feature["strand"] == "+"
    assert feature["location_parts"] == [
        {"start": 89, "end": 99, "strand": "+", "display": "90..99"}
    ]
    assert feature["svg_id"] == compute_feature_hash(
        record.features[0],
        record_id=record.id,
    )


def test_web_feature_selector_record_location_matches_visibility_rule(
    tmp_path: Path,
) -> None:
    record = SeqRecord(Seq("ATGAAATAA"), id="NC_000005", name="SelectorRule")
    feature = SeqFeature(
        FeatureLocation(0, 9, strand=1),
        type="CDS",
        qualifiers={"locus_tag": ["ABC_0005"], "translation": ["MK"]},
    )
    record.features.append(feature)

    payload = extract_features_from_genbank_payload(_write_genbank(tmp_path, record))
    extracted = payload["features"][0]
    record_location = extracted["selector"]["record_location"]
    rules = compile_feature_visibility_rules(
        pd.DataFrame(
            [["NC_000005", "CDS", "record_location", f"^{re.escape(record_location)}$", "off"]],
            columns=["record_id", "feature_type", "qualifier", "value", "action"],
        )
    )

    assert (
        should_render_feature(
            feature,
            selected_features_set=["CDS"],
            feature_visibility_rules=rules,
            record_id=record.id,
            instance=None,
        )
        is False
    )


def test_web_feature_payload_records_the_drawn_selector_values(
    tmp_path: Path,
) -> None:
    # Feature catalog 5 (design Q4 OV-02): each rendered feature carries the
    # selector values of the record it was drawn from; no selector-safety scope
    # of the whole source is built.
    record = SeqRecord(Seq("A" * 120), id="NC_000006", name="Drawn")
    record.features.append(
        SeqFeature(
            FeatureLocation(0, 30, strand=1),
            type="CDS",
            qualifiers={"locus_tag": ["DRAWN_0006"], "translation": ["M"]},
        )
    )

    payload = extract_features_from_genbank_payload(
        _write_genbank(tmp_path, record),
        selected_features=["CDS"],
    )

    assert sorted(payload) == ["features", "record_ids"]
    [feature] = payload["features"]
    assert feature["drawn_selector"] == {
        "hash": feature["selector"]["hash"],
        "location": "0..30",
        "recordLocation": "NC_000006:0..30:+",
    }


def test_biological_feature_catalog_keeps_features_excluded_from_rendering() -> None:
    hidden_cds = SeqFeature(
        FeatureLocation(0, 9, strand=1),
        type="CDS",
        qualifiers={
            "locus_tag": ["HIDDEN_0007"],
            "protein_id": ["WP_HIDDEN.1"],
            "translation": ["MK"],
        },
    )
    visible_trna = SeqFeature(
        FeatureLocation(12, 21, strand=-1),
        type="tRNA",
        qualifiers={"locus_tag": ["VISIBLE_0007"]},
    )
    record = SeqRecord(
        Seq("ATGAAATAAGGGTTTCCCAAA"),
        id="NC_000007",
        features=[hidden_cds, visible_trna],
    )

    legacy_payload = extract_features_from_records_payload(
        [record],
        selected_features=["tRNA"],
    )
    payload = extract_features_from_records_payload(
        [record],
        selected_features=["tRNA"],
        include_biological_features=True,
    )

    assert "biological_features" not in legacy_payload
    assert payload["features"] == legacy_payload["features"]
    assert [feature["type"] for feature in payload["features"]] == ["tRNA"]
    assert [feature["type"] for feature in payload["biological_features"]] == [
        "CDS",
        "tRNA",
    ]
    hidden = payload["biological_features"][0]
    assert hidden["feature_index"] == 0
    assert hidden["svg_id"] == hidden["stable_feature_id"] == hidden["stable_svg_id"]
    assert _sequences_of([record], hidden)["nucleotideSequence"] == "ATGAAATAA"
    assert _sequences_of([record], hidden)["aminoAcidSequence"] == "MK"


def test_biological_feature_catalog_excludes_non_rendered_source_features() -> None:
    source = SeqFeature(
        FeatureLocation(0, 12, strand=1),
        type="source",
        qualifiers={"organism": ["Catalog organism"]},
    )
    cds = SeqFeature(
        FeatureLocation(0, 9, strand=1),
        type="CDS",
        qualifiers={"locus_tag": ["CATALOG_001"], "translation": ["MK"]},
    )
    record = SeqRecord(
        Seq("ATGAAATAAGGG"),
        id="catalog-record",
        features=[source, cds],
    )

    payload = extract_features_from_records_payload(
        [record],
        selected_features=["CDS"],
        include_biological_features=True,
    )

    assert [feature["type"] for feature in payload["features"]] == ["CDS"]
    assert [feature["type"] for feature in payload["biological_features"]] == [
        "CDS"
    ]

    source_payload = extract_features_from_records_payload(
        [record],
        selected_features=["source"],
        include_biological_features=True,
    )

    assert [feature["type"] for feature in source_payload["features"]] == [
        "source"
    ]
    assert [
        feature["type"] for feature in source_payload["biological_features"]
    ] == ["source", "CDS"]


def test_biological_feature_catalog_keeps_a_source_feature_with_its_own_visibility() -> None:
    # R-5 (Owner decision 2026-10-05): a feature with its own Feature
    # visibility stays in the Web Features list, which lists the catalog's
    # biological features, so it can be shown again.
    from gbdraw.features.overrides import ResolvedFeatureOverride
    from gbdraw.features.placement import ResolvedRecordFeatureInputs

    source = SeqFeature(FeatureLocation(0, 12, strand=1), type="source", qualifiers={"organism": ["x"]})
    cds = SeqFeature(FeatureLocation(0, 9, strand=1), type="CDS", qualifiers={"locus_tag": ["C1"]})
    record = SeqRecord(Seq("ATGAAATAAGGG"), id="catalog-record", features=[source, cds])
    hidden = ResolvedFeatureOverride("off", None, None, "source 1..12")
    payload = extract_features_from_records_payload(
        [record],
        selected_features=["CDS"],
        record_features=(ResolvedRecordFeatureInputs("k", overrides={0: hidden}),),
        include_biological_features=True,
    )
    assert [feature["type"] for feature in payload["features"]] == ["CDS"]
    assert [feature["type"] for feature in payload["biological_features"]] == ["source", "CDS"]


def test_web_feature_qualifiers_merge_case_variant_keys_like_the_selector() -> None:
    # OV-249: keys that differ only in case or surrounding space keep every value,
    # in key order, as rule matching (`selector.qualifiers`) sees them.
    feature = SeqFeature(
        FeatureLocation(0, 9, strand=1),
        type="gene",
        qualifiers={"Note": ["first"], "note": ["second"], " note ": ["third"], "gene": ["abc"], " ": ["blank"]},
    )
    record = SeqRecord(Seq("ATGAAATAA"), id="NC_000249", features=[feature])

    [extracted] = extract_features_from_records_payload([record], selected_features=["gene"])["features"]

    assert extracted["qualifiers"] == {"note": ["first", "second", "third"], "gene": ["abc"]}
    assert list(extracted["qualifiers"]) == ["note", "gene"]
    assert extracted["qualifiers"] == extracted["selector"]["qualifiers"]
    assert extracted["qualifiers"] is not extracted["selector"]["qualifiers"]


def _flat_record(locus: str, feature_lines: str) -> str:
    return (
        f"LOCUS       {locus}                 60 bp    DNA     linear   UNK 01-JAN-2020\n"
        "FEATURES             Location/Qualifiers\n"
        f"{feature_lines}"
        "ORIGIN\n"
        "        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt\n"
        "//\n"
    )


def test_feature_catalog_reads_only_the_selected_record_features(tmp_path: Path) -> None:
    """The Web feature catalog parses the feature table of the record the selector names, as ``load_gbks`` does: a
    feature table the parser stops on (a non-UTF-8 byte in its lines) in another record does not stop it."""

    path = tmp_path / "two.gb"
    path.write_bytes(
        _flat_record("BROKEN", '     CDS             1..10\n                     /note="caf\xe9"\n').encode("latin-1")
        + _flat_record("CHOSEN", '     gene            5..40\n                     /locus_tag="B1"\n').encode("utf-8")
    )

    # The arguments the Worker passes (python-helpers.js extract_features_from_genbank).
    for selector in ("#2", "CHOSEN"):
        payload = json.loads(extract_features_from_genbank_json(
            str(path), region_spec=None, record_selector=selector, reverse_flag=None, selected_features=None,
            feature_visibility_table_path=None, include_biological_features=False,
        ))

        assert "error" not in payload, payload
        assert [(f["record_id"], f["locus_tag"]) for f in payload["features"]] == [("CHOSEN", "B1")]


def test_feature_catalog_refuses_a_selector_that_names_no_record_as_before(tmp_path: Path) -> None:
    """A selector that names no record reaches the Web as the record-selection error it was."""

    path = tmp_path / "two.gb"
    path.write_text(_flat_record("FIRST", "") + _flat_record("SECOND", ""), encoding="utf-8")

    def error(selector: str) -> object:
        return json.loads(extract_features_from_genbank_json(str(path), record_selector=selector))["error"]

    assert error("#3") == {"code": "RECORD_SELECTION", "operation": "feature-extraction", "stage": "helper",
                           "context": {"reason": "OUT_OF_RANGE", "recordCount": 2}}
    assert error("THIRD") == {"code": "RECORD_SELECTION", "operation": "feature-extraction", "stage": "helper",
                              "context": {"reason": "NO_MATCH"}}


def _two_records_first_unreadable(tmp_path: Path, *, broken_first: bool = True) -> Path:
    """Two GenBank records, one with a non-UTF-8 byte in its feature lines (the stop of
    ``test_feature_catalog_reads_only_the_selected_record_features``) and one with a CDS."""

    broken = _flat_record("BROKEN", '     CDS             1..12\n                     /note="caf\xe9"\n').encode("latin-1")
    chosen = _flat_record("CHOSEN", '     CDS             1..12\n                     /locus_tag="B1"\n').encode("utf-8")
    path = tmp_path / "two.gb"
    path.write_bytes(broken + chosen if broken_first else chosen + broken)
    return path


def _web_sequence_helpers(namespace: dict[str, object]) -> dict[str, Callable[..., str]]:
    """The Web's LOSAT input and LOSATP protein extractions, as the Worker calls them with a record selector."""

    return {
        "extractFirstFasta": lambda path, selector: cast("Callable[..., str]", namespace["extract_first_fasta"])(
            path, "genbank", None, selector, None, None),
        "extractCdsProteinFasta": lambda path, selector: cast(
            "Callable[..., str]", namespace["extract_cds_protein_fasta"])(path, "genbank", record_selector=selector),
    }


@pytest.mark.parametrize("selector", ["#2", "CHOSEN", None])
@pytest.mark.parametrize("operation", ["extractFirstFasta", "extractCdsProteinFasta"])
def test_web_sequence_extraction_reads_only_the_selected_record_features(
    tmp_path: Path, python_helpers_namespace: dict[str, object], operation: str, selector: str | None,
) -> None:
    """The Web's LOSAT and LOSATP inputs parse only the feature table of the record the selector names, as the
    feature catalog does; without a selector, only the first record's: another record's feature lines the parser
    stops on do not stop them (OV-4678)."""

    path = _two_records_first_unreadable(tmp_path, broken_first=selector is not None)
    payload = json.loads(_web_sequence_helpers(python_helpers_namespace)[operation](str(path), selector))

    assert "error" not in payload, payload
    assert payload["record_id"] == "CHOSEN"


@pytest.mark.parametrize("operation", ["extractFirstFasta", "extractCdsProteinFasta"])
def test_web_sequence_extraction_refuses_a_selector_that_names_no_record_as_before(
    tmp_path: Path, python_helpers_namespace: dict[str, object], operation: str,
) -> None:
    """A selector that names no record reaches the Web as the record-selection error it was."""

    path = tmp_path / "two.gb"
    path.write_text(_flat_record("FIRST", "") + _flat_record("SECOND", ""), encoding="utf-8")
    helper = _web_sequence_helpers(python_helpers_namespace)[operation]

    def error(selector: str) -> object:
        return json.loads(helper(str(path), selector))["error"]

    assert error("#3") == {"code": "RECORD_SELECTION", "operation": operation, "stage": "helper",
                           "context": {"reason": "OUT_OF_RANGE", "recordCount": 2}}
    assert error("THIRD") == {"code": "RECORD_SELECTION", "operation": operation, "stage": "helper",
                              "context": {"reason": "NO_MATCH"}}
