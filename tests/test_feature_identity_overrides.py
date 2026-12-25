"""Per-feature edits addressed by original-source identity (design Q4, PR-Q4-2)."""

from __future__ import annotations

import json
import logging
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame

from gbdraw import (
    FeatureOptions,
    FeaturePlacementOverride,
    FeaturePlacementTarget,
    LinearOptions,
    draw_linear,
    read_genbank,
)
from gbdraw.annotations import AnnotationOptions, AnnotationSet, FeatureIdentitySpan, RegionAnnotation
from gbdraw.api.options import CircularDiagramOptions, CircularMultiRecordOptions, LinearDiagramOptions
from gbdraw.api.request_render import (
    _extract_linear_request_proteins,
    build_prepared_interactive_context,
    build_request_diagram,
    plan_request,
)
from gbdraw.api.requests import (
    CircularDiagramRequest,
    GenBankInputSource,
    GffFastaInputSource,
    InMemoryRecordSource,
    LinearDiagramRequest,
    RecordCardinality,
    RecordInput,
)
from gbdraw.features.overrides import FeatureOverride, bind_feature_overrides
from gbdraw.io import gff3_records
from gbdraw.features.ids import compute_feature_hash
from gbdraw.features.source import FeatureIdentity, IdentityBinding, resolve_feature_identities
from gbdraw.io.regions import parse_region_spec
from tests.utils.session_drawing_view import session_view
from tests.utils.session_files import read_session_payload

FIXTURES = Path(__file__).parent / "fixtures"
INPUTS = Path(__file__).parent / "test_inputs"
COLLIDE = FIXTURES / "b_collide.gb"
TYPES = ("CDS", "tRNA", "misc_feature")
# b_collide.gb draws feature Y of the 201-4000 crop at the source coordinates
# of feature X, so a drawn-coordinate hash of Y equals the source hash of X.
CROP = "201-4000"


def _linear(*inputs: RecordInput, **options) -> LinearDiagramRequest:
    options.setdefault("selected_features_set", TYPES)
    return LinearDiagramRequest(records=inputs, options=LinearDiagramOptions(**options))


def _collide(record_key: str = "k", region: str | None = CROP) -> RecordInput:
    return RecordInput(
        GenBankInputSource(COLLIDE),
        record_key=record_key,
        region=parse_region_spec(region) if region else None,
    )


def _source_id(plan, record_index: int, feature_type: str, start: int) -> str:
    """Biological feature ID of the source feature that starts at 1-based ``start``."""
    return next(
        entry.biological_feature_id
        for entry in plan.provenance[record_index].source_feature_catalog
        if entry.feature_type == feature_type
        and min(part[0] for part in entry.location_parts) + 1 == start
    )


def _drawn_id(plan, record_index: int, biological_feature_id: str) -> str:
    """The `data-gbdraw-feature-id` of a feature: its source hash (OV-401)."""
    del plan, record_index
    return biological_feature_id.split("~")[0]


def _drawn_location_hash(plan, record_index: int, biological_feature_id: str) -> str:
    """The hash of the location a feature is drawn at in its cropped record."""
    identity = FeatureIdentity(plan.provenance[record_index].record_key, biological_feature_id)
    (binding,) = resolve_feature_identities(
        records=plan.records,
        record_keys=tuple(item.record_key for item in plan.provenance),
        source_catalogs=tuple(item.source_feature_catalog for item in plan.provenance),
        identities=(identity,),
    )[identity]
    return compute_feature_hash(binding.feature, plan.records[record_index].id)


def _drawn(svg: str) -> set[tuple[str, int]]:
    return {
        (feature_id, int(index))
        for feature_id, index in re.findall(
            r'data-gbdraw-feature-id="([^"]+)"[^>]*data-gbdraw-record-index="(\d+)"', svg
        )
    }


def _labels(svg: str) -> list[tuple[str, str]]:
    return re.findall(r'<text[^>]*data-label-feature-id="([^"]+)"[^>]*>([^<]*)</text>', svg)


def _svg(request) -> str:
    return build_request_diagram(request).drawing.tostring()


def test_feature_off_hides_its_feature_and_not_the_one_drawn_at_its_source_coordinates():
    base = plan_request(_linear(_collide()))
    x, y = _source_id(base, 0, "misc_feature", 2401), _source_id(base, 0, "misc_feature", 2601)
    # The collision this identity avoids: Y is drawn where X was in the source.
    assert _drawn_location_hash(base, 0, y) == x.split("~")[0]
    request = _linear(_collide(), feature_overrides=(FeatureOverride("k", x, feature_visibility="off"),))
    drawn = _drawn(_svg(request))
    assert (_drawn_id(base, 0, x), 0) not in drawn
    assert (_drawn_id(base, 0, y), 0) in drawn
    assert plan_request(request).inputs.feature_identity_notices == ()


def test_label_text_reaches_only_its_feature():
    base = plan_request(_linear(_collide()))
    tx = _source_id(base, 0, "tRNA", 2550)
    request = _linear(
        _collide(),
        feature_overrides=(FeatureOverride("k", tx, label_text="TX label"),),
        config_overrides={"labels.linear.scope": "all"},
    )
    labels = _labels(_svg(request))
    assert [text for _id, text in labels if text in {"TX label", "tRNA-Leu"}].count("TX label") == 1
    assert ("tRNA-Leu" in [text for _id, text in labels])
    assert (_drawn_id(base, 0, tx), "TX label") in labels


def test_duplicate_record_edits_apply_to_their_copy_only():
    request = CircularDiagramRequest(
        records=(RecordInput(
            GenBankInputSource(FIXTURES / "b_dup_ids.gb"), record_key="dup",
            cardinality=RecordCardinality.ALL,
        ),),
        options=CircularDiagramOptions(),
        layout=CircularMultiRecordOptions(),
        grouping="grid",
    )
    base = plan_request(request)
    first = _source_id(base, 0, "CDS", 301)
    edited = CircularDiagramRequest(
        records=request.records,
        options=CircularDiagramOptions(
            feature_overrides=(FeatureOverride("dup:1", first, feature_visibility="off"),)
        ),
        layout=request.layout,
        grouping="grid",
    )
    drawn = _drawn(_svg(edited))
    drawn_id = _drawn_id(base, 0, first)
    assert (drawn_id, 0) not in drawn
    assert (drawn_id, 1) in drawn


def _identical_features_record() -> SeqRecord:
    record = SeqRecord(
        Seq("ATG" * 40), id="dup", annotations={"molecule_type": "DNA", "topology": "linear"}
    )
    record.features = [
        SeqFeature(SimpleLocation(20, 40, 1), type="CDS", qualifiers={"locus_tag": [tag]})
        for tag in ("first", "second")
    ]
    return record


def test_label_on_shows_only_the_named_instance_of_identical_features():
    request = _linear(RecordInput(InMemoryRecordSource(_identical_features_record()), record_key="one"))
    first, second = (entry.biological_feature_id for entry in plan_request(request).provenance[0].source_feature_catalog)
    assert second.endswith("~1")
    edited = _linear(
        RecordInput(InMemoryRecordSource(_identical_features_record()), record_key="one"),
        feature_overrides=(FeatureOverride("one", second, label_visibility="on"),),
        config_overrides={"labels.linear.scope": "none"},
    )
    assert [text for _id, text in _labels(_svg(edited))] == ["second"]


def _rendered_ids(svg: str) -> set[str]:
    """The rendered ID of every drawn feature part: the instance ID of one of
    identical features, otherwise the feature hash (the Web's parity key)."""
    root = ET.fromstring(svg)
    return {
        element.get("data-gbdraw-rendered-feature-id") or element.get("data-gbdraw-feature-id")
        for element in root.iter()
        if element.get("data-gbdraw-feature-id") and element.get("data-gbdraw-feature-part") == "block"
    }


@pytest.mark.parametrize("mode", ["linear", "circular"])
def test_hiding_one_of_identical_features_keeps_the_rendered_id_of_the_other(mode):
    """OV-1485: identical features (same type and location) are told apart by
    an instance suffix on their rendered ID. The suffix is decided by the
    record's source features, so hiding one of them leaves the other's
    rendered ID, label ID, and catalog ID as they were; the live Web Result
    hides the hidden one and keeps the other's ID, as Generate draws it."""

    def request(*overrides):
        source = RecordInput(InMemoryRecordSource(_identical_features_record()), record_key="one")
        if mode == "linear":
            return _linear(source, feature_overrides=overrides, config_overrides={
                "labels.linear.scope": "all", "canvas.resolve_overlaps": True,
            })
        return CircularDiagramRequest(records=(source,), options=CircularDiagramOptions(
            selected_features_set=TYPES, feature_overrides=overrides,
            config_overrides={"labels.circular.scope": "outer", "canvas.resolve_overlaps": True},
        ))

    def label_ids(svg: str) -> set[str]:
        return set(re.findall(r'data-label-feature-id="([^"]+)"', svg))

    first, second = (entry.biological_feature_id for entry in plan_request(request()).provenance[0].source_feature_catalog)
    assert (first, second) == (f"{first.split('~')[0]}~0", f"{first.split('~')[0]}~1")
    both_svg = _svg(request())
    both = _rendered_ids(both_svg)
    # The instance is the source index, a number for the first feature too.
    assert sorted(rendered_id.split("__instance_")[1].split("_")[0] for rendered_id in both) == ["0", "1"]
    assert label_ids(both_svg) == both
    prepared = build_request_diagram(request(FeatureOverride("one", first, feature_visibility="off")))
    svg = prepared.drawing.tostring()
    kept = _rendered_ids(svg)
    assert len(kept) == 1 and kept < both
    assert label_ids(svg) == kept
    catalog = build_prepared_interactive_context(prepared).features
    assert {feature["rendered_feature_svg_id"] for feature in catalog} == kept


@pytest.mark.parametrize("scope,expected", [("none", []), ("all", ["Renamed"])])
def test_text_only_edit_changes_a_shown_label_and_never_shows_one(scope, expected):
    base = plan_request(_linear(_collide(region=None)))
    cds = _source_id(base, 0, "CDS", 2001)
    request = _linear(
        _collide(region=None),
        selected_features_set=("CDS",),
        feature_overrides=(FeatureOverride("k", cds, label_text="Renamed"),),
        config_overrides={"labels.linear.scope": scope},
    )
    texts = [text for _id, text in _labels(_svg(request))]
    assert [text for text in texts if text in {"Renamed", "gtg start"}] == expected


@pytest.mark.parametrize("scope,other_labels", [("none", 0), ("outer", 1)])
def test_circular_label_on_shows_its_label_under_any_scope(scope, other_labels):
    source = RecordInput(GenBankInputSource(COLLIDE), record_key="k")
    options = {"selected_features_set": ("CDS", "tRNA")}
    base = plan_request(CircularDiagramRequest(records=(source,), options=CircularDiagramOptions(**options)))
    tx = _source_id(base, 0, "tRNA", 2550)
    svg = _svg(CircularDiagramRequest(records=(source,), options=CircularDiagramOptions(
        **options,
        feature_overrides=(FeatureOverride("k", tx, label_visibility="on", label_text="TX label"),),
        config_overrides={"labels.circular.scope": scope},
    )))
    assert (svg.count(">TX label<"), svg.count("tRNA-Leu")) == (1, other_labels)


def test_label_on_without_text_falls_back_to_type_and_source_selector_location():
    # The same text as the Web's resolveDefaultLabelText: "<type> <selector location>".
    base = plan_request(_linear(_collide()))
    x = _source_id(base, 0, "misc_feature", 2401)
    request = _linear(
        _collide(),
        feature_overrides=(FeatureOverride("k", x, label_visibility="on"),),
        config_overrides={"labels.linear.scope": "none"},
    )
    assert [text for _id, text in _labels(_svg(request))] == ["misc_feature 2400..2500"]


def test_identity_annotation_attaches_to_its_feature_after_crop():
    base = plan_request(_linear(_collide()))
    x = _source_id(base, 0, "misc_feature", 2401)
    annotations = AnnotationOptions(sets=(AnnotationSet(
        id="marks",
        annotations=(RegionAnnotation(id="x", target=FeatureIdentitySpan("k", x), label="X"),),
    ),))
    plan = plan_request(_linear(_collide(), annotations=annotations))
    assert [item.segments for item in plan.resolved_annotations.annotations] == [((2200, 2300),)]
    assert plan.resolved_annotations.warnings == ()


def test_identity_annotation_outside_the_crop_is_skipped_as_unmatched():
    base = plan_request(_linear(_collide(region=None)))
    early = _source_id(base, 0, "CDS", 301)
    annotations = AnnotationOptions(sets=(AnnotationSet(
        id="marks", annotations=(RegionAnnotation(id="a", target=FeatureIdentitySpan("k", early)),),
    ),))
    plan = plan_request(_linear(_collide(region="2001-4000"), annotations=annotations))
    assert plan.resolved_annotations.annotations == ()
    assert [(w.code, w.missing_count) for w in plan.resolved_annotations.warnings] == [
        ("feature_selector_unmatched", 1)
    ]


def test_edits_that_are_not_drawn_notify_and_generate_succeeds():
    base = plan_request(_linear(_collide(region=None)))
    early = _source_id(base, 0, "CDS", 301)
    request = _linear(
        _collide(region="2001-4000"),
        feature_overrides=(
            FeatureOverride("k", early, feature_visibility="on", label_text="Early"),
            FeatureOverride("k", "fdeadbeef", label_visibility="off"),
        ),
    )
    plan = plan_request(request)
    assert [
        (n.biological_feature_id, n.status, n.kinds) for n in plan.inputs.feature_identity_notices
    ] == [
        (early, "crop_excluded", ("feature_visibility", "label_text")),
        ("fdeadbeef", "unresolved", ("label_visibility",)),
    ]
    assert build_request_diagram(request).feature_identity_notices == plan.inputs.feature_identity_notices


def test_identity_rows_decide_before_visibility_table_rules():
    base = plan_request(_linear(_collide()))
    x, y = _source_id(base, 0, "misc_feature", 2401), _source_id(base, 0, "misc_feature", 2601)
    table = DataFrame(
        [["*", "misc_feature", "location", ".*", "off"]],
        columns=["record_id", "feature_type", "qualifier", "value", "action"],
    )
    request = _linear(
        _collide(),
        feature_visibility_table=table,
        feature_overrides=(FeatureOverride("k", x, feature_visibility="on"),),
    )
    drawn = _drawn(_svg(request))
    assert (_drawn_id(base, 0, x), 0) in drawn
    assert (_drawn_id(base, 0, y), 0) not in drawn


def test_legend_lists_the_type_of_a_feature_shown_by_its_edit():
    base = plan_request(_linear(_collide()))
    x = _source_id(base, 0, "misc_feature", 2401)

    def legend(**options):
        svg = _svg(_linear(_collide(), selected_features_set=("CDS",), **options))
        return {text for text in re.findall(r">([^<>]+)</text>", svg) if text in {"CDS", "misc_feature"}}

    assert legend() == {"CDS"}
    assert legend(feature_overrides=(FeatureOverride("k", x, feature_visibility="on"),)) == {
        "CDS", "misc_feature"
    }


def test_exclude_matching_keeps_the_type_selection_and_skips_table_rules():
    base = plan_request(_linear(_collide()))
    x, y = _source_id(base, 0, "misc_feature", 2401), _source_id(base, 0, "misc_feature", 2601)
    table = DataFrame(
        [["*", "misc_feature", "location", ".*", "show"]],
        columns=["record_id", "feature_type", "qualifier", "value", "action"],
    )
    request = _linear(
        _collide(),
        selected_features_set=("CDS",),
        feature_visibility_table=table,
        feature_overrides=(FeatureOverride("k", x, feature_visibility="exclude_matching"),),
    )
    drawn = _drawn(_svg(request))
    assert (_drawn_id(base, 0, x), 0) not in drawn
    assert (_drawn_id(base, 0, y), 0) in drawn


def _protein_tags(extraction) -> list[str]:
    return [protein.locus_tag for protein in extraction.proteins_by_record[0]]


@pytest.mark.parametrize("mode", ["off", "exclude_matching"])
def test_hidden_and_excluded_cds_leave_losatp_protein_extraction(mode):
    base = plan_request(_linear(_collide(region=None)))
    cds = _source_id(base, 0, "CDS", 2001)
    request = _linear(
        _collide(region=None),
        feature_overrides=(FeatureOverride("k", cds, feature_visibility=mode),),
    )
    plan = plan_request(request)
    before = _protein_tags(_extract_linear_request_proteins(base.request, base.records, base.inputs, base.provenance, base.transforms))
    after = _protein_tags(_extract_linear_request_proteins(plan.request, plan.records, plan.inputs, plan.provenance, plan.transforms))
    assert "TESTA_0006" in before
    assert after == [tag for tag in before if tag != "TESTA_0006"]


def test_browser_protein_helper_resolves_rows_with_the_shared_resolver():
    from tests.test_protein_colinearity import _load_web_helper_namespace

    namespace = _load_web_helper_namespace()
    base = plan_request(_linear(_collide(region=None)))
    cds = _source_id(base, 0, "CDS", 2001)

    def extract(rows):
        result = json.loads(str(namespace["extract_cds_protein_fasta"](
            str(COLLIDE), "genbank", None, None, None, "1", 0, "k", None,
            None if rows is None else json.dumps(rows),
        )))
        assert "error" not in result, result
        return sorted(item["locus_tag"] for item in result["protein_map"].values())

    row = FeatureOverride("k", cds, feature_visibility="off").to_mapping()
    assert "TESTA_0006" in extract(None)
    assert extract([row]) == [tag for tag in extract(None) if tag != "TESTA_0006"]


def test_gff_feature_shown_by_its_edit_is_loaded_and_drawn(tmp_path):
    gff, fasta = tmp_path / "source.gff3", tmp_path / "source.fasta"
    fasta.write_text(">record\n" + "ATG" * 40 + "\n")
    gff.write_text(
        "##gff-version 3\n"
        "record\t.\tgene\t1\t18\t.\t+\t.\tID=hidden-gene\n"
        "record\t.\tCDS\t31\t60\t.\t+\t0\tID=shown-cds\n"
    )
    source = RecordInput(GffFastaInputSource(gff, fasta), record_key="one")
    gene = plan_request(
        _linear(source, selected_features_set=("CDS",))
    ).provenance[0].source_feature_catalog[0].biological_feature_id
    request = _linear(
        source,
        selected_features_set=("CDS",),
        feature_overrides=(FeatureOverride("one", gene, feature_visibility="on"),),
    )
    plan = plan_request(request)
    assert plan.inputs.feature_identity_notices == ()
    assert plan.inputs.record_features[0].overrides
    assert {feature.type for feature in plan.records[0].features} >= {"gene", "CDS"}


def _gff(record_key: str = "g", region: str | None = None) -> RecordInput:
    # NC_013668.gff3 links each CDS to its gene through Parent.
    return RecordInput(
        GffFastaInputSource(INPUTS / "NC_013668.gff3", INPUTS / "NC_013668.fasta"),
        record_key=record_key,
        region=parse_region_spec(region) if region else None,
    )


@pytest.mark.parametrize(
    ("request_type", "options_type"),
    [(LinearDiagramRequest, LinearDiagramOptions), (CircularDiagramRequest, CircularDiagramOptions)],
)
@pytest.mark.parametrize(
    "case", [
        "no row", "row on a loaded type", "row on an unloaded type", "table row on an unloaded type",
        "off row on an unloaded type",
    ],
)
def test_gff_is_parsed_once_whatever_the_identity_rows_turn_on(monkeypatch, case, request_type, options_type):
    def request(**options):
        return request_type(records=(_gff(),), options=options_type(selected_features_set=("CDS",), **options))

    catalog = plan_request(request()).provenance[0].source_feature_catalog
    first = {kind: next(e.biological_feature_id for e in catalog if e.feature_type == kind) for kind in ("gene", "CDS")}
    options = {
        "no row": {},
        "row on a loaded type": {"feature_overrides": (FeatureOverride("g", first["CDS"], label_visibility="on"),)},
        "row on an unloaded type": {"feature_overrides": (FeatureOverride("g", first["gene"], feature_visibility="on"),)},
        "table row on an unloaded type": {"feature_override_table": DataFrame([
            {"record": "#1", "feature_selector": f"hash={first['gene']}", "feature_visibility": "on"}])},
        "off row on an unloaded type": {"feature_overrides": (FeatureOverride("g", first["gene"], feature_visibility="off"),)},
    }[case]
    parses, parse = [], gff3_records.read_gff3_records
    monkeypatch.setattr(gff3_records, "read_gff3_records", lambda lines: parses.append(lines) or parse(lines))
    plan = plan_request(request(**options))
    assert len(parses) == 1
    assert ("gene" in {feature.type for feature in plan.records[0].features}) == ("unloaded" in case)


@pytest.mark.parametrize(
    ("request_type", "options_type"),
    [(LinearDiagramRequest, LinearDiagramOptions), (CircularDiagramRequest, CircularDiagramOptions)],
)
def test_gff_gene_shown_by_its_edit_keeps_parent_linked_cds_drawn(request_type, options_type):
    def request(*rows):
        return request_type(records=(_gff(),), options=options_type(
            selected_features_set=("CDS", "tRNA", "rRNA", "repeat_region"), feature_overrides=rows,
        ))

    def drawn_ids(svg: str) -> set[str]:
        return set(re.findall(r'data-gbdraw-feature-id="([^"]+)"', svg))

    base = plan_request(request())
    gene = next(
        entry.biological_feature_id
        for entry in base.provenance[0].source_feature_catalog
        if entry.feature_type == "gene"
    )
    shown = request(FeatureOverride("g", gene, feature_visibility="on"))
    before = drawn_ids(_svg(request()))
    assert len(before) > 100
    assert drawn_ids(_svg(shown)) == before | {_drawn_id(plan_request(shown), 0, gene)}


@pytest.mark.parametrize(
    ("request_type", "options_type"),
    [(LinearDiagramRequest, LinearDiagramOptions), (CircularDiagramRequest, CircularDiagramOptions)],
)
def test_gff_feature_hidden_by_its_edit_is_loaded_and_listed_but_not_drawn(request_type, options_type):
    # R-5 (Owner decision 2026-10-05): a feature with its own Feature visibility
    # stays in the Web Features list, which lists the catalog's biological
    # features, so GFF3 loads its type although the type filter drops it.
    from gbdraw.web_support.feature_metadata import extract_features_from_records_payload

    def request(*rows):
        return request_type(records=(_gff(),), options=options_type(
            selected_features_set=("CDS",), feature_overrides=rows,
        ))

    def drawn_ids(svg: str) -> set[str]:
        return set(re.findall(r'data-gbdraw-feature-id="([^"]+)"', svg))

    base = plan_request(request())
    gene = next(
        entry.biological_feature_id
        for entry in base.provenance[0].source_feature_catalog
        if entry.feature_type == "gene"
    )
    hidden = request(FeatureOverride("g", gene, feature_visibility="off"))
    plan = plan_request(hidden)
    assert plan.inputs.feature_identity_notices == ()
    payload = extract_features_from_records_payload(
        plan.records, selected_features=["CDS"], record_features=plan.inputs.record_features,
        include_biological_features=True,
    )
    assert "gene" in {feature["type"] for feature in payload["biological_features"]}
    assert "gene" not in {feature["type"] for feature in payload["features"]}
    assert drawn_ids(_svg(hidden)) == drawn_ids(_svg(request()))


def test_crop_notice_message_covers_a_feature_removed_by_the_type_filter_inside_the_crop():
    gene = _source_id(plan_request(_linear(_gff(), selected_features_set=("CDS",))), 0, "gene", 585)
    plan = plan_request(_linear(
        _gff(region="1-50000"),
        selected_features_set=("CDS",),
        feature_overrides=(FeatureOverride("g", gene, label_visibility="on"),),
    ))
    [notice] = plan.inputs.feature_identity_notices
    # The gene (585..4171) is inside the crop; the GFF3 type filter removed it.
    assert notice.status == "crop_excluded"
    assert "outside the record's crop" not in notice.message
    assert "loading" in notice.message


def test_override_binding_reads_each_record_catalog_once():
    base = plan_request(_linear(_collide(region=None)))
    catalog = base.provenance[0].source_feature_catalog
    passes = []

    class CountingCatalog(tuple):
        def __iter__(self):
            passes.append(1)
            return super().__iter__()

    rows = tuple(FeatureOverride("k", entry.biological_feature_id, label_text="x") for entry in catalog[:3])
    bindings = {
        row.identity: (IdentityBinding(0, entry.source_feature_index, "present"),)
        for row, entry in zip(rows, catalog, strict=False)
    }
    [resolved] = bind_feature_overrides(rows, bindings, (CountingCatalog(catalog),))
    assert sorted(resolved) == sorted(entry.source_feature_index for entry in catalog[:3])
    assert len(passes) == 1


def test_package_api_reports_notices_for_unresolved_placements():
    # Owner Q3 = A: an exact placement whose identity the source lacks notifies.
    records = read_genbank(COLLIDE)
    diagram = draw_linear(
        records,
        options=LinearOptions(features=FeatureOptions(
            types=TYPES,
            placements=(FeaturePlacementOverride("record-1", "fdeadbeef", FeaturePlacementTarget("main")),),
        )),
    )
    assert [(n.record_key, n.status) for n in diagram.feature_identity_notices] == [
        ("record-1", "unresolved")
    ]


def test_cli_session_replay_applies_rows_and_logs_notices(tmp_path, caplog):
    from gbdraw.linear import linear_main
    from gbdraw.session import save_session_document

    # Python session writers store the resolved (cropped) record, so this uses the whole record.
    base = plan_request(_linear(_collide(region=None)))
    x, y = _source_id(base, 0, "misc_feature", 2401), _source_id(base, 0, "misc_feature", 2601)
    request = _linear(
        _collide(region=None),
        feature_overrides=(
            FeatureOverride("k", x, feature_visibility="off"),
            FeatureOverride("k", "fdeadbeef", feature_visibility="off"),
        ),
    )
    session = tmp_path / "identity.gbdraw"
    document = save_session_document(session, request)
    assert session_view(document.to_dict())["renderRequest"]["diagramOptions"]["featureOverrides"] == [
        row.to_mapping() for row in request.options.feature_overrides
    ]
    prefix = tmp_path / "replayed"
    with caplog.at_level(logging.WARNING):
        linear_main(["--session", str(session), "-o", str(prefix), "-f", "svg"])
    drawn = _drawn(prefix.with_suffix(".svg").read_text(encoding="utf-8"))
    assert (_drawn_id(base, 0, x), 0) not in drawn
    assert (_drawn_id(base, 0, y), 0) in drawn
    assert any(
        "feature_identity_unresolved" in message and "fdeadbeef" in message
        for message in caplog.messages
    )


def test_override_rows_reject_empty_or_multiline_edits():
    from gbdraw.exceptions import ValidationError

    with pytest.raises(ValidationError, match="at least one edit"):
        FeatureOverride("k", "f1")
    with pytest.raises(ValidationError, match="one non-blank line"):
        FeatureOverride("k", "f1", label_text="two\nlines")
    with pytest.raises(ValidationError, match="Duplicate feature override identity"):
        LinearDiagramOptions(feature_overrides=(
            FeatureOverride("k", "f1", label_text="a"), FeatureOverride("k", "f1", label_visibility="on"),
        ))


def test_collide_fixture_layout_is_as_documented():
    record = next(SeqIO.parse(COLLIDE, "genbank"))
    spans = [(f.type, int(f.location.start) + 1, int(f.location.end)) for f in record.features if f.type in {"misc_feature", "tRNA"}]
    assert spans == [
        ("misc_feature", 2401, 2500), ("tRNA", 2550, 2620),
        ("misc_feature", 2601, 2700), ("tRNA", 2750, 2820),
    ]


def test_session_catalog_of_cropped_same_coordinate_features_beside_another_record(tmp_path):
    """A Linear record drawn beside another record names a feature
    `<source hash>_record_<n>`, and two features at the same coordinates add
    `__instance_<source index>_<digest>` after that. A cropped record keeps
    the source hash, so the catalog reads it under both suffixes."""
    from gbdraw.linear import linear_main

    testa, testb = (
        f"{chunk.strip()}\n//\n"
        for chunk in re.split(r"^//\s*$", (FIXTURES / "web_batch_two_records.gb").read_text(), flags=re.M)
        if chunk.strip().startswith("LOCUS")
    )
    twin = '     CDS             301..600\n                     /locus_tag="TWIN_A"\n'
    (tmp_path / "a.gb").write_text(testa.replace("     CDS             301..600\n", twin + "     CDS             301..600\n"))
    (tmp_path / "b.gb").write_text(testb)
    session = tmp_path / "out.gbdraw"
    linear_main([
        "--gbk", str(tmp_path / "a.gb"), str(tmp_path / "b.gb"), "--region", "TESTA:201-3800",
        "-o", str(tmp_path / "out"), "-f", "svg", "--session_output", str(session),
    ])

    item = session_view(read_session_payload(session))["editorState"]["featureCatalog"]["items"][0]
    twins = sorted(
        (feature["svgId"], feature["biologicalFeatureId"])
        for feature in item["features"]
        if "__instance_" in feature["svgId"]
    )
    assert [biological_id for _, biological_id in twins] == ["f3ccacda4~1", "f3ccacda4~2"]
    assert all(re.fullmatch(r"f3ccacda4_record_1__instance_[12]_[0-9a-f]{16}", svg_id) for svg_id, _ in twins)


@pytest.mark.parametrize(("rule_value", "colored"), [("^fb97a00d7~2@record-1$", True), ("^fb97a00d7@record-1$", False)])
def test_crop_keeping_one_of_two_hash_colliding_features_names_it_by_the_source_catalog(tmp_path, rule_value, colored):
    """CDS T_A and T_B of PROBE1 share the feature hash fb97a00d7; the crop keeps T_A alone. Its feature ID is the
    one the whole record's source catalog gives it (`fb97a00d7~2`, by its source index), not the bare hash that
    naming the features of the drawn crop alone gave it before, so a `hash` rule naming the bare hash colors
    nothing (D-96)."""
    from gbdraw.linear import linear_main

    def cds(start: int, end: int, tag: str) -> SeqFeature:
        return SeqFeature(SimpleLocation(start, end, strand=1), type="CDS", qualifiers={"locus_tag": [tag]})

    record = SeqRecord(Seq("A" * 200_000), id="PROBE1", name="PROBE1", description="OV-4099 probe.", features=[
        SeqFeature(SimpleLocation(0, 200_000, strand=1), type="source"),
        cds(10_000, 10_300, "T_C"), cds(163_968, 164_268, "T_A"), cds(185_307, 185_607, "T_B"),
    ], annotations={"molecule_type": "DNA"})
    SeqIO.write(record, tmp_path / "probe.gb", "genbank")
    (tmp_path / "rule.tsv").write_text(f"CDS\thash\t{rule_value}\t#ff0000\tmine\n")
    linear_main([
        "--gbk", str(tmp_path / "probe.gb"), "--region", "PROBE1:160001-170000", "-t", str(tmp_path / "rule.tsv"),
        "-o", str(tmp_path / "out"), "-f", "svg",
    ])

    fills = {
        element.get("id"): element.get("fill")
        for element in ET.parse(tmp_path / "out.svg").iter("{http://www.w3.org/2000/svg}path")
        if element.get("data-gbdraw-feature-id")
    }
    assert fills == {"fb97a00d7": "#ff0000" if colored else "#54bcf8"}
