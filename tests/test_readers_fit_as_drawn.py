"""The readers outside record planning read a record as the drawing of their mode does (OV-4059).

Records of 100 bp with CDS ``in`` 21..41 and either ``x`` 81..110 (past the end; a span over the origin where the
record is drawn circular) or ``y`` 61..170 (longer than the record; no drawing shows it). Protein comparisons are
Linear only, so the protein readers read by the Linear rule: a record's display transform, else its file topology.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence
from typing import NamedTuple

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

import gbdraw
from gbdraw.analysis.protein_colinearity import (
    extract_cds_proteins,
    extract_web_stable_cds_proteins,
    source_protein_letters,
)
from gbdraw.api import (
    AnnotationOptions,
    AnnotationSet,
    FeatureSpan,
    RegionAnnotation,
    apply_region_specs,
    build_interactive_svg_context,
    parse_region_specs,
    resolve_annotations,
)
from gbdraw.api.request_render import plan_request
from gbdraw.api.requests import (
    CircularDiagramRequest,
    InMemoryRecordSource,
    LinearDiagramRequest,
    RecordDisplayOptions,
    RecordInput,
    RecordPresentation,
)
from gbdraw.comparisons.locate import RecordWindow, locate_query
from gbdraw.layout.record_coordinates import RecordDisplayTransform
from gbdraw.layout.record_transform import records_as_drawn, unset_record_transform

SEQUENCE = ("atggcatgcaaatgcgcatgctaaatggcatgcaaatgcgcatgctaaatggcatgcaaatgcgcatgctaa" * 3)[:100]
TOPOLOGIES = ("linear", "circular")


def _record(record_id: str, topology: str, tail: tuple[int, int, str]) -> SeqRecord:
    record = SeqRecord(Seq(SEQUENCE), id=record_id, name=record_id, description=".")
    record.annotations.update({"molecule_type": "DNA", "topology": topology})
    start, end, tag = tail
    record.features = [
        SeqFeature(FeatureLocation(0, 100, 1), type="source"),
        SeqFeature(FeatureLocation(20, 41, 1), type="CDS", qualifiers={"locus_tag": ["in"]}),
        SeqFeature(FeatureLocation(start, end, 1), type="CDS", qualifiers={"locus_tag": [tag]}),
    ]
    return record


def _whole_a(topology: str) -> list[SeqRecord]:
    """A: CDS ``x`` 81..110 runs past the record's end."""
    return [_record(f"x{topology[0]}", topology, (80, 110, "x"))]


def _crop_b(topology: str) -> list[SeqRecord]:
    """B: the crop 1-50 of A holds the share of ``x`` past the origin."""
    return apply_region_specs(_whole_a(topology), parse_region_specs([f"x{topology[0]}:1-50"]))


def _whole_c(topology: str) -> list[SeqRecord]:
    """C: CDS ``y`` 61..170 is longer than its record."""
    return [_record(f"y{topology[0]}", topology, (60, 170, "y"))]


def _crop_d(topology: str) -> list[SeqRecord]:
    """D: the crop 71-90 of C, inside ``y``."""
    return apply_region_specs(_whole_c(topology), parse_region_specs([f"y{topology[0]}:71-90"]))


CASES = {"A": _whole_a, "B": _crop_b, "C": _whole_c, "D": _crop_d}


def _circular(records: Sequence[SeqRecord], is_circular: bool) -> list[RecordDisplayTransform]:
    return [dataclasses.replace(unset_record_transform(record), is_circular=is_circular) for record in records]


def _proteins(records: Sequence[SeqRecord], **kwargs: object) -> dict[str, int]:
    extraction = extract_cds_proteins(records, **kwargs)  # type: ignore[arg-type]
    return {str(protein.locus_tag): len(protein.sequence) for protein in extraction.proteins_by_record[0]}


def _features(record: SeqRecord) -> dict[str, str]:
    return {
        str(feature.qualifiers["locus_tag"][0]): str(feature.location)
        for feature in record.features if feature.type == "CDS"
    }


@pytest.mark.parametrize("case", ["A", "B"])
def test_a_linear_record_reads_no_protein_past_its_end_unless_drawn_circular(case: str) -> None:
    """Test 1: on a linear record, ``x`` (or its share in the crop) is read only when its display is circular."""

    records = CASES[case]("linear")
    assert "x" not in _proteins(records)
    assert "x" not in _proteins(records, record_transforms=_circular(records, False))
    assert _proteins(records, record_transforms=_circular(records, True))["x"] == (10 if case == "A" else 3)
    # A circular record reads it by its topology, and a display that draws it linear leaves it out.
    circular = CASES[case]("circular")
    assert "x" in _proteins(circular)
    assert "x" not in _proteins(circular, record_transforms=_circular(circular, False))


@pytest.mark.parametrize("topology", TOPOLOGIES)
def test_a_crop_inside_a_cds_longer_than_its_record_reads_no_protein(topology: str) -> None:
    """Test 2: ``y`` fits no drawing of C, so no reader reads it in the crop D."""

    records = _crop_d(topology)
    assert _proteins(records) == {}
    assert _proteins(records, record_transforms=_circular(records, True)) == {}


def _annotation(records: Sequence[SeqRecord], tag: str, mode: str) -> tuple[object, ...]:
    """What ``resolve_annotations`` reads for a FeatureSpan on ``tag``: its span, or the unmatched warning."""

    annotation = RegionAnnotation("a", FeatureSpan(None, (f"locus_tag={tag}",)), label=tag)
    bundle = resolve_annotations(AnnotationOptions(sets=(AnnotationSet("s", (annotation,)),)), records, mode=mode)
    return (
        tuple(segment for resolved in bundle.annotations for segment in resolved.segments),
        tuple(warning.code for warning in bundle.warnings),
    )


UNMATCHED = ((), ("feature_selector_unmatched",))


@pytest.mark.parametrize("topology", TOPOLOGIES)
def test_an_annotation_on_a_feature_reads_it_only_where_its_mode_draws_it(topology: str) -> None:
    """Test 3: a FeatureSpan on ``x`` resolves where the drawing of the mode shows ``x`` (Circular always draws
    it over the origin, Linear only on a record drawn circular); on ``y``, which no drawing shows, it is unmatched
    in both modes."""

    whole = _whole_a(topology)
    assert _annotation(whole, "x", "circular") == (((80, 110),), ())
    assert _annotation(whole, "x", "linear") == ((((80, 110),), ()) if topology == "circular" else UNMATCHED)
    for records in (_whole_c(topology), _crop_d(topology)):
        assert _annotation(records, "y", "linear") == UNMATCHED
        assert _annotation(records, "y", "circular") == UNMATCHED


def _popup(records: Sequence[SeqRecord], mode: str) -> dict[str, tuple[int, int]]:
    context = build_interactive_svg_context(
        records, selected_features_set=["CDS"], mode=mode, linear_rendered_feature_ids=mode == "linear",
    )
    return {str(feature["locus_tag"]): (int(feature["start"]), int(feature["end"])) for feature in context.features}  # type: ignore[call-overload]


@pytest.mark.parametrize("topology", TOPOLOGIES)
def test_the_popup_context_lists_only_the_features_its_mode_draws(topology: str) -> None:
    """Test 4: the popup context of crop D has no entry for ``y``; of record A, one for ``x`` where the drawing of
    the mode shows it."""

    assert "y" not in _popup(_crop_d(topology), "linear")
    assert "y" not in _popup(_crop_d(topology), "circular")
    assert ("x" in _popup(_whole_a(topology), "linear")) is (topology == "circular")
    assert _popup(_whole_a(topology), "circular")["x"] == (80, 110)


def _plan(records: list[SeqRecord], mode: str, display: bool | None):  # type: ignore[no-untyped-def]
    request_type = LinearDiagramRequest if mode == "linear" else CircularDiagramRequest
    return plan_request(request_type(records=tuple(
        RecordInput(InMemoryRecordSource(record), display=RecordDisplayOptions(is_circular=display))
        for record in records
    )))


# A FeatureSpan on each CDS of the cases: it resolves where its CDS is read, else it is unmatched.
_TAG_ANNOTATIONS = AnnotationOptions(sets=(AnnotationSet("s", tuple(
    RegionAnnotation(tag, FeatureSpan(None, (f"locus_tag={tag}",)), label=tag) for tag in ("in", "x", "y")
)),))


class _ReaderRows(NamedTuple):
    """What every reader reads of the records: proteins as (locus_tag, letters, start, end), annotations as (id,
    segments), annotation warnings as (code, id), popup CDS entries as (locus_tag, start, end)."""

    proteins: list[tuple[str, str, int, int]]
    stable_proteins: list[tuple[str, str, int, int]]
    source_letters: object
    annotations: list[tuple[str, tuple[tuple[int, int], ...]]]
    annotation_warnings: list[tuple[str, str]]
    popup: list[tuple[str, int, int]]


def _reader_rows(
    records: Sequence[SeqRecord], transforms: Sequence[RecordDisplayTransform] | None, mode: str
) -> _ReaderRows:
    """What every reader reads of ``records``: the protein readers, annotation resolution (segments and warnings)
    and the popup context's CDS entries, each given ``transforms``."""

    extraction = extract_cds_proteins(records, record_transforms=transforms)
    stable = extract_web_stable_cds_proteins(records, record_transforms=transforms)
    bundle = resolve_annotations(_TAG_ANNOTATIONS, records, mode=mode, record_transforms=transforms)
    context = build_interactive_svg_context(
        records, selected_features_set=["CDS"], mode=mode, linear_rendered_feature_ids=mode == "linear",
        record_transforms=transforms,
    )
    return _ReaderRows(
        sorted((str(p.locus_tag), str(p.sequence), p.start, p.end) for p in extraction.proteins_by_record[0]),
        sorted((str(p.locus_tag), str(p.sequence), p.start, p.end) for p in stable.proteins_by_record[0]),
        source_protein_letters(records, record_transforms=transforms),
        sorted((resolved.id, resolved.segments) for resolved in bundle.annotations),
        sorted((warning.code, warning.annotation_id) for warning in bundle.warnings),
        sorted(
            (str(feature["locus_tag"]), int(feature["start"]), int(feature["end"]))  # type: ignore[call-overload]
            for feature in context.features
        ),
    )


@pytest.mark.parametrize("display", [None, True, False], ids=["display-none", "display-circular", "display-linear"])
@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize("topology", TOPOLOGIES)
@pytest.mark.parametrize("case", sorted(CASES))
def test_readers_on_raw_records_read_what_the_planner_prepares(
    case: str, topology: str, mode: str, display: bool | None
) -> None:
    """Test 5 (CLI = API): with the plan's transforms, each reader reads the raw records as it reads the records
    record planning prepared for the drawing, and the planner's fit is the one owner's (``fit_as_drawn``)."""

    raw = CASES[case](topology)
    plan = _plan(raw, mode, display)
    transforms = plan.transforms
    assert [_features(record) for record in records_as_drawn(raw, transforms, circle_diagram=mode == "circular")] == [
        _features(record) for record in plan.records
    ]
    rows = _reader_rows(raw, transforms, mode)
    assert rows == _reader_rows(plan.records, transforms, mode)
    # Each reader reads the CDS the drawing draws: annotation resolution and the popup context in both modes, the
    # protein readers (Linear only) in Linear.
    drawn = sorted(_features(plan.records[0]))
    assert [annotation_id for annotation_id, _ in rows.annotations] == drawn
    assert [entry[0] for entry in rows.popup] == drawn
    if mode == "linear":
        assert [protein[0] for protein in rows.proteins] == drawn
    if display is None:
        # With no display option, a reader given no transforms reads the raw records as draw_* of its mode does.
        assert _reader_rows(raw, None, mode) == _reader_rows(plan.records, transforms, mode)


@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize("case", ["A", "B"])
def test_a_reversed_record_drawn_circular_reads_the_span_over_its_origin(case: str, mode: str) -> None:
    """OV-4143: a reversal writes ``x`` over the origin as a part before it (``[-10:20]``), the form the drawing
    reads (``location_over_origin``); a reader given the planner's reversed records reads them as they are."""

    plan = plan_request((LinearDiagramRequest if mode == "linear" else CircularDiagramRequest)(records=tuple(
        RecordInput(InMemoryRecordSource(record), presentation=RecordPresentation(reverse_complement=True))
        for record in CASES[case]("circular")
    )))
    assert [_features(record) for record in records_as_drawn(
        plan.records, plan.transforms, circle_diagram=mode == "circular",
    )] == [_features(record) for record in plan.records]
    assert _proteins(plan.records, record_transforms=plan.transforms)["x"] == (10 if case == "A" else 3)


@pytest.mark.parametrize("drawing", ["circular", "linear-drawn-circular", "linear-drawn-linear"])
@pytest.mark.parametrize("topology", TOPOLOGIES)
def test_a_record_holding_the_reversed_form_is_drawn_over_its_origin_where_drawn_as_a_circle(
    topology: str, drawing: str, caplog: pytest.LogCaptureFixture
) -> None:
    """OV-4227: an in-memory record that already holds ``x`` in the form a reversal writes (``[-10:20]``) draws it
    over the origin wherever the record is drawn as a circle, as the same record unreversed does, and names no
    feature outside its record; Linear drawing it linear leaves ``x`` out and names it."""

    record = _whole_a(topology)[0].reverse_complement(
        id="xr", name="xr", description=".", annotations=True, features=True,
    )
    assert _features(record)["x"] == "[-10:20](-)"
    draw = gbdraw.draw_circular if drawing == "circular" else gbdraw.draw_linear
    displays = None if drawing == "circular" else [RecordDisplayOptions(is_circular=drawing == "linear-drawn-circular")]
    with caplog.at_level("WARNING", logger="gbdraw.api.input_summary"):
        svg = draw([record], record_displays=displays).to_svg(interactive=True)
    outside = [entry.getMessage() for entry in caplog.records if "does not fit in the record" in entry.getMessage()]
    drawn_as_a_circle = drawing != "linear-drawn-linear"
    assert ('"locus_tag":["x"]' in svg) is drawn_as_a_circle
    assert '"locus_tag":["in"]' in svg
    assert outside == ([] if drawn_as_a_circle else [
        "Record xr (in-memory record): left out 1 feature that does not fit in the record's 100 bp: "
        "CDS complement(-9..20) (x)."
    ])


@pytest.mark.parametrize("topology", TOPOLOGIES)
def test_locate_offers_as_a_reference_gene_only_what_the_derived_drawing_reads(topology: str) -> None:
    """Locate is mode-free and its derived drawing is Linear with no display option, so it reads the reference
    by its file topology: a CDS past a linear record's end is neither a reference gene nor a cut one; on a
    circular record it is read over the origin, cut by a window that ends there and searched in one across it."""

    def genes(window: RecordWindow) -> tuple[dict[str, tuple[int, int]], dict[str, tuple[int, int]]]:
        reference = locate_query(
            _whole_a(topology)[0], file_key="f", record_key="r", windows=[window], program="tlosatn",
        ).reference
        return (
            {str(gene.cds.locus_tag): (gene.cds.start, gene.cds.end) for gene in reference.genes},
            {str(cds.locus_tag): (cds.start, cds.end) for cds in reference.cut_genes},
        )

    searched, cut = genes(RecordWindow(1, 100))
    assert searched == {"in": (21, 41)}
    assert cut == ({"x": (81, 10)} if topology == "circular" else {})
    if topology == "circular":
        assert genes(RecordWindow(71, 50)) == ({"in": (21, 41), "x": (81, 10)}, {})
