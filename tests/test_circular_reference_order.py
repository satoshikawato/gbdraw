"""``record_order`` "reference": the records of one Circular figure ordered and oriented against a reference genome
from a hits table (D-105, Contract ``PD-OI-2242``), resolved once into the record positions and reverse flags."""

from __future__ import annotations

import re

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.record_order import OrderDrawnRecord, OrderReferenceRecord, decide_reference_order
from gbdraw.api.options import CircularDiagramOptions, CircularMultiRecordOptions, CircularRecordOrderOptions
from gbdraw.api.record_planning import record_is_reverse_complemented
from gbdraw.api.request_render import plan_circular_request
from gbdraw.api.requests import CircularDiagramRequest, InMemoryRecordSource, RecordInput, RecordPresentation
from gbdraw.exceptions import ValidationError
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.mode_profiles import ComparisonThresholds

_ALL_ROWS = ComparisonThresholds(evalue=1.0, bitscore=0.0, identity=0.0, alignment_length=0)


def _hit(query: str, subject: str, qstart: int, qend: int, sstart: int, send: int, *, evalue: float = 1e-50) -> dict:
    length = abs(qend - qstart) + 1
    return {
        "query": query, "subject": subject, "identity": 99.0, "alignment_length": length, "mismatches": 0,
        "gap_opens": 0, "qstart": qstart, "qend": qend, "sstart": sstart, "send": send, "evalue": evalue,
        "bitscore": 2.0 * length,
    }


def _rows(*hits: dict) -> pd.DataFrame:
    return pd.DataFrame(list(hits), columns=list(COMPARISON_COLUMNS))


def _decide(rows: pd.DataFrame, drawn: tuple[str, ...], references: tuple[OrderReferenceRecord, ...], **kwargs):
    keep = kwargs.pop("keep_orientation", tuple(False for _ in drawn))
    return decide_reference_order(
        rows, drawn=tuple(OrderDrawnRecord(name, 100_000, kept) for name, kept in zip(drawn, keep, strict=True)),
        references=references, thresholds=kwargs.pop("thresholds", _ALL_ROWS), table_name="hits.tsv",
    )


_REF = (OrderReferenceRecord("ref", 10_000, circular=True),)


def test_two_contigs_order_by_their_place_on_the_reference_and_the_reversed_one_is_turned() -> None:
    # Design section 6: contig 2 lies at the reference start, contig 1 reversed at its middle.
    rows = _rows(
        _hit("contig1", "ref", 1, 2_000, 6_000, 4_001),
        _hit("contig2", "ref", 1, 1_500, 101, 1_600),
    )
    decision = _decide(rows, ("contig1", "contig2"), _REF)
    assert decision.order == (1, 0)
    assert decision.reversed == frozenset({0})
    assert decision.unplaced == ()


def test_the_table_may_name_the_drawn_records_in_its_subject_column() -> None:
    # gbdraw's own search (the ring search) puts the reference on the query side.
    rows = _rows(
        _hit("ref", "contig1", 6_000, 4_001, 1, 2_000),
        _hit("ref", "contig2", 101, 1_600, 1, 1_500),
    )
    decision = _decide(rows, ("contig1", "contig2"), _REF)
    assert decision.order == (1, 0) and decision.reversed == frozenset({0})


def test_a_contig_across_a_circular_reference_origin_is_placed_once_at_the_origin() -> None:
    # Contig x: most of it at both ends of the reference, one short repeat hit in the middle. On a circular
    # reference its hits are read on the circle cut at their widest gap, so x is placed at the origin (end side),
    # after contig y at 7,000; read as a line, the weighted median would be the repeat hit in the middle.
    hits = (
        _hit("x", "ref", 1, 300, 51, 350),
        _hit("x", "ref", 301, 350, 4_976, 5_025),
        _hit("x", "ref", 351, 650, 9_551, 9_850),
        _hit("y", "ref", 1, 500, 6_751, 7_250),
    )
    assert _decide(_rows(*hits), ("x", "y"), _REF).order == (1, 0)
    linear = (OrderReferenceRecord("ref", 10_000, circular=False),)
    assert _decide(_rows(*hits), ("x", "y"), linear).order == (0, 1)


def test_records_without_hits_are_drawn_last_in_file_order() -> None:
    rows = _rows(_hit("b", "ref", 1, 500, 2_001, 2_500), _hit("d", "ref", 1, 500, 501, 1_000))
    decision = _decide(rows, ("a", "b", "c", "d"), _REF)
    assert decision.order == (3, 1, 0, 2)
    assert decision.unplaced == (0, 2)


def test_rows_below_the_comparison_thresholds_do_not_count() -> None:
    rows = _rows(_hit("a", "ref", 1, 500, 2_001, 2_500, evalue=1.0), _hit("b", "ref", 1, 500, 501, 1_000))
    strict = ComparisonThresholds(evalue=1e-10, bitscore=0.0, identity=0.0, alignment_length=0)
    decision = _decide(rows, ("a", "b"), _REF, thresholds=strict)
    assert decision.order == (1, 0) and decision.unplaced == (0,)


def test_a_record_goes_to_the_reference_record_with_most_aligned_bases_ties_in_reference_order() -> None:
    references = (OrderReferenceRecord("chr1", 10_000, True), OrderReferenceRecord("chr2", 10_000, True))
    rows = _rows(
        _hit("a", "chr2", 1, 900, 9_001, 9_900),
        _hit("a", "chr1", 1, 400, 101, 500),
        _hit("b", "chr1", 1, 500, 5_001, 5_500),
        _hit("c", "chr2", 1, 300, 9_601, 9_900),
        _hit("c", "chr1", 301, 600, 8_001, 8_300),
    )
    # a: chr2 (900 > 400); b: chr1 at 5,250; c: a tie, so chr1 at 8,150 (on chr2 it would follow a, at 9,750).
    assert _decide(rows, ("a", "b", "c"), references).order == (1, 2, 0)


def test_orientation_turns_only_above_half_and_keeps_a_record_the_user_reversed() -> None:
    half = _rows(_hit("a", "ref", 1, 500, 1, 500), _hit("a", "ref", 501, 1_000, 2_000, 1_501))
    assert _decide(half, ("a",), _REF).reversed == frozenset()
    reverse = _rows(_hit("a", "ref", 1, 500, 1, 500), _hit("a", "ref", 501, 1_100, 2_100, 1_501))
    assert _decide(reverse, ("a",), _REF).reversed == frozenset({0})
    assert _decide(reverse, ("a",), _REF, keep_orientation=(True,)).reversed == frozenset()


def test_a_table_that_names_unknown_records_is_refused_with_their_names() -> None:
    rows = _rows(_hit("contig1", "ref", 1, 500, 1, 500), _hit("ghost", "ref", 1, 500, 1, 500),
                 _hit("contig1", "elsewhere", 1, 500, 1, 500))
    with pytest.raises(ValidationError, match=r"hits\.tsv names records .*ghost, elsewhere"):
        _decide(rows, ("contig1",), _REF)


def test_a_row_between_two_drawn_records_is_refused() -> None:
    # A9 (Owner-delegated): a row must compare a drawn record with a reference record; drawn names in both
    # columns leave the drawn side untold, as the ring reader refuses such a table.
    rows = _rows(_hit("a", "b", 1, 500, 1, 500))
    with pytest.raises(ValidationError, match=r"names drawn records in both its query and its subject column"):
        _decide(rows, ("a", "b"), _REF)


def test_a_row_between_two_reference_records_is_refused() -> None:
    references = (OrderReferenceRecord("chr1", 10_000, True), OrderReferenceRecord("chr2", 10_000, True))
    rows = _rows(_hit("a", "chr1", 1, 500, 1, 500), _hit("chr1", "chr2", 1, 500, 1, 500))
    with pytest.raises(ValidationError, match=r"compares chr1 with chr2"):
        _decide(rows, ("a",), references)


def test_a_table_whose_ids_fit_both_readings_is_refused_not_read_one_way() -> None:
    # Finding A1 / D-119: draft and reference share record IDs and the table is written `-query draft -subject
    # ref`. Read with the subject as the drawn side it would put c2 at c1's start and c1 last; the drawn side is
    # decided once per table by the ring reader's rule, which cannot tell it here, so the table is refused.
    references = (OrderReferenceRecord("c1", 10_000, True), OrderReferenceRecord("c2", 10_000, True))
    rows = _rows(_hit("c1", "c1", 1, 1_000, 9_001, 10_000), _hit("c2", "c1", 1, 1_000, 100, 1_099))
    with pytest.raises(ValidationError, match=r"drawn side cannot be told") as refused:
        _decide(rows, ("c1", "c2"), references)
    assert refused.value.diagnostic["code"] == "COMPARISON_INPUT"


def test_the_drawn_side_is_decided_once_per_table() -> None:
    # One row names the drawn record as the query, another as the subject: a table holds one search direction.
    rows = _rows(_hit("contig1", "ref", 1, 500, 1, 500), _hit("ref", "contig2", 2_001, 2_500, 1, 500))
    with pytest.raises(ValidationError, match=r"names drawn records in both"):
        _decide(rows, ("contig1", "contig2"), _REF)


def test_the_ring_reader_and_the_order_read_the_drawn_side_by_one_rule(monkeypatch: pytest.MonkeyPatch) -> None:
    # D-119: one table, read by the similarity ring's reader and by the reference order, takes its drawn side from
    # the one rule, asked once by each reader with the table's columns. With the rule's answer replaced, both
    # readers follow it; a copy of the rule in either reader would not.
    import gbdraw.analysis.conservation as conservation
    import gbdraw.analysis.record_order as record_order

    rows = _rows(_hit("a", "b", 1, 500, 1, 500))
    drawn = tuple(SeqRecord(Seq("A" * 1_000), id=name) for name in ("a", "b"))
    references = (OrderReferenceRecord("a", 10_000, True), OrderReferenceRecord("b", 10_000, True))
    source = conservation.ConservationSource(source_index=1, label="hits", color=None, dataframe=rows)
    with pytest.raises(ValidationError, match=r"on both BLAST sides"):
        conservation.resolve_conservation_reference_side(source, drawn)
    with pytest.raises(ValidationError, match=r"drawn side cannot be told"):
        _decide(rows, ("a", "b"), references)

    for side, placed in (("query", 0), ("subject", 1)):
        asked: list[tuple[list[str], list[str], set[str]]] = []

        def rule(query: pd.Series, subject: pd.Series, drawn_keys: object, side: str = side, asked: list = asked) -> str:
            asked.append((list(query.astype(str)), list(subject.astype(str)), set(drawn_keys)))
            return side

        monkeypatch.setattr(conservation, "drawn_side_of_rows", rule)
        monkeypatch.setattr(record_order, "drawn_side_of_rows", rule)
        assert conservation.resolve_conservation_reference_side(source, drawn) == side
        assert _decide(rows, ("a", "b"), references).unplaced == (1 - placed,)
        assert [(query, subject) for query, subject, _keys in asked] == [(["a"], ["b"])] * 2
        assert all({"a", "b"} <= keys for _query, _subject, keys in asked)


def test_the_place_at_an_even_split_is_the_lower_median() -> None:
    # A9 (Owner-delegated): two hits of equal weight; the place is the first (lower) midpoint, 1,250, so a
    # before b at 2,000; the upper median (3,250) would put a after b.
    rows = _rows(
        _hit("a", "ref", 1, 500, 1_001, 1_500),
        _hit("a", "ref", 501, 1_000, 3_001, 3_500),
        _hit("b", "ref", 1, 500, 1_751, 2_250),
    )
    linear = (OrderReferenceRecord("ref", 10_000, circular=False),)
    assert _decide(rows, ("a", "b"), linear).order == (0, 1)


def test_the_linear_auto_orient_rule_reads_the_shared_reverse_weight() -> None:
    import gbdraw.analysis.record_order as record_order
    import gbdraw.linear_comparison as linear_comparison

    assert linear_comparison.strand_weights is record_order.strand_weights
    assert linear_comparison.reverse_outweighs is record_order.reverse_outweighs


# Planner and CLI: two GenBank contigs against a FASTA reference.


def _contig(record_id: str, length: int) -> SeqRecord:
    bases = "".join("GATC"[(index * 7 + len(record_id)) % 4] for index in range(length))
    record = SeqRecord(Seq(bases), id=record_id, name=record_id, description=f"{record_id} test contig")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "linear"
    record.features = [
        SeqFeature(FeatureLocation(0, length, strand=1), type="source"),
        SeqFeature(FeatureLocation(100, 900, strand=1), type="CDS", qualifiers={"product": [f"{record_id} gene"]}),
    ]
    return record


def _inputs(tmp_path) -> tuple[str, str, str]:
    contigs = tmp_path / "contigs.gb"
    SeqIO.write([_contig("contig1", 20_000), _contig("contig2", 15_000)], contigs, "genbank")
    reference = tmp_path / "reference.fasta"
    reference.write_text(">ref reference chromosome\n" + "ACGT" * 15_000 + "\n", encoding="utf-8")
    hits = tmp_path / "hits.tsv"
    hits.write_text(
        "# BLASTN 2.16.0+\n"
        "contig1\tref\t99.0\t20000\t0\t0\t1\t20000\t50000\t30001\t0.0\t36000\n"
        "contig2\tref\t99.0\t15000\t0\t0\t1\t15000\t101\t15100\t0.0\t27000\n",
        encoding="utf-8",
    )
    return str(contigs), str(reference), str(hits)


def _band_order(svg: str) -> list[str]:
    band = svg[svg.index('id="record_band_arcs"'):]
    return re.findall(r'<g data-gbdraw-record-id="([^"]+)" data-gbdraw-record-key="[^"]+" id="record_band_\d+">', band)


def test_the_planner_writes_the_reference_order_into_positions_and_reverses_into_the_records(tmp_path) -> None:
    _contigs, reference, hits = _inputs(tmp_path)
    request = CircularDiagramRequest(
        records=[RecordInput(InMemoryRecordSource(_contig(name, length))) for name, length in
                 (("contig1", 20_000), ("contig2", 15_000))],
        options=CircularDiagramOptions(record_order=CircularRecordOrderOptions(
            by="reference", reference=(reference,), reference_hits=hits,
        )),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )
    plan = plan_circular_request(request)
    assert plan.layout is not None and plan.layout.multi_record_positions == ("#2@1", "#1@1")
    assert plan.request.options.record_order is None
    assert [record_is_reverse_complemented(record) for record in plan.records] == [True, False]
    # The planned request (which a Python API Session stores) names the turned record it draws.
    planned = plan.request.records[0].source
    assert isinstance(planned, InMemoryRecordSource) and record_is_reverse_complemented(planned.record)


@pytest.mark.parametrize("planner", ["single", "batch"])
def test_one_drawn_record_is_still_turned_by_the_reference_order(planner: str, tmp_path) -> None:
    # D3: one drawn record has no place to take, but its orientation follows the rule; the planned request (a
    # Session's records) names the turned record.
    from gbdraw.api.request_render import plan_circular_batch_request
    from gbdraw.api.requests import CircularBatchRequest, RenderOutputRequest

    _contigs, reference, _hits = _inputs(tmp_path)
    hits = tmp_path / "one.tsv"
    hits.write_text("contig1\tref\t99.0\t20000\t0\t0\t1\t20000\t50000\t30001\t0.0\t36000\n", encoding="utf-8")
    options = CircularDiagramOptions(record_order=CircularRecordOrderOptions(
        by="reference", reference=(reference,), reference_hits=str(hits),
    ))
    records = [RecordInput(InMemoryRecordSource(_contig("contig1", 20_000)))]
    plan = (
        plan_circular_request(CircularDiagramRequest(records=records, options=options))
        if planner == "single"
        else plan_circular_batch_request(CircularBatchRequest(
            records=records, options=options, outputs=(RenderOutputRequest(output_prefix="one"),)
        ))
    )
    assert [record_is_reverse_complemented(record) for record in plan.records] == [True]
    planned = plan.request.records[0].source
    assert isinstance(planned, InMemoryRecordSource) and record_is_reverse_complemented(planned.record)


def _across_origin_plan(tmp_path, reference_file: str) -> tuple[str, ...]:
    hits = tmp_path / "origin.tsv"
    hits.write_text(
        "x\tref\t99.0\t300\t0\t0\t1\t300\t51\t350\t0.0\t600\n"
        "x\tref\t99.0\t50\t0\t0\t301\t350\t4976\t5025\t0.0\t100\n"
        "x\tref\t99.0\t300\t0\t0\t351\t650\t9551\t9850\t0.0\t600\n"
        "y\tref\t99.0\t500\t0\t0\t1\t500\t6751\t7250\t0.0\t1000\n",
        encoding="utf-8",
    )
    request = CircularDiagramRequest(
        records=[RecordInput(InMemoryRecordSource(_contig(name, 1_000))) for name in ("x", "y")],
        options=CircularDiagramOptions(record_order=CircularRecordOrderOptions(
            by="reference", reference=(reference_file,), reference_hits=str(hits),
        )),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )
    plan = plan_circular_request(request)
    assert plan.layout is not None
    return tuple(plan.layout.multi_record_positions)


@pytest.mark.parametrize(("topology", "positions"), [("circular", ("#2@1", "#1@1")), ("linear", ("#1@1", "#2@1"))])
def test_a_genbank_reference_reads_its_topology_from_the_locus_line(topology: str, positions, tmp_path) -> None:
    # D2: a reference record is circular unless its file says linear. On a circular reference contig x, whose
    # hits run across the origin, is placed at the origin after y; on a linear one at its middle hit, before y.
    reference = SeqRecord(Seq("ACGT" * 2_500), id="ref", name="ref", description="reference")
    reference.annotations["molecule_type"] = "DNA"
    reference.annotations["topology"] = topology
    path = tmp_path / f"reference_{topology}.gb"
    SeqIO.write([reference], path, "genbank")
    assert _across_origin_plan(tmp_path, str(path)) == positions


def test_a_reference_file_with_a_repeated_record_id_is_warned_about(tmp_path, caplog) -> None:
    # A8: as for a ring's comparison genome, an ID that names two records of one reference file is drawn and
    # warned about; the order places that ID's hits on the first record with it.
    import logging

    reference = tmp_path / "repeated.fasta"
    reference.write_text(">ref first\n" + "ACGT" * 2_500 + "\n>ref second\n" + "ACGT" * 100 + "\n", encoding="utf-8")
    with caplog.at_level(logging.WARNING):
        assert _across_origin_plan(tmp_path, str(reference)) == ("#2@1", "#1@1")
    assert "repeated.fasta: record ID ref names more than one record" in caplog.text


def test_rows_outside_the_drawn_record_do_not_count(tmp_path) -> None:
    # A2: the records table draws contig1's first 5 kb; the hits table, in the drawn records' search frame, also
    # holds a row at contig1 5,001-20,000 (reverse, at the reference's end). The ring reader leaves such a row
    # out; so does the order: contig1 stays forward and goes first (at 3,500), before contig2 (at 27,500).
    from gbdraw.circular import circular_main

    contigs, reference, _hits = _inputs(tmp_path)
    hits = tmp_path / "cropped_hits.tsv"
    hits.write_text(
        "contig1\tref\t99.0\t5000\t0\t0\t1\t5000\t1001\t6000\t0.0\t9000\n"
        "contig1\tref\t99.0\t15000\t0\t0\t5001\t20000\t60000\t45001\t0.0\t27000\n"
        "contig2\tref\t99.0\t15000\t0\t0\t1\t15000\t20001\t35000\t0.0\t27000\n",
        encoding="utf-8",
    )
    table = tmp_path / "records.tsv"
    table.write_text(f"gbk\trecord_id\tregion\n{contigs}\tcontig1\t1-5000\n{contigs}\tcontig2\t\n", encoding="utf-8")
    circular_main([
        "--records_table", str(table), "--one_circle", "--record_order", "reference", "--order_reference", reference,
        "--order_reference_hits", str(hits), "-o", str(tmp_path / "cropped"), "-f", "svg",
    ])
    svg = (tmp_path / "cropped.svg").read_text(encoding="utf-8")
    assert _band_order(svg) == ["contig1", "contig2"]
    assert "(−)" not in "".join(_band_names(svg).values())


def test_the_records_the_reference_order_turns_are_logged_once(tmp_path, caplog) -> None:
    # OV-4409: one "Reverse complemented 2 record(s)." line for the two records turned, not one line per record.
    import logging

    _contigs, reference, _hits = _inputs(tmp_path)
    hits = tmp_path / "both_reverse.tsv"
    hits.write_text(
        "contig1\tref\t99.0\t20000\t0\t0\t1\t20000\t50000\t30001\t0.0\t36000\n"
        "contig2\tref\t99.0\t15000\t0\t0\t1\t15000\t15100\t101\t0.0\t27000\n",
        encoding="utf-8",
    )
    request = CircularDiagramRequest(
        records=[RecordInput(InMemoryRecordSource(_contig(name, length))) for name, length in
                 (("contig1", 20_000), ("contig2", 15_000))],
        options=CircularDiagramOptions(record_order=CircularRecordOrderOptions(
            by="reference", reference=(reference,), reference_hits=str(hits),
        )),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )
    with caplog.at_level(logging.INFO, logger="gbdraw"):
        plan = plan_circular_request(request)
    assert [record_is_reverse_complemented(record) for record in plan.records] == [True, True]
    assert [line for line in caplog.messages if line.startswith("Reverse complemented")] == [
        "Reverse complemented 2 record(s)."
    ]


def test_a_saved_reference_order_logs_its_turns_once_and_turns_nothing_at_save(
    tmp_path, caplog, monkeypatch: pytest.MonkeyPatch
) -> None:
    # OV-4409 at Save (review R3-1): the Session writes each turned record from its file with Reverse on, so the Save
    # turns no record back (the whole turned records of the planner are not turned again only to be thrown away)
    # and adds no "Reverse complemented" line to the planner's one.
    import logging

    from gbdraw import session_request_codec
    from gbdraw.circular import circular_main

    turned_back: list[str] = []
    turned_from = session_request_codec._record_turned_from

    def counted(record):
        turned = turned_from(record)
        if turned is not None:
            turned_back.append(str(record.id))
        return turned

    monkeypatch.setattr(session_request_codec, "_record_turned_from", counted)
    contigs, reference, _hits = _inputs(tmp_path)
    hits = tmp_path / "both_reverse.tsv"
    hits.write_text(
        "contig1\tref\t99.0\t20000\t0\t0\t1\t20000\t50000\t30001\t0.0\t36000\n"
        "contig2\tref\t99.0\t15000\t0\t0\t1\t15000\t15100\t101\t0.0\t27000\n",
        encoding="utf-8",
    )
    with caplog.at_level(logging.INFO, logger="gbdraw"):
        circular_main(["--gbk", contigs, "--one_circle", "--record_order", "reference", "--order_reference", reference,
                       "--order_reference_hits", str(hits), "-o", str(tmp_path / "ordered"), "-f", "svg",
                       "--session_output", str(tmp_path / "ordered.gbdraw")])
    assert (tmp_path / "ordered.gbdraw").is_file()
    assert [line for line in caplog.messages if line.startswith("Reverse complemented")] == [
        "Reverse complemented 2 record(s)."
    ]
    assert turned_back == []


def test_a_record_the_user_reversed_keeps_its_orientation(tmp_path) -> None:
    _contigs, reference, hits = _inputs(tmp_path)
    request = CircularDiagramRequest(
        records=[
            RecordInput(InMemoryRecordSource(_contig("contig1", 20_000)),
                        presentation=RecordPresentation(reverse_complement=True)),
            RecordInput(InMemoryRecordSource(_contig("contig2", 15_000))),
        ],
        options=CircularDiagramOptions(record_order=CircularRecordOrderOptions(
            by="reference", reference=(reference,), reference_hits=hits,
        )),
        layout=CircularMultiRecordOptions(record_layout="one_circle"),
    )
    plan = plan_circular_request(request)
    # The table is in the search frame (source strand), so contig1 is still the reverse hit; it stays as the user
    # turned it, and nothing turns it back.
    assert [record_is_reverse_complemented(record) for record in plan.records] == [True, False]


@pytest.mark.parametrize(
    ("fields", "message"),
    [
        ({"by": "reference"}, "order reference"),
        ({"by": "length", "reference": ("ref.fasta",)}, "reference"),
        ({"by": "file", "reference_hits": "hits.tsv"}, "reference"),
    ],
)
def test_record_order_reference_inputs_belong_to_by_reference(fields: dict, message: str) -> None:
    with pytest.raises(ValidationError, match=message):
        CircularRecordOrderOptions(**fields)


@pytest.mark.parametrize("reference", ["ref.fasta", b"ref.fasta", 5, None, ("ref.fasta", 5)])
def test_the_order_reference_is_a_sequence_of_file_paths(reference: object) -> None:
    # A3: a single path string is not split into characters, and a value that is no sequence is refused as
    # invalid input, not a bare TypeError.
    with pytest.raises(ValidationError, match="reference"):
        CircularRecordOrderOptions(by="reference", reference=reference, reference_hits="hits.tsv")  # type: ignore[arg-type]


def _ordered_with_session(tmp_path) -> None:
    from gbdraw.circular import circular_main

    contigs, reference, hits = _inputs(tmp_path)
    circular_main([
        "--gbk", contigs, "--one_circle", "--record_order", "reference", "--order_reference", reference,
        "--order_reference_hits", hits, "-o", str(tmp_path / "ordered"), "-f", "svg", "--save_session",
    ])


def test_the_cli_orders_and_orients_against_a_reference_and_its_session_stores_the_positions(tmp_path) -> None:
    from tests.utils.session_files import read_session_payload

    _ordered_with_session(tmp_path)
    svg = (tmp_path / "ordered.svg").read_text(encoding="utf-8")
    assert _band_order(svg) == ["contig2", "contig1"]
    request = read_session_payload(tmp_path / "ordered.gbdraw")["drawings"][0]["renderRequest"]
    assert request["layout"]["multiRecordPositions"] == ["#2@1", "#1@1"]
    assert "recordOrder" not in request["diagramOptions"]
    assert "orderReference" not in str(request)


def test_the_session_of_a_reference_order_replays_the_same_svg(tmp_path) -> None:
    # OV-4394: the Session stores the turned record as its file with Reverse on, so the replay keeps its frame.
    from gbdraw.circular import circular_main

    _ordered_with_session(tmp_path)
    circular_main(["--session", str(tmp_path / "ordered.gbdraw"), "-o", str(tmp_path / "replay"), "-f", "svg"])
    assert (tmp_path / "replay.svg").read_bytes() == (tmp_path / "ordered.svg").read_bytes()


def test_the_cli_refuses_order_reference_inputs_without_record_order_reference(tmp_path) -> None:
    from gbdraw.circular import circular_main

    contigs, reference, hits = _inputs(tmp_path)
    with pytest.raises(ValidationError, match="reference"):
        circular_main([
            "--gbk", contigs, "--one_circle", "--order_reference", reference, "--order_reference_hits", hits,
            "-o", str(tmp_path / "refused"), "-f", "svg",
        ])
    assert not (tmp_path / "refused.svg").exists()


def test_the_cli_refuses_a_hits_table_naming_records_not_drawn_nor_in_the_reference(tmp_path) -> None:
    from gbdraw.circular import circular_main

    contigs, reference, _hits = _inputs(tmp_path)
    hits = tmp_path / "ghost.tsv"
    hits.write_text("ghost\tref\t99.0\t500\t0\t0\t1\t500\t1\t500\t0.0\t900\n", encoding="utf-8")
    with pytest.raises(ValidationError, match="ghost"):
        circular_main([
            "--gbk", contigs, "--one_circle", "--record_order", "reference", "--order_reference", reference,
            "--order_reference_hits", str(hits), "-o", str(tmp_path / "refused"), "-f", "svg",
        ])
    assert not (tmp_path / "refused.svg").exists()


def _band_names(svg: str) -> dict[str, str]:
    """The name each record's arc on the record band shows, by record ID."""

    band = svg[svg.index('id="record_band_arcs"'):]
    return dict(re.findall(r'<g data-gbdraw-record-id="([^"]+)"[^>]*id="record_band_\d+">.*?>([^<>]+)</text>', band))


@pytest.mark.parametrize("turned_by", ["reference", "records table"])
def test_the_record_band_names_a_reversed_record_with_the_reverse_mark(turned_by: str, tmp_path) -> None:
    """A record drawn reverse-complemented on one circle shows ``(−)`` after its name on the band, whether the
    reference order turned it or a records table did (PD-OI-2242); a forward record shows its name alone."""

    from gbdraw.circular import circular_main

    if turned_by == "reference":
        _ordered_with_session(tmp_path)
        svg = (tmp_path / "ordered.svg").read_text(encoding="utf-8")
    else:
        contigs, _reference, _hits = _inputs(tmp_path)
        table = tmp_path / "records.tsv"
        table.write_text(
            f"gbk\trecord_id\treverse_complement\n{contigs}\tcontig1\t1\n{contigs}\tcontig2\t0\n", encoding="utf-8"
        )
        circular_main(["--records_table", str(table), "--one_circle", "-o", str(tmp_path / "table"), "-f", "svg"])
        svg = (tmp_path / "table.svg").read_text(encoding="utf-8")
    assert _band_names(svg) == {"contig1": "1 (−)", "contig2": "2"}


def _tick_numbers(mode: str, *, reverse: bool) -> list[tuple[float, int]]:
    """contig1's tick numbers (kbp) with their places, in drawing order: clockwise angle on one circle, x on a Linear
    row. contig1 (20 kb) is drawn first, reversed when ``reverse``; the ticks are every 2 kb."""

    import math
    import xml.etree.ElementTree as ET

    from gbdraw.api.config import apply_config_overrides
    from gbdraw.api.options import LinearDiagramOptions
    from gbdraw.api.request_render import plan_request
    from gbdraw.api.requests import LinearDiagramRequest

    config = apply_config_overrides(None, {
        "objects.scale.interval": 2000, "objects.scale.style": "ruler",
        "canvas.linear.ruler_on_axis": True, "canvas.linear.track_layout": "above",
    })
    records = [
        RecordInput(InMemoryRecordSource(_contig("contig1", 20_000)),
                    presentation=RecordPresentation(reverse_complement=reverse)),
        RecordInput(InMemoryRecordSource(_contig("contig2", 15_000))),
    ]
    request = (
        CircularDiagramRequest(records=records, options=CircularDiagramOptions(config=config),
                               layout=CircularMultiRecordOptions(record_layout="one_circle"))
        if mode == "circular"
        else LinearDiagramRequest(records=records, options=LinearDiagramOptions(config=config))
    )
    built = plan_request(request).build()
    root = ET.fromstring((built.drawing if mode == "linear" else built).tostring())

    def kbp(node: ET.Element) -> int | None:
        found = re.fullmatch(r"(\d+) kbp", "".join(node.itertext()))
        return None if found is None else int(found.group(1))

    if mode == "linear":
        row = next(node for node in root.iter()
                   if node.get("data-gbdraw-record-id") == "contig1" and node.get("data-gbdraw-role") is None)
        return sorted((float(text.get("x", "")), number) for text in row.iter()
                      if text.tag.endswith("}text") and (number := kbp(text)) is not None)
    paths = {node.get("id"): node.get("d", "") for node in root.iter() if node.tag.endswith("}path")}
    ticks = next(node for node in root.iter()
                 if node.get("data-gbdraw-slot-renderer") == "ticks" and "__record_" not in node.get("id", ""))
    numbers = []
    for label in ticks.iter():
        if not label.tag.endswith("}textPath") or (number := kbp(label)) is None:
            continue
        values = [float(value) for value in re.findall(r"[-+\d.eE]+", paths[label.get("{http://www.w3.org/1999/xlink}href", "")[1:]])]
        x, y = (values[0] + values[-2]) / 2, (values[1] + values[-1]) / 2
        numbers.append((round(math.degrees(math.atan2(x, -y)) % 360, 3), number))
    return sorted(numbers)


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_reversed_record_numbers_its_ticks_from_its_end_down(mode: str) -> None:
    """A reversed record's ticks read its own source positions, decreasing clockwise on one circle as along a Linear
    row: at each place where the forward record reads n, the reversed one reads the record's end minus n, so its
    first tick reads nearest the end (PD-OI-2242). The places agree within one base: a Linear ruler marks a base,
    which on a reversed axis lies one base along from the forward boundary it mirrors."""

    forward = _tick_numbers(mode, reverse=False)
    reversed_ = _tick_numbers(mode, reverse=True)
    assert [number for _place, number in forward] == list(range(2, 20, 2))
    one_base = (forward[1][0] - forward[0][0]) / 2000
    assert [place for place, _number in reversed_] == pytest.approx(
        [place for place, _number in forward], abs=1.01 * one_base
    )
    assert [number for _place, number in reversed_] == [20 - number for _place, number in forward]


def test_the_reverse_mark_is_spelled_once_in_the_package() -> None:
    """The mark after a reversed record's or window's name (the band, a Linear window list, ``gbdraw locate``, the
    windows of the Web's Find in other files) has one owner, ``gbdraw.layout.record_units.REVERSE_MARK``; the Web
    reads it from the module ``tools/generate_web_contracts.py`` writes."""

    from pathlib import Path

    import gbdraw
    from gbdraw.layout.record_units import REVERSE_MARK

    package = Path(gbdraw.__file__).parent
    sources = [*sorted(package.rglob("*.py")), *sorted((package / "web" / "js").rglob("*.js"))]
    spelled = [path.relative_to(package).as_posix() for path in sources
               for quote in "\"'`" for _ in range(path.read_text(encoding="utf-8").count(f"{quote}{REVERSE_MARK}{quote}"))]
    assert spelled == ["layout/record_units.py", "web/js/contracts/schema.generated.js"]
