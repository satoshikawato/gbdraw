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

from gbdraw.analysis.record_order import OrderReferenceRecord, decide_reference_order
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
        rows, drawn_ids=drawn, references=references, keep_orientation=keep,
        thresholds=kwargs.pop("thresholds", _ALL_ROWS), table_name="hits.tsv",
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
        _hit("c", "chr2", 1, 300, 1, 300),
        _hit("c", "chr1", 301, 600, 8_001, 8_300),
    )
    # a: chr2 (900 > 400); b: chr1 at 5,250; c: a tie, so chr1 at 8,150.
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
    rows = _rows(_hit("a", "b", 1, 500, 1, 500))
    with pytest.raises(ValidationError, match=r"compares a with b"):
        _decide(rows, ("a", "b"), _REF)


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


@pytest.mark.xfail(
    strict=True,
    reason=(
        "OV-4394: a Circular grid or one-circle Session writes a reversed record as its drawn GenBank, not as its "
        "file with Reverse on, so the replay numbers its ticks and names its features in the reversed frame"
    ),
)
def test_the_session_of_a_reference_order_replays_the_same_svg(tmp_path) -> None:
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
