"""The planner turns the BLAST tables of ``CircularRibbonOptions`` into one comparison per record pair: which records
a table names, what is left out and logged, the colored genome, and a plan that planning again leaves as it is."""

from __future__ import annotations

import logging
from collections.abc import Sequence
from dataclasses import fields, replace
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.api import request_render
from gbdraw.api.options import (
    CircularDiagramOptions,
    CircularMultiRecordOptions,
    CircularRecordOrderOptions,
    CircularRibbonOptions,
)
from gbdraw.api.input_summary import input_warnings, log_input_warnings
from gbdraw.api.request_render import (
    build_request_plan_diagram,
    plan_circular_batch_request,
    plan_circular_request,
    resolve_request_records,
)
from gbdraw.api.requests import (
    CircularBatchOutputPolicy,
    CircularBatchRequest,
    CircularDiagramRequest,
    GenBankInputSource,
    GffFastaInputSource,
    InMemoryRecordSource,
    RecordCardinality,
    RecordInput,
    RecordSelector,
)
from gbdraw.exceptions import ValidationError
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.linear_comparison import LinearComparison

_ONE_CIRCLE = CircularMultiRecordOptions(record_layout="one_circle")
_Hit = tuple[str, str, int, int, int, int]


def _record(record_id: str, length: int = 9_000) -> SeqRecord:
    record = SeqRecord(Seq("GATC" * (length // 4)), id=record_id, name=record_id.partition(".")[0])
    record.annotations.update(molecule_type="DNA", topology="linear")
    return record


def _genbank(path: Path, *records: SeqRecord, selector: str | None = None) -> RecordInput:
    SeqIO.write(records, path, "genbank")
    if selector is None:
        return RecordInput(GenBankInputSource(str(path)), cardinality=RecordCardinality.ALL)
    return RecordInput(GenBankInputSource(str(path)), selector=RecordSelector(raw=selector, record_id=selector, record_index=None))


def _table(path: Path, *hits: _Hit, identity: float = 99.0) -> str:
    path.write_text("".join(
        f"{query}\t{subject}\t{identity}\t{abs(qend - qstart) + 1}\t0\t0\t{qstart}\t{qend}\t{sstart}\t{send}\t1e-50\t900\n"
        for query, subject, qstart, qend, sstart, send in hits
    ), encoding="utf-8")
    return str(path)


def _request(
    records: Sequence[RecordInput],
    *tables: str,
    layout: CircularMultiRecordOptions | None = _ONE_CIRCLE,
    options: CircularDiagramOptions | None = None,
    **ribbons: object,
) -> CircularDiagramRequest:
    return CircularDiagramRequest(
        records=records,
        options=replace(
            options or CircularDiagramOptions(),
            ribbons=CircularRibbonOptions(blast_files=tables, **ribbons),  # type: ignore[arg-type]
        ),
        layout=layout or CircularMultiRecordOptions(),
    )


def _planned(request: CircularDiagramRequest) -> CircularRibbonOptions:
    ribbons = plan_circular_request(request).request.options.ribbons
    assert ribbons is not None and ribbons.blast_files == ()
    return ribbons


def _spans(ribbons: CircularRibbonOptions) -> list[tuple[int, ...]]:
    return [
        (one.query_record_index, one.subject_record_index, *(int(value) for value in row))
        for one in ribbons.comparisons
        for row in one.matches[["qstart", "qend", "sstart", "send"]].itertuples(index=False)
    ]


def _ribbon_lines(caplog: pytest.LogCaptureFixture) -> list[tuple[str, str]]:
    return [(item.levelname, item.getMessage()) for item in caplog.records if "ibbon" in item.getMessage()]


def _assert_same_ribbons(after: CircularRibbonOptions, before: CircularRibbonOptions) -> None:
    for item in fields(CircularRibbonOptions):
        if item.name != "comparisons":
            assert getattr(after, item.name) == getattr(before, item.name)
    for one, other in zip(after.comparisons, before.comparisons, strict=True):
        assert (one.query_record_index, one.subject_record_index, one.source_name) == (
            other.query_record_index, other.subject_record_index, other.source_name
        )
        pd.testing.assert_frame_equal(one.matches, other.matches)


def test_a_table_becomes_one_comparison_per_record_pair_named_by_its_file(tmp_path: Path) -> None:
    records = _genbank(tmp_path / "genome.gb", _record("a.1"), _record("b.1"))
    # An ID with its version, without it, and with another one.
    table = _table(
        tmp_path / "hits.tsv",
        ("a.1", "b.1", 1, 2_000, 1, 2_000), ("a", "b.7", 3_001, 5_000, 5_000, 3_001), ("a.1", "a.1", 1, 1_500, 7_001, 8_500),
    )
    ribbons = _planned(_request([records], table))
    assert _spans(ribbons) == [
        (0, 1, 1, 2_000, 1, 2_000), (0, 1, 3_001, 5_000, 5_000, 3_001), (0, 0, 1, 1_500, 7_001, 8_500),
    ]
    assert [one.source_name for one in ribbons.comparisons] == ["hits.tsv"] * 2


def test_a_table_is_named_by_the_name_its_copy_was_given_as(tmp_path: Path) -> None:
    records = _genbank(tmp_path / "genome.gb", _record("a.1"), _record("b.1"))
    table = _table(tmp_path / "copy-0.tsv", ("a.1", "x.1", 1, 2_000, 1, 2_000))
    request = replace(_request([records], table), file_names={table: "yeast.tsv"})
    with pytest.raises(ValidationError, match=r"yeast\.tsv .*: x\.1\.") as refused:
        plan_circular_request(request)
    assert refused.value.diagnostic == {"code": "COMPARISON_INPUT", "field": "comparison"}


def test_two_drawn_records_with_the_id_a_table_names_are_refused(tmp_path: Path) -> None:
    records = [_genbank(tmp_path / f"{name}.gb", _record("a.1"), _record(f"{name}.1")) for name in ("b", "c")]
    table = _table(tmp_path / "hits.tsv", ("a.1", "b.1", 1, 2_000, 1, 2_000))
    with pytest.raises(ValidationError, match=r"hits\.tsv names the record a\.1") as refused:
        plan_circular_request(_request(records, table))
    assert refused.value.diagnostic == {"code": "COMPARISON_INPUT", "reason": "UNIQUE_IDS", "field": "records"}


def test_the_rows_left_out_are_counted_in_one_line(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    records = [
        _genbank(tmp_path / "one.gb", _record("a.1"), _record("gone.1"), selector="a.1"),
        _genbank(tmp_path / "two.gb", _record("b.1"), _record("small.1", 800)),
    ]
    table = _table(
        tmp_path / "hits.tsv",
        ("a.1", "b.1", 1, 2_000, 1, 2_000),
        ("b.1", "a.1", 2, 1_999, 2, 1_999),
        ("a.1", "gone.1", 1, 2_000, 1, 2_000),
        ("a.1", "small.1", 1, 700, 1, 700),
        ("a.1", "a.1", 1, 9_000, 1, 9_000),
        ("a.1", "b.1", 1, 500, 4_001, 4_500),
    )
    caplog.set_level(logging.INFO)
    kept = _planned(_request(records, table))
    assert _spans(kept) == [(0, 1, 1, 2_000, 1, 2_000)]
    assert _ribbon_lines(caplog) == [(
        "INFO",
        "Ribbons from hits.tsv: 1 of 6 rows kept; left out: 1 of records that are not drawn, 1 exact self hit, "
        "1 of records too short for the circle, 1 under 1,000 bp, 1 listed twice.",
    )]


def test_a_short_record_leaves_out_its_rows_only_on_one_circle(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    records = [_genbank(tmp_path / "genome.gb", _record("a.1"), _record("small.1", 800))]
    table = _table(tmp_path / "hits.tsv", ("a.1", "small.1", 1, 700, 1, 700))
    assert _spans(_planned(_request(records, table, min_length=0))) == []
    # Drawn another way the rows are kept with the request, whatever draws them.
    caplog.set_level(logging.INFO)
    # A test before this one may have let the first plan log its line already.
    caplog.clear()
    kept = _planned(_request(records, table, min_length=0, layout=None))
    assert _spans(kept) == [(0, 1, 1, 700, 1, 700)]
    assert _ribbon_lines(caplog) == [("INFO", "Ribbons from hits.tsv: 1 of 1 rows kept.")]


def test_a_fasta_entry_the_gff3_does_not_name_is_an_input_record(tmp_path: Path) -> None:
    (tmp_path / "g.gff3").write_text(
        "##gff-version 3\na\tx\tCDS\t101\t400\t.\t+\t0\tID=c1\nb\tx\tCDS\t101\t400\t.\t+\t0\tID=c2\n", encoding="utf-8"
    )
    (tmp_path / "g.fasta").write_text("".join(f">{name}\n{'GATC' * 1_000}\n" for name in "abc"), encoding="utf-8")
    source = GffFastaInputSource(str(tmp_path / "g.gff3"), str(tmp_path / "g.fasta"))
    records = [RecordInput(source, cardinality=RecordCardinality.ALL)]
    table = _table(tmp_path / "hits.tsv", ("a", "b", 1, 2_000, 1, 2_000), ("a", "c", 1, 2_000, 1, 2_000))
    assert _spans(_planned(_request(records, table))) == [(0, 1, 1, 2_000, 1, 2_000)]


@pytest.mark.parametrize(("color_genome", "colored"), [(1, (0, 1)), (2, (2,))])
def test_the_colored_records_are_those_of_the_chosen_genome(
    tmp_path: Path, color_genome: int, colored: tuple[int, ...]
) -> None:
    records = [
        _genbank(tmp_path / "one.gb", _record("a.1"), _record("b.1")), _genbank(tmp_path / "two.gb", _record("c.1")),
    ]
    assert _planned(_request(records, color_genome=color_genome)).colored_records == colored
    assert _planned(_request(records[:1])).colored_records == ()


def test_a_colored_genome_or_record_the_figure_does_not_have_is_refused(tmp_path: Path) -> None:
    records = [_genbank(tmp_path / f"{name}.gb", _record(f"{name}.1")) for name in "ab"]
    for ribbons, message in (
        ({"color_genome": 3}, r"color_genome is 3, .* 2 genomes"), ({"colored_records": (0, 2)}, "colored_records"),
    ):
        with pytest.raises(ValidationError, match=message) as refused:
            plan_circular_request(_request(records, **ribbons))
        assert refused.value.diagnostic is not None and refused.value.diagnostic["code"] == "INPUT_INVALID"


def _order_request(tmp_path: Path, **options: object) -> CircularDiagramRequest:
    """Two records with ribbons of 50 % identity and an order reference whose hits have 50 % identity too, and put
    the second record first and turn the first one."""

    records = [_genbank(tmp_path / "genome.gb", _record("a.1"), _record("b.1"))]
    reference = tmp_path / "reference.fasta"
    reference.write_text(">ref\n" + "ACGT" * 10_000 + "\n", encoding="utf-8")
    order_hits = _table(
        tmp_path / "order.tsv", ("a.1", "ref", 1, 9_000, 30_000, 21_001), ("b.1", "ref", 1, 9_000, 101, 9_100), identity=50.0,
    )
    order = CircularRecordOrderOptions(by="reference", reference=(str(reference),), reference_hits=order_hits)
    table = _table(tmp_path / "hits.tsv", ("a.1", "b.1", 1, 2_000, 4_001, 6_000), identity=50.0)
    return _request(records, table, options=CircularDiagramOptions(record_order=order, **options))  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("given", "ribbons_kept", "ordered"), [({}, 1, False), ({"identity": 40.0}, 1, True), ({"identity": 60.0}, 0, False)]
)
def test_the_identity_of_ribbons_is_linears_unless_given_and_the_order_keeps_its_own(
    tmp_path: Path, given: dict[str, float], ribbons_kept: int, ordered: bool
) -> None:
    plan = plan_circular_request(_order_request(tmp_path, **given))
    assert plan.request.options.ribbons is not None and plan.layout is not None
    assert len(plan.request.options.ribbons.comparisons) == ribbons_kept
    assert plan.layout.multi_record_positions == (("#2@1", "#1@1") if ordered else ("#1@1", "#2@1"))


def test_an_order_by_reference_leaves_the_ribbon_ends_on_their_records(tmp_path: Path) -> None:
    plan = plan_circular_request(_order_request(tmp_path, identity=40.0))
    assert [record.id for record in plan.records] == ["a.1", "b.1"]
    assert plan.request.options.ribbons is not None
    assert _spans(plan.request.options.ribbons) == [(0, 1, 1, 2_000, 4_001, 6_000)]


def test_planning_a_planned_request_again_changes_nothing_and_logs_nothing(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    records = [_genbank(tmp_path / f"{name}.gb", _record(f"{name}.1")) for name in "ab"]
    table = _table(
        tmp_path / "hits.tsv",
        ("a.1", "b.1", 1, 2_000, 1, 2_000), ("b.1", "a.1", 1, 1_990, 1, 1_990), ("b.1", "a.1", 5_001, 8_000, 5_001, 8_000),
    )
    once = plan_circular_request(_request(records, table, color_genome=2)).request
    caplog.set_level(logging.INFO)
    caplog.clear()
    twice = plan_circular_request(once).request
    assert once.options.ribbons is not None and twice.options.ribbons is not None
    assert once.options.ribbons.colored_records == (1,)
    _assert_same_ribbons(twice.options.ribbons, once.options.ribbons)
    assert _ribbon_lines(caplog) == []


def test_given_comparisons_come_with_the_tables_and_a_repeated_table_adds_nothing(tmp_path: Path) -> None:
    records = [_genbank(tmp_path / "genome.gb", _record("a.1"), _record("b.1"))]
    table = _table(tmp_path / "hits.tsv", ("a.1", "b.1", 1, 2_000, 1, 2_000), ("a.1", "b.1", 1, 2_000, 5_001, 7_000))
    once = _planned(_request(records, table))
    _assert_same_ribbons(_planned(_request(records, table, table)), once)
    _assert_same_ribbons(_planned(_request(records, table, comparisons=once.comparisons)), once)


def test_the_cap_is_logged_as_a_warning_that_names_max_count(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    records = [_genbank(tmp_path / "genome.gb", _record("a.1"), _record("b.1"))]
    matches = pd.DataFrame(
        [("a", "b", 99.0, 1_500, 0, 0, 1, 1_500, 1, 1_500, 0.0, 900.0)], columns=list(COMPARISON_COLUMNS)
    )
    table = _table(
        tmp_path / "hits.tsv", ("a.1", "b.1", 3_001, 5_000, 3_001, 5_000), ("a.1", "b.1", 6_001, 7_200, 6_001, 7_200)
    )
    caplog.set_level(logging.INFO)
    kept = _planned(_request(records, table, comparisons=(LinearComparison(0, 1, matches),), max_count=1))
    assert _spans(kept) == [(0, 1, 3_001, 5_000, 3_001, 5_000)]
    assert _ribbon_lines(caplog) == [
        ("INFO", "Ribbons from hits.tsv and the given comparisons: 1 of 3 rows kept; left out: 2 over max_count."),
        ("WARNING", "Only the 1 longest of 3 ribbons is kept; raise max_count to keep more."),
    ]


def test_a_request_without_ribbons_is_the_same_object() -> None:
    request = CircularDiagramRequest(records=[RecordInput(InMemoryRecordSource(_record("a.1")))])
    assert request_render._with_ribbons(request, resolve_request_records(request)) is request


def test_a_batch_keeps_its_ribbons_and_no_figure_of_it_takes_them(tmp_path: Path) -> None:
    table = _table(tmp_path / "hits.tsv", ("a.1", "b.1", 1, 2_000, 1, 2_000))
    plan = plan_circular_batch_request(CircularBatchRequest(
        records=[_genbank(tmp_path / f"{name}.gb", _record(f"{name}.1")) for name in "ab"],
        options=CircularDiagramOptions(ribbons=CircularRibbonOptions(blast_files=(table,))),
        output_policy=CircularBatchOutputPolicy(output_prefix="out", formats=("svg",)),
    ))
    ribbons = plan.request.options.ribbons
    assert ribbons is not None and ribbons.blast_files == () and ribbons.colored_records == (0,)
    assert _spans(ribbons) == [(0, 1, 1, 2_000, 1, 2_000)]
    assert [item.request.options.ribbons for item in plan.item_plans()] == [None, None]


def _not_drawn(name: str) -> tuple[str, str]:
    return ("WARNING", f"Ribbons from {name} are not drawn: ribbons are drawn only between the records of one circle.")


@pytest.mark.parametrize("layout", [CircularMultiRecordOptions(), _ONE_CIRCLE])
def test_ribbons_a_figure_does_not_draw_warn_once_for_each_table(
    tmp_path: Path, caplog: pytest.LogCaptureFixture, layout: CircularMultiRecordOptions
) -> None:
    records = [_genbank(tmp_path / "genome.gb", _record("a.1"), _record("b.1"))]
    first = _table(tmp_path / "first.tsv", ("a.1", "b.1", 1, 2_000, 1, 2_000))
    second = _table(
        tmp_path / "second.tsv", ("b.1", "a.1", 3_001, 5_000, 3_001, 5_000), ("a.1", "b.1", 6_001, 8_000, 6_001, 8_000)
    )
    given = LinearComparison(0, 1, pd.DataFrame(
        [("a", "b", 99.0, 1_500, 0, 0, 1, 1_500, 1, 1_500, 0.0, 900.0)], columns=list(COMPARISON_COLUMNS)
    ))
    caplog.set_level(logging.WARNING)
    prepared = build_request_plan_diagram(plan_circular_request(
        _request(records, first, second, layout=layout, comparisons=(given,))
    ))
    expected = () if layout.record_layout == "one_circle" else ("the given comparisons", "first.tsv", "second.tsv")
    assert prepared.input_summary.ribbons_not_drawn == expected
    assert _ribbon_lines(caplog) == [_not_drawn(name) for name in expected]
    warnings = [item for item in input_warnings(prepared.input_summary) if item.code == "ribbons_not_drawn"]
    assert [item.message for item in warnings] == [_not_drawn(name)[1] for name in expected]
    # The Python API writes the other warnings of the summary: these were written once.
    log_input_warnings(prepared.input_summary)
    assert len(_ribbon_lines(caplog)) == len(expected)


def test_a_batch_warns_once_for_each_ribbon_table(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    table = _table(tmp_path / "hits.tsv", ("a.1", "b.1", 1, 2_000, 1, 2_000))
    caplog.set_level(logging.WARNING)
    prepared = build_request_plan_diagram(plan_circular_batch_request(CircularBatchRequest(
        records=[_genbank(tmp_path / f"{name}.gb", _record(f"{name}.1")) for name in "ab"],
        options=CircularDiagramOptions(ribbons=CircularRibbonOptions(blast_files=(table,))),
        output_policy=CircularBatchOutputPolicy(output_prefix="out", formats=("svg",)),
    )))
    assert [item.input_summary.ribbons_not_drawn for item in prepared.items] == [("hits.tsv",), ()]
    assert _ribbon_lines(caplog) == [_not_drawn("hits.tsv")]
