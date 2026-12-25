"""Automatic orientation of Linear records from nucleotide hits (``--auto_orient``).

The planner reverse-complements a record when its reverse-strand hits against
the row above, as that row is drawn, weigh more than half of its hits
(``alignment_length``). An explicit reverse wins, protein comparisons are not
read, and the figure equals the one an explicit reverse of the same record
draws.
"""
from __future__ import annotations

import csv
import logging
import os
import subprocess
import sys
from dataclasses import fields
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO

from gbdraw import LinearComparisonOptions
from gbdraw import linear as linear_cli
from gbdraw.api import (
    GenBankInputSource,
    InMemoryRecordSource,
    LinearDiagramOptions,
    LinearDiagramRequest,
    RecordInput,
    plan_linear_request,
)
from gbdraw.api.record_planning import record_is_reverse_complemented
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.linear_comparison import LinearComparison, auto_orient_reversed_records

_EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
_QUERY = _EXAMPLES / "MjeNMV.gb"
_SUBJECT = _EXAMPLES / "MelaMJNV.gb"
_TABLE = _EXAMPLES / "MjeNMV.MelaMJNV.tblastx.out"


def _rows(*rows: tuple[int, int, int, int, int], bound: bool = False) -> pd.DataFrame:
    """Rows ``(qstart, qend, sstart, send, alignment_length)``."""

    frame = pd.DataFrame(
        [("Q", "S", 99.0, length, 0, 0, qs, qe, ss, se, 1e-20, 50.0) for qs, qe, ss, se, length in rows],
        columns=list(COMPARISON_COLUMNS),
    )
    if bound:
        for role in ("query", "subject"):
            frame[f"{role}_feature_index"] = "0"
            frame[f"{role}_feature_svg_id"] = f"{role}-feature"
    return frame


@pytest.mark.linear
def test_reverse_hits_over_half_the_aligned_length_reverse_the_record() -> None:
    reverse = _rows((1, 60, 60, 1, 60), (100, 140, 100, 140, 40))
    forward = _rows((1, 40, 40, 1, 40), (100, 160, 100, 160, 60))
    assert auto_orient_reversed_records([LinearComparison(0, 1, reverse)], (0, 1), (False, False)) == {1}
    assert auto_orient_reversed_records([LinearComparison(0, 1, forward)], (0, 1), (False, False)) == set()
    # Exactly half, or no hits, keeps the record as it is.
    tie = _rows((1, 50, 50, 1, 50), (100, 149, 100, 149, 50))
    assert auto_orient_reversed_records([LinearComparison(0, 1, tie)], (0, 1), (False, False)) == set()
    assert auto_orient_reversed_records([], (0, 1), (False, False)) == set()


@pytest.mark.linear
def test_each_record_is_oriented_against_the_row_above_as_drawn() -> None:
    # 0-1 is reverse, so record 1 is reversed; 1-2 is forward in the search
    # frame, which is reverse against record 1 as drawn: record 2 follows it.
    comparisons = [
        LinearComparison(0, 1, _rows((1, 60, 60, 1, 60))),
        LinearComparison(2, 1, _rows((1, 60, 1, 60, 60))),
    ]
    assert auto_orient_reversed_records(comparisons, (0, 1, 2), (False, False, False)) == {1, 2}
    # An explicitly reversed record keeps its orientation and orients the next one.
    assert auto_orient_reversed_records(comparisons, (0, 1, 2), (False, True, False)) == {2}
    # Records of the first row are never reversed; rows bound to features
    # (protein results) are not read.
    assert auto_orient_reversed_records(
        [LinearComparison(1, 0, _rows((1, 60, 60, 1, 60)))], (1, 0), (False, False)
    ) == {0}
    assert auto_orient_reversed_records(
        [LinearComparison(0, 1, _rows((1, 60, 60, 1, 60), bound=True))], (0, 1), (False, False)
    ) == set()


def _reversed_subject_inputs(directory: Path) -> tuple[Path, Path]:
    """MelaMJNV reverse-complemented with its features, and the table in its frame."""

    record = SeqIO.read(_SUBJECT, "genbank")
    reversed_record = record.reverse_complement(
        id=True, name=True, description=True, annotations=True, dbxrefs=True
    )
    genbank = directory / "MelaMJNV_rc.gb"
    SeqIO.write(reversed_record, genbank, "genbank")
    length = len(record)
    table = directory / "MjeNMV.MelaMJNV_rc.tsv"
    with _TABLE.open(encoding="utf-8") as source, table.open("w", encoding="utf-8", newline="") as target:
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        for row in csv.reader(source, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            row[8], row[9] = str(length + 1 - int(row[8])), str(length + 1 - int(row[9]))
            writer.writerow(row)
    return genbank, table


def _render(directory: Path, prefix: str, subject: Path, table: Path, *extra: str) -> str:
    linear_cli.linear_main([
        "--gbk", str(_QUERY), str(subject), "-b", str(table), "-f", "svg",
        "-o", str(directory / prefix), *extra,
    ])
    return (directory / f"{prefix}.svg").read_text(encoding="utf-8")


@pytest.mark.linear
def test_auto_orient_draws_the_figure_of_an_explicit_reverse(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    subject, table = _reversed_subject_inputs(tmp_path)
    with caplog.at_level(logging.INFO):
        auto = _render(tmp_path, "auto", subject, table, "--auto_orient")
    assert "auto_orient reverse-complemented record #2" in caplog.text
    explicit = _render(
        tmp_path, "explicit", subject, table, "--reverse_complement", "0", "--reverse_complement", "1"
    )
    unoriented = _render(tmp_path, "unoriented", subject, table)
    assert auto == explicit
    assert auto != unoriented


@pytest.mark.linear
def test_an_explicit_reverse_wins_over_auto_orient(tmp_path: Path) -> None:
    flags = ("--reverse_complement", "0", "--reverse_complement", "1")
    explicit = _render(tmp_path, "explicit", _SUBJECT, _TABLE, *flags)
    both = _render(tmp_path, "both", _SUBJECT, _TABLE, *flags, "--auto_orient")
    assert both == explicit
    # Mostly forward hits keep the record as it is.
    assert _render(tmp_path, "auto", _SUBJECT, _TABLE, "--auto_orient") == _render(
        tmp_path, "plain", _SUBJECT, _TABLE
    )


def _plan_subject_reversed(table: pd.DataFrame, *, protein: bool) -> bool:
    comparisons = (
        {"protein_comparisons": (table,)}
        if protein
        else {"linear_comparisons": (LinearComparison(0, 1, table),)}
    )
    request = LinearDiagramRequest(
        records=(RecordInput(GenBankInputSource(_QUERY)), RecordInput(GenBankInputSource(_SUBJECT))),
        options=LinearDiagramOptions(auto_orient=True, **comparisons),
    )
    return record_is_reverse_complemented(plan_linear_request(request).records[1])


@pytest.mark.linear
def test_protein_comparisons_leave_the_orientation_unchanged() -> None:
    reverse = _rows((1, 600, 6000, 5401, 600))
    assert _plan_subject_reversed(reverse, protein=False) is True
    assert _plan_subject_reversed(reverse, protein=True) is False


@pytest.mark.linear
def test_an_unplanned_request_with_auto_orient_is_not_encoded() -> None:
    from gbdraw.session_request_codec import CanonicalRequestEncodingError, encode_canonical_request

    request = LinearDiagramRequest(
        records=(RecordInput(GenBankInputSource(_QUERY)), RecordInput(GenBankInputSource(_SUBJECT))),
        options=LinearDiagramOptions(auto_orient=True),
    )
    with pytest.raises(CanonicalRequestEncodingError, match="auto_orient record orientation"):
        encode_canonical_request(request)


@pytest.mark.linear
def test_a_session_stores_the_decided_reverse_flags_and_replays_the_figure(tmp_path: Path) -> None:
    from gbdraw.session_io import load_session

    subject, table = _reversed_subject_inputs(tmp_path)
    session = tmp_path / "saved.gbdraw"
    auto = _render(tmp_path, "auto", subject, table, "--auto_orient", "--session_output", str(session))
    stored = load_session(session)["drawings"][0]["renderRequest"]
    # The planner resolved the option into the record's own Reverse complement flag.
    assert [record["presentation"]["reverseComplement"] for record in stored["records"]] == [False, True]
    assert "autoOrient" not in stored["diagramOptions"]
    completed = subprocess.run(
        [sys.executable, "-c", "from gbdraw.cli import main; main()", "linear",
         "--session", str(session), "-f", "svg", "-o", str(tmp_path / "replay")],
        capture_output=True, text=True, check=False,
        env={**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parents[1])},
    )
    assert completed.returncode == 0, completed.stderr
    assert (tmp_path / "replay.svg").read_text(encoding="utf-8") == auto


@pytest.mark.linear
def test_a_session_stores_the_results_of_auto_orient_and_anchor_feature_and_replays_the_figure(tmp_path: Path) -> None:
    import re

    from gbdraw.session_io import load_session

    subject, table = _reversed_subject_inputs(tmp_path)
    session = tmp_path / "both.gbdraw"
    anchor = ("--anchor_feature", "product=innexin")
    drawn = _render(tmp_path, "both", subject, table, "--auto_orient", *anchor, "--session_output", str(session))
    stored = load_session(session)["drawings"][0]["renderRequest"]
    # Neither option is stored; their results are: the Reverse complement flags and the record translations.
    assert "autoOrient" not in stored["diagramOptions"] and "anchorFeature" not in stored["diagramOptions"]
    assert [record["presentation"]["reverseComplement"] for record in stored["records"]] == [False, True]
    assert drawn == _render(
        tmp_path, "explicit", subject, table, "--reverse_complement", "0", "--reverse_complement", "1", *anchor
    )
    shifts = [float(value) for value in re.findall(r'data-record-translation-x="([-0-9.e]+)"', drawn)]
    assert [entry["x"] for entry in stored["layout"]["recordTranslations"]] == shifts
    assert shifts[0] == 0.0 and shifts[1] != 0.0
    completed = subprocess.run(
        [sys.executable, "-c", "from gbdraw.cli import main; main()", "linear",
         "--session", str(session), "-f", "svg", "-o", str(tmp_path / "replay")],
        capture_output=True, text=True, check=False,
        env={**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parents[1])},
    )
    assert completed.returncode == 0, completed.stderr
    assert (tmp_path / "replay.svg").read_text(encoding="utf-8") == drawn


@pytest.mark.linear
def test_the_plan_request_keeps_the_flags_and_not_the_option() -> None:
    request = LinearDiagramRequest(
        records=(RecordInput(GenBankInputSource(_QUERY)), RecordInput(GenBankInputSource(_SUBJECT))),
        options=LinearDiagramOptions(
            auto_orient=True,
            linear_comparisons=(LinearComparison(0, 1, _rows((1, 600, 6000, 5401, 600))),),
        ),
    )
    plan = plan_linear_request(request)
    assert plan.request.options.auto_orient is False
    assert record_is_reverse_complemented(plan.records[1])


@pytest.mark.linear
def test_the_plan_request_of_in_memory_records_carries_the_reversal() -> None:
    # Exact-one in-memory records normally keep the request as given; after a
    # reversal the plan's request must name the reversed record it draws.
    records = (SeqIO.read(_QUERY, "genbank"), SeqIO.read(_SUBJECT, "genbank"))
    request = LinearDiagramRequest(
        records=tuple(RecordInput(InMemoryRecordSource(record)) for record in records),
        options=LinearDiagramOptions(
            auto_orient=True,
            linear_comparisons=(LinearComparison(0, 1, _rows((1, 600, 6000, 5401, 600))),),
        ),
    )
    plan = plan_linear_request(request)
    assert record_is_reverse_complemented(plan.records[1])
    planned = plan.request.records[1].source
    assert isinstance(planned, InMemoryRecordSource)
    assert record_is_reverse_complemented(planned.record)


def test_auto_orient_logs_the_records_it_turns_once(caplog: pytest.LogCaptureFixture) -> None:
    # OV-4409: two records turned give one "Reverse complemented 2 record(s)." line, not one line per record.
    query, subject, second = (SeqIO.read(path, "genbank") for path in (_QUERY, _SUBJECT, _SUBJECT))
    second.id = "S2"
    request = LinearDiagramRequest(
        records=tuple(RecordInput(InMemoryRecordSource(record)) for record in (query, subject, second)),
        options=LinearDiagramOptions(
            auto_orient=True,
            linear_comparisons=(
                LinearComparison(0, 1, _rows((1, 600, 6000, 5401, 600))),
                LinearComparison(1, 2, _rows((1, 600, 1, 600, 600))),
            ),
        ),
    )
    with caplog.at_level(logging.INFO, logger="gbdraw"):
        plan = plan_linear_request(request)
    assert [record_is_reverse_complemented(record) for record in plan.records] == [False, True, True]
    assert [line for line in caplog.messages if line.startswith("Reverse complemented")] == [
        "Reverse complemented 2 record(s)."
    ]


@pytest.mark.linear
def test_auto_orient_reads_a_comparisons_table_on_a_multi_record_row(tmp_path: Path) -> None:
    # Row 1: MjeNMV; row 2: the reversed MelaMJNV and PeseMJNV, which has no hits.
    subject, table = _reversed_subject_inputs(tmp_path)
    manifest = tmp_path / "comparisons.tsv"
    manifest.write_text(f"blast\tquery\tsubject\n{table}\t#1\t#2\n", encoding="utf-8")

    def render(prefix: str, *extra: str) -> str:
        linear_cli.linear_main([
            "--gbk", str(_QUERY), str(subject), str(_EXAMPLES / "PeseMJNV.gb"),
            "--comparisons_table", str(manifest),
            "--multi_record_position", "#1@1", "--multi_record_position", "#2@2",
            "--multi_record_position", "#3@2", "-f", "svg", "-o", str(tmp_path / prefix), *extra,
        ])
        return (tmp_path / f"{prefix}.svg").read_text(encoding="utf-8")

    explicit = render(
        "explicit", "--reverse_complement", "0", "--reverse_complement", "1", "--reverse_complement", "0"
    )
    auto = render("auto", "--auto_orient")
    assert auto == explicit
    assert auto != render("plain")


def test_auto_orient_is_the_last_positional_comparison_field() -> None:
    # LinearComparisonOptions is public; released positional fields keep their places.
    assert [item.name for item in fields(LinearComparisonOptions)][-3:] == [
        "similarity_alignment", "identity_scale", "auto_orient",
    ]

