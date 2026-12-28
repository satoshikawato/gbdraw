"""A Session the Python API writes for ribbons between the records of one circle.

Two GenBank files of one 8,000 bp record each (``a`` and ``b``) are drawn on one circle with the ribbons of the first
case of tests/fixtures/circular-ribbon-request-vectors.json: its tables, thresholds, color and record indexes. The Web
tests load it, Generate and Save it (tests/web/mode-scoped-session.test.mjs).
"""

from __future__ import annotations

import json
import tempfile
from pathlib import Path
from typing import Any

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from tests.utils.session_files import read_session_payload

_VECTORS = Path(__file__).resolve().parents[1] / "fixtures" / "circular-ribbon-request-vectors.json"
_RECORD_LENGTH = 8_000


def _genbank(directory: Path, name: str) -> Path:
    record = SeqRecord(Seq("ACGTTGCA" * (_RECORD_LENGTH // 8)), id=name, name=name, description=name)
    record.annotations.update(molecule_type="DNA", topology="circular")
    path = directory / f"{name}.gb"
    SeqIO.write(record, path, "genbank")
    return path


def circular_ribbon_session() -> dict[str, Any]:
    """The Session's JSON payload: one Circular drawing of records ``a`` and ``b`` on one circle, with ribbons."""

    import pandas as pd

    from gbdraw.api import CircularDiagramOptions, CircularRibbonOptions, ComparisonThresholds, LinearComparison
    from gbdraw.api.options import CircularMultiRecordOptions
    from gbdraw.api.requests import CircularDiagramRequest, GenBankInputSource, RecordInput
    from gbdraw.io.comparisons import COMPARISON_COLUMNS
    from gbdraw.session import save_session_document

    vectors = json.loads(_VECTORS.read_text(encoding="utf-8"))
    case = vectors["cases"][0]["ribbons"]
    with tempfile.TemporaryDirectory() as folder:
        directory = Path(folder)
        records = tuple(RecordInput(GenBankInputSource(_genbank(directory, name))) for name in ("a", "b"))
        comparisons = []
        for item in case["comparisons"]:
            text = vectors["tables"][item["resourceId"]]
            rows = [line.split("\t") for line in text.splitlines()]
            table = pd.DataFrame(rows, columns=list(COMPARISON_COLUMNS))
            comparisons.append(LinearComparison(
                item["queryRecordIndex"], item["subjectRecordIndex"], table.astype(
                    {name: float for name in COMPARISON_COLUMNS[2:]}
                ),
                search_frame_text=text, source_name=item["sourceName"],
            ))
        thresholds = case["thresholds"]
        ribbons = CircularRibbonOptions(
            comparisons=tuple(comparisons),
            thresholds=ComparisonThresholds(
                evalue=thresholds["evalue"], bitscore=thresholds["bitscore"], identity=thresholds["identity"],
                alignment_length=thresholds["alignmentLength"],
            ),
            color=case["color"], color_genome=case["colorGenome"], colored_records=tuple(case["coloredRecords"]),
            opacity=case["opacity"], min_length=case["minLength"], max_count=case["maxCount"],
        )
        session = directory / "ribbons.gbdraw"
        save_session_document(session, CircularDiagramRequest(
            records=records, options=CircularDiagramOptions(ribbons=ribbons),
            layout=CircularMultiRecordOptions(record_layout="one_circle"),
        ))
        return read_session_payload(session)
