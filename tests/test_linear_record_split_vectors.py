"""The replay reads a Session 27-30 Linear card's records as the Web's split does (OV-4710, D-281 (a)).

tests/fixtures/linear-record-split-vectors.json is the one vector of that rule: the Web test
(tests/web/linear-record-split-vectors.test.mjs) runs every case through ``splitLinearCardRecords``, and this test
runs its "load" cases through the replay's ``_linear_record_inputs``.
"""

from __future__ import annotations

import base64
import json
from pathlib import Path
from typing import Any

import pytest

from gbdraw.session_io import _linear_record_inputs

VECTOR = Path(__file__).parent / "fixtures" / "linear-record-split-vectors.json"


def _cases() -> list[dict[str, Any]]:
    return [case for case in json.loads(VECTOR.read_text(encoding="utf-8"))["cases"] if case["origin"] == "load"]


def _genbank(record_ids: list[str]) -> str:
    sequence = "".join(f"{index * 60 + 1:>9} {'acgt' * 15}\n" for index in range(6))
    return "".join(
        f"LOCUS       {record_id:<24} 360 bp    DNA     linear   UNA 01-JAN-2000\n"
        f"DEFINITION  {record_id}.\nACCESSION   {record_id}\nVERSION     {record_id}\n"
        "FEATURES             Location/Qualifiers\n     source          1..360\n"
        f"ORIGIN\n{sequence}//\n"
        for record_id in record_ids
    )


def _gff(record_ids: list[str]) -> str:
    return "##gff-version 3\n" + "".join(
        f"{record_id}\t.\tgene\t10\t100\t.\t+\t.\tID={record_id}_g\n" for record_id in record_ids
    )


def _fasta(record_ids: list[str]) -> str:
    return "".join(f">{record_id}\n{'ACGT' * 90}\n" for record_id in record_ids)


def _entry(name: str, text: str) -> dict[str, object]:
    data = text.encode()
    return {"name": name, "type": "text/plain", "size": len(data), "lastModified": 0,
            "data": base64.b64encode(data).decode("ascii")}


def _session_cards(case: dict[str, Any]) -> list[dict[str, Any]]:
    """The case's cards with each named file embedded: its records as fileRecords lists them (a FASTA beside a GFF3
    file holds the GFF3 file's records)."""

    cards = []
    for card in case["cards"]:
        primary = card["gff"] if case["inputType"] == "gff" else card["gb"]
        record_ids = case["fileRecords"].get(primary, [])
        writers = {"gb": _genbank, "gff": _gff, "fasta": _fasta}
        cards.append({
            **card,
            **{role: _entry(card[role], writers[role](record_ids)) for role in writers if card.get(role)},
        })
    return cards


@pytest.mark.parametrize("case", _cases(), ids=lambda case: case["id"])
def test_replay_reads_each_card_as_the_shared_vector_says(case: dict[str, Any], tmp_path: Path) -> None:
    cards = _session_cards(case)
    session = {"files": {"linearSeqs": cards}}
    record_inputs = _linear_record_inputs(session, cards, gff=case["inputType"] == "gff", temp_dir=tmp_path)

    def record_number(card: dict[str, Any], record_id: str) -> int:
        if record_id.startswith("#"):
            return int(record_id[1:])
        primary = card["gff"] if case["inputType"] == "gff" else card["gb"]
        return case["fileRecords"][primary].index(record_id) + 1 if record_id else 1

    actual = [
        {
            "card": record.card_index,
            "record": record_number(case["cards"][record.card_index], record.record_id),
            "row": record.row,
            "reverse": record.reverse,
            "regionStart": record.region_start,
            "regionEnd": record.region_end,
            "windows": record.windows,
            "losatGencode": record.card.get("losat_gencode"),
            "fileDefinition": record.card.get("definition"),
            "fileSubtitle": record.card.get("record_subtitle"),
        }
        for record in record_inputs
    ]
    assert actual == case["expect"]
