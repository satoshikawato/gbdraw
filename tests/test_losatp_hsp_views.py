"""LOSATP Pairwise ``match extent = hsp`` on drawn views: crops, windows, the origin and reversed records (#2166).

An HSP's bands are cut in the source by the alignment (:func:`gbdraw.analysis.protein_hsp_bands.hsp_bands`) where a
crop or window edge cuts either CDS, bands outside the shown source are dropped, and each band is placed on the
record as drawn by the record's coordinate map (``CdsProtein.source_frame``). The Web helper converts the same
tables to the same rows and writes each INFO line once per CDS over a run, as the CLI does.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.protein_colinearity import (
    build_pairwise_protein_blastp_comparisons,
    cds_protein_from_json,
    cds_protein_json,
    convert_pair_protein_hits_to_genomic_links,
    extract_cds_proteins,
    parse_losatp_outfmt6,
)
from gbdraw.core.record_metadata import RecordSourceFrame
from gbdraw.io.regions import crop_then_reverse_records, parse_region_specs
from tests.utils.comparison_tables import converted_pair_rows

_PROTEIN = "MKFGPKFGP"  # 9 residues: 30 bases with the stop codon
_LOGGER = "gbdraw.analysis.protein_colinearity"
_IN_MEMORY = {"is_circular": None, "source_kind": "memory"}


def _cds(start: int, end: int, strand: int, tag: str, protein: str = _PROTEIN) -> SeqFeature:
    return SeqFeature(
        FeatureLocation(start, end, strand=strand),
        type="CDS",
        qualifiers={"locus_tag": [tag], "translation": [protein]},
    )


def _record(record_id: str, *features: SeqFeature, length: int = 90, topology: str = "linear") -> SeqRecord:
    record = SeqRecord(Seq("A" * length), id=record_id, annotations={"molecule_type": "DNA", "topology": topology})
    record.features = list(features)
    return record


def _drawn(record: SeqRecord, region: str | None = None, *, reverse: bool = False) -> SeqRecord:
    """``record`` as the Linear drawing draws it: cropped to ``region``, then reverse complemented."""

    specs = parse_region_specs([region]) if region else []
    return crop_then_reverse_records([record], specs, [reverse], **_IN_MEMORY)[0][0][0]


def _line(query: str, subject: str, q: tuple[int, int], s: tuple[int, int], btop: str) -> str:
    return "\t".join(str(value) for value in (query, subject, 80.0, 9, 1, 0, *q, *s, 1e-20, 60.0, btop))


def _rows(records: list[SeqRecord], *hsps: tuple[str, str, tuple[int, int], tuple[int, int], str]) -> list[tuple]:
    """The rows of ``hsps`` (labels, residue ranges, BTOP) between the CDS of ``records``: spans and ordinals."""

    proteins = extract_cds_proteins(records).protein_map
    by_label = {protein.label: protein.protein_id for protein in proteins.values()}
    hits = parse_losatp_outfmt6(
        "".join(f"{_line(by_label[q], by_label[s], qr, sr, btop)}\n" for q, s, qr, sr, btop in hsps), "6 std btop"
    )
    frame = convert_pair_protein_hits_to_genomic_links(hits, proteins, proteins)
    columns = ["qstart", "qend", "sstart", "send", "hsp_ordinal", "band_ordinal"]
    return [tuple(int(value) for value in row) for row in frame[columns].to_numpy()]


def _mirrored(rows: list[tuple], length: int) -> list[tuple]:
    """``rows`` with the subject side on the reverse complement of a record of ``length`` bases."""

    return [(qs, qe, length + 1 - ss, length + 1 - se, *ordinals) for qs, qe, ss, se, *ordinals in rows]


@pytest.mark.parametrize("reverse", [False, True], ids=["forward", "reversed"])
def test_a_crop_cuts_both_sides_where_the_alignment_pairs_the_edge(reverse: bool) -> None:
    query = _record("q", _cds(0, 30, 1, "q1"))
    # The crop cuts s1's first 12 bases (residues 1..4).
    subject = _drawn(_record("s", _cds(0, 30, 1, "s1")), "s:13-90", reverse=reverse)
    # Query residues 1..6 pair with subject 1..6, query residue 7 with a gap, 8..9 with subject 7..8.
    rows = _rows([query, subject], ("q1", "s1", (1, 9), (1, 8), "6F-2"))

    # The edge (subject base 13) pairs with query base 13 by the alignment; a line over the HSP's bases (query 30
    # against subject 24) would put it at query base 16. Subject bases 13..24 are drawn bases 1..12 of the crop.
    forward = [(13, 30, 1, 12, 1, 1)]
    assert rows == (_mirrored(forward, len(subject)) if reverse else forward)


def test_a_window_that_hides_an_hsp_draws_none_of_it() -> None:
    query = _record("q", _cds(0, 30, 1, "q1"))
    subject = _drawn(_record("s", _cds(0, 30, 1, "s1")), "s:16-90")

    rows = _rows(
        [query, subject],
        ("q1", "s1", (2, 4), (2, 4), "3"),  # subject bases 4..12: outside the window
        ("q1", "s1", (7, 8), (7, 8), "2"),  # subject bases 19..24: drawn bases 4..9
    )

    assert rows == [(19, 24, 4, 9, 2, 1)]


@pytest.mark.parametrize("reverse", [False, True], ids=["forward", "reversed"])
def test_a_window_across_the_origin_draws_one_band_per_part_of_an_origin_cds(reverse: bool) -> None:
    query = _record("q", _cds(0, 30, 1, "q1"))
    # o1 is written past the origin of a 100 bp circular record (86..115); the window shows 81..100 and 1..20.
    source = _record("s", _cds(85, 115, 1, "o1"), length=100, topology="circular")
    subject = _drawn(source, "s:81-20:origin", reverse=reverse)

    rows = _rows([query, subject], ("q1", "o1", (1, 9), (1, 9), "9"))

    # Source 86..100 and 1..15 lie on drawn bases 6..20 and 21..35 of the 40 bp window.
    forward = [(1, 15, 6, 20, 1, 1), (16, 30, 21, 35, 1, 2)]
    assert len(subject) == 40
    assert rows == (_mirrored(forward, 40) if reverse else forward)


def test_a_reverse_complemented_record_draws_the_same_bands_mirrored() -> None:
    query = _record("q", _cds(0, 30, 1, "q1"))
    source = _record("s", _cds(0, 30, 1, "s1"), _cds(30, 60, -1, "s2"))
    hsps = (("q1", "s1", (2, 4), (3, 5), "3"), ("q1", "s2", (1, 9), (1, 9), "9"))

    forward = _rows([query, _drawn(source)], *hsps)

    assert forward == [(4, 12, 7, 15, 1, 1), (1, 30, 60, 31, 1, 1)]
    assert _rows([query, _drawn(source, reverse=True)], *hsps) == _mirrored(forward, 90)


def test_the_web_transport_keeps_the_source_frame() -> None:
    (protein,) = extract_cds_proteins([_drawn(_record("s", _cds(0, 30, 1, "s1")), "s:13-90", reverse=True)]).protein_map.values()
    data = json.loads(json.dumps(cds_protein_json(protein)))

    assert protein.source_frame == RecordSourceFrame(90, -1, 90)
    assert cds_protein_from_json(data, sequence=protein.sequence) == protein
    # A protein written without one reads its record as its own source.
    del data["source_frame"]
    assert cds_protein_from_json(data, sequence=protein.sequence).source_frame is None


# The Web path: python-helpers.js extracts each record alone in its search frame (the page sends reverse flag 0 and
# the record's view transform) and converts the raw LOSATP tables from the protein maps it sends through the page.


def _web_helpers() -> dict[str, object]:
    helpers_js = (Path(__file__).parents[1] / "gbdraw/web/js/app/python-helpers.js").read_text(encoding="utf-8")
    namespace: dict[str, object] = {}
    exec(helpers_js.split("`", 1)[1].rsplit("`", 1)[0], namespace)
    return namespace


_View = tuple[SeqRecord, str | None, bool]  # a source record, its region, reverse complemented


def _hsp_table(by_label: dict[str, str], hsps: tuple[tuple[str, str, tuple[int, int], tuple[int, int], str], ...]) -> str:
    return "".join(
        f"{_line(by_label[q], by_label[s], qr, sr, btop)}\n" for q, s, qr, sr, btop in hsps if q in by_label and s in by_label
    )


def _web_rows(tmp_path: Path, stage, views: list[_View], hsps_by_pair) -> list[list[tuple[int, ...]]]:
    """The rows the Web helper stores for each consecutive pair of ``views`` (search frame)."""

    helpers = _web_helpers()
    by_label: dict[str, str] = {}
    records = []
    for index, (record, region, reverse) in enumerate(views):
        path = tmp_path / f"{record.id}.gb"
        SeqIO.write([record], path, "genbank")
        extracted = json.loads(str(helpers["extract_cds_protein_fasta"](
            str(path), "genbank", region_spec=region, reverse_flag="0",
            record_index=index, record_instance_key=f"r_{index + 1}",
        )))
        assert "error" not in extracted, extracted.get("error")
        by_label.update({str(entry["locus_tag"]): protein_id for protein_id, entry in extracted["protein_map"].items()})
        records.append({
            "recordIndex": index, "recordId": extracted["record_id"], "proteinMap": extracted["protein_map"],
            "runtimeBindingHash": extracted["runtime_binding_hash"],
            "displayBindingHash": extracted["display_binding_hash"],
            "viewTransform": {"length": extracted["record_length"], "reverse": reverse},
        })
    pairs = [
        {"pairIndex": index, "queryIndex": index, "subjectIndex": index + 1, "displayPair": True,
         "cacheKey": f"pair-{index}", "outfmt": "6 std btop", "blastText": _hsp_table(by_label, hsps)}
        for index, hsps in enumerate(hsps_by_pair)
    ]
    pairs_path, raw_path = stage(tmp_path, {"records": records, "pairs": pairs})
    result = json.loads(str(helpers["convert_losatp_blastp_pairs_to_genomic_payload"](
        str(pairs_path), str(raw_path), "pairwise", 5, 50, "1e-2", 0, 0,
    )))
    assert "error" not in result, result.get("error")
    return [
        [tuple(int(row[name]) for name in ("qstart", "qend", "sstart", "send", "hsp_ordinal", "band_ordinal"))
         for row in converted_pair_rows(pair)]
        for pair in result["pairs"]
    ]


def _cli_rows(views: list[_View], hsps_by_pair) -> list[list[tuple[int, ...]]]:
    """The rows of the CLI's Pairwise builder for the same views, in the search frame: the CLI draws a reversed
    record's rows on it, which the planner's search-frame projection maps back with x -> L + 1 - x."""

    drawn = [_drawn(record, region, reverse=reverse) for record, region, reverse in views]
    extraction = extract_cds_proteins(drawn)
    by_label = {protein.label: protein.protein_id for protein in extraction.protein_map.values()}
    tables = iter(hsps_by_pair)

    def runner(_query_fasta: str, _subject_fasta: str) -> pd.DataFrame:
        return parse_losatp_outfmt6(_hsp_table(by_label, next(tables)), "6 std btop")

    result = build_pairwise_protein_blastp_comparisons(
        drawn, runner=runner, protein_extraction=extraction, match_extent="hsp"
    )
    rows = []
    for index, frame in enumerate(result.comparisons):
        pair_rows = [tuple(int(value) for value in row) for row in frame[
            ["qstart", "qend", "sstart", "send", "hsp_ordinal", "band_ordinal"]].to_numpy()]
        for side, (_, _, reverse) in ((0, views[index]), (2, views[index + 1])):
            if reverse:
                length = len(drawn[index + side // 2])
                pair_rows = [
                    (*row[:side], length + 1 - row[side], length + 1 - row[side + 1], *row[side + 2:]) for row in pair_rows
                ]
        rows.append(pair_rows)
    return rows


@pytest.mark.parametrize("reverse", [False, True], ids=["forward", "reversed"])
def test_web_hsp_rows_of_a_cropped_view_equal_the_cli_rows(tmp_path, stage_web_losatp_transport, reverse) -> None:
    views: list[_View] = [
        (_record("q", _cds(0, 30, 1, "q1")), None, False),
        (_record("s", _cds(0, 30, 1, "s1"), _cds(40, 70, -1, "s2")), "s:13-90", reverse),
    ]
    hsps_by_pair = [(
        ("q1", "s1", (1, 9), (1, 8), "6F-2"),
        ("q1", "s2", (2, 4), (3, 5), "3"),
        ("q1", "s1", (2, 3), (2, 3), "2"),  # outside the crop: no row
    )]

    web = _web_rows(tmp_path, stage_web_losatp_transport, views, hsps_by_pair)

    # The two list tied rows in the order of their own frame; the drawing orders rows itself (by span, then place).
    assert [sorted(rows) for rows in web] == [sorted(rows) for rows in _cli_rows(views, hsps_by_pair)]
    # Ordinals count each CDS pair's HSPs: s1's second HSP lies outside the crop and draws no row.
    assert sorted(row[4:] for row in web[0]) == [(1, 1), (1, 1)]


def test_the_web_helper_writes_each_info_line_once_over_a_run_as_the_cli(
    tmp_path, stage_web_losatp_transport, caplog
) -> None:
    # b1 holds 5 codons for a 9-residue protein, and is in both pairs.
    views: list[_View] = [
        (_record("r1", _cds(0, 30, 1, "a1")), None, False),
        (_record("r2", _cds(0, 15, 1, "b1")), None, False),
        (_record("r3", _cds(0, 30, 1, "c1")), None, False),
    ]
    hsps_by_pair = [
        (("a1", "b1", (2, 4), (2, 4), "3"), ("a1", "b1", (6, 8), (6, 8), "3")),
        (("b1", "c1", (2, 4), (2, 4), "3"),),
    ]
    caplog.set_level(logging.INFO, logger=_LOGGER)

    def lines() -> list[str]:
        messages = [record.getMessage() for record in caplog.records if record.name == _LOGGER]
        caplog.clear()
        return messages

    web = _web_rows(tmp_path, stage_web_losatp_transport, views, hsps_by_pair)
    web_lines = lines()
    cli = _cli_rows(views, hsps_by_pair)

    assert web == cli
    assert web_lines == lines() == [
        "LOSATP match extent hsp: CDS 'b1' is drawn whole: its location holds 5 codons for a 9-residue protein."
    ]
