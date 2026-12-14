"""LOSATP Pairwise ``match extent = hsp``: kept HSPs become comparison rows, one per band (issue #2166).

A table of a search that keeps every HSP holds each HSP's BTOP; the reader numbers its HSPs within each protein pair
in LOSAT output order. Thresholds apply to each HSP, Pairwise display max hits counts partner proteins ranked by
their best HSP and keeps every passing HSP of a kept pair, and the one converter turns each HSP into one row per band
of :func:`gbdraw.analysis.protein_hsp_bands.hsp_bands`, each with the HSP's values. A CDS whose location does not
hold its protein, or whose frame cannot be read, draws the HSP over both whole CDSs with one INFO line. Whole
records only; crops, windows and reversed records are a later step.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.protein_colinearity import (
    LOSATP_COMPARISON_COLUMNS,
    LOSATP_HSP_IDENTITY_COLUMNS,
    CdsProtein,
    build_pairwise_protein_blastp_comparisons,
    convert_pair_protein_hits_to_genomic_links,
    extract_cds_proteins,
    filter_protein_hits_by_thresholds,
    parse_losatp_outfmt6,
    protein_hsp_side,
    select_top_hits_per_query,
)
from gbdraw.analysis.protein_hsp_bands import HspAlignment, hsp_bands
from gbdraw.exceptions import ValidationError

_PROTEIN = "MKFGPKFGP"  # 9 residues: 30 bases with the stop codon
_LOGGER = "gbdraw.analysis.protein_colinearity"
_REPO = Path(__file__).resolve().parents[1]


def _cds(start: int, end: int, strand: int, tag: str, **qualifiers: list[str]) -> SeqFeature:
    return SeqFeature(
        FeatureLocation(start, end, strand=strand),
        type="CDS",
        qualifiers={"locus_tag": [tag], "translation": [_PROTEIN], **qualifiers},
    )


def _record(record_id: str, *features: SeqFeature, length: int = 90, topology: str = "linear") -> SeqRecord:
    record = SeqRecord(Seq("A" * length), id=record_id, annotations={"molecule_type": "DNA", "topology": topology})
    record.features = list(features)
    return record


def _proteins(*records: SeqRecord) -> dict[str, CdsProtein]:
    """The proteins of ``records`` by label (locus_tag)."""

    return {protein.label: protein for protein in extract_cds_proteins(list(records)).protein_map.values()}


def _line(query: CdsProtein, subject: CdsProtein, q: tuple[int, int], s: tuple[int, int], btop: str, **values) -> str:
    row = {"identity": 80.0, "length": 3, "mismatches": 1, "gaps": 0, "evalue": 1e-5, "bitscore": 40.0, **values}
    return "\t".join(str(value) for value in (
        query.protein_id, subject.protein_id, row["identity"], row["length"], row["mismatches"], row["gaps"],
        q[0], q[1], s[0], s[1], row["evalue"], row["bitscore"], btop,
    ))


def _table(*lines: str) -> pd.DataFrame:
    return parse_losatp_outfmt6("".join(f"{line}\n" for line in lines), "6 std btop")


def _convert(hits: pd.DataFrame, proteins: dict[str, CdsProtein]) -> pd.DataFrame:
    protein_map = {protein.protein_id: protein for protein in proteins.values()}
    return convert_pair_protein_hits_to_genomic_links(hits, protein_map, protein_map)


def _spans(frame: pd.DataFrame) -> list[tuple[int, ...]]:
    return [tuple(int(value) for value in row) for row in frame[["qstart", "qend", "sstart", "send"]].to_numpy()]


@pytest.fixture
def pair() -> dict[str, CdsProtein]:
    """q1 on bases 1..30 (plus) and q2 on 31..60 of record q; s1 on 61..90 (minus) of record s."""

    return _proteins(
        _record("q", _cds(0, 30, 1, "q1"), _cds(30, 60, 1, "q2")),
        _record("s", _cds(60, 90, -1, "s1")),
    )


def test_the_reader_numbers_each_pairs_hsps_in_output_order(pair) -> None:
    q1, q2, s1 = pair["q1"], pair["q2"], pair["s1"]
    table = _table(
        _line(q1, s1, (2, 4), (3, 5), "3"),
        _line(q2, s1, (2, 4), (3, 5), "3"),
        _line(q1, s1, (6, 8), (6, 8), "3"),
    )

    assert table["hsp_ordinal"].tolist() == [1, 1, 2]


def test_an_hsp_that_covers_both_proteins_draws_both_whole_cds_and_a_partial_one_a_sub_span(pair) -> None:
    q1, s1 = pair["q1"], pair["s1"]
    whole = _convert(_table(_line(q1, s1, (1, 9), (1, 9), "9")), pair)
    cds_row = _convert(_table(_line(q1, s1, (1, 9), (1, 9), "9")).drop(columns=["btop", "hsp_ordinal"]), pair)

    assert _spans(whole) == _spans(cds_row) == [(1, 30, 90, 61)]
    # Residues 2..4 are bases 4..12; residues 3..5 of the minus-strand s1 are bases 84..76.
    assert _spans(_convert(_table(_line(q1, s1, (2, 4), (3, 5), "3")), pair)) == [(4, 12, 84, 76)]


def test_cds_rows_keep_their_columns(pair) -> None:
    q1, s1 = pair["q1"], pair["s1"]
    cds = _table(_line(q1, s1, (1, 9), (1, 9), "9")).drop(columns=["btop", "hsp_ordinal"])

    assert tuple(_convert(cds, pair).columns) == LOSATP_COMPARISON_COLUMNS
    assert tuple(_convert(cds.iloc[0:0], pair).columns) == LOSATP_COMPARISON_COLUMNS


def test_each_hsp_and_band_is_its_own_row_with_the_hsps_values(pair) -> None:
    q1, s1 = pair["q1"], pair["s1"]
    rows = _convert(
        _table(
            _line(q1, s1, (2, 4), (3, 5), "3", identity=66.7, bitscore=30.0, evalue=0.001, mismatches=1, gaps=0),
            _line(q1, s1, (6, 8), (6, 8), "3", identity=100.0, bitscore=50.0, evalue=1e-9, mismatches=0, gaps=0),
        ),
        pair,
    )

    assert tuple(rows.columns) == LOSATP_COMPARISON_COLUMNS + LOSATP_HSP_IDENTITY_COLUMNS
    assert rows[["hsp_ordinal", "band_ordinal"]].values.tolist() == [[1, 1], [2, 1]]
    assert rows[["identity", "bitscore", "evalue"]].values.tolist() == [[66.7, 30.0, 0.001], [100.0, 50.0, 1e-9]]
    assert set(rows["query_feature_svg_id"]) == {q1.feature_svg_id}
    assert set(rows["subject_view_feature_svg_id"]) == {s1.view_feature_svg_id}


def test_thresholds_apply_to_each_hsp(pair) -> None:
    q1, s1 = pair["q1"], pair["s1"]
    table = _table(
        _line(q1, s1, (2, 4), (3, 5), "3", bitscore=30.0),
        _line(q1, s1, (6, 8), (6, 8), "3", bitscore=50.0),
    )

    kept = filter_protein_hits_by_thresholds(table, evalue=1.0, bitscore=40.0, identity=0.0, alignment_length=0)

    assert kept["hsp_ordinal"].tolist() == [2]


def test_max_hits_counts_partners_by_their_best_hsp_and_keeps_every_hsp_of_a_kept_pair() -> None:
    proteins = _proteins(
        _record("q", _cds(0, 30, 1, "q1")),
        _record("s", _cds(0, 30, 1, "s1"), _cds(30, 60, 1, "s2"), _cds(60, 90, 1, "s3")),
    )
    q1, s1, s2, s3 = (proteins[label] for label in ("q1", "s1", "s2", "s3"))
    table = _table(
        _line(q1, s1, (2, 4), (2, 4), "3", bitscore=30.0),
        _line(q1, s3, (2, 4), (2, 4), "3", bitscore=20.0),
        _line(q1, s2, (2, 4), (2, 4), "3", bitscore=45.0),
        _line(q1, s1, (6, 8), (6, 8), "3", bitscore=50.0),
        _line(q1, s1, (1, 1), (1, 1), "1", bitscore=10.0),
    )
    protein_map = {protein.protein_id: protein for protein in proteins.values()}

    kept = select_top_hits_per_query(table, max_hits=2, protein_map=protein_map)

    # s1 (best HSP 50) then s2 (45); s3 (20) is the third partner. Every HSP of s1 is kept, in output order.
    assert list(zip(kept["subject"], kept["hsp_ordinal"])) == [
        (s1.protein_id, 1), (s1.protein_id, 2), (s1.protein_id, 3), (s2.protein_id, 1),
    ]


def test_a_cds_without_its_protein_codon_for_codon_is_drawn_whole_with_one_info_line(pair, caplog) -> None:
    proteins = {**pair, **_proteins(_record("q", _cds(0, 30, 1, "q1"), _cds(30, 45, 1, "q3")))}
    q3, s1 = proteins["q3"], proteins["s1"]
    caplog.set_level(logging.INFO, logger=_LOGGER)

    rows = _convert(
        _table(_line(q3, s1, (2, 4), (3, 5), "3"), _line(q3, s1, (6, 8), (6, 8), "3")), proteins
    )

    assert _spans(rows) == [(31, 45, 90, 61), (31, 45, 90, 61)]
    assert rows[["hsp_ordinal", "band_ordinal"]].values.tolist() == [[1, 1], [2, 1]]
    assert [record.getMessage() for record in caplog.records if record.name == _LOGGER] == [
        "LOSATP match extent hsp: CDS 'q3' is drawn whole: its location holds 5 codons for a 9-residue protein."
    ]


def test_a_cds_whose_frame_cannot_be_read_is_drawn_whole_with_the_readers_message(pair, caplog) -> None:
    # s4 is the first CDS of the second record, as s1 is: it takes s1's protein ID.
    proteins = {**pair, **_proteins(_record("q"), _record("s", _cds(60, 90, -1, "s4", codon_start=["x"])))}
    q1, s4 = proteins["q1"], proteins["s4"]
    caplog.set_level(logging.INFO, logger=_LOGGER)

    rows = _convert(_table(_line(q1, s4, (2, 4), (3, 5), "3")), proteins)

    assert _spans(rows) == [(1, 30, 90, 61)]
    assert [record.getMessage() for record in caplog.records if record.name == _LOGGER] == [
        "LOSATP match extent hsp: CDS 's4' is drawn whole: codon_start is invalid: x."
    ]


def test_a_btop_that_disagrees_with_the_coordinates_names_the_hsp(pair) -> None:
    q1, s1 = pair["q1"], pair["s1"]

    with pytest.raises(ValidationError) as caught:
        _convert(_table(_line(q1, s1, (1, 1), (1, 1), "1"), _line(q1, s1, (2, 4), (3, 5), "4")), pair)

    assert str(caught.value).startswith("LOSATP HSP 2 of query CDS 'q1' and subject CDS 's1': LOSAT output has a BTOP")
    assert caught.value.diagnostic == {"code": "LOSAT_RUNTIME", "reason": "OUTPUT"}


def test_a_cds_written_past_the_origin_is_cut_there_by_the_alignment() -> None:
    proteins = _proteins(
        _record("q", _cds(85, 115, 1, "o1"), length=100, topology="circular"),
        _record("s", _cds(0, 30, 1, "s1")),
    )

    rows = _convert(_table(_line(proteins["o1"], proteins["s1"], (1, 9), (1, 9), "9")), proteins)

    # The origin is 15 bases into o1: at residue 6's first base, matched by s1's base 16.
    assert _spans(rows) == [(86, 100, 1, 15), (1, 15, 16, 30)]
    assert rows["band_ordinal"].tolist() == [1, 2]


def test_a_real_hsp_across_parts_draws_bands_inside_both_cds_from_the_mapper() -> None:
    records = [
        SeqIO.read(_REPO / "examples" / "MeenMJNV.gb", "genbank"),
        SeqIO.read(_REPO / "examples" / "MejoMJNV.gb", "genbank"),
    ]
    by_source = {
        protein.source_protein_id: protein for protein in extract_cds_proteins(records).protein_map.values()
    }
    query, subject = by_source["BDT62556.1"], by_source["BDT62783.1"]
    # LOSAT 0.1.0 blastp -outfmt "6 std btop", MeenMJNV vs MejoMJNV proteins (issue 2166 scratch btop.tsv row 64).
    btop = (
        "MV1FY2KYNK1ST1L-S-N-I-SR1KS1NQYE1A-9KQC-Q-K-VF3NSEQSNILKN1AS1THGI1YEVLNADKVNSG1K-F-D-Y-R-Q-D-P-N-R-R"
        "-L-YCML1DKEMDS1LNYHLIHSLIHQ1ICRF1-L-K-V-L-C-K-LDKSCSIAGEDKDNKHWKQ1KH1KDKQFW1-Y-K-G-D-D-Q-W-K-W-N-G-P"
        "-L-T-C-C-Y-N-P-K-L-P-R-S1KYNS1PS1EDLC1QK3SE2-YNE1DP4NGVK1-N-I-K-SKRQLSEENVFKEVLSEHSSISGNSLI1SD1LNGII"
        "L1ESGI1PSVSNH-E-F-E-Y-I-S-R-R-Q-E-KRKCELFND1GKSLYLESKD1LIDKST1IKKVNY3NKIV1LINFQHDT1KEDE6VTFYE-YWQGDE"
        "NS1ER1WH1FG2QDRITW1YSKD1DFSR1CNDN1WFYI2ALKSHSVS1YF1RKYFVNCITIITKFSGPLDN1VIKRQK-N-LVFQEQFEKTMTE2TIFYI"
        "DVLHR1YEED2KQ2EK-K-M-D-NLISQIY1QLHS1IKLI1F-KQ1HDFI2KE1LF1KRRSILEKKHKDANED2FI1VI"
    )
    line = "\t".join(
        (query.protein_id, subject.protein_id, "27.195", "353", "182", "13", "1", "300", "7", "337", "1.15e-27", "108")
    )
    hits = parse_losatp_outfmt6(f"{line}\t{btop}\n", "6 std btop")
    protein_map = {query.protein_id: query, subject.protein_id: subject}

    rows = convert_pair_protein_hits_to_genomic_links(hits, protein_map, protein_map)

    expected = hsp_bands(
        protein_hsp_side(query, source_length=query.record_length),
        protein_hsp_side(subject, source_length=subject.record_length),
        HspAlignment(1, 300, 7, 337, btop),
    )
    assert _spans(rows) == [tuple(band) for band in expected]
    assert len(rows) > 1 and rows["band_ordinal"].tolist() == list(range(1, len(rows) + 1))
    assert set(rows["identity"]) == {27.195} and set(rows["bitscore"]) == {108.0}
    # The HSP reaches query residue 1, so the first band starts at the query CDS's 5' end; it stops before both 3'
    # ends and starts after the subject's 5' end (residue 7 of 474).
    query_low, query_high = query.start + 1, query.end
    subject_low, subject_high = subject.start + 1, subject.end
    assert int(rows["qstart"].iloc[0]) == query_low
    assert all(query_low <= int(v) < query_high for v in (*rows["qstart"], *rows["qend"]))
    assert all(subject_low < int(v) <= subject_high for v in (*rows["sstart"], *rows["send"]))
    assert int(rows["sstart"].iloc[0]) < subject_high


def test_the_pairwise_builder_draws_bands_and_writes_each_info_line_once(caplog) -> None:
    records = [
        _record("r1", _cds(0, 30, 1, "a1")),
        _record("r2", _cds(0, 15, 1, "b1")),  # 5 codons for a 9-residue protein
        _record("r3", _cds(0, 30, 1, "c1")),
    ]
    extraction = extract_cds_proteins(records)
    proteins = {protein.label: protein for protein in extraction.protein_map.values()}

    def runner(query_fasta: str, subject_fasta: str) -> pd.DataFrame:
        query = proteins[next(p for p in proteins if f">{proteins[p].protein_id}" in query_fasta)]
        subject = proteins[next(p for p in proteins if f">{proteins[p].protein_id}" in subject_fasta)]
        # Bitscores above the Pairwise default threshold (50).
        return _table(
            _line(query, subject, (2, 4), (2, 4), "3", bitscore=60.0),
            _line(query, subject, (6, 8), (6, 8), "3", bitscore=60.0),
        )

    caplog.set_level(logging.INFO, logger=_LOGGER)
    result = build_pairwise_protein_blastp_comparisons(
        records, runner=runner, protein_extraction=extraction, match_extent="hsp"
    )

    assert [len(frame) for frame in result.comparisons] == [2, 2]
    assert [record.getMessage() for record in caplog.records if record.name == _LOGGER] == [
        "LOSATP match extent hsp: CDS 'b1' is drawn whole: its location holds 5 codons for a 9-residue protein."
    ]
