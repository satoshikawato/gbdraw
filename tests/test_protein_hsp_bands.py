"""The LOSATP match extent hsp band mapper (gbdraw/analysis/protein_hsp_bands.py).

Hand-computed cases name the spliced offsets of each cut; a band is
``(qstart, qend, sstart, send)``, 1-based and directed (a minus-strand side
runs high to low).
"""

from __future__ import annotations

import pytest

from gbdraw.analysis.protein_hsp_bands import (
    AlignmentRun,
    CdsPart,
    CodonMismatch,
    HspAlignment,
    HspBand,
    HspCdsSide,
    WholeCdsFallback,
    hsp_bands,
    location_codon_count,
    parse_btop,
)
from gbdraw.exceptions import ValidationError


def _side(*parts: tuple[int, int, int], frame: int = 1, length: int | None = None, window=None) -> HspCdsSide:
    cds_parts = tuple(CdsPart(start, end, strand) for start, end, strand in parts)
    spliced = sum(end - start for start, end, _ in parts)
    protein_length = (spliced - (frame - 1)) // 3 - 1 if length is None else length
    return HspCdsSide(cds_parts, frame, protein_length, window)


def _bands(query: HspCdsSide, subject: HspCdsSide, q: tuple[int, int], s: tuple[int, int], btop: str):
    return hsp_bands(query, subject, HspAlignment(q[0], q[1], s[0], s[1], btop))


# One part, strands, reading frames, and the ends of the protein.


def test_an_inner_hsp_on_plus_strands_covers_its_codons():
    # Residues 3..5 occupy offsets 6..15; residues 4..6 occupy 9..18.
    bands = _bands(_side((100, 130, 1)), _side((200, 230, 1)), (3, 5), (4, 6), "3")
    assert bands == (HspBand(107, 115, 210, 218),)


def test_a_minus_strand_side_runs_high_to_low():
    bands = _bands(_side((100, 130, -1)), _side((200, 230, 1)), (3, 5), (4, 6), "3")
    assert bands == (HspBand(124, 116, 210, 218),)


@pytest.mark.parametrize(
    ("frame", "residues", "expected_query"),
    [
        # codon_start 2: residue 2 starts at offset 1 + 3 = 4.
        (2, (2, 4), (105, 113)),
        # codon_start 3, residue 1 reached: the band starts at the CDS start, before the 2 codon_start bases.
        (3, (1, 2), (101, 108)),
        # codon_start 2, every residue: the whole CDS, the codon_start base and the stop codon included.
        (2, (1, 9), (101, 131)),
    ],
)
def test_the_reading_frame_places_the_residues(frame, residues, expected_query):
    query = _side((100, 131 if frame == 2 else 132, 1), frame=frame, length=9)
    count = residues[1] - residues[0] + 1
    subject = _side((500, 530, 1))
    bands = _bands(query, subject, residues, (1, count), str(count))
    assert bands[0][:2] == expected_query


def test_an_end_reached_on_one_side_only_extends_that_side():
    # The query reaches both ends (codon_start base and stop codon); the subject reaches neither.
    query = _side((100, 131, 1), frame=2, length=9)
    subject = _side((500, 539, 1), length=12)
    assert _bands(query, subject, (1, 9), (2, 10), "9") == (HspBand(101, 131, 504, 530),)


def test_ends_reached_on_both_sides_extend_both():
    query = _side((100, 131, 1), frame=2, length=9)
    subject = _side((500, 532, 1), frame=3, length=9)
    assert _bands(query, subject, (1, 9), (1, 9), "9") == (HspBand(101, 131, 501, 532),)


# Location parts: cuts at part boundaries.


@pytest.mark.parametrize(
    ("first_part_end", "second_part_end"),
    [(112, 218), (113, 217), (114, 216)],
    ids=["phase-0", "junction-in-codon-position-1", "junction-in-codon-position-2"],
)
def test_two_parts_cut_at_the_same_position_of_the_other_sides_codon(first_part_end, second_part_end):
    query = _side((100, first_part_end, 1), (200, second_part_end, 1))
    subject = _side((500, 530, 1))
    junction = first_part_end - 100
    assert _bands(query, subject, (1, 9), (1, 9), "9") == (
        HspBand(101, first_part_end, 501, 500 + junction),
        HspBand(201, second_part_end, 501 + junction, 530),
    )


def test_three_parts_against_two_minus_strand_parts():
    # Query cuts at offsets 10 and 21, the subject at 15; the alignment has no gap.
    query = _side((100, 110, 1), (200, 211, 1), (300, 309, 1))
    subject = _side((600, 615, -1), (500, 515, -1))
    assert _bands(query, subject, (1, 9), (1, 9), "9") == (
        HspBand(101, 110, 615, 606),
        HspBand(201, 205, 605, 601),
        HspBand(206, 211, 515, 510),
        HspBand(301, 309, 509, 501),
    )


def test_a_subject_insertion_at_a_query_junction_stays_with_the_band_before():
    # Path (0,0) -> (12,12) -> (12,15) -> (27,30) -> (30,33): the query reaches 12 at every point of the insertion.
    query = _side((100, 112, 1), (200, 218, 1))
    subject = _side((500, 533, 1))
    assert _bands(query, subject, (1, 9), (1, 10), "4-A5") == (
        HspBand(101, 112, 501, 515),
        HspBand(201, 218, 516, 533),
    )


def test_a_query_junction_inside_a_subject_gap_cuts_the_subject_at_the_gap():
    # Path (0,0) -> (12,12) -> (15,12) -> (30,27) -> (33,30): the junction at 13 meets the subject's gap at 12.
    query = _side((100, 113, 1), (200, 220, 1))
    subject = _side((500, 530, 1))
    assert _bands(query, subject, (1, 10), (1, 9), "4A-5") == (
        HspBand(101, 113, 501, 512),
        HspBand(201, 220, 513, 530),
    )


def test_a_subject_junction_inside_its_insertion_also_cuts_the_query_junction():
    # One cut at (12, 13) serves the query junction at 12 and the subject junction at 13.
    query = _side((100, 112, 1), (200, 218, 1))
    subject = _side((500, 513, 1), (600, 620, 1))
    assert _bands(query, subject, (1, 9), (1, 10), "4-A5") == (
        HspBand(101, 112, 501, 513),
        HspBand(201, 218, 601, 620),
    )


def test_a_subject_part_wholly_inside_an_insertion_is_not_drawn():
    # Subject part 600..601 pairs with no query base: the piece between its two cuts has no query base.
    query = _side((100, 112, 1), (200, 218, 1))
    subject = _side((500, 513, 1), (600, 601, 1), (700, 719, 1))
    assert _bands(query, subject, (1, 9), (1, 10), "4-A5") == (
        HspBand(101, 112, 501, 513),
        HspBand(201, 218, 701, 719),
    )


def test_a_junction_inside_the_codon_start_bases_cuts_the_added_bases_linearly():
    # Both sides add 2 codon_start bases; the query's first part holds 1 of them.
    query = _side((100, 101, 1), (200, 230, 1), frame=3, length=9)
    subject = _side((500, 531, 1), frame=3, length=9)
    assert _bands(query, subject, (1, 9), (1, 9), "9") == (
        HspBand(101, 101, 501, 501),
        HspBand(201, 230, 502, 531),
    )


def test_trans_splicing_parts_on_different_strands():
    query = _side((100, 112, 1), (300, 318, -1))
    subject = _side((500, 530, 1))
    assert _bands(query, subject, (1, 9), (1, 9), "9") == (
        HspBand(101, 112, 501, 512),
        HspBand(318, 301, 513, 530),
    )


def test_a_part_across_a_circular_record_origin_is_two_source_parts():
    # join(990..1000,1..19) on a 1,000 bp record.
    query = _side((989, 1000, 1), (0, 19, 1))
    subject = _side((500, 530, 1))
    assert _bands(query, subject, (1, 9), (1, 9), "9") == (
        HspBand(990, 1000, 501, 511),
        HspBand(1, 19, 512, 530),
    )


# Drawn windows: an edge cuts like a part boundary, and pieces outside are not drawn.


def test_a_window_edge_inside_a_codon_cuts_the_other_side_at_the_same_position():
    query = _side((100, 130, 1), window=((0, 113),))
    subject = _side((500, 530, 1))
    assert _bands(query, subject, (1, 9), (1, 9), "9") == (HspBand(101, 113, 501, 513),)


def test_a_window_edge_in_a_gap_column_of_the_other_side_cuts_it_at_the_gap():
    query = _side((100, 133, 1), window=((0, 113),))
    subject = _side((500, 530, 1))
    assert _bands(query, subject, (1, 10), (1, 9), "4A-5") == (HspBand(101, 113, 501, 512),)


def test_a_band_wholly_outside_the_window_is_not_drawn():
    query = _side((100, 110, 1), (200, 211, 1), (300, 309, 1), window=((150, 250),))
    subject = _side((600, 615, -1), (500, 515, -1))
    assert _bands(query, subject, (1, 9), (1, 9), "9") == (
        HspBand(201, 205, 605, 601),
        HspBand(206, 211, 515, 510),
    )


def test_a_window_that_leaves_no_band():
    # The query shows offsets 0..10, the subject 20..30: no aligned piece is shown on both sides.
    query = _side((100, 130, 1), window=((0, 110),))
    subject = _side((500, 530, 1), window=((520, 1000),))
    assert _bands(query, subject, (1, 9), (1, 9), "9") == ()


def test_an_empty_window_shows_nothing():
    query = _side((100, 130, 1), window=())
    assert _bands(query, _side((500, 530, 1)), (1, 9), (1, 9), "9") == ()


def test_a_window_across_a_circular_record_origin():
    # join(990..1000,1..19) shown from 996 across the origin to 10; touching intervals add no cut.
    query = _side((989, 1000, 1), (0, 19, 1), window=((995, 1000), (0, 5), (5, 10)))
    subject = _side((500, 530, 1))
    assert _bands(query, subject, (1, 9), (1, 9), "9") == (
        HspBand(996, 1000, 507, 511),
        HspBand(1, 10, 512, 521),
    )


# Codon counts and malformed output.


def test_a_location_that_does_not_hold_its_protein_falls_back_to_whole_cds():
    query = _side((100, 130, 1), length=7)
    subject = _side((500, 530, 1))
    assert location_codon_count(query) == 10
    assert _bands(query, subject, (1, 7), (1, 7), "7") == WholeCdsFallback((CodonMismatch("query", 10, 7),))


def test_both_sides_that_do_not_hold_their_proteins_are_named():
    query = _side((100, 130, 1), length=7)
    subject = _side((500, 520, -1), frame=2, length=9)
    assert _bands(query, subject, (1, 7), (1, 7), "7") == WholeCdsFallback(
        (CodonMismatch("query", 10, 7), CodonMismatch("subject", 6, 9))
    )


def test_a_location_without_its_stop_codon_holds_its_protein():
    # 27 bases, 9 codons for a 9-residue protein (a partial 3' end): no fallback.
    query = _side((100, 127, 1), length=9)
    assert _bands(query, _side((500, 530, 1)), (1, 9), (1, 9), "9") == (HspBand(101, 127, 501, 530),)


def test_parse_btop_merges_columns_of_one_kind():
    assert parse_btop("1EG1TILS2-S-NA-*X12") == (
        AlignmentRun(7, 7),
        AlignmentRun(0, 2),
        AlignmentRun(1, 0),
        AlignmentRun(13, 13),
    )


@pytest.mark.parametrize("btop", ["", "0", "05", "4--4", "4X", "A", "4 5", "4A-B"])
def test_a_malformed_btop_is_a_losat_output_error(btop):
    with pytest.raises(ValidationError) as caught:
        parse_btop(btop)
    assert caught.value.diagnostic == {"code": "LOSAT_RUNTIME", "reason": "OUTPUT"}


@pytest.mark.parametrize(
    ("q", "s", "btop"),
    [
        ((1, 9), (1, 9), "8"),
        ((1, 9), (1, 9), "4-A5"),
        ((1, 10), (1, 9), "10"),
        ((0, 3), (1, 4), "4"),
        ((5, 4), (1, 1), "1"),
    ],
    ids=["short-btop", "subject-count", "past-protein-end", "residue-zero", "reversed-range"],
)
def test_a_btop_that_disagrees_with_the_coordinates_is_a_losat_output_error(q, s, btop):
    with pytest.raises(ValidationError) as caught:
        _bands(_side((100, 130, 1)), _side((500, 530, 1)), q, s, btop)
    assert caught.value.diagnostic == {"code": "LOSAT_RUNTIME", "reason": "OUTPUT"}


# A real HSP: LOSAT 0.1.0 blastp -outfmt "6 std btop", MeenMJNV BDT62556.1 (4 parts) vs MejoMJNV BDT62782.1
# (3 parts), examples/MeenMJNV.gb and examples/MejoMJNV.gb.
_REAL_BTOP = (
    "1KD1LIDMST1IEKNNKGN1SLNKI-1LNNSQLDT2DQ2ED4FYESY-QGDTNG1EL1WY1FY2QKRITM1YWKN1DNSWKHCG-K-Y-S-R-D-N9VNPLYK1RN2"
    "CITAIK1SGPIDK1VIKLQN1QKQY1TETK2TIFYID1HREDYDED2KI2-N1LISDIS1QKHNAI-S-DILLNYI1KEPAHS1VL1KEVF1KRKYRKIL3"
)


def test_a_real_hsp_across_parts_of_both_cds():
    query = _side((110188, 110609, 1), (110769, 110931, 1), (111059, 111208, 1), (111334, 112000, 1), length=465)
    subject = _side((108793, 108959, 1), (109087, 109254, 1), (109548, 110085, 1), length=289)
    # The subject junction at offset 166 meets query offset 580 inside a codon; the query junction at 583 falls in
    # a query residue against a subject gap, so the subject is cut at the gap (offset 168).
    assert _bands(query, subject, (163, 293), (26, 163), _REAL_BTOP) == (
        HspBand(110835, 110928, 108869, 108959),
        HspBand(110929, 110931, 109088, 109089),
        HspBand(111060, 111208, 109090, 109254),
        HspBand(111335, 111481, 109549, 109704),
    )


def test_a_side_needs_stranded_parts_and_a_reading_frame():
    with pytest.raises(ValueError):
        HspCdsSide((CdsPart(0, 30, 0),), 1, 9)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        HspCdsSide((CdsPart(0, 30, 1),), 4, 9)
