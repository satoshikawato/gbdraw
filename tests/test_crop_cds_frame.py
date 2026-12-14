"""A crop that cuts a CDS's 5' end moves its reading frame with the cut (OV-4295).

The crop (``crop_and_shift_features``) writes the cut CDS; every reader of its frame reads /codon_start, or the GFF3
phase, through ``gbdraw.core.sequence``. For ``k`` bases removed from the 5' end in biological order, a frame ``f``
becomes ``((f - 1 - k) mod 3) + 1``; a 3' cut leaves it as it is.
"""
from __future__ import annotations

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.protein_colinearity import extract_cds_proteins
from gbdraw.core.sequence import (
    cds_frame_qualifiers_before_five_prime_cut,
    cds_qualifiers_after_five_prime_cut,
    translate_cds,
)
from gbdraw.crop_genbank import crop_and_shift_features
from gbdraw.io.regions import parse_region_spec, crop_record_to_region

# Codons of MKFGPKFGPRSTVW*, so a frame error shows in the residues.
CODING = "ATGAAATTTGGGCCCAAATTTGGGCCCCGTAGCACCGTGTGGTAA"
PADDING = "A" * 40


def _expected_frame(frame: int, cut: int) -> int:
    return (frame - 1 - cut) % 3 + 1


def _cds(location: object, qualifiers: dict[str, list[str]]) -> SeqFeature:
    return SeqFeature(location, type="CDS", qualifiers=qualifiers)


def _cropped(feature: SeqFeature, start_0: int, end_0: int) -> SeqFeature:
    (cropped,) = crop_and_shift_features([feature], start_0, end_0)
    return cropped


def _protein(feature: SeqFeature, sequence: str) -> str:
    return translate_cds(feature, feature.location.extract(Seq(sequence)))


@pytest.mark.parametrize("frame", [1, 2, 3])
@pytest.mark.parametrize("cut", [0, 1, 2, 3, 4, 5, 7])
def test_plus_strand_cut_moves_codon_start(frame: int, cut: int) -> None:
    sequence = "C" * (frame - 1) + CODING + PADDING
    length = frame - 1 + len(CODING)
    feature = _cds(FeatureLocation(0, length, strand=1), {"codon_start": [str(frame)]})

    cropped = _cropped(feature, cut, len(sequence))

    assert cropped.qualifiers["codon_start"] == [str(_expected_frame(frame, cut))]
    whole = _protein(feature, sequence)
    cut_protein = _protein(cropped, sequence[cut:])
    removed_codons = -(-max(0, cut - (frame - 1)) // 3)
    assert cut_protein == whole[removed_codons:]


@pytest.mark.parametrize("frame", [1, 2, 3])
@pytest.mark.parametrize("cut", [0, 1, 2, 4])
def test_minus_strand_cut_of_the_high_end_moves_codon_start(frame: int, cut: int) -> None:
    coding = "C" * (frame - 1) + CODING
    sequence = str(Seq(coding).reverse_complement()) + PADDING
    feature = _cds(FeatureLocation(0, len(coding), strand=-1), {"codon_start": [str(frame)]})

    cropped = _cropped(feature, 0, len(coding) - cut)

    assert cropped.qualifiers["codon_start"] == [str(_expected_frame(frame, cut))]
    whole = _protein(feature, sequence)
    removed_codons = -(-max(0, cut - (frame - 1)) // 3)
    assert _protein(cropped, sequence[: len(coding) - cut]) == whole[removed_codons:]


def test_minus_strand_cut_of_the_low_end_is_a_three_prime_cut() -> None:
    feature = _cds(FeatureLocation(0, 45, strand=-1), {"codon_start": ["2"]})

    assert _cropped(feature, 4, 60).qualifiers["codon_start"] == ["2"]


def test_three_prime_cut_keeps_the_qualifiers() -> None:
    qualifiers = {"codon_start": ["3"], "locus_tag": ["c1"]}
    feature = _cds(FeatureLocation(10, 55, strand=1), qualifiers)

    cropped = _cropped(feature, 0, 30)

    assert cropped.qualifiers == {"codon_start": ["3"], "locus_tag": ["c1"]}


def test_cut_without_codon_start_writes_the_moved_frame() -> None:
    feature = _cds(FeatureLocation(0, 45, strand=1), {"locus_tag": ["c1"]})

    assert _cropped(feature, 2, 60).qualifiers == {"locus_tag": ["c1"], "codon_start": ["2"]}
    assert _cropped(feature, 3, 60).qualifiers == {"locus_tag": ["c1"]}


def test_cut_leaves_the_source_feature_unchanged() -> None:
    feature = _cds(FeatureLocation(0, 45, strand=1), {"codon_start": ["1"]})

    _cropped(feature, 1, 60)

    assert feature.qualifiers == {"codon_start": ["1"]}


def test_dropped_first_part_counts_as_cut_bases() -> None:
    # join(1..10,21..55): the crop from 21 drops part 1 (10 bases), from 25 also cuts 4 bases of part 2.
    location = CompoundLocation([FeatureLocation(0, 10, strand=1), FeatureLocation(20, 55, strand=1)])
    feature = _cds(location, {"codon_start": ["1"]})

    assert _cropped(feature, 20, 80).qualifiers["codon_start"] == [str(_expected_frame(1, 10))]
    assert _cropped(feature, 24, 80).qualifiers["codon_start"] == [str(_expected_frame(1, 14))]


def test_minus_strand_dropped_first_part_counts_as_cut_bases() -> None:
    # complement(join(1..20,31..50)): part 31..50 is the 5' part.
    location = CompoundLocation([FeatureLocation(30, 50, strand=-1), FeatureLocation(0, 20, strand=-1)])
    feature = _cds(location, {"codon_start": ["2"]})

    assert _cropped(feature, 0, 40).qualifiers["codon_start"] == [str(_expected_frame(2, 10))]
    assert _cropped(feature, 0, 25).qualifiers["codon_start"] == [str(_expected_frame(2, 20))]


def test_gff3_phase_moves_and_keeps_the_kept_parts_phases() -> None:
    location = CompoundLocation([FeatureLocation(0, 10, strand=1), FeatureLocation(20, 56, strand=1)])
    feature = _cds(location, {"phase": ["0", "2"]})

    assert _cropped(feature, 20, 80).qualifiers["phase"] == ["2"]
    assert _cropped(feature, 1, 80).qualifiers["phase"] == ["2", "2"]
    assert "codon_start" not in _cropped(feature, 1, 80).qualifiers


def test_feature_other_than_cds_keeps_its_qualifiers() -> None:
    feature = SeqFeature(FeatureLocation(0, 45, strand=1), type="gene", qualifiers={"locus_tag": ["g1"]})

    assert _cropped(feature, 1, 60).qualifiers == {"locus_tag": ["g1"]}


@pytest.mark.parametrize("start", [2, 3, 4, 5])
def test_region_crop_protein_is_the_suffix_of_the_uncut_protein(start: int) -> None:
    record = SeqRecord(
        Seq(CODING + PADDING), id="rec1", annotations={"molecule_type": "DNA", "topology": "linear"},
    )
    record.features = [
        _cds(FeatureLocation(0, len(CODING), strand=1), {"locus_tag": ["c1"], "codon_start": ["1"]}),
    ]
    whole = extract_cds_proteins([record]).proteins_by_record[0][0].sequence

    cropped = crop_record_to_region(record, parse_region_spec(f"rec1:{start}-{len(record)}"))
    (protein,) = extract_cds_proteins([cropped]).proteins_by_record[0]

    assert protein.sequence == whole[-(-(start - 1) // 3):]


@pytest.mark.parametrize("source_frame", [1, 2, 3])
@pytest.mark.parametrize("cut", [0, 1, 2, 4])
@pytest.mark.parametrize("edited_frame", [1, 2, 3])
def test_an_edited_frame_moved_back_through_the_cut_is_cut_to_the_edited_frame(
    source_frame: int, cut: int, edited_frame: int,
) -> None:
    """``cds_frame_qualifiers_before_five_prime_cut`` inverts the cut's move: the source frame it writes is cut to the
    edited frame again, for /codon_start and for a GFF3 phase."""

    for key, shift in (("codon_start", 0), ("phase", 1)):
        source = {"locus_tag": ["c"], key: [str(source_frame - shift)]}
        cut_qualifiers = cds_qualifiers_after_five_prime_cut(source, cut, [0])
        edited = {**cut_qualifiers, key: [str(edited_frame - shift)]}
        frame = cds_frame_qualifiers_before_five_prime_cut(source, edited, cut, [0])
        assert frame is not None
        replayed = cds_qualifiers_after_five_prime_cut({"locus_tag": ["c"], **frame}, cut, [0])
        assert replayed.get(key) == edited[key]
