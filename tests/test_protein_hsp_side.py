"""The location a CDS protein's letters were read from, and the one adapter from it to the HSP band mapper (#2166).

A protein with /translation numbers the residues of its source location in the source frame; a translated protein
numbers those of the location that was translated (a crop's cut location) in the frame it was translated in. Either
way :func:`protein_hsp_side` hands :func:`hsp_bands` the parts and frame that put each aligned residue on its own
codon, so a crop never moves a band.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.protein_colinearity import (
    CdsProtein,
    cds_protein_from_json,
    cds_protein_json,
    extract_cds_proteins,
    protein_hsp_side,
)
from gbdraw.analysis.protein_hsp_bands import CdsPart, HspAlignment, HspBand, HspCdsSide, hsp_bands
from gbdraw.io.genome import load_gff_fasta
from gbdraw.io.regions import RegionSpec, crop_record_to_region

# MKFGPKFGP*: no internal stop in any frame of a cut start (s1a/crop_frame_repro.py).
_CDS = "ATGAAATTTGGGCCCAAATTTGGGCCCTAA"
_PROTEIN = "MKFGPKFGP"


def _record(strand: int, qualifiers: dict[str, list[str]]) -> SeqRecord:
    """60 bases: the CDS on bases 1..30 (plus) or, reverse complemented, on bases 31..60 (minus)."""

    if strand == 1:
        sequence, location = _CDS + "A" * 30, FeatureLocation(0, 30, strand=1)
    else:
        sequence, location = "C" * 30 + str(Seq(_CDS).reverse_complement()), FeatureLocation(30, 60, strand=-1)
    record = SeqRecord(Seq(sequence), id="rec1", annotations={"molecule_type": "DNA", "topology": "linear"})
    record.features = [SeqFeature(location, type="CDS", qualifiers={"locus_tag": ["c1"], **qualifiers})]
    return record


def _five_prime_cut(record: SeqRecord, strand: int, cut: int, *, reverse: bool = False) -> SeqRecord:
    """``record`` cropped so its CDS loses ``cut`` bases at the 5' end."""

    start, end = (1 + cut, 60) if strand == 1 else (1, 60 - cut)
    spec = RegionSpec(
        raw=f"rec1:{start}-{end}", file_selector=None, record_id="rec1", record_index=None,
        start=start, end=end, reverse_complement=reverse,
    )
    cropped = crop_record_to_region(record, spec)
    # OV-4295: a crop moves a cut CDS's frame by the bases cut from its 5' end; set the moved frame until that fix
    # reaches dev (a no-op after it).
    cropped.features[0].qualifiers["codon_start"] = [str((-cut) % 3 + 1)]
    return cropped


def _only_protein(record: SeqRecord) -> CdsProtein:
    (protein,) = extract_cds_proteins([record]).proteins_by_record[0]
    return protein


def _side(protein: CdsProtein) -> HspCdsSide:
    side = protein_hsp_side(protein)
    assert side is not None
    return side


def _codon_band(strand: int, first: int, last: int) -> tuple[int, int]:
    """The directed 1-based source bases of source codons ``first..last`` (0-based) of the uncut CDS."""

    if strand == 1:
        return 3 * first + 1, 3 * last + 3
    return 60 - 3 * first, 60 - 3 * last - 2


def _residues_2_to_4(query: HspCdsSide, subject: HspCdsSide, subject_first: int) -> tuple[HspBand, ...]:
    bands = hsp_bands(query, subject, HspAlignment(2, 4, subject_first, subject_first + 2, "3"))
    assert isinstance(bands, tuple)
    return bands


@pytest.mark.parametrize("cut", [3, 4, 5])
@pytest.mark.parametrize("strand", [1, -1])
def test_a_cut_cds_with_translation_maps_its_residues_to_the_source_codons(strand: int, cut: int) -> None:
    whole = _record(strand, {"translation": [_PROTEIN]})
    protein = _only_protein(_five_prime_cut(whole, strand, cut))

    assert protein.sequence == _PROTEIN
    assert (protein.coding_frame, protein.coding_parts) == (1, None)
    side = _side(protein)
    assert side.parts == (CdsPart(0, 30, 1),) if strand == 1 else (CdsPart(30, 60, -1),)
    start, end = _codon_band(strand, 1, 3)
    assert _residues_2_to_4(side, _side(_only_protein(whole)), 2) == (HspBand(start, end, start, end),)


@pytest.mark.parametrize("reverse", [False, True], ids=["as-source", "drawn-reversed"])
@pytest.mark.parametrize("cut", [3, 4, 5])
@pytest.mark.parametrize("strand", [1, -1])
def test_a_cut_translated_cds_maps_its_residues_to_the_codons_it_was_read_from(
    strand: int, cut: int, reverse: bool
) -> None:
    whole = _record(strand, {})
    protein = _only_protein(_five_prime_cut(whole, strand, cut, reverse=reverse))
    first_codon = -(-cut // 3)

    assert protein.sequence == _PROTEIN[first_codon:]
    expected_parts = ((cut, 30, 1),) if strand == 1 else ((30, 60 - cut, -1),)
    assert (protein.coding_frame, protein.coding_parts) == ((-cut) % 3 + 1, expected_parts)
    start, end = _codon_band(strand, first_codon + 1, first_codon + 3)
    bands = _residues_2_to_4(_side(protein), _side(_only_protein(whole)), first_codon + 2)
    assert bands == (HspBand(start, end, start, end),)


@pytest.mark.parametrize("strand", [1, -1])
def test_a_cds_written_past_the_origin_finds_its_five_prime_base_on_one_turn(strand: int) -> None:
    body = _CDS if strand == 1 else str(Seq(_CDS).reverse_complement())
    record = SeqRecord(
        Seq(body[15:] + "C" * 70 + body[:15]), id="rec1", annotations={"molecule_type": "DNA", "topology": "circular"}
    )
    location = FeatureLocation(85, 115, strand=strand)
    joined = ((85, 100, 1), (0, 15, 1)) if strand == 1 else ((0, 15, -1), (85, 100, -1))
    for qualifiers, coding_parts in (({"translation": [_PROTEIN]}, None), ({}, joined)):
        record.features = [SeqFeature(location, type="CDS", qualifiers={"locus_tag": ["c1"], **qualifiers})]
        protein = _only_protein(record)
        assert (protein.sequence, protein.coding_frame, protein.coding_parts) == (_PROTEIN, 1, coding_parts)


def test_an_unreadable_codon_start_gives_no_frame_and_keeps_the_readers_message() -> None:
    protein = _only_protein(_record(1, {"translation": [_PROTEIN], "codon_start": ["x"]}))

    assert (protein.coding_frame, protein.coding_frame_error) == (None, "codon_start is invalid: x")
    assert protein_hsp_side(protein) is None


def test_a_gff3_cds_reads_its_frame_from_its_phase(tmp_path: Path) -> None:
    gff, fasta = tmp_path / "rec.gff3", tmp_path / "rec.fasta"
    gff.write_text(
        "##gff-version 3\n##sequence-region rec1 1 61\n"
        "rec1\ttest\tCDS\t1\t31\t.\t+\t1\tID=cds1;locus_tag=c1\n",
        encoding="utf-8",
    )
    fasta.write_text(f">rec1\nC{_CDS}{'A' * 30}\n", encoding="utf-8")
    (record,) = load_gff_fasta([str(gff)], [str(fasta)], selected_features_set={"CDS"})
    protein = _only_protein(record)

    assert (protein.sequence, protein.coding_frame, protein.coding_parts) == (_PROTEIN, 2, None)
    side = _side(protein)
    assert _residues_2_to_4(side, side, 2) == (HspBand(5, 13, 5, 13),)


def test_the_web_transport_keeps_the_coding_location() -> None:
    cut = _only_protein(_five_prime_cut(_record(-1, {}), -1, 4))
    unreadable = _only_protein(_record(1, {"translation": [_PROTEIN], "codon_start": ["9"]}))

    for protein in (cut, unreadable):
        data = json.loads(json.dumps(cds_protein_json(protein)))
        assert cds_protein_from_json(data, sequence=protein.sequence) == protein
    assert (cut.coding_frame, cut.coding_parts, cut.coding_frame_error) == (3, ((30, 56, -1),), None)
    assert (unreadable.coding_frame, unreadable.coding_frame_error) == (None, "codon_start is outside 1..3: 9")
