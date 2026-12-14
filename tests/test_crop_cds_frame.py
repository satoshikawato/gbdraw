"""A crop that cuts a CDS's 5' end moves its reading frame with the cut (OV-4295).

The crop (``crop_and_shift_features``) writes the cut CDS; every reader of its frame reads /codon_start, or the GFF3
phase, through ``gbdraw.core.sequence``. For ``k`` bases removed from the 5' end in biological order, a frame ``f``
becomes ``((f - 1 - k) mod 3) + 1``; a 3' cut leaves it as it is.
"""
from __future__ import annotations

import random

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.protein_colinearity import extract_cds_proteins
from gbdraw.core.sequence import (
    FivePrimeCut,
    _cds_reading_frame,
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

    geometry = FivePrimeCut(FeatureLocation(0, 90, 1), cut, (0,))
    for key, shift in (("codon_start", 0), ("phase", 1)):
        source = {"locus_tag": ["c"], key: [str(source_frame - shift)]}
        cut_qualifiers = cds_qualifiers_after_five_prime_cut(source, geometry)
        edited = {**cut_qualifiers, key: [str(edited_frame - shift)]}
        frame = cds_frame_qualifiers_before_five_prime_cut(source, edited, geometry)
        replayed = cds_qualifiers_after_five_prime_cut({"locus_tag": ["c"], **frame}, geometry)
        assert replayed.get(key) == edited[key]


_ROUND_TRIP_LENGTH = 6000


def _random_location(rng: random.Random, kind: str) -> FeatureLocation | CompoundLocation:
    strand = rng.choice([1, -1])
    if kind == "past-end":
        return FeatureLocation(rng.randint(_ROUND_TRIP_LENGTH - 1500, _ROUND_TRIP_LENGTH - 200),
                               _ROUND_TRIP_LENGTH + rng.randint(200, 1500), strand)
    if kind == "origin":
        parts = [FeatureLocation(rng.randint(_ROUND_TRIP_LENGTH - 1500, _ROUND_TRIP_LENGTH - 200), _ROUND_TRIP_LENGTH,
                                 strand), FeatureLocation(0, rng.randint(200, 1500), strand)]
    else:
        ends = sorted(rng.sample(range(1000, 5000), 2 * rng.choice([1, 2, 3, 4])))
        parts = [FeatureLocation(ends[n], ends[n + 1], strand) for n in range(0, len(ends), 2)]
    if strand == -1:
        parts.reverse()
    return parts[0] if len(parts) == 1 else CompoundLocation(parts)


def _random_frame(rng: random.Random, parts: int) -> dict[str, list[str]]:
    kind = rng.choice(["none", "codon_start", "codon_start", "phase"])
    if kind == "codon_start":
        return {"codon_start": [str(rng.randint(1, 3))]}
    if kind == "phase":  # GFF3 lists shorter than the parts (a row without a phase), and longer
        return {"phase": [str(rng.randint(0, 2)) for _ in range(rng.randint(1, parts + 1))]}
    return {}


def _random_frame_edit(rng: random.Random, feature: SeqFeature, parts: int) -> bool:
    """Edit the frame or the type of ``feature``, a cut feature of ``parts`` parts, as a user may; ``False`` when the
    edit drawn does not apply to it."""

    qualifiers = dict(feature.qualifiers)
    phases = qualifiers.get("phase")
    gff3 = "codon_start" not in qualifiers and isinstance(phases, list)
    edit = rng.choice(["codon_start", "codon_start", "unparsable", "delete", "first-phase", "later-phase",
                       "extra-phase", "fewer-phases", "type"])
    if edit == "codon_start":
        qualifiers["codon_start"] = [str(rng.randint(1, 3))]
    elif edit == "unparsable":
        qualifiers["codon_start"] = [rng.choice(["x", "0", "4"])]
    elif edit == "delete":
        qualifiers.pop("codon_start", None)
    elif edit == "type":
        feature.type = "misc_feature" if feature.type == "CDS" else "CDS"
        return True
    elif not gff3:
        return False
    elif edit == "first-phase":
        qualifiers["phase"] = [str(rng.randint(0, 2)), *phases[1:]]
    elif edit == "later-phase":
        if parts < 2:
            return False
        at = rng.randint(1, parts - 1)
        qualifiers["phase"] = [*phases, *["0"] * (at + 1 - len(phases))]
        qualifiers["phase"][at] = str(rng.randint(0, 2))
    elif edit == "extra-phase":  # a phase for a part the crop does not keep
        qualifiers["phase"] = [*phases, *["0"] * (parts - len(phases)), str(rng.randint(0, 2))]
    elif len(phases) > 1:  # "fewer-phases"
        qualifiers["phase"] = phases[:rng.randint(1, len(phases) - 1)]
    else:
        return False
    if qualifiers == feature.qualifiers:
        return False
    feature.qualifiers = qualifiers
    return True


def _frame_text(qualifiers: dict[str, list[str]]) -> dict[str, list[str]]:
    return {key: qualifiers[key] for key in ("codon_start", "phase") if key in qualifiers}


def _frame_or_error(qualifiers: dict[str, list[str]]) -> object:
    try:
        return _cds_reading_frame(qualifiers)
    except ValueError as error:
        return str(error)


def _protein_or_error(feature: SeqFeature, record: SeqRecord) -> object:
    try:
        return translate_cds(feature, feature.location.extract(record.seq))
    except ValueError as error:
        return str(error)


@pytest.mark.parametrize("seed", range(4))
def test_a_frame_edit_of_a_cut_feature_replays_through_its_source(seed: int) -> None:
    """Random cut features (plus and minus strand, across the origin, past the record end; /codon_start or GFF3 phase
    lists shorter or longer than the parts), random crops (forward, reverse-complemented, across the origin), and
    random frame and type edits: the source the Session saves (``_crop_in_source``) is cut again to the edited
    feature, its type, qualifiers, frame and protein; only a frame the edit leaves without a qualifier is written as
    /codon_start=1 (D-22). No such edit saves the crop as its own bytes (OV-4295 review round 2)."""

    from gbdraw.session_request_codec import _crop_in_source

    rng = random.Random(seed)
    sequence = Seq("".join(rng.choice("ACGT") for _ in range(_ROUND_TRIP_LENGTH)))
    checked = 0
    while checked < 75:
        origin = rng.random() < 0.25
        location = _random_location(rng, "origin" if origin else rng.choice(["inside", "inside", "past-end"]))
        record = SeqRecord(sequence, id="src", name="src", annotations={"topology": "circular", "molecule_type": "DNA"})
        record.features = [
            SeqFeature(FeatureLocation(0, _ROUND_TRIP_LENGTH, 1), type="source", qualifiers={"organism": ["t"]}),
            SeqFeature(location, type="CDS" if rng.random() < 0.85 else "misc_feature",
                       qualifiers={"locus_tag": ["S1"], "product": ["s"], **_random_frame(rng, len(location.parts))}),
        ]
        if origin:
            start, end = rng.randint(_ROUND_TRIP_LENGTH - 1600, _ROUND_TRIP_LENGTH - 100), rng.randint(100, 1600)
        else:
            start = rng.randint(1, 4500)
            end = rng.randint(start + 300, _ROUND_TRIP_LENGTH)
        spec = parse_region_spec(f"src:{start}-{end}{':origin' if origin else ''}{rng.choice(['', ':rc'])}")
        crop = crop_record_to_region(record, spec, circular=True)
        [live] = [feature for feature in crop.features if feature.qualifiers.get("locus_tag") == ["S1"]] or [None]
        if live is None or not _random_frame_edit(rng, live, len(live.location.parts)):
            continue
        found = _crop_in_source(crop)
        assert found is not None, (spec.raw, location, live.qualifiers)
        recut = crop_record_to_region(found[0], spec, circular=True)
        [replay] = [feature for feature in recut.features if feature.qualifiers.get("locus_tag") == ["S1"]]
        case = (spec.raw, str(location), record.features[1].type, live.type, live.qualifiers, replay.qualifiers)
        assert replay.type == live.type, case
        assert _frame_or_error(replay.qualifiers) == _frame_or_error(live.qualifiers), case
        if live.type == "CDS":
            assert _protein_or_error(replay, recut) == _protein_or_error(live, crop), case
        expected = dict(live.qualifiers)
        if live.type == "CDS" and not _frame_text(live.qualifiers) and _frame_text(replay.qualifiers):
            expected["codon_start"] = ["1"]  # a frame without a qualifier, moved by the cut (D-22)
        assert replay.qualifiers == expected, case
        checked += 1
