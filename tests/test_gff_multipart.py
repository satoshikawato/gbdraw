from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

import pytest

from gbdraw.exceptions import ValidationError
from gbdraw.features.coordinates import get_exon_and_intron_coordinates
from gbdraw.io.genome import load_gff_fasta


def test_load_gff_fasta_preserves_fasta_record_order(tmp_path: Path) -> None:
    gff_path = tmp_path / "records.gff3"
    fasta_path = tmp_path / "records.fasta"
    gff_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "##sequence-region record_a 1 4",
                "record_a\ttest\tgene\t1\t4\t.\t+\t.\tID=gene_a",
                "##sequence-region record_b 1 4",
                "record_b\ttest\tgene\t1\t4\t.\t+\t.\tID=gene_b",
                "",
            ]
        ),
        encoding="utf-8",
    )
    fasta_path.write_text(">record_b\nCCCC\n>record_a\nAAAA\n", encoding="utf-8")

    records = load_gff_fasta(
        [str(gff_path)],
        [str(fasta_path)],
        selected_features_set={"gene"},
    )

    assert [record.id for record in records] == ["record_b", "record_a"]
    assert [str(record.seq) for record in records] == ["CCCC", "AAAA"]
    assert [record.features[0].qualifiers["ID"] for record in records] == [
        ["gene_b"],
        ["gene_a"],
    ]


def _write_two_record_gff(path: Path) -> None:
    path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "record_a\ttest\tgene\t1\t4\t.\t+\t.\tID=gene_a",
                "record_b\ttest\tgene\t1\t4\t.\t+\t.\tID=gene_b",
                "",
            ]
        ),
        encoding="utf-8",
    )


def test_load_gff_fasta_rejects_duplicate_fasta_ids(tmp_path: Path) -> None:
    # OV-1151: a repeated FASTA ID used to replace the earlier sequence silently.
    gff_path = tmp_path / "records.gff3"
    fasta_path = tmp_path / "duplicated.fasta"
    _write_two_record_gff(gff_path)
    fasta_path.write_text(
        ">record_a\nAAAA\n>record_b\nCCCC\n>record_a\nGGGG\n>record_b\nTTTT\n",
        encoding="utf-8",
    )

    with pytest.raises(ValidationError) as raised:
        load_gff_fasta([str(gff_path)], [str(fasta_path)], selected_features_set={"gene"})

    message = str(raised.value)
    assert str(fasta_path) in message
    assert "record_a, record_b" in message
    assert raised.value.diagnostic == {"code": "INPUT_INVALID", "field": "fasta", "reason": "UNIQUE_IDS"}


def test_load_gff_fasta_accepts_a_repeated_fasta_id_that_no_gff3_record_names(
    tmp_path: Path,
) -> None:
    # A FASTA sequence without GFF3 rows is not a record, so its repeats do not matter.
    gff_path = tmp_path / "records.gff3"
    fasta_path = tmp_path / "records.fasta"
    gff_path.write_text(
        "##gff-version 3\nrecord_a\ttest\tgene\t1\t4\t.\t+\t.\tID=gene_a\n",
        encoding="utf-8",
    )
    fasta_path.write_text(">record_a\nAAAA\n>contig9 x\nCC\n>contig9 y\nGG\n", encoding="utf-8")

    records = load_gff_fasta([str(gff_path)], [str(fasta_path)], selected_features_set={"gene"})

    assert [(record.id, str(record.seq)) for record in records] == [("record_a", "AAAA")]


def test_load_gff_fasta_reports_a_missing_fasta_record_as_validation(tmp_path: Path) -> None:
    gff_path = tmp_path / "records.gff3"
    fasta_path = tmp_path / "records.fasta"
    _write_two_record_gff(gff_path)
    fasta_path.write_text(">record_a\nAAAA\n", encoding="utf-8")

    with pytest.raises(ValidationError, match="^No matching FASTA record found for GFF record record_b"):
        load_gff_fasta([str(gff_path)], [str(fasta_path)], selected_features_set={"gene"})


def test_load_gff_fasta_collapses_same_id_rows_into_compound_location(
    tmp_path: Path,
) -> None:
    gff_path = tmp_path / "multipart.gff3"
    fasta_path = tmp_path / "multipart.fasta"
    gff_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "##sequence-region record1 1 30",
                "record1\ttest\tgene\t1\t20\t.\t+\t.\tID=gene1",
                "record1\ttest\tCDS\t1\t6\t.\t+\t0\tID=cds1;Parent=gene1;Note=first",
                "record1\ttest\tCDS\t11\t16\t.\t+\t2\tID=cds1;Parent=gene1;Note=second",
                "",
            ]
        ),
        encoding="utf-8",
    )
    fasta_path.write_text(">record1\nATGAAACCCCGGGTTTAAACCCGGGTTTAA\n", encoding="utf-8")

    records = load_gff_fasta(
        [str(gff_path)],
        [str(fasta_path)],
        selected_features_set={"CDS"},
    )

    assert len(records[0].features) == 1
    cds = records[0].features[0]
    assert isinstance(cds.location, CompoundLocation)
    assert [(int(part.start), int(part.end)) for part in cds.location.parts] == [
        (0, 6),
        (10, 16),
    ]
    assert cds.location.operator == "join"
    assert cds.qualifiers["ID"] == ["cds1"]
    assert cds.qualifiers["Parent"] == ["gene1"]
    assert cds.qualifiers["Note"] == ["first", "second"]
    assert cds.qualifiers["phase"] == ["0", "2"]


def test_load_gff_fasta_orders_negative_multipart_rows_in_transcription_direction(
    tmp_path: Path,
) -> None:
    gff_path = tmp_path / "negative_multipart.gff3"
    fasta_path = tmp_path / "negative_multipart.fasta"
    gff_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "##sequence-region record1 1 30",
                "record1\ttest\tgene\t1\t26\t.\t-\t.\tID=gene1",
                "record1\ttest\tCDS\t1\t6\t.\t-\t1\tID=cds1;Parent=gene1;Note=low",
                "record1\ttest\tCDS\t11\t16\t.\t-\t2\tID=cds1;Parent=gene1;Note=middle",
                "record1\ttest\tCDS\t21\t26\t.\t-\t0\tID=cds1;Parent=gene1;Note=high",
                "",
            ]
        ),
        encoding="utf-8",
    )
    fasta_path.write_text(">record1\nATGAAACCCCGGGTTTAAACCCGGGTTTAA\n", encoding="utf-8")

    records = load_gff_fasta(
        [str(gff_path)],
        [str(fasta_path)],
        selected_features_set={"CDS"},
    )

    cds = records[0].features[0]
    assert isinstance(cds.location, CompoundLocation)
    assert [(int(part.start), int(part.end)) for part in cds.location.parts] == [
        (20, 26),
        (10, 16),
        (0, 6),
    ]
    assert cds.qualifiers["phase"] == ["0", "2", "1"]
    assert cds.qualifiers["Note"] == ["high", "middle", "low"]

    drawing_parts = get_exon_and_intron_coordinates(cds.location.parts, origin_length=None)
    assert [part.kind for part in drawing_parts] == ["block", "line", "block", "line", "block"]


def test_nc_013668_gff3_orf10_matches_genbank_compound_cds(
    test_inputs_dir: Path,
) -> None:
    gff_records = load_gff_fasta(
        [str(test_inputs_dir / "NC_013668.gff3")],
        [str(test_inputs_dir / "NC_013668.fasta")],
        selected_features_set={"CDS"},
    )
    genbank_record = SeqIO.read(test_inputs_dir / "NC_013668.gb", "genbank")

    gff_cds_features = gff_records[0].features
    gff_orf10 = next(
        feature
        for feature in gff_cds_features
        if feature.qualifiers.get("locus_tag") == ["AngHV1_ORF10"]
    )
    genbank_orf10 = next(
        feature
        for feature in genbank_record.features
        if feature.type == "CDS"
        and feature.qualifiers.get("locus_tag") == ["AngHV1_ORF10"]
    )

    assert len(gff_cds_features) == 134
    assert isinstance(gff_orf10.location, CompoundLocation)
    assert len(gff_orf10.location.parts) == 5
    assert gff_orf10.location == genbank_orf10.location
    assert gff_orf10.extract(gff_records[0].seq) == genbank_orf10.extract(genbank_record.seq)


_SHARED_CHILD_ROWS = (
    "##gff-version 3",
    "ctg1\tsrc\tgene\t101\t1400\t.\t+\t.\tID=g1;Name=kinA",
    "ctg1\tsrc\tmRNA\t101\t1400\t.\t+\t.\tID=g1.t1;Parent=g1",
    "ctg1\tsrc\tmRNA\t101\t1400\t.\t+\t.\tID=g1.t2;Parent=g1",
    "ctg1\tsrc\texon\t101\t400\t.\t+\t.\tID=g1.e1;Parent=g1.t1,g1.t2",
    "ctg1\tsrc\tCDS\t101\t400\t.\t+\t0\tID=g1.cds;Parent=g1.t1,g1.t2;product=sensor kinase",
    "ctg1\tsrc\tCDS\t601\t900\t.\t+\t0\tID=g1.cds;Parent=g1.t1,g1.t2;product=sensor kinase",
    "ctg1\tsrc\tgene\t1601\t2900\t.\t-\t.\tID=g2;Name=tauB",
    "ctg1\tsrc\tmRNA\t1601\t2900\t.\t-\t.\tID=g2.t1;Parent=g2",
    "ctg1\tsrc\tmRNA\t1601\t2900\t.\t-\t.\tID=g2.t2;Parent=g2",
    "ctg1\tsrc\tCDS\t2601\t2900\t.\t-\t0\tID=g2.cds;Parent=g2.t1,g2.t2;product=transporter",
    "ctg1\tsrc\tCDS\t2101\t2400\t.\t-\t0\tID=g2.cds;Parent=g2.t1;product=transporter",
    "ctg1\tsrc\tCDS\t1601\t1900\t.\t-\t0\tID=g2.cds;Parent=g2.t2;product=transporter",
    "",
)


def _parts(feature) -> list[tuple[int, int, int]]:
    return [(int(part.start), int(part.end), part.strand) for part in feature.location.parts]


def test_gff3_rows_shared_by_two_parents_load_as_one_feature_each(tmp_path: Path) -> None:
    # OV-4799: a row naming two parents (``Parent=t1,t2``) was one object under both, so the flattened tree held it
    # twice and the source feature catalog refused the file. OV-4868: merging the rows of one ID under the second
    # parent read the join the first parent's merge had written into the shared row, so the parts were repeated, and
    # one isoform's own part was drawn in the other.
    from gbdraw.core.record_metadata import _source_feature_index
    from gbdraw.features.source import SourceFeatureCatalog
    from gbdraw.io.genome import parse_gff_fasta

    gff_path = tmp_path / "isoforms.gff3"
    fasta_path = tmp_path / "isoforms.fasta"
    gff_path.write_text("\n".join(_SHARED_CHILD_ROWS), encoding="utf-8")
    fasta_path.write_text(">ctg1\n" + "ACGT" * 800 + "\n", encoding="utf-8")

    catalogs: list[SourceFeatureCatalog] = []
    parse_gff_fasta(str(gff_path), str(fasta_path), source_feature_catalogs=catalogs)
    by_id: dict[str, list[tuple[int, list[tuple[int, int, int]]]]] = {}
    for item in catalogs[0].captured:
        by_id.setdefault(item.feature.id, []).append((item.source_feature_index, _parts(item.feature)))
    # The shared exon and the CDS whose rows all name both isoforms are one feature each; the CDS of tauB, whose
    # rows differ per isoform, is one feature per isoform, as a GenBank file of the same genes gives it.
    assert [parts for _, parts in by_id["g1.e1"]] == [[(100, 400, 1)]]
    assert [parts for _, parts in by_id["g1.cds"]] == [[(100, 400, 1), (600, 900, 1)]]
    assert [parts for _, parts in by_id["g2.cds"]] == [
        [(2600, 2900, -1), (2100, 2400, -1)],
        [(2600, 2900, -1), (1600, 1900, -1)],
    ]
    indexes = [item.source_feature_index for item in catalogs[0].captured]
    assert indexes == list(range(len(indexes)))
    names = catalogs[0].biological_feature_ids
    assert len(set(names.values())) == len(names)

    load_catalogs: list[SourceFeatureCatalog] = []
    records = load_gff_fasta(
        [str(gff_path)], [str(fasta_path)], selected_features_set={"CDS", "exon"},
        source_feature_catalogs=load_catalogs,
    )
    drawn = records[0].features
    assert [(feature.type, feature.id, _parts(feature)) for feature in drawn] == [
        ("exon", "g1.e1", [(100, 400, 1)]),
        ("CDS", "g1.cds", [(100, 400, 1), (600, 900, 1)]),
        ("CDS", "g2.cds", [(2600, 2900, -1), (2100, 2400, -1)]),
        ("CDS", "g2.cds", [(2600, 2900, -1), (1600, 1900, -1)]),
    ]
    carried = [_source_feature_index(feature) for feature in drawn]
    assert carried == [index for index, _ in by_id["g1.e1"] + by_id["g1.cds"] + by_id["g2.cds"]]
    assert set(carried) <= set(load_catalogs[0].source_hashes)


def _write_gff3(tmp_path: Path, name: str, rows: tuple[str, ...]) -> tuple[str, str]:
    gff_path = tmp_path / f"{name}.gff3"
    fasta_path = tmp_path / f"{name}.fasta"
    gff_path.write_text("\n".join(("##gff-version 3", *rows, "")), encoding="utf-8")
    fasta_path.write_text(">ctg1\n" + "ACGT" * 400 + "\n", encoding="utf-8")
    return str(gff_path), str(fasta_path)


_CDS_ROW = "ctg1\tsrc\tCDS\t101\t400\t.\t+\t0\tID=cds1;Parent={parents}"
_T1_ROW = "ctg1\tsrc\tmRNA\t101\t400\t.\t+\t.\tID=t1"


@pytest.mark.parametrize(
    "rows",
    [
        pytest.param((_CDS_ROW.format(parents="t1,t2"),), id="both-parents-absent"),
        pytest.param((_T1_ROW, _CDS_ROW.format(parents="t1,t2,t3")), id="one-parent-of-three-present"),
        pytest.param((_T1_ROW, _CDS_ROW.format(parents="t1,t1")), id="parent-named-twice"),
        pytest.param((_CDS_ROW.format(parents="t1,t1"),), id="absent-parent-named-twice"),
    ],
)
def test_gff3_row_under_absent_or_repeated_parents_is_one_feature_once(tmp_path: Path, rows: tuple[str, ...]) -> None:
    # BCBio-GFF lists a row once per absent parent at the top level, and twice under a parent named twice: each
    # level must take the row once, never join it with itself (``join(101..400,101..400)``), so the CDS reads, is
    # drawn and gives its protein as with ``Parent=t1`` alone.
    from gbdraw.analysis.protein_colinearity import extract_cds_proteins
    from gbdraw.features.source import SourceFeatureCatalog

    single_gff, single_fasta = _write_gff3(tmp_path, "single", (_CDS_ROW.format(parents="t1"),))
    single = load_gff_fasta([single_gff], [single_fasta], selected_features_set={"CDS"})
    gff_path, fasta_path = _write_gff3(tmp_path, "shared", rows)
    catalogs: list[SourceFeatureCatalog] = []
    records = load_gff_fasta([gff_path], [fasta_path], selected_features_set={"CDS"}, source_feature_catalogs=catalogs)

    assert [(feature.id, _parts(feature)) for feature in records[0].features] == [("cds1", [(100, 400, 1)])]
    assert [(item.feature.id, _parts(item.feature)) for item in catalogs[0].captured if item.feature.type == "CDS"] == [
        ("cds1", [(100, 400, 1)])
    ]
    proteins = extract_cds_proteins(records).proteins_by_record[0]
    expected = extract_cds_proteins(single).proteins_by_record[0]
    assert [protein.sequence for protein in proteins] == [protein.sequence for protein in expected]
    assert len(proteins) == 1 and proteins[0].sequence


def test_feature_types_left_out_counts_a_shared_row_once(tmp_path: Path) -> None:
    # The shared exon is one object under both isoforms (OV-4799): it is one feature left out, not two.
    from gbdraw.io.genome import feature_types_left_out, parse_gff_fasta

    gff_path, fasta_path = _write_gff3(tmp_path, "isoforms", _SHARED_CHILD_ROWS[1:-1])
    records = parse_gff_fasta(gff_path, fasta_path)
    assert dict(feature_types_left_out(records[0].features, {"CDS"})) == {"exon": 1, "gene": 2, "mRNA": 4}


def test_gff3_mrna_shared_by_two_genes_keeps_its_children_once(tmp_path: Path) -> None:
    # A transcript that names two genes is one feature, and its exon and CDS rows are read once under it.
    from gbdraw.features.source import SourceFeatureCatalog

    rows = (
        "ctg1\tsrc\tgene\t101\t900\t.\t+\t.\tID=gA",
        "ctg1\tsrc\tgene\t101\t900\t.\t+\t.\tID=gB",
        "ctg1\tsrc\tmRNA\t101\t900\t.\t+\t.\tID=t1;Parent=gA,gB",
        "ctg1\tsrc\texon\t101\t400\t.\t+\t.\tID=e1;Parent=t1",
        "ctg1\tsrc\texon\t601\t900\t.\t+\t.\tID=e2;Parent=t1",
        "ctg1\tsrc\tCDS\t101\t400\t.\t+\t0\tID=c1;Parent=t1",
        "ctg1\tsrc\tCDS\t601\t900\t.\t+\t0\tID=c1;Parent=t1",
    )
    gff_path, fasta_path = _write_gff3(tmp_path, "two-genes", rows)
    catalogs: list[SourceFeatureCatalog] = []
    records = load_gff_fasta(
        [gff_path], [fasta_path], selected_features_set={"mRNA", "exon", "CDS"}, source_feature_catalogs=catalogs
    )
    assert [(feature.type, feature.id, _parts(feature)) for feature in records[0].features] == [
        ("mRNA", "t1", [(100, 900, 1)]),
        ("exon", "e1", [(100, 400, 1)]),
        ("exon", "e2", [(600, 900, 1)]),
        ("CDS", "c1", [(100, 400, 1), (600, 900, 1)]),
    ]
    assert [item.feature.id for item in catalogs[0].captured] == ["gA", "t1", "e1", "e2", "c1", "gB"]


def _in_memory_record(features_of) -> SeqRecord:
    record = SeqRecord(Seq("ACGT" * 400), id="ctg1", annotations={"molecule_type": "DNA"})
    first = SeqFeature(FeatureLocation(100, 400, 1), type="CDS", qualifiers={"locus_tag": ["a"]})
    second = SeqFeature(FeatureLocation(600, 900, 1), type="CDS", qualifiers={"locus_tag": ["b"]})
    record.features = features_of(first, second)
    return record


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_record_listing_one_feature_object_twice_is_refused_in_both_modes(tmp_path: Path, mode: str) -> None:
    # A caller's record that lists one feature object twice (``features=[f, g, f]``, or the record BCBio-GFF's own
    # parser gives for a row whose parents are absent) is refused with a worded error, as before OV-4799; two equal
    # copies are two features and draw.
    import copy

    import gbdraw
    from BCBio import GFF

    from gbdraw.exceptions import GbdrawError

    draw = gbdraw.draw_circular if mode == "circular" else gbdraw.draw_linear
    with pytest.raises(ValidationError, match="more than once") as refused:
        draw(_in_memory_record(lambda f, g: [f, g, f]))
    assert isinstance(refused.value, GbdrawError)

    gff_path, fasta_path = _write_gff3(tmp_path, "absent", (_CDS_ROW.format(parents="t1,t2"),))
    with open(fasta_path, encoding="utf-8") as fasta:
        sequences = SeqIO.to_dict(SeqIO.parse(fasta, "fasta"))
    with open(gff_path, encoding="utf-8") as gff:
        (bcbio_record,) = GFF.parse(gff, base_dict=sequences)
    assert len(bcbio_record.features) == 2 and bcbio_record.features[0] is bcbio_record.features[1]
    with pytest.raises(ValidationError, match="more than once"):
        draw(bcbio_record)

    assert draw(_in_memory_record(lambda f, g: [f, g, copy.copy(f)])) is not None


_ISOFORM_CDS_ROW = "ctg1\tsrc\tCDS\t{start}\t{end}\t.\t+\t0\tID=c1;Parent={parents}"
_ISOFORM_ROW = "ctg1\tsrc\tmRNA\t101\t900\t.\t+\t.\tID={transcript}"


@pytest.mark.parametrize(
    ("present", "cds_rows"),
    [
        pytest.param(
            ("t1", "t2"), ((101, 400, "t1"), (101, 400, "t2")), id="one-row-per-isoform-both-absent",
        ),
        pytest.param(
            ("t1", "t2", "t3"),
            ((101, 200, "t1"), (301, 400, "t1,t2"), (501, 600, "t1,t3")),
            id="rows-of-two-absent-isoforms-beside-a-present-one",
        ),
    ],
)
def test_gff3_rows_of_one_id_under_different_absent_parents_are_not_joined(
    tmp_path: Path, present: tuple[str, ...], cds_rows: tuple[tuple[int, int, str], ...]
) -> None:
    # OV-4932: BCBio-GFF lists the only row of an absent parent at the top level. Rows of one ID listed there for
    # different absent parents belong to different features: a file cut to its CDS rows reads as the whole file
    # does, each parent with its own feature and each part once, never ``join(101..400,101..400)``.
    cds = tuple(_ISOFORM_CDS_ROW.format(start=start, end=end, parents=parents) for start, end, parents in cds_rows)
    whole_gff, whole_fasta = _write_gff3(
        tmp_path, "whole", tuple(_ISOFORM_ROW.format(transcript=transcript) for transcript in present) + cds
    )
    whole = load_gff_fasta([whole_gff], [whole_fasta], selected_features_set={"CDS"})
    kept = tuple(_ISOFORM_ROW.format(transcript=transcript) for transcript in present if transcript == "t1")
    cut_gff, cut_fasta = _write_gff3(tmp_path, "cut", (kept if len(present) == 3 else ()) + cds)
    cut = load_gff_fasta([cut_gff], [cut_fasta], selected_features_set={"CDS"})

    def read(records) -> list[tuple[str, list[tuple[int, int, int]]]]:
        return sorted((feature.id, _parts(feature)) for feature in records[0].features)

    assert read(cut) == read(whole)
    assert all(len(set(parts)) == len(parts) for _, parts in read(cut))
