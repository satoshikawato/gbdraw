from pathlib import Path

from Bio import SeqIO
from Bio.SeqFeature import CompoundLocation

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


def _rows(features) -> list[tuple[str, int, int]]:
    """Each feature and its children in preorder: (type, start, end)."""
    rows: list[tuple[str, int, int]] = []
    for feature in features:
        rows.append((feature.type, int(feature.location.start), int(feature.location.end)))
        rows.extend(_rows(getattr(feature, "sub_features", None) or ()))
    return rows


def test_parse_gff_fasta_records_hold_the_table_of_their_features(tmp_path: Path) -> None:
    """The records gbdraw's GFF3 reader gives carry its feature table, whose rows are the features in preorder."""
    from gbdraw.io.feature_table import record_feature_table
    from gbdraw.io.genome import parse_gff_fasta

    gff_path = tmp_path / "records.gff3"
    fasta_path = tmp_path / "records.fasta"
    gff_path.write_text(
        "##gff-version 3\n"
        "rec2\tt\tgene\t1\t30\t.\t+\t.\tID=g3\n"
        "rec1\tt\tgene\t1\t60\t.\t+\t.\tID=g1\n"
        "rec1\tt\tmRNA\t1\t60\t.\t+\t.\tID=m1;Parent=g1\n"
        "rec1\tt\tcds\t1\t20\t.\t+\t0\tID=c1;Parent=m1\n"
        "rec1\tt\tcds\t41\t60\t.\t+\t1\tID=c1;Parent=m1\n",
        encoding="utf-8",
    )
    fasta_path.write_text(f">rec1\n{'ATG' * 20}\n>rec2\n{'ATG' * 10}\n", encoding="utf-8")

    records = parse_gff_fasta(str(gff_path), str(fasta_path))

    assert [record.id for record in records] == ["rec1", "rec2"]
    for record in records:
        table = record_feature_table(record)
        types = [table.types[index] for index in table.type_index]
        assert len(table) == len(_rows(record.features))
        assert types == [row[0] for row in _rows(record.features)]
    assert _rows(records[0].features) == [("gene", 0, 60), ("mRNA", 0, 60), ("CDS", 0, 60)]


def test_an_attribute_column_without_key_value_pairs_is_refused_without_naming_a_library(tmp_path: Path) -> None:
    from gbdraw.exceptions import ParseError
    from gbdraw.io.genome import parse_gff_fasta

    gff_path = tmp_path / "records.gff3"
    fasta_path = tmp_path / "records.fasta"
    gff_path.write_text("##gff-version 3\nrec1\tt\tgene\t1\t50\t.\t+\t.\tID=a=b;c\n", encoding="utf-8")
    fasta_path.write_text(">rec1\n" + "A" * 60 + "\n", encoding="utf-8")

    with pytest.raises(ParseError) as refused:
        parse_gff_fasta(str(gff_path), str(fasta_path))

    assert str(refused.value) == (
        f"The GFF3 parser could not split an attribute column of {gff_path} into key=value pairs: "
        "['ID', 'a', 'b']. Separate the attributes with ';' and write each as key=value."
    )
