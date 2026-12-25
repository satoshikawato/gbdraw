from __future__ import annotations

import inspect
import logging
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.api.io import load_gbks as api_load_gbks
from gbdraw.api.io import load_gff_fasta as api_load_gff_fasta
from gbdraw.exceptions import ValidationError
from gbdraw.io.genome import load_gbks
from gbdraw.io.genome import load_gff_fasta


def _write_genbank(path: Path, records: list[SeqRecord]) -> None:
    for record in records:
        record.annotations["molecule_type"] = "DNA"
    SeqIO.write(records, path, "genbank")


def test_record_loader_signatures_are_mode_neutral() -> None:
    for loader in (load_gbks, load_gff_fasta, api_load_gbks, api_load_gff_fasta):
        parameters = inspect.signature(loader).parameters
        assert "mode" not in parameters
        assert "load_comparison" not in parameters


def test_load_gbks_preserves_all_records_without_topology_policy(
    tmp_path: Path,
    caplog,
) -> None:
    path = tmp_path / "records.gb"
    records = [
        SeqRecord(Seq("AAGC"), id="linear_record"),
        SeqRecord(Seq("TTAA"), id="circular_record"),
    ]
    records[0].annotations["topology"] = "linear"
    records[1].annotations["topology"] = "circular"
    _write_genbank(path, records)

    caplog.set_level(logging.WARNING, logger="gbdraw.io.genome")
    loaded = load_gbks([str(path)])

    assert [record.id for record in loaded] == ["linear_record", "circular_record"]
    assert all(
        record.annotations["gbdraw_source_file"] == str(path) for record in loaded
    )
    assert "visualize it as circular" not in caplog.text


def test_load_gbks_keeps_neutral_selector_and_reverse_controls(
    tmp_path: Path,
) -> None:
    path = tmp_path / "records.gb"
    _write_genbank(
        path,
        [
            SeqRecord(Seq("AAAA"), id="first"),
            SeqRecord(Seq("AAGC"), id="second"),
        ],
    )

    loaded = api_load_gbks(
        [str(path)],
        record_selectors=["#2"],
        reverse_flags=[True],
    )

    assert [record.id for record in loaded] == ["second"]
    assert str(loaded[0].seq) == "GCTT"
    assert loaded[0].annotations["gbdraw_coord_base"] == 4
    assert loaded[0].annotations["gbdraw_coord_step"] == -1


def _flat_file(path: Path, *, locus: str, feature_lines: str) -> Path:
    path.write_text(
        f"LOCUS       {locus}                 60 bp    DNA     linear   UNK 01-JAN-2020\n"
        "FEATURES             Location/Qualifiers\n"
        f"{feature_lines}"
        "ORIGIN\n"
        "        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt\n"
        "//\n"
    )
    return path


def test_load_gbks_lays_out_a_feature_key_line_written_with_tabs(tmp_path: Path) -> None:
    path = _flat_file(tmp_path / "tabs.gb", locus="TABKEY", feature_lines=(
        "     CDS\t\t1..30\n"
        "\t\t\t/locus_tag=\"T1\"\n"
        "\tgene\tcomplement(31..60)\n"
    ))

    features = load_gbks([str(path)])[0].features

    assert [(f.type, int(f.location.start), f.location.strand) for f in features] == [
        ("CDS", 0, 1), ("gene", 30, -1)
    ]
    assert features[0].qualifiers["locus_tag"] == ["T1"]


def test_load_gbks_names_a_file_without_a_record_among_several(tmp_path: Path) -> None:
    good = _flat_file(tmp_path / "good.gb", locus="GOOD", feature_lines="")
    text = tmp_path / "notes.txt"
    text.write_text("plain notes, not a flat file\n")

    with pytest.raises(ValidationError) as caught:
        load_gbks([str(good), str(text)])

    assert caught.value.diagnostic == {"code": "NO_RECORDS", "reason": "NOT_GENBANK"}
    assert "notes.txt is not a GenBank, DDBJ or EMBL flat file" in str(caught.value)


# A feature type is trimmed once, where gbdraw reads it, of the white space JavaScript's String.prototype.trim takes
# (U+FEFF too, not U+001F), as the Web's normalizeText trims it: the Legend keys built from the type (the type's row,
# its "other" row, a rule row's `@<type>`) are then one key on both surfaces (OV-4833, D-108).
_EDGE_SPACED_TYPES = [(" x ", "x"), ("CDS\u00a0", "CDS"), ("\ufeffrrna\u3000", "rRNA"), ("\u001fx", "\u001fx")]


def test_load_gff_fasta_reads_a_feature_type_trimmed_as_the_web_trims_it(tmp_path: Path) -> None:
    fasta = tmp_path / "edge.fasta"
    fasta.write_text(">edge\n" + "ACGT" * 100 + "\n", encoding="utf-8")
    gff = tmp_path / "edge.gff3"
    gff.write_text("##gff-version 3\n" + "".join(
        f"edge\tprobe\t{written}\t{1 + 50 * index}\t{30 + 50 * index}\t.\t+\t0\tID=f{index}\n"
        for index, (written, _) in enumerate(_EDGE_SPACED_TYPES)), encoding="utf-8")

    (record,) = load_gff_fasta([str(gff)], [str(fasta)], keep_all_features=True)

    assert [feature.type for feature in record.features] == [read for _, read in _EDGE_SPACED_TYPES]


def test_load_gbks_reads_a_feature_key_with_a_byte_order_mark_trimmed(tmp_path: Path) -> None:
    path = _flat_file(tmp_path / "bom.gb", locus="BOMKEY", feature_lines="     CDS\ufeff            1..30\n")

    assert [feature.type for feature in load_gbks([str(path)])[0].features] == ["CDS"]


def test_cli_feature_types_are_trimmed_as_a_read_feature_type_is() -> None:
    from gbdraw import circular
    from gbdraw.api.options import CircularDiagramOptions
    from gbdraw.cli_utils.diagram_run import mode_option_fields

    args = circular._get_args(["--gbk", "a.gb", "-k", "CDS, tRNA, x ,\ufeffrRNA"])
    selected = mode_option_fields(args, feature_shapes={}, depth_tracks=None)["selected_features_set"]

    assert CircularDiagramOptions(selected_features_set=selected).selected_features_set == ("CDS", "tRNA", "x", "rRNA")


def test_a_python_or_session_feature_type_selection_is_trimmed_as_a_read_feature_type_is() -> None:
    from gbdraw.api.options import LinearDiagramOptions

    kept = ["CDS", "tRNA"]
    assert LinearDiagramOptions(selected_features_set=kept).selected_features_set is kept
    assert LinearDiagramOptions(selected_features_set=[" x ", "CDS\u00a0"]).selected_features_set == ["x", "CDS"]
    with pytest.raises(ValidationError, match="non-empty strings"):
        LinearDiagramOptions(selected_features_set=["CDS", "\ufeff"])
