from __future__ import annotations

import re
from pathlib import Path

import pytest

from gbdraw.api import (
    CircularTrackTable,
    ConservationTable,
    RecordsTable,
    read_circular_track_table as api_read_circular_track_table,
    read_conservation_table as api_read_conservation_table,
    read_label_override_table,
    read_label_whitelist_table,
    read_qualifier_priority_table,
    read_records_table as api_read_records_table,
)
from gbdraw.exceptions import ValidationError
from gbdraw.io.cli_tables import (
    read_circular_track_table,
    read_comparisons_table,
    read_conservation_table,
    read_records_table,
)
from gbdraw.web_support.error_adapter import serialize_web_error


def test_public_table_readers_share_cli_models_and_validation(tmp_path: Path) -> None:
    records_path = tmp_path / "records.tsv"
    records_path.write_text("gbk\nrecord.gbk\n", encoding="utf-8")
    conservation_path = tmp_path / "conservation.tsv"
    conservation_path.write_text("blast\nhits.tsv\n", encoding="utf-8")
    tracks_path = tmp_path / "tracks.tsv"
    tracks_path.write_text("id\trenderer\nfeatures\tfeatures\n", encoding="utf-8")

    records = api_read_records_table(str(records_path))
    conservation = api_read_conservation_table(str(conservation_path))
    tracks = api_read_circular_track_table(str(tracks_path))

    assert isinstance(records, RecordsTable)
    assert isinstance(conservation, ConservationTable)
    assert isinstance(tracks, CircularTrackTable)
    assert records == read_records_table(str(records_path))
    assert conservation == read_conservation_table(str(conservation_path))
    assert tracks == read_circular_track_table(str(tracks_path))


def test_public_label_table_readers(tmp_path: Path) -> None:
    whitelist = tmp_path / "whitelist.tsv"
    whitelist.write_text("CDS\tproduct\tpolymerase\n", encoding="utf-8")
    priority = tmp_path / "priority.tsv"
    priority.write_text("CDS\tgene,product\n", encoding="utf-8")
    override = tmp_path / "override.tsv"
    override.write_text("rec1\tCDS\tgene\tpol\tpolymerase\n", encoding="utf-8")

    assert list(read_label_whitelist_table(str(whitelist)).columns) == [
        "feature_type",
        "qualifier",
        "keyword",
    ]
    assert list(read_qualifier_priority_table(str(priority)).columns) == [
        "feature_type",
        "priorities",
    ]
    assert list(read_label_override_table(str(override)).columns) == [
        "record_id",
        "feature_type",
        "qualifier",
        "value",
        "label_text",
    ]


def test_conservation_table_resolves_relative_paths(tmp_path: Path) -> None:
    blast = tmp_path / "blast.tsv"
    blast.write_text("", encoding="utf-8")
    comparison_fasta = tmp_path / "comparison.fna"
    comparison_fasta.write_text(">comparison\nACGT\n", encoding="utf-8")
    table_dir = tmp_path / "tables"
    table_dir.mkdir()
    table = table_dir / "conservation.tsv"
    table.write_text(
        "blast\tlabel\tcolor\tcomparison_sequence\n"
        "../blast.tsv\tReference A\t#E15759\t../comparison.fna\n",
        encoding="utf-8",
    )

    parsed = read_conservation_table(str(table))

    assert parsed.conservation_blast_files == [str(blast.resolve())]
    assert parsed.labels == ["Reference A"]
    assert parsed.colors == ["#E15759"]
    assert parsed.comparison_sequence_files == [(str(comparison_fasta.resolve()),)]
    assert parsed.path_dependencies[0].column == "blast"
    assert parsed.path_dependencies[0].row_index == 0
    assert parsed.path_dependencies[1].column == "comparison_sequence"


def test_conservation_table_rejects_unknown_columns(tmp_path: Path) -> None:
    table = tmp_path / "bad.tsv"
    table.write_text("blast\tcolour\nx.tsv\tred\n", encoding="utf-8")

    with pytest.raises(ValidationError, match="unknown table column 'colour'"):
        read_conservation_table(str(table))


@pytest.mark.parametrize(
    ("filename", "content", "reader"),
    [
        ("records.tsv", "gbk\na.gbk\n", read_records_table),
        ("conservation.tsv", "blast\na.tsv\n", read_conservation_table),
        ("tracks.tsv", "id\trenderer\nfeatures\tfeatures\n", read_circular_track_table),
    ],
)
def test_cli_tables_accept_utf8_bom(
    tmp_path: Path,
    filename: str,
    content: str,
    reader,
) -> None:
    table = tmp_path / filename
    table.write_text(content, encoding="utf-8-sig")

    parsed = reader(str(table))

    assert parsed.table_path == str(table)


def test_circular_track_table_defaults_first_features_row_to_axis(tmp_path: Path) -> None:
    table = tmp_path / "tracks.tsv"
    table.write_text(
        "id\trenderer\tside\tw\tparams\n"
        "features\tfeatures\t\t\t\n"
        "gc_content\tdinucleotide_content\tinside\t0.1\tnt=GC\n",
        encoding="utf-8",
    )

    parsed = read_circular_track_table(str(table))

    assert parsed.axis_index == 0
    assert parsed.slot_specs[0] == "features:features@side=overlay,lane_direction=split"
    assert parsed.slot_specs[1] == "gc_content:dinucleotide_content@w=0.1,side=inside,nt=GC"


def test_circular_track_table_rejects_duplicate_axis_rows(tmp_path: Path) -> None:
    table = tmp_path / "tracks.tsv"
    table.write_text(
        "id\trenderer\tside\n"
        "features\tfeatures\taxis\n"
        "features2\tfeatures\taxis\n",
        encoding="utf-8",
    )

    with pytest.raises(ValidationError, match="only one side=axis"):
        read_circular_track_table(str(table))


def test_circular_track_table_rejects_non_feature_axis_row(tmp_path: Path) -> None:
    table = tmp_path / "tracks.tsv"
    table.write_text("id\trenderer\tside\ngc\tdinucleotide_content\taxis\n", encoding="utf-8")

    with pytest.raises(ValidationError, match="side=axis is only supported"):
        read_circular_track_table(str(table))


def test_circular_track_table_rejects_removed_spacing_column(
    tmp_path: Path,
) -> None:
    table = tmp_path / "tracks.tsv"
    table.write_text(
        "id\trenderer\tspacing\n"
        "content\tdinucleotide_content\t4\n",
        encoding="utf-8",
    )

    with pytest.raises(ValidationError, match="unknown table column 'spacing'"):
        read_circular_track_table(str(table))


@pytest.mark.parametrize(
    "private_param",
    ["__gbdraw_legacy_spacing=4px", "_auto_compress=false"],
)
def test_fresh_circular_track_table_rejects_private_transport(
    tmp_path: Path,
    private_param: str,
) -> None:
    table = tmp_path / "tracks.tsv"
    table.write_text(
        "id\trenderer\tparams\n"
        f"content\tdinucleotide_content\t{private_param}\n",
        encoding="utf-8",
    )

    with pytest.raises(ValidationError, match="private key"):
        read_circular_track_table(str(table))


@pytest.mark.parametrize(
    "key",
    [
        "id",
        "renderer",
        "type",
        "side",
        "r",
        "radius",
        "w",
        "width",
        "spacing",
        "inner_gap_px",
        "outer_gap_px",
        "z",
        "z_index",
        "zindex",
        "enabled",
        "show",
        "visible",
        "strict",
        "compress",
        "reserve",
    ],
)
def test_circular_track_table_rejects_structural_params(
    tmp_path: Path,
    key: str,
) -> None:
    table = tmp_path / "tracks.tsv"
    table.write_text(
        f"id\trenderer\tparams\noriginal\tticks\t{key}=replacement\n",
        encoding="utf-8",
    )

    with pytest.raises(
        ValidationError,
        match=rf"{table}.*row 2, column 'params'.*{key}",
    ):
        read_circular_track_table(str(table))


@pytest.mark.parametrize("key", ["lane_direction", "lanes"])
def test_circular_track_table_rejects_feature_lane_params(
    tmp_path: Path,
    key: str,
) -> None:
    table = tmp_path / "tracks.tsv"
    table.write_text(
        f"id\trenderer\tparams\nfeatures\tfeatures\t{key}=outside\n",
        encoding="utf-8",
    )

    with pytest.raises(ValidationError, match=rf"column 'params'.*{key}"):
        read_circular_track_table(str(table))


def test_circular_track_table_accepts_renderer_specific_params(tmp_path: Path) -> None:
    table = tmp_path / "tracks.tsv"
    table.write_text(
        "id\trenderer\tside\tparams\n"
        "ticks\tticks\toutside\ttick_label_layout=tick_only\n"
        "features\tfeatures\taxis\tstack_preset=tuckin\n"
        "skew\tdinucleotide_skew\tinside\tnt=AT,positive_color=red,negative_color=blue\n",
        encoding="utf-8",
    )

    parsed = read_circular_track_table(str(table))

    assert parsed.axis_index == 1
    assert "tick_label_layout=tick_only" in parsed.slot_specs[0]
    assert "stack_preset=tuckin" in parsed.slot_specs[1]
    assert "nt=AT" in parsed.slot_specs[2]


def test_circular_track_table_runs_axis_aware_normalization(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    table = tmp_path / "tracks.tsv"
    table.write_text(
        "id\trenderer\tside\noutside\tticks\toutside\nfeatures\tfeatures\taxis\n",
        encoding="utf-8",
    )
    called: dict[str, int] = {}

    def reject_with_axis(_slots, axis_index):
        called["axis_index"] = axis_index
        raise ValueError("axis-aware failure")

    monkeypatch.setattr(
        "gbdraw.io.cli_tables.normalize_listed_circular_track_slots",
        reject_with_axis,
    )

    with pytest.raises(ValidationError, match="invalid circular track table.*axis-aware failure"):
        read_circular_track_table(str(table))
    assert called == {"axis_index": 1}


def test_records_table_sorts_by_order_and_generates_positions(tmp_path: Path) -> None:
    first = tmp_path / "a.gbk"
    second = tmp_path / "b.gbk"
    first.write_text("", encoding="utf-8")
    second.write_text("", encoding="utf-8")
    table = tmp_path / "records.tsv"
    table.write_text(
        "gbk\trecord_label\torder\trow\tcolumn\tregion\treverse_complement\n"
        "b.gbk\tB\t2\t1\t2\t200-300\t0\n"
        "a.gbk\tA\t1\t1\t1\t100-150:rc\ttrue\n",
        encoding="utf-8",
    )

    parsed = read_records_table(str(table))

    assert parsed.gbk_files == [str(first.resolve()), str(second.resolve())]
    assert parsed.record_labels == ["A", "B"]
    assert parsed.reverse_flags == [True, False]
    assert parsed.row_scoped_region_specs() == ["#1:100-150:rc", "#2:200-300"]


def test_records_table_rejects_invalid_boolean(tmp_path: Path) -> None:
    table = tmp_path / "records.tsv"
    table.write_text("gbk\treverse_complement\na.gbk\tmaybe\n", encoding="utf-8")

    with pytest.raises(ValidationError, match="expected a boolean value"):
        read_records_table(str(table))


def test_records_table_rejects_mixed_input_kinds(tmp_path: Path) -> None:
    table = tmp_path / "records.tsv"
    table.write_text(
        "gbk\tgff\tfasta\n"
        "a.gbk\t\t\n"
        "\tb.gff3\tb.fna\n",
        encoding="utf-8",
    )

    with pytest.raises(ValidationError, match="cannot mix GenBank rows"):
        read_records_table(str(table))


def test_records_table_rejects_duplicate_grid_cells(tmp_path: Path) -> None:
    table = tmp_path / "records.tsv"
    table.write_text(
        "gbk\trow\tcolumn\n"
        "a.gbk\t1\t1\n"
        "b.gbk\t1\t1\n",
        encoding="utf-8",
    )

    with pytest.raises(ValidationError, match="duplicate records table placement"):
        read_records_table(str(table))


@pytest.mark.parametrize(
    "region",
    [
        "#2:1-10",
        "record_b:1-10",
        "b.gbk:#1:1-10",
    ],
)
def test_records_table_rejects_qualified_regions(tmp_path: Path, region: str) -> None:
    table = tmp_path / "records.tsv"
    table.write_text(f"gbk\tregion\na.gbk\t{region}\n", encoding="utf-8")

    with pytest.raises(
        ValidationError,
        match=rf"{table}.*row 2, column 'region'.*must not include a record or file selector",
    ):
        read_records_table(str(table))


def test_records_table_qualifies_regions_after_order_sorting(tmp_path: Path) -> None:
    table = tmp_path / "records.tsv"
    table.write_text(
        "gbk\tregion\torder\n"
        "b.gbk\t200..300\t2\n"
        "a.gbk\t100-150:rc\t1\n",
        encoding="utf-8",
    )

    parsed = read_records_table(str(table))

    assert [Path(path).name for path in parsed.gbk_files] == ["a.gbk", "b.gbk"]
    assert parsed.row_scoped_region_specs() == ["#1:100-150:rc", "#2:200..300"]


def test_records_table_explicit_large_order_sorts_before_missing(tmp_path: Path) -> None:
    table = tmp_path / "records.tsv"
    table.write_text(
        "gbk\torder\nmissing.gbk\t\nexplicit.gbk\t1000000001\n",
        encoding="utf-8",
    )

    parsed = read_records_table(str(table))

    assert [Path(path).name for path in parsed.gbk_files] == ["explicit.gbk", "missing.gbk"]


def test_records_table_order_sort_is_stable_for_equal_and_missing_values(tmp_path: Path) -> None:
    table = tmp_path / "records.tsv"
    table.write_text(
        "gbk\torder\n"
        "equal_a.gbk\t7\n"
        "missing_a.gbk\t\n"
        "equal_b.gbk\t7\n"
        "missing_b.gbk\t\n",
        encoding="utf-8",
    )

    parsed = read_records_table(str(table))

    assert [Path(path).name for path in parsed.gbk_files] == [
        "equal_a.gbk",
        "equal_b.gbk",
        "missing_a.gbk",
        "missing_b.gbk",
    ]


@pytest.mark.parametrize("digit", ("١", "²", "３"))
def test_records_table_integer_cells_refuse_non_ascii_digits(tmp_path: Path, digit: str) -> None:
    ok = tmp_path / "ok.tsv"
    ok.write_text("gbk\trow\nrecord.gbk\t2\n", encoding="utf-8")
    assert read_records_table(str(ok)).rows[0].row == 2

    bad = tmp_path / "bad.tsv"
    bad.write_text(f"gbk\trow\nrecord.gbk\t{digit}\n", encoding="utf-8")
    with pytest.raises(ValidationError, match="expected a positive integer"):
        read_records_table(str(bad))


@pytest.mark.parametrize("digit", ("١", "²", "３", "1_0"))
def test_conservation_table_losat_gencode_refuses_non_ascii_digits(tmp_path: Path, digit: str) -> None:
    ok = tmp_path / "ok.tsv"
    ok.write_text("comparison_sequence\tlosat_gencode\nref.gb\t11\n", encoding="utf-8")
    assert read_conservation_table(str(ok), losat=True).rows[0].losat_gencode == 11

    bad = tmp_path / "bad.tsv"
    bad.write_text(f"comparison_sequence\tlosat_gencode\nref.gb\t{digit}\n", encoding="utf-8")
    with pytest.raises(ValidationError, match="must be a positive integer"):
        read_conservation_table(str(bad), losat=True)


def test_a_table_cell_over_the_csv_field_limit_is_refused_as_an_invalid_table(tmp_path: Path) -> None:
    from gbdraw.web_support.error_adapter import serialize_web_error

    table = tmp_path / "records.tsv"
    table.write_bytes(b"gbk\n" + b"a" * 131_073 + b"\n")

    with pytest.raises(ValidationError) as caught:
        read_records_table(str(table))

    assert serialize_web_error(caught.value, operation="generate", stage="request-validation")["code"] == "TABLE_INVALID"


@pytest.mark.parametrize("cell", ["a\x00b.gbk", "/a\x00b.gbk"])
def test_a_path_cell_with_a_nul_character_is_refused_as_an_invalid_table(tmp_path: Path, cell: str) -> None:
    from gbdraw.web_support.error_adapter import serialize_web_error

    table = tmp_path / "records.tsv"
    table.write_text(f"gbk\n{cell}\n", encoding="utf-8")

    with pytest.raises(ValidationError, match="NUL") as caught:
        read_records_table(str(table))

    assert serialize_web_error(caught.value, operation="generate", stage="request-validation")["code"] == "TABLE_INVALID"


@pytest.mark.parametrize("content", [b"gbk\nrecord\xff.gbk\n", None], ids=["not-utf8", "missing"])
def test_a_records_table_that_cannot_be_read_is_refused_as_unreadable(tmp_path: Path, content: bytes | None) -> None:
    table = tmp_path / "records.tsv"
    if content is not None:
        table.write_bytes(content)

    with pytest.raises(ValidationError, match=f"^Could not read records table: {re.escape(str(table))}: ") as caught:
        read_records_table(str(table))

    assert serialize_web_error(caught.value, operation="generate", stage="request-validation")["code"] == "INPUT_UNREADABLE"


def _read_conservation_with_losat(path: str) -> ConservationTable:
    return read_conservation_table(path, losat=True)


# Each refusal of the CLI table readers: (reader, table text, the Web context it carries).
_TABLE_REFUSALS = {
    "header-missing": (read_records_table, "", {}),
    "header-empty-column": (read_records_table, "\tgbk\n", {}),
    "header-duplicate-column": (read_records_table, "gbk\tgbk\n", {}),
    "header-unknown-column": (read_records_table, "gbk\tbogus\n", {}),
    "row-longer-than-header": (read_records_table, "gbk\na.gb\textra\n", {"row": 2}),
    "records-no-rows": (read_records_table, "gbk\n", {}),
    "records-gbk-with-fasta": (read_records_table, "gbk\tfasta\na.gb\tb.fa\n", {"row": 2}),
    "records-no-input": (read_records_table, "gbk\trecord_label\n\tX\n", {"row": 2}),
    "records-gff-without-fasta": (
        read_records_table, "gff\tfasta\na.gff\t\n", {"row": 2, "field": "fasta", "reason": "REQUIRED"},
    ),
    "records-mixed-kinds": (read_records_table, "gbk\tfasta\na.gb\t\n\tb.fa\n", {}),
    "records-duplicate-cell": (read_records_table, "gbk\trow\tcolumn\na\t1\t1\nb\t1\t1\n", {"row": 3}),
    "records-topology": (read_records_table, "gbk\ttopology\na\tc\n", {"row": 2}),
    "records-display-start-with-region": (
        read_records_table, "gbk\tdisplay_start\tregion\na\t8\t1-9\n", {"row": 2},
    ),
    "records-positive-integer": (
        read_records_table, "gbk\tdisplay_start\na\t0\n", {"row": 2, "reason": "POSITIVE_INTEGER"},
    ),
    "records-boolean": (
        read_records_table, "gbk\treverse_complement\na\tmaybe\n", {"row": 2, "reason": "BOOLEAN"},
    ),
    "records-region-selector": (read_records_table, "gbk\tregion\na\t#1:1-9\n", {"row": 2, "field": "region"}),
    "records-row-on-some": (read_records_table, "gbk\trow\na\t1\nb\t\n", {}),
    "records-column-without-row": (read_records_table, "gbk\tcolumn\na\t1\n", {}),
    "records-row-without-column": (read_records_table, "gbk\trow\tcolumn\na\t1\t1\nb\t2\t\n", {}),
    "comparisons-missing-columns": (read_comparisons_table, "query\n", {"reason": "FIELDS"}),
    "comparisons-no-rows": (read_comparisons_table, "query\tsubject\tblast\n", {}),
    "comparisons-required-cell": (
        read_comparisons_table, "query\tsubject\tblast\n1\t2\t\n",
        {"row": 2, "field": "blast", "reason": "REQUIRED"},
    ),
    "comparisons-missing-file": (
        read_comparisons_table, "query\tsubject\tblast\n1\t2\tmissing.tsv\n", {"row": 2, "field": "blast"},
    ),
    "comparisons-same-record": (read_comparisons_table, "query\tsubject\tblast\n1\t1\thits.tsv\n", {"row": 2}),
    "conservation-no-rows": (read_conservation_table, "blast\n", {}),
    "conservation-losat-table-without-losat": (
        read_conservation_table, "comparison_sequence\nx.fa\n", {"reason": "FIELDS"},
    ),
    "conservation-losat-without-sequence-column": (_read_conservation_with_losat, "label\nx\n", {"reason": "FIELDS"}),
    "tracks-missing-columns": (read_circular_track_table, "z\n", {"reason": "FIELDS"}),
    "tracks-no-rows": (read_circular_track_table, "id\trenderer\n", {}),
    "tracks-id-required": (
        read_circular_track_table, "id\trenderer\n\tfeatures\n", {"row": 2, "reason": "REQUIRED"},
    ),
    "tracks-renderer-required": (
        read_circular_track_table, "id\trenderer\nx\t\n", {"row": 2, "field": "renderer", "reason": "REQUIRED"},
    ),
    "tracks-two-axis-rows": (
        read_circular_track_table, "id\trenderer\tside\nf\tfeatures\taxis\ng\tfeatures\taxis\n",
        {"row": 3, "field": "side"},
    ),
    "tracks-unknown-renderer": (read_circular_track_table, "id\trenderer\nx\tbogus\n", {}),
    "tracks-side": (read_circular_track_table, "id\trenderer\tside\nx\tfeatures\tup\n", {"row": 2, "field": "side"}),
    "tracks-axis-not-features": (
        read_circular_track_table, "id\trenderer\tside\nx\tgc_content\taxis\n", {"row": 2, "field": "side"},
    ),
    "tracks-params-syntax": (read_circular_track_table, "id\trenderer\tparams\nx\tfeatures\tn\n", {"row": 2}),
    "tracks-params-private": (read_circular_track_table, "id\trenderer\tparams\nx\tfeatures\t_k=1\n", {"row": 2}),
    "tracks-params-structural": (read_circular_track_table, "id\trenderer\tparams\nx\tfeatures\tr=1\n", {"row": 2}),
}


@pytest.mark.parametrize("case", sorted(_TABLE_REFUSALS))
def test_cli_table_refusals_carry_a_table_diagnostic(tmp_path: Path, case: str) -> None:
    reader, text, context = _TABLE_REFUSALS[case]
    (tmp_path / "hits.tsv").write_text("", encoding="utf-8")
    table = tmp_path / "table.tsv"
    table.write_text(text, encoding="utf-8")

    with pytest.raises(ValidationError) as caught:
        reader(str(table))

    payload = serialize_web_error(caught.value, operation="generate", stage="request-validation")
    assert payload["code"] == "TABLE_INVALID", str(caught.value)
    assert payload["context"] == context, str(caught.value)


def test_conservation_table_without_losat_names_the_option_a_search_table_needs(tmp_path: Path) -> None:
    table = tmp_path / "conservation.tsv"
    table.write_text("comparison_sequence\tlabel\ncomparison.fna\tReference A\n", encoding="utf-8")

    with pytest.raises(ValidationError, match=r"missing required column\(s\): blast; .*--losat"):
        read_conservation_table(str(table))
