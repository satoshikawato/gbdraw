from __future__ import annotations

import json
import re
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from svgwrite import Drawing

import gbdraw
from gbdraw.api.input_summary import InputSummary
import gbdraw.circular as circular_cli_module
import gbdraw.linear as linear_cli_module
import gbdraw.api.request_render as request_render_module
from gbdraw.api.record_planning import resolve_record_inputs
from gbdraw.api.requests import LinearDiagramRequest
from gbdraw.core.sequence import check_feature_presence
from gbdraw.exceptions import InputFileError, ParseError, ValidationError
from gbdraw.features.colors import (
    build_default_color_map,
    compute_feature_hash,
    precompute_used_color_rules,
    preprocess_color_tables,
    rule_selector_id,
)
from gbdraw.features.factory import create_feature_dict, create_feature_layers
from gbdraw.features.visibility import (
    compile_feature_visibility_rules,
    read_feature_visibility_file,
    resolve_candidate_feature_types,
    should_include_feature_in_analysis,
    should_render_feature,
)
from gbdraw.analysis.protein_colinearity import extract_cds_proteins
from gbdraw.io.colors import load_default_colors
from gbdraw.legend.table import prepare_legend_table
from gbdraw.labels.filtering import preprocess_label_filtering
from gbdraw.web_support.feature_metadata import (
    extract_features_from_genbank_json,
    extract_features_from_gff_fasta_payload,
)
from tests.utils.feature_fixtures import (
    make_origin_spanning_feature_object as _make_origin_spanning_feature_object,
    make_origin_spanning_seq_feature as _make_origin_spanning_seq_feature,
)


def _visibility_df(rows: list[list[str]]) -> pd.DataFrame:
    return pd.DataFrame(
        rows,
        columns=["record_id", "feature_type", "qualifier", "value", "action"],
    )


def _make_record() -> SeqRecord:
    record = SeqRecord(Seq("A" * 500), id="rec1")
    record.features = [
        SeqFeature(
            FeatureLocation(10, 90, strand=1),
            type="CDS",
            qualifiers={
                "gene": ["geneA"],
                "product": ["enzyme alpha"],
                "note": ["core enzyme"],
                "translation": ["MKK"],
            },
        ),
        SeqFeature(
            FeatureLocation(150, 210, strand=1),
            type="misc_feature",
            qualifiers={
                "gene": ["insA"],
                "note": ["transposase island"],
            },
        ),
    ]
    return record


def _base_label_filtering() -> dict[str, Any]:
    return {
        "blacklist_keywords": [],
        "whitelist_df": None,
        "qualifier_priority_df": None,
    }


def _legend_config_stubs(
    default_colors: pd.DataFrame,
    color_table: pd.DataFrame | None = None,
) -> tuple[SimpleNamespace, SimpleNamespace, SimpleNamespace]:
    gc_config = SimpleNamespace(
        show_gc=False,
        stroke_color="#000000",
        stroke_width=1.0,
        high_fill_color="#aaaaaa",
        low_fill_color="#bbbbbb",
        dinucleotide="GC",
    )
    skew_config = SimpleNamespace(
        show_skew=False,
        high_fill_color="#cccccc",
        low_fill_color="#dddddd",
        stroke_color="#000000",
        stroke_width=1.0,
    )
    feature_config = SimpleNamespace(
        color_table=color_table,
        default_colors=default_colors,
        default_color_map=build_default_color_map(default_colors),
        block_stroke_color="#111111",
        block_stroke_width=0.5,
    )
    return gc_config, skew_config, feature_config


def test_read_feature_visibility_file_ok(tmp_path: Path) -> None:
    table = tmp_path / "feature_visibility.tsv"
    table.write_text(
        "# record_id\tfeature_type\tqualifier\tvalue\taction\n"
        "rec1\tCDS\tgene\t^geneA$\toff\n"
        "*\tmisc_feature\tnote\ttransposase\tshow\n",
        encoding="utf-8",
    )

    df = read_feature_visibility_file(str(table))
    assert df is not None
    assert list(df.columns) == ["record_id", "feature_type", "qualifier", "value", "action"]
    assert len(df) == 2
    assert df.iloc[0]["record_id"] == "rec1"
    assert df.iloc[1]["action"] == "show"


def test_read_feature_visibility_file_missing_columns_raises_validation_error(tmp_path: Path) -> None:
    table = tmp_path / "feature_visibility_missing.tsv"
    table.write_text("rec1\tCDS\tgene\t^geneA$\n", encoding="utf-8")
    with pytest.raises(ValidationError):
        read_feature_visibility_file(str(table))


def test_read_feature_visibility_file_extra_columns_raises_parse_error(tmp_path: Path) -> None:
    table = tmp_path / "feature_visibility_extra.tsv"
    table.write_text("rec1\tCDS\tgene\t^geneA$\toff\textra\n", encoding="utf-8")
    with pytest.raises(ParseError):
        read_feature_visibility_file(str(table))


def test_read_feature_visibility_file_not_found_raises_input_file_error() -> None:
    with pytest.raises(InputFileError):
        read_feature_visibility_file("tests/test_inputs/does_not_exist.feature_table.tsv")


def test_read_feature_visibility_file_not_utf8_is_refused_as_unreadable(tmp_path: Path) -> None:
    from gbdraw.web_support.error_adapter import serialize_web_error

    table = tmp_path / "feature_visibility.tsv"
    table.write_bytes(b"rec1\tCDS\tgene\t^gene\xff$\toff\n")
    with pytest.raises(ParseError, match=f"^Table {re.escape(str(table))} could not be read:") as caught:
        read_feature_visibility_file(str(table))
    assert serialize_web_error(caught.value, operation="generate", stage="request-validation")["code"] == "INPUT_UNREADABLE"


def test_compile_feature_visibility_rules_skips_header_and_normalizes_actions() -> None:
    df = _visibility_df(
        [
            ["record_id", "feature_type", "qualifier", "value", "action"],
            ["*", "*", "gene", "^geneA$", "ON"],
            ["*", "*", "note", "transposase", "hide"],
            ["*", "*", "product", "^enzyme alpha$", "exclude_matching"],
        ]
    )
    rules = compile_feature_visibility_rules(df)
    assert rules is not None
    assert len(rules) == 3
    assert rules[0]["action"] == "show"
    assert rules[1]["action"] == "off"
    assert rules[2]["action"] == "exclude_matching"


def test_compile_feature_visibility_rules_warns_for_deprecated_suppress() -> None:
    df = _visibility_df([["*", "*", "note", "transposase", "suppress"]])

    with pytest.warns(DeprecationWarning, match="suppress.*deprecated"):
        rules = compile_feature_visibility_rules(df)

    assert rules is not None
    assert rules[0]["action"] == "exclude_matching"


def test_compile_feature_visibility_rules_invalid_regex_raises_parse_error() -> None:
    df = _visibility_df([["*", "*", "gene", "([", "show"]])
    with pytest.raises(ParseError):
        compile_feature_visibility_rules(df)


def test_compile_feature_visibility_rules_invalid_action_raises_validation_error() -> None:
    df = _visibility_df([["*", "*", "gene", "^geneA$", "maybe"]])
    with pytest.raises(ValidationError):
        compile_feature_visibility_rules(df)


def test_compile_feature_visibility_rules_rejects_bare_exclude() -> None:
    df = _visibility_df([["*", "*", "gene", "^geneA$", "exclude"]])
    with pytest.raises(ValidationError):
        compile_feature_visibility_rules(df)


@pytest.mark.parametrize(
    ("qualifier", "value_pattern"),
    [
        ("hash", "^f[0-9a-f]{8}$"),
        ("location", "^10\\.\\.90$"),
        ("record_location", "^rec1:10\\.\\.90:\\+$"),
        ("gene", "^geneA$"),
    ],
)
def test_should_render_feature_matches_supported_qualifiers(
    qualifier: str, value_pattern: str
) -> None:
    record = _make_record()
    feature = record.features[0]
    if qualifier == "hash":
        feature_hash = compute_feature_hash(feature, record_id=record.id)
        value_pattern = f"^{feature_hash}$"
    rules = compile_feature_visibility_rules(
        _visibility_df([["*", "*", qualifier, value_pattern, "off"]])
    )

    assert (
        should_render_feature(
            feature,
            selected_features_set=["CDS"],
            feature_visibility_rules=rules,
            record_id=record.id,
            instance=None,
        )
        is False
    )


def test_should_render_feature_first_match_wins() -> None:
    record = _make_record()
    feature = record.features[0]
    rules_off_first = compile_feature_visibility_rules(
        _visibility_df(
            [
                ["*", "CDS", "gene", "^geneA$", "off"],
                ["*", "CDS", "gene", "^geneA$", "show"],
            ]
        )
    )
    rules_show_first = compile_feature_visibility_rules(
        _visibility_df(
            [
                ["*", "CDS", "gene", "^geneA$", "show"],
                ["*", "CDS", "gene", "^geneA$", "off"],
            ]
        )
    )

    assert (
        should_render_feature(
            feature,
            selected_features_set=["CDS"],
            feature_visibility_rules=rules_off_first,
            record_id=record.id,
            instance=None,
        )
        is False
    )
    assert (
        should_render_feature(
            feature,
            selected_features_set=["CDS"],
            feature_visibility_rules=rules_show_first,
            record_id=record.id,
            instance=None,
        )
        is True
    )


def test_should_render_feature_exclude_matching_preserves_base_drawing_decision() -> None:
    record = _make_record()
    feature = record.features[0]
    rules = compile_feature_visibility_rules(
        _visibility_df([["*", "CDS", "gene", "^geneA$", "exclude_matching"]])
    )

    assert (
        should_render_feature(
            feature,
            selected_features_set=["CDS"],
            feature_visibility_rules=rules,
            record_id=record.id,
            instance=None,
        )
        is True
    )
    assert (
        should_render_feature(
            feature,
            selected_features_set=["tRNA"],
            feature_visibility_rules=rules,
            record_id=record.id,
            instance=None,
        )
        is False
    )


def test_should_include_feature_in_analysis_off_and_exclude_matching_exclude() -> None:
    record = _make_record()
    feature = record.features[0]
    show_rules = compile_feature_visibility_rules(
        _visibility_df([["*", "CDS", "gene", "^geneA$", "show"]])
    )
    off_rules = compile_feature_visibility_rules(
        _visibility_df([["*", "CDS", "gene", "^geneA$", "off"]])
    )
    exclude_rules = compile_feature_visibility_rules(
        _visibility_df([["*", "CDS", "gene", "^geneA$", "exclude_matching"]])
    )

    assert should_include_feature_in_analysis(
        feature,
        show_rules,
        record_id=record.id,
    )
    assert not should_include_feature_in_analysis(
        feature,
        off_rules,
        record_id=record.id,
    )
    assert not should_include_feature_in_analysis(
        feature,
        exclude_rules,
        record_id=record.id,
    )


def test_should_include_feature_in_analysis_first_match_wins() -> None:
    record = _make_record()
    feature = record.features[0]
    rules_off_first = compile_feature_visibility_rules(
        _visibility_df(
            [
                ["*", "CDS", "gene", "^geneA$", "off"],
                ["*", "CDS", "gene", "^geneA$", "show"],
            ]
        )
    )
    rules_show_first = compile_feature_visibility_rules(
        _visibility_df(
            [
                ["*", "CDS", "gene", "^geneA$", "show"],
                ["*", "CDS", "gene", "^geneA$", "off"],
            ]
        )
    )

    assert not should_include_feature_in_analysis(
        feature,
        rules_off_first,
        record_id=record.id,
    )
    assert should_include_feature_in_analysis(
        feature,
        rules_show_first,
        record_id=record.id,
    )


def test_should_render_feature_feature_object_origin_spanning_hash_rule_matches() -> None:
    feature_object = _make_origin_spanning_feature_object(record_id="rec1")
    feature_hash = compute_feature_hash(_make_origin_spanning_seq_feature(), record_id="rec1")
    # The factory stores each FeatureObject's source hash (OV-401).
    feature_object.feature_hash = feature_hash
    rules = compile_feature_visibility_rules(
        _visibility_df([["*", "*", "hash", f"^{feature_hash}$", "off"]])
    )

    assert (
        should_render_feature(
            feature_object,
            selected_features_set=["D-loop"],
            feature_visibility_rules=rules,
            record_id="rec1",
            instance=None,
        )
        is False
    )


def test_should_render_feature_feature_object_origin_spanning_record_location_rule_matches() -> None:
    feature_object = _make_origin_spanning_feature_object(record_id="rec1")
    rules = compile_feature_visibility_rules(
        _visibility_df([["*", "*", "record_location", "^rec1:0..16569:-$", "show"]])
    )

    assert (
        should_render_feature(
            feature_object,
            selected_features_set=["CDS"],
            feature_visibility_rules=rules,
            record_id="rec1",
            instance=None,
        )
        is True
    )


def test_create_feature_dict_applies_show_and_off_overrides() -> None:
    record = _make_record()
    default_colors_df = load_default_colors("", "default")
    color_table, default_colors = preprocess_color_tables(None, default_colors_df)
    label_filtering = preprocess_label_filtering(_base_label_filtering())
    rules = compile_feature_visibility_rules(
        _visibility_df(
            [
                ["*", "CDS", "gene", "^geneA$", "off"],
                ["*", "misc_feature", "note", "transposase", "show"],
            ]
        )
    )

    feature_dict = create_feature_dict(
        record,
        color_table,
        ["CDS"],
        default_colors,
        separate_strands=False,
        resolve_overlaps=False,
        label_filtering=label_filtering,
        feature_visibility_rules=rules,
    )

    rendered_types = {obj.feature_type for obj in feature_dict.values()}
    assert rendered_types == {"misc_feature"}


def test_legend_presence_and_color_usage_follow_visibility_rules() -> None:
    record = _make_record()
    default_colors_df = load_default_colors("", "default")
    color_map, default_color_map = preprocess_color_tables(None, default_colors_df)
    rules = compile_feature_visibility_rules(
        _visibility_df(
            [
                ["*", "CDS", "gene", "^geneA$", "off"],
                ["*", "misc_feature", "note", "transposase", "show"],
            ]
        )
    )

    features_present = check_feature_presence(
        record,
        ["CDS"],
        feature_visibility_rules=rules,
    )
    used_rules, default_used_features = precompute_used_color_rules(
        record,
        color_map,
        default_color_map,
        {"CDS"},
        feature_visibility_rules=rules,
    )

    assert "CDS" not in features_present
    assert "misc_feature" in features_present
    assert "CDS" not in default_used_features
    assert "misc_feature" in default_used_features
    assert used_rules == set()


def test_specific_color_rule_draws_matching_feature_outside_selected_types() -> None:
    record = _make_record()
    default_colors_df = load_default_colors("", "default")
    color_table_df = pd.DataFrame(
        [["misc_feature", "note", "transposase", "#ff00aa", "Insertion"]],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )
    color_map, default_color_map = preprocess_color_tables(color_table_df, default_colors_df)
    label_filtering = preprocess_label_filtering(_base_label_filtering())

    feature_dict = create_feature_dict(
        record,
        color_map,
        ["tRNA"],
        default_color_map,
        separate_strands=False,
        resolve_overlaps=False,
        label_filtering=label_filtering,
    )

    rendered_types = {obj.feature_type for obj in feature_dict.values()}
    assert rendered_types == {"misc_feature"}
    assert [obj.color for obj in feature_dict.values()] == ["#ff00aa"]


def test_specific_color_rule_can_reveal_unselected_underlay_with_resolved_color() -> None:
    record = _make_record()
    default_colors_df = load_default_colors("", "default")
    color_table_df = pd.DataFrame(
        [["misc_feature", "note", "transposase", "#ff00aa", "Insertion"]],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )
    color_map, default_color_map = preprocess_color_tables(color_table_df, default_colors_df)
    label_filtering = preprocess_label_filtering(_base_label_filtering())

    result = create_feature_layers(
        record,
        color_map,
        ["tRNA"],
        default_color_map,
        separate_strands=False,
        resolve_overlaps=False,
        label_filtering=label_filtering,
        feature_shapes={"misc_feature": "underlay"},
    )

    assert result.foreground_features == {}
    assert [feature.feature_type for feature in result.underlay_features] == [
        "misc_feature"
    ]
    assert result.underlay_features[0].color == "#ff00aa"


def test_extract_cds_proteins_off_and_exclude_matching_remove_cds() -> None:
    record = _make_record()
    off_rules = compile_feature_visibility_rules(
        _visibility_df([["*", "CDS", "gene", "^geneA$", "off"]])
    )
    exclude_rules = compile_feature_visibility_rules(
        _visibility_df([["*", "CDS", "gene", "^geneA$", "exclude_matching"]])
    )

    hidden = extract_cds_proteins([record], feature_visibility_rules=off_rules)
    excluded = extract_cds_proteins([record], feature_visibility_rules=exclude_rules)

    assert hidden.proteins_by_record[0] == []
    assert excluded.proteins_by_record[0] == []


def test_extract_features_from_genbank_json_applies_visibility_table(
    tmp_path: Path,
) -> None:
    record = _make_record()
    record.annotations["molecule_type"] = "DNA"
    gb_path = tmp_path / "input.gb"
    SeqIO.write(record, gb_path, "genbank")

    off_table = tmp_path / "off.tsv"
    off_table.write_text("*\tCDS\tgene\t^geneA$\toff\n", encoding="utf-8")
    exclude_table = tmp_path / "exclude.tsv"
    exclude_table.write_text(
        "*\tCDS\tgene\t^geneA$\texclude_matching\n",
        encoding="utf-8",
    )

    hidden = json.loads(
        extract_features_from_genbank_json(
            gb_path,
            selected_features=["CDS"],
            feature_visibility_table_path=off_table,
        )
    )
    excluded = json.loads(
        extract_features_from_genbank_json(
            gb_path,
            selected_features=["CDS"],
            feature_visibility_table_path=exclude_table,
        )
    )

    assert hidden["features"] == []
    assert [feature["gene"] for feature in excluded["features"]] == ["geneA"]


def test_resolve_candidate_feature_types_uses_concrete_table_types() -> None:
    color_table_df = pd.DataFrame(
        [["misc_feature", "note", "transposase", "#ff00aa", "Insertion"]],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )
    feature_table_df = _visibility_df([["*", "repeat_region", "note", "repeat", "show"]])

    candidate_types, keep_all = resolve_candidate_feature_types(
        ["CDS"],
        color_table=color_table_df,
        feature_visibility_table=feature_table_df,
    )

    assert keep_all is False
    assert candidate_types == {"CDS", "misc_feature", "repeat_region"}


def test_resolve_candidate_feature_types_trims_a_type_as_a_read_feature_type_is() -> None:
    """A GFF3 candidate type is trimmed as the readers trim a feature type (``feature_type_text``: U+FEFF, not U+001F),
    so the candidates name the types the features are read with (OV-4833)."""
    color_table_df = pd.DataFrame(
        [["\ufeffmisc_feature ", "note", "transposase", "#ff00aa", "Insertion"]],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )

    candidate_types, keep_all = resolve_candidate_feature_types(["\u001fx", "CDS"], color_table=color_table_df)

    assert keep_all is False
    assert candidate_types == {"\u001fx", "CDS", "misc_feature"}


def test_resolve_candidate_feature_types_wildcard_requests_all_features() -> None:
    color_table_df = pd.DataFrame(
        [["*", "note", "transposase", "#ff00aa", "Insertion"]],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )

    candidate_types, keep_all = resolve_candidate_feature_types(
        ["CDS"],
        color_table=color_table_df,
    )

    assert keep_all is True
    assert candidate_types == {"CDS"}


_NESTED_GFF3 = "\n".join(
    [
        "##gff-version 3",
        "##sequence-region nested 1 240",
        "nested\ttest\tgene\t1\t90\t.\t+\t.\tID=gene1;locus_tag=g1",
        "nested\ttest\tCDS\t1\t90\t.\t+\t0\tID=cds1;Parent=gene1;locus_tag=g1;product=alpha protein",
        "nested\ttest\tgene\t121\t210\t.\t-\t.\tID=gene2;locus_tag=g2",
        "nested\ttest\tCDS\t121\t210\t.\t-\t0\tID=cds2;Parent=gene2;locus_tag=g2;product=hypothetical protein",
        "",
    ]
)


def _write_nested_gff3(tmp_path: Path) -> tuple[Path, Path]:
    gff_path = tmp_path / "nested.gff3"
    fasta_path = tmp_path / "nested.fasta"
    gff_path.write_text(_NESTED_GFF3, encoding="utf-8")
    fasta_path.write_text(">nested\n" + "ACGT" * 60 + "\n", encoding="utf-8")
    return gff_path, fasta_path


def _drawn_feature_ids(svg: str) -> set[str]:
    return set(re.findall(r'data-gbdraw-feature-id="([^"]+)"', svg))


def _gff_popup_catalog(gff_path: Path, fasta_path: Path) -> list[dict[str, Any]]:
    payload = extract_features_from_gff_fasta_payload(
        gff_path, fasta_path, include_biological_features=True
    )
    return payload["biological_features"]


@pytest.mark.parametrize(
    ("option", "row", "drawn_products"),
    [
        pytest.param(
            "--feature_visibility_table", "*\t*\tproduct\t^alpha protein$\toff",
            {"hypothetical protein"}, id="any-type-off-row",
        ),
        pytest.param(
            "--feature_visibility_table", "*\t*\tproduct\t.*\tshow",
            {"alpha protein", "hypothetical protein"}, id="any-type-show-row",
        ),
        pytest.param(
            "-t", "*\tproduct\thypothetical\t#ff0000\thypothetical",
            {"alpha protein", "hypothetical protein"}, id="any-type-color-row",
        ),
    ],
)
def test_gff_any_type_table_row_keeps_parent_linked_cds(
    tmp_path: Path, option: str, row: str, drawn_products: set[str]
) -> None:
    """A table row for every feature type draws the CDS the popup lists (OV-15)."""
    gff_path, fasta_path = _write_nested_gff3(tmp_path)
    table_path = tmp_path / "table.tsv"
    table_path.write_text(row + "\n", encoding="utf-8")

    circular_cli_module.circular_main(
        ["--gff", str(gff_path), "--fasta", str(fasta_path), option, str(table_path),
         "-f", "svg", "-o", str(tmp_path / "out")]
    )

    cds_ids = {
        feature["product"]: feature["svg_id"]
        for feature in _gff_popup_catalog(gff_path, fasta_path)
        if feature["type"] == "CDS"
    }
    drawn = _drawn_feature_ids((tmp_path / "out.svg").read_text(encoding="utf-8"))
    assert drawn == {cds_ids[product] for product in drawn_products}


def test_read_gff_without_feature_filter_draws_parent_linked_cds(tmp_path: Path) -> None:
    gff_path, fasta_path = _write_nested_gff3(tmp_path)

    svg = gbdraw.draw_circular(gbdraw.read_gff(gff_path, fasta_path)).to_svg()

    assert _drawn_feature_ids(svg) == {
        feature["svg_id"]
        for feature in _gff_popup_catalog(gff_path, fasta_path)
        if feature["type"] == "CDS"
    }


def test_gff_popup_catalog_lists_nested_features_once_in_source_order(tmp_path: Path) -> None:
    gff_path, fasta_path = _write_nested_gff3(tmp_path)

    catalog = _gff_popup_catalog(gff_path, fasta_path)

    assert [(feature["type"], feature["feature_index"]) for feature in catalog] == [
        ("gene", 0), ("CDS", 1), ("gene", 2), ("CDS", 3),
    ]


@pytest.mark.parametrize(
    ("feature_type", "rule_value", "expected"),
    [
        pytest.param("CDS", None, {"CDS": "#d3d3d3"}, id="L-C1-default-CDS"),
        pytest.param(
            "CDS", "^geneA$",
            {rule_selector_id("CDS", "gene", "^geneA$"): "#b56576", "other proteins": "#d3d3d3"},
            id="L-C2-matched-CDS-and-remainder",
        ),
        pytest.param("CDS", "^absent$", {"CDS": "#d3d3d3"}, id="L-C3-unused-rule"),
        pytest.param(
            "gene", "^geneA$",
            {rule_selector_id("gene", "gene", "^geneA$"): "#b56576", "other genes": "#d3d3d3"},
            id="non-CDS-control",
        ),
    ],
)
def test_legend_partition_tracks_actual_rule_membership(
    feature_type: str, rule_value: str | None, expected: dict[str, str],
) -> None:
    # Recompute membership from biological features, as the renderer does.
    record = SeqRecord(Seq("A" * 300), id="legend-contract")
    record.features = [
        SeqFeature(FeatureLocation(10, 90), type=feature_type, qualifiers={"gene": ["geneA"]}),
        SeqFeature(FeatureLocation(150, 240), type=feature_type, qualifiers={"gene": ["geneB"]}),
    ]
    defaults = pd.DataFrame([["default", "#d3d3d3"]], columns=["feature_type", "color"])
    rules = pd.DataFrame(
        [] if rule_value is None else [[feature_type, "gene", rule_value, "#b56576", "Specific A"]],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )

    def regenerate(color_table: pd.DataFrame) -> dict[str, str]:
        color_map, default_map = preprocess_color_tables(color_table, defaults)
        used, remainder = precompute_used_color_rules(
            record, color_map, default_map, {feature_type},
        )
        legend = prepare_legend_table(
            *_legend_config_stubs(defaults, color_table),
            [feature_type], used_color_rules=used, default_used_features=remainder,
            show_gc=False, show_skew=False, show_depth=False,
        )
        return {key: entry["fill"] for key, entry in legend.items()}

    assert regenerate(rules) == expected
    # L-C4: removing the specific rule and regenerating restores the plain caption.
    assert regenerate(rules.iloc[0:0]) == {feature_type: "#d3d3d3"}
    # Restoring the rule recomputes the same semantic partition.
    assert regenerate(rules) == expected


# The Legend row id of the rule "Gene A" of the two tests below (its selector id; caption and color are no part of it).
GENE_A_ROW = rule_selector_id("gene", "hash", "^fgene1234$")


def test_prepare_legend_table_falls_back_to_default_color_for_gene_other_entry() -> None:
    default_colors = pd.DataFrame([["default", "#d3d3d3"]], columns=["feature_type", "color"])
    color_table = pd.DataFrame(
        [["gene", "hash", "^fgene1234$", "#b56576", "Gene A"]],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )
    gc_config, skew_config, feature_config = _legend_config_stubs(default_colors, color_table)

    legend_table = prepare_legend_table(
        gc_config,
        skew_config,
        feature_config,
        ["gene"],
        used_color_rules={("gene", GENE_A_ROW)},
        default_used_features={"gene"},
        show_gc=False,
        show_skew=False,
        show_depth=False,
    )

    assert legend_table[GENE_A_ROW]["fill"] == "#b56576"
    assert legend_table["other genes"]["fill"] == "#d3d3d3"


def test_prepare_legend_table_skips_gene_other_entry_without_default_usage() -> None:
    default_colors = pd.DataFrame([["default", "#d3d3d3"]], columns=["feature_type", "color"])
    color_table = pd.DataFrame(
        [["gene", "hash", "^fgene1234$", "#b56576", "Gene A"]],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )
    gc_config, skew_config, feature_config = _legend_config_stubs(default_colors, color_table)

    legend_table = prepare_legend_table(
        gc_config,
        skew_config,
        feature_config,
        ["gene"],
        used_color_rules={("gene", GENE_A_ROW)},
        default_used_features=set(),
        show_gc=False,
        show_skew=False,
        show_depth=False,
    )

    assert legend_table[GENE_A_ROW]["fill"] == "#b56576"
    assert "other genes" not in legend_table


def test_prepare_legend_table_plain_gene_entry_uses_default_fallback_color() -> None:
    default_colors = pd.DataFrame([["default", "#d3d3d3"]], columns=["feature_type", "color"])
    gc_config, skew_config, feature_config = _legend_config_stubs(default_colors, None)

    legend_table = prepare_legend_table(
        gc_config,
        skew_config,
        feature_config,
        ["gene"],
        used_color_rules=set(),
        default_used_features={"gene"},
        show_gc=False,
        show_skew=False,
        show_depth=False,
    )

    assert legend_table["gene"]["fill"] == "#d3d3d3"


def test_circular_cli_feature_visibility_table_is_forwarded(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    record = _make_record()
    feature_table_df = _visibility_df([["*", "*", "gene", "^geneA$", "off"]])
    captured: dict[str, Any] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda *_args, **_kwargs: [record])
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(
        request_render_module,
        "read_feature_visibility_file",
        lambda _path: feature_table_df,
    )

    def fake_assemble(*_args, **kwargs):
        captured["feature_visibility_table"] = (
            kwargs["options"].feature_visibility_table
        )
        return Drawing(filename=str(tmp_path / "dummy.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_assemble)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--feature_visibility_table",
            "feature_table.tsv",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert captured["feature_visibility_table"] is feature_table_df


def test_linear_cli_feature_visibility_table_is_forwarded(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    record = _make_record()
    feature_table_df = _visibility_df([["*", "*", "gene", "^geneA$", "off"]])
    captured: dict[str, Any] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", lambda *_args, **_kwargs: [record])
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(
        request_render_module,
        "read_feature_visibility_file",
        lambda _path: feature_table_df,
    )

    def fake_render(canonical_request, **_kwargs):
        resolved = request_render_module.resolve_request(canonical_request)
        captured["canonical_request"] = resolved
        return SimpleNamespace(
            drawing=Drawing(filename=str(tmp_path / "dummy.svg")),
            interactive_context=None,
            records=tuple(item.source.record for item in resolved.records),
            losat_cache_entries=(),
            losat_derived_cache_entries=(),
            protein_identity_manifest=None,
            annotation_warnings=(),
            feature_identity_notices=(),
            input_summary=InputSummary(()),
            linear_metadata=None,
            request=resolved,
        )

    monkeypatch.setattr(linear_cli_module, "render_request", fake_render)

    linear_cli_module.linear_main(
        [
            "--gbk",
            "dummy.gb",
            "--feature_visibility_table",
            "feature_table.tsv",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    canonical_request = captured["canonical_request"]
    assert isinstance(canonical_request, LinearDiagramRequest)
    assert canonical_request.options.feature_visibility_table is feature_table_df


def _capture_gff_candidate_features(
    monkeypatch: pytest.MonkeyPatch, record: SeqRecord, captured: dict[str, Any],
) -> None:
    """Serve ``record`` as the parsed GFF3 and note the types the request keeps from it."""

    def fake_parse_gff_fasta(*args, **kwargs):
        from gbdraw.features.source import capture_source_features
        for feature in record.features:
            feature.sub_features = []  # as BCBio leaves a feature without children
        kwargs["source_feature_catalogs"].append(capture_source_features(record))
        return [record]

    def spy_resolve_record_inputs(*args, **kwargs):
        captured["selected_features_set"] = set(kwargs["gff_candidate_features"])
        captured["keep_all_features"] = kwargs["gff_keep_all_features"]
        return resolve_record_inputs(*args, **kwargs)

    monkeypatch.setattr(request_render_module, "parse_gff_fasta", fake_parse_gff_fasta)
    monkeypatch.setattr(request_render_module, "resolve_record_inputs", spy_resolve_record_inputs)


def test_circular_gff_loader_uses_candidate_features_when_feature_visibility_table_given(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    record = _make_record()
    captured: dict[str, Any] = {}

    _capture_gff_candidate_features(monkeypatch, record, captured)
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(
        request_render_module,
        "read_feature_visibility_file",
        lambda _path: _visibility_df([["*", "misc_feature", "gene", "^geneA$", "off"]]),
    )
    monkeypatch.setattr(
        request_render_module,
        "build_circular_diagram",
        lambda *_args, **_kwargs: Drawing(filename=str(tmp_path / "dummy.svg")),
    )

    circular_cli_module.circular_main(
        [
            "--gff",
            "dummy.gff",
            "--fasta",
            "dummy.fasta",
            "--feature_visibility_table",
            "feature_table.tsv",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert captured["keep_all_features"] is False
    assert "CDS" in captured["selected_features_set"]
    assert "misc_feature" in captured["selected_features_set"]


def test_linear_gff_loader_uses_candidate_features_when_feature_visibility_table_given(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    record = _make_record()
    feature_table_df = _visibility_df(
        [["*", "misc_feature", "gene", "^geneA$", "off"]]
    )
    captured: dict[str, Any] = {}

    _capture_gff_candidate_features(monkeypatch, record, captured)
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(
        request_render_module,
        "read_feature_visibility_file",
        lambda _path: feature_table_df,
    )

    def fake_render(canonical_request, **_kwargs):
        resolved = request_render_module.resolve_request(canonical_request)
        captured["canonical_request"] = resolved
        return SimpleNamespace(
            drawing=Drawing(filename=str(tmp_path / "dummy.svg")),
            interactive_context=None,
            records=tuple(item.source.record for item in resolved.records),
            losat_cache_entries=(),
            losat_derived_cache_entries=(),
            protein_identity_manifest=None,
            annotation_warnings=(),
            feature_identity_notices=(),
            input_summary=InputSummary(()),
            linear_metadata=None,
            request=resolved,
        )

    monkeypatch.setattr(linear_cli_module, "render_request", fake_render)

    linear_cli_module.linear_main(
        [
            "--gff",
            "dummy.gff",
            "--fasta",
            "dummy.fasta",
            "--feature_visibility_table",
            "feature_table.tsv",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert captured["keep_all_features"] is False
    assert "CDS" in captured["selected_features_set"]
    assert "misc_feature" in captured["selected_features_set"]
    canonical_request = captured["canonical_request"]
    assert isinstance(canonical_request, LinearDiagramRequest)
    assert canonical_request.options.feature_visibility_table is feature_table_df
