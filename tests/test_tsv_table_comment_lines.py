"""Whole-line comments only in the label and visibility TSV tables (OV-20).

A ``#`` that is not the first non-blank character of a line is part of the
cell value. The Web writes such values (``foo#bar``, ``Gene #1``) to these
tables, so a reader that cuts a line at the first ``#`` rejects the table or
silently shortens the value.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Callable

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

import gbdraw.circular as circular_cli_module
from gbdraw.exceptions import ParseError
from gbdraw.features.visibility import read_feature_visibility_file
from gbdraw.labels.filtering import read_filter_list_file, read_label_override_file

# (reader, columns, a row whose last cell contains an inline "#")
_READERS: list[Any] = [
    pytest.param(
        read_feature_visibility_file,
        ["record_id", "feature_type", "qualifier", "value", "action"],
        ["*", "CDS", "product", "foo#bar", "off"],
        id="feature-visibility",
    ),
    pytest.param(
        read_label_override_file,
        ["record_id", "feature_type", "qualifier", "value", "label_text"],
        ["*", "CDS", "product", "kinase", "Gene #1"],
        id="label-override",
    ),
    pytest.param(
        read_filter_list_file,
        ["feature_type", "qualifier", "keyword"],
        ["CDS", "product", "protein #1"],
        id="label-filter-list",
    ),
]


def _write(path: Path, lines: list[str]) -> str:
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(path)


def _without_hash(row: list[str]) -> list[str]:
    return [cell.replace("#", "") for cell in row]


@pytest.mark.parametrize(("reader", "columns", "row"), _READERS)
def test_inline_hash_is_part_of_every_cell_value(
    tmp_path: Path, reader: Callable[[str], Any], columns: list[str], row: list[str]
) -> None:
    # The action cell takes only its listed words, and the reader refuses any other at its line (OV-4647), so the
    # visibility table starts the cell before it with "#".
    hashed = len(row) - (2 if columns[-1] == "action" else 1)
    variants = [
        row,
        # A cell that starts with "#" and a "#" in the middle of an earlier cell.
        [*row[:hashed], "#" + row[hashed], *row[hashed + 1:]],
        [row[0], row[1], row[2] + "#x", *row[3:]],
    ]
    path = _write(tmp_path / "table.tsv", ["\t".join(variant) for variant in variants])

    frame = reader(path)

    assert list(frame.columns) == columns
    assert frame.values.tolist() == variants


@pytest.mark.parametrize(("reader", "columns", "row"), _READERS)
def test_whole_line_comments_are_still_skipped(
    tmp_path: Path, reader: Callable[[str], Any], columns: list[str], row: list[str]
) -> None:
    row = _without_hash(row)
    path = _write(
        tmp_path / "table.tsv",
        [
            "# " + "\t".join(columns),
            "\t".join(row),
            "   # an indented comment\twith\ttabs",
            "#" + "\t".join(row),
            "",
            "\t".join(row),
        ],
    )

    frame = reader(path)

    assert frame.values.tolist() == [row, row]


@pytest.mark.parametrize(("reader", "columns", "row"), _READERS)
def test_utf8_boms_before_a_first_line_comment_or_row_are_ignored(
    tmp_path: Path, reader: Callable[[str], Any], columns: list[str], row: list[str]
) -> None:
    row = _without_hash(row)
    path = tmp_path / "bom.tsv"
    # A file saved again by a tool that adds a mark may start with two or more.
    for marks in (b"\xef\xbb\xbf", b"\xef\xbb\xbf" * 2, b"\xef\xbb\xbf" * 3):
        for first_line, expected in (("# " + "\t".join(columns), [row]), ("\t".join(row), [row, row])):
            path.write_bytes(marks + (first_line + "\n" + "\t".join(row) + "\n").encode("utf-8"))

            assert reader(str(path)).values.tolist() == expected

        # Marks alone, or before a blank line, are a table without rows.
        for rest in (b"", b"\n"):
            path.write_bytes(marks + rest)

            assert reader(str(path)).empty


@pytest.mark.parametrize(("reader", "columns", "row"), _READERS)
def test_comment_lines_do_not_shift_parse_error_line_numbers(
    tmp_path: Path, reader: Callable[[str], Any], columns: list[str], row: list[str]
) -> None:
    row = _without_hash(row)
    path = _write(
        tmp_path / "table.tsv",
        ["# comment", "\t".join(row), "# comment", "\t".join([*row, "extra"])],
    )

    with pytest.raises(ParseError, match=r"line 4\b"):
        reader(path)


def test_table_readers_do_not_use_the_pandas_comment_option() -> None:
    """Guard: ``comment=`` cuts a value at its first ``#``; the shared helper must own comments."""
    package = Path(__file__).resolve().parents[1] / "gbdraw"
    offenders = [
        f"{path.relative_to(package.parent)}:{number}"
        for path in sorted(package.rglob("*.py"))
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1)
        if re.search(r"\bcomment\s*=\s*['\"]", line)
    ]
    assert offenders == []


def _write_genbank(path: Path) -> None:
    record = SeqRecord(
        Seq("ACGT" * 150),
        id="rec1",
        name="rec1",
        description="inline hash fixture",
        annotations={"molecule_type": "DNA", "topology": "circular"},
    )
    record.features = [
        SeqFeature(FeatureLocation(10, 190, strand=1), type="CDS",
                   qualifiers={"product": ["kinase #1"]}),
        SeqFeature(FeatureLocation(250, 430, strand=-1), type="CDS",
                   qualifiers={"product": ["other protein"]}),
    ]
    SeqIO.write(record, path, "genbank")


def _run_circular(tmp_path: Path, *options: str) -> str:
    gbk = tmp_path / "rec1.gb"
    _write_genbank(gbk)
    circular_cli_module.circular_main(
        ["--gbk", str(gbk), "-f", "svg", "-o", str(tmp_path / "out"), *options]
    )
    return (tmp_path / "out.svg").read_text(encoding="utf-8")


def test_cli_visibility_row_with_inline_hash_hides_the_matching_feature(tmp_path: Path) -> None:
    table = tmp_path / "visibility.tsv"
    table.write_text("*\tCDS\tproduct\tkinase #1\toff\n", encoding="utf-8")

    svg = _run_circular(tmp_path, "--feature_visibility_table", str(table))

    assert len(set(re.findall(r'data-gbdraw-feature-id="([^"]+)"', svg))) == 1


def test_cli_label_table_row_keeps_inline_hash_in_the_label_text(tmp_path: Path) -> None:
    table = tmp_path / "labels.tsv"
    table.write_text("*\tCDS\tproduct\tkinase\tGene #1\n", encoding="utf-8")

    svg = _run_circular(tmp_path, "--labels", "--label_table", str(table))

    root = ET.fromstring(svg)
    texts = ["".join(node.itertext()) for node in root.iter("{http://www.w3.org/2000/svg}text")]
    assert "Gene #1" in texts


# OV-26 / OV-27: the Specific colors, Default colors, Qualifier priority, and
# Annotation tables skip whole-line comments by the same rule.
def _read_default_colors(path: str) -> Any:
    from gbdraw.io.colors import load_default_colors

    return load_default_colors(path).set_index("feature_type")


def _read_annotation_labels(path: str) -> list[str]:
    from gbdraw.annotations.io import read_annotation_table

    return [item.label for item in read_annotation_table(path)[0].annotations]


_COMMENT_LINES = ["# a comment", "   # an indented comment\twith\ttabs", "\t# tab-indented", "#" + "\t".join(["x", "y"])]


def test_specific_colors_skip_comment_lines_and_keep_inline_hash(tmp_path: Path) -> None:
    from gbdraw.io.colors import read_color_table

    path = _write(
        tmp_path / "t.tsv",
        [_COMMENT_LINES[0], "CDS\tproduct\tGene #1\t#ff0000\tCaption #2", _COMMENT_LINES[1], '"CDS\tproduct\t"lead\t#00ff00'],
    )
    frame = read_color_table(path)
    assert frame.values.tolist() == [
        ["CDS", "product", "Gene #1", "#ff0000", "Caption #2"],
        ['"CDS', "product", '"lead', "#00ff00", ""],
    ]


def test_default_colors_skip_comment_lines_and_keep_inline_hash(tmp_path: Path) -> None:
    path = _write(tmp_path / "d.tsv", [_COMMENT_LINES[0], "CDS\t#ff0000", _COMMENT_LINES[1], '"my#type\t#00ff00'])
    frame = _read_default_colors(path)
    assert frame.loc["CDS", "color"] == "#ff0000"
    assert frame.loc['"my#type', "color"] == "#00ff00"


def test_qualifier_priority_skips_comment_lines_and_keeps_inline_hash(tmp_path: Path) -> None:
    from gbdraw.labels.filtering import read_qualifier_priority_file

    path = _write(tmp_path / "p.tsv", [_COMMENT_LINES[0], "CDS\tgene,product", _COMMENT_LINES[1], 'tRNA\t"note#1'])
    assert read_qualifier_priority_file(path).values.tolist() == [["CDS", "gene,product"], ["tRNA", '"note#1']]


@pytest.mark.parametrize("comment", _COMMENT_LINES)
def test_annotation_table_skips_comment_lines_and_keeps_inline_hash(tmp_path: Path, comment: str) -> None:
    path = _write(
        tmp_path / "a.tsv",
        [
            comment,
            "set_id\tid\tmark\tstart\tend\tlabel",
            comment,
            "s\ta\tband\t1\t8\tGene #1",
            "s\tb\tband\t9\t12\t\"lead",
            "s\tc\tband\t13\t15\t#hash first",
        ],
    )
    assert _read_annotation_labels(path) == ["Gene #1", '"lead', "#hash first"]


def test_comment_before_the_annotation_header_with_a_bom(tmp_path: Path) -> None:
    path = tmp_path / "bom.tsv"
    path.write_bytes(b"\xef\xbb\xbf# comment\nset_id\tid\tmark\tstart\tend\tlabel\ns\ta\tband\t1\t8\tx\n")
    assert _read_annotation_labels(str(path)) == ["x"]
