from __future__ import annotations

from pathlib import Path

import pytest

from gbdraw.exceptions import ValidationError
from gbdraw.io.colors import read_color_table


def test_read_color_table_accepts_four_column_rows(tmp_path: Path) -> None:
    color_table_path = tmp_path / "specific_colors.tsv"
    color_table_path.write_text("CDS\tproduct\tATPase\t#ff0000\n", encoding="utf-8")

    df = read_color_table(str(color_table_path))

    assert df is not None
    assert df.to_dict(orient="records") == [
        {
            "feature_type": "CDS",
            "qualifier_key": "product",
            "value": "ATPase",
            "color": "#ff0000",
            "caption": "",
        }
    ]


def test_read_color_table_normalizes_empty_caption_column(tmp_path: Path) -> None:
    color_table_path = tmp_path / "specific_colors.tsv"
    color_table_path.write_text(
        "CDS\tproduct\tATPase\t#ff0000\t\n",
        encoding="utf-8",
    )

    df = read_color_table(str(color_table_path))

    assert df is not None
    assert df.iloc[0].to_dict() == {
        "feature_type": "CDS",
        "qualifier_key": "product",
        "value": "ATPase",
        "color": "#ff0000",
        "caption": "",
    }


def test_read_color_table_rejects_missing_required_columns(tmp_path: Path) -> None:
    color_table_path = tmp_path / "specific_colors.tsv"
    color_table_path.write_text("CDS\tproduct\tATPase\n", encoding="utf-8")

    with pytest.raises(ValidationError, match="Missing values"):
        read_color_table(str(color_table_path))


def test_read_color_table_skips_whitespace_only_lines_as_the_web_does(tmp_path: Path) -> None:
    # The Web table reader (services/file-imports.js) skips a line that trims to nothing.
    color_table_path = tmp_path / "specific_colors.tsv"
    color_table_path.write_text(
        "# c\n# c2\nCDS\tproduct\tNADH\t#ff0000\tNADH dehydrogenase\n"
        "\t\t\t\t\n \t \ntRNA\tproduct\ttRNA-Ser\t#ffee00\tSer\n",
        encoding="utf-8",
    )

    df = read_color_table(str(color_table_path))

    assert df is not None
    assert df[["value", "caption"]].to_dict(orient="records") == [
        {"value": "NADH", "caption": "NADH dehydrogenase"},
        {"value": "tRNA-Ser", "caption": "Ser"},
    ]


def test_read_color_table_reads_byte_order_marks_alone_as_no_rows(tmp_path: Path) -> None:
    color_table_path = tmp_path / "specific_colors.tsv"
    color_table_path.write_bytes(b"\xef\xbb\xbf" * 2)

    df = read_color_table(str(color_table_path))

    assert df is not None
    assert df.empty


def test_read_color_table_reports_file_line_numbers(tmp_path: Path) -> None:
    lines = "# comment\n\n\t\t\nCDS\tproduct\tNADH\t#ff0000\n"
    color_table_path = tmp_path / "specific_colors.tsv"
    color_table_path.write_text(lines + "CDS\tproduct\tATPase\tnotacolor\n", encoding="utf-8")
    with pytest.raises(ValidationError, match="at line 5\\.") as caught:
        read_color_table(str(color_table_path))
    assert caught.value.diagnostic is not None
    assert caught.value.diagnostic["row"] == 5

    color_table_path.write_text(lines + "CDS\tproduct\t\t#00ff00\n", encoding="utf-8")
    with pytest.raises(ValidationError, match="Missing values in .* at line 5\\.") as caught:
        read_color_table(str(color_table_path))
    assert caught.value.diagnostic == {"code": "TABLE_INVALID", "reason": "REQUIRED", "row": 5}


@pytest.mark.regression
@pytest.mark.circular
def test_circular_cli_accepts_existing_four_column_color_table(
    gbdraw_runner,
    examples_dir: Path,
    tmp_path: Path,
) -> None:
    gbk_file = examples_dir / "MjeNMV.gb"
    color_table = examples_dir / "feature_specific_color_table.txt"

    returncode, output, svg_path = gbdraw_runner.run(
        "circular",
        [gbk_file],
        "circular_four_column_color_table",
        tmp_path,
        extra_args=["-t", str(color_table), "--legend", "right"],
    )

    assert returncode == 0, f"gbdraw failed: {output}"
    assert svg_path.exists()
    assert svg_path.stat().st_size > 0
