"""Outputs at 0, 1 and many: output formats of one command, and a Circular batch of one or several figures.

No format is a refusal. Several formats write one file each, and the SVG among them is the SVG that ``-f svg``
writes alone. A batch that writes one figure writes the SVG of the single-figure request and of the command, and
each figure of a several-record batch is the SVG of its record drawn alone (whole document in each case).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from gbdraw.api import (
    CircularBatchOutputPolicy,
    CircularBatchRequest,
    CircularDiagramRequest,
    GenBankInputSource,
    RecordCardinality,
    RecordInput,
    RenderOutputRequest,
    parse_record_selector,
    render_request,
)
from tests.utils.count_boundaries import record, run_cli, svg_text, svgs, write_genbank

MODES = ("circular", "linear")


@pytest.fixture
def inputs(tmp_path: Path) -> Path:
    """``one.gb`` (rec1) and ``three.gb`` (rec1-rec3)."""

    write_genbank(tmp_path / "one.gb", [record(1)])
    write_genbank(tmp_path / "three.gb", [record(1), record(2), record(3)])
    return tmp_path


def _files(directory: Path, stem: str) -> list[str]:
    return sorted(path.name for path in directory.glob(f"{stem}.*"))


# ----------------------------------------------------------------------------------------------------- formats


@pytest.mark.parametrize("mode", MODES)
def test_no_output_format_is_refused_and_writes_nothing(inputs: Path, mode: str) -> None:
    result = run_cli(inputs, mode, "--gbk", "one.gb", "-o", "fig", "-f", "")
    assert result.returncode != 0, result.stderr
    assert _files(inputs, "fig") == []


@pytest.mark.parametrize("mode", MODES)
def test_a_format_named_twice_writes_one_file(inputs: Path, mode: str) -> None:
    assert run_cli(inputs, mode, "--gbk", "one.gb", "-o", "twice", "-f", "svg,svg").returncode == 0
    assert run_cli(inputs, mode, "--gbk", "one.gb", "-o", "once", "-f", "svg").returncode == 0
    assert _files(inputs, "twice") == ["twice.svg"]
    assert svg_text(inputs / "twice.svg") == svg_text(inputs / "once.svg")


@pytest.mark.parametrize("mode", MODES)
def test_several_formats_write_one_file_each_and_the_svg_of_svg_alone(inputs: Path, mode: str) -> None:
    pytest.importorskip("cairosvg")
    assert run_cli(inputs, mode, "--gbk", "one.gb", "-o", "both", "-f", "svg,png").returncode == 0
    assert run_cli(inputs, mode, "--gbk", "one.gb", "-o", "once", "-f", "svg").returncode == 0
    assert _files(inputs, "both") == ["both.png", "both.svg"]
    assert (inputs / "both.png").read_bytes().startswith(b"\x89PNG")
    assert svg_text(inputs / "both.svg") == svg_text(inputs / "once.svg")


# ------------------------------------------------------------------------------------------------ batch figures


@pytest.mark.circular
def test_a_batch_of_one_writes_the_svg_of_the_single_request_and_of_the_command(inputs: Path) -> None:
    source = GenBankInputSource(inputs / "one.gb")
    render_request(
        CircularDiagramRequest(
            records=(RecordInput(source),),
            output=RenderOutputRequest(output_prefix="single", output_directory=inputs),
        )
    )
    render_request(
        CircularBatchRequest(
            records=(RecordInput(source),),
            output_policy=CircularBatchOutputPolicy(output_prefix=inputs / "batch"),
        )
    )
    assert run_cli(inputs, "circular", "--gbk", "one.gb", "-o", "cli", "-f", "svg").returncode == 0
    assert svgs(inputs) == ["batch.svg", "cli.svg", "single.svg"]
    single = svg_text(inputs / "single.svg")
    assert svg_text(inputs / "batch.svg") == single
    assert svg_text(inputs / "cli.svg") == single


@pytest.mark.circular
def test_each_figure_of_a_batch_is_the_svg_of_its_record_requested_alone(inputs: Path) -> None:
    """Each figure of a three-record batch is the single-figure request of that record, chosen by ``#n``."""

    source = GenBankInputSource(inputs / "three.gb")
    render_request(
        CircularBatchRequest(
            records=(RecordInput(source, cardinality=RecordCardinality.ALL),),
            output_policy=CircularBatchOutputPolicy(output_prefix=inputs / "batch"),
        )
    )
    for index in (1, 2, 3):
        render_request(
            CircularDiagramRequest(
                records=(RecordInput(source, selector=parse_record_selector(f"#{index}")),),
                output=RenderOutputRequest(output_prefix=f"alone{index}", output_directory=inputs),
            )
        )
    assert [name for name in svgs(inputs) if name.startswith("batch")] == ["batch_1.svg", "batch_2.svg", "batch_3.svg"]
    for index in (1, 2, 3):
        assert svg_text(inputs / f"batch_{index}.svg") == svg_text(inputs / f"alone{index}.svg"), index
