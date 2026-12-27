"""Figures of a Session at 0, 1 and many drawings, rendered with ``gbdraw render --session``.

A Session without a drawing is refused with a code, by every command that reads one. A one-drawing Session draws
the SVG of the command that saved it. Each drawing of a two-drawing Session (a Circular and a Linear one) draws,
when all are rendered, the SVG that rendering it alone (``--drawing <id>``) draws (whole document in each case).
"""

from __future__ import annotations

from pathlib import Path

import pytest

from gbdraw.api import (
    CircularDiagramRequest,
    GenBankInputSource,
    LinearDiagramRequest,
    RecordInput,
    SessionDrawingSpec,
    build_session_document,
    load_session_document,
    materialize_session,
)
from gbdraw.web_support.request_render import render_canonical_web_request
from tests.utils.count_boundaries import coded_refusal, record, run_cli, svg_text, svgs, write_genbank
from tests.utils.session_drawing_view import drawing_view
from tests.utils.session_files import read_session_payload, write_session_file, write_unchecked_session_file
from tests.utils.web_render_result import web_session_results

MODES = ("circular", "linear")


@pytest.fixture
def inputs(tmp_path: Path) -> Path:
    """``one.gb`` (rec1) and ``two.gb`` (rec2)."""

    write_genbank(tmp_path / "one.gb", [record(1)])
    write_genbank(tmp_path / "two.gb", [record(2)])
    return tmp_path


def _saved_session(directory: Path, mode: str) -> Path:
    """The Session the ``mode`` command saves with its figure ``saved.svg``."""

    result = run_cli(directory, mode, "--gbk", "one.gb", "-o", "saved", "-f", "svg", "--save_session")
    assert result.returncode == 0, result.stderr
    return directory / "saved.gbdraw"


# ------------------------------------------------------------------------------------------------- 0 drawings


@pytest.fixture
def no_drawing(inputs: Path) -> Path:
    payload = read_session_payload(_saved_session(inputs, "linear"))
    payload["drawings"] = []
    path = inputs / "empty.gbdraw"
    write_unchecked_session_file(path, payload)
    (inputs / "saved.svg").unlink()
    return path


@pytest.mark.parametrize(
    "args",
    [
        ("render", "--session", "empty.gbdraw", "--list_drawings"),
        ("render", "--session", "empty.gbdraw", "-o", "fig", "-f", "svg"),
        ("circular", "--session", "empty.gbdraw", "-o", "fig", "-f", "svg"),
        ("linear", "--session", "empty.gbdraw", "-o", "fig", "-f", "svg"),
    ],
    ids=["list-drawings", "render", "circular", "linear"],
)
def test_a_session_without_a_drawing_is_refused_and_draws_nothing(no_drawing: Path, args: tuple[str, ...]) -> None:
    result = run_cli(no_drawing.parent, *args)
    assert result.returncode == 1, result.stderr
    assert any(line.startswith("ERROR:") for line in result.stderr.splitlines()), result.stderr
    assert svgs(no_drawing.parent) == []


def test_a_session_without_a_drawing_is_a_coded_refusal_in_python(no_drawing: Path) -> None:
    coded_refusal(lambda: load_session_document(no_drawing))
    coded_refusal(lambda: build_session_document(drawings=[]))


# --------------------------------------------------------------------------------------------------- 1 drawing


@pytest.mark.parametrize("mode", MODES)
def test_a_one_drawing_session_renders_the_svg_of_the_command_that_saved_it(inputs: Path, mode: str) -> None:
    session = _saved_session(inputs, mode)
    assert run_cli(inputs, "render", "--session", session.name, "-o", "rendered", "-f", "svg").returncode == 0
    assert svgs(inputs) == ["rendered.svg", "saved.svg"]
    assert svg_text(inputs / "rendered.svg") == svg_text(inputs / "saved.svg")


# ------------------------------------------------------------------------------------------------ many drawings


def test_each_drawing_of_a_two_drawing_session_renders_as_it_does_alone(inputs: Path) -> None:
    """A Session names each drawing by its mode, so two drawings are a Circular and a Linear one; the Linear one
    keeps the Web's result state, as the Web writes it."""

    one = RecordInput(GenBankInputSource(inputs / "one.gb"))
    linear = LinearDiagramRequest(records=(RecordInput(GenBankInputSource(inputs / "two.gb")),))
    linear_document = build_session_document(linear)
    with materialize_session(linear_document, output_directory=inputs / "web") as materialized:
        web = render_canonical_web_request(
            drawing_view(linear_document.to_dict())["renderRequest"],
            resource_paths=materialized.resource_paths,
            output_directory=inputs / "web-output",
        )
    document = build_session_document(
        drawings=[
            CircularDiagramRequest(records=(one,)),
            SessionDrawingSpec(
                linear,
                state={"results": web_session_results(web), "editorState": {"featureCatalog": web["featureCatalog"]}},
            ),
        ]
    )
    session = inputs / "two.gbdraw"
    write_session_file(session, document.to_dict(), document.resources.sources)

    assert run_cli(inputs, "render", "--session", session.name, "-o", "all", "-f", "svg").returncode == 0
    for drawing_id in ("circular", "linear"):
        args = ("render", "--session", session.name, "--drawing", drawing_id, "-o", f"alone_{drawing_id}", "-f", "svg")
        assert run_cli(inputs, *args).returncode == 0
    assert [name for name in svgs(inputs) if name.startswith("all")] == ["all_circular.svg", "all_linear.svg"]
    for drawing_id in ("circular", "linear"):
        assert svg_text(inputs / f"all_{drawing_id}.svg") == svg_text(inputs / f"alone_{drawing_id}.svg"), drawing_id
