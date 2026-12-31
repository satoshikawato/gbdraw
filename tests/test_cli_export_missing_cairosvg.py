"""A requested PNG, PDF, EPS or PS that CairoSVG cannot make fails the run.

Without CairoSVG, or without the cairo library it loads, the command line stops
before it draws, prints the formats it cannot make, what is missing and how to
install it on stderr, exits non-zero, and writes no file, as the Python API
does. The import is patched, so the tests do not depend on what is installed:
CI installs the ``export`` extra.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from svgwrite import Drawing

from gbdraw import cli
from gbdraw.api import render as api_render
from gbdraw.exceptions import ValidationError
from gbdraw.render import export as export_module

GENBANK = Path(__file__).resolve().parent / "test_inputs" / "HmmtDNA.gbk"
PACKAGE_MISSING = ModuleNotFoundError("No module named 'cairosvg'", name="cairosvg")
# What cairocffi, which CairoSVG imports, raises when the system has no cairo library.
LIBRARY_MISSING = OSError('no library called "cairo-2" was found')
# What is missing, and the start and the install hint of the message that says so.
REASONS = [
    pytest.param(PACKAGE_MISSING, "CairoSVG is not installed.", 'pip install "gbdraw[export]"', id="package"),
    pytest.param(LIBRARY_MISSING, "CairoSVG is installed, but", "conda install -c conda-forge cairo", id="cairo-library"),
]


def _fail_cairosvg_import(monkeypatch: pytest.MonkeyPatch, error: Exception) -> None:
    def import_module(name: str) -> None:
        assert name == "cairosvg"
        raise error

    monkeypatch.setattr(export_module, "_cairosvg_module", None)
    monkeypatch.setattr(export_module, "importlib", SimpleNamespace(import_module=import_module))


@pytest.mark.parametrize(("error", "reason", "install_hint"), REASONS)
@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize(
    ("formats", "missing"),
    [("png", "PNG"), ("svg,png", "PNG"), ("svg,pdf,eps", "PDF, EPS")],
)
def test_cli_exits_non_zero_when_cairosvg_cannot_make_a_requested_format(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    tmp_path: Path,
    mode: str,
    formats: str,
    missing: str,
    error: Exception,
    reason: str,
    install_hint: str,
) -> None:
    _fail_cairosvg_import(monkeypatch, error)
    prefix = tmp_path / "figure"
    monkeypatch.setattr(
        sys, "argv", ["gbdraw", mode, "--gbk", str(GENBANK), "-o", str(prefix), "-f", formats]
    )

    with pytest.raises(SystemExit) as raised:
        cli.main()

    assert raised.value.code == 1
    stderr = capsys.readouterr().err
    assert f"ERROR: Cannot generate {missing}: {reason}" in stderr
    assert install_hint in stderr
    # The run stops before it draws: no SVG, as the Python API writes none.
    assert sorted(tmp_path.iterdir()) == []


@pytest.mark.parametrize("error", [PACKAGE_MISSING, LIBRARY_MISSING], ids=["package", "cairo-library"])
def test_cli_and_python_api_report_missing_cairosvg_with_one_message(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    caplog: pytest.LogCaptureFixture,
    tmp_path: Path,
    error: Exception,
) -> None:
    _fail_cairosvg_import(monkeypatch, error)
    monkeypatch.setattr(
        sys,
        "argv",
        ["gbdraw", "circular", "--gbk", str(GENBANK), "-o", str(tmp_path / "cli"), "-f", "svg,png"],
    )
    with pytest.raises(SystemExit):
        cli.main()
    cli_message = capsys.readouterr().err.strip().removeprefix("ERROR: ")

    drawing = Drawing(filename=str(tmp_path / "api.svg"))
    with pytest.raises(ValidationError) as saved:
        api_render.save_figure_to(drawing, "svg,png", output_dir=str(tmp_path), output_prefix="api")
    with pytest.raises(ValidationError) as rendered:
        api_render.render_to_bytes(drawing, "png")

    assert str(saved.value) == cli_message
    assert str(rendered.value) == cli_message
    assert sorted(tmp_path.iterdir()) == []

    # The deprecated lenient export writes the SVG, skips the PNG and logs the same reason.
    with caplog.at_level(logging.WARNING, logger=export_module.__name__), pytest.warns(DeprecationWarning):
        export_module.save_figure(drawing, ["svg", "png"])
    assert [record.getMessage() for record in caplog.records] == [f"{cli_message.rstrip('.')}; skipped."]
