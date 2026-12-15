"""Shared pytest fixtures for gbdraw."""

from __future__ import annotations

import json
import os
from collections.abc import Callable
from functools import cache
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest

from gbdraw.session import load_session_document
from tests.utils.session_files import embedded_session
from tools import test_data


PROJECT_ROOT = Path(__file__).parent.parent
EXAMPLES_DIR = PROJECT_ROOT / "examples"
TEST_INPUTS_DIR = PROJECT_ROOT / "tests" / "test_inputs"


def _prepend_project_root_to_subprocess_pythonpath() -> None:
    """Make every subprocess started by the tests import this checkout.

    Subprocesses inherit ``os.environ``. Without this, a test run from a git
    worktree whose subprocess does not start in the repository root imports the
    editable install, which may point at a different checkout. Tests that
    check an installed wheel strip ``PYTHONPATH`` explicitly and keep their
    isolation.
    """

    root = str(PROJECT_ROOT)
    entries = [
        entry
        for entry in os.environ.get("PYTHONPATH", "").split(os.pathsep)
        if entry and entry != root
    ]
    os.environ["PYTHONPATH"] = os.pathsep.join([root, *entries])


_prepend_project_root_to_subprocess_pythonpath()

INPUT_SEARCH_DIRS = (
    TEST_INPUTS_DIR,
    EXAMPLES_DIR,
    Path("/home/kawato/study/2025-09-17_gbdraw_test"),
    Path("/home/kawato/study/2025-05-15_gbdraw"),
)


@pytest.fixture
def stage_web_losatp_transport() -> Callable[
    [Path, dict[str, object], str], tuple[Path, Path]
]:
    """Stage Web LOSATP pair metadata beside one binary raw-TSV bundle."""

    def stage(
        directory: Path,
        payload: dict[str, object],
        stem: str = "losatp-pairs",
    ) -> tuple[Path, Path]:
        manifest = json.loads(json.dumps(payload))
        raw_tsv = bytearray()
        for pair in manifest.get("pairs", []):
            blast_text = str(pair.pop("blastText"))
            encoded = blast_text.encode("utf-8")
            pair["rawTsvOffset"] = len(raw_tsv)
            pair["rawTsvBytes"] = len(encoded)
            raw_tsv.extend(encoded)
        pairs_path = directory / f"{stem}.json"
        raw_tsv_path = directory / f"{stem}.tsv"
        pairs_path.write_text(json.dumps(manifest), encoding="utf-8")
        raw_tsv_path.write_bytes(raw_tsv)
        return pairs_path, raw_tsv_path

    return stage


def pytest_addoption(parser: pytest.Parser) -> None:
    """Register explicit opt-in options for write operations."""

    parser.addoption(
        "--update-reference-outputs",
        action="store_true",
        default=False,
        help="Regenerate tracked SVG reference outputs.",
    )
    parser.addoption(
        "--render-stage-universe",
        action="store_true",
        default=False,
        help="Run the render-stage universe tests (hours; see tests/utils/render_stage_equivalence.py).",
    )


def pytest_configure(config: pytest.Config) -> None:
    config.addinivalue_line(
        "markers",
        "render_stage_universe: render-stage universe tests, run only with --render-stage-universe",
    )
    if not hasattr(config, "workerinput"):
        # Once per run, before pytest-xdist starts its workers. CI must have every input.
        try:
            test_data.fetch(require=bool(os.environ.get("CI")))
        except FileNotFoundError as error:
            raise pytest.UsageError(str(error)) from error


@cache
def _module_source(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace")


def _skip_tests_that_name_missing_inputs(items: list[pytest.Item]) -> None:
    """Outside CI, skip the test modules that name an input fetch could not place."""

    missing = {
        Path(entry.path).name
        for entry in test_data.release_files()
        if not (PROJECT_ROOT / entry.path).is_file()
    }
    if not missing:
        return
    for item in items:
        named = sorted(name for name in missing if name in _module_source(item.path))
        if named:
            item.add_marker(
                pytest.mark.skip(
                    reason=f"test data {', '.join(named)} is missing: run python tools/test_data.py fetch"
                )
            )


def pytest_collection_modifyitems(
    config: pytest.Config,
    items: list[pytest.Item],
) -> None:
    """Skip tests whose inputs are missing, and each write or hours-long operation unless its option was given."""

    _skip_tests_that_name_missing_inputs(items)
    gated = (
        ("--update-reference-outputs", "reference_generation", "reference generation"),
        ("--render-stage-universe", "render_stage_universe", "the render-stage universe"),
    )
    for option, keyword, what in gated:
        if config.getoption(option):
            continue
        skip = pytest.mark.skip(reason=f"{what} requires {option}")
        for item in items:
            if keyword in item.keywords:
                item.add_marker(skip)


@pytest.fixture(scope="session")
def examples_dir() -> Path:
    return EXAMPLES_DIR


@pytest.fixture(scope="session")
def test_inputs_dir() -> Path:
    return TEST_INPUTS_DIR


@pytest.fixture(scope="session")
def load_cached_gallery_session() -> Callable[[Path], dict[str, object]]:
    @cache
    def load(path: Path) -> dict[str, object]:
        # The validated document with its resources' bytes embedded (base64),
        # so tests read a Gallery input's bytes from the document.
        document = load_session_document(path)
        return embedded_session(document.to_dict(), document.resources.sources)

    return lambda path: load(path.resolve())


@pytest.fixture(scope="session")
def load_cached_svg_root() -> Callable[[Path], ET.Element]:
    @cache
    def load(path: Path) -> ET.Element:
        return ET.parse(path).getroot()

    return lambda path: load(path.resolve())


@pytest.fixture(scope="session")
def find_test_input() -> Callable[[str], Path | None]:
    """Find an input in the repository or optional local fixture directories."""

    def find(filename: str) -> Path | None:
        return next(
            (
                candidate
                for directory in INPUT_SEARCH_DIRS
                if directory.exists()
                if (candidate := directory / filename).exists()
            ),
            None,
        )

    return find


class GbdrawRunner:
    """Run one gbdraw CLI subcommand in this process and report its SVG output."""

    def run(
        self,
        subcommand: str,
        gbk_files: list[Path],
        output_prefix: str,
        output_dir: Path,
        *,
        blast_files: list[Path] | None = None,
        extra_args: list[str] | None = None,
    ) -> tuple[int, str, Path]:
        args = [
            subcommand,
            "--gbk",
            *(str(path) for path in gbk_files),
            "-o",
            str(output_dir / output_prefix),
            "-f",
            "svg",
        ]
        if blast_files:
            args.extend(["-b", *(str(path) for path in blast_files)])
        if extra_args:
            args.extend(extra_args)

        from tests.utils.cli_in_process import run_gbdraw

        result = run_gbdraw(args, cwd=output_dir)
        return (
            result.returncode,
            result.stdout + result.stderr,
            output_dir / f"{output_prefix}.svg",
        )


@pytest.fixture(scope="session")
def gbdraw_runner() -> GbdrawRunner:
    return GbdrawRunner()


@pytest.fixture
def stub_typed_request_export(monkeypatch: pytest.MonkeyPatch) -> None:
    """Avoid writing renderer output in request-plumbing tests."""

    import gbdraw.api.request_render as request_render_module

    monkeypatch.setattr(
        request_render_module,
        "save_figure_to",
        lambda *_args, output_dir=None, output_prefix=None, **_kwargs: [
            str(Path(output_dir or ".") / f"{output_prefix}.svg")
        ],
    )


@pytest.fixture
def todays_label_placement_only(monkeypatch: pytest.MonkeyPatch) -> None:
    """Circular horizontal labels as placed before the order-preserving packer: every drawn placement takes today's
    label pass (``"todays"``, as a figure-size search's first search does, CP-D11).

    For tests of what a figure that does not fit carries (its report, rows and warning) on small records
    the packer now fits, as the repair is turned off for crossings it would clear.
    """

    import gbdraw.labels.circular as circular_labels

    drawn_placement = circular_labels._drawn_placement

    def todays(*args: object, **kwargs: object) -> circular_labels.PlacedCircularLabels:
        return drawn_placement(*args, **{**kwargs, "label_pass": "todays"})  # type: ignore[arg-type]

    monkeypatch.setattr(circular_labels, "_drawn_placement", todays)
