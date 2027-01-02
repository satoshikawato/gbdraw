"""Update the generated CLI help blocks, one on each mode's page of the option inventory."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
INDEX_PATH = ROOT / "docs" / "CLI_Reference.md"
PAGES_DIR = INDEX_PATH.with_suffix("")
MODES = ("circular", "linear", "render", "locate")


def mode_page(mode: str) -> Path:
    """Return the page of the inventory that holds the generated help of ``gbdraw <mode>``."""

    return PAGES_DIR / f"{mode}.md"


def inventory_pages() -> list[Path]:
    """Return every page of the option inventory: the index, then the pages in its folder."""

    return [INDEX_PATH, *sorted(PAGES_DIR.glob("*.md"))]


def _marker(mode: str, edge: str) -> str:
    return f"<!-- {edge} GENERATED {mode.upper()} HELP -->"


def _live_help(mode: str) -> str:
    result = subprocess.run(
        [sys.executable, "-m", "gbdraw.cli", mode, "--help"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    return result.stdout.replace(
        "usage: cli.py",
        f"usage: gbdraw {mode}",
        1,
    ).rstrip()


def render_page(mode: str, source: str) -> str:
    """Return a mode's page with its generated help block refreshed."""

    begin = _marker(mode, "BEGIN")
    end = _marker(mode, "END")
    if source.count(begin) != 1 or source.count(end) != 1:
        raise ValueError(f"Expected one generated {mode} help marker pair.")
    prefix, remainder = source.split(begin, 1)
    _, suffix = remainder.split(end, 1)
    return f"{prefix}{begin}\n\n```text\n{_live_help(mode)}\n```\n\n{end}{suffix}"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Exit unsuccessfully when a generated help block is stale.",
    )
    args = parser.parse_args(argv)

    stale = []
    for mode in MODES:
        page = mode_page(mode)
        source = page.read_text(encoding="utf-8")
        rendered = render_page(mode, source)
        if rendered == source:
            continue
        if args.check:
            stale.append(page.relative_to(ROOT).as_posix())
        else:
            page.write_text(rendered, encoding="utf-8", newline="\n")
    for name in stale:
        print(
            f"{name} has stale generated CLI help; run tools/update_cli_reference_help.py.",
            file=sys.stderr,
        )
    return 1 if stale else 0


if __name__ == "__main__":
    raise SystemExit(main())
