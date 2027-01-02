"""Update the generated CLI help blocks: ``gbdraw --help`` on the index of the option inventory, and each
mode's help on its page."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
INDEX_PATH = ROOT / "docs" / "CLI_Reference.md"
PAGES_DIR = INDEX_PATH.with_suffix("")
MAIN = "main"
MODES = ("circular", "linear", "render", "locate")
COMMANDS = (MAIN, *MODES)


def mode_page(mode: str) -> Path:
    """Return the page of the inventory that holds the generated help of ``gbdraw <mode>``."""

    return PAGES_DIR / f"{mode}.md"


def inventory_pages() -> list[Path]:
    """Return every page of the option inventory: the index, then the pages in its folder."""

    return [INDEX_PATH, *sorted(PAGES_DIR.glob("*.md"))]


def help_page(command: str) -> Path:
    """Return the page that holds the generated help of ``command``: the index for ``gbdraw`` itself."""

    return INDEX_PATH if command == MAIN else mode_page(command)


def marker(command: str, edge: str) -> str:
    """Return the ``BEGIN`` or ``END`` line around the generated help of ``command``."""

    return f"<!-- {edge} GENERATED {command.upper()} HELP -->"


def live_help(command: str) -> str:
    """Return what ``gbdraw --help`` (``command`` is ``main``) or ``gbdraw <mode> --help`` prints."""

    arguments = ["--help"] if command == MAIN else [command, "--help"]
    result = subprocess.run(
        [sys.executable, "-m", "gbdraw.cli", *arguments],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    return result.stdout.replace(
        "usage: cli.py",
        f"usage: gbdraw {command}",
        1,
    ).rstrip()


def render_page(command: str, source: str) -> str:
    """Return the page of ``command`` with its generated help block refreshed."""

    begin = marker(command, "BEGIN")
    end = marker(command, "END")
    if source.count(begin) != 1 or source.count(end) != 1:
        raise ValueError(f"Expected one generated {command} help marker pair.")
    prefix, remainder = source.split(begin, 1)
    _, suffix = remainder.split(end, 1)
    return f"{prefix}{begin}\n\n```text\n{live_help(command)}\n```\n\n{end}{suffix}"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Exit unsuccessfully when a generated help block is stale.",
    )
    args = parser.parse_args(argv)

    stale = []
    for command in COMMANDS:
        page = help_page(command)
        source = page.read_text(encoding="utf-8")
        rendered = render_page(command, source)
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
