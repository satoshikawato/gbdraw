from __future__ import annotations

import re
import subprocess
import sys
from argparse import ArgumentParser
from collections.abc import Callable
from pathlib import Path

import pytest

from gbdraw.circular import _circular_parser
from gbdraw.linear import _linear_parser
from tools.update_cli_reference_help import INDEX_PATH, MODES, inventory_pages, mode_page


ROOT = Path(__file__).resolve().parents[1]
INVENTORY_PAGE_LIMIT = 80_000
LONG_OPTION = re.compile(r"(?<!\w)--[a-zA-Z0-9_-]+")


def _live_help_options(mode: str) -> set[str]:
    result = subprocess.run(
        [sys.executable, "-m", "gbdraw.cli", mode, "--help"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    return set(LONG_OPTION.findall(result.stdout))


def _reference_help_options(mode: str) -> set[str]:
    source = mode_page(mode).read_text(encoding="utf-8")
    begin = f"<!-- BEGIN GENERATED {mode.upper()} HELP -->"
    end = f"<!-- END GENERATED {mode.upper()} HELP -->"
    assert source.count(begin) == source.count(end) == 1
    block = source.split(begin, 1)[1].split(end, 1)[0]
    return set(LONG_OPTION.findall(block))


@pytest.mark.parametrize("mode", MODES)
def test_cli_reference_generated_help_option_sets_match_live_help(mode: str) -> None:
    assert _reference_help_options(mode) == _live_help_options(mode)


def test_every_page_of_the_option_inventory_is_read_whole_in_one_fetch() -> None:
    """A fetch returns at most 100,000 characters of the text a fetch tool shows of a page, which is about
    1.115 times its Markdown (GitHub's page text adds absolute link URLs and page chrome: main's 0.14.5 page,
    127,382 characters of Markdown, was fetched as 142,011 on 2026-12-31). Below 80,000 characters of Markdown
    (100,000 / 1.115, less 10 % for pages with more links) a page is read whole, so a reader that fetches the
    page of a mode reaches all of its options."""

    sizes = {page.relative_to(ROOT).as_posix(): len(page.read_text(encoding="utf-8")) for page in inventory_pages()}
    too_long = {page: size for page, size in sizes.items() if size >= INVENTORY_PAGE_LIMIT}
    assert too_long == {}, (
        f"split these pages of the option inventory below {INVENTORY_PAGE_LIMIT:,} characters: {too_long}"
    )


@pytest.mark.parametrize("mode", MODES)
def test_each_mode_has_its_generated_help_on_a_page_of_its_own(mode: str) -> None:
    begin = f"<!-- BEGIN GENERATED {mode.upper()} HELP -->"
    holders = [
        page.relative_to(ROOT).as_posix()
        for page in inventory_pages()
        if begin in page.read_text(encoding="utf-8")
    ]
    assert holders == [mode_page(mode).relative_to(ROOT).as_posix()]
    others = [other for other in MODES if other != mode]
    source = mode_page(mode).read_text(encoding="utf-8")
    assert [other for other in others if f"GENERATED {other.upper()} HELP" in source] == []


def test_cli_reference_names_the_default_label_blacklist_keywords_of_their_owners() -> None:
    """OV-470 (Owner Q-02 a): the CLI keeps no default blacklist; the reference
    names the Web's pre-filled keywords and the Python API's config default."""
    import argparse

    from gbdraw.cli_utils.common import add_label_args
    from gbdraw.config.toml import load_config_toml

    reference = " ".join(INDEX_PATH.read_text(encoding="utf-8").split())
    web = re.search(r"manualBlacklist: '([^']*)'", (ROOT / "gbdraw/web/js/services/drawing/label-tables.js").read_text(encoding="utf-8"))
    assert web and f"starts as `{web.group(1)}`" in reference
    keywords = load_config_toml("gbdraw.data", "config.toml")["labels"]["filtering"]["blacklist_keywords"]
    assert [keyword.strip() for keyword in web.group(1).split(",")] == keywords
    assert f'--label_blacklist "{",".join(keywords)}"' in reference
    assert "`--label_blacklist` has no default in either mode" in reference
    parser = argparse.ArgumentParser()
    add_label_args(parser)
    assert parser.get_default("label_blacklist") == ""


@pytest.mark.parametrize("width", [60, 80, 97])
@pytest.mark.parametrize("parser", [_circular_parser, _linear_parser])
def test_help_never_breaks_a_name_at_its_hyphen(
    parser: Callable[[], ArgumentParser], width: int, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("COLUMNS", str(width))
    broken = [line for line in parser().format_help().splitlines() if re.search(r"\w-$", line)]
    assert broken == []
