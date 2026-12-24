"""OV-2792: a list typed as one text is cut at the comma, the Arabic comma and a line break, in the CLI as in the Web."""

from __future__ import annotations

import sys
import time

import pytest

from gbdraw.cli_utils.diagram_run import label_filtering_override
from gbdraw.core.typed_list import TYPED_LIST_SEPARATORS, split_typed_list
from gbdraw.session_request_codec import migrate_flat_config_overrides


@pytest.mark.parametrize(
    ("text", "items"),
    [
        ("a،b", ["a", "b"]),
        (" hypothetical ، unknown ", ["hypothetical", "unknown"]),
        ("a, b،c\nd\r\ne\rf", ["a", "b", "c", "d", "e", "f"]),
        (",،\n a ,, \n،b,", ["a", "b"]),
        ("hypothetical, putative", ["hypothetical", "putative"]),
        ("a;b؛c d", ["a;b؛c d"]),
        ("", []),
    ],
)
def test_a_typed_list_is_cut_at_the_comma_the_arabic_comma_and_a_line_break(text: str, items: list[str]) -> None:
    assert split_typed_list(text) == items


def test_the_separators_are_the_comma_the_arabic_comma_and_the_line_breaks() -> None:
    assert TYPED_LIST_SEPARATORS == ("\r\n", "\r", "\n", ",", "،")


@pytest.mark.parametrize(
    ("typed", "keywords"),
    [
        ("hypothetical،putative", ["hypothetical", "putative"]),
        ("hypothetical, putative", ["hypothetical", "putative"]),
        ("hypothetical protein", ["hypothetical protein"]),
        # Pasted from a file Windows Notepad saved: its byte order mark is no part of the first keyword.
        ("\ufeffhypothetical, putative", ["hypothetical", "putative"]),
    ],
)
def test_the_cli_label_blacklist_reads_the_typed_list(typed: str, keywords: list[str]) -> None:
    assert label_filtering_override({}, typed)["blacklist_keywords"] == keywords


def test_a_stored_label_blacklist_text_reads_the_typed_list() -> None:
    migrated = migrate_flat_config_overrides(
        {"label_blacklist": "hypothetical، putative"}, mode="circular", path="diagramOptions.configOverrides",
    )
    assert migrated == {"labels.filtering.blacklist_keywords": ["hypothetical", "putative"]}


@pytest.mark.parametrize(
    ("text", "items"),
    [
        ("\ufeffa", ["a"]),
        ("\x85a\x1c,\u3000b\u00a0", ["a", "b"]),
        ("a\u200bb", ["a\u200bb"]),
    ],
)
def test_an_item_loses_the_trimmed_characters_at_its_ends_only(text: str, items: list[str]) -> None:
    assert split_typed_list(text) == items


def test_an_item_loses_python_s_spaces_and_the_byte_order_mark_at_its_ends_and_nothing_else() -> None:
    # C-D79: the trimmed set is Python's spaces (those ``str.strip()`` takes) and U+FEFF, with no list of them written
    # out, so it moves with Python's Unicode data as ``str.strip`` does. The separators cut instead.
    differing = []
    for code in range(sys.maxunicode + 1):
        character = chr(code)
        if character in TYPED_LIST_SEPARATORS:
            continue
        trimmed = character.isspace() or character == "\ufeff"
        expected = ["a"] if trimmed else [f"{character}a{character}"]
        if split_typed_list(f"{character}a{character}") != expected:
            differing.append(code)
    assert differing == []


def test_an_item_with_a_long_inner_run_of_spaces_is_read_in_linear_time() -> None:
    text = f" a{' ' * 200_000}b "
    start = time.perf_counter()
    assert split_typed_list(text) == [text[1:-1]]
    assert time.perf_counter() - start < 1.0

