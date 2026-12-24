"""Update a JSON document in place: only the values that change are rewritten, so the file keeps its own layout.

The tutorial fixture manifest (``gbdraw/web/tutorial-data/manifest.json``) is laid out by hand; the tools that derive
its values (``tools/build_metazoan_mitochondria_comparison_fixture.py``,
``tools/qualify_lambda_de3_comparison_fixture.py``) record them with ``update_json_in_place``.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any, Callable

JsonPath = tuple[str | int, ...]


def _value_spans(text: str) -> dict[JsonPath, tuple[int, int]]:
    """Where each value of a JSON text starts and ends, by its path of keys and indexes."""

    decoder = json.JSONDecoder()
    spans: dict[JsonPath, tuple[int, int]] = {}

    def skip(index: int) -> int:
        while text[index] in " \t\r\n":
            index += 1
        return index

    def value(index: int, path: JsonPath) -> int:
        start = index = skip(index)
        if text[index] in "{[":
            closing, position = ("}" if text[index] == "{" else "]"), 0
            index = skip(index + 1)
            while text[index] != closing:
                key: str | int = position
                if closing == "}":
                    key, index = decoder.raw_decode(text, index)
                    index = skip(index) + 1  # the colon
                index = skip(value(index, (*path, key)))
                position += 1
                if text[index] == ",":
                    index = skip(index + 1)
            index += 1
        else:
            index = decoder.raw_decode(text, index)[1]
        spans[path] = (start, index)
        return index

    value(0, ())
    return spans


def changed_values(old: Any, new: Any, path: JsonPath = ()) -> list[tuple[JsonPath, Any]]:
    """The values that differ between two JSON documents of one shape, each at its deepest path that still exists in
    both."""

    if isinstance(old, dict) and isinstance(new, dict) and old.keys() == new.keys():
        return [change for key in old for change in changed_values(old[key], new[key], (*path, key))]
    if isinstance(old, list) and isinstance(new, list) and len(old) == len(new):
        return [change for index, item in enumerate(old) for change in changed_values(item, new[index], (*path, index))]
    return [] if old == new else [(path, new)]


def update_json_in_place(path: Path, update: Callable[[dict[str, Any]], None], *, write: bool = True) -> list[JsonPath]:
    """Apply ``update`` to a copy of the JSON document at ``path`` and return the paths of the values it changed.

    With ``write``, rewrite only those values in the file, so the rest of its text stays byte for byte; without it,
    leave the file as it is (a check)."""

    text = path.read_text(encoding="utf-8")
    old = json.loads(text)
    new = copy.deepcopy(old)
    update(new)
    changes = changed_values(old, new)
    if not write or not changes:
        return [change_path for change_path, _ in changes]
    spans = _value_spans(text)
    for change_path, value in sorted(changes, key=lambda change: spans[change[0]][0], reverse=True):
        start, end = spans[change_path]
        text = text[:start] + json.dumps(value) + text[end:]
    if json.loads(text) != new:
        raise ValueError(f"{path.name} could not be updated in place")
    path.write_text(text, encoding="utf-8")
    return [change_path for change_path, _ in changes]
