"""The check that a page's links and images are in the bundle."""
from __future__ import annotations

import json
from collections.abc import Iterable
from dataclasses import dataclass, field
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urldefrag, urljoin

from tools.gallery_artifact_manifest import REMOTE_MANIFEST_PATH
from tools.hosted_pages.page import ORIGIN, bundle_file


@dataclass
class _PageAddresses(HTMLParser):
    """The anchors a page has and the addresses it names."""

    anchors: set[str] = field(default_factory=set)
    targets: list[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        super().__init__()

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        for name, value in attrs:
            if name == "id":
                self.anchors.add(value or "")
            elif name in {"href", "src"} or (name == "content" and ("property", "og:image") in attrs):
                self.targets.append(value or "")


def _read(file: Path) -> _PageAddresses:
    addresses = _PageAddresses()
    addresses.feed(file.read_text(encoding="utf-8"))
    return addresses


def _relayed(output_root: Path) -> set[str]:
    """The addresses that the Worker relays from the Release by the bundle's relay map, when it has one."""
    relay_map = output_root / REMOTE_MANIFEST_PATH
    if not relay_map.is_file():
        return set()
    return {f"/{relative}" for relative in json.loads(relay_map.read_text(encoding="utf-8"))}


def broken_links(output_root: Path, paths: Iterable[str]) -> list[str]:
    """The links and images of the pages at the given addresses that the bundle has no file or anchor for.

    A file that the Worker relays from the Release is there without its anchors.
    """
    read: dict[Path, _PageAddresses] = {}
    relayed = _relayed(output_root)
    broken: list[str] = []
    for page in paths:
        for target in _read(output_root / bundle_file(page)).targets:
            address, anchor = urldefrag(urljoin(ORIGIN + page, target))
            if not address.startswith(f"{ORIGIN}/"):
                continue
            path = unquote(address.removeprefix(ORIGIN))
            file = next(
                (file for file in (output_root / bundle_file(path), output_root / path[1:]) if file.is_file()), None
            )
            if file is None and path in relayed and not anchor:
                continue
            if file is None:
                broken.append(f"{page}: {target} has no file")
            elif anchor:
                if file not in read:
                    read[file] = _read(file)
                if unquote(anchor) not in read[file].anchors:
                    broken.append(f"{page}: {target} has no such anchor")
    return broken
