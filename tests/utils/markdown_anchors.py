"""The anchors of a Markdown page: its headings' anchors, as gbdraw.app's documentation pages give them
(`tools.hosted_pages.documentation`, GitHub's rule), and its ``<a id=...>`` or ``name=``."""

from __future__ import annotations

import re

from tools.hosted_pages.documentation import markdown_headings

_HTML_ANCHOR = re.compile(r"<a\s[^>]*\b(?:id|name)\s*=\s*[\"']([^\"']+)[\"']", re.IGNORECASE)
# GitHub shows a YAML block at the top of a file as a table, not as a heading.
_FRONT_MATTER = re.compile(r"\A---\n.*?\n---\n", re.DOTALL)


def markdown_anchors(source: str) -> set[str]:
    """Return every anchor of a page: its headings outside code, and its ``<a id=...>`` or ``name=``."""

    headings = markdown_headings(_FRONT_MATTER.sub("", source, count=1))
    return set(_HTML_ANCHOR.findall(source)) | {heading.anchor for heading in headings}
