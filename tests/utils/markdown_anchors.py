"""The anchors of a Markdown page, by GitHub's rule for heading anchors."""

from __future__ import annotations

import re
from collections import Counter

_FENCE = re.compile(r"^ {0,3}(`{3,}|~{3,})")
_HEADING = re.compile(r"^ {0,3}#{1,6}[ \t]+(.*?)(?:[ \t]+#+)?[ \t]*$")
_CODE_SPAN = re.compile(r"(`+[^`]+?`+)")
_HTML_ANCHOR = re.compile(r"<a\s[^>]*\b(?:id|name)\s*=\s*[\"']([^\"']+)[\"']", re.IGNORECASE)


def heading_anchor(heading: str) -> str:
    """Return the anchor GitHub gives a heading, before a repeated one gets its ``-1``, ``-2`` suffix.

    The heading's text is put in lower case, every character other than a letter, a digit, a space, ``-``
    or ``_`` is removed, and each space becomes ``-``. GitHub builds the anchor from the rendered text: a link
    keeps only its text, an HTML tag is removed, and code keeps its words (``<FILE>`` in code is text)."""

    text = re.sub(r"!?\[([^\]]*)\]\([^)]*\)", r"\1", heading)
    rendered = []
    for piece in _CODE_SPAN.split(text):
        if piece.startswith("`"):
            rendered.append(piece.strip("`"))
        else:
            rendered.append(re.sub(r"<[^>]+>", "", piece))
    return re.sub(r"[^\w\- ]", "", "".join(rendered).lower()).replace(" ", "-")


def markdown_anchors(source: str) -> set[str]:
    """Return every anchor of a page: its headings outside code fences, and its ``<a id=...>`` or ``name=``."""

    anchors = set(_HTML_ANCHOR.findall(source))
    counts: Counter[str] = Counter()
    fence = ""
    for line in source.splitlines():
        opening = _FENCE.match(line)
        if fence:
            if opening and opening.group(1)[0] == fence[0] and len(opening.group(1)) >= len(fence):
                if not line.strip().lstrip(fence[0]):
                    fence = ""
            continue
        if opening:
            fence = opening.group(1)
            continue
        match = _HEADING.match(line)
        if match is None:
            continue
        anchor = heading_anchor(match.group(1))
        suffix = counts[anchor]
        counts[anchor] += 1
        anchors.add(f"{anchor}-{suffix}" if suffix else anchor)
    return anchors
