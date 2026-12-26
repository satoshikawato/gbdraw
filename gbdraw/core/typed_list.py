"""Python's spaces, and a list typed as one text: its separators (the comma, the Arabic comma, a line break) and the
characters trimmed."""

from __future__ import annotations

import re

# A space as Python's ``str.strip`` removes one (``\s`` matches exactly the characters ``str.isspace`` names): the one
# spelling of Python's spaces, which the patterns below and gbdraw/layout/record_placement.py build on (the spaces
# :func:`gbdraw.layout.record_placement.parse_record_row_position` strips around a token, its selector and its row).
# The Web's one Python strip reads it from the generated contracts (``PYTHON_SPACE_PATTERN``; ``pythonStrip`` in
# utils/python-spaces.js), for a token's selector, the GenBank header values Biopython strips, and the cells of the
# styling tables and the Default colors values Python strips. It lives here, in a module that imports only ``re``, so
# that a reader in any layer may build on it.
PYTHON_SPACE_PATTERN = r"\s"

# The separators of a list a user types as one text (OV-2792): the CLI's ``--label_blacklist``,
# a stored ``label_blacklist`` text, and in the Web the ring names of Series names and the
# Label filtering Blacklist (``gbdraw/web/js/utils/typed-list.js``, which reads this tuple from
# the generated contracts). A comma, the Arabic comma U+060C (which fa and ar keyboards type and
# their catalogs write for "comma") or a line break separates two items; CRLF is one line break,
# so it comes before CR and LF. No typed list takes ";", so the Arabic semicolon is no separator.
# Text that is no typed list (slot specs, numbers, colors, font stacks, file formats, feature
# types) keeps its own "," rules.
TYPED_LIST_SEPARATORS: tuple[str, ...] = ("\r\n", "\r", "\n", ",", "،")

# The characters taken from each end of an item, in Python and in the Web alike: Python's spaces, those
# ``str.strip()`` takes (``PYTHON_SPACE_PATTERN``), and U+FEFF, which JavaScript's ``trim()`` takes too: the byte
# order mark Windows Notepad writes at the start of a file, so a list pasted from such a file begins with it. So no item keeps an end character that it lost before on either side. The
# Web reads the pattern from the generated contracts, which spell ``\s`` as Python's spaces
# (``TYPED_LIST_TRIMMED_PATTERN``; ``trimTypedListItem`` in utils/typed-list.js).
TYPED_LIST_TRIMMED_PATTERN = rf"(?:{PYTHON_SPACE_PATTERN}|\ufeff)"
# An item read whole (every text is one): its leading trimmed characters, the text from its first to its last kept
# character (group 1), and its trailing ones. The middle runs to the end and steps back to the last kept character,
# so a reading takes time in proportion to the item's length (a search for trailing spaces scans every inner run).
_TRIMMED_ITEM = re.compile(
    rf"\A{TYPED_LIST_TRIMMED_PATTERN}*((?:.*(?!{TYPED_LIST_TRIMMED_PATTERN}).)?){TYPED_LIST_TRIMMED_PATTERN}*\Z",
    re.DOTALL,
)

_SEPARATOR_RUN = re.compile("(?:" + "|".join(re.escape(separator) for separator in TYPED_LIST_SEPARATORS) + ")+")


def trim_typed_list_item(text: str) -> str:
    """``text`` without the ``TYPED_LIST_TRIMMED_PATTERN`` characters at its ends, read in time proportional to its
    length (the Web's ``trimTypedListItem``). A key cell and a line of a text table lose the same characters
    (:func:`gbdraw.io.table_text.strip_table_cell`)."""

    return _TRIMMED_ITEM.sub(r"\1", text, count=1)


def split_typed_list(text: str) -> list[str]:
    """The items of a typed list: ``text`` cut at each run of separators, the ``TYPED_LIST_TRIMMED_PATTERN``
    characters taken from each item's ends, blank items dropped."""

    items = (trim_typed_list_item(item) for item in _SEPARATOR_RUN.split(text))
    return [item for item in items if item]


__all__ = [
    "PYTHON_SPACE_PATTERN",
    "TYPED_LIST_SEPARATORS",
    "TYPED_LIST_TRIMMED_PATTERN",
    "split_typed_list",
    "trim_typed_list_item",
]
