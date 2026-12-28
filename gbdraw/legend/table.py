#!/usr/bin/env python
# coding: utf-8

from __future__ import annotations

import functools
import json
from contextlib import contextmanager
from contextvars import ContextVar
from collections.abc import Callable, Collection, Hashable, Iterator, Mapping, MutableMapping
from dataclasses import dataclass
from typing import TYPE_CHECKING, Iterable, List, NamedTuple, NewType, Optional, Sequence, Set, TypeVar

from pandas import DataFrame

from gbdraw.core.color import (
    DEFAULT_COLLINEAR_ORIENTATION_COLORS,
    DEFAULT_COLLINEAR_ORIENTATION_MIN_COLORS,
)
from gbdraw.core.text import xml_safe_text
from gbdraw.exceptions import ValidationError
from gbdraw.features.colors import (
    TYPE_COLOR_VALUE,
    RuleUse,
    TypeRuleUse,
    build_default_color_map,
    color_identity,
    color_rule_row_id,
    drawn_rule,
    feature_type_color,
    is_blank_caption,
    legend_rule_use,
    other_feature_row_name,
    rule_caption,
    rule_color,
    rule_selector_id,
    rule_use,
)
from gbdraw.svg.result_records import LEGEND_MERGED_ROW, result_base_attribute
from gbdraw.legend.sources import (
    ComparisonLegendSource,
    DepthLegendSource,
    FeatureDensityLegendSource,
    FeatureLegendSource,
    GcContentLegendSource,
    GcSkewLegendSource,
)
from gbdraw.layout.series_style import SeriesPaint
from gbdraw.tracks.parsing import SlotView, feature_density_slot_track_id, slot_legend_label

if TYPE_CHECKING:
    from gbdraw.config.models.objects import ObjectsLegendsConfig


LegendEntry = Mapping[str, object]


# A legend row's identity (``data-legend-key``), such as ``name [fill]`` or ``label (2)``; never drawn.
LegendRowKey = NewType("LegendRowKey", str)
# A legend row's name as the user or the renderer wrote it, each character XML forbids read as a space
# (``xml_safe_text``, as the Result writes it); never a key, never otherwise rewritten.
LegendRowName = NewType("LegendRowName", str)
# The name the legend draws for a row: its name, numbered when rows of other swatches share it.
DrawnLegendName = NewType("DrawnLegendName", str)


def _key_of_name(name: str) -> LegendRowKey:
    """The key of a row whose key is its name: a renderer row, and a row no other row contests.

    A key is derived from a name as the Result writes it (``xml_safe_text``, OV-4561): the Web reads it from
    ``data-legend-key`` and derives it from a rule's caption by the same rule, so a Legend edit binds."""

    return LegendRowKey(xml_safe_text(name))


def unique_legend_key(reserved: Iterable[str], preferred: str) -> LegendRowKey:
    """A row key no reserved key or caption equals, as written (``_key_of_name``): ``preferred``, else
    ``preferred (2)``, ``(3)``, ..."""

    taken = {xml_safe_text(key) for key in reserved}
    preferred = xml_safe_text(preferred)
    if preferred not in taken:
        return LegendRowKey(preferred)
    suffix = 2
    while f"{preferred} ({suffix})" in taken:
        suffix += 1
    return LegendRowKey(f"{preferred} ({suffix})")


# The color identity two legend colors compare by (a name equals its hex).
_legend_fill_identity = color_identity


def legend_swatch(entry: LegendEntry) -> tuple[object, ...]:
    """What two legend rows compare to be "the same swatch".

    A solid row is its fill and its stroke (color and width; a stroke of no
    width or no color is no stroke); a hatch is part of the fill (its pattern
    paint). A gradient row is its two end colors. A similarity-ring row is its
    ring (``track_index``), so every drawn ring keeps a row of its own.
    """

    if entry.get("type") == "ring":
        return ("ring", int(str(entry.get("track_index"))))
    if entry.get("type") == "gradient":
        return (
            "gradient",
            _legend_fill_identity(entry.get("min_color")),
            _legend_fill_identity(entry.get("max_color")),
        )
    try:
        width = float(str(entry.get("width") or 0))
    except ValueError:
        width = 0.0
    stroke = _legend_fill_identity(entry.get("stroke") or "none")
    if width <= 0 or stroke == "none":
        return ("solid", _legend_fill_identity(entry.get("fill")), "none", 0.0)
    return ("solid", _legend_fill_identity(entry.get("fill")), stroke, width)


def drawn_legend_names(rows: Sequence[tuple[LegendRowName, Hashable]]) -> list[DrawnLegendName]:
    """THE naming rule: the name each legend row is drawn with.

    ``rows`` are the rows being drawn, in legend order, each as its name and
    its swatch. Rows of one name and one swatch are one row and share a drawn
    name. A name left with one row is drawn as written. A name left with two
    or more rows is drawn ``name (1)``, ``name (2)``, ... in legend order; a
    number skips a drawn name that another row already has.
    """

    swatches: dict[LegendRowName, list[Hashable]] = {}
    for name, swatch in rows:
        group = swatches.setdefault(name, [])
        if swatch not in group:
            group.append(swatch)
    taken: set[str] = {name for name, group in swatches.items() if len(group) == 1}
    numbered: dict[tuple[LegendRowName, Hashable], DrawnLegendName] = {}
    for name, group in swatches.items():
        if len(group) == 1:
            continue
        number = 0
        for swatch in group:
            number += 1
            while f"{name} ({number})" in taken:
                number += 1
            numbered[name, swatch] = DrawnLegendName(f"{name} ({number})")
            taken.add(numbered[name, swatch])
    return [numbered.get((name, swatch), DrawnLegendName(name)) for name, swatch in rows]


class LegendRowNames(NamedTuple):
    """A legend row's name as written, and the name the legend draws."""

    name: LegendRowName
    drawn: DrawnLegendName


class _LegendRow(NamedTuple):
    name: LegendRowName
    swatch: tuple[object, ...]
    entry: LegendEntry


_Placed = TypeVar("_Placed")


class LegendTable(Mapping[LegendRowKey, LegendEntry]):
    """The legend rows of one drawing, in legend order, by row key.

    A row has three separate facts. Its *key* is its identity (the Web stores
    row edits and Sessions under it, ``data-legend-key``); it is never drawn.
    Its *name* is what the user or the renderer wrote and is never rewritten.
    Its *drawn name* is derived from the names and swatches of the rows being
    drawn (``drawn_legend_names``). Read as a mapping, the table gives each
    key's entry (the swatch properties the legend draws).
    """

    def __init__(self, rows: Mapping[object, LegendEntry] | None = None) -> None:
        self._rows: dict[LegendRowKey, _LegendRow] = {}
        self._sources: dict[LegendRowKey, int] = {}
        self._shared_keys: list[LegendRowKey] = []
        self._default_tracks: dict[LegendRowKey, LegendRowKey] = {}
        # The rule rows, by id (``rule_row_id``): a rule row joins only the row of its own id, and no other row joins
        # it; rows of one drawn name and one swatch are one row after the edits (``apply_legend_row_edits``).
        self._rule_rows: set[LegendRowKey] = set()
        # The request's Legend row edits (``apply_legend_row_edits``): the rows drawn hidden, each with the key of
        # the row it merges into (None: a hidden row), the names the edits give, the text each row had before the
        # edits, and Python's order of the feature rows when the edits reorder them.
        self._hidden: dict[LegendRowKey, LegendRowKey | None] = {}
        self._renamed: dict[LegendRowKey, LegendRowName] = {}
        self._unedited_texts: dict[LegendRowKey, DrawnLegendName] = {}
        self._python_order: tuple[LegendRowKey, ...] | None = None
        # The table the edits were applied to (``apply_legend_row_edits``), which a batch reads its keys over
        # (``batch_legend_row_edits``).
        self._unedited: LegendTable | None = None
        for key, entry in (rows or {}).items():
            self.add(str(key), entry)

    def add(self, name: str, entry: LegendEntry, *, key: LegendRowKey | None = None) -> None:
        """Add a row under its key (its name unless given); one of the same name and swatch is shared."""

        self._add(name, entry, _key_of_name(name) if key is None else key)

    def add_rule(self, name: str, entry: LegendEntry, key: LegendRowKey) -> None:
        """Add a rule's row under its id (``rule_row_id``); a rule for every type drawn in one fill is one row."""

        if key in self._rows:
            self._sources[key] += 1
            return
        self._rule_rows.add(key)
        self._rows[key] = _LegendRow(LegendRowName(name), legend_swatch(entry), entry)
        self._sources[key] = 1

    def add_source(self, name: str, entry: LegendEntry) -> None:
        """Add the row of a track or annotation source, which has no key of its own.

        Its key is its name, numbered ``(2)``, ``(3)``, ... after the keys taken
        before it. A source that shares a row still takes its key, so the keys
        of the other sources do not depend on which rows are shared.
        """

        self._add(name, entry, unique_legend_key([*self._rows, *self._shared_keys], name))

    def add_numeric_source(self, name: str, paint: SeriesPaint) -> None:
        """Add the rows of a numeric series slot (GC content, GC skew, depth) named ``name``
        (``series_legend_rows``)."""

        for row_name, entry in series_legend_rows(name, paint):
            self.add_source(row_name, entry)

    def add_default_track(self, name: str, entry: LegendEntry) -> None:
        """Add the renderer's own row of a numeric track, which explicit slots replace (``discard_default_track``)."""

        key = _key_of_name(name)
        self._default_tracks[key] = self._add(name, entry, key)

    def discard_default_track(self, name: str) -> None:
        """Take a default track's row back; a row another source shares stays for that source (OV-588)."""

        key = _key_of_name(name)
        row_key = self._default_tracks.pop(key, None)
        if row_key is None:
            return
        self._sources[row_key] -= 1
        if not self._sources[row_key]:
            del self._rows[row_key], self._sources[row_key]
        if key in self._shared_keys:
            self._shared_keys.remove(key)

    def _add(self, name: str, entry: LegendEntry, key: LegendRowKey) -> LegendRowKey:
        """Add a source's row and return the key of the row that draws it. Names drawn alike are one name."""

        name = xml_safe_text(name)
        swatch = legend_swatch(entry)
        for row_key, row in self._rows.items():
            if row_key not in self._rule_rows and row.name == name and row.swatch == swatch:
                self._sources[row_key] += 1
                if key not in self._rows:
                    self._shared_keys.append(key)
                return row_key
        self._rows[key] = _LegendRow(LegendRowName(name), swatch, entry)
        self._sources[key] = 1
        return key

    @property
    def shared_keys(self) -> tuple[LegendRowKey, ...]:
        """Keys of the sources whose row another source of the same name and swatch draws."""

        return tuple(key for key in dict.fromkeys(self._shared_keys) if key not in self._rows)

    def _name(self, key: LegendRowKey) -> LegendRowName:
        """A row's name: the one an edit gives it, else the one written."""

        return self._renamed.get(key, self._rows[key].name)

    def names(self) -> dict[LegendRowKey, LegendRowNames]:
        """Each shown row's name and drawn name, by key.

        The names are numbered in the order the legends draw the rows: the
        solid rows, then the gradient and ring rows (the block beside or below
        them), each in table order. The Web app numbers the rows of a Result in the
        order it shows them, so both give one answer.
        """

        shown = [(key, row) for key, row in self._rows.items() if key not in self._hidden]
        solid_first = sorted(shown, key=lambda item: item[1].swatch[0] != "solid")
        drawn = drawn_legend_names([(self._name(key), row.swatch) for key, row in solid_first])
        texts = {key: text for (key, _), text in zip(solid_first, drawn)}
        return {key: LegendRowNames(self._name(key), texts[key]) for key, _ in shown}

    def ring_names(self) -> dict[int, DrawnLegendName]:
        """Each similarity ring's drawn name (``names``) by its ring (``track_index``), for its ring group."""

        names = self.names()
        return {
            int(str(row.entry["track_index"])): names[key].drawn
            for key, row in self._rows.items()
            if row.swatch[0] == "ring" and key in names
        }

    def drawn_keys(self) -> tuple[LegendRowKey, ...]:
        """The keys of every row the legend draws, the hidden ones included, in the order it draws them."""

        return tuple(self._rows)

    def hidden_entry(self, key: LegendRowKey) -> LegendEntry | None:
        """The entry of a row the legend draws hidden (a deleted or merged row), else None."""

        return self._rows[key].entry if key in self._hidden else None

    def feature_rows(self, placed: Mapping[LegendRowKey, _Placed]) -> list[tuple[LegendRowKey, LegendEntry, _Placed | None]]:
        """The feature rows a legend drawer writes, in the order it writes them: each row of ``placed`` (the shown
        rows its layout placed) with its placement, and each hidden row, which no layout places, at the place of the
        next shown row (else of the last one; None when no row is shown). The Web's executor orders a group's rows
        by where they are, so a hidden row there keeps a second pass of the order a no-op."""

        keys = [key for key in self._rows if key in placed or key in self._hidden]
        rows: list[tuple[LegendRowKey, LegendEntry, _Placed | None]] = []
        for index, key in enumerate(keys):
            place = placed.get(key)
            if place is None:
                later = (placed[other] for other in keys[index + 1:] if other in placed)
                earlier = (placed[other] for other in reversed(keys[:index]) if other in placed)
                place = next(later, None)
                if place is None:
                    place = next(earlier, None)
            rows.append((key, self._rows[key].entry, place))
        return rows

    def order_record(self) -> str | None:
        """``LEGEND_ORDER_RECORD`` of a feature Legend group: Python's order of its rows when the edits reorder
        them, as the Web's executor writes it (JSON of the keys), else None."""

        if self._python_order is None:
            return None
        return json.dumps(list(self._python_order), ensure_ascii=False, separators=(",", ":"))

    def _row_attributes(self, key: LegendRowKey) -> dict[str, str]:
        """The attributes a row's group carries: its key, its name where it is not the key, and the records of an
        edit as the Web's executor writes them (a rename keeps Python's key; a hidden row keeps Python's shown
        ``display``; a merged row names the row it merges into)."""

        row = self._rows[key]
        attributes = {"data-legend-key": str(self._renamed.get(key, key))}
        if key in self._renamed:
            attributes[result_base_attribute("data-legend-key")] = key
        if row.name != key:
            attributes["data-legend-name"] = row.name
        if key in self._hidden:
            merged_into = self._hidden[key]
            attributes["display"] = "none"
            if merged_into is None:
                attributes[result_base_attribute("display")] = ""
            else:
                attributes[LEGEND_MERGED_ROW] = merged_into
        return attributes

    def __getitem__(self, key: LegendRowKey) -> LegendEntry:
        if key in self._hidden:
            raise KeyError(key)
        return self._rows[key].entry

    def __iter__(self) -> Iterator[LegendRowKey]:
        return (key for key in self._rows if key not in self._hidden)

    def __len__(self) -> int:
        return len(self._rows) - len(self._hidden)


def as_legend_table(legend_table: LegendTable | Mapping[object, LegendEntry]) -> LegendTable:
    """The table itself; a plain mapping (a test's table) is read as rows named by their keys."""

    return legend_table if isinstance(legend_table, LegendTable) else LegendTable(legend_table)


def draws_legend(legend_table: LegendTable | Mapping[object, LegendEntry]) -> bool:
    """Whether a Legend is drawn for the table: it has a row, shown or hidden.

    A Legend whose rows a request's Legend row edits all hide is drawn with those rows and their records, as an
    item that takes no room in the composition (D-36): the Result keeps the rows, so the Web can restore them.
    """

    return bool(as_legend_table(legend_table).drawn_keys())


def legend_row_names(legend_table: LegendTable | Mapping[object, LegendEntry]) -> dict[LegendRowKey, LegendRowNames]:
    """The names the legend layouts measure and the legend drawers write, by row key."""

    return as_legend_table(legend_table).names()


def write_legend_row_names(
    legend_table: LegendTable | None,
) -> Callable[[MutableMapping[str, object], LegendRowKey], DrawnLegendName]:
    """The legend drawers' one writer of a row's key, name, records, and drawn name.

    The returned function writes ``data-legend-key`` on a row group's
    attributes, and ``data-legend-name`` where the row's name is not its key (a
    reader takes the key as the name of a row without it, so a drawing whose
    names are its keys keeps its bytes), and the records of the request's row
    edits (``LegendTable._row_attributes``), and returns the text the legend
    draws: the drawn name of a shown row, and the text a hidden row had before
    the edits (the Web's executor leaves a hidden row's text as it was).
    """

    table = as_legend_table(legend_table if legend_table is not None else LegendTable())
    names = table.names()

    def write(attribs: MutableMapping[str, object], key: LegendRowKey) -> DrawnLegendName:
        attribs.update(table._row_attributes(key))
        return names[key].drawn if key in names else table._unedited_texts[key]

    return write


@dataclass(frozen=True)
class LegendRowEdits:
    """A request's Legend row edits, each by row key (``data-legend-key``, ``LegendRowKey``): the name a row is
    given (``objects.legends.row_names``), the rows hidden (``hidden_rows``), and the rows' order (``row_order``;
    empty: Python's). A render stage keys on it."""

    names: tuple[tuple[LegendRowKey, LegendRowName], ...] = ()
    hidden: tuple[LegendRowKey, ...] = ()
    order: tuple[LegendRowKey, ...] = ()

    @classmethod
    def of_config(cls, legends: ObjectsLegendsConfig) -> LegendRowEdits:
        return cls(
            names=tuple((LegendRowKey(key), LegendRowName(name)) for key, name in legends.row_names),
            hidden=tuple(LegendRowKey(key) for key in legends.hidden_rows),
            order=tuple(LegendRowKey(key) for key in legends.row_order),
        )

    def __bool__(self) -> bool:
        return bool(self.names or self.hidden or self.order)


def _landed_legend_rows(
    legend_table: LegendTable, keys: Sequence[LegendRowKey], drawn: Collection[LegendRowKey]
) -> list[tuple[LegendRowKey, ...]]:
    """THE rows each Legend edit of one kind (the names, the hidden rows, the order) lands on, by the edits' keys in
    their order (the Web's ``landedLegendRowKeys``; D-73, D-76): the rows the key names (``resolve_legend_row_key``);
    else, while the drawing has no row of the key (a captioned rule draws some of the type's features), the "other"
    row of the key read as a feature type (``_other_feature_legend_key``) among ``drawn``, unless an edit of the same
    kind names that row itself. A key that is no feature type's has no "other" row in a drawing, so it lands on
    none."""

    resolved = [resolve_legend_row_key(legend_table, key) for key in keys]
    named = {row for rows in resolved for row in rows}
    return [
        rows or tuple(other for other in (_other_feature_legend_key(key),) if other in drawn and other not in named)
        for key, rows in zip(keys, resolved)
    ]


def resolve_legend_row_key(legend_table: LegendTable, key: LegendRowKey) -> tuple[LegendRowKey, ...]:
    """THE reading of a row key of a request's Legend row edits (the Web's, a Session's, the CLI's
    ``--legend_rows``): the row of that id (``data-legend-key``); else the rows drawn with that name before the edits
    (``Hits (2)``); else every row written with that name (a rule's caption, ``Hits``). None when no row has it.

    An id names its own row also when the row is drawn as one with others of its name and swatch (a merged row):
    the edit reaches the others only through step 4 of ``apply_legend_row_edits``, where the rows still of one
    name and swatch after the edits are drawn as one (D-64). An edit of a merged row lists each of its keys, as the
    Web writes it (``legendRowKeys``)."""

    if key in legend_table._rows:
        return (key,)
    names = legend_table.names()
    for reading in (lambda row: names[row].drawn if row in names else None, lambda row: legend_table._rows[row].name):
        rows = tuple(row for row in legend_table._rows if reading(row) == key)
        if rows:
            return rows
    return ()


def apply_legend_row_edits(legend_table: LegendTable, edits: LegendRowEdits) -> LegendTable:
    """THE one place Python applies a request's Legend row edits; returns the table the legend measures and draws.

    The edits reach the feature rows (the solid rows; the gradient and ring rows are drawn in their own block, which
    no edit reaches) and are applied as the Web's Result executor applies them to Python's drawing of the request
    without them (``applyLegendOperations`` and ``nameLegendRows`` in ``services/svg-result-ingestion.js``; vector
    ``tests/fixtures/legend_row_edit_vectors.json``):

    1. A rename gives the row of a key its name; the row shows that name as its key and keeps Python's key as a
       record. The drawn names then follow the naming rule (``drawn_legend_names``).
    2. A hidden row stays in the drawing, hidden, with a record that Python drew it shown; it is not measured.
    3. The order puts the rows of the listed keys first, in the listed order, then the other rows in their order;
       the feature Legend group records Python's order when the rows move.
    4. Then the shown rows of one name and one swatch are one row (D-28): a later one is hidden and names the
       earlier one's key. A hidden row keeps the text it had before the edits.

    Each key of each edit kind is read once, by one rule (``_landed_legend_rows``): the edit of a feature type's
    row reaches the type's default row whichever key Python gives it, so while the drawing has no row of the type's
    key (a captioned rule draws some of its features) its name, hidden row and place are the type's "other" row's
    (``other_feature_row_name``), unless an edit of the same kind names that row itself; a key no row has is
    ignored. Step 4 runs without edits too: rule rows are never joined by name before it.
    """

    solid = _solid_legend_rows(legend_table)
    edited = LegendTable()
    edited._sources = dict(legend_table._sources)
    edited._shared_keys = list(legend_table._shared_keys)
    edited._default_tracks = dict(legend_table._default_tracks)
    edited._rule_rows = set(legend_table._rule_rows)
    # The executor ranks a row by its key among the listed keys, trimmed; an unlisted row comes after the listed
    # ones, in its place.
    rank: dict[str, int] = {}
    for landed in _landed_legend_rows(legend_table, [LegendRowKey(key.strip()) for key in edits.order], solid):
        for row in landed:
            rank.setdefault(row, len(rank))
    ordered = sorted(solid, key=lambda key: rank.get(key, len(rank)))
    rows = dict(legend_table._rows)
    if ordered != solid:
        rows = {key: legend_table._rows[key] for key in ordered}
        rows.update({key: row for key, row in legend_table._rows.items() if key not in rows})
        edited._python_order = tuple(solid)
    edited._rows = rows
    edited._unedited_texts = {key: names.drawn for key, names in legend_table.names().items()}
    edited._unedited = legend_table
    names: dict[LegendRowKey, LegendRowName] = {}
    for (_, name), landed in zip(edits.names, _landed_legend_rows(legend_table, [key for key, _ in edits.names], solid)):
        names.update(dict.fromkeys(landed, name))
    edited._renamed = {key: name for key, name in names.items() if key in solid and name != key}
    edited._hidden = {
        row: None for rows in _landed_legend_rows(legend_table, edits.hidden, solid) for row in rows if row in solid
    }
    seen: dict[tuple[LegendRowName, tuple[object, ...]], LegendRowKey] = {}
    for key in ordered:
        if key in edited._hidden:
            continue
        identity = (edited._name(key), rows[key].swatch)
        if identity in seen:
            edited._hidden[key] = seen[identity]
        else:
            seen[identity] = key
    return edited


class DrawnLegendTable(NamedTuple):
    """A drawn legend's table before the request's Legend row edits, and those edits (``apply_legend_row_edits``)."""

    unedited: LegendTable
    edits: LegendRowEdits


_DRAWN_LEGEND_TABLES: ContextVar[list[DrawnLegendTable] | None] = ContextVar("gbdraw_drawn_legend_tables", default=None)


@contextmanager
def drawn_legend_tables() -> Iterator[list[DrawnLegendTable]]:
    """The Circular legends drawn in the block (``note_drawn_legend_table``), in the order they are drawn: a batch
    reads its Legend row edits over their tables (``batch_legend_row_edits``)."""

    tables: list[DrawnLegendTable] = []
    token = _DRAWN_LEGEND_TABLES.set(tables)
    try:
        yield tables
    finally:
        _DRAWN_LEGEND_TABLES.reset(token)


def note_drawn_legend_table(legend_table: LegendTable, edits: LegendRowEdits) -> None:
    """Record, for ``drawn_legend_tables``, the table ``edits`` were applied to (``apply_legend_row_edits``) to give
    ``legend_table``, also when a render stage gives ``legend_table`` back from an earlier build."""

    tables = _DRAWN_LEGEND_TABLES.get()
    if tables is not None and legend_table._unedited is not None:
        tables.append(DrawnLegendTable(legend_table._unedited, edits))


def batch_legend_row_edits(drawn: Sequence[DrawnLegendTable | None]) -> tuple[LegendRowEdits | None, ...]:
    """THE batch reading of a request's Legend row edits: each key names, hides or places, in every Result of the
    batch, every row it lands on in any Result, by row key (the Web's Load reads a batch's edits so).

    ``drawn`` are the records' legends, one request's edits on each (None: a record draws no Legend; every record
    gets None when the records' edits differ). A record whose rows are
    already every row its keys land on in any Result gets None (its edits draw what they draw); another gets the
    edits with each key that lands on a row of its table written as the keys of the rows it lands on there (by
    ``_landed_legend_rows``) and in the other Results, in the key's place. A key that lands on no row of its table
    stays as it was, so a single record and a key that lands nowhere draw what the request's edits draw."""

    tables = [None if legend is None else legend.unedited for legend in drawn]
    requested = {legend.edits for legend in drawn if legend is not None}
    if len(requested) != 1:
        return tuple(None for _ in drawn)
    (edits,) = requested
    kinds = (
        [key for key, _ in edits.names],
        list(edits.hidden),
        [LegendRowKey(key.strip()) for key in edits.order],
    )
    landed = [
        None
        if table is None
        else [_landed_legend_rows(table, keys, _solid_legend_rows(table)) for keys in kinds]
        for table in tables
    ]
    everywhere = [
        [tuple(dict.fromkeys(row for rows in landed if rows is not None for row in rows[kind][index]))
         for index in range(len(keys))]
        for kind, keys in enumerate(kinds)
    ]
    batch: list[LegendRowEdits | None] = []
    for table, record in zip(tables, landed):
        if table is None or record is None:
            batch.append(None)
            continue
        solid = set(_solid_legend_rows(table))
        rows = [
            [here + tuple(row for row in all_rows if row in solid and row not in here)
             for here, all_rows in zip(record[kind], everywhere[kind])]
            for kind in range(len(kinds))
        ]
        if rows == record:
            batch.append(None)
            continue
        names, hidden, order = ([rows_ or (key,) for key, rows_ in zip(keys, rows[kind])] for kind, keys in enumerate(kinds))
        batch.append(LegendRowEdits(
            names=tuple((row, name) for (_, name), keys in zip(edits.names, names) for row in keys),
            hidden=tuple(row for keys in hidden for row in keys),
            order=tuple(row for keys in order for row in keys),
        ))
    return tuple(batch)


def _solid_legend_rows(legend_table: LegendTable) -> list[LegendRowKey]:
    """The rows the Legend row edits reach (``apply_legend_row_edits``): the solid rows, in the table's order."""

    return [key for key, row in legend_table._rows.items() if row.swatch[0] == "solid"]


def saved_rule_caption(caption: str, color: object) -> str:
    """The caption of a color rule as a saved color table or Session is read.

    Builds from first-parent ``main`` fe6861f0 until the naming rule
    (``drawn_legend_names``) saved the key ``caption [fill]`` as the caption of
    a rule whose caption was written with several colors, in the Session and
    in the downloaded color table. A caption, read first as gbdraw reads one
    (``rule_caption``), that ends in the fill identity of its own rule is read
    without it, once; one that would be left blank is read as it was (PD-OI-042
    scenario revision 2, accepted residual risk).
    """

    caption = rule_caption(caption)
    name = caption.removesuffix(f" [{_legend_fill_identity(color)}]")
    return caption if is_blank_caption(name) else name


# The type colors a Session's drawing may have written a reset rule in: its type colors now, and as the release
# that wrote such rules held its palette (``gbdraw.session_drawings.saved_reset_type_colors``).
SavedTypeColors = Callable[[], Sequence[Mapping[str, str]]]


def is_saved_reset_rule(
    feature_type: str, qualifier_key: str, caption: str, color: object, type_colors: SavedTypeColors
) -> bool:
    """Whether a rule of a saved Session is one Reset fill color wrote before it
    wrote ``TYPE_COLOR_VALUE``: a ``hash`` rule named like its type's "other"
    Legend row (``other_feature_row_name``) in the type's color in one of the
    type colors of the Session's drawing (``feature_type_color`` of each of
    ``type_colors()``, called only for a rule so named). The Web of
    first-parent ``main`` since 17e2c9dee (#312, which brought a6aa233f3:
    color-actions.js ``doResetFillColor``; Session 39, first released in
    0.14.0) wrote it for a feature another rule still colored.
    The color must match: "This feature only" with the scope dialog's default
    name writes such a name in a color the user picked."""

    return (
        qualifier_key.strip().lower() == "hash"
        and caption == other_feature_row_name(feature_type)
        and any(
            color_identity(color) == color_identity(feature_type_color(colors, feature_type))
            for colors in type_colors()
        )
    )


def saved_rule_captions(color_table: DataFrame, type_colors: SavedTypeColors | None = None) -> DataFrame:
    """A saved color table with each caption read by ``saved_rule_caption``,
    and, given the type colors of the saved drawing (a Session; a color table
    file of the CLI gives none), each rule ``is_saved_reset_rule`` names read as
    ``TYPE_COLOR_VALUE`` without a caption.

    Returns ``color_table`` itself when no rule changes.
    """

    if "caption" not in color_table:
        return color_table
    captions = [
        saved_rule_caption(caption, color)
        for caption, color in zip(color_table["caption"], color_table["color"])
    ]
    colors = color_table["color"].tolist()
    if type_colors is not None and "qualifier_key" in color_table:
        palette = functools.cache(type_colors)
        rows = zip(color_table["feature_type"], color_table["qualifier_key"])
        for index, (feature_type, qualifier_key) in enumerate(rows):
            if is_saved_reset_rule(str(feature_type), str(qualifier_key), captions[index], colors[index], palette):
                captions[index], colors[index] = "", TYPE_COLOR_VALUE
    if captions == color_table["caption"].tolist() and colors == color_table["color"].tolist():
        return color_table
    return color_table.assign(caption=captions, color=colors)


def _normalize_collinearity_legend_color_mode(value: object) -> str | None:
    # Imported here: the legend layouts read this module's row names, and
    # gbdraw.analysis imports the configurators that import those layouts.
    from gbdraw.analysis.collinearity import normalize_collinearity_color_mode

    if not str(value or "").strip():
        return None
    try:
        return normalize_collinearity_color_mode(str(value))
    except ValidationError:
        return None


def collect_comparison_collinearity_color_modes(
    comparison_dataframes: Sequence[DataFrame] | None,
) -> set[str]:
    """Collect recognized collinearity color modes from comparison metadata."""

    color_modes: set[str] = set()
    if not comparison_dataframes:
        return color_modes
    for frame in comparison_dataframes:
        if "collinearity_color_mode" not in frame.columns:
            continue
        for value in frame["collinearity_color_mode"].dropna():
            normalized = _normalize_collinearity_legend_color_mode(value)
            if normalized is not None:
                color_modes.add(normalized)
    return color_modes


class PairwiseIdentityGradient(NamedTuple):
    """One identity gradient row of the pairwise match legend."""

    label: str
    min_color: str
    max_color: str


class PairwiseIdentityLegend(NamedTuple):
    """How the pairwise match identity legend is drawn.

    ``gradients`` replaces the single ``label`` row when collinear and inverted
    matches have their own colors; ``hidden`` drops the rows.
    """

    hidden: bool = False
    label: str = "Pairwise match identity"
    gradients: tuple[PairwiseIdentityGradient, ...] = ()


def pairwise_identity_legend_from_comparisons(
    blast_config: object,
    comparison_dataframes: Sequence[DataFrame] | None,
    *,
    additional_color_modes: Iterable[object] | None = None,
) -> PairwiseIdentityLegend | None:
    """The pairwise identity legend that collinearity color modes ask for.

    ``None`` when the comparisons carry no recognized color mode, so the
    caller keeps the legend it had.
    """

    color_modes = collect_comparison_collinearity_color_modes(comparison_dataframes)
    for value in additional_color_modes or ():
        normalized = _normalize_collinearity_legend_color_mode(value)
        if normalized is not None:
            color_modes.add(normalized)
    if not color_modes:
        return None
    hidden = color_modes == {"orientation"}
    if "orientation_identity" in color_modes:
        min_colors = getattr(
            blast_config,
            "collinearity_orientation_min_colors",
            DEFAULT_COLLINEAR_ORIENTATION_MIN_COLORS,
        )
        max_colors = getattr(
            blast_config,
            "collinearity_orientation_colors",
            DEFAULT_COLLINEAR_ORIENTATION_COLORS,
        )
        return PairwiseIdentityLegend(
            hidden=hidden,
            gradients=tuple(
                PairwiseIdentityGradient(
                    label,
                    min_colors.get(strand, DEFAULT_COLLINEAR_ORIENTATION_MIN_COLORS[strand]),
                    max_colors.get(strand, DEFAULT_COLLINEAR_ORIENTATION_COLORS[strand]),
                )
                for label, strand in (("Collinear", "plus"), ("Inverted", "minus"))
            ),
        )
    if "average_identity" in color_modes:
        return PairwiseIdentityLegend(hidden=hidden, label="Average identity")
    return PairwiseIdentityLegend(hidden=hidden)


def _other_feature_legend_key(feature_type: str) -> LegendRowKey:
    return _key_of_name(other_feature_row_name(feature_type))


def _solid_legend_entry(fill: object, stroke: object, width: object) -> dict[str, object]:
    return {"type": "solid", "fill": fill, "stroke": stroke, "width": width}


def series_legend_rows(name: str, paint: SeriesPaint) -> tuple[tuple[str, dict[str, object]], ...]:
    """The rows of a numeric series track named ``name``: one when its fill is the same below its baseline,
    else ``(+)`` and ``(-)``."""

    if paint.fill == paint.low_fill:
        return ((name, _solid_legend_entry(paint.fill, paint.stroke, paint.stroke_width)),)
    return (
        (f"{name} (+)", _solid_legend_entry(paint.fill, paint.stroke, paint.stroke_width)),
        (f"{name} (-)", _solid_legend_entry(paint.low_fill, paint.stroke, paint.stroke_width)),
    )


# A color table row as the Legend reads it: the feature type it is for (``*``:
# every type), its caption, its color, and the qualifier and pattern of its selector.
LegendRule = tuple[str, str, str, str, str]


def rule_row_id(rule: LegendRule, drawn_type: str) -> LegendRowKey:
    """The id of the Legend row a rule draws for features of ``drawn_type`` (``color_rule_row_id`` of its selector
    id, ``rule_selector_id``): ``rule:`` and the JSON of its trimmed selector (feature type, qualifier, pattern), and
    ``@<type>`` for a rule for every type in the type color value, which draws a row per type. It never depends on the
    caption, the color or the other rules (the Web's twin: ``ruleRowId``)."""

    feature_type, _caption, color, qualifier, pattern = rule
    return LegendRowKey(color_rule_row_id(rule_selector_id(feature_type, qualifier, pattern), feature_type, color,
                                          drawn_type))


class LegendRuleRow(NamedTuple):
    """A rule row of the feature rows of a Legend, for one drawn type: the
    index of its rule in the table, its caption, the fill the rule draws
    features of that type in (``rule_color``), that type, and the row's id (``rule_row_id``)."""

    rule: int
    caption: str
    fill: str
    feature_type: str
    key: LegendRowKey


@dataclass(frozen=True)
class FeatureLegendRows:
    """THE owner of the feature rows of a Legend and of the row each drawn feature is in.

    ``rules`` are the color table rows, in table order. A rule for every type
    (``*``) is read as the same rule written for each type (OV-3460). ``present``
    are the drawn types in the order they first appear in the drawing; ``used``
    and ``default_types`` are what ``legend_rule_use`` reads of the drawn
    features (``used`` None: every captioned rule counts as used, for callers
    that do not read the features). A rule is used for a type when features of
    that type take it (OV-3465), the same for explicit and ``*`` rules, by its
    row id: a rule no feature takes draws no row beside one of its caption and
    color that features take (D-44).
    ``palette`` holds the type colors (``feature_type_color``), in which a rule
    of ``TYPE_COLOR_VALUE`` draws each type (``rule_color``); such a rule
    without a caption draws its features as features of no rule (``rule_use``).
    The Web's twin is ``featureLegendRows``
    (gbdraw/web/js/services/specific-color-rules.js); both answer
    tests/fixtures/legend_generated_rows.json (``feature_rows``).
    """

    rules: tuple[LegendRule, ...]
    present: tuple[str, ...]
    used: frozenset[TypeRuleUse] | None
    default_types: frozenset[str]
    palette: Mapping[str, str]

    @classmethod
    def of(
        cls, rules: Iterable[LegendRule], drawn: Sequence[tuple[str, LegendRule | None]], palette: Mapping[str, str]
    ) -> FeatureLegendRows:
        """The rows of the drawn features, each given by its type and the rule it takes, as written with its
        selector (None: no rule)."""

        used, default_types = legend_rule_use(
            (feature_type,
             None if winner is None else drawn_rule(feature_type, winner[1], winner[2], palette,
                                                    rule_row_id(winner, feature_type)))
            for feature_type, winner in drawn
        )
        return cls(
            tuple(rules),
            tuple(dict.fromkeys(feature_type for feature_type, _ in drawn)),
            frozenset(used),
            frozenset(default_types),
            palette,
        )

    def type_rules(self, feature_type: str) -> list[LegendRuleRow]:
        """The captioned rules of a type, its own and those for every type, in table order, each in the fill it
        draws the type in."""

        return [
            LegendRuleRow(index, rule[1], rule_color(feature_type, rule[2], self.palette), feature_type,
                          rule_row_id(rule, feature_type))
            for index, rule in enumerate(self.rules)
            if rule[0] in (feature_type, "*") and not is_blank_caption(rule[1])
        ]

    def _drawn(self, feature_type: str, rule: LegendRuleRow) -> bool:
        return self.used is None or (feature_type, rule.key) in self.used

    def rules_draw(self, feature_type: str) -> bool:
        """Whether features of the type take a captioned rule of the type: its features of no rule then form an
        "other" row (Legend contract 05A4-04 L-C2); else the type keeps its own row (L-C3)."""

        return any(self._drawn(feature_type, rule) for rule in self.type_rules(feature_type))

    def type_row(self, feature_type: str) -> LegendRowKey | None:
        """The renderer's own row of a drawn type, if it has one: the type itself
        without rules of its type; else "other ..." while some of its features
        keep the type's color (always without the used rules); and the type
        again when none of its captioned rules is used."""

        if not any(rule[0] in (feature_type, "*") for rule in self.rules):
            return _key_of_name(feature_type)
        if self.used is None:
            return _other_feature_legend_key(feature_type)
        if self.rules_draw(feature_type):
            return _other_feature_legend_key(feature_type) if feature_type in self.default_types else None
        return _key_of_name(feature_type)

    def row_of(self, feature_type: str, winner: LegendRule | None) -> LegendRowKey | RuleUse | None:
        """The row a feature of the type is in, by the rule it takes, as written
        (None: no rule): a captioned rule's row, as (caption, the fill it draws
        the type in); else its type's row or its "other" row, also for
        a rule of ``TYPE_COLOR_VALUE`` without a caption (``rule_use``); no row
        for another uncaptioned rule once captioned rules of the type are used.
        A feature that is not drawn gets the row it would join."""

        use = None if winner is None else rule_use(feature_type, winner[1], winner[2], self.palette)
        if use is not None and not is_blank_caption(use[0]):
            return use
        if not self.rules_draw(feature_type):
            return _key_of_name(feature_type)
        return _other_feature_legend_key(feature_type) if use is None else None

    def rows(self) -> Iterator[LegendRuleRow | LegendRowKey]:
        """THE order of the feature rows of a legend: for each drawn type, in
        ``present`` order, its captioned rules in table order (a rule the
        features did not take has no row), then its renderer row. A rule row
        comes as a ``LegendRuleRow``; each renderer row comes once. The legend adds the
        rows in this order; rows of one name and one swatch are one row, at the
        first (``LegendTable``)."""

        renderer_rows = {self.type_row(feature_type) for feature_type in self.present}
        placed: set[str] = set()
        for feature_type in self.present:
            yield from (rule for rule in self.type_rules(feature_type) if self._drawn(feature_type, rule))
            for key in (_key_of_name(feature_type), _other_feature_legend_key(feature_type)):
                if key in renderer_rows and key not in placed:
                    placed.add(key)
                    yield key


def _generated_legend_rows(
    feature_rows: FeatureLegendRows,
    default_colors: DataFrame,
    *,
    gc: GcContentLegendSource,
    skew: GcSkewLegendSource,
    depth: DepthLegendSource | None,
    show_gc: bool,
    show_skew: bool,
    show_depth: bool,
    block_stroke: tuple[object, object] = ("none", 0),
) -> dict[str, dict[str, object]]:
    """The renderer's own legend rows by key, as drawn: feature types, "other ...", and numeric tracks."""

    # A type's row shows the color its features are drawn in (one owner, OV-3114).
    type_colors = build_default_color_map(default_colors)
    rows: dict[str, dict[str, object]] = {}
    for feature_type in feature_rows.present:
        key = feature_rows.type_row(feature_type)
        if key is not None:
            rows[key] = _solid_legend_entry(feature_type_color(type_colors, feature_type), *block_stroke)
    if show_depth and depth is not None:
        rows.update(series_legend_rows("Depth", depth.paint))
    for show, source in ((show_gc, gc), (show_skew, skew)):
        if show:
            rows.update(series_legend_rows(source.name, source.paint))
    return rows


def prepare_legend_table(
    gc: GcContentLegendSource,
    skew: GcSkewLegendSource,
    features: FeatureLegendSource,
    features_present: List[str],
    *,
    comparison: ComparisonLegendSource | None = None,
    used_color_rules: Optional[Set[TypeRuleUse]] = None,
    default_used_features: Optional[Set[str]] = None,
    depth: DepthLegendSource | None = None,
    show_gc: bool,
    show_skew: bool,
    show_depth: bool,
    pairwise_identity_legend: PairwiseIdentityLegend = PairwiseIdentityLegend(),
) -> LegendTable:
    """
    Prepare the legend table for the diagram.

    Args:
        comparison: The pairwise identity gradient; ``None`` without comparisons.
        used_color_rules: Optional set of (feature type, rule row id) tuples
            of the rules features of that type actually took (``legend_rule_use``). If
            provided, only these rules will be included in the legend. If None, all rules for present feature types
            will be included (legacy behavior).
        default_used_features: Optional set of feature types that fell back to
            default colors. Used to decide whether to include "other X" entries
            when specific rules exist.
    """
    legend_table = LegendTable()
    color_table: Optional[DataFrame] = features.color_table
    block_stroke = (features.block_stroke_color, features.block_stroke_width)
    rules: list[LegendRule] = []
    if color_table is not None and not color_table.empty:
        rules = [
            (row["feature_type"], rule_caption(row["caption"]), row["color"], row["qualifier_key"], row["value"])
            for _, row in color_table.iterrows()
        ]
    feature_rows = FeatureLegendRows(
        tuple(rules),
        tuple(features_present),
        None if used_color_rules is None else frozenset(used_color_rules),
        frozenset(default_used_features or ()),
        # The type colors the drawing read for ``used_color_rules`` (one source).
        features.default_color_map,
    )
    # The renderer's own rows (feature types, "other ..." and numeric tracks)
    # keep their keys; a rule row's key is its rule's id (``rule_row_id``). The legend draws names, never keys.
    generated = _generated_legend_rows(
        feature_rows,
        features.default_colors,
        gc=gc,
        skew=skew,
        depth=depth,
        show_gc=show_gc,
        show_skew=show_skew,
        show_depth=show_depth,
        block_stroke=block_stroke,
    )
    for row in feature_rows.rows():
        if isinstance(row, LegendRuleRow):
            legend_table.add_rule(row.caption, _solid_legend_entry(row.fill, *block_stroke), row.key)
        else:
            legend_table.add(row, generated.pop(row))
    for key, entry in generated.items():
        legend_table.add_default_track(key, entry)
    if comparison is not None and not pairwise_identity_legend.hidden:
        gradients = pairwise_identity_legend.gradients or (
            PairwiseIdentityGradient(
                pairwise_identity_legend.label,
                comparison.min_color,
                comparison.max_color,
            ),
        )
        for gradient in gradients:
            # A source row: a rule captioned like it keeps its own row (OV-646).
            legend_table.add_source(gradient.label, {
                "type": "gradient",
                "min_color": (
                    gradient.max_color if comparison.domain.minimum >= comparison.domain.maximum else gradient.min_color
                ),
                "max_color": gradient.max_color,
                "stroke": "none",
                "width": 0,
                "min_value": comparison.domain.minimum,
                "max_value": comparison.domain.maximum,
            })
    return legend_table


def sync_feature_density_legend_entries(
    out: LegendTable,
    sources: Sequence[FeatureDensityLegendSource],
    *,
    slots: Iterable[SlotView] | None,
) -> LegendTable:
    """One row per drawn ``feature_density`` slot, in slot order, named by its slot ``legend_label`` or its track's
    caption (both modes): a heatmap's gradient from 0 to its scale's top, a histogram's swatch."""

    by_id = {source.track_id: source for source in sources}
    for slot in slots or ():
        if not slot.enabled or slot.renderer != "feature_density":
            continue
        source = by_id.get(feature_density_slot_track_id(slot.id, slot.params))
        if source is None:
            continue
        label = slot_legend_label(slot, source.caption)
        if source.style == "heatmap":
            out.add_source(label, {
                "type": "gradient",
                "min_color": source.low_color,
                "max_color": source.color,
                "stroke": "none",
                "width": 0,
                "min_value": 0,
                "max_value": source.max_value,
                "min_label": "0",
                "max_label": source.max_text,
            })
        else:
            out.add_source(label, {
                "type": "solid",
                "fill": source.color,
                "stroke": source.stroke_color,
                "width": source.stroke_width,
            })
    return out


__all__ = [
    "DrawnLegendName",
    "LegendRowEdits",
    "LegendRowKey",
    "LegendRowName",
    "LegendRowNames",
    "LegendTable",
    "apply_legend_row_edits",
    "batch_legend_row_edits",
    "DrawnLegendTable",
    "drawn_legend_tables",
    "note_drawn_legend_table",
    "draws_legend",
    "PairwiseIdentityGradient",
    "sync_feature_density_legend_entries",
    "PairwiseIdentityLegend",
    "as_legend_table",
    "collect_comparison_collinearity_color_modes",
    "drawn_legend_names",
    "FeatureLegendRows",
    "LegendRule",
    "legend_row_names",
    "legend_swatch",
    "pairwise_identity_legend_from_comparisons",
    "prepare_legend_table",
    "resolve_legend_row_key",
    "rule_row_id",
    "series_legend_rows",
    "unique_legend_key",
    "write_legend_row_names",
]

