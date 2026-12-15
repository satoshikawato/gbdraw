#!/usr/bin/env python
# coding: utf-8

from __future__ import annotations

import re
from collections.abc import Mapping
from typing import Any, Optional

from Bio.SeqFeature import SeqFeature

from .ids import compute_source_feature_hash


def normalize_qualifier_values(raw_values: Any) -> list[str]:
    if raw_values is None:
        return []
    if isinstance(raw_values, (list, tuple, set)):
        return [str(value) for value in raw_values if value is not None]
    return [str(raw_values)]


def get_feature_type(feature: Any) -> str:
    feature_type = getattr(feature, "type", None)
    if feature_type is None:
        feature_type = getattr(feature, "feature_type", "")
    return str(feature_type or "")


def get_feature_qualifiers(feature: Any) -> dict:
    qualifiers = getattr(feature, "qualifiers", {})
    if qualifiers is None:
        return {}
    if isinstance(qualifiers, dict):
        return qualifiers
    try:
        return dict(qualifiers)
    except Exception:
        return {}


def get_feature_record_id(feature: Any, record_id: Optional[str]) -> Optional[str]:
    if record_id is not None and str(record_id).strip() != "":
        return str(record_id)
    feature_record_id = getattr(feature, "record_id", None)
    if feature_record_id is None or str(feature_record_id).strip() == "":
        return None
    return str(feature_record_id)


def iter_feature_coordinates(feature: Any) -> list[Any]:
    coordinates = getattr(feature, "coordinates", None)
    if coordinates is None:
        return []
    try:
        return list(coordinates)
    except Exception:
        return []


def extract_first_coordinate_part(feature: Any) -> Optional[tuple[int, int, Any]]:
    for part in iter_feature_coordinates(feature):
        try:
            start = int(getattr(part, "start"))
            end = int(getattr(part, "end"))
            strand = getattr(part, "strand", None)
        except Exception:
            continue
        return start, end, strand
    return None


def extract_coordinate_bounds(feature: Any) -> Optional[tuple[int, int]]:
    starts: list[int] = []
    ends: list[int] = []
    for part in iter_feature_coordinates(feature):
        try:
            starts.append(int(getattr(part, "start")))
            ends.append(int(getattr(part, "end")))
        except Exception:
            continue
    if not starts or not ends:
        return None
    return min(starts), max(ends)


def extract_first_location_part(feature: Any) -> Optional[tuple[int, int, Any]]:
    if isinstance(feature, SeqFeature):
        loc = feature.location
        if hasattr(loc, "parts") and loc.parts:
            part = loc.parts[0]
            return int(part.start), int(part.end), part.strand
        return int(loc.start), int(loc.end), loc.strand

    coordinate_part = extract_first_coordinate_part(feature)
    if coordinate_part is not None:
        return coordinate_part

    location = getattr(feature, "location", None)
    if not location:
        return None

    selected = None
    for part in location:
        kind = getattr(part, "kind", None)
        if kind is None and isinstance(part, tuple) and len(part) >= 1:
            kind = part[0]
        if kind == "block":
            selected = part
            break
    if selected is None:
        selected = location[0]

    try:
        start = getattr(selected, "start", selected[3])
        end = getattr(selected, "end", selected[4])
        strand = getattr(selected, "strand", selected[2])
    except Exception:
        return None
    try:
        return int(start), int(end), strand
    except Exception:
        return None


def normalize_strand_token(strand: Any) -> str:
    if strand in (None, "", "none", "None", "undefined"):
        return "undefined"
    if isinstance(strand, str):
        normalized = strand.strip().lower()
        if normalized in {"positive", "plus", "+", "forward", "1"}:
            return "+"
        if normalized in {"negative", "minus", "-", "reverse", "-1"}:
            return "-"
        if normalized in {"undefined", "none", ""}:
            return "undefined"
        return "undefined"
    if isinstance(strand, (int, float)):
        try:
            numeric = int(strand)
        except Exception:
            return "undefined"
        if numeric == 1:
            return "+"
        if numeric == -1:
            return "-"
        return "undefined"
    return "undefined"


def get_feature_hash(feature: Any, record_id: Optional[str]) -> Optional[str]:
    """The value a `hash` selector matches: the feature's source hash, also
    in a cropped or reverse-complemented record (OV-401)."""
    if isinstance(feature, SeqFeature):
        return compute_source_feature_hash(
            feature, record_id=get_feature_record_id(feature, record_id)
        )
    return getattr(feature, "feature_hash", None)


def get_feature_location_str(feature: Any) -> Optional[str]:
    if isinstance(feature, SeqFeature):
        try:
            return f"{int(feature.location.start)}..{int(feature.location.end)}"
        except Exception:
            return None

    coordinate_bounds = extract_coordinate_bounds(feature)
    if coordinate_bounds is not None:
        return f"{coordinate_bounds[0]}..{coordinate_bounds[1]}"

    location = getattr(feature, "location", None)
    if not location:
        return None

    starts: list[int] = []
    ends: list[int] = []
    for part in location:
        kind = getattr(part, "kind", None)
        if kind is None and isinstance(part, tuple) and len(part) >= 1:
            kind = part[0]
        if kind not in {"block", None}:
            continue
        try:
            start = int(getattr(part, "start", part[3]))
            end = int(getattr(part, "end", part[4]))
        except Exception:
            continue
        starts.append(start)
        ends.append(end)
    if not starts or not ends:
        return None
    return f"{min(starts)}..{max(ends)}"


def get_feature_position_str(feature: Any) -> Optional[str]:
    location = get_feature_location_str(feature)
    if not location:
        return None

    strand_source = None
    first_part = extract_first_location_part(feature)
    if first_part is not None:
        strand_source = first_part[2]
    strand = normalize_strand_token(strand_source)
    return f"{location}:{strand}"


def get_feature_record_location_str(
    feature: Any,
    record_id: Optional[str],
) -> Optional[str]:
    resolved_record_id = get_feature_record_id(feature, record_id)
    if not resolved_record_id:
        return None

    position = get_feature_position_str(feature)
    if not position:
        return None

    return f"{resolved_record_id}:{position}"


def fold_qualifier_key(key: object) -> str:
    """The form two qualifier keys compare by: without the spaces around it, in lowercase. A key a user writes
    (``Hash``, `` product ``) names the qualifier or pseudo-qualifier (``hash``, ``location``) whose key folds alike.
    Fold for comparing only; the key is shown as written."""
    return str(key).strip().lower()


# The folded keys of each layout of qualifier keys (string keys in order) met so far, and whether no two of them
# fold alike; None for a layout of distinct keys that are folded already. A file holds a few layouts, each read on
# many features.
_FOLDED_LAYOUTS: dict[tuple[object, ...], tuple[tuple[str, ...], bool] | None] = {}
_FOLDED_LAYOUTS_LIMIT = 4096
_UNSEEN_LAYOUT = ((), False)


def fold_qualifiers(qualifiers: Mapping) -> Mapping[str, object]:
    """A feature's qualifiers by folded key (``fold_qualifier_key``), each with its raw values (read them with
    ``normalize_qualifier_values``); read-only, it may be ``qualifiers`` itself. The values of keys that fold alike
    join in key order, at the place of the first of them. The one producer of this map: Generate's color matcher
    (``iter_specific_color_rules``) and the Web's rule payload (``build_feature_selector_values``) read it, so a rule
    matches a feature in the editor exactly when Generate colors it."""
    keys = tuple(qualifiers)
    layout = _FOLDED_LAYOUTS.get(keys, _UNSEEN_LAYOUT)
    if layout is _UNSEEN_LAYOUT:
        folded_keys = tuple(fold_qualifier_key(key or "") for key in keys)
        distinct = len(set(folded_keys)) == len(folded_keys)
        layout = None if distinct and folded_keys == keys else (folded_keys, distinct)
        if len(_FOLDED_LAYOUTS) < _FOLDED_LAYOUTS_LIMIT and all(type(key) is str for key in keys):
            _FOLDED_LAYOUTS[keys] = layout
    if layout is None:
        return qualifiers
    names, distinct = layout
    if distinct:
        return dict(zip(names, qualifiers.values()))
    folded: dict[str, object] = {}
    for name, raw_values in zip(names, qualifiers.values()):
        if name in folded:
            raw_values = [*normalize_qualifier_values(folded[name]), *normalize_qualifier_values(raw_values)]
        folded[name] = raw_values
    return folded


def get_qualifier_values(qualifiers: dict, qualifier_key: str) -> list[str]:
    """The values of the first qualifier whose key folds as ``qualifier_key`` does (``fold_qualifier_key``)."""
    wanted = fold_qualifier_key(qualifier_key)
    for key, values in qualifiers.items():
        if fold_qualifier_key(key) != wanted:
            continue
        return normalize_qualifier_values(values)
    return []


def matches_feature_selector(
    *, key: str | None, value: str, feature_type: str,
    feature_hash: str | None, location: str | None,
    record_location: str | None, qualifiers: dict,
) -> bool:
    """Exact FeatureSelector matching; callers own match cardinality."""
    key = fold_qualifier_key(key) if key else None
    if key == "hash":
        return feature_hash == value
    if key in {"location", "position"}:
        return location == value
    if key == "record_location":
        return record_location == value
    if key in {"type", "feature_type"}:
        return feature_type == value
    if key:
        return any(
            value == item
            for qualifier_key, raw_values in qualifiers.items()
            if fold_qualifier_key(qualifier_key) == key
            for item in normalize_qualifier_values(raw_values)
        )
    return feature_hash == value or any(
        value == item
        for raw_values in qualifiers.values()
        for item in normalize_qualifier_values(raw_values)
    )


def _matches_constraint(rule_token: str, actual_value: Optional[str]) -> bool:
    if str(rule_token) == "*":
        return True
    if actual_value is None:
        return False
    return str(rule_token) == str(actual_value)


def _iter_color_rule_sets(color_map: dict, feature_type: str):
    rules_for_feature_type = color_map.get(feature_type)
    if rules_for_feature_type:
        yield rules_for_feature_type
    wildcard_rules = color_map.get("*")
    if wildcard_rules:
        yield wildcard_rules


# A rule list of one feature type and key with at least this many rules is
# looked up through an index of its literal patterns (`ColorRuleList`).
INDEXED_COLOR_RULE_THRESHOLD = 32
_REGEX_METACHARACTERS = frozenset(".^$*+?{}[]\\|()")


def _literal_pattern(source: str) -> Optional[tuple[str, bool, bool]]:
    """(literal, anchored at start, anchored at end) of a pattern that matches
    one ASCII literal, or None. Escapes of ASCII punctuation are literal."""
    start = source.startswith("^")
    index = 1 if start else 0
    end = False
    chars: list[str] = []
    while index < len(source):
        char = source[index]
        if char == "\\":
            escaped = source[index + 1:index + 2]
            if not escaped or escaped.isalnum() or not escaped.isascii():
                return None
            chars.append(escaped)
            index += 2
            continue
        if char == "$" and index == len(source) - 1:
            end = True
        elif char in _REGEX_METACHARACTERS or not char.isascii():
            return None
        else:
            chars.append(char)
        index += 1
    return "".join(chars).lower(), start, end


class _LiteralRuleIndex:
    """Positions of literal rules by the lowercased literal, for exact
    (`^lit$`), prefix (`^lit`), suffix (`lit$`), and unanchored (`lit`)
    patterns; every other rule is a candidate for every value."""

    def __init__(self, rules: list) -> None:
        self.exact: dict[str, list[int]] = {}
        self.prefix: dict[int, dict[str, list[int]]] = {}
        self.suffix: dict[int, dict[str, list[int]]] = {}
        self.contains: dict[int, dict[str, list[int]]] = {}
        self.contains_positions: list[int] = []
        self.scan: list[int] = []
        for position, rule in enumerate(rules):
            pattern = rule[0]
            source = getattr(pattern, "pattern", None)
            literal = (
                _literal_pattern(source)
                if isinstance(source, str) and not getattr(pattern, "flags", 0) & re.VERBOSE
                else None
            )
            if literal is None or (not literal[0] and not (literal[1] and literal[2])):
                self.scan.append(position)
                continue
            text, start, end = literal
            if start and end:
                self.exact.setdefault(text, []).append(position)
                continue
            if start or end:
                table = self.prefix if start else self.suffix
            else:
                table = self.contains
                self.contains_positions.append(position)
            table.setdefault(len(text), {}).setdefault(text, []).append(position)

    def candidates(self, value: str) -> Optional[set[int]]:
        """Positions of the rules that may match `value`; None when the index
        cannot rule any out (a non-ASCII value, or one with a newline)."""
        if not value.isascii() or "\n" in value:
            return None
        text = value.lower()
        found = set(self.scan)
        found.update(self.exact.get(text, ()))
        for length, table in self.prefix.items():
            found.update(table.get(text[:length], ()))
        for length, table in self.suffix.items():
            if length <= len(text):
                found.update(table.get(text[len(text) - length:], ()))
        windows = sum(max(0, len(text) - length + 1) for length in self.contains)
        if windows > len(self.contains_positions):
            found.update(self.contains_positions)
        else:
            for length, table in self.contains.items():
                for offset in range(len(text) - length + 1):
                    found.update(table.get(text[offset:offset + length], ()))
        return found


class ColorRuleList(list):
    """The `(pattern, color, caption)` rules of one feature type and key in
    table order. A long list carries an index of its literal patterns, built
    with the color map, so a lookup does not test every rule."""

    def __init__(self, rules=()) -> None:
        super().__init__(rules)
        self.literal_index = _LiteralRuleIndex(self) if len(self) >= INDEXED_COLOR_RULE_THRESHOLD else None

    def candidates(self, values: list[str]) -> list:
        """The rules that may match one of `values`, in table order."""
        if self.literal_index is None:
            return self
        positions: set[int] = set()
        for value in values:
            found = self.literal_index.candidates(value)
            if found is None:
                return self
            positions |= found
        return [self[position] for position in sorted(positions)]


# The keys of a color rule that read the feature's selector, not a qualifier.
_SELECTOR_RULE_KEYS = frozenset({"hash", "record_location", "location"})


def iter_specific_color_rules(feature, color_map, record_id=None, *, selector=None, instance):
    """Yield matching rules and their stable renderer precedence rank.

    A `hash` rule is searched in the feature's stable hash, which every feature
    with the same record ID, type, and location shares, and must match the
    whole of its feature ``instance`` (``ids.feature_instance``; None for a
    feature without one): a rule naming the instance colors that feature only,
    and `<id>@record-1` does not name `<id>@record-10`.

    The rank counts the keys hash, record_location, each of the feature's folded qualifiers (``fold_qualifiers``),
    and location, in this order, and a `*` rule comes after them all, whichever keys the rules name. Keys compare
    folded (``fold_qualifier_key``; the color map is keyed so). The feature's qualifiers are folded only when a rule
    set names a qualifier, or to rank a match that counts them.
    """
    feature_type = get_feature_type(feature)
    qualifiers: Mapping[str, object] | None = None
    for rules in _iter_color_rule_sets(color_map, feature_type):
        if qualifiers is None and not _SELECTOR_RULE_KEYS.issuperset(rules):
            qualifiers = fold_qualifiers(get_feature_qualifiers(feature))
        specific = rules is color_map.get(feature_type)
        read: Mapping[str, object] = qualifiers if qualifiers is not None else {}
        keys = ("hash", "record_location", *read, "location")
        last = len(keys) - 1
        for index, key in enumerate(keys):
            if key not in rules:
                continue
            whole: list[str] = []
            if index == 0:
                value = selector.get("hash") if selector is not None else get_feature_hash(feature, record_id)
                values = [value] if value else []
                whole = [instance] if instance else []
            elif index == 1:
                value = selector.get("record_location") if selector is not None else get_feature_record_location_str(feature, record_id)
                values = [value] if value else []
            elif index == last:
                value = selector.get("location") if selector is not None else get_feature_location_str(feature)
                values = [value] if value else []
            else:
                values = normalize_qualifier_values(read[key])
            rule_list = rules[key]
            candidates = rule_list.candidates([*values, *whole]) if isinstance(rule_list, ColorRuleList) else rule_list
            for rule in candidates:
                pattern = rule[0]
                if any(map(pattern.search, values)) or (whole and any(map(pattern.fullmatch, whole))):
                    color, caption = rule[1], rule[2] if len(rule) >= 3 else None
                    if specific and index < last:
                        yield color, caption, index
                        continue
                    if qualifiers is None:
                        qualifiers = fold_qualifiers(get_feature_qualifiers(feature))
                    width = len(qualifiers) + 3
                    yield color, caption, (0 if specific else width) + (width - 1 if index == last else index)


def find_specific_color_rule(feature, color_map, record_id=None, *, selector=None, instance):
    """Return the first matching specific color rule, if any."""
    matched = next(
        iter_specific_color_rules(feature, color_map, record_id, selector=selector, instance=instance), None
    )
    return matched[:2] if matched is not None else None


def feature_matches_specific_color_rule(
    feature: SeqFeature,
    color_map: Mapping,
    record_id: Optional[str] = None,
    *,
    instance: Optional[str],
) -> bool:
    return find_specific_color_rule(feature, color_map, record_id=record_id, instance=instance) is not None


def build_feature_selector_values(
    feature: Any,
    record_id: Optional[str] = None,
) -> dict[str, object]:
    qualifiers: dict[str, list[str]] = {}
    for key, raw_values in fold_qualifiers(get_feature_qualifiers(feature)).items():
        values = normalize_qualifier_values(raw_values)
        if key and values:
            qualifiers[key] = values

    selector: dict[str, object] = {"qualifiers": qualifiers}
    feature_hash = get_feature_hash(feature, record_id)
    if feature_hash:
        selector["hash"] = feature_hash
    location = get_feature_location_str(feature)
    if location:
        selector["location"] = location
    record_location = get_feature_record_location_str(feature, record_id)
    if record_location:
        selector["record_location"] = record_location
    return selector


__all__ = [
    "ColorRuleList",
    "build_feature_selector_values",
    "get_feature_hash",
    "get_feature_location_str",
    "get_feature_qualifiers",
    "get_feature_record_id",
    "get_feature_record_location_str",
    "get_feature_type",
    "get_qualifier_values",
    "normalize_qualifier_values",
    "normalize_strand_token",
]
