#!/usr/bin/env python
# coding: utf-8

"""Schema-derived updates for the typed gbdraw configuration."""

from __future__ import annotations

import math
from copy import deepcopy
from collections.abc import Callable, Collection, Iterable, Mapping as MappingABC, Sequence as SequenceABC
from dataclasses import asdict, fields, is_dataclass, replace
from functools import lru_cache
from numbers import Integral, Real
from types import MappingProxyType, UnionType
from typing import Any, Literal, Mapping, Union, cast, get_args, get_origin, get_type_hints

from gbdraw.exceptions import ValidationError

from .models import GbdrawConfig
from .models.canvas import (
    FEATURE_OVERLAP_TOLERANCE_PATH,
    LEAF_VALIDATOR,
    LINEAR_AXIS_RULER_COLOR_PATHS,
    linear_axis_ruler_applies,
    validate_feature_overlap_tolerance,
)
from ..core.numeric import UNSET_NUMBER_SPELLINGS
from .models.objects import circular_definition_interval_for_font
from .models.root import validate_style_leaf


_UNSAFE_CONFIG_KEYS = frozenset({"__proto__", "constructor", "prototype"})
_CIRCULAR_DEFINITION_FONT = "objects.definition.circular.font_size"
_CIRCULAR_DEFINITION_INTERVAL = "objects.definition.circular.interval"
_LINEAR_RULER_ON_AXIS = "canvas.linear.ruler_on_axis"
_LINEAR_AXIS_COLOR = "objects.axis.linear.stroke_color"
# Leaves an earlier gbdraw accepted that never changed a figure and are gone, with the type each one took. An
# override of one is checked against that type and dropped; a stored full config may still hold one, and
# ``GbdrawConfig.from_dict`` reads named keys only.
RETIRED_CONFIG_LEAVES: Mapping[str, object] = MappingProxyType({
    # ``canvas.padding`` is the canvas padding (``--canvas_padding``).
    "canvas.linear.canvas_padding": float,
})


def _assert_safe_config_value(value: object, *, path: str) -> None:
    pending = [value]
    seen: set[int] = set()
    while pending:
        current = pending.pop()
        if not isinstance(current, (MappingABC, SequenceABC)) or isinstance(
            current,
            (str, bytes),
        ):
            continue
        identity = id(current)
        if identity in seen:
            continue
        seen.add(identity)
        entries: Iterable[tuple[object, object]]
        if isinstance(current, MappingABC):
            entries = current.items()
        else:
            entries = ((None, item) for item in current)
        for key, item in entries:
            if isinstance(key, str) and key in _UNSAFE_CONFIG_KEYS:
                raise ValidationError(
                    f"Config override {path!r} contains unsafe key {key!r}."
                )
            pending.append(item)


def _nested_dataclass_type(annotation: object) -> type | None:
    if isinstance(annotation, type) and is_dataclass(annotation):
        return annotation
    if get_origin(annotation) not in {Union, UnionType}:
        return None
    nested = {
        member
        for member in get_args(annotation)
        if isinstance(member, type) and is_dataclass(member)
    }
    non_dataclass = {
        member
        for member in get_args(annotation)
        if member is not type(None)
        and not (isinstance(member, type) and is_dataclass(member))
    }
    if len(nested) == 1 and not non_dataclass:
        return next(iter(nested))
    return None


@lru_cache(maxsize=1)
def _leaf_validators() -> dict[str, Callable[[object], object]]:
    """The leaves that name their own validator (``LEAF_VALIDATOR``), by canonical path."""

    validators: dict[str, Callable[[object], object]] = {}

    def visit(config_type: type, prefix: tuple[str, ...] = ()) -> None:
        annotations = get_type_hints(config_type)
        for config_field in fields(config_type):
            path_parts = (*prefix, config_field.name)
            nested_type = _nested_dataclass_type(annotations[config_field.name])
            if nested_type is not None:
                visit(nested_type, path_parts)
            elif LEAF_VALIDATOR in config_field.metadata:
                validators[".".join(path_parts)] = config_field.metadata[LEAF_VALIDATOR]

    visit(GbdrawConfig)
    return validators


@lru_cache(maxsize=1)
def _config_override_schema() -> tuple[dict[str, object], frozenset[str]]:
    """Return leaf annotations and non-leaf paths from ``GbdrawConfig``."""

    leaves: dict[str, object] = {}
    branches: set[str] = set()

    def visit(config_type: type, prefix: tuple[str, ...] = ()) -> None:
        annotations = get_type_hints(config_type)
        for config_field in fields(config_type):
            path_parts = (*prefix, config_field.name)
            path = ".".join(path_parts)
            annotation = annotations[config_field.name]
            nested_type = _nested_dataclass_type(annotation)
            if nested_type is None:
                leaves[path] = annotation
                continue
            branches.add(path)
            visit(nested_type, path_parts)

    visit(GbdrawConfig)
    return leaves, frozenset(branches)


def canonical_config_override_paths() -> frozenset[str]:
    """Return every canonical dotted leaf path accepted as an override."""

    leaves, _branches = _config_override_schema()
    return frozenset(leaves)


def config_to_raw_dict(config: GbdrawConfig) -> dict[str, Any]:
    """Return a lossless raw representation of a typed configuration."""

    if not isinstance(config, GbdrawConfig):
        raise ValidationError("config must be GbdrawConfig")
    raw = asdict(config)
    # ``LabelsFilteringConfig.raw`` owns extension values such as DataFrames.
    # ``asdict`` nests that mapping under ``raw`` and deep-copies its derived
    # fields separately, which is not the input shape expected by from_dict().
    raw["labels"]["filtering"] = deepcopy(config.labels.filtering.as_dict())
    return raw


@lru_cache(maxsize=1)
def config_paths_reading_unset_spellings() -> frozenset[str]:
    """The leaf paths whose reader takes every ``UNSET_NUMBER_SPELLINGS`` text as unset.

    A stored full config writes an unset optional number as Python's config
    file does (``small_tick_interval = "none"``); the Web reads it as unset
    there and nowhere else (OV-791).
    """

    from .toml import load_config_toml

    default = config_to_raw_dict(GbdrawConfig.from_dict(load_config_toml("gbdraw.data", "config.toml")))
    paths = set()
    for path in canonical_config_override_paths():
        if path == "labels.filtering.raw":
            continue
        try:
            unset = True
            for spelling in sorted(UNSET_NUMBER_SPELLINGS):
                raw = deepcopy(default)
                _set_raw_config_path(raw, path, spelling)
                parent, _, leaf = path.rpartition(".")
                read = raw_config_value(config_to_raw_dict(GbdrawConfig.from_dict(raw)), parent)
                unset = unset and isinstance(read, MappingABC) and leaf in read and read[leaf] is None
        except (ValidationError, KeyError, TypeError, ValueError, IndexError, AttributeError):
            # The leaf does not read text at all.
            continue
        if unset:
            paths.add(path)
    return frozenset(paths)


def with_config_overrides(
    config: GbdrawConfig,
    overrides: Mapping[str, object] | None,
) -> GbdrawConfig:
    """Return ``config`` with canonical dotted-path overrides applied."""

    if not overrides:
        return config
    overridden = GbdrawConfig.from_dict(
        _apply_validated_config_overrides(config_to_raw_dict(config), overrides)
    )
    if any(path.startswith("labels.filtering") for path, _ in validate_config_overrides(overrides)):
        return overridden
    # Untouched label filtering keeps its objects: its tables keep their prepared
    # identity, so a render stage that takes them (label filter maps) stays
    # keyable. Nothing writes into this mapping (M3).
    return replace(
        overridden,
        labels=replace(overridden.labels, filtering=config.labels.filtering),
    )


def with_fit_row_overrides(
    config: GbdrawConfig,
    overrides: Mapping[str, object] | None,
    *,
    set_paths: Collection[str] = (),
) -> GbdrawConfig:
    """``config`` with a label-fit row's settings, as drawing again with them draws.

    A row sets the Circular definition font alone. Drawing again keeps an interval the user set, while
    ``with_config_overrides`` would derive one from the new font, so the interval goes into the overrides when
    the user's overrides set it (``set_paths``, the paths of ``config_overrides``) or when it does not follow the
    current font (``circular_definition_interval_for_font``), as in a config built with it. An interval in a
    built config that equals the value the font derives cannot be told apart and follows the new font.
    """

    if not overrides or _CIRCULAR_DEFINITION_FONT not in overrides or _CIRCULAR_DEFINITION_INTERVAL in overrides:
        return with_config_overrides(config, overrides)
    definition = config.objects.definition.circular
    follows = _CIRCULAR_DEFINITION_INTERVAL not in set_paths and definition.interval == (
        circular_definition_interval_for_font(definition.font_size)
    )
    if overrides.keys() == {_CIRCULAR_DEFINITION_FONT}:
        # A font-only row (the label-fit rows, the Auto definition's candidate sizes) changes one leaf: replacing it
        # keeps every other part of the config as it is, without a round trip through the raw mapping per size.
        ((_, font_size),) = validate_config_overrides(overrides)
        font_size = float(cast(float, font_size))
        interval = circular_definition_interval_for_font(font_size) if follows else definition.interval
        return replace(config, objects=replace(config.objects, definition=replace(
            config.objects.definition, circular=replace(definition, font_size=font_size, interval=interval)
        )))
    if follows:
        return with_config_overrides(config, overrides)
    return with_config_overrides(config, {**overrides, _CIRCULAR_DEFINITION_INTERVAL: definition.interval})


def _literal_value_matches(value: object, candidate: object) -> bool:
    return type(value) is type(candidate) and value == candidate


def _matches_literal_domain(annotation: object, value: object) -> bool:
    origin = get_origin(annotation)
    if origin is Literal:
        return any(
            _literal_value_matches(value, candidate)
            for candidate in get_args(annotation)
        )
    if origin in {Union, UnionType}:
        for member in get_args(annotation):
            if get_origin(member) is Literal and _matches_literal_domain(member, value):
                return True
            if get_origin(member) is not Literal and _matches_annotation(
                member,
                value,
            ):
                return True
        return False
    return True


def _has_literal_domain(annotation: object) -> bool:
    origin = get_origin(annotation)
    if origin is Literal:
        return True
    if origin in {Union, UnionType}:
        return any(_has_literal_domain(member) for member in get_args(annotation))
    return False


def _literal_domain_values(annotation: object) -> tuple[object, ...]:
    origin = get_origin(annotation)
    if origin is Literal:
        return get_args(annotation)
    if origin in {Union, UnionType}:
        return tuple(
            value
            for member in get_args(annotation)
            for value in _literal_domain_values(member)
        )
    return ()


def _is_finite_real(value: Real) -> bool:
    try:
        return math.isfinite(value)
    except OverflowError:  # an int beyond the float range
        return False


def _matches_annotation(annotation: object, value: object) -> bool:
    if annotation is Any:
        return True
    origin = get_origin(annotation)
    if origin is Literal:
        return _matches_literal_domain(annotation, value)
    if origin in {Union, UnionType}:
        return any(
            _matches_annotation(member, value)
            for member in get_args(annotation)
        )
    if annotation is bool:
        return type(value) is bool
    if annotation is int:
        return not isinstance(value, bool) and isinstance(value, Integral)
    if annotation is float:
        # A float leaf holds a finite number (its reason is ``FINITE``).
        return not isinstance(value, bool) and isinstance(value, Real) and _is_finite_real(value)
    if annotation is str:
        return isinstance(value, str)
    if origin in {dict, Mapping, MappingABC}:
        if not isinstance(value, MappingABC):
            return False
        key_annotation, value_annotation = get_args(annotation) or (Any, Any)
        return all(
            _matches_annotation(key_annotation, key)
            and _matches_annotation(value_annotation, item)
            for key, item in value.items()
        )
    if origin in {list, tuple, SequenceABC}:
        if isinstance(value, (str, bytes)) or not isinstance(value, SequenceABC):
            return False
        item_annotations = get_args(annotation)
        if not item_annotations:
            return True
        if origin is tuple and len(item_annotations) > 1 and item_annotations[-1] is not Ellipsis:
            return len(value) == len(item_annotations) and all(
                _matches_annotation(item_annotation, item)
                for item_annotation, item in zip(item_annotations, value)
            )
        item_annotation = item_annotations[0]
        return all(_matches_annotation(item_annotation, item) for item in value)
    if annotation is type(None):
        return value is None
    if isinstance(annotation, type):
        return isinstance(value, annotation)
    return True


def _validate_override_path(path: object) -> tuple[str, object]:
    leaves, branches = _config_override_schema()
    if not isinstance(path, str) or not path:
        raise ValidationError("Config override paths must be non-empty strings.")
    unsafe = next(
        (key for key in path.split(".") if key in _UNSAFE_CONFIG_KEYS),
        None,
    )
    if unsafe is not None:
        raise ValidationError(
            f"Config override path {path!r} contains unsafe key {unsafe!r}."
        )
    if path in branches:
        raise ValidationError(
            f"Config override path {path!r} is not a leaf field."
        )
    try:
        return path, leaves[path]
    except KeyError as exc:
        raise ValidationError(
            f"Unknown config override path: {path!r}.",
            diagnostic={
                "code": "INPUT_INVALID",
                "field": "configOverrides",
                "reason": "UNKNOWN_CONFIG_PATH",
            },
        ) from exc


def _annotation_reason(annotation: object) -> str | None:
    """Return the correction for a scalar leaf type, ignoring ``None``."""

    members = (
        [member for member in get_args(annotation) if member is not type(None)]
        if get_origin(annotation) in {Union, UnionType}
        else [annotation]
    )
    if members == [bool]:
        return "BOOLEAN"
    if members == [int]:
        return "INTEGER"
    if members == [float]:
        return "FINITE"
    return None


def _invalid_leaf(path: str, annotation: object) -> dict[str, str]:
    diagnostic = {"code": "INPUT_INVALID", "configPath": path}
    reason = _annotation_reason(annotation)
    if reason is not None:
        diagnostic["reason"] = reason
    return diagnostic


def _set_raw_config_path(
    raw_config: dict[str, Any],
    path: str,
    value: object,
) -> None:
    # Filtering ``raw`` is the one typed field whose serialized representation
    # replaces its parent mapping rather than adding a same-named child.
    if path == "labels.filtering.raw":
        if not isinstance(value, Mapping):
            raise ValidationError(
                "Config override 'labels.filtering.raw' must be a mapping."
            )
        raw_config["labels"]["filtering"] = deepcopy(dict(value))
        return

    keys = path.split(".")
    target: dict[str, Any] = raw_config
    for key in keys[:-1]:
        child = target.setdefault(key, {})
        if not isinstance(child, dict):
            raise ValidationError(
                f"Config override path {path!r} crosses non-mapping field {key!r}."
            )
        target = child
    target[keys[-1]] = deepcopy(value)


def checked_config_overrides(
    overrides: Mapping[str, object] | None,
) -> Mapping[str, object] | None:
    """``overrides`` validated, without the ``RETIRED_CONFIG_LEAVES`` it names (itself when it names none).

    Typed options keep this, so the requests written from them never carry a retired leaf.
    """

    validate_config_overrides(overrides)
    if overrides is None or not any(path in RETIRED_CONFIG_LEAVES for path in overrides):
        return overrides
    return {path: value for path, value in overrides.items() if path not in RETIRED_CONFIG_LEAVES}


def validate_config_overrides(
    overrides: Mapping[str, object] | None,
) -> tuple[tuple[str, object], ...]:
    """Validate a canonical override mapping without applying it; a retired leaf is checked and left out."""

    if overrides is not None and not isinstance(overrides, Mapping):
        raise ValidationError("config overrides must be a mapping or None.")

    validated: list[tuple[str, object]] = []
    for raw_path, value in dict(overrides or {}).items():
        retired = RETIRED_CONFIG_LEAVES.get(raw_path) if isinstance(raw_path, str) else None
        if retired is not None:
            if not _matches_annotation(retired, value):
                raise ValidationError(
                    f"Invalid value for config override {raw_path!r}; expected {retired!r}.",
                    diagnostic=_invalid_leaf(raw_path, retired),
                )
            continue
        path, annotation = _validate_override_path(raw_path)
        _assert_safe_config_value(value, path=path)
        leaf_validator = _leaf_validators().get(path)
        if leaf_validator is not None:
            leaf_validator(value)
            validated.append((path, value))
            continue
        if _has_literal_domain(annotation) and not _matches_literal_domain(
            annotation,
            value,
        ):
            allowed = ", ".join(
                repr(candidate)
                for candidate in _literal_domain_values(annotation)
            )
            raise ValidationError(
                f"Invalid value for config override {path!r}; "
                f"allowed literal values: {allowed}.",
                diagnostic={"code": "INPUT_INVALID", "configPath": path},
            )
        if not _matches_annotation(annotation, value):
            raise ValidationError(
                f"Invalid value for config override {path!r}; "
                f"expected {annotation!r}.",
                diagnostic=_invalid_leaf(path, annotation),
            )
        validate_style_leaf(path, value, prefix="Invalid value for config override")
        if path == FEATURE_OVERLAP_TOLERANCE_PATH:
            # The canvas model owns the domain; a request is refused before it renders (OV-1248).
            validate_feature_overlap_tolerance(value)
        validated.append((path, value))
    return tuple(validated)


def _apply_validated_config_overrides(
    config_dict: Mapping[str, Any],
    overrides: Mapping[str, object] | None,
) -> dict[str, Any]:
    """Apply schema-valid overrides without reparsing the source or result."""

    updated = deepcopy(dict(config_dict))
    validated = list(validate_config_overrides(overrides))
    paths = {path for path, _ in validated}
    # A Circular definition font set without an interval keeps the line
    # interval that follows it (the CLI and 0.13.0 Web rule); an explicit
    # interval always wins. Deriving here, not in a request reader, keeps
    # every surface on one rule and decode/encode lossless.
    if (
        _CIRCULAR_DEFINITION_FONT in paths
        and _CIRCULAR_DEFINITION_INTERVAL not in paths
    ):
        font_size = dict(validated)[_CIRCULAR_DEFINITION_FONT]
        validated.append(
            (
                _CIRCULAR_DEFINITION_INTERVAL,
                circular_definition_interval_for_font(cast(float, font_size)),
            )
        )

    # Replacing filtering.raw first makes typed sibling paths deterministic,
    # independent of the input mapping's insertion order.
    validated.sort(key=lambda item: item[0] != "labels.filtering.raw")
    for path, value in validated:
        _set_raw_config_path(updated, path, value)

    # Ruler ticks and labels drawn on the Linear axis follow the axis color
    # unless the same overrides set them (the documented CLI contract). Like
    # the interval above, this is the one rule for the CLI, API, and Web.
    if dict(validated).get(_LINEAR_RULER_ON_AXIS) is True and linear_axis_ruler_applies(
        show_scale=raw_config_value(updated, "objects.scale.show"),
        scale_style=raw_config_value(updated, "objects.scale.style"),
        track_layout=raw_config_value(updated, "canvas.linear.track_layout"),
    ):
        axis_color = raw_config_value(updated, _LINEAR_AXIS_COLOR)
        for path in LINEAR_AXIS_RULER_COLOR_PATHS:
            if path not in paths and axis_color is not None:
                _set_raw_config_path(updated, path, axis_color)
    return updated


def raw_config_value(raw_config: Mapping[str, Any], path: str) -> object:
    value: object = raw_config
    for key in path.split("."):
        if not isinstance(value, MappingABC):
            return None
        value = value.get(key)
    return value


def modify_config_dict(
    config_dict: Mapping[str, Any],
    overrides: Mapping[str, object] | None = None,
) -> dict[str, Any]:
    """Apply canonical dotted leaf overrides to a raw configuration.

    Accepted paths are derived recursively from the ``GbdrawConfig`` dataclass
    hierarchy. Flat aliases are intentionally not accepted.
    """

    if not isinstance(config_dict, Mapping):
        raise ValidationError("config_dict must be a mapping.")

    # Validate the source before updating it, while preserving raw top-level
    # metadata that is outside the typed rendering configuration.
    try:
        GbdrawConfig.from_dict(config_dict)
    except ValidationError:
        raise
    except (KeyError, TypeError, ValueError) as exc:
        raise ValidationError(f"Invalid configuration: {exc}") from exc

    updated = _apply_validated_config_overrides(config_dict, overrides)

    try:
        GbdrawConfig.from_dict(updated)
    except ValidationError:
        raise
    except (KeyError, TypeError, ValueError) as exc:
        raise ValidationError(
            f"Invalid value for config override: {exc}"
        ) from exc
    return updated


__all__ = [
    "canonical_config_override_paths",
    "checked_config_overrides",
    "config_paths_reading_unset_spellings",
    "config_to_raw_dict",
    "modify_config_dict",
    "raw_config_value",
    "validate_config_overrides",
    "with_config_overrides",
    "with_fit_row_overrides",
]
