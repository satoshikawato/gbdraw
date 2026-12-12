from __future__ import annotations

from dataclasses import dataclass, field, replace
from types import MappingProxyType
from typing import Any, Literal, Mapping, Sequence, TypedDict

from .parsing import (
    SHARED_SLOT_PARAM_KEYS,
    CircularTrackSlotParseError,
    feature_density_slot_id,
    feature_density_slot_track_id,
    normalize_dinucleotide_params,
    normalize_dinucleotide_skew_color_params as _normalize_dinucleotide_skew_color_params,
    parse_bool,
    parse_nonnegative_integer,
    parse_track_slot_text,
    reject_unread_slot_params,
    split_kv_list,
    unread_slot_param_keys,
    validate_annotation_slot_side,
    validate_overlay_annotation_anchors,
    with_feature_density_slots,
)
from .scalars import ScalarSpec, parse_optional_pixel
from gbdraw.core.numeric import parse_ascii_integer
from gbdraw.annotations.models import AnnotationTrackParams, annotation_track_params_from_mapping
from gbdraw.annotations.planning import AUTOMATIC_ANNOTATION_LANE_SIDES


CircularTrackRendererName = Literal[
    "features",
    "ticks",
    "dinucleotide_content",
    "dinucleotide_skew",
    "depth",
    "feature_density",
    "sequence_conservation",
    "annotations",
    "spacer",
]

CircularTrackSide = Literal["inside", "outside", "overlay"]

SUPPORTED_CIRCULAR_TRACK_RENDERERS: frozenset[str] = frozenset(
    {
        "features",
        "ticks",
        "dinucleotide_content",
        "dinucleotide_skew",
        "depth",
        "feature_density",
        "sequence_conservation",
        "annotations",
        "spacer",
    }
)

NUMERIC_CIRCULAR_TRACK_RENDERERS: frozenset[str] = frozenset(
    {"dinucleotide_content", "dinucleotide_skew", "depth", "feature_density", "sequence_conservation"}
)

CONSERVATION_CIRCULAR_TRACK_RENDERERS: frozenset[str] = frozenset(
    {"sequence_conservation"}
)

_RENDERER_ALIASES: dict[str, str] = {
    "gc_content": "dinucleotide_content",
    "content": "dinucleotide_content",
    "gc_skew": "dinucleotide_skew",
    "skew": "dinucleotide_skew",
    "conservation": "sequence_conservation",
    "circular_comparison": "sequence_conservation",
}

# Slots with no band an overlay annotation can anchor to or extend to.
_ANCHORLESS_RENDERERS = frozenset({"ticks", "spacer"})

_ORDER_RENDERER_BY_ID: dict[str, str] = {
    "features": "features",
    "ticks": "ticks",
    "depth": "depth",
    "gc_content": "dinucleotide_content",
    "gc_skew": "dinucleotide_skew",
}

_OBSOLETE_GEOMETRY_KEYS = {
    "ri",
    "inner",
    "inner_radius",
    "ro",
    "outer",
    "outer_radius",
}

_OBSOLETE_SPACING_KEYS = {"gap", "gap_after"}
# Retired slot keys that a stored slot text drops and the legacy transport reads past.
_RETIRED_RESERVATION_KEYS = frozenset({"strict", "compress", "reserve"})
# The slot parameter that carries a schema 1-2 slot spacing from the request
# decoder to the slot parser (legacy transport only).
_LEGACY_SPACING_PARAM = "__gbdraw_legacy_spacing"
_OBSOLETE_CAMEL_KEYS = {
    "gapafter",
    "innerradius",
    "outerradius",
}
_GENERIC_LAYOUT_KEYS = {
    "side",
    "r",
    "radius",
    "w",
    "width",
    "spacing",
    "inner_gap_px",
    "outer_gap_px",
    "z",
    "z_index",
    "zindex",
    "strict",
    "compress",
    "reserve",
    "enabled",
    "show",
    "visible",
}
_TICK_SIDE_VALUES = {"inside", "outside", "both", "none"}
_TICK_LABEL_LAYOUT_VALUES = {
    "label_out_tick_in",
    "label_in_tick_out",
    "tick_only",
    "label_only",
}
DEFAULT_TICK_LABEL_LAYOUT = "label_out_tick_in"


class CircularTickLabelLayoutByFeaturePlace(TypedDict):
    """The tick label layout of a ticks row that names none, by its place in the stack relative to the first
    features row: ``before`` it (outside the features) the labels stand outside, next to their ticks and away from
    the features; ``after`` it, the preset's own ticks row (labels inside, ticks outward)."""

    before: str
    after: str


_TICK_LABEL_LAYOUT_BY_FEATURE_PLACE: CircularTickLabelLayoutByFeaturePlace = {
    "before": "label_out_tick_in",
    "after": "label_in_tick_out",
}
_SIDE_VALUES = {"inside", "outside", "overlay"}
# The side a features row draws on for each lane direction; a split row lies on the Axis.
_FEATURE_SIDE_BY_LANE: Mapping[str, str] = MappingProxyType({"inside": "inside", "outside": "outside", "split": "overlay"})
_FEATURE_LANE_BY_SIDE: Mapping[str, str] = MappingProxyType({side: lane for lane, side in _FEATURE_SIDE_BY_LANE.items()})
_FEATURE_LANE_VALUES = set(_FEATURE_SIDE_BY_LANE)

# The params keys each non-annotation Circular renderer reads (OV-477).
_CIRCULAR_SLOT_READ_PARAM_KEYS: Mapping[str, frozenset[str]] = MappingProxyType({
    **SHARED_SLOT_PARAM_KEYS,
    "features": frozenset({"lane_direction", "lanes", "stack_preset", "preset"}),
    "ticks": frozenset({"tick_label_layout", "preset", "track_preset"}),
    "sequence_conservation": frozenset({"track_index", "source_index"}),
})
# A sequence_conservation slot also carries the Web's managed and series_key
# (Owner LP-D66), which released Sessions hold, and does not read them.
_CIRCULAR_SLOT_CARRIED_PARAM_KEYS: Mapping[str, frozenset[str]] = MappingProxyType({
    "sequence_conservation": frozenset({"managed", "series_key"}),
})
# The params keys each non-annotation Circular renderer takes, besides the keys
# every slot carries (`CARRIED_SLOT_PARAM_KEYS`).
_CIRCULAR_SLOT_PARAM_KEYS: Mapping[str, frozenset[str]] = MappingProxyType({
    renderer: keys | _CIRCULAR_SLOT_CARRIED_PARAM_KEYS.get(renderer, frozenset())
    for renderer, keys in _CIRCULAR_SLOT_READ_PARAM_KEYS.items()
})
# The keys each of them takes without reading them (the Web's Source recipe leaves them out).
CIRCULAR_SLOT_UNREAD_PARAM_KEYS = unread_slot_param_keys(
    _CIRCULAR_SLOT_READ_PARAM_KEYS, _CIRCULAR_SLOT_CARRIED_PARAM_KEYS
)


@dataclass(frozen=True)
class CircularTrackSlot:
    """One public radial slot input for a circular diagram."""

    id: str
    renderer: CircularTrackRendererName | str
    enabled: bool = True
    side: str | None = None
    radius: ScalarSpec | None = None
    width: ScalarSpec | None = None
    z: int = 0
    params: Mapping[str, Any] = field(default_factory=dict)
    inner_gap_px: float | None = None
    outer_gap_px: float | None = None


@dataclass(frozen=True)
class _InternalCircularTrackSlot(CircularTrackSlot):
    """Reader/planner-only state that must never be accepted as public params."""

    legacy_spacing: ScalarSpec | None = None
    auto_compress: bool = False
    preferred_anchor_radius: ScalarSpec | None = None
    # Turned off because the record has no data for it (a Depth slot without depth data): a to_slot may name it.
    absent_for_want_of_data: bool = False


def _internal_circular_track_slot(
    slot: CircularTrackSlot,
    *,
    legacy_spacing: ScalarSpec | None = None,
    auto_compress: bool = False,
    preferred_anchor_radius: ScalarSpec | None = None,
    absent_for_want_of_data: bool = False,
) -> _InternalCircularTrackSlot:
    """Attach trusted reader/planner state without exposing private param keys."""

    existing = (
        slot
        if isinstance(slot, _InternalCircularTrackSlot)
        else None
    )
    return _InternalCircularTrackSlot(
        id=slot.id,
        renderer=slot.renderer,
        enabled=slot.enabled,
        side=slot.side,
        radius=slot.radius,
        width=slot.width,
        z=slot.z,
        params=slot.params,
        inner_gap_px=slot.inner_gap_px,
        outer_gap_px=slot.outer_gap_px,
        legacy_spacing=(
            legacy_spacing
            if legacy_spacing is not None
            else (existing.legacy_spacing if existing is not None else None)
        ),
        auto_compress=(
            auto_compress
            or (existing.auto_compress if existing is not None else False)
        ),
        preferred_anchor_radius=(
            preferred_anchor_radius
            if preferred_anchor_radius is not None
            else (
                existing.preferred_anchor_radius
                if existing is not None
                else None
            )
        ),
        absent_for_want_of_data=(
            absent_for_want_of_data or (existing.absent_for_want_of_data if existing is not None else False)
        ),
    )


@dataclass(frozen=True)
class NormalizedCircularTrackSlot:
    slot_index: int
    id: str
    renderer: str
    enabled: bool
    side: str
    radius: ScalarSpec | None
    width: ScalarSpec | None
    legacy_spacing: ScalarSpec | None
    inner_gap_px: float | None
    outer_gap_px: float | None
    z: int
    compress: bool
    reserve: bool
    params: Mapping[str, Any]
    annotation: AnnotationTrackParams | None = None
    preferred_anchor_radius: ScalarSpec | None = None


def _normalize_renderer(raw: str) -> str:
    renderer = str(raw).strip().lower()
    return _RENDERER_ALIASES.get(renderer, renderer)




def _normalize_side_value(raw: object, *, field_name: str = "side") -> str:
    side = str(raw).strip().lower()
    if side not in _SIDE_VALUES:
        raise ValueError(f"{field_name} must be one of inside, outside, overlay")
    return side


def _normalize_tick_side(raw: object, *, field_name: str) -> str:
    side = str(raw).strip().lower()
    if side not in _TICK_SIDE_VALUES:
        raise ValueError(f"{field_name} must be one of inside, outside, both, none")
    return side


def normalize_tick_label_layout(raw: object | None) -> str:
    layout = str(raw or DEFAULT_TICK_LABEL_LAYOUT).strip().lower()
    if layout not in _TICK_LABEL_LAYOUT_VALUES:
        raise ValueError(
            "tick_label_layout must be one of "
            "label_out_tick_in, label_in_tick_out, tick_only, label_only"
        )
    return layout


def tick_sides_for_tick_label_layout(layout: object | None, side: object | None = None) -> tuple[str, str]:
    normalized_layout = normalize_tick_label_layout(layout)
    normalized_side = _normalize_side_value(side) if side is not None else "inside"
    single_side = "outside" if normalized_side == "outside" else "inside"
    if normalized_layout == "label_out_tick_in":
        return "outside", "inside"
    if normalized_layout == "label_in_tick_out":
        return "inside", "outside"
    if normalized_layout == "tick_only":
        return "none", single_side
    return single_side, "none"


def tick_label_layout_from_sides(label_side: object, tick_side: object) -> str:
    label = _normalize_tick_side(label_side, field_name="label_side")
    tick = _normalize_tick_side(tick_side, field_name="tick_side")
    if label == "outside" and tick == "inside":
        return "label_out_tick_in"
    if label == "inside" and tick == "outside":
        return "label_in_tick_out"
    if label == "none" and tick != "none":
        return "tick_only"
    if label != "none" and tick == "none":
        return "label_only"
    return DEFAULT_TICK_LABEL_LAYOUT


def circular_tick_label_layout_for_place(slot_index: int, feature_index: int | None) -> str:
    """The layout a ticks row that names none is drawn with, by its place before or after the features row."""

    if feature_index is None:
        return DEFAULT_TICK_LABEL_LAYOUT
    return _TICK_LABEL_LAYOUT_BY_FEATURE_PLACE["before" if slot_index < feature_index else "after"]


def _normalize_feature_lane(raw: object) -> str:
    lane = str(raw).strip().lower()
    if lane not in _FEATURE_LANE_VALUES:
        raise ValueError("lane_direction must be one of inside, outside, split")
    return lane


def circular_feature_side_for_lane(raw_lane: object) -> str | None:
    """The side a features row with lane direction ``raw_lane`` draws on, or None for no or an unknown lane."""

    if raw_lane is None:
        return None
    return _FEATURE_SIDE_BY_LANE.get(str(raw_lane).strip().lower())


def _feature_placement_as_stated(
    side: str | None,
    params: Mapping[str, object],
) -> tuple[str | None, dict[str, object]]:
    """The side and params a features row is stored with: a row that states its lane or its side states both.

    The lane is ``lane_direction`` (or its alias ``lanes``, stored as ``lane_direction``). The one not stated is
    the one the stated one implies, as the row is drawn (``_normalized_feature_side_and_params``). A row that
    states neither keeps neither, since the track type and the Axis index place it when it is drawn; an unknown
    or conflicting value is kept for the drawing's check to refuse.
    """

    stored = dict(params)
    raw_lane = stored.get("lane_direction", stored.get("lanes"))
    lane = None if raw_lane is None else str(raw_lane).strip().lower()
    if lane is not None and lane in _FEATURE_SIDE_BY_LANE:
        stored.pop("lanes", None)
        stored["lane_direction"] = lane
        return (_FEATURE_SIDE_BY_LANE[lane] if side is None else side), stored
    if raw_lane is None and side is not None and side in _FEATURE_LANE_BY_SIDE:
        stored["lane_direction"] = _FEATURE_LANE_BY_SIDE[side]
    return side, stored


def _migrate_legacy_circular_track_slot_spec(spec: str) -> str:
    """Move retired Circular slot fields of a stored slot text into the private
    persisted-data transport (Session requests and recorded CLI invocations).
    """

    head, separator, options = str(spec).partition("@")
    if not separator:
        return str(spec)
    migrated: list[str] = []
    for raw_part in options.split(","):
        part = raw_part.strip()
        if not part or "=" not in part:
            migrated.append(part)
            continue
        raw_key, raw_value = part.split("=", 1)
        key = raw_key.strip().lower()
        if key in _RETIRED_RESERVATION_KEYS:
            continue
        if key == "spacing":
            migrated.append(f"{_LEGACY_SPACING_PARAM}={raw_value.strip()}")
        else:
            migrated.append(part)
    return head if not migrated else f"{head}@{','.join(migrated)}"


@dataclass(slots=True)
class _SlotTextFields:
    """The slot fields of one Circular slot text, as its options set them in order."""

    id: str
    renderer: str
    enabled: bool = True
    side: str | None = None
    radius: ScalarSpec | None = None
    width: ScalarSpec | None = None
    z: int = 0
    params: dict[str, object] = field(default_factory=dict)
    inner_gap_px: float | None = None
    outer_gap_px: float | None = None
    legacy_spacing: ScalarSpec | None = None


def _read_slot_field(fields: _SlotTextFields, key: str, value: str) -> bool:
    """Read an option that sets a slot field; False when `key` names no slot field."""

    if key == "id":
        fields.id = value
    elif key in {"renderer", "type"}:
        fields.renderer = _normalize_renderer(value)
        if fields.renderer not in SUPPORTED_CIRCULAR_TRACK_RENDERERS:
            raise ValueError(f"unknown circular track renderer '{fields.renderer}'")
    elif key in {"enabled", "show", "visible"}:
        fields.enabled = parse_bool(value)
    elif key in {"z", "z_index", "zindex"}:
        parsed_z = parse_ascii_integer(value)
        if parsed_z is None:
            raise ValueError(f"z must be an integer, got {value!r}")
        fields.z = parsed_z
    elif key in {"r", "radius"}:
        fields.radius = ScalarSpec.parse(value)
    elif key in {"w", "width"}:
        fields.width = ScalarSpec.parse(value)
    elif key == "inner_gap_px":
        fields.inner_gap_px = parse_optional_pixel(value, field_name="inner_gap_px", allow_zero=True)
    elif key == "outer_gap_px":
        fields.outer_gap_px = parse_optional_pixel(value, field_name="outer_gap_px", allow_zero=True)
    elif key == "side":
        fields.side = _normalize_side_value(value)
    else:
        return False
    return True


def _read_retired_slot_key(
    fields: _SlotTextFields, raw_key: str, key: str, value: str, *, allow_legacy_transport: bool
) -> bool:
    """Read a retired slot key; False when `key` is not one.

    The legacy transport takes a spacing as the slot's legacy spacing and reads
    past the reservation keys; a fresh slot text refuses both, and every slot
    text refuses the retired geometry and gap keys.
    """

    if key == "spacing":
        if not allow_legacy_transport:
            raise ValueError("'spacing' is no longer supported; use inner_gap_px and outer_gap_px")
        fields.legacy_spacing = ScalarSpec.parse(value)
    elif key == _LEGACY_SPACING_PARAM:
        if not allow_legacy_transport:
            raise ValueError("private legacy spacing transport is not accepted by fresh track slots")
        fields.legacy_spacing = ScalarSpec.parse(value)
    elif key in _OBSOLETE_GEOMETRY_KEYS:
        raise ValueError(f"'{key}' is no longer supported; use r=<radius> with w=<width>")
    elif key in {"innerradius", "outerradius"}:
        raise ValueError(f"'{raw_key}' is no longer supported; use r=<radius> with w=<width>")
    elif key in _OBSOLETE_SPACING_KEYS or key == "gapafter":
        raise ValueError(f"'{key}' is no longer supported; use inner_gap_px and outer_gap_px")
    elif key in _RETIRED_RESERVATION_KEYS:
        if not allow_legacy_transport:
            raise ValueError(f"'{key}' is no longer supported; geometry and reservation are derived from side")
    else:
        return False
    return True


def _read_slot_param(params: dict[str, object], raw_key: str, key: str, value: str) -> None:
    """Store an option that is a renderer param; `dinucleotide` is stored as `nt`."""

    if key in {"nt", "dinucleotide"}:
        params["nt"] = value
    elif key.startswith("_"):
        raise ValueError(f"private circular track parameter '{raw_key}' is not supported")
    else:
        params[key] = value


def _read_slot_options(fields: _SlotTextFields, opts: str, *, allow_legacy_transport: bool) -> None:
    """Read the `key=value` options of a slot text in order: a slot field, a retired key, or a renderer param."""

    for raw_key, raw_value in split_kv_list(opts):
        key = raw_key.strip().lower()
        value = raw_value.strip()
        if not (
            _read_slot_field(fields, key, value)
            or _read_retired_slot_key(fields, raw_key, key, value, allow_legacy_transport=allow_legacy_transport)
        ):
            _read_slot_param(fields.params, raw_key, key, value)


def _renderer_params(renderer: str, params: dict[str, object], raw: str) -> dict[str, object]:
    """A slot's params as its renderer stores them: a dinucleotide slot's pair once, as a validated `nt`, and a skew
    slot's high and low colors as its positive and negative colors. A refusal names the slot by `raw`."""

    if renderer in {"dinucleotide_content", "dinucleotide_skew"}:
        try:
            params = normalize_dinucleotide_params(params)
        except Exception as exc:
            raise CircularTrackSlotParseError(str(exc), raw) from exc
    if renderer == "dinucleotide_skew":
        params = _normalize_dinucleotide_skew_color_params(params)
    return params


def _checked_slot(slot: CircularTrackSlot, legacy_spacing: ScalarSpec | None, raw: str) -> CircularTrackSlot:
    """The slot, with its legacy spacing attached, once it passes the checks of a slot list of its own.
    A refusal names the slot by `raw`."""

    if legacy_spacing is not None:
        slot = _internal_circular_track_slot(slot, legacy_spacing=legacy_spacing)
    try:
        _normalize_circular_track_slots([slot])
    except Exception as exc:
        raise CircularTrackSlotParseError(str(exc), raw) from exc
    return slot


def parse_circular_track_slot(
    raw: str,
    *,
    _allow_legacy_transport: bool = False,
) -> CircularTrackSlot:
    """Parse `<slot_id>:<renderer>@key=value,...` into a slot input object."""

    original, slot_id, renderer_raw, opts = parse_track_slot_text(
        raw,
        mode="circular",
        error_type=CircularTrackSlotParseError,
    )
    renderer = _normalize_renderer(renderer_raw)
    if renderer not in SUPPORTED_CIRCULAR_TRACK_RENDERERS:
        raise CircularTrackSlotParseError(f"unknown circular track renderer '{renderer}'", original)

    fields = _SlotTextFields(id=slot_id, renderer=renderer)
    if opts:
        try:
            _read_slot_options(fields, opts, allow_legacy_transport=_allow_legacy_transport)
        except Exception as exc:
            raise CircularTrackSlotParseError(str(exc), original) from exc

    if not fields.id:
        raise CircularTrackSlotParseError("missing circular track slot id", original)
    slot = CircularTrackSlot(
        id=fields.id,
        renderer=fields.renderer,
        enabled=fields.enabled,
        side=fields.side,
        radius=fields.radius,
        width=fields.width,
        z=fields.z,
        params=_renderer_params(fields.renderer, fields.params, original),
        inner_gap_px=fields.inner_gap_px,
        outer_gap_px=fields.outer_gap_px,
    )
    return _checked_slot(slot, fields.legacy_spacing, original)


def parse_circular_track_slots(
    specs: Sequence[str | CircularTrackSlot],
    *,
    _allow_legacy_transport: bool = False,
) -> list[CircularTrackSlot]:
    """Parse and validate circular slot specs."""

    out: list[CircularTrackSlot] = []
    seen: set[str] = set()
    for item in specs:
        if isinstance(item, CircularTrackSlot):
            renderer = _normalize_renderer(str(item.renderer))
            params = {str(key): value for key, value in dict(item.params or {}).items()}
            legacy_spacing: ScalarSpec | None = None
            if _allow_legacy_transport:
                legacy_spacing_raw = params.pop(_LEGACY_SPACING_PARAM, None)
                if legacy_spacing_raw is not None:
                    legacy_spacing = (
                        legacy_spacing_raw
                        if isinstance(legacy_spacing_raw, ScalarSpec)
                        else ScalarSpec.parse(legacy_spacing_raw)
                    )
            label = str(item.id)
            params = _renderer_params(renderer, params, label)
            slot = _checked_slot(replace(item, renderer=renderer, params=params), legacy_spacing, label)
        else:
            slot = parse_circular_track_slot(
                str(item),
                _allow_legacy_transport=_allow_legacy_transport,
            )
        if slot.id in seen:
            raise CircularTrackSlotParseError("duplicate circular track slot id", slot.id)
        seen.add(slot.id)
        out.append(slot)
    normalize_listed_circular_track_slots(out)
    return out


def _normalized_feature_side_and_params(slot: CircularTrackSlot, params: dict[str, Any]) -> tuple[str, bool, dict[str, Any]]:
    raw_lane = params.get("lane_direction", params.get("lanes"))
    raw_side = slot.side

    lane: str | None = _normalize_feature_lane(raw_lane) if raw_lane is not None else None
    side: str | None = _normalize_side_value(raw_side) if raw_side is not None else None

    if lane is None and side is None:
        side = circular_slot_default_side("features")
        lane = _FEATURE_LANE_BY_SIDE[side]
    elif lane is None:
        lane = _FEATURE_LANE_BY_SIDE[str(side)]
    elif side is None:
        side = _FEATURE_SIDE_BY_LANE[lane]
    elif side != _FEATURE_SIDE_BY_LANE[lane]:
        raise ValueError(
            f"features slot '{slot.id}' has conflicting side={side!r} and lane_direction={lane!r}"
        )

    params.pop("lanes", None)
    params["lane_direction"] = lane
    return str(side), side == "overlay", params


def circular_slot_default_side(renderer: str) -> str:
    """The side a row of ``renderer`` that states none is drawn at: inside, and for a set's annotations row the side
    of the set's automatic row (the Web reads the same constant)."""

    return AUTOMATIC_ANNOTATION_LANE_SIDES["circular"] if renderer == "annotations" else "inside"


def circular_feature_default_lane() -> str:
    """The lane a features row that states neither side nor lane is drawn in: the lane of its default side."""

    return _FEATURE_LANE_BY_SIDE[circular_slot_default_side("features")]


def _axis_derived_side(slot_index: int, axis_index: int) -> str:
    return "outside" if int(slot_index) < int(axis_index) else "inside"


def _axis_side_conflict_message(slot: CircularTrackSlot, derived_side: str, explicit_side: str) -> str:
    return (
        f"--circular_track_axis_index places slot '{slot.id}' {derived_side}, "
        f"but the slot specifies side={explicit_side}. Remove side= or move the Axis boundary."
    )


def _slot_with_axis_derived_side(slot: CircularTrackSlot, slot_index: int, axis_index: int) -> CircularTrackSlot:
    """Return a transient slot whose side/lane matches an explicit axis boundary."""

    if not slot.enabled:
        return slot

    derived_side = _axis_derived_side(slot_index, axis_index)
    renderer = _normalize_renderer(str(slot.renderer))
    params = {str(key): value for key, value in dict(slot.params or {}).items()}
    explicit_side = _normalize_side_value(slot.side) if slot.side is not None else None

    if renderer == "features":
        raw_lane = params.get("lane_direction", params.get("lanes"))
        lane = _normalize_feature_lane(raw_lane) if raw_lane is not None else None
        # A row on the Axis states the split lane, side=overlay, or both.
        if lane == "split" or (lane is None and explicit_side == "overlay"):
            if explicit_side is not None and explicit_side != "overlay":
                raise ValueError(
                    f"--circular_track_axis_index places split feature slot '{slot.id}' on the Axis, "
                    f"but the slot specifies side={explicit_side}. Use side=overlay or remove side=."
                )
            params.pop("lanes", None)
            params["lane_direction"] = "split"
            return replace(slot, renderer=renderer, side="overlay", params=params)
        if lane in {"inside", "outside"} and lane != derived_side:
            raise ValueError(
                f"--circular_track_axis_index places feature slot '{slot.id}' {derived_side}, "
                f"but the slot specifies lane_direction={lane}. Remove lane_direction= or move the Axis boundary."
            )
        if explicit_side is not None and explicit_side != derived_side:
            raise ValueError(_axis_side_conflict_message(slot, derived_side, explicit_side))
        params.pop("lanes", None)
        params["lane_direction"] = lane or derived_side
        return replace(slot, renderer=renderer, side=derived_side, params=params)

    if renderer in {"ticks", "annotations"} and explicit_side == "overlay":
        return replace(slot, renderer=renderer, side="overlay", params=params)

    if explicit_side is not None and explicit_side != derived_side:
        raise ValueError(_axis_side_conflict_message(slot, derived_side, explicit_side))
    return replace(slot, renderer=renderer, side=derived_side, params=params)


def circular_track_slots_with_axis_side(
    slots: Sequence[CircularTrackSlot],
    axis_index: int,
) -> list[CircularTrackSlot]:
    """Derive transient slot sides from an explicit circular Axis boundary."""

    if not isinstance(axis_index, int):
        raise ValueError("--circular_track_axis_index must be an integer")
    if axis_index < 0 or axis_index > len(slots):
        raise ValueError(
            f"--circular_track_axis_index must be between 0 and the number of circular track slots ({len(slots)})"
        )
    return [
        _slot_with_axis_derived_side(slot, slot_index, axis_index)
        for slot_index, slot in enumerate(slots)
    ]


def circular_track_slots_as_written(
    slots: Sequence[CircularTrackSlot],
    axis_index: int | None,
) -> list[CircularTrackSlot]:
    """The slots a request is written with: each row states the placement it is drawn with, as the Web writes it.

    With an Axis index every row states the side of its place (``circular_track_slots_with_axis_side``). Without
    one, a features row that states its lane or its side states both, and the other rows keep their side: the request
    writer has stated first the side the track type draws each row at (``circular_track_slots_with_drawn_sides``). A
    ticks row that names no layout states the layout of its place by the features row.
    """

    rows = list(slots) if axis_index is None else circular_track_slots_with_axis_side(slots, axis_index)
    feature_index = next(
        (index for index, slot in enumerate(rows) if slot.enabled and _normalize_renderer(str(slot.renderer)) == "features"),
        None,
    )
    written: list[CircularTrackSlot] = []
    for index, slot in enumerate(rows):
        renderer = _normalize_renderer(str(slot.renderer))
        params = dict(slot.params or {})
        if renderer == "features":
            side, params = _feature_placement_as_stated(
                None if slot.side is None else str(slot.side).strip().lower(), params
            )
            slot = replace(slot, side=side)
        elif renderer == "ticks" and "tick_label_layout" not in params:
            params["tick_label_layout"] = circular_tick_label_layout_for_place(
                index, feature_index if slot.enabled else None
            )
        written.append(replace(slot, params=params))
    return written


def _reject_retired_tick_params(params: Mapping[str, object]) -> None:
    lowered_keys = {str(key).strip().lower() for key in params}
    if "axis" in lowered_keys:
        raise ValueError("ticks slots no longer accept 'axis'; the circular axis is fixed and not a slot")
    if "label_side" in lowered_keys or "tick_side" in lowered_keys:
        raise ValueError("ticks slots use tick_label_layout; label_side and tick_side are no longer supported")


def _normalize_circular_track_slots(
    slots: Sequence[CircularTrackSlot],
) -> list[NormalizedCircularTrackSlot]:
    """Normalize each slot; the callers check the overlay references between slots."""

    normalized: list[NormalizedCircularTrackSlot] = []
    seen: set[str] = set()
    for slot_index, slot in enumerate(slots):
        if slot.id in seen:
            raise ValueError(f"duplicate circular track slot id: {slot.id}")
        seen.add(str(slot.id))
        renderer = _normalize_renderer(str(slot.renderer))
        if renderer not in SUPPORTED_CIRCULAR_TRACK_RENDERERS:
            raise ValueError(f"unknown circular track renderer: {slot.renderer}")

        raw_params = {str(key): value for key, value in dict(slot.params or {}).items()}
        internal_slot = (
            slot
            if isinstance(slot, _InternalCircularTrackSlot)
            else None
        )
        legacy_spacing = (
            internal_slot.legacy_spacing
            if internal_slot is not None
            else None
        )
        for raw_key in raw_params:
            key = raw_key.strip()
            normalized_key = key.lower()
            if normalized_key.startswith("_"):
                raise ValueError(
                    f"circular track slot '{slot.id}' contains private "
                    f"parameter '{raw_key}', which is not accepted by fresh slots"
                )
            if (
                normalized_key in _OBSOLETE_CAMEL_KEYS
                or normalized_key in _GENERIC_LAYOUT_KEYS
                or normalized_key in _OBSOLETE_GEOMETRY_KEYS
                or normalized_key in _OBSOLETE_SPACING_KEYS
            ):
                raise ValueError(
                    f"circular track slot '{slot.id}' stores generic layout field '{raw_key}' in params; "
                    "use slot-level radius, width, inner_gap_px, outer_gap_px, side, and z fields"
                )
        if renderer == "ticks":
            _reject_retired_tick_params(raw_params)
        if renderer != "annotations":
            reject_unread_slot_params(
                raw_params, mode="circular", slot_id=str(slot.id), renderer=renderer, accepted=_CIRCULAR_SLOT_PARAM_KEYS
            )
        if not slot.enabled:
            continue
        params = dict(raw_params)
        side = _normalize_side_value(slot.side) if slot.side is not None else circular_slot_default_side(renderer)
        reserve = side == "overlay"
        annotation_params: AnnotationTrackParams | None = None

        if renderer == "features":
            side, reserve, params = _normalized_feature_side_and_params(slot, params)
        elif renderer == "ticks":
            params["tick_label_layout"] = normalize_tick_label_layout(params.get("tick_label_layout"))
        elif renderer == "sequence_conservation":
            if side == "overlay":
                raise ValueError("sequence_conservation slots cannot use side=overlay")
        elif renderer in NUMERIC_CIRCULAR_TRACK_RENDERERS:
            if renderer in {"dinucleotide_content", "dinucleotide_skew"}:
                params = normalize_dinucleotide_params(params)
            if renderer == "dinucleotide_skew":
                params = _normalize_dinucleotide_skew_color_params(params)
            elif renderer == "feature_density":
                params["track"] = feature_density_slot_track_id(str(slot.id), params)
            elif renderer == "depth" and "track_index" in params:
                raw_track_index = params["track_index"]
                try:
                    params["track_index"] = parse_nonnegative_integer(
                        raw_track_index,
                        field_name=f"depth slot '{slot.id}' track_index",
                    )
                except (TypeError, ValueError) as exc:
                    raise ValueError(
                        f"depth slot '{slot.id}' has invalid track_index={raw_track_index!r}"
                    ) from exc
        elif renderer == "annotations":
            annotation_params = annotation_track_params_from_mapping(params)
            reserve = side != "overlay"
            validate_annotation_slot_side(str(slot.id), side, annotation_params)

        auto_compress = (
            internal_slot.auto_compress
            if internal_slot is not None
            else False
        )
        inner_gap_px = (
            parse_optional_pixel(
                slot.inner_gap_px, field_name="inner_gap_px", allow_zero=True
            )
            if slot.inner_gap_px is not None
            else None
        )
        outer_gap_px = (
            parse_optional_pixel(
                slot.outer_gap_px, field_name="outer_gap_px", allow_zero=True
            )
            if slot.outer_gap_px is not None
            else None
        )
        # An Auto width compresses like Auto, also on a row with a radius (GX-17).
        compress = (
            renderer in NUMERIC_CIRCULAR_TRACK_RENDERERS
            and side == "inside"
            and (slot.width is None or auto_compress)
        )

        normalized.append(
            NormalizedCircularTrackSlot(
                slot_index=int(slot_index),
                id=str(slot.id),
                renderer=renderer,
                enabled=True,
                side=side,
                radius=slot.radius,
                width=slot.width,
                legacy_spacing=legacy_spacing,
                inner_gap_px=inner_gap_px,
                outer_gap_px=outer_gap_px,
                z=int(slot.z),
                compress=compress,
                reserve=reserve,
                params=params,
                annotation=annotation_params,
                preferred_anchor_radius=(
                    internal_slot.preferred_anchor_radius
                    if internal_slot is not None
                    else None
                ),
            )
        )
    return normalized


def normalize_circular_track_slots(
    slots: Sequence[CircularTrackSlot],
) -> list[NormalizedCircularTrackSlot]:
    """Validate and normalize a complete circular track-slot list."""

    normalized = _normalize_circular_track_slots(slots)
    validate_overlay_annotation_anchors(
        normalized,
        anchorless_renderers=_ANCHORLESS_RENDERERS,
        absent_ids={
            str(slot.id)
            for slot in slots
            if isinstance(slot, _InternalCircularTrackSlot) and slot.absent_for_want_of_data
        },
    )
    return normalized


def normalize_listed_circular_track_slots(
    slots: Sequence[CircularTrackSlot],
    axis_index: int | None = None,
) -> list[NormalizedCircularTrackSlot]:
    """Validate and normalize a slot list as given, before the drawing adds its comparison rings.

    An overlay reference to a slot id the list does not hold is checked when
    the drawing's list is complete (``normalize_circular_track_slots``), so it
    may name a ring the drawing adds (OV-2810).
    """

    if axis_index is not None:
        slots = circular_track_slots_with_axis_side(slots, axis_index)
    normalized = _normalize_circular_track_slots(slots)
    validate_overlay_annotation_anchors(
        normalized,
        anchorless_renderers=_ANCHORLESS_RENDERERS,
        listed_ids={str(slot.id) for slot in slots},
    )
    return normalized


def normalize_circular_track_slots_with_axis(
    slots: Sequence[CircularTrackSlot],
    axis_index: int | None = None,
) -> list[NormalizedCircularTrackSlot]:
    """Normalize circular slots, optionally deriving side from an explicit Axis index."""

    if axis_index is None:
        return normalize_circular_track_slots(slots)
    return normalize_circular_track_slots(circular_track_slots_with_axis_side(slots, axis_index))


def circular_feature_density_slot(track_id: str) -> CircularTrackSlot:
    """The slot that draws feature density track ``track_id`` in a Circular stack the reader did not write."""

    return CircularTrackSlot(id=feature_density_slot_id(track_id), renderer="feature_density", params={"track": track_id})


def default_circular_track_slots(
    *,
    show_features: bool = True,
    show_ticks: bool = True,
    show_depth: bool = False,
    depth_track_count: int = 1,
    show_gc: bool = True,
    show_skew: bool = True,
    dinucleotide: str = "GC",
    feature_density_track_ids: Sequence[str] = (),
    gc_width: ScalarSpec | None = None,
) -> list[CircularTrackSlot]:
    """Return the default circular slot input list: with a slot per feature density track
    (``with_feature_density_slots``), and the GC content slot ``gc_width`` wide when it is given."""

    slots: list[CircularTrackSlot] = []
    nt = str(dinucleotide or "GC").upper()
    if show_features:
        slots.append(
            CircularTrackSlot(
                id="features",
                renderer="features",
            )
        )
    if show_ticks:
        slots.append(
            CircularTrackSlot(
                id="ticks",
                renderer="ticks",
            )
        )
    if show_depth:
        count = max(1, int(depth_track_count))
        if count == 1:
            slots.append(CircularTrackSlot(id="depth", renderer="depth", params={"track_index": 0}))
        else:
            for index in range(count):
                slots.append(
                    CircularTrackSlot(
                        id=f"depth_{index + 1}",
                        renderer="depth",
                        params={"track_index": index},
                    )
                )
    if show_gc:
        slots.append(
            CircularTrackSlot(id="gc_content", renderer="dinucleotide_content", width=gc_width, params={"nt": nt})
        )
    if show_skew:
        slots.append(CircularTrackSlot(id="gc_skew", renderer="dinucleotide_skew", params={"nt": nt}))
    return with_feature_density_slots(slots, feature_density_track_ids, circular_feature_density_slot)


def circular_track_slots_from_order(
    order: str | Sequence[str],
    *,
    show_features: bool = True,
    show_ticks: bool = True,
    show_depth: bool = False,
    depth_track_count: int = 1,
    show_gc: bool = True,
    show_skew: bool = True,
    dinucleotide: str = "GC",
) -> list[CircularTrackSlot]:
    """Expand a comma-separated slot order into explicit slot inputs."""

    enabled = {
        "features": show_features,
        "ticks": show_ticks,
        "depth": show_depth,
        "gc_content": show_gc,
        "gc_skew": show_skew,
    }
    nt = str(dinucleotide or "GC").upper()
    items = order.split(",") if isinstance(order, str) else list(order)
    slots: list[CircularTrackSlot] = []
    seen: set[str] = set()
    for raw in items:
        slot_id = str(raw).strip()
        if not slot_id:
            continue
        if slot_id in seen:
            raise ValueError(f"duplicate circular slot id in order: {slot_id}")
        if slot_id not in _ORDER_RENDERER_BY_ID:
            raise ValueError(f"unknown circular slot id in order: {slot_id}")
        seen.add(slot_id)
        if not enabled.get(slot_id, True):
            continue
        params: dict[str, Any] = {}
        renderer = _ORDER_RENDERER_BY_ID[slot_id]
        if renderer in {"dinucleotide_content", "dinucleotide_skew"}:
            params["nt"] = nt
        if renderer == "depth" and int(depth_track_count) > 1:
            for track_index in range(int(depth_track_count)):
                slots.append(
                    CircularTrackSlot(
                        id=f"depth_{track_index + 1}",
                        renderer=renderer,
                        params={"track_index": track_index},
                    )
                )
        else:
            if renderer == "depth":
                params["track_index"] = 0
            slots.append(
                CircularTrackSlot(
                    id=slot_id,
                    renderer=renderer,
                    params=params,
                )
            )
    return slots


__all__ = [
    "CircularTrackRendererName",
    "CircularTrackSide",
    "CircularTrackSlot",
    "CircularTrackSlotParseError",
    "NormalizedCircularTrackSlot",
    "CONSERVATION_CIRCULAR_TRACK_RENDERERS",
    "SUPPORTED_CIRCULAR_TRACK_RENDERERS",
    "circular_feature_default_lane",
    "circular_feature_side_for_lane",
    "circular_slot_default_side",
    "circular_track_slots_as_written",
    "circular_tick_label_layout_for_place",
    "circular_track_slots_with_axis_side",
    "circular_track_slots_from_order",
    "circular_feature_density_slot",
    "default_circular_track_slots",
    "normalize_circular_track_slots",
    "normalize_circular_track_slots_with_axis",
    "normalize_listed_circular_track_slots",
    "parse_circular_track_slot",
    "parse_circular_track_slots",
]
