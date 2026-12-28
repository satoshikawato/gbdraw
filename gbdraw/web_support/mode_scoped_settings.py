"""The registry of mode-scoped Web settings (Session 46, PD-OI-090).

Session 46 keeps every diagram setting and editor edit per diagram mode in
``modes.circular`` and ``modes.linear``. Each slice holds the Web draft parts
named by the rows below and nothing else: a ``config`` with its ``form``,
``adv``, and ``losat`` groups, ``features``, the Legend part of
``editorState`` (with ``featureStrokes``), and a few ``ui`` keys.

A row is ``{domain, path, modes, key, migrate, since}``:

- ``domain``: the slice container that holds the value (``config.form``,
  ``config``, ``editorState.legend``, ...).
- ``path``: the key of the value inside ``domain``.
- ``modes``: ``both``, or the one mode a MODE-ONLY value belongs to.
- ``key``: for a keyed-row domain, how a row's key is formed (rows are compared
  entry by entry by the multi-drawing step (PD-OI-090)); otherwise ``None``.
- ``migrate``: the token by which the split of a Session 27-44 draft fills the
  two slices (``MIGRATION_TOKENS``).
- ``since``: the first Session version whose slices hold the row. A reader
  admits a row only in a Session of that version or later
  (``slice_containers``): a Session written before it holds no such field.

The Web reads the same rows from ``gbdraw/web/js/mode-scoped-settings.generated.js``,
which ``tools/generate_mode_scoped_settings.py`` writes from this module.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Literal

DiagramMode = Literal["circular", "linear"]
RowModes = Literal["both", "circular", "linear"]

DIAGRAM_MODES: tuple[DiagramMode, ...] = ("circular", "linear")
# The first Session version that keeps each mode's draft in a slice (``modes``).
MODE_SCOPED_FIRST_SESSION_VERSION = 46
# The revision of Phase E's registry table (``registry-v46.tsv``) these rows follow.
MODE_SCOPED_SETTINGS_REVISION = 5

# The split tokens (Phase E plan 4.2):
#   copy            the value goes to both slices.
#   own             the value goes to the slice of the row's mode only.
#   profile         the active mode's slice takes the flat value; the other
#                   slice takes the saved mode profile of that mode.
#   layout          ui.layoutPreferences: each mode's slot goes to its slice.
#   show-if-source  Show Depth stays on only in a mode with a Depth source.
#   depth           copied, then trimmed to each mode's Depth source width.
#   result-mode     the value goes to the slice of the saved Result's mode.
#   by-scope        each row goes to the slice its ``scope`` names.
#   by-side         each placement row goes to its side's mode; Main to both.
#   by-leaf         each override leaf goes to the modes that own its path.
#   by-binding      an annotation bound to one mode's record goes to that
#                   mode; the others go to both slices.
MIGRATION_TOKENS = frozenset(
    {
        "copy",
        "own",
        "profile",
        "layout",
        "show-if-source",
        "depth",
        "result-mode",
        "by-scope",
        "by-side",
        "by-leaf",
        "by-binding",
    }
)


@dataclass(frozen=True)
class ModeScopedSetting:
    """One registry row: a value that each mode's slice holds on its own."""

    domain: str
    path: str
    modes: RowModes
    key: str | None
    migrate: str
    since: int = MODE_SCOPED_FIRST_SESSION_VERSION

    def to_json(self) -> dict[str, Any]:
        return {
            "domain": self.domain,
            "path": self.path,
            "modes": self.modes,
            "key": self.key,
            "migrate": self.migrate,
            "since": self.since,
        }


def _rows(
    domain: str, *entries: tuple[str, RowModes, str] | tuple[str, RowModes, str, int]
) -> tuple[ModeScopedSetting, ...]:
    """Rows of ``domain``: ``(path, modes, migrate)``, with ``since`` as a fourth item when it is not the first."""

    return tuple(ModeScopedSetting(domain, entry[0], entry[1], None, entry[2], *entry[3:]) for entry in entries)


_FORM_ROWS = _rows(
    "config.form",
    ("prefix", "both", "copy"),
    ("species", "circular", "own"),
    ("strain", "circular", "own"),
    ("plot_title", "both", "profile"),
    # The requested figure size (canvas.figure_width / figure_height): null (Auto) or a length with a unit.
    ("figure_width", "both", "copy", 51),
    ("figure_height", "both", "copy", 51),
    ("track_type", "circular", "own"),
    ("linear_track_layout", "linear", "own"),
    ("show_scale", "both", "copy"),
    ("scale_style", "linear", "own"),
    ("linear_ruler_on_axis", "linear", "own"),
    ("linear_wrap_length", "linear", "own"),
    ("labels_mode", "circular", "own"),
    ("show_labels_linear", "linear", "own"),
    ("multi_record_canvas", "circular", "own"),
    ("circular_record_selector", "circular", "own"),
    ("circular_region_start", "circular", "own"),
    ("circular_region_end", "circular", "own"),
    ("circular_reverse", "circular", "own"),
    # The window across the origin a CLI or Python Session gave the record; the Start/End fields cannot hold it.
    ("circular_windows", "circular", "own", 51),
    # The crop of each record of a Circular grid or batch that a CLI or Python Session gave it (PD-OI-044 rev 5).
    ("circular_record_ranges", "circular", "own", 51),
    # The record whose crop the one-record crop fields were filled from, so a change there outlives All records.
    ("circular_range_fields_record", "circular", "own", 51),
    ("circular_record_label", "circular", "own"),
    ("circular_record_subtitle", "circular", "own"),
    ("separate_strands", "both", "copy"),
    ("suppress_gc", "circular", "own"),
    ("suppress_skew", "circular", "own"),
    ("align_center", "linear", "own"),
    ("keep_definition_left_aligned", "linear", "own"),
    ("show_gc", "linear", "own"),
    ("show_skew", "linear", "own"),
    ("show_depth", "both", "show-if-source"),
    ("normalize_length", "linear", "own"),
)

_ADV_ROWS = _rows(
    "config.adv",
    ("features", "both", "copy"),
    ("feature_shapes", "both", "copy"),
    ("arrow_head_length_ratio", "both", "copy"),
    ("arrow_shaft_width_ratio", "both", "copy"),
    ("font_family", "both", "copy"),
    ("window_size", "both", "copy"),
    ("step_size", "both", "copy"),
    ("nt", "both", "copy"),
    ("def_font_size", "both", "profile"),
    ("circular_definition_interval", "circular", "own"),
    ("label_font_size", "both", "copy"),
    ("circular_label_spacing", "circular", "own"),
    ("linear_label_spacing", "linear", "own"),
    ("label_rendering", "both", "copy"),
    ("label_line", "both", "copy"),
    ("label_protection", "both", "copy"),
    ("italic_gene_labels", "both", "copy"),
    ("circular_label_placement", "circular", "own"),
    ("label_placement", "linear", "own"),
    ("label_rotation", "linear", "own"),
    ("block_stroke_width", "both", "copy"),
    ("block_stroke_color", "both", "copy"),
    ("line_stroke_width", "both", "copy"),
    ("line_stroke_color", "both", "copy"),
    ("axis_stroke_width", "both", "copy"),
    ("axis_stroke_color", "both", "profile"),
    ("legend_box_size", "both", "copy"),
    ("legend_font_size", "both", "copy"),
    ("resolve_overlaps", "both", "copy"),
    ("feature_overlap_tolerance_bp", "both", "copy"),
    ("feature_height", "linear", "own"),
    ("track_axis_gap", "linear", "own"),
    ("linear_show_replicon", "linear", "own"),
    ("linear_accession_visibility", "linear", "own"),
    ("linear_length_visibility", "linear", "own"),
    ("linear_definition_line_styles", "linear", "own"),
    ("gc_height", "linear", "own"),
    ("depth_height", "linear", "own"),
    ("depth_color", "both", "copy"),
    ("depth_tracks", "both", "depth"),
    ("depth_window_size", "both", "copy"),
    ("depth_step_size", "both", "copy"),
    ("depth_share_axis", "both", "copy"),
    ("depth_min", "both", "copy"),
    ("depth_max", "both", "copy"),
    ("depth_normalize", "both", "copy"),
    ("depth_show_axis", "both", "copy"),
    ("depth_show_ticks", "both", "copy"),
    ("depth_axis_labels", "both", "copy"),
    # The flat Depth tick values that a series without its own value reads.
    ("depth_large_tick_interval", "both", "copy"),
    ("depth_small_tick_interval", "both", "copy"),
    ("depth_tick_font_size", "both", "copy"),
    # The feature density tracks a Session's request gave the drawing (diagramOptions.featureDensityTracks);
    # Load reads them, Generate and Save write them back.
    ("feature_density_tracks", "both", "copy", 51),
    # The ribbons between the records of one circle a Session's request gave the drawing (diagramOptions.ribbons),
    # with each table by its place in files.c_ribbon_tables and each record by its key and window.
    ("ribbons", "circular", "own", 51),
    ("linear_track_slots_enabled", "linear", "own"),
    ("linear_track_slots_schema_version", "linear", "own"),
    ("linear_track_slots_axis_index", "linear", "own"),
    ("linear_track_slots", "linear", "own"),
    ("gc_content_mode", "both", "copy"),
    ("gc_content_min_percent", "both", "copy"),
    ("gc_content_max_percent", "both", "copy"),
    ("gc_content_show_axis", "both", "copy"),
    ("gc_content_show_ticks", "both", "copy"),
    ("gc_content_axis_labels", "both", "copy"),
    ("gc_content_tick_interval", "both", "copy"),
    ("gc_content_small_tick_interval", "both", "copy"),
    ("gc_content_tick_font_size", "both", "copy"),
    # How the GC content and GC skew tracks draw (objects.gc_content / objects.gc_skew style, negative_color, baseline).
    ("gc_content_style", "both", "copy", 51),
    ("gc_content_negative_color", "both", "copy", 51),
    ("gc_content_baseline", "both", "copy", 51),
    ("gc_skew_style", "both", "copy", 51),
    ("gc_skew_baseline", "both", "copy", 51),
    ("comparison_height", "linear", "own"),
    ("pairwise_match_style", "linear", "profile"),
    ("scale_interval", "both", "copy"),
    ("scale_font_size", "linear", "own"),
    ("ruler_label_font_size", "linear", "own"),
    ("scale_stroke_width", "linear", "own"),
    ("scale_stroke_color", "linear", "own"),
    ("ruler_label_color", "linear", "own"),
    ("circular_grouping_intent", "circular", "own"),
    ("multi_record_size_mode", "circular", "own"),
    ("multi_record_min_radius_ratio", "circular", "own"),
    ("multi_record_column_gap_ratio", "circular", "own"),
    ("multi_record_row_gap_ratio", "circular", "own"),
    ("multi_record_positions", "circular", "own"),
    ("circular_record_layout", "circular", "own", 51),
    ("one_circle_gap_degrees", "circular", "own", 51),
    ("one_circle_min_length", "circular", "own", 51),
    ("one_circle_record_band", "circular", "own", 51),
    ("one_circle_left", "circular", "own", 51),
    ("tick_label_font_size", "circular", "own"),
    ("plot_title_font_size", "both", "profile"),
    ("keep_full_definition_with_plot_title", "circular", "own"),
    ("show_definition", "circular", "own"),
    ("center_reserved_radius", "circular", "own"),
    ("feature_width_circular", "circular", "own"),
    ("depth_width_circular", "circular", "own"),
    ("gc_content_width_circular", "circular", "own"),
    ("gc_content_radius_circular", "circular", "own"),
    ("gc_skew_width_circular", "circular", "own"),
    ("gc_skew_radius_circular", "circular", "own"),
    ("circular_track_slots_enabled", "circular", "own"),
    ("circular_track_slots_schema_version", "circular", "own"),
    ("circular_track_slots_axis_index", "circular", "own"),
    ("circular_track_slots", "circular", "own"),
    ("outer_label_x_offset", "circular", "own"),
    ("outer_label_y_offset", "circular", "own"),
    ("inner_label_x_offset", "circular", "own"),
    ("inner_label_y_offset", "circular", "own"),
    ("min_bitscore", "both", "profile"),
    ("evalue", "both", "profile"),
    ("identity", "both", "profile"),
    ("identity_scale", "both", "copy"),
    ("alignment_length", "both", "profile"),
)

# ``losat`` is listed by leaf group; its execution keys are app-level
# (``ui.losatExecution``), so a slice holds none of them.
_LOSAT_ROWS = _rows(
    "config.losat",
    ("outfmt", "both", "copy"),
    ("blastn", "both", "copy"),
    ("blastp", "linear", "own"),
)

_CONFIG_ROWS = (
    *_rows(
        "config",
        ("colors", "both", "copy"),
        ("palette", "both", "copy"),
        ("rules", "both", "copy"),
        ("qualifierPriorityRules", "both", "copy"),
        ("filterMode", "both", "copy"),
        ("whitelist", "both", "copy"),
        ("blacklistText", "both", "copy"),
        # What the Default colors and Blacklist files set, for Remove on their
        # cards (Session 48, OV-1280); the rows of the lists carry
        # ``importedFrom`` themselves.
        ("fileImports", "both", "copy"),
        ("losatProgram", "linear", "own"),
        ("circularConservation", "circular", "own"),
        ("unmanagedConfigOverrides", "both", "by-leaf"),
        ("linearRecordLayout", "linear", "own"),
        ("linearComparisonPlan", "linear", "own"),
        ("importedComparisonResolution", "linear", "own"),
        ("webEdits", "linear", "own"),
    ),
    ModeScopedSetting("config", "annotationSets", "both", "id", "by-binding"),
    ModeScopedSetting("config", "recordDisplayDrafts", "both", "JSON[sourceUid,selector]", "by-scope"),
    # The keys of the records the drawing leaves out: Linear card uids or
    # Circular source selectors ``#N`` (record-selection D-05).
    ModeScopedSetting("config", "recordsOff", "both", None, "copy"),
    ModeScopedSetting(
        "config", "featurePlacementOverrides", "both", "JSON[recordKey,biologicalFeatureId]", "by-side"
    ),
)

_FEATURES_ROWS = (
    ModeScopedSetting("features", "featureOverrides", "both", "JSON[recordKey,biologicalFeatureId]", "result-mode"),
    ModeScopedSetting("features", "featureColorOverrides", "both", "recordKey\\0featureId", "result-mode"),
    *_rows(
        "features",
        ("featureVisibilityManualRules", "both", "copy"),
        ("labelOverrideRows", "both", "copy"),
        ("labelTextBulkOverrides", "both", "copy"),
    ),
)

_EDITOR_ROWS = (
    *_rows(
        "editorState.legend",
        ("entries", "both", "result-mode"),
        # Whether the user put the Legend rows in an order of their own (Move, Sort, or Keep both, which lists
        # the new row right after the row whose name a feature takes); a Session without it has it read from its
        # rows at Load.
        ("orderEdited", "both", "result-mode", 51),
        ("deletedEntries", "both", "result-mode"),
        ("colorOverrides", "both", "result-mode"),
        ("strokeOverrides", "both", "result-mode"),
        ("addedCaptions", "both", "result-mode"),
    ),
    ModeScopedSetting("editorState.featureStrokes", "overrides", "both", "recordKey\\0featureId", "result-mode"),
)

_UI_ROWS = _rows(
    "ui",
    ("layoutPreferences", "both", "layout"),
    ("canvasPadding", "both", "copy"),
    ("pendingPaletteName", "both", "copy"),
    ("pendingPaletteColors", "both", "copy"),
    ("linearTypographyLinked", "linear", "own"),
    # Saved as ``features.selectedFeatureRecordIdx`` by Sessions 44 and older:
    # an index into the displayed Result's record list.
    ("selectedFeatureRecordIdx", "both", "result-mode"),
)

MODE_SCOPED_SETTINGS: tuple[ModeScopedSetting, ...] = (
    *_FORM_ROWS,
    *_ADV_ROWS,
    *_LOSAT_ROWS,
    *_CONFIG_ROWS,
    *_FEATURES_ROWS,
    *_EDITOR_ROWS,
    *_UI_ROWS,
)

# ``config.losat`` keys that Session 46 keeps once, app-wide, in ``ui.losatExecution``.
LOSAT_EXECUTION_FIELDS = ("executionMode", "totalThreadBudget", "threadsPerJob", "parallelWorkers")


def _slice_containers(version: int | None) -> dict[str, frozenset[str]]:
    """Each slice container (``""`` is the slice itself) and the keys it may hold in a Session of ``version``
    (``None``: the current writer's)."""

    containers: dict[str, set[str]] = {"": set()}
    for row in MODE_SCOPED_SETTINGS:
        if version is not None and row.since > version:
            continue
        parts = row.domain.split(".")
        for depth in range(len(parts)):
            parent = ".".join(parts[:depth])
            containers.setdefault(parent, set()).add(parts[depth])
            containers.setdefault(".".join(parts[: depth + 1]), set())
        containers[row.domain].add(row.path)
    return {container: frozenset(keys) for container, keys in containers.items()}


# Each slice container and the keys the current writer's slice may hold; a slice holds nothing else.
SLICE_CONTAINERS: dict[str, frozenset[str]] = _slice_containers(None)
_VERSION_SLICE_CONTAINERS: dict[int, dict[str, frozenset[str]]] = {}


def slice_containers(version: int) -> dict[str, frozenset[str]]:
    """Each slice container and the keys a slice of a Session of ``version`` may hold: the rows of that version
    or older (``since``). The one reader of a row's first version."""

    if version not in _VERSION_SLICE_CONTAINERS:
        _VERSION_SLICE_CONTAINERS[version] = _slice_containers(version)
    return _VERSION_SLICE_CONTAINERS[version]


def unmanaged_config_override_modes(path: str) -> tuple[DiagramMode, ...]:
    """The modes that may hold a GUI-unmanaged config override leaf (``by-leaf``).

    A leaf under one mode's renderer prefixes belongs to that mode; any other
    leaf is shared by both. The prefixes are the typed options' own rule
    (``gbdraw.api.options``), which rejects the other mode's leaves.
    """

    from gbdraw.api.options import _MODE_CONFIG_OVERRIDE_PREFIXES

    for mode in DIAGRAM_MODES:
        if any(path == prefix or path.startswith(f"{prefix}.") for prefix in _MODE_CONFIG_OVERRIDE_PREFIXES[mode]):
            return (mode,)
    return DIAGRAM_MODES


def mode_scoped_settings_payload() -> dict[str, Any]:
    """The registry as the Web's generated leaf holds it."""

    return {
        "revision": MODE_SCOPED_SETTINGS_REVISION,
        "modes": list(DIAGRAM_MODES),
        "migrationTokens": sorted(MIGRATION_TOKENS),
        "rows": [row.to_json() for row in MODE_SCOPED_SETTINGS],
        "losatExecutionFields": list(LOSAT_EXECUTION_FIELDS),
    }


__all__ = [
    "DIAGRAM_MODES",
    "LOSAT_EXECUTION_FIELDS",
    "MIGRATION_TOKENS",
    "MODE_SCOPED_SETTINGS",
    "MODE_SCOPED_SETTINGS_REVISION",
    "ModeScopedSetting",
    "MODE_SCOPED_FIRST_SESSION_VERSION",
    "SLICE_CONTAINERS",
    "mode_scoped_settings_payload",
    "slice_containers",
    "unmanaged_config_override_modes",
]
