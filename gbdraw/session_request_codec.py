"""Internal codec for canonical, CLI-independent render request payloads.

Canonical request schemas are intentionally strict: unknown fields are rejected instead of being
silently discarded.  File content is represented by stable resource IDs; this
module does not own session envelopes, base64 encoding, or temporary files.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping as MappingABC, Sequence as SequenceABC
from copy import deepcopy
from dataclasses import MISSING, Field, asdict, dataclass, fields, is_dataclass, replace
from functools import cache, lru_cache, partial
from io import StringIO
import json
import logging
import math
from pathlib import Path
import re
import types
from typing import (
    TYPE_CHECKING,
    Any,
    Literal,
    Mapping,
    NamedTuple,
    NoReturn,
    Sequence,
    TypedDict,
    TypeVar,
    Union,
    cast,
    get_args,
    get_origin,
    get_type_hints,
    overload,
)

from Bio import SeqIO
from Bio.SeqFeature import SeqFeature
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame, read_csv

from gbdraw.analysis.collinearity import (
    COLLINEARITY_ANCHOR_MODE_SPELLINGS,
    COLLINEARITY_ANCHOR_MODES,
    COLLINEARITY_COLOR_MODE_SPELLINGS,
    COLLINEARITY_COLOR_MODES,
    COLLINEARITY_MERGE_ORIENTATION_SPELLINGS,
    COLLINEARITY_MERGE_ORIENTATIONS,
    COLLINEARITY_SEARCH_SCOPE_SPELLINGS,
    COLLINEARITY_SEARCH_SCOPES,
    RETIRED_COLLINEARITY_ANCHOR_MODES,
    retired_collinearity_anchor_mode_replacement,
    CollinearityAnchor,
    CollinearityBlock,
    CollinearityResult,
    LosslessCollinearityParameters,
)
from gbdraw.analysis.collinearity_units import _COLLINEARITY_UNIT_MODES, COLLINEARITY_UNIT_MODE_SPELLINGS
from gbdraw.analysis.conservation import default_conservation_label
from gbdraw.analysis.depth_tracks import depth_track_inputs
from gbdraw.analysis.feature_density import (
    FEATURE_DENSITY_TRACK_FIELD_ATTRIBUTES,
    FEATURE_DENSITY_TRACK_FIELDS,
    FEATURE_DENSITY_TRACK_UNWRITTEN_VALUES,
    FeatureDensityEmpty,
    FeatureDensityMetric,
    FeatureDensityStyle,
    FeatureDensityTrack,
)
from gbdraw.analysis.ortholog_paths import OrthologPathCollection
from gbdraw.analysis.windows import WINDOW_SOURCE_ANNOTATION, SlidingWindows, WindowSource, sliding_windows
from gbdraw.analysis.protein_colinearity import (
    ORTHOGROUP_MEMBERSHIP_MODE_SPELLINGS,
    ORTHOGROUP_MEMBERSHIP_MODES,
    OrthogroupMember,
    OrthogroupNameCandidate,
    OrthogroupResult,
    OrthogroupGraphResult,
    compact_ortholog_paths,
    OrthologEdge,
    OrthologPath,
    normalize_protein_blastp_mode,
)
from gbdraw.config.models import GbdrawConfig
from gbdraw.config.models.objects import DEFAULT_SCALAR_AXIS_LABELS
from gbdraw.config.models.root import read_stored_font_size, style_leaf_domain
from gbdraw.config.toml import load_config_toml
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.record_planning import (
    ResolvedRecordCollection,
    _source_details,
    cli_input_record_key,
    given_record_key,
)
from gbdraw.core.sequence import CDS_FRAME_QUALIFIERS, FivePrimeCut, cds_frame_qualifiers_before_five_prime_cut
from gbdraw.core.typed_list import split_typed_list
from gbdraw.io.input_text import GZIP_ERRORS, is_gzip_file, open_input_text, read_input_bytes
from gbdraw.session_legacy_values import (
    LEGACY_FEATURE_SHAPES,
    LEGACY_FEATURE_TYPES,
    LEGACY_GIVEN_COMPARISON_PROTEIN_COLUMN,
    LEGACY_GIVEN_COMPARISON_RESOURCE_PREFIX,
    LEGACY_GIVEN_COMPARISON_SCHEMAS,
    LEGACY_MULTI_RECORD_SIZE_MODE_RENAMES,
    LEGACY_SCALAR_AXIS_LABEL_SECTIONS,
    LEGACY_SCALAR_AXIS_LABELS,
    SCALAR_AXIS_LABEL_PATHS,
)
from gbdraw.diagrams.circular.presets import circular_track_slots_with_drawn_sides
from gbdraw.exceptions import ParseError, ValidationError
from gbdraw.features.query import FeatureQuery
from gbdraw.features.selector_values import fold_qualifier_key, get_feature_hash, iter_specific_color_rules
from gbdraw.session_contract import SESSION_ID_RE
from gbdraw.features.overrides import FeatureOverride
from gbdraw.features.placement import (
    _LANE_SIDES,
    FeaturePlacementOverride,
    FeaturePlacementTarget,
)
from gbdraw.io.colors import color_table_path, read_color_table
from gbdraw.io.record_select import (
    RecordSelector,
    complemented_as_rna,
    edited_crop_draw_order,
    in_draw_order,
    parse_record_selector,
    reverse_complemented_records,
    select_record_units,
)
from gbdraw.io.record_sequences import same_bases, sequence_view, two_turns
from gbdraw.io.regions import (
    RecordWindow,
    RegionSpec,
    crop_record_to_region,
    five_prime_cut_of_feature,
    refuse_span_across_linear_origin,
    region_text,
)
from gbdraw.io.comparisons import comparison_table_text, read_comparison_table
from gbdraw.io.table_text import EXACT_FLOAT_READ_OPTIONS
from gbdraw.core.record_metadata import (
    location_on_one_turn,
    RecordContent,
    RecordOrigin,
    held_record_origin,
    record_identity_key,
    _drawn_source_span,
    _feature_source_index_map,
    _read_coord_map,
    _same_location,
    _source_feature_index,
    _source_period,
)
from gbdraw.linear_comparison import (
    LinearComparison,
    reverse_endpoint_table_text,
    reverse_unbound_endpoint_rows,
)
from gbdraw.tracks import CircularTrackSlot, LinearTrackSlot, ScalarSpec
from gbdraw.tracks.circular import (
    _LEGACY_SPACING_PARAM,
    _InternalCircularTrackSlot,
    _migrate_legacy_circular_track_slot_spec,
    _internal_circular_track_slot,
    _normalize_renderer as _circular_renderer_name,
    circular_track_slots_as_written,
    parse_circular_track_slot,
    parse_circular_track_slots,
)
from gbdraw.tracks.linear import _normalize_renderer as _linear_renderer_name
from gbdraw.annotations import (
    AnnotationGradient,
    AnnotationOptions,
    AnnotationSet,
    CoordinateSpan,
    FeatureIdentitySpan,
    FeatureSelector,
    FeatureSpan,
    HatchStyle,
    RegionAnnotation,
    RegionAnnotationStyle,
    annotation_track_params_from_mapping,
)
from gbdraw.annotations.models import DEFAULT_HIGHLIGHT_FILL
from gbdraw.annotations.resolve import materialize_annotation_sets, resolve_annotations

from .api.options import (
    CIRCULAR_DEFAULT_PLOT_TITLE_POSITION,
    DEPTH_TRACK_POSITIVE_FIELDS,
    DEPTH_TRACK_SERIES_FIELDS,
    LINEAR_DEFAULT_PLOT_TITLE_POSITION,
    CircularDiagramOptions,
    CircularMultiRecordOptions,
    ONE_CIRCLE_GAP_DEGREES_RANGE,
    CircularOutputOptions,
    CircularRequestTrackOptions,
    ColorOptions,
    DepthTrackInput,
    LinearDiagramOptions,
    LinearMultiRecordOptions,
    LinearRecordTranslation,
    LinearOutputOptions,
    LinearRequestTrackOptions,
    LOSATP_MODE_WIRE,
    LOSATP_NO_SEARCH_MODE,
    LosatRuntimeOptions,
    LosatSearchOptions,
    _invalid_input,
    losatp_analysis_mode,
)
from .io.filenames import given_file_name, given_input_names, source_path_key
from .comparisons.losat_runtime import AUTOMATIC_LOSAT_BIN
from .api.requests import (
    CircularBatchRequest,
    CircularDiagramRequest,
    DiagramRequest,
    FastaInputSource,
    GenBankInputSource,
    GffFastaInputSource,
    InMemoryRecordSource,
    LinearDiagramRequest,
    RecordCardinality,
    RecordCollectionOptions,
    RecordDisplayOptions,
    RecordInput,
    RecordInputSource,
    RecordPresentation,
    RenderOutputRequest,
    _LegacySimilarityAlignment,
    _with_legacy_similarity_alignment,
    drawn_identity_of,
)
from .api.diagram import linear_sample_windows, linear_shown_tracks
from .features.colors import build_specific_color_rules
from .features.ids import FEATURE_INSTANCE_SEPARATOR, exact_value_pattern, feature_instances
from .tracks.linear import parse_linear_track_slots
from .layout.record_coordinates import RecordDisplayTransform
from .layout.linear_row_windows import plan_row_windows
from .layout.record_transform import detected_topology, drawn_circular, unset_record_transform
from .layout.record_units import record_units
from .layout.record_placement import record_row_number
from .layout.record_units import RecordUnit
from .layout.similarity_alignment import (
    SIMILARITY_ALIGNMENT_PLAN_SCHEMA,
    AlignmentAnchorIdentity,
    AlignmentDecisionStatus,
    AlignmentRecordDecision,
    AlignmentResolutionRationale,
    SimilarityAlignmentPlan,
    SimilarityAlignmentReference,
)


if TYPE_CHECKING:
    from gbdraw.annotations.models import RegionTarget
    from gbdraw.api.request_render import LinearRecordRows
    from gbdraw.contract_shapes import Shape
    from gbdraw.session_resources import RequestResources, SessionResourceTable

    from .api.options import LosatpMode


CANONICAL_REQUEST_SCHEMA = 10
DISPLAY_PLACEMENT_SCHEMA = 7
FEATURE_OVERRIDE_SCHEMA = 9
# The keys of a record's `region` in a stored request of schema 9 and older; the Web refuses any other
# (OV-3057).
STORED_REGION_FIELDS: frozenset[str] = frozenset({"selector", "start", "end", "reverseComplement"})
# Schema 10 writes a record's spans as ``windows`` (D-01); earlier schemas wrote one ``region``, read as one window.
RECORD_WINDOWS_SCHEMA = 10
# Schema 10 writes null for a Linear record gap left at the default (Auto); earlier schemas wrote the gap the figure
# drew, which reads as set (OV-3572).
RECORD_GAP_AUTO_SCHEMA = 10
# Schema 10 writes the settings of a Circular Multi-Record request that draws its records on one circle; a request
# without them, and every earlier schema, draws a grid.
RECORD_LAYOUT_SCHEMA = 10
# Schema 10 stores a Linear comparison table that is not a LOSATP protein comparison as ``nucleotideBlast``, so every
# ``precomputedProteinComparison`` holds protein matches unless it says ``proteinMatches: false``; schemas 2-9 also
# stored a table given without its file's text (a ``--comparisons_table`` row, a Python ``LinearComparison``) there
# (OV-3512), under a resource ID of its own (``LEGACY_GIVEN_COMPARISON_RESOURCE_PREFIX`` and its number).
PROTEIN_ONLY_PRECOMPUTED_SCHEMA = 10
_LEGACY_GIVEN_COMPARISON_ID = re.compile(re.escape(LEGACY_GIVEN_COMPARISON_RESOURCE_PREFIX) + r"[1-9]\d*")
# Schema 10 stores the name of the file the user gave on a nucleotide comparison (``sourceName``; null for a table
# gbdraw made), so the CLI replay and the Web name it alike (OV-3557).
COMPARISON_SOURCE_NAME_SCHEMA = 10
# A writer that holds no user file names a table it made after its resource ID; the Web prefixes a resource's name
# with its ID, and a resource adopted under another ID with ``resource-NNNN-``. Read for a stored nucleotide table
# without ``sourceName`` only: the request writers before schema 10 named comparisons this way (OV-3557).
_OLDER_WRITER_NAME_PREFIX = re.compile(r"(?:resource-\d{4}|comparison-[a-z]+(?:-[a-z]+)*-\d+(?:-\d+)*)-")
_OLDER_WRITER_TABLE_NAME = re.compile(r"comparison-(?:losat|resolved|table|explicit)-\d+(?:-\d+)*")
# The ``CircularMultiRecordOptions`` fields of those settings (the request writes them in camel case).
ONE_CIRCLE_LAYOUT_OPTIONS = frozenset({"record_layout", "one_circle_gap_degrees", "one_circle_min_length", "one_circle_record_band"})
SUPPORTED_CANONICAL_REQUEST_SCHEMAS = frozenset(
    {1, 2, 5, 6, 7, 8, 9, CANONICAL_REQUEST_SCHEMA}
)
UNKNOWN_FIELD_POLICY = "reject"


@dataclass(frozen=True)
class _LegacyStandardCollinearityPayload:
    """Reader-only representation of persisted ``kind=standard`` parameters."""

    min_anchors: int
    max_gene_gap: int
    block_merge_gap: int
    singleton_merge_gap: int
    max_diagonal_drift: int
    max_conflicts_in_merge_gap: int
    max_paralog_links_per_orthogroup: int
    gap_penalty: float
    nearby_duplicate_window: int
    score_mode: Literal["constant", "bitscore"]
    constant_anchor_score: float
    min_block_score: float | None
    block_evalue: float | None

    def validate(self) -> None:
        if self.min_anchors <= 0:
            raise ValidationError("collinear_min_anchors must be > 0")
        if self.max_gene_gap < 0:
            raise ValidationError("collinear_max_gene_gap must be >= 0")
        if self.block_merge_gap < 0:
            raise ValidationError("collinear_block_merge_gap must be >= 0")
        if self.singleton_merge_gap < 0:
            raise ValidationError("collinear_singleton_merge_gap must be >= 0")
        if self.max_diagonal_drift < 0:
            raise ValidationError("collinear_max_diagonal_drift must be >= 0")
        if self.max_conflicts_in_merge_gap < 0:
            raise ValidationError(
                "collinear_max_conflicts_in_merge_gap must be >= 0"
            )
        if self.max_paralog_links_per_orthogroup <= 0:
            raise ValidationError(
                "collinear_max_paralog_links_per_orthogroup must be > 0"
            )
        if self.gap_penalty < 0:
            raise ValidationError("collinear_gap_penalty must be >= 0")
        if self.nearby_duplicate_window < 0:
            raise ValidationError("collinear_nearby_duplicate_window must be >= 0")
        if str(self.score_mode) not in {"constant", "bitscore"}:
            raise ValidationError(
                "collinear_score_mode must be one of: constant, bitscore"
            )
        if self.constant_anchor_score <= 0:
            raise ValidationError("collinear_constant_anchor_score must be > 0")
        if self.block_evalue is not None:
            block_evalue = float(self.block_evalue)
            if not math.isfinite(block_evalue) or block_evalue < 0:
                raise ValidationError(
                    "collinear_block_evalue must be a finite value >= 0 or None"
                )

    def to_lossless(self) -> LosslessCollinearityParameters:
        return LosslessCollinearityParameters(
            **{
                lossless: getattr(self, standard)
                for standard, lossless in _LEGACY_STANDARD_COLLINEARITY_FIELDS.items()
            },
            merge_orientation=_LEGACY_STANDARD_MERGE_ORIENTATION,
        )


_TOP_LEVEL_FIELDS = frozenset(
    {"schema", "mode", "records", "diagramOptions", "layout", "comparisons", "output"}
)
_TOP_LEVEL_FIELDS_V5 = _TOP_LEVEL_FIELDS | {"grouping"}
_DEFAULT_CIRCULAR_OPTIONS = CircularDiagramOptions()
_DEFAULT_LINEAR_OPTIONS = LinearDiagramOptions()
logger = logging.getLogger(__name__)
_SHARED_OPTION_WRONG_MODE_DEFAULTS: dict[str, dict[str, object]] = {
    "circular": {
        "depth_track_heights": None,
        "pairwise_match_style": "ribbon",
    },
    "linear": {
        "conservation_blast_files": None,
        "conservation_sequence_files": None,
        "conservation_dataframes": None,
        "conservation_reference": "auto",
        "conservation_labels": None,
        "conservation_colors": None,
        "conservation_ring_width": None,
        "conservation_ring_gap": None,
        "keep_full_definition_with_plot_title": False,
        "species": None,
        "strain": None,
    },
}
_LEGACY_SPARSE_COMPARISON_DEFAULTS = {
    "evalue": 1e-5,
    "bitscore": 50.0,
    "identity": 70.0,
    "alignment_length": 0,
}
# Overrides an older writer stored without the axis label style drew numbered ticks (D-24).
_UNSTATED_SCALAR_AXIS_LABELS: dict[str, object] = dict.fromkeys(
    SCALAR_AXIS_LABEL_PATHS, LEGACY_SCALAR_AXIS_LABELS
)
_LEGACY_SPARSE_CONFIG_OVERRIDES: dict[str, dict[str, object]] = {
    "circular": {
        "canvas.show_gc": True,
        "canvas.show_skew": True,
        **_UNSTATED_SCALAR_AXIS_LABELS,
    },
    "linear": {
        "canvas.show_gc": True,
        "canvas.show_skew": True,
        "objects.axis.linear.stroke_color": "gray",
        **_UNSTATED_SCALAR_AXIS_LABELS,
    },
}
_LEGACY_CONFIG_OVERRIDE_KEYS = {
    "depth_tick_interval": "depth_large_tick_interval",
}
# Schemas 1-2 diagramOptions names of the feature visibility table.
_LEGACY_FEATURE_VISIBILITY_RENAMES = (
    ("featureTable", "featureVisibilityTable"),
    ("featureTableFile", "featureVisibilityTableFile"),
)
# A ``kind=standard`` collinearity payload (schemas 1-2) read as lossless
# parameters: standard field -> lossless field, and the merge orientation.
_LEGACY_STANDARD_COLLINEARITY_FIELDS = {
    "min_anchors": "min_anchors",
    "max_gene_gap": "max_unit_gap",
    "max_diagonal_drift": "max_diagonal_drift",
    "max_conflicts_in_merge_gap": "max_conflicts",
}
# The standard payload's merge rule, which the lossless "strand" keeps (OV-2301).
_LEGACY_STANDARD_MERGE_ORIENTATION: Literal["strand"] = "strand"
# The paralog link setting a ``kind=standard`` payload's own value replaces
# in collinear mode, when the setting holds this default.
_LEGACY_PARALOG_LINKS_DEFAULT = 2
_LEGACY_LINEAR_CONFIG_OVERRIDE_VALUES = {
    "label_placement": {
        "on_feature": "above_feature",
    },
    "linear_track_layout": {
        "spreadout": "above",
        "tuckin": "below",
    },
}
_LEGACY_FLAT_CONFIG_OVERRIDE_PATHS = {
    "block_stroke_width": (
        "objects.features.block_stroke_width.short",
        "objects.features.block_stroke_width.long",
    ),
    "block_stroke_color": ("objects.features.block_stroke_color",),
    "circular_axis_stroke_color": ("objects.axis.circular.stroke_color",),
    "circular_axis_stroke_width": (
        "objects.axis.circular.stroke_width.short",
        "objects.axis.circular.stroke_width.long",
    ),
    "linear_axis_stroke_color": ("objects.axis.linear.stroke_color",),
    "linear_axis_stroke_width": (
        "objects.axis.linear.stroke_width.short",
        "objects.axis.linear.stroke_width.long",
    ),
    "line_stroke_color": ("objects.features.line_stroke_color",),
    "line_stroke_width": (
        "objects.features.line_stroke_width.short",
        "objects.features.line_stroke_width.long",
    ),
    "gc_stroke_color": ("objects.gc_content.stroke_color",),
    "gc_content_mode": ("objects.gc_content.mode",),
    "gc_content_min_percent": ("objects.gc_content.min_percent",),
    "gc_content_max_percent": ("objects.gc_content.max_percent",),
    "gc_content_show_axis": ("objects.gc_content.show_axis",),
    "gc_content_show_ticks": ("objects.gc_content.show_ticks",),
    "gc_content_tick_interval": ("objects.gc_content.large_tick_interval",),
    "gc_content_large_tick_interval": ("objects.gc_content.large_tick_interval",),
    "gc_content_small_tick_interval": ("objects.gc_content.small_tick_interval",),
    "gc_content_tick_font_size": ("objects.gc_content.tick_font_size",),
    "gc_content_percent_background_color": (
        "objects.gc_content.percent_background_color",
    ),
    "gc_content_percent_background_opacity": (
        "objects.gc_content.percent_background_opacity",
    ),
    "gc_content_percent_border_color": (
        "objects.gc_content.percent_border_color",
    ),
    "gc_content_percent_border_width": (
        "objects.gc_content.percent_border_width",
    ),
    "show_gc": ("canvas.show_gc",),
    "show_skew": ("canvas.show_skew",),
    "show_depth": ("canvas.show_depth",),
    "depth_color": ("objects.depth.fill_color",),
    "depth_height": ("canvas.linear.depth_height",),
    "depth_min": ("objects.depth.min_depth",),
    "depth_max": ("objects.depth.max_depth",),
    "depth_normalize": ("objects.depth.normalize",),
    "depth_show_axis": ("objects.depth.show_axis",),
    "depth_show_ticks": ("objects.depth.show_ticks",),
    "depth_large_tick_interval": ("objects.depth.large_tick_interval",),
    "depth_small_tick_interval": ("objects.depth.small_tick_interval",),
    "depth_tick_font_size": ("objects.depth.tick_font_size",),
    "depth_share_axis": ("objects.depth.share_axis",),
    "align_center": ("canvas.linear.align_center",),
    "keep_definition_left_aligned": (
        "canvas.linear.keep_definition_left_aligned",
    ),
    "linear_track_layout": ("canvas.linear.track_layout",),
    "linear_track_axis_gap": ("canvas.linear.track_axis_gap",),
    "linear_ruler_on_axis": ("canvas.linear.ruler_on_axis",),
    "track_type": ("canvas.circular.track_type",),
    "strandedness": ("canvas.strandedness",),
    "resolve_overlaps": ("canvas.resolve_overlaps",),
    "label_radius_offset": ("labels.radius_factor",),
    "label_blacklist": ("labels.filtering.blacklist_keywords",),
    "outer_label_x_radius_offset": (
        "labels.unified_adjustment.outer_labels.x_radius_offset",
    ),
    "outer_label_y_radius_offset": (
        "labels.unified_adjustment.outer_labels.y_radius_offset",
    ),
    "inner_label_x_radius_offset": (
        "labels.unified_adjustment.inner_labels.x_radius_offset",
    ),
    "inner_label_y_radius_offset": (
        "labels.unified_adjustment.inner_labels.y_radius_offset",
    ),
    "comparison_height": ("canvas.linear.comparison_height",),
    "font_family": ("objects.text.font_family",),
    "default_cds_height": (
        "canvas.linear.default_cds_height.short",
        "canvas.linear.default_cds_height.long",
    ),
    "gc_height": ("canvas.linear.default_gc_height",),
    "scale_style": ("objects.scale.style",),
    "scale_stroke_color": ("objects.scale.stroke_color",),
    "scale_label_color": ("objects.scale.label_color",),
    "scale_stroke_width": ("objects.scale.stroke_width",),
    "scale_font_size": (
        "objects.scale.font_size.short",
        "objects.scale.font_size.long",
    ),
    "ruler_label_font_size": (
        "objects.scale.ruler_label_font_size.short",
        "objects.scale.ruler_label_font_size.long",
    ),
    "scale_interval": ("objects.scale.interval",),
    "tick_label_font_size": ("objects.ticks.tick_labels.font_size",),
    "pairwise_match_style": ("objects.blast_match.style",),
    "legend_box_size": (
        "objects.legends.color_rect_size.short",
        "objects.legends.color_rect_size.long",
    ),
    "legend_font_size": (
        "objects.legends.font_size.short",
        "objects.legends.font_size.long",
    ),
    "circular_label_spacing": ("labels.spacing.circular",),
    "circular_label_placement": ("labels.circular.placement",),
    "linear_label_spacing": ("labels.spacing.linear",),
    "label_rendering": ("labels.rendering",),
    "label_placement": ("labels.linear.placement",),
    "label_rotation": ("labels.linear.rotation",),
    "linear_definition_font_size": (
        "objects.definition.linear.font_size.short",
        "objects.definition.linear.font_size.long",
    ),
    "linear_definition_show_replicon": (
        "objects.definition.linear.show_replicon",
    ),
    "linear_definition_show_accession": (
        "objects.definition.linear.show_accession",
    ),
    "linear_definition_show_length": ("objects.definition.linear.show_length",),
    "plot_title_font_size": ("objects.definition.circular.plot_title_font_size",),
    "normalize_length": ("canvas.linear.normalize_length",),
}
_LEGACY_FILTERING_RAW_KEYS = {
    "label_whitelist": "whitelist_df",
    "qualifier_priority": "qualifier_priority_df",
    "label_table": "label_override_df",
}

_COMPARISON_SOURCE_FIELDS = frozenset(
    {
        "blast_files",
        "linear_comparisons",
        "protein_comparisons",
        "orthogroups",
        "collinearity_blocks",
    }
)
# ``generatedProteinComparison.settings``: persisted wire key -> typed owner
# and field (design D6). Wire keys never change with typed names. "options"
# is LinearDiagramOptions, "search" LosatSearchOptions, "runtime" its
# LosatRuntimeOptions. The order is the persisted key order.
_PROTEIN_SETTINGS_WIRE: tuple[tuple[str, str, str], ...] = (
    ("collinearityParams", "options", "collinearity_params"),
    ("collinearityUnitMode", "options", "collinearity_unit_mode"),
    ("collinearityAnchorMode", "options", "collinearity_anchor_mode"),
    ("collinearitySearchScope", "options", "collinearity_search_scope"),
    ("collinearityColorMode", "options", "collinearity_color_mode"),
    ("losatpBin", "runtime", "losat_executable"),
    ("ncbiBlastpBin", "runtime", "ncbi_blast_executable"),
    ("losatpThreads", "runtime", "threads"),
    ("proteinBlastpMaxHits", "search", "losatp_max_hits"),
    ("proteinBlastpMatchExtent", "search", "losatp_match_extent"),
    ("proteinBlastpCandidateLimit", "search", "losatp_max_target_seqs"),
    ("orthogroupMembershipMode", "options", "orthogroup_membership_mode"),
    ("orthogroupMemberMaxHits", "search", "losatp_member_max_hits"),
    ("collinearInferOrthogroups", "options", "collinear_infer_orthogroups"),
    (
        "collinearMaxParalogLinksPerOrthogroup",
        "options",
        "collinear_max_paralog_links_per_orthogroup",
    ),
)
# From this schema a comparison mode setting holds one of its names; older
# schemas hold any spelling the option's normalizer reads (OV-651).
_SETTING_NAMES_SCHEMA = 9
# Schemas 1-7 also stored the retired alignment target in the settings.
_LEGACY_ALIGNMENT_SETTING = "alignOrthogroupFeature"
_OPTIONAL_PROTEIN_SETTINGS = frozenset({"collinearInferOrthogroups", "proteinBlastpMatchExtent"})
# What a request without an optional setting held. A request written before
# `collinearInferOrthogroups` existed always inferred Collinear groups; the
# reading stays when the option's default changes. A request without a match
# extent draws whole CDSs.
_ABSENT_PROTEIN_SETTINGS: dict[str, object] = {"collinearInferOrthogroups": True, "proteinBlastpMatchExtent": "cds"}
# Optional settings a request writes only when they differ from their absent
# reading, so a request that does not use them keeps its bytes and its stored
# results (the match extent: only ``hsp`` is written).
_PROTEIN_SETTINGS_WRITTEN_WHEN_SET = frozenset({"proteinBlastpMatchExtent"})
_WIRE_LOSATP_MODES = cast(
    "dict[str, LosatpMode | Literal['none']]",
    {wire: typed for typed, wire in LOSATP_MODE_WIRE.items()},
)
# Settings of a LOSATP search that has not been configured.
_UNSET_LOSAT_SEARCH = LosatSearchOptions(program="losatp", losatp_mode="none")
# Circular ring LOSAT intent (encoded only after the planner resolves it) and
# its resolved rows (encoded as conservationBlastFiles).
_RING_SEARCH_FIELDS = frozenset({"conservation_losat_gencodes", "conservation_search_results"})
_COMPARISON_FIELDS = _COMPARISON_SOURCE_FIELDS | frozenset(
    {"losat_search"}
    | {name for _key, owner, name in _PROTEIN_SETTINGS_WIRE if owner == "options"}
)

_TABLE_FIELDS = frozenset(
    {
        "feature_visibility_table",
        "label_whitelist_table",
        "qualifier_priority_table",
        "label_override_table",
        "depth_table",
    }
)
# The text styling tables. Every cell is text, as `read_literal_table` reads a
# table file: an empty cell is "" and "NA" or "nan" is that text.
_TEXT_TABLE_FIELDS = frozenset(
    {
        "feature_visibility_table",
        "label_whitelist_table",
        "qualifier_priority_table",
        "label_override_table",
    }
)
_FILE_FIELDS = frozenset(
    {
        "feature_visibility_table_file",
        "label_whitelist_file",
        "qualifier_priority_file",
        "label_override_file",
        "depth_file",
    }
)
_TABLE_SEQUENCE_FIELDS = frozenset({"depth_tables", "conservation_dataframes"})
_FILE_SEQUENCE_FIELDS = frozenset({"depth_files", "conservation_blast_files"})
# One list of file references per ring: the files of its comparison genome
# (none for a ring without one). Schema 9 and older wrote one reference or null.
_FILE_LIST_SEQUENCE_FIELDS = frozenset({"conservation_sequence_files"})
RING_GENOME_FILES_SCHEMA = 10
# The shape the encoder writes where the typed field takes more (one path or a list per ring).
_OPTION_WIRE_HINTS: dict[str, object] = {"conservation_sequence_files": Sequence[Sequence[str]]}
# Typed option -> persisted snake name, where the typed name changed and the
# wire name did not (design D6, D18). Keys and resource IDs use the wire name.
_OPTION_WIRE_NAMES = {"conservation_sequence_files": "conservation_fasta_files"}


def _option_wire_name(name: str) -> str:
    return _OPTION_WIRE_NAMES.get(name, name)


def _option_wire_key(name: str) -> str:
    return _camel(_option_wire_name(name))
_TABLE_MATRIX_FIELDS = frozenset({"depth_track_tables"})
_FILE_MATRIX_FIELDS = frozenset({"depth_track_files"})
_DEPTH_COMPATIBILITY_FIELDS = frozenset(
    {
        "depth_table",
        "depth_file",
        "depth_tables",
        "depth_files",
        "depth_track_tables",
        "depth_track_files",
        "depth_track_labels",
        "depth_track_colors",
        "depth_track_heights",
        "depth_track_large_tick_intervals",
        "depth_track_small_tick_intervals",
        "depth_track_tick_font_sizes",
    }
)
_ALL_DEPTH_INPUT_FIELDS = _DEPTH_COMPATIBILITY_FIELDS | {"depth_tracks"}
# A comparison table path: encode_canonical_request refuses it (call
# resolve_request first) and no request of any schema holds it (OV-324).
# A request field of the wrong kind or name.
_REQUEST_FIELDS_INVALID = _invalid_input("schema", "FIELDS")
_TABLE_PATH_FIELDS = frozenset({"conservation_table_file", "comparison_table_file"})
# Options that hold a name. Their constructors read null (and an empty array)
# as the default; every writer wrote a name (OV-528, OV-596).
_NAME_OPTIONS = frozenset({"conservation_reference", "pairwise_match_style"})

_TYPED_TREE_CLASSES = {
    cls.__name__: cls
    for cls in (
        CollinearityAnchor,
        CollinearityBlock,
        CollinearityResult,
        OrthogroupMember,
        OrthogroupNameCandidate,
        OrthogroupResult,
        OrthogroupGraphResult,
        OrthologEdge,
        OrthologPath,
    )
}
# The resource schemas a typed JSON resource may name; a class may need one of them.
_TYPED_RESOURCE_SCHEMAS = (1, 2, 3)
_SCHEMA1_TYPED_OPTIONAL_FIELDS = {
    "CollinearityAnchor": frozenset(
        {
            "queryViewFeatureSvgId",
            "subjectViewFeatureSvgId",
            "queryFeatureIndex",
            "subjectFeatureIndex",
        }
    ),
}


class CanonicalRequestCodecError(ValidationError):
    """Base error for canonical request conversion."""


class CanonicalRequestEncodingError(CanonicalRequestCodecError):
    """Raised when a typed request cannot be represented canonically."""


class CanonicalRequestDecodingError(CanonicalRequestCodecError):
    """Raised when a canonical payload cannot produce a typed request."""


@dataclass(frozen=True)
class CanonicalRequestResource:
    """One resource referenced by a canonical request payload."""

    resource_id: str
    kind: str
    name: str
    source_path: Path | None = None
    content: bytes | None = None

    def __post_init__(self) -> None:
        if not SESSION_ID_RE.fullmatch(self.resource_id):
            raise CanonicalRequestEncodingError(
                f"Invalid canonical resource ID: {self.resource_id!r}."
            )
        if not isinstance(self.kind, str) or not self.kind:
            raise CanonicalRequestEncodingError("Canonical resource kind is required.")
        if not isinstance(self.name, str) or not self.name:
            raise CanonicalRequestEncodingError("Canonical resource name is required.")
        if (self.source_path is None) == (self.content is None):
            raise CanonicalRequestEncodingError(
                "A canonical resource must have exactly one path or byte content source."
            )


@dataclass(frozen=True)
class EncodedCanonicalRequest:
    """JSON-compatible request payload plus the resources it added, and the name of the file each path input was
    given as, by resource ID (a Session stores the file under its safe name; the writer keeps this one with it)."""

    payload: dict[str, Any]
    resources: tuple[CanonicalRequestResource, ...]
    file_names: Mapping[str, str]


def encode_canonical_request(
    request: DiagramRequest,
    *,
    table: SessionResourceTable | None = None,
) -> EncodedCanonicalRequest:
    """Encode one typed request and normalize all conversion failures.

    The request's resources are allocated in ``table``, a Session's resource
    table, or alone without one; ``resources`` lists the ones it added.
    """

    try:
        return _encode_canonical_request(request, table=table)
    except CanonicalRequestCodecError:
        raise
    except (TypeError, ValueError, ValidationError) as exc:
        raise CanonicalRequestEncodingError(
            f"Typed request could not be converted: {exc}"
        ) from exc


def _encode_canonical_request(
    request: DiagramRequest,
    *,
    table: SessionResourceTable | None,
) -> EncodedCanonicalRequest:
    """Encode without embedding files or changing the session version."""

    if not isinstance(
        request,
        (CircularDiagramRequest, CircularBatchRequest, LinearDiagramRequest),
    ):
        raise CanonicalRequestEncodingError("Unsupported typed diagram request.")
    unresolved_reasons: list[str] = []
    if request.record_options != RecordCollectionOptions():
        unresolved_reasons.append("collection-level record transforms")
    if isinstance(request, CircularBatchRequest) and request.output_policy is not None:
        unresolved_reasons.append("Circular batch output policy")
    if isinstance(request, CircularBatchRequest) and any(
        output.resolve_prefix_from_first_record for output in request.outputs
    ):
        unresolved_reasons.append("record-derived output prefix")
    if isinstance(request, CircularDiagramRequest):
        if request.output.resolve_prefix_from_first_record:
            unresolved_reasons.append("record-derived output prefix")
    if isinstance(request, (CircularDiagramRequest, CircularBatchRequest)):
        if request.options.conservation_table_file is not None:
            unresolved_reasons.append("Circular comparison table")
        ring_search = request.options.losat_search
        if ring_search is not None:
            unresolved_reasons.append(f"{ring_search.program} ring search")
        if request.options.origin_feature is not None:
            unresolved_reasons.append("origin_feature record rotation")
        if request.options.record_order is not None:
            unresolved_reasons.append("record_order record order")
    if isinstance(request, LinearDiagramRequest):
        if request.output.resolve_prefix_from_first_record:
            unresolved_reasons.append("record-derived output prefix")
        if request.options.anchor_feature is not None:
            unresolved_reasons.append("anchor_feature record placement")
        if request.options.comparison_table_file is not None:
            unresolved_reasons.append("Linear comparison table")
        if isinstance(request.similarity_alignment, SimilarityAlignmentReference):
            unresolved_reasons.append("similarity alignment reference")
        search = request.options.losat_search
        if search is not None and search.program != "losatp":
            unresolved_reasons.append(f"{search.program} search")
        if request.options.auto_orient:
            unresolved_reasons.append("auto_orient record orientation")
        if request._legacy_similarity_alignment is not None:
            raise CanonicalRequestEncodingError(
                "A legacy similarity alignment must be materialized before current encoding."
            )
    if unresolved_reasons:
        raise CanonicalRequestEncodingError(
            "The current canonical schema cannot encode unresolved request transforms; "
            "call gbdraw.api.resolve_request() before encoding (unresolved: "
            + ", ".join(unresolved_reasons)
            + ")."
        )
    _validate_dataclass_contract(request.options, path="diagramOptions", error="encode")
    if isinstance(request, CircularBatchRequest):
        for index, output in enumerate(request.outputs, start=1):
            _validate_dataclass_contract(
                output,
                path=f"output[{index - 1}]",
                error="encode",
            )
    else:
        _validate_dataclass_contract(request.output, path="output", error="encode")
    layout = getattr(request, "layout", None)
    if layout is not None:
        _validate_dataclass_contract(layout, path="layout", error="encode")

    from gbdraw.session_resources import SessionResourceTable

    resources = (table if table is not None else SessionResourceTable()).request(file_names=request.file_names)
    mode: Literal["circular", "linear"] = (
        "circular"
        if isinstance(request, (CircularDiagramRequest, CircularBatchRequest))
        else "linear"
    )
    grouping = (
        request.grouping
        if isinstance(request, (CircularDiagramRequest, CircularBatchRequest))
        else "single"
    )
    # A Circular batch or grid draft draws every record of its files; it holds each record's crop (PD-OI-044 scenario
    # revision 5) and Reverse (PD-OI-2242).
    from gbdraw.api.request_render import LinearRecordRows, linear_record_rows

    origins, identities = _held_origins_and_identities(request.records)
    records, frames, renamed, written = _encode_records(
        request.records,
        resources=resources,
        per_record=mode == "linear" or grouping == "single",
        origins=origins,
        identities=identities,
        # A Circular record draws one window at most: each unit is a record of its own.
        rows=(
            linear_record_rows(request, identities)
            if isinstance(request, LinearDiagramRequest)
            else LinearRecordRows(tuple((position,) for position in range(len(request.records))), by_positions=False)
        ),
        named=_unit_keyed_records(request.options),
        sampled=cache(partial(_topology_sample_windows, request)),
    )
    _refuse_moved_units(request, written)
    payload = {
        "schema": CANONICAL_REQUEST_SCHEMA,
        "mode": mode,
        "grouping": grouping,
        "records": records,
        "diagramOptions": _encode_diagram_options(
            _written_options(request, written, renamed, [str(records[place]["recordKey"]) for place in written]),
            record_count=len(request.records),
            resources=resources,
            file_names=request.file_names or {},
        ),
        "layout": _encode_layout(request, renamed),
        "comparisons": _encode_comparisons(
            request.options,
            mode=mode,
            resources=resources,
            frames=frames,
        ),
        "output": (
            [_encode_output(output) for output in request.outputs]
            if isinstance(request, CircularBatchRequest)
            else _encode_output(request.output)
        ),
    }
    return EncodedCanonicalRequest(payload=payload, resources=resources.added(), file_names=resources.file_names())


def decode_canonical_request(
    payload: Mapping[str, Any],
    *,
    resource_paths: Mapping[str, str | Path],
    output_directory: str | Path,
    resource_names: Mapping[str, str] | None = None,
) -> DiagramRequest:
    """Decode every supported canonical schema and normalize validation failures.

    A current-schema request must also match its description
    (:func:`describe_canonical_request`): it is checked before the typed
    constructors convert any value, and refused after the decoder's own
    checks, whose messages are more specific. ``resource_names`` names a
    resource the caller staged under another file name (the Web Worker: the
    name the page gave it); a comparison stored without its name is named by
    it (:func:`stored_comparison_name`).
    """

    try:
        problems = _undescribed_parts(payload)
        # A table the decoder reads (a -b table) is refused by the name its file was given.
        with given_input_names(request_file_names(resource_paths, resource_names)):
            request = _decode_canonical_request(
                payload,
                resource_paths=resource_paths,
                output_directory=output_directory,
                resource_names=resource_names,
            )
    except CanonicalRequestCodecError:
        raise
    except (TypeError, ValueError, ValidationError) as exc:
        raise CanonicalRequestDecodingError(
            f"Canonical request could not be converted: {exc}"
        ) from exc
    if problems:
        shown = "; ".join(problems[:5]) + (f"; and {len(problems) - 5} more" if len(problems) > 5 else "")
        raise CanonicalRequestDecodingError(
            f"The schema {CANONICAL_REQUEST_SCHEMA} request does not match its description: {shown}.",
            diagnostic=_REQUEST_FIELDS_INVALID,
        )
    return request


def _decode_request_header(
    payload: Mapping[str, Any],
) -> tuple[Mapping[str, Any], int, Literal["circular", "linear"]]:
    """The request object with its schema and mode, after the checks every schema shares.

    The schema is a supported integer, the request holds exactly that schema's top-level fields, and the mode is
    Circular or Linear.
    """

    top = _object(
        payload,
        path="renderRequest",
        required={"schema"},
        exact=False,
    )
    schema = top["schema"]
    if not isinstance(schema, int) or isinstance(schema, bool):
        raise CanonicalRequestDecodingError("renderRequest.schema must be an integer.")
    if schema not in SUPPORTED_CANONICAL_REQUEST_SCHEMAS:
        raise CanonicalRequestDecodingError(
            f"Unsupported canonical request schema: {schema!r}."
        )
    _require_exact_fields(
        top,
        path="renderRequest",
        required=set(
            _TOP_LEVEL_FIELDS_V5
            if schema >= 5
            else _TOP_LEVEL_FIELDS
        ),
    )
    mode = top["mode"]
    if mode not in {"circular", "linear"}:
        raise CanonicalRequestDecodingError(
            f"Unsupported canonical request mode: {mode!r}."
        )
    return top, schema, mode


def _decode_canonical_request(
    payload: Mapping[str, Any],
    *,
    resource_paths: Mapping[str, str | Path],
    output_directory: str | Path,
    resource_names: Mapping[str, str] | None,
) -> DiagramRequest:
    """Decode a supported schema using caller-owned materialized resources."""

    top, schema, mode = _decode_request_header(payload)
    if output_directory is None or not isinstance(output_directory, (str, Path)):
        raise CanonicalRequestDecodingError(
            "A replay output directory must be supplied by the caller."
        )
    if not str(output_directory).strip():
        raise CanonicalRequestDecodingError(
            "A replay output directory must be supplied by the caller."
        )

    names = _resource_file_names(resource_paths, resource_names or {})
    # Every path input of the request keeps the name its file was given as (the request's file_names, OV-4124).
    file_names = request_file_names(resource_paths, resource_names)
    raw_records = top["records"]
    if not isinstance(raw_records, list) or not raw_records:
        raise CanonicalRequestDecodingError(
            "renderRequest.records must be a non-empty array."
        )
    records = tuple(
        _decode_record(
            value, index=index, mode=mode, schema=schema, resource_paths=resource_paths
        )
        for index, value in enumerate(raw_records, start=1)
    )
    options_kwargs = _decode_diagram_options(
        top["diagramOptions"],
        mode=mode,
        schema=schema,
        resource_paths=resource_paths,
        resource_names=names,
        file_names=file_names,
    )
    comparison_kwargs = _decode_comparisons(
        top["comparisons"], mode=mode, schema=schema, resource_paths=resource_paths,
        resource_names=names,
    )
    legacy_similarity_alignment = comparison_kwargs.pop(
        "_legacy_similarity_alignment",
        None,
    )
    options_type = (
        CircularDiagramOptions if mode == "circular" else LinearDiagramOptions
    )
    options = options_type(**options_kwargs, **comparison_kwargs)
    _validate_dataclass_contract(options, path="diagramOptions", error="decode")
    grouping = top.get("grouping")
    if schema >= 5:
        allowed_groupings = (
            {"single", "grid", "batch"}
            if mode == "circular"
            else {"single"}
        )
        if grouping not in allowed_groupings:
            raise CanonicalRequestDecodingError(
                f"Unsupported {mode} request grouping: {grouping!r}."
            )

    if mode == "linear":
        assert isinstance(options, LinearDiagramOptions)
        output = _decode_output(top["output"], output_directory=output_directory)
        if schema == 1:
            layout_payload = _object(top["layout"], path="renderRequest.layout")
            if layout_payload:
                raise CanonicalRequestDecodingError(
                    "A schema 1 Linear canonical request must have an empty layout object."
                )
            linear_layout = None
        else:
            linear_layout, similarity_alignment = _decode_linear_layout(
                top["layout"],
                schema=schema,
            )
        if schema == 1:
            similarity_alignment = None
        if schema < 6 and linear_layout is not None and linear_layout.multi_record_positions:
            # Schemas 2-5 wrote one ``#<card>@<row>`` per record card; as Web
            # Load promotes them, each card's row, read as the renderer reads a
            # row (OV-3313), becomes its gridRow, which the records an ALL card
            # expands to inherit.
            rows = [record_row_number(token.rpartition("@")[2]) for token in linear_layout.multi_record_positions]
            records = tuple(
                replace(record, presentation=replace(record.presentation, grid_row=row))
                if row is not None
                else record
                for record, row in zip(records, [*rows, *[None] * len(records)])
            )
            linear_layout = replace(linear_layout, multi_record_positions=None)
        request = LinearDiagramRequest(
            records=records,
            options=options,
            layout=linear_layout,
            similarity_alignment=similarity_alignment,
            output=output,
            file_names=file_names,
        )
        if legacy_similarity_alignment is not None:
            _with_legacy_similarity_alignment(
                request,
                legacy_similarity_alignment,
            )
        return request

    assert isinstance(options, CircularDiagramOptions)
    layout = _decode_circular_layout(top["layout"], schema=schema)
    if schema in {1, 2}:
        grouping = "grid" if layout is not None or len(records) > 1 else "single"
    if grouping == "batch":
        if layout is not None:
            raise CanonicalRequestDecodingError(
                "A Circular batch canonical request cannot define a grid layout."
            )
        return CircularBatchRequest(
            records=records,
            options=options,
            outputs=_decode_batch_outputs(
                top["output"],
                output_directory=output_directory,
                record_count=len(records),
            ),
            file_names=file_names,
        )
    output = _decode_output(top["output"], output_directory=output_directory)
    return CircularDiagramRequest(
        records=records,
        options=options,
        layout=layout,
        output=output,
        grouping=grouping,
        file_names=file_names,
    )


def _genbank_bytes(records: Sequence[Any], *, index: int) -> bytes:
    stream = StringIO()
    try:
        serializable = [deepcopy(record) for record in records]
        for record in serializable:
            record.annotations.setdefault("molecule_type", "DNA")
        SeqIO.write(serializable, stream, "genbank")
    except Exception as exc:
        raise CanonicalRequestEncodingError(
            f"Could not serialize in-memory record {index} as GenBank."
        ) from exc
    return stream.getvalue().encode("utf-8")


def _shared_record_selector(
    record_id: str, *, record_index: int, unique: bool
) -> RecordSelector:
    """A record of a shared resource: its ID when unique and usable, else its index."""

    if unique and not record_id.startswith("#"):
        selector = parse_record_selector(record_id)
        if selector is not None and selector.record_id == record_id:
            return selector
    return RecordSelector(
        raw=f"#{record_index + 1}", record_id=None, record_index=record_index
    )


# The resources of a source file read by the planner, by its source kind
# (``record_planning._source_details``, whose paths come in this order):
# (resource kind, source field). The wire kind is the camel-cased source kind.
_SOURCE_FILE_RESOURCES: Mapping[str, tuple[tuple[str, str], ...]] = {
    "genbank": (("genbank", "resourceId"),),
    "gff_fasta": (("gff3", "gffResourceId"), ("fasta", "fastaResourceId")),
    "fasta": (("fasta", "fastaResourceId"),),
}
# The request source each source kind decodes to, built from its paths in resource order.
_SOURCE_FILE_CLASSES: Mapping[str, Callable[..., RecordInputSource]] = {
    "genbank": GenBankInputSource,
    "gff_fasta": GffFastaInputSource,
    "fasta": FastaInputSource,
}


def _source_file_transform(record: Any) -> tuple[tuple[int, int] | None, bool] | None:
    """The crop and orientation that redraw ``record`` from its source file record.

    Each crop and reverse complement the planner applies moves the record's
    coordinate map (the source base of display base 1 and its step), and a
    crop marks the record; nothing else changes the bases it draws. Returns the
    cropped source span (``None`` when uncropped) and whether the drawn record
    is reverse-complemented, or ``None`` when the map is not a span of the
    source record.
    """

    annotations = record.annotations
    _base, step = _read_coord_map(record)
    source_length = annotations.get("gbdraw_source_length", len(record))
    first, last = _drawn_source_span(record)
    if _source_period(record) is not None and annotations.get("gbdraw_region_applied"):
        # A crop across the origin (D-28): its span starts after it ends.
        return (first, last), step < 0
    if not isinstance(source_length, int) or not 1 <= first <= last <= source_length:
        return None
    if annotations.get("gbdraw_region_applied"):
        return (first, last), step < 0
    if (first, last) != (1, source_length):
        return None
    return None, step < 0


def _record_turned_from(record: SeqRecord) -> SeqRecord | None:
    """The record as read that ``record``, a whole record drawn reverse-complemented, was turned from; else ``None``.

    Such a record draws its source record whole and reversed (``_source_file_transform``, the owner a Session's
    file records read their crop and Reverse from); turned back (``reverse_complemented_records``, which logs no
    turn: the figure drew none) it is that record, its features in source order. A Session writes it as that record
    with Reverse on (PD-OI-2242), as it writes a crop as the record it was cut from and its window. Turning back
    copies the record, so it is asked only where a Session writes the record so (``_encode_records``).
    """

    if _source_file_transform(record) != (None, True):
        return None
    return reverse_complemented_records((record,))[0]


def _crop_in_source(record: SeqRecord) -> tuple[SeqRecord, RecordWindow] | None:
    """The record a crop was cut from and the crop's window in it, when a Session can redraw the crop from them.

    A crop reads its flanking bases from the record it was cut from (its ``WindowSource``, OV-2890), which a
    GenBank copy of the crop leaves out. Written as that record and the crop's window, it is cropped again on
    replay and reads the same bases (D-64). A crop edited since its cut is written as that record with the edits
    (``_with_crop_edits``). Only a source drawn in its own coordinates (forward from base 1, as read) is written
    so; any other record gives ``None``.
    """

    stored = record.annotations.get(WINDOW_SOURCE_ANNOTATION)
    if not isinstance(stored, WindowSource) or not record.annotations.get("gbdraw_region_applied"):
        return None
    source = stored.record
    if source.annotations.get("gbdraw_region_applied"):
        return None
    # A crop of a reverse-complemented whole record: the record it was turned from is the record as read, and the
    # crop's window (in those coordinates) crops and orients it again.
    turned = _record_turned_from(source)
    if turned is not None:
        source = turned
    elif (stored.base, stored.step) != (1, 1):
        return None
    found = _source_file_transform(record)
    if found is None:
        return None
    span, reverse = found
    if span is None:
        return None
    window = RecordWindow(span[0], span[1], reverse)
    if stored.holds_for(record):
        return source, window
    edited = _with_crop_edits(source, record, window)
    return None if edited is None else (edited, window)


def _qualifiers_with_crop_edits(
    source: SeqFeature, cut: SeqFeature, edited: SeqFeature, five_prime_cut: Callable[[], FivePrimeCut],
) -> dict[str, object]:
    """The qualifiers of a source feature with only what an edit of its cut changed, added or removed.

    The frame of a CDS cut at its 5' end is the qualifier the cut writes as the crop reads it (OV-4295). An edited CDS
    keeps the source's frame unless the edit changed the frame or the type; else its frame is moved back through the
    cut (``cds_frame_qualifiers_before_five_prime_cut``, with ``five_prime_cut``, how the crop cut the source feature).
    A feature edited into another type is not cut as a CDS on replay, so its frame is written as the crop has it.
    """

    kept = {key: value for key, value in source.qualifiers.items()
            if key not in cut.qualifiers or key in edited.qualifiers}
    qualifiers = {**kept, **{key: value for key, value in edited.qualifiers.items() if cut.qualifiers.get(key) != value}}
    frame: Mapping[str, object] = edited.qualifiers
    if edited.type == "CDS":
        if cut.type == "CDS" and all(edited.qualifiers.get(key) == cut.qualifiers.get(key) for key in CDS_FRAME_QUALIFIERS):
            frame = source.qualifiers
        else:
            frame = cds_frame_qualifiers_before_five_prime_cut(source.qualifiers, edited.qualifiers, five_prime_cut())
    for key in CDS_FRAME_QUALIFIERS:
        if key in frame:
            qualifiers[key] = frame[key]
        else:
            qualifiers.pop(key, None)
    return deepcopy(qualifiers)


def _with_crop_edits(source: SeqRecord, crop: SeqRecord, window: RecordWindow) -> SeqRecord | None:
    """``source`` with the edits of ``crop``, its crop through ``window`` edited since the cut (OV-3034, D-84).

    The crop is compared with the source cut through ``window`` again, feature by feature by the source feature
    each was cut from, and only what differs is written to the source: a changed qualifier of a feature (on the
    whole source feature, so one the crop cut at an end keeps its full location), a changed type (likewise), a
    moved feature (``_same_location``; written at its new place, mapped back into the window and reversed back for a
    reverse-complemented crop, as the figure places it, and across the source's origin for a crop across it), a
    feature the crop left out, a feature added to the crop (mapped back likewise; a copy of a cut feature, and a
    feature that carries an index the crop did not cut, is one: ``edited_crop_draw_order``), and a changed name or
    annotation. A feature whose source feature the window no longer holds (one moved in the crop this crop was cut
    from) is written at its place too.

    A feature's place in the source is its source feature index on replay, so every feature the crop kept, and
    every feature outside the window (across the origin too), stays at its place. The added features follow the
    last feature the crop kept, in the order the crop draws them (``edited_crop_draw_order``): on replay they take
    the indexes the crop gives them, the ones after every index it carries (``_feature_source_index_map``).
    Cutting the result through the window again draws the edited crop with its flanks, each feature with the
    source feature index it has in the crop, unless the crop left out a feature that comes before others in the
    source (OV-3230). A crop across the origin is written so too (OV-3262). ``None`` (the crop is written as its
    own bytes) for a crop whose bases are no longer the source's bases in the window.
    """

    across_origin = window.start > window.end
    start_0, end_0 = window.start - 1, window.end
    # The window's bases, read from the source (two turns of it across its origin) and compared a span at a time.
    length = len(source)
    turns = two_turns(source.seq) if across_origin else source.seq
    low, high = (min(start_0, length), length + min(end_0, length)) if across_origin else (start_0, end_0)
    # A reverse-complemented crop is complemented as its record is: an RNA record as RNA (OV-3332).
    bases = sequence_view(turns, low, high, strand=-1 if window.reverse_complement else 1,
                          rna=window.reverse_complement and complemented_as_rna(source))
    if not same_bases(crop.seq, bases):
        return None
    spec = RegionSpec(
        raw=region_text(window.start, window.end, window.reverse_complement), file_selector=None, record_id=None,
        record_index=None, start=window.start, end=window.end, reverse_complement=window.reverse_complement,
    )
    recut = crop_record_to_region(source, spec, circular=across_origin)
    cut = {_source_feature_index(feature): feature for feature in recut.features}

    def in_source(feature: SeqFeature) -> SeqFeature:
        if window.reverse_complement:
            feature = reverse_complemented_records((SeqRecord(crop.seq, features=[feature]),))[0].features[0]
        shifted = feature._shift(start_0)
        if across_origin:
            shifted.location = location_on_one_turn(shifted.location, len(source))
        return shifted

    # The crop's features cut from the source, by the source feature each was cut from; any other was added.
    kept: dict[int, SeqFeature] = {}
    added: list[SeqFeature] = []
    for feature in edited_crop_draw_order(crop):
        index = _source_feature_index(feature)
        if index is None or index not in cut:
            added.append(in_source(feature))
        else:
            kept[index] = feature

    positions = _feature_source_index_map(source.features)
    last_kept = max(
        (place for place, feature in enumerate(source.features) if positions[id(feature)] in kept), default=-1
    )
    features = list(added) if last_kept < 0 else []
    for place, feature in enumerate(source.features):
        index = positions[id(feature)]
        if index in kept:
            edited, original = kept[index], cut[index]
            if not _same_location(edited.location, original.location):
                # A moved feature is a feature at its new place, live and on replay.
                feature = in_source(edited)
            elif (edited.type, edited.qualifiers, edited.id) != (original.type, original.qualifiers, original.id):
                feature = SeqFeature(feature.location, type=edited.type, id=edited.id,
                                     qualifiers=_qualifiers_with_crop_edits(feature, original, edited, partial(
                                         five_prime_cut_of_feature, source, spec, index, circular=across_origin)))
        elif index in cut:
            continue
        features.append(feature)
        if place == last_kept:
            features.extend(added)
    names = {name: getattr(crop, name) for name in ("id", "name", "description")
             if getattr(crop, name) != getattr(recut, name)}
    annotations = {key: value for key, value in source.annotations.items() if not str(key).startswith("gbdraw_")}
    for key in {*crop.annotations, *recut.annotations}:
        if str(key).startswith("gbdraw_") or crop.annotations.get(key) == recut.annotations.get(key):
            continue
        if key in crop.annotations:
            annotations[key] = crop.annotations[key]
        else:
            annotations.pop(key, None)
    edited_source = SeqRecord(
        source.seq,
        id=names.get("id", source.id),
        name=names.get("name", source.name),
        description=names.get("description", source.description),
        dbxrefs=list(crop.dbxrefs if crop.dbxrefs != recut.dbxrefs else source.dbxrefs),
        annotations=annotations,
    )
    edited_source.features = features
    return edited_source


def _source_file_transforms(
    records: Sequence[SeqRecord], origins: Sequence[RecordOrigin], paths: tuple[str, ...], *, per_record: bool
) -> list[tuple[tuple[int, int] | None, bool]] | None:
    """Each record's crop and orientation when the records are drawn from their files.

    ``origins`` say which record of the files the planner read each record
    from. Returns ``None`` unless each record drawn is the file's record, and
    each is drawn whole or cropped (its crop's window holds its own
    orientation) or whole and reverse-complemented (its Reverse, PD-OI-2242).
    Some records of the files may be left undrawn: a Circular grid's or
    batch's File card then draws the records the request names (OV-3531), so
    a reversed one keeps its Reverse there too. Only when ``per_record``
    allows it may a record of the files be drawn by several records (each with
    its own selector and window, OV-2716).
    """

    kind = origins[0].source_kind
    count = origins[0].source_record_count
    # The windows of one record draw that record once (D-01).
    indexes = sorted(
        {
            origin.window_of or position: origin.source_record_index for position, origin in enumerate(origins)
        }.values()
    )
    if not (
        len(paths) == len(_SOURCE_FILE_RESOURCES.get(kind, ()))
        and all(Path(path).is_file() for path in paths)
        and (indexes == list(range(count)) or (
            0 <= indexes[0]
            and indexes[-1] < count
            and (per_record or len(set(indexes)) == len(indexes))
        ))
        and all(origin.source_kind == kind and origin.source_record_count == count for origin in origins)
    ):
        return None
    found = [transform for record in records if (transform := _source_file_transform(record)) is not None]
    return found if len(found) == len(records) else None


def _encode_records(
    records: Sequence[RecordInput],
    *,
    resources: RequestResources,
    per_record: bool,
    origins: Mapping[int, RecordOrigin],
    identities: Sequence[str | None],
    rows: LinearRecordRows | None,
    named: frozenset[str],
    sampled: Callable[[], SampleWindows],
) -> tuple[list[dict[str, Any]], tuple[tuple[int, bool], ...], WrittenKeys, tuple[int, ...]]:
    """Encode records; the in-memory records of one source file share a resource.

    The planner projects each displayed record to an in-memory record. When
    they are records of their source file, each drawn once, that file's own
    bytes are the resource, and each record's crop (in source coordinates) and
    orientation are its window and reverse complement, as the Web writes them:
    the CLI binds the same file for the Web draft, so Session Load sees the
    request draw from its bound inputs. ``per_record`` says whether the Web
    draft selects each record (every Linear record, and a single Circular
    record); otherwise (a Circular grid or batch) every drawn record of the file
    reads the file, each whole, cropped or reversed. A crop given in memory is
    written as the record it was cut from and its window (PD-OI-044 scenario
    revision 5), and a whole record drawn reversed as the record it was turned
    from with Reverse on (PD-OI-2242), where the file is not written. Other records whose provenance names one source
    file are written as drawn to one GenBank resource named after that file.
    Records of a multi-record file are selected by record ID (by index when an
    ID is repeated or unusable), the shape the Web writes for the records it
    draws of one uploaded multi-record file, so a replay or Web load keeps one
    file as one File and one LOSAT source
    (:func:`gbdraw.comparisons.losat_jobs.losat_source_ids`) and draws only
    the selected records. Any other in-memory record is its own source and
    keeps its own resource.

    Also returns each record's persisted comparison frame ``(L, reversed)``
    (PD-OI-073): a record written as its reverse-complemented sequence has the
    displayed search frame, so comparison rows that touch it are written in
    that frame; a source file with a reverse complement keeps its rows. And
    the keys each record is written with where they differ from the key the
    request names it by (``WrittenKeys``), and the place among the written
    records of the record each request record is written in.

    Given-back units of a record with windows (their held origin names the
    record) are written as that record with one window each only where the
    replay draws what the plan draws (``_written_unit_groups``, by the plan's
    ``rows``, positions in drawing order, the record keys ``named`` by
    edits bound to a unit's own key, and the windows its samples are ``sampled``
    with); else each is a record of its own.
    ``origins`` are the records' held origins, ``identities`` the key of the
    record each draws (``drawn_record_identity``), read once by the caller.
    """

    groups: dict[tuple[str, ...], list[int]] = {}
    # The units of a record with windows its file writes: each unit's span and orientation in the file.
    file_units: dict[int, tuple[tuple[int, int] | None, bool]] = {}
    for position, origin in origins.items():
        if origin.source_paths:
            groups.setdefault(origin.source_paths, []).append(position)
    shared: dict[int, tuple[dict[str, Any], RecordSelector | None]] = {}
    transformed: dict[int, RecordInput] = {}
    # The IDs of the records each record's resource holds; ``None`` when it is the record's file itself (OV-4329).
    held: dict[int, tuple[str, ...] | None] = {}
    grouped = {position for members in groups.values() for position in members}
    # A crop or a whole reversed record is asked for the record it was cut or turned from only where it is written
    # so: here the records of no source file, below those of a file that is not written. Turning a reversed record
    # back copies it, which a record its file writes never needs.
    crops = {
        position: crop
        for position, record in enumerate(records)
        if position not in grouped and (crop := _in_memory_crop(record)) is not None
    }
    for paths, members in groups.items():
        # Only in-memory sources were grouped above.
        members_records = [
            cast(InMemoryRecordSource, records[position].source).record for position in members
        ]
        found = _source_file_transforms(
            members_records, [origins[position] for position in members], paths, per_record=per_record
        )
        if found is None:
            # Without the file, a crop or a whole reversed record is redrawn from the record it was cut or turned
            # from (below).
            crops.update(
                (position, crop) for position in members if (crop := _in_memory_crop(records[position])) is not None
            )
            members = [position for position in members if position not in crops]
            members_records = [
                cast(InMemoryRecordSource, records[position].source).record for position in members
            ]
        first = members[0] + 1 if members else 0
        if found is not None:
            file_resources = _SOURCE_FILE_RESOURCES[origins[members[0]].source_kind]
            source_payload: dict[str, Any] = {"kind": _camel(origins[members[0]].source_kind)}
            for path, (kind, field) in zip(paths, file_resources, strict=True):
                source_payload[field] = resources.add_bytes(
                    f"record-{first}-{kind}",
                    kind=kind,
                    name=resources.given_name(path),
                    # As the file holds them: a gzip input stays gzip in the Session file.
                    content=Path(path).read_bytes(),
                    # The file's own bytes, read by its name (D-47).
                    file_name=resources.given_name(path),
                )
            ids = [origins[position].source_record_id for position in members]
            record_indexes = [origins[position].source_record_index for position in members]
            # The file's other records may share an ID with a drawn record.
            unique = [origins[position].source_record_id_unique for position in members]
            single = origins[members[0]].source_record_count == 1
            held.update(dict.fromkeys(members))
        elif len(members) > 1:
            source_payload = _genbank_resource(resources, first, paths, members_records)
            ids = [str(record.id) for record in members_records]
            record_indexes = list(range(len(members)))
            unique = [ids.count(record_id) == 1 for record_id in ids]
            single = False
            held.update(dict.fromkeys(members, tuple(ids)))
        else:
            continue
        for offset, (position, record_id, record_index, is_unique) in enumerate(
            zip(members, ids, record_indexes, unique, strict=True)
        ):
            selector = None if single else _shared_record_selector(
                record_id,
                record_index=record_index,
                unique=is_unique,
            )
            if found is not None:
                span, reverse = found[offset]
                record = records[position]
                if origins[position].window_of is not None:
                    file_units[position] = found[offset]  # written below, alone or with the record's other units
                else:
                    transformed[position] = replace(
                        record,
                        windows=() if span is None else (RecordWindow(span[0], span[1], reverse),),
                        presentation=replace(
                            record.presentation, reverse_complement=reverse and span is None
                        ),
                    )
            shared[position] = (source_payload, selector)
    unit_groups, unit_key, absorbed = _written_units(
        records, identities, rows, named, origins, file_units, crops, sampled
    )
    for position in file_units:
        if position not in absorbed:
            units = unit_groups.get(position, (position,))
            transformed[position] = _record_of_units(
                records, [(member, file_units[member]) for member in units], record_key=unit_key[position]
            )
    _encode_crops(
        dict(sorted(crops.items())),  # In record order, as their resources are written.
        {first: (members, unit_key[first]) for first, members in unit_groups.items() if first in crops},
        records, resources, shared, transformed, absorbed, per_record=per_record,
    )
    for position, (source, _record) in crops.items():
        held.setdefault(position, (str(source.id),))
    _refuse_windows_across_linear_origins(transformed.values())
    payloads = {
        position: _encode_record(
            transformed.get(position, record),
            index=position + 1,
            resources=resources,
            shared_source=shared.get(position),
            source_record_ids=_record_ids_left_out(record, origins.get(position), held.get(position, ())),
        )
        for position, record in enumerate(records)
        if position not in absorbed
    }
    renamed = _written_keys(payloads, identities)
    frames = tuple(
        (len(record.source.record), True)
        if position not in transformed
        and isinstance(record.source, InMemoryRecordSource)
        and _read_coord_map(record.source.record)[1] == -1
        else (0, False)
        for position, record in enumerate(records)
    )
    return list(payloads.values()), frames, renamed, _written_places(payloads, unit_groups, len(records))


def _refuse_windows_across_linear_origins(records: Iterable[RecordInput]) -> None:
    """Refuse, as their replay's crop does (``refuse_span_across_linear_origin``), written ``records`` with a window
    across the origin of a record they draw linear (``drawn_circular``: by its topology option, else by the topology
    its record states, which a unit and a crop keep). Their live figure draws the unit or crop as a record of its
    own."""

    for record in records:
        if not isinstance(record.source, InMemoryRecordSource):
            continue
        held = record.source.record
        circular = drawn_circular(record.display.is_circular, detected_topology(held, "memory"))
        for window in record.windows:
            refuse_span_across_linear_origin(str(held.id), window.start, window.end, circular=circular)


def _held_origins_and_identities(
    records: Sequence[RecordInput],
) -> tuple[dict[int, RecordOrigin], list[str | None]]:
    """By position, where the planner read each record, while the record is unchanged since (OV-2923), read once per
    save; and the key of the record each draws (``drawn_identity_of``), read from those origins."""

    origins = {
        position: origin
        for position, record in enumerate(records)
        if isinstance(record.source, InMemoryRecordSource) and (origin := held_record_origin(record.source.record)) is not None
    }
    identities = [
        drawn_identity_of(record, lambda: origins[position].window_of if position in origins else None)
        for position, record in enumerate(records)
    ]
    return origins, identities


def _record_ids_left_out(
    record: RecordInput, origin: RecordOrigin | None, held: tuple[str, ...] | None
) -> tuple[str, ...]:
    """The IDs of every record of the file ``record`` was read from, when its resource holds only some (OV-4329).

    ``held`` are the IDs of the records the resource holds (``()``: the record's own), ``None`` when the resource
    is the file itself. A request record read from a Session keeps the IDs it was read with.
    """

    if origin is None:
        return record.source_record_ids
    ids = origin.source_record_ids
    if held is None:
        # The file read again holds only its own records; more were read from a Session that held some of them.
        return ids if len(ids) > origin.source_record_count else ()
    held_ids = held or (str(cast(InMemoryRecordSource, record.source).record.id),)
    return ids if set(ids) - set(held_ids) else ()


def _genbank_resource(
    resources: RequestResources, index: int, paths: tuple[str, ...], records: Sequence[SeqRecord]
) -> dict[str, Any]:
    """A GenBank resource of in-memory records, named after their one source file when they have one."""

    name = resources.given_name(paths[0]) if len(paths) == 1 and Path(paths[0]).name else f"record-{index}.gbk"
    return {"kind": "genbank", "resourceId": resources.add_bytes(
        f"record-{index}-genbank", kind="genbank", name=name, content=_genbank_bytes(records, index=index),
    )}


def _encode_crops(
    crops: Mapping[int, tuple[SeqRecord, RecordInput]],
    unit_groups: Mapping[int, tuple[tuple[int, ...], str]],
    records: Sequence[RecordInput],
    resources: RequestResources,
    shared: dict[int, tuple[dict[str, Any], RecordSelector | None]],
    transformed: dict[int, RecordInput],
    absorbed: set[int],
    *,
    per_record: bool,
) -> None:
    """Write each crop as the record it was cut from; ``unit_groups`` (by first position: the units and the key)
    are the units of one record with windows written as that record (D-01, ``_written_unit_groups``).

    Where the Web draft holds each record apart (``per_record``), the crops of one record read one resource of it;
    a Circular grid or batch draft reads each resource as one card of one record, so each crop has its own.
    """

    payloads: dict[int, dict[str, Any]] = {}
    for position, (source, record) in crops.items():
        if position in absorbed:
            continue
        payload = payloads.get(id(source)) if per_record else None
        if payload is None:
            payload = payloads[id(source)] = _genbank_resource(resources, position + 1, (), (source,))
        shared[position] = (payload, None)
        if position not in unit_groups:
            transformed[position] = record
            continue
        members, record_key = unit_groups[position]
        windows = [crops[member][1].windows[0] for member in members]
        transformed[position] = _record_of_units(
            records,
            [(member, ((window.start, window.end), window.reverse_complement))
             for member, window in zip(members, windows, strict=True)],
            record_key=record_key,
        )


# By the key a request names a record by, the keys the Session writes its records with, where they differ: the
# units of a record with windows written as records of their own (``_encode_records``).
WrittenKeys = Mapping[str, tuple[str, ...]]
# No reason: the Web words none for it, and drops a reason it does not know.
_UNWRITABLE_DIAGNOSTIC = {"code": "INPUT_INVALID", "field": "records"}


def _refuse_unwritable(reason: str) -> NoReturn:
    raise CanonicalRequestEncodingError(
        f"The Session cannot hold this drawing: its replay would draw another figure. {reason}",
        diagnostic=_UNWRITABLE_DIAGNOSTIC,
    )


def _written_units(
    records: Sequence[RecordInput],
    identities: Sequence[str | None],
    rows: LinearRecordRows | None,
    named: frozenset[str],
    origins: Mapping[int, RecordOrigin],
    file_units: Mapping[int, object],
    crops: Mapping[int, tuple[SeqRecord, RecordInput]],
    sampled: Callable[[], SampleWindows],
) -> tuple[dict[int, tuple[int, ...]], dict[int, str], set[int]]:
    """The given-back units of ``_encode_records`` written as one record with windows (``_written_unit_groups``), by
    the position of the first; the key each record of units is written with, by its first unit's position; and the
    positions after the first of each record, whose windows are written on the first (D-01).

    ``file_units`` are the units their file writes, ``crops`` the records written as the record they were cut from.
    Each record of units is written with the record's key, as before, unless another written record holds that key:
    a record written whole or a unit written alone under its own key, or an earlier record of units of it (in
    request order); then with its first unit's own key."""

    sources: dict[int, tuple[str, object]] = {
        **{position: ("file", (origins[position].source_paths, origins[position].source_record_index))
           for position in file_units},
        **{position: ("crop", source) for position, (source, _record) in crops.items()
           if (origin := origins.get(position)) is not None and origin.window_of is not None},
    }
    unit_groups = {
        members[0]: members for members in _written_unit_groups(records, identities, rows, sources, named, sampled)
    }
    absorbed = {position for members in unit_groups.values() for position in members[1:]}
    firsts = {first for first in [*file_units, *unit_groups] if first not in absorbed}
    # The keys of the other written records, each written with the key it was given.
    held = {
        given_record_key(records[position], position)
        for position in range(len(records))
        if position not in absorbed and position not in firsts
    }
    unit_key: dict[int, str] = {}
    for first in sorted(firsts):
        key = str(identities[first])
        unit_key[first] = key = given_record_key(records[first], first) if key in held else key
        held.add(key)
    return unit_groups, unit_key, absorbed


def _written_keys(payloads: Mapping[int, Mapping[str, Any]], identities: Sequence[str | None]) -> WrittenKeys:
    """By the key of the record each written record draws (``identities``, by position), the keys ``payloads``
    write its records with, where they differ. Records written with one key twice are refused."""

    keys = [str(payload["recordKey"]) for payload in payloads.values()]
    if len(set(keys)) != len(keys):
        _refuse_unwritable("Its records would be written with one key twice: "
                           + ", ".join(sorted({key for key in keys if keys.count(key) > 1})) + ".")
    by_identity: dict[str, list[str]] = {}
    for position, payload in payloads.items():
        if (identity := identities[position]) is not None:
            by_identity.setdefault(identity, []).append(str(payload["recordKey"]))
    return {identity: tuple(names) for identity, names in by_identity.items() if names != [identity]}


def _written_places(
    payloads: Mapping[int, object], unit_groups: Mapping[int, tuple[int, ...]], count: int
) -> tuple[int, ...]:
    """By request position, the place among the written records (``payloads``, by position) of the record each of
    ``count`` request records is written in: a unit of a record written with windows is written in its first unit's
    record (``unit_groups``, by the first's position)."""

    place = {position: index for index, position in enumerate(payloads)}
    first_of = {member: first for first, members in unit_groups.items() for member in members}
    return tuple(place[first_of.get(position, position)] for position in range(count))


def _unit_fields(record: RecordInput) -> tuple[object, ...]:
    """What a given-back unit of a record with windows keeps when it is written as one window of that record: all
    but its key, its orientation and column, which its window holds (``_record_of_units``); its subtitle, which a row
    of windows does not draw, and its label, which ``_unit_labels_kept`` compares (``plan_row_windows`` shows the
    row's name and each window's label); and its topology option, whose drawing ``_unit_topologies_kept``
    compares."""

    return (
        replace(record.presentation, reverse_complement=False, grid_column=None, subtitle=None, label=None),
        record.display.start_coordinate, record.cardinality, record.selector,
    )


# The (window, step) of each track a Linear drawing samples its records with by their topology, or None where the
# writer cannot tell them without reading a record's file (``_topology_sample_windows``).
SampleWindows = tuple[tuple[int, int], ...] | None


def _topology_sample_windows(request: DiagramRequest) -> SampleWindows:
    """The (window, step) of each track of ``request`` whose samples read past a record's end as its topology says
    (``sliding_windows``: a circular record's windows wrap round its origin, a linear one's stop): the GC content
    and skew tracks and the Depth tracks, each where the drawing shows it, at the windows the drawing samples with
    (``linear_shown_tracks``, ``linear_sample_windows``). A Depth slot counts as shown even where the drawing leaves
    it out for want of rows, which compares more. A feature density track on a window reads its own bases only,
    whatever its topology (``spans_may_cross_origin``). Only Linear rows draw units of one record side by side.

    None when the Auto window is to be read and a record is not one drawn unit in memory: its length is in its
    file."""

    if not isinstance(request, LinearDiagramRequest):
        return ()
    options = request.options
    cfg = apply_config_overrides(options.config, options.config_overrides)
    slots = options.tracks.linear_track_slots if options.tracks is not None else None
    shown = linear_shown_tracks(
        cfg, None if slots is None else parse_linear_track_slots(list(slots)),
        has_depth_input=canonical_depth_tracks(options, record_count=len(request.records)) is not None,
    )
    if not (shown.gc or shown.skew or shown.depth):
        return ()
    lengths = [
        len(record.source.record.seq) for record in request.records
        if isinstance(record.source, InMemoryRecordSource) and not record.windows and record.selector is None
        and record.cardinality is RecordCardinality.EXACTLY_ONE
    ]
    if (options.window is None or options.step is None) and len(lengths) != len(request.records):
        return None
    gc, depth = linear_sample_windows(
        cfg, lengths, options.window, options.step,
        depth_window=options.depth_window, depth_step=options.depth_step,
    )
    return (*([gc] if shown.gc or shown.skew else []), *([depth] if shown.depth else []))


def _unit_topologies_kept(
    first: RecordInput, units: Sequence[RecordInput], orders: Sequence[int], sampled: Callable[[], SampleWindows]
) -> bool:
    """Whether ``units`` (in drawing order, at ``orders`` in their row), written as one record drawn in the topology
    of ``first`` (the unit whose display options the record is written with, ``_record_of_units``), draw what they
    draw side by side. Where a unit's topology changes, each thing the topology changes is read from its owner:

    - the mark at each window edge, a bar at the first or last base of a linear record, and the length left out
      between two windows next to each other (``plan_row_windows``);
    - a window across the origin, which only a record drawn circular has (``unset_record_transform``);
    - the windows of its GC content, skew and Depth samples (``sliding_windows``, at ``sampled``): a circular
      record's wrap round its origin, a linear one's stop at its ends."""

    held = [cast(InMemoryRecordSource, unit.source).record for unit in units]
    live = [
        unset_record_transform(record, is_circular=unit.display.is_circular) for record, unit in zip(held, units)
    ]
    circular = drawn_circular(
        first.display.is_circular, detected_topology(cast(InMemoryRecordSource, first.source).record, "memory")
    )
    if all(transform.is_circular == circular for transform in live):
        return True
    if any(transform.crosses_origin and not (circular and transform.is_circular) for transform in live):
        return False
    written = [replace(transform, is_circular=circular) for transform in live]

    def marks(transforms: Sequence[RecordDisplayTransform]) -> object:
        plan = plan_row_windows(record_units(held, transforms), [""] * len(held))
        if plan is None:  # units of a record with windows always make a windowed row
            return None
        # A gap mark stands only between units next to each other in the row.
        return plan.edges, [
            gap for gap in plan.gaps if orders[gap.right_record_index] - orders[gap.left_record_index] == 1
        ]

    if marks(live) != marks(written):
        return False
    changed = [(record, before.is_circular) for record, before in zip(held, live) if before.is_circular != circular]
    windows = sampled()
    return windows is not None and all(
        _same_samples(sliding_windows(record, window, step, circular=topology),
                      sliding_windows(record, window, step, circular=circular))
        for record, topology in changed
        for window, step in windows
    )


def _same_samples(first: SlidingWindows, other: SlidingWindows) -> bool:
    """Whether two drawings of one record's samples read the same bases for each."""

    return (
        bool((first.starts == other.starts).all() and (first.ends == other.ends).all())
        and first.pieces == other.pieces
    )


def _unit_labels_kept(records: Sequence[RecordInput], row: Sequence[int] | None, members: Sequence[int]) -> bool:
    """Whether the units ``members`` (positions in request order) of ``row`` (positions in drawing order), written as
    one record with the first one's label (``_record_of_units``), leave the row's captions as drawn
    (``plan_row_windows``): its name, whether one of them or which other record of the row gives it, and each
    window's label. Without the row (``None``), only units that give one label leave them so in every row."""

    def label(position: int) -> str:
        return records[position].presentation.label or ""

    if row is None:
        return len({label(position) for position in members}) == 1

    def captions(given: Sequence[str]) -> tuple[object, ...]:
        # The units of ``row`` stand in for the drawn ones: the captions read only their places and labels.
        plan = plan_row_windows([
            RecordUnit(record_index=position, record_key=str(position), record_id="", span=(1, 1), reverse=False,
                       source_length=1, circular=False, is_window=position in members, window_index=None)
            for position in row
        ], given)
        assert plan is not None  # ``members`` are two windows or more
        giver = plan.name_record_index
        return (
            "" if giver is None else given[row.index(giver)],
            None if giver in members else giver,
            tuple(line.label for line in plan.lines),
        )

    return captions([label(position) for position in row]) == captions(
        [label(members[0] if position in members else position) for position in row]
    )


def _written_unit_groups(
    records: Sequence[RecordInput],
    identities: Sequence[str | None],
    rows: LinearRecordRows | None,
    sources: Mapping[int, tuple[str, object]],
    named: frozenset[str],
    sampled: Callable[[], SampleWindows],
) -> list[tuple[int, ...]]:
    """The given-back units (``sources``: each one's file record or the record it was cut from) written as one record
    with windows, the positions of each (D-01).

    ``rows`` are the plan's rows, positions in drawing order (``linear_record_rows``; ``None``: the layout's row
    positions place a record's units together, in rows only the loaded records resolve). Units of one record
    (``identities``) in a row are written as that record when it keeps all they draw: they draw one source, differ
    only in what a row of windows does not draw apart (``_unit_fields``, ``_unit_labels_kept``,
    ``_unit_topologies_kept`` with the windows their samples are ``sampled`` with), no edit is bound to their own
    keys (``named``), and the replay draws each row in the plan's order
    (``_in_drawing_order``). Records are counted by their first unit, so a record given between units of one record
    keeps its record index; the unit indexes that move are checked by ``_refuse_moved_units``. Two copies of a
    source are one source only where the plan draws the units side by side, as one record; elsewhere each is written
    apart, as their plannings wrote them. Units the plan draws side by side that cannot be written as one record are
    refused: written apart, the replay would draw them as several records.
    """

    contents: dict[int, RecordContent] = {}  # one content of each record cut from, built when first compared

    def content(source: SeqRecord) -> RecordContent:
        found = contents.get(id(source))
        if found is None:
            found = contents[id(source)] = RecordContent(source)
        return found

    def same_source(first: int, other: int, side_by_side: bool) -> bool:
        (kind, source), (other_kind, other_source) = sources[first], sources[other]
        if kind != other_kind or kind == "file":
            return kind == other_kind and source == other_source
        return source is other_source or (
            side_by_side and content(cast(SeqRecord, source)).same_as(content(cast(SeqRecord, other_source)))
        )

    # Each group that can be written as one record, and whether the plan draws two of its units next to each other.
    groups: dict[tuple[int, ...], bool] = {}
    for row in rows.rows if rows is not None else (tuple(range(len(records))),):
        by_record: dict[str | None, list[tuple[int, int]]] = {}
        for order, position in enumerate(row):
            by_record.setdefault(identities[position], []).append((order, position))
        for identity, members in by_record.items():
            if identity is None or len(members) < 2:  # records without a key are no windows of one record
                continue
            orders = [order for order, _position in members]
            positions = sorted(position for _order, position in members)
            side_by_side = rows is None or orders[-1] - orders[0] == len(members) - 1
            adjacent = rows is None or any(later - order == 1 for order, later in zip(orders, orders[1:]))
            given = all(position in sources for position in positions)
            faults = [fault for fault, holds in (
                ("one of them is not a window cut from that record", given),
                ("they draw different records",
                 given and all(same_source(positions[0], position, side_by_side) for position in positions[1:])),
                ("they draw different labels or topologies, or differ in start coordinate or record selection",
                 not given or len({_unit_fields(records[position]) for position in positions}) == 1
                 and _unit_labels_kept(records, None if rows is None else row, positions)
                 and _unit_topologies_kept(
                     records[positions[0]], [records[position] for _order, position in members], orders, sampled
                 )),
                ("edits name their own keys", not named.intersection(
                    given_record_key(records[position], position) for position in positions
                )),
            ) if not holds]
            if not faults:
                groups[tuple(positions)] = adjacent
            elif adjacent:
                _refuse_unwritable(
                    f"Record {identity!r} is drawn in windows that cannot be written as that record: "
                    + "; ".join(faults) + "."
                )
    if rows is None or rows.by_positions:  # row positions name records; a record's units take its place in window order
        return list(groups)
    return _in_drawing_order(groups, rows.rows, records, identities)


def _in_drawing_order(
    groups: Mapping[tuple[int, ...], bool],
    rows: tuple[tuple[int, ...], ...],
    records: Sequence[RecordInput],
    identities: Sequence[str | None],
) -> list[tuple[int, ...]]:
    """The ``groups`` (positions, and whether the plan draws two of them next to each other) whose records the replay
    draws in the plan's order of each of ``rows``; a group that would move a unit is written apart, or refused when
    two of its units stand next to each other, as written apart the replay would draw them as several records.

    The replay draws a row by column, a unit without a column by its unit index (``grid_placement_order``). A record
    of units takes the place of its first unit, its windows in position order; a group at consecutive positions keeps
    every unit index, so only the others are checked."""

    kept = dict(groups)
    while any(members[-1] - members[0] != len(members) - 1 for members in kept):
        first_of = {member: members[0] for members in kept for member in members}
        unit = {
            position: index
            for index, position in enumerate(
                sorted(range(len(records)), key=lambda position: (first_of.get(position, position), position))
            )
        }

        def place(position: int) -> tuple[int, int]:
            column = records[position].presentation.grid_column
            return (column if column is not None else unit[position], unit[position])

        moved = {position for row in rows if list(row) != sorted(row, key=place) for position in row}
        apart = [
            members for members in kept if members[-1] - members[0] != len(members) - 1 and moved.intersection(members)
        ]
        if not apart:
            break
        for members in apart:
            if kept.pop(members):
                _refuse_unwritable(
                    f"Record {identities[members[0]]!r} is drawn in windows that cannot be written as that record: "
                    "a record given between them would be drawn in another place."
                )
    return list(kept)


def _unit_keyed_records(options: CircularDiagramOptions | LinearDiagramOptions) -> frozenset[str]:
    """The record keys that feature overrides, placements and feature-identity annotations name: they bind to the
    key a unit is given with (``ResolvedRecordProvenance.record_identity_key``)."""

    named: set[str] = set()

    def name(record_key: str) -> str:
        named.add(record_key)
        return record_key

    _with_unit_keys(options, name)
    return frozenset(named)


def _with_unit_keys(
    options: CircularDiagramOptions | LinearDiagramOptions, key: Callable[[str], str]
) -> CircularDiagramOptions | LinearDiagramOptions:
    """``options`` with each record key that a feature override, placement or feature-identity annotation names
    replaced by ``key`` of it: the one list of the fields bound to the key a unit is given with."""

    def keyed(item: _UnitKeyed) -> _UnitKeyed:
        record_key = key(item.record_key)
        return item if record_key == item.record_key else replace(item, record_key=record_key)

    def annotation(item: RegionAnnotation) -> RegionAnnotation:
        target = item.target
        return replace(item, target=keyed(target)) if isinstance(target, FeatureIdentitySpan) else item

    annotations = options.annotations
    overrides = tuple(keyed(item) for item in options.feature_overrides)
    placements = tuple(keyed(item) for item in options.feature_placements)
    sets = () if annotations is None else tuple(
        replace(each, annotations=tuple(annotation(item) for item in each.annotations)) for each in annotations.sets
    )
    if (overrides, placements) == (options.feature_overrides, options.feature_placements) and (
        annotations is None or sets == annotations.sets
    ):
        return options
    return replace(
        options,
        feature_overrides=overrides,
        feature_placements=placements,
        annotations=None if annotations is None else replace(annotations, sets=sets),
    )


_UnitKeyed = TypeVar("_UnitKeyed", FeatureOverride, FeaturePlacementOverride, FeatureIdentitySpan)


def _written_options(
    request: DiagramRequest, written: Sequence[int], renamed: WrittenKeys, written_keys: Sequence[str]
) -> CircularDiagramOptions | LinearDiagramOptions:
    """``request``'s options as the Session writes them: every field that names a record names the record it is
    written as. ``written`` is the place among the written records of each request record's record, and
    ``written_keys`` the key that record is written with, by request position; ``renamed`` the keys the records
    each unit draws are written with (``WrittenKeys``).

    Feature overrides, placements and feature-identity annotations bind to the key each input is given with
    (``_unit_keyed_records``), so each names the key its input's record is written with. No input written inside
    another record is named by one: such units are written apart (``_written_unit_groups``)."""

    from gbdraw.api.request_render import resolve_request_records

    # The live records, read once and only by a check that needs them.
    drawn = cache(partial(resolve_request_records, request))
    given = {
        given_record_key(record, position): written_key
        for position, (record, written_key) in enumerate(zip(request.records, written_keys, strict=True))
    }
    options = _with_unit_keys(
        _with_written_record_selectors(request, written, renamed, drawn), lambda key: given.get(key, key)
    )
    return _with_written_color_rows(options, renamed, written_keys, drawn)


def _written_key(record_key: str, renamed: WrittenKeys) -> str:
    """The one key the record ``record_key`` is written with; refused when it is written as several records."""

    keys = renamed.get(record_key, (record_key,))
    if len(keys) != 1:
        _refuse_unwritable(f"A plan or edit names record {record_key!r}, which is written as the records {list(keys)}.")
    return keys[0]


def _instance_suffix(record_key: str) -> str:
    """How a feature instance ends (``feature_instance``)."""

    return FEATURE_INSTANCE_SEPARATOR + record_key


def _instance_pattern_suffix(record_key: str) -> str:
    """How the exact pattern of a feature instance ends (``exact_value_pattern``)."""

    return exact_value_pattern(_instance_suffix(record_key))[1:]


_INSTANCE_SPELLINGS = (_instance_suffix, _instance_pattern_suffix)


class _DrawnInstance(NamedTuple):
    """A feature instance a renamed record draws (``WrittenKeys``): live, and as the Session writes it."""

    feature: SeqFeature
    hash: str | None  # the feature's stable hash (``get_feature_hash``), which no record key changes; read once
    live_key: str  # the key its record is drawn with live
    written_key: str  # the key its record is written with
    live: str
    replayed: str


def _renamed_instances(
    renamed: WrittenKeys, written_keys: Sequence[str], drawn: ResolvedRecordCollection
) -> list[_DrawnInstance]:
    """Every feature instance that the records of a renamed record draw (``drawn``), live and as written
    (``written_keys``, by request position)."""

    found: list[_DrawnInstance] = []
    for record, provenance in zip(drawn.records, drawn.provenance, strict=True):
        live = str(record_identity_key(record) or "")
        if live not in renamed:
            continue
        written_key = written_keys[provenance.input_index]
        instance_of = feature_instances(record)
        for feature in record.features:
            if (instance := instance_of(feature)) is not None:
                found.append(_DrawnInstance(
                    feature, get_feature_hash(feature, str(record.id)), live, written_key, instance,
                    instance[: -len(live)] + written_key,
                ))
    return found


def _colored_by_rows(
    rows: Sequence[tuple[Mapping[str, object], Sequence[str]]], instances: Sequence[_DrawnInstance], replayed: bool
) -> list[set[int]]:
    """For each of ``rows`` (a ``hash`` color row and the values it is written with), the indexes of the
    ``instances`` it colors live, or as written (``replayed``). Whether a row colors a feature is decided as the
    renderer decides it (``iter_specific_color_rules``): its values are searched in the feature's stable hash and
    matched to the feature's whole instance.

    One pass: every row's values are compiled into one color map, each rule captioned with its row's place, so each
    feature is matched once, through the map's rule index, with the hash it was read with (N4)."""

    table = DataFrame(
        [{**row, "value": value, "caption": str(place)} for place, (row, values) in enumerate(rows) for value in values]
    )
    rules = build_specific_color_rules(table)
    colored: list[set[int]] = [set() for _ in rows]
    for index, item in enumerate(instances):
        for _color, place, _rank in iter_specific_color_rules(
            item.feature, rules, selector={"hash": item.hash}, instance=item.replayed if replayed else item.live
        ):
            colored[int(place)].add(index)
    return colored


def _respelled_hash_value(
    value: str, live: set[int], renamed: WrittenKeys, instances: Sequence[_DrawnInstance]
) -> list[str]:
    """The values a ``hash`` row of ``value``, which colors the ``live`` instances, is written with when it names an
    instance of a renamed record in an exact spelling (the instance or its exact pattern): once for each key whose
    records hold a feature it colors live, in that spelling. Else ``value`` alone."""

    spelled = next(
        ((record_key, spell) for record_key in renamed for spell in _INSTANCE_SPELLINGS
         if value.endswith(spell(record_key))),
        None,
    )
    if spelled is None:
        return [value]
    record_key, spell = spelled
    holding = {instances[index].written_key for index in live if instances[index].live_key == record_key}
    stem = value[: -len(spell(record_key))]
    return [stem + spell(key) for key in renamed[record_key] if key in holding] or [value]


def _written_hash_values(
    rows: Sequence[Mapping[str, object]], renamed: WrittenKeys, instances: Sequence[_DrawnInstance]
) -> list[list[str]]:
    """The values each ``hash`` color row of ``rows`` is written with, so that it colors on replay the features it
    colors live (``instances``, ``_colored_by_rows``).

    A row that colors on replay the features it colors live keeps its value; else its value is respelled
    (``_respelled_hash_value``). A row that would still color other features is refused."""

    given = [(row, [str(row["value"])]) for row in rows]
    live = _colored_by_rows(given, instances, replayed=False)
    kept = _colored_by_rows(given, instances, replayed=True)
    changed = [place for place in range(len(given)) if kept[place] != live[place]]
    written = [values for _row, values in given]
    for place in changed:
        written[place] = _respelled_hash_value(written[place][0], live[place], renamed, instances)
    respelled = _colored_by_rows([(given[place][0], written[place]) for place in changed], instances, replayed=True)
    if any(colored != live[place] for place, colored in zip(changed, respelled, strict=True)):
        _refuse_unwritable("Its color table names features by a pattern that the keys of the written records change.")
    return written


def _with_written_color_rows(
    options: CircularDiagramOptions | LinearDiagramOptions,
    renamed: WrittenKeys,
    written_keys: Sequence[str],
    drawn: Callable[[], ResolvedRecordCollection],
) -> CircularDiagramOptions | LinearDiagramOptions:
    """``options`` with every ``hash`` color row written so that it colors on replay the features it colors live
    when records are written under other keys (``WrittenKeys``, ``_written_hash_values``); a color table file that
    would need a change is refused. ``written_keys`` are the keys each request record's record is written with, by
    request position, and ``drawn`` the live records."""

    colors = options.colors
    if not renamed or colors is None:
        return options
    table = colors.color_table
    if table is None and colors.color_table_file is not None:
        table = read_color_table(colors.color_table_file)
    if table is None or not {"value", "qualifier_key", "feature_type"} <= set(table.columns):
        return options
    given = table.to_dict("records")
    hashed = [place for place, row in enumerate(given) if fold_qualifier_key(row["qualifier_key"]) == "hash"]
    written = dict(zip(hashed, _written_hash_values(
        [given[place] for place in hashed], renamed, _renamed_instances(renamed, written_keys, drawn())
    ) if hashed else ()))
    rows = [
        written_row
        for place, row in enumerate(given)
        for written_row in ([{**row, "value": each} for each in written[place]] if place in written else [row])
    ]
    if [row["value"] for row in rows] == list(table["value"]):
        return options
    if colors.color_table is None:
        _refuse_unwritable("Its color table file names features of a record written under other keys.")
    return replace(options, colors=replace(colors, color_table=DataFrame(rows, columns=table.columns)))


def _refuse_moved_units(request: DiagramRequest, written: Sequence[int]) -> None:
    """Refuse a request whose options name drawn records by their place where the written records move them.

    ``written`` is the place among the written records of each request record's record (``_encode_records``). A
    record given between units of one record written as that record is drawn after its windows in the replay, so
    the drawn records after its place move: a comparison, a pair of adjacent records (BLAST and protein tables, a
    LOSAT search), a per-record Depth source, and generated orthogroups or collinear blocks would bind to other
    records. Genetic codes need no check: they belong to a TLOSATX search, which the encoder refuses unresolved, as
    every search but LOSATP, before this runs."""

    if all(earlier <= later for earlier, later in zip(written, written[1:])):
        return  # every request record keeps its order, so every drawn record keeps its place
    options = request.options
    pairs: list[tuple[int, int]] = []
    per_record: list[Sequence[object]] = []
    named_all: list[str] = []
    if isinstance(options, LinearDiagramOptions):
        pairs += [(item.query_record_index, item.subject_record_index) for item in options.linear_comparisons or ()]
        pairs += [(index, index + 1) for index in range(len(options.blast_files or ()))]
        pairs += [(index, index + 1) for index in range(len(options.protein_comparisons or ()))]
        search = options.losat_search
        if search is not None:
            if search.pairs is None:
                named_all.append("its LOSAT search compares adjacent records")
            pairs += [(int(query), int(subject)) for query, subject in search.pairs or ()]
        if options.orthogroups is not None or options.collinearity_blocks is not None:
            named_all.append("its orthogroups or collinear blocks name records by their place")
    for track in canonical_depth_tracks(options, record_count=len(request.records)) or ():
        if isinstance(track.source, SequenceABC) and not isinstance(track.source, (str, bytes, bytearray)):
            per_record.append(track.source)
    if not (pairs or per_record or named_all):
        return
    from gbdraw.api.request_render import resolve_request_records

    # By drawn place in the replay, the drawn record of the live figure it holds: a written record draws its units
    # together, in their order.
    inputs = [provenance.input_index for provenance in resolve_request_records(request).provenance]
    order = sorted(range(len(inputs)), key=lambda unit: (written[inputs[unit]], unit))
    moved = {place for place, unit in enumerate(order) if place != unit}
    if not moved:
        return

    def entry(values: Sequence[object], place: int) -> object:
        return values[place] if place < len(values) else None

    def same(first: object, other: object) -> bool:
        return first is other or (
            not isinstance(first, DataFrame) and not isinstance(other, DataFrame) and first == other
        )

    reasons = list(named_all)
    if any(place in moved for pair in pairs for place in pair):
        reasons.append("its comparisons name records by their place")
    if any(not same(entry(values, place), entry(values, order[place])) for values in per_record for place in moved):
        reasons.append("its per-record Depth sources name records by their place")
    if reasons:
        _refuse_unwritable(
            "A record given between windows of one record is drawn after them when they are written as that record, "
            f"which moves drawn records {[place + 1 for place in sorted(moved)]}, and " + "; ".join(reasons) + "."
        )


def _with_written_record_selectors(
    request: DiagramRequest,
    written: Sequence[int],
    renamed: WrittenKeys,
    drawn: Callable[[], ResolvedRecordCollection],
) -> CircularDiagramOptions | LinearDiagramOptions:
    """``request``'s options with every annotation that selects a record (by ``#index``, by ID, or as the only record)
    selecting the record the Session writes it on, when a record is written as several records (``WrittenKeys``).
    ``written`` is the place among the written records of each request record's record, ``drawn`` the live records.
    Only coordinate and feature spans select a record so; a feature-identity annotation names its unit by key
    (``_written_options``).

    ``#index`` counts the records drawn, so the records after one written as several move. An annotation on a record
    written as several selects the one it lands on in the live figure, by ``#index``; one that lands on several of
    them is refused, as is an annotation table that would need a change."""

    options = request.options
    annotations = options.annotations
    if annotations is None or all(len(keys) == 1 for keys in renamed.values()):
        return options
    mode: Literal["circular", "linear"] = "linear" if isinstance(request, LinearDiagramRequest) else "circular"
    sets = materialize_annotation_sets(annotations, mode=mode)
    selecting = tuple(
        replace(each, annotations=spans)
        for each in sets
        if (spans := tuple(item for item in each.annotations if isinstance(item.target, (CoordinateSpan, FeatureSpan))))
    )
    if not selecting:
        return options
    # The records the live figure draws, and where each annotation lands on them (as the plan resolves it).
    live = drawn()
    record_of = [written[provenance.input_index] for provenance in live.provenance]
    landed: dict[tuple[str, str], set[int]] = {}
    for piece in resolve_annotations(selecting, live.records, mode=mode, record_transforms=live.transforms).annotations:
        landed.setdefault((piece.set_id, piece.id), set()).add(record_of[piece.record_index])

    def selector(set_id: str, annotation: RegionAnnotation) -> RegionAnnotation:
        target = annotation.target
        if not isinstance(target, (CoordinateSpan, FeatureSpan)):
            return annotation
        try:
            places = sorted({record_of[unit] for unit in select_record_units(live.records, target.record)})
        except ValueError:  # the live figure refuses it too
            return annotation
        if len(places) > 1:
            on = landed.get((set_id, annotation.id), set())
            if len(on) > 1:
                _refuse_unwritable(f"Annotation {set_id}/{annotation.id} lands on a record written as several records.")
            places = sorted(on) or places[:1]
        elif target.record is None or target.record.record_index is None:
            return annotation
        chosen = RecordSelector(raw=f"#{places[0] + 1}", record_id=None, record_index=places[0])
        return annotation if chosen == target.record else replace(annotation, target=replace(target, record=chosen))

    selected = tuple(
        replace(each, annotations=tuple(selector(each.id, item) for item in each.annotations)) for each in sets
    )
    if selected == sets:
        return options
    if not annotations.sets:
        _refuse_unwritable("Its annotation table selects records by a place or name the written records change.")
    return replace(options, annotations=replace(annotations, sets=selected))


def _in_memory_crop(record: RecordInput) -> tuple[SeqRecord, RecordInput] | None:
    """A crop or a whole reversed record given in memory as the record it was cut or turned from, and the request
    record that crops or turns it again (D-64, PD-OI-2242)."""

    if record.windows or not isinstance(record.source, InMemoryRecordSource):
        return None
    turned = _record_turned_from(record.source.record)
    if turned is not None:
        return turned, replace(
            record, presentation=replace(record.presentation, reverse_complement=not record.presentation.reverse_complement)
        )
    crop = _crop_in_source(record.source.record)
    if crop is None:
        return None
    source, window = crop
    reverse = window.reverse_complement != record.presentation.reverse_complement
    return source, replace(
        record,
        windows=(replace(window, reverse_complement=reverse),),
        presentation=replace(record.presentation, reverse_complement=False),
    )


def _record_of_units(
    records: Sequence[RecordInput],
    units: Sequence[tuple[int, tuple[tuple[int, int] | None, bool]]],
    *,
    record_key: str,
) -> RecordInput:
    """The record whose drawn units are ``units`` (position, (source span, reversed)), with one window per unit.

    Units of several windows are placed by their windows' columns, a record of one window by its presentation's
    (D-08), so a lone unit keeps its column where it was given."""
    first = records[units[0][0]]
    alone = len(units) == 1
    return replace(
        first,
        record_key=record_key,
        windows=tuple(
            RecordWindow(span[0], span[1], reverse, None if alone else records[position].presentation.grid_column)
            for position, (span, reverse) in units
            if span is not None
        ),
        presentation=replace(
            first.presentation, reverse_complement=False, grid_column=first.presentation.grid_column if alone else None
        ),
    )


def _encode_record(
    record: RecordInput,
    *,
    index: int,
    resources: RequestResources,
    shared_source: tuple[dict[str, Any], RecordSelector | None] | None = None,
    source_record_ids: Sequence[str] = (),
) -> dict[str, Any]:
    source = record.source
    selector = record.selector
    if shared_source is not None:
        source_payload, selector = shared_source
    elif isinstance(source, (GenBankInputSource, GffFastaInputSource, FastaInputSource)):
        source_kind, paths = _source_details(source)
        source_payload = {"kind": _camel(source_kind)}
        for path, (kind, field) in zip(paths, _SOURCE_FILE_RESOURCES[source_kind], strict=True):
            source_payload[field] = resources.add_path(f"record-{index}-{kind}", kind=kind, value=path)
    elif isinstance(source, InMemoryRecordSource):
        resource_id = resources.add_bytes(
            f"record-{index}-genbank",
            kind="genbank",
            name=f"record-{index}.gbk",
            # A crop edited since its cut lists its features as the figure draws them.
            content=_genbank_bytes((in_draw_order(source.record),), index=index),
        )
        source_payload = {"kind": "genbank", "resourceId": resource_id}
    else:  # pragma: no cover - RecordInput validates its source union.
        raise CanonicalRequestEncodingError(f"Unsupported record source at index {index}.")

    return {
        "recordKey": given_record_key(record, index - 1),
        "cardinality": record.cardinality.value,
        "display": _encode_record_display(record.display),
        "source": source_payload,
        "selector": _encode_selector(selector),
        "windows": [_encode_window(window) for window in record.windows],
        "presentation": _encode_record_presentation(record.presentation),
        # Only a record whose resource leaves records of its file out writes them (OV-4329).
        **({"sourceRecordIds": list(source_record_ids)} if source_record_ids else {}),
    }


def _encode_window(window: RecordWindow) -> StoredRecordWindow:
    return {
        "start": window.start,
        "end": window.end,
        "reverseComplement": window.reverse_complement,
        "column": window.column,
    }


def _decode_windows(value: object, *, path: str) -> tuple[RecordWindow, ...]:
    if not isinstance(value, list):
        raise CanonicalRequestDecodingError(f"{path} must be an array.")
    windows = []
    for index, item in enumerate(value):
        window_path = f"{path}[{index}]"
        window = _object(item, path=window_path, required={"start", "end", "reverseComplement", "column"})
        windows.append(RecordWindow(
            _integer(window["start"], f"{window_path}.start"),
            _integer(window["end"], f"{window_path}.end"),
            _boolean(window["reverseComplement"], f"{window_path}.reverseComplement"),
            _optional_integer(window["column"], f"{window_path}.column"),
        ))
    return tuple(windows)


def _encode_record_display(display: RecordDisplayOptions) -> dict[str, Any]:
    return {"isCircular": display.is_circular, "startCoordinate": display.start_coordinate}


def _encode_record_presentation(presentation: RecordPresentation) -> dict[str, Any]:
    return {
        "label": presentation.label,
        "subtitle": presentation.subtitle,
        "reverseComplement": presentation.reverse_complement,
        "gridRow": presentation.grid_row,
        "gridColumn": presentation.grid_column,
    }


def legacy_record_cardinality(mode: object, record: Mapping[str, Any]) -> RecordCardinality:
    """The cardinality of a request schema 1-5 record, which saved none.

    As Web Load promotes it (``promoteRenderRequestToSchema8``), a Linear
    record without selector and region draws every record of its source; any
    other record draws one.
    """

    if mode == "linear" and record.get("selector") is None and record.get("region") is None:
        return RecordCardinality.ALL
    return RecordCardinality.EXACTLY_ONE


def decode_record_source(
    value: object, *, path: str, resource_paths: Mapping[str, str | Path]
) -> RecordInputSource:
    """A request record's source (``records[].source``): its kind and the staged files it names, as the request
    source the planner reads. The one decoder of a record source: a request's records and the Web's ring planner
    (``gbdraw.web_support.comparison_sequences``), which reads the reference sources the next Generate names, read it.
    """

    source_payload = _object(value, path=path, required={"kind"}, exact=False)
    kind = source_payload["kind"]
    source_kind = next(
        (candidate for candidate in _SOURCE_FILE_RESOURCES if _camel(candidate) == kind), None
    )
    if source_kind is None:
        raise CanonicalRequestDecodingError(f"Unsupported record source kind at {path}: {kind!r}.")
    fields_of_kind = [field for _resource_kind, field in _SOURCE_FILE_RESOURCES[source_kind]]
    _require_exact_fields(source_payload, path=path, required={"kind", *fields_of_kind})
    return _SOURCE_FILE_CLASSES[source_kind](*(
        _resolve_resource(source_payload[field], path=f"{path}.{field}", resource_paths=resource_paths)
        for field in fields_of_kind
    ))


def _decode_record(
    value: object,
    *,
    index: int,
    mode: str,
    schema: int,
    resource_paths: Mapping[str, str | Path],
) -> RecordInput:
    path = f"renderRequest.records[{index - 1}]"
    required = {"source", "selector", "windows" if schema >= RECORD_WINDOWS_SCHEMA else "region", "presentation"}
    if schema >= 2:
        required.add("recordKey")
    if schema >= 6:
        required.add("cardinality")
    if schema >= DISPLAY_PLACEMENT_SCHEMA:
        required.add("display")
    item = _object(value, path=path, required=required, exact=False)
    _require_exact_fields(
        item, path=path, required=required,
        optional={"sourceRecordIds"} if schema >= RECORD_WINDOWS_SCHEMA else frozenset(),
    )
    # Written only when the record's resource leaves records of its file out (OV-4329).
    source_record_ids = item.get("sourceRecordIds", ())
    if "sourceRecordIds" in item and not (
        isinstance(source_record_ids, list) and source_record_ids
        and all(isinstance(record_id, str) and record_id for record_id in source_record_ids)
    ):
        raise CanonicalRequestDecodingError(f"{path}.sourceRecordIds must be an array of non-empty strings.")
    display = RecordDisplayOptions()
    if schema >= DISPLAY_PLACEMENT_SCHEMA:
        raw = _object(item["display"], path=f"{path}.display",
                      required={"isCircular", "startCoordinate"})
        display = RecordDisplayOptions(raw["isCircular"], raw["startCoordinate"])
    source = decode_record_source(item["source"], path=f"{path}.source", resource_paths=resource_paths)

    presentation_payload = _object(
        item["presentation"],
        path=f"{path}.presentation",
        required={"label", "subtitle", "reverseComplement", "gridRow", "gridColumn"},
    )
    presentation = RecordPresentation(
        label=_optional_string(presentation_payload["label"], f"{path}.presentation.label"),
        subtitle=_optional_string(
            presentation_payload["subtitle"], f"{path}.presentation.subtitle"
        ),
        reverse_complement=_boolean(
            presentation_payload["reverseComplement"],
            f"{path}.presentation.reverseComplement",
        ),
        grid_row=_optional_integer(
            presentation_payload["gridRow"], f"{path}.presentation.gridRow"
        ),
        grid_column=_optional_integer(
            presentation_payload["gridColumn"], f"{path}.presentation.gridColumn"
        ),
    )
    return RecordInput(
        source=source,
        cardinality=(
            RecordCardinality(item["cardinality"])
            if schema >= 6
            else legacy_record_cardinality(mode, item)
        ),
        selector=_decode_selector(item["selector"], path=f"{path}.selector"),
        # A schema <= 9 region is the record's one span (D-09); schema 10 stores its windows.
        **(
            {"windows": _decode_windows(item["windows"], path=f"{path}.windows")}
            if schema >= RECORD_WINDOWS_SCHEMA
            else {"region": _decode_region(item["region"], path=f"{path}.region")}
        ),
        presentation=presentation,
        display=display,
        record_key=(
            _required_string(item["recordKey"], f"{path}.recordKey")
            if schema >= 2
            else cli_input_record_key(index - 1)
        ),
        source_record_ids=source_record_ids,
    )


def _encode_selector(selector: RecordSelector | None) -> dict[str, Any] | None:
    if selector is None:
        return None
    if selector.record_id is not None:
        return {"kind": "recordId", "value": selector.record_id}
    return {"kind": "recordIndex", "index": selector.record_index}


def decode_record_selector(value: object, *, path: str) -> RecordSelector | None:
    """A record selector as the canonical request writes it (``recordId`` or ``recordIndex``), or null."""

    return _decode_selector(value, path=path)


def _decode_selector(value: object, *, path: str) -> RecordSelector | None:
    if value is None:
        return None
    selector = _object(value, path=path, required={"kind"}, exact=False)
    kind = selector["kind"]
    if kind == "recordId":
        _require_exact_fields(selector, path=path, required={"kind", "value"})
        record_id = selector["value"]
        if not isinstance(record_id, str) or not record_id:
            raise CanonicalRequestDecodingError(f"{path}.value must be a non-empty string.")
        return RecordSelector(raw=record_id, record_id=record_id, record_index=None)
    if kind == "recordIndex":
        _require_exact_fields(selector, path=path, required={"kind", "index"})
        record_index = _integer(selector["index"], f"{path}.index")
        if record_index < 0:
            raise CanonicalRequestDecodingError(f"{path}.index must be non-negative.")
        return RecordSelector(
            raw=f"#{record_index + 1}", record_id=None, record_index=record_index
        )
    raise CanonicalRequestDecodingError(f"Unsupported selector kind at {path}: {kind!r}.")


class StoredRecordWindow(TypedDict):
    """One window of a stored request record, as schema 10 writes it."""

    start: object
    end: object
    reverseComplement: object
    column: object


def released_ring_genome_files(item: object) -> list[object]:
    """One ring's genome files (``conservationFastaFiles``) of a stored request of schema 9 or older, as schema 10
    writes them.

    Those schemas wrote one file reference or null per ring; schema 10 writes a list per ring (none for a ring without
    a genome). The decoder reads an old request by this rule, and so does a reader of a stored payload that is not
    decoded. Values are not validated; the request decode does that.
    """

    return [] if item is None else [item]


def stored_record_windows(record: Mapping[str, object]) -> list[StoredRecordWindow]:
    """The windows of a stored request record of any schema, as schema 10 writes them.

    The one reader of a record's spans in a stored payload that is not decoded
    (Session hash, receipt and source readers): schema 10 writes ``windows``,
    returned as stored; a schema <= 9 ``region`` is one window, read as
    :func:`_decode_region` reads it (:func:`legacy_region_span`: a start greater
    than the end is the reversed span), which is what the Web's
    ``promoteRecordRegionsToWindows`` writes. Values are not validated; the
    request decode does that.
    """

    windows = record.get("windows")
    if isinstance(windows, list):
        return [
            StoredRecordWindow(
                start=item.get("start"),
                end=item.get("end"),
                reverseComplement=item.get("reverseComplement"),
                column=item.get("column"),
            )
            for item in windows
            if isinstance(item, Mapping)
        ]
    region = record.get("region")
    if not isinstance(region, Mapping):
        return []
    start, end, reverse = region.get("start"), region.get("end"), region.get("reverseComplement")
    if type(start) is int and type(end) is int and start > end:
        start, end, reverse = legacy_region_span(start, end, True)
    return [StoredRecordWindow(start=start, end=end, reverseComplement=reverse, column=None)]


def legacy_region_span(start: int, end: int, reverse: bool) -> tuple[int, int, bool]:
    """The span a schema <= 9 ``region`` draws: one whose start is greater than its end is the reversed span, as
    the Web read it in v0.14.5; only a schema 10 window whose start is after its end crosses the origin. The Web's
    reader is ``promoteRecordRegionsToWindows``."""

    return (end, start, True) if start > end else (start, end, reverse)


def _decode_region(value: object, *, path: str) -> RegionSpec | None:
    if value is None:
        return None
    region = _object(
        value,
        path=path,
        required=STORED_REGION_FIELDS,
    )
    selector = _decode_selector(region["selector"], path=f"{path}.selector")
    start = _integer(region["start"], f"{path}.start")
    end = _integer(region["end"], f"{path}.end")
    reverse = _boolean(region["reverseComplement"], f"{path}.reverseComplement")
    start, end, reverse = legacy_region_span(start, end, reverse)
    selector_text = selector.raw if selector is not None else ""
    coordinate_text = region_text(start, end, reverse)
    raw = f"{selector_text}:{coordinate_text}" if selector_text else coordinate_text
    return RegionSpec(
        raw=raw,
        file_selector=None,
        record_id=selector.record_id if selector else None,
        record_index=selector.record_index if selector else None,
        start=start,
        end=end,
        reverse_complement=reverse,
    )


def _encode_alignment_anchor(anchor: AlignmentAnchorIdentity, renamed: WrittenKeys) -> dict[str, Any]:
    return {
        "recordKey": _written_key(anchor.record_key, renamed),
        "biologicalFeatureId": anchor.biological_feature_id,
        "sourceFeatureIndex": anchor.source_feature_index,
        "stableFeatureSvgId": anchor.stable_feature_svg_id,
    }


def _encode_similarity_alignment_plan(
    plan: SimilarityAlignmentPlan | None,
    renamed: WrittenKeys,
) -> dict[str, Any] | None:
    """The stored plan, each record named by the key its records are written with (``_encode_records``)."""

    if plan is None:
        return None
    return {
        "schema": plan.schema,
        "groupId": plan.group_id,
        "reference": _encode_alignment_anchor(plan.reference, renamed),
        "records": [
            {
                "recordKey": _written_key(decision.record_key, renamed),
                "status": decision.status.value,
                "rationale": decision.rationale.value,
                "anchor": (
                    _encode_alignment_anchor(decision.anchor, renamed)
                    if decision.anchor is not None
                    else None
                ),
            }
            for decision in plan.records
        ],
    }


def _decode_alignment_anchor(
    value: object,
    *,
    path: str,
) -> AlignmentAnchorIdentity:
    payload = _object(
        value,
        path=path,
        required={
            "recordKey",
            "biologicalFeatureId",
            "sourceFeatureIndex",
            "stableFeatureSvgId",
        },
    )
    return AlignmentAnchorIdentity(
        record_key=payload["recordKey"],
        biological_feature_id=payload["biologicalFeatureId"],
        source_feature_index=payload["sourceFeatureIndex"],
        stable_feature_svg_id=payload["stableFeatureSvgId"],
    )


def _decode_similarity_alignment_plan(
    value: object,
    *,
    path: str,
) -> SimilarityAlignmentPlan | None:
    if value is None:
        return None
    payload = _object(
        value,
        path=path,
        required={"schema", "groupId", "reference", "records"},
    )
    raw_records = _array(payload["records"], path=f"{path}.records")
    decisions: list[AlignmentRecordDecision] = []
    for index, raw in enumerate(raw_records):
        decision_path = f"{path}.records[{index}]"
        decision = _object(
            raw,
            path=decision_path,
            required={
                "recordKey",
                "status",
                "rationale",
                "anchor",
            },
        )
        decisions.append(
            AlignmentRecordDecision(
                record_key=decision["recordKey"],
                status=AlignmentDecisionStatus(decision["status"]),
                rationale=AlignmentResolutionRationale(decision["rationale"]),
                anchor=(
                    _decode_alignment_anchor(
                        decision["anchor"],
                        path=f"{decision_path}.anchor",
                    )
                    if decision["anchor"] is not None
                    else None
                ),
            )
        )
    return SimilarityAlignmentPlan(
        schema=payload["schema"],
        group_id=payload["groupId"],
        reference=_decode_alignment_anchor(
            payload["reference"],
            path=f"{path}.reference",
        ),
        records=tuple(decisions),
    )


class EncodedRecordTranslation(TypedDict):
    """One ``renderRequest.layout.recordTranslations`` entry as a request stores it."""

    recordKey: str
    x: float
    y: float


def encode_record_translations(
    translations: SequenceABC[LinearRecordTranslation],
) -> list[EncodedRecordTranslation]:
    """The stored form of Linear record translations (the request layout, and the Web's Align at feature reply)."""

    return [
        {"recordKey": translation.record_key, "x": translation.x, "y": translation.y}
        for translation in translations
    ]


def _encode_layout(request: DiagramRequest, renamed: WrittenKeys) -> dict[str, Any]:
    """The stored layout; a Linear record translation is written for each key its record is written with, and a plan
    names the one key (``WrittenKeys``)."""

    if isinstance(request, CircularBatchRequest):
        return {}
    if isinstance(request, LinearDiagramRequest):
        if request.layout is None:
            return {}
        return {
            "recordGapPx": request.layout.record_gap_px,
            "multiRecordPositions": (
                list(request.layout.multi_record_positions)
                if request.layout.multi_record_positions is not None
                else None
            ),
            "recordTranslations": encode_record_translations([
                replace(translation, record_key=key)
                for translation in request.layout.record_translations
                for key in renamed.get(translation.record_key, (translation.record_key,))
            ]),
            # encode_canonical_request rejects an unresolved reference first.
            "similarityAlignment": _encode_similarity_alignment_plan(
                cast("SimilarityAlignmentPlan | None", request.similarity_alignment), renamed
            ),
        }
    if not isinstance(request, CircularDiagramRequest) or request.layout is None:
        return {}
    layout = request.layout
    return {
        "multiRecordSizeMode": layout.multi_record_size_mode,
        "multiRecordMinRadiusRatio": layout.multi_record_min_radius_ratio,
        "multiRecordColumnGapRatio": layout.multi_record_column_gap_ratio,
        "multiRecordRowGapRatio": layout.multi_record_row_gap_ratio,
        "multiRecordPositions": (
            list(layout.multi_record_positions)
            if layout.multi_record_positions is not None
            else None
        ),
        # A grid writes none of the circle's settings (``ONE_CIRCLE_LAYOUT_OPTIONS``).
        **(
            {_camel(name): getattr(layout, name) for name in sorted(ONE_CIRCLE_LAYOUT_OPTIONS)}
            if layout.record_layout == "one_circle"
            else {}
        ),
    }


def _encode_output(output: RenderOutputRequest) -> dict[str, Any]:
    return {
        "prefix": output.output_prefix,
        "formats": list(output.formats),
        "overwrite": False,
        "interactiveMetadataPolicy": output.interactive_metadata_policy,
    }


def _decode_circular_layout(
    value: object,
    *,
    schema: int,
) -> CircularMultiRecordOptions | None:
    layout = _object(value, path="renderRequest.layout")
    if not layout:
        return None
    required = {
        "multiRecordSizeMode",
        "multiRecordMinRadiusRatio",
        "multiRecordColumnGapRatio",
        "multiRecordRowGapRatio",
        "multiRecordPositions",
    }
    _require_exact_fields(
        layout, path="renderRequest.layout", required=required,
        optional=frozenset(map(_camel, ONE_CIRCLE_LAYOUT_OPTIONS)) if schema >= RECORD_LAYOUT_SCHEMA else frozenset(),
    )
    # A setting the request leaves out is its default.
    one_circle = {name: layout[_camel(name)] for name in ONE_CIRCLE_LAYOUT_OPTIONS if _camel(name) in layout}
    positions = layout["multiRecordPositions"]
    if positions is not None and (
        not isinstance(positions, list)
        or not all(isinstance(item, str) for item in positions)
    ):
        raise CanonicalRequestDecodingError(
            "renderRequest.layout.multiRecordPositions must be a string array or null."
        )
    size_mode = layout["multiRecordSizeMode"]
    if schema in {1, 2} and isinstance(size_mode, str):
        size_mode = LEGACY_MULTI_RECORD_SIZE_MODE_RENAMES.get(size_mode, size_mode)
    result = CircularMultiRecordOptions(
        multi_record_size_mode=size_mode,
        multi_record_min_radius_ratio=layout["multiRecordMinRadiusRatio"],
        multi_record_column_gap_ratio=layout["multiRecordColumnGapRatio"],
        multi_record_row_gap_ratio=layout["multiRecordRowGapRatio"],
        multi_record_positions=tuple(positions) if positions is not None else None,
        **one_circle,
    )
    _validate_dataclass_contract(result, path="layout", error="decode")
    return result


def _decode_linear_layout(
    value: object,
    *,
    schema: int,
) -> tuple[LinearMultiRecordOptions | None, SimilarityAlignmentPlan | None]:
    layout = _object(value, path="renderRequest.layout")
    if not layout:
        return None, None
    if schema >= 8:
        _require_exact_fields(
            layout,
            path="renderRequest.layout",
            required={
                "recordGapPx",
                "multiRecordPositions",
                "recordTranslations",
                "similarityAlignment",
            },
        )
        raw_positions = layout["multiRecordPositions"]
        if raw_positions is not None:
            positions = _array(
                raw_positions,
                path="renderRequest.layout.multiRecordPositions",
            )
            if not all(isinstance(item, str) and item.strip() for item in positions):
                raise CanonicalRequestDecodingError(
                    "renderRequest.layout.multiRecordPositions must contain non-empty text."
                )
        else:
            positions = None
        raw_translations = _array(
            layout["recordTranslations"],
            path="renderRequest.layout.recordTranslations",
        )
        translations: list[LinearRecordTranslation] = []
        for index, raw in enumerate(raw_translations):
            path = f"renderRequest.layout.recordTranslations[{index}]"
            item = _object(
                raw,
                path=path,
                required={"recordKey", "x", "y"},
            )
            translations.append(
                LinearRecordTranslation(
                    record_key=item["recordKey"],
                    x=item["x"],
                    y=item["y"],
                )
            )
        result = LinearMultiRecordOptions(
            record_gap_px=_stored_record_gap(layout["recordGapPx"], schema=schema),
            multi_record_positions=(
                tuple(positions) if positions is not None else None
            ),
            record_translations=tuple(translations),
        )
        _validate_dataclass_contract(result, path="layout", error="decode")
        return result, _decode_similarity_alignment_plan(
            layout["similarityAlignment"],
            path="renderRequest.layout.similarityAlignment",
        )
    _require_exact_fields(
        layout,
        path="renderRequest.layout",
        required=(
            {"recordGapPx"}
            if schema >= 6
            else {"recordGapPx", "multiRecordPositions"}
        ),
        optional={"multiRecordPositions"} if schema >= 6 else frozenset(),
    )
    positions = layout.get("multiRecordPositions")
    if positions is not None and (
        not isinstance(positions, list)
        or not all(isinstance(item, str) for item in positions)
    ):
        raise CanonicalRequestDecodingError(
            "renderRequest.layout.multiRecordPositions must be a string array or null."
        )
    result = LinearMultiRecordOptions(
        record_gap_px=_stored_record_gap(layout["recordGapPx"], schema=schema),
        multi_record_positions=tuple(positions) if positions is not None else None,
    )
    _validate_dataclass_contract(result, path="layout", error="decode")
    return result, None


def _stored_record_gap(value: object, *, schema: int) -> float | None:
    """A stored Linear record gap: null (Auto) only from ``RECORD_GAP_AUTO_SCHEMA`` on; a number is checked by
    ``LinearMultiRecordOptions``."""

    if value is None and schema < RECORD_GAP_AUTO_SCHEMA:
        raise CanonicalRequestDecodingError(
            "renderRequest.layout.recordGapPx must be a finite non-negative number."
        )
    return cast("float | None", value)


# The planner consumes it: a Session stores what the figure drew with
# (origin_feature: the record display starts it resolves to; auto_orient: the
# reverse flags of the records it reverses; anchor_feature: the record
# translations it resolves to, with_anchor_feature_translations; record_order:
# the layout's record positions it resolves to).
_PLANNER_ONLY_FIELDS = frozenset({"wrap_defaults", "origin_feature", "auto_orient", "anchor_feature", "record_order"})

_PLACEMENT_INPUT_FIELDS = frozenset({
    "feature_placements", "feature_placement_table", "feature_placement_table_file",
    "feature_overrides", "feature_override_table", "feature_override_table_file",
})


def _encode_diagram_options(
    options: CircularDiagramOptions | LinearDiagramOptions,
    *,
    record_count: int,
    resources: RequestResources,
    file_names: Mapping[str, str],
) -> dict[str, Any]:
    """``file_names`` are the request's names of the files it reads copies of (an unlabeled ring's label)."""

    default_options: CircularDiagramOptions | LinearDiagramOptions
    if isinstance(options, CircularDiagramOptions):
        default_options = _DEFAULT_CIRCULAR_OPTIONS
    elif isinstance(options, LinearDiagramOptions):
        default_options = _DEFAULT_LINEAR_OPTIONS
    else:
        raise CanonicalRequestEncodingError(
            "diagramOptions must use mode-specific options."
        )
    if (options.feature_placement_table is not None
            or options.feature_placement_table_file is not None):
        raise CanonicalRequestEncodingError(
            "Feature placement tables must be materialized before canonical encoding."
        )
    if (options.feature_override_table is not None
            or options.feature_override_table_file is not None):
        raise CanonicalRequestEncodingError(
            "Feature override tables must be materialized before canonical encoding."
        )
    depth_tracks = canonical_depth_tracks(
        options,
        record_count=record_count,
    )
    result: dict[str, Any] = {"featurePlacements": [
        {
            "recordKey": row.record_key,
            "biologicalFeatureId": row.biological_feature_id,
            "placement": ({"kind": "main"} if row.target.kind == "main" else {
                "kind": "lane", "side": row.target.side, "level": row.target.level,
            }),
        }
        for row in options.feature_placements
    ], "featureOverrides": [row.to_mapping() for row in options.feature_overrides]}
    for item in fields(options):
        name = item.name
        if (
            name in _COMPARISON_FIELDS
            or name in _ALL_DEPTH_INPUT_FIELDS
            or name in _PLACEMENT_INPUT_FIELDS
            or name in _PLANNER_ONLY_FIELDS
        ):
            continue
        if name == "conservation_search_results":
            assert isinstance(options, CircularDiagramOptions)
            if options.conservation_search_results:
                # Planner-resolved ring rows are stored as the Web stores them.
                result["conservationBlastFiles"] = [
                    {
                        "resourceId": resources.add_bytes(
                            f"conservation-blast-files-{index}",
                            kind=f"conservation-blast-files-{index}",
                            name=ring.name,
                            content=ring.text.encode("utf-8"),
                        ),
                        "representation": "file",
                    }
                    for index, ring in enumerate(options.conservation_search_results, start=1)
                ]
            continue
        value = getattr(options, name)
        default = getattr(default_options, name)
        if _same_default(value, default):
            continue
        if name == "tracks":
            value = _tracks_with_drawn_sides(options, value)
        result[_option_wire_key(name)] = _encode_option_value(name, value, resources=resources)
    overrides = result.get("configOverrides")
    if isinstance(overrides, MappingABC):
        # Stored overrides state each axis label style the request draws, so a reader takes an absent
        # one for an older writer's (D-24).
        # A full config states its own style; one without it reads as an older writer's, as the decoder reads it.
        config = result.get("config")
        stated = {**overrides}
        for section, label_path in zip(LEGACY_SCALAR_AXIS_LABEL_SECTIONS, SCALAR_AXIS_LABEL_PATHS):
            stated.setdefault(label_path, (
                DEFAULT_SCALAR_AXIS_LABELS if not isinstance(config, MappingABC)
                else config.get("objects", {}).get(section, {}).get("axis_labels", LEGACY_SCALAR_AXIS_LABELS)
            ))
        result["configOverrides"] = stated
    labels = _precomputed_ring_labels(options, file_names)
    if labels is not None:
        result["conservationLabels"] = _encode_option_value(
            "conservation_labels", labels, resources=resources
        )
    if depth_tracks is not None:
        result["depthTracks"] = _encode_depth_tracks(
            depth_tracks,
            resources=resources,
        )
    return result


def _precomputed_ring_labels(
    options: CircularDiagramOptions | LinearDiagramOptions, file_names: Mapping[str, str]
) -> tuple[str, ...] | None:
    """The drawn label of every precomputed ring, stored so a replay never derives one; a ring with no label takes
    the name its file was given as (``file_names``, :func:`given_file_name`).

    A Session without them predates D-03 and drew the full file name
    (``_decode_diagram_options``); a renamed resource would also change it.
    """

    files = tuple(getattr(options, "conservation_blast_files", None) or ())
    if not files:
        return None
    given = getattr(options, "conservation_labels", None)
    count = max(len(files), len(getattr(options, "conservation_dataframes", None) or ()))
    labels = []
    for index in range(count):
        label = str(given[index]) if given is not None and index < len(given) else ""
        given_name = given_file_name(file_names, files[index]) if index < len(files) else None
        labels.append(label if label.strip() else default_conservation_label(index, given_name))
    return tuple(labels)


def request_file_names(
    resource_paths: Mapping[str, str | Path], resource_names: Mapping[str, str] | None
) -> dict[str, str]:
    """The ``file_names`` of a request read from ``resource_paths``: by source path (:func:`source_path_key`), the
    name each resource's file was given as (``_resource_file_names``). The one builder of them: the decoder, a Web
    helper that reads staged resources without decoding a request (``resource_names``, the page's names), and the CLI
    replay of a Session's arguments (:attr:`gbdraw.session_io.SessionRunSpec.file_names`)."""

    names = _resource_file_names(resource_paths, resource_names or {})
    return {source_path_key(path): names[resource_id] for resource_id, path in resource_paths.items()}


def _resource_file_names(
    resource_paths: Mapping[str, str | Path], resource_names: Mapping[str, str]
) -> dict[str, str]:
    """The name of the file each resource was given as, by resource ID: the name the caller gives it (the Web Worker
    stages a resource under its content token and gives the name the page read; a Session replay gives the name Web
    Load gives each file, not the name of its copy), else the name of the file it is read from."""

    return {resource_id: resource_names.get(resource_id) or Path(path).name for resource_id, path in resource_paths.items()}


def _decode_diagram_options(
    value: object,
    *,
    mode: Literal["circular", "linear"],
    schema: int,
    resource_paths: Mapping[str, str | Path],
    resource_names: Mapping[str, str],
    file_names: Mapping[str, str],
) -> dict[str, Any]:
    """``file_names`` are the request's names of the files it reads copies of, by path (an unlabeled ring's label)."""

    payload = _object(value, path="renderRequest.diagramOptions")
    if schema in {1, 2}:
        payload = _migrate_legacy_feature_visibility_fields(payload)
    payload = with_automatic_scale_interval(payload)
    placements: tuple[FeaturePlacementOverride, ...] = ()
    if schema >= DISPLAY_PLACEMENT_SCHEMA:
        if not isinstance(payload.get("featurePlacements"), list):
            raise CanonicalRequestDecodingError("diagramOptions.featurePlacements must be an array.")
        placements = tuple(FeaturePlacementOverride.from_mapping(row)
                           for row in payload.pop("featurePlacements"))
        for row in placements:
            row.target.validate_mode(mode)
    overrides: tuple[FeatureOverride, ...] = ()
    if schema >= FEATURE_OVERRIDE_SCHEMA:
        if not isinstance(payload.get("featureOverrides"), list):
            raise CanonicalRequestDecodingError("diagramOptions.featureOverrides must be an array.")
        overrides = tuple(FeatureOverride.from_mapping(row) for row in payload.pop("featureOverrides"))
    for name, default in _SHARED_OPTION_WRONG_MODE_DEFAULTS[mode].items():
        key = _option_wire_key(name)
        if key in payload and payload[key] == default:
            payload.pop(key)
    options_type = (
        CircularDiagramOptions if mode == "circular" else LinearDiagramOptions
    )
    known = {
        _option_wire_key(item.name): item.name
        for item in fields(options_type)
        if item.name not in _COMPARISON_FIELDS
        and item.name not in _PLACEMENT_INPUT_FIELDS
        and item.name not in _RING_SEARCH_FIELDS
        and item.name not in _TABLE_PATH_FIELDS
        and item.name not in _PLANNER_ONLY_FIELDS
    }
    unknown = set(payload) - set(known)
    if unknown:
        raise CanonicalRequestDecodingError(
            "Unknown field(s) at renderRequest.diagramOptions: "
            + ", ".join(sorted(unknown))
            + ".",
            diagnostic=_REQUEST_FIELDS_INVALID,
        )
    decoded = {
        known[key]: _decode_option_value(
            known[key],
            raw,
            mode=mode,
            schema=schema,
            resource_paths=resource_paths,
            resource_names=resource_names,
        )
        for key, raw in payload.items()
    }
    decoded["feature_placements"] = placements
    decoded["feature_overrides"] = overrides
    if "conservationBlastFiles" in payload and "conservationLabels" not in payload:
        # Writers before D-03 stored no label for a precomputed ring and drew the name its file was given as.
        files = decoded.get("conservation_blast_files") or ()
        count = max(len(files), len(decoded.get("conservation_dataframes") or ()))
        decoded["conservation_labels"] = tuple(
            given_file_name(file_names, files[index]) if index < len(files) else f"Conservation {index + 1}"
            for index in range(count)
        )
    if decoded.get("config_overrides") is not None:
        decoded["config_overrides"] = _decode_config_overrides(
            decoded["config_overrides"],
            mode=mode,
            schema=schema,
        )
    if schema in {1, 2}:
        feature_shapes = dict(decoded.get("feature_shapes") or {})
        for feature_type, shape in LEGACY_FEATURE_SHAPES.items():
            feature_shapes.setdefault(feature_type, shape)
        decoded["feature_shapes"] = feature_shapes
    if schema in {1, 2}:
        _restore_legacy_sparse_defaults(decoded, mode=mode)
    return decoded


def with_stored_font_sizes_as_auto(payload: Mapping[str, Any]) -> dict[str, Any]:
    """Return a stored request with each font size <= 0 read as Auto, as Web Load does (Owner Q-13 a, OV-1282).

    The Session reader (``decode_session_request``) calls it; a fresh request,
    such as a Web Generate, keeps refusing such a size (PD-OI-081).

    A font size is a ``POSITIVE`` style leaf (``style_leaf_domain``), in
    ``config`` or ``configOverrides``. Auto is the value the request's base
    gives that path: an override leaf is dropped, and inside ``config`` (or an
    override that holds a table) the leaf takes the stored ``config`` value
    (for an override), else the packaged one, else ``None`` (a Linear
    definition line style then inherits its size). Changed containers are
    copies; the stored request stays as saved.
    """

    packaged: list[Mapping[str, object]] = []  # Read on the first replacement only.
    packaged_base = object()

    def lookup(tree: object, path: str) -> object:
        if tree is packaged_base:
            if not packaged:
                packaged.append(load_config_toml("gbdraw.data", "config.toml"))
            tree = packaged[0]
        for key in path.split("."):
            if not isinstance(tree, MappingABC) or key not in tree:
                return None
            tree = tree[key]
        return tree

    def read(value: object, path: str, where: str, bases: tuple[object, ...]) -> object:
        if isinstance(value, MappingABC):
            children = {
                key: read(child, f"{path}.{key}", f"{where}.{key}", bases) for key, child in value.items()
            }
            return children if any(children[key] is not value[key] for key in value) else value
        domain = style_leaf_domain(path)
        if (
            value is None  # Unset stays unset; only a stored number <= 0 is replaced.
            or domain is None
            or domain[0] != "POSITIVE"
            or read_stored_font_size(value, path=where) is not None
        ):
            return value
        return next((default for base in bases if (default := lookup(base, path)) is not None), None)

    result = dict(payload)
    stored = result.get("diagramOptions")
    if not isinstance(stored, MappingABC):
        return result
    options = dict(stored)
    result["diagramOptions"] = options
    config = options.get("config")
    if isinstance(config, MappingABC):
        options["config"] = {
            key: read(child, key, f"renderRequest.diagramOptions.config.{key}", (packaged_base,))
            for key, child in config.items()
        }
    overrides = options.get("configOverrides")
    if isinstance(overrides, MappingABC):
        bases = (options.get("config"), packaged_base)
        kept: dict[str, Any] = {}
        for key, value in overrides.items():
            where = f'renderRequest.diagramOptions.configOverrides["{key}"]'
            if isinstance(value, MappingABC):
                kept[key] = read(value, key, where, bases)
            elif read(value, key, where, ()) is value:
                kept[key] = value
            # Else dropped, as Web Load drops it: the base value applies.
        options["configOverrides"] = kept
    return result


def with_automatic_scale_interval(payload: Mapping[str, Any]) -> dict[str, Any]:
    """Return request ``diagramOptions`` with a scale interval <= 0 read as automatic.

    Every request writer drew it so; the CLI, the option objects, and the Web
    field refuse such a value as input (D-04), but a request keeps its meaning.
    The decoder and the Web Load check of the stored configuration use it.
    """

    def automatic(holder: object, key: str) -> object:
        if not isinstance(holder, Mapping):
            return holder
        value = holder.get(key)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or value > 0:
            return holder
        return {**holder, key: None}

    result = dict(payload)
    config = result.get("config")
    if isinstance(config, Mapping) and isinstance(objects := config.get("objects"), Mapping):
        scale = automatic(objects.get("scale"), "interval")
        if scale is not objects.get("scale"):
            result["config"] = {**config, "objects": {**objects, "scale": scale}}
    overrides = result.get("configOverrides")
    for key in ("objects.scale.interval", "scale_interval"):
        overrides = automatic(overrides, key)
    if overrides is not result.get("configOverrides"):
        result["configOverrides"] = overrides
    return result


def _migrate_legacy_feature_visibility_fields(
    payload: Mapping[str, Any],
) -> dict[str, Any]:
    """Move removed feature-table aliases at the legacy schema boundary."""

    migrated = dict(payload)
    for old_name, current_name in _LEGACY_FEATURE_VISIBILITY_RENAMES:
        if old_name not in migrated:
            continue
        old_value = migrated.pop(old_name)
        current_value = migrated.get(current_name)
        if old_value is not None and current_value is not None:
            raise CanonicalRequestDecodingError(
                f"renderRequest.diagramOptions cannot contain both "
                f"{old_name} and {current_name}."
            )
        if current_name not in migrated or current_value is None:
            migrated[current_name] = old_value
    return migrated


def _decode_config_overrides(
    value: object,
    *,
    mode: Literal["circular", "linear"],
    schema: int,
) -> dict[str, Any]:
    path = "renderRequest.diagramOptions.configOverrides"
    overrides = dict(_object(value, path=path))
    if schema in {1, 2}:
        for old_name, current_name in _LEGACY_CONFIG_OVERRIDE_KEYS.items():
            if old_name not in overrides:
                continue
            old_value = overrides.pop(old_name)
            current_value = overrides.get(current_name)
            if old_value is not None and current_value is not None:
                raise CanonicalRequestDecodingError(
                    f"{path} cannot contain both {old_name} and {current_name}."
                )
            if current_name not in overrides or current_value is None:
                overrides[current_name] = old_value
        if mode == "linear":
            for name, replacements in _LEGACY_LINEAR_CONFIG_OVERRIDE_VALUES.items():
                raw = overrides.get(name)
                if isinstance(raw, str):
                    overrides[name] = replacements.get(
                        raw.strip().lower(),
                        raw,
                    )
    else:
        retired = _retired_config_override(overrides)
        if retired is not None:
            raise CanonicalRequestDecodingError(
                f"{path} contains retired value {retired!r}; schema {schema} "
                "requires canonical config overrides."
            )
    migrated = migrate_flat_config_overrides(overrides, mode=mode, path=path)
    for label_path, style in _UNSTATED_SCALAR_AXIS_LABELS.items():
        migrated.setdefault(label_path, style)
    return migrated


def migrate_flat_config_overrides(
    overrides: Mapping[str, Any],
    *,
    mode: Literal["circular", "linear"],
    path: str,
) -> dict[str, Any]:
    """Project persisted flat aliases onto schema-derived dotted leaves.

    The decoder reads the overrides of every stored request with it, and so
    does the Web Load check of a stored request (OV-799).
    """

    legacy_label_paths = {
        "canvas.show_labels",
        "canvas.circular.show_labels",
        "canvas.linear.show_labels",
        "canvas.circular.allow_inner_labels",
    }
    migrated = {
        name: deepcopy(value)
        for name, value in overrides.items()
        if "." in name and name not in legacy_label_paths
    }
    migrated_sources = {name: name for name in migrated}
    consumed: set[str] = set()

    def assign(canonical_path: str, value: object, *, source: str) -> None:
        existing_source = migrated_sources.get(canonical_path)
        if existing_source is not None:
            if (
                existing_source == "gc_content_tick_interval"
                and source == "gc_content_large_tick_interval"
            ):
                migrated[canonical_path] = deepcopy(value)
                migrated_sources[canonical_path] = source
                return
            if migrated[canonical_path] == value:
                return
            raise CanonicalRequestDecodingError(
                f"{path} cannot contain both {existing_source} and {source}."
            )
        migrated[canonical_path] = deepcopy(value)
        migrated_sources[canonical_path] = source

    active_show_names = (
        ("show_labels", "canvas.show_labels", "canvas.circular.show_labels")
        if mode == "circular"
        else ("show_labels", "canvas.show_labels", "canvas.linear.show_labels")
    )
    wrong_show_name = (
        "canvas.linear.show_labels"
        if mode == "circular"
        else "canvas.circular.show_labels"
    )
    if overrides.get(wrong_show_name) is not None:
        raise CanonicalRequestDecodingError(
            f"{path}.{wrong_show_name} is for the other drawing mode."
        )
    consumed.add(wrong_show_name)
    legacy_scope: str | None = None
    legacy_scope_source: str | None = None
    for legacy_name in active_show_names:
        if legacy_name not in overrides:
            continue
        consumed.add(legacy_name)
        value = overrides[legacy_name]
        if value is None:
            continue
        circular_scope, linear_scope = _legacy_mode_label_scopes(
            value,
            mode=mode,
            path=f"{path}.{legacy_name}",
        )
        scope = circular_scope if mode == "circular" else linear_scope
        if legacy_scope is not None and legacy_scope != scope:
            raise CanonicalRequestDecodingError(
                f"{path} cannot contain conflicting {legacy_scope_source} "
                f"and {legacy_name} values."
            )
        legacy_scope = scope
        legacy_scope_source = legacy_name

    inner_label_names = (
        "allow_inner_labels",
        "canvas.circular.allow_inner_labels",
    )
    inner_labels: bool | None = None
    inner_source: str | None = None
    for legacy_name in inner_label_names:
        if legacy_name not in overrides:
            continue
        consumed.add(legacy_name)
        value = overrides[legacy_name]
        if value is None:
            continue
        if not isinstance(value, bool):
            raise CanonicalRequestDecodingError(
                f"{path}.{legacy_name} must be a boolean."
            )
        if inner_labels is not None and inner_labels != value:
            raise CanonicalRequestDecodingError(
                f"{path} cannot contain conflicting {inner_source} "
                f"and {legacy_name} values."
            )
        inner_labels = value
        inner_source = legacy_name

    if mode == "circular":
        if legacy_scope == "outer" and inner_labels:
            legacy_scope = "both"
        elif legacy_scope is None and inner_labels:
            legacy_scope = "both"
        if legacy_scope is not None:
            assign(
                "labels.circular.scope",
                legacy_scope,
                source=legacy_scope_source or inner_source or "legacy labels",
            )
    elif inner_labels:
        raise CanonicalRequestDecodingError(
            f"{path}.{inner_source} is Circular-only."
        )
    elif legacy_scope is not None:
        assign(
            "labels.linear.scope",
            legacy_scope,
            source=legacy_scope_source or "legacy labels",
        )

    for legacy_name, canonical_paths in _LEGACY_FLAT_CONFIG_OVERRIDE_PATHS.items():
        if legacy_name not in overrides:
            continue
        consumed.add(legacy_name)
        value = overrides[legacy_name]
        # The Web writer stored a null blacklist for a filter mode other than
        # Blacklist: no blacklist, not the packaged one.
        if value is None and legacy_name == "label_blacklist":
            value = []
        if value is None:
            continue
        if legacy_name == "label_blacklist" and isinstance(value, str):
            value = split_typed_list(value)
        for canonical_path in canonical_paths:
            assign(canonical_path, value, source=legacy_name)

    if "label_font_size" in overrides:
        consumed.add("label_font_size")
        value = overrides["label_font_size"]
        if value is not None:
            prefix = (
                "labels.font_size"
                if mode == "circular"
                else "labels.font_size.linear"
            )
            for suffix in ("short", "long"):
                assign(
                    f"{prefix}.{suffix}",
                    value,
                    source="label_font_size",
                )

    if "circular_definition_font_size" in overrides:
        consumed.add("circular_definition_font_size")
        value = overrides["circular_definition_font_size"]
        if value is not None:
            # The interval follows this font when the override is applied.
            assign(
                "objects.definition.circular.font_size",
                value,
                source="circular_definition_font_size",
            )

    if "linear_definition_line_styles" in overrides:
        consumed.add("linear_definition_line_styles")
        line_styles = overrides["linear_definition_line_styles"]
        if line_styles is not None:
            if not isinstance(line_styles, MappingABC):
                raise CanonicalRequestDecodingError(
                    f"{path}.linear_definition_line_styles must be an object."
                )
            for line_kind, style in line_styles.items():
                if not isinstance(style, MappingABC):
                    raise CanonicalRequestDecodingError(
                        f"{path}.linear_definition_line_styles.{line_kind} "
                        "must be an object."
                    )
                for property_name, property_value in style.items():
                    if property_value is None:
                        continue
                    assign(
                        "objects.definition.linear.line_styles."
                        f"{line_kind}.{property_name}",
                        property_value,
                        source=(
                            "linear_definition_line_styles."
                            f"{line_kind}.{property_name}"
                        ),
                    )

    raw_filtering = {
        raw_name: deepcopy(overrides[legacy_name])
        for legacy_name, raw_name in _LEGACY_FILTERING_RAW_KEYS.items()
        if legacy_name in overrides and overrides[legacy_name] is not None
    }
    consumed.update(
        legacy_name
        for legacy_name in _LEGACY_FILTERING_RAW_KEYS
        if legacy_name in overrides
    )
    if raw_filtering:
        assign(
            "labels.filtering.raw",
            raw_filtering,
            source=", ".join(
                legacy_name
                for legacy_name in _LEGACY_FILTERING_RAW_KEYS
                if legacy_name in overrides
                and overrides[legacy_name] is not None
            ),
        )

    for name, value in overrides.items():
        if name not in consumed and "." not in name:
            migrated[name] = deepcopy(value)
    return migrated


def _legacy_mode_label_scopes(
    value: object,
    *,
    mode: Literal["circular", "linear"],
    path: str,
) -> tuple[
    Literal["none", "outer"],
    Literal["none", "all", "first", "orthogroup_top"],
]:
    if isinstance(value, bool):
        return ("outer" if value else "none"), ("all" if value else "none")
    if not isinstance(value, str):
        raise CanonicalRequestDecodingError(
            f"{path} must be a boolean or label policy."
        )
    normalized = value.strip().lower()
    aliases = {
        "true": "all",
        "yes": "all",
        "on": "all",
        "false": "none",
        "no": "none",
        "off": "none",
    }
    normalized = aliases.get(normalized, normalized)
    if normalized not in {"all", "first", "orthogroup_top", "none"}:
        raise CanonicalRequestDecodingError(
            f"{path} contains unsupported label policy {value!r}."
        )
    if mode == "circular" and normalized in {"first", "orthogroup_top"}:
        raise CanonicalRequestDecodingError(
            f"{path} contains Linear-only label policy {normalized!r}."
        )
    circular_scope: Literal["none", "outer"] = "outer" if normalized == "all" else "none"
    return circular_scope, cast(
        'Literal["none", "all", "first", "orthogroup_top"]', normalized
    )


def _retired_config_override(overrides: Mapping[str, Any]) -> str | None:
    for old_name in _LEGACY_CONFIG_OVERRIDE_KEYS:
        if old_name in overrides:
            return old_name
    for name, replacements in _LEGACY_LINEAR_CONFIG_OVERRIDE_VALUES.items():
        raw = overrides.get(name)
        if isinstance(raw, str):
            normalized = raw.strip().lower()
            if normalized in replacements:
                return f"{name}={normalized}"
    return None


def _restore_legacy_sparse_defaults(
    decoded: dict[str, Any],
    *,
    mode: Literal["circular", "linear"],
) -> None:
    """Keep supported sparse payloads on the defaults they were saved with.

    Canonical schemas 1 and 2 omitted values equal to the
    shared Python defaults. Fresh requests now use mode-specific profiles, so
    the compatibility reader materializes the historical values before the
    typed request applies the current profile.
    """

    for name, default in _LEGACY_SPARSE_COMPARISON_DEFAULTS.items():
        decoded.setdefault(name, default)
    decoded.setdefault("selected_features_set", LEGACY_FEATURE_TYPES)

    if decoded.get("config") is not None:
        return
    explicit_overrides = decoded.get("config_overrides")
    if explicit_overrides is not None and not isinstance(
        explicit_overrides, MappingABC
    ):
        return
    overrides = dict(_LEGACY_SPARSE_CONFIG_OVERRIDES[mode])
    overrides.update(
        {
            key: value
            for key, value in (explicit_overrides or {}).items()
            if value is not None
        }
    )
    decoded["config_overrides"] = overrides


def _encode_depth_source(
    value: object,
    *,
    name: str,
    resources: RequestResources,
    track: DepthTrackInput,
) -> dict[str, str]:
    if isinstance(value, DataFrame):
        return _table_ref(name, value, resources=resources)
    if isinstance(value, (str, Path)):
        # Under the name the track read the file's format from, not its copy's (a replay's or a region drawing's
        # request saved again, D-51): the saved request reads the file as the track does.
        return _file_ref(name, value, resources=resources, file_name=track.file_name(value))
    raise CanonicalRequestEncodingError(
        f"{name} must be a path or pandas DataFrame."
    )


def canonical_depth_tracks(
    options: CircularDiagramOptions | LinearDiagramOptions,
    *,
    record_count: int,
) -> tuple[DepthTrackInput, ...] | None:
    """The logical tracks the request draws, as the renderer reads them (``depth_track_inputs``, one projection of
    the compatibility depth inputs)."""

    try:
        return depth_track_inputs(
            options,
            record_count=record_count,
            heights=options.depth_track_heights if isinstance(options, LinearDiagramOptions) else None,
        )
    except ValidationError as exc:
        raise CanonicalRequestEncodingError(str(exc), diagnostic=exc.diagnostic) from exc


# A series setting's default (DepthTrackInput's), which the request leaves out: a track without settings encodes as
# before they existed, and a request written before reads with them.
_DEPTH_TRACK_SERIES_DEFAULTS: Mapping[str, object] = {
    item.name: item.default for item in fields(DepthTrackInput) if item.name in DEPTH_TRACK_SERIES_FIELDS
}


def _encode_depth_tracks(
    value: object,
    *,
    resources: RequestResources,
) -> list[dict[str, Any]]:
    tracks = _sequence(value, name="depth_tracks")
    encoded: list[dict[str, Any]] = []
    for track_index, track in enumerate(tracks, start=1):
        if not isinstance(track, DepthTrackInput):
            raise CanonicalRequestEncodingError(
                "depth_tracks must contain DepthTrackInput values."
            )
        source_name = f"depth-tracks-{track_index}-source"
        source = track.source
        if isinstance(source, SequenceABC) and not isinstance(
            source,
            (str, bytes, bytearray),
        ) and not isinstance(source, DataFrame):
            encoded_source: object = [
                (
                    _encode_depth_source(
                        item,
                        name=f"{source_name}-record-{record_index}",
                        resources=resources,
                        track=track,
                    )
                    if item is not None
                    else None
                )
                for record_index, item in enumerate(source, start=1)
            ]
        else:
            encoded_source = _encode_depth_source(
                source,
                name=source_name,
                resources=resources,
                track=track,
            )
        # The stated format, as the Web writes it: each file is stored under the name the track read it by
        # (_encode_depth_source), so the request reads it in the same format, and a copy given a new file reads that
        # file by its own name.
        series = {name: getattr(track, name) for name in _DEPTH_TRACK_SERIES_DEFAULTS}
        encoded.append(
            {
                "source": encoded_source,
                "label": track.label,
                "color": track.color,
                "height": track.height,
                "largeTickInterval": track.large_tick_interval,
                "smallTickInterval": track.small_tick_interval,
                "tickFontSize": track.tick_font_size,
                **{
                    _camel(name): setting
                    for name, default in _DEPTH_TRACK_SERIES_DEFAULTS.items()
                    if (setting := series[name]) != default
                },
            }
        )
    return encoded


def _decode_depth_source(
    value: object,
    *,
    name: str,
    resource_paths: Mapping[str, str | Path],
) -> str | DataFrame:
    ref = _object(
        value,
        path=f"resource reference {name}",
        required={"resourceId", "representation"},
    )
    representation = ref["representation"]
    if representation == "canonicalTsv":
        return _decode_table_ref(
            ref,
            name=name,
            resource_paths=resource_paths,
        )
    if representation == "file":
        return str(
            _decode_file_ref(
                ref,
                name=name,
                resource_paths=resource_paths,
            )
        )
    raise CanonicalRequestDecodingError(
        f"Unsupported resource representation for {name}: {representation!r}."
    )


def _decode_depth_tracks(
    value: object,
    *,
    resource_paths: Mapping[str, str | Path],
    resource_names: Mapping[str, str],
) -> tuple[DepthTrackInput, ...]:
    raw_tracks = _array(
        value,
        path="renderRequest.diagramOptions.depthTracks",
    )
    decoded: list[DepthTrackInput] = []
    required = {
        "source",
        "label",
        "color",
        "height",
        "largeTickInterval",
        "smallTickInterval",
        "tickFontSize",
    }
    series_keys = {_camel(name): name for name in DEPTH_TRACK_SERIES_FIELDS}
    for track_index, raw_track in enumerate(raw_tracks, start=1):
        path = f"renderRequest.diagramOptions.depthTracks[{track_index - 1}]"
        track = _object(raw_track, path=path)
        _require_exact_fields(track, path=path, required=required, optional=set(series_keys))
        series = {name: track.get(key, _DEPTH_TRACK_SERIES_DEFAULTS[name]) for key, name in series_keys.items()}
        raw_source = track["source"]
        source_name = f"depth-tracks-{track_index}-source"
        refs = raw_source if isinstance(raw_source, list) else [raw_source]
        if isinstance(raw_source, list):
            source: object = tuple(
                (
                    _decode_depth_source(
                        item,
                        name=f"{source_name}-record-{record_index}",
                        resource_paths=resource_paths,
                    )
                    if item is not None
                    else None
                )
                for record_index, item in enumerate(raw_source, start=1)
            )
        else:
            source = _decode_depth_source(
                raw_source,
                name=source_name,
                resource_paths=resource_paths,
            )
        decoded.append(
            DepthTrackInput(
                source=source,
                label=_optional_string(track["label"], f"{path}.label"),
                color=_optional_string(track["color"], f"{path}.color"),
                height=track["height"],
                large_tick_interval=track["largeTickInterval"],
                small_tick_interval=track["smallTickInterval"],
                tick_font_size=track["tickFontSize"],
                format=series["format"],
                # The names the series' files were given as (D-36), by the path of the copy the reader sees, which is
                # named otherwise.
                file_names={
                    item: resource_names[ref["resourceId"]]
                    for ref, item in zip(refs, source if isinstance(source, tuple) else (source,), strict=True)
                    if isinstance(item, str)
                },
                agg=series["agg"],
                style=series["style"],
                negative_color=_optional_string(series["negative_color"], f"{path}.negativeColor"),
                baseline=series["baseline"],
                min_value=series["min_value"],
                max_value=series["max_value"],
                unit=_series_unit(series["unit"], f"{path}.unit"),
            )
        )
    return tuple(decoded)


def _series_unit(value: object, path: str) -> str:
    """A series' unit: any text, empty for none (not null)."""

    if not isinstance(value, str):
        raise CanonicalRequestDecodingError(f"{path} must be a string.", diagnostic=_REQUEST_FIELDS_INVALID)
    return value


def _encode_feature_density_tracks(value: object) -> list[dict[str, object]]:
    """Each track as one object with a key per field (camelCase), its query as one object with a key per field."""

    encoded: list[dict[str, object]] = []
    for track in _sequence(value, name="feature_density_tracks"):
        if not isinstance(track, FeatureDensityTrack):
            raise CanonicalRequestEncodingError("feature_density_tracks must contain FeatureDensityTrack values.")
        query = {key: getattr(track.query, item.name) for key, item in _class_field_defs(FeatureQuery).items()}
        encoded.append({
            key: query if item.name == "query" else getattr(track, item.name)
            for key, item in _class_field_defs(FeatureDensityTrack).items()
        })
    return encoded


def _decode_feature_density_tracks(value: object) -> tuple[FeatureDensityTrack, ...]:
    path = "renderRequest.diagramOptions.featureDensityTracks"
    decoded: list[FeatureDensityTrack] = []
    for index, raw in enumerate(_array(value, path=path)):
        item_path = f"{path}[{index}]"
        track = _object(raw, path=item_path, required=frozenset(_class_field_defs(FeatureDensityTrack)))
        query_path = f"{item_path}.query"
        query = _object(track["query"], path=query_path, required=frozenset(_class_field_defs(FeatureQuery)))
        try:
            decoded.append(FeatureDensityTrack(
                id=_string(track["id"], f"{item_path}.id"),
                query=FeatureQuery(
                    feature_type=_string(query["featureType"], f"{query_path}.featureType"),
                    qualifier=_optional_string(query["qualifier"], f"{query_path}.qualifier"),
                    value=_optional_string(query["value"], f"{query_path}.value"),
                    min_length=_optional_integer(query["minLength"], f"{query_path}.minLength"),
                    max_length=_optional_integer(query["maxLength"], f"{query_path}.maxLength"),
                ),
                # FeatureDensityTrack.__post_init__ refuses a metric or style outside its names.
                metric=cast("FeatureDensityMetric", _string(track["metric"], f"{item_path}.metric")),
                style=cast("FeatureDensityStyle", _string(track["style"], f"{item_path}.style")),
                window=_optional_integer(track["window"], f"{item_path}.window"),
                step=_optional_integer(track["step"], f"{item_path}.step"),
                color=_optional_string(track["color"], f"{item_path}.color"),
                caption=_optional_string(track["caption"], f"{item_path}.caption"),
                # FeatureDensityTrack.__post_init__ refuses an empty value outside its names.
                empty=cast("FeatureDensityEmpty", _string(track["empty"], f"{item_path}.empty")),
            ))
        except (ParseError, ValidationError) as error:
            raise CanonicalRequestDecodingError(f"{item_path}: {error}", diagnostic=_REQUEST_FIELDS_INVALID) from error
    return tuple(decoded)


def _without_unwritten_feature_tolerance(name: str, value: object, error_type):
    if name not in {"config", "config_overrides"} or not isinstance(value, MappingABC):
        return value
    owner = value.get("canvas", {}) if name == "config" else value
    key = "feature_overlap_tolerance_bp" if name == "config" else "canvas.feature_overlap_tolerance_bp"
    if not isinstance(owner, MappingABC) or key not in owner:
        return value
    result = deepcopy(dict(value))
    owner = result["canvas"] if name == "config" else result
    tolerance = owner[key]
    if isinstance(tolerance, bool) or not isinstance(tolerance, int) or tolerance != 0:
        raise error_type(
            "Feature overlap tolerance cannot be represented by canonical schema 6; "
            "persistence requires the shared display/placement writer integration."
        )
    owner.pop(key)  # Zero is exactly the existing missing-value behavior.
    return result


# Config fields a request writes only when they are set (figure-size D-29): without them, a full config is the one
# written before they existed, and a reader takes their defaults.
_CONFIG_FIELDS_WRITTEN_WHEN_SET: tuple[tuple[str, ...], ...] = (
    ("canvas", "padding"),
    ("objects", "legends", "row_names"),
    ("objects", "legends", "hidden_rows"),
    ("objects", "legends", "row_order"),
    ("objects", "gc_content", "style"),
    ("objects", "gc_content", "negative_color"),
    ("objects", "gc_content", "baseline"),
    ("objects", "gc_skew", "style"),
    ("objects", "gc_skew", "baseline"),
)


def _drop_unset_config_fields(config: GbdrawConfig, written: dict[str, object]) -> None:
    """Remove from ``written`` (``asdict(config)``) each of ``_CONFIG_FIELDS_WRITTEN_WHEN_SET`` at its default."""

    for *sections, name in _CONFIG_FIELDS_WRITTEN_WHEN_SET:
        owner: object = config
        section_written = written
        for section in sections:
            owner = getattr(owner, section)
            nested = section_written[section]
            if not isinstance(nested, dict):
                raise TypeError(f"config section {'.'.join(sections)} is not written as a mapping")
            section_written = nested
        if not is_dataclass(owner) or isinstance(owner, type):
            raise TypeError(f"config section {'.'.join(sections)} is not a dataclass")
        default = next(item.default for item in fields(owner) if item.name == name)
        if getattr(owner, name) == default:
            section_written.pop(name)


def _encode_option_value(
    name: str,
    value: object,
    *,
    resources: RequestResources,
) -> Any:
    if name == "config":
        if isinstance(value, GbdrawConfig):
            config = value
            value = asdict(config)
            _drop_unset_config_fields(config, value)
            value["labels"]["filtering"] = deepcopy(
                config.labels.filtering.as_dict()
            )
        return _json_value(value, path="diagramOptions.config")
    if name == "config_overrides" and isinstance(value, MappingABC):
        retired = _retired_config_override(value)
        if retired is not None:
            raise CanonicalRequestEncodingError(
                "diagramOptions.configOverrides contains retired value "
                f"{retired!r}; use canonical config overrides."
            )
    if name == "colors":
        return _encode_colors(value, resources=resources)
    if name == "tracks":
        return _encode_tracks(value)
    if name == "annotations":
        return _encode_annotations(value, resources=resources)
    if name == "output":
        return _encode_assembly_output(value)
    if name == "depth_tracks":
        return _encode_depth_tracks(value, resources=resources)
    if name == "feature_density_tracks" and value is not None:
        return _encode_feature_density_tracks(value)
    if name in _TABLE_FIELDS:
        return _table_ref(name, value, resources=resources)
    if name in _FILE_FIELDS:
        return _file_ref(name, value, resources=resources)
    if name in _TABLE_SEQUENCE_FIELDS:
        return [
            _table_ref(f"{name}-{index}", item, resources=resources)
            for index, item in enumerate(_sequence(value, name=name), start=1)
        ]
    if name in _FILE_SEQUENCE_FIELDS:
        return [
            _file_ref(f"{name}-{index}", item, resources=resources)
            for index, item in enumerate(_sequence(value, name=name), start=1)
        ]
    if name in _FILE_LIST_SEQUENCE_FIELDS:
        return [
            [
                _file_ref(f"{_option_wire_name(name)}-{index}-{file_index}", item, resources=resources)
                for file_index, item in enumerate(_sequence(files, name=name), start=1)
            ]
            for index, files in enumerate(_sequence(value, name=name), start=1)
        ]
    if name in _TABLE_MATRIX_FIELDS:
        return _encode_resource_matrix(name, value, table=True, resources=resources)
    if name in _FILE_MATRIX_FIELDS:
        return _encode_resource_matrix(name, value, table=False, resources=resources)
    return _json_value(value, path=f"diagramOptions.{_camel(name)}")


def _decode_option_value(
    name: str,
    value: object,
    *,
    mode: Literal["circular", "linear"],
    schema: int,
    resource_paths: Mapping[str, str | Path],
    resource_names: Mapping[str, str],
) -> Any:
    if schema < DISPLAY_PLACEMENT_SCHEMA:
        value = _without_unwritten_feature_tolerance(name, value, CanonicalRequestDecodingError)
    if name == "config":
        return migrate_legacy_full_config(
            _object(value, path="renderRequest.diagramOptions.config"),
            mode=mode,
            path="renderRequest.diagramOptions.config",
        )
    if name == "colors":
        return _decode_colors(value, resource_paths=resource_paths)
    if name == "tracks":
        return _decode_tracks(value, mode=mode, schema=schema)
    if name == "annotations":
        return _decode_annotations(value, schema=schema, resource_paths=resource_paths)
    if name == "output":
        return _decode_assembly_output(value, mode=mode, schema=schema)
    if name == "depth_tracks":
        return _decode_depth_tracks(value, resource_paths=resource_paths, resource_names=resource_names)
    if name == "feature_density_tracks" and value is not None:
        return _decode_feature_density_tracks(value)
    if name in _TABLE_FIELDS:
        return _decode_table_ref(
            value,
            name=name,
            resource_paths=resource_paths,
            text_cells=name in _TEXT_TABLE_FIELDS,
        )
    if name in _FILE_FIELDS:
        return str(_decode_file_ref(value, name=name, resource_paths=resource_paths))
    if name in _TABLE_SEQUENCE_FIELDS:
        raw = _array(value, path=f"renderRequest.diagramOptions.{_camel(name)}")
        return tuple(
            _decode_table_ref(item, name=f"{name}-{index}", resource_paths=resource_paths)
            for index, item in enumerate(raw, start=1)
        )
    if name in _FILE_SEQUENCE_FIELDS:
        raw = _array(value, path=f"renderRequest.diagramOptions.{_camel(name)}")
        return tuple(
            str(
                _decode_file_ref(
                    item, name=f"{name}-{index}", resource_paths=resource_paths
                )
            )
            for index, item in enumerate(raw, start=1)
        )
    if name in _FILE_LIST_SEQUENCE_FIELDS:
        path = f"renderRequest.diagramOptions.{_option_wire_key(name)}"
        raw = _array(value, path=path)

        def ring_files(index: int, item: object) -> list[object]:
            if schema >= RING_GENOME_FILES_SCHEMA:
                return _array(item, path=f"{path}[{index - 1}]")
            return released_ring_genome_files(item)

        return tuple(
            tuple(
                str(
                    _decode_file_ref(
                        file,
                        name=f"{_option_wire_name(name)}-{index}-{file_index}",
                        resource_paths=resource_paths,
                    )
                )
                for file_index, file in enumerate(ring_files(index, item), start=1)
            )
            for index, item in enumerate(raw, start=1)
        )
    if name in _TABLE_MATRIX_FIELDS:
        return _decode_resource_matrix(
            value, name=name, table=True, resource_paths=resource_paths
        )
    if name in _FILE_MATRIX_FIELDS:
        return _decode_resource_matrix(
            value, name=name, table=False, resource_paths=resource_paths
        )
    if name in _NAME_OPTIONS:
        return _string(value, f"renderRequest.diagramOptions.{_option_wire_key(name)}")
    return value


def migrate_legacy_full_config(
    value: Mapping[str, Any],
    *,
    mode: Literal["circular", "linear"],
    path: str,
) -> dict[str, Any]:
    """Move persisted config aliases onto the current typed schema.

    The decoder reads every stored full ``config`` with it, and so does the Web
    Load check of a stored request (OV-790).
    """

    migrated = deepcopy(dict(value))
    objects = migrated.get("objects")
    if isinstance(objects, dict):
        for section_name in LEGACY_SCALAR_AXIS_LABEL_SECTIONS:
            section = objects.get(section_name)
            if isinstance(section, dict):
                section.setdefault("axis_labels", LEGACY_SCALAR_AXIS_LABELS)
    canvas = migrated.get("canvas")
    if not isinstance(canvas, dict):
        return migrated

    circular_canvas = canvas.get("circular")
    linear_canvas = canvas.get("linear")
    if not isinstance(circular_canvas, dict) or not isinstance(linear_canvas, dict):
        return migrated

    legacy_track_layout = linear_canvas.get("track_layout")
    if isinstance(legacy_track_layout, str):
        normalized_track_layout = legacy_track_layout.strip().lower()
        linear_canvas["track_layout"] = {
            "spreadout": "above",
            "tuckin": "below",
        }.get(normalized_track_layout, legacy_track_layout)

    labels = migrated.get("labels")
    if isinstance(labels, dict):
        linear_labels = labels.get("linear")
        if isinstance(linear_labels, dict):
            legacy_placement = linear_labels.get("placement")
            if (
                isinstance(legacy_placement, str)
                and legacy_placement.strip().lower() == "on_feature"
            ):
                linear_labels["placement"] = "above_feature"

    shared_show = canvas.pop("show_labels", None)
    circular_show = circular_canvas.pop("show_labels", None)
    linear_show = linear_canvas.pop("show_labels", None)
    allow_inner = circular_canvas.pop("allow_inner_labels", None)
    if all(
        item is None
        for item in (shared_show, circular_show, linear_show, allow_inner)
    ):
        return migrated

    circular_scope: str | None = None
    linear_scope: str | None = None
    if shared_show is not None:
        circular_scope, linear_scope = _legacy_mode_label_scopes(
            shared_show,
            mode=mode,
            path=f"{path}.canvas.show_labels",
        )
    if circular_show is not None:
        nested_circular_scope, _unused_linear_scope = _legacy_mode_label_scopes(
            circular_show,
            mode="circular",
            path=f"{path}.canvas.circular.show_labels",
        )
        if (
            circular_scope is not None
            and circular_scope != nested_circular_scope
        ):
            raise CanonicalRequestDecodingError(
                f"{path}.canvas contains conflicting Circular label values."
            )
        circular_scope = nested_circular_scope
    if linear_show is not None:
        _unused_circular_scope, nested_linear_scope = _legacy_mode_label_scopes(
            linear_show,
            mode="linear",
            path=f"{path}.canvas.linear.show_labels",
        )
        if linear_scope is not None and linear_scope != nested_linear_scope:
            raise CanonicalRequestDecodingError(
                f"{path}.canvas contains conflicting Linear label values."
            )
        linear_scope = nested_linear_scope
    if allow_inner is not None:
        if not isinstance(allow_inner, bool):
            raise CanonicalRequestDecodingError(
                f"{path}.canvas.circular.allow_inner_labels must be a boolean."
            )
        if allow_inner and circular_scope in {None, "outer"}:
            circular_scope = "both"

    if not isinstance(labels, dict):
        raise CanonicalRequestDecodingError(f"{path}.labels must be an object.")
    for section_name, scope in (
        ("circular", circular_scope),
        ("linear", linear_scope),
    ):
        if scope is None:
            continue
        section = labels.get(section_name)
        if section is None:
            section = {}
            labels[section_name] = section
        elif not isinstance(section, dict):
            raise CanonicalRequestDecodingError(
                f"{path}.labels.{section_name} must be an object."
            )
        existing = section.get("scope")
        if existing is not None and existing != scope:
            raise CanonicalRequestDecodingError(
                f"{path} contains conflicting legacy and current "
                f"{section_name} label scopes."
            )
        section.setdefault("scope", scope)
    return migrated


def _encode_colors(value: object, *, resources: RequestResources) -> dict[str, Any]:
    if not isinstance(value, ColorOptions):
        raise CanonicalRequestEncodingError("diagramOptions.colors must be ColorOptions.")
    return {
        "colorTable": (
            _table_ref("colors-color-table", value.color_table, resources=resources)
            if value.color_table is not None
            else None
        ),
        "colorTableFile": (
            _file_ref(
                "colors-color-table-file",
                color_table_path(value.color_table_file),
                resources=resources,
            )
            if value.color_table_file is not None
            else None
        ),
        "defaultColors": (
            _table_ref("colors-default-colors", value.default_colors, resources=resources)
            if value.default_colors is not None
            else None
        ),
        "defaultColorsPalette": value.default_colors_palette,
        "defaultColorsFile": (
            _file_ref(
                "colors-default-colors-file", value.default_colors_file, resources=resources
            )
            if value.default_colors_file is not None
            else None
        ),
    }


def _decode_colors(
    value: object,
    *,
    resource_paths: Mapping[str, str | Path],
) -> ColorOptions:
    path = "renderRequest.diagramOptions.colors"
    payload = _object(
        value,
        path=path,
        required={
            "colorTable",
            "colorTableFile",
            "defaultColors",
            "defaultColorsPalette",
            "defaultColorsFile",
        },
    )
    result = ColorOptions(
        color_table=(
            _decode_table_ref(
                payload["colorTable"],
                name="colors-color-table",
                resource_paths=resource_paths,
                text_cells=True,
            )
            if payload["colorTable"] is not None
            else None
        ),
        color_table_file=(
            str(
                _decode_file_ref(
                    payload["colorTableFile"],
                    name="colors-color-table-file",
                    resource_paths=resource_paths,
                )
            )
            if payload["colorTableFile"] is not None
            else None
        ),
        default_colors=(
            _decode_table_ref(
                payload["defaultColors"],
                name="colors-default-colors",
                resource_paths=resource_paths,
                text_cells=True,
            )
            if payload["defaultColors"] is not None
            else None
        ),
        default_colors_palette=payload["defaultColorsPalette"],
        default_colors_file=(
            str(
                _decode_file_ref(
                    payload["defaultColorsFile"],
                    name="colors-default-colors-file",
                    resource_paths=resource_paths,
                )
            )
            if payload["defaultColorsFile"] is not None
            else None
        ),
    )
    _validate_dataclass_contract(result, path="diagramOptions.colors", error="decode")
    return result


def _tracks_with_drawn_sides(options: CircularDiagramOptions | LinearDiagramOptions, tracks: object) -> object:
    """A Circular stack states the placement each row is drawn with, as the Web states every row's side.

    Rows given as text are read as rows first (``parse_circular_track_slots``). With an Axis index each row takes
    the side of its place; without one, the track type places the rows when the drawing is made
    (``circular_track_slots_with_drawn_sides``). Then each row states its placement as the Web writes it
    (``circular_track_slots_as_written``).
    """

    if not isinstance(tracks, CircularRequestTrackOptions) or not tracks.circular_track_slots:
        return tracks
    given = tracks.circular_track_slots
    parsed = parse_circular_track_slots(given)
    rows = [slot if isinstance(slot, CircularTrackSlot) else parsed[index] for index, slot in enumerate(given)]
    axis_index = tracks.circular_track_axis_index
    if axis_index is None:
        preset = apply_config_overrides(options.config, options.config_overrides).canvas.circular.track_type
        rows = circular_track_slots_with_drawn_sides(rows, preset)
    return replace(tracks, circular_track_slots=tuple(circular_track_slots_as_written(rows, axis_index)))


def _encode_tracks(value: object) -> dict[str, Any]:
    if isinstance(value, CircularRequestTrackOptions):
        circular_slots = value.circular_track_slots
        circular_axis_index = value.circular_track_axis_index
        linear_slots = None
        linear_axis_index = None
        center_reserved_radius = value.center_reserved_radius
    elif isinstance(value, LinearRequestTrackOptions):
        circular_slots = None
        circular_axis_index = None
        linear_slots = value.linear_track_slots
        linear_axis_index = value.linear_track_axis_index
        center_reserved_radius = None
    else:
        raise CanonicalRequestEncodingError(
            "diagramOptions.tracks must use mode-specific track options."
        )
    return {
        "circularTrackSlots": _encode_track_slots(circular_slots),
        "circularTrackAxisIndex": circular_axis_index,
        "linearTrackSlots": _encode_track_slots(linear_slots),
        "linearTrackAxisIndex": linear_axis_index,
        "centerReservedRadius": center_reserved_radius,
    }


def _decode_tracks(
    value: object,
    *,
    mode: Literal["circular", "linear"],
    schema: int,
) -> CircularRequestTrackOptions | LinearRequestTrackOptions:
    path = "renderRequest.diagramOptions.tracks"
    payload = _object(
        value,
        path=path,
        required={
            "circularTrackSlots",
            "circularTrackAxisIndex",
            "linearTrackSlots",
            "linearTrackAxisIndex",
            "centerReservedRadius",
        },
    )
    circular_slots = _decode_track_slots(
        payload["circularTrackSlots"],
        mode="circular",
        schema=schema,
        path=f"{path}.circularTrackSlots",
    )
    linear_slots = _decode_track_slots(
        payload["linearTrackSlots"],
        mode="linear",
        schema=schema,
        path=f"{path}.linearTrackSlots",
    )
    if mode == "circular":
        if linear_slots is not None or payload["linearTrackAxisIndex"] is not None:
            raise CanonicalRequestDecodingError(
                "A Circular request cannot contain Linear track values."
            )
        result: CircularRequestTrackOptions | LinearRequestTrackOptions = (
            CircularRequestTrackOptions(
                circular_track_slots=circular_slots,
                circular_track_axis_index=payload["circularTrackAxisIndex"],
                center_reserved_radius=payload["centerReservedRadius"],
            )
        )
    else:
        if (
            circular_slots is not None
            or payload["circularTrackAxisIndex"] is not None
            or payload["centerReservedRadius"] is not None
        ):
            raise CanonicalRequestDecodingError(
                "A Linear request cannot contain Circular track values."
            )
        result = LinearRequestTrackOptions(
            linear_track_slots=linear_slots,
            linear_track_axis_index=payload["linearTrackAxisIndex"],
        )
    _validate_dataclass_contract(result, path="diagramOptions.tracks", error="decode")
    return result


class EncodedHatchStyle(TypedDict):
    angle: float
    spacing: float
    color: str
    width: float
    cross: bool


class _EncodedAnnotationStyleRequired(TypedDict):
    stroke: str
    strokeWidth: float
    strokeDasharray: list[float]
    lineCap: str
    fill: str | None
    fillOpacity: float
    hatch: EncodedHatchStyle | None
    labelColor: str
    labelFontSize: float | None
    labelOrientation: str
    labelPosition: str
    labelOffset: float


class EncodedAnnotationStyle(_EncodedAnnotationStyleRequired, total=False):
    """A region annotation style as the request writes it; the gradient only when the style has one."""

    gradient: EncodedAnnotationGradient


def _encode_annotation_style(style: RegionAnnotationStyle) -> EncodedAnnotationStyle:
    encoded: EncodedAnnotationStyle = {
        "stroke": style.stroke,
        "strokeWidth": style.stroke_width,
        "strokeDasharray": list(style.stroke_dasharray),
        "lineCap": style.line_cap,
        "fill": style.fill,
        "fillOpacity": style.fill_opacity,
        "hatch": (
            {
                "angle": style.hatch.angle,
                "spacing": style.hatch.spacing,
                "color": style.hatch.color,
                "width": style.hatch.width,
                "cross": style.hatch.cross,
            }
            if style.hatch is not None
            else None
        ),
        "labelColor": style.label_color,
        "labelFontSize": style.label_font_size,
        "labelOrientation": style.label_orientation,
        "labelPosition": style.label_position,
        "labelOffset": style.label_offset,
    }
    # Written only when set, so a style without one encodes as before.
    if style.gradient is not None:
        encoded["gradient"] = _encode_annotation_gradient(style.gradient)
    return encoded


def describe_draft_annotation_style() -> EncodedAnnotationStyle:
    """The style the Web gives a new annotation set: ``RegionAnnotationStyle()`` as the request writes it, with
    ``DEFAULT_HIGHLIGHT_FILL`` for its fill.

    Python's style has no fill, and a band without one draws none; the Web starts a set on the fill a highlight
    draws without one, so a band or highlight made in the editor shows a fill and the Fill control starts on a
    colour. A whole number is written as JavaScript writes it (``4``, not ``4.0``), so the Web draft and a Session
    Python writes keep their bytes.
    """

    def whole(value: float) -> float:
        return int(value) if float(value).is_integer() else value

    encoded = _encode_annotation_style(RegionAnnotationStyle(fill=DEFAULT_HIGHLIGHT_FILL))
    encoded["strokeWidth"] = whole(encoded["strokeWidth"])
    encoded["fillOpacity"] = whole(encoded["fillOpacity"])
    encoded["labelOffset"] = whole(encoded["labelOffset"])
    return encoded


class _EncodedAnnotationGradientRequired(TypedDict):
    startColor: str
    endColor: str
    direction: str


class EncodedAnnotationGradient(_EncodedAnnotationGradientRequired, total=False):
    """An annotation style's gradient as the request writes it; the query positions only for a part of the query."""

    queryStart: float
    queryEnd: float


def _encode_annotation_gradient(gradient: AnnotationGradient) -> EncodedAnnotationGradient:
    encoded: EncodedAnnotationGradient = {
        "startColor": gradient.start_color, "endColor": gradient.end_color, "direction": gradient.direction,
    }
    # The query positions are written only for a region over a part of its query.
    if (gradient.query_start, gradient.query_end) != (0.0, 1.0):
        encoded["queryStart"], encoded["queryEnd"] = gradient.query_start, gradient.query_end
    return encoded


def _decode_annotation_style(value: object, *, path: str) -> RegionAnnotationStyle:
    payload = _object(value, path=path)
    _require_exact_fields(
        payload,
        path=path,
        required={
            "stroke", "strokeWidth", "strokeDasharray", "lineCap", "fill",
            "fillOpacity", "hatch", "labelColor", "labelFontSize",
            "labelOrientation", "labelPosition", "labelOffset",
        },
        optional={"gradient"},
    )
    gradient = None
    if payload.get("gradient") is not None:
        raw_gradient = _object(payload["gradient"], path=f"{path}.gradient")
        _require_exact_fields(
            raw_gradient, path=f"{path}.gradient", required={"startColor", "endColor", "direction"},
            optional={"queryStart", "queryEnd"},
        )
        gradient = AnnotationGradient(
            start_color=_string(raw_gradient["startColor"], f"{path}.gradient.startColor"),
            end_color=_string(raw_gradient["endColor"], f"{path}.gradient.endColor"),
            direction=raw_gradient["direction"],
            query_start=raw_gradient.get("queryStart", 0.0),
            query_end=raw_gradient.get("queryEnd", 1.0),
        )
    hatch_payload = payload["hatch"]
    hatch = None
    if hatch_payload is not None:
        raw_hatch = _object(
            hatch_payload,
            path=f"{path}.hatch",
            required={"angle", "spacing", "color", "width", "cross"},
        )
        hatch = HatchStyle(**{**raw_hatch, "cross": _boolean(raw_hatch["cross"], f"{path}.hatch.cross")})
    dasharray = _array(payload["strokeDasharray"], path=f"{path}.strokeDasharray")
    return RegionAnnotationStyle(
        stroke=payload["stroke"],
        stroke_width=payload["strokeWidth"],
        stroke_dasharray=tuple(dasharray),
        line_cap=payload["lineCap"],
        fill=_optional_string(payload["fill"], f"{path}.fill"),
        fill_opacity=payload["fillOpacity"],
        hatch=hatch,
        label_color=payload["labelColor"],
        label_font_size=payload["labelFontSize"],
        label_orientation=payload["labelOrientation"],
        label_position=payload["labelPosition"],
        label_offset=payload["labelOffset"],
        gradient=gradient,
    )


def encode_annotation_set(annotation_set: AnnotationSet) -> dict[str, Any]:
    """One annotation set as the canonical request writes it (``diagramOptions.annotations.sets[]``)."""

    items = []
    for annotation in annotation_set.annotations:
        target = annotation.target
        target_payload: dict[str, Any]
        if isinstance(target, CoordinateSpan):
            target_payload = {
                "kind": "coordinateSpan",
                "record": _encode_selector(target.record),
                "start": target.start,
                "end": target.end,
                "coordinateSpace": target.coordinate_space,
                # CoordinateSpan reads wraps_origin by truth (OV-632).
                "wrapsOrigin": bool(target.wraps_origin),
                "outOfBounds": target.out_of_bounds,
            }
        elif isinstance(target, FeatureSpan):
            target_payload = {
                "kind": "featureSpan",
                "record": _encode_selector(target.record),
                "selectors": [
                    {"key": selector.key, "value": selector.value}
                    for selector in target.selectors
                ],
                "envelope": target.envelope,
                "circularPath": target.circular_path,
            }
        elif isinstance(target, FeatureIdentitySpan):
            target_payload = {
                "kind": "featureIdentity",
                "recordKey": target.record_key,
                "biologicalFeatureId": target.biological_feature_id,
                "envelope": target.envelope,
                "circularPath": target.circular_path,
            }
        else:  # pragma: no cover - RegionAnnotation validates the union.
            raise CanonicalRequestEncodingError("Unsupported annotation target.")
        items.append(
            {
                "id": annotation.id,
                "target": target_payload,
                "label": annotation.label,
                "mark": annotation.mark,
                "lane": annotation.lane,
                "style": _encode_annotation_style(annotation.style) if annotation.style else None,
                "legendLabel": annotation.legend_label,
                "metadata": dict(annotation.metadata),
                # Written only when set, so a row without one encodes as before.
                **({"strand": annotation.strand} if annotation.strand is not None else {}),
            }
        )
    return {
        "id": annotation_set.id,
        "annotations": items,
        "defaultStyle": _encode_annotation_style(annotation_set.default_style),
        "legendLabel": annotation_set.legend_label,
        # Written only when set, so a set without it encodes as before.
        **({"keepHighlightOverlay": True} if annotation_set.keep_highlight_overlay else {}),
    }


def _encode_annotations(value: object, *, resources: RequestResources) -> dict[str, Any]:
    if not isinstance(value, AnnotationOptions):
        raise CanonicalRequestEncodingError("diagramOptions.annotations must be AnnotationOptions.")
    sets = [encode_annotation_set(annotation_set) for annotation_set in value.sets]
    return {
        "sets": sets,
        "table": (
            _table_ref("annotations-table", value.table, resources=resources)
            if value.table is not None else None
        ),
        "tableFile": (
            _file_ref("annotations-table-file", value.table_file, resources=resources)
            if value.table_file is not None else None
        ),
    }


def _decode_annotations(
    value: object,
    *,
    schema: int,
    resource_paths: Mapping[str, str | Path],
) -> AnnotationOptions:
    path = "renderRequest.diagramOptions.annotations"
    payload = _object(value, path=path, required={"sets", "table", "tableFile"})
    raw_sets = _array(payload["sets"], path=f"{path}.sets")
    sets: list[AnnotationSet] = []
    for set_index, raw_set in enumerate(raw_sets):
        set_path = f"{path}.sets[{set_index}]"
        set_payload = _object(raw_set, path=set_path)
        _require_exact_fields(
            set_payload, path=set_path, required={"id", "annotations", "defaultStyle", "legendLabel"},
            optional={"keepHighlightOverlay"},
        )
        raw_items = _array(set_payload["annotations"], path=f"{set_path}.annotations")
        annotations: list[RegionAnnotation] = []
        for item_index, raw_item in enumerate(raw_items):
            item_path = f"{set_path}.annotations[{item_index}]"
            item = _object(raw_item, path=item_path)
            _require_exact_fields(
                item, path=item_path, required={"id", "target", "label", "mark", "lane", "style", "legendLabel", "metadata"},
                optional={"strand"},
            )
            target_payload = _object(item["target"], path=f"{item_path}.target", required={"kind"}, exact=False)
            kind = target_payload["kind"]
            target: RegionTarget
            if kind == "coordinateSpan":
                _require_exact_fields(
                    target_payload,
                    path=f"{item_path}.target",
                    required={"kind", "record", "start", "end", "coordinateSpace", "wrapsOrigin", "outOfBounds"},
                )
                target = CoordinateSpan(
                    record=_decode_selector(target_payload["record"], path=f"{item_path}.target.record"),
                    start=target_payload["start"],
                    end=target_payload["end"],
                    coordinate_space=target_payload["coordinateSpace"],
                    wraps_origin=_boolean(target_payload["wrapsOrigin"], f"{item_path}.target.wrapsOrigin"),
                    out_of_bounds=target_payload["outOfBounds"],
                )
            elif kind == "featureSpan":
                _require_exact_fields(
                    target_payload,
                    path=f"{item_path}.target",
                    required={"kind", "record", "selectors", "envelope", "circularPath"},
                )
                raw_selectors = _array(target_payload["selectors"], path=f"{item_path}.target.selectors")
                selectors = tuple(
                    _decode_feature_selector(raw, path=f"{item_path}.target.selectors[{index}]")
                    for index, raw in enumerate(raw_selectors)
                )
                target = FeatureSpan(
                    record=_decode_selector(target_payload["record"], path=f"{item_path}.target.record"),
                    selectors=selectors,
                    envelope=target_payload["envelope"],
                    circular_path=target_payload["circularPath"],
                )
            elif kind == "featureIdentity" and schema >= FEATURE_OVERRIDE_SCHEMA:
                _require_exact_fields(
                    target_payload,
                    path=f"{item_path}.target",
                    required={"kind", "recordKey", "biologicalFeatureId", "envelope", "circularPath"},
                )
                target = FeatureIdentitySpan(
                    record_key=target_payload["recordKey"],
                    biological_feature_id=target_payload["biologicalFeatureId"],
                    envelope=target_payload["envelope"],
                    circular_path=target_payload["circularPath"],
                )
            else:
                raise CanonicalRequestDecodingError(f"Unsupported annotation target kind at {item_path}: {kind!r}.")
            metadata = _object(item["metadata"], path=f"{item_path}.metadata")
            # A Web writer wrote a fraction at lane (OV-630): the model reads its integer part.
            annotations.append(
                RegionAnnotation(
                    id=_string(item["id"], f"{item_path}.id"), target=target,
                    label=_string(item["label"], f"{item_path}.label"), mark=item["mark"],
                    lane=item["lane"],
                    style=(_decode_annotation_style(item["style"], path=f"{item_path}.style") if item["style"] is not None else None),
                    legend_label=_optional_string(item["legendLabel"], f"{item_path}.legendLabel"), metadata=metadata,
                    strand=item.get("strand"),
                )
            )
        sets.append(
            AnnotationSet(
                id=_string(set_payload["id"], f"{set_path}.id"),
                annotations=tuple(annotations),
                default_style=_decode_annotation_style(set_payload["defaultStyle"], path=f"{set_path}.defaultStyle"),
                legend_label=_optional_string(set_payload["legendLabel"], f"{set_path}.legendLabel"),
                keep_highlight_overlay=_boolean(
                    set_payload.get("keepHighlightOverlay", False), f"{set_path}.keepHighlightOverlay"
                ),
            )
        )
    table = (
        _decode_table_ref(
            payload["table"],
            name="annotations-table",
            resource_paths=resource_paths,
            text_cells=True,
        )
        if payload["table"] is not None else None
    )
    table_file = (
        str(_decode_file_ref(payload["tableFile"], name="annotations-table-file", resource_paths=resource_paths))
        if payload["tableFile"] is not None else None
    )
    return AnnotationOptions(sets=tuple(sets), table=table, table_file=table_file)


def _decode_feature_selector(value: object, *, path: str) -> FeatureSelector:
    selector = _object(value, path=path, required={"key", "value"})
    return FeatureSelector(
        key=_optional_string(selector["key"], f"{path}.key"),
        value=_string(selector["value"], f"{path}.value"),
    )


def _encode_track_slots(value: object) -> list[Any] | None:
    if value is None:
        return None
    result: list[Any] = []
    for slot in _sequence(value, name="track slots"):
        if isinstance(slot, str):
            result.append(slot)
        elif isinstance(slot, CircularTrackSlot):
            result.append(_encode_track_slot(slot, kind="circularTrackSlot"))
        elif isinstance(slot, LinearTrackSlot):
            result.append(_encode_track_slot(slot, kind="linearTrackSlot"))
        else:
            raise CanonicalRequestEncodingError(
                f"Unsupported track slot value: {type(slot).__name__}."
            )
    return result


def _encode_track_slot(
    slot: CircularTrackSlot | LinearTrackSlot,
    *,
    kind: str,
) -> dict[str, Any]:
    result: dict[str, Any] = {"kind": kind}
    legacy_spacing = (
        slot.legacy_spacing
        if isinstance(slot, _InternalCircularTrackSlot)
        else None
    )
    slot_fields = (
        fields(CircularTrackSlot)
        if isinstance(slot, CircularTrackSlot)
        else fields(LinearTrackSlot)
    )
    # The names the track planner reads a renderer and a side as (OV-653).
    renderer_name = (
        _circular_renderer_name if isinstance(slot, CircularTrackSlot) else _linear_renderer_name
    )
    names = {
        "renderer": renderer_name(str(slot.renderer)),
        "side": None if slot.side is None else str(slot.side).strip().lower(),
    }
    for item in slot_fields:
        raw = names[item.name] if item.name in names else getattr(slot, item.name)
        if isinstance(raw, ScalarSpec):
            raw = {"value": raw.value, "unit": raw.unit}
        elif item.name == "params" and isinstance(raw, MappingABC):
            raw = dict(raw)
            private_keys = [
                str(key)
                for key in raw
                if str(key).strip().startswith("_")
            ]
            if private_keys:
                raise CanonicalRequestEncodingError(
                    "trackSlot.params cannot contain private key(s): "
                    + ", ".join(sorted(private_keys))
                    + "."
                )
            # A spec string keeps `marks=a|b` as text; the Session holds the
            # mark list the Web reads (OV-1298). Read before the style
            # override below becomes its camelCase Session form.
            if isinstance(raw.get("marks"), str):
                raw["marks"] = list(annotation_track_params_from_mapping(raw).marks or ())
            if isinstance(raw.get("style_override"), RegionAnnotationStyle):
                raw["style_override"] = _encode_annotation_style(raw["style_override"])
        result[_camel(item.name)] = _json_value(raw, path=f"trackSlot.{_camel(item.name)}")
    if legacy_spacing is not None:
        assert isinstance(slot, CircularTrackSlot)
        if legacy_spacing.unit != "px":
            raise CanonicalRequestEncodingError(
                "A legacy factor-based Circular spacing value can be replayed "
                "but cannot be written to the current canonical schema. Set explicit "
                "inner_gap_px and outer_gap_px values before saving."
            )
        result["innerGapPx"] = (
            slot.inner_gap_px
            if slot.inner_gap_px is not None
            else legacy_spacing.value
        )
        result["outerGapPx"] = (
            slot.outer_gap_px
            if slot.outer_gap_px is not None
            else legacy_spacing.value
        )
    return result


@overload
def _decode_track_slots(
    value: object,
    *,
    mode: Literal["circular"],
    schema: int,
    path: str,
) -> tuple[str | CircularTrackSlot, ...] | None: ...


@overload
def _decode_track_slots(
    value: object,
    *,
    mode: Literal["linear"],
    schema: int,
    path: str,
) -> tuple[str | LinearTrackSlot, ...] | None: ...


def _decode_track_slots(
    value: object,
    *,
    mode: Literal["circular", "linear"],
    schema: int,
    path: str,
) -> tuple[str | CircularTrackSlot | LinearTrackSlot, ...] | None:
    if value is None:
        return None
    raw_slots = _array(value, path=path)
    expected_kind = "circularTrackSlot" if mode == "circular" else "linearTrackSlot"
    cls = CircularTrackSlot if mode == "circular" else LinearTrackSlot
    result: list[str | CircularTrackSlot | LinearTrackSlot] = []
    for index, raw in enumerate(raw_slots):
        if isinstance(raw, str):
            if mode == "circular" and schema in {1, 2}:
                migrated = _migrate_legacy_circular_track_slot_spec(raw)
                try:
                    result.append(
                        parse_circular_track_slot(
                            migrated,
                            _allow_legacy_transport=True,
                        )
                    )
                except (TypeError, ValueError) as exc:
                    raise CanonicalRequestDecodingError(
                        f"Invalid legacy Circular slot at {path}[{index}]: {exc}"
                    ) from exc
            else:
                result.append(raw)
            continue
        slot_path = f"{path}[{index}]"
        slot = _object(raw, path=slot_path, required={"kind"}, exact=False)
        legacy_spacing: ScalarSpec | None = None
        if mode == "circular" and schema in {1, 2} and "spacing" in slot:
            slot = dict(slot)
            raw_legacy_spacing = slot.pop("spacing")
            if raw_legacy_spacing is not None:
                decoded_spacing = _decode_scalar_if_needed(
                    raw_legacy_spacing,
                    path=f"{slot_path}.spacing",
                )
                legacy_spacing = (
                    decoded_spacing
                    if isinstance(decoded_spacing, ScalarSpec)
                    else ScalarSpec.parse(str(decoded_spacing))
                )
        if slot["kind"] != expected_kind:
            raise CanonicalRequestDecodingError(
                f"Unsupported track slot kind at {slot_path}: {slot['kind']!r}."
            )
        field_map = {_camel(item.name): item.name for item in fields(cls)}
        _require_exact_fields(
            slot, path=slot_path, required={"kind", *field_map.keys()}
        )
        scalar_fields = (
            {"radius", "width"}
            if mode == "circular"
            else {"height", "spacing"}
        )
        # Wire values; _validate_dataclass_contract checks the constructed slot.
        kwargs: dict[str, Any] = {
            name: (
                _decode_scalar_if_needed(slot[key], path=f"{slot_path}.{key}")
                if name in scalar_fields
                else slot[key]
            )
            for key, name in field_map.items()
        }
        if mode == "circular" and schema in {1, 2}:
            params = dict(kwargs.get("params") or {})
            private_spacing = params.pop(_LEGACY_SPACING_PARAM, None)
            if private_spacing is not None:
                if legacy_spacing is not None:
                    raise CanonicalRequestDecodingError(
                        f"{slot_path} contains two legacy spacing values."
                    )
                legacy_spacing = (
                    private_spacing
                    if isinstance(private_spacing, ScalarSpec)
                    else ScalarSpec.parse(private_spacing)
                )
            kwargs["params"] = params
        if str(kwargs.get("renderer", "")).strip().lower() == "annotations":
            params = dict(kwargs.get("params") or {})
            if isinstance(params.get("style_override"), MappingABC):
                params["style_override"] = _decode_annotation_style(
                    params["style_override"], path=f"{slot_path}.params.style_override"
                )
            kwargs["params"] = params
        decoded_slot = cls(**kwargs)
        _validate_dataclass_contract(decoded_slot, path=slot_path, error="decode")
        if (
            isinstance(decoded_slot, CircularTrackSlot)
            and legacy_spacing is not None
        ):
            decoded_slot = _internal_circular_track_slot(
                decoded_slot,
                legacy_spacing=legacy_spacing,
            )
        result.append(decoded_slot)
    return tuple(result)


def _decode_scalar_if_needed(value: object, *, path: str) -> object:
    if not isinstance(value, MappingABC) or "unit" not in value:
        return value
    scalar = _object(value, path=path, required={"value", "unit"})
    result = ScalarSpec(value=scalar["value"], unit=scalar["unit"])
    _validate_dataclass_contract(result, path=path, error="decode")
    return result


def _encode_assembly_output(value: object) -> dict[str, Any]:
    if not isinstance(value, (CircularOutputOptions, LinearOutputOptions)):
        raise CanonicalRequestEncodingError(
            "diagramOptions.output must use mode-specific output options."
        )
    return {
        "legend": value.legend,
        "plotTitlePosition": value.plot_title_position,
    }


def _decode_assembly_output(
    value: object,
    *,
    mode: Literal["circular", "linear"],
    schema: int,
) -> CircularOutputOptions | LinearOutputOptions:
    required = {"legend", "plotTitlePosition"}
    if schema in {1, 2}:
        required.add("outputPrefix")
    payload = _object(
        value,
        path="renderRequest.diagramOptions.output",
        required=required,
    )
    output_type = (
        CircularOutputOptions if mode == "circular" else LinearOutputOptions
    )
    result = output_type(
        legend=payload["legend"],
        plot_title_position=payload["plotTitlePosition"],
    )
    _validate_dataclass_contract(result, path="diagramOptions.output", error="decode")
    return result


def _encode_resource_matrix(
    name: str,
    value: object,
    *,
    table: bool,
    resources: RequestResources,
) -> list[list[dict[str, str] | None]]:
    result: list[list[dict[str, str] | None]] = []
    for row_index, row in enumerate(_sequence(value, name=name), start=1):
        encoded_row: list[dict[str, str] | None] = []
        for column_index, item in enumerate(_sequence(row, name=name), start=1):
            if item is None:
                encoded_row.append(None)
                continue
            resource_name = f"{name}-{row_index}-{column_index}"
            encoded_row.append(
                _table_ref(resource_name, item, resources=resources)
                if table
                else _file_ref(resource_name, item, resources=resources)
            )
        result.append(encoded_row)
    return result


def _decode_resource_matrix(
    value: object,
    *,
    name: str,
    table: bool,
    resource_paths: Mapping[str, str | Path],
) -> tuple[tuple[DataFrame | str | None, ...], ...]:
    rows = _array(value, path=f"renderRequest.diagramOptions.{_camel(name)}")
    result: list[tuple[DataFrame | str | None, ...]] = []
    for row_index, raw_row in enumerate(rows, start=1):
        row = _array(
            raw_row,
            path=f"renderRequest.diagramOptions.{_camel(name)}[{row_index - 1}]",
        )
        decoded_row: list[DataFrame | str | None] = []
        for column_index, item in enumerate(row, start=1):
            if item is None:
                decoded_row.append(None)
                continue
            resource_name = f"{name}-{row_index}-{column_index}"
            if table:
                decoded_row.append(
                    _decode_table_ref(
                        item, name=resource_name, resource_paths=resource_paths
                    )
                )
            else:
                decoded_row.append(
                    str(
                        _decode_file_ref(
                            item, name=resource_name, resource_paths=resource_paths
                        )
                    )
                )
        result.append(tuple(decoded_row))
    return tuple(result)


def _record_frame(frames: tuple[tuple[int, bool], ...], index: int) -> tuple[int, bool]:
    return frames[index] if 0 <= index < len(frames) else (0, False)


def _encode_comparisons(
    options: CircularDiagramOptions | LinearDiagramOptions,
    *,
    mode: Literal["circular", "linear"],
    resources: RequestResources,
    frames: tuple[tuple[int, bool], ...],
) -> list[dict[str, Any]]:
    if mode == "circular":
        return []
    if not isinstance(options, LinearDiagramOptions):
        raise CanonicalRequestEncodingError(
            "Linear comparisons require LinearDiagramOptions."
        )
    result: list[dict[str, Any]] = []
    for index, comparison in enumerate(options.linear_comparisons or (), start=1):
        endpoint_frames = (
            _record_frame(frames, comparison.query_record_index),
            _record_frame(frames, comparison.subject_record_index),
        )
        if comparison.search_frame_text is not None:
            # A planner-resolved LOSAT edge or a decoded nucleotideBlast item
            # keeps its raw search-frame rows, as the Web writes them (design
            # 3.7); only a reversed persisted endpoint rewrites them.
            content = comparison.search_frame_text
            # A gzip table is stored as it was read, unless its rows are rewritten.
            stored = comparison.search_frame_gzip
            if endpoint_frames[0][1] or endpoint_frames[1][1]:
                content = reverse_endpoint_table_text(content, *endpoint_frames)
                stored = None
            resource_id = resources.add_bytes(
                _resource_id(f"comparison-losat-{index}"),
                kind="nucleotide-blast",
                name=f"comparison-losat-{index}.tsv{'' if stored is None else '.gz'}",
                content=content.encode("utf-8") if stored is None else stored,
            )
            result.append(
                {
                    "kind": "nucleotideBlast",
                    "resourceId": resource_id,
                    "queryRecordIndex": comparison.query_record_index,
                    "subjectRecordIndex": comparison.subject_record_index,
                    "sourceName": comparison.source_name,
                }
            )
            continue
        if comparison.drawn_feature_ids:
            raise CanonicalRequestEncodingError(
                f"Linear comparison {index} still holds the drawn-frame feature IDs of a "
                "Session up to 40; write it with gbdraw.session.save_session_document, "
                "which moves it to the search frame (OV-1183)."
            )
        comparison = reverse_unbound_endpoint_rows(comparison, *endpoint_frames)
        text = None if comparison.protein_matches else comparison_table_text(comparison.matches)
        if text is not None:
            # A BLAST table given without its file's text keeps its rows, under its file's name (OV-3512).
            resource_id = resources.add_bytes(
                _resource_id(f"comparison-table-{index}"),
                kind="nucleotide-blast",
                name=comparison.source_name or f"comparison-table-{index}.tsv",
                content=text.encode("utf-8"),
            )
            result.append(
                {
                    "kind": "nucleotideBlast",
                    "resourceId": resource_id,
                    "queryRecordIndex": comparison.query_record_index,
                    "subjectRecordIndex": comparison.subject_record_index,
                    "sourceName": comparison.source_name,
                }
            )
            continue
        ref = _table_ref(
            f"comparison-explicit-{index}", comparison.matches, resources=resources
        )
        # A table bound to features keeps its binding columns, which BLAST text drops; one that holds no protein
        # matches says so (OV-3574).
        result.append(
            {
                "kind": "precomputedProteinComparison",
                "resourceId": ref["resourceId"],
                "encoding": "canonicalTsv",
                "queryRecordIndex": comparison.query_record_index,
                "subjectRecordIndex": comparison.subject_record_index,
                **({} if comparison.protein_matches else {"proteinMatches": False}),
            }
        )
    for index, path in enumerate(options.blast_files or (), start=1):
        resource_id = _nucleotide_blast_resource(
            f"comparison-nucleotide-{index}",
            path,
            frames=(_record_frame(frames, index - 1), _record_frame(frames, index)),
            resources=resources,
        )
        result.append(
            {
                "kind": "nucleotideBlast",
                "resourceId": resource_id,
                "queryRecordIndex": index - 1,
                "subjectRecordIndex": index,
                # The name the file was given as (a replay reads a copy, OV-4161), as its resource is named.
                "sourceName": resources.given_name(str(path)),
            }
        )
    for index, table in enumerate(options.protein_comparisons or (), start=1):
        ref = _table_ref(f"comparison-protein-{index}", table, resources=resources)
        result.append(
            {
                "kind": "precomputedProteinComparison",
                "resourceId": ref["resourceId"],
                "encoding": "canonicalTsv",
                "queryRecordIndex": index - 1,
                "subjectRecordIndex": index,
            }
        )
    if options.orthogroups is not None:
        resource_id = _typed_json_resource(
            "comparison-orthogroups",
            kind="orthogroup-result",
            value_kind="orthogroupResult",
            value=options.orthogroups,
            resources=resources,
        )
        result.append(
            {
                "kind": "orthogroupResult",
                "resourceId": resource_id,
                "encoding": "canonicalJson",
            }
        )
    if options.collinearity_blocks is not None:
        value_kind = (
            "result"
            if isinstance(options.collinearity_blocks, CollinearityResult)
            else "blocks"
        )
        resource_id = _typed_json_resource(
            "comparison-collinearity",
            kind="collinearity-result",
            value_kind=value_kind,
            value=options.collinearity_blocks,
            resources=resources,
        )
        result.append(
            {
                "kind": "collinearityResult",
                "resourceId": resource_id,
                "encoding": "canonicalJson",
                "valueKind": value_kind,
            }
        )
    search = options.losat_search
    pairs = search.pairs if search is not None else None
    protein_mode = losatp_analysis_mode(search)
    settings = _encode_protein_settings(options)
    # A request that sets its collinearity parameters (the CLI and the Web
    # always do) keeps its pipeline settings, as one that changes any other.
    if (
        protein_mode != LOSATP_NO_SEARCH_MODE
        or pairs is not None
        or options.collinearity_params is not None
        or settings != _encode_protein_settings(_DEFAULT_LINEAR_OPTIONS)
    ):
        result.append(
            {
                "kind": "generatedProteinComparison",
                "mode": protein_mode,
                "pairs": [
                    {
                        "queryRecordIndex": int(pair[0]),
                        "subjectRecordIndex": int(pair[1]),
                    }
                    for pair in (pairs or ())
                ],
                "settings": settings,
            }
        )
    return result


def _encode_protein_settings(options: LinearDiagramOptions) -> dict[str, Any]:
    search = options.losat_search or _UNSET_LOSAT_SEARCH
    owners = {"options": options, "search": search, "runtime": search.runtime}
    settings: dict[str, Any] = {}
    for key, owner, name in _PROTEIN_SETTINGS_WIRE:
        value = getattr(owners[owner], name)
        if key == "losatpBin" and value is None:
            value = AUTOMATIC_LOSAT_BIN
        encoded = _encode_pipeline_value(key, name, value)
        if key in _PROTEIN_SETTINGS_WRITTEN_WHEN_SET and encoded == _absent_protein_setting(key):
            continue
        settings[key] = encoded
    return settings


def _nucleotide_blast_resource(
    resource_id: str,
    path: object,
    *,
    frames: tuple[tuple[int, bool], tuple[int, bool]],
    resources: RequestResources,
) -> str:
    """Persist one ``-b`` table, rewritten for a reverse-complemented record.

    The table is in the search frame of the source records; a record persisted
    as its reverse-complemented sequence needs its rows in that sequence.
    """

    if not (frames[0][1] or frames[1][1]):
        return resources.add_path(resource_id, kind="nucleotide-blast", value=path)
    source = Path(str(path))
    try:
        with open_input_text(source, encoding="utf-8-sig") as handle:
            text = handle.read()
    except (OSError, UnicodeError, *GZIP_ERRORS) as exc:
        raise CanonicalRequestEncodingError(
            f"Could not read comparison table {source} for the Session."
        ) from exc
    content = reverse_endpoint_table_text(text, frames[0], frames[1])
    return resources.add_bytes(
        resource_id, kind="nucleotide-blast", name=resources.given_name(source), content=content.encode("utf-8")
    )


def _read_blast_edge(resource_path: Path, label: str) -> tuple[str, bytes | None, DataFrame]:
    """The text, gzip bytes (when the file is gzip) and rows of a ``nucleotideBlast`` resource.

    The text and the gzip bytes stay on the edge, so a re-saved Session writes the
    same resource, a gzip table stored as it is (receipt session.file-container); a
    gzip table expands as the CLI reads it. The decoder reads them once per Worker
    resource (``get_or_build_decoded_resource``).
    """

    text = read_input_bytes(resource_path).decode("utf-8")
    stored = resource_path.read_bytes() if is_gzip_file(resource_path) else None
    return text, stored, read_comparison_table(StringIO(text), label=label)


def stored_comparison_name(item: Mapping[str, object], resource_name: str) -> str | None:
    """The name a stored nucleotide comparison is shown by: the file the user gave, or None for a table gbdraw made.

    The one reader of a comparison's shown name, for the CLI replay and the Web Worker alike (OV-3557). A request
    writer stores the name on the comparison (``sourceName``; null for a table it made). An entry without it was
    written before (request schemas 2-9, and schema 10 before ``sourceName``): its name is read from the resource's
    name, ``resource_name`` (the Session's name, or the name the Web page gave the resource), as those writers
    named their tables.
    """

    if "sourceName" in item:
        stored = item["sourceName"]
        if stored is None or (isinstance(stored, str) and stored):
            return stored
        raise CanonicalRequestDecodingError("A comparison's sourceName must be a file name or null.")
    name = resource_name
    while True:
        stripped = name.removeprefix(f"{item['resourceId']}-")
        if stripped == name and (match := _OLDER_WRITER_NAME_PREFIX.match(name)):
            stripped = name[match.end():]
        if stripped in {name, ""}:
            break
        name = stripped
    stem = name.partition(".")[0]
    if stem == item["resourceId"] or _OLDER_WRITER_TABLE_NAME.fullmatch(stem):
        return None
    return name


def _stored_protein_matches(item: Mapping[str, object], table: DataFrame, *, schema: int, path: str) -> bool:
    """Whether a stored ``precomputedProteinComparison`` holds protein matches.

    Schema 10 says so unless the entry has ``proteinMatches: false`` (a table bound to features that holds no
    protein matches, OV-3574). Schemas 2-9 also stored a table a render was given under this kind: one holds no
    protein matches when it is under the resource ID those writers gave it and has no protein column
    (``LEGACY_GIVEN_COMPARISON_PROTEIN_COLUMN``), the rule the Web Load reads too (``readStoredBlastTables``;
    OV-3512, OV-3573). A table under any other ID is a protein table a writer made, whatever its columns.
    """

    if schema in LEGACY_GIVEN_COMPARISON_SCHEMAS:
        return not (
            _LEGACY_GIVEN_COMPARISON_ID.fullmatch(str(item["resourceId"]))
            and LEGACY_GIVEN_COMPARISON_PROTEIN_COLUMN not in table.columns
        )
    if item.get("proteinMatches", False) is not False:
        raise CanonicalRequestDecodingError(f"{path}.proteinMatches is false or absent.")
    return "proteinMatches" not in item


def _decode_blast_edge(
    item: Mapping[str, Any],
    *,
    path: str,
    resource_path: Path,
    resource_names: Mapping[str, str],
) -> LinearComparison:
    """One stored nucleotide BLAST edge (schema 2 and later): its record pair, table and source name.

    The table is read once per resource and registered under its decoder; a file that cannot be read is refused with
    the reader's diagnostic and the record pair the Web names (CI-04).
    """

    query_index = _non_negative_index(
        item["queryRecordIndex"], f"{path}.queryRecordIndex"
    )
    subject_index = _non_negative_index(
        item["subjectRecordIndex"], f"{path}.subjectRecordIndex"
    )
    from gbdraw.api.prepared import (
        get_or_build_decoded_resource,
        register_prepared_resource_value,
    )

    edge_decoder = ("nucleotide-blast-edge-v2",)
    try:
        text, stored, table = get_or_build_decoded_resource(
            resource_path,
            edge_decoder,
            partial(_read_blast_edge, resource_path, f"BLAST resource {item['resourceId']!r}"),
        )
    except (OSError, UnicodeError, ValidationError, *GZIP_ERRORS) as exc:
        cause = getattr(exc, "diagnostic", None) or (
            None if isinstance(exc, ValidationError) else {"code": "INPUT_UNREADABLE", "field": "comparison"}
        )
        raise CanonicalRequestDecodingError(
            f"Could not decode {path}: {exc}",
            diagnostic=cause and {**cause, "queryRecordIndex": query_index, "subjectRecordIndex": subject_index},
        ) from exc
    return LinearComparison(
        query_index,
        subject_index,
        register_prepared_resource_value(table, resource_path, (*edge_decoder, "table")),
        search_frame_text=text,
        search_frame_gzip=stored,
        source_name=stored_comparison_name(item, resource_names[item["resourceId"]]),
    )


def _decode_comparisons(
    value: object,
    *,
    mode: Literal["circular", "linear"],
    schema: int,
    resource_paths: Mapping[str, str | Path],
    resource_names: Mapping[str, str],
) -> dict[str, Any]:
    comparisons = _array(value, path="renderRequest.comparisons")
    if mode == "circular" and comparisons:
        raise CanonicalRequestDecodingError(
            "A circular canonical request cannot contain linear comparisons."
        )
    blast_files: list[str] = []
    protein_tables: list[DataFrame] = []
    explicit_comparisons: list[LinearComparison] = []
    result: dict[str, Any] = {}
    singleton_kinds: set[str] = set()
    for index, raw in enumerate(comparisons):
        path = f"renderRequest.comparisons[{index}]"
        item = _object(raw, path=path, required={"kind"}, exact=False)
        kind = item["kind"]
        if kind == "nucleotideBlast":
            required = {"kind", "resourceId"}
            if schema >= 2:
                required |= {"queryRecordIndex", "subjectRecordIndex"}
            _require_exact_fields(
                item, path=path, required=required, optional={"sourceName"} if schema >= COMPARISON_SOURCE_NAME_SCHEMA else set()
            )
            resource_path = _resolve_resource(
                item["resourceId"],
                path=f"{path}.resourceId",
                resource_paths=resource_paths,
            )
            if schema >= 2:
                explicit_comparisons.append(
                    _decode_blast_edge(item, path=path, resource_path=resource_path, resource_names=resource_names)
                )
            else:
                blast_files.append(str(resource_path))
        elif kind == "precomputedProteinComparison":
            required = {"kind", "resourceId", "encoding"}
            if schema >= 2:
                required |= {"queryRecordIndex", "subjectRecordIndex"}
            _require_exact_fields(
                item, path=path, required=required,
                optional={"proteinMatches"} if schema >= PROTEIN_ONLY_PRECOMPUTED_SCHEMA else set(),
            )
            if item["encoding"] != "canonicalTsv":
                raise CanonicalRequestDecodingError(
                    f"Unsupported protein comparison encoding at {path}."
                )
            protein_path = _resolve_resource(
                item["resourceId"],
                path=f"{path}.resourceId",
                resource_paths=resource_paths,
            )
            from gbdraw.api.prepared import get_or_build_decoded_resource

            # Read once per Worker resource, like the nucleotide edges above.
            table = get_or_build_decoded_resource(
                protein_path,
                ("canonical-protein-comparison-v1",),
                lambda: _read_canonical_table(protein_path, context=path),
            )
            if schema >= 2:
                query_index = _non_negative_index(
                    item["queryRecordIndex"], f"{path}.queryRecordIndex"
                )
                subject_index = _non_negative_index(
                    item["subjectRecordIndex"], f"{path}.subjectRecordIndex"
                )
                explicit_comparisons.append(LinearComparison(
                    query_index, subject_index, table,
                    protein_matches=_stored_protein_matches(item, table, schema=schema, path=path),
                ))
            else:
                protein_tables.append(table)
        elif kind == "orthogroupResult":
            _check_singleton_kind(kind, singleton_kinds, path=path)
            _require_exact_fields(
                item, path=path, required={"kind", "resourceId", "encoding"}
            )
            if item["encoding"] != "canonicalJson":
                raise CanonicalRequestDecodingError(
                    f"Unsupported orthogroup encoding at {path}."
                )
            result["orthogroups"] = _read_typed_json_resource(
                item["resourceId"],
                value_kind="orthogroupResult",
                expected=OrthogroupResult | OrthogroupGraphResult,
                path=path,
                resource_paths=resource_paths,
            )
        elif kind == "collinearityResult":
            _check_singleton_kind(kind, singleton_kinds, path=path)
            _require_exact_fields(
                item,
                path=path,
                required={"kind", "resourceId", "encoding", "valueKind"},
            )
            if item["encoding"] != "canonicalJson" or item["valueKind"] not in {
                "result",
                "blocks",
            }:
                raise CanonicalRequestDecodingError(
                    f"Unsupported collinearity representation at {path}."
                )
            expected = CollinearityResult if item["valueKind"] == "result" else tuple[CollinearityBlock, ...]
            result["collinearity_blocks"] = _read_typed_json_resource(
                item["resourceId"],
                value_kind=item["valueKind"],
                expected=expected,
                path=path,
                resource_paths=resource_paths,
            )
        elif kind == "generatedProteinComparison":
            _check_singleton_kind(kind, singleton_kinds, path=path)
            pipeline = _decode_pipeline(item, path=path, schema=schema)
            legacy_alignment = pipeline.pop("_legacy_similarity_alignment", None)
            if legacy_alignment is not None:
                result["_legacy_similarity_alignment"] = legacy_alignment
            result.update(pipeline)
        else:
            raise CanonicalRequestDecodingError(
                f"Unsupported comparison kind at {path}: {kind!r}."
            )
    if blast_files:
        result["blast_files"] = tuple(blast_files)
    if protein_tables:
        result["protein_comparisons"] = tuple(protein_tables)
    if explicit_comparisons:
        result["linear_comparisons"] = tuple(explicit_comparisons)
    return result


def _encode_pipeline_value(key: str, name: str, value: object) -> Any:
    if name == "collinearity_params":
        # Unset parameters are the dataclass defaults every reader runs with; one
        # written form keeps the Web classifier able to project the pipeline.
        if value is None:
            value = LosslessCollinearityParameters()
        if not isinstance(value, LosslessCollinearityParameters):
            raise CanonicalRequestEncodingError(
                "Unsupported collinearity parameter object."
            )
        value.validate()
        return {
            "kind": "lossless",
            "parameters": {
                _camel(item.name): _json_value(
                    getattr(value, item.name), path=f"collinearityParams.{item.name}"
                )
                for item in fields(value)
            },
        }
    return _json_value(value, path=f"comparisons.settings.{key}")


def _decode_pipeline(
    item: Mapping[str, Any], *, path: str, schema: int
) -> dict[str, Any]:
    required = {"kind", "mode", "settings"}
    if schema >= 2:
        required.add("pairs")
    _require_exact_fields(item, path=path, required=required)
    settings = _object(item["settings"], path=f"{path}.settings")
    setting_keys = {key for key, _owner, _name in _PROTEIN_SETTINGS_WIRE}
    if schema < 8:
        setting_keys.add(_LEGACY_ALIGNMENT_SETTING)
    _require_exact_fields(
        settings, path=f"{path}.settings",
        required=setting_keys - _OPTIONAL_PROTEIN_SETTINGS,
        optional=set(_OPTIONAL_PROTEIN_SETTINGS),
    )
    mode = normalize_protein_blastp_mode(_string(item["mode"], f"{path}.mode"))
    result: dict[str, Any] = {}
    search_values: dict[str, Any] = {}
    runtime_values: dict[str, Any] = {}
    decoded_pairs: list[tuple[int, int]] = []
    legacy_max_paralog_links: int | None = None
    if schema >= 2:
        pairs = _array(item["pairs"], path=f"{path}.pairs")
        for index, raw_pair in enumerate(pairs):
            pair_path = f"{path}.pairs[{index}]"
            pair = _object(
                raw_pair,
                path=pair_path,
                required={"queryRecordIndex", "subjectRecordIndex"},
            )
            decoded_pairs.append(
                (
                    _non_negative_index(
                        pair["queryRecordIndex"], f"{pair_path}.queryRecordIndex"
                    ),
                    _non_negative_index(
                        pair["subjectRecordIndex"], f"{pair_path}.subjectRecordIndex"
                    ),
                )
            )
    # Early schema-2 writers also stored the derived row-adjacent search pairs
    # used by collinear mode here.  The public option is pairwise-only; current
    # collinear rendering derives those pairs from the saved layout instead.
    search_pairs = tuple(decoded_pairs) if decoded_pairs and mode == "pairwise" else None
    owned_settings = [(key, owner, name) for key, owner, name in _PROTEIN_SETTINGS_WIRE]
    if schema < 8:
        owned_settings.append((_LEGACY_ALIGNMENT_SETTING, "legacy", "align_orthogroup_feature"))
    for key, owner, name in owned_settings:
        raw = stored_protein_setting(settings, key)
        if owner == "search":
            search_values[name] = raw
            continue
        if owner == "runtime":
            runtime_values[name] = raw
            continue
        if name == "align_orthogroup_feature":
            if raw is None:
                continue
            if not isinstance(raw, str) or not raw.strip() or "\0" in raw:
                raise CanonicalRequestDecodingError(
                    f"{path}.settings.{key} must be null or non-empty text without NUL."
                )
            result["_legacy_similarity_alignment"] = _LegacySimilarityAlignment(
                target=raw,
                source_schema=schema,
            )
            continue
        if name == "collinearity_anchor_mode":
            raw = read_retired_anchor_mode(raw, path=f"{path}.settings.{key}")
        names = _setting_names(name)
        if names and schema >= _SETTING_NAMES_SCHEMA and raw not in names:
            raise CanonicalRequestDecodingError(
                f"{path}.settings.{key} must be one of: {', '.join(names)}.",
                diagnostic=_REQUEST_FIELDS_INVALID,
            )
        if name == "collinearity_params":
            decoded, legacy_max_paralog_links = _decode_collinearity_params(
                raw,
                path=f"{path}.settings.{key}",
                allow_standard=schema in {1, 2},
            )
            result[name] = decoded
        else:
            result[name] = raw
    search = LosatSearchOptions(
        program="losatp",
        losatp_mode=_WIRE_LOSATP_MODES[mode],
        pairs=search_pairs,
        runtime=LosatRuntimeOptions(**runtime_values),
        **search_values,
    )
    result["losat_search"] = None if search == _UNSET_LOSAT_SEARCH else search
    if (
        mode == "collinear"
        and legacy_max_paralog_links is not None
        and result["collinear_max_paralog_links_per_orthogroup"]
        == _LEGACY_PARALOG_LINKS_DEFAULT
    ):
        result["collinear_max_paralog_links_per_orthogroup"] = (
            legacy_max_paralog_links
        )
    return result


def _absent_protein_setting(key: str) -> object:
    """The value of an optional protein setting (``_OPTIONAL_PROTEIN_SETTINGS``) that a request does not hold."""

    return _ABSENT_PROTEIN_SETTINGS[key]


def stored_protein_setting(settings: Mapping[str, object], key: str) -> object:
    """The value of ``generatedProteinComparison`` setting ``key`` in stored ``settings``: the one it holds, else the
    absent reading of an optional setting. A missing required setting raises KeyError."""

    return settings[key] if key in settings else _absent_protein_setting(key)


def read_retired_anchor_mode(raw: object, *, path: str) -> object:
    """A retired anchor mode, read as its replacement with a warning."""

    if not isinstance(raw, str):
        return raw
    replacement = retired_collinearity_anchor_mode_replacement(raw)
    if replacement is None:
        return raw
    logger.warning(
        "%s: the Collinear anchor mode %r was removed; it is read as %r.",
        path,
        raw,
        replacement,
    )
    return replacement


def _setting_names(name: str) -> tuple[str, ...]:
    """The names a LinearDiagramOptions setting stores: the Literal part of its type."""

    return tuple(
        value
        for branch in get_args(_class_type_hints(LinearDiagramOptions)[name]) or ()
        if get_origin(branch) is Literal
        for value in get_args(branch)
    )


def _decode_collinearity_params(
    value: object,
    *,
    path: str,
    allow_standard: bool,
) -> tuple[LosslessCollinearityParameters | None, int | None]:
    if value is None:
        return None, None
    payload = _object(value, path=path, required={"kind", "parameters"})
    kind = payload["kind"]
    supported_kinds = {"standard", "lossless"} if allow_standard else {"lossless"}
    if kind not in supported_kinds:
        raise CanonicalRequestDecodingError(
            f"Unsupported collinearity parameter kind at {path}: {kind!r}."
        )
    cls = (
        _LegacyStandardCollinearityPayload
        if kind == "standard"
        else LosslessCollinearityParameters
    )
    parameters = _object(payload["parameters"], path=f"{path}.parameters")
    field_map = {_camel(item.name): item.name for item in fields(cls)}
    _require_exact_fields(
        parameters, path=f"{path}.parameters", required=set(field_map)
    )
    result = cls(**{name: parameters[key] for key, name in field_map.items()})
    _validate_dataclass_contract(result, path=path, error="decode")
    result.validate()
    if isinstance(result, _LegacyStandardCollinearityPayload):
        lossless = result.to_lossless()
        lossless.validate()
        return lossless, result.max_paralog_links_per_orthogroup
    return result, None


def _decode_output(
    value: object,
    *,
    output_directory: str | Path,
) -> RenderOutputRequest:
    payload = _object(
        value,
        path="renderRequest.output",
        required={"prefix", "formats", "overwrite", "interactiveMetadataPolicy"},
    )
    formats = payload["formats"]
    if not isinstance(formats, list):
        raise CanonicalRequestDecodingError(
            "renderRequest.output.formats must be an array."
        )
    _boolean(payload["overwrite"], "renderRequest.output.overwrite")
    return RenderOutputRequest(
        output_prefix=payload["prefix"],
        output_directory=output_directory,
        formats=tuple(formats),
        overwrite=False,
        interactive_metadata_policy=payload["interactiveMetadataPolicy"],
    )


def _decode_batch_outputs(
    value: object,
    *,
    output_directory: str | Path,
    record_count: int,
) -> tuple[RenderOutputRequest, ...]:
    payloads = _array(value, path="renderRequest.output")
    if len(payloads) != record_count:
        raise CanonicalRequestDecodingError(
            "A Circular batch canonical request requires one output per record."
        )
    return tuple(
        _decode_output(
            payload,
            output_directory=output_directory,
        )
        for payload in payloads
    )


def encode_canonical_table(frame: object, *, name: str = "table") -> str:
    """Encode one DataFrame as the canonical request's TSV table text.

    This is the only encoder of canonical TSV tables: request resources and the
    Web protein comparison payload both use it, so equal frames give equal bytes.
    """

    if not isinstance(frame, DataFrame):
        raise CanonicalRequestEncodingError(f"{name} must be a pandas DataFrame.")
    if len(frame.columns) == 0:
        raise CanonicalRequestEncodingError(
            f"DataFrame resource {name!r} must have at least one column."
        )
    try:
        return frame.to_csv(sep="\t", index=False, lineterminator="\n")
    except Exception as exc:
        raise CanonicalRequestEncodingError(
            f"Could not encode DataFrame resource {name!r} as canonical TSV."
        ) from exc


def _table_ref(
    name: str,
    value: object,
    *,
    resources: RequestResources,
) -> dict[str, str]:
    text = encode_canonical_table(value, name=name)
    preferred_id = _resource_id(name)
    resource_id = resources.add_bytes(
        preferred_id,
        kind="canonical-tsv",
        name=f"{preferred_id}.tsv",
        content=text.encode("utf-8"),
    )
    return {"resourceId": resource_id, "representation": "canonicalTsv"}


def _file_ref(
    name: str,
    value: object,
    *,
    resources: RequestResources,
    file_name: str | None = None,
) -> dict[str, str]:
    preferred_id = _resource_id(name)
    resource_id = resources.add_path(preferred_id, kind=preferred_id, value=value, file_name=file_name)
    return {"resourceId": resource_id, "representation": "file"}


def _decode_table_ref(
    value: object,
    *,
    name: str,
    resource_paths: Mapping[str, str | Path],
    text_cells: bool = False,
) -> DataFrame:
    ref = _resource_ref(value, path=f"resource reference {name}", representation="canonicalTsv")
    file_path = _resolve_resource(
        ref["resourceId"],
        path=f"resource reference {name}.resourceId",
        resource_paths=resource_paths,
    )
    from gbdraw.api.prepared import register_prepared_resource_value

    return register_prepared_resource_value(
        _read_canonical_table(file_path, context=name, text_cells=text_cells),
        file_path,
        ("canonical-tsv", text_cells),
    )


def _decode_file_ref(
    value: object,
    *,
    name: str,
    resource_paths: Mapping[str, str | Path],
) -> Path:
    ref = _resource_ref(value, path=f"resource reference {name}", representation="file")
    return _resolve_resource(
        ref["resourceId"],
        path=f"resource reference {name}.resourceId",
        resource_paths=resource_paths,
    )


def _resource_ref(
    value: object,
    *,
    path: str,
    representation: str,
) -> Mapping[str, Any]:
    ref = _object(
        value, path=path, required={"resourceId", "representation"}
    )
    if ref["representation"] != representation:
        raise CanonicalRequestDecodingError(
            f"Unsupported resource representation at {path}: {ref['representation']!r}."
        )
    return ref


def _read_canonical_table(
    file_path: Path, *, context: str, text_cells: bool = False
) -> DataFrame:
    # The read only: its caller registers the table under the decoder that
    # names it (a protein comparison is read once per Worker resource), so one
    # table has one identity in every render.
    # A text table keeps every cell as written (an empty label text stays "");
    # the numeric tables (depth, comparisons) take pandas' inferred dtypes and
    # read floats exactly, so an encoded table survives a read unchanged.
    text_options: dict[str, Any] = (
        {"dtype": str, "keep_default_na": False}
        if text_cells
        else EXACT_FLOAT_READ_OPTIONS
    )
    try:
        table = read_csv(file_path, sep="\t", **text_options)
    except Exception as exc:
        raise CanonicalRequestDecodingError(
            f"Could not decode canonical TSV resource for {context}."
        ) from exc
    return table


def _typed_json_resource(
    resource_id: str,
    *,
    kind: str,
    value_kind: str,
    value: object,
    resources: RequestResources,
) -> str:
    content = encode_canonical_typed_resource(value_kind, value)
    return resources.add_bytes(
        resource_id,
        kind=kind,
        name=f"{resource_id}.json",
        content=content,
    )


def encode_canonical_typed_resource(value_kind: str, value: object) -> bytes:
    """Encode one value using the canonical request's typed JSON resource contract."""

    if not isinstance(value_kind, str) or not value_kind.strip():
        raise CanonicalRequestEncodingError(
            "Canonical typed resources require a non-empty value kind."
        )
    body = {
        "schema": 3,
        "kind": value_kind,
        "value": _encode_typed_tree(value),
    }
    try:
        return json.dumps(
            body,
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        ).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise CanonicalRequestEncodingError(
            f"Could not encode canonical typed resource {value_kind!r}."
        ) from exc


def decode_canonical_typed_resource(
    content: bytes,
    *,
    value_kind: str,
    expected: object,
    path: str = "typed resource",
) -> Any:
    """Decode one canonical typed JSON resource from its published bytes."""

    if not isinstance(content, bytes):
        raise CanonicalRequestDecodingError(
            f"Canonical JSON resource for {path} must be bytes."
        )
    try:
        raw = json.loads(content.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise CanonicalRequestDecodingError(
            f"Could not decode canonical JSON resource for {path}."
        ) from exc
    payload = _object(
        raw, path=f"{path} resource", required={"schema", "kind", "value"}
    )
    resource_schema = payload["schema"]
    # `True == 1` and `1.0 == 1`: only an integer names a schema (OV-1930).
    if type(resource_schema) is not int or resource_schema not in _TYPED_RESOURCE_SCHEMAS or payload["kind"] != value_kind:
        raise CanonicalRequestDecodingError(
            f"Canonical JSON resource metadata does not match {path}."
        )
    return _decode_typed_tree(
        payload["value"],
        expected,
        path=f"{path}.value",
        resource_schema=resource_schema,
    )


def describe_canonical_typed_resources(resources: Mapping[str, tuple[str, type]]) -> dict[str, Any]:
    """Describe the JSON that :func:`decode_canonical_typed_resource` decodes,
    for each ``key: (value_kind, expected)`` of ``resources``.

    Returns ``{"roots": {key: name}, "types": {name: shape}}`` with the shapes
    of :mod:`gbdraw.contract_shapes`: per key the resource object, one option
    per resource schema whose tree decoder can accept ``expected``, and each
    dataclass as the ``{"type", "fields"}`` object its decoder requires,
    named ``<class>Schema<n>`` after the schema it is first described for. The description is structural: a value inside
    it is still refused where a class checks its values (``__post_init__``)
    or where an ``OrthologPathCollection`` reads its own fields
    (``from_payload``); the shape of a path collection holds only the tagged
    object its decoder requires before that read.
    """

    from .contract_shapes import (
        BOOLEAN, INTEGER, NULL, NUMBER, STRING, UNKNOWN, array, literal, obj, record, ref, union,
    )

    scalars: dict[object, Shape] = {str: STRING, int: INTEGER, float: NUMBER, bool: BOOLEAN, type(None): NULL}
    named: dict[str, Shape] = {}

    def tree(hint: object, schema: int) -> Shape | None:
        """The shape of a value of ``hint`` under ``schema``; ``None`` where
        its decoder refuses every value (as :func:`_build_typed_tree_decoder`)."""

        if hint is OrthologPathCollection:
            if schema != 3:
                return None
            return obj({"type": literal("OrthologPathCollection"), "fields": record(UNKNOWN)})
        if hint is Any or hint is object:
            return UNKNOWN
        origin = get_origin(hint)
        args = get_args(hint)
        if origin in {types.UnionType, Union}:
            options = [shape for shape in (tree(branch, schema) for branch in args) if shape is not None]
            return union(*options) if options else None
        if (hint is OrthogroupGraphResult and schema != 3) or (hint is OrthogroupResult and schema == 3):
            return None
        if isinstance(hint, type) and is_dataclass(hint):
            return dataclass_shape(hint, schema)
        if origin in {tuple, list, Sequence, SequenceABC} or hint in {tuple, list}:
            return array(required_tree(args[0] if args else Any, schema, hint))
        if origin in {dict, Mapping, MappingABC} or hint is dict:
            key_hint, value_hint = args if len(args) == 2 else (str, Any)
            return record(required_tree(value_hint, schema, hint)) if key_hint is str else None
        if origin is Literal:
            return literal(*args)
        if hint in scalars:
            return scalars[hint]
        raise TypeError(f"No typed resource shape is defined for the type {hint!r}.")

    def required_tree(hint: object, schema: int, owner: object) -> Shape:
        shape = tree(hint, schema)
        if shape is None:
            raise TypeError(f"An item of {owner!r} has no value its decoder accepts.")
        return shape

    def dataclass_shape(hint: type, schema: int) -> Shape | None:
        name = f"{hint.__name__}Schema{schema}"
        if name in named:
            return ref(name)
        if hint.__name__ not in _TYPED_TREE_CLASSES:
            return None
        optional = _SCHEMA1_TYPED_OPTIONAL_FIELDS.get(hint.__name__, frozenset()) if schema == 1 else frozenset()
        hints = _class_type_hints(hint)
        named[name] = UNKNOWN  # a class that holds itself refers to its name
        fields_: dict[str, Shape] = {}
        for key, item in _class_field_defs(hint).items():
            shape = tree(hints[item.name], schema)
            if shape is not None:
                fields_[key] = shape
            elif key not in optional:
                del named[name]
                return None
        shape = obj({
            "type": literal(hint.__name__),
            "fields": obj(fields_, optional=sorted(optional.intersection(fields_))),
        })
        # An equal shape described for another schema keeps its name, so each shape is written once.
        same = next(
            (f"{hint.__name__}Schema{n}" for n in _TYPED_RESOURCE_SCHEMAS
             if n != schema and named.get(f"{hint.__name__}Schema{n}") == shape),
            None,
        )
        if same is not None:
            del named[name]
            return ref(same)
        named[name] = shape
        return ref(name)

    roots: dict[str, str] = {}
    for key, (value_kind, expected) in resources.items():
        options = [
            obj({"schema": literal(schema), "kind": literal(value_kind), "value": value})
            for schema in _TYPED_RESOURCE_SCHEMAS
            if (value := tree(expected, schema)) is not None
        ]
        if not options:
            raise TypeError(f"No typed resource schema decodes {expected!r}.")
        roots[key] = f"{expected.__name__}Resource"
        named[roots[key]] = union(*options)
    return {"roots": roots, "types": named}


def _read_typed_json_resource(
    resource_id: object,
    *,
    value_kind: str,
    expected: object,
    path: str,
    resource_paths: Mapping[str, str | Path],
) -> Any:
    resource_path = _resolve_resource(
        resource_id, path=f"{path}.resourceId", resource_paths=resource_paths
    )

    def decode() -> Any:
        try:
            content = resource_path.read_bytes()
        except OSError as exc:
            raise CanonicalRequestDecodingError(
                f"Could not decode canonical JSON resource for {path}."
            ) from exc
        return decode_canonical_typed_resource(
            content,
            value_kind=value_kind,
            expected=expected,
            path=path,
        )

    from gbdraw.api.prepared import get_or_build_decoded_resource

    return get_or_build_decoded_resource(
        resource_path,
        ("canonical-typed-json", value_kind, repr(expected)),
        decode,
    )


def _encode_typed_tree(value: object) -> Any:
    value_type = type(value)
    # Exact built-in types first: none of them is a result, a path collection
    # or a dataclass, so they take the branches below without the checks.
    if value_type in _TYPED_TREE_JSON_SCALARS:
        return _json_value(value, path="typed resource")
    if value_type is list or value_type is tuple:
        return [_encode_typed_tree(item) for item in cast("Sequence[object]", value)]
    if isinstance(value, OrthogroupResult):
        value = compact_ortholog_paths(value)
    if isinstance(value, OrthologPathCollection):
        body = value.to_payload()
        if value.kind == "explicit":
            body["paths"] = _encode_typed_tree(body["paths"])
        return {"type": "OrthologPathCollection", "fields": body}
    if is_dataclass(value) and not isinstance(value, type):
        cls = type(value)
        if cls.__name__ not in _TYPED_TREE_CLASSES:
            raise CanonicalRequestEncodingError(
                f"Unsupported typed resource value: {cls.__name__}."
            )
        return {
            "type": cls.__name__,
            "fields": {
                key: _encode_typed_tree(getattr(value, item.name))
                for key, item in _class_field_defs(cls).items()
            },
        }
    if isinstance(value, MappingABC):
        if not all(isinstance(key, str) for key in value):
            raise CanonicalRequestEncodingError(
                "Canonical typed resource mappings require string keys."
            )
        return {key: _encode_typed_tree(item) for key, item in value.items()}
    if isinstance(value, SequenceABC) and not isinstance(value, (str, bytes, bytearray)):
        return [_encode_typed_tree(item) for item in value]
    return _json_value(value, path="typed resource")


_TYPED_TREE_JSON_SCALARS = frozenset({str, int, float, bool, type(None)})


def _decode_typed_tree(
    value: object,
    hint: object,
    *,
    path: str,
    resource_schema: int,
) -> Any:
    return _typed_tree_decoder(hint, resource_schema).decode(value, path)


class _TreeDecoder(NamedTuple):
    """The decoder of one type hint. ``accepts(value)`` is true only where
    ``decode(value, path)`` returns ``value`` itself, so a container skips the
    call and the item's path for such a value."""

    decode: Callable[[object, str], object]
    accepts: Callable[[object], bool]


def _typed_tree_decoder(hint: object, resource_schema: int) -> _TreeDecoder:
    # ``A | B == B | A``, but a union tries its branches in order, so the key
    # also holds the repr, which keeps the order at every depth.
    return _build_typed_tree_decoder(hint, repr(hint), resource_schema)


@lru_cache(maxsize=1024)
def _build_typed_tree_decoder(hint: object, hint_repr: str, resource_schema: int) -> _TreeDecoder:
    """Build once per type hint and resource schema the decoder of a typed tree.

    A dataclass reads its field hints at its first decode, as when each node
    interpreted its hint, so a hint that cannot be read fails at the same value.
    """

    if hint is OrthologPathCollection:
        return _TreeDecoder(_path_collection_decoder(resource_schema), _reject)
    if hint is Any or hint is object:
        return _TreeDecoder(lambda value, path: value, _accept_any)
    origin = get_origin(hint)
    args = get_args(hint)
    if origin in {types.UnionType, Union}:
        return _union_decoder(args, resource_schema)
    if hint is OrthogroupGraphResult and resource_schema != 3:
        return _TreeDecoder(
            _raise_decoding("Graph orthogroups require typed resource schema 3."), _reject
        )
    if hint is OrthogroupResult and resource_schema == 3:
        return _TreeDecoder(
            _raise_decoding("Legacy orthogroups require typed resource schema 1 or 2."), _reject
        )
    if isinstance(hint, type) and is_dataclass(hint):
        return _TreeDecoder(_dataclass_decoder(hint, resource_schema), _reject)
    if origin in {tuple, list, Sequence, SequenceABC}:
        item = _typed_tree_decoder(args[0] if args else Any, resource_schema)
        return _TreeDecoder(_sequence_decoder(item, as_tuple=origin is tuple), _reject)
    if origin in {dict, Mapping, MappingABC}:
        key_hint, value_hint = args if len(args) == 2 else (str, Any)
        return _TreeDecoder(
            _mapping_decoder(
                _typed_tree_decoder(value_hint, resource_schema) if key_hint is str else None
            ),
            _reject,
        )
    if origin is Literal:

        def accepts_literal(value: object) -> bool:
            return value in args

        def decode_literal(value: object, path: str) -> object:
            if value not in args:
                raise CanonicalRequestDecodingError(
                    f"Typed resource literal at {path} has unsupported value {value!r}."
                )
            return value

        return _TreeDecoder(decode_literal, accepts_literal)
    matches = _type_checker(hint)

    def decode_value(value: object, path: str) -> object:
        if not matches(value):
            raise CanonicalRequestDecodingError(
                f"Typed resource value at {path} has an invalid type."
            )
        return value

    return _TreeDecoder(decode_value, matches)


def _raise_decoding(message: str) -> Callable[[object, str], NoReturn]:
    def decode(value: object, path: str) -> NoReturn:
        raise CanonicalRequestDecodingError(message)

    return decode


def _path_collection_decoder(resource_schema: int) -> Callable[[object, str], object]:
    def decode(value: object, path: str) -> OrthologPathCollection:
        tagged = _object(value, path=path, required={"type", "fields"})
        if resource_schema != 3 or tagged["type"] != "OrthologPathCollection":
            raise CanonicalRequestDecodingError(f"Invalid path collection at {path}.")
        body = dict(_object(tagged["fields"], path=f"{path}.fields"))
        if body.get("kind") == "explicit" and "paths" in body:
            body["paths"] = _decode_typed_tree(body["paths"], tuple[OrthologPath, ...],
                                             path=f"{path}.paths", resource_schema=resource_schema)
        try:
            return OrthologPathCollection.from_payload(body)
        except (ValidationError, ValueError, TypeError, KeyError) as exc:
            raise CanonicalRequestDecodingError(f"Invalid path collection at {path}: {exc}") from exc

    return decode


def _union_decoder(args: tuple[object, ...], resource_schema: int) -> _TreeDecoder:
    has_none = type(None) in args
    branches = tuple(
        (
            branch.__name__ if isinstance(branch, type) else None,
            get_origin(branch) in {tuple, list, Sequence, SequenceABC},
            _type_checker(branch),
            _typed_tree_decoder(branch, resource_schema),
        )
        for branch in args
        if branch is not type(None)
    )

    def decode_union(value: object, path: str) -> object:
        if value is None and has_none:
            return None
        tagged_type = value.get("type") if isinstance(value, MappingABC) else None
        for name, sequence, matches, branch in branches:
            if (
                (name is not None and name == tagged_type)
                or (sequence and isinstance(value, list))
                or matches(value)
            ):
                return branch.decode(value, path)
        raise CanonicalRequestDecodingError(
            f"Typed resource value at {path} does not match its union contract."
        )

    if any(branch.accepts is _reject for *_rest, branch in branches):
        return _TreeDecoder(decode_union, _reject)
    branch_checks = tuple(matches for _name, _sequence, matches, _branch in branches)

    def accepts_union(value: object) -> bool:
        # Every branch returns the value it matches; a mapping may name a branch.
        if value is None and has_none:
            return True
        return not isinstance(value, MappingABC) and any(
            matches(value) for matches in branch_checks
        )

    return _TreeDecoder(decode_union, accepts_union)


def _sequence_decoder(item: _TreeDecoder, *, as_tuple: bool) -> Callable[[object, str], object]:
    decode_item, accepts = item

    def decode(value: object, path: str) -> list[object] | tuple[object, ...]:
        raw = _array(value, path=path)
        decoded = [
            entry if accepts(entry) else decode_item(entry, f"{path}[{index}]")
            for index, entry in enumerate(raw)
        ]
        return tuple(decoded) if as_tuple else decoded

    return decode


def _mapping_decoder(item: _TreeDecoder | None) -> Callable[[object, str], object]:
    def decode(value: object, path: str) -> dict[str, object]:
        raw_mapping = _object(value, path=path)
        if item is None:
            raise CanonicalRequestDecodingError(
                f"Unsupported typed resource mapping key contract at {path}."
            )
        decode_item, accepts = item
        return {
            key: entry if accepts(entry) else decode_item(entry, f"{path}.{key}")
            for key, entry in raw_mapping.items()
        }

    return decode


class _DataclassDecodePlan(NamedTuple):
    required: set[str]
    optional: set[str]
    entries: tuple[tuple[str, Field[object], _TreeDecoder], ...]


def _dataclass_decoder(hint: type, resource_schema: int) -> Callable[[object, str], object]:
    plans: list[_DataclassDecodePlan] = []

    def plan() -> _DataclassDecodePlan:
        if not plans:
            hints = _class_type_hints(hint)
            field_defs = _class_field_defs(hint)
            optional_fields = (
                _SCHEMA1_TYPED_OPTIONAL_FIELDS.get(hint.__name__, frozenset())
                if resource_schema == 1
                else frozenset()
            )
            plans.append(
                _DataclassDecodePlan(
                    required=set(field_defs).difference(optional_fields),
                    optional=set(optional_fields),
                    entries=tuple(
                        (key, item, _typed_tree_decoder(hints[item.name], resource_schema))
                        for key, item in field_defs.items()
                    ),
                )
            )
        return plans[0]

    def decode(value: object, path: str) -> object:
        tagged = _object(value, path=path, required={"type", "fields"})
        if tagged["type"] != hint.__name__ or hint.__name__ not in _TYPED_TREE_CLASSES:
            raise CanonicalRequestDecodingError(
                f"Unsupported typed resource object at {path}: {tagged['type']!r}."
            )
        raw_fields = _object(tagged["fields"], path=f"{path}.fields")
        required, optional, field_plans = plan()
        _require_exact_fields(
            raw_fields,
            path=f"{path}.fields",
            required=required,
            optional=optional,
        )
        kwargs: dict[str, object] = {}
        for key, item, (decode_field, accepts) in field_plans:
            if key in raw_fields:
                entry = raw_fields[key]
                kwargs[item.name] = (
                    entry if accepts(entry) else decode_field(entry, f"{path}.fields.{key}")
                )
            elif item.default is not MISSING:
                kwargs[item.name] = item.default
            elif item.default_factory is not MISSING:
                kwargs[item.name] = item.default_factory()
            else:  # pragma: no cover - guarded by the required-field check
                raise CanonicalRequestDecodingError(
                    f"Missing required field at {path}.fields.{key}."
                )
        try:
            result = hint(**kwargs)
        except ValidationError as exc:
            raise CanonicalRequestDecodingError(f"Invalid typed resource at {path}: {exc}") from exc
        return compact_ortholog_paths(result) if isinstance(result, OrthogroupResult) else result

    return decode


def _resolve_resource(
    resource_id: object,
    *,
    path: str,
    resource_paths: Mapping[str, str | Path],
) -> Path:
    if not isinstance(resource_id, str) or not SESSION_ID_RE.fullmatch(resource_id):
        raise CanonicalRequestDecodingError(f"Invalid resource ID at {path}.")
    if resource_id not in resource_paths:
        raise CanonicalRequestDecodingError(
            f"Canonical resource {resource_id!r} referenced at {path} is missing."
        )
    raw_path = resource_paths[resource_id]
    if not isinstance(raw_path, (str, Path)) or not str(raw_path).strip():
        raise CanonicalRequestDecodingError(
            f"Materialized path for resource {resource_id!r} is invalid."
        )
    materialized = Path(str(raw_path))
    if not materialized.is_file():
        raise CanonicalRequestDecodingError(
            f"Materialized resource is not a file: {resource_id!r}."
        )
    return materialized


def _object(
    value: object,
    *,
    path: str,
    required: set[str] | frozenset[str] | None = None,
    exact: bool = True,
) -> Mapping[str, Any]:
    if not isinstance(value, MappingABC) or not all(
        isinstance(key, str) for key in value
    ):
        raise CanonicalRequestDecodingError(f"{path} must be an object.")
    if required is not None:
        missing = set(required) - set(value)
        if missing:
            raise CanonicalRequestDecodingError(
                f"Missing required field(s) at {path}: {', '.join(sorted(missing))}."
            )
        if exact:
            _require_exact_fields(value, path=path, required=set(required))
    return value


def _require_exact_fields(
    value: Mapping[str, Any],
    *,
    path: str,
    required: set[str],
    optional: set[str] | frozenset[str] = frozenset(),
) -> None:
    missing = required - set(value)
    if missing:
        raise CanonicalRequestDecodingError(
            f"Missing required field(s) at {path}: {', '.join(sorted(missing))}."
        )
    unknown = set(value) - required - set(optional)
    if unknown:
        raise CanonicalRequestDecodingError(
            f"Unknown field(s) at {path}: {', '.join(sorted(unknown))}."
        )


def _array(value: object, *, path: str) -> list[Any]:
    if not isinstance(value, list):
        raise CanonicalRequestDecodingError(f"{path} must be an array.")
    return value


def _sequence(value: object, *, name: str) -> Sequence[Any]:
    if not isinstance(value, SequenceABC) or isinstance(value, (str, bytes, bytearray)):
        raise CanonicalRequestEncodingError(f"{name} must be a sequence.")
    return value


def _json_value(value: object, *, path: str) -> Any:
    if value is None or isinstance(value, (str, bool)):
        return value
    if isinstance(value, int) and not isinstance(value, bool):
        return value
    if isinstance(value, float):
        if not math.isfinite(value):
            raise CanonicalRequestEncodingError(f"{path} must be finite.")
        return value
    if isinstance(value, MappingABC):
        if not all(isinstance(key, str) for key in value):
            raise CanonicalRequestEncodingError(f"{path} requires string mapping keys.")
        return {
            key: _json_value(item, path=f"{path}.{key}")
            for key, item in value.items()
        }
    if isinstance(value, SequenceABC) and not isinstance(value, (str, bytes, bytearray)):
        return [
            _json_value(item, path=f"{path}[{index}]")
            for index, item in enumerate(value)
        ]
    raise CanonicalRequestEncodingError(
        f"{path} contains unsupported value type {type(value).__name__}."
    )


def _validate_dataclass_contract(value: object, *, path: str, error: str) -> None:
    if not is_dataclass(value) or isinstance(value, type):
        _raise_contract_error(error, f"{path} must be a dataclass value.")
    hints = _class_type_hints(type(value))
    for item in fields(value):
        raw = getattr(value, item.name)
        hint = hints.get(item.name, Any)
        if not _matches_type(raw, hint):
            _raise_contract_error(
                error,
                f"{path}.{_camel(item.name)} does not match its typed contract.",
            )
        if is_dataclass(raw) and not isinstance(raw, type):
            _validate_dataclass_contract(
                raw, path=f"{path}.{_camel(item.name)}", error=error
            )


def _matches_type(value: object, hint: object) -> bool:
    return _type_checker(hint)(value)


def _accept_any(value: object) -> bool:
    return True


def _reject(value: object) -> bool:
    return False


def _is_finite_float(value: object) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _is_int(value: object) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _is_bool(value: object) -> bool:
    return isinstance(value, bool)


def _is_str(value: object) -> bool:
    return isinstance(value, str)


def _is_none(value: object) -> bool:
    return value is None


def _is_sequence(value: object) -> bool:
    return isinstance(value, SequenceABC) and not isinstance(value, (str, bytes, bytearray))


def _is_mapping(value: object) -> bool:
    return isinstance(value, MappingABC)


_SCALAR_CHECKERS: dict[object, Callable[[object], bool]] = {
    float: _is_finite_float,
    int: _is_int,
    bool: _is_bool,
    str: _is_str,
    type(None): _is_none,
}


@lru_cache(maxsize=1024)
def _type_checker(hint: object) -> Callable[[object], bool]:
    """Build once per type hint the check that a value matches its typed contract."""
    if hint is Any or hint is object:
        return _accept_any
    origin = get_origin(hint)
    args = get_args(hint)
    if origin in {types.UnionType, Union}:
        branches = tuple(_type_checker(branch) for branch in args)
        return lambda value: any(branch(value) for branch in branches)
    if origin is Literal:
        return lambda value: value in args and any(
            type(value) is type(item) for item in args if item == value
        )
    if origin in {tuple, list, Sequence, SequenceABC}:
        if not args:
            return _is_sequence
        item_check = _type_checker(args[0])
        return lambda value: _is_sequence(value) and all(
            item_check(item) for item in cast(SequenceABC[object], value)
        )
    if origin in {dict, Mapping, MappingABC}:
        if len(args) != 2:
            return _is_mapping
        key_check = _type_checker(args[0])
        item_check = _type_checker(args[1])
        return lambda value: _is_mapping(value) and all(
            key_check(key) and item_check(item)
            for key, item in cast(MappingABC[object, object], value).items()
        )
    scalar = _SCALAR_CHECKERS.get(hint) if isinstance(hint, type) else None
    if scalar is not None:
        return scalar
    if isinstance(hint, type):
        cls = hint
        return lambda value: isinstance(value, cls)
    return _reject


def _raise_contract_error(kind: str, message: str) -> NoReturn:
    if kind == "encode":
        raise CanonicalRequestEncodingError(message)
    raise CanonicalRequestDecodingError(message)


def _same_default(value: object, default: object) -> bool:
    if value is default:
        return True
    if isinstance(value, DataFrame) or isinstance(default, DataFrame):
        return False
    try:
        return bool(value == default)
    except (TypeError, ValueError):
        return False


def _resource_id(value: str) -> str:
    normalized = re.sub(r"[^a-z0-9]+", "-", value.lower()).strip("-")
    if not normalized or not normalized[0].isalpha():
        normalized = f"resource-{normalized}".rstrip("-")
    return normalized


@lru_cache(maxsize=256)
def _class_type_hints(cls: type) -> dict[str, Any]:
    return get_type_hints(cls)


@lru_cache(maxsize=256)
def _class_field_defs(cls: type) -> dict[str, Field[Any]]:
    return {_camel(item.name): item for item in fields(cls)}


@lru_cache(maxsize=1024)
def _camel(value: str) -> str:
    head, *tail = value.split("_")
    return head + "".join(part[:1].upper() + part[1:] for part in tail)


def _integer(value: object, path: str) -> int:
    if not isinstance(value, int) or isinstance(value, bool):
        raise CanonicalRequestDecodingError(f"{path} must be an integer.")
    return value


def _optional_integer(value: object, path: str) -> int | None:
    return None if value is None else _integer(value, path)


def _non_negative_index(value: object, path: str) -> int:
    index = _integer(value, path)
    if index < 0:
        raise CanonicalRequestDecodingError(f"{path} must be non-negative.")
    return index


def _boolean(value: object, path: str) -> bool:
    if not isinstance(value, bool):
        raise CanonicalRequestDecodingError(f"{path} must be a boolean.", diagnostic=_REQUEST_FIELDS_INVALID)
    return value


def _string(value: object, path: str) -> str:
    if not isinstance(value, str):
        raise CanonicalRequestDecodingError(f"{path} must be a string.", diagnostic=_REQUEST_FIELDS_INVALID)
    return value


def _optional_string(value: object, path: str) -> str | None:
    if value is not None and not isinstance(value, str):
        raise CanonicalRequestDecodingError(f"{path} must be a string or null.", diagnostic=_REQUEST_FIELDS_INVALID)
    return value


def _required_string(value: object, path: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise CanonicalRequestDecodingError(f"{path} must be a non-empty string.")
    return value.strip()


def _check_singleton_kind(kind: str, seen: set[str], *, path: str) -> None:
    if kind in seen:
        raise CanonicalRequestDecodingError(
            f"Duplicate singleton comparison kind at {path}: {kind}."
        )
    seen.add(kind)


@lru_cache(maxsize=1)
def _current_request_description() -> dict[str, Any]:
    return describe_canonical_request()


def _undescribed_parts(payload: object) -> list[str]:
    """Where a current-schema request leaves its description (BA-D09); older
    schemas are not described."""

    from .contract_shapes import ref, violations

    schema = payload.get("schema") if isinstance(payload, MappingABC) else None
    if type(schema) is not int or schema != CANONICAL_REQUEST_SCHEMA:
        return []
    description = _current_request_description()
    return violations(
        _as_decoded_settings(payload), ref(description["root"]), description["types"], "renderRequest"
    )


def _with_anchor_modes_read(
    payload: Mapping[str, object], read: Callable[[str, int], object]
) -> Mapping[str, object]:
    """``payload`` with each comparison's stored anchor mode replaced by
    ``read(stored, comparison_index)``."""

    comparisons = payload.get("comparisons")
    if not isinstance(comparisons, list):
        return payload
    replaced: list[object] = []
    for index, item in enumerate(comparisons):
        settings = item.get("settings") if isinstance(item, MappingABC) else None
        if not isinstance(settings, MappingABC) or not isinstance(settings.get("collinearityAnchorMode"), str):
            replaced.append(item)
            continue
        mode = read(settings["collinearityAnchorMode"], index)
        replaced.append({**item, "settings": {**settings, "collinearityAnchorMode": mode}})
    return {**payload, "comparisons": replaced}


def _as_decoded_settings(payload: object) -> object:
    """``payload`` with a retired anchor mode, which a released schema 9 writer
    could store as "one_to_one", read as "rbh" (``read_retired_anchor_mode``);
    the Web repair of the request reads it as the description's default, with
    a row."""

    if not isinstance(payload, MappingABC):
        return payload
    return _with_anchor_modes_read(
        payload, lambda mode, _index: retired_collinearity_anchor_mode_replacement(mode) or mode
    )


def request_with_current_anchor_modes(request: Mapping[str, object], path: str) -> Mapping[str, object]:
    """A stored request holding the replacement of each retired anchor mode,
    each replacement warned about (``read_retired_anchor_mode``). ``path`` names
    the request in the warning."""

    return _with_anchor_modes_read(
        request,
        lambda mode, index: read_retired_anchor_mode(
            mode, path=f"{path}.comparisons[{index}].settings.collinearityAnchorMode"
        ),
    )


class FreshProteinHitLimits(TypedDict):
    candidateLimit: int | None
    orthogroupMemberMaxHits: int | None


class FreshProteinComparisonDefaults(TypedDict):
    collinearInferOrthogroups: bool
    hitLimits: FreshProteinHitLimits


class AbsentOutput(TypedDict):
    """The sides a request draws with where its output states none."""

    legend: str
    plotTitlePosition: str


def describe_absent_circular_output() -> AbsentOutput:
    """How a Circular request without ``diagramOptions.output`` is drawn.

    Python draws it, on one record and on a multi-record canvas alike, with
    ``CircularOutputOptions()``, and a null ``plotTitlePosition`` with the
    Circular default title side. The Web's Load reads such a request with
    these sides.
    """

    default = CircularOutputOptions()
    return {
        "legend": default.legend,
        "plotTitlePosition": default.plot_title_position or CIRCULAR_DEFAULT_PLOT_TITLE_POSITION,
    }


def describe_absent_linear_output() -> AbsentOutput:
    """How a Linear request without ``diagramOptions.output`` is drawn (OV-2491).

    Python draws it with ``LinearOutputOptions()``, and a null
    ``plotTitlePosition`` with the Linear default title side. The Web's Load
    reads such a request with these sides (Owner decision R17-38); a new Web
    Linear drawing keeps its own sides and states them in what it saves.
    """

    default = LinearOutputOptions()
    return {
        "legend": default.legend,
        "plotTitlePosition": default.plot_title_position or LINEAR_DEFAULT_PLOT_TITLE_POSITION,
    }


def describe_fresh_protein_comparison() -> FreshProteinComparisonDefaults:
    """What a new protein comparison holds, from the Python options.

    The Web's fresh draft reads these. A stored request without the inference
    flag reads ``_ABSENT_PROTEIN_SETTINGS`` instead, which stays on when this
    default changes.
    """

    return {
        "collinearInferOrthogroups": _DEFAULT_LINEAR_OPTIONS.collinear_infer_orthogroups,
        "hitLimits": {
            "candidateLimit": _UNSET_LOSAT_SEARCH.losatp_max_target_seqs,
            "orthogroupMemberMaxHits": _UNSET_LOSAT_SEARCH.losatp_member_max_hits,
        },
    }


class ProteinSettingDefault(TypedDict):
    """A ``generatedProteinComparison`` setting, or one key of its value, and what ``gbdraw linear --losat losatp``
    writes for it without an option."""

    setting: str
    # The key in the setting's value (``collinearityParams``), else None.
    parameter: str | None
    cliDefault: object


def protein_setting_defaults() -> list[ProteinSettingDefault]:
    """Each setting of a LOSATP search, in ``_PROTEIN_SETTINGS_WIRE`` order and ``collinearityParams`` by its keys,
    with what the command writes without its option: the settings of the Linear option defaults with a LOSATP
    search of the search defaults. ``gbdraw.linear.describe_protein_comparison_flags`` names their options."""

    defaults = _encode_protein_settings(
        replace(_DEFAULT_LINEAR_OPTIONS, losat_search=LosatSearchOptions(program="losatp", losatp_mode="pairwise"))
    )
    rows: list[ProteinSettingDefault] = []
    for setting, _owner, _name in _PROTEIN_SETTINGS_WIRE:
        if setting == "collinearityParams":
            rows.extend(
                {"setting": setting, "parameter": parameter, "cliDefault": held}
                for parameter, held in defaults[setting]["parameters"].items()
            )
        else:
            rows.append({"setting": setting, "parameter": None, "cliDefault": stored_protein_setting(defaults, setting)})
    return rows


class RecordSourceFile(TypedDict):
    resource: str
    field: str


def describe_record_source_files() -> dict[str, list[RecordSourceFile]]:
    """The files of each record source kind, with wire names: its resource kind and source field, in resource order.

    ``_SOURCE_FILE_RESOURCES`` stays their owner; the Web reads them from the
    generated ``RECORD_SOURCE_FILES`` to build, read, and stage a record source.
    """

    return {
        _camel(kind): [{"resource": resource, "field": field} for resource, field in files]
        for kind, files in _SOURCE_FILE_RESOURCES.items()
    }


class FeatureDensityTrackWord(TypedDict):
    """One word of ``--feature_density_track``: its key and where a request track holds its value."""

    word: str
    path: list[str]
    # The value whose word is not written (``FEATURE_DENSITY_TRACK_UNWRITTEN_VALUES``), or None.
    unwritten: str | None


def describe_feature_density_track_words() -> list[FeatureDensityTrackWord]:
    """The words of ``--feature_density_track`` in the order Python writes them
    (``feature_density_track_words``), each with the path of its value in a request's
    ``featureDensityTracks`` entry (wire names) and the value it is not written with. The Web's Source recipe
    writes a track's words from it."""

    return [
        {
            "word": field,
            "path": [_camel(attribute) for attribute in FEATURE_DENSITY_TRACK_FIELD_ATTRIBUTES[field]],
            "unwritten": FEATURE_DENSITY_TRACK_UNWRITTEN_VALUES.get(field),
        }
        for field in FEATURE_DENSITY_TRACK_FIELDS
    ]


def describe_legacy_request_tables() -> dict[str, Any]:
    """The tables of the request schemas 1-2 reading, with wire names.

    The Web lift of a stored schema 1 or 2 request into schema 5
    (``gbdraw/web/js/services/legacy-render-request.js``) reads them from the
    generated ``LEGACY_REQUEST_TABLES``; this module's tables stay their owner.
    """

    paralog_key = next(
        key
        for key, _owner, name in _PROTEIN_SETTINGS_WIRE
        if name == "collinear_max_paralog_links_per_orthogroup"
    )
    sparse_paths = {path for overrides in _LEGACY_SPARSE_CONFIG_OVERRIDES.values() for path in overrides}
    return {
        "comparisonDefaults": {
            _option_wire_key(name): value
            for name, value in _LEGACY_SPARSE_COMPARISON_DEFAULTS.items()
        },
        "featureTypes": list(LEGACY_FEATURE_TYPES),
        "featureShapes": dict(LEGACY_FEATURE_SHAPES),
        "multiRecordSizeModeRenames": dict(LEGACY_MULTI_RECORD_SIZE_MODE_RENAMES),
        # The slot parameter the decoder reads a slot spacing from (A8, N3).
        "privateSpacingParam": _LEGACY_SPACING_PARAM,
        "configOverrides": {
            mode: dict(overrides)
            for mode, overrides in _LEGACY_SPARSE_CONFIG_OVERRIDES.items()
        },
        "configOverrideRenames": dict(_LEGACY_CONFIG_OVERRIDE_KEYS),
        "linearConfigOverrideValues": {
            name: dict(values)
            for name, values in _LEGACY_LINEAR_CONFIG_OVERRIDE_VALUES.items()
        },
        # The canonical paths of the flat names the lift reads: the Linear
        # values above, a comparison height (B17, Web only), and the flat
        # names of the sparse config defaults (a default yields to them).
        "configOverridePaths": {
            name: list(paths)
            for name, paths in _LEGACY_FLAT_CONFIG_OVERRIDE_PATHS.items()
            if name in (*_LEGACY_LINEAR_CONFIG_OVERRIDE_VALUES, "comparison_height")
            or sparse_paths.intersection(paths)
        },
        # What replaces an invalid comparison height of a stored full config
        # (B17): the packaged default.
        "comparisonHeightDefault": load_config_toml("gbdraw.data", "config.toml")["canvas"]["linear"][
            "comparison_height"
        ],
        "diagramOptionRenames": dict(_LEGACY_FEATURE_VISIBILITY_RENAMES),
        "collinearityStandardParameters": [
            _camel(item.name) for item in fields(_LegacyStandardCollinearityPayload)
        ],
        "collinearityStandardFields": {
            _camel(standard): _camel(lossless)
            for standard, lossless in _LEGACY_STANDARD_COLLINEARITY_FIELDS.items()
        },
        "collinearityMergeOrientation": _LEGACY_STANDARD_MERGE_ORIENTATION,
        "collinearityStandardParalogLinks": _camel("max_paralog_links_per_orthogroup"),
        "paralogLinksSetting": paralog_key,
        "paralogLinksDefault": _LEGACY_PARALOG_LINKS_DEFAULT,
    }


def _option_decoder_refuses_null(name: str, mode: Literal["circular", "linear"]) -> bool:
    """Whether the current schema's decoder refuses null for the diagram option ``name`` in ``mode``."""

    try:
        _decode_option_value(
            name, None, mode=mode, schema=CANONICAL_REQUEST_SCHEMA, resource_paths={}, resource_names={}
        )
    except CanonicalRequestDecodingError:
        return True
    return False


def _describe_feature_density(data: Callable[..., Shape], of: Callable[[object], Shape], color: Shape) -> None:
    """Describe a feature query and a density track with ``data``, bounding the fields their ``__post_init__`` bounds.

    A type and an id hold a non-space character, lengths are whole bases, and a window and step are above zero;
    A track's color is a hex of 3 or 6 digits or a color name, as an annotation's; ``_decode_feature_density_tracks``
    reads every key.
    """

    from .contract_shapes import bounded, nullable

    query_hints = _class_type_hints(FeatureQuery)
    density_hints = _class_type_hints(FeatureDensityTrack)
    data(FeatureQuery, replace={
        "feature_type": bounded(of(query_hints["feature_type"]), pattern=r"\S"),
        **{name: bounded(of(query_hints[name]), minimum=0) for name in ("min_length", "max_length")},
    })
    data(FeatureDensityTrack, replace={
        "id": bounded(of(density_hints["id"]), pattern=r"\S"),
        "color": nullable(color),
        **{name: bounded(of(density_hints[name]), exclusiveMinimum=0) for name in ("window", "step")},
    })


def describe_canonical_request() -> dict[str, Any]:
    """Describe the JSON of a current-schema request as neutral data.

    Returns ``{"root": name, "types": {name: shape}}`` with the shapes of
    :mod:`gbdraw.contract_shapes`. Each object comes from the dataclass whose
    fields the encoder writes, and from the tables the encoder and the decoder
    route option fields with; an object with no dataclass names its encoder.
    Old schemas are not described.
    """

    from .contract_shapes import (
        INTEGER, NULL, NUMBER, STRING, UNKNOWN, array, bounded, literal, non_null, nullable, obj, record, ref, shape_of_hint, shape_violations, tuple_of,
        union,
    )
    from .mode_profiles import DINUCLEOTIDE_PATTERN
    from .annotations.models import BLANK_TEXT_PATTERN, COLOR_NAME_TEXT_PATTERN, HEX_COLOR_TEXT_PATTERN
    from .session_resources import SessionResourceTable

    types_: dict[str, Shape] = {}

    def named(name: str, shape: Shape) -> Shape:
        types_[f"Canonical{name}"] = shape
        return ref(f"Canonical{name}")

    def kinds(
        name: str, suffix: str, variants: Mapping[str, Mapping[str, Shape]],
        optional: Mapping[str, Sequence[str]] | None = None,
    ) -> Shape:
        """An object tagged by ``kind``; each variant is named ``<Kind><suffix>``; ``optional`` names a variant's
        optional fields."""

        return named(name, union(*(
            named(
                kind[0].upper() + kind[1:] + ("" if kind.endswith(suffix) else suffix),
                obj({"kind": literal(kind), **variant}, optional=(optional or {}).get(kind, ())),
            )
            for kind, variant in variants.items()
        )))

    # _table_ref and _file_ref.
    table_ref = named("TableRef", obj({"resourceId": STRING, "representation": literal("canonicalTsv")}))
    file_ref = named("FileRef", obj({"resourceId": STRING, "representation": literal("file")}))
    # _encode_selector.
    selector = kinds("RecordSelector", "Selector", {"recordId": {"value": STRING}, "recordIndex": {"index": INTEGER}})

    # The shape of a class the encoder writes its own way, by class.
    wire: dict[object, Shape] = {
        DataFrame: table_ref,
        RecordSelector: selector,
        # asdict(GbdrawConfig) or a caller's mapping; the decoder migrates it.
        GbdrawConfig: record(UNKNOWN),
    }

    def of(hint: object) -> Shape:
        return shape_of_hint(hint, wire.get)

    def resource(hint: object) -> Shape:
        """A path or a table that the encoder writes as a resource reference."""

        return shape_of_hint(hint, lambda item: file_ref if item in {str, Path} else wire.get(item))

    def data(
        cls: type,
        name: str | None = None,
        *,
        files: frozenset[str] = frozenset(),
        replace: Mapping[str, Shape] | None = None,
        extra: Mapping[str, Shape] | None = None,
        kind: str | None = None,
        defaults: Mapping[str, object] | None = None,
        optional: frozenset[str] = frozenset(),
        unwritten: frozenset[str] = frozenset(),
    ) -> Shape:
        """The object the encoder writes for a dataclass: one camelCase key per field.

        ``files`` are the fields written as resource references, ``replace`` the fields the encoder writes its own
        way, ``extra`` the keys it adds, ``kind`` the tag it adds, ``defaults`` the values a repair of a stored
        request puts at a field (the encoder's form of the default), ``optional`` the fields written when set, and
        ``unwritten`` the fields it never writes.
        """

        hints = _class_type_hints(cls)
        members: dict[str, Shape] = {"kind": literal(kind)} if kind is not None else {}
        for item in fields(cls):
            if item.name in unwritten:
                continue
            members[_camel(item.name)] = (replace or {}).get(item.name) or (
                resource if item.name in files else of
            )(hints[item.name])
        shape = obj({**members, **(extra or {})}, optional=sorted(map(_camel, optional)), defaults=defaults)
        wire[cls] = named(name or cls.__name__, shape)
        return wire[cls]

    # _encode_record: RecordInput; _SOURCE_FILE_RESOURCES names each source's resources.
    source = kinds("RecordSource", "RecordSource", {
        _camel(kind): {field: STRING for _resource_kind, field in resource_fields}
        for kind, resource_fields in _SOURCE_FILE_RESOURCES.items()
    })
    # The value domains the owners check beyond the kind: a field's bounds sit
    # beside the class it belongs to, each named with its owner's check.
    def bound(cls: type, name: str, **bounds: object) -> Shape:
        return bounded(of(_class_type_hints(cls)[name]), **bounds)

    # RecordDisplayOptions.__post_init__: a positive integer.
    data(RecordDisplayOptions, replace={"start_coordinate": bound(RecordDisplayOptions, "start_coordinate", minimum=1)})
    # _encode_record: every presentation value is the writer's default when unset.
    data(RecordPresentation, defaults={
        _camel(item.name): getattr(RecordPresentation(), item.name) for item in fields(RecordPresentation)
    })
    # _encode_window: RecordWindow.__post_init__ checks positive coordinates and columns.
    data(RecordWindow, replace={
        "start": bound(RecordWindow, "start", minimum=1),
        "end": bound(RecordWindow, "end", minimum=1),
        "column": bound(RecordWindow, "column", minimum=1),
    })
    # A request has a record (validate_render_request); RecordInput.__post_init__
    # refuses a blank record key.
    records = bounded(array(data(RecordInput, "Record", replace={
        "source": source,
        "record_key": bounded(STRING, pattern=r"\S"),  # written as given or as record-<n>
        # _encode_record writes them only when the record's resource leaves records of its file out.
        "source_record_ids": bounded(array(bounded(STRING, pattern=r".")), minItems=1),
    }, defaults={
        "display": _encode_record_display(RecordDisplayOptions()),
        "presentation": _encode_record_presentation(RecordPresentation()),
        "cardinality": RecordInput.__dataclass_fields__["cardinality"].default.value,
        "windows": [],
    }, optional=frozenset({"source_record_ids"}))), minItems=1)

    # _encode_output: output_directory is the caller's, overwrite is read and ignored.
    output_hints = _class_type_hints(RenderOutputRequest)
    output = named("RequestOutput", obj({
        "prefix": of(output_hints["output_prefix"]),
        "formats": bounded(array(STRING), minItems=1),  # RenderOutputRequest.__post_init__
        "overwrite": of(output_hints["overwrite"]),
        "interactiveMetadataPolicy": of(output_hints["interactive_metadata_policy"]),
    }))

    # _encode_layout: an empty object when the request has no layout.
    empty = named("EmptyLayout", obj({}))
    data(AlignmentAnchorIdentity)
    data(AlignmentRecordDecision)
    # SimilarityAlignmentPlan.__post_init__ refuses every other schema.
    data(SimilarityAlignmentPlan, replace={
        "schema": literal(SIMILARITY_ALIGNMENT_PLAN_SCHEMA),
        "records": bound(SimilarityAlignmentPlan, "records", minItems=1),
    })
    data(LinearRecordTranslation)
    layouts = {
        # CircularMultiRecordOptions.__post_init__: radius ratio in (0, 1], gaps >= 0, one-circle gap ``ONE_CIRCLE_GAP_DEGREES_RANGE``.
        "circular": union(empty, data(CircularMultiRecordOptions, "CircularLayout", optional=ONE_CIRCLE_LAYOUT_OPTIONS, replace={
            "multi_record_min_radius_ratio": bound(CircularMultiRecordOptions, "multi_record_min_radius_ratio", exclusiveMinimum=0, maximum=1),
            "multi_record_column_gap_ratio": bound(CircularMultiRecordOptions, "multi_record_column_gap_ratio", minimum=0),
            "multi_record_row_gap_ratio": bound(CircularMultiRecordOptions, "multi_record_row_gap_ratio", minimum=0),
            "one_circle_gap_degrees": bound(CircularMultiRecordOptions, "one_circle_gap_degrees", minimum=ONE_CIRCLE_GAP_DEGREES_RANGE[0], maximum=ONE_CIRCLE_GAP_DEGREES_RANGE[1]),
            "one_circle_min_length": bound(CircularMultiRecordOptions, "one_circle_min_length", minimum=0),
        }, defaults={
            _camel(item.name): getattr(CircularMultiRecordOptions(), item.name)
            for item in fields(CircularMultiRecordOptions) if item.name != "multi_record_positions"
        })),
        "linear": union(empty, data(LinearMultiRecordOptions, "LinearLayout", extra={
            "similarityAlignment": nullable(wire[SimilarityAlignmentPlan]),
        }, defaults={
            "recordGapPx": LinearMultiRecordOptions().record_gap_px,
            "recordTranslations": list(LinearMultiRecordOptions().record_translations),
            "similarityAlignment": None,
        })),
    }

    # _encode_diagram_options and _encode_option_value.
    data(ColorOptions, files=frozenset({"color_table_file", "default_colors_file"}))
    # annotations.models._color: a hex of 3 or 6 digits or a color name in any
    # case, with outer spaces; an unset fill is null or a blank text.
    color = named("AnnotationColor", union(
        bounded(STRING, pattern=HEX_COLOR_TEXT_PATTERN), bounded(STRING, pattern=COLOR_NAME_TEXT_PATTERN),
    ))
    hatch_default, style_default = HatchStyle(), RegionAnnotationStyle()
    data(HatchStyle, replace={"color": color}, defaults={"color": hatch_default.color})
    fraction = bounded(NUMBER, minimum=0, maximum=1)  # a query position (AnnotationGradient.__post_init__)
    gradient = data(AnnotationGradient, optional=frozenset({"query_start", "query_end"}), replace={
        "start_color": color, "end_color": color, "query_start": fraction, "query_end": fraction,
    })
    data(RegionAnnotationStyle, optional=frozenset({"gradient"}), replace={  # RegionAnnotationStyle.__post_init__
        "fill_opacity": bound(RegionAnnotationStyle, "fill_opacity", minimum=0, maximum=1),
        "stroke": color, "label_color": color, "gradient": nullable(gradient),
        "fill": union(color, bounded(STRING, pattern=BLANK_TEXT_PATTERN), NULL),
    }, defaults={"stroke": style_default.stroke, "labelColor": style_default.label_color, "fill": style_default.fill})
    data(FeatureSelector)
    # A Web writer wrote a fraction at lane, start and end (OV-630, BA-OD74); the decoder reads its integer part.
    # CoordinateSpan.__post_init__: 1-based.
    data(CoordinateSpan, kind="coordinateSpan", replace={"start": bounded(NUMBER, minimum=1), "end": bounded(NUMBER, minimum=1)})
    # FeatureSpan.__post_init__: at least one selector.
    data(FeatureSpan, kind="featureSpan", replace={"selectors": bound(FeatureSpan, "selectors", minItems=1)})
    data(FeatureIdentitySpan, kind="featureIdentity")
    data(RegionAnnotation, replace={"lane": nullable(NUMBER)}, optional=frozenset({"strand"}))
    data(AnnotationSet, optional=frozenset({"keep_highlight_overlay"}))
    data(AnnotationOptions, files=frozenset({"table_file"}))
    scalar = data(ScalarSpec)
    # CircularRequestTrackOptions.__post_init__ reads each gap with parse_optional_pixel (gbdraw.tracks.circular):
    # pixels, zero allowed.
    data(CircularTrackSlot, kind="circularTrackSlot", replace={
        name: bound(CircularTrackSlot, name, minimum=0) for name in ("inner_gap_px", "outer_gap_px")
    })
    # A Linear slot's height and spacing are pixels (gbdraw.tracks.linear._validate_px_scalar).
    pixels = nullable(named("LinearScalarSpec", obj(
        {**types_[scalar["name"]]["fields"], "unit": literal("px")}
    )))
    data(LinearTrackSlot, kind="linearTrackSlot", replace={"height": pixels, "spacing": pixels})
    data(FeatureOverride)  # FeatureOverride.to_mapping
    target_hints = _class_type_hints(FeaturePlacementTarget)
    placement_hints = _class_type_hints(FeaturePlacementOverride)
    modes: dict[Literal["circular", "linear"], tuple[type, type, type]] = {
        "circular": (CircularDiagramOptions, CircularRequestTrackOptions, CircularOutputOptions),
        "linear": (LinearDiagramOptions, LinearRequestTrackOptions, LinearOutputOptions),
    }
    option_files = (
        _TABLE_FIELDS | _FILE_FIELDS | _TABLE_SEQUENCE_FIELDS | _FILE_SEQUENCE_FIELDS
        | _FILE_LIST_SEQUENCE_FIELDS
    )
    # The decoder also reads the depth inputs of older writers (the writer
    # stores every depth input as depthTracks).
    unwritten = (
        _COMPARISON_FIELDS | _PLACEMENT_INPUT_FIELDS | _RING_SEARCH_FIELDS | _DEPTH_COMPATIBILITY_FIELDS
        | _TABLE_PATH_FIELDS | _PLANNER_ONLY_FIELDS
    )

    def option(name: str, hint: object, mode: Literal["circular", "linear"]) -> Shape:
        """The hint's shape, without null where the option's decoder refuses null."""

        shape = (resource if name in option_files else of)(hint)
        return non_null(shape) if _option_decoder_refuses_null(name, mode) else shape

    _describe_feature_density(data, of, color)
    diagram_options: dict[str, Shape] = {}
    for mode, (options_class, track_class, output_class) in modes.items():
        title = mode.capitalize()
        # A depth track has a height only in a Linear diagram
        # (CircularDiagramOptions.__post_init__).
        # DepthTrackInput.__post_init__: at least one source, and positive numbers.
        depth_hints = _class_type_hints(DepthTrackInput)
        # _encode_depth_tracks writes a series setting only when it differs from its default, which a reader takes
        # for one the request leaves out (the Web's series controls show it), ``format`` as stated, and no file
        # names: a reader is given each resource's name (resource_names), the name the track read each file by.
        data(DepthTrackInput, f"{title}DepthTrack", files=frozenset({"source"}), optional=frozenset(DEPTH_TRACK_SERIES_FIELDS), unwritten=frozenset({"file_names"}), defaults={
            _camel(name): default for name, default in _DEPTH_TRACK_SERIES_DEFAULTS.items()
        }, replace={
            "source": bounded(resource(depth_hints["source"]), minItems=1),
            **{name: bounded(of(depth_hints[name]), exclusiveMinimum=0) for name in DEPTH_TRACK_POSITIVE_FIELDS},
            **({"height": NULL} if mode == "circular" else {}),
        })
        # FeaturePlacementOverride.from_mapping: a lane has a level and a side
        # of its mode (FeaturePlacementTarget.validate_mode), main neither.
        wire[FeaturePlacementOverride] = named(f"{title}FeaturePlacement", obj({
            "recordKey": of(placement_hints["record_key"]),
            "biologicalFeatureId": of(placement_hints["biological_feature_id"]),
            "placement": union(obj({"kind": literal("main")}), obj({
                "kind": literal("lane"),
                "side": literal(*_LANE_SIDES[mode]),
                # FeaturePlacementTarget: level 1 only.
                "level": bounded(non_null(of(target_hints["level"])), minimum=1, maximum=1),
            })),
        }))
        # _encode_tracks writes the track fields of both modes, the other mode's as null.
        # _validate_track_configuration: a Linear slot list holds a slot.
        track_hints = _class_type_hints(track_class)
        track_bounds: dict[str, dict[str, object]] = {"linear_track_slots": {"minItems": 1}}
        wire[track_class] = named(f"{title}TrackOptions", obj({
            _camel(item.name): (
                bounded(of(track_hints[item.name]), **track_bounds[item.name])
                if item.name in track_bounds else of(track_hints[item.name])
            ) if owner is track_class else NULL
            for _options, owner, _output in modes.values()
            for item in fields(owner)
        }))
        data(output_class)
        hints = {**_class_type_hints(options_class), **_OPTION_WIRE_HINTS}
        members: dict[str, Shape] = {
            "featurePlacements": array(wire[FeaturePlacementOverride]),
            "featureOverrides": array(wire[FeatureOverride]),
        }
        required = sorted(members)
        # The diagram options' own checks: depth tracks hold a track, and a
        # dinucleotide is two bases (validate_dinucleotide).
        option_bounds: dict[str, dict[str, object]] = {
            "depth_tracks": {"minItems": 1}, "dinucleotide": {"pattern": DINUCLEOTIDE_PATTERN},
        }
        for item in fields(options_class):
            if item.name not in unwritten:
                members[_option_wire_key(item.name)] = bounded(
                    option(item.name, hints[item.name], mode), **option_bounds.get(item.name, {})
                )
        # A shared option of the other mode is accepted at its default only.
        for name, default in _SHARED_OPTION_WRONG_MODE_DEFAULTS[mode].items():
            members.setdefault(_option_wire_key(name), literal(default))
        # The decoder leaves an absent option at the dataclass default; the
        # default is written as the encoder writes it, and None is "unset".
        defaults = _DEFAULT_CIRCULAR_OPTIONS if mode == "circular" else _DEFAULT_LINEAR_OPTIONS
        diagram_options[mode] = named(f"{title}DiagramOptions", obj(
            members, optional=sorted(set(members) - set(required)), defaults={
                # _encode_diagram_options writes no row as the empty list.
                **{name: [] for name in required},
                **{
                    _option_wire_key(item.name): _encode_option_value(
                        item.name, getattr(defaults, item.name), resources=SessionResourceTable().request()
                    )
                    for item in fields(options_class)
                    if item.name not in unwritten and getattr(defaults, item.name) is not None
                },
            },
        ))

    # _encode_comparisons; _PROTEIN_SETTINGS_WIRE names each setting's typed owner.
    wire[LosslessCollinearityParameters] = named("CollinearityParameters", obj({
        "kind": literal("lossless"),
        "parameters": data(LosslessCollinearityParameters, replace={
            # Released schema 9 writers stored "either" (the Web default),
            # which every reader reads as "strand" (OV-2301); writers write
            # only the typed names.
            "merge_orientation": literal(
                *COLLINEARITY_MERGE_ORIENTATIONS,
                *COLLINEARITY_MERGE_ORIENTATION_SPELLINGS["aliases"],
                spellings=COLLINEARITY_MERGE_ORIENTATION_SPELLINGS,
            ),
        }),
    }))
    setting_hints = {
        "options": _class_type_hints(LinearDiagramOptions),
        "search": _class_type_hints(LosatSearchOptions),
        "runtime": _class_type_hints(LosatRuntimeOptions),
    }
    # LinearDiagramOptions.__post_init__ normalizes these settings, so the
    # encoder writes one of the names their normalizers check. The decoder
    # reads other spellings of a name as well (OV-651).
    # The description names the other spellings they read, which a reader of a
    # stored request reads as the name.
    setting_names: dict[str, Shape] = {
        "collinearity_unit_mode": literal(*_COLLINEARITY_UNIT_MODES, spellings=COLLINEARITY_UNIT_MODE_SPELLINGS),
        "collinearity_anchor_mode": literal(
            *COLLINEARITY_ANCHOR_MODES, spellings=COLLINEARITY_ANCHOR_MODE_SPELLINGS
        ),
        "collinearity_search_scope": literal(
            *COLLINEARITY_SEARCH_SCOPES, spellings=COLLINEARITY_SEARCH_SCOPE_SPELLINGS
        ),
        "collinearity_color_mode": literal(*COLLINEARITY_COLOR_MODES, spellings=COLLINEARITY_COLOR_MODE_SPELLINGS),
        "orthogroup_membership_mode": literal(
            *ORTHOGROUP_MEMBERSHIP_MODES, spellings=ORTHOGROUP_MEMBERSHIP_MODE_SPELLINGS
        ),
    }
    pair = {"queryRecordIndex": INTEGER, "subjectRecordIndex": INTEGER}
    comparison = kinds("Comparison", "Comparison", {
        # _encode_comparisons: the name of the file the user gave, null for a table gbdraw made (absent in a
        # request written before it; stored_comparison_name).
        "nucleotideBlast": {"resourceId": STRING, **pair, "sourceName": nullable(STRING)},
        # A table bound to features that holds no protein matches (OV-3574); absent, it holds protein matches.
        "precomputedProteinComparison": {
            "resourceId": STRING, "encoding": literal("canonicalTsv"), **pair, "proteinMatches": literal(False),
        },
        "orthogroupResult": {"resourceId": STRING, "encoding": literal("canonicalJson")},
        "collinearityResult": {
            "resourceId": STRING,
            "encoding": literal("canonicalJson"),
            "valueKind": literal("result", "blocks"),
        },
        "generatedProteinComparison": {
            "mode": literal(*LOSATP_MODE_WIRE.values()),
            "pairs": array(obj(pair)),
            "settings": named("ProteinComparisonSettings", obj(
                {
                    key: setting_names[name] if name in setting_names else of(setting_hints[owner][name])
                    for key, owner, name in _PROTEIN_SETTINGS_WIRE
                },
                optional=sorted(_OPTIONAL_PROTEIN_SETTINGS),
                # A stored retired anchor mode reads as its replacement. Unset
                # collinearity parameters read as what the encoder writes for them.
                defaults={
                    **{key: _absent_protein_setting(key) for key in _OPTIONAL_PROTEIN_SETTINGS},
                    "collinearityAnchorMode": RETIRED_COLLINEARITY_ANCHOR_MODES["one_to_one"],
                    "collinearityParams": _encode_pipeline_value(
                        "collinearityParams", "collinearity_params", None
                    ),
                },
            )),
        },
    }, optional={"nucleotideBlast": ("sourceName",), "precomputedProteinComparison": ("proteinMatches",)})

    # _encode_canonical_request and decode_canonical_request.
    # A CircularDiagramRequest resolves its grouping; a CircularBatchRequest is "batch".
    grouping = union(
        non_null(of(_class_type_hints(CircularDiagramRequest)["grouping"])), literal("batch")
    )
    requests = []
    for mode in modes:
        top = {
            "schema": literal(CANONICAL_REQUEST_SCHEMA),
            "mode": literal(mode),
            "grouping": grouping if mode == "circular" else literal("single"),
            "records": records,
            "diagramOptions": diagram_options[mode],
            "layout": layouts[mode],
            # A Circular request has no comparison item.
            "comparisons": array(comparison) if mode == "linear" else tuple_of(),
            # A Circular batch has one output per record.
            "output": bounded(union(output, array(output)), minItems=1) if mode == "circular" else output,
        }
        if set(top) != _TOP_LEVEL_FIELDS_V5:
            raise RuntimeError("The request description and _TOP_LEVEL_FIELDS_V5 differ.")
        # What a repair of a stored request puts at a part it cannot read:
        # what the encoder writes for the default options and output.
        options_class = modes[mode][0]
        requests.append(named(f"{mode.capitalize()}RenderRequest", obj(top, defaults={
            "diagramOptions": _encode_diagram_options(
                options_class(), record_count=1, resources=SessionResourceTable().request(), file_names={}
            ),
            "output": _encode_output(RenderOutputRequest()),
        })))
    named("RenderRequest", union(*requests))
    # A required field that holds null takes null where its stored value cannot be read, unless its shape names
    # another default: the encoder writes null for an unset value (OV-777). Null is no empty form where another value decides whether it may be null: a
    # decision's anchor and the anchor's identity (AlignmentRecordDecision.__post_init__; the plan finds its
    # reference by the identity), a slot list an axis index names (_validate_track_configuration), the edits of a
    # feature override (FeatureOverride: at least one edit), and the qualifier a feature query's value searches
    # (FeatureQuery.__post_init__).
    null_decided_elsewhere = {
        "CanonicalAlignmentRecordDecision": {"anchor"},
        "CanonicalAlignmentAnchorIdentity": {"sourceFeatureIndex", "stableFeatureSvgId"},
        "CanonicalCircularTrackOptions": {"circularTrackSlots"},
        "CanonicalLinearTrackOptions": {"linearTrackSlots"},
        "CanonicalFeatureOverride": {"featureVisibility", "labelText", "labelVisibility"},
        "CanonicalFeatureQuery": {"qualifier"},
    }
    for name, shape in types_.items():
        if shape["kind"] == "object":
            nullable_fields = {
                key: None
                for key, field in shape["fields"].items()
                if key not in shape["optional"] and key not in null_decided_elsewhere.get(name, set())
                and field != UNKNOWN and not shape_violations(None, field, types_, key)
            }
            shape_defaults = {**nullable_fields, **shape.get("defaults", {})}
            if shape_defaults:
                shape["defaults"] = dict(sorted(shape_defaults.items()))
    # Only a default that fits its field is described.
    for shape in types_.values():
        if shape["kind"] == "object" and "defaults" in shape:
            shape["defaults"] = {
                key: value
                for key, value in shape["defaults"].items()
                if not shape_violations(value, shape["fields"][key], types_, key)
            }
            if not shape["defaults"]:
                del shape["defaults"]
    return {"root": "CanonicalRenderRequest", "types": types_}


__all__ = [
    "decode_record_source",
    "StoredRecordWindow",
    "legacy_region_span",
    "stored_record_windows",
    "released_ring_genome_files",
    "decode_record_selector",
    "encode_annotation_set",
    "CANONICAL_REQUEST_SCHEMA",
    "SUPPORTED_CANONICAL_REQUEST_SCHEMAS",
    "UNKNOWN_FIELD_POLICY",
    "CanonicalRequestCodecError",
    "CanonicalRequestDecodingError",
    "CanonicalRequestEncodingError",
    "CanonicalRequestResource",
    "EncodedCanonicalRequest",
    "EncodedRecordTranslation",
    "decode_canonical_typed_resource",
    "decode_canonical_request",
    "describe_canonical_request",
    "describe_canonical_typed_resources",
    "describe_fresh_protein_comparison",
    "describe_legacy_request_tables",
    "describe_record_source_files",
    "encode_canonical_table",
    "encode_canonical_typed_resource",
    "encode_canonical_request",
    "canonical_depth_tracks",
    "encode_record_translations",
    "migrate_flat_config_overrides",
    "migrate_legacy_full_config",
    "request_file_names",
    "with_automatic_scale_interval",
    "with_stored_font_sizes_as_auto",
]
