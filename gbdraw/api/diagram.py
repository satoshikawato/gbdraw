"""Typed diagram builders and their internal assembly helpers.

The public builders create diagrams from already-parsed in-memory records without
going through CLI argument parsing. Lower-level assembler functions remain private
engine boundaries used by those builders.

The functions here return an `svgwrite.Drawing` (SVG canvas). Saving/conversion is
handled separately by `gbdraw.api.save_figure_to` or `gbdraw.api.render_to_bytes`.
"""

from __future__ import annotations

import copy
import logging
import math
import re
import warnings
from collections import Counter
from collections.abc import Callable, Collection, Iterator
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Literal, Mapping, NamedTuple, Sequence, TypeAlias, TypeVar, cast, overload

from Bio.SeqRecord import SeqRecord
from pandas import DataFrame
from svgwrite import Drawing
from svgwrite.base import BaseElement

from gbdraw.analysis.collinearity import (
    CollinearityAnchorMode,
    CollinearityBlock,
    CollinearityColorMode,
    CollinearityResult,
    CollinearitySearchScope,
    LosslessCollinearityParameters,
    build_orthogroup_collinearity_blocks,
    RecordExtent,
    convert_collinearity_blocks_to_comparisons,
    convert_collinearity_blocks_to_pair_comparisons,
    empty_collinearity_comparison,
    normalize_collinearity_anchor_mode,
    normalize_collinearity_color_mode,
    normalize_collinearity_search_scope,
)
from gbdraw.analysis.collinearity_units import CollinearityUnitMode
from gbdraw.analysis.conservation import (
    ConservationLegendSource,
    ConservationLoadResult,
    ConservationReferenceMode,
    ConservationTrack,
    DrawnConservationRing,
    conservation_legend_sources,
    load_conservation_sources,
    named_conservation_rings,
    normalize_conservation_reference,
    read_conservation_inputs,
    normalize_conservation_tracks_for_record,
    resolve_drawn_conservation_rings,
)
from gbdraw.analysis.depth import check_depth_range, depth_df as build_depth_df
from gbdraw.analysis.depth_tracks import (
    DepthTrackData,
    DepthTrackSpec,
    ResolvedDepthTracks,
    build_depth_track_dataframes,
    depth_track_cells,
    depth_track_count,
    depth_track_indices,
    freeze_depth_tracks,
    index_depth_track_row,
    representative_depth_tracks,
    thaw_depth_tracks,
)
from gbdraw.analysis.depth_tracks import (
    depth_track_heights as _depth_track_heights_from_specs,
)
from gbdraw.analysis.protein_colinearity import (
    LosatpCacheManager,
    LosatpCacheState,
    OrthogroupGraphResult,
    OrthogroupMembershipMode,
    OrthogroupResult,
    ProteinBlastpMode,
    ProteinBlastpResult,
    ProteinExtractionResult,
    build_pairwise_protein_blastp_comparisons,
    build_rbh_orthogroup_protein_blastp_comparisons,
    normalize_orthogroup_membership_mode,
)
from gbdraw.analysis.protein_hsp_bands import LosatpMatchExtent
from gbdraw.analysis.skew import shared_deviation_spreads, skew_df
from gbdraw.annotations import (
    ResolvedAnnotationBundle,
    annotation_track_params_from_mapping,
    read_annotation_options,
    resolve_annotations,
)
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.record_planning import ComparisonRecordBinding, decide_linear_wrap
from gbdraw.api.options import (
    CIRCULAR_DEFAULT_PLOT_TITLE_POSITION,
    LINEAR_DEFAULT_PLOT_TITLE_POSITION,
    AnnotationOptions,
    CircularDiagramOptions,
    CircularMultiRecordOptions,
    ColorOptions,
    LinearDiagramOptions,
    LinearMultiRecordOptions,
    LinearRecordTranslation,
    LosatRuntimeOptions,
    LOSATP_MODE_WIRE,
    LOSATP_NO_SEARCH_MODE,
    LosatSearchOptions,
    drawn_on_one_circle,
    losatp_analysis_mode,
    resolve_circular_diagram_options,
    resolve_linear_diagram_options,
)
from gbdraw.auto_sizes import (
    circle_sliding_window,
    depth_sliding_window,
    determine_length_parameter,
    feature_density_windows,
    one_circle_track_ratio_factors,
    record_sliding_windows,
)
from gbdraw.canvas import CircularCanvasConfigurator, LinearCanvasConfigurator
from gbdraw.comparisons.losat_runtime import AUTOMATIC_LOSAT_BIN, LosatCacheWrite
from gbdraw.comparisons.losat_jobs import losatp_job_specs
from gbdraw.config.models import (
    CircularRenderProfile,
    GbdrawConfig,
    LinearRenderProfile,
    RenderProfile,
)
from gbdraw.config.models.labels import LabelsFilteringConfig
from gbdraw.config.models.objects import (
    normalize_pairwise_match_style,
)
from gbdraw.config.models.canvas import LINEAR_SEQUENCE_WIDTH_PATH
from gbdraw.config.modify import with_config_overrides, with_fit_row_overrides
from gbdraw.configurators import (
    BlastMatchConfigurator,
    DepthConfigurator,
    FeatureDrawingConfigurator,
    GcContentConfigurator,
    GcSkewConfigurator,
    LegendDrawingConfigurator,
)
from gbdraw.configurators.bundle import DiagramConfigurators
from gbdraw.configurators.legend import LegendMeasurement, measure_legend
from gbdraw.core.figure_length import RequestedFigureSize
from gbdraw.core.fonts import resolve_font_family
from gbdraw.core.numeric import compensated_sum
from gbdraw.core.sequence import create_dict_for_sequence_lengths
from gbdraw.diagrams.circular.assemble import (
    CircularAnnotationMeasures,
    CircularAssemblyResult,
    _assemble_circular_diagram_result,
    circular_legend_slot_sources,
    circular_legend_table,
    circular_track_slot_geometry,
    kept_annotation_measures,
    plan_circular_annotation_slots,
)
from gbdraw.diagrams.circular.parts import (
    CircularCircleUnit,
    CircularDefinitionFont,
    CircularOneCircle,
    CircularPresentationInputs,
    CircularRecordData,
    CircularTrackInputs,
)
from gbdraw.diagrams.circular.radial_layout import track_layout_reason
from gbdraw.diagrams.linear import assemble_linear_diagram
from gbdraw.diagrams.linear.parts import (
    LinearAlignmentInputs,
    LinearComparisonInputs,
    LinearRecordInputs,
    LinearTrackInputs,
)
from gbdraw.exceptions import LabelLayoutError, LabelsDoNotFitError, ValidationError
from gbdraw.features.colors import build_default_color_map, build_specific_color_rules, is_type_color_value
from gbdraw.features.placement import ResolvedRecordFeatureInputs, feature_parts
from gbdraw.features.visibility import (
    compile_feature_visibility_rules,
    read_feature_visibility_file,
)
from gbdraw.io.colors import (
    COLOR_TABLE_COLOR_FORMS,
    check_default_colors,
    check_user_color,
    is_color_table_color,
    browser_color_spelling,
    merge_default_colors,
    named_color_hex,
    read_default_color_overrides,
    read_color_table,
)
from gbdraw.labels.circular import PACKED_SKIPS, DrawnLabelPass
from gbdraw.labels.circular_types import PackerSkip
from gbdraw.labels.circular_capacity import label_capacity_unchecked
from gbdraw.labels.circular_fit import (
    CircularLabelFitSearch,
    CircularLabelLayout,
    check_circular_label_fit,
    circular_label_outcome,
    font_grid,
    labels_not_placed,
)
from gbdraw.labels.filtering import (
    DERIVED_LABEL_FILTERING_KEYS,
    label_filter_maps,
    read_filter_list_file,
    read_label_override_file,
    read_qualifier_priority_file,
)
from gbdraw.labels.fit import (
    DEFINITION_FONT_PATH,
    FITS,
    FONT_SIZE_PATHS,
    WARN_SEARCH_SECONDS,
    LabelFitReport,
    LabelFitRow,
    LabelFitRowKind,
    LabelFitValue,
    LabelFitVerification,
    PlainReason,
    split_row_option_values,
)
from gbdraw.labels.linear import (
    LINEAR_LABEL_FIT_ATTR,
    FeatureLabelRows,
    LabelRoomProposal,
    LinearLabelFit,
    check_linear_label_fit,
    draws_refused_figure,
    keeps_feature_label_rows,
)
from gbdraw.layout.composition import (
    NO_CANVAS_PADDING_SIDES,
    CompositionInputs,
    LegendPlacement,
    TitlePlacement,
)
from gbdraw.layout.figure_size import (
    FigurePrimaryItem,
    LargerFigure,
    MeasuredBase,
    BaseLengthFit,
    check_figure_height,
    emit_caught_warnings,
    fits_figure_height,
    figure_size_excess,
    figure_size_parts,
    figure_size_refusal,
    figure_too_narrow,
    fit_base_length,
    larger_figure,
)
from gbdraw.layout.linear import RecordCaptionsLeftOut
from gbdraw.layout.linear_multi_record import (
    grid_display_pairs,
    linear_search_edges,
    record_key_at,
    stable_record_keys,
)
from gbdraw.layout.linear_wrap import (
    LinearWrapSummary,
    drawn_axis_length,
    refuse_undrawable_wrap,
    resolve_wrap,
    resolve_wrap_length,
    wrap_blocking_inputs,
)
from gbdraw.layout.record_coordinates import RecordDisplayTransform
from gbdraw.layout.record_placement import FeatureAnchorPlacement, resolve_record_row_positions
from gbdraw.layout.record_transform import bind_record_transforms
from gbdraw.layout.record_units import circle_units, record_units
from gbdraw.layout.similarity_alignment import SimilarityAlignmentPlan
from gbdraw.layout.spatial import Aabb
from gbdraw.legend.row_facts import LegendRowFacts, attach_legend_row_facts
from gbdraw.legend.sources import LegendSources, drawn_dinucleotide_series
from gbdraw.legend.table import (
    DrawnLegendName,
    LegendTable,
    PairwiseIdentityLegend,
    draws_legend,
    pairwise_identity_legend_from_comparisons,
)
from gbdraw.linear_comparison import (
    ComparisonRecordIdWarning,
    ComparisonTableTally,
    LinearComparison,
    ProteinComparisonFrames,
)
from gbdraw.mode_profiles import (
    DEFAULT_FEATURE_TYPES,
    ComparisonThresholds,
    circular_definition_auto_start_px,
    circular_label_auto_sizes_px,
)
from gbdraw.render.document import bind_export_size, drawing_size
from gbdraw.render.export_limits import bind_export_wrap
from gbdraw.render.composition import (
    COMPOSITION_ROLE_ATTRIBUTE,
    CompositionPrimary,
    applied_composition_plan,
    compose_drawing,
    painted_title_content,
    place_legend,
    place_title,
)
from gbdraw.render.group_content import (
    ContentGroup,
    GroupContent,
    GroupKey,
    GroupKind,
    build_group_content,
    copy_element_tree,
    place_content,
)
from gbdraw.render.groups.circular import CircularDefinitionStyle, DefinitionGroup
from gbdraw.render.groups.circular.definition import (
    CircularDefinitionProfile,
    DefinitionNameLines,
    definition_record_facts,
)
from gbdraw.render.groups.circular.legend import circular_legend_content
from gbdraw.render.groups.linear.plot_title import plot_title_content as linear_plot_title_content
from gbdraw.render.numeric_series import RecordSeriesFrames, left_out_dinucleotide_series
from gbdraw.render.track_slot_metadata import CircularTrackSlotRecord, attach_track_slot_geometry, note_drawn_label_size
from gbdraw.render_stages import render_stage
from gbdraw.svg.elements import Group
from gbdraw.svg.ids import definition_group_svg_id, instance_svg_id
from gbdraw.tracks import (
    CircularTrackSlot,
    LinearTrackSlot,
    ScalarSpec,
    default_circular_track_slots,
    normalize_listed_circular_track_slots,
    normalize_linear_track_slots_with_axis,
    parse_circular_track_slots,
    parse_linear_track_slots,
)
from gbdraw.analysis.feature_density import FeatureDensityLayer, FeatureDensityTrack
from gbdraw.diagrams.feature_density import (
    drawn_feature_density_tracks,
    feature_density_figure_slots,
    feature_density_legend,
    feature_density_record_layers,
)
from gbdraw.tracks.circular import _internal_circular_track_slot, circular_feature_density_slot
from gbdraw.tracks.linear import absent_linear_track_slot
from gbdraw.tracks.parsing import (
    annotation_ends_beside_absent_slots,
    annotation_params_from_to_slot,
    depth_slot_ids_without_rows,
    depth_slot_track_index,
    with_feature_density_slots,
)

from .assembly_inputs import (
    CircularAssemblyInputs,
    CircularOneCircleInputs,
    CircularRecordContext,
    DiagramAssemblyInputs,
    LinearAssemblyInputs,
)
from .prepared import ResolvedFeatureInputs

if TYPE_CHECKING:
    from gbdraw.analysis.conservation import ConservationInput
    from gbdraw.api.requests import RecordPresentation


DEFAULT_SELECTED_FEATURES = DEFAULT_FEATURE_TYPES

logger = logging.getLogger(__name__)
_RecordValue = TypeVar("_RecordValue")
# A track slot of either mode, in a stack whose Depth slots ``_stack_without_depth_cells`` may hide.
_DepthStackSlot = TypeVar("_DepthStackSlot", CircularTrackSlot, LinearTrackSlot)


@dataclass(frozen=True)
class LinearDiagramMetadata:
    """Computed Linear analysis values consumed after diagram assembly."""

    protein_comparisons: tuple[DataFrame, ...] | None = None
    linear_comparisons: tuple[LinearComparison, ...] = ()
    orthogroups: OrthogroupResult | OrthogroupGraphResult | None = None
    collinearity_result: CollinearityResult | None = None
    comparison_warnings: tuple[ComparisonRecordIdWarning, ...] = ()
    # The rows each comparison table had and kept by the thresholds (input summary).
    comparison_tallies: tuple[ComparisonTableTally, ...] = ()
    # The rows of whole records that left out record captions which would overlap (input summary).
    record_captions_left_out: tuple[RecordCaptionsLeftOut, ...] = ()
    # Each record's search-frame binding, set by the plan's build when the
    # values above hold source-bound results: a Session stores them in F (R5).
    search_frame_bindings: tuple[ComparisonRecordBinding, ...] = ()
    # What a wrapped figure drew; ``None`` when no record is longer than one row.
    wrap: LinearWrapSummary | None = None
    # The translation each record was drawn with, after the Similarity alignment
    # or ``anchor_feature`` moves (``_final_record_translations``).
    record_translations: tuple[LinearRecordTranslation, ...] = ()


@dataclass(frozen=True)
class LinearDiagramBuildResult:
    """A Linear drawing paired with the analysis values that produced it."""

    drawing: Drawing
    metadata: LinearDiagramMetadata


@dataclass(frozen=True, slots=True)
class _CircularGridLayout:
    """Visible-bounds packing result for Circular record wrappers."""

    bounds: Aabb
    translations: tuple[tuple[float, float], ...]


# Track slot groups carry their slot and record identity (``track_slot_svg_id``); the
# record axis is the one placed group named alike in every record.
_MULTI_RECORD_SUFFIXED_TOP_LEVEL_IDS = {"Axis"}
_DEFINITION_POSITIONS = {"center", "top", "bottom"}
_LINEAR_PLOT_TITLE_POSITIONS = {"center", "top", "bottom"}
_CIRCULAR_PLOT_TITLE_POSITIONS = {"none", "top", "bottom"}
# Legacy fallback used only when a valid radius cannot be derived.
_MULTI_RECORD_GRID_GAP_PX = 16.0
_PLOT_TITLE_DEFAULT_FONT_SIZE = 32.0

def _check_single_circular_depth_options(options: CircularDiagramOptions) -> None:
    """Refuse depth inputs a one-record Circular diagram cannot draw as given: both the singular and the plural form,
    both a table and a file, or a plural form without exactly one entry."""

    singular_present = options.depth_table is not None or options.depth_file is not None
    plural_present = options.depth_tables is not None or options.depth_files is not None
    if singular_present and plural_present:
        raise ValidationError(
            "Single circular depth inputs cannot combine singular and plural forms."
        )
    if options.depth_table is not None and options.depth_file is not None:
        raise ValidationError("Pass either the depth table form or depth file form, not both.")
    if options.depth_tables is not None and options.depth_files is not None:
        raise ValidationError("Pass either the depth table form or depth file form, not both.")
    if options.depth_tables is not None and len(options.depth_tables) != 1:
        raise ValidationError("Expected one depth table for one circular record.")
    if options.depth_files is not None and len(options.depth_files) != 1:
        raise ValidationError("Expected one depth file for one circular record.")


def _resolve_optional_table(
    *,
    name: str,
    table: DataFrame | None,
    file_path: str | None,
    reader,
) -> tuple[bool, DataFrame | None]:
    if table is not None and file_path is not None:
        raise ValidationError(f"Pass either {name}_table or {name}_file, not both.")
    if table is not None:
        return True, table
    if file_path is not None:
        return True, reader(file_path)
    return False, None


# Requested font-family lists already warned about in this process.
_warned_font_families: set[str] = set()


def _with_available_font_family(cfg: GbdrawConfig) -> GbdrawConfig:
    """Draw and measure text only with font families that resolve.

    A family that is not available is replaced with the nearest one
    (``resolve_font_family``), with one warning per requested list and
    process naming both when the requested first family is not drawn.
    """

    resolution = resolve_font_family(cfg.objects.text.font_family)
    if not resolution.substituted:
        return cfg
    # The warning only when the drawn family is not the requested first one (OV-743).
    if resolution.message is not None and resolution.requested not in _warned_font_families:
        _warned_font_families.add(resolution.requested)
        logger.warning(resolution.message)
    text = replace(cfg.objects.text, font_family=resolution.effective)
    return replace(cfg, objects=replace(cfg.objects, text=text))


def _set_config_paths(options: CircularDiagramOptions | LinearDiagramOptions) -> frozenset[str]:
    """The config paths the caller's ``config_overrides`` set, which a label-fit row keeps."""

    return frozenset(path for path, value in (options.config_overrides or {}).items() if value is not None)


def _requested_definition_font(
    options: CircularDiagramOptions, cfg: GbdrawConfig, row_overrides: Mapping[str, object]
) -> CircularDefinitionFont:
    """The Circular definition font the figure asks for: set when the caller's config overrides (the CLI's
    ``--definition_font_size``, the Web field, a Session's value) or a label-fit row set it, or when the config's
    size is not the packaged start size (a full config that holds a set size); Auto otherwise."""

    set_paths = _set_config_paths(options)
    return CircularDefinitionFont(
        auto=DEFINITION_FONT_PATH not in set_paths | frozenset(row_overrides)
        and float(cfg.objects.definition.circular.font_size) == circular_definition_auto_start_px(),
        set_paths=set_paths,
    )


def _label_size_is_auto(options: CircularDiagramOptions, cfg: GbdrawConfig) -> bool:
    """Whether no surface set the Circular label size, read as ``_requested_definition_font`` reads the definition's."""

    sizes = cfg.labels.font_size
    return _set_config_paths(options).isdisjoint(FONT_SIZE_PATHS) and (
        (sizes.short, sizes.long) == circular_label_auto_sizes_px()
    )


def _resolve_diagram_options_config(
    options: CircularDiagramOptions | LinearDiagramOptions,
) -> GbdrawConfig:
    """Resolve one typed config with available fonts, and losslessly attach
    explicit label tables."""

    cfg = _with_available_font_family(
        apply_config_overrides(options.config, options.config_overrides)
    )

    whitelist_given, whitelist = _resolve_optional_table(
        name="label_whitelist",
        table=options.label_whitelist_table,
        file_path=options.label_whitelist_file,
        reader=read_filter_list_file,
    )
    priority_given, priority = _resolve_optional_table(
        name="qualifier_priority",
        table=options.qualifier_priority_table,
        file_path=options.qualifier_priority_file,
        reader=read_qualifier_priority_file,
    )
    override_given, label_override = _resolve_optional_table(
        name="label_override",
        table=options.label_override_table,
        file_path=options.label_override_file,
        reader=read_label_override_file,
    )
    if not (whitelist_given or priority_given or override_given):
        return cfg

    filtering = copy.deepcopy(cfg.labels.filtering.as_dict())
    # Maps compiled by a previous render (for example, persisted in a CLI
    # Session config) would otherwise shadow the attached tables.
    for derived_key in DERIVED_LABEL_FILTERING_KEYS:
        filtering.pop(derived_key, None)
    if whitelist_given:
        filtering["whitelist_df"] = whitelist
    if priority_given:
        filtering["qualifier_priority_df"] = priority
    if override_given:
        filtering["label_override_df"] = label_override
    cfg = replace(
        cfg,
        labels=replace(
            cfg.labels,
            filtering=LabelsFilteringConfig.from_dict(filtering),
        ),
    )
    return cfg


def _parse_circular_track_slot_inputs(
    circular_track_slots: Sequence[str | CircularTrackSlot] | None,
) -> list[CircularTrackSlot] | None:
    if circular_track_slots is None:
        return None
    return parse_circular_track_slots(list(circular_track_slots))


def _validate_circular_track_axis_index(
    circular_track_axis_index: int | None,
    parsed_circular_track_slots: Sequence[CircularTrackSlot] | None,
) -> int | None:
    if circular_track_axis_index is None:
        return None
    if parsed_circular_track_slots is None:
        raise ValidationError("circular_track_axis_index requires circular_track_slots.")
    if not isinstance(circular_track_axis_index, int):
        raise ValidationError("circular_track_axis_index must be an integer.")
    if circular_track_axis_index < 0 or circular_track_axis_index > len(parsed_circular_track_slots):
        raise ValidationError(
            f"circular_track_axis_index must be between 0 and the number of circular track slots ({len(parsed_circular_track_slots)})."
        )
    try:
        normalize_listed_circular_track_slots(
            parsed_circular_track_slots,
            circular_track_axis_index,
        )
    except Exception as exc:
        raise ValidationError(str(exc)) from exc
    return circular_track_axis_index


def _slots_have_renderer(
    slots: Sequence[CircularTrackSlot | LinearTrackSlot] | None,
    renderer: str,
) -> bool:
    return any(slot.enabled and str(slot.renderer) == renderer for slot in (slots or []))


def _resolve_circular_track_visibility(
    cfg: GbdrawConfig,
    slots: Sequence[CircularTrackSlot] | None,
) -> tuple[bool, bool, bool]:
    """Resolve canvas track flags, including the horizontal inner-label policy."""

    if slots is not None:
        return (
            _slots_have_renderer(slots, "depth"),
            _slots_have_renderer(slots, "dinucleotide_content"),
            _slots_have_renderer(slots, "dinucleotide_skew"),
        )

    show_gc = bool(cfg.canvas.show_gc)
    show_skew = bool(cfg.canvas.show_skew)
    circular_labels = cfg.labels.circular
    if circular_labels.scope == "both" and circular_labels.placement == "horizontal":
        show_gc = False
        show_skew = False
    return bool(cfg.canvas.show_depth), show_gc, show_skew


def _circular_slots_define_renderer(
    slots: Sequence[CircularTrackSlot] | None,
    renderer: str,
) -> bool:
    return any(str(slot.renderer) == renderer for slot in (slots or []))


def _requested_dinucleotides(
    slots: Sequence[CircularTrackSlot] | None, cfg: GbdrawConfig, dinucleotide: str
) -> set[str]:
    """The dinucleotides a Circular record's GC frames are computed for: those of the series its tracks draw
    (``drawn_dinucleotide_series``, the rule the Legend reads), with GC content and GC skew switched on as
    configured."""

    series = drawn_dinucleotide_series(
        slots, show_gc=bool(cfg.canvas.show_gc), show_skew=bool(cfg.canvas.show_skew), dinucleotide=str(dinucleotide)
    )
    return {nt for _kind, nt in series}


def _parse_linear_track_slot_inputs(
    linear_track_slots: Sequence[str | LinearTrackSlot] | None,
) -> list[LinearTrackSlot] | None:
    if linear_track_slots is None:
        return None
    return parse_linear_track_slots(list(linear_track_slots))


def _validate_linear_track_axis_index(
    linear_track_axis_index: int | None,
    parsed_linear_track_slots: Sequence[LinearTrackSlot] | None,
) -> int | None:
    if linear_track_axis_index is None:
        return None
    if parsed_linear_track_slots is None:
        raise ValidationError("linear_track_axis_index requires linear_track_slots.")
    if not isinstance(linear_track_axis_index, int):
        raise ValidationError("linear_track_axis_index must be an integer.")
    if linear_track_axis_index < 0 or linear_track_axis_index > len(parsed_linear_track_slots):
        raise ValidationError(
            f"linear_track_axis_index must be between 0 and the number of linear track slots ({len(parsed_linear_track_slots)})."
        )
    try:
        normalize_linear_track_slots_with_axis(
            parsed_linear_track_slots,
            linear_track_axis_index,
        )
    except Exception as exc:
        raise ValidationError(str(exc)) from exc
    return linear_track_axis_index



def _build_circular_dinucleotide_dataframes(
    record: SeqRecord,
    *,
    window: int,
    step: int,
    nts: set[str],
    circular: bool,
) -> dict[str, DataFrame]:
    """One ``skew_df`` frame per dinucleotide: the content and the skew slots of that dinucleotide read it."""
    return {
        nt: render_stage("gc_skew_data", skew_df, record, window, step, nt, circular=circular) for nt in sorted(nts)
    }


def _circular_gc_frames(
    record: SeqRecord,
    *,
    dinucleotide: str,
    window: int,
    step: int,
    nts: set[str],
    circular: bool,
) -> tuple[DataFrame, dict[str, DataFrame]]:
    """A record's ``skew_df`` frames (``_build_circular_dinucleotide_dataframes``) and, first, the frame of the
    figure's ``dinucleotide``, the one the GC content track reads (empty when no slot reads it)."""
    frames = _build_circular_dinucleotide_dataframes(record, window=window, step=step, nts=nts, circular=circular)
    return frames.get(dinucleotide.upper(), DataFrame()), frames


def _has_conservation_inputs(
    conservation_blast_files: Sequence[ConservationInput] | None,
    conservation_dataframes: Sequence[DataFrame] | None,
) -> bool:
    return bool(conservation_blast_files or conservation_dataframes)


def _load_conservation_result(
    *,
    conservation_blast_files: Sequence[ConservationInput] | None,
    conservation_dataframes: Sequence[DataFrame] | None,
    conservation_labels: Sequence[str] | None,
    conservation_colors: Sequence[str] | None,
    thresholds: ComparisonThresholds,
) -> ConservationLoadResult | None:
    """The filtered conservation sources, from the ``conservation_sources`` stage.

    Files are read outside the stage, so a staged file is keyed by its
    resource identity, never by its path.
    """

    if not _has_conservation_inputs(conservation_blast_files, conservation_dataframes):
        return None
    return render_stage(
        "conservation_sources",
        load_conservation_sources,
        blast_config=thresholds,
        conservation_files=read_conservation_inputs(conservation_blast_files),
        conservation_dataframes=conservation_dataframes,
        labels=conservation_labels,
        colors=conservation_colors,
    )


def _conservation_tracks_for_record(
    load_result: ConservationLoadResult | None,
    records: Sequence[SeqRecord],
    record: SeqRecord,
    conservation_reference: ConservationReferenceMode,
) -> tuple[ConservationTrack, ...]:
    """The rings of one displayed record, from the ``conservation_tracks`` stage."""

    if load_result is None:
        return ()
    return render_stage(
        "conservation_tracks",
        normalize_conservation_tracks_for_record,
        load_result,
        displayed_records=tuple(records),
        record=record,
        conservation_reference=conservation_reference,
    )


def _conservation_ring_width(
    cfg: GbdrawConfig,
    explicit_width: float | None,
) -> float | None:
    return float(explicit_width) if explicit_width is not None else cfg.objects.conservation.ring_width


def _conservation_ring_gap(
    cfg: GbdrawConfig,
    explicit_gap: float | None,
) -> float | None:
    return float(explicit_gap) if explicit_gap is not None else cfg.objects.conservation.ring_gap


def _conservation_slots_for_tracks(
    tracks: Sequence[ConservationTrack],
    *,
    cfg: GbdrawConfig,
    conservation_ring_width: float | None,
    conservation_ring_gap: float | None,
) -> list[CircularTrackSlot]:
    width = _conservation_ring_width(cfg, conservation_ring_width)
    gap = _conservation_ring_gap(cfg, conservation_ring_gap)
    return [
        CircularTrackSlot(
            id=f"conservation_{int(track.track_index)}",
            renderer="sequence_conservation",
            side="inside",
            width=ScalarSpec(float(width), "px") if width is not None else None,
            inner_gap_px=float(gap) if gap is not None else None,
            outer_gap_px=float(gap) if gap is not None else None,
            params={
                "track_index": int(track.track_index),
                "source_index": int(track.source_index),
                "label": track.track_label,
                "color": track.track_color or "",
            },
        )
        for track in tracks
    ]


def _insert_conservation_slots(
    base_slots: Sequence[CircularTrackSlot],
    conservation_slots: Sequence[CircularTrackSlot],
    *,
    axis_index: int | None,
) -> list[CircularTrackSlot]:
    if not conservation_slots:
        return list(base_slots)
    out: list[CircularTrackSlot]
    if axis_index is not None:
        out = list(base_slots)
        out[axis_index:axis_index] = conservation_slots
        return out
    out = []
    inserted = False
    for slot in base_slots:
        out.append(slot)
        if not inserted and str(slot.renderer) == "features":
            out.extend(conservation_slots)
            inserted = True
    if not inserted:
        out = list(conservation_slots) + out
    return out


def _apply_conservation_track_params_to_slots(
    base_slots: Sequence[CircularTrackSlot],
    tracks: Sequence[ConservationTrack],
    *,
    cfg: GbdrawConfig,
    conservation_ring_width: float | None,
    conservation_ring_gap: float | None,
) -> list[CircularTrackSlot]:
    if not tracks:
        return list(base_slots)
    width = _conservation_ring_width(cfg, conservation_ring_width)
    gap = _conservation_ring_gap(cfg, conservation_ring_gap)
    out: list[CircularTrackSlot] = []
    track_order = list(tracks)
    next_track_index = 0
    used_source_indexes: set[int] = set()
    for slot in base_slots:
        if str(slot.renderer) != "sequence_conservation":
            out.append(slot)
            continue

        params = dict(slot.params or {})
        raw_track_index = params.get("track_index")
        track: ConservationTrack | None = None
        raw_source_index = params.get("source_index")
        if raw_source_index is not None:
            try:
                wanted_source_index = int(raw_source_index)
                track = next(
                    item
                    for item in track_order
                    if int(item.source_index) == wanted_source_index
                )
            except Exception:
                track = None
        if track is None and raw_track_index is not None:
            try:
                wanted_track_index = int(raw_track_index)
                track = next(
                    item
                    for item in track_order
                    if int(item.track_index) == wanted_track_index
                )
            except Exception:
                track = None
        if track is None and next_track_index < len(track_order):
            while (
                next_track_index < len(track_order)
                and int(track_order[next_track_index].source_index) in used_source_indexes
            ):
                next_track_index += 1
            if next_track_index < len(track_order):
                track = track_order[next_track_index]
                next_track_index += 1

        if track is not None:
            used_source_indexes.add(int(track.source_index))
            params.setdefault("track_index", int(track.track_index))
            params.setdefault("source_index", int(track.source_index))
            params.setdefault("label", track.track_label)
            params.setdefault("color", track.track_color or "")
        out.append(
            replace(
                slot,
                side=slot.side,
                width=slot.width or (ScalarSpec(float(width), "px") if width is not None else None),
                inner_gap_px=(
                    slot.inner_gap_px
                    if slot.inner_gap_px is not None
                    else (float(gap) if gap is not None else None)
                ),
                outer_gap_px=(
                    slot.outer_gap_px
                    if slot.outer_gap_px is not None
                    else (float(gap) if gap is not None else None)
                ),
                params=params,
            )
        )
    return out


def _resolve_circular_window_step(
    record: SeqRecord,
    cfg: GbdrawConfig,
    *,
    window: int | None,
    step: int | None,
) -> tuple[int, int]:
    """Resolve circular window/step with record-length defaults."""
    [(auto_window, auto_step)] = record_sliding_windows("circular", (len(record.seq),), cfg)
    return (
        int(window) if window is not None else auto_window,
        int(step) if step is not None else auto_step,
    )


def _validate_depth_config(depth_config) -> None:
    # The range's order; a log-scaled axis refuses a negative bound where it draws a series (depth_df).
    check_depth_range(depth_config.min_depth, depth_config.max_depth, log_scale=False)
    if (
        depth_config.large_tick_interval is not None
        and float(depth_config.large_tick_interval) <= 0
    ):
        raise ValidationError("depth_large_tick_interval must be > 0")
    if depth_config.small_tick_interval is not None and float(depth_config.small_tick_interval) <= 0:
        raise ValidationError("depth_small_tick_interval must be > 0")


def _validate_gc_content_config(gc_content_config) -> None:
    if str(getattr(gc_content_config, "mode", "deviation")) not in {"deviation", "percent"}:
        raise ValidationError("gc_content_mode must be one of: deviation, percent")
    min_percent = getattr(gc_content_config, "min_percent", None)
    max_percent = getattr(gc_content_config, "max_percent", None)
    if min_percent is not None and not math.isfinite(float(min_percent)):
        raise ValidationError("gc_content_min_percent must be a finite number")
    if max_percent is not None and not math.isfinite(float(max_percent)):
        raise ValidationError("gc_content_max_percent must be a finite number")
    if min_percent is not None and max_percent is not None and float(min_percent) > float(max_percent):
        raise ValidationError("gc_content_min_percent must be <= gc_content_max_percent")
    for attr, label in (
        ("large_tick_interval", "gc_content_large_tick_interval"),
        ("small_tick_interval", "gc_content_small_tick_interval"),
    ):
        value = getattr(gc_content_config, attr, None)
        if value is not None and (not math.isfinite(float(value)) or float(value) <= 0):
            raise ValidationError(f"{label} must be > 0")
    percent_background_opacity = getattr(gc_content_config, "percent_background_opacity", 1.0)
    if (
        not math.isfinite(float(percent_background_opacity))
        or float(percent_background_opacity) < 0.0
        or float(percent_background_opacity) > 1.0
    ):
        raise ValidationError("gc_content_percent_background_opacity must be between 0 and 1")
    percent_border_width = getattr(gc_content_config, "percent_border_width", 0.8)
    if not math.isfinite(float(percent_border_width)) or float(percent_border_width) < 0.0:
        raise ValidationError("gc_content_percent_border_width must be >= 0")


def _validate_positive_optional(name: str, value: int | None) -> None:
    if value is not None and int(value) <= 0:
        raise ValidationError(f"{name} must be > 0")


def _validate_positive_float_optional(name: str, value: float | None) -> None:
    if value is not None and (not math.isfinite(float(value)) or float(value) <= 0):
        raise ValidationError(f"{name} must be > 0")


def _validate_nonnegative_float_optional(name: str, value: float | None) -> None:
    if value is not None and (not math.isfinite(float(value)) or float(value) < 0):
        raise ValidationError(f"{name} must be a finite number >= 0")


def _resolve_depth_window_step(
    *,
    window: int,
    step: int,
    depth_window: int | None,
    depth_step: int | None,
) -> tuple[int, int]:
    """Resolve depth window/step from GC/skew settings.

    Depth uses a denser sampling step than GC/skew, but keeps at least a 100 bp
    aggregation window so the default track is not overly noisy.
    """

    _validate_positive_optional("depth_window", depth_window)
    _validate_positive_optional("depth_step", depth_step)
    auto_depth_window, auto_depth_step = depth_sliding_window(window, step)
    return (
        int(depth_window) if depth_window is not None else auto_depth_window,
        int(depth_step) if depth_step is not None else auto_depth_step,
    )










def _with_circular_density_slots(
    slots: list[CircularTrackSlot] | None,
    inputs: CircularAssemblyInputs,
    drawn: Sequence[FeatureDensityTrack],
    *,
    axis_index: int | None,
    implicit: bool,
    show_ticks: bool,
    show_depth: bool,
    depth_track_count: int,
    show_gc: bool,
    show_skew: bool,
) -> tuple[list[CircularTrackSlot] | None, int | None]:
    """The stack with the feature density tracks the figure draws (``drawn``), and its axis index: one slot per track
    after the features slot on a stack the reader did not write (the default stack when there is none yet); a written
    stack draws only the drawn tracks its slots name, its axis index lowered by the rows left out before it
    (``feature_density_figure_slots``)."""

    track_ids = tuple(track.id for track in drawn)
    if implicit and track_ids:
        slots = with_feature_density_slots(
            slots if slots is not None else default_circular_track_slots(
                show_ticks=show_ticks, show_depth=show_depth, depth_track_count=max(1, depth_track_count),
                show_gc=show_gc, show_skew=show_skew, dinucleotide=inputs.dinucleotide,
            ),
            track_ids,
            circular_feature_density_slot,
        )
    if slots is None:
        return None, axis_index
    return feature_density_figure_slots(slots, inputs.feature_density_tracks, drawn, axis_index)


def _default_circular_depth_slots_if_needed(
    *,
    parsed_circular_track_slots: list[CircularTrackSlot] | None,
    show_depth: bool,
    depth_track_count_value: int,
    show_ticks: bool,
    show_gc: bool,
    show_skew: bool,
    dinucleotide: str,
) -> list[CircularTrackSlot] | None:
    if parsed_circular_track_slots is not None:
        return parsed_circular_track_slots
    if not show_depth or depth_track_count_value <= 1:
        return None
    return default_circular_track_slots(
        show_ticks=show_ticks,
        show_depth=True,
        depth_track_count=depth_track_count_value,
        show_gc=show_gc,
        show_skew=show_skew,
        dinucleotide=dinucleotide,
    )


def _stack_without_depth_cells(
    slots: Sequence[_DepthStackSlot], drawn_indices: Collection[int], depth_track_count_value: int
) -> list[_DepthStackSlot]:
    """The stack of a Circular or Linear figure whose records have no cell of some depth tracks (``drawn_indices`` are
    those they have): each depth slot of such a track is turned off and marked absent for want of data, so it draws
    nothing and takes no room; the figure draws what it draws with no input for that track. The annotation slots
    anchored on a hidden slot follow it (``_slot_beside_hidden_slots``). A slot naming no track of the input
    (``depth_track_count_value``, ``DepthTrackCells.track_count``) is refused."""

    _validate_depth_track_indices(slots, depth_track_count_value=max(1, depth_track_count_value))
    hidden_ids = depth_slot_ids_without_rows(slots, drawn_indices)
    return [_slot_beside_hidden_slots(slot, hidden_ids) for slot in slots]


def _slot_beside_hidden_slots(slot: _DepthStackSlot, hidden_ids: Collection[str]) -> _DepthStackSlot:
    """``slot`` in a stack whose slots ``hidden_ids`` draw nothing for want of data: turned off and marked absent for
    want of data when it is one of them, so a ``to_slot`` may still name it and the span covers its anchor alone
    (``validate_overlay_annotation_anchors``). An annotation slot anchored on one (``annotation_ends_beside_absent_slots``)
    is turned off when it has nothing to draw on, and keeps to its ``to_slot`` when that one has rows: its two ends
    swap, so it is the span anchored on that slot to the hidden one. A slot turned off by its input stays as it is, so
    an annotation slot that names it is still refused."""

    if str(slot.id) in hidden_ids:
        return _absent_for_want_of_data(slot)
    if not hidden_ids or not slot.enabled or str(slot.renderer) != "annotations":
        return slot
    annotation = annotation_track_params_from_mapping(slot.params)
    ends = annotation_ends_beside_absent_slots(annotation, hidden_ids)
    if ends == "drawn":
        return slot
    if ends == "to_slot_alone":
        return replace(slot, params=annotation_params_from_to_slot(slot.params, annotation))
    return replace(slot, enabled=False)


@overload
def _absent_for_want_of_data(slot: CircularTrackSlot) -> CircularTrackSlot: ...
@overload
def _absent_for_want_of_data(slot: LinearTrackSlot) -> LinearTrackSlot: ...
def _absent_for_want_of_data(slot: CircularTrackSlot | LinearTrackSlot) -> CircularTrackSlot | LinearTrackSlot:
    """``slot`` turned off and marked absent for want of data, in its mode's slot type."""

    if isinstance(slot, CircularTrackSlot):
        return _internal_circular_track_slot(replace(slot, enabled=False), absent_for_want_of_data=True)
    return absent_linear_track_slot(slot)


def _validate_depth_track_indices(
    slots: Sequence[CircularTrackSlot | LinearTrackSlot] | None,
    *,
    depth_track_count_value: int,
) -> None:
    if not slots:
        return
    for slot in slots:
        if not slot.enabled or str(slot.renderer) != "depth":
            continue
        try:
            track_index = depth_slot_track_index(str(slot.id), slot.params or {})
        except ValueError as exc:
            raw_index = (slot.params or {}).get("track_index", 0)
            raise ValidationError(f"Depth slot '{slot.id}' has invalid track_index={raw_index!r}.") from exc
        if track_index < 0 or track_index >= depth_track_count_value:
            raise ValidationError(
                f"Depth slot '{slot.id}' track_index={track_index} is outside the available "
                f"depth track range 0..{max(0, depth_track_count_value - 1)}."
            )


def _estimate_square_grid(record_count: int) -> tuple[int, int]:
    """Return grid dimensions (cols, rows) close to square."""
    if record_count <= 0:
        return 1, 1
    cols = int(math.ceil(math.sqrt(record_count)))
    rows = int(math.ceil(float(record_count) / float(cols)))
    return cols, rows


def _circular_drawn_order(
    records: Sequence[SeqRecord],
    positions: Sequence[str] | None,
) -> tuple[list[int], list[int]]:
    """The request indices of a Circular canvas's records in drawn order, and the record count of each row."""

    if not positions:
        return list(range(len(records))), _resolve_multi_record_default_row_counts(len(records))
    resolved_order, rows_by_record = resolve_record_row_positions(records, positions, _compatibility="circular")
    ordered_indices = list(resolved_order)
    return ordered_indices, [
        sum(rows_by_record[index] == row for index in ordered_indices) for row in sorted(set(rows_by_record))
    ]


def _in_drawn_order(values: Sequence[_RecordValue] | None, ordered_indices: Sequence[int]) -> list[_RecordValue] | None:
    """A per-record input aligned with the canvas records, put into their drawn order with them, so a
    record that a position moves keeps its own edits, depth, display transform and presentation (OV-2907)."""

    return None if values is None else [values[index] for index in ordered_indices]


def circular_record_rows(records: Sequence[SeqRecord], positions: Sequence[str] | None) -> tuple[int, ...]:
    """The zero-based row a Circular Multi-Record Canvas draws each of ``records`` on, in request order: its
    ``positions`` when it names them, else the default grid (``_circular_drawn_order``)."""

    ordered, row_counts = _circular_drawn_order(records, positions)
    rows = [0] * len(records)
    start = 0
    for row, count in enumerate(row_counts):
        for index in ordered[start:start + count]:
            rows[index] = row
        start += count
    return tuple(rows)


def _resolve_multi_record_default_row_counts(record_count: int) -> list[int]:
    """Resolve default near-square row counts for multi-record canvas layout."""
    if record_count <= 0:
        return []
    cols, rows = _estimate_square_grid(record_count)
    counts: list[int] = []
    for row in range(rows):
        start = row * cols
        end = min(record_count, start + cols)
        if end > start:
            counts.append(end - start)
    return counts


def _pack_circular_record_bounds(
    record_bounds: Sequence[Aabb],
    row_counts: Sequence[int],
    *,
    column_gap_px: float,
    row_gap_px: float,
) -> _CircularGridLayout:
    """Pack record content by authoritative visible bounds."""
    if not record_bounds:
        raise ValueError("record_bounds is empty")
    if (
        not math.isfinite(float(column_gap_px))
        or not math.isfinite(float(row_gap_px))
        or column_gap_px < 0.0
        or row_gap_px < 0.0
    ):
        raise ValueError("record grid gaps must be finite and non-negative")

    rows: list[tuple[int, ...]] = []
    cursor = 0
    for raw_count in row_counts:
        count = max(0, int(raw_count))
        row = tuple(range(cursor, min(cursor + count, len(record_bounds))))
        if row:
            rows.append(row)
            cursor += len(row)
        if cursor >= len(record_bounds):
            break
    if cursor < len(record_bounds):
        rows.append(tuple(range(cursor, len(record_bounds))))

    row_widths = tuple(
        compensated_sum(record_bounds[index].width for index in row)
        + max(0, len(row) - 1) * float(column_gap_px)
        for row in rows
    )
    row_heights = tuple(
        max(record_bounds[index].height for index in row)
        for row in rows
    )
    grid_width = max(row_widths)
    grid_height = compensated_sum(row_heights) + max(0, len(rows) - 1) * float(row_gap_px)

    translations: list[tuple[float, float] | None] = [None] * len(record_bounds)
    row_top = 0.0
    for row, row_width, row_height in zip(rows, row_widths, row_heights):
        content_left = 0.5 * (grid_width - row_width)
        for position, record_index in enumerate(row):
            bounds = record_bounds[record_index]
            translations[record_index] = (
                content_left - bounds.min_x,
                row_top + (0.5 * (row_height - bounds.height)) - bounds.min_y,
            )
            content_left += bounds.width
            if position < len(row) - 1:
                content_left += float(column_gap_px)
        row_top += row_height + float(row_gap_px)

    if any(translation is None for translation in translations):
        raise RuntimeError("circular record grid left a record unplaced")
    resolved_translations = tuple(
        translation for translation in translations if translation is not None
    )
    return _CircularGridLayout(
        bounds=Aabb(0.0, 0.0, grid_width, grid_height),
        translations=resolved_translations,
    )


def _strip_nested_composition_roles(element: object) -> None:
    """Remove single-record role markers before nesting them in a grid."""
    for attribs in _walk_attributes(element):
        attribs.pop(COMPOSITION_ROLE_ATTRIBUTE, None)


def _require_circular_assembly_result(drawing: Drawing) -> CircularAssemblyResult:
    """Return the authoritative record result or fail at the assembly boundary."""
    result = getattr(drawing, "_gbdraw_circular_assembly_result", None)
    if not isinstance(result, CircularAssemblyResult):
        raise RuntimeError(
            "Circular record assembly did not expose authoritative layout bounds."
        )
    return result


def _record_suffixed_id(group_id: object, record_index: int) -> object:
    """The id a record's merge gives a placed group."""
    if group_id in _MULTI_RECORD_SUFFIXED_TOP_LEVEL_IDS:
        return f"{group_id}_{record_index}"
    return group_id


def _suffix_fixed_top_level_group_id(element: object, record_index: int) -> None:
    """Suffix selected top-level group IDs to avoid collisions on merged canvas."""
    attribs = getattr(element, "attribs", None)
    if not isinstance(attribs, dict):
        return
    if "id" in attribs:
        attribs["id"] = _record_suffixed_id(attribs["id"], record_index)


_SVG_URL_REFERENCE_RE = re.compile(r"url\(#([^)]+)\)")


def _walk_svgwrite_elements(element: object) -> Iterator[object]:
    yield element
    for child in getattr(element, "elements", []) or []:
        yield from _walk_svgwrite_elements(child)


def _walk_attributes(element: object) -> Iterator[dict[str, object]]:
    """The attribute dicts of ``element`` and its descendants, in walk order."""
    for child in _walk_svgwrite_elements(element):
        attribs = getattr(child, "attribs", None)
        if isinstance(attribs, dict):
            yield attribs


def _element_id(attribs: dict[str, object]) -> str | None:
    """The id a record's merge names: a non-empty string ``id``, else ``None``."""
    raw_id = attribs.get("id")
    return raw_id if isinstance(raw_id, str) and raw_id else None


def _record_element_ids(element: object) -> Iterator[str]:
    """The ids a record's merge names, in walk order (the order ``_apply_record_ids`` counts)."""
    for attribs in _walk_attributes(element):
        element_id = _element_id(attribs)
        if element_id is not None:
            yield element_id


def _placed_record_ids(
    content: GroupContent, attributes: tuple[tuple[str, object], ...], record_index: int
) -> tuple[str, ...]:
    """The ids of one placed content as its ``record_part`` copy holds them before renaming.

    The copy's walk order after ``_suffix_fixed_top_level_group_id``: the
    placed group's suffixed id, then each child's id followed by its
    descendants' ids. ``merge_circular_record_part`` checks the copy against it.
    """
    ids: list[str] = []
    group_id = _record_suffixed_id(dict(attributes).get("id"), record_index)
    if isinstance(group_id, str) and group_id:
        ids.append(group_id)
    for child in content.children:
        ids.extend(_record_element_ids(child))
    return tuple(ids)


# The renames of one copied tree: (ordinal among its named elements, new id).
_IdRenames = tuple[tuple[int, str], ...]


@dataclass(frozen=True)
class CircularRecordIdPlan:
    """How one record's merge names its ids, decided from the ids alone.

    An id that an earlier record, an earlier tree of this record or an earlier
    element already uses is renamed ``<id>__record_<i+1>`` (then ``_2``, ...).
    ``definition_renames`` and ``part_renames`` hold each tree's renames;
    ``renamed`` is the record's first new name of each renamed id, which every
    ``url(#..)`` and ``href`` reference in the record follows.
    """

    definition_renames: tuple[_IdRenames, ...]
    part_renames: tuple[_IdRenames, ...]
    renamed: tuple[tuple[str, str], ...]


# Per record: the ids of its copied definitions and of its placed contents, each tree in walk order.
_RecordIds = tuple[tuple[tuple[str, ...], ...], tuple[tuple[str, ...], ...]]


def plan_circular_record_ids(records: Sequence[_RecordIds]) -> tuple[CircularRecordIdPlan, ...]:
    """The id plan of each record of a Multi-Record Canvas.

    Records in order, and in each record its definitions before its placed
    contents, are named against one set of used ids, which holds
    ``record_<i>`` from the start of record ``i``.
    """

    used_ids: set[str] = set()
    plans: list[CircularRecordIdPlan] = []
    for record_index, (definition_ids, part_ids) in enumerate(records):
        used_ids.add(f"record_{record_index}")
        renamed: dict[str, str] = {}

        def assign(ids: Sequence[str]) -> _IdRenames:
            renames: list[tuple[int, str]] = []
            for ordinal, raw_id in enumerate(ids):
                candidate = raw_id
                if candidate in used_ids:
                    base = f"{raw_id}__record_{record_index + 1}"
                    candidate = base
                    duplicate_index = 2
                    while candidate in used_ids:
                        candidate = f"{base}_{duplicate_index}"
                        duplicate_index += 1
                    renames.append((ordinal, candidate))
                    renamed.setdefault(raw_id, candidate)
                used_ids.add(candidate)
            return tuple(renames)

        definition_renames = tuple(assign(ids) for ids in definition_ids)
        part_renames = tuple(assign(ids) for ids in part_ids)
        plans.append(CircularRecordIdPlan(definition_renames, part_renames, tuple(renamed.items())))
    return tuple(plans)


def _require_planned_ids(element: object, planned_ids: tuple[str, ...]) -> None:
    """Fail when a copied tree's ids, in walk order, are not the ids its plan named."""

    actual = tuple(_record_element_ids(element))
    if actual != planned_ids:
        first = next(
            (index for index, (copied, planned) in enumerate(zip(actual, planned_ids)) if copied != planned),
            min(len(actual), len(planned_ids)),
        )
        raise RuntimeError(
            f"the record id plan does not match the copied tree at id {first} "
            f"({len(planned_ids)} planned, {len(actual)} copied)"
        )


def _apply_record_ids(
    element: object,
    renames: _IdRenames,
    *,
    request_index: int,
    renamed: tuple[tuple[str, str], ...],
    bind_record_identity: bool,
) -> None:
    """Name the ids of one copied tree by its plan, rewrite the references to
    renamed ids, and bind feature identities to the record (its request index)."""

    new_ids = dict(renames)
    ordinal = 0
    for attribs in _walk_attributes(element):
        if bind_record_identity and attribs.get("data-gbdraw-feature-id"):
            stable_id = attribs["data-gbdraw-feature-id"]
            rendered_id = attribs.get("data-gbdraw-rendered-feature-id") or stable_id
            attribs["data-gbdraw-rendered-feature-id"] = instance_svg_id(rendered_id, f"record_{request_index + 1}")
            attribs["data-gbdraw-stable-feature-id"] = stable_id
            attribs["data-gbdraw-record-index"] = str(request_index)
        if bind_record_identity and attribs.get("data-label-feature-id"):
            attribs["data-label-feature-id"] = instance_svg_id(
                attribs["data-label-feature-id"], f"record_{request_index + 1}"
            )
        if _element_id(attribs) is None:
            continue
        if ordinal in new_ids:
            attribs["id"] = new_ids[ordinal]
        ordinal += 1

    if not renamed:
        return
    names = dict(renamed)

    def replace_url_reference(match: re.Match[str]) -> str:
        referenced_id = match.group(1)
        return f"url(#{names.get(referenced_id, referenced_id)})"

    for attribs in _walk_attributes(element):
        for name, value in tuple(attribs.items()):
            if not isinstance(value, str):
                continue
            rewritten = _SVG_URL_REFERENCE_RE.sub(replace_url_reference, value)
            if (
                name in {"href", "xlink:href"}
                or str(name).rsplit("}", 1)[-1] == "href"
            ) and rewritten.startswith("#"):
                rewritten = f"#{names.get(rewritten[1:], rewritten[1:])}"
            if rewritten != value:
                attribs[name] = rewritten


# One placed top-level group of a record drawing: its content, its attributes in document order, and its key.
PlacedRecordContent = tuple[GroupContent, tuple[tuple[str, object], ...], GroupKey]


def placed_record_contents(
    drawing: Drawing,
) -> tuple[tuple[PlacedRecordContent, ...], tuple[tuple[int, int], ...]]:
    """The placed contents of a single-record Circular drawing and where each of its definitions comes from.

    A definition's position is (index of the placed content, index in its definitions).
    """

    placed: list[PlacedRecordContent] = []
    definitions: list[object] = []
    for element in drawing.elements:
        if _is_defs_element(element):
            definitions.extend(getattr(element, "elements", ()) or ())
            continue
        if not isinstance(element, ContentGroup):
            raise RuntimeError(f"a Circular record drawing holds a group that is not a content: {element!r}")
        placed.append((element.content, tuple(element.attribs.items()), element.key))
    owners = {
        id(definition): (content_index, definition_index)
        for content_index, (content, _attributes, _key) in enumerate(placed)
        for definition_index, definition in enumerate(content.definitions)
    }
    try:
        positions = tuple(owners[id(definition)] for definition in definitions)
    except KeyError as error:
        raise RuntimeError("a Circular record drawing holds a definition that no content holds") from error
    return tuple(placed), positions


def merge_circular_record_part(
    content: GroupContent,
    attributes: tuple[tuple[str, object], ...],
    *,
    record_index: int,
    request_index: int,
    bind_record_identity: bool,
    planned_ids: tuple[str, ...],
    renames: _IdRenames,
    renamed: tuple[tuple[str, str], ...],
) -> GroupContent:
    """The ``record_part`` stage: one placed content of a record, copied for its ``record_<i>`` group.

    The copy drops the single-record composition roles and suffixes the fixed
    top-level ids; its ids must then be ``planned_ids``, which the record's id
    plan named (``renames``, ``renamed``). It keeps the content's scale marks
    fact (``scale_marks_thinned``) for the input summary. The stored content is
    not changed: its children are copies (``copy_element_tree``; perf-0140 D-07
    keeps the copy).
    """

    group = Group(debug=False)
    if content.parameter is not None:
        group._parameter = content.parameter
    group.attribs = dict(attributes)
    group.elements = list(content.children)
    copied = cast(Group, copy_element_tree(group))
    _strip_nested_composition_roles(copied)
    _suffix_fixed_top_level_group_id(copied, record_index)
    _require_planned_ids(copied, planned_ids)
    _apply_record_ids(
        copied, renames, request_index=request_index, renamed=renamed, bind_record_identity=bind_record_identity
    )
    return GroupContent.of(copied, scale_marks_thinned=content.scale_marks_thinned)


def merge_circular_record(
    parts: tuple[tuple[GroupContent, GroupKey], ...],
    definition_sources: tuple[tuple[GroupContent, int], ...],
    *,
    record_index: int,
    request_index: int,
    record_id: str,
    bind_record_identity: bool,
    definition_ids: tuple[tuple[str, ...], ...],
    plan: CircularRecordIdPlan,
) -> GroupContent:
    """The ``record_merge`` stage: one record's ``record_<i>`` group over its copied parts.

    Each part (``record_part``) is placed as a content, so the record's text
    is its parts' stored texts joined and an unchanged part keeps its copy.
    The definitions (content, index in its definitions) are copied here, each
    checked against the ids the plan named (``definition_ids``).
    """

    copied_definitions: list[BaseElement] = []
    for (content, definition_index), planned_ids, renames in zip(
        definition_sources, definition_ids, plan.definition_renames, strict=True
    ):
        definition = copy_element_tree(content.definitions[definition_index])
        _strip_nested_composition_roles(definition)
        _require_planned_ids(definition, planned_ids)
        _apply_record_ids(
            definition,
            renames,
            request_index=request_index,
            renamed=plan.renamed,
            bind_record_identity=bind_record_identity,
        )
        copied_definitions.append(definition)
    record_group = Group(id=f"record_{record_index}")
    record_group.attribs["data-gbdraw-record-id"] = record_id
    record_group.attribs["data-gbdraw-record-index"] = str(request_index)
    for part, key in parts:
        record_group.add(ContentGroup(part, key))
    return GroupContent.of(record_group, tuple(copied_definitions))


def _is_defs_element(element: object) -> bool:
    """Return True if the element is an SVG <defs> container."""
    class_name = element.__class__.__name__.lower()
    if class_name == "defs":
        return True
    element_name = getattr(element, "elementname", None)
    if isinstance(element_name, str) and element_name.lower() == "defs":
        return True
    return False




def _resolve_linear_plot_title_position(
    position: str,
) -> Literal["center", "top", "bottom"]:
    normalized = str(position).strip().lower()
    if normalized not in _LINEAR_PLOT_TITLE_POSITIONS:
        raise ValidationError(
            "plot_title_position must be one of: center, top, bottom"
        )
    return cast(Literal["center", "top", "bottom"], normalized)


def _resolve_circular_plot_title_position(
    position: str,
) -> Literal["none", "top", "bottom"]:
    normalized = str(position).strip().lower()
    if normalized not in _CIRCULAR_PLOT_TITLE_POSITIONS:
        raise ValidationError(
            "plot_title_position must be one of: none, top, bottom"
        )
    return cast(Literal["none", "top", "bottom"], normalized)


def _resolve_plot_title_font_size(value: float | None) -> float:
    if value is None:
        return float(_PLOT_TITLE_DEFAULT_FONT_SIZE)
    if not math.isfinite(float(value)) or float(value) <= 0.0:
        raise ValidationError("plot_title_font_size must be a finite number > 0")
    return float(value)


def _normalize_plot_title(plot_title: str | None) -> str:
    return str(plot_title or "").strip()


def _circular_record_definition_profile(
    *,
    record_count: int,
    show_plot_title: bool,
    keep_full_definition_with_plot_title: bool,
) -> Literal["full", "record_summary"]:
    """The center definition a record draws: the full one, or the record summary.

    A shown plot title replaces the species lines unless the full definition is
    kept; without a title only a single record draws the full definition.
    """

    if show_plot_title:
        return "full" if keep_full_definition_with_plot_title else "record_summary"
    return "full" if record_count == 1 else "record_summary"


def _apply_circular_plot_title_font_size_override(
    *,
    cfg: GbdrawConfig,
    plot_title_font_size: float | None,
) -> GbdrawConfig:
    if plot_title_font_size is None:
        return cfg
    resolved_font_size = _resolve_plot_title_font_size(plot_title_font_size)
    return replace(
        cfg,
        objects=replace(
            cfg.objects,
            definition=replace(
                cfg.objects.definition,
                circular=replace(
                    cfg.objects.definition.circular,
                    plot_title_font_size=resolved_font_size,
                ),
            ),
        ),
    )


def _linear_plot_title_content(cfg: GbdrawConfig, plot_title: str, font_size: float) -> GroupContent | None:
    """The Linear plot title content: one centred, mixed-style line.

    None without a title, and when a typed title paints nothing ("<i></i>", OV-1845).
    """

    if not plot_title:
        return None
    return painted_title_content(render_stage(
        "plot_title_content",
        linear_plot_title_content,
        plot_title,
        font_family=cfg.objects.text.font_family,
        font_size=float(font_size),
    ))


def _circular_plot_title_content(
    *,
    gb_record: SeqRecord,
    output_prefix: str,
    cfg: GbdrawConfig,
    profile: CircularRenderProfile,
    species: str | None,
    strain: str | None,
    plot_title: str | None,
    record_presentation: RecordPresentation | None,
) -> GroupContent | None:
    """The plot title content, keyed by the record's facts (not the record) and the title geometry.

    None when the title paints nothing (``painted_title_content``): a record
    with no name to draw and no typed title (OV-1837).
    """

    plot_title_canvas_config = CircularCanvasConfigurator(
        output_prefix=output_prefix,
        profile=profile,
        legend="none",
        gb_record=gb_record,
    )
    facts = definition_record_facts(gb_record, gc_percent=False)
    return painted_title_content(render_stage(
        "circular_plot_title_content",
        build_group_content,
        DefinitionGroup,
        facts,
        plot_title_canvas_config.geometry(),
        style=CircularDefinitionStyle.of(cfg, "shared_common"),
        # A typed title replaces the name, so the species and strain do not key it (OV-2110).
        names=DefinitionNameLines.of(
            facts.metadata,
            "shared_common",
            species=species,
            strain=strain,
            plot_title=plot_title,
            record_presentation=record_presentation,
        ),
        definition_group_id="plot_title",
    ))


def _composition_inputs(
    cfg: GbdrawConfig,
    title_content: GroupContent | None,
    title_position: str,
    *,
    requested_canvas: bool = True,
) -> CompositionInputs:
    """The plot title, figure size and canvas padding one drawing is composed with, in either mode.

    The title is placed at ``title_position`` when there is one to draw. A
    drawing composed inside a larger canvas (``requested_canvas`` false) takes
    neither the requested size nor the canvas padding: that canvas does.
    """

    return CompositionInputs(
        title_content=title_content,
        title_placement=TitlePlacement(title_position) if title_content is not None else TitlePlacement.NONE,
        requested_size=cfg.canvas.figure_size if requested_canvas else RequestedFigureSize(),
        canvas_padding=cfg.canvas.padding if requested_canvas else NO_CANVAS_PADDING_SIDES,
    )


def _resolve_multi_record_scales(
    record_lengths: Sequence[int],
    *,
    mode: Literal["linear", "auto", "equal"],
    min_radius_ratio: float,
) -> list[float]:
    """Return per-record circular scales for multi-record canvas rendering."""
    if not record_lengths:
        return []
    if mode == "equal":
        return [1.0] * len(record_lengths)

    max_record_length = max(int(length) for length in record_lengths)
    if max_record_length <= 0:
        ratios = [1.0] * len(record_lengths)
    else:
        ratios = [
            max(0.0, float(length) / float(max_record_length))
            for length in record_lengths
        ]

    if mode == "linear":
        raw_scales = [float(ratio) for ratio in ratios]
    else:
        base_scales = [math.sqrt(float(ratio)) for ratio in ratios]
        below_min = [float(scale) for scale in base_scales if float(scale) < float(min_radius_ratio)]
        if len(below_min) >= 2:
            base_min = min(below_min)
            denominator = 1.0 - float(base_min)
            if denominator > 0.0:
                raw_scales = [
                    float(min_radius_ratio)
                    + (
                        (float(scale) - float(base_min))
                        * (1.0 - float(min_radius_ratio))
                        / denominator
                    )
                    for scale in base_scales
                ]
            else:
                raw_scales = [float(min_radius_ratio)] * len(base_scales)
        else:
            raw_scales = [float(scale) for scale in base_scales]

    return [
        max(float(min_radius_ratio), min(float(scale), 1.0))
        for scale in raw_scales
    ]


def _resolve_multi_record_grid_gap_px(max_record_radius_px: float, *, gap_ratio: float) -> float:
    """Return inter-record gap as a ratio of the largest record radius."""
    radius_px = float(max_record_radius_px)
    if radius_px > 0:
        return radius_px * float(gap_ratio)
    return float(_MULTI_RECORD_GRID_GAP_PX)


def _harmonize_multi_record_circular_style_cfg(
    cfg: GbdrawConfig,
    *,
    record_lengths: Sequence[int],
) -> GbdrawConfig:
    """Give a canvas with short and long records one size class: long.

    Every size-class-dependent value of a record is read through
    ``labels.length_threshold.circular``, so the canvas config classes every
    record as long instead of copying long values over short ones.
    """
    threshold = int(cfg.labels.length_threshold.circular)
    size_classes = {determine_length_parameter(int(length), threshold) for length in record_lengths}
    if len(size_classes) < 2:
        return cfg
    one_class = replace(cfg.labels.length_threshold, circular=0)
    return replace(cfg, labels=replace(cfg.labels, length_threshold=one_class))


def _scale_circular_cfg(cfg: GbdrawConfig, *, scale: float) -> GbdrawConfig:
    """Scale circular base geometry while preserving other config sections."""
    circular_cfg = cfg.canvas.circular
    scaled_width = replace(
        circular_cfg.width,
        with_labels=max(1, int(round(float(circular_cfg.width.with_labels) * float(scale)))),
        without_labels=max(1, int(round(float(circular_cfg.width.without_labels) * float(scale)))),
    )
    scaled_circular_cfg = replace(
        circular_cfg,
        height=max(1, int(round(float(circular_cfg.height) * float(scale)))),
        radius=max(1.0, float(circular_cfg.radius) * float(scale)),
        width=scaled_width,
    )
    scaled_canvas = replace(cfg.canvas, circular=scaled_circular_cfg)
    return replace(cfg, canvas=scaled_canvas)


def _check_color_table_colors(color_table: DataFrame | None) -> None:
    """Check the colors of a color table (a file read by ``read_color_table``, or a DataFrame).

    A table with captions takes the color table domain (``is_color_table_color``):
    a caption groups legend rows by color (``gbdraw.legend.table``). A table
    without captions takes any user color (``check_user_color``) or
    ``TYPE_COLOR_VALUE``.
    """

    if color_table is None or color_table.empty:
        return
    captioned = "caption" in color_table
    for row, (feature_type, color) in enumerate(zip(color_table["feature_type"], color_table["color"]), start=1):
        diagnostic = {"code": "TABLE_INVALID", "field": "color", "reason": "COLOR", "row": row}
        if not captioned and not is_type_color_value(color):
            check_user_color(color, where=f"for feature type {feature_type!r} in the color table (row {row})",
                             diagnostic=diagnostic)
        elif captioned and not is_color_table_color(color):
            raise ValidationError(
                f"Invalid color {color!r} in the color table (row {row}). "
                f"A color table with captions uses {COLOR_TABLE_COLOR_FORMS}.",
                diagnostic=diagnostic,
            )


def resolve_default_colors(
    default_colors: DataFrame | None,
    overrides: DataFrame | None,
    palette: str,
    load_comparison: bool,
) -> tuple[DataFrame, dict[str, str]]:
    """Return the default-color table and its map.

    A given table, otherwise the packaged palette with the override rows
    applied, with one row per feature type: a repeated feature type takes its
    last row in every mode, as the Web import keeps it (``resolve_feature_inputs``
    checks every row before). The ``default_colors`` render stage owns this, so
    the table's key names the overrides, the palette and ``load_comparison``.
    """

    if default_colors is None:
        default_colors = merge_default_colors(overrides, palette=palette or "default")
    default_colors = default_colors.drop_duplicates("feature_type", keep="last")
    default_colors = default_colors.assign(
        color=default_colors["color"].map(lambda color: _drawn_default_color(color, load_comparison=load_comparison))
    )
    return default_colors, build_default_color_map(default_colors)


def _drawn_default_color(color: object, *, load_comparison: bool) -> object:
    """A default color as gbdraw draws it, for every default colors table (a file, overrides, or a table of the
    Python API): the spelling a browser draws (``browser_color_spelling``) and, with a comparison, a color name's hex
    code, which a comparison gradient reads (``interpolate_default_colors`` names any other gradient color that is no
    hex code by its feature type). The check refuses a value that is no string.
    """

    if not isinstance(color, str):
        return color
    spelled = browser_color_spelling(color)
    return (named_color_hex(spelled) if load_comparison else None) or spelled


def resolve_feature_inputs(
    *,
    color_table: DataFrame | None,
    default_colors: DataFrame | None,
    feature_visibility_table: DataFrame | None,
    default_color_overrides: DataFrame | None = None,
    default_colors_palette: str = "default",
    load_comparison_colors: bool = False,
) -> ResolvedFeatureInputs:
    """Compile already-loaded feature inputs into one reusable value.

    Three render stages (design 2.6, M13): default colors (the given table, or
    the palette with the override rows), color rules from the color table,
    visibility rules from the visibility table. Errors come in that order.
    """

    # Every row a user gave, before a repeated feature type keeps its last row; the
    # packaged palettes pass (tests/test_user_colors.py).
    check_default_colors(default_colors if default_colors is not None else default_color_overrides)
    default_colors, default_color_map = render_stage(
        "default_colors",
        resolve_default_colors,
        default_colors,
        default_color_overrides,
        default_colors_palette,
        load_comparison_colors,
    )
    _check_color_table_colors(color_table)
    specific_color_rules = render_stage("color_rules", build_specific_color_rules, color_table)
    return ResolvedFeatureInputs(
        color_table=color_table,
        default_colors=default_colors,
        feature_visibility_table=feature_visibility_table,
        feature_visibility_rules=render_stage(
            "visibility_rules",
            compile_feature_visibility_rules,
            feature_visibility_table,
        ),
        specific_color_rules=specific_color_rules,
        default_color_map=default_color_map,
    )


def _resolve_feature_render_inputs(
    *,
    color_table: DataFrame | None,
    color_table_file: str | None,
    default_colors: DataFrame | None,
    default_colors_palette: str,
    default_colors_file: str | None,
    feature_visibility_table: DataFrame | None,
    feature_visibility_table_file: str | None,
    load_comparison_colors: bool,
    resolved_inputs: ResolvedFeatureInputs | None,
) -> ResolvedFeatureInputs:
    """Resolve direct-builder feature inputs or reuse a request planner result."""

    if resolved_inputs is not None:
        if not isinstance(resolved_inputs, ResolvedFeatureInputs):
            raise ValidationError(
                "_resolved_feature_inputs must be ResolvedFeatureInputs or None"
            )
        return resolved_inputs
    if color_table is None and color_table_file is not None:
        color_table = read_color_table(color_table_file)
    if (
        feature_visibility_table is None
        and feature_visibility_table_file is not None
    ):
        feature_visibility_table = read_feature_visibility_file(
            feature_visibility_table_file
        )
    return resolve_feature_inputs(
        color_table=color_table,
        default_colors=default_colors,
        feature_visibility_table=feature_visibility_table,
        default_color_overrides=(
            read_default_color_overrides(default_colors_file)
            if default_colors is None and default_colors_file
            else None
        ),
        default_colors_palette=default_colors_palette,
        load_comparison_colors=load_comparison_colors,
    )


def _feature_inputs_read_once(
    options: CircularDiagramOptions | LinearDiagramOptions,
    *,
    load_comparison_colors: bool,
    resolved_inputs: ResolvedFeatureInputs | None,
) -> ResolvedFeatureInputs:
    """Read a builder's color and visibility files once, for every assembly."""

    colors = options.colors or ColorOptions()
    return _resolve_feature_render_inputs(
        color_table=colors.color_table,
        color_table_file=colors.color_table_file,
        default_colors=colors.default_colors,
        default_colors_palette=colors.default_colors_palette,
        default_colors_file=colors.default_colors_file,
        feature_visibility_table=options.feature_visibility_table,
        feature_visibility_table_file=options.feature_visibility_table_file,
        load_comparison_colors=load_comparison_colors,
        resolved_inputs=resolved_inputs,
    )


def _linear_has_comparisons(
    *,
    blast_files: Sequence[str] | None,
    linear_comparisons: Sequence[LinearComparison] | None,
    protein_comparisons: Sequence[DataFrame] | None,
    collinearity_blocks: CollinearityResult | Sequence[CollinearityBlock] | None,
    losat_search: LosatSearchOptions | None,
) -> bool:
    return bool(
        blast_files
        or linear_comparisons
        or protein_comparisons
        or collinearity_blocks
        or losatp_analysis_mode(losat_search) != LOSATP_NO_SEARCH_MODE
    )


def _web_safe_cache_filename(name: object, fallback: str = "losat") -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(name or "")).strip("_")
    return cleaned or fallback


def _web_normalize_cache_label(label: object, fallback: str) -> str:
    base = str(label or "").strip() or str(fallback or "")
    dotted = re.sub(r"\.+", ".", re.sub(r"[\s/]+", ".", base)).strip(".")
    return _web_safe_cache_filename(
        dotted,
        _web_safe_cache_filename(fallback, "losat"),
    )


def _linear_losat_cache_filenames(
    records: Sequence[SeqRecord],
    presentations: Sequence[RecordPresentation] | None,
    pairs: Sequence[tuple[int, int]] | None = None,
) -> tuple[str, ...]:
    """Raw TSV names of the displayed pairs (consecutive records by default)."""

    def label(index: int) -> str:
        record = records[index]
        presentation = presentations[index] if presentations is not None else None
        fallback = f"seq_{index + 1}"
        return _web_normalize_cache_label(
            str((presentation.label if presentation is not None else None) or "").strip()
            or str(record.id or "").strip()
            or fallback,
            fallback,
        )

    displayed = (
        pairs
        if pairs is not None
        else tuple((index, index + 1) for index in range(max(0, len(records) - 1)))
    )
    return tuple(
        f"{label(query)}.{label(subject)}.losatp.tsv" for query, subject in displayed
    )


def project_collinearity_frames(
    result: CollinearityResult,
    records: Sequence[SeqRecord | RecordExtent],
    *,
    color_mode: CollinearityColorMode,
    search_scope: CollinearitySearchScope,
    comparison_pairs: Sequence[tuple[int, int]] | None,
) -> ProteinComparisonFrames:
    """The comparisons a Linear diagram draws for collinearity blocks.

    Without ``comparison_pairs`` the blocks give one ordered frame per adjacent
    record pair; with them, one comparison per listed pair. A pair without a
    block (such as a pair with a record that has no CDS protein) has an empty
    frame either way (OV-3493).
    """

    if comparison_pairs is None:
        return ProteinComparisonFrames(
            ordered=tuple(
                convert_collinearity_blocks_to_comparisons(
                    result,
                    records=records,
                    color_mode=color_mode,
                    search_scope=search_scope,
                )
            )
        )
    pair_comparisons = convert_collinearity_blocks_to_pair_comparisons(
        result,
        records=records,
        color_mode=color_mode,
        search_scope=search_scope,
    )
    return ProteinComparisonFrames(
        pairs=tuple(
            LinearComparison(
                query_index,
                subject_index,
                pair_comparisons.get((query_index, subject_index), empty_collinearity_comparison()),
                protein_matches=True,
            )
            for query_index, subject_index in sorted(set(comparison_pairs))
        )
    )


@dataclass(frozen=True)
class ProteinComparisonAnalysis:
    """A protein analysis, the comparisons it draws, and its raw-cache writes.

    ``comparisons`` is a direct field, so the stages that draw it can key it
    by this stage. The caller replays ``cache_writes`` (writes into a fork of
    the request's raw cache) on its cache on a build and on a hit, since
    ``session_entries()`` reads the display marks after the drawing.
    """

    result: ProteinBlastpResult | CollinearityResult
    comparisons: ProteinComparisonFrames
    cache_writes: tuple[LosatCacheWrite, ...]


def _protein_comparison_frames(
    pairs: Sequence[tuple[int, int]] | None,
    comparisons: Sequence[DataFrame],
) -> ProteinComparisonFrames:
    """An analysis's comparisons: one per listed pair, else consecutive ordered frames."""

    if pairs is None:
        return ProteinComparisonFrames(ordered=tuple(comparisons))
    return ProteinComparisonFrames(
        pairs=tuple(
            LinearComparison(query_index, subject_index, matches, protein_matches=True)
            for (query_index, subject_index), matches in zip(pairs, comparisons, strict=True)
        )
    )


def _invoke_protein_analysis_helper(
    mode: ProteinBlastpMode,
    records: Sequence[SeqRecord],
    *,
    losatp_bin: str,
    ncbi_blastp_bin: str | None,
    losatp_threads: int | None,
    pairwise_max_hits: int,
    candidate_limit: int | None,
    orthogroup_membership_mode: OrthogroupMembershipMode,
    orthogroup_member_max_hits: int | None,
    max_paralog_links_per_orthogroup: int,
    thresholds: ComparisonThresholds,
    collinearity_params: LosslessCollinearityParameters | None,
    collinearity_unit_mode: CollinearityUnitMode | str,
    collinearity_anchor_mode: CollinearityAnchorMode,
    collinearity_search_scope: CollinearitySearchScope,
    collinearity_color_mode: CollinearityColorMode,
    collinear_infer_orthogroups: bool,
    row_comparison_pairs: Sequence[tuple[int, int]] | None,
    cache_state: LosatpCacheState | None,
    protein_extraction: ProteinExtractionResult | None,
    feature_visibility_rules: list[dict[str, object]] | None,
    cache_filenames: Sequence[str] | None,
    pairwise_pairs: Sequence[tuple[int, int]] | None = None,
    match_extent: LosatpMatchExtent = "cds",
) -> ProteinComparisonAnalysis:
    """The ``protein_analysis`` stage: one analysis-helper call on a fork of the raw cache.

    ``pairwise_pairs`` and ``match_extent`` apply to the ``pairwise`` mode."""

    losatp_cache = (
        LosatpCacheManager.from_state(cache_state) if cache_state is not None else None
    )
    result: ProteinBlastpResult | CollinearityResult
    comparisons: ProteinComparisonFrames
    if mode == "pairwise":
        result = build_pairwise_protein_blastp_comparisons(
            records,
            pairs=pairwise_pairs,
            losatp_bin=losatp_bin,
            ncbi_blastp_bin=ncbi_blastp_bin,
            losatp_threads=losatp_threads,
            max_hits=pairwise_max_hits,
            candidate_limit=candidate_limit,
            thresholds=thresholds,
            match_extent=match_extent,
            losatp_cache=losatp_cache,
            protein_extraction=protein_extraction,
            feature_visibility_rules=feature_visibility_rules,
            cache_filenames=cache_filenames,
        )
        comparisons = _protein_comparison_frames(pairwise_pairs, result.comparisons)
    elif mode == "orthogroup":
        result = build_rbh_orthogroup_protein_blastp_comparisons(
            records,
            losatp_bin=losatp_bin,
            ncbi_blastp_bin=ncbi_blastp_bin,
            losatp_threads=losatp_threads,
            candidate_limit=candidate_limit,
            orthogroup_membership_mode=orthogroup_membership_mode,
            orthogroup_member_max_hits=orthogroup_member_max_hits,
            max_related_edges_per_orthogroup=max_paralog_links_per_orthogroup,
            evalue=thresholds.evalue,
            bitscore=thresholds.bitscore,
            identity=thresholds.identity,
            alignment_length=thresholds.alignment_length,
            losatp_cache=losatp_cache,
            protein_extraction=protein_extraction,
            feature_visibility_rules=feature_visibility_rules,
            cache_filenames=cache_filenames,
            comparison_pairs=row_comparison_pairs,
        )
        comparisons = _protein_comparison_frames(row_comparison_pairs, result.comparisons)
    elif mode == "collinear":
        result = build_orthogroup_collinearity_blocks(
            records,
            infer_orthogroups=collinear_infer_orthogroups,
            losatp_bin=losatp_bin,
            ncbi_blastp_bin=ncbi_blastp_bin,
            losatp_threads=losatp_threads,
            candidate_limit=candidate_limit,
            orthogroup_membership_mode=orthogroup_membership_mode,
            orthogroup_member_max_hits=orthogroup_member_max_hits,
            max_paralog_links_per_orthogroup=max_paralog_links_per_orthogroup,
            evalue=thresholds.evalue,
            bitscore=thresholds.bitscore,
            identity=thresholds.identity,
            alignment_length=thresholds.alignment_length,
            params=collinearity_params,
            unit_mode=collinearity_unit_mode,
            edge_mode=collinearity_anchor_mode,
            search_scope=collinearity_search_scope,
            comparison_pairs=row_comparison_pairs,
            losatp_cache=losatp_cache,
            protein_extraction=protein_extraction,
            feature_visibility_rules=feature_visibility_rules,
            cache_filenames=cache_filenames,
        )
        comparisons = project_collinearity_frames(
            result,
            records,
            color_mode=collinearity_color_mode,
            search_scope=collinearity_search_scope,
            comparison_pairs=row_comparison_pairs,
        )
    else:
        raise ValidationError(f"Unsupported protein analysis mode: {mode!r}.")
    return ProteinComparisonAnalysis(
        result, comparisons, losatp_cache.writes if losatp_cache is not None else ()
    )


def _shows_identity_labels(record_features: Sequence[ResolvedRecordFeatureInputs]) -> bool:
    """Whether an identity-addressed edit shows a label outside the display scope."""
    return any(
        override.label_visibility == "on"
        for inputs in record_features
        for override in inputs.overrides.values()
    )


def _assembly_config(inputs: DiagramAssemblyInputs) -> GbdrawConfig:
    """The config an assembly draws with: refused unless it is a ``GbdrawConfig``."""

    if not isinstance(inputs.cfg, GbdrawConfig):
        raise ValidationError("cfg must be GbdrawConfig")
    return inputs.cfg


def _comparison_thresholds(inputs: CircularAssemblyInputs | LinearAssemblyInputs) -> ComparisonThresholds:
    """The validated comparison and conservation thresholds of an assembly."""

    return ComparisonThresholds(
        evalue=inputs.evalue,
        bitscore=inputs.bitscore,
        identity=inputs.identity,
        alignment_length=inputs.alignment_length,
    )


def _assembly_feature_inputs(inputs: DiagramAssemblyInputs, *, load_comparison_colors: bool) -> ResolvedFeatureInputs:
    """The colors and feature visibility an assembly draws with: read from its inputs, or as the planner resolved them."""

    return _resolve_feature_render_inputs(
        color_table=inputs.color_table,
        color_table_file=inputs.color_table_file,
        default_colors=inputs.default_colors,
        default_colors_palette=inputs.default_colors_palette,
        default_colors_file=inputs.default_colors_file,
        feature_visibility_table=inputs.feature_visibility_table,
        feature_visibility_table_file=inputs.feature_visibility_table_file,
        load_comparison_colors=load_comparison_colors,
        resolved_inputs=inputs._resolved_feature_inputs,
    )


def _assembly_depth_tracks(
    records: Sequence[SeqRecord],
    inputs: DiagramAssemblyInputs,
    *,
    depth_track_heights: Sequence[float | str | None] | None,
) -> ResolvedDepthTracks | None:
    """The depth tracks of ``records``, record by record, and the input's Depth track count: as the planner resolved
    them, else from the depth inputs.

    Linear diagrams take the track heights; Circular diagrams size depth tracks by their slots and pass None.
    """

    return inputs._resolved_depth_tracks or freeze_depth_tracks(
        depth_track_cells(records, inputs, depth_track_heights=depth_track_heights)
    )


def _validate_track_configs(cfg: GbdrawConfig) -> None:
    """Refuse a GC content or depth config the tracks cannot draw."""

    _validate_gc_content_config(cfg.objects.gc_content)
    _validate_depth_config(cfg.objects.depth)


def _selected_features(inputs: DiagramAssemblyInputs) -> Sequence[str]:
    """The feature types an assembly draws: as given, else the default types."""

    return DEFAULT_SELECTED_FEATURES if inputs.selected_features_set is None else inputs.selected_features_set


def _assembly_annotations(inputs: DiagramAssemblyInputs) -> ResolvedAnnotationBundle | AnnotationOptions | None:
    """The annotations an assembly draws: as the planner resolved them, else the options to resolve."""

    return inputs._resolved_annotations if inputs._resolved_annotations is not None else inputs.annotation_options


def _depth_window_step(inputs: DiagramAssemblyInputs, window: int, step: int) -> tuple[int, int]:
    """The depth window and step for a GC window and step, unless the inputs set them."""

    return _resolve_depth_window_step(
        window=window,
        step=step,
        depth_window=inputs.depth_window,
        depth_step=inputs.depth_step,
    )


def _gc_configurators(
    inputs: DiagramAssemblyInputs,
    profile: RenderProfile,
    default_colors: DataFrame,
    window: int,
    step: int,
) -> tuple[GcContentConfigurator, GcSkewConfigurator]:
    """The GC content and GC skew configurators at one window and step."""

    return (
        GcContentConfigurator(
            window=window,
            step=step,
            dinucleotide=inputs.dinucleotide,
            profile=profile,
            default_colors_df=default_colors,
        ),
        GcSkewConfigurator(
            window=window,
            step=step,
            dinucleotide=inputs.dinucleotide,
            profile=profile,
            default_colors_df=default_colors,
        ),
    )


def _feature_configurator(
    inputs: DiagramAssemblyInputs,
    features: ResolvedFeatureInputs,
    profile: RenderProfile,
    canvas_config: CircularCanvasConfigurator | LinearCanvasConfigurator,
    record_features: tuple[ResolvedRecordFeatureInputs, ...],
) -> FeatureDrawingConfigurator:
    """The feature configurator of an assembly, from its resolved colors and feature visibility.

    It holds the feature part of ``record_features`` only: a stage keyed by it
    is not rebuilt for a label edit.
    """

    return FeatureDrawingConfigurator(
        color_table=features.color_table,
        default_colors=features.default_colors,
        selected_features_set=list(_selected_features(inputs)),
        profile=profile,
        feature_table=features.feature_visibility_table,
        feature_shapes=inputs.feature_shapes,
        feature_visibility_rules=features.feature_visibility_rules,
        specific_color_rules=features.specific_color_rules,
        default_color_map=features.default_color_map,
        canvas_config=canvas_config,
        record_features=feature_parts(record_features),
    )


class _LinearWrap(NamedTuple):
    """The config, record transforms and wrap summary after a Linear wrap (as given when nothing is cut)."""

    cfg: GbdrawConfig
    record_transforms: Sequence[RecordDisplayTransform] | None
    summary: LinearWrapSummary | None


class _LinearComparisonModes(NamedTuple):
    """The normalized comparison options of a Linear assembly."""

    protein_blastp_mode: str
    # The (query, subject) pairs a Pairwise search compares: the listed pairs, else on rows that do not stand one
    # record each in record order every pair of adjacent rows read from the upper row (OV-3870); None for the
    # consecutive records.
    protein_pairs: tuple[tuple[int, int], ...] | None
    pairwise_match_style: str
    collinearity_anchor_mode: CollinearityAnchorMode
    collinearity_search_scope: CollinearitySearchScope
    collinearity_color_mode: CollinearityColorMode
    orthogroup_membership_mode: OrthogroupMembershipMode
    # The displayed pairs of a Similarity groups or Collinear analysis (searched
    # or given as blocks) when a row holds several records: every pair across
    # adjacent rows (OV-2297, OV-2371, OV-3248); Pairwise reads protein_pairs.
    row_comparison_pairs: tuple[tuple[int, int], ...] | None


class _LinearAssembly(NamedTuple):
    """What the parts of one Linear assembly read: the records and inputs as given, with the checked thresholds and
    the normalized comparison options."""

    records: Sequence[SeqRecord]
    inputs: LinearAssemblyInputs
    layout: LinearMultiRecordOptions | None
    record_presentations: Sequence[RecordPresentation] | None
    thresholds: ComparisonThresholds
    modes: _LinearComparisonModes


class _LinearTracks(NamedTuple):
    """The track stack of a Linear assembly and the config whose show flags it sets."""

    cfg: GbdrawConfig
    record_depth_tracks: list[list[DepthTrackSpec]] | None
    slots: list[LinearTrackSlot] | None
    axis_index: int | None
    show_depth: bool


class _LinearComparisons(NamedTuple):
    """The protein comparisons, orthogroups and collinearity a Linear assembly draws, with the ordered frames and
    explicit pairs as the reply metadata and the canvas read them."""

    frames: ProteinComparisonFrames | None
    orthogroups: OrthogroupResult | OrthogroupGraphResult | None
    collinearity_result: CollinearityResult | None
    protein_comparisons: tuple[DataFrame, ...] | None
    linear_comparisons: tuple[LinearComparison, ...]


class _LinearDrawingConfig(NamedTuple):
    """The configurators of a Linear drawing."""

    canvas_config: LinearCanvasConfigurator
    configurators: DiagramConfigurators
    blast_config: BlastMatchConfigurator
    pairwise_identity_legend: PairwiseIdentityLegend | None


def _checked_linear_inputs(
    records: Sequence[SeqRecord],
    inputs: LinearAssemblyInputs,
    layout: LinearMultiRecordOptions | None,
) -> ComparisonThresholds:
    """Refuse inputs of the wrong type, and a LOSAT search the request planner resolves; the thresholds."""

    _assembly_config(inputs)
    if not records:
        raise ValidationError("records is empty")
    thresholds = _comparison_thresholds(inputs)
    if layout is not None and not isinstance(layout, LinearMultiRecordOptions):
        raise ValidationError("layout must be LinearMultiRecordOptions or None")
    if inputs.linear_comparisons is not None and not all(
        isinstance(item, LinearComparison) for item in inputs.linear_comparisons
    ):
        raise ValidationError("linear_comparisons must contain LinearComparison values")
    if inputs.losat_search is not None and not isinstance(inputs.losat_search, LosatSearchOptions):
        raise ValidationError("losat_search must be LosatSearchOptions or None")
    if inputs.losat_search is not None and inputs.losat_search.program != "losatp":
        raise ValidationError(
            f"A {inputs.losat_search.program} search is resolved by the request planner; "
            "render it with gbdraw.api.render_request().",
            diagnostic={"code": "COMPARISON_INPUT", "reason": "LOSAT_PLAN"},
        )
    return thresholds


def _linear_wrap(
    records: Sequence[SeqRecord],
    inputs: LinearAssemblyInputs,
    layout: LinearMultiRecordOptions | None,
    record_transforms: Sequence[RecordDisplayTransform] | None,
) -> _LinearWrap:
    """Cut the records into rows when the config sets a wrap length that cuts one, refusing what rows cannot draw."""

    cfg = inputs.cfg
    wrap_length = cfg.canvas.linear.wrap_length
    row_length = resolve_wrap_length(wrap_length, [len(record.seq) for record in records])
    if row_length is None:
        return _LinearWrap(cfg, record_transforms, None)
    refuse_undrawable_wrap(
        cfg,
        resolve_record_row_positions(records, layout.multi_record_positions if layout is not None else None)[1],
        wrap_blocking_inputs(
            blast_files=inputs.blast_files,
            linear_comparisons=inputs.linear_comparisons,
            protein_comparisons=inputs.protein_comparisons,
            orthogroups=inputs.orthogroups,
            collinearity_blocks=inputs.collinearity_blocks,
            losat_search=inputs.losat_search,
            similarity_alignment=inputs.similarity_alignment,
        ),
        row_length=row_length,
        records=records,
        # The anchor decides the x of the records it places; the assembly refuses what it cannot wrap.
        translations=_unplaced_translations(records, layout, inputs._feature_anchor),
    )
    record_transforms, summary = resolve_wrap(wrap_length, records, record_transforms)
    # Rows carry their ruler on the axis: there is no other place for it.
    cfg = replace(cfg, canvas=replace(cfg.canvas, linear=replace(cfg.canvas.linear, ruler_on_axis=True)))
    return _LinearWrap(cfg, record_transforms, summary)


def _linear_protein_pairs(
    records: Sequence[SeqRecord],
    inputs: LinearAssemblyInputs,
    layout: LinearMultiRecordOptions | None,
) -> tuple[tuple[int, int], ...] | None:
    """The record pairs a LOSAT search lists, refused unless each connects two records in adjacent rows."""

    if inputs.losat_search is None or inputs.losat_search.pairs is None:
        return None
    normalized_pairs: list[tuple[int, int]] = []
    for query_index, subject_index in inputs.losat_search.pairs:
        if query_index >= len(records) or subject_index >= len(records):
            raise ValidationError("pairs contains an out-of-range record index")
        if query_index == subject_index:
            raise ValidationError("pairs cannot compare a record to itself")
        normalized_pairs.append((query_index, subject_index))
    if len(set(normalized_pairs)) != len(normalized_pairs):
        raise ValidationError("pairs must not contain duplicates")
    _ordered_indices, pair_rows = resolve_record_row_positions(
        records,
        layout.multi_record_positions if layout is not None else None,
    )
    for query_index, subject_index in normalized_pairs:
        if abs(pair_rows[query_index] - pair_rows[subject_index]) != 1:
            raise ValidationError(
                "pairs must connect records in adjacent rows: "
                f"query=#{query_index + 1} row={pair_rows[query_index] + 1}, "
                f"subject=#{subject_index + 1} row={pair_rows[subject_index] + 1}."
            )
    return tuple(normalized_pairs)


def _refuse_pairs_of_two_sources(
    protein_pairs: Sequence[tuple[int, int]] | None,
    linear_comparisons: Sequence[LinearComparison] | None,
) -> None:
    """Refuse a record pair that a given comparison and the LOSATP search both name; others draw side by side
    (OV-3688), as nucleotide searches append theirs to the given comparisons."""

    given = {
        frozenset((item.query_record_index, item.subject_record_index)) for item in linear_comparisons or ()
    }
    for query_index, subject_index in protein_pairs or ():
        if frozenset((query_index, subject_index)) in given:
            first, second = sorted((query_index + 1, subject_index + 1))
            raise ValidationError(
                f"The record pair #{first} and #{second} has a comparison table and is also searched by LOSATP; "
                "give it one of them, not both (list the search pairs without it).",
                diagnostic={"code": "COMPARISON_INPUT", "reason": "LOSAT_PLAN"},
            )


def _linear_comparison_modes(
    records: Sequence[SeqRecord],
    inputs: LinearAssemblyInputs,
    layout: LinearMultiRecordOptions | None,
) -> _LinearComparisonModes:
    """The normalized comparison options, and the row pairs a computed protein analysis displays."""

    protein_blastp_mode = losatp_analysis_mode(inputs.losat_search)
    protein_pairs = _linear_protein_pairs(records, inputs, layout)
    rows = resolve_record_row_positions(records, layout.multi_record_positions if layout is not None else None)[1]
    searched_pairs = protein_pairs
    row_comparison_pairs: tuple[tuple[int, int], ...] | None = None
    if protein_blastp_mode != LOSATP_NO_SEARCH_MODE:
        # The searched edges come from the owner the Session loader reads too (OV-3883).
        search_edges = linear_search_edges(protein_blastp_mode, listed_pairs=protein_pairs, rows_by_record=rows)
        if protein_blastp_mode == LOSATP_MODE_WIRE["pairwise"]:
            protein_pairs = search_edges
            searched_pairs = losatp_job_specs(
                protein_blastp_mode, record_count=len(records), pairs=protein_pairs, infer_orthogroups=False
            )
        else:
            row_comparison_pairs = search_edges
    if inputs.collinearity_blocks is not None:
        row_comparison_pairs = grid_display_pairs(rows)
    _refuse_pairs_of_two_sources(searched_pairs, inputs.linear_comparisons)
    pairwise_match_style = normalize_pairwise_match_style(inputs.pairwise_match_style)
    anchor_mode = normalize_collinearity_anchor_mode(str(inputs.collinearity_anchor_mode))
    search_scope = normalize_collinearity_search_scope(str(inputs.collinearity_search_scope))
    color_mode = normalize_collinearity_color_mode(str(inputs.collinearity_color_mode))
    membership_mode = normalize_orthogroup_membership_mode(str(inputs.orthogroup_membership_mode))
    return _LinearComparisonModes(
        protein_blastp_mode, protein_pairs, pairwise_match_style, anchor_mode, search_scope, color_mode,
        membership_mode, row_comparison_pairs,
    )


def _refuse_linear_comparison_conflicts(
    records: Sequence[SeqRecord],
    inputs: LinearAssemblyInputs,
    protein_blastp_mode: str,
) -> None:
    """Refuse comparison inputs that exclude each other, and invalid analysis and depth sampling options."""

    if int(inputs.collinear_max_paralog_links_per_orthogroup) <= 0:
        raise ValidationError("collinear_max_paralog_links_per_orthogroup must be > 0")
    if protein_blastp_mode != LOSATP_NO_SEARCH_MODE and inputs.protein_comparisons is not None:
        raise ValidationError("Pass either a LOSATP losat_search or protein_comparisons, not both.")
    if inputs.collinearity_blocks is not None and (
        protein_blastp_mode != LOSATP_NO_SEARCH_MODE or inputs.protein_comparisons is not None or inputs.blast_files
    ):
        raise ValidationError(
            "Pass collinearity_blocks without a LOSATP losat_search, protein_comparisons, or blast_files."
        )
    if protein_blastp_mode != LOSATP_NO_SEARCH_MODE and inputs.blast_files:
        raise ValidationError("A LOSATP losat_search cannot be used with blast_files.")
    if protein_blastp_mode != LOSATP_NO_SEARCH_MODE and len(records) < 2:
        raise ValidationError("A LOSATP losat_search requires at least two records")
    if inputs.similarity_alignment is not None and not isinstance(
        inputs.similarity_alignment, SimilarityAlignmentPlan
    ):
        raise ValidationError(
            "similarity_alignment must be SimilarityAlignmentPlan or None."
        )
    _validate_positive_optional("depth_window", inputs.depth_window)
    _validate_positive_optional("depth_step", inputs.depth_step)


def _with_pairwise_match_style(cfg: GbdrawConfig, pairwise_match_style: str) -> GbdrawConfig:
    """The config with the pairwise match style: the option's, or the config's own when the option is ``ribbon``."""

    if pairwise_match_style == "ribbon":
        pairwise_match_style = normalize_pairwise_match_style(str(cfg.objects.blast_match.style))
    return replace(
        cfg,
        objects=replace(
            cfg.objects,
            blast_match=replace(
                cfg.objects.blast_match,
                style=pairwise_match_style,
            ),
        ),
    )


def _linear_tracks(cfg: GbdrawConfig, records: Sequence[SeqRecord], inputs: LinearAssemblyInputs) -> _LinearTracks:
    """The depth tracks and track slots of a Linear assembly; the slots, else the depth input, set the show flags."""

    resolved_depth_tracks = _assembly_depth_tracks(records, inputs, depth_track_heights=inputs.depth_track_heights)
    record_depth_tracks = thaw_depth_tracks(resolved_depth_tracks)
    parsed_linear_track_slots = _parse_linear_track_slot_inputs(inputs.linear_track_slots)
    resolved_linear_track_axis_index = _validate_linear_track_axis_index(
        inputs.linear_track_axis_index,
        parsed_linear_track_slots,
    )
    if parsed_linear_track_slots is not None:
        show_depth = _slots_have_renderer(parsed_linear_track_slots, "depth")
        show_gc = _slots_have_renderer(parsed_linear_track_slots, "dinucleotide_content")
        show_skew = _slots_have_renderer(parsed_linear_track_slots, "dinucleotide_skew")
        if show_depth:
            if resolved_depth_tracks is None:
                raise ValidationError(
                    "A linear depth track slot requires a depth_table, depth_file, or depth_track input."
                )
            # The input's Depth tracks, as in Circular: a slot of a track no drawn record has rows of draws nothing.
            parsed_linear_track_slots = _stack_without_depth_cells(
                parsed_linear_track_slots, depth_track_indices(record_depth_tracks), resolved_depth_tracks.track_count
            )
            show_depth = _slots_have_renderer(parsed_linear_track_slots, "depth")
        cfg = replace(
            cfg,
            canvas=replace(
                cfg.canvas,
                show_depth=show_depth,
                show_gc=show_gc,
                show_skew=show_skew,
            ),
        )
    else:
        if cfg.canvas.show_depth and record_depth_tracks is None:
            raise ValidationError("show_depth requires a depth_table, depth_file, or depth_track input.")
        show_depth = record_depth_tracks is not None
        if show_depth != bool(cfg.canvas.show_depth):
            cfg = replace(cfg, canvas=replace(cfg.canvas, show_depth=show_depth))
    return _LinearTracks(cfg, record_depth_tracks, parsed_linear_track_slots, resolved_linear_track_axis_index, show_depth)


def _linear_protein_analysis(
    assembly: _LinearAssembly,
    features: ResolvedFeatureInputs,
    mode: ProteinBlastpMode,
    cache_filenames: Sequence[str],
    pairwise_pairs: Sequence[tuple[int, int]] | None = None,
) -> ProteinComparisonAnalysis:
    """Run (or read from the cache) the protein analysis of ``mode`` on the records, replaying its cache writes."""

    inputs, modes = assembly.inputs, assembly.modes
    runtime = inputs.losat_search.runtime if inputs.losat_search is not None else LosatRuntimeOptions()
    analysis = render_stage(
        "protein_analysis",
        _invoke_protein_analysis_helper,
        mode,
        assembly.records,
        pairwise_pairs=pairwise_pairs,
        losatp_bin=runtime.losat_executable or AUTOMATIC_LOSAT_BIN,
        ncbi_blastp_bin=runtime.ncbi_blast_executable,
        losatp_threads=runtime.threads,
        pairwise_max_hits=(
            inputs.losat_search.losatp_max_hits if inputs.losat_search is not None else 5
        ),
        match_extent=(
            inputs.losat_search.losatp_match_extent if inputs.losat_search is not None else "cds"
        ),
        candidate_limit=(
            inputs.losat_search.losatp_max_target_seqs if inputs.losat_search is not None else None
        ),
        orthogroup_membership_mode=modes.orthogroup_membership_mode,
        orthogroup_member_max_hits=(
            inputs.losat_search.losatp_member_max_hits if inputs.losat_search is not None else None
        ),
        max_paralog_links_per_orthogroup=int(
            inputs.collinear_max_paralog_links_per_orthogroup
        ),
        thresholds=assembly.thresholds,
        collinearity_params=inputs.collinearity_params,
        collinearity_unit_mode=inputs.collinearity_unit_mode,
        collinearity_anchor_mode=modes.collinearity_anchor_mode,
        collinearity_search_scope=modes.collinearity_search_scope,
        collinearity_color_mode=modes.collinearity_color_mode,
        collinear_infer_orthogroups=inputs.collinear_infer_orthogroups,
        row_comparison_pairs=modes.row_comparison_pairs,
        cache_state=inputs.losatp_cache.state() if inputs.losatp_cache is not None else None,
        protein_extraction=inputs.protein_extraction,
        feature_visibility_rules=features.feature_visibility_rules,
        cache_filenames=cache_filenames,
    )
    if inputs.losatp_cache is not None:
        inputs.losatp_cache.apply_writes(analysis.cache_writes)
    return analysis


def _linear_protein_frames(
    assembly: _LinearAssembly,
    features: ResolvedFeatureInputs,
) -> tuple[ProteinComparisonFrames | None, OrthogroupResult | OrthogroupGraphResult | None, CollinearityResult | None]:
    """The protein frames, orthogroups and collinearity of a Linear assembly: the given comparisons or collinearity
    blocks, else those of the LOSATP analysis the search asks for, else none."""

    records, inputs, modes = assembly.records, assembly.inputs, assembly.modes
    if inputs.protein_comparisons is not None:
        return ProteinComparisonFrames(ordered=tuple(inputs.protein_comparisons)), inputs.orthogroups, None
    if inputs.collinearity_blocks is not None:
        if isinstance(inputs.collinearity_blocks, CollinearityResult):
            collinearity_result = inputs.collinearity_blocks
        else:
            collinearity_result = CollinearityResult(blocks=tuple(inputs.collinearity_blocks))
        frames = render_stage(
            "collinearity_projection",
            project_collinearity_frames,
            collinearity_result,
            tuple(records),
            color_mode=modes.collinearity_color_mode,
            search_scope=modes.collinearity_search_scope,
            comparison_pairs=modes.row_comparison_pairs,
        )
        orthogroups = (
            collinearity_result.orthogroups if collinearity_result.orthogroups is not None else inputs.orthogroups
        )
        return frames, orthogroups, collinearity_result
    presentations = assembly.record_presentations
    if modes.protein_blastp_mode == "pairwise":
        # The listed pairs, else a row layout's pairs, else consecutive records;
        # one plan for every pair, so records of one file share a database.
        cache_filenames = _linear_losat_cache_filenames(records, presentations, modes.protein_pairs)
        analysis = _linear_protein_analysis(assembly, features, "pairwise", cache_filenames, modes.protein_pairs)
        return analysis.comparisons, inputs.orthogroups, None
    if modes.protein_blastp_mode == "orthogroup":
        cache_filenames = _linear_losat_cache_filenames(records, presentations, modes.row_comparison_pairs)
        analysis = _linear_protein_analysis(assembly, features, "orthogroup", cache_filenames)
        return analysis.comparisons, cast(ProteinBlastpResult, analysis.result).orthogroups, None
    if modes.protein_blastp_mode == "collinear":
        cache_filenames = _linear_losat_cache_filenames(records, presentations)
        analysis = _linear_protein_analysis(assembly, features, "collinear", cache_filenames)
        collinearity_result = cast(CollinearityResult, analysis.result)
        return analysis.comparisons, collinearity_result.orthogroups, collinearity_result
    return None, inputs.orthogroups, None


def _linear_comparisons(
    assembly: _LinearAssembly,
    features: ResolvedFeatureInputs,
) -> _LinearComparisons:
    """The comparisons a Linear assembly draws and reports."""

    frames, orthogroups, collinearity_result = _linear_protein_frames(assembly, features)
    return _LinearComparisons(
        frames,
        orthogroups,
        collinearity_result,
        frames.ordered if frames is not None else None,
        (
            *(assembly.inputs.linear_comparisons or ()),
            *(frames.pairs if frames is not None else ()),
        ),
    )


def _linear_drawing_config(
    assembly: _LinearAssembly,
    record_transforms: Sequence[RecordDisplayTransform] | None,
    profile: LinearRenderProfile,
    features: ResolvedFeatureInputs,
    tracks: _LinearTracks,
    comparisons: _LinearComparisons,
) -> _LinearDrawingConfig:
    """The canvas, feature, track, comparison and legend configurators of a Linear drawing."""

    records, inputs, modes, thresholds = assembly.records, assembly.inputs, assembly.modes, assembly.thresholds
    seq_len_dict = create_dict_for_sequence_lengths(records)
    # Use raw records to avoid collapsing lengths when IDs are duplicated.
    auto_window, auto_step = record_sliding_windows("linear", [len(record.seq) for record in records], tracks.cfg)[0]
    window = auto_window if inputs.window is None else inputs.window
    step = auto_step if inputs.step is None else inputs.step
    depth_window, depth_step = _depth_window_step(inputs, int(window), int(step))
    blast_config = BlastMatchConfigurator(
        evalue=thresholds.evalue,
        bitscore=thresholds.bitscore,
        identity=thresholds.identity,
        alignment_length=thresholds.alignment_length,
        sequence_length_dict=seq_len_dict,
        profile=profile,
        default_colors_df=features.default_colors,
    )
    additional_color_modes = (
        {modes.collinearity_color_mode}
        if inputs.collinearity_blocks is not None or modes.protein_blastp_mode == "collinear"
        else None
    )
    protein_identity_legend = pairwise_identity_legend_from_comparisons(
        blast_config,
        comparisons.protein_comparisons,
        additional_color_modes=additional_color_modes,
    )
    canvas_config = LinearCanvasConfigurator(
        num_of_entries=len(records),
        # The canvas sizes what it draws: one row of a wrapped record.
        longest_genome=max(
            drawn_axis_length(record, record_transforms[index] if record_transforms is not None else None)
            for index, record in enumerate(records)
        ),
        profile=profile,
        legend=inputs.legend,
        output_prefix=inputs.output_prefix,
        has_comparisons=bool(inputs.blast_files or comparisons.linear_comparisons or comparisons.protein_comparisons),
        depth_track_count=max(1, depth_track_count(tracks.record_depth_tracks)),
        depth_track_heights=_depth_track_heights_from_specs(tracks.record_depth_tracks),
    )
    feature_config = _feature_configurator(
        inputs, features, profile, canvas_config, inputs._resolved_record_features
    )
    gc_config, skew_config = _gc_configurators(inputs, profile, features.default_colors, window, step)
    depth_config = (
        DepthConfigurator(window=depth_window, step=depth_step, profile=profile) if tracks.show_depth else None
    )
    configurators = DiagramConfigurators(
        feature=feature_config, gc=gc_config, skew=skew_config, depth=depth_config,
        legend=LegendDrawingConfigurator(profile=profile, canvas_config=canvas_config),
        record_features=inputs._resolved_record_features,
    )
    return _LinearDrawingConfig(canvas_config, configurators, blast_config, protein_identity_legend)


def _draw_linear_records(
    assembly: _LinearAssembly,
    record_transforms: Sequence[RecordDisplayTransform] | None,
    profile: LinearRenderProfile,
    features: ResolvedFeatureInputs,
    tracks: _LinearTracks,
    comparisons: _LinearComparisons,
) -> Drawing:
    """The Linear drawing of the records: the plot title, the configurators, then the assembly of the canvas."""

    records, inputs, cfg = assembly.records, assembly.inputs, tracks.cfg
    normalized_plot_title = _normalize_plot_title(inputs.plot_title)
    normalized_plot_title_position = _resolve_linear_plot_title_position(str(inputs.plot_title_position))
    resolved_plot_title_font_size = _resolve_plot_title_font_size(inputs.plot_title_font_size)
    drawing = _linear_drawing_config(assembly, record_transforms, profile, features, tracks, comparisons)
    return assemble_linear_diagram(
        canvas_config=drawing.canvas_config,
        configurators=drawing.configurators,
        blast_config=drawing.blast_config,
        record_inputs=LinearRecordInputs(
            records=list(records),
            record_transforms=record_transforms,
            record_presentations=assembly.record_presentations,
            linear_layout=assembly.layout,
        ),
        track_inputs=LinearTrackInputs(
            record_depth_tracks=tracks.record_depth_tracks,
            feature_density_tracks=tuple(inputs.feature_density_tracks or ()),
            feature_density_windows=feature_density_windows(
                [len(record.seq) for record in records], cfg, window=inputs.window, step=inputs.step
            ),
            linear_track_slots=tracks.slots,
            linear_track_axis_index=tracks.axis_index,
            annotations=_assembly_annotations(inputs),
        ),
        comparison_inputs=LinearComparisonInputs(
            blast_files=list(inputs.blast_files) if inputs.blast_files else None,
            linear_comparisons=list(inputs.linear_comparisons) if inputs.linear_comparisons else None,
            protein_comparisons=comparisons.frames,
            orthogroups=comparisons.orthogroups,
            pairwise_identity_legend=drawing.pairwise_identity_legend,
        ),
        alignment=LinearAlignmentInputs(
            inputs.similarity_alignment, inputs._alignment_anchor_centers, inputs._feature_anchor
        ),
        composition=_composition_inputs(
            cfg, _linear_plot_title_content(cfg, normalized_plot_title, resolved_plot_title_font_size), normalized_plot_title_position
        ),
        label_rooms=inputs._label_rooms,
    )


def _linear_build_result(
    canvas: Drawing,
    comparisons: _LinearComparisons,
    wrap_summary: LinearWrapSummary | None,
) -> LinearDiagramBuildResult:
    """The drawing with the analysis values that produced it and what its assembly recorded on it."""

    return LinearDiagramBuildResult(
        drawing=canvas,
        metadata=LinearDiagramMetadata(
            protein_comparisons=comparisons.protein_comparisons,
            linear_comparisons=comparisons.linear_comparisons,
            orthogroups=comparisons.orthogroups,
            collinearity_result=comparisons.collinearity_result,
            comparison_warnings=getattr(canvas, "_gbdraw_comparison_record_id_warnings", ()),
            comparison_tallies=getattr(canvas, "_gbdraw_comparison_tallies", ()),
            record_captions_left_out=getattr(canvas, "_gbdraw_record_captions_left_out", ()),
            wrap=wrap_summary,
            record_translations=tuple(
                LinearRecordTranslation(record_key=key, x=x, y=y)
                for key, x, y in getattr(canvas, "_gbdraw_record_translations", ())
            ),
        ),
    )


def assemble_linear_diagram_from_records(
    records: Sequence[SeqRecord],
    inputs: LinearAssemblyInputs,
    *,
    layout: LinearMultiRecordOptions | None = None,
    _record_transforms: Sequence[RecordDisplayTransform] | None = None,
    _record_presentations: Sequence[RecordPresentation] | None = None,
    _return_build_result: bool = False,
) -> Drawing | LinearDiagramBuildResult:
    """Builds and assembles a linear diagram for the given records.

    This is a convenience wrapper that builds internal configurators/canvas objects and
    returns the assembled SVG canvas.
    ``DiagramAssemblyInputs`` says how omitted color and feature inputs resolve.
    """
    thresholds = _checked_linear_inputs(records, inputs, layout)
    wrap = _linear_wrap(records, inputs, layout, _record_transforms)
    modes = _linear_comparison_modes(records, inputs, layout)
    _refuse_linear_comparison_conflicts(records, inputs, modes.protein_blastp_mode)
    features = _assembly_feature_inputs(
        inputs,
        load_comparison_colors=_linear_has_comparisons(
            blast_files=inputs.blast_files,
            linear_comparisons=inputs.linear_comparisons,
            protein_comparisons=inputs.protein_comparisons,
            collinearity_blocks=inputs.collinearity_blocks,
            losat_search=inputs.losat_search,
        ),
    )
    tracks = _linear_tracks(_with_pairwise_match_style(wrap.cfg, modes.pairwise_match_style), records, inputs)
    _validate_track_configs(tracks.cfg)
    profile = LinearRenderProfile(
        tracks.cfg, identity_label_overrides=_shows_identity_labels(inputs._resolved_record_features)
    )
    assembly = _LinearAssembly(records, inputs, layout, _record_presentations, thresholds, modes)
    comparisons = _linear_comparisons(assembly, features)
    canvas = _draw_linear_records(assembly, wrap.record_transforms, profile, features, tracks, comparisons)
    build_result = _linear_build_result(canvas, comparisons, wrap.summary)
    bind_export_wrap(canvas, wrap.summary)
    return build_result if _return_build_result else canvas


def _validate_circular_sizes(inputs: CircularAssemblyInputs) -> None:
    """Refuse a depth sampling, conservation ring or centre size that no Circular figure draws."""

    _validate_positive_optional("depth_window", inputs.depth_window)
    _validate_positive_optional("depth_step", inputs.depth_step)
    _validate_positive_float_optional("conservation_ring_width", inputs.conservation_ring_width)
    _validate_positive_float_optional("conservation_ring_gap", inputs.conservation_ring_gap)
    _validate_nonnegative_float_optional("center_reserved_radius", inputs.center_reserved_radius)


def _with_conservation_slots(
    slots: list[CircularTrackSlot] | None,
    conservation_tracks: Sequence[ConservationTrack],
    inputs: CircularAssemblyInputs,
    cfg: GbdrawConfig,
    *,
    axis_index: int | None,
    show_depth: bool,
    depth_track_count: int,
    show_gc: bool,
    show_skew: bool,
) -> list[CircularTrackSlot]:
    """The stack that draws the conservation tracks: the stack's own conservation slots with the tracks' sizes, else
    one slot per track inserted at the axis of the stack (the default stack when there is none yet)."""

    if _circular_slots_define_renderer(slots, "sequence_conservation"):
        return _apply_conservation_track_params_to_slots(
            slots or (),
            conservation_tracks,
            cfg=cfg,
            conservation_ring_width=inputs.conservation_ring_width,
            conservation_ring_gap=inputs.conservation_ring_gap,
        )
    conservation_slots = _conservation_slots_for_tracks(
        conservation_tracks,
        cfg=cfg,
        conservation_ring_width=inputs.conservation_ring_width,
        conservation_ring_gap=inputs.conservation_ring_gap,
    )
    if slots is None:
        slots = default_circular_track_slots(
            show_ticks=bool(cfg.objects.scale.show),
            show_depth=show_depth,
            depth_track_count=depth_track_count,
            show_gc=show_gc,
            show_skew=show_skew,
            dinucleotide=inputs.dinucleotide,
        )
    return _insert_conservation_slots(slots, conservation_slots, axis_index=axis_index)


class _CircularTracks(NamedTuple):
    """The track stack of a Circular record, or the one every record of a Multi-Record Canvas draws, and the show
    flags it resolves."""

    slots: list[CircularTrackSlot] | None
    implicit: bool
    axis_index: int | None
    show_depth: bool
    show_gc: bool
    show_skew: bool
    available_depth_track_count: int


def _circular_tracks(
    cfg: GbdrawConfig,
    inputs: CircularAssemblyInputs,
    record_depth_tracks: Sequence[Sequence[DepthTrackSpec]] | None,
    precomputed_depth_tracks: Sequence[DepthTrackData] | None = None,
    *,
    depth_track_count_value: int,
    missing_depth_message: str,
) -> tuple[GbdrawConfig, _CircularTracks]:
    """The track stack of one Circular record or of every record of a Multi-Record Canvas; explicit slots override
    the show flags the canvas sizes by.

    ``depth_track_count_value`` is the input's Depth track count (``DepthTrackCells.track_count``), whichever records
    hold rows of each track: the stack has a slot for each, and a track no record here has rows of draws nothing
    (``_stack_without_depth_cells``). A single record of a canvas passes the depth data its record context carries
    (``precomputed_depth_tracks``). A depth slot without depth input is refused with ``missing_depth_message``, which
    names the depth inputs of the caller.
    """

    parsed_circular_track_slots = _parse_circular_track_slot_inputs(inputs.circular_track_slots)
    implicit_track_stack = parsed_circular_track_slots is None or inputs._implicit_track_stack
    circular_track_axis_index = _validate_circular_track_axis_index(
        inputs.circular_track_axis_index,
        parsed_circular_track_slots,
    )
    show_depth, show_gc, show_skew = _resolve_circular_track_visibility(
        cfg,
        parsed_circular_track_slots,
    )
    depth_input = record_depth_tracks is not None or precomputed_depth_tracks is not None
    if parsed_circular_track_slots is not None and show_depth and not depth_input:
        raise ValidationError(missing_depth_message)
    parsed_circular_track_slots = _default_circular_depth_slots_if_needed(
        parsed_circular_track_slots=parsed_circular_track_slots,
        show_depth=bool(show_depth and depth_input),
        depth_track_count_value=depth_track_count_value,
        show_ticks=bool(cfg.objects.scale.show),
        show_gc=bool(show_gc),
        show_skew=bool(show_skew),
        dinucleotide=inputs.dinucleotide,
    )
    if depth_input:
        drawn_depth_indices = set(depth_track_indices(record_depth_tracks)).union(
            depth_track_indices(None if precomputed_depth_tracks is None else [precomputed_depth_tracks])
        )
        if parsed_circular_track_slots is not None:
            parsed_circular_track_slots = _stack_without_depth_cells(
                parsed_circular_track_slots, drawn_depth_indices, depth_track_count_value
            )
            show_depth = _slots_have_renderer(parsed_circular_track_slots, "depth")
        else:
            show_depth = bool(show_depth and drawn_depth_indices)
    canvas_cfg = replace(
        cfg.canvas,
        show_depth=bool(show_depth and depth_input),
        show_gc=bool(show_gc),
        show_skew=bool(show_skew),
    )
    return replace(cfg, canvas=canvas_cfg), _CircularTracks(
        parsed_circular_track_slots, implicit_track_stack, circular_track_axis_index, show_depth, show_gc, show_skew,
        depth_track_count_value,
    )


class _CheckedCircularRecord(NamedTuple):
    """The checked inputs of one Circular record: its config, whose depth flag the depth input sets, its context,
    comparison thresholds, resolved feature inputs, depth tracks, and the input's Depth track count (0 without depth
    input)."""

    cfg: GbdrawConfig
    context: CircularRecordContext
    thresholds: ComparisonThresholds
    features: ResolvedFeatureInputs
    depth_tracks: list[list[DepthTrackSpec]] | None
    depth_track_count: int


class _CircularRecordTitle(NamedTuple):
    """The plot title of one Circular record and the definition profile it leaves the record."""

    position: str
    title: str
    show: bool
    definition_profile: CircularDefinitionProfile


class _CircularRecordStack(NamedTuple):
    """The config, profile, and finished track stack of one Circular record, with its named similarity rings."""

    cfg: GbdrawConfig
    profile: CircularRenderProfile
    tracks: _CircularTracks
    conservation_rings: tuple[DrawnConservationRing, ...]
    # The feature density tracks the record's figure draws (``_circular_figure_density_tracks``).
    feature_density_tracks: tuple[FeatureDensityTrack, ...]


class _CircularRecordWindows(NamedTuple):
    """The windows of one Circular record and the GC content, skew, and depth configurators drawn at them."""

    window: int
    step: int
    depth_window: int
    depth_step: int
    gc: GcContentConfigurator
    skew: GcSkewConfigurator
    depth: DepthConfigurator | None


class _CircularRecordFrames(NamedTuple):
    """The data one Circular record draws: its transform, GC frames, one-circle records, and depth tracks."""

    record_transform: RecordDisplayTransform
    gc_df: DataFrame
    dinucleotide_dataframes: dict[str, DataFrame]
    one_circle: CircularOneCircle | None
    depth_tracks: list[DepthTrackData]
    depth_df: DataFrame | None


def _checked_circular_record(
    gb_record: SeqRecord,
    inputs: CircularAssemblyInputs,
    record_context: CircularRecordContext | None,
) -> _CheckedCircularRecord:
    """The input checks of one Circular record, in the order the assembly makes them; the depth input sets the
    config's depth flag."""

    cfg = _assembly_config(inputs)
    if inputs.depth_tables is not None or inputs.depth_files is not None:
        raise ValidationError(
            "depth_tables and depth_files hold one entry per record of a multi-record figure; "
            "a single-record circular diagram takes depth_table, depth_file, or depth_tracks."
        )
    context = CircularRecordContext() if record_context is None else record_context
    thresholds = _comparison_thresholds(inputs)
    _validate_circular_sizes(inputs)
    resolved_feature_inputs = _assembly_feature_inputs(inputs, load_comparison_colors=False)

    cfg = _apply_circular_plot_title_font_size_override(cfg=cfg, plot_title_font_size=inputs.plot_title_font_size)
    # A batch item or a canvas record has its cells, and the input's Depth track count, from its record context.
    resolved = (
        None
        if context.precomputed_depth_track_specs is not None
        # depth_tables and depth_files are refused above, so None here.
        else _assembly_depth_tracks([gb_record], inputs, depth_track_heights=None)
    )
    record_depth_tracks = (
        [list(context.precomputed_depth_track_specs)]
        if context.precomputed_depth_track_specs is not None
        else thaw_depth_tracks(resolved)
    )
    depth_track_count_value = (
        context.precomputed_depth_track_count
        if context.precomputed_depth_track_count is not None
        else 0 if resolved is None else resolved.track_count
    )
    show_depth_from_input = record_depth_tracks is not None or context.precomputed_depth_tracks is not None
    if cfg.canvas.show_depth and not show_depth_from_input:
        raise ValidationError("show_depth requires a depth_table, depth_file, or depth_track input.")
    if show_depth_from_input != bool(cfg.canvas.show_depth):
        cfg = replace(cfg, canvas=replace(cfg.canvas, show_depth=show_depth_from_input))
    _validate_track_configs(cfg)
    return _CheckedCircularRecord(
        cfg, context, thresholds, resolved_feature_inputs, record_depth_tracks, depth_track_count_value
    )


def _circular_record_title(inputs: CircularAssemblyInputs, context: CircularRecordContext) -> _CircularRecordTitle:
    """The record's plot title; a record drawn with its full definition draws the title and may shorten the
    definition for it."""

    normalized_plot_title_position = _resolve_circular_plot_title_position(str(inputs.plot_title_position))
    normalized_plot_title = _normalize_plot_title(inputs.plot_title)
    show_plot_title = False
    effective_definition_profile: CircularDefinitionProfile = context.definition_profile
    if context.definition_profile == "full":
        show_plot_title = normalized_plot_title_position != "none"
        effective_definition_profile = _circular_record_definition_profile(
            record_count=1,
            show_plot_title=show_plot_title,
            keep_full_definition_with_plot_title=inputs.keep_full_definition_with_plot_title,
        )
    return _CircularRecordTitle(
        normalized_plot_title_position, normalized_plot_title, show_plot_title, effective_definition_profile
    )


def _circular_record_stack(
    gb_record: SeqRecord,
    inputs: CircularAssemblyInputs,
    checked: _CheckedCircularRecord,
) -> _CircularRecordStack:
    """The record's track stack with its feature density and conservation slots, and the config and profile the
    stack's show flags set."""

    context = checked.context
    cfg, tracks = _circular_tracks(
        checked.cfg,
        inputs,
        checked.depth_tracks,
        context.precomputed_depth_tracks,
        depth_track_count_value=checked.depth_track_count,
        missing_depth_message="A circular depth track slot requires a depth_table, depth_file, or depth_track input.",
    )
    density_tracks = _circular_figure_density_tracks(gb_record, inputs, context)
    slots, axis_index = _with_circular_density_slots(
        tracks.slots, inputs, density_tracks, axis_index=tracks.axis_index, implicit=tracks.implicit,
        show_ticks=bool(cfg.objects.scale.show), show_depth=cfg.canvas.show_depth,
        depth_track_count=tracks.available_depth_track_count, show_gc=cfg.canvas.show_gc, show_skew=cfg.canvas.show_skew,
    )
    tracks = tracks._replace(axis_index=axis_index)
    profile = CircularRenderProfile(
        cfg, identity_label_overrides=_shows_identity_labels(inputs._resolved_record_features)
    )

    conservation_mode = normalize_conservation_reference(inputs.conservation_reference)
    if context.precomputed_conservation_tracks is not None:
        conservation_tracks = tuple(context.precomputed_conservation_tracks)
    else:
        conservation_load_result = _load_conservation_result(
            conservation_blast_files=inputs.conservation_blast_files,
            conservation_dataframes=inputs.conservation_dataframes,
            conservation_labels=inputs.conservation_labels,
            conservation_colors=inputs.conservation_colors,
            thresholds=checked.thresholds,
        )
        conservation_tracks = _conservation_tracks_for_record(
            conservation_load_result, [gb_record], gb_record, conservation_mode
        )
    if conservation_tracks:
        slots = _with_conservation_slots(
            slots, conservation_tracks, inputs, cfg, axis_index=tracks.axis_index, show_depth=tracks.show_depth,
            depth_track_count=tracks.available_depth_track_count, show_gc=tracks.show_gc, show_skew=tracks.show_skew,
        )
    # A Multi-Record Canvas names the rings from its shared Legend; otherwise the assembly names them from its own.
    conservation_rings = named_conservation_rings(
        resolve_drawn_conservation_rings(cfg.objects.conservation.color_scheme, slots, conservation_tracks),
        context.conservation_ring_names or {},
    )
    return _CircularRecordStack(cfg, profile, tracks._replace(slots=slots), conservation_rings, density_tracks)


def _circular_figure_density_tracks(
    gb_record: SeqRecord, inputs: CircularAssemblyInputs, context: CircularRecordContext
) -> tuple[FeatureDensityTrack, ...]:
    """The feature density tracks the record's figure draws: those of its inputs when its caller decided them for
    the records drawn together (a Multi-Record Canvas, which hands each record its layers), else those
    ``drawn_feature_density_tracks`` keeps for the records the one circle draws, or for the record."""

    if context.feature_density is not None:
        return tuple(inputs.feature_density_tracks or ())
    one_circle = context.one_circle
    records = (
        [gb_record]
        if one_circle is None
        else [one_circle.records[unit.record_index] for unit, _place in one_circle.layout.placed]
    )
    return drawn_feature_density_tracks(records, inputs.feature_density_tracks)


def _circular_record_windows(
    gb_record: SeqRecord,
    inputs: CircularAssemblyInputs,
    features: ResolvedFeatureInputs,
    stack: _CircularRecordStack,
) -> _CircularRecordWindows:
    """The record's GC and depth windows and the configurators of its GC content, skew, and depth tracks."""

    cfg, profile = stack.cfg, stack.profile
    window, step = _resolve_circular_window_step(gb_record, cfg, window=inputs.window, step=inputs.step)
    resolved_depth_window, resolved_depth_step = _depth_window_step(inputs, int(window), int(step))

    gc_config, skew_config = _gc_configurators(inputs, profile, features.default_colors, window, step)
    depth_config = (
        DepthConfigurator(
            window=resolved_depth_window,
            step=resolved_depth_step,
            profile=profile,
        )
        if cfg.canvas.show_depth
        else None
    )
    return _CircularRecordWindows(
        window, step, resolved_depth_window, resolved_depth_step, gc_config, skew_config, depth_config
    )


def _circular_record_frames(
    gb_record: SeqRecord,
    inputs: CircularAssemblyInputs,
    checked: _CheckedCircularRecord,
    stack: _CircularRecordStack,
    windows: _CircularRecordWindows,
) -> _CircularRecordFrames:
    """The record's GC frames for the dinucleotides its stack draws, its one-circle records, and its depth track
    data, whose indices the stack's depth slots must name."""

    cfg, context, tracks = stack.cfg, checked.context, stack.tracks
    window, step = windows.window, windows.step
    requested_nts = _requested_dinucleotides(tracks.slots, cfg, inputs.dinucleotide)
    record_transform = bind_record_transforms(
        [gb_record], None if context.record_transform is None else [context.record_transform]
    )[0]
    gc_df, dinucleotide_dataframes = context.precomputed_gc_frames or _circular_gc_frames(
        gb_record,
        dinucleotide=str(inputs.dinucleotide),
        window=int(window),
        step=int(step),
        nts=requested_nts,
        circular=record_transform.is_circular,
    )
    one_circle = _one_circle_drawing(
        context.one_circle, str(inputs.dinucleotide), int(window), int(step), requested_nts,
        float(checked.thresholds.identity), stack.feature_density_tracks,
    )
    precomputed_depth_track_list = list(context.precomputed_depth_tracks or [])
    resolved_depth_tracks: list[DepthTrackData] = []
    if cfg.canvas.show_depth and windows.depth is not None:
        if precomputed_depth_track_list:
            resolved_depth_tracks = precomputed_depth_track_list
        elif checked.depth_tracks is not None:
            resolved_depth_tracks = build_depth_track_dataframes(
                [gb_record],
                checked.depth_tracks,
                [record_transform],
                base_config=windows.depth,
                depth_df_builder=build_depth_df,
                window_steps=[(windows.depth_window, windows.depth_step)],
            )[0]
    resolved_depth_track_zero = index_depth_track_row(resolved_depth_tracks).get(0)
    resolved_depth_df = resolved_depth_track_zero.df if resolved_depth_track_zero is not None else None
    return _CircularRecordFrames(
        record_transform, gc_df, dinucleotide_dataframes, one_circle, resolved_depth_tracks, resolved_depth_df
    )


def _compose_circular_record(
    gb_record: SeqRecord,
    inputs: CircularAssemblyInputs,
    checked: _CheckedCircularRecord,
    title: _CircularRecordTitle,
    stack: _CircularRecordStack,
    windows: _CircularRecordWindows,
    frames: _CircularRecordFrames,
) -> CircularAssemblyResult:
    """The record's canvas, feature, and Legend configurators and its plot title, drawn into the record's figure."""

    cfg, profile, context, tracks = stack.cfg, stack.profile, checked.context, stack.tracks
    canvas_config = CircularCanvasConfigurator(
        output_prefix=inputs.output_prefix,
        profile=profile,
        legend=inputs.legend,
        gb_record=gb_record,
        axis_length=None if frames.one_circle is None else frames.one_circle.display_length,
    )
    feature_config = _feature_configurator(
        inputs, checked.features, profile, canvas_config, inputs._resolved_record_features
    )
    legend_config = LegendDrawingConfigurator(
        profile=profile,
        canvas_config=canvas_config,
    )

    title_content = (
        _circular_plot_title_content(
            gb_record=gb_record,
            output_prefix=inputs.output_prefix,
            cfg=cfg,
            profile=profile,
            species=inputs.species,
            strain=inputs.strain,
            plot_title=title.title or None,
            record_presentation=context.record_presentation,
        )
        if title.show
        else None
    )

    return _assemble_circular_diagram_result(
        canvas_config,
        DiagramConfigurators(
            feature=feature_config, gc=windows.gc, skew=windows.skew, legend=legend_config, depth=windows.depth,
            record_features=inputs._resolved_record_features,
        ),
        CircularRecordData(
            gb_record=gb_record,
            gc_df=frames.gc_df,
            depth_df=frames.depth_df,
            depth_tracks=frames.depth_tracks,
            depth_track_count_value=tracks.available_depth_track_count,
            conservation_rings=stack.conservation_rings,
            conservation_min_identity=float(checked.thresholds.identity),
            dinucleotide_dataframes=frames.dinucleotide_dataframes,
            feature_density=_record_feature_density(
                context, frames.one_circle, gb_record, inputs, stack.feature_density_tracks, cfg, frames.record_transform
            ),
        ),
        CircularTrackInputs(
            circular_track_slots=tracks.slots,
            implicit_track_stack=tracks.implicit,
            circular_track_axis_index=tracks.axis_index,
            annotations=_assembly_annotations(inputs),
            annotation_record_index=context.annotation_record_index,
        ),
        CircularPresentationInputs(
            species=inputs.species,
            strain=inputs.strain,
            plot_title=title.title or None if title.definition_profile == "shared_common" else None,
            label_pass=inputs._label_pass,
            definition_position="center",
            definition_profile=title.definition_profile,
            # The tracks are placed around the definition drawn without the plot title (OV-1710).
            layout_definition_profile=(
                context.definition_profile if context.layout_definition_profile is None else context.layout_definition_profile
            ),
            definition_group_id=context.definition_group_id,
            center_reserved_radius=inputs.center_reserved_radius,
            definition_font=inputs.definition_font,
            record_transform=context.record_transform,
            record_presentation=context.record_presentation,
        ),
        # A record of a multi-record canvas is composed at its own size; the canvas takes the requested one.
        _composition_inputs(
            cfg, title_content, title.position, requested_canvas=context.requested_canvas
        ),
        frames.one_circle,
    )


def assemble_circular_diagram_from_record(
    gb_record: SeqRecord,
    inputs: CircularAssemblyInputs,
    *,
    _record_context: CircularRecordContext | None = None,
) -> Drawing:
    """Builds and assembles a circular diagram for a single record.

    ``DiagramAssemblyInputs`` says how omitted color and feature inputs resolve.
    ``_record_context`` holds the private per-record values a multi-record
    canvas or a builder hands this record.
    """
    checked = _checked_circular_record(gb_record, inputs, _record_context)
    title = _circular_record_title(inputs, checked.context)
    stack = _circular_record_stack(gb_record, inputs, checked)
    windows = _circular_record_windows(gb_record, inputs, checked.features, stack)
    frames = _circular_record_frames(gb_record, inputs, checked, stack, windows)
    result = _compose_circular_record(gb_record, inputs, checked, title, stack, windows, frames)
    _attach_circular_label_layouts(result.drawing, [result.label_layout])
    return result.drawing


def _canvas_legend_table_and_ring_names(
    records: Sequence[SeqRecord],
    legend_sources: LegendSources,
    tracks: CircularTrackInputs,
    *,
    profile: CircularRenderProfile,
    legend: str,
    depth_config: DepthConfigurator | None,
    record_depth_tracks: Sequence[Sequence[DepthTrackData]] | None,
    available_depth_track_count: int,
    conservation_legend: Sequence[ConservationLegendSource],
    conservation_min_identity: float,
) -> tuple[LegendTable, dict[int, DrawnLegendName]]:
    """The table the Multi-Record Canvas's shared Legend draws (empty with Legend position ``none``), and the name
    that table gives each similarity ring, by ring (``LegendTable.ring_names``), for every record's copy of the ring.

    With no Legend but with rings, the table is still built, so the rings are named as a drawn Legend would name them.
    """

    legend_table = LegendTable()
    if legend != "none" or conservation_legend:
        legend_slots, legend_annotations = plan_circular_annotation_slots(
            tracks,
            records,
            show_ticks=bool(profile.config.objects.scale.show),
            show_depth=bool(profile.show_depth and depth_config is not None),
            show_gc=profile.show_gc,
            show_skew=profile.show_skew,
            depth_track_count=max(1, available_depth_track_count),
        )
        legend_depth_tracks = representative_depth_tracks(record_depth_tracks)
        legend_depth_track_zero = index_depth_track_row(legend_depth_tracks).get(0)
        legend_table = circular_legend_table(
            records,
            legend_sources,
            profile=profile,
            depth_config=depth_config,
            depth_df=legend_depth_track_zero.df if legend_depth_track_zero is not None else None,
            depth_tracks=legend_depth_tracks,
            depth_track_count_value=available_depth_track_count,
            slots=circular_legend_slot_sources(legend_slots, tracks.circular_track_axis_index),
            annotations=legend_annotations,
            conservation_legend=conservation_legend,
            conservation_min_identity=conservation_min_identity,
        )
    ring_names = legend_table.ring_names()
    if legend == "none":
        legend_table = LegendTable()
    return legend_table, ring_names


def _record_feature_density(
    context: CircularRecordContext,
    one_circle: CircularOneCircle | None,
    gb_record: SeqRecord,
    inputs: CircularAssemblyInputs,
    tracks: Sequence[FeatureDensityTrack],
    cfg: GbdrawConfig,
    record_transform: RecordDisplayTransform,
) -> Mapping[str, FeatureDensityLayer] | None:
    """The record's feature density layers: as its caller computed them for the records drawn together, the first
    drawn record's on one circle (on the circle's shared scale), else its own."""

    if context.feature_density is not None:
        return context.feature_density
    if one_circle is not None:
        return one_circle.units[0].record.feature_density
    return feature_density_record_layers(
        [gb_record], tracks,
        windows=feature_density_windows([len(gb_record.seq)], cfg, window=inputs.window, step=inputs.step),
        transforms=[record_transform],
    )[0]


def _one_circle_drawing(
    one_circle_inputs: CircularOneCircleInputs | None,
    dinucleotide: str,
    window: int,
    step: int,
    nts: set[str],
    conservation_min_identity: float,
    feature_density_tracks: Sequence[FeatureDensityTrack] | None,
) -> CircularOneCircle | None:
    """The records of one circle as the drawing reads them: each drawn record's GC frames at the circle's window
    and step, its GC content and skew deviation and its feature density layers on the scales the drawn records
    share, and its transform placed on the circle. None when the record has its circle to itself (no
    ``one_circle_inputs``)."""

    if one_circle_inputs is None:
        return None
    drawn = [unit.record_index for unit, _place in one_circle_inputs.layout.placed]
    density = dict(zip(drawn, feature_density_record_layers(
        [one_circle_inputs.records[index] for index in drawn],
        feature_density_tracks,
        windows=[(window, step)] * len(drawn),
        transforms=[one_circle_inputs.transforms[index] for index in drawn],
    ), strict=True))
    gc_frames = {
        index: _circular_gc_frames(
            one_circle_inputs.records[index], dinucleotide=dinucleotide, window=window, step=step, nts=nts,
            circular=one_circle_inputs.transforms[index].is_circular,
        )
        for index in drawn
    }
    deviation_spreads = shared_deviation_spreads(
        frame for _gc_df, frames in gc_frames.values() for frame in frames.values()
    )

    def unit_data(record_index: int) -> CircularRecordData:
        gc_df, frames = gc_frames[record_index]
        return CircularRecordData(
            gb_record=one_circle_inputs.records[record_index],
            gc_df=gc_df,
            dinucleotide_dataframes=frames,
            conservation_min_identity=conservation_min_identity,
            feature_density=density[record_index],
            deviation_spreads=deviation_spreads,
        )

    circle_layout = one_circle_inputs.layout
    return CircularOneCircle(
        units=tuple(
            CircularCircleUnit(
                unit_data(unit.record_index),
                one_circle_inputs.transforms[unit.record_index].with_circle(place, unit.length),
                unit.record_index,
            )
            for unit, place in circle_layout.placed
        ),
        display_length=circle_layout.display_length,
        hidden_count=len(circle_layout.hidden),
        min_length_bp=one_circle_inputs.min_length_bp,
        record_band=one_circle_inputs.record_band,
    )


def _assemble_one_circle(
    records: Sequence[SeqRecord],
    inputs: CircularAssemblyInputs,
    layout: CircularMultiRecordOptions,
    record_transforms: Sequence[RecordDisplayTransform] | None,
    record_presentations: Sequence[RecordPresentation] | None,
) -> Drawing:
    """Draw ``records`` one after another on one circle, in the drawn order the layout's positions give
    (``_circular_drawn_order``, as the grid reads it): the one-record assembly of the first drawn record, with the
    others on the same circle (``CircularRecordContext.one_circle``)."""

    transforms = tuple(bind_record_transforms(records, record_transforms))
    units = record_units(records, transforms)
    ordered_indices, _row_counts = _circular_drawn_order(records, layout.multi_record_positions)
    circle_layout = circle_units(
        [units[index] for index in ordered_indices],
        gap_degrees=layout.one_circle_gap_degrees,
        min_length_bp=layout.one_circle_min_length,
    )
    if circle_layout.hidden:
        logger.info(
            "One circle: %s of %s records are under %s bp and not drawn.",
            f"{len(circle_layout.hidden):,}", f"{len(records):,}", f"{layout.one_circle_min_length:,}",
        )
    first = circle_layout.placed[0][0].record_index
    drawn_indexes = [unit.record_index for unit, _place in circle_layout.placed]
    record_features = inputs._resolved_record_features
    # One GC window and step for the bases of the records the circle draws, unless the caller set them.
    auto_window, auto_step = circle_sliding_window(circle_layout.lengths, inputs.cfg)
    return assemble_circular_diagram_from_record(
        records[first],
        replace(
            inputs,
            window=auto_window if inputs.window is None else inputs.window,
            step=auto_step if inputs.step is None else inputs.step,
            _resolved_record_features=(
                tuple(record_features[index] for index in drawn_indexes) if record_features else record_features
            ),
        ),
        _record_context=CircularRecordContext(
            record_transform=transforms[first],
            record_presentation=record_presentations[first] if record_presentations else None,
            one_circle=CircularOneCircleInputs(
                tuple(records), transforms, circle_layout, layout.one_circle_min_length, layout.one_circle_record_band
            ),
        ),
    )


def _multi_record_layout(layout: object) -> CircularMultiRecordOptions:
    """The layout of a drawing of several Circular records: as given, else the default grid."""

    if layout is not None and not isinstance(layout, CircularMultiRecordOptions):
        raise ValidationError("layout must be CircularMultiRecordOptions or None.")
    return CircularMultiRecordOptions() if layout is None else layout


class _CircularGridRecords(NamedTuple):
    """The records of a Multi-Record Canvas in the drawn order, with each per-record input in the same order.

    Each record keeps its request index (``ordered_indices[i]``) as its identity in the figure: its features,
    annotations and groups name it as the interactive metadata and the Session do (OV-2899).
    """

    records: list[SeqRecord]
    ordered_indices: list[int]
    row_counts: list[int]
    depth_tracks: list[list[DepthTrackSpec]] | None
    # The input's Depth track count (``DepthTrackCells.track_count``); 0 without depth input.
    depth_track_count: int
    record_features: tuple[ResolvedRecordFeatureInputs, ...]
    transforms: list[RecordDisplayTransform] | None
    presentations: list[RecordPresentation] | None


class _CircularGridConservation(NamedTuple):
    """The conservation inputs of a Multi-Record Canvas: each record reads its tracks from them; the Legend draws the
    rings of the first record."""

    mode: ConservationReferenceMode
    load_result: ConservationLoadResult | None
    legend: tuple[ConservationLegendSource, ...]


class _CircularGrid(NamedTuple):
    """What every record of a Multi-Record Canvas and the canvas itself draw with."""

    inputs: CircularAssemblyInputs
    layout: CircularMultiRecordOptions
    cfg: GbdrawConfig
    profile: CircularRenderProfile
    thresholds: ComparisonThresholds
    annotations: ResolvedAnnotationBundle
    features: ResolvedFeatureInputs
    records: _CircularGridRecords
    tracks: _CircularTracks
    conservation: _CircularGridConservation
    record_definition_profile: CircularDefinitionProfile
    layout_definition_profile: CircularDefinitionProfile
    show_plot_title: bool
    plot_title: str
    plot_title_position: str
    feature_density: list[dict[str, FeatureDensityLayer]]
    record_scales: list[float]
    depth_data: list[list[DepthTrackData]] | None
    # The feature density tracks the canvas draws (``drawn_feature_density_tracks`` of its records).
    feature_density_tracks: tuple[FeatureDensityTrack, ...]


class _CircularGridLegend(NamedTuple):
    """The shared Legend of a Multi-Record Canvas, the name it gives each similarity ring, and each record's GC
    frames, which it reads to leave out the GC series that draw nothing and each record then draws with."""

    canvas_config: CircularCanvasConfigurator
    sources: LegendSources
    table: LegendTable
    ring_names: dict[int, DrawnLegendName]
    gc_frames: tuple[tuple[DataFrame, dict[str, DataFrame]], ...]


class _CircularGridDrawings(NamedTuple):
    """The drawing of each record of a Multi-Record Canvas, its radius, and its track slot geometry."""

    results: list[CircularAssemblyResult]
    radii_px: list[float]
    track_slot_geometry_records: list[CircularTrackSlotRecord]


def _circular_grid_records(
    cfg: GbdrawConfig,
    records: Sequence[SeqRecord],
    inputs: CircularAssemblyInputs,
    layout: CircularMultiRecordOptions,
    record_transforms: Sequence[RecordDisplayTransform] | None,
    record_presentations: Sequence[RecordPresentation] | None,
) -> tuple[GbdrawConfig, _CircularGridRecords]:
    """The records in the drawn order with their depth tracks; the depth input sets the config's depth flag."""

    records = list(records)
    resolved_depth_tracks = _assembly_depth_tracks(records, inputs, depth_track_heights=None)
    record_depth_tracks = thaw_depth_tracks(resolved_depth_tracks)
    if cfg.canvas.show_depth and record_depth_tracks is None:
        raise ValidationError("show_depth requires depth_tables, depth_files, or depth_track input.")
    show_depth_from_input = record_depth_tracks is not None
    if show_depth_from_input != bool(cfg.canvas.show_depth):
        cfg = replace(cfg, canvas=replace(cfg.canvas, show_depth=show_depth_from_input))
    _validate_track_configs(cfg)
    ordered_indices, row_counts = _circular_drawn_order(records, layout.multi_record_positions)
    return cfg, _CircularGridRecords(
        [records[idx] for idx in ordered_indices],
        ordered_indices,
        row_counts,
        _in_drawn_order(record_depth_tracks, ordered_indices),
        0 if resolved_depth_tracks is None else resolved_depth_tracks.track_count,
        tuple(_in_drawn_order(inputs._resolved_record_features or None, ordered_indices) or ()),
        _in_drawn_order(record_transforms, ordered_indices),
        _in_drawn_order(record_presentations, ordered_indices),
    )


def _circular_grid_conservation(
    cfg: GbdrawConfig,
    inputs: CircularAssemblyInputs,
    records: _CircularGridRecords,
    tracks: _CircularTracks,
    thresholds: ComparisonThresholds,
) -> tuple[_CircularGridConservation, list[CircularTrackSlot] | None]:
    """The conservation inputs, and the stack with the first record's conservation tracks."""

    conservation_mode = normalize_conservation_reference(inputs.conservation_reference)
    conservation_load_result = _load_conservation_result(
        conservation_blast_files=inputs.conservation_blast_files,
        conservation_dataframes=inputs.conservation_dataframes,
        conservation_labels=inputs.conservation_labels,
        conservation_colors=inputs.conservation_colors,
        thresholds=thresholds,
    )
    first_record_conservation_tracks = _conservation_tracks_for_record(
        conservation_load_result, records.records, records.records[0], conservation_mode
    )
    slots = tracks.slots
    first_record_conservation_legend: tuple[ConservationLegendSource, ...] = ()
    if first_record_conservation_tracks:
        slots = _with_conservation_slots(
            slots, first_record_conservation_tracks, inputs, cfg, axis_index=tracks.axis_index,
            show_depth=tracks.show_depth, depth_track_count=max(1, tracks.available_depth_track_count),
            show_gc=tracks.show_gc, show_skew=tracks.show_skew,
        )
        # The legend's rings; each record's rings are resolved by the record's own assembly, on these slots.
        first_record_conservation_legend = conservation_legend_sources(
            resolve_drawn_conservation_rings(
                cfg.objects.conservation.color_scheme, slots, first_record_conservation_tracks
            )
        )
    return _CircularGridConservation(conservation_mode, conservation_load_result, first_record_conservation_legend), slots


def _circular_grid_depth_data(
    cfg: GbdrawConfig,
    inputs: CircularAssemblyInputs,
    profile: CircularRenderProfile,
    records: _CircularGridRecords,
) -> list[list[DepthTrackData]] | None:
    """Each record's depth track data at its own window and step.

    None means no depth input at all; [] means depth input without a cell
    for that record, whose own assembly hides its depth slots
    (``_stack_without_depth_cells``).
    """

    record_depth_track_data: list[list[DepthTrackData]] | None = (
        None if records.depth_tracks is None else [[] for _ in records.records]
    )
    if cfg.canvas.show_depth and records.depth_tracks is not None:
        record_depth_window_steps: list[tuple[int, int]] = []
        for record in records.records:
            record_window, record_step = _resolve_circular_window_step(
                record,
                cfg,
                window=inputs.window,
                step=inputs.step,
            )
            record_depth_window_steps.append(_depth_window_step(inputs, record_window, record_step))
        first_depth_window, first_depth_step = record_depth_window_steps[0]
        base_depth_config = DepthConfigurator(
            window=first_depth_window,
            step=first_depth_step,
            profile=profile,
        )
        record_depth_track_data = build_depth_track_dataframes(
            records.records,
            records.depth_tracks,
            records.transforms,
            base_config=base_depth_config,
            depth_df_builder=build_depth_df,
            window_steps=record_depth_window_steps,
        )
    return record_depth_track_data


def _plan_circular_grid(
    cfg: GbdrawConfig,
    records: Sequence[SeqRecord],
    inputs: CircularAssemblyInputs,
    layout: CircularMultiRecordOptions,
    record_transforms: Sequence[RecordDisplayTransform] | None,
    record_presentations: Sequence[RecordPresentation] | None,
) -> _CircularGrid:
    """Check the inputs of a Multi-Record Canvas and resolve what its records and the canvas draw with."""

    thresholds = _comparison_thresholds(inputs)
    resolved_annotations = (
        inputs._resolved_annotations if inputs._resolved_annotations is not None else
        resolve_annotations(inputs.annotation_options, records, mode="circular", record_transforms=record_transforms)
    )
    _validate_circular_sizes(inputs)
    normalized_plot_title_position = _resolve_circular_plot_title_position(
        str(inputs.plot_title_position)
    )
    normalized_plot_title = _normalize_plot_title(inputs.plot_title)
    resolved_feature_inputs = _assembly_feature_inputs(inputs, load_comparison_colors=False)
    cfg = _apply_circular_plot_title_font_size_override(
        cfg=cfg,
        plot_title_font_size=inputs.plot_title_font_size,
    )
    cfg, grid_records = _circular_grid_records(cfg, records, inputs, layout, record_transforms, record_presentations)
    cfg, tracks = _circular_tracks(
        cfg, inputs, grid_records.depth_tracks, depth_track_count_value=grid_records.depth_track_count,
        missing_depth_message="A circular depth track slot requires depth_tables, depth_files, or depth_track input.",
    )
    show_plot_title = normalized_plot_title_position != "none"
    record_definition_profile = _circular_record_definition_profile(
        record_count=len(grid_records.records),
        show_plot_title=show_plot_title,
        keep_full_definition_with_plot_title=inputs.keep_full_definition_with_plot_title,
    )
    layout_definition_profile = _circular_record_definition_profile(
        record_count=len(grid_records.records),
        show_plot_title=False,
        keep_full_definition_with_plot_title=inputs.keep_full_definition_with_plot_title,
    )
    record_lengths = [len(record.seq) for record in grid_records.records]
    cfg = _harmonize_multi_record_circular_style_cfg(
        cfg,
        record_lengths=record_lengths,
    )
    profile = CircularRenderProfile(
        cfg, identity_label_overrides=_shows_identity_labels(inputs._resolved_record_features)
    )
    conservation, slots = _circular_grid_conservation(cfg, inputs, grid_records, tracks, thresholds)
    density_tracks = drawn_feature_density_tracks(grid_records.records, inputs.feature_density_tracks)
    slots, axis_index = _with_circular_density_slots(
        slots, inputs, density_tracks, axis_index=tracks.axis_index, implicit=tracks.implicit,
        show_ticks=bool(cfg.objects.scale.show), show_depth=tracks.show_depth,
        depth_track_count=tracks.available_depth_track_count, show_gc=tracks.show_gc, show_skew=tracks.show_skew,
    )
    # The records share one Legend, so their feature density tracks share one window and one scale.
    record_feature_density = feature_density_record_layers(
        grid_records.records,
        density_tracks,
        windows=feature_density_windows(
            [len(record.seq) for record in grid_records.records], cfg, window=inputs.window, step=inputs.step
        ),
        transforms=bind_record_transforms(grid_records.records, grid_records.transforms),
    )
    record_scales = _resolve_multi_record_scales(
        record_lengths,
        mode=layout.multi_record_size_mode,
        min_radius_ratio=layout.multi_record_min_radius_ratio,
    )
    return _CircularGrid(
        inputs, layout, cfg, profile, thresholds, resolved_annotations, resolved_feature_inputs, grid_records,
        tracks._replace(slots=slots, axis_index=axis_index), conservation, record_definition_profile,
        layout_definition_profile,
        show_plot_title, normalized_plot_title, normalized_plot_title_position, record_feature_density, record_scales,
        _circular_grid_depth_data(cfg, inputs, profile, grid_records), density_tracks,
    )


def _circular_grid_legend(grid: _CircularGrid) -> _CircularGridLegend:
    """The shared Legend of the canvas, sized from the first drawn record."""

    inputs, profile, tracks = grid.inputs, grid.profile, grid.tracks
    first_record = grid.records.records[0]
    legend_canvas_config = CircularCanvasConfigurator(
        output_prefix=inputs.output_prefix,
        profile=profile,
        legend=inputs.legend,
        gb_record=first_record,
    )
    legend_window, legend_step = _resolve_circular_window_step(
        first_record,
        grid.cfg,
        window=inputs.window,
        step=inputs.step,
    )
    gc_config, skew_config = _gc_configurators(
        inputs, profile, grid.features.default_colors, legend_window, legend_step
    )
    depth_config = (
        DepthConfigurator(window=legend_window, step=legend_step, profile=profile) if grid.cfg.canvas.show_depth else None
    )
    feature_config = _feature_configurator(
        inputs, grid.features, profile, legend_canvas_config, grid.records.record_features
    )
    gc_frames = _circular_grid_gc_frames(grid)
    legend_sources = LegendSources.of(
        feature_config,
        gc_config,
        skew_config,
        feature_density_legend(grid.feature_density[0] if grid.feature_density else None, profile),
        left_out=left_out_dinucleotide_series(
            circular_legend_slot_sources(tracks.slots, tracks.axis_index),
            # Each record of a Multi-Record Canvas draws about its own windows.
            [RecordSeriesFrames(frames, None) for _gc_df, frames in gc_frames],
            show_gc=profile.show_gc,
            show_skew=profile.show_skew,
            gc_config=gc_config,
            skew_config=skew_config,
            legend_position=legend_canvas_config.legend_position,
        ),
    )
    legend_table, ring_names = _canvas_legend_table_and_ring_names(
        grid.records.records,
        legend_sources,
        CircularTrackInputs(tracks.slots, tracks.implicit, tracks.axis_index, annotations=grid.annotations),
        profile=profile,
        legend=inputs.legend,
        depth_config=depth_config,
        record_depth_tracks=grid.depth_data,
        available_depth_track_count=tracks.available_depth_track_count,
        conservation_legend=grid.conservation.legend,
        conservation_min_identity=float(grid.thresholds.identity),
    )
    return _CircularGridLegend(legend_canvas_config, legend_sources, legend_table, ring_names, gc_frames)


def _circular_grid_gc_frames(grid: _CircularGrid) -> tuple[tuple[DataFrame, dict[str, DataFrame]], ...]:
    """Each record's GC frames (``_circular_gc_frames``) at its own window, computed once: the shared Legend reads
    them, and each record draws with them (``CircularRecordContext.precomputed_gc_frames``)."""

    inputs = grid.inputs
    requested_nts = _requested_dinucleotides(grid.tracks.slots, grid.cfg, inputs.dinucleotide)
    transforms = bind_record_transforms(grid.records.records, grid.records.transforms)
    return tuple(
        _circular_gc_frames(
            record,
            dinucleotide=str(inputs.dinucleotide),
            window=window,
            step=step,
            nts=requested_nts,
            circular=transform.is_circular,
        )
        for record, transform in zip(grid.records.records, transforms)
        for window, step in [_resolve_circular_window_step(record, grid.cfg, window=inputs.window, step=inputs.step)]
    )


def _grid_record_drawing(
    grid: _CircularGrid,
    legend: _CircularGridLegend,
    record_index: int,
    scaled_cfg: GbdrawConfig,
    definition_group_id: str | None,
    definition_font: CircularDefinitionFont,
) -> Drawing:
    """The one-record assembly of one record of the canvas, at its own scale and without a Legend or plot title."""

    inputs, records, tracks, thresholds = grid.inputs, grid.records, grid.tracks, grid.thresholds
    record = records.records[record_index]
    record_conservation_tracks = _conservation_tracks_for_record(
        grid.conservation.load_result, records.records, record, grid.conservation.mode
    )
    return assemble_circular_diagram_from_record(
        record,
        # Exactly the inputs a record of the grid takes; the others keep their defaults.
        CircularAssemblyInputs(
            cfg=scaled_cfg,
            conservation_reference=grid.conservation.mode,
            color_table=grid.features.color_table,
            default_colors=grid.features.default_colors,
            selected_features_set=list(_selected_features(inputs)),
            feature_visibility_table=grid.features.feature_visibility_table,
            feature_shapes=inputs.feature_shapes,
            output_prefix=inputs.output_prefix,
            legend="none",
            dinucleotide=inputs.dinucleotide,
            window=inputs.window,
            step=inputs.step,
            depth_window=inputs.depth_window,
            depth_step=inputs.depth_step,
            species=inputs.species,
            strain=inputs.strain,
            plot_title=None,
            plot_title_position="none",
            center_reserved_radius=inputs.center_reserved_radius,
            definition_font=definition_font,
            circular_track_slots=tracks.slots,
            _implicit_track_stack=tracks.implicit,
            _label_pass=inputs._label_pass,
            feature_density_tracks=grid.feature_density_tracks,
            circular_track_axis_index=tracks.axis_index,
            _resolved_annotations=grid.annotations,
            evalue=thresholds.evalue,
            bitscore=thresholds.bitscore,
            identity=thresholds.identity,
            alignment_length=thresholds.alignment_length,
            _resolved_feature_inputs=grid.features,
            _resolved_record_features=(
                (records.record_features[record_index],) if records.record_features else ()
            ),
        ),
        _record_context=CircularRecordContext(
            requested_canvas=False,
            annotation_record_index=records.ordered_indices[record_index],
            definition_group_id=definition_group_id,
            definition_profile=grid.record_definition_profile,
            layout_definition_profile=grid.layout_definition_profile,
            precomputed_depth_tracks=(
                grid.depth_data[record_index] if grid.depth_data is not None else None
            ),
            precomputed_depth_track_count=(
                tracks.available_depth_track_count if grid.depth_data is not None else None
            ),
            precomputed_conservation_tracks=record_conservation_tracks,
            precomputed_gc_frames=legend.gc_frames[record_index],
            conservation_ring_names=legend.ring_names,
            feature_density=grid.feature_density[record_index],
            record_transform=(records.transforms[record_index] if records.transforms is not None else None),
            record_presentation=(
                records.presentations[record_index] if records.presentations is not None else None
            ),
        ),
    )


def _one_grid_definition_size(
    results: list[CircularAssemblyResult],
    start_px: float,
    font: CircularDefinitionFont,
    drawn: Callable[[int, CircularDefinitionFont], CircularAssemblyResult],
) -> list[CircularAssemblyResult]:
    """One Auto definition size on every record of a canvas (AUTO-DEFINITION-FONT-SHRINK).

    When a record drew its definition below the start size, the canvas draws
    the first size of the font grid at which no line of any record meets a
    track (``CircularDefinitionFontFit.clears``), else the start size, where a
    record that cannot clear warns. ``drawn`` assembles a record again at
    that size when it drew another one; its tracks and labels stay as placed
    around the start-size text, so only its definition group changes. The
    size is in figure px, which is also a record's px: a record's scale
    changes its radius, not its text (``_scale_circular_cfg``), and the
    canvas only moves a record (``_merge_grid_records``).
    """

    fits = {index: result.definition_font_fit for index, result in enumerate(results) if result.definition_font_fit}
    if all(fit.drawn_px == start_px for fit in fits.values()):
        return results
    size = next((size for size in font_grid(start_px) if all(fit.clears(size) for fit in fits.values())), start_px)
    return [
        drawn(index, replace(font, figure_px=size)) if index in fits and fits[index].drawn_px != size else result
        for index, result in enumerate(results)
    ]


def _assemble_grid_records(grid: _CircularGrid, legend: _CircularGridLegend) -> _CircularGridDrawings:
    """Assemble each record of the canvas; a record ID that several records share names their definitions apart."""

    records = grid.records.records
    track_slot_geometry_records: list[CircularTrackSlotRecord] = []
    record_id_counts = Counter(str(record.id) for record in records)
    scaled_cfgs = [_scale_circular_cfg(grid.cfg, scale=record_scale) for record_scale in grid.record_scales]
    definition_group_ids = [
        definition_group_svg_id(str(record.id), mode="circular", record_index=index, record_count=len(records))
        if record_id_counts[str(record.id)] > 1
        else None
        for index, record in enumerate(records)
    ]

    def drawn(record_index: int, font: CircularDefinitionFont) -> CircularAssemblyResult:
        return _require_circular_assembly_result(_grid_record_drawing(
            grid, legend, record_index, scaled_cfgs[record_index], definition_group_ids[record_index], font
        ))

    # One label size on the canvas: once a record's labels have no room for the larger size ("by_room"), none takes
    # it. The records drawn at the larger size before it are drawn again, and those after it no longer try that size.
    larger_px = float(grid.cfg.labels.font_size.short)
    record_results: list[CircularAssemblyResult] = []
    for record_index in range(len(records)):
        result = drawn(record_index, grid.inputs.definition_font)
        record_results.append(result)
        drawn_px = result.label_layout.feature_label_px if result.label_layout else None
        if grid.inputs._label_pass == "by_room" and drawn_px is not None and drawn_px != larger_px:
            grid = grid._replace(inputs=replace(grid.inputs, _label_pass="packed"))
            record_results = [
                drawn(index, grid.inputs.definition_font)
                if earlier.label_layout and earlier.label_layout.larger_labels
                else earlier
                for index, earlier in enumerate(record_results)
            ]
    record_results = _one_grid_definition_size(
        record_results,
        float(grid.cfg.objects.definition.circular.font_size),
        grid.inputs.definition_font,
        drawn,
    )
    for record_index, result in enumerate(record_results):
        for record_payload in result.track_slot_geometry["records"]:
            updated_record = record_payload.copy()
            updated_record["recordIndex"] = int(record_index)
            track_slot_geometry_records.append(updated_record)
    return _CircularGridDrawings(
        record_results, [float(cfg.canvas.circular.radius) for cfg in scaled_cfgs], track_slot_geometry_records
    )


def _circular_grid_bounds(grid: _CircularGrid, drawings: _CircularGridDrawings) -> _CircularGridLayout:
    """The records packed in their rows, with gaps in proportion to the largest record radius."""

    max_record_radius_px = max(
        [float(radius) for radius in drawings.radii_px if float(radius) > 0.0],
        default=float(grid.cfg.canvas.circular.radius),
    )
    column_gap_px = _resolve_multi_record_grid_gap_px(
        max_record_radius_px,
        gap_ratio=grid.layout.multi_record_column_gap_ratio,
    )
    row_gap_px = _resolve_multi_record_grid_gap_px(
        max_record_radius_px,
        gap_ratio=grid.layout.multi_record_row_gap_ratio,
    )
    row_counts = grid.records.row_counts or _resolve_multi_record_default_row_counts(len(drawings.results))
    return _pack_circular_record_bounds(
        [result.content_bounds for result in drawings.results],
        row_counts,
        column_gap_px=column_gap_px,
        row_gap_px=row_gap_px,
    )


def _merge_grid_records(
    grid: _CircularGrid,
    merged_canvas: Drawing,
    results: Sequence[CircularAssemblyResult],
    grid_layout: _CircularGridLayout,
) -> tuple[list[Group], list[Aabb]]:
    """Copy each record's drawing into the canvas at its place, with the ids the plan gives its elements; the record
    groups and the overlay obstacles in canvas coordinates."""

    records, ordered_indices, transforms = grid.records.records, grid.records.ordered_indices, grid.records.transforms
    record_targets: list[Group] = []
    grid_overlay_obstacles: list[Aabb] = []
    bind_record_identity = len(records) > 1 and (
        len({record.id for record in records}) != len(records)
        or bool(
            transforms
            and any(transform.start_coordinate is not None for transform in transforms)
        )
    )
    record_placements = [placed_record_contents(result.drawing) for result in results]
    # The plan's input, per record: the ids of its copied definitions and of its placed contents.
    record_ids: list[_RecordIds] = [
        (
            tuple(
                tuple(_record_element_ids(placed[content_index][0].definitions[definition_index]))
                for content_index, definition_index in definition_positions
            ),
            tuple(_placed_record_ids(content, attributes, record_index) for content, attributes, _key in placed),
        )
        for record_index, (placed, definition_positions) in enumerate(record_placements)
    ]
    id_plans = plan_circular_record_ids(record_ids)

    for record_index, (result, (placed, definition_positions), (definition_ids, part_ids), id_plan) in enumerate(
        zip(results, record_placements, record_ids, id_plans, strict=True)
    ):
        parts = tuple(
            (
                render_stage(
                    "record_part",
                    merge_circular_record_part,
                    content,
                    attributes,
                    record_index=record_index,
                    request_index=ordered_indices[record_index],
                    bind_record_identity=bind_record_identity,
                    planned_ids=planned_ids,
                    renames=renames,
                    renamed=id_plan.renamed,
                ),
                key,
            )
            for (content, attributes, key), planned_ids, renames in zip(
                placed, part_ids, id_plan.part_renames, strict=True
            )
        )
        merged_content = render_stage(
            "record_merge",
            merge_circular_record,
            parts,
            tuple((placed[content_index][0], definition_index) for content_index, definition_index in definition_positions),
            record_index=record_index,
            request_index=ordered_indices[record_index],
            record_id=str(records[record_index].id),
            bind_record_identity=bind_record_identity,
            definition_ids=definition_ids,
            plan=id_plan,
        )
        record_group = place_content(
            merged_canvas,
            merged_content,
            GroupKey(record_key_at(records[record_index], ordered_indices[record_index]), GroupKind.RECORD),
        )
        record_dx, record_dy = grid_layout.translations[record_index]
        record_group.translate(record_dx, record_dy)
        merged_canvas.add(record_group)
        record_targets.append(record_group)
        grid_overlay_obstacles.extend(
            obstacle.translated(record_dx, record_dy)
            for obstacle in result.overlay_obstacles
        )
    return record_targets, grid_overlay_obstacles


def _compose_circular_grid(
    grid: _CircularGrid,
    legend: _CircularGridLegend,
    drawings: _CircularGridDrawings,
) -> Drawing:
    """The canvas: the records packed in their rows, then the plot title and the shared Legend around them."""

    inputs, cfg, records = grid.inputs, grid.cfg, grid.records
    grid_layout = _circular_grid_bounds(grid, drawings)
    legend_measurement: LegendMeasurement | None = None
    plot_title_content: GroupContent | None = None
    if grid.show_plot_title:
        plot_title_content = _circular_plot_title_content(
            gb_record=records.records[0],
            output_prefix=inputs.output_prefix,
            cfg=cfg,
            profile=grid.profile,
            species=inputs.species,
            strain=inputs.strain,
            plot_title=grid.plot_title or None,
            record_presentation=records.presentations[0] if records.presentations else None,
        )
    if draws_legend(legend.table):
        legend_config = LegendDrawingConfigurator(
            profile=grid.profile,
            canvas_config=legend.canvas_config,
        )
        legend_measurement = measure_legend(
            legend_config,
            legend.table,
            placement=legend.canvas_config.legend_position,
            wrap_width=grid_layout.bounds.width,
        )
    legend_row_facts = LegendRowFacts(records=records.records, sources=legend.sources, legend_table=legend.table)
    merged_canvas = Drawing(
        filename=f"{inputs.output_prefix}.svg",
        size=(f"{grid_layout.bounds.width}px", f"{grid_layout.bounds.height}px"),
        viewBox=(
            f"0 0 {grid_layout.bounds.width} {grid_layout.bounds.height}"
        ),
        debug=False,
    )
    attach_legend_row_facts(merged_canvas, legend_row_facts)
    record_targets, grid_overlay_obstacles = _merge_grid_records(grid, merged_canvas, drawings.results, grid_layout)
    # The grid is the outermost composition; its records keep their own canvas.
    composition = _composition_inputs(cfg, plot_title_content, grid.plot_title_position)
    title_target = place_title(merged_canvas, composition)
    legend_placement = LegendPlacement(str(inputs.legend))
    placed_legend = (
        place_legend(merged_canvas, circular_legend_content, legend_placement, legend_measurement, legend.table)
        if legend_measurement is not None
        else None
    )
    compose_drawing(
        merged_canvas,
        composition,
        CompositionPrimary(grid_layout.bounds, tuple(record_targets), tuple(grid_overlay_obstacles)),
        legend_placement,
        placed_legend,
        title_target,
    )
    _attach_circular_label_layouts(
        merged_canvas, [result.label_layout for result in drawings.results]
    )
    if drawings.track_slot_geometry_records:
        attach_track_slot_geometry(merged_canvas, circular_track_slot_geometry(drawings.track_slot_geometry_records))
    return merged_canvas


def assemble_circular_diagram_from_records(
    records: Sequence[SeqRecord],
    inputs: CircularAssemblyInputs,
    *,
    layout: CircularMultiRecordOptions | None = None,
    _record_transforms: Sequence[RecordDisplayTransform] | None = None,
    _record_presentations: Sequence[RecordPresentation] | None = None,
) -> Drawing:
    """Build and assemble a circular diagram grid from multiple records."""
    cfg = _assembly_config(inputs)
    if not records:
        raise ValidationError("records is empty")
    layout = _multi_record_layout(layout)
    if layout.record_layout == "one_circle":
        return _assemble_one_circle(records, inputs, layout, _record_transforms, _record_presentations)
    grid = _plan_circular_grid(cfg, records, inputs, layout, _record_transforms, _record_presentations)
    legend = _circular_grid_legend(grid)
    return _compose_circular_grid(grid, legend, _assemble_grid_records(grid, legend))


_CIRCULAR_LABEL_LAYOUTS_ATTR = "_gbdraw_circular_label_layouts"
_LABEL_FIT_ATTR = "_gbdraw_label_fit"


def _attach_circular_label_layouts(
    drawing: Drawing,
    layouts: Sequence[CircularLabelLayout | None],
) -> None:
    setattr(
        drawing,
        _CIRCULAR_LABEL_LAYOUTS_ATTR,
        tuple(layout for layout in layouts if layout is not None),
    )


def _circular_label_layouts(drawing: Drawing) -> tuple[CircularLabelLayout, ...]:
    layouts = getattr(drawing, _CIRCULAR_LABEL_LAYOUTS_ATTR, ())
    return tuple(layout for layout in layouts if isinstance(layout, CircularLabelLayout))


def _unfit_row_verification(error: ValidationError) -> LabelFitVerification | None:
    """A row's assembly error that means the row does not fit, or None when the error must be raised.

    A label setting the engine cannot draw (``LabelLayoutError``) does not fit, and so do tracks that no longer fit
    (``TRACK_LAYOUT``): the figure assembled without the row's settings, so the row's settings caused it. Any other
    error, such as a missing file, is raised (OV-733).
    """

    if isinstance(error, LabelLayoutError):
        return LabelFitVerification(outcome="stop", canvas_size=None, reason=PlainReason("labels_not_placed"))
    if track_layout_reason(error) is not None:
        # The row's settings leave the tracks no room (OV-1266, D-07).
        return LabelFitVerification(outcome="stop", canvas_size=None, reason=PlainReason("tracks_do_not_fit"))
    return None


# A Circular assembly: the configuration, the label fit row's overrides, and whether its labels may be packed.
_CircularAssemble: TypeAlias = Callable[[GbdrawConfig, Mapping[str, LabelFitValue], DrawnLabelPass], Drawing]
# The padded content of a Circular map grows about 2 px per px of radius (the map's diameter).
_CIRCULAR_PX_PER_RADIUS = 2.0


@dataclass(frozen=True)
class _CircularPass:
    """One Circular assembly: the configuration it drew and the drawing."""

    cfg: GbdrawConfig
    drawing: Drawing


def _circular_pass(assemble: _CircularAssemble, cfg: GbdrawConfig, label_pass: DrawnLabelPass) -> _CircularPass:
    return _CircularPass(cfg, assemble(cfg, {}, label_pass))


def _larger_labels_do_not_fit(drawing: Drawing) -> bool:
    """Whether a figure's labels took the larger Auto size ("by_room") and then do not fit as drawn: a legend or region
    labels may have moved some. A definition text over a track depends on the map alone, not on the labels' size."""

    layouts = _circular_label_layouts(drawing)
    return any(layout.larger_labels for layout in layouts) and not all(
        layout.fits or layout.definition_only for layout in layouts
    )


def _packer_skipped(built: _CircularPass, skipped: Sequence[PackerSkip]) -> bool:
    """Whether a pass left labels the packer was not tried on for one of ``skipped`` (CP-D11, OV-4449)."""

    return any(layout.packer_skipped in skipped for layout in _circular_label_layouts(built.drawing))


def _fitted_circular_pass(
    assemble: _CircularAssemble, cfg: GbdrawConfig, size: RequestedFigureSize, *, map_item: FigurePrimaryItem
) -> _CircularPass:
    """The Circular figure whose padded content fills the requested box (D-12): the largest radius that fits every
    requested side, applied as a multi-record canvas scales its records (``_scale_circular_cfg``).

    The first pass draws the configured radius, the auto figure. A smaller radius whose tracks cannot be drawn
    (``TRACK_LAYOUT``) is too small; any other error, and any error at the configured radius, is raised. A box the
    smallest drawn map does not fit is refused with that map's parts (D-13). A radius whose labels were not placed
    for lack of room (CAPACITY-STOP) left them out, and so does every smaller radius.

    The search draws its passes with today's label placement first (``"todays"``), as the probes place them, so a
    figure whose search ends in labels that fit today is drawn as today (CP-D11). Only when its kept pass does not
    fit (the box or the labels) and a pass skipped the packer where it may make labels fit (its label layout says
    "fit"), the search runs again with the packer there (``"packed_to_fit"``); at a radius whose today's pass did not
    skip it that way it keeps that pass, the same drawing, with its warnings. That figure is kept when it fits the box
    and its labels fit; otherwise today's figure (or refusal) stands. Only the kept search's warnings reach the caller.

    A kept pass that skipped the packer beside an overlap among embedded labels ("refusal") stops at the label fit
    check whatever the packer does, so no search packs such labels; its radius is drawn again with the packer
    (``"packed"``), with that pass's warnings only, so the refusal names the labels the packer leaves, as a figure
    without a requested size does (OV-4449).
    """

    radius = float(cfg.canvas.circular.radius)
    first_base = max(1, round(radius))

    def measure(base: int, label_pass: DrawnLabelPass) -> MeasuredBase[_CircularPass] | None:
        scaled = cfg if base == first_base else _scale_circular_cfg(cfg, scale=base / radius)
        try:
            built = _circular_pass(assemble, scaled, label_pass)
        except ValidationError as error:
            if base < first_base and track_layout_reason(error) is not None:
                return None
            raise
        plan = applied_composition_plan(built.drawing)
        return MeasuredBase(
            figure_size_excess(plan, size),
            built,
            figure_size_parts(plan),
            left_out=labels_not_placed(_circular_label_layouts(built.drawing)),
        )

    # Today's passes, each with the Python warnings it raised, which the search keeps with the pass.
    todays: dict[int, tuple[MeasuredBase[_CircularPass] | None, tuple[warnings.WarningMessage, ...]]] = {}

    def today(base: int) -> MeasuredBase[_CircularPass] | None:
        with warnings.catch_warnings(record=True) as caught:
            measured = measure(base, "todays")
        todays[base] = (measured, tuple(caught))
        emit_caught_warnings(caught)
        return measured

    def packed(base: int) -> MeasuredBase[_CircularPass] | None:
        # A pass today's placement drew without a skip "packed_to_fit" packs is that pass (``PlacedCircularLabels``).
        measured, caught = todays.get(base, (None, ()))
        if measured is not None and not _packer_skipped(measured.built, PACKED_SKIPS["packed_to_fit"]):
            emit_caught_warnings(caught)
            return measured
        return measure(base, "packed_to_fit")

    def search(
        measured: Callable[[int], MeasuredBase[_CircularPass] | None],
    ) -> tuple[BaseLengthFit[_CircularPass], tuple[warnings.WarningMessage, ...]]:
        with warnings.catch_warnings(record=True) as caught:
            fit = fit_base_length(measured, first_base=first_base, slope=_CIRCULAR_PX_PER_RADIUS)
        return fit, tuple(caught)

    def fits_with_labels(fit: BaseLengthFit[_CircularPass]) -> bool:
        return fit.fits and circular_label_outcome(_circular_label_layouts(fit.built.drawing)) == "fits"

    fit, caught = search(today)
    if not fits_with_labels(fit) and any(
        measured is not None and _packer_skipped(measured.built, PACKED_SKIPS["packed_to_fit"])
        for measured, _caught in todays.values()
    ):
        packed_fit, packed_caught = search(packed)
        if fits_with_labels(packed_fit):
            fit, caught = packed_fit, packed_caught
    # Only a "refusal" skip is drawn again: packing a kept pass's "fit" skip would change the figure the search chose.
    if fit.fits and _packer_skipped(fit.built, ("refusal",)):
        return _circular_pass(assemble, fit.built.cfg, "packed")
    emit_caught_warnings(caught)
    if not fit.fits:
        raise figure_size_refusal(applied_composition_plan(fit.built.drawing), size, primary=map_item)
    return fit.built


def _checked_circular_drawing(
    assemble: _CircularAssemble,
    cfg: GbdrawConfig,
    *,
    warn_search_seconds: float,
    map_item: FigurePrimaryItem,
    auto_label_size: bool = False,
) -> Drawing:
    """Assemble a Circular figure and apply the figure size and label fit checks to it.

    The one owner of both for a single map and a multi-record canvas. A requested figure size sets the radius
    (``_fitted_circular_pass``), and that pass is the drawn figure; label fit rows draw at the same radius.
    Overlapping labels (or radial labels without room) raise ``LabelsDoNotFitError``; crossing leaders or labels
    over the definition text alone keep the drawing, warn, and attach the report and its search (rows searched for
    ``warn_search_seconds``). At a requested size, labels not placed for lack of room offer a larger figure of an
    estimated size, and labels no row of the label settings fits offer one without an estimate (PD-OI-114 r3).
    Every assembly of the figure, the rows' among them, and the definition row's probes share its annotation measures
    (``CircularAnnotationMeasures``). With ``auto_label_size`` no surface set the feature labels' size: they are drawn
    at the larger Auto size where they have room and then fit, else the whole figure is drawn at the config's size.
    A figure with a requested size always takes the config's, because larger labels would leave it a smaller map.
    """

    measures = CircularAnnotationMeasures()
    size = cfg.canvas.figure_size
    labels_by_room = auto_label_size and not size.requested

    def measured(drawn_cfg: GbdrawConfig, overrides: Mapping[str, LabelFitValue], label_pass: DrawnLabelPass) -> Drawing:
        with kept_annotation_measures(measures):
            return assemble(drawn_cfg, overrides, label_pass)

    def drawn_figure(drawn_cfg: GbdrawConfig, overrides: Mapping[str, LabelFitValue]) -> Drawing:
        if not labels_by_room or not overrides.keys().isdisjoint(FONT_SIZE_PATHS):
            return measured(drawn_cfg, overrides, "packed")
        figure = measured(drawn_cfg, overrides, "by_room")
        return measured(drawn_cfg, overrides, "packed") if _larger_labels_do_not_fit(figure) else figure

    if size.requested:
        drawn = _fitted_circular_pass(measured, cfg, size, map_item=map_item)
    else:
        drawn = _CircularPass(cfg, drawn_figure(cfg, {}))
    drawing = drawn.drawing
    drawn_sizes = [px for layout in _circular_label_layouts(drawing) if (px := layout.feature_label_px) is not None]
    if auto_label_size and drawn_sizes:
        note_drawn_label_size(drawing, drawn_sizes[0])

    def verify(overrides: Mapping[str, LabelFitValue]) -> LabelFitVerification:
        try:
            # A row is verified as it would be drawn, with the full placement and no capacity check. Labels nobody sized
            # are then drawn by room too, so a row may fit at the larger Auto size what it does not fit at the config's.
            with label_capacity_unchecked():
                verified = drawn_figure(drawn.cfg, overrides)
        except ValidationError as error:
            unfit = _unfit_row_verification(error)
            if unfit is None:
                raise
            return unfit
        layouts = _circular_label_layouts(verified)
        record_fits = {layout.record_index: layout.fit for layout in layouts}
        return LabelFitVerification(
            outcome=circular_label_outcome(layouts),
            canvas_size=drawing_size(verified),
            fit=sum(record_fits.values(), FITS),
            record_fits=record_fits,
        )

    larger: Callable[[float | None], LargerFigure] | None = None
    if size.requested:
        bind_export_size(drawing, size)
        plan = applied_composition_plan(drawing)

        def larger(ratio: float | None) -> LargerFigure:
            return larger_figure(plan, size, ratio)

    # The definition row's probes (``CircularLabelLayout.definition_probe``) count the lines against the paint the
    # assemblies measured, so they share the measures too.
    with kept_annotation_measures(measures):
        checked = check_circular_label_fit(
            _circular_label_layouts(drawing),
            verify,
            warn_search_seconds=warn_search_seconds,
            larger_figure=larger,
        )
    if checked is not None:
        setattr(drawing, _LABEL_FIT_ATTR, checked)
    return drawing


def _label_fit(drawing: Drawing) -> tuple[LabelFitReport, CircularLabelFitSearch | None] | None:
    """A drawn figure's report and the search of its rows (a Linear figure's report has none)."""

    report, search = getattr(drawing, _LABEL_FIT_ATTR, (None, None))
    if isinstance(report, LabelFitReport) and (search is None or isinstance(search, CircularLabelFitSearch)):
        return report, search
    return None


def label_fit_report(drawing: Drawing) -> LabelFitReport | None:
    """The report of a figure drawn with labels that do not fit (crossing leaders, labels over
    the definition text, Linear region labels over other labels or lines), if any."""

    checked = _label_fit(drawing)
    return checked[0] if checked is not None else None


def label_fit_row(
    source: Drawing | LabelsDoNotFitError, kind: LabelFitRowKind, *, deadline: float | None = None
) -> LabelFitRow | None:
    """Compute one row of a report, until a ``time.monotonic()`` ``deadline`` if given.

    ``source`` is a figure drawn with a report or the error of a figure that
    was not drawn. Rows that the bounded search did not reach are
    ``not_computed`` in the report; this returns the computed row (rows found
    earlier cost nothing), or ``not_computed`` again when ``deadline`` came
    first.
    """

    if isinstance(source, LabelsDoNotFitError):
        return source.row_search.row(kind, deadline=deadline) if source.row_search is not None else None
    checked = _label_fit(source)
    return checked[1].row(kind, deadline=deadline) if checked is not None and checked[1] is not None else None


def _circular_builder_options(
    options: CircularDiagramOptions | None,
    *,
    one_circle: bool = False,
) -> CircularDiagramOptions:
    if options is None:
        return resolve_circular_diagram_options(CircularDiagramOptions(), one_circle=one_circle)
    if isinstance(options, CircularDiagramOptions):
        return resolve_circular_diagram_options(options, one_circle=one_circle)
    raise ValidationError("options must be CircularDiagramOptions.")


def _linear_builder_options(
    options: LinearDiagramOptions | None,
) -> LinearDiagramOptions:
    if options is None:
        return resolve_linear_diagram_options(LinearDiagramOptions())
    if isinstance(options, LinearDiagramOptions):
        return resolve_linear_diagram_options(options)
    raise ValidationError("options must be LinearDiagramOptions.")


def label_priority_map(options: CircularDiagramOptions | LinearDiagramOptions) -> Mapping[str, Sequence[str]]:
    """The qualifier priority, by feature type, that a diagram of ``options`` names its labels from: the
    ``priority_map`` of ``labels.filtering`` (:func:`label_filter_maps`) of the config its builder resolves
    (:func:`_resolve_diagram_options_config` over the mode's builder options). A type it does not name takes
    ``DEFAULT_LABEL_PRIORITY`` (:func:`priority_label`)."""

    builder = (
        _linear_builder_options(options) if isinstance(options, LinearDiagramOptions)
        else _circular_builder_options(options)
    )
    filtering = label_filter_maps(_resolve_diagram_options_config(builder).labels.filtering.as_dict())
    return cast("Mapping[str, Sequence[str]]", filtering["priority_map"])


def build_circular_diagram(
    gb_record: SeqRecord,
    *,
    options: CircularDiagramOptions | None = None,
    _resolved_feature_inputs: ResolvedFeatureInputs | None = None,
    _resolved_record_features: tuple[ResolvedRecordFeatureInputs, ...] = (),
    _record_context: CircularRecordContext | None = None,
    _resolved_annotations: ResolvedAnnotationBundle | None = None,
    _file_names: Mapping[str, str] | None = None,
    _label_fit_warn_search_seconds: float = WARN_SEARCH_SECONDS,
) -> Drawing:
    """Build a circular diagram using mode-specific typed options.

    ``_record_context`` carries what the request planned for the record (its display transform and presentation,
    precomputed depth tracks); ``_file_names`` are the request's names of the files it reads copies of.
    """

    options = _circular_builder_options(options)
    _check_single_circular_depth_options(options)
    output = options.output
    tracks = options.tracks

    cfg = _resolve_diagram_options_config(options)
    record_context = CircularRecordContext() if _record_context is None else _record_context
    # Read every file once: the label fit rows reassemble the figure, on the
    # Web after its staged files are deleted (OV-720, OV-732).
    conservation_inputs = read_conservation_inputs(
        options.conservation_search_results or options.conservation_blast_files, _file_names
    )
    feature_inputs = _feature_inputs_read_once(
        options, load_comparison_colors=False, resolved_inputs=_resolved_feature_inputs
    )
    annotations = read_annotation_options(options.annotations, mode="circular")
    depth_tracks = (
        None
        if record_context.precomputed_depth_track_specs is not None
        else freeze_depth_tracks(depth_track_cells([gb_record], options))
    )

    def assemble(
        drawn_cfg: GbdrawConfig, overrides: Mapping[str, LabelFitValue], label_pass: DrawnLabelPass
    ) -> Drawing:
        config_overrides, row_center_reserved_radius = split_row_option_values(overrides)
        return assemble_circular_diagram_from_record(
            gb_record,
            CircularAssemblyInputs(
                cfg=with_fit_row_overrides(drawn_cfg, config_overrides, set_paths=_set_config_paths(options)),
                selected_features_set=options.selected_features_set,
                feature_shapes=options.feature_shapes,
                output_prefix="out",
                legend=output.legend if output else "right",
                dinucleotide=options.dinucleotide,
                window=options.window,
                step=options.step,
                depth_window=options.depth_window,
                depth_step=options.depth_step,
                _resolved_depth_tracks=depth_tracks,
                feature_density_tracks=options.feature_density_tracks,
                conservation_blast_files=conservation_inputs,
                conservation_dataframes=options.conservation_dataframes,
                conservation_reference=options.conservation_reference,
                conservation_labels=options.conservation_labels,
                conservation_colors=options.conservation_colors,
                conservation_ring_width=options.conservation_ring_width,
                conservation_ring_gap=options.conservation_ring_gap,
                # The builder options resolved omitted thresholds from the mode profile.
                evalue=cast(float, options.evalue),
                bitscore=cast(float, options.bitscore),
                identity=cast(float, options.identity),
                alignment_length=cast(int, options.alignment_length),
                species=options.species,
                strain=options.strain,
                plot_title=options.plot_title,
                plot_title_position=(
                    output.plot_title_position
                    if output and output.plot_title_position is not None
                    else CIRCULAR_DEFAULT_PLOT_TITLE_POSITION
            ),
            plot_title_font_size=options.plot_title_font_size,
            keep_full_definition_with_plot_title=options.keep_full_definition_with_plot_title,
            definition_font=_requested_definition_font(options, drawn_cfg, config_overrides),
            # The "narrow the inside tracks" row sets the radius (PD-OI-097).
            center_reserved_radius=(
                row_center_reserved_radius
                if row_center_reserved_radius is not None
                else tracks.center_reserved_radius if tracks else None
            ),
            circular_track_slots=tracks.circular_track_slots if tracks else None,
            circular_track_axis_index=tracks.circular_track_axis_index if tracks else None,
            annotation_options=annotations,
            _resolved_annotations=_resolved_annotations,
            _resolved_feature_inputs=feature_inputs,
            _resolved_record_features=_resolved_record_features,
            _label_pass=label_pass,
            ),
            _record_context=record_context,
        )

    return _checked_circular_drawing(
        assemble, cfg, warn_search_seconds=_label_fit_warn_search_seconds, map_item="map",
        auto_label_size=_label_size_is_auto(options, cfg),
    )


def _build_linear_diagram(
    records: Sequence[SeqRecord],
    *,
    options: LinearDiagramOptions | None = None,
    layout: LinearMultiRecordOptions | None = None,
    similarity_alignment: SimilarityAlignmentPlan | None = None,
    losatp_cache: LosatpCacheManager | None = None,
    protein_extraction: ProteinExtractionResult | None = None,
    _resolved_feature_inputs: ResolvedFeatureInputs | None = None,
    _resolved_record_features: tuple[ResolvedRecordFeatureInputs, ...] = (),
    _return_build_result: bool = False,
    _record_transforms: Sequence[RecordDisplayTransform] | None = None,
    _record_presentations: Sequence[RecordPresentation] | None = None,
    _alignment_anchor_centers: Sequence[float | None] | None = None,
    _feature_anchor: FeatureAnchorPlacement | None = None,
    _resolved_annotations: ResolvedAnnotationBundle | None = None,
) -> Drawing | LinearDiagramBuildResult:
    """Build a linear diagram using mode-specific typed options."""

    options = decide_linear_wrap(
        _linear_builder_options(options),
        records=records,
        layout=layout,
        similarity_alignment=similarity_alignment,
    )
    output = options.output
    tracks = options.tracks
    cfg = _resolve_diagram_options_config(options)
    normalized_collinearity_anchor_mode = normalize_collinearity_anchor_mode(
        str(options.collinearity_anchor_mode)
    )
    # Read every file once: the label fit row reassembles the figure (OV-732).
    feature_inputs = _feature_inputs_read_once(
        options,
        load_comparison_colors=_linear_has_comparisons(
            blast_files=options.blast_files,
            linear_comparisons=options.linear_comparisons,
            protein_comparisons=options.protein_comparisons,
            collinearity_blocks=options.collinearity_blocks,
            losat_search=options.losat_search,
        ),
        resolved_inputs=_resolved_feature_inputs,
    )
    annotations = read_annotation_options(options.annotations, mode="linear")
    depth_tracks = freeze_depth_tracks(
        depth_track_cells(records, options, depth_track_heights=options.depth_track_heights)
    )

    def assemble(
        overrides: Mapping[str, LabelFitValue], label_rooms: LabelRoomProposal | FeatureLabelRows
    ) -> Drawing | LinearDiagramBuildResult:
        return assemble_linear_diagram_from_records(
            records,
            LinearAssemblyInputs(
                cfg=with_config_overrides(cfg, overrides),
                blast_files=options.blast_files,
                linear_comparisons=options.linear_comparisons,
                protein_comparisons=options.protein_comparisons,
                orthogroups=options.orthogroups,
                losat_search=options.losat_search,
                pairwise_match_style=options.pairwise_match_style,
                collinearity_blocks=options.collinearity_blocks,
                collinearity_params=options.collinearity_params,
                collinearity_unit_mode=options.collinearity_unit_mode,
                collinearity_anchor_mode=normalized_collinearity_anchor_mode,
                collinearity_search_scope=options.collinearity_search_scope,
                collinearity_color_mode=options.collinearity_color_mode,
                losatp_cache=losatp_cache,
                protein_extraction=protein_extraction,
                orthogroup_membership_mode=options.orthogroup_membership_mode,
                collinear_infer_orthogroups=options.collinear_infer_orthogroups,
                collinear_max_paralog_links_per_orthogroup=options.collinear_max_paralog_links_per_orthogroup,
                similarity_alignment=similarity_alignment,
                selected_features_set=options.selected_features_set,
                feature_shapes=options.feature_shapes,
                output_prefix="out",
                legend=output.legend if output else "right",
                dinucleotide=options.dinucleotide,
                window=options.window,
                step=options.step,
                depth_window=options.depth_window,
                depth_step=options.depth_step,
                _resolved_depth_tracks=depth_tracks,
                feature_density_tracks=options.feature_density_tracks,
                linear_track_slots=tracks.linear_track_slots if tracks else None,
                linear_track_axis_index=tracks.linear_track_axis_index if tracks else None,
                annotation_options=annotations,
                _resolved_annotations=_resolved_annotations,
                plot_title=options.plot_title,
                plot_title_position=(
                    output.plot_title_position
                    if output and output.plot_title_position is not None
                    else LINEAR_DEFAULT_PLOT_TITLE_POSITION
            ),
            plot_title_font_size=options.plot_title_font_size,
            # The builder options resolved omitted thresholds from the mode profile.
            evalue=cast(float, options.evalue),
            bitscore=cast(float, options.bitscore),
            identity=cast(float, options.identity),
            alignment_length=cast(int, options.alignment_length),
            _resolved_feature_inputs=feature_inputs,
            _resolved_record_features=_resolved_record_features,
            _alignment_anchor_centers=_alignment_anchor_centers,
            _feature_anchor=_feature_anchor,
            _label_rooms=label_rooms,
            ),
            layout=layout,
            _record_transforms=_record_transforms,
            _record_presentations=_record_presentations,
            _return_build_result=_return_build_result,
        )

    return _checked_linear_build(
        assemble,
        features_separated=bool(cfg.canvas.resolve_overlaps),
        figure_size=cfg.canvas.figure_size,
    )


def _unplaced_translations(
    records: Sequence[SeqRecord],
    layout: LinearMultiRecordOptions | None,
    feature_anchor: FeatureAnchorPlacement | None,
) -> tuple[LinearRecordTranslation, ...]:
    """The stored translations of the records an ``anchor_feature`` does not place (all of them without one)."""

    translations = tuple(layout.record_translations) if layout is not None else ()
    if feature_anchor is None:
        return translations
    placed = {
        str(key)
        for key, status in zip(stable_record_keys(records), feature_anchor.statuses, strict=True)
        if status != "unmatched"
    }
    return tuple(item for item in translations if str(item.record_key) not in placed)


def _linear_drawing(result: Drawing | LinearDiagramBuildResult) -> Drawing:
    return result.drawing if isinstance(result, LinearDiagramBuildResult) else result


def _linear_label_fit(drawing: Drawing) -> LinearLabelFit:
    label_fit = getattr(drawing, LINEAR_LABEL_FIT_ATTR, None)
    return label_fit if isinstance(label_fit, LinearLabelFit) else LinearLabelFit()


_LinearAssemble: TypeAlias = Callable[
    [Mapping[str, LabelFitValue], LabelRoomProposal | FeatureLabelRows], Drawing | LinearDiagramBuildResult
]


def _checked_linear_build(
    assemble: _LinearAssemble,
    *,
    features_separated: bool,
    figure_size: RequestedFigureSize,
) -> Drawing | LinearDiagramBuildResult:
    """Assemble a Linear figure and apply the figure size and label fit checks to it.

    A figure whose region labels request room (feature labels in a new row,
    LP-D82 ``RGN-YIELD-ROW``, a region label moved past the letters of
    another, or both), each request measured past the moves the requests before it ask
    for (a feature label they move is met, and moved on, only in the row they
    ask for), is assembled once more with it, and that figure is kept when
    ``keeps_feature_label_rows`` accepts it and it fits a requested height
    (``fits_figure_height``). Otherwise, for each region label that figure
    still has over another label or line, the request of at most one label
    is left out (``FeatureLabelRows.left_out_by``: the label's own request,
    or, when it requested nothing, that of the last placed of the labels that
    requested room and that it meets or that moved a feature label it meets), the other labels propose their
    requests again past the labels before them where these are drawn
    (``LabelRoomProposal``), and those are tried the same way. Each try
    leaves out the request of at least one more label, and the tries end when a refused
    figure names none or no label requests room. When no label
    requests room, the first figure is drawn; when no try is kept, the refused
    try with the fewest region label overlaps among those that fit a requested
    height and have no count the keep rule checks larger than the first
    figure's (``draws_refused_figure``; the earliest on a tie), or the first
    figure when none has fewer. A try that does not fit a requested height is
    never drawn, kept or not. A requested figure width sets the sequence width
    (D-09) by measuring the figure ``build`` draws (kept, refused and drawn, or
    the first); label fit rows draw at the same sequence width. That figure
    must fit a requested height (``check_figure_height``): only the first
    figure can be refused, as before the tries. A figure drawn with labels that
    do not fit keeps its report (the Web notice).
    """

    def build(overrides: Mapping[str, LabelFitValue]) -> Drawing | LinearDiagramBuildResult:
        first = assemble(overrides, LabelRoomProposal())
        label_fit = _linear_label_fit(_linear_drawing(first))
        rows = label_fit.new_rows
        left_out: frozenset[tuple[int, int]] = frozenset()
        drawn, drawn_fit = first, label_fit.fit
        while rows is not None:
            second = assemble(overrides, rows)
            after = _linear_label_fit(_linear_drawing(second))
            # A try that does not fit a requested height is never drawn; its conflicts still lead to the next try.
            if fits_figure_height(applied_composition_plan(_linear_drawing(second)), figure_size):
                if keeps_feature_label_rows(replace(label_fit, new_rows=rows), after):
                    return second
                if draws_refused_figure(label_fit.fit, drawn_fit, after.fit):
                    drawn, drawn_fit = second, after.fit
            named = rows.left_out_by(after.region_conflicts)
            if not named:
                break
            # The labels left out request nothing, so each try leaves out more of them, and the tries end.
            left_out |= named
            rows = _linear_label_fit(_linear_drawing(assemble(overrides, LabelRoomProposal(left_out)))).new_rows
        return drawn

    fitted: dict[str, LabelFitValue] = {}
    if figure_size.width is None:
        result = build({})
    else:

        target = figure_size.width.px

        def measure(base: int) -> MeasuredBase[Drawing | LinearDiagramBuildResult]:
            built = build({LINEAR_SEQUENCE_WIDTH_PATH: base})
            plan = applied_composition_plan(_linear_drawing(built))
            return MeasuredBase(plan.content_bounds.width - target, built, figure_size_parts(plan))

        # The composed width grows about 1 px per px of sequence width.
        fit = fit_base_length(measure, first_base=max(1, math.floor(target)), slope=1.0)
        if not fit.fits:
            raise figure_too_narrow(
                applied_composition_plan(_linear_drawing(fit.built)),
                figure_size.width,
                primary="record_ends",
            )
        result = fit.built
        fitted[LINEAR_SEQUENCE_WIDTH_PATH] = fit.base

    def verify(overrides: Mapping[str, LabelFitValue]) -> LabelFitVerification:
        try:
            verified = _linear_drawing(build({**overrides, **fitted}))
        except ValidationError as error:
            unfit = _unfit_row_verification(error)
            if unfit is None:
                raise
            return unfit
        label_fit = _linear_label_fit(verified)
        return LabelFitVerification(label_fit.outcome, drawing_size(verified), label_fit.fit)

    drawing = _linear_drawing(result)
    if figure_size.requested:
        check_figure_height(applied_composition_plan(drawing), figure_size, primary="records")
        bind_export_size(drawing, figure_size)
    report = check_linear_label_fit(_linear_label_fit(drawing), verify, features_separated=features_separated)
    if report is not None:
        setattr(drawing, _LABEL_FIT_ATTR, (report, None))
    return result


def build_linear_diagram(
    records: Sequence[SeqRecord],
    *,
    options: LinearDiagramOptions | None = None,
    layout: LinearMultiRecordOptions | None = None,
    similarity_alignment: SimilarityAlignmentPlan | None = None,
    losatp_cache: LosatpCacheManager | None = None,
    protein_extraction: ProteinExtractionResult | None = None,
    _resolved_feature_inputs: ResolvedFeatureInputs | None = None,
    _resolved_record_features: tuple[ResolvedRecordFeatureInputs, ...] = (),
    _record_transforms: Sequence[RecordDisplayTransform] | None = None,
    _record_presentations: Sequence[RecordPresentation] | None = None,
    _alignment_anchor_centers: Sequence[float | None] | None = None,
    _feature_anchor: FeatureAnchorPlacement | None = None,
    _resolved_annotations: ResolvedAnnotationBundle | None = None,
) -> Drawing:
    """Build a linear diagram using mode-specific typed options."""

    result = _build_linear_diagram(
        records,
        options=options,
        layout=layout,
        similarity_alignment=similarity_alignment,
        losatp_cache=losatp_cache,
        protein_extraction=protein_extraction,
        _resolved_feature_inputs=_resolved_feature_inputs,
        _resolved_annotations=_resolved_annotations,
        _resolved_record_features=_resolved_record_features,
        _record_transforms=_record_transforms,
        _record_presentations=_record_presentations,
        _alignment_anchor_centers=_alignment_anchor_centers,
        _feature_anchor=_feature_anchor,
    )
    return cast(Drawing, result)


def build_linear_diagram_result(
    records: Sequence[SeqRecord],
    *,
    options: LinearDiagramOptions | None = None,
    layout: LinearMultiRecordOptions | None = None,
    similarity_alignment: SimilarityAlignmentPlan | None = None,
    losatp_cache: LosatpCacheManager | None = None,
    protein_extraction: ProteinExtractionResult | None = None,
    _resolved_feature_inputs: ResolvedFeatureInputs | None = None,
    _resolved_record_features: tuple[ResolvedRecordFeatureInputs, ...] = (),
    _record_transforms: Sequence[RecordDisplayTransform] | None = None,
    _record_presentations: Sequence[RecordPresentation] | None = None,
    _alignment_anchor_centers: Sequence[float | None] | None = None,
    _feature_anchor: FeatureAnchorPlacement | None = None,
    _resolved_annotations: ResolvedAnnotationBundle | None = None,
) -> LinearDiagramBuildResult:
    """Build a Linear drawing with its computed analysis metadata."""

    result = _build_linear_diagram(
        records,
        options=options,
        layout=layout,
        similarity_alignment=similarity_alignment,
        losatp_cache=losatp_cache,
        protein_extraction=protein_extraction,
        _resolved_feature_inputs=_resolved_feature_inputs,
        _resolved_annotations=_resolved_annotations,
        _resolved_record_features=_resolved_record_features,
        _record_transforms=_record_transforms,
        _record_presentations=_record_presentations,
        _alignment_anchor_centers=_alignment_anchor_centers,
        _feature_anchor=_feature_anchor,
        _return_build_result=True,
    )
    if not isinstance(result, LinearDiagramBuildResult):  # pragma: no cover
        raise ValidationError("The Linear diagram builder did not return metadata.")
    return result


def _one_circle_config(cfg: GbdrawConfig, set_paths: frozenset[str]) -> GbdrawConfig:
    """The geometry several records on one circle take where the caller's config overrides leave it: the GC
    content track half as wide (``one_circle_track_ratio_factors``, D-12); the profile sets their GC defaults
    (``ONE_CIRCLE_CONFIG_OVERRIDES``). A value the caller sets is kept, but for the depth track, which one circle
    does not draw (``drawn_on_one_circle``)."""

    canvas = replace(cfg.canvas, show_depth=False)
    if not any(path.startswith("canvas.circular.track_ratio_factors") for path in set_paths):
        factors = one_circle_track_ratio_factors(canvas.circular.track_ratio_factors)
        canvas = replace(canvas, circular=replace(canvas.circular, track_ratio_factors=factors))
    return replace(cfg, canvas=canvas)


def build_circular_multi_diagram(
    records: Sequence[SeqRecord],
    *,
    options: CircularDiagramOptions | None = None,
    layout: CircularMultiRecordOptions | None = None,
    _resolved_feature_inputs: ResolvedFeatureInputs | None = None,
    _resolved_record_features: tuple[ResolvedRecordFeatureInputs, ...] = (),
    _record_transforms: Sequence[RecordDisplayTransform] | None = None,
    _record_presentations: Sequence[RecordPresentation] | None = None,
    _resolved_annotations: ResolvedAnnotationBundle | None = None,
    _file_names: Mapping[str, str] | None = None,
    _label_fit_warn_search_seconds: float = WARN_SEARCH_SECONDS,
) -> Drawing:
    """Build a circular grid, or records on one circle (``layout.record_layout``), using mode-specific typed
    options; ``_file_names`` are the request's names of the files it reads copies of."""

    layout = _multi_record_layout(layout)
    one_circle = layout.record_layout == "one_circle"
    options = _circular_builder_options(options, one_circle=one_circle)
    if one_circle:
        # One circle draws no depth, conservation ring or region annotation; the plan names what it left out
        # (``one_circle_omissions``).
        options = drawn_on_one_circle(options)
        _resolved_annotations = None
    output = options.output
    tracks = options.tracks
    cfg = _resolve_diagram_options_config(options)
    if one_circle:
        cfg = _one_circle_config(cfg, _set_config_paths(options))
    # Read every file once: the label fit rows reassemble the figure, on the
    # Web after its staged files are deleted (OV-720, OV-732).
    conservation_inputs = read_conservation_inputs(
        options.conservation_search_results or options.conservation_blast_files, _file_names
    )
    feature_inputs = _feature_inputs_read_once(
        options, load_comparison_colors=False, resolved_inputs=_resolved_feature_inputs
    )
    annotations = read_annotation_options(options.annotations, mode="circular")
    depth_tracks = freeze_depth_tracks(depth_track_cells(records, options))

    def assemble(
        drawn_cfg: GbdrawConfig, overrides: Mapping[str, LabelFitValue], label_pass: DrawnLabelPass
    ) -> Drawing:
        config_overrides, row_center_reserved_radius = split_row_option_values(overrides)
        return assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                cfg=with_fit_row_overrides(drawn_cfg, config_overrides, set_paths=_set_config_paths(options)),
                conservation_blast_files=conservation_inputs,
                conservation_dataframes=options.conservation_dataframes,
                conservation_reference=options.conservation_reference,
                conservation_labels=options.conservation_labels,
                conservation_colors=options.conservation_colors,
                conservation_ring_width=options.conservation_ring_width,
                conservation_ring_gap=options.conservation_ring_gap,
                selected_features_set=options.selected_features_set,
                feature_shapes=options.feature_shapes,
                output_prefix="out",
                legend=output.legend if output else "right",
                dinucleotide=options.dinucleotide,
                window=options.window,
                step=options.step,
                depth_window=options.depth_window,
                depth_step=options.depth_step,
                _resolved_depth_tracks=depth_tracks,
                feature_density_tracks=options.feature_density_tracks,
                species=options.species,
                strain=options.strain,
                plot_title=options.plot_title,
                plot_title_position=(
                    output.plot_title_position
                    if output and output.plot_title_position is not None
                    else CIRCULAR_DEFAULT_PLOT_TITLE_POSITION
            ),
            plot_title_font_size=options.plot_title_font_size,
            keep_full_definition_with_plot_title=options.keep_full_definition_with_plot_title,
            definition_font=_requested_definition_font(options, drawn_cfg, config_overrides),
            # The "narrow the inside tracks" row sets the radius (PD-OI-097).
            center_reserved_radius=(
                row_center_reserved_radius
                if row_center_reserved_radius is not None
                else tracks.center_reserved_radius if tracks else None
            ),
            circular_track_slots=tracks.circular_track_slots if tracks else None,
            circular_track_axis_index=tracks.circular_track_axis_index if tracks else None,
            annotation_options=annotations,
            _resolved_annotations=_resolved_annotations,
            # The builder options resolved omitted thresholds from the mode profile.
            evalue=cast(float, options.evalue),
            bitscore=cast(float, options.bitscore),
            identity=cast(float, options.identity),
            alignment_length=cast(int, options.alignment_length),
            _resolved_feature_inputs=feature_inputs,
            _resolved_record_features=_resolved_record_features,
            _label_pass=label_pass,
            ),
            layout=layout,
            _record_transforms=_record_transforms,
            _record_presentations=_record_presentations,
        )

    return _checked_circular_drawing(
        assemble, cfg, warn_search_seconds=_label_fit_warn_search_seconds, map_item="maps",
        auto_label_size=_label_size_is_auto(options, cfg),
    )


__all__ = [
    "DEFAULT_SELECTED_FEATURES",
    "LinearDiagramMetadata",
    "build_circular_diagram",
    "build_circular_multi_diagram",
    "build_linear_diagram",
]
