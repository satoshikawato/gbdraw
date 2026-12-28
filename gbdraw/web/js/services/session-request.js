// @ts-check
import { storedRegionWindows, writeCanonicalRecordReverseComplement } from './record-display-model.js';
import { loadedResourceFileName, nameAsStored, storedResourceName } from './loaded-resource-names.js';
import {
  INPUT_TYPES, inputSourceFiles, inputSourceSlotFiles, inputTypeOfSourceKind, inputTypeSpec,
  recordSourceOf, recordSourceSlotIds, storedRecordSourceResourceIds
} from './input-types.js';
/** @import { InputType, LinearSeqWindow } from './drawing/inputs.js' */
/** @import { IdentityRequestRecord, NamedCardRecord, NamedCardRecords } from './record-draw-selection.js' */
/** @import { LosatRequestRing } from './circular-conservation-keys.js' */
import { cardCropWindow, losatRecordGencode, readStoredCardGencode, ringGenomeFileLists, ringGenomeIdLists } from './drawing/inputs.js';
/** @import { InputSlot } from './input-types.js' */
/** @import { CircularLayoutDraft } from './one-circle-layout.js' */
import {
  canonicalFeatureOverrides,
  canonicalFeaturePlacements,
  featureDraftMap,
  featureIdentityKeyOf,
  requestFeatureOverrides,
  requestFeaturePlacements
} from './feature-placement.js';
import { resultRenderedFeatures } from './feature-catalog.js';
import { storedProteinResultMode } from './imported-comparison-intent.js';
export { canonicalFeaturePlacements } from './feature-placement.js';
import { buildDefaultColorOverrideTsv, normalizePaletteColors } from '../utils/color-utils.js';
import { splitTypedList } from '../utils/typed-list.js';
import {
  EDITOR_TABLE_OPTIONS,
  editorTableRef,
  markedRows,
  parseBlacklistWords,
  parseColorTable,
  parsePriorityRules,
  parseSpecificRules,
  parseWhitelistRules,
  serializeLabelWhitelistRules,
  serializeQualifierPriorityRules,
  serializeSpecificRules,
  withImportedBlacklistWords,
  importedDefaultColors
} from './file-imports.js';
/** @import { UndoneTrackHide } from './setting-application.js' */
/** @import { FileImports } from './file-imports.js' */
import {
  buildBulkLabelProjection,
  parseLabelOverrideTsv,
  serializeLabelOverrideRows
} from './label-override-table.js';
import {
  featureVisibilityRows,
  parseFeatureVisibilityRules,
  serializeFeatureVisibilityRules
} from './feature-visibility.js';
import {
  circularRendererName,
  applyCircularGeometryShortcuts,
  buildCircularTrackSlotPayload,
  CIRCULAR_TRACK_RENDERERS,
  GLOBAL_SUPPRESS_PARAM,
  circularTrackSlotHiddenBySuppressForm,
  CIRCULAR_SLOT_SIZE_FIELDS,
  createDefaultCircularTrackSlots,
  normalizeNt,
  placeCircularStackForGenerate,
  hasCircularGeometryShortcuts,
  circularTrackAxisIndexOf,
  inferLegacyAxisIndexFromFeature,
  parseCircularTrackSlotSpecs,
  effectiveSlotPlacement,
  circularRequestSlotsWithPlacedLanes
} from './circular-track-slot-model.js';
import { countGenBankRecords } from './genbank-header.js';
import { LEGEND_EDIT_CONFIG_PATHS, legendEditConfigLeaves, pythonLegendRowKeys, pythonRowsOfResults } from './legend-draft-rows.js';
import { readStoredLegendRows, readStoredLegendTexts } from './stored-legend-rows.js';
import { isLegendOrderEdited } from './legend-svg.js';
import { normalizeLegendColorOverrides } from './style-overrides.js';
import { normalizeCanvasPadding } from './canvas-padding.js';
import { drawingDrawnResults } from './feature-visibility.js';
/** @import { DisplayedDrawnInputs } from './feature-visibility.js' */
/** @import { LegendEditConfigLeaves } from './legend-draft-rows.js' */
/** @import { PythonLegendKey } from './legend-svg.js' */
import { DEFAULT_LINEAR_OUTPUT_PREFIX, downloadSafeName } from '../utils/download-names.js';
import { projectCircularMeasureDraft } from './circular-track-measure.js';
import {
  buildLinearTrackSlotPayload,
  linearTrackSlotHeightPayload,
  LINEAR_TRACK_RENDERERS,
  LINEAR_TRACK_SLOT_SCHEMA_VERSION,
  effectiveLinearSlotPlacement,
  linearTrackAxisIndexOf,
  migrateLinearTrackSlotsToCurrentSchema,
  parseLinearTrackSlotSpecs,
  placeLinearStackForGenerate
} from './linear-track-slot-model.js';
import { draftDrawsDepth, drawnTrackHidden, requestTrackSlots } from './track-legend-rows.js';
/** @import { TrackVisibilityDrawing } from './track-legend-rows.js' */
import {
  activeDepthTrackIndices,
  depthFileSlotsFromValue,
  syncDepthSlotLabels,
  defaultDepthSeriesLabel,
  depthSeriesDefaultColor,
  importedDepthSeriesColor,
  isRecordMajorDepthFileMatrix,
  normalizeRecordMajorDepthFileRows,
  parseDepthTrackIndexIdentity,
  DEPTH_SERIES_DEFAULTS,
  depthSeriesValueFits,
  SERIES_SETTINGS,
  SERIES_TICKS
} from './depth-track-state.js';
/** @import { DepthSeriesKey, RawDepthTrackConfig } from './depth-track-state.js' */
import {
  circularDrawingRecordSet,
  circularFormCrop,
  circularRecordEntries,
  circularRecordRange,
  isSingleCircularJourney,
  recordOrderPlaces,
  recordOrderSelector
} from './record-options.js';
import {
  cardHoldsRecordKey, expandedRecordKey, linearSeqRecordKey, namedRecordSelectorOf, placeNamedCardRecords, readNamedCardRecords,
  recordKeyExpansion, recordOrderRows, recordRowNumbers, recordSelectorNumber, sameSelectedRecord
} from './record-draw-selection.js';
import { cardUids, requestRecordFile } from './session-drawings-upgrade.js';
import {
  defaultConservationSeriesLabel,
  distinctSchemeIndexes,
  orderedConservationSources,
  readRingColorScheme,
  readSchemeIndex,
  ringDrawnPositions,
  ringGenomeFilesInRingOrder,
  ringKeysOfFiles
} from './conservation-series.js';
import { CONSERVATION_COLOR_SCHEME_PATH } from '../utils/conservation-colors.generated.js';
import {
  resolveLinearRecordEffectiveDefinition,
  resolveLinearRecordEffectiveSubtitle
} from './linear-sources.js';
import {
  layoutCellKey,
  linearLayoutCells,
  linearLayoutPlaces,
  linearRecordLayoutHasSharedRow,
  readCanonicalRecordTranslations,
  readCanonicalSimilarityAlignmentPlan,
  recordTranslationsFor,
  requireCanonicalText,
  resolveEffectiveLinearRecordRows
} from './linear-record-layout.js';
import { resolveLinearLabelVisibility } from './linear-label-visibility.js';
import {
  CustomTrackPlanValidationError,
  assertValidCustomTrackPlan,
  automaticAnnotationTrackSlots,
  emittedCustomTrackAxisIndex,
  overlayReferenceIssues,
  stackTrackSlotsBySide,
  trackSlotRowEnabled,
  validateCustomTrackPlan,
  validateTrackSlotBindingInvariants
} from './track-slot-validation.js';
/** @import { CustomTrackPlan, CustomTrackPlanInput, OverlayCheckRow } from './track-slot-validation.js' */
import {
  ANNOTATION_RECORD_BINDING_KEY, annotationOptionsPayload, createDefaultAnnotationStyle, draftAnnotationSetsOfRequest,
  normalizeAnnotationSets
} from './annotation-state.js';
/** @import { SearchRecordSelector } from './sequence-search.js' */
import { classifyOptionalPositiveNumber, integerSettingOr, projectOptionalNumber } from '../utils/optional-positive-number.js';
import { diagnosticError, normalizeCaughtError } from '../utils/error-normalization.js';
/** @import { ComparisonPairDisplay } from '../utils/error-normalization.js' */
import { loadRepair } from '../utils/load-repairs.js';
import { repairByDescription } from '../utils/contract-repair.js';
import { isPlainObject, shapeViolations } from '../utils/contract-shape.js';
import { DEFINITION_LINE_STYLE_KINDS, requireDefinitionLineFontSizes } from './definition-line-style-state.js';
import { CANONICAL_REQUEST_DESCRIPTION } from '../contracts/request-shape.generated.js';
import { drawsOneCircle, oneCircleAdvOfLayout, oneCircleLeftOfRequest, oneCircleRequestLayout } from './one-circle-layout.js';
import {
  draftLinearRecordGap, readCircularRecordRanges, readLinearRecordGap, readOptionalColor, readScalarAxisLabels,
  readSeriesBaseline, readSeriesStyle
} from './config-field-readers.js';
import { ownEntry } from '../utils/own-entry.js';
import { toRaw } from '../utils/vue-raw.js';
import { UNKNOWN_CARD_RECORD, wholeRecordWindow, windowSpanOf } from './linear-card-windows.js';
/** @import { CardRecordFacts } from './linear-card-windows.js' */
/** @import { DrawingId } from './drawing-view.js' */
/** @import { LayoutEntry } from './linear-record-layout.js' */
/** @import { CardWindowRecordInput } from '../contracts/card-windows.generated.js' */
import { materializeLegacySimilarityAlignment } from './legacy-similarity-alignment.js';
import { liftLegacyRenderRequest } from './legacy-render-request.js';
/** @import { LinearWrapFormValue } from './linear-wrap-form.js' */
/** @import { FigureLengthFormValue } from './figure-size-form.js' */
/** @import { StoredLeafReadings, UnreadStoredRecord } from './stored-leaf-readings.js' */
import { LINEAR_WRAP_LENGTH_PATH, wrapFormValue } from './linear-wrap-form.js';
import { FIGURE_HEIGHT_PATH, FIGURE_WIDTH_PATH, figureLengthFormValue } from './figure-size-form.js';
import { featureDensityTrackIds, projectFeatureDensityTracks, requestFeatureDensityTracks } from './feature-density-tracks.js';
import { projectCircularRibbonDraft, requestCircularRibbons } from './circular-ribbons.js';
import { NO_STORED_READINGS, storedOneRecordIdKey, storedRecordIdOf } from './stored-leaf-readings.js';
import {
  CANONICAL_REQUEST_SCHEMA,
  COMPARISON_COLUMNS,
  CONFIG_UNSET_NUMBER_PATHS,
  CONFIG_UNSET_NUMBER_SPELLINGS,
  EXPANDED_RECORD_KEY_SEPARATOR,
  INPUT_FILE_MEDIA_TYPE,
  LEGACY_GIVEN_COMPARISON_PROTEIN_COLUMN,
  LEGACY_GIVEN_COMPARISON_RESOURCE_PREFIX,
  LEGACY_GIVEN_COMPARISON_SCHEMAS,
  LOSATP_NO_SEARCH_MODE,
  RECORD_GAP_AUTO_SCHEMA,
  STORED_REGION_FIELDS,
  SUPPORTED_CANONICAL_REQUEST_SCHEMAS,
  WRITTEN_RESOURCE_MEDIA_TYPES
} from '../contracts/schema.generated.js';
import {
  arrowHeadLengthRatioForState,
  defaultFeatureRendering,
  normalizeArrowHeadLengthRatio,
  normalizeArrowShaftWidthRatio,
  normalizeFeatureRenderingMap
} from '../utils/feature-rendering.js';
import {
  comparisonFiltersForMode,
  identityScalePathForMode,
  effectiveLinearAxisColor,
  isModeProfileDefault,
  labelStyleForMode,
  linearAxisRulerApplies,
  MODE_DEFAULT_FEATURE_TYPES,
  modeProfile,
  PACKAGED_FONT_FAMILY,
  CIRCULAR_DEFINITION_AUTO_START_PX,
  CIRCULAR_DEFINITION_AUTO_START_INTERVAL,
  resolveComparisonThresholds,
  trackDefaultsForMode
} from '../mode-profiles.js';
import { WEB_UX_PROFILE } from '../web-ux-profile.js';
import {
  legendPositionOfMode,
  requestLayoutPreferences
} from './layout-preferences.js';
import {
  requireCurrentCircularMultiRecordSizeMode,
  requireCurrentCollinearAnchorMode,
  requireCurrentCollinearColorMode,
  requireCurrentCollinearMaxConflicts,
  requireCurrentCollinearMaxDiagonalDrift,
  paralogLinksFor,
  requireCurrentCollinearMaxUnitGap,
  requireCurrentCollinearMergeOrientation,
  requireCurrentCollinearMinAnchors,
  requireCurrentCollinearInferOrthogroups,
  requireCurrentCollinearSearchScope,
  requireCurrentCollinearUnitMode,
  requireCurrentLinearLabelPlacement,
  requireCurrentLinearTrackLayout,
  requireCurrentOrthogroupMemberMaxHits,
  requireCurrentOrthogroupMembershipMode,
  requireCurrentProteinBlastpCandidateLimit,
  requireCurrentProteinBlastpMaxHits,
  requireCurrentProteinBlastpMode,
  requireCurrentWebStateFieldNames
} from './current-option-values.js';
import {
  readCollinearAnchorMode,
  readCollinearColorMode,
  readCollinearMergeOrientation,
  readCollinearSearchScope,
  readCollinearUnitMode,
  readOrthogroupMembershipMode,
  readStoredCollinearityParams,
  requireProteinBlastpMatchExtent,
  storedComparisonSetting
} from './losat-normalization.js';
import {
  canonicalComparisonResourceKind,
  isResourceBackedCanonicalComparison,
  mapResourceBackedCanonicalComparison
} from './canonical-comparisons.js';
import {
  base64ToBytes,
  bytesToBase64,
  bytesToText,
  getSessionResourceSource,
  readFileBytes,
  readFileText,
  readStoredBytes,
  textToBytes
} from './file-content-cache.js';
import {
  adoptedSessionResourceDescriptor,
  asLinearFileCardView,
  createSessionResourceFileView,
  expandInputBytes,
  fileBackedDescriptor,
  fileBackedReaderOf,
  holdSessionResourceSourceRecordIds,
  resourcePayloadKey,
  sessionResourceSourceKey,
  validateWebFileBindings,
  webBindingInputSlot,
  webFileBindingsWithoutDepth
} from './session-resource-backing.js';
import {
  LINEAR_COMPARISON_MODES, LINEAR_COMPARISON_SOURCES, linearComparisonEdgeKey, loadedSourceNameField,
  normalizeLinearComparisonPlan
} from './linear-comparisons.js';
import { createDefaultAdv, createDefaultForm, createDefaultLosatExecution } from './session-active-config-contract.js';
import { LINEAR_SEQ_READ_FIELDS } from './config-field-readers.js';
import {
  getResourcePayloadIdentity,
  getResourcePayloadOwner,
  recordSourceOwnedBy,
  recordSourceResourceIds,
  resourceIdOwnedBy,
  setResourcePayloadOwner
} from './resource-payload-owner.js';
import { sha256Hex } from './byte-utils.js';
import { cloneJsonData } from './json-clone.js';
import { isCanonicalResourceReferenceField } from './canonical-resource-references.js';
import { recordStructuralMetric } from './runtime-test-hooks.js';
import { bindRecordDisplayDrafts, recordDisplayKey, requestedRecordTransform } from './record-display-model.js';

/** @import { LoadRepair, Repaired, SettingKey } from '../utils/load-repairs.js' */
/** @import { ContractRepair, RepairPolicy } from '../utils/contract-repair.js' */
/** @import { ContractShape } from '../utils/contract-shape.js' */
/** @import { SessionResourceSource } from './session-resources.js' */
/** @import { OrderedConservationSource, RingSlot } from './conservation-series.js' */
/** @import { LinearComparisonResolution, LinearComparisonResolvedEdge, LoadedSourceName } from './linear-comparisons.js' */
/** @import { LinearTrackSlot } from './linear-track-slot-model.js' */
/** @import { DefinitionLineStyle } from './definition-line-style-state.js' */
/** @import { LabelFitTrackOptions } from './label-fit.js' */
/**
 * @import { FileLike, RawSessionResourceDescriptor, SessionResourceFileMetadata,
 *   SessionResourceTable, WebFileBindingRow, WebFileBindings } from './session-resource-backing.js'
 */
/** @import { CircularRecordDrawing, CircularRecordRange, CircularRegionForm } from './record-options.js' */
/** @import { RecordDisplayDraft, RecordDisplayDraftIdentity, RecordDisplayRow } from './record-display-model.js' */
/** @import { ResourceBackedComparison } from './canonical-comparisons.js' */
/** @import { DepthFileSlots, DepthFileSlotsOrRows, DepthSlotFile, DepthSlotRow } from './depth-track-state.js' */
/** @import { CatalogStateView } from './feature-catalog.js' */
/** @import { ModeProfileName } from '../mode-profiles.js' */
/** @import { ExportRef } from './svg-serialization.js' */
/** @import { JsonValue } from './json-clone.js' */
/** @import { UnvalidatedFields } from './session-authority.js' */
/** @import { TableRepair } from './file-imports.js' */
/** @import { InputFileRef, InputFileStore } from './history-files.js' */

// The drawing a request reads its settings and edits from: a `DrawingState`
// (state.js), Generate's drawing with the rules it admits, or a Gallery
// Session's (`buildCanonicalRequestState`). Its mode is its own (`requestDrawingMode`); project inputs and the
// generated artifacts still come from `state`.
/** @typedef {Record<string, any>} RequestDrawing */

/**
 * The diagram mode of the drawing a projection reads: that drawing's own mode,
 * never the shown drawing's (`state.mode`), so a drawing that is not shown is
 * projected in its own mode.
 * @param {RequestDrawing} drawing
 * @returns {ModeProfileName}
 */
const requestDrawingMode = (drawing) => {
  const { mode } = drawing;
  if (mode !== 'circular' && mode !== 'linear') {
    throw new Error('The projected drawing states no diagram mode.');
  }
  return mode;
};

/**
 * A file slot's value as `addFile` reads it: a `File` or a Session resource
 * view, or the descriptor of an encoded Session resource. Nothing has checked
 * which, so every field is read as a descriptor's unvalidated field.
 * @typedef {RawSessionResourceDescriptor} ResourceEntry
 */
/**
 * What the draft reads of a request record's selector, windows, and orientation
 * (a record of a Session is unvalidated until the request is promoted).
 * @typedef {object} RequestRecordView
 * @property {{ kind?: unknown, value?: unknown, index?: unknown } | null} [selector]
 * @property {readonly { start?: unknown, end?: unknown, reverseComplement?: unknown, column?: unknown }[]} windows Required at
 *   request schema 10, which Load promotes every stored request to first.
 * @property {{ reverseComplement?: unknown } | null} [presentation]
 * @property {CanonicalRecordSource} source Required at request schema 10.
 */
/**
 * A record of the request before its display options are bound.
 * @typedef {Omit<CanonicalRecord, 'display'> & { display?: CanonicalRecord['display'] }} RequestDraftRecord
 */
/**
 * A comparison ring a LOSAT Generate searched, as the request reads it: the one type of Generate's request rings
 * (`losatRequestRings`), its genome files as the serialized files hold them.
 * @typedef {LosatRequestRing<ResourceEntry>} ResolvedConservationEntry
 */
/**
 * A file slot of a Linear record, as the request reads it: a `LinearSeq`
 * (state.js, which this state-free service cannot import, R13) whose files
 * are serialized, or the row a Session's request state is rebuilt with.
 * @typedef {object} RequestLinearSeq
 * @property {string} uid
 * @property {ResourceEntry | null} [gb]
 * @property {ResourceEntry | null} [gff]
 * @property {ResourceEntry | null} [fasta]
 * @property {SourceRecordIds} [sourceRecordIds]
 * @property {DepthFileSlots} [depth]
 * @property {number | null} [losat_gencode]
 * @property {string} [definition]
 * @property {string} [record_subtitle]
 * @property {string} [file_definition]
 * @property {string} [file_subtitle]
 * @property {string} [inferred_definition]
 * @property {string} [region_record_id]
 * @property {unknown} [region_start] A draft, or the value a Session stores: the projection validates it (R7).
 * @property {unknown} [region_end]
 * @property {boolean} [region_reverse]
 * @property {readonly LinearSeqWindow[]} [windows] The windows of a record drawn in several (`LinearSeq`).
 * @property {CardRecordFacts} [cardRecord] The length and ID of the record, as far as Generate's record catalog gives
 *   them (`materializeLinearRecordFiles`): a listed window with both ends empty draws 1 to its length.
 * @property {CanonicalRecord['cardinality']} [cardinality]
 */
/**
 * The ID of every record of the file an input's files hold some records of: a Session resource's, as Load read them
 * from the stored request (`cardSourceRecordIds` in config.js, OV-4329); null (or absent) for the files the user chose.
 * @typedef {readonly string[] | null} SourceRecordIds
 */
/**
 * One Circular source card as a request reads it (`CircularSource` of the inputs
 * slice): its uid, the files of its slots, and the IDs of the records of the file they hold some of.
 * @typedef {{ uid: string, gb: ResourceEntry | null, gff: ResourceEntry | null, fasta: ResourceEntry | null,
 *   sourceRecordIds?: SourceRecordIds }} RequestCircularSource
 */
/**
 * The input files and records a request reads (the `filesData` of the draft).
 * @typedef {object} RequestFilesData
 * @property {RequestLinearSeq[]} [linearSeqs]
 * @property {RequestCircularSource[]} [circularSources] The Circular source cards, in drawing order.
 * @property {DepthFileSlots | DepthFileSlots[]} [c_depth]
 * @property {FileLike[]} [c_conservation_blasts]
 * @property {string | null} [c_conservation_blasts_source]
 * @property {FileLike[][]} [c_conservation_fastas] Each LOSAT ring's comparison genome files.
 * @property {ResourceEntry[][]} [c_conservation_sequence_sources] Each table's comparison sequence files.
 * @property {(FileLike | null)[]} [c_ribbon_tables] The ribbons' tables, at the places the draft's rows name.
 * @property {{ id?: unknown, file?: ResourceEntry | null, loadedSourceName?: LoadedSourceName }[]} [linearComparisons]
 * @property {RequestCanonicalComparison[]} [linearCanonicalComparisons]
 * @property {HiddenDepthFiles} [hiddenDepth] The Depth slot values a draft that draws no Depth holds: a Generate
 *   that keeps the track parts reads them (F1); the request never does.
 */
/**
 * The Depth files of a draft that draws no Depth, in the shape the mode's request reads them: the Circular
 * `c_depth`, or one value per Linear card (`RequestLinearSeq.depth`).
 * @typedef {{ readonly circular: DepthFileSlots | DepthFileSlots[] } | { readonly linear: readonly DepthFileSlots[] }} HiddenDepthFiles
 */
/**
 * A Circular record the draft keeps with its canonical request pieces.
 * @typedef {object} RequestCircularFileRecord
 * @property {string} [sourceKind]
 * @property {ResourceEntry | null} [gb]
 * @property {ResourceEntry | null} [gff]
 * @property {ResourceEntry | null} [fasta]
 * @property {string} [recordKey]
 * @property {'exactly_one' | 'first' | 'all'} [cardinality]
 * @property {CanonicalRecord['selector']} [selector]
 * @property {CanonicalRecord['windows']} [windows]
 * @property {CanonicalRecord['presentation']} [presentation]
 * @property {CanonicalRecord['display']} [display]
 */
/**
 * A comparison a Session committed with its resource, as the draft holds it.
 * @typedef {ResourceBackedComparison & {
 *   file?: ResourceEntry | null, edgeKey?: unknown, mode?: string, settings?: ProteinSettingsBaseline
 * }} RequestCanonicalComparison
 */
/**
 * A comparison entry that names a resource, as `buildComparisons` writes it
 * before the request is validated: it copies `encoding` and `valueKind` of a
 * committed comparison as strings, so it is not yet one of the generated
 * comparison types (`contracts/request.generated.js`).
 * @typedef {object} RequestComparisonRef
 * @property {string} kind
 * @property {string} resourceId
 * @property {string} [encoding]
 * @property {string} [valueKind]
 * @property {number} [queryRecordIndex]
 * @property {number} [subjectRecordIndex]
 */
/**
 * What the label projection of a request reads of `state`: the displayed
 * Result's catalog features (`resultRenderedFeatures`) and its labels.
 * @typedef {CatalogStateView & {
 *   editableLabels?: ExportRef<{ featureId?: unknown, sourceText?: unknown }[]>
 * }} RequestLabelState
 */
/**
 * What the generated tables of a request read of `state` (state.js), or of
 * the state a Gallery Session's request is rebuilt from.
 * @typedef {RequestLabelState & {
 *   paletteDefinitions: ExportRef<Record<string, Record<string, string>>>,
 *   canonicalPublicationFiles?: Partial<Record<'d_color' | 't_color' | 'whitelist' | 'qualifier_priority', ResourceEntry | null>>,
 *   originalLegendOrder?: ExportRef<readonly string[]>,
 *   results?: ExportRef<readonly { content?: unknown }[]>
 * }} RequestTableState
 *   `originalLegendOrder`: the shown Result's generated Legend inventory (Python's keys); `results`: the shown
 *   drawing's Results. By both the request names the Legend rows Python draws; a Gallery publication's rebuilt state
 *   has the inventory and the Results its Session stores.
 */
/**
 * What the request reads of `state` (state.js), or of the state a Gallery
 * Session's request is rebuilt from (`buildCanonicalRequestState`).
 * @typedef {RequestTableState & {
 *   mode: ExportRef<ModeProfileName>,
 *   losatExecution?: { threadsPerJob?: unknown }
 * }} RequestState
 */
/**
 * The settings of a committed generated protein comparison, as
 * `generatedProteinSettings` reads them for its baseline.
 * @typedef {{
 *   alignOrthogroupFeature?: unknown, losatpBin?: string, ncbiBlastpBin?: string | null,
 *   collinearityParams?: { kind?: string, parameters?: { mergeOrientation?: string } }
 * } & Record<string, unknown>} ProteinSettingsBaseline
 */
/**
 * @typedef {object} ResourceBuilder
 * @property {Record<string, RawSessionResourceDescriptor>} resources The descriptors as written; no reader has checked them.
 * @property {Record<string, string>} resourceOriginalNames
 * @property {(resourceId: string, kind: string | null, entry: ResourceEntry | null | undefined) => string} addFile
 * @property {(resourceId: string, kind: string, name: string, text: unknown) => string} addText
 * @property {(resourceId: string, kind: string | null, name: string, value: WeakKey) => string} addJson
 */

export { CANONICAL_REQUEST_SCHEMA };
// The canonical render request of the current schema (the writer format only;
// readers take unvalidated data, R14) is generated from the Python codec.
/**
 * @import {
 *   CanonicalCircularDiagramOptions,
 *   CanonicalCircularLayout, CanonicalComparison, CanonicalFileRef, CanonicalLinearRenderRequest, CanonicalLinearTrackSlot, CanonicalCircularTrackSlot, CanonicalRecord, CanonicalRecordSource,
 *   CanonicalRenderRequest,
 *   CanonicalSimilarityAlignmentPlan, CanonicalTableRef
 * } from '../contracts/request.generated.js'
 */
/**
 * The table fields of a request's `diagramOptions` that the generated-table
 * writers fill; Circular and Linear requests declare them alike.
 * @typedef {Pick<CanonicalCircularDiagramOptions, 'colors' | 'featureVisibilityTableFile' | 'labelWhitelistTable'
 *   | 'labelWhitelistFile' | 'qualifierPriorityTable' | 'qualifierPriorityFile' | 'labelOverrideFile'>} RequestTableOptions
 */
/**
 * What the request writer returns and the session stores beside the request:
 * the encoded resources by id and the Web-only file metadata.
 * @typedef {object} CanonicalRenderEnvelope
 * @property {CanonicalRenderRequest} renderRequest
 * @property {Record<string, any>} resources
 * @property {Record<string, any>} webFiles
 */
const SUPPORTED_CANONICAL_REQUEST_SCHEMA_SET = new Set(SUPPORTED_CANONICAL_REQUEST_SCHEMAS);

/**
 * Every displayed record key, and no other, among `keys`.
 * @param {readonly string[]} keys
 * @param {Iterable<unknown>} recordKeys The displayed record keys.
 * @param {string} path
 */
const requireDisplayedRecordKeys = (keys, recordKeys, path) => {
  const expected = new Set(recordKeys);
  /** @type {Set<unknown>} */
  const actual = new Set(keys);
  if (expected.size !== actual.size || [...expected].some((key) => !actual.has(key))) {
    throw new Error(`${path} does not cover the displayed record keys.`);
  }
};

/**
 * A plan of the displayed records: the plan's own rules
 * (`readCanonicalSimilarityAlignmentPlan`), and a decision for each record.
 * @param {unknown} value
 * @param {Iterable<unknown>} recordKeys The displayed record keys (a legacy promotion passes them unchecked).
 * @param {string} path
 * @returns {CanonicalSimilarityAlignmentPlan | null}
 */
const canonicalSimilarityAlignment = (value, recordKeys, path) => {
  if (value === null) return null;
  const plan = readCanonicalSimilarityAlignmentPlan(value, path);
  requireDisplayedRecordKeys(plan.records.map((decision) => decision.recordKey), recordKeys, `${path}.records`);
  return plan;
};

/**
 * The translations of the displayed records: the list's own rules
 * (`readCanonicalRecordTranslations`), and one for each record when there are
 * any or `requireCoverage`.
 * @param {unknown} value
 * @param {Iterable<string>} recordKeys
 * @param {string} path
 * @param {{ requireCoverage?: boolean }} [options]
 */
const canonicalRecordTranslations = (value, recordKeys, path, { requireCoverage = false } = {}) => {
  const translations = readCanonicalRecordTranslations(value, path);
  if (requireCoverage || translations.length > 0) {
    requireDisplayedRecordKeys(translations.map((item) => item.recordKey), recordKeys, path);
  }
  return translations;
};

// The Linear Accession and Length visibility a committed request resolved,
// by the `adv` key that selects it; null when the request is not Linear.
/**
 * @param {Record<string, any> | null} renderRequest
 * @returns {Record<string, boolean | null>}
 */
export const linearDefinitionVisibilityOf = (renderRequest) => {
  const overrides = renderRequest?.mode === 'linear'
    ? renderRequest.diagramOptions?.configOverrides || {}
    : {};
  /** @param {string} path @returns {boolean | null} */
  const read = (path) => (typeof overrides[path] === 'boolean' ? overrides[path] : null);
  return {
    linear_accession_visibility: read(CONFIG_OVERRIDE_PATHS.linearDefinitionShowAccession),
    linear_length_visibility: read(CONFIG_OVERRIDE_PATHS.linearDefinitionShowLength)
  };
};

// E1: the similarity alignment plan and record translations of a committed
// Linear request, admitted with the rules the request projection applies;
// Session Load takes them from the Linear Result set wherever it sits.
/** @param {Record<string, any>} renderRequest */
export const canonicalLinearRecordLayout = (renderRequest) => {
  const layout = renderRequest?.layout || {};
  if (renderRequest?.mode !== 'linear' || Object.keys(layout).length === 0) {
    return { similarityAlignment: null, recordTranslations: [] };
  }
  const recordKeys = (Array.isArray(renderRequest.records) ? renderRequest.records : [])
    .map((/** @type {Record<string, any>} */ record, /** @type {number} */ index) => requireCanonicalText(
      record?.recordKey, `renderRequest.records[${index}].recordKey`
    ));
  const similarityAlignment = canonicalSimilarityAlignment(
    layout.similarityAlignment ?? null, recordKeys, 'renderRequest.layout.similarityAlignment'
  );
  return {
    similarityAlignment,
    recordTranslations: canonicalRecordTranslations(
      layout.recordTranslations ?? [], recordKeys, 'renderRequest.layout.recordTranslations',
      { requireCoverage: similarityAlignment !== null }
    )
  };
};

/** @param {UnvalidatedFields<'isCircular' | 'startCoordinate'>} raw A record's `display`, checked here. */
const canonicalRecordDisplay = (raw) => {
  if (!raw || Object.keys(raw).sort().join(',') !== 'isCircular,startCoordinate'
    || (raw.isCircular !== null && typeof raw.isCircular !== 'boolean')
    // A safe integer is a number.
    || (raw.startCoordinate !== null && (!Number.isSafeInteger(raw.startCoordinate) || /** @type {number} */ (raw.startCoordinate) < 1))
    || (raw.isCircular === false && raw.startCoordinate !== null)) {
    throw new Error('Record display requires nullable isCircular and a positive integer or null startCoordinate.');
  }
  return { ...raw };
};

// Fresh canonical requests use only these typed GbdrawConfig leaf paths.
// The snake_case aliases derived below exist solely in the persisted-session
// reader; they are never emitted by buildConfigOverrides().

const CONFIG_OVERRIDE_PATHS = Object.freeze({
  arrowHeadLengthRatio: 'objects.features.arrow_geometry.head_length_ratio',
  arrowShaftWidthRatio: 'objects.features.arrow_geometry.shaft_width_ratio',
  blockStrokeColor: 'objects.features.block_stroke_color',
  circularAxisStrokeColor: 'objects.axis.circular.stroke_color',
  linearAxisStrokeColor: 'objects.axis.linear.stroke_color',
  lineStrokeColor: 'objects.features.line_stroke_color',
  circularDefinitionFontSize: 'objects.definition.circular.font_size', circularDefinitionInterval: 'objects.definition.circular.interval',
  plotTitleFontSize: 'objects.definition.circular.plot_title_font_size',
  showDefinition: 'objects.definition.circular.show',
  showGc: 'canvas.show_gc',
  showSkew: 'canvas.show_skew',
  showDepth: 'canvas.show_depth',
  strandedness: 'canvas.strandedness',
  resolveOverlaps: 'canvas.resolve_overlaps',
  featureOverlapToleranceBp: 'canvas.feature_overlap_tolerance_bp',
  trackType: 'canvas.circular.track_type',
  alignCenter: 'canvas.linear.align_center',
  keepDefinitionLeftAligned: 'canvas.linear.keep_definition_left_aligned',
  linearTrackLayout: 'canvas.linear.track_layout',
  linearTrackAxisGap: 'canvas.linear.track_axis_gap',
  linearRulerOnAxis: 'canvas.linear.ruler_on_axis',
  comparisonHeight: 'canvas.linear.comparison_height',
  gcHeight: 'canvas.linear.default_gc_height',
  depthHeight: 'canvas.linear.depth_height',
  normalizeLength: 'canvas.linear.normalize_length',
  // Not a CONFIG_UNSET_NUMBER_PATHS path: "auto" is a value here.
  linearWrapLength: LINEAR_WRAP_LENGTH_PATH,
  // A length with a unit ("180mm"), or Auto (null, no leaf); shared by both modes.
  figureWidth: FIGURE_WIDTH_PATH,
  figureHeight: FIGURE_HEIGHT_PATH,
  labelRendering: 'labels.rendering',
  circularLabelSpacing: 'labels.spacing.circular',
  circularLabelPlacement: 'labels.circular.placement',
  linearLabelSpacing: 'labels.spacing.linear',
  labelPlacement: 'labels.linear.placement',
  labelRotation: 'labels.linear.rotation',
  labelBlacklist: 'labels.filtering.blacklist_keywords',
  linearDefinitionShowReplicon: 'objects.definition.linear.show_replicon',
  linearDefinitionShowAccession: 'objects.definition.linear.show_accession',
  linearDefinitionShowLength: 'objects.definition.linear.show_length',
  gcContentMode: 'objects.gc_content.mode',
  gcContentMinPercent: 'objects.gc_content.min_percent',
  gcContentMaxPercent: 'objects.gc_content.max_percent',
  gcContentShowAxis: 'objects.gc_content.show_axis',
  gcContentShowTicks: 'objects.gc_content.show_ticks',
  gcContentAxisLabels: 'objects.gc_content.axis_labels',
  gcContentLargeTickInterval: 'objects.gc_content.large_tick_interval',
  gcContentSmallTickInterval: 'objects.gc_content.small_tick_interval',
  gcContentTickFontSize: 'objects.gc_content.tick_font_size',
  gcContentStyle: 'objects.gc_content.style',
  gcContentNegativeColor: 'objects.gc_content.negative_color',
  gcContentBaseline: 'objects.gc_content.baseline',
  gcSkewStyle: 'objects.gc_skew.style',
  gcSkewBaseline: 'objects.gc_skew.baseline',
  depthColor: 'objects.depth.fill_color',
  depthMin: 'objects.depth.min_depth',
  depthMax: 'objects.depth.max_depth',
  depthNormalize: 'objects.depth.normalize',
  depthShowAxis: 'objects.depth.show_axis',
  depthShowTicks: 'objects.depth.show_ticks',
  depthAxisLabels: 'objects.depth.axis_labels',
  depthLargeTickInterval: 'objects.depth.large_tick_interval',
  depthSmallTickInterval: 'objects.depth.small_tick_interval',
  depthTickFontSize: 'objects.depth.tick_font_size',
  depthShareAxis: 'objects.depth.share_axis',
  showScale: 'objects.scale.show',
  scaleStyle: 'objects.scale.style',
  scaleStrokeColor: 'objects.scale.stroke_color',
  scaleLabelColor: 'objects.scale.label_color',
  scaleStrokeWidth: 'objects.scale.stroke_width',
  scaleInterval: 'objects.scale.interval',
  tickLabelFontSize: 'objects.ticks.tick_labels.font_size',
  outerLabelXRadiusOffset: 'labels.unified_adjustment.outer_labels.x_radius_offset',
  outerLabelYRadiusOffset: 'labels.unified_adjustment.outer_labels.y_radius_offset',
  innerLabelXRadiusOffset: 'labels.unified_adjustment.inner_labels.x_radius_offset',
  innerLabelYRadiusOffset: 'labels.unified_adjustment.inner_labels.y_radius_offset',
  pairwiseMatchStyle: 'objects.blast_match.style',
  fontFamily: 'objects.text.font_family'
});

const SHARED_LENGTH_CONFIG_OVERRIDE_PATHS = Object.freeze({
  blockStrokeWidth: 'objects.features.block_stroke_width',
  circularAxisStrokeWidth: 'objects.axis.circular.stroke_width',
  linearAxisStrokeWidth: 'objects.axis.linear.stroke_width',
  lineStrokeWidth: 'objects.features.line_stroke_width',
  linearDefinitionFontSize: 'objects.definition.linear.font_size',
  defaultCdsHeight: 'canvas.linear.default_cds_height',
  legendBoxSize: 'objects.legends.color_rect_size',
  legendFontSize: 'objects.legends.font_size',
  scaleFontSize: 'objects.scale.font_size',
  rulerLabelFontSize: 'objects.scale.ruler_label_font_size'
});

const MODE_LABEL_SCOPE_PATHS = Object.freeze({
  circular: 'labels.circular.scope',
  linear: 'labels.linear.scope'
});
// The `adv` fields a drawing's mode writes as they are to one config leaf of
// that mode: the feature label style and the fixed identity colour scale.
const MODE_ADV_CONFIG_PATHS = Object.freeze({
  circular: Object.freeze({
    label_line: 'labels.circular.line', label_protection: 'labels.circular.protection',
    italic_gene_labels: 'labels.circular.italic_gene_labels',
    identity_scale: identityScalePathForMode('circular')
  }),
  linear: Object.freeze({
    label_line: 'labels.linear.line', label_protection: 'labels.linear.protection',
    italic_gene_labels: 'labels.linear.italic_gene_labels',
    identity_scale: identityScalePathForMode('linear')
  })
});

/** @type {Readonly<Record<string, string>>} */
const CIRCULAR_LABEL_SCOPES = Object.freeze({ none: 'none', out: 'outer', both: 'both' });
// The Labels choice a committed Circular label scope shows; any other scope shows None.
/** @type {Readonly<Record<string, string>>} */
const CIRCULAR_LABEL_MODES = Object.freeze({ outer: 'out', both: 'both' });
/** The Labels choice a Circular label scope shows. @param {unknown} scope */
const circularLabelsMode = (scope) => (
  Object.hasOwn(CIRCULAR_LABEL_MODES, String(scope)) ? CIRCULAR_LABEL_MODES[String(scope)] : 'none'
);

/**
 * @param {{ labels_mode?: unknown, show_labels_linear?: string }} form
 * @param {boolean} circular
 */
const labelScopeOverride = (form, circular) => (circular
  ? (Object.hasOwn(CIRCULAR_LABEL_SCOPES, String(form.labels_mode))
      ? CIRCULAR_LABEL_SCOPES[String(form.labels_mode)]
      : 'none')
  : form.show_labels_linear);

/** @param {RequestDrawing} drawing */
const labelBlacklistOverride = (drawing) => (drawing.filterMode.value === 'Blacklist'
  ? splitTypedList(drawing.manualBlacklist.value)
  : []);

const LINEAR_DEFINITION_STYLE_PATHS = Object.freeze(
  Object.fromEntries(
    DEFINITION_LINE_STYLE_KINDS.map((kind) => [
      kind,
      `objects.definition.linear.line_styles.${kind}`
    ])
  )
);
/** @type {readonly (keyof DefinitionLineStyle)[]} */
const LINEAR_DEFINITION_STYLE_FIELDS = Object.freeze(['font_size', 'font_weight', 'fill']);
const LINEAR_DEFINITION_WEIGHT_PATHS = new Set(
  Object.values(LINEAR_DEFINITION_STYLE_PATHS).map((prefix) => `${prefix}.font_weight`)
);

const CIRCULAR_ONLY_GUI_CONFIG_OVERRIDE_PATHS = new Set([
  CONFIG_OVERRIDE_PATHS.circularAxisStrokeColor,
  CONFIG_OVERRIDE_PATHS.circularDefinitionFontSize,
  CONFIG_OVERRIDE_PATHS.circularDefinitionInterval,
  CONFIG_OVERRIDE_PATHS.plotTitleFontSize,
  CONFIG_OVERRIDE_PATHS.showDefinition,
  CONFIG_OVERRIDE_PATHS.circularLabelSpacing,
  CONFIG_OVERRIDE_PATHS.circularLabelPlacement,
  CONFIG_OVERRIDE_PATHS.trackType,
  CONFIG_OVERRIDE_PATHS.tickLabelFontSize,
  CONFIG_OVERRIDE_PATHS.outerLabelXRadiusOffset,
  CONFIG_OVERRIDE_PATHS.outerLabelYRadiusOffset,
  CONFIG_OVERRIDE_PATHS.innerLabelXRadiusOffset,
  CONFIG_OVERRIDE_PATHS.innerLabelYRadiusOffset
]);
const LINEAR_ONLY_GUI_CONFIG_OVERRIDE_PATHS = new Set([
  CONFIG_OVERRIDE_PATHS.linearAxisStrokeColor,
  CONFIG_OVERRIDE_PATHS.linearDefinitionShowReplicon,
  CONFIG_OVERRIDE_PATHS.linearDefinitionShowAccession,
  CONFIG_OVERRIDE_PATHS.linearDefinitionShowLength,
  CONFIG_OVERRIDE_PATHS.linearLabelSpacing,
  CONFIG_OVERRIDE_PATHS.labelPlacement,
  CONFIG_OVERRIDE_PATHS.labelRotation,
  CONFIG_OVERRIDE_PATHS.alignCenter,
  CONFIG_OVERRIDE_PATHS.keepDefinitionLeftAligned,
  CONFIG_OVERRIDE_PATHS.linearTrackLayout,
  CONFIG_OVERRIDE_PATHS.linearTrackAxisGap,
  CONFIG_OVERRIDE_PATHS.linearRulerOnAxis,
  CONFIG_OVERRIDE_PATHS.comparisonHeight,
  CONFIG_OVERRIDE_PATHS.pairwiseMatchStyle,
  CONFIG_OVERRIDE_PATHS.gcHeight,
  CONFIG_OVERRIDE_PATHS.depthHeight,
  CONFIG_OVERRIDE_PATHS.scaleStyle,
  CONFIG_OVERRIDE_PATHS.scaleStrokeColor,
  CONFIG_OVERRIDE_PATHS.scaleLabelColor,
  CONFIG_OVERRIDE_PATHS.scaleStrokeWidth,
  CONFIG_OVERRIDE_PATHS.normalizeLength,
  CONFIG_OVERRIDE_PATHS.linearWrapLength
]);

/** @param {ModeProfileName} mode */
export const managedConfigOverridePathsForMode = (mode) => {
  if (!['circular', 'linear'].includes(mode)) {
    throw new Error(`Unsupported config override mode: ${String(mode)}.`);
  }
  /** @type {Set<string>} */
  const excluded = mode === 'circular'
    ? LINEAR_ONLY_GUI_CONFIG_OVERRIDE_PATHS
    : CIRCULAR_ONLY_GUI_CONFIG_OVERRIDE_PATHS;
  /** @type {Set<string>} */
  const paths = new Set(
    Object.values(CONFIG_OVERRIDE_PATHS).filter((path) => !excluded.has(path))
  );
  paths.add(MODE_LABEL_SCOPE_PATHS[mode]);
  Object.values(MODE_ADV_CONFIG_PATHS[mode]).forEach((path) => paths.add(path));
  // The Ring colors scheme of a CLI or Python Session: Load reads it into the drawing's rings
  // (`projectCircularConservationConfig`) and the Web never sends it (each ring it sends has its colour).
  if (mode === 'circular') paths.add(CONSERVATION_COLOR_SCHEME_PATH);
  // The Legend row edits and the canvas padding: the paint and canvas slices hold them (`requestLegendEditLeaves`).
  Object.values(LEGEND_EDIT_CONFIG_PATHS).forEach((path) => paths.add(path));
  for (const path of [
    SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.blockStrokeWidth,
    SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.lineStrokeWidth,
    SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.legendBoxSize,
    SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.legendFontSize,
    ...(mode === 'circular'
      ? [SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.circularAxisStrokeWidth, 'labels.font_size']
      : [
          SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.linearAxisStrokeWidth,
          SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.linearDefinitionFontSize,
          SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.defaultCdsHeight,
          SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.scaleFontSize,
          SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.rulerLabelFontSize,
          'labels.font_size.linear'
        ])
  ]) {
    paths.add(`${path}.short`);
    paths.add(`${path}.long`);
  }
  if (mode === 'linear') {
    Object.values(LINEAR_DEFINITION_STYLE_PATHS).forEach((prefix) => {
      LINEAR_DEFINITION_STYLE_FIELDS.forEach((field) => paths.add(`${prefix}.${field}`));
    });
  }
  return Object.freeze([...paths].sort());
};

// The draft (`drawing.adv`) field of a flat config key whose name differs
// from it; every other projected flat key is its own draft field.
/** @type {Readonly<Record<string, string>>} */
const DRAFT_FIELD_OF_FLAT_CONFIG_KEY = Object.freeze({
  outer_label_x_radius_offset: 'outer_label_x_offset',
  outer_label_y_radius_offset: 'outer_label_y_offset',
  inner_label_x_radius_offset: 'inner_label_x_offset',
  inner_label_y_radius_offset: 'inner_label_y_offset'
});
// The flat config key of the definition font that `drawing.adv.def_font_size`
// holds in each mode (the request projection and a label fit row read it).
/** @type {Readonly<Record<ModeProfileName, string>>} */
const DEFINITION_FONT_FLAT_CONFIG_KEY = Object.freeze({
  circular: 'circular_definition_font_size',
  linear: 'linear_definition_font_size'
});

// The draft field that each request track option a label fit row may set
// (by its request name) is projected from, in each mode: the reverse of the
// request's track options. "Narrow the inside tracks" sets the Circular
// Center Reserved Radius (`tracks.centerReservedRadius`, PD-OI-097).
/** @type {Readonly<Record<keyof LabelFitTrackOptions, Readonly<Partial<Record<ModeProfileName, string>>>>>} */
const DRAFT_FIELD_OF_TRACK_OPTION = Object.freeze({
  centerReservedRadius: Object.freeze({ circular: 'center_reserved_radius' })
});

// The form field of a flat config key that a form control holds in each mode, and how the field reads the key's
// value (`undefined` when the request states none); every other projected flat key goes to the drawing's `adv`. The
// one mapping of these keys: the request mapping's reverse (`draftSettingsForConfigValues`) and the Session load
// projection (`formFieldsOfFlatConfig` in `projectCanonicalSessionRequest`) read them through it.
/** @typedef {(value: unknown) => number | string | boolean} ReadFlatConfigValue */
/** @typedef {readonly [string, ReadFlatConfigValue]} FormFieldOfFlatConfigKey */
/** @param {string} field @param {ReadFlatConfigValue} read @returns {FormFieldOfFlatConfigKey} */
const formFieldOf = (field, read) => Object.freeze(/** @type {const} */ ([field, read]));
/** @type {Readonly<Record<ModeProfileName, Readonly<Record<string, FormFieldOfFlatConfigKey>>>>} */
const FORM_FIELD_OF_FLAT_CONFIG_KEY = Object.freeze({
  circular: Object.freeze({
    label_scope: formFieldOf('labels_mode', circularLabelsMode),
    show_gc: formFieldOf('suppress_gc', (value) => value === false),
    show_skew: formFieldOf('suppress_skew', (value) => value === false)
  }),
  linear: Object.freeze({
    label_scope: formFieldOf('show_labels_linear', (value) => (value ? String(value) : 'none')),
    show_gc: formFieldOf('show_gc', Boolean),
    show_skew: formFieldOf('show_skew', Boolean),
    scale_style: formFieldOf('scale_style', (value) => (value ? String(value) : 'bar')),
    linear_ruler_on_axis: formFieldOf('linear_ruler_on_axis', Boolean),
    linear_track_layout: formFieldOf('linear_track_layout', requireCurrentLinearTrackLayout)
  })
});

/**
 * The form fields of every mode that a request's flat config values project to: a field of `mode` reads its key's
 * value, a field of the other mode reads as unstated (`FORM_FIELD_OF_FLAT_CONFIG_KEY`).
 * @param {Readonly<Record<string, unknown>>} values The request's flat config values.
 * @param {ModeProfileName} mode The request's mode.
 * @returns {Record<string, number | string | boolean>}
 */
const formFieldsOfFlatConfig = (values, mode) => Object.fromEntries(
  /** @type {[ModeProfileName, Readonly<Record<string, FormFieldOfFlatConfigKey>>][]} */ (Object.entries(FORM_FIELD_OF_FLAT_CONFIG_KEY))
    .flatMap(([fieldMode, keys]) => Object.entries(keys).map(([key, [field, read]]) => [field, read(fieldMode === mode ? values[key] : undefined)]))
);

/**
 * The draft fields that the request mapping projects to `values` (config
 * paths and their values), as a preset or a label fit row writes them: the
 * reverse of the request's config overrides, and of its track options for
 * `trackOptions` (by request name). A value a form control holds (the label
 * scope, GC content and skew, Linear's scale settings) goes to the form; the
 * rest to the drawing's `adv`. A path or track option the mode does not
 * manage, or one whose draft field the drawing does not hold, is an
 * `UNKNOWN_CONFIG_PATH` error.
 * @param {Readonly<Record<string, number | string | boolean>>} values
 * @param {ModeProfileName} mode
 * @param {Readonly<Record<string, unknown>>} adv The drawing's draft, whose fields the result names.
 * @param {Readonly<LabelFitTrackOptions>} [trackOptions] The request track options; none by default.
 * @returns {{ form: Record<string, number | string | boolean>, adv: Record<string, number | string | boolean> }}
 */
export const draftSettingsForConfigValues = (values, mode, adv, trackOptions = {}) => {
  const managed = new Set(managedConfigOverridePathsForMode(mode));
  if (Object.keys(values).some((path) => !managed.has(path))) throw unknownConfigPath();
  // A copy of the draft fields, not the drawing's own objects.
  /** @type {Record<string, number | string | boolean>} */
  const formFields = {};
  /** @type {Record<string, number | string | boolean>} */
  const advFields = {};
  for (const [option, value] of Object.entries(trackOptions)) {
    const field = Object.hasOwn(DRAFT_FIELD_OF_TRACK_OPTION, option)
      ? DRAFT_FIELD_OF_TRACK_OPTION[/** @type {keyof LabelFitTrackOptions} */ (option)][mode] : undefined;
    if (field === undefined || !Object.hasOwn(adv, field) || typeof value !== 'number' || !Number.isFinite(value)) throw unknownConfigPath();
    advFields[field] = value;
  }
  for (const [key, value] of Object.entries(projectCanonicalConfigOverrides(values, mode))) {
    const formField = Object.hasOwn(FORM_FIELD_OF_FLAT_CONFIG_KEY[mode], key) ? FORM_FIELD_OF_FLAT_CONFIG_KEY[mode][key] : null;
    const field = formField ? formField[0] : key === DEFINITION_FONT_FLAT_CONFIG_KEY[mode] ? 'def_font_size' : DRAFT_FIELD_OF_FLAT_CONFIG_KEY[key] || key;
    if ((!formField && !Object.hasOwn(adv, field)) || !['number', 'string', 'boolean'].includes(typeof value)) throw unknownConfigPath();
    if (formField) formFields[field] = formField[1](value);
    else advFields[field] = value;
  }
  if (Object.keys(formFields).length + Object.keys(advFields).length === 0) throw unknownConfigPath();
  return { form: formFields, adv: advFields };
};

const unknownConfigPath = () => diagnosticError('INPUT_INVALID', { field: 'configOverrides', reason: 'UNKNOWN_CONFIG_PATH' });

/**
 * The draft fields of `draftSettingsForConfigValues`, as a label fit row writes them: its form fields are text (the
 * label mode); any other form value is an `UNKNOWN_CONFIG_PATH` error.
 * @param {Readonly<Record<string, number | string | boolean>>} values
 * @param {ModeProfileName} mode
 * @param {Readonly<Record<string, unknown>>} adv
 * @param {Readonly<LabelFitTrackOptions>} [trackOptions]
 * @returns {{ form: Record<string, string>, adv: Record<string, number | string | boolean> }}
 */
export const draftFieldsForConfigValues = (values, mode, adv, trackOptions = {}) => {
  const { form, adv: advFields } = draftSettingsForConfigValues(values, mode, adv, trackOptions);
  if (Object.values(form).some((value) => typeof value !== 'string')) throw unknownConfigPath();
  return { form: /** @type {Record<string, string>} */ (form), adv: advFields };
};

/**
 * A config leaf that a Session kept as a GUI-unmanaged preserved override
 * before the GUI had its setting, and the draft field that holds it now. A
 * reader moves it into that field, so a preserved override is never a path
 * the GUI manages. `read` reads the stored value as the field holds it, with Python's readings of the stored
 * values Load asked for. `modes` names the drafts that hold the field (a flat Session 27-44 draft holds both).
 * @typedef {object} PromotedPreservedOverride
 * @property {string} path
 * @property {PromotedContainer} container
 * @property {string} field
 * @property {readonly ModeProfileName[]} modes
 * @property {(value: unknown, readings: StoredLeafReadings) => { value: unknown, lost: boolean }} read
 * @property {(holder: Record<string, unknown>, request: PromotedRequestReading) => void} [settle] What else the
 *   field's container reads once the stored value moved into the field.
 */
/** @typedef {'adv' | 'form' | 'circularConservation'} PromotedContainer */
/**
 * What the draft's stored request says that a promoted setting reads.
 * @typedef {object} PromotedRequestReading
 * @property {readonly SchemeRing[] | null} schemeRings The comparison rings of the draft's stored Circular request,
 *   in ring order, when it names no colour for a comparison ring, so each drew the scheme's colour of its drawn
 *   position; null when the draft has no Circular request (what its rings drew is not known), when the request names
 *   a ring colour, or when its slot stack cannot be read.
 */
/**
 * A comparison ring of a stored request, by the identity its draft entry holds.
 * @typedef {object} SchemeRing
 * @property {string | null} sourceKey The key of the ring's file among the request's ring files (`ringKeysOfFiles`);
 *   null when the request's resources do not hold the file.
 * @property {string | null} fileName The file's name, null likewise.
 * @property {number} index The ring's place in the request.
 * @property {number} position The ring's drawn position (`ringDrawnPositions` over the request's stack).
 */
// OV-3054: the colour a 0.14.4 or 0.14.5 Web filled every ring of a CLI Session with when it opened one, which its Save
// wrote as each ring's own colour though the request it kept drew the scheme's.
const OV3054_RING_FILL = '#4e79a7';
/**
 * PD-OI-110 (D-38): the rings of a draft whose stored Circular request names no ring colour drew the scheme's colours,
 * so a ring colour that is the OV-3054 fill is no colour of its own; such a ring takes the scheme colour of its ring's
 * drawn position (`ringDrawnPositions` over the request's stack, as the CLI replay of the request reads it). A draft
 * entry finds its ring by the key of the ring's file, else, as an entry a CLI Session's projection wrote holds no key,
 * by the file's name, never by its place in the series, which the user may have changed since the request drew. Among
 * rings of one file name, an entry takes the one at its `sourceIndex`, usually the request ring it was read from in
 * those Sessions (after a Remove without a Generate, the kept entry's place; the pairing is then never worse than by
 * series order). Without a Circular request, and for an entry with no ring, the colour stays. A paired entry that keeps
 * its own colour takes its ring's drawn position as its scheme index too (`distinctSchemeIndexes`), so no two rings
 * share an index.
 * @param {Record<string, unknown>} holder The draft's `circularConservation`.
 * @param {PromotedRequestReading} request
 */
const releaseOv3054RingFill = (holder, { schemeRings }) => {
  if (schemeRings === null || !Array.isArray(holder.series)) return;
  const series = /** @type {unknown[]} */ (holder.series);
  /** @type {Map<number, SchemeRing>} */
  const ringOf = new Map();
  const free = new Set(schemeRings);
  /** @param {(entry: Record<string, unknown>, ring: SchemeRing) => boolean} match */
  const pair = (match) => series.forEach((entry, index) => {
    if (ringOf.has(index) || !isPlainRecord(entry)) return;
    const matching = [...free].filter((candidate) => match(entry, candidate));
    const ring = matching.find((candidate) => candidate.index === Number(entry.sourceIndex)) ?? matching[0];
    if (ring === undefined) return;
    ringOf.set(index, ring);
    free.delete(ring);
  });
  pair((entry, ring) => ring.sourceKey !== null && String(entry.sourceKey ?? '') === ring.sourceKey);
  pair((entry, ring) => Boolean(ring.fileName) && String(entry.fileName ?? '') === ring.fileName);
  // Every paired entry takes its request ring's drawn position, also one that keeps its own colour, and an entry no
  // request ring names keeps its index unless a paired entry holds it, so no two rings share an index.
  const indexes = distinctSchemeIndexes(series, new Map([...ringOf].map(([index, ring]) => [index, ring.position])));
  holder.series = series.map((entry, index) => {
    if (!isPlainRecord(entry)) return entry;
    const released = ringOf.has(index) && String(entry.color).toLowerCase() === OV3054_RING_FILL;
    const kept = !ringOf.has(index) && readSchemeIndex(entry.schemeIndex, index) === indexes[index];
    return kept ? entry : { ...entry, ...(released ? { color: null } : {}), schemeIndex: indexes[index] };
  });
};
/** @type {readonly PromotedPreservedOverride[]} */
const PROMOTED_PRESERVED_OVERRIDES = Object.freeze([
  // PD-OI-009: the font, before the GUI had a Font setting.
  { path: CONFIG_OVERRIDE_PATHS.fontFamily, container: 'adv', field: 'font_family', modes: ['circular', 'linear'],
    read: (value) => ({ value, lost: false }) },
  // PD-OI-113: the Linear wrap length a 0.14.5 Web Save kept, before the GUI had Wrap Rows.
  { path: CONFIG_OVERRIDE_PATHS.linearWrapLength, container: 'form', field: 'linear_wrap_length', modes: ['circular', 'linear'],
    read: wrapFormValue },
  // PD-OI-110: the Ring colors scheme of a CLI Session that a 0.14.4 or 0.14.5 Web Save kept, before the GUI had
  // Ring colors. Its rings stored a colour each: one its request names stays theirs; the OV-3054 fill does not (D-38).
  { path: CONSERVATION_COLOR_SCHEME_PATH, container: 'circularConservation', field: 'colorScheme',
    modes: ['circular'], read: (value) => ({ value, lost: readRingColorScheme(value) !== value }),
    settle: releaseOv3054RingFill }
]);

/** @param {unknown} value @returns {value is Record<string, unknown>} */
const isPlainRecord = (value) => Boolean(value) && typeof value === 'object' && !Array.isArray(value);

/**
 * What a stored request (unvalidated) says of its comparison rings' colours (`PromotedRequestReading`): a Circular
 * request that names no ring colour (`diagramOptions.conservationColors`) gives its rings (`conservationBlastFiles`)
 * with the files its resources hold for them and their drawn positions over its slot stack, as its projection reads
 * it (`requestCircularTrackSlots`).
 * @param {unknown} request
 * @param {unknown} resources The Session's resources (unvalidated).
 * @returns {PromotedRequestReading}
 */
const readPromotedRequest = (request, resources) => {
  if (!isPlainRecord(request) || request.mode !== 'circular') return { schemeRings: null };
  const options = isPlainRecord(request.diagramOptions) ? request.diagramOptions : {};
  const colors = options.conservationColors;
  if (Array.isArray(colors) && colors.some((color) => typeof color === 'string' && color.trim() !== '')) {
    return { schemeRings: null };
  }
  /** @type {readonly RingSlot[] | null} */
  let slots;
  try {
    // The preset places a slot; which ring a slot draws does not depend on it.
    slots = requestCircularTrackSlots(options.tracks, String(options.dinucleotide || 'GC'), 'tuckin');
  } catch {
    // A stack the current projection cannot read: what the rings drew is not known.
    return { schemeRings: null };
  }
  const files = (Array.isArray(options.conservationBlastFiles) ? options.conservationBlastFiles : []).map((ref) => {
    const id = isPlainRecord(ref) ? String(ref.resourceId ?? '') : '';
    const resource = id && isPlainRecord(resources) && Object.hasOwn(resources, id) ? resources[id] : null;
    return isPlainRecord(resource)
      ? { name: String(resource.name ?? ''), size: Number(resource.size), lastModified: Number(resource.lastModified) }
      : null;
  });
  const keys = ringKeysOfFiles(files);
  const positions = ringDrawnPositions(files.length, slots);
  return { schemeRings: files.map((file, index) => ({ sourceKey: keys[index], fileName: file?.name ?? null, index, position: positions[index] })) };
};

/**
 * What adopting the promoted preserved overrides of one stored draft did.
 * @template T
 * @typedef {object} PromotedPreservedAdoption
 * @property {T} config The draft, with each promoted leaf moved into its field.
 * @property {ReadonlyArray<PromotedContainer>} containers The containers a leaf was moved into.
 * @property {ReadonlyArray<{ at: string, stored: unknown, setting?: SettingKey }>} dropped The leaves its field
 *   cannot hold, by their place in the draft, with the setting of a field the Settings panel shows; they are dropped.
 */
/**
 * A stored draft (`config` of a Session 27-44, of a Session 46-50 slice, or
 * of a Session 51 drawing) with each promoted preserved override of its mode moved into
 * its field. A value the draft already holds wins; the preserved leaf is
 * dropped either way.
 * @template T
 * @param {T} config
 * @param {StoredLeafReadings} readings Python's readings of the stored leaves the form cannot hold as stored.
 * @param {ModeProfileName | null} mode The draft's mode; null for a flat Session 27-44 draft, which holds both.
 * @param {unknown} request The stored request of the draft's mode (unvalidated), or null when it has none.
 * @param {unknown} resources The Session's resources (unvalidated), which hold the request's files.
 * @returns {PromotedPreservedAdoption<T>}
 */
export const adoptPromotedPreservedOverrides = (config, readings, mode, request, resources) => {
  const preserved = isPlainRecord(config) ? config.unmanagedConfigOverrides : undefined;
  const rows = isPlainRecord(preserved) ? PROMOTED_PRESERVED_OVERRIDES.filter(({ path, modes }) => (
    Object.hasOwn(preserved, path) && (mode === null || modes.includes(mode)))) : [];
  if (!isPlainRecord(config) || !isPlainRecord(preserved) || rows.length === 0) return { config, containers: [], dropped: [] };
  /** @type {Record<string, unknown>} */
  const adopted = { ...config, unmanagedConfigOverrides: { ...preserved } };
  const kept = /** @type {Record<string, unknown>} */ (adopted.unmanagedConfigOverrides);
  /** @type {PromotedContainer[]} */
  const containers = [];
  /** @type {Array<{ at: string, stored: unknown, setting?: SettingKey }>} */
  const dropped = [];
  const requestReading = readPromotedRequest(request, resources);
  for (const { path, container, field, read, settle } of rows) {
    const stored = kept[path];
    delete kept[path];
    if (!containers.includes(container)) {
      containers.push(container);
      adopted[container] = isPlainRecord(config[container]) ? { ...config[container] } : {};
    }
    const holder = /** @type {Record<string, unknown>} */ (adopted[container]);
    const reading = read(stored, readings);
    if (reading.lost) {
      dropped.push({ at: `unmanagedConfigOverrides.${path}`, stored,
        ...(container === 'circularConservation' ? {} : { setting: /** @type {const} */ (`config.${container}.${field}`) }) });
    }
    else if (holder[field] === undefined || holder[field] === null) {
      holder[field] = reading.value;
      settle?.(holder, requestReading);
    }
  }
  return { config: /** @type {T} */ (adopted), containers, dropped };
};

/** @param {string} semanticName */
const legacyFlatConfigKey = (semanticName) => (
  semanticName
    .replace(/([A-Z]+)([A-Z][a-z])/g, '$1_$2')
    .replace(/([a-z0-9])([A-Z])/g, '$1_$2')
    .toLowerCase()
);

// FL-10: the typed Output Prefix goes to Python as typed (Python strips it as
// this does); Python rejects a value that is not one portable file name
// (INPUT_INVALID, field Output Prefix). A name derived from a record ID is
// made safe here, by the browser's download-name rule (utils/download-names.js).
/** @param {unknown} value */
const explicitOutputPrefix = (value) => {
  const raw = String(value ?? '').trim();
  return raw || null;
};

/**
 * @param {{ record_id?: unknown, recordId?: unknown } | null | undefined} record
 * @param {number} index
 */
const circularRecordId = (record, index) => (
  String(record?.record_id ?? record?.recordId ?? '').trim() || `Record_${index + 1}`
);

/**
 * @param {({ record_id?: unknown, recordId?: unknown } | null | undefined)[]} records
 * @param {string | null} explicitPrefix
 * @returns {string[]}
 */
const resolveCircularBatchPrefixes = (records, explicitPrefix) => {
  if (explicitPrefix !== null) {
    if (records.length === 1) return [explicitPrefix];
    return records.map((_, index) => `${explicitPrefix}_${index + 1}`);
  }
  /** @type {string[]} */
  const prefixes = [];
  const used = new Set();
  records.forEach((record, index) => {
    const base = downloadSafeName(circularRecordId(record, index), 'out');
    let candidate = base;
    let suffix = 2;
    while (used.has(candidate)) {
      candidate = `${base}_${suffix}`;
      suffix += 1;
    }
    used.add(candidate);
    prefixes.push(candidate);
  });
  return prefixes;
};

/** @param {string | null} prefix */
const renderOutputPayload = (prefix) => ({
  prefix,
  formats: ['svg'],
  overwrite: false,
  interactiveMetadataPolicy: 'auto'
});

/** @param {Record<string, any>} thresholds */
const projectComparisonThresholds = ({ evalue, bitscore, identity, alignmentLength }) => ({
  evalue: Number(evalue), bitscore, identity, alignmentLength
});

// A record label or subtitle is saved resolved. Sessions written since file
// defaults were introduced also record the per-record value, which says directly
// whether the record inherited the file default or overrode it with the same
// text. Older sessions carry no such value, so fall back to comparing them.
/** @param {{ savedOverride?: unknown, fileDefault?: string | null, resolved: string }} input */
const resolveSavedRecordOverride = ({ savedOverride, fileDefault, resolved }) => {
  if (savedOverride !== undefined && savedOverride !== null) return String(savedOverride);
  if (!fileDefault) return resolved;
  return resolved === fileDefault ? '' : resolved;
};

// A Depth series that no record gives a file (TK-06). The one producer of
// this failure for the request builder and the Session projections.
/** @param {number} seriesIndex */
const depthSeriesWithoutSource = (seriesIndex) => (
  diagnosticError('DEPTH_INVALID', { seriesIndex, reason: 'DEPTH_SERIES_SOURCE' })
);

/**
 * @param {unknown[]} depthRows
 * @param {number} logicalTrackCount
 */
const validateProjectedDepthSources = (depthRows, logicalTrackCount) => {
  for (let trackIndex = 0; trackIndex < logicalTrackCount; trackIndex += 1) {
    const hasSource = depthRows.some((row) => (
      Array.isArray(row) && Boolean(row[trackIndex]?.resourceId)
    ));
    if (!hasSource) throw depthSeriesWithoutSource(trackIndex);
  }
};

/**
 * The text or JSON value of each descriptor the request writer generated, keyed by that descriptor.
 * @type {WeakMap<object, string | { bindings: unknown[] }>}
 */
const generatedResourceValues = new WeakMap();
const canonicalTypedResourceBackings = new WeakMap();
// The one lookup of a typed result's Python bytes. A derived-cache hit hands the result back through the
// reactive cache as a Vue proxy, so the binding is keyed and read by the object behind it (OV-1040).
/** @param {unknown} value */
const canonicalTypedResourceBacking = (value) => (
  value && typeof value === 'object' ? canonicalTypedResourceBackings.get(toRaw(value)) : undefined
);
/**
 * Whether the analysis helper bound this typed result to its Python bytes. A result read from a Session or
 * cloned is not bound, so the analysis computes it again instead of encoding it in JS.
 * @param {unknown} value
 */
export const isCanonicalTypedResourceBound = (value) => canonicalTypedResourceBacking(value) !== undefined;

// The analysis helper supplies the bytes already emitted by the Python typed codec.
/**
 * @param {{ kind?: unknown, schema?: unknown } | null | undefined} value The decoded result, checked here.
 * @param {RawSessionResourceDescriptor | null | undefined} descriptor Checked here.
 */
export const bindCanonicalTypedResource = (value, descriptor) => {
  const expectedKind = value?.kind === "result" ? "collinearity-result" : "orthogroup-result";
  if (!value || value.schema !== 3 || !(/** @type {readonly unknown[]} */ (["result", "orthogroupResult"])).includes(value.kind)
    || descriptor?.kind !== expectedKind || descriptor.encoding !== "base64"
    || descriptor.type !== WRITTEN_RESOURCE_MEDIA_TYPES[expectedKind] || typeof descriptor.data !== "string"
    // `isSafeInteger` holds, so `size` is a number.
    || !Number.isSafeInteger(descriptor.size) || /** @type {number} */ (descriptor.size) < 0) {
    throw new Error("Analysis canonical resource backing is invalid.");
  }
  canonicalTypedResourceBackings.set(toRaw(value), descriptor);
};
/**
 * @param {{ encode?: boolean }} [options]
 * @returns {ResourceBuilder}
 */
const createResourceBuilder = ({ encode = true } = {}) => {
  // A resource id can be one a Session names (`publicationFileRef`), so the
  // table is read by own key (OV-564).
  /** @type {Record<string, RawSessionResourceDescriptor>} */
  const resources = {};
  /** @type {Record<string, string>} */
  const resourceOriginalNames = {};
  const fileResourceIds = new Map();

  /** @type {ResourceBuilder['addFile']} */
  const addFile = (resourceId, kind, entry) => {
    if (!entry || typeof entry !== 'object' || Array.isArray(entry)) {
      throw new Error(`Canonical resource ${resourceId} is missing.`);
    }
    if (Object.hasOwn(resources, resourceId)) return resourceId;
    const adoptedSource = /** @type {SessionResourceSource | null} */ (
      getSessionResourceSource(entry)
    );
    const encodedEntry = adoptedSource?.descriptor || entry;
    const effectiveKind = String(encodedEntry.kind || kind);
    const kindResourceIds = fileResourceIds.get(effectiveKind) || new WeakMap();
    const identity = getResourcePayloadIdentity(entry);
    const existingResourceId = kindResourceIds.get(identity);
    if (existingResourceId) return existingResourceId;
    const fields = {
      kind: effectiveKind,
      name: storedResourceName(resourceId, entry.name),
      type: String(entry.type || INPUT_FILE_MEDIA_TYPE),
      size: Number(entry.size) || 0,
      lastModified: Number(entry.lastModified) || 0
    };
    // A File Generate described stays file-backed; a Session's resource keeps its payload.
    const readFile = fileBackedReaderOf(encodedEntry);
    /** @type {RawSessionResourceDescriptor} */
    const descriptor = readFile
      ? fileBackedDescriptor(fields, readFile)
      : { ...fields, encoding: encodedEntry.encoding || 'base64', data: encodedEntry.data };
    if (typeof encodedEntry.checksum === 'string' && encodedEntry.checksum.trim()) {
      descriptor.checksum = encodedEntry.checksum;
    }
    resources[resourceId] = setResourcePayloadOwner(
      descriptor,
      getResourcePayloadOwner(entry)
    );
    kindResourceIds.set(identity, resourceId);
    fileResourceIds.set(effectiveKind, kindResourceIds);
    const originalName = nameAsStored(entry.name);
    if (originalName) resourceOriginalNames[resourceId] = originalName;
    return resourceId;
  };

  /** @type {ResourceBuilder['addText']} */
  const addText = (resourceId, kind, name, text) => {
    if (Object.hasOwn(resources, resourceId)) return resourceId;
    const normalized = String(text || '');
    if (!encode) {
      resources[resourceId] = { kind };
      generatedResourceValues.set(resources[resourceId], normalized);
      return resourceId;
    }
    const bytes = textToBytes(normalized);
    resources[resourceId] = {
      kind,
      name: storedResourceName(resourceId, name),
      // A table the Web writes as text is a TSV, as a canonical TSV table is.
      type: WRITTEN_RESOURCE_MEDIA_TYPES['canonical-tsv'],
      size: bytes.byteLength,
      lastModified: 0,
      encoding: 'base64',
      data: bytesToBase64(bytes)
    };
    generatedResourceValues.set(resources[resourceId], normalized);
    return resourceId;
  };

  /** @type {ResourceBuilder['addJson']} */
  const addJson = (resourceId, kind, name, value) => {
    if (Object.hasOwn(resources, resourceId)) return resourceId;
    if (!encode) {
      resources[resourceId] = { kind };
      generatedResourceValues.set(resources[resourceId], { bindings: [value] });
      return resourceId;
    }
    const backing = canonicalTypedResourceBacking(value);
    if (!backing) throw diagnosticError('RESOURCE_INVALID', { field: resourceId, reason: 'UNBOUND_CANONICAL_BYTES' }, { stage: 'resource-staging' });
    if (backing.kind !== kind) throw diagnosticError('RESOURCE_INVALID', { field: resourceId, reason: 'KIND_MISMATCH' }, { stage: 'resource-staging' });
    resources[resourceId] = { ...backing, name: storedResourceName(resourceId, name) };
    generatedResourceValues.set(resources[resourceId], { bindings: [value] });
    return resourceId;
  };

  return {
    resources,
    resourceOriginalNames,
    addFile,
    addText,
    addJson
  };
};

/**
 * A table Python wrote as text for a request (a paste's color table), as the descriptor the Web writes for a text
 * table (`addText`): its kind is its resource ID, as the Web names a table it writes.
 * @param {string} resourceId
 * @param {string} name
 * @param {string} text
 * @returns {RawSessionResourceDescriptor}
 */
export const writtenTextResource = (resourceId, name, text) => {
  const builder = createResourceBuilder();
  builder.addText(resourceId, resourceId, name, text);
  return builder.resources[resourceId];
};

/**
 * @param {string} resourceId
 * @returns {CanonicalFileRef}
 */
const fileRef = (resourceId) => ({ resourceId, representation: 'file' });
/**
 * Each ring's comparison genome files as resources `<base>-<ring>-<file>` (D-62),
 * one list of resource IDs per ring.
 * @param {ResourceBuilder} resources
 * @param {string} base
 * @param {readonly (readonly ResourceEntry[])[]} rings
 */
const ringFileResources = (resources, base, rings) => rings.map((files, ringIndex) => files.map((entry, fileIndex) => (
  resources.addFile(`${base}-${ringIndex + 1}-${fileIndex + 1}`, 'conservation-fasta-file', entry)
)));
/**
 * The request's `conservationFastaFiles`: each ring's comparison genome files,
 * one list of file references per ring (`ringFileResources`).
 * @param {ResourceBuilder} resources
 * @param {string} base
 * @param {readonly (readonly ResourceEntry[])[]} rings
 * @returns {CanonicalFileRef[][]}
 */
const ringFileRefs = (resources, base, rings) => ringFileResources(resources, base, rings)
  .map((ids) => ids.map((resourceId) => fileRef(resourceId)));
/**
 * A LOSAT drawing's query files, one list of resource IDs per ring (`webFiles.conservationLosatFastaSources`). One
 * circle searches no ring (`runAnalysis`), so there a shown ring also reaches Python as its comparison sequences
 * (`conservationFastaFiles`), which Python does not read on one circle and names among what it leaves out
 * (`oneCircleOmitted`).
 * @param {{ resources: ResourceBuilder, drawing: CircularLayoutDraft & { circularConservation: { enabled?: unknown } },
 *   losatQueryFastas: readonly (readonly ResourceEntry[])[], searched: boolean, webFiles: Record<string, unknown>,
 *   diagramOptions: Record<string, unknown> }} target
 */
const writeLosatQueryFastas = ({ resources, drawing, losatQueryFastas, searched, webFiles, diagramOptions }) => {
  if (losatQueryFastas.length === 0) return;
  const ids = ringFileResources(resources, 'conservation-losat-fasta-files', losatQueryFastas);
  webFiles.conservationLosatFastaSources = ids;
  if (!searched && drawing.circularConservation.enabled === true && drawsOneCircle(drawing)) {
    diagramOptions.conservationFastaFiles = ids.map((ring) => ring.map((resourceId) => fileRef(resourceId)));
  }
};
// The table inputs whose committed file a rebuilt request keeps (`publicationFileRef`).
const REQUEST_TABLE_FILE_SLOTS = Object.freeze(['d_color', 't_color', 'whitelist', 'qualifier_priority']);
/**
 * @param {ResourceBuilder} resources
 * @param {Record<string, ResourceEntry | null | undefined>} files
 * @param {string} key
 * @param {string} fallbackId
 * @returns {CanonicalFileRef | CanonicalTableRef | null}
 */
const publicationFileRef = (resources, files, key, fallbackId) => {
  if (!files[key]) return null;
  const source = /** @type {SessionResourceSource | null} */ (getSessionResourceSource(files[key]));
  return {
    resourceId: resources.addFile(source?.resourceId || fallbackId, fallbackId, files[key]),
    representation: source?.descriptor?.kind === 'canonical-tsv' ? 'canonicalTsv' : 'file'
  };
};

/**
 * @param {unknown} rawValue
 * @returns {CanonicalRecord['selector']}
 */
const selectorPayload = (rawValue) => {
  const raw = String(rawValue || '').trim();
  if (!raw) return null;
  const number = recordSelectorNumber(raw);
  return number === null ? { kind: 'recordId', value: raw } : { kind: 'recordIndex', index: number - 1 };
};
/**
 * The record a Linear card names (its record selector), also when it draws
 * windows of it; none when it draws its file whole.
 * @param {{ region_record_id?: unknown }} seq
 */
const linearCardNamedSelector = (seq) => selectorPayload(seq.region_record_id);
/**
 * Whether a request record of a Linear card's source selects the record the
 * card names (`sameSelectedRecord`): the named record, also when the request
 * names it in the CLI's form (an `exactly_one` record without a selector, the
 * record of a file of one record); none when the card names none.
 * @param {{ region_record_id?: unknown }} seq
 * @param {{ cardinality?: string, selector?: CanonicalRecord['selector'] }} record
 */
export const cardNamesRequestRecord = (seq, record) => {
  const named = linearCardNamedSelector(seq);
  return named === null ? requestRecordSelector(record) === null
    : sameSelectedRecord({ cardinality: 'exactly_one', selector: named }, record);
};
/**
 * The selector a Linear card's request record carries (`buildRecords`): the
 * CLI's form of the record it names (`cliRecordSelector`, one rule with
 * Circular), none for the record of a file of one record, by the records its
 * file holds (`CardRecordFacts.fileCount`; named while they are not read).
 * @param {{ region_record_id?: unknown, cardRecord?: CardRecordFacts }} seq
 */
const linearCardSelector = (seq) => cliRecordSelector({ fileValue: String(seq.region_record_id ?? '') },
  (seq.cardRecord ?? UNKNOWN_CARD_RECORD).fileCount);
/**
 * The record a request record selects: a record names it in its own selector,
 * also when it draws windows of it (request schema 10).
 * @param {{ selector?: CanonicalRecord['selector'] } | null | undefined} record
 * @returns {CanonicalRecord['selector']}
 */
const requestRecordSelector = (record) => record?.selector || null;

/** @param {{ label?: unknown, subtitle?: unknown, reverseComplement?: unknown, gridRow?: number | null, gridColumn?: number | null }} [options] */
const presentationPayload = ({
  label = null,
  subtitle = null,
  reverseComplement = false,
  gridRow = null,
  gridColumn = null
} = {}) => ({
  label: String(label || '').trim() || null,
  subtitle: String(subtitle || '').trim() || null,
  reverseComplement: Boolean(reverseComplement),
  gridRow,
  gridColumn
});

/**
 * The label fields a Circular single record draws: its Record label and
 * Subtitle (Generate and the live Record names apply, R3).
 * @param {{ circular_record_label?: unknown, circular_record_subtitle?: unknown }} form
 */
const circularRecordLabels = (form) => {
  const { label, subtitle } = presentationPayload({ label: form.circular_record_label, subtitle: form.circular_record_subtitle });
  return { label, subtitle };
};

/**
 * @param {{ circular_record_label?: unknown, circular_record_subtitle?: unknown, circular_reverse?: unknown }} form
 * @param {{ hasRegion?: boolean }} [options]
 */
const circularPresentationPayload = (form, { hasRegion = false } = {}) => ({
  ...presentationPayload({ reverseComplement: !hasRegion && form.circular_reverse }),
  ...circularRecordLabels(form)
});

/** The label a Linear card's records draw. @param {RequestLinearSeq} seq */
const linearRecordLabel = (seq) => presentationPayload({ label: resolveLinearRecordEffectiveDefinition(seq) }).label;
/**
 * A file default and the record's own value of one Linear name line.
 * @typedef {{ file: string, record: string }} LinearRecordNameLine
 */
/** @param {RequestLinearSeq} seq @returns {LinearRecordNameLine} */
const linearRecordDefinitionLine = (seq) => ({
  file: String(seq.file_definition || '').trim(), record: String(seq.definition || '')
});
/**
 * One entry of `webFiles.linearRecordMetadata`: the record's key and LOSAT
 * genetic code (the card's, `losatRecordGencode`: null when its field is
 * cleared), and the file default and record value of its definition and
 * subtitle. presentation.label and presentation.subtitle carry the resolved
 * value; the entry records the per-record value too, so an override that
 * happens to equal the file default is restored as an override rather than
 * as inheritance. Generate and the live Record names apply (F-2) build it here.
 * @param {{ recordKey: string, losatGencode: number | null }} identity
 * @param {LinearRecordNameLine} definition @param {LinearRecordNameLine} subtitle
 * @returns {LinearRecordMetadataEntry}
 */
const linearRecordMetadataEntry = ({ recordKey, losatGencode }, definition, subtitle) => ({
  recordKey,
  losatGencode,
  ...(definition.file ? { fileDefinition: definition.file } : {}),
  ...(subtitle.file ? { fileSubtitle: subtitle.file } : {}),
  ...(definition.file ? { recordDefinition: definition.record } : {}),
  ...(subtitle.file ? { recordSubtitle: subtitle.record } : {})
});
/**
 * @typedef {{ recordKey: string, losatGencode: number | null, fileDefinition?: string, fileSubtitle?: string,
 *   recordDefinition?: string, recordSubtitle?: string }} LinearRecordMetadataEntry
 */

/**
 * The windows of a Circular single record: its crop as one window (`circularFormCrop`), or none.
 * @param {CircularRegionForm & { circular_reverse?: unknown }} form
 * @param {{ recordLength?: unknown, record_length?: unknown, value?: unknown } | null} record
 * @returns {CanonicalRecord['windows']}
 */
const circularWindowsPayload = (form, record) => {
  const crop = circularFormCrop(form, record);
  if (crop === null) return [];
  if ('error' in crop) throw crop.error;
  // The request sends the End as typed: Python shortens an End past the record end (R7).
  return [{ start: crop.start, end: crop.end, reverseComplement: crop.reverseComplement, column: null }];
};

/**
 * One window's endpoints, validated (R7): a window names both or neither. A refusal names the card (`context`).
 * @param {unknown} rawStart @param {unknown} rawEnd @param {{ inputOrdinal?: number, recordName?: string }} context
 * @returns {{ start: number, end: number } | null}
 */
const windowEndpoints = (rawStart, rawEnd, context) => {
  // projectOptionalNumber yields null or a finite number: the only arm without
  // a number-or-null value is 'invalid', which it throws on.
  const start = /** @type {number | null} */ (projectOptionalNumber(rawStart, { field: 'region' }));
  const end = /** @type {number | null} */ (projectOptionalNumber(rawEnd, { field: 'region' }));
  if (start === null && end === null) return null;
  if (start === null || end === null) {
    throw diagnosticError('REGION_INVALID', { ...context, field: 'region', reason: 'BOTH_ENDPOINTS' });
  }
  return { start, end };
};

/**
 * The windows a Linear card draws: its crop as one window (an End before the
 * Start reverses it), or the windows its list holds (`cardCropWindow`): those
 * of a record drawn in several, each placed by its own column when the Record
 * Layout arranges the rows (D-08, D-17), or one window across the origin,
 * placed by the record's column (D-14). A listed window with "Across the
 * origin" ticked runs from its Start across the origin to its End, and
 * Generate refuses one whose Start is not after its End, naming the card
 * (`ordinal`, the card's number among all cards, OFF cards counted, as the card
 * list shows it; PD-OI-124). A listed window with both ends empty draws the
 * whole record, 1 to the length of `record` (`wholeRecordWindow`): every
 * reader of a card's windows (the request, the drawn-unit plan, the LOSAT
 * estimate, the search extraction) reads them here, so none sees an empty
 * window. Without a known length such a window is refused. A refusal of a
 * listed window names the card and, once known, its record (`record.id`).
 * @param {Pick<RequestLinearSeq, 'region_start' | 'region_end' | 'region_reverse' | 'windows'>} seq
 * @param {{ arranged: boolean, ordinal: number, record: CardRecordFacts }} options
 * @returns {CanonicalRecord['windows']}
 */
export const linearWindowsPayload = (seq, { arranged, ordinal, record }) => {
  const context = { inputOrdinal: ordinal, ...(record.id ? { recordName: record.id } : {}) };
  if (seq.windows && seq.windows.length) {
    const placed = arranged && seq.windows.length > 1;
    return seq.windows.map((listed) => {
      const window = wholeRecordWindow(listed, record.length);
      const span = windowEndpoints(window.start, window.end, context);
      if (span === null) throw diagnosticError('REGION_INVALID', { ...context, field: 'region', reason: 'BOTH_ENDPOINTS' });
      const spanned = windowSpanOf(span.start, span.end,
        typeof window.acrossOrigin === 'boolean' ? window.acrossOrigin : span.start > span.end);
      if (!spanned) throw diagnosticError('REGION_INVALID', { ...context, field: 'region', reason: 'ORIGIN_ORDER' });
      return {
        start: spanned.start, end: spanned.end,
        reverseComplement: Boolean(window.reverseComplement) || spanned.reverseComplement,
        column: placed ? window.column : null
      };
    });
  }
  // The crop fields refuse as before PD-OI-124 (their card is named where the crop is read).
  const span = windowEndpoints(seq.region_start, seq.region_end, {});
  if (span === null) return [];
  return [{
    start: Math.min(span.start, span.end),
    end: Math.max(span.start, span.end),
    reverseComplement: Boolean(seq.region_reverse) || span.start > span.end,
    column: null
  }];
};

/**
 * The windows a Linear drawing's request writes for a card (`linearWindowsPayload` with the drawing's Record Layout,
 * the card's number among all its cards, and the record the card draws, `recordOf`), for the readers of a card's
 * windows outside the request build that read one card: the wrap estimate and the cards' own window views.
 * @template {Pick<RequestLinearSeq, 'region_start' | 'region_end' | 'region_reverse' | 'windows'>} C
 * @param {{ linearRecordLayoutEnabled?: { value: unknown }, linearSeqs: readonly C[] }} drawing
 * @param {(card: C) => CardRecordFacts} recordOf
 * @returns {(card: C) => CanonicalRecord['windows']}
 */
export const linearDrawingWindowsOf = (drawing, recordOf) => (card) => linearWindowsPayload(card, {
  arranged: Boolean(drawing.linearRecordLayoutEnabled?.value), ordinal: drawing.linearSeqs.indexOf(card) + 1,
  record: recordOf(card)
});

/**
 * Where a Linear drawing's request places its drawn cards (`linearRecordPlacements`, the request's own owner): each
 * card's windows and grid row, which the drawn-unit plan reads (`planLinearUnits` of Generate, of the draft request,
 * of the LOSAT job estimate and of Inherit): Python numbers the units and says which unit pairs the drawing displays.
 * @template {RequestLinearSeq} C
 * @param {Parameters<typeof linearRecordPlacements>[0] & { linearSeqs: readonly C[] }} drawing
 * @param {(card: C) => CardRecordFacts} recordOf
 * @returns {(cards: readonly C[]) => { windows: CanonicalRecord['windows'], gridRow: number | null }[]}
 */
export const linearDrawingUnitPlaces = (drawing, recordOf) => (cards) => linearRecordPlacements(drawing, cards, recordOf)
  .map(({ windows, gridRow }) => ({ windows, gridRow }));

/**
 * The record-wide reverse complement a Linear card's request record writes beside `windows`, its windows as
 * `linearWindowsPayload` writes them: the card's Reverse complement orients a record without windows; windows carry
 * their own orientation (the card's crop folds it in).
 * @param {Pick<RequestLinearSeq, 'region_reverse'>} seq @param {CanonicalRecord['windows']} windows
 */
const linearPresentationReverse = (seq, windows) => (windows.length ? false : Boolean(seq.region_reverse));

/**
 * A request record's windows and orientation as a crop form holds them: the one window its Start/End fields hold
 * (`cardCropWindow`), else the list it shows read-only (several windows, or one across the origin), and `reverse`,
 * the form's own Reverse complement, which orients a record without windows. A record-wide reverse complement over
 * windows (Python allows it over one forward window, `RecordInput._validate_windows`) draws them reversed: it is
 * folded into them (`writeCanonicalRecordReverseComplement`), so a listed window holds its own orientation, the one
 * the request writes.
 * @param {RequestRecordView | null | undefined} record
 */
const cropFieldsOfWindows = (record) => {
  const oriented = {
    windows: (record ? record.windows : []).map(({ start, end, reverseComplement, column }) => ({
      start, end, reverseComplement: Boolean(reverseComplement), column
    })),
    presentation: { reverseComplement: Boolean(record?.presentation?.reverseComplement) }
  };
  if (oriented.presentation.reverseComplement) writeCanonicalRecordReverseComplement(oriented, true);
  const only = cardCropWindow(oriented.windows);
  return {
    only,
    listed: only ? [] : oriented.windows,
    reverse: only ? only.reverseComplement : oriented.presentation.reverseComplement
  };
};

/**
 * A request record's selector as a record text: a Linear card's, the Circular Record select's, or a Circular record
 * range's (`canonicalRecordSelector`). A record ID that the text would read as a `#N` (`#2`, `#+2`) takes the place
 * Load read for it in its file (`storedRecordIdOf`, OV-3311), the text the Record select gives such a record, so
 * the text names the record of that ID; without one it stays.
 * @param {RequestRecordView | null | undefined} record
 * @param {StoredLeafReadings} readings
 */
const cardRecordText = (record, readings) => {
  const text = canonicalRecordSelector(record) || '';
  const stored = storedRecordIdOf(record);
  const place = stored && readings.get(stored.key);
  return typeof place === 'string' ? place : text;
};

// The Linear card fields that hold a request record's selection, windows, and
// orientation: one window is the card's own crop, several the windows it shows
// (`createLinearSeq`).
/** @param {RequestRecordView | null | undefined} record @param {StoredLeafReadings} [readings] */
const linearSeqRecordFields = (record, readings = NO_STORED_READINGS) => {
  const { only, listed, reverse } = cropFieldsOfWindows(record);
  return {
    region_record_id: cardRecordText(record, readings),
    region_start: only?.start ?? null,
    region_end: only?.end ?? null,
    region_reverse: reverse,
    windows: listed
  };
};


/**
 * The record source of one input (a Linear card, or the Circular slots) by its input type, its files added to
 * `resources`: the first record that reads a file names its resource (`addFile`). The one projection of an input's
 * source for every input type.
 * @param {ResourceBuilder} resources
 * @param {unknown} inputType
 * @param {Readonly<Partial<Record<InputSlot, RawSessionResourceDescriptor | null | undefined>>>} slots
 * @param {number} index
 * @returns {CanonicalRecord['source']}
 */
const inputRecordSource = (resources, inputType, slots, index) => {
  const source = recordSourceOf(inputTypeSpec(inputType).sourceKind, ({ slot, resource }) => (
    resources.addFile(`record-${index + 1}-${resource}`, resource, slots[slot])
  ));
  // `addFile` names every file or throws, so the source has each of its files.
  if (source === null) throw new Error(`Canonical record ${index + 1} names no source file.`);
  return source;
};

/** @param {ResourceBuilder} resources @param {unknown} inputType @param {RequestLinearSeq} seq @param {number} index */
const linearRecordSource = (resources, inputType, seq, index) => inputRecordSource(resources, inputType, seq, index);

/**
 * Generate's descriptor of one input File (`serializeFile` in config.js): its name, type, size (a gzip File's expanded
 * bytes) and payload owner, as the request and a Session write them.
 * @typedef {(file: FileLike) => Promise<RawSessionResourceDescriptor | null>} DescribeInputFile
 */
/**
 * The record sources the next Generate's request names for these inputs (drawn Linear cards, or the Circular source
 * cards), in request order, with their resources under the same ids (`inputRecordSource`) and the Files they read.
 * Each file's descriptor is the one Generate's request writes of it (`describeFile`), so a helper that stages it
 * under that id stages the size and bytes the request names, and the Generate finds its bytes and parsed records in
 * the Worker (OV-1595, OV-3364). The descriptors hold no bytes: their payload owner is the File. Null when an input
 * lacks a file the request needs; a file `describeFile` refuses (a gzip past the cap) rejects with its reason.
 * @template {Readonly<Partial<Record<InputSlot, FileLike | null>>>} C
 * @param {readonly C[]} inputs In request order.
 * @param {unknown} inputType
 * @param {DescribeInputFile} describeFile
 * @returns {Promise<{ sources: CanonicalRecord['source'][], resources: Readonly<Record<string, RawSessionResourceDescriptor>>,
 *   files: FileLike[] } | null>}
 */
export const requestRecordSources = async (inputs, inputType, describeFile) => {
  const slots = inputSourceSlotFiles(inputType).map(({ slot }) => slot);
  /** @type {FileLike[]} */
  const files = inputs.flatMap((input) => slots.flatMap((slot) => input[slot] ?? []));
  const described = await Promise.all(inputs.map(async (input) => Object.fromEntries(await Promise.all(slots.map(
    async (slot) => [slot, input[slot] ? await describeFile(/** @type {FileLike} */ (input[slot])) : null]
  )))));
  const resources = createResourceBuilder({ encode: false });
  /** @type {CanonicalRecord['source'][]} */
  let sources;
  try {
    sources = described.map((input, index) => inputRecordSource(resources, inputType, input, index));
  } catch {
    return null;
  }
  return { sources, resources: resources.resources, files };
};

/**
 * Where a drawn Linear card stands and what it draws, as the request writes it: its windows
 * (`linearWindowsPayload`, each placed by the Record Layout's cell places when the Web owns them), its row and
 * column, and its record-wide reverse complement. The one owner for the request (`buildRecords`) and for the plan of
 * a card's window numbers and omitted lengths (`linearCardWindowPlanRecords`). A refused window throws.
 * @template {RequestLinearSeq} C
 * @param {{ linearRecordLayoutEnabled?: { value: unknown }, linearRecordRows?: LayoutEntry[], linearSeqs?: readonly { uid?: unknown }[] }} drawing
 * @param {readonly C[]} seqs The drawn cards, in request order.
 * @param {(seq: C) => CardRecordFacts} recordOf
 * @returns {{ windows: CanonicalRecord['windows'], gridRow: number | null, gridColumn: number | null, reverseComplement: boolean }[]}
 */
const linearRecordPlacements = (drawing, seqs, recordOf) => {
  const arranged = Boolean(drawing.linearRecordLayoutEnabled?.value);
  const resolvedRows = arrangedLinearRows(drawing, seqs);
  const gridRows = linearRecordGridRows(drawing, seqs);
  // The places of the Record Layout's cells, when the stored ones cannot be written as they are: Python reads a place
  // for every record or for none, each its own (OV-3071). Stored places Python reads as they are stay as they are.
  const places = arranged ? linearLayoutPlaces(linearLayoutCells(
    seqs.map((seq) => ({ uid: seq.uid, windows: seq.windows || [] })), drawing.linearRecordRows
  )) : null;
  return seqs.map((seq, index) => {
    const written = linearWindowsPayload(seq, {
      arranged, ordinal: (drawing.linearSeqs || []).findIndex((card) => card.uid === seq.uid) + 1 || index + 1,
      record: recordOf(seq)
    });
    const windows = places && written.length > 1
      ? written.map((window, at) => ({ ...window, column: places.get(layoutCellKey(seq.uid, at)) ?? null }))
      : written;
    return {
      windows,
      gridRow: gridRows[index],
      // A record drawn in several windows places each by its own column (D-14).
      gridColumn: !arranged || windows.length > 1 ? null
        : places ? (places.get(layoutCellKey(seq.uid, null)) ?? null)
          : (resolvedRows[index]?.canonicalColumn ?? null),
      reverseComplement: linearPresentationReverse(seq, windows)
    };
  });
};

/**
 * @param {{ linearRecordLayoutEnabled?: { value: unknown }, linearRecordRows?: LayoutEntry[] }} drawing
 * @param {readonly { uid?: unknown }[]} seqs
 */
const arrangedLinearRows = (drawing, seqs) => /** @type {{ row: number, canonicalColumn?: number }[]} */ (
  resolveEffectiveLinearRecordRows(seqs, drawing.linearRecordRows, { enabled: Boolean(drawing.linearRecordLayoutEnabled?.value) })
);

/**
 * The row each drawn card's record is written in (`presentation.gridRow`): its Record Layout row when the drawing
 * arranges records in rows, else null. The one owner of that value: the request (`linearRecordPlacements`) and the
 * reuse check of stored LOSATP results (a genome is the files whose records share a row, PD-OI-018 revision 6) read it.
 * @param {{ linearRecordLayoutEnabled?: { value: unknown }, linearRecordRows?: LayoutEntry[] }} drawing
 * @param {readonly { uid?: unknown }[]} seqs The drawn cards, in request order.
 * @returns {(number | null)[]}
 */
export const linearRecordGridRows = (drawing, seqs) => {
  if (!drawing.linearRecordLayoutEnabled?.value) return seqs.map(() => null);
  const rows = arrangedLinearRows(drawing, seqs);
  return seqs.map((_, index) => rows[index]?.row ?? null);
};

/**
 * The records the Worker helper `planCardWindows` reads for the drawn cards of a Linear drawing: each card (keyed by
 * its uid) as the request writes it (`linearRecordPlacements`), how many records it draws (`drawnRecords`: a card of
 * a file of several records drawn whole draws each of them in its row), the length of its record when it lists
 * windows, and whether the request draws it circular (its display topology, else the record's own). A record drawn
 * whole needs no length: no number or omitted length reads its span. Null while a card's records are not read yet,
 * a card that lists windows has no one record of known length, or a window is one Generate refuses: the cards then
 * show no number and no omitted length.
 * @template {RequestLinearSeq} C
 * @param {Parameters<typeof linearRecordPlacements>[0] & { id: DrawingId, recordDisplayDrafts?: RecordDisplayDraft[] }} drawing
 * @param {readonly C[]} seqs The drawn cards, in request order.
 * @param {(seq: C) => CardRecordFacts & { circular: boolean }} recordOf
 * @param {RequestRecordDisplayRow[]} recordDisplayRows
 * @returns {CardWindowRecordInput[] | null}
 */
export const linearCardWindowPlanRecords = (drawing, seqs, recordOf, recordDisplayRows) => {
  const records = seqs.map(recordOf);
  if (records.some((record, index) => record.count === null || ((seqs[index].windows || []).length > 0 && record.length === null))) return null;
  let placements;
  try {
    placements = linearRecordPlacements(drawing, seqs, (seq) => records[seqs.indexOf(seq)]);
  } catch {
    return null;
  }
  return seqs.map((seq, index) => {
    const { windows, gridRow, gridColumn, reverseComplement } = placements[index];
    const requested = linearCardRequestedCircular({ drawing, card: seq, index, recordDisplayRows, windows });
    return {
      recordKey: seq.uid, windows, gridRow, gridColumn, reverseComplement, sourceLength: records[index].length,
      drawnRecords: windows.length ? 1 : /** @type {number} */ (records[index].count),
      circular: requested ?? records[index].circular
    };
  });
};

/**
 * The draft records of a request: each with the uid of the card it reads
 * (`recordSources`). Circular also names the identities of its drawn and read
 * records and how many records its presentation offers (`presentedCount`, which
 * decides one diagram or separate ones); these are null for Linear.
 * @typedef {{ records: RequestDraftRecord[], recordSources: string[], drawnIdentities: string[] | null,
 *   listedIdentities: string[] | null, presentedCount: number | null }} RecordPlan
 */
/**
 * The `sourceRecordIds` a request record writes for the input it reads (OV-4329): the IDs of every record of the
 * file its files hold some records of, as Python's writer writes them (`_encode_record`); none for files the user
 * chose. The one writer of the key in the Web's requests.
 * @param {{ sourceRecordIds?: SourceRecordIds }} input
 * @returns {Pick<CanonicalRecord, 'sourceRecordIds'>}
 */
const sourceRecordIdsOf = (input) => (input.sourceRecordIds ? { sourceRecordIds: [...input.sourceRecordIds] } : {});

/**
 * @param {{ drawing: RequestDrawing, filesData: RequestFilesData, resources: ResourceBuilder }} input
 * @returns {RecordPlan}
 */
const buildRecords = ({ drawing, filesData, resources }) => {
  const mode = requestDrawingMode(drawing);
  if (mode === 'linear') {
    const seqs = filesData.linearSeqs || [];
    const canonicalCardinalityByUid = new Map(
      (drawing.linearRecordRows || []).map(
        (/** @type {{ uid?: unknown, canonicalCardinality?: string }} */ entry) => [entry.uid, entry.canonicalCardinality]
      )
    );
    const recordOf = (/** @type {RequestLinearSeq} */ seq) => seq.cardRecord ?? UNKNOWN_CARD_RECORD;
    const placements = linearRecordPlacements(drawing, seqs, recordOf);
    /** @type {RequestDraftRecord[]} */
    const records = seqs.map((seq, index) => {
      const source = linearRecordSource(resources, drawing.inputType.value, seq, index);
      const { windows, gridRow, gridColumn, reverseComplement } = placements[index];
      return {
        recordKey: linearSeqRecordKey(seq, index),
        // A card that draws its file whole is the file, placed or not: Python numbers the records it draws within
        // their row from its place (OV-3072).
        cardinality: canonicalCardinalityByUid.get(seq.uid) || seq.cardinality
          || (linearCardNamedSelector(seq) || windows.length ? 'exactly_one' : 'all'),
        source,
        selector: linearCardSelector(seq),
        windows,
        presentation: {
          ...presentationPayload({
            label: linearRecordLabel(seq),
            subtitle: resolveLinearRecordEffectiveSubtitle(seq),
            gridRow,
            gridColumn
          }),
          reverseComplement
        },
        ...sourceRecordIdsOf(seq)
      };
    });
    return {
      records, recordSources: seqs.map((seq, index) => linearSeqRecordKey(seq, index)),
      drawnIdentities: null, listedIdentities: null, presentedCount: null
    };
  }

  const sources = filesData.circularSources || [];
  const plan = circularRecordPlan({ drawing, sources, resources });
  const cards = new Map(sources.map((card) => [card.uid, card]));
  return {
    ...plan,
    // Each entry of `recordSources` is the uid of one of `sources` (`circularRecordPlan`).
    records: plan.records.map((record, index) => ({
      ...record, ...sourceRecordIdsOf(/** @type {RequestCircularSource} */ (cards.get(plan.recordSources[index])))
    }))
  };
};

/**
 * The CLI-form selector of the record an identity names while its card's
 * records are not read yet: `#k` for `<uid>:<k>`, none for the uid itself, and
 * the value as given otherwise (a record ID typed into an older Session).
 * @param {string} selector @param {string} uid
 */
const unreadCircularSelector = (selector, uid) => {
  if (selector === uid) return '';
  const k = recordKeyExpansion(selector, uid);
  return k === null ? selector : `#${k}`;
};

/**
 * The selector of the CLI's form that a request record of a read card carries
 * (the committed request the CLI writes): none for the record of a file that
 * holds one record, else the record's name in its file (`fileValue`: its
 * record ID, or `#k` when the ID repeats in the file or is unsafe). The one
 * rule of both modes (`linearCardSelector`).
 * @param {{ fileValue: string }} entry @param {number | null} recordCount The records of its file, null until read.
 */
const cliRecordSelector = (entry, recordCount) => (recordCount === 1 ? null : selectorPayload(entry.fileValue));

/**
 * The request windows of the range a grid or batch record keeps (PD-OI-044 scenario revision 5), none without one.
 * @param {CircularRecordRange | null | undefined} range
 */
const recordRangeWindows = (range) => (range?.windows ?? []).map((window) => {
  const span = windowEndpoints(window.start, window.end, {});
  if (span === null) throw diagnosticError('REGION_INVALID', { field: 'region', reason: 'BOTH_ENDPOINTS' });
  return { ...span, reverseComplement: window.reverseComplement, column: null };
});

/**
 * The Circular records of the next request, per source card in drawing order,
 * in the form the CLI commits for the same files (circular-multi-file D-08,
 * D-13): each drawn record of a read card is an `exactly_one` record keyed by
 * its identity (`<uid>:<k>`, or `<uid>` for a file of one record) with the
 * CLI's selector (`cliRecordSelector`), so a record turned OFF or ON moves no
 * rows and a Web Generate of the CLI's files equals the CLI's request. A card
 * whose records are not read yet is one `all` record keyed by its uid, which
 * Python resolves to the same keys; Generate reads every card before it builds
 * its request (D-13), so only a draft Save writes it. An unread card that names
 * some records of its file (`recordsNamed`, OV-3530, OV-3531) is those records,
 * `exactly_one` each under its request key with its selector, as the request a
 * Load or a copy installed names them, so every projection before the read
 * draws what the read card draws.
 * `drawnIdentities`: the identities of the drawn records in drawing order (the
 * Record Order tokens' list); `listedIdentities`: those of every read record.
 * @param {{ drawing: RequestDrawing, sources: readonly RequestCircularSource[], resources: ResourceBuilder }} input
 * @returns {RecordPlan}
 */
const circularRecordPlan = ({ drawing, sources, resources }) => {
  const inputType = drawing.inputType.value;
  // The drawing is the Circular drawing of `state.js`, which holds every field the record set reads.
  const recordSet = circularDrawingRecordSet(drawing.circularRecordList.value, /** @type {CircularRecordDrawing} */ (drawing));
  /** @type {readonly NamedCardRecords[]} */
  const recordsNamed = drawing.recordsNamed;
  /** @type {readonly CircularRecordRange[]} */
  const ranges = drawing.form.circular_record_ranges;
  if (recordSet.selectionFailure) throw diagnosticError('RECORD_SELECTION', { reason: recordSet.selectionFailure });
  /** @type {Map<string, typeof recordSet.recordSelectors>} */
  const listedByCard = new Map();
  recordSet.recordSelectors.forEach((entry) => {
    listedByCard.set(entry.uid, [...(listedByCard.get(entry.uid) || []), entry]);
  });
  const unread = sources.filter((source) => !listedByCard.has(source.uid));
  const singleJourney = isSingleCircularJourney(recordSet) && (unread.length === 0 || sources.length === 1);
  const sourceOf = (/** @type {number} */ index) => inputRecordSource(resources, inputType, sources[index], index);
  const listedIdentities = recordSet.recordSelectors.map((entry) => entry.identity);
  if (singleJourney) {
    const record = recordSet.records[0] ?? null;
    const index = record ? sources.findIndex((source) => source.uid === record.uid) : 0;
    if (index < 0 || !sources[index]) return { records: [], recordSources: [], drawnIdentities: [], listedIdentities, presentedCount: 0 };
    const { uid } = sources[index];
    const requested = String(drawing.form.circular_record_selector || '').trim();
    const fileValue = record ? record.fileValue : unreadCircularSelector(requested, uid);
    const windows = circularWindowsPayload(drawing.form, record ? { ...record, value: fileValue } : { value: fileValue });
    return {
      records: [{
        recordKey: record ? record.identity : uid,
        cardinality: 'exactly_one',
        source: sourceOf(index),
        // The CLI's selector, windows or not (`_encode_records`); a record drawn in windows names its record in its own
        // selector (request schema 10). A card not read yet names the record it was asked for.
        selector: !record ? selectorPayload(fileValue) : cliRecordSelector(record, listedByCard.get(uid)?.length ?? 0),
        windows,
        presentation: circularPresentationPayload(drawing.form, { hasRegion: windows.length > 0 })
      }],
      recordSources: [uid],
      drawnIdentities: [record ? record.identity : uid],
      listedIdentities,
      presentedCount: 1
    };
  }
  const drawn = new Set(recordSet.records.map((entry) => entry.identity));
  /** @type {RequestDraftRecord[]} */
  const records = [];
  /** @type {string[]} */
  const recordSources = [];
  /** @type {string[]} */
  const drawnIdentities = [];
  sources.forEach((card, index) => {
    const listed = listedByCard.get(card.uid);
    const drawnHere = (listed || []).filter((entry) => drawn.has(entry.identity));
    if (listed && drawnHere.length === 0) return;
    const source = sourceOf(index);
    const named = listed ? undefined : recordsNamed.find(({ uid }) => uid === card.uid);
    if (named) {
      named.named.forEach(({ recordKey, selector }) => {
        const text = canonicalRecordSelector({ selector });
        const range = ranges.find((candidate) => candidate.source === card.uid && candidate.record === text);
        records.push({
          recordKey, cardinality: 'exactly_one', source, selector: { ...selector },
          windows: recordRangeWindows(range), presentation: presentationPayload()
        });
        recordSources.push(card.uid);
        drawnIdentities.push(recordKey);
      });
      return;
    }
    if (!listed) {
      records.push({ recordKey: card.uid, cardinality: 'all', source, selector: null, windows: [], presentation: presentationPayload() });
      recordSources.push(card.uid);
      drawnIdentities.push(card.uid);
      return;
    }
    drawnHere.forEach((entry) => {
      // A grid or batch record keeps the range a CLI or Python Session gave it (PD-OI-044 scenario revision 5).
      const range = circularRecordRange(drawing.form.circular_record_ranges, recordSet.recordSelectors, entry);
      records.push({
        recordKey: entry.identity, cardinality: 'exactly_one', source, selector: cliRecordSelector(entry, listed.length),
        windows: recordRangeWindows(range), presentation: presentationPayload()
      });
      recordSources.push(card.uid);
      drawnIdentities.push(entry.identity);
    });
  });
  return {
    records, recordSources, drawnIdentities, listedIdentities,
    // An unread card offers its records named, else its file as one.
    presentedCount: recordSet.presentedCount + unread.reduce((count, card) => count
      + (recordsNamed.find(({ uid }) => uid === card.uid)?.named.length ?? 1), 0)
  };
};

/**
 * The records the next Generate's request names for a drawing (its keys,
 * cardinalities, selectors, and regions), before the request is built: the
 * record plan of `buildCanonicalRenderRequest`, whose descriptors hold no
 * bytes. A Generate matches them with the committed request's records by
 * identity before it projects the per-feature rows (`recordKeyMoves`). A
 * Linear ALL card of several records keeps its one record here, whose features
 * have the keys `<uid>:<k>` Python resolves it to. Null when the drafts name no complete request (Generate then reports why).
 * @param {{ drawing: RequestDrawing, filesData: RequestFilesData }} input
 * @returns {RequestDraftRecord[] | null}
 */
export const requestRecordPlan = ({ drawing, filesData }) => {
  try {
    return buildRecords({ drawing, filesData, resources: createResourceBuilder({ encode: false }) }).records;
  } catch {
    return null;
  }
};

// The label rendering a Generate draws (OV-159): Auto while the mode shows no
// labels or a Linear label sits above its feature. The draft keeps the
// choice, so the control shows it again where it applies (R7).
/**
 * @param {Record<string, any>} form
 * @param {Record<string, any>} adv
 * @param {boolean} circular
 * @param {string | null} linearLabelPlacement
 */
const effectiveLabelRendering = (form, adv, circular, linearLabelPlacement) => {
  const labelsMode = circular
    ? String((typeof form.labels_mode === 'string'
      ? form.labels_mode
      : (form.allow_inner_labels ? 'both' : (form.show_labels ? 'out' : 'none'))) || 'none').trim().toLowerCase()
    : String(form.show_labels_linear || 'none');
  if (labelsMode === 'none' || linearLabelPlacement === 'above_feature') return 'auto';
  const normalized = String(adv.label_rendering || '').trim().toLowerCase();
  return ['embedded_only', 'external_only'].includes(normalized) ? normalized : 'auto';
};

// R7: a config leaf is projected literally; Python validates its domain.
/** @param {string} configPath @param {unknown} value */
const configLeaf = (configPath, value) => projectOptionalNumber(value, { configPath });
/**
 * A fixed identity scale is sent as the two numbers in the draft; no scale is
 * left unstated. Anything else is refused with the leaf's path (R7); Python
 * judges the range and the order.
 * @param {string} configPath @param {unknown} value @returns {[number, number] | null}
 */
const identityScaleLeaf = (configPath, value) => {
  if (value === null || value === undefined) return null;
  const ends = Array.isArray(value) && value.length === 2 ? value.map((end) => configLeaf(configPath, end)) : [];
  if (ends.length !== 2 || typeof ends[0] !== 'number' || typeof ends[1] !== 'number') {
    throw diagnosticError('INPUT_INVALID', { configPath, reason: 'FINITE' });
  }
  return [ends[0], ends[1]];
};
// A shared length leaf is sent as its `.short` and `.long` overrides, and
// blank sends neither.
/** @param {string} path @param {unknown} value @returns {Record<string, number>} */
const sharedLengthOverrides = (path, value) => {
  const projected = configLeaf(`${path}.short`, value);
  return typeof projected === 'number' ? { [`${path}.short`]: projected, [`${path}.long`]: projected } : {};
};

// G1 request fields (PD-OI-103), each projected by one function that Generate
// and the live apply of its `SETTING_APPLICATION` row both call (R3, no twin).
/** @param {Record<string, unknown>} form @param {string} mode */
const requestLegendPosition = (form, mode) => legendPositionOfMode(form.legend, mode)
  ?? WEB_UX_PROFILE[mode === 'linear' ? 'linear' : 'circular'].legend;
/** @param {Record<string, unknown>} adv @param {string} mode */
const requestPlotTitlePosition = (adv, mode) => String(adv.plot_title_position || (mode === 'linear' ? 'bottom' : 'none'));
/** @param {Record<string, unknown>} form */
const requestPlotTitle = (form) => String(form.plot_title || '').trim() || null;
/** @param {Record<string, unknown>} form */
const requestKeepDefinitionLeftAligned = (form) => Boolean(form.keep_definition_left_aligned);
/**
 * What a committed request draws for Lock Definition Column: its override,
 * else the resolved `config` a CLI or API Session carries (Python applies
 * overrides over it), else OFF (config.toml).
 * @param {CanonicalRenderRequest} request
 * @returns {boolean}
 */
const effectiveKeepDefinitionLeftAligned = (request) => {
  const override = request.diagramOptions.configOverrides?.[CONFIG_OVERRIDE_PATHS.keepDefinitionLeftAligned];
  if (typeof override === 'boolean') return override;
  const config = /** @type {{ canvas?: { linear?: { keep_definition_left_aligned?: unknown } } } | undefined} */ (
    request.diagramOptions.config
  );
  return config?.canvas?.linear?.keep_definition_left_aligned === true;
};
/** @param {Record<string, unknown>} adv */
const requestPlotTitleFontSize = (adv) => projectOptionalNumber(adv.plot_title_font_size, { field: 'plot_title_font_size' });
// G2 request fields (PD-OI-103 rev 2, PD-OI-059 rev 3), each owned by one
// function that Generate and the live apply of its row both call (R3).
/** @param {Record<string, unknown>} form */
const requestSpecies = (form) => String(form.species || '').trim() || null;
/** @param {Record<string, unknown>} adv */
const requestWindow = (adv) => projectOptionalNumber(adv.window_size, { field: 'window' });
/** @param {Record<string, unknown>} adv */
const requestCenterReservedRadius = (adv) => projectOptionalNumber(adv.center_reserved_radius, { field: 'center_reserved_radius' });
/**
 * The Linear Match height override: null for Auto (no override). Throws for a
 * value Generate refuses.
 * @param {Record<string, unknown>} adv
 * @returns {number | null}
 */
const requestComparisonHeight = (adv) => {
  const height = classifyOptionalPositiveNumber(adv.comparison_height);
  if (height.status === 'invalid') throw diagnosticError('INPUT_INVALID', { field: 'match_height', reason: 'POSITIVE_OR_AUTO' });
  return height.status === 'auto' ? null : height.value;
};
/**
 * The Linear definition row styles as config overrides: each of the 15
 * leaves (five rows, three fields), null where the row does not set it.
 * The draft holds what the row inputs store (the Size input stores its text);
 * each font size is the number `requireDefinitionLineFontSizes` reads, for
 * Generate and the live apply alike, and a font size the engine refuses fails
 * here (PD-OI-081, OV-1270, OV-2244). Weight and Color go as stored: a lifted
 * legacy request keeps its `normal` weight (legacy-request-load record).
 * @param {Record<string, unknown>} adv
 * @returns {Record<string, unknown>}
 */
const linearDefinitionStyleOverrides = (adv) => {
  const stored = adv.linear_definition_line_styles;
  const sizes = requireDefinitionLineFontSizes(stored);
  return Object.fromEntries(DEFINITION_LINE_STYLE_KINDS.flatMap((kind) => {
    const style = isPlainObject(stored) ? stored[kind] : undefined;
    const fields = isPlainObject(style) ? style : {};
    return LINEAR_DEFINITION_STYLE_FIELDS.map((field) => [
      `${LINEAR_DEFINITION_STYLE_PATHS[kind]}.${field}`,
      field === 'font_size' ? sizes[kind].font_size : fields[field] ?? null
    ]);
  }));
};
/**
 * The Circular multi-record canvas layout, field by field. The draft keys each
 * record's row by its identity; the request names the drawn records by their
 * position among them, `#k` (`drawnIdentities`: the identity of each drawn
 * record in drawing order, `circularRequestIdentities`), so an OFF record has
 * no token and returns to its row when it is ON again. Blank is the documented
 * default (Python's); any number is sent literally.
 * @type {Readonly<{ [K in keyof CanonicalCircularLayout]:
 *   (adv: Record<string, unknown>, drawnIdentities: readonly string[]) => CanonicalCircularLayout[K] }>}
 */
const CIRCULAR_MULTI_RECORD_LAYOUT = Object.freeze({
  multiRecordSizeMode: (adv) => requireCurrentCircularMultiRecordSizeMode(adv.multi_record_size_mode),
  multiRecordMinRadiusRatio: (adv) => projectOptionalNumber(adv.multi_record_min_radius_ratio, { field: 'multi_record_min_radius_ratio' }) ?? 0.55,
  multiRecordColumnGapRatio: (adv) => projectOptionalNumber(adv.multi_record_column_gap_ratio, { field: 'multi_record_column_gap_ratio' }) ?? 0.10,
  multiRecordRowGapRatio: (adv) => projectOptionalNumber(adv.multi_record_row_gap_ratio, { field: 'multi_record_row_gap_ratio' }) ?? 0.05,
  multiRecordPositions: (adv, drawnIdentities) => {
    /** @param {string} identity */
    const drawnPosition = (identity) => {
      const position = drawnIdentities.indexOf(identity);
      return position < 0 ? '' : `#${position + 1}`;
    };
    const positions = Array.isArray(adv.multi_record_positions)
      ? adv.multi_record_positions
          .flatMap((/** @type {{ selector?: unknown, row?: unknown } | null} */ entry) => {
            const selector = drawnPosition(String(entry?.selector || '').trim());
            const row = Number(entry?.row);
            return selector && Number.isInteger(row) && row > 0 ? [`${selector}@${row}`] : [];
          })
      : [];
    return positions.length > 0 ? positions : null;
  }
});
// OV-1072: the identity of each record a committed Circular request draws, for
// the live layout projector and the kept Depth parts: a committed request names
// its records resolved, each by its key, which is its identity (`<uid>:<k>` or
// `<uid>`).
/** @param {readonly { recordKey: string }[]} records @returns {string[]} */
const circularRequestIdentities = (records) => records.map((record) => String(record.recordKey));

/**
 * One write of a live setting: the path in the render request and its value;
 * `undefined` leaves the key out, as Generate leaves out a blank config
 * override. A path that starts with `webFiles` names the committed Session's
 * Web file record instead (`LIVE_WEB_FILES_ROOT`, F-2); a request has no
 * such key. A write replaces a whole array, never one of its items (F-1).
 * @typedef {[readonly string[], unknown]} LiveSettingWrite
 */
const LIVE_WEB_FILES_ROOT = 'webFiles';
// The committed Session's roots beside the request that a write may name: its
// Web file record, its resources, and the kept track parts of its request.
const LIVE_SESSION_ROOTS = new Set([LIVE_WEB_FILES_ROOT, 'resources', 'keptTrackParts']);
/**
 * A drawing's Circular Depth files as a live projector reads them
 * (`DrawingInputFiles.c_depth`, services/drawing/inputs.js): one record's
 * series, or a record-major matrix, of `InputFileRef`s.
 * @typedef {InputFileRef | (InputFileRef | null)[] | (InputFileRef | null)[][] | null} LiveSettingCircularDepth
 */
/**
 * A drawing's Linear card as a live projector reads it (`LinearSeq`,
 * services/drawing/inputs.js): its file fields hold `InputFileRef`s.
 * @typedef {Omit<RequestLinearSeq, 'gb' | 'gff' | 'fasta' | 'depth'>
 *   & { readonly gb?: InputFileRef | null, readonly gff?: InputFileRef | null, readonly fasta?: InputFileRef | null,
 *     readonly depth?: DepthFileSlots<InputFileRef> }} LiveSettingCard
 */
/**
 * The draft values a live projector reads, given by its caller (the request
 * owner never reads `state`): the Linear cards (each with its Depth files),
 * the Circular Depth files (`files.c_depth`) and the identities of the Circular
 * records read, in drawing order (the rows of a Depth matrix), of the drawing it
 * projects, never another drawing's, and the project's file store reader
 * (`state.inputFiles.fileOf`) that gives the File a ref binds (OV-2205).
 * @typedef {{ readonly linearSeqs: readonly LiveSettingCard[], readonly circularDepth: LiveSettingCircularDepth,
 *   readonly circularIdentities: readonly string[], readonly fileOf: InputFileStore['fileOf'] }} LiveSettingInputs
 */
/**
 * The live projector inputs of `drawing`: its own Linear cards and Circular
 * Depth files, read through the project's file store (`fileOf`). Every caller
 * builds them here.
 * @param {{ readonly linearSeqs: readonly LiveSettingCard[], readonly files: { readonly c_depth: LiveSettingCircularDepth },
 *   readonly circularRecordList: { readonly value: readonly { readonly identity?: unknown }[] } }} drawing
 * @param {InputFileStore['fileOf']} fileOf
 * @returns {LiveSettingInputs}
 */
export const liveSettingInputsOf = (drawing, fileOf) => ({
  linearSeqs: drawing.linearSeqs, circularDepth: drawing.files.c_depth ?? null,
  circularIdentities: drawing.circularRecordList.value.map((entry) => String(entry.identity ?? '')), fileOf
});
/**
 * The committed Session's resources, which name the files each committed
 * record was drawn from.
 * @typedef {Readonly<Record<string, unknown>> | null | undefined} LiveSettingResources
 */
/**
 * The identity of one item whose live value a setting note states: an
 * annotation item by its set and item id, a Linear row by its slot id.
 * @typedef {{ readonly setId: string, readonly itemId: string } | { readonly slotId: string }} LiveSettingItem
 */
/**
 * The annotation sets a Sequence search step added (`ids`), which its commit, Undo and Redo draw at once
 * (`searchSetIdsOfStep` in services/sequence-search.js; the other set changes wait for Generate), and how their rows
 * name their records in the committed request (`recordSelector`, by binding key).
 * @typedef {{ readonly ids: readonly string[], readonly recordSelector: SearchRecordSelector }} LiveSearchSets
 */
/**
 * @typedef {{ inputs: LiveSettingInputs, webFiles: Readonly<Record<string, unknown>>, resources: LiveSettingResources, undoneHides?: ReadonlySet<UndoneTrackHide>, searchSets?: LiveSearchSets }} LiveSettingContext
 * @typedef {(drawing: RequestDrawing, request: CanonicalRenderRequest, context: LiveSettingContext) => LiveSettingWrite[]} LiveSettingProjector
 */
/**
 * A search row as the live draw sends it: its record named among the committed request's records by its binding key
 * (the key the record select writes), not by the draft's selector, which names a record of the draft's records and is
 * resolved by Generate (review r2 B1); none when that request draws no record of the key, as a Generate draws no row
 * of an OFF record. A row with no binding (its record had no settings owner) keeps the selector the search wrote, the
 * shown Result's.
 * @template {{ target: { kind: string }, metadata?: Record<string, unknown> | null }} T
 * @param {T} item
 * @param {SearchRecordSelector} recordSelector
 * @returns {T[]}
 */
const committedSearchRow = (item, recordSelector) => {
  const key = String(item.metadata?.[ANNOTATION_RECORD_BINDING_KEY] ?? '').trim();
  if (!key || item.target.kind === 'featureIdentity') return [item];
  const record = recordSelector(key);
  return record ? [{ ...item, target: { ...item.target, record } }] : [];
};
/** @param {string} path @param {unknown} value @returns {LiveSettingWrite[]} */
const configWrites = (path, value) => {
  const overrides = sharedLengthOverrides(path, value);
  return [`${path}.short`, `${path}.long`].map((key) => [['diagramOptions', 'configOverrides', key], overrides[key]]);
};
/** @param {string} key @param {unknown} value @returns {LiveSettingWrite} */
const configWrite = (key, value) => [['diagramOptions', 'configOverrides', key], value ?? undefined];

/**
 * Whether a draft card still draws a committed record: the card's Files
 * (`fileOf` of its refs) name the record's source (`recordSourceOwnedBy`, by
 * payload identity; a replaced File does not, whatever its definition says),
 * and the card's Generate selects the same record: the record under the
 * card's key the record the card names (`cardNamesRequestRecord`), a split
 * member (F-18) none. A changed selection applies on Generate (G3), and the
 * card's definition follows it.
 * @param {LiveSettingCard} seq @param {string} cardKey @param {CanonicalRecord} record
 * @param {LiveSettingResources} resources @param {LiveSettingInputs['fileOf']} fileOf
 */
const cardDrawsRecord = (seq, cardKey, record, resources, fileOf) => {
  const { source } = record;
  const { primaryFile, pairedFile } = inputSourceFiles(inputTypeOfSourceKind(source.kind), seq);
  const drawn = recordSourceOwnedBy(resources, source.kind, fileOf(primaryFile), pairedFile === null ? null : fileOf(pairedFile));
  return drawn !== null && drawn.kind === source.kind
    && recordSourceResourceIds(drawn).join('\n') === recordSourceResourceIds(source).join('\n')
    && (record.recordKey === cardKey ? cardNamesRequestRecord(seq, record) : linearCardNamedSelector(seq) === null);
};
/**
 * The draft card index of each committed Linear record: the card whose
 * Generate key is the record's key or expands to it (a split member, F-18).
 * Null when a committed record has no card, the cards were moved, or a card
 * no longer draws the record (`cardDrawsRecord`: a replaced File or another
 * selected record): then the record names wait for Generate.
 * @param {CanonicalRenderRequest} request @param {LiveSettingInputs} inputs
 * @param {LiveSettingResources} resources
 * @returns {number[] | null}
 */
export const linearRecordCardIndexes = (request, inputs, resources) => {
  const cards = inputs.linearSeqs.map((seq, index) => linearSeqRecordKey(seq, index));
  const indexes = request.records.map(({ recordKey }) => cards.findIndex((key) => cardHoldsRecordKey(key, recordKey)));
  return indexes.every((index, position) => index >= 0 && (position === 0 || index >= indexes[position - 1])
    && cardDrawsRecord(inputs.linearSeqs[index], cards[index], request.records[position], resources, inputs.fileOf))
    ? indexes : null;
};
/**
 * The committed `webFiles.linearRecordMetadata`, when it has one entry per
 * request record (Generate's), else null.
 * @param {CanonicalRenderRequest} request @param {Readonly<Record<string, unknown>>} webFiles
 * @returns {LinearRecordMetadataEntry[] | null}
 */
const linearRecordMetadataOf = (request, webFiles) => {
  const entries = webFiles?.linearRecordMetadata;
  return Array.isArray(entries) && entries.length === request.records.length ? entries : null;
};

const ANNOTATION_SETS_REQUEST_PATH = 'diagramOptions.annotations.sets';
const LINEAR_TRACK_SLOTS_REQUEST_PATH = 'diagramOptions.tracks.linearTrackSlots';
/**
 * Whether the draft Fill and Stroke color of a committed annotation item draw
 * live: not while the item or its set has a Legend label, which draws the
 * colors in a Legend row, a change the live-settings measurement of
 * PD-OI-103 did not cover (O-8). A sequence search's set
 * (`keepHighlightOverlay`) is drawn live whatever its Legend labels: every row
 * has one, and its colours apply at once (PD-OI-117). The rerender draws its
 * Legend rows from the same colours, and a Legend color edit stays on its row
 * as after Generate. An item the committed request lacks waits (its targets
 * and the omitted record keys stay committed, F-11).
 * @param {{ legendLabel?: string | null, keepHighlightOverlay?: boolean }} set @param {{ legendLabel?: string | null }} item
 */
const annotationItemColorsLive = (set, item) => set.keepHighlightOverlay === true || (!set.legendLabel && !item.legendLabel);
/**
 * Whether the draft Height of a committed Linear row draws live: not for a
 * row a Python request states as a spec string, a features row, which
 * reserves the record layout, or a Depth row, whose Height also writes the
 * Depth track height (F-15).
 * @param {string | CanonicalLinearTrackSlot} slot @returns {slot is CanonicalLinearTrackSlot}
 */
const linearSlotHeightLive = (slot) => typeof slot !== 'string' && slot.renderer !== 'features' && slot.renderer !== 'depth';
/**
 * Whether the committed request draws the live value of one item: the
 * committed set and item of that id whose colors are live, or the committed
 * row of that slot id whose Height is live. Any other path or item applies
 * as its path does.
 * @param {CanonicalRenderRequest} request @param {string} requestPath @param {LiveSettingItem} item
 */
const liveSettingItemApplies = (request, requestPath, item) => {
  if (requestPath === ANNOTATION_SETS_REQUEST_PATH && 'setId' in item) {
    const set = request.diagramOptions.annotations?.sets?.find((candidate) => candidate.id === item.setId);
    const committed = set?.annotations.find((candidate) => candidate.id === item.itemId);
    return Boolean(set && committed && annotationItemColorsLive(set, committed));
  }
  if (requestPath === LINEAR_TRACK_SLOTS_REQUEST_PATH && 'slotId' in item) {
    const slots = request.diagramOptions.tracks?.linearTrackSlots;
    return Array.isArray(slots) && slots.some((slot) => linearSlotHeightLive(slot) && slot.id === item.slotId);
  }
  return true;
};

// The GT set (PD-OI-104 rev 5, D-199..D-202, D-207): the GC content, GC skew
// and Depth toggles, the slot switches that hide or show one of those tracks,
// and Use custom stack. One projection writes the five request keys.
const GT_REQUEST_PATHS = Object.freeze({
  gc: `diagramOptions.configOverrides.${CONFIG_OVERRIDE_PATHS.showGc}`,
  skew: `diagramOptions.configOverrides.${CONFIG_OVERRIDE_PATHS.showSkew}`,
  depth: 'diagramOptions.depthTracks',
  circularSlots: 'diagramOptions.tracks.circularTrackSlots',
  linearSlots: LINEAR_TRACK_SLOTS_REQUEST_PATH
});
/** @type {ReadonlySet<string>} */
const GT_REQUEST_PATH_SET = new Set(Object.values(GT_REQUEST_PATHS));
/**
 * What the track projection writes, by request path, whether it leaves a
 * show pending (a track the draft draws that the kept parts cannot give),
 * the error Generate's check gives the stack it would draw (`refused`:
 * nothing applies; only the writer, `trackPlanApplied`, throws it), and the
 * drawing whose hides it applies (`judged`: the draft, with Use custom stack
 * set back to the drawn switch while that switch waits; null while nothing
 * applies).
 * @typedef {{ readonly writes: Readonly<Record<string, LiveSettingWrite[]>>, readonly complete: boolean,
 *   readonly slots: readonly TrackSlotEntry[] | null, readonly refused: Error | null,
 *   readonly judged: TrackVisibilityDrawing | null }} TrackPlanProjection
 */
/** @type {WeakMap<object, { readonly request: CanonicalRenderRequest, readonly projection: TrackPlanProjection }>} */
const trackPlanProjections = new WeakMap();
/**
 * The Use custom stack switch a committed request shows it was drawn with: a
 * Linear request has slots only with the stack on; a Circular request without
 * slots was drawn with it off. A Circular request with slots does not show it
 * (Circular track widths or radii draw slots with the switch off): null.
 * @param {CanonicalRenderRequest} request @returns {boolean | null}
 */
const requestDrawnStack = (request) => {
  const tracks = request.diagramOptions.tracks;
  if (request.mode === 'linear') return Array.isArray(tracks?.linearTrackSlots);
  return Array.isArray(tracks?.circularTrackSlots) ? null : false;
};
/**
 * The committed Session's own track parts, as a Generate would have kept them
 * without its hidden ones: the parts a live hide after a Load completes.
 * @param {CanonicalRenderRequest} request @param {KeptPlan} plan `committedPlanOf(request)`
 * @param {LiveSettingResources} resources @param {Readonly<Record<string, unknown>>} webFiles
 * @returns {KeptTrackParts}
 */
const committedTrackParts = (request, plan, resources, webFiles) => {
  const depthTracks = request.diagramOptions.depthTracks;
  const ids = Object.keys(resources || {}).filter((id) => /** @type {{ kind?: unknown }} */ ((resources || {})[id])?.kind === 'depth-track-file');
  const names = /** @type {Record<string, string>} */ (webFiles?.resourceOriginalNames || {});
  return {
    drawnStack: requestDrawnStack(request),
    plans: { drawn: plan, other: null },
    depth: Array.isArray(depthTracks) ? {
      depthTracks,
      resources: Object.fromEntries(ids.map((id) => [id, /** @type {RawSessionResourceDescriptor} */ ((resources || {})[id])])),
      originalNames: Object.fromEntries(ids.filter((id) => names[id]).map((id) => [id, names[id]])),
      ...(webFiles?.bindings ? { bindings: /** @type {WebFileBindings} */ (webFiles.bindings) } : {})
    } : null,
    waiting: new Set()
  };
};
/**
 * Whether the draft's Depth sources are those of the kept Depth parts: every
 * draft source, read as Generate reads it, is the File of the kept resource
 * of the same series and record (by payload identity), with as many series.
 * @param {KeptDepth} depth @param {CanonicalRenderRequest} request @param {LiveSettingInputs} inputs
 * @param {LiveSettingResources} resources
 */
const depthSourcesKept = (depth, request, inputs, resources) => {
  /** @type {unknown[][] | null} */
  let rows;
  if (request.mode === 'circular') {
    rows = circularDrawnDepthRows(inputs.circularDepth, inputs.circularIdentities, circularRequestIdentities(request.records));
  } else {
    const cards = linearRecordCardIndexes(request, inputs, resources);
    rows = cards && cards.map((index) => depthFileSlotsFromValue(/** @type {DepthFileSlots} */ (inputs.linearSeqs[index]?.depth)));
  }
  if (!rows) return false;
  const width = Math.max(0, ...rows.map((row) => row.length));
  if (width !== depth.depthTracks.length) return false;
  return depth.depthTracks.every((track, series) => {
    const source = /** @type {unknown} */ (track.source);
    return rows.every((row, record) => {
      const ref = Array.isArray(source) ? source[record] : source;
      const id = ref && typeof ref === 'object' ? /** @type {{ resourceId?: unknown }} */ (ref).resourceId : null;
      // The draft holds refs of the project's file store; the kept resource owns the File one binds.
      const file = inputs.fileOf(/** @type {InputFileRef | null | undefined} */ (row[series]));
      return file ? resourceIdOwnedBy(depth.resources, file, 'depth-track-file') === id : !id;
    });
  });
};
/**
 * The live track projection (GT-RUNTIME-DELTA rev 2, 1.5): the committed
 * plan, or the kept plan of the draft's Use custom stack switch, filtered by
 * the one hide answer (`drawnTrackHidden`). A track the committed request
 * draws keeps its committed entry (a spec string stays one); one it lacks
 * returns from the kept parts by slot id, between its kept neighbours, while
 * the kept parts can give it (a Depth track while the draft's Depth sources
 * are the kept ones). Kept payloads hold the values of the last Generate, so
 * no pending row value rides along (PD-OI-103 rev 2). A show the parts cannot
 * give waits (`complete` false), and a hide always applies. When the drawn
 * switch is unknown and nothing is kept yet, or the draft's Use custom stack
 * is the other one without a kept plan of it (after a Load), only the hides
 * apply, from what the committed request draws; a show and the switch wait
 * (D-212). The parts such an apply completes give back what a later hide
 * removes (D-214 (e)). A stack Generate's Overlay check refuses is
 * returned as `refused`, with nothing written. Committed
 * slots the slot parser does not read wait whole: nothing is written (the
 * Legend list knows no track of them either, `drawnTracks`).
 * @param {CanonicalRenderRequest} request @param {RequestDrawing} drawing @param {LiveSettingContext} context
 * @returns {TrackPlanProjection}
 */
const projectTrackPlan = (request, drawing, context) => {
  const memo = trackPlanProjections.get(context);
  if (memo && memo.request === request) return memo.projection;
  const projection = trackPlanProjection(request, drawing, context);
  trackPlanProjections.set(context, { request, projection });
  return projection;
};
/** @type {TrackPlanProjection} */
const TRACK_PLAN_WAITS = Object.freeze({
  writes: Object.freeze(Object.fromEntries(Object.values(GT_REQUEST_PATHS).map((path) => [path, []]))),
  complete: false,
  slots: null,
  refused: null,
  judged: null
});
/**
 * The track projection the live apply writes: a refused one throws its
 * error, as Generate of the same draft does.
 * @param {CanonicalRenderRequest} request @param {RequestDrawing} drawing @param {LiveSettingContext} context
 * @returns {TrackPlanProjection}
 */
const trackPlanApplied = (request, drawing, context) => {
  const projection = projectTrackPlan(request, drawing, context);
  if (projection.refused) throw projection.refused;
  return projection;
};
/** @param {CanonicalRenderRequest} request @param {RequestDrawing} drawing @param {LiveSettingContext} context @returns {TrackPlanProjection} */
const trackPlanProjection = (request, drawing, context) => {
  recordStructuralMetric('liveTrackPlanProjectionCount');
  const { inputs, resources, webFiles } = context;
  const circular = request.mode === 'circular';
  const [stackKey, slotsKey, requestSlotsKey, requestAxisKey] = circular
    ? ['circular_track_slots_enabled', 'circular_track_slots', 'circularTrackSlots', 'circularTrackAxisIndex']
    : ['linear_track_slots_enabled', 'linear_track_slots', 'linearTrackSlots', 'linearTrackAxisIndex'];
  const draftStack = Boolean(drawing.adv[stackKey]);
  const kept = keptTrackPartsOf(request);
  const nt = normalizeNt(request.diagramOptions.dinucleotide ?? 'GC');
  /** @type {KeptPlan | null} */
  let committedPlan;
  try {
    committedPlan = committedPlanOf(request);
  } catch {
    committedPlan = null;
  }
  if (!committedPlan) return TRACK_PLAN_WAITS;
  const committedSlots = committedPlan.slots;
  const committedIds = new Set((committedSlots || []).map((slot) => slot.id));
  const committedDepth = Array.isArray(request.diagramOptions.depthTracks);
  let complete = true;
  // 1. The base plan: the plan of the switch the request was drawn with, or
  // the plan of the other one. The drawn switch is the kept parts' or what
  // the request shows (`requestDrawnStack`), never read from the draft. The
  // plan of the other switch is the kept one; for a Linear request drawn with
  // the stack, the plan without it needs no kept parts: no slots (D-214 C').
  // When the switch is unknown and nothing is kept yet (the first apply after
  // a Load of a Circular request with slots), only hides apply: each track
  // the draft hides leaves what the committed request draws, and a show
  // waits (D-212). The parts that apply completes (the loaded plan) give back
  // by slot id what a later live hide removes (D-199 (ii), D-214 (e)).
  const drawnStack = kept ? kept.drawnStack : requestDrawnStack(request);
  const otherPlan = kept?.plans.other ?? (drawnStack === true && !circular ? NO_TRACK_SLOTS_PLAN : null);
  // Use custom stack set the other way cannot apply alone without a plan of
  // that switch, or while the draft's Region Annotation sets are not the
  // committed ones (the plan places the draft's sets, Generate-only values):
  // it waits whole, with every hide or show it brings, and the rest applies
  // as the drawn switch would draw it (D-214 (f)).
  // While the drawn switch is unknown, a switch changed from the one Load
  // recorded (`loadedStackSwitches`) waits whole too, judged as loaded (D-214 B).
  const loadedStack = drawnStack === null ? loadedStackSwitches.get(toRaw(request)) ?? null : null;
  const switchWaits = drawnStack !== null
    ? drawnStack !== draftStack && (!otherPlan || !sameAnnotationSetIds(drawing.annotationSets, request))
    : loadedStack !== null && loadedStack !== draftStack;
  const stackOn = switchWaits ? Boolean(drawnStack ?? loadedStack) : draftStack;
  const judged = { form: drawing.form, adv: switchWaits ? { ...drawing.adv, [stackKey]: stackOn } : drawing.adv };
  const other = drawnStack !== null && drawnStack !== stackOn;
  const hidesOnly = drawnStack === null && !kept;
  const baseIsOther = other;
  const base = hidesOnly ? committedPlan : baseIsOther ? /** @type {KeptPlan} */ (otherPlan) : kept ? kept.plans.drawn : committedPlan;
  if (hidesOnly || switchWaits) complete = false;
  const depthShowable = !hidesOnly && Boolean(kept?.depth && depthSourcesKept(kept.depth, request, inputs, resources));
  /** @param {'content' | 'skew' | 'depth'} kind @param {string | null} slotId @param {string | null} slotNt */
  const hidden = (kind, slotId, slotNt) => drawnTrackHidden({ slotId, kind, nt: slotNt }, request, judged);
  const waiting = new Set(kept?.waiting || []);
  const draftRows = /** @type {readonly unknown[]} */ (stackOn && Array.isArray(drawing.adv[slotsKey]) ? drawing.adv[slotsKey] : []);
  /** @param {string} id The draft row that draws this slot, by id; -1 when none does. */
  const drawnDraftRow = (id) => draftRows.findIndex((row) => trackSlotRowEnabled(row) && String(/** @type {{ id?: unknown }} */ (row).id) === id);
  /** @type {Set<OverlayCheckRow>} */
  const returning = new Set();
  /** @type {TrackSlotEntry[] | null} */
  let slots = null;
  /** @type {number | null} */
  let axis = null;
  let depthPresent = false;
  if (base.slots) {
    /** @type {KeptSlot[]} */
    const present = [];
    for (const kept_ of base.slots) {
      const kind = trackKindOf(kept_.renderer);
      const inCommitted = committedIds.has(kept_.id) && !baseIsOther;
      const committedSlot = inCommitted ? (committedSlots || []).find((slot) => slot.id === kept_.id) : undefined;
      // A features, ticks, spacer or Overlay row stays as the committed stack
      // has it; a stack the committed request does not draw (Use custom stack
      // turned on again, or the other kept plan) returns whole from the kept
      // parts. A row a live apply took out with the slot it names (the check
      // below) returns from them when the draft draws it again (an Undo of
      // that choice), unless the slot it names stays out.
      if (!kind) {
        if (inCommitted || baseIsOther || !committedSlots) present.push(committedSlot ?? kept_);
        else if (kept && !hidesOnly && (!stackOn || drawnDraftRow(kept_.id) >= 0)) {
          present.push(kept_);
          returning.add(kept_.read);
        }
        continue;
      }
      const slotNt = kind === 'depth' ? null : normalizeNt(kept_.nt, nt);
      if (hidden(kind, kept_.id, slotNt)) {
        if (circular && kind !== 'depth' && inCommitted && circularTrackSlotHiddenBySuppressForm(
          { renderer: kept_.renderer, params: { nt: slotNt } }, drawing.form, nt)) waiting.add(kept_.id);
        continue;
      }
      if (kind !== 'depth' && context.undoneHides?.has(kind)) waiting.delete(kept_.id);
      if (committedSlot) present.push(committedSlot);
      else if (kept && !hidesOnly && !waiting.has(kept_.id) && (kind !== 'depth' || depthShowable)) present.push(kept_);
      else complete = false;
    }
    // A GC, skew or Depth row the draft draws that the base lacks waits.
    const baseIds = new Set(base.slots.map((slot) => slot.id));
    if (stackOn) {
      const rows = Array.isArray(drawing.adv[slotsKey]) ? drawing.adv[slotsKey] : [];
      if (/** @type {readonly ({ id?: unknown, renderer?: unknown } | null)[]} */ (rows).some((row) => row && trackSlotRowEnabled(row)
        && trackKindOf(row.renderer) && !baseIds.has(String(row.id)))) complete = false;
    } else if (circular) {
      for (const kind of /** @type {const} */ (['content', 'skew'])) {
        if (!hidden(kind, null, nt) && !present.some((slot) => trackKindOf(slot.renderer) === kind)) complete = false;
      }
      if (draftDrawsDepth('circular', judged) && !present.some((slot) => slot.renderer === 'depth')) complete = false;
    }
    if ([...committedIds].some((id) => !baseIds.has(id)) && !baseIsOther) complete = false;
    // Generate's Overlay check (`overlayReferenceIssues`) reads the stack the
    // apply draws. A row it refuses names a track slot the apply leaves out
    // (an Overlay row's anchor or Extend to slot): it leaves with it while
    // the draft does not draw that row either (`trackSlotRowEnabled`), and
    // one the draft draws refuses the apply with the issue Generate gives
    // that draft row.
    const issues = overlayReferenceIssues(present.map((slot) => slot.read), request.mode, (read) => drawnDraftRow(String(read.id)));
    const refused = issues.filter(({ issue, row }) => issue.rowIndex >= 0 && !returning.has(row)).map(({ issue }) => issue);
    if (refused.length > 0) return { ...TRACK_PLAN_WAITS, refused: new CustomTrackPlanValidationError(refused) };
    const leaving = new Set(issues.map(({ row }) => row));
    present.splice(0, present.length, ...present.filter((slot) => !leaving.has(slot.read)));
    slots = present.map((slot) => slot.payload);
    const presentIds = new Set(present.map((slot) => slot.id));
    // A null Axis index (a Python-written request) stays null: each slot keeps its own side.
    axis = base.axisNull ? null : emittedCustomTrackAxisIndex(base.slots.map((slot) => ({ enabled: presentIds.has(slot.id) })),
      base.slots.filter((slot) => slot.before).length);
    depthPresent = present.some((slot) => slot.renderer === 'depth');
  } else {
    const draws = !hidden('depth', null, null);
    depthPresent = draws && (committedDepth || depthShowable);
    if (draws && !depthPresent) complete = false;
  }
  // 2. The Depth parts.
  /** @type {LiveSettingWrite[]} */
  const depthWrites = [];
  const committedResources = /** @type {Readonly<Record<string, { kind?: unknown }>>} */ (resources || {});
  const names = /** @type {Record<string, string>} */ ({ ...(/** @type {Record<string, unknown>} */ (webFiles?.resourceOriginalNames) || {}) });
  if (depthPresent && !committedDepth && kept?.depth) {
    depthWrites.push([['diagramOptions', 'depthTracks'], kept.depth.depthTracks]);
    Object.entries(kept.depth.resources).forEach(([id, descriptor]) => depthWrites.push([[LIVE_RESOURCES_ROOT, id], descriptor]));
    Object.assign(names, kept.depth.originalNames);
    depthWrites.push([[LIVE_WEB_FILES_ROOT, 'resourceOriginalNames'], names]);
    if (kept.depth.bindings) depthWrites.push([[LIVE_WEB_FILES_ROOT, 'bindings'], kept.depth.bindings]);
  } else if (!depthPresent && committedDepth) {
    depthWrites.push([['diagramOptions', 'depthTracks'], undefined]);
    const dropped = Object.keys(committedResources).filter((id) => committedResources[id]?.kind === 'depth-track-file');
    dropped.forEach((id) => {
      depthWrites.push([[LIVE_RESOURCES_ROOT, id], undefined]);
      delete names[id];
    });
    depthWrites.push([[LIVE_WEB_FILES_ROOT, 'resourceOriginalNames'], Object.keys(names).length > 0 ? names : undefined]);
    // A Session's Web input inventory names those files too; the candidate's binding check reads it.
    const bindings = /** @type {WebFileBindings | undefined} */ (webFiles?.bindings);
    if (bindings) depthWrites.push([[LIVE_WEB_FILES_ROOT, 'bindings'], webFileBindingsWithoutDepth(bindings, new Set(dropped))]);
  }
  // A request without a flag (a CLI Session without overrides) draws the
  // mode's track default, as Load reads it; a flag equal to it creates nothing.
  const committedOverrides = /** @type {Record<string, unknown>} */ (request.diagramOptions.configOverrides || {});
  const defaults = trackDefaultsForMode(request.mode);
  /** @type {Record<string, boolean>} */
  const drawnFlags = {
    [CONFIG_OVERRIDE_PATHS.showGc]: defaults.gc, [CONFIG_OVERRIDE_PATHS.showSkew]: defaults.skew,
    [CONFIG_OVERRIDE_PATHS.showDepth]: committedDepth
  };
  /** @param {string} key */
  const committedFlag = (key) => (Object.hasOwn(committedOverrides, key) ? Boolean(committedOverrides[key]) : drawnFlags[key]);
  // Only hides, or a switch that waits: a GC or skew flag turns off for a default track the draft hides, and stays otherwise.
  const flags = hidesOnly || switchWaits ? {
    [CONFIG_OVERRIDE_PATHS.showGc]: committedFlag(CONFIG_OVERRIDE_PATHS.showGc) && !hidden('content', null, nt),
    [CONFIG_OVERRIDE_PATHS.showSkew]: committedFlag(CONFIG_OVERRIDE_PATHS.showSkew) && !hidden('skew', null, nt),
    [CONFIG_OVERRIDE_PATHS.showDepth]: depthPresent
  } : trackFlagOverrides(drawing.form, circular, depthPresent);
  /** @param {string} key @returns {LiveSettingWrite[]} */
  const flagWrite = (key) => (!Object.hasOwn(committedOverrides, key) && flags[key] === drawnFlags[key]
    ? [] : [configWrite(key, flags[key])]);
  // 3. The kept parts after this apply: completed after a Load, with the rows a live suppress removed.
  const keptAfter = !kept ? { ...committedTrackParts(request, committedPlan, resources, webFiles), waiting }
    : waiting.size !== kept.waiting.size || [...waiting].some((id) => !kept.waiting.has(id)) ? { ...kept, waiting } : kept;
  /** @type {LiveSettingWrite[]} */
  const slotWrites = [
    [['diagramOptions', 'tracks', requestSlotsKey], slots],
    [['diagramOptions', 'tracks', requestAxisKey], axis]
  ];
  return {
    writes: {
      [GT_REQUEST_PATHS.gc]: flagWrite(CONFIG_OVERRIDE_PATHS.showGc),
      [GT_REQUEST_PATHS.skew]: flagWrite(CONFIG_OVERRIDE_PATHS.showSkew),
      [GT_REQUEST_PATHS.depth]: [
        ...flagWrite(CONFIG_OVERRIDE_PATHS.showDepth),
        ...depthWrites,
        [[KEPT_TRACK_PARTS_ROOT], keptAfter]
      ],
      [GT_REQUEST_PATHS[circular ? 'circularSlots' : 'linearSlots']]: slotWrites
    },
    complete,
    slots,
    refused: null,
    judged
  };
};
/** One circle's settings in a request layout (`oneCircleRequestLayout`). */
const ONE_CIRCLE_FIELDS = /** @type {const} */ (['oneCircleGapDegrees', 'oneCircleMinLength', 'oneCircleRecordBand']);
/**
 * The projector of each request path a live `SETTING_APPLICATION` row names
 * (services/setting-application.js). Context a value depends on (the mode,
 * the grouping, the drawn records) is the committed request's, never the
 * draft's (`liveSettingApplies`). A projector writes only its own fields.
 * @type {Readonly<Record<string, LiveSettingProjector>>}
 */
const LIVE_SETTING_PROJECTORS = Object.freeze({
  'diagramOptions.output.legend': (drawing, request) => [
    [['diagramOptions', 'output', 'legend'], requestLegendPosition(drawing.form, request.mode)]
  ],
  'diagramOptions.output.plotTitlePosition': (drawing, request) => [
    [['diagramOptions', 'output', 'plotTitlePosition'], requestPlotTitlePosition(drawing.adv, request.mode)]
  ],
  'diagramOptions.plotTitle': (drawing) => [[['diagramOptions', 'plotTitle'], requestPlotTitle(drawing.form)]],
  'diagramOptions.plotTitleFontSize': (drawing, request) => [
    [['diagramOptions', 'plotTitleFontSize'], requestPlotTitleFontSize(drawing.adv)],
    ...(request.mode === 'circular'
      ? /** @type {LiveSettingWrite[]} */ ([[['diagramOptions', 'configOverrides', CONFIG_OVERRIDE_PATHS.plotTitleFontSize],
          configLeaf(CONFIG_OVERRIDE_PATHS.plotTitleFontSize, drawing.adv.plot_title_font_size) ?? undefined]])
      : [])
  ],
  // Writes only when the draft differs from what the committed request draws
  // (`effectiveKeepDefinitionLeftAligned`), so a CLI Session that locks and a
  // draft OFF writes false, and a request that already draws OFF stays as is.
  [`diagramOptions.configOverrides.${CONFIG_OVERRIDE_PATHS.keepDefinitionLeftAligned}`]: (drawing, request) => {
    const locked = requestKeepDefinitionLeftAligned(drawing.form);
    return locked !== effectiveKeepDefinitionLeftAligned(request)
      ? [[['diagramOptions', 'configOverrides', CONFIG_OVERRIDE_PATHS.keepDefinitionLeftAligned], locked]]
      : [];
  },
  [`diagramOptions.configOverrides.${SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.legendBoxSize}`]: (drawing) => (
    configWrites(SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.legendBoxSize, drawing.adv.legend_box_size)
  ),
  [`diagramOptions.configOverrides.${SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.legendFontSize}`]: (drawing) => (
    configWrites(SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.legendFontSize, drawing.adv.legend_font_size)
  ),
  ...Object.fromEntries(Object.entries(CIRCULAR_MULTI_RECORD_LAYOUT).map(([field, project]) => [
    `layout.${field}`,
    (/** @type {RequestDrawing} */ drawing, /** @type {CanonicalRenderRequest} */ request) => (
      /** @type {LiveSettingWrite[]} */ ([[['layout', field], project(drawing.adv, circularRequestIdentities(request.records))]])
    )
  ])),
  // One circle's settings, as Generate stores them (`oneCircleRequestLayout`); none while the draft is the grid.
  ...Object.fromEntries(ONE_CIRCLE_FIELDS.map((field) => [
    `layout.${field}`,
    (/** @type {RequestDrawing} */ drawing) => {
      const layout = oneCircleRequestLayout(drawing.adv);
      return /** @type {LiveSettingWrite[]} */ ('recordLayout' in layout ? [[['layout', field], layout[field]]] : []);
    }
  ])),
  // G2 (PD-OI-103 rev 2, PD-OI-059 rev 3). Default font size: the Circular
  // leaf, or the Linear `.short` / `.long` pair.
  'diagramOptions.configOverrides.objects.definition.font_size': (drawing, request) => (request.mode === 'circular'
    ? [configWrite(CONFIG_OVERRIDE_PATHS.circularDefinitionFontSize,
        configLeaf(CONFIG_OVERRIDE_PATHS.circularDefinitionFontSize, drawing.adv.def_font_size))]
    : configWrites(SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.linearDefinitionFontSize, drawing.adv.def_font_size)),
  // A cleared row style is a removal of its leaf.
  'diagramOptions.configOverrides.objects.definition.linear.line_styles': (drawing) => (
    Object.entries(linearDefinitionStyleOverrides(drawing.adv)).map(([key, value]) => configWrite(key, value))
  ),
  'diagramOptions.species': (drawing) => [[['diagramOptions', 'species'], requestSpecies(drawing.form)]],
  'diagramOptions.window': (drawing) => [[['diagramOptions', 'window'], requestWindow(drawing.adv)]],
  // Auto is a removal of the override.
  [`diagramOptions.configOverrides.${CONFIG_OVERRIDE_PATHS.comparisonHeight}`]: (drawing) => [
    configWrite(CONFIG_OVERRIDE_PATHS.comparisonHeight, requestComparisonHeight(drawing.adv))
  ],
  'diagramOptions.tracks.centerReservedRadius': (drawing) => [
    [['diagramOptions', 'tracks', 'centerReservedRadius'], requestCenterReservedRadius(drawing.adv)]
  ],
  // The Fill and Stroke color of each committed item whose colors are live
  // (`annotationItemColorsLive`), matched by set and item id. A draft item
  // without its own style follows the committed set's Default, whose change
  // is not live. The sets a Sequence search step added (`searchSets`, by set
  // id) follow the draft at once, as Generate sends them: present, or gone
  // after its Undo (PD-OI-117); every other set change waits.
  [ANNOTATION_SETS_REQUEST_PATH]: (drawing, request, { searchSets }) => {
    const draftSets = normalizeAnnotationSets(drawing.annotationSets);
    const searched = new Set(searchSets ? searchSets.ids : []);
    const committed = request.diagramOptions.annotations;
    const committedSets = [...(committed?.sets ?? [])].filter((set) => !searched.has(set.id));
    const added = searchSets ? annotationOptionsPayload(draftSets.filter((set) => searched.has(set.id))).sets
      .map((set) => ({ ...set, annotations: set.annotations.flatMap((item) => committedSearchRow(item, searchSets.recordSelector)) })) : [];
    if (committedSets.length === 0 && added.length === 0) {
      return committed ? [[['diagramOptions', 'annotations'], undefined]] : [];
    }
    if (!committed) return [[['diagramOptions', 'annotations'], { sets: added, table: null, tableFile: null }]];
    return [[['diagramOptions', 'annotations', 'sets'], [...committedSets.map((set) => {
      const draftSet = draftSets.find((candidate) => candidate.id === set.id);
      if (!draftSet) return set;
      return { ...set, annotations: set.annotations.map((item) => {
        const draftItem = draftSet.annotations.find((candidate) => candidate.id === item.id);
        if (!draftItem || !annotationItemColorsLive(set, item)) return item;
        const drawn = item.style ?? createDefaultAnnotationStyle(set.defaultStyle);
        const draft = draftItem.style ?? createDefaultAnnotationStyle(set.defaultStyle);
        // A gradient row's two colours are its colours too (receipt `web.sequence-search`); its direction
        // and query positions stay as drawn.
        const gradient = drawn.gradient && draft.gradient
          ? { ...drawn.gradient, startColor: draft.gradient.startColor, endColor: draft.gradient.endColor }
          : null;
        const sameGradient = !gradient || !drawn.gradient
          || (gradient.startColor === drawn.gradient.startColor && gradient.endColor === drawn.gradient.endColor);
        return drawn.fill === draft.fill && drawn.stroke === draft.stroke && sameGradient
          ? item : { ...item, style: { ...drawn, fill: draft.fill, stroke: draft.stroke, ...(gradient ? { gradient } : {}) } };
      }) };
    }), ...added]]];
  },
  // The GT set: one track projection (`trackPlanApplied`), each key its own leaves.
  [GT_REQUEST_PATHS.gc]: (drawing, request, context) => trackPlanApplied(request, drawing, context).writes[GT_REQUEST_PATHS.gc],
  [GT_REQUEST_PATHS.skew]: (drawing, request, context) => trackPlanApplied(request, drawing, context).writes[GT_REQUEST_PATHS.skew],
  [GT_REQUEST_PATHS.depth]: (drawing, request, context) => trackPlanApplied(request, drawing, context).writes[GT_REQUEST_PATHS.depth],
  [GT_REQUEST_PATHS.circularSlots]: (drawing, request, context) => (
    trackPlanApplied(request, drawing, context).writes[GT_REQUEST_PATHS.circularSlots] || []
  ),
  // The Linear rows the track projection keeps, then the Height of each row
  // whose Height is live (`linearSlotHeightLive`), matched by slot id; a new
  // row waits.
  [LINEAR_TRACK_SLOTS_REQUEST_PATH]: (drawing, request, context) => {
    const projection = trackPlanApplied(request, drawing, context);
    const own = projection.writes[LINEAR_TRACK_SLOTS_REQUEST_PATH] || [];
    const { slots } = projection;
    if (!Array.isArray(slots)) return own;
    const draft = Array.isArray(drawing.adv.linear_track_slots) ? drawing.adv.linear_track_slots : [];
    /** @type {Map<string, ReturnType<typeof linearTrackSlotHeightPayload>['height']>} */
    const heights = new Map();
    for (const row of draft) {
      try {
        const { id, height } = linearTrackSlotHeightPayload(row);
        heights.set(id, height);
      } catch {
        throw diagnosticError('INPUT_INVALID', { field: 'height', reason: 'POSITIVE_OR_AUTO' });
      }
    }
    return [[['diagramOptions', 'tracks', 'linearTrackSlots'], slots.map((slot) => (
      linearSlotHeightLive(slot) && heights.has(slot.id) ? { ...slot, height: heights.get(slot.id) ?? null } : slot
    ))], ...own.filter(([path]) => path[path.length - 1] !== 'linearTrackSlots')];
  },
  // Record names write the label fields only: Reverse, the Linear subtitle,
  // the grid rows and the LOSAT genetic code stay committed. A Linear record
  // takes its card's label, each split member too, with the definition
  // fields of its `webFiles` entry (F-2); a Circular single record its Record
  // label and Subtitle.
  records: (drawing, request, { inputs, webFiles, resources }) => {
    if (request.mode === 'circular') {
      const labels = circularRecordLabels(drawing.form);
      return [[['records'], request.records.map((record) => ({ ...record, presentation: { ...record.presentation, ...labels } }))]];
    }
    const indexes = /** @type {number[]} */ (linearRecordCardIndexes(request, inputs, resources));
    const cards = indexes.map((index) => inputs.linearSeqs[index]);
    /** @type {LiveSettingWrite[]} */
    const writes = [[['records'], request.records.map((record, position) => ({
      ...record, presentation: { ...record.presentation, label: linearRecordLabel(cards[position]) }
    }))]];
    const entries = linearRecordMetadataOf(request, webFiles);
    if (entries) {
      writes.push([[LIVE_WEB_FILES_ROOT, 'linearRecordMetadata'], entries.map((entry, position) => linearRecordMetadataEntry(
        entry, linearRecordDefinitionLine(cards[position]), { file: entry.fileSubtitle || '', record: entry.recordSubtitle || '' }
      ))]);
    }
    return writes;
  }
});
/** The request paths that live setting rows may name. */
export const LIVE_SETTING_REQUEST_PATHS = Object.freeze(Object.keys(LIVE_SETTING_PROJECTORS));
const CIRCULAR_GRID_REQUEST_PATHS = new Set(Object.keys(CIRCULAR_MULTI_RECORD_LAYOUT).map((field) => `layout.${field}`));
const ONE_CIRCLE_REQUEST_PATHS = new Set(ONE_CIRCLE_FIELDS.map((field) => `layout.${field}`));
const CANVAS_POSITION_REQUEST_PATHS = new Set(['diagramOptions.output.legend', 'diagramOptions.output.plotTitlePosition']);
const COMPARISON_HEIGHT_REQUEST_PATH = `diagramOptions.configOverrides.${CONFIG_OVERRIDE_PATHS.comparisonHeight}`;
/**
 * The request paths only one mode's request draws.
 * @type {Readonly<Record<string, 'circular' | 'linear'>>}
 */
const LIVE_SETTING_MODES = Object.freeze({
  [`diagramOptions.configOverrides.${CONFIG_OVERRIDE_PATHS.keepDefinitionLeftAligned}`]: 'linear',
  'diagramOptions.configOverrides.objects.definition.linear.line_styles': 'linear',
  [COMPARISON_HEIGHT_REQUEST_PATH]: 'linear',
  [LINEAR_TRACK_SLOTS_REQUEST_PATH]: 'linear',
  [GT_REQUEST_PATHS.circularSlots]: 'circular',
  'diagramOptions.species': 'circular',
  'diagramOptions.tracks.centerReservedRadius': 'circular'
});
/**
 * Whether the committed request can show the drawing's live value of
 * `requestPath`: a path of one mode only that mode's request draws; a
 * Circular multi-record layout field only a committed grid draws; a Circular
 * Legend or Plot Title position only while the draft draws the committed
 * canvas, since each canvas keeps its own positions and a pending
 * Multi-Record Canvas change selects the other canvas's at Generate (OV-1074,
 * OV-1077); Match height only a committed comparison draws (the Web's
 * comparison intent sends the match style, F-10; a Python-written request
 * omits a default style but carries its pairs, and a CLI request's disabled
 * protein pipeline draws none, `drawsNoComparison`); Circular record names only a
 * single record draws (a batch or grid of one draws no record presentation),
 * Linear ones only while the committed records follow the draft cards
 * (`linearRecordCardIndexes`). With an `item`, the value of that one item
 * only (`liveSettingItemApplies`): the projector writes the items it admits.
 * Otherwise the value applies on Generate (PD-OI-103), and the setting note
 * says so (`SettingNote`).
 * @param {CanonicalRenderRequest} request @param {string} requestPath @param {RequestDrawing} drawing
 * @param {LiveSettingInputs} inputs @param {LiveSettingResources} [resources]
 * @param {LiveSettingItem | null} [item]
 */
export const liveSettingApplies = (request, requestPath, drawing, inputs, resources = null, item = null) => {
  if (item && !liveSettingItemApplies(request, requestPath, item)) return false;
  const grid = request.grouping === 'grid';
  const mode = LIVE_SETTING_MODES[requestPath];
  if (mode) {
    if (request.mode !== mode) return false;
    if (requestPath !== COMPARISON_HEIGHT_REQUEST_PATH) return true;
    return Object.hasOwn(request.diagramOptions, 'pairwiseMatchStyle')
      || (request.comparisons.length > 0 && !drawsNoComparison(request.comparisons));
  }
  // The grid's settings apply to a grid Result, one circle's to a one-circle Result (`layout.recordLayout`).
  const oneCircle = request.mode === 'circular' && request.layout?.recordLayout === 'one_circle';
  if (CIRCULAR_GRID_REQUEST_PATHS.has(requestPath)) return grid && !oneCircle;
  if (ONE_CIRCLE_REQUEST_PATHS.has(requestPath)) return oneCircle;
  if (requestPath === 'records') {
    return request.mode === 'circular'
      ? request.grouping === 'single'
      : linearRecordCardIndexes(request, inputs, resources) !== null;
  }
  return !CANVAS_POSITION_REQUEST_PATHS.has(requestPath) || request.mode !== 'circular'
    || Boolean(drawing.form.multi_record_canvas) === grid;
};
/**
 * Whether a Circular canvas change of `drawing` that waits for Generate (a Legend or Plot Title position,
 * `liveSettingApplies`) enters or leaves One circle: the committed request draws one circle, or the draft does.
 * The setting note then names One circle, not Multi-Record Canvas (`settingApplicationNote`).
 * @param {CanonicalRenderRequest} request @param {CircularLayoutDraft} drawing
 */
export const canvasChangeIsOneCircle = (request, drawing) => request.mode === 'circular'
  && (request.layout?.recordLayout === 'one_circle' || drawsOneCircle(drawing));
// The context of the notes read with one inputs object: a note render reads
// every path of its row with the same inputs, so the track projection runs
// once for its five keys.
/** @type {WeakMap<LiveSettingInputs, LiveSettingContext>} */
const noteContexts = new WeakMap();
/** @param {LiveSettingInputs} inputs @param {LiveSettingResources} resources @param {ReadonlySet<UndoneTrackHide>} [undoneHides] @returns {LiveSettingContext} */
const noteContextOf = (inputs, resources, undoneHides) => {
  const memo = noteContexts.get(inputs);
  if (memo && memo.resources === resources && memo.undoneHides === undoneHides) return memo;
  /** @type {LiveSettingContext} */
  const context = { inputs, webFiles: {}, resources, undoneHides };
  noteContexts.set(inputs, context);
  return context;
};
/**
 * The `applies` of a setting note (`settingApplicationNote`): a path of the
 * other mode draws nothing in this Result and waits for nothing, so a row
 * with paths of both modes shows its note by the shown mode's paths alone.
 * The paths of one note render pass one `inputs` object.
 * @param {CanonicalRenderRequest} request @param {string} requestPath @param {RequestDrawing} drawing
 * @param {LiveSettingInputs} inputs @param {LiveSettingResources} [resources]
 * @param {LiveSettingItem | null} [item]
 * @param {ReadonlySet<UndoneTrackHide>} [undoneHides] The hides an Undo took back, as its rerender projects them.
 */
export const liveSettingNoteApplies = (request, requestPath, drawing, inputs, resources = null, item = null, undoneHides = undefined) => {
  const mode = LIVE_SETTING_MODES[requestPath];
  if (Boolean(mode) && request.mode !== mode) return true;
  // A GT key applies while its projection leaves no show pending and is not
  // refused; a Linear row's Height note keeps its own answer (G2).
  if (GT_REQUEST_PATH_SET.has(requestPath) && !item) {
    return projectTrackPlan(request, drawing, noteContextOf(inputs, resources, undoneHides)).complete;
  }
  return liveSettingApplies(request, requestPath, drawing, inputs, resources, item);
};
/**
 * The drawing whose hides the live track apply applies to the committed
 * request (the track projection's `judged`), which the Legend list reads
 * (`hiddenTrackLegendKeys`): the draft, or, while Use custom stack waits, the
 * draft with the drawn switch (D-214 (f)). Null while nothing applies (a
 * refused apply, as Generate refuses the same draft): the Result keeps every
 * track it draws.
 * @param {CanonicalRenderRequest} request @param {RequestDrawing} drawing
 * @param {LiveSettingInputs} inputs @param {LiveSettingResources} [resources]
 * @returns {TrackVisibilityDrawing | null}
 */
export const liveTrackHideDrawing = (request, drawing, inputs, resources = null) => (
  projectTrackPlan(request, drawing, noteContextOf(inputs, resources)).judged
);

/** @param {unknown} root @param {readonly string[]} path */
const valueAtPath = (root, path) => path.reduce(
  (/** @type {unknown} */ node, key) => (isPlainObject(node) && Object.hasOwn(node, key) ? node[key] : undefined), root
);
/**
 * The writes that apply the draft values of `requestPaths` to the committed
 * Session, without those already equal to it. Throws `INPUT_INVALID` for a
 * value Generate would refuse.
 * @param {{ committed: CommittedCanonicalSession, drawing: RequestDrawing, requestPaths: Iterable<string>, inputs: LiveSettingInputs, undoneHides?: ReadonlySet<UndoneTrackHide>, searchSets?: LiveSearchSets }} input
 *   `undoneHides`: the hides an Undo took back (`state.undoneTrackHides`); `searchSets`: the sets a Sequence search step added.
 * @returns {LiveSettingWrite[]}
 */
export const projectLiveSettingWrites = ({ committed, drawing, requestPaths, inputs, undoneHides, searchSets }) => {
  const request = requireCurrentCommittedRequest(committed);
  const webFiles = committed.webFiles || {};
  const { resources } = committed;
  // One context per call: the track projection runs once for its five keys.
  /** @type {LiveSettingContext} */
  const context = { inputs, webFiles, resources, undoneHides, searchSets };
  let trackWrites = 0;
  const writes = [...new Set(requestPaths)].flatMap((requestPath) => {
    const project = LIVE_SETTING_PROJECTORS[requestPath];
    if (!project) throw diagnosticError('INPUT_INVALID', { field: requestPath, reason: 'UNKNOWN_CONFIG_PATH' });
    if (!liveSettingApplies(request, requestPath, drawing, inputs, resources)) return [];
    const own = project(drawing, request, context).filter(([path, value]) => {
      // The resources and the kept track parts go by reference (payload identity).
      if (path[0] === KEPT_TRACK_PARTS_ROOT) return !Object.is(keptTrackPartsOf(request), value);
      if (path[0] === LIVE_RESOURCES_ROOT) return !Object.is(valueAtPath({ resources }, path), value);
      return JSON.stringify(valueAtPath(path[0] === LIVE_WEB_FILES_ROOT ? { webFiles } : request, path)) !== JSON.stringify(value);
    });
    if (GT_REQUEST_PATH_SET.has(requestPath)) trackWrites += own.filter(([path]) => path[0] !== KEPT_TRACK_PARTS_ROOT).length;
    return own;
  });
  // Kept parts alone draw nothing: they ride with a track write.
  return trackWrites > 0 ? writes : writes.filter(([path]) => path[0] !== KEPT_TRACK_PARTS_ROOT);
};
/**
 * Writes live setting values into `root` in place. A request a Session was
 * loaded with may lack, or hold null for, an optional object a write enters
 * (`diagramOptions.configOverrides`): a value creates it, as Generate sends
 * it, and a removal of a key it would hold has nothing to remove. A path
 * through an array or a scalar throws: a live write replaces a whole array
 * (F-1).
 * @param {Record<string, unknown>} root @param {readonly LiveSettingWrite[]} writes
 */
const writeLiveValues = (root, writes) => {
  writes.forEach(([path, value]) => {
    let parent = root;
    for (const key of path.slice(0, -1)) {
      const node = parent[key];
      if (isPlainObject(node)) parent = node;
      else if (node != null) throw diagnosticError('INPUT_INVALID', { field: path.join('.'), reason: 'UNKNOWN_CONFIG_PATH' });
      else if (value === undefined) return;
      else parent = parent[key] = {};
    }
    const key = /** @type {string} */ (path[path.length - 1]);
    if (value === undefined) delete parent[key];
    else parent[key] = cloneCanonicalJsonValue(value);
  });
};
/**
 * Writes the request writes of live setting values into a render request in
 * place; the Web file writes are `applyLiveWebFileWrites`'.
 * @param {object} request
 * @param {readonly LiveSettingWrite[]} writes
 */
export const applyLiveSettingWrites = (request, writes) => writeLiveValues(
  /** @type {Record<string, unknown>} */ (request), writes.filter(([path]) => !LIVE_SESSION_ROOTS.has(path[0]))
);
/**
 * The committed Session's resources with the resource writes of live setting
 * values: set entries by reference, so each keeps its File (`resourceIdOwnedBy`),
 * and removed ones left out; the same object when there are none (H1).
 * @param {Readonly<Record<string, unknown>>} resources
 * @param {readonly LiveSettingWrite[]} writes
 * @returns {Readonly<Record<string, unknown>>}
 */
export const applyLiveResourceWrites = (resources, writes) => {
  const own = writes.filter(([path]) => path[0] === LIVE_RESOURCES_ROOT);
  if (own.length === 0) return resources;
  /** @type {Record<string, unknown>} */
  const next = { ...resources };
  own.forEach(([path, value]) => {
    if (value === undefined) delete next[path[1]];
    else next[path[1]] = value;
  });
  return next;
};
/**
 * The committed Session's Web file record with the Web file writes of live
 * setting values (F-2); the same record when there are none.
 * @param {Readonly<Record<string, unknown>>} webFiles
 * @param {readonly LiveSettingWrite[]} writes
 * @returns {Readonly<Record<string, unknown>>}
 */
export const applyLiveWebFileWrites = (webFiles, writes) => {
  const own = writes.filter(([path]) => path[0] === LIVE_WEB_FILES_ROOT);
  if (own.length === 0) return webFiles;
  const root = { [LIVE_WEB_FILES_ROOT]: cloneJsonData(webFiles || {}) };
  writeLiveValues(root, own);
  return root[LIVE_WEB_FILES_ROOT];
};

/**
 * The track flags a request sends, one owner for Generate and the live track
 * projection: Circular Hide GC Content and Hide GC Skew, Linear Show GC
 * Content and Show GC Skew, and whether the request draws Depth.
 * @param {Record<string, unknown>} form @param {boolean} circular @param {boolean} depthRequested
 * @returns {Record<string, boolean>}
 */
const trackFlagOverrides = (form, circular, depthRequested) => ({
  [CONFIG_OVERRIDE_PATHS.showGc]: circular ? !form.suppress_gc : Boolean(form.show_gc),
  [CONFIG_OVERRIDE_PATHS.showSkew]: circular ? !form.suppress_skew : Boolean(form.show_skew),
  [CONFIG_OVERRIDE_PATHS.showDepth]: Boolean(depthRequested)
});

/**
 * A GC series setting as its reader reads it, or null (not stated) when it reads as an unset one does (Python's
 * default), so a request at the defaults is the one an earlier writer wrote.
 * @template T
 * @param {(value: unknown) => { value: T }} read @param {unknown} value
 * @returns {T | null}
 */
const statedSeriesSetting = (read, value) => {
  const { value: reading } = read(value);
  return reading === read(undefined).value ? null : reading;
};

/**
 * The GC content, GC skew and depth tracks' settings of a request. Each axis label
 * style is always stated: a request without it is an older writer's, which
 * drew numbered ticks (D-24).
 * @param {Record<string, unknown>} adv
 */
const quantitativeTrackOverrides = (adv) => ({
  [CONFIG_OVERRIDE_PATHS.gcContentMode]: adv.gc_content_mode || 'deviation',
  [CONFIG_OVERRIDE_PATHS.gcContentMinPercent]: configLeaf(CONFIG_OVERRIDE_PATHS.gcContentMinPercent, adv.gc_content_min_percent),
  [CONFIG_OVERRIDE_PATHS.gcContentMaxPercent]: configLeaf(CONFIG_OVERRIDE_PATHS.gcContentMaxPercent, adv.gc_content_max_percent),
  [CONFIG_OVERRIDE_PATHS.gcContentShowAxis]: Boolean(adv.gc_content_show_axis),
  [CONFIG_OVERRIDE_PATHS.gcContentShowTicks]: Boolean(adv.gc_content_show_ticks),
  [CONFIG_OVERRIDE_PATHS.gcContentAxisLabels]: readScalarAxisLabels(adv.gc_content_axis_labels).value,
  [CONFIG_OVERRIDE_PATHS.gcContentLargeTickInterval]:
    configLeaf(CONFIG_OVERRIDE_PATHS.gcContentLargeTickInterval, adv.gc_content_tick_interval),
  [CONFIG_OVERRIDE_PATHS.gcContentSmallTickInterval]:
    configLeaf(CONFIG_OVERRIDE_PATHS.gcContentSmallTickInterval, adv.gc_content_small_tick_interval),
  [CONFIG_OVERRIDE_PATHS.gcContentTickFontSize]:
    configLeaf(CONFIG_OVERRIDE_PATHS.gcContentTickFontSize, adv.gc_content_tick_font_size),
  [CONFIG_OVERRIDE_PATHS.gcContentStyle]: statedSeriesSetting(readSeriesStyle, adv.gc_content_style),
  [CONFIG_OVERRIDE_PATHS.gcContentNegativeColor]: statedSeriesSetting(readOptionalColor, adv.gc_content_negative_color),
  [CONFIG_OVERRIDE_PATHS.gcContentBaseline]: statedSeriesSetting(readSeriesBaseline, adv.gc_content_baseline),
  [CONFIG_OVERRIDE_PATHS.gcSkewStyle]: statedSeriesSetting(readSeriesStyle, adv.gc_skew_style),
  [CONFIG_OVERRIDE_PATHS.gcSkewBaseline]: statedSeriesSetting(readSeriesBaseline, adv.gc_skew_baseline),
  [CONFIG_OVERRIDE_PATHS.depthColor]: adv.depth_color || null,
  [CONFIG_OVERRIDE_PATHS.depthMin]: configLeaf(CONFIG_OVERRIDE_PATHS.depthMin, adv.depth_min),
  [CONFIG_OVERRIDE_PATHS.depthMax]: configLeaf(CONFIG_OVERRIDE_PATHS.depthMax, adv.depth_max),
  [CONFIG_OVERRIDE_PATHS.depthNormalize]: Boolean(adv.depth_normalize),
  [CONFIG_OVERRIDE_PATHS.depthShowAxis]: Boolean(adv.depth_show_axis),
  [CONFIG_OVERRIDE_PATHS.depthShowTicks]: Boolean(adv.depth_show_ticks),
  [CONFIG_OVERRIDE_PATHS.depthAxisLabels]: readScalarAxisLabels(adv.depth_axis_labels).value,
  [CONFIG_OVERRIDE_PATHS.depthLargeTickInterval]:
    configLeaf(CONFIG_OVERRIDE_PATHS.depthLargeTickInterval, adv.depth_large_tick_interval),
  [CONFIG_OVERRIDE_PATHS.depthSmallTickInterval]:
    configLeaf(CONFIG_OVERRIDE_PATHS.depthSmallTickInterval, adv.depth_small_tick_interval),
  [CONFIG_OVERRIDE_PATHS.depthTickFontSize]: configLeaf(CONFIG_OVERRIDE_PATHS.depthTickFontSize, adv.depth_tick_font_size),
  [CONFIG_OVERRIDE_PATHS.depthShareAxis]: Boolean(adv.depth_share_axis)
});

/**
 * @param {RequestDrawing} drawing
 * @param {{ depthRequested?: boolean, hasComparisonIntent?: boolean, linearHasSharedRow?: boolean,
 *   legendEditLeaves?: LegendEditConfigLeaves }} [options] `legendEditLeaves`: `requestLegendEditLeaves`.
 */
const buildConfigOverrides = (
  drawing,
  {
    depthRequested = Boolean(drawing.form.show_depth),
    hasComparisonIntent = false,
    linearHasSharedRow = false,
    legendEditLeaves = {}
  } = {}
) => {
  const mode = requestDrawingMode(drawing);
  const { form, adv } = drawing;
  const circular = mode === 'circular';
  const leaf = configLeaf;
  const linearLabelPlacement = circular
    ? null
    : requireCurrentLinearLabelPlacement(adv.label_placement);
  const linearTrackLayout = circular
    ? null
    : requireCurrentLinearTrackLayout(form.linear_track_layout);
  // An axis color still at the Linear default follows the ruler.
  const linearAxisManaged = isModeProfileDefault('linear', 'axis_stroke_color', adv.axis_stroke_color);
  const linearAxisStrokeColor = circular
    ? null
    : effectiveLinearAxisColor({
        axisColor: adv.axis_stroke_color,
        rulerOnAxis: Boolean(form.linear_ruler_on_axis) && linearAxisRulerApplies(form),
        managed: linearAxisManaged
      });
  /** @type {Record<string, unknown>} */
  const overrides = {
    [CONFIG_OVERRIDE_PATHS.arrowHeadLengthRatio]:
      normalizeArrowHeadLengthRatio(adv.arrow_head_length_ratio),
    [CONFIG_OVERRIDE_PATHS.arrowShaftWidthRatio]:
      normalizeArrowShaftWidthRatio(adv.arrow_shaft_width_ratio),
    [CONFIG_OVERRIDE_PATHS.blockStrokeColor]: adv.block_stroke_color || null,
    [CONFIG_OVERRIDE_PATHS.lineStrokeColor]: adv.line_stroke_color || null,
    [CONFIG_OVERRIDE_PATHS.fontFamily]: adv.font_family || null,
    [CONFIG_OVERRIDE_PATHS.labelRendering]: effectiveLabelRendering(form, adv, circular, linearLabelPlacement),
    // Auto (null) states nothing, so an Auto request is the one it was before Figure size.
    [CONFIG_OVERRIDE_PATHS.figureWidth]: /** @type {FigureLengthFormValue} */ (form.figure_width),
    [CONFIG_OVERRIDE_PATHS.figureHeight]: /** @type {FigureLengthFormValue} */ (form.figure_height),
    ...trackFlagOverrides(form, circular, depthRequested),
    [MODE_LABEL_SCOPE_PATHS[mode]]: labelScopeOverride(form, circular),
    // The mode's packaged style is left unstated, as a request that predates the setting leaves it.
    [MODE_ADV_CONFIG_PATHS[mode].label_line]:
      adv.label_line === labelStyleForMode(mode).label_line ? null : adv.label_line,
    [MODE_ADV_CONFIG_PATHS[mode].label_protection]:
      adv.label_protection === labelStyleForMode(mode).label_protection ? null : adv.label_protection,
    [MODE_ADV_CONFIG_PATHS[mode].italic_gene_labels]:
      Boolean(adv.italic_gene_labels) === labelStyleForMode(mode).italic_gene_labels ? null : Boolean(adv.italic_gene_labels),
    // Without a fixed scale the colours run from the threshold to 100%, as before the setting.
    [MODE_ADV_CONFIG_PATHS[mode].identity_scale]:
      identityScaleLeaf(MODE_ADV_CONFIG_PATHS[mode].identity_scale, adv.identity_scale),
    [CONFIG_OVERRIDE_PATHS.strandedness]: Boolean(form.separate_strands),
    [CONFIG_OVERRIDE_PATHS.resolveOverlaps]: Boolean(adv.resolve_overlaps),
    [CONFIG_OVERRIDE_PATHS.featureOverlapToleranceBp]: leaf(CONFIG_OVERRIDE_PATHS.featureOverlapToleranceBp, adv.feature_overlap_tolerance_bp),
    ...quantitativeTrackOverrides(adv),
    [CONFIG_OVERRIDE_PATHS.showScale]: form.show_scale !== false,
    [CONFIG_OVERRIDE_PATHS.scaleInterval]: leaf(CONFIG_OVERRIDE_PATHS.scaleInterval, adv.scale_interval),
    [CONFIG_OVERRIDE_PATHS.labelBlacklist]: labelBlacklistOverride(drawing),
    ...(circular
      ? {
          [CONFIG_OVERRIDE_PATHS.circularAxisStrokeColor]:
            adv.axis_stroke_color || null,
          [CONFIG_OVERRIDE_PATHS.circularDefinitionFontSize]:
            leaf(CONFIG_OVERRIDE_PATHS.circularDefinitionFontSize, adv.def_font_size),
          [CONFIG_OVERRIDE_PATHS.circularDefinitionInterval]: leaf(CONFIG_OVERRIDE_PATHS.circularDefinitionInterval, adv.circular_definition_interval),
          [CONFIG_OVERRIDE_PATHS.plotTitleFontSize]:
            configLeaf(CONFIG_OVERRIDE_PATHS.plotTitleFontSize, adv.plot_title_font_size),
          // Only a hidden definition is stated, so a request that shows it is the one an earlier writer wrote.
          [CONFIG_OVERRIDE_PATHS.showDefinition]: adv.show_definition === false ? false : null,
          [CONFIG_OVERRIDE_PATHS.circularLabelSpacing]:
            leaf(CONFIG_OVERRIDE_PATHS.circularLabelSpacing, adv.circular_label_spacing),
          [CONFIG_OVERRIDE_PATHS.circularLabelPlacement]:
            adv.circular_label_placement || 'horizontal',
          [CONFIG_OVERRIDE_PATHS.trackType]: form.track_type,
          [CONFIG_OVERRIDE_PATHS.tickLabelFontSize]:
            leaf(CONFIG_OVERRIDE_PATHS.tickLabelFontSize, adv.tick_label_font_size),
          [CONFIG_OVERRIDE_PATHS.outerLabelXRadiusOffset]:
            leaf(CONFIG_OVERRIDE_PATHS.outerLabelXRadiusOffset, adv.outer_label_x_offset),
          [CONFIG_OVERRIDE_PATHS.outerLabelYRadiusOffset]:
            leaf(CONFIG_OVERRIDE_PATHS.outerLabelYRadiusOffset, adv.outer_label_y_offset),
          [CONFIG_OVERRIDE_PATHS.innerLabelXRadiusOffset]:
            leaf(CONFIG_OVERRIDE_PATHS.innerLabelXRadiusOffset, adv.inner_label_x_offset),
          [CONFIG_OVERRIDE_PATHS.innerLabelYRadiusOffset]:
            leaf(CONFIG_OVERRIDE_PATHS.innerLabelYRadiusOffset, adv.inner_label_y_offset)
        }
      : {
          [CONFIG_OVERRIDE_PATHS.linearAxisStrokeColor]: linearAxisStrokeColor,
          [CONFIG_OVERRIDE_PATHS.linearDefinitionShowReplicon]:
            Boolean(adv.linear_show_replicon),
          [CONFIG_OVERRIDE_PATHS.linearDefinitionShowAccession]:
            resolveLinearLabelVisibility(adv.linear_accession_visibility, {
              hasSharedRow: linearHasSharedRow
            }),
          [CONFIG_OVERRIDE_PATHS.linearDefinitionShowLength]:
            resolveLinearLabelVisibility(adv.linear_length_visibility, {
              hasSharedRow: linearHasSharedRow
            }),
          [CONFIG_OVERRIDE_PATHS.linearLabelSpacing]:
            leaf(CONFIG_OVERRIDE_PATHS.linearLabelSpacing, adv.linear_label_spacing),
          [CONFIG_OVERRIDE_PATHS.labelPlacement]: linearLabelPlacement,
          [CONFIG_OVERRIDE_PATHS.labelRotation]: leaf(CONFIG_OVERRIDE_PATHS.labelRotation, adv.label_rotation),
          [CONFIG_OVERRIDE_PATHS.alignCenter]: Boolean(form.align_center),
          [CONFIG_OVERRIDE_PATHS.keepDefinitionLeftAligned]:
            requestKeepDefinitionLeftAligned(form),
          [CONFIG_OVERRIDE_PATHS.linearTrackLayout]: linearTrackLayout,
          [CONFIG_OVERRIDE_PATHS.linearTrackAxisGap]: leaf(CONFIG_OVERRIDE_PATHS.linearTrackAxisGap, adv.track_axis_gap),
          [CONFIG_OVERRIDE_PATHS.linearRulerOnAxis]: Boolean(form.linear_ruler_on_axis),
          ...(hasComparisonIntent
            ? {
                [CONFIG_OVERRIDE_PATHS.comparisonHeight]: requestComparisonHeight(adv),
                [CONFIG_OVERRIDE_PATHS.pairwiseMatchStyle]: adv.pairwise_match_style
              }
            : {}),
          [CONFIG_OVERRIDE_PATHS.gcHeight]: leaf(CONFIG_OVERRIDE_PATHS.gcHeight, adv.gc_height),
          [CONFIG_OVERRIDE_PATHS.depthHeight]: leaf(CONFIG_OVERRIDE_PATHS.depthHeight, adv.depth_height),
          [CONFIG_OVERRIDE_PATHS.scaleStyle]: form.scale_style,
          [CONFIG_OVERRIDE_PATHS.scaleStrokeColor]: adv.scale_stroke_color || null,
          [CONFIG_OVERRIDE_PATHS.scaleLabelColor]: adv.ruler_label_color || null,
          [CONFIG_OVERRIDE_PATHS.scaleStrokeWidth]:
            leaf(CONFIG_OVERRIDE_PATHS.scaleStrokeWidth, adv.scale_stroke_width),
          [CONFIG_OVERRIDE_PATHS.normalizeLength]: Boolean(form.normalize_length),
          // Off (null) states nothing, so an unwrapped request is the one it was before Wrap Rows.
          [CONFIG_OVERRIDE_PATHS.linearWrapLength]: /** @type {LinearWrapFormValue} */ (form.linear_wrap_length)
        })
  };
  const sharedLengthValues = {
    [SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.blockStrokeWidth]: adv.block_stroke_width,
    [SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.lineStrokeWidth]: adv.line_stroke_width,
    [SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.legendBoxSize]: adv.legend_box_size,
    [SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.legendFontSize]: adv.legend_font_size,
    ...(circular
      ? {
          [SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.circularAxisStrokeWidth]: adv.axis_stroke_width,
          'labels.font_size': adv.label_font_size
        }
      : {
          [SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.linearAxisStrokeWidth]: adv.axis_stroke_width,
          [SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.linearDefinitionFontSize]: adv.def_font_size,
          [SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.defaultCdsHeight]: adv.feature_height,
          [SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.scaleFontSize]: adv.scale_font_size,
          [SHARED_LENGTH_CONFIG_OVERRIDE_PATHS.rulerLabelFontSize]: adv.ruler_label_font_size,
          'labels.font_size.linear': adv.label_font_size
        })
  };
  for (const [path, value] of Object.entries(sharedLengthValues)) {
    Object.assign(overrides, sharedLengthOverrides(path, value));
  }
  if (!circular) Object.assign(overrides, linearDefinitionStyleOverrides(adv));
  const managedOverrides = Object.fromEntries(
    Object.entries(overrides).filter(([, value]) => value !== null && value !== undefined)
  );
  const preservedOverrides = drawing.unmanagedConfigOverrides;
  const plainPreservedOverrides = (
    preservedOverrides && typeof preservedOverrides === 'object' && !Array.isArray(preservedOverrides)
  )
    ? cloneJsonData(preservedOverrides)
    : {};
  return {
    ...plainPreservedOverrides,
    ...managedOverrides,
    ...legendEditLeaves
  };
};

/**
 * Whether request `comparisons` are only the protein settings that the CLI
 * writes without -b or a protein mode: disabled pipelines (mode
 * `LOSATP_NO_SEARCH_MODE`) with
 * no pairs, which draw no comparison.
 * @param {any[]} comparisons
 */
const drawsNoComparison = (comparisons) => comparisons.length > 0
  && comparisons.every((comparison) => comparison?.kind === 'generatedProteinComparison'
    && comparison.mode === LOSATP_NO_SEARCH_MODE && !comparison.pairs?.length);

/**
 * Whether a Linear request asks Python to run a LOSATP search: its protein
 * pipeline (`generatedProteinComparison`) has a mode other than Python's
 * spelling of no search (`LOSATP_NO_SEARCH_MODE`), as Python's
 * `losatp_analysis_mode` reads it (`saved_protein_result_request`).
 * A Generate runs the search in the browser and commits its results with the
 * pipeline's mode `none`, and Load answers a search with the rows a Session
 * saved (OV-3545), so only a search no saved rows answered stays. The
 * browser's Python has no LOSAT: such a request is drawn only by Generate.
 * A Pairwise pipeline without pairs searches the pairs of adjacent rows, which
 * records that all share one row do not have (OV-3566): it searches nothing
 * (`requestMayDrawSeveralRows`).
 * @param {unknown} request A request as a file stores it or as it is committed.
 */
export const requestRunsProteinSearch = (request) => {
  const stored = /** @type {UnvalidatedFields<'mode' | 'comparisons'>} */ (request);
  return stored?.mode === 'linear' && Array.isArray(stored.comparisons) && stored.comparisons.some((item) => {
    const comparison = /** @type {UnvalidatedFields<'kind' | 'mode' | 'pairs'>} */ (item);
    return comparison?.kind === 'generatedProteinComparison' && comparison.mode !== LOSATP_NO_SEARCH_MODE
      && (comparison.mode !== 'pairwise' || (Array.isArray(comparison.pairs) && comparison.pairs.length > 0)
        || requestMayDrawSeveralRows(request));
  });
};

/**
 * Each record's ID as a Record Order token names it (`recordOrderPlaces`): the ID its selector names, else the
 * ID Load read from the file of a record of a file of one record (`storedOneRecordIdKey`, OV-3473), else null.
 * @param {readonly unknown[]} records The request's records (unvalidated).
 * @param {StoredLeafReadings} readings
 * @returns {(string | null)[]}
 */
const tokenRecordIds = (records, readings) => records.map((record) => {
  const stored = /** @type {UnreadStoredRecord | null} */ (record);
  const named = storedRecordIdOf(stored)?.recordId;
  const key = storedOneRecordIdKey(stored);
  const read = key === null ? undefined : readings.get(key);
  return named ?? (typeof read === 'string' ? read : null);
});

/**
 * The rows a stored Linear request gives its records, the one reading of them (the Load projection's layout rows and
 * `requestMayDrawSeveralRows`): each record's grid row when a record has one (`fromRecords`), else the row and place
 * in its row of each record that a token of `layout.multiRecordPositions` names (`recordOrderPlaces`, OV-3473; a record
 * of a file drawn whole draws records whose rows a card cannot hold, and Load refuses such a request, so it is not
 * read). A token list the renderer refuses or Load cannot read gives each entry its token's row, a missing or
 * unreadable row the entry's place. No rows: one row per record. `places`: null where a row lists its records in
 * their order.
 * @param {readonly unknown[]} records The request's records (unvalidated).
 * @param {unknown} positions The request's `layout.multiRecordPositions` (unvalidated).
 * @param {StoredLeafReadings} [readings] Load's readings (`tokenRecordIds`).
 * @returns {{ rows: number[], places: number[] | null, fromRecords: boolean }}
 */
const storedLinearRecordRows = (records, positions, readings = NO_STORED_READINGS) => {
  const gridRows = records.map((record) => (
    /** @type {UnvalidatedFields<'presentation', UnvalidatedFields<'gridRow'>>} */ (record)?.presentation?.gridRow));
  const fromRecords = gridRows.some((row) => row != null);
  const tokens = fromRecords || !Array.isArray(positions) ? [] : positions;
  const drawsWhole = records.some((record) => /** @type {UnvalidatedFields<'cardinality'>} */ (record)?.cardinality === 'all');
  const placement = tokens.length > 0 && !drawsWhole ? recordOrderPlaces(tokens, tokenRecordIds(records, readings)) : null;
  if (placement?.kind === 'placed') return { rows: placement.rows, places: placement.places, fromRecords };
  return {
    rows: fromRecords ? gridRows.map((row, index) => Number(row) || index + 1)
      : recordOrderRows(tokens).map((row, index) => row ?? index + 1),
    places: null,
    fromRecords
  };
};

/**
 * The place in its row of each cell of a stored Linear request whose tokens list a row out of record order
 * (`storedLinearRecordRows` `places`; OV-3313 review 2 H1): the renderer draws the row in token order, a record drawn in
 * several windows as its windows, together and in window order, at its token's place (`_unit_positions` in
 * gbdraw/api/request_render.py). `columns`: a whole card's place (the draft's `canonicalColumn`); `windowColumns`: the
 * place of each window of a card drawn in several (the window's `column`), as the draft's Record Layout holds them
 * (`linearLayoutCells`). Null where every row keeps its records' order, or the records place themselves.
 * @param {readonly unknown[]} records The request's records (unvalidated).
 * @param {{ rows: number[], places: number[] | null, fromRecords: boolean }} storedRows
 * @returns {{ columns: (number | null)[], windowColumns: (number[] | null)[] } | null}
 */
const storedLinearCellPlaces = (records, { rows, places, fromRecords }) => {
  if (fromRecords || places === null) return null;
  const windowCounts = records.map((record) => {
    const { windows } = /** @type {UnvalidatedFields<'windows'>} */ (record) ?? {};
    return Array.isArray(windows) && windows.length > 1 ? windows.length : 0;
  });
  /** @type {Map<number, number>} The cells placed in each row so far. */
  const filled = new Map();
  /** @type {(number | null)[]} */
  const columns = records.map(() => null);
  /** @type {(number[] | null)[]} */
  const windowColumns = records.map(() => null);
  records.map((_record, index) => index)
    .sort((left, right) => rows[left] - rows[right] || places[left] - places[right])
    .forEach((record) => {
      const start = (filled.get(rows[record]) || 0) + 1;
      const count = windowCounts[record] || 1;
      filled.set(rows[record], start + count - 1);
      if (windowCounts[record]) windowColumns[record] = Array.from({ length: count }, (_cell, at) => start + at);
      else columns[record] = start;
    });
  return { columns, windowColumns };
};

/**
 * Whether a Linear request's records may take more than one row (`storedLinearRecordRows`). A record entry of
 * cardinality `all` stands for every record of its file, whose rows only Python reads
 * (`resolve_record_row_positions`): such a request may.
 * @param {unknown} request A request as a file stores it or as it is committed (unvalidated).
 * @returns {boolean}
 */
const requestMayDrawSeveralRows = (request) => {
  const stored = /** @type {UnvalidatedFields<'records' | 'layout'>} */ (request);
  const records = Array.isArray(stored?.records) ? stored.records : [];
  if (records.some((record) => /** @type {UnvalidatedFields<'cardinality'>} */ (record)?.cardinality === 'all')) {
    return true;
  }
  const { rows } = storedLinearRecordRows(records,
    /** @type {UnvalidatedFields<'multiRecordPositions'>} */ (stored?.layout)?.multiRecordPositions);
  return rows.length > 0 ? new Set(rows).size > 1 : records.length > 1;
};

/**
 * The committed Session a redraw draws in the browser, or the refusal
 * COMPARISON_REQUIRES_GENERATE when its request runs a LOSATP search
 * (`requestRunsProteinSearch`): only Generate runs that search, so no redraw
 * starts one (OV-3541). Every redraw renders `projectCommittedEditorIntent`,
 * which reads it; Align at feature reads it too, because its Python helper
 * draws the committed request as a render does.
 * @template {{ renderRequest: unknown }} T
 * @param {T} committed
 * @returns {T}
 */
export const requireRedrawableCommittedSession = (committed) => {
  if (requestRunsProteinSearch(committed.renderRequest)) throw diagnosticError('COMPARISON_REQUIRES_GENERATE');
  return committed;
};

/** @type {Readonly<Record<string, boolean>>} */
const ALL_GENERATED_TABLES = Object.freeze({
  colors: true, visibility: true, whitelist: true, priority: true, labelOverrides: true
});

// The label edits a request carries: the bulk label edits projected onto the
// displayed Result's labels and the recorded label sources, as identity row
// text, and the `* * label` rows of the rest (CW-02: built once per request).
/**
 * @param {RequestLabelState} state
 * @param {RequestDrawing} drawing
 */
export const requestLabelProjection = (state, drawing) => {
  const bulk = drawing.labelTextBulkOverrides || {};
  if (Object.keys(bulk).length === 0) return { bulkLabelText: {}, rows: [] };
  const displayed = resultRenderedFeatures(state, drawing.mode);
  const labelTargets = (state.editableLabels?.value || []).map((entry) => ({
    identityKey: featureIdentityKeyOf(displayed?.get(String(entry?.featureId || '').trim())),
    sourceText: entry?.sourceText
  })).filter((target) => target.identityKey);
  return buildBulkLabelProjection(bulk, { labelTargets, featureOverrides: drawing.featureOverrides });
};

/**
 * The config leaves of the drawing's Legend row edits and canvas padding (`legendEditConfigLeaves`): the one
 * projection Generate's request and the automatic rerender's write (issue #1427). The drawing is the shown one.
 * Python's rows are those of every Result of the drawing (`pythonLegendRowKeys`), so the leaves do not depend on
 * which Result of a batch is shown. The rule rows are keyed in each Result alone (what it draws and Python's rows of
 * it, `drawingDrawnResults`), and are those of any Result.
 * @param {RequestTableState & DisplayedDrawnInputs} state
 * @param {RequestDrawing} drawing
 * @returns {LegendEditConfigLeaves}
 */
export const requestLegendEditLeaves = (state, drawing) => {
  const inventory = state.originalLegendOrder ? state.originalLegendOrder.value : [];
  const results = state.results ? state.results.value : [];
  return legendEditConfigLeaves({
    legendEntries: drawing.legendEntries.value,
    deletedLegendEntries: drawing.deletedLegendEntries.value,
    dormantLegendEntries: drawing.dormantLegendEntries.value,
    originalLegendOrder: inventory,
    pythonRowKeys: pythonLegendRowKeys(inventory, results),
    orderEdited: drawing.legendOrderEdited.value,
    rules: drawing.manualSpecificRules,
    results: drawingDrawnResults(state, drawing, requestDrawingMode(drawing), pythonRowsOfResults(results)),
    canvasPadding: drawing.canvasPadding
  });
};

// The resource of the Feature visibility table a request writes.
const VISIBILITY_TABLE_RESOURCE = 'feature-visibility-table-file';
/**
 * @param {RequestTableState} state
 * @param {RequestDrawing} drawing
 * @param {ResourceBuilder} resources
 * @param {RequestTableOptions} diagramOptions
 * @param {Readonly<Record<string, boolean>>} [tables]
 * @param {ReturnType<typeof requestLabelProjection>} [labelProjection]
 */
const addGeneratedTableResources = (
  state, drawing, resources, diagramOptions, tables = ALL_GENERATED_TABLES,
  labelProjection = requestLabelProjection(state, drawing)
) => {
  recordStructuralMetric('generatedTableBuildCount');
  if (tables.colors) addColorTableResources(state, drawing, resources, diagramOptions);
  if (tables.visibility) {
    const visibility = serializeFeatureVisibilityRules(drawing.featureVisibilityRules?.value || []);
    if (visibility.trim()) {
      diagramOptions.featureVisibilityTableFile = fileRef(resources.addText(
        VISIBILITY_TABLE_RESOURCE, VISIBILITY_TABLE_RESOURCE, 'feature-visibility.tsv', visibility
      ));
    }
  }
  if (tables.whitelist) addLabelWhitelistResource(state, drawing, resources, diagramOptions);
  if (tables.priority) addQualifierPriorityResource(state, drawing, resources, diagramOptions);
  if (tables.labelOverrides) addLabelOverrideResource(state, drawing, resources, diagramOptions, labelProjection);
};

/**
 * @param {RequestTableState} state
 * @param {RequestDrawing} drawing
 * @param {ResourceBuilder} resources
 * @param {RequestTableOptions} diagramOptions
 */
const addColorTableResources = (state, drawing, resources, diagramOptions) => {
  const paletteName = String(drawing.selectedPalette.value || 'default');
  const paletteColors = state.canonicalPublicationFiles && !state.canonicalPublicationFiles.d_color ? {}
    : normalizePaletteColors(state.paletteDefinitions.value?.[paletteName]
      || state.paletteDefinitions.value?.default || {});
  const defaultColors = buildDefaultColorOverrideTsv({
    colors: drawing.currentColors.value,
    paletteColors
  });
  const specificColors = serializeSpecificRules(drawing.manualSpecificRules);
  const publicationFiles = state.canonicalPublicationFiles || {};
  const defaultColorsFile = publicationFileRef(
    resources, publicationFiles, 'd_color', 'colors-default-colors-file'
  ) || (defaultColors.trim() ? fileRef(resources.addText(
        'colors-default-colors-file', 'colors-default-colors-file',
        'default-colors.tsv', `${defaultColors}\n`
      )) : null);
  const colorTableFile = publicationFileRef(
    resources, publicationFiles, 't_color', 'colors-color-table-file'
  ) || (specificColors.trim() ? fileRef(resources.addText(
        'colors-color-table-file', 'colors-color-table-file',
        'specific-colors.tsv', specificColors
      )) : null);
  diagramOptions.colors = {
    colorTable: colorTableFile?.representation === 'canonicalTsv' ? colorTableFile : null,
    colorTableFile: colorTableFile?.representation === 'canonicalTsv' ? null : colorTableFile,
    defaultColors: defaultColorsFile?.representation === 'canonicalTsv' ? defaultColorsFile : null,
    defaultColorsPalette: paletteName,
    defaultColorsFile:
      defaultColorsFile?.representation === 'canonicalTsv' ? null : defaultColorsFile
  };
};

/**
 * @param {RequestTableState} state
 * @param {RequestDrawing} drawing
 * @param {ResourceBuilder} resources
 * @param {RequestTableOptions} diagramOptions
 */
const addLabelWhitelistResource = (state, drawing, resources, diagramOptions) => {
  const publicationFiles = state.canonicalPublicationFiles || {};
  const preservedWhitelist = publicationFileRef(
    resources, publicationFiles, 'whitelist', 'label-whitelist-file'
  );
  if (preservedWhitelist) {
    if (preservedWhitelist.representation === 'canonicalTsv') diagramOptions.labelWhitelistTable = preservedWhitelist;
    else diagramOptions.labelWhitelistFile = preservedWhitelist;
  } else if (drawing.filterMode.value === 'Whitelist' && drawing.manualWhitelist.length > 0) {
    const whitelist = serializeLabelWhitelistRules(drawing.manualWhitelist);
    if (whitelist) {
      diagramOptions.labelWhitelistFile = fileRef(resources.addText(
        'label-whitelist-file', 'label-whitelist-file', 'label-whitelist.tsv', whitelist
      ));
    }
  }
};

/**
 * @param {RequestTableState} state
 * @param {RequestDrawing} drawing
 * @param {ResourceBuilder} resources
 * @param {RequestTableOptions} diagramOptions
 */
const addQualifierPriorityResource = (state, drawing, resources, diagramOptions) => {
  const publicationFiles = state.canonicalPublicationFiles || {};
  const priority = serializeQualifierPriorityRules(drawing.manualPriorityRules);
  const priorityRef = publicationFileRef(
    resources, publicationFiles, 'qualifier_priority', 'qualifier-priority-file'
  );
  if (priorityRef) {
    if (priorityRef.representation === 'canonicalTsv') diagramOptions.qualifierPriorityTable = priorityRef;
    else diagramOptions.qualifierPriorityFile = priorityRef;
  } else if (priority) {
    diagramOptions.qualifierPriorityFile = fileRef(resources.addText(
      'qualifier-priority-file', 'qualifier-priority-file', 'qualifier-priority.tsv', priority
    ));
  }
};

// The label table carries rules only: a saved table, else the bulk label edits
// no displayed label resolves. Per-feature label edits are `featureOverrides`.
/**
 * @param {RequestLabelState} state
 * @param {RequestDrawing} drawing
 * @param {{ rows: string[] }} [labelProjection]
 */
export const requestLabelTableTsv = (state, drawing, labelProjection = requestLabelProjection(state, drawing)) => (
  serializeLabelOverrideRows(drawing.canonicalLabelOverrideRows?.value)
    || (labelProjection.rows.length ? `${labelProjection.rows.join('\n')}\n` : '')
);

/**
 * @param {RequestTableState} state
 * @param {RequestDrawing} drawing
 * @param {ResourceBuilder} resources
 * @param {RequestTableOptions} diagramOptions
 * @param {{ rows: string[] }} labelProjection
 */
const addLabelOverrideResource = (state, drawing, resources, diagramOptions, labelProjection) => {
  const labelOverrideTsv = requestLabelTableTsv(state, drawing, labelProjection);
  if (labelOverrideTsv) {
    diagramOptions.labelOverrideFile = fileRef(resources.addText(
      'label-override-file', 'label-override-file', 'label-overrides.tsv', labelOverrideTsv
    ));
  }
};

/**
 * The Depth rows of the drawn Circular records: a record-major matrix whose rows
 * are the records read (`listedIdentities`, drawing order; a record past its end
 * has no row yet, `resliceRecordRows`) gives the rows of the drawn ones by
 * identity; a longer matrix is one row per drawn record, and one series list is
 * every record's.
 * @template {DepthSlotFile} F
 * @param {DepthFileSlotsOrRows<F>} depth
 * @param {readonly string[]} listedIdentities
 * @param {readonly string[]} drawnIdentities
 * @returns {(F | null)[][]}
 */
const circularDrawnDepthRows = (depth, listedIdentities, drawnIdentities) => {
  if (!isRecordMajorDepthFileMatrix(depth) || listedIdentities.length === 0 || depth.length > listedIdentities.length) {
    return normalizeRecordMajorDepthFileRows(depth, drawnIdentities.length);
  }
  return normalizeRecordMajorDepthFileRows(drawnIdentities.map((identity) => {
    const row = depth[listedIdentities.indexOf(identity)];
    return Array.isArray(row) ? row : [];
  }), drawnIdentities.length);
};

/** @param {{ mode: ModeProfileName, filesData: RequestFilesData, recordCount: number }} input */
const depthSourceRowsForRequest = ({ mode, filesData, recordCount }) => (
  mode === 'linear'
    ? (filesData.linearSeqs || []).map((seq) => (
        Array.isArray(seq.depth) ? seq.depth : (seq.depth ? [seq.depth] : [])
      ))
    : normalizeRecordMajorDepthFileRows(filesData.c_depth, recordCount)
);

/** @param {{ mode: ModeProfileName, filesData: RequestFilesData, recordCount: number }} input */
const logicalDepthTrackCountForRequest = ({ mode, filesData, recordCount }) => {
  const rows = depthSourceRowsForRequest({ mode, filesData, recordCount });
  return rows.reduce((maximum, row) => (
    Math.max(maximum, Array.isArray(row) ? row.length : 0)
  ), 0);
};

/**
 * A Depth series' settings for the request: each one the draft series holds
 * that is not its default, as Python's encoder writes them, so a series with
 * the defaults keeps the request's bytes. A value that is not one of the
 * setting's is a typed INPUT_INVALID (R7).
 * @param {RawDepthTrackConfig} track
 * @param {number} seriesIndex
 * @returns {Partial<Record<DepthSeriesKey, unknown>>}
 */
const depthSeriesRequestSettings = (track, seriesIndex) => Object.fromEntries(SERIES_SETTINGS.flatMap(([field, key]) => {
  if (!Object.hasOwn(track, field)) return [];
  const value = track[field];
  if (!depthSeriesValueFits(key, value)) {
    // A setting that takes a number (a baseline, a range bound) names the finite-number rule.
    throw diagnosticError('INPUT_INVALID', { field, seriesIndex, reason: depthSeriesValueFits(key, 0) ? 'FINITE' : 'FIELDS' });
  }
  return value === DEPTH_SERIES_DEFAULTS[key] ? [] : [[key, value]];
}));

/**
 * @param {{ drawing: RequestDrawing, filesData: RequestFilesData,
 *   resources: ResourceBuilder, diagramOptions: Record<string, any>, recordCount: number }} input
 */
const buildDepthResources = ({ drawing, filesData, resources, diagramOptions, recordCount }) => {
  const mode = requestDrawingMode(drawing);
  if (
    mode === 'circular' &&
    isRecordMajorDepthFileMatrix(filesData.c_depth) &&
    filesData.c_depth.length !== recordCount
  ) {
    throw new Error(
      `Circular Depth matrix has ${filesData.c_depth.length} record rows; expected ${recordCount}.`
    );
  }
  const rows = depthSourceRowsForRequest({ mode, filesData, recordCount });
  if (!rows.some((row) => row.some(Boolean))) return;
  if (rows.length !== recordCount || rows.some((row) => !Array.isArray(row))) {
    throw new Error(
      `${mode === 'circular' ? 'Circular' : 'Linear'} Depth sources must contain one row per record (${recordCount}).`
    );
  }
  const tracks = Array.isArray(drawing.adv.depth_tracks) ? drawing.adv.depth_tracks : [];
  const logicalTrackCount = Math.max(
    tracks.length,
    ...rows.map((row) => row.length)
  );
  diagramOptions.depthTracks = Array.from({ length: logicalTrackCount }, (_, trackIndex) => {
    const sources = rows.map((row) => row[trackIndex] || null);
    if (!sources.some(Boolean)) throw depthSeriesWithoutSource(trackIndex);
    const sharedSource = sources[0] && sources.every((source) => source === sources[0]);
    const sourceName = `depth-tracks-${trackIndex + 1}-source`;
    const source = sharedSource
      ? fileRef(resources.addFile(sourceName, 'depth-track-file', sources[0]))
      : sources.map((entry, recordIndex) => (
          entry
            ? fileRef(resources.addFile(
                `${sourceName}-record-${recordIndex + 1}`,
                'depth-track-file',
                entry
              ))
            : null
        ));
    const track = tracks[trackIndex] || {};
    return {
      source,
      label: String(track.label || defaultDepthSeriesLabel(trackIndex, logicalTrackCount)),
      color: String(track.color || depthSeriesDefaultColor(trackIndex, drawing.adv)),
      height: mode === 'linear'
        ? projectOptionalNumber(track.height, { field: 'height', seriesIndex: trackIndex })
        : null,
      largeTickInterval: projectOptionalNumber(track.large_tick_interval, { field: 'large_tick_interval', seriesIndex: trackIndex }),
      smallTickInterval: projectOptionalNumber(track.small_tick_interval, { field: 'small_tick_interval', seriesIndex: trackIndex }),
      tickFontSize: projectOptionalNumber(track.tick_font_size, { field: 'tick_font_size', seriesIndex: trackIndex }),
      ...depthSeriesRequestSettings(track, trackIndex)
    };
  });
};

/** @param {RequestDrawing} drawing */
const circularGeometryShortcutsForState = (drawing) => ({
  featureWidth: drawing.adv.feature_width_circular,
  depthWidth: drawing.adv.depth_width_circular,
  gcContentWidth: drawing.adv.gc_content_width_circular,
  gcContentRadius: drawing.adv.gc_content_radius_circular,
  gcSkewWidth: drawing.adv.gc_skew_width_circular,
  gcSkewRadius: drawing.adv.gc_skew_radius_circular
});

/** @param {RequestDrawing} drawing */
const annotationSetIdsForState = (drawing) => (
  (Array.isArray(drawing.annotationSets) ? drawing.annotationSets : [])
    .map((set) => String(set?.id || '').trim())
    .filter(Boolean)
);


/**
 * @param {{ reference?: unknown, ring_width?: unknown, ring_gap?: unknown }} conservation
 * @param {{ label: string, color: string }[]} entries
 * @param {string} referenceDefault
 */
const conservationDiagramOptions = (conservation, entries, referenceDefault) => ({
  conservationReference: String(conservation.reference || referenceDefault),
  conservationLabels: entries.map((entry) => entry.label),
  conservationColors: entries.map((entry) => entry.color),
  conservationRingWidth: projectOptionalNumber(conservation.ring_width, { field: 'conservation_ring_width' }),
  conservationRingGap: projectOptionalNumber(conservation.ring_gap, { field: 'conservation_ring_gap' })
});

/**
 * @param {{ drawing: RequestDrawing, filesData: RequestFilesData,
 *   resolvedCircularConservation: ResolvedConservationEntry[] | undefined }} input
 */
const conservationSeriesForValidation = ({
  drawing,
  filesData,
  resolvedCircularConservation
}) => {
  if (drawing.circularConservation?.enabled !== true) return [];
  const conservationSource = String(
    drawing.circularConservation?.source || ''
  ).trim().toLowerCase();
  const blastsAreDerived = filesData.c_conservation_blasts_source === 'losat-cache';
  const sourceFiles = (
    conservationSource === 'upload' || blastsAreDerived
  )
    ? filesData.c_conservation_blasts
    : filesData.c_conservation_fastas;
  /** @type {OrderedConservationSource[]} */
  let ordered = [];
  try {
    ordered = orderedConservationSources(
      Array.isArray(sourceFiles) ? sourceFiles : [],
      drawing.circularConservation || {}
    );
  } catch {
    ordered = [];
  }
  const resolved = (Array.isArray(resolvedCircularConservation)
    ? resolvedCircularConservation
    : []
  ).map((entry, index) => ({
    ...entry,
    sourceKey: `resolved-${index + 1}`,
    sourceIndex: index,
    orderIndex: index
  }));
  return [...ordered, ...resolved];
};

/**
 * The custom stack's plan; throws on a row issue. With `omitUnsourcedDepth`
 * (the request a Save builds for a mode not generated yet, BA-OD114), an
 * enabled Depth row whose series has no source in any record (the
 * validator's `depth_source_missing`) is left out, as it draws nothing; the
 * draft keeps the row. Generate stops on that row issue before it builds a
 * request (PD-OI-083).
 * @param {CustomTrackPlanInput} input
 * @param {{ omitUnsourcedDepth: boolean, depthRows: DepthFileSlots[] }} depth
 * @returns {CustomTrackPlan}
 */
const assertedCustomTrackPlan = (input, { omitUnsourcedDepth, depthRows }) => {
  if (!omitUnsourcedDepth) return assertValidCustomTrackPlan(validateCustomTrackPlan(input));
  const sourced = { ...input, depthSourcedTrackIndexes: activeDepthTrackIndices(depthRows) };
  const plan = validateCustomTrackPlan(sourced);
  const unsourced = new Set([...plan.rowIssues]
    .filter(([, issues]) => issues.some(({ code }) => code === 'depth_source_missing'))
    .map(([index]) => index));
  if (unsourced.size === 0) return assertValidCustomTrackPlan(plan);
  const slots = Array.isArray(input.slots) ? input.slots : [];
  return assertValidCustomTrackPlan(validateCustomTrackPlan({
    ...sourced,
    slots: slots.map((slot, index) => (unsourced.has(index) ? { ...slot, enabled: false } : slot))
  }));
};

/**
 * @param {{ drawing: RequestDrawing, filesData: RequestFilesData,
 *   recordCount: number, resolvedCircularConservation: ResolvedConservationEntry[] | undefined,
 *   omitUnsourcedDepth: boolean }} input
 */
const buildTrackPlan = ({
  drawing,
  filesData,
  recordCount,
  resolvedCircularConservation,
  omitUnsourcedDepth
}) => {
  const mode = requestDrawingMode(drawing);
  const circular = mode === 'circular';
  const depthTrackCount = logicalDepthTrackCountForRequest({
    mode,
    filesData,
    recordCount
  });
  const depth = { omitUnsourcedDepth, depthRows: depthSourceRowsForRequest({ mode, filesData, recordCount }) };
  const annotationSetIds = annotationSetIdsForState(drawing);
  const featureDensityTracks = featureDensityTrackIds(drawing.adv);

  if (circular && drawing.adv.circular_track_slots_enabled) {
    const validation = assertedCustomTrackPlan({
      mode: 'circular',
      slots: drawing.adv.circular_track_slots,
      axisIndex: circularTrackAxisIndexOf(drawing.adv.circular_track_slots, drawing.adv.circular_track_slots_axis_index, drawing.form.track_type),
      trackType: drawing.form.track_type,
      depthTrackCount,
      annotationSetIds,
      featureDensityTracks,
      conservationSeries: conservationSeriesForValidation({
        drawing,
        filesData,
        resolvedCircularConservation
      })
    }, depth);
    const depthRequested = validation.enabledSlots.some(
      (slot) => slot.renderer === 'depth'
    );
    return {
      depthRequested,
      tracks: {
        circularTrackSlots: validation.enabledSlots.map((slot) => (
          buildCircularTrackSlotPayload(slot, drawing.adv.nt, drawing.form.track_type)
        )),
        circularTrackAxisIndex: validation.emittedAxisIndex,
        linearTrackSlots: null,
        linearTrackAxisIndex: null,
        centerReservedRadius: requestCenterReservedRadius(drawing.adv)
      }
    };
  }

  if (!circular && drawing.adv.linear_track_slots_enabled) {
    const validation = assertedCustomTrackPlan({
      mode: 'linear',
      slots: drawing.adv.linear_track_slots,
      axisIndex: linearTrackAxisIndexOf(drawing.adv.linear_track_slots, drawing.adv.linear_track_slots_axis_index),
      trackType: drawing.form.linear_track_layout,
      depthTrackCount,
      annotationSetIds,
      featureDensityTracks,
      conservationSeries: []
    }, depth);
    const depthRequested = validation.enabledSlots.some(
      (slot) => slot.renderer === 'depth'
    );
    return {
      depthRequested,
      tracks: {
        circularTrackSlots: null,
        circularTrackAxisIndex: null,
        linearTrackSlots: validation.enabledSlots.map(buildLinearTrackSlotPayload),
        linearTrackAxisIndex: validation.emittedAxisIndex,
        centerReservedRadius: null
      }
    };
  }

  const depthRequested = Boolean(drawing.form.show_depth);
  if (circular) {
    const shortcuts = circularGeometryShortcutsForState(drawing);
    if (hasCircularGeometryShortcuts(shortcuts)) {
      const implicitSlots = applyCircularGeometryShortcuts(
        createDefaultCircularTrackSlots({
          nt: drawing.adv.nt,
          showDepth: depthRequested,
          depthTrackCount: Math.max(1, depthTrackCount),
          showGc: !drawing.form.suppress_gc,
          showSkew: !drawing.form.suppress_skew,
          showTicks: drawing.form.show_scale !== false,
          preset: drawing.form.track_type,
          featureDensityTrackIds: featureDensityTracks
        }),
        shortcuts
      );
      const slots = [
        ...automaticAnnotationTrackSlots(drawing.annotationSets, 'circular', CIRCULAR_SLOT_SIZE_FIELDS),
        ...implicitSlots
      ];
      const axisIndex = inferLegacyAxisIndexFromFeature(
        slots,
        drawing.form.track_type
      );
      const validation = assertValidCustomTrackPlan(validateCustomTrackPlan({
        mode: 'circular',
        slots,
        axisIndex,
        trackType: drawing.form.track_type,
        depthTrackCount,
        annotationSetIds,
        featureDensityTracks,
        conservationSeries: []
      }));
      return {
        depthRequested,
        tracks: {
          circularTrackSlots: validation.enabledSlots.map((slot) => (
            buildCircularTrackSlotPayload(slot, drawing.adv.nt, drawing.form.track_type)
          )),
          circularTrackAxisIndex: validation.emittedAxisIndex,
          linearTrackSlots: null,
          linearTrackAxisIndex: null,
          centerReservedRadius: requestCenterReservedRadius(drawing.adv)
        }
      };
    }
  }

  return {
    depthRequested,
    tracks: {
      circularTrackSlots: null,
      circularTrackAxisIndex: null,
      linearTrackSlots: null,
      linearTrackAxisIndex: null,
      centerReservedRadius: circular ? requestCenterReservedRadius(drawing.adv) : null
    }
  };
};

// `losatExecution` is the app-level LOSAT execution setting (`state.losatExecution`).
/**
 * @param {RequestDrawing} drawing
 * @param {{ threadsPerJob?: unknown } | undefined} losatExecution
 * @param {ProteinSettingsBaseline} [baseline]
 */
const generatedProteinSettings = (drawing, losatExecution, baseline = {}) => {
  const {
    alignOrthogroupFeature: _legacyAlignment, proteinBlastpMatchExtent: _earlierExtent, ...currentBaseline
  } = baseline;
  const blastp = drawing.losat.blastp || {};
  const blastpMode = requireCurrentProteinBlastpMode(blastp.mode);
  // The match extent of a Pairwise search, stated only when it is hsp (an absent key reads as cds), so every cds
  // request keeps its bytes; the controls decide it, never an earlier request.
  const hspExtent = blastpMode === 'pairwise' && requireProteinBlastpMatchExtent(blastp.matchExtent) === 'hsp';
  /** @param {unknown} value @param {number} fallback */
  const positiveInteger = (value, fallback) => integerSettingOr(value, fallback, 1);
  /** @param {unknown} value @param {number} fallback */
  const nonNegativeInteger = (value, fallback) => integerSettingOr(value, fallback, 0);
  const collinearityUnitMode = blastpMode === 'collinear'
    ? requireCurrentCollinearUnitMode(blastp.collinearUnitMode)
    : readCollinearUnitMode(blastp.collinearUnitMode).value;
  const collinearityColorMode = blastpMode === 'collinear'
    ? requireCurrentCollinearColorMode(blastp.collinearColorMode)
    : readCollinearColorMode(blastp.collinearColorMode).value;
  const baselineCollinearity = baseline.collinearityParams &&
    typeof baseline.collinearityParams === 'object' &&
    !Array.isArray(baseline.collinearityParams)
    ? baseline.collinearityParams
    : {};
  const baselineParameters = baselineCollinearity.parameters &&
    typeof baselineCollinearity.parameters === 'object' &&
    !Array.isArray(baselineCollinearity.parameters)
    ? baselineCollinearity.parameters
    : {};
  return {
    ...currentBaseline,
    collinearityParams: {
      ...baselineCollinearity,
      kind: baselineCollinearity.kind || 'lossless',
      parameters: {
        ...baselineParameters,
        minAnchors: blastpMode === 'collinear'
          ? requireCurrentCollinearMinAnchors(blastp.collinearMinAnchors)
          : positiveInteger(blastp.collinearMinAnchors, 1),
        maxUnitGap: blastpMode === 'collinear'
          ? requireCurrentCollinearMaxUnitGap(blastp.collinearMaxUnitGap)
          : nonNegativeInteger(blastp.collinearMaxUnitGap, 0),
        maxDiagonalDrift: blastpMode === 'collinear'
          ? requireCurrentCollinearMaxDiagonalDrift(blastp.collinearMaxDiagonalDrift)
          : nonNegativeInteger(blastp.collinearMaxDiagonalDrift, 0),
        maxConflicts: blastpMode === 'collinear'
          ? requireCurrentCollinearMaxConflicts(blastp.collinearMaxConflictsInMergeGap)
          : nonNegativeInteger(blastp.collinearMaxConflictsInMergeGap, 1),
        mergeOrientation: blastpMode === 'collinear'
          ? requireCurrentCollinearMergeOrientation(blastp.collinearMergeOrientation)
          : readCollinearMergeOrientation(baselineParameters.mergeOrientation).value
      }
    },
    collinearityUnitMode,
    collinearInferOrthogroups: requireCurrentCollinearInferOrthogroups(blastp.collinearInferOrthogroups),
    collinearityAnchorMode: blastpMode === 'collinear'
      ? requireCurrentCollinearAnchorMode(blastp.collinearAnchorMode)
      : readCollinearAnchorMode(blastp.collinearAnchorMode).value,
    collinearitySearchScope: blastpMode === 'collinear'
      ? requireCurrentCollinearSearchScope(blastp.collinearSearchScope)
      : readCollinearSearchScope(blastp.collinearSearchScope).value,
    collinearityColorMode,
    losatpBin: baseline.losatpBin || 'losat',
    ncbiBlastpBin: baseline.ncbiBlastpBin ?? null,
    losatpThreads: integerSettingOr(losatExecution?.threadsPerJob, null, 1),
    proteinBlastpMaxHits: blastpMode === 'pairwise'
      ? requireCurrentProteinBlastpMaxHits(blastp.maxHits)
      : positiveInteger(blastp.maxHits, 5),
    ...(hspExtent ? { proteinBlastpMatchExtent: /** @type {const} */ ('hsp') } : {}),
    proteinBlastpCandidateLimit: requireCurrentProteinBlastpCandidateLimit(
      blastp.candidateLimit
    ),
    orthogroupMembershipMode: ['orthogroup', 'collinear'].includes(blastpMode)
      ? requireCurrentOrthogroupMembershipMode(blastp.orthogroupMembershipMode)
      : readOrthogroupMembershipMode(blastp.orthogroupMembershipMode).value,
    orthogroupMemberMaxHits: ['orthogroup', 'collinear'].includes(blastpMode)
      ? requireCurrentOrthogroupMemberMaxHits(blastp.orthogroupMemberMaxHits)
      : integerSettingOr(blastp.orthogroupMemberMaxHits, null, 1),
    // The value the Generate sends, so a replay draws the same groups.
    collinearMaxParalogLinksPerOrthogroup: paralogLinksFor(
      blastpMode,
      blastp.collinearMaxParalogLinksPerOrthogroup
    )
  };
};

// The correction of a resolver issue the comparison panel reports (CI-06).
/** @type {Readonly<Record<string, string>>} */
const PLAN_ISSUE_REASONS = Object.freeze({
  'missing-upload': 'BLAST_TSV_REQUIRED', 'selected-losat-requires-pairwise': 'SELECTED_PAIRS_NEED_PAIRWISE'
});

/**
 * The pair a refusal of a resolved edge names: its cards' places among all cards, which every edge carries
 * (OV-4225; a unit edge carries its card's). An Upload pair never joins windows (WINDOWED_FILE_COMPARISON), so it
 * names no window. Empty without an edge.
 * @param {LinearComparisonResolvedEdge | undefined} edge
 * @returns {ComparisonPairDisplay | {}}
 */
const edgePairDisplay = (edge) => (edge?.queryCard !== undefined && edge.subjectCard !== undefined
  ? { queryCard: edge.queryCard, subjectCard: edge.subjectCard } : {});

/**
 * @template {{ edges?: unknown, errors?: unknown, error?: unknown }} S
 * @param {S | null | undefined} snapshot The Generate run's plan (`resolveLinearComparisonPlan`, or the
 *   snapshot its caller passed), checked here.
 * @returns {S}
 */
export const requireLinearComparisonPlanSnapshot = (snapshot) => {
  if (!snapshot || !Array.isArray(snapshot.edges)) {
    throw new Error('A resolved Linear comparison plan is required.');
  }
  const issue = Array.isArray(snapshot.errors) ? snapshot.errors[0] : null;
  if (issue || String(snapshot.error || '').trim()) {
    // A LOSATP-mode issue names the first Upload pair, when the plan has one.
    const edge = snapshot.edges.find((/** @type {LinearComparisonResolvedEdge} */ item) => item?.id && item.id === issue?.edgeId)
      || (issue?.code === 'selected-losat-requires-pairwise'
        ? snapshot.edges.find((/** @type {LinearComparisonResolvedEdge} */ item) => item?.source === 'upload') : undefined);
    throw diagnosticError('COMPARISON_INPUT', {
      reason: PLAN_ISSUE_REASONS[issue?.code] || 'PAIR_TOPOLOGY', ...edgePairDisplay(edge)
    });
  }
  return snapshot;
};

/** @param {LinearComparisonResolution | null | undefined} snapshot */
const orderedComparisonPlanEdges = (snapshot) => (
  (Array.isArray(snapshot?.edges) ? snapshot.edges : [])
    .slice()
    .sort((left, right) => Number(left?.ordinal) - Number(right?.ordinal))
);

/**
 * @param {unknown} queryRecordIndex
 * @param {unknown} subjectRecordIndex
 */
const comparisonEndpointKey = (queryRecordIndex, subjectRecordIndex) => (
  `${Number(queryRecordIndex)}->${Number(subjectRecordIndex)}`
);

/**
 * The resource id of an edge's protein comparison table. The analysis that writes the table and every later
 * request that reads it back from the committed Session use this id, so the Worker keeps the table's cache token
 * and the render stages keyed by it are reused (OV-1049).
 * @param {LinearComparisonResolvedEdge} edge
 */
const proteinComparisonResourceId = (edge) => `comparison-canonical-protein-${edge.ordinal + 1}`;
// The resource ids of the typed analysis results, for the same reason: the analysis and the committed file name
// each result alike.
const ORTHOGROUP_RESULT_RESOURCE_ID = 'comparison-canonical-orthogroups-1';
const COLLINEARITY_RESULT_RESOURCE_ID = 'comparison-canonical-collinearity-1';

/**
 * @param {{
 *   comparison: { kind?: unknown, canonicalTsv?: unknown, text?: unknown },
 *   edge: LinearComparisonResolvedEdge, resources: ResourceBuilder
 * }} input
 */
const addResolvedComparisonResource = ({
  comparison,
  edge,
  resources
}) => {
  if (comparison.kind === 'precomputedProteinComparison') {
    // The table is the Python canonical TSV text of the analysis helper, written unchanged.
    const resourceId = proteinComparisonResourceId(edge);
    return {
      kind: 'precomputedProteinComparison',
      resourceId: resources.addText(resourceId, 'canonical-tsv', `${resourceId}.tsv`, comparison.canonicalTsv),
      encoding: 'canonicalTsv',
      queryRecordIndex: edge.queryIndex,
      subjectRecordIndex: edge.subjectIndex
    };
  }
  if (comparison.kind !== 'nucleotideBlast') {
    throw new Error(`Unsupported resolved comparison kind for '${edge.edgeKey}'.`);
  }
  const resourceId = `comparison-resolved-${edge.ordinal + 1}`;
  return {
    kind: 'nucleotideBlast',
    resourceId: resources.addText(
      resourceId,
      'nucleotide-blast',
      `${resourceId}.tsv`,
      String(comparison.text || '')
    ),
    queryRecordIndex: edge.queryIndex,
    subjectRecordIndex: edge.subjectIndex,
    // A LOSAT result holds no file the user gave: the comparison is named by its records (OV-3557).
    sourceName: null
  };
};

/** @param {{ comparison: RequestCanonicalComparison, edge: LinearComparisonResolvedEdge, resources: ResourceBuilder }} input */
const addPersistedProteinComparisonResource = ({
  comparison,
  edge,
  resources
}) => ({
  kind: 'precomputedProteinComparison',
  resourceId: resources.addFile(
    proteinComparisonResourceId(edge),
    canonicalComparisonResourceKind(comparison),
    comparison.file
  ),
  encoding: String(comparison.encoding || 'canonicalTsv'),
  queryRecordIndex: edge.queryIndex,
  subjectRecordIndex: edge.subjectIndex
});

/** @param {{ comparison: RequestCanonicalComparison, index: number, resources: ResourceBuilder }} input */
const addCanonicalInputProteinComparisonResource = ({
  comparison,
  index,
  resources
}) => ({
  kind: 'precomputedProteinComparison',
  resourceId: resources.addFile(
    `comparison-canonical-input-protein-${index + 1}`,
    canonicalComparisonResourceKind(comparison),
    comparison.file
  ),
  encoding: String(comparison.encoding || 'canonicalTsv'),
  queryRecordIndex: Number(comparison.queryRecordIndex),
  subjectRecordIndex: Number(comparison.subjectRecordIndex),
  // A table that holds no protein matches stays one (OV-3574).
  ...(comparison.proteinMatches === false ? { proteinMatches: /** @type {const} */ (false) } : {})
});

/**
 * The comparisons of an empty plan (No comparison, or no pairs): none, except a LOSATP Pairwise search over adjacent
 * rows of two or more records that has no pair to compare (every record in one row). It is stored as asked, the
 * pipeline of mode `pairwise` without pairs and with the draft's settings, as the CLI stores it
 * (`stored_protein_result_request`, OV-3566): a Load keeps the mode, and a render of it compares no pair, so it runs
 * no LOSAT.
 * @param {{ state: RequestState, drawing: RequestDrawing, snapshot: LinearComparisonResolution,
 *   recordCount: number }} input
 * @returns {{ kind: 'generatedProteinComparison', mode: 'pairwise', pairs: never[],
 *   settings: ReturnType<typeof generatedProteinSettings> }[]}
 */
const pairlessComparisons = ({ state, drawing, snapshot, recordCount }) => (
  snapshot.mode === LINEAR_COMPARISON_MODES.ADJACENT && snapshot.defaultSource === LINEAR_COMPARISON_SOURCES.LOSAT
  && drawing.losatProgram?.value === 'blastp' && recordCount > 1
  && String(drawing.losat?.blastp?.mode || '').trim().toLowerCase() === 'pairwise'
    ? [{
        kind: 'generatedProteinComparison', mode: 'pairwise', pairs: [],
        settings: generatedProteinSettings(drawing, state.losatExecution)
      }]
    : []
);

/**
 * @param {{ state: RequestState, drawing: RequestDrawing, filesData: RequestFilesData,
 *   resources: ResourceBuilder, comparisonPlanSnapshot: LinearComparisonResolution | null,
 *   resolvedComparisons?: Record<string, any>[], recordCount: number }} input
 */
const buildComparisons = ({
  state,
  drawing,
  filesData,
  resources,
  comparisonPlanSnapshot,
  resolvedComparisons = [],
  recordCount
}) => {
  const mode = requestDrawingMode(drawing);
  if (mode !== 'linear') return [];
  const snapshot = requireLinearComparisonPlanSnapshot(comparisonPlanSnapshot);
  const edges = orderedComparisonPlanEdges(snapshot);
  // The plan is the permission boundary. Do not inspect dormant uploads,
  // committed artifacts, or generated-protein metadata for an empty plan.
  if (snapshot.mode === 'none' || edges.length === 0) {
    return pairlessComparisons({ state, drawing, snapshot, recordCount });
  }

  const comparisons = [];
  /** @type {RequestComparisonRef[]} */
  const metadataComparisons = [];
  const uploadsByEdgeId = new Map(
    (Array.isArray(filesData.linearComparisons) ? filesData.linearComparisons : [])
      .filter((binding) => binding?.file)
      .map((binding) => [String(binding.id || ''), binding])
  );
  const resolvedByEdgeKey = new Map();
  (Array.isArray(resolvedComparisons) ? resolvedComparisons : []).forEach((comparison) => {
    const edgeKey = String(comparison?.edgeKey || '').trim();
    if (!edgeKey) return;
    if (resolvedByEdgeKey.has(edgeKey)) {
      throw new Error(`Multiple resolved comparison results were produced for '${edgeKey}'.`);
    }
    resolvedByEdgeKey.set(edgeKey, comparison);
  });
  const resolvedAnalysisArtifacts = new Map();
  (Array.isArray(resolvedComparisons) ? resolvedComparisons : []).forEach((comparison) => {
    if (!['orthogroupResult', 'collinearityResult'].includes(comparison?.kind)) return;
    if (resolvedAnalysisArtifacts.has(comparison.kind)) {
      throw new Error(`Multiple resolved ${comparison.kind} artifacts were produced.`);
    }
    const expectedValueKind = comparison.kind === 'collinearityResult'
      ? 'result'
      : 'orthogroupResult';
    const typedResource = comparison.typedResource;
    if (
      !typedResource
      || typeof typedResource !== 'object'
      || Array.isArray(typedResource)
      || typedResource.schema !== 3
      || typedResource.kind !== expectedValueKind
      || !Object.prototype.hasOwnProperty.call(typedResource, 'value')
    ) {
      throw new Error(`Resolved ${comparison.kind} metadata is not a canonical typed resource.`);
    }
    resolvedAnalysisArtifacts.set(comparison.kind, typedResource);
  });

  const persistedCanonicalComparisons = Array.isArray(filesData.linearCanonicalComparisons)
    ? filesData.linearCanonicalComparisons
    : [];
  const persistedGeneratedComparison = persistedCanonicalComparisons.find(
    (comparison) => comparison?.kind === 'generatedProteinComparison'
  );
  const activeProteinPipeline = (
    snapshot.hasLosatIntent === true && drawing.losatProgram?.value === 'blastp'
  );
  const persistedCanonicalInputs = persistedCanonicalComparisons.filter(
    (comparison) => comparison?.canonicalInput === true
  );
  const persistedMetadata = persistedCanonicalComparisons.filter((comparison) => (
    (
      (
        comparison?.kind === 'orthogroupResult'
        && String(drawing.losat?.blastp?.mode || '').trim().toLowerCase() === 'orthogroup'
      ) || (
        comparison?.kind === 'collinearityResult'
        && String(drawing.losat?.blastp?.mode || '').trim().toLowerCase() === 'collinear'
      )
    ) && activeProteinPipeline && comparison.canonicalInput !== true
  ));
  let hasResolvedProteinAnalysis = false;
  [
    ...(resolvedAnalysisArtifacts.size === 0 ? persistedCanonicalInputs : []),
    ...(resolvedAnalysisArtifacts.size === 0 ? persistedMetadata : [])
  ].forEach((comparison, index) => {
    if (!comparison.file) return;
    if (comparison.kind === 'orthogroupResult') {
      metadataComparisons.push({
        kind: 'orthogroupResult',
        resourceId: resources.addFile(
          ORTHOGROUP_RESULT_RESOURCE_ID,
          canonicalComparisonResourceKind(comparison),
          comparison.file
        ),
        encoding: String(comparison.encoding || 'canonicalJson')
      });
      if (comparison.canonicalInput !== true) hasResolvedProteinAnalysis = true;
      return;
    }
    if (comparison.kind === 'collinearityResult') {
      metadataComparisons.push({
        kind: 'collinearityResult',
        resourceId: resources.addFile(
          COLLINEARITY_RESULT_RESOURCE_ID,
          canonicalComparisonResourceKind(comparison),
          comparison.file
        ),
        encoding: String(comparison.encoding || 'canonicalJson'),
        valueKind: String(comparison.valueKind || 'result')
      });
      if (comparison.canonicalInput !== true) hasResolvedProteinAnalysis = true;
      return;
    }
    if (comparison.kind !== 'precomputedProteinComparison') return;
    const queryRecordIndex = Number(comparison.queryRecordIndex);
    const subjectRecordIndex = Number(comparison.subjectRecordIndex);
    if (
      !Number.isInteger(queryRecordIndex) ||
      !Number.isInteger(subjectRecordIndex) ||
      !filesData.linearSeqs?.[queryRecordIndex] ||
      !filesData.linearSeqs?.[subjectRecordIndex]
    ) return;
    metadataComparisons.push(addCanonicalInputProteinComparisonResource({
      comparison,
      index,
      resources
    }));
  });
  resolvedAnalysisArtifacts.forEach((typedResource, kind) => {
    const collinearity = kind === 'collinearityResult';
    const resourceId = collinearity
      ? COLLINEARITY_RESULT_RESOURCE_ID
      : ORTHOGROUP_RESULT_RESOURCE_ID;
    metadataComparisons.push({
      kind,
      resourceId: resources.addJson(
        resourceId,
        canonicalComparisonResourceKind({ kind }),
        `${resourceId}.json`,
        typedResource
      ),
      encoding: 'canonicalJson',
      ...(collinearity ? { valueKind: 'result' } : {})
    });
    hasResolvedProteinAnalysis = true;
  });

  const persistedProteinByEdgeKey = new Map();
  const persistedProteinByEndpoints = new Map();
  if (activeProteinPipeline && resolvedAnalysisArtifacts.size === 0) {
    persistedCanonicalComparisons
      .filter((comparison) => (
        comparison?.kind === 'precomputedProteinComparison' &&
        comparison.canonicalInput !== true &&
        comparison.file
      ))
      .forEach((comparison) => {
        const edgeKey = String(comparison.edgeKey || '').trim();
        if (edgeKey && !persistedProteinByEdgeKey.has(edgeKey)) {
          persistedProteinByEdgeKey.set(edgeKey, comparison);
        }
        const endpointKey = comparisonEndpointKey(
          comparison.queryRecordIndex,
          comparison.subjectRecordIndex
        );
        if (!persistedProteinByEndpoints.has(endpointKey)) {
          persistedProteinByEndpoints.set(endpointKey, comparison);
        }
      });
  }

  let hasPrecomputedProteinComparisons = false;
  for (const edge of edges) {
    if (
      !Number.isInteger(edge?.ordinal) ||
      !Number.isInteger(edge?.queryIndex) ||
      !Number.isInteger(edge?.subjectIndex) ||
      !String(edge?.edgeKey || '').trim()
    ) {
      throw new Error('The resolved Linear comparison plan contains an invalid edge.');
    }
    if (edge.source === 'upload') {
      const upload = uploadsByEdgeId.get(String(edge.id || ''));
      if (!upload?.file) {
        throw diagnosticError('COMPARISON_INPUT', {
          reason: 'BLAST_TSV_REQUIRED', queryRecordIndex: edge.queryIndex, subjectRecordIndex: edge.subjectIndex,
          ...edgePairDisplay(edge)
        });
      }
      const resourceId = `comparison-nucleotide-${edge.ordinal + 1}`;
      comparisons.push({
        kind: 'nucleotideBlast',
        resourceId: resources.addFile(resourceId, 'nucleotide-blast', upload.file),
        queryRecordIndex: edge.queryIndex,
        subjectRecordIndex: edge.subjectIndex,
        ...uploadedComparisonSourceName(upload.file, upload.loadedSourceName)
      });
      continue;
    }
    if (edge.source !== 'losat') {
      throw new Error(`Unsupported comparison source for '${edge.edgeKey}'.`);
    }
    const resolved = resolvedByEdgeKey.get(edge.edgeKey);
    if (resolved) {
      const descriptor = addResolvedComparisonResource({
        comparison: resolved,
        edge,
        resources
      });
      comparisons.push(descriptor);
      if (descriptor.kind === 'precomputedProteinComparison') {
        hasPrecomputedProteinComparisons = true;
      }
      continue;
    }
    if (activeProteinPipeline) {
      const persisted = persistedProteinByEdgeKey.get(edge.edgeKey) ||
        persistedProteinByEndpoints.get(comparisonEndpointKey(edge.queryIndex, edge.subjectIndex));
      if (persisted) {
        comparisons.push(addPersistedProteinComparisonResource({
          comparison: persisted,
          edge,
          resources
        }));
        hasPrecomputedProteinComparisons = true;
      }
    }
  }

  const activeLosatEdges = edges.filter((edge) => edge.source === 'losat');
  const selectedPairwiseLosat = (
    snapshot.mode === 'selected' &&
    activeProteinPipeline &&
    String(drawing.losat?.blastp?.mode || '').trim().toLowerCase() === 'pairwise'
  );
  const shouldEmitResolvedProteinMarker = (
    activeProteinPipeline &&
    activeLosatEdges.length > 0 &&
    (hasPrecomputedProteinComparisons || hasResolvedProteinAnalysis)
  );
  const shouldGenerateSelectedProteinPairs = (
    selectedPairwiseLosat &&
    activeLosatEdges.length > 0 &&
    !hasPrecomputedProteinComparisons
  );
  const shouldGenerateAdjacentProteinPipeline = (
    snapshot.mode === 'adjacent' &&
    activeProteinPipeline &&
    activeLosatEdges.length > 0 &&
    !hasPrecomputedProteinComparisons
  );
  comparisons.push(...metadataComparisons);
  if (shouldEmitResolvedProteinMarker || shouldGenerateSelectedProteinPairs || shouldGenerateAdjacentProteinPipeline) {
    const mode = shouldEmitResolvedProteinMarker
      ? LOSATP_NO_SEARCH_MODE
      : selectedPairwiseLosat
        ? 'pairwise'
        : String(drawing.losat?.blastp?.mode || persistedGeneratedComparison?.mode || 'orthogroup');
    comparisons.push({
      kind: 'generatedProteinComparison',
      mode,
      pairs: mode === 'pairwise'
        ? activeLosatEdges.map((edge) => ({
            queryRecordIndex: edge.queryIndex,
            subjectRecordIndex: edge.subjectIndex
          }))
        : [],
      settings: generatedProteinSettings(
        drawing,
        state.losatExecution,
        persistedGeneratedComparison?.settings || {}
      )
    });
  }
  return comparisons;
};

/**
 * The request's layout. A Linear drawing's Similarity alignment plan and record translations are its own artifact's
 * (OV-3532): `state` is the state of the drawing the request projects (`requestStateOfDrawing` in artifact-slot.js).
 * @param {RequestState & { similarityAlignmentPlan?: ExportRef<unknown>, linearRecordTranslations?: ExportRef<unknown> }} state
 * @param {RequestDrawing} drawing
 * @param {{ recordKey: string, presentation: { gridRow?: number | null } }[]} [records]
 * @param {readonly string[]} [drawnIdentities] Circular: the identities of the drawn records, in drawing order.
 * @returns {CanonicalRenderRequest['layout']}
 */
const buildLayout = (state, drawing, records = [], drawnIdentities = []) => {
  const mode = requestDrawingMode(drawing);
  if (mode === 'linear') {
    const recordKeys = records.map((record) => requireCanonicalText(
      record.recordKey,
      'renderRequest.records[].recordKey'
    ));
    const plan = canonicalSimilarityAlignment(
      state.similarityAlignmentPlan?.value ?? null,
      recordKeys,
      'renderRequest.layout.similarityAlignment'
    );
    // The page's translations may name records the draft no longer draws, or
    // lack one the draft added; the request carries one per drawn record.
    const stored = state.linearRecordTranslations?.value;
    const translations = canonicalRecordTranslations(
      Array.isArray(stored) && stored.length ? recordTranslationsFor(stored, recordKeys) : stored || [],
      recordKeys,
      'renderRequest.layout.recordTranslations',
      { requireCoverage: plan !== null }
    );
    if (!drawing.linearRecordLayoutEnabled?.value &&
        !records.some((record) => record.presentation.gridRow != null) &&
        plan === null && translations.length === 0) return {};
    return {
      recordGapPx: draftLinearRecordGap(drawing.linearRecordGap?.value),
      multiRecordPositions: null,
      recordTranslations: translations,
      similarityAlignment: plan
    };
  }
  if (!drawing.form.multi_record_canvas) return {};
  // A Record Order row names a record its read card names by request key until the read's placement names it by its
  // identity; the request places it as the placement does (`placeNamedCardRecords`).
  const adv = drawing.recordsNamed.length === 0 ? drawing.adv : {
    ...drawing.adv,
    multi_record_positions: placeNamedCardRecords({ recordsOff: [], selector: '', positions: drawing.adv.multi_record_positions },
      drawing.recordsNamed, circularRecordEntries(drawing.circularRecordList.value)).choices.positions
  };
  return /** @type {CanonicalCircularLayout} */ ({
    ...Object.fromEntries(Object.entries(CIRCULAR_MULTI_RECORD_LAYOUT)
      .map(([field, project]) => [field, project(adv, drawnIdentities)])),
    ...oneCircleRequestLayout(drawing.adv)
  });
};

// A draft without a per-feature edit field (a Session written by the CLI, the
// Python API, or the Gallery publication) takes the request projection's
// value for it. Gallery publication and Session Load both read edits this way
// (OV-216, OV-220).
const PROJECTED_FEATURE_EDIT_FIELDS = ['featureOverrides', 'featureVisibilityManualRules', 'labelOverrideRows'];
/**
 * @param {unknown} draft A stored feature-edit draft, unvalidated; a draft of no object is read as none.
 * @param {{ semanticFeatureState?: Record<string, any> } | null | undefined} projection
 * @returns {Record<string, any>}
 */
export const featureEditsOverProjection = (draft, projection) => {
  const saved = draft && typeof draft === 'object' ? draft : {};
  const projected = projection?.semanticFeatureState || {};
  return {
    ...saved,
    ...Object.fromEntries(PROJECTED_FEATURE_EDIT_FIELDS.filter((field) => !Object.hasOwn(saved, field)
      && projected[field] !== undefined).map((field) => [field, projected[field]]))
  };
};

/** @param {unknown} value */
const publicationClone = (value) => value === undefined ? undefined : JSON.parse(JSON.stringify(value));
/**
 * @template T
 * @param {T} value
 * @returns {ExportRef<T>}
 */
const publicationRef = (value) => ({ value });
/** @param {Pick<RequestRecordView, 'selector'> | null | undefined} record */
const canonicalRecordSelector = (record) => {
  const selector = record?.selector;
  if (selector?.kind === 'recordId') return String(selector.value || '');
  if (selector?.kind === 'recordIndex') return `#${Number(selector.index) + 1}`;
  return null;
};
/**
 * The flat draft a Gallery Session's request is rebuilt from, as
 * `buildCanonicalRequestState` reads it: unvalidated, each leaf passed on or
 * converted where it is read.
 * @typedef {{
 *   colors?: unknown, colorsAreOverrides?: unknown, palette?: unknown,
 *   linearRecordLayout?: UnvalidatedFields<'enabled' | 'recordGap' | 'rows'>,
 *   circularConservation?: unknown, losat?: UnvalidatedFields<string>, filterMode?: unknown,
 *   blacklistText?: unknown, losatProgram?: unknown, form?: unknown, adv?: unknown, rules?: unknown,
 *   whitelist?: unknown, qualifierPriorityRules?: unknown, linearComparisonPlan?: unknown,
 *   annotationSets?: unknown, recordDisplayDrafts?: unknown, featurePlacementOverrides?: unknown
 * }} RequestStateDraftView
 */
/**
 * The Legend row edits and canvas padding of a Gallery Session's drawing, as Load installs them in its paint and canvas
 * slices (`applyDrawingEditorData`, `CANVAS_SLICE.install`), for the one projection of them (`requestLegendEditLeaves`):
 * the listed, dormant and deleted rows read as Load reads them (`readStoredLegendRows`), whether the order is the
 * user's (a Session that does not say has it derived from its rows, as Load does: `isLegendOrderEdited`), and the
 * padding as the canvas draws it (`normalizeCanvasPadding`). The rule rows are keyed as Generate keys them
 * (`drawingDrawnResults`): over what each Result draws, from the Session's feature catalog (`editorState.featureCatalog`,
 * admitted with the Results' names when a key reads it), and Python's rows of each Result, read from the Result's SVG
 * as stored (`pythonRowsOfResults`, as Generate reads the drawing's Results), with the line Python drew each swatch
 * with; a row only another Result of a batch draws is one of Python's rows (OV-4481). Its lists are read by row key
 * (`captionRows: false`): every document the rebuild reads is at
 * the current version (the publication's admit sets it; `validateEnvelope` refuses any other), and a reading by
 * caption differs from one by key only for two entries of one caption or of one key, which a Session 46 editor could
 * not write.
 * @param {Parameters<typeof buildCanonicalRequestState>[0]['session']} session
 * @param {string} mode
 */
const storedLegendEdits = (session, mode) => {
  const slice = session?.modes?.[mode];
  const legend = isPlainObject(slice?.editorState?.legend) ? slice.editorState.legend : {};
  const sessionLegend = isPlainObject(session?.editorState?.legend) ? session.editorState.legend : {};
  const inventory = /** @type {PythonLegendKey[]} */ (readStoredLegendTexts(sessionLegend.originalOrder, 'legend.originalOrder'));
  /** @type {{ name: unknown, content: unknown }[]} The Session's Results as stored: each one's name and SVG text. */
  const results = (Array.isArray(session?.results) ? session.results : []).map((result) => (
    isPlainObject(result) ? { name: result.name, content: result.content } : { name: undefined, content: undefined }));
  const rows = readStoredLegendRows(legend, {
    repairs: null, path: `modes.${mode}.editorState.legend`,
    captionRows: false,
    inventory: new Set(readStoredLegendTexts(legend.originalOrder, 'legend.originalOrder')),
    overrides: normalizeLegendColorOverrides(legend.colorOverrides)
  });
  const orderEdited = typeof legend.orderEdited === 'boolean' ? legend.orderEdited : isLegendOrderEdited(rows.entries, inventory);
  return {
    state: { originalLegendOrder: publicationRef(inventory), extractedFeatures: publicationRef([]),
      displayedResultMetadata: () => null, results: publicationRef(results),
      featureCatalog: publicationRef(session?.editorState?.featureCatalog ?? null) },
    drawing: {
      legendEntries: publicationRef(rows.entries),
      dormantLegendEntries: publicationRef(rows.dormantEntries),
      deletedLegendEntries: publicationRef(rows.deletedEntries),
      legendOrderEdited: publicationRef(orderEdited),
      canvasPadding: normalizeCanvasPadding(slice?.ui?.canvasPadding)
    }
  };
};
// A Gallery Session's request inputs: the project inputs, mode and artifacts
// as `state`, the settings and edits as the drawing the request reads, and the
// per-feature edits of that drawing as the draft stores them (`features`).
/**
 * @param {{
 *   session: { features?: unknown, renderRequest?: { records?: RequestRecordView[] } | null, results?: unknown,
 *     ui?: UnvalidatedFields<'cInputType' | 'lInputType'>,
 *     editorState?: { legend?: UnvalidatedFields<'originalOrder'>, featureCatalog?: unknown },
 *     modes?: Partial<Record<string, { editorState?: { legend?: UnvalidatedFields<'entries' | 'orderEdited' | 'deletedEntries'
 *       | 'dormantEntries' | 'originalOrder' | 'colorOverrides'> },
 *       ui?: { canvasPadding?: Readonly<Partial<Record<string, unknown>>> } }>> } | null | undefined,
 *   projection: ReturnType<typeof projectCanonicalSessionRequest>,
 *   config: RequestStateDraftView,
 *   paletteDefinitions: Readonly<Record<string, Record<string, string>>>
 * }} input The Session (version 31-33 or 39, its request read), the projection of that request, the draft
 *   its migration rebuilt, and the app's palettes (`normalizePaletteDefinitions` of
 *   gbdraw/web/gallery/palettes/palettes.json, as app/palettes.js loads them), whose type colors, under the draft's
 *   own colors, the rule rows are keyed in (`appliedFeatureColors`), as Generate keys them.
 * @returns {{ state: Record<string, any>, drawing: RequestDrawing, features: Record<string, unknown> }}
 */
export const buildCanonicalRequestState = ({ session, projection, config, paletteDefinitions }) => {
  // The request keeps the tables it was written with, not the files bound as
  // their inputs (OV-367).
  const canonicalPublicationFiles = { ...projection.requestTableFiles };
  /** @param {unknown} colors */
  const pythonColors = (colors) => Object.fromEntries(Object.entries(colors || {}).filter(
    ([key]) => !key.startsWith('collinear_block_')).sort(([left], [right]) => left.localeCompare(right)));
  const activeColors = pythonColors(config?.colors);
  const colorOverridesChanged = config?.colorsAreOverrides === true
    && JSON.stringify(activeColors) !== JSON.stringify(pythonColors(projection.config?.colors));
  if (colorOverridesChanged) delete canonicalPublicationFiles.d_color;
  const features = featureEditsOverProjection(session?.features, projection), layout = config?.linearRecordLayout || {};
  /** @type {{ similarityAlignment?: unknown, recordTranslations?: unknown }} */
  const canonicalLayout = projection.config?.linearRecordLayout || {};
  const palette = String(config?.palette || 'default');
  const conservation = publicationClone(config?.circularConservation || {
    enabled: false, reference: 'auto', labels: '', series: []
  });
  const stateRefs = {
    paletteDefinitions, appliedPaletteName: palette, appliedPaletteColors: config?.colors || {}, editableLabels: [],
    similarityAlignmentPlan: canonicalLayout.similarityAlignment || null,
    linearRecordTranslations: publicationClone(canonicalLayout.recordTranslations || [])
  };
  const drawingRefs = {
    // The drawing's input type: its mode's Session 48 field, else the request's.
    inputType: (projection.mode === 'linear' ? session?.ui?.lInputType : session?.ui?.cInputType) || projection.inputType,
    // The records of the Circular cards: the caller reads them (`readCircularSourceRecords`), as Generate does
    // (D-13); none are seeded from the committed request.
    circularRecordList: [],
    currentColors: colorOverridesChanged ? activeColors : config.colors || {},
    selectedPalette: palette, featureVisibilityRules: publicationClone(features.featureVisibilityManualRules || []),
    filterMode: config.filterMode || 'None', manualBlacklist: String(config.blacklistText || ''),
    canonicalLabelOverrideRows: publicationClone(features.labelOverrideRows || []),
    losatProgram: config.losatProgram || 'blastn',
    linearRecordLayoutEnabled: Boolean(layout.enabled),
    linearRecordGap: readLinearRecordGap(layout.recordGap).value
  };
  /** @param {Record<string, any>} values */
  const refsOf = (values) => Object.fromEntries(Object.entries(values).map(([key, value]) => [key, publicationRef(value)]));
  // How LOSAT runs is app-level (`state.losatExecution`): the request's thread
  // count, which the projection puts in `config.losat`, over the defaults.
  const savedLosat = config?.losat && typeof config.losat === 'object' ? config.losat : {};
  const legendEdits = storedLegendEdits(session, projection.mode);
  const losatExecution = Object.fromEntries(Object.entries(createDefaultLosatExecution())
    .map(([field, value]) => [field, Object.hasOwn(savedLosat, field) ? savedLosat[field] : value]));
  return { features, state: { ...refsOf(stateRefs), ...legendEdits.state, canonicalPublicationFiles, losatExecution }, drawing: {
    ...refsOf(drawingRefs), ...legendEdits.drawing,
    // The drawing's mode, a constant as a `DrawingState`'s (`requestDrawingMode`).
    mode: projection.mode,
    form: config.form || {}, adv: config.adv || {},
    manualSpecificRules: publicationClone(config.rules || []), manualWhitelist: publicationClone(config.whitelist || []), manualPriorityRules: publicationClone(config.qualifierPriorityRules || []),
    featureOverrides: publicationClone(features.featureOverrides || {}),
    labelTextBulkOverrides: publicationClone(features.labelTextBulkOverrides || {}),
    circularConservation: conservation, losat: publicationClone(config.losat || { blastp: {} }),
    linearRecordRows: publicationClone(layout.rows || []), linearComparisonPlan: normalizeLinearComparisonPlan(config.linearComparisonPlan),
    annotationSets: publicationClone(config.annotationSets || []),
    recordDisplayDrafts: publicationClone(config.recordDisplayDrafts || []),
    featurePlacementOverrides: publicationClone(config.featurePlacementOverrides || {}),
    // The records File cards name of their files, as the projection reads them from the request (OV-3531): the
    // rebuild draws the records the request draws. The published draft does not hold them (`publicationConfig`).
    recordsNamed: readNamedCardRecords(projection.config?.recordsNamed)
  } };
};
// PD-OI-104 rev 5, D-199 (PQ-1 B): the GC, skew and Depth parts the last
// Generate built, also those its draft hid, kept unsaved beside the committed
// request so that a live show re-inserts them as Generate would draw them.
/**
 * A slot of a kept plan: its request entry (a slot object, or the spec string
 * a Python API request states), its id, renderer and own dinucleotide as the
 * slot parser reads the entry, whether it lies before the Axis, and the
 * slot as read (what Generate's Overlay check reads).
 * @typedef {{ readonly id: string, readonly payload: TrackSlotEntry, readonly renderer: string,
 *   readonly nt: unknown, readonly before: boolean, readonly read: OverlayCheckRow }} KeptSlot
 */
/** @typedef {string | CanonicalCircularTrackSlot | CanonicalLinearTrackSlot} TrackSlotEntry */
/**
 * A plan's slots (null: no explicit slots) and whether its Axis index is
 * null, which Python reads as "each slot's own side".
 * @typedef {{ readonly slots: readonly KeptSlot[] | null, readonly axisNull: boolean }} KeptPlan
 */
/**
 * The Depth parts of a Generate: its series, their resources (the descriptors,
 * by reference, so each keeps its File) and original names. `bindings` is the
 * loaded Web input inventory (`webFiles.bindings`): only a Session's committed
 * Web file record has one, and a Generate's has none.
 * @typedef {{ readonly depthTracks: readonly Record<string, unknown>[],
 *   readonly resources: Readonly<Record<string, RawSessionResourceDescriptor>>,
 *   readonly originalNames: Readonly<Record<string, string>>,
 *   readonly bindings?: WebFileBindings }} KeptDepth
 */
/**
 * @typedef {object} KeptTrackParts
 * @property {boolean | null} drawnStack The Use custom stack switch the request was built with; for parts
 *   completed from a loaded Session, what the request shows (`requestDrawnStack`); null: a Circular request
 *   with slots, which does not show it (only hides apply, D-212).
 * @property {{ readonly drawn: KeptPlan, readonly other: KeptPlan | null }} plans The plan of that switch and of
 *   the other one, every GC, skew and Depth row on except a row Hide GC Content or Hide GC Skew hid (PQ-4 A).
 * @property {KeptDepth | null} depth
 * @property {ReadonlySet<string>} waiting The Circular rows a live Hide GC Content or Hide GC Skew removed: they
 *   wait for Generate when the hide is turned off by hand (PQ-4 A); an Undo of a step that changed the hide
 *   takes them out (`state.undoneTrackHides`), so it returns them at once.
 */
/** @type {WeakMap<object, KeptTrackParts>} */
const keptTrackParts = new WeakMap();
const KEPT_TRACK_PARTS_ROOT = 'keptTrackParts';
const LIVE_RESOURCES_ROOT = 'resources';
/**
 * The kept track parts of a committed request, by the request object: a
 * clone (Save, Load) has none.
 * @param {unknown} request @returns {KeptTrackParts | null}
 */
export const keptTrackPartsOf = (request) => (
  request && typeof request === 'object' ? keptTrackParts.get(toRaw(request)) ?? null : null
);
/**
 * Gives the request a live apply commits the kept parts of the request it
 * replaced, or those the apply wrote.
 * @param {object} from @param {object} to @param {readonly LiveSettingWrite[]} writes
 */
export const carryKeptTrackParts = (from, to, writes) => {
  const written = writes.find(([path]) => path[0] === KEPT_TRACK_PARTS_ROOT);
  const parts = written ? /** @type {KeptTrackParts} */ (written[1]) : keptTrackPartsOf(from);
  if (parts) keptTrackParts.set(toRaw(to), parts);  const loaded = loadedStackSwitches.get(toRaw(from));
  if (loaded !== undefined) loadedStackSwitches.set(toRaw(to), loaded);
};
/**
 * The Use custom stack switch as it stood at Load, beside a loaded Circular
 * request with slots, which does not show the switch it was drawn with
 * (`requestDrawnStack`). The drawn switch stays unknown (D-212); a draft
 * switch changed from this value waits whole (D-214 B). Unsaved, carried with
 * the request by `carryKeptTrackParts`.
 * @type {WeakMap<object, boolean>}
 */
const loadedStackSwitches = new WeakMap();
/**
 * Records, at Load, the Use custom stack switch of the loaded draft beside a
 * loaded Circular request with slots (`loadedStackSwitches`).
 * @param {CommittedCanonicalSession} loaded A committed Session Load installs.
 * @param {RequestDrawing} drawing The loaded draft of the drawing whose Session it is.
 */
export const recordLoadedStackSwitch = (loaded, drawing) => {
  const request = loaded.renderRequest;
  if (request.mode !== 'circular' || drawing.mode !== 'circular' || keptTrackPartsOf(request) || requestDrawnStack(request) !== null) return;
  loadedStackSwitches.set(toRaw(request), Boolean(drawing.adv.circular_track_slots_enabled));
};
/** @param {unknown} renderer @returns {'content' | 'skew' | 'depth' | null} */
const trackKindOf = (renderer) => (renderer === 'dinucleotide_content' ? 'content'
  : renderer === 'dinucleotide_skew' ? 'skew' : renderer === 'depth' ? 'depth' : null);
/**
 * A plan's slots with each GC, skew and Depth row on, except a row Hide GC
 * Content or Hide GC Skew turned off (PQ-4 A).
 * @template {{ renderer?: unknown, enabled?: unknown, params?: object | null } | null} T
 * @param {readonly T[]} slots
 * @returns {T[]}
 */
const forcedTrackRows = (slots) => slots.map((slot) => (
  slot && trackKindOf(slot.renderer) && slot.enabled === false && !Object.hasOwn(slot.params || {}, GLOBAL_SUPPRESS_PARAM)
    ? { ...slot, enabled: true } : slot
));
/**
 * A plan from its slot entries, each with the slot it is read as.
 * @param {readonly TrackSlotEntry[] | null} entries
 * @param {readonly (OverlayCheckRow & { readonly id: unknown, readonly renderer: unknown, readonly params?: { readonly nt?: unknown } | null })[]} read
 * @param {number | null | undefined} axisIndex
 * @returns {KeptPlan}
 */
const keptPlanOf = (entries, read, axisIndex) => {
  const axis = Number(axisIndex);
  return {
    slots: entries ? entries.map((payload, index) => ({
      id: String(read[index].id), payload, renderer: String(read[index].renderer), nt: read[index].params?.nt, before: index < axis,
      read: read[index]
    })) : null,
    axisNull: axisIndex === null || axisIndex === undefined
  };
};
/**
 * The plan of a track plan the Web built (`buildTrackPlan`): slot objects.
 * @param {{ circularTrackSlots: unknown[] | null, linearTrackSlots: unknown[] | null,
 *   circularTrackAxisIndex: number | null, linearTrackAxisIndex: number | null }} tracks
 * @param {boolean} circular
 * @returns {KeptPlan}
 */
const builtPlanOf = (tracks, circular) => {
  const slots = /** @type {(CanonicalCircularTrackSlot | CanonicalLinearTrackSlot)[] | null} */ (
    circular ? tracks.circularTrackSlots : tracks.linearTrackSlots);
  return keptPlanOf(slots, slots || [], circular ? tracks.circularTrackAxisIndex : tracks.linearTrackAxisIndex);
};
/** The plan without explicit slots (the default tracks). @type {KeptPlan} */
const NO_TRACK_SLOTS_PLAN = Object.freeze({ slots: null, axisNull: true });
/**
 * Whether the draft's Region Annotation sets are those the committed request
 * draws, by set id (`normalizeAnnotationSets`, the reader Generate uses).
 * @param {unknown} draftSets @param {CanonicalRenderRequest} request
 */
const sameAnnotationSetIds = (draftSets, request) => {
  const committed = request.diagramOptions.annotations?.sets;
  const ids = (/** @type {readonly { id: string }[]} */ sets) => JSON.stringify(sets.map((set) => set.id));
  return ids(normalizeAnnotationSets(/** @type {Parameters<typeof normalizeAnnotationSets>[0]} */ (draftSets)))
    === ids(Array.isArray(committed) ? committed : []);
};
/**
 * The plan of a committed request: its slot entries as it states them, read
 * by the slot parser (`requestTrackSlots`), so a spec string keeps its id.
 * Null when an entry was not read; throws for an entry the parser rejects.
 * @param {CanonicalRenderRequest} request
 * @returns {KeptPlan | null}
 */
const committedPlanOf = (request) => {
  const parsed = requestTrackSlots(request);
  const tracks = request.diagramOptions.tracks;
  const axis = request.mode === 'circular' ? tracks?.circularTrackAxisIndex : tracks?.linearTrackAxisIndex;
  if (!parsed) return NO_TRACK_SLOTS_PLAN;
  return parsed.slots ? keptPlanOf(/** @type {readonly TrackSlotEntry[]} */ (parsed.entries), parsed.slots, axis) : null;
};
/**
 * The kept track parts of a Generate (D-199, D-201): built in the same call as
 * its request, from the same draft and files, so an edit made while Python
 * runs never enters. A plan that cannot be built (no Depth file, an invalid
 * other stack) is null and never fails the Generate.
 * @param {{ drawing: RequestDrawing, filesData: RequestFilesData, recordCount: number,
 *   resolvedCircularConservation: ResolvedConservationEntry[] | undefined, drawnTracks: Parameters<typeof builtPlanOf>[0],
 *   depthRequested: boolean, diagramOptions: Readonly<Record<string, unknown>>, resources: ResourceBuilder }} input
 * @returns {KeptTrackParts}
 */
const buildKeptTrackParts = ({ drawing, filesData, recordCount, resolvedCircularConservation, drawnTracks,
  depthRequested, diagramOptions, resources }) => {
  const mode = requestDrawingMode(drawing);
  const circular = mode === 'circular';
  const [stackKey, slotsKey, axisKey] = circular
    ? ['circular_track_slots_enabled', 'circular_track_slots', 'circular_track_slots_axis_index']
    : ['linear_track_slots_enabled', 'linear_track_slots', 'linear_track_slots_axis_index'];
  const drawnStack = Boolean(drawing.adv[stackKey]);
  const hidden = filesData.hiddenDepth;
  /** @type {RequestFilesData} */
  const files = !hidden ? filesData : 'circular' in hidden
    ? { ...filesData, c_depth: hidden.circular }
    : { ...filesData, linearSeqs: (filesData.linearSeqs || []).map((seq, index) => ({ ...seq, depth: hidden.linear[index] ?? null })) };
  const depthSeriesCount = logicalDepthTrackCountForRequest({ mode, filesData: files, recordCount });
  /** @param {boolean} stackOn @returns {KeptPlan | null} */
  const plan = (stackOn) => {
    try {
      /** @type {Record<string, unknown>} */
      let adv = { ...drawing.adv, [stackKey]: stackOn };
      if (stackOn) {
        // The drawn stack is the one Generate placed in the draft; the other is placed here as Generate places it.
        const placed = stackOn === drawnStack
          ? { slots: drawing.adv[slotsKey], axisIndex: drawing.adv[axisKey] }
          : circular
            ? placeCircularStackForGenerate({ slots: drawing.adv[slotsKey], nt: drawing.adv.nt, trackType: drawing.form.track_type,
                axisIndex: drawing.adv[axisKey], form: drawing.form })
            : placeLinearStackForGenerate({ slots: drawing.adv[slotsKey], nt: drawing.adv.nt, trackLayout: drawing.form.linear_track_layout,
                axisIndex: drawing.adv[axisKey], depthTracks: drawing.adv.depth_tracks || [], depthSeriesCount });
        const rows = forcedTrackRows(/** @type {DepthSlotRow[]} */ (placed.slots || []));
        if (stackOn !== drawnStack) syncDepthSlotLabels({ slots: rows, depthTracks: drawing.adv.depth_tracks, activeCount: depthSeriesCount });
        adv = { ...adv, [slotsKey]: rows, [axisKey]: placed.axisIndex };
      }
      const forced = { ...drawing, form: { ...drawing.form, show_depth: true }, adv };
      return builtPlanOf(buildTrackPlan({ drawing: forced, filesData: files, recordCount, resolvedCircularConservation,
        omitUnsourcedDepth: true }).tracks, circular);
    } catch {
      return null;
    }
  };
  /** @returns {KeptDepth | null} */
  const depth = () => {
    if (depthRequested && Array.isArray(diagramOptions.depthTracks)) {
      const ids = Object.keys(resources.resources).filter((id) => resources.resources[id].kind === 'depth-track-file');
      return {
        depthTracks: /** @type {Record<string, unknown>[]} */ (diagramOptions.depthTracks),
        resources: Object.fromEntries(ids.map((id) => [id, resources.resources[id]])),
        originalNames: Object.fromEntries(ids.filter((id) => resources.resourceOriginalNames[id])
          .map((id) => [id, resources.resourceOriginalNames[id]]))
      };
    }
    try {
      const builder = createResourceBuilder();
      /** @type {{ depthTracks?: unknown }} */
      const options = {};
      buildDepthResources({ drawing, filesData: files, resources: builder, diagramOptions: options, recordCount });
      return Array.isArray(options.depthTracks)
        ? { depthTracks: /** @type {Record<string, unknown>[]} */ (options.depthTracks), resources: builder.resources, originalNames: builder.resourceOriginalNames }
        : null;
    } catch {
      return null;
    }
  };
  return {
    drawnStack,
    plans: { drawn: plan(drawnStack) ?? builtPlanOf(drawnTracks, circular), other: plan(!drawnStack) },
    depth: depth(),
    waiting: new Set()
  };
};
// `recordDisplayRows` are the record display rows of the draft sources
// (`recordDisplayControls.allRows`); the caller reads them from the owner that
// the composition root wires, never from `state` (R13).
/**
 * The row of a record that a split of a File card makes (the request builder's split and the Rotate popup's).
 * While Arrange in rows is off the request carries no row, so the planner gives each record its own row; while it
 * is on, a member takes its card's row (Owner decision R17-41).
 * @param {number | null | undefined} cardRow
 * @param {number} cardIndex
 * @param {boolean} arranged
 * @returns {number | null}
 */
const splitMemberGridRow = (cardRow, cardIndex, arranged) => (arranged ? cardRow ?? cardIndex + 1 : null);

/**
 * A record display row as the request writer reads it (`buildRecordDisplayRows`): its record ID is text, and it
 * names the drawing whose card it reads (`allRows` of app/record-display-options.js).
 * @typedef {RecordDisplayRow & { recordId: string, drawingId: DrawingId }} RequestRecordDisplayRow
 */
/**
 * A record of the record plan as the request writer reads its display: its selector, its windows and its own
 * display and orientation.
 * @typedef {Pick<RequestDraftRecord, 'selector' | 'windows' | 'display'> & { presentation: { reverseComplement: boolean } }} RequestDisplayRecord
 */
/**
 * The display and orientation the request writes for one record of the record plan: the display rows of its source
 * in its drawing (`drawingId`; a drawing Find in other files creates has cards of its source drawing's uids, OV-3376)
 * that its selector selects (`selectedRows`), the transform of each (`transformFor`, its draft's
 * `requestedRecordTransform`), and the transform of the record drawn as one record (`wholeTransform`): its first
 * selected row's, else its own display, else the draft saved for its source and selector. The one owner of a request
 * record's `display` (`projectCanonicalRenderInput`, `linearCardRequestedCircular`).
 * @param {{ drawingId: DrawingId, mode: string, sourceUid: string, record: RequestDisplayRecord,
 *   recordDisplayRows: readonly RequestRecordDisplayRow[],
 *   drafts: readonly (RecordDisplayDraftIdentity & Partial<RecordDisplayDraft>)[] }} input
 */
const requestRecordTransforms = ({ drawingId, mode, sourceUid, record, recordDisplayRows, drafts }) => {
  const sourceRows = recordDisplayRows.filter((row) => row.drawingId === drawingId && row.scope === mode
    && row.sourceUid === sourceUid);
  const selector = requestRecordSelector(record);
  const selectedRows = sourceRows.filter((row) => !selector
    || (selector.kind === 'recordIndex' ? row.selector === `#${selector.index + 1}` : row.recordId === selector.value));
  /** @param {RecordDisplayRow} row */
  const transformFor = (row) => requestedRecordTransform(row,
    drafts.find((draft) => recordDisplayKey(draft) === row.key) || {}, { ...row, cropped: record.windows.length > 0 });
  const wholeTransform = () => {
    const selected = selectedRows[0];
    if (selected) return transformFor(selected);
    const savedDraft = drafts.find((draft) => draft.sourceUid === sourceUid
      && (selector?.kind === 'recordIndex' ? draft.selector === `#${selector.index + 1}`
        : selector?.kind === 'recordId' ? draft.recordId === selector.value : true));
    return {
      display: record.display || { isCircular: savedDraft?.topologyOverride ?? null,
        startCoordinate: savedDraft?.startCoordinate ?? null },
      reverseComplement: record.windows.length
        ? false
        : savedDraft?.reverseComplementOverride ?? Boolean(record.presentation.reverseComplement)
    };
  };
  return { selectedRows, transformFor, wholeTransform };
};

/**
 * The record's display option `display.isCircular` the request writes for the record a Linear card draws (true,
 * false, or null for the topology its file states), read from the request writer (`requestRecordTransforms`). A
 * comparison search's extraction sends it with the card's window, so Python crops a window across the origin as the
 * drawing does (`drawn_circular`, gbdraw/layout/record_transform.py). `windows` are the card's windows as the request
 * writes them (`linearDrawingWindowsOf`).
 * @param {{ drawing: { id: DrawingId, recordDisplayDrafts?: RecordDisplayDraft[] }, card: RequestLinearSeq, index: number,
 *   recordDisplayRows: RequestRecordDisplayRow[], windows: CanonicalRecord['windows'] }} input
 * @returns {boolean | null}
 */
export const linearCardRequestedCircular = ({ drawing, card, index, recordDisplayRows, windows }) => {
  return requestRecordTransforms({
    drawingId: drawing.id,
    mode: 'linear',
    sourceUid: linearSeqRecordKey(card, index),
    record: {
      selector: linearCardSelector(card),
      windows,
      presentation: { reverseComplement: linearPresentationReverse(card, windows) }
    },
    recordDisplayRows,
    drafts: bindRecordDisplayDrafts(drawing.recordDisplayDrafts || [], recordDisplayRows, drawing.id)
  }).wholeTransform().display.isCircular;
};

/**
 * What the request writer reads. The record display rows are typed (`RequestRecordDisplayRow`): a row names its
 * drawing, and the writer reads only the rows of the drawing it writes.
 * @typedef {{ [field: string]: any, recordDisplayRows?: readonly RequestRecordDisplayRow[] }} CanonicalRenderInput
 */
/**
 * @param {CanonicalRenderInput} input
 * @returns {CanonicalRenderEnvelope}
 */
const projectCanonicalRenderInput = ({
  state,
  drawing,
  // Generate supplies the label projection it already built for this operation.
  generatedLabelProjection = null,
  filesData,
  recordDisplayRows = [],
  comparisonPlanSnapshot = null,
  resolvedComparisons = [],
  resolvedCircularConservation = [],
  // The record-catalog keys of OFF records: annotations bound to them wait in the draft.
  omittedAnnotationRecordKeys = [],
  // A Save of a mode not generated yet leaves out a Depth row without a source (BA-OD114).
  omitUnsourcedDepth = false,
  // Generate keeps the track parts of its request (PD-OI-104 rev 5); a Save never does.
  keepTrackParts = false,
  resources = createResourceBuilder()
}) => {
  const mode = requestDrawingMode(drawing);
  recordStructuralMetric('canonicalRequestProjectionCount');
  requireCurrentWebStateFieldNames(drawing);
  requireCurrentCircularMultiRecordSizeMode(drawing.adv.multi_record_size_mode);
  requireCurrentLinearTrackLayout(drawing.form.linear_track_layout);
  requireCurrentLinearLabelPlacement(drawing.adv.label_placement);
  if (
    mode === 'linear' &&
    Boolean(drawing.form.normalize_length) &&
    Boolean(drawing.linearRecordLayoutEnabled?.value) &&
    linearRecordLayoutHasSharedRow(filesData?.linearSeqs, drawing.linearRecordRows)
  ) {
    throw new Error(
      'Normalize Record Lengths cannot be used when multiple records share the same Linear row. ' +
      'Turn Normalize off or assign each record to a separate row.'
    );
  }
  const hasLinearComparisonIntent = (
    mode === 'linear' &&
    comparisonPlanSnapshot?.hasComparisonIntent === true
  );
  const comparisonOptionsRequested = (
    mode === 'circular' || hasLinearComparisonIntent
  );
  /** @type {Record<string, any>} */
  const webFiles = {};
  const recordPlan = buildRecords({ drawing, filesData, resources });
  const arrangedRows = Boolean(drawing.linearRecordLayoutEnabled?.value);
  const drafts = bindRecordDisplayDrafts(drawing.recordDisplayDrafts || [], recordDisplayRows, drawing.id);
  /** @type {number[]} */
  const sourceInputIndexes = [];
  const records = recordPlan.records.flatMap((record, index) => {
    // The card the record reads: a Linear record card, a Circular source card.
    const sourceUid = recordPlan.recordSources[index];
    const { selectedRows, transformFor, wholeTransform } = requestRecordTransforms({
      drawingId: drawing.id, mode, sourceUid, record, recordDisplayRows, drafts
    });
    if (record.cardinality === 'all' && selectedRows.length > 1) {
      const transforms = selectedRows.map(transformFor);
      if (new Set(transforms.map((/** @type {unknown} */ transform) => JSON.stringify(transform))).size > 1) {
        sourceInputIndexes.push(...selectedRows.map(() => index));
        return selectedRows.map((/** @type {RecordDisplayRow} */ row, /** @type {number} */ rowIndex) => ({ ...record,
          recordKey: expandedRecordKey(record.recordKey, Number(row.selector.slice(1))),
          cardinality: /** @type {const} */ ('exactly_one'),
          selector: /** @type {CanonicalRecord['selector']} */ ({ kind: 'recordIndex', index: Number(row.selector.slice(1)) - 1 }),
          presentation: { ...record.presentation,
            reverseComplement: record.windows.length ? false : transforms[rowIndex].reverseComplement,
            gridRow: splitMemberGridRow(record.presentation.gridRow, index, arrangedRows) },
          display: transforms[rowIndex].display }));
      }
    }
    const transform = wholeTransform();
    sourceInputIndexes.push(index);
    return [{ ...record,
      presentation: { ...record.presentation,
        reverseComplement: record.windows.length ? false : transform.reverseComplement },
      display: transform.display }];
  });
  if (mode === 'linear' && arrangedRows && records.length !== recordPlan.records.length) {
    records.forEach((record, index) => { record.presentation.gridRow ??= sourceInputIndexes[index] + 1; });
  }
  if (records.length === 0) throw new Error('A canonical request requires at least one record.');
  // A Depth matrix splits every card into its records (`circularRecordPlan`), so the
  // request has one record per drawn record, each with its row.
  const selectedCircularFilesData = (
    mode === 'circular' && isRecordMajorDepthFileMatrix(filesData.c_depth)
    && recordPlan.drawnIdentities !== null && recordPlan.listedIdentities !== null
  )
    ? { ...filesData, c_depth: circularDrawnDepthRows(filesData.c_depth, recordPlan.listedIdentities, recordPlan.drawnIdentities) }
    : filesData;
  const trackPlan = buildTrackPlan({
    drawing,
    filesData: mode === 'linear'
      ? { ...filesData, linearSeqs: sourceInputIndexes.map((index) => filesData.linearSeqs[index]) }
      : selectedCircularFilesData,
    recordCount: records.length,
    resolvedCircularConservation,
    omitUnsourcedDepth
  });
  const circularGroupingIntent = ['single', 'batch'].includes(
    drawing.adv.circular_grouping_intent
  )
    ? drawing.adv.circular_grouping_intent
    : null;
  const grouping = mode === 'linear'
    ? 'single'
    : (
        drawing.form.multi_record_canvas
          ? 'grid'
          : (
              (recordPlan.presentedCount ?? records.length) === 1
                ? (
                    circularGroupingIntent ||
                    WEB_UX_PROFILE.circular.singleRecordGrouping
                  )
                : WEB_UX_PROFILE.circular.multiRecordGrouping
            )
      );
  const explicitPrefix = explicitOutputPrefix(drawing.form.prefix);
  if (mode === 'circular') {
    webFiles.circularOutputPrefixExplicit = explicitPrefix !== null;
  }
  // Each record's output name is its record ID, found by its key (its identity), or for a
  // card's `all` record keyed by the card's uid, its first record's.
  const knownCircularEntries = circularRecordEntries(drawing.circularRecordList.value);
  const circularOutputRecords = records.map((record, index) => {
    const known = knownCircularEntries.find((entry) => entry.identity === record.recordKey)
      ?? knownCircularEntries.find((entry) => entry.uid === record.recordKey);
    return { record_id: known?.recordId || canonicalRecordSelector(record) || `Record_${index + 1}` };
  });
  const defaultCircularPrefix = downloadSafeName(circularRecordId(circularOutputRecords[0], 0), 'out');
  const output = grouping === 'batch'
    ? resolveCircularBatchPrefixes(circularOutputRecords, explicitPrefix)
        .map(renderOutputPayload)
    : renderOutputPayload(
        explicitPrefix ?? (mode === 'circular' ? defaultCircularPrefix : DEFAULT_LINEAR_OUTPUT_PREFIX)
      );
  const labelProjection = generatedLabelProjection || requestLabelProjection(state, drawing);
  // The option keys are not checked yet; the two keys every request has are.
  /** @type {Record<string, any> & RequestTableOptions & Pick<CanonicalRenderRequest['diagramOptions'], 'featurePlacements' | 'featureOverrides'>} */
  const diagramOptions = {
    featurePlacements: requestFeaturePlacements(drawing.featurePlacementOverrides, mode, records),
    // Per-feature edits by source identity (design Q4); the rows of other
    // records stay in the drawing's draft (R2).
    featureOverrides: requestFeatureOverrides(drawing.featureOverrides, records, {
      bulkLabelText: labelProjection.bulkLabelText
    }),
    configOverrides: buildConfigOverrides(drawing, {
      legendEditLeaves: requestLegendEditLeaves(state, drawing),
      depthRequested: trackPlan.depthRequested,
      hasComparisonIntent: hasLinearComparisonIntent,
      linearHasSharedRow: mode === 'linear' && linearRecordLayoutHasSharedRow(
        filesData.linearSeqs,
        drawing.linearRecordRows,
        { enabled: Boolean(drawing.linearRecordLayoutEnabled?.value) }
      )
    }),
    tracks: trackPlan.tracks,
    output: {
      legend: requestLegendPosition(drawing.form, mode),
      plotTitlePosition: requestPlotTitlePosition(drawing.adv, mode)
    },
    selectedFeaturesSet: Array.from(drawing.adv.features || []).map((value) => String(value)),
    featureShapes: {
      repeat_region: defaultFeatureRendering('repeat_region'),
      ...normalizeFeatureRenderingMap(drawing.adv.feature_shapes || {})
    },
    dinucleotide: String(drawing.adv.nt || 'GC').toUpperCase(),
    window: requestWindow(drawing.adv),
    step: projectOptionalNumber(drawing.adv.step_size, { field: 'step' }),
    depthWindow: projectOptionalNumber(drawing.adv.depth_window_size, { field: 'depth_window' }),
    depthStep: projectOptionalNumber(drawing.adv.depth_step_size, { field: 'depth_step' }),
    plotTitle: requestPlotTitle(drawing.form),
    plotTitleFontSize: requestPlotTitleFontSize(drawing.adv),
    ...requestFeatureDensityTracks(drawing.adv),
    ...(comparisonOptionsRequested
      ? projectComparisonThresholds(resolveComparisonThresholds(drawing.adv, mode))
      : {})
  };
  if (Array.isArray(drawing.annotationSets) && drawing.annotationSets.length > 0) {
    diagramOptions.annotations = annotationOptionsPayload(drawing.annotationSets, records, omittedAnnotationRecordKeys);
  }
  if (mode === 'circular') {
    diagramOptions.keepFullDefinitionWithPlotTitle = Boolean(drawing.adv.keep_full_definition_with_plot_title);
    diagramOptions.species = requestSpecies(drawing.form);
    diagramOptions.strain = String(drawing.form.strain || '').trim() || null;
    // The ribbons between the records of one circle, each naming its records at their places in `records`.
    Object.assign(diagramOptions, requestCircularRibbons(drawing.adv, records, (table) => {
      const file = filesData.c_ribbon_tables?.[table];
      return file ? resources.addFile(`ribbon-comparison-${table + 1}`, 'nucleotide-blast', file) : null;
    }));
    const conservationSource = String(
      drawing.circularConservation.source || ''
    ).trim().toLowerCase();
    const conservationBlastsAreDerived = (
      filesData.c_conservation_blasts_source === 'losat-cache'
    );
    // The tables an earlier search derived are not sent on one circle, which searches none: the rings reach Python as
    // their comparison sequences (`writeLosatQueryFastas`), as on the command line.
    const conservation = (
      conservationSource === 'upload' || (conservationBlastsAreDerived && !drawsOneCircle(drawing))
    ) && Array.isArray(filesData.c_conservation_blasts)
      ? filesData.c_conservation_blasts
      : [];
    if (conservation.length > 0) {
      const conservationEntries = orderedConservationSources(
        conservation,
        drawing.circularConservation
      );
      diagramOptions.conservationBlastFiles = conservationEntries.map((entry, index) => fileRef(
        resources.addFile(
          `conservation-blast-files-${index + 1}`,
          'conservation-blast-file',
          entry.file
        )
      ));
      /** @type {ResourceEntry[][]} */
      const comparisonSources = ringGenomeFileLists(filesData.c_conservation_sequence_sources);
      const orderedComparisonSources = conservationEntries.map(
        (entry) => comparisonSources[entry.sourceIndex] || []
      );
      if (orderedComparisonSources.some((files) => files.length > 0)) {
        // One list of genome files per ring (request schema 10).
        diagramOptions.conservationFastaFiles = ringFileRefs(resources, 'conservation-fasta-files', orderedComparisonSources);
      }
      Object.assign(diagramOptions, conservationDiagramOptions(drawing.circularConservation, conservationEntries, 'auto'));
      if (conservationBlastsAreDerived) {
        webFiles.conservationBlastSource = 'losat-cache';
      }
    }
    /** @type {readonly ResolvedConservationEntry[]} The rings a Generate searched (none for any other request). */
    const searchedRings = Array.isArray(resolvedCircularConservation) ? resolvedCircularConservation : [];
    // Their genome files, read once: each list sits beside its ring's table.
    const searchedRingFastas = searchedRings.map((entry) => [...entry.fastas]);
    // A LOSAT drawing's query files: those of the rings a Generate searched, else of the rings in the order
    // Generate draws them, matched by source key (`ringGenomeFilesInRingOrder`).
    const losatQueryFastas = conservationSource !== 'losat' ? []
      : searchedRingFastas.length > 0 ? searchedRingFastas
        : ringGenomeFilesInRingOrder({ files: filesData, circularConservation: drawing.circularConservation });
    writeLosatQueryFastas({ resources, drawing, losatQueryFastas, searched: searchedRings.length > 0, webFiles, diagramOptions });
    if (searchedRings.length > 0) {
      diagramOptions.conservationBlastFiles = searchedRings.map(
        (entry, index) => fileRef(resources.addText(
          `conservation-resolved-blast-${index + 1}`,
          'conservation-blast-file',
          String(entry.name || `comparison-${index + 1}.tsv`),
          entry.text
        ))
      );
      if (searchedRingFastas.some((files) => files.length > 0)) {
        diagramOptions.conservationFastaFiles = ringFileRefs(resources, 'conservation-resolved-fasta', searchedRingFastas);
      }
      Object.assign(diagramOptions, conservationDiagramOptions(drawing.circularConservation,
        searchedRings.map((entry, index) => ({
          label: entry.label || `Comparison ${index + 1}`,
          color: entry.color || ''
        })), 'subject'));
      webFiles.conservationBlastSource = 'losat-cache';
    }
  } else if (hasLinearComparisonIntent) {
    diagramOptions.pairwiseMatchStyle = String(drawing.adv.pairwise_match_style || 'ribbon');
  }

  addGeneratedTableResources(state, drawing, resources, diagramOptions, ALL_GENERATED_TABLES, labelProjection);
  if (trackPlan.depthRequested) {
    buildDepthResources({
      drawing,
      filesData: mode === 'linear'
      ? { ...filesData, linearSeqs: sourceInputIndexes.map((index) => filesData.linearSeqs[index]) }
      : selectedCircularFilesData,
      resources,
      diagramOptions,
      recordCount: records.length
    });
  }

  [
    ['colors-default-colors-file', filesData.d_color],
    ['colors-color-table-file', filesData.t_color],
    ['label-whitelist-file', filesData.whitelist],
    ['qualifier-priority-file', filesData.qualifier_priority]
  ].forEach(([resourceId, entry]) => {
    if (!resources.resources[resourceId]) return;
    const originalName = nameAsStored(entry?.name);
    if (originalName) resources.resourceOriginalNames[resourceId] = originalName;
  });

  if (Object.keys(resources.resourceOriginalNames).length > 0) {
    webFiles.resourceOriginalNames = { ...resources.resourceOriginalNames };
  }
  if (mode === 'circular' && drawing.inputType.value === 'gb') {
    const circularInputOriginalName = nameAsStored(filesData.circularSources?.[0]?.gb?.name);
    if (circularInputOriginalName) webFiles.circularInputOriginalName = circularInputOriginalName;
  }
  if (mode === 'linear') {
    webFiles.linearRecordMetadata = sourceInputIndexes.map((sourceIndex, index) => {
      const seq = filesData.linearSeqs[sourceIndex];
      return linearRecordMetadataEntry({
        recordKey: String(records[index]?.recordKey || seq?.uid || `record-${index + 1}`),
        losatGencode: losatRecordGencode(seq)
      }, linearRecordDefinitionLine(seq), {
        file: String(seq?.file_subtitle || '').trim(), record: String(seq?.record_subtitle || '')
      });
    });
  }

  const envelope = /** @satisfies {CanonicalRenderEnvelope} */ ({
    // The mode decides the options, the layout, the comparisons and the output
    // together; tsc cannot see that the builders above agree on it.
    renderRequest: /** @type {CanonicalRenderRequest} */ ({
      schema: CANONICAL_REQUEST_SCHEMA,
      mode: mode,
      grouping,
      records,
      diagramOptions,
      layout: buildLayout(state, drawing, records, recordPlan.drawnIdentities ?? []),
      comparisons: buildComparisons({
      state,
      drawing,
      filesData,
      resources,
      comparisonPlanSnapshot,
      resolvedComparisons,
      recordCount: records.length
    }),
      output
    }),
    resources: resources.resources,
    webFiles
  });
  if (keepTrackParts) {
    const hidden = filesData.hiddenDepth;
    keptTrackParts.set(envelope.renderRequest, buildKeptTrackParts({
      drawing,
      filesData: mode === 'linear'
        ? { ...filesData, linearSeqs: sourceInputIndexes.map((index) => /** @type {RequestLinearSeq[]} */ (filesData.linearSeqs)[index]),
            hiddenDepth: hidden && 'linear' in hidden ? { linear: sourceInputIndexes.map((index) => hidden.linear[index]) } : hidden }
        : selectedCircularFilesData,
      recordCount: records.length,
      resolvedCircularConservation,
      drawnTracks: trackPlan.tracks,
      depthRequested: trackPlan.depthRequested,
      diagramOptions,
      resources
    }));
  }
  return envelope;
};

// The request writer and the inexpensive comparison use the same projection.
// The latter retains bindings and generated table text, never resource bytes.
/**
 * @param {unknown} resource A committed resource entry (unvalidated).
 * @returns {{ text: string, bindings?: undefined } | { bindings: unknown[] | null } | null}
 */
const generationResourceIdentity = (resource) => {
  if (!resource) return null;
  // Every key is a descriptor object the writer made, so a value that is not an object has no entry.
  const generated = typeof resource === 'object' ? generatedResourceValues.get(resource) : undefined;
  if (generated !== undefined) {
    return typeof generated === 'string' ? { text: generated } : generated;
  }
  // A view: the reads below test each member they use.
  const owner = /** @type {UnvalidatedFields<'arrayBuffer' | 'data' | 'encoding'>} */ (getResourcePayloadOwner(resource));
  const backing = /** @type {SessionResourceSource | null} */ (getSessionResourceSource(owner));
  if (backing?.descriptor) return { bindings: [backing.descriptor] };
  // A File, or a Session resource that holds its payload: a Session file's entry (what Load commits, named by its
  // reader as a view's source is) or encoded text.
  if (typeof owner?.arrayBuffer === 'function' || fileBackedReaderOf(owner)
    || (typeof owner?.data === 'string' && owner?.encoding)) {
    return { bindings: [owner] };
  }
  return { bindings: null };
};

// Successful render/import already validates these backings. Compare immutable
// owners or their encoded payloads, without another genome read or digest.
/**
 * A record source by field: a resource reference field holds the parts of its
 * resource (null when it has none), any other field its value.
 * @typedef {{ payload: unknown, size: unknown, encoding: unknown }} CompositionSourcePart
 * @typedef {Array<[string, unknown] | [string, CompositionSourcePart[] | null]>} CompositionSourceIdentity
 */
/**
 * @param {Readonly<Record<string, unknown>> | null | undefined} source A record's `source`.
 * @param {Readonly<Record<string, unknown>> | undefined} resources
 */
const compositionSourceIdentity = (source, resources) => {
  if (!source || typeof source !== 'object') return null;
  const fields = Object.keys(source).sort();
  /** @type {CompositionSourceIdentity} */
  const identity = fields.map((key) => {
    if (!isCanonicalResourceReferenceField(key)) return [key, source[key]];
    // A reference field of a request its reader read holds a resource id.
    const descriptor = resources?.[/** @type {string} */ (source[key])];
    if (!descriptor) return [key, null];
    const parts = generationResourceIdentity(descriptor)?.bindings;
    if (!Array.isArray(parts) || !parts.length) return [key, null];
    return [key, parts.map((entry) => {
      const part = /** @type {UnvalidatedFields<'data' | 'size' | 'encoding'>} */ (entry);
      return {
        // A file-backed part is named by its File's reader, not by its metadata.
        payload: resourcePayloadKey(/** @type {RawSessionResourceDescriptor} */ (part)) ?? part,
        size: part?.size,
        encoding: part?.encoding || 'file'
      };
    })];
  });
  return identity;
};

/**
 * @param {CommittedCanonicalSession | null | undefined} canonical A committed Session, or a candidate's.
 * @param {unknown} keys The record keys of one Result, unchecked; checked here.
 * @param {CommittedCanonicalSession | null} [reference] The committed Session a candidate follows: a record of the
 *   candidate that selects the record the committed one under its key selects (`sameSelectedRecord`) reads with the
 *   committed selector, so a record Generate now names in the CLI's form keeps its identity (OV-3632).
 */
export const projectCompositionRecordIdentity = (canonical, keys, reference = null) => {
  const request = canonical?.renderRequest;
  if (!request || !Array.isArray(keys) || !keys.length || new Set(keys).size !== keys.length) return null;
  const committed = new Map((reference?.renderRequest?.records || []).map((record) => [record.recordKey, record]));
  /** @param {CanonicalRecord} record */
  const selectorOf = (record) => {
    const before = committed.get(record.recordKey);
    return before && sameSelectedRecord(before, record) ? before.selector : record.selector;
  };
  const records = [];
  for (const key of [...keys].sort()) {
    // The renderer's validated catalog expands an ALL source as
    // <recordKey>:<one-based biological source selector>. This is a source
    // record binding, never a Result index or display order.
    const matches = (request.records || []).flatMap(record => {
      if (record.recordKey === key) {
        // With no windows or selector, successful EXACTLY_ONE selects the sole
        // source record; FIRST selects #1, and unexpanded ALL also proves one.
        const selector = selectorOf(record) ?? (!record.windows.length && ['exactly_one', 'first', 'all'].includes(record.cardinality)
          ? { kind: /** @type {const} */ ('recordIndex'), index: 0 } : null);
        return [{ record, selector }];
      }
      const suffix = key.startsWith(`${record.recordKey}:`) ? key.slice(record.recordKey.length + 1) : '';
      if (record.cardinality !== 'all' || !/^[1-9]\d*$/.test(suffix)) return [];
      return [{ record, selector: { kind: /** @type {const} */ ('recordIndex'), index: Number(suffix) - 1 } }];
    });
    if (matches.length !== 1) return null;
    const { record, selector } = matches[0];
    const source = compositionSourceIdentity(record.source, canonical.resources);
    if (!source || source.some(([field, value]) => isCanonicalResourceReferenceField(field)
      // A reference field holds its parts (`compositionSourceIdentity`).
      && (!value || /** @type {CompositionSourcePart[]} */ (value).some(part => !part.payload || !Number.isSafeInteger(part.size))))) return null;
    records.push({ key, source, selector: publicationClone(selector),
      windows: publicationClone(record.windows) });
  }
  return { mode: request.mode, grouping: request.grouping, records };
};

/** @type {typeof projectCanonicalRenderInput} */
export const buildCanonicalRenderRequest = (args) => projectCanonicalRenderInput(args);

/**
 * @param {StoredResources} resources
 * @param {Readonly<Record<string, unknown>>} originalNameHints
 */
const resourcesWithOriginalNames = (resources, originalNameHints) => {
  const hints = originalNameHints && typeof originalNameHints === 'object' && !Array.isArray(originalNameHints)
    ? originalNameHints
    : {};
  return Object.fromEntries(Object.entries(resources || {}).map(([resourceId, entry]) => {
    if (!entry || typeof entry !== 'object' || Array.isArray(entry)) return [resourceId, entry];
    const originalName = loadedResourceFileName(hints, resourceId, entry.name);
    return [resourceId, originalName && originalName !== entry.name ? { ...entry, name: originalName } : entry];
  }));
};

/**
 * The resources of a Session, as its file stores them: no reader has checked a descriptor.
 * @typedef {Readonly<Record<string, RawSessionResourceDescriptor>> | null | undefined} StoredResources
 */
// A resource id is Session text, so only an own key of the table names a
// resource (OV-613).
/**
 * The key of the record input a record key names: `<base>` of an expanded
 * `<base>:<k>` (`expandedRecordKey`), else the key itself.
 * @param {string} recordKey
 */
const recordKeyBase = (recordKey) => {
  const at = recordKey.lastIndexOf(EXPANDED_RECORD_KEY_SEPARATOR);
  const base = at > 0 ? recordKey.slice(0, at) : '';
  return base && recordKeyExpansion(recordKey, base) !== null ? base : recordKey;
};

/**
 * @param {StoredResources} resources
 * @param {unknown} resourceId A request's resource id, or one a stored Web inventory names (unvalidated).
 */
const resourceAsLegacyFile = (resources, resourceId) => {
  // `String` is the property key the lookup used before: an id is text or a JSON value.
  const entry = ownEntry(resources, String(resourceId));
  if (!entry || typeof entry !== 'object') throw new Error(`Missing canonical resource: ${resourceId}`);
  const { kind: _kind, ...file } = entry;
  return file;
};

/**
 * The name a stored nucleotide comparison's file is loaded under: the name of the file the user gave, which the
 * request stores (`sourceName`, OV-3557), not its Session name; none when the request stores no name.
 * @param {{ sourceName?: unknown }} comparison
 * @returns {{ name?: string }}
 */
const storedComparisonFileName = (comparison) => (
  typeof comparison.sourceName === 'string' ? { name: comparison.sourceName } : {}
);

/**
 * What a stored nucleotide comparison holds for its table's name (`LoadedSourceName`), which Load gives the
 * comparison's draft row (OV-3592): a present field that is no name is `null`, as the reader reads it.
 * @param {{ sourceName?: unknown }} comparison The stored comparison (unvalidated).
 * @returns {LoadedSourceName}
 */
const loadedComparisonSourceName = (comparison) => {
  if (typeof comparison.sourceName === 'string') return { sourceName: comparison.sourceName };
  return Object.hasOwn(comparison, 'sourceName') ? { sourceName: null } : {};
};

/**
 * The `sourceName` a nucleotide comparison of an uploaded table stores: what the loaded request stored for the
 * comparison while its draft row keeps that table (`LoadedSourceName`, OV-3592), else the name of the file the user
 * chose, which the CLI replay and the Web show (OV-3557).
 * @param {{ name?: unknown }} file The table the comparison's draft row holds.
 * @param {LoadedSourceName | undefined} loadedSourceName What the row holds from a loaded request.
 * @returns {LoadedSourceName}
 */
const uploadedComparisonSourceName = (file, loadedSourceName) => (
  loadedSourceName ?? { sourceName: nameAsStored(file.name) || null }
);

/**
 * The name a stored request holds for the table a Web file binding binds to a comparison-plan edge (`LoadedSourceName`),
 * by the edge's ID and the resource the binding names; none when the request stores no comparison of that pair and
 * table (the binding then holds a file the user chose after the request was written).
 * @typedef {(edgeId: string, resourceId: string) => LoadedSourceName | undefined} LoadedSourceNameOf
 */
/**
 * `LoadedSourceNameOf` for a Session: a Web Save binds a pair's table by the plan edge (`webFiles.bindings`), the
 * request names it by the pair's records (`loadedComparisonSourceName`), and the stored plan gives each edge its pair.
 * @param {readonly { queryUid: string, subjectUid: string, resourceId: string, loadedSourceName: LoadedSourceName }[]} stored
 *   The request's nucleotide comparisons, by the uids of their records.
 * @param {unknown} plan The stored draft's comparison plan (unvalidated).
 * @returns {LoadedSourceNameOf}
 */
const storedComparisonSourceNames = (stored, plan) => {
  const byTable = new Map(stored.map((comparison) => [
    `${linearComparisonEdgeKey(comparison.queryUid, comparison.subjectUid)}\u0000${comparison.resourceId}`,
    comparison.loadedSourceName
  ]));
  const pairs = new Map(normalizeLinearComparisonPlan(plan).edges
    .map((edge) => [edge.id, linearComparisonEdgeKey(edge.queryUid, edge.subjectUid)]));
  return (edgeId, resourceId) => (pairs.has(edgeId) ? byTable.get(`${pairs.get(edgeId)}\u0000${resourceId}`) : undefined);
};

/**
 * @typedef {(resourceId: unknown, metadata?: SessionResourceFileMetadata) => unknown} ResourceFileResolver
 *   Builds the file a Session binding stands for from its resource id and the
 *   binding's recorded name, type, and modification time.
 */

/**
 * Each ring's genome files, in their order, from its resource IDs (`ringGenomeIdLists`).
 * @param {string[][]} idLists
 * @param {StoredResources} resources
 * @param {ResourceFileResolver | null} resolveResourceFile
 */
const ringResourceFiles = (idLists, resources, resolveResourceFile) => idLists.map((ids) => ids.flatMap((resourceId) => {
  const file = resolveResourceFile ? resolveResourceFile(resourceId) : resourceAsLegacyFile(resources, resourceId);
  return file ? [file] : [];
}));

/**
 * The name, type and time a Web or CLI file binding gives its file: the File card shows the file under this name.
 * @param {NonNullable<UnvalidatedFields<'name' | 'type' | 'lastModified'>>} binding
 * @param {number} schema The bindings' schema: 2 stores them as written, 1 as the reader normalizes them.
 */
const webBindingFileMetadata = (binding, schema) => (schema === 2
  ? { name: binding.name, type: binding.type, lastModified: binding.lastModified }
  : {
      name: nameAsStored(binding.name),
      type: String(binding.type || ''),
      lastModified: Number(binding.lastModified) || 0
    });

/**
 * @param {StoredResources} resources
 * @param {UnvalidatedFields<'resourceId' | 'name' | 'type' | 'lastModified'>} binding
 * @param {ResourceFileResolver | null} [resolveResourceFile]
 */
const webBindingAsLegacyFile = (resources, binding, resolveResourceFile = null, schema = 1) => {
  if (binding === null || binding === undefined) return null;
  const resourceId = String(binding.resourceId || '').trim();
  const metadata = webBindingFileMetadata(binding, schema);
  if (resolveResourceFile) return resolveResourceFile(resourceId, metadata);
  const file = resourceAsLegacyFile(resources, resourceId);
  return { ...file, ...metadata, name: schema === 2 ? metadata.name : (metadata.name || file.name) };
};

/**
 * The file of the table a request reads at `slot`, named in the order Python's `loaded_resource_names` names a
 * resource: by the slot's binding when it binds this table's own resource, else by the name the table stored (Web
 * Generate stores a card file's name, the CLI writer the file a table option read), else as its resource is named
 * (`resolveResourceFile`, which names it by `loadedResourceFileName` in loaded-resource-names.js). A binding of another file names the File card only: it is the file the CLI derived the
 * table from (the CLI writer stores its name for the table; for a CLI Session 46-50, whose writer did not, Load
 * stores the name Python gives it), or a card the request has not read (no Generate since). A Save and a Gallery
 * publication store the table under this name (`publicationFileRef`).
 * @param {unknown} storedBindings The Session's `webFiles.bindings`, as `applyWebFileBindings` reads them.
 * @param {typeof REQUEST_TABLE_FILE_SLOTS[number]} slot
 * @param {unknown} resourceId
 * @param {StoredResources} resources
 * @param {ResourceFileResolver | null} resolveResourceFile
 */
const requestTableFile = (storedBindings, slot, resourceId, resources, resolveResourceFile) => {
  // A table slot holds one leaf or null.
  const bindings = /** @type {WebFileBindings | undefined} */ (storedBindings);
  const binding = /** @type {UnvalidatedFields<'resourceId' | 'name' | 'type' | 'lastModified'> | null | undefined} */ (
    bindings?.[slot]);
  const name = bindings && binding && typeof binding === 'object'
    && String(binding.resourceId || '').trim() === String(resourceId)
    ? webBindingFileMetadata(binding, bindings.schema).name : undefined;
  const named = typeof name === 'string' && name ? { name } : {};
  return resolveResourceFile
    ? resolveResourceFile(resourceId, named)
    : { ...resourceAsLegacyFile(resources, resourceId), ...named };
};

/**
 * @param {StoredResources} resources
 * @param {unknown} value A binding, or a list of bindings at any depth.
 * @param {ResourceFileResolver | null} [resolveResourceFile]
 * @returns {unknown}
 */
const webBindingValueAsLegacyFile = (resources, value, resolveResourceFile = null, schema = 1) => (
  Array.isArray(value)
    ? /** @type {unknown[]} */ (value).map((item) => webBindingValueAsLegacyFile(resources, item, resolveResourceFile, schema))
    : webBindingAsLegacyFile(
      resources, /** @type {UnvalidatedFields<'resourceId' | 'name' | 'type' | 'lastModified'>} */ (value),
      resolveResourceFile, schema
    )
);

/**
 * `Array.isArray` alone narrows the readonly list to `any[]`; this keeps its element type.
 * @param {WebFileBindings['linearCanonicalComparisons']} value
 * @returns {value is NonNullable<WebFileBindings['linearCanonicalComparisons']>}
 */
const isAdoptedComparisonList = (value) => Array.isArray(value);

/**
 * The record files of one Linear drawing's rows at Load, one file per File card and slot: the rows of one card read
 * one file, as the rows an upload expands from one file do (`expandDiscoveredLinearRecords`), so a Save and Load
 * leaves the same files. A row's card is the `fileUid` Save writes, whose file is a source of its own
 * (`asLinearFileCardView`), so two cards of equal stored bytes stay two (OV-3703); a row without one (an older Save,
 * a CLI request) is on the card of the stored resources it reads, which every view of one resource stands for
 * (`sessionResourceSourceKey`). A slot that names no resource and a file of no stored resource stay the row's own.
 * The two Load producers of the rows, the Web bindings and the request's records, read their files here.
 * @returns {(fileUid: unknown, resourceIdOf: (slot: InputSlot) => unknown, make: (slot: InputSlot) => unknown)
 *   => Record<InputSlot, unknown>}
 */
const linearCardRecordFiles = () => {
  /** @type {Map<string, unknown>} */
  const shared = new Map();
  return (fileUid, resourceIdOf, make) => {
    /** @param {InputSlot} slot */
    const idOf = (slot) => {
      const id = resourceIdOf(slot);
      return typeof id === 'string' && id ? id : null;
    };
    const ids = { gb: idOf('gb'), gff: idOf('gff'), fasta: idOf('fasta') };
    const ownCard = typeof fileUid === 'string';
    const card = ownCard ? ['card', fileUid] : ['stored', ids.gb, ids.gff, ids.fasta];
    /** @param {InputSlot} slot */
    const fileOf = (slot) => {
      if (ids[slot] === null) return make(slot);
      const key = JSON.stringify([...card, slot, ids[slot]]);
      if (shared.has(key)) return shared.get(key);
      const made = make(slot);
      if (!made || typeof made !== 'object' || (!ownCard && !sessionResourceSourceKey(made))) return made;
      shared.set(key, ownCard ? asLinearFileCardView(made) : made);
      return made;
    };
    return { gb: fileOf('gb'), gff: fileOf('gff'), fasta: fileOf('fasta') };
  };
};

/**
 * @param {Record<string, any>} files
 * @param {{ readonly bindings?: WebFileBindings } | null | undefined} webMetadata `webFiles`, its bindings checked
 * @param {Record<string, any> | null | undefined} resources
 * @param {{
 *   resolveResourceFile?: ResourceFileResolver | null,
 *   sessionResourceTable?: SessionResourceTable | null,
 *   adoptCanonicalPayloads?: boolean,
 *   loadedSourceNameOf?: LoadedSourceNameOf
 * }} [options]
 */
const applyWebFileBindings = (
  files,
  webMetadata,
  resources,
  { resolveResourceFile = null, sessionResourceTable = null, adoptCanonicalPayloads = false, loadedSourceNameOf = () => undefined } = {}
) => {
  const bindings = webMetadata?.bindings;
  if (bindings === undefined) return files;
  /** @type {ResourceFileResolver | null} */
  const resolveBinding = bindings.schema === 2 && sessionResourceTable
    ? (id, metadata) => createSessionResourceFileView(sessionResourceTable, id, metadata)
    : resolveResourceFile;
  const restored = { ...files };
  // A Session 51 Circular drawing's File cards; a Session 41-50 reaches Load
  // moved to them (`circularSourcesOfModeScoped`).
  if (Array.isArray(bindings.circularSources)) {
    restored.circularSources = bindings.circularSources.map((card) => ({
      uid: card.uid,
      gb: webBindingValueAsLegacyFile(resources, card.gb, resolveBinding, bindings.schema),
      gff: webBindingValueAsLegacyFile(resources, card.gff, resolveBinding, bindings.schema),
      fasta: webBindingValueAsLegacyFile(resources, card.fasta, resolveBinding, bindings.schema)
    }));
  }
  [
    'c_depth',
    'c_conservation_blasts',
    'c_conservation_fastas',
    'c_conservation_sequence_sources',
    'c_ribbon_tables',
    'd_color',
    't_color',
    'blacklist',
    'whitelist',
    'qualifier_priority'
  ].forEach((field) => {
    if (!Object.prototype.hasOwnProperty.call(bindings, field)) return;
    restored[field] = webBindingValueAsLegacyFile(
      resources,
      bindings[field],
      resolveBinding,
      bindings.schema
    );
  });
  restored.c_conservation_blasts_source =
    bindings.c_conservation_blasts_source === 'losat-cache' ? 'losat-cache' : null;

  if (Array.isArray(bindings.linearSeqs)) {
    const recordFilesOf = linearCardRecordFiles();
    restored.linearSeqs = bindings.linearSeqs.map((/** @type {WebFileBindingRow} */ sequence, /** @type {number} */ index) => ({
      uid: String(sequence?.uid || `canonical-seq-${index + 1}`),
      // `webFileBindingFaults` dropped a `fileUid` that is no non-empty text.
      ...recordFilesOf(
        sequence?.fileUid,
        (slot) => /** @type {UnvalidatedFields<'resourceId'>} */ (sequence?.[slot])?.resourceId,
        (slot) => webBindingValueAsLegacyFile(resources, sequence?.[slot], resolveBinding, bindings.schema)
      ),
      depth: webBindingValueAsLegacyFile(resources, sequence?.depth, resolveBinding, bindings.schema),
      blast: webBindingValueAsLegacyFile(resources, sequence?.blast, resolveBinding, bindings.schema),
      losat_filename: String(sequence?.losat_filename || ''),
      // As stored: the Files read them once, with a row for what they cannot restore (OV-568).
      ...Object.fromEntries(LINEAR_SEQ_READ_FIELDS.map((field) => [field, sequence?.[field]]))
    }));
  }
  if (Array.isArray(bindings.linearComparisons)) {
    restored.linearComparisons = bindings.linearComparisons.map((/** @type {WebFileBindingRow} */ comparison, /** @type {number} */ index) => ({
      ...(adoptCanonicalPayloads ? comparison : cloneCanonicalJsonValue(comparison)),
      id: String(comparison?.id || `linear-comparison-restored-${index + 1}`),
      queryUid: String(comparison?.queryUid || ''),
      subjectUid: String(comparison?.subjectUid || ''),
      source: String(comparison?.source || 'upload'),
      file: webBindingValueAsLegacyFile(resources, comparison?.file, resolveBinding, bindings.schema),
      // The name the request stored for the table this edge binds (OV-3592).
      ...loadedSourceNameField(loadedSourceNameOf(
        String(comparison?.id || ''), String(/** @type {UnvalidatedFields<'resourceId'>} */ (comparison?.file)?.resourceId || '')
      ))
    }));
  }
  // A Session 51 Linear drawing's adopted comparisons (OV-3826): the draft's, in place of the request's projection.
  // A generated pipeline has no file.
  const adopted = bindings.linearCanonicalComparisons;
  if (isAdoptedComparisonList(adopted)) {
    restored.linearCanonicalComparisons = adopted.map((comparison) => ({
      ...(adoptCanonicalPayloads ? comparison : cloneCanonicalJsonValue(comparison)),
      ...(Object.hasOwn(comparison, 'file')
        ? { file: webBindingValueAsLegacyFile(resources, comparison.file, resolveBinding, bindings.schema) } : {})
    }));
  }
  return restored;
};

// Called only after Session authority has admitted the explicit source-free
// document. No canonical request or committed owner is created by this projection.
// A settings-only Session's draft: the shown mode's slice (Session 46), or
// the flat draft of an older Session.
/**
 * What `projectSettingsOnlySession` reads of the admitted document: the shown
 * mode Load read (K19), the drafts as stored, and the checked Web inventory.
 * @typedef {{
 *   ui: { mode: 'circular' | 'linear', lInputType?: unknown, cInputType?: unknown },
 *   modes?: UnvalidatedFields<'circular' | 'linear', UnvalidatedFields<'config'>>, config?: unknown,
 *   webFiles?: { readonly bindings?: WebFileBindings } | null, resources?: Readonly<Record<string, unknown>> | null
 * }} SettingsOnlyProjectionInput
 */
/**
 * @param {SettingsOnlyProjectionInput} data
 * @param {SessionResourceTable | null} [sessionResourceTable]
 */
export const projectSettingsOnlySession = (data, sessionResourceTable) => ({
  mode: data.ui.mode,
  inputType: data.ui.mode === 'linear' ? data.ui.lInputType : data.ui.cInputType,
  config: cloneCanonicalJsonValue(data.modes && typeof data.modes === 'object'
    ? data.modes[data.ui.mode]?.config
    : data.config),
  files: applyWebFileBindings({}, data.webFiles, data.resources, {
    sessionResourceTable, adoptCanonicalPayloads: true
  }),
  semanticFeatureState: {}
});

/**
 * A request projection as Load reads it: a settings-only Session's has no
 * request, so it has none of the request's tables, layout preferences, legacy
 * table rows, or protein pipeline.
 * @typedef {ReturnType<typeof projectCanonicalSessionRequest>
 *   | (ReturnType<typeof projectSettingsOnlySession> & { requestTableFiles?: undefined, layoutPreferences?: undefined,
 *     legacyTableRepairs?: undefined, pipelineState?: undefined })} SessionRequestProjection
 */

/** @param {unknown} value */
const cloneCanonicalJsonValue = (value) => (
  value === undefined ? undefined : JSON.parse(JSON.stringify(value))
);

/**
 * A record of the request `projectCanonicalSessionRequest` projects. Its
 * reader (`readStoredRenderRequest`) or the writer made the request, so a
 * record is an object; the projection reads each field as unvalidated and
 * checks or converts it where it reads it.
 * @typedef {RequestRecordView & {
 *   recordKey?: unknown, cardinality?: unknown,
 *   source?: UnvalidatedFields<'kind' | 'resourceId' | 'gffResourceId' | 'fastaResourceId'>,
 *   display?: UnvalidatedFields<'isCircular' | 'startCoordinate'>,
 *   presentation?: UnvalidatedFields<'reverseComplement' | 'label' | 'subtitle' | 'gridRow' | 'gridColumn'>,
 *   sourceRecordIds?: CanonicalRecord['sourceRecordIds']
 * }} ProjectionRecordView
 */
// Web controls own row membership and record order, not a distinct numeric
// column value. Preserve the engine's row/column render order in the projected
// record sequence, then retire the unsupported numeric column in the draft.
/**
 * @template {{ presentation?: UnvalidatedFields<'gridRow' | 'gridColumn'> }} R
 * @param {readonly R[]} [records]
 */
export const normalizeWebGridColumnOrdering = (records = []) => {
  const source = Array.isArray(records) ? records : [];
  const entries = source.map((record, sourceIndex) => {
    const rawRow = record?.presentation?.gridRow;
    const rawColumn = record?.presentation?.gridColumn;
    const row = Number(rawRow);
    const column = Number(rawColumn);
    return {
      record,
      sourceIndex,
      row: rawRow !== null && rawRow !== undefined && Number.isInteger(row) ? row : sourceIndex + 1,
      column: rawColumn !== null && rawColumn !== undefined && Number.isInteger(column)
        ? column
        : sourceIndex + 1
    };
  });
  const hasColumns = source.some((record) => (
    record?.presentation?.gridColumn !== null
    && record?.presentation?.gridColumn !== undefined
  ));
  const ordered = hasColumns
    ? entries.slice().sort((left, right) => (
        left.row - right.row
        || left.column - right.column
        || left.sourceIndex - right.sourceIndex
      ))
    : entries;
  const projectedIndexBySourceIndex = new Map(
    ordered.map((entry, projectedIndex) => [entry.sourceIndex, projectedIndex])
  );
  return {
    records: ordered.map(({ record }) => ({
      ...record,
      presentation: {
        ...(record?.presentation || {}),
        gridColumn: null
      }
    })),
    sourceIndexByProjectedIndex: ordered.map((entry) => entry.sourceIndex),
    projectedIndexBySourceIndex
  };
};

/** @param {{ collinearInferOrthogroups?: unknown }} settings @param {string} mode */
const resolvePipelineCollinearInference = (settings, mode) =>
  settings.collinearInferOrthogroups ?? (mode === LOSATP_NO_SEARCH_MODE || mode === 'collinear');

/**
 * @param {UnvalidatedFields<'kind' | 'mode' | 'settings'>} comparison A request's comparison (unvalidated).
 * @param {{ adoptCanonicalPayloads?: boolean, storedMode?: string }} [options] `storedMode`: the draft mode of a marker of mode `none` (`storedProteinResultMode`), or '' to keep the saved controls.
 */
const projectGeneratedProteinPipeline = (
  comparison,
  { adoptCanonicalPayloads = false, storedMode = '' } = {}
) => {
  if (
    !comparison ||
    comparison.kind !== 'generatedProteinComparison' ||
    !comparison.settings ||
    typeof comparison.settings !== 'object' ||
    Array.isArray(comparison.settings)
  ) return null;
  // The cast: an object other than an array (checked above), read through views.
  const settings = /** @type {Readonly<Record<string, unknown>> & {
    readonly collinearInferOrthogroups?: unknown,
    readonly collinearityParams?: UnvalidatedFields<'parameters', UnvalidatedFields<
      'minAnchors' | 'maxUnitGap' | 'maxDiagonalDrift' | 'maxConflicts' | 'mergeOrientation'>>
  }} */ (comparison.settings);
  if (Object.hasOwn(settings, 'alignOrthogroupFeature')) {
    throw new Error('Current canonical protein settings cannot contain legacy alignment state.');
  }
  const parameters = readStoredCollinearityParams(settings.collinearityParams)?.parameters || {};
  const mode = String(comparison.mode || 'orthogroup');
  const draftMode = mode === LOSATP_NO_SEARCH_MODE ? storedMode : mode;
  return {
    generatedProteinComparison: adoptCanonicalPayloads
      ? comparison
      : cloneCanonicalJsonValue(comparison),
    config: {
      blastSource: 'losat',
      losatProgram: 'blastp',
      losat: {
        threadsPerJob: settings.losatpThreads ?? 'auto',
        blastp: {
          // "none" means that the canonical request is reusing resolved
          // artifacts. It does not identify the Web generation mode that
          // should be selected for a future rerun, so leave the saved UI
          // setting authoritative in that case; a request without saved
          // controls (a CLI Session) passes the mode of its stored results.
          ...(draftMode ? { mode: draftMode } : {}),
          maxHits: settings.proteinBlastpMaxHits,
          matchExtent: storedComparisonSetting(settings, 'proteinBlastpMatchExtent'),
          candidateLimit: settings.proteinBlastpCandidateLimit,
          orthogroupMembershipMode: settings.orthogroupMembershipMode,
          orthogroupMemberMaxHits: settings.orthogroupMemberMaxHits,
          collinearMinAnchors: parameters.minAnchors,
          collinearMaxUnitGap: parameters.maxUnitGap,
          collinearMaxDiagonalDrift: parameters.maxDiagonalDrift,
          collinearMaxConflictsInMergeGap: parameters.maxConflicts,
          collinearMaxParalogLinksPerOrthogroup:
            settings.collinearMaxParalogLinksPerOrthogroup,
          collinearColorMode: settings.collinearityColorMode,
          collinearUnitMode: settings.collinearityUnitMode,
          collinearAnchorMode: settings.collinearityAnchorMode,
          collinearMergeOrientation: parameters.mergeOrientation,
          collinearInferOrthogroups: resolvePipelineCollinearInference(settings, mode),
          collinearSearchScope: settings.collinearitySearchScope
        }
      }
    }
  };
};

/**
 * The comparison plan of a request without saved controls whose protein pipeline the controls hold: the pairs a
 * Pairwise pipeline lists (projected to the LOSAT edges of `files.linearComparisons`) as Selected pairs (OV-3383),
 * else the adjacent pairs.
 * @param {NonNullable<ReturnType<typeof projectGeneratedProteinPipeline>>} pipeline
 * @param {readonly { source?: unknown }[] | undefined} projectedEdges
 */
const cliProteinPlan = (pipeline, projectedEdges) => {
  const listed = (projectedEdges ?? []).filter((edge) => edge.source === LINEAR_COMPARISON_SOURCES.LOSAT);
  return normalizeLinearComparisonPlan(pipeline.generatedProteinComparison.mode === 'pairwise' && listed.length > 0
    ? { mode: 'selected', defaultSource: LINEAR_COMPARISON_SOURCES.LOSAT, edges: listed.map((edge) => ({ ...edge, included: true })) }
    : { mode: 'adjacent' });
};

/**
 * The drawing whose LOSAT controls a Generate's searches read when Inherit runs a saved LOSATP pipeline (OV-3003):
 * `drawing` with the LOSAT program and the LOSATP settings Load projects from the pipeline
 * (`projectGeneratedProteinPipeline`), so the draft path searches with the saved settings. The drawing's own controls
 * stay as they are.
 * @template {{ losatProgram: unknown, losat: { blastp?: object } }} D
 * @param {D} drawing
 * @param {UnvalidatedFields<'kind' | 'mode' | 'settings'>} pipeline A generated protein comparison with its settings.
 * @returns {D}
 */
export const savedPipelineSearchDrawing = (drawing, pipeline) => {
  const projected = projectGeneratedProteinPipeline(pipeline);
  if (!projected) throw new Error('A saved LOSATP pipeline with settings is required.');
  const { losatProgram, losat: { blastp } } = projected.config;
  return { ...drawing, losatProgram: { value: losatProgram }, losat: { ...drawing.losat, blastp: { ...drawing.losat.blastp, ...blastp } } };
};

const LEGACY_DEPTH_OPTION_FIELDS = Object.freeze([
  'depthTable',
  'depthFile',
  'depthTables',
  'depthFiles',
  'depthTrackTables',
  'depthTrackFiles',
  'depthTrackLabels',
  'depthTrackColors',
  'depthTrackHeights',
  'depthTrackLargeTickIntervals',
  'depthTrackSmallTickIntervals',
  'depthTrackTickFontSizes'
]);

/** @param {unknown} value */
const hasOptionValue = (value) => value !== null && value !== undefined;

/**
 * @param {unknown} ref
 * @param {StoredResources} resources
 * @param {string} fieldName
 * @param {ResourceFileResolver | null} [resolveResourceFile]
 */
const canonicalDepthResourceFile = (
  ref,
  resources,
  fieldName,
  resolveResourceFile = null
) => {
  if (!isPlainObject(ref)) {
    throw new Error(`${fieldName} must be a canonical resource reference.`);
  }
  if (ref.representation !== 'file' && ref.representation !== 'canonicalTsv') {
    throw new Error(`${fieldName} has unsupported representation '${ref.representation}'.`);
  }
  if (typeof ref.resourceId !== 'string' || !ref.resourceId.trim()) {
    throw new Error(`${fieldName}.resourceId must be a non-empty string.`);
  }
  const resourceId = ref.resourceId.trim();
  return resolveResourceFile
    ? resolveResourceFile(resourceId)
    : resourceAsLegacyFile(resources, resourceId);
};

/**
 * @param {unknown} value
 * @param {string} fieldName
 */
const canonicalDepthNumber = (value, fieldName) => {
  if (value === null) return null;
  if (typeof value !== 'number' || !Number.isFinite(value) || value <= 0) {
    throw new Error(`${fieldName} must be null or a positive finite number.`);
  }
  return value;
};

/**
 * @param {unknown} value
 * @param {string} fieldName
 */
const canonicalDepthText = (value, fieldName) => {
  if (value === null) return null;
  if (typeof value !== 'string' || !value.trim()) {
    throw new Error(`${fieldName} must be null or a non-empty string.`);
  }
  return value.trim();
};

/**
 * @param {{
 *   options: Record<string, any>,
 *   records: unknown[],
 *   resources: Record<string, any> | null | undefined,
 *   mode: string,
 *   resolveResourceFile?: ResourceFileResolver | null
 * }} params
 */
const projectCanonicalDepthTracks = ({
  options,
  records,
  resources,
  mode,
  resolveResourceFile = null
}) => {
  const canonicalPresent = hasOptionValue(options.depthTracks);
  const legacyFields = LEGACY_DEPTH_OPTION_FIELDS.filter(
    (fieldName) => hasOptionValue(options[fieldName])
  );
  if (canonicalPresent && legacyFields.length > 0) {
    throw new Error(
      `diagramOptions.depthTracks cannot be combined with legacy depth fields: ${legacyFields.join(', ')}.`
    );
  }
  if (!canonicalPresent) return null;
  if (!Array.isArray(options.depthTracks) || options.depthTracks.length === 0) {
    throw new Error('diagramOptions.depthTracks must be a non-empty array.');
  }

  /** @type {unknown[][]} */
  const sourceRows = Array.from({ length: records.length }, () => []);
  /** @type {unknown[][]} */
  const fileRows = Array.from({ length: records.length }, () => []);
  const tracks = options.depthTracks.map((track, trackIndex) => {
    const fieldName = `diagramOptions.depthTracks[${trackIndex}]`;
    if (!track || typeof track !== 'object' || Array.isArray(track)) {
      throw new Error(`${fieldName} must be an object.`);
    }
    /** @type {unknown[]} */
    let sourceRefs;
    if (Array.isArray(track.source)) {
      if (track.source.length !== records.length) {
        throw new Error(
          `${fieldName}.source must contain one source per displayed record (${records.length}).`
        );
      }
      sourceRefs = track.source;
    } else {
      sourceRefs = Array.from({ length: records.length }, () => track.source);
    }
    if (!sourceRefs.some((ref) => ref !== null && ref !== undefined)) {
      throw depthSeriesWithoutSource(trackIndex);
    }
    sourceRefs.forEach((ref, recordIndex) => {
      sourceRows[recordIndex][trackIndex] = ref ?? null;
      fileRows[recordIndex][trackIndex] = ref === null || ref === undefined
        ? null
        : canonicalDepthResourceFile(
          ref,
          resources,
          `${fieldName}.source${Array.isArray(track.source) ? `[${recordIndex}]` : ''}`,
          resolveResourceFile
        );
    });
    if (mode === 'circular' && track.height !== null) {
      throw new Error(`${fieldName}.height must be null for Circular requests.`);
    }
    const label = canonicalDepthText(track.label, `${fieldName}.label`);
    const color = canonicalDepthText(track.color, `${fieldName}.color`);
    return {
      // A series the request does not name stays unnamed in the draft (OV-1508).
      label: label ?? '',
      // The import gives a series without a color the request's Depth color.
      color,
      height: mode === 'linear'
        ? canonicalDepthNumber(track.height, `${fieldName}.height`)
        : null,
      // A series tick the request leaves null is drawn with the drawing's tick (Python), so the draft series leaves
      // it unset (absent), and the field shows the drawing's tick (`readDepthTrackConfig`).
      ...Object.fromEntries(SERIES_TICKS.flatMap(([field, requestField]) => {
        const tick = canonicalDepthNumber(track[requestField], `${fieldName}.${requestField}`);
        return tick === null ? [] : [[field, tick]];
      })),
      // A series setting the request leaves out, or gives its default, stays unset in the draft (its default).
      ...Object.fromEntries(SERIES_SETTINGS.flatMap(([field, key]) => {
        if (!Object.hasOwn(track, key)) return [];
        if (!depthSeriesValueFits(key, track[key])) {
          throw new Error(`${fieldName}.${key} must be one of the values of a Depth series ${key}.`);
        }
        return track[key] === DEPTH_SERIES_DEFAULTS[key] ? [] : [[field, track[key]]];
      }))
    };
  });
  return { sourceRows, fileRows, tracks };
};

/**
 * @param {Readonly<Record<string, unknown>> | null | undefined} resources A Session's resources, or a committed
 *   Session's: each entry is checked here.
 * @param {string} resourceId
 */
export const decodeCanonicalResourceText = (resources, resourceId) => {
  const ownValue = ownEntry(resources, resourceId);
  if (!ownValue || typeof ownValue !== 'object' || Array.isArray(ownValue)) {
    throw new Error(`Missing canonical resource: ${resourceId}`);
  }
  // An object other than an array (checked above), read through a view.
  const entry = /** @type {UnvalidatedFields<'encoding' | 'data'> & object} */ (ownValue);
  if (entry.encoding && entry.encoding !== 'base64') {
    throw new Error(`Unsupported canonical resource encoding: ${entry.encoding}`);
  }
  if (typeof entry.data !== 'string') {
    throw new Error(`Canonical resource ${resourceId} has no text payload.`);
  }
  let bytes;
  try {
    bytes = base64ToBytes(entry.data);
  } catch (error) {
    throw new Error(`Canonical resource ${resourceId} contains invalid base64 data.`, { cause: error });
  }
  return bytesToText(bytes, { fatal: true });
};

/** @type {WeakMap<WeakKey, { genbank: number, fasta: number }>} */
const sourceRecordCounts = new WeakMap();

/**
 * The File that holds a resource's bytes, or null when its descriptor holds them.
 * @param {unknown} descriptor
 * @returns {WeakKey | null}
 */
const resourceFileOwner = (descriptor) => {
  const owner = getResourcePayloadOwner(descriptor);
  // A set owner other than the descriptor is a value `setResourcePayloadOwner` stored: a WeakKey.
  return owner && owner !== descriptor ? /** @type {WeakKey} */ (owner) : null;
};

/**
 * The text of a committed Session resource, read from its File or its encoded payload.
 * @param {Readonly<Record<string, unknown>> | null | undefined} resources A committed Session's resources.
 * @param {string} resourceId
 * @returns {Promise<string>}
 */
export const readCanonicalResourceText = async (resources, resourceId) => {
  const fileOwner = resourceFileOwner(resources?.[resourceId]);
  if (fileOwner) return readFileText(fileOwner);
  const fileBytes = await readCanonicalResourceFileBytes(resources, resourceId);
  return fileBytes ? bytesToText(fileBytes) : decodeCanonicalResourceText(resources, resourceId);
};

/**
 * The plain bytes of a committed Session resource that a File holds (its
 * payload owner, or the reader of a file-backed descriptor, OV-2612), a gzip
 * input's expanded as `readFileBytes` expands them; null when its descriptor
 * holds them as text.
 * @param {Readonly<Record<string, unknown>> | null | undefined} resources A committed Session's resources.
 * @param {string} resourceId
 * @returns {Promise<Uint8Array | null>}
 */
const readCanonicalResourceFileBytes = async (resources, resourceId) => {
  const descriptor = resources?.[resourceId];
  const fileOwner = resourceFileOwner(descriptor);
  if (fileOwner) return readFileBytes(/** @type {FileLike} */ (fileOwner));
  const readFile = fileBackedReaderOf(descriptor);
  // A file-backed descriptor's reader reads what it counts: an entry a Load copied holds a gzip input as stored.
  return readFile ? expandInputBytes(String(/** @type {{ name?: unknown }} */ (descriptor).name ?? ''), await readFile()) : null;
};

/** @param {string} text @returns {{ genbank: number, fasta: number }} */
const recordCountsOf = (text) => ({ genbank: countGenBankRecords(text), fasta: (text.match(/^>/gm) || []).length });
/**
 * The record count of a File or a Session resource view read as a GenBank or a FASTA file, without the Python
 * loader: the one counter of a source's records (the Source recipe, Run Info, a Save's named card records).
 * @param {FileLike} file
 * @param {'genbank' | 'fasta'} kind
 * @returns {Promise<number>}
 */
export const readFileRecordCount = async (file, kind) => {
  let counts = sourceRecordCounts.get(file);
  if (!counts) {
    counts = recordCountsOf(await readFileText(file));
    // Immutable File/view identity outlives transferred bytes. Retain only counts;
    // a replacement source gets its own entry.
    sourceRecordCounts.set(file, counts);
  }
  return counts[kind];
};
/**
 * The bytes a File holds for a committed Session resource as they are stored (`readStoredBytes`: a gzip input as
 * chosen, which Generate sends and Python expands under its cap), or the bytes the reader of its file-backed descriptor
 * reads (a Load's entry, stored as it is); null when its descriptor holds them as text. A Source recipe carries these,
 * so the page expands no input for it (PD-OI-116, OV-3590).
 * @param {Readonly<Record<string, unknown>> | null | undefined} resources A committed Session's resources.
 * @param {string} resourceId
 * @returns {Promise<Uint8Array | null>}
 */
export const readCanonicalResourceStoredBytes = async (resources, resourceId) => {
  const descriptor = resources?.[resourceId];
  const fileOwner = resourceFileOwner(descriptor);
  if (fileOwner) return readStoredBytes(fileOwner);
  const readFile = fileBackedReaderOf(descriptor);
  return readFile ? readFile() : null;
};

/**
 * @param {Readonly<Record<string, unknown>> | null | undefined} resources A committed Session's resources.
 * @param {string} resourceId
 * @param {'genbank' | 'fasta'} kind
 */
export const readCanonicalResourceRecordCount = async (resources, resourceId, kind) => {
  const fileOwner = resourceFileOwner(resources?.[resourceId]);
  // An ownerless descriptor stays uncached.
  if (fileOwner) return readFileRecordCount(/** @type {FileLike} */ (fileOwner), kind);
  return recordCountsOf(await readCanonicalResourceText(resources, resourceId))[kind];
};

/**
 * The texts of a Session's editor tables whose bytes a File or a copy holds (the entries of a Session file
 * container, PD-OI-121), by resource id, as Load read them before a projection (`readEditorTableTexts`). A table
 * its descriptor holds as base64 text (an older JSON Session) is not in it.
 * @typedef {ReadonlyMap<string, string>} ResourceTexts
 */
/** @type {ResourceTexts} */
const NO_RESOURCE_TEXTS = new Map();

/**
 * A table's text: the one Load read (`resourceTexts`), else its descriptor's base64 text.
 * @param {Readonly<Record<string, unknown>> | null | undefined} resources
 * @param {string} resourceId
 * @param {ResourceTexts} resourceTexts
 * @returns {string}
 */
export const loadedResourceText = (resources, resourceId, resourceTexts) => (
  resourceTexts.get(resourceId) ?? decodeCanonicalResourceText(resources, resourceId)
);

/**
 * @param {Readonly<Record<string, unknown>> | null | undefined} resources
 * @param {{ resourceId?: unknown } | null | undefined} ref
 * @param {ResourceTexts} [resourceTexts]
 */
const resourceTextFromRef = (resources, ref, resourceTexts = NO_RESOURCE_TEXTS) => (
  // A property key is the value's string form, so `String` reads the same entry.
  ref?.resourceId ? loadedResourceText(resources, String(ref.resourceId), resourceTexts) : null
);

/**
 * The editor tables a request's projection reads as text, each its reference, or null when the request names
 * none: the one reader of these references for the projection and `editorTableResourceIds`.
 * @param {unknown} renderRequest A request of the current schema (unvalidated).
 */
const editorTableTextRefs = (renderRequest) => {
  // Views of unvalidated values: each reference is read through its `resourceId`.
  const options = /** @type {UnvalidatedFields<'diagramOptions', Record<string, unknown>>} */ (renderRequest)?.diagramOptions ?? {};
  const colors = /** @type {UnvalidatedFields<'defaultColorsFile' | 'defaultColors' | 'colorTableFile' | 'colorTable',
    UnvalidatedFields<'resourceId'>>} */ (options.colors);
  /** @param {UnvalidatedFields<'resourceId'>} ref */
  const named = (ref) => (ref?.resourceId ? /** @type {{ resourceId: unknown }} */ (ref) : null);
  return {
    defaultColors: named(colors?.defaultColorsFile || colors?.defaultColors),
    colorTable: named(colors?.colorTableFile || colors?.colorTable),
    whitelist: editorTableRef(options, 'whitelist'),
    priority: editorTableRef(options, 'priority'),
    visibility: editorTableRef(options, 'visibility'),
    labelOverrides: editorTableRef(options, 'labelOverrides')
  };
};

/**
 * The resource ids of the editor tables a request's projection reads as text (OV-2732).
 * @param {unknown} renderRequest A request of the current schema (unvalidated).
 * @returns {string[]}
 */
export const editorTableResourceIds = (renderRequest) => [...new Set(
  Object.values(editorTableTextRefs(renderRequest)).flatMap((ref) => (ref ? [String(ref.resourceId)] : []))
)];

/**
 * The texts of the editor tables these requests' projections read whose bytes a File or a copy holds, each read
 * once: what Load passes to the projection as `resourceTexts` (OV-2732). They decode as strictly as base64 text.
 * @param {readonly unknown[]} renderRequests Requests of the current schema (unvalidated).
 * @param {unknown} resources The Session's resources (unvalidated: a value that is no object holds no table).
 * @returns {Promise<ResourceTexts>}
 */
export const readEditorTableTexts = async (renderRequests, resources) => {
  const table = isPlainObject(resources) ? resources : null;
  const ids = table ? [...new Set(renderRequests.flatMap(editorTableResourceIds))] : [];
  const read = await Promise.all(ids.map(async (resourceId) => {
    const bytes = await readCanonicalResourceFileBytes(table, resourceId);
    return bytes ? /** @type {[string, string][]} */ ([[resourceId, bytesToText(bytes, { fatal: true })]]) : [];
  }));
  return new Map(read.flat());
};

// A table the Session stores is named in its failure: the user corrects the
// Session file, not a table in this page.
/**
 * @template T
 * @param {string} table
 * @param {() => T} read
 * @returns {T}
 */
const readSessionTable = (table, read) => {
  try {
    return read();
  } catch (error) {
    const model = normalizeCaughtError(error);
    if (['UNKNOWN', 'VALIDATION_UNCLASSIFIED'].includes(model.code)) throw error;
    throw diagnosticError(model.code, { ...model.context, sessionTable: table }, { stage: model.stage });
  }
};

// Whether the committed Session drew with the given Feature visibility rules
// (TSV), compared after normalization. Reusing resolved protein comparisons is
// valid only when it holds (CO-02); an unreadable committed table declines.
// Feature visibility decides which proteins LOSATP compares: the rules and the
// per-feature `featureVisibility` of the request's identity rows (design Q4 3.3).
/** @param {unknown} rows */
const featureVisibilityRowsKey = (rows) => JSON.stringify(featureVisibilityRows(
  /** @type {Parameters<typeof featureVisibilityRows>[0]} */ (Array.isArray(rows) ? rows.filter(Boolean) : [])
));
/**
 * @param {CommittedCanonicalSession | null | undefined} committedSession
 * @param {unknown} activeRulesTsv
 * @param {unknown} [activeOverrideRows]
 * @param {ResourceTexts} [committedTexts] The committed tables' texts the caller read (`readEditorTableTexts`).
 */
export const committedFeatureVisibilityMatches = (
  committedSession, activeRulesTsv, activeOverrideRows = [], committedTexts = NO_RESOURCE_TEXTS
) => {
  /** @param {unknown} text */
  const normalize = (text) => serializeFeatureVisibilityRules(parseFeatureVisibilityRules(String(text ?? '')).rules);
  try {
    return normalize(resourceTextFromRef(
      committedSession?.resources,
      editorTableRef(committedSession?.renderRequest?.diagramOptions, 'visibility'),
      committedTexts
    )) === normalize(activeRulesTsv)
      && featureVisibilityRowsKey(committedSession?.renderRequest?.diagramOptions?.featureOverrides)
        === featureVisibilityRowsKey(activeOverrideRows);
  } catch {
    return false;
  }
};

/**
 * @param {unknown} config
 * @param {string} path
 */
const nestedConfigValue = (config, path) => {
  let current = config;
  for (const key of path.split('.')) {
    if (!current || typeof current !== 'object' || Array.isArray(current)) return undefined;
    // The cast: an object other than an array; each property is an unvalidated value.
    current = /** @type {Readonly<Record<string, unknown>>} */ (current)[key];
  }
  return current;
};

/**
 * @param {Record<string, unknown>} overrides
 * @param {string} path
 */
const sharedLengthOverrideValue = (overrides, path) => {
  // The Web UI has one control for values that Python stores per genome length.
  // Project them only when both variants encode the same explicit setting.
  const shortValue = overrides[`${path}.short`];
  const longValue = overrides[`${path}.long`];
  if (shortValue === undefined || longValue === undefined) return undefined;
  if (Object.is(shortValue, longValue)) return longValue;
  const shortNumber = shortValue === null || String(shortValue).trim() === ''
    ? Number.NaN
    : Number(shortValue);
  const longNumber = longValue === null || String(longValue).trim() === ''
    ? Number.NaN
    : Number(longValue);
  return Number.isFinite(shortNumber) && shortNumber === longNumber ? longValue : undefined;
};

/** @param {{ mode: ModeProfileName, showLabels?: unknown, allowInnerLabels?: unknown }} input */
const legacyLabelScope = ({ mode, showLabels, allowInnerLabels }) => {
  /** @type {string | undefined} */
  let scope;
  if (showLabels !== undefined) {
    if (typeof showLabels === 'boolean') {
      scope = showLabels ? (mode === 'circular' ? 'outer' : 'all') : 'none';
    } else {
      const normalized = String(showLabels).trim().toLowerCase();
      /** @type {Readonly<Record<string, string | undefined>>} */
      const aliases = {
        true: 'all', yes: 'all', on: 'all',
        false: 'none', no: 'none', off: 'none'
      };
      const policy = aliases[normalized] || normalized;
      if (!['all', 'first', 'orthogroup_top', 'none'].includes(policy)) {
        throw new Error(`Unsupported persisted label policy: ${showLabels}`);
      }
      if (mode === 'circular' && ['first', 'orthogroup_top'].includes(policy)) {
        throw new Error(`Circular labels cannot use Linear-only policy '${policy}'.`);
      }
      scope = mode === 'circular' ? (policy === 'all' ? 'outer' : 'none') : policy;
    }
  }
  if (mode === 'circular' && allowInnerLabels === true) {
    if (scope === undefined || scope === 'outer') scope = 'both';
  }
  return scope;
};

/** @param {unknown} config @param {ModeProfileName} mode */
const projectFullConfigOverrides = (config, mode) => {
  if (!isPlainObject(config)) return {};
  /** @type {Set<string>} */
  const paths = new Set(Object.values(CONFIG_OVERRIDE_PATHS));
  const labelScopePath = MODE_LABEL_SCOPE_PATHS[mode];
  paths.add(labelScopePath);
  Object.values(MODE_ADV_CONFIG_PATHS[mode]).forEach((path) => paths.add(path));
  Object.values(SHARED_LENGTH_CONFIG_OVERRIDE_PATHS).forEach((path) => {
    paths.add(`${path}.short`);
    paths.add(`${path}.long`);
  });
  const labelFontPath = mode === 'linear' ? 'labels.font_size.linear' : 'labels.font_size';
  paths.add(`${labelFontPath}.short`);
  paths.add(`${labelFontPath}.long`);
  if (mode === 'circular') paths.add(CONSERVATION_COLOR_SCHEME_PATH);
  Object.values(LINEAR_DEFINITION_STYLE_PATHS).forEach((prefix) => {
    LINEAR_DEFINITION_STYLE_FIELDS.forEach((field) => paths.add(`${prefix}.${field}`));
  });
  /** @type {Record<string, unknown>} */
  const projected = {};
  paths.forEach((path) => {
    const value = nestedConfigValue(config, path);
    if (value !== undefined) projected[path] = value;
  });
  // A number Python's config reads as unset ("none", "auto") is the Web's null (OV-791).
  CONFIG_UNSET_NUMBER_PATHS.forEach((path) => {
    const value = projected[path];
    if (typeof value === 'string' && CONFIG_UNSET_NUMBER_SPELLINGS.includes(value.trim().toLowerCase())) {
      projected[path] = null;
    }
  });
  // A resolved config always names a font list; the packaged one is the Font
  // default (null), not a font the drawing chose (OV-1014).
  if (projected[CONFIG_OVERRIDE_PATHS.fontFamily] === PACKAGED_FONT_FAMILY) {
    projected[CONFIG_OVERRIDE_PATHS.fontFamily] = null;
  }
  // A resolved config always names a Circular definition size; the packaged one is Auto (null), any other a size
  // the drawing was given, as Python draws it (`_requested_definition_font`, OV-3323).
  // Its line interval, when it follows that size, follows the drawn Auto size: Python reads a full config's interval
  // so (`with_fit_row_overrides`), and an override would keep it (OV-4406).
  if (mode === 'circular' && Number(projected[CONFIG_OVERRIDE_PATHS.circularDefinitionFontSize]) === CIRCULAR_DEFINITION_AUTO_START_PX) {
    projected[CONFIG_OVERRIDE_PATHS.circularDefinitionFontSize] = null;
    if (Number(projected[CONFIG_OVERRIDE_PATHS.circularDefinitionInterval]) === CIRCULAR_DEFINITION_AUTO_START_INTERVAL) {
      projected[CONFIG_OVERRIDE_PATHS.circularDefinitionInterval] = null;
    }
  }
  if (!Object.prototype.hasOwnProperty.call(projected, labelScopePath)) {
    const modeShowLabels = nestedConfigValue(config, `canvas.${mode}.show_labels`);
    const sharedShowLabels = nestedConfigValue(config, 'canvas.show_labels');
    const scope = legacyLabelScope({
      mode,
      showLabels: modeShowLabels === undefined ? sharedShowLabels : modeShowLabels,
      allowInnerLabels: mode === 'circular'
        ? nestedConfigValue(config, 'canvas.circular.allow_inner_labels')
        : undefined
    });
    if (scope !== undefined) projected[labelScopePath] = scope;
  }
  return projected;
};

/**
 * @param {Record<string, unknown>} overrides
 * @param {ModeProfileName} mode
 */
const projectCanonicalConfigOverrides = (overrides, mode) => {
  /** @type {Record<string, any>} */
  const projected = {};
  for (const [semanticName, path] of Object.entries(CONFIG_OVERRIDE_PATHS)) {
    if (Object.prototype.hasOwnProperty.call(overrides, path)) {
      projected[legacyFlatConfigKey(semanticName)] = overrides[path];
    }
  }
  const labelScopePath = MODE_LABEL_SCOPE_PATHS[mode];
  if (Object.prototype.hasOwnProperty.call(overrides, labelScopePath)) {
    projected.label_scope = overrides[labelScopePath];
  }
  for (const [field, path] of Object.entries(MODE_ADV_CONFIG_PATHS[mode])) {
    if (Object.prototype.hasOwnProperty.call(overrides, path)) projected[field] = overrides[path];
  }
  for (const [semanticName, path] of Object.entries(SHARED_LENGTH_CONFIG_OVERRIDE_PATHS)) {
    const value = sharedLengthOverrideValue(overrides, path);
    if (value !== undefined) projected[legacyFlatConfigKey(semanticName)] = value;
  }
  const labelFontPath = mode === 'linear' ? 'labels.font_size.linear' : 'labels.font_size';
  const labelFontSize = sharedLengthOverrideValue(overrides, labelFontPath);
  if (labelFontSize !== undefined) projected.label_font_size = labelFontSize;

  /** @type {Record<string, Record<string, unknown>>} */
  const lineStyles = {};
  for (const [kind, prefix] of Object.entries(LINEAR_DEFINITION_STYLE_PATHS)) {
    /** @type {Record<string, unknown>} */
    const style = {};
    for (const field of LINEAR_DEFINITION_STYLE_FIELDS) {
      const path = `${prefix}.${field}`;
      if (Object.prototype.hasOwnProperty.call(overrides, path)) {
        style[field] = overrides[path];
      }
    }
    if (Object.keys(style).length > 0) lineStyles[kind] = style;
  }
  if (Object.keys(lineStyles).length > 0) {
    projected.linear_definition_line_styles = lineStyles;
  }
  return projected;
};

/** @param {Record<string, unknown>} overrides */
const projectLegacyFlatConfigOverrides = (overrides) => Object.fromEntries(
  Object.entries(overrides).filter(([key]) => (
    !key.includes('.') && !['show_labels', 'allow_inner_labels'].includes(key)
  ))
);

/**
 * @param {Record<string, unknown>} overrides
 * @param {ModeProfileName} mode
 */
const projectExplicitConfigOverrides = (overrides, mode) => {
  const legacyLabelPaths = new Set([
    'canvas.show_labels',
    'canvas.circular.show_labels',
    'canvas.linear.show_labels',
    'canvas.circular.allow_inner_labels'
  ]);
  const projected = Object.fromEntries(
    Object.entries(overrides).filter(([key]) => (
      key.includes('.') && !legacyLabelPaths.has(key)
    ))
  );
  const labelScopePath = MODE_LABEL_SCOPE_PATHS[mode];
  if (!Object.prototype.hasOwnProperty.call(projected, labelScopePath)) {
    const modeShowLabels = overrides[`canvas.${mode}.show_labels`];
    const sharedShowLabels = overrides['canvas.show_labels'];
    const scope = legacyLabelScope({
      mode,
      showLabels: modeShowLabels ?? sharedShowLabels ?? overrides.show_labels,
      allowInnerLabels: mode === 'circular'
        ? (
            overrides['canvas.circular.allow_inner_labels']
            ?? overrides.allow_inner_labels
          )
        : undefined
    });
    if (scope !== undefined) projected[labelScopePath] = scope;
  }
  return projected;
};

/**
 * The label of the request's ring at `index` of a Circular drawing written without a Web draft (CLI, Python, a Session
 * 31-44 saved without one): its stored label, else, as Python's decoder reads a request that stores none (written
 * before D-03), the full file name, else the D-03 default of the name. Load names a ring it loses by the same rule.
 * A ring's table binding is the one at the ring's own place: writers pair the two lists by position.
 * @param {unknown} labels The request's `conservationLabels` (unvalidated).
 * @param {number} index The ring's place.
 * @param {string} fileName The ring's table file name.
 */
export const requestRingLabel = (labels, index, fileName) => {
  const stored = Array.isArray(labels) ? String(labels[index] || '').trim() : '';
  return stored || (Array.isArray(labels) ? defaultConservationSeriesLabel({ name: fileName }, index) : fileName);
};

/**
 * The comparison rings of a request written without a Web draft (CLI, Python). A ring without a colour ('') takes
 * the stored scheme's colour of its drawn position (`ringDrawnPositions` over the request's slots, as Python drew
 * it): its colour is null and its scheme index that position (OV-3054, TEN-SAVED-FOLLOWS of PD-OI-110).
 * @param {NonNullable<UnvalidatedFields<'conservationLabels' | 'conservationColors' | 'conservationReference'
 *   | 'conservationRingWidth' | 'conservationRingGap'>>} options The request's `diagramOptions` (unvalidated), or `{}`.
 * @param {{ c_conservation_blasts?: FileLike[] }} files The ring tables, one per request ring, at its place.
 * @param {{ scheme: unknown, slots: readonly RingSlot[] | null }} rings The stored Ring colors scheme
 *   (`objects.conservation.color_scheme`), and the request's slot stack, null without one.
 */
const projectCircularConservationConfig = (options, files, { scheme, slots }) => {
  const sourceFiles = Array.isArray(files.c_conservation_blasts)
    ? files.c_conservation_blasts
    : [];
  if (sourceFiles.length === 0) return undefined;
  const colors = Array.isArray(options.conservationColors)
    ? options.conservationColors.map((/** @type {unknown} */ value) => String(value || '').trim())
    : [];
  const positions = ringDrawnPositions(sourceFiles.length, slots);
  const series = sourceFiles.map((file, index) => {
    const fileName = String(file?.name || `comparison-${index + 1}.tsv`);
    return {
      fileName,
      sourceIndex: index,
      label: requestRingLabel(options.conservationLabels, index, fileName),
      color: colors[index] || null,
      schemeIndex: positions[index],
      losat_gencode: 1
    };
  });
  return {
    enabled: true,
    source: 'upload',
    losat_program: 'blastn',
    subject_gencode: 1,
    reference: String(options.conservationReference || 'auto'),
    labels: '',
    series,
    ring_width: projectOptionalNumber(options.conservationRingWidth, { field: 'conservation_ring_width' }),
    ring_gap: projectOptionalNumber(options.conservationRingGap, { field: 'conservation_ring_gap' }),
    colorScheme: readRingColorScheme(scheme),
    reassignOnReorder: false
  };
};

/**
 * The Circular slot stack of a stored request as its projection reads it, or null when the request has none.
 * @param {unknown} tracks The request's `diagramOptions.tracks` (unvalidated).
 * @param {string} defaultNt
 * @param {string} preset
 */
const requestCircularTrackSlots = (tracks, defaultNt, preset) => {
  const slots = isPlainRecord(tracks) ? tracks.circularTrackSlots : undefined;
  return Array.isArray(slots)
    ? slots.map((/** @type {unknown} */ slot) => (isPlainRecord(slot)
      ? projectCurrentCanonicalCircularSlot(slot)
      : parseCircularTrackSlotSpecs([slot], defaultNt, preset)[0]))
    : null;
};

const CIRCULAR_SLOT_FIELDS = /** @type {import('../utils/contract-shape.js').ObjectShape} */ (
  CANONICAL_REQUEST_DESCRIPTION.types.CanonicalCircularTrackSlot
).fields;

/** @param {unknown} slot */
const projectCurrentCanonicalCircularSlot = (slot) => {
  if (
    !isPlainObject(slot) ||
    ['spacing', 'inner_gap_px', 'outer_gap_px', 'strict'].some((field) => (
      Object.prototype.hasOwnProperty.call(slot, field)
    ))
  ) throw new Error('Current canonical circular track slot uses an obsolete shape.');
  for (const field of ['innerGapPx', 'outerGapPx']) {
    // The gap's domain is the request description's; the stored-request reader repaired a gap outside it
    // (OV-3237).
    if (shapeViolations(slot[field] ?? null, CIRCULAR_SLOT_FIELDS[field], CANONICAL_REQUEST_DESCRIPTION.types, field).length) {
      throw new Error(`Canonical Circular track ${field} must be a nonnegative finite number or null.`);
    }
  }
  return {
    id: String(slot.id || ''),
    renderer: circularRendererName(slot.renderer),
    enabled: slot.enabled !== false,
    width: projectCircularMeasureDraft(slot.width) ?? null, radius: projectCircularMeasureDraft(slot.radius) ?? null,
    inner_gap_px: slot.innerGapPx == null ? null : String(slot.innerGapPx),
    outer_gap_px: slot.outerGapPx == null ? null : String(slot.outerGapPx),
    side: slot.side ?? null, z: Number(slot.z) || 0,
    params: cloneCanonicalJsonValue(slot.params || {})
  };
};

/** @param {Readonly<Record<string, unknown>>} renderRequest @param {readonly unknown[]} records */
const canonicalGrouping = (renderRequest, records) => {
  const allowed = renderRequest.mode === 'circular'
    ? ['single', 'grid', 'batch']
    : ['single'];
  if (typeof renderRequest.grouping !== 'string' || !allowed.includes(renderRequest.grouping)) {
    throw new Error(`Unsupported canonical ${renderRequest.mode} grouping.`);
  }
  if (
    renderRequest.mode === 'circular' &&
    renderRequest.grouping === 'single' &&
    (
      records.length !== 1 ||
      Object.keys(renderRequest.layout || {}).length > 0
    )
  ) {
    throw new Error('A single Circular canonical request requires one record and no grid layout.');
  }
  if (
    renderRequest.grouping === 'batch' &&
    Object.keys(renderRequest.layout || {}).length > 0
  ) {
    throw new Error('A Circular batch canonical request cannot define a grid layout.');
  }
  return renderRequest.grouping;
};

/**
 * @param {{ output?: unknown }} renderRequest
 * @param {string} grouping
 * @param {number} recordCount
 */
const canonicalOutputPrefixes = (renderRequest, grouping, recordCount) => {
  const outputs = grouping === 'batch' ? renderRequest.output : [renderRequest.output];
  if (
    !Array.isArray(outputs) ||
    outputs.length !== (grouping === 'batch' ? recordCount : 1) ||
    outputs.some((/** @type {unknown} */ output) => !output || typeof output !== 'object' || Array.isArray(output))
  ) {
    throw new Error(
      grouping === 'batch'
        ? 'Canonical Circular batch output must contain one object per record.'
        : 'Canonical renderRequest output must be an object.'
    );
  }
  // Each output passed the object check above.
  const prefixes = /** @type {{ prefix?: unknown }[]} */ (outputs).map((output) => String(output.prefix || '').trim());
  if (prefixes.some((prefix) => !prefix)) {
    throw new Error('Canonical renderRequest output prefixes must be non-empty.');
  }
  return prefixes;
};

/** @param {({ selector?: { kind?: unknown, value?: unknown } | null } | null | undefined)[]} records */
const inferredImplicitBatchPrefixes = (records) => {
  const recordIds = records.map((record) => (
    record?.selector?.kind === 'recordId'
      ? String(record.selector.value || '').trim()
      : ''
  ));
  if (recordIds.some((recordId) => !recordId)) return null;
  return resolveCircularBatchPrefixes(
    recordIds.map((recordId) => ({ record_id: recordId })),
    null
  );
};

/**
 * @param {{ mode?: unknown }} renderRequest
 * @param {string} grouping
 * @param {({ selector?: { kind?: unknown, value?: unknown } | null } | null | undefined)[]} records
 * @param {string[]} prefixes
 * @param {boolean | null | undefined} circularPrefixExplicit
 */
const projectedOutputPrefix = (
  renderRequest,
  grouping,
  records,
  prefixes,
  circularPrefixExplicit
) => {
  if (renderRequest.mode === 'circular' && circularPrefixExplicit === false) {
    return '';
  }
  if (grouping !== 'batch') return prefixes[0] || 'out';
  const implicitPrefixes = inferredImplicitBatchPrefixes(records);
  if (
    circularPrefixExplicit !== true &&
    implicitPrefixes &&
    implicitPrefixes.every((prefix, index) => prefix === prefixes[index])
  ) {
    return '';
  }
  if (prefixes.length === 1) return prefixes[0];
  const firstMatch = prefixes[0]?.match(/^(.*)_1$/);
  const base = firstMatch?.[1] || '';
  return base && prefixes.every((prefix, index) => prefix === `${base}_${index + 1}`)
    ? base
    : '';
};

/**
 * The GC content mode a stored request's draft holds.
 * @param {Record<string, unknown>} overrides
 */
const projectGcContentMode = (overrides) => overrides.gc_content_mode || 'deviation';

/**
 * One circle's draft settings of a stored request (`oneCircleAdvOfLayout`): its Circular layout's, and what
 * leaving one circle restores (`oneCircleLeftOfRequest`) from the GC content mode and Hide GC Skew it draws.
 * @param {Partial<CanonicalCircularLayout> | null} circularLayout The request's layout when it is Circular.
 * @param {Record<string, unknown>} overrides @param {boolean} suppressSkew
 */
const projectOneCircleDraft = (circularLayout, overrides, suppressSkew) => oneCircleAdvOfLayout(
  circularLayout,
  oneCircleLeftOfRequest(
    { gc_content_mode: String(projectGcContentMode(overrides)), suppress_skew: suppressSkew },
    { gc_content_mode: createDefaultAdv('circular').gc_content_mode, suppress_skew: createDefaultForm().suppress_skew }
  )
);

/**
 * The GC content, GC skew and depth tracks' draft settings of a stored request: the
 * reader of `quantitativeTrackOverrides`.
 * @param {Record<string, unknown>} overrides @param {unknown} depthColor
 */
const projectQuantitativeTrackDraft = (overrides, depthColor) => ({
  gc_content_mode: projectGcContentMode(overrides),
  gc_content_min_percent: overrides.gc_content_min_percent ?? 0,
  gc_content_max_percent: overrides.gc_content_max_percent ?? 100,
  gc_content_show_axis: overrides.gc_content_show_axis !== false,
  gc_content_show_ticks: overrides.gc_content_show_ticks !== false,
  gc_content_axis_labels: readScalarAxisLabels(overrides.gc_content_axis_labels).value,
  gc_content_tick_interval: overrides.gc_content_large_tick_interval ?? null,
  gc_content_small_tick_interval: overrides.gc_content_small_tick_interval ?? null,
  gc_content_tick_font_size: overrides.gc_content_tick_font_size ?? null,
  gc_content_style: readSeriesStyle(overrides.gc_content_style).value,
  gc_content_negative_color: readOptionalColor(overrides.gc_content_negative_color).value,
  gc_content_baseline: readSeriesBaseline(overrides.gc_content_baseline).value,
  gc_skew_style: readSeriesStyle(overrides.gc_skew_style).value,
  gc_skew_baseline: readSeriesBaseline(overrides.gc_skew_baseline).value,
  depth_color: depthColor,
  depth_height: overrides.depth_height ?? null,
  depth_min: overrides.depth_min ?? null,
  depth_max: overrides.depth_max ?? null,
  depth_normalize: Boolean(overrides.depth_normalize),
  depth_show_axis: overrides.depth_show_axis !== false,
  depth_show_ticks: overrides.depth_show_ticks !== false,
  depth_axis_labels: readScalarAxisLabels(overrides.depth_axis_labels).value,
  depth_large_tick_interval: overrides.depth_large_tick_interval ?? null,
  depth_small_tick_interval: overrides.depth_small_tick_interval ?? null,
  depth_tick_font_size: overrides.depth_tick_font_size ?? null,
  depth_share_axis: Boolean(overrides.depth_share_axis)
});

/**
 * The identity the reader gives a record its File card `uid` reads, for a Multi-Record Canvas place
 * (`adv.multi_record_positions`): the card itself for a record that names no record of its file and draws one record;
 * else null, and the record's key names the place until the card's first settled read names it by identity
 * (`placeNamedCardRecords`, OV-3534), so Load and a paste (`installPastedRecords`, which gives the cards new uids)
 * read the places one way.
 * @param {IdentityRequestRecord | undefined} record
 * @param {ReadonlyMap<unknown, string>} cardOfRecord The card uid each request record reads.
 * @returns {string | null}
 */
const canvasRecordIdentity = (record, cardOfRecord) => {
  const uid = record === undefined ? undefined : cardOfRecord.get(record);
  return record !== undefined && uid !== undefined && !record.selector && record.cardinality === 'exactly_one' ? uid : null;
};
/**
 * The Multi-Record Canvas places of a request (`layout.multiRecordPositions`, `#k@row` tokens) as the draft holds them
 * (`adv.multi_record_positions`): each names the record its token names (`recordOrderPlaces`, the one Web reader of
 * it: a `#N`, the ID a record's selector names, or the ID Load read from the file of a record without one, OV-3313
 * review 2 M2) by the identity the reader gives that record (`canvasRecordIdentity`), else by its key, which is its
 * identity in a committed request (OV-2845); a token whose record is not known keeps its selector text (the first
 * settled read of the cards places it, `placeCircularRecordChoices`, OV-2906). The row is the one `recordOrderRows`
 * reads; a token whose row the renderer refuses is left out (Load refuses such a list in either Circular layout,
 * `refusedRecordPlacement`, OV-3313).
 * @param {unknown} tokens
 * @param {readonly unknown[]} sourceRecords The request's records, in its order.
 * @param {{ records: readonly IdentityRequestRecord[], projectedIndexBySourceIndex: ReadonlyMap<number, number>,
 *   cardOfRecord: ReadonlyMap<unknown, string>, readings: StoredLeafReadings }} reading `records`: the projected
 *   records the card of each is read for (`projectedIndexBySourceIndex` places a request record among them).
 * @returns {{ selector: string, row: number }[]}
 */
const canvasRecordPositions = (tokens, sourceRecords, { records, projectedIndexBySourceIndex, cardOfRecord, readings }) => {
  /** @param {number} index */
  const identityAt = (index) => canvasRecordIdentity(records[projectedIndexBySourceIndex.get(index) ?? -1], cardOfRecord);
  const list = Array.isArray(tokens) ? tokens : [];
  const rows = recordOrderRows(list);
  const { tokenRecords } = recordOrderPlaces(list, tokenRecordIds(sourceRecords, readings), 'circular');
  return list.flatMap((/** @type {unknown} */ token, /** @type {number} */ index) => {
    const row = rows[index];
    const record = tokenRecords[index];
    const recordKey = record === null || record < 0
      ? null : /** @type {UnvalidatedFields<'recordKey'>} */ (sourceRecords[record])?.recordKey;
    const named = record === null || record < 0 ? null : identityAt(record) ?? (typeof recordKey === 'string' && recordKey ? recordKey : null);
    return row === null ? [] : [{ selector: named ?? recordOrderSelector(token), row }];
  });
};
/**
 * The records each File card of a Circular canvas or batch names (`NamedCardRecords`), when every request record of
 * the card names one record of its file by its place or ID (OV-3530: Python's copy of some records of a file; OV-3531:
 * a CLI records table): the card draws those records alone, before its read and after it
 * (`namedCardRecordReading`). Load reads no file for it, so a Load leaves the Worker unconstructed. A card with a
 * record that draws its file whole, or that names no record, draws its file. Only a request without a stored Web
 * draft names records (a CLI or Python Session, Python's copy or paste reply): a Web draft holds the drawing's own
 * records off (`overlayModeSliceConfig`), its omission meaning every record ON, as dev and v0.14.5 read it, whatever
 * request it was saved beside (a Result's, or a request kept from a Load and saved again after the draft changed).
 * The draft config's `recordsNamed`, when a card names some (never saved).
 * @param {ReadonlyMap<unknown, string>} cardOfRecord The card uid each request record reads, in request order.
 * @param {string} grouping The request's grouping.
 * @param {unknown} storedConfig The stored draft config, if any.
 * @returns {{ recordsNamed?: NamedCardRecords[] }}
 */
const namedCardRecordsConfig = (cardOfRecord, grouping, storedConfig) => {
  /** @type {Map<string, NamedCardRecord[] | null>} */
  const named = new Map();
  if (grouping === 'single' || storedConfig != null) return {};
  cardOfRecord.forEach((uid, record) => {
    const { recordKey, cardinality, selector } = /** @type {IdentityRequestRecord} */ (record);
    const names = namedRecordSelectorOf(selector);
    const held = named.get(uid);
    named.set(uid, held === null || cardinality !== 'exactly_one' || !names ? null : [...(held ?? []), { recordKey, selector: names }]);
  });
  const recordsNamed = [...named].flatMap(([uid, records]) => (records === null ? [] : [{ uid, named: records }]));
  return recordsNamed.length ? { recordsNamed } : {};
};

/**
 * The file a Session resource holds some records of (OV-4329): each view of the resource carries the IDs of the
 * file's records that the stored records reading it name, which the next Generate writes again on the records that
 * read it (`sessionResourceSourceRecordIds`).
 * @param {SessionResourceTable} sessionResourceTable
 * @param {readonly ProjectionRecordView[]} records
 */
const holdStoredSourceRecordIds = (sessionResourceTable, records) => {
  records.forEach(({ source, sourceRecordIds }) => sourceRecordIds && storedRecordSourceResourceIds(source)
    .forEach((resourceId) => resourceId && holdSessionResourceSourceRecordIds(sessionResourceTable, resourceId, sourceRecordIds)));
};

/**
 * The records of a request the projection reads, with the rows a Linear request's records take (`storedLinearRecordRows`)
 * and, for a row its tokens list out of record order, each cell's place in it (`storedLinearCellPlaces`): each window
 * of a record drawn in several takes its place as its `column` (OV-3313 review 2 H1). With the Session's resource
 * table, its resources keep the IDs of the file's records the records name (`holdStoredSourceRecordIds`).
 * @param {{ mode: string, records?: unknown, layout?: { multiRecordPositions?: unknown } | null }} renderRequest
 * @param {StoredLeafReadings} readings
 * @param {SessionResourceTable | null} sessionResourceTable
 * @returns {{ storedRows: ReturnType<typeof storedLinearRecordRows>, cellPlaces: ReturnType<typeof storedLinearCellPlaces>,
 *   sourceRecords: ProjectionRecordView[] }}
 */
const placedProjectionRecords = (renderRequest, readings, sessionResourceTable) => {
  /** @type {ProjectionRecordView[]} */
  const records = Array.isArray(renderRequest.records) ? renderRequest.records : [];
  const storedRows = storedLinearRecordRows(records, renderRequest.layout?.multiRecordPositions, readings);
  const cellPlaces = renderRequest.mode === 'linear' ? storedLinearCellPlaces(records, storedRows) : null;
  const sourceRecords = records.map((record, index) => {
    const columns = cellPlaces?.windowColumns[index];
    return columns ? { ...record, windows: record.windows.map((window, at) => ({ ...window, column: columns[at] })) } : record;
  });
  if (sessionResourceTable) holdStoredSourceRecordIds(sessionResourceTable, sourceRecords);
  return { storedRows, cellPlaces, sourceRecords };
};

/**
 * The record display drafts a request projects for its records, which Load reads (`readRecordDisplayDrafts`) and
 * binds to their rows (`bindRecordDisplayDrafts`): one per record that names a File card and asks for a topology, a
 * start or a Reverse. A record selected by ID takes '#1' until its source's rows bind it to its own row by that ID
 * (OV-278); its ID keeps it apart from the other records of its file (OV-4394). A Circular record's draft names the
 * File card it reads (`circularCardOfRecord`); a record without a card has no row to bind a draft to.
 * @param {{ records: readonly CanonicalRecord[], mode: string, grouping: string,
 *   linearCards: readonly Partial<RequestLinearSeq>[], circularCardOfRecord: ReadonlyMap<unknown, string> }} input
 * @returns {RecordDisplayDraft[]}
 */
const projectedRecordDisplayDrafts = ({ records, mode, grouping, linearCards, circularCardOfRecord }) => (
  records.flatMap((record, index) => {
    // A whole record of a Circular grid or batch holds its Reverse in its draft (PD-OI-2242); a single Circular
    // record holds it in the form (`circular_reverse`), a Linear record in its File card, a crop in its windows.
    const reversed = mode === 'circular' && grouping !== 'single' && !record.windows.length
      && record.presentation.reverseComplement === true;
    const sourceUid = mode === 'linear' ? String(linearCards[index]?.uid || record.recordKey)
      : circularCardOfRecord.get(record);
    return sourceUid !== undefined
      && (record.display.isCircular != null || record.display.startCoordinate != null || reversed) ? [{
      sourceUid,
      selector: record.selector?.kind === 'recordIndex' ? `#${record.selector.index + 1}` : '#1',
      recordId: record.selector?.kind === 'recordId' ? record.selector.value : '',
      topologyOverride: record.display.isCircular,
      startCoordinate: record.display.startCoordinate,
      reverseComplementOverride: reversed ? true : null,
      anchorIntent: null
    }] : [];
  })
);

/**
 * A reader of unvalidated Session data (R14): the input is not typed.
 * @param {Record<string, any>} input
 */
export const projectCanonicalSessionRequest = ({
  renderRequest,
  resources: canonicalResources,
  webFiles = {},
  legacyFiles = null,
  storedConfig = null,
  initializeCliInputs = false,
  linearTrackSlotSchemaVersion = LINEAR_TRACK_SLOT_SCHEMA_VERSION,
  repairLegacyTableRows = false,
  sessionResourceTable = null,
  deferResourceContent = false,
  // The tables' texts Load read from their copies (`readEditorTableTexts`).
  resourceTexts = NO_RESOURCE_TEXTS,
  adoptCanonicalPayloads = false,
  markCardFileRows = false,
  bindingInputSlot,
  // Python's readings of the stored leaves the form cannot hold as stored (Load asks for them).
  leafReadings = NO_STORED_READINGS
}) => {
  // Every request reaches the projection at the current schema: a stored one
  // through its reader (`readStoredRenderRequest`), a new one from the writer.
  if (!renderRequest || renderRequest.schema !== CANONICAL_REQUEST_SCHEMA) {
    throw diagnosticError('INPUT_INVALID', { field: 'schema', reason: 'SESSION_FORMAT' });
  }
  if (!['circular', 'linear'].includes(renderRequest.mode)) {
    throw new Error('Unsupported canonical renderRequest mode.');
  }
  const { storedRows, cellPlaces, sourceRecords } = placedProjectionRecords(renderRequest, leafReadings, sessionResourceTable);
  sourceRecords.forEach((record) => canonicalRecordDisplay(record.display));
  if (!Array.isArray(renderRequest.diagramOptions?.featurePlacements)) {
    throw new Error('Canonical featurePlacements must be an array.');
  }
  canonicalFeaturePlacements(renderRequest.diagramOptions.featurePlacements, renderRequest.mode);
  if (!Array.isArray(renderRequest.diagramOptions?.featureOverrides)) {
    throw diagnosticError('INPUT_INVALID', { field: 'featureOverrides', reason: 'SESSION_FORMAT' });
  }
  const projectedFeatureOverrides = canonicalFeatureOverrides(renderRequest.diagramOptions.featureOverrides);
  const normalizedRecordOrdering = normalizeWebGridColumnOrdering(sourceRecords);
  const records = normalizedRecordOrdering.records;
  /**
   * @template T
   * @param {readonly T[]} values Indexed by the request's record order.
   * @returns {T[]}
   */
  const reorderRecordIndexedValues = (values) => (
    normalizedRecordOrdering.sourceIndexByProjectedIndex
      .map((sourceIndex) => values?.[sourceIndex])
  );
  if (records.length === 0) throw new Error('Canonical renderRequest records are required.');
  /** @type {ReturnType<typeof canonicalSimilarityAlignment> | null} */
  let similarityAlignment = null;
  /** @type {ReturnType<typeof canonicalRecordTranslations>} */
  let recordTranslations = [];
  if (renderRequest.mode === 'linear') {
    const layout = renderRequest.layout || {};
    if (Object.keys(layout).length > 0) {
      if (layout.recordGapPx !== null && (!Number.isFinite(layout.recordGapPx) || layout.recordGapPx < 0)) {
        throw new Error('renderRequest.layout.recordGapPx must be null or a finite non-negative number.');
      }
      if (layout.multiRecordPositions !== null && (
        !Array.isArray(layout.multiRecordPositions) ||
        layout.multiRecordPositions.some((/** @type {unknown} */ token) => typeof token !== 'string' || !token.trim())
      )) throw new Error(
        'renderRequest.layout.multiRecordPositions must be null or an array of non-empty text.'
      );
      if (layout.multiRecordPositions?.length && sourceRecords.some(
        (record) => record.presentation?.gridRow != null
      )) throw new Error(
        'Linear row placement must use record presentation or layout positions, not both.'
      );
      ({ similarityAlignment, recordTranslations } = canonicalLinearRecordLayout(renderRequest));
    }
  }
  const grouping = canonicalGrouping(renderRequest, records);
  const sourceOutputPrefixes = canonicalOutputPrefixes(
    renderRequest,
    grouping,
    records.length
  );
  const outputPrefixes = grouping === 'batch'
    ? reorderRecordIndexedValues(sourceOutputPrefixes)
    : sourceOutputPrefixes;
  let webMetadata = webFiles && typeof webFiles === 'object' && !Array.isArray(webFiles)
    ? webFiles
    : {};
  // The checked bindings; the CLI initialization below rebuilds them field by field.
  /** @type {Readonly<Record<string, unknown>> | undefined} */
  // A Load passes the input slot of the Session it reads (`c_gb` for a Session 41-48); a committed request
  // projected again (label reflow, orientation, alignment) holds its own mode's input slot (OV-1814).
  let explicitBindings = validateWebFileBindings(
    webMetadata, canonicalResources, bindingInputSlot ?? webBindingInputSlot(true, renderRequest.mode), renderRequest
  );
  // A CLI sidecar has no saved Web draft. Its empty writer slots are initial
  // values, not a user's cleared inputs. Keep real original CLI bindings (in
  // particular GFF + FASTA), and initialize absent slots from the typed request.
  // A saved Web draft, including explicit null/[] inputs, always wins unchanged.
  if (initializeCliInputs && storedConfig == null && explicitBindings) {
    /** @type {readonly string[]} */
    const originalInputFields = [webBindingInputSlot(true, renderRequest.mode)];
    // A const, so that the narrowing of `explicitBindings` reaches the closure.
    const bindings = explicitBindings;
    const hasOriginalInputs = originalInputFields.some((field) => {
      const value = bindings[field];
      return Array.isArray(value) ? value.length > 0 : value != null;
    });
    explicitBindings = Object.fromEntries(Object.entries(explicitBindings).filter(
      ([field, value]) => (hasOriginalInputs && originalInputFields.includes(field))
        || (value != null && (!Array.isArray(value) || value.length > 0))
    ));
    // A CLI binding uid (`cli-seq-N`) is only an initial value. The committed
    // request owns record identity, so each Linear file takes the recordKey
    // that Inherit matches against. A multi-record file, which Python expands
    // as `<fileKey>:<n>`, becomes one row per record. The request also owns
    // each record's selection, crop, and orientation: the CLI binds the input
    // file and writes them in the request, so a file of which the CLI drew
    // some records stays one File that draws only those records. A record
    // without a selector (a CLI Session that stored a copy of each drawn
    // record) takes the `#n` of its expanded recordKey.
    /** @type {Map<string, string[]>} */
    const recordKeysByFile = new Map();
    /** @type {Map<string, ProjectionRecordView>} */
    const recordsByKey = new Map();
    sourceRecords.forEach((record) => {
      const key = String(record.recordKey || '');
      const fileKey = recordKeyBase(key);
      recordKeysByFile.set(fileKey, [...(recordKeysByFile.get(fileKey) || []), key]);
      recordsByKey.set(key, record);
    });
    const fileRecordKeys = [...recordKeysByFile.keys()];
    if (renderRequest.mode === 'linear' && Array.isArray(explicitBindings.linearSeqs)
      && fileRecordKeys.every(Boolean)
      && fileRecordKeys.length === explicitBindings.linearSeqs.length) {
      explicitBindings = {
        ...explicitBindings,
        linearSeqs: explicitBindings.linearSeqs.flatMap((sequence, index) => (
          // A key of the map: `fileRecordKeys` lists its keys.
          /** @type {string[]} */ (recordKeysByFile.get(fileRecordKeys[index])).map((uid) => {
            const fields = linearSeqRecordFields(recordsByKey.get(uid), leafReadings);
            return {
              ...sequence,
              uid,
              ...fields,
              ...(fields.region_record_id || uid === fileRecordKeys[index] ? {} : {
                region_record_id: `#${uid.slice(fileRecordKeys[index].length + 1)}`
              })
            };
          })
        ))
      };
    }
    webMetadata = { ...webMetadata, bindings: explicitBindings };
  }
  const storedResourceOriginalNames = webMetadata.resourceOriginalNames;
  /** @type {Parameters<typeof storedComparisonSourceNames>[0][number][]} The request's nucleotide comparisons (Linear). */
  const storedComparisons = [];
  // The names a Session stored: a Web Save's, the CLI writer's for the file of each table option
  // (`cli_table_file_names`), or those Python gives a Session 31-45 in its move to the current writer and a Session
  // 46-50 that stores none at Load (`loaded_resource_display_names`, OV-3660), which names a table by its CLI file
  // binding too.
  /** @type {Readonly<Record<string, unknown>>} */
  const originalNameHints = storedResourceOriginalNames && typeof storedResourceOriginalNames === 'object' &&
    !Array.isArray(storedResourceOriginalNames) ? storedResourceOriginalNames : {};
  const resources = sessionResourceTable
    ? canonicalResources
    : resourcesWithOriginalNames(canonicalResources, originalNameHints);
  /** @type {ResourceFileResolver | null} */
  const resolveResourceFile = sessionResourceTable
    ? (resourceId, metadata = {}) => {
        const descriptor = adoptedSessionResourceDescriptor(
          sessionResourceTable,
          resourceId
        );
        // `String` is the property key the read used before: an id is text or a JSON value.
        const displayName = nameAsStored(metadata.name)
          || loadedResourceFileName(originalNameHints, String(resourceId), descriptor.name);
        return createSessionResourceFileView(
          sessionResourceTable,
          resourceId,
          {
            ...metadata,
            ...(displayName ? { name: displayName } : {})
          }
        );
      }
    : null;
  /** @type {readonly unknown[]} */
  const savedLinearRecordMetadata = Array.isArray(webMetadata.linearRecordMetadata)
    ? webMetadata.linearRecordMetadata
    : [];
  const savedLinearRecordMetadataByKey = new Map(
    savedLinearRecordMetadata
      .map((entry) => /** @type {const} */ ([
        String(/** @type {UnvalidatedFields<'recordKey'>} */ (entry)?.recordKey || ''), entry
      ]))
      .filter(([recordKey]) => recordKey)
  );
  const legacyLinearSequences = Array.isArray(legacyFiles?.linearSeqs)
    ? legacyFiles.linearSeqs
    : [];
  const projectedProteinPipeline = projectGeneratedProteinPipeline(
    (renderRequest.comparisons || []).find(
      (/** @type {UnvalidatedFields<'kind'>} */ comparison) => comparison?.kind === 'generatedProteinComparison'
    ),
    {
      adoptCanonicalPayloads,
      // A CLI Session has no saved controls: its draft takes the mode the CLI drew (OV-3037).
      storedMode: initializeCliInputs && storedConfig == null ? storedProteinResultMode(renderRequest.comparisons || []) : ''
    }
  );
  const comparisonsContainGeneratedProteinPipeline = (
    renderRequest.comparisons || []
  ).some((/** @type {UnvalidatedFields<'kind'>} */ comparison) => comparison?.kind === 'generatedProteinComparison');
  // A CLI sidecar has no Web comparison draft, so its plan is the Web default
  // (No comparison) unless the projection states one. Its editable protein
  // pipeline is the adjacent LOSATP comparison the CLI drew, or the Selected
  // pairs a Pairwise pipeline lists (built with the files below). Without -b or a
  // protein mode the CLI still writes its protein settings as a disabled
  // pipeline (mode `none`, no pairs): that draft selects no LOSATP program. A
  // read-only comparison (-b) reaches this projection as an empty list.
  const committedComparisons = renderRequest.comparisons || [];
  const cliLinearSidecar = initializeCliInputs && storedConfig == null
    && renderRequest.mode === 'linear';
  const cliDraftWithoutComparison = cliLinearSidecar && drawsNoComparison(committedComparisons);
  const cliProteinDraft = Boolean(cliLinearSidecar && projectedProteinPipeline && !cliDraftWithoutComparison);
  const {
    blastSource: _cliBlastSource, losatProgram: _cliLosatProgram, ...cliProteinSettings
  } = projectedProteinPipeline?.config || {};
  // The legacy file bag that the Web form state reads; its fields depend on the mode.
  /** @type {Record<string, any>} */
  const files = { linearSeqs: [] };
  // The uid of the File card each Circular record reads.
  /** @type {Map<unknown, string>} */
  const circularCardOfRecord = new Map();
  if (renderRequest.mode === 'circular') {
    // One File card per source file, in the order the records first read it
    // (OV-2878; the Circular counterpart of the Linear cards below). The uids
    // are the one card uid rule's (`cardUids`, D-12, OV-2904), over each file
    // its records read.
    /** @type {Map<string, { ids: Record<InputSlot, string | undefined>, record: (typeof records)[number], index: number }>} */
    const sourceFiles = new Map();
    // The card each record reads, by the place of its file among the cards.
    /** @type {Map<unknown, number>} */
    const cardIndexOfRecord = new Map();
    records.forEach((record) => {
      if (!record.recordKey) return;
      const ids = recordSourceSlotIds(record.source || {});
      const file = JSON.stringify([ids.gb ?? null, ids.gff ?? null, ids.fasta ?? null]);
      const held = sourceFiles.get(file) || { ids, record, index: sourceFiles.size };
      sourceFiles.set(file, held);
      cardIndexOfRecord.set(record, held.index);
    });
    const groups = [...sourceFiles.values()];
    const uids = cardUids(groups.map(({ record }) => ({ resourceId: requestRecordFile(record) })), records);
    cardIndexOfRecord.forEach((index, record) => circularCardOfRecord.set(record, uids[index]));
    files.circularSources = groups.map(({ ids }, index) => {
      const slotFile = (/** @type {InputSlot} */ slot) => {
        const id = ids[slot];
        return !id ? null : resolveResourceFile ? resolveResourceFile(id) : resourceAsLegacyFile(resources, id);
      };
      return { uid: uids[index], gb: slotFile('gb'), gff: slotFile('gff'), fasta: slotFile('fasta') };
    });
  } else {
    const recordFilesOf = linearCardRecordFiles();
    files.linearSeqs = records.map((record, index) => {
      const source = record.source || {};
      const sourceIndex = normalizedRecordOrdering.sourceIndexByProjectedIndex[index];
      const savedMetadata = savedLinearRecordMetadataByKey.get(String(record.recordKey || '')) ||
        savedLinearRecordMetadata[sourceIndex] || legacyLinearSequences[sourceIndex] || {};
      const fileDefinition = String(savedMetadata.fileDefinition ?? savedMetadata.file_definition ?? '');
      const fileSubtitle = String(savedMetadata.fileSubtitle ?? savedMetadata.file_subtitle ?? '');
      const recordLabel = String(record.presentation?.label || '');
      const recordSubtitle = String(record.presentation?.subtitle || '');
      const ids = recordSourceSlotIds(source);
      return {
        uid: String(record.recordKey || `canonical-seq-${index + 1}`),
        ...recordFilesOf(undefined, (slot) => ids[slot], (slot) => (!ids[slot] ? null
          : resolveResourceFile ? resolveResourceFile(ids[slot]) : resourceAsLegacyFile(resources, ids[slot]))),
        depth: null,
        blast: null,
        losat_gencode: readStoredCardGencode(Object.hasOwn(savedMetadata, 'losatGencode') ? savedMetadata.losatGencode : savedMetadata.losat_gencode).value,
        losat_filename: String(
          savedMetadata.losatFilename ?? savedMetadata.losat_filename ?? ''
        ),
        definition: resolveSavedRecordOverride({
          savedOverride: savedMetadata.recordDefinition,
          fileDefault: fileDefinition,
          resolved: recordLabel
        }),
        record_subtitle: resolveSavedRecordOverride({
          savedOverride: savedMetadata.recordSubtitle,
          fileDefault: fileSubtitle,
          resolved: recordSubtitle
        }),
        file_definition: fileDefinition,
        file_subtitle: fileSubtitle,
        ...linearSeqRecordFields(record, leafReadings)
      };
    });
    files.linearComparisons = [];
    files.linearCanonicalComparisons = [];
    (renderRequest.comparisons || [])
      .filter((/** @type {UnvalidatedFields<'kind'>} */ comparison) => comparison?.kind === 'nucleotideBlast')
      .forEach((
        // The filter kept only comparisons with a kind: none is null.
        /** @type {NonNullable<UnvalidatedFields<'queryRecordIndex' | 'subjectRecordIndex' | 'resourceId' | 'sourceName'>>} */ comparison,
        /** @type {number} */ index
      ) => {
        const queryIndex = normalizedRecordOrdering.projectedIndexBySourceIndex
          .get(Number(comparison.queryRecordIndex));
        const subjectIndex = normalizedRecordOrdering.projectedIndexBySourceIndex
          .get(Number(comparison.subjectRecordIndex));
        const file = resolveResourceFile
          ? resolveResourceFile(comparison.resourceId, storedComparisonFileName(comparison))
          : { ...resourceAsLegacyFile(resources, comparison.resourceId), ...storedComparisonFileName(comparison) };
        // An unmapped source index is undefined; it never named a sequence here.
        if (queryIndex === undefined || subjectIndex === undefined) return;
        if (files.linearSeqs[queryIndex] && subjectIndex === queryIndex + 1) {
          files.linearSeqs[queryIndex].blast = file;
        }
        if (!files.linearSeqs[queryIndex] || !files.linearSeqs[subjectIndex]) return;
        const loadedSourceName = loadedComparisonSourceName(comparison);
        files.linearComparisons.push({
          id: `linear-comparison-canonical-${index + 1}`,
          queryUid: files.linearSeqs[queryIndex].uid,
          subjectUid: files.linearSeqs[subjectIndex].uid,
          source: 'upload',
          file,
          loadedSourceName
        });
        storedComparisons.push({
          queryUid: files.linearSeqs[queryIndex].uid, subjectUid: files.linearSeqs[subjectIndex].uid,
          resourceId: String(comparison.resourceId || ''), loadedSourceName
        });
      });
    (renderRequest.comparisons || []).forEach((/** @type {CanonicalComparison} */ comparison) => {
      if (isResourceBackedCanonicalComparison(comparison)) {
        const sourceQueryRecordIndex = Number(comparison.queryRecordIndex);
        const sourceSubjectRecordIndex = Number(comparison.subjectRecordIndex);
        const queryRecordIndex = normalizedRecordOrdering.projectedIndexBySourceIndex
          .get(sourceQueryRecordIndex);
        const subjectRecordIndex = normalizedRecordOrdering.projectedIndexBySourceIndex
          .get(sourceSubjectRecordIndex);
        if (
          comparison.kind === 'precomputedProteinComparison' &&
          (
            queryRecordIndex === undefined ||
            subjectRecordIndex === undefined ||
            !Number.isInteger(queryRecordIndex) ||
            !Number.isInteger(subjectRecordIndex) ||
            !files.linearSeqs[queryRecordIndex] ||
            !files.linearSeqs[subjectRecordIndex]
          )
        ) return;
        files.linearCanonicalComparisons.push(
          {
            ...mapResourceBackedCanonicalComparison(
              comparison,
              () => resolveResourceFile
                ? resolveResourceFile(comparison.resourceId)
                : resourceAsLegacyFile(resources, comparison.resourceId)
            ),
            ...(comparison.kind === 'precomputedProteinComparison'
              ? { queryRecordIndex, subjectRecordIndex }
              : {}),
            // This is in-memory projection provenance, not a canonical-schema
            // field. Direct CLI/Python comparison options have no Web pipeline
            // marker and must survive a projection/rebuild unchanged.
            ...(
              !comparisonsContainGeneratedProteinPipeline
                ? { canonicalInput: true }
                : {}
            )
          }
        );
        return;
      }
      if (comparison?.kind === 'generatedProteinComparison') {
        const projectedComparison = adoptCanonicalPayloads
          ? { ...comparison }
          : cloneCanonicalJsonValue(comparison);
        projectedComparison.pairs = (Array.isArray(comparison.pairs) ? comparison.pairs : [])
          .map((/** @type {UnvalidatedFields<'queryRecordIndex' | 'subjectRecordIndex'>} */ pair) => ({
            queryRecordIndex: normalizedRecordOrdering.projectedIndexBySourceIndex
              .get(Number(pair?.queryRecordIndex)),
            subjectRecordIndex: normalizedRecordOrdering.projectedIndexBySourceIndex
              .get(Number(pair?.subjectRecordIndex))
          }));
        files.linearCanonicalComparisons.push(
          projectedComparison
        );
        (Array.isArray(comparison.pairs) ? comparison.pairs : [])
          .forEach((
            /** @type {UnvalidatedFields<'queryRecordIndex' | 'subjectRecordIndex'>} */ pair,
            /** @type {number} */ index
          ) => {
            const queryIndex = normalizedRecordOrdering.projectedIndexBySourceIndex
              .get(Number(pair?.queryRecordIndex));
            const subjectIndex = normalizedRecordOrdering.projectedIndexBySourceIndex
              .get(Number(pair?.subjectRecordIndex));
            if (queryIndex === undefined || subjectIndex === undefined) return;
            if (!files.linearSeqs[queryIndex] || !files.linearSeqs[subjectIndex]) return;
            files.linearComparisons.push({
              id: `linear-comparison-canonical-losat-${index + 1}`,
              queryUid: files.linearSeqs[queryIndex].uid,
              subjectUid: files.linearSeqs[subjectIndex].uid,
              source: 'losat',
              file: null
            });
          });
      }
    });
  }

  const options = renderRequest.diagramOptions || {};
  const canonicalDepth = projectCanonicalDepthTracks({
    options,
    records,
    resources,
    mode: renderRequest.mode,
    resolveResourceFile
  });
  const projectedCircularSizeMode = renderRequest.mode === 'circular'
    ? requireCurrentCircularMultiRecordSizeMode(renderRequest.layout?.multiRecordSizeMode)
    : 'auto';
  const sourceDepthRows = canonicalDepth?.sourceRows || (
    Array.isArray(options.depthTrackFiles) ? options.depthTrackFiles : []
  );
  const depthRows = sourceDepthRows.length > 0
    ? reorderRecordIndexedValues(sourceDepthRows)
    : sourceDepthRows;
  const depthFileRows = canonicalDepth?.fileRows
    ? reorderRecordIndexedValues(canonicalDepth.fileRows)
    : null;
  if (depthRows.length > 0) {
    if (depthRows.length !== records.length || depthRows.some((/** @type {unknown} */ row) => !Array.isArray(row))) {
      throw new Error(
        `Canonical ${renderRequest.mode === 'circular' ? 'Circular' : 'Linear'} Depth matrix must contain one row per record (${records.length}).`
      );
    }
  }
  if (renderRequest.mode === 'circular' && depthRows.length > 0) {
    files.c_depth = normalizeRecordMajorDepthFileRows(
      // Each row is an array: the check above throws otherwise.
      depthFileRows || depthRows.map((/** @type {readonly UnvalidatedFields<'resourceId'>[]} */ row) => row.map((ref) => (
        ref?.resourceId
          ? (resolveResourceFile
              ? resolveResourceFile(ref.resourceId)
              : resourceAsLegacyFile(resources, ref.resourceId))
          : null
      ))),
      records.length
    );
  }
  if (renderRequest.mode === 'linear') {
    // Each row is an array: the check above throws otherwise.
    depthRows.forEach((
      /** @type {readonly UnvalidatedFields<'resourceId'>[]} */ row,
      /** @type {number} */ index
    ) => {
      if (!files.linearSeqs[index] || !Array.isArray(row)) return;
      const depth = depthFileRows?.[index] || row
        .map((ref) => ref?.resourceId
          ? (resolveResourceFile
              ? resolveResourceFile(ref.resourceId)
              : resourceAsLegacyFile(resources, ref.resourceId))
          : null);
      files.linearSeqs[index].depth = depth.length > 1 ? depth : (depth[0] || null);
    });
  }
  // Sessions 31–39 (repairLegacyTableRows) read these three tables as the
  // current writer writes them; the Load dialog lists the rows read so.
  /** @type {LoadRepair[]} */
  const legacyTableRepairs = [];
  /**
   * @template {{ repairs?: readonly TableRepair[] | null }} P
   * @param {string} table
   * @param {{ resourceId: unknown }} ref Its `resourceId` is set: each caller checks it.
   * @param {(text: string, options: { legacyRows: boolean }) => P} parse
   * @returns {P}
   */
  const readLegacyTable = (table, ref, parse) => {
    // `resourceTextFromRef` read a set id so: a property key is the id's string form.
    const parsed = readSessionTable(table, () => parse(
      loadedResourceText(resources, String(ref.resourceId), resourceTexts), { legacyRows: repairLegacyTableRows }
    ));
    legacyTableRepairs.push(...(parsed.repairs || []).map(({ row, repair }) => loadRepair({
      code: `table-row-${repair}`, path: table, effect: repair === 'joined' ? 'changed' : 'dropped', line: row
    })));
    return parsed;
  };
  const {
    defaultColors: defaultColorsRef, colorTable: colorTableRef, whitelist: whitelistRef, priority: qualifierPriorityRef,
    visibility: visibilityRef, labelOverrides: labelOverrideRef
  } = editorTableTextRefs(renderRequest);
  let projectedDefaultColors = deferResourceContent
    && storedConfig?.colors
    && typeof storedConfig.colors === 'object'
    && !Array.isArray(storedConfig.colors)
    ? storedConfig.colors
    : {};
  if (defaultColorsRef?.resourceId) {
    files.d_color = requestTableFile(webMetadata.bindings, 'd_color', defaultColorsRef.resourceId, resources, resolveResourceFile);
    if (!deferResourceContent) {
      projectedDefaultColors = readLegacyTable('default-colors', defaultColorsRef, parseColorTable).colors;
    }
  }
  let projectedSpecificRules = deferResourceContent && Array.isArray(storedConfig?.rules)
    ? storedConfig.rules
    : [];
  if (colorTableRef?.resourceId) {
    files.t_color = requestTableFile(webMetadata.bindings, 't_color', colorTableRef.resourceId, resources, resolveResourceFile);
    if (!deferResourceContent) {
      projectedSpecificRules = readSessionTable('specific-colors', () => parseSpecificRules(
        resourceTextFromRef(resources, colorTableRef, resourceTexts)
      )).rules;
    }
  }
  let projectedWhitelist = deferResourceContent && Array.isArray(storedConfig?.whitelist)
    ? storedConfig.whitelist
    : [];
  if (whitelistRef) {
    files.whitelist = requestTableFile(webMetadata.bindings, 'whitelist', whitelistRef.resourceId, resources, resolveResourceFile);
    if (!deferResourceContent) {
      projectedWhitelist = readLegacyTable('label-whitelist', whitelistRef, parseWhitelistRules).rules;
    }
  }
  let projectedPriorityRules = deferResourceContent
    && Array.isArray(storedConfig?.qualifierPriorityRules)
    ? storedConfig.qualifierPriorityRules
    : [];
  if (qualifierPriorityRef) {
    files.qualifier_priority = requestTableFile(webMetadata.bindings, 'qualifier_priority', qualifierPriorityRef.resourceId, resources, resolveResourceFile);
    if (!deferResourceContent) {
      projectedPriorityRules = readLegacyTable('qualifier-priority', qualifierPriorityRef, parsePriorityRules).rules;
    }
  }
  // OV-1280: a Session 48 without a Web draft (CLI, Python) holds its tables
  // only as the cards' files, so each row read from one is its card's row.
  const fromCardFiles = markCardFileRows && !deferResourceContent;
  if (fromCardFiles) {
    if (colorTableRef?.resourceId) projectedSpecificRules = markedRows(projectedSpecificRules, 't_color');
    if (whitelistRef) projectedWhitelist = markedRows(projectedWhitelist, 'whitelist');
    if (qualifierPriorityRef) projectedPriorityRules = markedRows(projectedPriorityRules, 'qualifier_priority');
  }
  const projectedFeatureVisibilityRules = !deferResourceContent && visibilityRef
    ? readSessionTable('feature-visibility', () => parseFeatureVisibilityRules(
        resourceTextFromRef(resources, visibilityRef, resourceTexts)
      )).rules
    : [];
  const projectedLabelOverrideRows = !deferResourceContent && labelOverrideRef
    ? readSessionTable('label-overrides', () => parseLabelOverrideTsv(
      resourceTextFromRef(resources, labelOverrideRef, resourceTexts)
    )).map((row) => ({
        recordId: row.recordId,
        featureType: row.featureType,
        qualifier: row.qualifier,
        valueRegex: row.valueRegex,
        labelText: row.labelText
      }))
    : [];
  if (renderRequest.mode === 'circular' && Array.isArray(options.conservationBlastFiles)) {
    files.c_conservation_blasts = options.conservationBlastFiles
      .map((/** @type {UnvalidatedFields<'resourceId'>} */ ref) => ref?.resourceId
        ? (resolveResourceFile
            ? resolveResourceFile(ref.resourceId)
            : resourceAsLegacyFile(resources, ref.resourceId))
        : null)
      .filter(Boolean);
    const storedConservationSource = String(
      storedConfig?.circularConservation?.source || ''
    ).trim().toLowerCase();
    if (
      webMetadata.conservationBlastSource === 'losat-cache' ||
      storedConservationSource === 'losat'
    ) {
      files.c_conservation_blasts_source = 'losat-cache';
    }
  }
  // Each ring's genome files, in their order: the request's references
  // (request schema 10), else the Web metadata's resource IDs, one list per
  // ring (one ID or null per ring in a Session 50 or older, `ringGenomeIdLists`).
  if (renderRequest.mode === 'circular' && Array.isArray(options.conservationFastaFiles)) {
    files.c_conservation_sequence_sources = ringResourceFiles(ringGenomeIdLists(options.conservationFastaFiles.map(
      (/** @type {unknown} */ ringFiles) => (Array.isArray(ringFiles) ? ringFiles : [])
        .map((/** @type {UnvalidatedFields<'resourceId'>} */ ref) => ref?.resourceId)
    )), resources, resolveResourceFile);
  } else if (
    renderRequest.mode === 'circular'
    && Array.isArray(webMetadata.conservationSequenceSources)
  ) {
    files.c_conservation_sequence_sources = ringResourceFiles(
      ringGenomeIdLists(webMetadata.conservationSequenceSources), resources, resolveResourceFile
    );
  }
  if (
    renderRequest.mode === 'circular'
    && Array.isArray(webMetadata.conservationLosatFastaSources)
  ) {
    files.c_conservation_fastas = ringResourceFiles(
      ringGenomeIdLists(webMetadata.conservationLosatFastaSources), resources, resolveResourceFile
    );
  }
  // The ribbons between the records of one circle: their draft (`adv.ribbons`) and their tables, at the places its
  // rows name (`files.c_ribbon_tables`). A Circular request's records are the request's own (`placedProjectionRecords`).
  const ribbonProjection = projectCircularRibbonDraft(
    renderRequest.mode === 'circular' ? options.ribbons : null, renderRequest.records
  );
  if (ribbonProjection.tableResourceIds.length > 0) {
    files.c_ribbon_tables = ribbonProjection.tableResourceIds.map((resourceId) => (resolveResourceFile
      ? resolveResourceFile(resourceId)
      : resourceAsLegacyFile(resources, resourceId)));
  }
  // The tables the request reads, each named as `requestTableFile` names it.
  const requestTableFiles = Object.fromEntries(REQUEST_TABLE_FILE_SLOTS.map((slot) => [slot, files[slot] || null]));
  Object.assign(files, applyWebFileBindings(
    files,
    webMetadata,
    resources,
    {
      resolveResourceFile, sessionResourceTable, adoptCanonicalPayloads,
      loadedSourceNameOf: storedComparisonSourceNames(storedComparisons, storedConfig?.linearComparisonPlan)
    }
  ));
  const explicitOverrides = Object.fromEntries(
    Object.entries(options.configOverrides || {}).filter(
      ([, value]) => value !== null && value !== undefined
    )
  );
  const currentTrackDefaults = trackDefaultsForMode(renderRequest.mode);
  const sparseConfigDefaults = {
    [CONFIG_OVERRIDE_PATHS.showGc]: currentTrackDefaults.gc,
    [CONFIG_OVERRIDE_PATHS.showSkew]: currentTrackDefaults.skew,
    ...(renderRequest.mode === 'linear'
      ? {
          [CONFIG_OVERRIDE_PATHS.linearAxisStrokeColor]:
            modeProfile('linear').linearAxisColor
        }
      : {})
  };
  const canonicalOverrides = {
    ...(
      options.config === null || options.config === undefined
        ? sparseConfigDefaults
        : {}
    ),
    ...projectFullConfigOverrides(options.config, renderRequest.mode),
    ...projectExplicitConfigOverrides(explicitOverrides, renderRequest.mode)
  };
  const overrides = {
    ...projectCanonicalConfigOverrides(canonicalOverrides, renderRequest.mode),
    ...projectLegacyFlatConfigOverrides(explicitOverrides)
  };
  const projectedLinearLabelPlacement = renderRequest.mode === 'linear'
    ? requireCurrentLinearLabelPlacement(overrides.label_placement)
    : 'auto';
  // A length Python reads otherwise than stored (`"50kb"`, a Python API Session) takes Python's reading; one
  // Python refuses is off, with a row.
  const projectedWrapLength = wrapFormValue(renderRequest.mode === 'linear' ? overrides.linear_wrap_length : null, leafReadings);
  if (projectedWrapLength.lost) {
    legacyTableRepairs.push(loadRepair({
      code: 'setting-replaced', path: CONFIG_OVERRIDE_PATHS.linearWrapLength, effect: 'dropped',
      setting: 'config.form.linear_wrap_length',
      stored: typeof overrides.linear_wrap_length === 'string' ? overrides.linear_wrap_length : JSON.stringify(overrides.linear_wrap_length)
    }));
  }
  // A figure length Python reads otherwise than stored (`"180 MM"`) takes Python's reading; one Python refuses is
  // Auto, with a row.
  const projectedFigureSize = Object.fromEntries(/** @type {const} */ (['width', 'height']).map((side) => {
    const stored = overrides[`figure_${side}`];
    const reading = figureLengthFormValue(side, stored, leafReadings);
    if (reading.lost) {
      legacyTableRepairs.push(loadRepair({
        code: 'setting-replaced', path: side === 'width' ? FIGURE_WIDTH_PATH : FIGURE_HEIGHT_PATH, effect: 'dropped',
        setting: side === 'width' ? 'config.form.figure_width' : 'config.form.figure_height',
        stored: typeof stored === 'string' ? stored : JSON.stringify(stored)
      }));
    }
    return [side, reading.value];
  }));
  const comparisonHeight = classifyOptionalPositiveNumber(overrides.comparison_height);
  if (renderRequest.mode === 'linear' && comparisonHeight.status === 'invalid') {
    throw diagnosticError('INPUT_INVALID', { field: 'match_height', reason: 'POSITIVE_OR_AUTO' });
  }
  const tracks = options.tracks || {};
  const projectedCircularTrackSlots = renderRequest.mode === 'circular'
    ? requestCircularTrackSlots(tracks, options.dinucleotide || 'GC', overrides.track_type || 'tuckin') ?? []
    : [];
  const projectedLinearTrackSlots = renderRequest.mode === 'linear'
    // An array of rows migrates to an array of rows.
    ? /** @type {LinearTrackSlot[]} */ (migrateLinearTrackSlotsToCurrentSchema(
        parseLinearTrackSlotSpecs(tracks.linearTrackSlots, options.dinucleotide || 'GC'),
        linearTrackSlotSchemaVersion
      ))
    : [];
  // A request without an Axis index draws each slot on its own side; the Web stack holds the sides as places
  // (`stackTrackSlotsBySide`; OV-3079, OV-3155).
  const circularPreset = overrides.track_type || 'tuckin';
  const circularStack = Array.isArray(tracks.circularTrackSlots) && (tracks.circularTrackAxisIndex ?? null) === null
    ? stackTrackSlotsBySide(projectedCircularTrackSlots, (slot) => effectiveSlotPlacement(slot, circularPreset), 'outside')
    : { slots: circularRequestSlotsWithPlacedLanes(projectedCircularTrackSlots, tracks.circularTrackAxisIndex), axisIndex: tracks.circularTrackAxisIndex ?? null };
  const linearStack = Array.isArray(tracks.linearTrackSlots) && (tracks.linearTrackAxisIndex ?? null) === null
    ? stackTrackSlotsBySide(projectedLinearTrackSlots, effectiveLinearSlotPlacement, 'above')
    : { slots: projectedLinearTrackSlots, axisIndex: tracks.linearTrackAxisIndex ?? null };
  const depthMetadataFields = [
    options.depthTrackLabels,
    options.depthTrackColors,
    options.depthTrackHeights,
    options.depthTrackLargeTickIntervals,
    options.depthTrackSmallTickIntervals,
    options.depthTrackTickFontSizes
  ];
  const referencedDepthTrackWidth = [
    ...projectedCircularTrackSlots,
    ...projectedLinearTrackSlots
  ].reduce((width, slot) => {
    if (slot?.renderer !== 'depth') return width;
    const trackIndex = parseDepthTrackIndexIdentity(
      slot?.params?.track_index ?? 0,
      `Depth slot '${slot?.id || ''}' track_index`
    );
    return Math.max(width, trackIndex + 1);
  }, 0);
  const projectedDepthTrackCount = canonicalDepth
    ? canonicalDepth.tracks.length
    : Math.max(
        0,
        ...depthRows.map((/** @type {unknown} */ row) => Array.isArray(row) ? row.length : 0),
        ...depthMetadataFields.map((values) => Array.isArray(values) ? values.length : 0),
        referencedDepthTrackWidth
      );
  validateTrackSlotBindingInvariants(projectedCircularTrackSlots, {
    modeLabel: 'Circular',
    layoutKind: 'circular',
    supportedRenderers: CIRCULAR_TRACK_RENDERERS,
    supportedSides: ['inside', 'outside', 'overlay'],
    anchorlessRenderers: ['ticks', 'spacer'],
    depthTrackCount: projectedDepthTrackCount
  });
  validateTrackSlotBindingInvariants(projectedLinearTrackSlots, {
    modeLabel: 'Linear',
    layoutKind: 'linear',
    supportedRenderers: LINEAR_TRACK_RENDERERS,
    supportedSides: ['above', 'below', 'overlay'],
    anchorlessRenderers: ['spacer'],
    depthTrackCount: projectedDepthTrackCount
  });
  validateProjectedDepthSources(depthRows, projectedDepthTrackCount);
  if (
    !canonicalDepth &&
    renderRequest.mode === 'circular' &&
    Array.isArray(options.depthTrackHeights) &&
    options.depthTrackHeights.some((/** @type {unknown} */ height) => height !== null && height !== undefined)
  ) {
    throw new Error('diagramOptions.depthTrackHeights must contain only null values for Circular requests.');
  }
  const projectedDepthColor = overrides.depth_color || '#4A90E2';
  const projectedDepthTracks = canonicalDepth?.tracks.map((track) => ({
    ...track,
    color: importedDepthSeriesColor(track.color, projectedDepthColor)
  })) || Array.from(
    { length: projectedDepthTrackCount },
    (_, index) => ({
      label: String(options.depthTrackLabels?.[index] ?? ''),
      color: importedDepthSeriesColor(options.depthTrackColors?.[index], projectedDepthColor),
      height: projectOptionalNumber(options.depthTrackHeights?.[index], { field: 'height' }),
      large_tick_interval: projectOptionalNumber(options.depthTrackLargeTickIntervals?.[index], { field: 'large_tick_interval' }),
      small_tick_interval: projectOptionalNumber(options.depthTrackSmallTickIntervals?.[index], { field: 'small_tick_interval' }),
      tick_font_size: projectOptionalNumber(options.depthTrackTickFontSizes?.[index], { field: 'tick_font_size' })
    })
  );
  const circularPresentationRecord = (
    renderRequest.mode === 'circular' && grouping === 'single' && records.length === 1
  ) ? records[0] : null;
  // The crops of a grid's or batch's records, each by its card and its selector there (PD-OI-044 scenario
  // revision 5); a window's orientation holds a record-wide reverse complement (`cropFieldsOfWindows`).
  const circularRecordRanges = renderRequest.mode === 'circular' && grouping !== 'single'
    ? readCircularRecordRanges(records.flatMap((record) => {
      const { only, listed } = cropFieldsOfWindows(record);
      const windows = only ? [only] : listed;
      const source = circularCardOfRecord.get(record);
      return windows.length && source
        ? [{ source, record: cardRecordText(record, leafReadings), windows: windows.map((window) => ({ ...window, column: null })) }]
        : [];
    }))
    : [];
  // The crop the Start/End fields hold, or the window across the origin the list holds (D-45).
  const {
    only: circularPresentationRegion, listed: circularWindows, reverse: circularReverse
  } = cropFieldsOfWindows(circularPresentationRecord);
  const flatFormFields = formFieldsOfFlatConfig(overrides, renderRequest.mode);
  const form = {
    prefix: projectedOutputPrefix(
      renderRequest,
      grouping,
      records,
      outputPrefixes,
      webMetadata.circularOutputPrefixExplicit
    ),
    plot_title: options.plotTitle || '',
    // A Linear request has no Circular grouping; keep the fresh default.
    multi_record_canvas: renderRequest.mode === 'circular'
      ? grouping === 'grid'
      : WEB_UX_PROFILE.circular.gridByDefault,
    circular_record_selector: circularPresentationRecord
      ? cardRecordText(circularPresentationRecord, leafReadings)
      : '',
    circular_region_start: circularPresentationRegion?.start ?? null,
    circular_region_end: circularPresentationRegion?.end ?? null,
    circular_windows: circularWindows,
    circular_record_ranges: circularRecordRanges,
    circular_reverse: circularReverse,
    circular_record_label: circularPresentationRecord?.presentation?.label || '',
    circular_record_subtitle: circularPresentationRecord?.presentation?.subtitle || '',
    ...flatFormFields,
    show_depth: Boolean(overrides.show_depth),
    separate_strands: Boolean(overrides.strandedness),
    track_type: overrides.track_type || 'tuckin',
    show_scale: overrides.show_scale !== false,
    align_center: Boolean(overrides.align_center),
    keep_definition_left_aligned: Boolean(overrides.keep_definition_left_aligned),
    normalize_length: Boolean(overrides.normalize_length),
    linear_wrap_length: projectedWrapLength.value,
    figure_width: projectedFigureSize.width,
    figure_height: projectedFigureSize.height,
    species: renderRequest.mode === 'circular' ? (options.species || '') : '',
    strain: renderRequest.mode === 'circular' ? (options.strain || '') : ''
  };
  const projectedFeatureShapes = normalizeFeatureRenderingMap(options.featureShapes || {});
  if (
    !Object.prototype.hasOwnProperty.call(projectedFeatureShapes, 'repeat_region') &&
    Array.isArray(options.selectedFeaturesSet) &&
    options.selectedFeaturesSet.includes('repeat_region')
  ) {
    projectedFeatureShapes.repeat_region = defaultFeatureRendering('repeat_region');
  }
  const sparseFeatureTypes = MODE_DEFAULT_FEATURE_TYPES;
  const currentComparisonDefaults = comparisonFiltersForMode(renderRequest.mode);
  const sparseComparisonDefaults = {
    ...currentComparisonDefaults,
    alignmentLength: currentComparisonDefaults.alignment_length
  };
  const adv = {
    features: options.selectedFeaturesSet ?? [...sparseFeatureTypes],
    feature_shapes: projectedFeatureShapes,
    arrow_head_length_ratio: arrowHeadLengthRatioForState(
      overrides.arrow_head_length_ratio
    ),
    arrow_shaft_width_ratio: normalizeArrowShaftWidthRatio(
      overrides.arrow_shaft_width_ratio
    ),
    font_family: overrides.font_family ?? null,
    nt: options.dinucleotide || 'GC',
    window_size: options.window ?? null,
    step_size: options.step ?? null,
    label_rendering: overrides.label_rendering || 'auto',
    // A request without a label style drew its mode's default, which Load gives a missing field.
    ...(Object.hasOwn(overrides, 'label_line') ? { label_line: overrides.label_line } : {}),
    ...(Object.hasOwn(overrides, 'label_protection') ? { label_protection: overrides.label_protection } : {}),
    ...(Object.hasOwn(overrides, 'italic_gene_labels') ? { italic_gene_labels: overrides.italic_gene_labels === true } : {}),
    identity_scale: Array.isArray(overrides.identity_scale) ? [...overrides.identity_scale] : null,
    circular_label_placement: renderRequest.mode === 'circular'
      ? (overrides.circular_label_placement || 'horizontal')
      : 'horizontal',
    label_placement: projectedLinearLabelPlacement,
    circular_label_spacing: renderRequest.mode === 'circular'
      ? (overrides.circular_label_spacing ?? null)
      : null,
    linear_label_spacing: renderRequest.mode === 'linear'
      ? (overrides.linear_label_spacing ?? null)
      : null,
    plot_title_font_size: options.plotTitleFontSize ?? overrides.plot_title_font_size ?? null,
    def_font_size: overrides[DEFINITION_FONT_FLAT_CONFIG_KEY[renderRequest.mode === 'circular' ? 'circular' : 'linear']] ?? null,
    circular_definition_interval: renderRequest.mode === 'circular' ? (overrides.circular_definition_interval ?? null) : null,
    label_font_size: overrides.label_font_size ?? null,
    label_rotation: renderRequest.mode === 'linear' ? (overrides.label_rotation ?? null) : null,
    block_stroke_width: overrides.block_stroke_width ?? null,
    block_stroke_color: overrides.block_stroke_color ?? null,
    line_stroke_width: overrides.line_stroke_width ?? null,
    line_stroke_color: overrides.line_stroke_color ?? null,
    axis_stroke_width: renderRequest.mode === 'circular'
      ? (overrides.circular_axis_stroke_width ?? null)
      : (overrides.linear_axis_stroke_width ?? null),
    axis_stroke_color: renderRequest.mode === 'circular'
      ? (overrides.circular_axis_stroke_color ?? null)
      : (overrides.linear_axis_stroke_color ?? null),
    legend_box_size: overrides.legend_box_size ?? null,
    legend_font_size: overrides.legend_font_size ?? null,
    circular_grouping_intent: renderRequest.mode === 'circular'
      ? grouping
      : 'auto',
    multi_record_size_mode: projectedCircularSizeMode,
    multi_record_min_radius_ratio: renderRequest.layout?.multiRecordMinRadiusRatio ?? 0.55,
    multi_record_column_gap_ratio: renderRequest.layout?.multiRecordColumnGapRatio ?? 0.10,
    multi_record_row_gap_ratio: renderRequest.layout?.multiRecordRowGapRatio ?? 0.05,
    ...projectOneCircleDraft(renderRequest.mode === 'circular' ? renderRequest.layout : null, overrides, flatFormFields.suppress_skew === true),
    center_reserved_radius: tracks.centerReservedRadius ?? null,
    resolve_overlaps: Boolean(overrides.resolve_overlaps),
    feature_overlap_tolerance_bp: overrides.feature_overlap_tolerance_bp ?? 0,
    comparison_height: renderRequest.mode === 'linear' && comparisonHeight.status === 'valid'
      ? comparisonHeight.value
      : null,
    feature_height: overrides.default_cds_height ?? null,
    gc_height: overrides.gc_height ?? null,
    track_axis_gap: overrides.linear_track_axis_gap ?? null,
    linear_definition_line_styles: overrides.linear_definition_line_styles || {},
    linear_show_replicon: Boolean(overrides.linear_definition_show_replicon),
    // A Circular request has no Linear display values; keep the fresh Auto.
    linear_accession_visibility: renderRequest.mode !== 'linear' ? 'auto'
      : overrides.linear_definition_show_accession !== false ? 'show' : 'hide',
    linear_length_visibility: renderRequest.mode !== 'linear' ? 'auto'
      : overrides.linear_definition_show_length !== false ? 'show' : 'hide',
    keep_full_definition_with_plot_title: Boolean(options.keepFullDefinitionWithPlotTitle),
    show_definition: renderRequest.mode !== 'circular' || overrides.show_definition !== false,
    ...projectQuantitativeTrackDraft(overrides, projectedDepthColor),
    depth_window_size: options.depthWindow ?? null,
    depth_step_size: options.depthStep ?? null,
    depth_tracks: projectedDepthTracks,
    feature_density_tracks: projectFeatureDensityTracks(options.featureDensityTracks),
    ribbons: ribbonProjection.draft,
    min_bitscore: options.bitscore ?? sparseComparisonDefaults.bitscore,
    evalue: options.evalue === null || options.evalue === undefined
      ? String(sparseComparisonDefaults.evalue)
      : String(options.evalue),
    identity: options.identity ?? sparseComparisonDefaults.identity,
    alignment_length:
      options.alignmentLength ?? sparseComparisonDefaults.alignmentLength,
    scale_stroke_color: overrides.scale_stroke_color ?? null,
    ruler_label_color: overrides.scale_label_color ?? null,
    scale_stroke_width: overrides.scale_stroke_width ?? null,
    scale_font_size: overrides.scale_font_size ?? null,
    ruler_label_font_size: overrides.ruler_label_font_size ?? null,
    scale_interval: overrides.scale_interval ?? null,
    tick_label_font_size: overrides.tick_label_font_size ?? null,
    ...Object.fromEntries(Object.entries(DRAFT_FIELD_OF_FLAT_CONFIG_KEY).map(([key, field]) => [
      field, renderRequest.mode === 'circular' ? (overrides[key] ?? null) : null
    ])),
    pairwise_match_style: overrides.pairwise_match_style || options.pairwiseMatchStyle || 'ribbon',
    circular_track_slots_enabled: renderRequest.mode === 'circular' && Array.isArray(tracks.circularTrackSlots),
    circular_track_slots_schema_version: 4,
    circular_track_slots_axis_index: circularStack.axisIndex,
    circular_track_slots: circularStack.slots,
    linear_track_slots_enabled: renderRequest.mode === 'linear' && Array.isArray(tracks.linearTrackSlots),
    linear_track_slots_schema_version: LINEAR_TRACK_SLOT_SCHEMA_VERSION,
    linear_track_slots_axis_index: renderRequest.mode === 'linear' ? linearStack.axisIndex : null,
    linear_track_slots: linearStack.slots,
    multi_record_positions: canvasRecordPositions(renderRequest.layout?.multiRecordPositions, sourceRecords, {
      records, projectedIndexBySourceIndex: normalizedRecordOrdering.projectedIndexBySourceIndex,
      cardOfRecord: circularCardOfRecord, readings: leafReadings
    })
  };
  // `storedRows` and `cellPlaces` are indexed by the request's record order and the cards by the projected order
  // (records that place themselves by grid row and column are sorted by their cells; OV-3775): each card reads the
  // values of its own record at its source index.
  const presentationOwnsLinearRows = storedRows.fromRecords;
  const linearLayoutRows = storedRows.rows.map((_stored, index) => {
    const sourceIndex = normalizedRecordOrdering.sourceIndexByProjectedIndex[index] ?? index;
    const row = storedRows.rows[sourceIndex];
    // A row the renderer draws out of record order: each whole card's place in it (`linearLayoutCells`); a card drawn
    // in several windows places each window (above).
    const place = cellPlaces?.columns[sourceIndex];
    if (!presentationOwnsLinearRows) {
      return { uid: files.linearSeqs[index]?.uid || '', row, ...(place ? { canonicalRow: row, canonicalColumn: place } : {}) };
    }
    const sourceRecord = sourceRecords[sourceIndex];
    const sourceColumn = sourceRecord?.presentation?.gridColumn;
    return {
      uid: files.linearSeqs[index]?.uid || '', row,
      ...(initializeCliInputs && storedConfig == null && sourceRecord?.cardinality === 'exactly_one'
        ? { canonicalCardinality: 'exactly_one' } : {}),
      // An integer is a number.
      ...(initializeCliInputs && storedConfig == null
        && Number.isInteger(sourceColumn) && /** @type {number} */ (sourceColumn) > 0
        ? { canonicalRow: row, canonicalColumn: sourceColumn }
        : {})
    };
  });
  const linearLayout = renderRequest.mode === 'linear'
    ? {
        enabled: storedRows.rows.length > 0,
        recordGap: renderRequest.layout?.recordGapPx ?? null,
        rows: linearLayoutRows,
        recordTranslations,
        similarityAlignment
      }
    : undefined;
  const projectedBlacklistText = Array.isArray(overrides.label_blacklist)
    ? overrides.label_blacklist.join(', ')
    : String(overrides.label_blacklist || '');
  /** @type {FileImports} */
  const projectedFileImports = {};
  if (fromCardFiles && defaultColorsRef?.resourceId) {
    projectedFileImports.d_color = importedDefaultColors(projectedDefaultColors, () => null);
  }
  // A CLI blacklist file gives every word of the text the request holds.
  const blacklistImport = fromCardFiles && explicitBindings?.blacklist != null
    ? withImportedBlacklistWords('', parseBlacklistWords(projectedBlacklistText).words).imported : null;
  if (blacklistImport) projectedFileImports.blacklist = blacklistImport;
  let inputType = inputTypeOfSourceKind(records[0]?.source?.kind);
  // CLI rendering can normalize GFF records to GenBank resources. Without a
  // saved Web draft, initialize the input selector from the original bindings.
  if (storedConfig == null && explicitBindings) {
    const source = renderRequest.mode === 'circular'
      ? (Array.isArray(files.circularSources) ? files.circularSources[0] : undefined)
      : files.linearSeqs[0];
    // The first input type whose files are all bound (GenBank, then GFF3 + FASTA, then FASTA).
    const boundSlots = source ?? {};
    inputType = /** @type {InputType[]} */ (Object.keys(INPUT_TYPES))
      .find((candidate) => inputSourceFiles(candidate, boundSlots).complete) ?? inputType;
  }
  // Legend and plot-title positions are layout preferences, not form fields:
  // the committed request sets the slot of its own mode and grouping.
  const layoutPreferences = requestLayoutPreferences({ mode: renderRequest.mode, grouping, diagramOptions: options });
  return {
    mode: renderRequest.mode,
    inputType,
    files,
    requestTableFiles,
    layoutPreferences,
    config: {
      form,
      adv,
      ...(cliDraftWithoutComparison ? cliProteinSettings : projectedProteinPipeline?.config || {}),
      ...(cliProteinDraft && projectedProteinPipeline ? { linearComparisonPlan: cliProteinPlan(projectedProteinPipeline, files.linearComparisons) } : {}),
      colors: projectedDefaultColors,
      colorsAreOverrides: true,
      palette: options.colors?.defaultColorsPalette || 'default',
      rules: projectedSpecificRules,
      qualifierPriorityRules: projectedPriorityRules,
      filterMode: projectedWhitelist.length > 0
        ? 'Whitelist'
        : (projectedBlacklistText.trim() ? 'Blacklist' : 'None'),
      whitelist: projectedWhitelist,
      blacklistText: projectedBlacklistText,
      fileImports: projectedFileImports,
      linearRecordLayout: linearLayout,
      annotationSets: draftAnnotationSetsOfRequest(options.annotations?.sets),
      recordDisplayDrafts: projectedRecordDisplayDrafts({
        records, mode: renderRequest.mode, grouping, linearCards: files.linearSeqs, circularCardOfRecord
      }),
      // The records each File card names of its file, which it draws alone (never saved).
      ...namedCardRecordsConfig(circularCardOfRecord, grouping, storedConfig),
      featurePlacementOverrides: featureDraftMap(canonicalFeaturePlacements(
        options.featurePlacements || [], renderRequest.mode
      )),
      circularConservation: renderRequest.mode === 'circular'
        ? projectCircularConservationConfig(options, files, {
            // Read as stored: the projection's own paths type the object; the scheme is any stored leaf.
            scheme: /** @type {Readonly<Record<string, unknown>>} */ (canonicalOverrides)[CONSERVATION_COLOR_SCHEME_PATH],
            slots: Array.isArray(tracks.circularTrackSlots) ? projectedCircularTrackSlots : null
          })
        : undefined
    },
    semanticFeatureState: {
      featureVisibilityManualRules: projectedFeatureVisibilityRules,
      // A request written without the Web draft (CLI, Python) carries its
      // per-feature edits only as these rows.
      featureOverrides: featureDraftMap(
        projectedFeatureOverrides.map((row) => ({ ...row, labelSourceText: null }))
      ),
      labelOverrideRows: projectedLabelOverrideRows
    },
    pipelineState: projectedProteinPipeline
      ? {
          generatedProteinComparison:
            projectedProteinPipeline.generatedProteinComparison
        }
      : null,
    legacyTableRepairs
  };
};
// Output fields that name files, not the figure; a batch request has one output per record.
const PUBLICATION_OUTPUT_ONLY_FIELDS = new Set(['prefix', 'formats', 'overwrite', 'artifactFilename']);
const PUBLICATION_COMPARISON_FILTER_FIELDS = new Set(['evalue', 'bitscore', 'identity', 'alignmentLength']);
// A request key outside this table reads no default: a JSON value is never an inherited member.
/** @type {Readonly<Record<string, JsonValue>>} */
// A diagram option at its default is read from the request contract (`publicationOptionDefault`), not from this table.
const PUBLICATION_OPTION_DEFAULTS = { 'objects.features.arrow_geometry.head_length_ratio': 'auto', 'objects.features.arrow_geometry.shaft_width_ratio': 1, 'objects.scale.show': true, 'objects.definition.circular.show': true };
/**
 * A resource of a request under comparison: the descriptor a Session stores or
 * the writer built (no reader has checked it), or a backing that reads its bytes.
 * @typedef {RawSessionResourceDescriptor & Pick<SessionResourceSource, 'readBytes'>} PublicationResource
 */
/** @typedef {Readonly<Record<string, PublicationResource>> | null | undefined} PublicationResources */
/**
 * What one comparison keeps while it walks a request.
 * @typedef {object} PublicationContext
 * @property {{ path: string, kind: string, decodedPayloadSha256: string }[]} bindings
 * @property {Map<unknown, Promise<string>>} resourceIdentities Digests by a resource's base64 text.
 * @property {boolean} ignoreComparisonFilters
 * @property {StoredRequestPlaces | null} places The places of the request's mode, or null for an unknown mode.
 */
/**
 * @param {PublicationResource | undefined} resource
 * @param {string} id
 * @returns {Promise<Uint8Array>}
 */
const publicationBytes = async (resource, id) => {
  if (!resource || typeof resource !== 'object' || Array.isArray(resource)) throw new Error(`Canonical request resource '${id}' is missing.`);
  if (typeof resource.readBytes === 'function') return resource.readBytes();
  const readFile = fileBackedReaderOf(resource);
  if (readFile) return readFile();
  if (resource.data instanceof Uint8Array) return resource.data;
  if (resource.encoding === 'base64') { const binary = atob(String(resource.data || '')), bytes = new Uint8Array(binary.length); for (let index = 0; index < binary.length; index += 1) bytes[index] = binary.charCodeAt(index); return bytes; }
  if (typeof resource.data === 'string') return textToBytes(resource.data);
  throw new Error(`Canonical request resource '${id}' has no decodable payload.`);
};
// The tables a CLI Session stores with a header; the files the Web writes have
// none (OV-266, OV-367). Each compares by kind and rows
// without the header; default colors compare as a set, the others keep their
// rule order.
/** @type {Readonly<Record<string, readonly [kind: string, header: string]>>} */
const PUBLICATION_TABLES = Object.freeze({
  '$.diagramOptions.colors.defaultColors': ['default-colors', 'feature_type\tcolor'],
  '$.diagramOptions.colors.colorTable': ['color-table', 'feature_type\tqualifier_key\tvalue\tcolor\tcaption'],
  '$.diagramOptions.featureVisibilityTable': ['feature-visibility-table', 'record_id\tfeature_type\tqualifier\tvalue\taction'],
  '$.diagramOptions.labelWhitelistTable': ['label-whitelist-table', 'feature_type\tqualifier\tkeyword'],
  '$.diagramOptions.qualifierPriorityTable': ['qualifier-priority-table', 'feature_type\tpriorities'],
  '$.diagramOptions.labelOverrideTable': ['label-override-table', 'record_id\tfeature_type\tqualifier\tvalue\tlabel_text']
});
/** @param {string} path A path of the request from `$`, so never an inherited member's name. */
const publicationTable = (path) => PUBLICATION_TABLES[path.replace(/\.resourceId$/, '')] || null;
/**
 * @param {PublicationResource | undefined} resource
 * @param {string} id
 * @param {string} path
 */
const normalizedPublicationBytes = async (resource, id, path) => {
  const bytes = await publicationBytes(resource, id);
  const table = publicationTable(path);
  if (table) {
    const [kind, header] = table, sorted = kind === 'default-colors';
    const rows = bytesToText(bytes).split(/\r?\n/).map((row) => (sorted ? row.trim() : row))
      .filter((row) => row.trim() && row !== header);
    return textToBytes(`${(sorted ? rows.sort() : rows).join('\n')}\n`);
  }
  return bytes;
};
/**
 * @param {PublicationResources} resources
 * @param {JsonValue} id
 * @param {string} path
 * @param {PublicationContext['resourceIdentities']} cache
 */
const publicationResourceIdentity = async (resources, id, path, cache) => {
  const resourceId = String(id || '').trim();
  if (!resourceId) throw new Error('Canonical request contains an empty resourceId.');
  const table = publicationTable(path);
  // Own key (OV-614); a resource the table lacks is refused by `publicationBytes` below.
  const resource = ownEntry(resources, resourceId), key = resource?.encoding === 'base64' && !table ? resource.data : null;
  const kind = table ? table[0] : String(resource?.kind || '');
  let digest = key ? cache.get(key) : null;
  if (!digest) { digest = normalizedPublicationBytes(resource, resourceId, path).then((bytes) => sha256Hex(bytes)); if (key) cache.set(key, digest); }
  return { kind, decodedPayloadSha256: await digest };
};
/**
 * A diagram option a request states at its type's default, or at the one value
 * the other diagram type's option allows: the CLI encoder omits it, a Web
 * request states it, and both draw the same (generated request contract).
 * @param {StoredRequestPlaces | null} places
 * @param {string} key
 * @param {JsonValue} value
 */
const publicationOptionDefault = (places, key, value) => {
  const place = `diagramOptions.${key}`;
  return !!places && [places.defaulted, places.otherType].some((table) =>
    table.has(place) && JSON.stringify(table.get(place)) === JSON.stringify(value));
};
/**
 * @param {JsonValue} value
 * @param {PublicationResources} resources
 * @param {PublicationContext} context
 * @param {string} [path]
 * @returns {Promise<JsonValue>}
 */
const canonicalizePublicationValue = async (value, resources, context, path = '$') => {
  if (Array.isArray(value)) return Promise.all(value.map((entry, index) =>
    canonicalizePublicationValue(entry, resources, context, `${path}[${index}]`)));
  if (!value || typeof value !== 'object') return value;
  /** @type {{ [key: string]: JsonValue }} */
  const output = {};
  const resourceReference = Object.hasOwn(value, 'resourceId');
  for (const key of Object.keys(value).sort()) {
    if (value[key] === null || Object.is(value[key], PUBLICATION_OPTION_DEFAULTS[key]) || key === 'plotTitleFontSize'
      || (path === '$.diagramOptions.configOverrides' && key === 'labels.filtering.blacklist_keywords'
        && Array.isArray(value[key]) && value[key].length === 0)
      || (path === '$.diagramOptions.configOverrides' && key === 'canvas.feature_overlap_tolerance_bp' && value[key] === 0)
      // A request may state a default the other writer omits (OV-398): the
      // definition-line weight `normal`, which a Web draft holds as null, and
      // a feature rendering, which a CLI request states only when changed.
      || (path === '$.diagramOptions.configOverrides' && LINEAR_DEFINITION_WEIGHT_PATHS.has(key) && value[key] === 'normal')
      || (path === '$.diagramOptions.featureShapes' && value[key] === defaultFeatureRendering(key))
      || (path === '$.diagramOptions' && key === 'featureShapes' && value[key] && typeof value[key] === 'object'
        && Object.entries(value[key]).every(([type, rendering]) => rendering === defaultFeatureRendering(type)))
      || (path === '$.diagramOptions.config.canvas' && key === 'feature_overlap_tolerance_bp' && value[key] === 0)
      || (path === '$.diagramOptions' && publicationOptionDefault(context.places, key, value[key]))
      || (context.ignoreComparisonFilters && path === '$.diagramOptions' && PUBLICATION_COMPARISON_FILTER_FIELDS.has(key))
      || (/^\$\.output(?:\[\d+\])?$/.test(path) && PUBLICATION_OUTPUT_ONLY_FIELDS.has(key))) continue;
    if (resourceReference && ['encoding', 'representation'].includes(key)) continue;
    const childPath = `${path}.${key}`;
    if (key === 'resourceId') {
      const identity = await publicationResourceIdentity(resources, value[key], childPath, context.resourceIdentities);
      context.bindings.push({ path: childPath, ...identity });
      output[key] = identity;
    } else output[key] = await canonicalizePublicationValue(value[key], resources, context, childPath);
  }
  return output;
};
/**
 * @typedef {{ path: string, expected: JsonValue | undefined, actual: JsonValue | undefined }} PublicationDifference
 */
/** @typedef {{ [key: string]: JsonValue }} JsonEntries An object, or an array read through its own keys. */
/**
 * @param {JsonValue} expected
 * @param {JsonValue} actual
 * @param {string} [path]
 * @returns {PublicationDifference | null}
 */
const firstPublicationDiff = (expected, actual, path = '$') => {
  if (Object.is(expected, actual)) return null;
  if (!expected || !actual || typeof expected !== 'object' || typeof actual !== 'object'
      || Array.isArray(expected) !== Array.isArray(actual)) return { path, expected, actual };
  for (const key of new Set([...Object.keys(expected), ...Object.keys(actual)])) {
    const childPath = Array.isArray(expected) ? `${path}[${key}]` : `${path}.${key}`;
    if (!Object.hasOwn(expected, key) || !Object.hasOwn(actual, key)) return {
      path: childPath, expected: /** @type {JsonEntries} */ (expected)[key], actual: /** @type {JsonEntries} */ (actual)[key] };
    const difference = firstPublicationDiff(
      /** @type {JsonEntries} */ (expected)[key], /** @type {JsonEntries} */ (actual)[key], childPath
    );
    if (difference) return difference;
  }
  return null;
};
/**
 * What a promotion of schemas 5 to 7 reads a legacy similarity alignment with.
 * `unreadAlignment`, when given, receives an alignment that cannot be read,
 * which is then left unset; without it the promotion throws.
 * @typedef {object} RequestPromotion
 * @property {Parameters<typeof materializeLegacySimilarityAlignment>[0]['featureCatalog']} [featureCatalog]
 * @property {Parameters<typeof materializeLegacySimilarityAlignment>[0]['legacyOrthogroupState']} [legacyOrthogroupState]
 * @property {(error: unknown) => void} [unreadAlignment]
 */
/**
 * @param {Record<string, any>} request A canonical request of schema 5 to 9.
 * @param {RequestPromotion} [promotion]
 * @returns {CanonicalRenderRequest}
 */
export const promoteCanonicalRenderRequestToCurrent = (request, promotion = {}) => {
  const promoted = cloneCanonicalJsonValue(request);
  if (promoted.schema === CANONICAL_REQUEST_SCHEMA) return promoted;
  if (![5, 6, 7, 8, 9].includes(promoted.schema)) {
    throw new Error('Only canonical renderRequest schemas 5 to 9 can be promoted to the current schema.');
  }
  // A stored Linear record gap is null (Auto) only from RECORD_GAP_AUTO_SCHEMA on, as Python's decoder reads it
  // (`_stored_record_gap`): no earlier writer stored null, so such a request is a Session-format error, as Python
  // refuses it (OV-3572). Any other value is kept for the repair, which reads it as at the current schema.
  if (promoted.mode === 'linear' && promoted.schema < RECORD_GAP_AUTO_SCHEMA && isPlainObject(promoted.layout)
    && Object.hasOwn(promoted.layout, 'recordGapPx') && promoted.layout.recordGapPx === null) {
    throw diagnosticError('INPUT_INVALID', { field: 'schema', reason: 'SESSION_FORMAT' });
  }
  if (promoted.schema < 8) promoteRenderRequestToSchema8(promoted, promotion);
  // Schema 9 adds per-feature edits by source identity (design Q4).
  if (promoted.schema < 9) promoted.diagramOptions = { ...promoted.diagramOptions, featureOverrides: [] };
  promoteRecordRegionsToWindows(promoted.records);
  promoteRingFilesToLists(promoted.diagramOptions);
  promoted.schema = CANONICAL_REQUEST_SCHEMA;
  return promoted;
};

/** The header of a canonical TSV of the BLAST columns alone, in `COMPARISON_COLUMNS` order. */
const BLAST_TABLE_HEADER = COMPARISON_COLUMNS.join('\t');
/**
 * Whether a resource ID is one a 0.14.x CLI or Python render gave a comparison table it was given
 * (`--comparisons_table`, a `LinearComparison`): the prefix and a number. The Web stored its LOSATP tables under other IDs, and so did
 * the CLI's protein tables, so a Web LOSATP table is never read as a BLAST table by its columns alone.
 * @param {unknown} resourceId
 * @returns {resourceId is string}
 */
const isGivenComparisonResourceId = (resourceId) => typeof resourceId === 'string'
  && resourceId.startsWith(LEGACY_GIVEN_COMPARISON_RESOURCE_PREFIX)
  && /^[1-9]\d*$/.test(resourceId.slice(LEGACY_GIVEN_COMPARISON_RESOURCE_PREFIX.length));

/**
 * A stored table under a given table's ID as Python's decoder reads it (`_stored_protein_matches`) and its encoder
 * writes it again (`comparison_table_text`): null for a protein table (it has the protein column
 * `LEGACY_GIVEN_COMPARISON_PROTEIN_COLUMN`) or a resource an older JSON Session did not store as a canonical TSV.
 * Any other table holds no protein matches: `blastRows` are its rows as a BLAST table, in `COMPARISON_COLUMNS`
 * order, when it has those columns alone in any order (a table without rows may have fewer), or null for a table
 * with other columns (bound to features), which has no BLAST form.
 * @param {unknown} resource A Session resource (unvalidated).
 * @returns {{ blastRows: string | null } | null}
 */
const storedGivenTable = (resource) => {
  const entry = /** @type {UnvalidatedFields<'kind' | 'encoding' | 'data'>} */ (resource);
  if (entry?.kind !== 'canonical-tsv' || entry.encoding !== 'base64' || typeof entry.data !== 'string') return null;
  let text;
  try {
    text = bytesToText(base64ToBytes(entry.data), { fatal: true });
  } catch {
    return null;
  }
  const lineEnd = text.indexOf('\n');
  const header = (lineEnd < 0 ? text : text.slice(0, lineEnd)).replace(/\r$/, '');
  const body = lineEnd < 0 ? '' : text.slice(lineEnd + 1);
  const columns = header.split('\t');
  if (columns.includes(LEGACY_GIVEN_COMPARISON_PROTEIN_COLUMN)) return null;
  if (header === BLAST_TABLE_HEADER) return { blastRows: body };
  const rows = body.split('\n').map((line) => line.replace(/\r$/, '')).filter((line) => line !== '');
  const positions = COMPARISON_COLUMNS.map((column) => columns.indexOf(column));
  const blastForm = new Set(columns).size === columns.length
    && columns.every((column) => /** @type {readonly string[]} */ (COMPARISON_COLUMNS).includes(column))
    && (rows.length === 0 || positions.every((position) => position >= 0));
  if (!blastForm) return { blastRows: null };
  return { blastRows: rows.map((line) => {
    const fields = line.split('\t');
    return `${positions.map((position) => fields[position]).join('\t')}\n`;
  }).join('') };
};

/**
 * The table of a stored comparison that a request of schema 2 or 5 to 9 (`LEGACY_GIVEN_COMPARISON_SCHEMAS`) stored
 * as a `precomputedProteinComparison` under the resource ID a CLI or Python render gave a table it was given
 * (`storedGivenTable`), or null for any other comparison.
 * @param {unknown} item A stored comparison (unvalidated).
 * @param {unknown} schema The request's schema.
 * @param {unknown} resources The Session's resources (unvalidated).
 */
const storedGivenComparisonTable = (item, schema, resources) => {
  const comparison = /** @type {UnvalidatedFields<'kind' | 'encoding' | 'resourceId'>} */ (item);
  if (!LEGACY_GIVEN_COMPARISON_SCHEMAS.includes(/** @type {number} */ (schema)) || !isPlainObject(resources)
    || comparison?.kind !== 'precomputedProteinComparison' || comparison.encoding !== 'canonicalTsv'
    || !isGivenComparisonResourceId(comparison.resourceId)) return null;
  return storedGivenTable(ownEntry(resources, comparison.resourceId));
};

/**
 * OV-3573: a request of schema 2 or 5 to 9 stored a table that a CLI or Python render was given as a
 * `precomputedProteinComparison`, the kind of a protein table, under the resource ID those writers gave such a table
 * (`LEGACY_GIVEN_COMPARISON_RESOURCE_PREFIX` and a number). Such a table without the protein column holds no protein
 * matches, as Python's decoder reads it (`storedGivenTable`). Load reads each such table of the BLAST columns alone
 * (in any order), before any reader sees the file, as Python's encoder writes it again: as the BLAST comparison it
 * is, `nucleotideBlast`, its resource the same rows as a BLAST table (`nucleotide-blast`, without the header line,
 * the columns in `COMPARISON_COLUMNS` order), a form those schemas hold. A table bound to features has no BLAST form:
 * Load's request reader marks it (`withStoredTablesWithoutProteinMatches`). A protein table and a request of any
 * other schema are left as stored; nothing changes when no table is read so.
 * @param {readonly unknown[]} requests The stored requests (unvalidated).
 * @param {unknown} resources The Session's resources (unvalidated).
 * @returns {{ requests: unknown[], resources: unknown }} The same values when nothing changed.
 */
export const readStoredBlastTables = (requests, resources) => {
  /** @type {Map<string, string>} */
  const rowsById = new Map();
  const read = requests.map((request) => {
    const stored = /** @type {UnvalidatedFields<'schema' | 'comparisons'>} */ (request);
    const storedComparisons = stored?.comparisons;
    if (!Array.isArray(storedComparisons)) return request;
    const comparisons = storedComparisons.map((/** @type {unknown} */ item) => {
      const blastRows = storedGivenComparisonTable(item, stored?.schema, resources)?.blastRows ?? null;
      if (blastRows === null) return item;
      const { encoding: _encoding, ...kept } = /** @type {Record<string, unknown>} */ (item);
      rowsById.set(/** @type {string} */ (kept.resourceId), blastRows);
      return { ...kept, kind: 'nucleotideBlast' };
    });
    return comparisons.some((item, index) => item !== storedComparisons[index])
      ? { .../** @type {object} */ (request), comparisons } : request;
  });
  if (rowsById.size === 0 || !isPlainObject(resources)) return { requests: read, resources };
  const rewritten = { ...resources };
  for (const [resourceId, rows] of rowsById) {
    // A stored checksum named the canonical TSV's bytes.
    const { checksum: _checksum, ...entry } = /** @type {Record<string, unknown>} */ (ownEntry(resources, resourceId));
    const bytes = textToBytes(rows);
    rewritten[resourceId] = { ...entry, kind: 'nucleotide-blast', size: bytes.byteLength, data: bytesToBase64(bytes) };
  }
  return { requests: read, resources: rewritten };
};

/**
 * OV-3574: a stored request as Load's request reader reads it (`readResultSetRequest` in services/config.js, which
 * classifies it and promotes it to the current schema): each table under a given table's ID that holds no protein
 * matches and has no BLAST form (bound to features, `storedGivenTable`) with `proteinMatches: false`, as Python's
 * decoder reads it and its encoder writes it again. Request schemas 2 and 5 to 9 have no such field, so the file
 * keeps the requests as stored for every reader that hands it to Python (a Session 27-50's conversion, its saved
 * LOSAT rows).
 * @param {unknown} request The stored request (unvalidated).
 * @param {unknown} resources The Session's resources (unvalidated), after `readStoredBlastTables`.
 * @returns {unknown} The same request when no table is marked.
 */
export const withStoredTablesWithoutProteinMatches = (request, resources) => {
  const stored = /** @type {UnvalidatedFields<'schema' | 'comparisons'>} */ (request);
  const storedComparisons = stored?.comparisons;
  if (!Array.isArray(storedComparisons)) return request;
  const comparisons = storedComparisons.map((/** @type {unknown} */ item) => (
    storedGivenComparisonTable(item, stored?.schema, resources)?.blastRows === null
      ? { .../** @type {object} */ (item), proteinMatches: false } : item));
  return comparisons.some((item, index) => item !== storedComparisons[index])
    ? { .../** @type {object} */ (request), comparisons } : request;
};

/**
 * Schema 10 writes the files of a ring's comparison genome as a list
 * (`conservationFastaFiles[i]`); schemas 9 and older wrote one file reference
 * or null per ring, read as a list of that one file or none, as Python's
 * decoder reads it (`_decode_option_value`), by the Web's one reading of that
 * older ring form (`ringGenomeFileLists`). Edited in place; a value that is no
 * array is left to the repair.
 * @param {unknown} diagramOptions
 */
const promoteRingFilesToLists = (diagramOptions) => {
  if (!isPlainObject(diagramOptions) || !Array.isArray(diagramOptions.conservationFastaFiles)) return;
  diagramOptions.conservationFastaFiles = ringGenomeFileLists(diagramOptions.conservationFastaFiles);
};

/**
 * Schema 10 writes a record's spans as `windows` (D-01): a stored `region` is
 * one window, and the record its selector names is the record's selector, as
 * Python's decoder reads it (`decode_canonical_request`, D-09). Edited in
 * place; a record that is no object is left to the repair. A form no writer stored is refused as a Session-format
 * error, as Python refuses it: a record that names its record on itself and in its region (OV-3000), and a region
 * with a key outside `STORED_REGION_FIELDS` (OV-3057).
 * @param {unknown} records
 */
const promoteRecordRegionsToWindows = (records) => {
  (Array.isArray(records) ? records : []).forEach((value) => {
    if (!isPlainObject(value)) return;
    // An object (checked above): its region is read as an unvalidated value.
    const record = /** @type {{ selector?: unknown, region?: unknown, windows?: unknown }} */ (value);
    const region = record.region;
    delete record.region;
    if (isPlainObject(region) && Object.keys(region).some((key) => !STORED_REGION_FIELDS.includes(key))) {
      throw diagnosticError('INPUT_INVALID', { field: 'schema', reason: 'SESSION_FORMAT' });
    }
    if (isPlainObject(region) && region.selector != null) {
      // One selector names the record; Python's RecordInput refuses a record that has it twice (OV-3000).
      if (record.selector != null) throw diagnosticError('INPUT_INVALID', { field: 'schema', reason: 'SESSION_FORMAT' });
      record.selector = region.selector;
    }
    record.windows = storedRegionWindows(region);
  });
};

/**
 * A stored request of schema 5, 6 or 7 as the promotion reads and edits it (a JSON clone).
 * `readStoredRenderRequest` checked the root only: a plain object with an integer schema,
 * a `records` array, and `comparisons` absent or an array. Nothing below the root is checked;
 * the repair follows the promotion.
 * @typedef {{
 *   schema: number,
 *   mode?: unknown,
 *   records: unknown[],
 *   comparisons?: unknown[],
 *   layout?: unknown,
 *   diagramOptions?: unknown
 * }} StoredRequestBeforeSchema8
 */
/**
 * The gridRow each card of a schema 2 to 5 Linear request takes from its `#<card>@<row>` token, as Python's promotion
 * reads it (`_decode_canonical_request`): the row text after the token's last `@`, the whole token when it holds none
 * (`rpartition`), read by `recordRowNumbers`; null where it names no row. Empty for any other request: from schema 6 on
 * the tokens stay tokens, which the renderer reads.
 * @param {StoredRequestBeforeSchema8} request
 * @returns {(number | null)[]}
 */
const olderLinearCardRows = (request) => {
  const layout = /** @type {UnvalidatedFields<'multiRecordPositions'> | undefined} */ (request.layout);
  const tokens = request.mode === 'linear' && request.schema < 6 && Array.isArray(layout?.multiRecordPositions)
    ? layout.multiRecordPositions : [];
  return recordRowNumbers(tokens.map((/** @type {unknown} */ token) => String(token).slice(String(token).lastIndexOf('@') + 1)));
};
/**
 * @param {StoredRequestBeforeSchema8} promoted Edited in place.
 * @param {RequestPromotion} promotion
 */
const promoteRenderRequestToSchema8 = (promoted, promotion) => {
  const { featureCatalog = null, legacyOrthogroupState = null, unreadAlignment } = promotion;
  const sourceSchema = promoted.schema;
  const storedLayout = /** @type {UnvalidatedFields<'multiRecordPositions' | 'recordGapPx'>} */ (promoted.layout);
  const linearRows = olderLinearCardRows(promoted);
  promoted.schema = 8;
  // A malformed record is left to the repair that follows the promotion.
  (promoted.records || []).forEach((value, index) => {
    if (!value || typeof value !== 'object') return;
    // An object (checked above): its properties are read as unvalidated values and written.
    const record = /** @type {{ display?: unknown, cardinality?: unknown, selector?: unknown, region?: unknown,
      presentation?: unknown }} */ (value);
    if (sourceSchema < 7) record.display = { isCircular: null, startCoordinate: null };
    if (sourceSchema === 5) record.cardinality = promoted.mode === 'linear' &&
      !record.selector && !record.region
      ? 'all'
      : 'exactly_one';
    if (linearRows[index] && record.presentation && typeof record.presentation === 'object') {
      // An object (checked above).
      /** @type {{ gridRow?: unknown }} */ (record.presentation).gridRow = linearRows[index];
    }
  });
  if (sourceSchema < 7) {
    promoted.diagramOptions = {
      .../** @type {UnvalidatedFields<string>} */ (promoted.diagramOptions), featurePlacements: []
    };
  }
  if (promoted.mode === 'linear') {
    // A record that is not an object is the repair's, as above.
    const records = (promoted.records || []).filter((/** @type {unknown} */ record) => isPlainObject(record));
    // A view, and the settings are edited below; a value that is no object has no own `alignOrthogroupFeature`.
    const generated = /** @type {{ settings?: { alignOrthogroupFeature?: unknown } | null } | null | undefined} */ (
      (promoted.comparisons || []).find(
        (comparison) => /** @type {UnvalidatedFields<'kind'>} */ (comparison)?.kind === 'generatedProteinComparison'
      )
    );
    const rawLegacy = generated?.settings?.alignOrthogroupFeature;
    const readAlignment = () => canonicalSimilarityAlignment(materializeLegacySimilarityAlignment({
      target: rawLegacy,
      records,
      featureCatalog,
      legacyOrthogroupState
    }), records.map((record) => record.recordKey),
    'renderRequest.layout.similarityAlignment');
    /** @type {ReturnType<typeof canonicalSimilarityAlignment> | null} */
    let similarityAlignment = null;
    if (rawLegacy !== null && rawLegacy !== undefined) {
      try {
        similarityAlignment = readAlignment();
      } catch (error) {
        if (!unreadAlignment) throw error;
        unreadAlignment(error);
      }
    }
    if (generated?.settings) delete generated.settings.alignOrthogroupFeature;
    const hadLayout = Object.keys(promoted.layout || {}).length > 0;
    if (hadLayout || similarityAlignment !== null) {
      // The stored gap as stored, for the repair to read as at the current schema (a wrong one with a row); a
      // request without a layout drew none of its own: Auto.
      const storedGap = !hadLayout ? { recordGapPx: null }
        : storedLayout && Object.hasOwn(storedLayout, 'recordGapPx') ? { recordGapPx: storedLayout.recordGapPx } : {};
      promoted.layout = {
        ...storedGap,
        // Schemas 6 and 7 keep their tokens, which the renderer reads (`_decode_canonical_request`).
        multiRecordPositions: sourceSchema < 6 ? null : (storedLayout?.multiRecordPositions ?? null),
        recordTranslations: records.map((record) => ({
          recordKey: String(record.recordKey || ''),
          x: 0,
          y: 0
        })),
        similarityAlignment
      };
    } else {
      promoted.layout = {};
    }
  }
  return promoted;
};

/**
 * What a stored request is read with: the catalog and orthogroup state of its
 * Result set (a legacy alignment of schemas 5 to 7 names their features), the
 * resource ids of the Session, and where the request is in the file.
 * @typedef {object} StoredRequestContext
 * @property {unknown} featureCatalog
 * @property {unknown} legacyOrthogroupState
 * @property {ReadonlySet<string>} resourceIds
 * @property {string} path
 * @property {boolean} [holdComparisons] Load holds the request's comparisons
 *   (a saved comparison kept read-only, or one that needs a decision): their
 *   unresolved record references are what the Comparisons notice after Load
 *   shows (receipt 〔今までの知らせ〕), so they are not dropped. A reference to a
 *   resource the Session lacks is dropped as any other is: no Save can write
 *   it (OV-899).
 * @property {StoredLeafReadings} [readings] The record IDs Load read from the files of records a Record Order token
 *   names by ID (`readStoredTokenRecordIds`): the refusal of a placement Python refuses reads them
 *   (`refusedRecordPlacement`, OV-3313 review 2 M1).
 */
/**
 * The committed Session: the request that drew the shown Result, with its
 * resources and Web file bindings. Generate and the automatic rerender commit
 * the schema 9 request they built; Load commits the request the Session
 * stored, read to schema 9 (`readStoredRenderRequest`); History and the Load
 * rollback put a captured one back.
 * @typedef {object} CommittedCanonicalSession
 * @property {CanonicalRenderRequest} renderRequest
 * @property {Readonly<Record<string, unknown>>} resources
 * @property {Readonly<Record<string, unknown>>} webFiles
 */
/**
 * A stored request that cannot be read at all (K22): its Session loads as
 * settings only, or its Result set is left out.
 * @typedef {{ kind: 'request-dropped', path: string, reason: string }} StoredRequestDropped
 */
/** @typedef {'unknown-resource' | 'unknown-record' | 'unknown-slot'} StoredReferenceReason */

const STORED_REQUEST_ROOTS = /** @type {const} */ ({ circular: 'CanonicalCircularRenderRequest', linear: 'CanonicalLinearRenderRequest' });

/**
 * Per mode, from the description: the places a value of the other diagram
 * type is read as this one's (a placeholder that holds only null or no item,
 * and an option of the other type that this one holds at its default), the
 * unions picked by their `kind`, and the places that have a default, with it (a
 * repair puts it there in place of a value it cannot read, so each is a part;
 * Gallery publication reads a stated default as an omitted one).
 * @param {string} rootType
 * @param {string} otherOptionsType
 */
const storedRequestPlaces = (rootType, otherOptionsType) => {
  const { types } = CANONICAL_REQUEST_DESCRIPTION;
  /** @type {Map<string, unknown>} */
  const otherType = new Map();
  /** @type {Set<string>} */
  const tagged = new Set();
  /** @type {Map<string, unknown>} */
  const defaulted = new Map();
  const otherOptions = /** @type {import('../utils/contract-shape.js').ObjectShape} */ (types[otherOptionsType]);
  /** @param {ContractShape} shape @returns {ContractShape} */
  const resolve = (shape) => (shape.kind === 'ref' ? resolve(types[shape.name]) : shape);
  /**
   * @param {ContractShape} shape @param {string} pattern @param {number} depth
   * @param {boolean} [option] the shape is one option of the place's union
   */
  const walk = (shape, pattern, depth, option = false) => {
    const resolved = resolve(shape);
    if (depth > 40) return;
    if (resolved.kind === 'null' && pattern && !option) otherType.set(pattern, null);
    // A list only the other type fills (a Circular request's `comparisons`).
    if (resolved.kind === 'tuple' && resolved.items.length === 0 && pattern && !option) otherType.set(pattern, []);
    if (resolved.kind === 'literal' && resolved.values.length === 1 && /^diagramOptions\.[^.]+$/.test(pattern)) {
      const other = otherOptions.fields[pattern.slice('diagramOptions.'.length)];
      if (other && JSON.stringify(resolve(other)) !== JSON.stringify(resolved)) otherType.set(pattern, resolved.values[0]);
    }
    if (resolved.kind === 'union') {
      const options = resolved.options.map(resolve);
      if (options.every((option) => option.kind === 'object' && Object.hasOwn(option.fields, 'kind'))) tagged.add(pattern);
      options.forEach((item) => walk(item, pattern, depth + 1, true));
    } else if (resolved.kind === 'array') walk(resolved.items, `${pattern}[*]`, depth + 1);
    else if (resolved.kind === 'tuple') resolved.items.forEach((item) => walk(item, `${pattern}[*]`, depth + 1));
    else if (resolved.kind === 'record') walk(resolved.values, `${pattern}.*`, depth + 1);
    else if (resolved.kind === 'object') {
      Object.entries(resolved.fields).forEach(([key, field]) => {
        const place = pattern ? `${pattern}.${key}` : key;
        if (resolved.defaults && Object.hasOwn(resolved.defaults, key)) defaulted.set(place, resolved.defaults[key]);
        walk(field, place, depth + 1);
      });
    }
  };
  walk(types[rootType], '', 0);
  return { otherType, tagged, defaulted, otherOptionKeys: new Set(Object.keys(otherOptions.fields)) };
};
/** @typedef {ReturnType<typeof storedRequestPlaces>} StoredRequestPlaces */
const STORED_REQUEST_PLACES = {
  circular: storedRequestPlaces(STORED_REQUEST_ROOTS.circular, 'CanonicalLinearDiagramOptions'),
  linear: storedRequestPlaces(STORED_REQUEST_ROOTS.linear, 'CanonicalCircularDiagramOptions')
};
/**
 * The optional places without a default that a repair drops as one part
 * (rule 6); a place with a default is a part too. Each can go alone.
 */
const STORED_REQUEST_PARTS = new Set(['diagramOptions.tracks', 'diagramOptions.annotations']);
/** The conservation ring columns, read by index together (B16). */
const CONSERVATION_RING_COLUMNS = ['conservationBlastFiles', 'conservationLabels', 'conservationColors', 'conservationFastaFiles']
  .map((key) => `diagramOptions.${key}`);
/** The comparisons Load can hold: Linear comparisons and the conservation rings. */
const HELD_COMPARISON_PLACE = /^(comparisons\[\*\]|diagramOptions\.conservation[A-Za-z]+\[\*\])/;
const RECORD_INDEX_PLACE = /^comparisons\[\*\](\.pairs\[\*\])?\.(query|subject)RecordIndex$/;
const RECORD_KEY_PLACE = /^layout\.(recordTranslations\[\*\]|similarityAlignment\.(reference|records\[\*\](\.anchor)?))\.recordKey$/;

/**
 * The request policy of the repair leaf: what the description cannot say
 * about a stored request of `mode`.
 * @param {Readonly<Record<string, unknown>>} request The promoted request (schema 9 shape, unchecked).
 * @param {'circular' | 'linear'} mode
 * @param {ReadonlySet<string>} resourceIds
 * @param {boolean} holdComparisons The record references of the comparisons are kept.
 * @returns {RepairPolicy<StoredReferenceReason>}
 */
const storedRequestPolicy = (request, mode, resourceIds, holdComparisons) => {
  const places = STORED_REQUEST_PLACES[mode];
  const records = Array.isArray(request.records) ? request.records : [];
  const recordKeys = new Set(records.map((/** @type {unknown} */ record) => (isPlainObject(record) ? record.recordKey : undefined)));
  const options = isPlainObject(request.diagramOptions) ? request.diagramOptions : {};
  const tracks = isPlainObject(options.tracks) ? options.tracks : {};
  const slotKey = mode === 'linear' ? 'linearTrackSlots' : 'circularTrackSlots';
  const slots = Array.isArray(tracks[slotKey]) ? tracks[slotKey] : null;
  // An axis index names a slot by position, so no slot is dropped alone then.
  const axisIndex = tracks[mode === 'linear' ? 'linearTrackAxisIndex' : 'circularTrackAxisIndex'];
  return {
    positionalArrays: [
      // An alignment plan decides every record: one decision lost loses the plan.
      'records', 'layout.multiRecordPositions', 'diagramOptions.depthTracks[*].source', 'layout.similarityAlignment.records',
      ...(axisIndex === null || axisIndex === undefined ? [] : [`diagramOptions.tracks.${slotKey}`])
    ],
    partBoundary: (pattern) => STORED_REQUEST_PARTS.has(pattern) || places.defaulted.has(pattern),
    parallelArrays: mode === 'circular' ? [CONSERVATION_RING_COLUMNS] : [],
    lossless: (pattern) => (places.otherType.has(pattern) ? { value: places.otherType.get(pattern) } : null),
    discriminator: (pattern) => (pattern === '' ? 'mode' : places.tagged.has(pattern) ? 'kind' : null),
    reference: (pattern, value) => {
      if (/(^|\.)(resourceId|gffResourceId|fastaResourceId)$/.test(pattern)) {
        return typeof value === 'string' && !resourceIds.has(value) ? 'unknown-resource' : null;
      }
      if (holdComparisons && HELD_COMPARISON_PLACE.test(pattern)) return null;
      if (RECORD_INDEX_PLACE.test(pattern)) {
        return Number.isInteger(value) && Number(value) >= 0 && Number(value) < records.length ? null : 'unknown-record';
      }
      if (RECORD_KEY_PLACE.test(pattern)) return recordKeys.has(value) ? null : 'unknown-record';
      if (pattern === 'diagramOptions.tracks.linearTrackAxisIndex' && value !== null) {
        return slots && Number.isInteger(value) && Number(value) >= 0 && Number(value) < slots.length ? null : 'unknown-slot';
      }
      return null;
    }
  };
};

/**
 * The Load rows of the leaf's rows. A setting of the other diagram type had
 * no effect on the figure and gets none (〔出さないもの〕).
 * @param {readonly ContractRepair<StoredReferenceReason>[]} rows
 * @param {ReadonlySet<string>} otherOptionKeys
 * @param {readonly string[]} droppedSlots The slots of dropped rings (B16), by their stored place.
 * @returns {LoadRepair[]}
 */
const storedRequestRepairs = (rows, otherOptionKeys, droppedSlots) => {
  /** @type {Map<string, number>} */
  const droppedEntries = new Map();
  /** @type {LoadRepair[]} */
  const repairs = [];
  rows.forEach((row) => {
    const reference = row.reason === 'unknown-resource' || row.reason === 'unknown-record' || row.reason === 'unknown-slot';
    if (row.rule === 2 && /^diagramOptions\.[^.]+$/.test(row.pattern)
      && otherOptionKeys.has(row.pattern.slice('diagramOptions.'.length))) return;
    if (reference) {
      repairs.push(loadRepair({ code: 'request-reference-dropped', path: row.path, effect: row.effect }));
    } else if (row.rule === 6) {
      repairs.push(loadRepair({ code: 'request-part-dropped', path: row.path, effect: row.effect }));
    } else if (row.rule === 2 || row.rule === 5) {
      // One row per list or object: an element's path without its index, an
      // unknown key's path without the key.
      const list = row.path.replace(row.rule === 5 ? /\[\d+\]$/ : /\.[^.[\]]+$/, '');
      droppedEntries.set(list, (droppedEntries.get(list) ?? 0) + 1);
    } else {
      const used = row.used;
      repairs.push(loadRepair({
        code: 'setting-replaced', path: row.path, effect: row.effect,
        ...(typeof used === 'string' || typeof used === 'number' || typeof used === 'boolean' ? { used: String(used) } : {})
      }));
    }
  });
  droppedSlots.forEach((slot) => {
    const list = slot.replace(/\[\d+\]$/, '');
    droppedEntries.set(list, (droppedEntries.get(list) ?? 0) + 1);
  });
  droppedEntries.forEach((count, path) => {
    repairs.push(loadRepair({ code: 'setting-entries-dropped', path, effect: 'dropped', count }));
  });
  return repairs;
};

/** The element places of the ring columns: a rule-5 row there drops a column. */
const RING_COLUMN_ELEMENTS = new Set(CONSERVATION_RING_COLUMNS.map((pattern) => `${pattern}[*]`));
/**
 * The places of the rings the repair dropped (B16): a ring is one column of every ring list, so a row that drops an
 * element of one drops the ring. In stored order, each once.
 * @param {readonly ContractRepair<StoredReferenceReason>[]} rows
 * @returns {number[]}
 */
const droppedRingPlaces = (rows) => [...new Set(rows.filter((row) => row.rule === 5 && RING_COLUMN_ELEMENTS.has(row.pattern))
  .map((row) => Number(/\[(\d+)\]$/.exec(row.path)?.[1])))].sort((left, right) => left - right);
/** The bindings' lists that hold one entry per ring, at the ring's place (`withoutDroppedRingPlaces`). */
const RING_BINDING_LISTS = /** @type {const} */ (['c_conservation_blasts', 'c_conservation_fastas', 'c_conservation_sequence_sources']);
/**
 * A drawing's file bindings with the places of the rings the request's reader dropped left out of each ring list
 * (OV-4610). Writers pair a ring's table binding with the request's ring by position, not by resource (the CLI gives
 * each ring its own resource and dedupes the bindings by content); the reader closes up the request's ring lists, so
 * the bindings close up at the same places and place i stays ring i. Copies what it changes.
 * @template {Readonly<Record<string, unknown>>} T
 * @param {T} bindings The bindings as read.
 * @param {readonly number[]} droppedRings The places of the rings the request's reader dropped
 *   (`readStoredRenderRequest`).
 * @returns {T}
 */
export const withoutDroppedRingPlaces = (bindings, droppedRings) => {
  if (droppedRings.length === 0) return bindings;
  const dropped = new Set(droppedRings);
  return {
    ...bindings,
    ...Object.fromEntries(RING_BINDING_LISTS.flatMap((field) => {
      const list = bindings[field];
      return Array.isArray(list) ? [[field, list.filter((_, place) => !dropped.has(place))]] : [];
    }))
  };
};
/**
 * A slot parameter as Python's `int()` reads it, or null.
 * @param {unknown} value
 */
const slotIndexParam = (value) => (
  typeof value === 'number' && Number.isFinite(value) ? Math.trunc(value)
    : typeof value === 'string' && /^\s*[+-]?\d+\s*$/.test(value) ? Number(value) : null);

/**
 * Keeps each managed conservation slot on its ring when the repair dropped
 * ring columns (B16). Python binds a `sequence_conservation` slot to the ring
 * whose index is its `source_index` (`gbdraw/api/diagram.py`), so the slot of
 * a dropped ring is left out and a later slot's `source_index` and
 * `track_index` go down by the rings dropped before it, in their stored type;
 * the axis boundary goes down by the slots left out before it. Copies what it
 * changes: the repaired request may share the stored objects.
 * @param {Record<string, unknown>} request The repaired Circular request.
 * @param {readonly number[]} droppedRings `droppedRingPlaces`.
 * @param {string} path
 * @returns {{ request: Record<string, unknown>, droppedSlots: string[] }}
 */
const keepConservationSlotsOnTheirRings = (request, droppedRings, path) => {
  const options = request.diagramOptions;
  const tracks = isPlainObject(options) ? options.tracks : null;
  const slots = isPlainObject(tracks) ? tracks.circularTrackSlots : null;
  if (!droppedRings.length || !isPlainObject(options) || !isPlainObject(tracks) || !Array.isArray(slots)) {
    return { request, droppedSlots: [] };
  }
  /** @param {number} index */
  const droppedBefore = (index) => droppedRings.filter((ring) => ring < index).length;
  /** @param {unknown} stored @param {number} lower */
  const lowered = (stored, lower) => {
    const index = slotIndexParam(stored);
    return index === null ? stored : typeof stored === 'number' ? index - lower : String(index - lower);
  };
  /** @type {string[]} */
  const droppedSlots = [];
  /** @type {unknown[]} */
  const kept = [];
  let axis = tracks.circularTrackAxisIndex;
  slots.forEach((/** @type {unknown} */ slot, index) => {
    const ringSlot = isPlainObject(slot) && slot.renderer === 'sequence_conservation' ? slot : null;
    const params = ringSlot && isPlainObject(ringSlot.params) ? ringSlot.params : null;
    const ring = params ? slotIndexParam(params.source_index) : null;
    if (!ringSlot || !params || ring === null || !droppedBefore(ring + 1)) {
      kept.push(slot);
    } else if (droppedRings.includes(ring)) {
      droppedSlots.push(`${path}.diagramOptions.tracks.circularTrackSlots[${index}]`);
      if (typeof axis === 'number' && index < axis) axis -= 1;
    } else {
      const lower = droppedBefore(ring);
      kept.push({
        ...ringSlot,
        params: {
          ...params,
          source_index: lowered(params.source_index, lower),
          ...(Object.hasOwn(params, 'track_index') ? { track_index: lowered(params.track_index, lower) } : {})
        }
      });
    }
  });
  if (kept.length === slots.length && kept.every((slot, index) => slot === slots[index])) return { request, droppedSlots };
  return {
    request: {
      ...request,
      diagramOptions: {
        ...options,
        tracks: { ...tracks, circularTrackSlots: kept, ...(Object.hasOwn(tracks, 'circularTrackAxisIndex') ? { circularTrackAxisIndex: axis } : {}) }
      }
    },
    droppedSlots
  };
};

/**
 * The one reader of a stored render request: the only place in `js/` where an
 * unchecked value becomes a `CanonicalRenderRequest`. (1) An integer schema
 * outside the supported set is refused as a Session-format error; (2) schemas
 * 1 and 2 are lifted to schema 5 (`liftLegacyRenderRequest`, PR-D), with a row
 * for what schema 5 cannot carry; (3) schemas 5 to 8 are promoted once, with
 * the Load context; (4) the request is repaired against its description. What
 * cannot be read at its root, a schema that is no integer included, is a
 * dropped request (K22). It throws `INPUT_INVALID` with reason
 * `SESSION_FORMAT` for a schema outside the supported set, for a schema 1 or 2
 * form no writer stored (`liftLegacyRenderRequest`), and for a schema 5 to 9
 * record that names its record on itself and in its `region`, or whose `region`
 * has a key outside `STORED_REGION_FIELDS` (`promoteRecordRegionsToWindows`).
 * @param {unknown} value
 * @param {StoredRequestContext} context
 * @returns {(Repaired<CanonicalRenderRequest> & { droppedRings: readonly number[] }) | StoredRequestDropped} With the
 *   places of the conservation rings it dropped (`droppedRingPlaces`), which the bindings drop too
 *   (`withoutDroppedRingPlaces`).
 */
export const readStoredRenderRequest = (value, context) => {
  const { path } = context;
  if (!isPlainObject(value)) return { kind: 'request-dropped', path, reason: 'wrong-kind' };
  // No writer wrote a schema that is no integer: the request is unreadable
  // (K22, OV-863), not another format.
  if (!Number.isInteger(value.schema)) return { kind: 'request-dropped', path: `${path}.schema`, reason: 'wrong-kind' };
  if (!SUPPORTED_CANONICAL_REQUEST_SCHEMA_SET.has(/** @type {number} */ (value.schema))) {
    throw diagnosticError('INPUT_INVALID', { field: 'schema', reason: 'SESSION_FORMAT' });
  }
  const lifted = liftLegacyRenderRequest(value, path);
  /** @type {LoadRepair[]} */
  const repairs = [...lifted.repairs];
  const stored = lifted.value;
  // The promotion walks the records and comparisons; lists of another kind
  // leave nothing to read, as the repair would find at the root; nor does a
  // schema 1 or 2 request the lift cannot read (no options object or mode).
  if (stored.schema === 1 || stored.schema === 2
    || !Array.isArray(stored.records) || (Object.hasOwn(stored, 'comparisons') && !Array.isArray(stored.comparisons))) {
    return { kind: 'request-dropped', path, reason: 'wrong-kind' };
  }
  const promoted = stored.schema === CANONICAL_REQUEST_SCHEMA ? stored : promoteCanonicalRenderRequestToCurrent(stored, {
    // The casts: the legacy alignment reader checks the catalog and the
    // orthogroup state where it reads them (materializeLegacySimilarityAlignment).
    featureCatalog: /** @type {RequestPromotion['featureCatalog']} */ (context.featureCatalog),
    legacyOrthogroupState: /** @type {RequestPromotion['legacyOrthogroupState']} */ (context.legacyOrthogroupState),
    unreadAlignment: () => repairs.push(loadRepair({
      code: 'request-part-dropped', path: `${path}.layout.similarityAlignment`, effect: 'dropped'
    }))
  });
  const mode = promoted.mode === 'linear' ? 'linear' : promoted.mode === 'circular' ? 'circular' : null;
  if (mode === null) return { kind: 'request-dropped', path: `${path}.mode`, reason: 'not-in-set' };
  const repaired = repairByDescription(
    promoted, { type: STORED_REQUEST_ROOTS[mode], path }, CANONICAL_REQUEST_DESCRIPTION,
    storedRequestPolicy(promoted, mode, context.resourceIds, context.holdComparisons === true)
  );
  const root = repaired.rows.find((row) => row.pattern === '');
  if (repaired.value === undefined || root) return { kind: 'request-dropped', path, reason: String(root?.reason ?? 'wrong-kind') };
  // The Linear layout's cross-record rules (translations cover the drawn
  // records, the alignment plan names them) are its owner's, which Load and
  // Generate run; a layout it refuses leaves no request to draw (C-OD20).
  try {
    canonicalLinearRecordLayout(/** @type {Record<string, unknown>} */ (repaired.value));
  } catch (error) {
    // The owner refuses a layout with a plain `Error` and no code; anything
    // else (a TypeError, a typed error) is a defect and is not read as a refusal.
    if (!(error instanceof Error) || Object.getPrototypeOf(error) !== Error.prototype || Object.hasOwn(error, 'code')) throw error;
    return { kind: 'request-dropped', path: `${path}.layout`, reason: 'unknown-record' };
  }
  // The cast: the root was checked above (an integer schema, a `records` array).
  const refusedPlacement = refusedRecordPlacement(
    /** @type {StoredRequestBeforeSchema8} */ (stored), /** @type {Record<string, unknown>} */ (repaired.value), path,
    context.readings ?? NO_STORED_READINGS
  );
  if (refusedPlacement !== null) return { kind: 'request-dropped', ...refusedPlacement };
  const droppedRings = droppedRingPlaces(repaired.rows);
  const rebound = keepConservationSlotsOnTheirRings(
    /** @type {Record<string, unknown>} */ (repaired.value), droppedRings, path
  );
  // The leaf returns the stored object itself when nothing changed (RK-3).
  // The cast: repairByDescription checked it against the request description.
  return {
    value: /** @type {CanonicalRenderRequest} */ (/** @type {unknown} */ (rebound.request)),
    repairs: [
      ...repairs,
      ...storedRequestRepairs(repaired.rows, STORED_REQUEST_PLACES[mode].otherOptionKeys, rebound.droppedSlots)
    ],
    droppedRings
  };
};

/**
 * Where the CLI refuses a request because of where it places its records, and why: the first token whose row the
 * renderer refuses (`recordOrderRows`; "multi_record_position entry '#1@1.0' must use a positive integer row."; reason
 * `pattern`); then a Linear request's placement (`refusedLinearPlacement`), or the tokens of a Circular canvas or of
 * One circle, which draws its records in the order they give (`_assemble_one_circle`), when each of its records draws
 * one record (`recordOrderPlaces` in Circular mode, as `_circular_drawn_order` resolves them: a record named twice, a
 * `#N` past the records, an ID no record has, a record left out; OV-3313 review 2 M2). A record of a file drawn whole, or drawn in several windows, draws records only Python counts: its tokens are
 * not read here. Null where the CLI draws it. Such a request leaves nothing to draw, as a layout its owner refuses
 * does (C-OD20; OV-3313).
 * @param {StoredRequestBeforeSchema8} stored The request as stored.
 * @param {Record<string, unknown>} read The request as read.
 * @param {string} path The request's place.
 * @param {StoredLeafReadings} readings Load's readings of the record IDs tokens name (`tokenRecordIds`).
 * @returns {{ path: string, reason: string } | null}
 */
const refusedRecordPlacement = (stored, read, path, readings) => {
  const at = `${path}.layout.multiRecordPositions`;
  const layout = isPlainObject(read.layout) ? read.layout : {};
  const tokens = Array.isArray(layout.multiRecordPositions) ? layout.multiRecordPositions : [];
  const index = recordOrderRows(tokens).indexOf(null);
  if (index >= 0) return { path: `${at}[${index}]`, reason: 'pattern' };
  const records = Array.isArray(read.records) ? read.records : [];
  if (read.mode === 'linear') return refusedLinearPlacement(stored, records, tokens, path, readings);
  const fields = /** @type {UnvalidatedFields<'cardinality' | 'windows'>[]} */ (records);
  const counted = read.grouping === 'grid' && tokens.length > 0 && fields.every((record) => (
    record?.cardinality === 'exactly_one' && !(Array.isArray(record.windows) && record.windows.length > 1)));
  const placement = counted ? recordOrderPlaces(tokens, tokenRecordIds(records, readings), 'circular') : null;
  return placement?.kind === 'refused'
    ? { path: placement.at === null ? at : `${at}[${placement.at}]`, reason: 'unknown-record' } : null;
};

/**
 * Where Python refuses a Linear request's record placement (`_validate_linear_placements`,
 * `resolve_record_row_positions`): gridRows on some records only ("If one Linear record has grid_row, every record must
 * have it."; in a schema 2 to 5 request, whose tokens the promotion turned into card rows beside a card's own
 * (`olderLinearCardRows`), at the token of the first card without one, reason `pattern`); gridRows beside tokens
 * ("Specify Linear placement in RecordPresentation or layout, not both."); a token list the renderer refuses
 * (`recordOrderPlaces`: another length, a record named twice, a `#N` past the records, an ID no record has, by its
 * selector or by the ID Load read from its file, `readings`). Load also refuses what the Web's draft cannot hold:
 * tokens on a record of a file drawn whole (one row per card; the renderer places each of its records). A card drawn
 * in several windows takes its token's place with its windows (`storedLinearCellPlaces`, OV-3313 review 2 H1).
 * @param {StoredRequestBeforeSchema8} stored
 * @param {readonly unknown[]} records The read request's records.
 * @param {readonly unknown[]} tokens The read request's tokens.
 * @param {string} path
 * @param {StoredLeafReadings} readings
 * @returns {{ path: string, reason: string } | null}
 */
const refusedLinearPlacement = (stored, records, tokens, path, readings) => {
  const at = `${path}.layout.multiRecordPositions`;
  const gridRows = records.map((record) => (
    /** @type {UnvalidatedFields<'presentation', UnvalidatedFields<'gridRow'>>} */ (record)?.presentation?.gridRow ?? null));
  const unplaced = gridRows.indexOf(null);
  if (unplaced >= 0 && gridRows.some((row) => row !== null)) {
    if (stored.schema >= 6) return { path: `${path}.records[${unplaced}].presentation.gridRow`, reason: 'combination' };
    return { path: unplaced < olderLinearCardRows(stored).length ? `${at}[${unplaced}]` : at, reason: 'pattern' };
  }
  if (tokens.length === 0) return null;
  if (unplaced < 0) return { path: at, reason: 'combination' };
  const fields = /** @type {UnvalidatedFields<'cardinality'>[]} */ (records);
  if (fields.some((record) => record?.cardinality === 'all')) return { path: at, reason: 'combination' };
  const placement = recordOrderPlaces(tokens, tokenRecordIds(records, readings));
  return placement.kind === 'refused'
    ? { path: placement.at === null ? at : `${at}[${placement.at}]`, reason: 'unknown-record' } : null;
};

/**
 * A stored request as Gallery publication reads it: through the one reader,
 * refusing any repair (a published Session is written by the current writer,
 * so a row is a defect of its source) and any request the reader drops.
 * Returns a copy the caller may change.
 * @param {unknown} request
 * @param {Omit<StoredRequestContext, 'path' | 'holdComparisons'>} context
 * @returns {CanonicalRenderRequest}
 */
export const readPublishedRenderRequest = (request, context) => {
  const read = readStoredRenderRequest(request, { ...context, path: 'renderRequest' });
  if ('kind' in read || read.repairs.length > 0) {
    throw diagnosticError('INPUT_INVALID', { field: 'schema', reason: 'FIELDS' });
  }
  return /** @type {CanonicalRenderRequest} */ (cloneCanonicalJsonValue(read.value));
};

/**
 * @param {unknown} left
 * @param {unknown} right
 */
const sameCanonicalValue = (left, right) => (
  JSON.stringify(left) === JSON.stringify(right)
);

/** @param {unknown} selector */
const materializedRecordSelector = (selector) => {
  const match = String(selector || '').match(/^#([1-9]\d*)$/);
  if (!match) {
    throw new Error('Target record materialization requires an exact record selector.');
  }
  return { kind: 'recordIndex', index: Number(match[1]) - 1 };
};

/**
 * A member of a record collection that a feature rotation targets: the
 * committed row of one source record (`targetForFeature`, record display),
 * which `materializeCanonicalRecordCollection` checks.
 * @typedef {object} RecordTransformTargetMember
 * @property {unknown} [canonicalRecordKey]
 * @property {unknown} [recordKey]
 * @property {unknown} [selector]
 * @property {unknown} [recordLength]
 * @property {unknown} [committedDisplay]
 * @property {unknown} [committedReverseComplement]
 */
/**
 * The record a feature rotation targets, as the record display's
 * `targetForFeature` port gives it. Its fields are unchecked:
 * `validateRecordTransformTarget` checks them against the committed request.
 * @typedef {object} RecordTransformTarget
 * @property {unknown} [scope]
 * @property {unknown} [recordKey]
 * @property {unknown} [canonicalRecordKey]
 * @property {unknown} [source]
 * @property {unknown} [effectiveCircular]
 * @property {unknown} [cropped]
 * @property {unknown} [recordLength]
 * @property {readonly (RecordTransformTargetMember | null | undefined)[]} [members]
 */
/**
 * The transform a feature rotation resolved, before it is checked.
 * @typedef {{ recordLength: unknown, startCoordinate: number | null, reverseComplement: boolean | null }} RecordTransformInput
 */
/**
 * @param {RecordTransformTarget} target
 * @param {RecordTransformInput} transform
 * @param {unknown} mode The mode of the committed request, compared as it is.
 */
const validateRecordTransformTarget = (target, transform, mode) => {
  if (!target || target.scope !== mode || typeof target.recordKey !== 'string'
    || !target.recordKey || typeof target.canonicalRecordKey !== 'string'
    || !target.canonicalRecordKey || !target.source || typeof target.source !== 'object') {
    throw new Error('Record transform target is stale or incomplete.');
  }
  if (target.cropped) {
    throw new Error('A cropped record cannot be rotated from a feature.');
  }
  if (target.effectiveCircular !== true) {
    throw new Error('Feature-based record rotation requires a circular record.');
  }
  const recordLength = Number(target.recordLength);
  if (!Number.isSafeInteger(recordLength) || recordLength < 1
    || Number(transform?.recordLength) !== recordLength) {
    throw new Error('The target record length changed after the feature popup opened.');
  }
  const startCoordinate = transform?.startCoordinate;
  if (startCoordinate === null || !Number.isSafeInteger(startCoordinate)
    || startCoordinate < 1 || startCoordinate > recordLength
    || typeof transform?.reverseComplement !== 'boolean') {
    throw new Error('Resolved record transform is invalid for the target record.');
  }
};

/**
 * @param {CanonicalRecord} record
 * @param {RecordTransformTarget} target
 * @param {number} recordIndex
 * @param {boolean} arranged whether the committed request places records in rows (a record carries a row)
 */
const materializeCanonicalRecordCollection = (record, target, recordIndex, arranged) => {
  const members = Array.isArray(target.members) ? target.members : [];
  const identities = new Set();
  const selectors = new Set();
  const materialized = members.map((member) => {
    const selector = materializedRecordSelector(member?.selector);
    const recordKey = String(member?.recordKey || '');
    if (!recordKey || identities.has(recordKey) || selectors.has(selector.index)
      || member?.canonicalRecordKey !== target.canonicalRecordKey
      || !Number.isSafeInteger(Number(member?.recordLength))
      || Number(member.recordLength) < 1
      || !member?.committedDisplay || typeof member.committedDisplay !== 'object'
      || typeof member?.committedReverseComplement !== 'boolean') {
      throw new Error('Committed record collection cannot be materialized safely.');
    }
    identities.add(recordKey);
    selectors.add(selector.index);
    return {
      ...cloneCanonicalJsonValue(record),
      recordKey,
      cardinality: 'exactly_one',
      selector,
      display: cloneCanonicalJsonValue(member.committedDisplay),
      presentation: {
        ...(cloneCanonicalJsonValue(record.presentation) || {}),
        reverseComplement: member.committedReverseComplement,
        gridRow: splitMemberGridRow(record.presentation?.gridRow, recordIndex, arranged)
      }
    };
  });
  if (materialized.length < 1
    || materialized.filter((entry) => entry.recordKey === target.recordKey).length !== 1) {
    throw new Error('Target record collection does not resolve to exactly one record.');
  }
  return materialized;
};

/**
 * @param {unknown} comparisons
 * @param {number} recordIndex
 * @param {number} expansion
 */
const shiftCanonicalComparisonIndexes = (comparisons, recordIndex, expansion) => (
  /** @type {unknown[]} */ (Array.isArray(comparisons) ? comparisons : []).map((comparison) => {
    const shifted = cloneCanonicalJsonValue(comparison);
    for (const field of ['queryRecordIndex', 'subjectRecordIndex']) {
      const index = Number(shifted?.[field]);
      if (Number.isInteger(index) && index > recordIndex) shifted[field] = index + expansion;
    }
    if (Array.isArray(shifted?.pairs)) {
      shifted.pairs = shifted.pairs.map((/** @type {Record<string, unknown>} */ pair) => {
        const next = { ...pair };
        for (const field of ['queryRecordIndex', 'subjectRecordIndex']) {
          const index = Number(next[field]);
          if (Number.isInteger(index) && index > recordIndex) next[field] = index + expansion;
        }
        return next;
      });
    }
    return shifted;
  })
);

/**
 * The committed request (Load, Generate and the rerender commit schema 9 only)
 * of a committed Session that holds its resources.
 * @param {CommittedCanonicalSession | null | undefined} committed
 * @returns {CanonicalRenderRequest}
 */
const requireCurrentCommittedRequest = (committed) => {
  const request = committed?.renderRequest;
  if (!request || !['circular', 'linear'].includes(request.mode)
    || !committed?.resources || typeof committed.resources !== 'object') {
    throw new Error('A current committed canonical Session is required.');
  }
  return request;
};

/**
 * Clone the last committed canonical Session and overlay one record transform.
 * No live form state participates in this projection.
 * @param {{ committed: CommittedCanonicalSession | null, target: RecordTransformTarget, transform: RecordTransformInput }} input
 */
export const projectCommittedRecordTransform = ({ committed, target, transform }) => {
  const request = requireCurrentCommittedRequest(committed);
  validateRecordTransformTarget(target, transform, request.mode);
  const matchingIndexes = request.records
    .map((record, index) => ({ record, index }))
    .filter(({ record }) => record?.recordKey === target.canonicalRecordKey);
  if (matchingIndexes.length !== 1) {
    throw new Error('Target record does not resolve uniquely in the committed request.');
  }
  const { record: sourceRecord, index: sourceIndex } = matchingIndexes[0];
  if (!sameCanonicalValue(sourceRecord.source, target.source)) {
    throw new Error('Target record resource binding is stale.');
  }
  if (sourceRecord.windows.length || target.cropped) {
    throw new Error('A cropped record cannot be rotated from a feature.');
  }

  // The request and its metadata are cloned; the file descriptors are shared, since no
  // transform rewrites them and each carries a file's base64.
  const { resources, ...rest } = /** @type {CommittedCanonicalSession} */ (committed);
  const candidate = { ...cloneCanonicalJsonValue(rest), resources: { ...resources } };
  let records = candidate.renderRequest.records;
  let targetIndex = sourceIndex;
  let materialized = false;
  if (sourceRecord.cardinality === 'all') {
    const replacements = materializeCanonicalRecordCollection(
      sourceRecord,
      target,
      sourceIndex,
      request.records.some((record) => record.presentation.gridRow != null)
    );
    records.splice(sourceIndex, 1, ...replacements);
    targetIndex = sourceIndex + replacements.findIndex(
      (entry) => entry.recordKey === target.recordKey
    );
    const expansion = replacements.length - 1;
    candidate.renderRequest.comparisons = shiftCanonicalComparisonIndexes(
      candidate.renderRequest.comparisons,
      sourceIndex,
      expansion
    );
    const depthFiles = candidate.renderRequest.diagramOptions?.depthTrackFiles;
    if (Array.isArray(depthFiles) && depthFiles.length === request.records.length) {
      depthFiles.splice(
        sourceIndex,
        1,
        ...replacements.map(() => cloneCanonicalJsonValue(depthFiles[sourceIndex]))
      );
    }
    const metadata = candidate.webFiles?.linearRecordMetadata;
    if (Array.isArray(metadata) && metadata.length === request.records.length) {
      const sourceMetadata = metadata[sourceIndex] || {};
      metadata.splice(sourceIndex, 1, ...replacements.map((entry) => ({
        ...cloneCanonicalJsonValue(sourceMetadata),
        recordKey: entry.recordKey
      })));
    }
    materialized = true;
  } else if (sourceRecord.cardinality !== 'exactly_one'
    || target.recordKey !== target.canonicalRecordKey) {
    throw new Error('Target record identity is stale.');
  }

  const candidateTarget = records[targetIndex];
  candidateTarget.display = {
    ...(candidateTarget.display || { isCircular: null }),
    startCoordinate: transform.startCoordinate
  };
  candidateTarget.presentation = {
    ...(candidateTarget.presentation || {}),
    reverseComplement: transform.reverseComplement
  };
  // The kept track parts follow a request whose records keep their count.
  if (!materialized) carryKeptTrackParts(request, candidate.renderRequest, []);

  projectCanonicalSessionRequest({
    renderRequest: candidate.renderRequest,
    resources: candidate.resources,
    webFiles: candidate.webFiles || {},
    storedConfig: candidate.config || null,
    deferResourceContent: true
  });
  return {
    canonical: candidate,
    receipt: Object.freeze({
      recordKey: target.recordKey,
      canonicalRecordKey: target.canonicalRecordKey,
      recordIndex: targetIndex,
      materialized,
      startCoordinate: transform.startCoordinate,
      reverseComplement: transform.reverseComplement
    })
  };
};

/**
 * The Legend row edits and canvas padding of a cloned committed request replaced by the drawing's: the leaves of
 * its overrides, and those its full config holds (a request the CLI or Python saved), which the drawing's now state.
 * @param {{ configOverrides?: unknown, config?: unknown }} options The clone's `diagramOptions`.
 * @param {LegendEditConfigLeaves} leaves
 */
const replaceLegendEditLeaves = (options, leaves) => {
  /** @type {Record<string, unknown>} */
  const overrides = isPlainRecord(options.configOverrides) ? options.configOverrides : {};
  for (const path of Object.values(LEGEND_EDIT_CONFIG_PATHS)) {
    delete overrides[path];
    const keys = path.split('.');
    const holder = keys.slice(0, -1).reduce(
      (/** @type {unknown} */ node, key) => (isPlainRecord(node) ? node[key] : undefined), options.config
    );
    if (isPlainRecord(holder)) delete holder[/** @type {string} */ (keys.at(-1))];
  }
  if (isPlainRecord(options.configOverrides) || Object.keys(leaves).length > 0) {
    options.configOverrides = { ...overrides, ...leaves };
  }
};

const COMMITTED_EDITOR_TABLE_OPTIONS = Object.freeze({
  colors: ['colors'],
  ...EDITOR_TABLE_OPTIONS
});

/**
 * @param {unknown} value
 * @param {Set<string>} [ids]
 * @returns {Set<string>}
 */
const referencedResourceIds = (value, ids = new Set()) => {
  if (Array.isArray(value)) value.forEach((entry) => referencedResourceIds(entry, ids));
  else if (value && typeof value === 'object') {
    Object.entries(value).forEach(([key, entry]) => {
      if (key === 'resourceId' && typeof entry === 'string' && entry) ids.add(entry);
      else referencedResourceIds(entry, ids);
    });
  }
  return ids;
};

/**
 * The live editor intent a redraw of the committed Session reads from the page: the Legend row edits and canvas
 * padding, the per-feature edits (design Q4), and the editor tables `tables` names, with the resources they write.
 * @param {RequestTableState & DisplayedDrawnInputs} state
 * @param {RequestDrawing} drawing
 * @param {CanonicalRecord[]} records The request's records, which per-feature edits name.
 * @param {Readonly<Record<string, boolean>>} tables
 */
const readCommittedEditorIntent = (state, drawing, records, tables) => {
  const labelProjection = requestLabelProjection(state, drawing);
  /** @type {RequestTableOptions} */
  const tableOptions = {};
  const resources = createResourceBuilder();
  addGeneratedTableResources(state, drawing, resources, tableOptions, tables, labelProjection);
  return {
    legendLeaves: requestLegendEditLeaves(state, drawing),
    featureOverrides: requestFeatureOverrides(drawing.featureOverrides, records, { bulkLabelText: labelProjection.bulkLabelText }),
    tableOptions,
    resources: resources.resources
  };
};
/**
 * An editor intent reading as `committedEditorIntentIsCurrent` compares it: the Feature visibility table apart from
 * the other values.
 * @param {ReturnType<typeof readCommittedEditorIntent>} intent
 */
const comparedEditorIntent = ({ tableOptions, resources, ...edits }) => {
  const { featureVisibilityTableFile = null, ...otherTables } = tableOptions;
  const { [VISIBILITY_TABLE_RESOURCE]: visibilityResource = null, ...otherResources } = resources;
  return {
    others: JSON.stringify({ ...edits, tableOptions: otherTables, resources: otherResources }),
    visibility: JSON.stringify([featureVisibilityTableFile, visibilityResource])
  };
};
/**
 * Per candidate of `projectCommittedEditorIntent`: whether the page still holds the editor intent it read.
 * @type {WeakMap<object, (visibilityRejected: boolean) => boolean>}
 */
const committedEditorIntentReads = new WeakMap();
/**
 * Whether the page still holds every editor intent value that `projectCommittedEditorIntent` read for this candidate:
 * a Result drawn from it shows the editor intent as a request built now would. A rerender admits its Result only
 * while this holds (OV-3845, OV-4000), whichever writer (an edit, Undo, Redo) changed a value meanwhile. The live
 * setting writes are the caller's: a change to a setting a rerender applies replaces that rerender (`runLabelReflow`).
 * A Feature visibility table the page rejects (`visibilityRejected`: Generate rejects the one the drawing holds now)
 * changes nothing on the figure, so it reads as unchanged: a Result drawn before it is still current.
 * @param {object} candidate A candidate `projectCommittedEditorIntent` returned.
 * @param {{ visibilityRejected?: boolean }} [page]
 */
export const committedEditorIntentIsCurrent = (candidate, { visibilityRejected = false } = {}) => {
  const isCurrent = committedEditorIntentReads.get(candidate);
  if (!isCurrent) throw new Error('The candidate was not projected from the editor intent.');
  return isCurrent(visibilityRejected);
};

/**
 * Clone the last committed canonical Session and replace only the tables of
 * live editor intent: feature colors (rules and the applied palette), feature
 * visibility, and label overrides, plus the writes of the live setting values
 * an action changed (`projectLiveSettingWrites`; none by default). An
 * automatic rerender renders this request, so no other draft setting reaches
 * the Result before Generate (R1(c), N-16). Every redraw of the committed
 * Session renders this request, so it refuses a request that runs a LOSATP
 * search (`requireRedrawableCommittedSession`, OV-3541). It keeps what it read
 * from the page, for `committedEditorIntentIsCurrent`.
 * @param {{ committed: CommittedCanonicalSession & { config?: Record<string, unknown> | null }, state: Record<string, any>, drawing: RequestDrawing, liveSettingWrites?: readonly LiveSettingWrite[] }} input
 */
export const projectCommittedEditorIntent = ({
  committed,
  state,
  drawing,
  liveSettingWrites = []
}) => {
  const request = requireCurrentCommittedRequest(requireRedrawableCommittedSession(committed));
  const candidate = {
    ...committed,
    renderRequest: cloneCanonicalJsonValue(request),
    resources: { ...applyLiveResourceWrites(committed.resources, liveSettingWrites) },
    webFiles: applyLiveWebFileWrites(committed.webFiles, liveSettingWrites)
  };
  applyLiveSettingWrites(candidate.renderRequest, liveSettingWrites);
  carryKeptTrackParts(request, candidate.renderRequest, liveSettingWrites);
  const options = candidate.renderRequest.diagramOptions || {};
  candidate.renderRequest.diagramOptions = options;
  /** @type {Readonly<Record<string, boolean>>} */
  const tables = {
    colors: true, visibility: true, whitelist: false, priority: false, labelOverrides: true
  };
  const retired = new Set();
  Object.entries(COMMITTED_EDITOR_TABLE_OPTIONS).forEach(([table, keys]) => {
    if (!tables[table]) return;
    keys.forEach((key) => {
      referencedResourceIds(options[key], retired);
      delete options[key];
    });
  });
  const stillReferenced = referencedResourceIds(candidate.renderRequest);
  retired.forEach((resourceId) => {
    if (!stillReferenced.has(resourceId)) delete candidate.resources[resourceId];
  });
  const records = candidate.renderRequest.records;
  // `state` is the app state (state.js), which holds the refs the tables read.
  const readIntent = () => readCommittedEditorIntent(/** @type {RequestTableState & DisplayedDrawnInputs} */ (state), drawing, records, tables);
  const intent = readIntent();
  replaceLegendEditLeaves(options, intent.legendLeaves);
  options.featureOverrides = intent.featureOverrides;
  Object.assign(options, intent.tableOptions);
  Object.assign(candidate.resources, intent.resources);
  const read = comparedEditorIntent(intent);
  committedEditorIntentReads.set(candidate, (visibilityRejected) => {
    const now = comparedEditorIntent(readIntent());
    return now.others === read.others && (visibilityRejected || now.visibility === read.visibility);
  });
  projectCanonicalSessionRequest({
    renderRequest: candidate.renderRequest,
    resources: candidate.resources,
    webFiles: candidate.webFiles || {},
    storedConfig: candidate.config || null,
    deferResourceContent: true
  });
  return candidate;
};

/**
 * A display start a record placement writes, by record key (Align at feature's rotated records; Python's value).
 * @typedef {{ recordKey: string, startCoordinate: number }} RecordPlacementStart
 */
/**
 * Project only the placement-owned fields of the last committed canonical artifact: the record orientations, the
 * alignment plan, the record translations, and the display starts of the records a placement rotates. The one call
 * shape of Similarity alignment, Align at feature and Reset record positions (`starts` is empty for all but Align at
 * feature, so a rotation stays).
 * @param {{
 *   committed: CommittedCanonicalSession | null, plan: unknown, translations: unknown,
 *   orientations: readonly { recordKey: string, reverseComplement: boolean }[],
 *   starts: readonly RecordPlacementStart[]
 * }} input The plan and translations are cloned as they are.
 */
export const projectCommittedSimilarityAlignment = ({ committed, plan, translations, orientations, starts }) => {
  const committedRequest = committed?.renderRequest;
  if (!committedRequest || committedRequest.mode !== 'linear' || !committed?.resources) {
    throw new Error('Alignment requires a committed canonical Linear artifact.');
  }
  /** @type {CanonicalLinearRenderRequest} */
  const request = cloneCanonicalJsonValue(committedRequest);
  const canonical = { ...committed, renderRequest: request };
  const keys = request.records.map(({ recordKey }) => recordKey);
  const byKey = new Map((orientations || []).map((entry) => [entry.recordKey, entry.reverseComplement]));
  if (byKey.size !== keys.length || orientations.length !== keys.length
    || keys.some(key => typeof byKey.get(key) !== 'boolean')) {
    throw new Error('Alignment orientation coverage changed.');
  }
  // The test above gave every record key a boolean.
  request.records.forEach(record => writeCanonicalRecordReverseComplement(record, /** @type {boolean} */ (byKey.get(record.recordKey))));
  for (const { recordKey, startCoordinate } of starts) {
    const targets = request.records.filter((record) => record.recordKey === recordKey);
    if (targets.length !== 1 || !Number.isSafeInteger(startCoordinate) || startCoordinate < 1) {
      // The start names a record the committed request does not draw: it was resolved on another Result.
      throw diagnosticError('INPUT_INVALID', { field: 'anchor_feature', reason: 'ANCHOR_STALE' });
    }
    targets[0].display = { ...targets[0].display, startCoordinate };
  }
  request.layout = { recordGapPx: null, multiRecordPositions: null, ...request.layout,
    similarityAlignment: cloneCanonicalJsonValue(plan ?? null),
    recordTranslations: cloneCanonicalJsonValue(translations) };
  carryKeptTrackParts(committedRequest, request, []);
  projectCanonicalSessionRequest({ ...canonical, deferResourceContent: true });
  return canonical;
};

/**
 * @param {{ [key: string]: JsonValue }} request A canonical request of schema 5 to 9, as stored or as written.
 * @param {PublicationResources} resources
 */
const normalizePublicationRequestAliases = (request, resources) => {
  // A request of schema 5 to 8 is read by the one reader (no context: a legacy
  // alignment target refuses); any other is compared as written, with its aliases.
  const normalized = /** @type {Record<string, any>} */ (!/** @type {readonly unknown[]} */ ([5, 6, 7, 8]).includes(request?.schema)
    ? cloneCanonicalJsonValue(request)
    : readPublishedRenderRequest(request, {
        featureCatalog: null, legacyOrthogroupState: null, resourceIds: new Set(Object.keys(resources || {}))
      }));
  for (const comparison of normalized.comparisons || []) {
    if (comparison.kind === 'generatedProteinComparison' && comparison.settings) {
      comparison.settings.collinearInferOrthogroups = resolvePipelineCollinearInference(
        comparison.settings, comparison.mode
      );
      // A released writer stored "either", which reads as "strand" (OV-2301).
      const parameters = comparison.settings.collinearityParams?.parameters;
      const orientation = readCollinearMergeOrientation(parameters?.mergeOrientation);
      if (parameters && !orientation.lost) parameters.mergeOrientation = orientation.value;
    }
  }
  if (drawsNoComparison(normalized.comparisons || [])) normalized.comparisons = [];
  const colors = normalized.diagramOptions?.colors;
  // A Color table as a file or as a canonical table is one table. Default colors
  // are not aliased: a canonical table is complete, a file applies over the palette.
  if (colors) {
    colors.colorTable = colors.colorTable || colors.colorTableFile || null;
    delete colors.colorTableFile;
  }
  const options = normalized.diagramOptions;
  // Overrides an older writer stored without the axis label style read as numbered ticks.
  const overrides = options?.configOverrides;
  if (overrides) for (const path of [CONFIG_OVERRIDE_PATHS.depthAxisLabels, CONFIG_OVERRIDE_PATHS.gcContentAxisLabels]) {
    overrides[path] = readScalarAxisLabels(overrides[path]).value;
  }
  if (options) Object.entries(EDITOR_TABLE_OPTIONS).forEach(([table, [key, fileKey]]) => {
    options[key] = editorTableRef(options, /** @type {keyof typeof EDITOR_TABLE_OPTIONS} */ (table));
    delete options[fileKey];
  });
  return normalized;
};
/**
 * @param {JsonValue} request
 * @param {PublicationResources} resources
 * @param {PublicationContext['resourceIdentities']} resourceIdentities
 */
const publicationRequestIdentity = async (request, resources, resourceIdentities) => {
  if (!request || typeof request !== 'object' || Array.isArray(request)) throw new Error('Canonical request equivalence requires a renderRequest object.');
  const normalizedRequest = normalizePublicationRequestAliases(request, resources);
  const conservation = normalizedRequest.diagramOptions?.conservationBlastFiles;
  /** @type {unknown} */
  const mode = normalizedRequest.mode;
  /** @type {PublicationContext} */
  const context = { bindings: [], resourceIdentities,
    places: mode === 'circular' || mode === 'linear' ? STORED_REQUEST_PLACES[mode] : null,
    ignoreComparisonFilters: !(normalizedRequest.comparisons?.length || (Array.isArray(conservation) ? conservation.length : conservation)) };
  const canonical = await canonicalizePublicationValue(normalizedRequest, resources, context);
  return { canonical, digest: await sha256Hex(textToBytes(JSON.stringify(canonical))),
    resourceBindings: context.bindings };
};
/**
 * The two requests of a Gallery publication check, each with its resource table.
 * @typedef {object} PublicationComparisonInput
 * @property {JsonValue} expectedRequest
 * @property {PublicationResources} expectedResources
 * @property {JsonValue} actualRequest
 * @property {PublicationResources} actualResources
 */
/** @param {PublicationComparisonInput} input */
export const compareCanonicalRenderRequests = async (input) => {
  const resourceIdentities = new Map(), [expected, actual] = await Promise.all([publicationRequestIdentity(input.expectedRequest, input.expectedResources, resourceIdentities), publicationRequestIdentity(input.actualRequest, input.actualResources, resourceIdentities)]);
  const difference = firstPublicationDiff(expected.canonical, actual.canonical);
  return { equivalent: expected.digest === actual.digest, expected, actual, differences: difference ? [difference] : [] };
};
/** @param {PublicationComparisonInput} input */
export const assertCanonicalRenderRequestsEquivalent = async (input) => {
  const comparison = await compareCanonicalRenderRequests(input);
  if (comparison.equivalent) return comparison;
  const error = /** @type {Error & { comparison?: typeof comparison }} */ (new Error(`Gallery publication request differs at ${comparison.differences[0]?.path || '$'} (committed ${comparison.expected.digest}, rebuilt ${comparison.actual.digest}).`));
  error.comparison = comparison;
  throw error;
};
