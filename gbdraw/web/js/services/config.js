// @ts-check
import { diagnosticError, normalizeCaughtError, normalizeUserFacingError } from '../utils/error-normalization.js';
import { describeLoadRepairs, distinctLoadRepairs, loadRepair } from '../utils/load-repairs.js';
import { msg, numberText, t } from '../utils/i18n.js';
import { toRaw } from '../utils/vue-raw.js';
import { isPlainObject, shapeViolations } from '../utils/contract-shape.js';
import { CANONICAL_REQUEST_DESCRIPTION } from '../contracts/request-shape.generated.js';
import { createDrawingState, state, sessionOperationAvailability } from '../state.js';
import {
  appliedFeatureColors, buildPaletteColorOverrideRows,
  normalizeOptionalHexColor, normalizePaletteColors, resolveColorToHex, savedColorsOverPalette
} from '../utils/color-utils.js';
import { MODE_SLICE_DEFAULTS } from '../mode-slice-defaults.generated.js';
import {
  captureRightDrawerState,
  resetRightDrawerState,
  restoreRightDrawerState
} from './right-drawer-state.js';
import { resetLayoutState, resetProject, resetSettings as resetDrawingSettings } from './reset.js';
import { INPUTS_SLICE, bindDrawingCanonicalComparisons, createCircularSource, createLinearSeq, bindDrawingInputFileList, bindDrawingInputFileTree, bindLoadedInputs, collapseEmptyLinearSeqList, drawingInputsDiffer, idleCircularRecordDiscovery, losatRecordGencode, normalizeLinearSeqList, setConservationBlastsSource } from './drawing/inputs.js';
import { circularInputComplete, circularSourceInputs, inputSourceFiles } from './input-types.js';
import { floatSettingsSection, returnSettingsSection } from './settings-pane-state.js';
import { FILE_IMPORT_CARDS, parseColorTable, userTableRows } from './file-imports.js';
import { conservationSourcesOfSeries, parseConservationLabelText, withoutConservationSeries } from './conservation-series.js';
import { cloneJsonData, cloneJsonValue } from './json-clone.js';
import { DEFAULT_PROTEIN_BLASTP_MATCH_EXTENT } from './losat-normalization.js';
import { isNoStrokeColor, normalizeLegendColorOverrides, normalizeStrokeOverrideMap, normalizeStrokeWidth } from './style-overrides.js';
import {
  migrateLegacyCircularTrackSlot,
  migrateLegacyCircularTrackSlotSpec,
  parseCircularTrackSlotSpec
} from './circular-track-slot-model.js';
import {
  LEGACY_LINEAR_TRACK_SLOT_SCHEMA_VERSION,
  LINEAR_TRACK_SLOT_SCHEMA_VERSION,
  migrateLinearTrackSlotsToCurrentSchema
} from './linear-track-slot-model.js';
import {
  DEPTH_FILES_CHANGE, depthFileSlotsFromValue, depthSlotTrackIndex, fitDepthStateToSources, isDepthSeriesAutoLabel,
  isRecordMajorDepthFileMatrix, normalizeRecordMajorDepthFileRows, padDepthFileSlots, seriesTicksOfOlderWriter, shownAfterSourceChange,
  syncDepthSlotLabels
} from './depth-track-state.js';
import { draftDrawsDepth } from './track-legend-rows.js';
import { isUnsetValue, truthy } from '../utils/field-reading.js';
import {
  decodeDepthText,
  isEncodedDepthFileEntry
} from './depth-file-codec.js';
import {
  configFieldRepairs, defaultSettingsContainers, installStoredSettings, readBlacklistText, losatExecutionRepairs, readAnnotationSets, readCanvasPadding,
  readGeneratedCircularPlotTitlePosition, readImportedComparisonAction, draftLinearRecordGap, readLinearRecordGap, readLinearRecordLayoutEnabled,
  readLinearRecordRows, readFeaturePanelTab, readList, readLosatProgram, readPaletteColors, readPlainObject,
  readColorRules, readFileImports, readFilterMode, readQualifierPriorityRules, readRichFeaturePopup, readSessionUiMode, readStringMap, readWhitelistRules,
  featurePlacementsReader, notedLossRepairs, readFeatureOverrides, readPalette, recordsOffReader, resolvedTrackStacks, sessionUiFieldRepairs, sliceFieldRepairs,
  unreadFieldRepairs, valueRepairs, LOSAT_EXECUTION_ROWS, readDownloadDpi, readFeatureColorEdits, readLabelOverrideRows, readLinearSeqFields,
  readRecordTranslations, readSessionInputType, readSimilarityAlignment, readSingleDraftValues, withFieldsFrom, withoutFieldsAt
} from './config-field-readers.js';
import {
  cardsTakeLegacyRecordPositions, isFlatRecordSelector, drawnLinearSequences, isRecordDrawKey, pastedNamedCardRecords, placeNamedRecordsInDraft,
  readNamedCardRecords
} from './record-draw-selection.js';
import { circularRecordEntries } from './record-options.js';
import { readCircularSourceRecords, readStoredRecordIdPlaces, readStoredTokenRecordIds } from './record-discovery.js';
import { isInputFileRef } from './history-files.js';
import { migrateLegacyLinearLabelVisibility } from './linear-label-visibility.js';
import { migrateLegacyOrthogroupMembers } from './legacy-similarity-alignment.js';
import {
  drawnLegendSideOfMode,
  legendPositionOrDefault,
  readDrawnLegendSideOfMode,
  readLegendPositionOfMode,
  readStoredLayoutUi,
  requestLayoutPreferences,
  storedLegendPositionRepairs,
  normalizeCircularPlotTitlePosition,
  normalizeLayoutPreferences,
  normalizeLinearPlotTitlePosition,
  resolveActiveLayoutPreference,
  resolveCircularLayoutPreference,
  restoredLayoutPreferences,
  hasStoredCircularMultiRecordLayout,
  updateActiveLayoutPreference
} from './layout-preferences.js';
import {
  serializeFeatureVisibilityRules,
  normalizeFeatureVisibilityRule,
  splitLegacyVisibilityRules
} from './feature-visibility.js';
import { canonicalFeatureOverrides, featureDraftMap, featureIdentityKeyOf } from './feature-placement.js';
import { ANNOTATION_TARGET_MIGRATION_NOTICE, migrateSessionFeaturePlacements } from './feature-edit-migration.js';
import { buildSessionFeatureRecoveryPlan, withSavedDrawnRecordIndexes } from './session-feature-recovery.js';
import {
  adoptPromotedPreservedOverrides,
  applyLiveSettingWrites,
  buildCanonicalRenderRequest,
  canonicalLinearRecordLayout,
  loadedResourceText,
  draftFieldsForConfigValues,
  featureEditsOverProjection,
  linearDefinitionVisibilityOf,
  liveSettingNoteApplies,
  canvasChangeIsOneCircle,
  liveTrackHideDrawing,
  applyLiveResourceWrites,
  applyLiveWebFileWrites,
  carryKeptTrackParts,
  recordLoadedStackSwitch,
  liveSettingInputsOf,
  linearRecordCardIndexes,
  managedConfigOverridePathsForMode,
  projectCanonicalSessionRequest,
  projectSettingsOnlySession,
  readCanonicalResourceRecordCount,
  readEditorTableTexts,
  readFileRecordCount,
  readStoredBlastTables,
  withStoredTablesWithoutProteinMatches,
  readStoredRenderRequest,
  requestRingLabel,
  withoutDroppedRingPlaces,
  linearDrawingUnitPlaces,
  linearDrawingWindowsOf,
  linearCardWindowPlanRecords,
  requestRunsProteinSearch,
  writtenTextResource
} from './session-request.js';
// The request mapping's reverse, a port the composition root passes to the Overview action (R13).
export { draftSettingsForConfigValues } from './session-request.js';
import {
  createDefaultLinearComparisonPlan,
  linearComparisonEdgeKey,
  loadedSourceNameField,
  losatEdgeOfPair,
  normalizeLinearComparisonPlan,
  reconcileLinearComparisonPlan,
  restoreComparisonEdgeFile,
  resolveLinearComparisonPlan,
  setComparisonEdgeFile,
  windowLosatFilenamesField,
  withoutWindowLosatFilenames
} from './linear-comparisons.js';
import { windowLosatFilenamesOf } from './linear-comparison-retained.js';
import { foldLoadedLinearSources, groupLinearSourceRecords, restoreFoldedLinearSources } from './linear-sources.js';
import { buildSessionDrawingResources } from './session-resources.js';
import { savedDrawingsOf } from './session-drawings.js';
import { ARTIFACT_SLOT_KEYS, createArtifactSlot, installShownSetLegend, requestStateOfDrawing, withArtifactSlotValues } from './artifact-slot.js';
import {
  base64ToBytes,
  contentFactsOfStream,
  describedFileReader,
  fileDescriptorOf,
  getSessionResourceSource,
  copyInputStream,
  holdReadBytes,
  inputCopiesAvailable,
  keepSaveData,
  readFileContentFacts,
  rememberFileDescriptor,
  storedFileBytes
} from './file-content-cache.js';
import {
  adoptCurrentSessionResources,
  createSessionResourceFileView,
  fileBackedDescriptor,
  renamedResourceDescriptor,
  sessionResourceSourceRecordIds,
  sessionResourceStoredDescriptor,
  sessionResourceViewReader,
  storedResourceBytes,
  isSessionResourceFileView,
  webBindingInputSlot
} from './session-resource-backing.js';
import { logicalResultsOf, normalizeLogicalResults, storedLogicalResults } from './result-normalization.js';
import {
  admitCurrentSessionResults,
  admitLegacyImportedResults,
  createCurrentSessionResultSource,
  createLegacyImportResultSource,
  createSavedResultPlan,
  isCommittedSvgResult
} from './svg-result-ingestion.js';
import {
  admitFeatureCatalog,
  featureRowTargets,
  featureStateFromCatalog,
  isAdoptedFeatureCatalog,
  validateFeatureCatalog,
  validateFeatureCatalogForImport
} from './feature-catalog.js';
import { bindRecordDisplayDrafts, migrateLegacyRecordDisplayDrafts, readRecordDisplayDrafts } from './record-display-model.js';
import { labelSourceTextsByResult } from './preview-affordances.js';
import {
  buildOrthogroupFeatureIndex,
  enrichFeaturesWithOrthogroups,
  normalizeOrthogroupDormantOverrides
} from './orthogroup-feature-metadata.js';
import {
  isResourceBackedCanonicalComparison,
  mapResourceBackedCanonicalComparison,
  writeDraftComparisons
} from './canonical-comparisons.js';
import {
  browserStorageFreeBytes,
  largeSessionDownloadMegabytes,
  sessionContainerResources,
  writeSessionFile
} from './session-file.js';
// The windows a Linear card writes in its request, the places its drawn cards write (the drawn-unit plan reads them)
// and the records its window plan reads, for the shown-drawing readers and Generate (services/session-request.js owns
// all three).
export { linearCardWindowPlanRecords, linearDrawingUnitPlaces, linearDrawingWindowsOf };
import { openSessionContainerEntry } from './session-container.js';
import { importSessionFile } from './session-import-client.js';
/** @import { SessionImportCandidate, SessionImportContainer } from './session-import-client.js' */
import {
  convertStoredProteinResultFrames, withConvertedResources
} from './main-session-comparison-frame.js';
import { readSavedProteinResults, upgradeLegacySession, withShownResourceNames } from './legacy-session-upgrade.js';
/** @import { StoredLeafReadings } from './stored-leaf-readings.js' */
import { LINEAR_WRAP_LENGTH_PATH, wrapFormValue } from './linear-wrap-form.js';
import { FIGURE_HEIGHT_PATH, FIGURE_WIDTH_PATH, figureLengthFormValue } from './figure-size-form.js';
import { storedLeafKey } from './stored-leaf-readings.js';
/** @import { LegacySessionUpgrade } from './legacy-session-upgrade.js' */
import { askBeforeLargeDownload, downloadBlob } from './text-download.js';
import { normalizeAnnotationSets } from './annotation-state.js';
import {
  applySpecificRuleProvenance, resultLegendRowContexts, savedFeatureColorEdits, savedResetTypeColors, savedRuleRowRekeys, savedSpecificRules
} from './specific-color-rules.js';
import { isLegendOrderEdited, rekeyLegendRecords } from './legend-svg.js';
import { editorStateOfLegendEditLeaves, readLegendEditLeaves, resultSvgReader } from './legend-draft-rows.js';
/** @import { ResultSvgReader } from './legend-draft-rows.js' */
import { readStoredLegendRows, readStoredLegendTexts } from './stored-legend-rows.js';
import { PAINT_SLICE, captureFeatureFills, captureLegendPaint } from './drawing/paint.js';
import { SETTINGS_SLICE } from './drawing/settings.js';
/** @import { SettingsSlice } from './drawing/settings.js' */
/** @import { LabelFitTrackOptions } from './label-fit.js' */
/** @import { FeatureFill } from './drawing/paint.js' */
import { normalizeLegacyLegendEntryGroups } from './svg-result-normalization.js';
import {
  buildValidatedProteinIdentityIndex,
  classifyRawLosatCacheEntry,
  createLegacyProteinCandidateEnvelope,
  emptyProteinIdentityManifest,
  isCurrentRawLosatCacheEntry,
  isLosatDerivedCacheEntry,
  normalizeLegacyProteinCandidateEnvelope,
  releaseValidatedProteinIdentityIndex,
  serializableLegacyProteinCandidateEnvelope,
  validateDerivedProteinReferences,
  validateProteinRawEntryReferences,
  validateProteinIdentityManifest,
  losatEntryDrawingKind,
  losatRowsOnePerKey,
  LOSAT_EVIDENCE_EMPTY,
  emptyLosatEvidence,
  LOSAT_EVIDENCE_KEYS
} from './losat-cache.js';
import { NO_CONSERVATION_PAIRS, conservationPairOfEntry, conservationPairsOfEntries } from './circular-conservation-keys.js';
/** @import { AdoptedConservationPairs, ConservationPairs } from './circular-conservation-keys.js' */
import {
  defaultFeatureRendering,
  normalizeFeatureRenderingMap,
  normalizedArrowGeometryState
} from '../utils/feature-rendering.js';
import {
  adoptCurrentSessionDocument,
  adoptRuntimeCanonicalSession,
  isAdoptedCanonicalSession,
  isAuthorityBand,
  isDrawingsBand,
  isModeScopedBand,
  holdsCaptionLegendRows,
  hasBiologicalSessionInputs,
  holdsNothing,
  hasSettingsOnlyForm,
  isSettingsOnlySessionDocument,
  projectsWithoutRequest,
  projectArtifactState,
  projectDocumentMetadata,
  projectWebOnlyEditorMetadata,
  drawingRequestFault,
  drawingSetIndex,
  drawingSetPath,
  openedDrawingOf,
  readDrawingResultSetParts,
  readDrawingSetWithoutResults,
  readSessionAuthorityParts,
  readSessionDocument,
  readSessionInput,
  assertSessionFileVersion,
  restoresNothing,
  requestDroppedRow,
  settingsOnlySessionCandidate,
  storedRequestSchemas,
  storedResultSets,
  validateSessionAuthorityInventory,
  versionHoldsDrawings,
  versionKeepsModeSlices,
  withStoredResultSet
} from './session-authority.js';
import { isUnsafeObjectKey } from './safe-object-keys.js';
import {
  recordSessionLifecycleEvent,
  recordStructuralMetric
} from './runtime-test-hooks.js';
import {
  getResourcePayloadIdentity, resourceIdOwnedBy, setResourcePayloadOwner, storedPayloadIdentity
} from './resource-payload-owner.js';
import { migratePersistedWebStateFieldNames, requireCurrentConfigFields } from './current-option-values.js';
import {
  readStoredSimilarityAlignmentResetReceipt,
  validateSimilarityAlignmentResetReceipt,
  CIRCULAR_TRACK_SLOT_SCHEMA_VERSION,
  CURRENT_WRITER_ACTIVE_CONFIG_DOMAINS,
  LEGACY_CIRCULAR_TRACK_SLOT_SCHEMA_VERSION,
  reconcileImportedLinearTypographyLink,
  holdsCliWriterConfig,
  requireActiveConfigContainers,
  validateCurrentWriterActiveConfig,
  draftFeatureOverlapTolerance,
  createDefaultForm
} from './session-active-config-contract.js';
import {
  IMPORTED_COMPARISON_ACTIONS,
  IMPORTED_COMPARISON_DISPOSITIONS,
  classifyImportedComparisonIntent,
  restoreImportedComparisonIntent,
  savedComparisonSource,
  serializeImportedComparisonResolution
} from './imported-comparison-intent.js';
import { reconcileLinearRecordLayout } from './linear-record-layout.js';

import { MODE_SCOPED_SETTINGS } from '../mode-scoped-settings.generated.js';
import {
  CANONICAL_SESSION_MIN_VERSION,
  CURRENT_ARTIFACT_SESSION_MIN_VERSION,
  CURRENT_AUTHORITY_SESSION_MIN_VERSION,
  DEPTH_FILE_DEFAULT_NAME,
  LEGACY_LOSAT_DERIVED_CACHE_SCHEMA,
  LEGACY_PROTEIN_CANDIDATE_SCHEMA,
  LOSAT_DERIVED_CACHE_SCHEMA,
  SESSION_DRAWINGS_LAYOUT,
  SESSION_VERSION,
  STORED_FILE_DEFAULT_NAME,
  TYPED_DRAFT_SESSION_VERSION,
  WINDOW_LOSAT_FILENAMES_SESSION_VERSION
} from '../contracts/schema.generated.js';
import {
  MODE_SCOPED_ROWS,
  OTHER_MODE_OWN_FIELDS,
  SLICE_MODES,
  modeSliceFieldsOf,
  validateModeSliceFields
} from './mode-scoped-migration.js';
import {
  drawingViewOf, requestMode, sessionDocumentOfViews, sessionLegendEditsByRowKey, sessionSourceFactsOf, sliceDiffersFromDefault,
  upgradeRowKeyedModeScopedSession
} from './session-drawings-upgrade.js';
import { CANVAS_SLICE } from './drawing/canvas.js';
import { GROUP_NAMES_SLICE } from './drawing/group-names.js';
import { ANNOTATION_SETS_SLICE } from './drawing/annotation-sets.js';
import { VISIBILITY_RULES_SLICE } from './drawing/visibility-rules.js';
import { COLOR_RULES_SLICE, replaceColorRules } from './drawing/color-rules.js';
import { PALETTE_SLICE, clearQueuedPalette, queuePalette, queuedPaletteData } from './drawing/palette.js';
import { LABEL_TABLES_SLICE, labelTextEditsData } from './drawing/label-tables.js';
import { FEATURE_EDITS_SLICE } from './drawing/feature-edits.js';
import { catalogUnitPlaces, drawsSeveralUnits, isDrawnWindowPairRow, planLinearUnitSearch } from './linear-units.js';
import { UNKNOWN_CARD_RECORD, catalogCardRecord } from './linear-card-windows.js';
/** @import { CardRecordFacts, LinearRecordCatalogRecords } from './linear-card-windows.js' */
/** @import { LinearUnitPlace, LinearUnitPlanPayload } from './linear-units.js' */
/** @import { FeaturePlacementDraft } from './feature-placement.js' */
/** @import { StoredLabelOverrideRow } from './label-override-table.js' */

const { nextTick, ref } = window.Vue;

// How LOSAT runs: one app-level setting for both drawings (Session 46
// `ui.losatExecution`; a Session 44 or older draft keeps it in `config.losat`).
// The generated list names the four fields of `LosatExecution`.
const LOSAT_EXECUTION_FIELDS = /** @type {readonly (keyof LosatExecution)[]} */ (MODE_SCOPED_SETTINGS.losatExecutionFields);
/**
 * Installs saved LOSAT execution settings; a field the value lacks takes its
 * normalized default, as a saved draft always read.
 * @param {SessionLosatExecution} source Unvalidated: each field is matched or converted here.
 */
export const applyLosatExecutionData = (source) => {
  LOSAT_EXECUTION_ROWS.forEach(({ field, read }) => {
    // The rows read these four fields: text, and `undefined` for Auto parallel runs.
    /** @type {Record<string, unknown>} */ (state.losatExecution)[field] = read(source[/** @type {keyof SessionLosatExecution} */ (field)], source).value;
  });
};
/** @returns {Partial<LosatExecution>} The settings as Save writes them (`ui.losatExecution`; JSON drops Auto parallel runs). */
export const buildLosatExecutionData = () => cloneJsonData(Object.fromEntries(
  LOSAT_EXECUTION_FIELDS.map((field) => [field, state.losatExecution[field]])
));

/** @import { ActiveWebConfig, AlignmentResetCanonical } from './session-active-config-contract.js' */
/** @import { SettingLoss, SettingsContainers } from './config-field-readers.js' */
/** @import { LegendEditsUnread, StrokeOverrideLosses } from './style-overrides.js' */
/** @import { CanonicalRenderRequest } from '../contracts/request.generated.js' */
/** @import { CanonicalLinearLayout, CanonicalLinearRecordTranslation, CanonicalSimilarityAlignmentPlan } from '../contracts/request.generated.js' */
/** @import { LosatExecution } from './session-active-config-contract.js' */
/** @import { ProteinFrameSource, StoredDrawing } from './main-session-comparison-frame.js' */
/** @import { CommittedCanonicalSession, LiveSettingItem, LiveSettingWrite, SessionRequestProjection,
 *   SettingsOnlyProjectionInput } from './session-request.js' */
/** @import { ImportedComparisonIntent } from './imported-comparison-intent.js' */
/** @import { FeatureCatalog, FeatureCatalogFeatureState, FeatureCatalogResult } from './feature-catalog.js' */
/** @import { CurrentResultsPort, LegacyResultNormalization, SavedResultDisplayChecks, SavedResultEdits, SvgResultCandidate } from './svg-result-ingestion.js' */
/** @import { DroppedLegendRecord, PythonLegendKey } from './legend-svg.js' */
/** @import { SessionResourceDrawing } from './session-resources.js' */
/** @import { LoadedTrackSettings } from './track-legend-rows.js' */
/** @import { ArtifactSlot, ArtifactSlotStore, LoadedArtifactSlots, ShownSetLegend } from './artifact-slot.js' */
/** @import { LinearComparisonResolvedEdge } from './linear-comparisons.js' */
/** @import { DiagramMode, DrawingState, DrawingTab, LinearSeq, SessionBusy } from '../state.js' */
/** @import { DrawingId, DrawingIdentity } from './drawing-view.js' */
/** @import { CanonicalRenderEnvelope, RequestRecordDisplayRow, ResourceTexts } from './session-request.js' */
/** @import { AddedResource, DerivedRegionDrawing, PastedRecords } from '../contracts/locate.generated.js' */
/** @import { DrawingResults, SpecificColorRule } from './specific-color-rules.js' */
/** @import { RecordDisplayDraft } from './record-display-model.js' */
/** @import { SessionChecked46 } from '../contracts/session.generated.js' */
/** @import { ModeScopedUpgrade, Session51, SessionDrawing51, SourceFacts } from './session-drawings-upgrade.js' */
/** @import { InputFileRef, InputFileStore } from './history-files.js' */
/** @import { CircularSourceInput } from './input-types.js' */
/** @import { NamedCardRecord, NamedCardRecords } from './record-draw-selection.js' */
/** @import { CircularListRecord } from './record-discovery.js' */
/** @import { BoundFileValue, CircularCardMark, CircularRecordEntry, CircularSource, DrawingInputFiles, InputType, LinearSeqWindow, LoadedFileValue, LoadedInputs } from './drawing/inputs.js' */
/** @import { CircularRecordDiscovery } from './record-discovery.js' */
/** @import { LinearRecordRow } from './linear-record-layout.js' */
/** @import { LayoutPreferences, StoredLayoutPreferences } from './layout-preferences.js' */
/** @import { TrackSlotRow } from './track-slot-validation.js' */
/** @import { DiagnosticContext, ErrorTextPart, UserFacingError } from '../utils/error-normalization.js' */
/** @import { ConfirmLoadRepairs, LoadRepair, Repaired } from '../utils/load-repairs.js' */
/** @import { LosatCacheInfoEntry, LosatDerivedCacheEntry, LosatEvidence, ProteinIdentityManifest, RawLosatCacheEntry } from './losat-cache.js' */
/** @import { DownloadChoicePort } from './text-download.js' */

// The Session document's types are generated from gbdraw/session_contract.py:
// `GbdrawSession` is the writer's type (the current version only); a reader
// takes unvalidated data (R14).
/** @import { SessionChecked, SessionChecked27, SessionChecked31, SessionChecked39, SessionEnvelope, SessionInput, SessionLosatExecution, SessionModeSlice } from '../contracts/session.generated.js' */
/** @import { DrawingSetPath, ResultSetPath, StoredRequestSchemas, StoredResultSet, StoredSetProject, UnvalidatedFields } from './session-authority.js' */
/** @import { FileLike, RawSessionResourceDescriptor, SessionResourceFileView } from './session-resource-backing.js' */
/** @import { DepthFilePayload } from './depth-file-codec.js' */
/** @import { ConservationFile, ConservationSourcePlace, RawConservationSeriesEntry } from './conservation-series.js' */
/** @import { DepthFileSlots, DepthSlotFile } from './depth-track-state.js' */

/** @import { EditorStateData, FallbackUiData, FeatureEditsData, OffsetData } from './history-snapshot.js' */

// A saved `ui` or `features` object (a Session's, a mode slice's, a History
// snapshot's) has one unvalidated view, declared with History's fallback
// readers (services/history-snapshot.js); these name the parts read here.
/**
 * The saved palette values of a `ui` object as they are read: unvalidated.
 * @typedef {Pick<FallbackUiData, 'appliedPaletteName' | 'appliedPaletteColors' | 'pendingPaletteName'
 *   | 'pendingPaletteColors'>} SavedPaletteFields
 */
/**
 * A saved `ui` object as `applyUiStateData` reads it: every leaf is
 * unvalidated until the line that reads it converts or matches it.
 * @typedef {Omit<FallbackUiData, 'selectedResultIndex' | 'layoutPreferences'> & {
 *   losatExecution?: unknown, featurePanelTab?: unknown,
 *   circularPlotTitlePosition?: unknown, zoom?: unknown, canvasPan?: OffsetData | null
 *   generatedDrawingId?: DrawingId
 * }} SavedUiFields
 */
/**
 * Saved feature state (a Session's `features`, a mode slice's, a History
 * checkpoint's) as it is read: unvalidated.
 * @typedef {FeatureEditsData & { extractedFeatures?: unknown, biologicalFeatures?: unknown,
 *   featureRecordIds?: unknown, labelOverrideRows?: unknown }} SavedFeatureFields
 */

/**
 * What a loaded Result needs from the Session: its mode and, for the Result
 * set an older Session's legacy composition applies to, the committed legend
 * and title sides with the saved user offsets (null for another set). Its
 * saved bytes already show its strokes.
 * @typedef {object} LegacyResultSvgData
 * @property {{ legendSide: string, titleSide: string, userDeltas: Record<string, number[] | null> } | null} composition
 * @property {'circular' | 'linear'} mode
 * @property {LoadRepair[] | null} repairs Collects what the transform cannot restore, for the Load dialog.
 * @property {string} path Where the Result's set is in the file.
 */

/**
 * The composition root's transform of a loaded Result (R13 port): it gives a
 * Result without composition metadata the legacy composition, and a Result
 * with metadata a legend side of its mode (OV-672). Returns whether the SVG
 * changed. `appliesToContent` tells from a Result's text whether it lacks
 * composition metadata (and `composes`, its set has a legacy composition) or
 * stores a side outside `mode`'s positions; it picks whether a Session 40+
 * Result takes the transform and so the kind of its admission plan (OV-273),
 * not whether Load parses it: Load parses each Result of a set it admits for
 * the display's checks. `bindsComposition` is the display's read of a
 * Result's composition where its mount reads it, with its canvas fit at the
 * drawing's Canvas padding (it throws for a Result the drawing cannot compose
 * or fit), which Load runs on every saved Result it admits (OV-4564).
 * @typedef {((svg: SVGSVGElement, data: LegacyResultSvgData) => boolean)
 *   & { appliesToContent: (content: unknown, mode: 'circular' | 'linear', composes: boolean) => boolean,
 *     bindsComposition: (svg: SVGSVGElement, sourceClass: string, canvasPadding: Record<'top' | 'right' | 'bottom' | 'left', number>) => void
 *   }} LegacyResultSvgTransform
 */
export { SESSION_VERSION };
const LEGACY_LINEAR_TRACK_SLOT_SESSION_VERSION = 32;
const LOSAT_DERIVED_CACHE_LIMIT = 16;
// D-25 (PD-OI-079): a Result without current feature metadata (a legacy
// Session) is saved only after one Generate; the error offers that Generate.
// E1: `drawingId` names the drawing whose Result it is (`diagramMode` its
// mode, for the text); the error's Generate action runs in that drawing.
/** @param {Record<string, any>} [context] */
const sessionSaveRequiresGenerate = (context = {}) => diagnosticError(
  'SESSION_SAVE_REQUIRES_GENERATE', context, /** @type {Record<string, any>} */ ({
    operation: 'session-save', stage: 'result-admission'
  })
);
// A Save wrapper keeps a recognized cause; otherwise it reports the bounded fallback.
/**
 * @template F
 * @param {Error | string | Record<string, unknown> | null | undefined} error
 * @param {F} fallback
 */
const recognizedCauseOr = (error, fallback) => {
  const model = normalizeUserFacingError(error);
  return model && !['UNKNOWN', 'VALIDATION_UNCLASSIFIED'].includes(model.code)
    ? diagnosticError(model.code, model.context, { stage: model.stage }) : fallback;
};

/**
 * @template {UnvalidatedFields<string>} T
 * @param {T} colors A color map. The checker gives the copy the type `{}` for every caller, so the copy does not
 *   carry the type of `colors`: a copy of a saved, unvalidated map is still unvalidated.
 */
const cloneColors = (colors) => ({ ...(colors || {}) });

/** @param {unknown} colors */
const hasColorEntries = (colors) =>
  Boolean(colors) && typeof colors === 'object' && !Array.isArray(colors)
    // The cast: `Boolean(colors)` above proves the object is not null.
    && Object.keys(/** @type {NonNullable<UnvalidatedFields<string>>} */ (colors)).length > 0;

/** @param {unknown} colors */
const normalizeColorMap = (colors) => {
  /** @type {Record<string, string>} */
  const normalized = {};
  if (!colors || typeof colors !== 'object' || Array.isArray(colors)) return normalized;
  Object.entries(colors).forEach(([key, value]) => {
    normalized[key] = resolveColorToHex(String(value || '').trim());
  });
  return normalized;
};

/** @param {unknown} paletteName */
const paletteColorsFromDefinitions = (paletteName) => {
  const name = String(paletteName || '').trim();
  if (!name) return null;
  /** @type {Record<string, Record<string, string>>} */
  const definitions = state.paletteDefinitions?.value || {};
  const colors = definitions[name];
  return hasColorEntries(colors) ? normalizePaletteColors(cloneColors(colors)) : null;
};

// THE applied palette a Session saved with a drawing's Results
// (`ui.appliedPaletteName`, `ui.appliedPaletteColors`), else the draft palette
// the reader holds (`draft`: a drawing without Results, or a `ui` without it).
// A queued palette (Instant Preview off) is the draft and drew no Result; the
// committed request holds the applied one, which `gbdraw render --session`
// reads (tests/fixtures/saved_rule_captions.json, `draft`). Load reads it for
// the shown drawing (`restoreAppliedPaletteFromSession`, over the drawing's
// palette) and for the drawn state of each drawing's saved Results
// (`storedPalette`, over the config's).
/**
 * @template {Record<string, string | null> | null} Colors
 * @param {SavedPaletteFields | null | undefined} ui
 * @param {{ name: string, colors: Colors }} draft
 * @returns {{ name: string, colors: Record<string, string | null> | Colors }}
 */
const savedAppliedPalette = (ui, draft) => ({
  name: String(ui?.appliedPaletteName || draft.name || 'default'),
  colors: readPaletteColors(ui?.appliedPaletteColors).value ?? draft.colors
});
// The palette a stored drawing's saved Results were drawn with
// (`savedAppliedPalette` over its config's palette).
/**
 * @param {Readonly<Record<string, unknown>> | null | undefined} config
 * @param {SavedPaletteFields | null} resultUi The `ui` saved with the drawing's Results; null without Results.
 */
const storedPalette = (config, resultUi) => savedAppliedPalette(resultUi, {
  name: String(config?.palette || ''),
  colors: isPlainObject(config?.colors) ? /** @type {Record<string, string | null>} */ (config?.colors) : null
});
// The type colors of that palette (`appliedFeatureColors`: its colors with the
// drawing's own Default colors over them). Load keys the rule rows of its
// saved Results in them (`savedResultEdits`).
/**
 * @param {Readonly<Record<string, unknown>> | null | undefined} config
 * @param {SavedPaletteFields | null} resultUi As for `storedPalette`.
 * @returns {Readonly<Record<string, string>>}
 */
const storedFeatureColors = (config, resultUi) => {
  const { name, colors } = storedPalette(config, resultUi);
  return appliedFeatureColors({ paletteDefinitions: state.paletteDefinitions, appliedPaletteName: { value: name }, appliedPaletteColors: { value: colors } });
};
// The type colors a stored drawing may have written a reset rule in
// (`savedResetTypeColors`): the colors its Results were drawn with
// (`storedFeatureColors`), and those with the rows its palette held in the
// release that wrote such rules. Load reads a rule an older Reset fill color
// wrote by them (`savedSpecificRules`).
/**
 * @param {Readonly<Record<string, unknown>> | null | undefined} config
 * @param {SavedPaletteFields | null} resultUi As for `storedPalette`.
 * @returns {() => readonly Readonly<Record<string, string>>[]}
 */
const storedTypeColors = (config, resultUi) => () => savedResetTypeColors(
  storedFeatureColors(config, resultUi), storedPalette(config, resultUi).name
);

// The `ui` a stored Result set saved with its Results (`storedPalette`).
/** @param {{ ui?: unknown } | undefined} set @returns {SavedPaletteFields | null} */
const setResultUi = (set) => (set && isPlainObject(set.ui) ? /** @type {SavedPaletteFields} */ (set.ui) : null);
// One Result that draws no feature and no row of Python's: a drawing without Results (`savedDrawnResults`).
/** @type {SavedDrawnResults['renderedFeaturesByResult']} */
const NO_RESULT_FEATURES = Object.freeze([new Map()]);
/** @type {SavedDrawnResults['pythonRowsByResult']} */
const NO_RESULT_ROWS = Object.freeze([new Map()]);

/** @param {unknown} source */
const cloneStringMap = (source) => readStringMap(source).value;

// A drawing's group names as a Session saves them (`config.webEdits`, the
// History fallback's `orthogroupState`).
/** @param {DrawingState} drawing */
const buildGroupNamesData = (drawing) => {
  const names = GROUP_NAMES_SLICE.capture(drawing.slices.groupNames);
  return {
    orthogroupNameOverrides: cloneStringMap(names.orthogroupNameOverrides),
    orthogroupDescriptionOverrides: cloneStringMap(names.orthogroupDescriptionOverrides),
    orthogroupDormantOverrides: normalizeOrthogroupDormantOverrides(names.orthogroupDormantOverrides)
  };
};

/** @param {unknown} rules */
const normalizeFeatureVisibilityRulesForSession = (rules) => (
  Array.isArray(rules) ? rules.map((rule) => normalizeFeatureVisibilityRule(rule)) : []
);

// A Session before manual rules had their own field stored the editor's
// per-feature rows among the rules (`featureVisibilityRules`); its rows keyed
// by rendered ID join the other rendered-ID edits for migration.
/** @param {Record<string, unknown>} [features] A stored feature-edit draft. @returns {Record<string, unknown>} */
const splitLegacyFeatureVisibilityRules = (features = {}) => {
  if (Array.isArray(features.featureVisibilityManualRules) || !Array.isArray(features.featureVisibilityRules)) {
    return features;
  }
  const { manualRules, overrides } = splitLegacyVisibilityRules(features.featureVisibilityRules);
  return {
    ...features,
    featureVisibilityManualRules: manualRules,
    featureVisibilityOverrides: { ...overrides, ...(features.featureVisibilityOverrides || {}) }
  };
};

// The identity-keyed per-feature edit draft: the rows a request accepts
// (services/feature-placement.js); Load lists the others (`sliceFieldRepairs`).
/** @param {unknown} value */
const featureOverridesForState = (value) => featureDraftMap(
  canonicalFeatureOverrides(readFeatureOverrides(value).value)
);

/**
 * @param {UnvalidatedFields<'nucleotide_sequence' | 'amino_acid_sequence' | 'nucleotideSequence'
 *   | 'aminoAcidSequence'>} feature
 */
const sanitizeExtractedFeatureForSession = (feature) => {
  if (!feature || typeof feature !== 'object' || Array.isArray(feature)) return feature;
  const {
    nucleotide_sequence: _nucleotideSequence,
    amino_acid_sequence: _aminoAcidSequence,
    nucleotideSequence: _nucleotideSequenceAlias,
    aminoAcidSequence: _aminoAcidSequenceAlias,
    ...rest
  } = feature;
  return rest;
};

/** @param {unknown} features */
const sanitizeExtractedFeaturesForSession = (features) => {
  if (!Array.isArray(features)) return [];
  return features.map((feature) => sanitizeExtractedFeatureForSession(feature));
};


/**
 * @param {DrawingState} drawing
 * @param {unknown} rules
 */
const replaceQualifierPriorityRules = (drawing, rules) => {
  LABEL_TABLES_SLICE.install(drawing.slices.labelTables, { manualPriorityRules: readQualifierPriorityRules(rules).value });
};

/**
 * One row of `adv.multi_record_positions`: a record selector and its 1-based row on the Multi-Record Canvas.
 * `applyConfigData` writes the checked rows.
 * @typedef {{ selector: string, row: number }} MultiRecordPosition
 */

/**
 * @param {Record<string, any> | null | undefined} invocation
 * @returns {boolean}
 */
const isCliInvocationSessionExportable = (invocation) => {
  if (!invocation || typeof invocation !== 'object') return false;
  if (invocation.sessionExportable === false) return false;
  const bindings = Array.isArray(invocation.fileBindings) ? invocation.fileBindings : [];
  return bindings.every((binding) => String(binding?.slot || '').startsWith('files.'));
};

/** @param {unknown} name */
const makeSafeFilename = (name) => {
  const cleaned = String(name || '')
    .replace(/[^\w.-]+/g, '_')
    .replace(/^_+|_+$/g, '');
  return cleaned || 'gbdraw_session';
};

// A Session is one `.gbdraw` file (receipt session.file-container): `<title>.gbdraw`, or `gbdraw_session.gbdraw`.
/** @param {unknown} title */
const buildSessionFilename = (title) => {
  const base = String(title || '').trim();
  return `${base ? makeSafeFilename(base) : 'gbdraw_session'}.gbdraw`;
};

/**
 * The Session file of `document`, whose `resources` are the checked
 * descriptors of its inputs: the one writer of a Session file (Save Session,
 * and the exact replay Session of the reproducibility files, OV-2695). It
 * stores each resource's `SessionContainerResource` with the size of what the
 * file stores for it (`storedResourceBytes`: a gzip input as it is) and
 * streams those bytes from its copy into the container, each written entry
 * waiting in a temporary copy (`keepSaveData`).
 * @param {Record<string, unknown> & { resources: Readonly<Record<string, RawSessionResourceDescriptor>> }} document
 */
export const writeSessionDocumentFile = (document) => {
  const stored = Object.fromEntries(Object.entries(document.resources).map(([id, descriptor]) => [id, storedResourceBytes(descriptor)]));
  const resources = Object.fromEntries(Object.entries(document.resources).map(([id, descriptor]) => [id, { ...descriptor, size: stored[id].size }]));
  return writeSessionFile(
    { ...document, resources: sessionContainerResources(resources) },
    { readResource: async (resourceId) => stored[resourceId].open(), keep: inputCopiesAvailable() ? keepSaveData : null }
  );
};

// Load reads a stored configuration's older Linear visibility (every caller is a Load path).
/** @template T @param {T} configData @returns {T} */
const withCurrentLinearLabelVisibility = (configData) => {
  if (!isPlainObject(configData) || !isPlainObject(configData.adv)) return configData;
  // The cast: the same draft with its `adv` read again.
  return /** @type {T} */ ({
    ...configData,
    adv: migrateLegacyLinearLabelVisibility(configData.adv, { load: true })
  });
};

/**
 * @param {Record<string, any>} [configData] The stored active configuration.
 * @returns {Record<string, any>}
 */
const migrateImportedCircularTrackSlots = (configData = {}) => {
  const adv = configData && typeof configData === 'object' ? configData.adv : null;
  if (!adv || typeof adv !== 'object' || Array.isArray(adv)) return configData;
  // Only schema-3 slots migrate: the stack's reader reads any other stack in
  // the current schema and lists what it cannot use (OV-758).
  if (!Array.isArray(adv.circular_track_slots)
    || adv.circular_track_slots_schema_version !== LEGACY_CIRCULAR_TRACK_SLOT_SCHEMA_VERSION) return configData;

  const defaultNt = adv.nt || 'GC';
  const preset = configData.form?.track_type || 'tuckin';
  return {
    ...configData,
    adv: {
      ...adv,
      circular_track_slots_schema_version: CIRCULAR_TRACK_SLOT_SCHEMA_VERSION,
      circular_track_slots: adv.circular_track_slots.map((/** @type {string | TrackSlotRow} */ slot, /** @type {number} */ index) => (
        typeof slot === 'string'
          ? parseCircularTrackSlotSpec(
              migrateLegacyCircularTrackSlotSpec(slot),
              index,
              defaultNt,
              preset
            )
          : migrateLegacyCircularTrackSlot(slot)
      ))
    }
  };
};

const migratePersistedWebOptionValues = (configData = {}) => {
  if (!configData || typeof configData !== 'object' || Array.isArray(configData)) {
    return configData;
  }
  // The older option values (`spreadout`, `on_feature`, `sqrt`) are read as
  // their current names by the reader table, at every version.
  return withCurrentLinearLabelVisibility(migratePersistedWebStateFieldNames(configData));
};

/**
 * @param {Record<string, any>} [configData] The stored active configuration.
 * @param {number | null} [sourceSessionVersion]
 * @returns {Record<string, any>}
 */
const migrateImportedLinearTrackSlots = (configData = {}, sourceSessionVersion = null) => {
  const adv = configData && typeof configData === 'object' ? configData.adv : null;
  if (!adv || typeof adv !== 'object' || Array.isArray(adv)) return configData;
  // A stack of another kind or schema is not migrated: its reader reads it in
  // the current schema and lists what it cannot use (OV-758).
  if (!Array.isArray(adv.linear_track_slots)) return configData;
  const storedSchemaVersion = adv.linear_track_slots_schema_version;
  const sessionUsesLegacySemantics = (
    Number.isInteger(sourceSessionVersion) &&
    // Number.isInteger above is false for null, so the version is a number here.
    /** @type {number} */ (sourceSessionVersion) <= LEGACY_LINEAR_TRACK_SLOT_SESSION_VERSION
  );
  const sourceSchemaVersion = sessionUsesLegacySemantics
    ? LEGACY_LINEAR_TRACK_SLOT_SCHEMA_VERSION
    : storedSchemaVersion;
  if (![LEGACY_LINEAR_TRACK_SLOT_SCHEMA_VERSION, LINEAR_TRACK_SLOT_SCHEMA_VERSION].includes(sourceSchemaVersion)) return configData;

  return {
    ...configData,
    adv: {
      ...adv,
      linear_track_slots_schema_version: LINEAR_TRACK_SLOT_SCHEMA_VERSION,
      linear_track_slots: migrateLinearTrackSlotsToCurrentSchema(
        adv.linear_track_slots,
        sourceSchemaVersion
      )
    }
  };
};

/** @param {unknown} value */
const hasStoredLayoutValue = (value) => typeof value === 'string' && value.trim() !== '';

/**
 * @template T
 * @param {T[] | null | undefined} value An app-written list (a state value).
 * @returns {T[]}
 */
const cloneJsonArray = (value) => {
  if (!Array.isArray(value)) return [];
  return cloneJsonValue(value, []);
};

/**
 * @param {unknown} value
 * @returns {Record<string, unknown>} A copy of a plain object, or an empty one.
 */
const cloneJsonObject = (value) => {
  if (!isPlainObject(value)) return {};
  return cloneJsonValue(value, {});
};

/** @type {string | null} */
let lastSessionFilename = null;
/**
 * The CLI options a Session's request was written with, kept for Save: Load
 * reads them as provenance (`SESSION_TOP_LEVEL_AUTHORITY.cliOptions`).
 * @typedef {Readonly<Record<string, unknown>>} SessionCliOptions
 */
/** @param {unknown} value @returns {SessionCliOptions | null} */
const cliOptionsOf = (value) => (isPlainObject(value) ? cloneJsonData(value) : null);
// Each drawing's CLI options (B2-D9: they go with the request's drawing), keyed by the drawing Load made: a new
// drawing that takes a deleted drawing's ID has none, and a Load's rollback puts back drawings that keep theirs (OV-3510).
/** @type {WeakMap<DrawingState, SessionCliOptions>} */
const preservedCliOptions = new WeakMap();
/**
 * The legacy configuration Load replaced `drawing` with its same-ID `copy` (`commitDrawingCopy`): the copy keeps the
 * drawing's CLI options, since the configuration changes its draft, not the committed request they were written with.
 * One of the followers of that replacement (`followDrawingCopy` of the Load rollback port).
 * @param {DrawingState} drawing @param {DrawingState} copy
 */
export const followDrawingCopyCliOptions = (drawing, copy) => {
  if (preservedCliOptions.has(drawing)) preservedCliOptions.set(copy, /** @type {SessionCliOptions} */ (preservedCliOptions.get(drawing)));
};
// The variable keeps its earlier type: `applyResultsData` passes the request's
// `diagramOptions.selectedFeaturesSet` on as feature types without a check,
// which the true type refuses (stage 1d).
/** @type {Record<string, any> | null} */
let committedCanonicalSession = null;
// The conservation hash pairs the committed request names (D-15-124), set
// with it: Generate's from its ring keys, Load's from the entries the file
// wrote into the request's drawing; Save reads them. They travel with the
// request (`canonicalRenderArtifactOwner`, the slots and History).
/** @type {ConservationPairs} */
let committedConservationPairs = NO_CONSERVATION_PAIRS;
// Counts replacements of the committed Session, so a computed that reads the
// committed request follows Generate, Load, a History restore, and a mode switch.
const committedCanonicalRevision = ref(0);
/**
 * @param {Record<string, any> | null} next
 * @param {ConservationPairs} conservationPairs The conservation hash pairs `next` names.
 */
const setCommittedCanonicalSession = (next, conservationPairs) => {
  committedCanonicalSession = next;
  committedConservationPairs = next ? conservationPairs : NO_CONSERVATION_PAIRS;
  committedCanonicalRevision.value += 1;
};
// OV-484: the track settings a Session without a request (a Session 27 to 30)
// was saved with, which stand in for the request that drew its Result (they are
// the saved draft). Load is the one writer, and only a Load replaces or
// clears the record; it is read while the Result's mode has no committed
// request, so Generate, a History step and a mode switch leave it as it is.
/** @type {LoadedTrackSettings | null} */
let loadedTrackSettings = null;
/** @type {ReturnType<typeof adoptCurrentSessionResources> | null} */
let activeSessionResourceTable = null;
// The protein identity manifests a current Session's Load adopted after its
// preflight validated them: Save and the import snapshot keep them as they
// are, and copy any other (each drawing holds its own, D-197).
/** @type {WeakSet<object>} */
const adoptedProteinIdentityManifests = new WeakSet();
/** @param {ProteinIdentityManifest} manifest @returns {ProteinIdentityManifest} */
const keptProteinIdentityManifest = (manifest) => {
  const raw = toRaw(manifest);
  return adoptedProteinIdentityManifests.has(raw) ? raw : cloneJsonData(raw);
};
// Current-session preflight receipts: each adopted cache value with the exact
// manifests that already validated its protein references and raw text, those
// of the drawings whose saved list holds it (each drawing's own, D-197, OV-3273).
/** @type {WeakMap<object, Set<unknown>>} */
const adoptedLosatCacheValues = new WeakMap();
/** @param {object} value An adopted cache value. @param {unknown} manifest The manifest its drawing's preflight validated it with. */
const markValidatedWith = (value, manifest) => {
  const manifests = adoptedLosatCacheValues.get(value) ?? new Set();
  manifests.add(toRaw(manifest));
  adoptedLosatCacheValues.set(value, manifests);
};

/** @param {{ renderRequest?: unknown, resources?: unknown, webFiles?: unknown } | null | undefined} canonical */
const cloneCanonicalSession = (canonical) => {
  if (
    !canonical
    || !isPlainObject(canonical.renderRequest)
    || !isPlainObject(canonical.resources)
  ) return null;
  return {
    renderRequest: cloneJsonData(canonical.renderRequest),
    resources: cloneJsonData(canonical.resources),
    webFiles: isPlainObject(canonical.webFiles)
      ? cloneJsonData(canonical.webFiles)
      : {}
  };
};

/**
 * @param {{ readonly slices: { readonly settings: SettingsSlice } }} drawing
 * @param {unknown} source A plan, unvalidated.
 */
const installComparisonPlan = (drawing, source) => SETTINGS_SLICE.install(drawing.slices.settings, {
  linearComparisonPlan: normalizeLinearComparisonPlan(source)
});

/** @param {unknown} plan */
const serializeLinearComparisonPlan = (plan) => {
  const normalized = normalizeLinearComparisonPlan(plan);
  return {
    mode: normalized.mode,
    defaultSource: normalized.defaultSource,
    edges: normalized.edges.map((edge) => ({
      id: edge.id,
      queryUid: edge.queryUid,
      subjectUid: edge.subjectUid,
      included: edge.included,
      fileActive: edge.fileActive,
      losatFilenameActive: edge.losatFilenameActive,
      source: edge.source,
      losatFilename: edge.losatFilename,
      // Written only when a window pair has a typed name, so a plan without one saves as before (OV-2742).
      ...windowLosatFilenamesField({ ...windowLosatFilenamesOf(edge) })
    }))
  };
};

/**
 * A drawing's LOSAT settings as a Session holds them: the Pairwise match extent is written only when it is not the
 * default, so a Session of a whole-CDS drawing keeps its bytes (an absent extent reads as the default).
 * @param {DrawingState['losat']} losat
 */
const sessionLosatSettings = (losat) => {
  const { matchExtent, ...blastp } = losat.blastp;
  return cloneJsonData({
    ...losat,
    blastp: matchExtent === DEFAULT_PROTEIN_BLASTP_MATCH_EXTENT ? blastp : { ...blastp, matchExtent }
  });
};

// A drawing's settings as its Session 46 slice `config` holds them: the
// registry rows of `config` (mode-scoped-settings.generated.js) and nothing
// else. App-level settings (LOSAT execution, Instant Preview, the rich popup)
// and the Session's CLI provenance are saved outside the slices.
/** @param {DrawingState} drawing */
export const buildConfigData = (drawing) => ({
  form: drawing.form,
  adv: {
    ...drawing.adv,
    feature_overlap_tolerance_bp: draftFeatureOverlapTolerance(drawing.adv),
    feature_shapes: {
      repeat_region: defaultFeatureRendering('repeat_region'),
      ...normalizeFeatureRenderingMap(drawing.adv.feature_shapes || {})
    }
  },
  losat: sessionLosatSettings(drawing.losat),
  colors: PALETTE_SLICE.capture(drawing.slices.palette).currentColors,
  palette: drawing.selectedPalette.value,
  rules: COLOR_RULES_SLICE.capture(drawing.slices.colorRules).manualSpecificRules,
  qualifierPriorityRules: readQualifierPriorityRules(drawing.manualPriorityRules).value,
  filterMode: drawing.filterMode.value,
  whitelist: LABEL_TABLES_SLICE.capture(drawing.slices.labelTables).manualWhitelist,
  blacklistText: drawing.manualBlacklist.value,
  fileImports: cloneJsonData(drawing.fileImports),
  losatProgram: drawing.losatProgram.value,
  circularConservation: drawing.circularConservation,
  annotationSets: normalizeAnnotationSets(ANNOTATION_SETS_SLICE.capture(drawing.slices.annotationSets).annotationSets),
  recordDisplayDrafts: cloneJsonData(drawing.recordDisplayDrafts),
  // Written only when a record is OFF: a Session with every record ON keeps its bytes (omission = all ON).
  ...(drawing.recordsOff?.length ? { recordsOff: [...drawing.recordsOff] } : {}),
  featurePlacementOverrides: FEATURE_EDITS_SLICE.capture(drawing.slices.featureEdits).featurePlacementOverrides,
  linearRecordLayout: {
    enabled: Boolean(drawing.linearRecordLayoutEnabled.value),
    recordGap: draftLinearRecordGap(drawing.linearRecordGap.value),
    // The rows as Load reads them (one reader; a row state holds is valid).
    rows: readLinearRecordRows(drawing.linearRecordRows).value
  },
  linearComparisonPlan: serializeLinearComparisonPlan(drawing.linearComparisonPlan),
  importedComparisonResolution: serializeImportedComparisonResolution(
    drawing.importedComparisonIntent
  ),
  unmanagedConfigOverrides: cloneJsonData(drawing.unmanagedConfigOverrides || {}),
  webEdits: buildGroupNamesData(drawing)
});

/**
 * A drawing's settings as a History step captures them: its Session slice `config` (`buildConfigData`) and the
 * records its File cards name of their files while their read has not placed them (`recordsNamed`), which no Session
 * holds. `applyConfigData` reads both back, so an Undo returns `recordsOff` and the named records as one value (R11).
 * @param {DrawingState} drawing
 */
export const captureConfigData = (drawing) => ({
  ...buildConfigData(drawing),
  ...(drawing.recordsNamed.length ? { recordsNamed: cloneJsonData(drawing.recordsNamed) } : {})
});

const defaultEditorStateData = () => ({
  legend: {
    entries: [],
    deletedEntries: [],
    dormantEntries: [],
    originalOrder: [],
    originalColors: {},
    colorOverrides: {},
    strokeOverrides: {},
    addedCaptions: []
  },
  featureStrokes: {
    overrides: {}
  },
  originalSvgStroke: {
    color: null,
    width: null
  },
  featureCatalog: null
});

// State, History, and Session rollback hold the Generate-owned catalog by
// reference; only an admitted catalog may enter state. Vue proxies obscure the
// identity that admission records.
/**
 * @param {unknown} catalog A catalog in state, or one a saved draft or snapshot holds.
 * @returns {FeatureCatalog | null}
 */
const admittedFeatureCatalog = (catalog) => {
  const rawCatalog = toRaw(catalog);
  return isAdoptedFeatureCatalog(rawCatalog) ? rawCatalog : null;
};

/**
 * The shown Result's editor artifacts, the project part of an editor state.
 * @typedef {Pick<EditorStateData, 'originalSvgStroke' | 'alignmentResetReceipt' | 'featureCatalog'>
 *   & { legend: ShownSetLegend }} EditorArtifactData
 */
// The shown Result's editor artifacts as `applyEditorArtifactData` reads
// them: the project part of `buildEditorStateData`. The catalog stays by
// reference (R11).
/** @returns {EditorArtifactData} */
const editorArtifactData = () => ({
  legend: {
    originalOrder: cloneJsonArray(state.originalLegendOrder.value),
    originalColors: cloneStringMap(state.originalLegendColors.value)
  },
  originalSvgStroke: {
    color: state.originalSvgStroke.value?.color ?? null,
    width: state.originalSvgStroke.value?.width ?? null
  },
  alignmentResetReceipt: cloneJsonValue(state.similarityAlignmentResetReceipt?.value, null),
  featureCatalog: admittedFeatureCatalog(state.featureCatalog?.value)
});

/** @param {DrawingState} drawing @returns {EditorStateData} */
export const buildEditorStateData = (drawing) => {
  const paint = captureLegendPaint(drawing.slices.paint);
  const artifact = editorArtifactData();
  return {
    legend: {
      entries: paint.legendEntries,
      orderEdited: paint.legendOrderEdited,
      deletedEntries: paint.deletedLegendEntries,
      dormantEntries: paint.dormantLegendEntries,
      ...artifact.legend,
      colorOverrides: paint.legendColorOverrides,
      strokeOverrides: paint.legendStrokeOverrides,
      addedCaptions: paint.addedLegendCaptions.map((caption) => String(caption || '').trim()).filter(Boolean)
    },
    featureStrokes: {
      overrides: paint.featureStrokeOverrides
    },
    originalSvgStroke: artifact.originalSvgStroke,
    alignmentResetReceipt: artifact.alignmentResetReceipt,
    featureCatalog: artifact.featureCatalog
  };
};

/**
 * The losses of a stroke override map read at `at` (a dropped entry is
 * counted, and a count names no value).
 * @param {StrokeOverrideLosses} losses
 * @param {string} at
 * @returns {SettingLoss[]}
 */
const strokeOverrideLosses = ({ leaves, dropped }, at) => [
  ...leaves.map((leaf) => ({ ...leaf, at: `${at}.${leaf.at}` })),
  ...(dropped ? [{ at, stored: null, used: {}, dropped }] : [])
];
/**
 * The rows of the Legend edits Load could not read (TB9) of the Legend stored
 * at `path`: the color edits dropped (one row per caption) and the stroke
 * edits' losses.
 * @param {LegendEditsUnread} unread
 * @param {string} path
 * @returns {LoadRepair[]}
 */
const legendEditRepairs = ({ colors, strokes }, path) => [
  ...notedLossRepairs(strokeOverrideLosses(strokes, 'strokeOverrides'), path),
  ...[...new Set(colors)].map((caption) => loadRepair({
    code: 'legend-color-dropped', path: `${path}.colorOverrides`, effect: 'dropped', label: caption
  }))
];

/**
 * @param {unknown} [editorState] A stored editor state; one that is no object is read as none.
 * @param {{ featureCatalog?: unknown, repairs?: LoadRepair[] | null, path?: string, sessionVersion?: number }} [options]
 *   `repairs` collects what Load cannot restore of the editor state stored at `path`; `sessionVersion`: the
 *   version of the Session it was read from.
 */
export const normalizeEditorStateData = (editorState = {}, {
  featureCatalog = undefined, repairs = null, path = 'editorState', sessionVersion = SESSION_VERSION
} = {}) => {
  const defaults = defaultEditorStateData();
  const source = isPlainObject(editorState) ? editorState : {};
  const legend = isPlainObject(source.legend) ? source.legend : {};
  const featureStrokes = isPlainObject(source.featureStrokes) ? source.featureStrokes : {};
  const originalSvgStroke = isPlainObject(source.originalSvgStroke) ? source.originalSvgStroke : {};
  // What Load cannot read of the edits is listed when `repairs` is given (TB9);
  // an edit that holds nothing (an empty override) is no row.
  /** @type {SettingLoss[] | null} */
  const losses = repairs ? [] : null;
  /** @type {LegendEditsUnread | null} The Legend's color edits and the stroke edits of both stores. */
  const unreadEdits = repairs ? { colors: [], strokes: { leaves: [], dropped: 0 } } : null;
  const droppedColors = unreadEdits?.colors ?? null;
  /**
   * A map of edits that is no object is read as none; an empty value ('',
   * null, [] or {}) holds no edit, so it loses nothing (E-OD36).
   * @param {unknown} map
   * @param {string} at
   */
  const noteNoMap = (map, at) => {
    if (!isUnsetValue(map) && !holdsNothing(map) && !isPlainObject(map)) losses?.push({ at, stored: map, used: {} });
  };
  // A Legend of another kind loses the Result's original Legend order and colors (R2-M5).
  noteNoMap(source.legend, 'legend');
  /**
   * @param {unknown} map
   * @param {string} at
   */
  const readColors = (map, at) => {
    noteNoMap(map, at);
    return normalizeLegendColorOverrides(map, droppedColors);
  };
  /**
   * @param {unknown} map
   * @param {string} at
   */
  const readStrokeOverrides = (map, at) => {
    noteNoMap(map, at);
    /** @type {StrokeOverrideLosses | null} */
    const strokeLosses = losses ? { leaves: [], dropped: 0 } : null;
    const read = normalizeStrokeOverrideMap(map, { requireOverride: true, losses: strokeLosses });
    if (losses && strokeLosses) losses.push(...strokeOverrideLosses(strokeLosses, at));
    return read;
  };
  /**
   * @template T
   * @param {unknown} stored
   * @param {string} field
   * @param {(value: unknown) => T | null} read
   * @param {T | null} fallback
   * @returns {T | null}
   */
  const readSvgStroke = (stored, field, read, fallback) => {
    if (!Object.hasOwn(originalSvgStroke, field)) return fallback;
    const value = read(stored);
    if (!isUnsetValue(stored) && value === null && !isNoStrokeColor(stored)) losses?.push({ at: `originalSvgStroke.${field}`, stored, used: null });
    return value;
  };
  if (!isPlainObject(source.originalSvgStroke) && !isUnsetValue(source.originalSvgStroke)) {
    losses?.push({ at: 'originalSvgStroke', stored: source.originalSvgStroke, used: defaults.originalSvgStroke });
  }
  // A saved inventory is Python's keys of the rows it drew; the entries read
  // the colors they own by it and by the color edits.
  const originalOrder = /** @type {PythonLegendKey[]} */ (readStoredLegendTexts(legend.originalOrder, 'legend.originalOrder', losses));
  const originalColors = readColors(legend.originalColors, 'legend.originalColors');
  const colorOverrides = readColors(legend.colorOverrides, 'legend.colorOverrides');
  // The listed, dormant and deleted rows (`readStoredLegendRows`).
  const { entries, dormantEntries, deletedEntries } = readStoredLegendRows(legend, {
    repairs, path: `${path}.legend`, captionRows: holdsCaptionLegendRows({ format: 'gbdraw-session', version: sessionVersion }),
    inventory: new Set(originalOrder), overrides: colorOverrides
  });
  // Whether the user put the rows in an order of their own (Session 51); a
  // Session without it (null) has it derived from its rows at Load
  // (`savedResultEdits`, `readStoredDrawingDraft`).
  /** @type {boolean | null} */
  const orderEdited = typeof legend.orderEdited === 'boolean' ? legend.orderEdited : null;
  if (orderEdited === null && !isUnsetValue(legend.orderEdited)) losses?.push({ at: 'legend.orderEdited', stored: legend.orderEdited, used: null });

  const read = {
    legend: {
      entries,
      orderEdited,
      deletedEntries,
      dormantEntries,
      originalOrder,
      originalColors,
      colorOverrides,
      strokeOverrides: readStrokeOverrides(legend.strokeOverrides, 'legend.strokeOverrides'),
      addedCaptions: readStoredLegendTexts(legend.addedCaptions, 'legend.addedCaptions', losses)
    },
    featureStrokes: {
      overrides: readStrokeOverrides(featureStrokes.overrides, 'featureStrokes.overrides')
    },
    originalSvgStroke: {
      color: readSvgStroke(originalSvgStroke.color, 'color', normalizeOptionalHexColor, defaults.originalSvgStroke.color),
      width: readSvgStroke(originalSvgStroke.width, 'width', normalizeStrokeWidth, defaults.originalSvgStroke.width)
    },
    alignmentResetReceipt: cloneJsonValue(source.alignmentResetReceipt, null),
    featureCatalog: admittedFeatureCatalog(
      featureCatalog !== undefined ? featureCatalog : source.featureCatalog
    )
  };
  if (repairs && losses && unreadEdits) repairs.push(...notedLossRepairs(losses, path), ...legendEditRepairs(unreadEdits, `${path}.legend`));
  return read;
};

/**
 * @param {Record<string, unknown>} target
 * @param {Record<string, unknown> | null | undefined} source
 */
const replacePlainObject = (target, source) => {
  Object.keys(target).forEach((key) => delete target[key]);
  Object.entries(source || {}).forEach(([key, value]) => {
    target[key] = value;
  });
};

/**
 * A check of saved configuration values by the Worker's Python (`validate_web_config_overrides_json`).
 * `source` says which values: an editor draft's overrides, or a stored request's `config` and
 * `configOverrides`. The port resolves to the Worker's reply, whose values are checked here.
 * @typedef {{ mode: DiagramMode, config: unknown, configOverrides: unknown, managedPaths: readonly string[],
 *   source: 'draft' | 'storedRequest' }} ConfigCheckRequest
 * @typedef {{ result?: { error?: unknown, overrides?: unknown, canonical?: unknown } } | null | undefined} ConfigCheckReply
 *   `canonical`: each GUI-managed path of the checked overrides as Python reads it.
 * @typedef {(request: ConfigCheckRequest) => ConfigCheckReply | Promise<ConfigCheckReply>} ConfigCheckPort
 */
/** @type {ConfigCheckPort | null} */
let unmanagedConfigOverrideValidator = null;
// The overrides the validator accepted, by the JSON of its whole request: its
// reply is a function of that request, so Load and every Save ask once per
// distinct request. A refusal or a failed call is not kept; the entries are
// bounded and belong to the port that answered them.
const ACCEPTED_CONFIG_CHECKS_LIMIT = 16;
/** @type {Map<string, Record<string, unknown>>} */
const acceptedConfigChecks = new Map();

/** @param {typeof unmanagedConfigOverrideValidator} validator */
export const setUnmanagedConfigOverrideValidator = (validator) => {
  unmanagedConfigOverrideValidator = typeof validator === 'function'
    ? validator
    : null;
  acceptedConfigChecks.clear();
};

/**
 * @typedef {{ mode: DiagramMode, config?: unknown, configOverrides?: unknown, source: ConfigCheckRequest['source'] }} UnmanagedOverrideCheck
 *   `mode`: a slice's mode, or the mode of a Session's projection (the projection refuses another value; a
 *   settings-only Session's is checked with its draft). `config` and `configOverrides` are saved values,
 *   unvalidated: the validator service checks them.
 */
/**
 * The overrides the validator service accepts, or its refusal.
 * @param {UnmanagedOverrideCheck} options
 * @returns {Promise<{ overrides: Record<string, unknown> } | { refusal: Error }>}
 */
const checkUnmanagedConfigOverrides = async ({
  mode,
  config = null,
  configOverrides = {},
  source
}) => {
  const managedPaths = managedConfigOverridePathsForMode(mode);
  const overrides = isPlainObject(configOverrides)
    ? cloneJsonData(configOverrides)
    : configOverrides;
  const overridePaths = isPlainObject(overrides) ? Object.keys(overrides) : [];
  if (
    config === null
    && overridePaths.length === 0
  ) {
    return { overrides: {} };
  }
  if (
    config === null
    && source !== 'draft'
    && overridePaths.every((path) => managedPaths.includes(path))
  ) {
    return { overrides: {} };
  }
  if (!unmanagedConfigOverrideValidator) {
    throw new Error('Configuration validation service is unavailable.');
  }
  /** @type {ConfigCheckRequest} */
  const request = { mode, config, configOverrides: overrides, managedPaths, source };
  const requestKey = JSON.stringify(request);
  const accepted = acceptedConfigChecks.get(requestKey);
  if (accepted) return { overrides: cloneJsonData(accepted) };
  const validator = unmanagedConfigOverrideValidator;
  const result = await validator(request);
  if (result?.result?.error && typeof result.result.error === 'object') {
    return { refusal: Object.assign(new Error('Configuration validation failed.'), result.result.error) };
  }
  if (typeof result?.result?.error === 'string' && result.result.error.trim()) {
    return { refusal: new Error(result.result.error.trim()) };
  }
  const preserved = result?.result?.overrides;
  if (!isPlainObject(preserved)) {
    throw new Error('Configuration validation returned an invalid preserved-settings result.');
  }
  // The cast: `isPlainObject(preserved)` above (this module's predicate is no type guard).
  const kept = cloneJsonData(/** @type {Record<string, unknown>} */ (preserved));
  if (validator === unmanagedConfigOverrideValidator) {
    acceptedConfigChecks.delete(requestKey);
    acceptedConfigChecks.set(requestKey, kept);
    if (acceptedConfigChecks.size > ACCEPTED_CONFIG_CHECKS_LIMIT) {
      acceptedConfigChecks.delete(/** @type {string} */ (acceptedConfigChecks.keys().next().value));
    }
  }
  return { overrides: cloneJsonData(kept) };
};

/**
 * Save and a request: the overrides the validator accepts, else its refusal is thrown.
 * @param {UnmanagedOverrideCheck} options
 * @returns {Promise<Record<string, unknown>>} The overrides the check preserved.
 */
const validateUnmanagedConfigOverrides = async (options) => {
  const checked = await checkUnmanagedConfigOverrides(options);
  if ('refusal' in checked) throw checked.refusal;
  return checked.overrides;
};

/**
 * Load: a stored draft's overrides the validator accepts. When it refuses
 * them, each path is checked alone, and a refused one is dropped with a
 * dialog row (OV-764). A value that is no object is the settings' reader's
 * (`readPlainObject`, listed).
 * @param {UnmanagedOverrideCheck} options
 * @param {string} path Where the overrides are in the file.
 * @param {LoadRepair[]} repairs Written.
 * @returns {Promise<unknown>}
 */
const readStoredUnmanagedConfigOverrides = async (options, path, repairs) => {
  if (!isPlainObject(options.configOverrides)) return options.configOverrides;
  const checked = await checkUnmanagedConfigOverrides(options);
  if (!('refusal' in checked)) return checked.overrides;
  /** @type {Record<string, unknown>} */
  const kept = {};
  for (const [key, value] of Object.entries(/** @type {Record<string, unknown>} */ (options.configOverrides))) {
    const one = await checkUnmanagedConfigOverrides({ ...options, configOverrides: { [key]: value } });
    if ('refusal' in one) repairs.push(loadRepair({ code: 'setting-replaced', path: `${path}["${key}"]`, effect: 'dropped' }));
    else kept[key] = value;
  }
  return validateUnmanagedConfigOverrides({ ...options, configOverrides: kept });
};

/**
 * A config leaf Load asks Python to read when the form cannot hold it as stored: the form's reader, the mode whose
 * configuration check reads it (a shared leaf reads the same in both), where a stored request's full config holds
 * it, and whether a draft's preserved overrides can hold it (a leaf the GUI managed only later).
 * @typedef {object} StoredLeafRow
 * @property {string} path
 * @property {'circular' | 'linear'} mode
 * @property {(raw: unknown) => { lost: boolean }} read
 * @property {readonly string[]} configKeys
 * @property {boolean} preserved
 */
/** @type {readonly StoredLeafRow[]} */
const STORED_LEAF_ROWS = Object.freeze([
  { path: LINEAR_WRAP_LENGTH_PATH, mode: 'linear', read: (raw) => wrapFormValue(raw), configKeys: ['canvas', 'linear', 'wrap_length'], preserved: true },
  { path: FIGURE_WIDTH_PATH, mode: 'linear', read: (raw) => figureLengthFormValue('width', raw), configKeys: ['canvas', 'figure_width'], preserved: false },
  { path: FIGURE_HEIGHT_PATH, mode: 'linear', read: (raw) => figureLengthFormValue('height', raw), configKeys: ['canvas', 'figure_height'], preserved: false }
]);

/**
 * The leaves a Session stores where Load's readers read them (each stored request's override leaf and full config,
 * each draft's preserved override) that their form cannot hold as stored, each once.
 * @param {unknown} data The Session as `readSessionImportParts` reads it (unvalidated).
 * @returns {{ row: StoredLeafRow, value: unknown }[]}
 */
const unreadStoredLeaves = (data) => {
  /** @type {Map<string, { row: StoredLeafRow, value: unknown }>} */
  const found = new Map();
  /** @param {StoredLeafRow} row @param {unknown} holder @param {readonly string[]} keys */
  const add = (row, holder, keys) => {
    const value = keys.reduce((/** @type {unknown} */ node, key) => (isPlainObject(node) ? node[key] : undefined), holder);
    if (row.read(value).lost) found.set(storedLeafKey(row.path, value), { row, value });
  };
  const document = /** @type {{ config?: unknown, modes?: Record<string, unknown>, drawings?: unknown }} */ (data);
  const drafts = [document.config, ...SLICE_MODES.map((mode) => (isPlainObject(document.modes) ? document.modes[mode] : undefined)),
    ...(Array.isArray(document.drawings) ? document.drawings : [])];
  for (const row of STORED_LEAF_ROWS) {
    for (const { set } of storedResultSets(/** @type {SessionChecked} */ (data))) {
      add(row, set, ['renderRequest', 'diagramOptions', 'configOverrides', row.path]);
      add(row, set, ['renderRequest', 'diagramOptions', 'config', ...row.configKeys]);
    }
    if (!row.preserved) continue;
    for (const draft of drafts) add(row, draft, [...(draft === document.config ? [] : ['config']), 'unmanagedConfigOverrides', row.path]);
  }
  return [...found.values()];
};

/**
 * Python's readings of the stored leaves the form cannot hold as stored (D-36): Load asks the Worker's
 * configuration check, which reads each with the config model's validator, before its readers run. A value the
 * check refuses has no reading, and its reader drops it with a row.
 * @param {unknown} data The Session as `readSessionImportParts` reads it (unvalidated).
 * @returns {Promise<Map<string, unknown>>} Load adds the places of stored record IDs (`readStoredRecordIdReadings`).
 */
const readStoredLeaves = async (data) => {
  const leaves = unreadStoredLeaves(data);
  const validator = unmanagedConfigOverrideValidator;
  /** @type {Map<string, unknown>} */
  const readings = new Map();
  if (leaves.length === 0 || !validator) return readings;
  for (const { row, value } of leaves) {
    const reply = await validator({
      mode: row.mode, config: null, configOverrides: { [row.path]: value },
      managedPaths: managedConfigOverridePathsForMode(row.mode), source: 'storedRequest'
    });
    const canonical = reply?.result?.error === undefined && isPlainObject(reply?.result?.canonical)
      ? /** @type {Record<string, unknown>} */ (reply.result.canonical)[row.path] : undefined;
    if (canonical !== undefined && !row.read(canonical).lost) readings.set(storedLeafKey(row.path, value), canonical);
  }
  return readings;
};

/**
 * Adds to `readings` the place in its file of each stored record ID that a record text reads as a `#N` (OV-3311)
 * and the record ID of each record a Linear Record Order token names by an ID the request does not hold (OV-3473),
 * read through `table`, the resources Load adopted, so a card's own read of the file is this one; `repairs` lists
 * each record ID Load could not place, which keeps its text.
 * @param {SessionInput | Session51} data The Session Load reads, or the document of a stored drawing.
 * @param {ReturnType<typeof adoptCurrentSessionResources>} table
 * @param {Map<string, unknown>} readings `readStoredLeaves`'s.
 * @param {LoadRepair[]} repairs
 */
const readStoredRecordIdReadings = async (data, table, readings, repairs) => {
  const { places, unresolved } = await readStoredRecordIdPlaces(
    storedResultSets(data).map(({ at, set }) => ({ at, renderRequest: set.renderRequest })),
    (resourceId) => createSessionResourceFileView(table, resourceId));
  places.forEach((place, key) => readings.set(key, place));
  const tokenRecordIds = await readStoredTokenRecordIds(
    storedResultSets(data).map(({ at, set }) => ({ at, renderRequest: set.renderRequest })),
    (resourceId) => createSessionResourceFileView(table, resourceId), readings);
  tokenRecordIds.forEach((recordId, key) => readings.set(key, recordId));
  repairs.push(...unresolved.map(({ path, recordId }) => loadRepair({ code: 'record-id-unresolved', path, effect: 'changed', stored: recordId })));
};

/**
 * The resource table of one Load: adopted once for the resources object Load reads (`adoptCurrentSessionResources`),
 * so the record IDs read before the requests and the cards' own reads read each file once, through one table
 * (`readOncePerFile` keeps a read by the table's resource; OV-3313 review 3 L1).
 * @returns {(resources: unknown) => ReturnType<typeof adoptCurrentSessionResources>}
 */
const loadResourceTable = () => {
  /** @type {{ resources: unknown, table: ReturnType<typeof adoptCurrentSessionResources> } | null} */
  let adopted = null;
  return (resources) => {
    const table = adopted !== null && adopted.resources === resources
      ? adopted.table : adoptCurrentSessionResources(/** @type {Record<string, unknown>} */ (resources));
    adopted = { resources, table };
    return table;
  };
};

/**
 * The record IDs Record Order tokens name by ID, read from the Session's files before Load reads its requests
 * (`readStoredTokenRecordIds`), so the request reader refuses a token list the renderer refuses for those IDs
 * (`refusedRecordPlacement`, OV-3313 review 2 M1). The files are read through Load's one resource table
 * (`loadResourceTable`), adopted when a token needs a file. Load has read the resources before
 * (`readSessionDocument`): a descriptor it cannot read is dropped there and Load goes on, so the table holds each kept
 * one.
 * @param {SessionInput} data The Session Load reads.
 * @param {ReturnType<typeof loadResourceTable>} tableOf
 * @returns {Promise<Map<string, string | null>>}
 */
const readTokenRecordIdsBeforeRequests = async (data, tableOf) => readStoredTokenRecordIds(
  storedResultSets(data).map(({ at, set }) => ({ at, renderRequest: set.renderRequest })),
  (resourceId) => createSessionResourceFileView(tableOf(data.resources), resourceId));

// History's restore of an editor state it captured, installed as it is.
/** @param {DrawingState} drawing @param {EditorStateData} editorState */
export const applyEditorStateData = (drawing, editorState) => {
  applyEditorArtifactData(editorState);
  applyDrawingEditorData(drawing, editorState);
};

// The shown Result's editor artifacts: its alignment Reset receipt, generated
// Legend inventory and colors (`installShownSetLegend`, by the rule of a set
// without a Result), stroke defaults, and feature catalog. The caller has
// installed the Results.
/** @param {EditorArtifactData} normalized */
const applyEditorArtifactData = (normalized) => {
  if (state.similarityAlignmentResetReceipt) {
    state.similarityAlignmentResetReceipt.value = normalized.alignmentResetReceipt ?? null;
  }
  installShownSetLegend(state, normalized.legend);
  state.originalSvgStroke.value = normalized.originalSvgStroke;
  if (state.featureCatalog) {
    state.featureCatalog.value = admittedFeatureCatalog(normalized.featureCatalog);
  }
};

// The Legend and stroke edits of a drawing, already normalized.
/**
 * @param {DrawingState} drawing
 * @param {Record<string, any>} normalized The result of `normalizeEditorStateData`, or a captured editor state.
 */
const applyDrawingEditorData = (drawing, normalized) => {
  const { legend, featureStrokes } = normalized;
  PAINT_SLICE.install(drawing.slices.paint, {
    legendEntries: legend.entries,
    legendOrderEdited: legend.orderEdited === true,
    deletedLegendEntries: legend.deletedEntries,
    dormantLegendEntries: legend.dormantEntries,
    legendColorOverrides: legend.colorOverrides,
    legendStrokeOverrides: legend.strokeOverrides,
    addedLegendCaptions: legend.addedCaptions,
    featureStrokeOverrides: featureStrokes.overrides
  });
};

// ---- Session 46: one drawing's slice (`modes.<m>`, PD-OI-090) ----

// A drawing's complete Session 46 slice: every registry row, as Save writes
// it. `selectedFeatureRecordIdx` is the Features-list record of the drawing's
// shown Result (0 for a mode that is not shown).
/**
 * @param {DrawingState} drawing
 * @param {'circular' | 'linear'} mode
 * @param {{ selectedFeatureRecordIdx?: number }} [options]
 */
export const buildModeSliceData = (drawing, mode, { selectedFeatureRecordIdx = 0 } = {}) => {
  const { legend, featureStrokes } = buildEditorStateData(drawing);
  return {
    config: cloneJsonData(buildConfigData(drawing)),
    features: {
      featureOverrides: featureOverridesForState(FEATURE_EDITS_SLICE.capture(drawing.slices.featureEdits).featureOverrides),
      featureColorOverrides: captureFeatureFills(drawing.slices.paint),
      featureVisibilityManualRules: normalizeFeatureVisibilityRulesForSession(VISIBILITY_RULES_SLICE.capture(drawing.slices.visibilityRules).featureVisibilityManualRules),
      ...labelTextEditsData(drawing.slices.labelTables)
    },
    editorState: {
      legend: {
        entries: [...legend.entries, ...legend.dormantEntries.map((entry) => ({ ...entry, dormant: true }))],
        orderEdited: legend.orderEdited,
        deletedEntries: legend.deletedEntries,
        colorOverrides: legend.colorOverrides,
        strokeOverrides: legend.strokeOverrides,
        addedCaptions: legend.addedCaptions
      },
      featureStrokes
    },
    ui: {
      layoutPreferences: cloneJsonData(drawing.layoutPreferences[mode]),
      canvasPadding: CANVAS_SLICE.capture(drawing.slices.canvas).canvasPadding,
      ...queuedPaletteData(drawing.slices.palette),
      linearTypographyLinked: Boolean(drawing.linearTypographyLinked.value),
      selectedFeatureRecordIdx
    }
  };
};

/** @typedef {ReturnType<typeof buildModeSliceData>} ModeSliceData */
/**
 * A slice as Save writes it: `config.colors` may be left out (`savedModeSlice`).
 * @typedef {Omit<ModeSliceData, 'config'> & {
 *   config: Omit<ModeSliceData['config'], 'colors'> & { colors?: ModeSliceData['config']['colors'] }
 * }} SavedModeSlice
 */
/**
 * A drawing's slice as Save writes it: without `config.colors` when the
 * drawing changed none of its palette's colors (`buildPaletteColorOverrideRows`),
 * so Load gives it its palette's colors, as a later palette has them (OV-3257).
 * A drawing with a user color saves its whole table: a slice cannot mark its
 * colors as overrides, and a Load of a Session with a draft reads its colors
 * from the slice, not from its request's Default colors table.
 * @param {DrawingState} drawing
 * @param {ModeSliceData} slice
 * @returns {SavedModeSlice}
 */
const savedModeSlice = (drawing, slice) => {
  const paletteColors = paletteColorsFromDefinitions(drawing.selectedPalette.value);
  if (!paletteColors || buildPaletteColorOverrideRows({ colors: slice.config.colors, paletteColors }).length) return slice;
  const { colors: _paletteColors, ...config } = slice.config;
  return { ...slice, config };
};

const CONFIG_SLICE_ROWS = MODE_SCOPED_SETTINGS.rows.filter((/** @type {{ domain: string }} */ row) => (
  row.domain === 'config' || row.domain.startsWith('config.')
));
/**
 * The places (dotted, under `config`) of the registry fields a stored slice config holds that its Session's
 * version did not write yet (`since`; Python's `slice_containers`): a field no writer of that version wrote.
 * @param {unknown} sliceConfig
 * @param {number} sliceVersion
 * @returns {string[]}
 */
const unwrittenSliceFields = (sliceConfig, sliceVersion) => (isPlainObject(sliceConfig) ? CONFIG_SLICE_ROWS : [])
  .filter((/** @type {{ since: number }} */ row) => row.since > sliceVersion)
  .map((/** @type {{ domain: string, path: string }} */ row) => [row.domain.slice('config.'.length), row.path].filter(Boolean).join('.'))
  .filter((at) => {
    const parts = at.split('.');
    const container = parts.slice(0, -1).reduce((/** @type {unknown} */ value, part) => (isPlainObject(value) ? value[part] : undefined), sliceConfig);
    return isPlainObject(container) && Object.hasOwn(container, parts[parts.length - 1]);
  });
// A drawing's settings on Load (plan 4.1): the projection of its mode's
// committed request, then each registry row its slice holds. A slice may
// omit any row; the drawing's defaults fill what neither holds. The
// projection fills no row the other mode owns (`OTHER_MODE_OWN_FIELDS`, as
// Python's split gives it): a Circular request's Linear depth height is no
// Circular Depth series height (OV-2049).
/**
 * The projection of a drawing's committed request: the drawing's mode and the
 * projected config (not an object: none).
 * @typedef {Readonly<{ mode: DiagramMode, config: unknown }>} DrawingRequestProjection
 */
/**
 * @param {DrawingRequestProjection | null} projection Null: the drawing holds no request.
 * @param {Record<string, any> | null | undefined} sliceConfig
 * @param {SavedPaletteState} [saved] What the drawing's file says of its palette's rows (`savedPaletteRows`).
 * @returns {Record<string, any>}
 */
const overlayModeSliceConfig = (projection, sliceConfig, saved) => {
  /** @type {Record<string, any>} */
  const config = projection && isPlainObject(projection.config)
    ? /** @type {Record<string, any>} */ (withoutFieldsAt(cloneJsonData(projection.config), OTHER_MODE_OWN_FIELDS[projection.mode])) : {};
  const slice = isPlainObject(sliceConfig) ? sliceConfig : {};
  CONFIG_SLICE_ROWS.forEach((/** @type {{ domain: string, path: string }} */ row) => {
    const container = row.domain === 'config' ? slice : slice[row.domain.slice('config.'.length)];
    if (!isPlainObject(container) || !Object.hasOwn(container, row.path)) return;
    if (row.domain === 'config') {
      config[row.path] = cloneJsonData(container[row.path]);
    } else {
      const domain = row.domain.slice('config.'.length);
      config[domain] = { ...(isPlainObject(config[domain]) ? config[domain] : {}), [row.path]: cloneJsonData(container[row.path]) };
    }
  });
  if (Object.hasOwn(slice, 'colors')) delete config.colorsAreOverrides;
  if (isPlainObject(config.adv)) delete config.adv.losatProgram;
  if (saved && isPlainObject(config.colors)) config.colors = savedPaletteRows(config.palette, config.colors, saved);
  return config;
};

/**
 * What a stored drawing's file says of its palette's rows: its saved `ui`
 * (the colors its Result shows), and its committed request with the
 * resources that hold its Default colors table and the tables' texts Load
 * read from a Session file's entries (`readEditorTableTexts`).
 * @typedef {{ ui: unknown, request: unknown, resources: unknown, resourceTexts: ResourceTexts }} SavedPaletteState
 */
/**
 * A drawing's saved colors with the rows a released writer saved as its
 * palette's read as the palette's colors now (OV-3259, `savedColorsOverPalette`).
 * The committed Default colors table is read only when a row may be one.
 * @param {unknown} configPalette The drawing's palette over its request's projection.
 * @param {Readonly<Record<string, unknown>>} configColors Its colors there.
 * @param {SavedPaletteState} saved
 * @returns {Record<string, unknown>}
 */
const savedPaletteRows = (configPalette, configColors, { ui, request, resources, resourceTexts }) => {
  const savedUi = isPlainObject(ui) ? ui : {};
  const palette = String(configPalette || 'default');
  const colors = /** @type {UnvalidatedFields<'defaultColors' | 'defaultColorsFile'> | undefined} */ (
    /** @type {UnvalidatedFields<'diagramOptions', UnvalidatedFields<'colors'>> | undefined} */ (request)?.diagramOptions?.colors);
  const ref = /** @type {UnvalidatedFields<'resourceId'> | null | undefined} */ (colors?.defaultColorsFile || colors?.defaultColors);
  return savedColorsOverPalette(configColors, {
    palette,
    paletteColors: paletteColorsFromDefinitions(palette),
    earlier: MODE_SLICE_DEFAULTS.earlierPaletteRows.palettes,
    committedColors: () => (ref?.resourceId && isPlainObject(resources)
      ? parseColorTable(loadedResourceText(resources, String(ref.resourceId), resourceTexts), { legacyRows: true }).colors : {}),
    appliedPaletteName: savedUi.appliedPaletteName,
    appliedPaletteColors: isPlainObject(savedUi.appliedPaletteColors) ? savedUi.appliedPaletteColors : null
  });
};

/**
 * A drawing's draft as Load restores it over its request's projection
 * (`overlayModeSliceConfig`): a saved omission of
 * `keep_definition_left_aligned` means historical OFF, independently of
 * fresh/reset defaults. One rule for every drawing Load projects.
 * @param {ReturnType<typeof overlayModeSliceConfig> | null | undefined} config
 * @returns {ReturnType<typeof overlayModeSliceConfig>}
 */
const withSavedDefinitionAlignment = (config) => ({
  ...config,
  form: { keep_definition_left_aligned: false, ...config?.form }
});

/**
 * The unmanaged config overrides Load restores for a drawing it projects
 * (PD-OI-009): its draft's when the draft holds them, else its request's.
 * @param {DiagramMode} mode
 * @param {unknown} storedConfig The drawing's current-writer draft, else null.
 * @param {UnvalidatedFields<'diagramOptions', UnvalidatedFields<'config' | 'configOverrides'>> | null | undefined} storedRequest
 * @returns {UnmanagedOverrideCheck}
 */
const unmanagedConfigValidationOf = (mode, storedConfig, storedRequest) => (
  isPlainObject(storedConfig) && Object.hasOwn(storedConfig, 'unmanagedConfigOverrides')
    ? { mode, configOverrides: storedConfig.unmanagedConfigOverrides, source: 'draft' }
    : {
        mode,
        config: storedRequest?.diagramOptions?.config ?? null,
        configOverrides: storedRequest?.diagramOptions?.configOverrides ?? {},
        source: 'storedRequest'
      }
);

// Installs one drawing's slice over the projection of its mode's committed
// request (`projectedConfig`, or none); the drawing holds its mode's defaults
// before. `ui` keys apply as Session Load reads them: the pending palette
// only while Instant Preview is off, and the Linear typography link only
// while the two Linear sizes are equal.
/**
 * @param {DrawingState} drawing
 * @param {'circular' | 'linear'} mode
 * @param {Record<string, any>} slice Its `editorState` is read already (`normalizeEditorStateData`, with the rule rows re-keyed).
 * @param {{ projectedConfig?: Record<string, any> | null, resolveTrackPlacements?: boolean, applyCanvasPadding?: boolean }} [options]
 *   `applyCanvasPadding: false` leaves the padding to the caller (Load pads the shown Result after it mounts).
 *   Per-feature color edits are read as the rules are (`savedFeatureColorEdits`).
 * @returns {DrawingAlignment} The alignment the drawing's draft holds, which the caller installs.
 */
const applyModeSliceData = (drawing, mode, slice, {
  projectedConfig = null, resolveTrackPlacements = true, applyCanvasPadding = true
} = {}) => {
  const config = overlayModeSliceConfig(projectedConfig ? { mode, config: projectedConfig } : null, slice.config);
  // A draft Load read from a request holds the records its File cards name (`recordsNamed`), which no Session slice
  // holds and the registry rows above leave out.
  if (isPlainObject(slice.config) && Object.hasOwn(slice.config, 'recordsNamed')) config.recordsNamed = slice.config.recordsNamed;
  if (Object.keys(config).length) applyConfigData(drawing, config, { resolveTrackPlacements });
  const features = isPlainObject(slice.features) ? slice.features : {};
  applyDrawingFeatureData(drawing, { ...features, featureColorOverrides: savedFeatureColorEdits(features.featureColorOverrides) });
  const editorState = slice.editorState;
  applyDrawingEditorData(drawing, editorState);
  const ui = isPlainObject(slice.ui) ? slice.ui : {};
  if (isPlainObject(ui.layoutPreferences)) {
    SETTINGS_SLICE.install(drawing.slices.settings, { layoutPreferences: normalizeLayoutPreferences({
      ...cloneJsonData(drawing.layoutPreferences), [mode]: cloneJsonData(ui.layoutPreferences)
    }) });
  }
  if (applyCanvasPadding && ui.canvasPadding !== undefined) {
    CANVAS_SLICE.install(drawing.slices.canvas, { canvasPadding: readCanvasPadding(ui.canvasPadding).value });
  }
  restorePendingPaletteFromSession(drawing, ui);
  reconcileImportedLinearTypographyLink({ adv: drawing.adv, linked: drawing.linearTypographyLinked, ui });
  return draftAlignmentOf(mode, config);
};

/**
 * The checks a loaded drawing's display runs on a saved Result (OV-4564): the composition root's composition binding
 * and canvas fit (`LegacyResultSvgTransform.bindsComposition`), at the Canvas padding Load installs on the drawing from
 * its slice (`applyModeSliceData`, `readCanvasPadding`); none without that port.
 * @param {LegacyResultSvgTransform | null | undefined} transform
 * @param {LoadedDraftPart['slice']} slice The drawing's draft part.
 * @returns {SavedResultDisplayChecks}
 */
const loadedDisplayChecks = (transform, slice) => {
  if (!transform) return { bindsComposition: null };
  const { value: canvasPadding } = readCanvasPadding(isPlainObject(slice.ui) ? slice.ui.canvasPadding : undefined);
  return { bindsComposition: (svg, sourceClass) => transform.bindsComposition(svg, sourceClass, canvasPadding) };
};

const SESSION_FIELDS_ERROR = () => diagnosticError('INPUT_INVALID', { field: 'schema', reason: 'FIELDS' });

/**
 * A Session 27-39 (`readSessionDocument` read its band: a Session 31-39
 * holds a `resources` object, and preflight its request object).
 * @template {SessionChecked27 | SessionChecked31 | SessionChecked39} T
 * @param {T} data
 * @param {LoadRepair[]} repairs
 * @returns {T}
 */
const normalizeSessionData = (data, repairs) => {
  const version = data.version;
  return {
    ...data,
    editorState: normalizeEditorStateData(data.editorState, { repairs, sessionVersion: version })
  };
};

/**
 * A Session 27-33's draft reads its repeat regions as rectangles, the shape
 * its writers drew them with: the one rule the Session paths share.
 * @template T @param {T} configData @param {number} sourceSessionVersion @returns {T}
 */
const migrateSessionFeatureRenderingConfig = (configData, sourceSessionVersion) =>
  migrateLegacyFeatureRenderingConfig(configData, sourceSessionVersion <= 33);

/** @template T @param {T} configData @param {boolean} legacy @returns {T} */
const migrateLegacyFeatureRenderingConfig = (configData, legacy) => {
  if (!legacy || !isPlainObject(configData)) return configData;
  const adv = isPlainObject(configData.adv) ? configData.adv : null;
  if (!adv) return configData;
  const features = Array.isArray(adv.features) ? adv.features : null;
  if (features && !features.includes('repeat_region')) return configData;
  const featureShapes = isPlainObject(adv.feature_shapes) ? adv.feature_shapes : {};
  if (Object.prototype.hasOwnProperty.call(featureShapes, 'repeat_region')) return configData;
  return {
    ...configData,
    adv: {
      ...adv,
      feature_shapes: { ...featureShapes, repeat_region: 'rectangle' }
    }
  };
};

/**
 * @param {SessionInput} data
 * @param {'losatCache' | 'losatDerivedCache'} field
 * @returns {unknown[] | null} null: no entry list can be read
 */
const sessionArtifactEntries = (data, field) => {
  const container = data[field];
  if (container === undefined || container === null) return [];
  if (!isPlainObject(container)) return null;
  const entries = Object.prototype.hasOwnProperty.call(container, 'entries') ? container.entries : [];
  return Array.isArray(entries) ? entries : null;
};

// A raw key names one cache entry: an entry with a key an earlier entry has,
// or without one where a key is required, is in `faults`.
/** @param {readonly unknown[]} entries @param {Set<number>} faults @param {{ requireKey?: boolean }} [options] */
const collectInvalidLosatCacheKeys = (entries, faults, { requireKey = false } = {}) => {
  const seen = new Set();
  entries.forEach((entry, index) => {
    const stored = isPlainObject(entry) ? /** @type {{ key?: unknown }} */ (entry).key : '';
    const key = typeof stored === 'string' ? stored : '';
    if (!key) {
      if (requireKey) faults.add(index);
    } else if (seen.has(key)) faults.add(index);
    else seen.add(key);
  });
};

/** A protein identity manifest that holds no protein. */
const EMPTY_PROTEIN_IDENTITY_MANIFEST = Object.freeze({ schema: 2, proteinSets: {}, recordAnalyses: {}, recordInstances: {} });

/**
 * What a Session's LOSAT caches hold that the app cannot read (A13): a cache
 * whose entries are no list (`containers`), the raw and derived entries that
 * cannot be read or repeat a key, and a protein identity manifest that cannot
 * be read (`manifest`), checked as the empty manifest, so the protein entries
 * that need it are faults too. One step per raw entry (Load yields to the page).
 * @typedef {{ containers: Set<'losatCache' | 'losatDerivedCache'>, raw: Set<number>, derived: Set<number>, manifest: boolean }} LosatArtifactFaults
 * @param {SessionInput} data
 * @param {number} sourceSessionVersion
 * @returns {Generator<void, LosatArtifactFaults>}
 */
function* sessionLosatArtifactSteps(data, sourceSessionVersion) {
  /** @type {LosatArtifactFaults} */
  const faults = { containers: new Set(), raw: new Set(), derived: new Set(), manifest: false };
  if (sourceSessionVersion < CURRENT_ARTIFACT_SESSION_MIN_VERSION) return faults;
  const rawRead = sessionArtifactEntries(data, 'losatCache');
  const derivedRead = sessionArtifactEntries(data, 'losatDerivedCache');
  if (rawRead === null) faults.containers.add('losatCache');
  if (derivedRead === null) faults.containers.add('losatDerivedCache');
  const rawEntries = rawRead ?? [];
  const derivedEntries = derivedRead ?? [];
  collectInvalidLosatCacheKeys(rawEntries, faults.raw, { requireKey: true });
  collectInvalidLosatCacheKeys(derivedEntries, faults.derived);

  if (sourceSessionVersion >= CURRENT_AUTHORITY_SESSION_MIN_VERSION) {
    recordStructuralMetric('currentSessionPreflightProteinManifestValidationCount');
  }
  let manifest = data.proteinIdentityManifest;
  let identityIndex = buildValidatedProteinIdentityIndex(manifest);
  if (!identityIndex) {
    faults.manifest = true;
    manifest = EMPTY_PROTEIN_IDENTITY_MANIFEST;
    identityIndex = buildValidatedProteinIdentityIndex(manifest);
  }
  try {
    for (const [index, entry] of rawEntries.entries()) {
      if (faults.raw.has(index)) continue;
      const classification = classifyRawLosatCacheEntry(entry);
      if (!['protein-current', 'nucleotide-current'].includes(classification)) {
        faults.raw.add(index);
        continue;
      }
      yield;
      if (classification !== 'protein-current') continue;
      if (sourceSessionVersion >= CURRENT_AUTHORITY_SESSION_MIN_VERSION) {
        recordStructuralMetric('currentSessionPreflightProteinRawTextValidationCount');
      }
      if (!validateProteinRawEntryReferences(entry, manifest, { identityIndex })) faults.raw.add(index);
    }
    derivedEntries.forEach((entry, index) => {
      if (!faults.derived.has(index) && !validateDerivedProteinReferences(entry, manifest, { identityIndex })) faults.derived.add(index);
    });
  } finally {
    releaseValidatedProteinIdentityIndex(identityIndex);
  }
  return faults;
};

/** @param {LosatArtifactFaults} faults */
const holdsLosatArtifactFault = (faults) => faults.manifest || faults.containers.size > 0 || faults.raw.size > 0 || faults.derived.size > 0;

/** Save: a Session's LOSAT caches hold no fault. @param {SessionInput} data @param {number} sourceSessionVersion */
export const validateSessionLosatArtifacts = (data, sourceSessionVersion) => {
  const steps = sessionLosatArtifactSteps(data, sourceSessionVersion);
  let step = steps.next();
  while (!step.done) step = steps.next();
  if (holdsLosatArtifactFault(step.value)) throw SESSION_FIELDS_ERROR();
};

/**
 * Load: a Session's LOSAT caches as far as they can be read (A13, E-OD05): a
 * cache whose entries are no list, an entry that cannot be read, and a
 * manifest that cannot be read are dropped (the manifest read as the empty
 * one), each with a row the dialog does not list; the next comparison
 * computes them again. The document is copied where it changed.
 * @template {SessionInput} T
 * @param {T} data
 * @param {number} sourceSessionVersion
 * @param {LoadRepair[]} repairs
 * @param {OpenedDrawingPath} at Where the file holds the caches' drawing, the prefix of their rows' paths.
 * @returns {Promise<T>}
 */
const readSessionLosatArtifacts = async (data, sourceSessionVersion, repairs, at) => {
  let deadline = performance.now() + 16;
  const steps = sessionLosatArtifactSteps(data, sourceSessionVersion);
  let step = steps.next();
  while (!step.done) {
    if (performance.now() >= deadline) {
      await new Promise((resolve) => setTimeout(resolve, 0));
      deadline = performance.now() + 16;
    }
    step = steps.next();
  }
  const faults = step.value;
  if (!holdsLosatArtifactFault(faults)) return data;
  /** @type {Record<string, unknown>} */
  const next = { ...data };
  /** @param {string} path */
  const dropped = (path) => repairs.push(loadRepair({ code: 'cache-entry-dropped', path: `${at}${path}`, effect: 'dropped' }));
  faults.containers.forEach((field) => {
    dropped(field);
    delete next[field];
  });
  /** @param {'losatCache' | 'losatDerivedCache'} field @param {Set<number>} indices */
  const withoutEntries = (field, indices) => {
    if (!indices.size || faults.containers.has(field)) return;
    indices.forEach((index) => dropped(`${field}.entries[${index}]`));
    // Not a `containers` fault: the cache is an object whose entries are a list.
    const cache = /** @type {{ entries: unknown[] }} */ (next[field]);
    next[field] = { ...cache, entries: cache.entries.filter((_, index) => !indices.has(index)) };
  };
  withoutEntries('losatCache', faults.raw);
  withoutEntries('losatDerivedCache', faults.derived);
  if (faults.manifest) {
    // A manifest the file does not hold is no loss (E-OD06).
    if (!holdsNothing(data.proteinIdentityManifest)) dropped('proteinIdentityManifest');
    next.proteinIdentityManifest = { ...EMPTY_PROTEIN_IDENTITY_MANIFEST };
  }
  return /** @type {T} */ (next);
};

/**
 * The envelopes of retired LOSAT artifacts a Session keeps, as they were read.
 * @typedef {{ schema?: number, entries?: readonly unknown[] }} LegacyArtifactEnvelope
 */
/**
 * @param {{ legacyRawCandidates?: LegacyArtifactEnvelope | null,
 *   legacyDerivedEvidence?: LegacyArtifactEnvelope | null }} options
 */
export const buildSessionLegacyArtifacts = ({
  legacyRawCandidates,
  legacyDerivedEvidence
}) => {
  /** @type {{ proteinRawCandidates?: LegacyArtifactEnvelope, proteinDerivedEvidence?: LegacyArtifactEnvelope }} */
  const legacyArtifacts = {};
  if (legacyRawCandidates?.entries?.length) {
    legacyArtifacts.proteinRawCandidates = legacyRawCandidates;
  }
  if (legacyDerivedEvidence?.entries?.length) {
    legacyArtifacts.proteinDerivedEvidence = legacyDerivedEvidence;
  }
  return Object.keys(legacyArtifacts).length > 0 ? legacyArtifacts : null;
};

// The Web writers of Sessions 27–33 saved every schema-4 Circular slot row with
// `spacing: null`. With Custom Track Slots off that null is lossless and is
// dropped; the reader table lists any other obsolete slot field (OV-758).
/** @template T @param {T} configData A stored draft. @returns {T} */
const withoutLegacyNullCircularSlotSpacing = (configData) => {
  const adv = /** @type {UnvalidatedFields<'adv'>} */ (configData)?.adv;
  if (!isPlainObject(adv)) return configData;
  // The cast below: `configData` holds `adv`, so it is an object too.
  if (adv.circular_track_slots_enabled
    || adv.circular_track_slots_schema_version !== CIRCULAR_TRACK_SLOT_SCHEMA_VERSION
    || !Array.isArray(adv.circular_track_slots)) return configData;
  return /** @type {T} */ ({
    .../** @type {Record<string, unknown>} */ (configData),
    adv: {
      ...adv,
      circular_track_slots: adv.circular_track_slots.map((/** @type {unknown} */ slot) => {
        if (!isPlainObject(slot) || slot.spacing !== null) return slot;
        const { spacing: _spacing, ...current } = slot;
        return current;
      })
    }
  });
};


/**
 * A Session 51 whose drawing holds its Legend row edits and canvas padding only in its request (the config leaves
 * of a CLI or Python Session) with the Web editor state of them, read once before anything validates or splits the
 * drafts (`editorStateOfLegendEditLeaves`): its `editorState.legend` when it has none and its `ui.canvasPadding`
 * when it has none, so the Legend editor, Canvas padding, and every reconcile show what Python drew (issue #1427).
 * A drawing with that state keeps it; one without the leaves is left as it is.
 * @template {object} T
 * @param {T} data
 * @param {ResultSvgReader} svgs The Load's reader of its Results' SVG, which parses the shown Result.
 * @returns {T}
 */
const adoptRequestLegendEdits = (data, svgs) => {
  const document = /** @type {{ drawings?: unknown }} */ (data);
  if (!Array.isArray(document.drawings)) return data;
  const entries = document.drawings.map((entry) => {
    if (!isPlainObject(entry)) return entry;
    const editorState = isPlainObject(entry.editorState) ? entry.editorState : {};
    const ui = isPlainObject(entry.ui) ? entry.ui : {};
    const takesLegend = !Object.hasOwn(editorState, 'legend');
    const takesPadding = !Object.hasOwn(ui, 'canvasPadding');
    const leaves = takesLegend || takesPadding ? readLegendEditLeaves(entry.renderRequest) : {};
    if (Object.keys(leaves).length === 0) return entry;
    const results = Array.isArray(entry.results) ? entry.results : [];
    const shown = /** @type {{ content?: unknown } | undefined} */ (results[Number.isInteger(ui.selectedResultIndex) ? Number(ui.selectedResultIndex) : 0]);
    const svg = typeof shown?.content === 'string' ? svgs.svgOf(shown.content) : null;
    const { legend, canvasPadding } = editorStateOfLegendEditLeaves(leaves, svg);
    const adoptedLegend = takesLegend && legend ? legend : null;
    const adoptedPadding = takesPadding && canvasPadding ? canvasPadding : null;
    if (!adoptedLegend && !adoptedPadding) return entry;
    return {
      ...entry,
      ...(adoptedLegend ? { editorState: { ...editorState, legend: adoptedLegend } } : {}),
      ...(adoptedPadding ? { ui: { ...ui, canvasPadding: adoptedPadding } } : {})
    };
  });
  return entries.some((entry, index) => entry !== /** @type {unknown[]} */ (document.drawings)[index])
    ? /** @type {T} */ ({ ...document, drawings: entries }) : data;
};

/**
 * A Session's stored drafts (the flat `config` of a Session 27-44, each
 * Session 46 slice's `config` and each Session 51 drawing's) with the preserved overrides that are now
 * settings moved into them (`adoptPromotedPreservedOverrides`), read once
 * before anything validates or splits the drafts. A draft whose `adv` is no
 * object takes the font into a new `adv`; the value it drops is listed as
 * the reader of `adv` lists it (OV-823, BA-OD110).
 * @template {object} T
 * @param {T} data
 * @param {LoadRepair[]} repairs
 * @param {StoredLeafReadings} leafReadings Python's readings of the stored leaves the form cannot hold (`readStoredLeaves`).
 * @returns {T}
 */
const adoptPromotedPreservedSettings = (data, repairs, leafReadings) => {
  const document = /** @type {{ config?: unknown, modes?: unknown, drawings?: unknown, renderRequest?: unknown, resources?: unknown }} */ (data);
  /**
   * @param {unknown} config @param {string} path @param {'circular' | 'linear' | null} mode
   * @param {unknown} request The stored request of the draft's mode, or null.
   */
  const adopt = (config, path, mode, request) => {
    const adoption = adoptPromotedPreservedOverrides(config, leafReadings, mode, request, document.resources ?? null);
    // The cast: the adoption changes only a plain object.
    const stored = /** @type {Record<string, unknown>} */ (config);
    for (const container of adoption.containers) repairs.push(...valueRepairs(readPlainObject, stored[container], `${path}.${container}`));
    repairs.push(...notedLossRepairs(adoption.dropped.map((loss) => ({ ...loss, used: null })), path));
    return adoption.config;
  };
  /** @type {{ config?: unknown, modes?: unknown, drawings?: unknown }} */
  let adopted = document;
  if (isPlainObject(document.config)) {
    const config = adopt(document.config, 'config', null, document.renderRequest ?? null);
    if (config !== document.config) adopted = { ...adopted, config };
  }
  if (isPlainObject(document.modes)) {
    const modes = { ...document.modes };
    let changed = false;
    for (const mode of SLICE_MODES) {
      const slice = /** @type {{ config?: unknown }} */ (modes[mode]);
      if (!isPlainObject(slice) || !isPlainObject(slice.config)) continue;
      // A Session 46-50 holds one request, of its Result's mode.
      const request = isPlainObject(document.renderRequest) && document.renderRequest.mode === mode ? document.renderRequest : null;
      const config = adopt(slice.config, `modes.${mode}.config`, mode, request);
      if (config === slice.config) continue;
      modes[mode] = { ...slice, config };
      changed = true;
    }
    if (changed) adopted = { ...adopted, modes };
  }
  if (Array.isArray(document.drawings)) {
    const entries = document.drawings.map((entry, index) => {
      if (!isPlainObject(entry) || !isPlainObject(entry.config)) return entry;
      // A drawing whose mode is no mode is refused later; its draft is read as a flat one here.
      const mode = entry.mode === 'circular' || entry.mode === 'linear' ? entry.mode : null;
      const config = adopt(entry.config, `${drawingSetPath(index)}config`, mode, entry.renderRequest ?? null);
      return config === entry.config ? entry : { ...entry, config };
    });
    if (entries.some((entry, index) => entry !== /** @type {unknown[]} */ (document.drawings)[index])) adopted = { ...adopted, drawings: entries };
  }
  return /** @type {T} */ (adopted);
};

/**
 * @param {Record<string, any>} data An unvalidated Session 27-39.
 * @param {number} sourceSessionVersion
 * @returns {Record<string, any>} Its flat draft in the current option names;
 *   Load splits it into mode slices.
 */
const migrateSessionDataToCurrent = (data, sourceSessionVersion) => {
  const readsLegacyOptionValues = sourceSessionVersion < CURRENT_AUTHORITY_SESSION_MIN_VERSION;
  const migratedOptions = readsLegacyOptionValues
    ? migratePersistedWebOptionValues(data.config)
    : data.config;
  const circularSlotConfig = migrateImportedCircularTrackSlots(migratedOptions);
  return ({
    ...data,
    version: SESSION_VERSION,
    config: migrateSessionFeatureRenderingConfig(
      migrateImportedLinearTrackSlots(
        sourceSessionVersion <= 33
          ? withoutLegacyNullCircularSlotSpacing(circularSlotConfig)
          : circularSlotConfig,
        sourceSessionVersion
      ),
      sourceSessionVersion
    )
  });
};

/**
 * A Session 40 or newer with its drafts' retired field names read as their
 * current names, as an older Session's are (A17g): the drafts' readers read
 * the values.
 * @template {Record<string, unknown>} T
 * @param {T} data
 * @returns {T}
 */
const withCurrentDraftFieldNames = (data) => {
  /** @param {Record<string, unknown>} container A Session, or a slice: its `config` with the current names. */
  const named = (container) => (isPlainObject(container.config)
    ? { ...container, config: migratePersistedWebStateFieldNames(container.config) } : container);
  const modes = isPlainObject(data.modes) ? data.modes : null;
  // The cast: the same Session with its drafts' field names changed.
  return /** @type {T} */ ({
    ...named(data),
    ...(modes ? {
      modes: Object.fromEntries(Object.entries(modes).map(([mode, slice]) => [mode,
        isPlainObject(slice) ? named(slice) : slice]))
    } : {})
  });
};

const LEGACY_CONFIG_KEYS = new Set([
  'form',
  'adv',
  'losat',
  'cliOptions',
  'colors',
  'palette',
  'rules',
  'qualifierPriorityRules',
  'filterMode',
  'whitelist',
  'blacklistText',
  'blastSource',
  'losatProgram',
  'circularConservation'
]);

/**
 * @param {unknown} data A parsed file.
 * @returns {data is Record<string, unknown>}
 */
const isLegacyConfigPayload = (data) =>
  isPlainObject(data) &&
  !Object.prototype.hasOwnProperty.call(data, 'format') &&
  Object.keys(data).some((key) => LEGACY_CONFIG_KEYS.has(key));

/**
 * A file Load reads, with the Depth series an older writer stored (a
 * configuration file, a Session 50 and earlier: the source fact
 * `depthTicksUnsetAsNull`) in the current form (`seriesTicksOfOlderWriter`):
 * the flat draft of a configuration file or a Session 27-44, and each slice's
 * of a Session 46-50. Called once, before any reader of the file.
 * @param {unknown} data The parsed file.
 * @returns {unknown}
 */
const withCurrentDepthSeries = (data) => {
  /** @param {unknown} draft */
  const current = (draft) => (isPlainObject(draft) && isPlainObject(draft.adv) && Object.hasOwn(draft.adv, 'depth_tracks')
    ? { ...draft, adv: { ...draft.adv, depth_tracks: seriesTicksOfOlderWriter(draft.adv.depth_tracks) } } : draft);
  if (isLegacyConfigPayload(data)) return current(data);
  if (!isPlainObject(data) || typeof data.version !== 'number'
    || !sessionSourceFactsOf(data.version, false).depthTicksUnsetAsNull) return data;
  const modes = isPlainObject(data.modes) ? data.modes : null;
  return {
    ...data,
    ...(Object.hasOwn(data, 'config') ? { config: current(data.config) } : {}),
    ...(modes ? { modes: Object.fromEntries(Object.entries(modes).map(([mode, slice]) => [mode,
      isPlainObject(slice) && Object.hasOwn(slice, 'config') ? { ...slice, config: current(slice.config) } : slice])) } : {})
  };
};

// A legacy configuration file, read into the configuration Load applies
// before anything changes (OV-710). Malformed record display settings are
// dropped and listed (BA-D15, OV-569); a track slot that does not read
// refuses the file.
/**
 * @param {Record<string, unknown>} data A legacy configuration (`isLegacyConfigPayload`).
 * @param {DrawingState} drawing The drawing it is applied to.
 * @param {'circular' | 'linear'} mode
 * @returns {Repaired<Record<string, unknown>>}
 */
const readLegacyConfigPayload = (data, drawing, mode) => {
  /** @type {LoadRepair[]} */
  const repairs = [];
  const circularSlotSchema = isPlainObject(data.adv) ? data.adv.circular_track_slots_schema_version : undefined;
  const migratedOptions = circularSlotSchema === CIRCULAR_TRACK_SLOT_SCHEMA_VERSION
    ? data
    : migratePersistedWebOptionValues(data);
  // A shape map that is no object is not used (the reader lists it, and the
  // drawing keeps its shapes), so the repeat-region shape is not added to it.
  const storedShapes = isPlainObject(data.adv) ? data.adv.feature_shapes : undefined;
  /** @type {Record<string, unknown>} */
  const migrated = migrateLegacyFeatureRenderingConfig(
    migrateImportedLinearTrackSlots(
      migrateImportedCircularTrackSlots(migratedOptions)
    ),
    isPlainObject(storedShapes) || isUnsetValue(storedShapes)
  );
  // The reader table reads the track slots' leaves (OV-758, OV-788).
  // What `applyConfigData` reads differently (B37, B43, B48), on a copy of
  // the drawing's settings, which it installs the configuration over.
  /** @type {SettingsContainers} */
  const installed = cloneJsonData({
    form: drawing.form, adv: drawing.adv, losat: drawing.losat, circularConservation: drawing.circularConservation
  });
  repairs.push(...configFieldRepairs(installed, migrated, '', { mode, current: true }));
  // The Legend position of the drawing's mode, read as a Session slice's is.
  if (isPlainObject(migrated.form)) {
    repairs.push(...readLegendPositionOfMode(/** @type {Record<string, unknown>} */ (migrated.form).legend, mode, 'form.legend').repairs);
  }
  return { value: mode === 'linear' ? withBoundLinearRecordsOff(migrated, drawing.linearSeqs) : migrated, repairs };
};

/**
 * A Linear drawing turns OFF only records it has: a card uid it does not have
 * turned nothing off and is dropped, unlisted.
 * @param {Record<string, unknown>} config
 * @param {readonly { uid?: unknown }[]} linearSeqs
 */
const withBoundLinearRecordsOff = (config, linearSeqs) => {
  if (!Array.isArray(config.recordsOff)) return config;
  const bound = new Set(linearSeqs.map(({ uid }) => uid));
  // Another entry is read (and listed) by the drawing's reader.
  return { ...config, recordsOff: config.recordsOff.filter((uid) => bound.has(uid) || !isRecordDrawKey('linear', uid)) };
};

/** @param {DrawingState} drawing @param {Record<string, unknown>} config What `readLegacyConfigPayload` read. */
const applyLegacyConfigPayload = (drawing, config) => {
  // D-15-47: a configuration that turns the shown Circular drawing's
  // Multi-Record Canvas on keeps the single-record sides in the multi-record
  // slot (none stored), so a later toggle stores no smart defaults.
  const turnsCanvasOn = drawing.mode === 'circular' && drawing.id === state.activeDrawingId.value
    && drawing.form.multi_record_canvas === false
    && isPlainObject(config.form) && config.form.multi_record_canvas === true;
  applyConfigData(drawing, config);
  if (drawing.mode === 'linear') installShownAlignment(draftAlignmentOf(drawing.mode, config));
  if (turnsCanvasOn && !hasStoredCircularMultiRecordLayout(drawing.layoutPreferences)) {
    updateActiveLayoutPreference(drawing.layoutPreferences, 'circular', true,
      resolveCircularLayoutPreference(drawing.layoutPreferences, false));
  }
  restorePaletteStateAfterConfigImport(drawing);
};

/**
 * @param {unknown} stored Unvalidated; anything that is not a plain object counts as empty.
 * @param {unknown} canonical As `stored`.
 * @returns {Record<string, unknown>}
 */
const overlayCanonicalObject = (stored, canonical) => {
  /** @type {Record<string, unknown>} */
  const merged = isPlainObject(stored) ? cloneJsonData(stored) : {};
  if (!isPlainObject(canonical)) return merged;
  Object.entries(canonical).forEach(([key, value]) => {
    if (isUnsafeObjectKey(key)) return;
    merged[key] = isPlainObject(value)
      ? overlayCanonicalObject(merged[key], value)
      : cloneJsonData(value);
  });
  return merged;
};

/**
 * @param {Record<string, unknown>} projectedConfig
 * @param {unknown} storedConfig Unvalidated.
 * @param {{ hasCanonicalProteinPipeline?: boolean, ringTables?: readonly ConservationSourcePlace<ConservationFile>[] }} [options]
 *   `ringTables`: the projection's ring tables (`files.c_conservation_blasts`), at whose places its rings are.
 * @returns {Record<string, unknown>}
 */
const restoreStoredNonCanonicalConfig = (
  projectedConfig,
  storedConfig,
  { hasCanonicalProteinPipeline = false, ringTables = [] } = {}
) => {
  const restored = cloneJsonData(projectedConfig);
  if (!isPlainObject(storedConfig)) return restored;
  // Keep canonical drawing values authoritative; only supplement state that the
  // canonical request does not currently represent.
  [
    'losat',
    'blastSource',
    'losatProgram',
    'cliOptions',
    'paletteInstantPreviewEnabled',
    'modeProfiles',
    'linearRecordLayout',
    'linearComparisonPlan',
    'webEdits'
  ].forEach((key) => {
    if (hasCanonicalProteinPipeline && key === 'losat') {
      if (!isPlainObject(storedConfig.losat)) return;
      const canonicalLosat = isPlainObject(restored.losat)
        ? cloneJsonData(restored.losat)
        : {};
      restored.losat = overlayCanonicalObject(
        storedConfig.losat,
        canonicalLosat
      );
      return;
    }
    if (
      hasCanonicalProteinPipeline &&
      ['blastSource', 'losatProgram'].includes(key)
    ) return;
    if (Object.prototype.hasOwnProperty.call(storedConfig, key)) {
      restored[key] = cloneJsonData(storedConfig[key]);
    }
  });
  const storedAdv = storedConfig.adv;
  if (isPlainObject(storedAdv) && isPlainObject(restored.adv)) {
    for (const key of [
      'rich_feature_popup',
      'feature_width_circular',
      'depth_width_circular',
      'gc_content_width_circular',
      'gc_content_radius_circular',
      'gc_skew_width_circular',
      'gc_skew_radius_circular'
    ]) {
      if (Object.prototype.hasOwnProperty.call(storedAdv, key)) {
        restored.adv[key] = cloneJsonData(storedAdv[key]);
      }
    }
  }
  const storedConservation = storedConfig?.circularConservation;
  if (!isPlainObject(storedConservation)) {
    return restored;
  }
  const conservation = restored?.circularConservation;
  if (!isPlainObject(conservation)) {
    restored.circularConservation = cloneJsonData(storedConservation);
    return restored;
  }

  ['enabled', 'source', 'losat_program', 'subject_gencode'].forEach((key) => {
    if (Object.prototype.hasOwnProperty.call(storedConservation, key)) {
      conservation[key] = cloneJsonData(storedConservation[key]);
    }
  });
  const series = conservation.series;
  const storedSeries = storedConservation.series;
  if (Array.isArray(series) && Array.isArray(storedSeries)) {
    // Each projected ring is the request's ring at its table's place; it takes the code of the stored entry the one
    // matcher pairs with that table, so a move of the rings after the Generate keeps each ring's code (OV-3179).
    const { places } = conservationSourcesOfSeries(ringTables, { series: storedSeries });
    conservation.series = series.map((/** @type {unknown} */ entry, /** @type {number} */ place) => {
      const storedEntry = storedSeries[places.indexOf(place)];
      if (!isPlainObject(entry) || !isPlainObject(storedEntry)) return entry;
      if (!Object.prototype.hasOwnProperty.call(storedEntry, 'losat_gencode')) return entry;
      return { ...entry, losat_gencode: cloneJsonData(storedEntry.losat_gencode) };
    });
  }
  return restored;
};

// Version-40 config owns the active controls and the next Generate. The
// canonical projection owns the committed artifact and only fills fields the
// current writer deliberately omitted. Load reads the values with the reader
// table before its dialog (`configFieldRepairs`).
/**
 * @param {{ mode: unknown, projectedConfig: unknown, storedConfig: unknown }} input
 *   Unvalidated; `requireActiveConfigContainers` reads the mode and the stored configuration.
 * @returns {Record<string, unknown>}
 */
export const restoreCurrentWriterActiveConfig = ({
  mode,
  projectedConfig,
  storedConfig
}) => {
  if (!isPlainObject(projectedConfig)) {
    throw new Error('Current session is missing its canonical configuration projection.');
  }
  const activeConfig = requireActiveConfigContainers({ mode, storedConfig });
  const restored = cloneJsonData(projectedConfig);
  /** @type {string[]} */
  const restoredDomains = [];
  CURRENT_WRITER_ACTIVE_CONFIG_DOMAINS.forEach((domain) => {
    if (!Object.prototype.hasOwnProperty.call(activeConfig, domain)) return;
    restored[domain] = cloneJsonData(activeConfig[domain]);
    restoredDomains.push(domain);
  });
  if (Object.prototype.hasOwnProperty.call(activeConfig, 'colors')) {
    delete restored.colorsAreOverrides;
  }
  if (isPlainObject(restored.adv)) delete restored.adv.losatProgram;

  const projectedRulerLabelFontSize = /** @type {UnvalidatedFields<'ruler_label_font_size'>} */ (projectedConfig.adv)
    ?.ruler_label_font_size;
  if (
    projectedRulerLabelFontSize !== undefined
    && isPlainObject(restored.adv)
    && !Object.prototype.hasOwnProperty.call(restored.adv, 'ruler_label_font_size')
  ) {
    restored.adv.ruler_label_font_size = cloneJsonData(projectedRulerLabelFontSize);
  }

  // Current sessions written before the anchor control became editable omitted
  // this value. Preserve their committed projection only when active config has
  // no value of its own; new sessions store the explicit editor value above.
  const projectedAnchorMode = /** @type {UnvalidatedFields<'blastp', UnvalidatedFields<'collinearAnchorMode'>>} */ (
    projectedConfig.losat)?.blastp?.collinearAnchorMode;
  if (
    projectedAnchorMode !== undefined &&
    isPlainObject(restored.losat) &&
    isPlainObject(restored.losat.blastp) &&
    !Object.prototype.hasOwnProperty.call(restored.losat.blastp, 'collinearAnchorMode')
  ) {
    restored.losat.blastp.collinearAnchorMode = cloneJsonData(projectedAnchorMode);
  }

  recordStructuralMetric('currentWriterActiveConfigRestoreCount', 1, {
    domains: restoredDomains
  });
  recordStructuralMetric('activeConfigCanonicalOverwriteCount', 0, {
    domains: restoredDomains
  });
  return restored;
};

/**
 * @param {SessionInput} data
 * @param {{ adopt?: boolean }} [options]
 */
const validateCurrentWriterFeatureCatalog = async (data, { adopt = false } = {}) => {
  const results = storedLogicalResults(data.results);
  const catalog = /** @type {UnvalidatedFields<'featureCatalog'>} */ (data.editorState)?.featureCatalog ?? null;
  if (catalog === null) return null;
  return validateFeatureCatalogForImport(catalog, results, {
    adopt,
    mode: /** @type {UnvalidatedFields<'mode'>} */ (data.renderRequest)?.mode || ''
  });
};


/**
 * `data` after `read` read each of its committed Result sets, in
 * `storedResultSets` order; `read` gives the set back as read, or null to
 * leave a stored set out.
 * @template {SessionInput} T
 * @param {T} data
 * @param {(stored: StoredResultSet) => Promise<SessionInput | null>} read
 * @returns {Promise<T>}
 */
const readEachResultSet = async (data, read) => {
  let next = data;
  for (const stored of storedResultSets(data)) next = withStoredResultSet(next, stored.at, await read(stored));
  return next;
};

/**
 * Load: one committed Result set's feature catalog, checked with its Results
 * by the check Generate and admission refuse with (A9, OV-711). One that does
 * not describe its Results is dropped: the projected set's Results stay
 * without one (`feature-recovery-failed`); a stored set loads only with its
 * catalog: another Session 51 drawing's loads without its Results
 * (`readDrawingSetWithoutResults`), a Session 46-50's other mode's set is
 * left out whole (`session-part-dropped`). E1: each set is validated with
 * its own mode.
 * @param {StoredResultSet} stored
 * @param {LoadRepair[]} repairs
 * @returns {Promise<{ set: SessionInput | null, catalog: Awaited<ReturnType<typeof validateCurrentWriterFeatureCatalog>> }>}
 */
const readResultSetFeatureCatalog = async ({ at, projected, set }, repairs) => {
  try {
    return { set, catalog: await validateCurrentWriterFeatureCatalog(set, { adopt: true }) };
  } catch (error) {
    if (normalizeCaughtError(error).code !== 'FEATURE_METADATA') throw error;
  }
  if (!projected && drawingSetIndex(at) !== null) return { set: readDrawingSetWithoutResults(set, [], at, repairs), catalog: null };
  if (!projected) {
    repairs.push(loadRepair({ code: 'session-part-dropped', path: at.slice(0, -1), effect: 'dropped' }));
    return { set: null, catalog: null };
  }
  repairs.push(loadRepair({ code: 'feature-recovery-failed', path: `${at}editorState.featureCatalog`, effect: 'dropped' }));
  const editorState = isPlainObject(set.editorState) ? set.editorState : {};
  return { set: { ...set, editorState: { ...editorState, featureCatalog: null } }, catalog: null };
};

/**
 * Load: one committed Result set's alignment reset receipt, read against the
 * request Load read (RK-2) and the project's resources: one that does not
 * bind its plan and sources reads as none, with a row (A19); History, Align
 * and Save refuse it (`validateSimilarityAlignmentResetReceipt`).
 * @param {StoredResultSet} stored
 * @param {StoredSetProject} project
 * @param {LoadRepair[]} repairs
 * @param {unknown} storedRequest The set's request as the file stored it, which the receipt bound (OV-2772).
 * @returns {Promise<SessionInput>}
 */
const readResultSetResetReceipt = async ({ at, set }, project, repairs, storedRequest) => {
  const editorState = isPlainObject(set.editorState) ? set.editorState : {};
  const receipt = editorState.alignmentResetReceipt;
  if (receipt === null || receipt === undefined) return set;
  // Load read the requests and resources before (`readSessionRequests`, `readSessionInputs`).
  const canonical = /** @type {AlignmentResetCanonical} */ ({ renderRequest: set.renderRequest, resources: project.resources });
  const { value, stale } = await readStoredSimilarityAlignmentResetReceipt(receipt, canonical, storedRequest);
  if (!stale) return value === receipt ? set : { ...set, editorState: { ...editorState, alignmentResetReceipt: value } };
  repairs.push(loadRepair({ code: 'session-field-dropped', path: `${at}editorState.alignmentResetReceipt`, effect: 'dropped' }));
  return { ...set, editorState: { ...editorState, alignmentResetReceipt: null } };
};

/**
 * Load: one committed Result set's stored request, read before anything
 * adopts it (OV-670), with the Comparisons classification of the stored
 * request (receipt 〔今までの知らせ〕). A Circular request's Linear
 * comparisons, which no Circular drawing draws, are a place the reader drops
 * (`storedRequestPlaces`); a Session 27-50's Load, which showed them, lists
 * them in one row, and a Session 51's drops them with no row.
 * @param {StoredResultSet} stored
 * @param {StoredSetProject} project
 * @param {number} version The Session version Load read.
 * @returns {{ read: ReturnType<typeof readStoredRenderRequest>, classification: ImportedComparisonIntent }}
 */
const readResultSetRequest = ({ at, set }, project, version) => {
  // A table without protein matches says so in the request this reader classifies and promotes (OV-3574).
  const renderRequest = withStoredTablesWithoutProteinMatches(set.renderRequest, project.resources);
  const classified = classifyImportedComparisonIntent(/** @type {Parameters<typeof classifyImportedComparisonIntent>[0]} */ ({
    renderRequest, resources: project.resources
  }));
  // A Session 51 drawing's request of another mode is one Load cannot read (OV-4617).
  const read = drawingRequestFault(set, at) ?? readStoredRenderRequest(renderRequest, {
    featureCatalog: /** @type {UnvalidatedFields<'featureCatalog'>} */ (set.editorState)?.featureCatalog ?? null,
    legacyOrthogroupState: project.orthogroupState ?? null,
    resourceIds: new Set(isPlainObject(project.resources) ? Object.keys(/** @type {object} */ (project.resources)) : []),
    path: `${at}renderRequest`,
    holdComparisons: classified.disposition !== IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE,
    ...(project.readings ? { readings: project.readings } : {})
  });
  const linearComparisons = /** @type {UnvalidatedFields<'mode' | 'comparisons'>} */ (renderRequest);
  const listed = !('kind' in read) && !versionHoldsDrawings(version) && linearComparisons?.mode === 'circular'
    && Array.isArray(linearComparisons.comparisons) && linearComparisons.comparisons.length > 0
    ? { ...read, repairs: [...read.repairs, loadRepair({
        code: 'circular-linear-comparisons-dropped', path: `${at}renderRequest.comparisons`, effect: 'dropped'
      })] }
    : read;
  // Inherit copies a preserved comparison as Load read it, in the current schema: the request the drawing commits.
  const classification = classified.source && !('kind' in read)
    ? { ...classified, source: savedComparisonSource({
        renderRequest: /** @type {Parameters<typeof savedComparisonSource>[0]['renderRequest']} */ (read.value),
        resources: /** @type {Readonly<Record<string, unknown>> | null} */ (project.resources)
      }) }
    : classified;
  return { read: listed, classification };
};

/**
 * The stored requests of a Session, each read by its set's reader
 * (`readResultSetRequest`) before anything adopts them. Returns a new data
 * object when a request changed (the parsed file is never changed), the
 * request schemas the file stored (RK-1), and whether the Session loads as
 * settings only because its projected request cannot be read (K22, C-OD07):
 * only a Session version that has a settings-only form (42, 44, and every mode-scoped version) and
 * holds the settings it keeps does; any other is refused (R4, C-OD25). A
 * stored set whose request cannot be read is left out, with its row.
 * The Comparisons notice after Load is classified on the stored projected
 * request, as before the reader (receipt 〔今までの知らせ〕); it is null
 * when Load reads no stored request.
 * @template {SessionInput} T
 * @param {T} rawData
 * @param {number} version The Session version Load read.
 * @param {LoadRepair[]} repairs
 * @param {ReadonlyMap<string, unknown>} [readings] The record IDs tokens name (`readTokenRecordIdsBeforeRequests`).
 * @returns {{ data: T, storedSchemas: StoredRequestSchemas, settingsOnly: boolean,
 *   comparisonClassification: ImportedComparisonIntent | null, droppedRings: readonly number[] }} `droppedRings`: the
 *   places of the conservation rings the projected request's reader dropped (`readStoredRenderRequest`), none when it
 *   read none.
 */
const readSessionRequests = (rawData, version, repairs, readings) => {
  const sets = storedResultSets(rawData);
  // A Session 51 drawing without a request that holds saved Results or a
  // feature list, which only a drawing with a request holds, has a request
  // Load cannot read (E-OD29): its row, and the drawing stays without its set.
  if (isDrawingsBand(/** @type {SessionChecked} */ (/** @type {unknown} */ (rawData)))) {
    const document = /** @type {Session51} */ (/** @type {unknown} */ (rawData));
    const openedId = document.drawings.length > 0 ? openedDrawingOf(document).id : null;
    const requestLess = document.drawings.flatMap((entry, index) => (entry.renderRequest == null && (
      (Array.isArray(entry.results) && entry.results.length > 0)
      || isPlainObject(/** @type {UnvalidatedFields<'featureCatalog'>} */ (entry.editorState)?.featureCatalog)
    ) ? [{ entry, index }] : []));
    if (requestLess.length > 0) {
      let data = rawData;
      for (const { entry, index } of requestLess) {
        repairs.push(requestDroppedRow(entry.id === openedId ? 'request-dropped' : 'other-result-set-dropped',
          `${drawingSetPath(index)}renderRequest`, drawingSetPath(index), entry));
        data = withStoredResultSet(data, drawingSetPath(index), null);
      }
      return readSessionRequests(data, version, repairs, readings);
    }
  }
  // A Session 51 whose opened drawing holds no request projects no set.
  const projected = sets.find((entry) => entry.projected);
  const stored = sets.filter((entry) => !entry.projected);
  const storedSchemas = storedRequestSchemas(sets);
  // A missing request is one its reader cannot read (K22, C-OD07; OV-785):
  // no writer omits the key. A null one marks a settings-only Session of a
  // version with that form (a full Session's null request was read as a
  // missing one, `readSessionDocument`); at 31-41 it is one the reader cannot
  // read. A Session before 31 holds no request (no writer wrote one), so Load
  // reads none (OV-862).
  const settingsOnlyForm = hasSettingsOnlyForm(/** @type {SessionEnvelope} */ (rawData));
  if (version < CANONICAL_SESSION_MIN_VERSION || (rawData.renderRequest === null && settingsOnlyForm)) {
    return { data: rawData, storedSchemas, settingsOnly: false, comparisonClassification: null, droppedRings: [] };
  }
  /** @type {StoredSetProject} */
  const project = { resources: rawData.resources, orthogroupState: rawData.orthogroupState, ...(readings ? { readings } : {}) };
  if (!projected) {
    return {
      data: readStoredSetRequests(rawData, stored, project, repairs, version), storedSchemas, settingsOnly: false,
      comparisonClassification: null, droppedRings: []
    };
  }
  const { read: projectedRead, classification: comparisonClassification } = readResultSetRequest(projected, project, version);
  if ('kind' in projectedRead) {
    const envelope = /** @type {SessionEnvelope} */ (rawData);
    // A Session 51 drawing (`at`, its place in the drawings) stays without its request (OV-3472).
    repairs.push(requestDroppedRow('request-dropped', projectedRead.path, projected.at, projected.set));
    // A Session 51 drawing whose request cannot be read stays, without its
    // set, as a stored drawing's does (`readStoredSetRequests`).
    if (projected.at !== '') {
      const kept = withStoredResultSet(rawData, projected.at, null);
      return {
        data: readStoredSetRequests(kept, stored, project, repairs, version), storedSchemas, settingsOnly: false,
        comparisonClassification: null, droppedRings: []
      };
    }
    // Without a settings-only form, an unread request is never committed
    // (C-OD25): the row alone restores nothing, and so does a settings-only
    // reading that keeps no settings (a CLI or Python API Session 42, 44 or
    // 47). R4 refuses both (`restoresNothing`, E-OD22).
    if (!settingsOnlyForm) {
      return { data: rawData, storedSchemas, settingsOnly: false, comparisonClassification: null, droppedRings: [] };
    }
    return {
      data: /** @type {T} */ (settingsOnlySessionCandidate(envelope)), storedSchemas, settingsOnly: true,
      comparisonClassification: null, droppedRings: []
    };
  }
  repairs.push(...projectedRead.repairs);
  const data = projectedRead.value === projected.set.renderRequest
    ? rawData : withStoredResultSet(rawData, projected.at, { ...projected.set, renderRequest: projectedRead.value });
  return {
    data: readStoredSetRequests(data, stored, project, repairs, version), storedSchemas, settingsOnly: false, comparisonClassification,
    droppedRings: projectedRead.droppedRings
  };
};

/**
 * `readSessionRequests` of the stored sets (all but the projected one): a
 * set whose request cannot be read is left out, with its row.
 * @template {SessionInput} T
 * @param {T} rawData @param {readonly StoredResultSet[]} stored
 * @param {StoredSetProject} project @param {LoadRepair[]} repairs
 * @param {number} version The Session version Load read.
 * @returns {T}
 */
const readStoredSetRequests = (rawData, stored, project, repairs, version) => {
  let data = rawData;
  for (const entry of stored) {
    if (!Object.hasOwn(entry.set, 'renderRequest')) continue;
    const { read } = readResultSetRequest(entry, project, version);
    if ('kind' in read) {
      repairs.push(requestDroppedRow('other-result-set-dropped', read.path, entry.at, entry.set));
      data = withStoredResultSet(data, entry.at, null);
    } else {
      repairs.push(...read.repairs);
      if (read.value !== entry.set.renderRequest) data = withStoredResultSet(data, entry.at, { ...entry.set, renderRequest: read.value });
    }
  }
  return data;
};

/**
 * Whether a Session's stored draft keeps the other mode's settings over its
 * request's projection: a Session 31-44 that stored a schema-2 request (a
 * Gallery writer's), whose request holds one mode's settings and whose draft
 * holds both (D-15-166).
 * @param {{ sourceSessionVersion: number, currentSession: boolean,
 *   requestRead: { storedSchemas: StoredRequestSchemas } }} read `readSessionImportParts`'s
 * @returns {boolean}
 */
const keepsOtherModeDraft = ({ sourceSessionVersion, currentSession, requestRead }) => !currentSession
  && sourceSessionVersion >= CANONICAL_SESSION_MIN_VERSION && Number(requestRead.storedSchemas['']) === 2;

/**
 * K19: a settings-only Session's shown mode, read before its checks read that
 * mode's settings: a mode of no mode is Circular, with a row; a mode the file
 * does not hold (no `ui`, or a `ui` that holds nothing) is Circular, with none
 * (E-OD06; OV-780).
 * @template {Record<string, unknown>} T
 * @param {T} data @param {LoadRepair[]} repairs
 * @returns {T}
 */
const readSettingsOnlyMode = (data, repairs) => {
  if (!isSettingsOnlySessionDocument(/** @type {SessionEnvelope} */ (/** @type {unknown} */ (data)))) return data;
  const ui = isPlainObject(data.ui) ? data.ui : {};
  if (ui !== data.ui && !holdsNothing(data.ui)) repairs.push(loadRepair({ code: 'session-field-dropped', path: 'ui', effect: 'dropped' }));
  const mode = readSessionUiMode(ui.mode);
  if (mode.lost) repairs.push(...sessionUiFieldRepairs({ mode: ui.mode }, 'ui'));
  return ui === data.ui && ui.mode === mode.value ? data : { ...data, ui: { ...ui, mode: mode.value } };
};

/**
 * A drawing's input type (OV-594): the stored one, else its request's
 * (which wins over a stored value of no type), else GenBank; one rule for
 * every drawing Load projects.
 * @param {unknown} stored The type the file stores for the drawing.
 * @param {string | null} requestInputType Its request's type; null: none.
 * @returns {string}
 */
const drawingInputTypeOf = (stored, requestInputType) => {
  const read = readSessionInputType(stored);
  return requestInputType && (isUnsetValue(stored) || read.lost) ? requestInputType : read.value;
};

/**
 * What only Load knows of a drawing it projects: its file's version and
 * band, the classification of its comparisons, the draft the projection
 * reads, and whether its file holds its tables as the cards' files.
 * @typedef {object} DrawingProjectionFacts
 * @property {number} sourceSessionVersion
 * @property {boolean} drawingsBand The file is a Session 51 (a drawing binds its own mode's input).
 * @property {boolean} currentSession The file is of the current-writer band (45 on) or a Session 51.
 * @property {ImportedComparisonIntent} comparisonClassification
 * @property {unknown} storedConfig The draft the projection reads.
 * @property {boolean} hasStoredDraft
 * @property {boolean} cardRowsAreFileRows
 * @property {ReturnType<typeof adoptCurrentSessionResources> | null} sessionResourceTable
 * @property {StoredLeafReadings} leafReadings Python's readings of the stored leaves the form cannot hold (`readStoredLeaves`).
 * @property {ResourceTexts} resourceTexts The texts of the tables the projection reads that Load read from their copies
 *   (`readEditorTableTexts`, OV-2732).
 */
/**
 * The one builder of a drawing's request projection input (B2d-3a-3a): the
 * committed set of a Session 31-48 and every drawing of a Session 51, opened
 * or not, from its one-drawing view (`drawingViewOf`).
 * @param {SessionInput} view
 * @param {DrawingProjectionFacts} facts
 * @returns {Parameters<typeof projectCanonicalSessionRequest>[0]}
 */
const drawingProjectionInputOf = (view, {
  sourceSessionVersion, drawingsBand, currentSession, comparisonClassification, storedConfig, hasStoredDraft, cardRowsAreFileRows,
  sessionResourceTable, leafReadings, resourceTexts
}) => {
  const request = /** @type {UnvalidatedFields<'mode'>} */ (view.renderRequest);
  return {
    // Comparisons that are not editable are not projected.
    renderRequest: request?.mode === 'linear'
      && comparisonClassification.disposition !== IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE
      ? { ...request, comparisons: [] } : request,
    resources: view.resources,
    webFiles: view.webFiles,
    legacyFiles: view.files,
    storedConfig,
    // A Session without a Web draft (written by the CLI or the Python API)
    // derives its draft from the request (D-02); the comparison plan of a
    // Python re-save is stated the same way as the CLI's (OV-296).
    initializeCliInputs: !hasStoredDraft,
    linearTrackSlotSchemaVersion: sourceSessionVersion <= LEGACY_LINEAR_TRACK_SLOT_SESSION_VERSION
      ? LEGACY_LINEAR_TRACK_SLOT_SCHEMA_VERSION
      : LINEAR_TRACK_SLOT_SCHEMA_VERSION,
    repairLegacyTableRows: sourceSessionVersion < CURRENT_AUTHORITY_SESSION_MIN_VERSION,
    sessionResourceTable,
    // A Session without a Web draft (CLI, Python) holds its tables only
    // in the request, so Load reads them; a draft holds them already.
    deferResourceContent: currentSession && hasStoredDraft,
    resourceTexts,
    adoptCanonicalPayloads: currentSession,
    // OV-1280: from Session 48 on, a Session without a draft holds each
    // table as its card's file (what only the source says, DESIGN §6).
    markCardFileRows: !hasStoredDraft && cardRowsAreFileRows,
    // A Session 51 drawing binds its own mode's input.
    bindingInputSlot: webBindingInputSlot(drawingsBand, /** @type {UnvalidatedFields<'mode'>} */ (view.ui)?.mode),
    leafReadings
  };
};

/**
 * A drawing's request projection as `featureEditsOverProjection` reads it:
 * the per-feature edits its request carries.
 * @typedef {NonNullable<Parameters<typeof featureEditsOverProjection>[1]>} RequestFeatureEdits
 */
/**
 * What a Session 51 drawing Load does not project gives its drawing
 * (B2d-3a-2): the input files of its request and bindings, read from its
 * one-drawing view as the projected drawing's are (`projectCanonicalSessionRequest`,
 * or its bindings alone without a request), the classification of its
 * comparisons, its input type, and its settings as the projected drawing's
 * are restored (OV-1786): its draft over its request's projection.
 * @typedef {object} StoredDrawingInputs
 * @property {Record<string, unknown>} files The restored file slots `applyFiles` reads.
 * @property {ImportedComparisonIntent | null} comparisonClassification Null: the drawing holds no request.
 * @property {string} inputType
 * @property {ReturnType<typeof overlayModeSliceConfig> | null} restoredConfig Null: the drawing holds no
 *   request, and its draft installs over its mode's defaults.
 * @property {UnmanagedOverrideCheck | null} requestOverrides Its request's unmanaged overrides, checked
 *   when its draft holds none (the editor-draft loop reads a draft's).
 * @property {RequestFeatureEdits | null} requestFeatureEdits Its request's per-feature edits, which a
 *   draft without them takes (`featureEditsOverProjection`, OV-220); null: the drawing holds no request.
 * @property {SessionCliOptions | null} cliOptions The CLI options the drawing's request was written with
 *   (B2-D9); null: none.
 * @property {LayoutPreferences | null} layoutPreferences The layout its request sets (`requestLayoutPreferences`),
 *   which a drawing whose draft has no layout takes at Load (OV-2493); null: the drawing holds no request.
 * @property {boolean} circularRequest Whether `files` are the projection of the drawing's Circular request.
 * @property {boolean | null} settingsOnly Whether Load restores the drawing's settings only (no record inputs, track
 *   stacks or Depth fit): in a file of the drawings layout its own request decides (OV-4854); null: the file is older
 *   and holds one request, which the opened drawing holds, so its answer decides.
 */
/**
 * @param {Session51} document
 * @param {SessionDrawing51} drawing
 * @param {ReturnType<typeof adoptCurrentSessionResources> | null} sessionResourceTable
 * @param {SourceFacts} sourceFacts The source facts of the file the document came from.
 * @param {StoredLeafReadings} leafReadings Python's readings of the stored leaves the form cannot hold (`readStoredLeaves`).
 * @param {ResourceTexts} resourceTexts The tables' texts Load read (`readEditorTableTexts`).
 * @returns {StoredDrawingInputs}
 */
const storedDrawingInputsOf = (document, drawing, sessionResourceTable, sourceFacts, leafReadings, resourceTexts) => {
  const view = /** @type {SessionInput} */ (/** @type {unknown} */ (drawingViewOf(document, drawing)));
  const { mode } = drawing;
  const ui = /** @type {UnvalidatedFields<'cInputType' | 'lInputType'>} */ (view.ui);
  const storedInputType = ui?.[mode === 'linear' ? 'lInputType' : 'cInputType'];
  const request = /** @type {UnvalidatedFields<'mode'>} */ (view.renderRequest);
  const settingsOnly = versionHoldsDrawings(sourceFacts.version) ? projectsWithoutRequest(view, sourceFacts.version) : null;
  if (!isPlainObject(request)) {
    const files = projectSettingsOnlySession(/** @type {SettingsOnlyProjectionInput} */ (view), sessionResourceTable).files;
    return {
      files, comparisonClassification: null, inputType: drawingInputTypeOf(storedInputType, null),
      restoredConfig: null, requestOverrides: null, requestFeatureEdits: null, cliOptions: cliOptionsOf(view.cliOptions),
      layoutPreferences: null, circularRequest: false, settingsOnly
    };
  }
  const comparisonClassification = classifyImportedComparisonIntent(/** @type {Parameters<typeof classifyImportedComparisonIntent>[0]} */ ({
    renderRequest: request, resources: view.resources
  }));
  const config = /** @type {UnvalidatedFields<'circular' | 'linear', UnvalidatedFields<'config'>>} */ (view.modes)?.[mode]?.config;
  const hasStoredDraft = isPlainObject(config);
  // The draft as the opened drawing's is read (preflight's `runtimeStoredConfig`).
  const storedConfig = hasStoredDraft
    ? migrateImportedLinearTrackSlots(migrateImportedCircularTrackSlots(config), document.version) : null;
  const projection = projectCanonicalSessionRequest(drawingProjectionInputOf(view, {
    sourceSessionVersion: document.version,
    drawingsBand: true,
    currentSession: true,
    comparisonClassification,
    storedConfig,
    hasStoredDraft,
    // A drawing without a draft holds each table as its card's file when its file says so (DESIGN §6).
    cardRowsAreFileRows: sourceFacts.cardRowsAreFileRows,
    sessionResourceTable,
    leafReadings,
    resourceTexts
  }));
  const inputType = drawingInputTypeOf(storedInputType, projection.inputType || null);
  const overrides = unmanagedConfigValidationOf(projection.mode, storedConfig,
    /** @type {UnvalidatedFields<'diagramOptions', UnvalidatedFields<'config' | 'configOverrides'>>} */ (request));
  return {
    files: projection.files, comparisonClassification, inputType,
    restoredConfig: withSavedDefinitionAlignment(overlayModeSliceConfig({ mode, config: projection.config }, storedConfig, {
      ui: view.ui, request, resources: view.resources, resourceTexts
    })),
    requestOverrides: overrides.source === 'storedRequest' ? overrides : null,
    requestFeatureEdits: { semanticFeatureState: projection.semanticFeatureState },
    cliOptions: cliOptionsOf(view.cliOptions),
    layoutPreferences: projection.layoutPreferences,
    circularRequest: mode === 'circular',
    settingsOnly
  };
};

/**
 * Whether Load restores a drawing's settings only, by drawing ID: another Session 51 drawing's own answer
 * (`storedDrawingInputsOf`, OV-4854), else the opened drawing's (`opened`), which decides for a drawing without one.
 * @param {ReadonlyMap<DrawingId, StoredDrawingInputs>} storedDrawingInputs
 * @param {boolean} opened
 * @param {DrawingId} drawingId
 * @returns {boolean}
 */
const drawingSettingsOnly = (storedDrawingInputs, opened, drawingId) => storedDrawingInputs.get(drawingId)?.settingsOnly ?? opened;

/**
 * The one-drawing view (`drawingViewOf`) of the drawing a Session 51 opens
 * (`openedDrawingOf`).
 * @template {SessionInput} T
 * @param {T} data A Session 51 as Load read its sets.
 * @returns {T}
 */
const projectedDrawingView = (data) => {
  const document = /** @type {Session51} */ (/** @type {unknown} */ (data));
  return /** @type {T} */ (/** @type {unknown} */ (drawingViewOf(document, openedDrawingOf(document))));
};

/**
 * Where the file holds the drawing Load opens: a Session 51's place in its
 * list of drawings (`drawingSetPath`, found by the opened drawing's ID), a
 * Session 27-50's top level. Its parts' rows take it as their paths' prefix,
 * so they name the file's own paths (OV-1791, OV-1797).
 * @typedef {'' | DrawingSetPath} OpenedDrawingPath
 */
/** @param {SessionChecked} sessionData @returns {OpenedDrawingPath} */
const openedDrawingPathOf = (sessionData) => {
  if (!isDrawingsBand(sessionData)) return '';
  const document = /** @type {Session51} */ (/** @type {unknown} */ (sessionData));
  // A Session 51 whose every drawing was dropped opens none; Load refuses it (R4, `restoresNothing`).
  if (document.drawings.length === 0) return '';
  const openedId = openedDrawingOf(document).id;
  return drawingSetPath(document.drawings.findIndex((entry) => entry.id === openedId));
};

/**
 * Load's readers of a Session's parts, at the file's own paths: its requests,
 * Result sets, receipts, catalogs, editor state, resources and LOSAT caches.
 * They read every Session the same way; a Session 27-44 is read here and
 * then converted by Python (D-15-129), which receives `data`.
 * @param {SessionEnvelope} stored The document as the file holds it (`restoresNothing`).
 * @param {SessionChecked} sessionData The document `readSessionDocument` read.
 * @param {LoadRepair[]} repairs Collects what Load cannot restore.
 * @param {readonly ResultSetPath[]} uncomposedSets The sets whose Results the composition transform could not compose.
 * @param {ResultSvgReader} svgs The Load's reader of its Results' SVG (`resultSvgReader`).
 * @param {SourceFacts} [drawingsSourceFacts] A Session 51 document's source facts when it came from another
 *   file (Python's conversion of a Session 27-44: that file's); by default a Session 51 file's own.
 */
const readSessionImportParts = async (stored, sessionData, repairs, uncomposedSets, svgs,
  drawingsSourceFacts = sessionSourceFactsOf(sessionData.version, false)) => {
  const sourceSessionVersion = sessionData.version;
  // A Session before 47 stored the Legend edits under the shown caption; every
  // reader below reads them by row key (PD-OI-061 revision 5). An edit a later
  // edit of its row overwrote is dropped; a Session 46 drew the later edit, so
  // its drop has a code the dialog does not list (Q1).
  /** @type {{ slice: string, unread: LegendEditsUnread }[]} */
  const unreadLegendEdits = [];
  // A Session 51 is a list of drawings, each read by its set's readers below
  // (`storedResultSets`); its tables are framed and its Legend edits row keyed.
  const drawingsBand = isDrawingsBand(sessionData);
  const openedDrawingAt = openedDrawingPathOf(sessionData);
  const legendRead = drawingsBand
    ? { session: sessionData, outcomes: [] }
    : sessionLegendEditsByRowKey(sessionData, sourceSessionVersion, unreadLegendEdits);
  unreadLegendEdits.forEach(({ slice, unread }) => repairs.push(
    ...legendEditRepairs(unread, `${slice === 'draft' ? '' : `modes.${slice}.`}editorState.legend`)
  ));
  legendRead.outcomes.forEach((outcome) => {
    if (outcome.outcome !== 'collision') return;
    const draft = outcome.slice === 'draft';
    repairs.push(loadRepair({
      code: draft ? 'legend-edit-overwritten' : 'legend-edit-overwritten-session46',
      path: `${draft ? '' : `modes.${outcome.slice}.`}editorState.legend.${outcome.store}`,
      effect: outcome.toKey === null ? 'dropped' : 'changed',
      label: outcome.fromKey,
      used: outcome.rowKey
    }));
  });
  const resourceTableOf = loadResourceTable();
  const tokenRecordIds = await readTokenRecordIdsBeforeRequests(legendRead.session, resourceTableOf);
  const requestRead = readSessionRequests(legendRead.session, sourceSessionVersion, repairs, tokenRecordIds);
  const requestData = readSettingsOnlyMode(requestRead.data, repairs);
  // R4 decided by the request row of a Session 31-41 (K22): nothing after can restore it.
  if (restoresNothing(stored, repairs)) throw SESSION_FIELDS_ERROR();
  const authorityData = drawingsBand
    ? await readEachResultSet(requestData, async (entry) => readDrawingResultSetParts(entry, sourceSessionVersion,
      requestRead.storedSchemas[entry.projected ? '' : entry.at],
      repairs, uncomposedSets))
    : readSessionAuthorityParts(requestData, sourceSessionVersion, requestRead.storedSchemas, repairs, uncomposedSets);
  /** @type {StoredSetProject} */
  const project = { resources: authorityData.resources };
  // Each set's request as the file stored it, by where the file holds the set: a receipt bound it (OV-2772).
  const storedRequests = new Map(storedResultSets(legendRead.session).map(({ at, set }) => [at, set.renderRequest]));
  const rawData = await readEachResultSet(authorityData, (entry) => readResultSetResetReceipt(
    entry, project, repairs, storedRequests.get(entry.at)));
  const leafReadings = await readStoredLeaves(rawData);
  tokenRecordIds.forEach((recordId, key) => leafReadings.set(key, recordId));
  const currentSession = isDrawingsBand(rawData) || isAuthorityBand(rawData);
  /** @type {ModeScopedUpgrade | null} The Session 51 of a Session 46-50, below. */
  let upgrade = null;
  /** @type {ReturnType<typeof adoptCurrentSessionDocument> | null} */
  let adoptedSession = null;
  /** @type {ReturnType<typeof adoptCurrentSessionResources> | null} */
  let currentResourceTable = null;
  /** @type {Awaited<ReturnType<typeof validateCurrentWriterFeatureCatalog>> | null} */
  let validatedFeatureCatalog = null;
  /**
   * Each kept Result set's catalog, by where the file holds the set.
   * @type {Map<ResultSetPath, Awaited<ReturnType<typeof validateCurrentWriterFeatureCatalog>>>}
   */
  const setCatalogs = new Map();
  /** @type {ReturnType<typeof normalizeEditorStateData> | null} */
  let normalizedEditorState = null;
  /** @type {SessionChecked} */
  let normalizedData;

  if (currentSession) {
    if (!drawingsBand) {
      recordSessionLifecycleEvent('session-authority-validation-start');
      adoptedSession = adoptCurrentSessionDocument(rawData, sourceSessionVersion, requestRead.storedSchemas);
      recordSessionLifecycleEvent('session-authority-validation-end');
    }
    recordSessionLifecycleEvent('feature-catalog-validation-start');
    const catalogSets = await readEachResultSet(rawData, async (entry) => {
      const read = await readResultSetFeatureCatalog(entry, repairs);
      if (read.set) setCatalogs.set(entry.at, read.catalog);
      return read.set;
    });
    // A Session 51's drafts take their promoted preserved settings once, so
    // the projected view and every drawing's entry read the same draft.
    const readSets = drawingsBand
      ? adoptRequestLegendEdits(adoptPromotedPreservedSettings(catalogSets, repairs, leafReadings), svgs) : catalogSets;
    const projectedAt = storedResultSets(rawData).find((entry) => entry.projected)?.at;
    validatedFeatureCatalog = projectedAt === undefined ? null : setCatalogs.get(projectedAt) ?? null;
    recordSessionLifecycleEvent('feature-catalog-validation-end');
    // A Session 51 projects the drawing it opens as a Session 46-50 projects
    // its committed set: from the drawing's one-drawing view (`drawingViewOf`).
    const catalogData = drawingsBand ? projectedDrawingView(readSets) : readSets;
    if (drawingsBand) {
      upgrade = {
        document: /** @type {Session51} */ (/** @type {unknown} */ (readSets)),
        setSources: new Map(storedResultSets(readSets).map(({ at, set }) => [/** @type {SessionDrawing51} */ (/** @type {unknown} */ (set)).id, at])),
        sourceFacts: drawingsSourceFacts
      };
      recordSessionLifecycleEvent('session-authority-validation-start');
      adoptedSession = adoptCurrentSessionDocument(catalogData, sourceSessionVersion, requestRead.storedSchemas);
      recordSessionLifecycleEvent('session-authority-validation-end');
    }
    recordSessionLifecycleEvent('editor-state-normalization-start');
    normalizedEditorState = normalizeEditorStateData(catalogData.editorState, {
      featureCatalog: validatedFeatureCatalog,
      repairs,
      path: `${openedDrawingAt}editorState`,
      sessionVersion: sourceSessionVersion
    });
    recordSessionLifecycleEvent('editor-state-normalization-end');
    recordSessionLifecycleEvent('resource-table-adoption-start');
    currentResourceTable = resourceTableOf(catalogData.resources);
    recordSessionLifecycleEvent('resource-table-adoption-end');
    await readStoredRecordIdReadings(rawData, currentResourceTable, leafReadings, repairs);
    // A CLI-written Session 40-41 `config` is no Web draft (OV-269), as in
    // migrate_session_flat_draft.
    const { config: _cliConfig, ...withoutCliConfig } = catalogData;
    normalizedData = withCurrentDraftFieldNames(holdsCliWriterConfig(catalogData) ? withoutCliConfig : catalogData);
  } else {
    validateSessionAuthorityInventory(rawData, sourceSessionVersion, requestRead.storedSchemas, { load: true });
    normalizedData = normalizeSessionData(rawData, repairs);
  }

  if (currentSession) recordSessionLifecycleEvent('losat-artifact-validation-start');
  const cacheData = await readSessionLosatArtifacts(normalizedData, sourceSessionVersion, repairs, openedDrawingAt);
  // Every other Session 51 drawing's caches go through the same reader, at
  // its own path; the opened drawing's are its view's, read above.
  if (drawingsBand && upgrade) {
    const { document } = upgrade;
    const openedId = openedDrawingOf(document).id;
    /** @type {SessionDrawing51[]} */
    const drawings = [];
    for (const [index, entry] of document.drawings.entries()) {
      drawings.push(entry.id === openedId ? entry : /** @type {SessionDrawing51} */ (/** @type {unknown} */ (
        await readSessionLosatArtifacts(/** @type {SessionInput} */ (/** @type {unknown} */ (entry)),
          sourceSessionVersion, repairs, drawingSetPath(index)))));
    }
    upgrade = { ...upgrade, document: { ...document, drawings } };
  }
  if (currentSession) recordSessionLifecycleEvent('losat-artifact-validation-end');
  // The editor tables every drawing's projection reads, read once from their copies (OV-2732).
  const resourceTexts = await readEditorTableTexts(
    upgrade ? upgrade.document.drawings.map((entry) => entry.renderRequest) : [cacheData.renderRequest], cacheData.resources
  );
  return {
    sourceSessionVersion, drawingsBand, openedDrawingAt, requestRead, currentSession, upgrade, adoptedSession,
    currentResourceTable, validatedFeatureCatalog, setCatalogs, normalizedEditorState, data: cacheData, leafReadings,
    resourceTexts
  };
};

/**
 * A Session's committed request as Load projects it, from the parts
 * `readSessionImportParts` read: the Session in the current names, the classification of its comparisons, its
 * stored draft, and its request's projection. The one reader for the preflight
 * of a Session 46-50 and the first pass of a Session 31-39 (OV-2011).
 * @param {Awaited<ReturnType<typeof readSessionImportParts>>} read
 * @param {SessionChecked} sessionData The document `readSessionDocument` read.
 * @param {LoadRepair[]} repairs Collects what Load cannot restore.
 */
const readCommittedRequestProjection = (read, sessionData, repairs) => {
  const {
    sourceSessionVersion, drawingsBand, requestRead, currentSession, currentResourceTable, data: cacheData, leafReadings, resourceTexts
  } = read;
  let { upgrade } = read;
  const data = adoptPromotedPreservedSettings(currentSession
    ? cacheData
    : migrateSessionDataToCurrent(cacheData, sourceSessionVersion), repairs, leafReadings);
  // The Session 51 of a Session 46-50 (DESIGN §4.2): each drawing's part of
  // the file is its own entry, found by drawing ID, and so is where the file
  // holds its saved Result set (`setSources`). Its Legend edits were read by
  // row key above.
  if (isModeScopedBand(sessionData)) {
    upgrade = upgradeRowKeyedModeScopedSession(/** @type {SessionChecked46} */ (/** @type {unknown} */ (data)), sourceSessionVersion);
  }
  const storedRequest = /** @type {UnvalidatedFields<'mode'>
    & UnvalidatedFields<'diagramOptions', UnvalidatedFields<'config' | 'configOverrides'>>} */ (data.renderRequest);
  const comparisonClassification = requestRead.comparisonClassification
    ?? classifyImportedComparisonIntent(/** @type {Record<string, any>} */ ({
        renderRequest: data.renderRequest,
        resources: data.resources
      }));
  // Session 46 and later keep each mode's draft in its slice (PD-OI-090), a
  // Session 51 in each drawing's part; a Session 27-44 keeps one flat draft.
  const modeScopedSession = versionKeepsModeSlices(sessionData.version);
  let currentStoredConfig = sourceSessionVersion < TYPED_DRAFT_SESSION_VERSION
    ? withCurrentLinearLabelVisibility(data.config)
    : data.config;
  // A Session 41-44 placement row reached both modes; the migration names
  // its mode (Main rows both), and the Session 46 split moves it there (R2).
  if (!modeScopedSession && isPlainObject(currentStoredConfig)
    && Object.prototype.hasOwnProperty.call(currentStoredConfig, 'featurePlacementOverrides')) {
    currentStoredConfig = {
      ...currentStoredConfig,
      featurePlacementOverrides: migrateSessionFeaturePlacements(currentStoredConfig.featurePlacementOverrides)
    };
  }
  // The committed request's projection reads the slice of the request's mode
  // as a Session 40-44 read its stored draft, and a Session without slices is
  // a CLI or Python writer's.
  const committedSliceConfig = modeScopedSession
    ? /** @type {UnvalidatedFields<'circular' | 'linear', UnvalidatedFields<'config'>>} */ (data.modes)
      ?.[storedRequest?.mode === 'linear' ? 'linear' : 'circular']?.config
    : undefined;
  const hasStoredDraft = modeScopedSession
    ? isPlainObject(committedSliceConfig)
    : Object.prototype.hasOwnProperty.call(data, 'config');
  const runtimeStoredConfig = currentSession && hasStoredDraft
    ? migrateImportedLinearTrackSlots(
        migrateImportedCircularTrackSlots(modeScopedSession ? committedSliceConfig : currentStoredConfig),
        sourceSessionVersion
      )
    : data.config;
  if (currentSession) recordSessionLifecycleEvent('canonical-request-projection-start');
  // The settings-only decision of the request read is passed on explicitly (C-OD07).
  // A drawing without a request projects as a settings-only Session does: a
  // Session 51 drawing, or one of Python's Session 51 of a Session 27-30.
  const requestLess = requestRead.settingsOnly || projectsWithoutRequest(data, sourceSessionVersion);
  // Whether the opened drawing loads settings only (no record inputs, track
  // stacks or Depth fit) is asked with the file's version, which its source
  // facts name (OV-4775); another Session 51 drawing's answer is its own
  // (`storedDrawingInputsOf`).
  const settingsOnly = requestRead.settingsOnly
    || projectsWithoutRequest(data, upgrade ? upgrade.sourceFacts.version : sourceSessionVersion);
  // Kept for the Load stage that projects a Session 39's draft again (OV-1181).
  /** @type {Parameters<typeof projectCanonicalSessionRequest>[0] | null} */
  const canonicalProjectionInput = !requestLess && sourceSessionVersion >= CANONICAL_SESSION_MIN_VERSION
    ? drawingProjectionInputOf(data, {
        sourceSessionVersion,
        drawingsBand,
        currentSession,
        comparisonClassification,
        storedConfig: runtimeStoredConfig,
        hasStoredDraft,
        cardRowsAreFileRows: Boolean(upgrade?.sourceFacts.cardRowsAreFileRows),
        sessionResourceTable: currentResourceTable,
        leafReadings,
        resourceTexts
      })
    : null;
  /** @type {SessionRequestProjection | null} */
  const canonicalProjection = requestLess
    // The cast: Load read the shown mode (`readSettingsOnlyMode`, K19) and Session authority the Web
    // inventory; no step after replaces `ui.mode`.
    ? projectSettingsOnlySession(/** @type {SettingsOnlyProjectionInput} */ (data), currentResourceTable)
    : canonicalProjectionInput && projectCanonicalSessionRequest(canonicalProjectionInput);
  return {
    upgrade, data, storedRequest, comparisonClassification, modeScopedSession, hasStoredDraft, runtimeStoredConfig,
    requestLess, settingsOnly, canonicalProjectionInput, canonicalProjection
  };
};

/**
 * The parts `readSessionImportParts` read, with the places of the rings the request's reader dropped
 * (`readStoredRenderRequest`) left out of the bindings, as the writer pairs the request's rings and the table places by
 * position (OV-4610, OV-4612): what a Session 31-39's draft is read over.
 * @param {Awaited<ReturnType<typeof readSessionImportParts>>} read
 * @returns {Awaited<ReturnType<typeof readSessionImportParts>>}
 */
const withRequestRingBindings = (read) => {
  const { data, requestRead: { droppedRings } } = read;
  const { webFiles } = /** @type {{ webFiles?: unknown }} */ (data);
  if (droppedRings.length === 0 || !isPlainObject(webFiles) || !isPlainObject(webFiles.bindings)) return read;
  // A Session 31-39's webFiles: open, unlike a Session 51 project's (SessionCheckedProjectWebFiles).
  /** @type {Record<string, unknown>} */
  const readWebFiles = { ...webFiles, bindings: withoutDroppedRingPlaces(webFiles.bindings, droppedRings) };
  return { ...read, data: { ...data, webFiles: readWebFiles } };
};

/**
 * A Session 31-39's draft as Load reads it, as the Load before the Worker
 * route read it (OV-2011): its committed request's projection owns the drawn
 * values, the draft keeps the state the request does not hold, and its rules
 * keep their provenance. Python converts the read draft.
 * @param {SessionRequestProjection} projection
 * @param {unknown} storedConfig The stored draft (unvalidated).
 * @param {boolean} keepsOtherMode `keepsOtherModeDraft`: the fields the other
 *   mode owns (`OTHER_MODE_OWN_FIELDS`) are the stored draft's, not the projection's.
 * @returns {Record<string, unknown>}
 */
const readDraftOverCommittedRequest = (projection, storedConfig, keepsOtherMode) => {
  /** @type {Record<string, unknown>} */
  const read = withCurrentLinearLabelVisibility({
    ...restoreStoredNonCanonicalConfig(
      projection.config,
      storedConfig,
      { hasCanonicalProteinPipeline: Boolean(projection.pipelineState), ringTables: projection.files.c_conservation_blasts ?? [] }
    ),
    rules: applySpecificRuleProvenance(
      projection.config.rules,
      /** @type {UnvalidatedFields<'rules'>} */ (storedConfig)?.rules
    )
  });
  // The record layout is the draft's only when the stored draft holds one
  // (OV-2048): Python's comparison migration reads its presence as "the Web
  // wrote this draft", as the old Load read the stored draft.
  if (!isPlainObject(/** @type {UnvalidatedFields<'linearRecordLayout'>} */ (storedConfig)?.linearRecordLayout)) {
    delete read.linearRecordLayout;
  }
  if (!keepsOtherMode) return read;
  // A schema-2 Session's other-mode setting as Load read it while the Web
  // promotion rebuilt its draft from the request: the stored tick font of a
  // Linear request (OV-2075). It leaves with this first pass.
  const mode = /** @type {DiagramMode} */ (projection.mode);
  return /** @type {Record<string, unknown>} */ (withFieldsFrom(read, storedConfig, OTHER_MODE_OWN_FIELDS[mode].filter((at) => at === 'adv.tick_label_font_size')));
};

/**
 * @param {SessionEnvelope} stored The document as the file holds it (`restoresNothing`).
 * @param {SessionChecked} sessionData The document `readSessionDocument` read.
 * @param {LoadRepair[]} repairs Collects what Load cannot restore.
 * @param {readonly ResultSetPath[]} uncomposedSets The sets whose Results the composition transform could not compose.
 * @param {ResultSvgReader} svgs As `readSessionImportParts`.
 * @param {SourceFacts} [drawingsSourceFacts] As `readSessionImportParts`.
 */
const preflightSessionImport = async (stored, sessionData, repairs, uncomposedSets, svgs, drawingsSourceFacts) => {
  const read = await readSessionImportParts(stored, sessionData, repairs, uncomposedSets, svgs, drawingsSourceFacts);
  const {
    sourceSessionVersion, drawingsBand, openedDrawingAt, currentSession, adoptedSession,
    currentResourceTable, validatedFeatureCatalog, setCatalogs, normalizedEditorState
  } = read;
  const {
    upgrade, data, storedRequest, comparisonClassification, modeScopedSession, hasStoredDraft, runtimeStoredConfig,
    requestLess, settingsOnly, canonicalProjectionInput, canonicalProjection
  } = readCommittedRequestProjection(read, sessionData, repairs);
  // The preflight reads a Session 46-50: a Session 27-44 arrives as
  // Python's Session 51 (its own file was read before the conversion, and a
  // Session 31-39's draft over its request there).
  if (!modeScopedSession || !upgrade) throw SESSION_FIELDS_ERROR();
  repairs.push(...(canonicalProjection?.legacyTableRepairs || []));
  if (currentSession) recordSessionLifecycleEvent('canonical-request-projection-end');
  // Each slice is a current-writer draft of its own mode; the committed
  // mode's draft is its slice over its request's projection.
  // `readSessionDocument` read each slice's keys and kinds; the reader table reads its settings.
  recordSessionLifecycleEvent('current-draft-validation-start');
  let restoredConfig = canonicalProjection && !requestLess
    ? overlayModeSliceConfig(canonicalProjection, runtimeStoredConfig, {
      ui: data.ui, request: storedRequest, resources: data.resources, resourceTexts: read.resourceTexts
    })
    : null;
  if (restoredConfig) {
    // As for Sessions 40-44: the stored draft owns the active controls and the
    // projection fills only what it omits.
    const restoredDomains = CURRENT_WRITER_ACTIVE_CONFIG_DOMAINS
      .filter((domain) => isPlainObject(runtimeStoredConfig) && Object.hasOwn(runtimeStoredConfig, domain));
    recordStructuralMetric('currentWriterActiveConfigRestoreCount', 1, { domains: restoredDomains });
    recordStructuralMetric('activeConfigCanonicalOverwriteCount', 0, { domains: restoredDomains });
  }
  recordSessionLifecycleEvent('current-draft-validation-end');
  restoredConfig = withSavedDefinitionAlignment(restoredConfig);
  const unmanagedConfigValidation = canonicalProjection
    ? unmanagedConfigValidationOf(canonicalProjection.mode, currentSession && hasStoredDraft ? runtimeStoredConfig : null, storedRequest)
    : null;
  if (currentSession) recordSessionLifecycleEvent('artifact-projection-start');
  const projectionResult = canonicalProjection
    ? (() => {
        const artifactState = projectArtifactState(data);
        if (currentSession) artifactState.editorState = normalizedEditorState;
        return {
          documentMetadata: projectDocumentMetadata(data),
          renderState: {
            mode: canonicalProjection.mode,
            inputType: canonicalProjection.inputType,
            config: restoredConfig,
            semanticFeatureState: canonicalProjection.semanticFeatureState
          },
          editorMetadata: projectWebOnlyEditorMetadata(data),
          artifactState,
          restoredFiles: canonicalProjection.files,
          validatedFeatureCatalog
        };
      })()
    : null;
  if (currentSession) recordSessionLifecycleEvent('artifact-projection-end');
  const document50 = drawingsBand ? upgrade.document : null;
  return {
    data,
    sourceSessionVersion,
    // Sessions 27-47 keep protein results in the drawn frame (a Session 27-44
    // until Python converts it, B2d-4); a Session 51 holds none.
    /** @type {ProteinFrameSource} */
    proteinFrameSource: {
      version: sourceSessionVersion, inDrawnFrame: upgrade.sourceFacts.proteinResultsInDrawnFrame
    },
    canonicalProjection,
    canonicalProjectionInput,
    restoredConfig,
    projectionResult,
    adoptedCanonicalSession: adoptedSession?.canonical || null,
    currentResourceTable,
    setCatalogs,
    comparisonClassification,
    unmanagedConfigValidation,
    requestLess,
    settingsOnly,
    upgrade,
    // Each other Session 51 drawing's inputs, by drawing ID.
    storedDrawingInputs: new Map(document50 && upgrade ? document50.drawings.filter((entry) => entry !== openedDrawingOf(document50))
      .map((entry) => [/** @type {DrawingId} */ (entry.id), storedDrawingInputsOf(document50, entry, currentResourceTable, upgrade.sourceFacts, read.leafReadings, read.resourceTexts)]) : []),
    openedDrawingAt,
    // The drawing whose set Load projects: a Session 51's opened drawing.
    projectedDrawingId: drawingsBand ? /** @type {DrawingId} */ (openedDrawingOf(/** @type {Session51} */ (/** @type {unknown} */ (sessionData))).id) : null
  };
};

// The opened drawing's input inventory: a Session 46-50's is the part of its
// one inventory the 51 document gives that drawing (`drawingViewOf`), as each
// stored set's is, so a later projection of the committed request reads it
// with the drawing's input slot (`circularSources`, `linearSeqs`); any other
// Session's is its own (`webFiles`).
/**
 * @param {number} sourceVersion @param {Session51} upgraded @param {string} drawingId @param {unknown} webFiles
 * @returns {unknown}
 */
const openedDrawingWebFiles = (sourceVersion, upgraded, drawingId, webFiles) => {
  const entry = versionKeepsModeSlices(sourceVersion) && !versionHoldsDrawings(sourceVersion)
    ? upgraded.drawings.find((item) => item.id === drawingId) : undefined;
  return entry ? drawingViewOf(upgraded, entry).webFiles : webFiles;
};
// The committed copy of the opened drawing with its own inventory stays
// adopted, so Save keeps its resource ids (OV-NEW-3).
/**
 * @template {object} T
 * @param {T | null} committed @param {unknown} openedWebFiles @param {unknown} sessionWebFiles
 * @returns {T | null}
 */
const openedCommittedSession = (committed, openedWebFiles, sessionWebFiles) => {
  if (!committed || openedWebFiles === sessionWebFiles) return committed;
  const opened = { ...committed, webFiles: openedWebFiles };
  adoptRuntimeCanonicalSession(opened);
  return opened;
};

// The stroke and color edits the saved Results of `mode` show (its Session 46
// slice, else the flat draft) and the values the Session kept as Python's
// (`setEditorState`: the set's own editor state). Load records Python's values
// from them on a Result of a Session that saved no such records. `rules` are
// the color rules the mode's drawing loads, as saved: Load names the rule rows
// of a Result an older build saved by their captions (D-19), read as the
// drawing reads them (`savedSpecificRules`). Whether the listed rows stand in
// an order of the user's own is read from them against the inventory, for a
// Session that recorded no `orderEdited` (`readStoredDrawingDraft`).
/**
 * @param {Record<string, any>} data
 * @param {'circular' | 'linear'} mode
 * @param {unknown} setEditorState
 * @param {number} sessionVersion The version of the Session `data` (the shape Load reads it in).
 * @param {SourceFacts} sourceFacts The source facts of the file `data` came from.
 * @param {SavedDrawnResults} drawn What the saved Results draw, Python's rows of each, and the type colors they were
 *   drawn in, in which their rule rows are keyed (`savedDrawnResults`).
 * @param {unknown} [storedRules]
 * @param {() => readonly Readonly<Record<string, string>>[]} [typeColors] The type colors of the drawing the rules
 *   are of (`storedTypeColors`), which read an older Reset fill color rule (`savedSpecificRules`).
 * @returns {SavedResultEdits}
 */
export const savedResultEdits = (data, mode, setEditorState, sessionVersion, sourceFacts, drawn, storedRules, typeColors) => {
  // An entry that is no object is no rule (the rules' reader drops it, listed).
  const rules = Array.isArray(storedRules) ? storedRules.filter(isPlainObject) : [];
  const slice = versionKeepsModeSlices(sessionVersion)
    ? data.modes?.[mode]
    : { editorState: data.editorState, features: data.features };
  const edits = normalizeEditorStateData(isPlainObject(slice?.editorState) ? slice.editorState : {});
  const kept = normalizeEditorStateData(isPlainObject(setEditorState) ? /** @type {Record<string, any>} */ (setEditorState) : {});
  const legendRekeys = savedLegendRekeys(rules, kept.legend, drawn);
  const legend = rekeyLegendRecords({
    entries: [...edits.legend.entries, ...edits.legend.dormantEntries],
    colorOverrides: edits.legend.colorOverrides,
    strokeOverrides: edits.legend.strokeOverrides,
    originalColors: kept.legend.originalColors,
    originalOrder: kept.legend.originalOrder
  }, legendRekeys);
  return {
    featureColorOverrides: savedFeatureColorEdits(cloneJsonObject(slice?.features?.featureColorOverrides)),
    featureStrokeOverrides: edits.featureStrokes.overrides,
    legendEntries: legend.entries,
    legendColorOverrides: legend.colorOverrides,
    legendStrokeOverrides: legend.strokeOverrides,
    originalLegendColors: legend.originalColors,
    originalLegendOrder: legend.originalOrder,
    listedOrderEdited: isLegendOrderEdited(
      rekeyLegendRecords({ entries: edits.legend.entries }, legendRekeys).entries, legend.originalOrder
    ),
    rules: savedSpecificRules(rules, typeColors),
    palette: drawn.palette,
    legendRekeys,
    mode,
    resultsRecordPythonPaint: sourceFacts.resultsRecordPythonPaint,
    featureOverrides: featureOverridesForState(slice?.features?.featureOverrides)
  };
};

/**
 * What the saved Results of a drawing draw, in which Load keys their rule rows (`savedDrawnResults`): each Result's
 * rendered features (its catalog's feature state, `renderedFeaturesByResult`; none for a Result without a catalog),
 * Python's rows of each Result (`pythonRowsByResult`), and the type colors they were drawn in (`storedFeatureColors`).
 * @typedef {Pick<DrawingResults, 'renderedFeaturesByResult' | 'palette'>
 *   & Required<Pick<DrawingResults, 'pythonRowsByResult'>>} SavedDrawnResults
 */

/**
 * What a drawing without Results draws, in the type colors `palette`: one Result of no feature and no row.
 * @param {SavedDrawnResults['palette']} palette
 * @returns {SavedDrawnResults}
 */
const withoutSavedResults = (palette) => ({ renderedFeaturesByResult: NO_RESULT_FEATURES, pythonRowsByResult: NO_RESULT_ROWS, palette });

/**
 * What a drawing's saved Results draw, read where Load holds them as stored: each Result's rendered features by index
 * (`rendered`, the catalog's feature state; none without a catalog), Python's rows of each Result read from its SVG
 * by the Load's reader (`svgs.rowsOf`, as Generate reads a drawing's Results; parsed only when a key reads them), and
 * the type colors.
 * @param {readonly { content?: unknown }[]} results
 * @param {SavedDrawnResults['renderedFeaturesByResult'] | null} rendered
 * @param {SavedDrawnResults['palette']} palette
 * @param {ResultSvgReader} svgs
 * @returns {SavedDrawnResults}
 */
const savedDrawnResults = (results, rendered, palette, svgs) => (results.length === 0
  ? withoutSavedResults(palette)
  : {
      renderedFeaturesByResult: results.map((_, index) => (rendered ? rendered[index] : undefined)),
      pythonRowsByResult: svgs.rowsOf(results),
      palette
    });

// The rule rows whose key the reading of the saved captions `rules` changes
// (F2), allocated over the inventory a saved Result set kept (`kept`: the
// shown Result's; none for a mode without a Result) and, in each Result alone
// (`resultLegendRowContexts`), over Python's rows of that Result and what it
// draws (`drawn`): the re-keys of every Result, the first Result that re-keys
// a row giving its key.
/**
 * @param {unknown} rules
 * @param {{ originalOrder: readonly PythonLegendKey[] }} kept
 * @param {SavedDrawnResults} drawn
 * @returns {Map<PythonLegendKey, PythonLegendKey>}
 */
const savedLegendRekeys = (rules, kept, drawn) => {
  const contexts = resultLegendRowContexts({ rules: Array.isArray(rules) ? rules : [], originalLegendOrder: kept.originalOrder }, drawn);
  /** @type {Map<PythonLegendKey, PythonLegendKey>} */
  const rekeys = new Map();
  for (const context of contexts) {
    for (const [from, to] of savedRuleRowRekeys(context)) if (!rekeys.has(from)) rekeys.set(from, to);
  }
  return rekeys;
};

// The Results of one drawing's saved Result set of a current Session,
// admitted with that set's catalog in its mode.
/**
 * A Result that `legacy.applies` to (no composition metadata: a Session 40
 * Result of main 8228ffab or 7aad9e3e, OV-273) takes `legacy.transform`, the
 * transform of a pre-40 Result; every other Result is admitted as written.
 * `displayChecks`: the checks the drawing's display runs on its Results; one
 * that throws drops the set (A20, OV-4564); null for the stored figure.
 * @param {SvgResultCandidate[]} logicalResults
 * @param {{ featureCatalog: FeatureCatalog, mode: 'circular' | 'linear', selectedFeatureTypes: readonly string[] | null | undefined,
 *   savedEdits: SavedResultEdits | null, legacy?: LegacyResultNormalization | null, displayChecks: SavedResultDisplayChecks | null }} set
 */
const admitLoadedSetResults = (logicalResults, { featureCatalog, mode, selectedFeatureTypes, savedEdits, legacy = null, displayChecks }) => {
  const catalogAdmission = admitFeatureCatalog(featureCatalog, logicalResults, { adopt: true, mode });
  const labelSources = labelSourceTextsByResult(savedEdits?.featureOverrides, (row) => featureRowTargets(catalogAdmission, row));
  return admitCurrentSessionResults(
    createCurrentSessionResultSource(logicalResults, catalogAdmission),
    { mutationPlan: createSavedResultPlan(logicalResults, catalogAdmission, savedEdits, legacy, labelSources), selectedFeatureTypes, displayChecks }
  );
};

// One drawing's saved Result set of a current Session as the artifact slot
// of that drawing, built off-line during
// Load: its Results as Load admitted them with its catalog, its request adopted
// as that mode's committed Session over the shared resource table, and its
// match-sequence sources.
/**
 * One saved Result set as Load reads it: a drawing's entry of the 50
 * document, or the committed set as Load projected it.
 * @typedef {{ renderRequest: Record<string, any>, results: Record<string, any>[], editorState?: unknown,
 *   ui?: unknown, runMetadata?: unknown, proteinIdentityManifest?: unknown }} LoadedResultSet
 *   `proteinIdentityManifest`: the drawing's own, unvalidated (D-197).
 */
/**
 * @param {LoadedResultSet} set
 * @param {{ drawing: DrawingIdentity, at: ResultSetPath, featureCatalog: FeatureCatalog, admittedResults: Record<string, any>[],
 *   savedEdits?: SavedResultEdits | null,
 *   resources: Record<string, any>,
 *   resourceTable: any, webFiles: any, retainedBytes: number,
 *   repairs: LoadRepair[] | null, conservationPairs: ConservationPairs }} options `drawing` is the Load's drawing of the set (its slot's ID);
 *   `at` is where the file holds the set, for its repair rows; `repairs` collects what Load cannot restore of the set's editor state;
 *   `conservationPairs` are the hash pairs of the set's request (those of the entries the file wrote into its drawing).
 */
const buildLoadedArtifactSlot = (set, {
  drawing, at, featureCatalog, admittedResults: results, savedEdits = null, resources, resourceTable,
  webFiles, retainedBytes, repairs, conservationPairs
}) => {
  const mode = set.renderRequest.mode === 'linear' ? 'linear' : 'circular';
  const features = featureStateFromCatalog(featureCatalog, { mode });
  const editorState = normalizeEditorStateData(
    isPlainObject(set.editorState) ? /** @type {Record<string, any>} */ (set.editorState) : {},
    { featureCatalog, ...(repairs ? { repairs, path: `${at}editorState` } : {}) }
  );
  // The set's generated inventory and colors under the keys its rows have after Load (F2).
  const keptLegend = rekeyLegendRecords(editorState.legend, savedEdits?.legendRekeys ?? new Map());
  const ui = isPlainObject(set.ui) ? /** @type {Record<string, any>} */ (set.ui) : {};
  const runMetadata = isPlainObject(set.runMetadata) ? /** @type {Record<string, any>} */ (set.runMetadata) : {};
  const generatedLegend = readLegendPositionOfMode(ui.generatedLegendPosition, mode, `${at}ui.generatedLegendPosition`);
  repairs?.push(...generatedLegend.repairs, ...sessionUiFieldRepairs(ui, `${at}ui`));
  // The set's Linear request owns the drawing's alignment plan and record
  // translations, admitted as the request projection admits them (OV-3532).
  const layout = canonicalLinearRecordLayout(set.renderRequest);
  return createArtifactSlot({
    drawing,
    values: {
      results,
      selectedResultIndex: Number.isInteger(ui.selectedResultIndex) && ui.selectedResultIndex >= 0
        ? Math.min(ui.selectedResultIndex, Math.max(0, results.length - 1)) : 0,
      featureCatalog,
      extractedFeatures: features.extractedFeatures || [],
      biologicalFeatures: features.biologicalFeatures || [],
      featureRecordIds: features.featureRecordIds || [],
      orthogroups: features.orthogroups || [],
      featureOrthogroupIndex: features.featureOrthogroupIndex || new Map(),
      collinearGroups: features.collinearGroups || [],
      trackSlotResolvedGeometry: cloneJsonData(runMetadata.trackSlotGeometry ?? null),
      annotationWarnings: cloneJsonData(runMetadata.annotationWarnings || []),
      featureIdentityNotices: cloneJsonData(runMetadata.featureIdentityNotices || []),
      comparisonWarnings: cloneJsonData(runMetadata.comparisonWarnings || []),
      generatedLegendPosition: generatedLegend.value,
      generatedMultiRecordCanvas: truthy(ui.generatedMultiRecordCanvas).value,
      generatedCircularPlotTitlePosition: readGeneratedCircularPlotTitlePosition(ui.generatedCircularPlotTitlePosition, ui).value,
      appliedPaletteName: String(ui.appliedPaletteName || 'default'),
      appliedPaletteColors: cloneColors(readPaletteColors(ui.appliedPaletteColors).value),
      similarityAlignmentPlan: layout.similarityAlignment,
      similarityAlignmentResetReceipt: editorState.alignmentResetReceipt ?? null,
      linearRecordTranslations: layout.recordTranslations,
      originalSvgStroke: editorState.originalSvgStroke,
      // The set's own manifest, adopted once it validates (D-197).
      proteinIdentityManifest: loadedProteinIdentityManifest(set.proteinIdentityManifest, { adoptCurrent: true })
    },
    legend: keptLegend,
    // The artifact's committed request, as `canonicalRenderArtifactOwner` restores it.
    runtimeState: { canonical: /** @satisfies {CanonicalArtifactState} */ ({
      committedCanonicalSession: adoptRuntimeCanonicalSession({
        renderRequest: set.renderRequest, resources, webFiles: isPlainObject(webFiles) ? webFiles : {}
      }),
      activeSessionResourceTable: resourceTable,
      conservationPairs
    }) },
    retainedBytes
  });
};

// A saved layout owner (current or legacy ui fields) wins; without one, a
// canonical Session takes the layout projected from its committed request
// (`restoredLayoutPreferences`).
/**
 * @param {DrawingState} drawing
 * @param {Record<string, unknown> | null} [ui] A saved `ui` object, unvalidated.
 * @param {{ projected?: StoredLayoutPreferences | null }} [options] The layout projected from the committed request.
 */
const restoreLayoutPreferences = (drawing, ui = {}, { projected = null } = {}) => {
  SETTINGS_SLICE.install(drawing.slices.settings, { layoutPreferences: normalizeLayoutPreferences(restoredLayoutPreferences(ui, {
    mode: state.mode.value,
    multiRecord: Boolean(drawing.form.multi_record_canvas),
    projected,
    active: { legend: drawing.form.legend, plotTitlePosition: drawing.adv.plot_title_position }
  })) });
};

// The draft fields a label fit row may write: the fields of the config paths
// `gbdraw/labels/fit.py` names for the rows (the label settings, the feature
// overlap switch of "separate overlapping features", LP-D52, the Circular
// definition font of "smaller definition font", D-12, and the Center Reserved
// Radius of "narrow the inside tracks", PD-OI-097), never a feature-slot
// input (R10).
/** @type {Readonly<Record<string, (adv: Record<string, unknown>, value: number | string | boolean) => void>>} */
const LABEL_FIT_ADV_WRITERS = Object.freeze({
  outer_label_x_offset: (adv, value) => { adv.outer_label_x_offset = value; },
  outer_label_y_offset: (adv, value) => { adv.outer_label_y_offset = value; },
  label_font_size: (adv, value) => { adv.label_font_size = value; },
  circular_label_spacing: (adv, value) => { adv.circular_label_spacing = value; },
  circular_label_placement: (adv, value) => { adv.circular_label_placement = value; },
  resolve_overlaps: (adv, value) => { adv.resolve_overlaps = value; },
  def_font_size: (adv, value) => { adv.def_font_size = value; },
  center_reserved_radius: (adv, value) => { adv.center_reserved_radius = value; }
});
/** @type {Readonly<Record<string, (form: Record<string, unknown>, value: string) => void>>} */
const LABEL_FIT_FORM_WRITERS = Object.freeze({
  labels_mode: (form, value) => { form.labels_mode = value; }
});

// Settings a label fit row gives by config path (LP-D43) and by request track
// option go into the drawing's draft through the request mapping, so the next
// Generate sends exactly them. A path or option the mode does not manage, or
// one that is not a label fit setting, is an UNKNOWN_CONFIG_PATH error and
// writes nothing.
/**
 * @param {DrawingState} drawing
 * @param {Readonly<Record<string, number | string | boolean>>} values
 * @param {'circular' | 'linear'} mode
 * @param {Readonly<LabelFitTrackOptions>} [trackOptions] The row's request track options; none by default.
 */
export const applyLabelFitValues = (drawing, values, mode, trackOptions = {}) => {
  const fields = draftFieldsForConfigValues(values, mode, drawing.adv, trackOptions);
  const form = Object.entries(fields.form);
  const adv = Object.entries(fields.adv);
  if (!form.every(([field]) => Object.hasOwn(LABEL_FIT_FORM_WRITERS, field))
    || !adv.every(([field]) => Object.hasOwn(LABEL_FIT_ADV_WRITERS, field))) {
    throw diagnosticError('INPUT_INVALID', { field: 'configOverrides', reason: 'UNKNOWN_CONFIG_PATH' });
  }
  form.forEach(([field, value]) => LABEL_FIT_FORM_WRITERS[field](drawing.form, value));
  adv.forEach(([field, value]) => LABEL_FIT_ADV_WRITERS[field](drawing.adv, value));
};

/**
 * A Linear drawing's Similarity alignment plan and record translations: artifact
 * slot values of the drawing (OV-3532), not settings.
 * @typedef {{ similarityAlignmentPlan: CanonicalSimilarityAlignmentPlan | null,
 *   linearRecordTranslations: CanonicalLinearRecordTranslation[] }} DrawingAlignment
 */
/**
 * The alignment an older draft's layout holds (a Session 46-50 slice, a
 * request projection, a legacy configuration), read with the readers Load
 * lists their losses with; a Circular drawing has none.
 * @param {DiagramMode} mode
 * @param {Record<string, unknown>} config
 * @returns {DrawingAlignment}
 */
const draftAlignmentOf = (mode, config) => {
  const layout = mode === 'linear' ? readPlainObject(config.linearRecordLayout).value : {};
  return {
    similarityAlignmentPlan: readSimilarityAlignment(layout.similarityAlignment).value,
    linearRecordTranslations: readRecordTranslations(layout.recordTranslations).value
  };
};
/**
 * Installs the shown drawing's alignment, which the displayed artifact holds.
 * @param {DrawingAlignment} alignment
 */
const installShownAlignment = ({ similarityAlignmentPlan, linearRecordTranslations }) => {
  state.similarityAlignmentPlan.value = similarityAlignmentPlan;
  state.linearRecordTranslations.value = linearRecordTranslations;
};
/**
 * Session Load: each loaded Linear drawing's alignment plan and record
 * translations are its own (OV-3532). A drawing with a Result set has its
 * request's in its slot (`buildLoadedArtifactSlot`); the committed set's
 * drawing has its request projection's, and another drawing its draft's. The
 * shown drawing's are the page's unless a slot opens; a drawing not shown whose
 * draft holds some keeps them in a slot of its own without a Result.
 * @param {{ committed: readonly DrawingState[], shownDrawing: DrawingState, opensSlot: boolean,
 *   committedSetDrawingId: DrawingId, committedLayout: CanonicalLinearLayout | null,
 *   setDrawingIds: ReadonlySet<DrawingId>, draftAlignments: ReadonlyMap<DrawingId, DrawingAlignment> }} loaded
 * @returns {Readonly<ArtifactSlot>[]} The slots of the drawings not shown that only an alignment fills.
 */
const installLoadedAlignments = ({
  committed, shownDrawing, opensSlot, committedSetDrawingId, committedLayout, setDrawingIds, draftAlignments
}) => {
  /** @param {DrawingState} drawing @returns {DrawingAlignment} */
  const alignmentOf = (drawing) => (drawing.id === committedSetDrawingId && drawing.mode === 'linear' && committedLayout
    ? {
        similarityAlignmentPlan: cloneJsonData(committedLayout.similarityAlignment ?? null),
        linearRecordTranslations: cloneJsonData(committedLayout.recordTranslations ?? [])
      }
    : /** @type {DrawingAlignment} */ (draftAlignments.get(drawing.id)));
  if (!opensSlot) installShownAlignment(alignmentOf(shownDrawing));
  return committed.filter((drawing) => drawing !== shownDrawing && !setDrawingIds.has(drawing.id))
    .map((drawing) => ({ drawing, values: alignmentOf(drawing) }))
    .filter(({ values }) => values.similarityAlignmentPlan !== null || values.linearRecordTranslations.length > 0)
    .map((slot) => createArtifactSlot(slot));
};

// Captured or stored settings (History Undo and Redo, the failed Session Load
// rollback, a settings-only Session) pass `resolveTrackPlacements: false`: the
// track stacks are installed as given, so unset slot sides, lane directions,
// and axis indexes stay unset (R11). Load applies a file's settings with the
// readers it listed their losses with before its dialog (`configFieldRepairs`).
/**
 * @param {DrawingState} drawing
 * @param {Record<string, unknown>} data
 * @param {{ resolveTrackPlacements?: boolean, captured?: boolean }} [options] `captured`:
 *   settings the app wrote (`applyCapturedConfigData`).
 */
const applyConfigData = (drawing, data, { resolveTrackPlacements = true, captured = false } = {}) => {
  const mode = drawing.mode;
  // The execution settings of a Session 44 or older draft or of a request
  // projection are app-level (`state.losatExecution`); the drawing keeps the
  // search settings. A group of no object holds none.
  const losat = readPlainObject(data.losat).value;
  const executionFields = LOSAT_EXECUTION_FIELDS.filter((field) => Object.hasOwn(losat, field));
  if (executionFields.length) {
    applyLosatExecutionData(Object.fromEntries(executionFields.map((field) => [field, losat[field]])));
  }
  // The stored settings' merge and readers (Load lists what they cannot restore first).
  const { arrowRatios } = installStoredSettings(drawing, data, mode, { captured });
  if (arrowRatios) Object.assign(drawing.adv, arrowRatios);
  const linearLayout = readPlainObject(data.linearRecordLayout).value;
  SETTINGS_SLICE.install(drawing.slices.settings, {
    unmanagedConfigOverrides: readPlainObject(data.unmanagedConfigOverrides).value,
    recordDisplayDrafts: readRecordDisplayDrafts(data.recordDisplayDrafts).value,
    // Omitted: every record is drawn.
    recordsOff: recordsOffReader(mode)(data.recordsOff).value,
    // Omitted: no card names records of its file (a Session never holds them; a projection and a History step do).
    recordsNamed: readNamedCardRecords(data.recordsNamed),
    // Omission takes the fresh default in every Session version.
    linearRecordLayoutEnabled: readLinearRecordLayoutEnabled(linearLayout.enabled).value,
    linearRecordGap: readLinearRecordGap(linearLayout.recordGap).value,
    linearRecordRows: readLinearRecordRows(linearLayout.rows).value,
    linearComparisonPlan: normalizeLinearComparisonPlan(data.linearComparisonPlan || createDefaultLinearComparisonPlan()),
    losatProgram: data.losatProgram ? readLosatProgram(data.losatProgram).value : undefined
  });
  FEATURE_EDITS_SLICE.install(drawing.slices.featureEdits, {
    // The reader keeps the placement rows of this mode (the cast).
    featurePlacementOverrides: /** @type {FeaturePlacementDraft} */ (featurePlacementsReader(mode)(data.featurePlacementOverrides).value)
  });
  ANNOTATION_SETS_SLICE.install(drawing.slices.annotationSets, { annotationSets: readAnnotationSets(data.annotationSets).value });
  // The record translations and alignment plan an older draft's layout
  // holds are the drawing's artifact values: its caller installs them
  // (`draftAlignmentOf`), and a History config step leaves them (OV-383).
  drawing.importedComparisonIntent.action = readImportedComparisonAction(readPlainObject(data.importedComparisonResolution).value.action).value;
  drawing.form.plot_title = String(drawing.form.plot_title || '');
  // `form.legend` and `adv.plot_title_position` are accessors over
  // `layoutPreferences` (state.js) whose setters normalize a merged value.
  // Writing the resolved value back would only pin an unset Circular
  // multi-record preference, so neither is rewritten here.
  drawing.adv.circular_track_slots_schema_version = CIRCULAR_TRACK_SLOT_SCHEMA_VERSION;
  drawing.adv.circular_track_slots_enabled = drawing.adv.circular_track_slots_enabled === true;
  if (resolveTrackPlacements) {
    const stacks = resolvedTrackStacks(drawing.adv, drawing.form);
    drawing.adv.circular_track_slots_axis_index = stacks.circularAxis;
    drawing.adv.circular_track_slots.splice(0, drawing.adv.circular_track_slots.length, ...stacks.circularSlots);
    drawing.adv.linear_track_slots_schema_version = LINEAR_TRACK_SLOT_SCHEMA_VERSION;
    drawing.adv.linear_track_slots_enabled = drawing.adv.linear_track_slots_enabled === true;
    drawing.adv.linear_track_slots_axis_index = stacks.linearAxis;
    drawing.adv.linear_track_slots.splice(0, drawing.adv.linear_track_slots.length, ...stacks.linearSlots);
  } else {
    // The merge installs the caller's slot objects; copy them so a later edit
    // never writes into a History entry or another caller-owned snapshot.
    ['circular_track_slots', 'linear_track_slots'].forEach((key) => {
      drawing.adv[key].splice(0, drawing.adv[key].length, ...cloneJsonData(drawing.adv[key]));
    });
  }
  if (typeof data.paletteInstantPreviewEnabled === 'boolean') {
    state.paletteInstantPreviewEnabled.value = data.paletteInstantPreviewEnabled;
  }
  const importedPalette = readPalette(data.palette).value || undefined;
  const paletteName = importedPalette ?? drawing.selectedPalette.value;
  const storedColors = readPlainObject(data.colors).value;
  // Without colors of its own, the drawing takes its palette's colors.
  let colors = paletteColorsFromDefinitions(paletteName) || undefined;
  if (hasColorEntries(storedColors)) {
    colors = normalizePaletteColors({ ...(data.colorsAreOverrides ? colors : {}), ...normalizeColorMap(storedColors) });
  }
  PALETTE_SLICE.install(drawing.slices.palette, { selectedPalette: importedPalette, currentColors: colors });

  const storedRules = readColorRules(data.rules);
  if (!storedRules.kept) {
    replaceColorRules(drawing.slices.colorRules, storedRules.value);
  }
  if (Object.prototype.hasOwnProperty.call(data, 'qualifierPriorityRules')) {
    replaceQualifierPriorityRules(drawing, data.qualifierPriorityRules);
  } else if (Object.prototype.hasOwnProperty.call(data, 'priorityRules')) {
    replaceQualifierPriorityRules(drawing, data.priorityRules);
  }
  const storedWhitelist = readWhitelistRules(data.whitelist);
  LABEL_TABLES_SLICE.install(drawing.slices.labelTables, {
    filterMode: data.filterMode ? readFilterMode(data.filterMode).value : undefined,
    manualWhitelist: storedWhitelist.kept ? undefined : storedWhitelist.value,
    manualBlacklist: data.blacklistText === undefined ? undefined : readBlacklistText(data.blacklistText).value
  });
  // Absent before Session 48: no file's colors or words to take back (OV-1280).
  SETTINGS_SLICE.install(drawing.slices.settings, { fileImports: readFileImports(data.fileImports).value });
  drawing.circularConservation.labels = String(drawing.circularConservation.labels || '');
  const webEdits = readPlainObject(data.webEdits).value;
  GROUP_NAMES_SLICE.install(drawing.slices.groupNames, {
    ...(Object.hasOwn(webEdits, 'orthogroupNameOverrides')
      ? { orthogroupNameOverrides: cloneStringMap(webEdits.orthogroupNameOverrides) } : {}),
    ...(Object.hasOwn(webEdits, 'orthogroupDescriptionOverrides')
      ? { orthogroupDescriptionOverrides: cloneStringMap(webEdits.orthogroupDescriptionOverrides) } : {}),
    // Absent in older Sessions: no dormant names (D-21).
    orthogroupDormantOverrides: normalizeOrthogroupDormantOverrides(webEdits.orthogroupDormantOverrides)
  });
};

/**
 * Applies captured settings (History Undo and Redo, the Load rollback): they
 * hold only values the app wrote, which `requireCurrentConfigFields` checks.
 * @param {DrawingState} drawing
 * @param {Record<string, unknown>} data
 * @param {{ resolveTrackPlacements?: boolean }} [options]
 */
export const applyCapturedConfigData = (drawing, data, options = {}) => {
  requireCurrentConfigFields(data);
  applyConfigData(drawing, data, { ...options, captured: true });
};

/** @param {DrawingState} drawing */
const restorePaletteStateAfterConfigImport = (drawing) => {
  const draftPaletteName = String(drawing.selectedPalette.value || state.appliedPaletteName.value || 'default');
  const draftColors = normalizePaletteColors(cloneColors(drawing.currentColors.value));
  const hasPreviewResults = Array.isArray(state.results.value) && state.results.value.length > 0;

  if (
    !hasPreviewResults ||
    state.paletteInstantPreviewEnabled.value ||
    draftPaletteName === String(state.appliedPaletteName.value || '')
  ) {
    state.appliedPaletteName.value = draftPaletteName;
    state.appliedPaletteColors.value = draftColors;
    clearQueuedPalette(drawing.slices.palette);
    return;
  }

  queuePalette(drawing.slices.palette, draftPaletteName, draftColors);
};

// The palette the shown Result was drawn with (an artifact value), or else
// the drawing's palette.
/**
 * @param {DrawingState} drawing
 * @param {SavedPaletteFields} [ui]
 */
const restoreAppliedPaletteFromSession = (drawing, ui = {}) => {
  const { name, colors } = savedAppliedPalette(ui, {
    name: String(drawing.selectedPalette.value || state.appliedPaletteName.value || 'default'),
    colors: normalizePaletteColors(cloneColors(drawing.currentColors.value))
  });
  state.appliedPaletteName.value = name;
  state.appliedPaletteColors.value = normalizePaletteColors(cloneColors(colors));
};

/** @param {SavedPaletteFields | undefined} ui A saved `ui`. */
const pendingPaletteName = (ui) => String(ui?.pendingPaletteName || '').trim();

// A drawing's pending palette applies only while Instant Preview is off.
/**
 * @param {DrawingState} drawing
 * @param {SavedPaletteFields} [ui]
 */
const restorePendingPaletteFromSession = (drawing, ui = {}) => {
  const draftColors = normalizePaletteColors(cloneColors(drawing.currentColors.value));
  const savedPendingPaletteName = pendingPaletteName(ui);
  const savedPendingPaletteColors = readPaletteColors(ui.pendingPaletteColors).value ?? draftColors;
  if (!state.paletteInstantPreviewEnabled.value && savedPendingPaletteName) {
    queuePalette(drawing.slices.palette, savedPendingPaletteName, normalizePaletteColors(cloneColors(savedPendingPaletteColors)));
  } else {
    clearQueuedPalette(drawing.slices.palette);
  }
};

/**
 * @template {RawSessionResourceDescriptor} D
 * @param {object} file A `File`, or another object whose bytes were read.
 * @param {D} descriptor
 * @returns {D}
 */
const cacheSerializedFileDescriptor = (file, descriptor) => {
  setResourcePayloadOwner(descriptor, file);
  return rememberFileDescriptor(file, descriptor);
};

/**
 * The descriptor of a Session resource view, under the name the view shows; null for any other value. It is the
 * view's own copy of the stored descriptor, owned by the view whatever its name, so its payload identity is the
 * view's (`getResourcePayloadIdentity`): one stored resource for views of it, the File a Generate described for its
 * views (OV-3019), and the card itself for a view of one Linear File card, even when two cards read one stored
 * resource under one name (OV-3710).
 * @param {unknown} file
 * @returns {RawSessionResourceDescriptor | null}
 */
const sessionViewDescriptor = (file) => {
  const stored = sessionResourceStoredDescriptor(file);
  if (!stored) return null;
  // A view: its name is read as an unvalidated value.
  const visibleName = String(/** @type {UnvalidatedFields<'name'>} */ (file)?.name || '').trim();
  return setResourcePayloadOwner(renamedResourceDescriptor(stored, visibleName || String(stored.name ?? '')), file);
};

/**
 * The object whose bytes a bound input file holds in the page (`storedPayloadIdentity`): the File the
 * user chose, for that File and for every view a Generate bound of it, and one stored resource for the
 * views of it that two Linear File cards read. The History file estimate counts each once (the
 * composition root gives it to `InputFileStore.estimateBytes`).
 * @param {object} file A `File` or a Session resource view.
 * @returns {object}
 */
export const inputFilePayload = (file) => storedPayloadIdentity(file);

/**
 * The descriptor of a file slot's value: the one owner of what Generate's request and a Session say of a File (its
 * name, type, size and payload), which a helper's staging of that File reads too (`requestRecordSources`, OV-3364).
 * @param {unknown} file A file slot's value: a `File` or a Session resource view. A value without bytes
 *   (a list included) is rejected by `readFileContentFacts`.
 * @returns {Promise<RawSessionResourceDescriptor | null>}
 */
export const serializeFile = async (file) => {
  if (!file) return null;
  // A view: each member is read as an unvalidated value.
  const view = /** @type {UnvalidatedFields<'name' | 'type' | 'lastModified'>} */ (file);
  const viewDescriptor = sessionViewDescriptor(file);
  if (viewDescriptor) return viewDescriptor;
  const cached = fileDescriptorOf(file);
  if (cached) return cached;
  // Known from the File's first read, so a File read before reads nothing here.
  const { byteLength } = await readFileContentFacts(/** @type {FileLike} */ (file));
  // `readFileContentFacts` resolves only for an object (or a function) with `arrayBuffer()`.
  const owner = /** @type {object} */ (file);
  // File-backed: the request and the committed Session name the File's bytes as
  // chosen (a gzip file's gzip bytes, which Python expands), which Generate
  // sends and a Session writer streams from the File's copy (`writeSessionDocumentFile`, OV-2612).
  // Awaited before the shared check, so two serializations of one File keep one descriptor.
  const viewReader = sessionResourceViewReader(file);
  const stored = viewReader ? null : await storedFileBytes(/** @type {FileLike} */ (file));
  const shared = fileDescriptorOf(owner);
  if (shared) return shared;
  recordStructuralMetric('resourceReencodeCount', 1, {
    resourceName: String(view?.name || STORED_FILE_DEFAULT_NAME)
  });
  const descriptor = fileBackedDescriptor({
    name: String(view?.name || STORED_FILE_DEFAULT_NAME),
    type: String(view?.type || ''),
    size: byteLength,
    lastModified: Number(view?.lastModified ?? Date.now())
  }, viewReader ?? describedFileReader(/** @type {FileLike} */ (file)), stored);
  return cacheSerializedFileDescriptor(owner, descriptor);
};

/**
 * What `serializeFileValue` gives for a file slot's value: the descriptor Save stores, or the list of them.
 * @typedef {RawSessionResourceDescriptor | null | SerializedFileValue[]} SerializedFileValue
 */
/**
 * The ID of every record of the file a File card's files hold some records of: a Session resource's, as Load read
 * them from the stored request (`sessionResourceSourceRecordIds`, OV-4329); null for a card of the files the user
 * chose, which are their files. A replaced file is a new File, so the IDs leave with the file they came with.
 * @param {Pick<InputFileStore, 'fileOf'>} store
 * @param {readonly (InputFileRef | null)[]} refs The card's file slots.
 * @returns {readonly string[] | null}
 */
const cardSourceRecordIds = (store, refs) => (
  refs.map((ref) => sessionResourceSourceRecordIds(store.fileOf(ref))).find((ids) => ids !== null) ?? null
);

/**
 * The descriptors of a binding's files: each ref is read through the store that names it.
 * @param {Pick<InputFileStore, 'fileOf'>} store
 * @param {BoundFileValue} value
 * @returns {Promise<SerializedFileValue>}
 */
const serializeFileValue = async (store, value) => (
  Array.isArray(value)
    ? Promise.all(value.map((item) => serializeFileValue(store, item)))
    : serializeFile(store.fileOf(/** @type {InputFileRef | null | undefined} */ (value)))
);

/**
 * What `deserializeFile` gives for a stored value: a file slot's value (`FileLike`: a `File` or a Session
 * resource view) or `null`, or a list of them for a stored list.
 * @typedef {FileLike | null | DeserializedFile[]} DeserializedFile
 */
// The `File` constructor converts its name and `type` with ToString and `lastModified` with ToNumber
// (Web IDL), so `String` and `Number` below pass the values it used before; a stored value is JSON or a
// descriptor `serializeFile` made, never a symbol or a BigInt, for which the two conversions differ.
/**
 * Whether `deserializeFile` reads a stored file entry (D-15-139): a Session
 * resource view, or a descriptor whose own `data` is base64 text or a Depth
 * payload. It decodes nothing, so Load's first reading of a Session 27-44
 * keeps the entries it reads in the stored form.
 * @param {unknown} value
 * @returns {boolean}
 */
const isReadableStoredFile = (value) => {
  if (isSessionResourceFileView(value)) return true;
  // A view: each member is tested where it is read.
  const entry = /** @type {UnvalidatedFields<'data'>} */ (value);
  if (!entry || !Object.prototype.hasOwnProperty.call(entry, 'data') || entry.data === null || entry.data === undefined) return false;
  return typeof entry.data === 'string'
    || isEncodedDepthFileEntry(/** @type {{ encoding?: unknown, data?: { schema?: unknown } | null }} */ (entry));
};

/**
 * @param {unknown} value A stored file value: a descriptor, a Session resource view, or a list of them.
 * @returns {DeserializedFile}
 */
const deserializeFile = (value) => {
  if (Array.isArray(value)) {
    return value.map((/** @type {unknown} */ item) => deserializeFile(item));
  }
  if (isSessionResourceFileView(value)) return value;
  if (!isReadableStoredFile(value)) return null;
  // A readable value that is no view is a descriptor as the Session stores it; each member is converted where it is read.
  const entry = /** @type {NonNullable<UnvalidatedFields<'data' | 'name' | 'type' | 'lastModified'>>} */ (value);
  const descriptor = /** @type {RawSessionResourceDescriptor} */ (entry);
  if (isEncodedDepthFileEntry(/** @type {{ encoding?: unknown, data?: { schema?: unknown } | null }} */ (entry))) {
    // The test above read `data.schema`; `decodeDepthText` checks every field it reads.
    const text = decodeDepthText(/** @type {DepthFilePayload} */ (entry.data));
    recordStructuralMetric('fileConstructionCount');
    return new File([text], String(entry.name || DEPTH_FILE_DEFAULT_NAME), {
      type: String(entry.type || 'text/tab-separated-values'),
      lastModified: Number(entry.lastModified ?? Date.now())
    });
  }
  // `isReadableStoredFile`: a descriptor that is no Depth payload holds base64 text.
  const bytes = base64ToBytes(/** @type {string} */ (entry.data));
  recordStructuralMetric('base64DecodeCount');
  recordStructuralMetric('decodedByteCount', bytes.byteLength);
  recordStructuralMetric('fileConstructionCount');
  const file = new File([bytes], String(entry.name || STORED_FILE_DEFAULT_NAME), {
    type: String(entry.type || 'application/octet-stream'),
    lastModified: Number(entry.lastModified ?? Date.now())
  });
  cacheSerializedFileDescriptor(file, descriptor);
  return file;
};

/**
 * The preview owner's ports that Save and a Session reset use (R1, R13).
 * @typedef {object} PreviewRuntimePorts
 * @property {() => void} clearActiveRuntime Releases the displayed Result.
 * @property {CurrentResultsPort} currentResults
 */
// Until the composition root registers the preview owner nothing is mounted,
// so the Results are current as they are.
/** @type {PreviewRuntimePorts} */
let previewRuntimePorts = { clearActiveRuntime: () => {}, currentResults: () => state.results.value };

/** @param {PreviewRuntimePorts} ports */
export const setPreviewRuntime = (ports) => {
  previewRuntimePorts = ports;
};

/**
 * The fields of a cache-info row that name a linear pair's comparison edge.
 * @typedef {Omit<LosatCacheInfoEntry, 'key' | 'filename' | 'display'>} LosatCacheInfoIdentity
 */
/** @type {readonly ('edgeKey' | 'queryUid' | 'subjectUid')[]} */
const LOSAT_CACHE_INFO_STRING_FIELDS = ['edgeKey', 'queryUid', 'subjectUid'];
/** @type {readonly ('ordinal' | 'queryIndex' | 'subjectIndex')[]} */
const LOSAT_CACHE_INFO_INTEGER_FIELDS = ['ordinal', 'queryIndex', 'subjectIndex'];
/**
 * @param {NonNullable<UnvalidatedFields<keyof LosatCacheInfoEntry>>} entry A cache-info row, or a saved cache
 *   entry that carries the same fields: unvalidated, each field is tested here. Both callers pass an object.
 */
const losatCacheInfoIdentity = (entry) => {
  /** @type {LosatCacheInfoIdentity} */
  const identity = {};
  LOSAT_CACHE_INFO_STRING_FIELDS.forEach((field) => {
    if (typeof entry?.[field] === 'string' && entry[field].trim()) {
      identity[field] = entry[field];
    }
  });
  LOSAT_CACHE_INFO_INTEGER_FIELDS.forEach((field) => {
    // The cast: `Number.isInteger` in the same statement proves the number.
    if (Number.isInteger(entry?.[field])) identity[field] = /** @type {number} */ (entry[field]);
  });
  return identity;
};

/**
 * @param {DrawingState} drawing
 * @param {NonNullable<UnvalidatedFields<keyof LosatCacheInfoEntry | 'queryRecordInstanceKey'
 *   | 'subjectRecordInstanceKey'>>} entry A saved cache entry that passed `isCurrentRawLosatCacheEntry`; the
 *   fields read here are unvalidated.
 * @param {ReadonlyMap<string, LinearUnitPlace>} places The units of the Result the drawing shows, read at Load from
 *   the editor artifacts it installs after the cache: a window pair's row names two of them and keeps its saved
 *   identity (OV-2918).
 */
const restoredLosatCacheInfoIdentity = (drawing, entry, places) => {
  const identity = losatCacheInfoIdentity(entry);
  if (state.mode.value !== 'linear') return identity;

  // Indexes of the committed request: positions in the drawn list.
  const indexByUid = new Map(
    drawnLinearSequences(drawing.linearSeqs, drawing.recordsOff)
      .map((sequence, index) => [String(sequence?.uid || ''), index])
  );
  // A window pair's row names two drawn units of the Result it was saved with, whose indexes that request counts:
  // it keeps its saved identity (OV-2918).
  if (identity.edgeKey && isDrawnWindowPairRow(identity, places, (uid) => indexByUid.has(uid))) return identity;

  // The search's records: the entry's record instances, or the row's own uids.
  const queryInstanceUid = String(entry?.queryRecordInstanceKey || '').trim();
  const subjectInstanceUid = String(entry?.subjectRecordInstanceKey || '').trim();
  if (Boolean(queryInstanceUid) !== Boolean(subjectInstanceUid)) return {};
  const queryUid = queryInstanceUid || identity.queryUid || '';
  const subjectUid = subjectInstanceUid || identity.subjectUid || '';
  if (!queryUid || !subjectUid || queryUid === subjectUid) return {};

  const queryIndex = indexByUid.get(queryUid);
  const subjectIndex = indexByUid.get(subjectUid);
  if (queryIndex === undefined || subjectIndex === undefined) return {};

  // The row names the search's edge, which Generate takes in either
  // orientation (OV-987); with no such edge, the search's own pair.
  const resolved = losatEdgeOfPair(drawing.linearComparisonResolution.value.edges, queryIndex, subjectIndex);
  const edge = resolved || {
    edgeKey: linearComparisonEdgeKey(queryUid, subjectUid), queryUid, subjectUid, queryIndex, subjectIndex
  };
  if (
    (identity.edgeKey && identity.edgeKey !== edge.edgeKey)
    || (identity.queryUid && identity.queryUid !== edge.queryUid)
    || (identity.subjectUid && identity.subjectUid !== edge.subjectUid)
  ) return {};
  return {
    ...identity,
    edgeKey: edge.edgeKey,
    queryUid: edge.queryUid,
    subjectUid: edge.subjectUid,
    queryIndex: edge.queryIndex,
    subjectIndex: edge.subjectIndex,
    ...(resolved ? { ordinal: resolved.ordinal } : {})
  };
};

/**
 * The raw LOSAT entries of a drawing's evidence that Save writes (D-221: the drawing's own, never another drawing's,
 * OV-3475): one per listed key with the row's file name and edge (`losatRowsOnePerKey`), then every other search its
 * Result uses (`losatNamedKeys`, the set Generate commits and Load reads back; OV-3825) as `display: false`, never one
 * it only keeps for its own reuse under other settings, with the manifests a current Session's Load validated each
 * adopted protein entry with (`validatedWith`; `losatEntriesResolvingIn` reuses them).
 * @param {Pick<LosatEvidence, 'losatCacheInfo' | 'losatCache' | 'losatNamedKeys'>} evidence
 * @returns {{ entries: Record<string, unknown>[], validatedWith: WeakMap<object, ReadonlySet<unknown>> }}
 */
const serializeLosatCache = ({ losatCacheInfo: info, losatCache: cacheMap, losatNamedKeys: named }) => {
  /** @type {WeakMap<object, ReadonlySet<unknown>>} */
  const validatedWith = new WeakMap();
  /** @type {Record<string, unknown>[]} */
  const entries = [];
  const seen = new Set();

  /**
   * @param {string} key
   * @param {Record<string, unknown>} cached
   * @param {{ filename?: unknown, display?: unknown }} [infoEntry]
   */
  const buildEntry = (key, cached, infoEntry = {}) => {
    const rawCached = toRaw(cached);
    let serialized = rawCached;
    if (!adoptedLosatCacheValues.has(rawCached)) {
      const { text, ...metadata } = rawCached;
      serialized = {
        ...cloneJsonData(metadata),
        text: String(text ?? '')
      };
    }
    const entry = {
      ...serialized,
      key: String(key),
      filename: String(infoEntry.filename || ''),
      display: Boolean(infoEntry.display),
      ...losatCacheInfoIdentity(infoEntry)
    };
    const validated = adoptedLosatCacheValues.get(rawCached);
    if (validated) validatedWith.set(entry, validated);
    return entry;
  };

  losatRowsOnePerKey(info).forEach((entry) => {
    const idx = info.indexOf(entry);
    const cached = cacheMap.get(entry.key);
    if (!cached || !isCurrentRawLosatCacheEntry(cached)) return;
    entries.push(buildEntry(entry.key, cached, {
      ...entry,
      filename: entry.filename || `losat_pair_${idx + 1}.tsv`,
      display: entry.display !== false
    }));
    seen.add(entry.key);
  });

  cacheMap.forEach((value, key) => {
    if (seen.has(key) || !named.has(key) || !isCurrentRawLosatCacheEntry(value)) return;
    entries.push(buildEntry(String(key), /** @type {Record<string, unknown>} */ (value)));
  });
  return { entries, validatedWith };
};

/**
 * The LOSAT entries Save writes into a drawing: its own evidence's (`serializeLosatCache`), of the kind and pairs its
 * written request names (`losatEntriesOfDrawing`), and of its protein searches those its manifest resolves
 * (`losatEntriesResolvingIn`).
 * @param {SessionArtifactView} artifact The drawing's artifact.
 * @param {{ request: SessionResourceDrawing['renderRequest'], conservationPairs: ConservationPairs, catalog: Parameters<typeof catalogUnitPlaces>[0],
 *   manifest: unknown }} written
 * @returns {Record<string, unknown>[]}
 */
const savedLosatEntriesOf = (artifact, { request, conservationPairs, catalog, manifest }) => {
  const { losatCacheInfo, losatCache, losatNamedKeys } = artifact;
  const { entries, validatedWith } = serializeLosatCache({ losatCacheInfo, losatCache, losatNamedKeys });
  return losatEntriesResolvingIn(losatEntriesOfDrawing(request, conservationPairs, entries, catalog), manifest, validatedWith);
};

/**
 * Entries once each by their content, in the order they first appear: a Duplicate shares a drawing's legacy envelopes,
 * and a write in the copy (a promotion, History) makes new envelopes whose entries are copies, so identity cannot tell
 * them apart. The first entry of a content is kept unless `prefer` takes a later one, so the drawings' order decides
 * nothing that `prefer` decides.
 * @template T
 * @param {readonly T[]} entries
 * @param {(entry: T) => unknown} contentOf
 * @param {(entry: T, kept: T) => boolean} [prefer]
 * @returns {T[]}
 */
const onceByContent = (entries, contentOf, prefer = () => false) => {
  /** @type {Map<string, T>} */
  const kept = new Map();
  entries.forEach((entry) => {
    const content = JSON.stringify(contentOf(entry));
    const earlier = kept.get(content);
    if (earlier === undefined || prefer(entry, earlier)) kept.set(content, entry);
  });
  return [...kept.values()];
};
/**
 * The project's `legacyArtifacts` Save writes: each older Session's protein candidate still pending in a drawing's
 * evidence (Load gives them to one drawing, D-224), once by its original entry, with the older derived evidence, each
 * entry once by its content (review 2 M1). A candidate one drawing rejected is written pending while another drawing
 * holds it pending (review 3 L-1): a protein Generate there may still promote it, and one that rejects it again
 * changes nothing.
 * @param {readonly SessionArtifactView[]} views Every drawing's artifact.
 */
const savedLegacyArtifactsOf = (views) => {
  /** @param {'legacyProteinRawCandidates' | 'legacyProteinDerivedEvidence'} key */
  const envelopes = (key) => [...new Set(views.map((view) => toRaw(view[key])).filter(Boolean))];
  return buildSessionLegacyArtifacts({
    legacyRawCandidates: {
      schema: LEGACY_PROTEIN_CANDIDATE_SCHEMA,
      entries: onceByContent(envelopes('legacyProteinRawCandidates')
        .flatMap((envelope) => serializableLegacyProteinCandidateEnvelope(envelope).entries), (candidate) => candidate.originalEntry,
        (candidate, kept) => candidate.state === 'pending' && kept.state !== 'pending')
    },
    legacyDerivedEvidence: normalizeLegacyDerivedEvidence({
      schema: LEGACY_LOSAT_DERIVED_CACHE_SCHEMA,
      entries: onceByContent(envelopes('legacyProteinDerivedEvidence')
        .flatMap((envelope) => /** @type {{ entries?: unknown[] }} */ (envelope).entries ?? []), (entry) => entry)
    })
  });
};

/** @type {ReadonlySet<unknown>} An entry Load did not adopt was validated with no manifest. */
const NO_VALIDATIONS = new Set();
/**
 * A drawing's raw LOSAT entries that Save writes beside its protein identity manifest: a protein entry only when the
 * drawing's own manifest resolves it (D-197; a replaced source can leave earlier bindings in the cache), reusing the
 * validation of a current Session's Load when it validated the entry with this manifest.
 * @param {readonly Record<string, unknown>[]} entries `losatEntriesOfDrawing`'s.
 * @param {unknown} manifest The drawing's manifest, valid (Save checked it).
 * @param {WeakMap<object, ReadonlySet<unknown>>} validatedWith `serializeLosatCache`'s.
 * @returns {Record<string, unknown>[]}
 */
const losatEntriesResolvingIn = (entries, manifest, validatedWith) => {
  /** @type {ReturnType<typeof buildValidatedProteinIdentityIndex>} */
  let identityIndex = null;
  try {
    return entries.filter((entry) => {
      if (classifyRawLosatCacheEntry(entry) !== 'protein-current') return true;
      if ((validatedWith.get(entry) ?? NO_VALIDATIONS).has(toRaw(manifest))) {
        recordStructuralMetric('sessionSaveProteinRawTextValidationReuseCount');
        return true;
      }
      identityIndex ??= buildValidatedProteinIdentityIndex(manifest);
      if (!identityIndex) throw new Error('Save Session requires a valid protein identity manifest.');
      recordStructuralMetric('sessionSaveProteinRawTextValidationCount');
      return validateProteinRawEntryReferences(entry, manifest, { identityIndex });
    });
  } finally {
    if (identityIndex) releaseValidatedProteinIdentityIndex(identityIndex);
  }
};

// A saved LOSAT pair cache entry: a current entry with a key, an older
// protein candidate (kept in its envelope), or one Load drops; the next
// comparison computes it again (B46).
/** @param {unknown} entry @returns {'current' | 'legacy' | 'dropped'} */
const savedLosatCacheEntryKind = (entry) => {
  if (classifyRawLosatCacheEntry(entry) === 'protein-legacy') return 'legacy';
  // A current entry is an object (`isCurrentRawLosatCacheEntry`) under a key of text, as the checked Session has it.
  const { key } = /** @type {{ key?: unknown }} */ (entry);
  return isCurrentRawLosatCacheEntry(entry) && typeof key === 'string' && key ? 'current' : 'dropped';
};

/**
 * A saved current entry's cache value: the entry less its row fields; Load adopts a current Session's entry as it is
 * (`adoptCurrent`; `loadedLosatEvidenceOf` marks the manifests it was validated with).
 * @param {RawLosatCacheEntry} entry A current entry (`savedLosatCacheEntryKind`). @param {boolean} adoptCurrent
 * @returns {RawLosatCacheEntry}
 */
const restoredLosatCacheValue = (entry, adoptCurrent) => {
  const excludedFields = new Set(['key', 'filename', 'display', ...LOSAT_CACHE_INFO_STRING_FIELDS, ...LOSAT_CACHE_INFO_INTEGER_FIELDS]);
  const { kind, text } = entry;
  const restored = adoptCurrent ? { ...entry } : cloneJsonData(entry);
  excludedFields.forEach((field) => delete restored[field]);
  return { ...restored, kind, text };
};

/**
 * A drawing's LOSAT evidence as Load read it, with its saved protein identity manifest (unvalidated: its loaded slot
 * holds the validated one).
 * @typedef {Omit<LosatEvidence, 'proteinIdentityManifest'> & { savedManifest: unknown }} LoadedLosatEvidence
 */
/**
 * Each drawing's saved raw LOSAT entries with its saved converted payloads, by drawing.
 * @template {{ drawing: DrawingState, entries: unknown }} Source
 * @param {readonly Source[]} sources @param {readonly Source[]} payloads The same drawings' `losatDerivedCache` entries.
 * @returns {(Source & { derived: unknown })[]}
 */
const withSavedPayloads = (sources, payloads) => sources.map((source) => ({
  ...source, derived: payloads.find(({ drawing }) => drawing.id === source.drawing.id)?.entries
}));
/**
 * The older Session's protein candidates and derived evidence a file keeps (`legacyArtifacts`), unvalidated.
 * @param {{ legacyArtifacts?: unknown }} file
 */
const savedLegacyArtifacts = ({ legacyArtifacts }) => {
  const saved = /** @type {UnvalidatedFields<'proteinRawCandidates' | 'proteinDerivedEvidence'>} */ (legacyArtifacts);
  return { candidates: saved?.proteinRawCandidates, evidence: saved?.proteinDerivedEvidence };
};
/**
 * Each drawing's LOSAT evidence from its saved entries (D-221; DESIGN §4.1): a Session 51 drawing's own entries, a
 * Session 27-50's one list its Linear part's (`legacy.drawingId`). An entry is read once and every drawing that saved
 * it holds the same value. A drawing lists an entry of its own kind (`losatEntryDrawingKind`, the rule Save writes by:
 * a ring entry of a Circular drawing, any other of a Linear one), once per key, by that drawing alone; a Session
 * 27-50's ring entries are its Circular part's (`ringDrawingId`). A drawing never holds an entry of the other kind
 * while the file has a drawing of that kind (a Session 27-44 that Python converted saved its one list into every
 * drawing): it could never list the entry, and holding it would keep it for reuse after the Clear of the drawing that
 * lists it (OV-3769). Only in a file without a drawing of its kind does such an entry stay among the drawing's
 * searches, listed in no drawing (review 2 L1). The older Session's protein candidates go to `legacy.drawingId`.
 * A drawing names (`losatNamedKeys`, OV-3785) each entry of its own kind it holds, listed or not, and its saved converted
 * payloads: Save writes a drawing the searches it lists or names (`serializeLosatCache`, OV-3825), so these are the
 * searches its Result used when the file was saved (a file an older writer saved may hold more, until the drawing's
 * next Generate). It never names an entry of the other kind (its Result cannot use it), so no other drawing's Generate
 * reuses one.
 * @param {readonly {
 *   drawing: DrawingState, entries: unknown, derived: unknown, manifest: unknown, places?: ReadonlyMap<string, LinearUnitPlace>,
 *   ringDrawingId?: DrawingId | null
 * }[]} sources
 *   Each drawing's saved entries and converted payloads, with the units of the Result it shows (`catalogUnitPlaces`;
 *   none when not shown), and the manifest Load's preflight validated them with: the drawing's own (D-197; a Session
 *   27-50's, the file's one).
 * @param {{ legacy: { drawingId: DrawingId, candidates: unknown, evidence: unknown }, adoptCurrent?: boolean, listed?: boolean }} options
 *   `listed`: false when Load collapsed a file, so no drawing lists a result.
 * @returns {Map<DrawingId, LoadedLosatEvidence>}
 */
const loadedLosatEvidenceOf = (sources, { legacy, adoptCurrent = false, listed = true }) => {
  /** @type {Map<DrawingId, unknown>} */
  const savedManifests = new Map(sources.map(({ drawing, manifest }) => [drawing.id, manifest]));
  /** @type {Map<string, RawLosatCacheEntry>} */
  const values = new Map();
  /** @type {Record<string, unknown>[]} */
  const legacyEntries = [];
  /** @type {unknown[]} */
  const legacyDerived = [];
  /** @type {Map<DrawingId, { rows: Map<string, LosatCacheInfoEntry>, cache: Map<string, RawLosatCacheEntry>, derived: Map<string, LosatDerivedCacheEntry>, named: Set<string> }>} */
  const drawings = new Map();
  /** @param {DrawingId} id */
  const of = (id) => drawings.get(id) ?? drawings.set(id, { rows: new Map(), cache: new Map(), derived: new Map(), named: new Set() }).get(id);
  of(legacy.drawingId);
  const fileModes = new Set(sources.map(({ drawing }) => drawing.mode));
  sources.forEach(({ drawing, entries, derived, manifest, places = new Map(), ringDrawingId = null }) => {
    const own = /** @type {NonNullable<ReturnType<typeof of>>} */ (of(drawing.id));
    (Array.isArray(entries) ? entries : []).forEach((entry, idx) => {
      const kind = savedLosatCacheEntryKind(entry);
      if (kind === 'legacy') legacyEntries.push(entry);
      if (kind !== 'current') return;
      const drawingKind = losatEntryDrawingKind(entry);
      const owner = drawing.mode === drawingKind ? drawing.id : drawingKind === 'circular' ? ringDrawingId : null;
      if (owner === null && fileModes.has(drawingKind)) return;
      if (!values.has(entry.key)) values.set(entry.key, restoredLosatCacheValue(entry, adoptCurrent));
      const value = /** @type {RawLosatCacheEntry} */ (values.get(entry.key));
      // The value an earlier drawing holds is also valid in this drawing's manifest (OV-3273).
      if (adoptCurrent) markValidatedWith(value, manifest);
      const holder = /** @type {NonNullable<ReturnType<typeof of>>} */ (of(owner ?? drawing.id));
      holder.cache.set(entry.key, value);
      if (owner !== null) holder.named.add(entry.key);
      if (entry.display === false || owner === null || holder.rows.has(entry.key)) return;
      holder.rows.set(entry.key, {
        key: entry.key,
        // A saved name that is no text is read as none (OV-981).
        filename: typeof entry.filename === 'string' && entry.filename ? entry.filename : `losat_pair_${idx + 1}.tsv`,
        display: true,
        ...restoredLosatCacheInfoIdentity(drawing, entry, places)
      });
    });
    const read = readLosatDerivedCache(derived, { adoptCurrent });
    read.map.forEach((payload, key) => {
      own.derived.set(key, payload);
      own.named.add(key);
    });
    legacyDerived.push(...read.legacyEntries);
  });
  return new Map([...drawings].map(([id, { rows, cache, derived, named }]) => [id, {
    losatCacheInfo: listed ? [...rows.values()] : [],
    losatCache: cache,
    losatDerivedCache: derived,
    losatNamedKeys: named,
    savedManifest: savedManifests.get(id),
    ...(id === legacy.drawingId ? {
      legacyProteinRawCandidates: { schema: LEGACY_PROTEIN_CANDIDATE_SCHEMA, entries: [
        ...normalizeLegacyProteinCandidateEnvelope(legacy.candidates).entries, ...createLegacyProteinCandidateEnvelope(legacyEntries).entries
      ] },
      legacyProteinDerivedEvidence: normalizeLegacyDerivedEvidence(legacy.evidence, legacyDerived)
    } : {
      legacyProteinRawCandidates: createLegacyProteinCandidateEnvelope([]),
      legacyProteinDerivedEvidence: normalizeLegacyDerivedEvidence(null)
    })
  }]));
};

/**
 * Puts each drawing's loaded LOSAT evidence where the drawing's artifact is (D-221): the state for the artifact Load
 * installed itself (`inState`, the committed set's drawing when the Session opens on it), else the drawing's loaded
 * slot (the opening one or a stashed one); a drawing with evidence but no slot gets its empty slot with it and its
 * own manifest.
 * @param {ReadonlyMap<DrawingId, LoadedLosatEvidence>} loaded
 * @param {{ opening: Readonly<ArtifactSlot> | null, stashed: readonly Readonly<ArtifactSlot>[], inState: DrawingId | null }} slots
 * @returns {LoadedArtifactSlots & { stashed: Readonly<ArtifactSlot>[] }}
 */
const slotsWithLoadedLosatEvidence = (loaded, { opening, stashed, inState }) => {
  /** @param {DrawingId | null} id @returns {Partial<LosatEvidence>} */
  const evidenceOf = (id) => {
    const { savedManifest: _manifest, ...evidence } = (id === null ? null : loaded.get(id)) ?? { savedManifest: null };
    return evidence;
  };
  const shown = evidenceOf(inState);
  LOSAT_EVIDENCE_KEYS.filter((key) => key !== 'proteinIdentityManifest').forEach((key) => {
    state[key].value = shown[key] ?? LOSAT_EVIDENCE_EMPTY[key]();
  });
  /** @param {Readonly<ArtifactSlot>} slot */
  const withEvidence = (slot) => withArtifactSlotValues(slot, state.drawingOf(slot.drawingId), evidenceOf(slot.drawingId));
  const slotted = new Set([opening, ...stashed].map((slot) => slot?.drawingId));
  return {
    opening: opening && withEvidence(opening),
    stashed: [...stashed.map(withEvidence), ...[...loaded].filter(([id]) => id !== inState && !slotted.has(id)).map(([id, { savedManifest }]) => createArtifactSlot({
      drawing: state.drawingOf(id),
      values: { ...evidenceOf(id), proteinIdentityManifest: loadedProteinIdentityManifest(savedManifest, { adoptCurrent: true }) }
    }))]
  };
};

/** @param {Map<string, unknown> | null | undefined} map */
const pruneLosatDerivedCache = (map) => {
  if (!map || typeof map.delete !== 'function') return;
  while (map.size > LOSAT_DERIVED_CACHE_LIMIT) {
    const oldestKey = map.keys().next().value;
    if (oldestKey === undefined) break;
    map.delete(oldestKey);
  }
};

/**
 * @param {unknown} value Saved evidence, unvalidated. The cast below: `Array.isArray` proves an array; each entry
 *   is tested by the filter.
 * @param {unknown[]} [fallbackEntries]
 */
const normalizeLegacyDerivedEvidence = (value, fallbackEntries = []) => ({
  schema: LEGACY_LOSAT_DERIVED_CACHE_SCHEMA,
  entries: [
    ...(
      isPlainObject(value) && value.schema === LEGACY_LOSAT_DERIVED_CACHE_SCHEMA && Array.isArray(value.entries)
        ? /** @type {unknown[]} */ (value.entries)
        : []
    ),
    ...fallbackEntries
  ]
    .filter((entry) => isLosatDerivedCacheEntry(entry) && entry.schema === LEGACY_LOSAT_DERIVED_CACHE_SCHEMA)
    .map((entry) => cloneJsonData(entry))
});

/**
 * The saved derived LOSAT cache as Load reads it: the current entries by key
 * (the newest LOSAT_DERIVED_CACHE_LIMIT), the older evidence entries, and how
 * many entries it drops; the next comparison computes them again (B46).
 * @param {unknown} entries
 * @param {{ adoptCurrent?: boolean }} [options]
 */
const readLosatDerivedCache = (entries, { adoptCurrent = false } = {}) => {
  /** @type {Map<string, LosatDerivedCacheEntry>} */
  const map = new Map();
  /** @type {unknown[]} */
  const legacyEntries = [];
  let dropped = 0;
  (Array.isArray(entries) ? entries : []).forEach((entry) => {
    if (!isLosatDerivedCacheEntry(entry)) {
      dropped += 1;
      return;
    }
    if (entry.schema === LEGACY_LOSAT_DERIVED_CACHE_SCHEMA) {
      legacyEntries.push(entry);
      return;
    }
    if (map.has(entry.key)) dropped += 1;
    map.set(entry.key, {
      schema: LOSAT_DERIVED_CACHE_SCHEMA,
      kind: 'derived-losatp-payload',
      idEncoding: 'runtime-handle-v1',
      key: entry.key,
      mode: String(entry.mode || ''),
      payload: adoptCurrent ? entry.payload : cloneJsonData(entry.payload)
    });
  });
  dropped += Math.max(0, map.size - LOSAT_DERIVED_CACHE_LIMIT);
  pruneLosatDerivedCache(map);
  return { map, legacyEntries, dropped };
};

/**
 * @param {unknown} manifest Unvalidated: `validateProteinIdentityManifest` admits it or it is dropped.
 * @param {{ adoptCurrent?: boolean, valid?: boolean }} [options] `valid`: what Load's check found.
 */
const applyProteinIdentityManifest = (manifest, { adoptCurrent = false, valid = validateProteinIdentityManifest(manifest) } = {}) => {
  state.proteinIdentityManifest.value = loadedProteinIdentityManifest(manifest, { adoptCurrent, valid });
};

/**
 * A drawing's saved protein identity manifest as Load installs it (D-197): the empty one when Load's check found it
 * invalid, else adopted as it is from a current Session, or a copy.
 * @param {unknown} manifest Unvalidated: `validateProteinIdentityManifest` admits it or it is dropped.
 * @param {{ adoptCurrent?: boolean, valid?: boolean }} [options] `valid`: what Load's check found.
 * @returns {ProteinIdentityManifest}
 */
const loadedProteinIdentityManifest = (manifest, { adoptCurrent = false, valid = validateProteinIdentityManifest(manifest) } = {}) => {
  if (!valid) return emptyProteinIdentityManifest();
  // `valid`: `validateProteinIdentityManifest` admitted it.
  const admitted = /** @type {ProteinIdentityManifest} */ (manifest);
  if (!adoptCurrent) return cloneJsonData(admitted);
  adoptedProteinIdentityManifests.add(admitted);
  return admitted;
};

/** @param {unknown} groups Saved similarity groups. @returns {string[]} */
const orthogroupIdsOf = (groups) => (Array.isArray(groups) ? groups : [])
  .map((group) => String(group?.id || '').trim())
  .filter(Boolean);

/**
 * The group name or description edits of the groups a state holds; an edit
 * of another group is dropped (B47).
 * @param {unknown} edits
 * @param {ReadonlySet<string>} groupIds
 */
const orthogroupEditsOf = (edits, groupIds) => {
  const all = Object.entries(cloneStringMap(edits));
  const kept = all.filter(([id]) => groupIds.has(id));
  return { value: Object.fromEntries(kept), dropped: all.length - kept.length };
};
/**
 * Lists the group name and description edits of groups `groupIds` does not
 * hold (B47), at `editsPath`, where the file holds the edits.
 * @param {Record<string, unknown>} names @param {ReadonlySet<string>} groupIds @param {string} editsPath
 * @param {LoadRepair[]} repairs
 */
const groupNameRepairs = (names, groupIds, editsPath, repairs) => (
  /** @type {const} */ (['orthogroupNameOverrides', 'orthogroupDescriptionOverrides'])).forEach((field) => {
  const { dropped } = orthogroupEditsOf(names[field], groupIds);
  if (dropped) repairs.push(loadRepair({ code: 'orthogroup-edit-dropped', path: `${editsPath}.${field}`, effect: 'dropped', count: dropped }));
});

/**
 * @param {DrawingState} drawing
 * @param {Record<string, any>} [orthogroupState]
 * @param {{ catalogFeatureState?: FeatureCatalogFeatureState | null }} [options] The restored catalog's features, which carry its groups.
 */
export const applyOrthogroupStateData = (drawing, orthogroupState = {}, options = {}) => {
  installGroupNames(drawing, orthogroupState, applyOrthogroupArtifactData(orthogroupState, options));
};

// The shown Result's groups, their feature index and enrichment, and the
// selection: the project part of `applyOrthogroupStateData`.
/**
 * @param {NonNullable<Parameters<typeof applyOrthogroupStateData>[1]>} orthogroupState
 * @param {NonNullable<Parameters<typeof applyOrthogroupStateData>[2]>} [options]
 * @returns {Set<string>} The IDs of the installed groups.
 */
const applyOrthogroupArtifactData = (orthogroupState, { catalogFeatureState = null } = {}) => {
  const groups = Array.isArray(orthogroupState.groups) ? orthogroupState.groups : [];
  const groupIds = orthogroupIdsOf(groups);
  const groupIdSet = new Set(groupIds);
  const index = catalogFeatureState?.featureOrthogroupIndex || buildOrthogroupFeatureIndex(groups);

  state.orthogroups.value = groups;
  state.featureOrthogroupIndex.value = index;
  // Current catalog admission has already projected these exact groups onto
  // its features. Reuse that owner rather than deriving the same metadata twice.
  if (!catalogFeatureState) {
    state.extractedFeatures.value = enrichFeaturesWithOrthogroups(
      state.extractedFeatures.value,
      index
    );
    if (state.biologicalFeatures) {
      state.biologicalFeatures.value = enrichFeaturesWithOrthogroups(
        state.biologicalFeatures.value,
        index
      );
    }
  }
  const selectedId = String(orthogroupState.selectedOrthogroupId || '').trim();
  state.selectedOrthogroupId.value = selectedId && groupIdSet.has(selectedId) ? selectedId : (groupIds[0] || '');
  state.selectedOrthogroupAlignmentFeature.value = String(orthogroupState.selectedOrthogroupAlignmentFeature || '').trim();
  return groupIdSet;
};

/**
 * A drawing's group name and description edits of the groups it holds (B47).
 * @param {DrawingState} drawing
 * @param {{ orthogroupNameOverrides?: unknown, orthogroupDescriptionOverrides?: unknown,
 *   orthogroupDormantOverrides?: unknown }} orthogroupState
 * @param {ReadonlySet<string>} groupIdSet
 */
const installGroupNames = (drawing, orthogroupState, groupIdSet) => {
  GROUP_NAMES_SLICE.install(drawing.slices.groupNames, {
    orthogroupNameOverrides: cloneStringMap(orthogroupEditsOf(orthogroupState.orthogroupNameOverrides, groupIdSet).value),
    orthogroupDescriptionOverrides: cloneStringMap(
      orthogroupEditsOf(orthogroupState.orthogroupDescriptionOverrides, groupIdSet).value
    ),
    ...(Object.hasOwn(orthogroupState, 'orthogroupDormantOverrides')
      ? { orthogroupDormantOverrides: normalizeOrthogroupDormantOverrides(orthogroupState.orthogroupDormantOverrides) }
      : {})
  });
};

/**
 * The one check that a drawing has its biological inputs; Generate and Save
 * from the draft both use it, so both explain the same missing input. The
 * caller passes the drawing it resolved, whose input type and record rows it
 * checks.
 * @param {{ readonly mode: string, readonly recordsOff: readonly string[], readonly linearSeqs: readonly LinearSeq[],
 *   readonly circularSources: readonly CircularSource[], readonly inputType: { readonly value: string } }} drawing
 */
export const assertDrawingInputs = (drawing) => {
  /** @param {{ primaryFile: unknown, complete: boolean }} input @param {{ inputOrdinal?: number }} context */
  const requireInput = ({ primaryFile, complete }, context) => {
    if (!primaryFile) throw diagnosticError('INPUT_REQUIRED', context);
    if (!complete) throw diagnosticError('FASTA_REQUIRED', context);
  };
  if (drawing.mode === 'circular') {
    const inputs = circularSourceInputs(drawing.inputType.value, drawing.circularSources);
    if (inputs.length === 0) throw diagnosticError('INPUT_REQUIRED', {});
    // One source card names its file by its place in the list, as a Linear File does.
    inputs.forEach((input, index) => requireInput(input, inputs.length > 1 ? { inputOrdinal: index + 1 } : {}));
    return;
  }
  const sequences = drawing.linearSeqs;
  sequences.forEach((seq, index) => {
    requireInput(inputSourceFiles(drawing.inputType.value, seq ?? {}), { inputOrdinal: index + 1 });
  });
  // Only a hand-edited Session turns every record OFF (D-06 asks first).
  if (sequences.length > 0
    && drawnLinearSequences(sequences, drawing.recordsOff).length === 0) {
    throw diagnosticError('RECORD_SELECTION', { reason: 'NONE_DRAWN' });
  }
};

// `sequences`: the drawn record files, in request order. `cards`: every
// Linear card, OFF cards included; an error names its card number among them.
/**
 * @template {{ uid?: unknown, region_start?: unknown, region_end?: unknown, windows?: readonly LinearSeqWindow[] }} S
 * @param {S[]} sequences
 * @param {{ mode?: unknown, status?: unknown, issues?: { code: string, context?: DiagnosticContext }[],
 *   records?: { sourceIndex?: unknown, recordLength?: unknown }[] } | null | undefined} catalog
 * @param {{ cards?: { uid: string }[] }} [options]
 * @returns {(S & { cardRecord: CardRecordFacts })[]} each with the facts of its record that the catalog gives
 */
export const materializeLinearRecordFiles = (
  sequences,
  catalog,
  { cards = /** @type {{ uid: string }[]} */ ([]) } = {}
) => {
  const sourceSequences = Array.isArray(sequences) ? sequences : [];
  if (catalog == null) return sourceSequences.map((source) => ({ ...source, cardRecord: UNKNOWN_CARD_RECORD }));
  if (catalog?.mode !== 'linear' || catalog?.status !== 'ready') {
    const issue = Array.isArray(catalog?.issues) ? catalog.issues[0] : null;
    throw issue ? diagnosticError(issue.code, issue.context)
      : diagnosticError('RECORD_SELECTION', { reason: 'DISCOVERY_PENDING' });
  }
  const records = Array.isArray(catalog.records) ? catalog.records : [];
  if (records.length === 0) throw diagnosticError('NO_RECORDS');
  const recordCountBySource = new Map();
  records.forEach((record) => {
    const sourceIndex = Number(record?.sourceIndex);
    recordCountBySource.set(sourceIndex, (recordCountBySource.get(sourceIndex) || 0) + 1);
  });
  sourceSequences.forEach((source, sourceIndex) => {
    const count = recordCountBySource.get(sourceIndex) || 0;
    const inputOrdinal = cards.findIndex((card) => card.uid === source.uid) + 1 || sourceIndex + 1;
    if (count === 0) throw diagnosticError('NO_RECORDS', { inputOrdinal });
    if (count <= 1) return;
    const hasRegion = [source.region_start, source.region_end].some(
      (value) => value !== null && value !== undefined && value !== ''
    ) || (Array.isArray(source.windows) && source.windows.length > 0);
    if (hasRegion) {
      throw diagnosticError('REGION_INVALID', { inputOrdinal, reason: 'SELECT_RECORD_FOR_REGION' });
    }
  });
  // The length of each record, by which a listed window with Start and End empty draws its whole record (PD-OI-124).
  return sourceSequences.map((source, sourceIndex) => ({ ...source, cardRecord: catalogCardRecord(catalog, sourceIndex) }));
};

/**
 * The draft's Depth slot values, one owner for the request and the held set: Circular has one slot
 * (the drawing's `files.c_depth`), Linear one per drawn record (`seq.depth`, in request order), each a
 * ref into the project's input file store. Callers gate by `draftDrawsDepth`.
 * @param {string} mode The drawing's mode.
 * @param {DrawingState} drawing The drawing whose input fields and record rows hold the slots.
 * @returns {BoundFileValue[]}
 */
const draftDepthSlots = (mode, drawing) =>
  mode === 'linear'
    ? normalizeLinearSeqList(drawnLinearSequences(drawing.linearSeqs, drawing.recordsOff)).map((seq) => seq.depth)
    : [drawing.files.c_depth];

/**
 * The refs of a slot value, a list flattened.
 * @param {BoundFileValue} value
 * @returns {InputFileRef[]}
 */
const boundFileRefs = (value) => (
  Array.isArray(value) ? value.flatMap(boundFileRefs) : value ? [/** @type {InputFileRef} */ (value)] : []
);

/**
 * The Depth files a drawing's draft holds while its request omits them (Show Depth off), as the
 * descriptors a Session loaded or an earlier Generate encoded: the Worker keeps their bytes while
 * the draft holds them (gbdraw/web/CLAUDE.md, Runtime data flow). Nothing is read, so a file no
 * request carried is not held.
 * @param {{ inputFiles: Pick<InputFileStore, 'fileOf'> }} sourceState The project (`state`), whose store
 *   holds the files.
 * @param {DrawingState} drawing The drawing whose Depth slots are read, of its own mode.
 * @returns {RawSessionResourceDescriptor[]}
 */
export const heldDepthFiles = (sourceState, drawing) => {
  if (draftDrawsDepth(drawing.mode, drawing)) return [];
  return draftDepthSlots(drawing.mode, drawing).flatMap(boundFileRefs).flatMap((ref) => {
    const file = sourceState.inputFiles.fileOf(ref);
    const descriptor = file ? sessionViewDescriptor(file) ?? fileDescriptorOf(file) : null;
    return descriptor ? [descriptor] : [];
  });
};

/**
 * @param {Record<string, any>} sourceState The project (`state`), whose store holds the files.
 * @param {DrawingState} drawing The drawing whose settings choose the inputs, and whose input fields and record
 *   rows it serializes, in its own mode.
 * @param {Record<string, any> | null} [comparisonPlanOrOptions] A comparison plan, or options:
 *   `comparisonPlan`, `linearRecordCatalog`, and `hiddenDepth` (Generate: also serialize the Depth files a
 *   draft that draws no Depth holds, as `hiddenDepth`).
 */
export const serializeActiveRenderFiles = async (
  sourceState,
  drawing,
  comparisonPlanOrOptions = null
) => {
  const { mode } = drawing;
  const sourceFiles = drawing.files;
  /** @type {InputFileStore} */
  const store = sourceState.inputFiles;
  // The request holds the drawn records only (record-selection D-02).
  const normalizedLinearSeqs = mode === 'linear'
    ? normalizeLinearSeqList(drawnLinearSequences(drawing.linearSeqs, drawing.recordsOff))
    : [];
  const depthRequested = draftDrawsDepth(mode, drawing);
  const depthSlots = draftDepthSlots(mode, drawing);
  const serializedLinearSeqs = await Promise.all(
    normalizedLinearSeqs.map(async (seq, index) => ({
      uid: seq.uid,
      gb: await serializeFileValue(store, seq.gb),
      gff: await serializeFileValue(store, seq.gff),
      fasta: await serializeFileValue(store, seq.fasta),
      sourceRecordIds: cardSourceRecordIds(store, [seq.gb, seq.gff, seq.fasta]),
      depth: depthRequested ? await serializeFileValue(store, depthSlots[index]) : null,
      losat_gencode: losatRecordGencode(seq),
      definition: seq.definition ?? '',
      record_subtitle: seq.record_subtitle ?? '',
      file_definition: seq.file_definition ?? '',
      file_subtitle: seq.file_subtitle ?? '',
      inferred_definition: seq.inferred_definition ?? '',
      region_record_id: seq.region_record_id ?? '',
      region_start: seq.region_start ?? null,
      region_end: seq.region_end ?? null,
      region_reverse: !!seq.region_reverse,
      windows: seq.windows.map((window) => ({ ...window }))
    }))
  );
  const optionBag = comparisonPlanOrOptions
    && typeof comparisonPlanOrOptions === 'object'
    && (
      Object.prototype.hasOwnProperty.call(comparisonPlanOrOptions, 'comparisonPlan') ||
      Object.prototype.hasOwnProperty.call(comparisonPlanOrOptions, 'linearRecordCatalog') ||
      Object.prototype.hasOwnProperty.call(comparisonPlanOrOptions, 'hiddenDepth')
    )
    ? comparisonPlanOrOptions
    : null;
  const suppliedComparisonPlan = optionBag
    ? optionBag.comparisonPlan
    : comparisonPlanOrOptions;
  const linearSeqs = materializeLinearRecordFiles(
    serializedLinearSeqs,
    optionBag?.linearRecordCatalog ?? null,
    { cards: drawing.linearSeqs }
  );
  const resolvedComparisonPlan = mode === 'linear'
    ? suppliedComparisonPlan || resolveLinearComparisonPlan({
        plan: drawing.linearComparisonPlan,
        sequences: normalizeLinearSeqList(drawing.linearSeqs),
        recordsOff: drawing.recordsOff,
        layout: drawing.linearRecordLayoutEnabled?.value
          ? drawing.linearRecordRows
          : [],
        losatProgram: drawing.losatProgram?.value,
        blastpMode: drawing.losat?.blastp?.mode
      })
    : null;
  const linearComparisons = resolvedComparisonPlan ? await Promise.all(
    // The plan is a resolved one: the caller's snapshot of `resolveLinearComparisonPlan`, or the call above.
    resolvedComparisonPlan.edges
      .filter((/** @type {LinearComparisonResolvedEdge} */ edge) => edge.source === 'upload' && edge.fileActive && edge.file)
      .map(async (/** @type {LinearComparisonResolvedEdge} */ edge) => ({
      id: String(edge.id || ''),
      file: await serializeFileValue(store, edge.file),
      // The name a loaded request stored for the file, which the request writes as stored (OV-3592).
      ...loadedSourceNameField(edge.loadedSourceName)
    }))
  ) : [];
  const linearCanonicalComparisons = mode === 'linear'
    && resolvedComparisonPlan?.mode !== 'none'
    && resolvedComparisonPlan?.edges?.length > 0
    ? await writeDraftComparisons(sourceFiles.linearCanonicalComparisons, (file) => serializeFileValue(store, file))
    : [];
  const conservationEnabled = mode === 'circular'
    && Boolean(drawing.circularConservation?.enabled);
  const conservationSource = String(drawing.circularConservation?.source || 'upload');
  const includeConservationBlasts = conservationEnabled && (
    conservationSource === 'upload'
    || sourceFiles.c_conservation_blasts_source === 'losat-cache'
  );
  const includeConservationFastas =
    conservationEnabled && conservationSource === 'losat';

  return {
    // The Circular source cards, in drawing order: one request source per file, as the CLI's.
    circularSources: mode === 'circular' ? await Promise.all(drawing.circularSources.map(async (source) => ({
      uid: source.uid,
      gb: await serializeFileValue(store, source.gb),
      gff: await serializeFileValue(store, source.gff),
      fasta: await serializeFileValue(store, source.fasta),
      sourceRecordIds: cardSourceRecordIds(store, [source.gb, source.gff, source.fasta])
    }))) : [],
    c_depth: mode === 'circular' && depthRequested
      ? await serializeFileValue(store, depthSlots[0])
      : null,
    // Generate keeps the Depth files a draft that draws no Depth holds, so showing Depth again applies live.
    ...(optionBag?.hiddenDepth === true && !depthRequested
      ? { hiddenDepth: mode === 'circular'
          ? { circular: await serializeFileValue(store, depthSlots[0]) }
          : { linear: await Promise.all(depthSlots.map((slot) => serializeFileValue(store, slot))) } }
      : {}),
    c_conservation_blasts: includeConservationBlasts
      ? await serializeFileValue(store, sourceFiles.c_conservation_blasts)
      : [],
    c_conservation_blasts_source: includeConservationBlasts
      && sourceFiles.c_conservation_blasts_source === 'losat-cache'
      ? 'losat-cache'
      : null,
    c_conservation_fastas: includeConservationFastas
      ? await serializeFileValue(store, sourceFiles.c_conservation_fastas)
      : [],
    c_conservation_sequence_sources: includeConservationBlasts
      ? await serializeFileValue(store, sourceFiles.c_conservation_sequence_sources)
      : [],
    // The ribbons' tables at their places, which the draft's rows name (services/circular-ribbons.js).
    c_ribbon_tables: mode === 'circular' ? await serializeFileValue(store, sourceFiles.c_ribbon_tables) : [],
    d_color: null,
    t_color: null,
    blacklist: null,
    whitelist: null,
    qualifier_priority: null,
    linearSeqs,
    linearComparisons,
    linearCanonicalComparisons
  };
};

/** A generated comparison as the request describes it. */
const GENERATED_COMPARISON_SHAPE = /** @type {const} */ ({ kind: 'ref', name: 'CanonicalGeneratedProteinComparison' });
/**
 * The saved comparison entries Load keeps: an entry that is neither
 * resource-backed nor a generated comparison as the request describes it is
 * dropped and listed at `path` (OV-750). Load reads a stored list once, at
 * the file's own path (`readStoredFiles`, OV-4501).
 * @param {unknown} comparisons The stored list (none when it is not one).
 * @param {string} path
 * @param {LoadRepair[] | null} repairs
 */
const readCanonicalComparisonEntries = (comparisons, path, repairs) => {
  if (!Array.isArray(comparisons)) return [];
  const read = comparisons.filter((comparison) => isResourceBackedCanonicalComparison(comparison)
    || shapeViolations(comparison, GENERATED_COMPARISON_SHAPE, CANONICAL_REQUEST_DESCRIPTION.types, '').length === 0);
  if (read.length < comparisons.length) {
    repairs?.push(loadRepair({ code: 'setting-entries-dropped', path, effect: 'dropped', count: comparisons.length - read.length }));
  }
  return read;
};
/**
 * The saved comparisons of a draft, from entries already read: Load passes
 * those `readCanonicalComparisonEntries` kept, which listed each one it
 * dropped once, at its place in the file (OV-4501); Generate passes its own.
 * @param {unknown} comparisons
 * @param {{ adoptCanonicalPayloads?: boolean }} [options]
 */
const deserializeCanonicalComparisons = (comparisons, { adoptCanonicalPayloads = false } = {}) => {
  if (!Array.isArray(comparisons)) return [];
  return comparisons.map((comparison) => (
    isResourceBackedCanonicalComparison(comparison)
      // A resource-backed entry maps to an entry, never null.
      ? /** @type {NonNullable<ReturnType<typeof mapResourceBackedCanonicalComparison>>} */ (
        mapResourceBackedCanonicalComparison(comparison, deserializeFile))
      : adoptCanonicalPayloads ? comparison : cloneJsonData(comparison)
  ));
};

/**
 * @param {{ renderRequest?: unknown, resources?: unknown, webFiles?: unknown }} canonical A Generate candidate:
 *   the request it built or projected, its resources and Web file bindings.
 * @param {{
 *   adoptOwnedRequest?: boolean, drawing: DrawingState, conservationPairs: AdoptedConservationPairs, installRings?: boolean
 * }} options
 *   `drawing`: the drawing Generate drew, whose comparison and ring files the request's resources replace;
 *   `conservationPairs`: the hash pairs of the request's conservation rings (`conservationHashPairs`), or
 *   `'committed'` for a candidate of the committed request that ran no conservation search (its pairs stay, and the
 *   draft's Linear comparisons stay as the draft has them);
 *   `installRings`: the candidate is a Circular Generate that searched rings (`adoptCircularRingResult` decides it
 *   from the rings that Generate searched). Only such a candidate installs the rings' tables, genomes and series into
 *   the draft; any other (a Linear Generate, a Generate that searched no ring, a rotation, an alignment, a placement)
 *   replaces only the committed Session and leaves the draft's rings as the draft has them (R1 (c)).
 * @returns {boolean} Whether it installed the Circular drawing's ring files (a Generate's LOSAT-cache result).
 */
export const adoptCanonicalRenderArtifacts = (
  canonical,
  { adoptOwnedRequest = false, drawing, conservationPairs, installRings = false }
) => {
  const ownedCanonical = adoptOwnedRequest
    ? adoptRuntimeCanonicalSession(canonical)
    : canonical;
  const preserveAdoptedResources = isAdoptedCanonicalSession(ownedCanonical);
  const sessionResourceTable = preserveAdoptedResources
    ? adoptCurrentSessionResources(ownedCanonical?.resources)
    : null;
  const projection = projectCanonicalSessionRequest({
    ...ownedCanonical,
    sessionResourceTable,
    deferResourceContent: preserveAdoptedResources,
    adoptCanonicalPayloads: preserveAdoptedResources
  });
  const nextCommittedCanonicalSession = preserveAdoptedResources
    ? adoptRuntimeCanonicalSession(ownedCanonical)
    : cloneCanonicalSession(ownedCanonical);
  /** @type {ReturnType<typeof deserializeCanonicalComparisons> | null} */
  let nextLinearComparisons = null;
  /** @type {{
   *   blasts: any[], fastas: any[], sequenceSources: any[],
   *   projectedConservation: Record<string, any> | undefined, series: Record<string, any>[]
   * } | null} */
  let nextCircularState = null;
  if (projection.mode === 'linear' && conservationPairs !== 'committed') {
    // A candidate of the committed request leaves the draft's comparisons as the draft has them (R1 (c), OV-3314).
    nextLinearComparisons = deserializeCanonicalComparisons(
      projection.files.linearCanonicalComparisons,
      { adoptCanonicalPayloads: preserveAdoptedResources }
    );
  } else if (installRings && projection.files.c_conservation_blasts_source === 'losat-cache') {
    const projectedConservation = projection.config.circularConservation;
    // Each adopted ring is the request's ring at its table's place. The rings' adoption transition gives each ring the
    // LOSAT genetic code Generate searched it with, which the request does not carry (`adoptCircularRingResult`), and
    // its reconcile names each entry's table.
    const nextSeries = Array.isArray(projectedConservation?.series)
      ? projectedConservation.series.map((entry, index) => ({ ...entry, sourceIndex: index }))
      : [];
    nextCircularState = {
      blasts: (projection.files.c_conservation_blasts || [])
        .map((/** @type {unknown} */ entry) => deserializeFile(entry))
        .filter(Boolean),
      fastas: (projection.files.c_conservation_fastas || [])
        .map((/** @type {unknown} */ entry) => deserializeFile(entry)),
      sequenceSources: (projection.files.c_conservation_sequence_sources || [])
        .map((/** @type {unknown} */ entry) => deserializeFile(entry)),
      projectedConservation,
      series: nextSeries
    };
  }

  // Everything that can validate, project, or deserialize finishes before the
  // committed request and its comparison-backed draft resources are replaced.
  activeSessionResourceTable = sessionResourceTable;
  setCommittedCanonicalSession(nextCommittedCanonicalSession,
    conservationPairs === 'committed' ? committedConservationPairs : conservationPairs);
  if (nextLinearComparisons) {
    bindDrawingCanonicalComparisons(state.inputFiles, drawing.slices.inputs, nextLinearComparisons);
  }
  if (nextCircularState) {
    const inputs = drawing.slices.inputs;
    bindDrawingInputFileList(state.inputFiles, inputs, 'c_conservation_blasts', nextCircularState.blasts);
    setConservationBlastsSource(inputs, 'losat-cache');
    bindDrawingInputFileTree(state.inputFiles, inputs, 'c_conservation_fastas', nextCircularState.fastas);
    bindDrawingInputFileTree(state.inputFiles, inputs, 'c_conservation_sequence_sources', nextCircularState.sequenceSources);
    // Show Comparison Rings stays the drawing's: a Generate searched the rings
    // only while it was on, and an adopted committed request leaves a draft
    // that turned it off since (OV-2818). The ring width and gap stay the
    // draft's too: the request read them from the draft, so they differ only
    // by an edit made while the search ran, which stays (OV-3959).
    if (nextCircularState.projectedConservation) {
      drawing.circularConservation.source = 'losat';
      drawing.circularConservation.reference = nextCircularState.projectedConservation.reference;
      drawing.circularConservation.series.splice(
        0,
        drawing.circularConservation.series.length,
        ...nextCircularState.series
      );
    }
  }
  return Boolean(nextCircularState);
};

/** @returns {CanonicalRenderRequest | null} */
export const getCommittedCanonicalRenderRequest = () => {
  void committedCanonicalRevision.value;
  return committedCanonicalSession?.renderRequest || null;
};

/**
 * For one note render: whether the committed request can show the live value
 * of each `requestPath` of its drawing, the one whose artifact is displayed
 * (`state.generatedDrawingId`), or of its one `item` (`liveSettingNoteApplies`),
 * read with one set of draft inputs: that drawing's own Linear cards and Depth
 * files (`LiveSettingInputs`). Without a committed request every path can
 * while no Result is shown; a Result shown without one (a Session 27 to 30)
 * applies nothing live, so no path can (OV-2237). The app setup gives it to
 * `SettingNote` (`SETTING_NOTE_APPLIES`).
 * @param {LiveSettingItem | null} [item]
 * @returns {(requestPath: string) => boolean}
 */
export const committedSettingNotePredicate = (item = null) => {
  const request = getCommittedCanonicalRenderRequest();
  if (!request) {
    const applies = !(Array.isArray(state.results.value) && state.results.value.length > 0);
    return () => applies;
  }
  const drawing = state.drawingOf(state.generatedDrawingId.value);
  const inputs = liveSettingInputsOf(drawing, state.inputFiles.fileOf);
  const resources = committedCanonicalSession?.resources;
  const undoneHides = state.undoneTrackHides.value.get(drawing.id);
  return (requestPath) => liveSettingNoteApplies(request, requestPath, drawing, inputs, resources, item, undoneHides);
};

/**
 * Whether the canvas change that waits for Generate in the drawing whose
 * artifact is displayed enters or leaves One circle (`canvasChangeIsOneCircle`);
 * false without a committed request. The app setup gives it to `SettingNote`
 * (`SETTING_NOTE_ONE_CIRCLE_CHANGE`).
 * @returns {boolean}
 */
export const committedOneCircleChange = () => {
  const request = getCommittedCanonicalRenderRequest();
  return request !== null && canvasChangeIsOneCircle(request, state.drawingOf(state.generatedDrawingId.value));
};

/**
 * Each record of the committed Linear request with the card of `drawing`
 * that still draws it, matched by record key (`linearRecordCardIndexes`): the
 * record as the request asked for it (its region), and the card whose record
 * list gives its source length. null without a committed Linear request or
 * while a record has no such card.
 * @param {DrawingState} drawing the drawing whose Result is shown
 * @returns {{ record: CanonicalRenderRequest['records'][number], seq: LinearSeq }[] | null}
 */
export const committedLinearRecordCards = (drawing) => {
  const request = getCommittedCanonicalRenderRequest();
  if (request?.mode !== 'linear') return null;
  const indexes = linearRecordCardIndexes(
    request, liveSettingInputsOf(drawing, state.inputFiles.fileOf), committedCanonicalSession?.resources
  );
  return indexes && request.records.map((record, position) => ({ record, seq: drawing.linearSeqs[indexes[position]] }));
};

/**
 * The drawing whose hides the live track apply of `drawing` applies to the
 * committed request (`liveTrackHideDrawing`); null while nothing applies (a
 * refused apply) and without a committed request.
 * @param {DrawingState} drawing
 */
export const committedTrackHideDrawing = (drawing) => {
  const request = getCommittedCanonicalRenderRequest();
  return request ? liveTrackHideDrawing(request, drawing, liveSettingInputsOf(drawing, state.inputFiles.fileOf), committedCanonicalSession?.resources) : null;
};

// The cast states what every writer of the variable establishes (see the typedef); it claims no leaf.
/** @returns {CommittedCanonicalSession | null} */
export const getCommittedCanonicalSession = () => /** @type {CommittedCanonicalSession | null} */ (committedCanonicalSession);

// The replacement count of the committed Session: an automatic rerender
// commits what it drew only while it is the one it started from (R1 (c)).
export const readCommittedCanonicalRevision = () => committedCanonicalRevision.value;

// R1 (c): an automatic rerender that applied live setting values commits them
// to the committed Session, which then names what the shown Result draws
// (Save writes them as committed, PD-OI-102). Only those request paths, the
// Web file entries a Record names write keeps beside them (F-2), and the
// Depth resources a live Depth show or hide adds or drops change, and the
// request keeps the track parts its Generate kept; the draft stays. The
// Session is replaced, not edited, so a History artifact that holds the
// previous one keeps it.
/** @param {readonly LiveSettingWrite[]} writes */
export const commitLiveSettingValues = (writes) => {
  if (!committedCanonicalSession || writes.length === 0) return;
  const renderRequest = cloneJsonData(committedCanonicalSession.renderRequest);
  applyLiveSettingWrites(renderRequest, writes);
  carryKeptTrackParts(committedCanonicalSession.renderRequest, renderRequest, writes);
  const resources = applyLiveResourceWrites(committedCanonicalSession.resources, writes);
  if (resources !== committedCanonicalSession.resources && activeSessionResourceTable) {
    activeSessionResourceTable = adoptCurrentSessionResources(resources);
  }
  const next = { ...committedCanonicalSession, renderRequest, resources,
    webFiles: applyLiveWebFileWrites(committedCanonicalSession.webFiles, writes) };
  setCommittedCanonicalSession(isAdoptedCanonicalSession(committedCanonicalSession) ? adoptRuntimeCanonicalSession(next) : next, committedConservationPairs);
};

// The recorded track settings of the shown mode's loaded Result; the other mode has none.
export const getLoadedTrackSettings = () => {
  void committedCanonicalRevision.value;
  return loadedTrackSettings?.mode === state.mode.value ? loadedTrackSettings : null;
};

// The Linear Accession and Length visibility the shown Result was drawn with.
export const getCommittedLinearDefinitionVisibility = () => (
  linearDefinitionVisibilityOf(getCommittedCanonicalRenderRequest())
);

// The record count of a committed source, as the Source recipe reads it before
// it names records by #index (Export Feature Edits TSV).
/**
 * @param {string} resourceId
 * @param {'genbank' | 'fasta'} kind
 */
export const readCommittedResourceRecordCount = (resourceId, kind) => (
  readCanonicalResourceRecordCount(committedCanonicalSession?.resources, resourceId, kind)
);

/**
 * A drawing's committed request as its artifact holds it: the request, its resource table and the conservation hash
 * pairs it names. `restore(null)` installs an artifact without a committed Session (E1: an empty mode slot).
 * @typedef {{
 *   committedCanonicalSession: Record<string, any> | null, activeSessionResourceTable: any,
 *   conservationPairs: ConservationPairs
 * }} CanonicalArtifactState
 */
export const canonicalRenderArtifactOwner = Object.freeze({
  /** @returns {Readonly<CanonicalArtifactState>} */
  capture: () => Object.freeze({ committedCanonicalSession, activeSessionResourceTable, conservationPairs: committedConservationPairs }),
  /** @param {CanonicalArtifactState | null} snapshot */
  restore: (snapshot) => {
    setCommittedCanonicalSession(snapshot?.committedCanonicalSession ?? null, snapshot?.conservationPairs ?? NO_CONSERVATION_PAIRS);
    activeSessionResourceTable = snapshot?.activeSessionResourceTable ?? null;
  }
});

/**
 * B-LOAD (OV-1145, D-128): a Session up to 47 stored the protein results of a
 * reversed Linear record in the drawn frame. Once Load shows its stored
 * figure, Python converts them; the bytes replace the stored ones under their
 * IDs in the shown artifact, each kept one and each Linear drawing's views of
 * them, before History takes its base. Each resources object and resource
 * table is replaced once. A failure throws, and the Load rolls back (PD-OI-046).
 * @param {ProteinFrameSource} source
 * @param {readonly Readonly<ArtifactSlot>[]} keptSlots The artifacts of the drawings not shown.
 * @param {DrawingState} shownDrawing The drawing of the shown artifact.
 * @returns {Promise<Readonly<ArtifactSlot>[] | null>} Every kept artifact, the changed ones holding the converted bytes; null when none changed.
 */
const convertLoadedProteinResultFrames = async (source, keptSlots, shownDrawing) => {
  /** @typedef {Readonly<CanonicalArtifactState>} CanonicalHolder */
  /** @type {(CanonicalHolder | null)[]} */
  const kept = keptSlots.map((slot) => slot.runtimeState?.canonical ?? null);
  /** @type {CanonicalHolder} */
  const shown = canonicalRenderArtifactOwner.capture();
  const converted = await convertStoredProteinResultFrames(source, [
    shown.committedCanonicalSession, ...kept.map((holder) => holder?.committedCanonicalSession)
  ]);
  if (converted.size === 0) return null;
  /** @type {Map<unknown, Record<string, unknown>>} */
  const resourcesOf = new Map();
  /** @type {Map<unknown, NonNullable<typeof activeSessionResourceTable>>} */
  const tableOf = new Map();
  /** @param {CanonicalHolder} holder @returns {Promise<CanonicalHolder>} */
  const replace = async (holder) => {
    const session = holder.committedCanonicalSession;
    if (!session) return holder;
    if (!resourcesOf.has(session.resources)) {
      resourcesOf.set(session.resources, await withConvertedResources(session.resources, converted));
    }
    const resources = resourcesOf.get(session.resources);
    if (resources === session.resources) return holder;
    const table = holder.activeSessionResourceTable;
    if (table && !tableOf.has(table)) tableOf.set(table, adoptCurrentSessionResources(resources));
    const next = { ...session, resources };
    return {
      ...holder,
      committedCanonicalSession: isAdoptedCanonicalSession(session) ? adoptRuntimeCanonicalSession(next) : next,
      activeSessionResourceTable: table ? tableOf.get(table) ?? null : null
    };
  };
  const nextShown = await replace(shown);
  /** @type {(CanonicalHolder | null)[]} */
  const nextKept = [];
  for (const holder of kept) nextKept.push(holder ? await replace(holder) : null);
  if (nextShown !== shown) canonicalRenderArtifactOwner.restore(nextShown);
  // A Linear drawing's draft reads them through views of its artifact's table.
  /** @param {DrawingState} drawing @param {CanonicalHolder | null} holder */
  const rebindComparisons = (drawing, holder) => {
    const linearTable = holder?.committedCanonicalSession?.renderRequest?.mode === 'linear' ? holder.activeSessionResourceTable : null;
    if (!linearTable) return;
    const comparisons = drawing.files.linearCanonicalComparisons;
    bindDrawingCanonicalComparisons(state.inputFiles, drawing.slices.inputs, comparisons.map((comparison) => {
      const view = /** @type {SessionResourceFileView | null} */ (state.inputFiles.fileOf(comparison?.file));
      const resourceId = /** @type {{ resourceId?: string } | null} */ (getSessionResourceSource(view))?.resourceId;
      return view && resourceId !== undefined && converted.has(resourceId)
        ? { ...comparison, file: state.inputFiles.registerFile(createSessionResourceFileView(linearTable, resourceId, view)) }
        : comparison;
    }));
  };
  rebindComparisons(shownDrawing, nextShown);
  keptSlots.forEach((slot, index) => rebindComparisons(state.drawingOf(slot.drawingId), nextKept[index]));
  return nextKept.some((holder, index) => holder !== kept[index])
    ? keptSlots.map((slot, index) => (nextKept[index] === kept[index] ? slot : createArtifactSlot({
      ...slot, drawing: state.drawingOf(slot.drawingId), runtimeState: { ...slot.runtimeState, canonical: nextKept[index] }
    }))) : null;
};

/**
 * OV-1181: the same stage for a Session 39, whose Load commits a detached
 * copy and gives the draft detached files. The copy takes the converted
 * bytes, and the Linear draft's comparisons are projected again from them
 * with the input Load projected them with. A failure throws, and the Load
 * rolls back (PD-OI-046).
 * @template {{ renderRequest?: unknown, resources?: unknown }} T
 * @param {ProteinFrameSource} source
 * @param {T} committed
 * @param {Parameters<typeof projectCanonicalSessionRequest>[0] | null} projectionInput
 * @param {DrawingState} committedDrawing The drawing of the committed set, whose comparisons a Linear request projects again.
 * @returns {Promise<T>} `committed` itself when nothing is converted
 */
const convertDetachedProteinResultFrames = async (source, committed, projectionInput, committedDrawing) => {
  const converted = await convertStoredProteinResultFrames(source, [/** @type {StoredDrawing} */ (committed)]);
  if (converted.size === 0) return committed;
  const resources = await withConvertedResources(/** @type {Record<string, unknown>} */ (committed.resources), converted);
  const mode = /** @type {UnvalidatedFields<'mode'> | undefined} */ (committed.renderRequest)?.mode;
  if (projectionInput && mode === 'linear') {
    bindDrawingCanonicalComparisons(state.inputFiles, committedDrawing.slices.inputs, deserializeCanonicalComparisons(
      // Load listed the entries it dropped when it first read them.
      readCanonicalComparisonEntries(projectCanonicalSessionRequest({ ...projectionInput, resources }).files.linearCanonicalComparisons,
        'files.linearCanonicalComparisons', null)
    ));
  }
  return { ...committed, resources };
};

/**
 * The rows of the comparison series a Session 31-44 saved without a draft, or a Session 31-39 whose draft Load reads
 * over its request, loses (OV-4538, OV-4610, OV-4612). Their series are the request's, one per ring; a ring loses its
 * series when the reading left its table's place in the bindings empty or the request's reader dropped it
 * (`readStoredRenderRequest`). Each is named at that place in the file by the ring's own label there
 * (`requestRingLabel`): the writer pairs the stored request's rings and the bindings' table places by position. Load
 * reads the request without a dropped ring, whose label is no longer in it.
 * @param {{ renderRequest?: unknown, webFiles?: unknown }} file The Session as stored.
 * @param {unknown} kept The bindings' table list as the reading kept it, whose empty places are named; none for a
 *   Session 31-39's draft, whose series name them (`withoutUnreadConservationSeries`).
 * @param {readonly number[]} droppedRings The places of the rings the request's reader dropped, named in every case.
 * @param {LegacySessionRead['filesAt']} filesAt Where the file holds its input files.
 * @returns {LoadRepair[]}
 */
const unreadProjectedRingRows = (file, kept, droppedRings, filesAt) => {
  const empty = (Array.isArray(kept) ? kept : []).flatMap((entry, place) => (entry ? [] : [place]));
  const lost = [...new Set([...empty, ...droppedRings])].sort((left, right) => left - right);
  if (lost.length === 0) return [];
  const { renderRequest, webFiles } = file;
  const options = isPlainObject(renderRequest) && isPlainObject(renderRequest.diagramOptions) ? renderRequest.diagramOptions : {};
  const bindings = isPlainObject(webFiles) && isPlainObject(webFiles.bindings) ? webFiles.bindings.c_conservation_blasts : undefined;
  const stored = Array.isArray(bindings) ? bindings : [];
  return lost.map((place) => {
    const binding = stored[place];
    const fileName = String((isPlainObject(binding) && binding.name) || `comparison-${place + 1}.tsv`);
    return loadRepair({
      code: 'comparison-series-dropped', path: `${filesAt}.c_conservation_blasts[${place}]`, effect: 'dropped',
      label: requestRingLabel(options.conservationLabels, place, fileName)
    });
  });
};

/**
 * OV-893 (E-OD30): a Circular comparison series whose BLAST table Load could
 * not read (an empty place of `c_conservation_blasts`) is left out with its
 * files, as Remove leaves a series out (`withoutConservationSeries`), and
 * listed; the series after it keep their own files, and with none left the
 * comparison is off, as after Remove. OV-898 (E-OD35): a place past the
 * draft's series (each place of a draft without series) is named by
 * `labels`, by place, so those labels stand in for its series: the place
 * leaves out its label, and the rings after it keep theirs. Such a place is
 * listed at its table's place when it had a label or an entry Load cannot
 * read; an empty place with neither is no row. Writes the file lists of
 * `files`; returns the draft with the series and labels left. A Session
 * 27-44's first reading runs it on the stored entries `readStoredFiles`
 * kept, so its files and series reach Python aligned (D-15-139); the
 * drawings of Python's Session 51 then hold no empty place.
 * @param {Record<string, unknown>} config The Circular draft Load installs.
 * @param {Record<string, unknown>} files The candidate's file slots (`applyFiles`),
 *   or the stored entries a first reading kept.
 * @param {{ seriesAt: string | null, filesAt: string, stored: unknown }} where Where the
 *   draft's series and the input files are in the file, and the stored table
 *   list there (`files.c_conservation_blasts` of a Session 27-30; a dropped
 *   binding of a later one is already listed). `seriesAt` is null when the
 *   file holds no draft of the series (Python projected them for a Session
 *   31-44 without one): such a series was named by the file's first reading
 *   (`unreadProjectedRingRows`) and is left out here without a row.
 * @param {LoadRepair[]} repairs
 * @returns {Record<string, unknown>}
 */
const withoutUnreadConservationSeries = (config, files, { seriesAt, filesAt, stored }, repairs) => {
  /** @param {unknown} list @returns {(ConservationFile | null)[]} */
  const placed = (list) => (Array.isArray(list) ? list : []);
  /**
   * A ring genome's place: its files, or one file or none as a Session 50 or older wrote it.
   * @param {unknown} list @returns {ConservationSourcePlace<ConservationFile>[]}
   */
  const placedRings = (list) => (Array.isArray(list) ? list : []);
  if (!placed(files.c_conservation_blasts).some((file) => !file)) return config;
  const conservation = isPlainObject(config.circularConservation) ? config.circularConservation : {};
  const series = /** @type {RawConservationSeriesEntry[]} */ (Array.isArray(conservation.series) ? conservation.series : []);
  // Where each table, in series order, is in the stored list: each entry's table as Generate matches it, an entry
  // whose table Load could not read at the empty place it names; then the places no entry takes (`labels` name them).
  const { places, unplaced } = conservationSourcesOfSeries(placed(files.c_conservation_blasts), { series }, { emptyPlaces: true });
  const storedPlaces = [...places, ...unplaced];
  /** @template T @param {T[]} list @returns {(T | null)[]} */
  const inSeriesOrder = (list) => storedPlaces.map((place) => (place === null ? null : list[place] ?? null));
  const storedTables = placed(stored);
  let kept = {
    blasts: inSeriesOrder(placed(files.c_conservation_blasts)),
    fastas: inSeriesOrder(placedRings(files.c_conservation_fastas)),
    sequenceSources: inSeriesOrder(placedRings(files.c_conservation_sequence_sources)),
    series: [...series, ...parseConservationLabelText(conservation.labels).slice(series.length).map((label) => ({ label }))],
    enabled: true
  };
  let keptSeries = series.length;
  for (let index = kept.blasts.length - 1; index >= 0; index -= 1) {
    if (kept.blasts[index]) continue;
    const label = kept.series[index]?.label;
    const place = storedPlaces[index];
    if (index < series.length) {
      keptSeries -= 1;
      if (seriesAt !== null) {
        repairs.push(loadRepair({
          code: 'comparison-series-dropped', path: `${seriesAt}[${index}]`, effect: 'dropped',
          ...(typeof label === 'string' ? { label } : {})
        }));
      }
    } else if (typeof label === 'string' || (place !== null && !holdsNothing(storedTables[place]))) {
      repairs.push(loadRepair({
        code: 'comparison-series-dropped', path: `${filesAt}.c_conservation_blasts[${place ?? index}]`, effect: 'dropped',
        ...(typeof label === 'string' ? { label } : {})
      }));
    }
    kept = withoutConservationSeries(kept, index);
  }
  files.c_conservation_blasts = kept.blasts;
  files.c_conservation_fastas = kept.fastas;
  files.c_conservation_sequence_sources = kept.sequenceSources;
  // Load turns the comparison off only when no series is left. The label list names only the rings past the series,
  // by place: each series place holds a stand-in its reader skips (`listLabelOfUnclaimedSource` reads past the series),
  // so a series label with a comma shifts no place (OV-3197).
  return { ...config, circularConservation: {
    ...conservation,
    series: kept.series.slice(0, keptSeries),
    labels: kept.series.map((entry, index) => (index < keptSeries ? '-' : String(entry.label))).join(','),
    ...(kept.enabled ? {} : { enabled: false })
  } };
};

/**
 * Which stored file entries a reading keeps (D-15-139): a descriptor or a
 * Session resource view `deserializeFile` reads (`isReadableStoredFile`), or,
 * for the bindings of a Session 31-44 file, a binding the Session reader
 * kept (`readWebFileBindings` set each one it dropped to null).
 * @typedef {(entry: unknown) => boolean} StoredFileTest
 */
/** @type {StoredFileTest} */
const isKeptBinding = (entry) => isPlainObject(entry);

/**
 * A single file slot's stored value: the first entry `readable` keeps.
 * The other entries of a list, and an entry it cannot read, are dropped and
 * listed at `path` (OV-655, TB23, E-OD07); an entry that holds nothing is no row.
 * @param {unknown} stored
 * @param {string} path
 * @param {StoredFileTest} readable
 * @param {LoadRepair[] | null} repairs
 * @returns {unknown} The kept stored entry, or null.
 */
const readFileSlot = (stored, path, readable, repairs) => {
  const entries = Array.isArray(stored) ? stored : [stored];
  const kept = entries.findIndex((entry) => !Array.isArray(entry) && readable(entry));
  const dropped = entries.filter((entry, index) => index !== kept && !holdsNothing(entry)).length;
  if (dropped && repairs) repairs.push(loadRepair({ code: 'file-entry-dropped', path, effect: 'dropped', count: dropped }));
  return kept < 0 ? null : entries[kept];
};

/**
 * A file list's stored value, read by place: an entry `readable` does not
 * keep leaves its place empty and is listed at `path[index]`; an entry that
 * holds nothing is no row. A list in a place (a ring's genome files) is read
 * so too, its places at `path[index][fileIndex]`.
 * @param {unknown} stored
 * @param {string} path
 * @param {StoredFileTest} readable
 * @param {LoadRepair[] | null} repairs
 * @returns {unknown[]}
 */
const readFileList = (stored, path, readable, repairs) => (Array.isArray(stored) ? stored : []).map((entry, index) => {
  if (Array.isArray(entry)) return readFileList(entry, `${path}[${index}]`, readable, repairs);
  if (readable(entry)) return entry;
  if (!holdsNothing(entry)) repairs?.push(loadRepair({ code: 'file-entry-dropped', path: `${path}[${index}]`, effect: 'dropped' }));
  return null;
});

/**
 * A Depth value (a list, by place, of lists): each entry `readable` does not keep is null, with no row.
 * @param {unknown} stored @param {StoredFileTest} readable @returns {unknown}
 */
const readDepthValue = (stored, readable) => (Array.isArray(stored)
  ? stored.map((entry) => readDepthValue(entry, readable)) : (readable(stored) ? stored : null));

/**
 * The single file slots of a Session's input files. A Session 27-44's
 * Circular input (`c_gb`, `c_gff`, `c_fasta`) is read here before Python
 * moves it to source cards; a Session 51 holds `circularSources`.
 */
const STORED_FILE_SLOTS = Object.freeze(['c_gb', 'c_gff', 'c_fasta', 'd_color', 't_color', 'blacklist', 'whitelist', 'qualifier_priority']);
/** The file lists, read by place. */
const STORED_FILE_LISTS = Object.freeze(['c_conservation_blasts', 'c_conservation_fastas', 'c_conservation_sequence_sources', 'c_ribbon_tables']);
/** A card's file slots: a Linear record row's, a Circular source card's. */
const STORED_CARD_FILE_SLOTS = Object.freeze(['gb', 'gff', 'fasta']);

/**
 * The one stored-form reader of a Session's input files (D-15-139): the
 * stored entries Load keeps, in the form the file holds them, with the rows
 * of what it drops at `at`. A field the file holds is read; one it lacks
 * stays absent. A Linear card's genetic code, crop and texts are read
 * (`readLinearSeqFields`, OV-568); a Linear comparison whose file is not kept
 * is left out (OV-899: its edge loads with no file, as Remove leaves it).
 * Load's first reading of a Session 27-44 sends this value to Python;
 * `applyFiles` deserializes from it.
 * @param {Record<string, unknown>} filesData `files`, or a Session 31-44's `webFiles.bindings`.
 * @param {string} at Where they are in the file.
 * @param {StoredFileTest} readable
 * @param {LoadRepair[] | null} repairs
 * @returns {Record<string, unknown>}
 */
const readStoredFiles = (filesData, at, readable, repairs) => {
  /** @type {Record<string, unknown>} */
  const read = { ...filesData };
  STORED_FILE_SLOTS.forEach((slot) => {
    if (Object.hasOwn(filesData, slot)) read[slot] = readFileSlot(filesData[slot], `${at}.${slot}`, readable, repairs);
  });
  STORED_FILE_LISTS.forEach((slot) => {
    if (Object.hasOwn(filesData, slot)) read[slot] = readFileList(filesData[slot], `${at}.${slot}`, readable, repairs);
  });
  if (Object.hasOwn(filesData, 'c_depth')) read.c_depth = readDepthValue(filesData.c_depth, readable);
  if (Array.isArray(filesData.linearSeqs)) {
    read.linearSeqs = filesData.linearSeqs.map((/** @type {Record<string, unknown>} */ seq, index) => {
      const seqAt = `${at}.linearSeqs[${index}]`;
      const fields = readLinearSeqFields(seq, seqAt);
      repairs?.push(...fields.repairs);
      /** @type {Record<string, unknown>} */
      const kept = { ...seq };
      Object.entries(fields.value).forEach(([field, value]) => {
        if (Object.hasOwn(seq, field)) kept[field] = value;
      });
      STORED_CARD_FILE_SLOTS.forEach((slot) => {
        if (Object.hasOwn(seq, slot)) kept[slot] = readFileSlot(seq[slot], `${seqAt}.${slot}`, readable, repairs);
      });
      if (Object.hasOwn(seq, 'depth')) kept.depth = readDepthValue(seq.depth, readable);
      return kept;
    });
  }
  if (Array.isArray(filesData.circularSources)) {
    read.circularSources = filesData.circularSources.map((/** @type {Record<string, unknown>} */ source, index) => {
      /** @type {Record<string, unknown>} */
      const kept = { ...source };
      STORED_CARD_FILE_SLOTS.forEach((slot) => {
        if (Object.hasOwn(source, slot)) {
          kept[slot] = readFileSlot(source[slot], `${at}.circularSources[${index}].${slot}`, readable, repairs);
        }
      });
      return kept;
    });
  }
  if (Array.isArray(filesData.linearCanonicalComparisons)) {
    read.linearCanonicalComparisons = readCanonicalComparisonEntries(filesData.linearCanonicalComparisons,
      `${at}.linearCanonicalComparisons`, repairs);
  }
  if (Array.isArray(filesData.linearComparisons)) {
    read.linearComparisons = filesData.linearComparisons.filter((/** @type {UnvalidatedFields<'file'>} */ comparison) => (
      Array.isArray(comparison?.file) || readable(comparison?.file)));
  }
  return read;
};

/**
 * A read draft's Linear comparison plan in the form Save writes it
 * (`serializeLinearComparisonPlan`; the draft readers give the drawing's,
 * whose edges hold their runtime `file`, OV-1933), with each edge the read
 * files keep no comparison file for no longer file-active, as `applyFiles`
 * leaves it (OV-899, as the pair card's Remove leaves it). Load's first
 * reading of a Session 27-44 sends this draft to Python.
 * @param {Record<string, unknown>} config
 * @param {Record<string, unknown> | null} readFiles The files `readStoredFiles` kept; none, no edge is changed.
 * @returns {Record<string, unknown>}
 */
const withStoredComparisonPlan = (config, readFiles) => {
  if (!Object.hasOwn(config, 'linearComparisonPlan')) return config;
  const plan = serializeLinearComparisonPlan(config.linearComparisonPlan);
  if (readFiles) {
    const bound = new Set((Array.isArray(readFiles.linearComparisons) ? readFiles.linearComparisons : [])
      .map((/** @type {UnvalidatedFields<'id'>} */ comparison) => String(comparison?.id || '')));
    plan.edges.forEach((edge) => { if (!bound.has(edge.id)) edge.fileActive = false; });
  }
  return { ...config, linearComparisonPlan: plan };
};

/**
 * The inputs a Load reads into its candidate before the commit installs them
 * (`installLiveFileState`): every input field and card file, the Circular
 * record catalog, the reorder notice, and the Circular input type it reads.
 * @typedef {{
 *   files: Record<string, unknown>, circularRecordList: { value: CircularRecordEntry[] },
 *   circularRecordDiscovery: Record<string, unknown>, linearReorderNotice: { value: string }, cInputType: { value: string }
 * }} LoadCandidateInputs
 */
/** A Circular source card as Load reads it back: each file as stored. @typedef {{ uid: string, gb: FileLike | null, gff: FileLike | null, fasta: FileLike | null }} RestoredCircularSource */
/**
 * One comparison-plan edge's row of the files Load binds (`linearComparisons`, unvalidated): the edge's ID, its file,
 * and the name its request stored for the file (`LoadedSourceName`, read through `loadedSourceNameField`, OV-3592).
 * @typedef {{ id?: unknown, file?: unknown, loadedSourceName?: unknown }} LoadedComparisonFileRow
 */
/**
 * Reads the saved inputs into the Load candidate (`targetState`).
 * `targetDrawing` holds the Linear record layout and comparison plan that the
 * Files reconcile (the candidate's). The Linear record rows the Files hold are
 * returned (`linearSeqs`): the candidate keeps them until the commit.
 * @param {Record<string, any> | null} filesData
 * @param {{
 *   adoptCanonicalPayloads?: boolean, resolveRecordInputs?: boolean, targetState: LoadCandidateInputs,
 *   targetDrawing: Pick<DrawingState, 'linearRecordRows' | 'linearComparisonPlan'> & { readonly slices: { readonly settings: SettingsSlice } },
 *   repairs?: LoadRepair[] | null, at?: string, circularRequest?: boolean, legacyRecordPositions?: boolean
 * }} options `repairs`: Load lists what it drops from the saved inputs, at
 *   `at`, where the inputs are in the file (`files`, `webFiles.bindings`).
 *   `circularRequest`: the files are the projection of a Circular request.
 *   `legacyRecordPositions`: the Session may name records by their flat positions over its cards (a Session
 *   50 or older, or a Session 51 that kept a flat `#N`, `loadFiles`).
 */
const applyFiles = (filesData, {
  adoptCanonicalPayloads = false, resolveRecordInputs = true, targetState, targetDrawing, repairs = null, at = 'files',
  circularRequest = false, legacyRecordPositions = false
}) => {
  targetState.circularRecordList.value = [];
  Object.assign(targetState.circularRecordDiscovery, idleCircularRecordDiscovery());
  targetState.files.c_depth = null;
  targetState.files.c_conservation_blasts = [];
  targetState.files.c_conservation_blasts_source = null;
  targetState.files.c_conservation_fastas = [];
  targetState.files.c_conservation_sequence_sources = [];
  targetState.files.c_ribbon_tables = [];
  targetState.files.linearCanonicalComparisons = [];
  // The setting-table cards are cleared by Reset Settings, which every Session replace runs first.
  targetState.linearReorderNotice.value = '';
  /**
   * The rows of the cards Load gives: each card its saved row, else a row of its own, the one reconciliation of rows
   * and cards, whether the file stores the cards or not (OV-3714). A settings-only Load resolves no record inputs:
   * it keeps the saved rows of the cards a file stores, and a file with no inputs leaves no rows.
   * @param {readonly { uid: string }[]} cards
   */
  const reconcileRows = (cards) => {
    if (resolveRecordInputs) {
      SETTINGS_SLICE.install(targetDrawing.slices.settings, { linearRecordRows: reconcileLinearRecordLayout(cards, targetDrawing.linearRecordRows) });
    }
  };

  if (!filesData) {
    const linearSeqs = normalizeLinearSeqList([]);
    // The saved rows name cards this Load does not give.
    if (resolveRecordInputs) reconcileRows(linearSeqs);
    else SETTINGS_SLICE.install(targetDrawing.slices.settings, { linearRecordRows: [] });
    installComparisonPlan(targetDrawing, reconcileLinearComparisonPlan(targetDrawing.linearComparisonPlan, linearSeqs));
    return { collapsedLinearSeqs: false, linearSeqs, circularSources: [] };
  }

  // The stored entries Load keeps, with their rows; each is deserialized below.
  const read = readStoredFiles(filesData, at, isReadableStoredFile, repairs);
  /** @param {unknown} entry A kept single slot's entry (`readFileSlot`): a file or null. */
  const slotFile = (entry) => /** @type {FileLike | null} */ (deserializeFile(entry));
  /** @param {string} slot */
  const fileList = (slot) => (Array.isArray(read[slot]) ? /** @type {unknown[]} */ (read[slot]) : [])
    .map((entry) => deserializeFile(entry));
  // The Circular source cards, in drawing order, each with the files it keeps.
  /** @type {RestoredCircularSource[]} */
  const circularSources = (Array.isArray(read.circularSources) ? read.circularSources : [])
    .map((/** @type {Record<string, unknown>} */ source) => ({
      uid: String(source.uid),
      gb: slotFile(source.gb),
      gff: slotFile(source.gff),
      fasta: slotFile(source.fasta)
    }));
  // OV-2881: the cards a Circular request draws are read when Generate needs
  // their records (`readDrawingRecordIdentities`), not after Load, so the
  // loaded draft (its Record Order) stays as saved until an edit.
  const loadedInputs = circularSourceInputs(targetState.cInputType.value, circularSources);
  if (circularRequest && circularInputComplete(loadedInputs)) {
    Object.assign(targetState.circularRecordDiscovery, {
      status: 'deferred', error: '', inputType: targetState.cInputType.value,
      sources: loadedInputs.map(({ uid, primaryFile, pairedFile }) => ({ uid, primaryFile, pairedFile, error: '' }))
    });
  }
  // OV-2867: the cards as loaded, which an older Session's flat record
  // positions count over (`legacyCircularRecordKeys`); refs once bound.
  const loadedCards = /** @type {CircularCardMark[]} */ (/** @type {unknown} */ (loadedInputs
    .map(({ uid, primaryFile, pairedFile }) => ({ uid, primaryFile, pairedFile, recordIds: null }))));
  targetState.files.c_legacy_record_cards = legacyRecordPositions && cardsTakeLegacyRecordPositions(circularSources)
    ? loadedCards : null;
  // A Depth slot holds a list. The rows of a record-major matrix stand for the
  // records of the cards as loaded (OV-2868), however their read is deferred.
  targetState.files.c_depth = deserializeFile(read.c_depth);
  targetState.files.c_depth_rows = isRecordMajorDepthFileMatrix(/** @type {DrawingInputFiles['c_depth']} */ (targetState.files.c_depth)) ? loadedCards : null;
  // A table's place stays until Load leaves out its series (`withoutUnreadConservationSeries`).
  targetState.files.c_conservation_blasts = fileList('c_conservation_blasts');
  targetState.files.c_conservation_blasts_source = filesData.c_conservation_blasts_source === 'losat-cache'
    ? 'losat-cache'
    : null;
  targetState.files.c_conservation_fastas = fileList('c_conservation_fastas');
  targetState.files.c_conservation_sequence_sources = fileList('c_conservation_sequence_sources');
  targetState.files.c_ribbon_tables = fileList('c_ribbon_tables');
  // The entries `readStoredFiles` kept: the one reading of the stored list, which listed what it dropped.
  targetState.files.linearCanonicalComparisons = deserializeCanonicalComparisons(
    read.linearCanonicalComparisons,
    { adoptCanonicalPayloads }
  );
  targetState.files.d_color = slotFile(read.d_color);
  targetState.files.t_color = slotFile(read.t_color);
  targetState.files.blacklist = slotFile(read.blacklist);
  targetState.files.whitelist = slotFile(read.whitelist);
  targetState.files.qualifier_priority = slotFile(read.qualifier_priority);

  if (Array.isArray(read.linearSeqs)) {
    const loadedLinearSeqs = read.linearSeqs.map((/** @type {Record<string, unknown>} */ seq, /** @type {number} */ index) => ({
      uid: /** @type {string} */ (seq.uid),
      gb: slotFile(seq.gb),
      gff: slotFile(seq.gff),
      fasta: slotFile(seq.fasta),
      depth: deserializeFile(seq.depth),
      // The genetic code, crop and texts (OV-568), read with their rows above; this reading lists none.
      ...readLinearSeqFields(seq, `${at}.linearSeqs[${index}]`).value
    }));
    const normalized = normalizeLinearSeqList(loadedLinearSeqs);
    const collapsed = resolveRecordInputs ? collapseEmptyLinearSeqList(loadedLinearSeqs) : loadedLinearSeqs;
    // Only a Load that resolves the record inputs leaves a card out; a list stored empty reads as one empty card.
    const collapsedLinearSeqs = resolveRecordInputs && collapsed.length !== normalized.length;
    reconcileRows(collapsed);
    /** @type {readonly LoadedComparisonFileRow[]} */
    const comparisonRows = Array.isArray(read.linearComparisons) ? read.linearComparisons : [];
    const comparisonFiles = new Map(comparisonRows
      .map((comparison) => /** @type {const} */ ([String(comparison?.id || ''), {
        // A Load candidate's edge holds its loaded file until `bindLoadedInputs` registers it (`LinearComparisonEdge`).
        file: /** @type {InputFileRef | null} */ (deserializeFile(comparison?.file)),
        loadedSourceName: comparison?.loadedSourceName
      }]))
      .filter(([id]) => id));
    const planWithFiles = normalizeLinearComparisonPlan(targetDrawing.linearComparisonPlan);
    planWithFiles.edges.forEach((edge) => {
      const { file = null, loadedSourceName = undefined } = comparisonFiles.get(edge.id) || {};
      // A retained file stays inactive; an edge Load leaves with no file (its
      // binding dropped) is as the pair card's Remove leaves it (OV-899). A
      // file Load bound from the request keeps the name it stored (OV-3592).
      if (file) restoreComparisonEdgeFile(edge, file, loadedSourceName);
      else setComparisonEdgeFile(edge, null);
    });
    installComparisonPlan(targetDrawing, reconcileLinearComparisonPlan(planWithFiles, collapsed));
    return { collapsedLinearSeqs, linearSeqs: collapsed, circularSources };
  }

  const linearSeqs = normalizeLinearSeqList([]);
  reconcileRows(linearSeqs);
  installComparisonPlan(targetDrawing, reconcileLinearComparisonPlan(targetDrawing.linearComparisonPlan, linearSeqs));
  return { collapsedLinearSeqs: false, linearSeqs, circularSources };
};

// What the Depth fit of a loaded drawing turns off (B45), read before the
// commit from the settings `applyModeSliceData` installs and the candidate's
// Depth files: the fit keeps every series and every row the app keeps without
// a Depth file (BA-OD94), so only a manual row that names no series of the
// drawing is turned off. It is listed when it was on or the file names its
// series; only the drawing's own mode's stack is listed, as the drawing never
// draws the other.
/**
 * @param {'circular' | 'linear'} mode
 * @param {SettingsContainers} installed The drawing's settings as Load installs them (`configFieldRepairs`).
 * @param {unknown} storedAdv The `adv` the file holds of it.
 * @param {{ at: string, resolveTrackPlacements: boolean, circularFiles: DepthFileSlots | DepthFileSlots[],
 *   linearRows: (DepthSlotFile | null)[][] }} options `at`: where `adv` is in the file.
 * @returns {LoadRepair[]}
 */
const depthFitRepairs = (mode, installed, storedAdv, { at, resolveTrackPlacements, circularFiles, linearRows }) => {
  if (!isPlainObject(storedAdv)) return [];
  const stored = /** @type {Record<string, unknown>} */ (storedAdv);
  const installedAdv = installed.adv;
  const installedForm = installed.form;
  const stacks = resolveTrackPlacements ? resolvedTrackStacks(installedAdv, installedForm) : null;
  const fit = fitDepthStateToSources({
    mode,
    adv: stacks ? { ...installedAdv, circular_track_slots: stacks.circularSlots, linear_track_slots: stacks.linearSlots } : installedAdv,
    circularFiles,
    linearRows
  });
  const ownStack = mode === 'linear' ? 'linear_track_slots' : 'circular_track_slots';
  const storedRows = Array.isArray(stored[ownStack]) ? /** @type {unknown[]} */ (stored[ownStack]) : [];
  /** @param {string} id Whether the file's row `id` names a series (`depthSlotTrackIndex`: a row without track_index names 0). */
  const namesSeries = (id) => storedRows.some((row) => {
    // The cast: an object (isPlainObject), whose fields are unchecked.
    const saved = /** @type {{ id?: unknown, params?: { track_index?: unknown } }} */ (isPlainObject(row) ? row : {});
    return String(saved.id || '') === id && depthSlotTrackIndex(saved) !== null;
  });
  return Object.hasOwn(stored, ownStack) ? fit.disabledRows.filter(({ list, id, enabled }) => list === mode && (enabled || namesSeries(id)))
    .map(({ id }) => loadRepair({ code: 'depth-row-disabled', path: `${at}.${ownStack}`, effect: 'changed', label: id })) : [];
};

// A loaded drawing's Depth series fit its own mode's Depth sources (plan 4.2
// `depth`): each drawing runs this once with its mode. Load listed what the
// fit drops before the commit (`depthFitRepairs`). The Linear sources are the
// record rows of the Linear drawing (`linearRows`) and the Circular sources the
// Circular drawing's Depth files (`circularFiles`), which a Session 48 holds
// once for both drawings.
/**
 * @param {DrawingState} drawing
 * @param {'circular' | 'linear'} mode
 * @param {readonly LinearSeq[]} linearRows
 * @param {DrawingInputFiles['c_depth']} circularFiles
 */
const reconcileDepthTrackStateAfterSessionFiles = (drawing, mode, linearRows, circularFiles) => {
  const fit = fitDepthStateToSources({
    mode,
    adv: drawing.adv,
    circularFiles: /** @type {DepthFileSlots | DepthFileSlots[]} */ (circularFiles),
    linearRows: linearRows.map((seq) => depthFileSlotsFromValue(seq.depth))
  });
  if (fit.linearRowWidth) {
    linearRows.forEach((seq) => {
      seq.depth = padDepthFileSlots(seq.depth, fit.linearRowWidth);
    });
  }
  drawing.adv.depth_tracks.splice(0, drawing.adv.depth_tracks.length, ...fit.depthTracks);
  // The fitted stacks as the settings resolve them: a placed stack placed, one nobody placed left unplaced (OV-3696).
  const stacks = resolvedTrackStacks(
    { ...drawing.adv, circular_track_slots: fit.circularSlots, linear_track_slots: fit.linearSlots }, drawing.form
  );
  drawing.adv.circular_track_slots.splice(0, drawing.adv.circular_track_slots.length, ...stacks.circularSlots);
  drawing.adv.linear_track_slots.splice(0, drawing.adv.linear_track_slots.length, ...stacks.linearSlots);
};

// The inputs a Load installs: each drawing's own (a Session 51 drawing's
// request and bindings, B2d-3a-2), or a Session 27-50's one set, of which
// each loaded drawing takes its mode's part: the Circular drawing its input
// fields and record catalog, the Linear drawing its committed comparisons,
// record rows, layout, and comparison plan. Each drawing takes the five card
// files of its inputs (R16-4): a Session 51 drawing its own bindings, a
// Session 27-50's drawings the one set's.
/**
 * @typedef {LoadedInputs & { circularRecordList: CircularRecordEntry[], linearRecordRows: LinearRecordRow[] }} LiveFileState
 */
/**
 * Installs one loaded drawing's inputs: its Files as `bindLoadedInputs`
 * registered them (`bound`), its record catalog or record rows.
 * @param {DrawingState} drawing
 * @param {LiveFileState} snapshot
 * @param {ReturnType<typeof bindLoadedInputs>} bound
 */
const installLiveFileState = (drawing, snapshot, bound) => {
  const { files, linearSeqs, circularSources, linearComparisonPlan, circularRecordDiscovery } = bound;
  const { linearCanonicalComparisons = [], ...circularFiles } = /** @type {Partial<DrawingInputFiles>} */ (files);
  /** @type {Partial<DrawingInputFiles>} */
  const cardFiles = Object.fromEntries(FILE_IMPORT_CARDS.map((key) => [key, circularFiles[key] ?? null]));
  if (drawing.mode === 'circular') {
    INPUTS_SLICE.install(drawing.slices.inputs, {
      files: /** @type {DrawingInputFiles} */ (circularFiles),
      circularSources,
      circularRecordList: snapshot.circularRecordList,
      circularRecordDiscovery: /** @type {CircularRecordDiscovery} */ (circularRecordDiscovery)
    });
    return;
  }
  INPUTS_SLICE.install(drawing.slices.inputs, {
    files: /** @type {DrawingInputFiles} */ ({ linearCanonicalComparisons, ...cardFiles }),
    linearSeqs
  });
  SETTINGS_SLICE.install(drawing.slices.settings, {
    linearRecordRows: snapshot.linearRecordRows,
    linearComparisonPlan: normalizeLinearComparisonPlan(linearComparisonPlan)
  });
};
/**
 * What one drawing installs once its drawing state holds its settings: a
 * loaded drawing after the Load commits, a New drawing from a region after
 * its install (`installPreparedDrawing`).
 * @typedef {object} StoredDrawingSettle
 * @property {LiveFileState} inputs Its restored inputs.
 * @property {ReturnType<typeof bindLoadedInputs>} bound Its inputs with their Files registered.
 * @property {ImportedComparisonIntent | null} comparisonClassification A Linear drawing's comparisons, classified
 *   from its request; null: none.
 * @property {Parameters<typeof restoreImportedComparisonIntent>[2]} importedComparisonResolution Its draft's stored
 *   resolution of them.
 * @property {boolean} fitDepth False for settings only: its Depth tracks stay as installed.
 */
/**
 * The per-drawing steps after a drawing's settings install, in their one
 * order: its inputs, a Linear drawing's comparison intent, its Depth fit.
 * @param {DrawingState} drawing
 * @param {StoredDrawingSettle} settle
 */
const settleStoredDrawing = (drawing, { inputs, bound, comparisonClassification, importedComparisonResolution, fitDepth }) => {
  installLiveFileState(drawing, inputs, bound);
  if (drawing.mode === 'linear') {
    restoreImportedComparisonIntent(drawing.importedComparisonIntent, comparisonClassification, importedComparisonResolution);
  }
  // Each drawing's Depth tracks fit its own rows and files (DESIGN §9).
  if (fitDepth) reconcileDepthTrackStateAfterSessionFiles(drawing, drawing.mode, drawing.linearSeqs, drawing.files.c_depth ?? null);
};

const captureSessionImportTransientState = () => ({
  semanticFileWatchersSuppressed: Boolean(
    state.semanticFileWatchersSuppressed.value
  ),
  skipCaptureBaseConfig: Boolean(state.skipCaptureBaseConfig.value),
  linearReorderNotice: state.linearReorderNotice.value,
  linearFoldedSources: [...state.linearFoldedSources],
  rightDrawer: captureRightDrawerState(state),
  showCanvasControls: Boolean(state.showCanvasControls.value),
  isPanning: Boolean(state.isPanning.value),
  panStart: cloneJsonData(state.panStart),
  selectedAnnotation: state.selectedAnnotation.value,
  selectedSpecificPreset: state.selectedSpecificPreset.value,
  specificRulePresetLoading: Boolean(state.specificRulePresetLoading.value),
  newSpecRule: cloneJsonData(state.newSpecRule),
  newPriorityRule: cloneJsonData(state.newPriorityRule),
  newColorFeat: state.newColorFeat.value,
  newColorVal: state.newColorVal.value,
  newFeatureToAdd: state.newFeatureToAdd.value,
  featureSearch: state.featureSearch.value,
  labelSearch: state.labelSearch.value,
  selectedFeatureIds: Array.from(state.selectedFeatureIds.value || []),
  selectedFeatureAnchorId: state.selectedFeatureAnchorId.value,
  featureSelectionStatus: state.featureSelectionStatus.value,
  featureSelectionSuppressNextClick: Boolean(
    state.featureSelectionSuppressNextClick.value
  ),
  featureSelectionDrag: cloneJsonData(state.featureSelectionDrag),
  labelReflowLastError: state.labelReflowLastError.value,
  clickedFeature: state.clickedFeature.value,
  clickedPairwiseMatch: state.clickedPairwiseMatch.value,
  settingsPopup: state.settingsPopup.value && { ...state.settingsPopup.value },
  featureExtractionPending: Boolean(state.featureExtractionPending.value),
  diagramElements: [...state.diagramElements.value],
  diagramElementIds: [...state.diagramElementIds.value],
  diagramElementOriginalTransforms: new Map(
    [...state.diagramElementOriginalTransforms.value].map(([element, transform]) => [
      element,
      cloneJsonData(transform)
    ])
  ),
  legendDragging: Boolean(state.legendDragging.value),
  legendDragStart: cloneJsonData(state.legendDragStart),
  legendOriginalTransform: cloneJsonData(state.legendOriginalTransform.value),
  legendInitialTransform: cloneJsonData(state.legendInitialTransform.value),
  diagramDragging: Boolean(state.diagramDragging.value),
  diagramDragStart: cloneJsonData(state.diagramDragStart),
  lengthBarElement: state.lengthBarElement.value,
  lengthBarOriginalTransform: cloneJsonData(state.lengthBarOriginalTransform.value),
  plotTitleElement: state.plotTitleElement.value,
  plotTitleDragging: Boolean(state.plotTitleDragging.value),
  plotTitleDragStart: cloneJsonData(state.plotTitleDragStart),
  plotTitleAutoTransform: cloneJsonData(state.plotTitleAutoTransform.value)
});

/** @param {ReturnType<typeof captureSessionImportTransientState>} snapshot */
const restoreSessionImportTransientState = (snapshot) => {
  state.linearReorderNotice.value = snapshot.linearReorderNotice;
  restoreFoldedLinearSources(state.linearFoldedSources, snapshot.linearFoldedSources);
  restoreRightDrawerState(state, snapshot.rightDrawer);
  state.showCanvasControls.value = snapshot.showCanvasControls;
  state.isPanning.value = snapshot.isPanning;
  Object.assign(state.panStart, cloneJsonData(snapshot.panStart));
  state.selectedAnnotation.value = snapshot.selectedAnnotation;
  state.selectedSpecificPreset.value = snapshot.selectedSpecificPreset;
  state.specificRulePresetLoading.value = snapshot.specificRulePresetLoading;
  replacePlainObject(state.newSpecRule, cloneJsonData(snapshot.newSpecRule));
  replacePlainObject(state.newPriorityRule, cloneJsonData(snapshot.newPriorityRule));
  state.newColorFeat.value = snapshot.newColorFeat;
  state.newColorVal.value = snapshot.newColorVal;
  state.newFeatureToAdd.value = snapshot.newFeatureToAdd;
  state.featureSearch.value = snapshot.featureSearch;
  state.labelSearch.value = snapshot.labelSearch;
  state.selectedFeatureIds.value = new Set(snapshot.selectedFeatureIds);
  state.selectedFeatureAnchorId.value = snapshot.selectedFeatureAnchorId;
  state.featureSelectionStatus.value = snapshot.featureSelectionStatus;
  state.featureSelectionSuppressNextClick.value =
    snapshot.featureSelectionSuppressNextClick;
  Object.assign(
    state.featureSelectionDrag,
    cloneJsonData(snapshot.featureSelectionDrag)
  );
  state.labelReflowLastError.value = snapshot.labelReflowLastError;
  state.clickedFeature.value = snapshot.clickedFeature;
  state.clickedPairwiseMatch.value = snapshot.clickedPairwiseMatch;
  // The popup of a settings section is open again where it was, as the popups above are.
  if (snapshot.settingsPopup) floatSettingsSection(state, snapshot.settingsPopup.section, snapshot.settingsPopup);
  else returnSettingsSection(state);
  state.featureExtractionPending.value = snapshot.featureExtractionPending;
  state.diagramElements.value = [...snapshot.diagramElements];
  state.diagramElementIds.value = [...snapshot.diagramElementIds];
  state.diagramElementOriginalTransforms.value = new Map(
    snapshot.diagramElementOriginalTransforms
  );
  state.legendDragging.value = snapshot.legendDragging;
  Object.assign(state.legendDragStart, cloneJsonData(snapshot.legendDragStart));
  state.legendOriginalTransform.value = cloneJsonData(snapshot.legendOriginalTransform);
  state.legendInitialTransform.value = cloneJsonData(snapshot.legendInitialTransform);
  state.diagramDragging.value = snapshot.diagramDragging;
  Object.assign(state.diagramDragStart, cloneJsonData(snapshot.diagramDragStart));
  state.lengthBarElement.value = snapshot.lengthBarElement;
  state.lengthBarOriginalTransform.value = cloneJsonData(
    snapshot.lengthBarOriginalTransform
  );
  state.plotTitleElement.value = snapshot.plotTitleElement;
  state.plotTitleDragging.value = snapshot.plotTitleDragging;
  Object.assign(state.plotTitleDragStart, cloneJsonData(snapshot.plotTitleDragStart));
  state.plotTitleAutoTransform.value = cloneJsonData(snapshot.plotTitleAutoTransform);
  state.semanticFileWatchersSuppressed.value =
    snapshot.semanticFileWatchersSuppressed;
  state.skipCaptureBaseConfig.value = snapshot.skipCaptureBaseConfig;
};

// Load's rollback snapshot (DESIGN §4.1): the drawings as objects with their
// tabs and the shown drawing's ID, which a Load replaces at its commit
// (`commitLoadedDrawings`) and never writes into, and the one-per-Session
// values it resets (`resetSessionProject`): the project's `ui` keys (title,
// LOSAT execution, PNG DPI, the shown Result's layout and offsets, ...) and
// the shown Result's artifacts (catalog features, groups, generated Legend
// inventory, stroke defaults, feature catalog). It reads no drawing.
/** @param {DrawingId} shownDrawingId The shown drawing's ID, from Load's caller (`shownDrawing`). */
const captureSessionImportSnapshot = (shownDrawingId) => ({
  drawings: state.drawingList(),
  tabs: state.drawingTabs.value,
  shownDrawingId,
  shownUi: cloneJsonData({ ...buildProjectUiData(), ...previewViewportToPersist() }),
  shownFeatures: featureArtifactData(),
  shownOrthogroups: orthogroupArtifactData(),
  shownEditorState: editorArtifactData(),
  richFeaturePopup: Boolean(state.richFeaturePopup.value),
  // A holder restored later reads the Results with the shown Result's edits (R1).
  results: previewRuntimePorts.currentResults(),
  collinearGroups: state.collinearGroups.value,
  runState: buildRunStateData(),
  // The shown drawing's LOSAT evidence, by reference (D-221): no step writes into these values, it replaces them.
  losat: Object.fromEntries(LOSAT_EVIDENCE_KEYS.map((key) => [key, toRaw(state[key].value)])),
  committedCanonicalSession: isAdoptedCanonicalSession(committedCanonicalSession)
    ? committedCanonicalSession
    : cloneCanonicalSession(committedCanonicalSession),
  activeSessionResourceTable,
  committedConservationPairs,
  loadedTrackSettings,
  errorLog: state.errorLog.value,
  resultPanelTab: state.resultPanelTab.value,
  transients: captureSessionImportTransientState()
});

/**
 * @param {ReturnType<typeof captureSessionImportSnapshot>} snapshot
 * @param {() => void} restoreHistoryMembers Gives back the History router's members the Load replaced; it runs in
 *   the task that writes the store, so a reader of the shown drawing's History finds the one the Load found (OV-2132).
 */
const restoreSessionImportSnapshot = async (snapshot, restoreHistoryMembers) => {
  state.sessionImportRollbackInProgress.value = true;
  try {
    state.semanticFileWatchersSuppressed.value = true;
    resetSessionProject();
    replaceDrawingsShowing(snapshot.drawings, snapshot.tabs, snapshot.shownDrawingId);
    restoreHistoryMembers();
    const { shownUi } = snapshot;
    applySessionUiData(shownUi);
    applyShownResultUiData(shownUi);
    // A copy of the captured palette as is (R11); the drawings are the captured ones.
    state.appliedPaletteName.value = shownUi.appliedPaletteName;
    state.appliedPaletteColors.value = cloneColors(shownUi.appliedPaletteColors);
    state.richFeaturePopup.value = snapshot.richFeaturePopup;
    LOSAT_EVIDENCE_KEYS.forEach((key) => { state[key].value = snapshot.losat[key]; });
    loadedTrackSettings = snapshot.loadedTrackSettings;
    setCommittedCanonicalSession(isAdoptedCanonicalSession(snapshot.committedCanonicalSession)
      ? snapshot.committedCanonicalSession
      : cloneCanonicalSession(snapshot.committedCanonicalSession), snapshot.committedConservationPairs);
    activeSessionResourceTable = snapshot.activeSessionResourceTable;
    state.skipCaptureBaseConfig.value = true;
    applyResultsData(snapshot.results, shownUi);
    applyFeatureArtifactData(snapshot.shownFeatures);
    // The shown Result's groups, which `resetSessionProject` cleared (OV-1770).
    applyOrthogroupArtifactData(snapshot.shownOrthogroups);
    applyEditorArtifactData(snapshot.shownEditorState);
    state.collinearGroups.value = snapshot.collinearGroups;
    applyRunStateData(snapshot.runState);
    state.errorLog.value = snapshot.errorLog;
    state.resultPanelTab.value = snapshot.resultPanelTab;
    await nextTick();
    recordSessionLifecycleEvent('session-rollback-source-restored');
    restoreSessionImportTransientState(snapshot.transients);
    recordSessionLifecycleEvent('session-rollback-transients-reconciled');
    await nextTick();
  } finally {
    state.sessionImportRollbackInProgress.value = false;
  }
};

// The one writer of the shown drawing (`state.activeDrawingId`); the shown
// mode follows it. Each caller installs the drawing where it shows another
// one: the mode transition (app/drawing-switch.js), a new Session's baseline,
// Session Load and its rollback. The caller installs the drawing's artifact.
/**
 * @param {DrawingId} id
 * @returns {DrawingState} The drawing it shows.
 */
export const installShownDrawing = (id) => {
  const drawing = state.drawingOf(id);
  state.activeDrawingId.value = id;
  return drawing;
};
/**
 * Load and its rollback: `list` and its `tabs` replace the store's drawings
 * and `shownId`, one of them, is shown. A computed value reads the shown
 * drawing as the store changes, so it stays readable at each step: the old
 * and new drawings together (a new drawing replaces an old one of its ID),
 * then the new shown one, then the new drawings alone (OV-2133).
 * @param {readonly DrawingState[]} list @param {readonly DrawingTab[]} tabs @param {DrawingId} shownId
 * @returns {DrawingState} The shown drawing.
 */
const replaceDrawingsShowing = (list, tabs, shownId) => {
  const ids = new Set(list.map((drawing) => drawing.id));
  state.replaceDrawings([...state.drawingList().filter((drawing) => !ids.has(drawing.id)), ...list],
    [...state.drawingTabs.value.filter((tab) => !ids.has(tab.id)), ...tabs]);
  const shown = installShownDrawing(shownId);
  state.replaceDrawings(list, tabs);
  return shown;
};

/**
 * One drawing a Load makes: its ID, mode and tab name.
 * @typedef {Readonly<{ id: DrawingId, mode: DiagramMode, name: string }>} LoadedDrawing
 */
/**
 * The drawings a Load makes, in tab order, and the one it opens (DESIGN §4):
 * a Session's 51 document's, the fast path's for a Session 46-50
 * (`upgradeModeScopedSession`). A Load makes no drawing of a mode the file
 * has none of; the bar's offer tab makes one (D-15-120).
 * @typedef {Readonly<{ drawings: readonly LoadedDrawing[], activeDrawingId: DrawingId }>} LoadedDrawingPlan
 */
/**
 * The one place a Load decides which drawings it makes.
 * @param {readonly LoadedDrawing[]} drawings @param {DrawingId} activeDrawingId
 * @returns {LoadedDrawingPlan}
 */
const drawingPlanOf = (drawings, activeDrawingId) => Object.freeze({
  drawings: Object.freeze(drawings),
  activeDrawingId
});
/** @param {Session51} document @returns {LoadedDrawingPlan} */
const loadedDrawingPlan = (document) => drawingPlanOf(document.drawings.map(({ id, mode, name }) => Object.freeze({
  id: /** @type {DrawingId} */ (id), mode, name
})), /** @type {DrawingId} */ (openedDrawingOf(document).id));
/**
 * One drawing's part of a Session file that its draft reads: `slice` holds
 * its `config`, `features`, `editorState` and `ui` as stored, `at` the place
 * the file holds them (the dialog's paths; '' for a Session 27-44 split).
 * @typedef {Readonly<{ slice: Readonly<Record<string, any>>, at: string }>} LoadedDraftPart
 */
/**
 * One drawing's draft as Load read it: its settings and its editor edits.
 * @typedef {Readonly<{ config: ReturnType<typeof overlayModeSliceConfig>, editorState: ReturnType<typeof normalizeEditorStateData> }>} LoadedDraft
 */
/**
 * A drawing's draft part of its Session 51 entry: its `config` and
 * `features`, and the slice fields of its `editorState` and `ui` (the entry
 * also holds its Result set's there, which its slot reads).
 * @param {SessionDrawing51} entry
 * @returns {Record<string, unknown>}
 */
const drawingDraftPartOf = (entry) => {
  /** @type {Record<string, unknown>} */
  const slice = {};
  for (const field of /** @type {const} */ (['config', 'features', 'editorState', 'ui'])) {
    if (!Object.hasOwn(entry, field)) continue;
    slice[field] = field === 'config' || field === 'features' ? entry[field] : modeSliceFieldsOf(entry[field], field);
  }
  return slice;
};
/**
 * The Load commit's one store write (DESIGN §4.1): a new drawing state for
 * each drawing of the plan. They replace the store at once and the plan's
 * shown drawing is shown; the caller installs each committed drawing.
 * A rollback puts the previous drawings back (`restoreSessionImportSnapshot`).
 * @param {LoadedDrawingPlan} plan
 * @returns {{ drawings: readonly DrawingState[], shown: DrawingState }} The plan's drawings, in tab order (the ones
 * Load installs), and the shown one.
 */
const commitLoadedDrawings = (plan) => {
  const loaded = plan.drawings.map(({ id, mode }) => createDrawingState(id, mode));
  const shown = replaceDrawingsShowing(loaded, plan.drawings.map(({ id, name }) => ({ id, name })), plan.activeDrawingId);
  return { drawings: Object.freeze(loaded), shown };
};

/**
 * A new drawing state of `copyId` with `source`'s mode and every slice of
 * `source`, each through its capture and install (the per-feature edits and
 * paint through Load's installs, `applyDrawingFeatureData` and
 * `applyDrawingEditorData`), so the copy shares no member object with its
 * source. The one copy of a drawing: Duplicate (PD-OI-090 〔作成〕) and the
 * legacy configuration Load's commit (`commitDrawingCopy`).
 * @param {DrawingState} source
 * @param {DrawingId} copyId
 * @returns {DrawingState}
 */
export const duplicateDrawingState = (source, copyId) => {
  const copy = createDrawingState(copyId, source.mode);
  const { slices } = source;
  applyDrawingFeatureData(copy, drawingFeatureData(source));
  applyDrawingEditorData(copy, normalizeEditorStateData(buildEditorStateData(source)));
  // The slices the two installs above leave out, and the exact feature edits
  // (with the Feature placements) and label tables.
  SETTINGS_SLICE.install(copy.slices.settings, SETTINGS_SLICE.capture(slices.settings));
  INPUTS_SLICE.install(copy.slices.inputs, INPUTS_SLICE.capture(slices.inputs));
  CANVAS_SLICE.install(copy.slices.canvas, CANVAS_SLICE.capture(slices.canvas));
  COLOR_RULES_SLICE.install(copy.slices.colorRules, COLOR_RULES_SLICE.capture(slices.colorRules));
  PALETTE_SLICE.install(copy.slices.palette, PALETTE_SLICE.capture(slices.palette));
  ANNOTATION_SETS_SLICE.install(copy.slices.annotationSets, ANNOTATION_SETS_SLICE.capture(slices.annotationSets));
  GROUP_NAMES_SLICE.install(copy.slices.groupNames, GROUP_NAMES_SLICE.capture(slices.groupNames));
  FEATURE_EDITS_SLICE.install(copy.slices.featureEdits, FEATURE_EDITS_SLICE.capture(slices.featureEdits));
  LABEL_TABLES_SLICE.install(copy.slices.labelTables, LABEL_TABLES_SLICE.capture(slices.labelTables));
  return copy;
};

/**
 * The Circular form fields that name a record of the drawing's files, at
 * their defaults: the record selector, the crop, the reverse, and the record
 * label and subtitle. A style copy leaves them at the new drawing's
 * (D-15-182), and a source replacement that retires the record presentation
 * (D-32, app/circular-record-controls.js) writes these values.
 * @typedef {{ circular_record_selector: string, circular_region_start: number | null,
 *   circular_region_end: number | null, circular_reverse: boolean, circular_windows: readonly LinearSeqWindow[],
 *   circular_record_label: string, circular_record_subtitle: string }} CircularRecordForm
 */
/** @type {Readonly<CircularRecordForm>} */
export const CIRCULAR_RECORD_FORM_DEFAULTS = Object.freeze((({
  circular_record_selector, circular_region_start, circular_region_end, circular_reverse, circular_windows,
  circular_record_label, circular_record_subtitle
}) => ({
  circular_record_selector, circular_region_start, circular_region_end, circular_reverse,
  circular_windows: Object.freeze(circular_windows), circular_record_label, circular_record_subtitle
}))(createDefaultForm()));
// The registry rows that name records of the drawing's files (R17-4, D-15-182):
// the Circular record form fields, the OFF records, the Multi-Record Canvas
// rows, and the per-record display drafts. The registry has no column for
// this, so the list is here.
/** @type {readonly string[]} */
const RECORD_BOUND_ROWS = Object.freeze([
  ...Object.keys(CIRCULAR_RECORD_FORM_DEFAULTS).map((field) => `config.form.${field}`),
  // The grid or batch crops of the drawing's records (PD-OI-044 scenario revision 5).
  'config.form.circular_record_ranges', 'config.form.circular_range_fields_record',
  'config.adv.multi_record_positions', 'config.recordsOff', 'config.recordDisplayDrafts'
]);
// The registry rows a style copy leaves out (PD-OI-090 〔作成〕(3), R17-4):
// files (the card files and the comparison plans, which name their files),
// annotation sets, Feature placements, group names, the per-feature edits and
// label bulk edits, the Legend edits and per-feature paint (`editorState`),
// the Features-list record of a Result, and the record-bound rows.
/** @type {ReadonlySet<string>} */
const NOT_STYLE_ROWS = new Set([
  'config.fileImports', 'config.annotationSets', 'config.featurePlacementOverrides', 'config.webEdits',
  'config.linearComparisonPlan', 'config.importedComparisonResolution', 'config.circularConservation',
  'features.featureOverrides', 'features.featureColorOverrides', 'features.labelOverrideRows',
  'features.labelTextBulkOverrides', 'ui.selectedFeatureRecordIdx', ...RECORD_BOUND_ROWS
]);
/**
 * Whether a style copy from a drawing of `from` into one of `to` copies
 * `row` (PD-OI-090 〔作成〕(3), D-15-182). Within one mode: every style row of
 * that mode. Across modes, by the registry's `migrate` rule (the one Python's
 * mode split follows): only a row both modes share and that is not a
 * `profile` row; a `profile` row and a row only `to` has keep `to`'s new
 * drawing defaults.
 * @param {import('./mode-scoped-migration.js').ModeScopedRow} row
 * @param {'circular' | 'linear'} from
 * @param {'circular' | 'linear'} to
 */
const styleCopiesRow = (row, from, to) => !NOT_STYLE_ROWS.has(`${row.domain}.${row.path}`) && (from === to
  ? row.modes === 'both' || row.modes === to
  : row.modes === 'both' && row.migrate !== 'profile');
/**
 * A style copy binds no Depth file (R17-4, D-15-185). A series label taken
 * from one of `source`'s Depth files of that series becomes the default series
 * name; a typed label and the rest of each series stay, and the Depth rows
 * follow the labels. Show Depth follows the copy's Depth sources (none) by the
 * Depth source change rule.
 * @param {Record<string, unknown>} config The style's `config` part, changed in place.
 * @param {DrawingState} source
 */
const leaveDepthSourcesBehind = (config, source) => {
  const rows = source.mode === 'linear'
    ? source.linearSeqs.map((seq) => depthFileSlotsFromValue(seq.depth))
    : normalizeRecordMajorDepthFileRows(source.files.c_depth);
  const { adv, form } = config;
  if (isPlainObject(adv) && Array.isArray(adv.depth_tracks)) {
    const depthTracks = adv.depth_tracks;
    depthTracks.forEach((track, index) => {
      if (isPlainObject(track) && isDepthSeriesAutoLabel(track.label, index, rows.map((row) => row[index]))) track.label = '';
    });
    [adv.circular_track_slots, adv.linear_track_slots].forEach((slots) => {
      if (Array.isArray(slots)) syncDepthSlotLabels({ slots, depthTracks });
    });
  }
  const show = shownAfterSourceChange({
    wasSourced: rows.some((row) => row.some(Boolean)), isSourced: false, inShownDrawing: false, change: DEPTH_FILES_CHANGE
  });
  if (isPlainObject(form) && show !== null) form.show_depth = show;
};
/**
 * A style copy's settings for a drawing of `mode` (PD-OI-090 〔作成〕(3)):
 * `source`'s Save slice (`buildModeSliceData`; its layout preferences of
 * `mode`) with only the registry rows `styleCopiesRow` copies, and the five
 * card tables with only the user's rows (`userTableRows`).
 * @param {DrawingState} source
 * @param {'circular' | 'linear'} mode
 * @param {Readonly<Record<string, string>>} paletteColors The colors of `source`'s palette.
 * @returns {Record<string, Record<string, unknown>>} A slice `applyModeSliceData` installs.
 */
const drawingStyleOf = (source, mode, paletteColors) => {
  const saved = buildModeSliceData(source, mode);
  /** @type {Record<string, unknown>} */
  const config = { ...saved.config, ...userTableRows(saved.config, paletteColors) };
  /** @type {Record<string, unknown>} */
  const from = { config, features: saved.features, ui: saved.ui };
  /** @type {Record<string, Record<string, unknown>>} */
  const style = { config: {}, features: {}, ui: {} };
  MODE_SCOPED_ROWS.forEach((row) => {
    if (!styleCopiesRow(row, source.mode, mode)) return;
    const [head, nested] = row.domain.split('.');
    if (!Object.hasOwn(style, head) || (nested && head !== 'config')) return;
    const fromContainer = /** @type {Record<string, unknown>} */ (from[head]);
    const container = nested ? fromContainer[nested] : fromContainer;
    if (!isPlainObject(container) || !Object.hasOwn(container, row.path)) return;
    const target = nested ? /** @type {Record<string, unknown>} */ (style.config[nested] ??= {}) : style[head];
    target[row.path] = cloneJsonData(container[row.path]);
  });
  leaveDepthSourcesBehind(style.config, source);
  return style;
};

/**
 * Installs a style copy of `source` (`drawingStyleOf`) into `drawing`, a new
 * drawing at its mode's defaults, as Load installs a drawing's slice.
 * @param {DrawingState} drawing
 * @param {DrawingState} source
 * @param {Readonly<Record<string, string>>} paletteColors The colors of `source`'s palette.
 * @returns {DrawingState} `drawing`
 */
export const applyDrawingStyle = (drawing, source, paletteColors) => {
  const style = drawingStyleOf(source, drawing.mode, paletteColors);
  applyModeSliceData(drawing, drawing.mode, { ...style, editorState: normalizeEditorStateData() });
  return drawing;
};

/**
 * The legacy configuration Load's commit (D-15-112): a copy of the shown
 * drawing under its own ID (`duplicateDrawingState`) replaces it in the store,
 * so the configuration applies to the copy and the rollback puts the drawing
 * back unchanged (`restoreSessionImportSnapshot`). The CLI options, Preview
 * search, record binding and Sequence search sets follow the drawing to its
 * copy, through the rollback port's one reaction (`followDrawingCopy`). Work
 * in flight for the drawing (pending live settings, discoveries, `redrawOwed`)
 * stays with it, as on dev.
 * @param {DrawingState} drawing The shown drawing.
 * @param {SessionImportRollbackState} rollbackState
 * @returns {DrawingState} The copy, shown.
 */
const commitDrawingCopy = (drawing, rollbackState) => {
  const copy = duplicateDrawingState(drawing, drawing.id);
  rollbackState.followDrawingCopy(drawing, copy);
  state.replaceDrawings(state.drawingList().map((each) => (each.id === drawing.id ? copy : each)), state.drawingTabs.value);
  return installShownDrawing(drawing.id);
};

// Every one-per-Session value returns to a new Session's before a Load
// installs its own, and before its rollback restores the previous ones. The
// drawings are not touched: a Load commits new drawing states
// (`commitLoadedDrawings`), and its rollback puts the previous ones back.
const resetSessionProject = () => {
  previewRuntimePorts.clearActiveRuntime();
  setCommittedCanonicalSession(null, NO_CONSERVATION_PAIRS);
  loadedTrackSettings = null;
  activeSessionResourceTable = null;
  resetProject(state);
  resetLayoutState(state);
  resetRightDrawerState(state);
  state.sessionTitle.value = '';
  state.errorLog.value = null;
  state.results.value = [];
  state.failedGeneratePreservedResult.value = false;
  state.selectedResultIndex.value = 0;
  state.resultPanelTab.value = 'preview';
  state.lastRunInfo.value = null;
  state.trackSlotResolvedGeometry.value = null;
  state.annotationWarnings.value = [];
  state.featureIdentityNotices.value = [];
  state.featureEditRemovalCount.value = 0;
  state.comparisonWarnings.value = [];
  state.labelFitReports.value = [];
  state.inputSummaries.value = [];
  state.linearReorderNotice.value = '';
  const emptyEvidence = emptyLosatEvidence();
  LOSAT_EVIDENCE_KEYS.forEach((key) => { state[key].value = emptyEvidence[key]; });
  state.orthogroups.value = [];
  state.collinearGroups.value = [];
  state.featureOrthogroupIndex.value = new Map();
  state.selectedOrthogroupId.value = '';
  state.selectedOrthogroupAlignmentFeature.value = '';
  state.similarityAlignmentPlan.value = null;
  state.linearRecordTranslations.value = [];
  state.extractedFeatures.value = [];
  if (state.biologicalFeatures) state.biologicalFeatures.value = [];
  state.featureRecordIds.value = [];
  state.selectedFeatureRecordIdx.value = 0;
  state.generatedLegendPosition.value = 'left';
  state.generatedMultiRecordCanvas.value = false;
  state.generatedCircularPlotTitlePosition.value = 'none';
};

/**
 * The preview zoom and pan as a Session's `ui` holds them.
 * @typedef {{ zoom: number, canvasPan: { x: number, y: number } }} PersistedPreviewViewport
 */
// The view to save is not always the shown one: Review alignment shows the figure fitted and
// the pan/zoom owner holds the view from before it. The composition root registers that owner's
// reader of the held view; the Session writer and the UI capture with navigation save the held
// view while there is one, and the shown view otherwise.
/** @type {(() => PersistedPreviewViewport | null) | null} */
let heldPreviewViewportReader = null;
/** @param {(() => PersistedPreviewViewport | null) | null} reader */
export const setHeldPreviewViewportReader = (reader) => { heldPreviewViewportReader = reader; };
/** @returns {PersistedPreviewViewport} */
const previewViewportToPersist = () => {
  const { zoom, canvasPan } = heldPreviewViewportReader?.() ?? { zoom: state.zoom.value, canvasPan: state.canvasPan };
  return { zoom, canvasPan: { x: canvasPan.x, y: canvasPan.y } };
};

// The `ui` values no drawing owns (the Session's, the shown Result's): the
// project part of `buildUiStateData`, which the Load rollback restores.
const buildProjectUiData = () => ({
  title: String(state.sessionTitle.value || ''),
  mode: state.mode.value,
  selectedResultIndex: state.selectedResultIndex.value,
  generatedLegendPosition: state.generatedLegendPosition.value,
  generatedDrawingId: state.generatedDrawingId.value,
  generatedMultiRecordCanvas: Boolean(state.generatedMultiRecordCanvas.value),
  generatedCircularPlotTitlePosition: normalizeCircularPlotTitlePosition(
    state.generatedCircularPlotTitlePosition.value
  ),
  featurePanelTab: state.featurePanelTab.value,
  downloadDpi: state.downloadDpi.value,
  autoLabelReflow: Boolean(state.autoLabelReflowEnabled.value),
  paletteInstantPreviewEnabled: Boolean(state.paletteInstantPreviewEnabled.value),
  // App-level settings (History and the Load rollback restore them with the UI).
  // The Rich Feature Popup is a UI preference outside History (D-03): the
  // Session and the Load rollback save it on their own.
  losatExecution: buildLosatExecutionData(),
  appliedPaletteName: state.appliedPaletteName.value,
  appliedPaletteColors: cloneColors(state.appliedPaletteColors.value),
  legendCurrentOffset: { ...state.legendCurrentOffset },
  diagramOffset: { ...state.diagramOffset },
  lengthBarUserOffset: { ...state.lengthBarUserOffset },
  plotTitleUserOffset: { ...state.plotTitleUserOffset }
});

// The project part and the drawing's part, in the order a Session writes them.
/** @param {DrawingState} drawing */
export const buildUiStateData = (drawing, { includePreviewNavigation = true } = {}) => {
  const {
    title, mode, selectedResultIndex, generatedLegendPosition, generatedDrawingId, generatedMultiRecordCanvas,
    generatedCircularPlotTitlePosition, featurePanelTab, downloadDpi, autoLabelReflow, paletteInstantPreviewEnabled,
    losatExecution, appliedPaletteName, appliedPaletteColors, legendCurrentOffset, diagramOffset, lengthBarUserOffset,
    plotTitleUserOffset
  } = buildProjectUiData();
  const ui = {
    title,
    mode,
    canvasPadding: CANVAS_SLICE.capture(drawing.slices.canvas).canvasPadding,
    selectedResultIndex,
    generatedLegendPosition,
    generatedDrawingId,
    generatedMultiRecordCanvas,
    generatedCircularPlotTitlePosition,
    layoutPreferences: cloneJsonData(drawing.layoutPreferences),
    featurePanelTab,
    losatProgram: drawing.losatProgram.value,
    downloadDpi,
    autoLabelReflow,
    linearTypographyLinked: Boolean(drawing.linearTypographyLinked.value),
    paletteInstantPreviewEnabled,
    losatExecution,
    appliedPaletteName,
    appliedPaletteColors,
    ...queuedPaletteData(drawing.slices.palette),
    legendCurrentOffset,
    diagramOffset,
    lengthBarUserOffset,
    plotTitleUserOffset
  };

  if (includePreviewNavigation) Object.assign(ui, previewViewportToPersist());

  return ui;
};

// The Session-level values of `buildUiStateData`, which no drawing owns; each
// one present is written (History's project stream restores them, R15-23).
/** @param {SavedUiFields} ui */
export const applySessionUiData = (ui) => {
  if (typeof ui.title === 'string') state.sessionTitle.value = ui.title;
  if (ui.downloadDpi) state.downloadDpi.value = ui.downloadDpi;
  if (Object.hasOwn(ui, 'autoLabelReflow')) state.autoLabelReflowEnabled.value = Boolean(ui.autoLabelReflow);
  if (Object.hasOwn(ui, 'paletteInstantPreviewEnabled')) state.paletteInstantPreviewEnabled.value = Boolean(ui.paletteInstantPreviewEnabled);
  // The cast: a plain object, and every field of the type is an optional unknown.
  if (isPlainObject(ui.losatExecution)) applyLosatExecutionData(/** @type {SessionLosatExecution} */ (ui.losatExecution));
  if (ui.featurePanelTab === 'labels' || ui.featurePanelTab === 'colors') {
    state.featurePanelTab.value = ui.featurePanelTab;
  }
};

// `mode` is not restored here: History restores run the mode transition
// first, and Session rollback sets it with the restored document.
/**
 * @param {DrawingState} drawing
 * @param {SavedUiFields} [ui] What `buildUiStateData` wrote (History, the Load rollback).
 * @param {{ restorePreviewNavigation?: boolean, artifact?: boolean }} [options] `artifact: false`: the
 *   drawing is not shown, so its artifact slot values (the applied palette) are its slot's, not the displayed
 *   artifact's; History writes them there (OV-1168).
 */
export const applyUiStateData = (drawing, ui = {}, { restorePreviewNavigation = true, artifact = true } = {}) => {
  applySessionUiData(ui);
  if (ui.losatProgram) {
    const program = String(ui.losatProgram);
    SETTINGS_SLICE.install(drawing.slices.settings, { losatProgram: ['blastn', 'tblastx', 'blastp'].includes(program) ? program : 'blastn' });
  }
  reconcileImportedLinearTypographyLink({
    adv: drawing.adv,
    linked: drawing.linearTypographyLinked,
    ui
  });

  applyShownResultUiData(ui, { restorePreviewNavigation });
  if (artifact) restoreAppliedPaletteFromSession(drawing, ui);
  restorePendingPaletteFromSession(drawing, ui);
  restoreLayoutPreferences(drawing, ui);
  if (ui.canvasPadding) CANVAS_SLICE.install(drawing.slices.canvas, { canvasPadding: readCanvasPadding(ui.canvasPadding).value });
};

// The shown Result's `ui` values, which no drawing owns: its generated
// layout, the composition offsets, and the preview navigation.
/**
 * @param {SavedUiFields} ui
 * @param {{ restorePreviewNavigation?: boolean }} [options]
 */
const applyShownResultUiData = (ui, { restorePreviewNavigation = true } = {}) => {
  if (ui.generatedDrawingId) state.generatedDrawingId.value = ui.generatedDrawingId;
  if (ui.generatedLegendPosition) {
    state.generatedLegendPosition.value = legendPositionOrDefault(
      ui.generatedLegendPosition, state.drawingOf(state.generatedDrawingId.value).mode
    );
  }
  if (Object.prototype.hasOwnProperty.call(ui, 'generatedMultiRecordCanvas')) {
    state.generatedMultiRecordCanvas.value = Boolean(ui.generatedMultiRecordCanvas);
  }
  if (ui.generatedCircularPlotTitlePosition || ui.circularPlotTitlePosition) {
    state.generatedCircularPlotTitlePosition.value = hasStoredLayoutValue(ui.generatedCircularPlotTitlePosition)
      ? normalizeCircularPlotTitlePosition(ui.generatedCircularPlotTitlePosition)
      : normalizeCircularPlotTitlePosition(ui.circularPlotTitlePosition);
  }
  if (ui.legendCurrentOffset) {
    state.legendCurrentOffset.x = Number(ui.legendCurrentOffset.x) || 0;
    state.legendCurrentOffset.y = Number(ui.legendCurrentOffset.y) || 0;
  }
  if (ui.diagramOffset) {
    state.diagramOffset.x = Number(ui.diagramOffset.x) || 0;
    state.diagramOffset.y = Number(ui.diagramOffset.y) || 0;
  }
  if (ui.lengthBarUserOffset) {
    state.lengthBarUserOffset.x = Number(ui.lengthBarUserOffset.x) || 0;
    state.lengthBarUserOffset.y = Number(ui.lengthBarUserOffset.y) || 0;
  }
  if (ui.plotTitleUserOffset) {
    state.plotTitleUserOffset.x = Number(ui.plotTitleUserOffset.x) || 0;
    state.plotTitleUserOffset.y = Number(ui.plotTitleUserOffset.y) || 0;
  }
  if (restorePreviewNavigation) {
    if (ui.canvasPan) {
      state.canvasPan.x = Number(ui.canvasPan.x) || 0;
      state.canvasPan.y = Number(ui.canvasPan.y) || 0;
    }
    if (typeof ui.zoom === 'number') state.zoom.value = ui.zoom;
  }

};

/**
 * @param {unknown} [resultsData] Results: committed ones, or imported name/content pairs.
 * @param {{ selectedResultIndex?: unknown }} [ui]
 */
export const applyResultsData = (resultsData = [], ui = {}) => {
  state.failedGeneratePreservedResult.value = false;
  if (Array.isArray(resultsData)) {
    const logicalResults = resultsData.every(isCommittedSvgResult)
      ? resultsData
      : normalizeLogicalResults(resultsData.map((res, idx) => (
          isCommittedSvgResult(res)
            ? res
            : { name: res?.name || `Result ${idx + 1}`, content: res?.content || '' }
        )));
    const committedCount = logicalResults.filter(isCommittedSvgResult).length;
    if (committedCount !== 0 && committedCount !== logicalResults.length) {
      throw new Error('Committed and imported SVG Results cannot be mixed.');
    }
    // Results restored without their committed metadata (a History
    // checkpoint) carry the feature types of the committed request (R13).
    state.results.value = committedCount === logicalResults.length
      ? logicalResults
      : admitLegacyImportedResults(createLegacyImportResultSource(logicalResults), {
          selectedFeatureTypes: committedCanonicalSession?.renderRequest?.diagramOptions?.selectedFeaturesSet,
          // A History checkpoint's Results the display showed already, or the stored figure, which Load admits
          // again as the committed set with the display's checks.
          displayChecks: null
        });
  } else {
    state.results.value = [];
  }

  const resultCount = state.results.value.length;
  if (resultCount > 0) {
    const stored = ui.selectedResultIndex;
    // `typeof` adds nothing to `Number.isInteger`; it narrows `stored`.
    const desiredIndex = typeof stored === 'number' && Number.isInteger(stored) && stored >= 0 ? stored : 0;
    state.selectedResultIndex.value = Math.min(desiredIndex, resultCount - 1);
  } else {
    state.selectedResultIndex.value = 0;
  }
};

// The catalog features and groups are read from their raw arrays: the copy
// (Session, History checkpoint, import rollback) holds the same values, without
// a reactive read of each of their 10k-40k nested properties.
/** @param {DrawingState} drawing */
export const buildFeatureStateData = (drawing) => ({
  ...featureArtifactData(),
  selectedFeatureRecordIdx: state.selectedFeatureRecordIdx.value,
  ...drawingFeatureData(drawing)
});

// The shown Result's catalog features as `applyFeatureArtifactData` reads
// them: the project part of `buildFeatureStateData`.
const featureArtifactData = () => ({
  extractedFeatures: sanitizeExtractedFeaturesForSession(toRaw(state.extractedFeatures.value)),
  biologicalFeatures: sanitizeExtractedFeaturesForSession(toRaw(state.biologicalFeatures?.value)),
  featureRecordIds: cloneJsonData(state.featureRecordIds.value)
});

// A drawing's per-feature edits as `applyDrawingFeatureData` reads them: the
// drawing's part of `buildFeatureStateData`.
/** @param {DrawingState} drawing */
const drawingFeatureData = (drawing) => ({
  featureColorOverrides: captureFeatureFills(drawing.slices.paint),
  featureVisibilityManualRules: normalizeFeatureVisibilityRulesForSession(VISIBILITY_RULES_SLICE.capture(drawing.slices.visibilityRules).featureVisibilityManualRules),
  featureOverrides: featureOverridesForState(FEATURE_EDITS_SLICE.capture(drawing.slices.featureEdits).featureOverrides),
  ...labelTextEditsData(drawing.slices.labelTables)
});

// The catalog features of the shown Result (artifact values).
/** @import { ExtractedFeature } from './feature-metadata-extraction.js' */
/** @param {SavedFeatureFields} [features] */
const applyFeatureArtifactData = (features = {}) => {
  // The casts: `Array.isArray` proves an array, not its elements. The feature rows are those the catalog admission,
  // the feature recovery or a History snapshot wrote from the state's own rows.
  state.extractedFeatures.value = Array.isArray(features.extractedFeatures)
    ? /** @type {ExtractedFeature[]} */ (features.extractedFeatures)
    : [];
  if (state.biologicalFeatures) {
    state.biologicalFeatures.value = Array.isArray(features.biologicalFeatures)
      ? /** @type {ExtractedFeature[]} */ (features.biologicalFeatures)
      : [];
  }
  state.featureRecordIds.value = Array.isArray(features.featureRecordIds)
    ? /** @type {unknown[]} */ (features.featureRecordIds)
    : [];
};

/**
 * @param {DrawingState} drawing
 * @param {SavedFeatureFields} [features]
 */
export const applyFeatureStateData = (drawing, features = {}) => {
  applyFeatureArtifactData(features);
  state.selectedFeatureRecordIdx.value = typeof features.selectedFeatureRecordIdx === 'number'
    && Number.isInteger(features.selectedFeatureRecordIdx)
    ? features.selectedFeatureRecordIdx
    : 0;
  applyDrawingFeatureData(drawing, features);
};

// A drawing's per-feature edits as saved (a Session 46 slice's `features`, a
// flat draft's, or a History checkpoint's).
/**
 * @param {DrawingState} drawing
 * @param {SavedFeatureFields} [features]
 */
const applyDrawingFeatureData = (drawing, features = {}) => {
  // The readers Load lists what they cannot restore with (`sliceFieldRepairs`).
  PAINT_SLICE.install(drawing.slices.paint, {
    // The edits the reader kept hold a color (`readCommittedPaint`): feature fills.
    featureColorOverrides: /** @type {Record<string, FeatureFill>} */ (readFeatureColorEdits(features.featureColorOverrides).value)
  });
  VISIBILITY_RULES_SLICE.install(drawing.slices.visibilityRules, {
    featureVisibilityManualRules: normalizeFeatureVisibilityRulesForSession(readList(features.featureVisibilityManualRules).value)
  });
  FEATURE_EDITS_SLICE.install(drawing.slices.featureEdits, { featureOverrides: featureOverridesForState(features.featureOverrides) });
  LABEL_TABLES_SLICE.install(drawing.slices.labelTables, {
    // The rows the reader kept are label table rows.
    canonicalLabelOverrideRows: /** @type {StoredLabelOverrideRow[]} */ (readLabelOverrideRows(features.labelOverrideRows).value),
    labelTextBulkOverrides: readStringMap(features.labelTextBulkOverrides).value
  });
};

/** @param {DrawingState} drawing */
export const buildOrthogroupStateData = (drawing) => ({
  ...orthogroupArtifactData(),
  ...buildGroupNamesData(drawing)
});

// The shown Result's groups and selection as `applyOrthogroupArtifactData`
// reads them: the project part of `buildOrthogroupStateData`.
const orthogroupArtifactData = () => ({
  groups: Array.isArray(state.orthogroups.value) ? cloneJsonData(toRaw(state.orthogroups.value)) : [],
  selectedOrthogroupId: String(state.selectedOrthogroupId.value || '')
});

export const buildRunStateData = () => ({
  lastRunInfo: cloneJsonData(state.lastRunInfo.value),
  pairwiseMatchFactors: cloneJsonObject(state.pairwiseMatchFactors.value)
});

/** @param {NonNullable<UnvalidatedFields<'lastRunInfo' | 'pairwiseMatchFactors'>>} [runState] */
export const applyRunStateData = (runState = {}) => {
  state.lastRunInfo.value = runState.lastRunInfo ? cloneJsonData(runState.lastRunInfo) : null;
  // A run state is a capture of `buildRunStateData` (History, a Load's rollback):
  // its factors are the numbers the SVG styles owner wrote, by path key.
  state.pairwiseMatchFactors.value = /** @type {Record<string, number>} */ (cloneJsonObject(runState.pairwiseMatchFactors));
};

// The shown drawing's feature-editor status from its restored features; a Load
// writes it every time (OV-1766), and a legacy recovery plan then overrides it.
const synchronizeRestoredFeatureSummaryStatus = () => {
  const ready = state.extractedFeatures.value.length > 0;
  if (ready) state.featureExtractionPending.value = false;
  state.setFeatureEditorStatus(ready ? 'summary-ready' : 'idle');
};

// The statuses of a feature recovery plan that read the drawn features again.
const RECOVERED_PLAN_STATUSES = new Set(['recovered', 'aligned']);

/**
 * @param {{ status?: string, recoveredFeatureState?: SavedFeatureFields | null,
 *   warning?: string | null, warningParts?: readonly ErrorTextPart[] } | null | undefined} plan
 *   What this reads of a feature recovery plan (`buildSessionFeatureRecoveryPlan`, or the failed plan Load builds:
 *   its warning is a normalized failure, `warningParts`).
 */
const applySessionFeatureRecoveryPlan = (plan) => {
  state.featureExtractionPending.value = false;
  // A plan's warning is a marked text (`msg`), one part, or the parts of a normalized failure; the Editor header's
  // title words them where it shows (OV-3676).
  const warning = plan?.warningParts ?? (plan?.warning ? [{ text: plan.warning }] : null);

  if (plan?.status && RECOVERED_PLAN_STATUSES.has(plan.status)) {
    // The plan read the drawn features again; the fills and strokes it moved
    // onto them are the opened drawing's install's (`withRecoveredPaint`,
    // OV-2000), with the drawing's other edits and its Legend.
    if (plan.recoveredFeatureState) applyFeatureArtifactData(plan.recoveredFeatureState);
    state.setFeatureEditorStatus('summary-ready', warning);
    return;
  }

  if (plan?.status === 'unrecoverable' || plan?.status === 'failed') {
    state.setFeatureEditorStatus('failed', warning
      || [{ text: msg('Feature metadata recovery failed. The SVG preview remains available.') }]);
    return;
  }

  synchronizeRestoredFeatureSummaryStatus();
};

// E1: one drawing's generated artifact as Save reads it: the installed
// artifact of the shown drawing, or the slot of a drawing not shown, which
// the composition root keeps. `mode` is the artifact's diagram mode.
/**
 * @typedef {Readonly<Record<string, any>> & {
 *   legend: Readonly<ShownSetLegend>,
 *   mode: 'circular' | 'linear',
 *   committedCanonicalSession: any,
 *   activeSessionResourceTable: any,
 *   conservationPairs: ConservationPairs
 * }} SessionArtifactView
 */
/**
 * The shown drawing's artifact (its Result and committed request are in `state`).
 * @param {DrawingState} drawing The shown drawing.
 * @returns {SessionArtifactView}
 */
const displayedArtifactView = (drawing) => Object.freeze({
  ...Object.fromEntries(ARTIFACT_SLOT_KEYS.map((key) => [key, state[key].value])),
  // The displayed Result's edits are written into its text when Save reads it (R1).
  results: previewRuntimePorts.currentResults(),
  legend: { originalOrder: state.originalLegendOrder.value, originalColors: state.originalLegendColors.value },
  mode: drawing.mode,
  committedCanonicalSession,
  activeSessionResourceTable,
  conservationPairs: committedConservationPairs
});
/**
 * @param {Readonly<ArtifactSlot>} slot
 * @returns {SessionArtifactView}
 */
const stashedArtifactView = (slot) => Object.freeze({
  ...slot.values,
  legend: slot.legend,
  mode: state.drawingOf(slot.drawingId).mode,
  committedCanonicalSession: slot.runtimeState?.canonical?.committedCanonicalSession ?? null,
  activeSessionResourceTable: slot.runtimeState?.canonical?.activeSessionResourceTable ?? null,
  conservationPairs: slot.runtimeState?.canonical?.conservationPairs ?? NO_CONSERVATION_PAIRS
});
/** @param {SessionArtifactView | null} view */
const artifactHasResult = (view) => Array.isArray(view?.results) && view.results.length > 0;
// The artifact Save writes of a drawing: one with a Result or a request it
// writes (committed, or the shown drawing's draft request), as Load keeps one
// (a slot per drawing with a request). The empty slot a drawing switch keeps
// for a drawing without either, and the shown view of one, are none, so a
// Save after Load writes the drawing as the first Save did (PD-OI-090
// 〔Save と Load〕, OV-1902, OV-1904).
/**
 * @param {SessionArtifactView | null} view
 * @param {boolean} [writesDraftRequest] Save writes the drawing's inputs as its draft request.
 * @returns {SessionArtifactView | null}
 */
const savedArtifactOf = (view, writesDraftRequest = false) => (
  artifactHasResult(view) || view?.committedCanonicalSession || writesDraftRequest ? view : null
);
// Save writes every Result (Owner, 2026-10-07): each drawing's artifact, by
// drawing ID, the shown drawing's from `state` and any other's from its kept
// slot; a drawing without either has none.
/**
 * @param {DrawingState} shown
 * @param {readonly Readonly<ArtifactSlot>[]} keptSlots The kept artifacts of the drawings not shown.
 * @returns {ReadonlyMap<DrawingId, SessionArtifactView>}
 */
const sessionArtifactsByDrawing = (shown, keptSlots) => new Map([
  ...keptSlots.filter((slot) => slot.drawingId !== shown.id).map((slot) => /** @type {const} */ ([slot.drawingId, stashedArtifactView(slot)])),
  [shown.id, displayedArtifactView(shown)]
]);
// A Result's content is what Save writes: the displayed view reads its
// Results with their edits written, and a kept artifact's were written when
// it was kept.
/** @param {SessionArtifactView} view */
const serializeArtifactResults = (view) => logicalResultsOf(view.results);
// The artifact's own catalog, generated Legend inventory and colors, stroke
// defaults and alignment Reset receipt; the Legend and stroke edits are its
// mode's drawing's (Session 46 `modes.<m>.editorState`).
/** @param {SessionArtifactView} view */
const buildArtifactEditorState = (view) => {
  return {
    legend: {
      originalOrder: [...view.legend.originalOrder],
      originalColors: cloneStringMap(view.legend.originalColors)
    },
    originalSvgStroke: {
      color: view.originalSvgStroke?.color ?? null,
      width: view.originalSvgStroke?.width ?? null
    },
    alignmentResetReceipt: cloneJsonValue(view.similarityAlignmentResetReceipt, null),
    featureCatalog: admittedFeatureCatalog(view.featureCatalog)
  };
};
// D-25 (PD-OI-079): Results need their admitted catalog; a Result without one
// (a legacy Session) is saved after a Generate in its drawing. The error names
// that drawing when it is not the one shown, and its Generate action runs there.
/**
 * @param {FeatureCatalog | null} featureCatalog The artifact's admitted catalog.
 * @param {FeatureCatalogResult[]} logicalResults
 * @param {DrawingState} saved The drawing whose Results they are.
 * @param {DrawingId} activeDrawingId The shown drawing.
 * @returns {FeatureCatalog | null} The catalog checked against the Results; null without Results.
 */
const admitSavedFeatureCatalog = (featureCatalog, logicalResults, saved, activeDrawingId) => {
  if (logicalResults.length === 0) return null;
  const requiresGenerate = () => sessionSaveRequiresGenerate(
    saved.id === activeDrawingId ? {} : { drawingId: saved.id, diagramMode: saved.mode }
  );
  if (!featureCatalog) throw requiresGenerate();
  try {
    return validateFeatureCatalog(
      featureCatalog,
      logicalResults,
      { adopt: true, mode: saved.mode }
    );
  } catch (error) {
    console.warn('Session feature catalog validation failed.', normalizeUserFacingError(error));
    throw requiresGenerate();
  }
};
// The run metadata as Generate received it, the shape the gbdraw command's
// Session writers store (`gbdraw.api.run_metadata.build_run_metadata`): every
// notice list, and the geometry when a Result has one.
/** @param {SessionArtifactView} view */
const artifactRunMetadata = (view) => ({
  ...(view.trackSlotResolvedGeometry
    ? { trackSlotGeometry: cloneJsonData(view.trackSlotResolvedGeometry) } : {}),
  annotationWarnings: cloneJsonData(view.annotationWarnings),
  featureIdentityNotices: cloneJsonData(view.featureIdentityNotices),
  comparisonWarnings: cloneJsonData(view.comparisonWarnings)
});
/** @param {SessionArtifactView} view */
const artifactCliInvocation = (view) => {
  const invocation = view.lastRunInfo?.invocation;
  return isCliInvocationSessionExportable(invocation) ? cloneJsonData(invocation) : undefined;
};
// The generated layout and palette of an artifact's Results (`ui` fields).
/** @param {SessionArtifactView} view */
const artifactUiState = (view) => ({
  selectedResultIndex: view.selectedResultIndex,
  generatedLegendPosition: view.generatedLegendPosition,
  generatedMultiRecordCanvas: Boolean(view.generatedMultiRecordCanvas),
  generatedCircularPlotTitlePosition: normalizeCircularPlotTitlePosition(
    view.generatedCircularPlotTitlePosition
  ),
  appliedPaletteName: view.appliedPaletteName,
  appliedPaletteColors: cloneColors(view.appliedPaletteColors)
});
// `askChoice`: the root's choice dialog; Save asks with it before a repeated or a large download.
/**
 * @typedef {{
 *   askChoice?: DownloadChoicePort,
 *   drawing: DrawingState,
 *   linearRecordCatalog?: any,
 *   omittedAnnotationRecordKeys?: string[],
 *   planLinearUnits: DraftRequestFacts['planLinearUnits'],
 *   readOfDrawing: DraftRequestFacts['readOfDrawing'],
 *   recordDisplayRows?: { value: readonly RequestRecordDisplayRow[] } | null,
 *   written: readonly SavedSessionDrawing[],
 *   activeDrawingId: DrawingId,
 *   projectUi: Record<string, unknown>,
 *   isCurrent: () => boolean,
 *   legacyArtifacts: ReturnType<typeof buildSessionLegacyArtifacts>
 * }} ExportSessionDocumentOptions
 */
/**
 * One drawing Save writes: the drawing, whether Save writes its inputs as
 * its draft request (the shown drawing's, without a Generate), its slice as
 * Save writes it, its artifact (null: no Result and no request it writes),
 * its view keys (`ui` of its one-drawing view: its input type, the
 * generated layout of its Results, the shown one's viewport), and the records
 * its File cards name as Save captured them with its slice (`SavedNamedRecords`).
 * @typedef {{
 *   drawing: DrawingState,
 *   draftRequest: boolean,
 *   slice: SessionModeSlice & { config: ActiveWebConfig },
 *   artifact: SessionArtifactView | null,
 *   ui: Record<string, unknown>,
 *   namedRecords: SavedNamedRecords | null
 * }} SavedSessionDrawing
 */
/**
 * The records a Circular drawing's File cards name of their files (`recordsNamed`) as Save captures them with the
 * drawing's slice, before any of its awaits: the named records, the drawing's read records, and its cards.
 * @typedef {{ named: NamedCardRecords[], records: CircularListRecord[], inputs: CircularSourceInput<InputFileRef>[] }} SavedNamedRecords
 */

/**
 * How a Save ended: the download was handed off, or the person or a newer
 * operation canceled it.
 * @typedef {{ status: 'saved', blob: Blob, filename: string }
 *   | { status: 'canceled', compressedSize?: number }} SessionSaveResult
 */

/**
 * The raw LOSAT entries Save writes into one Session 51 drawing: those its
 * request's inputs name (DESIGN §1, K-3), so an entry two drawings use is
 * written in both and a drawing without a request names none. By the entry's
 * kind (`losatEntryDrawingKind`, the rule Load reads too): a Linear entry
 * names its pair's rows, which a Linear request names as its records' keys
 * (a window pair's row names two drawn units, each a record key or a window
 * of one, as the drawing's catalog `catalog` names it; OV-2918);
 * a Circular conservation entry's pair (`conservationPairOfEntry`, the owner
 * a one-circle Generate keeps rows by) must be one the drawing's committed
 * request recorded (D-15-124; Save reads no ring file); a Linear entry without record ids (an older Session's)
 * goes to every drawing with a request.
 * Load merges every drawing's entries into the one cache.
 * @param {SessionResourceDrawing['renderRequest']} request The drawing's written request.
 * @param {ConservationPairs} conservationPairs The hash pairs its committed request names (none for a draft request).
 * @param {readonly Record<string, unknown>[]} entries `serializeLosatCache`'s.
 * @param {Parameters<typeof catalogUnitPlaces>[0]} catalog The drawing's feature catalog (none before a Generate).
 * @returns {Record<string, unknown>[]}
 */
const losatEntriesOfDrawing = (request, conservationPairs, entries, catalog) => {
  if (!request) return [];
  const records = new Set(request.mode === 'linear' ? request.records.map(({ recordKey }) => recordKey) : []);
  const places = catalogUnitPlaces(catalog);
  /** @param {string} uid */
  const named = (uid) => records.has(uid) || records.has(places.get(uid)?.recordKey ?? '');
  // A request without sequence rings names no pair, whatever its drawing's file held.
  const readsRings = request.mode === 'circular'
    && (request.diagramOptions.conservationFastaFiles ?? []).some((files) => files.length > 0);
  return entries.filter((entry) => {
    const { queryUid, subjectUid } = entry;
    if (losatEntryDrawingKind(entry) === 'circular') {
      return readsRings && conservationPairs.has(conservationPairOfEntry(entry) ?? '');
    }
    return typeof queryUid === 'string' && typeof subjectUid === 'string' ? named(queryUid) && named(subjectUid) : true;
  });
};

/**
 * Writes a checked Session document as its Session file and hands it to the
 * browser, after the large-download confirm. A handed-off file's temporary
 * copies stay until the page closes: the browser may still read the download,
 * and a page cannot see when a download ends, so a later Save never deletes
 * them. Equal entries share one copy (`keepSaveData`), so saving the same
 * inputs again adds no storage. A Save that hands off no file gives its
 * copies back at once.
 * @param {Record<string, unknown> & { resources: Readonly<Record<string, RawSessionResourceDescriptor>> }} document
 * @param {string} sessionFilename
 * @param {{ askChoice: DownloadChoicePort, isCurrent: () => boolean }} ports
 * @returns {Promise<SessionSaveResult>}
 */
const downloadSessionFile = async (document, sessionFilename, { askChoice, isCurrent }) => {
  recordSessionLifecycleEvent('session-save-compression-start');
  const sessionFile = await writeSessionDocumentFile(document);
  const compressed = sessionFile.blob;
  recordSessionLifecycleEvent('session-save-compression-end', {
    compressedSize: compressed.size
  });
  if (!isCurrent()) {
    sessionFile.release();
    return { status: 'canceled' };
  }
  const largeMegabytes = largeSessionDownloadMegabytes(compressed);
  if (largeMegabytes !== null && !await askBeforeLargeDownload(askChoice, {
    title: t('Download a large Session?'),
    description: t('The Session file is {size} MB.', { size: numberText(largeMegabytes, 1) })
  })) {
    recordSessionLifecycleEvent('session-save-download-canceled', {
      reason: 'large-download',
      compressedSize: compressed.size
    });
    sessionFile.release();
    return { status: 'canceled', compressedSize: compressed.size };
  }
  if (!isCurrent()) {
    sessionFile.release();
    return { status: 'canceled' };
  }
  downloadBlob(compressed, sessionFilename);
  recordSessionLifecycleEvent('session-save-download-handoff-completed', {
    compressedSize: compressed.size
  });
  lastSessionFilename = sessionFilename;
  return { status: 'saved', blob: compressed, filename: sessionFilename };
};

/**
 * @param {string | null | undefined} titleOverride
 * @param {ExportSessionDocumentOptions} options
 * @returns {Promise<SessionSaveResult>}
 */
const exportSessionDocument = async (
  titleOverride = null,
  {
    askChoice = async () => 'cancel',
    drawing, linearRecordCatalog = null, omittedAnnotationRecordKeys = [], recordDisplayRows = null, written, planLinearUnits,
    readOfDrawing, activeDrawingId, projectUi, isCurrent, legacyArtifacts
  }
) => {
  const resolvedTitle =
    typeof titleOverride === 'string'
      ? titleOverride.trim()
      : typeof state.sessionTitle?.value === 'string'
        ? state.sessionTitle.value.trim()
        : '';
  const sessionFilename = buildSessionFilename(resolvedTitle);
  if (lastSessionFilename && lastSessionFilename === sessionFilename) {
    const choice = await askChoice({
      title: t('Download the Session again?'),
      description: t('"{file}" was already downloaded. Your browser may replace that file or save this one under a new name.', { file: sessionFilename }),
      actions: [{ id: 'download', label: t('Download again'), tone: 'primary' }]
    });
    if (choice !== 'download' || !isCurrent()) {
      recordSessionLifecycleEvent('session-save-download-canceled', {
        reason: 'repeat-download'
      });
      return { status: 'canceled' };
    }
  }

  recordSessionLifecycleEvent('session-save-projection-start');
  // Each drawing's Results, catalog and committed request; its slice's
  // unmanaged overrides are checked against its own mode (PD-OI-009, OV-106).
  const parts = [];
  for (const { drawing: saved, slice, artifact, ui, draftRequest, namedRecords } of written) {
    const config = slice.config;
    if (namedRecords) await placeSavedNamedRecords(config, namedRecords);
    Object.assign(config.adv, normalizedArrowGeometryState(config.adv));
    config.unmanagedConfigOverrides = await validateUnmanagedConfigOverrides({
      mode: saved.mode,
      configOverrides: config.unmanagedConfigOverrides,
      source: 'draft'
    });
    const results = artifact ? serializeArtifactResults(artifact) : [];
    const editorState = artifact ? buildArtifactEditorState(artifact) : null;
    if (editorState) editorState.featureCatalog = admitSavedFeatureCatalog(editorState.featureCatalog, results, saved, activeDrawingId);
    let committed = !artifact?.committedCanonicalSession ? null
      : isAdoptedCanonicalSession(artifact.committedCanonicalSession)
        ? artifact.committedCanonicalSession
        : cloneCanonicalSession(artifact.committedCanonicalSession);
    if (committed && artifact) {
      try {
        const adoptedCommitted = isAdoptedCanonicalSession(committed);
        // Save writes the drawing's bindings itself; the request is checked without the ones it holds.
        const { bindings: _heldBindings, ...requestWebFiles } = committed.webFiles ?? {};
        projectCanonicalSessionRequest({
          ...committed,
          webFiles: requestWebFiles,
          sessionResourceTable: adoptedCommitted ? artifact.activeSessionResourceTable : null,
          deferResourceContent: adoptedCommitted,
          adoptCanonicalPayloads: adoptedCommitted
        });
        validateCurrentWriterActiveConfig({ mode: saved.mode, storedConfig: config });
      } catch (error) {
        console.warn('Session active configuration validation failed.', normalizeUserFacingError(error));
        throw recognizedCauseOr(error, diagnosticError('INPUT_INVALID', { field: 'config', reason: 'FIELDS' }));
      }
    }
    if (!committed && results.length) throw sessionSaveRequiresGenerate({ drawingId: saved.id, diagramMode: saved.mode });
    // The shown drawing's inputs without a Generate are saved as its draft
    // request (`exportSession` decides it once).
    if (!committed && draftRequest) {
      committed = (await projectDraftRequest(state, saved, {
        linearRecordCatalog, recordDisplayRows: recordDisplayRows?.value || [], omittedAnnotationRecordKeys, planLinearUnits,
        readOfDrawing
      })).envelope;
    }
    // The pairs belong to the committed request; a draft request names none (D-15-124).
    const conservationPairs = artifact?.committedCanonicalSession ? artifact.conservationPairs : NO_CONSERVATION_PAIRS;
    parts.push({ saved, slice, artifact, ui, results, editorState, committed, conservationPairs });
  }
  const built = await buildSessionDrawingResources(state, parts.map(({ saved, committed }) => ({ drawing: saved, committed })), resourceIdOwnedBy);
  for (const [index, { editorState }] of parts.entries()) {
    if (!editorState) continue;
    await validateSimilarityAlignmentResetReceipt(editorState.alignmentResetReceipt, {
      renderRequest: built.written[index].renderRequest, resources: built.resources
    });
  }
  // Each drawing writes its own protein identity manifest (D-197): a drawing without an artifact has the empty one.
  const proteinIdentityManifests = parts.map(({ artifact }) => {
    const manifest = artifact ? artifact.proteinIdentityManifest : emptyProteinIdentityManifest();
    if (!adoptedProteinIdentityManifests.has(toRaw(manifest)) && !validateProteinIdentityManifest(manifest)) {
      throw new Error('Save Session requires a valid protein identity manifest.');
    }
    return manifest;
  });
  // The project's original-name hints, from every drawing's request metadata; the Session file holds the inputs' bytes.
  const resourceOriginalNames = Object.assign({}, ...built.written.map(({ webFiles }) => webFiles.resourceOriginalNames ?? {}));
  const createdAt = new Date().toISOString();
  // Each drawing as its one-drawing view; `sessionDocumentOfViews` places its
  // fields in the Session 51 layout (DESIGN §1, §4.4).
  const sessionData = sessionDocumentOfViews(parts.map(({ saved, slice, artifact, ui, results, editorState, committed, conservationPairs }, index) => {
    const cliInvocation = artifact ? artifactCliInvocation(artifact) : undefined;
    const shown = saved.id === drawing.id;
    return {
      id: saved.id,
      name: state.drawingTabOf(saved.id).name,
      view: {
        format: 'gbdraw-session',
        version: SESSION_DRAWINGS_LAYOUT.version,
        createdAt,
        title: resolvedTitle || undefined,
        ...(legacyArtifacts ? { legacyArtifacts } : {}),
        ui: { ...projectUi, ...ui },
        renderRequest: built.written[index].renderRequest,
        resources: built.resources,
        webFiles: {
          ...built.written[index].webFiles,
          ...(Object.keys(resourceOriginalNames).length ? { resourceOriginalNames } : {})
        },
        results,
        ...(committed && artifact ? { runMetadata: artifactRunMetadata(artifact) } : {}),
        // A drawing not generated yet has no catalog: `null`, as Python reads every
        // drawing (`_validate_current_feature_catalog_authority`, DESIGN §1; OV-1813).
        editorState: editorState ?? { featureCatalog: null },
        // The shown drawing's selected Similarity group: transient UI that a
        // drawing switch clears (`resetModeTransientUi`), so no other drawing
        // holds one. The group names are each drawing's draft's (`config.webEdits`).
        // A drawing's alignment is its request's typed `similarityAlignment`
        // (`buildLayout`, as Generate writes it); a legacy target beside it is
        // not written, since Python reads none in a Session 44+ (D-15-149; OV-2047).
        ...(shown ? {
          orthogroupState: { selectedOrthogroupId: String(state.selectedOrthogroupId.value || '') }
        } : {}),
        modes: { [saved.mode]: slice },
        ...(preservedCliOptions.has(state.drawingOf(saved.id)) ? { cliOptions: cloneJsonData(preservedCliOptions.get(state.drawingOf(saved.id))) } : {}),
        losatCache: { entries: artifact ? savedLosatEntriesOf(artifact, {
          request: built.written[index].renderRequest, conservationPairs, catalog: editorState?.featureCatalog ?? null,
          manifest: proteinIdentityManifests[index]
        }) : [] },
        losatDerivedCache: { entries: [] },
        proteinIdentityManifest: keptProteinIdentityManifest(proteinIdentityManifests[index]),
        ...(cliInvocation ? { cliInvocation } : {})
      }
    };
  }), activeDrawingId);
  try {
    // Each drawing's one-drawing view, through Save's checks.
    sessionData.drawings.forEach((entry) => validateSessionAuthorityInventory(
      /** @type {SessionEnvelope} */ (/** @type {unknown} */ (drawingViewOf(sessionData, entry))), sessionData.version
    ));
  } catch (error) {
    console.error('Session writer validation failed.', normalizeUserFacingError(error));
    throw recognizedCauseOr(error, diagnosticError('INPUT_INVALID', { field: 'schema' }));
  }

  recordSessionLifecycleEvent('session-save-projection-end');
  return downloadSessionFile({ ...sessionData, resources: built.resources }, sessionFilename, { askChoice, isCurrent });
};

/**
 * Asks, before a Session replaces the current one, about the fonts its
 * drawings name (each drawing's `adv.font_family`); false loads nothing.
 * @typedef {(fontFamilies: readonly unknown[]) => Promise<boolean>} SessionFontConfirmation
 */

/**
 * A Result set whose Results Load cannot admit or compose (A20, OV-789):
 * Load reads the file again with that set's Results dropped and listed
 * (`readSessionAuthorityParts`, E-OD16, E-OD17). It never leaves
 * `importSessionDocument`.
 */
class UncomposedResultSet extends Error {
  /** @param {ResultSetPath} at @param {unknown} cause */
  constructor(at, cause) {
    super('RESULT_UNCOMPOSED', { cause });
    this.name = 'UncomposedResultSet';
    this.at = at;
  }
}

// The fields of a Session's `features` that describe its Results' drawn
// features (a catalog's, from Session 40); the others are edits.
const RESULT_FEATURE_METADATA_FIELDS = Object.freeze([
  'extractedFeatures', 'biologicalFeatures', 'featureSelectorSafetyScope', 'featureRecordIds'
]);
/**
 * A Session 27-44 read by Load's readers at the file's own paths, with their
 * rows and Python's, and Python's conversion of the read document.
 * @typedef {{ upgrade: LegacySessionUpgrade, repairs: readonly LoadRepair[], sourceFacts: SourceFacts,
 *   orthogroups: readonly unknown[], featureMetadata: Readonly<Record<string, unknown>>,
 *   layoutRepairs: readonly LoadRepair[], drawnWith: ResultDrawnWith | null, filesAt: 'files' | 'webFiles.bindings' }}
 *   LegacySessionRead `filesAt`: where the file holds its input files, the place every row of them names (OV-4538);
 *   `orthogroups`: the similarity groups of the file's `orthogroupState` (a Session 27-39's,
 *   members by record key), which its set-aside Results draw; `featureMetadata`: the file's feature metadata
 *   of those Results (`RESULT_FEATURE_METADATA_FIELDS` of a Session 27-39's `features`), which Load checks
 *   against them (OV-1958); `layoutRepairs`: the rows of the file's `ui`
 *   layout (`readStoredLayoutUi`), listed where Load lists the drawings' layouts; `drawnWith`: what a Session
 *   27-30's Result was drawn with (OV-1953), else null
 */
/**
 * What a loaded Result set was drawn with, at the paths of the document Load
 * reads them from: its `ui` (the shown mode, the drawn legend and title
 * sides, the user offsets), its request's mode, a Session 27-30's last
 * Generate's mode (`cliInvocation.mode`), and its draft's legend and title
 * sides (`config.form.legend`, `config.adv.plot_title_position`).
 * @typedef {{ ui: Record<string, unknown>, committedMode: unknown, invocationMode: unknown,
 *   legend: unknown, plotTitlePosition: unknown, canonical: boolean }} ResultDrawnWith
 */
/**
 * The mode of a loaded Result and of the shown drawing (OV-677): the
 * Result's is its request's, else a Session 27-30's last Generate's, else
 * `ui.mode`, as the CLI reads it (`session_io.session_mode`); 0.13.0 kept a
 * Result across a mode switch and saved the shown mode in `ui.mode`.
 * Sessions 29 (tag 0.12.0) and 30 (tag 0.13.0) write `cliInvocation` only for
 * a Generate the CLI can replay; without it the Result reads as the shown
 * mode (PD-OI-096). A Session 27-30 saved after a mode switch keeps the shown
 * mode's form; a request's form is its Result's.
 * @param {Pick<ResultDrawnWith, 'ui' | 'committedMode' | 'invocationMode' | 'canonical'>} drawnWith
 * @returns {{ candidateMode: 'circular' | 'linear', generatedMode: 'circular' | 'linear', formIsResultMode: boolean }}
 */
const drawnResultModes = ({ ui, committedMode, invocationMode, canonical }) => {
  /** @type {'circular' | 'linear'} */
  const candidateMode = readSessionUiMode(ui.mode).value === 'linear' ? 'linear' : 'circular';
  /** @type {'circular' | 'linear'} */
  const generatedMode = (committedMode || (invocationMode === 'linear' || invocationMode === 'circular' ? invocationMode : null)
    || ui.mode) === 'linear' ? 'linear' : 'circular';
  return { candidateMode, generatedMode, formIsResultMode: generatedMode === candidateMode || canonical };
};
/**
 * The Results and the view a Session 27-44's stored figure replaced while
 * Python upgrades it (DESIGN 4.3); a Load that does not end ok puts them back.
 * @typedef {{ results: unknown[], selectedResultIndex: number, failedGeneratePreservedResult: boolean,
 *   view: PersistedPreviewViewport }} StoredFigureWithdrawal
 */
/**
 * The pan and zoom owner's port for the stored figure (OV-2703; `storedFigurePreview` of the Load options):
 * `hide` before it mounts, `show` once it is mounted (fitted, as the end of the Load shows its Result), and
 * `restore` shows the view from before it again when the Load withdraws it.
 * @typedef {{ hide(): void, show(options: { fit: boolean }): void, restore(view: PersistedPreviewViewport): void }} StoredFigurePreview
 */
/** @returns {StoredFigureWithdrawal} What the stored figure about to be shown replaces. */
const storedFigureReplacement = () => ({
  results: previewRuntimePorts.currentResults(),
  selectedResultIndex: state.selectedResultIndex.value,
  failedGeneratePreservedResult: state.failedGeneratePreservedResult.value,
  view: { zoom: state.zoom.value, canvasPan: { x: state.canvasPan.x, y: state.canvasPan.y } }
});
/** @param {StoredFigureWithdrawal} withdrawal @param {StoredFigurePreview | undefined} preview */
const withdrawStoredFigure = (withdrawal, preview) => {
  state.skipCaptureBaseConfig.value = true;
  applyResultsData(withdrawal.results, { selectedResultIndex: withdrawal.selectedResultIndex });
  state.failedGeneratePreservedResult.value = withdrawal.failedGeneratePreservedResult;
  preview?.restore(withdrawal.view);
};
/**
 * What a Load that did not end ok gives back: the copies of its Session file
 * container's inputs (`readSessionFileForLoad`), and the stored figure it
 * showed while Python upgraded a Session 27-44.
 * @param {(() => void)[]} loadCopies
 * @param {StoredFigureWithdrawal | null} withdrawal
 * @param {StoredFigurePreview | undefined} preview
 */
const giveBackUnfinishedLoad = (loadCopies, withdrawal, preview) => {
  loadCopies.splice(0).forEach((release) => release());
  if (withdrawal) withdrawStoredFigure(withdrawal, preview);
};
/** @param {string} at @param {string} field The field's place in the file under the part at `at`. */
const pathIn = (at, field) => (at ? `${at}.${field}` : field);
/**
 * How a Load reads its files (`loadFiles`): whether it adopts the payloads a
 * current Session wrote, whether it resolves record inputs (settings only
 * does not), and the list its file rows go to.
 * @typedef {{ adoptCanonicalPayloads: boolean, resolveRecordInputs: boolean, repairs: LoadRepair[],
 *   circularRequest?: boolean, legacyRecordPositions?: boolean }} LoadFilesReading `circularRequest`: the files
 *   are a Circular request's projection; `legacyRecordPositions`: the Session is 50 or older (`applyFiles`), by
 *   the file's own version (Python gives a Session 27-44 as a Session 51).
 */
/**
 * One drawing's restored files (`loadFiles`): its file slots and record rows
 * in a target of its own until the Load installs them.
 * @typedef {ReturnType<typeof loadFiles>} LoadedFiles
 */
/**
 * Restored file slots as a drawing reads them (`applyFiles`), with the
 * Linear record layout it reconciles, in a settings slice of its own
 * until the Load commits it. The layout is read as the drawing reads it
 * (a list of another kind failed the Load).
 * @param {unknown} restored
 * @param {{ linearRecordLayout?: { rows?: unknown } | null, linearComparisonPlan?: unknown, recordsOff?: unknown,
 *   form?: { circular_record_selector?: unknown }, adv?: { multi_record_positions?: unknown } } | null} draftConfig
 *   The drawing's draft config: the record layout and comparison plan its files reconcile, and the record
 *   choices whose kept flat `#N` count over the cards as loaded (OV-2869).
 * @param {string} cInputType @param {string} at Where the files are in the file.
 * @param {LoadFilesReading} reading
 */
const loadFiles = (restored, draftConfig, cInputType, at, {
  adoptCanonicalPayloads, resolveRecordInputs, repairs, circularRequest = false, legacyRecordPositions = false
}) => {
  const layout = SETTINGS_SLICE.create({
    linearRecordRows: readLinearRecordRows(draftConfig?.linearRecordLayout?.rows).value,
    linearComparisonPlan: normalizeLinearComparisonPlan(draftConfig?.linearComparisonPlan)
  });
  const target = {
    // `applyFiles` fills the file slots.
    files: /** @type {Record<string, unknown>} */ ({}), circularRecordList: { value: [] },
    circularRecordDiscovery: {}, linearReorderNotice: { value: '' },
    cInputType: { value: cInputType },
    linearRecordRows: layout.view.linearRecordRows,
    linearComparisonPlan: layout.view.linearComparisonPlan,
    slices: { settings: layout.handle }
  };
  // A Session 51 that a Save wrote before any read keeps the flat `#N` of the Session 46-50 it came from (OV-2869).
  const positions = draftConfig?.adv?.multi_record_positions;
  const choiceKeys = [...(Array.isArray(draftConfig?.recordsOff) ? draftConfig.recordsOff : []), draftConfig?.form?.circular_record_selector,
    ...(Array.isArray(positions) ? positions.map((/** @type {{ selector?: unknown } | null} */ row) => row?.selector) : [])];
  const { collapsedLinearSeqs, linearSeqs, circularSources } = applyFiles(/** @type {Parameters<typeof applyFiles>[0]} */ (restored), {
    adoptCanonicalPayloads, resolveRecordInputs, circularRequest,
    legacyRecordPositions: legacyRecordPositions || choiceKeys.some(isFlatRecordSelector),
    targetState: target, targetDrawing: target, repairs, at
  });
  return { target, linearSeqs, circularSources, collapsed: collapsedLinearSeqs, at };
};
/**
 * A drawing's restored files as it installs them (`installLiveFileState`).
 * @param {LoadedFiles} loaded
 * @returns {LiveFileState}
 */
const liveFileStateOf = ({ target, linearSeqs, circularSources }) => /** @type {LiveFileState} */ ({
  files: target.files,
  linearSeqs,
  circularSources,
  circularRecordList: target.circularRecordList.value,
  circularRecordDiscovery: target.circularRecordDiscovery,
  linearRecordRows: target.linearRecordRows,
  linearComparisonPlan: target.linearComparisonPlan
});
/**
 * One stored drawing as Load reads its draft (`readStoredDrawingDraft`): its
 * identity, its draft part of the file, its draft config (its restored
 * settings when Load projects it, else its slice over its mode's defaults),
 * the legend keys the reading of its saved captions changes, and its files.
 * @typedef {object} StoredDrawingDraftView
 * @property {DrawingId} id
 * @property {'circular' | 'linear'} mode
 * @property {LoadedDraftPart} part
 * @property {Record<string, unknown>} config
 * @property {ReadonlyMap<PythonLegendKey, PythonLegendKey>} legendRekeys
 * @property {SavedPaletteFields | null} resultUi The `ui` saved with the drawing's Results (`storedPalette`); null without.
 * @property {boolean} listedOrderEdited Whether its saved rows stand in an order of the user's own
 *   (`SavedResultEdits`), read when its slice records no `orderEdited`.
 * @property {{ at: string, target: { files: Record<string, unknown> }, linearSeqs: readonly { uid?: unknown }[] }} files
 * @property {unknown} storedConservationBlasts A Session 27-30's stored table list (`files.c_conservation_blasts`), else null.
 * @property {boolean} resolveTrackPlacements False for settings only or a stored slice without its request projection.
 * @property {Record<string, unknown> | null} validatedConfig The restored config whose unmanaged overrides Load read already, else null.
 * @property {number | undefined} sourceSessionVersion The version of the file it is in.
 * @property {number} sliceVersion The version of the document that holds its slice: the file's, or for a Session
 *   27-44 the version of Python's conversion of it.
 * @property {boolean} converted Its slice is Python's conversion of a Session 27-44, whose first reading read the
 *   draft the file held at the file's own paths.
 */
/**
 * One stored drawing's draft as Load installs it, and the settings its
 * readers restore (`configFieldRepairs` over its mode's defaults).
 * @typedef {object} StoredDrawingDraft
 * @property {LoadedDraft} draft
 * @property {SettingsContainers} settings
 */
/**
 * A drawing config of a Session older than window-pair names (Session 51, OV-2742) without them: that file's writers
 * wrote none. `dropped` lists the plan places it held them at, for the Load dialog (`readStoredDrawingDraft`).
 * @template {Record<string, unknown> | null} T
 * @param {T} config
 * @param {number} version The Session version the config was saved with.
 * @returns {{ config: T, dropped: string[] }}
 */
const withoutOlderWindowLosatFilenames = (config, version) => {
  if (config === null || version >= WINDOW_LOSAT_FILENAMES_SESSION_VERSION) return { config, dropped: [] };
  const { plan, dropped } = withoutWindowLosatFilenames(config.linearComparisonPlan);
  return { config: dropped.length > 0 ? /** @type {T} */ ({ ...config, linearComparisonPlan: plan }) : config, dropped };
};

/**
 * Reads one stored drawing's draft: its editor edits (the rule rows re-keyed),
 * its config with what its files cannot hold left out, and every loss of it
 * listed in `repairs`. Nothing live changes.
 * @param {StoredDrawingDraftView} view
 * @param {LoadRepair[]} repairs
 * @returns {Promise<StoredDrawingDraft>}
 */
const readStoredDrawingDraft = async (view, repairs) => {
  const { mode, files } = view;
  const { slice, at } = view.part;
  const storedEditorState = slice.editorState;
  const editorPath = pathIn(at, 'editorState');
  const editorState = normalizeEditorStateData(isPlainObject(storedEditorState) ? storedEditorState : {}, {
    repairs, path: editorPath, sessionVersion: view.sourceSessionVersion
  });
  // The rule rows whose key the reading of the saved captions changes
  // take the Legend records stored under the old key (F2); an edit the
  // new key already has is kept, and the moved one is listed (B39).
  /** @type {DroppedLegendRecord[]} */
  const droppedLegendRecords = [];
  const legend = rekeyLegendRecords(editorState.legend, view.legendRekeys, droppedLegendRecords);
  const loadedEditorState = { ...editorState, legend: { ...legend, orderEdited: legend.orderEdited ?? view.listedOrderEdited } };
  droppedLegendRecords.forEach(({ collection, from, to }) => repairs.push(loadRepair({
    code: 'legend-edit-rekey-dropped', path: `${editorPath}.legend.${collection}`, effect: 'dropped', label: from, used: to
  })));
  // A field the file's version did not write yet is dropped with a row, as any other field no writer wrote.
  const unwritten = unwrittenSliceFields(slice.config, view.sliceVersion);
  unwritten.forEach((field) => repairs.push(loadRepair({
    code: 'setting-replaced', path: `${pathIn(at, 'config')}.${field}`, effect: 'dropped'
  })));
  const storedConfig = withoutFieldsAt(slice.config, unwritten);
  /** @type {Record<string, any>} */
  let config = /** @type {typeof view.config} */ (withoutFieldsAt(view.config, unwritten));
  // A plan edge's window-pair names are Session 51's (OV-2742): an older file's are dropped with a row.
  const older = withoutOlderWindowLosatFilenames(config, view.sliceVersion);
  older.dropped.forEach((edgeAt) => repairs.push(loadRepair({
    code: 'setting-replaced', path: `${pathIn(at, 'config')}.linearComparisonPlan${edgeAt}`, effect: 'dropped'
  })));
  config = older.config;
  // A caption an older build saved with its own rule's color ID is read without it (PD-OI-042 scenario revision 2),
  // and a rule an older Reset fill color wrote as the type color value, by the drawing's type colors.
  if (Array.isArray(config.rules)) config.rules = savedSpecificRules(config.rules, storedTypeColors(config, view.resultUi));
  // A Linear drawing's files hold its record rows, a Circular drawing's its conservation rows.
  if (mode === 'linear') config = withBoundLinearRecordsOff(config, files.linearSeqs);
  else {
    // A Session 27-44's first reading left out each series of its draft whose table it could not read: a series
    // Python's conversion still holds with no table is one it projected for a file without a draft, which that
    // reading named by the ring's own label in the file (OV-4538, OV-4610).
    config = withoutUnreadConservationSeries(config, files.target.files, {
      seriesAt: view.converted ? null : `${pathIn(at, 'config')}.circularConservation.series`,
      filesAt: files.at,
      stored: view.storedConservationBlasts
    }, repairs);
  }
  // The form's legend position is the drawing's layout slot (state.js), which reads it in its mode.
  if (isPlainObject(config.form)) {
    repairs.push(...readLegendPositionOfMode(config.form.legend, mode, `${pathIn(at, 'config')}.form.legend`).repairs);
  }
  // What the settings' readers cannot restore of the stored draft (B37,
  // B43), installed as `applyModeSliceData` installs it over the drawing
  // Load resets; and of the drawing's `ui` and feature edits.
  const settings = defaultSettingsContainers(mode);
  // What `applyModeSliceData` installs.
  const installedConfig = overlayModeSliceConfig(null, config);
  repairs.push(...configFieldRepairs(settings, installedConfig, pathIn(at, 'config'), {
    stored: storedConfig, mode, resolveTrackPlacements: view.resolveTrackPlacements
  }));
  repairs.push(...unreadFieldRepairs(storedConfig,
    pathIn(at, 'config'), mode, { slice: true }));
  // (A Session 27-44 keeps them in its `ui` and `features`.)
  repairs.push(...sliceFieldRepairs(slice, at, mode));
  // A saved unmanaged override is checked against its own drawing's mode
  // (PD-OI-009, OV-106); the restored config's were read above (OV-1791).
  const savedOverrides = slice.config?.unmanagedConfigOverrides;
  if (config !== view.validatedConfig && isPlainObject(savedOverrides) && Object.keys(savedOverrides).length > 0) {
    config.unmanagedConfigOverrides = await readStoredUnmanagedConfigOverrides({
      mode, configOverrides: savedOverrides, source: 'draft'
    }, `${pathIn(at, 'config')}.unmanagedConfigOverrides`, repairs);
  }
  return { draft: { config, editorState: loadedEditorState }, settings };
};
/**
 * One loaded drawing's install (`installStoredDrawing`): its input type, its
 * draft part, its draft read by `readStoredDrawingDraft` with the per-feature
 * edits it takes, and how its settings install.
 * @typedef {object} StoredDrawingInstall
 * @property {InputType} inputType
 * @property {LoadedDraftPart['slice']} slice
 * @property {{ features: Readonly<Record<string, unknown>> } & LoadedDraft} draft
 * @property {boolean} resolveTrackPlacements
 * @property {boolean} applyCanvasPadding False for the drawing that opens: its padding follows its mounted Result.
 * @property {StoredLayoutPreferences | null} requestLayout The layout the drawing's request sets
 *   (`requestLayoutPreferences`); null: the drawing holds no request.
 */
/**
 * Installs one loaded drawing's input type and settings over its mode's
 * defaults (a new drawing state, or one `resetDrawingSettings` reset). Layout
 * preferences (the legend and plot title positions): a drawing's slice holds
 * its mode's slot; a drawing whose slice has none takes its own request's,
 * opened or not (OV-2493), and so does a drawing made from a request outside a
 * Load (a copy, a paste: OV-3583); a Session 27-44's layout was read before
 * Python converted it (OV-1967).
 * @param {DrawingState} drawing
 * @param {StoredDrawingInstall} install
 * @returns {DrawingAlignment} The alignment its draft holds (`applyModeSliceData`).
 */
const installStoredDrawing = (drawing, { inputType, slice, draft, resolveTrackPlacements, applyCanvasPadding, requestLayout }) => {
  INPUTS_SLICE.install(drawing.slices.inputs, { inputType });
  const alignment = applyModeSliceData(drawing, drawing.mode, { ...slice, ...draft }, { resolveTrackPlacements, applyCanvasPadding });
  if (!requestLayout || isPlainObject(slice.ui?.layoutPreferences)) return alignment;
  SETTINGS_SLICE.install(drawing.slices.settings, { layoutPreferences: normalizeLayoutPreferences({
    ...cloneJsonData(drawing.layoutPreferences),
    [drawing.mode]: normalizeLayoutPreferences(requestLayout)[drawing.mode]
  }) });
  return alignment;
};
/**
 * One drawing to install outside a whole Load (a New drawing from a region):
 * a one-drawing Session 51 view of its request and resources, and the Web
 * file each resource ID reads (a resource of its source drawing's file), so
 * nothing re-uploads.
 * @typedef {object} StoredDrawingSource
 * @property {'circular' | 'linear'} mode
 * @property {Readonly<Record<string, unknown>>} renderRequest
 * @property {Readonly<Record<string, unknown>>} resources
 * @property {ReadonlyMap<string, InputFileRef>} sourceFiles The source's file of each resource ID that has one.
 */
/**
 * A drawing read as Load reads a stored drawing (`prepareStoredDrawing`),
 * ready for `installPreparedDrawing`; `repairs` lists what its read lost.
 * @typedef {object} PreparedStoredDrawing
 * @property {'circular' | 'linear'} mode
 * @property {StoredDrawingInstall} install
 * @property {Omit<StoredDrawingSettle, 'bound'>} settle
 * @property {ReadonlyMap<string, InputFileRef>} sourceFiles
 * @property {LoadRepair[]} repairs
 */
/**
 * Reads one drawing as Load reads a Session 51 drawing that holds a request
 * and no draft: its inputs (`storedDrawingInputsOf`), its files
 * (`loadFiles`), its draft (`readStoredDrawingDraft`). Nothing live changes.
 * @param {StoredDrawingSource} source
 * @returns {Promise<PreparedStoredDrawing>}
 */
export const prepareStoredDrawing = async ({ mode, renderRequest, resources, sourceFiles }) => {
  // The document's one entry has the ID of its mode's first drawing; the new drawing gets its own ID.
  const id = /** @type {DrawingId} */ (mode);
  const entry = /** @type {SessionDrawing51} */ (/** @type {unknown} */ ({ id, mode, renderRequest }));
  // A Session 51 document holds the resources beside its drawings (OV-2462).
  const document = /** @type {Session51} */ (/** @type {unknown} */ ({ version: SESSION_VERSION, resources, drawings: [entry] }));
  const table = adoptCurrentSessionResources(resources);
  /** @type {LoadRepair[]} */
  const repairs = [];
  const leafReadings = await readStoredLeaves(document);
  await readStoredRecordIdReadings(document, table, leafReadings, repairs);
  const inputs = storedDrawingInputsOf(document, entry, table, sessionSourceFactsOf(SESSION_VERSION, false), leafReadings,
    await readEditorTableTexts([renderRequest], resources));
  if (inputs.restoredConfig && inputs.requestOverrides) {
    inputs.restoredConfig.unmanagedConfigOverrides = await validateUnmanagedConfigOverrides(inputs.requestOverrides);
  }
  const config = inputs.restoredConfig ?? overlayModeSliceConfig(null, undefined);
  const files = loadFiles(inputs.files, config, inputs.inputType, 'webFiles.bindings',
    { adoptCanonicalPayloads: true, resolveRecordInputs: true, repairs, circularRequest: inputs.circularRequest });
  const part = /** @type {LoadedDraftPart} */ ({ slice: {}, at: '' });
  const { draft } = await readStoredDrawingDraft({
    id, mode, part, config,
    // A drawing that holds a request and no Result draws no feature.
    legendRekeys: savedLegendRekeys(config.rules, { originalOrder: [] }, withoutSavedResults(storedFeatureColors(config, null))),
    listedOrderEdited: false, resultUi: null, files, storedConservationBlasts: null, resolveTrackPlacements: true, validatedConfig: null,
    sourceSessionVersion: SESSION_VERSION, sliceVersion: SESSION_VERSION, converted: false
  }, repairs);
  return {
    mode,
    install: {
      inputType: /** @type {InputType} */ (inputs.inputType),
      slice: part.slice,
      draft: { features: inputs.requestFeatureEdits ? featureEditsOverProjection(undefined, inputs.requestFeatureEdits) : {}, ...draft },
      resolveTrackPlacements: true,
      applyCanvasPadding: true,
      // The positions the request states (a copy into the source's mode keeps them, OV-3583); a request into the
      // other mode states none, and the new drawing starts with its mode's Web layout (Owner Q3, R17-39 A).
      requestLayout: isPlainObject(/** @type {{ diagramOptions?: { output?: unknown } }} */ (renderRequest).diagramOptions?.output)
        ? inputs.layoutPreferences : null
    },
    settle: {
      inputs: liveFileStateOf(files),
      comparisonClassification: inputs.comparisonClassification,
      importedComparisonResolution: config.importedComparisonResolution,
      fitDepth: true
    },
    sourceFiles,
    repairs
  };
};
/**
 * The shown drawing's draft request (the request a Session stores for a
 * drawing without a Result) and the Web file of each of its resources: the
 * file whose bytes the resource holds (`getResourcePayloadIdentity`), among
 * the files the projection read.
 * @typedef {object} ProjectedDraftRequest
 * @property {CanonicalRenderEnvelope} envelope
 * @property {ReadonlyMap<string, InputFileRef>} filesByResource
 */

/**
 * The facts of a drawing's draft request that the app holds: the Linear
 * record catalog, the record display rows, and the annotation records left
 * out; the runner of the Worker helper that plans a Linear drawing's drawn
 * units, which the request asks when a card draws several windows; and the
 * reader of each drawing's artifact (the artifact slot store's), through
 * which the request reads the drawing's own alignment (`requestStateOfDrawing`).
 * @typedef {object} DraftRequestFacts
 * @property {unknown} linearRecordCatalog
 * @property {readonly RequestRecordDisplayRow[]} recordDisplayRows
 * @property {string[]} omittedAnnotationRecordKeys
 * @property {(payload: LinearUnitPlanPayload) => Promise<{ result?: unknown }>} planLinearUnits
 * @property {ArtifactSlotStore['readOfDrawing']} readOfDrawing
 */
/**
 * Projects a drawing's inputs and settings to its draft request, as Save
 * stores it for a drawing without a Result.
 * @param {typeof state} sourceState The project, whose store holds the files.
 * @param {DrawingState} drawing
 * @param {DraftRequestFacts} facts
 * @returns {Promise<ProjectedDraftRequest>}
 */
export const projectDraftRequest = async (sourceState, drawing, {
  linearRecordCatalog, recordDisplayRows, omittedAnnotationRecordKeys, planLinearUnits, readOfDrawing
}) => {
  const cardPlan = drawing.mode === 'linear'
    ? resolveLinearComparisonPlan({
        plan: drawing.linearComparisonPlan,
        sequences: normalizeLinearSeqList(drawing.linearSeqs),
        recordsOff: drawing.recordsOff,
        layout: drawing.linearRecordLayoutEnabled?.value
          ? drawing.linearRecordRows
          : [],
        losatProgram: drawing.losatProgram?.value,
        blastpMode: drawing.losat?.blastp?.mode
      })
    : null;
  /** @type {Map<object, InputFileRef>} */
  const refsByPayload = new Map();
  /** @type {Pick<InputFileStore, 'fileOf'>} */
  const reading = {
    fileOf: (ref) => {
      const file = sourceState.inputFiles.fileOf(ref);
      if (file && ref) refsByPayload.set(getResourcePayloadIdentity(file), ref);
      return file;
    }
  };
  const activeFiles = await serializeActiveRenderFiles({ inputFiles: reading }, drawing,
    { comparisonPlan: cardPlan, linearRecordCatalog });
  // The request writes the indexes of the drawn units, as Generate writes them (OV-2738).
  const comparisonPlanSnapshot = cardPlan?.hasComparisonIntent === true && drawsSeveralUnits(drawing.drawnLinearSeqs.value)
    ? (await planLinearUnitSearch(drawing.drawnLinearSeqs.value, cardPlan, linearDrawingUnitPlaces(drawing,
      (card) => catalogCardRecord(/** @type {LinearRecordCatalogRecords} */ (linearRecordCatalog),
        drawing.drawnLinearSeqs.value.indexOf(card))),
      planLinearUnits)).resolution
    : cardPlan;
  const envelope = buildCanonicalRenderRequest({
    state: requestStateOfDrawing(sourceState, drawing.id, readOfDrawing), drawing, filesData: activeFiles, recordDisplayRows, comparisonPlanSnapshot,
    omittedAnnotationRecordKeys, omitUnsourcedDepth: true
  });
  /** @type {Map<string, InputFileRef>} */
  const filesByResource = new Map();
  for (const [resourceId, descriptor] of Object.entries(envelope.resources)) {
    const ref = refsByPayload.get(getResourcePayloadIdentity(descriptor));
    if (ref) filesByResource.set(resourceId, ref);
  }
  return { envelope, filesByResource };
};
/**
 * A derived region drawing (`deriveRegionDrawing`) and the request it was
 * derived from, which names the Web file of each resource it reads.
 * @typedef {object} RegionDerivation
 * @property {DerivedRegionDrawing} derived
 * @property {ProjectedDraftRequest} sent
 */
const derivedReplyInvalid = () => diagnosticError('RESULT_INVALID', {}, { stage: 'helper', operation: 'deriveRegionDrawing' });
/**
 * A request Python derived from drawings' draft requests: each resource ID it names reads a resource of one of the
 * sent requests (`ResourceSources`: the resource ID it reads there), or holds a table Python wrote (`added`).
 * @typedef {object} DerivedRequestReply
 * @property {'circular' | 'linear'} mode
 * @property {Record<string, unknown>} renderRequest
 * @property {readonly (readonly [Readonly<Record<string, string>>, ProjectedDraftRequest])[]} sources
 * @property {readonly AddedResource[]} added
 */
/**
 * Reads a request Python derived (a new drawing, a paste) as Load reads a stored drawing: each resource ID holds the
 * bytes of the sent resource it reads and binds that resource's Web file, or holds the table Python wrote. A read that
 * repairs anything refuses (`RESULT_INVALID`): Python derived a request the Load readers read whole, so a repair means
 * the two disagree, and the drawing would lose a setting with no Load dialog to list it in.
 * @param {DerivedRequestReply} reply
 * @returns {Promise<PreparedStoredDrawing>}
 */
const prepareDerivedRequest = async ({ mode, renderRequest, sources, added }) => {
  /** @type {Record<string, unknown>} */
  const resources = {};
  /** @type {Map<string, InputFileRef>} */
  const sourceFiles = new Map();
  for (const [table, sent] of sources) {
    for (const [resourceId, sourceId] of Object.entries(table)) {
      if (!Object.hasOwn(sent.envelope.resources, sourceId)) throw derivedReplyInvalid();
      resources[resourceId] = sent.envelope.resources[sourceId];
      const ref = sent.filesByResource.get(sourceId);
      if (ref) sourceFiles.set(resourceId, ref);
    }
  }
  for (const { resourceId, name, text } of added) resources[resourceId] = writtenTextResource(resourceId, name, text);
  const prepared = await prepareStoredDrawing({ mode, renderRequest, resources, sourceFiles });
  if (prepared.repairs.length > 0) throw derivedReplyInvalid();
  await placeCopiedNamedRecords(prepared);
  return prepared;
};
/**
 * Whether a File card names every record of its file, so its placement leaves no record OFF and needs no read: as
 * many distinct places (a record ID, or a recordIndex within the count) as the file holds records. The CLI's
 * expansion of a whole file names a record whose ID repeats in the file, or is unsafe, by its place and the others by
 * ID, so both kinds count together. The count is the one that reads no Python (`readFileRecordCount`): a GenBank or
 * FASTA file. A GFF3 + FASTA card draws the records its GFF3 names, which that counter does not read, so it is read
 * (by the one read, without Python when the browser reader takes both files); so is a card whose count fails.
 * Unlike the read, this does not check that a named record ID is in the file: a hand-edited card that names an ID
 * its file lacks, with as many places as the file holds records, saves every record ON where the read fails NO_MATCH.
 * @template F
 * @param {readonly NamedCardRecord[]} named
 * @param {CircularSourceInput<F>} input
 * @param {(file: F | null) => FileLike | null | undefined} fileOf
 * @returns {Promise<boolean>}
 */
const namesWholeFile = async (named, { spec: { sourceKind }, primaryFile }, fileOf) => {
  const file = fileOf(primaryFile);
  if (sourceKind === 'gffFasta' || !file) return false;
  const count = await readFileRecordCount(file, sourceKind).catch(() => -1);
  const places = new Set(named.map(({ selector }) => (selector.kind === 'recordIndex' ? selector.index : selector.value)));
  return places.size === count && named.every(({ selector }) => selector.kind !== 'recordIndex' || selector.index < count);
};
/**
 * Places the records File cards name of their files (`named`, OV-3530, OV-3531) in a draft config
 * (`placeNamedRecordsInDraft`), from the drawing's read records (`records`) and a read of each named card they do not
 * hold. A card that names every record of its file (`namesWholeFile`: Python's expansion of a whole file, a CLI
 * Session's default) leaves none OFF and is not read, so it needs no diagram Worker. `error` is the first failed
 * read's.
 * @template F
 * @param {{ recordsOff?: unknown, adv?: unknown }} config The draft config, changed in place.
 * @param {{ named: readonly NamedCardRecords[], records: readonly CircularListRecord[],
 *   inputs: readonly CircularSourceInput<F>[] }} cards `inputs`: the drawing's cards (`circularSourceInputs`).
 * @param {(file: F | null) => FileLike | null | undefined} fileOf
 * @returns {Promise<{ left: NamedCardRecords[], error: unknown }>} `left`: the cards it could not place.
 */
const readAndPlaceNamedRecords = async (config, { named, records, inputs }, fileOf) => {
  const held = new Set(records.map(({ uid }) => uid));
  const unread = inputs.flatMap((input) => {
    const card = held.has(input.uid) ? undefined : named.find(({ uid }) => uid === input.uid);
    return card ? [{ input, card }] : [];
  });
  const whole = new Set((await Promise.all(unread.map(async ({ input, card }) => (
    await namesWholeFile(card.named, input, fileOf) ? [card.uid] : []
  )))).flat());
  const reads = await readCircularSourceRecords(unread.flatMap(({ input }) => (whole.has(input.uid) ? [] : [input])), fileOf);
  const left = placeNamedRecordsInDraft(config, named.filter(({ uid }) => !whole.has(uid)),
    circularRecordEntries([...records, ...reads.flatMap((read) => read.records)]));
  return { left, error: reads.find((read) => read.error !== null)?.error ?? null };
};
/**
 * Writes in a saved draft the records OFF of a drawing whose File cards still name some records of their files
 * (`recordsNamed`), which no Session holds and a Load of a Web draft does not read from its request: each such card
 * is placed (`readAndPlaceNamedRecords`) from the drawing as Save captured it, read only when the drawing has not read
 * it. The drawing is not changed. A card Save reads and cannot place fails the Save, with its read's error (R6) or
 * as a record selection its file lacks, so no Session draws a card's whole file that the drawing drew some records of;
 * a card Save does not read (`namesWholeFile`) is saved whole, its record IDs unchecked.
 * @param {{ recordsOff?: unknown, adv?: unknown }} config The saved draft config, changed in place.
 * @param {SavedNamedRecords} namedRecords
 */
const placeSavedNamedRecords = async (config, namedRecords) => {
  const { left, error } = await readAndPlaceNamedRecords(config, namedRecords, (ref) => state.inputFiles.fileOf(ref));
  if (error !== null) throw error;
  if (left.length > 0) throw diagnosticError('RECORD_SELECTION', { reason: 'NO_MATCH' });
};
/**
 * What Save captures of a drawing's named card records (`SavedNamedRecords`), copied; null for a drawing whose cards
 * name none.
 * @param {DrawingState} drawing
 * @returns {SavedNamedRecords | null}
 */
const savedNamedRecordsOf = (drawing) => (drawing.mode !== 'circular' || drawing.recordsNamed.length === 0 ? null : {
  named: readNamedCardRecords(cloneJsonData(drawing.recordsNamed)),
  records: [...drawing.circularRecordList.value],
  inputs: circularSourceInputs(drawing.inputType.value, drawing.circularSources)
});
/** @param {LoadedFileValue} value @returns {value is readonly LoadedFileValue[]} */
const isLoadedFileList = (value) => Array.isArray(value);
/**
 * The bytes a Load candidate's file names before Load binds it (`LoadedFileValue`): a File or a Session resource
 * view; none for a ref (its bytes are the store's) or a list.
 * @param {LoadedFileValue | null} value
 * @returns {FileLike | null}
 */
const loadedFileBytes = (value) => (value === null || value === undefined || isLoadedFileList(value) || isInputFileRef(value) ? null : value);
/**
 * A copy or a paste reads now the cards whose records its request names some of (`recordsNamed`, OV-3530) and places
 * them (`readAndPlaceNamedRecords`), as the drawing's first settled read would: its draft names the records OFF, not
 * the named records, which no Session holds. Python derived the request, so the read reuses the Worker that derived
 * it; a Load leaves them to the drawing's own read. A card whose read fails keeps its named records, which its request
 * records draw alone, and Save places them (`placeSavedNamedRecords`).
 * @param {PreparedStoredDrawing} prepared
 */
const placeCopiedNamedRecords = async ({ install, settle }) => {
  const { config } = install.draft;
  const named = readNamedCardRecords(config.recordsNamed);
  if (named.length === 0) return;
  const { left } = await readAndPlaceNamedRecords(config, {
    named, records: [], inputs: circularSourceInputs(install.inputType, settle.inputs.circularSources)
  }, loadedFileBytes);
  if (left.length) config.recordsNamed = left;
  else delete config.recordsNamed;
};
/**
 * Reads a derived region drawing (`deriveRegionDrawing`) as Load reads a stored drawing (`prepareDerivedRequest`):
 * each resource ID it names reads the sent request's resource of `resourceSources`.
 * @param {RegionDerivation} derivation
 * @returns {Promise<PreparedStoredDrawing>}
 */
export const prepareRegionDrawing = ({ derived, sent }) => prepareDerivedRequest({
  mode: derived.mode, renderRequest: derived.renderRequest, sources: [[derived.resourceSources, sent]], added: []
});
/**
 * A paste into an existing drawing (`deriveRegionDrawing` with `copy.into` `existing`) and the draft requests it was
 * pasted from: the source drawing's (`sent`) and the target drawing's (`targetSent`).
 * @typedef {object} PasteDerivation
 * @property {PastedRecords} pasted
 * @property {ProjectedDraftRequest} sent
 * @property {ProjectedDraftRequest} targetSent
 */
/**
 * The target drawing's new request read whole (`prepared`), and what of it the paste adds: the records of
 * `pastedRecordKeys`, which read the File cards the reader makes last (`pastedCards`, Circular).
 * @typedef {object} PreparedPaste
 * @property {PreparedStoredDrawing} prepared
 * @property {ReadonlySet<string>} pastedRecordKeys
 * @property {number} pastedCards
 */
/**
 * Reads a paste as Load reads the target drawing's new request (`prepareDerivedRequest`): its resources read the
 * target's request (`targetResourceSources`), the source's (`resourceSources`), or the tables Python wrote.
 * @param {PasteDerivation} paste
 * @returns {Promise<PreparedPaste>}
 */
export const preparePastedRecords = async ({ pasted, sent, targetSent }) => {
  const prepared = await prepareDerivedRequest({
    mode: pasted.mode, renderRequest: pasted.renderRequest, added: pasted.addedResources,
    sources: [[pasted.targetResourceSources, targetSent], [pasted.resourceSources, sent]]
  });
  const pastedRecordKeys = new Set(pasted.pastedRecordKeys);
  // The reader makes one File card per file of the records, in the order the records first read it; the pasted
  // records follow the target's and read files of their own.
  const { records } = /** @type {CanonicalRenderRequest} */ (/** @type {unknown} */ (pasted.renderRequest));
  const pastedCards = new Set(records.filter((record) => pastedRecordKeys.has(record.recordKey))
    .map((record) => JSON.stringify(record.source))).size;
  return { prepared, pastedRecordKeys, pastedCards };
};
/**
 * Installs a prepared drawing into its drawing state as Load installs a
 * loaded one (`installStoredDrawing`, then `settleStoredDrawing`). A
 * resource its source drawing's file backs binds that file.
 * @param {DrawingState} drawing A new drawing state of the prepared drawing's ID and mode.
 * @param {PreparedStoredDrawing} prepared
 * @returns {DrawingAlignment} The alignment its request states, which the caller installs as the drawing's own.
 */
export const installPreparedDrawing = (drawing, { install, settle, sourceFiles }) => {
  const alignment = installStoredDrawing(drawing, install);
  /** @type {Pick<InputFileStore, 'registerFile'>} */
  const store = {
    registerFile: (file) => {
      const source = getSessionResourceSource(file);
      const resourceId = source && 'resourceId' in source ? source.resourceId : null;
      return (resourceId === null ? undefined : sourceFiles.get(resourceId)) ?? state.inputFiles.registerFile(file);
    }
  };
  settleStoredDrawing(drawing, { ...settle, bound: bindLoadedInputs(store, settle.inputs) });
  return alignment;
};
/**
 * The drawing list's region port: reads a derived region drawing now
 * (`prepareRegionDrawing`), and makes it under the ID the list gives
 * (`installPreparedDrawing`). When Create runs the drawing's saved comparison
 * (Find in other files: "The figure is drawn by Generate", PD-OI-123), a
 * comparison the controls cannot hold is installed with Inherit chosen;
 * otherwise it waits for the user's choice in the Comparison panel.
 * @param {RegionDerivation} derivation
 * @param {{ runSavedComparison: boolean }} create
 * @returns {Promise<(drawingId: DrawingId) => DrawingState>}
 */
export const makeRegionDrawing = async (derivation, { runSavedComparison }) => {
  const prepared = await prepareRegionDrawing(derivation);
  if (runSavedComparison) prepared.settle.importedComparisonResolution = { action: IMPORTED_COMPARISON_ACTIONS.INHERIT };
  return (drawingId) => {
    const drawing = createDrawingState(drawingId, prepared.mode);
    installPreparedDrawing(drawing, prepared);
    return drawing;
  };
};
/**
 * A key of `uids`' records (a card uid, or its `<uid>:<k>` record identity) under the card's new uid; null for a key
 * of another card.
 * @param {string} key
 * @param {ReadonlyMap<string, string>} uids The new uid of each pasted card, by its uid in the read request.
 * @returns {string | null}
 */
const pastedKeyOf = (key, uids) => {
  for (const [from, to] of uids) {
    if (key === from) return to;
    if (key.startsWith(`${from}:`)) return `${to}${key.slice(from.length)}`;
  }
  return null;
};
/**
 * A Circular target's places after a paste: the read request's (`read`, by the read cards' uids), under the target's
 * card uids (`cards`), then each place of `own` the request names no record of (a record the target leaves off).
 * @param {readonly MultiRecordPosition[]} own
 * @param {readonly MultiRecordPosition[]} read
 * @param {ReadonlyMap<string, string>} cards The target's uid of each read card.
 * @param {ReadonlyMap<string, string>} named The target's key of each record a pasted card names of its file
 *   (`pastedNamedCardRecords`), which the read request's places name by its request key.
 * @returns {MultiRecordPosition[]}
 */
const pastedPlaces = (own, read, cards, named) => {
  const placed = read.flatMap((entry) => {
    const selector = named.get(entry.selector) ?? pastedKeyOf(entry.selector, cards);
    return selector === null ? [] : [{ ...entry, selector }];
  });
  const taken = new Set(placed.map(({ selector }) => selector));
  return [...placed, ...own.filter(({ selector }) => !taken.has(selector)).map((entry) => ({ ...entry }))];
};
/**
 * The color rules after a paste: the read table, where each rule the target has is the target's own row (its
 * identity), and each other rule is one the paste adds (the colors of the pasted features, which Python puts in the
 * table where they apply). Unchanged when the paste adds none.
 * @param {readonly Readonly<SpecificColorRule>[]} own The target's rules.
 * @param {readonly Readonly<SpecificColorRule>[]} read The rules of the target's new request.
 * @returns {readonly Readonly<SpecificColorRule>[]}
 */
const pastedColorRules = (own, read) => {
  const shown = (/** @type {Readonly<SpecificColorRule>} */ { feat, qual, val, color, cap }) => JSON.stringify([feat, qual, val, color, cap]);
  const left = own.map((rule) => ({ rule, key: shown(rule) }));
  const rules = read.map((rule) => {
    const index = left.findIndex(({ key }) => key === shown(rule));
    return index < 0 ? rule : left.splice(index, 1)[0].rule;
  });
  return rules.length === own.length ? own : rules;
};
/**
 * A read request's alignment with each pasted record's key under the uid its row takes in the target (`uids`); the
 * target's own records keep theirs.
 * @param {DrawingAlignment} alignment
 * @param {ReadonlyMap<string, string>} uids
 * @returns {DrawingAlignment}
 */
const pastedAlignment = ({ similarityAlignmentPlan: plan, linearRecordTranslations }, uids) => {
  /** @template {{ recordKey: string }} T @param {T} entry @returns {T} */
  const keyed = (entry) => ({ ...entry, recordKey: pastedKeyOf(entry.recordKey, uids) ?? entry.recordKey });
  return {
    similarityAlignmentPlan: plan && { ...plan, reference: keyed(plan.reference),
      records: plan.records.map((decision) => ({ ...keyed(decision), anchor: decision.anchor && keyed(decision.anchor) })) },
    linearRecordTranslations: linearRecordTranslations.map(keyed)
  };
};
/**
 * The pasted cards of a read request (`read`) under uids of their own in `target`: the Linear rows of the pasted
 * records (a row's uid is its record key; one the target has takes a new one), or the Circular File cards the reader
 * made last, each under a new uid. `own` names the target's card of each other card the reader made (Circular: the
 * first card of the target that reads the same files).
 * @param {DrawingState} read
 * @param {DrawingState} target
 * @param {PreparedPaste} paste
 */
const pastedCardsOf = (read, target, { pastedRecordKeys, pastedCards }) => {
  if (target.mode === 'circular') {
    const ownCount = read.circularSources.length - pastedCards;
    const cards = read.circularSources.slice(ownCount);
    const uids = new Map(cards.map(({ uid }) => [uid, createCircularSource().uid]));
    /** @param {CircularSource} card */
    const filesOf = ({ gb, gff, fasta }) => JSON.stringify([gb, gff, fasta].map((ref) => ref?.fileId ?? null));
    const unmatched = [...target.circularSources];
    const own = new Map(read.circularSources.slice(0, ownCount).flatMap((card) => {
      const index = unmatched.findIndex((candidate) => filesOf(candidate) === filesOf(card));
      return index < 0 ? [] : [[card.uid, unmatched.splice(index, 1)[0].uid]];
    }));
    return { uids, own, linearSeqs: [], circularSources: cards.map((card) => ({ ...card, uid: String(uids.get(card.uid)) })) };
  }
  const taken = new Set(target.linearSeqs.map(({ uid }) => uid));
  const rows = read.linearSeqs.filter(({ uid }) => pastedRecordKeys.has(uid));
  const uids = new Map(rows.map(({ uid }) => [uid, taken.has(uid) ? createLinearSeq().uid : uid]));
  return { uids, own: new Map(), linearSeqs: rows.map((row) => ({ ...row, uid: String(uids.get(row.uid)) })), circularSources: [] };
};
/**
 * Installs a paste into its existing drawing (PD-OI-090 〔作成〕(4)): the records it adds, after the drawing's own,
 * through each slice's install, as Load installs them (`installPreparedDrawing` of the drawing's new request, read
 * apart): their cards, the records of those cards left out, their rows and display, their per-feature edits, and the
 * colors of the pasted features. The drawing keeps everything else: its settings, palette, rules, tables, paint and
 * annotations. A Circular drawing of several records becomes a Multi-Record Canvas placed as the request places its
 * records, and reads its records again.
 * @param {DrawingState} target
 * @param {PreparedPaste} paste
 * @returns {DrawingAlignment} The drawing's alignment after the paste: the request's, whose plan and translations name
 *   the pasted records too (a Linear drawing's), under the keys they take here. The caller writes it as the drawing's
 *   own artifact values, in the paste's History step (OV-3532).
 */
export const installPastedRecords = (target, paste) => {
  const read = createDrawingState(target.id, paste.prepared.mode);
  const alignment = installPreparedDrawing(read, paste.prepared);
  const { uids, own, linearSeqs, circularSources } = pastedCardsOf(read, target, paste);
  const cards = new Map([...own, ...uids]);
  const pastedNamed = pastedNamedCardRecords(read.recordsNamed, uids);
  /** @param {readonly string[]} keys */
  const pastedKeys = (keys) => keys.flatMap((key) => pastedKeyOf(key, uids) ?? []);
  const inputs = INPUTS_SLICE.capture(target.slices.inputs);
  const readInputs = INPUTS_SLICE.capture(read.slices.inputs);
  INPUTS_SLICE.install(target.slices.inputs, target.mode === 'circular'
    ? { circularSources: [...inputs.circularSources, ...circularSources],
        circularRecordList: readInputs.circularRecordList, circularRecordDiscovery: readInputs.circularRecordDiscovery }
    : { linearSeqs: [...inputs.linearSeqs, ...linearSeqs] });
  SETTINGS_SLICE.install(target.slices.settings, {
    recordsOff: [...target.recordsOff, ...pastedKeys(read.recordsOff)],
    // The target's own cards keep the records they name; a pasted card whose read failed names its records too,
    // under the keys they take in the target.
    recordsNamed: [...target.recordsNamed, ...pastedNamed.cards],
    linearRecordRows: [...target.linearRecordRows, ...read.linearRecordRows.flatMap((/** @type {LinearRecordRow} */ row) => {
      const uid = pastedKeyOf(row.uid, uids);
      return uid === null ? [] : [{ ...row, uid }];
    })],
    recordDisplayDrafts: [...target.recordDisplayDrafts, ...read.recordDisplayDrafts.flatMap((/** @type {RecordDisplayDraft} */ draft) => {
      const sourceUid = pastedKeyOf(draft.sourceUid, uids);
      return sourceUid === null ? [] : [{ ...draft, sourceUid }];
    })],
    form: { ...target.form, multi_record_canvas: read.form.multi_record_canvas },
    // The places of a Multi-Record Canvas are the request's, which names the target's drawn records and the pasted
    // ones; the target keeps the places of its records the request does not draw (those it leaves off).
    adv: { ...target.adv, multi_record_positions: pastedPlaces(target.adv.multi_record_positions, read.adv.multi_record_positions, cards, pastedNamed.moves) }
  });
  FEATURE_EDITS_SLICE.install(target.slices.featureEdits, { featureOverrides: {
    ...FEATURE_EDITS_SLICE.capture(target.slices.featureEdits).featureOverrides,
    ...Object.fromEntries(Object.values(read.featureOverrides).flatMap((row) => {
      const recordKey = pastedKeyOf(row.recordKey, uids);
      return recordKey === null ? [] : [[featureIdentityKeyOf({ ...row, recordKey }), { ...row, recordKey }]];
    }))
  } });
  COLOR_RULES_SLICE.install(target.slices.colorRules, {
    manualSpecificRules: pastedColorRules(target.manualSpecificRules, read.manualSpecificRules)
  });
  return pastedAlignment(alignment, uids);
};
/**
 * Records the Use custom stack switch beside a committed Session Load installs
 * (`recordLoadedStackSwitch`). Load holds it untyped, as the committed Session
 * variable does; it is read as `getCommittedCanonicalSession` reads it.
 * @param {Readonly<Record<string, unknown>> | null} loaded
 * @param {DrawingState} drawing The drawing whose Session it is.
 */
const recordLoadedStack = (loaded, drawing) => {
  if (loaded) recordLoadedStackSwitch(/** @type {CommittedCanonicalSession} */ (loaded), drawing);
};
// The copies a loaded container's inputs were written to are given back once nothing reads them: when
// their reader, which every descriptor of the resource shares, is collected.
/** @type {FinalizationRegistry<() => void>} */
const loadedInputCopies = new FinalizationRegistry((release) => release());

/**
 * Writes the inputs of a Session file container into the input copies
 * (PD-OI-121), one entry at a time, before Load commits anything, and makes
 * each resource of `parsed` file-backed by its copy: no input is held whole
 * and none becomes a base64 text (receipt session.file-container). Before it
 * writes, it compares the declared input total with the free browser storage
 * and refuses when it is short. When the browser lets no copy be written, an
 * input rests in the Session file itself: one checked read here hashes it, and
 * Generate stages a Blob streamed from its entry, which may be deflated.
 * A damaged entry refuses the Load. The returned release gives the copies back
 * (a Load that does not end ok).
 * @param {File} file
 * @param {SessionImportContainer} container
 * @param {{ resources: Record<string, unknown> }} parsed The document the import Worker read; its resources are replaced.
 * @returns {Promise<() => void>}
 */
const copyContainerInputs = async (file, { resources: entries, inputBytes }, parsed) => {
  const free = inputCopiesAvailable() ? await browserStorageFreeBytes() : undefined;
  if (free !== undefined && inputBytes > free) {
    throw diagnosticError('SESSION_SIZE_LIMIT', { storageNeedBytes: inputBytes, storageFreeBytes: free },
      { stage: 'read', operation: 'session-load' });
  }
  /** @type {(() => void)[]} */
  const releases = [];
  const release = () => releases.splice(0).forEach((end) => end());
  try {
    for (const [resourceId, entry] of Object.entries(entries)) {
      // The container reader proved each declared descriptor an object whose size is its entry's.
      const fields = /** @type {{ kind?: unknown, name: string, type: string, size: number, lastModified: number }} */ (
        parsed.resources[resourceId]);
      const openEntry = () => openSessionContainerEntry(file, entry);
      const written = await copyInputStream(openEntry());
      // The entry's bytes as stored (a gzip input's gzip bytes): what its descriptor counts and a Save stores.
      if (written.copy) {
        const { copy, facts } = written;
        const readBytes = () => copy.read();
        loadedInputCopies.register(readBytes, copy.release, readBytes);
        releases.push(() => {
          loadedInputCopies.unregister(readBytes);
          copy.release();
        });
        parsed.resources[resourceId] = fileBackedDescriptor(fields, readBytes,
          { size: fields.size, open: async () => (await copy.blob()).stream(), token: async () => facts.token, blob: () => copy.blob() });
      } else {
        const facts = await contentFactsOfStream(openEntry());
        parsed.resources[resourceId] = fileBackedDescriptor(fields,
          async () => new Uint8Array(await new Response(openEntry()).arrayBuffer()),
          { size: fields.size, open: async () => openEntry(), token: async () => facts.token,
            blob: () => new Response(openEntry()).blob() });
      }
    }
  } catch (error) {
    release();
    throw error;
  }
  return release;
};

/**
 * Load's reading of a Session file before anything changes (PD-OI-016): the
 * import Worker reads it off the main thread and refuses a document with an
 * unsafe own key (OV-952) or a key written twice (OV-2694); a Session file
 * container's inputs then go into the input copies, whose release joins
 * `loadCopies`. A JSON Session 51 is refused: a Session 51 is a container,
 * and a JSON Session 51 never reached a release (receipt session.file-container).
 * @param {File} file
 * @param {{ signal?: AbortSignal, isCurrent: () => boolean }} options
 * @param {(() => void)[]} loadCopies
 * @returns {Promise<SessionImportCandidate | null>} null when the Load is no longer current.
 */
const readSessionFileForLoad = async (file, { signal, isCurrent }, loadCopies) => {
  const candidate = await importSessionFile(file, { signal });
  if (!isCurrent()) return null;
  recordSessionLifecycleEvent('session-import-codec-completed', candidate.timings);
  const parsed = candidate.data;
  // A file of a version its form never held is refused before any input is copied.
  assertSessionFileVersion(parsed, candidate.container !== null);
  if (candidate.container) {
    loadCopies.push(await copyContainerInputs(file, candidate.container,
      /** @type {{ resources: Record<string, unknown> }} */ (parsed)));
    return isCurrent() ? candidate : null;
  }
  return candidate;
};

/**
 * The file's document with each BLAST table that a request of schema 2 or 5 to 9
 * stored as a protein table read as a BLAST table (`readStoredBlastTables`,
 * OV-3573): the one step before every reader of Load, the comparison
 * classifier's included. The same document when no set stores one. A table
 * bound to features is marked by the request reader (`readResultSetRequest`).
 * @template {SessionInput} T
 * @param {T} document The file's document as the file holds it.
 * @returns {T}
 */
const withStoredBlastTables = (document) => {
  const sets = storedResultSets(document);
  const read = readStoredBlastTables(sets.map(({ set }) => set.renderRequest), document.resources);
  if (read.resources === document.resources) return document;
  return sets.reduce((next, { at, set }, index) => (read.requests[index] === set.renderRequest ? next
    // The top-level set is the document itself, whose resources changed.
    : withStoredResultSet(next, at, { ...(at === '' ? next : set), renderRequest: read.requests[index] })),
  /** @type {T} */ ({ ...document, resources: read.resources }));
};

/**
 * A Session 46-50 as Load reads it: each Linear drawing whose committed LOSATP
 * search the file's saved LOSAT rows answer holds their results, as a Generate
 * commits them, so the browser's render redraws it before the first Generate
 * (OV-3545); each Circular drawing a gbdraw command drew holds the definition
 * font size its command set, as every Python reader reads it (OV-3323); and
 * each file the Session stores no name for is named as Python shows it, a CLI
 * Session's table by the file the command read. Python decides and builds
 * these in one Worker call (`readSavedProteinResults`), made only for a file
 * whose Linear request holds a search and that saved LOSAT rows, or that a CLI
 * wrote (a set with a `cliInvocation`); each returned request replaces
 * the request of the set whose drawing it names (a Session 46-50's drawing ID
 * is its mode), the tables join the file's resources, and the names join
 * `webFiles.resourceOriginalNames`, where a stored name wins
 * (`withShownResourceNames`). The rows Load's request reader lists for a
 * replaced request are read from the request the file stored, at its paths, as
 * a Session 27-44's readers read the file before Python's move. A file Python
 * refuses is returned as given, with its search and one row when its rows
 * answered a search; any other document as given, with no row. A protocol
 * failure throws, and the Load changes nothing.
 * @param {SessionEnvelope} document The file's document as the file holds it.
 * @returns {Promise<{ document: SessionEnvelope, repairs: readonly LoadRepair[] }>}
 */
const withSavedProteinResults = async (document) => {
  const unchanged = { document, repairs: [] };
  if (!isModeScopedBand(/** @type {SessionChecked} */ (/** @type {unknown} */ (document)))) return unchanged;
  const sets = storedResultSets(document);
  const searches = sets.filter(({ set }) => requestRunsProteinSearch(set.renderRequest));
  // A Session 46-50 keeps its LOSAT caches at the top level, which every drawing reads.
  const { losatCache } = /** @type {{ losatCache?: unknown }} */ (document);
  const rows = /** @type {UnvalidatedFields<'entries'>} */ (losatCache)?.entries;
  const answersSearches = searches.length > 0 && Array.isArray(rows) && rows.length > 0;
  // Only its presence is read here: Python reads the invocation's file bindings.
  const cliWritten = sets.some(({ set }) => isPlainObject(set.cliInvocation));
  if (!answersSearches && !cliWritten) return unchanged;
  const saved = await readSavedProteinResults(document);
  // Python refused the file: it loads as before, with its search and a row.
  if (saved === null) {
    return answersSearches
      ? { document, repairs: [loadRepair({ code: 'saved-comparison-results-unread', path: 'losatCache', effect: 'kept' })] }
      : unchanged;
  }
  const { requests, resources, resourceOriginalNames } = saved;
  // The projected set comes first (`storedResultSets`), so replacing it keeps the other mode's set.
  let next = document;
  /** @type {string[]} */
  const replacedAt = [];
  for (const { at, set } of sets) {
    // A Session 46-50 names a drawing by its mode.
    const drawingId = requestMode(/** @type {Record<string, unknown>} */ (/** @type {unknown} */ (set)));
    if (drawingId === null || !Object.hasOwn(requests, drawingId)) continue;
    next = withStoredResultSet(next, at, { ...set, renderRequest: requests[drawingId] });
    replacedAt.push(`${at}renderRequest`);
  }
  // Python returns a request only for a drawing the file holds.
  if (replacedAt.length !== Object.keys(requests).length) {
    throw diagnosticError('RESULT_INVALID', {}, { stage: 'helper', operation: 'storeSavedProteinResults' });
  }
  // After the requests: the top-level set is the document itself, which a replaced request rebuilds from the file.
  const named = withShownResourceNames(next, resourceOriginalNames);
  if (replacedAt.length === 0) return named === document ? unchanged : { document: named, repairs: [] };
  /** @type {LoadRepair[]} */
  const stored = [];
  readSessionRequests(document, document.version, stored);
  return {
    document: { ...named, resources: { .../** @type {Record<string, unknown>} */ (named.resources), ...resources } },
    repairs: stored.filter(({ path }) => replacedAt.some((at) => path === at || path.startsWith(`${at}.`)))
  };
};

/**
 * @param {{ target: { files: ArrayLike<File>, value?: string } }} e
 * @param {Record<string, any>} [options] The options of `importSession` with
 * `isCurrent` and `signal`; `transformLegacyResultSvg` is the composition
 * root's `LegacyResultSvgTransform` port, and `confirmSessionFonts` its
 * `SessionFontConfirmation` port; `uncomposedSets` (Load's own) names the
 * sets a first reading found it cannot compose.
 */
const importSessionDocument = async (e, options = {}) => {
  /** @type {readonly ResultSetPath[]} */
  const uncomposedSets = options.uncomposedSets ?? [];
  // Every reader of this Load's Results' SVG shares one parse of each Result (`resultSvgReader`).
  const svgs = resultSvgReader();
  // A Result Load cannot admit or compose drops its set's Results (A20,
  // OV-789): the first reading names the set, and Load reads the file again.
  /** @template R @param {ResultSetPath} at @param {() => R} admit @returns {R} */
  const admittedOrUncomposed = (at, admit) => {
    try {
      return admit();
    } catch (error) {
      if (error instanceof UncomposedResultSet || uncomposedSets.includes(at)) throw error;
      throw new UncomposedResultSet(at, error);
    }
  };
  // The checks each drawing's display runs on a Result it shows, which Load
  // runs on every saved Result it admits (OV-4564): the composition root's
  // composition binding and canvas fit, where Load has that port
  // (`loadedDisplayChecks`).
  // A drawing's saved Result set of a current Session, admitted with its
  // catalog; one Load cannot admit or its drawing cannot show drops the set
  // where the file holds it (A20).
  /**
   * @param {ResultSetPath} at @param {SvgResultCandidate[]} logicalResults
   * @param {Omit<Parameters<typeof admitLoadedSetResults>[1], 'displayChecks'>} set
   * @param {SavedResultDisplayChecks} displayChecks The checks of the set's drawing (`loadedDisplayChecks`).
   */
  const admittedSetResults = (at, logicalResults, set, displayChecks) => admittedOrUncomposed(
    at,
    () => admitLoadedSetResults(logicalResults, { ...set, displayChecks })
  );
  const file = e.target.files[0];
  if (!file) return { status: 'skipped' };
  recordSessionLifecycleEvent('sessionSelection');

  const semanticFileWatchersSuppressedBeforeImport = Boolean(
    state.semanticFileWatchersSuppressed.value
  );
  const rollbackState = options.rollbackState;
  /** @type {ReturnType<typeof captureSessionImportSnapshot> | null} */
  let rollbackSnapshot = null;
  /** @type {unknown} What the rollback port's `capture` returned. */
  let rollbackExtensionSnapshot;
  let commitStarted = false;
  // The stored figure of a Session 27-44 shown while Python upgrades it
  // (DESIGN 4.3): the Results it replaced, put back unless the Load ends ok.
  /** @type {StoredFigureWithdrawal | null} */
  let storedFigureWithdrawal = /** @type {StoredFigureWithdrawal | undefined} */ (options.storedFigureWithdrawal) ?? null;
  /** @type {SessionLoadOptions['storedFigurePreview']} */ const storedFigurePreview = options.storedFigurePreview;
  let loadedOk = false;
  /** @type {LegacySessionRead | null} A Session 27-44 as Load's readers read it and Python converted it (below). */
  let legacyRead = null;
  /**
   * Where a Session 27-44 held each Result set of Python's Session 51: the
   * 51 document's set (`setSources`, by drawing ID) mapped to the file's set
   * Python's reply names for the drawing (`resultSetSources`, D-15-130).
   * @type {Map<ResultSetPath, ResultSetPath>}
   */
  const legacyFileSets = new Map();
  const previousAlert = state.errorLog.value;
  /** @type {(() => void)[]} Gives back the copies of a container's inputs unless the Load ends ok. */ const loadCopies = [];

  try {
    const candidate = await readSessionFileForLoad(file, { signal: options.signal, isCurrent: options.isCurrent }, loadCopies);
    if (!candidate) return { status: 'canceled' };
    const parsed = withCurrentDepthSeries(candidate.data);
    if (isLegacyConfigPayload(parsed)) {
      // A legacy configuration names no mode: it is the shown mode's settings.
      // It is read, confirmed and then applied as one step that a failure
      // rolls back (OV-710); its History is not restarted.
      const legacyDrawing = /** @type {SessionLoadOptions} */ (options).shownDrawing();
      const legacyMode = legacyDrawing.mode;
      const legacyConfig = readLegacyConfigPayload(parsed, legacyDrawing, legacyMode);
      const legacyRepairs = [...legacyConfig.repairs];
      const legacyOverrides = readPlainObject(legacyConfig.value.unmanagedConfigOverrides).value;
      if (Object.keys(legacyOverrides).length > 0) {
        legacyConfig.value.unmanagedConfigOverrides = await readStoredUnmanagedConfigOverrides({
          mode: legacyMode, configOverrides: legacyOverrides, source: 'draft'
        }, 'unmanagedConfigOverrides', legacyRepairs);
      }
      const legacyDialog = describeLoadRepairs(legacyRepairs, 'configuration');
      if (legacyDialog) {
        const confirmLoadRepairs = /** @type {ConfirmLoadRepairs} */ (options.confirmLoadRepairs);
        if (!await confirmLoadRepairs(legacyDialog) || !options.isCurrent()) return { status: 'canceled' };
      }
      rollbackSnapshot = captureSessionImportSnapshot(legacyDrawing.id);
      rollbackExtensionSnapshot = rollbackState.capture();
      commitStarted = true;
      applyLegacyConfigPayload(commitDrawingCopy(legacyDrawing, rollbackState), legacyConfig.value);
      return { status: 'legacy', repairs: Object.freeze(legacyRepairs) };
    }

    // A Session 27-44 (DESIGN 4.3, PD-OI-044 rev 4, D-15-129): its stored
    // figure shows at once; Load's readers read the file at its own paths
    // (their rows are the dialog's); Python converts the read document to a
    // Session 51 in one Worker call, which Load reads as it reads a Session 51
    // file; the drawing that opens is Python's. A retry of the Load (A20)
    // keeps the stored figure and reads the file again.
    const fileDocument = withStoredBlastTables(readSessionInput(parsed));
    if (!versionKeepsModeSlices(fileDocument.version)) {
      const fileRead = readSessionDocument(fileDocument);
      /** @type {LoadRepair[]} */
      const fileRepairs = [...fileRead.repairs];
      const fileParts = await readSessionImportParts(fileDocument, fileRead.value, fileRepairs, uncomposedSets, svgs);
      // The stored figure is the Results the readers kept, admitted by the
      // owner Load admits the file's set with (OV-1932): a Session 40-44's
      // with its catalog, a 27-39's by legacy repair (`applyResultsData`).
      // One Load cannot admit drops the file's one set (at its top level) as A20 does.
      if (!storedFigureWithdrawal) {
        storedFigureWithdrawal = storedFigureReplacement();
        const { results: storedResults, ui: storedUi } = /** @type {{ results?: unknown, ui?: { selectedResultIndex?: unknown } }} */ (fileParts.data);
        const storedRequest = fileParts.adoptedSession?.canonical?.renderRequest ?? null;
        const storedCatalog = fileParts.validatedFeatureCatalog;
        admittedOrUncomposed('', () => applyResultsData(storedRequest && storedCatalog
          ? admitLoadedSetResults(storedLogicalResults(storedResults), {
              featureCatalog: storedCatalog,
              mode: storedRequest.mode === 'linear' ? 'linear' : 'circular',
              selectedFeatureTypes: storedRequest.diagramOptions?.selectedFeaturesSet,
              savedEdits: null,
              // The stored figure shows only while Python upgrades the file; Load admits its set again, as the
              // committed set, with the display's checks.
              displayChecks: null
            })
          : storedLogicalResults(storedResults), storedUi ?? {}));
        // It shows fitted from its first frame (OV-2703); a set Load cannot admit leaves the shown figure as it is.
        storedFigurePreview?.hide();
        await nextTick();
        storedFigurePreview?.show({ fit: true });
      }
      // What its Result was drawn with, at the file's own paths: its
      // request's mode, else a Session 27-30's last Generate's or `ui.mode`
      // (`drawnResultModes`). A Session 27-30's travels with the Results
      // Python sets aside (OV-1953).
      const { config: storedDraft, ui: storedUi, cliInvocation: storedInvocation, renderRequest: storedRequestOfMode } =
        /** @type {{ config?: unknown, ui?: unknown, cliInvocation?: { mode?: unknown }, renderRequest?: { mode?: unknown } }} */
        (fileParts.data);
      const { form: storedForm, adv: storedAdv } = /** @type {{ form?: { legend?: unknown },
        adv?: { plot_title_position?: unknown } }} */ (isPlainObject(storedDraft) ? storedDraft : {});
      const legacyResult = fileDocument.version < CANONICAL_SESSION_MIN_VERSION;
      /** @type {ResultDrawnWith} */
      const fileDrawnWith = {
        ui: isPlainObject(storedUi) ? storedUi : {},
        committedMode: isPlainObject(storedRequestOfMode) ? storedRequestOfMode.mode : null,
        invocationMode: legacyResult ? storedInvocation?.mode : null,
        legend: storedForm?.legend, plotTitlePosition: storedAdv?.plot_title_position, canonical: !legacyResult
      };
      const { orthogroupState: storedGroupState, renderRequest: storedRequest } = /** @type {{ orthogroupState?: unknown,
        renderRequest?: { records?: unknown, mode?: unknown, grouping?: unknown,
          diagramOptions?: { output?: { legend?: unknown, plotTitlePosition?: unknown } | null } | null } }} */ (fileParts.data);
      // A settings-only Session's request is not its committed request.
      const committedRequest = fileParts.requestRead.settingsOnly || projectsWithoutRequest(fileParts.data, fileDocument.version)
        ? null : storedRequest ?? null;
      // The drawn mode is read once, for the Load rows and the layout.
      const { generatedMode: loadedDrawnMode } = drawnResultModes({
        ui: fileDrawnWith.ui, committedMode: committedRequest?.mode, invocationMode: storedInvocation?.mode, canonical: committedRequest !== null
      });
      // Its one draft is read by the draft field readers here, at the file's
      // own path, each mode's settings readers on the whole draft (D-15-138),
      // the drawing of its Result's mode first, as the old Load opened it
      // (D-15-142); the track stacks are resolved unless it loads as settings
      // only. A Session 41-43 display row lacks the two fields Session 44
      // added (as Python's migration of the draft, OV-1928). A Session
      // 27-33's repeat-region shape is read before the readers, as the old
      // Load read it (OV-1964). A Session 31-39's draft is read over its
      // committed request's projection, as the old Load read it (OV-2011);
      // of its rows it lists only those of the request's tables it read
      // (OV-2042), the others repeat rows of the readers above.
      const committedRead = isPlainObject(storedDraft) && fileDocument.version >= CANONICAL_SESSION_MIN_VERSION
        && fileDocument.version < CURRENT_AUTHORITY_SESSION_MIN_VERSION
        ? readCommittedRequestProjection(withRequestRingBindings(fileParts), fileRead.value, []) : null;
      const requestProjection = committedRead?.canonicalProjection && !committedRead.requestLess
        ? committedRead.canonicalProjection : null;
      if (requestProjection) fileRepairs.push(...(requestProjection.legacyTableRepairs || []));
      const draft = requestProjection && committedRead
        ? readDraftOverCommittedRequest(requestProjection, committedRead.runtimeStoredConfig, keepsOtherModeDraft(fileParts))
        : migrateSessionFeatureRenderingConfig(isPlainObject(storedDraft)
        && fileDocument.version < TYPED_DRAFT_SESSION_VERSION && Object.hasOwn(storedDraft, 'recordDisplayDrafts')
        ? { ...storedDraft, recordDisplayDrafts: migrateLegacyRecordDisplayDrafts(storedDraft.recordDisplayDrafts) }
        : storedDraft, fileDocument.version);
      const draftRead = isPlainObject(draft) ? readSingleDraftValues(draft, 'config', {
        resolveTrackPlacements: !projectsWithoutRequest(fileParts.data, fileDocument.version),
        openedMode: loadedDrawnMode
      }) : null;
      if (draftRead) fileRepairs.push(...draftRead.repairs);
      // A Session 27-39's group names are read against its own groups, at
      // the file's path; the groups travel with the Results Python sets
      // aside, and the kept names go to Python (D-15-137). A Session 40-44's
      // groups are its catalog's, read on Python's Session 51.
      const groupState = fileDocument.version < CURRENT_AUTHORITY_SESSION_MIN_VERSION && isPlainObject(storedGroupState)
        ? storedGroupState : null;
      const orthogroups = groupState
        ? migrateLegacyOrthogroupMembers(Array.isArray(groupState.groups) ? groupState.groups : [],
          Array.isArray(storedRequest?.records) ? storedRequest.records : null) : [];
      // So is the feature metadata of its Results, which Python's Session 51
      // does not hold (OV-1958).
      const { features: storedFeatures } = /** @type {{ features?: unknown }} */ (fileParts.data);
      const featureMetadata = fileDocument.version < CURRENT_AUTHORITY_SESSION_MIN_VERSION && isPlainObject(storedFeatures)
        ? Object.fromEntries(RESULT_FEATURE_METADATA_FIELDS.filter((field) => Object.hasOwn(storedFeatures, field))
          .map((field) => [field, storedFeatures[field]]))
        : {};
      // Its layout and editor state are read here, at the file's own paths
      // (OV-652, TB8/TB9), and Python receives the read values (OV-1955).
      // The layout is restored as the Load before the Worker route restored
      // it (OV-1967): with the mode of the drawing that opens, the read
      // draft's sides, and a canonical Session's committed request layout.
      const { form: readForm, adv: readAdv } = /** @type {{ form?: { legend?: unknown, multi_record_canvas?: unknown },
        adv?: { plot_title_position?: unknown } }} */ (draftRead ? draftRead.value : {});
      const layoutRead = isPlainObject(storedUi) ? readStoredLayoutUi(storedUi, 'ui', {
        mode: loadedDrawnMode,
        multiRecord: Boolean(readForm?.multi_record_canvas),
        projected: committedRequest ? requestLayoutPreferences(committedRequest) : null,
        active: { legend: readForm?.legend, plotTitlePosition: readAdv?.plot_title_position }
      }) : null;
      /** @type {Record<string, unknown>} */
      const readData = {
        ...fileParts.data,
        ...(draftRead ? { config: draftRead.value } : {}),
        ...(layoutRead ? { ui: layoutRead.value } : {}),
        ...(fileParts.normalizedEditorState ? { editorState: fileParts.normalizedEditorState } : {})
      };
      if (groupState) {
        const groupIds = new Set(orthogroupIdsOf(orthogroups));
        groupNameRepairs(groupState, groupIds, 'orthogroupState', fileRepairs);
        readData.orthogroupState = {
          ...groupState,
          orthogroupNameOverrides: orthogroupEditsOf(groupState.orthogroupNameOverrides, groupIds).value,
          orthogroupDescriptionOverrides: orthogroupEditsOf(groupState.orthogroupDescriptionOverrides, groupIds).value
        };
      }
      // Its input files are read here, at the file's own path, and Python
      // receives the entries Load keeps (D-15-139): a Session 31-44's
      // bindings as the Session reader kept them, a 27-30's `files`.
      const { files: storedFiles, webFiles: storedWebFiles } = readData;
      /** @type {Record<string, unknown> | null} */
      let readFiles = null;
      // Where they are, and the stored table list (a dropped binding is already listed).
      /** @type {LegacySessionRead['filesAt']} */
      let filesAt = 'files';
      /** @type {unknown} */
      let storedTables = null;
      if (isPlainObject(storedWebFiles) && isPlainObject(storedWebFiles.bindings)) {
        filesAt = 'webFiles.bindings';
        readFiles = readStoredFiles(storedWebFiles.bindings, filesAt, isKeptBinding, fileRepairs);
        // Where the series are the request's (a Session 31-44 without a draft,
        // whose series Python projects, and a Session 31-39's draft read over
        // its request), a ring the request's reader dropped leaves the
        // bindings at its place too, as the projection above read them: the
        // writer pairs the request's rings and the table places by position.
        // It is named here, at that place, and so is each ring Python projects
        // at a table place the reading left empty (OV-4538, OV-4610, OV-4612).
        if (!isPlainObject(readData.config) || requestProjection !== null) {
          const { droppedRings } = fileParts.requestRead;
          const unread = requestProjection ? [] : readFiles.c_conservation_blasts;
          fileRepairs.push(...unreadProjectedRingRows(fileDocument, unread, droppedRings, filesAt));
          readFiles = withoutDroppedRingPlaces(readFiles, droppedRings);
        }
        readData.webFiles = { ...storedWebFiles, bindings: readFiles };
      } else if (isPlainObject(storedFiles)) {
        storedTables = storedFiles.c_conservation_blasts;
        readFiles = readStoredFiles(storedFiles, filesAt, isReadableStoredFile, fileRepairs);
        readData.files = readFiles;
      }
      // A comparison series whose table was not kept is left out with its
      // files here, at the file's own paths (OV-893, OV-898).
      if (readFiles && isPlainObject(readData.config)) {
        readData.config = withoutUnreadConservationSeries(readData.config, readFiles, {
          seriesAt: 'config.circularConservation.series', filesAt, stored: storedTables
        }, fileRepairs);
      }
      if (isPlainObject(readData.config)) readData.config = withStoredComparisonPlan(readData.config, readFiles);
      // Python's conversion reads the schema of the request the file stored
      // (its schema-2 records take their CLI labels, OV-2052).
      const upgrade = await upgradeLegacySession(readData, { storedRequestSchema: fileParts.requestRead.storedSchemas[''] });
      if (!options.isCurrent()) return { status: 'canceled' };
      // The file's source facts, which its Session 51 does not say (`sessionSourceFactsOf`).
      // A Session 27-30's Result has no request: what it was drawn with
      // (above) travels with the Results Python sets aside (OV-1953). A
      // Session 31-39's is its request's, which Python's Session 51 holds.
      legacyRead = {
        upgrade, repairs: [...fileRepairs, ...upgrade.warnings],
        sourceFacts: sessionSourceFactsOf(fileDocument.version, isPlainObject(storedDraft)),
        orthogroups,
        featureMetadata,
        layoutRepairs: layoutRead ? layoutRead.repairs : [],
        drawnWith: legacyResult ? fileDrawnWith : null,
        filesAt
      };
    }
    // The document as the file holds it (R4 reads it); a Session 46-50's Linear LOSATP search takes the results of
    // its saved rows, and its files the names Python shows, as a 27-44's do above (OV-3545). Each comes with the
    // rows its readers listed before.
    const { document: storedDocument, repairs: storedRepairs } = legacyRead
      ? { document: readSessionInput(legacyRead.upgrade.document), repairs: legacyRead.repairs }
      : await withSavedProteinResults(fileDocument);
    recordSessionLifecycleEvent('current-session-preflight-start');
    // What Load cannot restore as stored, listed in the dialog before the
    // commit (BA-D25); frozen there, so no step after the commit adds one.
    // A Session 27-44's rows are its readers' and Python's (above).
    /** @type {LoadRepair[]} */
    const repairs = [...storedRepairs];
    // The one read of the document (D1c 2.2): its band's description, repaired, and as its band reads it.
    const document = readSessionDocument(storedDocument);
    repairs.push(...document.repairs);
    const preflight = await preflightSessionImport(storedDocument, document.value, repairs, uncomposedSets, svgs,
      legacyRead?.sourceFacts);
    // Preflight read the receipts against the requests Load read (RK-2).
    const { data } = preflight;
    recordSessionLifecycleEvent('current-session-preflight-end');
    const {
      sourceSessionVersion,
      proteinFrameSource,
      canonicalProjection,
      canonicalProjectionInput,
      restoredConfig,
      projectionResult,
      adoptedCanonicalSession,
      currentResourceTable,
      setCatalogs,
      comparisonClassification,
      unmanagedConfigValidation,
      requestLess,
      settingsOnly,
      upgrade,
      storedDrawingInputs,
      openedDrawingAt,
      projectedDrawingId
    } = preflight;
    if (legacyRead && upgrade) {
      const { resultSetSources } = legacyRead.upgrade;
      upgrade.setSources.forEach((at, drawingId) => {
        const fileAt = resultSetSources.get(drawingId);
        if (fileAt !== undefined) legacyFileSets.set(at, fileAt);
      });
      // The top level ('') holds the opened drawing's set for the stored figure and a Session 27-39's
      // legacy admission; a Session 40-44's committed set is admitted at its Session 51 path (`committedSetAt`).
      const openedFileAt = projectedDrawingId === null ? undefined : resultSetSources.get(projectedDrawingId);
      if (openedFileAt !== undefined) legacyFileSets.set('', openedFileAt);
    }
    /**
     * Where a drawing's draft part is in the file: a Session 51's
     * entry in its list of drawings, a Session 46-50's `modes.<mode>` (OV-1791).
     * @param {string} mode @param {OpenedDrawingPath} at The drawing's place in the file's list.
     */
    const draftPartAt = (mode, at) => (projectedDrawingId !== null ? at.slice(0, -1) : `modes.${mode}`);
    if (restoredConfig && unmanagedConfigValidation) {
      // A stored draft's overrides are read, at the path the file holds
      // them; a request's are checked. The draft loop below reads every
      // other drawing's (OV-1791: one read, one row per fault).
      restoredConfig.unmanagedConfigOverrides = unmanagedConfigValidation.source === 'draft'
        ? await readStoredUnmanagedConfigOverrides(unmanagedConfigValidation,
          `${draftPartAt(unmanagedConfigValidation.mode, openedDrawingAt)}.config.unmanagedConfigOverrides`, repairs)
        : await validateUnmanagedConfigOverrides(unmanagedConfigValidation);
    }
    for (const inputs of storedDrawingInputs.values()) {
      if (inputs.restoredConfig && inputs.requestOverrides) {
        inputs.restoredConfig.unmanagedConfigOverrides = await validateUnmanagedConfigOverrides(inputs.requestOverrides);
      }
    }
    const canonicalSession = projectionResult !== null;
    const currentSchemaSession = sourceSessionVersion >= CURRENT_AUTHORITY_SESSION_MIN_VERSION;
    const committedMode = projectionResult?.renderState.mode;
    const savedCurrentWriterMode = sourceSessionVersion >= TYPED_DRAFT_SESSION_VERSION
      ? data.ui?.mode
      : null;
    const ui = canonicalSession
      ? {
          ...projectionResult.editorMetadata.ui,
          ...projectionResult.artifactState.ui,
          mode: ['circular', 'linear'].includes(savedCurrentWriterMode)
            ? savedCurrentWriterMode
            : committedMode
        }
      : (data.ui || {});
    // The stored Results of a Session 27-39 a Session 51 cannot hold come
    // beside Python's document, for the drawing it opens; they have no
    // catalog, so Save refuses them until one Generate (PD-OI-079).
    const legacyStoredResults = legacyRead && projectedDrawingId !== null
      ? legacyRead.upgrade.storedResults.get(projectedDrawingId) : undefined;
    // What the opened set's Results were drawn with: a Session 27-30's,
    // which Python set aside, at the file's own paths (OV-1953); else the
    // Session's own.
    /** @type {ResultDrawnWith} */
    const drawnWith = legacyStoredResults !== undefined && legacyRead && legacyRead.drawnWith
      ? legacyRead.drawnWith
      : {
          ui, committedMode, invocationMode: null, legend: restoredConfig?.form?.legend,
          plotTitlePosition: restoredConfig?.adv?.plot_title_position, canonical: canonicalSession
        };
    const drawnUi = /** @type {typeof ui} */ (drawnWith.ui);
    const { generatedMode, formIsResultMode } = drawnResultModes(drawnWith);
    // The legend position the shown Result was drawn with (OV-652, BA-D11);
    // when the form is not the Result's, it is that Result's side (OV-964).
    const generatedLegend = drawnUi.generatedLegendPosition
      ? readLegendPositionOfMode(drawnUi.generatedLegendPosition, generatedMode, 'ui.generatedLegendPosition',
        formIsResultMode ? 'legend-position-defaulted' : 'legend-side-defaulted') : null;
    if (generatedLegend) repairs.push(...generatedLegend.repairs);
    // PD-OI-090: each mode's drawing gets its own draft. A Session 46 keeps it
    // in its slice; the committed mode's slice lies over its request's
    // projection (`restoredConfig`, plan 4.1). A Session 27-44 has one flat
    // draft, split below once its edits are migrated.
    // A Session 46 committed mode with a Result: its slice over its request's
    // projection (`restoredConfig`); any other slice over its mode's defaults.
    const committedSliceProjected = canonicalSession && !requestLess && Boolean(restoredConfig);
    /**
     * The restored settings of a drawing Load projects, by drawing ID: the
     * committed set's (`restoredConfig`) and each other Session 51 drawing
     * that holds a request (`storedDrawingInputs`, OV-1786); else null.
     * @param {DrawingId} drawingId
     */
    const projectedConfigOf = (drawingId) => (drawingId === committedSetDrawingId
      ? (committedSliceProjected ? restoredConfig : null)
      : storedDrawingInputs.get(drawingId)?.restoredConfig ?? null);
    /**
     * The per-feature edits of a drawing's request, by drawing ID: the
     * committed set's (its projection) and each other Session 51 drawing
     * that holds a request (`storedDrawingInputs`, OV-1786); else null.
     * @param {DrawingId} drawingId
     * @returns {RequestFeatureEdits | null}
     */
    const requestFeatureEditsOf = (drawingId) => (drawingId === committedSetDrawingId
      ? (projectionResult && !requestLess ? projectionResult.renderState : null)
      : storedDrawingInputs.get(drawingId)?.requestFeatureEdits ?? null);
    /**
     * A drawing's per-feature edits as Load installs them: its draft part's,
     * over its request's where the part has none (OV-220).
     * @param {DrawingId} drawingId
     * @returns {Readonly<Record<string, unknown>>}
     */
    const loadedFeatureEditsOf = (drawingId) => {
      const { slice } = draftPartOf(drawingId);
      const requestEdits = requestFeatureEditsOf(drawingId);
      return requestEdits ? featureEditsOverProjection(slice.features, requestEdits)
        : isPlainObject(slice.features) ? slice.features : {};
    };
    // Any other Session 46-50 slice is stored settings: its track stacks install as saved (R11).
    /** @param {DrawingId} drawingId */
    const isStoredSlice = (drawingId) => projectedConfigOf(drawingId) === null;
    // The 51 document of a Session 46-50 (preflight read each drawing's part
    // of the file as its own entry, found by drawing ID, and where the file
    // holds its saved Result set, `setSources`).
    const upgraded = upgrade.document;
    // The drawings the Load makes and the one it opens: the 51 document's
    // (R17-1/R17-2/R17-7; a Session 27-44's is Python's conversion of it).
    const plan = loadedDrawingPlan(upgraded);
    /**
     * The drawing that takes a Session's part of `mode` the projection reads:
     * a Session 51's opened drawing for its mode, else its 51 document's
     * drawing of that mode; null when the document has no drawing of it (a
     * Load makes none, D-15-120). The one place a Load maps the file's modes
     * to drawing IDs.
     * @param {DiagramMode} mode @returns {DrawingId | null}
     */
    const fileDrawingIdOf = (mode) => {
      const drawings = upgraded ? upgraded.drawings : [];
      const entry = drawings.find((drawing) => drawing.id === projectedDrawingId && drawing.mode === mode)
        ?? drawings.find((drawing) => drawing.mode === mode);
      return entry ? /** @type {DrawingId} */ (entry.id) : null;
    };
    // The drawing of the committed set (the top-level set of a Session 27-50,
    // whose request Load projects; the move gives the generated mode a
    // drawing, else the set is the opened drawing's), and the drawing that
    // takes the file's one Linear part (its comparisons, LOSAT caches and
    // group names), null when the file has no Linear drawing.
    const committedSetDrawingId = projectedDrawingId ?? fileDrawingIdOf(generatedMode) ?? plan.activeDrawingId;
    const linearPartDrawingId = fileDrawingIdOf('linear');
    /**
     * The saved entries of a LOSAT cache field the file wrote into each
     * drawing, by drawing ID (unvalidated): a Session 51's own, the projected
     * drawing's from its view; a Session 27-50's one list, `partDrawingId`'s
     * (none when the file has no drawing of that part; its Circular part's ring entries), each with the manifest Load's
     * preflight validated it with, the drawing's own (D-197): the projected drawing's or the one list's is the file view's (`projectedManifest`).
     * @param {unknown} projectedEntries @param {'losatCache' | 'losatDerivedCache'} field @param {DrawingId | null} partDrawingId @param {unknown} projectedManifest
     * @returns {{ id: DrawingId, entries: unknown, manifest: unknown, ringDrawingId?: DrawingId | null }[]}
     */
    const fileLosatEntriesOf = (projectedEntries, field, partDrawingId, projectedManifest) => (projectedDrawingId !== null && upgraded
      ? [{ id: projectedDrawingId, entries: projectedEntries, manifest: projectedManifest },
          ...upgraded.drawings.filter((entry) => entry.id !== projectedDrawingId).map((entry) => ({
            id: /** @type {DrawingId} */ (entry.id),
            entries: /** @type {UnvalidatedFields<'entries'>} */ (/** @type {Record<string, unknown>} */ (/** @type {unknown} */ (entry))[field])?.entries,
            manifest: entry.proteinIdentityManifest
          }))]
      : partDrawingId === null ? [] : [{ id: partDrawingId, entries: projectedEntries, manifest: projectedManifest, ringDrawingId: fileDrawingIdOf('circular') }]);
    // The conservation hash pairs each loaded request names (D-15-124): those
    // of the conservation entries the file wrote into its drawing (a Session
    // 27-50's one list is its one Circular part's). A drawing without a
    // request installs none.
    /** @type {ReadonlyMap<DrawingId, ConservationPairs>} */
    const loadedConservationPairs = new Map(projectionResult
      ? fileLosatEntriesOf(projectionResult.artifactState.losatCache?.entries, 'losatCache', fileDrawingIdOf('circular'), projectionResult.artifactState.proteinIdentityManifest)
        .map(({ id, entries }) => [id, conservationPairsOfEntries(entries)])
      : []);
    /** @param {DrawingId} drawingId @returns {ConservationPairs} */
    const loadedConservationPairsOf = (drawingId) => loadedConservationPairs.get(drawingId) ?? NO_CONSERVATION_PAIRS;
    /**
     * Each drawing's draft part of a Session 46-50, by drawing ID: its entry's
     * (`drawingDraftPartOf`). A Session 27-44's parts come from its split, below.
     * @type {Map<DrawingId, LoadedDraftPart>}
     */
    const draftParts = new Map();
    if (upgraded) {
      upgraded.drawings.forEach((entry, index) => draftParts.set(/** @type {DrawingId} */ (entry.id), {
        slice: drawingDraftPartOf(entry), at: draftPartAt(entry.mode, drawingSetPath(index))
      }));
    }
    /** @param {DrawingId} drawingId @returns {LoadedDraftPart} */
    const draftPartOf = (drawingId) => /** @type {LoadedDraftPart} */ (draftParts.get(drawingId));
    /**
     * A Session 46-50 drawing's draft config: its restored settings when Load
     * projects it (`projectedConfigOf`), else its slice over its mode's defaults.
     * @param {DrawingId} drawingId
     */
    const sliceDraftConfigOf = (drawingId) => projectedConfigOf(drawingId)
      ?? overlayModeSliceConfig(null, draftPartOf(drawingId).slice.config);
    /** @param {DrawingId} drawingId @returns {Record<string, any> | null} */
    const draftConfigOf = (drawingId) => withoutOlderWindowLosatFilenames(sliceDraftConfigOf(drawingId), storedDocument.version).config;
    // Each mode's input type (OV-594): the stored one, else its request's
    // (which wins without a row over a stored value of no type), else GenBank.
    // (A settings-only Session's projection holds its own `ui` type.)
    const requestInputField = !requestLess && canonicalProjection?.inputType
      ? (canonicalProjection.mode === 'linear' ? 'lInputType' : 'cInputType') : null;
    /** @param {'cInputType' | 'lInputType'} field */
    const requestInputTypeWins = (field) => field === requestInputField && readSessionInputType(ui[field]).lost;
    /** @param {'cInputType' | 'lInputType'} field @returns {string} */
    const inputTypeOf = (field) => drawingInputTypeOf(ui[field],
      field === requestInputField ? /** @type {string} */ (canonicalProjection?.inputType) : null);
    const inputTypes = { cInputType: inputTypeOf('cInputType'), lInputType: inputTypeOf('lInputType') };
    // Where the input files are in the file: a Session 27-44's are where its first reading read them (OV-4538).
    const filesAt = legacyRead ? legacyRead.filesAt : canonicalSession ? `${openedDrawingAt}webFiles.bindings` : 'files';
    // A Session 27-44's files were read with their rows before Python
    // converted them (D-15-139); its Session 51's are read with none.
    /** @type {LoadRepair[]} */
    const fileRows = legacyRead ? [] : repairs;
    /** How this Load's files are read (`loadFiles`): the opened drawing's record inputs as its answer says. @type {LoadFilesReading} */
    const fileReading = { adoptCanonicalPayloads: currentSchemaSession, resolveRecordInputs: !settingsOnly, repairs: fileRows, legacyRecordPositions: !versionHoldsDrawings(fileDocument.version) };
    recordSessionLifecycleEvent('session-candidate-files-start');
    // The files the Load projects: a Session 51's opened drawing's, else the
    // file's one set of a Session 27-50, whose drawings each take their
    // mode's part (`installLiveFileState`).
    const filesDrawingId = projectedDrawingId ?? linearPartDrawingId;
    const projectedFiles = loadFiles(canonicalSession ? projectionResult.restoredFiles : data.files,
      filesDrawingId === null ? null : draftConfigOf(filesDrawingId), inputTypes.cInputType, filesAt, { ...fileReading, circularRequest: canonicalSession && !requestLess && committedMode === 'circular' });
    /**
     * Every other Session 51 drawing's own files, by drawing ID (B2d-3a-2), its record inputs as its own answer says
     * (OV-4854); a drawing the document lacks has none (D-15-105 (5)).
     * @type {Map<DrawingId, ReturnType<typeof loadFiles>>}
     */
    const storedFiles = new Map((upgraded && projectedDrawingId !== null ? upgraded.drawings : []).flatMap((entry, index) => {
      const inputs = storedDrawingInputs.get(/** @type {DrawingId} */ (entry.id));
      return inputs ? [[/** @type {DrawingId} */ (entry.id), loadFiles(inputs.files, draftConfigOf(/** @type {DrawingId} */ (entry.id)),
        inputs.inputType, `${drawingSetPath(index)}webFiles.bindings`, { ...fileReading, resolveRecordInputs: !drawingSettingsOnly(storedDrawingInputs, settingsOnly, /** @type {DrawingId} */ (entry.id)), circularRequest: inputs.circularRequest })]] : [];
    }));
    const noFiles = projectedDrawingId === null ? projectedFiles : loadFiles(null, null, 'gb', filesAt, fileReading);
    /** @param {DrawingId} drawingId @returns {ReturnType<typeof loadFiles>} The drawing's files, by its ID. */
    const filesOf = (drawingId) => (projectedDrawingId === null || drawingId === projectedDrawingId
      ? projectedFiles : storedFiles.get(drawingId) ?? noFiles);
    recordSessionLifecycleEvent('session-candidate-files-end');
    const importedResults = legacyStoredResults ?? (canonicalSession
      ? projectionResult.artifactState.results
      : data.results);
    const logicalImportedResults = storedLogicalResults(importedResults);
    const storedEditorState = canonicalSession
      ? projectionResult.artifactState.editorState
      : data.editorState;
    /** @type {ReturnType<typeof featureStateFromCatalog> | null} */
    let currentCatalogFeatureState = null;
    let validatedSessionCatalog = currentSchemaSession
      ? projectionResult?.validatedFeatureCatalog || null
      : null;
    let restoredEditorState = storedEditorState;
    if (currentSchemaSession && validatedSessionCatalog) {
      currentCatalogFeatureState = featureStateFromCatalog(
        validatedSessionCatalog,
        { mode: committedMode }
      );
    }

    const artifactFeatureState = canonicalSession
      ? currentSchemaSession
        ? { ...projectionResult.artifactState.features }
        : cloneJsonData(projectionResult.artifactState.features)
      : {};
    if (currentSchemaSession) {
      RESULT_FEATURE_METADATA_FIELDS.forEach((field) => delete artifactFeatureState[field]);
    }
    // The Results Python set aside keep the file's feature metadata (OV-1958).
    if (legacyStoredResults !== undefined && legacyRead) Object.assign(artifactFeatureState, legacyRead.featureMetadata);
    let features = splitLegacyFeatureVisibilityRules(canonicalSession
      ? featureEditsOverProjection({ ...(currentCatalogFeatureState || {}), ...artifactFeatureState },
        projectionResult.renderState)
      : (data.features || {}));
    // A saved Result is laid out at its committed legend and title sides.
    const committedLayout = canonicalProjection?.layoutPreferences
      ? resolveActiveLayoutPreference(
          canonicalProjection.layoutPreferences,
          canonicalProjection.mode,
          Boolean(canonicalProjection.config?.form?.multi_record_canvas)
        )
      : null;
    // The composition and stroke owners transform an older Session's Result
    // through the composition root's port (R13); this module passes data only.
    /** @type {LegacyResultSvgTransform} */
    const transformLegacyResultSvg = options.transformLegacyResultSvg;
    // A Result of `mode`; `composition` is the legacy composition of the
    // committed set (null for the other set, which has none).
    // A Result's set is the top-level one (`results`) or the other mode's.
    /** @param {'circular' | 'linear'} mode @param {LegacyResultSvgData['composition']} composition @param {ResultSetPath} at */
    const loadedResultTransform = (mode, composition, at) => (/** @type {SVGSVGElement} */ svg) => {
      return admittedOrUncomposed(at, () => {
        const legendGroupsChanged = composition ? normalizeLegacyLegendEntryGroups(svg) : false;
        const legacyResultChanged = transformLegacyResultSvg(svg, { composition, mode, repairs, path: `${at}results` });
        return legendGroupsChanged || legacyResultChanged;
      });
    };
    /** @param {'circular' | 'linear'} mode @param {LegacyResultSvgData['composition']} composition @param {ResultSetPath} at @returns {LegacyResultNormalization | null} */
    const loadedResultNormalization = (mode, composition, at) => (transformLegacyResultSvg
      ? {
          transform: loadedResultTransform(mode, composition, at),
          applies: (content) => transformLegacyResultSvg.appliesToContent(content, mode, Boolean(composition))
        }
      : null);
    // The side a Session 31+ stored for the mode, or that a Session 27-30
    // stored in its form, read through the Result's mode (OV-671); a side
    // outside it is listed when a Result is drawn with it (BA-D26). The form
    // of a Session 27-30 saved after a mode switch is the shown mode's: its
    // Result was drawn with `ui.generatedLegendPosition` (OV-677), read as a
    // drawn side (blank is none) and listed once, above, and its mode's title
    // side, which 0.13.0 saved in `ui` (OV-969).
    const legacyDrawnSide = formIsResultMode
      ? readDrawnLegendSideOfMode(drawnWith.legend, generatedMode, 'config.form.legend')
      : { value: drawnLegendSideOfMode(drawnUi.generatedLegendPosition, generatedMode), repairs: [] };
    /** @type {string} */
    const savedTitleSideOfResultMode = generatedMode === 'circular'
      ? readGeneratedCircularPlotTitlePosition(drawnUi.generatedCircularPlotTitlePosition, drawnUi).value
      : drawnUi.linearPlotTitlePosition ? normalizeLinearPlotTitlePosition(drawnUi.linearPlotTitlePosition) : 'none';
    if (!committedLayout && logicalImportedResults.length > 0) repairs.push(...legacyDrawnSide.repairs);
    /** @type {LegacyResultSvgData['composition']} */
    const committedLegacyComposition = {
      legendSide: committedLayout?.legend ?? legacyDrawnSide.value,
      titleSide: committedLayout?.plotTitlePosition
        || (formIsResultMode ? (typeof drawnWith.plotTitlePosition === 'string' ? drawnWith.plotTitlePosition : null)
          : savedTitleSideOfResultMode) || 'none',
      userDeltas: {
        primary: drawnUi.diagramOffset ? [drawnUi.diagramOffset.x, drawnUi.diagramOffset.y] : null,
        legend: drawnUi.legendCurrentOffset
          ? [drawnUi.legendCurrentOffset.x, drawnUi.legendCurrentOffset.y]
          : null,
        lengthBar: drawnUi.lengthBarUserOffset
          ? [drawnUi.lengthBarUserOffset.x, drawnUi.lengthBarUserOffset.y]
          : null,
        title: drawnUi.plotTitleUserOffset
          ? [drawnUi.plotTitleUserOffset.x, drawnUi.plotTitleUserOffset.y]
          : null
      }
    };
    const transformRestoredSessionSvg = loadedResultTransform(generatedMode, committedLegacyComposition, '');

    recordSessionLifecycleEvent('svg-admission-start');
    // The loaded Results carry the feature types of the request that becomes
    // the committed request below (R13). An older Session adopts no catalog,
    // so its Features list lists what each Result renders and reads none.
    const selectedFeatureTypes = currentSchemaSession
      ? adoptedCanonicalSession?.renderRequest?.diagramOptions?.selectedFeaturesSet
      : null;
    // The rule rows are keyed in what each saved Result draws: its features in their catalog (a Session without
    // one, older than 40, has none here; it holds no rule of the type color value, so no key reads them), Python's
    // rows its SVG holds, in the palette the Results were drawn with (`ui`).
    const committedResultUi = logicalImportedResults.length > 0 ? ui : null;
    const committedSavedEdits = savedResultEdits(
      data, generatedMode, data.editorState, sourceSessionVersion, upgrade.sourceFacts, savedDrawnResults(
        logicalImportedResults,
        currentCatalogFeatureState ? currentCatalogFeatureState.renderedFeaturesByResult : null,
        storedFeatureColors(draftConfigOf(committedSetDrawingId), committedResultUi), svgs
      ), draftConfigOf(committedSetDrawingId)?.rules, storedTypeColors(draftConfigOf(committedSetDrawingId), committedResultUi)
    );
    // Where the file holds the committed set: a Session 51's opened drawing's own entry, a Session 46-50's top
    // level; a Session 27-44's maps through `legacyFileSets`.
    const committedSetAt = upgrade.setSources.get(committedSetDrawingId) ?? '';
    const committedDisplayChecks = loadedDisplayChecks(options.transformLegacyResultSvg, draftPartOf(committedSetDrawingId).slice);
    const committedImportedResults = currentSchemaSession && validatedSessionCatalog
      ? admittedSetResults(committedSetAt, logicalImportedResults, {
          featureCatalog: validatedSessionCatalog, mode: committedMode, selectedFeatureTypes,
          savedEdits: committedSavedEdits,
          legacy: loadedResultNormalization(generatedMode, committedLegacyComposition, '')
        }, committedDisplayChecks)
      // A Session 27-39's set, or a Session 40+'s whose catalog Load cannot read: the same display checks; a
      // set they refuse drops where the file holds it (the top level of a Session 27-39, `committedSetAt` else).
      : admittedOrUncomposed(currentSchemaSession ? committedSetAt : '', () => admitLegacyImportedResults(
          createLegacyImportResultSource(logicalImportedResults),
          { transformSvg: transformRestoredSessionSvg, selectedFeatureTypes, displayChecks: committedDisplayChecks }
        ));
    recordSessionLifecycleEvent('svg-admission-end');
    /** @type {DiagramMode} The mode of the drawing the Load opens. */
    const shownMode = /** @type {LoadedDrawing} */ (plan.drawings.find((drawing) => drawing.id === plan.activeDrawingId)).mode;
    // Every other drawing with a saved Result set, read from its own entry of
    // the 51 document: its request, Results, editor state, `ui` and run
    // metadata, and the catalog preflight read where the file holds the set
    // (found by the drawing's ID); a set without one does not load.
    /** @type {{ drawing: DrawingIdentity, mode: DiagramMode, at: ResultSetPath, catalog: FeatureCatalog, set: LoadedResultSet, webFiles: unknown }[]} */
    const storedSets = [];
    upgraded.drawings.forEach((entry) => {
      const { renderRequest } = entry;
      if (entry.id === committedSetDrawingId || !renderRequest || entry.results.length === 0) return;
      const at = upgrade.setSources.get(entry.id);
      const catalog = at === undefined ? null : setCatalogs.get(at);
      if (at === undefined || !catalog) return;
      // Each Result is read as a stored one (`normalizeLogicalResults`).
      const results = /** @type {Record<string, unknown>[]} */ (entry.results);
      const set = { ...entry, renderRequest, results };
      // The set's request metadata is its own drawing's, read as the opened
      // drawing's is (`drawingViewOf`), never the opened drawing's (OV-1872).
      const { webFiles } = drawingViewOf(upgraded, entry);
      storedSets.push({ drawing: { id: /** @type {DrawingId} */ (entry.id), mode: entry.mode }, mode: entry.mode, at, catalog, set, webFiles });
    });
    // Each set's History byte estimate: its share of the decompressed file,
    // split by the size of its Results (a serialization of a set only to
    // size it costs about 20 ms for a Vibrio-size set).
    /** @param {unknown} setResults */
    const resultCharacters = (setResults) => (Array.isArray(setResults) ? setResults : [])
      .reduce((sum, result) => sum + String(result?.content || '').length, 0);
    const allResultCharacters = Math.max(1, storedSets.reduce((sum, { set }) => sum + resultCharacters(set.results), resultCharacters(data.results)));
    /** @param {LoadedResultSet} set */
    const setCharactersOf = (set) => Math.round(candidate.characters * resultCharacters(set.results) / allResultCharacters);
    const topSetCharacters = Math.max(0, candidate.characters - storedSets.reduce((sum, { set }) => sum + setCharactersOf(set), 0));
    const slotOptions = {
      resources: data.resources, resourceTable: currentResourceTable, webFiles: openedDrawingWebFiles(sourceSessionVersion, upgraded, committedSetDrawingId, data.webFiles)
    };
    /** @type {Map<DrawingId, SavedResultEdits>} Each drawing's saved Result edits, by drawing ID. */
    const savedEditsOf = new Map([[committedSetDrawingId, committedSavedEdits]]);
    /** @type {ArtifactSlot[]} */
    const storedSetSlots = [];
    for (const { drawing, mode, at, catalog, set, webFiles } of storedSets) {
      // The drawing's own draft part, found by its ID.
      const savedEdits = savedResultEdits({ modes: { [mode]: draftPartOf(drawing.id).slice } }, mode, set.editorState,
        sourceSessionVersion, upgrade.sourceFacts, savedDrawnResults(
          set.results,
          featureStateFromCatalog(catalog, { mode }).renderedFeaturesByResult,
          storedFeatureColors(draftConfigOf(drawing.id), setResultUi(set)), svgs
        ), draftConfigOf(drawing.id)?.rules, storedTypeColors(draftConfigOf(drawing.id), setResultUi(set)));
      savedEditsOf.set(drawing.id, savedEdits);
      storedSetSlots.push(buildLoadedArtifactSlot(set, {
        ...slotOptions,
        webFiles,
        drawing,
        at,
        featureCatalog: catalog,
        admittedResults: admittedSetResults(at, storedLogicalResults(set.results), {
          featureCatalog: catalog, mode, selectedFeatureTypes: set.renderRequest.diagramOptions?.selectedFeaturesSet,
          savedEdits, legacy: loadedResultNormalization(mode, null, at)
        }, loadedDisplayChecks(options.transformLegacyResultSvg, draftPartOf(drawing.id).slice)),
        savedEdits,
        repairs,
        retainedBytes: setCharactersOf(set) * 2,
        conservationPairs: loadedConservationPairsOf(drawing.id)
      }));
    }
    // The rule rows of each drawing whose keys the reading of its saved
    // captions changes (F2): its Result set's, else over no generated rows
    // and no drawn feature (a drawing without a Result draws none).
    /** @param {DrawingId} drawingId @returns {ReadonlyMap<PythonLegendKey, PythonLegendKey>} */
    const legendRekeysOf = (drawingId) => savedEditsOf.get(drawingId)?.legendRekeys
      ?? savedLegendRekeys(draftConfigOf(drawingId)?.rules, { originalOrder: [] },
        withoutSavedResults(storedFeatureColors(draftConfigOf(drawingId), null)));
    // The `ui` saved with a drawing's Results (`storedPalette`): the committed set's, a stored set's; none without.
    /** @param {DrawingId} drawingId @returns {SavedPaletteFields | null} */
    const resultUiOf = (drawingId) => (drawingId === committedSetDrawingId ? committedResultUi
      : setResultUi(storedSets.find((stored) => stored.drawing.id === drawingId)?.set));
    // The slot the Load opens: the shown drawing's set when it is not the committed one.
    const openingSlot = storedSetSlots.find((slot) => slot.drawingId === plan.activeDrawingId) ?? null;

    /** @type {Record<string, any> | null} */
    let legacyFeatureRecoveryPlan = null;
    const legacyFeatureSnapshot = {
      mode: generatedMode, cInputType: projectedFiles.target.cInputType.value,
      lInputType: inputTypes.lInputType, files: projectedFiles.target.files,
      linearSeqs: projectedFiles.linearSeqs, circularSources: projectedFiles.circularSources, results: committedImportedResults,
      selectedResultIndex: ui.selectedResultIndex || 0,
      featureState: features, editorState: restoredEditorState
    };
    // A Session 27-39's Results have no catalog: their features are read
    // again from the file's sources (B50). They are the Results Python sets
    // aside for the drawing that opens (OV-1958).
    if (legacyStoredResults !== undefined) {
      // The plan reads the opened drawing's own edits and strokes: Python's
      // split put them in its draft part (OV-2000).
      const recoveredFeatures = { ...features, ...loadedFeatureEditsOf(committedSetDrawingId) };
      const recoveredEditor = draftPartOf(committedSetDrawingId).slice.editorState;
      try {
        legacyFeatureRecoveryPlan = await buildSessionFeatureRecoveryPlan(/** @type {any} */ ({
          snapshot: {
            ...legacyFeatureSnapshot,
            featureState: recoveredFeatures,
            editorState: { ...restoredEditorState, featureStrokes: isPlainObject(recoveredEditor) ? recoveredEditor.featureStrokes : undefined }
          },
          // A rule list is the manual rules or none (a value of another kind
          // serialized as no rule).
          featureVisibilityTsv: serializeFeatureVisibilityRules(
            Array.isArray(recoveredFeatures.featureVisibilityManualRules) ? recoveredFeatures.featureVisibilityManualRules : []
          )
        }));
      } catch (error) {
        legacyFeatureRecoveryPlan = { status: 'failed', warningParts: normalizeCaughtError(error).summaryParts };
      }
      // The Features card says why after the Load (`applySessionFeatureRecoveryPlan`).
      if (legacyFeatureRecoveryPlan?.status === 'unrecoverable' || legacyFeatureRecoveryPlan?.status === 'failed') {
        repairs.push(loadRepair({ code: 'feature-recovery-failed', path: 'features', effect: 'dropped' }));
      }
      // The saved rows Load installs, each under its drawn record (OV-4434): the rows of a Load that does not read the
      // sources again. Rows the plan read again replace them (`applySessionFeatureRecoveryPlan`).
      features = withSavedDrawnRecordIndexes(features, generatedMode);
    }
    // Each drawing's draft (PD-OI-090, plan 4.1) is its part of the 50
    // document (a Session 27-44's part is Python's conversion of it).
    const appUi = isPlainObject(data.ui) ? data.ui : {};
    const sessionCliOptions = data.cliOptions;
    // Each drawing's draft, by drawing ID: its settings (its part over its
    // committed projection) and its editor edits, read here so what they
    // lose is listed.
    /** @type {Map<DrawingId, LoadedDraft>} */
    const drafts = new Map();
    /** @param {DrawingId} drawingId @returns {LoadedDraft} */
    const draftOf = (drawingId) => /** @type {LoadedDraft} */ (drafts.get(drawingId));
    // The layout of the committed request (a Session 46 slice without its
    // own slot takes it).
    const projectedLayout = canonicalSession ? canonicalProjection?.layoutPreferences : null;
    // The layout a drawing's request sets: the committed set's projection, or
    // another Session 51 drawing's own (OV-2493); null without a request.
    /** @param {DrawingId} id @returns {StoredLayoutPreferences | null} */
    const requestLayoutOf = (id) => (id === committedSetDrawingId
      ? projectedLayout : storedDrawingInputs.get(id)?.layoutPreferences) ?? null;
    /** @type {Map<DrawingId, SettingsContainers>} */
    const installedSettings = new Map();
    // The legend positions of the drafts' layouts: a Session 46 slice holds
    // its mode's slot; a Session 27-44 keeps one set in `ui`, read before
    // Python converts it (OV-652).
    if (legacyRead) repairs.push(...legacyRead.layoutRepairs);
    plan.drawings.forEach(({ id, mode }) => repairs.push(...storedLegendPositionRepairs(draftPartOf(id).slice.ui, `${draftPartOf(id).at}.ui`, {
      slotOf: mode, projected: requestLayoutOf(id) !== null
    })));
    for (const { id, mode } of plan.drawings) {
      const { draft, settings } = await readStoredDrawingDraft({
        id, mode, part: draftPartOf(id), config: sliceDraftConfigOf(id), legendRekeys: legendRekeysOf(id), resultUi: resultUiOf(id),
        listedOrderEdited: savedEditsOf.get(id)?.listedOrderEdited ?? false, files: filesOf(id),
        storedConservationBlasts: canonicalSession ? null : /** @type {UnvalidatedFields<'c_conservation_blasts'>} */ (data.files)?.c_conservation_blasts,
        resolveTrackPlacements: legacyRead === null && !isStoredSlice(id),
        validatedConfig: unmanagedConfigValidation ? restoredConfig : null,
        sourceSessionVersion, sliceVersion: storedDocument.version, converted: legacyRead !== null
      }, repairs);
      installedSettings.set(id, settings);
      drafts.set(id, draft);
    }
    // What each drawing's Depth fit drops (B45): it runs on the restored files, unless the drawing loads settings only.
    plan.drawings.filter(({ id }) => !drawingSettingsOnly(storedDrawingInputs, settingsOnly, id)).forEach(({ id, mode }) => repairs.push(...depthFitRepairs(mode,
      /** @type {SettingsContainers} */ (installedSettings.get(id)), draftPartOf(id).slice.config?.adv, {
      at: `${pathIn(draftPartOf(id).at, 'config')}.adv`,
      resolveTrackPlacements: !isStoredSlice(id),
      // `applyFiles` restored the bound Circular Depth slots (by record, or one row).
      circularFiles: /** @type {DepthFileSlots | DepthFileSlots[]} */ (/** @type {{ c_depth?: unknown }} */ (filesOf(id).target.files).c_depth),
      // A loaded row's Depth value is the deserialized file list, read as its slots.
      linearRows: filesOf(id).linearSeqs.map((seq) => depthFileSlotsFromValue(/** @type {DepthFileSlots} */ (seq.depth)))
    })));
    // The app settings Load reads from `ui` (B36, B43), and a drawing's
    // pending palette, which Instant Preview drops (B44): the drafts apply in
    // SLICE_MODES order, each over the Instant Preview the one before left.
    // A boolean Instant Preview of an older draft wins over `ui`'s.
    const draftInstantPreview = (appUi !== ui && typeof appUi.paletteInstantPreviewEnabled === 'boolean')
      || plan.drawings.some(({ id }) => typeof draftOf(id).config.paletteInstantPreviewEnabled === 'boolean');
    repairs.push(
      ...sessionUiFieldRepairs({
        ...ui,
        ...(draftInstantPreview ? { paletteInstantPreviewEnabled: undefined } : {}),
        // The request's input type wins over a stored one of no type.
        ...Object.fromEntries(/** @type {const} */ (['cInputType', 'lInputType']).filter(requestInputTypeWins).map((field) => [field, undefined]))
      }, 'ui'),
      ...losatExecutionRepairs(appUi.losatExecution, 'ui.losatExecution', { own: true }),
      ...valueRepairs(readRichFeaturePopup, appUi.richFeaturePopup, 'ui.richFeaturePopup', 'ui.richFeaturePopup')
    );
    let instantPreview = Boolean(typeof appUi.paletteInstantPreviewEnabled === 'boolean'
      ? appUi.paletteInstantPreviewEnabled : ui.paletteInstantPreviewEnabled);
    for (const { id } of plan.drawings) {
      const { config } = draftOf(id);
      const { slice, at } = draftPartOf(id);
      if (typeof config.paletteInstantPreviewEnabled === 'boolean') instantPreview = config.paletteInstantPreviewEnabled;
      const pendingPalette = pendingPaletteName(slice.ui);
      const pendingPath = pathIn(at, 'ui');
      if (pendingPalette && instantPreview) {
        repairs.push(loadRepair({ code: 'pending-palette-dropped', path: `${pendingPath}.pendingPaletteName`, effect: 'dropped', label: pendingPalette }));
      } else if (pendingPalette) {
        // The pending palette's colors apply with it.
        repairs.push(...valueRepairs(readPaletteColors, slice.ui.pendingPaletteColors, `${pendingPath}.pendingPaletteColors`));
      }
    }
    // The similarity groups' state Load installs; a name or description edit
    // of a group it does not hold is dropped and listed (B47). The group
    // names are the projected Session 51 drawing's, else the file's Linear
    // part's; a file without a Linear drawing has none.
    const groupNamesDrawingId = projectedDrawingId ?? linearPartDrawingId;
    /** @param {DrawingId | null} id */
    const groupNamesOf = (id) => {
      const webEdits = id === null ? null : draftOf(id).config.webEdits;
      return {
        orthogroupNameOverrides: webEdits?.orthogroupNameOverrides || {},
        orthogroupDescriptionOverrides: webEdits?.orthogroupDescriptionOverrides || {}
      };
    };
    const loadedOrthogroupState = canonicalSession
      ? {
          ...projectionResult.artifactState.orthogroupState,
          ...groupNamesOf(groupNamesDrawingId),
          ...(currentCatalogFeatureState
            ? { groups: currentCatalogFeatureState.orthogroups }
            : {}),
          // A Session 27-39's groups travel with its set-aside Results (D-15-137).
          ...(legacyStoredResults && legacyRead ? { groups: legacyRead.orthogroups } : {})
        }
      : data.orthogroupState && typeof data.orthogroupState === 'object'
        ? data.orthogroupState
      : {
          groups: [],
          selectedOrthogroupId: features.selectedOrthogroupId,
          selectedOrthogroupAlignmentFeature: features.selectedOrthogroupAlignmentFeature,
          orthogroupNameOverrides:
            features.orthogroupNameOverrides ||
            /** @type {UnvalidatedFields<'webEdits', UnvalidatedFields<'orthogroupNameOverrides'>>} */ (data.config)
              ?.webEdits?.orthogroupNameOverrides ||
            {},
          orthogroupDescriptionOverrides:
            features.orthogroupDescriptionOverrides ||
            /** @type {UnvalidatedFields<'webEdits', UnvalidatedFields<'orthogroupDescriptionOverrides'>>} */ (data.config)
              ?.webEdits?.orthogroupDescriptionOverrides ||
            {}
      };
    {
      const groupIds = new Set(orthogroupIdsOf(loadedOrthogroupState.groups));
      const editsPath = canonicalSession
        ? `${pathIn(groupNamesDrawingId === null ? '' : draftPartOf(groupNamesDrawingId).at, 'config')}.webEdits`
        : (isPlainObject(data.orthogroupState) ? 'orthogroupState' : 'features');
      groupNameRepairs(loadedOrthogroupState, groupIds, editsPath, repairs);
    }
    // Each other Session 51 drawing's group names, of the groups its own
    // Result holds (its slot's), installed in it by drawing ID.
    const storedGroupNames = (projectedDrawingId === null ? [] : plan.drawings).filter(({ id }) => id !== projectedDrawingId)
      .map(({ id }) => {
        const names = groupNamesOf(id);
        const groupIds = new Set(orthogroupIdsOf(storedSetSlots.find((slot) => slot.drawingId === id)?.values.orthogroups));
        groupNameRepairs(names, groupIds, `${pathIn(draftPartOf(id).at, 'config')}.webEdits`, repairs);
        return { id, names, groupIds };
      });
    // The LOSAT caches and the protein identity manifest Load drops are
    // computed again by the next comparison: no dialog row (Q1, B46).
    const cacheSource = canonicalSession ? projectionResult.artifactState : data;
    const loadedProteinManifest = cacheSource.proteinIdentityManifest;
    const loadedProteinManifestValid = validateProteinIdentityManifest(loadedProteinManifest);
    /** @type {[string, number][]} */
    const droppedCacheEntries = [
      ['losatCache.entries', (Array.isArray(cacheSource.losatCache?.entries) ? cacheSource.losatCache.entries : [])
        .filter((/** @type {unknown} */ entry) => savedLosatCacheEntryKind(entry) === 'dropped').length],
      ['losatDerivedCache.entries', readLosatDerivedCache(cacheSource.losatDerivedCache?.entries, { adoptCurrent: true }).dropped],
      // A manifest the file holds (the projection reads an absent one as empty).
      ['proteinIdentityManifest', !loadedProteinManifestValid && data.proteinIdentityManifest != null
        && !(isPlainObject(data.proteinIdentityManifest) && !Object.keys(data.proteinIdentityManifest).length) ? 1 : 0]
    ];
    droppedCacheEntries.forEach(([path, count]) => {
      if (count) repairs.push(loadRepair({ code: 'cache-entry-dropped', path, effect: 'dropped', count }));
    });
    // The committed set, built like every other drawing's set, waits in its
    // drawing when the Session opens on another drawing. The stash starts
    // again with the loaded Session. Its editor state is the one read above.
    const committedSetSlot = openingSlot && validatedSessionCatalog
      ? buildLoadedArtifactSlot({
          renderRequest: data.renderRequest,
          results: data.results,
          editorState: data.editorState,
          ui,
          runMetadata: projectionResult?.artifactState?.runMetadata, proteinIdentityManifest: loadedProteinManifest
        }, {
          ...slotOptions,
          featureCatalog: validatedSessionCatalog,
          admittedResults: committedImportedResults,
          retainedBytes: topSetCharacters * 2,
          repairs: null,
          at: '',
          drawing: { id: committedSetDrawingId, mode: generatedMode },
          conservationPairs: loadedConservationPairsOf(committedSetDrawingId)
        })
      : null;
    // The saved Result's editor edits: a Session 39 or older is read here,
    // so what its reading loses is listed.
    const artifactEditorState = currentSchemaSession ? restoredEditorState : normalizeEditorStateData(restoredEditorState, {
      repairs, path: 'editorState', sessionVersion: sourceSessionVersion
    });
    recordSessionLifecycleEvent('session-candidate-prepared');
    // BA-D25: what the candidate could not restore is listed before anything
    // changes; Cancel leaves the settings, Results, inputs, History and screen
    // as they are.
    Object.freeze(repairs);
    // R4: a file of which Load restores nothing is refused (every producer ran; nothing is committed).
    if (restoresNothing(storedDocument, repairs)) throw SESSION_FIELDS_ERROR();
    // One record per place in the file and reading (OV-765).
    const listedRepairs = Object.freeze(distinctLoadRepairs(repairs));
    const repairDialog = describeLoadRepairs(listedRepairs);
    if (repairDialog) {
      const confirmLoadRepairs = /** @type {ConfirmLoadRepairs} */ (options.confirmLoadRepairs);
      if (!await confirmLoadRepairs(repairDialog) || !options.isCurrent()) return { status: 'canceled' };
    }
    // Custom fonts (receipt 〔読み込むとき〕): a font either drawing names that
    // this page cannot draw asks before anything is replaced; Cancel loads nothing.
    // It asks after the repair list, so a Cancel there loads no font either.
    /** @type {SessionFontConfirmation | undefined} */
    const confirmSessionFonts = options.confirmSessionFonts;
    // The fonts are asked in the file's mode order (Circular, then Linear), as 0.14.0 asked them,
    // for each mode the file has a drawing of.
    if (confirmSessionFonts && !await confirmSessionFonts(SLICE_MODES.flatMap((mode) => {
      const drawingId = fileDrawingIdOf(mode);
      return drawingId === null ? [] : [draftOf(drawingId).config.adv?.font_family];
    }))) {
      return { status: 'canceled' };
    }
    // The admitted candidate is still private. Let the browser handle input
    // after SVG sanitation, before the one atomic live-state transaction.
    await new Promise((resolve) => setTimeout(resolve, 0));
    if (!options.isCurrent()) return { status: 'canceled' };
    rollbackSnapshot = captureSessionImportSnapshot(/** @type {SessionLoadOptions} */ (options).shownDrawing().id);
    rollbackExtensionSnapshot = rollbackState.capture();
    commitStarted = true;
    state.semanticFileWatchersSuppressed.value = true;
    const { drawings: committed, shown: shownDrawing } = commitLoadedDrawings(plan);
    // The History router's members follow the store at once: the shown drawing may be one the page did not hold.
    rollbackState.replaceHistoryMembers(state.drawingTabs.value.map((tab) => tab.id));
    resetSessionProject();
    // Each committed drawing takes a new drawing's settings of its mode, its
    // default palette colors included (a new drawing state has none), before
    // its part of the file installs over them; the shown artifact takes the
    // shown drawing's palette (the Results are cleared above).
    const committedDrawing = state.drawingOf(committedSetDrawingId);
    committed.filter((drawing) => drawing !== shownDrawing).forEach((drawing) => resetDrawingSettings(state, drawing));
    const artifact = resetDrawingSettings(state, shownDrawing);
    state.appliedPaletteName.value = artifact.appliedPaletteName;
    state.appliedPaletteColors.value = artifact.appliedPaletteColors;
    if (currentSchemaSession) {
      setCommittedCanonicalSession(openedCommittedSession(adoptedCanonicalSession, slotOptions.webFiles, data.webFiles), loadedConservationPairsOf(committedSetDrawingId));
      activeSessionResourceTable = currentResourceTable;
    }
    state.sessionTitle.value = canonicalSession
      ? projectionResult.documentMetadata.title
      : (typeof data.title === 'string' ? data.title : '');
    state.downloadDpi.value = readDownloadDpi(ui.downloadDpi).value;
    // Suppressed mode watchers observe only the complete admitted document.
    state.autoLabelReflowEnabled.value = Boolean(ui.autoLabelReflow);
    // A Session 27-44 draft's boolean Instant Preview wins over its `ui` (plan 4.2).
    state.paletteInstantPreviewEnabled.value = Boolean(
      typeof appUi.paletteInstantPreviewEnabled === 'boolean'
        ? appUi.paletteInstantPreviewEnabled : ui.paletteInstantPreviewEnabled
    );
    state.featurePanelTab.value = readFeaturePanelTab(ui.featurePanelTab).value;
    state.generatedDrawingId.value = committedSetDrawingId;
    if (generatedLegend) state.generatedLegendPosition.value = generatedLegend.value;
    state.generatedMultiRecordCanvas.value = Boolean(drawnUi.generatedMultiRecordCanvas);
    state.generatedCircularPlotTitlePosition.value = readGeneratedCircularPlotTitlePosition(drawnUi.generatedCircularPlotTitlePosition, drawnUi).value;

    /**
     * A drawing's edits and draft as its install reads them: for the drawing
     * that opens a Session 27-39, the fills and strokes its feature recovery
     * moved onto the features it read again, over its draft part's (OV-2000).
     * @param {DrawingId} drawingId
     * @param {Readonly<Record<string, unknown>>} features
     * @param {LoadedDraft} draft
     */
    const withRecoveredPaint = (drawingId, features, draft) => {
      const recovery = legacyFeatureRecoveryPlan;
      if (drawingId !== committedSetDrawingId || !recovery || !RECOVERED_PLAN_STATUSES.has(recovery.status)) {
        return { features, ...draft };
      }
      return {
        features: recovery.recoveredFeatureState
          ? { ...features, featureColorOverrides: recovery.recoveredFeatureState.featureColorOverrides } : features,
        config: draft.config,
        editorState: recovery.migratedEditorState
          ? { ...draft.editorState, featureStrokes: normalizeEditorStateData(recovery.migratedEditorState).featureStrokes }
          : draft.editorState
      };
    };
    // Each loaded drawing over its mode's defaults (a new drawing state); the shown
    // drawing's Canvas padding follows once its Result is mounted. A Session 46
    // slice without its mode's request projection is stored settings: its track
    // stacks install as saved, unset axis indexes included (R11).
    /** @type {Map<DrawingId, DrawingAlignment>} The alignment each drawing's draft holds (a Session 46-50 slice's). */
    const draftAlignments = new Map();
    for (const drawing of committed) {
      const { id } = drawing;
      draftAlignments.set(id, installStoredDrawing(drawing, {
        // A Session 51 drawing's own input type; else the field of its mode.
        inputType: /** @type {InputType} */ (storedDrawingInputs.get(id)?.inputType ?? inputTypes[SESSION_DRAWINGS_LAYOUT.inputTypeFields[drawing.mode]]),
        slice: draftPartOf(id).slice,
        // A drawing that holds a request takes its request's per-feature edits
        // where its draft has none (OV-220), opened or not (OV-1786).
        draft: withRecoveredPaint(id, loadedFeatureEditsOf(id), draftOf(id)),
        // Unless the drawing loads settings only, its stacks are resolved when it holds its request's projection or comes
        // from a Session 27-44, whose one draft has no stored slice (as 0.14.5; its pre-read listed the rows); a stored
        // Session 46-51 slice installs as saved (R11).
        resolveTrackPlacements: !drawingSettingsOnly(storedDrawingInputs, settingsOnly, id) && (legacyRead !== null || !isStoredSlice(id)),
        applyCanvasPadding: id !== plan.activeDrawingId,
        requestLayout: requestLayoutOf(id)
      }));
    }
    // App-level settings: LOSAT execution (after the drafts, whose request
    // projection may name a thread count), the rich popup, CLI provenance.
    if (isPlainObject(appUi.losatExecution)) applyLosatExecutionData(appUi.losatExecution);
    state.richFeaturePopup.value = readRichFeaturePopup(appUi.richFeaturePopup).value;
    // The committed set's CLI options and each other Session 51 drawing's own.
    /** @type {[DrawingId, SessionCliOptions | null][]} */
    const cliOptionsByDrawing = [
      [committedSetDrawingId, cliOptionsOf(sessionCliOptions)],
      ...[...storedDrawingInputs].map(([id, inputs]) => /** @type {[DrawingId, SessionCliOptions | null]} */ ([id, inputs.cliOptions]))
    ];
    for (const [id, options] of cliOptionsByDrawing) if (options) preservedCliOptions.set(state.drawingOf(id), options);
    const draftAlignmentSlots = installLoadedAlignments({
      committed, shownDrawing, opensSlot: openingSlot !== null, committedSetDrawingId,
      committedLayout: canonicalProjection?.config?.linearRecordLayout ?? null,
      setDrawingIds: new Set([committedSetDrawingId, ...storedSetSlots.map((slot) => slot.drawingId)]), draftAlignments
    });
    restoreAppliedPaletteFromSession(shownDrawing, ui);

    /** @type {Map<LoadedFiles, { inputs: LiveFileState, bound: ReturnType<typeof bindLoadedInputs> }>} One state per set of files, so each binds once. */
    const liveFileStates = new Map();
    /** @param {LoadedFiles} loaded */
    const boundFilesOf = (loaded) => {
      if (!liveFileStates.has(loaded)) {
        const inputs = liveFileStateOf(loaded);
        liveFileStates.set(loaded, { inputs, bound: bindLoadedInputs(state.inputFiles, inputs) });
      }
      return /** @type {{ inputs: LiveFileState, bound: ReturnType<typeof bindLoadedInputs> }} */ (liveFileStates.get(loaded));
    };
    // Each drawing takes its own files, its card files among them (R16-4),
    // then its comparisons, classified from its own request as Load read it
    // (a Session 27-50's one Linear part is its Linear drawing's; a Session
    // 27-44's request is Python's conversion, the request the drawing
    // commits, so what Inherit copies is read as a Save of it reads again,
    // OV-3715). Each then fits its Depth tracks.
    committed.forEach((drawing) => settleStoredDrawing(drawing, {
      ...boundFilesOf(filesOf(drawing.id)),
      comparisonClassification: projectedDrawingId === null || drawing.id === projectedDrawingId
        ? comparisonClassification : storedDrawingInputs.get(drawing.id)?.comparisonClassification ?? null,
      importedComparisonResolution: draftConfigOf(drawing.id)?.importedComparisonResolution,
      fitDepth: !drawingSettingsOnly(storedDrawingInputs, settingsOnly, drawing.id)
    }));
    // The Linear drawing the Files card list folds: the shown one, else a
    // Session 27-50's Linear part's (a Session 51's first Linear drawing);
    // without one, no card is folded.
    const linearDrawing = shownDrawing.mode === 'linear' ? shownDrawing
      : linearPartDrawingId === null ? null : state.drawingOf(linearPartDrawingId);
    // The loaded File cards are new to the user: view state, reset with the document.
    foldLoadedLinearSources(
      state.linearFoldedSources, linearDrawing ? groupLinearSourceRecords(linearDrawing.linearSeqs) : [],
      linearDrawing ? linearDrawing.inputType.value : 'gb'
    );
    const losatPartDrawingId = linearPartDrawingId ?? shownDrawing.id;
    /**
     * Each drawing's saved raw LOSAT entries as the preflight read them
     * (`readSessionLosatArtifacts`): a Session 51's by drawing, the
     * projected one first (its own are its view's), merged into the one
     * cache (DESIGN §4.1); a Session 27-50's one list, its Linear part's,
     * else the shown drawing's (a cache row of a Circular drawing names no
     * records, `restoredLosatCacheInfoIdentity`).
     * @param {unknown} projectedEntries @param {'losatCache' | 'losatDerivedCache'} field
     */
    const losatSourcesOf = (projectedEntries, field) => fileLosatEntriesOf(projectedEntries, field, losatPartDrawingId, loadedProteinManifest)
      .map(({ id, ...source }) => (shownDrawing.id === id ? { ...source, drawing: shownDrawing, places: catalogUnitPlaces(admittedFeatureCatalog(artifactEditorState.featureCatalog)) } : { ...source, drawing: state.drawingOf(id) }));
    // Each drawing's LOSAT evidence (D-221), put where its artifact is once the slots are known.
    const loadedLosat = loadedLosatEvidenceOf(canonicalSession
      ? withSavedPayloads(losatSourcesOf(projectionResult.artifactState.losatCache?.entries, 'losatCache'),
        losatSourcesOf(projectionResult.artifactState.losatDerivedCache?.entries, 'losatDerivedCache'))
      : [{ drawing: state.drawingOf(losatPartDrawingId), entries: /** @type {UnvalidatedFields<'entries'>} */ (data.losatCache)?.entries,
        derived: /** @type {UnvalidatedFields<'entries'>} */ (data.losatDerivedCache)?.entries, manifest: loadedProteinManifest, ringDrawingId: fileDrawingIdOf('circular') }], {
      legacy: { drawingId: losatPartDrawingId, ...savedLegacyArtifacts(canonicalSession ? projectionResult.artifactState : data) },
      adoptCurrent: canonicalSession ? currentSchemaSession : false,
      listed: ![projectedFiles, ...storedFiles.values()].some(({ collapsed }) => collapsed)
    });
    applyProteinIdentityManifest(loadedProteinManifest, {
      adoptCurrent: canonicalSession ? currentSchemaSession : false, valid: loadedProteinManifestValid
    });

    state.skipCaptureBaseConfig.value = false;

    // The drawings hold their edits; the Result's catalog features are artifacts.
    applyFeatureArtifactData(features);
    const shownUi = draftPartOf(plan.activeDrawingId).slice.ui;
    state.selectedFeatureRecordIdx.value = Number.isInteger(shownUi?.selectedFeatureRecordIdx)
      ? shownUi.selectedFeatureRecordIdx : 0;
    if (currentSchemaSession && currentCatalogFeatureState) {
      state.collinearGroups.value = currentCatalogFeatureState.collinearGroups;
    }
    synchronizeRestoredFeatureSummaryStatus();

    // The shown Result's groups; their names are the projected Session 51
    // drawing's, else the Linear drawing's (Session 46 `webEdits`; a file
    // without a Linear drawing installs none), and each other Session 51
    // drawing takes its own.
    const shownGroupIds = applyOrthogroupArtifactData(loadedOrthogroupState, { catalogFeatureState: currentCatalogFeatureState });
    if (groupNamesDrawingId !== null) installGroupNames(state.drawingOf(groupNamesDrawingId), loadedOrthogroupState, shownGroupIds);
    storedGroupNames.forEach(({ id, names, groupIds }) => installGroupNames(state.drawingOf(id), names, groupIds));
    if (legacyFeatureRecoveryPlan) {
      applySessionFeatureRecoveryPlan(legacyFeatureRecoveryPlan);
    }

    let desiredResultIndex = (
      Number.isInteger(ui.selectedResultIndex) && ui.selectedResultIndex >= 0
    )
      ? Math.min(ui.selectedResultIndex, Math.max(0, committedImportedResults.length - 1))
      : 0;
    if (!options.isCurrent()) throw new Error('Session loading was canceled.');
    state.skipCaptureBaseConfig.value = true;
    recordSessionLifecycleEvent('session-candidate-adopted');
    recordSessionLifecycleEvent('preview-mount-start');
    applyResultsData(committedImportedResults, ui);
    applyEditorArtifactData({ ...artifactEditorState, legend: rekeyLegendRecords(artifactEditorState.legend, legendRekeysOf(committedSetDrawingId)) });
    state.annotationWarnings.value = cloneJsonData(
      projectionResult?.artifactState?.runMetadata?.annotationWarnings || []
    );
    state.featureIdentityNotices.value = cloneJsonData(
      projectionResult?.artifactState?.runMetadata?.featureIdentityNotices || []
    );
    state.comparisonWarnings.value = cloneJsonData(
      projectionResult?.artifactState?.runMetadata?.comparisonWarnings || []
    );
    // A Session saves neither the label fit report nor the input summary: a loaded Result has no notice.
    state.labelFitReports.value = [];
    state.inputSummaries.value = [];
    state.trackSlotResolvedGeometry.value = cloneJsonData(
      projectionResult?.artifactState?.runMetadata?.trackSlotGeometry ?? null
    );
    // Beside each loaded Circular request with slots, the Use custom stack
    // switch of its own drawing's loaded draft (D-214 B): the committed set's
    // is its drawing's, an artifact slot's is its drawing's.
    if (currentSchemaSession) recordLoadedStack(adoptedCanonicalSession, committedDrawing);
    for (const slot of [...(committedSetSlot ? [committedSetSlot] : []), ...storedSetSlots]) {
      // The committed Session `buildLoadedArtifactSlot` gave the slot.
      if (slot) recordLoadedStack(slot.runtimeState?.canonical.committedCanonicalSession ?? null, state.drawingOf(slot.drawingId));
    }
    // The composition root keeps the loaded artifacts: the opening one is shown, the stashed one waits.
    /** @type {((slots: LoadedArtifactSlots) => void) | undefined} */
    const installLoadedArtifactSlots = options.installLoadedArtifactSlots;
    const loadedSlots = slotsWithLoadedLosatEvidence(loadedLosat, {
      opening: openingSlot,
      stashed: [...(committedSetSlot ? [committedSetSlot] : []), ...storedSetSlots, ...draftAlignmentSlots]
        .filter((slot) => slot !== openingSlot),
      inState: openingSlot ? null : committedSetDrawingId
    });
    /** @type {Readonly<ArtifactSlot>[]} Every loaded slot but the opening one, each in its drawing. */
    const stashedSlots = loadedSlots.stashed;
    {
      installLoadedArtifactSlots?.(loadedSlots);
      if (openingSlot) desiredResultIndex = Number(state.selectedResultIndex.value) || 0;
    }
    const previewReadiness = typeof options?.beforePreviewMount === 'function'
      ? options.beforePreviewMount({
          results: state.results.value,
          resultIndex: desiredResultIndex,
          data,
          ui
        })
      : null;
    recordSessionLifecycleEvent('firstCommittedPreview', {
      resultCount: state.results.value.length
    });
    await nextTick();
    recordSessionLifecycleEvent('preview-mount-end');
    if (previewReadiness?.promise) await previewReadiness.promise;
    else if (previewReadiness?.then) await previewReadiness;

    if (typeof options?.afterLoad === 'function') {
      await options.afterLoad({ data, ui });
    }

    const shownPadding = shownUi?.canvasPadding;
    if (shownPadding !== undefined) {
      CANVAS_SLICE.install(shownDrawing.slices.canvas, { canvasPadding: readCanvasPadding(shownPadding).value });
    }
    if (ui.canvasPan) {
      state.canvasPan.x = ui.canvasPan.x || 0;
      state.canvasPan.y = ui.canvasPan.y || 0;
    }
    if (typeof ui.zoom === 'number') {
      state.zoom.value = ui.zoom;
    }

    state.semanticFileWatchersSuppressed.value =
      semanticFileWatchersSuppressedBeforeImport;
    await nextTick();
    // The opened set's committed request: a current-schema Session's adopted
    // one (installed above), else the one Load read and projected.
    let committedSession = currentSchemaSession ? adoptedCanonicalSession : null;
    if (!currentSchemaSession) {
      // Only a request Load read and projected is committed: a Session before
      // 31 has none (`readSessionRequests`, OV-862), whatever its file holds (OV-819).
      const stored = canonicalSession ? cloneCanonicalSession(data) : null;
      // OV-1181 B-LOAD: after the stored figure, before History's base (`afterImport`).
      committedSession = stored && await convertDetachedProteinResultFrames(
        proteinFrameSource, stored, canonicalProjectionInput, committedDrawing
      );
      recordLoadedStack(committedSession, committedDrawing);
      setCommittedCanonicalSession(committedSession, loadedConservationPairsOf(committedSetDrawingId));
      activeSessionResourceTable = null;
    } else {
      // OV-1145 B-LOAD: after the stored figure, before History's base (`afterImport`).
      const convertedKeptSlots = await convertLoadedProteinResultFrames(proteinFrameSource, stashedSlots, shownDrawing);
      if (convertedKeptSlots && options.isCurrent()) installLoadedArtifactSlots?.({ opening: null, stashed: convertedKeptSlots });
    }
    // Results the opened set holds without a committed request (a Session
    // 27-39's, also through Python's conversion) were drawn with the track
    // settings Load installed: they are recorded with their mode.
    if (!committedSession && logicalImportedResults.length > 0) {
      const { adv } = shownDrawing;
      loadedTrackSettings = Object.freeze({
        mode: shownMode,
        dinucleotide: adv.nt,
        slots: adv[`${shownMode}_track_slots_enabled`] ? cloneJsonData(adv[`${shownMode}_track_slots`]) : null
      });
    }
    recordSessionLifecycleEvent('interactiveReady', { status: 'success' });
    if (!options.isCurrent()) throw new Error('Session loading was canceled.');
    await options.afterImport?.({
      status: 'ok', ringSettingStored: Boolean(upgrade?.sourceFacts.ringSettingStored),
      decompressedCharacters: openingSlot ? openingSlot.retainedBytes / 2 : topSetCharacters,
      isCurrent: options.isCurrent
    });
    if (!options.isCurrent()) throw new Error('Session loading was canceled.');
    rollbackState.endWorkOutside(state.drawingTabs.value.map((tab) => tab.id));
    loadedOk = true;
    return {
      status: 'ok',
      // What the load changed without a loss, for the caller's notice; what
      // it could not restore was listed before the load (`repairs`): the
      // annotation targets Python's conversion of a Session 27-44 moved.
      notices: legacyRead && legacyRead.upgrade.movedAnnotationTargets > 0
        ? [ANNOTATION_TARGET_MIGRATION_NOTICE(legacyRead.upgrade.movedAnnotationTargets)] : [],
      repairs: listedRepairs,
      // A current-schema Session holds its records' identities: the end of
      // its Load reads no input records (each card stays "not inspected").
      recordDiscoveryDeferred: currentSchemaSession,
      data,
      decompressedCharacters: candidate.characters,
      // The Linear drawing's comparison disposition; null without a Linear drawing (D-15-120).
      comparisonDisposition: linearDrawing ? linearDrawing.importedComparisonIntent.disposition : null
    };
  } catch (err) {
    if (err?.name === 'AbortError' && !commitStarted) return { status: 'canceled' };
    // Nothing is committed before the dialog: read the file again without the set (A20).
    // A Session 27-44's set is dropped where the file holds it: the retry
    // reads the file again and Python converts it without the set.
    const uncomposedAt = err instanceof UncomposedResultSet && !commitStarted
      ? (legacyRead ? legacyFileSets.get(err.at) : err.at)
      : undefined;
    if (uncomposedAt !== undefined) {
      // The retry owns the stored figure's withdrawal from here on.
      const withdrawal = storedFigureWithdrawal;
      storedFigureWithdrawal = null;
      return importSessionDocument(e, {
        ...options, uncomposedSets: [...uncomposedSets, uncomposedAt], storedFigureWithdrawal: withdrawal
      });
    }
    // The inner operation names the cause; a failure without one is the Load's.
    const caught = normalizeCaughtError(err, { stage: 'request-validation' });
    const error = caught.operation === 'unknown' ? normalizeCaughtError(caught, { operation: 'session-load' }) : caught;
    const currentAlert = state.errorLog.value;
    const canNotify = currentAlert === previousAlert || currentAlert === null;
    if (commitStarted && rollbackSnapshot) {
      try {
        await restoreSessionImportSnapshot(rollbackSnapshot,
          () => rollbackState.restoreHistoryMembers(rollbackExtensionSnapshot));
        await rollbackState.restore(rollbackExtensionSnapshot);
      } catch (rollbackError) {
        state.generationFailureRecovery.value = 'restore-failed';
      }
    }
    const restoredPreviousAlert = JSON.stringify(normalizeUserFacingError(state.errorLog.value))
      === JSON.stringify(normalizeUserFacingError(previousAlert));
    if (!canNotify) {
      if (restoredPreviousAlert) state.errorLog.value = currentAlert;
      return { status: 'stale' };
    }
    if (state.errorLog.value !== previousAlert && state.errorLog.value !== null && !restoredPreviousAlert) return { status: 'stale' };
    state.errorLog.value = error;
    recordSessionLifecycleEvent('interactiveReady', {
      status: 'error',
      error: error.code
    });
    return { status: 'error', error };
  } finally {
    state.semanticFileWatchersSuppressed.value =
      semanticFileWatchersSuppressedBeforeImport;
    e.target.value = '';
    if (!loadedOk) giveBackUnfinishedLoad(loadCopies, storedFigureWithdrawal, storedFigurePreview);
    if (rollbackExtensionSnapshot !== undefined) rollbackState.release(rollbackExtensionSnapshot);
  }
};


/** @type {{ canceled: boolean, promise: Promise<any> | null } | null} */
let sessionSaveInFlight = null;
/** @type {{ canceled: boolean, controller: AbortController } | null} */
let activeSessionImport = null;

export const disposeSessionOperations = () => {
  if (sessionSaveInFlight) sessionSaveInFlight.canceled = true;
  if (activeSessionImport) {
    activeSessionImport.canceled = true;
    activeSessionImport.controller.abort();
  }
  sessionSaveInFlight = null;
  activeSessionImport = null;
  state.sessionSavePending.value = false;
  state.sessionImportPending.value = false;
};

// `options.shownDrawing` returns the drawing shown at the time Save reads it
// (the caller resolves it; a service never does);
// `options.availability` is the Save and Load availability the composition
// root composes from `sessionOperationAvailability` and the edits still
// applying (R13); `options.recordDisplayRows` are the record display rows of
// both drawings' sources, on which Save writes their drafts;
// `options.readKeptArtifacts` returns the artifact slots the root keeps for
// the drawings not shown (E1), `options.beforeExport` learns whether Save projects
// the draft request, `options.onSaved` runs once the download is handed off,
// and `options.onSettled` runs once the Save ends, after its pending state clears.
/**
 * What the composition root passes to `exportSession`.
 * @typedef {object} SessionSaveOptions
 * @property {() => DrawingState} shownDrawing
 * @property {DraftRequestFacts['planLinearUnits']} planLinearUnits Runs the Worker helper that plans drawn units.
 * @property {(operation: 'save' | 'load') => SessionBusy | null} [availability]
 * @property {DownloadChoicePort} [askChoice]
 * @property {{ value: readonly RequestRecordDisplayRow[] }} [recordDisplayRows]
 * @property {() => readonly Readonly<ArtifactSlot>[]} [readKeptArtifacts]
 * @property {DraftRequestFacts['readOfDrawing']} readOfDrawing The reader of each drawing's artifact (the artifact
 *   slot store's, which `readKeptArtifacts` lists), through which a draft request reads its drawing's own values.
 * @property {() => Promise<string | null | SessionBusy>} [resolveTitle] Null when the person canceled the title
 *   dialog; the busy outcome when the History refused the step that names the Session.
 * @property {(request: { draftRequest: boolean }) => Promise<Pick<ExportSessionDocumentOptions,
 *   'linearRecordCatalog' | 'omittedAnnotationRecordKeys'>>} [beforeExport]
 * @property {(result: Extract<SessionSaveResult, { status: 'saved' }>) => void} [onSaved]
 * @property {(error: UserFacingError | null) => void} [onError]
 * @property {() => void} [onSettled]
 */

/**
 * @param {string | null} titleOverride
 * @param {SessionSaveOptions} options
 */
export const exportSession = (titleOverride = null, options) => {
  if (sessionSaveInFlight) {
    recordSessionLifecycleEvent('session-save-joined');
    return sessionSaveInFlight.promise;
  }
  const { availability = sessionOperationAvailability } = options;
  const busy = availability('save');
  if (busy) return Promise.resolve(busy);
  /** @type {{ canceled: boolean, promise: Promise<any> | null }} */
  const operation = { canceled: false, promise: null };
  const previousAlert = state.errorLog.value;
  const isCurrent = () => sessionSaveInFlight === operation && !operation.canceled;
  // Save's reads of an input File share one read, and the page drops the bytes after Save (`holdReadBytes`).
  const releaseReads = holdReadBytes();
  operation.promise = Promise.resolve().then(async () => {
    const busy = availability('save');
    if (busy) return busy;
    if (!isCurrent()) return { status: 'canceled' };
    const title = options.resolveTitle ? await options.resolveTitle() : titleOverride;
    if (title === null && options.resolveTitle) return;
    if (typeof title === 'object' && title) return title;
    if (!isCurrent()) return { status: 'canceled' };
    state.sessionSavePending.value = true;
    recordSessionLifecycleEvent('session-save-pending-published');
    // Only mutable draft configuration/navigation is copied. Adopted biological
    // payloads, resources, catalogs, caches and Results retain their existing owner.
    // Session 46 keeps each drawing as its mode's slice (PD-OI-090); the
    // Features-list record is the shown Result's. `drawing` is the shown one,
    // which the caller resolves.
    const drawing = options.shownDrawing();
    // Each drawing's drafts are written on the rows of their records (OV-278,
    // OV-325): a Session without a Web draft loads a draft selected by record ID on '#1'.
    const recordDisplayRows = /** @type {{ recordDisplayRows?: { value: readonly RequestRecordDisplayRow[] } }} */ (options).recordDisplayRows?.value || [];
    /** @type {DrawingState[]} */
    const savedDrawings = state.drawingList().map((live) => {
      const drafts = bindRecordDisplayDrafts(live.recordDisplayDrafts, recordDisplayRows, live.id);
      return drafts === live.recordDisplayDrafts ? live : { ...live, recordDisplayDrafts: drafts };
    });
    // Each drawing is checked as it is, before the JSON copy, so a value JSON
    // cannot write (Infinity, NaN) fails Save instead of being written as null.
    savedDrawings.forEach((saved) => validateCurrentWriterActiveConfig({
      mode: saved.mode, storedConfig: buildConfigData(saved)
    }));
    /** @type {Map<DrawingId, SavedModeSlice>} */
    const slices = new Map(savedDrawings.map((saved) => [saved.id, savedModeSlice(saved, buildModeSliceData(saved, saved.mode, {
      selectedFeatureRecordIdx: saved.id === drawing.id ? Number(state.selectedFeatureRecordIdx.value) || 0 : 0
    }))]));
    slices.forEach((slice) => validateModeSliceFields(slice));
    // The records each drawing's cards name, captured with its slice: Save places them from these (D-50 D).
    const namedRecords = new Map(savedDrawings.map((saved) => [saved.id, savedNamedRecordsOf(saved)]));
    const readArtifacts = () => sessionArtifactsByDrawing(drawing, options?.readKeptArtifacts?.() ?? []);
    let artifacts = readArtifacts();
    // A drawing is written when it binds a file or reads another input type
    // than a new drawing (OV-3701), has a setting or an edit that differs from
    // its mode's default, or a Result (R16-8, DESIGN §4.4).
    /** @param {DrawingState} saved */
    const isUsed = (saved) => Boolean(savedArtifactOf(artifacts.get(saved.id) ?? null))
      || drawingInputsDiffer(saved)
      || sliceDiffersFromDefault(/** @type {Record<string, unknown>} */ (slices.get(saved.id)), saved.mode);
    const { drawings: writtenDrawings, activeDrawingId } = savedDrawingsOf(savedDrawings, drawing, isUsed);
    const shownArtifact = /** @type {SessionArtifactView} */ (artifacts.get(drawing.id));
    // The shown drawing's inputs without a Generate are saved as its draft
    // request; another drawing's inputs are saved as its bindings.
    const shownWritesDraftRequest = !shownArtifact.committedCanonicalSession
      && hasBiologicalSessionInputs({ ...drawing.files, linearSeqs: drawing.linearSeqs, circularSources: drawing.circularSources });
    if (shownWritesDraftRequest) assertDrawingInputs(drawing);
    // App-level settings shared by every drawing.
    const projectUi = {
      featurePanelTab: state.featurePanelTab.value,
      downloadDpi: state.downloadDpi.value,
      autoLabelReflow: Boolean(state.autoLabelReflowEnabled.value),
      paletteInstantPreviewEnabled: Boolean(state.paletteInstantPreviewEnabled.value),
      losatExecution: buildLosatExecutionData(),
      richFeaturePopup: Boolean(state.richFeaturePopup.value)
    };
    const prepared = await options.beforeExport?.({ draftRequest: !shownArtifact.committedCanonicalSession });
    if (!isCurrent()) return { status: 'canceled' };
    // `beforeExport` may show edits on the displayed Result, which commits
    // its content: the Results are read as they are now.
    artifacts = readArtifacts();
    /** @type {SavedSessionDrawing[]} */
    const written = writtenDrawings.map((saved) => {
      const draftRequest = shownWritesDraftRequest && saved.id === drawing.id;
      const artifact = savedArtifactOf(artifacts.get(saved.id) ?? null, draftRequest);
      return {
        drawing: saved,
        draftRequest,
        slice: /** @type {SavedSessionDrawing['slice']} */ (slices.get(saved.id)),
        artifact,
        namedRecords: namedRecords.get(saved.id) ?? null,
        // The view keys of the drawing's one-drawing view: its mode and input
        // type, the generated layout of its Results, the shown one's viewport.
        ui: {
          mode: saved.mode,
          [SESSION_DRAWINGS_LAYOUT.inputTypeFields[saved.mode]]: saved.inputType.value,
          ...(saved.id === drawing.id ? previewViewportToPersist() : {}),
          ...(artifact ? artifactUiState(artifact) : {})
        }
      };
    });
    const result = await exportSessionDocument(title, {
      ...options, ...prepared, drawing, written, activeDrawingId, projectUi, isCurrent,
      legacyArtifacts: savedLegacyArtifactsOf([...artifacts.values()])
    });
    if (result?.status === 'saved') options.onSaved?.(result);
    return result;
  }).catch((error) => {
    recordSessionLifecycleEvent('session-save-error');
    if (!isCurrent() || (state.errorLog.value !== previousAlert && state.errorLog.value !== null)) {
      return { status: 'stale' };
    }
    if (typeof options.onError !== 'function') throw error;
    const model = normalizeUserFacingError(error, { operation: 'session-save' });
    options.onError(model);
    return { status: 'error', error: model };
  }).finally(() => {
    releaseReads();
    if (sessionSaveInFlight === operation) {
      state.sessionSavePending.value = false;
      sessionSaveInFlight = null;
    }
    recordSessionLifecycleEvent('session-save-pending-cleared');
    options.onSettled?.();
  });
  sessionSaveInFlight = operation;
  return operation.promise;
};

/**
 * The Session file input's change event, or an object with its `target`.
 * @typedef {{ target?: { files?: ArrayLike<File> | null, value: string } | null } | null | undefined} SessionFileInput
 */
/**
 * The Load rollback port: `capture` before the Load commits, `replaceHistoryMembers` with the committed drawings'
 * IDs in the same task as the store write (each drawing a Load makes has a History before any reader asks for the
 * shown drawing's; OV-2131). When the Load fails, `restoreHistoryMembers` gives the captured members back in the
 * task that restores the store (OV-2132), then `restore` the rest; both take what `capture` returned (the method
 * form keeps the owner's own snapshot type assignable). When the Load succeeds, `endWorkOutside` with the loaded
 * drawings' IDs ends the work of a drawing it did not keep (an open alignment review, OV-3618; R15). When the Load
 * ends, `release` lets the captured History members go, which keep the previous project's files until then (OV-3509).
 * A legacy configuration Load's commit tells it that a same-ID copy replaced the shown drawing (`followDrawingCopy`).
 * @typedef {{ capture(): unknown, replaceHistoryMembers(drawingIds: readonly DrawingId[]): void,
 *   followDrawingCopy(drawing: DrawingState, copy: DrawingState): void,
 *   restoreHistoryMembers(snapshot: unknown): void,
 *   restore(snapshot: unknown): void | Promise<void>,
 *   endWorkOutside(drawingIds: readonly DrawingId[]): void, release(snapshot: unknown): void }} SessionImportRollbackState
 */
/**
 * What the composition root passes to `importSession`: the Save and Load availability and the shown drawing
 * (as `SessionSaveOptions` has them; a legacy configuration is the shown drawing's settings) and a step to run
 * before the Load starts, both read here; the required Load ports `rollbackState` (the composition root's
 * `createSessionImportRollbackState`) and
 * `confirmLoadRepairs`, which shows the list of what the file cannot fully restore and answers [Load] or
 * [Cancel] (every caller that loads decides; there is no default); the pan and zoom owner's
 * `storedFigurePreview` port (a caller without it shows the stored figure as it is); every other option is
 * passed on to `importSessionDocument` unread.
 * @typedef {Pick<SessionSaveOptions, 'availability' | 'shownDrawing'> & { beforeImport?: () => void | Promise<void>,
 *   confirmLoadRepairs: ConfirmLoadRepairs, rollbackState: SessionImportRollbackState,
 *   storedFigurePreview?: StoredFigurePreview } & Record<string, unknown>} SessionLoadOptions
 */
/**
 * @param {SessionFileInput} event
 * @param {SessionLoadOptions} options
 */
export const importSession = async (event, options) => {
  const input = event?.target;
  const file = input?.files?.[0];
  if (!file) return { status: 'skipped' };
  // A caller without the port loads a file Load restores fully; a file with
  // repairs fails its Load (the port is required).
  const { availability = sessionOperationAvailability } = options ?? {};
  const busy = availability('load');
  if (busy) {
    input.value = '';
    return busy;
  }
  const operation = { canceled: false, controller: new AbortController() };
  activeSessionImport = operation;
  const isCurrent = () => activeSessionImport === operation && !operation.canceled;
  state.sessionImportPending.value = true;
  recordSessionLifecycleEvent('session-import-pending-published');
  try {
    await options?.beforeImport?.();
    if (!isCurrent()) return { status: 'canceled' };
    const result = await importSessionDocument({ target: { files: [file], value: input.value } }, {
      ...options, isCurrent, signal: operation.controller.signal
    });
    return result;
  } finally {
    if (activeSessionImport === operation) {
      activeSessionImport = null;
      state.sessionImportPending.value = false;
    }
    input.value = '';
    recordSessionLifecycleEvent('session-import-pending-cleared');
  }
};
